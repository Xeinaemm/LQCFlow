#include <camb/camb_integrator.h>
#include <equations.h>
#include <camb/camb_tensor.h>
#include <constants.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

enum {
  moments = 15,
  bins = 3,
  photon_ix = 2,
  electric_ix = photon_ix + moments,
  magnetic_ix = electric_ix + moments,
  massless_ix = magnetic_ix + moments,
  massive_ix = massless_ix + moments,
  tensor_state_size = massive_ix + bins * moments,
};

struct tensor_evolution {
  const cmb_history_t *history;
  double k, mass, density_factor, massless_per_photon, massive_per_photon;
  camb_neutrino_node_t nodes[bins];
  int tight;
};

static double interpolate(double a, double b, double fraction)
{
  return a + fraction * (b - a);
}

static int tensor_rhs(const struct tensor_evolution *e, size_t index,
		      double fraction, const double *y, double *dy,
		      camb_tensor_source_t *sample)
{
  const late_point_t *left = e->history->background + index;
  const late_point_t *right = left + 1;
  const thermo_point_t *thermo = e->history->thermo + index;
  double eta = interpolate(left->eta, right->eta, fraction);
  double a = interpolate(left->a, right->a, fraction);
  double photons = e->density_factor * a * a *
		   interpolate(left->rho_gamma, right->rho_gamma, fraction);
  camb_tensor_background_t background = {
      .conformal_hubble = interpolate(left->conformal_hubble,
				      right->conformal_hubble, fraction),
      .opacity = interpolate(thermo[0].opacity_mpc_inv,
			     thermo[1].opacity_mpc_inv, fraction),
      .photon_density = photons,
      .massless_density = e->massless_per_photon * photons,
  };
  camb_neutrino_mode_t mode = {e->k, 0., 1. / eta};
  camb_tensor_metric_t metric = {y[0], y[1]}, metric_dot;
  camb_tensor_source_t source;
  const camb_tensor_hierarchy_t hierarchy = {
      y + photon_ix, y + electric_ix, y + magnetic_ix, y + massless_ix,
      moments,	     moments,	      moments};
  const camb_tensor_derivatives_t dot = {dy + photon_ix, dy + electric_ix,
					 dy + magnetic_ix, dy + massless_ix};

  for (size_t j = 0; j < tensor_state_size; ++j)
    dy[j] = 0.;
  if (e->mass > 0.) {
    double shear = 0.;

    for (size_t q = 0; q < bins; ++q) {
      size_t offset = massive_ix + q * moments;
      double speed = 1. / hypot(1., a * e->mass / e->nodes[q].q);
      shear += e->nodes[q].weight * speed * y[offset];
      if (camb_tensor_neutrino_rhs(&mode, speed, metric.shear, y + offset,
				   moments, dy + offset))
	return 1;
    }
    background.massive_shear = shear * e->massive_per_photon * photons;
  }
  if (camb_tensor_rhs(&mode, &background, &metric, &hierarchy, e->tight,
		      &metric_dot, &dot, &source))
    return 1;
  dy[0] = metric_dot.metric;
  dy[1] = metric_dot.shear;
  for (size_t j = 0; j < tensor_state_size; ++j)
    if (!isfinite(dy[j]))
      return 1;
  if (sample)
    *sample = source;
  return 0;
}

static int cell_rhs(const void *e, size_t index, double fraction,
		    const double *y, double *dy)
{
  return tensor_rhs(e, index, fraction, y, dy, NULL);
}

int camb_tensor_evolve(const cmb_cosmology_t *cosmology,
		       const cmb_history_t *history, double k,
		       double step_scale, camb_tensor_source_t *source)
{
  struct tensor_evolution e = {.history = history, .k = k, .tight = 1};
  double y[tensor_state_size] = {0}, scratch[5 * tensor_state_size];
  double eta0, today, tight_ratio, relativistic;
  double hubble_unit = accepted_constants.units.hubble_100_km_s_mpc /
		       accepted_constants.late.light_km_s;
  camb_neutrino_mode_t mode = {k, 0., 0.};
  camb_tensor_metric_t initial;

  if (!cosmology || !history || !history->background || !history->thermo ||
      history->count < 2 || !source || !isfinite(k) || k <= 0. ||
      !(step_scale > 0. && step_scale <= 1.) || !(cosmology->sum_mnu >= 0.) ||
      !(history->summary.omega_gamma > 0.))
    return 1;
  eta0 = history->background[0].eta;
  today = history->background[history->count - 1].eta;
  if (!(eta0 > 0.) ||
      k * eta0 > policy_constants.camb_numerical.max_today_k_eta ||
      !isfinite(today))
    return 1;
  e.density_factor = 3. * hubble_unit * hubble_unit;
  e.massless_per_photon =
      history->summary.omega_nu_massless / history->summary.omega_gamma;
  if (cosmology->sum_mnu > 0.) {
    e.mass = cosmology->sum_mnu / history->summary.neutrino_temperature_ev;
    e.massive_per_photon = equation_neutrino_photon_density_ratio();
    if (!isfinite(e.mass) || camb_neutrino_rule(1., e.nodes, bins))
      return 1;
  }
  relativistic = e.massless_per_photon + e.massive_per_photon;
  if (camb_tensor_initial(&mode, eta0, relativistic / (1. + relativistic),
			  &initial, y + massless_ix))
    return 1;
  y[0] = initial.metric;
  y[1] = initial.shear;
  tight_ratio =
      k > policy_constants.camb_numerical.tight_coupling_k_factor / today
	  ? policy_constants.camb_numerical.tight_coupling_ratio_fast
	  : policy_constants.camb_numerical.tight_coupling_ratio_slow;
  for (size_t i = 0; i + 1 < history->count; ++i) {
    double eta = history->background[i].eta;
    double span = history->background[i + 1].eta - eta;
    double opacity = history->thermo[i].opacity_mpc_inv;
    double rate = fmax(k, 1. / eta);

    if (!(span > 0.) || tensor_rhs(&e, i, 0., y, scratch, source + i))
      return 1;
    if (e.tight &&
	opacity <
	    fmax(k / tight_ratio,
		 policy_constants.camb_numerical.tight_coupling_eta_factor /
		     eta)) {
      y[photon_ix] = 4. * source[i].polter;
      y[electric_ix] = source[i].polter;
      e.tight = 0;
    }
    if (!e.tight)
      rate = fmax(rate, fmax(opacity, history->thermo[i + 1].opacity_mpc_inv));
    if (camb_rk4_cell(cell_rhs, &e, i, span,
		      policy_constants.camb_numerical.rk4_step_fraction *
			  step_scale / rate,
		      tensor_state_size, y, scratch))
      return 1;
  }
  return tensor_rhs(&e, history->count - 2, 1., y, scratch,
		    source + history->count - 1);
}

int camb_tensor_spectra(const cmb_cosmology_t *cosmology,
			const cmb_history_t *history, const int *ells,
			size_t ell_count, const double *k,
			const transfer_power_t *power, size_t k_count,
			double step_scale, angular_result_t *out)
{
  camb_tensor_source_t *source = NULL;
  transfer_node_t *nodes = NULL;
  transfer_power_t *tensor_power = NULL;
  cosmology_t angular;
  int rc = 1;

  if (!cosmology || !history || history->count < 2 ||
      history->count > LATE_BG_MAX_NODES || !ells || !ell_count ||
      ell_count > ANGULAR_GRID_MAX_ELL - 1 || !k || !power || !out ||
      k_count < 3 || !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      ell_count > SIZE_MAX / k_count / sizeof *nodes)
    return 1;
  angular = (cosmology_t){cosmology->hubble,
			  cosmology->omega_b,
			  cosmology->omega_c,
			  cosmology->tau,
			  cosmology->sum_mnu,
			  cosmology->neff,
			  0.,
			  1.,
			  cosmology->temperature};
  if (cosmology_validate(&angular, sizeof angular))
    return 1;
  for (size_t j = 0; j < ell_count; ++j)
    if (ells[j] < 2 || ells[j] > ANGULAR_GRID_MAX_ELL ||
	(j && ells[j] <= ells[j - 1]))
      return 1;
  for (size_t i = 0; i < k_count; ++i)
    if (!isfinite(k[i]) || k[i] <= 0. || (i && k[i] <= k[i - 1]) ||
	!isfinite(power[i].tensor) || power[i].tensor < 0. ||
	!isfinite(power[i].gr_tensor) || power[i].gr_tensor < 0.)
      return 1;
  source = calloc(history->count, sizeof *source);
  nodes = calloc(ell_count * k_count, sizeof *nodes);
  tensor_power = calloc(k_count, sizeof *tensor_power);
  if (!source || !nodes || !tensor_power)
    goto out_free;
  for (size_t i = 0; i < k_count; ++i) {
    /* The shared integrator requires positive scalar metadata.
		 * Scalar transfers are zero in all of these rows.
		 */
    tensor_power[i].scalar = 1.;
    tensor_power[i].gr_scalar = 1.;
    tensor_power[i].tensor = power[i].tensor;
    tensor_power[i].gr_tensor = power[i].gr_tensor;
    if (camb_tensor_evolve(cosmology, history, k[i], step_scale, source))
      goto out_free;
    for (size_t j = 0; j < ell_count; ++j)
      if (camb_tensor_transfer((unsigned)ells[j], k[i], history, source,
			       history->count, nodes + j * k_count + i))
	goto out_free;
  }
  for (size_t j = 0; j < ell_count; ++j)
    if (angular_integrate(&angular, sizeof angular, ells[j], k, tensor_power,
			  nodes + j * k_count, k_count, out + j, sizeof *out))
      goto out_free;
  rc = 0;
out_free:
  free(tensor_power);
  free(nodes);
  free(source);
  return rc;
}
