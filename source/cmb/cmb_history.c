#include <cmb/cmb_history.h>
#include <constants.h>
#include <equations.h>
#include <late_model.h>
#include <math.h>
#include <recombination.h>
#include <stdlib.h>

/* Hydrogen and first-helium ionization use a tanh in (1+z)^(3/2).
 * A second, lower-redshift transition adds the remaining helium electron.
 * The optical-depth target is defined relative to residual recombination.
 */
static void history_grid(double *a, size_t count, size_t split)
{
  const double initial_a = policy_constants.cmb_history.initial_recombination_a;
  double first = log(initial_a);
  double start = log(policy_constants.cmb_history.reionization_start_a);

  for (size_t i = 1; i < split; ++i)
    a[i] = exp(first + (start - first) * (double)i / (double)split);
  for (size_t i = split + 1; i + 1 < count; ++i)
    a[i] = exp(start * (double)(count - 1 - i) / (double)(count - 1 - split));
  a[0] = initial_a;
  a[split] = policy_constants.cmb_history.reionization_start_a;
  a[count - 1] = 1.;
}

static void add_reionization(const double *a, const thermo_point_t *residual,
			     size_t count, double helium_y, double z_mid,
			     double *xe, double *tb)
{
  double helium = helium_to_hydrogen_number_ratio(helium_y);
  double root = sqrt(1. + z_mid), midpoint = root * root * root;
  double width =
      policy_constants.cmb_history.reionization_width_factor * root * .5;

  /* Anchor at z=60 so the primordial history is preserved exactly. */
  xe[0] = residual[0].xe;
  tb[0] = residual[0].baryon_temperature;
  for (size_t i = 1; i < count; ++i) {
    double y = 1. / a[i], z = y - 1.;
    double hydrogen = .5 * (1. + tanh((midpoint - y * sqrt(y)) / width));
    double helium_second =
	.5 *
	(1. +
	 tanh((policy_constants.cmb_history.helium_second_transition_z - z) /
	      policy_constants.cmb_history.helium_second_transition_width));
    double ionized = 1. + helium * (1. + helium_second);

    xe[i] = residual[i].xe + hydrogen * (ionized - residual[i].xe);
    tb[i] = residual[i].baryon_temperature;
  }
}

/** Apply the exponential profile below CAMB's 1e-4 nominal tail cutoff. */
static void add_exponential_reionization(const double *a,
					 const thermo_point_t *residual,
					 size_t count, double helium_y,
					 double redshift,
					 const camb_exp_reionization_t *profile,
					 double *xe, double *tb)
{
  double helium = helium_to_hydrogen_number_ratio(helium_y);
  double complete = profile->completion_redshift;
  double extent = redshift - complete;
  double start =
      extent == 0.
	  ? complete
	  : complete + extent * pow(log(policy_constants.cmb_history
					    .exp_reionization_extent_norm) /
					log(2.),
				    1. / profile->power);
  double residual_at_start = residual[0].xe;

  for (size_t i = 0; i < count; ++i) {
    double z = equation_redshift(a[i]);
    tb[i] = residual[i].baryon_temperature;
    if (i == 0 || z > start) {
      residual_at_start = residual[i].xe;
      xe[i] = residual[i].xe;
      continue;
    }
    double offset = z - complete;
    double hydrogen = 1.;
    if (offset > policy_constants.cmb_history.exp_reionization_offset_min) {
      double squared = offset * offset;
      double smoothing = squared / (squared + profile->smoothing_width);
      hydrogen =
	  extent > 0.
	      ? exp(-log(2.) * pow(offset / extent, profile->power) * smoothing)
	      : 0.;
    }
    double helium_center =
	policy_constants.cmb_history.helium_second_transition_z;
    double helium_width =
	policy_constants.cmb_history.helium_second_transition_width;
    double second_helium =
	z < helium_center + policy_constants.cmb_history.helium_window_sigmas *
				helium_width
	    ? .5 * helium * (1. + tanh((helium_center - z) / helium_width))
	    : 0.;
    xe[i] = residual_at_start + hydrogen * (1. + helium - residual_at_start) +
	    second_helium;
  }
}

static int solve_reionization(const late_model_t *model, double helium_y,
			      double target, const double *a, size_t count,
			      const camb_exp_reionization_t *profile,
			      thermo_point_t *thermo, double *z_mid,
			      double *tau)
{
  double *values = malloc(2 * count * sizeof *values);
  thermo_point_t *candidate = malloc(count * sizeof *candidate);
  double low = profile ? profile->completion_redshift : 0.;
  double high = policy_constants.cmb_history.reionization_max_z;
  double extra = 0., redshift;
  int rc = 1;

  if (!values || !candidate)
    goto out_free;
  /* Reuse the production opacity quadrature on the late-time tail. */
  for (size_t iteration = 0;
       iteration < policy_constants.cmb_history.reionization_iterations;
       ++iteration) {
    redshift = iteration == 0 ? low : iteration == 1 ? high : .5 * (low + high);
    if (profile)
      add_exponential_reionization(a, thermo, count, helium_y, redshift,
				   profile, values, values + count);
    else
      add_reionization(a, thermo, count, helium_y, redshift, values,
		       values + count);
    if (camb_late_thermodynamics_model(model, helium_y, a, values,
				       values + count, count, candidate))
      goto out_free;
    extra = candidate[0].tau - thermo[0].tau;
    if (fabs(extra - target) <=
	policy_constants.cmb_history.reionization_tau_tolerance) {
      *tau = extra;
      *z_mid = redshift;
      for (size_t i = 0; i < count; ++i)
	thermo[i] = candidate[i];
      rc = 0;
      break;
    }
    if ((iteration == 0 && extra > target) ||
	(iteration == 1 && extra < target))
      goto out_free;
    if (extra < target)
      low = redshift;
    else
      high = redshift;
  }
out_free:
  free(candidate);
  free(values);
  return rc;
}

static int extend_thermodynamics(const late_model_t *model, double helium_y,
				 const double *a, size_t count,
				 size_t early_count, thermo_point_t *thermo)
{
  double *values = malloc(2 * count * sizeof *values);
  double fully_ionized = 1. + accepted_constants.atomic.helium_nuclear_charge *
				  helium_to_hydrogen_number_ratio(helium_y);
  int rc;

  if (!values)
    return 1;
  for (size_t i = 0; i < early_count; ++i) {
    values[i] = fully_ionized;
    values[count + i] = model->c.temperature / a[i];
  }
  for (size_t i = early_count; i < count; ++i) {
    values[i] = thermo[i].xe;
    values[count + i] = thermo[i].baryon_temperature;
  }
  rc = camb_late_thermodynamics_model(model, helium_y, a, values,
				      values + count, count, thermo);
  free(values);
  return rc;
}

static int build_history(const cmb_cosmology_t *cosmology, double w0, double wa,
			 size_t count, double initial_a, size_t early_count,
			 const camb_exp_reionization_t *profile,
			 cmb_history_t *out)
{
  cmb_history_t history = {0};
  late_cosmology_t late;
  late_model_t model;
  size_t split = profile ? early_count : early_count + count / 2;
  size_t total;
  double *a;
  int rc = 1;

  if (!out || !cosmology || count < 3 || count > LATE_BG_MAX_NODES ||
      early_count > LATE_BG_MAX_NODES - count ||
      !(cosmology->tau >= 0. && cosmology->tau < 1.) || !isfinite(w0) ||
      !isfinite(wa) || !(w0 + wa <= 0.) ||
      (early_count &&
       !(initial_a >= policy_constants.cmb_history.minimum_initial_a &&
	 initial_a < policy_constants.cmb_history.initial_recombination_a)))
    return 1;
  total = count + early_count;
  late = (late_cosmology_t){
      cosmology->hubble,      cosmology->omega_b, cosmology->omega_c,
      cosmology->temperature, cosmology->neff,	  cosmology->sum_mnu,
  };
  if (late_model_init(&late, sizeof late, &model))
    return 1;
  model.w0 = w0;
  model.wa = wa;
  history.dynamical_dark_energy = w0 != -1. || wa != 0.;
  history.dark_energy_w0 = w0;
  history.dark_energy_wa = wa;
  history.count = total;
  history.background = calloc(total, sizeof *history.background);
  history.thermo = calloc(total, sizeof *history.thermo);
  a = malloc(total * sizeof *a);
  if (!a || !history.background || !history.thermo)
    goto out_free;
  history_grid(a + early_count, count, count / 2);
  if (early_count) {
    double log_start = log(initial_a);
    double log_span =
	log(policy_constants.cmb_history.initial_recombination_a / initial_a);

    a[0] = initial_a;
    for (size_t i = 1; i < early_count; ++i)
      a[i] = exp(log_start + log_span * (double)i / early_count);
  }
  if (camb_late_background_cpl(&late, w0, wa, a, total, &history.summary,
			       history.background) ||
      camb_recombination_model(&model, cosmology->helium_y, a + early_count,
			       count,
			       policy_constants.recombination.default_rtol,
			       history.thermo + early_count))
    goto out_free;
  if (early_count && extend_thermodynamics(&model, cosmology->helium_y, a,
					   total, early_count, history.thermo))
    goto out_free;
  if (cosmology->tau > 0. &&
      solve_reionization(&model, cosmology->helium_y, cosmology->tau, a + split,
			 total - split, profile, history.thermo + split,
			 &history.reionization_redshift,
			 &history.reionization_tau))
    goto out_free;
  /* All earlier points gain the same integrated depth from the late tail.
	 */
  for (size_t i = 0; i < split; ++i) {
    thermo_point_t *point = history.thermo + i;

    point->tau += history.reionization_tau;
    point->transmission = exp(-point->tau);
    point->visibility_mpc_inv = point->opacity_mpc_inv * point->transmission;
  }
  *out = history;
  rc = 0;
out_free:
  free(a);
  if (rc)
    cmb_history_release(&history);
  return rc;
}

int cmb_history_build(const cmb_cosmology_t *cosmology, size_t count,
		      cmb_history_t *out)
{
  return build_history(cosmology, -1., 0., count,
		       policy_constants.cmb_history.initial_recombination_a, 0,
		       NULL, out);
}

int cmb_history_build_early(const cmb_cosmology_t *cosmology, size_t count,
			    double initial_a, size_t early_count,
			    cmb_history_t *out)
{
  if (!(initial_a >= policy_constants.cmb_history.minimum_initial_a &&
	initial_a < policy_constants.cmb_history.initial_recombination_a) ||
      !early_count)
    return 1;
  return build_history(cosmology, -1., 0., count, initial_a, early_count, NULL,
		       out);
}

int camb_cmb_history_build_cpl(const cmb_cosmology_t *cosmology, double w0,
			       double wa, size_t count, double initial_a,
			       size_t early_count, cmb_history_t *out)
{
  return build_history(cosmology, w0, wa, count, initial_a, early_count, NULL,
		       out);
}

int camb_cmb_history_build_exponential(const cmb_cosmology_t *cosmology,
				       double w0, double wa, size_t count,
				       double initial_a, size_t early_count,
				       const camb_exp_reionization_t *profile,
				       cmb_history_t *out)
{
  if (!profile ||
      !(profile->completion_redshift >= 0. &&
	profile->completion_redshift <
	    policy_constants.cmb_history.reionization_max_z) ||
      !(profile->power > 0.) || !isfinite(profile->power) ||
      !(profile->smoothing_width >= 0.) || !isfinite(profile->smoothing_width))
    return 1;
  return build_history(cosmology, w0, wa, count, initial_a, early_count,
		       profile, out);
}

void cmb_history_release(cmb_history_t *history)
{
  free(history->thermo);
  free(history->background);
  *history = (cmb_history_t){0};
}
