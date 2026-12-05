/* Scalar radial kernel for the flat-space line-of-sight integral.
 * Spherical Bessel series and recurrences follow DLMF 10.51 and 10.53.
 */
#include <camb/camb_tensor.h>
#include <cmb/cmb_projection.h>
#include <constants.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static double small_bessel(unsigned ell, double x)
{
  double leading = 1., term = 1., sum = 1.;

  for (unsigned order = 1; order <= ell; ++order)
    leading *= x / (2. * order + 1.);
  for (unsigned i = 1; i < policy_constants.camb_numerical.bessel_series_terms;
       ++i) {
    term *= -x * x / (2. * i * (2. * ell + 2. * i + 1.));
    sum += term;
    if (fabs(term) <= DBL_EPSILON * fabs(sum))
      break;
  }
  return leading * sum;
}

int cmb_spherical_bessel(unsigned ell, double x, double *out)
{
  double j0, j1, current, previous;

  if (!out || !isfinite(x) || x < 0. ||
      ell > policy_constants.camb_numerical.max_bessel_ell)
    return 1;
  if (x < policy_constants.camb_numerical.bessel_series_transition) {
    *out = small_bessel(ell, x);
    return 0;
  }
  j0 = sin(x) / x;
  j1 = (j0 - cos(x)) / x;
  if (ell <= 1) {
    *out = ell ? j1 : j0;
    return 0;
  }
  if (x > ell) {
    previous = j0;
    current = j1;
    for (unsigned order = 1; order < ell; ++order) {
      double next = ((2. * order + 1.) / x) * current - previous;
      previous = current;
      current = next;
    }
    *out = current;
  } else {
    /* Downward recurrence remains stable in the evanescent regime.
		 * Leave a margin past the turning point before normalization.
		 */
    unsigned first =
	ell +
	(unsigned)
	    policy_constants.camb_numerical.bessel_recurrence_fixed_margin +
	(unsigned)(policy_constants.camb_numerical
		       .bessel_recurrence_ell_margin_factor *
		   cbrt(ell + 1.));
    double target = 0.;

    previous = 0.;
    current = 1.;
    for (unsigned order = first; order; --order) {
      double next = ((2. * order + 1.) / x) * current - previous;
      if (order == ell)
	target = current;
      previous = current;
      current = next;
      if (fabs(current) >
	  policy_constants.camb_numerical.bessel_recurrence_rescale_limit) {
	current *=
	    policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
	previous *=
	    policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
	target *=
	    policy_constants.camb_numerical.bessel_recurrence_rescale_factor;
      }
    }
    /* Choose the safer anchor near a zero of j0 or j1. */
    *out =
	fabs(j0) >= fabs(j1) ? target / current * j0 : target / previous * j1;
  }
  return !isfinite(*out);
}

int cmb_project_source(unsigned ell, double k, double today, const double *eta,
		       const double *source, size_t count, double *out)
{
  double sum = 0., previous = 0.;

  if (!eta || !source || !out || count < 2 || !isfinite(k) || k <= 0. ||
      !isfinite(today) || today <= 0.)
    return 1;
  for (size_t i = 0; i < count; ++i) {
    double radial, value;

    if (!isfinite(eta[i]) || eta[i] < 0. || eta[i] > today ||
	(i && eta[i] <= eta[i - 1]) || !isfinite(source[i]) ||
	cmb_spherical_bessel(ell, k * (today - eta[i]), &radial))
      return 1;
    value = source[i] * radial;
    if (i)
      sum += .5 * (eta[i] - eta[i - 1]) * (previous + value);
    previous = value;
  }
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

static int integrate_tt(const cosmology_t *cosmology, int ell, const double *k,
			const transfer_power_t *power,
			const transfer_node_t *nodes, size_t k_count,
			scalar_tt_t *out)
{
  angular_result_t spectra;
  double scale, lqc, gr;

  if (angular_integrate(cosmology, sizeof *cosmology, ell, k, power, nodes,
			k_count, &spectra, sizeof spectra))
    return 1;
  scale =
      cosmology->temperature * accepted_constants.units.microkelvin_per_kelvin;
  lqc = spectra.lqc_cl.tt * scale * scale;
  gr = spectra.gr_cl.tt * scale * scale;
  if (!isfinite(lqc) || !isfinite(gr))
    return 1;
  *out = (scalar_tt_t){lqc, gr, spectra.grid_change, spectra.gr_grid_change};
  return 0;
}

int cmb_scalar_tt(const cosmology_t *cosmology, int ell, const double *eta,
		  size_t eta_count, const double *k,
		  const transfer_power_t *power, size_t k_count,
		  const double *sources, scalar_tt_t *out)
{
  transfer_node_t *nodes;
  int rc = 1;

  if (!out || !sources || !eta || !k || !power ||
      cosmology_validate(cosmology, sizeof *cosmology) || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || eta_count < 2 || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      eta_count > SIZE_MAX / k_count / sizeof *sources)
    return 1;
  nodes = calloc(k_count, sizeof *nodes);
  if (!nodes)
    return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (cmb_project_source((unsigned)ell, k[i], eta[eta_count - 1], eta,
			   sources + i * eta_count, eta_count,
			   &nodes[i].scalar_t))
      goto out_free;
  }
  rc = integrate_tt(cosmology, ell, k, power, nodes, k_count, out);
out_free:
  free(nodes);
  return rc;
}

int cmb_bessel_derivatives(unsigned ell, double x, double *j, double *dj,
			   double *d2j)
{
  double next;

  if (ell < 2 || !j || !dj || !d2j || cmb_spherical_bessel(ell, x, j) ||
      cmb_spherical_bessel(ell + 1, x, &next))
    return 1;
  if (x >= policy_constants.camb_numerical.bessel_series_transition) {
    double ratio = ell / x;

    *dj = ratio * *j - next;
    *d2j = (ratio * ((ell - 1.) / x) - 1.) * *j + 2. * next / x;
  } else {
    double lower, lower2, next2;
    double a = ell / (2. * ell + 1.), b = 1. - a;
    double a_lower = (ell - 1.) / (2. * ell - 1.);
    double a_upper = (ell + 1.) / (2. * ell + 3.);

    if (cmb_spherical_bessel(ell - 1, x, &lower) ||
	cmb_spherical_bessel(ell - 2, x, &lower2) ||
	cmb_spherical_bessel(ell + 2, x, &next2))
      return 1;
    /* These derivative recurrences include the exact x=0 limit. */
    *dj = a * lower - b * next;
    *d2j = a * a_lower * lower2 - (a * (1. - a_lower) + b * a_upper) * *j +
	   b * (1. - a_upper) * next2;
  }
  return 0;
}

int camb_tensor_transfer(unsigned ell, double k, const cmb_history_t *history,
			 const camb_tensor_source_t *source, size_t count,
			 transfer_node_t *out)
{
  double previous[3] = {0}, sum[3] = {0}, today, norm;

  if (!history || !history->background || !history->thermo || !source || !out ||
      ell < 2 || ell > ANGULAR_GRID_MAX_ELL || count < 2 ||
      history->count != count || !isfinite(k) || k <= 0.)
    return 1;
  today = history->background[count - 1].eta;
  norm = sqrt((ell - 1.) * ell * (ell + 1.) * (ell + 2.));
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t *thermo = history->thermo + i;
    double eta = history->background[i].eta, x = k * (today - eta);
    double radial_t, radial_e, radial_b, value[3];
    double polarization =
	(15. / 8.) * source[i].polter * thermo->visibility_mpc_inv;

    if (!isfinite(x) || !isfinite(eta) || eta < 0. ||
	(i && eta <= history->background[i - 1].eta))
      return 1;
    if (x < policy_constants.camb_numerical.bessel_small_argument_threshold) {
      radial_t = 1. / 15.;
      for (unsigned j = 3; j <= ell && radial_t != 0.; ++j)
	radial_t *= x / (2. * j + 1.);
      radial_e = (ell + 1.) * (ell + 2.) * radial_t;
      radial_b = 2. * (ell + 2.) * x * radial_t;
    } else {
      double j, dj, d2j;
      if (cmb_bessel_derivatives(ell, x, &j, &dj, &d2j))
	return 1;
      radial_t = (j / x) / x;
      radial_e = d2j + 4. * dj / x + 2. * radial_t - j;
      radial_b = 2. * (dj + 2. * j / x);
    }
    /* Integrate the polarization source derivatives by parts so
		 * only the Bessel kernel is differentiated.
		 */
    value[0] =
	(k * source[i].shear * thermo->transmission + polarization) * radial_t;
    value[1] = polarization * radial_e;
    value[2] = polarization * radial_b;
    for (size_t j = 0; j < 3; ++j) {
      if (!isfinite(value[j]))
	return 1;
      if (i)
	sum[j] += .5 * (eta - history->background[i - 1].eta) *
		  (previous[j] + value[j]);
      previous[j] = value[j];
    }
  }
  sum[0] *= norm / 4.;
  if (!isfinite(sum[0]) || !isfinite(sum[1]) || !isfinite(sum[2]))
    return 1;
  out->tensor_t = sum[0];
  out->tensor_e = sum[1] / 4.;
  out->tensor_b = sum[2] / 4.;
  return 0;
}

int cmb_temperature_transfer(unsigned ell, double k,
			     const cmb_history_t *history,
			     const scalar_temperature_terms_t *terms,
			     size_t count, double *out)
{
  double today, previous_eta = 0., previous = 0., sum = 0.;

  if (!history || !history->background || !history->thermo || !terms || !out ||
      ell < 2 || ell > ANGULAR_GRID_MAX_ELL || count < 2 ||
      count != history->count || !isfinite(k) || k <= 0.)
    return 1;
  today = history->background[count - 1].eta;
  for (size_t i = 0; i < count; ++i) {
    const thermo_point_t *thermo = history->thermo + i;
    const scalar_temperature_terms_t *source = terms + i;
    double eta = history->background[i].eta;
    double j, dj, d2j, value;

    if (!isfinite(eta) || eta < 0. || (i && eta <= previous_eta) ||
	cmb_bessel_derivatives(ell, k * (today - eta), &j, &dj, &d2j))
      return 1;
    /* Multipole projection of i*mu gives -j', and P2(mu)
		 * gives -(j+3j'')/2. Keep derivatives on the radial kernel.
		 */
    value = thermo->visibility_mpc_inv *
		(source->monopole * j - source->dipole * dj -
		 .5 * source->quadrupole * (j + 3. * d2j)) +
	    thermo->transmission * source->integrated_potential * j;
    if (!isfinite(value))
      return 1;
    if (i)
      sum += .5 * (eta - previous_eta) * (previous + value);
    previous_eta = eta;
    previous = value;
  }
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

int cmb_polarization_transfer(unsigned ell, double k,
			      const cmb_history_t *history,
			      const double *polter, size_t count, double *out)
{
  double previous = 0., sum = 0., normalization, today;

  if (!history || !history->background || !history->thermo || !polter || !out ||
      ell < 2 || ell > ANGULAR_GRID_MAX_ELL || count < 2 ||
      count != history->count || !isfinite(k) || k <= 0.)
    return 1;
  today = history->background[count - 1].eta;
  normalization = (15. / 8.) * sqrt((ell - 1.) * ell * (ell + 1.) * (ell + 2.));
  for (size_t i = 0; i < count; ++i) {
    double eta = history->background[i].eta;
    double x = k * (today - eta), kernel, value;

    if (!isfinite(eta) || eta < 0. ||
	(i && eta <= history->background[i - 1].eta))
      return 1;
    if (x <
	policy_constants.camb_numerical
	    .bessel_small_argument_threshold) { /* Leading x^(ell-2)/(2ell+1)!!, including the observer * limit. */
      kernel = 1. / 15.;
      for (unsigned j = 3; j <= ell && kernel != 0.; ++j)
	kernel *= x / (2. * j + 1.);
    } else {
      if (cmb_spherical_bessel(ell, x, &kernel))
	return 1;
      kernel = (kernel / x) / x;
    }
    value = history->thermo[i].visibility_mpc_inv * polter[i] * kernel;
    if (!isfinite(value))
      return 1;
    if (i)
      sum += .5 * (eta - history->background[i - 1].eta) * (previous + value);
    previous = value;
  }
  sum *= normalization;
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

static int lensing_integrand(unsigned ell, double k, double eta, double today,
			     double last_scattering, double weyl, double *out)
{
  double distance = today - eta, radial;

  if (cmb_spherical_bessel(ell, k * distance, &radial))
    return 1;
  *out = -2. * weyl * (eta - last_scattering) / (today - last_scattering) *
	 (radial / distance);
  return !isfinite(*out);
}

int cmb_lensing_transfer(unsigned ell, double k, const cmb_history_t *history,
			 double last_scattering, const double *weyl,
			 size_t count, double *out)
{
  double today, stop, sum = 0.;

  if (!history || !history->background || !weyl || !out || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || !isfinite(k) || k <= 0. || count < 2 ||
      count != history->count)
    return 1;
  today = history->background[count - 1].eta;
  stop = today - policy_constants.camb_numerical.projection_today_margin;
  if (!isfinite(today) || !isfinite(last_scattering) ||
      !(last_scattering >= history->background[0].eta &&
	last_scattering < stop))
    return 1;
  for (size_t i = 1; i < count; ++i) {
    double left = history->background[i - 1].eta;
    double right = history->background[i].eta;
    double begin, end, a, b, slope;

    if (!isfinite(left) || left < 0. || !isfinite(right) || right <= left ||
	!isfinite(weyl[i - 1]) || !isfinite(weyl[i]))
      return 1;
    begin = fmax(left, last_scattering);
    end = fmin(right, stop);
    if (end <= begin)
      continue;
    slope = (weyl[i] - weyl[i - 1]) / (right - left);
    if (lensing_integrand(ell, k, begin, today, last_scattering,
			  weyl[i - 1] + (begin - left) * slope, &a) ||
	lensing_integrand(ell, k, end, today, last_scattering,
			  weyl[i - 1] + (end - left) * slope, &b))
      return 1;
    sum += .5 * (end - begin) * (a + b);
  }
  if (!isfinite(sum))
    return 1;
  *out = sum;
  return 0;
}

int cmb_temperature_tt(const cosmology_t *cosmology, int ell,
		       const cmb_history_t *history, const double *k,
		       const transfer_power_t *power, size_t k_count,
		       const scalar_temperature_terms_t *terms,
		       scalar_tt_t *out)
{
  transfer_node_t *nodes;
  int rc = 1;

  if (!out || !terms || !history || !k || !power ||
      cosmology_validate(cosmology, sizeof *cosmology) || ell < 2 ||
      ell > ANGULAR_GRID_MAX_ELL || history->count < 2 || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES ||
      history->count > SIZE_MAX / k_count / sizeof *terms)
    return 1;
  nodes = calloc(k_count, sizeof *nodes);
  if (!nodes)
    return 1;
  for (size_t i = 0; i < k_count; ++i) {
    if (cmb_temperature_transfer((unsigned)ell, k[i], history,
				 terms + i * history->count, history->count,
				 &nodes[i].scalar_t))
      goto out_free;
  }
  rc = integrate_tt(cosmology, ell, k, power, nodes, k_count, out);
out_free:
  free(nodes);
  return rc;
}
