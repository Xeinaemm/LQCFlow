#include <cmb/cmb_projection.h>
#include <math.h>
#include <stdio.h>

static int temperature_sources(void)
{
  const cosmology_t cosmology = {67.4,	.0224, .120,   .054,  .06,
				 3.046, 0.,    2.1e-9, 2.7255};
  const double k[] = {.1, .2, .4};
  const transfer_power_t powers[] = {
      {2e-9, 1e-10, 1e-9, 1e-10},
      {2e-9, 1e-10, 1e-9, 1e-10},
      {2e-9, 1e-10, 1e-9, 1e-10},
  };
  late_point_t background[] = {{.eta = 0.}, {.eta = 2.}};
  thermo_point_t thermo[] = {
      {.visibility_mpc_inv = 1., .transmission = .5},
      {.visibility_mpc_inv = 1., .transmission = 1.},
  };
  cmb_history_t history = {
      .count = 2, .background = background, .thermo = thermo};
  scalar_temperature_terms_t terms[] = {
      {0}, {.quadrupole = -.5}, {0}, {.quadrupole = -.5},
      {0}, {.quadrupole = -.5},
  };
  double value, j, temperature = cosmology.temperature * 1e6;
  double expected =
      4. * acos(-1.) * 1e-9 * .01 * log(4.) * temperature * temperature;
  scalar_tt_t pair;

  /* At the observer j_2 = j'_2 = 0 and j''_2 = 2/15. */
  if (cmb_temperature_transfer(2, 1., &history, terms, 2, &value) ||
      fabs(value - .1) > 1e-14)
    return 1;
  if (cmb_temperature_tt(&cosmology, 2, &history, k, powers, 3, terms, &pair) ||
      fabs(pair.gr_tt / expected - 1.) > 1e-13 ||
      fabs(pair.lqc_tt / expected - 2.) > 1e-13)
    return 1;
  terms[0].integrated_potential = 2.;
  terms[1].quadrupole = 0.;
  if (cmb_temperature_transfer(2, 1., &history, terms, 2, &value) ||
      cmb_spherical_bessel(2, 2., &j) || fabs(value - j) > 1e-14)
    return 1;
  return 0;
}

static int lensing_source(void)
{
  enum { count = 1025 };
  const double source_time = 2.003, today = 10., k = 1e-5;
  const double distance = today - source_time, cut = .1;
  late_point_t axis[count] = {{0}};
  double weyl[count], projection;
  cmb_history_t history = {.background = axis, .count = count};

  for (size_t i = 0; i < count; ++i) {
    axis[i].eta = today * i / (count - 1);
    weyl[i] = -.5;
  }
  /* With constant Weyl and j_2(x) ~ x^2/15, the kernel reduces
	 * to k^2 chi(1-chi/distance)/15 between cut and distance.
	 */
  double expected = (k * k / 15.) * (distance * distance / 6. - cut * cut / 2. +
				     cut * cut * cut / (3. * distance));

  if (cmb_lensing_transfer(2, k, &history, source_time, weyl, count,
			   &projection) ||
      fabs(projection / expected - 1.) > 4e-6)
    return 1;
  return 0;
}

int main(void)
{
  static const struct {
    unsigned ell;
    double x, expected;
  } reference[] = {
      {0, 0., 1.},
      {1, 0., 0.},
      {2, .49, .015733976546340955},
      {20, 19., .02523614941563504},
      {32, 3.141592653589793, 1.0317527082756382e-30},
      {100, 50., 1.0190122629310622e-22},
      {100, 100., .010880477011438348},
      {2500, 2499., .0007427998836896923},
      {2500, 2600., .00023034980511248701},
  };
  double eta[1025], source[1025], value;
  size_t count = sizeof eta / sizeof eta[0];

  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    double expected = reference[i].expected;

    if (cmb_spherical_bessel(reference[i].ell, reference[i].x, &value) ||
	fabs(value - expected) > 2e-11 * fabs(expected)) {
      fprintf(stderr,
	      "Spherical Bessel reference failed at ell=%u, "
	      "x=%g\n",
	      reference[i].ell, reference[i].x);
      return 1;
    }
  }
  for (size_t i = 0; i < count; ++i) {
    eta[i] = 2. * i / (count - 1);
    source[i] = 2. - eta[i];
  }
  if (cmb_project_source(0, 1., 2., eta, source, count, &value) ||
      fabs(value - (1. - cos(2.))) > 5e-7)
    return 1;
  {
    const cosmology_t cosmology = {67.4,  .0224, .120,	 .054,	.06,
				   3.046, 0.,	 2.1e-9, 2.7255};
    const double times[] = {0., 1., 2.}, k[] = {.1, .2, .4};
    const double sources[] = {1., 1., 1., 1., 1., 1., 1., 1., 1.};
    const transfer_power_t powers[] = {
	{2e-9, 1e-10, 1e-9, 1e-10},
	{2e-9, 1e-10, 1e-9, 1e-10},
	{2e-9, 1e-10, 1e-9, 1e-10},
    };
    scalar_tt_t pair;

    if (cmb_scalar_tt(&cosmology, 2, times, 3, k, powers, 3, sources, &pair) ||
	!(pair.gr_tt > 0.) || fabs(pair.lqc_tt / pair.gr_tt - 2.) > 1e-13)
      return 1;
  }
  eta[1] = eta[0];
  if (!cmb_project_source(0, 1., 2., eta, source, count, &value))
    return 1;
  if (temperature_sources() || lensing_source())
    return 1;
  puts("Pure-C spherical Bessel and scalar projection checks passed");
  return 0;
}
