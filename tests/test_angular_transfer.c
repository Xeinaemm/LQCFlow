/* Independent analytic fixtures: no observed sky, no Boltzmann solver. */
#include <angular_transfer.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define PI 3.14159265358979323846
static unsigned checks = 0;
#define CHECK(x)                                                               \
  do {                                                                         \
    ++checks;                                                                  \
    if (!(x)) {                                                                \
      fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #x);             \
      return 1;                                                                \
    }                                                                          \
  } while (0)
static int close_to(double a, double b, double relative)
{
  return fabs(a - b) <= relative * fabs(b);
}
int main(void)
{
  cosmology_t c = {67.4, .0224, .12, .054, .06, 3.046, 0., 2.1e-9, 2.7255};
  const size_t n = 101;
  double k[101];
  transfer_power_t p[101];
  transfer_node_t v[101];
  angular_result_t out;
  CHECK(angular_abi() == 1);
  CHECK(!cosmology_validate(&c, sizeof c));
  for (size_t i = 0; i < n; ++i) {
    k[i] = .001 * exp(4. * i / (n - 1));
    p[i] = (transfer_power_t){2e-9, 4e-13, 1e-9, 2e-13};
    v[i] = (transfer_node_t){1., -.5, .25, .5, .75};
  }
  CHECK(!angular_integrate(&c, sizeof c, 20, k, p, v, n, &out, sizeof out));
  double scale = 4. * PI * log(k[n - 1] / k[0]);
  double convert = 20. * 21. / (2. * PI) * pow(c.temperature * 1e6, 2.);
  CHECK(close_to(out.lqc_cl.tt, scale * (2e-9 + 4e-13 * .0625), 2e-14));
  CHECK(close_to(out.lqc_cl.ee, scale * (2e-9 * .25 + 4e-13 * .25), 2e-14));
  CHECK(close_to(out.lqc_cl.bb, scale * 4e-13 * .5625, 2e-14));
  CHECK(close_to(out.lqc_cl.te, scale * (-1e-9 + 4e-13 * .125), 2e-14));
  CHECK(out.lqc_cl.te < 0.);
  CHECK(close_to(out.gr_cl.tt, .5 * out.lqc_cl.tt, 2e-14));
  CHECK(close_to(out.lqc_dl.tt, convert * out.lqc_cl.tt, 2e-14));
  CHECK(close_to(out.gr_dl.te, convert * out.gr_cl.te, 2e-14));
  CHECK(out.grid_change < 2e-14);
  CHECK(out.gr_grid_change < 2e-14);
  CHECK(close_to(out.model_change, 1., 2e-14));
  /* Exact trapezoid for a linear integrand in log k. Scalar and tensor
	 * zero transfers are allowed; zero TE/BB require no artificial
	 * denominator. */
  for (size_t i = 0; i < n; ++i) {
    p[i].scalar = 1e-9 * (1. + 4. * i / (n - 1));
    p[i].gr_scalar = p[i].scalar;
    v[i] = (transfer_node_t){1., 0., 0., 0., 0.};
  }
  CHECK(!angular_integrate(&c, sizeof c, 2, k, p, v, n, &out, sizeof out));
  CHECK(close_to(out.lqc_cl.tt, 4. * PI * 12e-9, 2e-14));
  CHECK(out.lqc_cl.ee == 0. && out.lqc_cl.bb == 0. && out.lqc_cl.te == 0.);
  CHECK(out.model_change == 0.);
  /* Signed integrand crossing zero: nonzero T/E auto spectra and
	 * vanishing TE. */
  for (size_t i = 0; i < n; ++i) {
    p[i].scalar = p[i].gr_scalar = 1e-9;
    v[i].scalar_e = (double)i / 50. - 1.;
  }
  CHECK(!angular_integrate(&c, sizeof c, 2, k, p, v, n, &out, sizeof out));
  CHECK(fabs(out.lqc_cl.te) < 1e-21);
  CHECK(out.lqc_cl.ee > 0.);
  CHECK(out.grid_change > 0.);
  CHECK(angular_integrate(&c, sizeof c, 1, k, p, v, n, &out, sizeof out));
  CHECK(angular_integrate(&c, sizeof c, 2601, k, p, v, n, &out, sizeof out));
  CHECK(angular_integrate(&c, sizeof c, 2, k, p, v, n - 1, &out, sizeof out));
  CHECK(angular_integrate(&c, sizeof c, 2, k, p, v, n, &out, sizeof out - 1));
  CHECK(angular_integrate(&c, sizeof c - 1, 2, k, p, v, n, &out, sizeof out));
  c.curvature = .01;
  CHECK(cosmology_validate(&c, sizeof c));
  c.curvature = 0.;
  c.optical_depth = -.01;
  CHECK(cosmology_validate(&c, sizeof c));
  c.optical_depth = .054;
  c.temperature = NAN;
  CHECK(cosmology_validate(&c, sizeof c));
  c.temperature = 2.7255;
  double old = k[5];
  k[5] = k[4];
  CHECK(angular_integrate(&c, sizeof c, 2, k, p, v, n, &out, sizeof out));
  k[5] = old;
  p[6].scalar = 0.;
  CHECK(angular_integrate(&c, sizeof c, 2, k, p, v, n, &out, sizeof out));
  p[6].scalar = 1e-9;
  v[7].scalar_e = NAN;
  CHECK(angular_integrate(&c, sizeof c, 2, k, p, v, n, &out, sizeof out));
  v[7].scalar_e = 0.;
  v[7].scalar_e = 1e308;
  CHECK(angular_integrate(&c, sizeof c, 2, k, p, v, n, &out, sizeof out));
  /* Full non-diagonal covariance: L=[[2,0],[1,3]], residual=[2,4]
	 * whitened=[1,1], logdet(C)=2log(6). */
  double observed[2] = {3., 7.}, predicted[2] = {1., 3.},
	 lower[4] = {2., 0., 1., 3.}, logl;
  CHECK(!observation_gaussian(observed, predicted, lower, 2, &logl));
  CHECK(close_to(logl, -1. - log(6.) - log(2. * PI), 2e-14));
  lower[3] = 0.;
  CHECK(observation_gaussian(observed, predicted, lower, 2, &logl));
  lower[3] = 3.;
  lower[2] = NAN;
  CHECK(observation_gaussian(observed, predicted, lower, 2, &logl));
  CHECK(observation_gaussian(observed, predicted, lower, 0, &logl));
  double scores[804] = {0}, coarse;
  CHECK(!observation_calibration(scores, 804, 1, &logl));
  CHECK(fabs(logl - log(erf(5. / sqrt(2.)))) < 1e-8);
  CHECK(!observation_calibration(scores, 804, 2, &coarse));
  CHECK(fabs(logl - coarse) < 1e-8);
  for (size_t i = 0; i < 804; ++i)
    scores[i] = -1000.;
  CHECK(!observation_calibration(scores, 804, 1, &coarse));
  CHECK(fabs(coarse + 4000. - logl) < 1e-12);
  for (size_t i = 0; i < 804; ++i)
    scores[i] = -INFINITY;
  CHECK(!observation_calibration(scores, 804, 1, &logl));
  CHECK(logl == -INFINITY);
  scores[1] = INFINITY;
  CHECK(observation_calibration(scores, 804, 2, &logl));
  scores[1] = NAN;
  CHECK(observation_calibration(scores, 804, 2, &logl));
  CHECK(observation_calibration(scores, 803, 1, &logl));
  CHECK(observation_calibration(scores, 804, 3, &logl));
  printf("Angular/observational analytic fixture checks: %u passed\n", checks);
  return 0;
}
