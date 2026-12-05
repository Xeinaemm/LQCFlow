#include <camb/camb_tensor.h>
#include <math.h>
#include <stdlib.h>

static int integrated_tensor(void)
{
  const cmb_cosmology_t cosmology = {67.4,  .0224, .12,	   .054, .06,
				     3.046, .245,  2.7255, 1.};
  const double k[] = {.001, .0015, .002};
  const transfer_power_t powers[] = {
      {0., 2e-10, 0., 1e-10},
      {0., 2e-10, 0., 1e-10},
      {0., 2e-10, 0., 1e-10},
  };
  const int ells[] = {4, 8};
  cmb_history_t history = {0};
  angular_result_t coarse[2], fine[2];
  int rc = 1;

  if (cmb_history_build(&cosmology, 1001, &history) ||
      camb_tensor_spectra(&cosmology, &history, ells, 2, k, powers, 3, 1.,
			  coarse) ||
      camb_tensor_spectra(&cosmology, &history, ells, 2, k, powers, 3, .5,
			  fine))
    goto out_free;
  for (size_t i = 0; i < 2; ++i) {
    angular_power_t gr = fine[i].gr_cl, lqc = fine[i].lqc_cl;

    if (!(gr.tt > 0.) || !(gr.ee > 0.) || !(gr.bb > 0.) || gr.te == 0. ||
	fabs(coarse[i].gr_cl.tt / gr.tt - 1.) > 1e-3 ||
	fabs(coarse[i].gr_cl.bb / gr.bb - 1.) > 1e-3 ||
	fabs(lqc.tt / gr.tt - 2.) > 1e-13 ||
	fabs(lqc.ee / gr.ee - 2.) > 1e-13 ||
	fabs(lqc.bb / gr.bb - 2.) > 1e-13 || fabs(lqc.te / gr.te - 2.) > 1e-13)
      goto out_free;
  }
  rc = 0;
out_free:
  cmb_history_release(&history);
  return rc;
}

static int camb_transfer_reference(void)
{
  /* CAMB 1.6.6 CTransTens, accuracy and lAccuracyBoost=2, with
	 * massless neutrinos. Both solvers disable reionization.
	 * CAMB raw transfers are normalized to the shared C angular convention.
	 */
  static const struct {
    unsigned ell;
    double k, t, e, b;
  } reference[] = {
      {4, .00098976336834141645, -.0010685597548318623, -9.2555088101678931e-6,
       -1.1221241035262246e-6},
      {4, .0029848130934611106, 9.0430876438073442e-5, 1.4108177047721281e-5,
       -1.9202871473151726e-5},
      {12, .0080018393569382951, -2.3551703116315576e-5, 3.6682697910951875e-5,
       2.9032288328514959e-6},
  };
  const cmb_cosmology_t cosmology = {67.4,  .0224, .12,	   0., 0.,
				     3.046, .245,  2.7255, 1.};
  cmb_history_t history = {0};
  camb_tensor_source_t *samples = NULL;
  int rc = 1;

  if (cmb_history_build_early(&cosmology, 4001, 1e-8, 800, &history))
    goto out_free;
  samples = calloc(history.count, sizeof *samples);
  if (!samples)
    goto out_free;
  for (size_t i = 0; i < sizeof reference / sizeof reference[0]; ++i) {
    transfer_node_t transfer = {0};

    if (camb_tensor_evolve(&cosmology, &history, reference[i].k, .5, samples) ||
	camb_tensor_transfer(reference[i].ell, reference[i].k, &history,
			     samples, history.count, &transfer) ||
	fabs(transfer.tensor_t - reference[i].t) > 2e-5 ||
	fabs(transfer.tensor_e - reference[i].e) > 4e-7 ||
	fabs(transfer.tensor_b - reference[i].b) > 5e-7)
      goto out_free;
  }
  rc = 0;
out_free:
  free(samples);
  cmb_history_release(&history);
  return rc;
}

int main(void)
{
  const camb_neutrino_mode_t mode = {.3, 0., .1};
  const camb_tensor_background_t background = {.2, .5, .04, .02, .001};
  const camb_tensor_metric_t state = {.5, .1};
  const double photon[] = {.04, .01}, e[] = {.02, .03}, b[] = {.01, -.01};
  const double massless[] = {.05, .01};
  const camb_tensor_hierarchy_t hierarchy = {photon, e, b, massless, 2, 2, 2};
  double photon_dot[2], e_dot[2], b_dot[2], massless_dot[2], initial_nu[2];
  camb_tensor_metric_t initial, metric_dot;
  camb_tensor_source_t source;
  const camb_tensor_derivatives_t dot = {photon_dot, e_dot, b_dot,
					 massless_dot};

  if (camb_tensor_initial(&mode, .1, 0., &initial, initial_nu) ||
      initial.metric != 1. || fabs(initial.shear - .01) > 1e-14 ||
      fabs(initial_nu[0] - .00008) > 1e-14)
    return 1;
  if (camb_tensor_rhs(&mode, &background, &state, &hierarchy, 0, &metric_dot,
		      &dot, &source) ||
      fabs(metric_dot.metric + .03) > 1e-14 ||
      fabs(metric_dot.shear - .098) > 1e-14 ||
      fabs(source.polter - .016) > 1e-14 ||
      fabs(photon_dot[0] - .003) > 1e-14 ||
      fabs(photon_dot[1] - .025) > 1e-14 ||
      fabs(e_dot[0] + .0016666666666666667) > 1e-14 ||
      fabs(b_dot[0] + .008444444444444444) > 1e-14 ||
      fabs(massless_dot[0] - .015) > 1e-14)
    return 1;
  if (camb_tensor_neutrino_rhs(&mode, .5, state.shear, massless, 2,
			       massless_dot) ||
      fabs(massless_dot[0] - .0155) > 1e-14 ||
      fabs(massless_dot[1] - .0165) > 1e-14)
    return 1;

  /* Only the observer sample has a source. The tensor ell=2 limits are
	 * j_2/x^2=1/15, the E kernel=4/5, and the B kernel=0.
	 */
  late_point_t axis[2] = {{.eta = 1.}, {.eta = 3.}};
  thermo_point_t thermo[2] = {{0},
			      {.transmission = 1., .visibility_mpc_inv = 1.}};
  cmb_history_t history = {.count = 2, .background = axis, .thermo = thermo};
  const camb_tensor_source_t samples[] = {{0}, {.shear = .5, .polter = .4}};
  transfer_node_t transfer = {.scalar_t = 1.};

  if (camb_tensor_transfer(2, 1., &history, samples, 2, &transfer) ||
      fabs(transfer.tensor_t - sqrt(24.) / 48.) > 1e-14 ||
      fabs(transfer.tensor_e - .15) > 1e-14 || transfer.tensor_b != 0. ||
      transfer.scalar_t != 1.)
    return 1;
  return integrated_tensor() || camb_transfer_reference();
}
