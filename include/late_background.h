#ifndef LATE_BACKGROUND_H
#define LATE_BACKGROUND_H
#include <constants.h>
#include <angular_transfer.h>
#define LATE_ABI 1
/* Flat Lambda model, post-annihilation thermal radiation, one massive
 * neutrino species if sum_mnu>0; residual N_eff-1 is massless. */
typedef struct {
  double hubble, omega_b, omega_c, temperature, neff, sum_mnu;
} late_cosmology_t;
typedef struct {
  double omega_gamma, omega_nu_massless, omega_nu_massive_today, omega_lambda;
  double neutrino_temperature_ev, hydrogen_density_factor_m3;
} late_summary_t;
/* Densities and pressure in units of rho_crit(h=1)c^2; eta and sound
 * horizon in Mpc, H in km/s/Mpc, age in Gyr. */
typedef struct {
  double a, hubble, conformal_hubble, eta, age_gyr, sound_horizon, chi,
      angular_distance;
  double rho_gamma, rho_b, rho_c, rho_nu, p_nu, rho_lambda, sound_speed_over_c;
} late_point_t;
typedef struct {
  double a, xe, baryon_temperature, electron_density_m3, opacity_mpc_inv;
  double tau, transmission, visibility_mpc_inv;
} thermo_point_t;
EXPORT_API int late_abi(void);
EXPORT_API int late_from_transfer(const cosmology_t *in, size_t size,
				  late_cosmology_t *out, size_t outsize);
/* a strictly increasing, >=1e-12 and <=1; final node exactly 1.
 * Caller owns arrays. No I/O. Failed calls must discard outputs. */
EXPORT_API int late_background(const late_cosmology_t *c, size_t size,
			       const double *a, size_t n,
			       late_summary_t *summary, size_t summarysize,
			       late_point_t *out, size_t outsize);
/* Supplied x_e=n_e/n_H and T_b in kelvin on the same axis. Interpolate x_e
 * linearly in log(a); integrate tau to today. Y is helium mass fraction.
 * Caller owns all arrays and must discard out after a failed call.
 * The supplied history controls the optical depth. */
EXPORT_API int late_thermodynamics(const late_cosmology_t *c, size_t size,
				   double Y, const double *a, const double *xe,
				   const double *tb, size_t n,
				   thermo_point_t *out, size_t outsize);
/** Compute a flat background with w(a)=w0+wa*(1-a). Arguments and
 * return values follow late_background. The rho_lambda column gives
 * the time-dependent dark energy density and omega_lambda its value today.
 */
int camb_late_background_cpl(const late_cosmology_t *cosmology, double w0,
			     double wa, const double *a, size_t count,
			     late_summary_t *summary, late_point_t *out);

EXPORT_API int late_check(double *max_analytic_relative_error,
			  double *max_thermo_relative_error,
			  double *max_massive_limit_relative_error);
#endif
