#include <equations.h>
#include <float.h>
#include <late_model.h>
#include <math.h>
#include <string.h>
static int between(double x, double lo, double hi)
{
  return isfinite(x) && x >= lo && x <= hi;
}
static double critical100(void)
{
  double hubble = accepted_constants.units.hubble_100_km_s_mpc /
		  accepted_constants.megaparsec_km;

  return equation_critical_density_si(hubble,
				      accepted_constants.late.gravitation_si);
}
static double photon(double T)
{
  double C = accepted_constants.late.light_km_s *
	     accepted_constants.units.meters_per_km;
  return accepted_constants.cosmology.stefan_boltzmann_prefactor *
	 pow(accepted_constants.late.boltzmann_j_k * T,
	     accepted_constants.cosmology.blackbody_energy_temperature_power) /
	 (pow(accepted_constants.late.hbar_j_s, 3) * pow(C, 5)) / critical100();
}
static void massive(const late_model_t *m, double a, double *r, double *p)
{
  *r = 0.;
  *p = 0.;
  if (m->mass_ratio == 0.)
    return;
  double y = m->mass_ratio * a, energy = 0., pressure = 0.;
  for (size_t i = 0; i < NEUTRINO_NODES; ++i) {
    double q = m->q[i], e = sqrt(q * q + y * y);
    energy += m->weight[i] * e;
    pressure += m->weight[i] * q * q / e;
  }
  *r = m->nu_scale * energy;
  *p = m->nu_scale * pressure / 3.;
}
int late_model_init(const late_cosmology_t *c, size_t size, late_model_t *m)
{
  if (!c || size != sizeof *c || !between(c->hubble, .01, 1000.) ||
      !between(c->omega_b, 0., 100.) || !between(c->omega_c, 0., 100.) ||
      !between(c->temperature, .1, 100.) || !between(c->neff, 0., 10.) ||
      !between(c->sum_mnu, 0., 10.) || (c->sum_mnu > 0. && c->neff < 1.))
    return 1;
  memset(m, 0, sizeof *m);
  m->c = *c;
  m->w0 = -1.;
  m->omega_m = c->omega_b + c->omega_c;
  double tr = pow(accepted_constants.cosmology.neutrino_temp_ratio_4_11,
		  1. / 3.),
	 fnu = equation_neutrino_photon_density_ratio(),
	 i3 = accepted_constants.cosmology.neutrino_entropy_integral_i3;
  m->s.omega_gamma = photon(c->temperature);
  m->s.neutrino_temperature_ev = accepted_constants.late.boltzmann_j_k *
				 c->temperature * tr /
				 accepted_constants.late.electronvolt_j;
  m->s.omega_nu_massless =
      m->s.omega_gamma * fnu * (c->neff - (c->sum_mnu > 0. ? 1. : 0.));
  m->s.hydrogen_density_factor_m3 =
      critical100() * c->omega_b / accepted_constants.late.proton_mass_kg;
  if (c->sum_mnu > 0.) {
    /* Segment the origin and exponential tail. Distribution per
	 * thermal species is q^2/(exp(q)+1); omit tail q>50 (negligible
	 * here). */
    size_t k = 0;
    m->mass_ratio = c->sum_mnu / m->s.neutrino_temperature_ev;
    m->nu_scale = m->s.omega_gamma * fnu / i3;
    for (size_t j = 0; j < NEUTRINO_SEGMENTS; ++j) {
      double mid = .5 * (policy_constants.quadrature.neutrino_edges[j] +
			 policy_constants.quadrature.neutrino_edges[j + 1]),
	     half = .5 * (policy_constants.quadrature.neutrino_edges[j + 1] -
			  policy_constants.quadrature.neutrino_edges[j]);
      for (size_t i = 0; i < GAUSS_HALF_NODES; ++i)
	for (int sign = -1; sign <= 1; sign += 2) {
	  double q =
	      mid + sign * half * policy_constants.quadrature.gauss_nodes[i];
	  m->q[k] = q;
	  m->weight[k] = half * policy_constants.quadrature.gauss_weights[i] *
			 q * q / (exp(q) + 1.);
	  ++k;
	}
    }
    double p;
    massive(m, 1., &m->s.omega_nu_massive_today, &p);
  }
  double h = c->hubble / accepted_constants.units.hubble_100_km_s_mpc,
	 used = m->s.omega_gamma + m->s.omega_nu_massless +
		m->s.omega_nu_massive_today + m->omega_m;
  m->s.omega_lambda = h * h - used;
  if (m->s.omega_lambda < 0.) {
    if (m->s.omega_lambda < -32. * DBL_EPSILON * h * h)
      return 1;
    m->s.omega_lambda = 0.;
  }
  return 0;
}
/** Return a^4 times the dark-energy density in critical-density units. */
static double scaled_dark_energy(const late_model_t *model, double a)
{
  if (model->w0 == -1. && model->wa == 0.)
    return model->s.omega_lambda * (a * a) * (a * a);
  if (model->s.omega_lambda == 0. || a == 0.)
    return 0.;
  return model->s.omega_lambda *
	 equation_cpl_density_scaled_a4(a, model->w0, model->wa);
}

/* Q=a^4(H/100)^2, with no division by tiny scale factors. */
static double Q(const late_model_t *m, double a, double *nu, double *pnu)
{
  double r, p;
  massive(m, a, &r, &p);
  *nu = r + m->s.omega_nu_massless;
  *pnu = p + m->s.omega_nu_massless / 3.;
  return m->s.omega_gamma + *nu + m->omega_m * a + scaled_dark_energy(m, a);
}
double late_hubble_s(const late_model_t *model, double a)
{
  double r, p;
  double hubble = accepted_constants.units.hubble_100_km_s_mpc *
		  sqrt(Q(model, a, &r, &p)) / (a * a);

  return equation_hubble_per_second(hubble);
}
static double sound(const late_model_t *m, double a)
{
  return 1. /
	 sqrt(3. *
	      (1. + accepted_constants.cosmology.baryon_photon_sound_factor *
			m->c.omega_b * a / m->s.omega_gamma));
}
static double deta(const late_model_t *m, double a)
{
  double r, p;
  return (accepted_constants.late.light_km_s /
	  accepted_constants.units.hubble_100_km_s_mpc) /
	 sqrt(Q(m, a, &r, &p));
}
int late_axis_invalid(const double *a, size_t n)
{
  if (!a || n < 2 || n > LATE_BG_MAX_NODES || a[n - 1] != 1.)
    return 1;
  for (size_t i = 0; i < n; ++i)
    if (!between(a[i], policy_constants.late_grid.minimum_scale_factor, 1.) ||
	(i && a[i] <= a[i - 1]))
      return 1;
  return 0;
}
/* Integrate eta, ct and sound horizon from zero. Subdivide broad cells
 * deterministically in scale factor to resolve radiation/matter transitions. */
static void interval(const late_model_t *m, double lo, double hi, double v[3])
{
  while (lo < hi) {
    double end =
	lo == 0. ? fmin(hi, policy_constants.late_grid.minimum_scale_factor)
		 : fmin(hi, lo * policy_constants.late_grid.maximum_cell_ratio);
    if (end <= lo)
      end = hi;
    double mid = .5 * (lo + end), half = .5 * (end - lo);
    for (size_t j = 0; j < GAUSS_HALF_NODES; ++j)
      for (int sign = -1; sign <= 1; sign += 2) {
	double a = mid +
		   sign * half * policy_constants.quadrature.gauss_nodes[j],
	       d = half * policy_constants.quadrature.gauss_weights[j] *
		   deta(m, a);
	v[0] += d;
	v[1] += a * d;
	v[2] += sound(m, a) * d;
      }
    lo = end;
  }
}
int late_abi(void) { return LATE_ABI; }
int late_from_transfer(const cosmology_t *c, size_t size, late_cosmology_t *out,
		       size_t outsize)
{
  if (!c || size != sizeof *c || !out || outsize != sizeof *out ||
      c->curvature != 0.)
    return 1;
  late_cosmology_t v = {
      c->hubble,      c->baryon_density,  c->dark_matter_density,
      c->temperature, c->neutrino_number, c->neutrino_mass};
  late_model_t m;
  if (late_model_init(&v, sizeof v, &m))
    return 1;
  *out = v;
  return 0;
}
/** Evaluate observables with the initialized expansion model. */
static int background(const late_cosmology_t *c, size_t size, const double *a,
		      size_t n, late_summary_t *summary, size_t summarysize,
		      late_point_t *out, size_t outsize, double w0, double wa)
{
  late_model_t m;
  if (!summary || summarysize != sizeof *summary || !out ||
      outsize != sizeof *out || late_axis_invalid(a, n) || !isfinite(w0) ||
      !isfinite(wa) || !(w0 + wa <= 0.) || late_model_init(c, size, &m))
    return 1;
  m.w0 = w0;
  m.wa = wa;
  double v[3] = {0., 0., 0.}, lo = 0.;
  for (size_t i = 0; i < n; ++i) {
    double x = a[i], a2 = x * x, a4 = a2 * a2, r, p,
	   hub = accepted_constants.units.hubble_100_km_s_mpc *
		 sqrt(Q(&m, x, &r, &p)) / a2;
    interval(&m, lo, x, v);
    lo = x;
    out[i] =
	(late_point_t){x,
		       hub,
		       x * hub / accepted_constants.late.light_km_s,
		       v[0],
		       v[1] * accepted_constants.megaparsec_km /
			   (accepted_constants.late.light_km_s *
			    accepted_constants.late.seconds_per_gyr),
		       v[2],
		       0.,
		       0.,
		       m.s.omega_gamma / a4,
		       m.c.omega_b / (a2 * x),
		       m.c.omega_c / (a2 * x),
		       r / a4,
		       p / a4,
		       w0 == -1. && wa == 0. ? m.s.omega_lambda
					     : scaled_dark_energy(&m, x) / a4,
		       sound(&m, x)};
    if (!isfinite(hub) || !isfinite(v[0]) || !isfinite(v[1]) ||
	!isfinite(v[2]) ||
	(i && (v[0] <= out[i - 1].eta || out[i].age_gyr <= out[i - 1].age_gyr ||
	       v[2] <= out[i - 1].sound_horizon)))
      return 1;
  }
  for (size_t i = 0; i < n; ++i) {
    out[i].chi = out[n - 1].eta - out[i].eta;
    out[i].angular_distance = a[i] * out[i].chi;
  }
  *summary = m.s;
  return 0;
}

int late_background(const late_cosmology_t *c, size_t size, const double *a,
		    size_t n, late_summary_t *summary, size_t summarysize,
		    late_point_t *out, size_t outsize)
{
  return background(c, size, a, n, summary, summarysize, out, outsize, -1., 0.);
}

int camb_late_background_cpl(const late_cosmology_t *cosmology, double w0,
			     double wa, const double *a, size_t count,
			     late_summary_t *summary, late_point_t *out)
{
  return background(cosmology, sizeof *cosmology, a, count, summary,
		    sizeof *summary, out, sizeof *out, w0, wa);
}
int camb_late_thermodynamics_model(const late_model_t *model, double Y,
				   const double *a, const double *xe,
				   const double *tb, size_t n,
				   thermo_point_t *out)
{
  if (!model || !out || !xe || !tb || late_axis_invalid(a, n) ||
      !between(Y, 0., .5))
    return 1;
  late_model_t m = *model;
  double xmax = 1. + accepted_constants.atomic.helium_nuclear_charge *
			 helium_to_hydrogen_number_ratio(Y),
	 n0 = m.s.hydrogen_density_factor_m3 * hydrogen_mass_fraction(Y),
	 scale = n0 * accepted_constants.late.thomson_area_m2 *
		 (accepted_constants.megaparsec_km *
		  accepted_constants.units.meters_per_km);
  for (size_t i = 0; i < n; ++i) {
    if (!between(xe[i], 0., xmax) || !isfinite(tb[i]) || tb[i] <= 0.)
      return 1;
    double x = a[i];
    out[i] = (thermo_point_t){
	x,  xe[i], tb[i], n0 * xe[i] / (x * x * x), scale * xe[i] / (x * x),
	0., 0.,	   0.};
  }
  double tau = 0.;
  for (size_t i = n; i-- > 0;) {
    if (i + 1 < n) {
      double l0 = log(a[i]), l1 = log(a[i + 1]), lo = l0;
      if (l1 <= l0)
	return 1;
      while (lo < l1) {
	double hi =
	    fmin(l1, lo + policy_constants.late_grid.maximum_thermo_log_step);
	if (hi <= lo)
	  hi = l1;
	double mid = .5 * (lo + hi), half = .5 * (hi - lo);
	for (size_t j = 0; j < GAUSS_HALF_NODES; ++j)
	  for (int sign = -1; sign <= 1; sign += 2) {
	    double l = mid +
		       sign * half * policy_constants.quadrature.gauss_nodes[j],
		   x = exp(l), w = (l - l0) / (l1 - l0),
		   e = (1. - w) * xe[i] + w * xe[i + 1];
	    tau += half * policy_constants.quadrature.gauss_weights[j] * scale *
		   e * deta(&m, x) / x;
	  }
	lo = hi;
      }
    }
    out[i].tau = tau;
    out[i].transmission = exp(-tau);
    out[i].visibility_mpc_inv = out[i].opacity_mpc_inv * out[i].transmission;
    if (!isfinite(tau) || tau < 0. || !isfinite(out[i].visibility_mpc_inv))
      return 1;
  }
  return 0;
}
int late_thermodynamics(const late_cosmology_t *c, size_t size, double y,
			const double *a, const double *xe, const double *tb,
			size_t count, thermo_point_t *out, size_t outsize)
{
  late_model_t model;

  if (outsize != sizeof *out || late_model_init(c, size, &model))
    return 1;
  return camb_late_thermodynamics_model(&model, y, a, xe, tb, count, out);
}

static double rel(double x, double y) { return fabs(x - y) / fabs(y); }
int late_check(double *err, double *terr, double *merr)
{
  if (!err || !terr || !merr)
    return 1;
  *err = 0.;
  *terr = 0.;
  *merr = 0.;
  /* Exact radiation-only background and constant ionization in a
 * radiation+matter fixture (independent zero-opacity and endpoint
 * checks). */
  const double *a = policy_constants.self_check.late_a_grid;
  late_point_t p[4];
  late_summary_t s;
  late_cosmology_t c = {
      0., 0., 0., accepted_constants.planck_baseline.temperature, 0., 0.};
  c.hubble = accepted_constants.units.hubble_100_km_s_mpc *
	     sqrt(photon(c.temperature));
  if (late_background(&c, sizeof c, a, 4, &s, sizeof s, p, sizeof *p))
    return 1;
  for (size_t i = 0; i < 4; ++i) {
    double e = accepted_constants.late.light_km_s / c.hubble * a[i],
	   t = e * a[i] * .5 * accepted_constants.megaparsec_km /
	       (accepted_constants.late.light_km_s *
		accepted_constants.late.seconds_per_gyr);
    *err = fmax(*err, fmax(rel(p[i].eta, e),
			   fmax(rel(p[i].age_gyr, t),
				rel(p[i].sound_horizon, e / sqrt(3.)))));
  }
  c.omega_b = accepted_constants.planck_baseline.omega_b;
  c.omega_c = accepted_constants.planck_baseline.omega_c;
  c.neff = accepted_constants.planck_baseline.neutrino_number;
  double r = photon(c.temperature) *
	     (1. + equation_neutrino_photon_density_ratio() * c.neff),
	 m = c.omega_b + c.omega_c;
  c.hubble = accepted_constants.units.hubble_100_km_s_mpc * sqrt(r + m);
  if (late_background(&c, sizeof c, a, 4, &s, sizeof s, p, sizeof *p))
    return 1;
  for (size_t i = 0; i < 4; ++i) {
    double e = (accepted_constants.late.light_km_s /
		accepted_constants.units.hubble_100_km_s_mpc) *
	       2. * a[i] / (sqrt(r + m * a[i]) + sqrt(r));
    *err = fmax(*err, rel(p[i].eta, e));
  }
  double xe[4] = {0., 0., 0., 0.}, tb[4];
  for (size_t i = 0; i < 4; ++i)
    tb[i] = policy_constants.self_check.late_thermo_temp_k;
  thermo_point_t th[4];
  if (late_thermodynamics(&c, sizeof c,
			  accepted_constants.planck_baseline.helium_y, a, xe,
			  tb, 4, th, sizeof *th))
    return 1;
  for (size_t i = 0; i < 4; ++i)
    if (th[i].tau != 0. || th[i].visibility_mpc_inv != 0. ||
	th[i].transmission != 1.)
      return 1;
  /* Fully ionized constant x_e: independent analytic primitive of
 * integral da/(a^2 sqrt(r+m a)) for radiation+matter. */
  for (size_t i = 0; i < 4; ++i)
    xe[i] = 1.;
  if (late_thermodynamics(&c, sizeof c,
			  accepted_constants.planck_baseline.helium_y, a, xe,
			  tb, 4, th, sizeof *th))
    return 1;
  /* Integral in u=1/a: sqrt(u)/(sqrt(r*u+m)), primitive
 * sqrt(u)*sqrt(r*u+m)/r - m*asinh(sqrt(r*u/m))/r^(3/2). */
  double factor =
      critical100() * c.omega_b / accepted_constants.late.proton_mass_kg *
      hydrogen_mass_fraction(accepted_constants.planck_baseline.helium_y) *
      accepted_constants.late.thomson_area_m2 *
      accepted_constants.megaparsec_km *
      accepted_constants.units.meters_per_km *
      accepted_constants.late.light_km_s /
      accepted_constants.units.hubble_100_km_s_mpc;
  double base = sqrt(r + m) / r - m * asinh(sqrt(r / m)) / (r * sqrt(r));
  for (size_t i = 0; i < 3; ++i) {
    double u = 1. / a[i], f = sqrt(u) * sqrt(r * u + m) / r -
			      m * asinh(sqrt(r * u / m)) / (r * sqrt(r));
    *terr = fmax(*terr, rel(th[i].tau, factor * (f - base)));
  }
  if (*err > policy_constants.self_check.late_distance_tol ||
      *terr > policy_constants.self_check.late_thermo_tol || th[3].tau != 0. ||
      th[3].transmission != 1.)
    return 1;
  /* The momentum integral approaches relativistic pressure rho/3 early
 * and becomes pressure-suppressed as the massive species cools. */
  c = (late_cosmology_t){accepted_constants.planck_baseline.hubble,
			 accepted_constants.planck_baseline.omega_b,
			 accepted_constants.planck_baseline.omega_c,
			 accepted_constants.planck_baseline.temperature,
			 accepted_constants.planck_baseline.neutrino_number,
			 accepted_constants.planck_baseline.neutrino_mass};
  const double ma[3] = {
      policy_constants.self_check.late_check_massive_early_a,
      accepted_constants.planck_baseline.recombination_scale_factor, 1.};
  if (late_background(&c, sizeof c, ma, 3, &s, sizeof s, p, sizeof *p))
    return 1;
  double early = p[0].p_nu / p[0].rho_nu;
  double mid = p[1].p_nu / p[1].rho_nu;
  double late = p[2].p_nu / p[2].rho_nu;
  *merr = fmax(rel(early, 1. / 3.), rel(p[2].hubble, c.hubble));
  return *merr > policy_constants.self_check.late_massive_tol ||
	 !(0. < late && late < mid && mid < early);
}
