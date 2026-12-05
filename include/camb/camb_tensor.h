#ifndef CAMB_TENSOR_H
#define CAMB_TENSOR_H

#include <camb/camb_neutrino.h>
#include <cmb/cmb_projection.h>

typedef struct {
  double metric, shear;
} camb_tensor_metric_t;

typedef struct {
  double conformal_hubble, opacity;
  double photon_density, massless_density; /* 8 pi G a^2 rho in Mpc^-2 */
  double massive_shear; /* Additive weighted stress in the same units. */
} camb_tensor_background_t;

typedef struct {
  const double *temperature, *electric, *magnetic, *massless;
  size_t photons, polarization, neutrinos;
} camb_tensor_hierarchy_t;

typedef struct {
  double *temperature, *electric, *magnetic, *massless;
} camb_tensor_derivatives_t;

typedef struct {
  double shear, polter;
} camb_tensor_source_t;

/* Tensor k is sqrt(q^2-3K). Unit initial tensor amplitude. The massless
 * array contains the seeded quadrupole and octupole, in that order.
 */
int camb_tensor_initial(const camb_neutrino_mode_t *mode, double eta,
			double relativistic_neutrino_fraction,
			camb_tensor_metric_t *metric, double massless[2]);

/* Every hierarchy row begins at ell=2. During tight coupling, photon
 * and polarization rows may be omitted. Inputs and outputs do not overlap.
 */
int camb_tensor_rhs(const camb_neutrino_mode_t *mode,
		    const camb_tensor_background_t *background,
		    const camb_tensor_metric_t *metric,
		    const camb_tensor_hierarchy_t *hierarchy,
		    int tight_coupling, camb_tensor_metric_t *metric_dot,
		    const camb_tensor_derivatives_t *derivatives,
		    camb_tensor_source_t *source);

/* A resolved massive-neutrino momentum bin, or a massless row at speed=1. */
int camb_tensor_neutrino_rhs(const camb_neutrino_mode_t *mode, double speed,
			     double shear, const double *moments, size_t count,
			     double *out);

/* Project flat-space tensor source samples to T/E/B coefficients for
 * angular_integrate, including CAMB's total tensor power normalization.
 * Only the tensor fields of out are assigned.
 */
int camb_tensor_transfer(unsigned ell, double k, const cmb_history_t *history,
			 const camb_tensor_source_t *source, size_t count,
			 transfer_node_t *out);

/* Evolve unit tensors on the supplied flat background. The caller supplies
 * history->count output rows. The earliest time must satisfy k*eta <= 0.1.
 */
int camb_tensor_evolve(const cmb_cosmology_t *cosmology,
		       const cmb_history_t *history, double k,
		       double step_scale, camb_tensor_source_t *source);

/* Paired tensor-only spectra over the requested k band. Only the two
 * tensor columns of power are used. Caller owns ell_count output rows.
 */
int camb_tensor_spectra(const cmb_cosmology_t *cosmology,
			const cmb_history_t *history, const int *ells,
			size_t ell_count, const double *k,
			const transfer_power_t *power, size_t k_count,
			double step_scale, angular_result_t *out);

#endif
