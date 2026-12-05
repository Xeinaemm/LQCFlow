#ifndef CMB_HISTORY_H
#define CMB_HISTORY_H

#include <cmb.h>
#include <late_background.h>

typedef struct {
  size_t count;
  late_summary_t summary;
  late_point_t *background;
  thermo_point_t *thermo;
  double reionization_redshift;
  double reionization_tau;
  int dynamical_dark_energy;
  double dark_energy_w0, dark_energy_wa;
} cmb_history_t;

/* The shared default grid size is
 * policy_constant_values.cmb_history.standard_node_count. */
/* Build a shared history for a flat cosmology. The requested tau is the
 * additional optical depth from reionization over the residual ionization
 * history. Positive targets outside the fixed tanh model's range fail.
 * The caller supplies an empty record and owns both arrays on success.
 */
int cmb_history_build(const cmb_cosmology_t *cosmology, size_t count,
		      cmb_history_t *out);

/* Preserve the standard recombination and reionization grid and prepend
 * early_count fully ionized samples, beginning at initial_a in [1e-8,1e-4).
 * Total output count is count + early_count and is bounded by the late grid.
 */
int cmb_history_build_early(const cmb_cosmology_t *cosmology, size_t count,
			    double initial_a, size_t early_count,
			    cmb_history_t *out);
void cmb_history_release(cmb_history_t *history);

/** Build the CMB history with a common CPL expansion for all stages.
 * The early prefix follows cmb_history_build_early. With early_count
 * zero, initial_a is ignored and the standard recombination grid is used.
 * The caller owns the arrays on success. Returns one on invalid input.
 */
int camb_cmb_history_build_cpl(const cmb_cosmology_t *cosmology, double w0,
			       double wa, size_t count, double initial_a,
			       size_t early_count, cmb_history_t *out);

/** Build a CPL history using exponential hydrogen reionization and solve for
 * the model redshift at the requested excess optical depth. Array ownership
 * and the early prefix follow camb_cmb_history_build_cpl.
 */
int camb_cmb_history_build_exponential(
    const cmb_cosmology_t *cosmology, double w0, double wa, size_t count,
    double initial_a, size_t early_count,
    const camb_exp_reionization_t *reionization, cmb_history_t *out);

#endif
