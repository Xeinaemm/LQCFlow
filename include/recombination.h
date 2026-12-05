#ifndef RECOMBINATION_H
#define RECOMBINATION_H

#include <late_background.h>

/*
 * Evaluate a primordial history on an increasing scale-factor grid ending
 * at one. Y is the helium mass fraction in [0, 0.5]. The early branch is
 * Saha equilibrium. After handoff, evolve the H and He I effective-atom
 * rates with Compton exchange and adiabatic cooling.
 *
 * Caller owns the buffers and must discard out on failure. rtol controls
 * local rate integration. The opacity quadrature uses the supplied grid
 * and its own interpolation. The call fails if the model's Saha
 * initialization criteria or its integration error control cannot be met.
 */
EXPORT_API int recombination(const late_cosmology_t *c, double helium_y,
			     const double *a, size_t count, double rtol,
			     thermo_point_t *out);

typedef struct {
  double h_ii; /* Fraction of hydrogen nuclei. */
  double he_ii, he_iii; /* Fractions of helium nuclei. */
} recombination_species_t;

/* Same history with an optional count-element ionic-population output.
 * At zero helium abundance both helium fractions are zero. */
EXPORT_API int recombination_with_species(const late_cosmology_t *c,
					  double helium_y, const double *a,
					  size_t count, double rtol,
					  thermo_point_t *out,
					  recombination_species_t *species);

#endif
