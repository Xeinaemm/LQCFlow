#ifndef PLANCK_LOW_H
#define PLANCK_LOW_H

#include <cmb.h>
#include <stdio.h>

#include <constants.h>

#define PLANCK_COMMANDER "low_l/commander/commander_dx12_v3_2_29.clik/clik"
#define PLANCK_SIMALL                                                          \
  "low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik/clik"

typedef struct planck_low_t planck_low_t;

/* Read the PR3 Commander sigma image and SimAll EE probability image.
 * The caller owns the streams. The returned object is owned by the caller.
 */
planck_low_t *planck_low_load(FILE *commander, FILE *simall);
void planck_low_free(planck_low_t *data);

/* Input is raw TT and EE C_l in microkelvin squared, indexed by ell.
 * Negative infinity represents power outside the released likelihood domain.
 */
int planck_low_score(const planck_low_t *data, const cmb_point_t *spectra,
		     size_t count, double a_planck, double scores[2]);

#endif
