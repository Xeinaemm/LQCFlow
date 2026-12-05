/* PR3 low-ell likelihoods. See Planck 2018 V, doi:10.1051/0004-6361/201936386,
 * and the released SimAll and Gaussianized Blackwell-Rao data conventions.
 */
#include <math.h>
#include <planck_low.h>
#include <constants.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum {
  FITS_BLOCK = 2880,
  FITS_CARD = 80,
  LOW_COUNT = 28,
  COMMANDER_BINS = 1000,
  COMMANDER_ROWS = 249,
  SIMALL_BINS = 3000,
};

struct planck_low_t {
  double grid[3][LOW_COUNT][COMMANDER_BINS];
  double lower[LOW_COUNT][LOW_COUNT];
  double mu[LOW_COUNT], min[LOW_COUNT], max[LOW_COUNT], offset;
  double ee[LOW_COUNT][SIMALL_BINS];
};

static int image_header(FILE *file, int dimensions, const int *axes)
{
  unsigned char block[FITS_BLOCK];
  int bitpix = 0, rank = 0, sizes[3] = {0};
  int blocks = 0;

  while (++blocks <= 16 &&
	 fread(block, 1, sizeof block, file) == sizeof block) {
    for (size_t i = 0; i < sizeof block; i += FITS_CARD) {
      char card[FITS_CARD + 1];
      const unsigned char *field = block + i;
      if (!memcmp(field, "END     ", 8)) {
	if (bitpix != -64 || rank != dimensions)
	  return 1;
	for (int axis = 0; axis < dimensions; ++axis)
	  if (sizes[axis] != axes[axis])
	    return 1;
	return 0;
      }
      memcpy(card, field, FITS_CARD);
      card[FITS_CARD] = 0;
      if (!memcmp(card, "BITPIX  =", 9))
	bitpix = (int)strtol(card + 9, NULL, 10);
      if (!memcmp(card, "NAXIS   =", 9))
	rank = (int)strtol(card + 9, NULL, 10);
      if (!memcmp(card, "NAXIS", 5) && card[5] >= '1' && card[5] <= '3' &&
	  card[8] == '=')
	sizes[card[5] - '1'] = (int)strtol(card + 9, NULL, 10);
    }
  }
  return 1;
}

static int read_f64(FILE *file, double *out, size_t count)
{
  unsigned char bytes[8];

  _Static_assert(sizeof(double) == 8, "PR3 requires IEEE binary64");
  for (size_t i = 0; i < count; ++i) {
    uint64_t bits = 0;

    if (fread(bytes, 1, sizeof bytes, file) != sizeof bytes)
      return 1;
    for (size_t j = 0; j < sizeof bytes; ++j)
      bits = (bits << 8) | bytes[j];
    memcpy(out + i, &bits, sizeof bits);
  }
  return 0;
}

static int skip_image_tail(FILE *file, size_t data_bytes, size_t read_bytes)
{
  size_t aligned = (data_bytes + FITS_BLOCK - 1) / FITS_BLOCK * FITS_BLOCK;

  return fseek(file, (long)(aligned - read_bytes), SEEK_CUR) != 0;
}

static int cholesky(double rows[LOW_COUNT][LOW_COUNT])
{
  for (int i = 0; i < LOW_COUNT; ++i) {
    for (int j = 0; j <= i; ++j) {
      double value = rows[i][j];
      for (int k = 0; k < j; ++k)
	value -= rows[i][k] * rows[j][k];
      if (!isfinite(value) || (i == j && value <= 0.))
	return 1;
      rows[i][j] = i == j ? sqrt(value) : value / rows[j][j];
    }
  }
  return 0;
}

static double commander_score(const planck_low_t *data, const double *dl)
{
  double solved[LOW_COUNT], likelihood = 0.;

  for (int i = 0; i < LOW_COUNT; ++i) {
    const double *x = data->grid[0][i], *y = data->grid[1][i];
    const double *d2 = data->grid[2][i];
    int lo = 0, hi = COMMANDER_BINS - 1;
    double a, b, h, transformed, derivative;

    if (dl[i] < data->min[i] || dl[i] > data->max[i])
      return -INFINITY;
    while (hi - lo > 1) {
      int middle = lo + (hi - lo) / 2;
      if (dl[i] < x[middle])
	hi = middle;
      else
	lo = middle;
    }
    h = x[hi] - x[lo];
    b = (dl[i] - x[lo]) / h;
    a = 1. - b;
    transformed =
	a * y[lo] + b * y[hi] +
	((a * a * a - a) * d2[lo] + (b * b * b - b) * d2[hi]) * h * h / 6.;
    derivative =
	(y[hi] - y[lo]) / h +
	((1. - 3. * a * a) * d2[lo] + (3. * b * b - 1.) * d2[hi]) * h / 6.;
    if (derivative <= 0.)
      return -INFINITY;
    transformed -= data->mu[i];
    for (int j = 0; j < i; ++j)
      transformed -= data->lower[i][j] * solved[j];
    solved[i] = transformed / data->lower[i][i];
    likelihood += log(derivative) - .5 * solved[i] * solved[i];
  }
  return likelihood - data->offset;
}

static int load_commander(FILE *file, planck_low_t *data)
{
  const int cube[] = {COMMANDER_BINS, COMMANDER_ROWS, 3};
  const int vector[] = {COMMANDER_ROWS};
  const int covariance[] = {COMMANDER_ROWS, COMMANDER_ROWS};
  const size_t slab = COMMANDER_ROWS * COMMANDER_BINS * 8u;
  double reference[LOW_COUNT];

  if (image_header(file, 3, cube))
    return 1;
  for (int i = 0; i < 3; ++i) {
    for (int row = 0; row < LOW_COUNT; ++row)
      if (read_f64(file, data->grid[i][row], COMMANDER_BINS))
	return 1;
    if (i < 2 &&
	fseek(file, (long)(slab - LOW_COUNT * COMMANDER_BINS * 8u), SEEK_CUR))
      return 1;
  }
  if (skip_image_tail(file, 3 * slab,
		      2 * slab + LOW_COUNT * COMMANDER_BINS * 8u) ||
      image_header(file, 1, vector) || read_f64(file, data->mu, LOW_COUNT) ||
      skip_image_tail(file, COMMANDER_ROWS * 8u, LOW_COUNT * 8u) ||
      image_header(file, 2, covariance))
    return 1;
  /* FITS stores the symmetric covariance in Fortran column order. */
  for (int i = 0; i < LOW_COUNT; ++i) {
    if (read_f64(file, data->lower[i], LOW_COUNT) ||
	fseek(file, (COMMANDER_ROWS - LOW_COUNT) * 8L, SEEK_CUR))
      return 1;
  }
  if (skip_image_tail(file, COMMANDER_ROWS * COMMANDER_ROWS * 8u,
		      LOW_COUNT * COMMANDER_ROWS * 8u) ||
      image_header(file, 1, vector) || read_f64(file, reference, LOW_COUNT) ||
      cholesky(data->lower))
    return 1;
  for (int i = 0; i < LOW_COUNT; ++i) {
    const double *x = data->grid[0][i], *y = data->grid[1][i];
    int lo = 0, hi = COMMANDER_BINS - 1;

    while (lo < COMMANDER_BINS &&
	   fabs(y[lo] + policy_constants.planck_low.commander_edge_sigma) <
	       policy_constants.planck_low.bin_edge_tolerance)
      ++lo;
    while (hi >= 0 &&
	   fabs(y[hi] - policy_constants.planck_low.commander_edge_sigma) <
	       policy_constants.planck_low.bin_edge_tolerance)
      --hi;
    if (lo + 2 >= hi - 2)
      return 1;
    for (int j = 0; j < COMMANDER_BINS; ++j)
      if (!isfinite(x[j]) || (j && x[j] <= x[j - 1]) || !isfinite(y[j]) ||
	  !isfinite(data->grid[2][i][j]))
	return 1;
    data->min[i] = x[lo + 2];
    data->max[i] = x[hi - 2];
  }
  data->offset = commander_score(data, reference);
  return !isfinite(data->offset);
}

planck_low_t *planck_low_load(FILE *commander, FILE *simall)
{
  const int axis[] = {LOW_COUNT * SIMALL_BINS};
  planck_low_t *data;

  if (!commander || !simall)
    return NULL;
  data = calloc(1, sizeof *data);
  if (!data)
    return NULL;
  if (load_commander(commander, data) || image_header(simall, 1, axis))
    goto out_free;
  for (int row = 0; row < LOW_COUNT; ++row)
    if (read_f64(simall, data->ee[row], SIMALL_BINS))
      goto out_free;
  return data;
out_free:
  free(data);
  return NULL;
}

void planck_low_free(planck_low_t *data) { free(data); }

int planck_low_score(const planck_low_t *data, const cmb_point_t *spectra,
		     size_t count, double a_planck, double scores[2])
{
  /* The PR3 implementation stores the EE spacing as single precision. */
  const double step = policy_constants.planck_low.commander_step;
  double tt[LOW_COUNT], ee = 0.;

  if (!data || !spectra || !scores || count <= PLANCK_LOW_MAX_MULTIPOLE ||
      !isfinite(a_planck) || a_planck <= 0.)
    return 1;
  for (int ell = 2; ell <= PLANCK_LOW_MAX_MULTIPOLE; ++ell) {
    double scale = ell * (ell + 1.) / two_pi / a_planck / a_planck;
    double index = spectra[ell].ee * scale / step;

    tt[ell - 2] = spectra[ell].tt * scale;
    if (!isfinite(tt[ell - 2]) || !isfinite(index))
      return 1;
    if (index < 0. || index >= SIMALL_BINS)
      ee = -INFINITY;
    else
      ee += data->ee[ell - 2][(size_t)index];
  }
  scores[0] = commander_score(data, tt);
  scores[1] = ee;
  return isnan(scores[0]) || isnan(scores[1]) || ee == INFINITY;
}
