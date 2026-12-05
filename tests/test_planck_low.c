#include <math.h>
#include <planck_low.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static FILE *open_product(const char *root, const char *entry)
{
  char path[4096];
  int n = snprintf(path, sizeof path, "%s/%s", root, entry);

  return n > 0 && (size_t)n < sizeof path ? fopen(path, "rb") : NULL;
}

static int check_vector(const char *root, const char *entry, double values[31])
{
  FILE *file = open_product(root, entry);
  int rc = 1;

  if (!file)
    return 1;
  /* Both official check vectors have one FITS header block. */
  if (fseek(file, 2880, SEEK_SET))
    goto out_close;
  for (int i = 0; i < 31; ++i) {
    unsigned char bytes[8];
    uint64_t bits = 0;

    if (fread(bytes, 1, sizeof bytes, file) != sizeof bytes)
      goto out_close;
    for (size_t j = 0; j < sizeof bytes; ++j)
      bits = (bits << 8) | bytes[j];
    memcpy(values + i, &bits, sizeof bits);
  }
  rc = 0;
out_close:
  fclose(file);
  return rc;
}

int main(int argc, char **argv)
{
  FILE *tt, *ee;
  planck_low_t *release;
  cmb_point_t spectra[30] = {0};
  double check_tt[31], check_ee[31], scores[2] = {0}, tt_reference;
  int rc = 1;

  if (argc != 2)
    return 2;
  tt = open_product(argv[1], PLANCK_COMMANDER "/lkl_0/_external/sigma.fits");
  ee = open_product(argv[1], PLANCK_SIMALL "/lkl_0/probEE");
  release = planck_low_load(tt, ee);
  if (tt)
    fclose(tt);
  if (ee)
    fclose(ee);
  if (!release ||
      check_vector(argv[1], PLANCK_COMMANDER "/check_param", check_tt) ||
      check_vector(argv[1], PLANCK_SIMALL "/check_param", check_ee))
    goto out_free;
  for (int ell = 0; ell <= 29; ++ell) {
    spectra[ell].tt = check_tt[ell];
    spectra[ell].ee = check_ee[ell];
  }
  if (planck_low_score(release, spectra, 30, check_tt[30], scores) ||
      !(fabs(scores[0] - (-11.62573983)) < 3e-6))
    goto out_free;
  tt_reference = scores[0];
  if (planck_low_score(release, spectra, 30, check_ee[30], scores) ||
      !(fabs(scores[1] - (-197.9897922)) < 1e-6))
    goto out_free;
  printf("PR3 released check scores: Commander %.10f, SimAll %.10f\n",
	 tt_reference, scores[1]);
  spectra[2].ee = 10.;
  spectra[2].tt = 1e300;
  if (planck_low_score(release, spectra, 30, 1., scores) ||
      scores[0] != -INFINITY || scores[1] != -INFINITY)
    goto out_free;
  rc = 0;
out_free:
  if (rc)
    fprintf(stderr, "PR3 low-ell verification failed (%.10g, %.10g)\n",
	    scores[0], scores[1]);
  planck_low_free(release);
  return rc;
}
