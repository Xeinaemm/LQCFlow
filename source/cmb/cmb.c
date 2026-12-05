#include <camb/camb_second_order.h>
#include <camb/camb_matter.h>
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include <camb/camb_source_window.h>
#include <camb/camb_initial_power.h>
#include <camb/camb_scalar_evolution.h>
#include <camb/camb_tensor.h>
#include <checkpoint_sha.h>
#include <cmb.h>
#include <camb/camb_21cm.h>
#include <cmb/cmb_history.h>
#include <cmb_schema.h>
#include <math.h>
#include <planck_low.h>
#include <provenance.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <winsqlite/winsqlite3.h>
#include <io.h>
#define dup _dup
#define dup2 _dup2
#define close _close
typedef HMODULE Library;
typedef FARPROC LibrarySymbol;

static wchar_t *wide_path(const char *path)
{
  wchar_t *value;
  int size =
      MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, NULL, 0);

  if (!size)
    return NULL;
  value = malloc((size_t)size * sizeof *value);
  if (!value ||
      MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, value, size))
    return value;
  free(value);
  return NULL;
}

static Library open_library(const char *path)
{
  wchar_t *value = wide_path(path);
  Library result = NULL;

  if (value)
    result = LoadLibraryExW(value, NULL,
			    LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR |
				LOAD_LIBRARY_SEARCH_DEFAULT_DIRS);
  free(value);
  return result;
}

static FILE *open_data(const char *path)
{
  wchar_t *value = wide_path(path);
  FILE *file = value ? _wfopen(value, L"rb") : NULL;

  free(value);
  return file;
}

static LibrarySymbol library_symbol(Library library, const char *name)
{
  return GetProcAddress(library, name);
}

static void close_library(Library library) { FreeLibrary(library); }
#else
#include <dlfcn.h>
#include <sqlite3.h>
#include <unistd.h>
typedef void *Library;
typedef void *LibrarySymbol;

static Library open_library(const char *path)
{
  return dlopen(path, RTLD_NOW | RTLD_LOCAL);
}

static FILE *open_data(const char *path) { return fopen(path, "rb"); }

static LibrarySymbol library_symbol(Library library, const char *name)
{
  return dlsym(library, name);
}

static void close_library(Library library) { dlclose(library); }
#endif

static int bind_symbol(Library library, const char *name, void *target,
		       size_t size)
{
  LibrarySymbol symbol = library_symbol(library, name);

  if (!symbol || size != sizeof symbol) {
    fprintf(stderr, "Missing native library symbol: %s\n", name);
    return 1;
  }
  memcpy(target, &symbol, size);
  return 0;
}

typedef int (*CambSpectra)(const cmb_cosmology_t *, int, const double *,
			   const double *, const double *, int, int,
			   const char *, cmb_point_t *);

int cmb_print_history(const cmb_cosmology_t *cosmology, int points,
		      int exponential_reionization)
{
  cmb_history_t history = {0};
  int rc;

  size_t count = policy_constants.cmb_history.standard_node_count;
  int failed = exponential_reionization
		   ? camb_cmb_history_build_exponential(
			 cosmology, -1., 0., count, 0., 0,
			 &camb_exp_reionization_defaults, &history)
		   : cmb_history_build(cosmology, count, &history);
  if (failed) {
    fprintf(stderr, "Cannot build the CMB history for these inputs "
		    "or reionization depth\n");
    return 1;
  }
  printf("{\"event\":\"cmb_history\",\"nodes\":%zu,\"temperature_k\":%.17g,"
	 "\"eta_today_mpc\":%.17g,\"reionization_model\":\"%s\","
	 "\"reionization_midpoint_z\":%.17g,"
	 "\"reionization_tau\":%.17g,\"tau_definition\":\"excess_over_"
	 "residual\","
	 "\"workers_started\":0,\"sql_writes\":false}\n",
	 history.count, cosmology->temperature,
	 history.background[history.count - 1].eta,
	 exponential_reionization ? "exponential" : "tanh",
	 history.reionization_redshift, history.reionization_tau);
  if (points) {
    for (size_t i = 0; i < history.count; ++i) {
      const late_point_t *background = history.background + i;
      const thermo_point_t *thermo = history.thermo + i;
      printf("{\"event\":\"cmb_history_point\",\"a\":%.17g,"
	     "\"eta_mpc\":%.17g,\"hubble\":%.17g,\"xe\":%.17g,"
	     "\"baryon_temperature_k\":%.17g,\"opacity_mpc_"
	     "inv\":%.17g,"
	     "\"tau\":%.17g,\"visibility_mpc_inv\":%.17g}\n",
	     background->a, background->eta, background->hubble, thermo->xe,
	     thermo->baryon_temperature, thermo->opacity_mpc_inv, thermo->tau,
	     thermo->visibility_mpc_inv);
    }
  }
  rc = fflush(stdout) || ferror(stdout);
  cmb_history_release(&history);
  return rc;
}

int cmb_project(const cmb_options_t *options,
		const spectrum_point_t *primordial, size_t count,
		cmb_point_t *lqc, cmb_point_t *gr)
{
  CambSpectra solve;
  Library library;
  double *values, *k, *scalar, *tensor;
  const char *path;
  size_t path_size;
  int rc = 1;

  if (!options || !options->library || !options->template)
    return 1;
  path = options->template;
  path_size = strlen(path);
  if (count < 3 || count > SPECTRUM_GRID_NODES || !primordial || !lqc || !gr ||
      options->lmax < 2 || options->lmax > CMB_HIGH_MAX_ELL ||
      path_size > 1024 || primordial[0].k <= 0. || primordial[0].k > 1e-7 ||
      primordial[count - 1].k < 100.)
    return 1;
  library = open_library(options->library);
  if (!library) {
    fprintf(stderr, "Cannot load native CAMB: %s\n", options->library);
    return 1;
  }
  if (bind_symbol(library, "lqc_camb_spectra", &solve, sizeof solve))
    goto out_close;
  values = malloc(count * 3 * sizeof *values);
  if (!values)
    goto out_close;
  k = values;
  scalar = values + count;
  tensor = scalar + count;
  for (size_t i = 0; i < count; ++i) {
    k[i] = primordial[i].k;
    if (!isfinite(k[i]) || (i && k[i] <= k[i - 1]))
      goto out_free;
  }
  for (int solution = 0; solution < 2; ++solution) {
    if (options->cancelled && options->cancelled())
      goto out_free;
    for (size_t i = 0; i < count; ++i) {
      const spectrum_point_t *row = primordial + i;
      scalar[i] = solution ? row->gr_scalar : row->scalar;
      tensor[i] = solution ? row->gr_tensor : row->tensor;
      if (!isfinite(scalar[i]) || !isfinite(tensor[i]) || scalar[i] <= 0. ||
	  tensor[i] <= 0.)
	goto out_free;
    }
    if (solve(&options->cosmology, (int)count, k, scalar, tensor, options->lmax,
	      (int)path_size, path, solution ? gr : lqc))
      goto out_free;
  }
  rc = 0;
out_free:
  free(values);
out_close:
  close_library(library);
  return rc;
}

typedef char ClikName[256];
typedef struct ClikError ClikError;
typedef struct {
  void *(*init)(char *, ClikError **);
  void (*lmax)(void *, int *, ClikError **);
  int (*names)(void *, ClikName **, ClikError **);
  double (*compute)(void *, double *, ClikError **);
  void (*cleanup)(void **);
} ClikComponent;

typedef struct {
  ClikComponent cmb, lensing;
  void *(*data_open)(char *, ClikError **);
  double *(*data_read)(void *, char *, int *, ClikError **);
  void (*data_close)(void **);
  void (*error_free)(ClikError **);
} ClikApi;

static int clik_api(Library library, ClikApi *api)
{
#define BIND(field, symbol)                                                    \
  bind_symbol(library, symbol, &api->field, sizeof api->field)
  return BIND(cmb.init, "clik_init") || BIND(cmb.lmax, "clik_get_lmax") ||
	 BIND(cmb.names, "clik_get_extra_parameter_names") ||
	 BIND(cmb.compute, "clik_compute") ||
	 BIND(cmb.cleanup, "clik_cleanup") ||
	 BIND(lensing.init, "clik_lensing_init") ||
	 BIND(lensing.lmax, "clik_lensing_get_lmaxs") ||
	 BIND(lensing.names, "clik_lensing_get_extra_parameter_names") ||
	 BIND(lensing.compute, "clik_lensing_compute") ||
	 BIND(lensing.cleanup, "clik_lensing_cleanup") ||
	 BIND(data_open, "cldf_open") ||
	 BIND(data_read, "cldf_readfloatarray") ||
	 BIND(data_close, "cldf_close") || BIND(error_free, "purgeError");
#undef BIND
}

int cmb_check_clik(const char *path)
{
  ClikApi api;
  Library library = open_library(path);
  int rc;

  if (!library) {
    fprintf(stderr, "Cannot load native Planck clik: %s\n", path);
    return 1;
  }
  rc = clik_api(library, &api);
  close_library(library);
  return rc;
}

/* Preserve the common nuisance vector from the released Plik check data. */
typedef struct {
  ClikName *names;
  double *values;
  int count;
} Nuisance;

static int nuisance_index(const Nuisance *nuisance, const char *name)
{
  for (int i = 0; i < nuisance->count; ++i)
    if (!strcmp(name, nuisance->names[i]))
      return i;
  return -1;
}

static int nuisance_overrides(sqlite3 *db, const char *json, Nuisance *nuisance)
{
  sqlite3_stmt *stmt = NULL;
  int rc = 1, step;

  if (sqlite3_prepare_v2(db,
			 "SELECT key, value, type FROM json_each(?) "
			 "WHERE json_type(?)='object'",
			 -1, &stmt, NULL) != SQLITE_OK ||
      sqlite3_bind_text(stmt, 1, json, -1, SQLITE_STATIC) != SQLITE_OK ||
      sqlite3_bind_text(stmt, 2, json, -1, SQLITE_STATIC) != SQLITE_OK)
    goto out_finalize;
  while ((step = sqlite3_step(stmt)) == SQLITE_ROW) {
    const char *key = (const char *)sqlite3_column_text(stmt, 0);
    int type = sqlite3_column_type(stmt, 1);
    int index = key ? nuisance_index(nuisance, key) : -1;
    double value = sqlite3_column_double(stmt, 1);

    if (index < 0 || (type != SQLITE_INTEGER && type != SQLITE_FLOAT) ||
	!isfinite(value))
      goto out_finalize;
    nuisance->values[index] = value;
  }
  if (step == SQLITE_DONE)
    rc = 0;
out_finalize:
  sqlite3_finalize(stmt);
  if (rc)
    fprintf(stderr, "Invalid or unknown Planck nuisance override\n");
  return rc;
}

static int spectrum_size(const int *limits, int channels, int lmax, int *size)
{
  int count = 0;

  for (int i = 0; i < channels; ++i) {
    if (limits[i] < -1 || limits[i] > lmax)
      return 1;
    count += limits[i] + 1;
  }
  *size = count;
  return 0;
}

static double clik_power(const cmb_point_t *point, int channel)
{
  switch (channel) {
  case -1:
    return point->phi_phi;
  case 0:
    return point->tt;
  case 1:
    return point->ee;
  case 2:
    return point->bb;
  case 3:
    return point->te;
  }
  /* TB and EB vanish for these parity-symmetric models. */
  return 0.;
}

static int read_plik_defaults(const ClikApi *api, char *path, int length,
			      Nuisance *nuisance, ClikError **error)
{
  void *data = api->data_open(path, error);
  double *values = NULL;
  int count = 0, rc = 1;

  if (data && !*error)
    values = api->data_read(data, "clik/check_param", &count, error);
  if (!*error && values && count == length + nuisance->count) {
    nuisance->values = malloc((size_t)nuisance->count * sizeof *values);
    if (nuisance->values) {
      memcpy(nuisance->values, values + length,
	     (size_t)nuisance->count * sizeof *values);
      rc = 0;
    }
  }
  free(values);
  if (data)
    api->data_close(&data);
  return rc;
}

static int score_component(const ClikApi *api, sqlite3 *db, char *path, int id,
			   const cmb_options_t *options,
			   const cmb_point_t *const spectra[2],
			   Nuisance *nuisance, double values[2])
{
  int lensing = id == 3, channels = 6 + lensing;
  const ClikComponent *component = lensing ? &api->lensing : &api->cmb;
  ClikError *error = NULL;
  void *object = component->init(path, &error);
  ClikName *names = NULL;
  double *input = NULL;
  int limits[7], count, length, rc = 1;

  if (!object || error)
    goto out_cleanup;
  component->lmax(object, limits, &error);
  if (error || spectrum_size(limits, channels, options->lmax, &length))
    goto out_cleanup;
  count = component->names(object, &names, &error);
  if (error || count < 0 || count > 256)
    goto out_cleanup;
  if (id == 0) {
    nuisance->names = names;
    nuisance->count = count;
    names = NULL;
    if (read_plik_defaults(api, path, length, nuisance, &error) ||
	nuisance_overrides(db, options->nuisance, nuisance))
      goto out_cleanup;
  }
  input = malloc((size_t)(length + count) * sizeof *input);
  if (!input)
    goto out_cleanup;
  for (int i = 0; i < count; ++i) {
    int index = id == 0 ? i : nuisance_index(nuisance, names[i]);

    if (index < 0)
      goto out_cleanup;
    input[length + i] = nuisance->values[index];
  }
  for (int solution = 0; solution < 2; ++solution) {
    int index = 0;

    for (int channel = 0; channel < channels; ++channel)
      for (int ell = 0; ell <= limits[channel]; ++ell)
	input[index++] = clik_power(spectra[solution] + ell, channel - lensing);
    values[solution] = component->compute(object, input, &error);
    if (error || isnan(values[solution]) || values[solution] == INFINITY)
      goto out_cleanup;
  }
  rc = 0;
out_cleanup:
  free(input);
  free(names);
  if (object)
    component->cleanup(&object);
  if (error)
    api->error_free(&error);
  return rc;
}

static const char *const solutions[] = {"lqc", "gr"};

static void json_score(sqlite3_str *json, double score)
{
  if (isfinite(score))
    sqlite3_str_appendf(json, "%!.17g", score);
  else
    sqlite3_str_appendall(json, "null");
}

static char *evaluate_planck(sqlite3 *db, const cmb_options_t *options,
			     const cmb_point_t *const spectra[2])
{
  static const char *const names[] = {"plik", "commander", "simall", "lensing"};
  static const char *const paths[] = {
      "hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik",
      "low_l/commander/commander_dx12_v3_2_29.clik",
      "low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik",
      "lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8.clik_lensing",
  };
  double scores[4][2];
  ClikApi api;
  Nuisance nuisance = {0};
  char *result = NULL;
  sqlite3_str *json;
  Library library;

  library = open_library(options->clik);
  if (!library) {
    fprintf(stderr, "Cannot load native Planck clik: %s\n", options->clik);
    return NULL;
  }
  if (clik_api(library, &api))
    goto out_close;
  for (int i = 0; i < 4; ++i) {
    char *path = sqlite3_mprintf("%s/%s", options->planck_root, paths[i]);
    int bad = !path || score_component(&api, db, path, i, options, spectra,
				       &nuisance, scores[i]);

    sqlite3_free(path);
    if (bad) {
      fprintf(stderr, "Planck PR3 %s likelihood failed\n", names[i]);
      goto out_nuisance;
    }
  }
  json = sqlite3_str_new(db);
  sqlite3_str_appendall(json, "{\"fixed_nuisance\":{");
  for (int i = 0; i < nuisance.count; ++i) {
    const char *name = nuisance.names[i];

    if (strspn(name, "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRS"
		     "TUVWXYZ_0123456789") != strlen(name) ||
	!isfinite(nuisance.values[i])) {
      sqlite3_free(sqlite3_str_finish(json));
      goto out_nuisance;
    }
    sqlite3_str_appendf(json, "%s\"%s\":%!.17g", i ? "," : "", name,
			nuisance.values[i]);
  }
  sqlite3_str_appendall(json, "},\"log_likelihood\":{");
  for (int solution = 0; solution < 2; ++solution) {
    double total = 0.;

    sqlite3_str_appendf(json, "%s\"%s\":{\"components\":{", solution ? "," : "",
			solutions[solution]);
    for (int i = 0; i < 4; ++i) {
      sqlite3_str_appendf(json, "%s\"%s\":", i ? "," : "", names[i]);
      json_score(json, scores[i][solution]);
      total += scores[i][solution];
    }
    sqlite3_str_appendall(json, "},\"total\":");
    json_score(json, total);
    sqlite3_str_appendall(json, "}");
  }
  sqlite3_str_appendall(json, "}}");
  result = sqlite3_str_finish(json);
out_nuisance:
  free(nuisance.values);
  free(nuisance.names);
out_close:
  close_library(library);
  return result;
}

static FILE *open_planck_data(const char *root, const char *name)
{
  char *path = sqlite3_mprintf("%s/%s", root, name);
  FILE *file = path ? open_data(path) : NULL;

  sqlite3_free(path);
  return file;
}

static char *native_low_scores(sqlite3 *db, const cmb_options_t *options,
			       const cmb_point_t *const spectra[2])
{
  FILE *tt = open_planck_data(options->planck_root,
			      PLANCK_COMMANDER "/lkl_0/_external/sigma.fits");
  FILE *ee =
      open_planck_data(options->planck_root, PLANCK_SIMALL "/lkl_0/probEE");
  planck_low_t *data = planck_low_load(tt, ee);
  double scores[2][2];
  sqlite3_str *json;

  if (tt)
    fclose(tt);
  if (ee)
    fclose(ee);
  if (!data) {
    fprintf(stderr, "Cannot load native Planck PR3 low-ell data\n");
    return NULL;
  }
  for (int i = 0; i < 2; ++i) {
    if (planck_low_score(data, spectra[i], (size_t)options->lmax + 1,
			 options->a_planck, scores[i])) {
      planck_low_free(data);
      return NULL;
    }
  }
  planck_low_free(data);
  json = sqlite3_str_new(db);
  sqlite3_str_appendf(
      json,
      "{\"likelihood_scope\":\"planck-pr3-low-tt-ee\","
      "\"fixed_nuisance\":{\"A_planck\":%!.17g},\"log_likelihood\":{",
      options->a_planck);
  for (int i = 0; i < 2; ++i) {
    sqlite3_str_appendf(json, "%s\"%s\":{\"components\":{\"commander\":",
			i ? "," : "", solutions[i]);
    json_score(json, scores[i][0]);
    sqlite3_str_appendall(json, ",\"simall\":");
    json_score(json, scores[i][1]);
    sqlite3_str_appendall(json, "},\"total\":");
    json_score(json, scores[i][0] + scores[i][1]);
    sqlite3_str_appendall(json, "}");
  }
  sqlite3_str_appendall(json, "}}");
  return sqlite3_str_finish(json);
}

static char *planck_scores(sqlite3 *db, const cmb_options_t *options,
			   const cmb_point_t *const spectra[2])
{
  int saved_stdout;
  char *scores = NULL;

  if (options->planck_low)
    return native_low_scores(db, options, spectra);
  if (!options->clik)
    return sqlite3_mprintf("{\"log_likelihood\":null}");
  /* clik prints its release self-checks to stdout. Keep JSON on stdout
	 * and report the library's checks on stderr.
	 */
  if (fflush(stdout) || (saved_stdout = dup(1)) < 0)
    return NULL;
  if (dup2(2, 1) >= 0) {
    int bad;

    scores = evaluate_planck(db, options, spectra);
    bad = fflush(stdout);
    if (dup2(saved_stdout, 1) < 0 || bad) {
      sqlite3_free(scores);
      scores = NULL;
    }
  }
  close(saved_stdout);
  return scores;
}

static void sha256_hex(const void *data, size_t size, char out[65])
{
  unsigned char bytes[32];
  static const char digits[] = "0123456789abcdef";

  sha256(data, size, bytes);
  for (size_t i = 0; i < sizeof bytes; ++i) {
    out[2 * i] = digits[bytes[i] >> 4];
    out[2 * i + 1] = digits[bytes[i] & 15];
  }
  out[64] = 0;
}

static int result_hash(const char *scores, const cmb_point_t *spectra,
		       size_t rows, char out[65])
{
  /* Hash paired raw FP64 rows in the supported x86-64 layout. */
  _Static_assert(sizeof(cmb_point_t) == 5 * sizeof(double), "CMB row ABI");
  size_t n = strlen(scores) + 1, bytes = rows * sizeof *spectra;
  unsigned char *data = malloc(n + bytes);

  if (!data)
    return 1;
  memcpy(data, scores, n);
  memcpy(data + n, spectra, bytes);
  sha256_hex(data, n + bytes, out);
  free(data);
  return 0;
}

static int bind_text(sqlite3_stmt *stmt, int index, const char *value)
{
  return sqlite3_bind_text(stmt, index, value, -1, SQLITE_STATIC) != SQLITE_OK;
}

static char *json_object(sqlite3 *db, const char *text)
{
  sqlite3_stmt *stmt = NULL;
  char *result = NULL;

  if (sqlite3_prepare_v2(
	  db, "SELECT json(?) WHERE json_valid(?) AND json_type(?)='object'",
	  -1, &stmt, NULL) == SQLITE_OK &&
      !bind_text(stmt, 1, text) && !bind_text(stmt, 2, text) &&
      !bind_text(stmt, 3, text) && sqlite3_step(stmt) == SQLITE_ROW)
    result = sqlite3_mprintf("%s", sqlite3_column_text(stmt, 0));
  sqlite3_finalize(stmt);
  return result;
}

/** Canonical record of the scalar condition used for a C prediction. */
static char *scalar_initial_json(const camb_scalar_initial_condition_t *initial)
{
  if (!initial)
    return sqlite3_mprintf("%d", CAMB_ADIABATIC);
  if (!initial->weights) {
    if (initial->mode < CAMB_ADIABATIC ||
	initial->mode >= CAMB_SCALAR_INITIAL_COUNT)
      return NULL;
    return sqlite3_mprintf("%d", initial->mode);
  }
  const double *w = initial->weights;
  for (size_t i = 0; i < CAMB_SCALAR_INITIAL_COUNT; ++i)
    if (!isfinite(w[i]))
      return NULL;
  return sqlite3_mprintf("[%!.17g,%!.17g,%!.17g,%!.17g,%!.17g]", w[0], w[1],
			 w[2], w[3], w[4]);
}

static char *configuration_json(const char *source_run,
				const derived_primordial_t *primordial,
				const cmb_options_t *options)
{
  const cmb_cosmology_t *c = &options->cosmology;
  char source_run_sha256[65];

  sha256_hex(source_run, strlen(source_run), source_run_sha256);

  const cmb_c_projection_t *projection = options->c_projection;
  char *numerics = NULL;
  if (projection) {
    char nonlinear_sha[65] = "";
    if (projection->external_nonlinear)
      camb_external_nonlinear_digest(projection->external_nonlinear,
				     nonlinear_sha);
    char *initial = scalar_initial_json(options->scalar_initial);
    if (!initial)
      return NULL;
    numerics = sqlite3_mprintf(
	"\"k_min_mpc_inv\":%!.17g,\"k_max_mpc_inv\":%!.17g,\"k_nodes\":%d,"
	"\"lens_lmax\":%d,\"tensors\":%d,\"halofit\":%d,"
	"\"w0\":%!.17g,\"wa\":%!.17g,\"exponential_reionization\":%d,"
	"\"external_nonlinear_grid_sha256\":\"%s\",\"scalar_initial\":%s,",
	projection->k_min, projection->k_max, (int)projection->k_count,
	projection->lens_lmax, projection->tensors, projection->halofit,
	projection->w0, projection->wa, options->exponential_reionization,
	nonlinear_sha, initial);
    sqlite3_free(initial);
    if (!numerics)
      return NULL;
  }
  char *configuration = sqlite3_mprintf(
      "{\"backend\":\"%s\",%s"
      "\"source_sha256\":\"%s\",\"source_run_sha256\":\"%s\","
      "\"primordial_sha256\":\"%s\",\"solver_sha256\":\"%s\","
      "\"template_sha256\":\"%s\",\"planck_sha256\":\"%s\","
      "\"clik_sha256\":\"%s\",\"planck_low\":%d,\"A_planck\":%!.17g,"
      "\"lmax\":%d,\"accuracy\":%!.17g,"
      "\"cosmology\":{\"H0\":%!.17g,\"ombh2\":%!.17g,"
      "\"omch2\":%!.17g,\"tau\":%!.17g,\"mnu\":%!.17g,"
      "\"nnu\":%!.17g,\"YHe\":%!.17g,\"TCMB\":%!.17g,\"omk\":0},"
      "\"nuisance_overrides\":%s}",
      projection ? "c-camb-1.6.6-scalar-v1"
		 : "native-camb-1.6.6-linear-lensing-v1",
      numerics ? numerics : "", provenance_build_source(), source_run_sha256,
      primordial->record_sha256, options->solver_sha256,
      options->template_sha256, options->planck_sha256, options->clik_sha256,
      options->planck_low, options->a_planck, options->lmax, c->accuracy,
      c->hubble, c->omega_b, c->omega_c, c->tau, c->sum_mnu, c->neff,
      c->helium_y, c->temperature, options->nuisance);
  sqlite3_free(numerics);
  return configuration;
}

static int load_spectra(sqlite3 *db, const char *id, int lmax,
			cmb_point_t *rows)
{
  sqlite3_stmt *stmt = NULL;
  int rc = 1;

  if (sqlite3_prepare_v2(
	  db,
	  "SELECT solution,ell,tt,ee,bb,te,phi_phi FROM cmb_spectra "
	  "WHERE prediction_sha256=? ORDER BY solution DESC,ell",
	  -1, &stmt, NULL) != SQLITE_OK ||
      bind_text(stmt, 1, id))
    goto out_finalize;
  for (int solution = 0; solution < 2; ++solution) {
    for (int ell = 2; ell <= lmax; ++ell) {
      const unsigned char *name;
      if (sqlite3_step(stmt) != SQLITE_ROW)
	goto out_finalize;
      name = sqlite3_column_text(stmt, 0);
      if (!name || strcmp((const char *)name, solutions[solution]) ||
	  sqlite3_column_int(stmt, 1) != ell)
	goto out_finalize;
      *rows++ = (cmb_point_t){
	  sqlite3_column_double(stmt, 2), sqlite3_column_double(stmt, 3),
	  sqlite3_column_double(stmt, 4), sqlite3_column_double(stmt, 5),
	  sqlite3_column_double(stmt, 6),
      };
    }
  }
  rc = sqlite3_step(stmt) != SQLITE_DONE;
out_finalize:
  sqlite3_finalize(stmt);
  return rc;
}

/* Return 0 for an empty cache, 1 for a matching result, -1 on failure. */
static int load_prediction(sqlite3 *db, const char *id,
			   const char *configuration, int lmax,
			   cmb_point_t *rows, char **scores)
{
  sqlite3_stmt *stmt = NULL;
  const unsigned char *config, *score, *digest;
  char hash[65];
  int rc = -1, step;

  if (sqlite3_prepare_v2(db,
			 "SELECT 1 FROM sqlite_master WHERE "
			 "type='table' AND name='cmb_predictions'",
			 -1, &stmt, NULL) != SQLITE_OK)
    goto out_finalize;
  step = sqlite3_step(stmt);
  sqlite3_finalize(stmt);
  stmt = NULL;
  if (step == SQLITE_DONE)
    return 0;
  if (step != SQLITE_ROW ||
      sqlite3_prepare_v2(
	  db,
	  "SELECT configuration_json,likelihood_json,"
	  "result_sha256 FROM cmb_predictions WHERE prediction_sha256=?",
	  -1, &stmt, NULL) != SQLITE_OK ||
      bind_text(stmt, 1, id))
    goto out_finalize;
  step = sqlite3_step(stmt);
  if (step == SQLITE_DONE) {
    rc = 0;
    goto out_finalize;
  }
  if (step != SQLITE_ROW)
    goto out_finalize;
  config = sqlite3_column_text(stmt, 0);
  score = sqlite3_column_text(stmt, 1);
  digest = sqlite3_column_text(stmt, 2);
  if (!config || !score || !digest ||
      strcmp((const char *)config, configuration) ||
      load_spectra(db, id, lmax, rows) ||
      result_hash((const char *)score, rows, (size_t)(lmax - 1) * 2, hash) ||
      strcmp((const char *)digest, hash))
    goto out_finalize;
  *scores = sqlite3_mprintf("%s", score);
  if (*scores)
    rc = 1;
out_finalize:
  sqlite3_finalize(stmt);
  return rc;
}

static int insert_spectra(sqlite3 *db, const char *id, int lmax,
			  const cmb_point_t *rows)
{
  sqlite3_stmt *stmt = NULL;
  int rc = 1;

  if (sqlite3_prepare_v2(db, "INSERT INTO cmb_spectra VALUES(?,?,?,?,?,?,?,?)",
			 -1, &stmt, NULL) != SQLITE_OK ||
      bind_text(stmt, 1, id))
    goto out_finalize;
  for (int solution = 0; solution < 2; ++solution) {
    if (bind_text(stmt, 2, solutions[solution]))
      goto out_finalize;
    for (int ell = 2; ell <= lmax; ++ell, ++rows) {
      if (sqlite3_bind_int(stmt, 3, ell) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 4, rows->tt) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 5, rows->ee) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 6, rows->bb) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 7, rows->te) != SQLITE_OK ||
	  sqlite3_bind_double(stmt, 8, rows->phi_phi) != SQLITE_OK ||
	  sqlite3_step(stmt) != SQLITE_DONE || sqlite3_reset(stmt) != SQLITE_OK)
	goto out_finalize;
    }
  }
  rc = 0;
out_finalize:
  sqlite3_finalize(stmt);
  return rc;
}

static int save_prediction(sqlite3 *db, const char *id, const char *source_run,
			   const char *primordial_name,
			   const char *configuration, const char *scores,
			   int lmax, const cmb_point_t *rows)
{
  sqlite3_stmt *stmt = NULL;
  char hash[65];
  int rc = 1;

  if (result_hash(scores, rows, (size_t)(lmax - 1) * 2, hash) ||
      sqlite3_exec(db, "BEGIN IMMEDIATE", NULL, NULL, NULL) != SQLITE_OK)
    return 1;
  if (sqlite3_exec(db, CMB_SCHEMA_SQL, NULL, NULL, NULL) == SQLITE_OK &&
      sqlite3_prepare_v2(
	  db,
	  "INSERT INTO cmb_predictions("
	  "prediction_sha256,source_run,primordial_name,configuration_"
	  "json,"
	  "likelihood_json,result_sha256) VALUES(?,?,?,?,?,?)",
	  -1, &stmt, NULL) == SQLITE_OK &&
      !bind_text(stmt, 1, id) && !bind_text(stmt, 2, source_run) &&
      !bind_text(stmt, 3, primordial_name) &&
      !bind_text(stmt, 4, configuration) && !bind_text(stmt, 5, scores) &&
      !bind_text(stmt, 6, hash) && sqlite3_step(stmt) == SQLITE_DONE &&
      !insert_spectra(db, id, lmax, rows))
    rc = 0;
  sqlite3_finalize(stmt);
  if (!rc && sqlite3_exec(db, "COMMIT", NULL, NULL, NULL) == SQLITE_OK)
    return 0;
  fprintf(stderr, "Cannot save CMB prediction: %s\n", sqlite3_errmsg(db));
  sqlite3_exec(db, "ROLLBACK", NULL, NULL, NULL);
  return 1;
}

static int print_cmb_points(int lmax, const cmb_point_t *lqc,
			    const cmb_point_t *gr)
{
  const cmb_point_t *spectra[] = {lqc, gr};

  for (int solution = 0; solution < 2; ++solution) {
    const cmb_point_t *rows = spectra[solution];

    for (int ell = 2; ell <= lmax; ++ell, ++rows) {
      char *json =
	  sqlite3_mprintf("{\"event\":\"cmb_point\",\"solution\":\"%s\","
			  "\"ell\":%d,"
			  "\"tt\":%!.17g,\"ee\":%!.17g,\"bb\":%!.17g,"
			  "\"te\":%!.17g,\"phi_phi\":%!.17g}",
			  solutions[solution], ell, rows->tt, rows->ee,
			  rows->bb, rows->te, rows->phi_phi);
      if (!json)
	return 1;
      puts(json);
      sqlite3_free(json);
    }
  }
  return fflush(stdout) || ferror(stdout);
}

static int print_prediction(const char *id, const char *scores, int lmax,
			    const cmb_point_t *rows, int print_points)
{
  printf("{\"event\":\"cmb_prediction\",\"prediction_sha256\":\"%s\","
	 "\"rows\":%d,%s\n",
	 id, 2 * (lmax - 1), scores + 1);
  if (!print_points)
    return fflush(stdout) || ferror(stdout);
  return print_cmb_points(lmax, rows, rows + lmax - 1);
}

static int c_scalar_grid(const derived_primordial_t *primordial, double k_min,
			 double k_max, size_t count, double *k,
			 transfer_power_t *power, int tensors)
{
  const spectrum_point_t *rows = primordial->rows;
  size_t n = (size_t)primordial->node_count;
  double log_min = log(k_min), span = log(k_max) - log_min;
  double *values;
  size_t columns = tensors ? 5 : 3;
  camb_power_table_t *tables[4] = {0};
  int rc = 1;

  if (k_min < rows[0].k || k_max > rows[n - 1].k ||
      n > SIZE_MAX / columns / sizeof *values)
    return 1;
  values = malloc(columns * n * sizeof *values);
  if (!values)
    return 1;
  for (size_t i = 0; i < n; ++i) {
    values[i] = rows[i].k;
    values[n + i] = rows[i].scalar;
    values[2 * n + i] = rows[i].gr_scalar;
    if (tensors) {
      values[3 * n + i] = rows[i].tensor;
      values[4 * n + i] = rows[i].gr_tensor;
    }
  }
  for (size_t i = 0; i + 1 < columns; ++i) {
    tables[i] = camb_power_table_create(values, values + (i + 1) * n, n, 0);
    if (!tables[i])
      goto out_free;
  }
  for (size_t i = 0; i < count; ++i) {
    k[i] = i == 0	    ? k_min
	   : i + 1 == count ? k_max
			    : exp(log_min + span * (double)i / (count - 1));
    power[i] = (transfer_power_t){0};
    if ((i && k[i] <= k[i - 1]) ||
	camb_power_table_value(tables[0], k[i], &power[i].scalar) ||
	camb_power_table_value(tables[1], k[i], &power[i].gr_scalar) ||
	(tensors &&
	 (camb_power_table_value(tables[2], k[i], &power[i].tensor) ||
	  camb_power_table_value(tables[3], k[i], &power[i].gr_tensor))))
      goto out_free;
  }
  rc = 0;
out_free:
  for (size_t i = 0; i + 1 < columns; ++i)
    camb_power_table_free(tables[i]);
  free(values);
  return rc;
}

static void add_tensor_power(cmb_point_t *row, const angular_power_t *p,
			     double scale)
{
  row->tt += p->tt * scale;
  row->ee += p->ee * scale;
  row->bb += p->bb * scale;
  row->te += p->te * scale;
}

static int add_c_tensors(const cmb_cosmology_t *cosmology,
			 const cmb_history_t *history, const double *k,
			 const transfer_power_t *power, size_t k_count,
			 int lmax, cmb_point_t *lqc, cmb_point_t *gr)
{
  size_t count = (size_t)lmax - 1;
  int *ells = malloc(count * sizeof *ells);
  angular_result_t *spectra = malloc(count * sizeof *spectra);
  double scale =
      cosmology->temperature * accepted_constants.units.microkelvin_per_kelvin;
  int rc = 1;

  if (!ells || !spectra)
    goto out_free;
  scale *= scale;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if (camb_tensor_spectra(cosmology, history, ells, count, k, power, k_count,
			  1. / cosmology->accuracy, spectra))
    goto out_free;
  for (size_t i = 0; i < count; ++i) {
    add_tensor_power(lqc + ells[i], &spectra[i].lqc_cl, scale);
    add_tensor_power(gr + ells[i], &spectra[i].gr_cl, scale);
  }
  rc = 0;
out_free:
  free(spectra);
  free(ells);
  return rc;
}

/* Sample uniformly in the late history's logarithmic scale-factor grid. */
static void c_scalar_nonlinear_epochs(const cmb_history_t *history,
				      size_t *epochs, size_t count)
{
  const double initial_a = equation_scale_factor(
      policy_constants.cmb_history.nonlinear_start_redshift);
  size_t first = 0, last = history->count - 1;

  while (first < last && history->background[first].a < initial_a)
    ++first;
  for (size_t j = 0; j < count; ++j)
    epochs[j] = first + j * (last - first) / (count - 1);
}

static int power_law_grid(const camb_initial_power_law_t *power_law,
			  double k_min, double k_max, size_t k_count, double *k,
			  transfer_power_t *power)
{
  double log_min = log(k_min), span = log(k_max) - log_min;
  for (size_t i = 0; i < k_count; ++i) {
    double tensor;
    k[i] = i == 0	      ? k_min
	   : i + 1 == k_count ? k_max
			      : exp(log_min + span * (double)i / (k_count - 1));
    power[i] = (transfer_power_t){0};
    if (camb_initial_power_law(power_law, k[i], &power[i].scalar, &tensor))
      return 1;
    power[i].gr_scalar = power[i].scalar;
    power[i].tensor = power[i].gr_tensor = tensor;
  }

  return 0;
}

/** Include the Gaussian window through eight standard deviations. */
static void line_window_range(const cmb_history_t *history,
			      const camb_gaussian_window_t *window,
			      size_t *first, size_t *last)
{
  double center = equation_scale_factor(window->redshift);
  *first = 0;
  while (*first + 1 < history->count &&
	 history->background[*first + 1].a < center - 8. * window->sigma)
    ++*first;
  *last = *first;
  while (*last + 1 < history->count &&
	 history->background[*last].a < center + 8. * window->sigma)
    ++*last;
}

/** Build the shared history used by the standalone spectra solvers. */
static int cmb_spectra_history(const cmb_cosmology_t *cosmology, double w0,
			       double wa, int exponential, cmb_history_t *out)
{
  size_t count = policy_constants.cmb_history.standard_node_count;
  size_t prefix = policy_constants.cmb_history.early_prefix_count;
  double initial_a = policy_constants.cmb_history.minimum_initial_a;
  if (exponential)
    return camb_cmb_history_build_exponential(
	cosmology, w0, wa, count, initial_a, prefix,
	&camb_exp_reionization_defaults, out);
  return camb_cmb_history_build_cpl(cosmology, w0, wa, count, initial_a, prefix,
				    out);
}

int cmb_print_21cm(const cmb_options_t *options,
		   const derived_primordial_t *primordial,
		   const camb_initial_power_law_t *power_law,
		   const camb_gaussian_window_t *line,
		   const camb_gaussian_window_t *other, double k_min,
		   double k_max, size_t k_count, double w0, double wa,
		   unsigned line_terms)
{
  cmb_history_t history = {0};
  int rc = 1;
  if (!options || !line || (power_law && primordial) ||
      (!power_law &&
       (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      !(line->redshift > 0.) || !(line->sigma > 0.) ||
      (other && (!(other->redshift > 0.) || !(other->sigma > 0.))) ||
      !(k_min > 0. && k_min < k_max) || !isfinite(k_max) || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES || options->lmax < 2 ||
      options->lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  double *k = malloc(k_count * sizeof *k);
  transfer_power_t *power = malloc(k_count * sizeof *power);
  int *ells = malloc(count * sizeof *ells);
  camb_21cm_angular_power_t *spectra = malloc(count * sizeof *spectra);
  if (!k || !power || !ells || !spectra)
    goto out;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if ((power_law
	   ? power_law_grid(power_law, k_min, k_max, k_count, k, power)
	   : c_scalar_grid(primordial, k_min, k_max, k_count, k, power, 0)) ||
      cmb_spectra_history(&options->cosmology, w0, wa,
			  options->exponential_reionization, &history))
    goto out;

  size_t first, last;
  line_window_range(&history, line, &first, &last);
  double step_scale = 1. / options->cosmology.accuracy;
  size_t other_first = 0, other_last = 0;
  if (other)
    line_window_range(&history, other, &other_first, &other_last);
  if (camb_21cm_gaussian_spectra_initial(
	  &options->cosmology, &history, line, first, last, other, other_first,
	  other_last, ells, count, k, power, k_count, step_scale, line_terms,
	  options->scalar_initial, spectra))
    goto out;
  const int fractional = (line_terms & CAMB_21CM_FRACTIONAL_POWER) != 0;
  const int polarized = (line_terms & CAMB_21CM_REIONIZATION_POLARIZATION) != 0;
  const char *unit = fractional ? "fractional" : "mk2";
  for (size_t i = 0; i < count; ++i) {
    const camb_21cm_angular_power_t *row = spectra + i;
    double lqc = fractional ? row->lqc_cl_fractional : row->lqc_cl_mk2;
    double gr = fractional ? row->gr_cl_fractional : row->gr_cl_mk2;
    char *json;
    if (polarized) {
      double lqc_ee = fractional ? row->ee_fractional : row->ee_mk2;
      double gr_ee = fractional ? row->gr_ee_fractional : row->gr_ee_mk2;
      double lqc_te = fractional ? row->te_fractional : row->te_mk2;
      double gr_te = fractional ? row->gr_te_fractional : row->gr_te_mk2;
      json =
	  sqlite3_mprintf("{\"event\":\"cmb_21cm\",\"ell\":%d,\"lqc_cl_%s\":%"
			  "!.17g,\"gr_cl_%s\":%!.17g,"
			  "\"lqc_ee_%s\":%!.17g,\"gr_ee_%s\":%!.17g,"
			  "\"lqc_te_%s\":%!.17g,\"gr_te_%s\":%!.17g}",
			  ells[i], unit, lqc, unit, gr, unit, lqc_ee, unit,
			  gr_ee, unit, lqc_te, unit, gr_te);
    } else {
      json = sqlite3_mprintf(
	  "{\"event\":\"%s\",\"ell\":%d,\"lqc_cl_%s\":%!.17g,"
	  "\"gr_cl_%s\":%!.17g}",
	  other ? "cmb_21cm_cross" : "cmb_21cm", ells[i], unit, lqc, unit, gr);
    }
    if (!json)
      goto out;
    puts(json);
    sqlite3_free(json);
  }
  rc = 0;
out:
  if (rc)
    fputs("Unable to compute 21 cm spectra on the requested window "
	  "and k grid\n",
	  stderr);
  free(spectra);
  free(ells);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

int cmb_print_windows(const cmb_options_t *options,
		      const derived_primordial_t *primordial,
		      const camb_initial_power_law_t *power_law,
		      const camb_source_window_t *counts,
		      const camb_source_window_t *lensing,
		      const camb_count_terms_t *terms, double k_min,
		      double k_max, size_t k_count, double w0, double wa)
{
  cmb_history_t history = {0};
  double *k = NULL;
  transfer_power_t *power = NULL;
  int *ells = NULL;
  camb_window_spectrum_t *spectra = NULL;
  int rc = 1;

  if (!options || !counts || !lensing || (power_law && primordial) ||
      (!power_law &&
       (!primordial || !primordial->rows || primordial->node_count < 2)) ||
      !(k_min > 0. && k_min < k_max) || !isfinite(k_max) || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES || options->lmax < 2 ||
      options->lmax > ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)options->lmax - 1;
  k = malloc(k_count * sizeof *k);
  power = malloc(k_count * sizeof *power);
  ells = malloc(count * sizeof *ells);
  spectra = malloc(count * sizeof *spectra);
  if (!k || !power || !ells || !spectra)
    goto out;
  for (size_t i = 0; i < count; ++i)
    ells[i] = (int)i + 2;
  if (power_law ? power_law_grid(power_law, k_min, k_max, k_count, k, power)
		: c_scalar_grid(primordial, k_min, k_max, k_count, k, power, 0))
    goto out;
  if (cmb_spectra_history(&options->cosmology, w0, wa,
			  options->exponential_reionization, &history) ||
      camb_source_window_spectra_initial(
	  &options->cosmology, &history, *counts, *lensing, terms, ells, count,
	  k, power, k_count, 1. / options->cosmology.accuracy,
	  options->scalar_initial, spectra))
    goto out;
  for (size_t i = 0; i < count; ++i) {
    const camb_window_spectrum_t *row = spectra + i;
    char *json = sqlite3_mprintf(
	"{\"event\":\"cmb_source_window\",\"ell\":%d,"
	"\"lqc\":{\"counts_counts\":%!.17g,\"potential_potential\":"
	"%!.17g,"
	"\"counts_potential\":%!.17g},"
	"\"gr\":{\"counts_counts\":%!.17g,\"potential_potential\":%"
	"!.17g,"
	"\"counts_potential\":%!.17g}}",
	ells[i], row->lqc.counts_counts, row->lqc.potential_potential,
	row->lqc.counts_potential, row->gr.counts_counts,
	row->gr.potential_potential, row->gr.counts_potential);
    if (!json)
      goto out;
    puts(json);
    sqlite3_free(json);
  }
  rc = 0;
out:
  if (rc)
    fputs("Unable to compute source-window spectra on the "
	  "requested k grid\n",
	  stderr);
  free(spectra);
  free(ells);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

/** Interpolate a positive power between the two neighboring epochs. */
static double interpolate_matter_power(double left, double right, double weight)
{
  if (left > 0. && right > 0.)
    return exp((1. - weight) * log(left) + weight * log(right));
  return (1. - weight) * left + weight * right;
}

/** Print the finite-band rms on the refined and nested k grids. */
static int print_matter_sigma(const double *k,
			      const camb_matter_power_t *linear, size_t count,
			      double z, double radius_h_mpc, double h)
{
  double result[2][2], growth[2][2];
  double *column = malloc(count * sizeof *column);
  if (!column)
    return 1;
  double radius_mpc = radius_h_mpc / h;
  for (int model = 0; model < 2; ++model) {
    for (size_t i = 0; i < count; ++i)
      column[i] = model ? linear[i].gr_total : linear[i].total;
    if (camb_sigma_r(k, column, count, radius_mpc, &result[model][0],
		     &result[model][1])) {
      free(column);
      return 1;
    }
    for (size_t i = 0; i < count; ++i)
      column[i] =
	  model ? linear[i].gr_density_velocity : linear[i].density_velocity;
    if (camb_tophat_covariance(k, column, count, radius_mpc, &growth[model][0],
			       &growth[model][1])) {
      free(column);
      return 1;
    }
    for (size_t i = 0; i < 2; ++i)
      growth[model][i] =
	  result[model][i] > 0. ? growth[model][i] / result[model][i] : 0.;
  }
  free(column);
  printf("{\"event\":\"cmb_matter_sigma\",\"z\":%.17g,"
	 "\"radius_mpc_over_h\":%.17g,\"k_min_mpc_inv\":%.17g,"
	 "\"k_max_mpc_inv\":%.17g,\"lqc_sigma\":%.17g,\"gr_sigma\":%.17g,"
	 "\"lqc_nested_sigma\":%.17g,\"gr_nested_sigma\":%.17g,"
	 "\"lqc_fsigma\":%.17g,\"gr_fsigma\":%.17g,"
	 "\"lqc_nested_fsigma\":%.17g,\"gr_nested_fsigma\":%.17g}\n",
	 z, radius_h_mpc, k[0], k[count - 1], result[0][0], result[1][0],
	 result[0][1], result[1][1], growth[0][0], growth[1][0], growth[0][1],
	 growth[1][1]);
  return 0;
}

/** Return the public label for the selected Halofit branch. */
static const char *halofit_label(camb_halofit_version_t version)
{
  switch (version) {
  case CAMB_HALOFIT_SMITH:
    return "halofit-smith";
  case CAMB_HALOFIT_BIRD:
    return "halofit-bird";
  case CAMB_HALOFIT_PEACOCK:
    return "halofit-peacock";
  case CAMB_HALOFIT_CASARINI:
    return "halofit-casarini";
  case CAMB_HALOFIT_TAKAHASHI:
    return "halofit-takahashi";
  case CAMB_HALOFIT_VANILLA:
    return "halofit-halomodel";
  case CAMB_HALOFIT_MEAD2015:
    return "halofit-mead2015";
  case CAMB_HALOFIT_MEAD2016:
    return "halofit-mead2016";
  case CAMB_HALOFIT_MEAD2020:
    return "halofit-mead2020";
  case CAMB_HALOFIT_MEAD2020_FEEDBACK:
    return "halofit-mead2020-feedback";
  default:
    return "linear";
  }
}

int cmb_print_matter_power(const cmb_options_t *options,
			   const derived_primordial_t *primordial,
			   double redshift, int second_order,
			   double sigma_radius_h_mpc)
{
  if (!options || !options->c_projection || !(redshift >= 0.) ||
      !isfinite(redshift) || !(sigma_radius_h_mpc >= 0.) ||
      !isfinite(sigma_radius_h_mpc))
    return 1;
  const cmb_c_projection_t *projection = options->c_projection;
  const camb_initial_power_law_t *power_law = projection->power_law;
  const camb_external_nonlinear_t *external = projection->external_nonlinear;
  if ((external && (second_order || projection->halofit)) ||
      (second_order && projection->halofit))
    return 1;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  size_t count = projection->k_count;
  double h = cosmology->hubble / accepted_constants.units.hubble_100_km_s_mpc;
  double a = equation_scale_factor(redshift);
  if (!(h > 0.) || !isfinite(h) || count < 3 || !(count % 2) ||
      count > ANGULAR_GRID_MAX_NODES ||
      !(projection->k_min > 0. && projection->k_min < projection->k_max) ||
      !isfinite(projection->k_max) ||
      !(cosmology->accuracy >= 1. && cosmology->accuracy <= 3.) ||
      (power_law ? primordial != NULL : (!primordial || !primordial->rows)))
    return 1;

  cmb_history_t history = {0};
  double *k = malloc(count * sizeof *k);
  transfer_power_t *power = malloc(count * sizeof *power);
  camb_matter_power_t *linear = malloc(2 * count * sizeof *linear);
  double *input = NULL;
  camb_second_order_ratio_t *ratios = NULL;
  camb_matter_amplitude_t *halofit = NULL;
  int rc = 1;
  if (!k || !power || !linear)
    goto out;
  if ((power_law ? power_law_grid(power_law, projection->k_min,
				  projection->k_max, count, k, power)
		 : c_scalar_grid(primordial, projection->k_min,
				 projection->k_max, count, k, power, 0)) ||
      cmb_spectra_history(cosmology, projection->w0, projection->wa,
			  options->exponential_reionization, &history) ||
      a < history.background[0].a)
    goto out;
  size_t upper = 1;
  while (upper + 1 < history.count && history.background[upper].a < a)
    ++upper;
  const size_t epochs[] = {upper - 1, upper};
  if (camb_matter_power_initial(cosmology, &history, options->scalar_initial,
				epochs, 2, k, power, count,
				1. / cosmology->accuracy, linear))
    goto out;

  double left = history.background[upper - 1].a;
  double weight = (a - left) / (history.background[upper].a - left);
  for (size_t i = 0; i < count; ++i) {
    camb_matter_power_t first = linear[i], last = linear[count + i];
    linear[i] = (camb_matter_power_t){
	interpolate_matter_power(first.total, last.total, weight),
	interpolate_matter_power(first.gr_total, last.gr_total, weight),
	interpolate_matter_power(first.non_neutrino, last.non_neutrino, weight),
	interpolate_matter_power(first.gr_non_neutrino, last.gr_non_neutrino,
				 weight),
	first.density_velocity +
	    weight * (last.density_velocity - first.density_velocity),
	first.gr_density_velocity +
	    weight * (last.gr_density_velocity - first.gr_density_velocity),
    };
  }
  if (projection->halofit) {
    halofit = malloc(count * sizeof *halofit);
    if (!halofit ||
	camb_matter_halofit_growth_at(
	    cosmology, &history, a, k, count, linear, projection->halofit,
	    power_law ? power_law->scalar_index
		      : camb_matter_primordial_index(k, power, count),
	    halofit))
      goto out;
  }
  if (second_order) {
    size_t models = power_law ? 1 : 2;
    input = malloc(2 * count * sizeof *input);
    ratios = malloc(models * count * sizeof *ratios);
    if (!input || !ratios)
      goto out;
    double *power_h = input + count;
    double volume = h * h * h;
    for (size_t i = 0; i < count; ++i)
      input[i] = k[i] / h;
    for (size_t model = 0; model < models; ++model) {
      for (size_t i = 0; i < count; ++i)
	power_h[i] = volume * (model ? linear[i].gr_total : linear[i].total);
      if (camb_second_order_ratios(input, power_h, count,
				   ratios + model * count))
	goto out;
    }
  }
  for (size_t i = 0; i < count; ++i) {
    char *json = sqlite3_mprintf(
	"{\"event\":\"cmb_matter_power\",\"z\":%!.17g,\"k_mpc_inv\":%!.17g,"
	"\"lqc_linear_mpc3\":%!.17g,\"gr_linear_mpc3\":%!.17g,"
	"\"lqc_cb_mpc3\":%!.17g,\"gr_cb_mpc3\":%!.17g,"
	"\"lqc_density_velocity_mpc3\":%!.17g,\"gr_density_velocity_mpc3\":%!."
	"17g",
	redshift, k[i], linear[i].total, linear[i].gr_total,
	linear[i].non_neutrino, linear[i].gr_non_neutrino,
	linear[i].density_velocity, linear[i].gr_density_velocity);
    if (!json)
      goto out;
    if (second_order) {
      const camb_second_order_ratio_t *lqc = ratios + i;
      const camb_second_order_ratio_t *gr = power_law ? lqc : lqc + count;
      json = sqlite3_mprintf(
	  "%z,\"lqc_second_order_mpc3\":%!.17g,\"gr_second_order_mpc3\":%!.17g,"
	  "\"lqc_velocity_ratio\":%!.17g,\"gr_velocity_ratio\":%!.17g,"
	  "\"lqc_density_velocity_ratio\":%!.17g,\"gr_density_velocity_ratio\":"
	  "%!.17g",
	  json, linear[i].total * lqc->density * lqc->density,
	  linear[i].gr_total * gr->density * gr->density, lqc->velocity,
	  gr->velocity, lqc->density_velocity, gr->density_velocity);
      if (!json)
	goto out;
    }
    if (halofit) {
      double lqc = (linear[i].total * halofit[i].lqc) * halofit[i].lqc;
      double gr = (linear[i].gr_total * halofit[i].gr) * halofit[i].gr;
      if (!isfinite(lqc) || !isfinite(gr)) {
	sqlite3_free(json);
	goto out;
      }
      json = sqlite3_mprintf("%z,\"nonlinear_model\":\"%s\",\"lqc_halofit_"
			     "mpc3\":%!.17g,\"gr_halofit_mpc3\":%!.17g",
			     json, halofit_label(projection->halofit), lqc, gr);
      if (!json)
	goto out;
    }
    if (external) {
      double ratio, lqc, gr;
      if (camb_external_nonlinear_ratio(external, k[i] / h, redshift, &ratio)) {
	sqlite3_free(json);
	goto out;
      }
      lqc = (linear[i].total * ratio) * ratio;
      gr = (linear[i].gr_total * ratio) * ratio;
      if (!isfinite(lqc) || !isfinite(gr)) {
	sqlite3_free(json);
	goto out;
      }
      json = sqlite3_mprintf(
	  "%z,\"external_amplitude_ratio\":%!.17g,"
	  "\"lqc_external_mpc3\":%!.17g,\"gr_external_mpc3\":%!.17g",
	  json, ratio, lqc, gr);
      if (!json)
	goto out;
    }
    printf("%s}\n", json);
    sqlite3_free(json);
  }
  if (sigma_radius_h_mpc > 0. &&
      print_matter_sigma(k, linear, count, redshift, sigma_radius_h_mpc, h))
    goto out;
  rc = fflush(stdout) || ferror(stdout);
out:
  if (rc)
    fprintf(
	stderr,
	"Cannot compute matter power on the requested k and redshift grid\n");
  free(halofit);
  free(ratios);
  free(input);
  free(linear);
  free(power);
  free(k);
  cmb_history_release(&history);
  return rc;
}

int cmb_project_c_scalar(const cmb_options_t *options,
			 const derived_primordial_t *primordial,
			 cmb_point_t *rows, cmb_point_t *gr)
{
  if (!options || !options->c_projection)
    return 1;
  const cmb_cosmology_t *cosmology = &options->cosmology;
  const cmb_c_projection_t *projection = options->c_projection;
  double k_min = projection->k_min, k_max = projection->k_max;
  size_t k_count = projection->k_count;
  int input_lmax = projection->lens_lmax, output_lmax = options->lmax;
  int tensors = projection->tensors;
  const camb_initial_power_law_t *power_law = projection->power_law;
  const camb_external_nonlinear_t *external = projection->external_nonlinear;
  size_t nonlinear_epoch_count =
      projection->halofit || external
	  ? policy_constants.cmb_history.nonlinear_epoch_count
	  : 0;
  size_t *epochs = NULL;
  cmb_history_t history = {0};
  transfer_power_t *power = NULL;
  double *k = NULL;
  int rc = 1;

  if (!rows || !gr || (external && projection->halofit) ||
      (power_law ? primordial != NULL
		 : (!primordial || !primordial->rows ||
		    primordial->node_count < 2)) ||
      !(k_min > 0. && k_min < k_max) || !isfinite(k_max) || k_count < 3 ||
      !(k_count % 2) || k_count > ANGULAR_GRID_MAX_NODES || output_lmax < 2 ||
      input_lmax <= output_lmax || input_lmax > ANGULAR_GRID_MAX_ELL ||
      !(cosmology->accuracy >= 1. && cosmology->accuracy <= 3.))
    return 1;
  k = malloc(k_count * sizeof *k);
  power = malloc(k_count * sizeof *power);
  if (nonlinear_epoch_count)
    epochs = malloc(nonlinear_epoch_count * sizeof *epochs);
  if (!k || !power || (nonlinear_epoch_count && !epochs))
    goto out_free;
  if ((power_law ? power_law_grid(power_law, k_min, k_max, k_count, k, power)
		 : c_scalar_grid(primordial, k_min, k_max, k_count, k, power,
				 tensors)) ||
      cmb_spectra_history(cosmology, projection->w0, projection->wa,
			  options->exponential_reionization, &history))
    goto out_free;
  if (nonlinear_epoch_count)
    c_scalar_nonlinear_epochs(&history, epochs, nonlinear_epoch_count);
  double step = 1. / cosmology->accuracy;
  int failed = camb_scalar_lensed_initial(
      cosmology, &history, k, power, k_count, input_lmax, output_lmax, step, 0,
      epochs, nonlinear_epoch_count, projection->halofit, external,
      options->scalar_initial, rows, gr);
  if (failed || (tensors && add_c_tensors(cosmology, &history, k, power,
					  k_count, output_lmax, rows, gr)))
    goto out_free;
  rc = 0;
out_free:
  cmb_history_release(&history);
  free(power);
  free(k);
  free(epochs);
  return rc;
}

int cmb_print_c_scalar(const cmb_options_t *options,
		       const derived_primordial_t *primordial)
{
  if (!options || !options->c_projection)
    return 1;
  const cmb_c_projection_t *projection = options->c_projection;
  int output_lmax = options->lmax;
  if (output_lmax < 2 || output_lmax >= ANGULAR_GRID_MAX_ELL)
    return 1;
  size_t count = (size_t)output_lmax + 1;
  cmb_point_t *rows = calloc(2 * count, sizeof *rows);
  if (!rows)
    return 1;
  cmb_point_t *gr = rows + count;
  int rc = 1;
  if (cmb_project_c_scalar(options, primordial, rows, gr)) {
    fprintf(stderr, "C scalar CMB projection failed for the supplied band\n");
    goto out_free;
  }
  char *record = primordial
		     ? sqlite3_mprintf("\"%q\"", primordial->record_sha256)
		     : sqlite3_mprintf("null");
  if (!record)
    goto out_free;
  char *json;
  json = sqlite3_mprintf(
      "{\"event\":\"cmb_c_scalar\",\"rows\":%d,\"k_min_mpc_inv\":%!.17g,"
      "\"k_max_mpc_inv\":%!.17g,\"k_nodes\":%d,\"lens_lmax\":%d,\"lmax\":"
      "%d,"
      "\"unlensed_tensors\":%s,\"lensing_model\":\"%s\","
      "\"dark_energy_w0\":%!.17g,\"dark_energy_wa\":%!.17g,"
      "\"primordial_model\":\"%s\",\"primordial_record_sha256\":%s}",
      2 * (output_lmax - 1), projection->k_min, projection->k_max,
      (int)projection->k_count, projection->lens_lmax, output_lmax,
      projection->tensors ? "true" : "false",
      projection->external_nonlinear ? "external-ratio"
				     : halofit_label(projection->halofit),
      projection->w0, projection->wa,
      projection->power_law ? "power-law" : "checkpoint", record);
  sqlite3_free(record);
  if (!json)
    goto out_free;
  puts(json);
  sqlite3_free(json);
  rc = options->print_points ? print_cmb_points(output_lmax, rows + 2, gr + 2)
			     : (fflush(stdout) || ferror(stdout));
out_free:
  free(rows);
  return rc;
}

static double canonical_zero(double value) { return value == 0. ? 0. : value; }

int cmb_evaluate(const char *dbpath, const char *source_run,
		 const derived_primordial_t *primordial,
		 const cmb_options_t *options)
{
  if (!options || !primordial ||
      (options->c_projection && options->c_projection->power_law))
    return 1;
  cmb_options_t settings = *options;
  sqlite3 *db = NULL;
  char *nuisance = NULL, *configuration = NULL, *scores = NULL;
  char id[65];
  int rc = 1, cached, lmax = settings.lmax;
  size_t count = (size_t)lmax + 1;
  cmb_point_t *rows, *gr;
  const cmb_point_t *spectra[2];

  int min_ell = settings.c_projection
		    ? (settings.planck_low ? PLANCK_LOW_MAX_MULTIPOLE : 2)
		    : CMB_HIGH_MIN_ELL;
  if (lmax < min_ell || lmax > CMB_HIGH_MAX_ELL)
    return 1;
  rows = calloc(count * 2, sizeof *rows);
  if (!rows)
    return 1;
  gr = rows + count;
  spectra[0] = rows;
  spectra[1] = gr;
  if (sqlite3_open_v2(dbpath, &db, SQLITE_OPEN_READWRITE, NULL) != SQLITE_OK ||
      sqlite3_busy_timeout(db, 5000) != SQLITE_OK ||
      sqlite3_exec(db, "PRAGMA foreign_keys=ON; PRAGMA synchronous=FULL", NULL,
		   NULL, NULL) != SQLITE_OK)
    goto out_close;
  nuisance = json_object(db, options->nuisance);
  if (!nuisance) {
    fprintf(stderr, "Expected a JSON object of Planck nuisance overrides\n");
    goto out_close;
  }
  settings.nuisance = nuisance;
  if (!source_run || !*source_run)
    goto out_close;
  configuration = configuration_json(source_run, primordial, &settings);
  if (!configuration)
    goto out_close;
  sha256_hex(configuration, strlen(configuration), id);
  cached = load_prediction(db, id, configuration, lmax, rows, &scores);
  if (cached < 0) {
    fprintf(stderr, "Stored CMB prediction failed verification\n");
    goto out_close;
  }
  if (!cached) {
    const cmb_c_projection_t *projection = settings.c_projection;
    int projection_failed =
	projection ? cmb_project_c_scalar(&settings, primordial, rows, gr)
		   : cmb_project(&settings, primordial->rows,
				 (size_t)primordial->node_count, rows, gr);
    if (projection_failed) {
      fprintf(stderr, "CMB projection did not produce both spectra\n");
      goto out_close;
    }
    scores = planck_scores(db, &settings, spectra);
    if (!scores || (settings.cancelled && settings.cancelled()))
      goto out_close;
    /* Remove the two unreported multipoles from each solution. */
    memmove(rows, rows + 2, (count - 2) * sizeof *rows);
    memmove(rows + count - 2, gr + 2, (count - 2) * sizeof *gr);
    for (size_t i = 0; i < 2 * (count - 2); ++i) {
      rows[i].tt = canonical_zero(rows[i].tt);
      rows[i].ee = canonical_zero(rows[i].ee);
      rows[i].bb = canonical_zero(rows[i].bb);
      rows[i].te = canonical_zero(rows[i].te);
      rows[i].phi_phi = canonical_zero(rows[i].phi_phi);
    }
    if (save_prediction(db, id, source_run, primordial->name, configuration,
			scores, lmax, rows))
      goto out_close;
  }
  rc = print_prediction(id, scores, lmax, rows, settings.print_points);
out_close:
  sqlite3_free(scores);
  sqlite3_free(configuration);
  sqlite3_free(nuisance);
  sqlite3_close(db);
  free(rows);
  return rc;
}
