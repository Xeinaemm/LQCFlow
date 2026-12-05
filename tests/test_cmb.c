#include <camb/camb_scalar.h>
#include <camb/camb_external_nonlinear.h>
#include <planck_low.h>
#include <camb/camb_source_window.h>
#include <cmb.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef _WIN32
#include <winsqlite/winsqlite3.h>
#else
#include <sqlite3.h>
#endif

#define CHECK(condition)                                                       \
  do {                                                                         \
    if (!(condition)) {                                                        \
      fprintf(stderr, "CMB test failed: %s\n", #condition);                    \
      goto out_close;                                                          \
    }                                                                          \
  } while (0)

static int prediction_rows(sqlite3 *db)
{
  sqlite3_stmt *stmt = NULL;
  int valid = 0;
  const char *query =
      "SELECT (SELECT count(*) FROM cmb_spectra),"
      " (SELECT count(*) FROM cmb_predictions), gr.tt, lqc.tt, gr.phi_phi"
      " FROM cmb_spectra gr JOIN cmb_spectra lqc "
      "USING(prediction_sha256,ell)"
      " WHERE ell=2 AND gr.solution='gr' AND lqc.solution='lqc'";

  if (sqlite3_prepare_v2(db, query, -1, &stmt, NULL) == SQLITE_OK &&
      sqlite3_step(stmt) == SQLITE_ROW) {
    double gr = sqlite3_column_double(stmt, 2);
    double lqc = sqlite3_column_double(stmt, 3);

    valid = sqlite3_column_int(stmt, 0) == 2 * (CMB_HIGH_MIN_ELL - 1) &&
	    sqlite3_column_int(stmt, 1) == 1 && gr > 500. && gr < 2000. &&
	    lqc > 0. && lqc < gr && sqlite3_column_double(stmt, 4) > 0.;
  }
  sqlite3_finalize(stmt);
  return valid;
}

static int matches_reference(sqlite3 *db)
{
  /* CAMB 1.6.6 reference for the test power law at ell=220. */
  static const double expected[] = {
      0.7417549478019891,   0.00011418304304244842, 2.128482060976819e-6,
      0.001743464430444076, 1.3603173891178578e-16,
  };
  sqlite3_stmt *stmt = NULL;
  int valid = 0;

  if (sqlite3_prepare_v2(db,
			 "SELECT tt,ee,bb,te,phi_phi FROM cmb_spectra "
			 "WHERE solution='gr' AND ell=220",
			 -1, &stmt, NULL) == SQLITE_OK &&
      sqlite3_step(stmt) == SQLITE_ROW) {
    valid = 1;
    for (int i = 0; i < CMB_SPECTRUM_CHANNELS; ++i) {
      double value = sqlite3_column_double(stmt, i);

      if (!isfinite(value) || fabs(value / expected[i] - 1.) > 0.002)
	valid = 0;
    }
  }
  sqlite3_finalize(stmt);
  return valid;
}

static int prediction_has_scores(sqlite3 *db)
{
  sqlite3_stmt *stmt = NULL;
  int valid = 0;

  if (sqlite3_prepare_v2(
	  db,
	  "SELECT json_extract(likelihood_json,"
	  "'$.log_likelihood.lqc.total'), json_extract(likelihood_json,"
	  "'$.log_likelihood.gr.total') FROM cmb_predictions",
	  -1, &stmt, NULL) == SQLITE_OK &&
      sqlite3_step(stmt) == SQLITE_ROW) {
    valid = sqlite3_column_type(stmt, 0) != SQLITE_NULL &&
	    sqlite3_column_type(stmt, 1) != SQLITE_NULL &&
	    sqlite3_column_double(stmt, 0) != sqlite3_column_double(stmt, 1);
  }
  sqlite3_finalize(stmt);
  return valid;
}

/** Distinct ratio grids must create distinct predictions for the same run. */
static int external_prediction_identity(sqlite3 *db, const char *path,
					const derived_primordial_t *primordial,
					const cmb_options_t *base)
{
  const double kh[] = {.001, .01}, z[] = {0., 10.};
  const double ratios[][4] = {{1., 1., 1., 1.}, {2., 2., 2., 2.}};
  cmb_options_t options = *base;
  cmb_c_projection_t projection = *base->c_projection;
  options.c_projection = &projection;
  for (size_t i = 0; i < 2; ++i) {
    camb_external_nonlinear_t *grid =
	camb_external_nonlinear_create(kh, 2, z, 2, ratios[i]);
    if (!grid)
      return 1;
    projection.external_nonlinear = grid;
    int failed = cmb_evaluate(path, "fixture-run", primordial, &options) ||
		 cmb_evaluate(path, "fixture-run", primordial, &options);
    camb_external_nonlinear_free(grid);
    if (failed)
      return 1;
  }
  sqlite3_stmt *stmt = NULL;
  int rc = sqlite3_prepare_v2(
      db,
      "SELECT count(DISTINCT json_extract(configuration_json,"
      "'$.external_nonlinear_grid_sha256')), min(phi_phi), max(phi_phi)"
      " FROM cmb_predictions JOIN cmb_spectra USING(prediction_sha256)"
      " WHERE length(json_extract(configuration_json,"
      "'$.external_nonlinear_grid_sha256'))=64 AND solution='gr' AND ell=3",
      -1, &stmt, NULL);
  int failed =
      rc != SQLITE_OK || sqlite3_step(stmt) != SQLITE_ROW ||
      sqlite3_column_int(stmt, 0) != 2 ||
      !(sqlite3_column_double(stmt, 1) > 0.) ||
      !(sqlite3_column_double(stmt, 2) > sqlite3_column_double(stmt, 1));
  sqlite3_finalize(stmt);
  return failed;
}

/** Verify named and coherent conditions persist as distinct predictions. */
static int
scalar_initial_prediction_identity(sqlite3 *db, const char *path,
				   const derived_primordial_t *primordial,
				   const cmb_options_t *base)
{
  const double weights[] = {-1., .2, -.1, .03, .01};
  const camb_scalar_initial_condition_t conditions[] = {
      {.mode = CAMB_CDM_ISOCURVATURE},
      {.weights = weights},
  };
  cmb_options_t options = *base;
  for (size_t i = 0; i < sizeof conditions / sizeof conditions[0]; ++i) {
    options.scalar_initial = conditions + i;
    if (cmb_evaluate(path, "fixture-run", primordial, &options) ||
	cmb_evaluate(path, "fixture-run", primordial, &options))
      return 1;
  }
  sqlite3_stmt *stmt = NULL;
  int rc = sqlite3_prepare_v2(
      db,
      "SELECT count(DISTINCT "
      "json_extract(configuration_json,'$.scalar_initial')),"
      " min(tt), max(tt) FROM cmb_predictions JOIN cmb_spectra "
      "USING(prediction_sha256)"
      " WHERE (json_extract(configuration_json,'$.scalar_initial')=1 OR"
      " json_type(configuration_json,'$.scalar_initial')='array')"
      " AND solution='gr' AND ell=3",
      -1, &stmt, NULL);
  int failed =
      rc != SQLITE_OK || sqlite3_step(stmt) != SQLITE_ROW ||
      sqlite3_column_int(stmt, 0) != 2 ||
      !(sqlite3_column_double(stmt, 1) > 0.) ||
      !(sqlite3_column_double(stmt, 2) > sqlite3_column_double(stmt, 1));
  sqlite3_finalize(stmt);
  return failed;
}

/** Two Halofit fits on the same primordial record have separate cache keys. */
static int halofit_prediction_identity(sqlite3 *db, const char *path,
				       const derived_primordial_t *primordial,
				       const cmb_options_t *base)
{
  const camb_halofit_version_t models[] = {
      CAMB_HALOFIT_SMITH,
      CAMB_HALOFIT_BIRD,
  };
  cmb_c_projection_t projection = *base->c_projection;
  cmb_options_t options = *base;
  options.c_projection = &projection;
  for (size_t i = 0; i < sizeof models / sizeof models[0]; ++i) {
    projection.halofit = models[i];
    if (cmb_evaluate(path, "fixture-run", primordial, &options) ||
	cmb_evaluate(path, "fixture-run", primordial, &options))
      return 1;
  }
  sqlite3_stmt *stmt = NULL;
  int rc = sqlite3_prepare_v2(
      db,
      "SELECT count(DISTINCT json_extract(configuration_json,'$.halofit'))"
      " FROM cmb_predictions WHERE json_extract(configuration_json,'$.halofit')"
      " IN (1, 2)",
      -1, &stmt, NULL);
  int failed = rc != SQLITE_OK || sqlite3_step(stmt) != SQLITE_ROW ||
	       sqlite3_column_int(stmt, 0) != 2;
  sqlite3_finalize(stmt);
  return failed;
}

int main(int argc, char **argv)
{
  const size_t count = 4000;
  spectrum_point_t *points = NULL;
  derived_primordial_t primordial = {.name = "fixture",
				     .record_sha256 = "synthetic"};
  cmb_options_t options = {
      .cosmology = {67.4, .0224, .120, .054, .06, 3.046, .245, 2.7255, 1.},
      .lmax = CMB_HIGH_MIN_ELL,
      .nuisance = "{}",
      .solver_sha256 = "fixture",
      .template_sha256 = "fixture",
      .planck_sha256 = "",
      .clik_sha256 = "",
  };
  sqlite3 *db = NULL;
  int rc = 1;

  int standalone_only = argc > 1 && !strcmp(argv[1], "--standalone");
  if (standalone_only ? (argc != 3 && argc != 4)
		      : (argc != 4 && argc != 5 && argc != 6))
    return 2;
  const char *dbpath = argv[standalone_only ? 2 : 3];
  if (!standalone_only) {
    options.library = argv[1];
    options.template = argv[2];
    if (argc == 6) {
      options.clik = argv[4];
      options.planck_root = argv[5];
      CHECK(!cmb_check_clik(options.clik));
    }
  }
  if ((standalone_only && argc == 4) || (!standalone_only && argc == 5)) {
    options.planck_low = 1;
    options.a_planck = 1.;
    options.planck_root = argv[standalone_only ? 3 : 4];
  }
  points = calloc(count, sizeof *points);
  CHECK(points);
  for (size_t i = 0; i < count; ++i) {
    double k = 1e-7 * pow(1e9, (double)i / (double)(count - 1));
    double scalar = 2.1e-9 * pow(k / .05, -.035);
    double tensor = .01 * scalar;
    double scaled = k / .003;

    points[i] = (spectrum_point_t){
	k, scalar * (1. - .03 * exp(-scaled * scaled)), tensor, scalar, tensor};
  }
  points[count - 1].k = 100.;
  primordial.node_count = (int64_t)count;
  primordial.rows = points;
  const camb_gaussian_window_t counts = {
      .redshift = .5, .sigma = .15, .bias = 1.5};
  const camb_gaussian_window_t lensing = {.redshift = 1., .sigma = .2};
  const camb_count_terms_t terms = {
      .redshift_distortion = 1,
      .magnification = 1,
      .count_slope = .2,
  };
  cmb_options_t window_options = options;
  window_options.lmax = 4;
  CHECK(!cmb_print_windows(&window_options, &primordial, NULL,
			   &(camb_source_window_t){.gaussian = &counts},
			   &(camb_source_window_t){.gaussian = &lensing},
			   &terms, .001, .002, 5, -1., 0.));
  const cmb_c_projection_t previews[] = {
      {.k_min = .001, .k_max = .002, .k_count = 5, .lens_lmax = 10, .w0 = -1.},
      {.k_min = .001,
       .k_max = .002,
       .k_count = 5,
       .lens_lmax = 10,
       .w0 = -1.,
       .tensors = 1},
      {.k_min = .001,
       .k_max = .15,
       .k_count = 5,
       .lens_lmax = 10,
       .w0 = -1.2,
       .wa = .4,
       .halofit = CAMB_HALOFIT_TAKAHASHI},
  };
  window_options.print_points = 1;
  for (size_t i = 0; i < sizeof previews / sizeof previews[0]; ++i) {
    window_options.c_projection = previews + i;
    CHECK(!cmb_print_c_scalar(&window_options, &primordial));
  }
  CHECK(sqlite3_open_v2(dbpath, &db, SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE,
			NULL) == SQLITE_OK);
  CHECK(sqlite3_exec(db,
		     "CREATE TABLE derived_primordial(name TEXT PRIMARY KEY);"
		     "INSERT INTO derived_primordial VALUES('fixture');",
		     NULL, NULL, NULL) == SQLITE_OK);
  if (!standalone_only) {
    CHECK(!cmb_evaluate(dbpath, "fixture-run", &primordial, &options));
    CHECK(prediction_rows(db));
    CHECK(matches_reference(db));
    if (options.clik || options.planck_low)
      CHECK(prediction_has_scores(db));
    options.library = "unavailable-solver";
    CHECK(!cmb_evaluate(dbpath, "fixture-run", &primordial, &options));
  }
  const cmb_c_projection_t projection = {
      .k_min = .001,
      .k_max = .002,
      .w0 = -1.,
      .k_count = 5,
      .lens_lmax = 10,
  };
  const cmb_options_t standalone = {
      .c_projection = &projection,
      .cosmology = options.cosmology,
      .lmax = 4,
      .nuisance = "{}",
      .a_planck = 1.,
  };
  CHECK(!cmb_evaluate(dbpath, "fixture-run", &primordial, &standalone));
  CHECK(!cmb_evaluate(dbpath, "fixture-run", &primordial, &standalone));
  sqlite3_stmt *native = NULL;
  int query_rc = sqlite3_prepare_v2(
      db,
      "SELECT count(*) FROM cmb_spectra JOIN cmb_predictions "
      "USING(prediction_sha256)"
      " WHERE "
      "json_extract(configuration_json,'$.backend')='c-camb-1.6.6-scalar-v1'"
      " AND json_extract(configuration_json,'$.k_nodes')=5 AND ell BETWEEN 2 "
      "AND 4",
      -1, &native, NULL);
  int native_rows = query_rc == SQLITE_OK && sqlite3_step(native) == SQLITE_ROW
			? sqlite3_column_int(native, 0)
			: -1;
  sqlite3_finalize(native);
  CHECK(native_rows == 6);
  CHECK(!external_prediction_identity(db, dbpath, &primordial, &standalone));
  CHECK(!scalar_initial_prediction_identity(db, dbpath, &primordial,
					    &standalone));
  CHECK(!halofit_prediction_identity(db, dbpath, &primordial, &standalone));
  if (options.planck_low) {
    const cmb_c_projection_t scored_projection = {
	.k_min = .00008,
	.k_max = .08,
	.w0 = -1.,
	.k_count = 65,
	.lens_lmax = 40,
    };
    cmb_options_t scored = standalone;
    scored.c_projection = &scored_projection;
    scored.lmax = PLANCK_LOW_MAX_MULTIPOLE;
    scored.planck_low = 1;
    scored.exponential_reionization = 1;
    scored.planck_root = options.planck_root;
    CHECK(!cmb_evaluate(dbpath, "fixture-run", &primordial, &scored));
    sqlite3_stmt *scores = NULL;
    int score_rc = sqlite3_prepare_v2(
	db,
	"SELECT json_type(likelihood_json,'$.log_likelihood.gr.total')"
	" FROM cmb_predictions WHERE "
	"json_extract(configuration_json,'$.backend')"
	"='c-camb-1.6.6-scalar-v1' AND "
	"json_extract(configuration_json,'$.planck_low')=1",
	-1, &scores, NULL);
    int has_score =
	score_rc == SQLITE_OK && sqlite3_step(scores) == SQLITE_ROW &&
	sqlite3_column_type(scores, 0) == SQLITE_TEXT &&
	!strcmp((const char *)sqlite3_column_text(scores, 0), "real");
    sqlite3_finalize(scores);
    CHECK(has_score);
  }
  CHECK(sqlite3_exec(db, "UPDATE cmb_predictions SET likelihood_json='{}'",
		     NULL, NULL, NULL) == SQLITE_OK);
  CHECK(cmb_evaluate(dbpath, "fixture-run", &primordial,
		     standalone_only ? &standalone : &options));
  rc = 0;
out_close:
  sqlite3_close(db);
  free(points);
  return rc;
}
