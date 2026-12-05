# Isolated fixture. All generated files live in the build tree.
string(RANDOM LENGTH 16 ALPHABET 0123456789abcdef token)
set(ROOT "${ROOT}/layout ${token}")
if(EXISTS "${ROOT}")
    message(FATAL_ERROR "Fixture directory collision")
endif()
# Stage the actual installed layout. Keep fixture databases under database/,
# never in the source tree or the operator's research database directory.
file(MAKE_DIRECTORY "${ROOT}/bin" "${ROOT}/database" "${ROOT}/obj/planck_data")
file(COPY "${PARENT}" "${WORKER}" DESTINATION "${ROOT}/bin")
get_filename_component(parent_name "${PARENT}" NAME)
get_filename_component(worker_name "${WORKER}" NAME)
set(PARENT "${ROOT}/bin/${parent_name}")
set(WORKER "${ROOT}/bin/${worker_name}")
set(db "database/fixture.sqlite3")
function(run expected)
    execute_process(COMMAND "${PARENT}" ${ARGN} WORKING_DIRECTORY "${ROOT}"
        RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT rc EQUAL 0 OR NOT out MATCHES "${expected}")
        message(FATAL_ERROR "CLI ${ARGN}: ${rc}\n${out}\n${err}")
    endif()
    set(last_output "${out}" PARENT_SCOPE)
endfunction()
run("parent; SQLite" --version)
run("\"passed\":true" build-check)
# The installed parent must reject a modified sibling without launching it.
file(MAKE_DIRECTORY "${ROOT}/bad-pair")
file(COPY "${PARENT}" "${WORKER}" DESTINATION "${ROOT}/bad-pair")
get_filename_component(parent_name "${PARENT}" NAME)
get_filename_component(worker_name "${WORKER}" NAME)
file(APPEND "${ROOT}/bad-pair/${worker_name}" "changed")
execute_process(COMMAND "${ROOT}/bad-pair/${parent_name}" build-check RESULT_VARIABLE bad_rc OUTPUT_VARIABLE bad_out)
if(NOT bad_rc EQUAL 1 OR NOT bad_out MATCHES "\"passed\":false")
    message(FATAL_ERROR "Altered sibling worker was not rejected")
endif()
file(REMOVE_RECURSE "${ROOT}/bad-pair")
run("\"passed\":true" background-check)
run("cmb --c-scalar" cmb --help)
run("\"reionization_model\":\"exponential\"" cmb --history-only --reionization-exp --tau 0.054)
run("\"event\":\"saha_equilibrium\"" saha-equilibrium
    --n-h 1e9 --helium-y 0.245 --temperature 6800)
run("\"event\":\"recombination\"" recombination --hubble 67.4 --omega-b 0.0224
    --omega-c 0.12 --temperature 2.7255 --neff 3.046 --sum-mnu 0.06
    --helium-y 0.245 --nodes 1001)
execute_process(COMMAND "${PARENT}" saha-equilibrium
    --n-h 0 --helium-y 0.245 --temperature 6800
    WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE saha_bad)
if(NOT saha_bad EQUAL 2)
    message(FATAL_ERROR "Saha equilibrium accepted zero hydrogen density")
endif()
run("\"passed\":true" init-db --db "${db}")
file(SHA256 "${ROOT}/${db}" before)
execute_process(COMMAND "${PARENT}" init-db --db "${db}"
    WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE rc)
if(rc EQUAL 0)
    message(FATAL_ERROR "Existing database accepted by init-db")
endif()
run("\"cases\":36" registry --db "${db}" --family background)
# Absolute paths remain supported from arbitrary working directories.
execute_process(COMMAND "${PARENT}" registry --db "${ROOT}/${db}" --family background
    WORKING_DIRECTORY "${ROOT}/obj" RESULT_VARIABLE absolute_rc OUTPUT_VARIABLE absolute_out)
if(NOT absolute_rc EQUAL 0 OR NOT absolute_out MATCHES "\"cases\":36")
    message(FATAL_ERROR "Explicit absolute database path was not honored")
endif()
# Missing paths must fail without creating database files.
execute_process(COMMAND "${PARENT}" registry --db database/missing.sqlite3 --family background
    WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE missing_rc)
if(missing_rc EQUAL 0 OR EXISTS "${ROOT}/database/missing.sqlite3")
    message(FATAL_ERROR "Missing registry created a database or succeeded")
endif()
# A missing worker is a failed acquisition, not an accepted executable pair.
file(RENAME "${WORKER}" "${ROOT}/obj/${worker_name}")
execute_process(COMMAND "${PARENT}" build-check RESULT_VARIABLE missing_worker_rc OUTPUT_VARIABLE missing_worker_out)
file(RENAME "${ROOT}/obj/${worker_name}" "${WORKER}")
if(NOT missing_worker_rc EQUAL 1 OR NOT missing_worker_out MATCHES "\"passed\":false")
    message(FATAL_ERROR "Missing sibling worker was not rejected")
endif()
file(SHA256 "${ROOT}/${db}" after)
if(NOT before STREQUAL after)
    message(FATAL_ERROR "Read-only registry or rejected initialization changed database")
endif()
execute_process(COMMAND "${PARENT}" cmb --c-scalar --halofit --w0 -1.2 --wa 0.4
    --run missing-run --history instant --factor 1 --window 0.75
    --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10
    --db "${db}"
    WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE scalar_rc ERROR_VARIABLE scalar_err)
if(NOT scalar_rc EQUAL 1 OR NOT scalar_err MATCHES "Cannot load requested checkpoint run")
    message(FATAL_ERROR "C scalar CLI did not reject an unknown run: ${scalar_rc}\n${scalar_err}")
endif()
if(EXISTS "${PLANCK_DATA}/COM_Likelihood_Data-baseline_R3.00.tar.gz")
    # The fixture bin contains only the parent and worker executables.
    execute_process(COMMAND "${PARENT}" cmb --c-scalar --planck-low
        --planck-data "${PLANCK_DATA}" --run missing-run --history instant
        --factor 1 --window 0.75 --k-min 0.00008 --k-max 0.08 --db "${db}"
        WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE planck_rc ERROR_VARIABLE planck_err)
    if(NOT planck_rc EQUAL 1 OR NOT planck_err MATCHES "Cannot load requested checkpoint run")
        message(FATAL_ERROR "C Planck CLI did not reach run lookup: ${planck_rc}\n${planck_err}")
    endif()
endif()
file(WRITE "${ROOT}/ratio-grid.txt" "2 2\n0.001 0.01\n0 2 2\n10 1 1\n")
set(external_args cmb --c-scalar --nonlinear-ratio ratio-grid.txt
    --run missing-run --history instant --factor 1 --window 0.75
    --k-min 0.001 --k-max 0.002 --db "${db}")
execute_process(COMMAND "${PARENT}" ${external_args}
    WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE ratio_rc ERROR_VARIABLE ratio_err)
if(NOT ratio_rc EQUAL 1 OR NOT ratio_err MATCHES "Cannot load requested checkpoint run")
    message(FATAL_ERROR "Valid nonlinear ratio grid rejected: ${ratio_rc}\n${ratio_err}")
endif()
set(power_args cmb --c-scalar --power-law --k-min 0.001 --k-max 0.002
    --k-nodes 5 --lmax 4 --lens-lmax 10 --points --tensors
    --primordial-at 2.1e-11 --db database/unused.sqlite3)
run("\"primordial_model\":\"power-law\"" ${power_args})
string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":3,[^}]+}" linear_row "${last_output}")
string(JSON linear_phi GET "${linear_row}" phi_phi)
run("\"lensing_model\":\"external-ratio\"" ${power_args} --nonlinear-ratio ratio-grid.txt)
string(REGEX MATCH "\\{\"event\":\"cmb_point\",\"solution\":\"gr\",\"ell\":3,[^}]+}" external_row "${last_output}")
string(JSON external_phi GET "${external_row}" phi_phi)
if(NOT external_phi GREATER linear_phi OR EXISTS "${ROOT}/database/unused.sqlite3")
    message(FATAL_ERROR "Standalone power-law projection did not apply the grid or created a database")
endif()
run("\"event\":\"cmb_matter_power\"" cmb --matter-power 0 --power-law
    --nonlinear-ratio ratio-grid.txt --k-min 0.001 --k-max 0.002 --k-nodes 3)
string(REGEX MATCH "\\{[^}]+}" external_matter "${last_output}")
string(JSON matter_ratio GET "${external_matter}" external_amplitude_ratio)
string(JSON matter_linear GET "${external_matter}" gr_linear_mpc3)
string(JSON matter_external GET "${external_matter}" gr_external_mpc3)
if(NOT matter_ratio EQUAL 2 OR NOT matter_external GREATER matter_linear)
    message(FATAL_ERROR "External CAMB ratio did not correct matter power")
endif()
file(APPEND "${ROOT}/ratio-grid.txt" "extra\n")
execute_process(COMMAND "${PARENT}" ${external_args}
    WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE ratio_rc ERROR_VARIABLE ratio_err)
if(NOT ratio_rc EQUAL 1 OR NOT ratio_err MATCHES "Invalid external nonlinear ratio grid")
    message(FATAL_ERROR "Malformed nonlinear ratio grid accepted: ${ratio_rc}\n${ratio_err}")
endif()
run("\"event\":\"cmb_matter_power\"" cmb --matter-power 20 --power-law --second-order --sigma8
    --k-min 0.0001 --k-max 0.03 --k-nodes 7 --sum-mnu 0 --db database/unused.sqlite3)
string(REGEX MATCHALL "\\{[^}]+}" matter_rows "${last_output}")
list(LENGTH matter_rows matter_count)
if(NOT matter_count EQUAL 8 OR EXISTS "${ROOT}/database/unused.sqlite3")
    message(FATAL_ERROR "Standalone matter power returned the wrong grid or created a database")
endif()
list(GET matter_rows 0 matter_first)
list(GET matter_rows 6 matter_last)
list(GET matter_rows 7 sigma)
string(JSON radius GET "${sigma}" radius_mpc_over_h)
string(JSON rms GET "${sigma}" gr_sigma)
string(JSON nested GET "${sigma}" gr_nested_sigma)
string(JSON growth GET "${sigma}" gr_fsigma)
# Apply the same top-hat quadrature to the seven CAMB reference powers.
if(NOT radius EQUAL 8 OR rms LESS 0.01136 OR rms GREATER 0.01140 OR
   nested LESS 0.01461 OR nested GREATER 0.01466 OR
   growth LESS 0.011339 OR growth GREATER 0.011342)
    message(FATAL_ERROR "Finite-band sigma8 disagrees with the matched CAMB powers")
endif()
string(JSON first_linear GET "${matter_first}" gr_linear_mpc3)
string(JSON first_nonlinear GET "${matter_first}" gr_second_order_mpc3)
string(JSON last_linear GET "${matter_last}" gr_linear_mpc3)
string(JSON last_nonlinear GET "${matter_last}" gr_second_order_mpc3)
string(JSON last_velocity GET "${matter_last}" gr_velocity_ratio)
# CAMB 1.6.6 linear P(k=0.03 Mpc^-1, z=20) = 167.428796 Mpc^3.
if(NOT first_linear EQUAL first_nonlinear OR last_linear LESS 167.25 OR
   last_linear GREATER 167.60 OR NOT last_nonlinear LESS last_linear OR
   NOT last_velocity LESS 1)
    message(FATAL_ERROR "Matter power or the second-order correction disagrees with the reference")
endif()
# CAMB 1.6.6 at z=20, k=0.03 Mpc^-1, and zero massive neutrinos.
function(check_matter_initial minimum maximum)
    run("\"event\":\"cmb_matter_power\"" cmb --matter-power 20 --power-law
        --k-min 0.001 --k-max 0.03 --k-nodes 3 --sum-mnu 0 ${ARGN})
    string(REGEX MATCHALL "\\{[^}]+}" rows "${last_output}")
    list(GET rows 2 row)
    string(JSON power GET "${row}" gr_linear_mpc3)
    if(power LESS minimum OR power GREATER maximum)
        message(FATAL_ERROR "CAMB initial condition ${ARGN} produced P(k)=${power}")
    endif()
endfunction()
check_matter_initial(4.43 4.46 --scalar-initial cdm)
check_matter_initial(2.75 2.78 --scalar-initial neutrino-velocity)
check_matter_initial(178.2 178.8 --initial-vector -1,0.2,-0.1,0.03,0.01)
run("\"event\":\"cmb_point\"" cmb --c-scalar --power-law --scalar-initial cdm
    --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 4 --lens-lmax 10 --points)
# CAMB 1.6.6 density-only counts and lensing potential over the same finite band.
run("\"event\":\"cmb_source_window\"" cmb --source-windows --power-law
    --initial-vector -1,0.2,-0.1,0.03,0.01 --tau 0 --sum-mnu 0
    --counts-z 0.5 --counts-sigma 0.15 --counts-bias 1.5 --lensing-z 1
    --lensing-sigma 0.2 --k-min 0.001 --k-max 0.002 --k-nodes 33 --lmax 2)
string(JSON counts GET "${last_output}" gr counts_counts)
string(JSON potential GET "${last_output}" gr potential_potential)
string(JSON cross GET "${last_output}" gr counts_potential)
if(counts LESS 3.84e-6 OR counts GREATER 3.89e-6 OR
   potential LESS 6.00e-10 OR potential GREATER 6.08e-10 OR
   cross LESS 4.70e-8 OR cross GREATER 4.76e-8)
    message(FATAL_ERROR "Mixed source-window spectra disagree with CAMB 1.6.6")
endif()
run("\"event\":\"cmb_21cm\"" cmb --21cm --line-reionization --power-law
    --scalar-initial cdm --reionization-exp --tau 0.054 --sum-mnu 0
    --line-z 39 --line-sigma-a 0.001 --k-min 0.001 --k-max 0.002 --k-nodes 5 --lmax 2)
# CAMB 1.6.6 total matter x Newtonian CDM velocity on the seven-node band.
string(JSON last_density_velocity GET "${matter_last}" gr_density_velocity_mpc3)
if(last_density_velocity LESS 166.80 OR last_density_velocity GREATER 166.94)
    message(FATAL_ERROR "Density-velocity cross power disagrees with CAMB 1.6.6")
endif()
run("\"event\":\"cmb_matter_sigma\"" cmb --matter-power 0 --power-law --sigma8
    --k-min 0.0001 --k-max 0.03 --k-nodes 7 --sum-mnu 0)
string(REGEX MATCHALL "\\{[^}]+}" today_rows "${last_output}")
list(GET today_rows 7 today_growth)
string(JSON growth_today GET "${today_growth}" gr_fsigma)
# Matched CAMB cross covariance / sigma = 0.09847661784726511.
if(growth_today LESS 0.09846 OR growth_today GREATER 0.09849)
    message(FATAL_ERROR "Finite-band f sigma8 today disagrees with CAMB 1.6.6")
endif()
run("\"event\":\"cmb_matter_sigma\"" cmb --matter-power 20 --power-law --sigma8
    --k-min 0.0001 --k-max 0.2 --k-nodes 33 --sum-mnu 0.06)
string(REGEX MATCHALL "\\{[^}]+}" massive_rows "${last_output}")
list(GET massive_rows 33 massive_growth)
string(JSON growth_massive GET "${massive_growth}" gr_fsigma)
# CAMB 1.6.6 with one thermal massive eigenstate on the matched band.
if(growth_massive LESS 0.04555 OR growth_massive GREATER 0.04562)
    message(FATAL_ERROR "Massive-neutrino growth disagrees with CAMB 1.6.6")
endif()
run("\"event\":\"cmb_matter_power\"" cmb --matter-power 0 --power-law --halofit
    --sum-mnu 0 --k-min 0.001 --k-max 1 --k-nodes 49)
string(REGEX MATCHALL "\\{[^}]+}" halofit_rows "${last_output}")
list(GET halofit_rows 48 halofit_last)
string(JSON halofit_power GET "${halofit_last}" gr_halofit_mpc3)
# CAMB 1.6.6 Takahashi P_NL(k=1 Mpc^-1, z=0) = 888.43192536 Mpc^3.
if(halofit_power LESS 875 OR halofit_power GREATER 902)
    message(FATAL_ERROR "Matter Halofit disagrees with CAMB 1.6.6")
endif()
# CAMB 1.6.6 at z=0 and k=1 Mpc^-1: original 819.09, Bird 825.55,
# and Peacock 834.79 Mpc^3. The intervals also distinguish the branches.
function(check_halofit_model model minimum maximum)
    run("\"nonlinear_model\":\"halofit-${model}\"" cmb --matter-power 0
        --power-law --halofit-model "${model}" --sum-mnu 0
        --k-min 0.001 --k-max 1 --k-nodes 49 ${ARGN})
    string(REGEX MATCHALL "\\{[^}]+}" model_rows "${last_output}")
    list(GET model_rows 48 model_last)
    string(JSON power GET "${model_last}" gr_halofit_mpc3)
    if(power LESS minimum OR power GREATER maximum)
        message(FATAL_ERROR "Halofit ${model} disagrees with CAMB at k=1: ${power}")
    endif()
endfunction()
check_halofit_model(smith 817 822)
check_halofit_model(bird 823 828)
check_halofit_model(peacock 832 838)
# CAMB 1.6.6 gives 910.38 Mpc^3 for this evolving dark-energy case.
check_halofit_model(casarini 884 938 --w0 -1.2 --wa 0.4)
# CAMB 1.6.6 Mead 2020 gives 843.49 Mpc^3 at k=1.
check_halofit_model(mead2020 835 852)
run("\"lensing_model\":\"halofit-mead2020\"" cmb --c-scalar --power-law
    --halofit-model mead2020 --sum-mnu 0 --k-min 0.001 --k-max 0.15
    --k-nodes 5 --lmax 4 --lens-lmax 10)
# CAMB 1.6.6 gives 17.35044 Mpc^3 at z=3, k=1 with sum m_nu=0.06 eV.
run("\"nonlinear_model\":\"halofit-mead2020\"" cmb --matter-power 3
    --power-law --halofit-model mead2020 --sum-mnu 0.06
    --k-min 0.001 --k-max 1 --k-nodes 49)
string(REGEX MATCHALL "\\{[^}]+}" hmcode_rows "${last_output}")
list(GET hmcode_rows 48 hmcode_last)
string(JSON hmcode_power GET "${hmcode_last}" gr_halofit_mpc3)
if(hmcode_power LESS 16.83 OR hmcode_power GREATER 17.87)
    message(FATAL_ERROR "Mead 2020 disagrees with CAMB at z=3, k=1: ${hmcode_power}")
endif()

# Start a named checkpoint run against a fresh database.
set(db "database/run.sqlite3")
set(ENV{LQCFLOW_TASK_TIMEOUT} 1801)
run("checkpoint_commit" run --db "${db}" --run cli-test --workers 1)
if(NOT last_output MATCHES "\"watchdog_seconds\":1801")
    message(FATAL_ERROR "LQCFLOW_TASK_TIMEOUT override was not applied")
endif()
run("checkpoint_status" checkpoint-production --db "${db}" --run cli-test-background --family background --status)
string(JSON background_completed GET "${last_output}" completed)
if(background_completed LESS 1)
    message(FATAL_ERROR "Named production run committed no tasks")
endif()
execute_process(COMMAND "${PARENT}" study-plan --db "${db}"
    WORKING_DIRECTORY "${ROOT}" RESULT_VARIABLE removed_study_rc)
if(NOT removed_study_rc EQUAL 2)
    message(FATAL_ERROR "Removed study command is still available")
endif()
file(REMOVE_RECURSE "${ROOT}")
