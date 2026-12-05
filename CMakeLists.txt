cmake_minimum_required(VERSION 3.20)
project(LQCFlow LANGUAGES C)

set(CMAKE_C_STANDARD 23)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# Scalar C build.
if(NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
    message(FATAL_ERROR "LQCFlow requires a 64-bit target")
endif()
if(NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(AMD64|amd64|x86_64|X86_64)$")
    message(FATAL_ERROR "This release qualifies x86-64 only")
endif()
if(NOT WIN32 AND NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
    message(FATAL_ERROR "Standalone parent is supported on Windows and Linux")
endif()
if(WIN32 AND NOT MSVC)
    message(FATAL_ERROR "Use the x64 MSVC toolchain and Windows SDK")
endif()
if(CMAKE_CONFIGURATION_TYPES)
    message(FATAL_ERROR "Use a single-configuration generator (NMake, Ninja, Unix Makefiles)")
endif()

if(NOT "${LQCFLOW_WORKERS}" MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "LQCFLOW_WORKERS must be a positive integer")
endif()
if(NOT "${LQCFLOW_TASK_TIMEOUT}" MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "LQCFLOW_TASK_TIMEOUT must be a positive integer")
endif()

set(SOURCE "${CMAKE_CURRENT_SOURCE_DIR}/source")
set(INCLUDE "${CMAKE_CURRENT_SOURCE_DIR}/include")
set(NATIVE_CAMB "${CMAKE_CURRENT_SOURCE_DIR}/.tools/native-camb")
set(GEN "${CMAKE_CURRENT_SOURCE_DIR}/obj/generated")
set(PLANCK_DATA "${CMAKE_CURRENT_SOURCE_DIR}/obj/planck_data" CACHE PATH "Planck PR3 data cache")
set(PLANCK_ROOT "${PLANCK_DATA}/baseline/plc_3.0")

file(MAKE_DIRECTORY "${GEN}")
include(cmake/Identity.cmake)
source_identity()
include(cmake/EmbedSql.cmake)
embed_sql(database/schema.sql clean_schema.h CLEAN_SCHEMA_SQL "DDL")
embed_sql(database/schema.sql clean_seeds.h CLEAN_SEEDS_SQL SEEDS)
embed_sql(database/schema.sql clean_bootstrap.h CLEAN_BOOTSTRAP_SQL)
embed_sql(database/schema.sql registry_fixture_schema.h REGISTRY_FIXTURE_SQL REGISTRY)
embed_sql(database/schema.sql checkpoint_schema.h CHECKPOINT_SCHEMA_SQL CHECKPOINT)
embed_sql(database/schema.sql transfer_fixture_schema.h TRANSFER_FIXTURE_SQL TRANSFER)
embed_sql(database/schema.sql derived_schema.h DERIVED_SCHEMA_SQL DERIVED)
embed_sql(database/schema.sql cmb_schema.h CMB_SCHEMA_SQL CMB)

add_library(build_flags INTERFACE)
target_compile_definitions(build_flags INTERFACE
    BUILD_SOURCE_SHA=${BUILD_SOURCE_SHA} EQUATIONS_SHA=${EQUATIONS_SHA}
    LQCFLOW_WORKERS=${LQCFLOW_WORKERS} LQCFLOW_TASK_TIMEOUT=${LQCFLOW_TASK_TIMEOUT})
target_include_directories(build_flags INTERFACE "${INCLUDE}" "${GEN}")
if(MSVC)
    target_compile_options(build_flags INTERFACE /O2 /fp:strict /TC)
    target_link_libraries(build_flags INTERFACE psapi)
    target_compile_options(build_flags INTERFACE /W4)
    set(SQLITE_TARGET winsqlite3)
else()
    target_compile_options(build_flags INTERFACE -O3 -fno-fast-math -ffp-contract=off -march=x86-64 -mno-avx)
    target_compile_options(build_flags INTERFACE -Wall -Wextra -Wpedantic)
    find_package(Threads REQUIRED)
    target_link_libraries(build_flags INTERFACE m Threads::Threads)
    find_package(SQLite3 REQUIRED)
    set(SQLITE_TARGET SQLite::SQLite3)
endif()
file(GLOB_RECURSE core_sources CONFIGURE_DEPENDS "${SOURCE}/*.c")
list(REMOVE_ITEM core_sources "${SOURCE}/worker_main.c" "${SOURCE}/workflow/parent_main.c")
add_library(core STATIC ${core_sources})
target_link_libraries(core PUBLIC build_flags ${SQLITE_TARGET})

# The standalone worker handshake is the source digest, not a DLL hash.
file(CONFIGURE OUTPUT "${GEN}/worker_identity.c" CONTENT
    "const char worker_build_id[] = \"@BUILD_SOURCE_SHA@\";\n" @ONLY)
add_executable(worker "${SOURCE}/worker_main.c" "${GEN}/worker_identity.c")
set_target_properties(worker PROPERTIES OUTPUT_NAME _worker)
target_link_libraries(worker PRIVATE core)
# Bind the actual built worker bytes into the parent. Re-link whenever the
# worker is rebuilt, even if its source-level identity has not changed.
add_custom_command(OUTPUT "${GEN}/parent_identity.c"
    COMMAND "${CMAKE_COMMAND}" "-DWORKER=$<TARGET_FILE:worker>"
        "-DOUTPUT=${GEN}/parent_identity.c" "-DSOURCE_SHA=${BUILD_SOURCE_SHA}"
        "-DCATALOG_SHA=${CATALOG_SHA}" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ParentIdentity.cmake"
    DEPENDS worker "${GEN}/worker_identity.c" "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ParentIdentity.cmake"
    VERBATIM)
add_executable(parent "${SOURCE}/workflow/parent_main.c" "${GEN}/parent_identity.c")
set_target_properties(parent PROPERTIES OUTPUT_NAME lqcflow)
target_link_libraries(parent PRIVATE core ${CMAKE_DL_LIBS})
install(TARGETS parent worker RUNTIME DESTINATION .)

enable_testing()

function(add_lqc_test_program name)
    add_executable(test_${name} "tests/test_${name}.c")
    target_link_libraries(test_${name} PRIVATE ${ARGN})
endfunction()

function(add_lqc_test name library)
    add_lqc_test_program(${name} ${library})
    if(name STREQUAL "planck_low")
        add_test(NAME ${name} COMMAND "$<TARGET_FILE:test_${name}>" "${PLANCK_ROOT}")
    else()
        add_test(NAME ${name} COMMAND "${CMAKE_COMMAND}"
            "-DPROGRAM=$<TARGET_FILE:test_${name}>" "-DWORKER=$<TARGET_FILE:worker>"
            "-DIDENTITY=${BUILD_SOURCE_SHA}" "-DKIND=${name}"
            "-DROOT=${CMAKE_CURRENT_BINARY_DIR}/test-fixtures"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunTest.cmake")
    endif()
    set_tests_properties(${name} PROPERTIES TIMEOUT 600)
endfunction()

foreach(name IN ITEMS science dispatch checkpoint registry spectrum refinement
        angular_transfer transfer_bank
        derived_store late_background saha recombination registry_init schema cmb_projection
        cmb_history camb_neutrino camb_scalar camb_lensing camb_initial_power camb_tensor
        camb_vector camb_matter camb_halofit camb_source_window planck_low)
    add_lqc_test(${name} core)
endforeach()

add_test(NAME cli COMMAND "${CMAKE_COMMAND}"
    "-DPARENT=$<TARGET_FILE:parent>" "-DWORKER=$<TARGET_FILE:worker>"
    "-DPLANCK_DATA=${PLANCK_DATA}"
    "-DROOT=${CMAKE_CURRENT_BINARY_DIR}/cli-fixture" -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/TestCli.cmake")
set_tests_properties(cli PROPERTIES TIMEOUT 180)

add_lqc_test_program(cmb core ${CMAKE_DL_LIBS})
set(cmb_fixture "-DPROGRAM=$<TARGET_FILE:test_cmb>" "-DCAMB=${NATIVE_CAMB}/camb${CMAKE_SHARED_LIBRARY_SUFFIX}"
    "-DTEMPLATE=${NATIVE_CAMB}/HighLExtrapTemplate_lenspotentialCls.dat"
    "-DROOT=${CMAKE_CURRENT_BINARY_DIR}/test-fixtures")

add_test(NAME cmb_pipeline COMMAND "${CMAKE_COMMAND}" ${cmb_fixture}
    "-DKIND=cmb_c" "-DPLANCK=${PLANCK_ROOT}"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunTest.cmake")
set_tests_properties(cmb_pipeline PROPERTIES TIMEOUT 180)

add_test(NAME cmb_reference COMMAND "${CMAKE_COMMAND}" ${cmb_fixture}
    "-DKIND=cmb" "-DPLANCK=${PLANCK_ROOT}"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunTest.cmake")
set_tests_properties(cmb_reference PROPERTIES TIMEOUT 180)

if(TEST cmb_reference AND DEFINED ENV{LQCFLOW_CLIK_LIBRARY} AND NOT "$ENV{LQCFLOW_CLIK_LIBRARY}" STREQUAL "")
    file(REAL_PATH "$ENV{LQCFLOW_CLIK_LIBRARY}" clik_library
        BASE_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
    add_test(NAME cmb_planck COMMAND "${CMAKE_COMMAND}" ${cmb_fixture}
        "-DKIND=cmb_planck" "-DCLIK=${clik_library}"
        "-DPLANCK=${PLANCK_ROOT}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunTest.cmake")
    set_tests_properties(cmb_planck PROPERTIES TIMEOUT 180)
endif()
