# Test registration (gated by EXASIM_BUILD_TESTS; wired from install/CMakeLists.txt).
#
# B1-B4: out-of-tree consumer tests. run-consumer-tests.sh installs this build to a
# temp prefix, then for each project under tests/consumers/:
#   B3  asserts the consumer CMakeLists does NOT reference the Exasim source tree;
#   B2  configures it ONLY via find_package(Exasim) and builds it;
#   B4  runs it (if it ships a pdeapp.txt) and checks the QoI gate.
# This catches export/packaging regressions a normal in-tree build would miss.
#
# Run everything with `bash tests/run-tests.sh` (configures with
# EXASIM_BUILD_TESTS=ON, builds, runs ctest).
cmake_minimum_required(VERSION 3.16)


# Backend material-database appstruct conversion.  This is intentionally scoped
# to the appstruct-based reader used by the backend initialization path; PSAAP
# does not build the older standalone backend/Materials module.
add_executable(appstruct_materialdatabase_test
  "${EXASIM_DIR}/tests/materials/appstruct_materialdatabase_test.cpp")
target_include_directories(appstruct_materialdatabase_test PRIVATE
  "${EXASIM_DIR}")
target_compile_features(appstruct_materialdatabase_test PRIVATE cxx_std_17)
add_test(NAME appstruct_materialdatabase
  COMMAND appstruct_materialdatabase_test
    "${CMAKE_CURRENT_BINARY_DIR}")
set_tests_properties(appstruct_materialdatabase PROPERTIES TIMEOUT 60)

if(TARGET Kokkos::kokkos)
  add_executable(avfield_bounds_test "${EXASIM_DIR}/tests/unit/avfield_bounds.cpp")
  target_include_directories(avfield_bounds_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
  target_link_libraries(avfield_bounds_test PRIVATE Kokkos::kokkos)
  target_compile_features(avfield_bounds_test PRIVATE cxx_std_17)
  add_test(NAME avfield_bounds COMMAND avfield_bounds_test)
  add_test(NAME avfield_bounds_reject_nc
    COMMAND "${CMAKE_COMMAND}" "-DEXECUTABLE=$<TARGET_FILE:avfield_bounds_test>"
      -DMODE=bad-nc "-DEXPECTED=Avfield input count exceeds model capacity."
      -P "${EXASIM_DIR}/tests/unit/expect_failure.cmake")
  set_tests_properties(avfield_bounds avfield_bounds_reject_nc PROPERTIES TIMEOUT 60)

  if(EXASIM_ENZYME)
    get_property(_enzyme_builtin_ids GLOBAL PROPERTY EXASIM_BM_IDS)
    foreach(name enzyme_jvp enzyme_pointwise_edges)
      add_executable(${name}_test "${EXASIM_DIR}/tests/unit/${name}.cpp")
      target_link_libraries(${name}_test PRIVATE ExasimHeaders Kokkos::kokkos)
      add_test(NAME ${name} COMMAND ${name}_test)
      set_tests_properties(${name} PROPERTIES TIMEOUT 60)
    endforeach()
    add_test(NAME enzyme_avfield_reject_nc
      COMMAND "${CMAKE_COMMAND}" "-DEXECUTABLE=$<TARGET_FILE:enzyme_pointwise_edges_test>"
        -DMODE=bad-av-nc "-DEXPECTED=Avfield input count exceeds model capacity."
        -P "${EXASIM_DIR}/tests/unit/expect_failure.cmake")
    set_tests_properties(enzyme_avfield_reject_nc PROPERTIES TIMEOUT 60)

    if("1" IN_LIST _enzyme_builtin_ids AND "4" IN_LIST _enzyme_builtin_ids)
      set(_enzyme_builtin_target builtinmodelserial)
      if(EXASIM_CUDA)
        set(_enzyme_builtin_target builtinmodelcuda)
      elseif(EXASIM_HIP)
        set(_enzyme_builtin_target builtinmodelhip)
      endif()
      add_executable(enzyme_generated_test "${EXASIM_DIR}/tests/unit/enzyme_generated.cpp")
      target_link_libraries(enzyme_generated_test PRIVATE ExasimHeaders ${_enzyme_builtin_target} Kokkos::kokkos)
      add_test(NAME enzyme_generated COMMAND enzyme_generated_test)
      set_tests_properties(enzyme_generated PROPERTIES TIMEOUT 60)
    endif()

    if(NOT EXASIM_CUDA AND NOT EXASIM_HIP)
      add_executable(enzyme_residual_test "${EXASIM_DIR}/tests/unit/enzyme_residual.cpp")
      target_link_libraries(enzyme_residual_test PRIVATE ExasimHeaders Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
      add_test(NAME enzyme_residual COMMAND enzyme_residual_test)
      set_tests_properties(enzyme_residual PROPERTIES TIMEOUT 60)

      # Use MPI only for this test. Keep the solver build options unchanged.
      find_package(MPI QUIET COMPONENTS CXX)
      if(TARGET MPI::MPI_CXX AND MPIEXEC_EXECUTABLE)
        add_executable(enzyme_residual_mpi_test "${EXASIM_DIR}/tests/unit/enzyme_residual_mpi.cpp")
        target_compile_definitions(enzyme_residual_mpi_test PRIVATE HAVE_MPI)
        target_link_libraries(enzyme_residual_mpi_test PRIVATE
          ExasimHeaders Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES} MPI::MPI_CXX)
        add_test(NAME enzyme_residual_mpi COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
          ${MPIEXEC_PREFLAGS} $<TARGET_FILE:enzyme_residual_mpi_test> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(enzyme_residual_mpi PROPERTIES TIMEOUT 60 PROCESSORS 2)
      endif()
    endif()

    if(TARGET cpupreEXASIM_static)
      find_package(Python3 REQUIRED COMPONENTS Interpreter)
      set(_enzyme_poisson_providers cpp)
      if("1" IN_LIST _enzyme_builtin_ids AND TARGET "${BM_CPU_LIB}")
        list(APPEND _enzyme_poisson_providers builtin)
      endif()
      foreach(provider IN LISTS _enzyme_poisson_providers)
        add_executable(enzyme_poisson_${provider}_test "${EXASIM_DIR}/tests/unit/enzyme_poisson.cpp")
        target_link_libraries(enzyme_poisson_${provider}_test PRIVATE ExasimHeaders cpupreEXASIM_static)
        if(provider STREQUAL "builtin")
          target_compile_definitions(enzyme_poisson_${provider}_test PRIVATE ENZYME_TEST_BUILTIN _BUILTINLIBRARY)
          target_link_libraries(enzyme_poisson_${provider}_test PRIVATE ${BM_CPU_LIB})
        endif()
        set(_case_dir "${CMAKE_CURRENT_BINARY_DIR}/enzyme_poisson_${provider}")
        file(MAKE_DIRECTORY "${_case_dir}")
        configure_file("${EXASIM_DIR}/apps/poisson/poisson2d/grid.bin" "${_case_dir}/grid.bin" COPYONLY)
        configure_file("${EXASIM_DIR}/apps/poisson/poisson2d/pdemodel.txt" "${_case_dir}/pdemodel.txt" COPYONLY)
        file(READ "${EXASIM_DIR}/apps/poisson/poisson2d/pdeapp.txt" _case)
        string(REPLACE "mpiprocs = 2;" "mpiprocs = 1;" _case "${_case}")
        if(provider STREQUAL "builtin")
          string(REPLACE "builtinmodelID = 0;" "builtinmodelID = 1;" _case "${_case}")
        endif()
        file(WRITE "${_case_dir}/pdeapp.txt" "${_case}")
        add_test(NAME enzyme_poisson_${provider}
          COMMAND "${Python3_EXECUTABLE}" "${EXASIM_DIR}/tests/unit/run_enzyme_poisson.py"
            $<TARGET_FILE:enzyme_poisson_${provider}_test> "${_case_dir}")
        set_tests_properties(enzyme_poisson_${provider} PROPERTIES TIMEOUT 120
          ENVIRONMENT "EXASIM_ROOT=${EXASIM_DIR};EXASIM_DATA_DIR=${EXASIM_DIR}/backend/Preprocessing")
      endforeach()
    endif()
  endif()

  if(NOT EXASIM_CUDA AND NOT EXASIM_HIP)
    # Exercise the boundary workspace with Enzyme disabled.
    add_executable(boundary_workspace_test "${EXASIM_DIR}/tests/unit/boundary_workspace.cpp")
    target_include_directories(boundary_workspace_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
    target_link_libraries(boundary_workspace_test PRIVATE Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
    target_compile_features(boundary_workspace_test PRIVATE cxx_std_17)
    add_test(NAME boundary_workspace COMMAND boundary_workspace_test)
    set_tests_properties(boundary_workspace PROPERTIES TIMEOUT 60)

    # Analytic callbacks exercise the AD driver contract without a plugin.
    add_executable(enzyme_driver_abi_test "${EXASIM_DIR}/tests/unit/enzyme_driver_abi.cpp")
    target_include_directories(enzyme_driver_abi_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
    target_link_libraries(enzyme_driver_abi_test PRIVATE Kokkos::kokkos)
    target_compile_features(enzyme_driver_abi_test PRIVATE cxx_std_17)
    target_compile_definitions(enzyme_driver_abi_test PRIVATE HAVE_ENZYME)
    add_test(NAME enzyme_driver_abi COMMAND enzyme_driver_abi_test)
    set_tests_properties(enzyme_driver_abi PROPERTIES TIMEOUT 60)

    # Exercise both device-setup implementations with host allocations, including
    # on CPU-only CI where the GPU constructor would otherwise be compiled out.
    foreach(variant templated legacy)
      add_executable(device_solution_${variant}_test "${EXASIM_DIR}/tests/unit/device_solution.cpp")
      target_include_directories(device_solution_${variant}_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
      # The setup headers emit BLAS calls in unoptimized builds, even when the
      # fixture only exercises allocation and metadata copying.
      target_link_libraries(device_solution_${variant}_test PRIVATE
        Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
      target_compile_features(device_solution_${variant}_test PRIVATE cxx_std_17)
      if(variant STREQUAL "legacy")
        target_compile_definitions(device_solution_${variant}_test PRIVATE TEST_LEGACY_SETUP)
      endif()
      add_test(NAME device_solution_${variant} COMMAND device_solution_${variant}_test)
      set_tests_properties(device_solution_${variant} PROPERTIES TIMEOUT 60)
    endforeach()
  endif()

  add_executable(auxiliary_trial_test "${EXASIM_DIR}/tests/unit/auxiliary_trial.cpp")
  target_include_directories(auxiliary_trial_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
  target_link_libraries(auxiliary_trial_test PRIVATE Kokkos::kokkos)
  target_compile_features(auxiliary_trial_test PRIVATE cxx_std_17)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(auxiliary_trial_test PRIVATE -ffast-math)
  endif()
  add_test(NAME auxiliary_trial COMMAND auxiliary_trial_test)
  set_tests_properties(auxiliary_trial PROPERTIES TIMEOUT 60)
  foreach(mode bad-extent null-state)
    add_test(NAME auxiliary_trial_${mode} COMMAND auxiliary_trial_test ${mode})
    set_tests_properties(auxiliary_trial_${mode} PROPERTIES TIMEOUT 60 WILL_FAIL TRUE)
  endforeach()

  # Exercises the real auxiliary Newton solver with a failed logarithmic EOS
  # trial, restored seed, and a signed auxiliary variable. NORM uses CPU BLAS.
  if(NOT EXASIM_CUDA AND NOT EXASIM_HIP)
    add_executable(auxiliary_eos_trial_test "${EXASIM_DIR}/tests/unit/auxiliary_eos_trial.cpp")
    target_include_directories(auxiliary_eos_trial_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
    target_link_libraries(auxiliary_eos_trial_test PRIVATE Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
    target_compile_features(auxiliary_eos_trial_test PRIVATE cxx_std_17)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
      target_compile_options(auxiliary_eos_trial_test PRIVATE -ffast-math)
    endif()
    add_test(NAME auxiliary_eos_trial COMMAND auxiliary_eos_trial_test)
    set_tests_properties(auxiliary_eos_trial PROPERTIES TIMEOUT 60)

    # Actual solver routines with small analytic operators. These fixtures use
    # host arrays; the production algorithms still dispatch through Kokkos/BLAS.
    foreach(name gmres_recycling ldg_matvec_consistency rb_projection nonlinear_rb_retry)
      add_executable(${name}_test "${EXASIM_DIR}/tests/unit/${name}.cpp")
      target_include_directories(${name}_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
      target_link_libraries(${name}_test PRIVATE Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
      target_compile_features(${name}_test PRIVATE cxx_std_17)
      if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${name}_test PRIVATE -ffast-math)
      endif()
      add_test(NAME ${name} COMMAND ${name}_test)
      set_tests_properties(${name} PROPERTIES TIMEOUT 60)
    endforeach()

    foreach(variant templated legacy)
      add_executable(rb_workspace_${variant}_test "${EXASIM_DIR}/tests/unit/rb_workspace.cpp")
      target_include_directories(rb_workspace_${variant}_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
      target_link_libraries(rb_workspace_${variant}_test PRIVATE
        Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
      target_compile_features(rb_workspace_${variant}_test PRIVATE cxx_std_17)
      if(variant STREQUAL "legacy")
        target_compile_definitions(rb_workspace_${variant}_test PRIVATE TEST_LEGACY_SETUP)
      endif()
      add_test(NAME rb_workspace_${variant} COMMAND rb_workspace_${variant}_test)
      set_tests_properties(rb_workspace_${variant} PROPERTIES TIMEOUT 60)
    endforeach()

    if(TARGET MPI::MPI_CXX)
      add_executable(rb_mpi_reductions_test "${EXASIM_DIR}/tests/unit/rb_mpi_reductions.cpp")
      target_include_directories(rb_mpi_reductions_test PRIVATE "${EXASIM_DIR}" "${EXASIM_DIR}/include")
      target_link_libraries(rb_mpi_reductions_test PRIVATE Kokkos::kokkos MPI::MPI_CXX ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
      target_compile_features(rb_mpi_reductions_test PRIVATE cxx_std_17)
      add_test(NAME rb_mpi_reductions COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:rb_mpi_reductions_test> ${MPIEXEC_POSTFLAGS})
      set_tests_properties(rb_mpi_reductions PROPERTIES TIMEOUT 60 PROCESSORS 2)
    endif()
  endif()

  add_executable(helmholtz_model_test
    "${EXASIM_DIR}/tests/unit/helmholtz_model.cpp")
  target_include_directories(helmholtz_model_test PRIVATE
    "${EXASIM_DIR}" "${EXASIM_DIR}/include")
  target_link_libraries(helmholtz_model_test PRIVATE
    ${EXASIM_HELMHOLTZ_MODEL_TARGET} Kokkos::kokkos)
  target_compile_features(helmholtz_model_test PRIVATE cxx_std_17)
  add_test(NAME helmholtz_model COMMAND helmholtz_model_test)
  set_tests_properties(helmholtz_model PROPERTIES TIMEOUT 60)

  add_executable(material_properties_nonuniform_test
    "${EXASIM_DIR}/tests/materials/material_properties_nonuniform_test.cpp")
  target_include_directories(material_properties_nonuniform_test PRIVATE
    "${EXASIM_DIR}")
  target_link_libraries(material_properties_nonuniform_test PRIVATE Kokkos::kokkos)
  target_compile_features(material_properties_nonuniform_test PRIVATE cxx_std_17)
  add_test(NAME material_properties_nonuniform
    COMMAND material_properties_nonuniform_test)
  set_tests_properties(material_properties_nonuniform PROPERTIES TIMEOUT 60)

  add_executable(wequation_material_split_test
    "${EXASIM_DIR}/tests/materials/wequation_material_split_test.cpp")
  target_include_directories(wequation_material_split_test PRIVATE
    "${EXASIM_INCLUDE_DIR}" "${EXASIM_DIR}")
  target_link_libraries(wequation_material_split_test PRIVATE
    Kokkos::kokkos ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})
  target_compile_features(wequation_material_split_test PRIVATE cxx_std_17)
  add_test(NAME wequation_material_split
    COMMAND wequation_material_split_test)
  set_tests_properties(wequation_material_split PROPERTIES TIMEOUT 60)
endif()

# CPU-only consumer (non-MPI, single process).
add_test(NAME consumer_builtin_cpu
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_BUILD=${CMAKE_BINARY_DIR}"
    "KOKKOS_DIR=${Kokkos_DIR}"
    "EXASIM_ROOT=${EXASIM_DIR}"
    "CC=${CMAKE_C_COMPILER}"
    "CXX=${CMAKE_CXX_COMPILER}"
    "NP=1"
    "EXASIM_MPI_VARIANT=OFF"
    "INSTALL_PREFIX=/tmp/exasim_install_cpu"
    bash "${CMAKE_CURRENT_SOURCE_DIR}/run-consumer-tests.sh")
set_tests_properties(consumer_builtin_cpu PROPERTIES TIMEOUT 1200)

# CPU+MPI consumer (2 ranks).
add_test(NAME consumer_builtin_mpi
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_BUILD=${CMAKE_BINARY_DIR}"
    "KOKKOS_DIR=${Kokkos_DIR}"
    "EXASIM_ROOT=${EXASIM_DIR}"
    "CC=${CMAKE_C_COMPILER}"
    "CXX=${CMAKE_CXX_COMPILER}"
    "NP=2"
    "EXASIM_MPI_VARIANT=ON"
    "INSTALL_PREFIX=/tmp/exasim_install_mpi"
    bash "${CMAKE_CURRENT_SOURCE_DIR}/run-consumer-tests.sh")
set_tests_properties(consumer_builtin_mpi PROPERTIES TIMEOUT 1200)

# MMS analytical-solution smoke for the header-only emit-app / solve_steady path:
# a small 2-species coupled reaction-diffusion model whose exact (manufactured)
# solution is u0=sin(pi x)sin(pi y), u1=0.5 sin(pi x)sin(pi y). run.sh generates datain,
# builds a solve_steady verify harness via find_package(Exasim), runs it, and checks the
# field against the exact solution. PETSc-gated: exits 77 (clean SKIP) when text2code /
# PETSc / a complete install is unavailable, like the other petsc consumer tests.
add_test(NAME consumer_mms_reactdiff
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "EXASIM_ROOT=${EXASIM_DIR}"
    "KOKKOS_DIR=${Kokkos_DIR}"
    "CXX=${CMAKE_CXX_COMPILER}"
    bash "${CMAKE_CURRENT_SOURCE_DIR}/mms-reactdiff/run.sh")
set_tests_properties(consumer_mms_reactdiff PROPERTIES TIMEOUT 1200 SKIP_RETURN_CODE 77)

# Language-frontend end-to-end tests (Poisson 2D via the installed packages).
# Each builds a small app against this build's install (CMAKE_INSTALL_PREFIX)
# through the external-model path and gates the QoI. The wrapper exits 77 —
# a clean ctest SKIP — when the interpreter or its symbolic stack is missing
# (e.g. julia/matlab on CI runners), so registration is unconditional.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
  add_test(NAME frontend_conformal_only_inputs
    COMMAND ${Python3_EXECUTABLE} "${EXASIM_DIR}/tests/frontends/test_conformal_only_inputs.py")
  set_tests_properties(frontend_conformal_only_inputs PROPERTIES TIMEOUT 150 SKIP_RETURN_CODE 77)
endif()
foreach(_fe python julia matlab)
  add_test(NAME frontend_${_fe}
    COMMAND ${CMAKE_COMMAND} -E env
      "EXASIM_ROOT=${EXASIM_DIR}"
      "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
      "FRONTEND=${_fe}"
      "PYTHON3=${Python3_EXECUTABLE}"
      bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
  set_tests_properties(frontend_${_fe} PROPERTIES
    TIMEOUT 2400 SKIP_RETURN_CODE 77)

  # Data-transfer app export: the run also packages a relocatable bundle, which
  # must be pristine and build+run on its own (copied elsewhere) via run.sh.
  add_test(NAME frontend_${_fe}_export
    COMMAND ${CMAKE_COMMAND} -E env
      "EXASIM_ROOT=${EXASIM_DIR}"
      "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
      "FRONTEND=${_fe}"
      "EXPORT_TEST=1"
      "PYTHON3=${Python3_EXECUTABLE}"
      bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
  set_tests_properties(frontend_${_fe}_export PROPERTIES
    TIMEOUT 2400 SKIP_RETURN_CODE 77)
endforeach()

add_test(NAME frontend_python_periodic_facenumbering
  COMMAND ${Python3_EXECUTABLE} "${EXASIM_DIR}/tests/frontends/python/test_facenumbering_periodic.py")
set_tests_properties(frontend_python_periodic_facenumbering PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77)
add_test(NAME frontend_python_solution_readback
  COMMAND ${Python3_EXECUTABLE} "${EXASIM_DIR}/tests/frontends/python/test_solution_readback.py")
set_tests_properties(frontend_python_solution_readback PROPERTIES TIMEOUT 60 SKIP_RETURN_CODE 77)
# Matching-coupling preprocessing: unique interface elements and serial filenames.
# unit test (no interface elements, ordinary interface elements, duplicate element IDs from
# two coupled faces) and an installed-text2code CLI case with an L-shaped coupled interface.
add_executable(text2code_initializedmd_test ${CMAKE_CURRENT_SOURCE_DIR}/text2code/initializedmd_test.cpp)
target_include_directories(text2code_initializedmd_test PRIVATE ${EXASIM_DIR}/text2code/text2code)
target_compile_features(text2code_initializedmd_test PRIVATE cxx_std_17) # tinyexpr needs C++17
target_link_libraries(text2code_initializedmd_test PRIVATE ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
add_test(NAME text2code_initializedmd COMMAND text2code_initializedmd_test)
set_tests_properties(text2code_initializedmd PROPERTIES TIMEOUT 120)
add_test(NAME text2code_initializedmd_cli
  COMMAND ${CMAKE_COMMAND} -E env "EXASIM_ROOT=${EXASIM_DIR}" "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
          bash "${EXASIM_DIR}/tests/text2code/initializedmd-cli-test.sh")
set_tests_properties(text2code_initializedmd_cli PROPERTIES
  TIMEOUT 600 SKIP_RETURN_CODE 77 RESOURCE_LOCK exasim_text2code_install)

# Cheap extra Poisson app-regression cases through the Python frontend -- bring app
# numerical coverage into CI beyond the default 2D HDG case. CASE=<name> selects
# pdeapp_<name>.py (+ pdemodel_<name>.py if present); each gates the analytic
# (u-uexact)^2 QoI so no golden baseline is needed. Python-only (SKIPs 77 otherwise).
#
# LDG (hybrid=0): exercises the LDG discretization end-to-end through the frontend --
# coverage nothing else in CI provides (CPU LDG app-regression + GPU LDG are
# local/remote only). Reuses pdemodel.py; same cheap 16x16 p3 mesh -> tight 1e-8 gate.
add_test(NAME frontend_python_ldg
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=python"
    "CASE=ldg"
    "PYTHON3=${Python3_EXECUTABLE}"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_python_ldg PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# 3D coverage (the other frontend cases are 2D SquareMesh). Small 6^3 hex mesh at
# porder 3; the coarser 3D discretization leaves error^2 ~ 6e-7, so gate at 1e-6 (a
# real broken 3D solve gives O(1) error and still fails loudly).
add_test(NAME frontend_python_poisson3d
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=python"
    "CASE=poisson3d"
    "QOI_TOL=1e-6"
    "PYTHON3=${Python3_EXECUTABLE}"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_python_poisson3d PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# Coexistence: build + run two independent generated models from ONE working
# directory. Asserts per-model isolation (distinct .exasim build trees, datain
# and dataout subdirs, modelid 100 vs 101) so they no longer clobber. Python
# only for now; the wrapper SKIPs (77) for other frontends.
add_test(NAME frontend_coexistence
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=python"
    "COEXIST_TEST=1"
    "PYTHON3=${Python3_EXECUTABLE}"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_coexistence PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# Combined multi-PDE: build two generated models into ONE exasimapp and run
# them together via the solver's multi-model CLI (one datain/dataout pair per
# model). Asserts the single provider dispatches both ids (100, 101) and both
# output sets are produced. Python only for now; SKIPs (77) for others.
add_test(NAME frontend_combined_multimodel
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=python"
    "COMBINED_TEST=1"
    "PYTHON3=${Python3_EXECUTABLE}"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_combined_multimodel PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# Combined multi-PDE export: the combined run also packages a relocatable
# data-transfer bundle (per-model datain<n>/kernels<n>, id list, N-pair run.sh)
# which must be pristine and build+run on its own elsewhere. Python only.
add_test(NAME frontend_combined_export
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=python"
    "COMBINED_EXPORT=1"
    "PYTHON3=${Python3_EXECUTABLE}"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_combined_export PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# Explicit standalone postprocess mode: solve a small frontend-generated
# Poisson case, rerun the generated executable in postprocess mode on a copied
# output tree, and assert the postprocessed QoI/VTK/solution files match.
add_test(NAME frontend_python_postprocess
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=python"
    "POSTPROCESS_TEST=1"
    "PYTHON3=${Python3_EXECUTABLE}"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_python_postprocess PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# NOTE: frontend_python_modelcache (CACHE_TEST=1 in run-frontend-test.sh) is
# intentionally NOT wired: the second app dir does not currently hit the model
# cache ("FAIL: second app dir did not hit the model cache"), so the cache-hit
# path needs debugging in the frontend before this can be a CI gate. The README /
# smoke-cpu.yml previously claimed it ran -- that was documentation drift.

# Frontend Text2Code-source export: Python exports pdemodel.txt, pdeapp.txt,
# grid.bin, and optional field binaries; installed text2code must parse the
# package and regenerate datain without any frontend runtime.
add_test(NAME frontend_python_exporttext2code
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=python"
    "EXPORT_TEXT2CODE_TEST=1"
    "PYTHON3=${Python3_EXECUTABLE}"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_python_exporttext2code PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77 RESOURCE_LOCK exasim_text2code_install)

# Same package contract for the MATLAB exporter (tests/frontends/matlab/pdeapp_exporttext2code.m),
# which writes pdeapp.txt through its own key whitelist (writeinputfile.m), so a key it drops
# fails here. SKIPs (77) without MATLAB + the Symbolic Math Toolbox, like frontend_matlab.
add_test(NAME frontend_matlab_exporttext2code
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "FRONTEND=matlab"
    "EXPORT_TEXT2CODE_TEST=1"
    bash "${EXASIM_DIR}/tests/frontends/run-frontend-test.sh")
set_tests_properties(frontend_matlab_exporttext2code PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77 RESOURCE_LOCK exasim_text2code_install)

# Direct Text2Code CLI regression (FRONTEND-INDEPENDENT): `text2code pdeapp.txt --out-dir <dir>`
# must emit the concrete-model header my_model.hpp + the generated symbolic sources. Run on a
# checked-in builtin fixture (Poisson / pdemodel1.txt) with no frontend, so a MATLAB/Julia or
# hand-written pdeapp cannot regress this CLI contract while frontend_python_exporttext2code (which
# only reaches --out-dir via the Python export) stays green. Shares the install-prefix write lock
# with that test (both build libt2cmodel*.{so,dylib} into the install).
add_test(NAME text2code_cli_out_dir
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_ROOT=${EXASIM_DIR}"
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "EXASIM_TEXT2CODE=${EXASIM_TEXT2CODE}"
    bash "${EXASIM_DIR}/tests/text2code/cli-out-dir-test.sh")
set_tests_properties(text2code_cli_out_dir PROPERTIES
  TIMEOUT 1200 SKIP_RETURN_CODE 77 RESOURCE_LOCK exasim_text2code_install)

add_test(NAME text2code_poisson_variants
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_INSTALL=${CMAKE_INSTALL_PREFIX}"
    "EXASIM_ROOT=${EXASIM_DIR}"
    "KOKKOS_DIR=${Kokkos_DIR}"
    "CC=${CMAKE_C_COMPILER}"
    "CXX=${CMAKE_CXX_COMPILER}"
    bash "${EXASIM_DIR}/tests/text2code/poisson-variants-test.sh")
set_tests_properties(text2code_poisson_variants PROPERTIES
  TIMEOUT 1200 SKIP_RETURN_CODE 77 RESOURCE_LOCK exasim_text2code_install
  ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")

# Builtin model 4 kernel equivalence: model 4 (CNS5air reacting NS) switched
# from MATLAB-generated kernels to a text2code source (pdemodel4.txt). This
# test compiles the legacy checked-in kernels (backend/Model/BuiltIn/model4/)
# and the kernels THIS build regenerated into libbuiltinmodel side by side and
# checks 35 outputs — every kernel family, all 9 HDG BCs, and the analytic
# jacobians — agree to machine precision at a physical reacting-flow state.
# See tests/builtin-models/compare_model4.cpp for the full story.
get_property(_bm_genroot GLOBAL PROPERTY EXASIM_BUILTIN_GENROOT)
if(_bm_genroot AND EXISTS "${EXASIM_TEXT2CODE}"
   AND EXISTS "${EXASIM_DIR}/backend/Model/BuiltIn/pdeapp4.txt")
  # Stable include roots for the harness's "ref/..." / "gen/..." includes.
  # gen/ dangles until the codegen step runs; the target dependency below
  # guarantees ordering.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/model4eq")
  file(CREATE_LINK "${EXASIM_DIR}/backend/Model/BuiltIn/model4"
       "${CMAKE_CURRENT_BINARY_DIR}/model4eq/ref" SYMBOLIC)
  file(CREATE_LINK "${_bm_genroot}/model4"
       "${CMAKE_CURRENT_BINARY_DIR}/model4eq/gen" SYMBOLIC)
  add_executable(model4_kernel_equivalence
    "${EXASIM_DIR}/tests/builtin-models/compare_model4.cpp")
  target_include_directories(model4_kernel_equivalence PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/model4eq")
  add_dependencies(model4_kernel_equivalence exasim_builtin_model_codegen)
  add_test(NAME builtin_model4_kernel_equivalence
    COMMAND model4_kernel_equivalence)
  set_tests_properties(builtin_model4_kernel_equivalence PROPERTIES TIMEOUT 60)
endif()


# Multi-domain HDG interface-coupling (Fint/Fext) kernel equivalence: prove the
# templated exasim::fint_kernel<M>/fext_kernel<M> assemble byte-identical
# residual + Jacobian buffers to the libpdemodel ABI HdgFint/HdgFext for a
# coupled model (apps/poisson/poisson2d/pdemodel2.txt + a non-trivial-Jacobian
# probe). Links real Kokkos; the ABI reference kernels are checked in under
# tests/coupling-models/reference/. See tests/coupling-models/compare_fint_fext.cpp.
if(TARGET Kokkos::kokkos)
  add_executable(fint_fext_equivalence
    "${EXASIM_DIR}/tests/coupling-models/compare_fint_fext.cpp")
  target_include_directories(fint_fext_equivalence PRIVATE
    "${EXASIM_INCLUDE_DIR}" "${EXASIM_DIR}"
    "${EXASIM_DIR}/tests/coupling-models")
  target_link_libraries(fint_fext_equivalence PRIVATE Kokkos::kokkos)
  target_compile_features(fint_fext_equivalence PRIVATE cxx_std_17)
  add_test(NAME coupling_fint_fext_equivalence
    COMMAND fint_fext_equivalence)
  set_tests_properties(coupling_fint_fext_equivalence PROPERTIES TIMEOUT 120)
endif()


# Generated-model coupling equivalence (Gap 1): prove text2code EMITS the Fint/Fext
# coupling surface into the generated `PdeModel` (has_external_coupling +
# nfint/nfext/ncuext + concrete fint/fext + Jacobians) so a text2code-GENERATED
# coupled model runs pure-template with NO loaded ABI. Drives the GENERATED PdeModel
# (checked in under tests/coupling-models/generated/, regenerated from pdemodel2.txt
# + probe_model.txt) through the templated exasim::fint_kernel<M>/fext_kernel<M> and
# asserts byte-identical residual + Jacobian buffers vs the SAME ABI HdgFint/HdgFext
# references in tests/coupling-models/reference/. The generated-model analog of
# coupling_fint_fext_equivalence (which used hand-written coupled models).
# See tests/coupling-models/compare_generated_fint_fext.cpp.
if(TARGET Kokkos::kokkos)
  add_executable(generated_fint_fext_equivalence
    "${EXASIM_DIR}/tests/coupling-models/compare_generated_fint_fext.cpp")
  target_include_directories(generated_fint_fext_equivalence PRIVATE
    "${EXASIM_INCLUDE_DIR}" "${EXASIM_DIR}"
    "${EXASIM_DIR}/tests/coupling-models")
  target_link_libraries(generated_fint_fext_equivalence PRIVATE Kokkos::kokkos)
  target_compile_features(generated_fint_fext_equivalence PRIVATE cxx_std_17)
  add_test(NAME generated_coupling_equivalence
    COMMAND generated_fint_fext_equivalence)
  set_tests_properties(generated_coupling_equivalence PROPERTIES TIMEOUT 120)
endif()


# Gap-3 dispatch regression: prove exasim::FintDriver<M>/FextDriver<M> (the OVERLOAD
# SET the concrete assembly sites call via EXASIM_DRIVER_CALL, uequation.hpp:409/1030)
# select the TYPED dstype* overload -- not the variadic precision fallback -- for the
# non-const dstype* buffers those sites pass. Without the Gap-3 SFINAE constraint the
# variadic wins overload resolution and forwards to the No-ABI multidomain stub, so the
# coupling residual is never assembled (SEGV / silent no-op). This test drives
# FintDriver<M>/FextDriver<M> for a GENERATED coupled model (has_external_coupling=true)
# and asserts the dispatched buffers equal the direct fint_kernel<M>/fext_kernel<M>
# output -- it FAILS without the fix. See tests/coupling-models/compare_dispatch_fint_fext.cpp.
if(TARGET Kokkos::kokkos)
  add_executable(dispatch_fint_fext_equivalence
    "${EXASIM_DIR}/tests/coupling-models/compare_dispatch_fint_fext.cpp")
  target_include_directories(dispatch_fint_fext_equivalence PRIVATE
    "${EXASIM_INCLUDE_DIR}" "${EXASIM_DIR}"
    "${EXASIM_DIR}/tests/coupling-models")
  target_link_libraries(dispatch_fint_fext_equivalence PRIVATE Kokkos::kokkos)
  target_compile_features(dispatch_fint_fext_equivalence PRIVATE cxx_std_17)
  add_test(NAME dispatch_coupling_equivalence
    COMMAND dispatch_fint_fext_equivalence)
  set_tests_properties(dispatch_coupling_equivalence PROPERTIES TIMEOUT 120)
endif()


# Templated interface-flux sampler equivalence (Gap 2): CInterfaceSampler's interface
# flux EXTRACTION now has a concrete-model path (getInterfaceFluxesAt*For<M>) that routes
# through exasim::FintDriver<M> / fint_only_kernel<M> with NO loaded ABI, while the
# AbiAdapter path stays byte-identical. The sampler's field-sampling half is model-free, so
# the concrete-vs-ABI flux equivalence reduces to fint_only_kernel<M> == the ABI HdgFintonly
# (the value-only kernel the ABI sampler calls) on the same interface-Gauss buffers. Drives
# the GENERATED coupled PdeModels through fint_only_kernel<M> and asserts equality to the
# checked-in ABI HdgFintonly references (tests/coupling-models/reference/*_HdgFintonly.cpp).
# The concrete-M sampler dispatch itself is compile-locked by tests/consumers/operators
# (explicit instantiation, built under consumer_builtin_cpu).
# See tests/coupling-models/compare_interface_sampler.cpp.
if(TARGET Kokkos::kokkos)
  add_executable(interface_sampler_equivalence_exe
    "${EXASIM_DIR}/tests/coupling-models/compare_interface_sampler.cpp")
  target_include_directories(interface_sampler_equivalence_exe PRIVATE
    "${EXASIM_INCLUDE_DIR}" "${EXASIM_DIR}"
    "${EXASIM_DIR}/tests/coupling-models")
  target_link_libraries(interface_sampler_equivalence_exe PRIVATE Kokkos::kokkos)
  target_compile_features(interface_sampler_equivalence_exe PRIVATE cxx_std_17)
  add_test(NAME interface_sampler_equivalence
    COMMAND interface_sampler_equivalence_exe)
  set_tests_properties(interface_sampler_equivalence PROPERTIES TIMEOUT 120)
endif()


# Implicit HDG w-equation source (Sourcew) kernel equivalence: prove the
# templated exasim::hdg_sourcew_kernel<M> / hdg_sourcewonly_kernel<M> assemble
# byte-identical value + ∂sw/∂udg + ∂sw/∂w buffers to the libpdemodel ABI
# HdgSourcew / HdgSourcewonly for an ncw>0 model (a 2-w probe that locks the
# input-index-outer Jacobian SoA layout). Links real Kokkos; the ABI reference
# kernels are checked in under tests/w-models/reference/.
# See tests/w-models/compare_hdg_sourcew.cpp.
if(TARGET Kokkos::kokkos)
  add_executable(hdg_sourcew_equivalence
    "${EXASIM_DIR}/tests/w-models/compare_hdg_sourcew.cpp")
  target_include_directories(hdg_sourcew_equivalence PRIVATE
    "${EXASIM_INCLUDE_DIR}" "${EXASIM_DIR}"
    "${EXASIM_DIR}/tests/w-models")
  target_link_libraries(hdg_sourcew_equivalence PRIVATE Kokkos::kokkos)
  target_compile_features(hdg_sourcew_equivalence PRIVATE cxx_std_17)
  add_test(NAME hdg_sourcew_equivalence
    COMMAND hdg_sourcew_equivalence)
  set_tests_properties(hdg_sourcew_equivalence PROPERTIES TIMEOUT 120)
endif()

# Templated boundary-output kernels (surface_quantities / qoi_boundary): the model gets the
# full tau (ntau != ncu), the real uinf and the real boundary id, and nsurfq beyond the
# per-point buffer is refused before launch. See tests/unit/surface_quantities_kernel.cpp.
if(TARGET Kokkos::kokkos)
  add_executable(unit_surface_quantities_kernel
    "${CMAKE_CURRENT_SOURCE_DIR}/unit/surface_quantities_kernel.cpp")
  target_include_directories(unit_surface_quantities_kernel PRIVATE
    "${EXASIM_INCLUDE_DIR}" "${EXASIM_DIR}")
  target_link_libraries(unit_surface_quantities_kernel PRIVATE Kokkos::kokkos)
  target_compile_features(unit_surface_quantities_kernel PRIVATE cxx_std_17)
  add_test(NAME unit_surface_quantities_kernel COMMAND unit_surface_quantities_kernel)
  set_tests_properties(unit_surface_quantities_kernel PROPERTIES TIMEOUT 120)
endif()


# Shared-library app test: install Exasim, build apps/sharedlibrary against the
# installed package, generate libt2cmodelserial with the installed text2code,
# and run a small Poisson text2code fixture through the shared-library ABI path.
add_test(NAME sharedlibrary_app
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_BUILD=${CMAKE_BINARY_DIR}"
    "KOKKOS_DIR=${Kokkos_DIR}"
    "EXASIM_ROOT=${EXASIM_DIR}"
    "CC=${CMAKE_C_COMPILER}"
    "CXX=${CMAKE_CXX_COMPILER}"
    "INSTALL_PREFIX=/tmp/exasim_install_sharedlibrary"
    bash "${CMAKE_CURRENT_SOURCE_DIR}/run-sharedlibrary-test.sh")
set_tests_properties(sharedlibrary_app PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# SurfaceQuantities on a moving mesh (cylinder Mach 8 mesh-adaptivity app, ibs = [3, 5, 6]):
# the per-save outbousurfgeo record must be the geometry the values were evaluated on after
# the mesh moved. Builds exasimapp like sharedlibrary_app; SKIPs (77) without text2code.
add_test(NAME surfacequantities_moving_mesh
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_BUILD=${CMAKE_BINARY_DIR}"
    "KOKKOS_DIR=${Kokkos_DIR}"
    "CC=${CMAKE_C_COMPILER}"
    "CXX=${CMAKE_CXX_COMPILER}"
    "INSTALL_PREFIX=/tmp/exasim_install_surfq_meshadapt"
    bash "${CMAKE_CURRENT_SOURCE_DIR}/run-surfacequantities-meshadapt.sh")
set_tests_properties(surfacequantities_moving_mesh PROPERTIES
  TIMEOUT 2400 SKIP_RETURN_CODE 77)

# PETSc operator export: PETSc (SNES + KSP=GMRES + MatShell + PCShell) drives the
# exported in-memory HDG operators for steady Poisson, validated against Exasim's
# own GMRES on the identical operators. Installs Exasim to a temp prefix, builds
# tests/petsc/petsc_poisson via find_package(Exasim) + PETSc (pkg-config), and runs
# the self-checking consumer. Gated on PETSc: the wrapper exits 77 (clean ctest
# SKIP) when no PETSc pkg-config module is found, so PETSc-less runners don't fail.
# (The lighter operator-export build/run is already covered by run-consumer-tests.sh
# via tests/consumers/operators, with no PETSc dependency.)
add_test(NAME petsc_operator_export
  COMMAND ${CMAKE_COMMAND} -E env
    "EXASIM_BUILD=${CMAKE_BINARY_DIR}"
    "KOKKOS_DIR=${Kokkos_DIR}"
    "EXASIM_ROOT=${EXASIM_DIR}"
    "CC=${CMAKE_C_COMPILER}"
    "CXX=${CMAKE_CXX_COMPILER}"
    "INSTALL_PREFIX=/tmp/exasim_install_petsc"
    bash "${EXASIM_DIR}/tests/petsc/run-petsc-test.sh")
set_tests_properties(petsc_operator_export PROPERTIES
  TIMEOUT 1800 SKIP_RETURN_CODE 77)

# ---------------------------------------------------------------------------------------
# Unit test: commonstruct default-initialization.
#
# In-tree and cheap (no solve, no mesh), unlike the consumer tests above. It exists because
# fields assigned only on the mpiProcs>1 path of setstructs.cpp are INDETERMINATE on the
# serial path, and one of them (couplingparams.ncie, which sizes four allocations) was
# caught in review rather than by a test. A field added without a default member
# initializer now fails here instead of surfacing later as a wrong allocation size.
add_executable(unit_struct_defaults ${CMAKE_CURRENT_SOURCE_DIR}/unit/struct_defaults.cpp)
target_link_libraries(unit_struct_defaults PRIVATE Kokkos::kokkos)
target_include_directories(unit_struct_defaults PRIVATE ${EXASIM_DIR})
if(EXASIM_MPI)
  find_package(MPI REQUIRED)
  target_link_libraries(unit_struct_defaults PRIVATE MPI::MPI_CXX)
  target_compile_definitions(unit_struct_defaults PRIVATE HAVE_MPI)
endif()
add_test(NAME unit_struct_defaults COMMAND unit_struct_defaults)
set_tests_properties(unit_struct_defaults PROPERTIES TIMEOUT 120)


# Opt-in Newton GMRES iteration schedule (header only, no Kokkos).
add_executable(unit_newton_gmres_cap ${CMAKE_CURRENT_SOURCE_DIR}/unit/newton_gmres_cap.cpp)
target_compile_features(unit_newton_gmres_cap PRIVATE cxx_std_17)
add_test(NAME unit_newton_gmres_cap COMMAND unit_newton_gmres_cap)
set_tests_properties(unit_newton_gmres_cap PROPERTIES TIMEOUT 30)


# Matching-coupling compact/per-face orientation permutations.
add_executable(unit_conformal_faceperm ${CMAKE_CURRENT_SOURCE_DIR}/unit/conformal_faceperm.cpp)
target_link_libraries(unit_conformal_faceperm PRIVATE Kokkos::kokkos)
target_include_directories(unit_conformal_faceperm PRIVATE ${EXASIM_DIR})
if(EXASIM_MPI)
  target_link_libraries(unit_conformal_faceperm PRIVATE MPI::MPI_CXX)
  target_compile_definitions(unit_conformal_faceperm PRIVATE HAVE_MPI)
endif()
add_test(NAME unit_conformal_faceperm COMMAND unit_conformal_faceperm)
set_tests_properties(unit_conformal_faceperm PROPERTIES TIMEOUT 120)


# Exact device-resident quantile selection used by mesh adaptivity. The reference
# intentionally uses std::sort in the test only; production never gathers values.
add_executable(unit_distributed_radix_quantiles
  ${CMAKE_CURRENT_SOURCE_DIR}/unit/distributed_radix_quantiles.cpp)
target_link_libraries(unit_distributed_radix_quantiles PRIVATE Kokkos::kokkos)
target_include_directories(unit_distributed_radix_quantiles PRIVATE ${EXASIM_DIR})
if(EXASIM_MPI)
  find_package(MPI REQUIRED)
  target_link_libraries(unit_distributed_radix_quantiles PRIVATE MPI::MPI_CXX)
  target_compile_definitions(unit_distributed_radix_quantiles PRIVATE HAVE_MPI)
  add_test(NAME unit_distributed_radix_quantiles
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
            ${MPIEXEC_PREFLAGS} $<TARGET_FILE:unit_distributed_radix_quantiles>
            ${MPIEXEC_POSTFLAGS})
else()
  add_test(NAME unit_distributed_radix_quantiles
    COMMAND unit_distributed_radix_quantiles)
endif()
set_tests_properties(unit_distributed_radix_quantiles PROPERTIES TIMEOUT 120)

# The LDG chemistry STG boundary must construct the same conservative Air-5
# state as the working HDG chemistry path, before HDG subtracts its trace.
add_executable(unit_stg_chem_ldg ${CMAKE_CURRENT_SOURCE_DIR}/unit/stg_chem_ldg.cpp)
target_link_libraries(unit_stg_chem_ldg PRIVATE Kokkos::kokkos)
target_include_directories(unit_stg_chem_ldg PRIVATE ${EXASIM_DIR})
add_test(NAME unit_stg_chem_ldg COMMAND unit_stg_chem_ldg)
set_tests_properties(unit_stg_chem_ldg PROPERTIES TIMEOUT 120)
