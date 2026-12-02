include(${CMAKE_SOURCE_DIR}/cmakefiles/create_test.cmake)

if (USE_MPI)
  find_package(MPI REQUIRED)
  set(TEST_MPI_NPROC 4)
  set(TEST_COMMAND "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${TEST_MPI_NPROC} ${CMAKE_BINARY_DIR}/${TARGET_NAME}")
else ()
  set(TEST_COMMAND "${CMAKE_BINARY_DIR}/${TARGET_NAME}")
endif ()
message(STATUS "testing command: ${TEST_COMMAND}")

add_custom_target("check_test_requirements" COMMAND ${CMAKE_CTEST_COMMAND} DEPENDS ${TARGET_NAME})
add_custom_target("test_preparations" ALL
                  COMMAND ${CMAKE_COMMAND} -E cmake_echo_color --cyan "generate ctest scripts"
                  COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_SOURCE_DIR}/pseudo"  "${CMAKE_CURRENT_BINARY_DIR}/pseudo"
                  COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_SOURCE_DIR}/samples"         "${CMAKE_BINARY_DIR}/samples"
                  COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_SOURCE_DIR}/src/ttm/example" "${CMAKE_BINARY_DIR}/example")

# test directories
if (USE_OPENACC)
### Testsuites for GPU ###
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/101_C2H2_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/102_C2H2_rt_response")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/105_C2H2_rt_response_rp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/111_bulk_Si_gs_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/112_bulk_Si_rt_response_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/116_bulk_Si_rt_response_dp_kp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/117_bulk_Si_rt_response_dp_op")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/118_bulk_Si_gs_dp_ffte")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/119_bulk_Si_rt_response_dp_ffte")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/123_periodic_H2O_gs_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/131_bulk_Si_nonorthogonal_lattice")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/132_bulk_Si_nonorthogonal_lattice_rt")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/133_bulk_Si_TBmBJ_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/134_bulk_Si_TBmBJ_rt")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/151_bulk_Si_multiscale")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/152_bulk_Si_multiscale_restart")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/171_2Dapproximation")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/172_2Dapproximation_restart")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/191_bulk_Si_pseudo_fhi")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/192_bulk_Si_pseudo_pspnc")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/201_gs_restart")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/202_rt_checkpoint_single")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/203_rt_restart_single")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/204_rt_checkpoint_self")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/205_rt_restart_self")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/206_gs_wf_slice")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/207_rt_wf_slice")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/301_classicEM_isolated_lr")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/302_classicEM_periodic_lr")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/303_classicEM_isolated_pulse_ttm")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/401_bulk_Si_gs_dp_libxc_pz")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/410_bulk_Si_gs_initial_density")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/411_bulk_Si_gs_symmetry")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/412_bulk_Si_gs_symmetry_yyn")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/413_bulk_Si_rt_response_symmetry_yyn")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/601_C2H2_gs_gramschmidt_blas_n")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/602_bulk_Si_gs_gramschmidt_blas_n")
else () 
### Testsuites for CPU ###
  if(USE_HSE)
    add_subdirectory(463_kli_input_units)
  endif()
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/101_C2H2_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/102_C2H2_rt_response")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/103_C2H2_rt_pulse")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/104_C2H2_gs_op")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/105_C2H2_rt_response_rp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/111_bulk_Si_gs_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/112_bulk_Si_rt_response_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/113_bulk_Si_rt_pulse_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/116_bulk_Si_rt_response_dp_kp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/117_bulk_Si_rt_response_dp_op")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/118_bulk_Si_gs_dp_ffte")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/119_bulk_Si_rt_response_dp_ffte")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/121_bulk_Si_gs_temperature_dp_op")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/122_bulk_Si_rt_response_temperature_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/123_periodic_H2O_gs_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/124_periodic_H2O_md_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/125_periodic_H2O_opt_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/126_periodic_H2O_dft_md_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/127_periodic_H2O_gs_dp_scalapack")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/128_periodic_H2O_gs_dp_eigenexa")
  if (USE_SCALAPACK)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/129_Si_dcdft_lcfo_chefsi")
  endif ()
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/130_Si_dcdft_lcfo_complex")
  if(USE_HSE)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/442_spinor_pair")
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/445_exx_k_selection")
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/446_checkpoint_elapsed")
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/422_H_dcdft_hse")
    if(USE_MPI)
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/455_soc_exchange_workers")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/462_collinear_workers")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/423_H_pbe0_dc_gs")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/424_H_pbe0_mesh_rt")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/425_H_pbeh40_dc_gs")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/426_H_pbeh40_mesh_rt")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/427_H_pbeh40_rvv10_dc_gs")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/428_H_pbeh40_rvv10_mesh_rt")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/430_H_pbeh40_rvv10_mesh_ehrenfest")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/431_H_pbe0_conventional_gs")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/432_H_pbe0_conventional_rt")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/435_H_pbeh40_rvv10_conventional_gs")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/436_H_pbeh40_rvv10_conventional_rt")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/437_H_pbe0_conventional_pulse")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/438_H_pbe0_mesh_rt_x")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/439_H_pbe0_mesh_rt_radius")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/440_H_pbeh40_symmetry_gs")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/441_H_hse_k_pair_symmetry")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/443_spinor_pair_mpi")
      add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/444_spinor_pair_input")
    endif()
  endif()
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/131_bulk_Si_nonorthogonal_lattice")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/132_bulk_Si_nonorthogonal_lattice_rt")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/133_bulk_Si_TBmBJ_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/134_bulk_Si_TBmBJ_rt")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/135_bulk_Si_gs_dp_gamma_centered")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/136_bulk_Si_gs_dp_unfold_primitive")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/137_bulk_Si_gs_dp_unfold_super")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/138_bulk_Si_rt_response_dp_unfold")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/141_bulk_Si_singlescale")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/151_bulk_Si_multiscale")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/152_bulk_Si_multiscale_restart")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/161_Jellium_isolated_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/162_Jellium_isolated_rt_response")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/163_Jellium_periodic_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/164_Jellium_periodic_rt_response")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/171_2Dapproximation")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/172_2Dapproximation_restart")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/181_C2H2_gs_ft")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/182_C2H2_rt_response_ft")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/183_C2H2_gs_ffte_o4")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/184_C2H2_gs_ffte_o1")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/191_bulk_Si_pseudo_fhi")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/192_bulk_Si_pseudo_pspnc")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/193_bulk_Si_pseudo_vps")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/194_bulk_Si_pseudo_psp8")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/195_bulk_Si_pseudo_upf")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/201_gs_restart")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/202_rt_checkpoint_single")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/203_rt_restart_single")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/204_rt_checkpoint_self")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/205_rt_restart_self")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/206_gs_wf_slice")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/207_rt_wf_slice")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/301_classicEM_isolated_lr")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/302_classicEM_periodic_lr")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/303_classicEM_isolated_pulse_ttm")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/401_bulk_Si_gs_dp_libxc_pz")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/410_bulk_Si_gs_initial_density")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/411_bulk_Si_gs_symmetry")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/412_bulk_Si_gs_symmetry_yyn")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/413_bulk_Si_rt_response_symmetry_yyn")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/501_bulk_Au_spin-orbit_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/502_bulk_Au_spin-orbit_rt")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/511_isolated_Au_spin-orbit_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/601_C2H2_gs_gramschmidt_blas_n")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/602_bulk_Si_gs_gramschmidt_blas_n")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/603_bulk_Au_spin-orbit_gs_gramschmidt_blas_n")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/604_isolated_Au_spin-orbit_gs_gramschmidt_blas_n")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/701_C2H2_gs_dirichlet")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/702_C2H2_rt_response_dirichlet")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/711_bulk_gs_pre_dp")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/712_bulk_Si_nonorthogonal_lattice_pre")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/721_Si_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/722_diamond_gs")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/723_Si_bloch_ms")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/724_Si_diamond_bloch_ms")
  add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/725_Si_bloch_3rd_order")
endif ()

# Native CPU HSE integration: bounded GS producer and Taylor+ACE RT consumer.
if(USE_HSE AND USE_MPI AND NOT USE_OPENACC)
  add_subdirectory(420_bulk_Si_hse_gs)
  add_subdirectory(421_bulk_Si_hse_rt)
endif()

# Focused CPU regression: Cartesian vectors and axial SOC spin densities in
# skew primitive cells. NumPy is a test-only dependency of the reference code.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND NOT USE_OPENACC)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME symmetry_covariance
    COMMAND ${CMAKE_COMMAND} -E env "FC=${CMAKE_Fortran_COMPILER}"
      ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/449_symmetry_covariance/test_covariance.py)
  set_tests_properties(symmetry_covariance PROPERTIES LABELS "symmetry;soc;unit" TIMEOUT 60)
endif()

# Focused CPU regressions for extended KY data and periodic density grids.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND NOT USE_OPENACC)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_subdirectory(450_ky_soc_nlcc)
  add_subdirectory(451_ky_reader_smoke)
  add_subdirectory(452_symmetry_periodic_grid)
  add_subdirectory(453_ky_projector_consistency)
  add_subdirectory(454_ky_input_auto)
endif()

if(USE_HSE AND USE_MPI AND NOT USE_OPENACC)
  add_subdirectory(456_gamma_hermitian_pairs)
endif()

if(USE_HSE AND USE_MPI AND NOT USE_OPENACC)
  add_subdirectory(457_soc_wave_fft_omp)
endif()
if(USE_HSE AND USE_MPI AND NOT USE_OPENACC)
  add_subdirectory(458_collinear_fft_omp)
endif()

# Corrected noncollinear MGGA: local functional, discrete orbital derivative,
# Hamiltonian/Taylor integration and magnetization comparison (no GS producer).
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND NOT USE_OPENACC)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME nc_mgga23_kernel
    COMMAND ${CMAKE_COMMAND} -E env "FC=${CMAKE_Fortran_COMPILER}"
      ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_nc_mgga23/run.py)
  add_test(NAME compare_spin
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/tests/test_compare_spin.py)
  if(NOT USE_HSE AND NOT USE_MPI)
    string(REPLACE ";" " " NC_MGGA23_TEST_LIBS "${LAPACK_LIBRARIES}")
    add_test(NAME nc_mgga23_bridge
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_nc_mgga23_bridge/run.py
        --build-dir ${CMAKE_BINARY_DIR}
        --checker ${CMAKE_SOURCE_DIR}/tools/check_forbidden_eigensolvers.py
        --fc ${CMAKE_Fortran_COMPILER} "--libs=${NC_MGGA23_TEST_LIBS}")
    set_tests_properties(nc_mgga23_bridge PROPERTIES TIMEOUT 120 LABELS "xc;soc;unit")
  endif()
  if(NOT USE_HSE AND USE_MPI)
    string(REPLACE ";" " " NC_MGGA23_TEST_LIBS "${LAPACK_LIBRARIES}")
    foreach(NC_MGGA23_LAYOUT IN ITEMS orbital rspace)
      set(NC_MGGA23_LAYOUT_FLAG --mpi)
      if(NC_MGGA23_LAYOUT STREQUAL "rspace")
        set(NC_MGGA23_LAYOUT_FLAG --rspace)
      endif()
      add_test(NAME nc_mgga23_mpi_${NC_MGGA23_LAYOUT}
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_nc_mgga23_bridge/run.py
          --build-dir ${CMAKE_BINARY_DIR} --checker ${CMAKE_SOURCE_DIR}/tools/check_forbidden_eigensolvers.py
          --fc ${CMAKE_Fortran_COMPILER} "--libs=${NC_MGGA23_TEST_LIBS}"
          ${NC_MGGA23_LAYOUT_FLAG} --launcher ${MPIEXEC_EXECUTABLE})
      set_tests_properties(nc_mgga23_mpi_${NC_MGGA23_LAYOUT}
        PROPERTIES TIMEOUT 120 LABELS "xc;soc;mpi;unit" PROCESSORS 2)
    endforeach()
  endif()
  set_tests_properties(nc_mgga23_kernel compare_spin PROPERTIES TIMEOUT 60 LABELS "xc;soc;unit")
endif()

# Joint frozen-core Pauli NLCC: no physical GS producer.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND NOT USE_OPENACC)
  add_test(NAME nc_mgga23_core_helpers
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_nc_mgga23_core/run.py
      --checker ${CMAKE_SOURCE_DIR}/tools/check_forbidden_eigensolvers.py --fc ${CMAKE_Fortran_COMPILER})
  add_test(NAME ky_core23_invalid_inputs
    COMMAND ${CMAKE_COMMAND} -E env "FC=${CMAKE_Fortran_COMPILER}"
      ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_ky_core23/test_reader.py)
  if(NOT USE_HSE)
    string(REPLACE ";" " " CORE23_TEST_LIBS "${LAPACK_LIBRARIES}")
    set(CORE23_MPI_ARGS)
    if(USE_MPI)
      set(CORE23_MPI_ARGS --mpi --launcher ${MPIEXEC_EXECUTABLE})
    endif()
    add_test(NAME nc_mgga23_core_bridge
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_nc_mgga23_core/run.py
        --checker ${CMAKE_SOURCE_DIR}/tools/check_forbidden_eigensolvers.py --build-dir ${CMAKE_BINARY_DIR}
        --fc ${CMAKE_Fortran_COMPILER} "--libs=${CORE23_TEST_LIBS}" ${CORE23_MPI_ARGS})
    add_test(NAME ky_core23_reader_grid
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_ky_core23/run.py
        --checker ${CMAKE_SOURCE_DIR}/tools/check_forbidden_eigensolvers.py --build-dir ${CMAKE_BINARY_DIR}
        --fc ${CMAKE_Fortran_COMPILER} "--libs=${CORE23_TEST_LIBS}" ${CORE23_MPI_ARGS})
    set_tests_properties(nc_mgga23_core_bridge ky_core23_reader_grid PROPERTIES TIMEOUT 180 LABELS "xc;soc;nlcc;unit")
    if(NOT USE_MPI)
      add_test(NAME nc_mgga23_scf_damping
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_nc_mgga23_scf/run.py
          --build-dir ${CMAKE_BINARY_DIR} --fc ${CMAKE_Fortran_COMPILER} "--libs=${CORE23_TEST_LIBS}")
      set_tests_properties(nc_mgga23_scf_damping PROPERTIES TIMEOUT 90 LABELS "xc;soc;scf;unit")
      add_test(NAME nc_mgga23_core_current
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_nc_mgga23_current/run.py
          --build-dir ${CMAKE_BINARY_DIR} --fc ${CMAKE_Fortran_COMPILER} "--libs=${CORE23_TEST_LIBS}")
      set_tests_properties(nc_mgga23_core_current PROPERTIES TIMEOUT 90 LABELS "xc;soc;nlcc;unit")
    endif()
  endif()
  set_tests_properties(nc_mgga23_core_helpers ky_core23_invalid_inputs PROPERTIES TIMEOUT 90 LABELS "xc;soc;nlcc;unit")
endif()

# Deterministic rank timing fixtures exercise the production performance logger.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND USE_MPI AND NOT USE_OPENACC)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME perflog_zero_timer
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/unit_perflog/run.py
      --compiler ${MPI_Fortran_COMPILER} --mpiexec ${MPIEXEC_EXECUTABLE})
  set_tests_properties(perflog_zero_timer PROPERTIES LABELS "timer;mpi;unit" TIMEOUT 120)
endif()

# Standalone KLI algebra and isolated-density probes; no GS restart is needed.
if(USE_HSE AND HSE_FFTW_INCLUDE AND HSE_FFTW_LIBRARY AND LAPACK_LIBRARIES AND NOT CMAKE_CROSSCOMPILING)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  string(REPLACE ";" " " KLI_TEST_LAPACK "${LAPACK_LIBRARIES}")
  add_test(NAME kli_static_formulas
    COMMAND ${CMAKE_COMMAND} -E env "FC=${CMAKE_Fortran_COMPILER}"
      ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/kli_static/formulas.py
      --checker ${CMAKE_SOURCE_DIR}/tools/check_forbidden_eigensolvers.py
      "--fftw-includes=-I${HSE_FFTW_INCLUDE}" "--fftw-libs=${HSE_FFTW_LIBRARY}"
      "--lapack-flags=${KLI_TEST_LAPACK}")
  set_tests_properties(kli_static_formulas PROPERTIES LABELS "xc;kli;unit" TIMEOUT 180)
endif()

if(USE_HSE AND NOT CMAKE_CROSSCOMPILING)
  if(USE_MPI)
    set(_rsh_orbit_modules "${CMAKE_BINARY_DIR}/testsuite-probes/rsh-orbits")
    file(MAKE_DIRECTORY "${_rsh_orbit_modules}")
    add_executable(rsh_orbits_probe
      ${CMAKE_SOURCE_DIR}/src/misc/nvtx_wrapper.f90
      ${CMAKE_SOURCE_DIR}/src/parallel/communication.f90
      ${CMAKE_SOURCE_DIR}/src/xc/rsh_parameters.f90
      ${CMAKE_SOURCE_DIR}/src/xc/exx_k_backend.f90
      ${CMAKE_SOURCE_DIR}/src/xc/exx_collinear_fft.f90
      ${CMAKE_SOURCE_DIR}/src/xc/exx_k_exchange.f90
      ${CMAKE_SOURCE_DIR}/src/xc/exx_symmetry.f90
      ${CMAKE_SOURCE_DIR}/src/xc/exx_k_orbits.f90
      ${CMAKE_CURRENT_SOURCE_DIR}/hsex/fortran_rsh_orbits.f90)
    set_target_properties(rsh_orbits_probe PROPERTIES Fortran_MODULE_DIRECTORY "${_rsh_orbit_modules}"
      RUNTIME_OUTPUT_DIRECTORY "${_rsh_orbit_modules}")
    target_include_directories(rsh_orbits_probe BEFORE PRIVATE "${_rsh_orbit_modules}" "${HSE_FFTW_INCLUDE}")
    target_link_libraries(rsh_orbits_probe PRIVATE ${EXTERNAL_LIBS})
    if(EXTERNAL_PROJECT_TARGETS)
      add_dependencies(rsh_orbits_probe ${EXTERNAL_PROJECT_TARGETS})
    endif()
    salmon_guard_eigensolver_target(rsh_orbits_probe)
    add_test(NAME rsh_orbits COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:rsh_orbits_probe>)
    set_tests_properties(rsh_orbits PROPERTIES LABELS "xc;hybrid;symmetry;mpi" TIMEOUT 90 PROCESSORS 2
      ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endif()
  foreach(_rsh_case parameters literature semilocal)
    set(_rsh_dir "${CMAKE_BINARY_DIR}/testsuite-probes/rsh-${_rsh_case}")
    file(MAKE_DIRECTORY "${_rsh_dir}")
    if(NOT _rsh_case STREQUAL "semilocal")
      set(_rsh_source "${CMAKE_SOURCE_DIR}/src/xc/rsh_parameters.f90")
    else()
      set(_rsh_source "${CMAKE_SOURCE_DIR}/src/xc/hybrid_semilocal.f90")
    endif()
    add_executable(rsh_${_rsh_case}_probe ${_rsh_source}
      "${CMAKE_CURRENT_SOURCE_DIR}/hsex/fortran_rsh_${_rsh_case}.f90")
    set_target_properties(rsh_${_rsh_case}_probe PROPERTIES Fortran_MODULE_DIRECTORY "${_rsh_dir}"
      RUNTIME_OUTPUT_DIRECTORY "${_rsh_dir}")
    target_include_directories(rsh_${_rsh_case}_probe BEFORE PRIVATE "${_rsh_dir}")
    if(_rsh_case STREQUAL "semilocal")
      target_link_libraries(rsh_${_rsh_case}_probe PRIVATE ${EXTERNAL_LIBS})
      if(EXTERNAL_PROJECT_TARGETS)
        add_dependencies(rsh_${_rsh_case}_probe ${EXTERNAL_PROJECT_TARGETS})
      endif()
    endif()
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
      target_compile_options(rsh_${_rsh_case}_probe PRIVATE -fcheck=all)
    endif()
    salmon_guard_eigensolver_target(rsh_${_rsh_case}_probe)
    add_test(NAME rsh_${_rsh_case} COMMAND $<TARGET_FILE:rsh_${_rsh_case}_probe>
      "${CMAKE_SOURCE_DIR}/docs/plans/2026-12-02-skone-table-i.csv"
      "${CMAKE_SOURCE_DIR}/samples/rsh_parameters/skone2016")
    set_tests_properties(rsh_${_rsh_case} PROPERTIES LABELS "xc;hybrid;unit" TIMEOUT 30
      WORKING_DIRECTORY "${_rsh_dir}" ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1")
  endforeach()
  find_package(Python3 COMPONENTS Interpreter NumPy QUIET)
  if(Python3_NumPy_FOUND)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
      add_test(NAME hsex_projected_velocity
        COMMAND ${CMAKE_COMMAND} -E env "FC=${CMAKE_Fortran_COMPILER}" "HSEX_BLAS_FLAGS=${KLI_TEST_LAPACK}"
          ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_velocity.py)
      if(USE_MPI AND CMAKE_GENERATOR STREQUAL "Unix Makefiles")
        add_test(NAME hsex_lattice_velocity
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_lattice_velocity.py
            --build ${CMAKE_BINARY_DIR} --ranks 1)
        set_tests_properties(hsex_lattice_velocity PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120)
        add_test(NAME hsex_periodic_peierls
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_reference_inversion.py
            --build ${CMAKE_BINARY_DIR} --geometry --ranks 1)
        set_tests_properties(hsex_periodic_peierls PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 120)
        add_test(NAME hsex_reference_inversion
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_reference_inversion.py
            --build ${CMAKE_BINARY_DIR})
        set_tests_properties(hsex_reference_inversion PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120 PROCESSORS 4)
        add_test(NAME hsex_reference_inversion_coarse
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_reference_inversion.py
            --build ${CMAKE_BINARY_DIR} --boxes 2)
        set_tests_properties(hsex_reference_inversion_coarse PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120 PROCESSORS 4)
        add_test(NAME hsex_update_schedule
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_update_schedule.py
            --fc ${CMAKE_Fortran_COMPILER})
        set_tests_properties(hsex_update_schedule PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 60)
        add_test(NAME hsex_ace_action
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_ace_action.py
            --build ${CMAKE_BINARY_DIR})
        set_tests_properties(hsex_ace_action PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120 PROCESSORS 2)
        add_test(NAME hsex_ace_action_coarse
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_ace_action.py
            --build ${CMAKE_BINARY_DIR} --boxes 2)
        set_tests_properties(hsex_ace_action_coarse PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120 PROCESSORS 2)
        add_test(NAME hsex_ace_action_cohsex
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_ace_action.py
            --build ${CMAKE_BINARY_DIR} --cohsex)
        set_tests_properties(hsex_ace_action_cohsex PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120 PROCESSORS 2)
        add_test(NAME hsex_exchange_energy_current
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_exchange_energy_current.py
            --build ${CMAKE_BINARY_DIR})
        set_tests_properties(hsex_exchange_energy_current PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120 PROCESSORS 4)
        add_test(NAME hsex_pair_workspaces
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_pair_workspaces.py
            --build ${CMAKE_BINARY_DIR})
        set_tests_properties(hsex_pair_workspaces PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 180 PROCESSORS 8)
        add_test(NAME hsex_streamed_energy_current
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_exchange_energy_current.py
            --build ${CMAKE_BINARY_DIR} --streamed-columns 3 --compare-legacy)
        set_tests_properties(hsex_streamed_energy_current PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 240 PROCESSORS 4)
        add_test(NAME hsex_streamed_energy_current_fulltile
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_exchange_energy_current.py
            --build ${CMAKE_BINARY_DIR} --streamed-columns 8 --compare-legacy)
        set_tests_properties(hsex_streamed_energy_current_fulltile PROPERTIES
          LABELS "xc;hsex;integration" TIMEOUT 240 PROCESSORS 4)
        add_test(NAME hsex_cohsex_energy_current
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_exchange_energy_current.py
            --build ${CMAKE_BINARY_DIR} --cohsex)
        set_tests_properties(hsex_cohsex_energy_current PROPERTIES LABELS "xc;hsex;integration" TIMEOUT 120 PROCESSORS 4)
        add_test(NAME hsex_grid_velocity
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_grid_velocity.py
            --build ${CMAKE_BINARY_DIR})
        set_tests_properties(hsex_grid_velocity PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 120)
      endif()
      set_tests_properties(hsex_projected_velocity PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 90)
    endif()
    add_test(NAME hsex_static_screening
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_screen.py)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import scipy.linalg"
      RESULT_VARIABLE HSEX_SCIPY_STATUS OUTPUT_QUIET ERROR_QUIET)
    if(HSEX_SCIPY_STATUS EQUAL 0)
      if(USE_MPI AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        set(HSEX_SCREEN_TEST_BLAS "${KLI_TEST_LAPACK}")
        if(APPLE)
          set(HSEX_SCREEN_TEST_BLAS "-framework Accelerate")
        endif()
        add_test(NAME hsex_fortran_screening
          COMMAND ${CMAKE_COMMAND} -E env "FC=${CMAKE_Fortran_COMPILER}" "SCREEN_BLAS=${HSEX_SCREEN_TEST_BLAS}"
            ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/run_fortran_screen_tests.py)
        set_tests_properties(hsex_fortran_screening PROPERTIES LABELS "xc;hsex;mpi" TIMEOUT 300 PROCESSORS 5)
        add_test(NAME hsex_eigensolver_guard_scope
          COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_eigensolver_guard_scope.py
            --build ${CMAKE_BINARY_DIR})
        set_tests_properties(hsex_eigensolver_guard_scope PROPERTIES LABELS "hsex;build" TIMEOUT 20)
      endif()
      execute_process(COMMAND ${Python3_EXECUTABLE} -c "import mpmath"
        RESULT_VARIABLE HSEX_MPMATH_STATUS OUTPUT_QUIET ERROR_QUIET)
      if(HSEX_MPMATH_STATUS EQUAL 0 AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        set(HSEX_ORIGINAL_H_BLAS "${KLI_TEST_LAPACK}")
        if(APPLE)
          set(HSEX_ORIGINAL_H_BLAS "-framework Accelerate")
        endif()
        add_test(NAME hsex_original_h_refinement
          COMMAND ${CMAKE_COMMAND} -E env "FC=${CMAKE_Fortran_COMPILER}" "Q_BLAS_FLAGS=${HSEX_ORIGINAL_H_BLAS}"
            ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/run_original_h_tests.py)
        set_tests_properties(hsex_original_h_refinement PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 300)
      endif()
      foreach(case box_factors distributed_boxes prepare_distributed q_openmp)
        add_test(NAME hsex_${case} COMMAND ${Python3_EXECUTABLE}
          ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_${case}.py)
        set_tests_properties(hsex_${case} PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 120)
      endforeach()
      # Compensated original-H pump references exceed the shorter unit-test limit.
      set_tests_properties(hsex_prepare_distributed PROPERTIES TIMEOUT 600)
      add_test(NAME hsex_population_head COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_population_head.py)
      add_test(NAME hsex_metal_head COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_metal_head.py)
      add_test(NAME hsex_pump_screen COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_pump_screen.py)
      add_test(NAME hsex_sternheimer COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_sternheimer.py)
      set_tests_properties(hsex_sternheimer hsex_pump_screen hsex_metal_head hsex_population_head PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 90)
    endif()
    set_tests_properties(hsex_static_screening PROPERTIES LABELS "xc;hsex;unit" TIMEOUT 60)
  endif()
endif()

# Exercise the generic nonorthogonal CPU operator independently of HSEX.
if(NOT CMAKE_CROSSCOMPILING AND NOT USE_OPENACC AND
   CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND CMAKE_GENERATOR STREQUAL "Unix Makefiles")
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME nonorthogonal_stencil
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_nonorthogonal_stencil.py
        --build ${CMAKE_BINARY_DIR})
    set_tests_properties(nonorthogonal_stencil PROPERTIES LABELS "stencil;unit" TIMEOUT 180)
    add_test(NAME nonorthogonal_stencil_omp
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hsex/test_nonorthogonal_stencil.py
        --build ${CMAKE_BINARY_DIR} --threads 4)
    set_tests_properties(nonorthogonal_stencil_omp PROPERTIES LABELS "stencil;unit;openmp" TIMEOUT 180 PROCESSORS 4)
  endif()
endif()
