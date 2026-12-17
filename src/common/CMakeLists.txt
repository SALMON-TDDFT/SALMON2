set(SOURCES
   atomic_orbital.f90
   broyden.f90
   const.f90
   hamiltonian.f90
   initialization.f90
   stencil.f90
   nonlocal_potential.f90
   structures.f90
   density_matrix.f90
   pack_unpack.f90
   sendrecv_grid.f90
   total_energy.f90
   ion_core_sum.f90
   lattice.f90
   force.f90
   ieee_finite_check.f90
   )

if (IS_FUJITSU_COMPILER)
  set(SOURCES ${SOURCES}
      zstencil_core/typical/seq_frt.f90
      zstencil_core/typical/omp_frt.f90
      zstencil_microac_core/typical/seq_frt.f90
      zstencil_microac_core/typical/omp_frt.f90
      )
else ()
  set(SOURCES ${SOURCES}
      zstencil_core/typical/seq.f90
      zstencil_core/typical/omp.f90
      zstencil_microac_core/typical/seq.f90
      zstencil_microac_core/typical/omp.f90
      )
  if(USE_OPENACC)
      set(SOURCES ${SOURCES}
          zstencil_core/gpu/seq.f90
          cublas_wrapper.f90
          cusolver_wrapper.f90
          )
      if(USE_CUDA)
          set(SOURCES ${SOURCES} hpsi_stencil.cu current_stencil.cu taylor_fuse.f90 stencil_cuda.f90 back_projection.cu back_projection_atom.cu forward_projection.cu nonlocal_cuda.f90 eigen_sums.cu eigen_cuda.f90 density_sum.cu density_cuda.f90)
      endif()
  endif()
endif ()

if (USE_OPT_EXPLICIT_VECTORIZATION)
  set(SOURCES
      ${SOURCES}
      zstencil_core/${SIMD_SET}/omp.c
      zstencil_core/${SIMD_SET}/seq.c
      )
endif ()

list_prepend(SOURCES ${CMAKE_CURRENT_SOURCE_DIR})
list(APPEND SALMON_SOURCES ${SOURCES})
set(SALMON_SOURCES ${SALMON_SOURCES} PARENT_SCOPE)
