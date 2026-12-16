! S(G) = sum over this rank's atoms of zVG_ion(G) exp(-iG.R), the ion factor of the electron-ion
! core energy. It only changes when ions or the cell move, so it is kept between calls.
module ion_core_sum
  implicit none
  private
  public :: ion_core_sum_update, zion_core

  complex(8),allocatable :: zion_core(:,:,:)
  real(8),allocatable :: rion_prev(:,:)
  real(8) :: a_prev(3,3)

contains

  subroutine ion_core_sum_update(mg,info,system,ppg,fg)
    use structures
    use math_constants,only : zi
    use salmon_global, only: kion
    implicit none
    type(s_rgrid)          ,intent(in) :: mg
    type(s_parallel_info)  ,intent(in) :: info
    type(s_dft_system)     ,intent(in) :: system
    type(s_pp_grid)        ,intent(in) :: ppg
    type(s_reciprocal_grid),intent(in) :: fg
    integer :: ix,iy,iz,ia,ia_s,ia_e
    real(8) :: Gd
    complex(8) :: z

    if (allocated(zion_core)) then
      if (all(lbound(zion_core) == mg%is) .and. all(ubound(zion_core) == mg%ie) &
          .and. size(rion_prev,2) == info%ia_e-info%ia_s+1) then
        if (all(rion_prev == system%Rion(1:3,info%ia_s:info%ia_e)) .and. all(a_prev == system%primitive_a)) return
      end if
      deallocate(zion_core,rion_prev)
    end if
    allocate(zion_core(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3)))
    allocate(rion_prev(3,info%ia_s:info%ia_e))
    rion_prev = system%Rion(1:3,info%ia_s:info%ia_e)
    a_prev = system%primitive_a

    ! Loop bounds from a dummy derived type are not reliably device-resident.
    ia_s = info%ia_s
    ia_e = info%ia_e
#ifdef USE_OPENACC
!$acc parallel loop collapse(3) private(ix,iy,iz,ia,Gd,z)
#else
!$omp parallel do collapse(3) private(ix,iy,iz,ia,Gd,z)
#endif
    do iz=mg%is(3),mg%ie(3)
    do iy=mg%is(2),mg%ie(2)
    do ix=mg%is(1),mg%ie(1)
      z = 0d0
      do ia=ia_s,ia_e
        Gd = fg%vec_G(1,ix,iy,iz)*system%Rion(1,ia) + fg%vec_G(2,ix,iy,iz)*system%Rion(2,ia) &
           + fg%vec_G(3,ix,iy,iz)*system%Rion(3,ia)
        z = z + ppg%zVG_ion(ix,iy,iz,Kion(ia))*exp(-zI*Gd)
      end do
      zion_core(ix,iy,iz) = z
    end do
    end do
    end do
  end subroutine ion_core_sum_update

end module ion_core_sum
