! State for the fused Taylor step: taylor asks the CUDA kernels to write tpsi + al*H*tpsi
! in place of H*tpsi, so the polynomial needs no separate vector update pass.
module taylor_fuse
  use iso_c_binding, only: c_double
  implicit none
  private
  public :: taylor_fuse_request, taylor_fuse_ar, taylor_fuse_ai, taylor_fuse_root
  public :: taylor_fuse_stencil_ran, taylor_fuse_projection_ran
  public :: taylor_fuse_possible, taylor_fuse_set

  logical :: taylor_fuse_request = .false.
  real(c_double) :: taylor_fuse_ar = 0d0, taylor_fuse_ai = 0d0
  ! Set by the kernels' first successful call; a solver path without them never fuses.
  logical :: taylor_fuse_stencil_ran = .false., taylor_fuse_projection_ran = .false.

  ! exp(x) to degree 4 is prod_k (1 + root(k)*x).
  complex(8), parameter :: taylor_fuse_root(4) = [ &
    (0.45737334349729752_8, -0.23510048799854266_8), (0.45737334349729752_8, 0.23510048799854266_8), &
    (0.042626656502702434_8, -0.39463295317211339_8), (0.042626656502702434_8, 0.39463295317211339_8)]

contains

  ! True if both kernels are in use and zc(1:4) are the exponential series coefficients.
  logical function taylor_fuse_possible(zc)
    complex(8), intent(in) :: zc(:)
    complex(8) :: term
    integer :: k
    taylor_fuse_possible = taylor_fuse_stencil_ran .and. taylor_fuse_projection_ran .and. size(zc) == 4
    if (.not. taylor_fuse_possible) return
    term = zc(1)
    do k = 2, 4
      term = term * zc(1) / k
      taylor_fuse_possible = taylor_fuse_possible .and. abs(zc(k) - term) <= 1d-12 * abs(term)
    end do
  end function taylor_fuse_possible

  subroutine taylor_fuse_set(al)
    complex(8), intent(in) :: al
    taylor_fuse_request = .true.
    taylor_fuse_ar = dble(al)
    taylor_fuse_ai = dimag(al)
  end subroutine taylor_fuse_set

end module taylor_fuse
