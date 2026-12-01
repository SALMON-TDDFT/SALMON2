! Adaptively compressed screened exchange for box-projected HSEX operators.
! A Hermitian box operator S=(1/hvol) B^H sigma B is replaced on the span of the
! build orbitals by sign*X X^H hvol, where sign*M=L L^H, M=P^H sigma P, X=xi L^-H.
! sign=-1 for the full -W*gamma term and +1 for the reference term.
module hsex_ace
  implicit none
  private
  public :: ace_factor,ace_factor_action,ace_apply
contains
  logical function finite_complex(a) result(ok)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    complex(8),intent(in) :: a(:,:)
    integer :: i,j
    ok=.false.
    do j=1,size(a,2)
      do i=1,size(a,1)
        if(.not.ieee_is_finite(real(a(i,j),8)))return
        if(.not.ieee_is_finite(aimag(a(i,j))))return
      enddo
    enddo
    ok=.true.
  end function finite_complex

  ! status: 0 success, 1 invalid input, 2 nonfinite, 3 not sign-definite.
  subroutine ace_factor(sigma,p,projector,box,hvol,sign,factor,status)
    implicit none
    complex(8),intent(in) :: sigma(:,:),p(:,:),projector(:)
    integer,intent(in) :: box(:)
    real(8),intent(in) :: hvol
    integer,intent(in) :: sign
    complex(8),intent(out) :: factor(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: hp(:,:)
    integer :: na,no,ng
    status=1;factor=0d0
    na=size(sigma,1);no=size(p,2);ng=size(projector)
    if(size(sigma,2)/=na.or.size(p,1)/=na.or.no<1.or.na<1)return
    if(size(box)/=ng.or.size(factor,1)/=ng.or.size(factor,2)/=no)return
    if(abs(sign)/=1.or.hvol<=0d0)return
    if(minval(box)<1.or.maxval(box)>na)return
    status=2
    if(.not.finite_complex(sigma).or..not.finite_complex(p))return
    allocate(hp(na,no))
    call zgemm('N','N',na,no,na,(1d0,0d0),sigma,na,p,na,(0d0,0d0),hp,na)
    call ace_factor_action(hp,p,projector,box,hvol,sign,factor,status)
  end subroutine ace_factor

  ! Same factor from a precomputed box action hp = sigma P (avoids passes over sigma).
  subroutine ace_factor_action(hp,p,projector,box,hvol,sign,factor,status)
    implicit none
    complex(8),intent(in) :: hp(:,:),p(:,:),projector(:)
    integer,intent(in) :: box(:)
    real(8),intent(in) :: hvol
    integer,intent(in) :: sign
    complex(8),intent(out) :: factor(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: m(:,:)
    integer :: na,no,ng,g,j,info
    status=1;factor=0d0
    na=size(hp,1);no=size(hp,2);ng=size(projector)
    if(size(p,1)/=na.or.size(p,2)/=no.or.no<1.or.na<1)return
    if(size(box)/=ng.or.size(factor,1)/=ng.or.size(factor,2)/=no)return
    if(abs(sign)/=1.or.hvol<=0d0)return
    if(minval(box)<1.or.maxval(box)>na)return
    status=2
    if(.not.finite_complex(hp).or..not.finite_complex(p))return
    allocate(m(no,no))
    ! M = P^H sigma P equals hvol <psi|S|psi> for the grid operator S.
    call zgemm('C','N',no,no,na,cmplx(dble(sign),0d0,8),p,na,hp,na,(0d0,0d0),m,no)
    m=.5d0*(m+conjg(transpose(m)))
    if(.not.finite_complex(m))return
    status=3
    call zpotrf('L',no,m,no,info)
    if(info/=0)return
    do j=1,no
      do g=1,ng
        factor(g,j)=conjg(projector(g))*hp(box(g),j)/hvol
      enddo
    enddo
    ! X L^H = xi with L lower triangular.
    call ztrsm('R','L','C','N',ng,no,(1d0,0d0),m,no,factor,ng)
    status=2
    if(.not.finite_complex(factor))return
    status=0
  end subroutine ace_factor_action

  ! y = y + sign * X (hvol X^H x)
  subroutine ace_apply(factor,x,hvol,sign,y)
    implicit none
    complex(8),intent(in) :: factor(:,:),x(:,:)
    real(8),intent(in) :: hvol
    integer,intent(in) :: sign
    complex(8),intent(inout) :: y(:,:)
    complex(8),allocatable :: c(:,:)
    integer :: ng,no,nx
    ng=size(factor,1);no=size(factor,2);nx=size(x,2)
    allocate(c(no,nx))
    call zgemm('C','N',no,nx,ng,cmplx(hvol,0d0,8),factor,ng,x,ng,(0d0,0d0),c,no)
    call zgemm('N','N',ng,nx,no,cmplx(dble(sign),0d0,8),factor,ng,c,no,(1d0,0d0),y,ng)
  end subroutine ace_apply
end module hsex_ace
