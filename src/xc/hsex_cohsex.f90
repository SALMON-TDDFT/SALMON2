! Fixed-W energy primitive and point-grid Coulomb-hole diagonal.
module hsex_cohsex
  implicit none
  private
  public :: cohsex_kernel,cohsex_diagonal
contains
  subroutine cohsex_kernel(w,w0,d,p0,scale,k,energy)
    implicit none
    real(8),intent(in) :: w(:,:),w0(:,:),scale
    complex(8),intent(in) :: d(:,:),p0(:,:)
    complex(8),intent(out) :: k(:,:)
    real(8),intent(out) :: energy
    ! P is a ONE-spin projector; the factor 2 cancels exchange's 1/2.
    ! Reference energy is constant, including when W changes.
    k=-scale*(w*d+(w-w0)*p0)
    energy=-scale*sum(w*abs(d)**2+(w-w0)*(2*real(conjg(p0)*d,8)+abs(p0)**2))
  end subroutine cohsex_kernel

  subroutine cohsex_diagonal(w,w0,first,n,scale,v,status)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(8),intent(in) :: w(:),w0(:),scale
    integer,intent(in) :: first,n
    real(8),intent(out) :: v(:)
    integer,intent(out) :: status
    integer :: i,p,a,b
    status=1;v=0d0
    if(n<1.or.size(v)/=n.or.size(w)/=size(w0))return
    if(first<1)return
    if(size(w)>0)then
      if(int(first,8)+size(w,kind=8)-1>int(n,8)*n)return
    endif
    if(.not.ieee_is_finite(scale))return
    do i=1,size(w)
      if(.not.ieee_is_finite(w(i)).or..not.ieee_is_finite(w0(i)))return
      p=first+i-2;a=mod(p,n)+1;b=p/n+1
      if(a==b)v(a)=.5d0*scale*(w(i)-w0(i))
    enddo
    do i=1,n
      if(.not.ieee_is_finite(v(i)))return
    enddo
    status=0
  end subroutine cohsex_diagonal
end module hsex_cohsex
