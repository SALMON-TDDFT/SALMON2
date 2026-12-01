! sternheimer_pair against a dense Sylvester solution with H~ = PHP + QHQ.
module frozen_sternheimer_test_h
  implicit none
  complex(8),allocatable :: hs(:,:),ht(:,:)
contains
  subroutine apply_s(x,y,status)
    complex(8),intent(in) :: x(:)
    complex(8),intent(out) :: y(:)
    integer,intent(out) :: status
    y=matmul(hs,x);status=0
  end subroutine
  subroutine apply_t(x,y,status)
    complex(8),intent(in) :: x(:)
    complex(8),intent(out) :: y(:)
    integer,intent(out) :: status
    y=matmul(ht,x);status=0
  end subroutine
end module

program test_frozen_sternheimer
  use frozen_sternheimer_test_h
  use hsex_frozen_sternheimer, only: sternheimer_pair,s_sternheimer_pair_stats
  implicit none
  integer,parameter :: n=48,nv=3,mg=4,ns=3
  complex(8) :: ps(n,nv),pt(n,nv),vertices(n,mg),shifts(ns),values(ns*mg,mg),static(mg,mg)
  complex(8) :: expected(ns*mg,mg),expected_static(mg,mg)
  type(s_sternheimer_pair_stats) :: stats
  real(8) :: error,scale
  integer :: status,j,g,c,i
  call random_hermitian(hs,1)
  call random_hermitian(ht,2)
  ! Non-stationary occupied sets: low eigenvectors mixed with higher ones.
  call mixed_occupied(hs,ps)
  call mixed_occupied(ht,pt)
  do g=1,mg
    do i=1,n
      vertices(i,g)=exp(cmplx(0d0,2d0*acos(-1d0)*g*(i-1)/dble(n),8))
    enddo
  enddo
  shifts=[(cmplx(0d0,.04d0/2d0**(c-1),8),c=1,ns)]
  call sternheimer_pair(apply_s,apply_t,ps,pt,vertices,2d0,shifts,1d-12,n,values,static,stats,status)
  if(status/=0)then
    print *,'status',status
    error stop 'sternheimer_pair failed'
  endif
  if(stats%max_coupling<1d-3)error stop 'test occupied space unexpectedly stationary'
  do c=0,ns
    do j=1,mg
      call dense(j,c,g)
    enddo
  enddo
  scale=max(maxval(abs(expected)),maxval(abs(expected_static)))
  error=max(maxval(abs(values-expected)),maxval(abs(static-expected_static)))/scale
  print '(a,es12.4,a,es12.4)',' relative error ',error,'  coupling ',stats%max_coupling
  if(error>1d-9)error stop 'sternheimer_pair differs from dense H~ Sylvester'
  print *,'FROZEN_STERNHEIMER_DENSE_BLOCK_DIAGONAL_PASS'
contains
  subroutine random_hermitian(h,seed)
    complex(8),allocatable,intent(out) :: h(:,:)
    integer,intent(in) :: seed
    real(8) :: re(n,n),im(n,n)
    integer :: i,s(8)
    s=seed;call random_seed(put=s)
    call random_number(re);call random_number(im)
    allocate(h(n,n));h=cmplx(re-.5d0,im-.5d0,8)
    h=.5d0*(h+conjg(transpose(h)))
    do i=1,n
      h(i,i)=h(i,i)+.2d0*i
    enddo
  end subroutine
  subroutine mixed_occupied(h,p)
    complex(8),intent(in) :: h(:,:)
    complex(8),intent(out) :: p(:,:)
    complex(8) :: a(n,n),work(4*n),r(n,nv),tau(nv),w2(64*nv)
    real(8) :: e(n),rw(3*n)
    integer :: info,i
    a=h;call zheev('V','L',n,a,n,e,work,size(work),rw,info)
    do i=1,nv
      r(:,i)=a(:,i)+.1d0*a(:,nv+i)+.05d0*cmplx(0d0,1d0,8)*a(:,n-i)
    enddo
    call zgeqrf(n,nv,r,n,tau,w2,size(w2),info)
    p=0d0
    do i=1,nv
      p(i,i)=1d0
    enddo
    call zunmqr('L','N',n,nv,nv,r,n,tau,p,n,w2,size(w2),info)
  end subroutine
  ! Dense: z X - Ht~ X + X Hs~ = 2 (V Ps - Pt V); c=0 is z=0.
  subroutine dense(j,c,g)
    integer,intent(in) :: j,c
    integer,intent(inout) :: g
    complex(8) :: hts(n,n),hss(n,n),s(n,n),x(n,n),ut(n,n),us(n,n),work(4*n),z,v(n,n)
    real(8) :: et(n),es(n),rw(3*n)
    integer :: a,b,info
    hts=block(ht,pt);hss=block(hs,ps)
    v=0d0
    do a=1,n
      v(a,a)=vertices(a,j)
    enddo
    s=2d0*(matmul(v,matmul(ps,conjg(transpose(ps))))-matmul(matmul(pt,conjg(transpose(pt))),v))
    ut=hts;call zheev('V','L',n,ut,n,et,work,size(work),rw,info)
    us=hss;call zheev('V','L',n,us,n,es,work,size(work),rw,info)
    z=0d0
    if(c>0)z=shifts(c)
    x=matmul(conjg(transpose(ut)),matmul(s,us))
    do b=1,n
      do a=1,n
        x(a,b)=x(a,b)/(z-et(a)+es(b))
      enddo
    enddo
    x=matmul(ut,matmul(x,conjg(transpose(us))))
    do g=1,mg
      ! trace(V_g^H X)
      if(c==0)then
        expected_static(g,j)=sum(conjg(vertices(:,g))*[(x(a,a),a=1,n)])
      else
        expected(c+ns*(j-1),g)=sum(conjg(vertices(:,g))*[(x(a,a),a=1,n)])
      endif
    enddo
  end subroutine
  function block(h,p) result(b)
    complex(8),intent(in) :: h(:,:),p(:,:)
    complex(8) :: b(n,n),pp(n,n),qq(n,n)
    integer :: a
    pp=matmul(p,conjg(transpose(p)));qq=-pp
    do a=1,n
      qq(a,a)=qq(a,a)+1d0
    enddo
    b=matmul(pp,matmul(h,pp))+matmul(qq,matmul(h,qq))
  end function
end program
