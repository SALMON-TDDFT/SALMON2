! Block-diagonal (Sternheimer) part of the frozen static response.
! The snapshot Hamiltonian is split into the propagated occupied space P (Ritz
! rotated) and its complement Q: H~ = PHP + QHQ. For H~ the frozen Sylvester
! equation  z X - H_t X + X H_s = f (V P_s - P_t V)  has the exact solution
!   X = sum_a x_a phi_sa^H + sum_b phi_tb y_b^H,
!   (Q_t H_t Q_t - (e_sa + z))    x_a = -f Q_t V phi_sa,
!   (Q_s H_s Q_s - (e_tb - z^*))  y_b = -f Q_s V^H phi_tb,
! so no unoccupied states are needed. The coherent coupling P H Q is omitted
! here; for stationary (ground-state) orbitals it vanishes and X equals the
! frozen solution. Each system is solved by multi-shift Lanczos/MINRES with
! full reorthogonalization: all shifts share one Krylov space.
module hsex_frozen_sternheimer
  implicit none
  private
  public :: sternheimer_pair,s_sternheimer_pair_stats
  type :: s_sternheimer_pair_stats
    integer(8) :: systems=0,h_actions=0
    integer :: max_iterations=0
    real(8) :: max_residual=0d0,max_coupling=0d0
  end type
  abstract interface
    subroutine h_action(x,y,status)
      implicit none
      complex(8),intent(in) :: x(:)
      complex(8),intent(out) :: y(:)
      integer,intent(out) :: status
    end subroutine
  end interface
contains
  ! values(c+ns*(j-1),g) = trace(V_g^H X_j(z_c)), the layout of frozen_traces;
  ! static(g,j) = the same at z=0. coupling = ||Q H P||_F/||H P||_F (max of both k).
  subroutine sternheimer_pair(apply_source,apply_target,ps,pt,vertices,f,shifts,tol,maxit, &
    values,static,stats,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    procedure(h_action) :: apply_source,apply_target
    complex(8),intent(in) :: ps(:,:),pt(:,:),vertices(:,:),shifts(:)
    real(8),intent(in) :: f,tol
    integer,intent(in) :: maxit
    complex(8),intent(out) :: values(:,:),static(:,:)
    type(s_sternheimer_pair_stats),intent(inout) :: stats
    integer,intent(out) :: status
    complex(8),allocatable :: phis(:,:),phit(:,:),rhs(:),sol(:,:),sigma(:),probe(:)
    real(8),allocatable :: es(:),et(:)
    real(8) :: residual,coupling
    integer :: ng,nv,mg,ns,a,j,g,c,code,iterations
    status=1;values=0d0;static=0d0
    ng=size(vertices,1);nv=size(ps,2);mg=size(vertices,2);ns=size(shifts)
    if(size(ps,1)/=ng.or.size(pt,1)/=ng.or.size(pt,2)/=nv.or.nv<1.or.mg<1.or.ns<1)return
    if(any(shape(values)/=[ns*mg,mg]).or.any(shape(static)/=[mg,mg]))return
    if(tol<=0d0.or.maxit<1.or..not.screen_finite([f,tol]))return
    if(any(abs(real(shifts,8))>0d0).or.any(aimag(shifts)<=0d0))return
    status=2
    call ritz(apply_source,ps,phis,es,coupling,code)
    if(code/=0)return
    stats%max_coupling=max(stats%max_coupling,coupling)
    call ritz(apply_target,pt,phit,et,coupling,code)
    if(code/=0)return
    stats%max_coupling=max(stats%max_coupling,coupling)
    allocate(rhs(ng),sol(ng,ns+1),sigma(ns+1),probe(ng))
    status=3
    ! Q_t X P_s block: shifts e_sa+z, and the static shift e_sa.
    do a=1,nv
      do j=1,mg
        rhs=-f*vertices(:,j)*phis(:,a)
        sigma(:ns)=es(a)+shifts;sigma(ns+1)=es(a)
        call shifted_minres(apply_target,phit,rhs,sigma,tol,maxit,sol,iterations,residual,code)
        if(code/=0)return
        call record(iterations,residual)
        do g=1,mg
          probe=vertices(:,g)*phis(:,a)
          do c=1,ns
            values(c+ns*(j-1),g)=values(c+ns*(j-1),g)+dot_product(probe,sol(:,c))
          enddo
          static(g,j)=static(g,j)+dot_product(probe,sol(:,ns+1))
        enddo
      enddo
    enddo
    ! P_t X Q_s block: shifts e_tb-conjg(z) = e_tb+z for imaginary z.
    do a=1,nv
      do j=1,mg
        rhs=-f*conjg(vertices(:,j))*phit(:,a)
        sigma(:ns)=et(a)-conjg(shifts);sigma(ns+1)=et(a)
        call shifted_minres(apply_source,phis,rhs,sigma,tol,maxit,sol,iterations,residual,code)
        if(code/=0)return
        call record(iterations,residual)
        do g=1,mg
          probe=conjg(vertices(:,g))*phit(:,a)
          do c=1,ns
            values(c+ns*(j-1),g)=values(c+ns*(j-1),g)+dot_product(sol(:,c),probe)
          enddo
          static(g,j)=static(g,j)+dot_product(sol(:,ns+1),probe)
        enddo
      enddo
    enddo
    status=4
    if(.not.screen_finite(values).or..not.screen_finite(static))return
    status=0
  contains
    subroutine record(iterations,residual)
      implicit none
      integer,intent(in) :: iterations
      real(8),intent(in) :: residual
      stats%systems=stats%systems+1;stats%h_actions=stats%h_actions+iterations
      stats%max_iterations=max(stats%max_iterations,iterations)
      stats%max_residual=max(stats%max_residual,residual)
    end subroutine
    ! Ritz rotation of the occupied space; coupling = ||(1-P) H P||_F / ||H P||_F.
    subroutine ritz(apply,psi,phi,levels,coupling,code)
      implicit none
      procedure(h_action) :: apply
      complex(8),intent(in) :: psi(:,:)
      complex(8),allocatable,intent(out) :: phi(:,:)
      real(8),allocatable,intent(out) :: levels(:)
      real(8),intent(out) :: coupling
      integer,intent(out) :: code
      complex(8),allocatable :: hpsi(:,:),a(:,:),work(:),gram(:,:),outside(:,:)
      real(8),allocatable :: rwork(:)
      integer :: i,n
      n=size(psi,2);code=1
      allocate(hpsi(size(psi,1),n),a(n,n),levels(n),work(max(1,4*n)),rwork(max(1,3*n-2)),gram(n,n))
      gram=matmul(conjg(transpose(psi)),psi)
      do i=1,n
        gram(i,i)=gram(i,i)-1d0
      enddo
      if(maxval(abs(gram))>1d-8)return
      do i=1,n
        call apply(psi(:,i),hpsi(:,i),code)
        stats%h_actions=stats%h_actions+1
        if(code/=0)return
      enddo
      code=1
      a=matmul(conjg(transpose(psi)),hpsi);a=.5d0*(a+conjg(transpose(a)))
      outside=hpsi-matmul(psi,a)
      coupling=sqrt(sum(abs(outside)**2))/max(tiny(1d0),sqrt(sum(abs(hpsi)**2)))
      call zheev('V','L',n,a,n,levels,work,size(work),rwork,i)
      if(i/=0)return
      phi=matmul(psi,a)
      if(.not.screen_finite(phi).or..not.screen_finite(levels))return
      code=0
    end subroutine
  end subroutine sternheimer_pair

  ! Solve (Q H Q - sigma_c) x_c = Q b for all shifts sigma_c with one Lanczos basis of
  ! Q H Q started from Q b. Each shift is a MINRES least-squares problem on the
  ! (k+1) x k tridiagonal, QR-updated by complex Givens rotations; its residual
  ! estimate |g_{k+1}| is exact up to the (full) reorthogonalization error.
  subroutine shifted_minres(apply,occupied,b,sigma,tol,maxit,x,iterations,residual,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    procedure(h_action) :: apply
    complex(8),intent(in) :: occupied(:,:),b(:),sigma(:)
    real(8),intent(in) :: tol
    integer,intent(in) :: maxit
    complex(8),intent(out) :: x(:,:)
    integer,intent(out) :: iterations,status
    real(8),intent(out) :: residual
    complex(8),allocatable :: basis(:,:),w(:),r(:,:,:),g(:,:),cs(:,:),sn(:,:),y(:)
    real(8),allocatable :: alpha(:),beta(:)
    real(8) :: bnorm,target
    complex(8) :: col(3),t,rr
    integer :: ng,ns,k,kmax,s,i,code
    status=1;x=0d0;iterations=0;residual=0d0
    ng=size(b);ns=size(sigma)
    if(size(x,1)/=ng.or.size(x,2)/=ns.or.size(occupied,1)/=ng)return
    kmax=min(maxit,ng-size(occupied,2))
    if(kmax<1)return
    allocate(basis(ng,kmax+1),w(ng),alpha(kmax),beta(kmax+1),r(3,kmax,ns),g(kmax+1,ns), &
      cs(kmax,ns),sn(kmax,ns),y(kmax))
    w=b;call project(w)
    bnorm=sqrt(sum(abs(w)**2))
    status=0
    if(bnorm==0d0)return
    target=tol*bnorm
    basis(:,1)=w/bnorm;g=0d0;g(1,:)=bnorm;beta=0d0
    do k=1,kmax
      call apply(basis(:,k),w,code)
      status=2
      if(code/=0.or..not.screen_finite(w))return
      call project(w)
      alpha(k)=real(dot_product(basis(:,k),w),8)
      w=w-alpha(k)*basis(:,k)
      if(k>1)w=w-beta(k)*basis(:,k-1)
      ! Full reorthogonalization, twice (Kahan-Parlett).
      do i=1,2
        w=w-matmul(basis(:,:k),matmul(conjg(transpose(basis(:,:k))),w))
      enddo
      call project(w)
      beta(k+1)=sqrt(sum(abs(w)**2))
      iterations=k
      residual=0d0
      do s=1,ns
        ! Column k of T - sigma: rows k-1, k, k+1.
        col=[cmplx(beta(k),0d0,8),alpha(k)-sigma(s),cmplx(beta(k+1),0d0,8)]
        r(:,k,s)=0d0
        if(k>2)then
          ! Rotation k-2 acts on rows k-2,k-1: only row k-1 entry (col(1)) is nonzero there.
          r(1,k,s)=conjg(sn(k-2,s))*col(1);col(1)=cs(k-2,s)*col(1)
        endif
        if(k>1)then
          t=conjg(cs(k-1,s))*col(1)+conjg(sn(k-1,s))*col(2)
          col(2)=-sn(k-1,s)*col(1)+cs(k-1,s)*col(2);col(1)=t
        endif
        r(2,k,s)=col(1)
        rr=sqrt(abs(col(2))**2+abs(col(3))**2)
        if(rr==0d0)then
          status=3;return
        endif
        cs(k,s)=col(2)/rr;sn(k,s)=col(3)/rr
        r(3,k,s)=rr
        g(k+1,s)=-sn(k,s)*g(k,s);g(k,s)=conjg(cs(k,s))*g(k,s)
        residual=max(residual,abs(g(k+1,s)))
      enddo
      if(residual<=target.or.beta(k+1)<=1d-14*bnorm.or.k==kmax)exit
      basis(:,k+1)=w/beta(k+1)
    enddo
    status=4
    if(residual>target.and.beta(k+1)>1d-14*bnorm)return
    k=iterations
    do s=1,ns
      ! Back substitution with R stored as (r(1)=row k-2, r(2)=row k-1, r(3)=diag).
      do i=k,1,-1
        t=g(i,s)
        if(i+1<=k)t=t-r(2,i+1,s)*y(i+1)
        if(i+2<=k)t=t-r(1,i+2,s)*y(i+2)
        y(i)=t/r(3,i,s)
      enddo
      x(:,s)=matmul(basis(:,:k),y(:k))
    enddo
    residual=residual/bnorm
    status=5
    if(.not.screen_finite(x))return
    status=0
  contains
    subroutine project(v)
      implicit none
      complex(8),intent(inout) :: v(:)
      v=v-matmul(occupied,matmul(conjg(transpose(occupied)),v))
    end subroutine
  end subroutine shifted_minres
end module
