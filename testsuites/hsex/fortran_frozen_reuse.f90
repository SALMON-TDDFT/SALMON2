program test_frozen_reuse
  use hsex_frozen_response, only: frozen_solve,s_frozen_solution,s_frozen_stats, &
    s_frozen_right_space,frozen_right_reset,frozen_right_bytes
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
  implicit none
  integer,parameter :: n=7
  complex(8) :: u(n,n),v(n,n),c(n,n),z(1),expected(n,n),actual(n,n)
  type(s_frozen_solution) :: solution
  type(s_frozen_stats) :: stats
  type(s_frozen_right_space) :: space
  integer :: i,j,code,actions
  complex(8) :: hamiltonian(n,n)
  logical :: dense=.false.
  real(8) :: shift
  shift=0d0;u=0d0;v=0d0;c=0d0;z=cmplx(.07d0,.12d0,8)
  do i=1,n
    u(i,i)=1d0;v(i,i)=1d0;c(i,i)=.2d0*i
  enddo
  c(2,5)=cmplx(.3d0,-.2d0,8);actions=0
  call solve(1,1_8*1024*1024)
  if(code/=0.or.stats%right_reuse_hits/=0.or.stats%right_reuse_stores/=1)error stop 'initial cache build'
  if(frozen_right_bytes(space)/=int(2*n*n*16+n*8,8))error stop 'cache byte accounting'
  if(stats%h_actions/=2*n)error stop 'unexpected initial H actions'
  c(3,1)=cmplx(.1d0,.2d0,8)
  call solve(1,1_8*1024*1024)
  if(code/=0.or.stats%right_reuse_hits/=1)error stop 'cache miss at same key'
  if(stats%h_actions/=n+1)error stop 'cached right H was rebuilt'
  call check()
  call solve(2,1_8*1024*1024)
  if(code/=0.or.stats%right_reuse_hits/=0.or.stats%h_actions/=2*n)error stop 'key change not invalidated'
  call solve(2,1_8)
  if(code/=0.or.stats%right_reuse_hits/=0.or.frozen_right_bytes(space)/=0)error stop 'budget fallback'
  call check()
  call solve(2,1_8*1024*1024)
  shift=.1d0
  call solve(2,1_8*1024*1024)
  if(code/=3.or.frozen_right_bytes(space)/=0)error stop 'changed H not rejected'
  shift=0d0
  call solve(2,1048576_8)
  shift=1d200
  call solve(2,1048576_8)
  if(code/=3.or.frozen_right_bytes(space)/=0)error stop 'nonfinite probe norm accepted'
  shift=0d0
  call frozen_right_reset(space)
  ! Partial space from a single eigenvector, followed by a different source.
  call frozen_solve(action,action,u(:,:1),c(:1,:1),v(:,:1),z,n,1d-9,solution,stats,code, &
    residual_bound=.true.,right_space=space,right_key=3,right_limit=1048576_8)
  if(code/=0.or.stats%right_size/=1)error stop 'partial cache build'
  call frozen_solve(action,action,u(:,2:2),c(:1,:1),v(:,3:3),z,n,1d-9,solution,stats,code, &
    residual_bound=.true.,right_space=space,right_key=3,right_limit=1048576_8)
  if(code/=0.or.stats%right_reuse_hits/=1.or.stats%right_size/=2)error stop 'partial source expansion'
  actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
  expected=0d0;expected(2,3)=c(1,1)/(z(1)-.11d0*2+.11d0*3)
  if(maxval(abs(actual-expected))>2d-12)error stop 'partial expansion spectral oracle'
  call frozen_right_reset(space)
  call solve(4,1048576_8)
  call solve(4,0_8)
  if(code/=0.or.stats%right_reuse_hits/=0.or.frozen_right_bytes(space)/=0)error stop 'disabled cache retained'
  actions=0
  call solve(4,-1_8)
  if(code/=1.or.actions/=0)error stop 'negative budget accepted or performed H'
  actions=0
  call frozen_solve(action,action,u,c,v,z,n,1d-9,solution,stats,code, &
    residual_bound=.true.,right_space=space,right_limit=1048576_8)
  if(code/=1.or.actions/=0)error stop 'unpaired cache arguments accepted'
  c(1,1)=cmplx(ieee_value(0d0,ieee_quiet_nan),0d0,8)
  actions=0
  call solve(4,1048576_8)
  if(code/=1.or.actions/=0)error stop 'NaN source reached cached solve'
  call dense_test()
  print *,'FROZEN_RIGHT_REUSE_KEYS_BUDGET_PARTIAL_HCHECK_IEEE_PASS'
contains
  subroutine dense_test()
    implicit none
    complex(8) :: vectors(n,n),weighted(n,n),spectral(n,n)
    integer :: a,b,trial
    call frozen_right_reset(space)
    dense=.true.;shift=0d0;c(1,1)=.2d0
    do b=1,n
      do a=1,n
        vectors(a,b)=exp(cmplx(0d0,2d0*acos(-1d0)*(a-1)*(b-1)/n,8))/sqrt(dble(n))
      enddo
      weighted(:,b)=vectors(:,b)*(.11d0*b)
    enddo
    hamiltonian=matmul(weighted,conjg(transpose(vectors)))
    do trial=1,2
      c(3,2)=cmplx(.03d0*trial,-.07d0,8)
      call frozen_solve(action,action,u,c,v,z,n,1d-9,solution,stats,code,residual_bound=.true., &
        right_space=space,right_key=9,right_limit=1048576_8)
      if(code/=0)error stop 'dense complex cached response rejected'
      if(trial==2.and.stats%h_actions/=n+1)error stop 'dense complex cache missed'
      spectral=matmul(conjg(transpose(vectors)),matmul(c,vectors))
      do b=1,n
        do a=1,n
          spectral(a,b)=spectral(a,b)/(z(1)-.11d0*a+.11d0*b)
        enddo
      enddo
      expected=matmul(vectors,matmul(spectral,conjg(transpose(vectors))))
      actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
      if(maxval(abs(actual-expected))>2d-11)error stop 'dense complex cache spectral oracle'
    enddo
    dense=.false.
  end subroutine
  subroutine solve(key,limit)
    implicit none
    integer,intent(in) :: key
    integer(8),intent(in) :: limit
    call frozen_solve(action,action,u,c,v,z,n,1d-9,solution,stats,code,residual_bound=.true., &
      right_space=space,right_key=key,right_limit=limit)
    if(code==0)call check()
  end subroutine
  subroutine check()
    implicit none
    do j=1,n
      do i=1,n
        expected(i,j)=c(i,j)/(z(1)-.11d0*i+.11d0*j)
      enddo
    enddo
    actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
    if(maxval(abs(actual-expected))>2d-12)error stop 'cached response spectral oracle'
  end subroutine
  subroutine action(x,y,status)
    implicit none
    complex(8),intent(in) :: x(:)
    complex(8),intent(out) :: y(:)
    integer,intent(out) :: status
    integer :: j
    actions=actions+1
    if(dense)then
      y=matmul(hamiltonian,x)+shift*x
      status=0;return
    endif
    do j=1,n
      y(j)=(.11d0*j+shift)*x(j)
    enddo
    status=0
  end subroutine
end program
