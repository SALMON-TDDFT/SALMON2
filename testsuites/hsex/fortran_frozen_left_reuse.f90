program test_left_reuse
  use hsex_frozen_response, only: frozen_solve,s_frozen_solution,s_frozen_stats, &
    s_frozen_right_space,frozen_right_bytes
  implicit none
  integer,parameter :: n=7
  complex(8) :: u(n,n),v(n,n),c(n,n),z(1),actual(n,n),expected(n,n)
  type(s_frozen_right_space) :: left,right,partial
  type(s_frozen_solution) :: solution
  type(s_frozen_stats) :: stats
  integer :: i,j,code
  real(8) :: shift
  logical :: dense=.false.
  complex(8) :: h(n,n),vectors(n,n),weighted(n,n),spectral(n,n)
  integer :: trial
  u=0d0;v=0d0;c=0d0;z=cmplx(.07d0,.12d0,8);shift=0d0
  do i=1,n
    u(i,i)=1d0;v(i,i)=1d0;c(i,i)=.2d0*i
  enddo
  c(2,5)=cmplx(.3d0,-.2d0,8)
  call solve()
  if(code/=0.or.stats%left_reuse_stores/=1)error stop 'left cache build'
  call solve()
  if(code/=0.or.stats%h_actions/=2.or.stats%left_reuse_hits/=1)error stop 'two-sided cache miss'
  actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
  do j=1,n
    do i=1,n
      expected(i,j)=c(i,j)/(z(1)-.11d0*i+.11d0*j)
    enddo
  enddo
  if(maxval(abs(actual-expected))>2d-12)error stop 'left spectral oracle'
  shift=.1d0
  call solve()
  if(code/=3.or.frozen_right_bytes(left)/=0)error stop 'changed left H accepted'
  shift=0d0
  call frozen_solve(action_left,action_right,u(:,:1),c(:1,:1),v(:,:1),z,n,1d-9,solution,stats,code, &
    residual_bound=.true.,left_space=partial,left_key=3,left_limit=1048576_8)
  if(code/=0.or.stats%left_size/=1)error stop 'partial left build'
  call frozen_solve(action_left,action_right,u(:,2:2),c(:1,:1),v(:,3:3),z,n,1d-9,solution,stats,code, &
    residual_bound=.true.,left_space=partial,left_key=3,left_limit=1048576_8)
  if(code/=0.or.stats%left_size/=2.or.stats%left_reuse_hits/=1)error stop 'partial left extension'
  actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
  expected=0d0;expected(2,3)=c(1,1)/(z(1)-.11d0*2+.11d0*3)
  if(maxval(abs(actual-expected))>2d-12)error stop 'partial left oracle'
  call frozen_solve(action_left,action_right,u(:,2:2),c(:1,:1),v(:,3:3),z,n,1d-9,solution,stats,code, &
    residual_bound=.true.,left_space=partial,left_key=3,left_limit=0_8)
  if(code/=0.or.frozen_right_bytes(partial)/=0)error stop 'disabled left retained'
  ! Nontrivial left rotation remains fixed while only the right space grows.
  u=0d0;u(1,1)=1d0/sqrt(2d0);u(2,1)=u(1,1)
  u(1,2)=cmplx(0d0,1d0/sqrt(2d0),8);u(2,2)=-u(1,2)
  v(:,1)=1d0/sqrt(dble(n));c(1,1)=.2d0;c(2,1)=cmplx(.3d0,-.1d0,8)
  call frozen_solve(action_left,action_right,u(:,:2),c(:2,:1),v(:,:1),z,n,1d-9,solution,stats,code, &
    residual_bound=.true.,new_vectors_only=.true.)
  if(code/=0.or.stats%iterations<2.or.stats%left_size/=2)error stop 'one-sided growth failed'
  actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
  expected=matmul(u(:,:2),matmul(c(:2,:1),conjg(transpose(v(:,:1)))))
  do j=1,n
    do i=1,n
      expected(i,j)=expected(i,j)/(z(1)-.11d0*i+.11d0*j)
    enddo
  enddo
  if(maxval(abs(actual-expected))>2d-11)error stop 'fixed left rotation corrupted'
  u=0d0;v=0d0
  do i=1,n
    u(i,i)=1d0;v(i,i)=1d0
    do j=1,n
      vectors(j,i)=exp(cmplx(0d0,2d0*acos(-1d0)*(i-1)*(j-1)/n,8))/sqrt(dble(n))
    enddo
    weighted(:,i)=vectors(:,i)*(.11d0*i)
  enddo
  h=matmul(weighted,conjg(transpose(vectors)));dense=.true.
  do trial=1,2
    c(2,3)=cmplx(.2d0*trial,-.1d0,8)
    call solve()
    if(code/=0)error stop 'dense complex left cache failed'
    if(trial==2.and.stats%h_actions/=2)error stop 'dense complex two-sided hit failed'
    spectral=matmul(conjg(transpose(vectors)),c)
    do j=1,n
      do i=1,n
        spectral(i,j)=spectral(i,j)/(z(1)-.11d0*i+.11d0*j)
      enddo
    enddo
    expected=matmul(vectors,spectral)
    actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
    if(maxval(abs(actual-expected))>2d-11)error stop 'dense complex left oracle'
  enddo
  call frozen_solve(action_left,action_right,vectors(:,:1),c(:1,:1),v(:,:1),z,n,1d-9, &
    solution,stats,code,residual_bound=.true.,left_space=partial,left_key=5,left_limit=1048576_8)
  if(code/=0.or.stats%left_size/=1)error stop 'dense partial build'
  call frozen_solve(action_left,action_right,vectors(:,2:2),c(:1,:1),v(:,3:3),z,n,1d-9, &
    solution,stats,code,residual_bound=.true.,left_space=partial,left_key=5,left_limit=1048576_8)
  if(code/=0.or.stats%left_size/=2.or.stats%left_reuse_hits/=1)error stop 'dense partial extension'
  actual=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
  expected=0d0;expected(:,3)=vectors(:,2)*c(1,1)/(z(1)-.22d0+.33d0)
  if(maxval(abs(actual-expected))>2d-11)error stop 'dense partial extension oracle'
  print *,'FROZEN_LEFT_REUSE_SPECTRAL_HCHECK_PASS'
contains
  subroutine solve()
    implicit none
    call frozen_solve(action_left,action_right,u,c,v,z,n,1d-9,solution,stats,code,residual_bound=.true., &
      left_space=left,left_key=2,left_limit=1048576_8,right_space=right,right_key=1,right_limit=1048576_8)
  end subroutine
  subroutine action_left(x,y,status)
    implicit none
    complex(8),intent(in) :: x(:)
    complex(8),intent(out) :: y(:)
    integer,intent(out) :: status
    integer :: a
    if(dense)then
      y=matmul(h,x)
    else
      do a=1,size(x)
        y(a)=(.11d0*a+shift)*x(a)
      enddo
    endif
    status=0
  end subroutine
  subroutine action_right(x,y,status)
    implicit none
    complex(8),intent(in) :: x(:)
    complex(8),intent(out) :: y(:)
    integer,intent(out) :: status
    integer :: a
    do a=1,size(x)
      y(a)=.11d0*a*x(a)
    enddo
    status=0
  end subroutine
end program
