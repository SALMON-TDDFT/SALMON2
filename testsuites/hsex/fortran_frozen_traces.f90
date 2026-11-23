program test_frozen_traces
  use hsex_frozen_response, only: frozen_traces,frozen_trace,frozen_solve,s_frozen_solution,s_frozen_stats
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  integer,parameter :: n=7,nl=3,nr=2,ns=4,ng=5
  type(s_frozen_solution) :: solution
  type(s_frozen_stats) :: stats
  complex(8) :: vertices(n,ng),expected(ns,ng),actual(ns,ng),single(ns),storage(2*ns,ng)
  complex(8) :: density(n,n),padded_left(n,13),padded_right(n,12),source(13,12),z(1),answer(n,n)
  integer :: i,j,s,g,status,tcase
  allocate(solution%left(n,nl),solution%right(n,nr),solution%coefficient(nl,nr,ns))
  do j=1,nl
    do i=1,n
      solution%left(i,j)=cmplx(sin(.13d0*i*j),cos(.29d0*i+.17d0*j),8)
    enddo
  enddo
  do j=1,nr
    do i=1,n
      solution%right(i,j)=cmplx(cos(.31d0*i*j),sin(.23d0*i-.11d0*j),8)
    enddo
  enddo
  do s=1,ns
    do j=1,nr
      do i=1,nl
        solution%coefficient(i,j,s)=cmplx(.07d0*i*j*s,-.09d0*(i+j+s),8)
      enddo
    enddo
  enddo
  do g=1,ng
    do i=1,n
      vertices(i,g)=cmplx(cos(.21d0*i*g),sin(.18d0*i+.14d0*g),8)
    enddo
  enddo
  do s=1,ns
    density=matmul(solution%left,matmul(solution%coefficient(:,:,s),conjg(transpose(solution%right))))
    do g=1,ng
      expected(s,g)=sum([(conjg(vertices(i,g))*density(i,i),i=1,n)])
    enddo
  enddo
  storage=cmplx(19d0,-3d0,8)
  call frozen_traces(solution,vertices,storage(1::2,:),status)
  if(status/=0.or.maxval(abs(storage(1::2,:)-expected))>2d-12)error stop 'rectangular complex trace oracle'
  if(any(storage(2::2,:)/=cmplx(19d0,-3d0,8)))error stop 'strided output overwrite'
  do g=1,ng
    call frozen_trace(solution,vertices(:,g),single,status)
    if(status/=0.or.maxval(abs(single-expected(:,g)))>2d-12)error stop 'single probe compatibility'
  enddo
  vertices(2,3)=cmplx(ieee_value(0d0,ieee_quiet_nan),0d0,8)
  call frozen_traces(solution,vertices,actual,status)
  if(status==0)error stop 'NaN probe accepted'
  vertices(2,3)=cmplx(ieee_value(0d0,ieee_positive_inf),0d0,8)
  call frozen_traces(solution,vertices,actual,status)
  if(status==0)error stop 'infinite probe accepted'
  solution%coefficient(2,1,3)=cmplx(ieee_value(0d0,ieee_quiet_nan),0d0,8)
  vertices=1d0
  call frozen_traces(solution,vertices,actual,status)
  if(status==0)error stop 'NaN response coefficient accepted'
  solution%coefficient(2,1,3)=cmplx(.42d0,-.54d0,8)
  solution%left(1,1)=cmplx(ieee_value(0d0,ieee_positive_inf),0d0,8)
  call frozen_traces(solution,vertices,actual,status)
  if(status==0)error stop 'infinite response basis accepted'
  solution%left(1,1)=cmplx(sin(.13d0),cos(.46d0),8)
  call frozen_traces(solution,vertices(:n-1,:),actual,status)
  if(status==0)error stop 'bad grid dimension accepted'
  call frozen_traces(solution,vertices,actual(:ns-1,:),status)
  if(status==0)error stop 'bad output dimension accepted'
  call frozen_traces(solution,vertices(:,:0),actual(:,:0),status)
  if(status/=0)error stop 'empty probe batch'
  deallocate(solution%coefficient)
  allocate(solution%coefficient(nl+1,nr,ns));solution%coefficient=0d0
  call frozen_traces(solution,vertices,actual,status)
  if(status==0)error stop 'inconsistent response shape accepted'
  deallocate(solution%coefficient)
  allocate(solution%coefficient(nl,nr,0))
  call frozen_traces(solution,vertices,actual(:0,:),status)
  if(status/=0)error stop 'empty response channel batch'
  deallocate(solution%left,solution%right,solution%coefficient)
  allocate(solution%left(n,0),solution%right(n,0),solution%coefficient(0,0,ns))
  call frozen_traces(solution,vertices,actual,status)
  if(status/=0.or.any(actual/=cmplx(0d0,0d0,8)))error stop 'empty response trace'
  ! Full solver: padded zero source rows/columns and one isolated tiny entry.
  padded_left=0d0;padded_right=0d0;source=0d0;z=cmplx(.07d0,.12d0,8)
  do i=1,n
    padded_left(i,i)=1d0;padded_right(i,i)=1d0
  enddo
  do tcase=1,2
  source=0d0
  source(1,1)=1d0;source(2,3)=cmplx(1d-25,-2d-25,8);source(6,5)=cmplx(.3d0,.2d0,8)
  if(tcase==1)source(1,7)=cmplx(.12d0,.14d0,8)
  if(tcase==2)source(4,1)=cmplx(.12d0,.14d0,8)
  call frozen_solve(action,action,padded_left,source,padded_right,z,n,1d-9,solution,stats,status,residual_bound=.true.)
  if(status/=0)error stop 'sparse source response rejected'
  answer=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
  density=source(:n,:n)
  do j=1,n
    do i=1,n
      density(i,j)=density(i,j)/(z(1)-.11d0*i+.11d0*j)
    enddo
  enddo
  if(maxval(abs(answer-density))>2d-12)error stop 'source contraction spectral oracle'
  if(abs(answer(2,3)/density(2,3)-1d0)>2d-12)error stop 'tiny source was thresholded'
  enddo
  print *,'FROZEN_TRACES_RECTANGULAR_STRIDED_SOURCE_TINY_IEEE_PASS'
contains
  subroutine action(x,y,code)
    implicit none
    complex(8),intent(in) :: x(:)
    complex(8),intent(out) :: y(:)
    integer,intent(out) :: code
    integer :: j
    do j=1,n
      y(j)=.11d0*j*x(j)
    enddo
    code=0
  end subroutine
end program
