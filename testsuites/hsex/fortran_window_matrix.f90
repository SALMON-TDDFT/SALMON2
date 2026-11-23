program test_window_matrix
  use hsex_frozen_window, only: window_filter,window_filter_matrix
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  integer,parameter :: n=17
  real(8),parameter :: areas(5)=[.05d0,1d0,1.1d0,20d0,sqrt(acos(-1d0))]
  real(8) :: left(n),right(n),area,edge,delta
  complex(8) :: values(n,n),scalar
  integer :: kind,i,j,k,status,code
  left=[(dble(i-9)*1.03d0,i=1,n)];right=[(dble(i-8)*.91d0,i=1,n)]
  do kind=1,2
    do j=1,size(areas)
      area=areas(j)
      call window_filter_matrix(kind,area,left,right,values,status)
      if(status/=0)error stop 'valid filter matrix rejected'
      do k=1,n
        do i=1,n
          call window_filter(kind,area,left(i)-right(k),scalar,code)
          if(code/=0.or.abs(values(i,k)-scalar)>2d-14*max(1d0,abs(scalar)))error stop 'matrix scalar mismatch'
        enddo
      enddo
    enddo
  enddo
  left=0d0;right=0d0;left(n)=huge(1d0);right(n)=-huge(1d0)
  call window_filter_matrix(1,.5d0,left,right,values,status)
  if(status==0)error stop 'overflowed energy difference accepted'
  if(any(values/=cmplx(0d0,0d0,8)))error stop 'invalid difference not rejected before batch'
  left=0d0;right=0d0;left(n)=huge(1d0)
  call window_filter_matrix(2,2d0,left,right,values,status)
  if(status==0.or.any(values/=cmplx(0d0,0d0,8)))error stop 'overflowed area product not preflighted'
  do i=1,n
    left=0d0;right=0d0
    left(i)=ieee_value(0d0,ieee_quiet_nan)
    call window_filter_matrix(1,1d0,left,right,values,status)
    if(status==0)error stop 'NaN left element accepted'
    left(i)=0d0;right(i)=ieee_value(0d0,ieee_positive_inf)
    call window_filter_matrix(2,1d0,left,right,values,status)
    if(status==0)error stop 'Infinity right element accepted'
    right=0d0;left(i)=ieee_value(0d0,ieee_positive_inf)
    call window_filter_matrix(2,1d0,left,right,values,status)
    if(status==0)error stop 'Infinity left element accepted'
    left=0d0;right(i)=ieee_value(0d0,ieee_quiet_nan)
    call window_filter_matrix(1,1d0,left,right,values,status)
    if(status==0)error stop 'NaN right element accepted'

  enddo
  left=huge(1d0);right=0d0
  call window_filter_matrix(1,.5d0,left,right,values,status)
  if(status/=0)error stop 'finite extreme tail rejected'
  call window_filter(1,.5d0,huge(1d0),scalar,code)
  if(code/=0.or.any(values/=scalar))error stop 'extreme scalar parity'
  call window_filter_matrix(1,1d0,left(:0),right,values(:0,:),status)
  if(status/=0)error stop 'empty spectrum rejected'
  call window_filter_matrix(1,1d0,left,right,values(:n-1,:),status)
  if(status==0)error stop 'malformed output accepted'
  do kind=1,2
    do j=1,3
      area=2d0;edge=huge(1d0)/area
      delta=edge
      if(j==1)delta=nearest(edge,-1d0)
      if(j==3)delta=nearest(edge,1d0)
      do k=1,2
        if(k==2)delta=-delta
        left(1)=delta;right(1)=0d0
        call window_filter(kind,area,delta,scalar,code)
        call window_filter_matrix(kind,area,left(:1),right(:1),values(:1,:1),status)
        if((status==0).neqv.(code==0))error stop 'range threshold differs from scalar'
        if(status==0.and.values(1,1)/=scalar)error stop 'boundary scalar parity'
      enddo
    enddo
  enddo
  print *,'FROZEN_WINDOW_MATRIX_PREFLIGHT_SCALAR_IEEE_PASS'
end program
