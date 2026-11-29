program test_grid_phase
  use hsex_screen_math, only: screen_plane_wave
  implicit none
  integer :: n(3),g(3),i,j,k,t,code,m
  complex(8),allocatable :: actual(:),reference(:)
  real(8) :: pos(3),error,maximum,start,old_time,new_time,checksum
  maximum=0d0;checksum=0d0
  do t=1,4
    n=[3,4,2]
    if(t==2)n=[12,12,12]
    if(t==3)n=[7,9,5]
    if(t==4)n=[1,2,3]
    m=product(n);allocate(actual(m),reference(m))
    do j=-6,6
      g=[j,2-j,j-3]
      call screen_plane_wave(n,g,actual,code)
      if(code/=0)error stop 'phase rejected'
      do i=0,m-1
        pos=dble([mod(i,n(1)),mod(i/n(1),n(2)),i/(n(1)*n(2))])/n
        reference(i+1)=exp(cmplx(0d0,2d0*acos(-1d0)*sum(pos*g),8))
      enddo
      error=maxval(abs(actual-reference));maximum=max(maximum,error)
      if(error>4d-14.or.maxval(abs(abs(actual)-1d0))>1d-14)error stop 'phase sign/fold/order oracle'
    enddo
    call screen_plane_wave(n,[0,0,0],actual,code)
    if(code/=0.or.any(actual/=(1d0,0d0)))error stop 'constant phase'
    call screen_plane_wave(n,g,actual(:m-1),code)
    if(code==0)error stop 'bad output accepted'
    deallocate(actual,reference)
  enddo
  allocate(actual(1))
  call screen_plane_wave([huge(1),2,2],g,actual,code)
  if(code==0)error stop 'overflow mesh accepted'
  call screen_plane_wave([0,2,2],g,actual,code)
  if(code==0)error stop 'zero mesh accepted'
  deallocate(actual)
  n=[32,32,32];m=product(n);allocate(actual(m),reference(m));old_time=0d0;new_time=0d0
  call cpu_time(start)
  do k=1,200
    g=[mod(k,13)-6,mod(k/3,13)-6,mod(k/7,13)-6]
    do i=0,m-1
      pos=dble([mod(i,n(1)),mod(i/n(1),n(2)),i/(n(1)*n(2))])/n
      reference(i+1)=exp(cmplx(0d0,2d0*acos(-1d0)*sum(pos*g),8))
    enddo
    checksum=checksum+abs(reference(17))
  enddo
  call cpu_time(old_time);old_time=old_time-start
  call cpu_time(start)
  do k=1,200
    g=[mod(k,13)-6,mod(k/3,13)-6,mod(k/7,13)-6]
    call screen_plane_wave(n,g,actual,code)
    if(code/=0)error stop 'benchmark phase rejected'
  enddo
  call cpu_time(new_time);new_time=new_time-start
  print *,'GRID_PHASE_ORACLE_PASS error/direct_s/separable_s ',maximum,old_time,new_time,checksum
end program
