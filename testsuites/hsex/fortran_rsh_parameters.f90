program test_rsh_parameters
  use rsh_parameters, only: s_rsh_parameters,rsh_fit,rsh_model,rsh_kernel,rsh_write,rsh_read
  use ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  type(s_rsh_parameters) :: fitted,saved
  real(8) :: q2(7),heads(7),eps(3,3),pi,base,expected
  character(1024) :: lines(8)
  integer :: i,status
  pi=acos(-1d0)
  q2=[0d0,.01d0,.01d0,.02d0,.03d0,.09d0,.25d0]
  eps=0d0
  do i=1,3
    eps(i,i)=12d0
  enddo
  do i=1,7
    heads(i)=rsh_model(q2(i),1d0/12d0,.64d0)
  enddo
  call rsh_fit(q2,heads,eps,fitted,status)
  if(status/=0.or.abs(fitted%alpha-1d0/12d0)>1d-14.or.abs(fitted%mu-.64d0)>1d-7)stop 1
  if(fitted%rms>1d-12.or.fitted%samples/=4)stop 2
  call rsh_write('parameters.dat',fitted,'pz',reshape([1d0,0d0,0d0,0d0,1d0,0d0,0d0,0d0,1d0],[3,3]), &
    [2,2,2],[2,2,2],1d0,status)
  if(status/=0)stop 3
  call rsh_read('parameters.dat',saved,status)
  if(status/=0.or.saved%alpha/=fitted%alpha.or.saved%mu/=fitted%mu)stop 4
  open(unit=33,file='parameters.dat',status='old')
  do i=1,8
    read(33,'(a)',iostat=status)lines(i)
    if(status/=0)stop 15
  enddo
  close(33)
  do i=1,2
    expected=ieee_value(1d0,ieee_quiet_nan)
    if(i==2)expected=ieee_value(1d0,ieee_positive_inf)
    write(lines(3),'(5es26.17,i10,es26.17)') &
      saved%alpha,expected,saved%rms,saved%qmin,saved%qmax,saved%samples,saved%epsilon
    open(unit=33,file='nonfinite.dat',status='new')
    write(33,'(a)')lines
    close(33)
    call rsh_read('nonfinite.dat',fitted,status)
    if(status==0)stop 16
    open(unit=33,file='nonfinite.dat',status='old')
    close(33,status='delete')
  enddo
  fitted=saved
  call rsh_write('parameters.dat',fitted,'pz',eps,[2,2,2],[2,2,2],1d0,status)
  if(status==0)stop 5 ! Never overwrite an existing record.
  base=8*pi*sin(.5d0*sqrt(.3d0)*4d0)**2/.3d0
  if(rsh_kernel(.3d0,4d0,.25d0,.64d0)/=base)stop 6
  expected=pi/.64d0**2
  if(abs(rsh_kernel(0d0,4d0,0d0,.64d0)-expected)>1d-13)stop 7
  expected=(.1d0*2*pi*4d0**2+.15d0*pi/.64d0**2)/.25d0
  if(abs(rsh_kernel(0d0,4d0,.1d0,.64d0)-expected)>1d-13)stop 8
  heads(2)=ieee_value(1d0,ieee_quiet_nan)
  call rsh_fit(q2,heads,eps,fitted,status)
  if(status==0)stop 9
  heads(2)=ieee_value(1d0,ieee_positive_inf)
  call rsh_fit(q2,heads,eps,fitted,status)
  if(status==0)stop 10
  heads=.5d0;q2=.01d0
  call rsh_fit(q2,heads,eps,fitted,status)
  if(status==0)stop 11 ! One q shell cannot establish shape.
  q2=[0d0,.01d0,.01d0,.02d0,.03d0,.09d0,.25d0]
  eps(1,1)=14d0
  call rsh_fit(q2,heads,eps,fitted,status)
  if(status==0)stop 12 ! No implicit scalarization of an anisotropic tensor.
  call rsh_fit(q2,heads,eps,fitted,status,trace=.true.)
  if(status/=0.or.abs(fitted%alpha-3d0/38d0)>1d-14.or..not.fitted%trace)stop 14
  open(unit=33,file='truncated.dat',status='new')
  write(33,'(a)')'SALMON_RSH_PARAMETERS_V1','pz'
  write(33,*) .1d0,.6d0,0d0,.1d0,.2d0,4,10d0
  close(33)
  call rsh_read('truncated.dat',saved,status)
  if(status==0)stop 13
  open(unit=33,file='parameters.dat',status='old')
  close(33,status='delete')
  open(unit=33,file='truncated.dat',status='old')
  close(33,status='delete')
  write(*,'(a)')'RSH_PARAMETER_TEST_PASS'
end program
