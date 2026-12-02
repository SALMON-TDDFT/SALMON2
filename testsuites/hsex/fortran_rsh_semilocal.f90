program test_rsh_semilocal
  use hybrid_semilocal, only: hybrid_density_evaluate,rsh_density_evaluate
  implicit none
  real(8) :: rho(2,1),gradient(2,3,1),core(1),cg(3,1),en(1),v(2,1),dg(2,3,1)
  real(8) :: en2(1),v2(2,1),dg2(2,3,1),ep(1),em(1),step,expected
  integer :: status,spin,ns
  step=1d-6;core=.02d0;cg=.003d0
  rho(:,1)=[.3d0,.2d0];gradient=.01d0
  do ns=1,2
    call hybrid_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,en,v(:ns,:),dg(:ns,:,:), &
      status,exchange_fraction=.25d0)
    if(status/=0)stop 1
    call rsh_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,en2,v2(:ns,:),dg2(:ns,:,:), &
      status,.25d0,.64d0)
    if(status/=0.or.any(en/=en2).or.any(v(:ns,:)/=v2(:ns,:)).or.any(dg(:ns,:,:)/=dg2(:ns,:,:)))stop 2
    call hybrid_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,en,v(:ns,:),dg(:ns,:,:), &
      status,screening=.64d0)
    if(status/=0)stop 3
    call rsh_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,en2,v2(:ns,:),dg2(:ns,:,:), &
      status,0d0,.64d0)
    if(status/=0.or.maxval(abs(en-en2))>1d-14)stop 4
    call rsh_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,en,v(:ns,:),dg(:ns,:,:), &
      status,1d0/12d0,.64d0)
    if(status/=0)stop 5
    do spin=1,ns
      rho(spin,1)=rho(spin,1)+step
      call rsh_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,ep,v2(:ns,:),dg2(:ns,:,:), &
        status,1d0/12d0,.64d0)
      if(status/=0)stop 6
      rho(spin,1)=rho(spin,1)-2*step
      call rsh_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,em,v2(:ns,:),dg2(:ns,:,:), &
        status,1d0/12d0,.64d0)
      if(status/=0)stop 7
      rho(spin,1)=rho(spin,1)+step
      expected=(ep(1)-em(1))/(2*step)
      if(abs(expected-v(spin,1))>1d-8)stop 8
      gradient(spin,2,1)=gradient(spin,2,1)+step
      call rsh_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,ep,v2(:ns,:),dg2(:ns,:,:), &
        status,1d0/12d0,.64d0)
      if(status/=0)stop 9
      gradient(spin,2,1)=gradient(spin,2,1)-2*step
      call rsh_density_evaluate(rho(:ns,:),gradient(:ns,:,:),core,cg,em,v2(:ns,:),dg2(:ns,:,:), &
        status,1d0/12d0,.64d0)
      if(status/=0)stop 10
      gradient(spin,2,1)=gradient(spin,2,1)+step
      expected=(ep(1)-em(1))/(2*step)
      if(abs(expected-dg(spin,2,1))>1d-8)stop 11
    enddo
  enddo
  write(*,'(a)')'RSH_SEMILOCAL_DERIVATIVE_TEST_PASS'
end program
