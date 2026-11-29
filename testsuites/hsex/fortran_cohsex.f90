program test_cohsex
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  use hsex_cohsex, only: cohsex_kernel,cohsex_diagonal
  implicit none
  complex(8) :: p(4,2),p0(4,2),d(4,2),k(4,2),kp(4,2),km(4,2)
  real(8) :: w(4,2),w0(4,2),e,ep,em,v(2),delta
  integer :: code
  w0=.3d0;w=w0;p0=(.1d0,.02d0);d=(.03d0,-.01d0);p=p0+d
  call cohsex_kernel(w,w0,d,p0,.7d0,k,e)
  if(maxval(abs(k+.7d0*w*d))>1d-15)error stop 'fixed W kernel'
  if(abs(e+.7d0*sum(w*abs(d)**2))>1d-15)error stop 'fixed W energy'
  w=w+.05d0
  call cohsex_kernel(w,w0,d,p0,.7d0,k,e)
  if(maxval(abs(k+.7d0*(w*p-w0*p0)))>1d-15)error stop 'background SEX'
  delta=1d-6
  d(2,1)=d(2,1)+delta
  call cohsex_kernel(w,w0,d,p0,.7d0,kp,ep)
  d(2,1)=d(2,1)-2*delta
  call cohsex_kernel(w,w0,d,p0,.7d0,km,em)
  if(abs((ep-em)/(2*delta)-2*real(k(2,1),8))>1d-10)error stop 'energy variation'
  call cohsex_diagonal(w(:,1),w0(:,1),1,2,.7d0,v,code)
  if(code/=0.or.maxval(abs(v-.0175d0))>1d-15)error stop 'COH normalization'
  call cohsex_diagonal(w(2:3,1),w0(2:3,1),2,2,.7d0,v,code)
  if(code/=0.or.any(v/=0d0))error stop 'off-diagonal ownership'
  w=w0;d=0d0
  call cohsex_kernel(w,w0,d,p0,.7d0,k,e)
  if(any(abs(k)/=0d0).or.e/=0d0)error stop 'equilibrium correction'
  w(1,1)=ieee_value(0d0,ieee_quiet_nan)
  call cohsex_diagonal(w(:,1),w0(:,1),1,2,.7d0,v,code)
  if(code==0)error stop 'NaN accepted'
  w(1,1)=ieee_value(0d0,ieee_positive_inf)
  call cohsex_diagonal(w(:,1),w0(:,1),1,2,.7d0,v,code)
  if(code==0)error stop 'Infinity accepted'
  call cohsex_diagonal(w(1:0,1),w0(1:0,1),9,2,.7d0,v,code)
  if(code/=0.or.any(v/=0d0))error stop 'empty MPI pair owner'
  print *, 'COHSEX_OPERATOR_PASS'
end program
