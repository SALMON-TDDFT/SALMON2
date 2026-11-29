program check_peierls
  use hsex_peierls, only: s_peierls_images,s_peierls_table,peierls_build,peierls_prepare,peierls_moments
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  type(s_peierls_images) :: images
  type(s_peierls_table) :: table,plus,minus
  real(8) :: cell(3,3),position(3,2),translation(3,8),ac(3),shifted(3),eps
  complex(8) :: f,df(3),d2(3,3),fp,dfp(3),d2p(3,3),fm,dfm(3),d2m(3,3),z
  integer :: i,l,code,mesh(3)
  cell=0d0
  do i=1,3
    cell(i,i)=4d0
  enddo
  mesh=2;position=0d0;position(:,2)=[1d0,0d0,0d0]
  do l=1,8
    translation(:,l)=-4d0*[mod(l-1,2),mod((l-1)/2,2),(l-1)/4]
  enddo
  call peierls_build(cell,mesh,position,translation,1,4,images,code)
  if(code/=0)error stop 'cubic image setup'
  ac=[.13d0,-.07d0,.02d0]
  call peierls_prepare(images,ac,table,code)
  if(code/=0)error stop 'finite gauge table'
  ! R=(-4,0,0), a=b: the two closest images are -4 and +4.
  call peierls_moments(images,table,5_8,f,df,d2)
  z=exp(cmplx(0d0,8*ac(1),8))
  if(abs(f-.5d0*(1+z))>1d-13)error stop 'equal-distance image average'
  if(abs(df(1)-cmplx(0d0,4d0,8)*z)>1d-12)error stop 'first image moment'
  if(abs(d2(1,1)+32*z)>1d-11)error stop 'second image moment'
  eps=1d-6;shifted=ac;shifted(1)=shifted(1)+eps
  call peierls_prepare(images,shifted,plus,code)
  if(code/=0)error stop 'positive finite difference'
  shifted=ac;shifted(1)=shifted(1)-eps
  call peierls_prepare(images,shifted,minus,code)
  if(code/=0)error stop 'negative finite difference'
  call peierls_moments(images,plus,5_8,fp,dfp,d2p)
  call peierls_moments(images,minus,5_8,fm,dfm,d2m)
  if(abs((fp-fm)/(2*eps)-df(1))>1d-8)error stop 'gauge derivative mismatch'
  if(abs((dfp(1)-dfm(1))/(2*eps)-d2(1,1))>1d-7)error stop 'gauge curvature mismatch'
  ! The nearest image in a skew cell is not obtained by rounding components.
  mesh=1;cell(:,2)=[3.8d0,1d0,0d0]
  position(:,2)=matmul(cell,[.49d0,.49d0,0d0]);translation=0d0
  call peierls_build(cell,mesh,position,translation(:,:1),1,4,images,code)
  if(code/=0)error stop 'skew image setup'
  call peierls_prepare(images,ac,table,code)
  if(code/=0)error stop 'skew gauge table'
  call peierls_moments(images,table,3_8,f,df,d2)
  if(abs(f-exp(cmplx(0d0,-dot_product(ac,cell(:,2)),8)))>1d-13)error stop 'metric nearest image'
  shifted=ac;shifted(2)=ieee_value(0d0,ieee_quiet_nan)
  call peierls_prepare(images,shifted,table,code)
  if(code==0)error stop 'NaN gauge accepted'
  shifted=ac;shifted(3)=ieee_value(0d0,ieee_positive_inf)
  call peierls_prepare(images,shifted,table,code)
  if(code==0)error stop 'infinite gauge accepted'
  ! Pair distributions may leave owners beyond the final pair with no rows.
  call peierls_build(cell,mesh,position,translation(:,:1),100,0,images,code)
  if(code/=0)error stop 'empty pair owner rejected'
  call peierls_prepare(images,ac,table,code)
  if(code/=0)error stop 'empty pair owner gauge table'
  position(1,2)=ieee_value(0d0,ieee_quiet_nan)
  call peierls_build(cell,mesh,position,translation(:,:1),1,4,images,code)
  if(code==0)error stop 'NaN position accepted'
  write(*,'(a)')'HSEX_PERIODIC_PEIERLS_PASS'
end program check_peierls
