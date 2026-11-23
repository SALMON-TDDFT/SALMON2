program test_frozen_orthogonal
  use hsex_frozen_response, only: frozen_append_block
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  integer,parameter :: n=96
  complex(8) :: q(n,n),x(n,70),reference(n,n),y(n),gram(n,n)
  integer :: i,j,a,pass,count,expected,code
  real(8) :: scale,norm
  q=0d0;x=0d0;count=0
  do j=1,70
    do i=1,n
      x(i,j)=cmplx(sin(.19d0*i*j),cos(.13d0*(i+2)*j),8)
    enddo
  enddo
  ! Zero, duplicate and nearly dependent columns across block boundaries.
  x(:,8)=0d0;x(:,33)=x(:,2);x(:,35)=x(:,3)+1d-14*x(:,4)
  x(:,40)=x(:,3)+1d-10*x(:,50);x(:,65)=x(:,5)
  reference=0d0;expected=0
  do a=1,size(x,2)
    y=x(:,a);scale=sqrt(sum(abs(y)**2))
    do pass=1,2
      do j=1,expected
        y=y-reference(:,j)*dot_product(reference(:,j),y)
      enddo
    enddo
    norm=sqrt(sum(abs(y)**2))
    if(norm<=1d-13*max(scale,tiny(scale)))cycle
    expected=expected+1;reference(:,expected)=y/norm
  enddo
  call frozen_append_block(q,count,x(:,:16),code)
  if(code/=0)error stop 'first block failed'
  call frozen_append_block(q,count,x(:,17:),code)
  if(code/=0.or.count/=expected)error stop 'block rank differs from MGS2'
  gram=0d0;gram(:count,:count)=matmul(conjg(transpose(q(:,:count))),q(:,:count))
  do i=1,count
    gram(i,i)=gram(i,i)-1d0
  enddo
  if(maxval(abs(gram))>3d-13)error stop 'block orthogonality'
  do a=1,size(x,2)
    y=x(:,a)-matmul(q(:,:count),matmul(conjg(transpose(q(:,:count))),x(:,a)))
    if(sqrt(sum(abs(y)**2))>2d-11*max(1d0,sqrt(sum(abs(x(:,a))**2))))error stop 'source span lost'
  enddo
  count=n-1;q=0d0
  do i=1,n-1
    q(i,i)=1d0
  enddo
  q(:,n)=0d0
  call frozen_append_block(q,count,x,code)
  if(code/=0.or.count/=n)error stop 'capacity handling'
  count=0;q=0d0
  call frozen_append_block(q,count,x(:,:0),code)
  if(code/=0.or.count/=0)error stop 'empty block'
  x(1,1)=cmplx(ieee_value(0d0,ieee_quiet_nan),0d0,8)
  call frozen_append_block(q,count,x,code)
  if(code==0.or.count/=0)error stop 'NaN block accepted'
  x(1,1)=cmplx(ieee_value(0d0,ieee_positive_inf),0d0,8)
  call frozen_append_block(q,count,x,code)
  if(code==0.or.count/=0)error stop 'Infinity block accepted'
  x=cmplx(1d200,0d0,8)
  call frozen_append_block(q,count,x,code)
  if(code==0.or.count/=0)error stop 'nonfinite norm accepted'
  ! Nested cancellation: normalizing the first tiny residual must not
  ! contaminate the next candidate with old-basis components.
  q=0d0
  do j=1,16
    do i=1,n/2
      q(i,j)=exp(cmplx(0d0,2d0*acos(-1d0)*(i-1)*(j-1)/(n/2),8))/sqrt(dble(n/2))
    enddo
  enddo
  do j=17,18
    do i=n/2+1,n
      q(i,j)=exp(cmplx(0d0,2d0*acos(-1d0)*(i-1)*(j-17)/(n/2),8))/sqrt(dble(n/2))
    enddo
  enddo
  x(:,1)=q(:,1)+1d-12*q(:,17)
  x(:,2)=q(:,17)+1d-12*q(:,18)
  q(:,17:)=0d0;count=16
  call frozen_append_block(q,count,x(:,:2),code)
  if(code/=0.or.count/=18)error stop 'nested dependency rank'
  gram=0d0;gram(:count,:count)=matmul(conjg(transpose(q(:,:count))),q(:,:count))
  do i=1,count
    gram(i,i)=gram(i,i)-1d0
  enddo
  if(maxval(abs(gram))>3d-13)error stop 'nested dependency orthogonality'
  ! An old basis with a roundoff-sized Gram defect exposes nested leakage
  ! without input-rounding noise overwhelming the tiny independent component.
  q=0d0;q(1,1)=1d0;q(2,2)=1d0;q(1,2)=1d-14;count=2
  x(:,1)=0d0;x(1,1)=1d0;x(3,1)=1d-12
  x(:,2)=0d0;x(3,2)=1d0;x(4,2)=1d-12
  call frozen_append_block(q,count,x(:,:2),code)
  if(code/=0.or.count/=4)error stop 'perturbed old-basis rank'
  gram=0d0;gram(:count,:count)=matmul(conjg(transpose(q(:,:count))),q(:,:count))
  do i=1,count
    gram(i,i)=gram(i,i)-1d0
  enddo
  if(maxval(abs(gram))>3d-13)error stop 'perturbed old-basis nested leakage'
  print *,'FROZEN_BLOCK_ORTHOGONAL_RANK_SPAN_IEEE_PASS'
end program
