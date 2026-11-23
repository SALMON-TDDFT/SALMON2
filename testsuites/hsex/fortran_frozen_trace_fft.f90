program test_trace_fft
  use hsex_frozen_response, only: s_frozen_solution,frozen_traces
  use hsex_frozen_trace_fft, only: frozen_traces_fft
  use exx_blas_threads, only: exx_blas_thread_control
  !$ use omp_lib, only: omp_get_max_threads
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  integer,parameter :: mesh(3)=[3,4,2],n=24,nl=40,nr=35,ns=4,ng=9
  type(s_frozen_solution) :: solution,empty
  complex(8) :: vertices(n,ng),actual(ns,ng),reference(ns,ng),storage(2*ns,ng),rho(n,n)
  integer :: g(3,ng),i,j,k,a,b,status,threads,outer_scope(3),check_scope(3),previous_omp
  logical :: nested
  complex(8) :: saved_left,saved_right
  integer(8) :: bytes,tight_limit
  integer :: expected_threads,selected_tile
  real(8) :: point(3)
  allocate(solution%left(n,nl),solution%right(n,nr),solution%coefficient(nl,nr,ns))
  do a=1,nl
    do i=1,n
      solution%left(i,a)=cmplx(sin(.13d0*i*a),cos(.27d0*(i+a)),8)/sqrt(dble(n))
    enddo
  enddo
  do b=1,nr
    do i=1,n
      solution%right(i,b)=cmplx(cos(.19d0*i*b),sin(.23d0*(i-b)),8)/sqrt(dble(n))
    enddo
    do a=1,nl
      do k=1,ns
        solution%coefficient(a,b,k)=cmplx(.003d0*a*k,-.002d0*b*k,8)
      enddo
    enddo
  enddo
  do j=1,ng
    g(:,j)=[mod(j,3)-1,mod(j,4)-2,mod(j,2)]+[1,-1,1]
    do i=0,n-1
      point=dble([mod(i,mesh(1)),mod(i/mesh(1),mesh(2)),i/(mesh(1)*mesh(2))])/mesh
      vertices(i+1,j)=exp(cmplx(0d0,2d0*acos(-1d0)*sum(point*g(:,j)),8))
    enddo
  enddo
  call frozen_traces(solution,vertices,reference,status)
  if(status/=0)error stop 'BLAS reference failed'
  do k=1,ns
    rho=matmul(solution%left,matmul(solution%coefficient(:,:,k),conjg(transpose(solution%right))))
    do j=1,ng
      if(abs(reference(k,j)-sum([(conjg(vertices(i,j))*rho(i,i),i=1,n)]))>2d-11) &
        error stop 'independent trace oracle'
    enddo
  enddo
  storage=cmplx(19d0,-3d0,8)
  call frozen_traces_fft(solution,mesh,g,storage(1::2,:),status,64_8*1024*1024,bytes,threads)
  if(status/=0.or.maxval(abs(storage(1::2,:)-reference))>2d-11)error stop 'FFT sign/order/normalization'
  if(any(storage(2::2,:)/=cmplx(19d0,-3d0,8)))error stop 'strided output overwritten'
  if(bytes>64_8*1024*1024.or.threads<1)error stop 'FFT resource accounting'
  expected_threads=threads
  tight_limit=16_8*expected_threads*(3_8*(n+ng)+int(ng,8)*ns)
  call frozen_traces_fft(solution,mesh,g,actual,status,tight_limit,bytes,threads,selected_tile)
  if(status/=0.or.selected_tile/=3)error stop 'narrow tile under explicit budget rejected'
  if(threads/=expected_threads.or.bytes>tight_limit)error stop 'tight budget changed worker count or exceeded cap'
  if(maxval(abs(actual-reference))>2d-11)error stop 'narrow tile oracle'
  tight_limit=16_8*expected_threads*(int(n+ng,8)+int(ng,8)*ns)
  call frozen_traces_fft(solution,mesh,g,actual,status,tight_limit,bytes,threads,selected_tile)
  if(status/=0.or.selected_tile/=1.or.threads/=expected_threads)error stop 'minimum tile failed'
  if(bytes>tight_limit.or.maxval(abs(actual-reference))>2d-11)error stop 'minimum tile oracle/budget'
  call frozen_traces_fft(solution,mesh,g,actual,status,tight_limit-1_8)
  if(status==0)error stop 'below minimum workspace accepted'
  call frozen_traces_fft(solution,mesh,g,actual,status,0_8)
  if(status/=0.or.maxval(abs(actual-reference))>2d-11)error stop 'automatic scratch oracle'
  call frozen_traces_fft(solution,mesh,g,actual,status,1_8)
  if(status==0)error stop 'insufficient workspace accepted'
  call frozen_traces_fft(solution,[3,4,3],g,actual,status,67108864_8)
  if(status==0)error stop 'bad grid product accepted'
  call frozen_traces_fft(solution,mesh,g,actual,status,-1_8)
  if(status==0)error stop 'negative workspace accepted'
  call frozen_traces_fft(solution,[huge(1),2,2],g,actual,status,67108864_8)
  if(status==0)error stop 'overflow grid accepted'
  call frozen_traces_fft(solution,mesh,g(:,:0),actual(:,:0),status,67108864_8)
  if(status/=0)error stop 'empty G rejected'
  allocate(empty%left(n,0),empty%right(n,nr),empty%coefficient(0,nr,ns));empty%right=0d0
  call frozen_traces_fft(empty,mesh,g,actual,status,67108864_8)
  if(status/=0.or.any(actual/=cmplx(0d0,0d0,8)))error stop 'empty basis rejected'
  nested=.false.
  !$omp parallel num_threads(2) default(shared)
  !$omp single
  !$ nested=.true.
  call frozen_traces_fft(solution,mesh,g,actual,status,67108864_8)
  if(nested.and.status==0)error stop 'nested FFT entry accepted'
  !$omp end single
  !$omp end parallel
  previous_omp=1
  !$ previous_omp=omp_get_max_threads()
  call exx_blas_thread_control(2,outer_scope)
  call frozen_traces_fft(solution,mesh,g,actual,status,67108864_8)
  if(status/=0)error stop 'thread scope trace failed'
  call exx_blas_thread_control(1,check_scope)
  if(outer_scope(1)/=0.and.check_scope(1)/=0)then
    if(check_scope(2)/=2)error stop 'BLAS thread scope not restored'
  endif
  call exx_blas_thread_control(0,check_scope)
  call exx_blas_thread_control(0,outer_scope)
  !$ if(omp_get_max_threads()/=previous_omp)error stop 'OMP scope not restored'
  saved_left=solution%left(1,1);saved_right=solution%right(1,1)
  solution%left(1,1)=cmplx(ieee_value(0d0,ieee_positive_inf),0d0,8)
  call frozen_traces_fft(solution,mesh,g,actual,status,67108864_8)
  if(status==0)error stop 'infinite basis accepted'
  solution%left(1,1)=cmplx(1d200,0d0,8);solution%right(1,1)=solution%left(1,1)
  call frozen_traces_fft(solution,mesh,g,actual,status,67108864_8)
  if(status==0)error stop 'overflow density accepted'
  solution%left(1,1)=saved_left;solution%right(1,1)=saved_right
  solution%coefficient(nl,nr,ns)=cmplx(ieee_value(0d0,ieee_quiet_nan),0d0,8)
  call frozen_traces_fft(solution,mesh,g,actual,status,67108864_8)
  if(status==0)error stop 'nonfinite coefficient accepted'
  print *,'FROZEN_TRACE_FFT_ORACLE_GRID_RESOURCE_IEEE_PASS'
end program
