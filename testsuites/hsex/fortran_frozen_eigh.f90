program test_frozen_eigh
  use hsex_frozen_eigh, only: frozen_eigh,s_frozen_eigh_workspace,frozen_eigh_bytes
  use hsex_frozen_response, only: frozen_solve,s_frozen_solution,s_frozen_stats
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf
  implicit none
  integer,parameter :: n=96
  complex(8) :: a(n,n),original(n,n),vectors(n,n),weighted(n,n),gram(n,n),qr(n,n)
  complex(8) :: identity(n,n),source(n,n),spectral(n,n),oracle(n,n),response(n,n),z(1)
  type(s_frozen_solution) :: solution
  type(s_frozen_stats) :: statistics
  real(8) :: expected(n),values(n),reference(n),pi,err
  integer :: i,j,code
  integer(8) :: bytes
  logical :: used_dc
  type(s_frozen_eigh_workspace) :: workspace
  pi=acos(-1d0)
  do j=1,n
    expected(j)=.03d0*(j/3)-.2d0 ! Degenerate clusters, no vector-phase comparisons.
    do i=1,n
      vectors(i,j)=exp(cmplx(0d0,2d0*pi*(i-1)*(j-1)/n,8))/sqrt(dble(n))
    enddo
    weighted(:,j)=vectors(:,j)*expected(j)
  enddo
  original=matmul(weighted,conjg(transpose(vectors)))
  a=original
  call frozen_eigh(a,values,code,workspace,dc_limit=64_8*1024*1024,used_dc=used_dc)
  if(code/=0.or..not.used_dc)error stop 'divide-and-conquer eigensolver rejected'
  if(maxval(abs(values-expected))>2d-12)error stop 'degenerate eigenvalue oracle mismatch'
  gram=matmul(conjg(transpose(a)),a)
  do j=1,n
    gram(j,j)=gram(j,j)-1d0;weighted(:,j)=a(:,j)*values(j)
  enddo
  if(maxval(abs(gram))>2d-12)error stop 'eigenvector orthogonality'
  err=maxval(abs(matmul(weighted,conjg(transpose(a)))-original))
  if(err>2d-12)error stop 'phase-independent spectral reconstruction'
  bytes=frozen_eigh_bytes(workspace)
  if(bytes<32_8*n*n.or.bytes>64_8*1024*1024)error stop 'workspace capacity accounting'
  a=original
  call frozen_eigh(a,reference,code,workspace,dc_limit=64_8*1024*1024,used_dc=used_dc)
  if(code/=0.or..not.used_dc.or.frozen_eigh_bytes(workspace)/=bytes)error stop 'workspace reuse'
  qr=original
  call frozen_eigh(qr,reference,code,workspace,dc_limit=0_8,used_dc=used_dc)
  if(code/=0.or.used_dc.or.frozen_eigh_bytes(workspace)/=0)error stop 'bounded-memory QR fallback'
  if(maxval(abs(reference-values))>2d-12)error stop 'QR/DC eigenvalue mismatch'
  a=original;a(1,1)=cmplx(ieee_value(0d0,ieee_quiet_nan),0d0,8)
  call frozen_eigh(a,values,code,workspace)
  if(code==0)error stop 'NaN matrix accepted'
  a=original;a(2,1)=cmplx(ieee_value(0d0,ieee_positive_inf),0d0,8)
  call frozen_eigh(a,values,code,workspace)
  if(code==0)error stop 'infinite matrix accepted'
  a=original;a(1,2)=a(1,2)+.01d0
  call frozen_eigh(a,values,code,workspace)
  if(code==0)error stop 'non-Hermitian matrix accepted'
  call frozen_eigh(original(:,:n-1),values,code,workspace)
  if(code==0)error stop 'rectangular matrix accepted'
  call frozen_eigh(original,values(:n-1),code,workspace)
  if(code==0)error stop 'eigenvalue dimension mismatch accepted'
  a=original
  call frozen_eigh(a,values,code,workspace,dc_limit=-1_8)
  if(code==0)error stop 'negative workspace limit accepted'
  a(1,1)=2d0
  call frozen_eigh(a(:1,:1),values(:1),code,workspace,dc_limit=64_8*1024*1024,used_dc=used_dc)
  if(code/=0.or.used_dc.or.abs(values(1)-2d0)>1d-14)error stop 'scalar QR eigensystem'
  call frozen_eigh(a(:0,:0),values(:0),code,workspace)
  if(code/=0)error stop 'empty eigensystem'
  identity=0d0;source=0d0;z=cmplx(.07d0,.12d0,8)
  do i=1,n
    identity(i,i)=1d0;source(i,i)=cos(.17d0*i)
  enddo
  source(2,5)=cmplx(.2d0,-.3d0,8)
  spectral=matmul(conjg(transpose(vectors)),matmul(source,vectors))
  do j=1,n
    do i=1,n
      spectral(i,j)=spectral(i,j)/(z(1)-expected(i)+expected(j))
    enddo
  enddo
  oracle=matmul(vectors,matmul(spectral,conjg(transpose(vectors))))
  do j=1,2
    call frozen_solve(action,action,identity,source,identity,z,n,1d-8,solution,statistics,code, &
      residual_bound=.true.,eigh_limit=merge(64_8*1024*1024,1024_8,j==1))
    if(code/=0)error stop 'eigensolver integrated response rejected'
    if(j==1.and.statistics%eigh_dc_calls/=2)error stop 'response did not select DC'
    if(j==2.and.statistics%eigh_qr_calls/=2)error stop 'response capacity fallback not selected'
    response=matmul(solution%left,matmul(solution%coefficient(:,:,1),conjg(transpose(solution%right))))
    if(maxval(abs(response-oracle))>2d-10)error stop 'DC/QR Liouvillian spectral oracle mismatch'
  enddo
  print *,'FROZEN_EIGH_DEGENERATE_RECONSTRUCTION_CAPACITY_IEEE_PASS' ,err,bytes
contains
  subroutine action(x,y,status)
    implicit none
    complex(8),intent(in) :: x(:)
    complex(8),intent(out) :: y(:)
    integer,intent(out) :: status
    y=matmul(original,x);status=0
  end subroutine
end program
