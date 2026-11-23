! Local projected eigensystems; the caller supplies the per-solver DC budget.
module hsex_frozen_eigh
  use hsex_screen_math, only: screen_finite
  implicit none
  private
  public :: frozen_eigh,s_frozen_eigh_workspace,frozen_eigh_bytes
  type :: s_frozen_eigh_workspace
    private
    complex(8),allocatable :: work(:)
    real(8),allocatable :: rwork(:)
    integer,allocatable :: iwork(:)
  end type
contains
  integer(8) function frozen_eigh_bytes(workspace) result(bytes)
    implicit none
    type(s_frozen_eigh_workspace),intent(in) :: workspace
    bytes=0_8
    if(allocated(workspace%work))bytes=bytes+int(size(workspace%work),8)*(storage_size((0d0,0d0))/8)
    if(allocated(workspace%rwork))bytes=bytes+int(size(workspace%rwork),8)*(storage_size(0d0)/8)
    if(allocated(workspace%iwork))bytes=bytes+int(size(workspace%iwork),8)*(storage_size(0)/8)
  end function

  subroutine frozen_eigh(a,values,status,workspace,dc_limit,used_dc,required_bytes)
    implicit none
    complex(8),intent(inout) :: a(:,:)
    real(8),intent(out) :: values(:)
    integer,intent(out) :: status
    type(s_frozen_eigh_workspace),intent(inout) :: workspace
    integer(8),optional,intent(in) :: dc_limit
    logical,optional,intent(out) :: used_dc
    integer(8),optional,intent(out) :: required_bytes
    complex(8) :: query(1)
    real(8) :: rquery(1)
    integer :: iquery(1),n,lwork,lrwork,liwork,code
    integer(8) :: limit,needed,nn
    logical :: enough
    status=1;limit=0_8
    if(present(used_dc))used_dc=.false.
    if(present(required_bytes))required_bytes=0_8
    if(present(dc_limit))limit=dc_limit
    n=size(a,1)
    if(size(a,2)/=n.or.size(values)/=n.or.limit<0_8)return
    if(.not.screen_finite(a))return
    if(n==0)then
      status=0;return
    endif
    if(maxval(abs(a-conjg(transpose(a))))>1d-10*max(1d0,maxval(abs(a))))return
    a=.5d0*(a+conjg(transpose(a)))
    nn=int(n,8)
    ! Avoid integer overflow inside the LP64 LAPACK workspace query itself.
    if(n<64.or.limit==0_8.or.2_8*nn*nn+5_8*nn+1_8>int(huge(1),8))then
      workspace=s_frozen_eigh_workspace()
      call qr_eigh(a,values,status)
      return
    endif
    call zheevd('V','L',n,a,n,values,query,-1,rquery,-1,iquery,-1,status)
    if(status/=0)return
    status=1
    if(.not.screen_finite(query).or..not.screen_finite(rquery))return
    if(real(query(1),8)<1d0.or.real(query(1),8)>dble(huge(1)-1))return
    if(rquery(1)<1d0.or.rquery(1)>dble(huge(1)-1).or.iquery(1)<1)return
    lwork=ceiling(real(query(1),8));lrwork=ceiling(rquery(1));liwork=iquery(1)
    if(int(lwork,8)<nn*nn+2_8*nn.or.int(lrwork,8)<2_8*nn*nn+5_8*nn+1_8.or. &
      int(liwork,8)<3_8+5_8*nn)return
    needed=int(lwork,8)*(storage_size(query(1))/8)+int(lrwork,8)*(storage_size(rquery(1))/8)+ &
      int(liwork,8)*(storage_size(iquery(1))/8)
    if(present(required_bytes))required_bytes=needed
    if(needed>limit)then
      workspace=s_frozen_eigh_workspace()
      call qr_eigh(a,values,status)
      return
    endif
    enough=.false.
    if(allocated(workspace%work).and.allocated(workspace%rwork).and.allocated(workspace%iwork))then
      enough=size(workspace%work)>=lwork.and.size(workspace%rwork)>=lrwork.and.size(workspace%iwork)>=liwork
      enough=enough.and.frozen_eigh_bytes(workspace)<=limit
    endif
    if(.not.enough)then
      ! Release the old allocation before growth, so two DC workspaces never coexist.
      workspace=s_frozen_eigh_workspace()
      allocate(workspace%work(lwork),workspace%rwork(lrwork),workspace%iwork(liwork),stat=code)
      if(code/=0)then
        workspace=s_frozen_eigh_workspace()
        call qr_eigh(a,values,status)
        return
      endif
    endif
    call zheevd('V','L',n,a,n,values,workspace%work,size(workspace%work), &
      workspace%rwork,size(workspace%rwork),workspace%iwork,size(workspace%iwork),status)
    ! A solver failure is rejected; only capacity/allocation chooses the QR path.
    if(status/=0)return
    if(.not.screen_finite(values).or..not.screen_finite(a))then
      status=1;return
    endif
    if(present(used_dc))used_dc=.true.
  end subroutine

  subroutine qr_eigh(a,values,status)
    implicit none
    complex(8),intent(inout) :: a(:,:)
    real(8),intent(out) :: values(:)
    integer,intent(out) :: status
    complex(8),allocatable :: work(:)
    real(8),allocatable :: rwork(:)
    integer :: n
    n=size(a,1);status=1
    if(n>huge(1)/3)return
    allocate(work(max(1,2*n-1)),rwork(max(1,3*n-2)),stat=status)
    if(status/=0)return
    call zheev('V','L',n,a,n,values,work,size(work),rwork,status)
    if(status==0)then
      if(.not.screen_finite(values).or..not.screen_finite(a))status=1
    endif
  end subroutine
end module
