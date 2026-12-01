! Low-rank finite-q resolvent. H actions are supplied by the frozen real-space adapter.
module hsex_frozen_response
  implicit none
  private
  public :: frozen_source,frozen_sources,frozen_solve,frozen_trace,s_frozen_solution,s_frozen_stats
  public :: frozen_append_block
  public :: frozen_background_rate
  public :: frozen_density,frozen_traces
  public :: s_frozen_right_space,frozen_right_reset,frozen_right_bytes
  type :: s_frozen_right_space
    private
    integer :: key=0
    complex(8),allocatable :: basis(:,:),hbasis(:,:)
    real(8),allocatable :: levels(:)
    real(8) :: metrics(2)=0d0
  end type
  type :: s_frozen_solution
    integer :: nshifts=0,nsources=0
    complex(8),allocatable :: left(:,:),right(:,:),coefficient(:,:,:)
    real(8),allocatable :: residual(:)
    ! Window-channel bound: ||response error||_F <= residual*error_scale.
    ! For window channels error_scale=integral(w)*||source||, not a resolvent residual.
    integer,allocatable :: window_kind(:)
    real(8),allocatable :: error_scale(:)
  end type
  type :: s_frozen_stats
    integer :: left_size=0,right_size=0,h_actions=0,iterations=0,precondition_actions=0
    integer :: eigh_dc_calls=0,eigh_qr_calls=0
    integer(8) :: eigh_required_bytes=0_8,eigh_cached_bytes=0_8
    integer :: right_reuse_hits=0,right_reuse_stores=0,left_reuse_hits=0,left_reuse_stores=0
    integer(8) :: right_reuse_bytes=0_8,left_reuse_bytes=0_8
  end type
  abstract interface
    subroutine h_action(x,y,status)
      implicit none
      complex(8),intent(in) :: x(:)
      complex(8),intent(out) :: y(:)
      integer,intent(out) :: status
    end subroutine
  end interface
contains
  subroutine frozen_right_reset(space)
    implicit none
    type(s_frozen_right_space),intent(inout) :: space
    space=s_frozen_right_space()
  end subroutine

  integer(8) function frozen_right_bytes(space) result(bytes)
    implicit none
    type(s_frozen_right_space),intent(in) :: space
    bytes=0_8
    if(allocated(space%basis))bytes=bytes+size(space%basis,kind=8)*(storage_size((0d0,0d0))/8)
    if(allocated(space%hbasis))bytes=bytes+size(space%hbasis,kind=8)*(storage_size((0d0,0d0))/8)
    if(allocated(space%levels))bytes=bytes+size(space%levels,kind=8)*(storage_size(0d0)/8)
  end function

  function product(a,b,ac,bc) result(c)
    implicit none
    complex(8),intent(in) :: a(:,:),b(:,:)
    logical,optional,intent(in) :: ac,bc
    complex(8),allocatable :: c(:,:)
    character :: ta,tb
    integer :: m,n,k
    ta='N';tb='N'
    if(present(ac))then
      if(ac)ta='C'
    endif
    if(present(bc))then
      if(bc)tb='C'
    endif
    m=size(a,1);k=size(a,2);n=size(b,2)
    if(ta=='C')then
      m=size(a,2);k=size(a,1)
    endif
    if(tb=='C')n=size(b,1)
    allocate(c(m,n));c=0d0
    if(m==0.or.n==0.or.k==0)return
    call zgemm(ta,tb,m,n,k,cmplx(1d0,0d0,8),a,size(a,1),b,size(b,1),cmplx(0d0,0d0,8),c,m)
  end function

  subroutine frozen_background_rate(psi,hpsi,rate,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    complex(8),intent(in) :: psi(:,:),hpsi(:,:)
    real(8),intent(out) :: rate
    integer,intent(out) :: status
    complex(8),allocatable :: gram(:,:),outside(:,:)
    integer :: a,r
    status=1;rate=0d0;r=size(psi,2)
    if(r<1.or.any(shape(psi)/=shape(hpsi)))return
    if(.not.screen_finite(psi).or..not.screen_finite(hpsi))return
    gram=product(psi,psi,.true.)
    do a=1,r
      gram(a,a)=gram(a,a)-1d0
    enddo
    if(maxval(abs(gram))>1d-8)return
    outside=hpsi-product(psi,product(psi,hpsi,.true.))
    rate=sqrt(2d0*sum(abs(outside)**2)/r)
    if(.not.screen_finite([rate]))return
    status=0
  end subroutine

  subroutine frozen_sources(source,target,fs,ft,vertices,u,v,c,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    complex(8),intent(in) :: source(:,:),target(:,:),vertices(:,:)
    real(8),intent(in) :: fs(:),ft(:)
    complex(8),allocatable,intent(out) :: u(:,:),v(:,:),c(:,:,:)
    integer,intent(out) :: status
    integer :: n,rs,rt,tests,j,a
    n=size(vertices,1);rs=size(source,2);rt=size(target,2);tests=size(vertices,2);status=1
    if(n<1.or.tests<1.or.size(source,1)/=n.or.size(target,1)/=n)return
    if(size(fs)/=rs.or.size(ft)/=rt)return
    if(.not.screen_finite(source).or..not.screen_finite(target).or..not.screen_finite(vertices))return
    if(.not.screen_finite(fs).or..not.screen_finite(ft))return
    if(any(fs<0d0).or.any(ft<0d0).or.any(fs>2d0).or.any(ft>2d0))return
    allocate(u(n,rt+tests*rs),v(n,rs+tests*rt),c(rt+tests*rs,rs+tests*rt,tests));c=0d0
    u(:,:rt)=target;v(:,:rs)=source
    do j=1,tests
      do a=1,rs
        u(:,rt+(j-1)*rs+a)=vertices(:,j)*source(:,a)
        c(rt+(j-1)*rs+a,a,j)=fs(a)
      enddo
      do a=1,rt
        v(:,rs+(j-1)*rt+a)=conjg(vertices(:,j))*target(:,a)
        c(a,rs+(j-1)*rt+a,j)=-ft(a)
      enddo
      if(rs==rt)then
        if(all(source==target).and.all(fs==ft).and.all(vertices(:,j)==vertices(1,j)))c(:,:,j)=0d0
      endif
    enddo
    status=0
  end subroutine

  subroutine frozen_source(source,target,fs,ft,vertex,u,v,c,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    complex(8),intent(in) :: source(:,:),target(:,:),vertex(:)
    real(8),intent(in) :: fs(:),ft(:)
    complex(8),allocatable,intent(out) :: u(:,:),v(:,:),c(:,:)
    integer,intent(out) :: status
    integer :: n,a,rs,rt,r
    status=1;n=size(vertex);rs=size(source,2);rt=size(target,2);r=rs+rt
    if(n<1.or.size(source,1)/=n.or.size(target,1)/=n.or.size(fs)/=rs.or.size(ft)/=rt)return
    if(.not.screen_finite(source).or..not.screen_finite(target).or..not.screen_finite(vertex))return
    if(.not.screen_finite(fs).or..not.screen_finite(ft))return
    if(any(fs<0d0).or.any(ft<0d0).or.any(fs>2d0).or.any(ft>2d0))return
    if(rs==rt)then
      if(all(source==target).and.all(fs==ft).and.all(vertex==vertex(1)))then
        allocate(u(n,0),v(n,0),c(0,0));status=0;return
      endif
    endif
    allocate(u(n,r),v(n,r),c(r,r));c=0d0
    do a=1,rs
      u(:,a)=vertex*source(:,a);v(:,a)=source(:,a);c(a,a)=fs(a)
    enddo
    do a=1,rt
      u(:,rs+a)=target(:,a);v(:,rs+a)=conjg(vertex)*target(:,a);c(rs+a,rs+a)=-ft(a)
    enddo
    status=0
  end subroutine

  subroutine append_vector(q,count,x,accepted)
    implicit none
    complex(8),intent(inout) :: q(:,:)
    integer,intent(inout) :: count
    complex(8),intent(in) :: x(:)
    logical,intent(out) :: accepted
    complex(8) :: y(size(x))
    real(8) :: norm,scale
    integer :: pass,j
    accepted=.false.
    if(count==size(q,2))return
    y=x;scale=sqrt(sum(abs(x)**2))
    do pass=1,2
      do j=1,count
        y=y-q(:,j)*dot_product(q(:,j),y)
      enddo
    enddo
    norm=sqrt(sum(abs(y)**2))
    if(norm<=1d-13*max(scale,tiny(scale)))return
    count=count+1;q(:,count)=y/norm;accepted=.true.
  end subroutine

  subroutine frozen_append_block(q,count,x,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    complex(8),contiguous,intent(inout) :: q(:,:)
    complex(8),intent(in) :: x(:,:)
    integer,intent(inout) :: count
    integer,intent(out) :: status
    integer,parameter :: block_size=32
    complex(8),allocatable :: y(:,:),overlap(:,:)
    real(8) :: scale,norm,before
    integer :: first,last,base,width,a,j,pass,code
    logical :: accepted
    status=1
    if(size(q,1)/=size(x,1).or.count<0.or.count>size(q,2))return
    if(.not.screen_finite(x).or..not.screen_finite(q(:,:count)))return
    if(count==size(q,2).or.size(x,2)==0)then
      status=0;return
    endif
    allocate(y(size(x,1),min(block_size,size(x,2))), &
      overlap(size(q,2),min(block_size,size(x,2))),stat=code)
    if(code/=0)then
      ! Retain the scalar MGS2 path when optional block scratch cannot fit.
      if(allocated(y))deallocate(y)
      if(allocated(overlap))deallocate(overlap)
      do a=1,size(x,2)
        scale=sqrt(sum(abs(x(:,a))**2))
        if(.not.screen_finite([scale]))return
        call append_vector(q,count,x(:,a),accepted)
      enddo
      if(.not.screen_finite(q(:,:count)))return
      status=0;return
    endif
    do first=1,size(x,2),block_size
      if(count==size(q,2))exit
      last=min(size(x,2),first+block_size-1);width=last-first+1;base=count
      y(:,:width)=x(:,first:last)
      ! Two block projections against the existing basis. Newly accepted
      ! vectors within this block use MGS2, preserving column-order rank tests.
      if(base>0)then
        do pass=1,2
          call zgemm('C','N',base,width,size(q,1),(1d0,0d0),q,size(q,1), &
            y,size(y,1),(0d0,0d0),overlap,size(overlap,1))
          call zgemm('N','N',size(q,1),width,base,(-1d0,0d0),q,size(q,1), &
            overlap,size(overlap,1),(1d0,0d0),y,size(y,1))
        enddo
      endif
      if(.not.screen_finite(y(:,:width)))return
      do a=1,width
        if(count==size(q,2))exit
        scale=sqrt(sum(abs(x(:,first+a-1))**2))
        before=sqrt(sum(abs(y(:,a))**2))
        do pass=1,2
          do j=base+1,count
            y(:,a)=y(:,a)-q(:,j)*dot_product(q(:,j),y(:,a))
          enddo
        enddo
        norm=sqrt(sum(abs(y(:,a))**2))
        if(.not.screen_finite([scale,before,norm]))return
        if(count>0.and.norm<=0.5d0*before)then
          ! Nested cancellation against new columns can reintroduce old-Q
          ! leakage. DGKS-style cleanup restores the full accepted basis.
          do pass=1,2
            call zgemv('C',size(q,1),count,(1d0,0d0),q,size(q,1),y(:,a),1, &
              (0d0,0d0),overlap(:,1),1)
            call zgemv('N',size(q,1),count,(-1d0,0d0),q,size(q,1),overlap(:,1),1, &
              (1d0,0d0),y(:,a),1)
          enddo
          norm=sqrt(sum(abs(y(:,a))**2))
          if(.not.screen_finite([norm]))return
        endif
        if(norm<=1d-13*max(scale,tiny(scale)))cycle
        count=count+1;q(:,count)=y(:,a)/norm
      enddo
    enddo
    status=0
  end subroutine

  subroutine factor(a,r,status)
    implicit none
    complex(8),intent(in) :: a(:,:)
    complex(8),allocatable,intent(out) :: r(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: matrix(:,:),tau(:),work(:)
    integer :: rows,cols,count,j,i
    rows=size(a,1);cols=size(a,2);count=min(rows,cols)
    allocate(r(count,cols),stat=status)
    if(status/=0)return
    r=0d0
    if(count==0)return
    allocate(matrix(rows,cols),tau(count),work(max(1,64*cols)),stat=status)
    if(status/=0)return
    matrix=a
    call zgeqrf(rows,cols,matrix,rows,tau,work,size(work),status)
    if(status/=0)return
    do j=1,cols
      do i=1,min(j,count)
        r(i,j)=matrix(i,j)
      enddo
    enddo
    ! Only R is needed: ||A C B^H||_F = ||R_A C R_B^H||_F.
    ! Do not form unused unitary Q or truncate nearly dependent columns.
  end subroutine



  logical function source_cancels_exactly(u,c,v)
    implicit none
    complex(8),intent(in) :: u(:,:),c(:,:),v(:,:)
    complex(8),allocatable :: pending(:,:)
    integer :: i,j,k,l,code
    logical :: matched
    source_cancels_exactly=.false.
    allocate(pending(size(c,1),size(c,2)),stat=code)
    if(code/=0)return
    pending=c
    do j=1,size(v,2)
      do i=1,size(u,2)
        if(all(u(:,i)==(0d0,0d0)).or.all(v(:,j)==(0d0,0d0)))pending(i,j)=0d0
      enddo
    enddo
    do j=1,size(v,2)
      do i=1,size(u,2)
        if(pending(i,j)==(0d0,0d0))cycle
        matched=.false.
        search: do l=1,size(v,2)
          if(.not.all(v(:,l)==v(:,j)))cycle
          do k=1,size(u,2)
            if(pending(k,l)/=-pending(i,j))cycle
            if(.not.all(u(:,k)==u(:,i)))cycle
            pending(k,l)=0d0;pending(i,j)=0d0;matched=.true.
            exit search
          enddo
        enddo search
        if(.not.matched)return
      enddo
    enddo
    source_cancels_exactly=.true.
  end function

  subroutine frozen_solve(apply_left,apply_right,u,c,v,z,capacity,tolerance,solution,statistics,status,extra_sources, &
    residual_bound,precondition_left,precondition_right,new_vectors_only,window_kind,window_time,eigh_limit, &
    right_space,right_key,right_limit,left_space,left_key,left_limit)
    use hsex_frozen_eigh, only: frozen_eigh,s_frozen_eigh_workspace,frozen_eigh_bytes
    use hsex_screen_math, only: screen_finite
    implicit none
    procedure(h_action) :: apply_left,apply_right
    complex(8),intent(in) :: u(:,:),c(:,:),v(:,:),z(:)
    integer,intent(in) :: capacity
    real(8),intent(in) :: tolerance
    type(s_frozen_solution),intent(out) :: solution
    type(s_frozen_stats),intent(out) :: statistics
    integer,intent(out) :: status
    complex(8),optional,intent(in) :: extra_sources(:,:,:)
    procedure(h_action),optional :: precondition_left,precondition_right
    complex(8),allocatable :: expanded(:)
    integer :: expanded_l,expanded_r
    logical,optional,intent(in) :: residual_bound,new_vectors_only
    integer(8),optional,intent(in) :: eigh_limit
    type(s_frozen_right_space),optional,intent(inout) :: right_space
    integer,optional,intent(in) :: right_key
    integer(8),optional,intent(in) :: right_limit
    type(s_frozen_right_space),optional,intent(inout) :: left_space
    integer,optional,intent(in) :: left_key
    integer(8),optional,intent(in) :: left_limit
    integer(8) :: left_budget
    integer :: left_diag_size,left_last_size,left_warm_size
    logical :: left_used,left_spectral
    real(8) :: left_metrics(2)
    integer(8) :: reuse_budget
    integer :: right_diag_size,right_last_size,warm_size
    logical :: cache_used,right_spectral
    real(8) :: right_metrics(2),probe_scale,probe_error
    complex(8),allocatable :: probe(:)
    type(s_frozen_eigh_workspace) :: eigensystem_workspace
    integer(8) :: eigensystem_needed
    logical :: eigensystem_dc
    integer,optional,intent(in) :: window_kind(:)
    real(8),optional,intent(in) :: window_time(:)
    real(8) :: first_moment
    integer :: channel
    logical :: windowed
    complex(8),allocatable :: ql(:,:),qr(:,:),hql(:,:),hqr(:,:),al(:,:),ar(:,:),rhs(:,:),rotated(:,:)
    complex(8),allocatable :: ru(:,:),rv(:,:),rc(:,:),source_ru(:,:),source_rv(:,:)
    complex(8),allocatable :: residual_ru(:,:),residual_rv(:,:),source_c(:,:),small(:,:)
    real(8),allocatable :: el(:),er(:),source_norm(:)
    real(8) :: residual,roundoff,gamma,source_bound
    integer :: nl,nr,cl,cr,done_l,done_r,a,b,s,code,old_l,old_r,cases,case_index,index
    ! The projected eigensystems and the residual bound cost O(Ngrid*n^2) per check.
    ! Check when a basis has doubled since the previous check (expected total check cost
    ! ~3 final checks for growth 1.5-2), or when
    ! it stops growing; H actions and basis expansion still proceed every iteration.
    real(8),parameter :: check_growth=2d0
    integer :: checked_l,checked_r
    logical :: check_now,stalled
    logical :: accepted,bounded,once
    statistics=s_frozen_stats();status=1
    expanded_l=0;expanded_r=0
    reuse_budget=0_8;cache_used=.false.;right_spectral=.false.
    right_diag_size=0;right_last_size=0;warm_size=0;right_metrics=0d0
    left_budget=0_8;left_used=.false.;left_spectral=.false.;left_metrics=0d0
    left_diag_size=0;left_last_size=0;left_warm_size=0
    if(present(left_limit))left_budget=left_limit
    if(left_budget<0_8)return
    if(present(left_space).neqv.present(left_key))return
    if(present(left_key))then
      if(left_key<1)return
    endif
    if(present(right_limit))reuse_budget=right_limit
    if(reuse_budget<0_8)return
    if(present(right_space).neqv.present(right_key))return
    if(present(right_key))then
      if(right_key<1)return
    endif
    if(present(precondition_left).neqv.present(precondition_right))return
    once=.false.
    if(present(new_vectors_only))once=new_vectors_only
    bounded=.false.
    if(present(residual_bound))bounded=residual_bound
    if(reuse_budget>0_8.and.(.not.present(right_space).or..not.bounded))return
    if(left_budget>0_8.and.(.not.present(left_space).or..not.bounded))return
    if(size(u,1)<1.or.size(v,1)<1.or.size(z)<1.or.capacity<1)return
    if(size(c,1)/=size(u,2).or.size(c,2)/=size(v,2))return
    if(.not.screen_finite(u).or..not.screen_finite(v).or..not.screen_finite(c))return
    if(.not.screen_finite(z).or..not.screen_finite([tolerance]))return
    if(tolerance<=0d0.or.any(aimag(z)<=0d0))return
    windowed=.false.
    if(present(window_kind).neqv.present(window_time))return
    allocate(solution%window_kind(size(z)),stat=code)
    if(code/=0)return
    solution%window_kind=0
    if(present(window_kind))then
      if(size(window_kind)/=size(z).or.size(window_time)/=size(z))return
      if(any(window_kind<0).or.any(window_kind>2))return
      if(.not.screen_finite(window_time))return
      if(any(window_time<0d0))return
      solution%window_kind=window_kind
      windowed=any(window_kind/=0)
      if(windowed.and..not.bounded)return
      do channel=1,size(z)
        if(window_kind(channel)==0)cycle
        call validate_window(window_kind(channel),window_time(channel),first_moment,code)
        if(code/=0)return
      enddo
    endif
    cases=1
    if(present(extra_sources))then
      if(size(extra_sources,1)/=size(c,1).or.size(extra_sources,2)/=size(c,2))return
      if(.not.screen_finite(extra_sources))return
      cases=cases+size(extra_sources,3)
    endif
    solution%nshifts=size(z);solution%nsources=cases
    allocate(source_norm(cases),stat=code)
    if(code/=0)return
    call factor(u,source_ru,code)
    if(code/=0)return
    call factor(v,source_rv,code)
    if(code/=0)return
    do case_index=1,cases
      source_c=c
      if(case_index>1)source_c=extra_sources(:,:,case_index-1)
      small=product(source_ru,product(source_c,source_rv,bc=.true.))
      source_norm(case_index)=sqrt(sum(abs(small)**2))
      source_bound=sqrt(sum(abs(source_ru)**2)*sum(abs(source_c)**2)*sum(abs(source_rv)**2))
      if(source_bound>0d0.and.source_norm(case_index)<=64d0*epsilon(source_bound)*source_bound)then
        ! A small compressed source remains unresolved unless its ORIGINAL
        ! factors cancel in exact opposite pairs. Never infer zero from QR
        ! rank truncation or a small numerical norm.
        if(.not.source_cancels_exactly(u,source_c,v))return
        source_norm(case_index)=0d0
      endif
    enddo
    if(.not.screen_finite(source_norm))return
    allocate(solution%error_scale(size(z)*cases),stat=code)
    if(code/=0)return
    do case_index=1,cases
      do channel=1,size(z)
        index=(case_index-1)*size(z)+channel
        solution%error_scale(index)=source_norm(case_index)
        if(solution%window_kind(channel)/=0)then
          solution%error_scale(index)=source_norm(case_index)*window_time(channel)
        endif
      enddo
    enddo
    if(.not.screen_finite(solution%error_scale))return
    if(present(left_space))then
      if(left_budget==0_8.or.left_space%key/=left_key)call frozen_right_reset(left_space)
      if(allocated(left_space%basis))then
        if(size(left_space%basis,1)/=size(u,1).or.size(left_space%basis,2)>min(capacity,size(u,1)).or. &
          frozen_right_bytes(left_space)>left_budget)call frozen_right_reset(left_space)
      endif
    endif
    if(present(right_space))then
      if(reuse_budget==0_8.or.right_space%key/=right_key)call frozen_right_reset(right_space)
      if(allocated(right_space%basis))then
        if(size(right_space%basis,1)/=size(v,1).or.size(right_space%basis,2)>min(capacity,size(v,1)).or. &
          frozen_right_bytes(right_space)>reuse_budget)call frozen_right_reset(right_space)
      endif
    endif
    if(maxval(source_norm)==0d0)then
      allocate(solution%left(size(u,1),0),solution%right(size(v,1),0),solution%coefficient(0,0,size(z)*cases))
      allocate(solution%residual(size(z)*cases));solution%residual=0d0;status=0;return
    endif
    cl=min(capacity,size(u,1));cr=min(capacity,size(v,1))
    allocate(ql(size(u,1),cl),qr(size(v,1),cr),hql(size(u,1),cl),hqr(size(v,1),cr),stat=code)
    if(code/=0)return
    ql=0d0;qr=0d0;nl=0;nr=0;done_l=0;done_r=0
    if(present(left_space))then
      if(allocated(left_space%basis))then
        if(.not.screen_finite(left_space%basis).or..not.screen_finite(left_space%hbasis).or. &
          .not.screen_finite(left_space%levels).or..not.screen_finite(left_space%metrics))return
        nl=size(left_space%basis,2);ql(:,:nl)=left_space%basis;hql(:,:nl)=left_space%hbasis
        el=left_space%levels;left_metrics=left_space%metrics
        allocate(al(nl,nl),probe(size(u,1)),stat=code)
        if(code/=0)return
        al=0d0
        do a=1,nl
          al(a,a)=1d0
        enddo
        ! Diagnostic consistency check; snapshot ownership supplies the H identity.
        call apply_left(ql(:,1),probe,code)
        statistics%h_actions=statistics%h_actions+1
        if(code==0)then
          if(.not.screen_finite(probe))code=1
        endif
        if(code==0)then
          probe_scale=max(1d0,sqrt(sum(abs(probe)**2)),sqrt(sum(abs(hql(:,1))**2)))
          probe_error=sqrt(sum(abs(probe-hql(:,1))**2))
          if(.not.screen_finite([probe_scale,probe_error]))then
            code=1
          else if(probe_error>1d-10*probe_scale)then
            code=1
          endif
        endif
        deallocate(probe)
        if(code/=0)then
          call frozen_right_reset(left_space)
          status=3;return
        endif
        left_used=.true.;left_warm_size=nl;done_l=nl;left_diag_size=nl
        statistics%left_reuse_hits=1;statistics%left_reuse_bytes=frozen_right_bytes(left_space)
      endif
    endif
    call frozen_append_block(ql,nl,u,code)
    if(code/=0)return
    if(present(right_space))then
      if(allocated(right_space%basis))then
        if(.not.screen_finite(right_space%basis).or..not.screen_finite(right_space%hbasis).or. &
          .not.screen_finite(right_space%levels).or..not.screen_finite(right_space%metrics))return
        nr=size(right_space%basis,2);qr(:,:nr)=right_space%basis;hqr(:,:nr)=right_space%hbasis
        er=right_space%levels;right_metrics=right_space%metrics
        allocate(ar(nr,nr),probe(size(v,1)),stat=code)
        if(code/=0)return
        ar=0d0
        do a=1,nr
          ar(a,a)=1d0
        enddo
        ! Diagnostic consistency check; snapshot ownership supplies the H identity.
        call apply_right(qr(:,1),probe,code)
        statistics%h_actions=statistics%h_actions+1
        if(code==0)then
          if(.not.screen_finite(probe))code=1
        endif
        if(code==0)then
          probe_scale=max(1d0,sqrt(sum(abs(probe)**2)),sqrt(sum(abs(hqr(:,1))**2)))
          probe_error=sqrt(sum(abs(probe-hqr(:,1))**2))
          if(.not.screen_finite([probe_scale,probe_error]))then
            code=1
          else if(probe_error>1d-10*probe_scale)then
            code=1
          endif
        endif
        deallocate(probe)
        if(code/=0)then
          call frozen_right_reset(right_space)
          status=3;return
        endif
        cache_used=.true.;warm_size=nr;done_r=nr;right_diag_size=nr
        statistics%right_reuse_hits=1;statistics%right_reuse_bytes=frozen_right_bytes(right_space)
      endif
    endif
    call frozen_append_block(qr,nr,v,code)
    if(code/=0)return
    if(nl==0.or.nr==0)return
    checked_l=0;checked_r=0;stalled=.false.
    do
      statistics%iterations=statistics%iterations+1
      do a=done_l+1,nl
        call apply_left(ql(:,a),hql(:,a),code)
        statistics%h_actions=statistics%h_actions+1
        if(code/=0)then
          status=3;return
        endif
        if(.not.screen_finite(hql(:,a)))then
          status=3;return
        endif
      enddo
      do a=done_r+1,nr
        call apply_right(qr(:,a),hqr(:,a),code)
        statistics%h_actions=statistics%h_actions+1
        if(code/=0)then
          status=3;return
        endif
        if(.not.screen_finite(hqr(:,a)))then
          status=3;return
        endif
      enddo
      done_l=nl;done_r=nr;statistics%left_size=nl;statistics%right_size=nr
      check_now=stalled.or.checked_l==0.or.dble(nl)>=check_growth*checked_l.or.dble(nr)>=check_growth*checked_r
      if(check_now)then
        if(left_diag_size/=nl)then
          al=product(ql(:,:nl),hql(:,:nl),.true.)
          if(allocated(el))deallocate(el)
          allocate(el(nl),stat=code)
          if(code/=0)return
          call frozen_eigh(al,el,code,eigensystem_workspace,dc_limit=eigh_limit, &
            used_dc=eigensystem_dc,required_bytes=eigensystem_needed)
          statistics%eigh_dc_calls=statistics%eigh_dc_calls+merge(1,0,eigensystem_dc)
          statistics%eigh_qr_calls=statistics%eigh_qr_calls+merge(0,1,eigensystem_dc)
          statistics%eigh_required_bytes=max(statistics%eigh_required_bytes,eigensystem_needed)
          statistics%eigh_cached_bytes=max(statistics%eigh_cached_bytes,frozen_eigh_bytes(eigensystem_workspace))
          if(code/=0)return
          left_diag_size=nl
        endif
        if(right_diag_size/=nr)then
          ar=product(qr(:,:nr),hqr(:,:nr),.true.)
          if(allocated(er))deallocate(er)
          allocate(er(nr),stat=code)
          if(code/=0)return
          call frozen_eigh(ar,er,code,eigensystem_workspace,dc_limit=eigh_limit, &
            used_dc=eigensystem_dc,required_bytes=eigensystem_needed)
          statistics%eigh_dc_calls=statistics%eigh_dc_calls+merge(1,0,eigensystem_dc)
          statistics%eigh_qr_calls=statistics%eigh_qr_calls+merge(0,1,eigensystem_dc)
          statistics%eigh_required_bytes=max(statistics%eigh_required_bytes,eigensystem_needed)
          statistics%eigh_cached_bytes=max(statistics%eigh_cached_bytes,frozen_eigh_bytes(eigensystem_workspace))
          if(code/=0)return
          right_diag_size=nr
        endif
        right_spectral=cache_used.and.nr==warm_size
        left_spectral=left_used.and.nl==left_warm_size
        if(.not.bounded)then
          solution%left=ql(:,:nl);solution%right=qr(:,:nr)
        endif
        if(allocated(solution%coefficient))deallocate(solution%coefficient,solution%residual)
        allocate(solution%coefficient(nl,nr,size(z)*cases),solution%residual(size(z)*cases),stat=code)
        if(code/=0)return
        if(bounded)then
          call spectral_residual_bound(ql(:,:nl),hql(:,:nl),qr(:,:nr),hqr(:,:nr),al,ar,el,er, &
            u,c,v,z,source_norm,solution,code,extra_sources,window_time, &
            right_last_size==nr,right_spectral,right_metrics,left_last_size==nl,left_spectral,left_metrics)
          right_last_size=nr;left_last_size=nl
          if(code/=0)return
        else
        allocate(ru(size(u,1),2*nl+size(u,2)),rv(size(v,1),2*nr+size(v,2)),stat=code)
        if(code/=0)return
        ru(:,:nl)=ql(:,:nl);ru(:,nl+1:2*nl)=hql(:,:nl);ru(:,2*nl+1:)=u
        rv(:,:nr)=qr(:,:nr);rv(:,nr+1:2*nr)=hqr(:,:nr);rv(:,2*nr+1:)=v
        allocate(rc(size(ru,2),size(rv,2)),stat=code)
        if(code/=0)return
        ! Residual factor spaces are independent of both source and spectral shift.
        call factor(ru,residual_ru,code)
        if(code/=0)return
        call factor(rv,residual_rv,code)
        if(code/=0)return
        do case_index=1,cases
          source_c=c
          if(case_index>1)source_c=extra_sources(:,:,case_index-1)
          rhs=product(product(ql(:,:nl),u,.true.),product(source_c,product(v,qr(:,:nr),.true.)))
          rotated=product(al,product(rhs,ar),.true.)
          do s=1,size(z)
            index=(case_index-1)*size(z)+s
            if(source_norm(case_index)==0d0)then
              solution%coefficient(:,:,index)=0d0;solution%residual(index)=0d0
              cycle
            endif
            rhs=rotated
            do b=1,nr
              do a=1,nl
                rhs(a,b)=rhs(a,b)/(z(s)-el(a)+er(b))
              enddo
            enddo
            solution%coefficient(:,:,index)=product(al,product(rhs,ar,bc=.true.))
            rc=0d0
            rc(:nl,:nr)=z(s)*solution%coefficient(:,:,index)
            rc(nl+1:2*nl,:nr)=-solution%coefficient(:,:,index)
            rc(:nl,nr+1:2*nr)=solution%coefficient(:,:,index)
            rc(2*nl+1:,2*nr+1:)=-source_c
            small=product(residual_ru,product(rc,residual_rv,bc=.true.))
            residual=sqrt(sum(abs(small)**2))/source_norm(case_index)
            ! Retain the previous, conservative bound despite the smaller factors.
            gamma=16d0*epsilon(residual)*max(size(u,1),size(v,1),3*nl+size(u,2),3*nr+size(v,2))
            roundoff=gamma*(sqrt(sum(abs(solution%coefficient(:,:,index))**2))* &
              (abs(z(s))+sqrt(sum(abs(hql(:,:nl))**2))+sqrt(sum(abs(hqr(:,:nr))**2)))+ &
              sqrt(sum(abs(u)**2)*sum(abs(source_c)**2)*sum(abs(v)**2)))/source_norm(case_index)
            solution%residual(index)=residual+roundoff
          enddo
        enddo
        deallocate(ru,rv,rc,residual_ru,residual_rv)
        endif
        if(.not.screen_finite(solution%residual).or..not.screen_finite(solution%coefficient))then
          status=1;return
        endif
        if(maxval(solution%residual)<=tolerance)then
          call retain_left()
          call retain_right()
          status=0;return
        endif
        checked_l=nl;checked_r=nr
        if(stalled)then
          status=2;return
        endif
      endif
      old_l=nl;old_r=nr
      if(present(precondition_left))then
        allocate(expanded(size(ql,1)))
        do a=expanded_l+1,done_l
          call precondition_left(hql(:,a),expanded,code)
          statistics%precondition_actions=statistics%precondition_actions+1
          if(code/=0)then
            status=3;return
          endif
          if(.not.screen_finite(expanded))then
            status=3;return
          endif
          call append_vector(ql,nl,expanded,accepted)
        enddo
        deallocate(expanded)
        if(nr<cr)then
          allocate(expanded(size(qr,1)))
          do a=expanded_r+1,done_r
            call precondition_right(hqr(:,a),expanded,code)
            statistics%precondition_actions=statistics%precondition_actions+1
            if(code/=0)then
              status=3;return
            endif
            if(.not.screen_finite(expanded))then
              status=3;return
            endif
            call append_vector(qr,nr,expanded,accepted)
          enddo
          deallocate(expanded)
        endif
      else
        ! A dependent old candidate cannot become independent as the space
        ! grows. Pair workers consume each H-basis vector once; the legacy
        ! order remains available for reproducibility comparisons.
        if(once)then
          call frozen_append_block(ql,nl,hql(:,expanded_l+1:done_l),code)
          if(code/=0)return
          call frozen_append_block(qr,nr,hqr(:,expanded_r+1:done_r),code)
          if(code/=0)return
        else
          do a=1,done_l
            call append_vector(ql,nl,hql(:,a),accepted)
          enddo
          do a=1,done_r
            call append_vector(qr,nr,hqr(:,a),accepted)
          enddo
        endif
      endif
      expanded_l=done_l;expanded_r=done_r
      if(old_l==nl.and.old_r==nr)then
        if(checked_l==nl.and.checked_r==nr)then
          status=2;return
        endif
        stalled=.true.
      endif
    enddo
  contains
    subroutine retain_left()
      implicit none
      integer(8) :: needed
      integer :: ierr
      if(.not.present(left_space).or.left_budget==0_8)return
      needed=2_8*int(size(u,1),8)*nl*(storage_size((0d0,0d0))/8)+int(nl,8)*(storage_size(0d0)/8)
      if(needed>left_budget)then
        call frozen_right_reset(left_space)
        return
      endif
      if(left_used.and.nl==left_warm_size)then
        statistics%left_reuse_bytes=max(statistics%left_reuse_bytes,frozen_right_bytes(left_space))
        return
      endif
      call frozen_right_reset(left_space)
      allocate(left_space%basis(size(u,1),nl),left_space%hbasis(size(u,1),nl), &
        left_space%levels(nl),stat=ierr)
      if(ierr/=0)then
        call frozen_right_reset(left_space)
        return
      endif
      left_space%basis=solution%left
      call zgemm('N','N',size(u,1),nl,nl,(1d0,0d0),hql,size(u,1),al,nl, &
        (0d0,0d0),left_space%hbasis,size(u,1))
      left_space%levels=el;left_space%metrics=left_metrics
      if(.not.screen_finite(left_space%basis).or..not.screen_finite(left_space%hbasis).or. &
        .not.screen_finite(left_space%levels).or..not.screen_finite(left_space%metrics))then
        call frozen_right_reset(left_space)
        return
      endif
      left_space%key=left_key
      statistics%left_reuse_stores=1;statistics%left_reuse_bytes=needed
    end subroutine
    subroutine retain_right()
      implicit none
      integer(8) :: needed
      integer :: ierr
      if(.not.present(right_space).or.reuse_budget==0_8)return
      needed=2_8*int(size(v,1),8)*nr*(storage_size((0d0,0d0))/8)+int(nr,8)*(storage_size(0d0)/8)
      if(needed>reuse_budget)then
        call frozen_right_reset(right_space)
        return
      endif
      if(cache_used.and.nr==warm_size)then
        statistics%right_reuse_bytes=max(statistics%right_reuse_bytes,frozen_right_bytes(right_space))
        return
      endif
      call frozen_right_reset(right_space)
      allocate(right_space%basis(size(v,1),nr),right_space%hbasis(size(v,1),nr), &
        right_space%levels(nr),stat=ierr)
      if(ierr/=0)then
        call frozen_right_reset(right_space)
        return
      endif
      right_space%basis=solution%right
      call zgemm('N','N',size(v,1),nr,nr,(1d0,0d0),hqr,size(v,1),ar,nr, &
        (0d0,0d0),right_space%hbasis,size(v,1))
      right_space%levels=er;right_space%metrics=right_metrics
      if(.not.screen_finite(right_space%basis).or..not.screen_finite(right_space%hbasis).or. &
        .not.screen_finite(right_space%levels).or..not.screen_finite(right_space%metrics))then
        call frozen_right_reset(right_space)
        return
      endif
      right_space%key=right_key
      statistics%right_reuse_stores=1;statistics%right_reuse_bytes=needed
    end subroutine
  end subroutine

  subroutine validate_window(kind,area,first,status)
    use hsex_frozen_window, only: window_moments
    implicit none
    integer,intent(in) :: kind
    real(8),intent(in) :: area
    real(8),intent(out) :: first
    integer,intent(out) :: status
    call window_moments(kind,area,first,status)
  end subroutine

  subroutine active_source_product(left,source,right,result,status)
    implicit none
    complex(8),intent(in) :: left(:,:),source(:,:),right(:,:)
    complex(8),allocatable,intent(out) :: result(:,:)
    integer,intent(out) :: status
    integer,allocatable :: rows(:),cols(:)
    complex(8),allocatable :: packed_left(:,:),packed_source(:,:),packed_right(:,:)
    integer :: i,j,nrows,ncols
    ! Factors are checked once by the caller; source was checked by frozen_solve.
    allocate(rows(size(source,1)),cols(size(source,2)),stat=status)
    if(status/=0)return
    nrows=0;ncols=0
    do i=1,size(source,1)
      if(.not.any(source(i,:)/=cmplx(0d0,0d0,8)))cycle
      nrows=nrows+1;rows(nrows)=i
    enddo
    do j=1,size(source,2)
      if(.not.any(source(:,j)/=cmplx(0d0,0d0,8)))cycle
      ncols=ncols+1;cols(ncols)=j
    enddo
    if(nrows==0.or.ncols==0)then
      allocate(result(size(left,1),size(right,2)),stat=status)
      if(status==0)result=0d0
      return
    endif
    if(nrows==size(source,1).and.ncols==size(source,2))then
      call contract(left,source,right,result,status)
      return
    endif
    allocate(packed_left(size(left,1),nrows),packed_source(nrows,ncols), &
      packed_right(ncols,size(right,2)),stat=status)
    if(status/=0)return
    do i=1,nrows
      packed_left(:,i)=left(:,rows(i))
    enddo
    do j=1,ncols
      packed_source(:,j)=source(rows(:nrows),cols(j))
      packed_right(j,:)=right(cols(j),:)
    enddo
    call contract(packed_left,packed_source,packed_right,result,status)
  end subroutine

  subroutine contract(left,source,right,result,status)
    implicit none
    complex(8),intent(in) :: left(:,:),source(:,:),right(:,:)
    complex(8),allocatable,intent(out) :: result(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: temporary(:,:)
    real(8) :: cost_left,cost_right
    integer :: m,n,rows,cols
    m=size(left,1);n=size(right,2);rows=size(source,1);cols=size(source,2)
    allocate(result(m,n),stat=status)
    if(status/=0)return
    cost_right=dble(rows)*cols*n+dble(m)*rows*n
    cost_left=dble(m)*rows*cols+dble(m)*cols*n
    if(cost_right<=cost_left)then
      allocate(temporary(rows,n),stat=status)
      if(status/=0)return
      call zgemm('N','N',rows,n,cols,(1d0,0d0),source,rows,right,cols,(0d0,0d0),temporary,rows)
      call zgemm('N','N',m,n,rows,(1d0,0d0),left,m,temporary,rows,(0d0,0d0),result,m)
    else
      allocate(temporary(m,cols),stat=status)
      if(status/=0)return
      call zgemm('N','N',m,cols,rows,(1d0,0d0),left,m,source,rows,(0d0,0d0),temporary,m)
      call zgemm('N','N',m,n,cols,(1d0,0d0),temporary,m,right,cols,(0d0,0d0),result,m)
    endif
  end subroutine

  subroutine spectral_residual_bound(ql,hql,qr,hqr,al,ar,el,er,u,c,v,z,source_norm,solution,status,extra,window_time, &
    right_unchanged,right_is_spectral,right_metrics,left_unchanged,left_is_spectral,left_metrics)
    use hsex_frozen_window, only: window_filter_matrix,window_moments
    use hsex_screen_math, only: screen_finite
    implicit none
    complex(8),intent(in) :: ql(:,:),hql(:,:),qr(:,:),hqr(:,:),al(:,:),ar(:,:),u(:,:),c(:,:),v(:,:),z(:)
    real(8),intent(in) :: el(:),er(:),source_norm(:)
    type(s_frozen_solution),intent(inout) :: solution
    integer,intent(out) :: status
    complex(8),optional,intent(in) :: extra(:,:,:)
    real(8),optional,intent(in) :: window_time(:)
    complex(8),allocatable :: filters(:,:,:)
    real(8) :: area,first,rhsnorm,numerator
    complex(8),allocatable :: defect(:,:),ls(:,:),rs(:,:),sc(:,:),rhs(:,:),d(:,:)
    real(8) :: lnorm,rnorm,ldef,rdef,uout,vout,vnorm,lnorm_source,snorm,cnorm,source_error,gamma,roundoff
    integer :: i,j,a,b,s,index,nl,nr
    logical,intent(in) :: right_unchanged,right_is_spectral,left_unchanged,left_is_spectral
    real(8),intent(inout) :: right_metrics(2),left_metrics(2)
    status=0;nl=size(ql,2);nr=size(qr,2)
    if(.not.left_unchanged)then
      if(left_is_spectral)then
        solution%left=ql
      else
        solution%left=product(ql,al)
      endif
    endif
    if(.not.right_unchanged)then
      if(right_is_spectral)then
        solution%right=qr
      else
        solution%right=product(qr,ar)
      endif
    endif
    if(.not.left_unchanged.and..not.left_is_spectral)then
      defect=product(solution%left,solution%left,.true.)
      do a=1,nl
        defect(a,a)=defect(a,a)-1d0
      enddo
      left_metrics(1)=sqrt(1d0+sqrt(sum(abs(defect)**2)))
      defect=product(hql,al)
      do a=1,nl
        defect(:,a)=defect(:,a)-solution%left(:,a)*el(a)
      enddo
      left_metrics(2)=sqrt(sum(abs(defect)**2))
    endif
    if(.not.screen_finite(left_metrics))then
      status=1;return
    endif
    lnorm=left_metrics(1);ldef=left_metrics(2)
    if(.not.right_unchanged.and..not.right_is_spectral)then
      defect=product(solution%right,solution%right,.true.)
      do a=1,nr
        defect(a,a)=defect(a,a)-1d0
      enddo
      right_metrics(1)=sqrt(1d0+sqrt(sum(abs(defect)**2)))
      defect=product(hqr,ar)
      do a=1,nr
        defect(:,a)=defect(:,a)-solution%right(:,a)*er(a)
      enddo
      right_metrics(2)=sqrt(sum(abs(defect)**2))
    endif
    if(.not.screen_finite(right_metrics))then
      status=1;return
    endif
    rnorm=right_metrics(1);rdef=right_metrics(2)
    ls=product(solution%left,u,.true.);rs=product(v,solution%right,.true.)
    if(.not.screen_finite(ls).or..not.screen_finite(rs))then
      status=1;return
    endif
    defect=u-product(solution%left,ls);uout=sqrt(sum(abs(defect)**2))
    defect=v-product(solution%right,rs,bc=.true.);vout=sqrt(sum(abs(defect)**2))
    vnorm=sqrt(sum(abs(v)**2));lnorm_source=sqrt(sum(abs(ls)**2))
    gamma=16d0*epsilon(1d0)*max(size(u,1),size(v,1),3*nl+size(u,2),3*nr+size(v,2))
    if(any(solution%window_kind/=0))then
      allocate(filters(nl,nr,size(z)),stat=status)
      if(status/=0)return
      do s=1,size(z)
        if(solution%window_kind(s)==0)cycle
        call window_filter_matrix(solution%window_kind(s),window_time(s),el,er,filters(:,:,s),status)
        if(status/=0)return
      enddo
    endif
    do i=1,size(source_norm)
      sc=c
      if(i>1)sc=extra(:,:,i-1)
      snorm=sqrt(sum(abs(sc)**2))
      call active_source_product(ls,sc,rs,rhs,status)
      if(status/=0)return
      source_error=snorm*(uout*vnorm+lnorm*lnorm_source*vout)
      do s=1,size(z)
        index=(i-1)*size(z)+s
        if(source_norm(i)==0d0)then
          solution%coefficient(:,:,index)=0d0;solution%residual(index)=0d0
          cycle
        endif
        if(solution%window_kind(s)/=0)then
          area=window_time(s)
          call window_moments(solution%window_kind(s),area,first,status)
          if(status/=0)return
          solution%coefficient(:,:,index)=rhs*filters(:,:,s)
          rhsnorm=sqrt(sum(abs(rhs)**2))
          ! Duhamel bound for the two unitary propagators, integrated over
          ! the causal window. The first time moment controls H-basis defects.
          numerator=area*source_error+first*rhsnorm*(ldef*rnorm+rdef*lnorm)
          roundoff=gamma*(area*(lnorm*rnorm*rhsnorm+ &
            sqrt(sum(abs(u)**2)*sum(abs(sc)**2)*sum(abs(v)**2)))+ &
            first*rhsnorm*(sqrt(sum(abs(hql)**2))+sqrt(sum(abs(hqr)**2))))
          ! Reserve an additional per-entry filter-evaluation budget. This
          ! covers quadrature/asymptotic floating-point error in addition to
          ! the basis/BLAS roundoff allowance above.
          roundoff=roundoff+1024d0*epsilon(1d0)*area*sqrt(dble(nl)*nr)*rhsnorm*lnorm*rnorm
          if(.not.screen_finite([numerator,roundoff]).or.solution%error_scale(index)<=0d0)then
            status=1;return
          endif
          solution%residual(index)=(numerator+roundoff)/solution%error_scale(index)
          cycle
        endif
        do b=1,nr
          do a=1,nl
            solution%coefficient(a,b,index)=rhs(a,b)/(z(s)-el(a)+er(b))
          enddo
        enddo
        d=solution%coefficient(:,:,index)
        cnorm=sqrt(sum(abs(d)**2))
        do b=1,nr
          do a=1,nl
            d(a,b)=(z(s)-el(a)+er(b))*d(a,b)-rhs(a,b)
          enddo
        enddo
        ! R = L D R^H - (HL-L eL) C R^H + L C (HR-R eR)^H - source_out.
        ! Triangle/submultiplicative inequalities give an upper bound, never
        ! cancellation of large Gram terms. No source or H-defect is truncated.
        roundoff=gamma*(cnorm*(abs(z(s))+sqrt(sum(abs(hql)**2))+sqrt(sum(abs(hqr)**2)))+ &
          sqrt(sum(abs(u)**2)*sum(abs(sc)**2)*sum(abs(v)**2)))/source_norm(i)
        solution%residual(index)=(lnorm*rnorm*sqrt(sum(abs(d)**2))+ &
          cnorm*(ldef*rnorm+rdef*lnorm)+source_error)/source_norm(i)+roundoff
      enddo
    enddo
  end subroutine

  subroutine frozen_trace(solution,vertex,values,status)
    implicit none
    type(s_frozen_solution),intent(in),target :: solution
    complex(8),intent(in) :: vertex(:)
    complex(8),intent(out) :: values(:)
    integer,intent(out) :: status
    complex(8),allocatable :: result(:,:)
    values=0d0
    allocate(result(size(values),1),stat=status)
    if(status/=0)return
    call frozen_traces(solution,reshape(vertex,[size(vertex),1]),result,status)
    if(status==0)values=result(:,1)
  end subroutine

  subroutine frozen_traces(solution,vertices,values,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    type(s_frozen_solution),intent(in),target :: solution
    complex(8),intent(in) :: vertices(:,:)
    complex(8),intent(out) :: values(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: weighted(:,:),matrix(:,:),contracted(:,:)
    complex(8),pointer :: coefficients(:,:)
    integer :: n,nl,nr,ns,g,a,s,pairs
    logical :: blas_contract
    status=1;values=0d0
    if(.not.allocated(solution%coefficient).or..not.allocated(solution%left).or. &
      .not.allocated(solution%right))return
    n=size(vertices,1);nl=size(solution%left,2);nr=size(solution%right,2);ns=size(solution%coefficient,3)
    if(size(solution%left,1)/=n.or.size(solution%right,1)/=n)return
    if(size(solution%coefficient,1)/=nl.or.size(solution%coefficient,2)/=nr)return
    if(any(shape(values)/=[ns,size(vertices,2)]))return
    if(.not.screen_finite(vertices).or..not.screen_finite(solution%left).or. &
      .not.screen_finite(solution%right).or..not.screen_finite(solution%coefficient))return
    if(nl==0.or.nr==0.or.ns==0.or.n==0.or.size(vertices,2)==0)then
      status=0;return
    endif
    allocate(weighted(n,nl),matrix(nl,nr),contracted(1,ns),stat=status)
    if(status/=0)return
    blas_contract=int(nl,8)*nr<=int(huge(1),8)
    if(blas_contract)then
      pairs=nl*nr
      coefficients(1:pairs,1:ns)=>solution%coefficient
    endif
    do g=1,size(vertices,2)
      do a=1,nl
        weighted(:,a)=conjg(vertices(:,g))*solution%left(:,a)
      enddo
      ! N=L^H diag(vertex) R; trace(V^H L C R^H)=vec(N)^H vec(C).
      call zgemm('C','N',nl,nr,n,(1d0,0d0),weighted,n,solution%right,n,(0d0,0d0),matrix,nl)
      if(blas_contract)then
        call zgemm('C','N',1,ns,pairs,(1d0,0d0),matrix,pairs,coefficients,pairs, &
          (0d0,0d0),contracted,1)
        values(:,g)=contracted(1,:)
      else
        ! Preserve capacity beyond the BLAS integer contraction dimension.
        do s=1,ns
          values(s,g)=sum(conjg(matrix)*solution%coefficient(:,:,s))
        enddo
      endif
    enddo
    if(.not.screen_finite(values))then
      status=1;return
    endif
    status=0
  end subroutine

  subroutine frozen_density(solution,density,status)
    use hsex_screen_math, only: screen_finite
    implicit none
    type(s_frozen_solution),intent(in) :: solution
    complex(8),intent(out) :: density(:,:)
    integer,intent(out) :: status
    complex(8),allocatable :: weighted(:,:)
    integer :: s,b
    status=1;density=0d0
    if(.not.allocated(solution%coefficient))return
    if(size(density,1)/=size(solution%left,1).or.size(solution%right,1)/=size(density,1))return
    if(size(density,2)/=size(solution%coefficient,3))return
    do s=1,size(density,2)
      weighted=product(solution%left,solution%coefficient(:,:,s))
      do b=1,size(weighted,2)
        density(:,s)=density(:,s)+weighted(:,b)*conjg(solution%right(:,b))
      enddo
    enddo
    if(.not.screen_finite(density))return
    status=0
  end subroutine
end module
