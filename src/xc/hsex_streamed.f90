! Frozen-W exchange assembly in bounded pair tiles. Grid orbitals stay uncompressed.
module hsex_streamed
  use hsex_k_fft, only: s_hsex_fft
  use hsex_peierls_grid, only: s_peierls_grid,s_peierls_grid_values,s_peierls_grid_table
  implicit none
  private
  public :: s_hsex_streamed,streamed_init,streamed_build,streamed_report
  type :: s_hsex_streamed
    private
    type(s_hsex_fft) :: fft
    type(s_peierls_grid) :: geometry
    type(s_peierls_grid_values) :: gauge
    type(s_peierls_grid_table) :: scalar_gauge
    logical :: expanded_gauge=.false.
    integer(8) :: gauge_budget=0
    logical :: have_gauge=.false.
    real(8) :: gauge_ac(3)=0d0
    integer :: unit=0,na=0,nk=0,columns=0,fft_rows=0,first=0,count=0,mesh(3)=0
    integer(8) :: data_start=0
    real(8),allocatable :: cell(:,:),k(:,:),translation(:,:)
    complex(8),allocatable :: reference(:,:,:),incoming(:,:,:)
    real(8) :: incoming_ac(3)=0d0
    logical :: initialized=.false.
    real(8) :: seconds(9)=0d0
    integer :: calls(0:3)=0,combined_midpoints=0
  end type
  interface
    subroutine zgemm(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
      implicit none
      character(1),intent(in) :: ta,tb
      integer,intent(in) :: m,n,k,lda,ldb,ldc
      complex(8),intent(in) :: alpha,beta,a(lda,*),b(ldb,*)
      complex(8),intent(inout) :: c(ldc,*)
    end subroutine
  end interface
contains
  subroutine streamed_init(state,path,data_start,boxes,mesh,columns,cell,k,translation,info,status)
    use structures, only: s_parallel_info
    use hsex_peierls_grid, only: peierls_grid_build
    implicit none
    type(s_hsex_streamed),intent(out) :: state
    character(*),intent(in) :: path
    integer(8),intent(in) :: data_start
    integer,intent(in) :: boxes,mesh(3),columns
    real(8),intent(in) :: cell(3,3),k(:,:),translation(:,:)
    type(s_parallel_info),intent(in) :: info
    integer,intent(out) :: status
    status=1
    if(columns<1.or.boxes<1)return
    state%na=boxes**3;state%nk=product(mesh);state%mesh=mesh
    state%columns=min(columns,state%na);state%data_start=data_start
    ! Bound the optional lookup table by two pair-tile complex buffers. The
    ! existing column control thus caps cache growth without a machine constant.
    state%gauge_budget=32_8*((int(state%na,8)*state%columns+info%isize_ko-1)/max(1,info%isize_ko))*state%nk
    state%cell=cell;state%k=k;state%translation=translation
    call peierls_grid_build(cell,mesh,boxes,translation,state%geometry,status)
    if(status/=0)return
    open(newunit=state%unit,file=path,access='stream',form='unformatted',status='old',action='read',iostat=status)
    if(status/=0)return
    ! INFO is deliberately checked here before the first tile collective.
    if(info%isize_ko<1.or.info%numk<0)then
      close(state%unit);status=1;return
    endif
    status=0
  end subroutine

  subroutine streamed_build(state,p,ac,stage,scale,info,sigma,lattice_current,energy,attenuation,status)
    use structures, only: s_parallel_info
    use communication, only: comm_get_max
    use hsex_k_fft, only: pair_fft_init,pair_forward,pair_backward
    use hsex_peierls_grid, only: peierls_grid_expand,peierls_grid_offsets,peierls_grid_batch
    use hsex_peierls_grid, only: peierls_grid_prepare,peierls_grid_phase
    use hsex_screen_math, only: screen_finite
    implicit none
    type(s_hsex_streamed),intent(inout) :: state
    complex(8),intent(in) :: p(:,:,:)
    real(8),intent(in) :: ac(3),scale
    integer,intent(in) :: stage
    type(s_parallel_info),intent(in) :: info
    complex(8),intent(out) :: sigma(:,:,:)
    real(8),intent(out) :: lattice_current(3),energy,attenuation
    integer,intent(out) :: status
    complex(8),allocatable :: pk(:,:),reference(:,:),density(:,:),kernel(:,:),act(:,:),offset(:)
    real(8),allocatable :: w(:,:)
    complex(8),allocatable :: phases(:),gradients(:,:)
    integer,allocatable :: offsets(:),multiplicities(:)
    complex(8) :: phase,df(3),gamma,base,delta,z,weight
    logical :: combine_midpoint
    real(8) :: coefficient,started
    integer :: column,ncol,rows,ik,l,pair,multiplicity,first,count,code,no,na,nk
    integer(8) :: pos
    started=streamed_clock()
    status=1;lattice_current=0d0;energy=0d0;attenuation=0d0;sigma=0d0
    na=state%na;nk=state%nk;no=size(p,2)
    if(any(shape(p)/=[na,no,info%numk]).or.any(shape(sigma)/=[na,na,info%numk]))return
    if(stage<0.or.stage>3)return
    state%calls(stage)=state%calls(stage)+1
    if(stage==3)then
      state%reference=p;state%incoming=p;state%initialized=.true.;status=0;return
    endif
    if(.not.state%initialized)return
    combine_midpoint=stage==1.and.all(ac==state%incoming_ac)
    weight=(1d0,0d0)
    if(combine_midpoint)then
      weight=(.5d0,0d0);state%combined_midpoints=state%combined_midpoints+1
    endif
    if(stage==0.or.stage==2)then
      state%incoming=p;state%incoming_ac=ac
    endif
    if(.not.state%have_gauge.or.any(ac/=state%gauge_ac))then
      call peierls_grid_expand(state%geometry,ac,state%gauge,code,state%gauge_budget)
      state%expanded_gauge=code==0
      if(code==2)call peierls_grid_prepare(state%geometry,ac,state%scalar_gauge,code)
      call comm_get_max(code,info%icomm_ko)
      if(code/=0)return
      state%have_gauge=.true.;state%gauge_ac=ac
    endif
    allocate(offset(nk))
    offset=exp(cmplx(0d0,matmul(transpose(state%translation),state%k(:,1)+ac),8))
    call streamed_tick(state,1,started)
    do column=1,na,state%columns
      ncol=min(state%columns,na-column+1);rows=na*ncol
      if(rows/=state%fft_rows)then
        call pair_fft_init(state%fft,rows,state%mesh,state%cell,state%k,info,first,count)
        state%first=first;state%count=count;state%fft_rows=rows
      endif
      first=state%first;count=state%count
      allocate(pk(rows,info%numk),reference(count,nk),density(count,nk),kernel(count,nk), &
        act(rows,info%numk),w(count,nk),phases(count),gradients(3,count),offsets(count),multiplicities(count),stat=code)
      call comm_get_max(code,info%icomm_ko)
      if(code/=0)return
      if(state%expanded_gauge)call peierls_grid_offsets(state%geometry,state%gauge,(column-1)*na+first,offsets)
      call streamed_tick(state,2,started)
      do ik=1,info%numk
        call zgemm('N','C',na,ncol,no,(1d0,0d0),state%reference(:,:,ik),na, &
          state%reference(column:column+ncol-1,:,ik),ncol,(0d0,0d0),pk(:,ik),na)
      enddo
      call streamed_tick(state,3,started)
      ! The reference was constructed at A=0; its transform must use the A=0 offset.
      block
        complex(8) :: reference_offset(nk)
        reference_offset=exp(cmplx(0d0,matmul(transpose(state%translation),state%k(:,1)),8))
        call pair_forward(state%fft,pk,reference_offset,info%icomm_ko,reference)
      end block
      call streamed_tick(state,4,started)
      do ik=1,info%numk
        call zgemm('N','C',na,ncol,no,weight,p(:,:,ik),na,p(column:column+ncol-1,:,ik),ncol,(0d0,0d0),pk(:,ik),na)
      enddo
      ! At exactly equal A, both densities have the same Fourier offset.
      ! Average their k-space outer products before one linear transform.
      if(combine_midpoint)then
        do ik=1,info%numk
          call zgemm('N','C',na,ncol,no,weight,state%incoming(:,:,ik),na, &
            state%incoming(column:column+ncol-1,:,ik),ncol,(1d0,0d0),pk(:,ik),na)
        enddo
      endif
      call streamed_tick(state,3,started)
      call pair_forward(state%fft,pk,offset,info%icomm_ko,density)
      call streamed_tick(state,4,started)
      if(stage==1.and..not.combine_midpoint)then
        do ik=1,info%numk
          call zgemm('N','C',na,ncol,no,(1d0,0d0),state%incoming(:,:,ik),na, &
            state%incoming(column:column+ncol-1,:,ik),ncol,(0d0,0d0),pk(:,ik),na)
        enddo
        call streamed_tick(state,3,started)
        block
          complex(8) :: incoming_offset(nk)
          incoming_offset=exp(cmplx(0d0,matmul(transpose(state%translation), &
            state%k(:,1)+state%incoming_ac),8))
          call pair_forward(state%fft,pk,incoming_offset,info%icomm_ko,kernel)
        end block
        density=.5d0*(density+kernel)
      endif
      call streamed_tick(state,4,started)
      code=0
      do l=1,nk
        if(count==0)cycle
        pos=state%data_start+8_8*(int(na,8)*na*(l-1)+int(column-1,8)*na+first-1)
        read(state%unit,pos=pos,iostat=code)w(:,l)
        if(code/=0)exit
      enddo
      if(code/=0)then
        code=1 ! IOSTAT may be negative (EOF); collective rejection needs a positive flag.
      else
        if(.not.screen_finite(w))code=1
      endif
      call comm_get_max(code,info%icomm_ko)
      if(code/=0)return
      call streamed_tick(state,5,started)
      do l=1,nk
        z=0d0
        if(state%expanded_gauge)then
          if(stage==2)then
            call peierls_grid_batch(state%gauge,offsets,l,phases,multiplicities,gradients)
          else
            call peierls_grid_batch(state%gauge,offsets,l,phases,multiplicities)
          endif
        else
          do pair=1,count
            if(stage==2)then
              call peierls_grid_phase(state%geometry,state%scalar_gauge,ac,(column-1)*na+first+pair-1,l, &
                phases(pair),multiplicities(pair),gradients(:,pair))
            else
              call peierls_grid_phase(state%geometry,state%scalar_gauge,ac,(column-1)*na+first+pair-1,l, &
                phases(pair),multiplicities(pair))
            endif
          enddo
        endif
        do pair=1,count
          phase=phases(pair);multiplicity=multiplicities(pair)
          if(stage==2)df=gradients(:,pair)
          gamma=density(pair,l);base=reference(pair,l);delta=gamma-base*phase
          coefficient=scale*w(pair,l);kernel(pair,l)=-coefficient*delta
          if(stage==2)then
            lattice_current=lattice_current+2*coefficient*real(base*df*conjg(gamma),8)
            energy=energy+real(conjg(delta)*kernel(pair,l),8)
            z=z+kernel(pair,l)*conjg(gamma)
          endif
          if(multiplicity>1)then
            attenuation=max(attenuation,max(0d0,1d0-abs(phase)))
            if(stage==2)energy=energy+coefficient*(abs(base*phase)**2-abs(base)**2)
          endif
        enddo
        if(stage==2)lattice_current=lattice_current-2*aimag(z)*state%translation(:,l)
      enddo
      call streamed_tick(state,6,started)
      call pair_backward(state%fft,kernel,offset,info%icomm_ko,act)
      call streamed_tick(state,7,started)
      do ik=1,info%numk
        sigma(:,column:column+ncol-1,ik)=reshape(act(:,ik),[na,ncol])
      enddo
      deallocate(pk,reference,density,kernel,act,w,phases,gradients,offsets,multiplicities)
      call streamed_tick(state,8,started)
    enddo
    do ik=1,info%numk
      sigma(:,:,ik)=.5d0*(sigma(:,:,ik)+conjg(transpose(sigma(:,:,ik))))
    enddo
    call streamed_tick(state,9,started)
    status=0
  end subroutine
  real(8) function streamed_clock()
    implicit none
    integer(8) :: count,rate
    call system_clock(count,rate)
    streamed_clock=real(count,8)/real(max(rate,1_8),8)
  end function

  subroutine streamed_tick(state,slot,started)
    implicit none
    type(s_hsex_streamed),intent(inout) :: state
    integer,intent(in) :: slot
    real(8),intent(inout) :: started
    real(8) :: now
    now=streamed_clock()
    state%seconds(slot)=state%seconds(slot)+now-started
    started=now
  end subroutine

  subroutine streamed_report(state,info)
    use structures, only: s_parallel_info
    use communication, only: comm_get_max,comm_is_root
    implicit none
    type(s_hsex_streamed),intent(in) :: state
    type(s_parallel_info),intent(in) :: info
    real(8) :: seconds(9)
    call comm_get_max(state%seconds,seconds,9,info%icomm_ko)
    if(comm_is_root(info%id_ko))then
      write(*,'(a,9f12.4)')'HSEX_STREAMED_SECONDS prepare/alloc/outer/forward/W_read/gauge/backward/store/hermitian: ',seconds
      write(*,'(a,4i10)')'HSEX_STREAMED_STAGES 0/1/2/3: ',state%calls
      write(*,'(a,i0)')'HSEX_STREAMED_COMBINED_MIDPOINTS ',state%combined_midpoints
      write(*,'(a,l1,a,i0)')'HSEX_STREAMED_GAUGE_EXPANDED ',state%expanded_gauge,' budget_bytes=',state%gauge_budget
    endif
  end subroutine
end module
