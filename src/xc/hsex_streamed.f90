! Frozen-W exchange assembly in bounded pair tiles. Grid orbitals stay uncompressed.
module hsex_streamed
  use hsex_k_fft, only: s_hsex_fft
  use hsex_peierls_grid, only: s_peierls_grid
  implicit none
  private
  public :: s_hsex_streamed,streamed_init,streamed_build
  type :: s_hsex_streamed
    private
    type(s_hsex_fft) :: fft
    type(s_peierls_grid) :: geometry
    integer :: unit=0,na=0,nk=0,columns=0,fft_rows=0,first=0,count=0,mesh(3)=0
    integer(8) :: data_start=0
    real(8),allocatable :: cell(:,:),k(:,:),translation(:,:)
    complex(8),allocatable :: reference(:,:,:),incoming(:,:,:)
    real(8) :: incoming_ac(3)=0d0
    logical :: initialized=.false.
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
    use hsex_peierls_grid, only: s_peierls_grid_table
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
    type(s_peierls_grid_table) :: table
    complex(8),allocatable :: pk(:,:),reference(:,:),density(:,:),kernel(:,:),act(:,:),offset(:)
    real(8),allocatable :: w(:,:)
    complex(8) :: phase,df(3),gamma,base,delta,z
    real(8) :: coefficient
    integer :: column,ncol,rows,ik,l,pair,global_pair,multiplicity,first,count,code,no,na,nk
    integer(8) :: pos
    status=1;lattice_current=0d0;energy=0d0;attenuation=0d0;sigma=0d0
    na=state%na;nk=state%nk;no=size(p,2)
    if(any(shape(p)/=[na,no,info%numk]).or.any(shape(sigma)/=[na,na,info%numk]))return
    if(stage<0.or.stage>3)return
    if(stage==3)then
      state%reference=p;state%incoming=p;state%initialized=.true.;status=0;return
    endif
    if(.not.state%initialized)return
    if(stage==0.or.stage==2)then
      state%incoming=p;state%incoming_ac=ac
    endif
    call peierls_grid_prepare(state%geometry,ac,table,code)
    call comm_get_max(code,info%icomm_ko)
    if(code/=0)return
    allocate(offset(nk))
    offset=exp(cmplx(0d0,matmul(transpose(state%translation),state%k(:,1)+ac),8))
    do column=1,na,state%columns
      ncol=min(state%columns,na-column+1);rows=na*ncol
      if(rows/=state%fft_rows)then
        call pair_fft_init(state%fft,rows,state%mesh,state%cell,state%k,info,first,count)
        state%first=first;state%count=count;state%fft_rows=rows
      endif
      first=state%first;count=state%count
      allocate(pk(rows,info%numk),reference(count,nk),density(count,nk),kernel(count,nk), &
        act(rows,info%numk),w(count,nk),stat=code)
      call comm_get_max(code,info%icomm_ko)
      if(code/=0)return
      do ik=1,info%numk
        call zgemm('N','C',na,ncol,no,(1d0,0d0),state%reference(:,:,ik),na, &
          state%reference(column:column+ncol-1,:,ik),ncol,(0d0,0d0),pk(:,ik),na)
      enddo
      ! The reference was constructed at A=0; its transform must use the A=0 offset.
      block
        complex(8) :: reference_offset(nk)
        reference_offset=exp(cmplx(0d0,matmul(transpose(state%translation),state%k(:,1)),8))
        call pair_forward(state%fft,pk,reference_offset,info%icomm_ko,reference)
      end block
      do ik=1,info%numk
        call zgemm('N','C',na,ncol,no,(1d0,0d0),p(:,:,ik),na,p(column:column+ncol-1,:,ik),ncol,(0d0,0d0),pk(:,ik),na)
      enddo
      call pair_forward(state%fft,pk,offset,info%icomm_ko,density)
      if(stage==1)then
        do ik=1,info%numk
          call zgemm('N','C',na,ncol,no,(1d0,0d0),state%incoming(:,:,ik),na, &
            state%incoming(column:column+ncol-1,:,ik),ncol,(0d0,0d0),pk(:,ik),na)
        enddo
        block
          complex(8) :: incoming_offset(nk)
          incoming_offset=exp(cmplx(0d0,matmul(transpose(state%translation), &
            state%k(:,1)+state%incoming_ac),8))
          call pair_forward(state%fft,pk,incoming_offset,info%icomm_ko,kernel)
        end block
        density=.5d0*(density+kernel)
      endif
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
      do l=1,nk
        z=0d0
        do pair=1,count
          global_pair=(column-1)*na+first+pair-1
          if(stage==2)then
            call peierls_grid_phase(state%geometry,table,ac,global_pair,l,phase,multiplicity,df)
          else
            call peierls_grid_phase(state%geometry,table,ac,global_pair,l,phase,multiplicity)
          endif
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
      call pair_backward(state%fft,kernel,offset,info%icomm_ko,act)
      do ik=1,info%numk
        sigma(:,column:column+ncol-1,ik)=reshape(act(:,ik),[na,ncol])
      enddo
      deallocate(pk,reference,density,kernel,act,w)
    enddo
    do ik=1,info%numk
      sigma(:,:,ik)=.5d0*(sigma(:,:,ik)+conjg(transpose(sigma(:,:,ik))))
    enddo
    status=0
  end subroutine
end module
