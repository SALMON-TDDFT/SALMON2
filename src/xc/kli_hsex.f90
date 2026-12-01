#include "config.h"
! Static microscopic W, projected onto disjoint normalized real-space boxes.
! Only the exchange action is projected. SALMON propagates full grid orbitals.
module kli_hsex
  use hsex_frozen_full, only: s_frozen_window_cache
  use hsex_streamed, only: s_hsex_streamed
  use hsex_peierls, only: s_peierls_images,s_peierls_table
  implicit none
  private
  public :: hsex_init,hsex_stage,hsex_add,hsex_current,hsex_xc_energy,hsex_induced_energy
  public :: hsex_snapshot,hsex_replace_w,hsex_current_decomposed,hsex_update_internal,hsex_checkpoint,hsex_restore
  public :: hsex_gauge_report
  public :: hsex_add_propagation
  public :: hsex_update_frozen
  public :: hsex_probe_coherent
  ! Deliberately shared Hamiltonian framework state for the active SALMON system.
  ! Initialization, propagation, current evaluation and checkpoint hooks share
  ! this private state; callers access it only through the public procedures.
  type(s_frozen_window_cache) :: active_window
  type(s_hsex_streamed) :: streamed
  logical :: streamed_enabled=.false.
  type(s_peierls_images) :: gauge_images
  type(s_peierls_table) :: gauge_table,gauge_zero
  real(8),allocatable :: w_reference(:,:),coh_potential(:)
  logical :: cohsex_enabled=.false.
  real(8),allocatable :: base_vref(:)
  real(8) :: base_eref
  integer :: pair_start
  real(8),allocatable :: translation(:,:),w(:,:),position(:,:),local_xyz(:,:),vec_k(:,:),current(:)
  complex(8),allocatable :: reference(:,:),incoming(:,:),sigma(:,:,:),projector(:,:),offset(:),exchange_kernel(:,:)
  integer,allocatable :: box(:)
  integer :: na,ng,nk
  real(8) :: xc0,exchange_energy=0d0,projector_ac(3),endpoint_ac(3)
  real(8) :: gauge_max_attenuation=0d0
  logical :: have_projector=.false.,have_endpoint=.false.
  ! ACE screened exchange used only by the Taylor propagation path. Full -W*gamma
  ! (negative semidefinite) and reference (positive semidefinite) parts have
  ! separate Cholesky factors; the exact box operator remains for all other uses.
  logical :: ace_enabled=.false.,ace_ready=.false.,have_incoming_orbitals=.false.
  integer :: ace_fallbacks=0
  real(8) :: ace_hvol=0d0
  complex(8),allocatable :: ace_full(:,:,:),ace_ref(:,:,:),incoming_orbitals(:,:,:)
  ! Box action of the gauged reference kernel -s W gamma_ref(A). It depends only on
  ! W, the reference and A, so it is reused while A is unchanged (e.g. after a pulse).
  complex(8),allocatable :: ace_ref_sigma(:,:,:)
  real(8) :: ace_ref_ac(3)=0d0
  logical :: ace_ref_valid=.false.
  integer :: ace_ref_builds=0
  ! Wall-clock accounting printed by hsex_gauge_report('final'):
  ! 1 stage forward, 2 stage kernel, 3 stage backward, 4 ACE build, 5 Taylor action, 6 box action,
  ! 7 ACE reference rebuild (part of 4), 8 ACE factors (part of 4).
  real(8) :: hsex_seconds(8)=0d0
  integer :: hsex_calls(8)=0,stage_calls(0:3)=0,stage_skips=0
  interface
    subroutine zgemm(transa,transb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
      implicit none
      character(1),intent(in) :: transa,transb
      integer,intent(in) :: m,n,k,lda,ldb,ldc
      complex(8),intent(in) :: alpha,beta,a(lda,*),b(ldb,*)
      complex(8),intent(inout) :: c(ldc,*)
    end subroutine
  end interface
contains
  subroutine refresh_coh(info)
    use structures, only: s_parallel_info
    use communication, only: comm_summation,comm_is_root
    use hsex_cohsex, only: cohsex_diagonal
    use salmon_global, only: hsex_w_scale
    implicit none
    type(s_parallel_info),intent(in) :: info
    real(8),allocatable :: local(:)
    integer :: status
    allocate(local(ng),stat=status)
    if(status/=0)call buffer_failure('Delta COHSEX diagonal allocation failed')
    ! R=0 is column 1; W already includes the normalized inverse q transform.
    call cohsex_diagonal(w(:,1),w_reference(:,1),pair_start,ng,hsex_w_scale,local,status)
    if(status/=0)call buffer_failure('Invalid Delta COHSEX diagonal')
    call comm_summation(local,coh_potential,ng,info%icomm_ko)
    if(comm_is_root(info%id_ko))write(*,'(a,2es24.16)')'HSEX_COH_RANGE ', &
      minval(coh_potential),maxval(coh_potential)
  end subroutine refresh_coh

  subroutine buffer_failure(message)
    use, intrinsic :: iso_fortran_env, only: error_unit
#ifdef USE_MPI
    use mpi, only: MPI_Abort,MPI_COMM_WORLD
#endif
    implicit none
    character(*),intent(in) :: message
#ifdef USE_MPI
    integer :: ierr
#endif
    ! Hamiltonian callbacks may run on only one owner: never add a collective
    ! to their successful path. Abort the job on an unrecoverable allocation.
    write(error_unit,'(a)')message
    flush(error_unit)
#ifdef USE_MPI
    call MPI_Abort(MPI_COMM_WORLD,1,ierr)
#endif
    error stop 'HSEX buffer allocation failed'
  end subroutine
  integer function hsex_k_threads(count)
!$  use omp_lib, only: omp_get_max_threads
    implicit none
    integer,intent(in) :: count
    hsex_k_threads=1
!$  hsex_k_threads=max(1,min(count,omp_get_max_threads()))
  end function hsex_k_threads

  logical function hsex_parallel_blas()
#ifdef HAVE_EXX_OPENBLAS_THREADS
    use iso_c_binding, only: c_int
#endif
    implicit none
#ifdef HAVE_EXX_OPENBLAS_THREADS
    interface
      function get_parallel() bind(C,name='openblas_get_parallel') result(mode)
        import c_int
        implicit none
        integer(c_int) :: mode
      end function
    end interface
    ! A sequential OpenBLAS build may lack concurrent-call locking.
    hsex_parallel_blas=get_parallel()/=0
#ifdef HAVE_HSEX_APPLE_GNU
    ! The observed shutdown failure is inside this OpenMP OpenBLAS backend.
    ! Keep calls on the parent thread; MPI and independent FFT OMP remain active.
    if(get_parallel()==2)hsex_parallel_blas=.false.
#endif
#else
    hsex_parallel_blas=.true.
#endif
  end function hsex_parallel_blas

  subroutine hsex_init(sys,mg,info,orb,exc,exchange,tbxc,restarting)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital,s_scalar
    use hsex_k_fft, only: hsex_fft_init
    use hsex_peierls, only: peierls_build,peierls_prepare
    use hsex_frozen_full, only: frozen_window_reset
    use kli_scf, only: kli_check_reference
    use salmon_global, only: num_kgrid,cval,hsex_w_scale,hsex_screening_w,yn_hsex_cohsex,hsex_sex_mode, &
      hsex_rt_pair_columns
    use communication, only: comm_is_root,comm_get_max
    use hsex_streamed, only: streamed_init
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    type(s_dft_system),intent(in)::sys
    type(s_rgrid),intent(in)::mg
    type(s_parallel_info),intent(in)::info
    type(s_orbital),intent(in)::orb
    real(8),intent(in)::exc
    logical,intent(in)::exchange
    type(s_scalar),optional,intent(in)::tbxc
    logical,optional,intent(in)::restarting
    logical :: restart_state
    integer::u,dims(9),source_dims(9),b,n(3),g,j,index3(3),l(3),ik,i,first_pair,nlocal
    integer(8) :: data_start
    character(4)::magic
    character(256) :: stream_path
    real(8)::cell(3,3),k(3,sys%nk),ions(3,sys%nion),e
    real(8),allocatable::v(:),centre(:,:)
    call frozen_window_reset(active_window)
    xc0=exc
    restart_state=.false.
    if(present(restarting))restart_state=restarting
    if(.not.exchange)return
    if(.not.ieee_is_finite(hsex_w_scale))error stop 'nonfinite HSEX W scale'
    if(hsex_w_scale<0d0.or.hsex_w_scale>1d0)error stop 'HSEX W scale must lie between zero and one'
    if(comm_is_root(info%id_ko))write(*,'(a,es24.16)')'HSEX_W_SCALE ',hsex_w_scale
    n=mg%ie-mg%is+1;ng=product(n);nk=sys%nk
    open(newunit=u,file='hsex-w.bin',access='stream',form='unformatted',status='old',action='read')
    read(u)magic,dims
    b=dims(7)
    if(magic/=merge('HXT1','HXR1',present(tbxc)).or.any(dims(1:3)/=n).or.any(dims(4:6)/=num_kgrid).or.product(num_kgrid)/=nk.or. &
       dims(8)/=sys%no.or.dims(9)/=sys%nion.or.b<1.or.b>minval(n))error stop 'incompatible HSEX screening grid'
    if(any(mod(n,b)/=0))error stop 'HSEX boxes must divide real-space grid'
    na=b**3
    cohsex_enabled=yn_hsex_cohsex=='y'
    if(cohsex_enabled)then
      if(any(n/=b))error stop 'Delta COHSEX requires one box per real-space grid point'
      if(comm_is_root(info%id_ko))write(*,'(a)')'HSEX_DELTA_COHSEX point-grid diagonal; one-spin SEX'
    endif
    allocate(v(ng),translation(3,nk),local_xyz(ng,3),position(3,na),centre(3,na),box(ng))
    read(u)cell,k,ions,v,e,translation
    inquire(unit=u,pos=data_start)
    if(any(cell/=sys%primitive_a).or.any(k/=sys%vec_k(:,:nk)).or.any(ions/=sys%Rion))error stop 'HSEX crystal mismatch'
    if(present(tbxc))then
      if(.not.restart_state)then
        if(e/=cval.or..not.(maxval(abs(v-reshape(tbxc%f,[ng])))<1d-5))error stop 'W mismatch with TB-mBJ GS potential'
      endif
    else
      call kli_check_reference(v,e)
    endif
    base_vref=v;base_eref=e
    if(hsex_screening_w/='none')then
      if(.not.present(tbxc))error stop 'independent LDA W requires a TB-mBJ reference'
      close(u)
      open(newunit=u,file=trim(hsex_screening_w),access='stream',form='unformatted',status='old',action='read')
      read(u)magic,source_dims
      if(magic/='HXL1'.or.any(source_dims/=dims))error stop 'incompatible independent LDA screening grid'
      read(u)cell,k,ions,v,e,translation
      inquire(unit=u,pos=data_start)
      if(any(cell/=sys%primitive_a).or.any(k/=sys%vec_k(:,:nk)).or.any(ions/=sys%Rion)) &
        error stop 'independent LDA screening crystal mismatch'
      do i=1,ng
        if(.not.ieee_is_finite(v(i)))error stop 'nonfinite LDA generating potential'
      enddo
      if(.not.ieee_is_finite(e))error stop 'nonfinite LDA generating metadata'
      do ik=1,nk
        do i=1,3
          if(.not.ieee_is_finite(translation(i,ik)))error stop 'nonfinite LDA translation'
        enddo
      enddo
      if(comm_is_root(info%id_ko))then
        write(*,'(a,a)')'HSEX_INDEPENDENT_LDA_W ',trim(hsex_screening_w)
        write(*,'(a,2es24.16)')'HSEX_LDA_GENERATING_V_RANGE ',minval(v),maxval(v)
      endif
    endif
    streamed_enabled=hsex_rt_pair_columns>0
    if(streamed_enabled)then
      if(restart_state)error stop 'Streamed HSEX restart not yet supported'
      stream_path='hsex-w.bin'
      if(hsex_screening_w/='none')stream_path=hsex_screening_w
      close(u)
      do ik=1,nk
        l=[mod(ik-1,dims(4)),mod((ik-1)/dims(4),dims(5)),(ik-1)/(dims(4)*dims(5))]
        where(2*l>=dims(4:6))l=l-dims(4:6)
        if(maxval(abs(translation(:,ik)-matmul(cell,real(l,8))))>1d-9)error stop 'invalid HSEX translation order'
      enddo
      centre=0d0
      do g=1,ng
        index3=[mod(g-1,n(1)),mod((g-1)/n(1),n(2)),(g-1)/(n(1)*n(2))]
        l=index3/(n/b);j=1+l(1)+b*(l(2)+b*l(3))
        box(g)=j;local_xyz(g,:)=matmul(cell,real(index3,8)/n)
        centre(:,j)=centre(:,j)+local_xyz(g,:)
      enddo
      position=centre/(ng/na)
      do g=1,ng
        local_xyz(g,:)=local_xyz(g,:)-position(:,box(g))
      enddo
      vec_k=k
      allocate(sigma(na,na,info%ik_s:info%ik_e),projector(ng,info%ik_s:info%ik_e),current(3),stat=i)
      if(i/=0)call buffer_failure('Streamed HSEX operator allocation failed')
      current=0d0;ace_enabled=.false.
      call streamed_init(streamed,trim(stream_path),data_start,b,dims(4:6),hsex_rt_pair_columns, &
        cell,k,translation,info,i)
      call comm_get_max(i,info%icomm_ko)
      if(i/=0)call buffer_failure('Streamed HSEX initialization failed')
      if(comm_is_root(info%id_ko))write(*,'(a,i0)')'HSEX_STREAMED_PAIR_COLUMNS ',hsex_rt_pair_columns
      call hsex_stage(sys,mg,info,orb,[0d0,0d0,0d0],3)
      return
    endif
    call hsex_fft_init(na*na,dims(4:6),cell,k,info,first_pair,nlocal)
    do ik=1,nk
      l=[mod(ik-1,dims(4)),mod((ik-1)/dims(4),dims(5)),(ik-1)/(dims(4)*dims(5))]
      where(2*l>=dims(4:6))l=l-dims(4:6)
      if(maxval(abs(translation(:,ik)-matmul(cell,real(l,8))))>1d-9)error stop 'invalid HSEX translation order'
    enddo
    pair_start=first_pair
    allocate(w(nlocal,nk))
    do ik=1,nk
      if(nlocal>0)read(u,pos=data_start+8_8*(int(na,8)*na*(ik-1)+first_pair-1))w(:,ik)
      do i=1,nlocal
        if(.not.ieee_is_finite(w(i,ik)))error stop 'nonfinite W'
      enddo
    enddo
    close(u)
    if(cohsex_enabled)then
      allocate(w_reference(size(w,1),nk),coh_potential(ng),stat=i)
      if(i/=0)call buffer_failure('Delta COHSEX reference allocation failed')
      w_reference=w;coh_potential=0d0
    endif
    centre=0
    do g=1,ng
      index3=[mod(g-1,n(1)),mod((g-1)/n(1),n(2)),(g-1)/(n(1)*n(2))]
      l=index3/(n/b);j=1+l(1)+b*(l(2)+b*l(3))
      box(g)=j;local_xyz(g,:)=matmul(cell,real(index3,8)/n)
      centre(:,j)=centre(:,j)+local_xyz(g,:)
    enddo
    position=centre/(ng/na)
    do g=1,ng
      local_xyz(g,:)=local_xyz(g,:)-position(:,box(g))
    enddo
    call peierls_build(sys%primitive_a,num_kgrid,position,translation,pair_start,nlocal,gauge_images,i)
    if(i/=0)call buffer_failure('HSEX periodic image construction failed')
    call peierls_prepare(gauge_images,[0d0,0d0,0d0],gauge_zero,i)
    if(i/=0)call buffer_failure('HSEX zero-field gauge preparation failed')
    allocate(reference(nlocal,nk),incoming(nlocal,nk),exchange_kernel(nlocal,nk),offset(nk), &
             sigma(na,na,info%ik_s:info%ik_e),projector(ng,info%ik_s:info%ik_e),current(3))
    vec_k=k
    reference=0;gauge_max_attenuation=0d0
    ace_enabled=hsex_sex_mode=='ace';ace_ready=.false.;have_incoming_orbitals=.false.;ace_fallbacks=0
    ace_ref_valid=.false.;ace_ref_builds=0
    ace_hvol=sys%hvol
    if(ace_enabled)then
      allocate(ace_full(ng,sys%no,info%ik_s:info%ik_e),ace_ref(ng,sys%no,info%ik_s:info%ik_e), &
        incoming_orbitals(ng,sys%no,info%ik_s:info%ik_e),stat=i)
      if(i/=0)call buffer_failure('HSEX ACE factor allocation failed')
      ace_full=0d0;ace_ref=0d0;incoming_orbitals=0d0
      if(comm_is_root(info%id_ko))write(*,'(a)')'HSEX_SEX_MODE ace: Taylor action -XX^H+YY^H; exact box elsewhere'
    endif
    call hsex_stage(sys,mg,info,orb,[0d0,0d0,0d0],3)
    call hsex_gauge_report(info,'initial')
  end subroutine

  subroutine hsex_stage_streamed(sys,mg,info,orb,ac,stage)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital
    use communication, only: comm_summation,comm_get_max
    use salmon_global, only: hsex_w_scale
    use hsex_streamed, only: streamed_build
    implicit none
    type(s_dft_system),intent(in) :: sys
    type(s_rgrid),intent(in) :: mg
    type(s_parallel_info),intent(in) :: info
    type(s_orbital),intent(in) :: orb
    real(8),intent(in) :: ac(3)
    integer,intent(in) :: stage
    complex(8),allocatable :: projected(:,:,:),x(:,:),p(:,:),hp(:,:)
    complex(8) :: z
    real(8) :: kac(3),lattice(3),energy,attenuation,local(4),total(4),volume,started
    integer :: ik,slot,g,status
    started=hsex_clock()
    allocate(projected(na,sys%no,info%numk),x(ng,sys%no),p(na,sys%no),hp(na,sys%no),stat=status)
    call comm_get_max(status,info%icomm_ko)
    if(status/=0)call buffer_failure('Streamed HSEX projection allocation failed')
    do ik=info%ik_s,info%ik_e
      slot=ik-info%ik_s+1;kac=vec_k(:,ik)+ac
      do g=1,ng
        projector(g,ik)=sqrt(sys%hvol/(ng/na))* &
          exp(cmplx(0d0,dot_product(local_xyz(g,:)+position(:,box(g)),kac),8))
      enddo
      x=reshape(orb%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1),[ng,sys%no])
      call project_grid(x,projector(:,ik),p);projected(:,:,slot)=p
    enddo
    projector_ac=ac;have_projector=.true.
    call streamed_build(streamed,projected,ac,stage,hsex_w_scale,info,sigma,lattice,energy,attenuation,status)
    call comm_get_max(status,info%icomm_ko)
    if(status/=0)call buffer_failure('Streamed HSEX pair assembly failed')
    gauge_max_attenuation=max(gauge_max_attenuation,attenuation)
    call hsex_tick(1,started)
    stage_calls(stage)=stage_calls(stage)+1
    if(stage/=2)return
    volume=ng*sys%hvol;local(1:3)=lattice/volume;local(4)=energy
    do ik=info%ik_s,info%ik_e
      slot=ik-info%ik_s+1
      call zgemm('N','N',na,sys%no,na,(1d0,0d0),sigma(:,:,ik),na,projected(:,:,slot),na,(0d0,0d0),hp,na)
      x=reshape(orb%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1),[ng,sys%no])
      do g=1,ng
        z=sum(conjg(x(g,:)*projector(g,ik))*hp(box(g),:))
        local(1:3)=local(1:3)+4*aimag(z)*(local_xyz(g,:)+position(:,box(g)))/(nk*volume)
      enddo
    enddo
    call comm_summation(local,total,4,info%icomm_ko)
    current=total(1:3);exchange_energy=total(4)
    have_endpoint=.true.;endpoint_ac=ac
  end subroutine hsex_stage_streamed

  subroutine project_grid(x,f,p)
    implicit none
    complex(8),intent(in)::x(:,:),f(:)
    complex(8),intent(out)::p(:,:)
    integer::j,g
    p=0
    do j=1,size(x,2)
      do g=1,ng
        p(box(g),j)=p(box(g),j)+f(g)*x(g,j)
      enddo
    enddo
  end subroutine

  subroutine hsex_stage(sys,mg,info,orb,ac,stage)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital
    use hsex_cohsex, only: cohsex_kernel
    use hsex_peierls, only: peierls_prepare,peierls_phase
    use hsex_k_fft, only: hsex_forward,hsex_backward
    use communication, only: comm_summation
    use exx_blas_threads, only: exx_blas_thread_control
    use salmon_global, only: hsex_w_scale
    implicit none
    type(s_dft_system),intent(in)::sys
    type(s_rgrid),intent(in)::mg
    type(s_parallel_info),intent(in)::info
    type(s_orbital),intent(in)::orb
    real(8),intent(in)::ac(3)
    integer,intent(in)::stage ! 0 incoming, 1 predictor, 2 endpoint, 3 reference
    integer::ik,ib,l,axis,g,first,last,blas_parent(3),blas_worker(3),alloc_error,worker_error
    complex(8)::z,f,df(3)
    complex(8),allocatable :: gauged_reference(:,:)
    integer(8) :: gauge_index
    integer :: pair,multiplicity
    real(8) :: coefficient,gauge_energy,gauge_current(3)
    complex(8),allocatable :: p(:,:),hp(:,:),d(:,:)
    complex(8),allocatable::x(:,:),pk(:,:),density(:,:),act(:,:),projected(:,:,:)
    complex(8),allocatable :: act_full(:,:),sigma_full(:,:),ace_p(:,:)
    integer :: ace_status
    real(8)::kac(3),vol,reduced(4),local(4),sex_energy,clock
    logical::update_phase
    if(stage==0.and.have_endpoint)then
      if(all(ac==endpoint_ac))then
        stage_skips=stage_skips+1
        return ! endpoint stored its density and operator for the next predictor
      endif
    endif
    if(streamed_enabled)then
      call hsex_stage_streamed(sys,mg,info,orb,ac,stage)
      return
    endif
    stage_calls(stage)=stage_calls(stage)+1
    update_phase=.not.have_projector
    if(have_projector)update_phase=any(ac/=projector_ac)
    first=info%ik_s;last=info%ik_e
    allocate(pk(na*na,first:last),projected(na,sys%no,first:last),stat=alloc_error)
    if(alloc_error/=0)call buffer_failure('HSEX stage shared buffer allocation failed')
    if(update_phase)then
      call peierls_prepare(gauge_images,ac,gauge_table,alloc_error)
      if(alloc_error/=0)call buffer_failure('HSEX gauge preparation failed')
    endif
    if(update_phase)offset=exp(cmplx(0d0,matmul(transpose(translation),vec_k(:,1)+ac),8))
    blas_parent=0
#ifdef HAVE_EXX_OPENBLAS_THREADS
    call exx_blas_thread_control(1,blas_parent)
#endif
    alloc_error=0
    !$omp parallel if(hsex_parallel_blas()) num_threads(hsex_k_threads(info%numk)) &
    !$omp& default(shared) private(ik,kac,g,x,p,d,blas_worker,worker_error) reduction(max:alloc_error)
    blas_worker=0
    call exx_blas_thread_control(1,blas_worker)
    allocate(x(ng,sys%no),p(na,sys%no),d(na,na),stat=worker_error)
    if(worker_error/=0)alloc_error=1
    !$omp do schedule(static)
    do ik=first,last
      if(worker_error/=0)cycle
      if(update_phase)then
        kac=vec_k(:,ik)+ac
        do g=1,ng
          projector(g,ik)=sqrt(sys%hvol/(ng/na))*exp(cmplx(0d0,dot_product(local_xyz(g,:)+position(:,box(g)),kac),8))
        enddo
      endif
      x=reshape(orb%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1),[ng,sys%no])
      call project_grid(x,projector(:,ik),p)
      projected(:,:,ik)=p
      if(ace_enabled.and.stage/=1)incoming_orbitals(:,:,ik)=x
      call zgemm('N','C',na,na,sys%no,(1d0,0d0),p,na,p,na,(0d0,0d0),d,na)
      pk(:,ik)=reshape(d,[na*na])
    enddo
    !$omp end do
    if(allocated(x))deallocate(x)
    if(allocated(p))deallocate(p)
    if(allocated(d))deallocate(d)
    call exx_blas_thread_control(0,blas_worker)
    !$omp end parallel
    call exx_blas_thread_control(0,blas_parent)
    if(alloc_error/=0)call buffer_failure('HSEX worker buffer allocation failed')
    projector_ac=ac
    have_projector=.true.
    if(ace_enabled.and.stage/=1)have_incoming_orbitals=.true.
    allocate(density(size(w,1),nk),gauged_reference(size(w,1),nk),act(na*na,first:last))
    clock=hsex_clock()
    call hsex_forward(pk,offset,info%icomm_ko,density)
    call hsex_tick(1,clock)
    if(stage==3)then
      reference=density;ace_ref_valid=.false.
    endif
    if(stage==0.or.stage==2)incoming=density
    if(stage==2)then
      endpoint_ac=ac
      have_endpoint=.true.
    endif
    if(stage==1)density=.5d0*(incoming+density)
    gauge_energy=0d0;gauge_current=0d0
    do l=1,nk
      do pair=1,size(w,1)
        gauge_index=int(l-1,8)*size(w,1)+pair
        ! Only the endpoint needs the A derivative (current); other stages need the phase.
        if(stage==2)then
          call peierls_phase(gauge_images,gauge_table,gauge_index,f,multiplicity,df)
        else
          call peierls_phase(gauge_images,gauge_table,gauge_index,f,multiplicity)
        endif
        gauged_reference(pair,l)=reference(pair,l)*f
        coefficient=hsex_w_scale*w(pair,l)
        if(cohsex_enabled)coefficient=hsex_w_scale*w_reference(pair,l)
        if(stage==2)gauge_current=gauge_current+2*coefficient*real(reference(pair,l)*df*conjg(density(pair,l)),8)
        if(multiplicity==1)cycle ! unit modulus: no attenuation and no energy correction
        gauge_max_attenuation=max(gauge_max_attenuation,max(0d0,1d0-abs(f)))
        ! Keep the reference energy constant when boundary-image averages are not unit modulus.
        gauge_energy=gauge_energy+coefficient*(abs(gauged_reference(pair,l))**2-abs(reference(pair,l))**2)
      enddo
    enddo
    density=density-gauged_reference
    ! Spin degeneracy 2 cancels 1/2 in the energy. Action uses one spin projector.
    if(cohsex_enabled)then
      call cohsex_kernel(w,w_reference,density,gauged_reference,hsex_w_scale,exchange_kernel,sex_energy)
    else
      exchange_kernel=-hsex_w_scale*w*density
      sex_energy=sum(real(conjg(density)*exchange_kernel,8))
    endif
    call hsex_tick(2,clock)
    call hsex_backward(exchange_kernel,offset,info%icomm_ko,act)
    call hsex_tick(3,clock)
    allocate(d(na,na),stat=alloc_error)
    if(alloc_error/=0)call buffer_failure('HSEX sigma buffer allocation failed')
    do ik=first,last
      d=reshape(act(:,ik),[na,na])
      sigma(:,:,ik)=.5d0*(d+conjg(transpose(d)))
    enddo
    if(ace_enabled)then
      clock=hsex_clock()
      call build_ace()
      call hsex_tick(4,clock)
    endif
    if(stage/=2)return
    vol=ng*sys%hvol
    local=0d0
    local(1:3)=gauge_current/vol
    local(4)=sex_energy+gauge_energy
    ! Differentiate the lattice phase in R space. The k sum is precisely
    ! conjg(density+gauged_reference), already available on this pair owner.
    do l=1,nk
      z=sum(exchange_kernel(:,l)*conjg(density(:,l)+gauged_reference(:,l)))
      local(1:3)=local(1:3)-2*aimag(z)*translation(:,l)/vol
    enddo
    blas_parent=0
#ifdef HAVE_EXX_OPENBLAS_THREADS
    call exx_blas_thread_control(1,blas_parent)
#endif
    alloc_error=0
    !$omp parallel if(hsex_parallel_blas()) num_threads(hsex_k_threads(info%numk)) &
    !$omp& default(shared) private(ik,hp,x,g,z,blas_worker,worker_error) reduction(max:alloc_error) reduction(+:local)
    blas_worker=0
    call exx_blas_thread_control(1,blas_worker)
    allocate(x(ng,sys%no),hp(na,sys%no),stat=worker_error)
    if(worker_error/=0)alloc_error=1
    !$omp do schedule(static)
    do ik=first,last
      if(worker_error/=0)cycle
      call zgemm('N','N',na,sys%no,na,(1d0,0d0),sigma(:,:,ik),na, &
        projected(:,:,ik),na,(0d0,0d0),hp,na)
      x=reshape(orb%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1),[ng,sys%no])
      if(cohsex_enabled)then
        do g=1,ng
          local(4)=local(4)+2*sys%hvol*coh_potential(g)*sum(abs(x(g,:))**2)/nk
        enddo
      endif
      do g=1,ng
        z=sum(conjg(x(g,:)*projector(g,ik))*hp(box(g),:))
        local(1:3)=local(1:3)+4*aimag(z)*(local_xyz(g,:)+position(:,box(g)))/(nk*vol)
      enddo
    enddo
    !$omp end do
    if(allocated(x))deallocate(x)
    if(allocated(hp))deallocate(hp)
    call exx_blas_thread_control(0,blas_worker)
    !$omp end parallel
    call exx_blas_thread_control(0,blas_parent)
    if(alloc_error/=0)call buffer_failure('HSEX worker buffer allocation failed')
    call comm_summation(local,reduced,4,info%icomm_ko)
    current=reduced(1:3);exchange_energy=reduced(4)
  contains
    subroutine build_ace()
      use hsex_ace, only: ace_factor,ace_factor_action
      use communication, only: comm_get_max,comm_is_root
      implicit none
      integer :: failure,status_full,status_ref
      complex(8),allocatable :: hs(:,:),hr(:,:)
      real(8) :: part
      ! Split the total kernel: full -s W*gamma(t) and the reference remainder.
      failure=0
      if(stage==1.and..not.have_incoming_orbitals)failure=1
      allocate(ace_p(na,sys%no),stat=alloc_error)
      if(alloc_error/=0)call buffer_failure('HSEX ACE workspace allocation failed')
      if(cohsex_enabled)then
        allocate(act_full(na*na,first:last),sigma_full(na,na),stat=alloc_error)
        if(alloc_error/=0)call buffer_failure('HSEX ACE workspace allocation failed')
        exchange_kernel=-hsex_w_scale*w*(density+gauged_reference)
        call hsex_backward(exchange_kernel,offset,info%icomm_ko,act_full)
        do ik=first,last
          if(failure/=0)exit
          d=reshape(act_full(:,ik),[na,na])
          sigma_full=.5d0*(d+conjg(transpose(d)))
          call ace_span(ik)
          call ace_factor(sigma_full,ace_p,projector(:,ik),box,ace_hvol,-1,ace_full(:,:,ik),status_full)
          d=sigma(:,:,ik)-sigma_full
          call ace_factor(d,ace_p,projector(:,ik),box,ace_hvol,1,ace_ref(:,:,ik),status_ref)
          failure=max(failure,status_full,status_ref)
        enddo
        deallocate(act_full,sigma_full)
        ! Restore the total kernel; the endpoint energy and current use it below.
        call cohsex_kernel(w,w_reference,density,gauged_reference,hsex_w_scale,exchange_kernel,sex_energy)
      else
        ! sigma_full = sigma + R, R = -s W gamma_ref(A) box action (density already holds gamma-gamma_ref).
        ! R depends only on W, the reference and A: rebuild it only when one of them changed.
        if(.not.allocated(ace_ref_sigma))allocate(ace_ref_sigma(na,na,first:last))
        part=hsex_clock()
        if(.not.ace_ref_valid.or.any(ac/=ace_ref_ac))then
          allocate(act_full(na*na,first:last),stat=alloc_error)
          if(alloc_error/=0)call buffer_failure('HSEX ACE workspace allocation failed')
          exchange_kernel=-hsex_w_scale*w*gauged_reference
          call hsex_backward(exchange_kernel,offset,info%icomm_ko,act_full)
          exchange_kernel=-hsex_w_scale*w*density
          do ik=first,last
            d=reshape(act_full(:,ik),[na,na])
            ace_ref_sigma(:,:,ik)=.5d0*(d+conjg(transpose(d)))
          enddo
          deallocate(act_full)
          ace_ref_ac=ac;ace_ref_valid=.true.
          ace_ref_builds=ace_ref_builds+1
          call hsex_tick(7,part)
        endif
        part=hsex_clock()
        allocate(hs(na,sys%no),hr(na,sys%no))
        do ik=first,last
          if(failure/=0)exit
          call ace_span(ik)
          call zgemm('N','N',na,sys%no,na,(1d0,0d0),sigma(:,:,ik),na,ace_p,na,(0d0,0d0),hs,na)
          call zgemm('N','N',na,sys%no,na,(1d0,0d0),ace_ref_sigma(:,:,ik),na,ace_p,na,(0d0,0d0),hr,na)
          hs=hs+hr
          call ace_factor_action(hs,ace_p,projector(:,ik),box,ace_hvol,-1,ace_full(:,:,ik),status_full)
          hr=-hr
          call ace_factor_action(hr,ace_p,projector(:,ik),box,ace_hvol,1,ace_ref(:,:,ik),status_ref)
          failure=max(failure,status_full,status_ref)
        enddo
        deallocate(hs,hr)
        call hsex_tick(8,part)
      endif
      deallocate(ace_p)
      call comm_get_max(failure,info%icomm_ko)
      ace_ready=failure==0
      if(.not.ace_ready)then
        ace_fallbacks=ace_fallbacks+1
        if(comm_is_root(info%id_ko))write(*,'(a,2i6)')'HSEX_ACE_FALLBACK box stage/status ',stage,failure
      endif
    end subroutine build_ace

    ! The corrector restarts from the incoming orbitals; span them at every stage.
    subroutine ace_span(ik)
      implicit none
      integer,intent(in) :: ik
      if(stage==1)then
        call project_grid(incoming_orbitals(:,:,ik),projector(:,ik),ace_p)
      else
        ace_p=projected(:,:,ik)
      endif
    end subroutine ace_span
  end subroutine

  real(8) function hsex_clock()
    implicit none
    integer(8) :: count,rate
    call system_clock(count,rate)
    hsex_clock=real(count,8)/real(max(rate,1_8),8)
  end function hsex_clock

  subroutine hsex_tick(slot,started)
    implicit none
    integer,intent(in) :: slot
    real(8),intent(inout) :: started
    real(8) :: now
    now=hsex_clock()
    hsex_seconds(slot)=hsex_seconds(slot)+(now-started)
    hsex_calls(slot)=hsex_calls(slot)+1
    started=now
  end subroutine hsex_tick

  subroutine hsex_gauge_report(info,label,step)
    use structures, only: s_parallel_info
    use communication, only: comm_get_max,comm_summation,comm_is_root
    use hsex_peierls, only: peierls_moments
    use hsex_streamed, only: streamed_report
    implicit none
    type(s_parallel_info),intent(in) :: info
    character(*),intent(in) :: label
    integer,optional,intent(in) :: step
    real(8) :: local_max(4),global_max(4),local(9),total(9),fraction(6)
    real(8) :: wc,wr,pr,weight,attenuation,timing(8)
    complex(8) :: f,df(3),d2f(3,3)
    integer :: p,l,multiplicity,iteration
    integer(8) :: index
    if(streamed_enabled)then
      local_max(1)=gauge_max_attenuation
      call comm_get_max(local_max,global_max,1,info%icomm_ko)
      if(comm_is_root(info%id_ko))write(*,'(a,a,es24.16)') &
        'HSEX_STREAMED_GAUGE max_attenuation ',trim(label),global_max(1)
      if(label=='final')call streamed_report(streamed,info)
      return
    endif
    if(.not.allocated(w))return
    local_max=0d0;local_max(4)=gauge_max_attenuation
    do l=1,nk
      do p=1,size(w,1)
        wr=abs(w(p,l))
        if(cohsex_enabled)wr=abs(w_reference(p,l))
        local_max(1)=max(local_max(1),abs(w(p,l)))
        local_max(2)=max(local_max(2),wr)
        local_max(3)=max(local_max(3),abs(reference(p,l)))
      enddo
    enddo
    call comm_get_max(local_max,global_max,4,info%icomm_ko)
    ! Normalize before summation to avoid overflow. The scales cancel in each fraction.
    local=0d0
    do l=1,nk
      do p=1,size(w,1)
        index=int(l-1,8)*size(w,1)+p
        call peierls_moments(gauge_images,gauge_table,index,f,df,d2f,multiplicity)
        wc=abs(w(p,l))/max(global_max(1),tiny(1d0))
        wr=abs(w(p,l))
        if(cohsex_enabled)wr=abs(w_reference(p,l))
        wr=wr/max(global_max(2),tiny(1d0))
        pr=abs(reference(p,l))/max(global_max(3),tiny(1d0));weight=wr*pr**2
        local(1)=local(1)+1;local(3)=local(3)+wc;local(5)=local(5)+wc**2
        local(7)=local(7)+weight
        if(multiplicity>1)then
          local(2)=local(2)+1;local(4)=local(4)+wc;local(6)=local(6)+wc**2
          local(8)=local(8)+weight
          attenuation=max(0d0,1d0-abs(f));local(9)=local(9)+weight*attenuation
        endif
      enddo
    enddo
    call comm_summation(local,total,9,info%icomm_ko)
    fraction(1)=total(2)/max(total(1),tiny(1d0))
    fraction(2)=total(4)/max(total(3),tiny(1d0))
    fraction(3)=total(6)/max(total(5),tiny(1d0))
    fraction(4)=total(8)/max(total(7),tiny(1d0))
    fraction(5)=global_max(4)
    fraction(6)=total(9)/max(total(7),tiny(1d0))
    iteration=0
    if(present(step))iteration=step
    if(comm_is_root(info%id_ko))write(*,'(a,a,1x,i10,6es24.16)') &
      'HSEX_GAUGE_BOUNDARY ',trim(label),iteration,fraction
    if(label=='final')then
      call comm_get_max(hsex_seconds,timing,8,info%icomm_ko)
      if(comm_is_root(info%id_ko))then
        write(*,'(a,8f10.3)')'HSEX_SECONDS forward/kernel/backward/ace_build/taylor_action/box_action/ace_ref/ace_factor: ', &
          timing
        write(*,'(a,8i10)')  'HSEX_CALLS   forward/kernel/backward/ace_build/taylor_action/box_action/ace_ref/ace_factor: ', &
          hsex_calls
        if(ace_enabled)write(*,'(a,2i10)')'HSEX_ACE reference_builds/fallbacks: ',ace_ref_builds,ace_fallbacks
        write(*,'(a,5i10)')'HSEX_STAGES stage0/stage1/stage2/stage3/skipped0: ',stage_calls,stage_skips
      endif
    endif
  end subroutine hsex_gauge_report

  subroutine gauge_kernel(axis,moment,kernel,shift)
    use hsex_peierls, only: peierls_prepare,peierls_moments
    use salmon_global, only: hsex_w_scale
    implicit none
    integer,intent(in) :: axis,moment
    complex(8),intent(out) :: kernel(:,:)
    real(8),optional,intent(in) :: shift
    type(s_peierls_table) :: probe,shifted
    complex(8) :: f,df(3),d2f(3,3),f0,df0(3),d2f0(3,3),self,base,rphase,first
    real(8) :: ac(3),coefficient
    integer :: pair,l,code
    integer(8) :: index
    if(present(shift))then
      ac=0d0;ac(axis)=shift
      call peierls_prepare(gauge_images,ac,probe,code)
      if(code/=0)call buffer_failure('HSEX probe gauge preparation failed')
      call peierls_prepare(gauge_images,projector_ac+ac,shifted,code)
      if(code/=0)call buffer_failure('HSEX shifted gauge preparation failed')
    endif
    do l=1,nk
      rphase=cmplx(0d0,translation(axis,l),8)
      do pair=1,size(w,1)
        index=int(l-1,8)*size(w,1)+pair
        call peierls_moments(gauge_images,gauge_table,index,f,df,d2f)
        coefficient=hsex_w_scale*w(pair,l)
        if(cohsex_enabled)coefficient=hsex_w_scale*w_reference(pair,l)
        base=coefficient*reference(pair,l)
        self=exchange_kernel(pair,l)-base*f
        if(present(shift))then
          call peierls_moments(gauge_images,probe,index,f0,df0,d2f0)
          call peierls_moments(gauge_images,shifted,index,f,df,d2f)
          kernel(pair,l)=self*f0+base*f
        else
          call peierls_moments(gauge_images,gauge_zero,index,f0,df0,d2f0)
          first=self*df0(axis)+base*df(axis)
          if(moment==1)then
            kernel(pair,l)=rphase*exchange_kernel(pair,l)+first
          else
            kernel(pair,l)=rphase**2*exchange_kernel(pair,l)+2*rphase*first &
              +self*d2f0(axis,axis)+base*d2f(axis,axis)
          endif
        endif
      enddo
    enddo
  end subroutine gauge_kernel

  subroutine hsex_add(sys,mg,info,orb,hpsi)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital
    use exx_blas_threads, only: exx_blas_thread_control
    implicit none
    type(s_dft_system),intent(in)::sys
    type(s_rgrid),intent(in)::mg
    type(s_parallel_info),intent(in)::info
    type(s_orbital),intent(in)::orb
    type(s_orbital),intent(inout)::hpsi
    complex(8),allocatable :: x(:,:),p(:,:),hp(:,:)
    integer::ik,ib,n(3),blas_parent(3),blas_worker(3),alloc_error,worker_error
    real(8) :: clock
    clock=hsex_clock()
    n=mg%ie-mg%is+1
    blas_parent=0
#ifdef HAVE_EXX_OPENBLAS_THREADS
    call exx_blas_thread_control(1,blas_parent)
#endif
    alloc_error=0
    !$omp parallel if(hsex_parallel_blas()) num_threads(hsex_k_threads(info%numk)) &
    !$omp& default(shared) private(ik,ib,x,p,hp,blas_worker,worker_error) reduction(max:alloc_error)
    blas_worker=0
    call exx_blas_thread_control(1,blas_worker)
    allocate(x(ng,sys%no),p(na,sys%no),hp(na,sys%no),stat=worker_error)
    if(worker_error/=0)alloc_error=1
    !$omp do schedule(static)
    do ik=info%ik_s,info%ik_e
      if(worker_error/=0)cycle
      x=reshape(orb%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1),[ng,sys%no])
      call project_grid(x,projector(:,ik),p)
      call zgemm('N','N',na,sys%no,na,(1d0,0d0),sigma(:,:,ik),na,p,na,(0d0,0d0),hp,na)
      do ib=1,sys%no
        associate(h=>hpsi%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,ib,ik,1))
          h=h+reshape(conjg(projector(:,ik))*hp(box,ib)/sys%hvol,n)
          if(cohsex_enabled)h=h+reshape(coh_potential*x(:,ib),n)
        end associate
      enddo
    enddo
    !$omp end do
    if(allocated(x))deallocate(x)
    if(allocated(p))deallocate(p)
    if(allocated(hp))deallocate(hp)
    call exx_blas_thread_control(0,blas_worker)
    !$omp end parallel
    call exx_blas_thread_control(0,blas_parent)
    if(alloc_error/=0)call buffer_failure('HSEX worker buffer allocation failed')
    call hsex_tick(6,clock)
  end subroutine

  ! Taylor propagation action. ACE is exact on the span of the incoming orbitals
  ! and approximates the box operator on the other Taylor vectors.
  subroutine hsex_add_propagation(sys,mg,info,orb,hpsi)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital
    use hsex_ace, only: ace_apply
    implicit none
    type(s_dft_system),intent(in)::sys
    type(s_rgrid),intent(in)::mg
    type(s_parallel_info),intent(in)::info
    type(s_orbital),intent(in)::orb
    type(s_orbital),intent(inout)::hpsi
    complex(8),allocatable :: x(:,:),y(:,:)
    integer :: ik,ib,n(3),alloc_error
    real(8) :: clock
    if(.not.ace_enabled.or..not.ace_ready)then
      call hsex_add(sys,mg,info,orb,hpsi)
      return
    endif
    clock=hsex_clock()
    n=mg%ie-mg%is+1
    allocate(x(ng,sys%no),y(ng,sys%no),stat=alloc_error)
    if(alloc_error/=0)call buffer_failure('HSEX ACE action allocation failed')
    do ik=info%ik_s,info%ik_e
      x=reshape(orb%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1),[ng,sys%no])
      y=0d0
      call ace_apply(ace_full(:,:,ik),x,ace_hvol,-1,y)
      call ace_apply(ace_ref(:,:,ik),x,ace_hvol,1,y)
      if(cohsex_enabled)then
        do ib=1,sys%no
          y(:,ib)=y(:,ib)+coh_potential*x(:,ib)
        enddo
      endif
      do ib=1,sys%no
        associate(h=>hpsi%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,ib,ik,1))
          h=h+reshape(y(:,ib),n)
        end associate
      enddo
    enddo
    call hsex_tick(5,clock)
  end subroutine hsex_add_propagation

  subroutine hsex_snapshot(step,sys,mg,info,states,x,hx,eigen,weighted_occ,vl,stencil,srg,ppg)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital,s_scalar,s_stencil,s_pp_grid
    use hamiltonian, only: hpsi
    use sendrecv_grid, only: s_sendrecv_grid
    implicit none
    integer,intent(in)::step
    type(s_dft_system),intent(in)::sys
    type(s_rgrid),intent(in)::mg
    type(s_parallel_info),intent(in)::info
    type(s_orbital),intent(in)::states
    type(s_orbital),intent(inout)::x,hx
    real(8),intent(in)::eigen(:,:),weighted_occ(:,:)
    type(s_scalar),intent(in)::vl(:)
    type(s_stencil),intent(in)::stencil
    type(s_sendrecv_grid),intent(inout)::srg
    type(s_pp_grid),intent(in)::ppg
    complex(8),allocatable :: column(:)
    integer::ik,unit(info%ik_s:info%ik_e),n(3),g,j,col,count
    character(64)::name
    n=mg%ie-mg%is+1
    do ik=info%ik_s,info%ik_e
      write(name,'("hsex-pump-",i6.6,".bin")')ik
      open(newunit=unit(ik),file=name,status='new',access='stream',form='unformatted')
      write(unit(ik))'HSP2',n,sys%nk,ik,sys%no,step,sys%primitive_a,sys%vec_k(:,ik),sys%vec_Ac, &
        eigen(:,ik),weighted_occ(:,ik)/sys%wtk(ik), &
        states%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1)
    enddo
    allocate(column(ng))
    do g=1,ng,sys%no
      x%zwf=0
      count=min(sys%no,ng-g+1)
      do j=1,count
        col=g+j-2
        x%zwf(mg%is(1)+mod(col,n(1)),mg%is(2)+mod(col/n(1),n(2)),mg%is(3)+col/(n(1)*n(2)),1,j,:,1)=1
      enddo
      x%update_zwf_overlap=.false.
      call hpsi(x,hx,info,mg,vl,sys,stencil,srg,ppg)
      do ik=info%ik_s,info%ik_e
        do j=1,count
          column=reshape(hx%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,j,ik,1),[ng])
          write(unit(ik))column(g+j-1:ng)
        enddo
      enddo
    enddo
    do ik=info%ik_s,info%ik_e
      close(unit(ik))
    enddo
  end subroutine

  subroutine hsex_probe_coherent(sys,mg,info,states,vl,stencil,srg,ppg)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital,s_scalar,s_stencil,s_pp_grid
    use sendrecv_grid, only: s_sendrecv_grid
    use hsex_coherent_adapter, only: coherent_snapshot
    use hsex_projected_derivative, only: projected_derivative
    use hsex_k_fft, only: hsex_backward
    use salmon_global, only: hsex_coherent_axis
    implicit none
    type(s_dft_system),intent(in) :: sys
    type(s_rgrid),intent(in) :: mg
    type(s_parallel_info),intent(in) :: info
    type(s_orbital),intent(in) :: states
    type(s_scalar),intent(in) :: vl(:)
    type(s_stencil),intent(in) :: stencil
    type(s_sendrecv_grid),intent(inout) :: srg
    type(s_pp_grid),intent(in) :: ppg
    complex(8),allocatable :: kernel(:,:),act(:,:),derivative(:,:,:,:),shifted_sigma(:,:,:,:)
    real(8),parameter :: delta=1d-4
    integer :: moment,l,ik,axis,side
    axis=hsex_coherent_axis
    allocate(kernel(size(w,1),nk),act(na*na,info%ik_s:info%ik_e),derivative(na,na,2,info%ik_s:info%ik_e))
    do moment=1,2
      call gauge_kernel(axis,moment,kernel)
      call hsex_backward(kernel,offset,info%icomm_ko,act)
      do ik=info%ik_s,info%ik_e
        derivative(:,:,moment,ik)=reshape(act(:,ik),[na,na])
        derivative(:,:,moment,ik)=.5d0*(derivative(:,:,moment,ik)+conjg(transpose(derivative(:,:,moment,ik))))
      enddo
    enddo
    allocate(shifted_sigma(na,na,2,info%ik_s:info%ik_e))
    do side=1,2
      call gauge_kernel(axis,0,kernel,merge(-delta,delta,side==1))
      call hsex_backward(kernel,offset*exp(cmplx(0d0,merge(-delta,delta,side==1),8)*translation(axis,:)), &
        info%icomm_ko,act)
      do ik=info%ik_s,info%ik_e
        shifted_sigma(:,:,side,ik)=reshape(act(:,ik),[na,na])
        shifted_sigma(:,:,side,ik)=.5d0*(shifted_sigma(:,:,side,ik)+conjg(transpose(shifted_sigma(:,:,side,ik))))
      enddo
    enddo
    deallocate(kernel,act)
    call coherent_snapshot(sys,mg,info,states,vl,stencil,srg,ppg,hsex_add,velocity,mass,shifted)
  contains
    subroutine shifted(index,vector,shift,action,status)
      implicit none
      integer,intent(in) :: index
      complex(8),intent(in) :: vector(:)
      real(8),intent(in) :: shift
      complex(8),intent(out) :: action(:)
      integer,intent(out) :: status
      complex(8) :: f(ng),p(na,1)
      integer :: side
      status=1
      if(abs(abs(shift)-delta)>1d-15)return
      side=merge(1,2,shift<0d0)
      f=projector(:,index)*exp(cmplx(0d0,shift,8)*(local_xyz(:,axis)+position(axis,box)))
      call project_grid(reshape(vector,[ng,1]),f,p)
      p(:,1)=matmul(shifted_sigma(:,:,side,index),p(:,1))
      action=conjg(f)*p(box,1)/sys%hvol;status=0
    end subroutine
    subroutine velocity(index,vector,action,status)
      implicit none
      integer,intent(in) :: index
      complex(8),intent(in) :: vector(:)
      complex(8),intent(out) :: action(:)
      integer,intent(out) :: status
      call projected_derivative(box,projector(:,index),local_xyz(:,axis)+position(axis,box), &
        sigma(:,:,index),derivative(:,:,1,index),sys%hvol,vector,action,status)
    end subroutine
    subroutine mass(index,vector,action,status)
      implicit none
      integer,intent(in) :: index
      complex(8),intent(in) :: vector(:)
      complex(8),intent(out) :: action(:)
      integer,intent(out) :: status
      complex(8) :: unused(size(vector))
      call projected_derivative(box,projector(:,index),local_xyz(:,axis)+position(axis,box), &
        sigma(:,:,index),derivative(:,:,1,index),sys%hvol,vector,unused,status,derivative(:,:,2,index),action)
    end subroutine
  end subroutine

  subroutine hsex_update_frozen(step,sys,mg,info,states,vl,stencil,srg,ppg)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital,s_scalar,s_stencil,s_pp_grid
    use sendrecv_grid, only: s_sendrecv_grid
    use hsex_frozen_adapter, only: frozen_snapshot_probe
    use hsex_frozen_full, only: frozen_window_anchor
    use hsex_internal, only: hsex_save_internal
    use communication, only: comm_is_root,comm_summation,comm_bcast
    use salmon_global, only: nelec,yn_hsex_frozen_optical,hsex_frozen_parallel,hsex_frozen_window,hsex_frozen_tol
    use hsex_k_fft, only: hsex_backward
    implicit none
    integer,intent(in) :: step
    type(s_dft_system),intent(in) :: sys
    type(s_rgrid),intent(in) :: mg
    type(s_parallel_info),intent(in) :: info
    type(s_orbital),intent(in) :: states
    type(s_scalar),intent(in) :: vl(:)
    type(s_stencil),intent(in) :: stencil
    type(s_sendrecv_grid),intent(inout) :: srg
    type(s_pp_grid),intent(in) :: ppg
    real(8),allocatable :: next_w(:,:)
    complex(8),allocatable :: kernel(:,:),act(:,:),derivative(:,:,:,:)
    complex(8),allocatable :: frame_sigma(:,:,:),frame_projector(:,:),send_sigma(:,:),send_projector(:)
    real(8) :: empty(0,0),local(2),total(2)
    integer :: boxes,axis,l,ik,code
    integer(8) :: started,finished,rate
    character(64) :: path
    call system_clock(started,rate)
    boxes=nint(real(na,8)**(1d0/3d0))
    if(yn_hsex_frozen_optical=='y')then
      allocate(kernel(size(w,1),nk),act(na*na,info%ik_s:info%ik_e),derivative(na,na,3,info%ik_s:info%ik_e))
      do axis=1,3
        call gauge_kernel(axis,1,kernel)
        call hsex_backward(kernel,offset,info%icomm_ko,act)
        do ik=info%ik_s,info%ik_e
          derivative(:,:,axis,ik)=reshape(act(:,ik),[na,na])
          derivative(:,:,axis,ik)=.5d0*(derivative(:,:,axis,ik)+conjg(transpose(derivative(:,:,axis,ik))))
        enddo
      enddo
      deallocate(kernel,act)
      call frozen_snapshot_probe(sys,mg,info,states,vl,stencil,srg,ppg,hsex_add, &
        boxes,pair_start,size(w,1),next_w,extra_velocity,window_cache=active_window,initialize_window=step==0)
    else if(hsex_frozen_parallel=='pairs')then
      allocate(frame_sigma(na,na,2),frame_projector(ng,2),send_sigma(na,na),send_projector(ng))
      call frozen_snapshot_probe(sys,mg,info,states,vl,stencil,srg,ppg,hsex_add, &
        boxes,pair_start,size(w,1),next_w,prepare_extra=prepare_frame,apply_extra=apply_frame, &
        window_cache=active_window,initialize_window=step==0)
    else
      call frozen_snapshot_probe(sys,mg,info,states,vl,stencil,srg,ppg,hsex_add, &
        boxes,pair_start,size(w,1),next_w,window_cache=active_window,initialize_window=step==0)
    endif
    local=[sum((next_w-w)**2),sum(w**2)]
    call comm_summation(local,total,2,info%icomm_ko)
    if(step==0)then
      if(hsex_frozen_window=='none')error stop 'unexpected window reference initialization'
      call frozen_window_anchor(active_window,w,min(1d-6,max(1d-8,hsex_frozen_tol)),info%icomm_ko,code)
      if(code/=0)error stop 'equilibrium W0 does not match the frozen static reference; prepare a matching W0'
      if(comm_is_root(info%id_ko))write(*,'(a,es20.10)') &
        'HSEX_FROZEN_WINDOW_REFERENCE_PASS W0_relative_difference ',sqrt(total(1)/max(tiny(1d0),total(2)))
      return
    endif
    write(path,'("hsex-frozen-updated-",i9.9,".bin")')step
    ! HXT1 contains no fictitious projected levels or diagonal occupations.
    call hsex_save_internal(trim(path),'HXT1',step,sys,mg,info,boxes,nelec/2,base_vref,base_eref, &
      empty,empty,pair_start,next_w)
    call move_alloc(next_w,w)
    if(cohsex_enabled)call refresh_coh(info)
    have_endpoint=.false.;ace_ready=.false.;ace_ref_valid=.false.
    call system_clock(finished)
    if(comm_is_root(info%id_ko))write(*,'(a,i10,2es20.10)') &
      'HSEX_FROZEN_W_UPDATE_PASS step/relative_change/seconds ',step, &
      sqrt(total(1)/max(tiny(1d0),total(2))),dble(finished-started)/rate
  contains
    subroutine prepare_frame(index,owner,worker,slot,status)
      use hsex_screen_math, only: screen_finite
      implicit none
      integer,intent(in) :: index,owner,worker,slot
      integer,intent(out) :: status
      status=0
      if(info%id_ko==owner)then
        send_sigma=sigma(:,:,index);send_projector=projector(:,index)
      endif
      call comm_bcast(send_sigma,info%icomm_ko,owner)
      call comm_bcast(send_projector,info%icomm_ko,owner)
      if(.not.screen_finite(send_sigma).or..not.screen_finite(send_projector))status=1
      if(info%id_ko==worker)then
        frame_sigma(:,:,slot)=send_sigma;frame_projector(:,slot)=send_projector
      endif
    end subroutine
    subroutine apply_frame(slot,vector,action,status)
      use hsex_screen_math, only: screen_finite
      implicit none
      integer,intent(in) :: slot
      complex(8),intent(in) :: vector(:)
      complex(8),intent(out) :: action(:,:)
      integer,intent(out) :: status
      complex(8) :: projected(na,1),acted(na,1)
      status=1
      if(slot<1.or.slot>2.or.size(action,2)/=1)return
      call project_grid(reshape(vector,[ng,1]),frame_projector(:,slot),projected)
      call zgemm('N','N',na,1,na,(1d0,0d0),frame_sigma(:,:,slot),na,projected,na,(0d0,0d0),acted,na)
      action(:,1)=conjg(frame_projector(:,slot))*acted(box,1)/sys%hvol
      if(cohsex_enabled)action(:,1)=action(:,1)+coh_potential*vector
      if(.not.screen_finite(action))return
      status=0
    end subroutine
    subroutine extra_velocity(index,vector,action,status)
      use hsex_projected_derivative, only: projected_derivative
      implicit none
      integer,intent(in) :: index
      complex(8),intent(in) :: vector(:)
      complex(8),intent(out) :: action(:,:)
      integer,intent(out) :: status
      integer :: axis
      do axis=1,3
        call projected_derivative(box,projector(:,index),local_xyz(:,axis)+position(axis,box), &
          sigma(:,:,index),derivative(:,:,axis,index),sys%hvol,vector,action(:,axis),status)
        if(status/=0)return
      enddo
      status=0
    end subroutine
  end subroutine

  subroutine hsex_update_internal(step,sys,mg,info,states,x,hx,eigen,weighted_occ,vl,stencil,srg,ppg)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital,s_scalar,s_stencil,s_pp_grid
    use sendrecv_grid, only: s_sendrecv_grid
    use hsex_internal, only: hsex_compute_internal,hsex_save_internal
    use salmon_global, only: hsex_w_eta,nelec
    use communication, only: comm_bcast,comm_is_root,comm_get_max
    use hsex_k_fft, only: hsex_backward
    implicit none
    integer,intent(in) :: step
    type(s_dft_system),intent(in) :: sys
    type(s_rgrid),intent(in) :: mg
    type(s_parallel_info),intent(in) :: info
    type(s_orbital),intent(in) :: states
    type(s_orbital),intent(inout) :: x,hx
    real(8),intent(in) :: eigen(:,:),weighted_occ(:,:)
    type(s_scalar),intent(in) :: vl(:)
    type(s_stencil),intent(in) :: stencil
    type(s_sendrecv_grid),intent(inout) :: srg
    type(s_pp_grid),intent(in) :: ppg
    real(8),allocatable :: next_w(:,:),pop(:,:),vref(:)
    complex(8),allocatable :: kernel(:,:),act(:,:),derivative(:,:,:,:)
    real(8) :: cell(3,3),k(3,nk),ions(3,sys%nion),eref
    integer :: ik,u,ios,dims(9),boxes,axis,l
    character(4) :: magic
    character(64) :: path
    integer(8) :: clock_start,clock_prepared,clock_computed,clock_done,clock_rate
    real(8) :: times(4),maximum_times(4)
    call system_clock(clock_start,clock_rate)
    allocate(pop(sys%no,nk),vref(ng))
    do ik=1,nk
      pop(:,ik)=weighted_occ(:,ik)/sys%wtk(ik)
    enddo
    boxes=nint(real(na,8)**(1d0/3d0))
    allocate(kernel(size(w,1),nk),act(na*na,info%ik_s:info%ik_e),derivative(na,na,3,info%ik_s:info%ik_e))
    do axis=1,3
      call gauge_kernel(axis,1,kernel)
      call hsex_backward(kernel,offset,info%icomm_ko,act)
      do ik=info%ik_s,info%ik_e
        derivative(:,:,axis,ik)=reshape(act(:,ik),[na,na])
        derivative(:,:,axis,ik)=.5d0*(derivative(:,:,axis,ik)+conjg(transpose(derivative(:,:,axis,ik))))
      enddo
    enddo
    deallocate(kernel,act)
    call system_clock(clock_prepared)
    call hsex_compute_internal(sys,mg,info,states,x,hx,eigen,pop,nelec/2,boxes,hsex_w_eta, &
      vl,stencil,srg,ppg,pair_start,size(w,1),next_w,extra_velocity)
    call system_clock(clock_computed)
    ios=0
    if(comm_is_root(info%id_ko))then
      open(newunit=u,file='hsex-w.bin',status='old',access='stream',form='unformatted',iostat=ios)
      if(ios==0)then
        read(u,iostat=ios)magic,dims,cell,k,ions,vref,eref
        close(u)
      endif
    endif
    call comm_bcast(ios,info%icomm_ko,0)
    if(ios/=0)error stop 'cannot read W reference metadata'
    write(path,'("hsex-updated-",i9.9,".bin")')step
    call hsex_save_internal(trim(path),'HXP1',step,sys,mg,info,boxes,nelec/2,vref,eref, &
      eigen,pop,pair_start,next_w)
    call move_alloc(next_w,w)
    if(cohsex_enabled)call refresh_coh(info)
    have_endpoint=.false.;ace_ready=.false.;ace_ref_valid=.false.
    call system_clock(clock_done)
    times=dble([clock_prepared-clock_start,clock_computed-clock_prepared,clock_done-clock_computed, &
      clock_done-clock_start])/clock_rate
    call comm_get_max(times,maximum_times,4,info%icomm_ko)
    if(comm_is_root(info%id_ko))write(*,'(a,i10,4es18.8)') &
      'HSEX_W_UPDATE_SECONDS step/prepare/compute/save/total ',step,maximum_times
    if(comm_is_root(info%id_ko))write(*,*)'HSEX_INTERNAL_W_UPDATE_PASS step=',step,' projection states=',sys%no
  contains
    subroutine extra_velocity(index,vector,action,status)
      use hsex_projected_derivative, only: projected_derivative
      implicit none
      integer,intent(in) :: index
      complex(8),intent(in) :: vector(:)
      complex(8),intent(out) :: action(:,:)
      integer,intent(out) :: status
      integer :: axis
      do axis=1,3
        call projected_derivative(box,projector(:,index),local_xyz(:,axis)+position(axis,box), &
          sigma(:,:,index),derivative(:,:,axis,index),sys%hvol,vector,action(:,axis),status)
        if(status/=0)return
      enddo
      status=0
    end subroutine extra_velocity
  end subroutine hsex_update_internal

  subroutine hsex_replace_w(path,step,sys,mg,info,eigen,weighted_occ)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info
    use salmon_global, only: num_kgrid
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    character(*),intent(in)::path
    integer,intent(in)::step
    type(s_dft_system),intent(in)::sys
    type(s_rgrid),intent(in)::mg
    type(s_parallel_info),intent(in)::info
    real(8),intent(in)::eigen(:,:),weighted_occ(:,:)
    integer::u,dims(9),ik,i,tag,nb
    character(4)::magic
    real(8)::cell(3,3),k(3,nk),ions(3,sys%nion),v(ng),e,r(3,nk),column(na*na)
    real(8)::values(sys%no,nk)
    open(newunit=u,file=path,status='old',access='stream',form='unformatted')
    read(u)magic,dims
    if(magic/='HXP1'.or.any(dims(1:3)/=mg%ie-mg%is+1).or.any(dims(4:6)/=num_kgrid).or. &
       dims(7)**3/=na.or.dims(9)/=sys%nion)error stop 'incompatible pump W'
    read(u)cell,k,ions,v,e,r
    if(any(cell/=sys%primitive_a).or.any(k/=vec_k).or.any(ions/=sys%Rion).or.any(r/=translation))error stop 'pump W mesh'
    do ik=1,nk
      read(u)column
      do i=1,size(column)
        if(.not.ieee_is_finite(column(i)))error stop 'nonfinite pump W'
      enddo
      w(:,ik)=column(pair_start:pair_start+size(w,1)-1)
    enddo
    read(u)tag,nb
    if(tag/=step.or.nb/=sys%no)error stop 'pump snapshot mismatch'
    read(u)values
    if(.not.(maxval(abs(values-eigen))<1d-7))error stop 'pump W eigenvalues mismatch'
    read(u)values
    do ik=1,nk
      if(.not.(maxval(abs(values(:,ik)-weighted_occ(:,ik)/sys%wtk(ik)))<1d-6))error stop 'pump W occupations mismatch'
    enddo
    close(u)
    if(cohsex_enabled)call refresh_coh(info)
    have_endpoint=.false.;ace_ready=.false.;ace_ref_valid=.false.
  end subroutine

  subroutine hsex_checkpoint(dir,step,sys,info)
    use structures, only: s_dft_system,s_parallel_info
    use communication, only: comm_summation,comm_bcast,comm_is_root
    use salmon_global, only: hsex_w_scale
    implicit none
    character(*),intent(in) :: dir
    integer,intent(in) :: step
    type(s_dft_system),intent(in) :: sys
    type(s_parallel_info),intent(in) :: info
    real(8),allocatable :: piece(:),whole(:),base_whole(:)
    complex(8),allocatable :: cpiece(:),cwhole(:)
    integer :: u,ios,ik,last
    if(.not.allocated(w))return
    allocate(piece(na*na),whole(na*na),cpiece(na*na),cwhole(na*na))
    if(cohsex_enabled)then
      allocate(base_whole(na*na),stat=ios)
      if(ios/=0)call buffer_failure('COHSEX checkpoint buffer allocation failed')
    endif
    last=pair_start+size(w,1)-1;ios=0
    if(comm_is_root(info%id_ko))then
      open(newunit=u,file=trim(dir)//'hsex-active.bin',status='replace',access='stream',form='unformatted',iostat=ios)
      if(ios==0)write(u,iostat=ios)merge('HXC4','HXC3',cohsex_enabled),step,na,nk, &
        sys%primitive_a,vec_k,translation,xc0,base_eref,base_vref, &
        hsex_w_scale
    endif
    call comm_bcast(ios,info%icomm_ko,0)
    if(ios/=0)error stop 'cannot create active W checkpoint'
    do ik=1,nk
      piece=0d0;piece(pair_start:last)=w(:,ik)
      cpiece=0d0;cpiece(pair_start:last)=reference(:,ik)
      call comm_summation(piece,whole,na*na,info%icomm_ko,0)
      call comm_summation(cpiece,cwhole,na*na,info%icomm_ko,0)
      if(comm_is_root(info%id_ko))write(u,iostat=ios)whole,cwhole
      if(cohsex_enabled)then
        piece=0d0;piece(pair_start:last)=w_reference(:,ik)
        call comm_summation(piece,base_whole,na*na,info%icomm_ko,0)
        if(comm_is_root(info%id_ko).and.ios==0)write(u,iostat=ios)base_whole
      endif
      call comm_bcast(ios,info%icomm_ko,0)
      if(ios/=0)error stop 'cannot write active W checkpoint'
    enddo
    if(comm_is_root(info%id_ko))close(u,iostat=ios)
    call comm_bcast(ios,info%icomm_ko,0)
    if(ios/=0)error stop 'cannot finish active W checkpoint'
  end subroutine hsex_checkpoint

  subroutine hsex_restore(dir,step,sys,mg,info,orb)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital
    use communication, only: comm_bcast,comm_is_root
    use salmon_global, only: yn_hsex_update_w,hsex_screen_step,hsex_probe_w,hsex_w_scale
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    character(*),intent(in) :: dir
    integer,intent(in) :: step
    type(s_dft_system),intent(in) :: sys
    type(s_rgrid),intent(in) :: mg
    type(s_parallel_info),intent(in) :: info
    type(s_orbital),intent(in) :: orb
    real(8),allocatable :: whole(:),new_w(:,:)
    complex(8),allocatable :: cwhole(:),new_ref(:,:)
    real(8) :: cell(3,3),k(3,nk),r(3,nk),saved_xc,saved_e,saved_v(ng),saved_scale
    integer :: u,ios,ik,j,last,dims(3)
    character(4) :: magic
    logical :: exists
    if(.not.allocated(w))return
    ios=0;exists=.false.
    if(comm_is_root(info%id_ko))inquire(file=trim(dir)//'hsex-active.bin',exist=exists)
    call comm_bcast(exists,info%icomm_ko,0)
    if(.not.exists)then
      error stop 'HSEX restart missing active W and reference-density state'
    endif
    allocate(whole(na*na),cwhole(na*na),new_w(size(w,1),nk),new_ref(size(w,1),nk))
    if(comm_is_root(info%id_ko))then
      open(newunit=u,file=trim(dir)//'hsex-active.bin',status='old',access='stream',form='unformatted',iostat=ios)
      if(ios==0)then
        read(u,iostat=ios)magic,dims,cell,k,r,saved_xc,saved_e,saved_v
        saved_scale=1d0 ! Legacy HXC2 checkpoints were always unscaled.
        if(ios==0.and.(magic=='HXC3'.or.magic=='HXC4'))read(u,iostat=ios)saved_scale
        if(ios==0)then
          if((magic/='HXC2'.and.magic/='HXC3'.and.magic/='HXC4').or.any(dims/=[step,na,nk]))ios=1
          if((magic=='HXC4').neqv.cohsex_enabled)ios=1
          if(.not.ieee_is_finite(saved_scale))then
            ios=1
          else
            if(saved_scale/=hsex_w_scale)ios=1
          endif
          if(saved_e/=base_eref.or.any(saved_v/=base_vref))ios=1
          if(any(cell/=sys%primitive_a).or.any(k/=vec_k).or.any(r/=translation))ios=1
          if(.not.ieee_is_finite(saved_xc))ios=1
        endif
      endif
    endif
    call comm_bcast(ios,info%icomm_ko,0)
    if(ios/=0)error stop 'invalid active W checkpoint metadata'
    call comm_bcast(saved_xc,info%icomm_ko,0)
    last=pair_start+size(w,1)-1
    do ik=1,nk
      if(comm_is_root(info%id_ko))read(u,iostat=ios)whole,cwhole
      call comm_bcast(ios,info%icomm_ko,0)
      if(ios/=0)error stop 'truncated active W checkpoint'
      call comm_bcast(whole,info%icomm_ko,0);call comm_bcast(cwhole,info%icomm_ko,0)
      do j=1,na*na
        if(.not.ieee_is_finite(whole(j)).or..not.ieee_is_finite(real(cwhole(j),8)).or. &
           .not.ieee_is_finite(aimag(cwhole(j))))error stop 'nonfinite active W checkpoint'
      enddo
      new_w(:,ik)=whole(pair_start:last);new_ref(:,ik)=cwhole(pair_start:last)
      if(cohsex_enabled)then
        if(comm_is_root(info%id_ko))read(u,iostat=ios)whole
        call comm_bcast(ios,info%icomm_ko,0)
        if(ios/=0)error stop 'truncated COHSEX reference checkpoint'
        call comm_bcast(whole,info%icomm_ko,0)
        do j=1,na*na
          if(.not.ieee_is_finite(whole(j)))error stop 'nonfinite COHSEX reference checkpoint'
        enddo
        w_reference(:,ik)=whole(pair_start:last)
      endif
    enddo
    if(comm_is_root(info%id_ko))close(u)
    call move_alloc(new_w,w);call move_alloc(new_ref,reference);xc0=saved_xc
    if(cohsex_enabled)call refresh_coh(info)
    have_endpoint=.false.;ace_ready=.false.;ace_ref_valid=.false.
    call hsex_stage(sys,mg,info,orb,sys%vec_Ac,2)
    if(comm_is_root(info%id_ko))write(*,*)'HSEX_ACTIVE_W_RESTORED step=',step
  end subroutine hsex_restore

  subroutine hsex_current(j)
    implicit none
    real(8),intent(inout)::j(3)
    j=j+current
  end subroutine

  subroutine hsex_current_decomposed(sys,mg,info,states,curr_decomp)
    use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital
    use communication, only: comm_summation
    use hsex_k_fft, only: hsex_backward
    use hsex_velocity, only: hsex_velocity_diagonal
    use exx_blas_threads, only: exx_blas_thread_control
    implicit none
    type(s_dft_system),intent(in) :: sys
    type(s_rgrid),intent(in) :: mg
    type(s_parallel_info),intent(in) :: info
    type(s_orbital),intent(in) :: states
    real(8),intent(inout) :: curr_decomp(3,sys%nspin,sys%no,sys%nk)
    complex(8),allocatable :: kernel(:,:),act(:,:),dk(:,:,:,:)
    complex(8),allocatable :: x(:,:),p(:,:),rp(:,:,:),phase(:)
    real(8) :: velocity(3,sys%no),local(3,sys%no,sys%nk),total(3,sys%no,sys%nk)
    integer :: ik,axis,l,first,last,blas_parent(3),blas_worker(3),alloc_error,worker_error
    if(.not.have_projector)error stop 'HSEX projected current before operator initialization'
    first=info%ik_s;last=info%ik_e
    allocate(kernel(size(w,1),nk),act(na*na,first:last),dk(na,na,3,first:last))
    ! Retain the original (pre-Hermitianization) R-space kernel. Recovering it
    ! from sigma loses finite-A Nyquist terms on even electronic meshes.
    do axis=1,3
      call gauge_kernel(axis,1,kernel)
      call hsex_backward(kernel,offset,info%icomm_ko,act)
      do ik=first,last
        dk(:,:,axis,ik)=reshape(act(:,ik),[na,na])
      enddo
    enddo
    local=0d0
    blas_parent=0
#ifdef HAVE_EXX_OPENBLAS_THREADS
    call exx_blas_thread_control(1,blas_parent)
#endif
    alloc_error=0
    !$omp parallel if(hsex_parallel_blas()) num_threads(hsex_k_threads(info%numk)) default(shared) &
    !$omp& private(ik,axis,x,p,rp,phase,velocity,blas_worker,worker_error) reduction(max:alloc_error)
    blas_worker=0
    call exx_blas_thread_control(1,blas_worker)
    allocate(x(ng,sys%no),p(na,sys%no),rp(na,sys%no,3),phase(ng),stat=worker_error)
    if(worker_error/=0)alloc_error=1
    !$omp do schedule(static)
    do ik=first,last
      if(worker_error/=0)cycle
      x=reshape(states%zwf(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1,:,ik,1),[ng,sys%no])
      call project_grid(x,projector(:,ik),p)
      do axis=1,3
        phase=projector(:,ik)*(local_xyz(:,axis)+position(axis,box))
        call project_grid(x,phase,rp(:,:,axis))
      enddo
      call hsex_velocity_diagonal(p,rp,sigma(:,:,ik),dk(:,:,:,ik),velocity)
      local(:,:,ik)=velocity/(ng*sys%hvol)
    enddo
    !$omp end do
    if(allocated(x))deallocate(x)
    if(allocated(p))deallocate(p)
    if(allocated(rp))deallocate(rp)
    if(allocated(phase))deallocate(phase)
    call exx_blas_thread_control(0,blas_worker)
    !$omp end parallel
    call exx_blas_thread_control(0,blas_parent)
    if(alloc_error/=0)call buffer_failure('HSEX worker buffer allocation failed')
    call comm_summation(local,total,size(local),info%icomm_ko)
    curr_decomp(:,1,:,:)=curr_decomp(:,1,:,:)+total
  end subroutine hsex_current_decomposed

  real(8) function hsex_induced_energy()
    implicit none
    hsex_induced_energy=exchange_energy
  end function

  function hsex_xc_energy(v,rho,rho0,dv) result(e)
    use structures, only: s_scalar
    implicit none
    type(s_scalar),intent(in)::v,rho,rho0
    real(8),intent(in)::dv
    real(8)::e
    e=xc0+dv*sum(v%f*(rho%f-rho0%f))+exchange_energy
  end function
end module
