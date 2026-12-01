! ACE screened exchange: exact on the span of the build orbitals, exact zero at
! the reference state, exact on the incoming orbitals at the predictor stage.
program ace_action
  use mpi
  use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital,s_scalar
  use salmon_global, only: num_kgrid,cval,hsex_sex_mode,yn_hsex_cohsex
  use kli_hsex, only: hsex_init,hsex_stage,hsex_add,hsex_add_propagation,hsex_replace_w
  implicit none
  integer,parameter :: no=3,nk=8,ng=64
  type(s_dft_system) :: sys
  type(s_rgrid) :: mg
  type(s_parallel_info) :: info
  type(s_orbital) :: psi,trial,hbox,hace
  type(s_scalar) :: xc
  complex(8) :: base(ng,no,nk),kick(ng,no,nk),probe(ng,no,nk)
  real(8) :: a(3),eigen(no,nk),occ(no,nk),r1(ng,no,nk),r2(ng,no,nk)
  real(8) :: span_error,zero_error,incoming_error,offspan_ratio,scale,excited_scale
  integer :: rank,np,ierr,provided,k,j,xyz(3),nargs
  character(16) :: arg
  logical :: cohsex
  call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,ierr)
  if(provided<MPI_THREAD_FUNNELED)error stop 'MPI thread support'
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  if(mod(nk,np)/=0)error stop 'test requires a divisor of eight ranks'
  cohsex=.false.
  nargs=command_argument_count()
  if(nargs>0)then
    call get_command_argument(1,arg)
    cohsex=trim(arg)=='cohsex'
  endif
  sys%no=no;sys%nspin=1;sys%nk=nk;sys%nion=1;sys%hvol=1d0
  sys%primitive_a=0d0
  do j=1,3
    sys%primitive_a(j,j)=4d0
  enddo
  allocate(sys%vec_k(3,nk),sys%Rion(3,1),sys%wtk(nk));sys%Rion=0d0;sys%wtk=1d0/nk
  do k=1,nk
    xyz=[mod(k-1,2),mod((k-1)/2,2),(k-1)/4]
    sys%vec_k(:,k)=(2*xyz-1)*acos(-1d0)/8
  enddo
  mg%is=1;mg%ie=4
  info%ik_s=1+rank*nk/np;info%ik_e=(rank+1)*nk/np
  info%numk=info%ik_e-info%ik_s+1
  info%isize_ko=np;info%id_ko=rank;info%icomm_ko=MPI_COMM_WORLD
  ! Identical pseudo-random orbitals on every rank, independent of the layout.
  call deterministic(r1,1);call deterministic(r2,2)
  base=cmplx(r1,r2,8)
  call deterministic(r1,3);call deterministic(r2,4)
  kick=cmplx(r1,r2,8)
  call deterministic(r1,5);call deterministic(r2,6)
  probe=cmplx(r1,r2,8)
  allocate(psi%zwf(4,4,4,1,no,info%ik_s:info%ik_e,1),xc%f(4,4,4))
  do k=info%ik_s,info%ik_e
    psi%zwf(:,:,:,1,:,k,1)=reshape(base(:,:,k),[4,4,4,no])
  enddo
  xc%f=0d0;num_kgrid=2;cval=1d0;hsex_sex_mode='ace'
  yn_hsex_cohsex=merge('y','n',cohsex)
  call hsex_init(sys,mg,info,psi,0d0,.true.,xc)
  trial=psi;hbox=psi;hace=psi
  a=[.013d0,-.009d0,.017d0]

  ! Reference state: the box action vanishes, so the two ACE factors must cancel
  ! on every vector, not only on the build span.
  call set_orbitals(trial,probe)
  call actions(trial)
  zero_error=global_max(hace)
  if(cohsex)then
    eigen=0d0;occ=0d0
    call hsex_replace_w('updated-w.bin',1,sys,mg,info,eigen,occ)
  endif

  ! Excited state with a vector potential: ACE equals the box action on its span.
  call set_orbitals(psi,base+.3d0*kick)
  call hsex_stage(sys,mg,info,psi,a,2)
  call actions(psi)
  excited_scale=global_max(hbox)
  span_error=global_diff(hbox,hace)
  ! Other vectors are approximated; report the relative difference.
  call set_orbitals(trial,probe)
  call actions(trial)
  offspan_ratio=global_diff(hbox,hace)/max(global_max(hbox),tiny(1d0))

  ! Predictor stage: the midpoint operator is built from other orbitals, but the
  ! corrector restarts from the incoming endpoint orbitals, which ACE must span.
  call set_orbitals(trial,base+.35d0*kick+.05d0*probe)
  call hsex_stage(sys,mg,info,trial,a,1)
  call actions(psi)
  scale=global_max(hbox)
  incoming_error=global_diff(hbox,hace)

  if(rank==0)then
    write(*,'(a,es24.16)')'HSEX_ACE_ZERO_RELATIVE ',zero_error/max(excited_scale,tiny(1d0))
    write(*,'(a,es24.16)')'HSEX_ACE_SPAN_RELATIVE ',span_error/max(excited_scale,tiny(1d0))
    write(*,'(a,es24.16)')'HSEX_ACE_INCOMING_RELATIVE ',incoming_error/max(scale,tiny(1d0))
    write(*,'(a,es24.16)')'HSEX_ACE_OFFSPAN_RELATIVE ',offspan_ratio
  endif
  if(excited_scale<1d-6)error stop 'test has no induced exchange action'
  if(zero_error>1d-11*excited_scale)error stop 'ACE factors do not cancel at the reference state'
  if(span_error>1d-11*excited_scale)error stop 'ACE differs from the box operator on its span'
  if(incoming_error>1d-11*scale)error stop 'ACE does not span the incoming orbitals'
  call MPI_Finalize(ierr)
contains
  subroutine deterministic(x,seed)
    implicit none
    real(8),intent(out) :: x(:,:,:)
    integer,intent(in) :: seed
    integer :: i,j,k
    do k=1,size(x,3)
      do j=1,size(x,2)
        do i=1,size(x,1)
          x(i,j,k)=sin(1.3d0*i+2.1d0*j*seed+.7d0*k*k+.37d0*seed)*cos(.29d0*i*j+.11d0*k+seed)
        enddo
      enddo
    enddo
  end subroutine deterministic

  subroutine set_orbitals(orb,values)
    implicit none
    type(s_orbital),intent(inout) :: orb
    complex(8),intent(in) :: values(:,:,:)
    integer :: kk
    do kk=info%ik_s,info%ik_e
      orb%zwf(:,:,:,1,:,kk,1)=reshape(values(:,:,kk),[4,4,4,no])
    enddo
  end subroutine set_orbitals

  subroutine actions(orb)
    implicit none
    type(s_orbital),intent(in) :: orb
    hbox%zwf=0d0;hace%zwf=0d0
    call hsex_add(sys,mg,info,orb,hbox)
    call hsex_add_propagation(sys,mg,info,orb,hace)
  end subroutine actions

  real(8) function global_max(h) result(value)
    implicit none
    type(s_orbital),intent(in) :: h
    real(8) :: local
    integer :: code
    local=maxval(abs(h%zwf))
    call MPI_Allreduce(local,value,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,code)
  end function global_max

  real(8) function global_diff(x,y) result(value)
    implicit none
    type(s_orbital),intent(in) :: x,y
    real(8) :: local
    integer :: code
    local=maxval(abs(x%zwf-y%zwf))
    call MPI_Allreduce(local,value,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,code)
  end function global_diff
end program ace_action
