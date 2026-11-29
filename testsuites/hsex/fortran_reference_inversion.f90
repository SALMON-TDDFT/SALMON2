program reference_inversion
  use mpi
  use structures, only: s_dft_system,s_rgrid,s_parallel_info,s_orbital,s_scalar
  use salmon_global, only: num_kgrid,cval
  use kli_hsex, only: hsex_init,hsex_stage,hsex_add
  implicit none
  type(s_dft_system) :: sys
  type(s_rgrid) :: mg
  type(s_parallel_info) :: info
  type(s_orbital) :: psi,hp
  type(s_scalar) :: xc
  complex(8) :: local(64,8,2),total(64,8,2)
  real(8) :: a(3),error,scale
  integer :: rank,np,ierr,provided,k,g,j,side,xyz(3),mirror
  call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,ierr)
  if(provided<MPI_THREAD_FUNNELED)error stop 'MPI thread support'
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  if(mod(8,np)/=0)error stop 'test requires a divisor of eight ranks'
  sys%no=1;sys%nspin=1;sys%nk=8;sys%nion=1;sys%hvol=1d0
  sys%primitive_a=0d0
  do j=1,3
    sys%primitive_a(j,j)=4d0
  enddo
  allocate(sys%vec_k(3,8),sys%Rion(3,1));sys%Rion=0d0
  do k=1,8
    xyz=[mod(k-1,2),mod((k-1)/2,2),(k-1)/4]
    sys%vec_k(:,k)=(2*xyz-1)*acos(-1d0)/8
  enddo
  mg%is=1;mg%ie=4
  info%ik_s=1+rank*8/np;info%ik_e=(rank+1)*8/np
  info%numk=info%ik_e-info%ik_s+1
  info%isize_ko=np;info%id_ko=rank;info%icomm_ko=MPI_COMM_WORLD
  allocate(psi%zwf(4,4,4,1,1,info%ik_s:info%ik_e,1),xc%f(4,4,4))
  psi%zwf=.125d0;xc%f=0d0;num_kgrid=2;cval=1d0
  call hsex_init(sys,mg,info,psi,0d0,.true.,xc)
  hp=psi;local=0d0
  do side=1,2
    a=[.013d0,-.009d0,.017d0]*merge(1d0,-1d0,side==1)
    call hsex_stage(sys,mg,info,psi,a,2)
    hp%zwf=0d0
    call hsex_add(sys,mg,info,psi,hp)
    do k=info%ik_s,info%ik_e
      local(:,k,side)=reshape(hp%zwf(:,:,:,1,1,k,1),[64])
    enddo
  enddo
  call MPI_Allreduce(local,total,size(local),MPI_DOUBLE_COMPLEX,MPI_SUM,MPI_COMM_WORLD,ierr)
  error=0d0;scale=maxval(abs(total))
  do k=1,8
    do g=1,64
      xyz=[mod(g-1,4),mod((g-1)/4,4),(g-1)/16]
      xyz=modulo(1-xyz,4)
      mirror=1+xyz(1)+4*(xyz(2)+4*xyz(3))
      error=max(error,abs(total(g,k,1)-total(mirror,9-k,2)))
    enddo
  enddo
  if(rank==0)write(*,'(a,es24.16)')'HSEX_REFERENCE_INVERSION_RELATIVE ',error/max(scale,tiny(1d0))
  if(scale<1d-8)error stop 'test has no induced exchange action'
  if(error>1d-10*scale)error stop 'HSEX reference violates spatial inversion'
  call MPI_Finalize(ierr)
end program reference_inversion
