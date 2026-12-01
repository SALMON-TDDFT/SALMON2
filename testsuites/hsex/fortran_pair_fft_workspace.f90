program pair_fft_workspace_test
 use mpi
 use structures, only:s_parallel_info
 use hsex_k_fft, only:s_hsex_fft,pair_fft_init,pair_forward,pair_backward
 implicit none
 type(s_parallel_info)::info
 type(s_hsex_fft)::state
 complex(8),allocatable::pk(:,:),density(:,:),act(:,:),offset(:)
 complex(8)::z,expected
 real(8)::cell(3,3),error,t
 real(8),allocatable::k(:,:)
 integer::rank,np,ierr,i,j,l,first,count,pass,provided,mesh(3),nk,rows,jsite(3),lsite(3)
 call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,ierr)
 if(provided<MPI_THREAD_FUNNELED)error stop 'MPI funneled threads unavailable'
 call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
 call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
 info%id_ko=rank;info%isize_ko=np;info%icomm_ko=MPI_COMM_WORLD
 cell=0d0;cell(1,1)=3d0;cell(2,2)=4d0;cell(3,3)=5d0
 do pass=1,2
  mesh=[4,1,1];rows=7
  if(pass==2)then
   mesh=[4,4,4];rows=10001 ! Multiple cache blocks, OpenMP threshold and uneven ownership.
  endif
  nk=product(mesh)
  allocate(k(3,nk),offset(nk));k=0d0
  do j=1,nk
   jsite=[mod(j-1,mesh(1)),mod((j-1)/mesh(1),mesh(2)),(j-1)/(mesh(1)*mesh(2))]
   do i=1,3
    k(i,j)=.017d0+2*acos(-1d0)*jsite(i)/(cell(i,i)*mesh(i))
   enddo
  enddo
  info%ik_s=1+rank*nk/np;info%ik_e=(rank+1)*nk/np;info%numk=info%ik_e-info%ik_s+1
  call pair_fft_init(state,rows,mesh,cell,k,info,first,count)
  allocate(pk(rows,info%numk),density(count,nk),act(rows,info%numk))
  do j=1,info%numk
   do i=1,rows
    pk(i,j)=value(i,info%ik_s+j-1,rows)
   enddo
  enddo
  do l=1,nk
   offset(l)=exp(cmplx(0d0,.13d0*(l-1),8))
  enddo
  call pair_forward(state,pk,offset,MPI_COMM_WORLD,density)
  error=0d0
  do l=1,nk
   lsite=[mod(l-1,mesh(1)),mod((l-1)/mesh(1),mesh(2)),(l-1)/(mesh(1)*mesh(2))]
   do i=1,count
    if(pass==2.and.i>3.and.i/=count)cycle
    expected=0d0
    do j=1,nk
     jsite=[mod(j-1,mesh(1)),mod((j-1)/mesh(1),mesh(2)),(j-1)/(mesh(1)*mesh(2))]
     z=value(first+i-1,j,rows)
     t=-2*acos(-1d0)*sum(real(jsite*lsite,8)/mesh)
     expected=expected+z*exp(cmplx(0d0,t,8))*conjg(offset(l))/nk
    enddo
    error=max(error,abs(expected-density(i,l)))
   enddo
  enddo
  if(error>1d-12)error stop 'pair forward mismatch'
  call pair_backward(state,density,offset,MPI_COMM_WORLD,act)
  if(size(act)>0)then
   if(maxval(abs(act-pk))>1d-12)error stop 'pair inverse mismatch'
  endif
  deallocate(pk,density,act,k,offset)
 enddo
 if(rank==0)print *,'PAIR_FFT_WORKSPACE_PASS MPI=',np
 call MPI_Finalize(ierr)
contains
 function value(row,point,nrows)result(v)
  implicit none
  integer,intent(in)::row,point,nrows
  complex(8)::v
  v=cmplx(.03d0*row/nrows+.07d0*point,-.02d0*row/nrows*point,8)
 end function
end program
