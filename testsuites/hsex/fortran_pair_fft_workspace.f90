program pair_fft_workspace_test
 use mpi
 use structures, only:s_parallel_info
 use hsex_k_fft, only:s_hsex_fft,pair_fft_init,pair_forward,pair_backward
 implicit none
 type(s_parallel_info)::info
 type(s_hsex_fft)::state
 complex(8),allocatable::pk(:,:),density(:,:),act(:,:),expected(:,:)
 complex(8)::offset(4),z
 real(8)::cell(3,3),k(3,4),error,t
 integer::rank,np,ierr,i,j,l,first,count,pass
 call MPI_Init(ierr)
 call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
 call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
 info%id_ko=rank;info%isize_ko=np;info%icomm_ko=MPI_COMM_WORLD
 info%ik_s=1+rank*4/np;info%ik_e=(rank+1)*4/np;info%numk=info%ik_e-info%ik_s+1
 cell=0d0;cell(1,1)=3d0;cell(2,2)=4d0;cell(3,3)=5d0;k=0d0
 do j=1,4
  k(1,j)=.017d0+2*acos(-1d0)*(j-1)/12d0
 enddo
 do pass=1,2
  call pair_fft_init(state,7,[4,1,1],cell,k,info,first,count)
  allocate(pk(7,info%numk),density(count,4),act(7,info%numk),expected(count,4))
  do j=1,info%numk
   do i=1,7
    pk(i,j)=cmplx(.03d0*i+.07d0*(info%ik_s+j-1),-.02d0*i*(info%ik_s+j-1),8)
   enddo
  enddo
  do l=1,4
   offset(l)=exp(cmplx(0d0,.13d0*(l-1),8))
  enddo
  call pair_forward(state,pk,offset,MPI_COMM_WORLD,density)
  expected=0d0
  do l=1,4
   do i=1,count
    do j=1,4
     z=cmplx(.03d0*(first+i-1)+.07d0*j,-.02d0*(first+i-1)*j,8)
     t=-2*acos(-1d0)*(j-1)*(l-1)/4
     expected(i,l)=expected(i,l)+z*exp(cmplx(0d0,t,8))*conjg(offset(l))/4
    enddo
   enddo
  enddo
  error=0d0
  if(count>0)error=maxval(abs(expected-density))
  if(error>1d-12)error stop 'pair forward mismatch'
  call pair_backward(state,density,offset,MPI_COMM_WORLD,act)
  if(size(act)>0)then
   if(maxval(abs(act-pk))>1d-12)error stop 'pair inverse mismatch'
  endif
  deallocate(pk,density,act,expected)
 enddo
 if(rank==0)print *,'PAIR_FFT_WORKSPACE_PASS MPI=',np
 call MPI_Finalize(ierr)
end program
