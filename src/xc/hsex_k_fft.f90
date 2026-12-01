! Pair-owned k transforms. Explicit workspaces permit bounded pair-tile operation.
#include "config.h"
module hsex_k_fft
  use exx_collinear_fft, only: collinear_fft_plans
  implicit none
  private
  public :: hsex_fft_init,hsex_forward,hsex_backward
  public :: s_hsex_fft,pair_fft_init,pair_forward,pair_backward
  type :: s_hsex_fft
    private
    type(collinear_fft_plans) :: plans
    integer,allocatable :: starts(:),counts(:),slots(:)
    integer :: rows=0,total_rows=0,nk=0,np=0,my_first=0,my_count=0,max_k=0
    complex(8),allocatable :: send(:),recv(:),work(:)
  end type
  ! The compatibility API retains the single active Hamiltonian workspace.
  type(s_hsex_fft) :: active_fft
contains
  subroutine hsex_fft_init(nrows,mesh,cell,k,info,first,count)
    use structures, only: s_parallel_info
    implicit none
    integer,intent(in) :: nrows,mesh(3)
    real(8),intent(in) :: cell(3,3),k(:,:)
    type(s_parallel_info),intent(in) :: info
    integer,intent(out) :: first,count
    call pair_fft_init(active_fft,nrows,mesh,cell,k,info,first,count)
  end subroutine

  subroutine hsex_forward(pk,offset,comm,density)
    implicit none
    complex(8),intent(in) :: pk(:,:),offset(:)
    integer,intent(in) :: comm
    complex(8),intent(out) :: density(:,:)
    call pair_forward(active_fft,pk,offset,comm,density)
  end subroutine

  subroutine hsex_backward(kernel,offset,comm,act)
    implicit none
    complex(8),intent(in) :: kernel(:,:),offset(:)
    integer,intent(in) :: comm
    complex(8),intent(out) :: act(:,:)
    call pair_backward(active_fft,kernel,offset,comm,act)
  end subroutine

  subroutine pair_fft_init(state,nrows,mesh,cell,k,info,first,count)
    use structures, only: s_parallel_info
    use communication, only: comm_summation
    use exx_collinear_fft, only: collinear_fft_create,collinear_fft_destroy
    implicit none
    type(s_hsex_fft),intent(inout) :: state
    integer,intent(in)::nrows,mesh(3)
    real(8),intent(in)::cell(3,3),k(:,:)
    type(s_parallel_info),intent(in)::info
    integer,intent(out)::first,count
    integer::layout(2,info%isize_ko),all_layout(2,info%isize_ko),ik,loc(3),ierr
    integer,allocatable::hits(:)
    real(8)::u(3)
    call collinear_fft_destroy(state%plans)
    if(allocated(state%slots))deallocate(state%slots)
    if(allocated(state%send))deallocate(state%send,state%recv,state%work)
    state%nk=size(k,2);state%np=info%isize_ko;state%total_rows=nrows
    layout=0;layout(:,info%id_ko+1)=[info%ik_s,info%numk]
    call comm_summation(layout,all_layout,size(layout),info%icomm_ko)
    state%starts=all_layout(1,:);state%counts=all_layout(2,:);state%max_k=maxval(state%counts)
    state%rows=(nrows+state%np-1)/state%np
    state%my_first=1+info%id_ko*state%rows
    state%my_count=max(0,min(state%rows,nrows-state%my_first+1))
    first=state%my_first;count=state%my_count
    allocate(state%slots(state%nk),hits(state%nk),state%send(state%rows*state%max_k*state%np), &
      state%recv(state%rows*state%max_k*state%np),state%work(state%rows*state%nk))
    hits=0
    do ik=1,state%nk
      u=matmul(transpose(cell),k(:,ik)-k(:,1))*mesh/(2*acos(-1d0))
      if(maxval(abs(u-nint(u)))>1d-8)error stop 'HSEX FFT requires uniform k mesh'
      loc=modulo(nint(u),mesh)
      state%slots(ik)=1+loc(1)+mesh(1)*(loc(2)+mesh(2)*loc(3))
      hits(state%slots(ik))=hits(state%slots(ik))+1
    enddo
    if(any(hits/=1))error stop 'incomplete HSEX k FFT mesh'
    call collinear_fft_create(state%plans,mesh,state%nk,state%rows,state%my_count,.true.,state%work,ierr)
    if(ierr/=0)error stop 'HSEX k FFT plan failed'
  end subroutine

  subroutine workspace_exchange(state,comm)
#ifdef USE_MPI
    use communication, only: comm_alltoall
#endif
    implicit none
    type(s_hsex_fft),intent(inout) :: state
    integer,intent(in)::comm
    if(state%np==1)then
      state%recv=state%send
    else
#ifdef USE_MPI
      call comm_alltoall(state%send,state%recv,comm,state%rows*state%max_k)
#else
      error stop 'HSEX transpose requires MPI'
#endif
    endif
  end subroutine

  subroutine pair_forward(state,pk,offset,comm,density)
    use exx_collinear_fft, only: collinear_fft_execute,FFTW_FORWARD_DIRECTION
    implicit none
    type(s_hsex_fft),intent(inout) :: state
    complex(8),intent(in)::pk(:,:),offset(:)
    integer,intent(in)::comm
    complex(8),intent(out)::density(:,:)
    integer::p,j,l,lo,m,i,threads,lb,jb,k,kb
    ! A tile belongs to one destination rank and local k column. Padding is
    ! initialized by its owner, without a separate serial full-buffer clear.
    !$omp parallel do collapse(2) schedule(static) if(size(state%send)>=65536) private(lo,m,i)
    do p=1,state%np
      do j=1,state%max_k
        lo=(p-1)*state%rows+1;m=min(state%rows,state%total_rows-lo+1)
        i=state%rows*((p-1)*state%max_k+j-1)
        state%send(i+1:i+state%rows)=0d0
        if(m>0.and.j<=size(pk,2))state%send(i+1:i+m)=pk(lo:lo+m-1,j)
      enddo
    enddo
    !$omp end parallel do
    call workspace_exchange(state,comm)
    ! Cache-block the transpose: neither operand walks hundreds of distinct
    ! pages before reusing a cache line. Blocks own disjoint pair rows.
    !$omp parallel do schedule(static) if(size(state%work)>=65536) private(p,j,jb,l,i)
    do lb=1,state%my_count,32
      do p=1,state%np
        do jb=1,state%counts(p),32
          do l=lb,min(lb+31,state%my_count)
            do j=jb,min(jb+31,state%counts(p))
              i=state%rows*((p-1)*state%max_k+j-1)
              state%work(state%slots(state%starts(p)+j-1)+(l-1)*state%nk)=state%recv(i+l)
            enddo
          enddo
        enddo
      enddo
    enddo
    !$omp end parallel do
    call collinear_fft_execute(state%plans,state%work,FFTW_FORWARD_DIRECTION,threads)
    !$omp parallel do schedule(static) if(size(state%work)>=65536) private(kb,l,k)
    do lb=1,state%my_count,32
      do kb=1,state%nk,32
        do l=lb,min(lb+31,state%my_count)
          do k=kb,min(kb+31,state%nk)
            density(l,k)=state%work(k+(l-1)*state%nk)*conjg(offset(k))/state%nk
          enddo
        enddo
      enddo
    enddo
    !$omp end parallel do
  end subroutine

  subroutine pair_backward(state,kernel,offset,comm,act)
    use exx_collinear_fft, only: collinear_fft_execute,FFTW_BACKWARD_DIRECTION
    implicit none
    type(s_hsex_fft),intent(inout) :: state
    complex(8),intent(in)::kernel(:,:),offset(:)
    integer,intent(in)::comm
    complex(8),intent(out)::act(:,:)
    integer::p,j,l,lo,m,i,threads,lb,jb,k,kb
    !$omp parallel do schedule(static) if(size(state%work)>=65536) private(kb,l,k)
    do lb=1,state%my_count,32
      do kb=1,state%nk,32
        do l=lb,min(lb+31,state%my_count)
          do k=kb,min(kb+31,state%nk)
            state%work(k+(l-1)*state%nk)=kernel(l,k)*offset(k)
          enddo
        enddo
      enddo
    enddo
    !$omp end parallel do
    call collinear_fft_execute(state%plans,state%work,FFTW_BACKWARD_DIRECTION,threads)
    !$omp parallel do collapse(2) schedule(static) if(size(state%send)>=65536) private(i)
    do p=1,state%np
      do j=1,state%max_k
        i=state%rows*((p-1)*state%max_k+j-1)
        if(j>state%counts(p))then
          state%send(i+1:i+state%rows)=0d0
        else
          state%send(i+state%my_count+1:i+state%rows)=0d0
        endif
      enddo
    enddo
    !$omp end parallel do
    !$omp parallel do schedule(static) if(size(state%work)>=65536) private(p,jb,j,l,i)
    do lb=1,state%my_count,32
      do p=1,state%np
        do jb=1,state%counts(p),32
          do l=lb,min(lb+31,state%my_count)
            do j=jb,min(jb+31,state%counts(p))
              i=state%rows*((p-1)*state%max_k+j-1)
              state%send(i+l)=state%work(state%slots(state%starts(p)+j-1)+(l-1)*state%nk)
            enddo
          enddo
        enddo
      enddo
    enddo
    !$omp end parallel do
    call workspace_exchange(state,comm)
    !$omp parallel do collapse(2) schedule(static) if(size(state%recv)>=65536) private(lo,m,i)
    do p=1,state%np
      do j=1,size(act,2)
        lo=(p-1)*state%rows+1;m=min(state%rows,state%total_rows-lo+1)
        if(m<=0)cycle
        i=state%rows*((p-1)*state%max_k+j-1)
        act(lo:lo+m-1,j)=state%recv(i+1:i+m)
      enddo
    enddo
    !$omp end parallel do
  end subroutine

end module
