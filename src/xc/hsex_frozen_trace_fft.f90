! Exact finite-grid Fourier contraction, tiled over response-basis pairs.
module hsex_frozen_trace_fft
  use iso_c_binding
  use hsex_frozen_response, only: s_frozen_solution
  use hsex_screen_math, only: screen_finite
  use exx_blas_threads, only: exx_blas_thread_control,exx_blas_concurrent_safe
  !$ use omp_lib, only: omp_get_max_threads,omp_get_thread_num,omp_get_num_threads,omp_in_parallel
  implicit none
  private
  include 'fftw3.f03'
  public :: frozen_traces_fft
contains
  subroutine frozen_traces_fft(solution,mesh,g,values,status,workspace_limit,workspace_bytes,workers_used,tile_width)
    implicit none
    type(s_frozen_solution),intent(in),target :: solution
    integer,intent(in) :: mesh(3),g(:,:)
    complex(8),intent(out) :: values(:,:)
    integer,intent(out) :: status
    integer(8),intent(in) :: workspace_limit
    integer(8),optional,intent(out) :: workspace_bytes
    integer,optional,intent(out) :: workers_used,tile_width
    integer,parameter :: tile=128
    complex(c_double_complex),allocatable,target :: rho(:,:)
    complex(8),allocatable :: probes(:,:,:),accum(:,:,:)
    type(c_ptr),allocatable :: plans(:)
    integer,allocatable :: slots(:),failed(:)
    integer :: ng,nl,nr,ns,ngv,pairs,batch,blocks,workers,active,w,i,j,p,a,b,first,width,block,code
    integer :: dims(3),co(3),parent_scope(3),thread_scope(3)
    integer(8) :: points,elements,needed,offset,quota,fixed,per_pair
    status=1;values=0d0
    if(present(workspace_bytes))workspace_bytes=0_8
    if(present(workers_used))workers_used=0
    if(present(tile_width))tile_width=0
    !$ if(omp_in_parallel())return
    if(workspace_limit<0_8.or.any(mesh<1).or.size(g,1)/=3)return
    points=1_8
    do i=1,3
      if(points>int(huge(1),8)/mesh(i))return
      points=points*mesh(i)
    enddo
    if(.not.allocated(solution%left).or..not.allocated(solution%right).or. &
      .not.allocated(solution%coefficient))return
    ng=int(points);nl=size(solution%left,2);nr=size(solution%right,2)
    ns=size(solution%coefficient,3);ngv=size(g,2)
    if(size(solution%left,1)/=ng.or.size(solution%right,1)/=ng)return
    if(size(solution%coefficient,1)/=nl.or.size(solution%coefficient,2)/=nr)return
    if(any(shape(values)/=[ns,ngv]))return
    if(.not.screen_finite(solution%left).or..not.screen_finite(solution%right).or. &
      .not.screen_finite(solution%coefficient))return
    if(nl==0.or.nr==0.or.ns==0.or.ngv==0)then
      status=0;return
    endif
    if(int(nl,8)*nr>int(huge(1),8))return
    pairs=nl*nr;batch=min(tile,pairs);blocks=1+(pairs-1)/batch
    workers=1
    !$ workers=omp_get_max_threads()
    workers=max(1,min(workers,blocks))
    if(.not.exx_blas_concurrent_safe())workers=1
    status=2
    if(workspace_limit>0_8)then
      ! Preserve the selected workers; shrink only the shared tile width.
      quota=workspace_limit/16_8/workers
      fixed=int(ngv,8)*ns;per_pair=int(ng,8)+ngv
      if(quota<fixed)return
      if((quota-fixed)/per_pair<1_8)return
      batch=int(min(int(batch,8),(quota-fixed)/per_pair))
      blocks=1+(pairs-1)/batch
    endif
    elements=int(ng,8)*batch+int(batch,8)*ngv+int(ngv,8)*ns
    status=2
    if(elements>huge(1_8)/16_8/workers)return
    needed=elements*16_8*workers
    if(workspace_limit>0_8.and.needed>workspace_limit)return
    allocate(rho(int(ng,8)*batch,workers),probes(batch,ngv,workers),accum(ngv,ns,workers), &
      plans(workers),slots(ngv),failed(workers),stat=code)
    if(code/=0)return
    rho=0d0;accum=0d0;plans=c_null_ptr;failed=0
    do j=1,ngv
      co=modulo(g(:,j),mesh)
      slots(j)=1+co(1)+mesh(1)*(co(2)+mesh(2)*co(3))
    enddo
    dims=mesh(3:1:-1)
    do w=1,workers
      ! Planning/destruction is serial; each worker owns its plan and buffers.
      ! Execution uses the identical allocated addresses, retaining FFTW's
      ! planned alignment rather than disabling vectorized kernels.
      plans(w)=fftw_plan_many_dft(3,dims,batch,rho(:,w),dims,1,ng,rho(:,w),dims,1,ng, &
        FFTW_BACKWARD,FFTW_ESTIMATE)
      if(.not.c_associated(plans(w)))then
        call destroy(plans)
        return
      endif
    enddo
    call exx_blas_thread_control(1,parent_scope)
    active=1
    !$omp parallel default(shared) num_threads(workers) private(block,w,first,width,p,a,b,i,j,offset,thread_scope)
    call exx_blas_thread_control(1,thread_scope)
    !$omp single
    !$ active=omp_get_num_threads()
    !$omp end single
    !$omp do schedule(static)
    do block=0,blocks-1
      w=1
      !$ w=omp_get_thread_num()+1
      if(failed(w)/=0)cycle
      first=1+block*batch;width=min(batch,pairs-first+1);rho(:,w)=0d0
      do p=1,width
        a=1+mod(first+p-2,nl);b=1+(first+p-2)/nl;offset=int(p-1,8)*ng
        rho(offset+1:offset+ng,w)=conjg(solution%left(:,a))*solution%right(:,b)
      enddo
      if(.not.screen_finite(rho(:,w)))then
        failed(w)=1;cycle
      endif
      call fftw_execute_dft(plans(w),rho(:,w),rho(:,w))
      if(.not.screen_finite(rho(:,w)))then
        failed(w)=1;cycle
      endif
      do j=1,ngv
        do p=1,width
          probes(p,j,w)=rho(int(p-1,8)*ng+slots(j),w)
        enddo
      enddo
      ! BACKWARD is unnormalized: probes=N=L^H diag(exp(+iG.r)) R.
      ! Preserve the original coefficient leading dimension across each tile.
      call zgemm('C','N',ngv,ns,width,(1d0,0d0),probes(:,:,w),batch, &
        solution%coefficient(1+mod(first-1,nl),1+(first-1)/nl,1),pairs, &
        (1d0,0d0),accum(:,:,w),ngv)
    enddo
    !$omp end do
    call exx_blas_thread_control(0,thread_scope)
    !$omp end parallel
    call exx_blas_thread_control(0,parent_scope)
    call destroy(plans)
    status=1
    if(any(failed/=0).or..not.screen_finite(accum))return
    do w=1,workers
      do j=1,ngv
        values(:,j)=values(:,j)+accum(j,:,w)
      enddo
    enddo
    if(.not.screen_finite(values))return
    if(present(workspace_bytes))workspace_bytes=needed
    if(present(workers_used))workers_used=active
    if(present(tile_width))tile_width=batch
    status=0
  end subroutine

  subroutine destroy(plans)
    implicit none
    type(c_ptr),intent(inout) :: plans(:)
    integer :: w
    do w=1,size(plans)
      if(c_associated(plans(w)))call fftw_destroy_plan(plans(w))
      plans(w)=c_null_ptr
    enddo
  end subroutine
end module
