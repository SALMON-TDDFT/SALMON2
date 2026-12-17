!
!  Copyright 2026 SALMON developers
!
!  Licensed under the Apache License, Version 2.0 (the "License");
!  you may not use this file except in compliance with the License.
!  You may obtain a copy of the License at
!
!      http://www.apache.org/licenses/LICENSE-2.0
!
!  Unless required by applicable law or agreed to in writing, software
!  distributed under the License is distributed on an "AS IS" BASIS,
!  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!  See the License for the specific language governing permissions and
!  limitations under the License.
!
! Host side of the CUDA density sum, built with USE_CUDA.
! Kept out of density_matrix so its OpenACC kernels compile unchanged.
module density_cuda
  implicit none
  private
  public :: density_sum_cuda

  interface
    integer(c_int) function density_sum(psi, w, rho, nx, ny, nz, nio, nik, py, pz, po, pk, stream) &
                                        bind(C, name="density_sum")
      use iso_c_binding, only: c_int, c_long_long, c_double, c_double_complex
      ! Assumed-size dummies take the address without target, which would make the caller's
      ! OpenACC kernels assume aliasing.
      complex(c_double_complex), intent(in) :: psi(*)
      real(c_double), intent(in) :: w(*)
      real(c_double), intent(inout) :: rho(*)
      integer(c_int), value :: nx, ny, nz, nio, nik
      integer(c_long_long), value :: py, pz, po, pk, stream
    end function density_sum
  end interface

  ! Status codes returned by the kernel; keep in sync with cuda_stencil.h.
  integer, parameter :: st_ok = 0, st_device = 2, st_memory = 3

contains

  ! Sets rho(nx,ny,nz) for one spin and im as calc_density's complex loop does and returns .true.,
  ! or returns .false. (rho untouched) so that loop runs instead.
  logical function density_sum_cuda(psi,system,info,mg,ispin,im,rho) result(done)
    use structures, only: s_orbital, s_dft_system, s_parallel_info, s_rgrid
    use iso_c_binding, only: c_long_long, c_double
    use openacc, only: acc_get_cuda_stream, acc_async_sync
    implicit none
    type(s_orbital),intent(in) :: psi
    type(s_dft_system),intent(in) :: system
    type(s_parallel_info),intent(in) :: info
    type(s_rgrid),intent(in) :: mg
    integer,intent(in) :: ispin,im
    real(c_double),intent(inout) :: rho(*)
    integer,save :: status = st_ok
    logical,save :: reported = .false.
    real(c_double),allocatable :: w(:,:)
    integer :: ik,io
    integer(c_long_long) :: py,pz,po,pk,stream

    done = .false.
    ! A failed first call keeps the OpenACC loop for the rest of the run.
    if (status /= st_ok) return
    py = size(psi%zwf, 1)
    pz = py * size(psi%zwf, 2)
    po = pz * size(psi%zwf, 3) * size(psi%zwf, 4)
    pk = po * size(psi%zwf, 5)
    allocate(w(info%io_s:info%io_e, info%ik_s:info%ik_e))
    do ik = info%ik_s, info%ik_e
    do io = info%io_s, info%io_e
      w(io,ik) = system%rocc(io,ik,ispin) * system%wtk(ik)
    end do
    end do
    stream = transfer(acc_get_cuda_stream(acc_async_sync), stream)
    status = density_sum(psi%zwf(mg%is(1),mg%is(2),mg%is(3),ispin,info%io_s,info%ik_s,im), w, rho, &
                         mg%num(1), mg%num(2), mg%num(3), size(w,1), size(w,2), py, pz, po, pk, stream)
    call report(status, reported)
    done = status == st_ok
  end function density_sum_cuda

  ! One line on the root rank, the first time the sum is reached.
  subroutine report(status, reported)
    use parallelization, only: nproc_id_global
    use communication, only: comm_is_root
    implicit none
    integer,intent(in) :: status
    logical,intent(inout) :: reported
    character(64) :: why
    if (reported) return
    reported = .true.
    if (.not. comm_is_root(nproc_id_global)) return
    select case (status)
    case (st_ok)
      write(*,'(a)') ' CUDA density sum: active'
      return
    case (st_device); why = 'GPU older than sm_80'
    case (st_memory); why = 'orbitals or density not in GPU-accessible memory'
    case default;     why = 'unknown status'
    end select
    write(*,'(a,a)') ' CUDA density sum: not used, OpenACC instead: ', trim(why)
  end subroutine report

end module density_cuda
