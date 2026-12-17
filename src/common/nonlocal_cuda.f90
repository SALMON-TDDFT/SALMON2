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
! Host side of the tiled CUDA back-projection, built with USE_CUDA.
! Kept out of zpseudo so its OpenACC kernels compile unchanged.
module nonlocal_cuda
  implicit none
  private
  public :: back_projection_cuda, forward_projection_cuda, current_projection_cuda

  interface
    integer(c_int) function forward_projection_plan(natom, npsmax, nlma, mps, jxyz, ia_tbl, rinv, &
                                                    lb1, lb2, lb3, s2, s3) bind(C, name="forward_projection_plan")
      use iso_c_binding, only: c_int, c_long_long, c_double
      integer(c_int), value :: natom, npsmax, nlma, lb1, lb2, lb3
      integer(c_int), intent(in) :: mps(*), jxyz(*), ia_tbl(*)
      real(c_double), intent(in) :: rinv(*)
      integer(c_long_long), value :: s2, s3
    end function forward_projection_plan

    integer(c_int) function forward_projection(zekr, psi, uvpsi, nspin, nio, nik, nim, z2, z3, s4, s5, s6, s7, &
                                               ub2, ub3, ub4, ub5, zoff0, poff0, stream) &
                                               bind(C, name="forward_projection")
      use iso_c_binding, only: c_int, c_long_long, c_double_complex
      complex(c_double_complex), intent(in) :: zekr(*), psi(*)
      complex(c_double_complex), intent(inout) :: uvpsi(*)
      integer(c_int), value :: nspin, nio, nik, nim
      integer(c_long_long), value :: z2, z3, s4, s5, s6, s7, ub2, ub3, ub4, ub5, zoff0, poff0, stream
    end function forward_projection

    integer(c_int) function current_projection(zekr, psi, rxyz, w, nio, z2, s5, zoff0, poff0, stream, jw) &
                                               bind(C, name="current_projection")
      use iso_c_binding, only: c_int, c_long_long, c_double, c_double_complex
      complex(c_double_complex), intent(in) :: zekr(*), psi(*)
      real(c_double), intent(in) :: rxyz(*), w(*)
      integer(c_int), value :: nio
      integer(c_long_long), value :: z2, s5, zoff0, poff0, stream
      real(c_double), intent(out) :: jw(3)
    end function current_projection
    integer(c_int) function back_projection_plan(max_vi, kmax, v2nlma, k2ilma, k2j, z2) &
                                                 bind(C, name="back_projection_plan")
      use iso_c_binding, only: c_int, c_long_long
      integer(c_int), value :: max_vi, kmax
      integer(c_int), intent(in) :: v2nlma(*), k2ilma(*), k2j(*)
      integer(c_long_long), value :: z2
    end function back_projection_plan

    integer(c_int) function back_projection(zekr, ubox, htpsi, v2j, nspin, nio, nik, nim, ub2, ub3, ub4, ub5, z2, z3, &
                                            lb1, lb2, lb3, s2, s3, s4, s5, s6, s7, zoff0, hoff0, stream, fused, ar, ai) &
                                            bind(C, name="back_projection")
      use iso_c_binding, only: c_int, c_long_long, c_double, c_double_complex
      ! Assumed-size dummies take the address without target, which would make the caller's
      ! OpenACC kernels assume aliasing.
      complex(c_double_complex), intent(in) :: zekr(*), ubox(*)
      complex(c_double_complex), intent(inout) :: htpsi(*)
      integer(c_int), intent(in) :: v2j(*)
      integer(c_int), value :: nspin, nio, nik, nim, lb1, lb2, lb3, fused
      real(c_double), value :: ar, ai
      integer(c_long_long), value :: ub2, ub3, ub4, ub5, z2, z3, s2, s3, s4, s5, s6, s7, zoff0, hoff0, stream
    end function back_projection
  end interface

  ! Status codes returned by the kernel; keep in sync with cuda_stencil.h.
  integer, parameter :: st_ok = 0, st_shape = 1, st_device = 2, st_memory = 3, st_nofit = 4

contains

  ! The tables both projections read, rebuilt when ppg's or the grid strides change; s is psi's strides.
  subroutine projection_plan(ppg,tpsi,s,status)
    use structures, only: s_pp_grid, s_orbital
    use iso_c_binding, only: c_long_long
    implicit none
    type(s_pp_grid),intent(in) :: ppg
    type(s_orbital),intent(in) :: tpsi
    integer(c_long_long),intent(out) :: s(7)
    integer,intent(out) :: status
    integer,save :: plan_version = -1, plan_status = -1, plan_nps = -1
    integer(c_long_long),save :: plan_s2 = -1, plan_s3 = -1

    s(1) = 1
    s(2) = size(tpsi%zwf, 1)
    s(3) = s(2) * size(tpsi%zwf, 2)
    s(4) = s(3) * size(tpsi%zwf, 3)
    s(5) = s(4) * size(tpsi%zwf, 4)
    s(6) = s(5) * size(tpsi%zwf, 5)
    s(7) = s(6) * size(tpsi%zwf, 6)
    if (ppg%vi_tables_version /= plan_version .or. ppg%nps /= plan_nps .or. &
        s(2) /= plan_s2 .or. s(3) /= plan_s3) then
      plan_status = forward_projection_plan(size(ppg%mps), size(ppg%jxyz, 2), ppg%Nlma, ppg%mps, ppg%jxyz, &
                                            ppg%ia_tbl, ppg%rinv_uvu, lbound(tpsi%zwf, 1), lbound(tpsi%zwf, 2), &
                                            lbound(tpsi%zwf, 3), s(2), s(3))
      plan_version = ppg%vi_tables_version
      plan_nps = ppg%nps
      plan_s2 = s(2)
      plan_s3 = s(3)
    end if
    status = plan_status
  end subroutine projection_plan

  ! The nonlocal current of one spin on an undivided grid, summed over orbitals and k-points, and
  ! .true.; or .false. so the caller runs its own projection instead.
  logical function current_projection_cuda(ppg,psi,system,ispin,im,ik_s,ik_e,io_s,io_e,jw) result(done)
    use structures, only: s_pp_grid, s_orbital, s_dft_system
    use iso_c_binding, only: c_long_long
    use openacc, only: acc_get_cuda_stream, acc_async_sync
    implicit none
    type(s_pp_grid),intent(in) :: ppg
    type(s_orbital),intent(in) :: psi
    type(s_dft_system),intent(in) :: system
    integer,intent(in) :: ispin,im,ik_s,ik_e,io_s,io_e
    real(8),intent(out) :: jw(3)
    logical,save :: reported = .false.
    real(8) :: w(io_s:io_e), jk(3)
    integer :: ierr, ik
    integer(c_long_long) :: z3,s(7),stream

    jw = 0d0
    call projection_plan(ppg,psi,s,ierr)
    if (ierr == st_ok .and. size(ppg%rxyz, 2) /= size(ppg%jxyz, 2)) ierr = st_shape
    stream = transfer(acc_get_cuda_stream(acc_async_sync), stream)
    do ik = ik_s, ik_e
      if (ierr /= st_ok) exit
      z3 = int(size(ppg%zekr_uV, 1), c_long_long) * size(ppg%zekr_uV, 2)
      w(io_s:io_e) = system%rocc(io_s:io_e, ik, ispin) * system%wtk(ik)
      ierr = current_projection(ppg%zekr_uV, psi%zwf, ppg%rxyz, w, io_e - io_s + 1, &
                                int(size(ppg%zekr_uV, 1), c_long_long), s(5), &
                                (ik - lbound(ppg%zekr_uV, 3)) * z3, &
                                (ispin - lbound(psi%zwf, 4)) * s(4) + (io_s - lbound(psi%zwf, 5)) * s(5) &
                                + (ik - lbound(psi%zwf, 6)) * s(6) + (im - lbound(psi%zwf, 7)) * s(7), stream, jk)
      if (ierr == st_ok) jw = jw + jk
    end do
    done = (ierr == st_ok)
    if (.not. done) jw = 0d0
    call report('current projection', ierr, reported)
  end function current_projection_cuda

  ! Phase 1 of zpseudo, ubox = rinv_uvu * zekr_uV^H tpsi, and .true.; or .false. (ubox untouched)
  ! so the caller runs its own projection instead.
  logical function forward_projection_cuda(ppg,tpsi,ubox,Nspin,io_s,io_e,ik_s,ik_e,im_s,im_e) result(done)
    use structures, only: s_pp_grid, s_orbital
    use iso_c_binding, only: c_long_long
    use openacc, only: acc_get_cuda_stream, acc_async_sync
    implicit none
    type(s_pp_grid),intent(in) :: ppg
    type(s_orbital),intent(in) :: tpsi
    integer,intent(in) :: Nspin,io_s,io_e,ik_s,ik_e,im_s,im_e
    complex(8),intent(inout) :: ubox(ppg%Nlma,Nspin,io_s:io_e,ik_s:ik_e,im_s:im_e)
    logical,save :: reported = .false.
    integer :: ierr
    integer(c_long_long) :: z2,z3,ub2,ub3,ub4,ub5,s(7),stream

    call projection_plan(ppg,tpsi,s,ierr)
    if (ierr == st_ok) then
      z2 = size(ppg%zekr_uV, 1)
      z3 = z2 * size(ppg%zekr_uV, 2)
      ub2 = size(ubox, 1)
      ub3 = ub2 * Nspin
      ub4 = ub3 * (io_e - io_s + 1)
      ub5 = ub4 * (ik_e - ik_s + 1)
      stream = transfer(acc_get_cuda_stream(acc_async_sync), stream)
      ierr = forward_projection(ppg%zekr_uV, tpsi%zwf, ubox, Nspin, io_e - io_s + 1, ik_e - ik_s + 1, &
                                im_e - im_s + 1, z2, z3, s(4), s(5), s(6), s(7), ub2, ub3, ub4, ub5, &
                                (ik_s - lbound(ppg%zekr_uV, 3)) * z3, &
                                (io_s - lbound(tpsi%zwf, 5)) * s(5) + (ik_s - lbound(tpsi%zwf, 6)) * s(6) &
                                + (im_s - lbound(tpsi%zwf, 7)) * s(7), stream)
    end if
    done = (ierr == st_ok)
    call report('forward projection', ierr, reported)
  end function forward_projection_cuda

  ! Adds phase 2 of zpseudo, htpsi += zekr_uV ubox, and returns .true., or returns .false.
  ! (htpsi untouched) so the caller runs its own kernel instead.
  logical function back_projection_cuda(ppg,ubox,htpsi,Nspin,io_s,io_e,ik_s,ik_e,im_s,im_e) result(done)
    use structures, only: s_pp_grid, s_orbital
    use iso_c_binding, only: c_long_long
    use openacc, only: acc_get_cuda_stream, acc_async_sync
    use taylor_fuse
    implicit none
    type(s_pp_grid),intent(in) :: ppg
    integer,intent(in) :: Nspin,io_s,io_e,ik_s,ik_e,im_s,im_e
    complex(8),intent(in) :: ubox(ppg%Nlma,Nspin,io_s:io_e,ik_s:ik_e,im_s:im_e)
    type(s_orbital) :: htpsi
    integer,save :: plan_version = -1, plan_status = -1
    integer(c_long_long),save :: plan_z2 = -1
    logical,save :: reported = .false.
    integer :: ierr
    integer(c_long_long) :: z2,z3,ub2,ub3,ub4,ub5,s(7),stream

    z2 = size(ppg%zekr_uV, 1)
    if (ppg%vi_tables_version /= plan_version .or. z2 /= plan_z2) then
      plan_status = back_projection_plan(ppg%max_vi, size(ppg%k2ilma, 2), ppg%v2nlma, ppg%k2ilma, ppg%k2j, z2)
      plan_version = ppg%vi_tables_version
      plan_z2 = z2
    end if
    ierr = plan_status
    if (ierr == st_ok) then
      z3 = z2 * size(ppg%zekr_uV, 2)
      ub2 = size(ubox, 1)
      ub3 = ub2 * Nspin
      ub4 = ub3 * (io_e - io_s + 1)
      ub5 = ub4 * (ik_e - ik_s + 1)
      s(1) = 1
      s(2) = size(htpsi%zwf, 1)
      s(3) = s(2) * size(htpsi%zwf, 2)
      s(4) = s(3) * size(htpsi%zwf, 3)
      s(5) = s(4) * size(htpsi%zwf, 4)
      s(6) = s(5) * size(htpsi%zwf, 5)
      s(7) = s(6) * size(htpsi%zwf, 6)
      stream = transfer(acc_get_cuda_stream(acc_async_sync), stream)
      ierr = back_projection(ppg%zekr_uV, ubox, htpsi%zwf, ppg%v2j, Nspin, io_e - io_s + 1, ik_e - ik_s + 1, &
                             im_e - im_s + 1, ub2, ub3, ub4, ub5, z2, z3, &
                             lbound(htpsi%zwf, 1), lbound(htpsi%zwf, 2), lbound(htpsi%zwf, 3), &
                             s(2), s(3), s(4), s(5), s(6), s(7), (ik_s - lbound(ppg%zekr_uV, 3)) * z3, &
                             (ik_s - lbound(htpsi%zwf, 6)) * s(6) + (im_s - lbound(htpsi%zwf, 7)) * s(7), stream, &
                             merge(1, 0, taylor_fuse_request), taylor_fuse_ar, taylor_fuse_ai)
    end if
    done = (ierr == st_ok)
    if (done) taylor_fuse_projection_ran = .true.
    if (taylor_fuse_request .and. .not. done) error stop 'fused Taylor: CUDA back-projection declined'
    call report('back-projection', ierr, reported)
  end function back_projection_cuda

  ! One line on the root rank, the first time the kernel is reached.
  subroutine report(what, status, reported)
    use parallelization, only: nproc_id_global
    use communication, only: comm_is_root
    implicit none
    character(*),intent(in) :: what
    integer,intent(in) :: status
    logical,intent(inout) :: reported
    character(64) :: why
    if (reported) return
    reported = .true.
    if (.not. comm_is_root(nproc_id_global)) return
    select case (status)
    case (st_ok)
      write(*,'(3a)') ' CUDA ', what, ': active'
      return
    case (st_shape);  why = 'projector tables too large for the kernel'
    case (st_device); why = 'GPU older than sm_80'
    case (st_memory); why = 'arrays not in GPU-accessible memory'
    case (st_nofit);  why = 'shared memory does not fit this GPU'
    case default;     why = 'unknown status'
    end select
    write(*,'(4a)') ' CUDA ', what, ': not used, OpenACC instead: ', trim(why)
  end subroutine report

end module nonlocal_cuda
