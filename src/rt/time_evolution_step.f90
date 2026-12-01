!
!  Copyright 2019-2020 SALMON developers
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
!=======================================================================
!=======================================================================

#include "config.h"
SUBROUTINE time_evolution_step(Mit,itotNtime,itt,lg,mg,system,rt,info,stencil,xc_func,srg,srg_scalar, &
&   pp,ppg,ppn,spsi_in,spsi_out,tpsi,rho,rho_jm,rho_s,V_local,Vbox,Vh,Vh_stock1,Vh_stock2,Vxc,Vpsl,fg,energy, &
&   ewald,md,ofl,poisson,singlescale,unfold)
  use structures
#if defined(USE_HSE) || defined(USE_SCALAPACK)
  use ptcn_native,only:native_ptcn_step
#endif
  use noncollinear_module, only: snapshot_xc_noncollinear,average_xc_noncollinear
#ifdef USE_HSE
  use kli_hsex, only: hsex_stage,hsex_current,hsex_xc_energy,hsex_induced_energy,hsex_add
  use hsex_frozen_adapter, only: frozen_snapshot_probe
  use kli_hsex, only: hsex_update_frozen,hsex_probe_coherent,hsex_gauge_report
  use kli_scf, only: apply_frozen,kli_diagnostics
  use exx_native, only: exx_taylor_stage,exx_trace_corrected_endpoint,exx_factor_begin,exx_factor_endpoint,exx_ptcn_report_step
#endif
  use communication, only: comm_is_root, comm_summation, comm_bcast
  use density_matrix, only: calc_density, calc_current, calc_microscopic_current
  use writefield
  use timer
  use salmon_global
  use hsex_update_schedule, only: screen_schedule_decide,screen_now,screen_schedule_mark,screen_schedule_add_work, &
    screen_schedule_work
  use taylor_sub
  use const, only: umass
  use sendrecv_grid, only: s_sendrecv_grid
  use hartree_sub, only: hartree
  use Total_Energy, only: calc_Total_Energy_isolated, calc_Total_Energy_periodic, calc_eigen_energy, check_rion_update
  use force_sub, only: calc_force
  use md_sub, only: time_evolution_step_md_part1,time_evolution_step_md_part2, &
                    update_pseudo_rt
  use write_sub
  use hamiltonian, only: update_kvector_nonlocalpt, update_kvector_nonlocalpt_microAc, update_vlocal
  use fdtd_coulomb_gauge, only: fdtd_singlescale,fourier_singlescale
  use sendrecv_grid, only: update_overlap_complex8
  use salmon_xc, only: exchange_correlation,salmon_xctype_tbmbj
  use em_field, only: calcVbox, calc_emfields
  use dip, only: subdip
  use gram_schmidt_orth, only: gram_schmidt
  use dm_unfold_sub, only: dm_unfold
  use nvtx_wrapper
  use exx_functional, only: is_global_hybrid
  implicit none
  integer,intent(in)       :: itt
  integer,intent(in)       :: itotNtime
  type(s_rgrid),intent(in) :: lg
  type(s_rgrid),intent(in) :: mg
  type(s_dft_system),intent(inout) :: system
  type(s_rt),intent(inout) :: rt
  type(s_parallel_info),intent(in) :: info
  type(s_stencil),intent(inout) :: stencil
  type(s_xc_functional),intent(in) :: xc_func
  type(s_sendrecv_grid),intent(inout) :: srg,srg_scalar
  type(s_pp_info),intent(inout) :: pp
  type(s_pp_grid) :: ppg
!  type(s_pp_nlcc),intent(in)    :: ppn
  type(s_pp_nlcc),intent(inout)    :: ppn
  type(s_orbital),intent(inout) :: spsi_in,spsi_out
  type(s_orbital),intent(inout) :: tpsi ! temporary wavefunctions
  type(s_scalar), intent(inout) :: rho,rho_s(system%nspin),V_local(system%nspin),Vh,Vxc(system%nspin),Vpsl
  type(s_scalar), intent(in)    :: rho_jm
  type(s_scalar), intent(inout) :: Vh_stock1,Vh_stock2,Vbox
  type(s_poisson),intent(inout) :: poisson
  type(s_singlescale) :: singlescale
  type(s_reciprocal_grid) :: fg
  type(s_dft_energy) :: energy
  type(s_ewald_ion_ion) :: ewald
  type(s_md) :: md
  type(s_ofile) :: ofl
  type(s_unfold) :: unfold

  integer :: ix,iy,iz,iatom,is,nspin,Mit
  integer :: idensity, idiffDensity, ielf
  real(8) :: rNe  !, FionE(3,system%nion)
  real(8) :: curr_e_tmp(3,2), curr_i_tmp(3)  !??curr_e_tmp(3,nspin) ?
  real(8) :: frozen_energy_before
  character(100) :: comment_line
  logical :: rion_update,pbeh_mesh_md,hybrid_mesh_rt
  real(8) :: rion_endpoint(3,system%nion)
  integer :: ihpsieff
  call nvtxStartRange('time_evolution_step', __LINE__)
#ifdef USE_HSE
  call exx_factor_begin(itt,system,mg,info,spsi_in)
#endif
  call screen_schedule_decide(itt)

  spsi_out%update_zwf_overlap = .false. 
  nspin = system%nspin
  hybrid_mesh_rt=((xc=='hse06'.and.yn_hse_wannier=='y').or.is_global_hybrid(xc)) &
    .and.(yn_conventional_from_dcdft=='y'.or.is_global_hybrid(xc))
  pbeh_mesh_md=hybrid_mesh_rt.and.xc/='hse06'.and.yn_md=='y'

  call timer_begin(LOG_CALC_VBOX)
  
  idensity=0
  idiffDensity=1
  ielf=2

  ! for calc_total_energy_periodic
  if(yn_md=='y') then
    rion_update = .true.
  else
    rion_update = check_rion_update()
  endif

  if(ae_shape1 == 'impulse')then
    ihpsieff=0
  else 
    ihpsieff=1
  end if
  
  select case(iperiodic)
  case(0)
    if(ae_shape1 /= 'impulse') call calcVbox(mg,lg,itt,system,rt,Vbox)
    if(ihpsieff==1) then
!$OMP parallel do collapse(3) private(is,iz,iy,ix)
      do is=1,nspin
      do iz=mg%is(3),mg%ie(3)
      do iy=mg%is(2),mg%ie(2)
      do ix=mg%is(1),mg%ie(1)
        V_local(is)%f(ix,iy,iz) = V_local(is)%f(ix,iy,iz) + Vbox%f(ix,iy,iz)
      end do
      end do
      end do
      end do
    end if
  case(3)
    if(.not.singlescale%flag_use) then
      if(propagator == 'middlepoint'.or.propagator=='ptcn_mgga23'.or.propagator == 'hse_ptcn'.or. &
         propagator=='hse_taylor4'.or.propagator=='hse_taylor4_full') then
        system%vec_Ac(1:3) = 0.5d0* (rt%Ac_tot(1:3,itt)+rt%Ac_tot(1:3,itt-1))
      else if(propagator == 'aetrs') then
        system%vec_Ac(1:3) = rt%Ac_tot(1:3,itt)
      else
        stop 'invalid propagator'
      end if
      if(yn_jm=='n') call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
    end if
  end select

  call timer_end(LOG_CALC_VBOX)

  !(MD:part1 & update of pseudopotential)
  if(yn_md=='y') then
     call time_evolution_step_md_part1(itt,system,md)
     if(pbeh_mesh_md)then
       ! Mesh orbitals do not move with atoms. Propagate them with the nuclear
       ! Hamiltonian at the midpoint; endpoint projectors are rebuilt below.
       rion_endpoint=system%Rion
       system%Rion=.5d0*(md%Rion_last+rion_endpoint)
     endif
     call update_pseudo_rt(itt,info,system,lg,mg,poisson,fg,pp,ppg,ppn,Vpsl)
     if(pbeh_mesh_md)then
       call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
       call update_vlocal(mg,system%nspin,Vh,Vpsl,Vxc,V_local)
     endif
  endif

  if(system%nc_mgga23_payload%active.and.ppn%core23_complete) then
    ! The reference-core phase changes with A/c even before the orbitals move.
    ! Build the incoming-state operator at this step's midpoint field.
    call exchange_correlation(system,xc_func,mg,srg_scalar,srg,rho_s,pp,ppn,info, &
      spsi_in,stencil,Vxc,energy%E_xc)
  endif

  call timer_begin(LOG_CALC_TIME_PROPAGATION)
#if defined(USE_HSE) || defined(USE_SCALAPACK)
  if(propagator=='hse_ptcn'.or.propagator=='ptcn_mgga23')then
    call native_ptcn_step(dt,rt%Ac_tot(:,itt-1),rt%Ac_tot(:,itt),lg,mg,system,info,stencil,xc_func, &
      srg,srg_scalar,pp,ppg,ppn,spsi_in,spsi_out,rho,rho_s,V_local,Vh,Vxc,Vpsl,fg,poisson,energy)
  else
#endif

#ifdef USE_HSE
    if(propagator=='hse_taylor4'.or.propagator=='hse_taylor4_full') &
      call exx_taylor_stage(0)
#endif
#ifdef USE_HSE
  if(kli_mode=='hsex')call hsex_stage(system,mg,info,spsi_in,system%vec_Ac,0)
#endif
  if(propagator == 'aetrs')then
    call time_evolution_half_step_etrs
  else if(yn_predictor_corrector=='y' .or. xc_func%xctype(1)==salmon_xctype_tbmbj) then
    call predictor_corrector
  end if

  if(info%numo.ge.1)then
    ! spsi_in --> spsi_out (tpsi = working array)
    call taylor(mg,system,info,stencil,srg,spsi_in,spsi_out,tpsi,ppg,V_local,rt)
  end if
    
#ifdef USE_HSE
    if(propagator=='hse_taylor4'.or.propagator=='hse_taylor4_full')call exx_taylor_stage(2)
#endif
#if defined(USE_HSE) || defined(USE_SCALAPACK)
  endif
#endif
  call timer_end(LOG_CALC_TIME_PROPAGATION)
  if(pbeh_mesh_md)then
    system%Rion=rion_endpoint
    call update_pseudo_rt(itt,info,system,lg,mg,poisson,fg,pp,ppg,ppn,Vpsl)
    call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
  endif
  
  ! Gram Schmidt orghonormalization
  if((gram_schmidt_interval >= 1) .and. (mod(itt,gram_schmidt_interval) == 0)) then
    call gram_schmidt(system, mg, info, spsi_out)
  end if

  call timer_begin(LOG_CALC_RHO)

  call calc_density(system,rho_s,spsi_out,info,mg)

  call nvtxStartRange('time_evolution_step (1)', __LINE__)
  if(nspin==1)then
#ifdef USE_OPENACC
!$acc kernels copyin(mg, rho, rho_s)
!$acc loop independent collapse(3)
    do iz=mg%is(3),mg%ie(3)
    do iy=mg%is(2),mg%ie(2)
    do ix=mg%is(1),mg%ie(1)
      rho%f(ix,iy,iz) = rho_s(1)%f(ix,iy,iz)
    enddo
    enddo
    enddo
!$acc end kernels
#else
    !$omp workshare
    rho%f = rho_s(1)%f
    !$omp end workshare
#endif
  else if(nspin==2)then
#ifdef USE_OPENACC
!$acc kernels copyin(mg, rho, rho_s)
!$acc loop independent collapse(3)
    do iz=mg%is(3),mg%ie(3)
    do iy=mg%is(2),mg%ie(2)
    do ix=mg%is(1),mg%ie(1)
      rho%f(ix,iy,iz) = rho_s(1)%f(ix,iy,iz) + rho_s(2)%f(ix,iy,iz)
    enddo
    enddo
    enddo
!$acc end kernels
#else
    !$omp workshare
    rho%f = rho_s(1)%f + rho_s(2)%f
    !$omp end workshare
#endif
  end if
  call nvtxEndRange
  
  if(yn_jm=='y') rho%f = rho%f + rho_jm%f
  
  call timer_end(LOG_CALC_RHO)
  
  if(singlescale%flag_use .or. yn_out_micro_je=='y') then
    if(info%if_divide_rspace) then
      call update_overlap_complex8(srg, mg, spsi_out%zwf)
    end if
    spsi_out%update_zwf_overlap = .true.
    call calc_microscopic_current(system,mg,stencil,info,spsi_out,rt%j_e)
  end if

  if(system%nc_mgga23_payload%active.and.ppn%core23_complete.and.iperiodic==3) then
    ! Endpoint energy and core current need endpoint A, not the midpoint
    ! used for propagation. Refresh all XC coefficients below at that field.
    system%vec_Ac=rt%Ac_tot(:,itt)
    if(yn_jm=='n') call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
  endif

  if(yn_fix_func=='n') then
  
    call timer_begin(LOG_CALC_HARTREE)
    if(iperiodic==0 .and. itt/=1)then
      call nvtxStartRange('time_evolution_step (2)', __LINE__)
      Vh%f = 2.d0*Vh_stock1%f - Vh_stock2%f
      Vh_stock2%f = Vh_stock1%f
      call nvtxEndRange
    end if
    if(singlescale%flag_use .and. method_singlescale=='1d_fourier' .and. yn_ffte=='y') then
      call fourier_singlescale(lg,mg,info,fg,rho,rt%j_e,Vh,poisson,singlescale)
    else
      call hartree(lg,mg,info,system,fg,poisson,srg_scalar,stencil,rho,Vh)
    end if
    if(iperiodic==0 .and. itt/=1)then
      call nvtxStartRange('time_evolution_step (3)', __LINE__)
      Vh_stock1%f = Vh%f
      call nvtxEndRange
    end if
    call timer_end(LOG_CALC_HARTREE)

    call timer_begin(LOG_CALC_EXC_COR)
#ifdef USE_HSE
    if(kli_mode=='hsex'.or.kli_mode=='hsex_hartree')then
      if(kli_mode=='hsex')call hsex_stage(system,mg,info,spsi_out,rt%Ac_tot(:,itt),2)
      if(xc_func%xctype(1)==salmon_xctype_tbmbj)then
        call exchange_correlation(system,xc_func,mg,srg_scalar,srg,rho_s,pp,ppn,info,spsi_out,stencil,Vxc,energy%E_xc)
        energy%E_xc=energy%E_xc+hsex_induced_energy()
      else
        energy%E_xc=hsex_xc_energy(Vxc(1),rho_s(1),rt%rho0_s(1),system%hvol)
      endif
    else
#endif
    call exchange_correlation(system,xc_func,mg,srg_scalar,srg,rho_s,pp,ppn,info,spsi_out,stencil,Vxc,energy%E_xc)
#ifdef USE_HSE
    endif
#endif
#ifdef USE_HSE
      if(kli_mode=='frozen')call apply_frozen(Vxc,energy%E_xc)
      if(kli_mode=='instantaneous')call instant(.false.)
      if(kli_mode=='frozen'.or.kli_mode=='instantaneous')call kli_diagnostics(system,mg,info,spsi_out,rho_s,rt%rho0_s)
#endif
    call timer_end(LOG_CALC_EXC_COR)
    
  end if

  call update_vlocal(mg,system%nspin,Vh,Vpsl,Vxc,V_local)

! result

  if(hybrid_mesh_rt.or.kli_mode=='hsex'.or.xc=='hse06'.or.(xc=='nc_mgga23'.and.iperiodic==3))then
    ! Propagation uses midpoint A, but energy/current/force describe t_{n+1}.
    system%vec_Ac=rt%Ac_tot(:,itt)
    call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
  endif

  call timer_begin(LOG_CALC_PROJECTION)
#ifdef USE_HSE
  if(hsex_w_solver=='frozen'.and.yn_hsex_update_w=='y'.and.screen_now(itt))then
    frozen_energy_before=hsex_induced_energy()
    call hsex_update_frozen(itt,system,mg,info,spsi_out,V_local,stencil,srg,ppg)
    call hsex_stage(system,mg,info,spsi_out,system%vec_Ac,2)
    energy%E_xc=energy%E_xc-frozen_energy_before+hsex_induced_energy()
    call screen_schedule_mark(itt)
  else if(hsex_frozen_rank>0.and.hsex_w_solver=='auto'.and.itt==hsex_screen_step)then
    if(yn_hsex_coherent_optical=='y')then
      call hsex_probe_coherent(system,mg,info,spsi_out,V_local,stencil,srg,ppg)
    else
      call frozen_snapshot_probe(system,mg,info,spsi_out,V_local,stencil,srg,ppg,hsex_add)
    endif
  endif
#endif
  if(projection_option/='no'.and.(itt==1.or.itt==itotNtime.or. &
      screen_now(itt).or.mod(itt,out_projection_step)==0))then
    call projection(itt,ofl,dt,mg,system,info,stencil,V_local,ppg,spsi_out,energy,rt)
  end if
  call timer_end(LOG_CALC_PROJECTION)

  if(dm_unfold_option == 'super' .and. (itt==1.or.itt==itotNtime.or.mod(itt,out_dm_unfold_step)==0)) then
    call dm_unfold(itt,system,info,lg,ofl,spsi_out,unfold)
  end if

  if(itt==1.or.itt==itotNtime.or.mod(itt,out_rt_energy_step)==0)then
    call timer_begin(LOG_CALC_EIGEN_ENERGY)
    ! tpsi,spsi_in = working arrays
    call calc_eigen_energy(energy,spsi_out,tpsi,spsi_in,system,info,mg,V_local,stencil,srg,ppg)
    call timer_end(LOG_CALC_EIGEN_ENERGY)
  end if

  select case(iperiodic)
  case(0)

    call calc_Total_Energy_isolated(system,info,lg,mg,pp,ppg,fg,poisson,rho_s,Vh,Vxc,rion_update,energy)

  case(3)

    call timer_begin(LOG_CALC_TOTAL_ENERGY_PERIODIC)
    call calc_Total_Energy_periodic(mg,ewald,system,info,pp,ppg,fg,poisson,rion_update,energy)
    call timer_end(LOG_CALC_TOTAL_ENERGY_PERIODIC)

    if(singlescale%flag_use) then
      call timer_begin(LOG_CALC_SINGLESCALE)
      singlescale%E_electron = energy%E_tot
      call fdtd_singlescale(itt,lg,mg,system,info,rho, &
      & Vh,rt%j_e,srg_scalar,system%Ac_micro,system%div_Ac,singlescale)
      if(yn_jm=='n') call update_kvector_nonlocalpt_microAc(info%ik_s,info%ik_e,system,ppg)
      rt%curr(1:3,itt) = singlescale%curr_ave(1:3)
      call timer_end(LOG_CALC_SINGLESCALE)
    else
      call timer_begin(LOG_CALC_CURRENT)
      system%vec_Ac(1:3) = rt%Ac_tot(1:3,itt)
      ! Propagation uses midpoint A; current uses endpoint A. Refresh both
      ! kinetic and nonlocal phases for the validated HSE laser path as well.
      if (propagator=='hse_taylor4'.or.propagator=='hse_taylor4_full'.or.index(kli_mode,'hsex')==1) then
        if(yn_jm=='n') call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
      end if
      call calc_current(system,mg,stencil,info,srg,spsi_out,ppg,curr_e_tmp(1:3,1:nspin))
      spsi_out%update_zwf_overlap = .true.
#ifdef USE_HSE
      if(kli_mode=='hsex')call hsex_current(curr_e_tmp(:,1))
#endif
      call calc_emfields(itt,nspin,curr_e_tmp(1:3,1:nspin),rt)
      system%vec_Ac_ext(1:3) = rt%Ac_ext(1:3,itt)
      system%vec_E_ext(1:3)  = rt%E_ext (1:3,itt)
      system%vec_E(1:3)      = rt%E_tot (1:3,itt)
      call timer_end(LOG_CALC_CURRENT)
#ifdef USE_HSE
      if(kli_mode=='hsex'.and.hsex_gauge_diagnostic_interval>0)then
        if(mod(itt,hsex_gauge_diagnostic_interval)==0)call hsex_gauge_report(info,'step',itt)
      endif
#endif
    end if
    
    if(yn_md=='y') then
      call timer_begin(LOG_CALC_CURRENT_ION)
      call calc_current_ion(lg,system,pp,curr_i_tmp)
      call timer_end(LOG_CALC_CURRENT_ION)
    end if

  end select

  call timer_begin(LOG_WRITE_ENERGIES)
  call subdip(info%icomm_r,itt,rt,lg,mg,system,rho_s,rNe,poisson,energy%E_tot,pp)
  call timer_end(LOG_WRITE_ENERGIES)

  !(force)
  if(yn_md=='y' .or. yn_out_rvf_rt=='y')then  ! and or rvf flag in future
     call calc_force(system,pp,fg,info,mg,stencil,poisson,srg,ppg,spsi_out,ewald)

     !force on ion directly from field --- should put in calc_force?
!$omp parallel do private(iatom)
     do iatom=1,system%nion
        system%Force(:,iatom)= system%Force(:,iatom) + pp%Zps(Kion(iatom)) * rt%E_tot(:,itt)
     enddo
!$omp end parallel do

  endif

  !(MD: part2)
  if(yn_md=='y') call time_evolution_step_md_part2(system,md)
  if(pbeh_mesh_md)then
    ! The earlier ionic current used the half-step velocity. Output the same
    ! endpoint velocity as Tion and the trajectory for external-work accounting.
    call calc_current_ion(lg,system,pp,curr_i_tmp)
  endif

  call timer_begin(LOG_WRITE_RT_INFOS)
  ! Output 
  !(Export to SYSname_trj.xyz)
  if( (yn_md=='y'.or.yn_out_rvf_rt=='y') .and. mod(itt,out_rvf_rt_step)==0 )then
     write(comment_line,10) itt, itt*dt
10   format("#rt   step=",i8,"   time=",e16.6)
     if(yn_md=='y') write(comment_line,11) trim(comment_line),md%Temperature
11   format(a,"   T=",f12.4)
     if(yn_md=='y' .and. ensemble=="NVT" .and. thermostat=="nose-hoover") &
          &  write(comment_line,12) trim(comment_line), md%xi_nh
12   format(a,"  xi_nh=",e18.10)
     call write_xyz(comment_line,"add","rvf",system,ofl)
  endif


!  if( mod(itt,100) == 0 ) then
  if( mod(itt,1) == 0 ) then  !for debug
     !(Export to SYSname_rt.data)
     select case(iperiodic)
     case(0)
        call write_rt_data_0d(itt,ofl,dt,system,rt)
     case(3)
        call write_rt_data_3d(itt,ofl,dt,system,curr_e_tmp,curr_i_tmp)
     end select

     !(Export to SYSname_rt_energy.data)
     call write_rt_energy_data(itt,ofl,dt,energy,md)

  endif

  ! Field work per cell, Omega*J.dA (trapezoidal J). Defined without an energy
  ! functional; it equals E_tot-E_tot0 for functionals that have one.
  if(iperiodic==3)call screen_schedule_add_work(system%det_a*dot_product( &
    .5d0*(rt%curr(1:3,itt)+rt%curr(1:3,itt-1)),rt%Ac_tot(1:3,itt)-rt%Ac_tot(1:3,itt-1)))
  if((screen_now(itt).or.(itt==itotNtime.and.index(kli_mode,'hsex')==1)).and.comm_is_root(info%id_rko)) &
    write(*,'(a,i10,es22.12)')'HSEX_SCREEN_WORK step/field_work_per_cell ',itt,screen_schedule_work()

  if(yn_out_dns_rt=='y')then
    if(mod(itt,out_dns_rt_step)==0)then
      call write_dns(lg,mg,system,info,rho_s,rt%rho0_s,itt)
    end if
  end if
  if(yn_out_dns_ac_je=='y' .and. singlescale%flag_use)then
    if(mod(itt,out_dns_ac_je_step)==0)then
     !call write_dns_ac_je(info,mg,system,rho%f,rt%j_e,itt,"bin")
      call write_dns_ac_je(info,mg,system,rho%f,singlescale,itt,"bin")
    end if
  end if
  if(yn_out_micro_je=='y' .and. mod(itt,out_micro_je_step)==0) then
    call write_micro_je(lg,mg,system,info,itt,rho,rt%j_e)
  end if
  if(yn_out_elf_rt=='y')then
    if(mod(itt,out_elf_rt_step)==0)then
      call write_elf(itt,lg,mg,system,info,stencil,rho,srg,srg_scalar,spsi_in)
    end if
  end if
  if(yn_out_estatic_rt=='y')then
    if(mod(itt,out_estatic_rt_step)==0)then
      call write_estatic(lg,mg,system,stencil,info,Vh,srg_scalar,itt)
    end if
  end if
  
  if(yn_spinorbit=='y' .and. (itt==1.or.itt==itotNtime.or.mod(itt,out_rt_spin_step)==0)) then
    call write_rt_spin(itt,ofl,system,lg,mg,info,stencil,ppg,spsi_out)
  end if
  
  if(yn_out_current_decomposed=='y' &
  & .and. (itt==1.or.itt==itotNtime.or.mod(itt,out_current_decomposed_step)==0)) then
    call write_current_decomposed(itt,ofl,mg,system,info,stencil,srg,spsi_out,ppg)
  end if
  
  call timer_end(LOG_WRITE_RT_INFOS)

#ifdef USE_HSE
  ! One capture per completed step; predictor stages never call the collector.
  call exx_factor_endpoint(system,info,itt)
  call exx_ptcn_report_step(itt,info)
  call exx_trace_corrected_endpoint(system,info,itt,dt,itt==itotNtime,itotNtime)
#endif
  call nvtxEndRange
  return
  
contains

#ifdef USE_HSE
  subroutine instant(trial_step)
    use hamiltonian, only: hpsi
    use kli_scf, only: apply_kli_scf
    implicit none
    logical,intent(in)::trial_step
    type(s_scalar)::refv(system%nspin)
    type(s_orbital)::acted
    integer::s
    real(8)::ac(3),unused
    ! At the predicted/corrected endpoint use endpoint Hartree/XC and A,
    ! and the last committed SIC (explicit potential in projected H).
    ac=system%vec_Ac;system%vec_Ac=rt%Ac_tot(:,itt)
    call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
    do s=1,system%nspin
      call allocate_scalar(mg,refv(s));refv(s)%f=Vxc(s)%f+Vh%f+Vpsl%f
    enddo
    unused=0;call apply_frozen(refv,unused)
    call allocate_orbital_complex(system%nspin,mg,info,acted)
    call hpsi(spsi_out,acted,info,mg,refv,system,stencil,srg,ppg)
    call apply_kli_scf(system,mg,info,spsi_out,Vxc,energy%E_xc,acted,trial_step)
    call deallocate_orbital(acted)
    system%vec_Ac=ac;call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
  end subroutine
#endif
  subroutine predictor_corrector
    implicit none
    type(s_nc_mgga23_payload) :: nc_initial
    complex(8),allocatable :: xc_initial(:,:,:,:,:)
    real(8) :: V_tmp(mg%is(1):mg%ie(1),mg%is(2):mg%ie(2),mg%is(3):mg%ie(3),1:system%nspin)
    complex(8) :: psi_tmp(mg%is_array(1):mg%ie_array(1), &
                        & mg%is_array(2):mg%ie_array(2), &
                        & mg%is_array(3):mg%ie_array(3), &
                        & 1:system%nspin,info%io_s:info%io_e,info%ik_s:info%ik_e,info%im_s:info%im_e)
    call nvtxStartRange('predictor_corrector', __LINE__)
    if(system%nc_mgga23_payload%active) nc_initial=system%nc_mgga23_payload
    if(yn_spinorbit=='y'.and..not.system%nc_mgga23_payload%active) &
      call snapshot_xc_noncollinear(xc_initial)

    !$omp workshare
    V_tmp(:,:,:,1) = V_local(1)%f
    !$omp end workshare
    if(nspin==2) then
      !$omp workshare
      V_tmp(:,:,:,2) = V_local(2)%f
      !$omp end workshare
    end if
    
    !$omp workshare
    psi_tmp = spsi_in%zwf
    !$omp end workshare
    
!  if(functional == 'VS98' .or. functional == 'TPSS')then
!    tmass_t=tmass
!    tjr_t=tjr
!    tjr2_t=tjr2
!  end if
    
    ! spsi_in --> spsi_out (tpsi = working array)
    call taylor(mg,system,info,stencil,srg,spsi_in,spsi_out,tpsi,ppg,V_local,rt)
    
    call calc_density(system,rho_s,spsi_out,info,mg)
    if(nspin==1)then
      !$omp workshare
      rho%f = rho_s(1)%f
      !$omp end workshare
    else if(nspin==2)then
      !$omp workshare
      rho%f = rho_s(1)%f + rho_s(2)%f
      !$omp end workshare
    end if
    
    if(yn_jm=='y') rho%f = rho%f + rho_jm%f
    
    if(yn_fix_func=='n') then
      call hartree(lg,mg,info,system,fg,poisson,srg_scalar,stencil,rho,Vh)
#ifdef USE_HSE
      if(kli_mode=='hsex'.or.kli_mode=='hsex_hartree')then
        if(kli_mode=='hsex')call hsex_stage(system,mg,info,spsi_out,system%vec_Ac,1)
        if(xc_func%xctype(1)==salmon_xctype_tbmbj) &
          call exchange_correlation(system,xc_func,mg,srg_scalar,srg,rho_s,pp,ppn,info,spsi_out,stencil,Vxc,energy%E_xc)
      else
#endif
      call exchange_correlation(system,xc_func,mg,srg_scalar,srg,rho_s,pp,ppn,info,spsi_out,stencil,Vxc,energy%E_xc)
#ifdef USE_HSE
      endif
#endif
#ifdef USE_HSE
      if(kli_mode=='frozen')call apply_frozen(Vxc,energy%E_xc)
      if(kli_mode=='instantaneous')call instant(.true.)
#endif
    end if
    call update_vlocal(mg,system%nspin,Vh,Vpsl,Vxc,V_local)
    
    !$omp workshare
    V_local(1)%f = 0.5d0* ( V_tmp(:,:,:,1) + V_local(1)%f )
    !$omp end workshare
    if(nspin==2) then
      !$omp workshare
      V_local(2)%f = 0.5d0* ( V_tmp(:,:,:,2) + V_local(2)%f )
      !$omp end workshare
    end if
    
    if(allocated(xc_initial)) call average_xc_noncollinear(xc_initial)
    if(nc_initial%active) then
      system%nc_mgga23_payload%local=0.5d0*(nc_initial%local+system%nc_mgga23_payload%local)
      system%nc_mgga23_payload%tau=0.5d0*(nc_initial%tau+system%nc_mgga23_payload%tau)
      system%nc_mgga23_payload%current=0.5d0*(nc_initial%current+system%nc_mgga23_payload%current)
    endif
    !$omp workshare
    spsi_in%zwf = psi_tmp
    !$omp end workshare

#ifdef USE_HSE
    if(propagator=='hse_taylor4'.or.propagator=='hse_taylor4_full')call exx_taylor_stage(1)
#endif

!  if(functional == 'VS98' .or. functional == 'TPSS')then
!    tmass=0.5d0*(tmass+tmass_t)
!    tjr=0.5d0*(tjr+tjr_t)
!    tjr2=0.5d0*(tjr2+tjr2_t)
!  end if
    
    call nvtxEndRange
    return
  end subroutine predictor_corrector

  subroutine time_evolution_half_step_etrs
    implicit none
    call nvtxStartRange('time_evolution_half_step_etrs', __LINE__)

    if(info%numo.ge.1)then
      ! spsi_in --> spsi_out (tpsi = working array)
      call taylor(mg,system,info,stencil,srg,spsi_in,spsi_out,tpsi,ppg,V_local,rt)
    end if

!$OMP parallel do private(is,iz,iy,ix) collapse(3)
    do is=1,nspin
    do iz=mg%is(3),mg%ie(3)
    do iy=mg%is(2),mg%ie(2)
    do ix=mg%is(1),mg%ie(1)
      rt%vloc_t(is)%f(ix,iy,iz) = V_local(is)%f(ix,iy,iz)
      rt%vloc_new(is)%f(ix,iy,iz) = 3d0*V_local(is)%f(ix,iy,iz) - 3d0*rt%vloc_old(is,1)%f(ix,iy,iz) + rt%vloc_old(is,2)%f(ix,iy,iz)
      rt%vloc_old(is,2)%f(ix,iy,iz) = rt%vloc_old(is,1)%f(ix,iy,iz)
      rt%vloc_old(is,1)%f(ix,iy,iz) = V_local(is)%f(ix,iy,iz)
      V_local(is)%f(ix,iy,iz) = rt%vloc_new(is)%f(ix,iy,iz)
    end do
    end do
    end do
    end do


  select case(iperiodic)
  case(0)
    if(ae_shape1 /= 'impulse') call calcVbox(mg,lg,itt+1,system,rt,Vbox)
    if(ihpsieff==1) then
!$OMP parallel do collapse(3) private(is,iz,iy,ix)
      do is=1,nspin
      do iz=mg%is(3),mg%ie(3)
      do iy=mg%is(2),mg%ie(2)
      do ix=mg%is(1),mg%ie(1)
        V_local(is)%f(ix,iy,iz) = V_local(is)%f(ix,iy,iz) + Vbox%f(ix,iy,iz)
      end do
      end do
      end do
      end do
    end if
  case(3)
    if(.not.singlescale%flag_use) then
      system%vec_Ac(1:3) = rt%Ac_ext(1:3,itt+1) + 2d0*rt%Ac_ind(1:3,itt) - rt%Ac_ind(1:3,itt-1)
      system%vec_Ac_ext(1:3) = rt%Ac_ext(1:3,itt+1)
      call update_kvector_nonlocalpt(info%ik_s,info%ik_e,system,ppg)
    end if
  end select

  spsi_in%zwf = spsi_out%zwf

! self-consistent loop will be implemented for ETRS propagator

    call nvtxEndRange
  end subroutine time_evolution_half_step_etrs

END SUBROUTINE time_evolution_step

subroutine calc_current_ion(lg,system,pp,curr_i)
  use structures
  use salmon_global, only: natom,Kion
  use nvtx_wrapper
  implicit none
  type(s_rgrid),intent(in) :: lg
  type(s_dft_system) :: system
  type(s_pp_info) :: pp
  integer :: ia
  real(8) :: curr_i(3)
  call nvtxStartRange('calc_current_ion', __LINE__)

  !AY memo
  !current of ion: defined by positive charge-->pulse sign
  !This is matter current & = electric current.
  !Be carefull, current by electrons is defined by matter current.
  !Then, total electric current = -curr + curr_ion
  !Be carefull, The definition in ARTED & multiscale is different.
  curr_i(:)=0d0
  do ia=1,natom
     curr_i(:) = curr_i(:) + pp%Zps(Kion(ia)) * system%Velocity(:,ia)
    !curr_i(:) = curr_i(:) - pp%Zps(Kion(ia)) * system%Velocity(:,ia)
  enddo
  curr_i(:) = curr_i(:)/(dble(lg%num(1)*lg%num(2)*lg%num(3))*system%Hvol)

  call nvtxEndRange
end subroutine calc_current_ion
