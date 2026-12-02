!
!  Copyright 2017-2020 SALMON developers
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
!--------10--------20--------30--------40--------50--------60--------70--------80--------90--------100-------110-------120-------130
module salmon_global
  implicit none

!Parameters for pseudo-potential
  integer, parameter :: maxmki=10
   !shinohara
  integer :: ipsfileform(maxmki)   ! file format for pseudo potential
  character(16)  :: ps_format(maxmki)
! List of pseudopotential file formats
  integer,parameter :: n_Yabana_Bertsch_psformat = 1 !.rps
  integer,parameter :: n_ABINIT_psformat = 2 ! .pspnc
  integer,parameter :: n_FHI_psformat = 3 ! .cpi
  integer,parameter :: n_ABINITFHI_psformat = 4 ! .fhi

! Flag for atomic coordinate type
  integer :: iflag_atom_coor
  integer,parameter :: ntype_atom_coor_none      = 0
  integer,parameter :: ntype_atom_coor_cartesian = 1
  integer,parameter :: ntype_atom_coor_reduced   = 2

! Flag for suppress standard outputs 
  logical :: quiet

! For band
  integer,parameter :: max_num_of_segments = 10

  character(16)  :: calc_mode      !old input variable, but used as a flag; move later

!Input variables
!! &calculation
  character(32)  :: theory
  character(1)   :: yn_md
  character(1)   :: yn_opt
  character(1)   :: yn_dc
  character(1)   :: yn_conventional_from_dcdft
!! &control
  character(256) :: sysname
  character(256) :: base_directory
  character(1)   :: yn_restart
  character(256) :: directory_read_data
  character(1)   :: yn_self_checkpoint
  integer        :: checkpoint_interval
  character(1)   :: yn_reset_step_restart
  character(256) :: read_gs_restart_data
  character(256) :: write_gs_restart_data
  real(8)        :: time_shutdown
  character(20)  :: method_wf_distributor
  integer        :: nblock_wf_distribute
  !remove later
  character(1)   :: write_gs_wfn_k
  character(1)   :: write_rt_wfn_k

!! &units
  character(16)  :: unit_system
  character(16)  :: unit_time
  character(16)  :: unit_length
  character(16)  :: unit_energy
  character(16)  :: unit_charge

!! &parallel
  integer        :: nproc_k
  integer        :: nproc_ob
  integer        :: nproc_rgrid(3)
  character(1)   :: yn_ffte
  character(1)   :: yn_fftw
  character(1)   :: yn_scalapack
  character(1)   :: yn_gramschmidt_blas
  character(1)   :: yn_eigenexa
  character(1)   :: yn_diagonalization_red_mem
  character(32)  :: process_allocation

!! &system
  integer        :: iperiodic  !this is old keyword but still defined here
  character(1)   :: yn_periodic
  character(16)  :: spin
  real(8)        :: al(3)
  real(8)        :: al_vec1(3),al_vec2(3),al_vec3(3)
  integer        :: nstate
  integer        :: nelec
  integer        :: nelec_spin(2)
  real(8)        :: temperature
  real(8)        :: temperature_k
  integer        :: nelem
  integer        :: natom
  character(256) :: file_atom_coor
  character(256) :: file_atom_red_coor
  character(1)   :: yn_spinorbit
  character(3)   :: yn_symmetry
  character(16)  :: absorbing_boundary
  real(8)        :: imagnary_potential_w0
  real(8)        :: imagnary_potential_dr

!! &pseudo
  character(256) :: file_pseudo(maxmki)
  integer        :: lmax_ps(maxmki)
  integer        :: lloc_ps(maxmki)
  integer        :: izatom(maxmki)
  character(1)   :: yn_psmask
  real(8)        :: alpha_mask
  real(8)        :: gamma_mask
  real(8)        :: eta_mask

!! &functional
  character(64)  :: xc !, xcname
  character(64)  :: xname
  real(8) :: pbeh_coulomb_radius,rvv10_b,rvv10_c
  character(8) :: rvv10_fft
  integer :: rvv10_nq
  real(8) :: hse_omega ! Short-range screening, always in bohr^-1
  character(512) :: pbe0_rsh_file,hsex_rsh_file
  character(16) :: hsex_rsh_scalarization
  ! Derived from a validated atomic-unit record, not independently tunable input.
  real(8) :: pbe0_rsh_alpha=.25d0,pbe0_rsh_mu=0d0
  character(1) :: yn_hse_wannier
  character(1) :: yn_hsex_update_w,yn_hsex_prepare_w,yn_hsex_cohsex
  character(8) :: hsex_sex_mode='box'
  integer :: hsex_rt_pair_columns=0
  integer :: hsex_w_qgrid(3),hsex_w_boxes
  character(1) :: yn_hsex_head_only
  real(8) :: hsex_w_cutoff,hsex_w_eta,hsex_w_head_tol,hsex_w_eta_tol
  real(8) :: hsex_w_scale=1d0
  integer :: hsex_pdep_rank=0,hsex_pdep_qpoint(3)=[1,0,0]
  character(256) :: hsex_pdep_reference='pdep-reference.bin'
  integer :: hsex_reduced_target=0,hsex_reduced_qcount=4,hsex_reduced_maxrank=384
  integer :: hsex_reduced_batch=4
  real(8) :: hsex_reduced_tol=1d-6
  character(1) :: yn_hsex_reduced_symmetry='n',yn_hsex_reduced_reference='n'
  real(8) :: hsex_pdep_tol=1d-6
  integer :: hsex_pdep_maxiter=40
  character(256) :: hsex_pdep_basis_read='none',hsex_pdep_basis_write='none'
  integer :: hsex_projection_max_states=0
  real(8) :: hsex_projection_capture_tol=1d-8
  integer :: hsex_frozen_eigh_mib=0,hsex_frozen_reuse_mib=0
  integer :: hsex_screen_interval=0
  real(8) :: hsex_screen_energy=0d0 ! >0: update W per deposited-energy increment (input energy unit)
  integer :: hsex_frozen_rank=0,hsex_frozen_qpoint(3)=[1,0,0]
  real(8) :: hsex_frozen_tol=1d-5
  character(1) :: yn_hsex_frozen_reference='n'
  character(1) :: yn_hsex_frozen_optical='n'
  character(16) :: hsex_frozen_trace='fft'
  character(16) :: hsex_frozen_method='krylov' ! krylov: full H; sternheimer: PHP+QHQ
  integer :: hsex_frozen_trace_mib=0
  character(16) :: hsex_frozen_parallel='legacy',hsex_frozen_precondition='none'
  integer :: hsex_frozen_nproc_q=1
  character(16) :: hsex_frozen_window='none'
  real(8) :: hsex_frozen_window_time=20.670686667d0
  character(16) :: hsex_frozen_closure='strict'
  character(16) :: hsex_frozen_gamma='shell'
  character(1) :: yn_hsex_coherent_optical='n'
  character(1) :: yn_hsex_sternheimer_optical='n'
  character(16) :: hsex_sternheimer_kernel='both'
  real(8) :: hsex_coherent_omega=.125d0
  integer :: hsex_coherent_axis=3
  integer :: hsex_gauge_diagnostic_interval=0
  integer :: hsex_screen_step
  character(256) :: hsex_screening_w='none' ! Independent LDA kernel; TB RT reference remains unchanged
  character(16) :: hsex_w_solver='auto' ! Preserve dense scalar / matrix-free SOC defaults.
  character(256) :: hsex_probe_w
  character(1) :: yn_kli_rt_box_check,yn_out_kli_hamiltonian
  character(16) :: kli_mode
  real(8) :: kli_local_tol,kli_solve_tol,kli_hartree_tol
  integer :: kli_maxiter
  character(1) :: yn_exx_dc_mlwf ! n: canonical full-fragment SCF exchange
  real(8) :: exx_pre_scf_threshold ! automatic 1e-4 for eligible GS; explicit 0 disables PBE warmup
  integer :: exx_pre_scf_steps ! consecutive qualifying residuals
  logical :: exx_pre_scf_active=.false. ! runtime only, never serialized as target GS
  character(8) :: exx_ace_support ! occupied/source ACE construction vectors
  character(8) :: exx_pair_screening ! off/diagnose/on; discrete hybrid pair bound
  character(8) :: exx_factor_mode = 'off' ! off/strict/learned exact-factor history
  character(16) :: exx_k_algorithm = 'auto'
  character(120) :: exx_k_algorithm_reason = '' ! Derived input policy, not a namelist item
  character(1) :: yn_exx_spinor_pair_fft = ' ' ! Full-pair CPU spinor exchange
  character(1) :: yn_exx_fft_orbits = ' '
  character(1) :: yn_exx_k_pair_symmetry = ' ' ! Hermitian pairs without crystal symmetry
  character(1) :: yn_ace_shadow_diagnostic = 'n',yn_ace_export_factors = 'n'
  character(8) :: hse_sr_group_fft = 'off' ! off/direct/halo
  character(1) :: yn_hse_sr_wave_first = 'n',yn_hse_sr_return_sum = 'y',yn_hse_sr_pair_symmetry = 'n'
  real(8) :: hse_sr_radius = 0d0 ! input length, converted to bohr
  real(8) :: hse_sr_tolerance ! erfc(omega*R), zero disables finite-range convolution
  real(8) :: exx_pair_tolerance ! raw exchange action Frobenius budget, atomic units
  character(8) :: exx_kpoint_backend ! cpu/cufft full k-mesh exchange convolution
  character(8) :: exx_local_backend ! cpu/cufft compact exchange implementation
  integer :: exx_gpu_batch_size ! maximum local target batch per GPU rank
  character(8) :: exx_local_fft ! auto: exact compact convolution; off: full grid
  character(8) :: exx_surrogate_mode ! off or diagnostic trace; no ACTIVE propagation
  integer :: exx_factor_exact_interval,exx_factor_warmup_steps,exx_factor_history_frames,exx_factor_n_teach
  integer :: exx_surrogate_capacity,exx_surrogate_rank_max
  real(8) :: exx_surrogate_rank_rtol
  integer :: exx_mlwf_interval,exx_mlwf_maxiter
  real(8) :: exx_mlwf_radius ! input length, converted to bohr; 0=full support
  real(8) :: exx_mlwf_norm_fraction ! 0 disabled; otherwise per-source retained norm
  real(8) :: exx_mlwf_tolerance
  character(1) :: yn_hse_profile
  character(1) :: yn_hse_eigen_diagnostic
  character(1) :: yn_hse_solver_diagnostic
  character(1) :: yn_hse_wannier_snapshot
  integer :: hse_q_reduction(3)
  integer :: exx_worker_tile_divisor ! bounded scratch divisor; 0 follows chosen column groups
  integer :: exx_worker_rprime_groups ! column subgroups; 0 selects symmetry-aware balanced layout
  integer :: hse_block_rows
  character(64) :: hse_fft_layout
  character(256) :: hse_reference_export_directory
  character(64)  :: cname
  character(64)  :: alibx
  character(64)  :: alibc
  character(64)  :: alibxc
  real(8)        :: cval

!! &rgrid
  real(8)        :: dl(3)
  integer        :: num_rgrid(3)

!! &kgrid
  integer        :: num_kgrid(3)
  character(256) :: file_kw
  real(8)        :: dk_shift(3)
  character(1)   :: yn_gamma_centered

!! &tgrid
  integer        :: nt
  real(8)        :: dt
  integer        :: gram_schmidt_interval

!! &propagation
  integer        :: n_hamil
  character(16)  :: propagator
  character(1)   :: yn_fix_func
  character(1)   :: yn_predictor_corrector

!! &scf
  character(8)   :: method_init_wf
  integer        :: iseed_number_change
  character(8)   :: method_min
  integer        :: ncg,ncg_init
  character(16)  :: method_mixing
  real(8)        :: mixrate
  integer        :: nmemory_mb
  real(8)        :: alpha_mb
  integer        :: nmemory_p
  real(8)        :: beta_p
  character(1)   :: yn_auto_mixing
  real(8)        :: update_mixing_ratio
  integer        :: nscf
  character(1)   :: yn_subspace_diagonalization
  character(16)  :: convergence
  real(8)        :: threshold
  integer        :: nscf_init_redistribution
  integer        :: nscf_init_no_diagonal
  integer        :: nscf_init_mix_zero
  real(8)        :: conv_gap_mix_zero
  character(16)  :: method_init_density
  real(8)        :: magdir_atom(100)
  character(1)   :: yn_preconditioning
  real(8)        :: alpha_pre

!! &emfield
  character(2)   :: trans_longi
  character(16)  :: ae_shape1
  character(256) :: file_input1
  real(8)        :: e_impulse
  real(8)        :: E_amplitude1
  real(8)        :: I_wcm2_1
  real(8)        :: tw1
  real(8)        :: omega1
  real(8)        :: epdir_re1(3)
  real(8)        :: epdir_im1(3)
  real(8)        :: phi_cep1
  character(16)  :: ae_shape2
  real(8)        :: E_amplitude2
  real(8)        :: I_wcm2_2
  real(8)        :: tw2
  real(8)        :: omega2
  real(8)        :: epdir_re2(3)
  real(8)        :: epdir_im2(3)
  real(8)        :: phi_cep2
  real(8)        :: t1_t2
  real(8)        :: t1_start
  integer        :: num_dipole_source
  real(8)        :: vec_dipole_source(3,2)
  real(8)        :: cood_dipole_source(3,2)
  real(8)        :: rad_dipole_source

!! &singlescale
  character(32)  :: method_singlescale
  real(8)        :: cutoff_G2_emfield
  character(1)   :: yn_symmetrized_stencil
  character(1)   :: yn_put_wall_z_boundary
  real(8)        :: wall_height
  real(8)        :: wall_width

!! &multiscale
  character(16)  :: fdtddim
  character(16)  :: twod_shape
  integer        :: nx_m
  integer        :: ny_m
  integer        :: nz_m
  real(8)        :: hx_m
  real(8)        :: hy_m
  real(8)        :: hz_m
  integer        :: nksplit ! this parameter will be deprecated in a future release
  integer        :: nxysplit ! this parameter will be deprecated in a future release
  integer        :: nxvacl_m ! this parameter will be deprecated in a future release
  integer        :: nxvacr_m ! this parameter will be deprecated in a future release
  integer        :: nxvac_m(1:2)
  integer        :: nyvac_m(1:2)
  integer        :: nzvac_m(1:2)
  integer        :: nx_origin_m
  integer        :: ny_origin_m
  integer        :: nz_origin_m
  integer        :: out_ms_region_ix_m(1:2)
  integer        :: out_ms_region_iy_m(1:2)
  integer        :: out_ms_region_iz_m(1:2)
  character(256) :: file_macropoint
  character(1)   :: set_ini_coor_vel
  integer        :: nmacro_write_group
  integer        :: nmacro_chunk
  real(8)        :: rmat_ms(3, 3)

!! &maxwell
  real(8)        :: al_em(3)
  real(8)        :: dl_em(3)
  integer        :: num_rgrid_em(3)
  real(8)        :: at_em
  real(8)        :: dt_em
  integer        :: nt_em
  character(8)   :: boundary_em(3,2)
  character(256) :: shape_file
  integer        :: media_num
  character(16)  :: media_type(0:200)
  real(8)        :: epsilon_em(0:200)
  real(8)        :: mu_em(0:200)
  real(8)        :: sigma_em(0:200)
  integer        :: pole_num_ld(0:200)
  real(8)        :: omega_p_ld(0:200)
  real(8)        :: f_ld(0:200,1:100)
  real(8)        :: gamma_ld(0:200,1:100)
  real(8)        :: omega_ld(0:200,1:100)
  character(16)  :: wave_input
  real(8)        :: ek_dir1(3)
  real(8)        :: source_loc1(3)
  real(8)        :: gbeam_sigma_plane1(3)
  real(8)        :: gbeam_sigma_line1(3)
  real(8)        :: ek_dir2(3)
  real(8)        :: source_loc2(3)
  real(8)        :: gbeam_sigma_plane2(3)
  real(8)        :: gbeam_sigma_line2(3)
  integer        :: obs_num_em
  integer        :: obs_samp_em
  real(8)        :: obs_loc_em(200,3)
  real(8)        :: obs_plane_ene_em(200,100)
  character(1)   :: yn_obs_plane_em(200)
  character(1)   :: yn_obs_plane_integral_em(200)
  character(1)   :: yn_wf_em
  real(8)        :: film_thickness
  integer        :: media_id_pml(3,2)
  integer        :: media_id_source1
  integer        :: media_id_source2
  real(8)        :: bloch_k_em(3)
  character(4)   :: bloch_real_imag_em(3)
  integer        :: ase_num_em
  real(8)        :: ase_ene_min_em
  real(8)        :: ase_ene_max_em
  real(8)        :: ase_wav_min_em
  real(8)        :: ase_wav_max_em
  integer        :: ase_smedia_id_em
  real(8)        :: ase_box_cent_em(3)
  real(8)        :: ase_box_size_em(3)
  integer        :: art_num_em
  real(8)        :: art_ene_min_em
  real(8)        :: art_ene_max_em
  real(8)        :: art_wav_min_em
  real(8)        :: art_wav_max_em
  integer        :: art_smedia_id_em
  real(8)        :: art_plane_bot_em(3)
  real(8)        :: art_plane_top_em(3)
  character(1)   :: yn_make_shape
  character(1)   :: yn_output_shape
  character(1)   :: yn_copy_x
  character(1)   :: yn_copy_y
  character(1)   :: yn_copy_z
  character(6)   :: rot_type
  integer        :: n_s
  character(32)  :: typ_s(1000)
  integer        :: id_s(1000)
  real(8)        :: inf_s(1000,10)
  real(8)        :: ori_s(1000,3)
  real(8)        :: rot_s(1000,3)
  
!! &analysis
  character(2)   :: projection_option
  real(8)        :: threshold_projection
  integer        :: nenergy
  real(8)        :: de
  integer        :: out_rt_energy_step
  character(1)   :: yn_out_psi
  character(1)   :: yn_out_dos
  character(1)   :: yn_out_dos_set_fe_origin
  real(8)        :: out_dos_start
  real(8)        :: out_dos_end
  integer        :: out_dos_nenergy
  real(8)        :: out_dos_width
  character(16)  :: out_dos_function
  character(1)   :: yn_out_pdos
  character(1)   :: yn_out_dns
  character(1)   :: yn_out_dns_rt
  character(1)   :: yn_out_dns_ac_je
  character(1)   :: yn_out_micro_je
  integer        :: out_dns_rt_step
  integer        :: out_dns_ac_je_step
  integer        :: out_micro_je_step
  character(1)   :: out_old_dns
  character(1)   :: yn_out_dns_trans
  real(8)        :: out_dns_trans_energy
  character(1)   :: yn_out_elf
  character(1)   :: yn_out_elf_rt
  integer        :: out_elf_rt_step
  character(1)   :: yn_out_estatic_rt
  integer        :: out_estatic_rt_step
  character(1)   :: yn_out_rvf_rt
  integer        :: out_rvf_rt_step
  character(1)   :: yn_out_tm
  character(1)   :: yn_out_tm_bin
  character(1)   :: yn_out_gs_sgm_eps
  integer        :: out_gs_sgm_eps_mu_nu(2)
  real(8)        :: out_gs_sgm_eps_width
  integer        :: out_projection_step
  integer        :: out_ms_step
  character(16)  :: format_voxel_data
  integer        :: nsplit_voxel_data
  character(1)   :: yn_lr_w0_correction
  character(1)   :: yn_out_intraband_current
  character(1)   :: yn_out_current_decomposed
  integer        :: out_current_decomposed_step
  integer        :: out_rt_spin_step
  character(1)   :: yn_out_mag_decomposed_rt
  character(1)   :: yn_out_mag_micro_rt
  character(1)   :: yn_out_spin_current_decomposed
  character(1)   :: yn_out_spin_current_micro
  character(1)   :: yn_out_rt_energy_components
  character(1)   :: yn_out_perflog
  character(6)   :: format_perflog ! 'stdout','text','csv'
  
!! &poisson
  integer        :: layout_multipole
  integer        :: num_multipole_xyz(3)
  integer        :: lmax_multipole
  real(8)        :: threshold_cg
  character(9)   :: method_poisson ! 'cg','ft','dirichlet'

!! &ewald
  integer        :: newald
  real(8)        :: aewald
  real(8)        :: cutoff_r
  real(8)        :: cutoff_r_buff
  real(8)        :: cutoff_g

!! &opt
  integer        :: nopt
  real(8)        :: max_step_len_adjust
  real(8)        :: convrg_opt_fmax
  character(5)   :: method_opt ! 'bfgs','steep','fire'
  real(8)        :: step_steep
  real(8)        :: step_fire

!! &md
  character(10)  :: ensemble
  character(20)  :: thermostat
  integer        :: step_velocity_scaling
  integer        :: step_update_ps
  real(8)        :: temperature0_ion_k
  character(1)   :: yn_set_ini_velocity
  character(256) :: file_ini_velocity
  real(8)        :: thermostat_tau
  character(1)   :: yn_stop_system_momt

!! &jellium
  character(1)   :: yn_jm
  character(1)   :: yn_charge_neutral_jm
  character(1)   :: yn_output_dns_jm
  character(256) :: shape_file_jm
  integer        :: num_jm
  real(8)        :: rs_bohr_jm(200)
  integer        :: sphere_nion_jm(200)
  real(8)        :: sphere_loc_jm(200,3)

!! &atomic_coor
!! &atomic_red_coor
integer,allocatable :: kion(:)
real(8),allocatable :: Rion(:,:)
real(8),allocatable :: Rion_red(:,:)
character(1),allocatable :: flag_opt_atom(:)
character(256),allocatable :: atom_name(:)

!! &code
  character(1) :: yn_want_stencil_hand_vectorization
  character(1) :: yn_want_communication_overlapping
  character(10) :: stencil_openmp_mode  ! 'auto', 'orbital', 'rgrid'
  character(10) :: current_openmp_mode  ! 'auto', 'orbital', 'rgrid'
  character(10) :: force_openmp_mode    ! 'auto', 'orbital', 'rgrid'

!! &band
  character(3) :: lattice
  integer :: nref_band
  real(8) :: tol_esp_diff
  integer :: num_of_segments
  integer :: ndiv_segment(max_num_of_segments)
  real(8) :: kpt(3,max_num_of_segments+1)
  character(1) :: kpt_label(max_num_of_segments+1)
  
  !! &sbe 
  character(1)   :: yn_vnl_correction
  integer        :: num_sbe
  character(256) :: sysname_sbe(1:200)
  integer        :: nk_sbe(1:200)
  integer        :: nstate_sbe(1:200)
  integer        :: nelec_sbe(1:200)
  real(8)        :: al_sbe(3,200)
  real(8)        :: al_vec1_sbe(3,200),al_vec2_sbe(3,200),al_vec3_sbe(3,200)
  integer        :: norder_correction
  character(16)  :: gauge_sbe
  real(8)        :: t_2
  integer        :: am_s

  !! &dc
  integer        :: num_fragment(3)
  integer        :: num_rgrid_buffer(3)
  integer        :: nproc_rgrid_tot(3)
  character(256) :: file_atom_coor_frag
  character(1)   :: yn_out_dc_fragment_coor
  real(8)        :: xi_dc
  character(1)   :: yn_dc_lcfo
  character(1)   :: yn_dc_force_diagnostic
  character(1)   :: yn_dc_lcfo_diag
  character(16)  :: lcfo_eigensolver
  integer        :: lcfo_diag_chefsi_filter_degree
  integer        :: lcfo_diag_chefsi_filter_chunk_size
  integer        :: lcfo_diag_chefsi_max_cycle
  real(8)        :: lcfo_diag_chefsi_residual_tolerance
  integer        :: nstate_frag
  real(8)        :: energy_cut
  real(8)        :: lambda_cut

  !! &unfolding
  character(256) :: dm_unfold_option
  integer        :: num_lkgrid(3)
  integer        :: num_skgrid(3)
  integer        :: no_pr
  integer        :: out_dm_unfold_step
  character(1)   :: yn_out_mom_distr_gs
  character(1)   :: yn_out_mom_distr_rt
  integer        :: out_mom_distr_rt_step
  integer        :: nq_mom
  real(8)        :: dq_mom

end module salmon_global
