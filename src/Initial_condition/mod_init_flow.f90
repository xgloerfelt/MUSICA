!=================================================================================
module mod_init_flow
!=================================================================================
  !> Module to initialize flow
!=================================================================================
  use mod_mpi
  use mod_flow
  use mod_constant
  implicit none
  !-------------------------------------------------------------------------------
  ! Boundary layers
  integer :: n_LBL=0, n_TBL=0, n_TBL_RFM=0
  integer, dimension(:), allocatable :: loc_TBL,loc_LBL,jdel_LBL
  real(wp), dimension(:), allocatable :: Re_TBL,Re_LBL
  real(wp), dimension(:), allocatable :: d99_TBL,Tu_TBL,utau_TBL
  logical, dimension(:), allocatable :: is_TBL,is_RFM_TBL
  logical :: is_similarity=.true.
  !-------------------------------------------------------------------------------
  ! Pulse parameters
  logical :: is_pulse
  real(wp) :: ampl_pulse,b_pulse
  real(wp) :: x_pulse,y_pulse,z_pulse
  !-------------------------------------------------------------------------------
  ! Vortex parameters
  logical :: is_vortex
  integer :: type_vortex
  real(wp) :: x_vortex,y_vortex,z_vortex
  !-------------------------------------------------------------------------------

  interface
     !===============================================================================
     ! initialization main routines: smod_init_flow_main
     !===============================================================================
     module subroutine init_flow
     end subroutine init_flow
     !===============================================================================
     module subroutine init_thermo
     end subroutine init_thermo
     !=============================================================================
     module subroutine init_BC_ref
     end subroutine init_BC_ref
     !=============================================================================
     module subroutine adim_init
     end subroutine adim_init
     !===============================================================================
     ! initialization of particular cases: smod_init_flow_cases
     ! TGV, CHAN, Periodic hill, Cylinder, Turbomachinery,  Actuator,...
     !===============================================================================
     module subroutine init_tgv
     end subroutine init_tgv
     !===============================================================================
     module subroutine init_vel_chan
     end subroutine init_vel_chan
     !===============================================================================
     module subroutine init_vel_phill
     end subroutine init_vel_phill
     !===============================================================================
     module subroutine read_init2D_phill
     end subroutine read_init2D_phill
     !===============================================================================
     module subroutine init_vel_cyl
     end subroutine init_vel_cyl
     !==============================================================================
     module function AS1(r,rm,ra)
       real(wp) :: r,rm,ra,AS1
     end function AS1
     !===============================================================================
     module subroutine init_turbine
     end subroutine init_turbine
     !===============================================================================
     module subroutine init_vel_cm
     end subroutine init_vel_cm
     !===============================================================================
     module subroutine init_src
     end subroutine init_src
     !===============================================================================
     module subroutine add_shock
     end subroutine add_shock
     !===============================================================================
     module subroutine add_pulse
     end subroutine add_pulse
     !==============================================================================
     module subroutine add_vortex
     end subroutine add_vortex 
     !===============================================================================
     module subroutine init_vel_act
     end subroutine init_vel_act
     !===============================================================================
     module subroutine init_vel_vane
     end subroutine init_vel_vane
     !===============================================================================
     module subroutine init_vel_TE
     end subroutine init_vel_TE
     !===============================================================================
     ! add boundary layers: smod_init_flow_addBL
     !===============================================================================
     module subroutine init_addBL
     end subroutine init_addBL
     !===============================================================================
     module subroutine add_BL
     end subroutine add_BL
     !===============================================================================
     module subroutine add_lam_BL
     end subroutine add_lam_BL
     !===============================================================================
     module subroutine add_turb_BL
     end subroutine add_turb_BL
     !===============================================================================
     module subroutine add_BL_over_cavity
     end subroutine add_BL_over_cavity
  end interface
  
end module mod_init_flow
