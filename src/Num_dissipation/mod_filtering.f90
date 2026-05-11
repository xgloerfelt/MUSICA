! ===============================================================================
module mod_filtering
! ===============================================================================
  !> Module for filtering variables
! ===============================================================================
  use mod_constant
  implicit none
  ! -----------------------------------------------------------------------------
  ! coefficients for centered filters
  real(wp) :: d3(0:1),d5(0:2),d7(0:3),d9(0:4),d11(0:5),d13(0:6)
  ! coefficients for noncentered filters
  real(wp) :: d15(7),d24(7)           ! 7pt-stencil
  real(wp) :: d28(11),d37(11),d46(11) ! 11pt-stencil
  ! coefficients for filtering shock
  real(wp) :: d2(1),d4(2),d6(3),d8(4),d10(5)
  ! filter amplitude
  real(wp) :: chi
  ! -----------------------------------------------------------------------------
  ! amplitude dissipation for filtering shock
  real(wp), private :: xnu0 ! low-order smoothing term
  real(wp), private :: xnu10,xnu8,xnu6,xnu4,xnu2
  real(wp) :: ratio
  real(wp) :: ceq6,ceq8,ceq10
  ! -----------------------------------------------------------------------------
  ! check of sensors and dissipation coefficients
  ! ---------------------------------------------
  logical :: check_sensor_Ducros=.false.
  logical :: check_sensor_Jameson=.false.
  logical :: check_sensor_Swanson=.false.
  logical :: check_sensor_Bhagatwala=.false.
  logical :: check_dissip_i=.false.
  logical :: check_dissip_j=.false.
  logical :: check_dissip_k=.false.
  logical :: check_switch_Edoh=.false.
  ! -----------------------------------------------------------------------------

  interface
     
     !===============================================================================
     ! Initialization routines
     !===============================================================================
     module subroutine init_coeff_filters(stencil,is_DRP)
       integer, intent(in) :: stencil
       logical, intent(in) :: is_DRP       
     end subroutine init_coeff_filters
     !===============================================================================
     module subroutine init_filtering(stencil,is_DRP,X_sf)
       integer, intent(in) :: stencil
       logical, intent(in) :: is_DRP
       real(wp), intent(in) :: X_sf       
     end subroutine init_filtering
     !===============================================================================
     module subroutine init_filter_shock(dissip_coeff,dissip_shock)
       real(wp), intent(in) :: dissip_coeff,dissip_shock
     end subroutine init_filter_shock
     !===============================================================================
     ! Filtering routines
     !===============================================================================
     module subroutine filtering_11pts
     end subroutine filtering_11pts
     !===============================================================================
     ! Filtering routines with shock-capturing capability
     !===============================================================================
     module subroutine filter_o10_shock
     end subroutine filter_o10_shock
     !===============================================================================

  end interface

end module mod_filtering
