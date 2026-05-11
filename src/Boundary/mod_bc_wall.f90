!================================================================================
module mod_bc_wall
!================================================================================
  !> Module to apply wall Boundary Conditions on conservative variables
  !> |_ version #1: all variables are imposed
  !> |_ version #2: advancement of rho at the wall => allow slip walls
!================================================================================
  use mod_flow  ! for: flow variables
  use mod_eos   ! for: rocalc_pt, ecalc_tro
  use mod_coeff_deriv ! for cextrp2, cextrp3
  implicit none
  !------------------------------------------------------------------------------
  real(wp), parameter :: onethird=1.0_wp/3.0_wp
  !------------------------------------------------------------------------------

  interface
     !==============================================================================
     ! Cartesian version #1 (all variables are imposed)
     !==============================================================================
     module subroutine bc_wall_kmin_adiabatic_dpdn
     end subroutine bc_wall_kmin_adiabatic_dpdn
     !==============================================================================
     module subroutine bc_wall_kmin_isotherm_dpdn
     end subroutine bc_wall_kmin_isotherm_dpdn
     !==============================================================================
     module subroutine bc_wall_kmax_adiabatic_dpdn
     end subroutine bc_wall_kmax_adiabatic_dpdn
     !==============================================================================
     module subroutine bc_wall_kmax_isotherm_dpdn
     end subroutine bc_wall_kmax_isotherm_dpdn
     !==============================================================================
     ! 2.5D curvilinear version #1 (all variables are imposed)
     !==============================================================================
     module subroutine bc_wall_imin_adiabatic_dpdn_c
     end subroutine bc_wall_imin_adiabatic_dpdn_c
     !==============================================================================
     module subroutine bc_wall_imin_isotherm_dpdn_c
     end subroutine bc_wall_imin_isotherm_dpdn_c
     !==============================================================================
     module subroutine bc_wall_imax_adiabatic_dpdn_c
     end subroutine bc_wall_imax_adiabatic_dpdn_c
     !==============================================================================
     module subroutine bc_wall_imax_isotherm_dpdn_c
     end subroutine bc_wall_imax_isotherm_dpdn_c
     !==============================================================================
     module subroutine bc_wall_jmin_adiabatic_dpdn_c
     end subroutine bc_wall_jmin_adiabatic_dpdn_c
     !==============================================================================
     module subroutine bc_wall_jmin_isotherm_dpdn_c
     end subroutine bc_wall_jmin_isotherm_dpdn_c
     !==============================================================================
     module subroutine bc_wall_jmax_adiabatic_dpdn_c
     end subroutine bc_wall_jmax_adiabatic_dpdn_c
     !==============================================================================
     module subroutine bc_wall_jmax_isotherm_dpdn_c
     end subroutine bc_wall_jmax_isotherm_dpdn_c
     !==============================================================================
  end interface

end module mod_bc_wall
