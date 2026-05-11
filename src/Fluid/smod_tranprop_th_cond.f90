!=================================================================================
submodule (mod_tranprop) smod_tranprop_th_cond
!=================================================================================
  !> author: XG
  !> date: January 2024
  !> Submodule for routines computing thermal conductivity
!=================================================================================

contains

  !===============================================================================
  module function thconductivity_Prcost(mu,T,ro)
  !===============================================================================
    !> Constant Prandtl number law for thermal conductivity
    !> (only for pfg gases)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), intent(in) :: mu,T,ro
    real(wp) :: thconductivity_Prcost ! OUTPUT
    ! ----------------------------------------------------------------------------
    
    thconductivity_Prcost= var2*mu
    
  end function thconductivity_Prcost

end submodule smod_tranprop_th_cond
