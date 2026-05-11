!=================================================================================
submodule (mod_tranprop) smod_tranprop_visc
!=================================================================================
  !> author: XG
  !> date: January 2024
  !> Submodule for routines computing dynamic viscosity
!=================================================================================

contains

  !===============================================================================
  module function viscosity_law_sutherland(T,ro)
  !===============================================================================
    !> Sutherland's law for viscosity (for perfect gas only)
    !> (rho is not used)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), intent(in) :: T,ro
    real(wp) :: viscosity_law_sutherland ! OUTPUT
    ! ----------------------------------------------------------------------------
    
    !viscosity_law_sutherland= mu0*sqrt(T/T0)*var1/(1.0_wp+S0/T)
    viscosity_law_sutherland= cS0*sqrt(T**3)/(T+S0)
    
  end function viscosity_law_sutherland

  !===============================================================================
  module function viscosity_law_keyes(T,ro)
  !===============================================================================
    !> Keyes's law for viscosity (for perfect gas only)
    !> (rho is not used)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), intent(in) :: T,ro
    real(wp) :: viscosity_law_keyes ! OUTPUT
    ! ----------------------------------------------------------------------------
    
    viscosity_law_keyes=mu0*sqrt(T)/(1.0_wp+S0/T*10**(var1/T))
   
  end function viscosity_law_keyes

  !===============================================================================
  module function viscosity_law_power(T,ro)
  !===============================================================================
    !> Power law for viscosity (exponent defined in feos_FLUID.ini)
    !> (rho is not used)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), intent(in) :: T,ro
    real(wp) :: viscosity_law_power ! OUTPUT
    ! ----------------------------------------------------------------------------
    
    viscosity_law_power= var3*T**nexp
    
  end function viscosity_law_power

end submodule smod_tranprop_visc
