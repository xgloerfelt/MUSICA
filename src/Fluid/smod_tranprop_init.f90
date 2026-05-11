!=================================================================================
submodule (mod_tranprop) smod_tranprop_init
!=================================================================================
  !> author: XG
  !> date: January 2024
  !> Submodule to init/assign transport properties
!=================================================================================

contains

  !===============================================================================
  module subroutine init_viscosity
  !===============================================================================
    !> Initializations for viscosity computation
    !===============================================================================
    use mod_mpi
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i
    real(wp) :: n_OH,kv,mdmr,fct
    !!real(wp) :: sigma_c
    !!real(wp), parameter :: NA=6.022140857e23_wp ! Avogadro's constant
    ! ----------------------------------------------------------------------------

    if (eos_type.eq.'pfg'.or.eos_type.eq.'vdw') then
       
       ! Viscosity parameters for PFG/VDW EoS
       ! ------------------------------------
       if (visc_type=='K') then
          ! constants for Keyes' law
          if( fluidname.eq.'air') then
             mu0= 1.488e-6_wp
             S0 = 122.1_wp
             var1=-5.0_wp
          elseif (fluidname.eq.'nitrogen') then
             mu0= 1.418e-6_wp
             S0 = 116.4_wp
             var1=-5.0_wp
          else
             call mpistop('Keyes'' law not defined for this fluid!',0)
          endif          
       else
          if( fluidname.eq.'air') then
             ! constants for Sutherland/Power law
             T0 = 273.0_wp
             mu0= 1.716e-5_wp
             S0 = 110.4_wp
             ! store shortcut quantities for Sutherland
             cS0 = 1.4579326545176254e-06_wp
             var1=1.0_wp+S0/T0
          elseif (fluidname.eq.'pp11') then ! power law for PP11
             ! constants for Power law
             T0 = Tc
             mu0= 2.5e-5_wp
          elseif (fluidname.eq.'novec649') then ! power law for PP11
             ! constants for Power law
             T0 = Tc
             mu0= 2.5e-5_wp
          else
             call mpistop('no ref viscosity values for this fluid!',0)
          endif
       endif

       ! store other shortcut quantities
       var2 = cpfg/Pr      ! for thermal cond.! cp/Pr=lambda/mu
       if (visc_type=='P') then
          var3 = mu0/T0**nexp ! for power law
       endif

       ! Define viscosity law
       ! --------------------
       if (visc_type.eq.'S') then
          viscosity_law => viscosity_law_sutherland
       elseif (visc_type.eq.'K') then
          viscosity_law => viscosity_law_keyes
       elseif (visc_type.eq.'P') then
          viscosity_law => viscosity_law_power
       else
          call mpistop('Problem in init_viscosity',0)
       endif
       
       ! Define thermal conductivity law
       ! -------------------------------
       thconductivity => thconductivity_Prcost
       
    elseif (eos_type.eq.'ref') then       
       call mpistop('unplugged',0)       
    else
       call mpistop('unplugged',0)
    endif
    
  end subroutine init_viscosity

end submodule smod_tranprop_init
