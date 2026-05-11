!=================================================================================
module mod_eos
!=================================================================================
  !> Module to define pointer procedures for the chosen Equation of State (EoS)
!=================================================================================
  use mod_constant
  use mod_primitives ! for: primitives subroutines
  use warnstop
  implicit none
  ! ------------------------------------------------------------------------------
  ! Interfaces for procedure pointer
  ! ------------------------------------------------------------------------------
  abstract interface
     real(wp) function thermo_typ1(var1,var2)
       use precision
       implicit none
       real(wp), intent(in) :: var1,var2
     end function thermo_typ1
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     real(wp) function thermo_typ2(var1,var2,var3)
       use precision
       implicit none
       real(wp), intent(in) :: var1,var2,var3
     end function thermo_typ2
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     real(wp) function thermo_typ3(var1,var2,var3,var4)
       use precision
       implicit none
       real(wp), intent(in) :: var1,var2,var3,var4
     end function thermo_typ3
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     real(wp) function thermo_typ4(var1,var2,var3,var4,var5,var6)
       use precision
       implicit none
       real(wp), intent(in) :: var1,var2,var3,var4,var5,var6
     end function thermo_typ4
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     subroutine thermo_typ5(var1,var2,var3,var4,var5,var6,var7)
       use precision
       implicit none
       real(wp), intent(inout) :: var1,var2,var3
       real(wp), intent(in) :: var4,var5,var6,var7
     end subroutine thermo_typ5
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     subroutine thermo_typ6(var1,var2,var3,var4,var5,var6)
       use precision
       implicit none
       real(wp), intent(in) :: var1,var2
       real(wp), intent(inout) :: var4,var6
       real(wp), intent(out) :: var3,var5
     end subroutine thermo_typ6
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     subroutine thermo_noarg
       implicit none
     end subroutine thermo_noarg
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     subroutine thermo_charac(var1,var2,var3,var4,var5)
       use mod_grid
       implicit none
       real(wp), intent(inout) :: var1,var2,var3
       real(wp), intent(in) :: var4,var5
     end subroutine thermo_charac
  end interface
  ! ------------------------------------------------------------------------------
  procedure(thermo_typ1), pointer ::  avcalc_tro => null() &
                                   ,  c2calc_tro => null() &
                                   ,  cpcalc_tro => null() &
                                   ,  cvcalc_tro => null() &
                                   ,   ecalc_tro => null() &
                                   ,   gcalc_tro => null() &
                                   ,   pcalc_tro => null() &
                                   ,   scalc_tro => null() &
                                   ,dpdicalc_tro => null() &
                                   ,   vvol_d1   => null() &
                                   ,   vvol_d2   => null() &
                                   ,intpcalc_tro => null() &
                                   ,dedrocalc_tro=> null() &
                                   ,dedTcalc_tro => null() &
                                   ,dpdvcalc_tro => null() &
                                   ,dpdTcalc_tro => null()
  procedure(thermo_typ2), pointer ::   ecalc_pro => null() &
                                   , pcalc_roero => null() &
                                   ,   rocalc_ep => null() &
                                   ,   rocalc_ps => null() &
                                   ,   rocalc_pt => null() &
                                   ,   rocalc_st => null() &
                                   ,   tcalc_sro => null() &
                                   ,   tcalc_pro => null() &
                                   , tcalc_roero => null() &
                                   ,     vvol    => null()

  procedure(thermo_typ3), pointer ::   tcalc_ph  => null()
  
  procedure(thermo_typ4), pointer ::   tcalc_Hstot_=> null()
  
  procedure(thermo_typ5), pointer ::   tcalc_Hstot=> null()
  
  procedure(thermo_charac), pointer :: tcalc_Hstot_charac=> null()

  procedure(thermo_typ6), pointer ::   stagnation_calc => null()

  procedure(thermo_noarg), pointer :: primitives     => null(), &
                                      primitives_visc=> null()
  
  ! ------------------------------------------------------------------------------

contains

  !===============================================================================
  subroutine init_eos ! [called by musica_main]
  !===============================================================================
    !> Initializations of EoS & assign procedure pointers for EoS functions
  !===============================================================================
    use mod_eos_pfg
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------
    
    if (eos_type.eq.'pfg') then
       call init_eos_pfg
    else
       call mpistop('unplugged',0)       
    endif
    
    call assign_procedures_eos
    
  end subroutine init_eos
  
  !===============================================================================
  subroutine assign_procedures_eos
  !===============================================================================
    !> Initializations of EoS & assign procedure pointers for EoS functions
  !===============================================================================
    use mod_eos_pfg
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------
    
    if (eos_type.eq.'pfg') then
       
       ! primitive variables from conservative ones
       primitives => primitives_pfg
       primitives_visc => primitives_visc_pfg

       avcalc_tro => avcalc_tro_pfg
       c2calc_tro => c2calc_tro_pfg
       cpcalc_tro => cpcalc_tro_pfg
       cvcalc_tro => cvcalc_tro_pfg
       ecalc_tro => ecalc_tro_pfg
       gcalc_tro => gcalc_tro_pfg
       pcalc_tro => pcalc_tro_pfg
       scalc_tro => scalc_tro_pfg
       ecalc_pro => ecalc_pro_pfg
       pcalc_roero => pcalc_roero_pfg
       rocalc_pt => rocalc_pt_pfg
       rocalc_st => rocalc_st_pfg
       tcalc_ph  => tcalc_ph_pfg

       ! used for inflow BC (H_tot, s_tot, flow angle imposed)
       tcalc_Hstot_ => tcalc_Hstot_pfg_
       tcalc_Hstot => tcalc_Hstot_pfg

       ! NOT USED yet
       dpdicalc_tro => dpdicalc_tro_pfg
       dpdvcalc_tro => dpdvcalc_tro_pfg
       dpdTcalc_tro => dpdTcalc_tro_pfg
       dedrocalc_tro => dedrocalc_tro_pfg
       dedTcalc_tro => dedTcalc_tro_pfg
       rocalc_ep => rocalc_ep_pfg
       rocalc_ps => rocalc_ps_pfg
       tcalc_sro => tcalc_sro_pfg
       tcalc_pro => tcalc_pro_pfg
       tcalc_roero => tcalc_roero_pfg   

       ! function used to compute total quantities from static quantities
       stagnation_calc => stagnation_pfg

    else
       call mpistop('unplugged',0)       
    endif

  end subroutine assign_procedures_eos
  
end module mod_eos
