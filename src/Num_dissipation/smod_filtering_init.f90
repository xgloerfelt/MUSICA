!=================================================================================
submodule (mod_filtering) smod_filtering_init
!=================================================================================
  !> author: XG
  !> date: January 2025
  !> submodule for initializing solution-filtering
!=================================================================================

contains

  !==============================================================================
  module subroutine init_coeff_filters(stencil,is_DRP)
  !==============================================================================
    !> Initialization of selective filter coefficients
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    ! Scheme parameters
    integer, intent(in) :: stencil
    logical, intent(in) :: is_DRP
    ! ---------------------------------------------------------------------------

    ! Standard filter order 2 (3pts)
    ! -----------------------
    d3(0)=  0.50_wp
    d3(1)= -0.25_wp

    ! Standard filter order 4 (5pts)
    ! -----------------------
    d5(0)=  6.0_wp/16.0_wp
    d5(1)= -4.0_wp/16.0_wp
    d5(2)=  1.0_wp/16.0_wp

    if (stencil<7) return

    ! Standard filter order 6 (7pts)
    ! -----------------------
    d7(0)=  20.0_wp/64.0_wp
    d7(1)= -15.0_wp/64.0_wp
    d7(2)=   6.0_wp/64.0_wp
    d7(3)= - 1.0_wp/64.0_wp

    if (stencil<9) return

    ! Standard filter order 8 (9pts)
    ! -----------------------
    d9(0)=  70.0_wp/256.0_wp
    d9(1)= -56.0_wp/256.0_wp
    d9(2)=  28.0_wp/256.0_wp
    d9(3)= - 8.0_wp/256.0_wp
    d9(4)=   1.0_wp/256.0_wp

    if (stencil<11) return

    ! Standard filter order 10 (11pts)
    ! ------------------------
    d11(0)= 252.0_wp/1024.0_wp
    d11(1)=-210.0_wp/1024.0_wp
    d11(2)= 120.0_wp/1024.0_wp
    d11(3)=- 45.0_wp/1024.0_wp
    d11(4)=  10.0_wp/1024.0_wp
    d11(5)=-  1.0_wp/1024.0_wp

    ! if DRP (Dispersion Relation Preserving) and 11-pt stencil,
    ! replace by optimized scheme
    if ((stencil==11).and.(is_DRP)) then
       ! DRP filter 11 points (DRP order 2)
       ! ----------------------------------
       ! [Bogey & Bailly JCP 2004]
       !d11(0)=  0.215044884112_wp
       !d11(1)= -0.187772883589_wp
       !d11(2)=  0.123755948787_wp
       !d11(3)= -0.059227575576_wp
       !d11(4)=  0.018721609157_wp
       !d11(5)= -0.002999540835_wp

       ! DRP filter 11 points (DRP order 6)
       ! ----------------------------------
       ! [Bogey, de Cacqueray, Bailly JCP 2009]
       d11(0)=  0.234810479761700_wp
       d11(1)= -0.199250131285813_wp
       d11(2)=  0.120198310245186_wp
       d11(3)= -0.049303775636020_wp
       d11(4)=  0.012396449873964_wp
       d11(5)= -0.001446093078167_wp
    endif

    ! Optimized boundary filters
    ! --------------------------
    ! [Berland, Marsden, Bogey & Bailly JCP 2007]

    ! Boundary filter - Non-centered stencil 1-5
    d15(1)= -0.085777408970_wp+ 0.000000000001_wp ! modified
    d15(2)=  0.277628171524_wp
    d15(3)= -0.356848072173_wp
    d15(4)=  0.223119093072_wp
    d15(5)= -0.057347064865_wp
    d15(6)= -0.000747264596_wp
    d15(7)= -0.000027453993_wp

    ! Boundary filter - Non-centered stencil 2-4
    d24(1)=  0.032649010764_wp
    d24(2)= -0.143339502575_wp
    d24(3)=  0.273321177980_wp
    d24(4)= -0.294622121167_wp
    d24(5)=  0.186711738069_wp
    d24(6)= -0.062038376258_wp
    d24(7)=  0.007318073189_wp

    ! Boundary filter - Non-centered stencil 2-8
    d28(1) =  0.0307159855992469_wp
    d28(2) = -0.148395705486028_wp
    d28(3) =  0.312055385963757_wp
    d28(4) = -0.363202245195514_wp
    d28(5) =  0.230145457063431_wp
    d28(6) = -0.0412316564605079_wp
    d28(7) = -0.0531024700805787_wp
    d28(8) =  0.0494343261171287_wp
    d28(9) = -0.0198143585458560_wp
    d28(10)=  0.00339528102492129_wp
    d28(11)=  0.0_wp

    ! Boundary filter - Non-centered stencil 3-7
    d37(1) = -0.000054596010_wp
    d37(2) =  0.042124772446_wp
    d37(3) = -0.173103107841_wp
    d37(4) =  0.299615871352_wp
    d37(5) = -0.276543612935_wp
    d37(6) =  0.131223506571_wp
    d37(7) = -0.023424966418_wp
    d37(8) =  0.013937561779_wp
    d37(9) = -0.024565095706_wp
    d37(10)=  0.013098287852_wp
    d37(11)= -0.002308621090_wp

    ! Boundary filter - Non-centered stencil 4-6
    d46(1) =  0.008391235145_wp
    d46(2) = -0.047402506444_wp
    d46(3) =  0.121438547725_wp
    d46(4) = -0.200063042812_wp
    d46(5) =  0.240069047836_wp
    d46(6) = -0.207269200140_wp- 0.000000000001_wp ! modified
    d46(7) =  0.122263107844_wp- 0.000000000001_wp ! modified
    d46(8) = -0.047121062819_wp
    d46(9) =  0.009014891495_wp
    d46(10)=  0.001855812216_wp
    d46(11)= -0.001176830044_wp

    if (stencil<13) return

    ! DRP filter 13 points (DRP order 4)
    ! ----------------------------------
    ! [Bogey & Bailly JCP 2004]
    d13(0)= 0.1935444903379030_wp
    d13(1)=-0.1733088204161889_wp
    d13(2)= 0.1236749560113578_wp
    d13(3)=-6.87982177922706e-2_wp
    d13(4)= 2.84391878109580e-2_wp
    d13(5)=-7.8929617915404e-3_wp
    d13(6)= 1.1136110087326e-3_wp

  end subroutine init_coeff_filters

  !==============================================================================
  module subroutine init_filtering(stencil,is_DRP,X_sf)
  !==============================================================================
    !> Initialization of selective filters
  !==============================================================================
    use mod_time ! <- for deltat
    implicit none
    ! ---------------------------------------------------------------------------
    ! Scheme parameters
    integer, intent(in) :: stencil
    logical, intent(in) :: is_DRP
    real(wp), intent(in) :: X_sf
    ! ---------------------------------------------------------------------------

    !!chi=1.0_wp!/X_sf
    chi=X_sf
    
    ! Fill selective filter coefficients
    ! ==================================
    call init_coeff_filters(stencil,is_DRP)

    if (.not.is_dissip_in_increments) then
    
       ! Multiply coeff by filtering amplitude (chi_SF) and change sign
       ! ==============================================================
       d3 =-d3*X_sf
       d5 =-d5*X_sf
       d7 =-d7*X_sf
       d9 =-d9*X_sf
       d11=-d11*X_sf
       d13=-d13*X_sf

       d15=-d15*X_sf
       d24=-d24*X_sf
       d28=-d28*X_sf
       d37=-d37*X_sf
       d46=-d46*X_sf

    else

       ! Multiply coeff by filtering amplitude (chi_SF) and divide by deltat
       ! ===================================================================
       d3 =d3*X_sf/deltat
       d5 =d5*X_sf/deltat
       d7 =d7*X_sf/deltat
       d9 =d9*X_sf/deltat
       d11=d11*X_sf/deltat
       d13=d13*X_sf/deltat

       d15=d15*X_sf/deltat
       d24=d24*X_sf/deltat
       d28=d28*X_sf/deltat
       d37=d37*X_sf/deltat
       d46=d46*X_sf/deltat
       
    endif

  end subroutine init_filtering
  
  !============================================================================
  module subroutine init_filter_shock(dissip_coeff,dissip_shock)
  !============================================================================
    !> Initialization of filtering with Jameson-type shock capturing
  !============================================================================
    implicit none
    ! -------------------------------------------------------------------------
    real(wp), intent(in) :: dissip_coeff,dissip_shock
    ! -------------------------------------------------------------------------
    integer, parameter :: iSF=0
    ! -------------------------------------------------------------------------

    chi=dissip_coeff
    
    ! Filtering coefficients (DNC-Jameson)
    ! ====================================
    ! /!\ Change sign
    ! order 1
    d2(1)=-1.0_wp

    ! order 3
    d4(1)=-3.0_wp
    d4(2)= 1.0_wp

    ! order 5
    d6(1)=-10.0_wp
    d6(2)= 5.0_wp
    d6(3)=-1.0_wp

    ! order 7
    d8(1)=-35.0_wp
    d8(2)= 21.0_wp
    d8(3)= -7.0_wp
    d8(4)=  1.0_wp

    ! order 9
    d10(1)=-126.0_wp
    d10(2)= 84.0_wp
    d10(3)=-36.0_wp
    d10(4)= 9.0_wp
    d10(5)=-1.0_wp
    
    ! Equilibrium coefficients for Jameson switch
    ! [from Sciacovelli et al, C&F, 2023]
    ! ===================================
    ceq6= 1.0_wp/5.0_wp
    ceq8= 3.0_wp/70.0_wp
    ceq10=1.0_wp/105.0_wp
 
    !ceq6= 1.0_wp
    !ceq8= 1.0_wp
    !ceq10=1.0_wp
 
    ! Dissipation coefficients [from param.ini]
    ! ========================
    xnu10=dissip_coeff/1260.0_wp
    xnu8= dissip_coeff/280.0_wp
    xnu6= dissip_coeff/60.0_wp
    xnu4= dissip_coeff/12.0_wp
    xnu2= 0.0_wp*dissip_coeff/2.0_wp
    !xnu2= dissip_coeff/2.0_wp

    if (iSF==1) then
       d4(1)=-1.0_wp
       d4(2)= 0.0_wp

       ! order 5
       d6(1)=-1.0_wp
       d6(2)= 0.0_wp
       d6(3)= 0.0_wp

       ! order 7
       d8(1)=-1.0_wp
       d8(2)= 0.0_wp
       d8(3)= 0.0_wp
       d8(4)= 0.0_wp

       ! order 9
       d10(1)=-1.0_wp
       d10(2)= 0.0_wp
       d10(3)=-0.0_wp
       d10(4)= 0.0_wp
       d10(5)=-0.0_wp

       ! Dissipation coefficients [from param.ini]
       ! ========================
       xnu10=dissip_coeff/2.0_wp
       xnu8= dissip_coeff/2.0_wp
       xnu6= dissip_coeff/2.0_wp
       xnu4= dissip_coeff/2.0_wp

    else if (iSF==2) then
       ! 7 points => 5 points
       d6(1)=-3.0_wp
       d6(2)= 1.0_wp
       d6(3)= 0.0_wp

       ! 9 points => 5 points
       d8(1)=-3.0_wp
       d8(2)= 1.0_wp
       d8(3)= 0.0_wp
       d8(4)= 0.0_wp

       ! 11 points => 5 points
       d10(1)=-3.0_wp
       d10(2)= 1.0_wp
       d10(3)=-0.0_wp
       d10(4)= 0.0_wp
       d10(5)=-0.0_wp

       ! Dissipation coefficients [from param.ini]
       ! ========================
       xnu10=dissip_coeff/12.0_wp
       xnu8= dissip_coeff/12.0_wp
       xnu6= dissip_coeff/12.0_wp
       xnu4= dissip_coeff/12.0_wp

    else if (iSF==3) then
       ! 9 points => 7 points
       d8(1)=-10.0_wp
       d8(2)= 5.0_wp
       d8(3)=-1.0_wp
       d8(4)= 0.0_wp

       ! 11 points => 7 points
       d10(1)=-10.0_wp
       d10(2)= 5.0_wp
       d10(3)=-1.0_wp
       d10(4)= 0.0_wp
       d10(5)=-0.0_wp

       ! Dissipation coefficients [from param.ini]
       ! ========================
       xnu10=dissip_coeff/60.0_wp
       xnu8= dissip_coeff/60.0_wp

    else if (iSF==4) then
       ! 11 points => 9 points
       d10(1)=-35.0_wp
       d10(2)= 21.0_wp
       d10(3)=-7.0_wp
       d10(4)= 1.0_wp
       d10(5)=-0.0_wp

       ! Dissipation coefficients [from param.ini]
       ! ========================
       xnu10=dissip_coeff/280.0_wp
    endif

    ! low-order dissipation term [from param.ini]
    ! ==========================
    ! /!\ Change sign
    xnu0=-dissip_shock

    ratio=dissip_coeff/dissip_shock
    
    ! check of sensors and dissipation coefficients
    ! =============================================
    check_sensor_Ducros=.false.
    check_sensor_Jameson=.false.
    check_sensor_Swanson=.false.
    check_sensor_Bhagatwala=.false.
    check_dissip_i=.false.
    check_dissip_j=.false.
    check_dissip_k=.false.
    check_switch_Edoh=.false.
    
  end subroutine init_filter_shock

end submodule smod_filtering_init
