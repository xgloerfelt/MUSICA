!===============================================================================
submodule (mod_RFM) smod_RFM_init_TBL
!===============================================================================
  !> author: XG & AB
  !> date: November 2024
  !> Generation of Random Fourier Modes (RFM)
  !> Initialization routines
!=============================================================================== 
  use warnstop
  
contains

  !===============================================================================
  module subroutine init_RFM_TBL(nr)
  !===============================================================================
    !> Initialization of RFM modes for a Turbulent Boundary Layer (TBL)
    !> Nota: only implemented for injection at imin and TBL at jmin/jmax/kmin/kmax
    !> INPUT: nr (number of TBL defined in mod_init_flow)
    !-----------------------------------------------------------------------------
    ! ~> Reading database TBL profile target
    ! ~> if is_damping (injection zone):
    !    _ Determination of indices for FST
    !      injection based on TBL thickness
    ! ~> Discretization of wavenumbers
    !  & Random number generation
    !  & Computation of spectrum
    !  & Anisotropic transformation of modes
    !    _ Spectra computed based on TBL thickness
  !===============================================================================
    use mod_mpi_part ! <- access to sub-communicators
    use mod_tranprop ! for dynamic viscosity
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: nr ! number of TBL to be injected
    ! ----------------------------------------------------------------------------
    integer, parameter :: at_jmin=3,at_jmax=4,at_kmin=5,at_kmax=6
    integer :: nl
    integer :: j
    logical :: has_TBL
    real(wp) :: yw_TBL,Rei_TBL,Rei_base
    ! reference wall quantities
    real(wp) :: rho_wm,prs_wm,T_wm,mu_wm,utau_m
    ! damping if inlet injection zone restricted
    integer :: cinj_jmin,cinj_jmax
    real(wp) :: xinj_jmin,xinj_jmax,xinj_jmin_proc,xinj_jmax_proc
    real(wp) :: yinj_jmin,yinj_jmax,yinj_jmin_proc,yinj_jmax_proc
    real(wp), dimension(1:nz) :: xinj3_jmin,yinj3_jmin,zinj3_jmin
    real(wp), dimension(1:nz) :: xinj3_jmin_proc,yinj3_jmin_proc,zinj3_jmin_proc
    real(wp), dimension(1:nz) :: xinj3_jmax,yinj3_jmax,zinj3_jmax
    real(wp), dimension(1:nz) :: xinj3_jmax_proc,yinj3_jmax_proc,zinj3_jmax_proc
    ! ----------------------------------------------------------------------------

    ! location of BL
    ! ==============
    nl=loc_TBL(nr)
    
    ! Definition of a reference velocity of convection ~> stored in u_m, v_m, w_m
    ! ================================================
    u_m_TBL=u_ref*0.9_wp
    v_m_TBL=0.0_wp
    w_m_TBL=0.0_wp

    if (twolayer_RFM) then
       um_i_TBL=u_ref*0.2_wp
       vm_i_TBL=0.0_wp
       wm_i_TBL=0.0_wp

       um_o_TBL=u_ref*0.9_wp
       vm_o_TBL=0.0_wp
       wm_o_TBL=0.0_wp
    endif
       
    ! Dimensionalize amplitude of fluctuations Tu*u_ref [m/s]
    ! ========================================
    ampl_TBL=Tu_TBL(nr)*u_ref
    !ampl_TBL=u_ref
    
!    
    ! Compute divergence-free stochastic RFM modes
    ! ============================================
    ! outputs: (xk1,xk2,xk3),(sigma1,sigma2,sigma3),psi,omn
    call RFM_compute_modes(ampl_TBL,Lf_TBL,0)

    ! Transformation to take anisotropy into account
    ! ==============================================

    ! Equivalent incompressible Reynolds number (approximate)
    ! -----------------------------------------
    Rei_TBL=Re_inlet*mu_ref/muw_ref
    
    ! Choice of closest incompressible Reynolds number [based on momentum thickness]
    ! ------------------------------------------------
    ! available Re_theta in KTH base: 0670 1000 1410 2000 2540 3030 3270 3630 3970 4060
    if (Rei_TBL<=835.0_wp) then
       Rei_base=670.0_wp 
    elseif ((Rei_TBL>835.0_wp).and.(Rei_TBL<=1205.0_wp)) then
       Rei_base=1000.0_wp 
    elseif ((Rei_TBL>1205.0_wp).and.(Rei_TBL<=1705.0_wp)) then
       Rei_base=1410.0_wp 
    elseif ((Rei_TBL>1705.0_wp).and.(Rei_TBL<=2270.0_wp)) then
       Rei_base=2000.0_wp 
    elseif ((Rei_TBL>2270.0_wp).and.(Rei_TBL<=2785.0_wp)) then
       Rei_base=2540.0_wp 
    elseif ((Rei_TBL>2785.0_wp).and.(Rei_TBL<=3150.0_wp)) then
       Rei_base=3030.0_wp 
    elseif ((Rei_TBL>3150.0_wp).and.(Rei_TBL<=3450.0_wp)) then
       Rei_base=3270.0_wp 
    elseif ((Rei_TBL>3450.0_wp).and.(Rei_TBL<=3800.0_wp)) then
       Rei_base=3630.0_wp 
    elseif ((Rei_TBL>3800.0_wp).and.(Rei_TBL<=4015.0_wp)) then
       Rei_base=3970.0_wp 
    elseif (Rei_TBL>4015.0_wp) then
       Rei_base=4060.0_wp 
    endif    
    
    ! Compute anisotropy transformation
    ! ---------------------------------
    call RFM_apply_anisotropy(d99_TBL(nr),'KTH',Rei_base,ampl_TBL,Lf_TBL,nr)
    
  end subroutine init_RFM_TBL

end submodule smod_RFM_init_TBL
