!===============================================================================
submodule (mod_RFM) smod_RFM_init_FST
!===============================================================================
  !> author: XG & AB
  !> date: November 2024
  !> Generation of Random Fourier Modes (RFM)
  !> Initialization routines
!=============================================================================== 
  use warnstop
  
contains

  !===============================================================================
  module subroutine init_RFM_FST
  !===============================================================================
    !> Initialization of RFM modes for Free-Stream Turbulence (FST)
    !> also used for volumic initialization (CHAN case)
    !-----------------------------------------------------------------------------
    ! ~> if is_damping or TBL (injection zone):
    !    _ Definition of damping coefficient
    ! ~> if is_init_modes:
    !    _ Discretization of wavenumbers
    !    _ Random number generation
    ! ~> Computation of spectrum
    ! ~> if anisotropy:
    !    _ generation of anistropic field
    !    _ only working for CHAN for the moment
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp) :: Ldim_a
    ! ----------------------------------------------------------------------------

    ! Compute damping function for FST injection
    !===========================================
    call RFM_damping_function
    
    ! Definition of a reference velocity of convection ~> stored in u_m, v_m, w_m
    ! ================================================
    call RFM_convection_vel

    ! Dimensionalize amplitude of fluctuations Tu*U_ref [m/s]
    ! ========================================
    ampl_RFM=Tu_RFM*u_m

    !print *,'u_m',u_m

    ! Compute divergence-free stochastic RFM modes
    ! ============================================
    ! outputs: (xk1,xk2,xk3),(sigma1,sigma2,sigma3),psi,omn
    if (is_RFM_block) call RFM_compute_modes(ampl_RFM,Lf_int,1)

    ! Transformation to take anisotropy into account
    ! ==============================================
    if (anisotropy.ne.'N') then

       ! Non-dimensionalization scale
       ! ----------------------------
       if (CHAN) then
          Ldim_a = hc
          !print *,'channel height',Ldim_a,hc,L_ref
       elseif (STBL) then
          Ldim_a = L_ref
          call mpistop('Erreur ici mod_RFM.f90 l.642',1)
       elseif (TE) then
          Ldim_a = L_ref
          call mpistop('Why is it L_ref ??? To be changed',1)
       else
          call mpistop('Anistropy in mod_RFM.f90 not defined for cases other than CHAN, STBL and TE',1)
       endif

       ! Compute Smirnov's anisotropy transformation
       ! -------------------------------------------
       call RFM_apply_anisotropy(Ldim_a,base_FST,Re_prof_FST,ampl_RFM,Lf_int,0)
    endif

  end subroutine init_RFM_FST

end submodule smod_RFM_init_FST
