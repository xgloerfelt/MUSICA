!=================================================================================
submodule (mod_primitives) smod_primitives_pfg
!=================================================================================
  !> author: XG
  !> date: January 2024
  !> Computation of primitive variables and viscosity for perfect gas EoS
!=================================================================================

contains

  !================================================================================
  module subroutine primitives_pfg
  !================================================================================
    !> Computation of primitive variables from conservative ones
    !> - version for perfect gas EoS -
    !> [applied on rho_n,rhou_n,... for inviscid fluxes]
  !================================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: rro,v
    ! ----------------------------------------------------------------------------

    ! Compute primitive variables from conservative ones
    ! ==================================================

    ! for all points + ghost cells
    do k=ndzt,nfzt
       do j=ndyt,nfyt
          !!!dir$ simd
          do i=ndxt,nfxt

             ! Density
             ! -------
             rro=rho_n(i,j,k)

             ! Specific volume
             ! ---------------
             v=1.0_wp/rro

             ! Velocity component
             ! ------------------
             uu(i,j,k)=rhou_n(i,j,k)*v
             vv(i,j,k)=rhov_n(i,j,k)*v
             ww(i,j,k)=rhow_n(i,j,k)*v

             ! Pressure
             ! --------
             prs(i,j,k)= gam1*(rhoe_n(i,j,k)-0.5_wp*rro*(uu(i,j,k)**2+vv(i,j,k)**2+ww(i,j,k)**2))

             !if (prs(i,j,k)<=0.0_wp) prs(i,j,k)=1.e-6_wp

             ! Temperature used in some boundary conditions (?) wall,charac,...
             ! -----------
             Tmp(i,j,k)= prs(i,j,k)*v/rg
             
          enddo
       enddo
    enddo

  end subroutine primitives_pfg

  !================================================================================
  module subroutine primitives_visc_pfg
  !================================================================================
    !> 1/ computation of primitive variables from conservative ones
    !> 2/ computation of thermo-physical properties (visc. & therm. cond.)
    !> 3/ computation of sound speed
    !> - version for perfect gas EoS -
    !> [applied on rho,rhou,... for viscous fluxes]
    !> ATTENTION IL FAUT ENLEVER LES TESTS !!
  !================================================================================
    use mod_constant ! for: iRe
    use mod_tranprop ! for: visc. & therm. cond. parameters
    use mod_mpi      ! for: iproc (print in debug mode)
    use warnstop     ! for: debug mode
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: rro,v
    ! ----------------------------------------------------------------------------

    ! Compute primitive variables and sound speed
    ! ===========================================

    ! for all points + ghost cells
    do k=ndzt,nfzt
       do j=ndyt,nfyt
          !!!dir$ simd
          do i=ndxt,nfxt

             ! Density
             ! -------
             rro=rho(i,j,k)

             ! Specific volume
             ! ---------------
             v=1.0_wp/rro

             ! Velocity component
             ! ------------------
             uu(i,j,k)=rhou(i,j,k)*v
             vv(i,j,k)=rhov(i,j,k)*v
             ww(i,j,k)=rhow(i,j,k)*v

             ! Pressure
             ! --------
             prs(i,j,k)= gam1*(rhoe(i,j,k)-0.5_wp*rro*(uu(i,j,k)**2+vv(i,j,k)**2+ww(i,j,k)**2))

             !if (prs(i,j,k)<=0.0_wp) prs(i,j,k)=1.e-6_wp

             ! Temperature
             ! -----------
             Tmp(i,j,k)= prs(i,j,k)*v/rg

             ! DEBUG mode: test of negative temperatures
             ! ----------
             if (Tmp(i,j,k)<0.0_wp) then
                print *,Tmp(i,j,k),i+coord(1)*nx,j+coord(2)*ny,k+coord(3)*nz,'proc',iproc,'block',nob(iproc)
                call mpistop('negative temp',1)
             endif

             ! Sound speed [used to compute spectral radius, boundary conditions, stats]
             ! -----------
             c_(i,j,k)= sqrt(gam*rg*Tmp(i,j,k))
          enddo
       enddo
    enddo

    ! Enforce wall temperature for isothermal wall (because slightly modified by viscous terms)
    ! ============================================
    if ((is_bc_wall(2,1)).and.(.not.is_adiab)) then
       do k=ndzt,nfzt
          do i=ndxt,nfxt
             Tmp(i,1,k)=T_wall
          enddo
       enddo
    endif
    
    ! Compute viscosity, thermal cond.
    ! ================================
    if (visc_type.eq.'S') then
       do k=ndzt,nfzt
          do j=ndyt,nfyt
             do i=ndxt,nfxt
                ! Viscosity from Sutherland's law
                ! -------------------------------
                ! Result is scaled (*iRe) for non-dimensionalization
                visc(i,j,k)=cS0*sqrt(Tmp(i,j,k)**3)/(Tmp(i,j,k)+S0)*iRe

                ! Thermal conductivity from constant Prandtl assumption
                ! -----------------------------------------------------
                cok(i,j,k)=var2*visc(i,j,k)
             enddo
          enddo
       enddo       
    elseif (visc_type.eq.'K') then
       do k=ndzt,nfzt
          do j=ndyt,nfyt
             do i=ndxt,nfxt
                ! Viscosity from Keyes' law
                ! -------------------------
                ! Result is scaled (*iRe) for non-dimensionalization
                visc(i,j,k)=mu0*sqrt(Tmp(i,j,k))/(1.0_wp+S0/Tmp(i,j,k)*10**(var1/Tmp(i,j,k)))*iRe
                
                ! Thermal conductivity from constant Prandtl assumption
                ! -----------------------------------------------------
                cok(i,j,k)=var2*visc(i,j,k)
             enddo
          enddo
       enddo
    elseif (visc_type.eq.'P') then
       do k=ndzt,nfzt
          do j=ndyt,nfyt
             do i=ndxt,nfxt
                ! Viscosity from power law
                ! -------------------------
                ! Result is scaled (*iRe) for non-dimensionalization
                visc(i,j,k)=var3*Tmp(i,j,k)**nexp*iRe
                
                ! Thermal conductivity from constant Prandtl assumption
                ! -----------------------------------------------------
                cok(i,j,k)=var2*visc(i,j,k)
             enddo
          enddo
       enddo
    endif

  end subroutine primitives_visc_pfg

end submodule smod_primitives_pfg
