!================================================================================
submodule (mod_bc_wall) smod_bc_wall
!================================================================================
  !> Submodule to apply wall Boundary Conditions on conservative variables
  !> - Cartesian version - (all variables are imposed)
!================================================================================

contains

  !==============================================================================
  module subroutine bc_wall_kmin_adiabatic_dpdn
  !==============================================================================
    !> Apply wall Boundary Conditions at kmin: adiabatic + dp/dn=0
    !> - Cartesian version - (all variables are imposed)
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    real(wp) :: ro_wall,p_wall
    ! ---------------------------------------------------------------------------

    ! Impose wall conditions on conservative variables
    ! ================================================
    do j=1,ny
       do i=1,nx
          ! no slip conditions
          rhou_n(i,j,1)=0.0_wp
          rhov_n(i,j,1)=0.0_wp
          rhow_n(i,j,1)=0.0_wp

          ! dT/dn=0
          T_wall=cextrp2(3,1)*Tmp(i,j,2)-cextrp3(3,1)*Tmp(i,j,3)
          ! dp/dn=0
          p_wall=cextrp2(3,1)*prs(i,j,2)-cextrp3(3,1)*prs(i,j,3)
          ! calc rho
          ro_wall=rocalc_pt(p_wall,T_wall,rho_n(i,j,2))

          ! conservative variables
          rho_n(i,j,1) =ro_wall
          rhoe_n(i,j,1)=ro_wall*ecalc_tro(T_wall,ro_wall)
       enddo
    enddo

    ! Set increments to zero
    ! ======================
    do i=ndx_e,nfx_e
       Krho(i,ndy_e:nfy_e,1)=0.0_wp
       Krhou(i,ndy_e:nfy_e,1)=0.0_wp
       Krhov(i,ndy_e:nfy_e,1)=0.0_wp
       Krhow(i,ndy_e:nfy_e,1)=0.0_wp
       Krhoe(i,ndy_e:nfy_e,1)=0.0_wp
    enddo
    
  end subroutine bc_wall_kmin_adiabatic_dpdn

  !==============================================================================
  module subroutine bc_wall_kmin_isotherm_dpdn
  !==============================================================================
    !> Apply wall Boundary Conditions at kmin: isothermal + dp/dn=0
    !> - Cartesian version - (all variables are imposed)
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    real(wp) :: ro_wall,p_wall
    ! ---------------------------------------------------------------------------

    ! Impose wall conditions on conservative variables
    ! ================================================
    do j=1,ny
       do i=1,nx
          ! no slip conditions
          rhou_n(i,j,1)=0.0_wp
          rhov_n(i,j,1)=0.0_wp
          rhow_n(i,j,1)=0.0_wp

          ! dp/dn=0
          p_wall=cextrp2(3,1)*prs(i,j,2)-cextrp3(3,1)*prs(i,j,3)
          ! calc rho
          ro_wall=rocalc_pt(p_wall,T_wall,rho_n(i,j,2))

          ! conservative variables
          rho_n(i,j,1) =ro_wall
          rhoe_n(i,j,1)=ro_wall*ecalc_tro(T_wall,ro_wall)
       enddo
    enddo

    ! Set increments to zero
    ! ======================
    do i=ndx_e,nfx_e
       Krho(i,ndy_e:nfy_e,1)=0.0_wp
       Krhou(i,ndy_e:nfy_e,1)=0.0_wp
       Krhov(i,ndy_e:nfy_e,1)=0.0_wp
       Krhow(i,ndy_e:nfy_e,1)=0.0_wp
       Krhoe(i,ndy_e:nfy_e,1)=0.0_wp
    enddo
    
  end subroutine bc_wall_kmin_isotherm_dpdn

  !==============================================================================
  module subroutine bc_wall_kmax_adiabatic_dpdn
  !==============================================================================
    !> Apply wall Boundary Conditions at kmax: adiabatic + dp/dn=0
    !> - Cartesian version - (all variables are imposed)
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    real(wp) :: ro_wall,p_wall
    ! ---------------------------------------------------------------------------

    ! Impose wall conditions on conservative variables
    ! ================================================
    do j=1,ny
       do i=1,nx
          ! no slip conditions
          rhou_n(i,j,nz)=0.0_wp
          rhov_n(i,j,nz)=0.0_wp
          rhow_n(i,j,nz)=0.0_wp

          ! dT/dn=0
          T_wall=cextrp2(3,2)*Tmp(i,j,nz-1)-cextrp3(3,2)*Tmp(i,j,nz-2)
          ! dp/dn=0
          p_wall=cextrp2(3,2)*prs(i,j,nz-1)-cextrp3(3,2)*prs(i,j,nz-2)
          ! calc rho
          ro_wall=rocalc_pt(p_wall,T_wall,rho_n(i,j,nz-1))

          ! conservative variables
          rho_n(i,j,nz) =ro_wall
          rhoe_n(i,j,nz)=ro_wall*ecalc_tro(T_wall,ro_wall)
       enddo
    enddo

    ! Set increments to zero
    ! ======================
    do i=ndx_e,nfx_e
       Krho(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhou(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhov(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhow(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhoe(i,ndy_e:nfy_e,nz)=0.0_wp
    enddo
    
  end subroutine bc_wall_kmax_adiabatic_dpdn

  !==============================================================================
  module subroutine bc_wall_kmax_isotherm_dpdn
  !==============================================================================
    !> Apply wall Boundary Conditions at jmax: isothermal + dp/dn=0
    !> - Cartesian version - (all variables are imposed)
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    real(wp) :: ro_wall,p_wall
    ! ---------------------------------------------------------------------------

    ! Impose wall conditions on conservative variables
    ! ================================================
    do j=1,ny
       do i=1,nx
          ! no slip conditions
          rhou_n(i,j,nz)=0.0_wp
          rhov_n(i,j,nz)=0.0_wp
          rhow_n(i,j,nz)=0.0_wp

          ! dp/dn=0
          p_wall=cextrp2(3,2)*prs(i,j,nz-1)-cextrp3(3,2)*prs(i,j,nz-2)
          ! calc rho
          ro_wall=rocalc_pt(p_wall,T_wall,rho_n(i,j,nz-1))

          ! conservative variables
          rho_n(i,j,nz) =ro_wall
          rhoe_n(i,j,nz)=ro_wall*ecalc_tro(T_wall,ro_wall)
       enddo
    enddo

    ! Set increments to zero
    ! ======================
    do i=ndx_e,nfx_e
       Krho(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhou(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhov(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhow(i,ndy_e:nfy_e,nz)=0.0_wp
       Krhoe(i,ndy_e:nfy_e,nz)=0.0_wp
    enddo
    
  end subroutine bc_wall_kmax_isotherm_dpdn

end submodule smod_bc_wall
