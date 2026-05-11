!=================================================================================
subroutine assign_procedures
!=================================================================================
  !> Routine for procedure pointer assignment
!=================================================================================
  use mod_interface ! <- procedure pointer interfaces
  use mod_utils     ! <- procedure voidp
  use mod_io
  use mod_constant
  use mod_tranprop
  ! Numerical dissipation
  use mod_filtering
  ! Communications
  use mod_comm
  ! Gradients and Fluxes
  ! ====================
  ! inviscid fluxes
  use mod_flux_euler
  ! viscous fluxes
  use mod_flux_visc
  ! temperature & velocity gradients
  use mod_gradient
  ! Boundary conditions
  ! ===================
  ! set periodicities
  use mod_bc_periodicity
  ! wall BCs
  use mod_bc_wall
  ! Riemann turbomachinery BBC
  use mod_bc_inlet_outlet
  use warnstop
  implicit none
  ! ------------------------------------------------------------------------------
  external :: stats_src,stats_tgv,stats_chan,stats_stbl,stats_cyl &
       ,stats_turb,update_varn_filter
  ! ------------------------------------------------------------------------------

  ! Define cases
  ! ============
  if (TGV) then
     stats => stats_tgv
  elseif (CHIT) then
     stats => voidp
  elseif (CHAN) then
     stats => stats_chan
  elseif (STBL) then
     stats => stats_stbl
  elseif (SRC) then
     stats => stats_src
  elseif (TURB) then
     stats => stats_turb
  elseif (CYL) then
     stats => stats_cyl
  elseif (SHIT) then
     stats => voidp
  elseif (ACT) then
     stats => voidp
  elseif (CAV.or.PHILL) then
     stats => voidp
  elseif (LE) then
     stats => voidp
  elseif (TE) then
     stats => voidp
  endif
  
  ! Define numerical dissipation
  ! ============================
  if (is_dissip_in_increments) then
     call mpistop('dissip_in_increments unplugged !', 0)
  else
     if (is_shock) then
        if (is_SF) then ! Selective filtering
                        ! -------------------
           select case (stencil)
           case (11)
              num_dissip => filter_o10_shock
          case default
              call mpistop('Wrong choice for artificial dissipation !', 0)
           end select
           ! updating procedure
           ! ------------------
           update_varn => update_varn_filter
        else
           call mpistop('Artificial viscosity unplugged !', 0)
        endif
     else  
        if (is_SF) then ! Selective filtering
           ! -------------------
           select case (stencil)
           case (11)
              num_dissip => filtering_11pts
          case default
              call mpistop('Wrong choice for filtering !', 0)
           end select
          ! updating procedure
           ! ------------------
           update_varn => update_varn_filter
        else ! Artificial viscosity (DNC)
           ! --------------------------
           call mpistop('Artificial viscosity unplugged !', 0)
        endif
     endif
  endif

  ! Define order of Euler fluxes
  ! ============================
  select case (stencil)
  case (11)
     flux_euler => flux_euler_11pts_c
  case default
     call mpistop('Assign flux_euler not implemented !', 0)
  end select

  ! Define order of viscous fluxes
  ! ==============================
  select case (iorder_visc)
  case (4) ! <-- order 4
     grad_vel  => grad_vel_5pts_c
     grad_T    => grad_T_5pts_c
     flux_visc => flux_visc_5pts_c
  case default
     call mpistop('Assign flux_visc: bad choice, only values [0,2,4,6,8]!', 0)
  end select

  ! Define one-sided/two-sided or 2D/3D communications
  ! ==================================================
  ! for inviscid fluxes [conservative variables rho_n,rhou_n,...]
  ! -------------------
  if (is_2D) then
     communication => communication2d
     communication_ => communication_2d
  else
     communication => communication3d
     communication_ => communication_3d
  endif
  
  ! for viscous fluxes [velocity derivatives]
  ! ------------------
  if (is_2D) then
     communication_v => communication_2dv
  else
     communication_v => communication_3dv
  endif

  ! Define wall boundary conditions
  ! ===============================
  if (is_adiab) then
     bc_wall_imin => bc_wall_imin_adiabatic_dpdn_c
     bc_wall_imax => bc_wall_imax_adiabatic_dpdn_c
     bc_wall_jmin => bc_wall_jmin_adiabatic_dpdn_c
     bc_wall_jmax => bc_wall_jmax_adiabatic_dpdn_c
  else
     bc_wall_imin => bc_wall_imin_isotherm_dpdn_c
     bc_wall_imax => bc_wall_imax_isotherm_dpdn_c
     bc_wall_jmin => bc_wall_jmin_isotherm_dpdn_c
     bc_wall_jmax => bc_wall_jmax_isotherm_dpdn_c
  endif
  if (is_adiab) then
     bc_wall_kmin => bc_wall_kmin_adiabatic_dpdn
     bc_wall_kmax => bc_wall_kmax_adiabatic_dpdn
  else
     bc_wall_kmin => bc_wall_kmin_isotherm_dpdn
     bc_wall_kmax => bc_wall_kmax_isotherm_dpdn
  endif

  ! Define turbomachine boundary conditions
  ! =======================================
  ! Inlet
  bc_inlet_imin  => bc_inflow_imin
  bc_inlet_imax  => bc_inflow_imax
  bc_inlet_jmin  => bc_inflow_jmin
  bc_inlet_jmax  => bc_inflow_jmax
  bc_inlet_kmin  => bc_inflow_kmin
  bc_inlet_kmax  => bc_inflow_kmax
  ! Outlet
  bc_outlet_imin => bc_backpressure_imin
  bc_outlet_imax => bc_backpressure_imax
  bc_outlet_jmin => bc_backpressure_jmin
  bc_outlet_jmax => bc_backpressure_jmax
  bc_outlet_kmin => bc_backpressure_kmin
  bc_outlet_kmax => bc_backpressure_kmax

end subroutine assign_procedures
