!===============================================================================
subroutine runge_kutta
!===============================================================================
  !> Runge-Kutta integration (compute viscous terms at the last substep)
!===============================================================================
  use mod_flow          ! for: conservative variables
  use mod_time          ! for: irk,nrk
  use mod_constant      ! for: is_residue
  use mod_eos           ! for: pointer procedures primitives
  use mod_interface     ! for: pointer procedures flux_euler,flux_visc,filter,communication ...
  use mod_bc_apply      ! for: bc_wall, bc_non_reflecting
  use mod_routines      ! for: source, residuals
  use mod_sponge        ! for: sponge zone
  implicit none
  ! ---------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------

  ! First  RK steps
  ! ===============
  do irk=1,nrk-1
     if (irk.gt.1) then ! Nota: these routines were already
                        ! called at the end of the previous RK
        ! apply wall boundary conditions
        call bc_wall
        ! compute primitive variables (ui,p,T)
        call primitives
        ! apply non-reflecting boundary conditions
        call bc_non_reflecting
     endif

     ! add acoustic source
     if (is_src) call source

     ! compute Eulerian fluxes
     call flux_euler
     
     ! update conservative variables
     call update_var

     ! communicate conservative variables (MPI)
     call communication
  enddo

  ! Last RK step
  ! ============
  irk=nrk

  ! apply wall boundary conditions
  call bc_wall
  ! compute primitive variables (ui,p,T)
  call primitives
  ! apply non-reflecting boundary conditions
  call bc_non_reflecting

  ! add acoustic source
  if (is_src) call source

  ! compute Eulerian fluxes
  call flux_euler

  ! compute viscous fluxes + viscosity
  call primitives_visc
  call grad_vel
  call grad_T
  call communication_v
  call flux_visc
  
  ! update conservative variables
  call update_var
  ! communicate conservative variables
  call communication
  
  ! compute numerical dissipation terms
  call num_dissip
  ! apply sponge zone
  if (isponge(iproc)) call apply_sponge
  call update_varn
  ! communicate conservative variables
  call communication
  
  irk=1

  ! apply wall boundary conditions
  call bc_wall
  ! compute primitive variables (ui,p,T)
  call primitives
  ! apply non-reflecting boundary conditions
  call bc_non_reflecting

  ! compute residuals (for steady solutions)
  if ((is_residue).and.(mod(ntime,nprint).eq.0)) call residuals

  ! update solution for next iteration
  rho=rho_n
  rhou=rhou_n
  rhov=rhov_n
  rhow=rhow_n
  rhoe=rhoe_n

end subroutine runge_kutta

!===============================================================================
subroutine start_runge_kutta
!===============================================================================
  !> Start first step of Runge-Kutta
!===============================================================================
  use mod_flow      ! for: conservative variables
  use mod_time      ! for: irk
  use mod_eos       ! for: pointer procedures primitives
  use mod_interface ! for: pointer procedures grad_vel grad_T, ..
  use mod_bc_apply  ! for: bc_wall, bc_non_reflecting
  implicit none
  ! ---------------------------------------------------------------------------

  ! Start first step of Runge-Kutta
  ! ===============================
  irk=1
  ! apply wall boundary conditions
  call bc_wall
  ! compute primitive variables (ui,p,T,c,...)
  !call primitives_visc(rho_n,rhou_n,rhov_n,rhow_n,rhoe_n)
  call primitives
  ! compute velocity & temperature gradients
  call grad_vel
  call grad_T
  ! apply non-reflecting boundary conditions
  call bc_non_reflecting
  
end subroutine start_runge_kutta
