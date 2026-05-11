!================================================================================
module mod_bc_inlet_outlet
!================================================================================
  !> author: XG,OY,CM
  !> date: jan-mar 2023
  !> 1/ Inlet boundary condition based on Riemann invariants
  !> 2/ Outlet boundary condition imposing back pressure
!================================================================================
  use mod_flow      ! for: flow variables
  use mod_eos       ! for: comp. thermodynamic quantities
  use mod_coeff_deriv
  use warnstop ! TEMP
  implicit none
  !------------------------------------------------------------------------------
  ! total (stagnation) quantities
  real(wp) :: p_tot,T_tot,rho_tot
  real(wp), dimension(:,:), allocatable :: H_tot,s_tot
  real(wp) :: H_to,s_to ! for compatibility with bc_inlet_test_imin
  ! direction relative to (x,y,z) coordinates 
  real(wp), dimension(:,:,:), allocatable :: db
  ! sign correction to have inwards inlet velocity
  real(wp) :: sign_imin,sign_imax,sign_jmin,sign_jmax,sign_kmin,sign_kmax
  ! flow direction
  real(wp), dimension(:,:), allocatable :: cdir_imin,cdir_imax
  real(wp), dimension(:,:), allocatable :: cdir_jmin,cdir_jmax
  real(wp), dimension(:,:), allocatable :: cdir_kmin,cdir_kmax
  ! normal component of velocity for Riemann invariants
  real(wp) :: Uin,Ubn
  ! moving average
  real(wp), dimension(:,:,:), allocatable :: mov_avg
  real(wp), dimension(:,:,:,:), allocatable :: mov_inst
  integer :: nmoy_x,nmoy_t,freq_avg ! -> how many points in space and time to average over
  integer :: i
  !------------------------------------------------------------------------------

contains

  !==============================================================================
  subroutine init_U0R_bc_inlet_outlet
  !==============================================================================
    !> Initialization of time-averaged primitives for perturbed Riemann
    !> /!\ the time-averages are from the domain interior point, NOT the BC one
    !> [only 2D BC, extruded along z]
  !==============================================================================
    use mod_mpi
    implicit none
    !----------------------------------------------------------------------------
    integer :: i,j,k
    !----------------------------------------------------------------------------


    if (BC_face(1,1)%sort==-41) then
       ! imin (left) boundary condition
       ! ------------------------------
       BC_face(1,1)%U0R(1,:,:,1)=rho(2,1:ny,1:nz)*c_(2,1:ny,1:nz)
       BC_face(1,1)%U0R(1,:,:,2)=prs(2,1:ny,1:nz)
       BC_face(1,1)%U0R(1,:,:,3)=sign_imin*(uu(2,1:ny,1:nz)*nxn_imin(1:ny,1:nz) &
                                           +vv(2,1:ny,1:nz)*nyn_imin(1:ny,1:nz) &
                                           +ww(2,1:ny,1:nz)*nzn_imin(1:ny,1:nz))
    endif

    if (BC_face(1,2)%sort==-41) then
       ! imax (right) boundary condition
       ! ------------------------------
       BC_face(1,2)%U0R(1,:,:,1)=rho(nx-1,1:ny,1:nz)*c_(nx-1,1:ny,1:nz)
       BC_face(1,2)%U0R(1,:,:,2)=prs(nx-1,1:ny,1:nz)
       BC_face(1,2)%U0R(1,:,:,3)=sign_imax*(uu(nx-1,1:ny,1:nz)*nxn_imax(1:ny,1:nz) &
                                           +vv(nx-1,1:ny,1:nz)*nyn_imax(1:ny,1:nz) &
                                           +ww(nx-1,1:ny,1:nz)*nzn_imax(1:ny,1:nz))
    endif

    if (BC_face(2,1)%sort==-41) then
       ! jmin (bottom) boundary condition
       ! --------------------------------
       BC_face(2,1)%U0R(1,:,:,1)=rho(1:nx,2,1:nz)*c_(1:nx,2,1:nz)
       BC_face(2,1)%U0R(1,:,:,2)=prs(1:nx,2,1:nz)
       BC_face(2,1)%U0R(1,:,:,3)=sign_jmin*(uu(1:nx,2,1:nz)*nxn_jmin(1:nx,1:nz) &
                                           +vv(1:nx,2,1:nz)*nyn_jmin(1:nx,1:nz) &
                                           +ww(1:nx,2,1:nz)*nzn_jmin(1:nx,1:nz))
    endif

    if (BC_face(2,2)%sort==-41) then
       ! jmax (top) boundary condition
       ! -----------------------------
       BC_face(2,2)%U0R(1,:,:,1)=rho(1:nx,ny-1,1:nz)*c_(1:nx,ny-1,1:nz)
       BC_face(2,2)%U0R(1,:,:,2)=prs(1:nx,ny-1,1:nz)
       BC_face(2,2)%U0R(1,:,:,3)=sign_jmax*(uu(1:nx,ny-1,1:nz)*nxn_jmax(1:nx,1:nz) &
                                           +vv(1:nx,ny-1,1:nz)*nyn_jmax(1:nx,1:nz) &
                                           +ww(1:nx,ny-1,1:nz)*nzn_jmax(1:nx,1:nz))
    endif

    if (.not.is_2d) then

       if (BC_face(3,1)%sort==-41) then
          ! kmin (front) boundary condition
          ! -------------------------------
          BC_face(3,1)%U0R(1,:,:,1)=rho(1:nx,1:ny,2)*c_(1:nx,1:ny,2)
          BC_face(3,1)%U0R(1,:,:,2)=prs(1:nx,1:ny,2)
          BC_face(3,1)%U0R(1,:,:,3)=sign_kmin*(uu(1:nx,1:ny,2)*nxn_kmin(1:nx,1:ny) &
                                              +vv(1:nx,1:ny,2)*nyn_kmin(1:nx,1:ny) &
                                              +ww(1:nx,1:ny,2)*nzn_kmin(1:nx,1:ny))
       endif

       if (BC_face(3,2)%sort==-41) then
          ! kmax (back) boundary condition
          ! ------------------------------
          BC_face(3,2)%U0R(1,:,:,1)=rho(1:nx,1:ny,nz-1)*c_(1:nx,1:ny,nz-1)
          BC_face(3,2)%U0R(1,:,:,2)=prs(1:nx,1:ny,nz-1)
          BC_face(3,2)%U0R(1,:,:,3)=sign_kmax*(uu(1:nx,1:ny,nz-1)*nxn_kmax(1:nx,1:ny) &
                                              +vv(1:nx,1:ny,nz-1)*nyn_kmax(1:nx,1:ny) &
                                              +ww(1:nx,1:ny,nz-1)*nzn_kmax(1:nx,1:ny))
       endif

    endif

  end subroutine init_U0R_bc_inlet_outlet

  !==============================================================================
  subroutine init_bc_inlet_outlet
  !==============================================================================
    !> Initialization of Inlet boundary conditions
    !> [only 2D BC, extruded along z]
  !==============================================================================
    use mod_mpi ! for iproc (print screen)
    use mod_fluid ! for gam,gam1,gsgm1 ! TEMP for PFG
    implicit none
    !----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: dbnb
    ! local velocity components & Mach number
    real(wp) :: ui,vi,wi,Unorm,Mi
    ! local direction angles of velocity vector
    real(wp) :: theta_vel,phi_vel
    ! check if restartR file exists
    logical :: Rfile_exists
    !----------------------------------------------------------------------------

    ! Init procedure for radial equilibrium (axis is Ox)
    ! =====================================
    if (is_rea) call mpistop('radial equilibrium unplugged',1)

    ! Define unitary normal vector to the BC face
    ! ===========================================
    ! normals are computed in Grid/grid_normals.f90
    ! /!\ normals from generalized coordinates
    !     grad(ksi)/||grad(ksi)|| for ksi=cst BC
    !     grad(eta)/||grad(eta)|| for eta=cst BC
    ! /!\ directon depends on (i,j) orientation
    !     NEEDS to set INWARDS normals for inlet
    !     not necessary for outlet (only direction)

    ! Nota: for Inlet BCs: INWARDS normals
    ! =====
    ! -> by taking scalar product with inlet direction at ny/2 (or nx/2)
    !    correct_sign=+1 if (db.nb)>0
    !    correct_sign=-1 if (db.nb)<0

    ! Inlet BC at imin
    ! ================
    if (BC_face(1,1)%sort==-4.or.(BC_face(1,1)%sort==-41)) then

       ! Allocations
       ! -----------
       ! total enthalpy and entropy
       allocate(H_tot(ny,nz),s_tot(ny,nz))
       ! inlet velocity direction vector
       allocate(db(ny,nz,3))

       ! Set total (stagnation) quantities & imposed velocity direction vector
       ! ---------------------------------------------------------------------
       if ((BC_face(1,1)%is_mean_ref).and.(.not.is_stagnation)) then

          ! compute total quantities and direction from local variables
          ! -----------------------------------------------------------    
          do k=1,nz
             do j=1,ny
                ! local velocity components
                ui=BC_face(1,1)%Uref(j,k,2)
                vi=BC_face(1,1)%Uref(j,k,3)
                wi=BC_face(1,1)%Uref(j,k,4)
                ! local velocity norm
                Unorm=sqrt(ui**2+vi**2+wi**2)
                ! local Mach number from inlet velocities
                Mi=Unorm/c_ref

                ! total temperature /!\ PFG (TEMP -> generalization dense gas)
                T_tot=T_ref*(1.0_wp+0.5_wp*gam1*Mi**2)

                ! total pressure /!\ PFG (TEMP -> generalization dense gas)
                p_tot=p_ref*(1.0_wp+0.5_wp*gam1*Mi**2)**gsgm1

                rho_tot=rocalc_pt(p_tot,T_tot,rho_ref)
                H_tot(j,k)= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
                s_tot(j,k)= scalc_tro(T_tot,rho_tot)

                ! local flow angles
                theta_vel=asin(vi/Unorm)
                phi_vel=asin(wi/Unorm)

!!$                if (j==ny) then
!!$                   print *,'mach',Mi
!!$                   print *,'tot',T_tot,p_tot,rho_tot,H_tot(j,k),s_tot(j,k)
!!$                   print *,'angles',theta_vel*180./pi,phi_vel*180./pi
!!$                endif

                ! direction relative to (x,y,z) coordinates
                dbnb=sqrt(cos(theta_vel)**2-sin(phi_vel)**2)
                db(j,k,:)= (/dbnb,sin(theta_vel),sin(phi_vel)/)

!!$                if (j==ny) then
!!$                   print *,'dir',db(j,k,:)
!!$                endif
             enddo
          enddo
!!$       else if ((BC_face(1,1)%is_mean_ref).and.(is_stagnation)) then
!!$          do k=1,nz
!!$             do j=1,ny
!!$                ! local velocity components
!!$                ui=BC_face(1,1)%Uref(j,k,2)
!!$                vi=BC_face(1,1)%Uref(j,k,3)
!!$                wi=BC_face(1,1)%Uref(j,k,4)
!!$                ! local velocity norm
!!$                Unorm=sqrt(ui**2+vi**2+wi**2)
!!$                if ((Unorm.eq.0).and.(k.eq.1).and.(coord(3).eq.0)) print *,"/!\ Unorm=0 bc inlet_outlet",nob(iproc),j+coord(2)*ny,k+coord(3)*nz
!!$                if (Unorm.eq.0) Unorm=1.0_wp
!!$
!!$                ! Reference H_tot & s
!!$                H_tot(j,k)=BC_face(1,1)%Uref(j,k,1)
!!$                s_tot(j,k)=BC_face(1,1)%Uref(j,k,5)
!!$
!!$                ! local flow angles
!!$                theta_vel=asin(vi/Unorm)
!!$                  phi_vel=asin(wi/Unorm)
!!$
!!$                T_tot=T_ref
!!$                p_tot=p_ref
!!$                rho_tot=rocalc_pt(p_tot,T_tot,rho_ref)
!!$
!!$                ! direction relative to (x,y,z) coordinates
!!$                dbnb=sqrt(cos(theta_vel)**2-sin(phi_vel)**2)
!!$                db(j,k,:)= (/dbnb,sin(theta_vel),sin(phi_vel)/)
!!$             enddo
!!$          enddo

       else
          ! imposed total quantities and direction from param.ini
          ! -----------------------------------------------------

          ! total quantities
          T_tot=T_ref
          p_tot=p_ref
          rho_tot= rocalc_pt(p_tot,T_tot,rho_ref)
          H_tot= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
          s_tot= scalc_tro(T_tot,rho_tot)

          ! constant values & convert angles in radians
          ! ==============================================
          !               /!\ CAREFUL /!\
          ! theta_ref & phi_ref now given in param.ini
          ! Directly transformed in radians in read_param
          ! ==============================================
          ! theta_ref=theta_ref*pi/180.0_wp
          !   phi_ref=  phi_ref*pi/180.0_wp
          ! direction relative to (x,y,z) coordinates
          dbnb=sqrt(cos(theta_ref)**2-sin(phi_ref)**2)
          do k=1,nz
             do j=1,ny
                db(j,k,:)= (/dbnb,sin(theta_ref),sin(phi_ref)/)                
             enddo
          enddo
       endif

       ! Projection on normal direction
       ! ------------------------------       
       allocate(cdir_imin(ny,nz))

       ! determine correct_sign at (j0=ny/2,k0=nz/2)
       dbnb=db(j0,k0,1)*nxn_imin(j0,k0)+db(j0,k0,2)*nyn_imin(j0,k0)+db(j0,k0,3)*nzn_imin(j0,k0)
       sign_imin=dbnb/abs(dbnb)

       ! flow direction relative to the boundary
       do k=1,nz
          do j=1,ny
             cdir_imin(j,k)=sign_imin/(db(j,k,1)*nxn_imin(j,k)+db(j,k,2)*nyn_imin(j,k)+db(j,k,3)*nzn_imin(j,k))
          enddo
       enddo

       ! Time-average init
       ! -----------------
       if (is_inlet_outlet_pert) then
          inquire(file="restartR.bin",exist=Rfile_exists)
          if (.not.Rfile_exists) call init_U0R_bc_inlet_outlet
       endif

    endif

    ! Inlet BC at imax
    ! ================
    if (BC_face(1,2)%sort==-4 .or.(BC_face(1,2)%sort==-41)) then

       ! Allocations
       ! -----------
       ! total enthalpy and entropy
       allocate(H_tot(ny,nz),s_tot(ny,nz))
       ! inlet velocity direction vector
       allocate(db(ny,nz,3))

       ! Set total (stagnation) quantities & imposed velocity direction vector
       ! ---------------------------------------------------------------------
       if ((BC_face(1,2)%is_mean_ref).and.(.not.is_stagnation)) then

          ! compute total quantities and direction from local variables
          ! -----------------------------------------------------------    
          do k=1,nz
             do j=1,ny
                ! local velocity components
                ui=BC_face(1,2)%Uref(j,k,2)
                vi=BC_face(1,2)%Uref(j,k,3)
                wi=BC_face(1,2)%Uref(j,k,4)
                ! local velocity norm
                Unorm=sqrt(ui**2+vi**2+wi**2)
                ! local Mach number from inlet velocities
                Mi=Unorm/c_ref

                ! total temperature /!\ PFG (TEMP -> generalization dense gas)
                T_tot=T_ref*(1.0_wp+0.5_wp*gam1*Mi**2)

                ! total pressure /!\ PFG (TEMP -> generalization dense gas)
                p_tot=p_ref*(1.0_wp+0.5_wp*gam1*Mi**2)**gsgm1

                rho_tot=rocalc_pt(p_tot,T_tot,rho_ref)
                H_tot(j,k)= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
                s_tot(j,k)= scalc_tro(T_tot,rho_tot)

                ! local flow angles
                theta_vel=asin(vi/Unorm)
                phi_vel=asin(wi/Unorm)

                ! direction relative to (x,y,z) coordinates
                dbnb=sqrt(cos(theta_vel)**2-sin(phi_vel)**2)
                db(j,k,:)= (/dbnb,sin(theta_vel),sin(phi_vel)/)                
             enddo
          enddo
       else
          ! imposed total quantities and direction from param.ini
          ! -----------------------------------------------------

          ! total quantities
          T_tot=T_ref
          p_tot=p_ref
          rho_tot= rocalc_pt(p_tot,T_tot,rho_ref)
          H_tot= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
          s_tot= scalc_tro(T_tot,rho_tot)

          ! constant values & convert angles in radians
          ! ==============================================
          !               /!\ CAREFUL /!\
          ! theta_ref & phi_ref now given in param.ini
          ! Directly transformed in radians in read_param
          ! ==============================================
          ! theta_ref=theta_ref*pi/180.0_wp
          !   phi_ref=  phi_ref*pi/180.0_wp
          ! direction relative to (x,y,z) coordinates
          dbnb=sqrt(cos(theta_ref)**2-sin(phi_ref)**2)
          do k=1,nz
             do j=1,ny
                db(j,k,:)= (/dbnb,sin(theta_ref),sin(phi_ref)/)                
             enddo
          enddo
       endif

       ! Projection on normal direction
       ! ------------------------------       
       allocate(cdir_imax(ny,nz))

       ! determine correct_sign (at j0=ny/2)
       dbnb=db(j0,k0,1)*nxn_imax(j0,k0)+db(j0,k0,2)*nyn_imax(j0,k0)+db(j0,k0,3)*nzn_imax(j0,k0)
       sign_imax=dbnb/abs(dbnb)

       ! flow direction relative to the boundary
       do k=1,nz
          do j=1,ny
             cdir_imax(j,k)=sign_imax/(db(j,k,1)*nxn_imax(j,k)+db(j,k,2)*nyn_imax(j,k)+db(j,k,3)*nzn_imax(j,k))
          enddo
       enddo
    endif

    ! Inlet BC at jmin
    ! ================
    if (BC_face(2,1)%sort==-4.or.(BC_face(2,1)%sort==-41)) then

       ! Allocations
       ! -----------
       ! total enthalpy and entropy
       allocate(H_tot(nx,nz),s_tot(nx,nz))
       ! inlet velocity direction vector
       allocate(db(nx,nz,3))

       ! Set total (stagnation) quantities & imposed velocity direction vector
       ! ---------------------------------------------------------------------
       if ((BC_face(2,1)%is_mean_ref).and.(.not.is_stagnation)) then

          ! compute total quantities and direction from local variables
          ! -----------------------------------------------------------
          do k=1,nz
             do i=1,nx
                ! local velocity components
                ui=BC_face(2,1)%Uref(i,k,2)
                vi=BC_face(2,1)%Uref(i,k,3)
                wi=BC_face(2,1)%Uref(i,k,4)
                ! local velocity norm
                Unorm=sqrt(ui**2+vi**2+wi**2)
                ! local Mach number from inlet velocities
                Mi=Unorm/c_ref

                ! total temperature /!\ PFG (TEMP -> generalization dense gas)
                T_tot=T_ref*(1.0_wp+0.5_wp*gam1*Mi**2)

                ! total pressure /!\ PFG (TEMP -> generalization dense gas)
                p_tot=p_ref*(1.0_wp+0.5_wp*gam1*Mi**2)**gsgm1

                rho_tot=rocalc_pt(p_tot,T_tot,rho_ref)
                H_tot(i,k)= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
                s_tot(i,k)= scalc_tro(T_tot,rho_tot)

                ! local flow angles
                theta_vel=asin(vi/Unorm)
                phi_vel=asin(wi/Unorm)

                ! direction relative to (x,y,z) coordinates
                dbnb=sqrt(cos(theta_vel)**2-sin(phi_vel)**2)
                db(i,k,:)= (/dbnb,sin(theta_vel),sin(phi_vel)/)                
             enddo
          enddo
       else
          ! imposed total quantities and direction from param.ini
          ! -----------------------------------------------------

          ! total quantities
          T_tot=T_ref
          p_tot=p_ref
          rho_tot= rocalc_pt(p_tot,T_tot,rho_ref)
          H_tot= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
          s_tot= scalc_tro(T_tot,rho_tot)

          ! constant values & convert angles in radians
          ! ==============================================
          !               /!\ CAREFUL /!\
          ! theta_ref & phi_ref now given in param.ini
          ! Directly transformed in radians in read_param
          ! ==============================================
          ! theta_ref=theta_ref*pi/180.0_wp
          !   phi_ref=  phi_ref*pi/180.0_wp
          ! direction relative to (x,y,z) coordinates
          dbnb=sqrt(cos(theta_ref)**2-sin(phi_ref)**2)
          do k=1,nz
             do i=1,nx
                db(i,k,:)= (/dbnb,sin(theta_ref),sin(phi_ref)/)                
             enddo
          enddo
       endif

       ! Projection on normal direction
       ! ------------------------------       
       allocate(cdir_jmin(nx,nz))

       ! determine correct_sign at (i0=nx/2,k0=nz/2)
       dbnb=db(i0,k0,1)*nxn_jmin(i0,k0)+db(i0,k0,2)*nyn_jmin(i0,k0)+db(i0,k0,3)*nzn_jmin(i0,k0)
       sign_jmin=dbnb/abs(dbnb)

       ! flow direction relative to the boundary
       do k=1,nz
          do i=1,nx
             cdir_jmin(i,k)=sign_jmin/(db(i,k,1)*nxn_jmin(i,k)+db(i,k,2)*nyn_jmin(i,k)+db(i,k,3)*nzn_jmin(i,k))
          enddo
       enddo
    endif

    ! Inlet BC at jmax
    ! ================
    if (BC_face(2,2)%sort==-4.or.(BC_face(2,2)%sort==-41)) then

       ! Allocations
       ! -----------
       ! total enthalpy and entropy
       allocate(H_tot(nx,nz),s_tot(nx,nz))
       ! inlet velocity direction vector
       allocate(db(nx,nz,3))

       ! Set total (stagnation) quantities & imposed velocity direction vector
       ! ---------------------------------------------------------------------
       if ((BC_face(2,2)%is_mean_ref).and.(.not.is_stagnation)) then

          ! compute total quantities and direction from local variables
          ! -----------------------------------------------------------
          do k=1,nz
             do i=1,nx
                ! local velocity components
                ui=BC_face(2,2)%Uref(i,k,2)
                vi=BC_face(2,2)%Uref(i,k,3)
                wi=BC_face(2,2)%Uref(i,k,4)
                ! local velocity norm
                Unorm=sqrt(ui**2+vi**2+wi**2)
                ! local Mach number from inlet velocities
                Mi=Unorm/c_ref

                ! total temperature /!\ PFG (TEMP -> generalization dense gas)
                T_tot=T_ref*(1.0_wp+0.5_wp*gam1*Mi**2)

                ! total pressure /!\ PFG (TEMP -> generalization dense gas)
                p_tot=p_ref*(1.0_wp+0.5_wp*gam1*Mi**2)**gsgm1

                rho_tot=rocalc_pt(p_tot,T_tot,rho_ref)
                H_tot(i,k)= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
                s_tot(i,k)= scalc_tro(T_tot,rho_tot)

                ! local flow angles
                theta_vel=asin(vi/Unorm)
                phi_vel=asin(wi/Unorm)

                ! direction relative to (x,y,z) coordinates
                dbnb=sqrt(cos(theta_vel)**2-sin(phi_vel)**2)
                db(i,k,:)= (/dbnb,sin(theta_vel),sin(phi_vel)/)                
             enddo
          enddo
       else
          ! imposed total quantities and direction from param.ini
          ! -----------------------------------------------------

          ! total quantities
          T_tot=T_ref
          p_tot=p_ref
          rho_tot= rocalc_pt(p_tot,T_tot,rho_ref)
          H_tot= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
          s_tot= scalc_tro(T_tot,rho_tot)

          ! constant values & convert angles in radians
          ! ==============================================
          !               /!\ CAREFUL /!\
          ! theta_ref & phi_ref now given in param.ini
          ! Directly transformed in radians in read_param
          ! ==============================================
          ! theta_ref=theta_ref*pi/180.0_wp
          !   phi_ref=  phi_ref*pi/180.0_wp
          ! direction relative to (x,y,z) coordinates
          dbnb=sqrt(cos(theta_ref)**2-sin(phi_ref)**2)
          do k=1,nz
             do i=1,nx
                db(i,k,:)= (/dbnb,sin(theta_ref),sin(phi_ref)/)                
             enddo
          enddo
       endif

       ! Projection on normal direction
       ! ------------------------------       
       allocate(cdir_jmax(nx,nz))

       ! determine correct_sign at (i0=nx/2,k0=nz/2)
       dbnb=db(i0,k0,1)*nxn_jmax(i0,k0)+db(i0,k0,2)*nyn_jmax(i0,k0)+db(i0,k0,3)*nzn_jmax(i0,k0)
       sign_jmax=dbnb/abs(dbnb)

       ! flow direction relative to the boundary
       do k=1,nz
          do i=1,nx
             cdir_jmax(i,k)=sign_jmax/(db(i,k,1)*nxn_jmax(i,k)+db(i,k,2)*nyn_jmax(i,k)+db(i,k,3)*nzn_jmax(i,k))
          enddo
       enddo
    endif

    ! Inlet BC at kmin
    ! ================
    if (BC_face(3,1)%sort==-4.or.(BC_face(3,1)%sort==-41)) then

       ! Allocations
       ! -----------
       ! total enthalpy and entropy
       allocate(H_tot(nx,ny),s_tot(nx,ny))
       ! inlet velocity direction vector
       allocate(db(nx,ny,3))

       ! Set total (stagnation) quantities & imposed velocity direction vector
       ! ---------------------------------------------------------------------
       if ((BC_face(3,1)%is_mean_ref).and.(.not.is_stagnation)) then

          ! compute total quantities and direction from local variables
          ! -----------------------------------------------------------
          do j=1,ny
             do i=1,nx
                ! local velocity components
                ui=BC_face(3,1)%Uref(i,j,2)
                vi=BC_face(3,1)%Uref(i,j,3)
                wi=BC_face(3,1)%Uref(i,j,4)
                ! local velocity norm
                Unorm=sqrt(ui**2+vi**2+wi**2)
                ! local Mach number from inlet velocities
                Mi=Unorm/c_ref

                ! total temperature /!\ PFG (TEMP -> generalization dense gas)
                T_tot=T_ref*(1.0_wp+0.5_wp*gam1*Mi**2)

                ! total pressure /!\ PFG (TEMP -> generalization dense gas)
                p_tot=p_ref*(1.0_wp+0.5_wp*gam1*Mi**2)**gsgm1

                rho_tot=rocalc_pt(p_tot,T_tot,rho_ref)
                H_tot(i,j)= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
                s_tot(i,j)= scalc_tro(T_tot,rho_tot)

                ! local flow angles
                theta_vel=asin(vi/Unorm)
                phi_vel=asin(wi/Unorm)

                ! direction relative to (x,y,z) coordinates
                dbnb=sqrt(cos(theta_vel)**2-sin(phi_vel)**2)
                db(i,j,:)= (/dbnb,sin(theta_vel),sin(phi_vel)/)                
             enddo
          enddo
       else
          ! imposed total quantities and direction from param.ini
          ! -----------------------------------------------------

          ! total quantities
          T_tot=T_ref
          p_tot=p_ref
          rho_tot= rocalc_pt(p_tot,T_tot,rho_ref)
          H_tot= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
          s_tot= scalc_tro(T_tot,rho_tot)

          ! constant values & convert angles in radians
          ! ==============================================
          !               /!\ CAREFUL /!\
          ! theta_ref & phi_ref now given in param.ini
          ! Directly transformed in radians in read_param
          ! ==============================================
          ! theta_ref=theta_ref*pi/180.0_wp
          !   phi_ref=  phi_ref*pi/180.0_wp
          ! direction relative to (x,y,z) coordinates
          dbnb=sqrt(cos(theta_ref)**2-sin(phi_ref)**2)
          do j=1,ny
             do i=1,nx
                db(i,j,:)= (/dbnb,sin(theta_ref),sin(phi_ref)/)                
             enddo
          enddo
       endif

       ! Projection on normal direction
       ! ------------------------------       
       allocate(cdir_kmin(nx,ny))

       ! determine correct_sign at (i0=nx/2,j0=ny/2)
       dbnb=db(i0,j0,1)*nxn_kmin(i0,j0)+db(i0,j0,2)*nyn_kmin(i0,j0)+db(i0,j0,3)*nzn_kmin(i0,j0)
       sign_kmin=dbnb/abs(dbnb)

       ! flow direction relative to the boundary
       do j=1,ny
          do i=1,nx
             cdir_kmin(i,j)=sign_kmin/(db(i,j,1)*nxn_kmin(i,j)+db(i,j,2)*nyn_kmin(i,j)+db(i,j,3)*nzn_kmin(i,j))
          enddo
       enddo
    endif

    ! Inlet BC at kmax
    ! ================
    if (BC_face(3,2)%sort==-4.or. BC_face(3,2)%sort==-41) then

       ! Allocations
       ! -----------
       ! total enthalpy and entropy
       allocate(H_tot(nx,ny),s_tot(nx,ny))
       ! inlet velocity direction vector
       allocate(db(nx,ny,3))

       ! Set total (stagnation) quantities & imposed velocity direction vector
       ! ---------------------------------------------------------------------
       if ((BC_face(3,1)%is_mean_ref).and.(.not.is_stagnation)) then

          ! compute total quantities and direction from local variables
          ! -----------------------------------------------------------
          do j=1,ny
             do i=1,nx
                ! local velocity components
                ui=BC_face(3,1)%Uref(i,j,2)
                vi=BC_face(3,1)%Uref(i,j,3)
                wi=BC_face(3,1)%Uref(i,j,4)
                ! local velocity norm
                Unorm=sqrt(ui**2+vi**2+wi**2)
                ! local Mach number from inlet velocities
                Mi=Unorm/c_ref

                ! total temperature /!\ PFG (TEMP -> generalization dense gas)
                T_tot=T_ref*(1.0_wp+0.5_wp*gam1*Mi**2)

                ! total pressure /!\ PFG (TEMP -> generalization dense gas)
                p_tot=p_ref*(1.0_wp+0.5_wp*gam1*Mi**2)**gsgm1

                rho_tot=rocalc_pt(p_tot,T_tot,rho_ref)
                H_tot(i,j)= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
                s_tot(i,j)= scalc_tro(T_tot,rho_tot)

                ! local flow angles
                theta_vel=asin(vi/Unorm)
                phi_vel=asin(wi/Unorm)

                ! direction relative to (x,y,z) coordinates
                dbnb=sqrt(cos(theta_vel)**2-sin(phi_vel)**2)
                db(i,j,:)= (/dbnb,sin(theta_vel),sin(phi_vel)/)                
             enddo
          enddo
       else
          ! imposed total quantities and direction from param.ini
          ! -----------------------------------------------------

          ! total quantities
          T_tot=T_ref
          p_tot=p_ref
          rho_tot= rocalc_pt(p_tot,T_tot,rho_ref)
          H_tot= ecalc_tro(T_tot,rho_tot) + p_tot/rho_tot
          s_tot= scalc_tro(T_tot,rho_tot)

          ! constant values & convert angles in radians
          ! ==============================================
          !               /!\ CAREFUL /!\
          ! theta_ref & phi_ref now given in param.ini
          ! Directly transformed in radians in read_param
          ! ==============================================
          ! theta_ref=theta_ref*pi/180.0_wp
          !   phi_ref=  phi_ref*pi/180.0_wp
          ! direction relative to (x,y,z) coordinates
          dbnb=sqrt(cos(theta_ref)**2-sin(phi_ref)**2)
          do j=1,ny
             do i=1,nx
                db(i,j,:)= (/dbnb,sin(theta_ref),sin(phi_ref)/)                
             enddo
          enddo
       endif

       ! Projection on normal direction
       ! ------------------------------       
       allocate(cdir_kmax(nx,ny))

       ! determine correct_sign at (i0=nx/2,j0=ny/2)
       dbnb=db(i0,j0,1)*nxn_kmax(i0,j0)+db(i0,j0,2)*nyn_kmax(i0,j0)+db(i0,j0,3)*nzn_kmax(i0,j0)
       sign_kmax=dbnb/abs(dbnb)

       ! flow direction relative to the boundary
       do j=1,ny
          do i=1,nx
             cdir_kmax(i,j)=sign_kmax/(db(i,j,1)*nxn_kmax(i,j)+db(i,j,2)*nyn_kmax(i,j)+db(i,j,3)*nzn_kmax(i,j))
          enddo
       enddo
    endif

    if (iproc.eq.0) print *,"=================="
    if (iproc.eq.0) print *,"p_tot",p_tot
    if (iproc.eq.0) print *,"T_tot",T_tot
    if (iproc.eq.0) print *,"rho_tot",rho_tot
    if (iproc.eq.0) print *,"=================="

!!$    if (iproc==0) then
!!$       open(200,file='inlet1.dat',form='formatted',status='replace')
!!$       rewind(200)
!!$    elseif (iproc==1) then
!!$       open(201,file='inlet2.dat',form='formatted',status='replace')
!!$       rewind(201)
!!$    endif

!!$    call mpistop('check in init_bc_inlet_outlet',0)

  end subroutine init_bc_inlet_outlet

  !==============================================================================
  subroutine bc_inflow_imin
  !==============================================================================
    !> Subsonic Inflow Boundary Condition at imin: extrapolate Riemann invariant
    !> to impose direction, total pressure and total temperature
  !==============================================================================
    use mod_time !for check
    use mod_RFM
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: j,k
    ! Riemann invariant dp-(roc)_0 dU
    real(wp) :: am0,roc0,coeff
    ! quantities at boundary points
    real(wp) :: rob,Tb,pb
    real(wp) :: sigma
    ! ---------------------------------------------------------------------------
    ! param for fluctuations
    real(wp), dimension(ny,nz) :: u_in,v_in,w_in
    ! ---------------------------------------------------------------------------
    ! param for averaging
    real(wp) :: nn1,inn1,ndeb_Riemann_pert
    ! test for higher-order extrapolation and derivatives for Riemann invariants
    real(wp) :: prs_RHS,Uin_RHS
    ! ---------------------------------------------------------------------------

    ! Index of left boundary: i=1
    i=1
       
    ! Update inlet points
    ! ===================
    !if ((is_RFM).and.(irk.eq.nrk)) then
    if (is_RFM) then
       call disturb_inlet_RFM_turb(u_in,v_in,w_in)
       if (is_2d) then
          w_in=0.0_wp
       endif
    endif

    ! relaxation coefficient
    ! ----------------------
    sigma=0.01_wp/(deltat*crk(irk))
    sigma=0.0_wp/(deltat*crk(irk))
    
    ! Update inlet points
    ! ===================
    do k=1,nz
       do j=1,ny

          ! Quantities from interior nodes
          ! ==============================

          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(2,j,k)*nxn_imin(j,k)+vv(2,j,k)*nyn_imin(j,k)+ww(2,j,k)*nzn_imin(j,k)

          !if ((j==1.or.j==ny).and.(k==1).and.(irk==nrk)) print *,ntime,j,Uin
          
          ! correct sign to have inwards velocity
          Uin=sign_imin*Uin
          
          ! product (roc)_0 (extrapolated from interior)
          roc0=rho_n(2,j,k)*c_(2,j,k)
          !roc0=rho_n(1,j,k)*c_(1,j,k)

          ! compute outgoing characteristic from interior nodes
          ! dp-(roc)_0 dU=cste <=> pb-(roc)_0 Ubn=pi-(roc)_0 Uin=am0
          am0= prs(2,j,k)-roc0*Uin


          ! coefficient taken flow direction into account
          coeff=(cdir_imin(j,k)/roc0)**2

          ! Solve p_b-roc0*U_b-am0=0 with Newton's method
          ! =============================================

          ! initial values (taken as interior values)
          ! --------------
          !Tb =T_tot
          !pb =p_tot
          !rob=rho_tot
          Tb =Tmp(2,j,k)
          pb =prs(2,j,k)
          rob=rho_n(2,j,k)

          ! Solve using approximate Newton's method
          ! ---------------------------------------
          ! input/output: initial and updated thermo. variables
          ! input: total enthalpy and entropy to be conserved
          ! input: interior part of Riemann invariant am0
          ! input: coeff taking into account flow direction
         call tcalc_Hstot(Tb,rob,pb,H_tot(j,k),s_tot(j,k),am0,coeff)

          !print *, 'call tcalc_Hstot ok',j,k
          ! update thermo variables
          ! -----------------------
          Tmp(1,j,k)=Tb
          prs(1,j,k)=pb
          rho_n(1,j,k)=rob     

          ! update normal velocity
          ! ----------------------
          Ubn=(pb-am0)/roc0

          ! compute velocity components by projecting modulus
          ! -------------------------------------------------
          !if ((is_RFM).and.(irk.eq.nrk)) then
          if (is_RFM) then
             uu(1,j,k)= Ubn*db(j,k,1)*cdir_imin(j,k) + u_in(j,k)
             vv(1,j,k)= Ubn*db(j,k,2)*cdir_imin(j,k) + v_in(j,k)
             ww(1,j,k)= Ubn*db(j,k,3)*cdir_imin(j,k) + w_in(j,k)
          else
             uu(1,j,k)= Ubn*db(j,k,1)*cdir_imin(j,k)
             vv(1,j,k)= Ubn*db(j,k,2)*cdir_imin(j,k)
             ww(1,j,k)= Ubn*db(j,k,3)*cdir_imin(j,k)
          endif

          ! update conservative variables
          ! -----------------------------
          rhou_n(1,j,k)= rob*uu(1,j,k)
          rhov_n(1,j,k)= rob*vv(1,j,k)
          rhow_n(1,j,k)= rob*ww(1,j,k)
          rhoe_n(1,j,k)= rob*( ecalc_tro(Tmp(1,j,k),rob) &
                             + 0.5_wp*(uu(1,j,k)**2+vv(1,j,k)**2+ww(1,j,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(1,j,k)=0.0_wp!+sigma*(rho_n(1,j,k)-rob)
          Krhou(1,j,k)=0.0_wp!+sigma*(rhou_n(1,j,k)-rob*uu(1,j,k))
          Krhov(1,j,k)=0.0_wp!+sigma*(rhov_n(1,j,k)-rob*vv(1,j,k))
          Krhow(1,j,k)=0.0_wp!+sigma*(rhow_n(1,j,k)-rob*ww(1,j,k))
          Krhoe(1,j,k)=0.0_wp!+sigma*(rhoe_n(1,j,k)-rob*(ecalc_tro(Tmp(1,j,k),rob) &
                             !       +0.5_wp*(uu(1,j,k)**2+vv(1,j,k)**2+ww(1,j,k)**2)))
       enddo
    enddo

  end subroutine bc_inflow_imin

  !==============================================================================
  subroutine bc_inflow_imax
  !==============================================================================
    !> Subsonic Inflow Boundary Condition at imax: extrapolate Riemann invariant
    !> to impose direction, total pressure and total temperature
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: j,k
    ! Riemann invariant dp-(roc)_0 dU
    real(wp) :: am0,roc0,coeff
    ! quantities at boundary points
    real(wp) :: rob,Tb,pb
    ! ---------------------------------------------------------------------------

    ! Update inlet points
    ! ===================
    do k=1,nz
       do j=1,ny

          ! Quantities from interior nodes
          ! ==============================

          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(nx-1,j,k)*nxn_imax(j,k)+vv(nx-1,j,k)*nyn_imax(j,k)+ww(nx-1,j,k)*nzn_imax(j,k)

          ! correct sign to have inwards velocity
          Uin=sign_imax*Uin

          ! product (roc)_0 (extrapolated from interior)
          roc0=rho_n(nx-1,j,k)*c_(nx-1,j,k)

          ! compute outgoing characteristic from interior nodes
          ! dp-(roc)_0 dU=cste <=> pb-(roc)_0 Ubn=pi-(roc)_0 Uin=am0
          am0= prs(nx-1,j,k)-roc0*Uin

          ! coefficient taken flow direction into account
          coeff=(cdir_imax(j,k)/roc0)**2

          ! Solve p_b-roc0*U_b-am0=0 with Newton's method
          ! =============================================

          ! initial values (taken as interior values)
          ! --------------
          Tb =T_tot
          pb =p_tot
          rob=rho_tot

          ! Solve using approximate Newton's method
          ! ---------------------------------------
          ! input/output: initial and updated thermo. variables
          ! input: total enthalpy and entropy to be conserved
          ! input: interior part of Riemann invariant am0
          ! input: coeff taking into account flow direction
          call tcalc_Hstot(Tb,rob,pb,H_tot(j,k),s_tot(j,k),am0,coeff)

          ! update thermo variables
          ! -----------------------
          Tmp(nx,j,k)=Tb
          prs(nx,j,k)=pb
          rho_n(nx,j,k)=rob     

          ! update normal velocity
          ! ----------------------
          Ubn=(pb-am0)/roc0

          ! compute velocity components by projecting modulus
          ! -------------------------------------------------
          uu(nx,j,k)= Ubn*db(j,k,1)*cdir_imax(j,k)
          vv(nx,j,k)= Ubn*db(j,k,2)*cdir_imax(j,k)
          ww(nx,j,k)= Ubn*db(j,k,3)*cdir_imax(j,k)

          ! update conservative variables
          ! -----------------------------
          rhou_n(nx,j,k)= rob*uu(nx,j,k)
          rhov_n(nx,j,k)= rob*vv(nx,j,k)
          rhow_n(nx,j,k)= rob*ww(nx,j,k)
          rhoe_n(nx,j,k)= rob*( ecalc_tro(Tmp(nx,j,k),rob) &
               + 0.5_wp*(uu(nx,j,k)**2+vv(nx,j,k)**2+ww(nx,j,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(nx,j,k)=0.0_wp
          Krhou(nx,j,k)=0.0_wp
          Krhov(nx,j,k)=0.0_wp
          Krhow(nx,j,k)=0.0_wp
          Krhoe(nx,j,k)=0.0_wp
       enddo
    enddo

  end subroutine bc_inflow_imax

  !==============================================================================
  subroutine bc_inflow_jmin
  !==============================================================================
    !> Subsonic Inflow Boundary Condition at jmin: extrapolate Riemann invariant
    !> to impose direction, total pressure and total temperature
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,k
    ! Riemann invariant dp-(roc)_0 dU
    real(wp) :: am0,roc0,coeff
    ! quantities at boundary points
    real(wp) :: rob,Tb,pb
    ! ---------------------------------------------------------------------------

    ! Update inlet points
    ! ===================
    do k=1,nz
       do i=1,nx

          ! Quantities from interior nodes
          ! ==============================

          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,2,k)*nxn_jmin(i,k)+vv(i,2,k)*nyn_jmin(i,k)+ww(i,2,k)*nzn_jmin(i,k)

          ! correct sign to have inwards velocity
          Uin=sign_jmin*Uin

          ! product (roc)_0 (extrapolated from interior)
          roc0=rho_n(i,2,k)*c_(i,2,k)

          ! compute outgoing characteristic from interior nodes
          ! dp-(roc)_0 dU=cste <=> pb-(roc)_0 Ubn=pi-(roc)_0 Uin=am0
          am0= prs(i,2,k)-roc0*Uin

          ! coefficient taken flow direction into account
          coeff=(cdir_jmin(i,k)/roc0)**2

          ! Solve p_b-roc0*U_b-am0=0 with Newton's method
          ! =============================================

          ! initial values (taken as interior values)
          ! --------------
          Tb =T_tot
          pb =p_tot
          rob=rho_tot

          ! Solve using approximate Newton's method
          ! ---------------------------------------
          ! input/output: initial and updated thermo. variables
          ! input: total enthalpy and entropy to be conserved
          ! input: interior part of Riemann invariant am0
          ! input: coeff taking into account flow direction
          call tcalc_Hstot(Tb,rob,pb,H_tot(i,k),s_tot(i,k),am0,coeff)

          ! update thermo variables
          ! -----------------------
          Tmp(i,1,k)=Tb
          prs(i,1,k)=pb
          rho_n(i,1,k)=rob     

          ! update normal velocity
          ! ----------------------
          Ubn=(pb-am0)/roc0

          ! compute velocity components by projecting modulus
          ! -------------------------------------------------
          uu(i,1,k)= Ubn*db(i,k,1)*cdir_jmin(i,k)
          vv(i,1,k)= Ubn*db(i,k,2)*cdir_jmin(i,k)
          ww(i,1,k)= Ubn*db(i,k,3)*cdir_jmin(i,k)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,1,k)= rob*uu(i,1,k)
          rhov_n(i,1,k)= rob*vv(i,1,k)
          rhow_n(i,1,k)= rob*ww(i,1,k)
          rhoe_n(i,1,k)= rob*( ecalc_tro(Tmp(i,1,k),rob) &
               + 0.5_wp*(uu(i,1,k)**2+vv(i,1,k)**2+ww(i,1,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,1,k)=0.0_wp
          Krhou(i,1,k)=0.0_wp
          Krhov(i,1,k)=0.0_wp
          Krhow(i,1,k)=0.0_wp
          Krhoe(i,1,k)=0.0_wp
       enddo
    enddo

  end subroutine bc_inflow_jmin

  !==============================================================================
  subroutine bc_inflow_jmax
  !==============================================================================
    !> Subsonic Inflow Boundary Condition at jmax: extrapolate Riemann invariant
    !> to impose direction, total pressure and total temperature
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,k
    ! Riemann invariant dp-(roc)_0 dU
    real(wp) :: am0,roc0,coeff
    ! quantities at boundary points
    real(wp) :: rob,Tb,pb
    ! ---------------------------------------------------------------------------

    ! Update inlet points
    ! ===================
    do k=1,nz
       do i=1,nx

          ! Quantities from interior nodes
          ! ==============================

          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,ny-1,k)*nxn_jmax(i,k)+vv(i,ny-1,k)*nyn_jmax(i,k)+ww(i,ny-1,k)*nzn_jmax(i,k)

          ! correct sign to have inwards velocity
          Uin=sign_jmax*Uin

          ! product (roc)_0 (extrapolated from interior)
          roc0=rho_n(i,ny-1,k)*c_(i,ny-1,k)

          ! compute outgoing characteristic from interior nodes
          ! dp-(roc)_0 dU=cste <=> pb-(roc)_0 Ubn=pi-(roc)_0 Uin=am0
          am0= prs(i,ny-1,k)-roc0*Uin

          ! coefficient taken flow direction into account
          coeff=(cdir_jmax(i,k)/roc0)**2

          ! Solve p_b-roc0*U_b-am0=0 with Newton's method
          ! =============================================

          ! initial values (taken as interior values)
          ! --------------
          Tb =T_tot
          pb =p_tot
          rob=rho_tot

          ! Solve using approximate Newton's method
          ! ---------------------------------------
          ! input/output: initial and updated thermo. variables
          ! input: total enthalpy and entropy to be conserved
          ! input: interior part of Riemann invariant am0
          ! input: coeff taking into account flow direction
          call tcalc_Hstot(Tb,rob,pb,H_tot(i,k),s_tot(i,k),am0,coeff)

          ! update thermo variables
          ! -----------------------
          Tmp(i,ny,k)=Tb
          prs(i,ny,k)=pb
          rho_n(i,ny,k)=rob     

          ! update normal velocity
          ! ----------------------
          Ubn=(pb-am0)/roc0

          ! compute velocity components by projecting modulus
          ! -------------------------------------------------
          uu(i,ny,k)= Ubn*db(i,k,1)*cdir_jmax(i,k)
          vv(i,ny,k)= Ubn*db(i,k,2)*cdir_jmax(i,k)
          ww(i,ny,k)= Ubn*db(i,k,3)*cdir_jmax(i,k)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,ny,k)= rob*uu(i,ny,k)
          rhov_n(i,ny,k)= rob*vv(i,ny,k)
          rhow_n(i,ny,k)= rob*ww(i,ny,k)
          rhoe_n(i,ny,k)= rob*( ecalc_tro(Tmp(i,ny,k),rob) &
               + 0.5_wp*(uu(i,ny,k)**2+vv(i,ny,k)**2+ww(i,ny,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,ny,k)=0.0_wp
          Krhou(i,ny,k)=0.0_wp
          Krhov(i,ny,k)=0.0_wp
          Krhow(i,ny,k)=0.0_wp
          Krhoe(i,ny,k)=0.0_wp
       enddo
    enddo

  end subroutine bc_inflow_jmax

  !==============================================================================
  subroutine bc_inflow_kmin
  !==============================================================================
    !> Subsonic Inflow Boundary Condition at kmin: extrapolate Riemann invariant
    !> to impose direction, total pressure and total temperature
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    ! Riemann invariant dp-(roc)_0 dU
    real(wp) :: am0,roc0,coeff
    ! quantities at boundary points
    real(wp) :: rob,Tb,pb
    ! ---------------------------------------------------------------------------

    ! Update inlet points
    ! ===================
    do j=1,ny
       do i=1,nx

          ! Quantities from interior nodes
          ! ==============================

          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,j,2)*nxn_kmin(i,j)+vv(i,j,2)*nyn_kmin(i,j)+ww(i,j,2)*nzn_kmin(i,j)

          ! correct sign to have inwards velocity
          Uin=sign_kmin*Uin

          ! product (roc)_0 (extrapolated from interior)
          roc0=rho_n(i,j,2)*c_(i,j,2)

          ! compute outgoing characteristic from interior nodes
          ! dp-(roc)_0 dU=cste <=> pb-(roc)_0 Ubn=pi-(roc)_0 Uin=am0
          am0= prs(i,j,2)-roc0*Uin

          ! coefficient taken flow direction into account
          coeff=(cdir_kmin(i,j)/roc0)**2

          ! Solve p_b-roc0*U_b-am0=0 with Newton's method
          ! =============================================

          ! initial values (taken as interior values)
          ! --------------
          Tb =T_tot
          pb =p_tot
          rob=rho_tot

          ! Solve using approximate Newton's method
          ! ---------------------------------------
          ! input/output: initial and updated thermo. variables
          ! input: total enthalpy and entropy to be conserved
          ! input: interior part of Riemann invariant am0
          ! input: coeff taking into account flow direction
          call tcalc_Hstot(Tb,rob,pb,H_tot(i,j),s_tot(i,j),am0,coeff)

          ! update thermo variables
          ! -----------------------
          Tmp(i,j,1)=Tb
          prs(i,j,1)=pb
          rho_n(i,j,1)=rob     

          ! update normal velocity
          ! ----------------------
          Ubn=(pb-am0)/roc0

          ! compute velocity components by projecting modulus
          ! -------------------------------------------------
          uu(i,j,1)= Ubn*db(i,j,1)*cdir_kmin(i,j)
          vv(i,j,1)= Ubn*db(i,j,2)*cdir_kmin(i,j)
          ww(i,j,1)= Ubn*db(i,j,3)*cdir_kmin(i,j)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,j,1)= rob*uu(i,j,1)
          rhov_n(i,j,1)= rob*vv(i,j,1)
          rhow_n(i,j,1)= rob*ww(i,j,1)
          rhoe_n(i,j,1)= rob*( ecalc_tro(Tmp(i,j,1),rob) &
               + 0.5_wp*(uu(i,j,1)**2+vv(i,j,1)**2+ww(i,j,1)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,j,1)=0.0_wp
          Krhou(i,j,1)=0.0_wp
          Krhov(i,j,1)=0.0_wp
          Krhow(i,j,1)=0.0_wp
          Krhoe(i,j,1)=0.0_wp
       enddo
    enddo

  end subroutine bc_inflow_kmin

  !==============================================================================
  subroutine bc_inflow_kmax
  !==============================================================================
    !> Subsonic Inflow Boundary Condition at kmax: extrapolate Riemann invariant
    !> to impose direction, total pressure and total temperature
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    ! Riemann invariant dp-(roc)_0 dU
    real(wp) :: am0,roc0,coeff
    ! quantities at boundary points
    real(wp) :: rob,Tb,pb
    ! ---------------------------------------------------------------------------

    ! Update inlet points
    ! ===================
    do j=1,ny
       do i=1,nx

          ! Quantities from interior nodes
          ! ==============================

          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,j,nz-1)*nxn_kmax(i,j)+vv(i,j,nz-1)*nyn_kmax(i,j)+ww(i,j,nz-1)*nzn_kmax(i,j)

          ! correct sign to have inwards velocity
          Uin=sign_kmax*Uin

          ! product (roc)_0 (extrapolated from interior)
          roc0=rho_n(i,j,nz-1)*c_(i,j,nz-1)

          ! compute outgoing characteristic from interior nodes
          ! dp-(roc)_0 dU=cste <=> pb-(roc)_0 Ubn=pi-(roc)_0 Uin=am0
          am0= prs(i,j,nz-1)-roc0*Uin

          ! coefficient taken flow direction into account
          coeff=(cdir_kmax(i,j)/roc0)**2

          ! Solve p_b-roc0*U_b-am0=0 with Newton's method
          ! =============================================

          ! initial values (taken as interior values)
          ! --------------
          Tb =T_tot
          pb =p_tot
          rob=rho_tot

          ! Solve using approximate Newton's method
          ! ---------------------------------------
          ! input/output: initial and updated thermo. variables
          ! input: total enthalpy and entropy to be conserved
          ! input: interior part of Riemann invariant am0
          ! input: coeff taking into account flow direction
          call tcalc_Hstot(Tb,rob,pb,H_tot(i,j),s_tot(i,j),am0,coeff)

          ! update thermo variables
          ! -----------------------
          Tmp(i,j,nz)=Tb
          prs(i,j,nz)=pb
          rho_n(i,j,nz)=rob     

          ! update normal velocity
          ! ----------------------
          Ubn=(pb-am0)/roc0

          ! compute velocity components by projecting modulus
          ! -------------------------------------------------
          uu(i,j,nz)= Ubn*db(i,j,1)*cdir_kmax(i,j)
          vv(i,j,nz)= Ubn*db(i,j,2)*cdir_kmax(i,j)
          ww(i,j,nz)= Ubn*db(i,j,3)*cdir_kmax(i,j)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,j,nz)= rob*uu(i,j,nz)
          rhov_n(i,j,nz)= rob*vv(i,j,nz)
          rhow_n(i,j,nz)= rob*ww(i,j,nz)
          rhoe_n(i,j,nz)= rob*( ecalc_tro(Tmp(i,j,nz),rob) &
               + 0.5_wp*(uu(i,j,nz)**2+vv(i,j,nz)**2+ww(i,j,nz)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,j,nz)=0.0_wp
          Krhou(i,j,nz)=0.0_wp
          Krhov(i,j,nz)=0.0_wp
          Krhow(i,j,nz)=0.0_wp
          Krhoe(i,j,nz)=0.0_wp
       enddo
    enddo

  end subroutine bc_inflow_kmax

  !==============================================================================
  subroutine bc_backpressure_imin
  !==============================================================================
    !> Outflow Boundary Condition at imin: set back pressure
    !> and extrapolate entropy from interior
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: j,k
    ! normal Mach number
    real(wp) :: Min
    ! quantities at boundary points
    real(wp) :: rob,sb
    ! ---------------------------------------------------------------------------
    ! radial equilibrium correction
    real(wp), dimension(ny,nz) :: dpr
    ! ---------------------------------------------------------------------------

    ! Compute Radial Equilibrium Approximation (REA): dp/dr=ro*(vth^2)/r
    ! ===============================================  
    if (is_rea) then
       call mpistop('radial equilibrium unplugged',1)
    else
       dpr=0.0_wp
    endif

    ! Update outlet points by specifying a back-pressure
    ! ==================================================

    do k=1,nz
       do j=1,ny

          ! velocity normal to the boundary
          ! -------------------------------
          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(2,j,k)*nxn_imin(j,k)+vv(2,j,k)*nyn_imin(j,k)+ww(2,j,k)*nzn_imin(j,k)
          ! normal Mach number at interior nodes
          ! (absolute value to suppress particular sign of the normal direction)
          Min= abs(Uin)/c_(2,j,k)

          ! set back pressure when Min<1
          ! ----------------------------
          ! if Min>=1, pressure is extrapolated from interior nodes
          if (Min.lt.1.0_wp) then
             prs(1,j,k)= p_exit+dpr(j,k)
          else
             prs(1,j,k)= prs(2,j,k)
          endif

          ! extrapolate entropy from interior nodes
          ! ---------------------------------------
          sb= scalc_tro(Tmp(2,j,k),rho_n(2,j,k))

          ! update thermo variables
          ! -----------------------
          rob= rocalc_ps(prs(1,j,k),sb,Tmp(2,j,k))
          rho_n(1,j,k)= rob
          Tmp(1,j,k)= tcalc_pro(prs(1,j,k),rob,Tmp(2,j,k))

          ! extrapolate velocity components from interior nodes
          ! ---------------------------------------------------
          uu(1,j,k) = uu(2,j,k)
          vv(1,j,k) = vv(2,j,k)
          ww(1,j,k) = ww(2,j,k)

          ! update conservative variables
          ! -----------------------------
          rhou_n(1,j,k)= rob*uu(1,j,k)
          rhov_n(1,j,k)= rob*vv(1,j,k)
          rhow_n(1,j,k)= rob*ww(1,j,k)
          rhoe_n(1,j,k)= rob*( ecalc_tro(Tmp(1,j,k),rob) &
               + 0.5_wp*(uu(1,j,k)**2+vv(1,j,k)**2+ww(1,j,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(1,j,k)=0.0_wp
          Krhou(1,j,k)=0.0_wp
          Krhov(1,j,k)=0.0_wp
          Krhow(1,j,k)=0.0_wp
          Krhoe(1,j,k)=0.0_wp

       enddo
    enddo

  end subroutine bc_backpressure_imin

  !==============================================================================
  subroutine bc_backpressure_imax
  !==============================================================================
    !> Outflow Boundary Condition at imax: set back pressure
    !> and extrapolate entropy from interior
  !==============================================================================
    use mod_constant
    use mod_time
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: j,k
    ! normal Mach number
    real(wp) :: Min
    ! quantities at boundary points
    real(wp) :: rob,sb
    ! ---------------------------------------------------------------------------
    ! radial equilibrium correction
    real(wp), dimension(ny,nz) :: dpr
    ! ---------------------------------------------------------------------------

    ! Compute Radial Equilibrium Approximation (REA): dp/dr=ro*(vth^2)/r
    ! ===============================================  
    if (is_rea) then
       call mpistop('radial equilibrium unplugged',1)
    else
       dpr=0.0_wp
    endif
    
    ! Update outlet points by specifying a back-pressure
    ! ==================================================   
    do k=1,nz
       do j=1,ny

          ! velocity normal to the boundary
          ! -------------------------------
          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(nx-1,j,k)*nxn_imax(j,k)+vv(nx-1,j,k)*nyn_imax(j,k)+ww(nx-1,j,k)*nzn_imax(j,k)
          ! normal Mach number at interior nodes
          ! (absolute value to suppress particular sign of the normal direction)
          Min= abs(Uin)/c_(nx-1,j,k)

          ! set back pressure when Min<1
          ! ----------------------------
          ! if Min>=1, pressure is extrapolated from interior nodes
          if (Min.lt.1.0_wp) then
             prs(nx,j,k)= p_exit+dpr(j,k)
          else
             prs(nx,j,k)= prs(nx-1,j,k)
          endif

          ! extrapolate entropy from interior nodes
          ! ---------------------------------------
          sb= scalc_tro(Tmp(nx-1,j,k),rho_n(nx-1,j,k))

          ! update thermo variables
          ! -----------------------
          rob= rocalc_ps(prs(nx,j,k),sb,Tmp(nx-1,j,k))
          rho_n(nx,j,k)= rob
          Tmp(nx,j,k)= tcalc_pro(prs(nx,j,k),rob,Tmp(nx-1,j,k))

          ! extrapolate velocity components from interior nodes
          ! ---------------------------------------------------
          uu(nx,j,k) = uu(nx-1,j,k)
          vv(nx,j,k) = vv(nx-1,j,k)
          ww(nx,j,k) = ww(nx-1,j,k)

          ! update conservative variables
          ! -----------------------------
          rhou_n(nx,j,k)= rob*uu(nx,j,k)
          rhov_n(nx,j,k)= rob*vv(nx,j,k)
          rhow_n(nx,j,k)= rob*ww(nx,j,k)
          rhoe_n(nx,j,k)= rob*( ecalc_tro(Tmp(nx,j,k),rob) &
               + 0.5_wp*(uu(nx,j,k)**2+vv(nx,j,k)**2+ww(nx,j,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(nx,j,k)=0.0_wp
          Krhou(nx,j,k)=0.0_wp
          Krhov(nx,j,k)=0.0_wp
          Krhow(nx,j,k)=0.0_wp
          Krhoe(nx,j,k)=0.0_wp

       enddo
    enddo

  end subroutine bc_backpressure_imax

  !==============================================================================
  subroutine bc_backpressure_jmin
  !==============================================================================
    !> Outflow Boundary Condition at jmin: set back pressure
    !> and extrapolate entropy from interior
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,k
    ! normal Mach number
    real(wp) :: Min
    ! quantities at boundary points
    real(wp) :: rob,sb
    ! ---------------------------------------------------------------------------
    ! radial equilibrium correction
    real(wp), dimension(nx,nz) :: dpr
    ! ---------------------------------------------------------------------------

    ! Compute Radial Equilibrium Approximation (REA): dp/dr=ro*(vth^2)/r
    ! ===============================================  
    if (is_rea) then
       call mpistop('radial equilibrium unplugged',1)
    else
       dpr=0.0_wp
    endif

    ! Update outlet points by specifying a back-pressure
    ! ==================================================

    do k=1,nz
       do i=1,nx

          ! velocity normal to the boundary
          ! -------------------------------
          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,2,k)*nxn_jmin(i,k)+vv(i,2,k)*nyn_jmin(i,k)+ww(i,2,k)*nzn_jmin(i,k)
          ! normal Mach number at interior nodes
          ! (absolute value to suppress particular sign of the normal direction)
          Min= abs(Uin)/c_(i,2,k)

          ! set back pressure when Min<1
          ! ----------------------------
          ! if Min>=1, pressure is extrapolated from interior nodes
          if (Min.lt.1.0_wp) then
             prs(i,1,k)= p_exit+dpr(i,k)
          else
             prs(i,1,k)= prs(i,2,k)
          endif

          ! extrapolate entropy from interior nodes
          ! ---------------------------------------
          sb= scalc_tro(Tmp(i,2,k),rho_n(i,2,k))

          ! update thermo variables
          ! -----------------------
          rob= rocalc_ps(prs(i,1,k),sb,Tmp(i,2,k))
          rho_n(i,1,k)= rob
          Tmp(i,1,k)= tcalc_pro(prs(i,1,k),rob,Tmp(i,2,k))

          ! extrapolate velocity components from interior nodes
          ! ---------------------------------------------------
          uu(i,1,k) = uu(i,2,k)
          vv(i,1,k) = vv(i,2,k)
          ww(i,1,k) = ww(i,2,k)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,1,k)= rob*uu(i,1,k)
          rhov_n(i,1,k)= rob*vv(i,1,k)
          rhow_n(i,1,k)= rob*ww(i,1,k)
          rhoe_n(i,1,k)= rob*( ecalc_tro(Tmp(i,1,k),rob) &
               + 0.5_wp*(uu(i,1,k)**2+vv(i,1,k)**2+ww(i,1,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,1,k)=0.0_wp
          Krhou(i,1,k)=0.0_wp
          Krhov(i,1,k)=0.0_wp
          Krhow(i,1,k)=0.0_wp
          Krhoe(i,1,k)=0.0_wp

       enddo
    enddo

  end subroutine bc_backpressure_jmin

  !==============================================================================
  subroutine bc_backpressure_jmax
  !==============================================================================
    !> Outflow Boundary Condition at jmax: set back pressure
    !> and extrapolate entropy from interior
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,k
    ! normal Mach number
    real(wp) :: Min
    ! quantities at boundary points
    real(wp) :: rob,sb
    ! ---------------------------------------------------------------------------
    ! radial equilibrium correction
    real(wp), dimension(nx,nz) :: dpr
    ! ---------------------------------------------------------------------------

    ! Compute Radial Equilibrium Approximation (REA): dp/dr=ro*(vth^2)/r
    ! ===============================================  
    if (is_rea) then
       call mpistop('radial equilibrium unplugged',1)
    else
       dpr=0.0_wp
    endif

    ! Update outlet points by specifying a back-pressure
    ! ==================================================

    do k=1,nz
       do i=1,nx

          ! velocity normal to the boundary
          ! -------------------------------
          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,ny-1,k)*nxn_jmax(i,k)+vv(i,ny-1,k)*nyn_jmax(i,k)+ww(i,ny-1,k)*nzn_jmax(i,k)
          ! normal Mach number at interior nodes
          ! (absolute value to suppress particular sign of the normal direction)
          Min= abs(Uin)/c_(i,ny-1,k)

          ! set back pressure when Min<1
          ! ----------------------------
          ! if Min>=1, pressure is extrapolated from interior nodes
          if (Min.lt.1.0_wp) then
             prs(i,ny,k)= p_exit+dpr(i,k)
          else
             prs(i,ny,k)= prs(i,ny-1,k)
          endif

          ! extrapolate entropy from interior nodes
          ! ---------------------------------------
          sb= scalc_tro(Tmp(i,ny-1,k),rho_n(i,ny-1,k))

          ! update thermo variables
          ! -----------------------
          rob= rocalc_ps(prs(i,ny,k),sb,Tmp(i,ny-1,k))
          rho_n(i,ny,k)= rob
          Tmp(i,ny,k)= tcalc_pro(prs(i,ny,k),rob,Tmp(i,ny-1,k))

          ! extrapolate velocity components from interior nodes
          ! ---------------------------------------------------
          uu(i,ny,k) = uu(i,ny-1,k)
          vv(i,ny,k) = vv(i,ny-1,k)
          ww(i,ny,k) = ww(i,ny-1,k)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,ny,k)= rob*uu(i,ny,k)
          rhov_n(i,ny,k)= rob*vv(i,ny,k)
          rhow_n(i,ny,k)= rob*ww(i,ny,k)
          rhoe_n(i,ny,k)= rob*( ecalc_tro(Tmp(i,ny,k),rob) &
               + 0.5_wp*(uu(i,ny,k)**2+vv(i,ny,k)**2+ww(i,ny,k)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,ny,k)=0.0_wp
          Krhou(i,ny,k)=0.0_wp
          Krhov(i,ny,k)=0.0_wp
          Krhow(i,ny,k)=0.0_wp
          Krhoe(i,ny,k)=0.0_wp

       enddo
    enddo

  end subroutine bc_backpressure_jmax

  !==============================================================================
  subroutine bc_backpressure_kmin
  !==============================================================================
    !> Outflow Boundary Condition at kmin: set back pressure
    !> and extrapolate entropy from interior
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    ! normal Mach number
    real(wp) :: Min
    ! quantities at boundary points
    real(wp) :: rob,sb
    ! ---------------------------------------------------------------------------
    ! radial equilibrium correction
    real(wp), dimension(nx,ny) :: dpr
    ! ---------------------------------------------------------------------------

    ! Compute Radial Equilibrium Approximation (REA): dp/dr=ro*(vth^2)/r
    ! ===============================================  
    if (is_rea) then
       call mpistop('radial equilibrium unplugged',1)
    else
       dpr=0.0_wp
    endif

    ! Update outlet points by specifying a back-pressure
    ! ==================================================

    do j=1,ny
       do i=1,nx

          ! velocity normal to the boundary
          ! -------------------------------
          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,j,2)*nxn_kmin(i,j)+vv(i,j,2)*nyn_kmin(i,j)+ww(i,j,2)*nzn_kmin(i,j)
          ! normal Mach number at interior nodes
          ! (absolute value to suppress particular sign of the normal direction)
          Min= abs(Uin)/c_(i,j,2)

          ! set back pressure when Min<1
          ! ----------------------------
          ! if Min>=1, pressure is extrapolated from interior nodes
          if (Min.lt.1.0_wp) then
             prs(i,j,1)= p_exit+dpr(i,j)
          else
             prs(i,j,1)= prs(i,j,2)
          endif

          ! extrapolate entropy from interior nodes
          ! ---------------------------------------
          sb= scalc_tro(Tmp(i,j,2),rho_n(i,j,2))

          ! update thermo variables
          ! -----------------------
          rob= rocalc_ps(prs(i,j,1),sb,Tmp(i,j,2))
          rho_n(i,j,1)= rob
          Tmp(i,j,1)= tcalc_pro(prs(i,j,1),rob,Tmp(i,j,2))

          ! extrapolate velocity components from interior nodes
          ! ---------------------------------------------------
          uu(i,j,1) = uu(i,j,2)
          vv(i,j,1) = vv(i,j,2)
          ww(i,j,1) = ww(i,j,2)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,j,1)= rob*uu(i,j,1)
          rhov_n(i,j,1)= rob*vv(i,j,1)
          rhow_n(i,j,1)= rob*ww(i,j,1)
          rhoe_n(i,j,1)= rob*( ecalc_tro(Tmp(i,j,1),rob) &
               + 0.5_wp*(uu(i,j,1)**2+vv(i,j,1)**2+ww(i,j,1)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,j,1)=0.0_wp
          Krhou(i,j,1)=0.0_wp
          Krhov(i,j,1)=0.0_wp
          Krhow(i,j,1)=0.0_wp
          Krhoe(i,j,1)=0.0_wp

       enddo
    enddo

  end subroutine bc_backpressure_kmin

  !==============================================================================
  subroutine bc_backpressure_kmax
  !==============================================================================
    !> Outflow Boundary Condition at kmax: set back pressure
    !> and extrapolate entropy from interior
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j
    ! normal Mach number
    real(wp) :: Min
    ! quantities at boundary points
    real(wp) :: rob,sb
    ! ---------------------------------------------------------------------------
    ! radial equilibrium correction
    real(wp), dimension(nx,ny) :: dpr
    ! ---------------------------------------------------------------------------

    ! Compute Radial Equilibrium Approximation (REA): dp/dr=ro*(vth^2)/r
    ! ===============================================  
    if (is_rea) then
       call mpistop('radial equilibrium unplugged',1)
    else
       dpr=0.0_wp
    endif

    ! Update outlet points by specifying a back-pressure
    ! ==================================================

    do j=1,ny
       do i=1,nx

          ! velocity normal to the boundary
          ! -------------------------------
          ! normal velocity at interior nodes Uin=Ui.nb
          Uin= uu(i,j,nz-1)*nxn_kmax(i,j)+vv(i,j,nz-1)*nyn_kmax(i,j)+ww(i,j,nz-1)*nzn_kmax(i,j)
          ! normal Mach number at interior nodes
          ! (absolute value to suppress particular sign of the normal direction)
          Min= abs(Uin)/c_(i,j,nz-1)

          ! set back pressure when Min<1
          ! ----------------------------
          ! if Min>=1, pressure is extrapolated from interior nodes
          if (Min.lt.1.0_wp) then
             prs(i,j,nz)= p_exit+dpr(i,j)
          else
             prs(i,j,nz)= prs(i,j,nz-1)
          endif

          ! extrapolate entropy from interior nodes
          ! ---------------------------------------
          sb= scalc_tro(Tmp(i,j,nz-1),rho_n(i,j,nz-1))

          ! update thermo variables
          ! -----------------------
          rob= rocalc_ps(prs(i,j,nz),sb,Tmp(i,j,nz-1))
          rho_n(i,j,nz)= rob
          Tmp(i,j,nz)= tcalc_pro(prs(i,j,nz),rob,Tmp(i,j,nz-1))

          ! extrapolate velocity components from interior nodes
          ! ---------------------------------------------------
          uu(i,j,nz) = uu(i,j,nz-1)
          vv(i,j,nz) = vv(i,j,nz-1)
          ww(i,j,nz) = ww(i,j,nz-1)

          ! update conservative variables
          ! -----------------------------
          rhou_n(i,j,nz)= rob*uu(i,j,nz)
          rhov_n(i,j,nz)= rob*vv(i,j,nz)
          rhow_n(i,j,nz)= rob*ww(i,j,nz)
          rhoe_n(i,j,nz)= rob*( ecalc_tro(Tmp(i,j,nz),rob) &
               + 0.5_wp*(uu(i,j,nz)**2+vv(i,j,nz)**2+ww(i,j,nz)**2) )

          ! nullify increments
          ! ------------------
          Krho(i,j,nz)=0.0_wp
          Krhou(i,j,nz)=0.0_wp
          Krhov(i,j,nz)=0.0_wp
          Krhow(i,j,nz)=0.0_wp
          Krhoe(i,j,nz)=0.0_wp

       enddo
    enddo

  end subroutine bc_backpressure_kmax

end module mod_bc_inlet_outlet
