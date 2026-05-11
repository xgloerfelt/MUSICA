!===============================================================================
subroutine grid_finalize
!===============================================================================
  !> Finalize the grid elements
  !> 1. determine grid center (i0,j0,k0) per block
  !> 2. write grid
  !> 3. communicate global grid among procs
  !> 4. partitioning of the grid on local proc
  !> 5. compute grid metrics
  !> 6. communicate metrics
  !> 7. compute wall normals
!===============================================================================
  use mod_mpi_part
  use mod_grid
  use mod_constant
  use warnstop
  use mod_utils
  use mod_grid_directions ! TO BE CHANGED used to determine deltay -> must be suppressed
  implicit none
  ! ----------------------------------------------------------------------------
  integer :: i,j,k
  ! ----------------------------------------------------------------------------

  ! Determine grid center (i0,j0,k0) per domain
  ! ===========================================
  if (mod(nx,2)==0) then
     i0=nx/2
  else
     i0=(nx+1)/2
  endif
  if (mod(ny,2)==0) then
     j0=ny/2
  else
     j0=(ny+1)/2
  endif
  if (mod(nz,2)==0) then
     k0=nz/2
  else
     k0=(nz+1)/2
  endif

  ! Determine local xmin,xmax,ymin,ymax,zmin,zmax
  ! ==============================================
  xmin=minval(minval(xc(1:nx,1:ny),1),1)
  xmax=maxval(maxval(xc(1:nx,1:ny),1),1)
  ymin=minval(minval(yc(1:nx,1:ny),1),1)
  ymax=maxval(maxval(yc(1:nx,1:ny),1),1)
  zmin=minval(z(1:nz),1)
  zmax=maxval(z(1:nz),1)

  call MPI_ALLREDUCE(MPI_IN_PLACE,xmin,1,MPI_DOUBLE_PRECISION,MPI_MIN,COMM_global,info)
  call MPI_ALLREDUCE(MPI_IN_PLACE,xmax,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_global,info)
  call MPI_ALLREDUCE(MPI_IN_PLACE,ymin,1,MPI_DOUBLE_PRECISION,MPI_MIN,COMM_global,info)
  call MPI_ALLREDUCE(MPI_IN_PLACE,ymax,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_global,info)
  call MPI_ALLREDUCE(MPI_IN_PLACE,zmin,1,MPI_DOUBLE_PRECISION,MPI_MIN,COMM_global,info)
  call MPI_ALLREDUCE(MPI_IN_PLACE,zmax,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_global,info)

  ! Compute metrics
  ! ===============
  call grid_metrics
  
  if (iproc==0) print *,'Metrics grid OK'
  
  ! Enforce metrics
  if ((TGV).or.(CHIT)) then
     !deltax=abs(xc(2,1)-xc(1,1))
     !deltay=abs(yc(1,2)-yc(1,1))
     !deltaz=abs(z(2)-z(1))
     deltax=2.0_wp*pi/ngx
     deltay=2.0_wp*pi/ngx
     deltaz=2.0_wp*pi/ngx     
     idx= 1.0_wp/deltax;   idx_v= 1.0_wp/deltax
     idy= 1.0_wp/deltay;   idy_v= 1.0_wp/deltay
     idz= 1.0_wp/deltaz;   idz_v= 1.0_wp/deltaz
  endif
  if ((CHAN).or.(PHILL)) then
     idz  = 1.0_wp/deltaz
     idz_v= 1.0_wp/deltaz
  endif

  ! Computation of wall normals and BC parameters
  ! =============================================
  call grid_normals
  if (iproc==0) print *,'Grid normals OK'
  
  if ((.not.CYL).and.(.not.TURB).and.(.not.TE)) &
                                !deltay=abs(ygc(1,2)-ygc(1,1))
       deltay=abs(yc(1,2)-yc(1,1))
  if (is_swapij_bl(3).or.is_swapij_bl(4)) &
                                ! deltay=abs(ygc(2,1)-ygc(1,1))  <~ Useful ?? What is it for ?
       deltay=abs(yc(2,1)-yc(1,1))
  if (ACT) deltay = 1d-6!4d-7

  if (SRC) then
     deltax=xc(2,1)-xc(1,1) 
     if (is_adim) deltax=deltax*L_ref
  endif

end subroutine grid_finalize
 
!===============================================================================
subroutine grid_metrics
!===============================================================================
  !> Compute grid metrics
!===============================================================================
  use mod_grid
  use mod_bc
  implicit none
  ! ---------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------

  ! for inviscid fluxes (ngh ghost cells)
  ! -------------------------------------
  call grid_metrics_ksi
  call grid_metrics_eta

  ! for viscous fluxes (ngh_v ghost cells)
  ! --------------------------------------
  call grid_metrics_ksi_v
  call grid_metrics_eta_v

  ! curvilinear metrics for wall BC
  ! -------------------------------
  if ((BC_face(1,1)%sort==0).or.(BC_face(1,1)%sort<=-3)) &
       call grid_metrics_wall_imin
  if ((BC_face(1,2)%sort==0).or.(BC_face(1,2)%sort<=-3)) &
       call grid_metrics_wall_imax
  if ((BC_face(2,1)%sort==0).or.(BC_face(2,1)%sort<=-3)) &
       call grid_metrics_wall_jmin
  if ((BC_face(2,2)%sort==0).or.(BC_face(2,2)%sort<=-3)) &
       call grid_metrics_wall_jmax

  ! communications of metrics for ghost points
  ! ------------------------------------------
  call grid_comm_metrics_curv

  ! inverse Jacobian
  ! ----------------
  ! for inviscid fluxes (ngh ghost cells)
  call grid_metrics_ijacob
  ! for viscous fluxes (ngh_v ghost cells)
  call grid_metrics_ijacob_v

  ! norms of gradients metrics [for artificial viscosity] IRS TO BE CHANGED
  ! --------------------------
  call grid_metrics_gradients

  ! Cartesian metrics along z
  ! -------------------------
  if (is_2d) then
     idz  =1.0_wp/deltaz
     idz_v=1.0_wp/deltaz
  else
     call grid_metrics_cart(idz(1:nz),z,nz,3,ngh)   ! for inviscid fluxes
     call grid_comm_metrics_cart(idz,nz,3,ngh)
     call grid_metrics_cart(idz_v(1:nz),z,nz,3,ngh_v) ! for viscous fluxes
     call grid_comm_metrics_cart(idz_v,nz,3,ngh_v)
  endif

  ! compute near-wall metrics for Cartesian directions
  ! --------------------------------------------------
  call grid_metrics_wall_cart

end subroutine grid_metrics
