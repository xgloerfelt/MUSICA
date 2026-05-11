!===============================================================================
subroutine compute_cl_cd
!===============================================================================
  !> Compute lift and drag coefficients in 3D curvilinear
!===============================================================================
  use mod_mpi_part
  use mod_mpi_types_two_sided ! for indices iis,ijs,iks
  use mod_constant
  use mod_flow
  use mod_time
  implicit none
  ! ----------------------------------------------------------------------------
  integer :: i,j,k,i1,j1,k1
  real :: cl,cd,clv,cdv,fac
  ! ----------------------------------------------------------------------------

  ! Initialize lift and drag (for all procs)
  ! ========================
  cl=0.0_wp
  cd=0.0_wp
  clv=0.0_wp
  cdv=0.0_wp
  
  ! For walls at imin index
  ! -----------------------
  if (is_bc_wall(1,1)) then
     ! contribution of pressure to the force
     do k=1,nz
        do j=1,ny
           cd = cd + prs(1,j,k)*nxndl_imin(j)
           cl = cl + prs(1,j,k)*nyndl_imin(j)
        enddo
     enddo

     ! contribution of viscous stresses to the force
     ! tau.nx=tau11*ksi_x+tau12*ksi_y -> Frhou in visc.
     ! tau.ny=tau12*ksi_x+tau22*ksi_y -> Frhov in visc.
     do k=1,nz
        do j=1,ny
           cdv = cdv + Frhou(1,j,k)*sgn_imin
           clv = clv + Frhov(1,j,k)*sgn_imin
        enddo
     enddo
  endif

  ! For walls at imax index
  ! -----------------------
  if (is_bc_wall(1,2)) then
     ! contribution of pressure to the force
     do k=1,nz
        do j=1,ny
           cd = cd + prs(nx,j,k)*nxndl_imax(j)
           cl = cl + prs(nx,j,k)*nyndl_imax(j)
        enddo
     enddo

     ! contribution of viscous stresses to the force
     ! tau.nx=tau11*ksi_x+tau12*ksi_y -> Frhou in visc.
     ! tau.ny=tau12*ksi_x+tau22*ksi_y -> Frhov in visc.
     do k=1,nz
        do j=1,ny
           cdv = cdv + Frhou(nx,j,k)*sgn_imax
           clv = clv + Frhov(nx,j,k)*sgn_imax
        enddo
     enddo
  endif

  ! For walls at jmin index
  ! -----------------------
  if (is_bc_wall(2,1)) then
     ! contribution of pressure to the force
     do k=1,nz
        do i=1,nx
           cd = cd + prs(i,1,k)*nxndl_jmin(i)
           cl = cl + prs(i,1,k)*nyndl_jmin(i)
        enddo
     enddo

     ! contribution of viscous stresses to the force
     ! tau.nx=tau11*eta_x+tau12*eta_y -> Grhou in visc.
     ! tau.ny=tau12*eta_x+tau22*eta_y -> Grhov in visc.
     do k=1,nz
        do i=1,nx
           cdv = cdv + Grhou(i,1,k)*sgn_jmin
           clv = clv + Grhov(i,1,k)*sgn_jmin
        enddo
     enddo
  endif

  ! For walls at jmax index
  ! -----------------------
  if (is_bc_wall(2,2)) then
     ! contribution of pressure to the force
     do k=1,nz
        do i=1,nx
           cd = cd + prs(i,ny,k)*nxndl_jmax(i)
           cl = cl + prs(i,ny,k)*nyndl_jmax(i)
        enddo
     enddo

     ! contribution of viscous stresses to the force
     ! tau.nx=tau11*eta_x+tau12*eta_y -> Grhou in visc.
     ! tau.ny=tau12*eta_x+tau22*eta_y -> Grhov in visc.
     do k=1,nz
        do i=1,nx
           cdv = cdv + Grhou(i,ny,k)*sgn_jmax
           clv = clv + Grhov(i,ny,k)*sgn_jmax
        enddo
     enddo
  endif

  ! Sum over processes
  ! ==================
  call MPI_ALLREDUCE(MPI_IN_PLACE,cl,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)  
  call MPI_ALLREDUCE(MPI_IN_PLACE,cd,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)  
  call MPI_ALLREDUCE(MPI_IN_PLACE,clv,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
  call MPI_ALLREDUCE(MPI_IN_PLACE,cdv,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)

  ! Normalize
  ! =========

  ! adim for cylinder case
  fac=2.0_wp/(rho_ref*u_ref**2*L_ref*ngz)

  cd=cd*fac
  cl=cl*fac
  cdv=cdv*fac
  clv=clv*fac
  
  ! Write  lift and drag [-> in coeff.dat opened in stats.f90]
  ! ====================
  if (iproc==0) write(199,'(i12,1x,6(f15.10,1x))') ntotal,time,tstar,cl,cd,clv,cdv
 
end subroutine compute_cl_cd
