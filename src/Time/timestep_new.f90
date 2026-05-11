!===============================================================================
subroutine timestep_new
!===============================================================================
  !> Computation of the global timestep
  ! new writing May 2022 by XG
!===============================================================================
  use mod_mpi
  use mod_time
  use mod_flow     ! <- for uu,vv,ww,c_
  use mod_constant ! <- for ..
  use warnstop
  implicit none
  ! ---------------------------------------------------------------------------
  integer :: i,j,k
  ! minimum mesh size
  integer :: ind_min(2),iz_min(1),ip_min(1),ind3_min(3)
  integer, dimension(:), allocatable :: ind_i,ind_j,ind_k
  real(wp) :: delta_min,d_min
  real(wp), dimension(nx,ny) :: d2D_min
  real(wp), dimension(nx,ny,nz) :: d3D_min
  real(wp), dimension(nz) :: dz_min
  real(wp), dimension(:), allocatable :: dp_min
  logical :: is_min_z
  ! maximum velocity
  real(wp) :: u_max,u_maxp,tf
  ! ---------------------------------------------------------------------------
  real(wp) :: deltat_visq
  
  if (iproc==0) then
     print *,repeat('=',70)
     print *,'Compute timestep'
  endif

  ! Determination of minimal mesh size
  ! ==================================

  ! In 2-D slices (third direction is always extruded for the moment)
  ! -------------
  ! initialize array with large values
  d3D_min=1.0e6_wp
  d2D_min=1.0e6_wp
  dz_min =1.0e6_wp
  
  ! minimal mesh size along i
  do j=1,ny
     do i=1,nx-1
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i+1,j)-xc(i,j))**2+(yc(i+1,j)-yc(i,j))**2))
     enddo
  enddo
  ! minimal mesh size along j
  do j=1,ny-1
     do i=1,nx
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i,j+1)-xc(i,j))**2+(yc(i,j+1)-yc(i,j))**2))
     enddo
  enddo
  ! minimal mesh size along first diagonal
  do j=1,ny-1
     do i=1,nx-1
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i+1,j+1)-xc(i,j))**2+(yc(i+1,j+1)-yc(i,j))**2))
     enddo
  enddo
  ! minimal mesh size along second diagonal
  do j=1,ny-1
     do i=1,nx-1
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i,j+1)-xc(i+1,j))**2+(yc(i,j+1)-yc(i+1,j))**2))
     enddo
  enddo

  ! Along z (third direction)
  ! -------
  ! minimal mesh size along k
  if (.not.is_2D) then
     do k=1,nz-1
        dz_min(k)=z(k+1)-z(k)
     enddo
  endif

  ! Search smallest mesh size (and its location)
  ! --------------------------------------------
  ! location of min for a proc
  ind_min=minloc(d2D_min)
  iz_min=minloc(dz_min)

  ! minimum taking into account deltaz
  d_min=min(d2D_min(ind_min(1),ind_min(2)),dz_min(iz_min(1)))

  ! check if z has the limiting dimension
  is_min_z=.false.
  if (d_min==dz_min(iz_min(1))) is_min_z=.true.

  ! search min among MPI domains
  call MPI_ALLREDUCE(d_min,delta_min,1,MPI_DOUBLE_PRECISION,MPI_MIN,COMM_global,info)

  ! Indicate to user where is the minimal mesh size
  ! -----------------------------------------------
  allocate(ind_i(0:nproc-1),ind_j(0:nproc-1),ind_k(0:nproc-1))
  allocate(dp_min(1:nproc))

  ! gather d_min on proc 0
  call MPI_GATHER(d_min,1,MPI_DOUBLE_PRECISION,dp_min,1,MPI_DOUBLE_PRECISION,0,COMM_global,info)
  ! gather indices on proc 0
  call MPI_GATHER(ind_min(1),1,MPI_INTEGER,ind_i,1,MPI_INTEGER,0,COMM_global,info)
  call MPI_GATHER(ind_min(2),1,MPI_INTEGER,ind_j,1,MPI_INTEGER,0,COMM_global,info)
  call MPI_GATHER( iz_min   ,1,MPI_INTEGER,ind_k,1,MPI_INTEGER,0,COMM_global,info)

  if (iproc==0) then
     
     ! first proc which has min
     ip_min=minloc(dp_min)-1

     ! proc 0 print min at screen
     !!print *,'comp',dp_min(ip_min(1)+1),delta_min
     print 100,dp_min(ip_min(1)+1)
100  format(1x,'~> minimum mesh size= ',e18.11)
     print 101,ind_i(ip_min(1)),ind_j(ip_min(1)),ind_k(ip_min(1))
101  format(1x,'~> located at (i,j,k)=(',i5,',',i5,',',i5,')')
     print 102,nob(ip_min(1)),ip_min(1)
102  format(1x,'~> in block ',i4,' (proc ',i5,')')

  endif
  deallocate(ind_i,ind_j,ind_k,dp_min)

  ! Determination of max velocity norm
  ! ==================================
  u_maxp=0.0_wp
  do k=1,nz
     do j=1,ny
        do i=1,nx
           u_max=max(u_maxp,sqrt(uu(i,j,k)**2+vv(i,j,k)**2+ww(i,j,k)**2)+c_(i,j,k))
           u_maxp=u_max
        enddo
     enddo
  enddo

  ! search max among MPI domains
  call MPI_ALLREDUCE(MPI_IN_PLACE,u_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_global,info)

  ! Compute deltat
  ! ==============
  deltat= CFL*delta_min/u_max

  if (iorder_visc.ne.0) then
     if (iproc==0) print *,deltat,'CFL',CFL

     deltat_visq= 0.5*delta_min**2*rho_ref/mu_ref

     if (iproc==0) print *,deltat_visq,'Fourier'
  endif

!!$  deltat=1.444378773634171E-003
!!! CHAN deltat=1.061015157882405E-008
!!deltat=1.E-6

  ! Select between viscous/inviscid timestep condition
  
  ! Nondimensional timestep
  ! -----------------------
  dtstar = deltat/tscale

  ! Determine nmax from timemax
  ! -----------------------
  tf = timemax*tscale
!!$  print *,delta_min,deltat,tf,timemax,tscale,tf/deltat
!!$
!!$  if (.not.is_dtlocal) then
!!$     nmax=min(nmax,int(tf/deltat)+1)
!!$  endif
!!$  if (int(dtstar*nmax).ge.10000) call mpistop("/!\ tstar by the end of the simulation will be greater than 9999, problem with timestamp.",0)

  if (mod(ntime,nprint).eq.0) then  !!!!!  FOR dtvar TO BE CHANGED
     if (iproc==0) then
        print *,'Dt [s], Dt* [-]:',deltat,dtstar
     endif
  endif
  
  if (iproc==0) print *,repeat('=',70)

  ! local timestep
  ! ==============
  if (is_dtlocal) then
     allocate(dt_local(nx,ny,nz))

     ! tests compatibility: .not.is_RFM  .not.is_eigenmode

     !!!! TO BE WRITTEN
  endif
  ! /!\ some options are not compatible with the use of local timestep
  ! where time-dependent source terms or boundary conditions are imposed
  ! -> is_source; is_eigenmode; suction and blowing; is_RFM in BC ......

  
end subroutine timestep_new

!===============================================================================
subroutine timestep
!===============================================================================
  !> Computation of the global timestep
  ! new writing May 2022 by XG
!===============================================================================
  use mod_mpi
  use mod_time
  use mod_flow     ! <- for uu,vv,ww,c_
  use mod_constant ! <- for ..
  use warnstop
  implicit none
  ! ---------------------------------------------------------------------------
  integer :: i,j,k
  ! minimum mesh size
  integer :: ind_min(2),iz_min(1),ip_min(1),ind3_min(3)
  real(wp) :: delta_min,d_min
  real(wp), dimension(nx,ny) :: d2D_min
  real(wp), dimension(nx,ny,nz) :: d3D_min
  real(wp), dimension(nz) :: dz_min
  real(wp), dimension(:), allocatable :: dp_min
  logical :: is_min_z
  ! maximum velocity
  real(wp) :: u_max,u_maxp
  ! ---------------------------------------------------------------------------

  ! Determination of minimal mesh size
  ! ==================================

  ! In 2-D slices (third direction is always extruded for the moment)
  ! -------------
  ! initialize array with large values
  d3D_min=1.0e6_wp
  d2D_min=1.0e6_wp
  dz_min =1.0e6_wp
  
  ! minimal mesh size along i
  do j=1,ny
     do i=1,nx-1
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i+1,j)-xc(i,j))**2+(yc(i+1,j)-yc(i,j))**2))
     enddo
  enddo
  ! minimal mesh size along j
  do j=1,ny-1
     do i=1,nx
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i,j+1)-xc(i,j))**2+(yc(i,j+1)-yc(i,j))**2))
     enddo
  enddo
  ! minimal mesh size along first diagonal
  do j=1,ny-1
     do i=1,nx-1
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i+1,j+1)-xc(i,j))**2+(yc(i+1,j+1)-yc(i,j))**2))
     enddo
  enddo
  ! minimal mesh size along second diagonal
  do j=1,ny-1
     do i=1,nx-1
        d2D_min(i,j)=min(d2D_min(i,j),sqrt((xc(i,j+1)-xc(i+1,j))**2+(yc(i,j+1)-yc(i+1,j))**2))
     enddo
  enddo

  ! Along z (third direction)
  ! -------
  ! minimal mesh size along k
  if (.not.is_2D) then
     do k=1,nz-1
        dz_min(k)=z(k+1)-z(k)
     enddo
  endif

  ! Search smallest mesh size (and its location)
  ! --------------------------------------------
  ! location of min for a proc
  ind_min=minloc(d2D_min)
  iz_min=minloc(dz_min)

  ! minimum taking into account deltaz
  d_min=min(d2D_min(ind_min(1),ind_min(2)),dz_min(iz_min(1)))

  ! check if z has the limiting dimension
  is_min_z=.false.
  if (d_min==dz_min(iz_min(1))) is_min_z=.true.

  ! search min among MPI domains
  call MPI_ALLREDUCE(d_min,delta_min,1,MPI_DOUBLE_PRECISION,MPI_MIN,COMM_global,info)

  ! Determination of max velocity norm
  ! ==================================
  u_maxp=0.0_wp
  do k=1,nz
     do j=1,ny
        do i=1,nx
           u_max=max(u_maxp,sqrt(uu(i,j,k)**2+vv(i,j,k)**2+ww(i,j,k)**2)+c_(i,j,k))
           u_maxp=u_max
        enddo
     enddo
  enddo

  ! search max among MPI domains
  call MPI_ALLREDUCE(MPI_IN_PLACE,u_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_global,info)

  ! Compute deltat
  ! ==============
  deltat= CFL*delta_min/u_max

end subroutine timestep

!===============================================================================
subroutine local_cfl
!===============================================================================
  !> Computation of local CFL
!===============================================================================
  use mod_time  ! <- for deltat
  use mod_flow  ! <- for uu,vv,ww,c_,metrics
  implicit none
  ! ----------------------------------------------------------------------------
  integer :: i,j,k
  ! ----------------------------------------------------------------------------

  ! Compute local CFL number along i-direction
  ! ==========================================
  do k=1,nz
     do j=1,ny
        do i=1,nx
           ! calculation of max characteristic speed
           cfl_i(i,j,k)=abs((uu(i,j,k)*y_eta(i,j)-vv(i,j,k)*x_eta(i,j))*ijacob(i,j)) &
                +c_(i,j,k)*g_ksi(i,j)
           ! compute cfl_ksi
           cfl_i(i,j,k)=cfl_i(i,j,k)*deltat
        enddo
     enddo
  enddo

  ! Compute local CFL number along j-direction
  ! ==========================================
  do k=1,nz
     do j=1,ny
        do i=1,nx
           ! calculation of max characteristic speed
           cfl_j(i,j,k)=abs((vv(i,j,k)*x_ksi(i,j)-uu(i,j,k)*y_ksi(i,j))*ijacob(i,j)) &
                +c_(i,j,k)*g_eta(i,j)
           ! compute cfl_eta
           cfl_j(i,j,k)=cfl_j(i,j,k)*deltat
        enddo
     enddo
  enddo

end subroutine local_cfl

!===============================================================================
subroutine mean_local_cfl
!===============================================================================
  !> Computation of mean local CFL
!===============================================================================
  use mod_time  ! <- for deltat
  use mod_flow  ! <- for uu,vv,ww,c_,metrics
  implicit none
  ! ----------------------------------------------------------------------------
  integer :: i,j,k
  real(wp) :: nn,inn
  ! ----------------------------------------------------------------------------
  
  nn = dble(ntotal)
  inn= 1.0_wp/nn

  ! Compute local CFL number
  ! ========================
  do k=1,nz
     do j=1,ny
        do i=1,nx
           ! along i-direction
           cfl_i(i,j,k)=( (nn-1.0_wp)*cfl_i(i,j,k) + &
                (abs((uu(i,j,k)*y_eta(i,j)-vv(i,j,k)*x_eta(i,j))*ijacob(i,j)) &
                +c_(i,j,k)*g_ksi(i,j))*deltat )*inn
           ! along j-direction
           cfl_j(i,j,k)=( (nn-1.0_wp)*cfl_j(i,j,k) + &
                (abs((vv(i,j,k)*x_ksi(i,j)-uu(i,j,k)*y_ksi(i,j))*ijacob(i,j)) &
                +c_(i,j,k)*g_eta(i,j))*deltat )*inn
        enddo
     enddo
  enddo

end subroutine mean_local_cfl

!===============================================================================
subroutine local_timestep
!===============================================================================
  !> Computation of local timestep (with constant CFL and Fourier criteria)
  !> Option #1: min per direction
  !> Option #2: min of d_min and max of local characteristic speed at (i,j,k)
!===============================================================================
  use mod_time  ! <- for dt_local
  use mod_flow  ! <- for uu,vv,ww,c_,metrics
  use mod_mpi
  implicit none
  ! ---------------------------------------------------------------------------
  integer :: i,j,k
  real(wp) :: sr_i,sr_j,sr_k ! spectral radii per direction
  real(wp) :: dt_min ! minimum dt in computation
  real(wp) :: alpha ! ratio of dt_local/dt_min
  ! ---------------------------------------------------------------------------

  ! Compute local timestep along i & j directions
  ! =============================================
  do k=1,nz
     do j=1,ny
        do i=1,nx
           ! calculation of max characteristic speed (along ksi)
           sr_i= abs((uu(i,j,k)*y_eta(i,j)-vv(i,j,k)*x_eta(i,j))*ijacob(i,j)) &
                + c_(i,j,k)*g_ksi(i,j)
           ! calculation of max characteristic speed (along eta)
           sr_j= abs((vv(i,j,k)*x_ksi(i,j)-uu(i,j,k)*y_ksi(i,j))*ijacob(i,j)) &
                + c_(i,j,k)*g_eta(i,j)
           ! compute local timestep
           dt_local(i,j,k)=min(CFL/sr_i,CFL/sr_j)
        enddo
     enddo
  enddo

  ! Control how much dt_local is of dt_min
  ! ======================================

  ! Get min dt in whole computations
  call MPI_ALLREDUCE(minval(dt_local),dt_min,1,MPI_DOUBLE_PRECISION,MPI_MIN,COMM_global,info)

  do k=1,nz
     do j=1,ny
        do i=1,nx
           alpha = dt_local(i,j,k)/dt_min
           dt_local(i,j,k) = dt_min*(1.0_wp-c_dtloc) + c_dtloc*alpha*dt_min
           !uvar(i,j,k,7) = dt_local(i,j,k)
        enddo
     enddo
  enddo

  !****************
  if (is_2D) return
  !****************

  ! Compute local timestep along k-direction
  ! ========================================
  do k=1,nz
     do j=1,ny
        do i=1,nx
           ! calculation of max characteristic speed (along z)
           sr_k= (abs(ww(i,j,k))+c_(i,j,k))*idz(k)
           ! compute local timestep
           dt_local(i,j,k)=min(dt_local(i,j,k),CFL/sr_k)
        enddo
     enddo
  enddo

end subroutine local_timestep

!===============================================================================
subroutine check_max_cfl
!===============================================================================
  !> Computation of maximum CFL
!===============================================================================
  use mod_mpi
  use mod_time  ! <- for deltat
  use mod_flow  ! <- for uu,vv,ww,c_,metrics
  use warnstop
  implicit none
  ! ---------------------------------------------------------------------------
  integer :: i,j,k
  integer :: ip_max(1)
  real(wp) :: val
  real(wp) :: cflmax_i,cflmax_j,cflmax_k
  real(wp), dimension(:), allocatable :: cfl_max
  ! ---------------------------------------------------------------------------
  
  ! Compute max CFL number along i-direction
  ! ========================================
  cflmax_i=0.0_wp
  do k=1,nz
     do j=1,ny
        do i=1,nx
           !print *,i,j,sqrt((y_eta(i,j)**2+x_eta(i,j)**2)*ijacob(i,j)**2)
           ! calculation of max characteristic speed
           val=abs((uu(i,j,k)*y_eta(i,j)-vv(i,j,k)*x_eta(i,j))*ijacob(i,j)) &
                +c_(i,j,k)*g_ksi(i,j)
           ! compute cflmax_ksi
           cflmax_i=max(cflmax_i,val*deltat)
        enddo
     enddo
  enddo

  ! Gather max value on proc 0
  ! --------------------------
  allocate(cfl_max(1:nproc))

  call MPI_GATHER(cflmax_i,1,MPI_DOUBLE_PRECISION,cfl_max,1,MPI_DOUBLE_PRECISION,0,COMM_global,info)
  
  if (iproc==0) then
     ! proc which has max
     ip_max=maxloc(cfl_max)-1
     ! proc 0 print max at screen
     print 100,cfl_max(ip_max+1),nob(ip_max),ip_max
100  format(2x,'maximum CFL in i-direction=',f12.6,' in block ',i4,' (proc ',i5,')')
  endif
 
  ! Print message at screen if cfmax greater than explicit limit
  ! ------------------------------------------------------------
  if ((.not.is_irs_i).and.(cflmax_i>cfl_limit)) &
       call mpiwarn('ATTENTION! max CFL in i-direction is greater than explicit limit of RK!! Check.',0)

  ! Compute max CFL number along j-direction
  ! ========================================
  cflmax_j=0.0_wp
  do k=1,nz
     do j=1,ny
        do i=1,nx
           ! calculation of max characteristic speed
           val=abs((vv(i,j,k)*x_ksi(i,j)-uu(i,j,k)*y_ksi(i,j))*ijacob(i,j)) &
                +c_(i,j,k)*g_eta(i,j)
           ! compute cflmax_eta
           cflmax_j=max(cflmax_j,val*deltat)
        enddo
     enddo
  enddo

  ! Gather max value on proc 0
  ! --------------------------
  call MPI_GATHER(cflmax_j,1,MPI_DOUBLE_PRECISION,cfl_max,1,MPI_DOUBLE_PRECISION,0,COMM_global,info)
  
  if (iproc==0) then
     ! proc which has max
     ip_max=maxloc(cfl_max)-1
     ! proc 0 print max at screen
     print 101,cfl_max(ip_max+1),nob(ip_max),ip_max
101  format(2x,'maximum CFL in j-direction=',f12.6,' in block ',i4,' (proc ',i5,')')
  endif
 
  ! Print message at screen if cfmax greater than explicit limit
  ! ------------------------------------------------------------
  if ((.not.is_irs_j).and.(cflmax_i>cfl_limit)) &
       call mpiwarn('ATTENTION! max CFL in j-direction is greater than explicit limit of RK!! Check.',0)

  ! Compute max CFL number along k-direction
  ! ========================================
  cflmax_k=0.0_wp
  do k=1,nz
     do j=1,ny
        do i=1,nx
           cflmax_k=max(cflmax_k,(abs(ww(i,j,k))+c_(i,j,k))*deltat*idz(k))
        enddo
     enddo
  enddo

  ! Gather max value on proc 0
  ! --------------------------
  call MPI_GATHER(cflmax_k,1,MPI_DOUBLE_PRECISION,cfl_max,1,MPI_DOUBLE_PRECISION,0,COMM_global,info)

  if (iproc==0) then
     ! proc which has max
     ip_max=maxloc(cfl_max)-1
     ! proc 0 print max at screen
     print 102,cfl_max(ip_max+1),nob(ip_max),ip_max
102  format(2x,'maximum CFL in k-direction=',f12.6,' in block ',i4,' (proc ',i5,')')
  endif

  ! Print message at screen if cfmax greater than explicit limit
  ! ------------------------------------------------------------
  if ((.not.is_irs_k).and.(cflmax_k>cfl_limit)) &
       call mpiwarn('ATTENTION! max CFL in k-direction is greater than explicit limit of RK!! Check.',0)

  deallocate(cfl_max)

end subroutine check_max_cfl
