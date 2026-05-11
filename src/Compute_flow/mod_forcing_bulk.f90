!=================================================================================
module mod_forcing_bulk
!=================================================================================
  !> Module to define forcing term to enforce mass flow rate
!=================================================================================
  use mod_mpi
  use mod_constant
  use mod_flow
  use mod_time
  implicit none
  !-------------------------------------------------------------------------------
  logical  :: is_forcing_bulk
  ! Bulk quantities
  real(wp) :: rhou_bulk  
  ! Forcing terms
  real(wp) :: forc_rhou,forc_rho
  real(wp) :: rhob_TRG,rhoub_TRG,rhob_SCH,rhoub_SCH
  real(wp) :: Q_n,Q_i
  real(wp), private :: alpha_f,beta_f
  !-------------------------------------------------------------------------------
  ! Inlet surface (section)
  real(wp), private :: Surf_in
  ! Flow volume (for periodic hill flow 04/03/21)
  real(wp), private :: Vol
  ! integration elements for inlet
  real(wp), dimension(:), allocatable, private :: dyi,dzi 
  ! dimensions of inlet section
  real(wp), private :: Lx,Ly,Lz
  ! dy for wall derivative
  real(wp), private :: idyw,in_av
  
contains
  
  !===============================================================================
  subroutine init_forcing_bulk
  !===============================================================================
    !> Initializations for forcing mass flow rate
    !> for channel flow and periodic hill flow
  !===============================================================================
    use mod_bc_periodicity ! <~ needed for Lxp  TO BE CHANGED
    use warnstop           ! for mpistop
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: j,k,nd_j,nf_j
    real(wp) :: ymi,yma
    ! ----------------------------------------------------------------------------
    integer :: i
    real(wp) rou
    
    ! Local integration elements at inlet (to compute bulk quantities)
    ! ==========================
    if (allocated(dyi)) deallocate(dyi)
    allocate(dyi(ny))
    nd_j=1
    nf_j=ny

    if (is_curv) then
       if (coord(2)==0) then
          dyi(1)=(yc(1,2)-yc(1,1))*0.5_wp
          nd_j=2
       endif
       if (coord(2)==ndomy-1) then
          dyi(ny)=(yc(1,ny)-yc(1,ny-1))*0.5_wp
          nf_j=ny-1
       endif
       do j=nd_j,nf_j
          dyi(j)=(yc(1,j+1)-yc(1,j-1))*0.5_wp
       enddo
    else
       if (coord(2)==0) then
          dyi(1)=(y(2)-y(1))*0.5_wp
          nd_j=2
       endif
       if (coord(2)==ndomy-1) then
          dyi(ny)=(y(ny)-y(ny-1))*0.5_wp
          nf_j=ny-1
       endif
       do j=nd_j,nf_j
          dyi(j)=(y(j+1)-y(j-1))*0.5_wp
       enddo
    endif

    if (allocated(dzi)) deallocate(dzi)
    allocate(dzi(nz))
    dzi=deltaz

    ! Dimensions of inlet section
    ! ===========================
    ! along x
    Lx=abs(Lxp)
    ! along y
    if (is_curv) then
       ymi=minval(yc(1,1:ny),1)
       yma=maxval(yc(1,1:ny),1)
       call MPI_ALLREDUCE(MPI_IN_PLACE,ymi,1,MPI_DOUBLE_PRECISION,MPI_MIN,COMM_global,info)
       call MPI_ALLREDUCE(MPI_IN_PLACE,yma,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_global,info)
       Ly=yma-ymi
    else
       Ly=ymax-ymin
    endif
    ! along z
    if (is_2D) then
       Lz=1.0_wp
    else
       !Lz=zmax-zmin
       !if (is_periodic(5)) Lz=Lz+deltaz
       Lz=ngz*deltaz
    endif

    if (is_curv) then 
       if (iproc==0) then 
          print *,'Lx forcing',Lx,9.0_wp*L_ref
          print *,'Ly forcing',Ly,2.035*L_ref
          print *,'Lz forcing',Lz,ngz*deltaz
       endif
    else
       if (iproc==0) then 
          print *,'Lx forcing',Lx
          print *,'Ly forcing',Ly,2.0_wp*L_ref
          print *,'Lz forcing',Lz,ngz*deltaz
       endif
    endif

    ! Fluid volume
    ! ============
    if (PHILL) then
       Vol=25.403009038579210*Lz*hc**2 ! specific to periodic hill flow case
    else
       Vol=Lx*Ly*Lz
    end if

    ! Inlet section
    ! =============
    Surf_in=Ly*Lz

    if (is_2D) then
       rhou_bulk=rho_ref*u_ref/2.
       rhob_TRG =rho_ref      ! This is the target bulk density
       rhoub_TRG=rhou_bulk/2. ! This is the target bulk momentum
    else
       rhou_bulk=rho_ref*u_ref
       rhob_TRG =rho_ref     ! This is the target bulk density
       rhoub_TRG=rhou_bulk   ! This is the target bulk momentum
    endif

    ! Init forcing
    ! ============
    ! initial forcing term
    forc_rhou=0.0_wp
    ! initial mass flow rate
    Q_i=rhou_bulk*Surf_in
    if (iproc.eq.0) print *,'Q_i,rhou_bulk',Q_i,rhou_bulk

    ! Compute dy for wall derivative
    ! ==============================
    in_av=1.0/dble(ngx*ngz)
    if (iproc==0) then
       if (is_curv) then
          idyw=in_av/abs(yc(1,2)-yc(1,1))
       else
          idyw=in_av/abs(y(2)-y(1))
       endif
    endif
    call MPI_BCAST(idyw,1,MPI_DOUBLE_PRECISION,0,COMM_global,info)

    ! Init forcing terms
    ! ==================
    Q_n=Q_i
    ! coefficients for updating the forcing term
    alpha_f= 2.0_wp/deltat/Surf_in
    beta_f =-0.2_wp/deltat/Surf_in

    ! Computation of <rhou>_bulk
    ! ==========================
    rou = 0.0_wp
    do k=1,nz
       do j=1,ny
          do i=1,nx
             rou=rou+uu(i,j,k)*dyi(j)*dzi(k)
          enddo
       enddo
    enddo
    call MPI_ALLREDUCE(MPI_IN_PLACE,rou,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
    rhou_bulk=rou/(Ly*ngx*Lz)
    if (iproc.eq.0) print *,'int u_bulk',rhou_bulk

    rou = 0.0_wp
    do k=1,nz
       do j=1,ny
          do i=1,nx
             rou=rou+rhou_n(i,j,k)*dyi(j)*dzi(k)
          enddo
       enddo
    enddo
    call MPI_ALLREDUCE(MPI_IN_PLACE,rou,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
    rhou_bulk=rou/(Ly*ngx*Lz)
    if (iproc.eq.0) print *,'int rhou_bulk',rhou_bulk

    ! Need mean temporal field for periodic hill
    ! ==========================================
    if (PHILL) then
       call mpistop('is_mean0 mode not supported anymore?',0)
       is_mean0=.true.
    endif

    ! Initialization of the forcing term ! TO BE CHANGED
    ! ==================================
    forc_rhou=utau**2/hc
    if (is_2D) forc_rhou=-1.5*mu_ref*u_ref/hc**2

    if (iproc.eq.0) then
!!$       open(unit=98, file='convqp.dat', form='formatted', status='unknown' &
!!$            , position='append' )

       if (idepart==1) then
          open(98,file='convqp.dat',form='formatted',status='replace')
          rewind(98)
       else
          open(98,file='convqp.dat',form='formatted',position='append')
       endif
       !open(98, file='convqp.dat', form='formatted', status='replace')
       !close(98)
       write(*,*) 'Initial forcing:', forc_rhou
       write(*,*) 'Initialisation OK'
    endif
    
  end subroutine init_forcing_bulk

  !===============================================================================
  subroutine forcing_rhou
  !===============================================================================
    !> Compute forcing term for plane channel flow
    !===============================================================================
    use mod_time
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,k
    real(wp) :: Q_np1,gn,Q_in
    ! compute dudy
    real(wp) :: Uav3_jmin,Uav2_jmin,Uavg3_jmin,Uavg2_jmin
    real(wp) :: Uav3_jmax,Uav2_jmax,Uavg3_jmax,Uavg2_jmax
    real(wp) :: dudy,dudy_jmin,dudy_jmax,dudym
    ! ----------------------------------------------------------------------------

    if (is_wall_model) then
       
       ! Compute average of dudy on lower wall (jmin or j=1)
       ! =====================================
       dudym=0.0_wp
       if (is_bc_wall(2,1)) then
          do i=1,nx
             do k=1,nz
                dudym=dudym+rho(i,1,k)/visc(i,1,k)*utau_jmin(i,k)**2
             enddo
          enddo
       endif
       ! compute global (spatial) average
       call MPI_ALLREDUCE(MPI_IN_PLACE,dudym,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       ! global dudy from jmin
       dudy_jmin=dudym*in_av

       call MPI_BARRIER(COMM_global,info)

       ! Compute average of dudy on upper wall (jmax or j=ny)
       ! ====================================
       dudym=0.0_wp
       if (is_bc_wall(2,2)) then
          do i=1,nx
             do k=1,nz
                dudym=dudym+rho(i,ny,k)/visc(i,ny,k)*utau_jmax(i,k)**2
             enddo
          enddo
       endif
       ! compute global (spatial) average
       call MPI_ALLREDUCE(MPI_IN_PLACE,dudym,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       ! global dudy from jmax
       dudy_jmax=dudym*in_av

       ! Average on upper and lower walls
       ! ================================
       dudy=0.5_wp*(dudy_jmin+dudy_jmax)

    else
       
       ! Compute dudy on lower wall (jmin or j=1)
       ! ==========================
       ! compute local (spatial) mean for j=2 and 3
       Uav2_jmin=0.0_wp
       Uav3_jmin=0.0_wp
       if (coord(2)==0) then
          do i=1,nx
             do k=1,nz
                Uav2_jmin=Uav2_jmin+uu(i,2,k)
             enddo
          enddo
          do i=1,nx
             do k=1,nz
                Uav3_jmin=Uav3_jmin+uu(i,3,k)
             enddo
          enddo
       endif
       ! compute global (spatial) mean for j=2 and 3
       call MPI_ALLREDUCE(MPI_IN_PLACE,Uav2_jmin,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       call MPI_ALLREDUCE(MPI_IN_PLACE,Uav3_jmin,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       ! compute global dudy_jmin
       dudy_jmin=(2.0_wp*Uav2_jmin-0.5_wp*Uav3_jmin)*idyw       
       !print *,'lower',Uav2_jmin,Uav3_jmin,idyw

       call MPI_BARRIER(COMM_global,info)

       ! Compute dudy on upper wall (jmax or j=ny)
       ! ==========================
       ! compute local (spatial) mean for j=ny-1 and ny-2
       Uav2_jmax=0.0_wp
       Uav3_jmax=0.0_wp
       if (coord(2)==ndomy-1) then
          do i=1,nx
             do k=1,nz
                Uav2_jmax=Uav2_jmax+uu(i,ny-1,k)
             enddo
          enddo
          do i=1,nx
             do k=1,nz
                Uav3_jmax=Uav3_jmax+uu(i,ny-2,k)
             enddo
          enddo
       endif
       ! compute global (spatial) mean for j=n-1 and ny-1
       call MPI_ALLREDUCE(MPI_IN_PLACE,Uav2_jmax,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       call MPI_ALLREDUCE(MPI_IN_PLACE,Uav3_jmax,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       ! compute global dudy_jmax
       dudy_jmax=(-2.0_wp*Uav2_jmax+0.5_wp*Uav3_jmax)*idyw
       !print *,'upper',Uav2_jmax,Uav3_jmax,idyw

       ! Average dudy on upper and lower walls
       ! =====================================
       dudy=dudy_jmin-dudy_jmax
       !print *,'dudy',dudy,dudy_jmin,dudy_jmax
    endif

    ! Update mass flow rate at new iteration
    ! ======================================
    gn=Ly*Lz*forc_rhou + Lz*mu_ref*dudy
    !print *,'gn',gn,iproc

    Q_np1=Q_n-deltat*gn
    !print *,'Q_np1',Q_np1,Q_n

    ! Update forcing term (target is Q_i)
    ! ===================
    forc_rhou=forc_rhou+alpha_f*(Q_np1-Q_i)+beta_f*(Q_n-Q_i)
    !print *,'forc_rhou',forc_rhou

    ! Mass-flow-rate target
    ! =====================
    Q_in=rhou_bulk*Ly*Lz ! initial value Q_i to be corrected by actual mass flow rate
    
    ! Check at screen
    ! ===============
    if ((iproc==0).and.(mod(ntime,nprint)==0).and.(irk==nrk)) then
       !write(6,*) 'Q_np1,Q_n,Q_i,dudy,gn',Q_np1,Q_n,Q_i,dudy,gn
       write(6,*) 'Q/Qi=',Q_n,Q_n/Q_i,forc_rhou
       write(6,*) 'Q/Qinit=',rhou_bulk*Ly*Lz,Q_n/(rhou_bulk*Ly*Lz),Q_n/Q_in
    endif

    ! Apply relaxation term for the new mass flow rate
    ! ================================================
    Q_n=Q_np1+0.001*(Q_in-Q_i)
    !Q_n=Q_np1+0.01*(Q_in-Q_i)

  end subroutine forcing_rhou
  
  !===============================================================================
  subroutine forcing_rho
  !===============================================================================
    !> Normalize bulk density
    !> (useful to avoid a drift of density in supersonic cases)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: ro
    ! ----------------------------------------------------------------------------

    ! Computation of <rho> bulk
    ! =========================
    ! volume integration
    ro=0.0_wp
    do k=1,nz
       do j=1,ny
          do i=1,nx
             ro=ro+rho_n(i,j,k)*dyi(j)*dzi(k)
          enddo
       enddo
    enddo
    ! summation for all processes
    call MPI_ALLREDUCE(MPI_IN_PLACE,ro,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
    ! actual rho_bulk
    rhob_SCH  = ro/(Ly*ngx*Lz)

    ! Weighting term to correct rho
    ! =============================
    forc_rho = rhob_TRG/rhob_SCH

    ! Update conservative variables with density correction
    ! =====================================================
    rho_n  = rho_n *forc_rho
    rhou_n = rhou_n*forc_rho
    rhov_n = rhov_n*forc_rho
    rhow_n = rhow_n*forc_rho
    rhoe_n = rhoe_n*forc_rho

  end subroutine forcing_rho

  !===============================================================================
  subroutine check_forcing
  !===============================================================================
    !> Check of the forcing term
  !===============================================================================
    use mod_eos
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: rhoavg_w,muavg_w,mududy_w,c_w,rou
    real(wp) :: utau_mean,utau_meang
    real(wp), dimension(3) :: moyloc,moytot
    ! ----------------------------------------------------------------------------
    
    ! Computation of averaged friction Reynolds number
    ! ================================================
    moyloc = 0.0_wp
    moytot = 0.0_wp
    
    ! Computation of wall quantities
    ! ==============================
    if (coord(2)==0) then
       j=1
       do k=1,nz
          do i=1,nx
             moyloc(1)= moyloc(1)+visc(i,j,k)*duy(i,j,k)
             moyloc(2)= moyloc(2)+rho_n(i,j,k)
             moyloc(3)= moyloc(3)+visc(i,j,k)
          enddo
       enddo
    endif
    if (coord(2)==ndomy-1) then
       j=ny
       do k=1,nz
          do i=1,nx
             moyloc(1)= moyloc(1)-visc(i,j,k)*duy(i,j,k)
             moyloc(2)= moyloc(2)+rho_n(i,j,k)
             moyloc(3)= moyloc(3)+visc(i,j,k)
          enddo
       enddo
    endif

    call MPI_ALLREDUCE(moyloc,moytot,3,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)

    mududy_w= 0.5_wp*moytot(1)/(ngx*ngz)
    rhoavg_w= 0.5_wp*moytot(2)/(ngx*ngz)
    muavg_w = 0.5_wp*moytot(3)/(ngx*ngz)

    ! Computation of <rhou>_bulk
    ! ==========================
    rou = 0.0_wp
    do k=1,nz
       do j=1,ny
          do i=1,nx
             rou=rou+rhou_n(i,j,k)*dyi(j)*dzi(k)
          enddo
       enddo
    enddo
    call MPI_ALLREDUCE(MPI_IN_PLACE,rou,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
    rhoub_SCH=rou/(Ly*ngx*Lz)
    rhou_bulk=rhoub_SCH

    if (is_wall_model) then
       utau_mean = 0.0_wp; utau_meang=0.0_wp
       if (is_bc_wall(2,1)) utau_mean = utau_mean + SUM(utau_jmin(1:nx,1:nz))
       if (is_bc_wall(2,2)) utau_mean = utau_mean + SUM(utau_jmax(1:nx,1:nz))
       call MPI_ALLREDUCE(utau_mean,utau_meang,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       utau_meang = utau_meang/2/ngx/ngz
    endif

    if (iproc.eq.0) then

       c_w = sqrt(c2calc_tro(T_wall,rhoavg_w))

       if (is_wall_model) then
          utau = utau_meang
       else
          utau = sqrt(mududy_w/rhoavg_w)
       endif

!!$       open(unit=98, file='convqp.dat', form='formatted', status='unknown' &
!!$            , position='append' )

       write(98,'(I7,1X,9(g0,2X))')  ntotal, tstar & ! 1,2
            ,  utau*hc*rhoavg_w/muavg_w   & ! 3
            ,  rhob_SCH/rhob_TRG          & ! 4
            , rhoavg_w / rhob_TRG         & ! 5
            , rhoub_SCH/rhoub_TRG         & ! 6
            , Mach*c_w*rho_bulk/rhoub_TRG & ! 7
            , rhoub_SCH/rhob_TRG/c_w      & ! 8
            , -forc_rhou                  & ! 9
            , rhoub_SCH*hc/muavg_w          ! 10
       !close(98)
    endif

    !if (isnan(sum(rho))) call mpistop('NaN in density!! Abort', 1)

  end subroutine check_forcing

end module mod_forcing_bulk
