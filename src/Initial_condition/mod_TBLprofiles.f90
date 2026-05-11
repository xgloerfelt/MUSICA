!==============================================================================
module mod_TBLprofiles
!==============================================================================
  !> author: XG
  !> date: November 2024
  !> Scaling of turbulent compressible boundary layer profiles
  !> adapted from python script of Hasan & Pecnik
  !> [Hasan, Larsson, Pirozzoli & Pecnik, AIAA J. 62(2), 2024]
!==============================================================================
  use mod_eos
  use mod_tranprop
  implicit none
  ! ---------------------------------------------------------------------------
  integer :: ny_
  real(wp) :: theta_del,H12
  real(wp), dimension(:), allocatable :: y_del,u_ue,T_Te,v_ve,r_re
  ! ---------------------------------------------------------------------------
  integer, private :: nye
  real(wp), private :: Apl,sPr,kappa
  real(wp), private :: uinf,rinf,muinf
  real(wp), private :: Tr_Tw,Tw_Tr,Tinf_Tw
  real(wp), private :: cf,ch,MTau
  real(wp), private :: d1_del ! to compute wall-normal velocity component
  real(wp), dimension(:), allocatable, private :: y_ye,ypl,yst,upl,ust
  real(wp), dimension(:), allocatable, private :: T_Tw,r_rw,mu_muw
  ! ---------------------------------------------------------------------------

contains

  !==============================================================================
  subroutine compute_TBLprofiles(ReTheta,Minf)
  !==============================================================================
    !> Velocity and temperature profiles for compressible turbulent boundary layer
  !==============================================================================
    use mod_mpi ! <- for file saving
    implicit none
    ! ---------------------------------------------------------------------------
    real(wp), intent(in) :: ReTheta,Minf
    ! ---------------------------------------------------------------------------
    integer :: j,niter
    real(wp) :: stretch,H,tanhyp,xi,err,tol
    real(wp) :: ReTauOld,y,dy,ry
    ! recovery state
    real(wp) :: r,Tr,Tr_Tinf
    ! viscosity
    real(wp) :: S
    ! ---------------------------------------------------------------------------

    ! Reference values
    ! ================
    ! Reynolds number based on momentum thickness: INPUT
    
    ! Mach number: INPUT

    ! Dimensional freestream and wall temperatures
    ! T_ref and T_wall defined in mod_constant
    
    ! Freestream to wall temperature ratio
    Tinf_Tw=T_ref/T_wall
    ! Nondimensional freestream density
    rinf=1.0_wp/Tinf_Tw
    ! Nondimensional freestream dynamic viscosity
    S=110.56/T_wall
    muinf=Tinf_Tw**(1.5_wp)*(1.0_wp+S)/(Tinf_Tw+S)
   
    ! Ratios with recovery temperature
    ! ================================
    ! recovery factor
    r=Pr**ONE_THIRD
    ! nondimensional recovery temperature
    Tr_Tinf=1.0_wp+0.5_wp*r*gam1*Minf**2
    ! freestream to wall temperature ratio
    Tinf_Tw=T_ref/T_wall
    ! recovery to wall temperature ratio
    Tr_Tw=Tr_Tinf*Tinf_Tw
    ! wall to recovery temperature ratio
    Tw_Tr=1/Tr_Tw
    
    ! Define constants
    ! ================
    ! sPr number, see Zhang et al. JFM, 2014
    sPr= 0.8_wp
    ! Karman constant
    kappa= 0.41_wp
    ! Van Driest damping constant
    Apl= 17.0_wp

    ! Define grid points y_ye (from 0 to 1)
    ! =======================
    ! number
    nye=1000
    ! allocate grid
    allocate(y_ye(nye))
    ! stretching
    stretch=4.0_wp
    ! y/y_e = 1
    H=1.0_wp
    ! half hyperbolic tangent
    tanhyp=0.5_wp
    ! grid
    do j=1,nye
       xi=tanhyp*dble(j-1)/dble(nye-1)-0.5_wp
       y_ye(j)=0.5_wp/tanhyp*H*(1.0_wp+tanh(stretch*xi)/tanh(0.5_wp*stretch))
    enddo
    
    ! Allocate profiles
    ! =================
    ! Ordinates in wall units: y^+ & y^*
    allocate(ypl(nye),yst(nye))
    ! Velocity profiles in wall units: u^+ & u^*
    allocate(upl(nye),ust(nye))
    ! Profiles for nondimensional thermodynamic variables
    allocate(T_Tw(nye),r_rw(nye),mu_muw(nye))

    ! Solve for velocity and temperature profiles
    ! ===========================================
    
    ! set initial values for ReTau, MTau and upl
    ! ------------------------------------------
    Re_tau=500.0_wp
    MTau =0.1_wp
    upl  =0.01_wp
    uinf =upl(nye)/0.99

    niter=0
    err=1.0e10_wp
    tol=1.0e-4_wp
    
    ! computation loop (Newton ??)
    do while ((err>tol).and.(niter<10000))

       ReTauOld=Re_tau

       call thermo_TBL(upl/uinf)              
       call meanVelocity(ReTheta)
       call calcParameters(ReTheta,Minf)

       err=abs(ReTauOld-Re_tau)
       niter=niter+1

    enddo

    ! Form profile with external region
    ! =================================
    
    ! extended dimension
    ny_=nye+100
    allocate(y_del(ny_),u_ue(ny_),T_Te(ny_))
    allocate(v_ve(ny_),r_re(ny_))

    ! extend ordinate values
    ry=1.1_wp
    dy=y_ye(nye)-y_ye(nye-1)
    y_del(1:nye)=y_ye
    do j=nye+1,ny_
       dy=ry*dy
       y_del(j)=y_del(j-1)+dy
    enddo

    ! extend profiles
    u_ue=1.0_wp
    u_ue(1:nye)=upl/upl(nye)

    !print *,T_Tw(1)/T_Tw(nye),T_wall/T_ref

    T_Te=1.0_wp
    T_Te(1:nye)=T_Tw/T_Tw(nye)

    !print *,T_Te(1)*T_ref,T_wall

    r_re=1.0_wp
    r_re(1:nye)=r_rw/r_rw(nye)

    ! Compute wall-normal velocity with the method of Wei, Li & Wang (JFM 2023)
    ! --------------------------------------------------------------

    ! nondimensional displacement thickness and shape factor
    !print *,theta_del
    !theta_del=trap_int(ny_,y_del,r_re*upl/uinf*(1.0_wp-u_ue))
    !print *,theta_del
    d1_del=trap_int(ny_,y_del,1.0_wp-r_re*u_ue)
    H12=d1_del/theta_del

    ! reconstruct rhov from rhou=rho*u
    do j=1,ny_
       v_ve(j)=trap_int(j,y_del(1:j),r_re(1:j)*u_ue(1:j))
    enddo
    v_ve=(v_ve-y_del*r_re*u_ue)/d1_del
    v_ve=v_ve/v_ve(ny_)/r_re

    ! Save profiles
    ! -------------
    if (iproc.eq.0) then
       open(13, file='tbl_sol.dat', form='formatted', status='replace')
       !write(13,'(A)') 'VARIABLES = "`yd" "`u_u_e" "T_Te" "v_ve"'
       do j=1,nye
          write(13,'(4(f15.10,1x))') y_del(j),u_ue(j),T_Te(j),v_ve(j)
       enddo
       close(13)
    endif
    
    ! Free memory
    ! ===========
    deallocate(y_ye,ypl,yst,upl,ust)
    deallocate(T_Tw,r_rw,mu_muw,r_re)
  
  end subroutine compute_TBLprofiles
  
  !==============================================================================
  subroutine meanVelocity(ReTheta)
  !==============================================================================
    !> Compute mean velocity profiles in wall & semi-local coordinates
    !> TBL scaling of Hasan,Pecnik,Larsson,Pirozzoli (2024)
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    real(wp), intent(in) :: ReTheta
    ! ---------------------------------------------------------------------------
    integer :: j
    real(wp) :: z1,Piw
    real(wp), dimension(nye) :: ReTauSt,dWake
    real(wp), dimension(nye) :: D,mut
    ! ---------------------------------------------------------------------------
    
    ! Semi-local Reynolds number and scaled wall distances
    ! ----------------------------------------------------
    ReTauSt=Re_tau*sqrt(r_rw)/mu_muw
    ypl= y_ye*Re_tau
    yst= y_ye*ReTauSt

    ! Eddy viscosity model
    ! --------------------
    ! van Driest damping
    D=(1.0_wp-exp(-yst/(Apl+19.3_wp*MTau)))**2
    ! damped eddy viscosity
    mut=kappa*mu_muw*yst*D

    ! Include Wake function
    ! ---------------------
    ! wake parameter
    z1 =ReTheta/425.0_wp-1.0_wp
    Piw=0.69_wp*(1.0_wp-exp(-0.243_wp*z1**0.5 - 0.150_wp*z1))
    
    ! derivative of Coles' model [-> used by Hasan]
    ! deriv: Piw/kappa*(1-cos(pi*y_ye))
    !dWake=Piw/kappa*pi*sin(pi*y_ye)

    ! derivative of Lewkowicz (1982) law [-> modif by XG]
    ! that ensures that dU/dy=0 at delta
    ! deriv: Piw/kappa*(2*y_ye**2*(3-2*y_ye)-1/Piw*y_ye**2*(1-y_ye)*(1-2*y_ye))
    dWake=Piw/kappa*( 12.0_wp*y_ye*(1.0_wp-y_ye) &
                    -y_ye*(2.0_wp-9.0_wp*y_ye+8.0_wp*y_ye**2)/Piw )

    ! Velocity profile in wall units
    ! ------------------------------
    !upl= cumtrapz(ypl,1./(mu_muw+mut)+1./Re_tau/sqrt(r_rw)*dWake)
    do j=1,nye
       upl(j)=trap_int(j,ypl(1:j), 1.0_wp/(mu_muw(1:j)+mut(1:j)) &
                                  +1.0_wp/Re_tau/sqrt(r_rw(1:j))*dWake(1:j))
    enddo
    
    ! Calculate u^+_inf
    ! -----------------
    uinf=upl(nye)/0.99_wp
    
  end subroutine meanVelocity
  
  !==============================================================================
  subroutine calcParameters(ReTheta,Minf)
  !==============================================================================
    !> compute TBL parameters
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    real(wp), intent(in) :: ReTheta,Minf
    ! ---------------------------------------------------------------------------
    
    ! Friction coefficient
    ! --------------------
    cf= 2.0_wp/(rinf*uinf**2)
    
    ! heat coefficient
    ! ----------------
    if (Tw_Tr.ne.1) then
       ch= 0.5_wp*cf*sPr/Pr
    else
       ! set ch to 0 for adiabatic boundary layer
       ch= 0.0_wp
    endif

    ! Integrate momentum thickness
    ! ----------------------------
    theta_del=trap_int(nye,y_ye,r_rw/rinf*upl/uinf*(1.0_wp-upl/uinf))

    ! Friction Reynolds and Mach numbers
    ! ----------------------------------
    Re_tau= ReTheta/(rinf*uinf*theta_del/muinf)
    MTau = Minf*sqrt(0.5_wp*cf)

  end subroutine calcParameters
    
  !==============================================================================
  subroutine thermo_TBL(u_uinf)
  !==============================================================================
    !> subroutine thermo for compressible TBL
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    real(wp), dimension(nye), intent(in) :: u_uinf
    ! ---------------------------------------------------------------------------
    ! viscosity
    real(wp) :: S
    ! ---------------------------------------------------------------------------

    ! Nondimensional temperature profile
    ! ----------------------------------
    ! [extended Crocco-Busemann, see Zhang et al., JFM2014]
    T_Tw= 1.0_wp+(Tr_Tw-1.0_wp)*u_uinf*((1.0_wp-sPr)*u_uinf+sPr)+(Tinf_Tw-Tr_Tw)*u_uinf**2

    ! Nondimensional density profile
    ! ------------------------------
    ! PFG EOS only
    r_rw=1./T_Tw

    ! Nondimensional dynamic viscosity profile
    ! ----------------------------------------
    !if (viscLaw=='Sutherland') then
       S=110.56/T_wall
       mu_muw=T_Tw**(1.5_wp)*(1.0_wp+S)/(T_Tw+S)
    !elseif (viscLaw=='PowerLaw') then
    !   mu_muw = T_Tw.**0.75
    !else
    !   disp(['Viscosity law ' viscLaw ' not available'])
    !endif

     end subroutine thermo_TBL

  !==============================================================================
  function trap_int(ni,x,f)
  !==============================================================================
    !> function integration with trapezoidal rule
  !==============================================================================  
    implicit none
    ! ---------------------------------------------------------------------------
    integer, intent(in) :: ni
    real(wp), dimension(ni), intent(in) :: x,f
    real(wp) :: trap_int ! OUTPUT value
    ! ---------------------------------------------------------------------------
    integer :: i
    ! ---------------------------------------------------------------------------

    ! trapezoidal rule
    ! ----------------
    trap_int=0.0_wp
    do i=1,ni-1
       trap_int=trap_int + (f(i+1)+f(i))*(x(i+1)-x(i))*0.5_wp
    enddo
    
  end function trap_int

end module mod_TBLprofiles
