!===============================================================================
submodule (mod_init_flow) smod_init_flow_cases
  !===============================================================================
  !> author: XG
  !> date: November 2024
  !> Submodule to initialize flow: cases 
  !=============================================================================== 

contains

  !===============================================================================
  module subroutine init_tgv
  !===============================================================================
    !> Initialization for Taylor-Green Vortex (TGV)
  !===============================================================================
    use mod_eos
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j,k
    ! ---------------------------------------------------------------------------
    
    ! Incompressible TGV field
    do k=1,nz
       do j=1,ny
          do i=1,nx
             uu(i,j,k) =  u_ref*sin(xc(i,j))*cos(yc(i,j))*cos(z(k))
             vv(i,j,k) = -u_ref*cos(xc(i,j))*sin(yc(i,j))*cos(z(k))
             ww(i,j,k) = 0.0_wp
             prs(i,j,k)= p_ref + rho_ref*u_ref**2/16.0_wp*(cos(2.0_wp*z(k))+ 2.0_wp) &
                  *(cos(2.0_wp*xc(i,j))+cos(2.0_wp*yc(i,j)))

             Tmp(i,j,k)= prs(i,j,k)/p_ref*T_ref
             rho(i,j,k)= rocalc_pt(prs(i,j,k),Tmp(i,j,k),Tmp(i,j,k))
          enddo
       enddo
    enddo

  end subroutine init_tgv
  
  !===============================================================================
  module subroutine init_vel_chan
  !===============================================================================
    !> Initialization of velocity field in plane channel flow
  !===============================================================================
!!    use mod_RFM
    use mod_database
    use mod_interp1   ! <- module for 1D interpolation [Mathematics]
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: yy,eps,epsilon1,pis2
    real(wp), dimension(:), allocatable :: um1
    ! ----------------------------------------------------------------------------

    ! ~> ref velocity is u_ref=U_bulk
    ! ~> ref length is channel half-width: L_ref=hc

    !!print *,'is_RFM',is_RFM
    
!!$    ! Profil de Poiseuille
!!$    ! --------------------
!!$    allocate(um1(ny))
!!$    do j=1,ny
!!$       yy=y(j)/hc
!!$       um1(j)=1.0_wp-yy**2
!!$    enddo
!!$    
!!$    ! Actualisation des composantes de vitesse moyennes
!!$    ! -------------------------------------------------
!!$    uu = 0.0_wp
!!$    vv = 0.0_wp
!!$    ww = 0.0_wp
!!$    epsilon1 = 0.2_wp
!!$    !epsilon1 = 0.0_wp
!!$    !call random_seed()
!!$    do k=1,nz
!!$       do j=1,ny
!!$          do i=1,nx
!!$             call random_number(eps)
!!$             eps = epsilon1*2.0_wp*(eps-0.5_wp)
!!$             uu(i,j,k) = um1(j)*(1.0_wp+eps)*1.5_wp*U_bulk
!!$             vv(i,j,k) = uu(i,j,k)*eps
!!$             ww(i,j,k) = uu(i,j,k)*eps
!!$          enddo
!!$       enddo
!!$    enddo
     
!!$    if (is_RFM) then
    
       ! Read Reynolds stresses
       ! ----------------------
!!       call read_database(base_FST,Re_prof_FST)
       deallocate(uu_db,vv_db,ww_db,uv_db,uw_db,vw_db)

       ! Define mean field (for mean flow convection or field initialization)
       ! -----------------
  !!     if (is_field) then
          allocate(um1(ny))
          call interp1(y(1:ny)/hc,um1,ny,y_db,um_db,ny_db,'linear')
          do k=1,nz
             do j=1,ny
                do i=1,nx
                   uu(i,j,k)=u_ref*um1(j)
                enddo
             enddo
          enddo
          deallocate(um1,um_db,y_db)
  !!     else
          uu = 0.0_wp
          deallocate(um_db,y_db)
  !!     endif

!!$    else
!!$       ! Poiseuille profile (between -hc and hc)
!!$       ! ==================
!!$       allocate(um1(ngy))
!!$       if (is_2D) then
!!$          pis2=0.5*acos(-1.)
!!$          do j=1,ngy
!!$             if (is_curv) then
!!$                yy=ygc(10,j)/L_ref
!!$             else
!!$                yy=yg(j)/L_ref
!!$             endif
!!$             um1(j)=(cos(pis2*yy))**2/1.5
!!$          enddo
!!$       else
!!$          do j=1,ngy
!!$             yy=yg(j)/L_ref
!!$             um1(j)=1.0_wp-yy**2
!!$          enddo
!!$       endif
!!$
!!$       ! Initialization of velocity components
!!$       ! =====================================
!!$       epsilon1=0.2_wp
!!$       !epsilon1=0.0_wp
!!$       if (is_2D) epsilon1=0.0_wp
!!$       !call random_seed()
!!$   !    do k=1,nz
!!$   !       do j=1,ny
!!$   !          do i=1,nx
!!$   !             call random_number(eps)
!!$   !             eps = epsilon1*2.0_wp*(eps-0.5_wp)
!!$   !             uu(i,j,k)= um1(j+coord(2)*ny)*(1.0_wp+eps)*1.5_wp*u_ref
!!$   !             vv(i,j,k)= uu(i,j,k)*eps
!!$   !             ww(i,j,k)= uu(i,j,k)*eps
!!$   !          enddo
!!$   !       enddo
!!$   !    enddo
!!$
!!$       ! Power law for turbulent velocity profile: n=7
!!$       ! =============================================
!!$       do k=1,nz
!!$          do j=1,ny
!!$             do i=1,nx
!!$
!!$                if (yc(i,j).lt.0.0_wp) then
!!$                   uu(i,j,k)= 8.0_wp/7.0_wp*u_ref*(1.0_wp+yc(i,j)/L_ref)**(1.0_wp/7.0_wp)
!!$                else
!!$                   uu(i,j,k)= 8.0_wp/7.0_wp*u_ref*(1.0_wp-yc(i,j)/L_ref)**(1.0_wp/7.0_wp)
!!$                endif
!!$
!!$                call random_number(eps)
!!$                eps = epsilon1*2.0_wp*(eps-0.5_wp)
!!$                uu(i,j,k)= um1(j+coord(2)*ny)*(1.0_wp+eps)*1.5_wp*u_ref
!!$                vv(i,j,k)= uu(i,j,k)*eps
!!$                ww(i,j,k)= uu(i,j,k)*eps
!!$             enddo
!!$          enddo
!!$       enddo
!!$
!!$    endif

  end subroutine init_vel_chan

  !===============================================================================
  module subroutine init_vel_cyl
  !===============================================================================
    !> Initialization of velocity field in cylinder flow
  !===============================================================================
    use mod_block
    use mod_bc_periodicity ! <~ needed for Lzp  TO BE CHANGED
    use warnstop
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k,k_bl
    real(wp) :: radius,aa,rr
    complex(wp), parameter :: ii=(0.0_wp,1.0_wp)
    complex(wp) :: z_c
    complex(wp), dimension(ngx,ngy) :: w_c
    ! ----------------------------------------------------------------------------
    real(wp) :: r,theta,eps
    ! ----------------------------------------------------------------------------
    ! Definition of laminar boundary layer
    real(wp), dimension(:), allocatable :: u_b
    real(wp) :: delta

    if ((nbloc==12).or.(nbloc==6)) then

       ! Lzp=zg(ngz)-zg(1)+deltaz
       Lzp=zmax-zmin+deltaz
       !print *,'Lzp',Lzp/L_ref
       
       ! Damp velocity near the cylinder wall using the AS1 smoothing function
       ! =====================================================================
       ! (to avoid violation of no-slip condition)
       uu=u_ref
       vv=0.0_wp
       ww=0.0_wp
       eps=0.1_wp

       uu=u_ref*cos(pi/4.)
       vv=u_ref*sin(pi/4.)

       ! Damp velocity near the cylinder wall
       ! ====================================
       ! (to avoid violation of no-slip condition)
       !if (coord(2)==0) then
       if (is_bc_wall(2,1)) then
          do k=1,nz
             do j=1,10
                do i=1,nx
                   uu(i,j,k)=uu(i,j,k)/10.0_wp*dble(j-1)
                   vv(i,j,k)=vv(i,j,k)/10.0_wp*dble(j-1)
                enddo
             enddo
          enddo
       endif
       
!!$       do k=1,nz
!!$          do j=1,ny
!!$             do i=1,nx
!!$                r=sqrt(xc(i,j)**2+yc(i,j)**2)/L_ref
!!$
!!$                if (is_bc_wall(2,1).and.j==1) then
!!$                   uu(i,1,k)=0.0_wp
!!$                elseif (r<1.5_wp.and.r>0.5_wp) then
!!$                   uu(i,j,k)=u_ref*AS1(r,1.0_wp,0.5_wp)
!!$
!!$                   if (r>0.5_wp.and.r<=1.0_wp) then
!!$                      ww(i,j,k)=eps*u_ref*AS1(r,0.75_wp,0.25_wp)*sin(pi*z(k)/Lzp)**2
!!$                   else
!!$                      ww(i,j,k)=eps*u_ref*(1.0_wp-AS1(r,1.25_wp,0.25_wp))*sin(pi*z(k)/Lzp)**2
!!$                   endif
!!$
!!$                   if (yc(i,j)>=0.0_wp) then
!!$                      !if ((xc(i,j)/(r*L_ref)>1.0_wp).or.(xc(i,j)/(r*L_ref)<-1.0_wp)) print *,i,j,k,r,xc(i,j),xc(i,j)/(r*L_ref)
!!$                      aa=xc(i,j)/(r*L_ref)
!!$                      if (aa> 1.0_wp) aa=1.0_wp
!!$                      if (aa<-1.0_wp) aa=-1.0_wp
!!$                      theta=acos(aa)
!!$                      if ((theta.ne.pi).and.(theta.ne.0.0_wp)) then
!!$                         if (r>0.5_wp.and.r<=1.0_wp) then
!!$                            vv(i,j,k)=eps*u_ref*AS1(r,0.75_wp,0.25_wp) &
!!$                                 *AS1(theta,pi/2.0_wp,pi/2.0_wp)
!!$                         else
!!$                            vv(i,j,k)=eps*u_ref*(1.0_wp-AS1(r,1.25_wp,0.25_wp)) &
!!$                                 *AS1(theta,pi/2.0_wp,pi/2.0_wp)
!!$                         endif
!!$                      endif
!!$                   else
!!$                      !theta=2.0_wp*pi-acos(xc(i,j)/(r*L_ref))
!!$                      theta=pi+acos(xc(i,j)/(r*L_ref))
!!$                      if ((theta.ne.pi).and.(theta.ne.2.0_wp*pi)) then
!!$                         if (r>0.5_wp.and.r<=1.0_wp) then
!!$                            vv(i,j,k)=eps*u_ref*AS1(r,0.75_wp,0.25_wp) &
!!$                                 *(1.0_wp-AS1(theta,3.0_wp*pi/2.0_wp,pi/2.0_wp))
!!$                         else
!!$                            vv(i,j,k)=eps*u_ref*(1-AS1(r,1.25_wp,0.25_wp)) &
!!$                                 *(1.0_wp-AS1(theta,3.0_wp*pi/2.0_wp,pi/2.0_wp))
!!$                         endif
!!$                      endif
!!$                   endif
!!$                endif
!!$             enddo
!!$          enddo
!!$       enddo

    else

       ! Cylinder radius =diameter(Lref)/2 
       ! =================================
       radius=L_ref/2.0_wp

       ! Compute complex potential velocity field
       ! ========================================
       do j=1,ny
          do i=1,nx
             z_c=xc(i,j)+ii*yc(i,j)
             w_c(i,j)=u_ref*(1.0_wp-(radius)**2/z_c**2)
          enddo
       enddo

       ! Compute velocity components
       ! ===========================
       do k=1,nz
          do j=1,ny
             do i=1,nx
                uu(i,j,k)=  real(w_c(i,j))
                vv(i,j,k)=-aimag(w_c(i,j))
             enddo
          enddo
       enddo

       ! Damp velocity near the cylinder wall
       ! ====================================
       ! (to avoid violation of no-slip condition)
       !if (coord(2)==0) then
       if (is_bc_wall(2,1)) then
          do k=1,nz
             do j=1,10
                do i=1,nx
                   uu(i,j,k)=uu(i,j,k)/10.0_wp*dble(j-1)
                   vv(i,j,k)=vv(i,j,k)/10.0_wp*dble(j-1)
                enddo
             enddo
          enddo
       endif

    endif

    return
    ! Add laminar boundary layer
    !if (is_LBL) then
       ! kmin
       if ((is_bc_wall(3,1)).and.(.not.is_slip(3,1))) then
          ! Put 0 at the wall
          ! =================
          ! uu(:,:,1)=0.0_wp; vv(:,:,1)=0.0_wp; ww(:,:,1)=0.0_wp

          ! Polynomial approx of Blasius solution
          ! =====================================
          delta=0.3*L_ref ! 3 mm (~3.5mm at the end of test section)
          k_bl=1
          do while ((abs(z(k_bl)-z(1)).lt.delta).and.(k_bl.lt.ngz/2).and.(k_bl.lt.nz))
             k_bl = k_bl+1
          enddo
          delta=abs(z(k_bl)-z(1))
          ! var. in global grid
          allocate(u_b(k_bl))
          ! polynomial approx
          do k=1,k_bl
             u_b(k)=((abs(z(k)-z(1))/delta)*(2.0_wp-2.0_wp*(abs(z(k)-z(1))/delta)**2+(abs(z(k)-z(1))/delta)**3))
          enddo
          ! fill local var. and dimensionalize
          do k=1,k_bl
             do j=1,ny
                do i=1,nx
                   uu(i,j,k)=u_b(k)*uu(i,j,k)
                   vv(i,j,k)=u_b(k)*vv(i,j,k)
                   ww(i,j,k)=u_b(k)*ww(i,j,k)
                enddo
             enddo
          enddo

          if (iproc.eq.0) print *,u_b

          ! deallocate var
          deallocate(u_b)
       endif


       ! kmax
       if ((is_bc_wall(3,2)).and.(.not.is_slip(3,2))) then
          ! Put 0 at the wall
          ! =================
          ! uu(:,:,nz)=0.0_wp; vv(:,:,nz)=0.0_wp; ww(:,:,nz)=0.0_wp

          ! Polynomial approx of Blasius solution
          ! =====================================
          delta=0.3*L_ref ! 3 mm (~3.5mm at the end of test section)
          k_bl=nz
          do while ((abs(z(k_bl)-z(nz)).lt.delta).and.(k_bl+coord(3)*nz.gt.ngz/2).and.(k_bl.gt.1))
             k_bl = k_bl-1
          enddo
          delta=abs(z(k_bl)-z(nz))
          ! var. in global grid
          allocate(u_b(k_bl:nz))
          ! polynomial approx
          do k=k_bl,nz
             u_b(k)=((abs(z(k)-z(nz))/delta)*(2.0_wp-2.0_wp*(abs(z(k)-z(nz))/delta)**2+(abs(z(k)-z(nz))/delta)**3))
          enddo
          ! fill local var. and dimensionalize
          do k=k_bl,nz
             do j=1,ny
                do i=1,nx
                   uu(i,j,k)=u_b(k)*uu(i,j,k)
                   vv(i,j,k)=u_b(k)*vv(i,j,k)
                   ww(i,j,k)=u_b(k)*ww(i,j,k)
                enddo
             enddo
          enddo
          ! deallocate var
          deallocate(u_b)
       endif
    !endif

  end subroutine init_vel_cyl

  !==============================================================================
  module function AS1(r,rm,ra)
  !==============================================================================
    !> Wall function for potential flow solution around a circular cylinder (AS1)
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    real(wp) :: r,rm,ra,AS1
    ! ---------------------------------------------------------------------------

    AS1 = 0.5_wp*(1.0_wp+tanh((2.0_wp*ra*(r-rm)/(ra**2-(r-rm)**2))))
    
  end function AS1

  !===============================================================================
  module subroutine init_turbine
  !===============================================================================
    !> Initialization of turbine flow
  !===============================================================================
    use mod_eos  ! for rg (gas cst)
    use mod_block
    use warnstop
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: rr,ks,uax,utheta
    complex(wp), parameter :: ii=(0.0_wp,1.0_wp)
    ! real(wp), dimension(:), allocatable :: xmin,xmax
    real(wp) :: M_in,M_out,T_loc,c_loc
    real(wp), dimension(:,:,:), allocatable :: M_loc
    ! ----------------------------------------------------------------------------
    ! real(wp) :: r,theta
    ! ----------------------------------------------------------------------------
    ! real(wp) :: Lx
    real(wp) :: fac,den1,den2,Ei1,Ei2,R1,R2,alpha_1

    ! ~> ref velocity is u_ref=incoming freestram
    ! ~> ref length is blade chord: L_ref

    !if (iorder_visc==0) then

       ! T3C / SHIT (LS89)
       ! =========================================
       if (nbloc==1.or.nbloc==2) then

          ! T3C
          !uu= Uc1*u_ref
          !vv= Uc2*u_ref
          !ww= Uc3*u_ref

          ! LS89
          Tmp= T_ref
          prs= p_ref
          rho= rho_ref
          u_ref=67.2_wp
          T_loc=T_ref/(1.0_wp+(gam-1.0_wp)/2.0_wp*0.166**2)
          c_loc=sqrt(gam*rg*T_loc)
          M_in=u_ref/c_loc

          if (iproc==0) print *,'init U and M',u_ref,M_in
          
          ! Compute velocity components
          ! ===========================
          do k=1,nz
             do j=1,ny
                do i=1,nx
                   uu(i,j,k)=u_ref*cos(theta_ref)
                   vv(i,j,k)=u_ref*sin(theta_ref)
                enddo
             enddo
          enddo

          ! Impose linear increase of Mach number through vane
          ! ==================================================
          allocate(M_loc(nx,ny,nz))
          ! LS89
          M_loc=M_in
          ! Compute thermos and velocity
          do k=1,nz
             do j=1,ny
                do i=1,nx
                   ! /!\ p_ref and T_ref are stagnation quantities /!\
                   prs(i,j,k)= p_ref/(1.0_wp+(gam-1.0_wp)/2.0_wp*M_loc(i,j,k)**2)**(gam/(gam-1.0_wp))
                   Tmp(i,j,k)= T_ref/(1.0_wp+(gam-1.0_wp)/2.0_wp*M_loc(i,j,k)**2)
                   rho(i,j,k)= prs(i,j,k)/(rg*Tmp(i,j,k))
                   uu(i,j,k)=M_loc(i,j,k)*sqrt(c2calc_tro(Tmp(i,j,k),rho(i,j,k)))*cos(theta_ref)
                   vv(i,j,k)=M_loc(i,j,k)*sqrt(c2calc_tro(Tmp(i,j,k),rho(i,j,k)))*sin(theta_ref)
                enddo
             enddo
          enddo
          deallocate(M_loc)
          
       ! LS59 rotor blade cascade / Baumgartner
       ! ========================
       elseif ((nbloc==9).or.(nbloc==12).or.(nbloc==13)) then
       ! TEST elseif (nbloc==2) then

          ! Initialization of thermodynamic variables to reference values
          ! =============================================================
          ! LS59
!!$          prs= 0.534460302143549_wp*p_ref
!!$          !prs= 0.423153711961457_wp*p_ref
!!$          !prs= 0.655370258341356_wp*p_ref
!!$          prs= 0.85_wp*p_ref
!!$          prs= 0.80_wp*p_ref
          prs= p_exit
          ! LS59 HSU
          !prs= 0.53_wp*p_ref
          ! Baumgartner
          !prs= p_ref/4.35_wp
          !prs= p_ref/2.0_wp
          !prs= p_ref
          Tmp= T_ref
          prs= p_ref
          rho= prs/(rg*Tmp)

          ! Compute velocity components
          ! ===========================
          do k=1,nz
             do j=1,ny
                do i=1,nx
                   uu(i,j,k)=u_ref*cos(theta_ref)/2.
                   vv(i,j,k)=u_ref*sin(theta_ref)/2.
                enddo
             enddo
          enddo

          ! Impose linear increase of Mach number through vane
          ! ==================================================
          allocate(M_loc(nx,ny,nz))
!!          M_in=Mach/4.0_wp
!!          !M_out=1.2-M_in ! Baumgartner
!!          M_out=Mach-M_in ! LS-59
!!          !M_out=0.6-M_in ! LS-59 Stefan (Sanz et.al -> subsonic)

!!$          M_in=Mach
!!$          !M_out=1.2-M_in ! Baumgartner
!!$          M_out=M_in-0.8 ! LS-59
!!$          !M_out=0.6-M_in ! LS-59 Stefan (Sanz et.al -> subsonic)
!!$          M_out=0.643 ! TCTA

          ! LS89
          M_in=0.15
          M_out=0.8
          
!!$          M_in=Mach
!!$          M_out=0.6 ! TCTA
          
          do k=1,nz
             do j=1,ny
                do i=1,nx
!!$                      if (xc(i,j).le.0._wp) then
!!$                         M_loc(i,j,k)=M_in
!!$                      elseif (xc(i,j).gt.L_ref) then
!!$                         M_loc(i,j,k)=M_out+M_in
!!$                      else
!!$                         M_loc(i,j,k)=M_out*(xc(i,j)/L_ref + M_in/M_out)
!!$                      endif
                   M_loc(i,j,k)=(M_in-M_out)*(xc(i,j)-xmax)/(xmin-xmax)+M_out
                enddo
             enddo
          enddo
M_loc=M_in
          ! Compute thermos and velocity
          do k=1,nz
             do j=1,ny
                do i=1,nx
                   ! /!\ p_ref and T_ref are stagnation quantities /!\
                   prs(i,j,k)= p_ref/(1.0_wp+(gam-1.0_wp)/2.0_wp*M_loc(i,j,k)**2)**(gam/(gam-1.0_wp))
                   Tmp(i,j,k)= T_ref/(1.0_wp+(gam-1.0_wp)/2.0_wp*M_loc(i,j,k)**2)
                   rho(i,j,k)= prs(i,j,k)/(rg*Tmp(i,j,k))
                   uu(i,j,k)=M_loc(i,j,k)*sqrt(c2calc_tro(Tmp(i,j,k),rho(i,j,k)))*cos(theta_ref)
                   vv(i,j,k)=M_loc(i,j,k)*sqrt(c2calc_tro(Tmp(i,j,k),rho(i,j,k)))*sin(theta_ref)
                enddo
             enddo
          enddo
          deallocate(M_loc)

          ! Damp velocity near the wall
          ! ===========================
          ! (to avoid violation of non-penetrability condition)
          if (is_bc_wall(1,2)) then
             do k=1,nz
                do j=1,ny
                   do i=nx-9,nx
                      uu(i,j,k)=uu(i,j,k)*dble(nx-i)/10.0_wp
                      vv(i,j,k)=vv(i,j,k)*dble(nx-i)/10.0_wp
                   enddo
                enddo
             enddo
          endif
          if (is_bc_wall(2,1)) then
             do k=1,nz
                do j=1,10
                   do i=1,nx
                      uu(i,j,k)=uu(i,j,k)*dble(j-1)/10.0_wp
                      vv(i,j,k)=vv(i,j,k)*dble(j-1)/10.0_wp
                   enddo
                enddo
             enddo
          endif

       ! LS89 vane passage
       ! =================
       elseif (nbloc==14) then

          ! Initialization of thermodynamic variables to reference values
          ! =============================================================
          prs= p_ref/5.12_wp
          Tmp= T_ref
          rho= prs/(rg*Tmp)

          ! Compute velocity components
          ! ===========================
          do k=1,nz
             do j=1,ny
                do i=1,nx
                   uu(i,j,k)=u_ref*cos(theta_ref)
                   vv(i,j,k)=u_ref*sin(theta_ref)
                enddo
             enddo
          enddo

          ! Damp velocity near the wall
          ! ===========================
          ! (to avoid violation of non-penetrability condition)
          if (is_bc_wall(1,2)) then
             do k=1,nz
                do j=1,ny
                   do i=nx-9,nx
                      uu(i,j,k)=uu(i,j,k)/10.0_wp*dble(nx-i)
                      vv(i,j,k)=vv(i,j,k)/10.0_wp*dble(nx-i)
                   enddo
                enddo
             enddo
          endif
          if (is_bc_wall(2,1)) then
             do k=1,nz
                do j=1,10
                   do i=1,nx
                      uu(i,j,k)=uu(i,j,k)/10.0_wp*dble(j-1)
                      vv(i,j,k)=vv(i,j,k)/10.0_wp*dble(j-1)
                   enddo
                enddo
             enddo
          endif

       ! Idealized blade vane configuration
       ! ==================================
       elseif (nbloc==32) then

          ! Initialization of thermodynamic variables to reference values
          ! =============================================================
          ! prs= 0.2283*p_ref
          ! prs= 0.5*p_ref
          Tmp= T_ref
          ! rho= prs/(rg*Tmp)

          prs = p_ref
          rho= prs/(rg*Tmp)

          ! Lx = 3.55*L_ref
          ! do k=1,nz
          !    do j=1,ny
          !       do i=1,nx
          !          prs(i,j,k) = p_ref - 0.75*p_ref*(xc(i,j) + 1.0_wp*L_ref)/Lx
          !          rho(i,j,k) = prs(i,j,k)/(rg*Tmp(i,j,k))
          !          if ((iproc.eq.10).and.(i.eq.45).and.(j.eq.25)) print *,'ICI proc 10',prs(i,j,k)
          !          if ((iproc.eq.17).and.(i.eq.20).and.(j.eq.25)) print *,'ICI proc 17',prs(i,j,k)
          !       enddo
          !    enddo
          ! enddo

          ! Compute velocity components
          ! ===========================
          vv = 0.0_wp
          M_out = 1.6_wp

          uu = u_ref
          ! do k=1,nz
          !    do j=1,ny
          !       do i=1,nx
          !          uu(i,j,k) = (M_out-Mach)*c_ref*(xc(i,j) + 1.0_wp*L_ref)/Lx + c_ref*Mach
          !       enddo
          !    enddo
          ! enddo

          ! Damp velocity near the wall
          ! ===========================
          ! (to avoid violation of non-penetrability condition)
          if (is_bc_wall(1,1)) then
             do k=1,nz
                do j=1,ny
                   do i=1,5
                      uu(i,j,k)=uu(i,j,k)/30.0_wp*dble(i-1)
                   enddo
                enddo
             enddo
          endif
          if (is_bc_wall(2,1)) then
             do k=1,nz
                do j=1,5
                   do i=1,nx
                      uu(i,j,k)=uu(i,j,k)/30.0_wp*dble(j-1)
                   enddo
                enddo
             enddo
          endif

       endif

    !endif

  end subroutine init_turbine

  !===============================================================================
  module subroutine init_src
  !===============================================================================
    !> Initialization source/pulse/vortex
  !===============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    ! ---------------------------------------------------------------------------

    if (iproc.eq.0) write (*,*) 'Initialisation OK'

  end subroutine init_src

  !===============================================================================
  module subroutine add_pulse
  !===============================================================================
    !> Add pressure pulse
  !===============================================================================
    use mod_eos
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    real(wp) :: ar
    ! ----------------------------------------------------------------------------

    ! Add pressure pulse
    ! ==================
    
    ! Gaussian width
    ar=-log(2.0_wp)/(b_pulse*deltax)**2

    if (is_2D) then
       do j=1,ny
          do i=1,nx
             prs(i,j,1)=p_ref+ampl_pulse*exp(ar*((xc(i,j)-x_pulse)**2+(yc(i,j)-y_pulse)**2))
          enddo
       enddo
    else
       do k=1,nz
          do j=1,ny
             do i=1,nx
                prs(i,j,k)=p_ref+ampl_pulse*exp(ar*((xc(i,j)-x_pulse)**2+(yc(i,j)-y_pulse)**2+(z(k)-z_pulse)**2))
             enddo
          enddo
       enddo
    endif

    ! we need Tmp and rho instead of prs
    do k=1,nz
       do j=1,ny
          do i=1,nx
             Tmp(i,j,k)=prs(i,j,k)/(rg*rho(i,j,k))
          enddo
       enddo
    enddo
    
  end subroutine add_pulse

end submodule smod_init_flow_cases
