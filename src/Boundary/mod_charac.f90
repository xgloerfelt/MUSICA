!============================================================================
module mod_charac
!============================================================================
  !> author: XG, PaulC
  !> date: February 2020, 2024
  !> Non-Reflecting Characteristic Boundary Conditions (NRCBC)
  !> - Cartesian version - (work in curvilinear for linear boundaries)
!=============================================================================
  use mod_flow
  !use mod_init_flow ! <- tourb test case ?
  use mod_constant
  use mod_coeff_deriv
  use mod_mpi
  use mod_time
  use mod_eos
  implicit none
  !---------------------------------------------------------------------------
  real(wp) :: cp,av ! thermodyn. variables
  real(wp) :: L1,L2,L3,L4,L5 ! charac. amplitudes
  !---------------------------------------------------------------------------

contains

  !===============================================================================
  subroutine bc_charac_imin
  !===============================================================================
    !> Characteristic BC: boundary condition at imin (left) - Cartesian version -
  !===============================================================================
    use mod_RFM       ! <- for RFM modes
    use mod_time      ! <- for crk(irk)
    use mod_fluid     ! <- for cpfg
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: j,k
    real(wp) :: sigma
    real(wp), dimension(nz) :: dry,dpy
    real(wp), dimension(ny,nz) :: drx,dpx
    real(wp), dimension(ny,nz) :: rt,ut,vt,wt,pt
    ! ----------------------------------------------------------------------------
    ! RFM: time derivatives of disturbances
    real(wp), dimension(ny,nz) :: ut_in,vt_in,wt_in
    ! ---------------------------------------------------------------------------
    real(wp), dimension(ny,nz) :: u_in,v_in,w_in
    logical :: icar2=.false.
    real(wp), dimension(ny,nz) :: TSRA

    ! Index of left boundary: i=1

    ! Compute derivatives along x
    ! ===========================
    do k=1,nz
       do j=1,ny
          dux(1,j,k)=( a04(1)*uu(1,j,k)+a04(2)*uu(2,j,k) &
                      +a04(3)*uu(3,j,k)+a04(4)*uu(4,j,k) &
                      +a04(5)*uu(5,j,k) )*y_eta_v(1,j)*ijacob_v(1,j)
          dvx(1,j,k)=( a04(1)*vv(1,j,k)+a04(2)*vv(2,j,k) &
                      +a04(3)*vv(3,j,k)+a04(4)*vv(4,j,k) &
                      +a04(5)*vv(5,j,k) )*y_eta_v(1,j)*ijacob_v(1,j)
          dwx(1,j,k)=( a04(1)*ww(1,j,k)+a04(2)*ww(2,j,k) &
                      +a04(3)*ww(3,j,k)+a04(4)*ww(4,j,k) &
                      +a04(5)*ww(5,j,k) )*y_eta_v(1,j)*ijacob_v(1,j)
          dpx(  j,k)=( a04(1)*prs(1,j,k)+a04(2)*prs(2,j,k) &
                      +a04(3)*prs(3,j,k)+a04(4)*prs(4,j,k) &
                      +a04(5)*prs(5,j,k) )*y_eta_v(1,j)*ijacob_v(1,j)
          drx(  j,k)=( a04(1)*rho_n(1,j,k)+a04(2)*rho_n(2,j,k) &
                      +a04(3)*rho_n(3,j,k)+a04(4)*rho_n(4,j,k) &
                      +a04(5)*rho_n(5,j,k) )*y_eta_v(1,j)*ijacob_v(1,j)
       enddo
    enddo

    icar2=.true.

    ! Compute inlet disturbances
    ! ==========================
    ! Random Fourier Modes
    if ((icar2).and.(is_RFM)) then
       
       call disturb_inlet_RFM_charac2(u_in,v_in,w_in)

       ! Strong Reynolds Analogy to obtain temperature fluctuations
       ! converted into density fluctuations
       TSRA=gam1*BC_face(1,1)%Uref(:,:,2)/BC_face(1,1)%Uref(:,:,6)*u_in     
    else
       u_in=0.0_wp
       v_in=0.0_wp
       w_in=0.0_wp
       TSRA=0.0_wp
    endif
    
    ! LODI characteristics in normal direction
    ! ========================================

    if (BC_face(1,1)%is_mean_ref) then

       ! relaxation coefficient
       ! ----------------------
       sigma=0.00001_wp/(deltat*crk(irk))

       do k=1,nz
          do j=1,ny
             ! Compute characteristic amplitudes
             ! ---------------------------------
             L5=0.0_wp
             L1=(uu(1,j,k)-c_(1,j,k))*(dpx(j,k)-rho_n(1,j,k)*c_(1,j,k)*dux(1,j,k))
             if ((uu(1,j,k)-c_(1,j,k)).ge.0.0_wp) L1=0.0_wp
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp

             ! Time derivatives for primitive variables
             ! ----------------------------------------
             pt(j,k)=0.5_wp*(L5+L1)+sigma*(prs(1,j,k)-BC_face(1,1)%Uref(j,k,5))
             rt(j,k)=(pt(j,k)+L2)/c_(1,j,k)**2+sigma*(rho_n(1,j,k)*(1.0_wp+TSRA(j,k))-BC_face(1,1)%Uref(j,k,1))
             ut(j,k)=0.5_wp*(L5-L1)/(rho_n(1,j,k)*c_(1,j,k))+sigma*(uu(1,j,k)+u_in(j,k)-BC_face(1,1)%Uref(j,k,2))
             vt(j,k)=L3+sigma/1.*(vv(1,j,k)+v_in(j,k)-BC_face(1,1)%Uref(j,k,3))
             wt(j,k)=L4+sigma/1.*(ww(1,j,k)+w_in(j,k)-BC_face(1,1)%Uref(j,k,4))
          enddo
       enddo
    else
       
       do k=1,nz
          do j=1,ny
             ! Compute characteristic amplitudes
             ! ---------------------------------
             ! carac ac at u+c
             L5=0.0_wp
             ! carac ac at u-c
             if ((uu(1,j,k)-c_(1,j,k)).ge.0.0_wp) then
                L1=0.0_wp
             else
                L1=(uu(1,j,k)-c_(1,j,k))*(dpx(j,k)-rho_n(1,j,k)*c_(1,j,k)*dux(1,j,k))
             endif
             ! carac at u
              if (uu(1,j,k).ge.0.0_wp) then
                L2=0.0_wp
                L3=0.0_wp
                L4=0.0_wp
             else
                L2=-uu(1,j,k)*(dpx(j,k)-c_(1,j,k)**2*drx(j,k))
                L3= uu(1,j,k)*dvx(1,j,k)
                L4= uu(1,j,k)*dwx(1,j,k)
             endif
             
             ! Time derivatives for primitive variables
             ! ----------------------------------------
             pt(j,k)=0.5_wp*(L5+L1)
             rt(j,k)=(pt(j,k)+L2)/c_(1,j,k)**2
             ut(j,k)=0.5_wp*(L5-L1)/(rho_n(1,j,k)*c_(1,j,k))
             vt(j,k)=L3
             wt(j,k)=L4
          enddo
       enddo
       
    endif

    ! Add inlet disturbances
    ! ======================
    ! add Random Fourier Modes
    if ((is_RFM).and.(.not.icar2)) then
       call disturb_inlet_RFM_charac(ut_in,vt_in,wt_in)
       
       ! Strong Reynolds Analogy to obtain temperature fluctuations
       ! converted into density fluctuations
       TSRA=gam1*BC_face(1,1)%Uref(:,:,2)/BC_face(1,1)%Uref(:,:,6)*u_in
       
       do k=1,nz
          do j=1,ny
             rt(j,k)=rt(j,k)-rho_n(1,j,k)*TSRA(j,k)
             ut(j,k)=ut(j,k)-ut_in(j,k)
             vt(j,k)=vt(j,k)-vt_in(j,k)
             wt(j,k)=wt(j,k)-wt_in(j,k)
          enddo
       enddo
    endif
    
    ! Update fluxes at each RK step
    ! =============================
    do k=1,nz
       do j=1,ny
          cp=cpcalc_tro(Tmp(1,j,k),rho_n(1,j,k))
          av=avcalc_tro(Tmp(1,j,k),rho_n(1,j,k))
          Krho(1,j,k) =rt(j,k)
          Krhou(1,j,k)=uu(1,j,k)*rt(j,k)+rho_n(1,j,k)*ut(j,k)
          Krhov(1,j,k)=vv(1,j,k)*rt(j,k)+rho_n(1,j,k)*vt(j,k)
          Krhow(1,j,k)=ww(1,j,k)*rt(j,k)+rho_n(1,j,k)*wt(j,k)
          Krhoe(1,j,k)=cp/av*(pt(j,k)/c_(1,j,k)**2 - rt(j,k)) &
               + (rhoe_n(1,j,k)+prs(1,j,k))/rho_n(1,j,k)*rt(j,k) &
               + rho_n(1,j,k)*(uu(1,j,k)*ut(j,k)+vv(1,j,k)*vt(j,k)+ww(1,j,k)*wt(j,k))
       enddo
    enddo

    ! Left-bottom edge
    ! ================
    if ((coord(2)==0).and.(BC_face(2,1)%sort==-3)) then
       
       j=1

       ! Compute derivatives along y
       ! ---------------------------
       do k=1,nz
          duy(1,j,k)= ( a04(1)*uu(1,j  ,k)+a04(2)*uu(1,j+1,k) &
                       +a04(3)*uu(1,j+2,k)+a04(4)*uu(1,j+3,k) &
                       +a04(5)*uu(1,j+4,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dvy(1,j,k)= ( a04(1)*vv(1,j  ,k)+a04(2)*vv(1,j+1,k) &
                       +a04(3)*vv(1,j+2,k)+a04(4)*vv(1,j+3,k) &
                       +a04(5)*vv(1,j+4,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dwy(1,j,k)= ( a04(1)*ww(1,j  ,k)+a04(2)*ww(1,j+1,k) &
                       +a04(3)*ww(1,j+2,k)+a04(4)*ww(1,j+3,k) &
                       +a04(5)*ww(1,j+4,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dpy(k)   =  ( a04(1)*prs(1,j  ,k)+a04(2)*prs(1,j+1,k) &
                       +a04(3)*prs(1,j+2,k)+a04(4)*prs(1,j+3,k) &
                       +a04(5)*prs(1,j+4,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dry(k)   =  ( a04(1)*rho_n(1,j  ,k)+a04(2)*rho_n(1,j+1,k) &
                       +a04(3)*rho_n(1,j+2,k)+a04(4)*rho_n(1,j+3,k) &
                       +a04(5)*rho_n(1,j+4,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
       enddo

       do k=1,nz
          ! Compute characteristic amplitudes
          ! ---------------------------------
          ! carac ac at v-c
          if ((vv(1,j,k)-c_(1,j,k)).ge.0.0_wp) then
             L1=0.0_wp
          else
             L1=(vv(1,j,k)-c_(1,j,k))*(dpy(k)-rho_n(1,j,k)*c_(1,j,k)*dvy(1,j,k))
          endif
          ! carac ac at v+c
          if ((vv(1,j,k)+c_(1,j,k)).ge.0.0_wp) then
             L5=0.0_wp
          else
             L5=(vv(1,j,k)+c_(1,j,k))*(dpy(k)+rho_n(1,j,k)*c_(1,j,k)*dvy(1,j,k))
          endif
          ! carac at v
          if (vv(1,j,k).ge.0.0_wp) then
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp
          else
             L2= vv(1,j,k)*duy(1,j,k)
             L3=-vv(1,j,k)*(dpy(k)-c_(1,j,k)**2*dry(k))
             L4= vv(1,j,k)*dwy(1,j,k)
          endif

          ! Time derivatives for primitive variables
          ! ----------------------------------------
          pt(j,k)=0.5_wp*(L5+L1)
          rt(j,k)=(pt(j,k)+L3)/c_(1,j,k)**2
          ut(j,k)=L2
          vt(j,k)=0.5_wp*(L5-L1)/(rho_n(1,j,k)*c_(1,j,k))
          wt(j,k)=L4

          ! Update fluxes at each RK step
          ! -----------------------------
          cp=cpcalc_tro(Tmp(1,j,k),rho_n(1,j,k))
          av=avcalc_tro(Tmp(1,j,k),rho_n(1,j,k))
          Krho(1,j,k) =Krho(1,j,k)  + rt(j,k)
          Krhou(1,j,k)=Krhou(1,j,k) + rho_n(1,j,k)*ut(j,k) + uu(1,j,k)*rt(j,k)
          Krhov(1,j,k)=Krhov(1,j,k) + rho_n(1,j,k)*vt(j,k) + vv(1,j,k)*rt(j,k)
          Krhow(1,j,k)=Krhow(1,j,k) + rho_n(1,j,k)*wt(j,k) + ww(1,j,k)*rt(j,k)
          Krhoe(1,j,k)=Krhoe(1,j,k) + cp/av*(pt(j,k)/c_(1,j,k)**2 - rt(j,k)) &
               + (rhoe_n(1,j,k)+prs(1,j,k))/rho_n(1,j,k)*rt(j,k) &
               + rho_n(1,j,k)*(uu(1,j,k)*ut(j,k)+vv(1,j,k)*vt(j,k)+ww(1,j,k)*wt(j,k))
       enddo

    endif

    ! Left-top edge
    ! =============
    if ((coord(2)==ndomy-1).and.(BC_face(2,2)%sort==-3))then
       
       j=ny

       ! Compute derivatives along y
       ! ---------------------------
       do k=1,nz
          duy(1,j,k)= ( a40(5)*uu(1,j-4,k)+a40(4)*uu(1,j-3,k) &
                       +a40(3)*uu(1,j-2,k)+a40(2)*uu(1,j-1,k) &
                       +a40(1)*uu(1,j  ,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dvy(1,j,k)= ( a40(5)*vv(1,j-4,k)+a40(4)*vv(1,j-3,k) &
                       +a40(3)*vv(1,j-2,k)+a40(2)*vv(1,j-1,k) &
                       +a40(1)*vv(1,j  ,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dwy(1,j,k)= ( a40(5)*ww(1,j-4,k)+a40(4)*ww(1,j-3,k) &
                       +a40(3)*ww(1,j-2,k)+a40(2)*ww(1,j-1,k) &
                       +a40(1)*ww(1,j  ,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dpy(k)   =  ( a40(5)*prs(1,j-4,k)+a40(4)*prs(1,j-3,k) &
                       +a40(3)*prs(1,j-2,k)+a40(2)*prs(1,j-1,k) &
                       +a40(1)*prs(1,j  ,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
          dry(k)   =  ( a40(5)*rho_n(1,j-4,k)+a40(4)*rho_n(1,j-3,k) &
                       +a40(3)*rho_n(1,j-2,k)+a40(2)*rho_n(1,j-1,k) &
                       +a40(1)*rho_n(1,j  ,k) )*x_ksi_v(1,j)*ijacob_v(1,j)
       enddo

       do k=1,nz
          ! Compute characteristic amplitudes
          ! ---------------------------------
          ! carac ac at v-c
          if ((vv(1,j,k)-c_(1,j,k)).le.0.0_wp) then
             L1=0.0_wp
          else
             L1=(vv(1,j,k)-c_(1,j,k))*(dpy(k)-rho_n(1,j,k)*c_(1,j,k)*dvy(1,j,k))
          endif
          ! carac ac at v+c
          if ((vv(1,j,k)+c_(1,j,k)).le.0.0_wp) then
             L5=0.0_wp
          else
             L5=(vv(1,j,k)+c_(1,j,k))*(dpy(k)+rho_n(1,j,k)*c_(1,j,k)*dvy(1,j,k))
          endif
          ! carac at v
          if (vv(1,j,k).le.0.0_wp) then
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp             
          else
             L2= vv(1,j,k)*duy(1,j,k)
             L3=-vv(1,j,k)*(dpy(k)-c_(1,j,k)**2*dry(k))
             L4= vv(1,j,k)*dwy(1,j,k)
          endif

          ! Time derivatives for primitive variables
          ! ----------------------------------------
          pt(j,k)=0.5_wp*(L5+L1)
          rt(j,k)=(pt(j,k)+L3)/c_(1,j,k)**2
          ut(j,k)=L2
          vt(j,k)=0.5_wp*(L5-L1)/(rho_n(1,j,k)*c_(1,j,k))
          wt(j,k)=L4

          ! Update fluxes at each RK step
          ! -----------------------------
          cp=cpcalc_tro(Tmp(1,j,k),rho_n(1,j,k))
          av=avcalc_tro(Tmp(1,j,k),rho_n(1,j,k))
          Krho(1,j,k) =Krho(1,j,k)  + rt(j,k)
          Krhou(1,j,k)=Krhou(1,j,k) + rho_n(1,j,k)*ut(j,k) + uu(1,j,k)*rt(j,k)
          Krhov(1,j,k)=Krhov(1,j,k) + rho_n(1,j,k)*vt(j,k) + vv(1,j,k)*rt(j,k)
          Krhow(1,j,k)=Krhow(1,j,k) + rho_n(1,j,k)*wt(j,k) + ww(1,j,k)*rt(j,k)
          Krhoe(1,j,k)=Krhoe(1,j,k) + cp/av*(pt(j,k)/c_(1,j,k)**2 - rt(j,k)) &
               + (rhoe_n(1,j,k)+prs(1,j,k))/rho_n(1,j,k)*rt(j,k) &
               + rho_n(1,j,k)*(uu(1,j,k)*ut(j,k)+vv(1,j,k)*vt(j,k)+ww(1,j,k)*wt(j,k))
       enddo
    endif

  end subroutine bc_charac_imin

  !===============================================================================
  subroutine bc_charac_imax
  !===============================================================================
    !> Characteristic BC: boundary condition at imax (right) - Cartesian version -
  !===============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: j,k
    real(wp) :: sigma
    real(wp), dimension(nz) :: dry,dpy
    real(wp), dimension(ny,nz) :: drx,dpx
    real(wp), dimension(ny,nz) :: rt,ut,vt,wt,pt
    ! ---------------------------------------------------------------------------

    ! Index of right boundary: i=nx

    ! Compute derivatives along x
    ! ===========================
    do k=1,nz
       do j=1,ny
          dux(nx,j,k)=( a40(5)*uu(nx-4,j,k)+a40(4)*uu(nx-3,j,k) &
                       +a40(3)*uu(nx-2,j,k)+a40(2)*uu(nx-1,j,k) &
                       +a40(1)*uu(nx  ,j,k) )*y_eta_v(nx,j)*ijacob_v(nx,j)
          dvx(nx,j,k)=( a40(5)*vv(nx-4,j,k)+a40(4)*vv(nx-3,j,k) &
                       +a40(3)*vv(nx-2,j,k)+a40(2)*vv(nx-1,j,k) &
                       +a40(1)*vv(nx  ,j,k) )*y_eta_v(nx,j)*ijacob_v(nx,j)
          dwx(nx,j,k)=( a40(5)*ww(nx-4,j,k)+a40(4)*ww(nx-3,j,k) &
                       +a40(3)*ww(nx-2,j,k)+a40(2)*ww(nx-1,j,k) &
                       +a40(1)*ww(nx  ,j,k) )*y_eta_v(nx,j)*ijacob_v(nx,j)
          dpx(   j,k)=( a40(5)*prs(nx-4,j,k)+a40(4)*prs(nx-3,j,k) &
                       +a40(3)*prs(nx-2,j,k)+a40(2)*prs(nx-1,j,k) &
                       +a40(1)*prs(nx  ,j,k) )*y_eta_v(nx,j)*ijacob_v(nx,j)
          drx(   j,k)=( a40(5)*rho_n(nx-4,j,k)+a40(4)*rho_n(nx-3,j,k) &
                       +a40(3)*rho_n(nx-2,j,k)+a40(2)*rho_n(nx-1,j,k) &
                       +a40(1)*rho_n(nx  ,j,k) )*y_eta_v(nx,j)*ijacob_v(nx,j)
       enddo
    enddo

    ! LODI characteristics in normal direction
    ! ========================================
    do k=1,nz
       do j=1,ny

          ! Compute characteristic amplitudes
          ! ---------------------------------
          ! carac ac at u+c
          if ((uu(nx,j,k)+c_(nx,j,k)).le.0.0_wp) then
             L5=0.0_wp
          else
             L5=(uu(nx,j,k)+c_(nx,j,k))*(dpx(j,k)+rho_n(nx,j,k)*c_(nx,j,k)*dux(nx,j,k))
          endif
          ! carac ac at u-c
          if ((uu(nx,j,k)-c_(nx,j,k)).le.0.0_wp) then
             L1=0.0_wp !1*(prs(nx,j,k)-p_ref)
          else
             L1=(uu(nx,j,k)-c_(nx,j,k))*(dpx(j,k)-rho_n(nx,j,k)*c_(nx,j,k)*dux(nx,j,k))
          endif
          ! carac at u
          if (uu(nx,j,k).le.0.0_wp) then
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp
          else
             L2=-uu(nx,j,k)*(dpx(j,k)-c_(nx,j,k)**2*drx(j,k))
             L3= uu(nx,j,k)*dvx(nx,j,k)
             L4= uu(nx,j,k)*dwx(nx,j,k)
          endif

          ! Time derivatives for primitive variables
          ! ----------------------------------------
          pt(j,k)=0.5_wp*(L5+L1)
          rt(j,k)=(pt(j,k)+L2)/c_(nx,j,k)**2
          ut(j,k)=0.5_wp*(L5-L1)/(rho_n(nx,j,k)*c_(nx,j,k))
          vt(j,k)=L3
          wt(j,k)=L4
              
       enddo
    enddo
    
    ! Apply relaxation to impose outlet pressure
    ! ==========================================
    if (is_dtlocal) then
       ! relaxation coefficient
       ! ----------------------
       sigma=0.1_wp/crk(irk)

       ! apply relaxation
       ! ----------------
       if (TURB) then
          do k=1,nz
             do j=1,ny
                pt(j,k)=pt(j,k)+sigma*(prs(nx,j,k)-p_exit)/dt_local(nx,j,k)
             enddo
          enddo
       !else
       !   do k=1,nz
       !      do j=1,ny
       !         pt(j,k)=pt(j,k)+sigma*(prs(nx,j,k)-p_ref)/dt_local(nx,j,k)
       !      enddo
       !   enddo
       endif
    else
       ! relaxation coefficient
       ! ----------------------
       sigma=0.1_wp/(deltat*crk(irk))
       !sigma=0.0_wp

       ! apply relaxation
       ! ----------------
       if (TURB) then
          do k=1,nz
             do j=1,ny
                pt(j,k)=pt(j,k)+sigma*(prs(nx,j,k)-p_exit)
             enddo
          enddo
       !else
       !   do k=1,nz
       !      do j=1,ny
       !         pt(j,k)=pt(j,k)+sigma*(prs(nx,j,k)-p_ref)
       !      enddo
       !   enddo
       endif
    endif
  
    ! Update fluxes at each RK step (primitive->conservative var.)
    ! =============================
    do k=1,nz
       do j=1,ny
          cp=cpcalc_tro(Tmp(nx,j,k),rho_n(nx,j,k))
          av=avcalc_tro(Tmp(nx,j,k),rho_n(nx,j,k))
          Krho(nx,j,k) =rt(j,k)
          Krhou(nx,j,k)=rho_n(nx,j,k)*ut(j,k) + uu(nx,j,k)*rt(j,k)
          Krhov(nx,j,k)=rho_n(nx,j,k)*vt(j,k) + vv(nx,j,k)*rt(j,k)
          Krhow(nx,j,k)=rho_n(nx,j,k)*wt(j,k) + ww(nx,j,k)*rt(j,k)
          Krhoe(nx,j,k)=cp/av*(pt(j,k)/c_(nx,j,k)**2-rt(j,k)) &
               + (rhoe_n(nx,j,k)+prs(nx,j,k))/rho_n(nx,j,k)*rt(j,k) &
               + rho_n(nx,j,k)*(uu(nx,j,k)*ut(j,k)+vv(nx,j,k)*vt(j,k)+ww(nx,j,k)*wt(j,k))
       enddo
    enddo

    ! Right-bottom edge
    ! =================
    if ((coord(2)==0).and.(BC_face(2,1)%sort==-3)) then
       
       j=1

       ! Compute derivatives along y
       ! ---------------------------
       do k=1,nz
          duy(nx,j,k)= ( a04(1)*uu(nx,j  ,k)+a04(2)*uu(nx,j+1,k) &
                        +a04(3)*uu(nx,j+2,k)+a04(4)*uu(nx,j+3,k) &
                        +a04(5)*uu(nx,j+4,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dvy(nx,j,k)= ( a04(1)*vv(nx,j  ,k)+a04(2)*vv(nx,j+1,k) &
                        +a04(3)*vv(nx,j+2,k)+a04(4)*vv(nx,j+3,k) &
                        +a04(5)*vv(nx,j+4,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dwy(nx,j,k)= ( a04(1)*ww(nx,j  ,k)+a04(2)*ww(nx,j+1,k) &
                        +a04(3)*ww(nx,j+2,k)+a04(4)*ww(nx,j+3,k) &
                        +a04(5)*ww(nx,j+4,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dpy(k)    =  ( a04(1)*prs(nx,j  ,k)+a04(2)*prs(nx,j+1,k) &
                        +a04(3)*prs(nx,j+2,k)+a04(4)*prs(nx,j+3,k) &
                        +a04(5)*prs(nx,j+4,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dry(k)    =  ( a04(1)*rho_n(nx,j  ,k)+a04(2)*rho_n(nx,j+1,k) &
                        +a04(3)*rho_n(nx,j+2,k)+a04(4)*rho_n(nx,j+3,k) &
                        +a04(5)*rho_n(nx,j+4,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
       enddo

       do k=1,nz
          ! Compute characteristic amplitudes
          ! ---------------------------------
          ! carac ac at v-c
          if ((vv(nx,j,k)-c_(nx,j,k)).ge.0.0_wp) then
             L1=0.0_wp
          else
             L1=(vv(nx,j,k)-c_(nx,j,k))*(dpy(k)-rho_n(nx,j,k)*c_(nx,j,k)*dvy(nx,j,k))
          endif
          ! carac ac at v+c
          if ((vv(nx,j,k)+c_(nx,j,k)).ge.0.0_wp) then
             L5=0.0_wp
          else
             L5=(vv(nx,j,k)+c_(nx,j,k))*(dpy(k)+rho_n(nx,j,k)*c_(nx,j,k)*dvy(nx,j,k))
          endif
          ! carac ac at v-c
          if (vv(nx,j,k).ge.0.0_wp) then
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp
          else
             L2= vv(nx,j,k)*duy(nx,j,k)
             L3=-vv(nx,j,k)*(dpy(k)-c_(nx,j,k)**2*dry(k))
             L4= vv(nx,j,k)*dwy(nx,j,k)
          endif

          ! Time derivatives for primitive variables
          ! ----------------------------------------
          pt(j,k)=0.5_wp*(L5+L1)
          rt(j,k)=(pt(j,k)+L3)/c_(nx,j,k)**2
          ut(j,k)=L2
          vt(j,k)=0.5_wp*(L5-L1)/(rho_n(nx,j,k)*c_(nx,j,k))
          wt(j,k)=L4

          ! Update fluxes at each RK step
          ! -----------------------------
          cp=cpcalc_tro(Tmp(nx,j,k),rho_n(nx,j,k))
          av=avcalc_tro(Tmp(nx,j,k),rho_n(nx,j,k))
          Krho(nx,j,k) =Krho(nx,j,k)  + rt(j,k)
          Krhou(nx,j,k)=Krhou(nx,j,k) + rho_n(nx,j,k)*ut(j,k) + uu(nx,j,k)*rt(j,k)
          Krhov(nx,j,k)=Krhov(nx,j,k) + rho_n(nx,j,k)*vt(j,k) + vv(nx,j,k)*rt(j,k)
          Krhow(nx,j,k)=Krhow(nx,j,k) + rho_n(nx,j,k)*wt(j,k) + ww(nx,j,k)*rt(j,k)
          Krhoe(nx,j,k)=Krhoe(nx,j,k) + cp/av*(pt(j,k)/c_(nx,j,k)**2 - rt(j,k)) &
               + (rhoe_n(nx,j,k)+prs(nx,j,k))/rho_n(nx,j,k)*rt(j,k) &
               + rho_n(nx,j,k)*(uu(nx,j,k)*ut(j,k)+vv(nx,j,k)*vt(j,k)+ww(nx,j,k)*wt(j,k))
       enddo

    endif
    
    ! Right-top edge
    ! ==============
    if ((coord(2)==ndomy-1).and.(BC_face(2,2)%sort==-3)) then
       
       j=ny

       ! Compute derivatives along y
       ! ---------------------------
       do k=1,nz
          duy(nx,j,k)= ( a40(5)*uu(nx,j-4,k)+a40(4)*uu(nx,j-3,k) &
                        +a40(3)*uu(nx,j-2,k)+a40(2)*uu(nx,j-1,k) &
                        +a40(1)*uu(nx,j  ,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dvy(nx,j,k)= ( a40(5)*vv(nx,j-4,k)+a40(4)*vv(nx,j-3,k) &
                        +a40(3)*vv(nx,j-2,k)+a40(2)*vv(nx,j-1,k) &
                        +a40(1)*vv(nx,j  ,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dwy(nx,j,k)= ( a40(5)*ww(nx,j-4,k)+a40(4)*ww(nx,j-3,k) &
                        +a40(3)*ww(nx,j-2,k)+a40(2)*ww(nx,j-1,k) &
                        +a40(1)*ww(nx,j  ,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dpy(k)    =  ( a40(5)*prs(nx,j-4,k)+a40(4)*prs(nx,j-3,k) &
                        +a40(3)*prs(nx,j-2,k)+a40(2)*prs(nx,j-1,k) &
                        +a40(1)*prs(nx,j  ,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
          dry(k)    =  ( a40(5)*rho_n(nx,j-4,k)+a40(4)*rho_n(nx,j-3,k) &
                        +a40(3)*rho_n(nx,j-2,k)+a40(2)*rho_n(nx,j-1,k) &
                        +a40(1)*rho_n(nx,j  ,k) )*x_ksi_v(nx,j)*ijacob_v(nx,j)
       enddo

       do k=1,nz
          ! Compute characteristic amplitudes
          ! ---------------------------------
          ! carac ac at v-c
          if ((vv(nx,j,k)-c_(nx,j,k)).le.0.0_wp) then
             L1=0.0_wp
          else
             L1=(vv(nx,j,k)-c_(nx,j,k))*(dpy(k)-rho_n(nx,j,k)*c_(nx,j,k)*dvy(nx,j,k))
          endif
          ! carac ac at v-c
          if ((vv(nx,j,k)+c_(nx,j,k)).le.0.0_wp) then
             L5=0.0_wp
          else
             L5=(vv(nx,j,k)+c_(nx,j,k))*(dpy(k)+rho_n(nx,j,k)*c_(nx,j,k)*dvy(nx,j,k))
          endif
          ! carac at v
          if (vv(nx,j,k).le.0.0_wp) then
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp
          else
             L2= vv(nx,j,k)*duy(nx,j,k)
             L3=-vv(nx,j,k)*(dpy(k)-c_(nx,j,k)**2*dry(k))
             L4= vv(nx,j,k)*dwy(nx,j,k)
          endif

          ! Time derivatives for primitive variables
          ! ----------------------------------------
          pt(j,k)=0.5_wp*(L5+L1)
          rt(j,k)=(pt(j,k)+L3)/c_(nx,j,k)**2
          ut(j,k)=L2
          vt(j,k)=0.5_wp*(L5-L1)/(rho_n(nx,j,k)*c_(nx,j,k))
          wt(j,k)=L4

          ! Update fluxes at each RK step
          ! -----------------------------
          cp=cpcalc_tro(Tmp(nx,j,k),rho_n(nx,j,k))
          av=avcalc_tro(Tmp(nx,j,k),rho_n(nx,j,k))
          Krho(nx,j,k) =Krho(nx,j,k)  + rt(j,k)
          Krhou(nx,j,k)=Krhou(nx,j,k) + rho_n(nx,j,k)*ut(j,k) + uu(nx,j,k)*rt(j,k)
          Krhov(nx,j,k)=Krhov(nx,j,k) + rho_n(nx,j,k)*vt(j,k) + vv(nx,j,k)*rt(j,k)
          Krhow(nx,j,k)=Krhow(nx,j,k) + rho_n(nx,j,k)*wt(j,k) + ww(nx,j,k)*rt(j,k)
          Krhoe(nx,j,k)=Krhoe(nx,j,k) + cp/av*(pt(j,k)/c_(nx,j,k)**2 - rt(j,k)) &
               + (rhoe_n(nx,j,k)+prs(nx,j,k))/rho_n(nx,j,k)*rt(j,k) &
               + rho_n(nx,j,k)*(uu(nx,j,k)*ut(j,k)+vv(nx,j,k)*vt(j,k)+ww(nx,j,k)*wt(j,k))
       enddo
    endif

  end subroutine bc_charac_imax

  !===============================================================================
  subroutine bc_charac_jmin
  !===============================================================================
    !> Characteristic BC: boundary condition at jmin (bottom) - Cartesian version -
  !===============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer  :: i,k
    real(wp), dimension(nx,nz) :: rt,ut,vt,wt,pt
    real(wp), dimension(nx,nz) :: dry,dpy
    ! ---------------------------------------------------------------------------

    ! Index of bottom boundary: j=1

    ! Wall condition applied (different from Tam&Dong)
    ! ======================
    ! Wall BC at imin
    ! ---------------
    if (is_bc_wall(1,1)) then
        Krho(1,1,ndz_e:nfz_e)=0.0_wp
       Krhou(1,1,ndz_e:nfz_e)=0.0_wp
       Krhov(1,1,ndz_e:nfz_e)=0.0_wp
       Krhow(1,1,ndz_e:nfz_e)=0.0_wp
       Krhoe(1,1,ndz_e:nfz_e)=0.0_wp
    endif
    ! Wall BC at imax
    ! ---------------
    if (is_bc_wall(1,2)) then
        Krho(nx,1,ndz_e:nfz_e)=0.0_wp
       Krhou(nx,1,ndz_e:nfz_e)=0.0_wp
       Krhov(nx,1,ndz_e:nfz_e)=0.0_wp
       Krhow(nx,1,ndz_e:nfz_e)=0.0_wp
       Krhoe(nx,1,ndz_e:nfz_e)=0.0_wp
    endif
    ! Wall BC at kmin
    ! ---------------
    if (is_bc_wall(3,1)) then
        Krho(ndx_e:nfx_e,1,1)=0.0_wp
       Krhou(ndx_e:nfx_e,1,1)=0.0_wp
       Krhov(ndx_e:nfx_e,1,1)=0.0_wp
       Krhow(ndx_e:nfx_e,1,1)=0.0_wp
       Krhoe(ndx_e:nfx_e,1,1)=0.0_wp
    endif
    ! Wall BC at kmax
    ! ---------------
    if (is_bc_wall(3,2)) then
        Krho(ndx_e:nfx_e,1,nz)=0.0_wp
       Krhou(ndx_e:nfx_e,1,nz)=0.0_wp
       Krhov(ndx_e:nfx_e,1,nz)=0.0_wp
       Krhow(ndx_e:nfx_e,1,nz)=0.0_wp
       Krhoe(ndx_e:nfx_e,1,nz)=0.0_wp
    endif

    ! Compute derivatives along y
    ! ===========================
    do k=1,nz
       do i=ndx_c,nfx_c
          duy(i,1,k)= ( a04(1)*uu(i,1  ,k)+a04(2)*uu(i,1+1,k) &
                       +a04(3)*uu(i,1+2,k)+a04(4)*uu(i,1+3,k) &
                       +a04(5)*uu(i,1+4,k) )*x_ksi_v(i,1)*ijacob_v(i,1)
          dvy(i,1,k)= ( a04(1)*vv(i,1  ,k)+a04(2)*vv(i,1+1,k) &
                       +a04(3)*vv(i,1+2,k)+a04(4)*vv(i,1+3,k) &
                       +a04(5)*vv(i,1+4,k) )*x_ksi_v(i,1)*ijacob_v(i,1)
          dwy(i,1,k)= ( a04(1)*ww(i,1  ,k)+a04(2)*ww(i,1+1,k) &
                       +a04(3)*ww(i,1+2,k)+a04(4)*ww(i,1+3,k) &
                       +a04(5)*ww(i,1+4,k) )*x_ksi_v(i,1)*ijacob_v(i,1)
          dpy(i,k) =  ( a04(1)*prs(i,1  ,k)+a04(2)*prs(i,1+1,k) &
                       +a04(3)*prs(i,1+2,k)+a04(4)*prs(i,1+3,k) &
                       +a04(5)*prs(i,1+4,k) )*x_ksi_v(i,1)*ijacob_v(i,1)
          dry(i,k) =  ( a04(1)*rho_n(i,1  ,k)+a04(2)*rho_n(i,1+1,k) &
                       +a04(3)*rho_n(i,1+2,k)+a04(4)*rho_n(i,1+3,k) &
                       +a04(5)*rho_n(i,1+4,k) )*x_ksi_v(i,1)*ijacob_v(i,1)
       enddo
    enddo

    ! LODI characteristics in normal direction
    ! ========================================
    do k=1,nz
       do i=ndx_c,nfx_c

          ! Compute characteristic amplitudes
          ! ---------------------------------
          ! carac ac at v-c
          if ((vv(i,1,k)-c_(i,1,k)).ge.0.0_wp) then
             L1=0.0_wp
          else
             L1=(vv(i,1,k)-c_(i,1,k))*(dpy(i,k)-rho_n(i,1,k)*c_(i,1,k)*dvy(i,1,k))
          endif
          ! carac ac at v+c
          if ((vv(i,1,k)+c_(i,1,k)).ge.0.0_wp) then
             L5=0.0_wp
          else
             L5=(vv(i,1,k)+c_(i,1,k))*(dpy(i,k)+rho_n(i,1,k)*c_(i,1,k)*dvy(i,1,k))
          endif
          ! carac at v
          if (vv(i,1,k).ge.0.0_wp) then
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp
          else
             L2= vv(i,1,k)*duy(i,1,k)
             L3=-vv(i,1,k)*(dpy(i,k)-c_(i,1,k)**2*dry(i,k))
             L4= vv(i,1,k)*dwy(i,1,k)
          endif

          ! Time derivatives for primitive variables
          ! ----------------------------------------
          pt(i,k)=0.5_wp*(L5+L1)
          rt(i,k)=(pt(i,k)+L3)/c_(i,1,k)**2
          ut(i,k)=L2
          vt(i,k)=0.5_wp*(L5-L1)/(rho_n(i,1,k)*c_(i,1,k))
          wt(i,k)=L4

          ! Update fluxes at each RK step
          ! -----------------------------
          cp=cpcalc_tro(Tmp(i,1,k),rho_n(i,1,k))
          av=avcalc_tro(Tmp(i,1,k),rho_n(i,1,k))
          Krho(i,1,k) =rt(i,k)
          Krhou(i,1,k)=rho_n(i,1,k)*ut(i,k) + uu(i,1,k)*rt(i,k)
          Krhov(i,1,k)=rho_n(i,1,k)*vt(i,k) + vv(i,1,k)*rt(i,k)
          Krhow(i,1,k)=rho_n(i,1,k)*wt(i,k) + ww(i,1,k)*rt(i,k)
          Krhoe(i,1,k)=cp/av*(pt(i,k)/c_(i,1,k)**2 - rt(i,k)) &
               + (rhoe_n(i,1,k)+prs(i,1,k))/rho_n(i,1,k)*rt(i,k) &
               + rho_n(i,1,k)*(uu(i,1,k)*ut(i,k)+vv(i,1,k)*vt(i,k)+ww(i,1,k)*wt(i,k))
       enddo
    enddo

  end subroutine bc_charac_jmin

  !===============================================================================
  subroutine bc_charac_jmax
  !===============================================================================
    !> Characteristic BC: boundary condition at jmax (top) - Cartesian version -
  !===============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer  :: i,k
    real(wp), dimension(nx,nz) :: rt,ut,vt,wt,pt
    real(wp), dimension(nx,nz) :: dry,dpy
    ! ---------------------------------------------------------------------------

    ! Index of top boundary: j=ny

    ! Wall condition applied (different from Tam&Dong)
    ! ======================
    ! Wall BC at imin
    ! ---------------
    if (is_bc_wall(1,1)) then
        Krho(1,ny,ndz_e:nfz_e)=0.0_wp
       Krhou(1,ny,ndz_e:nfz_e)=0.0_wp
       Krhov(1,ny,ndz_e:nfz_e)=0.0_wp
       Krhow(1,ny,ndz_e:nfz_e)=0.0_wp
       Krhoe(1,ny,ndz_e:nfz_e)=0.0_wp
    endif
    ! Wall BC at imax
    ! ---------------
    if (is_bc_wall(1,2)) then
        Krho(nx,ny,ndz_e:nfz_e)=0.0_wp
       Krhou(nx,ny,ndz_e:nfz_e)=0.0_wp
       Krhov(nx,ny,ndz_e:nfz_e)=0.0_wp
       Krhow(nx,ny,ndz_e:nfz_e)=0.0_wp
       Krhoe(nx,ny,ndz_e:nfz_e)=0.0_wp
    endif
    ! Wall BC at kmin
    ! ---------------
    if (is_bc_wall(3,1)) then
        Krho(ndx_e:nfx_e,ny,1)=0.0_wp
       Krhou(ndx_e:nfx_e,ny,1)=0.0_wp
       Krhov(ndx_e:nfx_e,ny,1)=0.0_wp
       Krhow(ndx_e:nfx_e,ny,1)=0.0_wp
       Krhoe(ndx_e:nfx_e,ny,1)=0.0_wp
    endif
    ! Wall BC at kmax
    ! ---------------
    if (is_bc_wall(3,2)) then
        Krho(ndx_e:nfx_e,ny,nz)=0.0_wp
       Krhou(ndx_e:nfx_e,ny,nz)=0.0_wp
       Krhov(ndx_e:nfx_e,ny,nz)=0.0_wp
       Krhow(ndx_e:nfx_e,ny,nz)=0.0_wp
       Krhoe(ndx_e:nfx_e,ny,nz)=0.0_wp
    endif

    ! Compute derivatives along y
    ! ===========================
    do k=1,nz
       do i=ndx_c,nfx_c
          duy(i,ny,k)= ( a40(5)*uu(i,ny-4,k)+a40(4)*uu(i,ny-3,k) &
                        +a40(3)*uu(i,ny-2,k)+a40(2)*uu(i,ny-1,k) &
                        +a40(1)*uu(i,ny  ,k) )*x_ksi_v(i,ny)*ijacob_v(i,ny)
          dvy(i,ny,k)= ( a40(5)*vv(i,ny-4,k)+a40(4)*vv(i,ny-3,k) &
                        +a40(3)*vv(i,ny-2,k)+a40(2)*vv(i,ny-1,k) &
                        +a40(1)*vv(i,ny  ,k) )*x_ksi_v(i,ny)*ijacob_v(i,ny)
          dwy(i,ny,k)= ( a40(5)*ww(i,ny-4,k)+a40(4)*ww(i,ny-3,k) &
                        +a40(3)*ww(i,ny-2,k)+a40(2)*ww(i,ny-1,k) &
                        +a40(1)*ww(i,ny  ,k) )*x_ksi_v(i,ny)*ijacob_v(i,ny)
          dpy(i,k)  =  ( a40(5)*prs(i,ny-4,k)+a40(4)*prs(i,ny-3,k) &
                        +a40(3)*prs(i,ny-2,k)+a40(2)*prs(i,ny-1,k) &
                        +a40(1)*prs(i,ny  ,k) )*x_ksi_v(i,ny)*ijacob_v(i,ny)
          dry(i,k)  =  ( a40(5)*rho_n(i,ny-4,k)+a40(4)*rho_n(i,ny-3,k) &
                        +a40(3)*rho_n(i,ny-2,k)+a40(2)*rho_n(i,ny-1,k) &
                        +a40(1)*rho_n(i,ny  ,k) )*x_ksi_v(i,ny)*ijacob_v(i,ny)
       enddo
    enddo

    ! LODI characteristics in normal direction
    ! ========================================
    do k=1,nz
       do i=ndx_c,nfx_c

          ! Compute characteristic amplitudes
          ! ---------------------------------
          ! carac ac at v-c
          if ((vv(i,ny,k)-c_(i,ny,k)).le.0.0_wp) then
             L1=0.0_wp
          else
             L1=(vv(i,ny,k)-c_(i,ny,k))*(dpy(i,k)-rho_n(i,ny,k)*c_(i,ny,k)*dvy(i,ny,k))
          endif
          ! carac ac at v+c
          if ((vv(i,ny,k)+c_(i,ny,k)).le.0.0_wp) then
             L5=0.0_wp
          else
             L5=(vv(i,ny,k)+c_(i,ny,k))*(dpy(i,k)+rho_n(i,ny,k)*c_(i,ny,k)*dvy(i,ny,k))
          endif
          ! carac at v
          if (vv(i,ny,k).le.0.0_wp) then
             L2=0.0_wp
             L3=0.0_wp
             L4=0.0_wp
          else
             L2= vv(i,ny,k)*duy(i,ny,k)
             L3=-vv(i,ny,k)*(dpy(i,k)-c_(i,ny,k)**2*dry(i,k))
             L4= vv(i,ny,k)*dwy(i,ny,k)
          endif

          ! Time derivatives for primitive variables
          ! ----------------------------------------
          pt(i,k)=0.5_wp*(L5+L1)
          rt(i,k)=(pt(i,k)+L3)/c_(i,ny,k)**2
          ut(i,k)=L2
          vt(i,k)=0.5_wp*(L5-L1)/(rho_n(i,ny,k)*c_(i,ny,k))
          wt(i,k)=L4

          ! Update fluxes at each RK step
          ! -----------------------------
          cp=cpcalc_tro(Tmp(i,ny,k),rho_n(i,ny,k))
          av=avcalc_tro(Tmp(i,ny,k),rho_n(i,ny,k))
          Krho(i,ny,k)=rt(i,k)
          Krhou(i,ny,k)= rho_n(i,ny,k)*ut(i,k) + uu(i,ny,k)*rt(i,k)
          Krhov(i,ny,k)= rho_n(i,ny,k)*vt(i,k) + vv(i,ny,k)*rt(i,k)
          Krhow(i,ny,k)= rho_n(i,ny,k)*wt(i,k) + ww(i,ny,k)*rt(i,k)
          Krhoe(i,ny,k)= cp/av*(pt(i,k)/c_(i,ny,k)**2 - rt(i,k)) &
               + (rhoe_n(i,ny,k)+prs(i,ny,k))/rho_n(i,ny,k)*rt(i,k) &
               + rho_n(i,ny,k)*(uu(i,ny,k)*ut(i,k)+vv(i,ny,k)*vt(i,k)+ww(i,ny,k)*wt(i,k))
       enddo
    enddo

  end subroutine bc_charac_jmax

  !===============================================================================
  subroutine bc_charac_kmax
  !===============================================================================
    !> Characteristic BC: boundary condition at kmax (back) - Cartesian version -
  !===============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer  :: i,j,k
    ! ---------------------------------------------------------------------------

    ! LODI characteristics in normal direction
    ! ========================================
    k=1
    do j=1,ny
       do i=ndx_c,nfx_c
          Krho(i,j,k) =0.0_wp
          Krhou(i,j,k)=0.0_wp
          Krhov(i,j,k)=0.0_wp
          Krhow(i,j,k)=0.0_wp
          Krhoe(i,j,k)=0.0_wp
       enddo
    enddo

  end subroutine bc_charac_kmax

  !===============================================================================
  subroutine bc_supersonic_inlet
  !===============================================================================
    !> supersonic inlet: impose rhoin_ref,.. at imin (left)
  !===============================================================================
    use mod_RFM
    use mod_time ! for: deltat,ck
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: j,k
    !-------------------------------------------------------------------------
    real(wp) :: alpha
    real(wp), dimension(ny,nz) :: ut_in,vt_in,wt_in
    ! ---------------------------------------------------------------------------

    ! time at RK stage
    ! ================
    alpha=ck(irk)*deltat

    if (is_RFM) then ! add eigenmodes

       ! compute RFM disturbances
       ! ------------------------
       call disturb_inlet_RFM_charac(ut_in,vt_in,wt_in)

       do k=1,nz
          do j=1,ny

             !if ((k==1).and.(j==10)) print *,alpha*rho_n(1,j,k)*ut_in(j,k)
             
             ! update conservative variables
             ! -----------------------------
              rho(1,j,k)= BC_face(1,1)%Uref(j,k,1)
             rhou(1,j,k)= BC_face(1,1)%Uref(j,k,7) + alpha*rho_n(1,j,k)*ut_in(j,k)*20.
             rhov(1,j,k)= BC_face(1,1)%Uref(j,k,8) + alpha*rho_n(1,j,k)*vt_in(j,k)*20.
             rhow(1,j,k)= BC_face(1,1)%Uref(j,k,9) + alpha*rho_n(1,j,k)*wt_in(j,k)*20.
             ! *****************************
             ! /!\ temporarily only for PFG
             ! *****************************
             rhoe(1,j,k)= BC_face(1,1)%Uref(j,k,10) + alpha*( &
                  +rhou_n(1,j,k)*ut_in(j,k)*20.+rhov_n(1,j,k)*vt_in(j,k)*20.+rhow_n(1,j,k)*wt_in(j,k)*20. )
             
              Krho(1,j,k)=0.0_wp
             Krhou(1,j,k)=0.0_wp
             Krhov(1,j,k)=0.0_wp
             Krhow(1,j,k)=0.0_wp
             Krhoe(1,j,k)=0.0_wp
          enddo
       enddo
    else

       do k=1,nz
          do j=1,ny
              rho_n(1,j,k)= BC_face(1,1)%Uref(j,k,1)
             rhou_n(1,j,k)= BC_face(1,1)%Uref(j,k,7)
             rhov_n(1,j,k)= BC_face(1,1)%Uref(j,k,8)
             rhow_n(1,j,k)= BC_face(1,1)%Uref(j,k,9)
             rhoe_n(1,j,k)= BC_face(1,1)%Uref(j,k,10)
          enddo
       enddo

    endif

  end subroutine bc_supersonic_inlet

end module mod_charac
