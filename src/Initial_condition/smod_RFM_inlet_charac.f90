!===============================================================================
submodule (mod_RFM) smod_RFM_charac
!===============================================================================
  !> author: XG, AB
  !> date: Feb 2024 (AB), Nov 2024 (XG), Feb 2025 (XG)
  !> Generation of Random Fourier Modes (RFM)
  !> Injection in characteristic BCs [only for imin]
!=============================================================================== 

contains

  !===============================================================================
  module subroutine disturb_inlet_RFM_charac(ut_in,vt_in,wt_in)
  !===============================================================================
    !> Impose RFM disturbances at inlet (for charac BCs)
  !===============================================================================
    use mod_time
    implicit none
    ! ----------------------------------------------------------------------------
    ! RFM disturbances
    real(wp), dimension(ny,nz), intent(out) :: ut_in,vt_in,wt_in
    ! ----------------------------------------------------------------------------
    ! local var
    integer :: j,k,nm,nr
    real(wp) :: trk,fy
    real(wp) :: phase,dsphase
    real(wp) :: xs,ys,zs ! scaled cooordinates
    real(wp) :: s1,s2,s3 ! modified direction for inverter
    ! time derivative of scaled velocity components
    real(wp) :: dusdt,dvsdt,dwsdt
    ! ----------------------------------------------------------------------------

    ! Initializations
    ! ===============
    ut_in=0.0_wp
    vt_in=0.0_wp
    wt_in=0.0_wp

    ! physical time at current RK stage
    ! ---------------------------------
    trk=time+ck(irk)*deltat

    ! ===================
    ! I/ Injection of FST
    ! ===================
    if (is_RFM_FST) then
       
       ! Construct turbulent stochastic field
       ! ------------------------------------
       if (anisotropy=='S') then
          do k=1,nz
             do j=ndy_c,nfy_c
                ! scaled coordinates: x_scaled=R^T x
                xs= (xc(1,j)-u_m*trk)*vr(1,1,j)+(yc(1,j)-v_m*trk)*vr(2,1,j)+(z(k)-w_m*trk)*vr(3,1,j)
                ys= (xc(1,j)-u_m*trk)*vr(1,2,j)+(yc(1,j)-v_m*trk)*vr(2,2,j)+(z(k)-w_m*trk)*vr(3,2,j)
                zs= (xc(1,j)-u_m*trk)*vr(1,3,j)+(yc(1,j)-v_m*trk)*vr(2,3,j)+(z(k)-w_m*trk)*vr(3,3,j)

                ! summation over modes for scaled velocity components
                dusdt= 0.0_wp
                dvsdt= 0.0_wp
                dwsdt= 0.0_wp
                do nm=1,Nmode
                   phase = xk1s(nm,j)*xs+xk2s(nm,j)*ys+xk3s(nm,j)*zs+omn(nm)*trk+psi(nm)
                   dsphase=(omn(nm)-xk1(nm)*u_m-xk2(nm)*v_m-xk3(nm)*w_m)*sin(phase)

                   dusdt= dusdt - dsphase*sigma1s(nm,j)
                   dvsdt= dvsdt - dsphase*sigma2s(nm,j)
                   dwsdt= dwsdt - dsphase*sigma3s(nm,j)
                enddo

                ! retrieve anisotropic field from scaled velocity field: u= R u_scaled
                ut_in(j,k)= dusdt*vr(1,1,j) + dvsdt*vr(1,2,j) + dwsdt*vr(1,3,j)
                vt_in(j,k)= dusdt*vr(2,1,j) + dvsdt*vr(2,2,j) + dwsdt*vr(2,3,j)
                wt_in(j,k)= dusdt*vr(3,1,j) + dvsdt*vr(3,2,j) + dwsdt*vr(3,3,j)
             enddo
          enddo
       else
          do k=1,nz
             do j=ndy_c,nfy_c
                ! summation over modes
                do nm=1,Nmode
                   phase = xk1(nm)*(xc(1,j)-u_m*trk) &
                         + xk2(nm)*(yc(1,j)-v_m*trk) &
                         + xk3(nm)*(z(k)-w_m*trk) + omn(nm)*trk + psi(nm)
                   dsphase=(omn(nm)-xk1(nm)*u_m-xk2(nm)*v_m-xk3(nm)*w_m)*sin(phase)

                   ut_in(j,k)= ut_in(j,k)-dsphase*sigma1(nm)
                   vt_in(j,k)= vt_in(j,k)-dsphase*sigma2(nm)
                   wt_in(j,k)= wt_in(j,k)-dsphase*sigma3(nm)
                enddo
             enddo
          enddo
       endif

       ! Apply weighting function
       ! ------------------------
       if ((anisotropy=='W').and.(coord(2)==0)) then
          ! add linear damping close to the wall
          do k=1,nz
             fy= (y(j)-y(1))/(y(6)-y(1))
             do j=ndy_c,5
                ut_in(j,k)= ut_in(j,k)*u_rms(j)*fy
                vt_in(j,k)= vt_in(j,k)*v_rms(j)*fy
                wt_in(j,k)= wt_in(j,k)*w_rms(j)*fy
             enddo
          enddo
          ! multiply by rms profiles
          do k=1,nz
             do j=ndy_c,nfy_c
                ut_in(j,k)= ut_in(j,k)*u_rms(j)
                vt_in(j,k)= vt_in(j,k)*v_rms(j)
                wt_in(j,k)= wt_in(j,k)*w_rms(j)
             enddo
          enddo
       elseif (anisotropy=='W') then
          ! multiply by rms profiles
          do k=1,nz
             do j=ndy_c,nfy_c
                ut_in(j,k)= ut_in(j,k)*u_rms(j)
                vt_in(j,k)= vt_in(j,k)*v_rms(j)
                wt_in(j,k)= wt_in(j,k)*w_rms(j)
             enddo
          enddo
       endif
       
       ! Apply damping coefficients
       ! --------------------------
       if (is_damping) then
          do k=1,nz
             do j=ndy_c,nfy_c
                ut_in(j,k)= ut_in(j,k)*damping_coeff(j)
                vt_in(j,k)= vt_in(j,k)*damping_coeff(j)
                wt_in(j,k)= wt_in(j,k)*damping_coeff(j)
             enddo
          enddo
       endif

    endif

    ! ====================
    ! II/ Injection of TBL
    ! ====================
    do nr=1,n_TBL_RFM
       if (is_RFM_TBL(nr)) then
          
          if (anisotropy=='S') then
             do k=1,nz
                do j=1,ny
                   ! scaled coordinates: x_scaled=R^T x
                   xs= (xc(1,j)-u_m_TBL*trk)*TBL(nr)%vr(1,1,j) &
                        +(yc(1,j)-v_m_TBL*trk)*TBL(nr)%vr(2,1,j) &
                        +( z(k)  -w_m_TBL*trk)*TBL(nr)%vr(3,1,j)
                   ys= (xc(1,j)-u_m_TBL*trk)*TBL(nr)%vr(1,2,j) &
                        +(yc(1,j)-v_m_TBL*trk)*TBL(nr)%vr(2,2,j) &
                        +( z(k)  -w_m_TBL*trk)*TBL(nr)%vr(3,2,j)
                   zs= (xc(1,j)-u_m_TBL*trk)*TBL(nr)%vr(1,3,j) &
                        +(yc(1,j)-v_m_TBL*trk)*TBL(nr)%vr(2,3,j) &
                        +( z(k)  -w_m_TBL*trk)*TBL(nr)%vr(3,3,j)     

                   ! summation over modes for scaled velocity components
                   dusdt=0.0_wp
                   dvsdt=0.0_wp
                   dwsdt=0.0_wp
                   do nm=1,Nmode
                      phase= TBL(nr)%k1(nm,j)*xs&
                            +TBL(nr)%k2(nm,j)*ys&
                            +TBL(nr)%k3(nm,j)*zs+TBL(nr)%psi(nm)+TBL(nr)%omn(nm)*trk
                      dsphase=(TBL(nr)%omn(nm)-(TBL(nr)%k1(nm,j)*TBL(nr)%vr(1,1,j) &
                              +TBL(nr)%k2(nm,j)*TBL(nr)%vr(1,2,j) &
                              +TBL(nr)%k3(nm,j)*TBL(nr)%vr(1,3,j))*u_m_TBL)*sin(phase)

                      dusdt= dusdt-dsphase*TBL(nr)%sig1(nm,j)
                      dvsdt= dvsdt-dsphase*TBL(nr)%sig2(nm,j)
                      dwsdt= dwsdt-dsphase*TBL(nr)%sig3(nm,j)
                   enddo

                   ! retrieve anisotropic field from scaled velocity field: u= R u_scaled
                   ut_in(j,k)=dusdt*TBL(nr)%vr(1,1,j)+dvsdt*TBL(nr)%vr(1,2,j)+dwsdt*TBL(nr)%vr(1,3,j)
                   vt_in(j,k)=dusdt*TBL(nr)%vr(2,1,j)+dvsdt*TBL(nr)%vr(2,2,j)+dwsdt*TBL(nr)%vr(2,3,j)
                   wt_in(j,k)=dusdt*TBL(nr)%vr(3,1,j)+dvsdt*TBL(nr)%vr(3,2,j)+dwsdt*TBL(nr)%vr(3,3,j) 
                enddo
             enddo
          elseif (anisotropy=='C') then
             
             ! b/ Lund scaling + Inverter version [Guo et al]
             ! ==================================
             if (opt_chol==2) then
                
                if (twolayer_RFM) then
                   ! initialization
                   ut_in=0.0_wp
                   vt_in=0.0_wp
                   wt_in=0.0_wp
                   do k=1,nz
                      do j=1,ny
                         ! summation over modes
                         ! --------------------
                         do nm=1,Nmode
                            ! inner layer
                            ! ----------
                            phase=TBL(nr)%xk1i(nm)*(xc(1,j)-um_i_TBL*trk) &
                                 +TBL(nr)%xk2i(nm)*(yc(1,j)-vm_i_TBL*trk) &
                                 +TBL(nr)%xk3i(nm)*( z(k)  -wm_i_TBL*trk)+TBL(nr)%psi(nm)
                            dsphase=-(TBL(nr)%xk1i(nm)*um_i_TBL &
                                 +TBL(nr)%xk2i(nm)*vm_i_TBL &
                                 +TBL(nr)%xk3i(nm)*wm_i_TBL)*sin(phase)

                            ! modified direction vector
                            s1=TBL(nr)%sig1i(nm,j)*Li(1,1,j) &
                                 +TBL(nr)%sig2i(nm,j)*Li(1,2,j) &
                                 +TBL(nr)%sig3i(nm,j)*Li(1,3,j)
                            s2=TBL(nr)%sig1i(nm,j)*Li(2,1,j) &
                                 +TBL(nr)%sig2i(nm,j)*Li(2,2,j) &
                                 +TBL(nr)%sig3i(nm,j)*Li(2,3,j)
                            s3=TBL(nr)%sig1i(nm,j)*Li(3,1,j) &
                                 +TBL(nr)%sig2i(nm,j)*Li(3,2,j) &
                                 +TBL(nr)%sig3i(nm,j)*Li(3,3,j)

                            ! velocity field
                            ut_in(j,k)=ut_in(j,k)-dsphase*s1*fc1(j)
                            vt_in(j,k)=vt_in(j,k)-dsphase*s2*fc2(j)
                            wt_in(j,k)=wt_in(j,k)-dsphase*s3*fc3(j)

                            ! outer layer
                            ! -----------
                            phase=TBL(nr)%xk1o(nm)*(xc(1,j)-um_o_TBL*trk) &
                                 +TBL(nr)%xk2o(nm)*(yc(1,j)-vm_o_TBL*trk) &
                                 +TBL(nr)%xk3o(nm)*( z(k)  -wm_o_TBL*trk)+TBL(nr)%psi(nm)
                            dsphase=-(TBL(nr)%xk1o(nm)*um_o_TBL &
                                 +TBL(nr)%xk2o(nm)*vm_o_TBL &
                                 +TBL(nr)%xk3o(nm)*wm_o_TBL)*sin(phase)

                            ! modified direction vector
                            s1=TBL(nr)%sig1o(nm,j)*Lo(1,1,j) &
                                 +TBL(nr)%sig2o(nm,j)*Lo(1,2,j) &
                                 +TBL(nr)%sig3o(nm,j)*Lo(1,3,j)
                            s2=TBL(nr)%sig1o(nm,j)*Lo(2,1,j) &
                                 +TBL(nr)%sig2o(nm,j)*Lo(2,2,j) &
                                 +TBL(nr)%sig3o(nm,j)*Lo(2,3,j)
                            s3=TBL(nr)%sig1o(nm,j)*Lo(3,1,j) &
                                 +TBL(nr)%sig2o(nm,j)*Lo(3,2,j) &
                                 +TBL(nr)%sig3o(nm,j)*Lo(3,3,j)

                            ! velocity field
                            ut_in(j,k)=ut_in(j,k)-dsphase*s1*fc1(j)
                            vt_in(j,k)=vt_in(j,k)-dsphase*s2*fc2(j)
                            wt_in(j,k)=wt_in(j,k)-dsphase*s3*fc3(j)
                         enddo
                      enddo
                   enddo
                else
                   ! initialization
                   ut_in=0.0_wp
                   vt_in=0.0_wp
                   wt_in=0.0_wp
                   do k=1,nz
                      do j=1,ny
                         ! summation over modes
                         ! --------------------
                         do nm=1,Nmode
                            phase=TBL(nr)%xk1(nm)*(xc(1,j)-u_m_TBL*trk) &
                                 +TBL(nr)%xk2(nm)*(yc(1,j)-v_m_TBL*trk) &
                                 +TBL(nr)%xk3(nm)*(z(k)-w_m_TBL*trk)+TBL(nr)%psi(nm)
                            dsphase=-(TBL(nr)%xk1(nm)*u_m_TBL &
                                 +TBL(nr)%xk2(nm)*v_m_TBL &
                                 +TBL(nr)%xk3(nm)*w_m_TBL)*sin(phase)

                            ! modified direction vector
                            s1=TBL(nr)%sig1(nm,j)*Lij(1,1,j) &
                                 +TBL(nr)%sig2(nm,j)*Lij(1,2,j) &
                                 +TBL(nr)%sig3(nm,j)*Lij(1,3,j)
                            s2=TBL(nr)%sig1(nm,j)*Lij(2,1,j) &
                                 +TBL(nr)%sig2(nm,j)*Lij(2,2,j) &
                                 +TBL(nr)%sig3(nm,j)*Lij(2,3,j)
                            s3=TBL(nr)%sig1(nm,j)*Lij(3,1,j) &
                                 +TBL(nr)%sig2(nm,j)*Lij(3,2,j) &
                                 +TBL(nr)%sig3(nm,j)*Lij(3,3,j)

                            ! velocity field
                            ut_in(j,k)=ut_in(j,k)-dsphase*s1
                            vt_in(j,k)=vt_in(j,k)-dsphase*s2
                            wt_in(j,k)=wt_in(j,k)-dsphase*s3
                         enddo
                      enddo
                   enddo
                endif
             endif
          endif
          
       endif
    enddo
        
  end subroutine disturb_inlet_RFM_charac

  !===============================================================================
  module subroutine disturb_inlet_RFM_charac2(u_in,v_in,w_in)
  !===============================================================================
    !> Impose RFM disturbances at inlet (for charac BCs)
  !===============================================================================
    use mod_time
    implicit none
    ! ----------------------------------------------------------------------------
    ! RFM disturbances
    real(wp), dimension(ny,nz), intent(out) :: u_in,v_in,w_in
    ! ----------------------------------------------------------------------------
    ! local var
    integer :: j,k,nm,nr
    real(wp) :: trk,fy
    real(wp) :: phase,cphase
    real(wp) :: xs,ys,zs ! scaled cooordinates
    real(wp) :: s1,s2,s3 ! modified direction for inverter
    ! time derivative of scaled velocity components
    real(wp) :: us,vs,ws
    ! ----------------------------------------------------------------------------

    ! Initializations
    ! ===============
    u_in=0.0_wp
    v_in=0.0_wp
    w_in=0.0_wp

    ! physical time at current RK stage
    ! ---------------------------------
    trk=time+ck(irk)*deltat

    ! ===================
    ! I/ Injection of FST
    ! ===================
    if (is_RFM_FST) then
       
       ! Construct turbulent stochastic field
       ! ------------------------------------
       if (anisotropy=='S') then
          do k=1,nz
             do j=ndy_c,nfy_c
                ! scaled coordinates: x_scaled=R^T x
                xs= (xc(1,j)-u_m*trk)*vr(1,1,j)+(yc(1,j)-v_m*trk)*vr(2,1,j)+(z(k)-w_m*trk)*vr(3,1,j)
                ys= (xc(1,j)-u_m*trk)*vr(1,2,j)+(yc(1,j)-v_m*trk)*vr(2,2,j)+(z(k)-w_m*trk)*vr(3,2,j)
                zs= (xc(1,j)-u_m*trk)*vr(1,3,j)+(yc(1,j)-v_m*trk)*vr(2,3,j)+(z(k)-w_m*trk)*vr(3,3,j)

                ! summation over modes for scaled velocity components
                us= 0.0_wp
                vs= 0.0_wp
                ws= 0.0_wp
                do nm=1,Nmode
                   phase = xk1s(nm,j)*xs+xk2s(nm,j)*ys+xk3s(nm,j)*zs+omn(nm)*trk+psi(nm)
                   cphase=cos(phase)

                   us= us-cphase*sigma1s(nm,j)
                   vs= vs-cphase*sigma2s(nm,j)
                   ws= ws-cphase*sigma3s(nm,j)
                enddo

                ! retrieve anisotropic field from scaled velocity field: u= R u_scaled
                u_in(j,k)= us*vr(1,1,j) + vs*vr(1,2,j) + ws*vr(1,3,j)
                v_in(j,k)= us*vr(2,1,j) + vs*vr(2,2,j) + ws*vr(2,3,j)
                w_in(j,k)= us*vr(3,1,j) + vs*vr(3,2,j) + ws*vr(3,3,j)
             enddo
          enddo
       else
          do k=1,nz
             do j=ndy_c,nfy_c
                ! summation over modes
                do nm=1,Nmode
                   phase = xk1(nm)*(xc(1,j)-u_m*trk) &
                        + xk2(nm)*(yc(1,j)-v_m*trk) &
                        + xk3(nm)*(z(k)-w_m*trk) + omn(nm)*trk + psi(nm)
                   cphase=cos(phase)

                   u_in(j,k)= u_in(j,k)-cphase*sigma1(nm)
                   v_in(j,k)= v_in(j,k)-cphase*sigma2(nm)
                   w_in(j,k)= w_in(j,k)-cphase*sigma3(nm)
                enddo
             enddo
          enddo
       endif

       ! Apply weighting function
       ! ------------------------
       if ((anisotropy=='W').and.(coord(2)==0)) then
          ! add linear damping close to the wall
          do k=1,nz
             fy= (y(j)-y(1))/(y(6)-y(1))
             do j=ndy_c,5
                u_in(j,k)= u_in(j,k)*u_rms(j)*fy
                v_in(j,k)= v_in(j,k)*v_rms(j)*fy
                w_in(j,k)= w_in(j,k)*w_rms(j)*fy
             enddo
          enddo
          ! multiply by rms profiles
          do k=1,nz
             do j=ndy_c,nfy_c
                u_in(j,k)= u_in(j,k)*u_rms(j)
                v_in(j,k)= v_in(j,k)*v_rms(j)
                w_in(j,k)= w_in(j,k)*w_rms(j)
             enddo
          enddo
       elseif (anisotropy=='W') then
          ! multiply by rms profiles
          do k=1,nz
             do j=ndy_c,nfy_c
                u_in(j,k)= u_in(j,k)*u_rms(j)
                v_in(j,k)= v_in(j,k)*v_rms(j)
                w_in(j,k)= w_in(j,k)*w_rms(j)
             enddo
          enddo
       endif
       
       ! Apply damping coefficients
       ! --------------------------
       if (is_damping) then
          do k=1,nz
             do j=ndy_c,nfy_c
                u_in(j,k)= u_in(j,k)*damping_coeff(j)
                v_in(j,k)= v_in(j,k)*damping_coeff(j)
                w_in(j,k)= w_in(j,k)*damping_coeff(j)
             enddo
          enddo
       endif

    endif

    ! ====================
    ! II/ Injection of TBL
    ! ====================
    do nr=1,n_TBL_RFM
       if (is_RFM_TBL(nr)) then
          
          if (anisotropy=='S') then
             do k=1,nz
                do j=1,ny
                   ! scaled coordinates: x_scaled=R^T x
                   xs= (xc(1,j)-u_m_TBL*trk)*TBL(nr)%vr(1,1,j) &
                        +(yc(1,j)-v_m_TBL*trk)*TBL(nr)%vr(2,1,j) &
                        +( z(k)  -w_m_TBL*trk)*TBL(nr)%vr(3,1,j)
                   ys= (xc(1,j)-u_m_TBL*trk)*TBL(nr)%vr(1,2,j) &
                        +(yc(1,j)-v_m_TBL*trk)*TBL(nr)%vr(2,2,j) &
                        +( z(k)  -w_m_TBL*trk)*TBL(nr)%vr(3,2,j)
                   zs= (xc(1,j)-u_m_TBL*trk)*TBL(nr)%vr(1,3,j) &
                        +(yc(1,j)-v_m_TBL*trk)*TBL(nr)%vr(2,3,j) &
                        +( z(k)  -w_m_TBL*trk)*TBL(nr)%vr(3,3,j)     

                   ! summation over modes for scaled velocity components
                   us= 0.0_wp
                   vs= 0.0_wp
                   ws= 0.0_wp
                   do nm=1,Nmode
                      phase= TBL(nr)%k1(nm,j)*xs&
                           +TBL(nr)%k2(nm,j)*ys&
                           +TBL(nr)%k3(nm,j)*zs+TBL(nr)%psi(nm)+TBL(nr)%omn(nm)*trk
                      cphase=cos(phase)

                      us= us-cphase*TBL(nr)%sig1(nm,j)
                      vs= vs-cphase*TBL(nr)%sig2(nm,j)
                      ws= ws-cphase*TBL(nr)%sig3(nm,j)
                   enddo

                   ! retrieve anisotropic field from scaled velocity field: u= R u_scaled
                   u_in(j,k)= us*TBL(nr)%vr(1,1,j)+vs*TBL(nr)%vr(1,2,j)+ws*TBL(nr)%vr(1,3,j)
                   v_in(j,k)= us*TBL(nr)%vr(2,1,j)+vs*TBL(nr)%vr(2,2,j)+ws*TBL(nr)%vr(2,3,j)
                   w_in(j,k)= us*TBL(nr)%vr(3,1,j)+vs*TBL(nr)%vr(3,2,j)+ws*TBL(nr)%vr(3,3,j) 
                enddo
             enddo
             
          elseif (anisotropy=='C') then
             
             ! b/ Lund scaling + Inverter version [Guo et al]
             ! ==================================
             if (opt_chol==2) then
                
                if (twolayer_RFM) then
                   ! initialization
                   u_in=0.0_wp
                   v_in=0.0_wp
                   w_in=0.0_wp
                   do k=1,nz
                      do j=1,ny
                         ! summation over modes
                         ! --------------------
                         do nm=1,Nmode
                            ! inner layer
                            ! -----------
                            phase=TBL(nr)%xk1i(nm)*(xc(1,j)-um_i_TBL*trk) &
                                 +TBL(nr)%xk2i(nm)*(yc(1,j)-vm_i_TBL*trk) &
                                 +TBL(nr)%xk3i(nm)*( z(k)  -wm_i_TBL*trk)+TBL(nr)%psi(nm)
                            phase=cos(phase)

                            ! modified direction vector
                            s1=TBL(nr)%sig1i(nm,j)*Li(1,1,j) &
                                 +TBL(nr)%sig2i(nm,j)*Li(1,2,j) &
                                 +TBL(nr)%sig3i(nm,j)*Li(1,3,j)
                            s2=TBL(nr)%sig1i(nm,j)*Li(2,1,j) &
                                 +TBL(nr)%sig2i(nm,j)*Li(2,2,j) &
                                 +TBL(nr)%sig3i(nm,j)*Li(2,3,j)
                            s3=TBL(nr)%sig1i(nm,j)*Li(3,1,j) &
                                 +TBL(nr)%sig2i(nm,j)*Li(3,2,j) &
                                 +TBL(nr)%sig3i(nm,j)*Li(3,3,j)

                            ! velocity field
                            u_in(j,k)=u_in(j,k)+phase*s1*fc1(j)
                            v_in(j,k)=v_in(j,k)+phase*s2*fc2(j)
                            w_in(j,k)=w_in(j,k)+phase*s3*fc3(j)

                            ! outer layer
                            ! -----------
                            phase=TBL(nr)%xk1o(nm)*(xc(1,j)-um_o_TBL*trk) &
                                 +TBL(nr)%xk2o(nm)*(yc(1,j)-vm_o_TBL*trk) &
                                 +TBL(nr)%xk3o(nm)*( z(k)  -wm_o_TBL*trk)+TBL(nr)%psi(nm)
                            phase=cos(phase)

                            ! modified direction vector
                            s1=TBL(nr)%sig1o(nm,j)*Lo(1,1,j) &
                                 +TBL(nr)%sig2o(nm,j)*Lo(1,2,j) &
                                 +TBL(nr)%sig3o(nm,j)*Lo(1,3,j)
                            s2=TBL(nr)%sig1o(nm,j)*Lo(2,1,j) &
                                 +TBL(nr)%sig2o(nm,j)*Lo(2,2,j) &
                                 +TBL(nr)%sig3o(nm,j)*Lo(2,3,j)
                            s3=TBL(nr)%sig1o(nm,j)*Lo(3,1,j) &
                                 +TBL(nr)%sig2o(nm,j)*Lo(3,2,j) &
                                 +TBL(nr)%sig3o(nm,j)*Lo(3,3,j)

                            ! velocity field
                            u_in(j,k)=u_in(j,k)+phase*s1*fc1(j)
                            v_in(j,k)=v_in(j,k)+phase*s2*fc2(j)
                            w_in(j,k)=w_in(j,k)+phase*s3*fc3(j)
                         enddo
                      enddo
                   enddo
                else
                   ! initialization
                   u_in=0.0_wp
                   v_in=0.0_wp
                   w_in=0.0_wp
                   do k=1,nz
                      do j=1,ny
                         ! summation over modes
                         ! --------------------
                         do nm=1,Nmode
                            phase=TBL(nr)%xk1(nm)*(xc(1,j)-u_m_TBL*trk) &
                                 +TBL(nr)%xk2(nm)*(yc(1,j)-v_m_TBL*trk) &
                                 +TBL(nr)%xk3(nm)*(z(k)-w_m_TBL*trk)+TBL(nr)%psi(nm)
                            phase=cos(phase)

                            ! modified direction vector
                            s1=TBL(nr)%sig1(nm,j)*Lij(1,1,j) &
                                 +TBL(nr)%sig2(nm,j)*Lij(1,2,j) &
                                 +TBL(nr)%sig3(nm,j)*Lij(1,3,j)
                            s2=TBL(nr)%sig1(nm,j)*Lij(2,1,j) &
                                 +TBL(nr)%sig2(nm,j)*Lij(2,2,j) &
                                 +TBL(nr)%sig3(nm,j)*Lij(2,3,j)
                            s3=TBL(nr)%sig1(nm,j)*Lij(3,1,j) &
                                 +TBL(nr)%sig2(nm,j)*Lij(3,2,j) &
                                 +TBL(nr)%sig3(nm,j)*Lij(3,3,j)

                            ! velocity field
                            u_in(j,k)=u_in(j,k)+phase*s1
                            v_in(j,k)=v_in(j,k)+phase*s2
                            w_in(j,k)=w_in(j,k)+phase*s3
                         enddo
                      enddo
                   enddo
                endif

             endif
          endif
          
       endif
    enddo
            
  end subroutine disturb_inlet_RFM_charac2

  !===============================================================================
  module subroutine disturb_inlet_RFM_turb(u_in,v_in,w_in)
  !===============================================================================
    !> Impose RFM disturbances at inlet (for turb BC)
  !===============================================================================
    use mod_time
    use warnstop ! <- for non-implemented cases
    implicit none
    ! ----------------------------------------------------------------------------
    ! RFM disturbances
    real(wp), dimension(ny,nz), intent(out) :: u_in,v_in,w_in
    ! ----------------------------------------------------------------------------
    ! local var
    integer :: j,k,nm
    real(wp) :: trk
    real(wp) :: phase,cphase
    ! ----------------------------------------------------------------------------

    ! Initializations
    ! ===============
    u_in=0.0_wp
    v_in=0.0_wp
    w_in=0.0_wp

    ! physical time at current RK stage
    ! ---------------------------------
    trk=time+ck(irk)*deltat

    ! Construct turbulent stochastic field
    ! ====================================
    if (anisotropy=='S') then
       call mpistop('Anisotropy not implemented for turb BC in disturb_inlet_RFM_turb (mod_RFM.f90)!',1)
    else
       do k=1,nz
          do j=ndy_c,nfy_c
             ! summation over modes
             do nm=1,Nmode
                phase= xk1(nm)*(xc(1,j)-u_m*trk) &
                     + xk2(nm)*(yc(1,j)-v_m*trk) &
                     + xk3(nm)*(  z(k) -w_m*trk) + omn(nm)*trk + psi(nm)
                cphase=cos(phase)

                u_in(j,k)= u_in(j,k)+cphase*sigma1(nm)
                v_in(j,k)= v_in(j,k)+cphase*sigma2(nm)
                w_in(j,k)= w_in(j,k)+cphase*sigma3(nm)
             enddo
          enddo
       enddo
    endif

    ! Apply damping coefficients
    ! ==========================
    if (is_damping) then
       do k=1,nz
          do j=ndy_c,nfy_c
             u_in(j,k)= u_in(j,k)*damping_coeff(j)
             v_in(j,k)= v_in(j,k)*damping_coeff(j)
             w_in(j,k)= w_in(j,k)*damping_coeff(j)
          enddo
       enddo
    endif

  end subroutine disturb_inlet_RFM_turb

end submodule smod_RFM_charac
