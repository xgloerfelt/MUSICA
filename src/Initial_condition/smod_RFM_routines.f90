!===============================================================================
submodule (mod_RFM) smod_RFM_routines
!===============================================================================
  !> author: XG & AB
  !> date: November 2024
  !> Generation of Random Fourier Modes (RFM)
  !> Generic initialization routines
!=============================================================================== 
  implicit none
  ! ------------------------------------------------------------------------------
  ! ------------------------------------------------------------------------------

contains

  !===============================================================================
  module subroutine RFM_compute_modes(ampl,Lf,ind)
  !===============================================================================
    !> 1/ Compute wavenumber bounds
    !> 2/ Compute wavenumber discretization
    !> 3/ Compute divergence-free stochastic variables: angles, directions, phase
    !>    and enforce periodicities
    !> 4/ Compute mode amplitudes from kinetic energy spectrum E(k)
    !> 5/ Compute pulsation of turbulence evolution
    !-----------------------------------------------------------------------------
    !  inputs: number of modes: Nmode
    !          wavenumber bounds and max: xkmin,xkmax,xkmx
    !          wavenumber distrib: kdist
    !          rms amplitude: ampl [INPUT var.]
    !          integral lengthscale: Lf [INPUT var.]
    ! options: is_init_modes: indicator to init or read discretization
    !          kdist: choice of 'log' or 'lin' discretization
    ! outputs: mode direction: (xk1,xk2,xk3)
    !          mode angle*amplitude: (sigma1,sigma2,sigma3)
    !          mode phase: psi
    !          turbulence pulsation: omn
  !===============================================================================
    use mod_mpi_part ! <- for: COMMX
    use warnstop     ! <- for test iexist files
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), intent(in) :: ampl,Lf ! RFM amplitude & integral scale
    integer, intent(in) :: ind ! ind=1 for FST and ind=0 for TBL
    ! ----------------------------------------------------------------------------
    ! local variables
    logical :: iexist
    integer :: k,Nmode_read
    real(wp) :: dkl,xkmx,xke,xeps,xkk,xkd,rs
    real(wp) :: var,alpha,calpha,salpha
    real(wp) :: phi,cphi,sphi,ctheta,stheta
    ! initialization of random number generator
    logical :: init_random_gen=.false.
    integer :: nseed
    integer, dimension(:), allocatable :: initseed
    real(wp) :: randomnb
    integer :: j,n,nm
    real(wp) :: ut,vt,wt,ut_av,vt_av,wt_av,cphase,t
    ! ----------------------------------------------------------------------------

    ! 0/ Allocate arrays for RFM modes
    !    =============================
    
    ! wavenumber arrays
    ! --------------------------
    allocate(xkn(Nmode),dxkn(Nmode))
    ! spectrum and amplitude
    allocate(vkm(Nmode),utilde(Nmode),qtilde(Nmode))
    ! angle (director vector)
    allocate(sigma1(Nmode),sigma2(Nmode),sigma3(Nmode))
    ! wavenumber direction
    allocate(xk1(Nmode),xk2(Nmode),xk3(Nmode))
    ! phase & pulsation
    allocate(psi(Nmode),omn(Nmode))
    
    ! 1/ Compute wavenumber bounds kmin, kmax
    !    ====================================
    
    ! Wavenumber at max of spectrum
    ! -----------------------------
    xkmx =sqrt(12.0_wp/5.0_wp)*0.74684_wp/Lf
       
    if (ind==0) then 
       ! Wavenumber bounds for TBL based on Lf [automatic]
       ! -------------------------------------
       if (is_xkm_given) then
          if (iproc.eq.0) &
               print *,' ~> xkmin,xkmax specified by user'
       else
          if (iproc.eq.0) &
               print *,' ~> xkmin,xkmax for TBL'
          ! max wavenumber
          xkmax=twopi/Lf*7.0_wp
          ! min wavenumber
          xkmin=twopi/Lf/9.0_wp
       endif
    elseif (ind==1) then 
       ! Wavenumber bounds for FST
       ! -------------------------
       if (is_xkm_given) then
          if (iproc.eq.0) &
               print *,' ~> xkmin,xkmax specified by user'
       else
          if (iproc.eq.0) &
               print *,' ~> xkmin,xkmax based on grid dimension and domain size'
          ! kmax based on scheme resolvability (~5 pts per wavelength)
          !print *,'deltax',abs(xc(2,1)-xc(1,1))
          xkmax=twopi/5.0_wp/abs(xc(2,1)-xc(1,1))
          ! kmin based on smallest y-z domain dimension
          if (is_2D) then
             !print *,'Ly',abs(ymax-ymin)
             xkmin=twopi/abs(ymax-ymin)
          else
             xkmin=twopi/min(abs(ymax-ymin),abs(zmax-zmin))
          endif
          ! kmin restrained in 0.237max and 0.8max             
          xkmin=max(min(xkmin,0.8_wp*xkmx),0.237_wp*xkmx)

          ! Temporary ~> inlet LS89 turb
          !xkmax=twopi/(Lf_int*9.0_wp)*64.0_wp*0.21739_wp
          !xkmin=twopi/(Lf_int*9.0_wp)
       endif
    endif

    ! 2/ Compute wavenumber discretization
    !    =================================

    if (is_init_modes) then
       
       ! Linear or logarithmic wavenumber discretization
       ! -----------------------------------------------
       if (kdist=='log') then
          dkl=(log(xkmax)-log(xkmin))/dble(Nmode-1)
          do k=1,Nmode
             xkn(k)=exp(log(xkmin)+dble(k-1)*dkl)
          enddo
       elseif (kdist=='lin') then
          dkl=(xkmax-xkmin)/dble(Nmode-1)
          do k=1,Nmode
             xkn(k)=xkmin+dble(k-1)*dkl
          enddo
       endif

       ! Wavenumber increments
       ! ---------------------
       dxkn(1)=xkn(2)-xkn(1)
       do k=2,Nmode-1
          dxkn(k)=0.5_wp*(xkn(k+1)-xkn(k-1))
       enddo
       dxkn(Nmode)=xkn(Nmode)-xkn(Nmode-1)
    else

       ! Reading wavenumbers discretization
       ! ----------------------------------
       ! check if file is present
       inquire(file=trim('vkm.bin'), exist=iexist)
       if (.not.iexist) call mpistop('vkm.bin does not exist!',1)
       ! read file
       open(30,file='vkm.bin',form='unformatted',status='old',action='read')
       rewind(30)
       read(30) Nmode_read
       if (Nmode_read.ne.Nmode) &
            call mpistop('Nmode in vkm.bin must be coherent with Nmode in param_RFM!',1)
       read(30) (xkn(k),k=1,Nmode)
       read(30) (dxkn(k),k=1,Nmode)
       close(30)
       
    endif

    ! 3/ Compute divergence-free stochastic variables: angles, directions and phase
    !    =============================================
    if (is_init_modes) then

       ! Initialization of random number generator
       !------------------------------------------
       if (init_random_gen) then
          call random_seed(size=nseed)
          allocate(initseed(nseed))
          do k=1,nseed
             call random_number(randomnb)
             initseed(k)=int(randomnb*10**8)*(-1)**k
          enddo
          call random_seed(put=initseed)
          deallocate(initseed)
       endif
    
       ! Random number generation for angles and directions
       ! --------------------------------------------------
       var=0.0_wp
       do k=1,Nmode
          ! angle alpha (and sine & cosine)
          call random_number(var)
          alpha =2.0_wp*pi*var
          calpha=cos(alpha)
          salpha=sin(alpha)

          ! angle phi (and sine & cosine)
          call random_number(var)
          phi =2.0_wp*pi*var
          cphi=cos(phi)
          sphi=sin(phi)

          ! sine & cosine of theta
          call random_number(var)
          ctheta=1.0_wp-2.0_wp*var
          stheta=sqrt(1.0_wp-ctheta*ctheta)

          ! phase psi
          call random_number(var)
          psi(k)=2.0_wp*pi*var

          ! orientation vector (sigma1,sigma2,sigma3)
          sigma1(k)= calpha*ctheta*cphi-salpha*sphi
          sigma2(k)= calpha*ctheta*sphi+salpha*cphi
          sigma3(k)=-calpha*stheta

          ! wavenumber components on unitary sphere
          xk1(k)=stheta*cphi
          xk2(k)=stheta*sphi
          xk3(k)=ctheta
       enddo

       ! Enforce periodic boundary conditions for RFM modes
       ! --------------------------------------------------
       if (perio_RFM(1).or.perio_RFM(2).or.perio_RFM(3)) then
          
          ! enforce periocities
          if (perio_RFM(1).and.perio_RFM(3)) then
             call make_RFM_periodic_xz
          elseif (perio_RFM(2).and.perio_RFM(3)) then
             call make_RFM_periodic_yz
             !!call mpistop('y-z periodic RFM to be written ...',1) added Jan.2026
          elseif (perio_RFM(2)) then
             call make_RFM_periodic_y
          elseif (perio_RFM(3)) then
             call make_RFM_periodic_z
          else
             call mpistop('specified periodicities for RFM modes not treated yet!',1)
          endif
          
          ! Update wavenumber increments
          dxkn(1)=xkn(2)-xkn(1)
          do k=2,Nmode-1
             dxkn(k)=0.5_wp*(xkn(k+1)-xkn(k-1))
          enddo
          dxkn(Nmode)=xkn(Nmode)-xkn(Nmode-1)
       endif
       
       ! Output to check wavenumbers and orientations (should be on unitary sphere)
       ! --------------------------------------------
       if ((iproc.eq.iproc_leader_rfm).and.(is_RFM_FST)) then
          open(30,file='k_random.bin',form='unformatted',status='unknown')
          rewind(30)
          write(30) Nmode
          write(30) (xk1(k),k=1,Nmode)
          write(30) (xk2(k),k=1,Nmode)
          write(30) (xk3(k),k=1,Nmode)
          write(30) (sigma1(k),k=1,Nmode)
          write(30) (sigma2(k),k=1,Nmode)
          write(30) (sigma3(k),k=1,Nmode)
          write(30) (psi(k),k=1,Nmode)
          close(30)
       endif
       
    else
       
       ! Reading k_random.bin file
       ! -------------------------
       ! check if file is present
       inquire(file=trim('k_random.bin'), exist=iexist)
       if (.not.iexist) call mpistop('k_random.bin does not exist!',1)
       ! read file
       open(30,file='k_random.bin',form='unformatted',status='old',action='read')
       rewind(30)
       read(30) Nmode_read
       if (Nmode_read.ne.Nmode) &
            call mpistop('Nmode in vkm.bin must be coherent with Nmode in param_RFM!',1)
       read(30) (xk1(k),k=1,Nmode)
       read(30) (xk2(k),k=1,Nmode)
       read(30) (xk3(k),k=1,Nmode)
       read(30) (sigma1(k),k=1,Nmode)
       read(30) (sigma2(k),k=1,Nmode)
       read(30) (sigma3(k),k=1,Nmode)
       read(30) (psi(k),k=1,Nmode)
       close(30)
       
    endif
    
    ! 4/ Compute mode amplitudes from kinetic energy spectrum E(k)
    !    =========================================================
    
    ! Peak wavenumber from max
    ! ------------------------
    xke=xkmx*sqrt(5.0_wp/12.0_wp)
       
    ! Turbulent dissipation (von Karman cst kappa=0.41)
    ! ---------------------
    if (CHAN) then ! TO BE CHANGED
       xeps=2.0_wp*rho_ref*ampl**3/(0.41_wp*hc)
    else
       xeps=0.9_wp*ampl**3/Lf
    endif
    
    ! Kolmogorov scale
    ! ----------------
    if (xkkol.eq.0.0) then
       ! estimated from xeps
       xkkol=(xeps/(mu_ref/rho_ref)**3)**0.25_wp
    else
       ! given by user
       xkkol=1.0_wp/xkkol
    endif
    
    ! Compute von Karman TKE spectrum
    ! -------------------------------
    do k=1,Nmode
       xkk=xkn(k)/xke
       xkd=xkn(k)/xkkol
       ! von Karman-Saffman energy spectrum
       ! vkm(k)=1.453_wp*ampl**2/xke*xkk**4/exp(17.0_wp/6.0_wp*log(1.0_wp+xkk**2)) &
       !       * exp(-2.0_wp*xkd**2))
       ! von Karman-Pao energy spectrum
       ! vkm(k)=1.453_wp*ampl**2/xke*xkk**4/exp(17.0_wp/6.0_wp*log(1.0_wp+xkk**2)) &
       !         * exp(-1.5_wp*1.613_wp*xkd**2)
       ! von Karman-Saffman energy spectrum with bottleneck
       vkm(k)= 1.453_wp*ampl**2/xke*xkk**4/exp(17.0_wp/6.0_wp*log(1.0_wp+xkk**2)) &
             * exp(-1.5_wp*1.613_wp*xkd**2) &
             * (1.0_wp+0.522_wp*(0.5_wp+atan(10.0_wp*log10(xkd)+12.58_wp)/pi))
    enddo

    ! Check spectrum
    ! --------------
    !if (iproc.eq.iproc_leader_rfm) then
    if (iproc.eq.0) then
       open(30,file='vkm.bin',form='unformatted',status='unknown')
       rewind(30)
       write(30) Nmode
       write(30) (xkn(k),k=1,Nmode)
       write(30) (dxkn(k),k=1,Nmode)
       write(30) (vkm(k),k=1,Nmode)
       close(30)
    endif

    ! Compute mode amplitudes from energy spectrum
    ! --------------------------------------------
    utilde=2.0_wp*sqrt(vkm*dxkn)

    ! Amplitude correction
    ! --------------------
    var=sum(utilde**2)/ampl**2/4.0_wp
    !print *,'kk=',var
    ! the adim TKE ampl should be 3/2
    utilde=utilde*sqrt(1.5_wp/var)

    ! Compute potential vector amplitude
    ! ----------------------------------
    do k=1,Nmode
       ! random orientation
       call random_number(var)
       rs=0.5_wp-var
       qtilde(k)=2.0_wp*rs/abs(rs)*sqrt(2.0_wp*vkm(k)*dxkn(k)/xkn(k)**2)
    enddo

    ! except for anisotropy with Cholesky method
    if (anisotropy.ne.'C') then
       ! multiply wavenumber components by wavenumber amplitude (from spectrum)
       ! ------------------------------------------------------
       xk1=xkn*xk1
       xk2=xkn*xk2
       xk3=xkn*xk3

       ! Multiply directions by mode amplitude (from spectrum)
       ! -------------------------------------
       sigma1=utilde*sigma1
       sigma2=utilde*sigma2
       sigma3=utilde*sigma3
    endif

    ! Correction for bias anisotropy
    ! ------------------------------
    ! [not isotropic if number of modes is low N~100]
    ! ~> compute local rms fluctuations in inlet plane
    ut_av=0.0_wp
    vt_av=0.0_wp
    wt_av=0.0_wp
    if (is_curv) then
       do n=1,100
          t=dble(n-1)*(yc(1,2)-yc(1,1))/(c_ref+U_ref)*100.
          do k=1,nz
             do j=1,ny
                ! summation over modes
                ut=0.0_wp
                vt=0.0_wp
                wt=0.0_wp
                do nm=1,Nmode
                   cphase=xk1(nm)*(xc(1,j)-u_m*t) &
                         +xk2(nm)*(yc(1,j)-v_m*t) &
                         +xk3(nm)*( z(k)  -w_m*t)+omn(nm)*t+psi(nm)
                   cphase=cos(cphase)
                   ut=ut+cphase*sigma1(nm)
                   vt=vt+cphase*sigma2(nm)
                   wt=wt+cphase*sigma3(nm)
                enddo
                ut_av=ut_av+ut**2
                vt_av=vt_av+vt**2
                wt_av=wt_av+wt**2
             enddo
          enddo
       enddo
    else
       do n=1,100
          t=dble(n-1)*(y(2)-y(1))/(c_ref+U_ref)*100.
          do k=1,nz
             do j=1,ny
                ! summation over modes
                ut=0.0_wp
                vt=0.0_wp
                wt=0.0_wp
                do nm=1,Nmode
                   cphase=xk1(nm)*(x(1)-u_m*t) &
                         +xk2(nm)*(y(j)-v_m*t) &
                         +xk3(nm)*(z(k)-w_m*t)+omn(nm)*t+psi(nm)
                   cphase=cos(cphase)
                   ut=ut+cphase*sigma1(nm)
                   vt=vt+cphase*sigma2(nm)
                   wt=wt+cphase*sigma3(nm)
                enddo
                ut_av=ut_av+ut**2
                vt_av=vt_av+vt**2
                wt_av=wt_av+wt**2
             enddo
          enddo
       enddo
    endif
    ut_av=ut_av/dble(ny*nz*100)
    vt_av=vt_av/dble(ny*nz*100)
    wt_av=wt_av/dble(ny*nz*100)
    ! ~> compute global average
    call MPI_ALLREDUCE(MPI_IN_PLACE,ut_av,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMX,info)
    call MPI_ALLREDUCE(MPI_IN_PLACE,vt_av,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMX,info)
    call MPI_ALLREDUCE(MPI_IN_PLACE,wt_av,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMX,info)
    ut_av=ut_av/dble(ndomy*ndomz)
    vt_av=vt_av/dble(ndomy*ndomz)
    wt_av=wt_av/dble(ndomy*ndomz)
    ! ~> compute normalized rms
    ut_av=sqrt(ut_av)/ampl
    vt_av=sqrt(vt_av)/ampl
    wt_av=sqrt(wt_av)/ampl
    ! ~> correct mode amplitude
    sigma1=sigma1/ut_av
    sigma2=sigma2/vt_av
    sigma3=sigma3/wt_av*1.!1
    if (iproc==0) print *,'correction factors',ut_av,vt_av,wt_av
  
    ! 5/ Compute angular frequency of turbulence evolution
    !    =================================================
    
    if (time_turb=='K') then
       ! angular frequency based on Kolmogorov's analysis
       ! ------------------------------------------------
       omn=xeps**ONE_THIRD*xkn**TWO_THIRD
       
    elseif (time_turb=='H') then
       ! angular frequency based on Heisenberg's time
       ! --------------------------------------------
       omn=twopi*ampl*xkn
       
    elseif (time_turb=='N') then
       omn=0.0_wp
    endif
    
    ! Display RFM parameters
    ! ======================
    if (iproc.eq.iproc_leader_rfm) then
       if (kdist=='log') then
          write(6,20) Nmode
       elseif (kdist=='lin') then
          write(6,21) Nmode
       endif
       write(6,22) xkmin,xkmax,xkmx
       if (xkmin>xkmx) print *,'  ~> xkmin too big compared to the maximum of the spectrum'
       if (xkmax<xkmx) print *,'  ~> xkmax too small compared to the maximum of the spectrum'
       if (.not.is_curv) then
          if (is_2D) then
             if (1.0_wp/(abs(ymax-ymin)).ge.xkmx) &
                  print *,'  ~> direction y too small compared to the maximum of the spectrum'
          else
             if (1.0_wp/(abs(zmax-zmin)).ge.xkmx) &
                  print *,'  ~> direction z too small compared to the maximum of the spectrum'
          endif
       endif
       if (time_turb=='H') then
          write(6,*) '    unfrozen field with Heisenberg''s time'
       elseif (time_turb=='K') then
          write(6,*) '    unfrozen field with Kolmogorov''s time'
       endif
    endif
20  format(5x,'logarithmic distribution of ',i4,' RFM modes')
21  format(5x,'linear distribution of ',i4,' RFM modes')
22  format(5x,'between k_min=',f11.3,' and k_max=',f11.3,' with peak at k=',f11.3)
    
    ! 4/ Free unnecessary memory
    !    =======================
    if (anisotropy.ne.'C') deallocate(xkn,dxkn,vkm,utilde)
        
  end subroutine RFM_compute_modes
    
  !==============================================================================
  module subroutine make_RFM_periodic_z
  !==============================================================================
    !> Enforce periodicity of RFM modes along span z
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: k,ind,best_ind,j1,best_j1
    real(wp) :: Lpz ! periodic length in z
    real(wp) :: dkl,diff,best_diff
    ! drawing of extended random variables
    integer :: Nmode_ex
    real(wp) :: var,phi,cphi,sphi,ctheta,stheta,alpha,calpha,salpha
    real(wp), dimension(:), allocatable :: sigma1_ex,sigma2_ex,sigma3_ex
    real(wp), dimension(:), allocatable :: xk1_ex,xk2_ex,xk3_ex,xkn_ex
    ! ---------------------------------------------------------------------------
    
    if (iproc.eq.0) &
         print *,' ~> enforce periodicity along z'
    
    ! Define periodic length
    ! ======================
    ! spanwise periodicity (/!\ not defined in Lzp)
    Lpz=zmax-zmin+deltaz

    ! Extended random draw
    ! ====================
    Nmode_ex=10*Nmode
    
    ! Random number generation for angles and directions
    ! --------------------------------------------------
    ! allocate variables
    allocate(sigma1_ex(Nmode_ex),sigma2_ex(Nmode_ex),sigma3_ex(Nmode_ex))
    allocate(xk1_ex(Nmode_ex),xk2_ex(Nmode_ex),xk3_ex(Nmode_ex))
    allocate(xkn_ex(Nmode_ex))
    
    var=0.0_wp
    
    do k=1,Nmode_ex
       ! angle alpha (and sine & cosine)
       call random_number(var)
       alpha =2.0_wp*pi*var
       calpha=cos(alpha)
       salpha=sin(alpha)

       ! angle phi (and sine & cosine)
       call random_number(var)
       phi =2.0_wp*pi*var
       cphi=cos(phi)
       sphi=sin(phi)

       ! sine & cosine of theta
       call random_number(var)
       ctheta=1.0_wp-2.0_wp*var
       stheta=sqrt(1.0_wp-ctheta*ctheta)

       ! orientation vector (sigma1,sigma2,sigma3)
       sigma1_ex(k)= calpha*ctheta*cphi-salpha*sphi
       sigma2_ex(k)= calpha*ctheta*sphi+salpha*cphi
       sigma3_ex(k)=-calpha*stheta

       ! wavenumber components on unitary sphere
       xk1_ex(k)=stheta*cphi
       xk2_ex(k)=stheta*sphi
       xk3_ex(k)=ctheta
    enddo

    ! extended linear or logarithmic wavenumber distribution
    ! ------------------------------------------------------
    if (kdist=='log') then
       dkl=(log(xkmax)-log(xkmin))/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=exp(log(xkmin)+dble(k-1)*dkl)
       enddo
    elseif (kdist=='lin') then
       dkl=(xkmax-xkmin)/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=xkmin+dble(k-1)*dkl
       enddo
    endif

    ! Research of optimal discretisation for xki
    ! ==========================================
    do k=1,Nmode

       ! Research of best candidate
       ! --------------------------
       best_ind=0
       best_diff=0.0_wp
       best_j1=0

       do ind=1,Nmode_ex
          j1=1
          do while ((twopi*j1/(Lpz*abs(xk3_ex(ind)))<xkn(k)) &
               .and.(twopi*j1/(Lpz*abs(xk3_ex(ind)))<xkmax) )
             j1=j1+1
          enddo

          j1=nint(xkn_ex(ind)*xk3_ex(ind)*Lpz/twopi)
          diff=twopi*j1/(Lpz*abs(xk3_ex(ind)))-xkn(k)

          if (best_diff==0.0_wp) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
          elseif (abs(best_diff).gt.abs(diff)) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
          endif
       enddo

       ! Update wavenumber vector
       ! ------------------------
       xkn(k)=twopi*best_j1/(Lpz*abs(xk3_ex(best_ind)))
       xk1(k)=xk1_ex(best_ind)
       xk2(k)=xk2_ex(best_ind)
       xk3(k)=xk3_ex(best_ind)

       ! Update direction vector
       ! -----------------------
       sigma1(k)=sigma1_ex(best_ind)
       sigma2(k)=sigma2_ex(best_ind)
       sigma3(k)=sigma3_ex(best_ind)    
    enddo

    ! free memory
    ! -----------
    deallocate(xk1_ex,xk2_ex,xk3_ex)
    deallocate(sigma1_ex,sigma2_ex,sigma3_ex,xkn_ex)
    
  end subroutine make_RFM_periodic_z
      
  !==============================================================================
  module subroutine make_RFM_periodic_y
  !==============================================================================
    !> Enforce periodicity of RFM modes along pitch y
  !==============================================================================
    use mod_bc_periodicity ! <- for Lyp
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: k,ind,best_ind,j1,best_j1
    real(wp) :: Lpy ! periodic length in y
    real(wp) :: dkl,diff,best_diff
    ! drawing of extended random variables
    integer :: Nmode_ex
    real(wp) :: var,phi,cphi,sphi,ctheta,stheta,alpha,calpha,salpha
    real(wp), dimension(:), allocatable :: sigma1_ex,sigma2_ex,sigma3_ex
    real(wp), dimension(:), allocatable :: xk1_ex,xk2_ex,xk3_ex,xkn_ex
    ! ---------------------------------------------------------------------------
    
    if (iproc.eq.0) &
         print *,' ~> enforce periodicity along y'
    
    ! Define periodic lengths
    ! =======================
    ! pitchwise periodicity
    ! deduced from Lyp (/!\ not rescaled and potentially with negative sign)
    Lpy=abs(Lyp)*Lgrid

    ! Extended random draw
    ! ====================
    Nmode_ex=10*Nmode
    
    ! Random number generation for angles and directions
    ! --------------------------------------------------
    ! allocate variables
    allocate(sigma1_ex(Nmode_ex),sigma2_ex(Nmode_ex),sigma3_ex(Nmode_ex))
    allocate(xk1_ex(Nmode_ex),xk2_ex(Nmode_ex),xk3_ex(Nmode_ex))
    allocate(xkn_ex(Nmode_ex))
    
    var=0.0_wp
    
    do k=1,Nmode_ex
       ! angle alpha (and sine & cosine)
       call random_number(var)
       alpha =2.0_wp*pi*var
       calpha=cos(alpha)
       salpha=sin(alpha)

       ! angle phi (and sine & cosine)
       call random_number(var)
       phi =2.0_wp*pi*var
       cphi=cos(phi)
       sphi=sin(phi)

       ! sine & cosine of theta
       call random_number(var)
       ctheta=1.0_wp-2.0_wp*var
       stheta=sqrt(1.0_wp-ctheta*ctheta)

       ! orientation vector (sigma1,sigma2,sigma3)
       sigma1_ex(k)= calpha*ctheta*cphi-salpha*sphi
       sigma2_ex(k)= calpha*ctheta*sphi+salpha*cphi
       sigma3_ex(k)=-calpha*stheta

       ! wavenumber components on unitary sphere
       xk1_ex(k)=stheta*cphi
       xk2_ex(k)=stheta*sphi
       xk3_ex(k)=ctheta
    enddo

    ! extended linear or logarithmic wavenumber distribution
    ! ------------------------------------------------------
    if (kdist=='log') then
       dkl=(log(xkmax)-log(xkmin))/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=exp(log(xkmin)+dble(k-1)*dkl)
       enddo
    elseif (kdist=='lin') then
       dkl=(xkmax-xkmin)/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=xkmin+dble(k-1)*dkl
       enddo
    endif

    ! Research of optimal discretisation for xki
    ! ==========================================
    do k=1,Nmode

       ! Research of best candidate
       ! --------------------------
       best_ind=0
       best_diff=0.0_wp
       best_j1=0

       do ind=1,Nmode_ex
          j1=1
          do while ((twopi*j1/(Lpy*abs(xk2_ex(ind)))<xkn(k)) &
               .and.(twopi*j1/(Lpy*abs(xk2_ex(ind)))<xkmax) )
             j1=j1+1
          enddo

          j1=nint(xkn_ex(ind)*xk2_ex(ind)*Lpy/twopi)
          diff=twopi*j1/(Lpy*abs(xk2_ex(ind)))-xkn(k)

          if (best_diff==0.0_wp) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
          elseif (abs(best_diff).gt.abs(diff)) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
          endif
       enddo

       ! Update wavenumber vector
       ! ------------------------
       xkn(k)=twopi*best_j1/(Lpy*abs(xk2_ex(best_ind)))
       xk1(k)=xk1_ex(best_ind)
       xk2(k)=xk2_ex(best_ind)
       xk3(k)=xk3_ex(best_ind)

       ! Update direction vector
       ! -----------------------
       sigma1(k)=sigma1_ex(best_ind)
       sigma2(k)=sigma2_ex(best_ind)
       sigma3(k)=sigma3_ex(best_ind)    
    enddo
    
    ! free memory
    ! -----------
    deallocate(xk1_ex,xk2_ex,xk3_ex)
    deallocate(sigma1_ex,sigma2_ex,sigma3_ex,xkn_ex)
    
  end subroutine make_RFM_periodic_y
      
  !==============================================================================
  module subroutine make_RFM_periodic_xz
  !==============================================================================
    !> Enforce double-periodicity of RFM modes along x and z
  !==============================================================================
    use mod_bc_periodicity ! <- for Lxp
    use warnstop
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: k,ind,best_ind,j1,best_j1,j2,best_j2
    real(wp) :: Lpx,Lpz ! periodic lengths
    real(wp) :: dkl,diff,best_diff
    ! drawing of extended random variables
    integer :: Nmode_ex
    real(wp) :: var,phi,cphi,sphi,ctheta,stheta,alpha
    real(wp), dimension(:), allocatable :: sigma1_ex,sigma2_ex,sigma3_ex
    real(wp), dimension(:), allocatable :: xk1_ex,xk2_ex,xk3_ex,xkn_ex
    real(wp), dimension(:), allocatable :: calpha,salpha,tmpb
    ! ---------------------------------------------------------------------------

    if (iproc.eq.0) &
         print *,' ~> enforce periodicity along x and z'

 
    ! Define periodic lengths
    ! =======================
    ! streamwise periodicity
    ! security check
    if (Lxp==0.0_wp) call mpistop('Lxp is null !! Please check.',0)
    ! deduced from Lxp (/!\ not rescaled and potentially with negative sign)
    Lpx=abs(Lxp)*Lgrid
    ! spanwise periodicity (/!\ not defined in Lzp)
    Lpz=zmax-zmin+deltaz

!!$    ! TEMPORARY
!!$    deltax=x(2)-x(1)
!!$    Lpx=x(nx)-x(1)+deltax
!!$    deltaz=z(2)-z(1)
!!$    Lpz=z(nz)-z(1)+deltaz
    
    ! Extended random draw
    ! ====================
    Nmode_ex=10*Nmode
    
    ! Random number generation for angles and directions
    ! --------------------------------------------------
    ! allocate variables
    allocate(sigma1_ex(Nmode_ex),sigma2_ex(Nmode_ex),sigma3_ex(Nmode_ex))
    allocate(xk1_ex(Nmode_ex),xk2_ex(Nmode_ex),xk3_ex(Nmode_ex))
    allocate(xkn_ex(Nmode_ex))
    ! Nota: calpha & salpha are stored to retrieve divergence-free cond.
    allocate(calpha(Nmode_ex),salpha(Nmode_ex))
    
    var=0.0_wp
    
    do k=1,Nmode_ex
       ! angle alpha (and sine & cosine)
       call random_number(var)
       alpha =2.0_wp*pi*var
       calpha(k)=cos(alpha)
       salpha(k)=sin(alpha)

       ! angle phi (and sine & cosine)
       call random_number(var)
       phi =2.0_wp*pi*var
       cphi=cos(phi)
       sphi=sin(phi)

       ! sine & cosine of theta
       call random_number(var)
       ctheta=1.0_wp-2.0_wp*var
       stheta=sqrt(1.0_wp-ctheta*ctheta)

       ! orientation vector (sigma1,sigma2,sigma3)
       sigma1_ex(k)= calpha(k)*ctheta*cphi-salpha(k)*sphi
       sigma2_ex(k)= calpha(k)*ctheta*sphi+salpha(k)*cphi
       sigma3_ex(k)=-calpha(k)*stheta

       ! wavenumber components on unitary sphere
       xk1_ex(k)=stheta*cphi
       xk2_ex(k)=stheta*sphi
       xk3_ex(k)=ctheta
    enddo

    ! extended linear or logarithmic wavenumber distribution
    ! ------------------------------------------------------
    if (kdist=='log') then
       dkl=(log(xkmax)-log(xkmin))/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=exp(log(xkmin)+dble(k-1)*dkl)
       enddo
    elseif (kdist=='lin') then
       dkl=(xkmax-xkmin)/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=xkmin+dble(k-1)*dkl
       enddo
    endif

    ! Research of optimal discretisation for xki
    ! ==========================================
    if (.not.allocated(xkn)) allocate(xkn(Nmode))
    
    do k=1,Nmode

       ! Research of best candidate
       ! --------------------------
       best_ind=0
       best_diff=0.0_wp
       best_j1=0
       best_j2=0

       do ind=1,Nmode_ex
          j1=1
          do while ((twopi*j1/(Lpx*abs(xk1_ex(ind)))<xkn(k)) &
               .and.(twopi*j1/(Lpx*abs(xk1_ex(ind)))<xkmax) )
             j1=j1+1
          enddo

          j1=nint(xkn_ex(ind)*xk1_ex(ind)*Lpx/twopi)
          j2=nint(xkn_ex(ind)*xk2_ex(ind)*Lpz/twopi)
          diff=twopi*j1/(Lpx*abs(xk1_ex(ind)))-xkn(k)

          if (best_diff==0.0_wp) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
             best_j2=j2
          elseif (abs(best_diff).gt.abs(diff)) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
             best_j2=j2
          endif
       enddo

       ! Update wavenumber vector
       ! ------------------------
       xkn(k)=twopi*best_j1/(Lpx*abs(xk1_ex(best_ind)))
       xk1(k)=xk1_ex(best_ind)

       ! enforce z-periodicity on xk2
       ! (not xk3 ! TRICK to reuse angles alpha from random raw)
       xk2(k)=twopi*best_j2/(Lpz*xkn(k))
       
       ! ensure real solution
       if (1.0_wp-xk1(k)**2-xk2(k)**2<0) then
          xk2(k)=0.0_wp
       endif
       xk3(k)=sqrt(1.0_wp-xk1(k)**2-xk2(k)**2)
       
       ! angle to ensure orthogonality (divergence-free)
       ctheta=xk3(k)
       stheta=sqrt(1.0_wp-ctheta*ctheta)
       cphi=xk1(k)/stheta
       sphi=xk2(k)/stheta
       
       ! Update direction vector
       ! -----------------------
       sigma1(k)= calpha(best_ind)*ctheta*cphi-salpha(best_ind)*sphi
       sigma2(k)= calpha(best_ind)*ctheta*sphi+salpha(best_ind)*cphi
       sigma3(k)=-calpha(best_ind)*stheta
    enddo

    ! switch directions (because z-periodicity enforced to xk2)
    ! -----------------
    allocate(tmpb(Nmode))
    tmpb=xk3
    xk3=xk2
    xk2=tmpb

    tmpb=sigma3
    sigma3=sigma2
    sigma2=tmpb
    deallocate(tmpb)
    
    ! free memory
    ! -----------
    deallocate(calpha,salpha,xk1_ex,xk2_ex,xk3_ex)
    deallocate(sigma1_ex,sigma2_ex,sigma3_ex,xkn_ex)
    
  end subroutine make_RFM_periodic_xz
      
  !==============================================================================
  module subroutine make_RFM_periodic_yz
  !==============================================================================
    !> Enforce double-periodicity of RFM modes along y and z
  !==============================================================================
    use mod_bc_periodicity ! <- for Lyp
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: k,ind,best_ind,j1,best_j1,j2,best_j2
    real(wp) :: Lpy,Lpz ! periodic lengths
    real(wp) :: dkl,diff,best_diff,sign3
    ! drawing of extended random variables
    integer :: Nmode_ex
    real(wp) :: var,phi,cphi,sphi,ctheta,stheta,alpha
    real(wp), dimension(:), allocatable :: sigma1_ex,sigma2_ex,sigma3_ex
    real(wp), dimension(:), allocatable :: xk1_ex,xk2_ex,xk3_ex,xkn_ex
    real(wp), dimension(:), allocatable :: calpha,salpha,tmpb
    ! ---------------------------------------------------------------------------

    if (iproc.eq.0) &
         print *,' ~> enforce periodicity along y and z'

    ! Define periodic lengths
    ! =======================
    ! pitchwise periodicity
    ! deduced from Lyp (/!\ not rescaled and potentially with negative sign)
    Lpy=abs(Lyp)*Lgrid
    ! spanwise periodicity (/!\ not defined in Lzp)
    Lpz=zmax-zmin+deltaz

    ! Extended random draw
    ! ====================
    Nmode_ex=10*Nmode
    
    ! Random number generation for angles and directions
    ! --------------------------------------------------
    ! allocate variables
    allocate(sigma1_ex(Nmode_ex),sigma2_ex(Nmode_ex),sigma3_ex(Nmode_ex))
    allocate(xk1_ex(Nmode_ex),xk2_ex(Nmode_ex),xk3_ex(Nmode_ex))
    allocate(xkn_ex(Nmode_ex))
    ! Nota: calpha & salpha are stored to retrieve divergence-free cond.
    allocate(calpha(Nmode_ex),salpha(Nmode_ex))
    
    var=0.0_wp
    
    do k=1,Nmode_ex
       ! angle alpha (and sine & cosine)
       call random_number(var)
       alpha =2.0_wp*pi*var
       calpha(k)=cos(alpha)
       salpha(k)=sin(alpha)

       ! angle phi (and sine & cosine)
       call random_number(var)
       phi =2.0_wp*pi*var
       cphi=cos(phi)
       sphi=sin(phi)

       ! sine & cosine of theta
       call random_number(var)
       ctheta=1.0_wp-2.0_wp*var
       stheta=sqrt(1.0_wp-ctheta*ctheta)

       ! orientation vector (sigma1,sigma2,sigma3)
       sigma1_ex(k)= calpha(k)*ctheta*cphi-salpha(k)*sphi
       sigma2_ex(k)= calpha(k)*ctheta*sphi+salpha(k)*cphi
       sigma3_ex(k)=-calpha(k)*stheta

       ! wavenumber components on unitary sphere
       xk1_ex(k)=stheta*cphi
       xk2_ex(k)=stheta*sphi
       xk3_ex(k)=ctheta
    enddo

    ! extended linear or logarithmic wavenumber distribution
    ! ------------------------------------------------------
    if (kdist=='log') then
       dkl=(log(xkmax)-log(xkmin))/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=exp(log(xkmin)+dble(k-1)*dkl)
       enddo
    elseif (kdist=='lin') then
       dkl=(xkmax-xkmin)/dble(Nmode_ex-1)
       do k=1,Nmode_ex
          xkn_ex(k)=xkmin+dble(k-1)*dkl
       enddo
    endif

    ! Research of optimal discretisation for xki
    ! ==========================================
    if (.not.allocated(xkn)) allocate(xkn(Nmode))
    
    do k=1,Nmode

       ! Research of best candidate
       ! --------------------------
       best_ind=0
       best_diff=0.0_wp
       best_j1=0
       best_j2=0

    ! span extended set of modes
    ! --------------------------
       do ind=1,Nmode_ex
          ! find closest integer values for y-periodicity (ind. j1)
          ! ---------------------------------------------
          j1=nint(xkn_ex(ind)*xk2_ex(ind)*Lpy/twopi)

          ! find closest integer values for z-periodicity (ind. j2)
          ! ---------------------------------------------
          j2=nint(xkn_ex(ind)*xk1_ex(ind)*Lpz/twopi)

          ! minimize difference for y-perio among all candidates (from extended set)
          ! ----------------------------------------------------
          diff=twopi*j1/(Lpy*xk2_ex(ind))-xkn(k)
          ! store indices of best candidate
          if (best_diff==0.0_wp) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
             best_j2=j2
          elseif (abs(best_diff).gt.abs(diff)) then
             best_ind=ind
             best_diff=diff
             best_j1=j1
             best_j2=j2
          endif
       enddo

       ! Update wavenumber vector
       ! ------------------------
       ! norm of wavenumber
       xkn(k)=abs(twopi*best_j1/(Lpy*xk2_ex(best_ind)))

       ! wavenumber direction along y
       xk2(k)=xk2_ex(best_ind)

       ! enforce z-periodicity on xk1 from j2
       ! (not xk3 ! TRICK to reuse angles alpha from random raw)
       xk1(k)=twopi*best_j2/(Lpz*xkn(k))
       
       ! ensure real solution (avoid imaginary square root)
       if (1.0_wp-xk1(k)**2-xk2(k)**2<0) then
          xk1(k)=0.0_wp
       endif

       ! keep sign of xk3_ex
       if (xk3_ex(best_ind)>0.0_wp) then
          sign3=1.0_wp
       else
          sign3=-1.0_wp
       endif
       
       ! deduce xk3 (future xk1)
       xk3(k)=sign3*sqrt(1.0_wp-xk1(k)**2-xk2(k)**2)
       
       ! angle to ensure orthogonality (divergence-free)
       ctheta=xk3(k)
       stheta=sqrt(1.0_wp-ctheta*ctheta)
       cphi=xk1(k)/stheta
       sphi=xk2(k)/stheta
       
       ! Update direction vector
       ! -----------------------
       sigma1(k)= calpha(best_ind)*ctheta*cphi-salpha(best_ind)*sphi
       sigma2(k)= calpha(best_ind)*ctheta*sphi+salpha(best_ind)*cphi
       sigma3(k)=-calpha(best_ind)*stheta
    enddo

    ! switch directions (because z-periodicity enforced to xk1)
    ! -----------------
    allocate(tmpb(Nmode))
    tmpb=xk3
    xk3=xk1
    xk1=tmpb

    tmpb=sigma3
    sigma3=sigma1
    sigma1=tmpb
    deallocate(tmpb)
    
    ! free memory
    ! -----------
    deallocate(calpha,salpha,xk1_ex,xk2_ex,xk3_ex)
    deallocate(sigma1_ex,sigma2_ex,sigma3_ex,xkn_ex)
    
  end subroutine make_RFM_periodic_yz
      
  !===============================================================================
  module subroutine RFM_correct_ampl(nr,ampl)
  !===============================================================================
    !> Compute function to correct inhomogeneous RFM amplitude
    !> resulting from TKE depletion (eg Guo's inverter)
    !-----------------------------------------------------------------------------
    ! inputs: amplitude: ampl             !!!!!!!!! MMMMM
    ! outputs: correction functions: (fc1,fc2,fc3)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer, intent(in) :: nr ! number of TBL to be injected
    real(wp), intent(in) :: ampl ! RFM amplitude
    ! ----------------------------------------------------------------------------
    integer :: j,nm
    real(wp), dimension(:), allocatable :: ums,vms,wms,uum,vvm,wwm
    ! ----------------------------------------------------------------------------
    
    ! Allocate arrays
    ! ===============
    allocate(ums(ny),vms(ny),wms(ny),uum(ny),vvm(ny),wwm(ny))

    ! check
    if (iproc.eq.0) print *,'ampl',ampl

    ! Compute actual RFM mode amplitude for inner layer
    ! =================================================
    ! resulting from inverter correction for low-divergence

    ! initialize
    uum=0.0_wp
    vvm=0.0_wp
    wwm=0.0_wp

    do j=1,ny
       ! summation over modes for inner layer
       do nm=1,Nmode
          ! bias term
          uum(j)=uum(j)+TBL(nr)%sig1i(nm,j)**2
          vvm(j)=vvm(j)+TBL(nr)%sig2i(nm,j)**2
          wwm(j)=wwm(j)+TBL(nr)%sig3i(nm,j)**2
       enddo
       ums(j)=uum(j)*Li(1,1,j)**2+vvm(j)*Li(1,2,j)**2+wwm(j)*Li(1,3,j)**2
       vms(j)=uum(j)*Li(2,1,j)**2+vvm(j)*Li(2,2,j)**2+wwm(j)*Li(2,3,j)**2
       wms(j)=uum(j)*Li(3,1,j)**2+vvm(j)*Li(3,2,j)**2+wwm(j)*Li(3,3,j)**2
    enddo
    
    ! Compute actual RFM mode amplitude for outer layer
    ! =================================================
    ! resulting from inverter correction for low-divergence
    
    ! initialize
    uum=0.0_wp
    vvm=0.0_wp
    wwm=0.0_wp
    
    do j=1,ny
       ! suummation over modes for outer layer
       do nm=1,Nmode
          ! bias term
          uum(j)=uum(j)+TBL(nr)%sig1o(nm,j)**2
          vvm(j)=vvm(j)+TBL(nr)%sig2o(nm,j)**2
          wwm(j)=wwm(j)+TBL(nr)%sig3o(nm,j)**2
       enddo
       ums(j)=ums(j)+uum(j)*Lo(1,1,j)**2+vvm(j)*Lo(1,2,j)**2+wwm(j)*Lo(1,3,j)**2
       vms(j)=vms(j)+uum(j)*Lo(2,1,j)**2+vvm(j)*Lo(2,2,j)**2+wwm(j)*Lo(2,3,j)**2
       wms(j)=wms(j)+uum(j)*Lo(3,1,j)**2+vvm(j)*Lo(3,2,j)**2+wwm(j)*Lo(3,3,j)**2
    enddo
    
    ! Normalization (factor 0.5 comes from average of cos^2)
    ! =============
    ums=0.5*ums/ampl**2
    vms=0.5*vms/ampl**2
    wms=0.5*wms/ampl**2

    ! Correction functions
    ! ====================
    allocate(fc1(ny),fc2(ny),fc3(ny))   
    fc1=1.0_wp
    fc2=1.0_wp
    fc3=1.0_wp
    do j=1,ny
       if (ums(j)>0.0_wp) fc1(j)=u_rms(j)/sqrt(ums(j))
       if (vms(j)>0.0_wp) fc2(j)=v_rms(j)/sqrt(vms(j))
       if (wms(j)>0.0_wp) fc3(j)=w_rms(j)/sqrt(wms(j))
    enddo

  end subroutine RFM_correct_ampl
  
  !===============================================================================
  module subroutine RFM_convection_vel
  !===============================================================================
    !> Compute convection velocity (Taylor frozen turb. hypothesis)
    !-----------------------------------------------------------------------------
    ! inputs: indicator: time_turb
    !         amplitude: ampl             !!!!!!!!! MMMMM
    !         turbulent dissipation: xeps !!!!!!!!! MMMMM
    !         wavenumbers: xkn
    !         number of modes: Nmode
    ! outputs: convection velocity: (u_m,v_m,w_m)
  !===============================================================================
    use mod_mpi_part ! <- access to sub-communicators
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: ncount_,jav1,jav2
    logical :: from_BCref
    real(wp) :: rho_m,rhou_m,rhov_m,rhow_m
    ! ----------------------------------------------------------------------------
    
    ! ------------------------
    ! Mean velocity convection
    ! ------------------------
    ! REX: mean field needs to be constant along the injection plane
    
    ! Determination of if convection mean field based on BC_ref
    ! ---------------------------------------------------------
    ! ~> if yes, u_m, v_m & w_m calculated based on reference values
    ! ~> if no, u_m, v_m & w_m calculated based on U_ref, theta_ref and phi_ref
    
    ! XG WHY is_RFM ?????? should be true at this stage
    !print *,is_RFM,BC_face(1,1)%is_mean_ref
    call MPI_ALLREDUCE(is_RFM.and.BC_face(1,1)%is_mean_ref,from_BCref,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)
    !call MPI_ALLREDUCE(is_RFM.and.BC_face(1,1)%is_mean_ref,from_BCref,1,MPI_LOGICAL,MPI_LOR,COMMX,info)
    !print *,is_RFM,BC_face(1,1)%is_mean_ref,from_BCref

    ! Definition of a reference velocity of convection ~> stored in u_m, v_m, w_m
    ! ------------------------------------------------
    ncount_=0
    rho_m =0.0_wp
    rhou_m=0.0_wp
    rhov_m=0.0_wp
    rhow_m=0.0_wp

    if ((from_BCref).and.(idepart.ne.FROM_SCRATCH)) then
       
       ! Mean convection field based on BC_ref
       ! -------------------------------------
       ! Density-averaged
       ! Reference velocity vector at imin where RFM injected

       ! Average on injection zone
       ! -------------------------
       jav1=0
       jav2=0
       if (is_RFM) then
          jav1=1; jav2=ny
          if (ndy_RFM.gt.1)   jav1=min(max(ndy_RFM-coord(2)*ny,1),ny)
          if (nfy_RFM.lt.ngy) jav2=max(min(nfy_RFM-coord(2)*ny,ny),1)
       endif

       if ((jav1.ne.jav2).and.(BC_face(1,1)%sort.lt.0)) then

          ! Average of rho,rhou,rhov,rhow per proc
          ! --------------------------------------
          rho_m=sum(BC_face(1,1)%Uref(jav1:jav2,1:nz,1))/((jav2+1-jav1)*nz)
          rhou_m= sum(BC_face(1,1)%Uref(jav1:jav2,1:nz,1)*BC_face(1,1)%Uref(jav1:jav2,1:nz,2))/((jav2+1-jav1)*nz)
          rhov_m= sum(BC_face(1,1)%Uref(jav1:jav2,1:nz,1)*BC_face(1,1)%Uref(jav1:jav2,1:nz,3))/((jav2+1-jav1)*nz)
          rhow_m= sum(BC_face(1,1)%Uref(jav1:jav2,1:nz,1)*BC_face(1,1)%Uref(jav1:jav2,1:nz,4))/((jav2+1-jav1)*nz)

          ! number of processors involved in the average
          ! --------------------------------------------
          ncount_=0
          call MPI_ALLREDUCE(1,ncount_,1,MPI_INTEGER,MPI_SUM,COMM_intrablock,info)
          
       elseif (is_RFM_block) then          
          ! All processors involved, necessary if iproc_leader
          ! not at BC with RFM (~> here, imin so it is not
          ! the case but it is just to have some genericity)

          ! number of processors involved in the average
          ! --------------------------------------------
          call MPI_ALLREDUCE(0,ncount_,1,MPI_INTEGER,MPI_SUM,COMM_intrablock,info)
       endif

       if (is_RFM_block) then
       
          ! Global average of rho,rhou,rhov,rhow per block
          ! ---------------------------------------
          call MPI_ALLREDUCE(MPI_IN_PLACE, rho_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_intrablock,info)
          call MPI_ALLREDUCE(MPI_IN_PLACE,rhou_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_intrablock,info)
          call MPI_ALLREDUCE(MPI_IN_PLACE,rhov_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_intrablock,info)
          call MPI_ALLREDUCE(MPI_IN_PLACE,rhow_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_intrablock,info)
          rho_m=rho_m/ncount_
          rhou_m=rhou_m/ncount_
          rhov_m=rhov_m/ncount_
          rhow_m=rhow_m/ncount_

!!$       ! Averaged accross all blocks
!!$       ! ---------------------------
!!$       ncount_=0
!!$       if (iproc.eq.iproc_leader(nob(iproc))) then
!!$          ! number of blocks involved in the average
!!$          if (is_RFM_block) then
!!$             call MPI_ALLREDUCE(1,ncount_,1,MPI_INTEGER,MPI_SUM,COMM_interblock,info)
!!$          else
!!$             call MPI_ALLREDUCE(0,ncount_,1,MPI_INTEGER,MPI_SUM,COMM_interblock,info)
!!$          endif
!!$
!!$          print *,ncount_,iproc
!!$          ! global average of rho,rhou,rhov,rhow
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE, rho_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_interblock,info)
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE,rhou_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_interblock,info)
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE,rhov_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_interblock,info)
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE,rhow_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_interblock,info)
!!$          rho_m=rho_m/ncount_
!!$          rhou_m=rhou_m/ncount_
!!$          rhov_m=rhov_m/ncount_
!!$          rhow_m=rhow_m/ncount_
!!$       endif
!!$
!!$       ! Distribution accross all processors
!!$       ! -----------------------------------
!!$       if (iproc.eq.0) then
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE, rho_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE,rhou_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE,rhov_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$          call MPI_ALLREDUCE(MPI_IN_PLACE,rhow_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$       else
!!$          call MPI_ALLREDUCE(0.0_wp,rho_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$          call MPI_ALLREDUCE(0.0_wp,rhou_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$          call MPI_ALLREDUCE(0.0_wp,rhov_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$          call MPI_ALLREDUCE(0.0_wp,rhow_m,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
!!$       endif

          ! Computation of u_m, v_m & w_m
          ! -----------------------------
          u_m=rhou_m/rho_m
          v_m=rhov_m/rho_m
          w_m=rhow_m/rho_m

       endif
    else
       
       ! Mean convection field based on U_ref, theta_ref & phi_ref (specified in param.ini)
       ! ---------------------------------------------------------
       u_m=u_ref*sqrt(cos(theta_ref*pi/180.0_wp)**2-sin(phi_ref*pi/180.0_wp)**2)
       v_m=u_ref*sin(theta_ref*pi/180.0_wp)
       w_m=u_ref*sin(phi_ref*pi/180.0_wp)
       rho_m=rho_ref
       
    endif
       
  end subroutine RFM_convection_vel
    
  !===============================================================================
  module subroutine RFM_damping_function
  !===============================================================================
    !> Compute damping function for FST injection
  !===============================================================================
    use mod_mpi_part ! <- access to sub-communicators
    use mod_utils
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: k,j
    ! Damping if inlet injection zone restricted
    integer :: cinj_jmin,cinj_jmax
    real(wp) :: xinj_jmin,xinj_jmax,yinj_jmin,yinj_jmax
    real(wp), dimension(1:nz) :: xinj3_jmin,yinj3_jmin,zinj3_jmin
    real(wp), dimension(1:nz) :: xinj3_jmax,yinj3_jmax,zinj3_jmax
    real(wp), dimension(:,:), allocatable :: damping_coeff_all
    ! ----------------------------------------------------------------------------

    ! Damping height
    ! ==============
    is_damping=.false.
    if ((ndy_RFM.ne.1).or.(nfy_RFM.ne.ngy)) is_damping=.true.

    if (is_damping) then
       if (ndy_RFM.ne.1)   h_damp(1)=h_damp(1)/(0.137_wp*(-log(1.0_wp-(0.01_wp)**0.1)))
       if (nfy_RFM.ne.ngy) h_damp(2)=h_damp(2)/(0.137_wp*(-log(1.0_wp-(0.01_wp)**0.1)))
    endif

    ! Scatter injection limit coordinates
    ! ===================================
    
    ! proc coordinate for lower and upper bounds
    cinj_jmin=int(ndy_RFM/ny)
    cinj_jmax=int(nfy_RFM/ny)
    
    xinj_jmin=0.0_wp; xinj_jmax=0.0_wp
    yinj_jmin=0.0_wp; yinj_jmax=0.0_wp
    ! Location at jmin
    if (coord(2)==cinj_jmin) then
       xinj_jmin=xc(1,ndy_RFM-coord(2)*ny)
       yinj_jmin=yc(1,ndy_RFM-coord(2)*ny)
    endif
    call MPI_ALLREDUCE(MPI_IN_PLACE,xinj_jmin,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
    call MPI_ALLREDUCE(MPI_IN_PLACE,yinj_jmin,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
    ! Location at jmax
    if (coord(2)==cinj_jmax) then
       xinj_jmax=xc(1,nfy_RFM-coord(2)*ny)
       yinj_jmax=yc(1,nfy_RFM-coord(2)*ny)
    endif
    call MPI_ALLREDUCE(MPI_IN_PLACE,xinj_jmax,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
    call MPI_ALLREDUCE(MPI_IN_PLACE,yinj_jmax,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)

    ! Calculation of damping coefficient
    ! ==================================
    if (is_damping) then
       ! Allocation
       allocate(damping_coeff(ndyt:nfyt))
       damping_coeff=1.0_wp
       ! Computation
       if ((h_damp(1).gt.0.0_wp).and.(h_damp(2).gt.0.0_wp)) then
          ! Distance to the injection location: ||X-Xinj||_2
          ! with  X=(x y)^T  &  Xinj(k)=(xinj yinj)^T
          do j=ndyt,nfyt
             if ((j+coord(2)*ny.gt.ndy_RFM).and.(j+coord(2)*ny.lt.nfy_RFM)) then
                damping_coeff(j)= (1.-exp(-((xc(1,j)-xinj_jmin)**2 &
                     +(yc(1,j)-yinj_jmin)**2)**0.5/(0.137_wp*h_damp(1))))**10 &
                     * (1.-exp(-((xinj_jmax-xc(1,j))**2 &
                     +(yinj_jmax-yc(1,j))**2)**0.5/(0.137_wp*h_damp(2))))**10
             else
                damping_coeff(j)=0.0_wp
             endif
          enddo
       elseif (h_damp(1).gt.0.0_wp) then
          do j=ndyt,nfyt
             if (j+coord(2)*ny.gt.ndy_RFM) then
                damping_coeff(j)= (1.-exp(-((xc(1,j)-xinj_jmin)**2 &
                     +(yc(1,j)-yinj_jmin)**2)**0.5/(0.137_wp*h_damp(1))))**10
             else
                damping_coeff(j)=0.0_wp
             endif
          enddo
       elseif (h_damp(2).gt.0.0_wp) then
          do j=ndyt,nfyt
             if (j+coord(2)*ny.lt.nfy_RFM) then
                damping_coeff(j)= (1.-exp(-((xinj_jmax-xc(1,j))**2 &
                     +(yinj_jmax-yc(1,j))**2)**0.5/(0.137_wp*h_damp(2))))**10
             else
                damping_coeff(j)=0.0_wp
             endif
          enddo
       endif
    endif
    
  end subroutine RFM_damping_function
    
end submodule smod_RFM_routines
