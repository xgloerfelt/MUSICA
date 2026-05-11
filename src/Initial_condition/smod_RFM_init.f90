!===============================================================================
submodule (mod_RFM) smod_RFM_init
!===============================================================================
  !> author: XG & AB
  !> date: November 2024
  !> Generation of Random Fourier Modes (RFM)
  !> Initialization routines
!=============================================================================== 
  use warnstop
  
contains

  !===============================================================================
  module subroutine init_RFM
  !===============================================================================
    !> Initialization of RFM modes
    !-----------------------------------------------------------------------------
    ! Nota MPI: this routine is run by all procs 
    !===============================================================================
    use mod_mpi_part ! <- access to sub-communicators
    use mod_bc_periodicity ! <- Lzp
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: nr
    ! ----------------------------------------------------------------------------
    real(wp) :: lnu
    real(wp) :: Lpz
    integer :: j
    
    ! Display message at screen
    ! =========================
    if (iproc==0) then
       write(*,*) repeat('-',70)
       write(*,*) 'Initialization of RFM synthetic turbulence'
       write(*,*) repeat('-',70)
    endif
          
    ! Determine procs where RFM are applied (and proc_leader_RFM)
    ! and create MPI communicator for RFM initializations
    !====================================================
    call RFM_mpi !!!! LAVORO IN CORSO for communicators !!

    ! Start with RFM to inject in Turbulent Boundary Layers (TBL)
    ! ===========================================================
    if (n_TBL_RFM>0) allocate(TBL(n_TBL_RFM))
    
    do nr=1,n_TBL_RFM

       if (iproc==iproc_leader_rfm) print *,'   delta_99',d99_TBL(1)
       
       ! Init Nmode RFM with log distribution
       ! ------------------------------------
       ! ~> number of RFM modes (per layer)
       Nmode=200
       ! ~> log distribution
       is_init_modes=.true.
       kdist='log'

       ! Activate two layer mode
       ! -----------------------
       twolayer_RFM=.true.
       
       ! Define anisotropy method
       ! ------------------------
       ! ~> S: Smirnov / C: Cholesky (Lund)
       anisotropy='C'
       ! ~> version for Cholesky [0: vector potential; 1: Lund; 2: Lund+Inverter; 3: Lund+Shifter]
       opt_chol=2

       ! Enforce periodicity in z (/!\ NOT ALL DEFINED be careful)
       ! ------------------------
       perio_RFM(1)=.false.
       perio_RFM(2)=.false.
       perio_RFM(3)=.true.
       perio_RFM(3)=.false.
       deltaz=z(2)-z(1)
       Lpz=z(nz)-z(1)+deltaz ! TO BE CHANGED
       
       ! Check statistical convergence
       ! -----------------------------
       is_check_conv=.false.

       ! Viscous length scale
       ! ---------------------
       lnu=muw_ref/rho_wall/utau_TBL(nr)

       ! Allocate RFM modes
       ! ------------------
       ! for TBL at jmin and/or jmax
       if ((loc_TBL(nr)==3).or.(loc_TBL(nr)==4)) then
          if (twolayer_RFM) then
             allocate(TBL(nr)%sig1i(Nmode,ny))
             allocate(TBL(nr)%sig2i(Nmode,ny))
             allocate(TBL(nr)%sig3i(Nmode,ny))
             allocate(TBL(nr)%sig1o(Nmode,ny))
             allocate(TBL(nr)%sig2o(Nmode,ny))
             allocate(TBL(nr)%sig3o(Nmode,ny))
             if (anisotropy=='S') then
                allocate(TBL(nr)%k1i(Nmode,ny))
                allocate(TBL(nr)%k2i(Nmode,ny))
                allocate(TBL(nr)%k3i(Nmode,ny))
                allocate(TBL(nr)%k1o(Nmode,ny))
                allocate(TBL(nr)%k2o(Nmode,ny))
                allocate(TBL(nr)%k3o(Nmode,ny))
                allocate(TBL(nr)%vr(3,3,ny))
             else
                allocate(TBL(nr)%xk1i(Nmode))
                allocate(TBL(nr)%xk2i(Nmode))
                allocate(TBL(nr)%xk3i(Nmode))
                allocate(TBL(nr)%xk1o(Nmode))
                allocate(TBL(nr)%xk2o(Nmode))
                allocate(TBL(nr)%xk3o(Nmode))
             endif
          else
             allocate(TBL(nr)%sig1(Nmode,ny))
             allocate(TBL(nr)%sig2(Nmode,ny))
             allocate(TBL(nr)%sig3(Nmode,ny))
             if (anisotropy=='S') then
                allocate(TBL(nr)%k1(Nmode,ny))
                allocate(TBL(nr)%k2(Nmode,ny))
                allocate(TBL(nr)%k3(Nmode,ny))
                allocate(TBL(nr)%vr(3,3,ny))
             else
                allocate(TBL(nr)%xk1(Nmode))
                allocate(TBL(nr)%xk2(Nmode))
                allocate(TBL(nr)%xk3(Nmode))
             endif
          endif
          allocate(TBL(nr)%psi(Nmode),TBL(nr)%omn(Nmode))
       ! for TBL at kmin and/or kmax
       elseif ((loc_TBL(nr)==5).or.(loc_TBL(nr)==6)) then
          if (twolayer_RFM) call mpistop('twolayer mode not implemented yet !',1)
          allocate(TBL(nr)%sig1(Nmode,nz))
          allocate(TBL(nr)%sig2(Nmode,nz))
          allocate(TBL(nr)%sig3(Nmode,nz))
          if (anisotropy=='S') then
             allocate(TBL(nr)%k1(Nmode,nz))
             allocate(TBL(nr)%k2(Nmode,nz))
             allocate(TBL(nr)%k3(Nmode,nz))
             allocate(TBL(nr)%vr(3,3,nz))
          else
             allocate(TBL(nr)%xk1(Nmode))
             allocate(TBL(nr)%xk2(Nmode))
             allocate(TBL(nr)%xk3(Nmode))
          endif
          allocate(TBL(nr)%psi(Nmode),TBL(nr)%omn(Nmode))
       endif
       
    !print *,'period Lz',Lpz,Lzp
    !print *,'xkmin,xkmax',xkmin,xkmax
!!$    if (anisotropy=='S') Tu_TBL=1.4*Tu_TBL
!!$    if (anisotropy=='C') Tu_TBL=2.*Tu_TBL
!!$    print *,'ampl_TBL',Tu_TBL

       if (twolayer_RFM) then
          
          ! Height of inner layer
          ! ---------------------
          ! used to define the blending function
          h_layer=0.2_wp ! *d99

          ! Define RFM parameters for inner layer
          ! -------------------------------------
          ! ~> Kolmogorov scale estimated (init value)
          xkkol=5.0_wp*lnu
          ! ~> no turbulence time evolution
          time_turb='N'
          ! ~> integral length scale based on lnu (viscous length scale)
          Lf_TBL=16.0_wp*lnu
          ! ~> wavenumber bounds
          xkmin=twopi/d99_TBL(nr)*2.0_wp
          xkmax=1.0_wp/(5.0_wp*lnu)

          ! init RFM variables
          ! ------------------
          call init_RFM_TBL(nr)

          ! store RFM variables
          ! -------------------
          !TBL(nr)%psi=psi
          !TBL(nr)%omn=omn
          if (anisotropy=='S') then
             TBL(nr)%k1i=xk1s 
             TBL(nr)%k2i=xk2s 
             TBL(nr)%k3i=xk3s
             TBL(nr)%sig1i=sigma1s
             TBL(nr)%sig2i=sigma2s
             TBL(nr)%sig3i=sigma3s
             TBL(nr)%vr=vr
          elseif (anisotropy=='C') then
             if (opt_chol==2) then
                TBL(nr)%xk1i=xk1 
                TBL(nr)%xk2i=xk2 
                TBL(nr)%xk3i=xk3
                TBL(nr)%sig1i=sigma1s
                TBL(nr)%sig2i=sigma2s
                TBL(nr)%sig3i=sigma3s
             else
                call mpistop('twolayer mode only for Lund+Inverter version',1)
             endif
          endif

          ! free memory
          ! -----------
          if (allocated(xk1s)) deallocate(xk1s,xk2s,xk3s,vr)
          deallocate(sigma1s,sigma2s,sigma3s)
          deallocate(psi,omn)
          deallocate(xkn,dxkn,vkm,utilde,qtilde,xk1,xk2,xk3)          

          ! Define RFM parameters for outer layer
          ! -------------------------------------
          ! ~> Kolmogorov scale estimated (init value)
          xkkol=5.0_wp*lnu
          ! ~> no turbulence time evolution
          time_turb='N'
          ! ~> integral length scale based on d99 (outer length scale)
          Lf_TBL=0.15_wp*d99_TBL(nr)
          ! ~> wavenumber bounds
          xkmin=twopi/(2.0_wp*d99_TBL(nr))
          xkmax=1.0_wp/(5.0_wp*lnu)

          ! init RFM variables
          ! ------------------
          call init_RFM_TBL(nr)

          ! store RFM variables
          ! -------------------
          if (anisotropy=='S') then
             TBL(nr)%k1o=xk1s 
             TBL(nr)%k2o=xk2s 
             TBL(nr)%k3o=xk3s
             TBL(nr)%sig1o=sigma1s
             TBL(nr)%sig2o=sigma2s
             TBL(nr)%sig3o=sigma3s
          elseif (anisotropy=='C') then
             if (opt_chol==2) then
                TBL(nr)%xk1o=xk1 
                TBL(nr)%xk2o=xk2 
                TBL(nr)%xk3o=xk3
                TBL(nr)%sig1o=sigma1s
                TBL(nr)%sig2o=sigma2s
                TBL(nr)%sig3o=sigma3s
             else
                call mpistop('twolayer mode only for Lund+Inverter version',1)
             endif
          endif
                       
          ! free memory
          ! -----------
          if (allocated(xk1s)) deallocate(xk1s,xk2s,xk3s,vr)
          deallocate(sigma1s,sigma2s,sigma3s)
          deallocate(psi,omn)
          deallocate(xkn,dxkn,vkm,utilde,qtilde,xk1,xk2,xk3)          
          deallocate(Lij)

          ! Compute function to correct inhomogeneous RFM amplitude
          ! -------------------------------------------------------
          ! resulting from TKE depletion (eg Guo's inverter)
          if ((anisotropy=='C').and.(opt_chol==2)) &
               call RFM_correct_ampl(nr,ampl_TBL)

       else
          
          ! Define RFM parameters for TBL (single layer mode)
          ! -----------------------------
          ! ~> Kolmogorov scale estimated (init value)
          xkkol=5.0_wp*lnu
          ! ~> no turbulence time evolution
          time_turb='N'
          ! ~> integral length scale deduced from d99
          Lf_TBL=0.3_wp*d99_TBL(nr)
          ! ~> wavenumber bounds
          xkmin=twopi/Lpz
          xkmax=150.0_wp/Lpz
          
!!$          ! ~> integral length scale based on lnu (viscous length scale)
!!$          Lf_TBL=10.0_wp*muw_ref/rho_wall/utau_TBL(nr)
!!$          ! ~> wavenumber bounds
!!$          xkmin=twopi/(5.0_wp*d99_TBL(nr))
!!$          xkmax=1.0_wp/(5.0_wp*lnu)

          ! init RFM variables
          ! ------------------
          call init_RFM_TBL(nr)

          ! store RFM variables
          ! -------------------
          TBL(nr)%psi=psi
          TBL(nr)%omn=omn
          if (anisotropy=='S') then
             TBL(nr)%k1=xk1s 
             TBL(nr)%k2=xk2s 
             TBL(nr)%k3=xk3s
             TBL(nr)%sig1=sigma1s
             TBL(nr)%sig2=sigma2s
             TBL(nr)%sig3=sigma3s
             TBL(nr)%vr=vr
          elseif (anisotropy=='C') then
             if (opt_chol==0) then
                TBL(nr)%xk1=xk1 
                TBL(nr)%xk2=xk2 
                TBL(nr)%xk3=xk3
                TBL(nr)%sig1=sigma1s
                TBL(nr)%sig2=sigma2s
                TBL(nr)%sig3=sigma3s
             elseif (opt_chol==1) then
                TBL(nr)%xk1=xk1 
                TBL(nr)%xk2=xk2 
                TBL(nr)%xk3=xk3
                do j=1,ny
                   TBL(nr)%sig1(:,j)=sigma1
                   TBL(nr)%sig2(:,j)=sigma2
                   TBL(nr)%sig3(:,j)=sigma3
                enddo
             elseif (opt_chol==2) then
                TBL(nr)%xk1=xk1 
                TBL(nr)%xk2=xk2 
                TBL(nr)%xk3=xk3
                TBL(nr)%sig1=sigma1s
                TBL(nr)%sig2=sigma2s
                TBL(nr)%sig3=sigma3s
             elseif (opt_chol==3) then
                TBL(nr)%xk1=xk1 
                TBL(nr)%xk2=xk2 
                TBL(nr)%xk3=xk3
                TBL(nr)%sig1=sigma1s
                TBL(nr)%sig2=sigma2s
                TBL(nr)%sig3=sigma3s
             endif
          endif

          ! free memory
          ! -----------
          if (allocated(xk1s)) deallocate(xk1s,xk2s,xk3s,vr)
          deallocate(sigma1s,sigma2s,sigma3s)
          deallocate(psi,omn)
       endif
              
    enddo

    ! Initialization of RFM modes for Free-Stream Turbulence (and CHAN)
    ! ======================================================
    if (is_RFM_FST) then

       ! Read RFM mode parameters (and consistency checks)
       ! -----------------------
       call read_param_RFM
       
       ! ~> enforce periodicities
       perio_RFM(1)=.false.
       perio_RFM(2)=.true.
       perio_RFM(3)=.true.
       !perio_RFM(2)=.false.
       !perio_RFM(3)=.false.

       ! init RFM variables
       ! ------------------
       call init_RFM_FST

    endif

    is_field=.false.

  end subroutine init_RFM

end submodule smod_RFM_init
