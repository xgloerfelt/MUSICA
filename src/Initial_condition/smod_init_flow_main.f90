!===============================================================================
submodule (mod_init_flow) smod_init_flow_main
  !===============================================================================
  !> author: XG
  !> date: November 2024
  !> Submodule to initialize flow: main routines
  !=============================================================================== 

contains

  !===============================================================================
  module subroutine init_flow
  !===============================================================================
    !> Initialization of flow variables
  !===============================================================================
    use mod_eos
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    ! ----------------------------------------------------------------------------

   if (iproc.eq.0) then
      print *,repeat('=',70)
      print *,'Field initializations'
      print *,repeat('=',70)
   endif
   
    ! Redimensionalize grid for dimensional initialization
    ! ====================================================
    if (is_adim) then
       xc=xc*L_ref
       yc=yc*L_ref
       z=z*L_ref
    endif
    
    ! Initialization of thermodynamic variables to reference values
    ! =============================================================
    rho= rho_ref
    prs= p_ref
    Tmp= T_ref
    if (ACT) then
       prs= 100000.0_wp!p_ref
       Tmp= 288.0_wp!T_ref
       rho= prs/(rg*Tmp)
    endif

    ! First initialization of velocity components
    ! ===========================================
    uu= 0.0_wp
    vv= 0.0_wp
    ww= 0.0_wp

!!$    ! General initialization
!!$    ! ----------------------
!!$    if (is_RFM) call init_RFM

    ! Particular initializations [in smod_init_flow_cases]
    ! ==========================
    if (TGV) call init_tgv   ! Taylor-Green-Vortex
    
    ! if not is_RFM, random velocities in channel flow
    ! if is_RFM, mean field added here, based on database
    if (CHAN) call init_vel_chan
    
    if (PHILL) call mpistop('PHILL unplugged',0)
    
    if (CYL) call init_vel_cyl ! potential flow past cylinder

    if (TURB) call init_turbine ! turbine flow

    if ((SRC).or.(CAV).or.(SHIT)) then
       ! constant u
       uu= Uc1*u_ref
       vv= Uc2*u_ref
       ww= Uc3*u_ref
    endif

    if (STBL) then
       uu=u_ref
       ! boundary layers
       call init_addBL
       call add_BL
     endif

    ! actuator case
    if (ACT) call mpistop('ACT unplugged',0)

    ! LE configuration  /!\ Completely obsolete, LE case needs to be reimplemented
    if (LE) call mpistop('LE unplugged',0)

    ! Trailing-edge configuration
    if (TE) call mpistop('TE unplugged',0)

    ! Add pulse
    ! =========
    if (is_pulse) call add_pulse

    ! Add vortex
    ! ==========
    if (is_vortex) call mpistop('vortex unplugged',0)

    ! Initialization of conservative variables from primitive variables
    ! =================================================================
    ! momenta
    rhou = rho*uu
    rhov = rho*vv
    rhow = rho*ww
    ! total energy
    do k=ndzt,nfzt
       do j=ndyt,nfyt
          do i=ndxt,nfxt
             rhoe(i,j,k)= rho(i,j,k)*(ecalc_tro(Tmp(i,j,k),rho(i,j,k)) &
                        + 0.5_wp*(uu(i,j,k)**2+vv(i,j,k)**2+ww(i,j,k)**2))
          enddo
       enddo
    enddo
    
  end subroutine init_flow

  !===============================================================================
  module subroutine adim_init
  !===============================================================================
    !> Non-dimensionalizaton of initial flow variables
    !> /!\ PFG EoS only for the moment
  !===============================================================================
    use mod_fluid    ! <- for gam,gam1,cpfg,cvfg
    use mod_tranprop ! <- for var2
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp) :: p_adim
    ! ----------------------------------------------------------------------------
    
    if (iproc.eq.0) then
       print *,repeat('=',70)
       print *,'Non-dimensionalizaton'
       print *,repeat('=',70)
    endif

    ! Pressure scale
    ! ==============
    p_adim=rho_ref*u_ref**2

    ! Non-dimensionalization of conservative variables
    ! ================================================
    rho =rho/rho_ref
    rhou=rhou/rho_ref/u_ref
    rhov=rhov/rho_ref/u_ref
    rhow=rhow/rho_ref/u_ref
    rhoe=rhoe/p_adim

    ! Init ghost cells of thermo var.
    prs=prs/p_adim
    Tmp=Tmp/T_ref
    
    ! Adim wall temperature
    T_wall=T_wall/T_ref
    
    ! Non-dimensionalization of gas constant
    ! ======================================
    rg=1.0_wp/gam/Mach**2

    ! NOTA: the non-dimensional sound speed is c=sqrt(T)
    !       with c_ref=sqrt(gam*rg*T_ref)
    !  -> we use instead c'=sqrt(gam*rg_adim*T)=sqrt(T)/Mach=c/Mach
    !     such that when facor c/Mach appear, they are c_=c'
    !  -> this trick avoid changing the writing of boundary conditions
    
    ! update specific heats
    ! ---------------------
    cpfg= gam/gam1*rg
    cvfg= 1.0_wp/gam1*rg
    
    ! Non-dimensionalization of transport properties
    ! ==============================================
    
    ! Non-dimensional factor for viscosity
    ! ------------------------------------
    Re_ref=L_ref*rho_ref*u_ref/mu_ref
    iRe=1.0_wp/Re_ref
    
    ! Non-dimensional viscosity parameters for PFG/VDW EoS
    ! ------------------------------------
    if (visc_type=='K') then
       ! constants for Keyes' law
       if( fluidname.eq.'air') then
          mu0= 1.488e-6_wp/mu_ref*sqrt(T_ref)
          S0 = 122.1_wp/T_ref
          var1=-5.0_wp/T_ref
       elseif (fluidname.eq.'nitrogen') then
          mu0= 1.418e-6_wp/mu_ref*sqrt(T_ref)
          S0 = 116.4_wp/T_ref
          var1=-5.0_wp/T_ref
       endif
    else
       if( fluidname.eq.'air') then
          ! constants for Sutherland/Power law
          T0 = 273.0_wp/T_ref
          mu0= 1.716e-5_wp/mu_ref
          S0 = 110.4_wp/T_ref
          ! store shortcut quantities for Sutherland
          cS0 = 1.4579326545176254e-06_wp/mu_ref*sqrt(T_ref)
          var1=1.0_wp+S0/T0
       elseif (fluidname.eq.'pp11') then ! power law for PP11
          ! constants for Power law
          T0 = Tc/T_ref
          mu0= 2.5e-5_wp/mu_ref
       endif
    endif

    ! update var2 for thermal conductivity
    ! ------------------------------------
    var2 = cpfg/Pr
    
    ! Re-apply non-dimensionalization of grid
    ! =======================================
    ! * first, nondimensional in grid_extend to compute metrics
    ! * next, dimensional in initialization routines (init_flow,RFM,...)
    ! * finally made nondimensional
    xc=xc/L_ref
    yc=yc/L_ref
    z=z/L_ref
    
  end subroutine adim_init

  !===============================================================================
  module subroutine init_thermo
  !===============================================================================
    !> Generic initialization of primitive variables
    !  [needed to be sure that unused ghost cells are filled once]
  !===============================================================================
    use mod_eos
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,j,k
    ! ----------------------------------------------------------------------------

    ! Initialization of arrays to reference values
    ! ============================================
    rho= rho_ref
    prs= p_ref
    Tmp= T_ref
    do k=ndzt,nfzt
       do j=ndyt,nfyt
          do i=ndxt,nfxt
             rhoe(i,j,k)= rho(i,j,k)*ecalc_tro(Tmp(i,j,k),rho(i,j,k))
          enddo
       enddo
    enddo

  end subroutine init_thermo

  !=============================================================================
  module subroutine init_BC_ref
  !=============================================================================
    !> initialization of reference field for BCs
  !=============================================================================
    use mod_utils
    use mod_eos
    use mod_block      !temporary
    use mod_mpi_part   !temporary
    use mod_io_restart_BCref
    implicit none
    !---------------------------------------------------------------------------
    integer :: l,l1,l2,ng1_,ng2_,n1_,n2_,i1,i2,i3,ig1,ig2,d1,d2,nproc_l1
    integer :: fh
    logical :: iexist
    integer, dimension(MPI_STATUS_SIZE) :: statut
    character(len=31) :: ref_name='BC_profiles/bc_prof_imin_bl.bin'
    character(:), allocatable :: ref_file
    real(wp) :: p_adim
    real(wp) :: Temp ! temperature
    real(wp) :: roe ! ro*internal energy
    ! /!\ _ref changed in ref (ex: u_ref -> uref) XG May25
    real(wp), dimension(:,:), allocatable :: roref,rouref,rovref,rowref,roeref
    real(wp), dimension(:,:), allocatable :: cref,prsref ! for T&D
    real(wp), dimension(:,:), allocatable :: H0ref,uref,vref,wref,sref
    !---------------------------------------------------------------------------

    is_BCref_init = .true.

    ! Check if reference values has been saved previously
    ! ===================================================
    ! Not read if is_read_ref is true
    ref_file='restart_BCref.bin'
    inquire(file=ref_file, exist=iexist)
    if ((is_read_ref).or.(iexist)) is_BCref_init=.false.
    if ((idepart.eq.1).and.(.not.is_read_ref)) is_BCref_init=.true.
    if ((is_init_2D3D).and.(.not.is_read_ref)) then
       is_BCref_init=.true.
       if ((iexist).and.(iproc.eq.0)) call system('rm '//trim(ref_file))
    endif

    ! Display type of application for reference values
    ! ================================================
    if (iproc.eq.0) then
       print *,repeat('-',70)
       print *,'Init reference values in BC (init_BC_ref)'
       print *,repeat('-',70)
       if (is_read_ref) then
          print *,'    Reference values imposed from a BC file:'
       else if (is_BCref_init) then
          print *,'    Reference values initialized from field'
       else
          print *,'    Reference values read from previous run: restart_BCref.bin'
       endif
    endif

    ! Loop on each faces
    ! ==================
    do l=1,6

       ! Initialization of BC reference values on profiles
       ! -------------------------------------------------
       ! face 1 (imin): (l1,l2)==(1,1)
       ! face 2 (imax): (l1,l2)==(1,2)
       ! face 3 (jmin): (l1,l2)==(2,1)
       ! face 4 (jmax): (l1,l2)==(2,2)
       ! face 5 (kmin): (l1,l2)==(3,1)
       ! face 6 (kmax): (l1,l2)==(3,2)
       l1 = (l+1)/2
       l2 = l-(l1-1)*2

       if (l1.eq.1) then
          ng1_=ngy; ng2_=ngz; n1_=ny; n2_=nz; d1=2; d2=3; nproc_l1=ndomx
       elseif (l1.eq.2) then
          ng1_=ngx; ng2_=ngz; n1_=nx; n2_=nz; d1=1; d2=3; nproc_l1=ndomy
       elseif (l1.eq.3) then
          ng1_=ngx; ng2_=ngy; n1_=nx; n2_=ny; d1=1; d2=2; nproc_l1=ndomz
       endif

       ! Read from reference BC profile files
       ! ------------------------------------
       if (is_read_ref) then
          ! Reference file name
          ref_file = trim(ref_name)
          if (l.eq.1) then
             ref_file(21:24)='imin'
          else if (l.eq.2) then
             ref_file(21:24)='imax'
          else if (l.eq.3) then
             ref_file(21:24)='jmin'
          else if (l.eq.4) then
             ref_file(21:24)='jmax'
          else if (l.eq.5) then
             ref_file(21:24)='kmin'
          else if (l.eq.6) then
             ref_file(21:24)='kmax'
          endif
          ref_file = ref_file(1:27)//trim(numchar(nob(iproc)))//'.bin'

          ! Verification of existence (needed if BC_face(l1,l2)%is_mean_ref)
          inquire(file=ref_file, exist=iexist)
          if ((.not.iexist).and.(BC_face(l1,l2)%is_mean_ref)) then
             call mpistop('Reference profile '//ref_file//' does not exist!',1)
          endif

          ! Read from a reference file
          ! --------------------------
          if (iexist) then
             ! Each proc of the block open the file
             call MPI_FILE_OPEN(COMM_intrablock,ref_file, &
               MPI_MODE_RDONLY, MPI_INFO_NULL,fh,info)

             ! Only the proc concerned allocate ref variables
             if (BC_face(l1,l2)%is_mean_ref) then
                ! Indication of what is read
                if ((coord(l1).eq.0).or.(coord(l1).eq.nproc_l1-1)) &
                     print *,"     Block ",trim(numchar(nob(iproc)))," ~> reading ref. for BC ",ref_file(21:24)

                ! If turbomachine condition, only 5 reference variables needed
                if (BC_face(l1,l2)%sort==-4) then
                   ! Temporary arrays for the ref bc block
                   allocate(H0ref(ng1_,ng2_),sref(ng1_,ng2_), &
                            uref(ng1_,ng2_),vref(ng1_,ng2_),wref(ng1_,ng2_))
                   allocate(BC_face(l1,l2)%Uref(1:n1_,1:n2_,5))

                   ! Reading variables
                   call MPI_FILE_READ(fh,H0ref,size(H0ref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,uref,size(uref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,vref,size(vref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,wref,size(wref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,sref,size(sref),MPI_DOUBLE_PRECISION,statut,info)

                else
                   ! Temporary arrays for the ref bc block
                   allocate( roref(ng1_,ng2_),rouref(ng1_,ng2_), &
                             rovref(ng1_,ng2_),rowref(ng1_,ng2_), &
                             prsref(ng1_,ng2_),roeref(ng1_,ng2_),cref(ng1_,ng2_))
                   allocate(BC_face(l1,l2)%Uref(1:n1_,1:n2_,10))

                   ! Reading variables
                   call MPI_FILE_READ(fh,roref,size(roref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,rouref,size(rouref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,rovref,size(rovref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,rowref,size(rowref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,roeref,size(roeref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,prsref,size(prsref),MPI_DOUBLE_PRECISION,statut,info)
                   call MPI_FILE_READ(fh,cref,size(cref),MPI_DOUBLE_PRECISION,statut,info)
                endif

             endif

             ! Each proc of the block close the file
             call MPI_FILE_CLOSE(fh,info)

          endif

          if (BC_face(l1,l2)%is_mean_ref) then

             ! Filling reference values
             if ((BC_face(l1,l2)%sort==-4).and.(iexist)) then
                do i1=1,n1_
                   do i2=1,n2_
                      ig1 = i1 + coord(d1)*n1_
                      ig2 = i2 + coord(d2)*n2_
                      BC_face(l1,l2)%Uref(i1,i2,1)=H0ref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,2)=uref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,3)=vref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,4)=wref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,5)=sref(ig1,ig2)
                   enddo
                enddo

                deallocate(H0ref,uref,vref,wref,sref)
             elseif (iexist) then
                do i1=1,n1_
                   do i2=1,n2_
                      ig1 = i1 + coord(d1)*n1_
                      ig2 = i2 + coord(d2)*n2_
                      BC_face(l1,l2)%Uref(i1,i2,1) =roref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,2) =rouref(ig1,ig2)/roref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,3) =rovref(ig1,ig2)/roref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,4) =rowref(ig1,ig2)/roref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,5) =prsref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,6) =cref(ig1,ig2)**2
                      BC_face(l1,l2)%Uref(i1,i2,7) =rouref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,8) =rovref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,9) =rowref(ig1,ig2)
                      BC_face(l1,l2)%Uref(i1,i2,10)=roeref(ig1,ig2)
                   enddo
                enddo
                deallocate(roref,rouref,rovref,rowref,prsref,roeref,cref)
             else
                call mpistop('Reference profiles for BCs do not exist !',1)
             endif
          endif

       ! Based on field values
       ! ---------------------
       elseif (is_BCref_init) then

          if (BC_face(l1,l2)%is_mean_ref) then
             ! BC_face%Uref is allocated here <- TO BE CHANGED ?
             allocate(BC_face(l1,l2)%Uref(1:n1_,1:n2_,10))

             if (l1.eq.1) then
                i3 = 1
                if (l2.eq.2) i3=nx
                ! Filling reference values
                if ((idepart.eq.FROM_SCRATCH).or.(.not.is_bc_TD(l1,l2))) then

                   do i1=1,n1_
                      do i2=1,n2_
                         BC_face(l1,l2)%Uref(i1,i2,1) =rho(i3,i1,i2)
                         BC_face(l1,l2)%Uref(i1,i2,2) =rhou(i3,i1,i2)/rho(i3,i1,i2)
                         BC_face(l1,l2)%Uref(i1,i2,3) =rhov(i3,i1,i2)/rho(i3,i1,i2)
                         BC_face(l1,l2)%Uref(i1,i2,4) =rhow(i3,i1,i2)/rho(i3,i1,i2)
                         BC_face(l1,l2)%Uref(i1,i2,7) =rhou(i3,i1,i2)
                         BC_face(l1,l2)%Uref(i1,i2,8) =rhov(i3,i1,i2)
                         BC_face(l1,l2)%Uref(i1,i2,9) =rhow(i3,i1,i2)
                         BC_face(l1,l2)%Uref(i1,i2,10)=rhoe(i3,i1,i2)
                      enddo
                   enddo

                   if (is_adim) then
                      if ((is_similarity).and.(.not.is_curv)) then
                         ! c2 and P_ref based on reference values
                         do i1=1,n1_
                            do i2=1,n2_
                               BC_face(l1,l2)%Uref(i1,i2,5)=p_ref/(rho_ref*u_ref**2)
                               BC_face(l1,l2)%Uref(i1,i2,6)=sqrt(gam*rg)
                            enddo
                         enddo
                      else
                         do i1=1,n1_
                            do i2=1,n2_
                               ! /!\ pcalc_roero take roe not roE (total) as input ! XG Nov2024
                               ! subtract kinetic energy
                               roe=rhoe(i3,i1,i2)-0.5_wp*(rhou(i3,i1,i2)**2+rhov(i3,i1,i2)**2+rhow(i3,i1,i2)**2)/rho(i3,i1,i2)
                               BC_face(l1,l2)%Uref(i1,i2,5)=pcalc_roero(roe,rho(i3,i1,i2),Tmp(i3,i1,i2))
                               Temp=tcalc_roero(rhoe(i3,i1,i2),rho(i3,i1,i2),Tmp(i3,i1,i2))
                               BC_face(l1,l2)%Uref(i1,i2,6)=c2calc_tro(Temp,rho(i3,i1,i2))
                               !BC_face(l1,l2)%Uref(i1,i2,6)= Temp
                            enddo
                         enddo
                      endif
                   else
                      if ((is_similarity).and.(.not.is_curv)) then
                         ! c2 and P_ref based on reference values
                         do i1=1,n1_
                            do i2=1,n2_
                               BC_face(l1,l2)%Uref(i1,i2,5)=p_ref
                               BC_face(l1,l2)%Uref(i1,i2,6)=c2calc_tro(T_ref,rho_ref)
                               !!XG BC_face(l1,l2)%Uref(i1,i2,5) = pcalc_roero(rhoe(i3,i1,i2),rho(i3,i1,i2),Tmp(i3,i1,i2))
                               !!XG Temp=tcalc_roero(rhoe(i3,i1,i2),rho(i3,i1,i2),Tmp(i3,i1,i2))
                               !!XG BC_face(l1,l2)%Uref(i1,i2,6) = Temp
                            enddo
                         enddo
                      else
                         do i1=1,n1_
                            do i2=1,n2_
                               ! /!\ pcalc_roero take roe not roE (total) as input ! XG Nov2024
                               ! subtract kinetic energy
                               roe=rhoe(i3,i1,i2)-0.5_wp*(rhou(i3,i1,i2)**2+rhov(i3,i1,i2)**2+rhow(i3,i1,i2)**2)/rho(i3,i1,i2)
                               BC_face(l1,l2)%Uref(i1,i2,5)=pcalc_roero(roe,rho(i3,i1,i2),Tmp(i3,i1,i2))
                               Temp=tcalc_roero(rhoe(i3,i1,i2),rho(i3,i1,i2),Tmp(i3,i1,i2))
                               BC_face(l1,l2)%Uref(i1,i2,6)=c2calc_tro(Temp,rho(i3,i1,i2))
                               !BC_face(l1,l2)%Uref(i1,i2,6)= Temp
                            enddo
                         enddo
                      endif
                   endif
                else
                   do i1=1,n1_
                      do i2=1,n2_
                         BC_face(l1,l2)%Uref(i1,i2,1)=BC_face(l1,l2)%U0(1,i1,i2,1)
                         BC_face(l1,l2)%Uref(i1,i2,2)=BC_face(l1,l2)%U0(1,i1,i2,2)
                         BC_face(l1,l2)%Uref(i1,i2,3)=BC_face(l1,l2)%U0(1,i1,i2,3)
                         BC_face(l1,l2)%Uref(i1,i2,4)=BC_face(l1,l2)%U0(1,i1,i2,4)
                         BC_face(l1,l2)%Uref(i1,i2,5)=BC_face(l1,l2)%U0(1,i1,i2,5)
                         BC_face(l1,l2)%Uref(i1,i2,6)=BC_face(l1,l2)%U0(1,i1,i2,6)
                         BC_face(l1,l2)%Uref(i1,i2,7)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,2)
                         BC_face(l1,l2)%Uref(i1,i2,8)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,3)
                         BC_face(l1,l2)%Uref(i1,i2,9)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,4)
                         BC_face(l1,l2)%Uref(i1,i2,10)=BC_face(l1,l2)%U0(1,i1,i2,1)* &
                              ecalc_pro(BC_face(l1,l2)%U0(1,i1,i2,6),BC_face(l1,l2)%U0(1,i1,i2,1),T_ref)
                      enddo
                   enddo
                endif

             elseif (l1.eq.2) then
                i3 = 1
                if (l2.eq.2) i3=ny
                ! Filling reference values
                if ((idepart.eq.FROM_SCRATCH).or.(.not.is_bc_TD(l1,l2))) then
                   do i1=1,n1_
                      do i2=1,n2_
                         BC_face(l1,l2)%Uref(i1,i2,1) = rho(i1,i3,i2)
                         BC_face(l1,l2)%Uref(i1,i2,2) = rhou(i1,i3,i2)/rho(i1,i3,i2)
                         BC_face(l1,l2)%Uref(i1,i2,3) = rhov(i1,i3,i2)/rho(i1,i3,i2)
                         BC_face(l1,l2)%Uref(i1,i2,4) = rhow(i1,i3,i2)/rho(i1,i3,i2)
                         Temp=tcalc_roero(rhoe(i1,i3,i2),rho(i1,i3,i2),Tmp(i1,i3,i2)) 
                         ! subtract kinetic energy
                         roe=rhoe(i1,i3,i2)-0.5_wp*(rhou(i1,i3,i2)**2+rhov(i1,i3,i2)**2+rhow(i1,i3,i2)**2)/rho(i1,i3,i2)
                         BC_face(l1,l2)%Uref(i1,i2,5) = pcalc_roero(rhoe(i1,i3,i2),rho(i1,i3,i2),Temp)
                         BC_face(l1,l2)%Uref(i1,i2,6) = c2calc_tro(Temp,rho(i1,i3,i2))
                         ! BC_face(l1,l2)%Uref(i1,i2,6) = c2calc_tro(Tmp(i1,i3,i2),rho(i1,i3,i2)) XG WHY ????
                         BC_face(l1,l2)%Uref(i1,i2,7) = rhou(i1,i3,i2)
                         BC_face(l1,l2)%Uref(i1,i2,8) = rhov(i1,i3,i2)
                         BC_face(l1,l2)%Uref(i1,i2,9) = rhow(i1,i3,i2)
                         BC_face(l1,l2)%Uref(i1,i2,10) =rhoe(i1,i3,i2)
                      enddo
                   enddo
                else
                   do i1=1,n1_
                      do i2=1,n2_
                         BC_face(l1,l2)%Uref(i1,i2,1)=BC_face(l1,l2)%U0(1,i1,i2,1)
                         BC_face(l1,l2)%Uref(i1,i2,2)=BC_face(l1,l2)%U0(1,i1,i2,2)
                         BC_face(l1,l2)%Uref(i1,i2,3)=BC_face(l1,l2)%U0(1,i1,i2,3)
                         BC_face(l1,l2)%Uref(i1,i2,4)=BC_face(l1,l2)%U0(1,i1,i2,4)
                         BC_face(l1,l2)%Uref(i1,i2,5)=BC_face(l1,l2)%U0(1,i1,i2,5)
                         BC_face(l1,l2)%Uref(i1,i2,6)=BC_face(l1,l2)%U0(1,i1,i2,6)
                         BC_face(l1,l2)%Uref(i1,i2,7)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,2)
                         BC_face(l1,l2)%Uref(i1,i2,8)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,3)
                         BC_face(l1,l2)%Uref(i1,i2,9)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,4)
                         BC_face(l1,l2)%Uref(i1,i2,10)=BC_face(l1,l2)%U0(1,i1,i2,1)* &
                              ecalc_pro(BC_face(l1,l2)%U0(1,i1,i2,6),BC_face(l1,l2)%U0(1,i1,i2,1),T_ref)
                      enddo
                   enddo
                endif
             else if (l1.eq.3) then
                i3 = 1
                if (l2.eq.2) i3=nz
                ! Filling reference values
                if ((idepart.eq.FROM_SCRATCH).or.(.not.is_bc_TD(l1,l2))) then
                   do i1=1,n1_
                      do i2=1,n2_
                         BC_face(l1,l2)%Uref(i1,i2,1) = rho(i1,i2,i3)
                         BC_face(l1,l2)%Uref(i1,i2,2) = rhou(i1,i2,i3)/rho(i1,i2,i3)
                         BC_face(l1,l2)%Uref(i1,i2,3) = rhov(i1,i2,i3)/rho(i1,i2,i3)
                         BC_face(l1,l2)%Uref(i1,i2,4) = rhow(i1,i2,i3)/rho(i1,i2,i3)
                         Temp=tcalc_roero(rhoe(i1,i2,i3),rho(i1,i2,i3),Tmp(i1,i2,i3))
                         ! subtract kinetic energy
                         roe=rhoe(i1,i2,i3)-0.5_wp*(rhou(i1,i2,i3)**2+rhov(i1,i2,i3)**2+rhow(i1,i2,i3)**2)/rho(i1,i2,i3)
                         BC_face(l1,l2)%Uref(i1,i2,5) = pcalc_roero(roe,rho(i1,i2,i3),Temp)
                         BC_face(l1,l2)%Uref(i1,i2,6) = c2calc_tro(Temp,rho(i1,i2,i3))
                         ! BC_face(l1,l2)%Uref(i1,i2,6) = c2calc_tro(Tmp(i1,i2,i3),rho(i1,i2,i3))
                         BC_face(l1,l2)%Uref(i1,i2,7) = rhou(i1,i2,i3)
                         BC_face(l1,l2)%Uref(i1,i2,8) = rhov(i1,i2,i3)
                         BC_face(l1,l2)%Uref(i1,i2,9) = rhow(i1,i2,i3)
                         BC_face(l1,l2)%Uref(i1,i2,10) =rhoe(i1,i2,i3)
                      enddo
                   enddo
                else
                   do i1=1,n1_
                      do i2=1,n2_
                         BC_face(l1,l2)%Uref(i1,i2,1)=BC_face(l1,l2)%U0(1,i1,i2,1)
                         BC_face(l1,l2)%Uref(i1,i2,2)=BC_face(l1,l2)%U0(1,i1,i2,2)
                         BC_face(l1,l2)%Uref(i1,i2,3)=BC_face(l1,l2)%U0(1,i1,i2,3)
                         BC_face(l1,l2)%Uref(i1,i2,4)=BC_face(l1,l2)%U0(1,i1,i2,4)
                         BC_face(l1,l2)%Uref(i1,i2,5)=BC_face(l1,l2)%U0(1,i1,i2,5)
                         BC_face(l1,l2)%Uref(i1,i2,6)=BC_face(l1,l2)%U0(1,i1,i2,6)
                         BC_face(l1,l2)%Uref(i1,i2,7)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,2)
                         BC_face(l1,l2)%Uref(i1,i2,8)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,3)
                         BC_face(l1,l2)%Uref(i1,i2,9)=BC_face(l1,l2)%U0(1,i1,i2,1)*BC_face(l1,l2)%U0(1,i1,i2,4)
                         BC_face(l1,l2)%Uref(i1,i2,10)=BC_face(l1,l2)%U0(1,i1,i2,1) &
                              *ecalc_pro(BC_face(l1,l2)%U0(1,i1,i2,6),BC_face(l1,l2)%U0(1,i1,i2,1),T_ref)
                      enddo
                   enddo
                endif
             endif

          endif

       ! Read from restart_BCref.bin file
       ! --------------------------------
       else
          if (BC_face(l1,l2)%is_mean_ref) then
             ! BC_face%Uref is allocated here <- TO BE CHANGED ?
             allocate(BC_face(l1,l2)%Uref(1:n1_,1:n2_,10))
          endif
       endif
    enddo

    ! Everybody read at the same time
    ! -------------------------------
    if ((.not.is_read_ref).and.(.not.is_BCref_init)) call read_restart_BCref('restart_BCref.bin')

  end subroutine init_BC_ref

end submodule smod_init_flow_main
