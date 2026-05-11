!===============================================================================
submodule (mod_init_flow) smod_init_flow_addBL
  !===============================================================================
  !> author: XG
  !> date: November 2024
  !> Submodule to initialize flow: add boundary
  !=============================================================================== 

contains

  !===============================================================================
  module subroutine init_addBL
  !===============================================================================
    !> Initialization of boundary layers
    !> specified in param.ini and stored temporarily in mod_constant/WBL structure
  !===============================================================================
    use mod_constant
    use warnstop
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: n,nf    
    character(4), dimension(6) :: typeloc ! for display at screen
    ! ---------------------------------------------------------------------------
    
    ! Fill BL parameters for each block
    ! =================================
    if (n_WBL==0) return

    ! init counters for TBL (turbulent) and LBL (laminar)
    ! ---------------------------------------------------
    n_TBL=0
    n_LBL=0

    ! count TBL and LBL for each block
    ! --------------------------------
    do n=1,n_WBL
       if (WBL(n)%bloc==nob(iproc)) then
          if (WBL(n)%is_TBL) then
             n_TBL=n_TBL+1
          else
             n_LBL=n_LBL+1
             if (WBL(n)%jdel<=0) is_similarity=.true.
          endif
       endif
    enddo
    
    ! fill TBL parameters
    ! -------------------
    if (n_TBL.ge.1) then
       ! allocate
       allocate(loc_TBL(n_TBL),Re_TBL(n_TBL),d99_TBL(n_TBL))
       allocate(Tu_TBL(n_TBL),utau_TBL(n_TBL))
       allocate(is_TBL(n_TBL),is_RFM_TBL(n_TBL))
       ! init counter
       nf=0
       ! fill
       do n=1,n_WBL
          if ((WBL(n)%bloc==nob(iproc)).and.(WBL(n)%is_TBL)) then
             ! increment counter
             nf=nf+1
             is_TBL(nf)=.true.
             ! location
             select case (WBL(n)%loc)
             case ('imin')
                loc_TBL(nf)=1
                call mpistop('init_addbl: ''imin'' not implemented',1)
             case ('imax')
                loc_TBL(nf)=2
                call mpistop('init_addbl: ''imax'' not implemented',1)
             case ('jmin')
                loc_TBL(nf)=3
             case ('jmax')
                loc_TBL(nf)=4
             case ('kmin')
                loc_TBL(nf)=5
             case ('kmax')
                loc_TBL(nf)=6
             end select
             ! Reynolds number
             Re_TBL(nf)=WBL(n)%Re
             ! Turbulent intensity (if >0 -> use RFM)
             Tu_TBL(nf)=WBL(n)%Tu
             if (WBL(n)%Tu>0) then
                is_RFM_TBL(nf)=.true.
                is_RFM=.true.
             else
                is_RFM_TBL(nf)=.false.
             endif
          endif
       enddo
       ! count TBL using RFM
       do n=1,n_TBL
          if (is_RFM_TBL(n)) n_TBL_RFM=n_TBL_RFM+1
       enddo
    endif

    ! if one TBL needs RFM, set is_RFM to .true.
    ! ------------------------------------------
    !print *,'is_RFM before init_flow_addBL',is_RFM
    call MPI_ALLREDUCE(MPI_IN_PLACE,is_RFM,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)
    !print *,'is_RFM after init_flow_addBL',is_RFM
       
    ! fill LBL parameters
    ! -------------------
    if (n_LBL.ge.1) then
       ! allocate
       allocate(loc_LBL(n_LBL),Re_LBL(n_LBL),jdel_LBL(n_LBL))
       ! init counter
       nf=0
       ! fill
       do n=1,n_WBL
          if ((WBL(n)%bloc==nob(iproc)).and.(.not.WBL(n)%is_TBL)) then
             ! increment counter
             nf=nf+1
             ! location
             select case (WBL(n)%loc)
             case ('imin')
                loc_LBL(nf)=1
                call mpistop('init_addbl: ''imin'' not implemented',1)
             case ('imax')
                loc_LBL(nf)=2
                call mpistop('init_addbl: ''imax'' not implemented',1)
             case ('jmin')
                loc_LBL(nf)=3
             case ('jmax')
                loc_LBL(nf)=4
             case ('kmin')
                loc_LBL(nf)=5
             case ('kmax')
                loc_LBL(nf)=6
             end select
             ! Reynolds number
             Re_LBL(nf)=WBL(n)%Re
             ! number of points in BL (only needed if .not.is_similarity)
             jdel_LBL(nf)=WBL(n)%jdel
          endif
       enddo
    endif

    ! Print characteristics of injected boundary layers
    ! =================================================
    typeloc=(/'imin','imax','jmin','jmax','kmin','kmax'/)
   
    if (iproc.eq.iproc_leader(nob(iproc))) then
       ! display laminar BL
       ! ------------------
       do n=1,n_LBL
           if (n==1) then
             write(*,*) repeat('-',70)
             write(*,20) nob(iproc)
             write(*,*) repeat('-',70)
          endif         
          write(*,21) typeloc(loc_LBL(n))
          write(*,22) Re_LBL(n)
          if (jdel_LBL(n)==-1) then
             write(*,*) '    growing similarity solution'
          elseif (jdel_LBL(n)==0) then
             write(*,*) '    non-growing similarity solution'
          else
             write(*,*) '    non-growing polynomial approximation'
          endif
       enddo
       ! display turbulent BL
       ! --------------------       
       do n=1,n_TBL
          if (n==1) then
             write(*,*) repeat('-',70)
             write(*,20) nob(iproc)
             write(*,*) repeat('-',70)
          endif
          write(*,23) typeloc(loc_TBL(n))
          write(*,24) Re_TBL(n)
          if (is_RFM_TBL(n)) then
             write(*,25) Tu_TBL(n)*100.0_wp
          else
             write(*,*) '   enter compressible TBL profile without fluctuations'
          endif
       enddo
    endif
20  format(1x,'Boundary layers in block #',i3)
21  format(1x,'~> laminar boundary layer injected at ',a4)
22  format(4x,'Reynolds based on Blasius length Re_L*=',f8.2)
23  format(1x,'~> turbulent boundary layer injected at ',a4)
24  format(4x,'Reynolds based on momentum thickness Re_theta=',f8.2)
25  format(4x,'enter compressible TBL profile with RFM fluctuations (Tu=',f6.2,'%)')

    ! Free memory: delete WBL structure
    ! ============
    deallocate(WBL)

  end subroutine init_addBL
  
  !===============================================================================
  module subroutine add_BL
  !===============================================================================
    !> Initialization of boundary layers to be injected
    !> only for j- or k-directions
    !> only for PFG yet
    !----------------------------------------------------------------------------- 
    ! Nota: notation 'y' is used also for 'z'-direction in interpolation
  !===============================================================================
    use mod_interp1     ! <- module for 1D interpolation [Mathematics]
    use mod_blasius     ! <- compressible laminar BL [Initial_condition]
    use mod_TBLprofiles ! <- compressible turbulent BL [Initial_condition]
    use mod_comm        ! <- communications SEND/RECV [Parallel]
    use mod_deriv_c     ! <- module for 1D curvilinear derivative [Derivatives]
    !use mod_database    ! <- module to read database profile [Initial_condition]
    implicit none
    ! ---------------------------------------------------------------------------
    integer, parameter :: at_jmin=3,at_jmax=4,at_kmin=5,at_kmax=6
    integer :: nr,i,j,k,l,nl,n_BL,jm,nx_d
    integer, dimension(:), allocatable :: loc_BL
    real(wp) :: y_w ! wall location in y- or z-direction
    ! interpolation variables
    integer :: ny_int1
    real(wp), dimension(:), allocatable :: y_int1
    ! TBL variables
    real(wp) :: theta_dim
    real(wp), dimension(:), allocatable :: um1,vm1,Tm1    
    ! LBL variables (similarity solution)
    real(wp) :: x_0,Re_x0,xi,x_start!,Re_outlet
    real(wp), dimension(:), allocatable :: u_b,rho_b,T_b,Psi_b
    real(wp), dimension(:,:,:), allocatable :: psib,dpsib
    ! ---------------------------------------------------------------------------
    real(wp) :: v_ref
    logical :: iexist
    real(wp) :: Tw
    real(wp) :: u_,r_,th_,r_0

    ! Group laminar and turbulent BL
    ! ==============================
    n_BL=n_TBL+n_LBL
    allocate(loc_BL(n_BL))
    ! start with TBL (if present) then LBL (if present)
    if (n_TBL>0) loc_BL(1:n_TBL)=loc_TBL
    if (n_LBL>0) loc_BL(n_TBL+1:n_BL)=loc_LBL

    if (n_BL==0) return
          
    ! initialization of profiles
    ! ==========================
    ! tensorization is used when more than one BL is present 
    uu=1.0_wp
    vv=1.0_wp
    Tmp=1.0_wp

    ! -------------------------------------------
    ! Loop for all boundary layers to be injected
    ! -------------------------------------------
    loopBL: do nr=1,n_BL

       ! location of BL
       ! ==============
       nl=loc_BL(nr)
       
       ! Determine ordinate of wall location
       ! ===================================
       y_w=0.0_wp
       select case (nl)
       case (at_jmin)
          if (is_bc_wall(2,1)) y_w=yc(1,1)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
       case (at_jmax)
          if (is_bc_wall(2,2)) y_w=yc(1,ny)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
       case (at_kmin)
          if (is_bc_wall(3,1)) y_w=z(1)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXY,info)
       case (at_kmax)
          if (is_bc_wall(3,2)) y_w=z(nz)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXY,info)
       end select

       ! Put origin of BL ordinate to zero and put in ascendant order
       ! ============================================================
       ! [for the interpolation operation]      
       select case (nl)
       case (at_jmin)
          ny_int1=ny
          allocate(y_int1(ny_int1))
          y_int1=abs(yc(1,1:ny)-y_w)
       case (at_jmax)
          ny_int1=ny
          allocate(y_int1(ny_int1))
          y_int1=abs(yc(1,ny:1:-1)-y_w)
       case (at_kmin)
          ny_int1=nz
          allocate(y_int1(ny_int1))
          y_int1=abs(z(1:nz)-y_w)
       case (at_kmax)
          ny_int1=nz
          allocate(y_int1(ny_int1))
          y_int1=abs(z(nz:1:-1)-y_w)
       end select

       ! Computation of turbulent boundary layers
       ! ========================================
       if (nr.le.n_TBL) then

          ! Nondimensional velocity and temperature profiles for compressible TBL
          ! ---------------------------------------------------------------------
          ! Nota: INPUTS: Reynolds number based on momentum thickness
          !               Freestream Mach number
          !      OUTPUTS: wall-normal coordinate y/delta: y_del (size ny_)
          !               non-dim velocity profile u/u_e: u_ue  (size ny_)
          !               non-dim temperature prof T/T_e: T_Te  (size ny_)
          !               non-dim momentum thickness theta/delta: theta_del
          call compute_TBLprofiles(Re_TBL(nr),Mach)

          ! Dimensional boundary layer thickness
          ! ------------------------------------
          theta_dim=Re_TBL(nr)*mu_ref/rho_ref/u_ref
          d99_TBL(nr)=theta_dim/theta_del
          utau_TBL(nr)=Re_tau*muw_ref/rho_wall/d99_TBL(nr)

          if (iproc==0) print *,'   utau_TBL',utau_TBL(nr)
          
          ! Interpolate local mean field profiles
          ! -------------------------------------
          
          allocate(um1(ny_int1),vm1(ny_int1),Tm1(ny_int1))
          call interp1(y_int1/d99_TBL(nr),um1,ny_int1,y_del,u_ue,ny_,'linear')
          call interp1(y_int1/d99_TBL(nr),vm1,ny_int1,y_del,v_ve,ny_,'linear')
          call interp1(y_int1/d99_TBL(nr),Tm1,ny_int1,y_del,T_Te,ny_,'linear')

          ! Fill local variables
          ! --------------------
          ! tensorization is used when more than one BL is present
          select case (nl)
          case (at_jmin)
             do i=1,nx
                do k=1,nz
                    uu(i,1:ny,k)= uu(i,1:ny,k)*um1
                    vv(i,1:ny,k)= vv(i,1:ny,k)*vm1
                   Tmp(i,1:ny,k)=Tmp(i,1:ny,k)*Tm1
                enddo
             enddo
          case (at_jmax)
             ! + flip profile
             do i=1,nx
                do k=1,nz
                    uu(i,ny:1:-1,k)= uu(i,ny:1:-1,k)*um1
                    vv(i,ny:1:-1,k)= vv(i,ny:1:-1,k)*vm1
                   Tmp(i,ny:1:-1,k)=Tmp(i,ny:1:-1,k)*Tm1
                enddo
             enddo
          case (at_kmin)
             do i=1,nx
                do j=1,ny
                    uu(i,j,1:nz)= uu(i,j,1:nz)*um1
                    vv(i,j,1:nz)= vv(i,j,1:nz)*vm1
                   Tmp(i,j,1:nz)=Tmp(i,j,1:nz)*Tm1
                enddo
             enddo
          case (at_kmax)
             ! + flip profile
             do i=1,nx
                do j=1,ny
                    uu(i,j,nz:1:-1)= uu(i,j,nz:1:-1)*um1
                    vv(i,j,nz:1:-1)= vv(i,j,nz:1:-1)*vm1
                   Tmp(i,j,nz:1:-1)=Tmp(i,j,nz:1:-1)*Tm1
                enddo
             enddo
         end select

         ! Compute external wall-normal velocity
         ! -------------------------------------
         ! adapted from Wei PRF 2016
         ! EVK: d(theta)/dx=Cf/2
         ! shape factor H12=d1/theta
         ! Ve=Ue*d(d1)/dx=rho_w/rho_e*utau_TBL(nr)^2/Ue*H
         v_ref=H12*utau_TBL(nr)**2/u_ref*rho_wall/rho_ref
         v_ref=3.237715498655777
         !v_ref=6.
         v_ref=0.0_wp
         if (iproc==0) print *,'v_ref',v_ref

         ! store non dimensional T_wall for rescaling
         Tw=T_Te(1);

         ! free memory
         deallocate(y_int1,um1,Tm1,y_del,u_ue,T_Te)
                    
       ! Computation of laminar boundary layers
       ! ======================================
       else

          ! Compressible similarity solution
          ! --------------------------------
          if (is_similarity) then

!!$             if (Re_LBL(nr)==0.) then
!!$                if (iproc==0) print *,'Leading edge'
!!$                uu=u_ref
!!$                vv=0.0_wp
!!$                Tmp=T_ref
!!$                rho=rho_ref
!!$                ! damp profile near wall
!!$                if (is_bc_wall(2,1)) then
!!$                   do k=1,nz
!!$                      do i=1,nx
!!$                         if ((i<20).and.(coord(1)==0)) then
!!$                            jm=i
!!$                         else
!!$                            jm=20
!!$                         endif
!!$                         do j=1,jm
!!$                            uu(i,j,k)=uu(i,j,k)/dble(jm)*dble(j-1)
!!$                            vv(i,j,k)=vv(i,j,k)/dble(jm)*dble(j-1)
!!$                            ww(i,j,k)=ww(i,j,k)/dble(jm)*dble(j-1)
!!$                         enddo
!!$                      enddo
!!$                   enddo
!!$                endif
!!$                return
!!$             endif
             
             ! allocate var
             allocate(u_bl(neta),v_bl(neta),rho_bl(neta),T_bl(neta),mu_bl(neta),G_bl(neta),M_bl(neta))
             allocate(cp_bl(neta),lambda_bl(neta),Pr_bl(neta),feta(neta),ffeta(neta))
             allocate(eta(neta),etai(neta))

             ! compressible similarity solution
             call compute_blasius2

             ! var. in local grid for interpolation
             if ((nl==at_jmin).or.(nl==at_jmax)) then
                ny_int1=ny
             elseif ((nl==at_kmin).or.(nl==at_kmax)) then
                ny_int1=nz
             endif
             allocate(u_b(ny_int1),rho_b(ny_int1),T_b(ny_int1),Psi_b(ny_int1))
             ! 3D arrays for Psi (used to compute v)
             allocate(psib(nx1:nx2,ny1:ny2,nz1:nz2),dpsib(nx1:nx2,ny1:ny2,nz1:nz2))
             psib =0.0_wp
             dpsib=0.0_wp

             allocate(x(nx))
             x=xc(1:nx,1)

             ! Reynolds number based on Blasius length Re_L
             x_start=Re_LBL(nr)**2*mu_ref/(rho_ref*u_ref)
             !!print *,xmin
             x_start=x_start-xmin
             
             ! define deltas_in NOT USED HERE -> Name TO BE CHANGED
             deltas_in=Re_LBL(nr)*mu_ref/(rho_ref*u_ref)

             deltax=x(2)-x(1)
             nx_d=1
             if (Re_LBL(nr)==0.0_wp.and.coord(1)==0) nx_d=2
             
             !do i=1,nx
             do i=nx_d,nx
                x_0=x(i)+x_start
                !x_0=(i-1)*deltax+x_start
                Re_x0=rho_ref*u_ref*x_0/mu_ref
                
                xi=rho_ref*u_ref*mu_ref*x_0

                ! interpolate similarity solution on global grid
                call interp1(y_int1,  u_b,ny_int1,etai*x_0/sqrt(Re_x0),  u_bl,neta,'linear')
                call interp1(y_int1,rho_b,ny_int1,etai*x_0/sqrt(Re_x0),rho_bl,neta,'linear')
                call interp1(y_int1,  T_b,ny_int1,etai*x_0/sqrt(Re_x0),  T_bl,neta,'linear')
                call interp1(y_int1,Psi_b,ny_int1,etai*x_0/sqrt(Re_x0), feta ,neta,'linear')

                ! Fill local variables
                ! --------------------
                ! tensorization is used when more than one BL is present
                select case (nl)
                case (at_jmin)
                   do k=1,nz
!!$                       uu(i,1:ny,k)= uu(i,1:ny,k)*u_b
!!$                      rho(i,1:ny,k)=rho(i,1:ny,k)*rho_b
!!$                      Tmp(i,1:ny,k)=Tmp(i,1:ny,k)*T_b
!!$                      psib(i,1:ny,k)=psib(i,1:ny,k)*Psi_b*sqrt(2.0_wp*xi)
                       uu(i,1:ny,k)= u_b
                      rho(i,1:ny,k)=rho_b
                      Tmp(i,1:ny,k)=T_b
                      psib(i,1:ny,k)=Psi_b*sqrt(2.0_wp*xi)
                   enddo
                case (at_jmax)
                   ! + flip profile
                   do k=1,nz
                       uu(i,ny:1:-1,k)= uu(i,ny:1:-1,k)*u_b
                      !rho(i,ny:1:-1,k)=rho(i,ny:1:-1,k)*rho_b
                      Tmp(i,ny:1:-1,k)=Tmp(i,ny:1:-1,k)*T_b
                      psib(i,ny:1:-1,k)=psib(i,ny:1:-1,k)*Psi_b*sqrt(2.0_wp*xi)
                   enddo
                case (at_kmin)
                   do j=1,ny
                       uu(i,j,1:nz)= uu(i,j,1:nz)*u_b
                      !rho(i,j,1:nz)=rho(i,j,1:nz)*rho_b
                      Tmp(i,j,1:nz)=Tmp(i,j,1:nz)*T_b
                      psib(i,j,1:nz)=psib(i,j,1:nz)*Psi_b*sqrt(2.0_wp*xi)
                   enddo
                case (at_kmax)
                   ! + flip profile
                   do j=1,ny
                       uu(i,j,nz:1:-1)= uu(i,j,nz:1:-1)*u_b
                      !rho(i,j,nz:1:-1)=rho(i,j,nz:1:-1)*rho_b
                      Tmp(i,j,nz:1:-1)=Tmp(i,j,nz:1:-1)*T_b
                      psib(i,j,nz:1:-1)=psib(i,j,nz:1:-1)*Psi_b*sqrt(2.0_wp*xi)
                   enddo
                end select                
             enddo

             ! compute nondimensional vertical velocity
             if (is_2d) then
                call communic2d(psib)
             else
                call communic3d(psib)
             endif
             if (is_adim) idx=idx/L_ref
             
             call deriv_x_5pts_c(psib(nx1:nx2,ny1:ny2,nz1:nz2),dpsib(1:nx,1:ny,1:nz),1,nx,1,ny,1,nz)
             if (is_adim) idx=idx*L_ref

             ! v_ref ???
             v_ref=1.0_wp  ! TO BE CHANGED
             
             if ((nl==at_jmin).or.(nl==at_jmax)) then
                vv(:,1:ny,:)=-dpsib(:,1:ny,:)/rho(:,1:ny,:)/rho_ref/v_ref
             elseif ((nl==at_kmin).or.(nl==at_kmax)) then
                vv(:,:,1:nz)=-dpsib(:,:,1:nz)/rho(:,:,1:nz)/rho_ref/v_ref
             endif

             ! non growing
             if (jdel_LBL(nr-n_TBL)==0) then
                do i=1,nx
                   do k=1,nz
                      uu(i,1:ny,k)=uu(1,1:ny,k)
                      vv(i,1:ny,k)=vv(1,1:ny,k)
                      rho(i,1:ny,k)=rho(1,1:ny,k)
                      Tmp(i,1:ny,k)=Tmp(1,1:ny,k)
                   enddo
                enddo
             endif

             ! deallocate var
             deallocate(u_bl,v_bl,rho_bl,T_bl,mu_bl,G_bl,M_bl,cp_bl,lambda_bl,Pr_bl,eta,etai,feta,ffeta)
             deallocate(psib,dpsib)
             deallocate(u_b,rho_b,T_b,Psi_b)
             deallocate(y_int1)
          else
             ! Polynomial approx of Blasius solution
             ! =====================================
             ! (Att. jdel to be defined) in param.ini ?????
             ! Maybe defined delta differently ????
             ! delta = yg(jdel)
             call mpistop('Polynomial approx. to be implemented in a general manner',1)
          endif
          
       endif
    
    enddo loopBL
    ! ------------------------------------
    ! End loop on injected boundary layers
    
    ! Density profile
    ! ===============
    rho=1.0_wp/Tmp

    ! Dimensionalize local variables
    ! ==============================
    uu=uu*u_ref
    vv=vv*v_ref*0.
    Tmp=Tmp*T_ref
    rho=rho*rho_ref
    
    ! Free memory
    ! ===========
    deallocate(loc_BL)

  end subroutine add_BL
 
end submodule smod_init_flow_addBL
