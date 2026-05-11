!===============================================================================
submodule (mod_RFM) smod_RFM_anisotropy
!===============================================================================
  !> author: XG & AB
  !> date: November 2024
  !> Generation of Random Fourier Modes (RFM)
  !> Apply anisotropy transformations
!=============================================================================== 

contains

  !===============================================================================
  module subroutine RFM_apply_anisotropy(Ladim,base,Re_prof,ampl,Lf,nr)
  !===============================================================================
    !> Transformation to take anisotropy into account
    !> ~> based on 'Random Flow Generation', Smirnov et al., J.Fluid Eng. 123 (2001)
    !> ~> method to introduce anisotropy described in:
    !>    Billson, Eriksson & Davidson,  AIAA paper 2004-2857
    !-------------------------------------------------------------------------------
    !  inputs: lengthscale for nondimensionalization: Ladim [INPUT var.]
    !          database to read ref. stress tensor to be interpolated:
    !                  * name of database: base [INPUT var.]
    !                  * Reynolds number : Re_prof [INPUT var.]
    !         number of modes: Nmode
    ! outputs: scaled RFM direction: (xk1s,xk2s,xk3s)
    !          scaled RFM angle: (sigma1s,sigma2s,sigma3s)
    !
    ! Nota: notation 'y' is used also for 'z'-direction in interpolation
  !===============================================================================
    ! Recall syntax of LAPACK's dgeev
    ! -------------------------------
    ! DGEEV computes for an N-by-N real nonsymmetric matrix A, the
    ! eigenvalues and, optionally, the left and/or right eigenvectors.
    ! 
    ! call dgeev(JOBVL,JOBVR,N,A,LDA,WR,WI,VL,LDVL,VR,LDVR,WORK,LWORK,INFO)
    ! 
    ! JOBVL='N': left eigenvectors of A are not computed;
    ! JOBVR='V': right eigenvectors of A are computed;
    ! N: order of the matrix A
    ! A: N-by-N matrix A (overwritten on exit)
    ! LDA: leading dimension of A
    ! WR(N): real part of the computed eigenvalues
    ! WI(N): imaginary part of the computed eigenvalues
    !        [not referenced since A symmetric -> real eigenvalues]
    ! VL(LDVL,N): not referenced since JOBVL='N'
    ! LDVL: leading dim VL
    ! VR(LDVR,N): right eigenvectors v(j) stored one after another in
    !             the columns of VR, in the same order as their eigenvalues.
    ! LDVR: leading dim VR
    ! WORK: work array of size LWORK
    !       [if INFO=0, WORK(1) returns the optimal LWORK]
    ! LWORK: size of WORK [LWORK >= 4*N]
    ! INFO= 0:  successful exit
  !===============================================================================
    use mod_database    ! <- module for TBL/CHAN databases [Initial_condition]
    use mod_interp1     ! <- module for 1D interpolation [Mathematics]
    use mod_mpi_part    ! <- access to sub-communicators [Parallel]
    !!use mod_deriv_var1d ! <- derivatives of 1D var
    implicit none
    ! ----------------------------------------------------------------------------
    integer, intent(in) :: nr        ! number of the TBL / 0 if FST
    real(wp), intent(in) :: Ladim    ! nondimensionalization lengthscale
    real(wp), intent(in) :: Re_prof  ! Reynolds of stress tensor database
    real(wp), intent(in) :: ampl,Lf  ! RFM amplitude & integral scale
    character(3), intent(in) :: base ! name of stress tensor database   
    ! ----------------------------------------------------------------------------
    integer :: k,j
    integer, parameter :: at_jmin=3,at_jmax=4,at_kmin=5,at_kmax=6
    real(wp) :: norm,y_w,iL
    ! Morkovin's rescaling
    real(wp), dimension(:), allocatable :: utaus
    real(wp), dimension(:), allocatable :: utaus_db
    ! interpolation variables
    integer :: ny_int1,ngy_int1
    integer :: ny_int,ndy_int1,nfy_int1
    real(wp), dimension(:), allocatable :: y_int1,yg_int1
    real(wp), dimension(:), allocatable :: uu_rms,vv_rms,ww_rms,uv_rms,uw_rms,vw_rms
    real(wp), dimension(3,3) :: tau
    ! for LAPACK's diagonalization
    integer :: infoL
    integer, parameter :: lwork=12
    real(wp), dimension(lwork) :: work
    real(wp), dimension(3) :: wi
    real(wp), dimension(1,3) :: vl
    ! ----------------------------------------------------------------------------
    ! Cholesky method
    real(wp) :: xk1_n,xk2_n,xk3_n ! modified wavenumber
    real(wp) :: var,phi,cphi,sphi,ctheta,stheta ! drawing of new random variables
    real(wp) :: xkmx,xke,xeps,xkk,xkd ! to compute vkm spectra 
    ! ----------------------------------------------------------------------------
    ! y-dependent length scale
    logical :: is_outer
    real(wp) :: Lfi,Lfo
    real(wp), dimension(:), allocatable :: L_f!,bf
    real(wp), dimension(ny) :: urms,vrms,wrms,uum,vvm,wwm
    ! ---------------------------------------------------------------------------  
    ! for output check [to be uncommented]
    !character(1) :: anr
    ! ----------------------------------------------------------------------------

    if (iproc.eq.iproc_leader_rfm) then
       if (anisotropy=='S') then
          print *,' ~> apply anisotropy with Smirnov''s RFG method'
       elseif (anisotropy=='C') then
          if (opt_chol==1) then
             print *,' ~> apply anisotropy with Cholesky method (basic Lund)'
          elseif (opt_chol==2) then
             print *,' ~> apply anisotropy with Cholesky method (Lund+Inverter)'
          elseif (opt_chol==3) then
             print *,' ~> apply anisotropy with Cholesky method (Lund+Shifter)'
          endif
       endif
       if (verbose) print *,'    Re_th in KTH database:',Re_prof
    endif

    ! Read Reynolds stresses database
    ! ===============================
    call read_database(base,Re_prof)

    if (nr>0) then
       ! Rescale coordinate before interpolation
       ! =======================================
       ! for TBL #nr,
       ! ~> put origin of BL ordinate to zero
       ! ~> put in ascendant order
       select case (loc_TBL(nr))
       case (at_jmin)
          ! BL location
          y_w=0.0_wp
          if (is_bc_wall(2,1)) y_w=yc(1,1)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
          ! interpolation var.
          ny_int1=ny
          ndy_int1=ndyt
          nfy_int1=nfyt
          allocate(y_int1(1-ngh:ny_int1+ngh))
          y_int1=abs(yc(1,:)-y_w)
       case (at_jmax)
          ! BL location
          y_w=0.0_wp
          if (is_bc_wall(2,2)) y_w=y(ny)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
          ! interpolation var. (flipped)
          ny_int1=ny
          ndy_int1=ndyt
          nfy_int1=nfyt
          allocate(y_int1(1-ngh:ny_int1+ngh))
          y_int1=abs(yc(1,ny2:ny1:-1)-y_w)
       case (at_kmin)
          ! BL location
          y_w=0.0_wp
          if (is_bc_wall(3,1)) y_w=z(1)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXY,info)
          ! interpolation var.
          ny_int1=nz
          ndy_int1=ndzt
          nfy_int1=nfzt
          allocate(y_int1(1-ngh:ny_int1+ngh))
          y_int1=abs(z-y_w)
      case (at_kmax)
          ! BL location
          y_w=0.0_wp
          if (is_bc_wall(3,2)) y_w=z(nz)
          call MPI_ALLREDUCE(MPI_IN_PLACE,y_w,1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXY,info)
          ! interpolation var. (flipped)
          ny_int1=nz
          ndy_int1=ndzt
          nfy_int1=nfzt
          allocate(y_int1(1-ngh:ny_int1+ngh))
          y_int1=abs(z(nz2:nz1:-1)-y_w)
       end select
       
       ! Morkovin's rescaling for TBL
       ! ============================
       ! /!\ ONLY FOR PROCS BELONGING TO INLET  ---> TO BE CHANGED
       if (BC_face(1,1)%sort.lt.0) then

          ! Semi-local scaling
          ! ------------------
          ! * BC_face(1,1)%Uref(:,:,1) is rho in inlet plane
          ! * 2D TBL assumed       
          if (ny_int1==ny) then ! along direction y
             ngy_int1=ngy
             ! allocate on global grid
             allocate(utaus(ngy_int1),yg_int1(ngy_int1))
             ! fill on global grid
             yg_int1=0.0_wp
             yg_int1(1+coord(2)*ny:ny+coord(2)*ny)=y_int1(1:ny)/d99_TBL(nr)
             utaus=0.0_wp
             utaus(1+coord(2)*ny:ny+coord(2)*ny)=utau_TBL(nr)*sqrt(rho_wall/BC_face(1,1)%Uref(:,1,1))
             ! reconstruct along global direction
             call MPI_ALLREDUCE(MPI_IN_PLACE,yg_int1,ngy_int1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
             call MPI_ALLREDUCE(MPI_IN_PLACE,utaus,ngy_int1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXZ,info)
          elseif (ny_int1==nz) then ! along direction z
             ngy_int1=ngz
             ! allocate on global grid
             allocate(utaus(ngy_int1),yg_int1(ngy_int1))
             ! fill on global grid
             yg_int1=0.0_wp
             yg_int1(1+coord(3)*nz:nz+coord(3)*nz)=y_int1(1:nz)/d99_TBL(nr)
             utaus=0.0_wp
             utaus(1+coord(3)*nz:nz+coord(3)*nz)=utau_TBL(nr)*sqrt(rho_wall/BC_face(1,1)%Uref(1,:,1))
             ! reconstruct along global direction
             call MPI_ALLREDUCE(MPI_IN_PLACE,yg_int1,ngy_int1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXY,info)
             call MPI_ALLREDUCE(MPI_IN_PLACE,utaus,ngy_int1,MPI_DOUBLE_PRECISION,MPI_SUM,COMMXY,info)
          endif
          ! ad-hoc modif by XG (to mitigate rescaling)
          !!utaus=0.3_wp*utau_TBL(nr)+0.7_wp*utaus

          ! Interpolate on database grid
          ! ----------------------------
          ! allocate
          allocate(utaus_db(ny_db))
          ! interpolate
          call interp1(y_db,utaus_db,ny_db,yg_int1,utaus,ngy_int1,'linear')

          ! Apply inverse Morkovin scaling to database
          ! ------------------------------------------
          uu_db=uu_db*utaus_db**2/utau_TBL(nr)**2
          vv_db=vv_db*utaus_db**2/utau_TBL(nr)**2
          ww_db=ww_db*utaus_db**2/utau_TBL(nr)**2
          uv_db=uv_db*utaus_db**2/utau_TBL(nr)**2
          uw_db=uw_db*utaus_db**2/utau_TBL(nr)**2
          vw_db=vw_db*utaus_db**2/utau_TBL(nr)**2
          
          ! write stress tensor to check profiles
          ! -------------------------------------
          if (iproc==0) then
             open(30,file='rms_scaled_'//base//'.dat',form='formatted',status='unknown')
             do j=1,ny_db
                write(30,'(8f15.8)') y_db(j),utaus_db(j)/utau_TBL(nr),               &
                     uu_db(j)*uinf_utau_db**2,vv_db(j)*uinf_utau_db**2, &
                     ww_db(j)*uinf_utau_db**2,uv_db(j)*uinf_utau_db**2, &
                     uw_db(j)*uinf_utau_db**2,vw_db(j)*uinf_utau_db**2
             enddo
             close(30)
          endif
          
          ! free memory
          ! -----------
          deallocate(utaus_db,utaus,yg_int1)

       endif
    else
       ! for FST inlet
       ! =============
       ! only in j-direction [TO BE CHANGED if necessary]
       ny_int1=ny
       ndy_int1=ndyt
       nfy_int1=nfyt
       allocate(y_int1(1-ngh:ny_int1+ngh))
       if (is_curv) then 
           y_int1=yc(1,:)
       else
          y_int1=y
       endif
    endif
 
    ! rescale interpolation var.
    ! --------------------------
    y_int1=y_int1/Ladim
       
    ! Interpolate on current global grid
    ! ==================================
    allocate(uu_rms(1-ngh:ny_int1+ngh),vv_rms(1-ngh:ny_int1+ngh),ww_rms(1-ngh:ny_int1+ngh))
    allocate(uv_rms(1-ngh:ny_int1+ngh),uw_rms(1-ngh:ny_int1+ngh),vw_rms(1-ngh:ny_int1+ngh))
    
    ny_int=nfy_int1-ndy_int1+1
    call interp1(y_int1(ndy_int1:nfy_int1),uu_rms(ndy_int1:nfy_int1),ny_int, &
                 y_db,uu_db,ny_db,'linear')
    call interp1(y_int1(ndy_int1:nfy_int1),vv_rms(ndy_int1:nfy_int1),ny_int, &
                 y_db,vv_db,ny_db,'linear')
    call interp1(y_int1(ndy_int1:nfy_int1),ww_rms(ndy_int1:nfy_int1),ny_int, &
                 y_db,ww_db,ny_db,'linear')
    call interp1(y_int1(ndy_int1:nfy_int1),uv_rms(ndy_int1:nfy_int1),ny_int, &
                 y_db,uv_db,ny_db,'linear')
    call interp1(y_int1(ndy_int1:nfy_int1),uw_rms(ndy_int1:nfy_int1),ny_int, &
                 y_db,uw_db,ny_db,'linear')
    call interp1(y_int1(ndy_int1:nfy_int1),vw_rms(ndy_int1:nfy_int1),ny_int, &
                 y_db,vw_db,ny_db,'linear')
 
    ! correct value for high domains
    ! ------------------------------
    !do j=1,ny_int1
    do j=ndy_int1,nfy_int1
       if (y_int1(j)>=y_db(ny_db)) then
          uu_rms(j)=0.0_wp
          vv_rms(j)=0.0_wp
          ww_rms(j)=0.0_wp
       endif
       if (uu_rms(j)<0.0_wp) uu_rms(j)=0.0_wp
       if (vv_rms(j)<0.0_wp) vv_rms(j)=0.0_wp
       if (ww_rms(j)<0.0_wp) ww_rms(j)=0.0_wp
    enddo

    ! free var. for database after interpolation
    ! ------------------------------------------
    deallocate(y_db,um_db,vm_db,uu_db,vv_db,ww_db,uv_db,uw_db,vw_db)

    ! flip Reynolds stress for TBL at jmax or kmax
    ! --------------------------------------------
    if (nr>0) then
       if ((loc_TBL(nr)==at_jmax).or.(loc_TBL(nr)==at_kmax)) then
          uu_rms=uu_rms(ny_int1+ngh:1-ngh:-1)
          vv_rms=vv_rms(ny_int1+ngh:1-ngh:-1)
          ww_rms=ww_rms(ny_int1+ngh:1-ngh:-1)
          uv_rms=uv_rms(ny_int1+ngh:1-ngh:-1)
          uw_rms=uw_rms(ny_int1+ngh:1-ngh:-1)
          vw_rms=vw_rms(ny_int1+ngh:1-ngh:-1)
       endif
    endif

!!$    ! check (not parallel)
!!$    write(anr,FMT='(I1.1)') nr
!!$    open(30,file='rms_interp'//anr//'dat',form='formatted',status='unknown')
!!$    do j=1,ny_int1
!!$       write(30,'(7f15.8)') y(j)/Ladim,uu_rms(j),vv_rms(j),ww_rms(j),uv_rms(j),uw_rms(j),vw_rms(j)
!!$    enddo
!!$    close(30)

    ! Anisotropy transformation: simple weighting functions
    ! =====================================================
    if (anisotropy=='W') then

       ! Store local rms profiles to be used as weighting functions
       ! ----------------------------------------------------------
       allocate(u_rms(ny_int1),v_rms(ny_int1),w_rms(ny_int1))
       u_rms=sqrt(uu_rms(1:ny_int1))
       v_rms=sqrt(vv_rms(1:ny_int1))
       w_rms=sqrt(ww_rms(1:ny_int1))

    ! Anisotropy transformation: Smirnov's method
    ! ===========================================
    elseif (anisotropy=='S') then

       ! Find transformation for which the off-diagonal terms in the tensor are equal to zero
       ! ------------------------------------------------------------------------------------
       ! tau^*=R^T tau R
       ! -> tau^* contains eigenvalues of tau
       ! -> R is a rotation matrix formed by right eigenvectors

       ! allocate eigenvalues and right eigenvector arrays for each j of local grid
       allocate(wr(3,ny_int1))
       allocate(vr(3,3,ny_int1))
       ! Nota: Right eigenvectors v(j) of A satisfy A*v(j)=lambda(j)*v(j)
       !       where lambda(j) is the corresponding eigenvalue

       ! The computed eigenvectors are normalized to have Euclidean norm
       ! equal to 1 and largest real component.
       ! Find normalization factor
       norm=0.0_wp
       do j=1,ny_int1
          norm=max(norm,(uu_rms(j)+vv_rms(j)+ww_rms(j))/3.0_wp)
       enddo
       !!!call MPI_ALLREDUCE(MPI_IN_PLACE,norm,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_RFM,info)
       call MPI_ALLREDUCE(MPI_IN_PLACE,norm,1,MPI_DOUBLE_PRECISION,MPI_MAX,COMM_global,info)

       ! Correct if interpolation give slightly negative values
       do j=1,ny_int1
          if (uu_rms(j)<0.0_wp) uu_rms(j)=0.0_wp
          if (vv_rms(j)<0.0_wp) vv_rms(j)=0.0_wp
          if (ww_rms(j)<0.0_wp) ww_rms(j)=0.0_wp
       enddo

       ! Diagonalization of stress matrix for each index
       ! -----------------------------------------------
       do j=1,ny_int1
          ! fill Reynolds-stress tensor tau (symmetric 3x3 matrix)
          tau(1,1)=uu_rms(j)
          tau(1,2)=uv_rms(j)
          tau(1,3)=uw_rms(j)
          tau(2,1)=uv_rms(j)
          tau(2,2)=vv_rms(j)
          tau(2,3)=vw_rms(j)
          tau(1,3)=uw_rms(j)
          tau(2,3)=vw_rms(j)
          tau(3,3)=ww_rms(j)          
          ! normalize
          tau=tau/norm          
          ! diagonalize Reynolds-stress tensor
  !LAPACK        call dgeev('N','V',3,tau,3,wr(:,j),wi,vl,1,vr(:,:,j),3,work,lwork,infoL)
       enddo

       ! Remultiply by normalization factor
       ! ----------------------------------
       !if (iproc==0) print *,'normalization factor',norm
       wr=wr*norm

       ! Take square root of eigenvalues
       ! -------------------------------
       ! (the velocity field is scaled by wr^1/2)
       ! check that wr>0 before applying square root
       if (minval(minval(wr,1),1)<0) call mpistop('something went wrong during diagonalization of stress tensor',1)
       wr=sqrt(wr)

       ! Transformed (scaled) wavenumbers and directions
       ! -----------------------------------------------
       ! -> sigma_scaled=R^T sigma
       ! -> k_scaled=R^T k
       allocate(sigma1s(Nmode,ny_int1),sigma2s(Nmode,ny_int1),sigma3s(Nmode,ny_int1))
       allocate(xk1s(Nmode,ny_int1),xk2s(Nmode,ny_int1),xk3s(Nmode,ny_int1))

       do j=1,ny_int1
          do k=1,Nmode
             !xk1s(k,j)=xk1(k)*vr(1,1,j)+xk2(k)*vr(2,1,j)+xk3(k)*vr(3,1,j)
             !xk2s(k,j)=xk1(k)*vr(1,2,j)+xk2(k)*vr(2,2,j)+xk3(k)*vr(3,2,j)
             !xk3s(k,j)=xk1(k)*vr(1,3,j)+xk2(k)*vr(2,3,j)+xk3(k)*vr(3,3,j)
             !if (wr(1,j).ne.0) xk1s(k,j)=xk1(k)/wr(1,j)
             !if (wr(2,j).ne.0) xk2s(k,j)=xk2(k)/wr(2,j)
             !if (wr(3,j).ne.0) xk3s(k,j)=xk3(k)/wr(3,j)
             xk1s(k,j)=xk1(k)
             xk2s(k,j)=xk2(k)
             xk3s(k,j)=xk3(k)
             sigma1s(k,j)=sigma1(k)*vr(1,1,j)+sigma2(k)*vr(2,1,j)+sigma3(k)*vr(3,1,j)
             sigma2s(k,j)=sigma1(k)*vr(1,2,j)+sigma2(k)*vr(2,2,j)+sigma3(k)*vr(3,2,j)
             sigma3s(k,j)=sigma1(k)*vr(1,3,j)+sigma2(k)*vr(2,3,j)+sigma3(k)*vr(3,3,j)
          enddo
       enddo

       ! scale directions by normalized stress (wr^1/2)
       ! -------------------------------------
       do j=1,ny_int1
          do k=1,Nmode
             sigma1s(k,j)=sigma1s(k,j)*wr(1,j)
             sigma2s(k,j)=sigma2s(k,j)*wr(2,j)
             sigma3s(k,j)=sigma3s(k,j)*wr(3,j)
          enddo
       enddo

       ! free RFM var not used anymore
       deallocate(wr,xk1,xk2,xk3,sigma1,sigma2,sigma3)
       
    ! Anisotropy transformation: weigthing based on Cholesky decomposition 
    ! ====================================================================
    elseif (anisotropy=='C') then

       ! Cholesky decomposition of Reynolds stress tensor
       ! ------------------------------------------------
       ! R=L*L^T
       
       ! allocate & initialize Cholesky factor matrix
       if (.not.allocated(Lij)) then
          allocate(Lij(3,3,1-ngh:ny_int1+ngh))
          is_outer=.false.
       else
          is_outer=.true.
       endif
       if (.not.twolayer_RFM) is_outer=.true.
       Lij=0.0_wp
       iL=1.0_wp
       
       ! fill Lij
       do j=ndy_int1,nfy_int1
       !do j=1,ny_int1
          Lij(1,1,j)=sqrt(uu_rms(j))
          if (Lij(1,1,j).ne.0.0_wp) iL=1.0_wp/Lij(1,1,j)
          Lij(2,1,j)=uv_rms(j)*iL
          Lij(2,2,j)=sqrt(vv_rms(j)-Lij(2,1,j)**2)
          Lij(3,1,j)=uw_rms(j)*iL
          if (Lij(2,2,j).ne.0.0_wp) iL=1.0_wp/Lij(2,2,j)
          Lij(3,2,j)=(vw_rms(j)-Lij(3,1,j)*Lij(2,1,j))*iL
          Lij(3,3,j)=sqrt(ww_rms(j)-Lij(3,1,j)**2-Lij(3,2,j)**2)
       enddo

       ! Store local rms profiles to be used as weighting functions
       ! ----------------------------------------------------------
       if (is_outer) then
          allocate(u_rms(ny_int1),v_rms(ny_int1),w_rms(ny_int1))
          u_rms=sqrt(uu_rms(1:ny_int1))
          v_rms=sqrt(vv_rms(1:ny_int1))
          w_rms=sqrt(ww_rms(1:ny_int1))
       endif
       
       ! Derivatives of Cholesky factors
       ! -------------------------------
       if ((.not.is_curv).and.(.false.)) then  ! DESACTIVATED
          allocate(dL11(ny_int1),dL21(ny_int1),dL22(ny_int1))
          allocate(dL31(ny_int1),dL32(ny_int1),dL33(ny_int1))

!!$          if (ny_int1==ny) then ! along direction y
!!$             select case(ngh)
!!$             case(1)
!!$                call deriv_var1d_y_3pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_y_3pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_y_3pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_y_3pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_y_3pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_y_3pts(Lij(3,3,:),dL33)
!!$             case(2)
!!$                call deriv_var1d_y_5pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_y_5pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_y_5pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_y_5pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_y_5pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_y_5pts(Lij(3,3,:),dL33)
!!$             case(3)
!!$                call deriv_var1d_y_7pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_y_7pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_y_7pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_y_7pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_y_7pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_y_7pts(Lij(3,3,:),dL33)
!!$             case(4)
!!$                call deriv_var1d_y_9pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_y_9pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_y_9pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_y_9pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_y_9pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_y_9pts(Lij(3,3,:),dL33)
!!$             case(5)
!!$                call deriv_var1d_y_11pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_y_11pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_y_11pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_y_11pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_y_11pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_y_11pts(Lij(3,3,:),dL33)
!!$             end select
!!$          elseif (ny_int1==nz) then ! along direction z
!!$             select case(ngh)
!!$             case(1)
!!$                call deriv_var1d_z_3pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_z_3pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_z_3pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_z_3pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_z_3pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_z_3pts(Lij(3,3,:),dL33)
!!$             case(2)
!!$                call deriv_var1d_z_5pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_z_5pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_z_5pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_z_5pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_z_5pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_z_5pts(Lij(3,3,:),dL33)
!!$             case(3)
!!$                call deriv_var1d_z_7pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_z_7pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_z_7pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_z_7pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_z_7pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_z_7pts(Lij(3,3,:),dL33)
!!$             case(4)
!!$                call deriv_var1d_z_9pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_z_9pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_z_9pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_z_9pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_z_9pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_z_9pts(Lij(3,3,:),dL33)
!!$             case(5)
!!$                call deriv_var1d_z_11pts(Lij(1,1,:),dL11)
!!$                call deriv_var1d_z_11pts(Lij(2,1,:),dL21)
!!$                call deriv_var1d_z_11pts(Lij(2,2,:),dL22)
!!$                call deriv_var1d_z_11pts(Lij(3,1,:),dL31)
!!$                call deriv_var1d_z_11pts(Lij(3,2,:),dL32)
!!$                call deriv_var1d_z_11pts(Lij(3,3,:),dL33)
!!$             end select
!!$          endif
       endif

       ! Compute variable integral scale Lf
       ! ==================================
       ! Rq: Ladim should be a boundary layer thickness
       allocate(L_f(1-ngh:ny_int1+ngh))
       L_f=0.0_wp
       ! inner scale
       Lfi=abs(y_int1(2)-y_int1(1))*Ladim*5.0_wp
       ! outer scale
       Lfo=Lf
       ! inspired by Ceci et al (TCFD, 2022), eq.(7)
       do j=ndy_int1,nfy_int1
          L_f(j)=Lfi+(Lfo-Lfi)*0.5_wp*(1.0_wp+tanh((y_int1(j)/Ladim-0.2_wp)/0.2_wp))
       enddo
       L_f=Lf
       
       ! Blending function for twolayer mode
       ! ===================================
       ! Rq: Ladim should be a boundary layer thickness
       if (.not.allocated(bf)) allocate(bf(1-ngh:ny_int1+ngh))
       if (twolayer_RFM) then
          ! inner scale
          Lfi=abs(y_int1(2)-y_int1(1))*Ladim*15.0_wp
          ! outer scale
          Lfo=0.35_wp*Ladim
          ! tanh blending at height h_layer (defined in smod_RFM_init)
          do j=ndy_int1,nfy_int1
             bf(j)=0.5_wp*(1.0_wp+tanh((y_int1(j)-h_layer)/0.05_wp))
          enddo
          !!if (.not.is_outer) bf=4.0_wp*(1.0_wp-bf)
       else
          bf=1.0_wp
       endif

       if (twolayer_RFM) then
          if (is_outer) then ! for outer layer
             ! include blending function in Lij
             do j=1,ny_int1
                Lij(:,:,j)=Lij(:,:,j)*sqrt(bf(j))
             enddo
             ! store in Lo
             allocate(Lo(3,3,1-ngh:ny_int1+ngh))
             Lo=Lij
          else ! for inner layer
             ! include blending function in Lij
             do j=1,ny_int1
                Lij(:,:,j)=Lij(:,:,j)*sqrt(1-bf(j))
             enddo
             ! store in Li
             allocate(Li(3,3,1-ngh:ny_int1+ngh))
             Li=Lij
          endif
       endif

       ! Modify mode amplitudes from energy spectrum with variable Lf
       ! ============================================================
       if (.not.allocated(utildes)) &
            allocate(utildes(Nmode,1-ngh:ny_int1+ngh),dutilde(Nmode,ny_int1))
       utildes=0.0_wp

       !do j=ndy_int1,nfy_int1 
       !   ! von Karman TKE spectrum
       !   ! -----------------------
       !   ! peak, max wavenumbers
       !   xkmx =sqrt(12.0_wp/5.0_wp)*0.74684_wp/L_f(j)
       !   xke=xkmx*sqrt(5.0_wp/12.0_wp)       
       !   ! turbulent dissipation
       !   xeps=0.9_wp*ampl**3/L_f(j)
       !   ! Kolmogorov scale
       !   xkkol=(xeps/(mu_ref/rho_ref)**3)**0.25_wp
       !   ! spectrum
       !   do k=1,Nmode
       !      xkk=xkn(k)/xke
       !      xkd=xkn(k)/xkkol
       !      vkm(k)= 1.453_wp*ampl**2/xke*xkk**4/exp(17.0_wp/6.0_wp*log(1.0_wp+xkk**2)) &
       !           * exp(-1.5_wp*1.613_wp*xkd**2) &
       !           * (1.0_wp+0.522_wp*(0.5_wp+atan(10.0_wp*log10(xkd)+12.58_wp)/pi))
       !   enddo
       !
       !   ! mode amplitudes
       !   ! ---------------
       !   utildes(:,j)=2.0_wp*sqrt(2.0_wp*vkm*dxkn)
       !enddo
       do j=ndy_int1,nfy_int1 
          utildes(:,j)=utilde
       enddo

       if (opt_chol>1) then
          ! Drawing new vector xi on unit sphere
          ! ------------------------------------
          ! [used hereafter to enforce divergence-free condition]       
          if (.not.allocated(xi1)) allocate(xi1(Nmode),xi2(Nmode),xi3(Nmode))
          var=0.0_wp
          do k=1,Nmode
             ! angle phi (and sine & cosine)
             call random_number(var)
             phi =2.0_wp*pi*var
             cphi=cos(phi)
             sphi=sin(phi)

             ! sine & cosine of theta
             call random_number(var)
             ctheta=1.0_wp-2.0_wp*var
             stheta=sqrt(1.0_wp-ctheta*ctheta)

             ! wavenumber components on unitary sphere
             xi1(k)=stheta*cphi
             xi2(k)=stheta*sphi
             xi3(k)=ctheta
          enddo
       endif

       if (opt_chol==1) then ! (basic version)
          
          ! multiply directions by mode amplitude
          ! -------------------------------------
          ! allocate vector for modified directions
          allocate(sigma1s(Nmode,ny_int1),sigma2s(Nmode,ny_int1),sigma3s(Nmode,ny_int1))
          
          do j=1,ny_int1
             sigma1s(:,j)=utildes(:,j)*sigma1
             sigma2s(:,j)=utildes(:,j)*sigma2
             sigma3s(:,j)=utildes(:,j)*sigma3
          enddo
          sigma1=utilde*sigma1
          sigma2=utilde*sigma2
          sigma3=utilde*sigma3
       
       elseif (opt_chol==2) then ! (Inverter version)

          ! Modify directions vector to enforce divergence-free condition 
          ! -------------------------------------------------------------
          ! allocate vector for modified directions
          allocate(sigma1s(Nmode,ny_int1),sigma2s(Nmode,ny_int1),sigma3s(Nmode,ny_int1))

          do k=1,Nmode
             do j=1,ny_int1
                ! modified non-dimensional wavenumber
                xk1_n=xk1(k)*Lij(1,1,j)+xk2(k)*Lij(2,1,j)+xk3(k)*Lij(3,1,j)
                xk2_n=xk1(k)*Lij(1,2,j)+xk2(k)*Lij(2,2,j)+xk3(k)*Lij(3,2,j)
                xk3_n=xk1(k)*Lij(1,3,j)+xk2(k)*Lij(2,3,j)+xk3(k)*Lij(3,3,j)

                ! normalize new wavenumber vector
                norm=sqrt(xk1_n**2+xk2_n**2+xk3_n**2)
                if (norm.ne.0.0_wp) then
                   norm=1.0_wp/norm
                   xk1_n=xk1_n*norm
                   xk2_n=xk2_n*norm
                   xk3_n=xk3_n*norm
                endif

                ! cross-product between xi and new k
                sigma1s(k,j)=xi2(k)*xk3_n-xi3(k)*xk2_n
                sigma2s(k,j)=xi3(k)*xk1_n-xi1(k)*xk3_n
                sigma3s(k,j)=xi1(k)*xk2_n-xi2(k)*xk1_n   
             enddo
          enddo

          ! multiply directions by mode amplitude
          ! -------------------------------------
          do j=1,ny_int1
             !print *,utildes(50,j)
             sigma1s(:,j)=utildes(:,j)*sigma1s(:,j)
             sigma2s(:,j)=utildes(:,j)*sigma2s(:,j)
             sigma3s(:,j)=utildes(:,j)*sigma3s(:,j)
          enddo
!!$          do j=1,ny_int1
!!$             sigma1s(:,j)=utildes(:,j)*sigma1
!!$             sigma2s(:,j)=utildes(:,j)*sigma2
!!$             sigma3s(:,j)=utildes(:,j)*sigma3
!!$          enddo

          ! free RFM var not used anymore
          deallocate(sigma1,sigma2,sigma3)
       endif

       if (opt_chol==0) then ! (vector potential)
          ! allocate vector for modified directions
          allocate(sigma1s(Nmode,ny_int1),sigma2s(Nmode,ny_int1),sigma3s(Nmode,ny_int1))

          do j=1,ny_int1
             sigma1s(:,j)=sigma1
             sigma2s(:,j)=sigma2
             sigma3s(:,j)=sigma3
          enddo
       endif

       if (opt_chol<3) then
          ! multiply wavenumber components by wavenumber amplitude
          ! ------------------------------------------------------
          xk1=xkn*xk1
          xk2=xkn*xk2
          xk3=xkn*xk3
       endif

    endif

    ! Free memory
    ! ===========
    deallocate(uu_rms,vv_rms,ww_rms,uv_rms,uw_rms,vw_rms)
    if (allocated(L_f)) deallocate(L_f)
    !if (allocated(bf)) deallocate(bf)

  end subroutine RFM_apply_anisotropy
   
end submodule smod_RFM_anisotropy
