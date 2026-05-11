!===============================================================================
module mod_mpi_part
!===============================================================================
  !> Module for MPI parallelization
  !> 1. partitioning 
  !> 2. intrablock/interblock comm for grid partioning
  !> 3. sub-communicators for slicing
  !> 4. definition of neighbors for communications
  !> 5. MPI types for communications
  !> 6. further MPI constants for communications
!===============================================================================
  use mod_mpi
  implicit none
  ! ----------------------------------------------------------------------------
  !  1. partitioning
  !     ============
  logical, dimension(3) :: periods
  integer, dimension(:), allocatable :: coordx,coordy,coordz ! <- used in IO NOT DEFINED??????????????????,
  integer, dimension(:), allocatable :: coord1,coord2,coord3
  ! ----------------------------------------------------------------------------
  !  2. intrablock/interblock communicators for grid partioning
  !     =======================================================
  !     [used by Grid/grid_comm.f90]
  integer :: COMM_interblock,COMM_intrablock
  ! receive [tags] and send [tags] tags for interblock communications
  integer, dimension(6) :: tagr_bl,tags_bl
  ! interblock neighborhood
  integer, dimension(6) :: neighbor_bl
  ! detection of double corners for reconstruction block edges
  logical, dimension(4) :: dble_corner
  ! ----------------------------------------------------------------------------
  !  3. sub-communicators for slicing [in IO routines]
  !     =============================
  integer :: COMMX,COMMY,COMMZ,nprocz
  integer :: iprocxy,nprocxy,COMMXY
  integer :: iprocxz,nprocxz,COMMXZ
  integer :: iprocyz,nprocyz,COMMYZ
  ! reduced spanwise extent
  integer :: ndomz_red,COMMXY_red
!!$  integer, dimension(:,:), allocatable :: ss_comm
!!$  logical, dimension(:), allocatable :: ixy,iyz
  ! ----------------------------------------------------------------------------
  !  4. definition of neighbors for communications
  !     ==========================================
  ! neighborhood for faces
  integer, parameter :: nW=1,nE=2,nS=3,nN=4,nF=5,nB=6
  integer, dimension(6) :: neighbor
  ! neighborhood for z-edges TO BE CHANGED [no more used for double derivatives BUT appears in Interpolation/mod_flow_o]
  integer, parameter :: nNW=1,nNE=2,nSE=3,nSW=4
  integer, dimension(4) :: neighbor2
  ! ----------------------------------------------------------------------------
  !  5. for MPI communications
  !     ======================
  ! receive [tags] and send [tags] tags for communications
  integer, dimension(6) :: tagr,tags
  
  ! indices to start communications in the direction [p]arallel to the face
  integer :: ipWi,ipEi,ipSi,ipNi
  ! indices to start communications in the direction [n]ormal to the face
  integer :: inWi,inEi,inSi,inNi
  ! indices to start send routines in the direction [n]ormal to the face
  integer :: inWsi,inEsi,inSsi,inNsi
  ! indices to start receive routines in the direction [n]ormal to the face
  integer :: inWri,inEri,inSri,inNri

  ! indices to start communications in the direction [p]arallel to the face
  integer :: ipW,ipE,ipS,ipN
  ! indices to start communications in the direction [n]ormal to the face
  integer :: inW,inE,inS,inN
  ! indices to start communications in the direction [n]ormal to the face (viscous terms)
  integer :: inW_v,inE_v,inS_v,inN_v
  !--------for the cases of adjoint block interfaces
  ! indices to start send routines in the direction [n]ormal to the face
  integer :: inWs,inEs,inSs,inNs
  ! indices to start receive routines in the direction [n]ormal to the face
  integer :: inWr,inEr,inSr,inNr
  ! indices to start send routines in the direction [n]ormal to the face (viscous terms)
  integer :: inWs_v,inEs_v,inSs_v,inNs_v
  ! indices to start receive routines in the direction [n]ormal to the face (viscous terms)
  integer :: inWr_v,inEr_v,inSr_v,inNr_v
  !-----------------------------------------------------------------------------
  ! indices to start communications in the direction [p]arallel for face+edges
  integer :: ipW_e,ipE_e,ipS_e,ipN_e
  ! indices to start communications in the direction [n]ormal for face+edges
  integer :: inW_e,inE_e,inS_e,inN_e
  
  ! indices to start send routines in the direction [n]ormal to the face [one-sided; variables]
  integer :: in1s,in2s,in3s,in4s
  ! indices to start send routines in the direction [n]ormal to the face [one-sided; increments]
  integer :: ii1s,ii2s,ii3s,ii4s,ii5s,ii6s
  ! ----------------------------------------------------------------------------
  !  6. further MPI constants for communications
  !     ========================================
  !     [used by Grid/grid_comm.f90,grid_comm_metrics.f90]
  !     [used by Parallel/mod_comm...]
  integer :: sizeofreal ! size of MPI real numbers
  integer, parameter :: tag=100 ! generic tag
  integer, dimension(MPI_STATUS_SIZE) :: status
  ! ----------------------------------------------------------------------------
  !  8. switch for one-sided or two-sided communication routines
  !     ========================================================
  logical :: is_two_sided_comm
  ! ----------------------------------------------------------------------------
  
contains

  !===============================================================
  subroutine mpi_set_dim
  !===============================================================
    !> Definition of MPI partitioning
  !===============================================================
    use mod_block
    use mod_constant ! <- for is_2d ??
    use mod_flow
    use warnstop
    implicit none
    ! ------------------------------------------------------------
    integer :: nbl
    integer :: cpt1,cpt2
    ! ------------------------------------------------------------
    ! partitioning
    integer :: ndom_tot ! number of proc per block
    ! ------------------------------------------------------------

    if (iproc==0) print *,'MPI Partitioning: set dimensions'
    !if (iproc==0) print *,'----------------'
    
    ! Check number of procs (block version)
    ! =====================
    ! sum numbers of proc per block
    ndom_tot=0
    do nbl=1,nbloc
       ndom_tot=ndom_tot+bl(nbl)%nproc
    enddo
    ! check if the total number of proc is the same as nproc (current number from mpirun -n nproc ...)
    if ((ndom_tot.ne.nproc).and.(idepart.ne.PRE_PROCESSING)) then
       if (iproc==0) print 98,ndom_tot
       call mpistop('Change nproc or partitioning. Shutting down...', 0)
    endif
98  format(1x,'BAD PARTITIONING, the number of procs must be:',i6)

    ! Determination of the block number for each process
    ! ==================================================
    ! Global array nob is the block number for iproc [from 1 to nbloc]
    allocate(nob(0:nproc-1))
    ! determine block number
    cpt1=0
    do nbl=1,nbloc
       cpt2=cpt1+bl(nbl)%nproc-1
       nob(cpt1:cpt2)=nbl
       cpt1=cpt2+1
    enddo
    !print 99,iproc,nob(iproc)
99 format(1x,'proc',i4,' belongs to block',i4)

    ! Determination of the rank of the leader process per block
    ! =========================================================
    allocate(iproc_leader(nbloc))
    iproc_leader(1)=0
    do nbl=2,nbloc
       iproc_leader(nbl)=iproc_leader(nbl-1)+bl(nbl-1)%nproc
    enddo

    ! Current block
    ! =============
    nbl=nob(iproc)

    ! Compute local ni,nj,nk for each blocks
    ! ======================================
    if (mod(bl(nbl)%ni,bl(nbl)%ndomi).ne.0) then
       if (iproc==0) print 100,nbl
       call mpistop('WARNING: not possible (ni must be divisible by ndomi)', 0)
    endif
    if (mod(bl(nbl)%nj,bl(nbl)%ndomj).ne.0) then
       if (iproc==0) print 100,nbl
       call mpistop('WARNING: not possible (nj must be divisible by ndomj)', 0)
    endif
    if (mod(bl(nbl)%nk,bl(nbl)%ndomk).ne.0) then
       if (iproc==0) print 100,nbl
       call mpistop('WARNING: not possible (nk must be divisible by ndomk)', 0)
    endif
100  format(1x,'Problem for Block #',i3)

    ! Set global grid sizes from block definitions
    ! ============================================
    ngx=bl(nbl)%ni
    ngy=bl(nbl)%nj
    ngz=bl(nbl)%nk
    
    ! if nk=1 then call 2-D solver
    ! ----------------------------
    if (ngz==1) is_2d=.true.
    if (is_2d) then
       dim=2
    else
       dim=3
    endif

    ! Set number of proc per direction from block definitions
    ! =======================================================
    ndomx=bl(nbl)%ndomi
    ndomy=bl(nbl)%ndomj
    ndomz=bl(nbl)%ndomk

    ! Set local grid sizes after partitioning
    ! =======================================
    nx=ngx/ndomx
    ny=ngy/ndomy
    nz=ngz/ndomz

    ! Set local grid sizes extended to ghost points (inviscid)
    ! =============================================
    nx1= 1-ngh
    nx2=nx+ngh
    ny1= 1-ngh
    ny2=ny+ngh
    nz1= 1-ngh
    nz2=nz+ngh
    
    if (is_2d) then
       nz=1
       nz1=1
       nz2=1
    endif

    ! Set local grid sizes extended to ghost points (viscous)
    ! =============================================
    nx1_v= 1-ngh_v
    nx2_v=nx+ngh_v
    ny1_v= 1-ngh_v
    ny2_v=ny+ngh_v
    nz1_v= 1-ngh_v
    nz2_v=nz+ngh_v
    
    if (is_2d) then
       nz1_v=1
       nz2_v=1
    endif

    ! Print informations at screen
    ! ============================
    if (iproc==0) then
       do nbl=1,nbloc
          print 96,nbl,bl(nbl)%ni,bl(nbl)%nj,bl(nbl)%nk,bl(nbl)%ndomi,bl(nbl)%ndomj,bl(nbl)%ndomk
          print *,'==========='
          print 97,bl(nbl)%BC
       enddo
       print *,'==========='
       write(6,fmt='(1x,''size of MPI domains per block: ni='',i5,'', nj='',i5,'', nk='',i5)') nx,ny,nz
    endif
96  format(1x,'Block #',i3,' (',i5,' x',i5,' x',i5,' points) on (',i3,' x',i3,' x',i3,' procs)')
97  format(1x,'~> boundary conditions at Imin:',i3,' / Imax:',i3,' / Jmin:',i3,' / Jmax:',i3,' / Kmin:',i3,' / Kmax:',i3)

  end subroutine mpi_set_dim
    
  !===============================================================
  subroutine mpi_intrablock
  !===============================================================
    !> Definition of MPI partitioning
  !===============================================================
    use mod_block
    use mod_grid
    implicit none
    ! ------------------------------------------------------------
    integer :: nbl
    ! ------------------------------------------------------------
    ! communicator splitting
    integer :: color
    integer :: COMM_bl ! sub-comm after splitting and before MPI_CART    
    ! ------------------------------------------------------------
    ! MPI_CART intrablock subcomm
    integer :: dims(3)
    logical :: reorder
    ! ------------------------------------------------------------

    if (iproc==0) print *,'MPI Partitioning: intrablock communicator'
    
    ! Creation of sub-communicators for blocks
    ! ========================================
    nbl=nob(iproc)
    color=nbl-1
    call MPI_COMM_SPLIT(COMM_global,color,iproc,COMM_bl,info)
    
    ! Create MPI_CART intrablock subcommunicators
    ! ===========================================

    ! Fill dimensions
    dims(1)=bl(nbl)%ndomi
    dims(2)=bl(nbl)%ndomj
    dims(3)=bl(nbl)%ndomk  

    ! Determine periodicity for intrablock communications
    periods(1) = .false.
    periods(2) = .false.
    periods(3) = .false.
    if ((bl(nbl)%BC(1)>0).and.(bl(nbl)%BC(2)==nbl)) &
         periods(1) = .true.
    if ((bl(nbl)%BC(3)>0).and.(bl(nbl)%BC(4)==nbl)) &
         periods(2) = .true.
    if ((.not.is_2D).and. &
        (bl(nbl)%BC(5)>0).and.(bl(nbl)%BC(6)==nbl)) &
         periods(3) = .true.

    ! Reorder rank in intrablock
    !reorder=.true.
    reorder=.false.

    ! Create communicator
    call MPI_CART_CREATE(COMM_bl,3,dims,periods,reorder,COMM_intrablock,info)

    ! Coordinates of proc in MPI_CART grid
    call MPI_CART_GET(COMM_intrablock,3,dims,periods,coord,info)
    !print 101,iproc,coord(1),coord(2),coord(3)
101 format(1x,'iproc',i4,', coord in subcomm (',i4,',',i4,',',i4,')')

    call MPI_BARRIER(COMM_global,info)

  end subroutine mpi_intrablock

  !===============================================================
  subroutine mpi_connect
  !===============================================================
    !> Definition of MPI partitioning
  !===============================================================
    use mod_block
    use mod_constant
    use mod_flow
    use mod_bc_periodicity ! for: init periodicity
    use mod_grid_directions
    use warnstop
    implicit none
    ! ------------------------------------------------------------
    integer :: i,ip,nbl,j,k,n
    ! ------------------------------------------------------------
    ! communicator splitting
    integer :: color
    ! integer :: COMM_bl ! sub-comm after splitting and before MPI_CART
    ! ------------------------------------------------------------
    ! MPI_CART intrablock subcomm
    ! integer :: dims(3)
    ! logical :: reorder
    ! ------------------------------------------------------------
    ! gather MPI intrablock infos to search neighbors
    integer :: iproc_cart,n_shift,nbl_n
    integer, dimension(:), allocatable :: rank
    integer :: n_W,n_E,n_S,n_N,n_F,n_B
    integer, dimension(:), allocatable :: neighborW,neighborE,neighborS,neighborN
    integer :: i_r ! for interblock rank
    integer, dimension(:), allocatable :: i_rank
    integer :: ndi_n,ndj_n,ndk_n
    integer :: coord_1,coord_2,coord_3
    ! ------------------------------------------------------------
    ! search double corners
    integer :: nD1,nD2
    ! ------------------------------------------------------------

    if (iproc==0) print *,'MPI Partitioning: connectivity'
    if (iproc==0) print *,'----------------'

    ! Creation of sub-communicators for blocks
    ! ========================================
    nbl=nob(iproc)

    ! No proc in MPI_CART grid
    call MPI_COMM_RANK(COMM_intrablock,iproc_cart,info)
    call MPI_BARRIER(COMM_global,info)

    ! Gather MPI_CART partitioning on all procs
    ! =========================================
    allocate(rank(0:nproc-1))
    allocate(coord1(0:nproc-1),coord2(0:nproc-1),coord3(0:nproc-1))
    n_shift=0
    if (nbl>1) then
       do i=1,nbl-1
          n_shift=n_shift+bl(i)%nproc
       enddo
    endif
    ! gather global ranks in the MPI_CART communicator on all procs
    call MPI_ALLGATHER(iproc_cart+n_shift,1,MPI_INTEGER,rank,1,MPI_INTEGER,COMM_global,info)
    ! gather coord in the MPI_CART communicator
    call MPI_ALLGATHER(coord(1),1,MPI_INTEGER,coord1,1,MPI_INTEGER,COMM_global,info)
    call MPI_ALLGATHER(coord(2),1,MPI_INTEGER,coord2,1,MPI_INTEGER,COMM_global,info)
    call MPI_ALLGATHER(coord(3),1,MPI_INTEGER,coord3,1,MPI_INTEGER,COMM_global,info)
    call MPI_BARRIER(COMM_global,info)
   
    ! Search North, South, West, East, Front and Back neighbors
    ! =========================================================
    neighbor=MPI_PROC_NULL
    call MPI_CART_SHIFT(COMM_intrablock,0,1,n_W,n_E,info)
    if (n_W.ne.MPI_PROC_NULL) neighbor(nW)=n_W+n_shift
    if (n_E.ne.MPI_PROC_NULL) neighbor(nE)=n_E+n_shift
    call MPI_CART_SHIFT(COMM_intrablock,1,1,n_S,n_N,info)
    if (n_S.ne.MPI_PROC_NULL) neighbor(nS)=n_S+n_shift
    if (n_N.ne.MPI_PROC_NULL) neighbor(nN)=n_N+n_shift
    call MPI_CART_SHIFT(COMM_intrablock,2,1,n_F,n_B,info)
    if (n_F.ne.MPI_PROC_NULL) neighbor(nF)=n_F+n_shift
    if (n_B.ne.MPI_PROC_NULL) neighbor(nB)=n_B+n_shift
    !print 102,iproc,neighbor(1),neighbor(2),neighbor(3),neighbor(4),neighbor(5),neighbor(6)
102 format(1x,'proc',i4,': neighbor ',i4,i4,i4,i4,i4,i4)

    ! Init periodicity Boundary Conditions
    ! ====================================
    call init_periodicity

    ! Search swap and reverse directions
    ! ==================================
    call grid_directions(neighbor(1:4))

    ! Define interblock neighbors
    ! ===========================
    
    ! Search neighbor of imin-face in neighboring block
    ! -------------------------------------------------
    if ((coord(1)==0).and.(bl(nbl)%BC(1)>0)) then
       nbl_n=bl(nbl)%BC(1)
       ndi_n=bl(nbl_n)%ndomi-1
       ndj_n=bl(nbl_n)%ndomj-1       
       ndk_n=bl(nbl_n)%ndomk-1

       do ip=bl(nbl_n)%proc_min,bl(nbl_n)%proc_max
          if (is_swapij2(1)) then
            if (is_rev2(1,2)) then
                coord_2=0
             else
                coord_2=ndj_n
             endif
             if (is_rev2(1,1)) then
                coord_1=ndi_n-coord(2)
             else
                coord_1=coord(2)
             endif
              if (is_rev2(1,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          elseif (is_swapik2(1)) then
             if (is_rev2(1,2)) then
                coord_3=0
             else
                coord_3=ndk_n
             endif
             if (is_rev2(1,1)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(1,3)) then
                coord_1=ndi_n-coord(3)
             else
                coord_1=coord(3)
             endif
          elseif (is_swapjk2(1)) then
             if (is_rev2(1,2)) then
                coord_1=0
             else
                coord_1=ndi_n
             endif
             if (is_rev2(1,1)) then
                coord_2=ndk_n-coord(3)
             else
                coord_2=coord(3)
             endif
             if (is_rev2(1,3)) then
                coord_3=ndj_n-coord(2)
             else
                coord_3=coord(2)
             endif
          elseif (is_swapijk2(1)) then !??? 2 possibilités
             if (is_rev2(1,1)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(1,2)) then
                coord_1=0
             else
                coord_1=ndi_n
             endif
             if (is_rev2(1,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          else
             if (is_rev2(1,2)) then
                coord_1=0
             else
                coord_1=ndi_n
             endif
             if (is_rev2(1,1)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(1,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          endif
          if ((coord1(ip)==coord_1).and. &
              (coord2(ip)==coord_2).and.(coord3(ip)==coord_3)) then
             neighbor(nW)=rank(ip)
             !print *,'proc',iproc,' (swapij',is_swapij2(1),'rev',is_rev2(1,:),') neighbor W after correct',neighbor(nW)
          endif
       enddo
    endif

    ! Search neighbor of imax-face in neighboring block
    ! -------------------------------------------------
    if ((coord(1)==ndomx-1).and.(bl(nbl)%BC(2)>0)) then
       nbl_n=bl(nbl)%BC(2)
       ndi_n=bl(nbl_n)%ndomi-1
       ndj_n=bl(nbl_n)%ndomj-1       
       ndk_n=bl(nbl_n)%ndomk-1

       do ip=bl(nbl_n)%proc_min,bl(nbl_n)%proc_max
          if (is_swapij2(2)) then
             if (is_rev2(2,1)) then
                coord_1=ndi_n-coord(2)
             else
                coord_1=coord(2)
             endif
             if (is_rev2(2,2)) then
                coord_2=ndj_n
             else
                coord_2=0
             endif
             if (is_rev2(2,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          elseif (is_swapik2(2)) then
             if (is_rev2(2,2)) then
                coord_3=ndk_n
             else
                coord_3=0
             endif
             if (is_rev2(2,1)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(2,3)) then
                coord_1=ndi_n-coord(3)
             else
                coord_1=coord(3)
             endif
          elseif (is_swapjk2(2)) then
             if (is_rev2(2,2)) then
                coord_1=ndi_n
             else
                coord_1=0
             endif
             if (is_rev2(2,1)) then
                coord_2=ndk_n-coord(3)
             else
                coord_2=coord(3)
             endif
             if (is_rev2(2,3)) then
                coord_3=ndj_n-coord(2)
             else
                coord_3=coord(2)
             endif
         elseif (is_swapijk2(2)) then ! ????? 2 possibilities
             if (is_rev2(2,1)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(2,2)) then
                coord_1=ndi_n
             else
                coord_1=0
             endif
             if (is_rev2(2,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          else
             if (is_rev2(2,1)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(2,2)) then
                coord_1=ndi_n
            else
                coord_1=0
             endif
             if (is_rev2(2,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          endif
          if ((coord1(ip)==coord_1).and. &
              (coord2(ip)==coord_2).and.(coord3(ip)==coord_3)) then
             neighbor(2)=rank(ip)
             !print *,'proc',iproc,' (swapij',is_swapij2(2),'rev',is_rev2(2,:),') neighbor E after correct',neighbor(nE)
          endif
       enddo
    endif
    
    ! Search neighbor of jmin-face in neighboring block
    ! -------------------------------------------------
    if ((coord(2)==0).and.(bl(nbl)%BC(3)>0)) then
       nbl_n=bl(nbl)%BC(3)
       ndi_n=bl(nbl_n)%ndomi-1
       ndj_n=bl(nbl_n)%ndomj-1       
       ndk_n=bl(nbl_n)%ndomk-1

       do ip=bl(nbl_n)%proc_min,bl(nbl_n)%proc_max
          if (is_swapij2(3)) then
             if (is_rev2(3,1)) then
                coord_2=ndj_n-coord(1)
             else
                coord_2=coord(1)
             endif
             if (is_rev2(3,2)) then
                coord_1=0
             else
                coord_1=ndi_n
             endif
             if (is_rev2(3,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          elseif (is_swapik2(3)) then
             if (is_rev2(3,1)) then
                coord_1=ndk_n-coord(3)
             else
                coord_1=coord(3)
             endif
             if (is_rev2(3,2)) then
                coord_2=0
             else
                coord_2=ndj_n
             endif
             if (is_rev2(3,3)) then
                coord_3=ndi_n-coord(1)
             else
                coord_3=coord(1)
             endif
          elseif (is_swapjk2(3)) then
             if (is_rev2(3,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(3,2)) then
                coord_3=0
             else
                coord_3=ndk_n
             endif
             if (is_rev2(3,3)) then
                coord_2=ndj_n-coord(3)
             else
                coord_2=coord(3)
             endif
          elseif (is_swapijk2(3)) then
             if (is_rev2(3,1)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
             if (is_rev2(3,2)) then
                coord_1=0
             else
                coord_1=ndi_n
             endif
             if (is_rev2(3,3)) then
                coord_2=ndk_n-coord(2)
             else
                coord_2=coord(2)
             endif
          else
             if (is_rev2(3,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(3,2)) then
                coord_2=0
             else
                coord_2=ndj_n
             endif
             if (is_rev2(3,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          endif
          if ((coord1(ip)==coord_1).and. &
              (coord2(ip)==coord_2).and.(coord3(ip)==coord_3)) then
             neighbor(3)=rank(ip)
             !print *,'proc',iproc,' (swapij',is_swapij2(3),'rev',is_rev2(3,:),') neighbor S after correct:',neighbor(nS)
          endif
       enddo
    endif

    ! Search neighbor of jmax-face in neighboring block
    ! -------------------------------------------------
    if ((coord(2)==ndomy-1).and.(bl(nbl)%BC(4)>0)) then
       nbl_n=bl(nbl)%BC(4)
       ndi_n=bl(nbl_n)%ndomi-1
       ndj_n=bl(nbl_n)%ndomj-1       
       ndk_n=bl(nbl_n)%ndomk-1

       do ip=bl(nbl_n)%proc_min,bl(nbl_n)%proc_max
          if (is_swapij2(4)) then
             if (is_rev2(4,1)) then
                coord_2=ndj_n-coord(1)
             else
                coord_2=coord(1)
             endif
             if (is_rev2(4,2)) then
                coord_1=ndi_n
             else
                coord_1=0
             endif
             if (is_rev2(4,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          elseif (is_swapik2(4)) then
             if (is_rev2(4,1)) then
                coord_1=ndk_n-coord(3)
             else
                coord_1=coord(3)
             endif
             if (is_rev2(4,2)) then
                coord_2=ndj_n
             else
                coord_2=0
             endif
             if (is_rev2(4,3)) then
                coord_3=ndi_n-coord(1)
             else
                coord_3=coord(1)
             endif
          elseif (is_swapjk2(4)) then
             if (is_rev2(4,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(4,2)) then
                coord_3=ndk_n
             else
                coord_3=0
             endif
             if (is_rev2(4,3)) then
                coord_2=ndj_n-coord(3)
             else
                coord_2=coord(3)
             endif
          elseif (is_swapijk2(4)) then
             if (is_rev2(4,1)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
             if (is_rev2(4,2)) then
                coord_1=ndi_n
             else
                coord_1=0
             endif
             if (is_rev2(4,3)) then
                coord_2=ndk_n-coord(2)
             else
                coord_2=coord(2)
             endif
          else
             if (is_rev2(4,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(4,2)) then
                coord_2=ndj_n
             else
                coord_2=0
             endif
             if (is_rev2(4,3)) then
                coord_3=ndk_n-coord(3)
             else
                coord_3=coord(3)
             endif
          endif
          if ((coord1(ip)==coord_1).and. &
              (coord2(ip)==coord_2).and.(coord3(ip)==coord_3)) then
             neighbor(4)=rank(ip)
          endif
       enddo
    endif

    ! Search neighbor of kmin-face in neighboring block
    ! -------------------------------------------------
    if ((coord(3)==0).and.(bl(nbl)%BC(5)>0)) then
       nbl_n=bl(nbl)%BC(5)
       ndi_n=bl(nbl_n)%ndomi-1
       ndj_n=bl(nbl_n)%ndomj-1
       ndk_n=bl(nbl_n)%ndomk-1

       do ip=bl(nbl_n)%proc_min,bl(nbl_n)%proc_max

          if (is_swapij2(5)) then ! TO BE DONE necessary ???
             if (is_rev2(5,1)) then
                coord_1=ndi_n-coord(2)
             else
                coord_1=coord(2)
             endif
             if (is_rev2(5,3)) then
                coord_2=ndj_n-coord(1)
             else
                coord_2=coord(1)
             endif
             if (is_rev2(5,2)) then
                coord_3=0
             else
                coord_3=ndk_n
             endif
          elseif (is_swapik2(5)) then
             if (is_rev2(5,1)) then
                coord_3=ndk_n-coord(1)
             else
                coord_3=coord(1)
             endif
             if (is_rev2(5,3)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(5,2)) then
                coord_1=0
             else
                coord_1=ndi_n
             endif
          elseif (is_swapjk2(5)) then
             if (is_rev2(5,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(5,3)) then
                coord_3=ndk_n-coord(2)
             else
                coord_3=coord(2)
             endif
             if (is_rev2(5,2)) then
                coord_2=0
             else
                coord_2=ndj_n
             endif
          elseif (is_swapijk2(5)) then ! TO BE DONE
             if (is_rev2(5,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(5,3)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(5,2)) then
                coord_3=0
             else
                coord_3=ndk_n
             endif
          else
             if (is_rev2(5,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(5,3)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(5,2)) then
                coord_3=0
             else
                coord_3=ndk_n
             endif
          endif
          if ((coord1(ip)==coord_1).and. &
              (coord2(ip)==coord_2).and.(coord3(ip)==coord_3)) then
             neighbor(5)=rank(ip)
          endif
       enddo
    endif
    
    ! Search neighbor of kmax-face in neighboring block
    ! -------------------------------------------------
    if ((coord(3)==ndomz-1).and.(bl(nbl)%BC(6)>0)) then
       nbl_n=bl(nbl)%BC(6)
       ndi_n=bl(nbl_n)%ndomi-1
       ndj_n=bl(nbl_n)%ndomj-1
       ndk_n=bl(nbl_n)%ndomk-1

       do ip=bl(nbl_n)%proc_min,bl(nbl_n)%proc_max

          if (is_swapij2(6)) then ! TO BE DONE necessary ???
             if (is_rev2(6,1)) then
                coord_1=ndi_n-coord(2)
             else
                coord_1=coord(2)
             endif
             if (is_rev2(6,3)) then
                coord_2=ndj_n-coord(1)
             else
                coord_2=coord(1)
             endif
             if (is_rev2(6,2)) then
                coord_3=ndk_n
             else
                coord_3=0
             endif
          elseif (is_swapik2(6)) then
             if (is_rev2(6,1)) then
                coord_3=ndk_n-coord(1)
             else
                coord_3=coord(1)
             endif
             if (is_rev2(6,3)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(6,2)) then
                coord_1=ndi_n
             else
                coord_1=0
             endif
          elseif (is_swapjk2(6)) then
             if (is_rev2(6,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(6,3)) then
                coord_3=ndk_n-coord(2)
             else
                coord_3=coord(2)
             endif
             if (is_rev2(6,2)) then
                coord_2=ndj_n
             else
                coord_2=0
             endif
          elseif (is_swapijk2(6)) then ! TO BE DONE
             if (is_rev2(6,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(6,3)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(6,2)) then
                coord_3=ndk_n
             else
                coord_3=0
             endif
          else
             if (is_rev2(6,1)) then
                coord_1=ndi_n-coord(1)
             else
                coord_1=coord(1)
             endif
             if (is_rev2(6,3)) then
                coord_2=ndj_n-coord(2)
             else
                coord_2=coord(2)
             endif
             if (is_rev2(6,2)) then
                coord_3=ndk_n
             else
                coord_3=0
             endif
          endif
          !coord_1=coord(1)
          !coord_2=coord(2)
          !coord_3=0

          if ((coord1(ip)==coord_1).and. &
              (coord2(ip)==coord_2).and.(coord3(ip)==coord_3)) then
             neighbor(6)=rank(ip)
          endif
       enddo
    endif

    !print 107,iproc,neighbor(1),neighbor(2),neighbor(3),neighbor(4),neighbor(5),neighbor(6)
107 format(1x,'proc',i4,': neighbor after correct ',i4,i4,i4,i4,i4,i4)

    !call mpistop('connectivity',0)

    ! Define tags for Send/Recv communications
    ! ========================================
    ! Send tags: tags
    ! ---------
    do i=1,6
       tags(i)=(iproc+1)*10+i
    enddo
    ! Receive tags: tagr
    ! ------------

    ! Pb periodicite LS59 9 blocs Euler
    if (TURB) then
       if ((nob(iproc)==1).or.(nob(iproc)==2).or.(nob(iproc)==8).or.(nob(iproc)==9)) then
          ndir(3)=4 ! by default 3/S exchange with 4/N
          ndir(4)=3 ! by default 4/N exchange with 3/S
       endif
    endif

    do i=1,6
       ip=-1
       if (neighbor(i)>=0) ip=neighbor(i)
       tagr(i)=(ip+1)*10+ndir(i)
    enddo
    
108 format(1x,'iproc',i4,', tags/tagr:',i6,'/',i6,' ',i6,'/',i6,' ',i6,'/',i6,' ',i6,'/',i6)
112 format(1x,'iproc',i4,', tags/tagr k:',i6,'/',i6,' ',i6,'/',i6)

    !call mpistop('here',0)

    ! Creation of interblock communicator
    ! ===================================
    ! (useful to communicate global grids)
    ! -----------------------------------   
    nbl=nob(iproc)
    if (iproc.eq.iproc_leader(nbl)) then
       color=0
    else
       color=1
    endif
    call MPI_COMM_SPLIT(COMM_global,color,iproc,COMM_interblock,info)

    ! Gather rank of all procs in subcommunicator COMM_interblock
    ! -----------------------------------------------------------
    call MPI_COMM_RANK(COMM_interblock,i_r,info)
    allocate(i_rank(0:nproc-1))
    call MPI_ALLGATHER(i_r,1,MPI_INTEGER,i_rank,1,MPI_INTEGER,COMM_global,info)

    call MPI_BARRIER(COMM_global,info)
    
    ! Neighborhood for interblock communications
    ! ------------------------------------------   
    neighbor_bl=MPI_PROC_NULL
    if (iproc.eq.iproc_leader(nbl)) then
       do i=1,6
          if (bl(nbl)%BC(i)>0) neighbor_bl(i)=i_rank(iproc_leader(bl(nbl)%BC(i)))
       enddo
       if (is_2D) neighbor_bl(5:6)=MPI_PROC_NULL

       !print 109,iproc,i_rank(iproc), &
       !     neighbor_bl(1),neighbor_bl(2),neighbor_bl(3),neighbor_bl(4),neighbor_bl(5),neighbor_bl(6)
    endif
109 format(1x,'proc',i4,' (',i4,')',': neighbor_bl',i4,i4,i4,i4,i4,i4)

    dble_corner=.true.    ! This line should be uncommented in case of 4-point corner in the vortex convection problem

    ! Define tags for Send/Recv interblock communications
    ! ===================================================
    if (iproc.eq.iproc_leader(nob(iproc))) then

       ! Send tags: tags_bl
       ! ------------------
       do i=1,6
          tags_bl(i)=(nob(iproc))*10+i
       enddo
       
       if (TURB) then
          ! Pb periodicite LS59 9 blocs Euler
          if ((nob(iproc)==1).or.(nob(iproc)==2).or.(nob(iproc)==8).or.(nob(iproc)==9)) then
             ndir_bl(3)=4 ! by default 3/S exchange with 4/N
             ndir_bl(4)=3 ! by default 4/N exchange with 3/S
          endif
       endif

       ! Receive tags: tagr_bl
       ! ---------------------
       do i=1,6
          ip=-1
          if (neighbor_bl(i)>=0) ip=neighbor_bl(i)
          tagr_bl(i)=(ip+1)*10+ndir_bl(i)
       enddo

110 format(1x,'iproc',i4,', tags_bl/tagr_bl:',i6,'/',i6,' ',i6,'/',i6,' ',i6,'/',i6,' ',i6,'/',i6)
111 format(1x,'iproc',i4,', tags_bl/tagr_bl k:',i6,'/',i6,' ',i6,'/',i6)
       
    endif

    ! Determine 'sizeofreal'
    ! ======================
    call MPI_TYPE_EXTENT(MPI_DOUBLE_PRECISION,sizeofreal,info)
    
    ! Start and end indices in the global grid *** TO BE CHANGED for multiblock ***
    ! ========================================
    allocate(coordx(0:nproc-1),coordy(0:nproc-1),coordz(0:nproc-1))
    coordx(iproc)=coord(1)*nx+1
    coordy(iproc)=coord(2)*ny+1
    coordz(iproc)=coord(3)*nz+1
    ! Send information to other all procs
    do ip=0,nproc-1
       call MPI_BCAST(coordx(ip),1,MPI_INTEGER,ip,COMM_global,info)
    enddo
    do ip=0,nproc-1
       call MPI_BCAST(coordy(ip),1,MPI_INTEGER,ip,COMM_global,info)
    enddo
    do ip=0,nproc-1
       call MPI_BCAST(coordz(ip),1,MPI_INTEGER,ip,COMM_global,info)
    enddo
    
    ! Create sub-communicators for slicing
    ! ====================================
    call sub_comm

  end subroutine mpi_connect

  !===============================================================
  subroutine sub_comm
  !===============================================================
    !> Create sub-communicators for slicing
  !===============================================================
    use mod_constant
    use mod_grid
    implicit none
    ! ------------------------------------------------------------
    integer :: color
    ! ------------------------------------------------------------

    ! create communicator of all processors with the same x-coordinate: COMMX
    ! =======================================================================
    color = coord(1)
    call MPI_COMM_SPLIT(COMM_intrablock,color,iproc,COMMX,info)
    
    ! create communicator of all processors with the same y-coordinate: COMMY
    ! =======================================================================
    color = coord(2)
    call MPI_COMM_SPLIT(COMM_intrablock,color,iproc,COMMY,info)
    
    ! create communicator of all processors with the same z-coordinate: COMMZ
    ! =======================================================================
    if (is_2D) then
       COMMZ = COMM_intrablock
    else
       color = coord(3)
       call MPI_COMM_SPLIT(COMM_intrablock,color,iproc,COMMZ,info)
       call MPI_COMM_SIZE(COMMZ,nprocz,info)
    endif

    ! create communicator with same xy-coordinate: COMMXY
    ! ===================================================
    color = coord(2)
    call MPI_COMM_SPLIT(COMMX,color,iproc,COMMXY,info)
    call MPI_COMM_RANK(COMMXY,iprocxy,info)
    call MPI_COMM_SIZE(COMMXY,nprocxy,info)

    ! create communicator with same yz-coordinate: COMMYZ
    ! ===================================================
    color = coord(2)
    call MPI_COMM_SPLIT(COMMZ,color,iproc,COMMYZ,info)
    call MPI_COMM_RANK(COMMYZ,iprocyz,info)
    call MPI_COMM_SIZE(COMMYZ,nprocyz,info)

    ! create communicator with same xz-coordinate: COMMXZ
    ! ===================================================
    color = coord(1)
    call MPI_COMM_SPLIT(COMMZ,color,iproc,COMMXZ,info)
    call MPI_COMM_RANK(COMMXZ,iprocxz,info)
    call MPI_COMM_SIZE(COMMXZ,nprocxz,info)

100 format(1x,'proc #',i4,' my color is',i3)

  end subroutine sub_comm

end module mod_mpi_part
