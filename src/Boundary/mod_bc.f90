!===============================================================
module mod_bc
!===============================================================
  !> Module for Boundary Conditions (BC)
!===============================================================
  use precision
  implicit none
  !---------------------------------------------------------------------------
  type border_face
     integer :: sort
     ! reference quantities imposed at boundary
     logical :: is_mean_ref
     ! number of IRS ghost points in MPI domain
     integer, dimension(6) :: ngh_irs
     ! CFL condition in interface for IRS scheme
     real(wp) :: cflmax(3)
     ! radiation center for Tam & Dong BC
     real(wp), dimension(:), pointer :: xrc,yrc,zrc
     ! 2D (periodic) polar coordinates for Tam & Dong BC
     real(wp), dimension(:,:), pointer :: ir,cosphi,sinphi
     ! 3D spherical coordinates for Tam & Dong BC
     real(wp), dimension(:,:,:), pointer :: i_r,cosp,sinp,cost,sint
     real(wp), dimension(:,:,:), pointer :: costcosp,costsinp,sintcosp,sintsinp
     ! Reference 2D profiles for boundary conditions
     ! [last index 1...10 corresponds to rho,u,v,w,p,c2,rhou,rhov,rhow,rhoe]
     real(wp), dimension(:,:,:), pointer :: Uref
     ! time-averaged primitive variables for Tam & Dong BC
     integer :: nvar0
     ! [last index 1...6 corresponds to rho0,u0,v0,w0,p0,c02]
     real(wp), dimension(:,:,:,:), pointer :: U0
     ! time-averaged primitive variables for Riemann perturbed (RFM) BC
     ! [last index 1...3 corresponds to roc0,prs_RHS0,Uin_RHS0]
     real(wp), dimension(:,:,:,:), pointer :: U0R
  end type border_face
  !---------------------------------------------------------------------------
  type border_edge
     integer :: sort
     ! 2D(periodic) polar coordinates for Tam & Dong BC
     real(wp), dimension(:,:), pointer :: ir,cosphi,sinphi
     ! 3D spherical coordinates for Tam & Dong BC
     real(wp), dimension(:,:,:), pointer :: i_r,cosp,sinp,cost,sint
     real(wp), dimension(:,:,:), pointer :: costcosp,costsinp,sintcosp,sintsinp
  end type border_edge
  !---------------------------------------------------------------------------
  type border_corner
     integer :: sort
     ! 3D spherical coordinates for Tam & Dong BC
     real(wp), dimension(:,:,:), pointer :: i_r,cosp,sinp,cost,sint
     real(wp), dimension(:,:,:), pointer :: costcosp,costsinp,sintcosp,sintsinp
  end type border_corner
  !---------------------------------------------------------------------------
  ! Boundary conditions
  logical :: is_boundary(3,2),is_TamDong,is_TamDong3D,is_TamDong_1pt
  logical :: is_inlet_outlet,is_endwall,is_inlet_outlet_pert,is_charac_pert
  logical :: is_bc_wall(3,2),is_bc_wall2(3,2)
  logical :: is_bc_TD(3,2),is_bc_1pt(3,2)
  logical :: is_bc_slip,is_slip(3,2) ! slip wall BC
  type(border_face), dimension(3,2) :: BC_face
  type(border_edge), dimension(3,2,2) :: BC_edge
  type(border_corner), dimension(2,2,2) :: BC_corner  
  !---------------------------------------------------------------------------
  real(wp) :: T_wall ! TO BE CHANGED ???? -> mod_constant ?
  !---------------------------------------------------------------------------
  logical :: is_BC_ref,is_read_ref,is_BCref_init ! TO BE CHANGED ??

contains

  !===============================================================================
  subroutine bc_define
  !===============================================================================
  !* Define Boundary Conditions
  ! ----------------------------
  ! Types of boundary conditions
  ! ----------------------------
  !    0 : wall BC
  !   -1 : unplugged
  !  -11 : unplugged
  !   -2 : unplugged
  !   -3 : non-reflecting characteristics BC
  !  -31 : unplugged
  !  -32 : unplugged
  !   -4 : inlet riemann conditions
  !  -41 : unplugged
  !   -5 : outlet riemann conditions
  !    1 : interior points
  !    2 : overlapping (interpolation)
  !*
  !===============================================================================
    use mod_mpi
    use mod_block
    use mod_grid
    use mod_constant
    use warnstop
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j,k
    integer :: nbl,nbl_1,nbl_2,nbl_3,nbl_4
    logical :: is_errBC
    ! ---------------------------------------------------------------------------

    ! Definition of faces
    ! ===================
    if (iproc==0) print *,'init BC faces'

    ! Initializations
    ! ---------------
    is_BC_ref=.false.
    is_slip=.false.
    do i=1,3
       do j=1,2
          BC_face(i,j)%sort=1
          is_boundary(i,j)=.false.
          BC_face(i,j)%is_mean_ref=.false.
       enddo
    enddo

    ! Determine face BC
    ! -----------------
    nbl=nob(iproc)
    if (coord(1)==0) then
       if (bl(nbl)%BC(1)<=0) then
          BC_face(1,1)%sort=bl(nbl)%BC(1)
          is_boundary(1,1)=.true.
          if (bl(nbl)%flag(1)=='r') then
             is_BC_ref=.true.
             BC_face(1,1)%is_mean_ref=.true.
          endif
          if (bl(nbl)%flag(1)=='s') is_slip(1,1)=.true.
       endif
    endif
    if (coord(1)==ndomx-1) then
       if (bl(nbl)%BC(2)<=0) then
          BC_face(1,2)%sort=bl(nbl)%BC(2)
          is_boundary(1,2)=.true.
          if (bl(nbl)%flag(2)=='r') then
             is_BC_ref=.true.
             BC_face(1,2)%is_mean_ref=.true.
          endif
          if (bl(nbl)%flag(2)=='s') is_slip(1,2)=.true.
       endif
    endif
    if (coord(2)==0) then
       if (bl(nbl)%BC(3)<=0) then
          BC_face(2,1)%sort=bl(nbl)%BC(3)
          is_boundary(2,1)=.true.
          if (bl(nbl)%flag(3)=='r') then
             is_BC_ref=.true.
             BC_face(2,1)%is_mean_ref=.true.
          endif
          if (bl(nbl)%flag(3)=='s') is_slip(2,1)=.true.
       endif
    endif
    if (coord(2)==ndomy-1) then
       if (bl(nbl)%BC(4)<=0) then
          BC_face(2,2)%sort=bl(nbl)%BC(4)
          is_boundary(2,2)=.true.
          if (bl(nbl)%flag(4)=='r') then
             is_BC_ref=.true.
             BC_face(2,2)%is_mean_ref=.true.
          endif
          if (bl(nbl)%flag(4)=='s') is_slip(2,2)=.true.
       endif
    endif
    if (coord(3)==0) then
       if (bl(nbl)%BC(5)<=0) then
          BC_face(3,1)%sort=bl(nbl)%BC(5)
          is_boundary(3,1)=.true.
          if (bl(nbl)%flag(5)=='r') then
             is_BC_ref=.true.
             BC_face(3,1)%is_mean_ref=.true.
          endif
          if (bl(nbl)%flag(5)=='s') is_slip(3,1)=.true.
       endif
    endif
    if (coord(3)==ndomz-1) then
       if (bl(nbl)%BC(6)<=0) then
          BC_face(3,2)%sort=bl(nbl)%BC(6)
          is_boundary(3,2)=.true.
          if (bl(nbl)%flag(6)=='r') then
             is_BC_ref=.true.
             BC_face(3,2)%is_mean_ref=.true.
          endif
          if (bl(nbl)%flag(6)=='s') is_slip(3,2)=.true.
       endif
    endif

    is_bc_slip= is_slip(1,1).or.is_slip(1,2) &
            .or.is_slip(2,1).or.is_slip(2,2) &
            .or.is_slip(3,1).or.is_slip(3,2)

    ! Set boolean indicator is_BC_ref & is_bc_slip
    ! --------------------------------------------
    call MPI_ALLREDUCE(MPI_IN_PLACE,is_BC_ref,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)
    call MPI_ALLREDUCE(MPI_IN_PLACE,is_bc_slip,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)

    ! Determine indicators is_bc_wall & is_bc_1pt
    ! -------------------------------------------
    is_bc_wall=.false.
    is_bc_1pt =.false.
    do i=1,3
       do j=1,2
          if (BC_face(i,j)%sort== 0) is_bc_wall(i,j)=.true.
          if (BC_face(i,j)%sort<=-3) is_bc_1pt(i,j) =.true.
          if (BC_face(i,j)%sort==-6) is_bc_1pt(i,j) =.false.
          if (is_bc_wall(i,j)) is_bc_1pt(i,j) =.true.
       enddo
    enddo

    ! is_bc_wall2: advancement of wall boundary points
    if (is_wall2) then
       is_bc_wall2=is_bc_wall
    else
       is_bc_wall2=.false.
    endif
    
    ! Determine indicator is_endwall
    ! ------------------------------
    is_endwall=.false.
    !is_endwall=.true.
    
    ! Determine indicator is_inlet_outlet
    ! --------------------------------------
    is_inlet_outlet=.false.
    do i=1,3
       do j=1,2
          if ((BC_face(i,j)%sort==-4).or.(BC_face(i,j)%sort==-5)) is_inlet_outlet=.true.
       enddo
    enddo
    call MPI_ALLREDUCE(MPI_IN_PLACE,is_inlet_outlet,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)

    ! Determine indicator is_inlet_outlet_pert
    ! ----------------------------------------
    is_inlet_outlet_pert=.false.
    do i=1,3
       do j=1,2
          if ((BC_face(i,j)%sort==-41)) then
             is_inlet_outlet_pert=.true.
             BC_face(i,j)%nvar0=3
          endif
       enddo
    enddo
    call MPI_ALLREDUCE(MPI_IN_PLACE,is_inlet_outlet_pert,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)

    ! Determine indicator is_charac_pert
    ! ----------------------------------
    is_charac_pert=.false.
    do i=1,3
       do j=1,2
          if ((BC_face(i,j)%sort==-31).or.(BC_face(i,j)%sort==-32)) then
             is_charac_pert=.true.
             BC_face(i,j)%nvar0=5
          endif
       enddo
    enddo
    call MPI_ALLREDUCE(MPI_IN_PLACE,is_charac_pert,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)

    ! Determine indicators is_TamDong
    ! -------------------------------
    ! true if there is one BC among block that use Tam & Dong's BC
    is_TamDong=.false.
    is_TamDong_1pt=.false.
    is_TamDong3D=.false.

    ! Compute mean field for Tam & Dong BC
    ! ====================================
    is_mean0=.false.

    ! Definition of edges
    ! ===================
    ! ----------------------------------------------------
    ! 1,1,1 : imin-jmin / left-bottom
    ! 1,1,2 : imin-jmax / left-top
    ! 1,2,1 : imax-jmin / right-bottom
    ! 1,2,2 : imax-jmax / right-top
    ! 2,1,1 : jmin-kmin / bottom-front
    ! 2,1,2 : jmin-kmax / bottom-back
    ! 2,2,1 : jmax-kmin / top-front
    ! 2,2,2 : jmax-kmax / top-back
    ! 3,1,1 : kmin-imin / front-left
    ! 3,1,2 : kmin-imax / front-right
    ! 3,2,1 : kmax-imin / back-left
    ! 3,2,2 : kmax-imax / back-right
    ! ----------------------------------------------------
    if (iproc==0) print *,'init BC edges'

    ! Initializations
    ! ---------------
    do i=1,3
       do j=1,2
          do k=1,2
             BC_edge(i,j,k)%sort=1
          enddo
       enddo
    enddo

    ! Edges along z (face 1: left)
    ! ----------------------------
    ! bottom
    if ((is_boundary(1,1)).and.(is_boundary(2,1))) then
       BC_edge(1,1,1)%sort=min(BC_face(1,1)%sort,BC_face(2,1)%sort)
    endif
    ! top
    if ((is_boundary(1,1)).and.(is_boundary(2,2))) then
       BC_edge(1,1,2)%sort=min(BC_face(1,1)%sort,BC_face(2,2)%sort)
    endif

    ! Edges along z (face 2: right)
    ! -----------------------------
    ! bottom
    if ((is_boundary(1,2)).and.(is_boundary(2,1))) then
       BC_edge(1,2,1)%sort=min(BC_face(1,2)%sort,BC_face(2,1)%sort)
    endif
    ! top
    if ((is_boundary(1,2)).and.(is_boundary(2,2))) then
       BC_edge(1,2,2)%sort=min(BC_face(1,2)%sort,BC_face(2,2)%sort)
    endif

    ! Edges along x (face 1: bottom)
    ! ------------------------------
    ! front
    if ((is_boundary(2,1)).and.(is_boundary(3,1))) then
       BC_edge(2,1,1)%sort=min(BC_face(2,1)%sort,BC_face(3,1)%sort)
    endif
    ! back
    if ((is_boundary(2,1)).and.(is_boundary(3,2))) then
       BC_edge(2,1,2)%sort=min(BC_face(2,1)%sort,BC_face(3,2)%sort)
    endif

    ! Edges along x (face 2: top)
    ! ---------------------------
    ! front
    if ((is_boundary(2,2)).and.(is_boundary(3,1))) then
       BC_edge(2,2,1)%sort=min(BC_face(2,2)%sort,BC_face(3,1)%sort)
    endif
    ! back
    if ((is_boundary(2,2)).and.(is_boundary(3,2))) then
       BC_edge(2,2,2)%sort=min(BC_face(2,2)%sort,BC_face(3,2)%sort)
    endif

    ! Edges along y (face 1: front)
    ! -----------------------------
    ! left
    if ((is_boundary(3,1)).and.(is_boundary(1,1))) then
       BC_edge(3,1,1)%sort=min(BC_face(3,1)%sort,BC_face(1,1)%sort)
    endif
    ! right
    if ((is_boundary(3,1)).and.(is_boundary(1,2))) then
       BC_edge(3,1,2)%sort=min(BC_face(3,1)%sort,BC_face(1,2)%sort)
    endif

    ! Edges along y (face 2: back)
    ! ----------------------------
    ! left
    if ((is_boundary(3,2)).and.(is_boundary(1,1))) then
       BC_edge(3,2,1)%sort=min(BC_face(3,2)%sort,BC_face(1,1)%sort)
    endif
    ! right
    if ((is_boundary(3,2)).and.(is_boundary(1,2))) then
       BC_edge(3,2,2)%sort=min(BC_face(3,2)%sort,BC_face(1,2)%sort)
    endif

    ! Determination of edge imin-jmin
    ! -------------------------------
    if ((coord(1)==0).and.(coord(2)==0).and.(bl(nbl)%BC(1)>0).and.(bl(nbl)%BC(3)>0)) then
       nbl_1=bl(nbl)%BC(1)
       nbl_3=bl(nbl)%BC(3)
       if ((bl(nbl_1)%BC(3)==0).and.(bl(nbl_3)%BC(1)==0)) BC_edge(1,1,1)%sort=2
       if ((bl(nbl_1)%BC(3)==0).and.(bl(nbl_3)%BC(1)==0)) print *,iproc,'BC_edge(1,1,1)',BC_edge(1,1,1)%sort
    endif

    ! Determination of edge imax-jmin
    ! -------------------------------
    if ((coord(1)==ndomx-1).and.(coord(2)==0).and.(bl(nbl)%BC(2)>0).and.(bl(nbl)%BC(3)>0)) then
       nbl_2=bl(nbl)%BC(2)
       nbl_3=bl(nbl)%BC(3)
       ! apply if wall or symmetry BCs are used
       if ( (bl(nbl_2)%BC(3)==0.or.bl(nbl_2)%BC(3)==-6) &
       .and.(bl(nbl_3)%BC(2)==0.or.bl(nbl_3)%BC(2)==-6)) BC_edge(1,2,1)%sort=2
       if ( (bl(nbl_2)%BC(3)==0.or.bl(nbl_2)%BC(3)==-6) &
       .and.(bl(nbl_3)%BC(2)==0.or.bl(nbl_3)%BC(2)==-6)) print *,iproc,'BC_edge(1,2,1)',BC_edge(1,2,1)%sort
    endif

    ! Determination of edge imin-jmax
    ! -------------------------------
    if ((coord(1)==0).and.(coord(2)==ndomy-1).and.(bl(nbl)%BC(1)>0).and.(bl(nbl)%BC(4)>0)) then
       nbl_1=bl(nbl)%BC(1)
       nbl_4=bl(nbl)%BC(4)
       if ((bl(nbl_1)%BC(4)==0).and.(bl(nbl_4)%BC(1)==0)) BC_edge(1,1,2)%sort=2
       if ((bl(nbl_1)%BC(4)==0).and.(bl(nbl_4)%BC(1)==0)) print *,iproc,'BC_edge(1,1,2)',BC_edge(1,1,2)%sort
    endif

    ! Determination of edge imax-jmax
    ! -------------------------------
    if ((coord(1)==ndomx-1).and.(coord(2)==ndomy-1).and.(bl(nbl)%BC(2)>0).and.(bl(nbl)%BC(4)>0)) then
       nbl_2=bl(nbl)%BC(2)
       nbl_4=bl(nbl)%BC(4)
       if ((bl(nbl_2)%BC(4)==0).and.(bl(nbl_4)%BC(2)==0)) BC_edge(1,2,2)%sort=2
       if ((bl(nbl_2)%BC(4)==0).and.(bl(nbl_4)%BC(2)==0)) print *,iproc,'BC_edge(1,2,2)',BC_edge(1,2,2)%sort
    endif

    ! Definition of corners
    ! ===================
    ! ----------------------------------------------------
    ! 1,1,1 : imin-jmin-kmin / left-bottom-front
    ! 1,1,2 : imin-jmin-kmax / left-bottom-back
    ! 1,2,1 : imin-jmax-kmin / left-top-front
    ! 1,2,2 : imin-jmax-kmax / left-top-back
    ! 2,1,1 : imax-jmin-kmin / right-bottom-front
    ! 2,1,2 : imax-jmin-kmax / right-bottom-back
    ! 2,2,1 : imax-jmax-kmin / right-top-front
    ! 2,2,2 : imax-jmax-kmax / right-top-back
    ! ----------------------------------------------------
    if (iproc==0) print *,'init BC corners'

    ! Initializations
    ! ---------------
    do i=1,2
       do j=1,2
          do k=1,2
             BC_corner(i,j,k)%sort=1
          enddo
       enddo
    enddo

    ! Corner left-bottom-front
    ! ------------------------
    if ((is_boundary(1,1)).and.(is_boundary(2,1)).and.(is_boundary(3,1))) then
       BC_corner(1,1,1)%sort=min(BC_face(1,1)%sort,BC_face(2,1)%sort,BC_face(3,1)%sort)
    endif
    ! Corner left-top-front
    ! ---------------------
    if ((is_boundary(1,1)).and.(is_boundary(2,2)).and.(is_boundary(3,1))) then
       BC_corner(1,2,1)%sort=min(BC_face(1,1)%sort,BC_face(2,2)%sort,BC_face(3,1)%sort)
    endif
    ! Corner right-bottom-front
    ! -------------------------
    if ((is_boundary(1,2)).and.(is_boundary(2,1)).and.(is_boundary(3,1))) then
       BC_corner(2,1,1)%sort=min(BC_face(1,2)%sort,BC_face(2,1)%sort,BC_face(3,1)%sort)
    endif
    ! Corner right-top-front
    ! ----------------------
    if ((is_boundary(1,2)).and.(is_boundary(2,2)).and.(is_boundary(3,1))) then
       BC_corner(2,2,1)%sort=min(BC_face(1,2)%sort,BC_face(2,2)%sort,BC_face(3,1)%sort)
    endif
    ! Corner left-bottom-back
    ! -----------------------
    if ((is_boundary(1,1)).and.(is_boundary(2,1)).and.(is_boundary(3,2))) then
       BC_corner(1,1,2)%sort=min(BC_face(1,1)%sort,BC_face(2,1)%sort,BC_face(3,2)%sort)
    endif
    ! Corner left-top-back
    ! --------------------
    if ((is_boundary(1,1)).and.(is_boundary(2,2)).and.(is_boundary(3,2))) then
       BC_corner(1,2,2)%sort=min(BC_face(1,1)%sort,BC_face(2,2)%sort,BC_face(3,2)%sort)
    endif
    ! Corner right-bottom-back
    ! ------------------------
    if ((is_boundary(1,2)).and.(is_boundary(2,1)).and.(is_boundary(3,2))) then
       BC_corner(2,1,2)%sort=min(BC_face(1,2)%sort,BC_face(2,1)%sort,BC_face(3,2)%sort)
    endif
    ! Corner right-top-back
    ! ---------------------
    if ((is_boundary(1,2)).and.(is_boundary(2,2)).and.(is_boundary(3,2))) then
       BC_corner(2,2,2)%sort=min(BC_face(1,2)%sort,BC_face(2,2)%sort,BC_face(3,2)%sort)
    endif

    ! Protection and consistency check for supersonic flow
    ! ====================================================
    if (Mach.ge.1) then
       ! 1. supersonic flow is not compatible with Tam&Dong's BCs
       ! --------------------------------------------------------
       is_errBC=.false.
       if ((BC_face(1,1)%sort==-1).or.(BC_face(2,1)%sort==-1).or. &
           (BC_face(2,1)%sort==-1).or.(BC_face(2,2)%sort==-1)) then
          is_errBC=.true.
       endif
       call MPI_ALLREDUCE(MPI_IN_PLACE,is_errBC,1,MPI_LOGICAL,MPI_LOR,COMM_global,info)
       if (is_errBC) &
            call mpistop('You cannot use Tam&Dong''s BCs for supersonic flow. Use characteristics (-3)',0)
    endif

  end subroutine bc_define

end module mod_bc

