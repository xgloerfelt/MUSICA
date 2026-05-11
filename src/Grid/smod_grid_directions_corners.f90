!=================================================================================
submodule (mod_grid_directions) smod_grid_directions_corners
!=================================================================================
  !> author: XG
  !> date: June 2024
  !> submodule to assign and share block corners + initialization
!=================================================================================

contains

  !===============================================================================
  module subroutine init_grid_directions
  !===============================================================================
    !> Init boolean indicators for swap/reverse directions
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    ! Indicator at domain level
    ! =========================
    
    ! Initialize is_swapij (swap i-j directions)
    ! ------------------
    is_swapij=.false.
    is_swapij2=.false.

    ! Initialize is_swapik (swap i-k directions)
    ! ------------------
    is_swapik=.false.
    is_swapik2=.false.

    ! Initialize is_swapjk (swap j-k directions)
    ! ------------------
    is_swapjk=.false.
    is_swapjk2=.false.
    
    ! Initialize is_rev (reverse direction)
    ! -----------------
    is_rev=.false.
    is_rev2=.false.
    
    ! Initialize array of neighboring directions
    ! ------------------------------------------
    ndir(1)=2 ! by default 1/W exchange with 2/E
    ndir(2)=1 ! by default 2/E exchange with 1/W
    ndir(3)=4 ! by default 3/S exchange with 4/N
    ndir(4)=3 ! by default 4/N exchange with 3/S
    ndir(5)=6 ! by default 5/F exchange with 6/B
    ndir(6)=5 ! by default 6/B exchange with 5/F
    
    ! Indicator at block level
    ! ========================
    
    ! Initialize is_swapij (swap i-j directions)
    ! ------------------
    is_swapij_bl=.false.
    is_swapij2_bl=.false.

    ! Initialize is_swapik (swap i-k directions)
    ! ------------------
    is_swapik_bl=.false.
    is_swapik2_bl=.false.

    ! Initialize is_swapjk (swap j-k directions)
    ! ------------------
    is_swapjk_bl=.false.
    is_swapjk2_bl=.false.
    
    ! Initialize is_rev (reverse direction)
    ! -----------------
    is_rev_bl=.false.
    is_rev2_bl=.false.
    
    ! Initialize array of neighboring directions
    ! ------------------------------------------
    ndir_bl(1)=2 ! by default 1/W exchange with 2/E
    ndir_bl(2)=1 ! by default 2/E exchange with 1/W
    ndir_bl(3)=4 ! by default 3/S exchange with 4/N
    ndir_bl(4)=3 ! by default 4/N exchange with 3/S
    ndir_bl(5)=6 ! by default 5/F exchange with 6/B
    ndir_bl(6)=5 ! by default 6/B exchange with 5/F

    ! Current block
    ! =============
    nbl=nob(iproc)

  end subroutine init_grid_directions

  !===============================================================================
  module subroutine share_block_corners
  !===============================================================================
    !> Assign and share block corners - 2D curvilinear/Cartesian version
    !> [4 corners, attribute of blocks]
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: n,m,ip
    integer, dimension(:,:), allocatable :: iproc_corner
    ! ----------------------------------------------------------------------------
    ! /!\ cannot use mod_mpi_part, which includes mod_grid_directions
    ! recreate coord1,coord2 -> TO BE CHANGED
    integer, dimension(:), allocatable :: coord1,coord2
    ! ----------------------------------------------------------------------------

    ! Current block
    ! =============
    nbl=nob(iproc)

    ! Determine block corners
    ! =======================
    !  3----------------4
    !  |                |
    !  |    ^           |
    !  |    | j         |
    !  |    |           |
    !  |    ----->      |
    !  |     i          |
    !  |                |
    !  1----------------2
    
    ! gather coord in the MPI_CART communicator
    ! -----------------------------------------
    allocate(coord1(0:nproc-1),coord2(0:nproc-1))
    call MPI_ALLGATHER(coord(1),1,MPI_INTEGER,coord1,1,MPI_INTEGER,COMM_global,info)
    call MPI_ALLGATHER(coord(2),1,MPI_INTEGER,coord2,1,MPI_INTEGER,COMM_global,info)

    ! determine who has corners
    ! -------------------------
    allocate(iproc_corner(nbloc,4))

    do ip=0,nproc-1
       n=nob(ip)
       if ((coord1(ip)==0).and.(coord2(ip)==0))                         iproc_corner(n,1)=ip
       if ((coord1(ip)==bl(n)%ndomi-1).and.(coord2(ip)==0))             iproc_corner(n,2)=ip
       if ((coord1(ip)==0).and.(coord2(ip)==bl(n)%ndomj-1))             iproc_corner(n,3)=ip
       if ((coord1(ip)==bl(n)%ndomi-1).and.(coord2(ip)==bl(n)%ndomj-1)) iproc_corner(n,4)=ip
    enddo

    ! fill corner values
    ! ------------------
    if (is_curv) then
       if ((coord(1)==0).and.(coord(2)==0)) then
          bl(nbl)%xcorner(1)=xc(1,1)
          bl(nbl)%ycorner(1)=yc(1,1)
       endif
       if ((coord(1)==ndomx-1).and.(coord(2)==0)) then
          bl(nbl)%xcorner(2)=xc(nx,1)
          bl(nbl)%ycorner(2)=yc(nx,1)
       endif
       if ((coord(1)==0).and.(coord(2)==ndomy-1)) then
          bl(nbl)%xcorner(3)=xc(1,ny)
          bl(nbl)%ycorner(3)=yc(1,ny)
       endif
       if ((coord(1)==ndomx-1).and.(coord(2)==ndomy-1)) then
          bl(nbl)%xcorner(4)=xc(nx,ny)
          bl(nbl)%ycorner(4)=yc(nx,ny)
       endif
    else
       if ((coord(1)==0).and.(coord(2)==0)) then
          bl(nbl)%xcorner(1)=x(1)
          bl(nbl)%ycorner(1)=y(1)
       endif
       if ((coord(1)==ndomx-1).and.(coord(2)==0)) then
          bl(nbl)%xcorner(2)=x(nx)
          bl(nbl)%ycorner(2)=y(1)
       endif
       if ((coord(1)==0).and.(coord(2)==ndomy-1)) then
          bl(nbl)%xcorner(3)=x(1)
          bl(nbl)%ycorner(3)=y(ny)
       endif
       if ((coord(1)==ndomx-1).and.(coord(2)==ndomy-1)) then
          bl(nbl)%xcorner(4)=x(nx)
          bl(nbl)%ycorner(4)=y(ny)
       endif
    endif

    ! MPI communication
    ! -----------------
    do n=1,nbloc
       do m=1,4
          call MPI_BCAST(bl(n)%xcorner(m),1,MPI_DOUBLE_PRECISION,iproc_corner(n,m),COMM_global,info)
          call MPI_BCAST(bl(n)%ycorner(m),1,MPI_DOUBLE_PRECISION,iproc_corner(n,m),COMM_global,info)
       enddo
    enddo

  end subroutine share_block_corners
    
end submodule smod_grid_directions_corners
