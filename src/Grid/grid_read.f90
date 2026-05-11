!==============================================================================
subroutine grid_read(gridname)
!==============================================================================
  !> Read grids in PLOT3D format (ASCII)
!==============================================================================
  use mod_grid
  use mod_mpi
  implicit none
  ! ---------------------------------------------------------------------------
  character(len=*) :: gridname
  ! ---------------------------------------------------------------------------
  ! Local variables
  integer :: i,j,k,m
  integer :: ni,nj,nk
  ! ---------------------------------------------------------------------------

  open(50,file=gridname,form='formatted')
  rewind(50)
  read(50,*) m
  read(50,*) ni,nj,nk
  read(50,*) ((xgc(i,j),i=1,ni),j=1,nj)
  read(50,*) ((ygc(i,j),i=1,ni),j=1,nj)
  close(50)

end subroutine grid_read
