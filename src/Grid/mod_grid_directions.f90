!===============================================================================
module mod_grid_directions
!===============================================================================
  !> Module to search swap and reverse directions between domains or blocks
!===============================================================================
  use mod_grid
  use mod_block
  use mod_mpi
  implicit none
  ! ----------------------------------------------------------------------------
  integer, private :: nbl ! current block
  ! ----------------------------------------------------------------------------
  ! Indicator at domain level:
  ! ==========================
  ! indicators for swap i-j directions
  logical, dimension(6) :: is_swapij,is_swapij2
  ! indicators for swap i-k directions
  logical, dimension(6) :: is_swapik,is_swapik2
  ! indicators for swap j-k directions
  logical, dimension(6) :: is_swapjk,is_swapjk2
  ! indicators for swap i-j-k directions
  logical, dimension(6) :: is_swapijk,is_swapijk2
  ! indicators for reverse directions
  logical, dimension(6,3) :: is_rev,is_rev2
  ! directions of neighboring faces
  integer, dimension(6) :: ndir
  ! ----------------------------------------------------------------------------
  ! Indicator at block level:
  ! =========================
  ! indicators for swap i-j block directions
  logical, dimension(6) :: is_swapij_bl,is_swapij2_bl
  ! indicators for swap i-k block directions
  logical, dimension(6) :: is_swapik_bl,is_swapik2_bl
  ! indicators for swap j-k block directions
  logical, dimension(6) :: is_swapjk_bl,is_swapjk2_bl
  ! indicators for swap i-j-k block directions
  logical, dimension(6) :: is_swapijk_bl,is_swapijk2_bl
  ! indicators for reverse block directions
  logical, dimension(6,3) :: is_rev_bl,is_rev2_bl
  ! directions of neighboring faces for blocks
  integer, dimension(6) :: ndir_bl
  ! ----------------------------------------------------------------------------
  
  interface
     !==========================================================================
     ! Initializations [in smod_grid_directions_corners]
     !==========================================================================
     module subroutine init_grid_directions
     end subroutine init_grid_directions
     !==========================================================================
     ! Routines to determine corners [also used by mod_bc_periodicity]
     !==========================================================================
     module subroutine share_block_corners
     end subroutine share_block_corners
     !==========================================================================
     ! 2D version: for 2.5D curvilinear grids
     !==========================================================================
     module subroutine grid_directions(neighbors)
       integer, dimension(4), intent(in) :: neighbors    
     end subroutine grid_directions
     !==========================================================================
     module subroutine check_directions(list_nb,iswap_ij, &
                                        irev_parallel,irev_normal,n_dir)
       integer, dimension(4), intent(in) :: list_nb
       logical, dimension(4), intent(inout)  :: iswap_ij
       logical, dimension(4), intent(inout)  :: irev_parallel,irev_normal
       integer, dimension(6), intent(inout)  :: n_dir 
     end subroutine check_directions
     !==========================================================================
  end interface
  
end module mod_grid_directions
