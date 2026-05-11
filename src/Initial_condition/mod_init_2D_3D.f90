!===============================================================================
module mod_init_2D_3D
!===============================================================================
  !> Module to restart 3D case from 2D one (simple extrusion)
  ! limited to periodic flow along z
!===============================================================================
  implicit none
  ! ----------------------------------------------------------------------------
  ! ----------------------------------------------------------------------------

contains

  !=============================================================================
  subroutine extrude_2D_field
  !=============================================================================
    !> author: XG
    !> date: September 2021
    !> read 2D field and perform 2D->3D extrusion
  !=============================================================================
    use mod_ngh
    use mod_mpi
    use mod_block
    use mod_io
    use mod_utils
    implicit none
    ! --------------------------------------------------------------------------
    integer :: k,n,m1,m2
    integer :: i1,i2,j1,j2
    real(wp), dimension(:,:,:), allocatable :: rho_o,rhou_o,rhov_o,rhow_o,rhoe_o
    ! --------------------------------------------------------------------------
    
    ! Allocate old field
    ! ==================
    allocate( rho_o(1-ngh:nx+ngh,1-ngh:ny+ngh,1))
    allocate(rhou_o(1-ngh:nx+ngh,1-ngh:ny+ngh,1))
    allocate(rhov_o(1-ngh:nx+ngh,1-ngh:ny+ngh,1))
    allocate(rhow_o(1-ngh:nx+ngh,1-ngh:ny+ngh,1))
    allocate(rhoe_o(1-ngh:nx+ngh,1-ngh:ny+ngh,1))
       
    ! Create MPI_IO types and field structure for old field [field_o]
    ! =====================================================
    allocate(field_o(nbloc))
    field_o(nob(iproc))%MPI_COMM = COMM_intrablock
    call mod_io_init(ngx,ngy,1,nx,ny,1,nx,ny,1, &
         ngh,3,coord,is_IOtec_read,is_IOtec_write,field_o(nob(iproc)))

    ! Read old field
    ! ==============
    if (is_IOtec_read) then
       binfile='restart_bl'//trim(numchar(nob(iproc)))//'.plt'
    else
       binfile='restart_bl'//trim(numchar(nob(iproc)))//'.bin'
    endif
        
    call read_vol_o(binfile, rho_o(1:nx,1:ny,1:1) &
                           ,rhou_o(1:nx,1:ny,1:1) &
                           ,rhov_o(1:nx,1:ny,1:1) &
                           ,rhow_o(1:nx,1:ny,1:1) &
                           ,rhoe_o(1:nx,1:ny,1:1) )

    ! Extrude 2D field in 3D (assuming that the field is uniform in the spanwise direction)
    ! ======================
    do k=1,nz
        rho(1:nx,1:ny,k)= rho_o(1:nx,1:ny,1)
       rhou(1:nx,1:ny,k)=rhou_o(1:nx,1:ny,1)
       rhov(1:nx,1:ny,k)=rhov_o(1:nx,1:ny,1)
       rhow(1:nx,1:ny,k)=rhow_o(1:nx,1:ny,1)
       rhoe(1:nx,1:ny,k)=rhoe_o(1:nx,1:ny,1)
    enddo

    ! Deallocate variable for old field
    ! =================================
    deallocate(rho_o,rhou_o,rhov_o,rhow_o,rhoe_o)

    ! Deallocate I/O strcture for old field
    ! =====================================
    deallocate(field_o)

    if (iproc==0) print *,'2D->3D extrusion of restart files OK'
    
  end subroutine extrude_2D_field
  
end module mod_init_2D_3D
