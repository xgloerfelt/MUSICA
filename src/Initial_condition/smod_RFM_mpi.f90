!===============================================================================
submodule (mod_RFM) smod_RFM_mpi
!===============================================================================
  !> author: XG
  !> date: November 2024
  !> Generation of MPI communicator for RFM initializations
!=============================================================================== 

contains

  !===============================================================================
  module subroutine RFM_mpi
  !===============================================================================
    !> 1/ Determine blocks/procs where RFM are applied
    !> 2/ Define iproc_leader_RFM
    !> 3/ Create MPI communicator for RFM initializations
  !===============================================================================
    use mod_mpi_part ! <- access to sub-communicators
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: ncount_,color
    ! ----------------------------------------------------------------------------
    
    ! 1/ Determine blocks/procs where RFM are applied
    !    ============================================

    ! TEMPORARY
    iproc_leader_rfm=0

    if (BC_face(1,1)%sort.lt.0) is_RFM_block=.true.
    call MPI_ALLREDUCE(MPI_IN_PLACE,is_RFM_block,1,MPI_LOGICAL,MPI_LOR,COMM_intrablock,info)
    
!!$    ! is_RFM put to false if not at imin
!!$    if ((BC_face(1,1)%sort.ge.0).and.(.not.CHAN)) is_RFM=.false.
!!$
!!$    ! Initialization of indicator is_RFM_block
!!$    is_RFM_block=is_RFM
!!$
!!$    ! Determination of the list of blocks using RFM & the new proc leader for RFM display
!!$    ! -----------------------------------------------------------------------------------
!!$    allocate(is_RFM_blocks(nbloc))
!!$    iproc_leader_RFM=-1
!!$    ncount_=0
!!$    if (iproc.eq.iproc_leader(nob(iproc))) then
!!$       call MPI_ALLGATHER(is_RFM_block,1,MPI_LOGICAL,is_RFM_blocks,1,MPI_LOGICAL,COMM_interblock,info)
!!$
!!$       do while ((iproc_leader_RFM.eq.-1).and.(ncount_.lt.nbloc))
!!$          ncount_=ncount_+1
!!$          if (is_RFM_blocks(ncount_)) iproc_leader_rfm=iproc_leader(ncount_)
!!$       enddo
!!$       ! Temporary stored in ncount_
!!$       ncount_ = iproc_leader_rfm
!!$    endif
!!$    ! Communication on all procs of each block
!!$    call MPI_ALLREDUCE(ncount_,iproc_leader_RFM,1,MPI_INTEGER,MPI_SUM,COMM_intrablock,info)
       
    ! 2/ Define iproc_leader_RFM
    !    =======================
    
    ! 3/ Create MPI communicator for RFM initializations
    !    ===============================================

   ! iproc_leader_RFM
    
    ! create communicator with same xy-coordinate
!!$    ! but on a reduced spanwise extent: COMMXY_red
!!$    ! ============================================
!!$    ndomz_red=4
!!$    if ((coord(3)==3).or.(coord(3)==4).or.(coord(3)==5).or.(coord(3)==6)) then
!!$       color=1
!!$    else
!!$       color=0
!!$    endif
!!$    call MPI_COMM_SPLIT(COMMXY,color,iproc,COMMXY_red,info)
    
  end subroutine RFM_mpi

end submodule smod_RFM_mpi
