!===============================================================================
subroutine grid_comm_metrics_cart(dx_,nx_,dir,ngh_)
!===============================================================================
  !> Communicate Cartesian metrics to fill ghost pts
  !> (simple blocking sendrecv)
!===============================================================================
  use mod_mpi_part
  use mod_grid
  implicit none
  ! ----------------------------------------------------------------------------
  integer, intent(in) :: dir  ! direction
  integer, intent(in) :: nx_  ! size
  integer, intent(in) :: ngh_ ! number of ghost points
  real(wp), dimension(1-ngh_:nx_+ngh_), intent(inout) :: dx_ ! metrics
  ! ---------------------------------------------------------------------------
  integer :: n1,n2   ! neighbors
  integer :: type_dx ! MPI type
  ! ----------------------------------------------------------------------------
  
  ! Fill ghost points (ngh_)
  ! ========================
  
  ! Define neighbors depending on dimension direction
  ! -------------------------------------------------
  n1=2*dir
  n2=2*dir-1
  
  ! MPI type for 1D exchange of size ngh_
  ! -------------------------------------
  call MPI_TYPE_VECTOR(ngh_,1,1,MPI_DOUBLE_PRECISION,type_dx,info)
  call MPI_TYPE_COMMIT(type_dx,info)

  ! MPI SENDRECV
  ! ------------ 
  ! Send to neighbor 1 and reception from neighbor 2
  call MPI_SENDRECV(dx_(nx_-ngh_+1),1,type_dx,neighbor(n1),tag &
       ,dx_(   -ngh_+1),1,type_dx,neighbor(n2),tag,COMM_global,status,info)  
  ! Send to neighbor 2 and reception from neighbor 1
  call MPI_SENDRECV(dx_(1)    ,1,type_dx,neighbor(n2),tag &
       ,dx_(nx_+1),1,type_dx,neighbor(n1),tag,COMM_global,status,info)
    
end subroutine grid_comm_metrics_cart

!===============================================================================
subroutine grid_comm_metrics_curv
!===============================================================================
  !> Communicate curvilinear metrics to fill ghost points
!===============================================================================
  use mod_mpi_types_two_sided
  use mod_grid
  implicit none
  ! ----------------------------------------------------------------------------
  ! ----------------------------------------------------------------------------
  
  ! Communications of metrics for inviscid fluxes (ngh ghost points)
  ! =============================================
  call comm_metrics(x_ksi,x_eta)
  call comm_metrics(y_ksi,y_eta)
  call MPI_BARRIER(COMM_global,info)

  ! Communications of metrics for viscous fluxes (2*ngh_v ghost points)
  ! ============================================
  call comm_metrics_v(x_ksi_v,x_eta_v)
  call comm_metrics_v(y_ksi_v,y_eta_v)
  call MPI_BARRIER(COMM_global,info)

  ! Delete MPI types for metrics communications
  call free_mpi_types_metrics

contains

  !=========================================================================
  subroutine comm_metrics(var1,var2)
  !=========================================================================
    !> Routine for communications of curvilinear metrics [inviscid]
  !=========================================================================
    implicit none
    ! ----------------------------------------------------------------------
    real(wp), dimension(nx1:nx2,ny1:ny2), intent(inout) :: var1,var2
    ! ----------------------------------------------------------------------
    integer :: n
    integer, parameter :: size2d=2*4
    integer, dimension(size2d) :: request2d
    integer, dimension(MPI_STATUS_SIZE,size2d) :: status2d
    ! ----------------------------------------------------------------------

    n=1
    call MPI_ISEND(var1(iis(n),ijs(n)),1,type_met(n), &
                   neighbor(n),tags(n),COMM_global,request2d(1),info)
    call MPI_IRECV(var1(iir(n),ijr(n)),1,type_met(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(2),info)

    n=2
    call MPI_ISEND(var1(iis(n),ijs(n)),1,type_met(n), &
                   neighbor(n),tags(n),COMM_global,request2d(3),info)
    call MPI_IRECV(var1(iir(n),ijr(n)),1,type_met(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(4),info)

    n=3
    call MPI_ISEND(var2(iis(n),ijs(n)),1,type_met(n), &
                   neighbor(n),tags(n),COMM_global,request2d(5),info)
    call MPI_IRECV(var2(iir(n),ijr(n)),1,type_met(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(6),info)

    n=4
    call MPI_ISEND(var2(iis(n),ijs(n)),1,type_met(n), &
                   neighbor(n),tags(n),COMM_global,request2d(7),info)
    call MPI_IRECV(var2(iir(n),ijr(n)),1,type_met(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(8),info)

    call MPI_WAITALL(size2d,request2d,status2d,info)
    
  end subroutine comm_metrics
  !=========================================================================

  !=========================================================================
  subroutine comm_metrics_v(var1,var2)
  !=========================================================================
    !> Routine for communications of curvilinear metrics [viscous]
  !=========================================================================
    implicit none
    ! ----------------------------------------------------------------------
    real(wp), dimension(nx1_v:nx2_v,ny1_v:ny2_v), intent(inout) :: var1,var2
    ! ----------------------------------------------------------------------
    integer :: n
    integer, parameter :: size2d=2*4
    integer, dimension(size2d) :: request2d
    integer, dimension(MPI_STATUS_SIZE,size2d) :: status2d
    ! ----------------------------------------------------------------------

    n=1
    call MPI_ISEND(var1(iis_v(n),ijs_v(n)),1,type_met_v(n), &
                   neighbor(n),tags(n),COMM_global,request2d(1),info)
    call MPI_IRECV(var1(iir_v(n),ijr_v(n)),1,type_met_v(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(2),info)

    n=2
    call MPI_ISEND(var1(iis_v(n),ijs_v(n)),1,type_met_v(n), &
                   neighbor(n),tags(n),COMM_global,request2d(3),info)
    call MPI_IRECV(var1(iir_v(n),ijr_v(n)),1,type_met_v(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(4),info)

    n=3
    call MPI_ISEND(var2(iis_v(n),ijs_v(n)),1,type_met_v(n), &
                   neighbor(n),tags(n),COMM_global,request2d(5),info)
    call MPI_IRECV(var2(iir_v(n),ijr_v(n)),1,type_met_v(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(6),info)

    n=4
    call MPI_ISEND(var2(iis_v(n),ijs_v(n)),1,type_met_v(n), &
                   neighbor(n),tags(n),COMM_global,request2d(7),info)
    call MPI_IRECV(var2(iir_v(n),ijr_v(n)),1,type_met_v(n), &
                   neighbor(n),tagr(n),COMM_global,request2d(8),info)

    call MPI_WAITALL(size2d,request2d,status2d,info)

  end subroutine comm_metrics_v
  !=========================================================================

end subroutine grid_comm_metrics_curv
