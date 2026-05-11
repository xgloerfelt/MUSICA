!=================================================================================
module mod_comm
!=================================================================================
  !> Module for non-blocking ISEND/IRECV MPI communications
  !> * "two-sided communications" *
!=================================================================================
  use mod_mpi_types_two_sided
  use mod_flow
  implicit none
  !-------------------------------------------------------------------------------
  ! Communications of unknown vector along faces
  ! ============================================
  ! 2D version
  integer, parameter :: size_2d=8*4 ! 2(send/recv)*4(neighbors)*4(variables)
  integer, dimension(size_2d) :: request_2d
  integer, dimension(MPI_STATUS_SIZE,size_2d) :: status_2d
  ! 3D version
  integer, parameter :: size_3d=12*5 ! 2(send/recv)*6(neighbors)*5(variables)
  integer, dimension(size_3d) :: request_3d
  integer, dimension(MPI_STATUS_SIZE,size_3d) :: status_3d
  !-------------------------------------------------------------------------------
  ! Communications of velocity/temperature derivatives along faces
  ! ==============================================================
  ! 2D version
  integer, parameter :: size_v_2d=8*6 ! 2(send/recv)*4(neighbors)*6(variables)
  integer, dimension(size_v_2d) :: request_v_2d
  integer, dimension(MPI_STATUS_SIZE,size_v_2d) :: status_v_2d
  ! 3D version
  integer, parameter :: size_v=12*12 ! 2(send/recv)*6(neighbors)*12(variables)
  integer, dimension(size_v) :: request_v
  integer, dimension(MPI_STATUS_SIZE,size_v) :: status_v
  !-------------------------------------------------------------------------------
  ! Communications of one variable along faces
  ! ==========================================
  ! 2D version
  integer, parameter :: size2d=8 ! 2(send/recv)*4(neighbors)*1(variable)
  integer, dimension(size2d) :: request2d
  integer, dimension(MPI_STATUS_SIZE,size2d) :: status2d
  ! 3D version
  integer, parameter :: size3d=12 ! 2(send/recv)*6(neighbors)*1(variable)
  integer, dimension(size3d) :: request3d
  integer, dimension(MPI_STATUS_SIZE,size3d) :: status3d

contains

  !!!!!!!!!!!!! Generic communications of unknown variables along faces !!!!!!!!!!

  !===============================================================================
  subroutine communication_2d(var1,var2,var3,var4,var5)
  !===============================================================================
    !> Call non-blocking communications in 2D (faces)
    !> * kept for compatibility *
    ! used in:
    !  * solver.f90 for initial comm of rho,rhou,... & mean0 (compatibility)
    !  * mod_init_TamDong.f90 for comm_U0_TD (restart mode)
    !  * mod_irs_*_v0-2.f90 for increments (compatibility with old versions)
    !  * flux_visc_5pts_SM.f90 for Sij (LES model) TO BE CHANGED
    !  * mod_init_hit.f90 for conservative variables rho,rhou,...
    !  * mod_pp_main.f90 for conservative variables rho,rhou,...
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var1,var2,var3,var4,var5
    ! ----------------------------------------------------------------------------

    call commun2d(var1,1)
    call commun2d(var2,2)
    call commun2d(var3,3)
    call commun2d(var5,4)

    call MPI_WAITALL(size_2d,request_2d,status_2d,info)

  end subroutine communication_2d

  !===============================================================================
  subroutine start_communication_2d(var1,var2,var3,var4,var5)
  !===============================================================================
    !> Start non-blocking communications in 2D (faces)
    !> NOT USED [for comm/computation overlap]
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var1,var2,var3,var4,var5
    ! ----------------------------------------------------------------------------

    call commun2d(var1,1)
    call commun2d(var2,2)
    call commun2d(var3,3)
    call commun2d(var5,4)

  end subroutine start_communication_2d

  !===============================================================================
  subroutine end_communication_2d
  !===============================================================================
    !> Close non-blocking communications in 2D (faces)
    !> NOT USED [for comm/computation overlap]
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    call MPI_WAITALL(size_2d,request_2d,status_2d,info)

  end subroutine end_communication_2d

  !===============================================================================
  subroutine communication_3d(var1,var2,var3,var4,var5)
  !===============================================================================
    !> Call non-blocking communications in 3D (faces)
    !> * kept for compatibility *
    ! used in:
    !  * solver.f90 for initial comm of rho,rhou,... & mean0 (compatibility)
    !  * mod_init_TamDong.f90 for comm_U0_TD (restart mode)
    !  * mod_irs_*_v0-2.f90 for increments (compatibility with old versions)
    !  * flux_visc_5pts_SM.f90 for Sij (LES model) TO BE CHANGED
    !  * mod_init_hit.f90 for conservative variables rho,rhou,...
    !  * mod_pp_main.f90 for conservative variables rho,rhou,...
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var1,var2,var3,var4,var5
    ! ----------------------------------------------------------------------------

    call commun3d(var1,1)
    call commun3d(var2,2)
    call commun3d(var3,3)
    call commun3d(var4,4)
    call commun3d(var5,5)

    call MPI_WAITALL(size_3d,request_3d,status_3d,info)

  end subroutine communication_3d

  !===============================================================================
  subroutine start_communication_3d(var1,var2,var3,var4,var5)
  !===============================================================================
    !> Start non-blocking communications in 3D (faces)
    !> NOT USED [for comm/computation overlap]
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var1,var2,var3,var4,var5
    ! ----------------------------------------------------------------------------

    call commun3d(var1,1)
    call commun3d(var2,2)
    call commun3d(var3,3)
    call commun3d(var4,4)
    call commun3d(var5,5)

  end subroutine start_communication_3d

  !===============================================================================
  subroutine end_communication_3d
  !===============================================================================
    !> Close non-blocking communications in 3D (faces)
    !> NOT USED [for comm/computation overlap]
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    call MPI_WAITALL(size_3d,request_3d,status_3d,info)

  end subroutine end_communication_3d

  !!!!!!!!!!!!!!!!! Communications of unknown vector along faces !!!!!!!!!!!!!!!!!

  !===============================================================================
  subroutine communication2d
  !===============================================================================
    !> Call non-blocking communications in 2D (faces)
    !> new version: June 2022, only for rho_n,rhou_n,...
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    call commun2d(rho_n,1)
    call commun2d(rhou_n,2)
    call commun2d(rhov_n,3)
    call commun2d(rhoe_n,4)

    call MPI_WAITALL(size_2d,request_2d,status_2d,info)

  end subroutine communication2d

  !===============================================================================
  subroutine commun2d(var,i)
  !===============================================================================
    !> NSEW communications using non-blocking ISEND/IRECV (2D faces)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,k,n
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var
    ! ----------------------------------------------------------------------------

    ! Counter: 2(send/recv)*6(neighbors)=12*(variable number)
    k=4*dim*(i-1)

    do n=1,2*dim
       call MPI_ISEND(var(iis(n),ijs(n),iks(n)),1,type_face(n), &
                      neighbor(n),tags(n),COMM_global,request_2d(k+2*n-1),info)
       call MPI_IRECV(var(iir(n),ijr(n),ikr(n)),1,type_face(n), &
                      neighbor(n),tagr(n),COMM_global,request_2d(k+2*n),info)
    enddo

  end subroutine commun2d

  !===============================================================================
  subroutine communication3d
  !===============================================================================
    !> Call non-blocking communications in 3D (faces)
    !> new version: June 2022, only for rho_n,rhou_n,...
    !  (written for easy switch with one-sided communications)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    call commun3d(rho_n,1)
    call commun3d(rhou_n,2)
    call commun3d(rhov_n,3)
    call commun3d(rhow_n,4)
    call commun3d(rhoe_n,5)

    call MPI_WAITALL(size_3d,request_3d,status_3d,info)

  end subroutine communication3d

  !===============================================================================
  subroutine commun3d(var,i)
  !===============================================================================
    !> Communications using non-blocking ISEND/IRECV (3D faces)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,k,n
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var
    ! ----------------------------------------------------------------------------

    ! Counter: 2(send/recv)*6(neighbors)=12*(variable number)
    k=4*dim*(i-1)

    do n=1,2*dim
       call MPI_ISEND(var(iis(n),ijs(n),iks(n)),1,type_face(n), &
                      neighbor(n),tags(n),COMM_global,request_3d(k+2*n-1),info)
       call MPI_IRECV(var(iir(n),ijr(n),ikr(n)),1,type_face(n), &
                      neighbor(n),tagr(n),COMM_global,request_3d(k+2*n),info)
    enddo

  end subroutine commun3d


  !!!!!!!!! Communications of velocity/temperature derivatives along faces !!!!!!!

  !===============================================================================
  subroutine communication_2dv
  !===============================================================================
    !> Call non-blocking communications for velocity/temperature derivatives
    !> in 2D (faces)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    call commun_2dv(dTx,1)
    call commun_2dv(dTy,2)
    call commun_2dv(dux,3)
    call commun_2dv(duy,4)
    call commun_2dv(dvx,5)
    call commun_2dv(dvy,6)

    call MPI_WAITALL(size_v_2d,request_v_2d,status_v_2d,info)

  end subroutine communication_2dv

  !===============================================================================
  subroutine start_communication_2dv
  !===============================================================================
    !> Start non-blocking communications for velocity/temperature derivatives
    !> in 2D (faces) * NOT USED (overlap comm/calc) *
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    ! Communicate faces for velocity derivatives
    ! ==========================================
    call commun_2dv(dTx,1)
    call commun_2dv(dTy,2)
    call commun_2dv(dux,3)
    call commun_2dv(duy,4)
    call commun_2dv(dvx,5)
    call commun_2dv(dvy,6)

  end subroutine start_communication_2dv

  !===============================================================================
  subroutine end_communication_2dv
  !===============================================================================
    !> End non-blocking communications for velocity/temperature derivatives
    !> in 2D (faces) * NOT USED (overlap comm/calc) *
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    call MPI_WAITALL(size_v_2d,request_v_2d,status_v_2d,info)

  end subroutine end_communication_2dv

  !===============================================================================
  subroutine commun_2dv(var,i)
  !===============================================================================
    !> Communications using non-blocking ISEND/IRECV (2D faces)
    !> for velocity/temperature derivatives
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,k,n
    real(wp), dimension(nx1_v:nx2_v,ny1_v:ny2_v,nz1_v:nz2_v) :: var
    ! ----------------------------------------------------------------------------

    ! Counter: 2(send/recv)*4(neighbors)=8*(variable number)
    k=4*dim*(i-1)

    do n=1,2*dim
       call MPI_ISEND(var(iis_v(n),ijs_v(n),iks_v(n)),1,type_face_v(n), &
                      neighbor(n),tags(n),COMM_global,request_v_2d(k+2*n-1),info)
       call MPI_IRECV(var(iir_v(n),ijr_v(n),ikr_v(n)),1,type_face_v(n), &
                      neighbor(n),tagr(n),COMM_global,request_v_2d(k+2*n),info)
    enddo

  end subroutine commun_2dv

  !===============================================================================
  subroutine communication_3dv
  !===============================================================================
    !> Call non-blocking communications for velocity/temperature derivatives
    !> in 3D (faces)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    ! Communicate faces NSEWFB for velocity derivatives
    ! =================================================
    call commun_3dv(dTx,1)
    call commun_3dv(dTy,2)
    call commun_3dv(dTz,3)
    call commun_3dv(dux,4)
    call commun_3dv(duy,5)
    call commun_3dv(duz,6)
    call commun_3dv(dvx,7)
    call commun_3dv(dvy,8)
    call commun_3dv(dvz,9)
    call commun_3dv(dwx,10)
    call commun_3dv(dwy,11)
    call commun_3dv(dwz,12)

    call MPI_WAITALL(size_v,request_v,status_v,info)

  end subroutine communication_3dv

  !===============================================================================
  subroutine start_communication_3dv
  !===============================================================================
    !> Start non-blocking communications for velocity/temperature derivatives
    !> in 3D (faces) * NOT USED (overlap comm/calc) *
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    ! Communicate faces for velocity derivatives
    ! ==========================================
    call commun_3dv(dTx,1)
    call commun_3dv(dTy,2)
    call commun_3dv(dTz,3)
    call commun_3dv(dux,4)
    call commun_3dv(duy,5)
    call commun_3dv(duz,6)
    call commun_3dv(dvx,7)
    call commun_3dv(dvy,8)
    call commun_3dv(dvz,9)
    call commun_3dv(dwx,10)
    call commun_3dv(dwy,11)
    call commun_3dv(dwz,12)

  end subroutine start_communication_3dv

  !===============================================================================
  subroutine end_communication_3dv
  !===============================================================================
    !> End non-blocking communications for velocity/temperature derivatives
    !> in 3D (faces) * NOT USED (overlap comm/calc) *
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    ! ----------------------------------------------------------------------------

    call MPI_WAITALL(size_v,request_v,status_v,info)

  end subroutine end_communication_3dv

  !===============================================================================
  subroutine commun_3dv(var,i)
  !===============================================================================
    !> Communications using non-blocking ISEND/IRECV (3D faces)
    !> for velocity/temperature derivatives
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: i,k,n
    real(wp), dimension(nx1_v:nx2_v,ny1_v:ny2_v,nz1_v:nz2_v) :: var
    ! ----------------------------------------------------------------------------

    ! Counter: 2(send/recv)*6(neighbors)=12*(variable number)
    k=4*dim*(i-1)

    do n=1,2*dim
       call MPI_ISEND(var(iis_v(n),ijs_v(n),iks_v(n)),1,type_face_v(n), &
                      neighbor(n),tags(n),COMM_global,request_v(k+2*n-1),info)
       call MPI_IRECV(var(iir_v(n),ijr_v(n),ikr_v(n)),1,type_face_v(n), &
                      neighbor(n),tagr(n),COMM_global,request_v(k+2*n),info)
    enddo
      
  end subroutine commun_3dv

  !===============================================================================
  subroutine communic2d(var)
  !===============================================================================
    !> Communications using non-blocking ISEND/IRECV (2D faces)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: n
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var
    ! ----------------------------------------------------------------------------

    do n=1,2*dim
       call MPI_ISEND(var(iis(n),ijs(n),iks(n)),1,type_face(n), &
                      neighbor(n),tags(n),COMM_global,request2d(2*n-1),info)
       call MPI_IRECV(var(iir(n),ijr(n),ikr(n)),1,type_face(n), &
                      neighbor(n),tagr(n),COMM_global,request2d(2*n),info)
    enddo

    call MPI_WAITALL(size2d,request2d,status2d,info)

  end subroutine communic2d

  !===============================================================================
  subroutine communic3d(var)
  !===============================================================================
    !> Communications using non-blocking ISEND/IRECV (2D faces)
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: n
    real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var
    ! ----------------------------------------------------------------------------

    do n=1,2*dim
       call MPI_ISEND(var(iis(n),ijs(n),iks(n)),1,type_face(n), &
                      neighbor(n),tags(n),COMM_global,request3d(2*n-1),info)
       call MPI_IRECV(var(iir(n),ijr(n),ikr(n)),1,type_face(n), &
                      neighbor(n),tagr(n),COMM_global,request3d(2*n),info)
    enddo

    call MPI_WAITALL(size3d,request3d,status3d,info)

  end subroutine communic3d

end module mod_comm
  
