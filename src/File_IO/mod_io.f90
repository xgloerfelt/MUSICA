!==============================================================================================
module mod_io
!==============================================================================================
  !> author: Luca Sciacovelli, XG
  !> date: April 2018
  !> Module for Input/Output routines
!==============================================================================================
  use mod_constant ! <- for is_mean0 , STBL in mod_io_planes for stats TO BE CHANGED
  use mod_mpi_part ! ???? mod_mpi sufficient ?? maybe for COMM_intrablock in planes
  use mod_flow     ! <- for grid & solution
  use mod_time     ! <- for tstar
  use mod_tecplot  ! <- module defining Tecplot/Bin I/O
  implicit none
  ! -------------------------------------------------------------------------------------------
  ! options for creating binary file
  integer, parameter :: WRITE=1,READ=2
  integer, parameter :: WRITE_LEADER=3,READ_LEADER=4,READ_DEB=5,READ_OLD=6,WRITE_GRID=7
  ! -------------------------------------------------------------------------------------------
  ! Value of timestamp and type of operation to perform on binary file
  character(len=50) :: binfile='./restart0000_0000.plt'
  character(len=50) :: TDfile
  character(len=9) :: filestamp
  character(len=4) :: filext_read,filext_write
  logical :: is_IOtec_read,is_IOtec_write
  logical :: is_timestamp
  ! -------------------------------------------------------------------------------------------
  ! Variables for MPI writing
  integer :: ndata
  real(wp), dimension(:,:,:,:), allocatable, target :: dummy
  character(len=10), dimension(:), allocatable, target :: dataname
  ! -------------------------------------------------------------------------------------------
  ! Derived type with all informations for one block (dim is number of blocks)
  type(teciotype), dimension(:), allocatable  :: field
  ! -------------------------------------------------------------------------------------------
  ! Derived type with all informations for one block (dim is number of blocks)
  ! ~> this type is used in INTERP mode to store old field to be interpolated
  type(teciotype), dimension(:), allocatable  :: field_o
  ! -------------------------------------------------------------------------------------------
  ! Derived type with all informations for one block (dim is number of blocks)
  ! ~> this type is used to read/write extended grid
  type(teciotype), dimension(:), allocatable  :: grid_ex_
  ! -------------------------------------------------------------------------------------------
  integer :: COMM_rw_grid

contains

  !==============================================================================================
  subroutine read_write_volume(binfile,TDfile,operation,gridname)
  !==============================================================================================
    !> author: Luca Sciacovelli
    !> date: April 2018
    !> read/write binary restart volume
  !==============================================================================================
    use mod_utils
    implicit none
    ! -------------------------------------------------------------------------------------------
    ! Input/Output arguments
    character(len=*), intent(in) :: binfile,TDfile
    integer, intent(in) :: operation
    character(len=*), optional :: gridname !  TO BE CHANGED ??? -> never used at the present time
    ! -------------------------------------------------------------------------------------------
    ! Local variables
    integer  :: i,j,k,m,ndata,filetype
    logical  :: iexist
    real(wp) :: soltime
    character(len=30) :: gridfile
    ! -------------------------------------------------------------------------------------------
    ! for LITTLE_ENDIAN <-> BIG_ENDIAN conversion *** COMMENTED ***
    ! integer :: nbytes_dbl,ierror
    ! -------------------------------------------------------------------------------------------

    ! =========================================
    ! Write/Read GRID (only for tecplot format)
    ! =========================================

    ! Name of the grid file ! TO BE CHANGED ???
    ! =====================
    ! can be defined as optional input of the subroutine but never used at the present time
    if (present(gridname)) then
       gridfile=gridname
    else
       gridfile='./grid_bl'//trim(numchar(nob(iproc)))//'.plt'
    endif

    ! Prepare number and name of data: x,y,z coordinates (Att. CARTESIAN only)
    ! ===============================
    ndata=3
    allocate(dataname(ndata),varlist(ndata))
    dataname(1:ndata) = (/'X','Y','Z'/)

    ! Write volume grid : done only if tecplot format is selected
    ! ===================
    if (((operation==WRITE).or.(operation==WRITE_GRID)).and.(is_IOtec_write)) then

       ! check if grid file already exists
       ! ---------------------------------
       inquire(file=gridfile,exist=iexist)

       ! if not: write GRID
       ! ------------------
       if ((.not.iexist).or.(idepart==FROM_SCRATCH)) then

          ! allocate and initialize dummy variable for datas
          allocate(dummy(nx,ny,nz,ndata))
          dummy = 0.0_wp

          ! fill data x,y,z in dummy array
          do j=1,ny
             do i=1,nx
                dummy(i,j,:,1)=xc(i,j)
                dummy(i,j,:,2)=yc(i,j)
             enddo
          enddo
          do k=1,nz
             dummy(:,:,k,3)=z(k)
          enddo

          ! fill varlist (pointer on datas)
          do m=1,ndata
             varlist(m)%data=>dummy(:,:,:,m)
             varlist(m)%name= dataname(m)
          enddo

          ! filetype [0:full; 1:only grid; 2:only solution]
          filetype=1
          ! non-dimensional time
          soltime=tstar

          ! write grid block in separate file
          if (iproc.eq.0) write(*,*) 'Writing gridfile ~>',trim(gridfile)
          call write_tec(gridfile,filetype,soltime,field(nob(iproc)))

          ! free temporary data
          deallocate(dummy)

       endif ! end if test iexist

    endif ! end write grid if tecplot format

    ! free pointer varlist & dataname
    ! ===============================
    deallocate(varlist,dataname)

    ! only write tecplot grid (for post-processing: pp_convert)
    if (operation==WRITE_GRID) return

    ! ==================================================
    ! Read/Write instantaneous solution in restart files
    ! ==================================================

    ! Restart files store conservative variables in global volume
    ! ===========================================================
    ndata = 5
    allocate(varlist(ndata),dataname(ndata),dummy(nx,ny,nz,ndata))
    dummy=0.0_wp
    dataname(1:ndata)=(/'rro','rou','rov','row','roe'/)
    
    ! fill varlist (pointer on datas)
    ! ===============================
    do m=1,ndata
       varlist(m)%data=>dummy(:,:,:,m)
       varlist(m)%name= dataname(m)
    enddo

    ! Write volume instantaneous solution
    ! ===================================
    if (operation==WRITE) then

       ! fill data: instantaneous conservative variables
       dummy(:,:,:,1)= rho(1:nx,1:ny,1:nz)
       dummy(:,:,:,2)=rhou(1:nx,1:ny,1:nz)
       dummy(:,:,:,3)=rhov(1:nx,1:ny,1:nz)
       dummy(:,:,:,4)=rhow(1:nx,1:ny,1:nz)
       dummy(:,:,:,5)=rhoe(1:nx,1:ny,1:nz)

       ! filetype [0:full; 1:only grid; 2:only solution]
       filetype=2
       ! non-dimensional time
       soltime=tstar

       ! write instantaneous solution block
       if (iproc.eq.0) write(*,*) 'Writing restart ~>',trim(binfile)
       call write_tec(binfile,filetype,soltime,field(nob(iproc)))

    endif ! end write instantaneous solution

    ! Read volume instantaneous solution
    ! ==================================
    if (operation==READ) then

       ! check file existence
       call mpicheckfile(binfile)

       ! read instantaneous solution block
       if (iproc.eq.0) write(*,*) 'Reading restart ~>',trim(binfile)
       call read_tec(binfile,field(nob(iproc)))

       ! If on Big-Endian machine (Turing), swap bytes to write in Little-Endian
       ! =======================================================================
       !if (ichar(transfer(1,'a'))==0) then
       !   ! Taille du type de base MPI_DOUBLE_PRECISION
       !   call MPI_TYPE_SIZE(MPI_DOUBLE_PRECISION,nbytes_dbl,ierror)
       !   do m=1,ndata
       !      call conv(dummy(:,:,:,m),nbytes_dbl,size(dummy(:,:,:,m)))
       !   enddo
       !endif

       ! fill data: instantaneous conservative variables
        rho(1:nx,1:ny,1:nz)=dummy(:,:,:,1)
       rhou(1:nx,1:ny,1:nz)=dummy(:,:,:,2)
       rhov(1:nx,1:ny,1:nz)=dummy(:,:,:,3)
       rhow(1:nx,1:ny,1:nz)=dummy(:,:,:,4)
       rhoe(1:nx,1:ny,1:nz)=dummy(:,:,:,5)

    endif ! end read instantaneous solution

    ! free pointer varlist, dataname, dummy
    ! =====================================
    deallocate(varlist,dataname,dummy)

  end subroutine read_write_volume

  !==============================================================================================
  subroutine read_write_vol(binfile,operation,U_var)
  !==============================================================================================
    !> author: XG
    !> date: April 2022
    !> read/write volume for prescribed n_var variables
  !==============================================================================================
    implicit none
    ! -------------------------------------------------------------------------------------------
    ! Input/Output arguments
    character(len=*), intent(in) :: binfile
    integer, intent(in) :: operation
    real(wp), dimension(:,:,:,:), target :: U_var ! variable array
    ! -------------------------------------------------------------------------------------------
    ! Local variables
    integer  :: m,ndata,filetype
    real(wp) :: soltime
    ! -------------------------------------------------------------------------------------------

    ! Number & name of datas
    ! ======================
    ndata=size(U_var,4)
    allocate(varlist(ndata),dataname(ndata))
    dataname(1:ndata)='x'

    ! fill varlist (pointer on datas)
    ! ===============================
    do m=1,ndata
       varlist(m)%data=> U_var(:,:,:,m)
       varlist(m)%name= dataname(m)
    enddo

    ! Write volume for datas
    ! ======================
    if (operation==WRITE) then

       ! filetype [0:full; 1:only grid; 2:only solution]
       filetype=2
       ! non-dimensional time
       soltime=tstar

       ! write operation
       if (iproc.eq.0) write(*,*) 'Writing ', trim(binfile)
       call write_tec(binfile,filetype,soltime,field(nob(iproc)))

    endif

    ! Read volume for datas
    ! =====================
    if (operation==READ) then

       ! check file existence
       call mpicheckfile(binfile)

       ! read operation
       if (iproc.eq.0) write(*,*) 'Reading ',trim(binfile)
       call read_tec(binfile,field(nob(iproc)))

    endif

    ! free pointer varlist, dataname
    ! ==============================
    deallocate(varlist,dataname)

  end subroutine read_write_vol

  !==============================================================================================
  subroutine read_vol_o(binfile,rho_o,rhou_o,rhov_o,rhow_o,rhoe_o)
  !==============================================================================================
    !> author: XG
    !> date: April 2021
    !> read/write volume for old field [added for interp2d]
  !==============================================================================================
    implicit none
    ! -------------------------------------------------------------------------------------------
    ! Input/Output arguments
    character(len=*), intent(in) :: binfile
    real(wp), dimension(:,:,:) :: rho_o,rhou_o,rhov_o,rhow_o,rhoe_o
    ! -------------------------------------------------------------------------------------------
    ! Local variables
    integer :: m,ndata
    ! -------------------------------------------------------------------------------------------

    ! Restart files store conservative variables in global volume
    ! ===========================================================
    ndata=5
    allocate(varlist(ndata),dataname(ndata),dummy(size(rho_o,1),size(rho_o,2),size(rho_o,3),ndata))
    dummy=0.0_wp
    dataname(1:5)=(/'rro','rou','rov','row','roe'/)

    ! fill varlist (pointer on datas)
    ! ===============================
    do m=1,ndata
       varlist(m)%data=>dummy(:,:,:,m)
       varlist(m)%name= dataname(m)
    enddo

    ! check file existence
    ! ====================
    call mpicheckfile(binfile)

    ! read instantaneous solution to be interpolated
    ! ==============================================
    if (iproc.eq.0) write(*,*) 'Reading old restart ~>', trim(binfile)
    call read_tec(binfile,field_o(nob(iproc)))

    ! fill data: instantaneous conservative variables
    ! ==========
     rho_o= dummy(:,:,:,1)
    rhou_o= dummy(:,:,:,2)
    rhov_o= dummy(:,:,:,3)
    rhow_o= dummy(:,:,:,4)
    rhoe_o= dummy(:,:,:,5)

    ! free pointer varlist,dataname,dummy
    ! ===================================
    deallocate(varlist,dataname,dummy)

  end subroutine read_vol_o

  !==============================================================================================
  subroutine read_write_grid_curv(gridname,ngh_,operation)
  !==============================================================================================
    !> author: AB,XG
    !> date: February 2024
    !> MPI-IO read/write binary grid for 2D curvilinear grid: xgc, ygc if 2D/ xgc, ygc, zg if 3D
  !==============================================================================================
    use mod_block
    use mod_utils
    implicit none
    ! -------------------------------------------------------------------------------------------
    ! Input/Output arguments
    character(len=*), intent(in) :: gridname
    integer, intent(in) :: operation,ngh_
    ! -------------------------------------------------------------------------------------------
    ! Local variables IO
    integer :: type_mat_curv,type_mat_cart,type_mat_view1,type_mat_view2
    integer :: ierror,nbytes_dbl,fh
    integer(kind=MPI_OFFSET_KIND) :: offset ! file offset
    integer, dimension(1) :: shape_gr2,start_gr2
    integer, dimension(1) :: shape_glob2,shape_local2,start_local2
    integer, dimension(2) :: shape_gr1,start_gr1
    integer, dimension(2) :: shape_glob1,shape_local1,start_local1
    integer, dimension(MPI_STATUS_SIZE) :: statut
    ! Local variables read/write
    logical  :: iexist
    ! -------------------------------------------------------------------------------------------

    ! Get size of the type MPI_DOUBLE_PRECISION
    call MPI_TYPE_SIZE(MPI_DOUBLE_PRECISION,nbytes_dbl,ierror)

    ! Creation of the derived type type_local that defines the array with/without ghost cells
    ! ======================================================================================
    if ((operation==WRITE_LEADER).or.(operation==READ_LEADER)) then
       ! Shape of xc & yc array with ghost cells
       shape_gr1= (/ ngx+2*ngh_, ngy+2*ngh_ /)
       ! Shape of z array with ghost cells
       shape_gr2= (/ ngz+2*ngh_ /)
    else if ((operation==READ).or.(operation==WRITE)) then
       ! Shape of xc & yc array with ghost cells
       shape_gr1= (/ nx+2*ngh_, ny+2*ngh_ /)
       ! Shape of z array with ghost cells
       shape_gr2= (/ nz+2*ngh_ /)
    else
       call mpistop("Unknown type of operation in read_write_grid_curv in mod_io.f90",1)
    endif
    ! Starting coordinates for array (directly taken into account in MPI_FILE_SET_VIEW)
    start_gr1= (/ 0, 0 /)
    start_gr2= (/ 0 /)

    ! Creation of derived type type_mat_curv
    ! --------------------------------------
    call MPI_TYPE_CREATE_SUBARRAY(2,shape_gr1,shape_gr1,start_gr1, &
         MPI_ORDER_FORTRAN,MPI_DOUBLE_PRECISION,type_mat_curv,ierror)
    ! Commit of type_mat_curv
    call MPI_TYPE_COMMIT(type_mat_curv,ierror)
    if (nz.gt.1) then
       ! Creation of derived type type_mat_cart
       ! --------------------------------------
       call MPI_TYPE_CREATE_SUBARRAY(1,shape_gr2,shape_gr2,start_gr2, &
            MPI_ORDER_FORTRAN,MPI_DOUBLE_PRECISION,type_mat_cart,ierror)
       ! Commit of type_mat_cart
       call MPI_TYPE_COMMIT(type_mat_cart,ierror)
    endif

    ! Creation of type type_mat_nogh_view to set the view on the file
    ! ===============================================================
    if ((operation==WRITE_LEADER).or.(operation==READ_LEADER)) then
       ! Shape of the global & local array for 2D curvilinear grid
       shape_glob1=(/ ngx+2*ngh_, ngy+2*ngh_ /); shape_local1=(/ ngx+2*ngh_, ngy+2*ngh_ /)
       ! Shape of the global & local array for spanwise cartesian grid
       shape_glob2=(/ ngz+2*ngh_ /); shape_local2=(/ ngz+2*ngh_ /)
       ! Starting coordinates for local array
       start_local1=(/ 0, 0 /); start_local2=(/ 0 /)
    else
       ! Shape of the global & local array for 2D curvilinear grid
       shape_glob1=(/ ngx+2*ngh_, ngy+2*ngh_ /); shape_local1=(/ nx+2*ngh_, ny+2*ngh_ /)
       ! Shape of the global & local array for spanwise cartesian grid
       shape_glob2=(/ ngz+2*ngh_ /); shape_local2=(/ nz+2*ngh_ /)
       ! Starting coordinates for local array
       start_local1=(/ coord(1)*nx, coord(2)*ny /); start_local2=(/ coord(3)*nz /)
    endif

    ! Creation of derived type type_mat_view1
    ! ---------------------------------------
    call MPI_TYPE_CREATE_SUBARRAY(2,shape_glob1,shape_local1,start_local1, &
         MPI_ORDER_FORTRAN,MPI_DOUBLE_PRECISION,type_mat_view1,ierror)
    ! Commit of type_mat_view1
    call MPI_TYPE_COMMIT(type_mat_view1,ierror)
    
    ! Creation of derived type type_mat_view2
    ! ---------------------------------------
    if (nz.gt.1) then
       call MPI_TYPE_CREATE_SUBARRAY(1,shape_glob2,shape_local2,start_local2, &
            MPI_ORDER_FORTRAN,MPI_DOUBLE_PRECISION,type_mat_view2,ierror)
       ! Commit of type_mat_view2
       call MPI_TYPE_COMMIT(type_mat_view2,ierror)
    endif

    ! ===========================================
    ! Read/Write GRID (with ngh_ extended points)
    ! ===========================================
    ! Create temporary communicator
    ! -----------------------------
    if ((operation.eq.WRITE_LEADER).or.(operation==READ_LEADER)) then
       call MPI_COMM_SPLIT(COMM_global,iproc,iproc,COMM_rw_grid,info)
    else
       COMM_rw_grid=COMM_intrablock
    endif

    ! Open file for reading/writing
    ! -----------------------------
    if ((operation==WRITE_LEADER).or.(operation==WRITE)) then
       call MPI_FILE_OPEN(COMM_rw_grid,trim(gridname),MPI_MODE_WRONLY+MPI_MODE_CREATE,MPI_INFO_NULL,fh,ierror)
    else
       call MPI_FILE_OPEN(COMM_rw_grid,trim(gridname),MPI_MODE_RDONLY,MPI_INFO_NULL,fh,ierror)
    endif
    if (ierror/=MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in opening gridfile ' &
         // trim(gridname),1)

    ! Reading/Writing xc & yc
    ! -----------------------
    ! Setting the view on the file
    call MPI_FILE_SET_VIEW(fh,0_MPI_OFFSET_KIND,MPI_DOUBLE_PRECISION,type_mat_view1,'native',MPI_INFO_NULL,ierror)
    if (operation==WRITE_LEADER) then
       ! Writing xc
       call MPI_FILE_WRITE_ALL(fh,xgce(1-ngh_:ngx+ngh_,1-ngh_:ngy+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in writing gridfile ' &
            //trim(gridname),1)
       ! Writing yc
       call MPI_FILE_WRITE_ALL(fh,ygce(1-ngh_:ngx+ngh_,1-ngh_:ngy+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in writing gridfile ' &
            //trim(gridname),1)
    else if (operation==READ_LEADER) then
       ! Reading xc
       call MPI_FILE_READ_ALL(fh,xgce(1-ngh_:ngx+ngh_,1-ngh_:ngy+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in reading gridfile ' &
            //trim(gridname),1)
       ! Reading yc
       call MPI_FILE_READ_ALL(fh,ygce(1-ngh_:ngx+ngh_,1-ngh_:ngy+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in reading gridfile ' &
            //trim(gridname),1)
    else if (operation==WRITE) then
       ! Writing xc
       call MPI_FILE_WRITE_ALL(fh,xc(1-ngh_:nx+ngh_,1-ngh_:ny+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in writing gridfile ' &
            //trim(gridname),1)
       ! Writing yc
       call MPI_FILE_WRITE_ALL(fh,yc(1-ngh_:nx+ngh_,1-ngh_:ny+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in writing gridfile ' &
            //trim(gridname),1)
    else
       ! Reading xc
       call MPI_FILE_READ_ALL(fh,xc(1-ngh_:nx+ngh_,1-ngh_:ny+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in reading gridfile ' &
            //trim(gridname),1)
       ! Reading yc
       call MPI_FILE_READ_ALL(fh,yc(1-ngh_:nx+ngh_,1-ngh_:ny+ngh_),1,type_mat_curv,statut,ierror)
       if (ierror /= MPI_SUCCESS) call mpistop('MPI_IO: Error in read_write_grid_curv in reading gridfile ' &
            //trim(gridname),1)
    endif

    ! Reading/Writing z
    ! -----------------
    if (nz.gt.1) then
       ! Setting the offset
       offset = nbytes_dbl*(ngx+2*ngh_)*(ngy+2*ngh_)*2
       ! Setting the view on the file
       call MPI_FILE_SET_VIEW(fh,offset,MPI_DOUBLE_PRECISION,type_mat_view2,'native',MPI_INFO_NULL,ierror)
       if (operation==WRITE_LEADER) then
          ! Writing z
          call MPI_FILE_WRITE_ALL(fh,zg(1-ngh_:ngz+ngh_),1,type_mat_cart,statut,ierror)
          if (ierror /= MPI_SUCCESS) &
               call mpistop('MPI_IO: Error in read_write_grid_curv in writing gridfile ' &
            //trim(gridname),1)
       elseif (operation==READ_LEADER) then
          ! Reading z
          call MPI_FILE_READ_ALL(fh,zg(1-ngh_:ngz+ngh_),1,type_mat_cart,statut,ierror)
          if (ierror /= MPI_SUCCESS) &
               call mpistop('MPI_IO: Error in read_write_grid_curv in reading gridfile ' &
            //trim(gridname),1)
       elseif (operation==WRITE) then
          ! Writing z
          call MPI_FILE_WRITE_ALL(fh,z(1-ngh_:nz+ngh_),1,type_mat_cart,statut,ierror)
          if (ierror /= MPI_SUCCESS) &
               call mpistop('MPI_IO: Error in read_write_grid_curv in writing gridfile ' &
            //trim(gridname),1)
       else
          ! Reading z
          call MPI_FILE_READ_ALL(fh,z(1-ngh_:nz+ngh_),1,type_mat_cart,statut,ierror)
          if (ierror /= MPI_SUCCESS) &
               call mpistop('MPI_IO: Error in read_write_grid_curv in reading gridfile ' &
            //trim(gridname),1)
       endif
    endif

    ! Close file
    ! ----------
    call MPI_FILE_CLOSE(fh,ierror) ! Close file

    ! Free types for MPI-IO of grid
    ! =============================
    call MPI_TYPE_FREE(type_mat_curv,info); call MPI_TYPE_FREE(type_mat_view1,info)
    if (nz.gt.1) then
       call MPI_TYPE_FREE(type_mat_cart,info); call MPI_TYPE_FREE(type_mat_view2,info)
    endif

  end subroutine read_write_grid_curv

  !==============================================================================================
  subroutine mpicheckfile(filen)
  !==============================================================================================
    !> author: Luca Sciacovelli
    !> date: April 2018
    !> MPI subroutine to check existence of a file
  !==============================================================================================
    implicit none
    ! -------------------------------------------------------------------------------------------
    ! Inputs/Outputs
    character(len=*) :: filen
    ! -------------------------------------------------------------------------------------------
    ! Local variables
    logical :: filex
    integer :: myid_local
    ! -------------------------------------------------------------------------------------------

    ! Determine rank in general communicator
    ! --------------------------------------
    call MPI_COMM_RANK(MPI_COMM_WORLD,myid_local,info)

    ! Check existence of file
    ! -----------------------
    inquire(file=trim(filen),exist=filex)

    if (.not.filex) then
       call mpistop('Cannot find '//trim(filen)//' Shutting down...',1)
    endif

  end subroutine mpicheckfile

end module mod_io
