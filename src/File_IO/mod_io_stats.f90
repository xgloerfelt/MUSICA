!==============================================================================================
module mod_io_stats
!==============================================================================================
  !> author: Luca Sciacovelli, XG
  !> date: 2018, 2021
  !> Module for Input/Output routines
!==============================================================================================
  use mod_io_snapshots
  implicit none
  ! -------------------------------------------------------------------------------------------
  ! -------------------------------------------------------------------------------------------

contains

  !==============================================================================================
  subroutine read_write_stats_xy(operation,ibl2read)
  !==============================================================================================
    !> author: Luca Sciacovelli, XG
    !> date: June 2018, 2021
    !> read/write stats data on xy plane (averaged in time and along z)
  !==============================================================================================
    use mod_utils
    implicit none
    ! -------------------------------------------------------------------------------------------
    ! Input/Output arguments
    integer, intent(in) :: operation,ibl2read
    ! -------------------------------------------------------------------------------------------
    ! Local variables
    character(len=17) :: stats1file,stats2file
    integer  :: n,nx1p,nx2p,ny1p,ny2p,nz1p,nz2p
    integer  :: filetype
    ! -------------------------------------------------------------------------------------------
    ! added for heat flux budgets
    character(len=17) :: stats3file
    integer :: n_stat
    ! -------------------------------------------------------------------------------------------

    ! Only if stats are computed (iteration counter greater than ndeb)
    ! ================================================================
    if (ntotal.lt.ndeb) return

    ! Define plane for storing stats quantities
    ! =========================================
    nx1p=plane_stats%tectype%nx1
    nx2p=plane_stats%tectype%nx2
    ny1p=plane_stats%tectype%ny1
    ny2p=plane_stats%tectype%ny2
    nz1p=plane_stats%tectype%nz1
    nz2p=plane_stats%tectype%nz2

    filetype=2
    !filetype=0

    !print *,iproc,'blc',nob(iproc),'istec',plane_stats%tectype%is_IOtec_read

    !call mpistop('end tokyo',0)
    
    ! I/O file names [cut in 2 parts]
    ! ==============
    if (plane_stats%tectype%is_IOtec_read) then
       stats1file='stats1_bl'//trim(numchar(ibl2read))//'.plt'
       stats2file='stats2_bl'//trim(numchar(ibl2read))//'.plt'
    else
       stats1file='stats1_bl'//trim(numchar(ibl2read))//'.bin'
       stats2file='stats2_bl'//trim(numchar(ibl2read))//'.bin'
    endif

    if (is_budgetTflux) then
       n_stat=nstat-135
       if (plane_stats%tectype%is_IOtec_read) then
          stats3file='stats3_bl'//trim(numchar(ibl2read))//'.plt'
       else
          stats3file='stats3_bl'//trim(numchar(ibl2read))//'.bin'
       endif
    else
       n_stat=nstat
    endif
    
    select case (operation)

    case (WRITE)

       ! Take mean along span (if z-direction is homogeneous)
       ! ====================
       avg_s=0.0_wp
       call MPI_REDUCE(avg_t,avg_s,nx*ny*nstat,MPI_DOUBLE_PRECISION,MPI_SUM,0,COMMXY,info)
       avg_s=avg_s/dble(ndomz)

       ! First slot of statistics
       ! ========================
       ! pack data
       ndata=23
       allocate(varlist(ndata),dummy(nx1p:nx2p,ny1p:ny2p,nz1p:nz2p,ndata))

       dummy(1:nx,1:ny,1,1:ndata)=avg_s(1:nx,1:ny,1:ndata)

       do n=1,ndata
          write(varlist(n)%name,'(A3,I0)') 'var',n
          varlist(n)%data => dummy(:,:,:,n)
       enddo

       if (iproc.eq.0) write(*,*) 'Writing stats1... '// stats1file
       call write_tec(trim(stats1file),filetype,tstar,plane_stats%tectype)
 
       deallocate(varlist,dummy)

       ! Second slot of statistics
       ! =========================       
       ndata=n_stat-23
       allocate(varlist(ndata),dummy(nx,ny,1,ndata))

       dummy(1:nx,1:ny,1,1:ndata)=avg_s(1:nx,1:ny,24:n_stat)

       do n=1,ndata
          write(varlist(n)%name,'(A3,I0)') 'var',n+23
          varlist(n)%data => dummy(:,:,:,n)
       enddo

       if (iproc.eq.0) write(*,*) 'Writing stats2... '// stats2file
       call write_tec(trim(stats2file),filetype,tstar,plane_stats%tectype )

       deallocate(varlist,dummy)

       if (is_budgetTflux) then
          ! Third slot of statistics
          ! =========================
          ndata=nstat-167 ! ONLY FOR STBL, yet
          allocate(varlist(ndata),dummy(nx,ny,1,ndata))

          dummy(1:nx,1:ny,1,1:ndata)=avg_s(1:nx,1:ny,168:nstat)

          do n=1,ndata
             write(varlist(n)%name,'(A3,I0)') 'var',n+167
             varlist(n)%data => dummy(:,:,:,n)
          enddo

          if (iproc.eq.0) write(*,*) 'Writing stats3... '// stats3file
          call write_tec(trim(stats3file),filetype,tstar,plane_stats%tectype )

          deallocate(varlist,dummy)
       endif
    
    case (READ)

       ! First slot of statistics
       ! ========================

       ! check file existence
       call mpicheckfile(trim(dirDATA)//trim(stats1file))
       ndata=23
       allocate(varlist(ndata),dummy(nx1p:nx2p,ny1p:ny2p,nz1p:nz2p,ndata))
       dummy=0.0_wp

       do n=1,ndata
          varlist(n)%data => dummy(nx1p:nx2p,ny1p:ny2p,nz1p:nz2p,n)
       enddo

       if (iproc.eq.0) write(*,*) 'Reading stats1... '// stats1file
       call read_tec(trim(dirDATA)//trim(stats1file),plane_stats%tectype)
 
       ! ! If on Big-Endian machine (Turing), swap bytes to write in Little-Endian
       ! ! if (ichar(transfer(1,'a')) == 0) then
       !    ! Taille du type de base MPI_DOUBLE_PRECISION
       !    call MPI_TYPE_SIZE(MPI_DOUBLE_PRECISION, nbytes_dbl, ierror)
       !    do n=1,ndata
       !       call conv( dummy(:,:,:,n), nbytes_dbl, size(dummy(:,:,:,n)) )
       !    enddo
       ! ! endif

       avg_t(1:nx,1:ny,1:ndata)=dummy(1:nx,1:ny,1,1:ndata)

       deallocate(varlist,dummy)
       
       ! Second slot of statistics
       ! =========================
       ! check file existence
       call mpicheckfile(trim(dirDATA)//trim(stats2file))
       ndata=n_stat-23
       allocate(varlist(ndata),dummy(nx1p:nx2p,ny1p:ny2p,nz1p:nz2p,ndata))
       dummy=0.0_wp

       do n=1,ndata
          varlist(n)%data => dummy(:,:,:,n)
       enddo

       if (iproc.eq.0) write(*,*) 'Reading stats2... '// stats2file
       call read_tec(trim(dirDATA)//trim(stats2file),plane_stats%tectype)

       avg_t(1:nx,1:ny,24:n_stat) = dummy(1:nx,1:ny,1,1:ndata)

       deallocate(varlist,dummy)
       
       if (is_budgetTflux) then
          ! Third slot of statistics
          ! =========================
          ! check file existence
          call mpicheckfile(trim(dirDATA)//trim(stats2file))
          ndata=nstat-167 ! ONLY FOR STBL, yet
          allocate(varlist(ndata),dummy(nx1p:nx2p,ny1p:ny2p,nz1p:nz2p,ndata))
          dummy=0.0_wp

          do n=1,ndata
             varlist(n)%data => dummy(:,:,:,n)
          enddo

          if (iproc.eq.0) write(*,*) 'Reading stats3... '// stats3file
          call read_tec(trim(dirDATA)//trim(stats3file),plane_stats%tectype)

          avg_t(1:nx,1:ny,168:nstat) = dummy(1:nx,1:ny,1,1:ndata)

          deallocate(varlist,dummy)
       endif
       
       ! Communication of avg_t
       ! ======================
       call MPI_BCAST(avg_t,nx*ny*nstat,MPI_DOUBLE_PRECISION,0,COMMXY,info)

    end select

    call MPI_BARRIER(COMM_global,info)

  end subroutine read_write_stats_xy

  !==============================================================================================
  subroutine read_write_stats_chan(operation)
  !==============================================================================================
    !> author: Luca Sciacovelli
    !> date: April 2018
    !> read/write stats data for channel flow case
    !==============================================================================================
    use mod_io ! <- for WRITE,READ
    !use mod_mpi      ! <- for BCAST [included in mod_io]
    !use mod_flow     ! <- for avg_tg,avg_t [included in mod_io]
    !use mod_time     ! <- for ntotal [included in mod_io]
    implicit none
    ! -------------------------------------------------------------------------------------------
    ! Input/Output arguments
    integer, intent(in) :: operation
    ! -------------------------------------------------------------------------------------------
    ! Local variables
    integer :: i,j
    real(wp) :: bid
    ! -------------------------------------------------------------------------------------------

    ! Only if stats are computed (iteration counter greater than ndeb)
    ! ================================================================
    if (ntotal.lt.ndeb) return

    select case (operation)

    case (WRITE)

       ! Global space- and time-averaged quantitites
       ! ===========================================
       avg_tg=0.0_wp
       allocate(yg(ngy))
       do j=1,ny
          avg_tg(1,j+coord(2)*ny,:)=avg_t(1,j,:)
          yg(j+coord(2)*ny)=y(j)
       enddo

       call MPI_ALLREDUCE(MPI_IN_PLACE,yg,ngy,MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       yg=yg/dble(ndomx*ndomz)

       call MPI_ALLREDUCE(MPI_IN_PLACE,avg_tg,size(avg_tg),MPI_DOUBLE_PRECISION,MPI_SUM,COMM_global,info)
       avg_tg=avg_tg/dble(ndomx*ndomz)

       ! Write stats quantitites [on proc 0]
       ! =======================
       if (iproc.eq.0) then
          open(123,file='stats.dat',form='formatted',status='replace')
          do j=1,ngy
             write(123,'(181(1pE19.12,1X))') yg(j)/hc, (avg_tg(1,j,i),i=1,nstat)
          enddo
          close(123)
       endif

    case (READ)

       ! Initialize global space- and time-averaged quantitites
       ! ======================================================
       avg_tg=0.0_wp
       
       ! Read stats quantitites [on proc 0]
       ! ======================
       ! /!\ for channel flow 181 stats [correct if necessary]
       if (iproc.eq.0) then
          open(123,file='stats.dat',form='formatted',status='old')
          do j=1,ngy
             read(123,'(181(1pE19.12,1X))') bid, (avg_tg(1,j,i),i=1,nstat)
          enddo
          close(123)
       endif

       ! Local space- and time-averaged quantitites
       ! ==========================================
       call MPI_BCAST(avg_tg,size(avg_tg),MPI_DOUBLE_PRECISION,0,COMM_global,info)
       avg_t=0.0_wp
       do j=1,ny
          avg_t(1,j,:) = avg_tg(1,j+coord(2)*ny,:)
       enddo

    end select

    call MPI_BARRIER(COMM_global,info)

  end subroutine read_write_stats_chan

end module mod_io_stats
