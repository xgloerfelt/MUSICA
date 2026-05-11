!===============================================================================
subroutine solver
!===============================================================================
  !> call solver
!===============================================================================
  use mod_time
  use mod_eos
  use mod_init_flow
  use mod_forcing_bulk
  use mod_sponge
  use mod_interface
  use mod_bc_apply
  use mod_bc_inlet_outlet
  use mod_io
  use mod_io_restart_BCref
  use mod_io_snapshots
  use mod_io_stats
  use mod_utils
  use mod_filtering
  use mod_init_2D_3D
  use mod_comm ! for communication_2d_edges not yet proc pointer
  use mod_rfm ! for init_vel_rfm
  implicit none
  ! ----------------------------------------------------------------------------
  logical :: iexist
  integer :: isn
  real(wp) :: Tround
  character(:), allocatable :: snapshotfile
  ! check if restartC file exists
  logical :: Rfile_exists
  ! ----------------------------------------------------------------------------
  integer :: j,k
  
  select case (idepart)

  case (FROM_SCRATCH)
     
     if (iproc.eq.0) then
        inquire( file='time.ini', exist=iexist )
        if (iexist) then
           call system('mv time.ini time_bak.ini')
        endif
     endif
     ntotal=0
     ntotal_old=0
     time=0.0_wp
     tstar=0.0_wp
     
     call init_flow
     call stats_init
     if (is_adim) call adim_init

  case (FROM_FILE)
     
     call init_thermo
     call init_addBL

     if (trim(filestamp).eq.'0000_0000') then
        binfile= 'restart_bl'//trim(numchar(nob(iproc)))//filext_read
        TDfile = 'restartTD.bin'
     else
        binfile= 'restart'//filestamp//'_bl'//trim(numchar(nob(iproc)))//filext_read
        TDfile = 'restartTD'//filestamp//'.bin'
     endif

     call read_write_info(READ)

     if (is_init_2D3D) then
        call extrude_2D_field
        if (is_IOtec_write) then
           if (iproc.eq.iproc_leader(nob(iproc))) then
              call system('rm -f ./grid_bl'//trim(numchar(nob(iproc)))//'.plt')
           endif
        endif
     else
        call read_write_volume(binfile,TDfile,READ)
     endif
     
     ! Read stats quantities if ntotal> ndeb
     ! =====================================
     if (CHAN) then
        call read_write_stats_chan(READ)
     elseif (SRC.or.STBL.or.TURB) then
        call read_write_stats_xy(READ,nob(iproc))
     endif

     ! Init stats.dat (HIT stats or forces) TO BE CHANGED
     ! ====================================
     if (CHIT.or.CYL.or.ACT.or.TURB) call stats_init

  case (FROM_INTERP)
     call mpistop('Interpolation mode unplugged', 0)
  case (POST_PROCESSING)
     call mpistop('Postprocessing mode unplugged', 0)
  case default
     call mpistop('error in depart choice!', 0)
  end select

  call MPI_BARRIER(COMM_global,info)

  ! Initialization BC reference values
  ! ==================================
  if (is_BC_ref) call init_BC_ref

  call MPI_BARRIER(COMM_global,info)

  ! Initialization Random Fourier Modes
  ! ===================================
  if (is_RFM) call init_RFM

  ! Fill ghost cells
  ! ================
  call communication_(rho,rhou,rhov,rhow,rhoe)
  call MPI_BARRIER(COMM_global,info)

  ! Compute primitives variables (with ghost cells)
  ! ============================
  call primitives_visc
  
  ! Init Tam & Dong's BC
  ! ====================
  if (is_inlet_outlet) call init_bc_inlet_outlet
  
  ! Init conservative variables arrays
  ! ==================================
  rho_n  = rho
  rhou_n = rhou
  rhov_n = rhov
  rhow_n = rhow
  rhoe_n = rhoe
  
  ! Time step computation (old value read in info.ini)
  ! =====================
  if ((ntotal<ndeb).and.(CFL>0)) then
     call timestep_new
  else
     if ((is_dtlocal).and.(.not.allocated(dt_local))) allocate(dt_local(nx,ny,nz))
  endif

  ! Check max CFL
  ! =============
  call check_max_cfl

  ! Write initial field OR NOT (TO BE CHANGED)
  ! ===================
  if (idepart.eq.FROM_SCRATCH) then
     call read_write_info(WRITE)
  endif
    
  ! Initializations for forcing mass flow rate
  ! ==========================================
  if (is_forcing_bulk) call init_forcing_bulk
    
  ! Initializations of numerical dissipation coefficients
  ! =====================================================
  if (is_dissip_in_increments) then
     call mpistop('dissip_in_increments unplugged !', 0)
  else
     if (is_shock) then ! Artificial viscosity (DNC-Jameson)
        if (is_SF) then ! Selective filtering
           call init_filter_shock(dissip_coeff,dissip_shock)
        else ! Artificial viscosity (DNC)
           call mpistop('Artificial viscosity unplugged !', 0)
        endif
     else  
        if (is_SF) then ! Selective filtering
           call init_filtering(stencil,is_DRP,dissip_coeff)
        else ! Artificial viscosity (DNC)
           call mpistop('Artificial viscosity unplugged !', 0)
        endif
     endif
  endif

  ! Initializations for sponge zones
  ! ================================
  call init_sponge

  ! Initializations for suction and blowing
  ! =======================================
  !!!if (STBL.and.is_forc_sb) call init_forcing

  ! Info TO BE CHANGED
  ! ====
  if (CHAN.or.PHILL) then
     if (iproc.eq.0) write(*,*) 'Iterations/Turn :', (xmax-xmin)/u_ref/deltat

  elseif (TGV) then
     ndeb = max(nmax/200, 1)
     if (iproc.eq.0) write(*,*) 'TOTAL ITERATIONS:', nmax
     
  elseif (STBL.or.SRC.or.CAV.or.ACT.or.SHIT.or.LE.or.TE) then
     if (iproc.eq.0) write(*,*) 'TOTAL ITERATIONS:', nmax
     if (iproc.eq.0) write(*,*) 'Iterations/Turn :', (xmax-xmin)/c_ref/deltat
     
  elseif ((CYL).or.(TURB)) then
     if (iproc.eq.0) write(*,*) 'TOTAL ITERATIONS:', nmax
     if (u_ref.ne.0.0_wp) then
        if (iproc.eq.0) write(*,*) 'Iterations/Turn :', 2.0_wp*(xmax-xmin)/u_ref/deltat
     endif
  else
     call mpistop('Timestep not implemented for this flowtype!!', 0)
  endif

   is_RANS=.false.

  ! ---------------------------------------------------------------------------
  call MPI_BARRIER(COMM_global,info)
  if (iproc==0) print *,'Init ok. Starting Time Loop..'

  ! Snapshots of the field without any iteration
  if (nmax.eq.0) then
     do isn=1,nsnapshots
        call write_snapshot(isn)
     enddo
  endif

  ! ===========================================================================
  ! ===========================================================================
  !                             MAIN LOOP
  ! ===========================================================================
  ! ===========================================================================
  looptime: do ntime=1, nmax

     ! recompute timestep if is_dtvar
     ! ------------------------------
     if (is_dtvar) call timestep
     if (is_dtlocal) call local_timestep

     ! start measure of elapsed CPU time
     ! ---------------------------------
     time_before=MPI_WTIME()

     ! wait for RANS to kick in
     ! ------------------------
     if (ntotal.ge.ndeb_RANS) is_RANS=.true.

     ! increment iteration counter
     ! ---------------------------
     ntotal=ntotal+1

     ! call time integration
     ! ---------------------
     if (ntime==1) call start_runge_kutta ! start first RK step
     call runge_kutta

     ! increment physical and nondimensional time
     ! -------------------------------------------
     time  = time + deltat
     tstar = time/tscale

     ! check forcing
     ! -------------
     if ((is_forcing_bulk).and.(.not.(is_2d))) then
        ! if (mod(ntime,nprint).eq.0) call check_forcing
        if (mod(ntime,10).eq.0) call check_forcing
     endif

     ! handle outputs
     ! --------------
     printstep = .false.
     if (mod(ntotal,freq_stats).eq.0) printstep(1)=.true.
     if (mod(ntotal,freq_plane).eq.0) printstep(2)=.true.
     if (mod(ntotal,freq_field).eq.0) printstep(3)=.true.

     if (printstep(1)) call stats
     if (is_curv.and.CYL.and.printstep(1)) call compute_cl_cd

     ! Writting, according to the frequency, of snapshot outputs
     call calcfilestamp(tstar,filestamp)
     do isn=1,nsnapshots
        if (mod(ntime,snapshots(isn)%freq).eq.0) call write_snapshot(isn)
     enddo

     if (printstep(3)) then
        if (CHAN) then
           call read_write_stats_chan(WRITE)
        elseif (SRC.or.STBL.or.TURB) then
           call read_write_stats_xy(WRITE,nob(iproc))
        endif
        call calcfilestamp(tstar,filestamp)
        binfile = 'restart'//filestamp//'_bl'//trim(numchar(nob(iproc)))//filext_write
        TDfile = 'restartTD'//filestamp//'.bin'
        call read_write_info(WRITE)
        call read_write_volume(binfile,TDfile,WRITE)
     endif
     ! end measure of elapsed CPU time
     ! ---------------------------------
     time_after = MPI_WTIME()
     
     cputime = time_after - time_before
     cputot = cputot + cputime
     cpurun = cpurun + cputime

     ! write informations at screen
     ! ----------------------------
     if (mod(ntime,nprint).eq.0) then
        call calcfilestamp( tstar, filestamp )
        if (iproc.eq.0) then
           !print *, ntotal_old,nmax,ntotal,timemax,tstar,dtstar
           write(*,'(a)') repeat('=',80)
           write(*,'(1x,a,3(i0, a),10x,a,f15.5)') 'Iteration: ', ntime,   &
                ' ( ', ntotal, '/', ntotal_old + nmax, ' )' &
                , 'Tstar:', tstar
           write(*,20) cputime, int(cpurun), nproc*cputot/3600.0_wp
        endif
     endif
20   format(10x,'CPU time/step:',f12.5,' s, Run time: ',i0,' s, Total CPU:',f10.3,' h')

     ! handle exit conditions
     ! ----------------------
     ! ~> maximum simulation time reached
     if (tstar.gt.timemax) then
        if (iproc.eq.0) write(*,*) 'Max Tstar reached = ', timemax
        exit looptime
     endif
     ! ~> maximum computational time reached
     if (cpurun.gt.cpumax) then
        if (iproc.eq.0) write(*,*) 'Max cpu time reached = ', cpumax
        exit looptime
     endif
     ! ~> exit on external input
     if (mod(ntime,1000).eq.0) then
        if (iproc.eq.0) call MPI_FILE_DELETE('./stop', MPI_INFO_NULL, icheck)
        call MPI_BCAST(icheck,1,MPI_INTEGER,0,COMM_global,info)
        if (icheck.eq.0) then
           if (iproc.eq.0) write(*,*) 'Stop file found. Exiting timeloop..'
           call MPI_BARRIER(COMM_global,info)
           exit looptime
        endif
     endif

  enddo looptime
  ! ===========================================================================
  ! ===========================================================================

  if (iproc.eq.0) write(*,*) 'End of Time Loop'

  ! write output files at last step only if not printstep=.true.
  ! ------------------------------------------------------------
  if (.not.printstep(1)) call stats

  if (.not.printstep(3)) then
     if (CHAN) then
        call read_write_stats_chan(WRITE)
     elseif (SRC.or.STBL.or.TURB) then
        call read_write_stats_xy(WRITE,nob(iproc))
     endif

     call calcfilestamp(tstar,filestamp)
     call read_write_info(WRITE)
     call read_write_volume('restart_bl'//trim(numchar(nob(iproc)))//filext_write, &
                            'restartTD.bin',WRITE)
  else
     if (iproc.eq.iproc_leader(nob(iproc))) then
        call system('mv '//binfile//'  restart_bl'//trim(numchar(nob(iproc)))//filext_write)
        call system('mv '//TDfile//'  restartTD.bin')
     endif
  endif

  ! Finalize header and add header to binary file for Tecplot
  ! ---------------------------------------------------------
  if (is_IOtec_write) then
     do isn=1,nsnapshots
        if (iproc.eq.iproc_leader(nob(iproc))) then
           snapshotfile=trim(snapshots(isn)%type_name)// &
                        '_'//snapshots(isn)%tectype%zonename(6:8)// &
                        '_bl'//trim(numchar(nob(iproc)))
           inquire(file=trim(snapshotfile)//'.hdr',exist=iexist)
           if (iexist) then
              call system('cat '//trim(snapshotfile)//'.hdr '//trim(snapshotfile)// &
                          '.dtb >> '//trim(snapshotfile)//'.plt')
              call system('rm -f '//trim(snapshotfile)//'.dtb')
              call system('rm -f '//trim(snapshotfile)//'.hdr')
           endif
        endif
     enddo
  endif

  if ((is_BC_ref).and.(is_BCref_init)) call write_restart_BCref('restart_BCref.bin')
  
end subroutine solver
