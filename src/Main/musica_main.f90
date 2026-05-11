!===============================================================
! Programme
! AUTHOR : Xavier Gloerfelt
!          Laboratoire DynFluid - Arts et Metiers
!===============================================================
program MUSICAA
  use mod_mpi
  use mod_block ! <- nbloc for field ?
  use mod_flow
  use mod_eos
  use mod_constant
  use mod_comm
  use mod_time
  use mod_interface
  use mod_io
  use mod_io_snapshots
  use mod_tecplot
  use mod_tranprop
  use mod_filtering
  use mod_coeff_deriv
  use mod_init_flow ! <- for is_pulse, x_pulse TO BE CHANGED
  use mod_routines  ! <- for is_src            TO BE CHANGED
  use warnstop
  use mod_mpi_types_two_sided
  implicit none
  ! ---------------------------------------------------------------------------
  integer :: ndim ! <- was in mod_grid but used only for init_io
  ! ---------------------------------------------------------------------------

  ! First initialisations
  ! =====================
  ! MPI initialisation
  call init_mpi
  ! initialize CPU time counters
  call init_time
  ! print welcome message
  if (iproc.eq.0) call welcome

  ! Read of parameter files
  !========================
  call read_param('param.ini')
  if (idepart==FROM_INTERP) dirOLD=dirDATA
  if (idepart.ne.POST_PROCESSING) dirDATA='./'
  call read_param_blocks(trim(dirDATA)//'param_blocks.ini',is_IOtec_read)

  ! Grid pre-processing UNPLUGGED
  ! ===================

  ! Post-processing
  ! ===============
  if (idepart==POST_PROCESSING) call mpistop('Postprocessing unplugged', 0)

  ! Init equation of state & transport properties
  ! =============================================
  call init_eos
  call init_viscosity

  ! MPI partitioning: set dimensions
  ! ================
  call mpi_set_dim
  call MPI_BARRIER(COMM_global,info)
  
  ! Setup of reference quantities
  ! =============================
  if (CHIT.or.CHAN.or.PHILL.or.STBL.or.CYL.or.SHIT.or.TURB.or.SRC.or.LE.or.TE) call setupref

  ! MPI partitioning: intrablock communicator
  ! ================
  call mpi_intrablock

  ! is_init_2D3D must be determined for grid_define
  if (idepart.eq.FROM_FILE) call read_write_info(READ_DEB)

  ! Define grid
  ! ===========
  call grid_define

  ! MPI partitioning: connectivity
  ! ================
  call mpi_connect
  call MPI_BARRIER(COMM_global,info)

  ! Scaling (and non-dimensionalization) of grid
  ! ============================================
  if (.not.is_grid_old) call grid_extend

  ! Definition of MPI types for communications
  ! ==========================================
  call mpi_types_comm(ngh,'r')
  call mpi_types_comm(ngh_v,'v')

  call MPI_BARRIER(COMM_global,info)

  ! Define boundary conditions
  ! ==========================
  call bc_define
  
  ! Define MPI index bounds
  ! =======================
  call mpi_index_bounds

  ! Initializations of scheme coefficients
  ! ======================================
  ! Finite-differences coefficients
  ! -------------------------------
  call init_coeff_deriv(stencil,is_DRP)

  ! Extrapolation coefficients for bc_wall in cartesian
  ! ---------------------------------------------------
  call init_coeff_wall_cart

  ! Runge-Kutta coefficients
  ! ------------------------
  call init_RK

  ! Init IO
  ! =======
  allocate(field(nbloc))
  field(nob(iproc))%MPI_COMM = COMM_intrablock
  ndim=3 ! not useful in modules !!!!!!!!!!!!!
  call mod_io_init(ngx,ngy,ngz,nx,ny,nz,nx,ny,nz,ngh,ndim,coord &
       ,is_IOtec_read,is_IOtec_write,field(nob(iproc)))
  if (iproc.eq.0) print *,"Freq. vol., plane, lines & points:",freq_volume,freq_plane,freq_line,freq_point
  call init_io_snapshots
  
  ! Mesh construction
  ! =================
  call grid_finalize

  if ((STBL.or.SHIT).and.(.not.is_curv).and.(nbloc.eq.1)) tscale = abs(xmax-xmin)/u_ref

  ! Setup of reference quantities
  ! =============================
  if (.not.(CHIT.or.CHAN.or.PHILL.or.CYL.or.TURB)) call setupref
  
  ! Assignment of procedure pointers
  ! ================================
  call assign_procedures

  ! Allocation of flow arrays
  ! =========================
  call alloc_tab

  call MPI_BARRIER(COMM_global,info)

  ! Call solver routines
  ! ====================
  call solver

  ! Closing sequence
  ! ================
  if (iproc.eq.0) write(*,*) 'End of computation..'

  t_end = MPI_WTIME()
  call MPI_BARRIER(COMM_global, info)
  if (iproc.eq.0) write(*,'(A,i4,A,g0)') 'proc', iproc, ' t_end-t_start ', t_end-t_start

  call lib_tab
  call MPI_COMM_FREE(COMM_global, info)

  call mpistop('', 0)

end program MUSICAA
