!=================================================================================
module mod_RFM
!=================================================================================
  !> author: AB & XG
  !> date: February, November 2024
  !> Generation of Random Fourier Modes (RFM) for injection of:
  !>   I - Synthetic freestream turbulence
  !>   II- Turbulent boundary layers
  !> Restricted to BC imin
!=================================================================================
  use mod_block ! nbloc, bl structure
  use mod_init_flow ! to know about TBL properties
  implicit none
  !-------------------------------------------------------------------------------
  ! Parameters to define RFM modes
  ! ----------------------------
  integer :: Nmode            ! number of RFM modes
  real(wp) :: xkmin,xkmax     ! min, max wavenumbers for turbulence spectrum
  real(wp) :: xkkol           ! wavenumbers associated to Kolmogorov's length
  real(wp) :: Lf_int,Lf_TBL   ! Integral length scale [for von Karman spectrum]
  character(3) :: kdist       ! wavenumber distribution
  real(wp) :: Tu_RFM,ampl_RFM ! amplitude of RFM modes in FST (ampl_RFM is dimensional)
  real(wp) :: ampl_TBL        ! amplitude of RFM modes in TBL
  character(1) :: time_turb   ! turbulence time evolution
  real(wp) :: u_m,v_m,w_m     ! mean flow convection
  real(wp) :: u_m_TBL,v_m_TBL,w_m_TBL ! mean flow convection for RFM injected in TBL
  real(wp) :: um_i_TBL,vm_i_TBL,wm_i_TBL ! mean flow convection for RFM injected in TBL
  real(wp) :: um_o_TBL,vm_o_TBL,wm_o_TBL ! mean flow convection for RFM injected in TBL (inner layer)
  real(wp), dimension(:), allocatable :: uc_TBL ! mean flow convection for RFM injected in TBL (outer layer)
  logical :: is_init_modes,is_xkm_given
  logical :: perio_RFM(3),twolayer_RFM
  real(wp) :: h_layer
  real(wp), dimension(:), allocatable :: bf
  ! parameters to define turbulence anisotropy
  character(1) :: anisotropy
  character(3) :: base_FST
  real(wp) :: Re_prof_FST
  ! array to store rms for 'weighting' mode ('W') / correction mode amplitude
  real(wp), dimension(:), allocatable :: u_rms,v_rms,w_rms
  real(wp), dimension(:), allocatable :: fc1,fc2,fc3
  ! check convergence of rms profiles
  logical :: is_check_conv=.false.
  ! velocity field initialization
  logical :: is_field
  ! RFM modes
  real(wp), dimension(:), allocatable :: omn ! turbulence angular frequency
  real(wp), dimension(:), allocatable :: psi ! mode phase
  real(wp), dimension(:), allocatable :: xk1,xk2,xk3 ! unitary wavenumber components
  real(wp), dimension(:), allocatable :: xi1,xi2,xi3 ! auxiliary unitary vector 
  real(wp), dimension(:), allocatable :: sigma1,sigma2,sigma3 ! mode directions
  real(wp), dimension(:), allocatable :: xkn,dxkn ! wavenumber discretization
  real(wp), dimension(:), allocatable :: vkm,utilde,qtilde ! spectrum & amplitude
  ! anisotropic field
  real(wp), dimension(:,:), allocatable :: xk1s,xk2s,xk3s ! scaled wavenumber components
  real(wp), dimension(:,:), allocatable :: sigma1s,sigma2s,sigma3s ! scaled mode directions
  real(wp), dimension(:,:), allocatable :: utildes ! mode amplitude with Lf(y)
  real(wp), dimension(:,:), allocatable :: dutilde ! derivative of mode amplitude with Lf(y) 
  real(wp), dimension(:,:), allocatable :: wr   ! eigenvalues
  real(wp), dimension(:,:,:), allocatable :: vr ! right eigenvectors
  integer :: opt_chol ! options for Cholesky method
  real(wp), dimension(:,:,:), allocatable :: Lij,Li,Lo  ! Cholesky decomposition
  real(wp), dimension(:), allocatable :: dL11,dL21,dL22 ! y-derivatives of Cholesky factors
  real(wp), dimension(:), allocatable :: dL31,dL32,dL33 ! y-derivatives of Cholesky factors
  !-------------------------------------------------------------------------------
  ! Structure type for TBL parameters
  ! ---------------------------------
  type TBL_type
     ! TBL properties
     !logical :: is_TBL  ! TBL(4)%is_TBL
     !integer :: iproc_leader
     !integer :: COMM
     ! TBL variables
     !integer :: Nmode ! number of TBL modes ! TBL(4)%Nmode
     !real(wp) :: um,vm,wm ! mean flow convection
     real(wp), dimension(:), allocatable :: psi ! mode phase
     real(wp), dimension(:), allocatable :: omn ! turb. evolution frequency
     real(wp), dimension(:), allocatable :: xk1,xk2,xk3 ! wavenumber components
     real(wp), dimension(:,:), allocatable :: k1,k2,k3 ! scaled wavenumber components
     real(wp), dimension(:,:), allocatable :: sig1,sig2,sig3 ! scaled mode directions
     real(wp), dimension(:,:,:), allocatable :: vr ! right eigenvectors (if anisotropic)
     ! inner layer
     real(wp), dimension(:), allocatable :: xk1i,xk2i,xk3i ! wavenumber components
     real(wp), dimension(:,:), allocatable :: k1i,k2i,k3i !  wavenumber components
     real(wp), dimension(:,:), allocatable :: sig1i,sig2i,sig3i ! mode directions
     ! outer layer
     real(wp), dimension(:), allocatable :: xk1o,xk2o,xk3o ! wavenumber components
     real(wp), dimension(:,:), allocatable :: k1o,k2o,k3o ! wavenumber components
     real(wp), dimension(:,:), allocatable :: sig1o,sig2o,sig3o ! mode directions
  end type TBL_type
  ! Structure for TBL parameters
  type(TBL_type), dimension(:), allocatable :: TBL
  !-------------------------------------------------------------------------------
  ! Damping if inlet injection zone restricted
  integer :: ndy_RFM,nfy_RFM ! global indices to specify the zone where to inject RFM
  logical :: is_damping
  real(wp), dimension(2) :: h_damp
  real(wp), dimension(:), allocatable :: damping_coeff
  real(wp), dimension(:,:), allocatable :: damping_coeff3
  !-------------------------------------------------------------------------------
  ! MPI variables for RFM initializations
  integer :: COMM_RFM ! sub-communicator for initialization
  integer :: iproc_leader_RFM ! proc leader (for display/writing)
  logical, dimension(:), allocatable :: is_RFM_blocks ! list of blocks using RFM (for writing)  
  !-------------------------------------------------------------------------------
  ! writing of inlet planes
  integer, dimension(:), allocatable :: inlet_ip
  integer :: nob_inp
  !-------------------------------------------------------------------------------

  interface
     !===============================================================================
     ! initialization routines
     !===============================================================================
     module subroutine init_RFM
     end subroutine init_RFM
     !===============================================================================
     module subroutine init_RFM_TBL(nr)
       integer :: nr
     end subroutine init_RFM_TBL
     !===============================================================================
     module subroutine init_RFM_FST
     end subroutine init_RFM_FST
     !===============================================================================
     module subroutine display_RFM_summary
     end subroutine display_RFM_summary
     !===============================================================================
     module subroutine read_param_RFM
     end subroutine read_param_RFM
     !===============================================================================
     module subroutine RFM_mpi
     end subroutine RFM_mpi
     !===============================================================================
     ! routines to initialize RFM modes
     !===============================================================================
     module subroutine RFM_compute_modes(ampl,Lf,ind)
       real(wp), intent(in) :: ampl,Lf
       integer, intent(in) :: ind
     end subroutine RFM_compute_modes
     !===============================================================================
     module subroutine make_RFM_periodic_z
     end subroutine make_RFM_periodic_z
     !===============================================================================
     module subroutine make_RFM_periodic_y
     end subroutine make_RFM_periodic_y
     !==============================================================================
     module subroutine make_RFM_periodic_xz
     end subroutine make_RFM_periodic_xz
     !==============================================================================
     module subroutine make_RFM_periodic_yz
     end subroutine make_RFM_periodic_yz
     !===============================================================================
     module subroutine RFM_correct_ampl(nr,ampl)
       integer, intent(in) :: nr
       real(wp), intent(in) :: ampl
     end subroutine RFM_correct_ampl
     !===============================================================================
     module subroutine RFM_convection_vel
     end subroutine RFM_convection_vel
     !===============================================================================
     module subroutine RFM_damping_function
     end subroutine RFM_damping_function
     !===============================================================================
     ! routines to apply anisotropy on RFM modes
     !===============================================================================
     module subroutine RFM_apply_anisotropy(Ladim,base,Re_prof,ampl,Lf,nr)
       integer, intent(in) :: nr
       real(wp), intent(in) :: Ladim,Re_prof,ampl,Lf
       character(3), intent(in) :: base    
     end subroutine RFM_apply_anisotropy
     !===============================================================================
     ! routines to enter RFM modes in inlet plane(s)
     !===============================================================================
     ! -> for Tam & Dong's boundary conditions
     !===============================================================================
     module subroutine disturb_inlet_RFM_TamDong_imin(vg,ut_in,vt_in,wt_in)
       real(wp), dimension(ngh,ny,nz), intent(in) :: vg
       real(wp), dimension(ngh,ny,nz), intent(out) :: ut_in,vt_in,wt_in
     end subroutine disturb_inlet_RFM_TamDong_imin
     !===============================================================================
     module subroutine disturb_inlet_RFM_TamDong_imin_jmin(vg,ut_in,vt_in,wt_in)
       real(wp), dimension(ngh,ngh,nz), intent(in) :: vg
       real(wp), dimension(ngh,ngh,nz), intent(out) :: ut_in,vt_in,wt_in
     end subroutine disturb_inlet_RFM_TamDong_imin_jmin
     !===============================================================================
     module subroutine disturb_inlet_RFM_TamDong_imin_jmax(vg,ut_in,vt_in,wt_in)
       real(wp), dimension(ngh,ngh,nz), intent(in) :: vg
       real(wp), dimension(ngh,ngh,nz), intent(out) :: ut_in,vt_in,wt_in
     end subroutine disturb_inlet_RFM_TamDong_imin_jmax
     !===============================================================================
     module subroutine disturb_inlet_RFM_TamDong1pt_imin(vg,ut_in,vt_in,wt_in)
       real(wp), dimension(ny,nz), intent(in) :: vg
       real(wp), dimension(ny,nz), intent(out) :: ut_in,vt_in,wt_in
     end subroutine disturb_inlet_RFM_TamDong1pt_imin
     !===============================================================================
     ! -> for characteristics & Riemann (turbomachinery)
     !===============================================================================
     module subroutine disturb_inlet_RFM_charac(ut_in,vt_in,wt_in)
       real(wp), dimension(ny,nz), intent(out) :: ut_in,vt_in,wt_in
     end subroutine disturb_inlet_RFM_charac
     !===============================================================================
     module subroutine disturb_inlet_RFM_charac2(u_in,v_in,w_in)
       real(wp), dimension(ny,nz), intent(out) :: u_in,v_in,w_in
     end subroutine disturb_inlet_RFM_charac2
     !===============================================================================
     module subroutine disturb_inlet_RFM_turb(u_in,v_in,w_in)
       real(wp), dimension(ny,nz), intent(out) :: u_in,v_in,w_in
     end subroutine disturb_inlet_RFM_turb
     !===============================================================================
     ! initialization of field with RFM modes
     !===============================================================================
     module subroutine init_vel_RFM
     end subroutine init_vel_RFM
     !===============================================================================
     ! compute RFM modes for check
     !===============================================================================
     module subroutine compute_RFM_check
     end subroutine compute_RFM_check
     !===============================================================================
     module subroutine write_RFM_rms(varms,ind)
       integer, intent(in) :: ind
       real(wp), dimension(ny) :: varms
     end subroutine write_RFM_rms
     !===============================================================================
     module subroutine write_varg(tab)
       real(wp), dimension(ny,nz), intent(in) :: tab  
     end subroutine write_varg
     !===============================================================================
     module subroutine init_RFM_planes
     end subroutine init_RFM_planes
     !===============================================================================
  end interface

end module mod_RFM
