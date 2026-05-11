!================================================================================
module mod_bc_periodicity
!================================================================================
  !> Module to manage periodicity Boundary Conditions
!================================================================================
  use mod_flow ! for: flow variables
  use mod_mpi  ! for: coord
  implicit none
  !------------------------------------------------------------------------------
  ! boolean indicator for periodicity
  logical :: is_periodic(6) ! periodic BC
  ! direction where periodicity is applied
  integer :: period_dir(6)
  ! translation vector for planar periodicity
  real(wp) :: Lxp,Lyp,Lzp
  ! angle for angular periodicity
  real(wp) :: theta_period
  ! sin/cos of periodicity angle
  real(wp) :: costp,sintp(6)
  !------------------------------------------------------------------------------

  interface
     !==============================================================================
     ! Initializations
     !==============================================================================
     module subroutine init_periodicity
     end subroutine init_periodicity
     !==============================================================================
  end interface

end module mod_bc_periodicity
