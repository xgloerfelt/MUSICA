!===============================================================================
module mod_primitives
!===============================================================================
  !> author: XG
  !> date: January 2024
  !> Module with routines to compute primitives variables from conservative ones
  !> [Nota: vectorization directive "!dir$ simd" commented]
!=============================================================================== 
  use mod_flow  ! for: primitives & conservative variables
  use mod_fluid ! for: fluid constants
  implicit none
  !-----------------------------------------------------------------------------
  !-----------------------------------------------------------------------------

  interface
     !===============================================================================
     ! PFG EoS (perfect gas eq.)
     !===============================================================================
     module subroutine primitives_pfg
     end subroutine primitives_pfg
     !===============================================================================
     module subroutine primitives_visc_pfg
     end subroutine primitives_visc_pfg
     !===============================================================================
  end interface

end module mod_primitives
