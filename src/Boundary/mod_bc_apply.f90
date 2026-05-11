!=================================================================================
module mod_bc_apply
!=================================================================================
  !> Module to apply Boundary Conditions
!=================================================================================
  implicit none
  !-------------------------------------------------------------------------------
  !-------------------------------------------------------------------------------

contains

  !===============================================================================
  subroutine bc_non_reflecting ! TO BE CHANGED -> bc_apply (except wall)
    !!    --> call bc_imin, .... with mod_interface ??
    !!    --> pb with corner and edges -> voidp ?? not used for bc_1pt ??
  !===============================================================================
    !> author: XG
    !> date: March 2021
    !> Apply Non Reflecting Boundary Conditions
  !===============================================================================
    use mod_interface
    use mod_charac
    use mod_bc_inlet_outlet
    implicit none
    ! ---------------------------------------------------------------------------
    ! ---------------------------------------------------------------------------

    if (is_TamDong3D) then
       ! 3-D Tam & Dong's Non Reflecting Boundary Conditions
       ! ===================================================
       call mpistop('BCs Tam & Dong unplugged',1)          
    else       
       ! 2-D Tam & Dong's Non Reflecting Boundary Conditions
       ! ===================================================
       if ((BC_face(1,1)%sort==-1).or.(BC_face(1,1)%sort==-11).or.(BC_face(1,1)%sort==-2)) &          
            call mpistop('BCs Tam & Dong unplugged',1)
       if ((BC_face(1,2)%sort==-1).or.(BC_face(1,2)%sort==-11).or.(BC_face(1,2)%sort==-2)) &          
            call mpistop('BCs Tam & Dong unplugged',1)
       if ((BC_face(2,1)%sort==-1).or.(BC_face(2,1)%sort==-11).or.(BC_face(2,1)%sort==-2)) &          
            call mpistop('BCs Tam & Dong unplugged',1)
       if ((BC_face(2,2)%sort==-1).or.(BC_face(2,2)%sort==-11).or.(BC_face(2,2)%sort==-2)) &          
            call mpistop('BCs Tam & Dong unplugged',1)
    endif
    
    ! NRCBC: Non Reflecting Characteristic Boundary Conditions
    ! ========================================================
    if (BC_face(1,1)%sort==-3) then
       if (TURB) then
          call bc_charac_imin
       endif
    endif

    if (BC_face(1,2)%sort==-3) call bc_charac_imax
    if (BC_face(2,1)%sort==-3) call bc_charac_jmin
    if (BC_face(2,2)%sort==-3) call bc_charac_jmax
    if (BC_face(3,2)%sort==-3) call bc_charac_kmax

    ! Riemann BCs
    ! ===========
    if (BC_face(1,1)%sort==-4 .or. BC_face(1,1)%sort==-41) call bc_inlet_imin
    if (BC_face(1,1)%sort==-5) call bc_outlet_imin

    if (BC_face(1,2)%sort==-4 .or. BC_face(1,2)%sort==-41 ) call bc_inlet_imax
    if (BC_face(1,2)%sort==-5) call bc_outlet_imax

    if (BC_face(2,1)%sort==-4 .or. BC_face(2,1)%sort==-41 ) call bc_inlet_jmin
    if (BC_face(2,1)%sort==-5) call bc_outlet_jmin

    if (BC_face(2,2)%sort==-4 .or. BC_face(2,2)%sort==-41) call bc_inlet_jmax
    if (BC_face(2,2)%sort==-5) call bc_outlet_jmax

    if (BC_face(3,1)%sort==-4 .or. BC_face(3,1)%sort==-41) call bc_inlet_kmin
    if (BC_face(3,1)%sort==-5) call bc_outlet_kmin

    if (BC_face(3,2)%sort==-4 .or. BC_face(3,2)%sort==-41) call bc_inlet_kmax
    if (BC_face(3,2)%sort==-5) call bc_outlet_kmax

  end subroutine bc_non_reflecting

  !===============================================================================
  subroutine bc_wall
  !===============================================================================
    !> author: XG
    !> date: March 2021
    !> Apply Wall Boundary Conditions
  !===============================================================================
    use mod_bc
    use mod_interface
    implicit none
    ! ---------------------------------------------------------------------------
    ! ---------------------------------------------------------------------------

    if (BC_face(1,1)%sort==0) call bc_wall_imin

    if (BC_face(1,2)%sort==0) call bc_wall_imax

    if (BC_face(2,1)%sort==0) call bc_wall_jmin

    if (BC_face(2,2)%sort==0) call bc_wall_jmax

    if (BC_face(3,1)%sort==0) call bc_wall_kmin

    if (BC_face(3,2)%sort==0) call bc_wall_kmax

  end subroutine bc_wall

end module mod_bc_apply
