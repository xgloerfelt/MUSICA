!=================================================================================
module mod_interface
!=================================================================================
  !> Module to define interfaces and specification for procedure pointers
!=================================================================================
  implicit none
  ! ------------------------------------------------------------------------------
  ! Interfaces for procedure pointer
  ! ------------------------------------------------------------------------------
  abstract interface
     subroutine noarg_typ
       implicit none
     end subroutine noarg_typ
  end interface
  ! ------------------------------------------------------------------------------
  abstract interface
     subroutine comm_typ(var1,var2,var3,var4,var5)
       use mod_grid
       implicit none
       real(wp), dimension(nx1:nx2,ny1:ny2,nz1:nz2), intent(inout) :: var1,var2,var3,var4,var5
     end subroutine comm_typ
  end interface
  ! ------------------------------------------------------------------------------
  procedure(noarg_typ), pointer :: stats           => null() &
                                 , num_dissip      => null() &
                                 , flux_euler      => null() &
                                 , flux_visc       => null() &
                                 , grad_vel        => null() &
                                 , grad_T          => null() &
                                 ! wall BC 
                                 , bc_wall_imin => null() &
                                 , bc_wall_imax => null() &
                                 , bc_wall_jmin => null() &
                                 , bc_wall_jmax => null() &
                                 , bc_wall_kmin => null() &
                                 , bc_wall_kmax => null() &
                                 ! Inlet BC
                                 , bc_inlet_imin => null() &
                                 , bc_inlet_imax => null() &
                                 , bc_inlet_jmin => null() &
                                 , bc_inlet_jmax => null() &
                                 , bc_inlet_kmin => null() &
                                 , bc_inlet_kmax => null() &
                                 ! Outlet BC
                                 , bc_outlet_imin => null() &
                                 , bc_outlet_imax => null() &
                                 , bc_outlet_jmin => null() &
                                 , bc_outlet_jmax => null() &
                                 , bc_outlet_kmin => null() &
                                 , bc_outlet_kmax => null() &
                                 ! communications 
                                 , communication => null() &
                                 , communication_v => null() &
                                 ! update numerical dissipation 
                                 , update_varn => null() 
  ! ------------------------------------------------------------------------------
  procedure(comm_typ), pointer :: communication_
  ! ------------------------------------------------------------------------------

end module mod_interface
