!==============================================================================
module mod_grid_define
!==============================================================================
  !> author: XG
  !> date: November 2024
  !> Define grid settings
!==============================================================================
  implicit none
  ! ---------------------------------------------------------------------------
  ! ---------------------------------------------------------------------------

contains

  !===============================================================================
  subroutine read_param_grid
  !===============================================================================
    !> author: AB,XG
    !> date: March, Nov. 2024
    !> Reading grid parameters if grid is generated in the solver (is_def_grid)
  !===============================================================================
    use mod_grid
    use mod_block ! <- for block structure bl
    use mod_utils
    use warnstop
    implicit none
    ! ---------------------------------------------------------------------------
    logical :: iexist
    integer :: n,i
    ! ---------------------------------------------------------------------------
    real(wp), dimension(:,:), allocatable :: temp_array

    ! /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\
    ! DEFINED IN MOD_BLOCK stretching param. for def. of grid in the solver (is_def_grid)
    ! stretching param. for def. of grid in the solver (is_def_grid)
    !integer, dimension(:), allocatable :: nrx1,nrx2,nry1,nry2
    !real(wp), dimension(:), allocatable :: rsx,rsy
    ! /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\ /!\
    
    ! Read param_grid.ini file
    ! ========================
    inquire(file='param_grid.ini',exist=iexist)
    if (.not.iexist) &
         call mpistop('param_grid file for simple grid does not exist!', 0)

    ! Allocation
    allocate(deltax0(nbloc)); allocate(deltay0(nbloc))
    allocate(x0(nbloc)); allocate(y0(nbloc))
    allocate(nstretchx(nbloc)); allocate(nstretchy(nbloc))

    ! ---------------
    ! TO BE COMPLETED
    ! ---------------
    open(30,file="param_grid.ini")
    rewind(30)
    read(30,*) !===============================================================================================
    read(30,*) !===============================================================================================
    read(30,*) ! MUSICA2 : fill advanced grid parameters for simple geometry
    read(30,*) !===============================================================================================
    read(30,*) !===============================================================================================
    read(30,*) ! ***** WORK IN PROGRESS *****  TO BE DEVELOPED
    read(30,*) ! ----------------------------------------------------------------------------------------------
    read(30,*) ! Grid settings: generate basic meshes in the solver
    read(30,*) ! ----------------------------------------------------------------------------------------------
    read(30,*) !   -> Cartesian grid, with different strechings in the different directions
    read(30,*) !   -> Circular grid
    read(30,*) !   -> Sinusoidal grid
    read(30,*) !   -> And others to be implemented...
    read(30,*) !===============================================================================================
    read(30,*) !===============================================================================================
    read(30,*) !                                         Grid settings
    read(30,*) !===============================================================================================
    read(30,*) ! Generic type of grid: nb_grid ***** WORK IN PROGRESS *****
    read(30,*) ! 1: cartesian
    read(30,*) ! 2: polar grid for cylinder [to be completed...]
    read(30,*) num_grid
    read(30,*) ! ----------------------------------------------------------------------------------------------
    read(30,*) ! General grid informations
    read(30,*) ! ----------------------------------------------------------------------------------------------
    read(30,*) ! Grid sizes at origin & origin coordinates: deltax, deltay, x0, y0
    read(30,*) !  --> Paste and copy this line as many times as the number of blocks
    do n=1,nbloc
       read(30,*) deltax0(n), deltay0(n), x0(n), y0(n) ! # block n
    enddo
    read(30,*) ! Spanwise extrusion origin: index k
    read(30,*) ! k_extr
    read(30,*) ! ----------------------------------------------------------------------------------------------
    read(30,*) ! Stretching parameters:  ***** WORK IN PROGRESS *****
    read(30,*) !  --> Paste and copy the 'Block #x' line as many times as the number of blocks
    read(30,*) !  --> 1 line for direction i & 1 line for direction j
    read(30,*) !  --> 1 line is:
    read(30,*) !      ~> number of different strechings for this direction (nstretch)
    read(30,*) !      ~> for 1 streching, index where to begin (nr1) and where to stop (nr2), along with
    read(30,*) !         streching coefficient (r)
    read(30,*) !      ~> [nr1, nr2, r] replicate as the number of strechings (nstretch)
    read(30,*) ! ----------------------------------------------------------------------------------------------
    read(30,*) ! Block #1:
    read(30,*) ! Stretching in direction i: nstretchx,  nri1,nri2,ri (X nstretchx)
    do n=1,nbloc
       read(30,*) nstretchx(n)
       ! If stretching specified in the x direction
       if (nstretchx(n).gt..0) then
          rewind(30)
          do i=1,39+n+nbloc !number of lines before this one
             read(30,*) !
          enddo
          ! Allocation of temporary array
          allocate(temp_array(3,nstretchx(n)))
          ! Read line
          read(30,*) nstretchx(n), temp_array
          ! Rearrange array with new ones
          allocate(bl(n)%nrx1(nstretchx(n)),bl(n)%nrx2(nstretchx(n)),bl(n)%rsx(nstretchx(n)))
          do i=1,nstretchx(n)
             bl(n)%nrx1(i)=temp_array(1,i); bl(n)%nrx2(i)=temp_array(2,i); bl(n)%rsx(i)=temp_array(3,i)
          enddo
          deallocate(temp_array)
          ! Check
          do i=1,nstretchx(n)
             if (bl(n)%nrx2(i).le.bl(n)%nrx1(i)) &
                  call mpistop('Stretching number '//trim(numchar(i))// &
                  ' of block '//trim(numchar(n))//' in x: nrx2 must be greater than nrx1',0)
             if (bl(n)%rsx(i).le.0.0_wp) &
                  call mpistop('Stretching number '//trim(numchar(i))// &
                  ' of block '//trim(numchar(n))//' in x: stretching ratio rsx must be > 0',0)
             if (bl(n)%rsx(i).gt.2.0_wp) &
                  call mpistop('Stretching number '//trim(numchar(i))// &
                  ' of block '//trim(numchar(n))//' in x: stretching ratio rsx seems relatively elevated...',0)
             if (i.gt.1) then
                if (bl(n)%nrx1(i).lt.bl(n)%nrx2(i-1)) &
                     call mpistop('Beginning index of stretching num.'//trim(numchar(i))// &
                     ' ('//trim(numchar(bl(n)%nrx1(i)))//')  must not be lower than end index of streching num.' &
                     //trim(numchar(i-1))//' ('//trim(numchar(bl(n)%nrx2(i-1)))//')',0)
             endif
          enddo
       endif
    enddo
    read(30,*) ! Stretching in direction j: nstretchy,  nrj1,nrj2,rj (X nstretchy)
    do n=1,nbloc
       read(30,*) nstretchy(n)
       ! If stretching specified in the y direction
       if (nstretchy(n).gt..0) then
          rewind(30)
          do i=1,40+2*nbloc+n !number of lines before this one
             read(30,*) !
          enddo
          ! Allocation of temporary array
          allocate(temp_array(3,nstretchy(n)))
          ! Read line
          read(30,*) nstretchy(n), temp_array
          ! Rearrange array with new ones
          allocate(bl(n)%nry1(nstretchy(n)),bl(n)%nry2(nstretchy(n)),bl(n)%rsy(nstretchy(n)))
          do i=1,nstretchy(n)
             bl(n)%nry1(i)=temp_array(1,i); bl(n)%nry2(i)=temp_array(2,i); bl(n)%rsy(i)=temp_array(3,i)
          enddo
          deallocate(temp_array)
          ! Check
          do i=1,nstretchy(n)
             if (bl(n)%nry2(i).le.bl(n)%nry1(i)) &
                  call mpistop('Stretching number '//trim(numchar(i))// &
                  ' of block '//trim(numchar(n))//' in x: nrx2 must be greater than nry1',0)
             if (bl(n)%rsy(i).le.0.0_wp) &
                  call mpistop('Stretching number '//trim(numchar(i))// &
                  ' of block '//trim(numchar(n))//' in x: stretching ratio rsy must be > 0',0)
             if (bl(n)%rsy(i).gt.2.0_wp) &
                  call mpistop('Stretching number '//trim(numchar(i))// &
                  ' of block '//trim(numchar(n))//' in x: stretching ratio rsy seems relatively elevated...',0)
             if (i.gt.1) then
                if (bl(n)%nry1(i).lt.bl(n)%nry2(i-1)) &
                     call mpistop('Beginning index of stretching num.'//trim(numchar(i))// &
                     ' ('//trim(numchar(bl(n)%nry1(i)))//')  must not be lower than end index of streching num.' &
                     //trim(numchar(i-1))//' ('//trim(numchar(bl(n)%nry2(i-1)))//')',0)
             endif
          enddo
       endif
    enddo
    close(30)

  end subroutine read_param_grid

end module mod_grid_define
