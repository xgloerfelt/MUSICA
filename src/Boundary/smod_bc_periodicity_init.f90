!=================================================================================
submodule (mod_bc_periodicity) smod_bc_periodicity_init
!=================================================================================
  !> author: XG
  !> date: June 2024
  !> submodule to initialize periodicity conditions
!=================================================================================

contains

  !==============================================================================
  module subroutine init_periodicity
  !==============================================================================
    !> Init periodicity Boundary Conditions
    !> --> determine periodic BCs
    !> --> init angular periodicity (sin/cos + rotation orientation)
    !> [ called in mod_mpi_part ]
  !==============================================================================
    use mod_constant ! for: pi
    use mod_block    ! for: block informations
    use mod_grid_directions ! for: share_block_corners
    use warnstop
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,nbl,nbv
    real(wp) :: d_o,d_rp,d_rm
    real(wp) :: x_r,y_r,z_r,x_n,y_n,z_n
    real(wp) :: x_rp,y_rp,z_rp,x_rm,y_rm,z_rm
    ! ---------------------------------------------------------------------------
    
    ! Current block
    ! =============
    nbl=nob(iproc)

    ! Determine periodic faces
    ! ========================
    ! initializations
    is_periodic=.false.
    bl(nbl)%periodic = .false.

    ! use flag set in param_blocks.ini for block attribute
    if (bl(nbl)%flag(1)=='p') then
       bl(nbl)%periodic(1) = .true.
    endif
    if (bl(nbl)%flag(2)=='p') then
       bl(nbl)%periodic(2) = .true.
    endif
    if (bl(nbl)%flag(3)=='p') then
       bl(nbl)%periodic(3) = .true.
    endif
    if (bl(nbl)%flag(4)=='p') then
       bl(nbl)%periodic(4) = .true.
    endif
    if (bl(nbl)%flag(5)=='p') then
       bl(nbl)%periodic(5) = .true.
    endif
    if (bl(nbl)%flag(6)=='p') then
       bl(nbl)%periodic(6) = .true.
    endif

    ! use flag set in param_blocks.ini for local periodicity
    if ((coord(1)==0).and.(bl(nbl)%flag(1)=='p')) then
       is_periodic(1)=.true.
       period_dir(1)=1
    endif
    if ((coord(1)==ndomx-1).and.(bl(nbl)%flag(2)=='p')) then
       is_periodic(2)=.true.
       period_dir(2)=1
    endif
    if ((coord(2)==0).and.(bl(nbl)%flag(3)=='p')) then
       is_periodic(3)=.true.
       period_dir(3)=2
    endif
    if ((coord(2)==ndomy-1).and.(bl(nbl)%flag(4)=='p')) then
       is_periodic(4)=.true.
       period_dir(4)=2
    endif
    if ((coord(3)==0).and.(bl(nbl)%flag(5)=='p')) then
       is_periodic(5)=.true.
       period_dir(5)=3
    endif
    if ((coord(3)==ndomz-1).and.(bl(nbl)%flag(6)=='p')) then
       is_periodic(6)=.true.
       period_dir(6)=3
    endif

    !print *,iproc,'block',nob(iproc),'is_periodic',is_periodic
     
    if (((Lxp.ne.0.0_wp).or.(Lyp.ne.0.0_wp).or.(Lzp.ne.0.0_wp)) &
         .and.(theta_period==0.0_wp).and.(idepart==1.or.idepart==3.or.is_init_2D3D)) then
    !     ============================
    ! --> init translation periodicity
    !     ============================
       
       ! determine sign of translation
       ! ==========================
       
       ! based on block corners
       ! ----------------------
       call share_block_corners
       
       ! imin face
       ! ---------
       if (bl(nbl)%periodic(1)) then

          ! reference point in block
          x_r=bl(nbl)%xcorner(1)
          y_r=bl(nbl)%ycorner(1)
          z_r=bl(nbl)%zcorner(1)
          ! corresponding point in neighboring block
          nbv=bl(nbl)%BC(1)      
          x_n=bl(nbv)%xcorner(2)
          y_n=bl(nbv)%ycorner(2)
          z_n=bl(nbv)%zcorner(2)

          ! original distance
          d_o=sqrt((x_r-x_n)**2+(y_r-y_n)**2+(z_r-z_n)**2)

          ! apply translation with plus sign
          x_rp=x_r+Lxp
          y_rp=y_r+Lyp
          z_rp=z_r+Lzp
          d_rp=sqrt((x_rp-x_n)**2+(y_rp-y_n)**2+(z_rp-z_n)**2)

          ! apply translation with minus sign
          x_rm=x_r-Lxp
          y_rm=y_r-Lyp
          z_rm=z_r-Lzp
          d_rm=sqrt((x_rm-x_n)**2+(y_rm-y_n)**2+(z_rm-z_n)**2)

          ! change sign of translation
          if ((d_rp/d_o<1).and.(d_rm/d_o>1)) then
             Lxp=-Lxp
             Lyp=-Lyp
             Lzp=-Lzp
          endif
          
          !print *,'iproc',iproc,'leader',iproc_leader(nbl)
          !print *,'imin: block',nbl,'neighbor',nbv
          !print *,'dist',d_rp/d_o,d_rm/d_o,((d_rp/d_o<1).and.(d_rm/d_o>1))
       endif
       
       ! imax face
       ! ---------
       if (bl(nbl)%periodic(2)) then

          ! reference point in block
          x_r=bl(nbl)%xcorner(2)
          y_r=bl(nbl)%ycorner(2)
          z_r=bl(nbl)%zcorner(2)
          ! corresponding point in neighboring block
          nbv=bl(nbl)%BC(2)      
          x_n=bl(nbv)%xcorner(1)
          y_n=bl(nbv)%ycorner(1)
          z_n=bl(nbv)%zcorner(1)

          ! original distance
          d_o=sqrt((x_r-x_n)**2+(y_r-y_n)**2+(z_r-z_n)**2)

          ! apply translation with plus sign
          x_rp=x_r+Lxp
          y_rp=y_r+Lyp
          z_rp=z_r+Lzp
          d_rp=sqrt((x_rp-x_n)**2+(y_rp-y_n)**2+(z_rp-z_n)**2)

          ! apply translation with minus sign
          x_rm=x_r-Lxp
          y_rm=y_r-Lyp
          z_rm=z_r-Lzp
          d_rm=sqrt((x_rm-x_n)**2+(y_rm-y_n)**2+(z_rm-z_n)**2)

          ! change sign of translation
          if ((d_rp/d_o<1).and.(d_rm/d_o>1)) then
             Lxp=-Lxp
             Lyp=-Lyp
             Lzp=-Lzp
          endif
          
          !print *,'iproc',iproc,'leader',iproc_leader(nbl)
          !print *,'imax: block',nbl,'neighbor',nbv
          !print *,'dist',d_rp/d_o,d_rm/d_o,((d_rp/d_o<1).and.(d_rm/d_o>1))
       endif

       ! jmin face
       ! ---------
       if (bl(nbl)%periodic(3)) then

          ! reference point in block
          x_r=bl(nbl)%xcorner(1)
          y_r=bl(nbl)%ycorner(1)
          z_r=bl(nbl)%zcorner(1)
          ! corresponding point in neighboring block
          nbv=bl(nbl)%BC(3)      
          x_n=bl(nbv)%xcorner(3)
          y_n=bl(nbv)%ycorner(3)
          z_n=bl(nbv)%zcorner(3)

          ! original distance
          d_o=sqrt((x_r-x_n)**2+(y_r-y_n)**2+(z_r-z_n)**2)

          ! apply translation with plus sign
          x_rp=x_r+Lxp
          y_rp=y_r+Lyp
          z_rp=z_r+Lzp
          d_rp=sqrt((x_rp-x_n)**2+(y_rp-y_n)**2+(z_rp-z_n)**2)

          ! apply translation with minus sign
          x_rm=x_r-Lxp
          y_rm=y_r-Lyp
          z_rm=z_r-Lzp
          d_rm=sqrt((x_rm-x_n)**2+(y_rm-y_n)**2+(z_rm-z_n)**2)

          ! change sign of translation
          if ((d_rp/d_o<1).and.(d_rm/d_o>1)) then
             Lxp=-Lxp
             Lyp=-Lyp
             Lzp=-Lzp
          endif
          
          !print *,'jmin: block',nbl,'neighbor',nbv,Lyp
          !print *,'dist',d_rp/d_o,d_rm/d_o,((d_rp/d_o<1).and.(d_rm/d_o>1))
       endif

       ! jmax face
       ! ---------
       if (bl(nbl)%periodic(4)) then

          ! reference point in block
          x_r=bl(nbl)%xcorner(3)
          y_r=bl(nbl)%ycorner(3)
          z_r=bl(nbl)%zcorner(3)
          ! corresponding point in neighboring block
          nbv=bl(nbl)%BC(4)      
          x_n=bl(nbv)%xcorner(1)
          y_n=bl(nbv)%ycorner(1)
          z_n=bl(nbv)%zcorner(1)

          ! original distance
          d_o=sqrt((x_r-x_n)**2+(y_r-y_n)**2+(z_r-z_n)**2)

          ! apply translation with plus sign
          x_rp=x_r+Lxp
          y_rp=y_r+Lyp
          z_rp=z_r+Lzp
          d_rp=sqrt((x_rp-x_n)**2+(y_rp-y_n)**2+(z_rp-z_n)**2)

          ! apply translation with minus sign
          x_rm=x_r-Lxp
          y_rm=y_r-Lyp
          z_rm=z_r-Lzp
          d_rm=sqrt((x_rm-x_n)**2+(y_rm-y_n)**2+(z_rm-z_n)**2)

          ! change sign of translation
          if ((d_rp/d_o<1).and.(d_rm/d_o>1)) then
             Lxp=-Lxp
             Lyp=-Lyp
             Lzp=-Lzp
          endif
          
          !print *,'jmax: block',nbl,'neighbor',nbv,Lyp
          !print *,'dist',d_rp/d_o,d_rm/d_o,((d_rp/d_o<1).and.(d_rm/d_o>1))
       endif
    
    endif
 
  end subroutine init_periodicity

end submodule smod_bc_periodicity_init
