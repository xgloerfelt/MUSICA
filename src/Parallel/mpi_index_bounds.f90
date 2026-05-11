!===============================================================
subroutine mpi_index_bounds
!===============================================================
  !> Index bounds for arrays in MPI
  !
  !  ngh : number of ghost cells for Eulerian fluxes
  ! ngh_v: number of ghost cells for viscous fluxes
!===============================================================
  use mod_grid
  use mod_bc
  use mod_constant ! <- for is_wall2
  use mod_mpi
  implicit none
  ! ------------------------------------------------------------
  ! ------------------------------------------------------------

  ! Index bounds for inviscid fluxes
  ! ================================

  ! Definitions of nd_e and nf_e
  ! ----------------------------
  ! This index corresponds to the points where Eulerian terms
  ! are advanced [in flux_euler_XX], by default between 1 and nx
  ! (for interior points).
  ! -> not advanced in BCs
  !    (1 cell layer for BCs coded on 1 point [is_bc_1pt] and
  !     5 cell layers for BCs coded on 5 points)
  ndx_e=1
  if (BC_face(1,1)%sort==0) then
     if (.not.is_wall2) ndx_e=ndx_e+1
  elseif ((BC_face(1,1)%sort<=-3).and.(BC_face(1,1)%sort.ne.-6)) then
     ndx_e=ndx_e+1
     !ndx_e=ndx_e+ngh
  elseif ((BC_face(1,1)%sort==-1).or.(BC_face(1,1)%sort==-2)) then
     ndx_e=ndx_e+ngh
  endif
  nfx_e=nx
  if (BC_face(1,2)%sort==0) then
     if (.not.is_wall2) nfx_e=nfx_e-1
  elseif ((BC_face(1,2)%sort<=-3).and.(BC_face(1,2)%sort.ne.-6)) then
     nfx_e=nfx_e-1
  elseif ((BC_face(1,2)%sort==-1).or.(BC_face(1,2)%sort==-2)) then
     nfx_e=nfx_e-ngh
  endif
  ndy_e=1
  if (BC_face(2,1)%sort==0) then
     if (.not.is_wall2) ndy_e=ndy_e+1
  elseif ((BC_face(2,1)%sort<=-3).and.(BC_face(2,1)%sort.ne.-6)) then
     ndy_e=ndy_e+1
  elseif ((BC_face(2,1)%sort==-1).or.(BC_face(2,1)%sort==-2)) then
     ndy_e=ndy_e+ngh
  endif
  nfy_e=ny
  if (BC_face(2,2)%sort==0) then
     if (.not.is_wall2) nfy_e=nfy_e-1
  elseif ((BC_face(2,2)%sort<=-3).and.(BC_face(2,2)%sort.ne.-6)) then
     nfy_e=nfy_e-1
  elseif ((BC_face(2,2)%sort==-1).or.(BC_face(2,2)%sort==-2)) then
     nfy_e=nfy_e-ngh
  endif
  ndz_e=1
  if (BC_face(3,1)%sort==0) then
     if (.not.is_wall2) ndz_e=ndz_e+1
  elseif ((BC_face(3,1)%sort<=-3).and.(BC_face(3,1)%sort.ne.-6)) then
     ndz_e=ndz_e+1
  elseif ((BC_face(3,1)%sort==-1).or.(BC_face(3,1)%sort==-2)) then
     ndz_e=ndz_e+ngh
  endif
  nfz_e=nz
  if (BC_face(3,2)%sort==0) then
     if (.not.is_wall2) nfz_e=nfz_e-1
  elseif ((BC_face(3,2)%sort<=-3).and.(BC_face(3,2)%sort.ne.-6)) then
     nfz_e=nfz_e-1
  elseif ((BC_face(3,2)%sort==-1).or.(BC_face(3,2)%sort==-2)) then
     nfz_e=nfz_e-ngh
  endif
  
  ! Definitions of nd and nf
  ! ------------------------
  ! This index corresponds to the points where Eulerian terms
  ! are advanced [in flux_euler_XX] for interior points
  ! for which boundary points are already advanced.
  ndx=1
  nfx=nx
  if ((is_boundary(1,1)).and.(BC_face(1,1)%sort.ne.-6)) ndx= ndx+ngh
  if ((is_boundary(1,2)).and.(BC_face(1,2)%sort.ne.-6)) nfx= nfx-ngh
  ndy=1
  nfy=ny
  if ((is_boundary(2,1)).and.(BC_face(2,1)%sort.ne.-6)) ndy= ndy+ngh
  if ((is_boundary(2,2)).and.(BC_face(2,2)%sort.ne.-6)) nfy= nfy-ngh
  ndz=1
  nfz=nz
  if ((is_boundary(3,1)).and.(BC_face(3,1)%sort.ne.-6)) ndz= ndz+ngh
  if ((is_boundary(3,2)).and.(BC_face(3,2)%sort.ne.-6)) nfz= nfz-ngh

  ! Definitions of ndt and nft
  ! --------------------------
  ! This index is the index of interior points
  ! augmented by the number of ghost cells (-/+ ngh).
  ndxt=ndx-ngh
  nfxt=nfx+ngh
  ndyt=ndy-ngh
  nfyt=nfy+ngh
  ndzt=ndz-ngh
  nfzt=nfz+ngh
  !if ((is_boundary(1,1)).and.(BC_face(1,1)%sort.eq.-6)) ndxt=1
  !if ((is_boundary(1,2)).and.(BC_face(1,2)%sort.eq.-6)) nfxt=nx
  !if ((is_boundary(2,1)).and.(BC_face(2,1)%sort.eq.-6)) ndyt=1
  !if ((is_boundary(2,2)).and.(BC_face(2,2)%sort.eq.-6)) nfyt=ny  
  
  ! Index bounds for viscous fluxes
  ! ===============================
  ! Definitions of nd_v and nf_v
  ! ----------------------------
  ! This index corresponds to the points where viscous terms
  ! are advanced [in flux_visc_XX], by default between 1 and nx
  ! (for interior points and wall BCs).
  ! -> not advanced in non-reflecting BCs
  !    (1 cell layer for BCs coded on 1 point [is_bc_1pt] and
  !     ngh cell layers for BCs coded on ngh points, ie T&D)
  ndx_v=1
  if ((is_bc_1pt(1,1)).and.(.not.is_bc_wall(1,1))) then
     ndx_v= ndx_v+1
  elseif ((BC_face(1,1)%sort==-1).or.(BC_face(1,1)%sort==-2)) then
     ndx_v= ndx_v+ngh
  endif
  nfx_v=nx
  if ((is_bc_1pt(1,2)).and.(.not.is_bc_wall(1,2))) then
     nfx_v= nfx_v-1
  elseif ((BC_face(1,2)%sort==-1).or.(BC_face(1,2)%sort==-2)) then
     nfx_v= nfx_v-ngh
  endif
  ndy_v=1
  if ((is_bc_1pt(2,1)).and.(.not.is_bc_wall(2,1))) then
     ndy_v= ndy_v+1
  elseif ((BC_face(2,1)%sort==-1).or.(BC_face(2,1)%sort==-2)) then
     ndy_v= ndy_v+ngh
  endif
  nfy_v=ny
  if ((is_bc_1pt(2,2)).and.(.not.is_bc_wall(2,2))) then
     nfy_v= nfy_v-1
  elseif ((BC_face(2,2)%sort==-1).or.(BC_face(2,2)%sort==-2)) then
     nfy_v= nfy_v-ngh
  endif
  ndz_v=1
  if ((is_bc_1pt(3,1)).and.(.not.is_bc_wall(3,1))) then
     ndz_v= ndz_v+1
  elseif ((BC_face(3,1)%sort==-1).or.(BC_face(3,1)%sort==-2)) then
     ndz_v= ndz_v+ngh
  endif
  nfz_v=nz
  if ((is_bc_1pt(3,2)).and.(.not.is_bc_wall(3,2))) then
     nfz_v= nfz_v-1
  elseif ((BC_face(3,2)%sort==-1).or.(BC_face(3,2)%sort==-2)) then
     nfz_v= nfz_v-ngh
  endif

  ! Definitions of nd_vi and nf_vi
  ! ------------------------------
  ! This index corresponds to the points where viscous terms
  ! are advanced [in flux_visc_XX] for interior points
  ! for which boundary points are already advanced.
  ! -> for bc_wall, it is nd_v+ngh_v or nf_v-ngh_v
  ! -> for bc_1pt , it is nd_v+ngh_v-1 or nf_v-ngh_v+1
  ! -> for bc on ngh pts, nd_v or nf_v unchanged
  ndx_vi=ndx_v
  nfx_vi=nfx_v
  if (is_bc_wall(1,1)) ndx_vi= ndx_vi+ngh_v
  if (is_bc_wall(1,2)) nfx_vi= nfx_vi-ngh_v
  if ((is_bc_1pt(1,1)).and.(.not.is_bc_wall(1,1))) ndx_vi= ndx_vi+ngh_v-1
  if ((is_bc_1pt(1,2)).and.(.not.is_bc_wall(1,2))) nfx_vi= nfx_vi-ngh_v+1
  ndy_vi=ndy_v
  nfy_vi=nfy_v
  if (is_bc_wall(2,1)) ndy_vi= ndy_vi+ngh_v
  if (is_bc_wall(2,2)) nfy_vi= nfy_vi-ngh_v
  if ((is_bc_1pt(2,1)).and.(.not.is_bc_wall(2,1))) ndy_vi= ndy_vi+ngh_v-1
  if ((is_bc_1pt(2,2)).and.(.not.is_bc_wall(2,2))) nfy_vi= nfy_vi-ngh_v+1
  ndz_vi=ndz_v
  nfz_vi=nfz_v
  if (is_bc_wall(3,1)) ndz_vi= ndz_vi+ngh_v
  if (is_bc_wall(3,2)) nfz_vi= nfz_vi-ngh_v
  if ((is_bc_1pt(3,1)).and.(.not.is_bc_wall(3,1))) ndz_vi= ndz_vi+ngh_v-1
  if ((is_bc_1pt(3,2)).and.(.not.is_bc_wall(3,2))) nfz_vi= nfz_vi-ngh_v+1

  ! Definitions of ndt_v and nft_v
  ! -------------------------------
  ! This index is the index of interior points
  ! augmented by the number of ghost cells (-/+ ngh_v).
  ndxt_v=ndx_vi-ngh_v
  nfxt_v=nfx_vi+ngh_v
  ndyt_v=ndy_vi-ngh_v
  nfyt_v=nfy_vi+ngh_v
  ndzt_v=ndz_vi-ngh_v
  nfzt_v=nfz_vi+ngh_v

  ! Definitions of ndt_v1 and nft_v1 & ndt_v2 and nft_v2
  ! ----------------------------------------------------
  ! [indices for double derivatives in grad_velT]

  ndx_v1= 1-ngh_v
  nfx_v1=nx+ngh_v
  if (is_boundary(1,1)) ndx_v1=ndx_v1+ngh_v
  if (is_boundary(1,2)) nfx_v1=nfx_v1-ngh_v
  ndy_v1= 1-ngh_v
  nfy_v1=ny+ngh_v
  if (is_boundary(2,1)) ndy_v1=ndy_v1+ngh_v
  if (is_boundary(2,2)) nfy_v1=nfy_v1-ngh_v
  ndz_v1= 1-ngh_v
  nfz_v1=nz+ngh_v
  if (is_boundary(3,1)) ndz_v1=ndz_v1+ngh_v
  if (is_boundary(3,2)) nfz_v1=nfz_v1-ngh_v

  ndx_v2= 1-ngh_v
  nfx_v2=nx+ngh_v
  if (is_boundary(1,1)) ndx_v2=ndx_v2+2*ngh_v
  if (is_boundary(1,2)) nfx_v2=nfx_v2-2*ngh_v
  ndy_v2= 1-ngh_v
  nfy_v2=ny+ngh_v
  if (is_boundary(2,1)) ndy_v2=ndy_v2+2*ngh_v
  if (is_boundary(2,2)) nfy_v2=nfy_v2-2*ngh_v
  ndz_v2= 1-ngh_v
  nfz_v2=nz+ngh_v
  if (is_boundary(3,1)) ndz_v2=ndz_v2+2*ngh_v
  if (is_boundary(3,2)) nfz_v2=nfz_v2-2*ngh_v

  ndx_v3= 1
  nfx_v3=nx
  if (is_boundary(1,1)) ndx_v3=ndx_v3+ngh_v
  if (is_boundary(1,2)) nfx_v3=nfx_v3-ngh_v
  ndy_v3= 1
  nfy_v3=ny
  if (is_boundary(2,1)) ndy_v3=ndy_v3+ngh_v
  if (is_boundary(2,2)) nfy_v3=nfy_v3-ngh_v
  ndz_v3= 1
  nfz_v3=nz
  if (is_boundary(3,1)) ndz_v3=ndz_v3+ngh_v
  if (is_boundary(3,2)) nfz_v3=nfz_v3-ngh_v
  
  ! Index bounds for numerical dissipation
  ! ======================================
  
  ! Definitions of nd_d and nf_d
  ! ----------------------------
  ! This index corresponds to the points where numerical dissipation
  ! is applied [in mod_artvisc], by default between 1 and nx.
  ! -> exclude first and last points at boundaries
  ! -> possibly exclude 3 and 5 pts stencils (here coeff are set to zero)
  ndx_d= 1
  nfx_d=nx 
  if (is_boundary(1,1).and.(BC_face(1,1)%sort.ne.-6)) ndx_d=ndx_d+1
  if (is_boundary(1,2).and.(BC_face(1,2)%sort.ne.-6)) nfx_d=nfx_d-1
  ndy_d= 1
  nfy_d=ny
  if (is_boundary(2,1).and.(BC_face(2,1)%sort.ne.-6)) ndy_d=ndy_d+1
  if (is_boundary(2,2).and.(BC_face(2,2)%sort.ne.-6)) nfy_d=nfy_d-1
  ndz_d= 1
  nfz_d=nz
  if (is_boundary(3,1).and.(BC_face(3,1)%sort.ne.-6)) ndz_d=ndz_d+1
  if (is_boundary(3,2).and.(BC_face(3,2)%sort.ne.-6)) nfz_d=nfz_d-1

  ! Definitions of nd_d1 and nf_d1
  ! ----------------------------
  ! extended index for sensor calculation (shock-capturing)
  ndx_d1=ndx_d-1
  nfx_d1=nfx_d+1
  ndy_d1=ndy_d-1
  nfy_d1=nfy_d+1
  ndz_d1=ndz_d-1
  nfz_d1=nfz_d+1
  if (ndx_d==1 .and.(BC_face(1,1)%sort.eq.-6)) ndx_d1=1
  if (nfx_d==nx.and.(BC_face(1,2)%sort.eq.-6)) nfx_d1=nx-1
  if (ndy_d==1 .and.(BC_face(2,1)%sort.eq.-6)) ndy_d1=1
  if (nfy_d==ny.and.(BC_face(2,2)%sort.eq.-6)) nfy_d1=ny-1
  if (ndz_d==1 .and.(BC_face(3,1)%sort.eq.-6)) ndz_d1=1
  if (nfz_d==nz.and.(BC_face(3,2)%sort.eq.-6)) nfz_d1=nz-1

  ! Definitions of nd_di and nf_di
  ! ----------------------------
  ! This index corresponds to the interior points where numerical
  ! dissipation is applied [in mod_artvisc]
  ! -> start at zero because evaluation at faces (n+1 faces for n points/nodes)
  ! -> +/- ngh in boundaries
  ndx_di= 0
  nfx_di=nx 
  if (is_boundary(1,1).and.(BC_face(1,1)%sort.ne.-6)) ndx_di=ndx_di+ngh
  if (is_boundary(1,2).and.(BC_face(1,2)%sort.ne.-6)) nfx_di=nfx_di-ngh
  ndy_di= 0
  nfy_di=ny
  if (is_boundary(2,1).and.(BC_face(2,1)%sort.ne.-6)) ndy_di=ndy_di+ngh
  if (is_boundary(2,2).and.(BC_face(2,2)%sort.ne.-6)) nfy_di=nfy_di-ngh
  ndz_di= 0
  nfz_di=nz
  if (is_boundary(3,1).and.(BC_face(3,1)%sort.ne.-6)) ndz_di=ndz_di+ngh
  if (is_boundary(3,2).and.(BC_face(3,2)%sort.ne.-6)) nfz_di=nfz_di-ngh
  
!!$  if (nob(iproc)==1) then
!!$     print *,ndx_d,nfx_d,ndy_d,nfy_d
!!$     print *,ndx_d1,nfx_d1,ndy_d1,nfy_d1
!!$     print *,ndx_di,nfx_di,ndy_di,nfy_di
!!$  endif
!!$  stop


  ! Index bounds for characteristic conditions
  ! AND Riemann based
  ! ==========================================
  ! Definitions of nd_c and nf_c
  ! ----------------------------
  ! This index corresponds to the points where characteristic
  ! conditions are applied [in mod_charac]
  ! -> not advanced in wall BCs if characteristic BC on 1 point
  !    advanced if characteristic BC on 5 points (use of 1,ny)
  ! -> not advanced in corners in the j-direction (already
  !    advanced in the i-direction)
  ! -> advanced in ghost points with neighboor block
  ! CORRECTION: not advanced in ghost points
  ndx_c=1
  nfx_c=nx
  ndy_c=1
  nfy_c=ny
  if (BC_face(1,1)%sort.lt.0) then
     if (is_bc_1pt(1,1)) then
        ndx_c = ndx_c+1
        if (is_bc_wall(2,1)) then
           ndy_c = ndy_c+1
        else
           ndy_c = ndy_c!-ngh
        endif
        if (is_bc_wall(2,2)) then
           nfy_c = nfy_c-1
        else
           nfy_c = nfy_c!+ngh
        endif
     else
        ndx_c = ndx_c+ngh
     endif
  endif
  if (BC_face(1,2)%sort.lt.0) then
     if (is_bc_1pt(1,2)) then
        nfx_c = nfx_c-1
        if (is_bc_wall(2,1)) then
           ndy_c = ndy_c+1
        else
           ndy_c = ndy_c!-ngh
        endif
        if (is_bc_wall(2,2)) then
           nfy_c = nfy_c-1
        else
           nfy_c = nfy_c!+ngh
        endif
     else
        nfx_c = nfx_c-ngh
     endif
  endif
  if (BC_face(2,1)%sort.lt.0) then
     if (is_bc_1pt(2,1)) then
        ndy_c = ndy_c+1
        if (is_bc_wall(1,1)) then
           ndx_c = ndx_c+1
        else
           ndx_c = ndx_c!-ngh
        endif
        if (is_bc_wall(1,2)) then
           nfx_c = nfx_c-1
        else
           nfx_c = nfx_c!+ngh
        endif
     else
        ndy_c = ndy_c+ngh
     endif
  endif
  if (BC_face(2,2)%sort.lt.0) then
     if (is_bc_1pt(2,2)) then
        nfy_c = nfy_c-1
        if (is_bc_wall(1,1)) then
           ndx_c = ndx_c+1
        else
           ndx_c = ndx_c!-ngh
        endif
        if (is_bc_wall(1,2)) then
           nfx_c = nfx_c-1
        else
           nfx_c = nfx_c!+ngh
        endif
     else
        nfy_c = nfy_c-ngh
     endif
  endif

  ! Indices for TamDong on 1 point
  ! ==============================
  ! Definitions of ndx_td1m1 and nfx_td1p1
  ! --------------------------------------
  ! This index corresponds to the points where TamDong
  ! conditions are applied [in mod_TamDong2d_1pt]
  ! -> not advanced in corners if wall
  ! -> treated separetely in bc_TD2d_1pt_imin
  !    and bc_TD2d_1pt_imax if TamDong
  ndx_td1=1
  nfx_td1=nx
  if (BC_face(1,1)%sort.le.0) ndx_td1 = ndx_td1+2
  if (BC_face(1,2)%sort.le.0) nfx_td1 = nfx_td1-2
  ndy_td1=1
  nfy_td1=ny
  if (BC_face(2,1)%sort.le.0) ndy_td1 = ndy_td1+2
  if (BC_face(2,2)%sort.le.0) nfy_td1 = nfy_td1-2
  ndx_td1m1 = max(ndx_td1-1,1);nfx_td1p1 = min(nfx_td1+1,nx)
  ndy_td1m1 = max(ndy_td1-1,1);nfy_td1p1 = min(nfy_td1+1,ny)
  if (.not.is_bc_wall(2,1)) ndy_td1m1=1
  if (.not.is_bc_wall(2,2)) nfy_td1p1=ny


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! for non-regression purpose [in mod_artvisc/artvisc_o9o]
  ndx_f= 1
  nfx_f=nx 
  if (is_boundary(1,1)) ndx_f=ndx_f+ngh
  if (is_boundary(1,2)) nfx_f=nfx_f-ngh
  ndy_f= 1
  nfy_f=ny
  if (is_boundary(2,1)) ndy_f=ndy_f+ngh
  if (is_boundary(2,2)) nfy_f=nfy_f-ngh
  ndz_f= 1
  nfz_f=nz
  if (is_boundary(3,1)) ndz_f=ndz_f+ngh
  if (is_boundary(3,2)) nfz_f=nfz_f-ngh

  ! <- in MOD_ART_VISC *** TO BE CHANGED Nota used for g_ksi (grid_metrics_curv) & in mod_irs_(v2,v3)
  ! kept for compatibility with old routine [in mod_artvisc/artvisc_o9o]
  ndx1 =    0;   ndy1 =    0;   ndz1 =    0
  nfx1 = nx+1;   nfy1 = ny+1;   nfz1 = nz+1
  if (is_boundary(1,1)) ndx1 = ndx1+1
  if (is_boundary(1,2)) nfx1 = nfx1-1
  if (is_boundary(2,1)) ndy1 = ndy1+1
  if (is_boundary(2,2)) nfy1 = nfy1-1
  if (is_boundary(3,1)) ndz1 = ndz1+1
  if (is_boundary(3,2)) nfz1 = nfz1-1

  ! <- in MOD_CHARAC & in MOD_SPONGE  *** TO BE CHANGED
  ! charac not yet rewritten
  ndx3 =  1;   ndy3 =  1;   ndz3 = 1
  nfx3 = nx;   nfy3 = ny;   nfz3 = nz
  if (is_boundary(1,1)) ndx3 = ndx3+1
  if (is_boundary(1,2)) nfx3 = nfx3-1
  if (is_boundary(2,1)) ndy3 = ndy3+1
  if (is_boundary(2,2)) nfy3 = nfy3-1
  if (is_boundary(3,1)) ndz3 = ndz3+1
  if (is_boundary(3,2)) nfz3 = nfz3-1

  ! Modify all z indices for 2D runs
  ! ================================
  if (is_2d) then
     ! index bounds for inviscid fluxes
     ndz=1;  ndzt=1;  ndz_e=1
     nfz=1;  nfzt=1;  nfz_e=1

     ! index bounds for viscous fluxes
     ndz_v=1;  ndz_vi=1;  ndz_v1=1;  ndz_v2=1;  ndzt_v=1
     nfz_v=1;  nfz_vi=1;  nfz_v1=1;  nfz_v2=1;  nfzt_v=1
     
     ! index bounds for numerical dissipation
     ndz_d=1;  ndz_d1=1;  ndz_di=1
     nfz_d=1;  nfz_d1=1;  nfz_di=1
  endif

  ! ! Definitions of ndw and nfw
  ! ! --------------------------
  ! ! This index is used in mod_bc_wall_c
  ! !!! Modification CM mars 2023 !!!
  ! ! if the same proc has two walls on opposite frontiers, it does nd[]w+1 2 times
  ! ! ends up with e.g. for i in [1,nx]: i in [3,nx-2] instead of [2,nx-1]
  ! ndyw=1
  ! nfyw=ny
  ! if (is_bc_wall(1,1).and.BC_face(2,1)%sort<0) then
  !    if(is_bc_1pt(2,1)) ndyw=ndyw+1
  !    if(.not.is_bc_1pt(2,1)) ndyw=ndyw+ngh
  ! endif
  ! if (is_bc_wall(1,1).and.BC_face(2,2)%sort<0) then
  !    if(is_bc_1pt(2,2)) nfyw=nfyw-1
  !    if(.not.is_bc_1pt(2,2)) nfyw=nfyw-ngh
  ! endif
  ! if (is_bc_wall(1,2).and.BC_face(2,1)%sort<0.and.ndyw.eq.1) then
  !    if(is_bc_1pt(2,1)) ndyw=ndyw+1
  !    if(.not.is_bc_1pt(2,1)) ndyw=ndyw+ngh
  ! endif
  ! if (is_bc_wall(1,2).and.BC_face(2,2)%sort<0.and.nfyw.eq.ny) then
  !    if(is_bc_1pt(2,2)) nfyw=nfyw-1
  !    if(.not.is_bc_1pt(2,2)) nfyw=nfyw-ngh
  ! endif

  ! ndxw=1
  ! nfxw=nx
  ! if (is_bc_wall(2,1).and.BC_face(1,1)%sort<0) then
  !    if(is_bc_1pt(1,1)) ndxw=ndxw+1
  !    if(.not.is_bc_1pt(1,1)) ndxw=ndxw+ngh
  ! endif
  ! if (is_bc_wall(2,1).and.BC_face(1,2)%sort<0) then
  !    if(is_bc_1pt(1,2)) nfxw=nfxw-1
  !    if(.not.is_bc_1pt(1,2)) nfxw=nfxw-ngh
  ! endif
  ! if (is_bc_wall(2,2).and.BC_face(1,1)%sort<0.and.ndxw.eq.1) then
  !    if(is_bc_1pt(1,1)) ndxw=ndxw+1
  !    if(.not.is_bc_1pt(1,1)) ndxw=ndxw+ngh
  ! endif
  ! if (is_bc_wall(2,2).and.BC_face(1,2)%sort<0.and.nfxw.eq.nx) then
  !    if(is_bc_1pt(1,2)) nfxw=nfxw-1
  !    if(.not.is_bc_1pt(1,2)) nfxw=nfxw-ngh
  ! endif

  ! ! Other version where wall points are imposed
  ! ! even if the edge is shared with an inlet/outlet but
  ! ! only in the case of is_bc_1pt=.true.
  ! ! TEMPORARY
  ! ndyw=1
  ! nfyw=ny
  ! if (is_bc_wall(1,1).and.BC_face(2,1)%sort<0) then
  !    if(.not.is_bc_1pt(2,1)) ndyw=ndyw+ngh
  ! endif
  ! if (is_bc_wall(1,1).and.BC_face(2,2)%sort<0) then
  !    if(.not.is_bc_1pt(2,2)) nfyw=nfyw-ngh
  ! endif
  ! if (is_bc_wall(1,2).and.BC_face(2,1)%sort<0.and.ndyw.eq.1) then
  !    if(.not.is_bc_1pt(2,1)) ndyw=ndyw+ngh
  ! endif
  ! if (is_bc_wall(1,2).and.BC_face(2,2)%sort<0.and.nfyw.eq.ny) then
  !    if(.not.is_bc_1pt(2,2)) nfyw=nfyw-ngh
  ! endif

  ! ndxw=1
  ! nfxw=nx
  ! if (is_bc_wall(2,1).and.BC_face(1,1)%sort<0) then
  !    if(.not.is_bc_1pt(1,1)) ndxw=ndxw+ngh
  ! endif
  ! if (is_bc_wall(2,1).and.BC_face(1,2)%sort<0) then
  !    if(.not.is_bc_1pt(1,2)) nfxw=nfxw-ngh
  ! endif
  ! if (is_bc_wall(2,2).and.BC_face(1,1)%sort<0.and.ndxw.eq.1) then
  !    if(.not.is_bc_1pt(1,1)) ndxw=ndxw+ngh
  ! endif
  ! if (is_bc_wall(2,2).and.BC_face(1,2)%sort<0.and.nfxw.eq.nx) then
  !    if(.not.is_bc_1pt(1,2)) nfxw=nfxw-ngh
  ! endif

  ! Version AB - correction ?
  ! Wall points advanced everywhere
  ! If BC min (max), first (last) point not advanced in loop but aside
  ! Index ndw and nfw indicates loop bounds

!!$  ! comment XG: for jmin/jmax
!!$  ndxw=1
!!$  nfxw=nx
!!$  if (is_bc_wall(2,1).and.BC_face(1,1)%sort<0) ndxw=2
!!$  if (is_bc_wall(2,1).and.BC_face(1,2)%sort<0) nfxw=nx-1
!!$  if (is_bc_wall(2,2).and.BC_face(1,1)%sort<0) ndxw=2
!!$  if (is_bc_wall(2,2).and.BC_face(1,2)%sort<0) nfxw=nx-1
!!$
!!$  ! comment XG: for imin/imax
!!$  ndyw=1
!!$  nfyw=ny
!!$  if (is_bc_wall(1,1).and.BC_face(2,1)%sort<0) ndyw=2
!!$  if (is_bc_wall(1,1).and.BC_face(2,2)%sort<0) nfyw=ny-1
!!$  if (is_bc_wall(1,2).and.BC_face(2,1)%sort<0) ndyw=2
!!$  if (is_bc_wall(1,2).and.BC_face(2,2)%sort<0) nfyw=ny-1

  ! New version by XG
  ! Wall points advanced everywhere

  ! Indices for wall boundary conditions
  ! ====================================
  ! This index is used to compute corners between wall BCs
  ! and other BCs (wall, free, etc) with coordinate transform (curvilinear)
  ! -> the problem is the computation of pressure and temperature gradients
  !    in parallel directions (1 direction in 2D curv and 2 directions in 3D curv)
  ! -> for example at imin wall BC, for the parallel direction j (y)
  !    * the gradients use centered second-order between ndy_imin and nfy_imin
  !    * the gradients use non-centered first-order at j=1 and/or j=ny (if they are corners)

  ! wall BCs at i=cste
  ! ------------------
  ! at imin: parallel direction j (ndy/nfy)
  ndy_imin=1
  nfy_imin=ny
  if (is_bc_wall(1,1).and.BC_face(2,1)%sort.le.0) ndy_imin=2
  if (is_bc_wall(1,1).and.BC_face(2,2)%sort.le.0) nfy_imin=ny-1
  ! at imax: parallel direction j (ndy/nfy)
  ndy_imax=1
  nfy_imax=ny
  if (is_bc_wall(1,2).and.BC_face(2,1)%sort.le.0) ndy_imax=2
  if (is_bc_wall(1,2).and.BC_face(2,2)%sort.le.0) nfy_imax=ny-1

  ! wall BCs at j=cste
  ! ------------------
  ! at jmin: parallel direction i (ndx/nfx)
  ndx_jmin=1
  nfx_jmin=nx
  if (is_bc_wall(2,1).and.BC_face(1,1)%sort.le.0) ndx_jmin=2
  if (is_bc_wall(2,1).and.BC_face(1,2)%sort.le.0) nfx_jmin=nx-1
  ! at jmax: parallel direction i (ndx/nfx)
  ndx_jmax=1
  nfx_jmax=nx
  if (is_bc_wall(2,2).and.BC_face(1,1)%sort.le.0) ndx_jmax=2
  if (is_bc_wall(2,2).and.BC_face(1,2)%sort.le.0) nfx_jmax=nx-1

end subroutine mpi_index_bounds
