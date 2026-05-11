!==============================================================================
subroutine grid_normals
!==============================================================================
  !> Computation of wall normals and BC parameters
  !> - curvilinear grid -
!==============================================================================
  use mod_flow ! for grid,BC, ...
  implicit none
  ! ---------------------------------------------------------------------------
  integer :: i,j,k
  real(wp) :: n2_eta,n2_ksi,n2_phi
  real(wp) :: gksi,geta,gphi,eeta_ephi,eksi_ephi,eksi_eeta,fe
  ! sign correction to have inwards wall normals
  real(wp) :: din,di(3)
  ! ---------------------------------------------------------------------------

  ! Determination of normals for BC imin (ksi=cste)
  ! ====================================
  if (BC_face(1,1)%sort.le.0) then     

     ! allocate arrays for BC normals
     ! ------------------------------
     allocate(nxn_imin(ny,nz),nyn_imin(ny,nz),nzn_imin(ny,nz))
     allocate(gksigeta_imin(ny))

     ! boundary normals along ksi
     ! --------------------------
     do k=1,nz
        do j=1,ny
           ! J²*||grad(ksi)||²
           n2_ksi=y_eta(1,j)**2+x_eta(1,j)**2
           ! BC normal components: J*grad(ksi)/J*||grad(ksi)||
           nxn_imin(j,k) =  y_eta(1,j)/sqrt(n2_ksi)
           nyn_imin(j,k) = -x_eta(1,j)/sqrt(n2_ksi)
           ! compute gksigeta for BC: -grad(eta).grad(ksi)/||grad(ksi)||²
           gksigeta_imin(j)=x_ksi(1,j)*x_eta(1,j)+y_ksi(1,j)*y_eta(1,j)
           gksigeta_imin(j)=-gksigeta_imin(j)/n2_ksi
           if (abs(gksigeta_imin(j))<1.e-16_wp) gksigeta_imin(j)=0.0_wp
        enddo
     enddo
     nzn_imin=0.0_wp

     if (BC_face(1,1)%sort==0) then

        ! compute components of n.dl along wall BC along wall BC
        ! ------------------------------------------------------
        allocate(nxndl_imin(1:ny),nyndl_imin(1:ny))

        ! determine correct_sign of wall normals
        ! --------------------------------------
        ! /!\ direction depends on (i,j) orientation
        !     NEEDS to set INWARDS normals for inlet

        ! vector pointing inwards (between first and second cells)
        di(1)=xc(2,1)-xc(1,1)
        di(2)=yc(2,1)-yc(1,1)
        ! scalar product with wall normal
        din=di(1)*nxn_imin(1,1)+di(2)*nyn_imin(1,1)
        ! sign
        sgn_imin=-din/abs(din)

        nxndl_imin=0.0_wp
        nyndl_imin=0.0_wp
        do j=1,ny
           nxndl_imin(j) =  y_eta(1,j)*sgn_imin
           nyndl_imin(j) = -x_eta(1,j)*sgn_imin
        enddo

        ! projection on wall tangent (to enforce adiabaticity)
        ! ----------------------------------------------------
        allocate(txeta_imin(ny1_v:ny2_v),tyeta_imin(ny1_v:ny2_v))

        do j=ndy_v1,nfy_v1
           txeta_imin(j)=x_eta_v(1,j)/(y_eta_v(1,j)**2+x_eta_v(1,j)**2)
           tyeta_imin(j)=y_eta_v(1,j)/(y_eta_v(1,j)**2+x_eta_v(1,j)**2)
        enddo

     endif

  endif

  ! Determination of normals for BC imax (ksi=cste)
  ! ====================================
  if (BC_face(1,2)%sort.le.0) then     

     ! allocate arrays for BC normals
     ! ------------------------------
     allocate(nxn_imax(ny,nz),nyn_imax(ny,nz),nzn_imax(ny,nz))
     allocate(gksigeta_imax(ny))

     ! boundary along ksi
     ! ------------------
     do k=1,nz
        do j=1,ny
           ! J²*||grad(ksi)||²
           n2_ksi=y_eta(nx,j)**2+x_eta(nx,j)**2
           ! BC normal components: J*grad(ksi)/J*||grad(ksi)||
           nxn_imax(j,k) =  y_eta(nx,j)/sqrt(n2_ksi)
           nyn_imax(j,k) = -x_eta(nx,j)/sqrt(n2_ksi)
           ! compute gksigeta for BC: -grad(eta).grad(ksi)/||grad(ksi)||²
           gksigeta_imax(j)=x_ksi(nx,j)*x_eta(nx,j)+y_ksi(nx,j)*y_eta(nx,j)
           gksigeta_imax(j)=-gksigeta_imax(j)/n2_ksi
           if (abs(gksigeta_imax(j))<1.e-16_wp) gksigeta_imax(j)=0.0_wp
        enddo
     enddo
     nzn_imax=0.0_wp

     if (BC_face(1,2)%sort==0) then     

        ! compute components of n.dl along wall BC
        ! ----------------------------------------
        allocate(nxndl_imax(ny),nyndl_imax(ny))

        ! determine correct_sign of wall normals
        ! --------------------------------------
        ! /!\ direction depends on (i,j) orientation
        !     NEEDS to set INWARDS normals for inlet

        ! vector pointing inwards (between first and second cells)
        di(1)=xc(nx,1)-xc(nx-1,1)
        di(2)=yc(nx,1)-yc(nx-1,1)
        ! scalar product with wall normal
        din=di(1)*nxn_imax(1,1)+di(2)*nyn_imax(1,1)
        ! sign
        sgn_imax=din/abs(din)

        nxndl_imax=0.0_wp
        nyndl_imax=0.0_wp
        do j=1,ny
           nxndl_imax(j) =  y_eta(nx,j)*sgn_imax
           nyndl_imax(j) = -x_eta(nx,j)*sgn_imax
        enddo

        ! projection on wall tangent (to enforce adiabaticity)
        ! ----------------------------------------------------
        allocate(txeta_imax(ny1_v:ny2_v),tyeta_imax(ny1_v:ny2_v))

        do j=ndy_v1,nfy_v1
           txeta_imax(j)=x_eta_v(nx,j)/(y_eta_v(nx,j)**2+x_eta_v(nx,j)**2)
           tyeta_imax(j)=y_eta_v(nx,j)/(y_eta_v(nx,j)**2+x_eta_v(nx,j)**2)
        enddo

     endif

  endif

  ! Determination of normals for BC jmin (eta=cste)
  ! ====================================
  if (BC_face(2,1)%sort.le.0) then     

     ! allocate arrays for BC normals
     ! ------------------------------
     allocate(nxn_jmin(nx,nz),nyn_jmin(nx,nz),nzn_jmin(nx,nz))
     allocate(gksigeta_jmin(nx))

     ! boundary along eta
     ! ------------------
     do k=1,nz
        do i=1,nx
           ! J²*||grad(eta)||²
           n2_eta=y_ksi(i,1)**2+x_ksi(i,1)**2
           ! BC normal components: J*grad(eta)/J*||grad(eta)||
           nxn_jmin(i,k) = -y_ksi(i,1)/sqrt(n2_eta)
           nyn_jmin(i,k) =  x_ksi(i,1)/sqrt(n2_eta)
           ! compute gksigeta for BC: -grad(ksi).grad(eta)/||grad(eta)||²
           gksigeta_jmin(i)=x_ksi(i,1)*x_eta(i,1)+y_ksi(i,1)*y_eta(i,1)
           gksigeta_jmin(i)=-gksigeta_jmin(i)/n2_eta
           if (abs(gksigeta_jmin(i))<1.e-16_wp) gksigeta_jmin(i)=0.0_wp
        enddo
     enddo
     nzn_jmin=0.0_wp

     if (BC_face(2,1)%sort==0) then

        ! compute components of n.dl along wall BC
        ! ----------------------------------------
        allocate(nxndl_jmin(nx),nyndl_jmin(nx))

        ! determine correct_sign of wall normals
        ! --------------------------------------
        ! /!\ direction depends on (i,j) orientation
        !     NEEDS to set INWARDS normals for inlet

        ! vector pointing inwards (between first and second cells)
        di(1)=xc(1,2)-xc(1,1)
        di(2)=yc(1,2)-yc(1,1)
        ! scalar product with wall normal
        din=di(1)*nxn_jmin(1,1)+di(2)*nyn_jmin(1,1)
        ! sign
        sgn_jmin=-din/abs(din)

        nxndl_jmin=0.0_wp
        nyndl_jmin=0.0_wp
        do i=1,nx
           nxndl_jmin(i) = -y_ksi(i,1)*sgn_jmin
           nyndl_jmin(i) =  x_ksi(i,1)*sgn_jmin
        enddo

        ! projection on wall tangent (to enforce adiabaticity)
        ! ----------------------------------------------------
        allocate(txksi_jmin(nx1_v:nx2_v),tyksi_jmin(nx1_v:nx2_v))

        do i=ndx_v1,nfx_v1
           txksi_jmin(i)=x_ksi_v(i,1)/(y_ksi_v(i,1)**2+x_ksi_v(i,1)**2)
           tyksi_jmin(i)=y_ksi_v(i,1)/(y_ksi_v(i,1)**2+x_ksi_v(i,1)**2)
        enddo

     endif

  endif

  ! Determination of normals for BC jmax (eta=cste)
  ! ====================================
  if (BC_face(2,2)%sort.le.0) then     

     ! allocate arrays for BC normals
     ! ------------------------------
     allocate(nxn_jmax(nx,nz),nyn_jmax(nx,nz),nzn_jmax(nx,nz))
     allocate(gksigeta_jmax(nx))

     ! boundary along eta
     ! ------------------
     do k=1,nz
        do i=1,nx
           ! J²*||grad(eta)||²
           n2_eta=y_ksi(i,ny)**2+x_ksi(i,ny)**2
           ! BC normal components: J*grad(eta)/J*||grad(eta)||
           nxn_jmax(i,k) = -y_ksi(i,ny)/sqrt(n2_eta)
           nyn_jmax(i,k) =  x_ksi(i,ny)/sqrt(n2_eta)
           ! compute gksigeta for BC: -grad(ksi).grad(eta)/||grad(eta)||²
           gksigeta_jmax(i)=x_ksi(i,ny)*x_eta(i,ny)+y_ksi(i,ny)*y_eta(i,ny)
           gksigeta_jmax(i)=-gksigeta_jmax(i)/n2_eta
           if (abs(gksigeta_jmax(i))<1.e-16_wp) gksigeta_jmax(i)=0.0_wp
        enddo
     enddo
     nzn_jmax=0.0_wp

     if (BC_face(2,2)%sort==0) then

        ! compute components of n.dl along wall BC
        ! ----------------------------------------
        allocate(nxndl_jmax(nx),nyndl_jmax(nx))

        ! determine correct_sign of wall normals
        ! --------------------------------------
        ! /!\ direction depends on (i,j) orientation
        !     NEEDS to set INWARDS normals for inlet

        ! vector pointing inwards (between first and second cells)
        di(1)=xc(1,ny)-xc(1,ny-1)
        di(2)=yc(1,ny)-yc(1,ny-1)
        ! scalar product with wall normal
        din=di(1)*nxn_jmax(1,1)+di(2)*nyn_jmax(1,1)
        ! sign
        sgn_jmax=din/abs(din)

        nxndl_jmax=0.0_wp
        nyndl_jmax=0.0_wp
        do i=1,nx
           nxndl_jmax(i) = -y_ksi(i,ny)*sgn_jmax
           nyndl_jmax(i) =  x_ksi(i,ny)*sgn_jmax
        enddo

        ! projection on wall tangent (to enforce adiabaticity)
        ! ----------------------------------------------------
        allocate(txksi_jmax(nx1_v:nx2_v),tyksi_jmax(nx1_v:nx2_v))

        do i=ndx_v1,nfx_v1
           txksi_jmax(i)=x_ksi_v(i,ny)/(y_ksi_v(i,ny)**2+x_ksi_v(i,ny)**2)
           tyksi_jmax(i)=y_ksi_v(i,ny)/(y_ksi_v(i,ny)**2+x_ksi_v(i,ny)**2)
        enddo

     endif

  endif

end subroutine grid_normals

