!===============================================================================
subroutine update_var
!===============================================================================
  !> Update conservative variables at next RK step + forcing/source terms
!===============================================================================
  use mod_flow         ! for: conservative variables
  use mod_time         ! for: irk,crk,deltat
  use mod_forcing_bulk ! for: CHAN cases
  implicit none
  ! ----------------------------------------------------------------------------
  integer  :: i,j,k
  real(wp) :: alpha
  ! ----------------------------------------------------------------------------

  ! Update variables
  ! ================
  if (is_dtlocal) then
     do k=1,nz
        do j=1,ny
           do i=1,nx
              rho_n(i,j,k)  = rho(i,j,k)  - dt_local(i,j,k)*crk(irk)*Krho(i,j,k)
              rhou_n(i,j,k) = rhou(i,j,k) - dt_local(i,j,k)*crk(irk)*Krhou(i,j,k)
              rhov_n(i,j,k) = rhov(i,j,k) - dt_local(i,j,k)*crk(irk)*Krhov(i,j,k)
              rhow_n(i,j,k) = rhow(i,j,k) - dt_local(i,j,k)*crk(irk)*Krhow(i,j,k)
              rhoe_n(i,j,k) = rhoe(i,j,k) - dt_local(i,j,k)*crk(irk)*Krhoe(i,j,k)
           enddo
        enddo
     enddo
  else
     alpha=deltat*crk(irk)

     do k=1,nz
        do j=1,ny
           do i=1,nx
              rho_n(i,j,k)  = rho(i,j,k)  - alpha*Krho(i,j,k)
              rhou_n(i,j,k) = rhou(i,j,k) - alpha*Krhou(i,j,k)
              rhov_n(i,j,k) = rhov(i,j,k) - alpha*Krhov(i,j,k)
              rhow_n(i,j,k) = rhow(i,j,k) - alpha*Krhow(i,j,k)
              rhoe_n(i,j,k) = rhoe(i,j,k) - alpha*Krhoe(i,j,k)
           enddo
        enddo
     enddo
  endif

  if (is_2D) rhow_n=0.0_wp

  ! Enforce mass-flow rate
  ! ======================
  if (is_forcing_bulk) then
     ! compute forcing term
     if (irk==nrk) call forcing_rhou
     ! update variables
     alpha=-alpha*forc_rhou
     do k=1,nz
        do j=1,ny
           do i=1,nx
              rhou_n(i,j,k) = rhou_n(i,j,k) + alpha
              rhoe_n(i,j,k) = rhoe_n(i,j,k) + alpha*uu(i,j,k)
           enddo
        enddo
     enddo
  endif

end subroutine update_var

!===============================================================================
subroutine update_varn_filter
!===============================================================================
  !> Update conservative variables after application of numerical dissipation
  !> * version to be used with filtering *
!===============================================================================
  use mod_flow         ! for: conservative variables
  use mod_time         ! for: irk,crk,deltat
  implicit none
  ! ----------------------------------------------------------------------------
  integer  :: i,j,k
  ! ----------------------------------------------------------------------------

  ! Update variables
  ! ================

  do k=1,nz
     do j=1,ny
        do i=1,nx
           rho_n(i,j,k)  = rho_n(i,j,k)  + Krho(i,j,k)
           rhou_n(i,j,k) = rhou_n(i,j,k) + Krhou(i,j,k)
           rhov_n(i,j,k) = rhov_n(i,j,k) + Krhov(i,j,k)
           rhow_n(i,j,k) = rhow_n(i,j,k) + Krhow(i,j,k)
           rhoe_n(i,j,k) = rhoe_n(i,j,k) + Krhoe(i,j,k)
        enddo
     enddo
  enddo

end subroutine update_varn_filter
