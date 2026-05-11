!=================================================================================
submodule (mod_filtering) smod_filtering_11pts
!=================================================================================
  !> author: XG
  !> date: January 2025
  !> submodule for filtering variables on 11-pt stencil
!=================================================================================
  use mod_flow

contains

  !==============================================================================
  module subroutine filtering_11pts
  !==============================================================================
    !> Apply filtering on 11-point stencils (+ boundaries)
    !> * old version without comput./comm. overlap *
  !==============================================================================
    implicit none
    ! ---------------------------------------------------------------------------
    integer :: i,j,k
    ! ---------------------------------------------------------------------------
    
    ! Filtering along i-direction
    ! ===========================
    
    ! BC at imin
    ! ----------
    if (is_boundary(1,1).and.(BC_face(1,1)%sort.ne.-6)) then
       ! no filter for i=1 & i=2 -> initialize array
       do j=1,ny
           Krho(1,j,:)=0.0_wp
          Krhou(1,j,:)=0.0_wp
          Krhov(1,j,:)=0.0_wp
          Krhow(1,j,:)=0.0_wp
          Krhoe(1,j,:)=0.0_wp
          
           Krho(2,j,:)=0.0_wp
          Krhou(2,j,:)=0.0_wp
          Krhov(2,j,:)=0.0_wp
          Krhow(2,j,:)=0.0_wp
          Krhoe(2,j,:)=0.0_wp
       enddo
       ! 4-th order centered filter
       i=3
       do k=1,nz
          do j=1,ny
             Krho(i,j,k) = d5(0)*rho_n(i,j,k)   &
                  + d5(1)*rho_n(i+1,j,k)+d5(2)*rho_n(i+2,j,k) &
                  + d5(1)*rho_n(i-1,j,k)+d5(2)*rho_n(i-2,j,k)
             Krhou(i,j,k)= d5(0)*rhou_n(i,j,k)   &
                  + d5(1)*rhou_n(i+1,j,k)+d5(2)*rhou_n(i+2,j,k) &
                  + d5(1)*rhou_n(i-1,j,k)+d5(2)*rhou_n(i-2,j,k)
             Krhov(i,j,k)= d5(0)*rhov_n(i,j,k)   &
                  + d5(1)*rhov_n(i+1,j,k)+d5(2)*rhov_n(i+2,j,k) &
                  + d5(1)*rhov_n(i-1,j,k)+d5(2)*rhov_n(i-2,j,k)
             Krhow(i,j,k)= d5(0)*rhow_n(i,j,k)   &
                  + d5(1)*rhow_n(i+1,j,k)+d5(2)*rhow_n(i+2,j,k) &
                  + d5(1)*rhow_n(i-1,j,k)+d5(2)*rhow_n(i-2,j,k)
             Krhoe(i,j,k)= d5(0)*rhoe_n(i,j,k)   &
                  + d5(1)*rhoe_n(i+1,j,k)+d5(2)*rhoe_n(i+2,j,k) &
                  + d5(1)*rhoe_n(i-1,j,k)+d5(2)*rhoe_n(i-2,j,k)
          enddo
       enddo
       ! 6-th order centered filter
       i=4
       do k=1,nz
          do j=1,ny
             Krho(i,j,k) = d7(0)*rho_n(i,j,k)   &
                  + d7(1)*rho_n(i+1,j,k)+d7(2)*rho_n(i+2,j,k)+d7(3)*rho_n(i+3,j,k) &
                  + d7(1)*rho_n(i-1,j,k)+d7(2)*rho_n(i-2,j,k)+d7(3)*rho_n(i-3,j,k)
             Krhou(i,j,k)= d7(0)*rhou_n(i,j,k)   &
                  + d7(1)*rhou_n(i+1,j,k)+d7(2)*rhou_n(i+2,j,k)+d7(3)*rhou_n(i+3,j,k) &
                  + d7(1)*rhou_n(i-1,j,k)+d7(2)*rhou_n(i-2,j,k)+d7(3)*rhou_n(i-3,j,k)
             Krhov(i,j,k)= d7(0)*rhov_n(i,j,k)   &
                  + d7(1)*rhov_n(i+1,j,k)+d7(2)*rhov_n(i+2,j,k)+d7(3)*rhov_n(i+3,j,k) &
                  + d7(1)*rhov_n(i-1,j,k)+d7(2)*rhov_n(i-2,j,k)+d7(3)*rhov_n(i-3,j,k)
             Krhow(i,j,k)= d7(0)*rhow_n(i,j,k)   &
                  + d7(1)*rhow_n(i+1,j,k)+d7(2)*rhow_n(i+2,j,k)+d7(3)*rhow_n(i+3,j,k) &
                  + d7(1)*rhow_n(i-1,j,k)+d7(2)*rhow_n(i-2,j,k)+d7(3)*rhow_n(i-3,j,k)
             Krhoe(i,j,k)= d7(0)*rhoe_n(i,j,k)   &
                  + d7(1)*rhoe_n(i+1,j,k)+d7(2)*rhoe_n(i+2,j,k)+d7(3)*rhoe_n(i+3,j,k) &
                  + d7(1)*rhoe_n(i-1,j,k)+d7(2)*rhoe_n(i-2,j,k)+d7(3)*rhoe_n(i-3,j,k)
          enddo
       enddo
       ! 8-th order centered filter
       i=5
       do k=1,nz
          do j=1,ny
             Krho(i,j,k) = d9(0)*rho_n(i,j,k)   &
                  + d9(1)*rho_n(i+1,j,k)+d9(2)*rho_n(i+2,j,k)+d9(3)*rho_n(i+3,j,k)+d9(4)*rho_n(i+4,j,k) &
                  + d9(1)*rho_n(i-1,j,k)+d9(2)*rho_n(i-2,j,k)+d9(3)*rho_n(i-3,j,k)+d9(4)*rho_n(i-4,j,k)
             Krhou(i,j,k)= d9(0)*rhou_n(i,j,k)   &
                  + d9(1)*rhou_n(i+1,j,k)+d9(2)*rhou_n(i+2,j,k)+d9(3)*rhou_n(i+3,j,k)+d9(4)*rhou_n(i+4,j,k) &
                  + d9(1)*rhou_n(i-1,j,k)+d9(2)*rhou_n(i-2,j,k)+d9(3)*rhou_n(i-3,j,k)+d9(4)*rhou_n(i-4,j,k)
             Krhov(i,j,k)= d9(0)*rhov_n(i,j,k)   &
                  + d9(1)*rhov_n(i+1,j,k)+d9(2)*rhov_n(i+2,j,k)+d9(3)*rhov_n(i+3,j,k)+d9(4)*rhov_n(i+4,j,k) &
                  + d9(1)*rhov_n(i-1,j,k)+d9(2)*rhov_n(i-2,j,k)+d9(3)*rhov_n(i-3,j,k)+d9(4)*rhov_n(i-4,j,k)
             Krhow(i,j,k)= d9(0)*rhow_n(i,j,k)   &
                  + d9(1)*rhow_n(i+1,j,k)+d9(2)*rhow_n(i+2,j,k)+d9(3)*rhow_n(i+3,j,k)+d9(4)*rhow_n(i+4,j,k) &
                  + d9(1)*rhow_n(i-1,j,k)+d9(2)*rhow_n(i-2,j,k)+d9(3)*rhow_n(i-3,j,k)+d9(4)*rhow_n(i-4,j,k)
             Krhoe(i,j,k)= d9(0)*rhoe_n(i,j,k)   &
                  + d9(1)*rhoe_n(i+1,j,k)+d9(2)*rhoe_n(i+2,j,k)+d9(3)*rhoe_n(i+3,j,k)+d9(4)*rhoe_n(i+4,j,k) &
                  + d9(1)*rhoe_n(i-1,j,k)+d9(2)*rhoe_n(i-2,j,k)+d9(3)*rhoe_n(i-3,j,k)+d9(4)*rhoe_n(i-4,j,k)
          enddo
       enddo
    endif

    ! Interior points
    ! ---------------
    ! 10-th order centered filter
    do k=1,nz
       do j=1,ny
          do i=ndx,nfx
             Krho(i,j,k) = d11(0)*rho_n(i,j,k) &
                  + d11(1)*( rho_n(i+1,j,k)+rho_n(i-1,j,k) )&
                  + d11(2)*( rho_n(i+2,j,k)+rho_n(i-2,j,k) )&
                  + d11(3)*( rho_n(i+3,j,k)+rho_n(i-3,j,k) )&
                  + d11(4)*( rho_n(i+4,j,k)+rho_n(i-4,j,k) )&
                  + d11(5)*( rho_n(i+5,j,k)+rho_n(i-5,j,k) )

             Krhou(i,j,k)= d11(0)*rhou_n(i,j,k) &
                  + d11(1)*( rhou_n(i+1,j,k)+rhou_n(i-1,j,k) )&
                  + d11(2)*( rhou_n(i+2,j,k)+rhou_n(i-2,j,k) )&
                  + d11(3)*( rhou_n(i+3,j,k)+rhou_n(i-3,j,k) )&
                  + d11(4)*( rhou_n(i+4,j,k)+rhou_n(i-4,j,k) )&
                  + d11(5)*( rhou_n(i+5,j,k)+rhou_n(i-5,j,k) )

             Krhov(i,j,k)= d11(0)*rhov_n(i,j,k) &
                  + d11(1)*( rhov_n(i+1,j,k)+rhov_n(i-1,j,k) )&
                  + d11(2)*( rhov_n(i+2,j,k)+rhov_n(i-2,j,k) )&
                  + d11(3)*( rhov_n(i+3,j,k)+rhov_n(i-3,j,k) )&
                  + d11(4)*( rhov_n(i+4,j,k)+rhov_n(i-4,j,k) )&
                  + d11(5)*( rhov_n(i+5,j,k)+rhov_n(i-5,j,k) )

             Krhow(i,j,k)= d11(0)*rhow_n(i,j,k) &
                  + d11(1)*( rhow_n(i+1,j,k)+rhow_n(i-1,j,k) )&
                  + d11(2)*( rhow_n(i+2,j,k)+rhow_n(i-2,j,k) )&
                  + d11(3)*( rhow_n(i+3,j,k)+rhow_n(i-3,j,k) )&
                  + d11(4)*( rhow_n(i+4,j,k)+rhow_n(i-4,j,k) )&
                  + d11(5)*( rhow_n(i+5,j,k)+rhow_n(i-5,j,k) )

             Krhoe(i,j,k)= d11(0)*rhoe_n(i,j,k) &
                  + d11(1)*( rhoe_n(i+1,j,k)+rhoe_n(i-1,j,k) )&
                  + d11(2)*( rhoe_n(i+2,j,k)+rhoe_n(i-2,j,k) )&
                  + d11(3)*( rhoe_n(i+3,j,k)+rhoe_n(i-3,j,k) )&
                  + d11(4)*( rhoe_n(i+4,j,k)+rhoe_n(i-4,j,k) )&
                  + d11(5)*( rhoe_n(i+5,j,k)+rhoe_n(i-5,j,k) )
          enddo
       enddo
    enddo

    ! BC at imax
    ! ----------
    if (is_boundary(1,2).and.(BC_face(1,2)%sort.ne.-6)) then
       ! 8-th order centered filter
       i=nx-4
       do k=1,nz
          do j=1,ny
             Krho(i,j,k) = d9(0)*rho_n(i,j,k)   &
                  + d9(1)*rho_n(i+1,j,k)+d9(2)*rho_n(i+2,j,k)+d9(3)*rho_n(i+3,j,k)+d9(4)*rho_n(i+4,j,k) &
                  + d9(1)*rho_n(i-1,j,k)+d9(2)*rho_n(i-2,j,k)+d9(3)*rho_n(i-3,j,k)+d9(4)*rho_n(i-4,j,k)
             Krhou(i,j,k)= d9(0)*rhou_n(i,j,k)   &
                  + d9(1)*rhou_n(i+1,j,k)+d9(2)*rhou_n(i+2,j,k)+d9(3)*rhou_n(i+3,j,k)+d9(4)*rhou_n(i+4,j,k) &
                  + d9(1)*rhou_n(i-1,j,k)+d9(2)*rhou_n(i-2,j,k)+d9(3)*rhou_n(i-3,j,k)+d9(4)*rhou_n(i-4,j,k)
             Krhov(i,j,k)= d9(0)*rhov_n(i,j,k)   &
                  + d9(1)*rhov_n(i+1,j,k)+d9(2)*rhov_n(i+2,j,k)+d9(3)*rhov_n(i+3,j,k)+d9(4)*rhov_n(i+4,j,k) &
                  + d9(1)*rhov_n(i-1,j,k)+d9(2)*rhov_n(i-2,j,k)+d9(3)*rhov_n(i-3,j,k)+d9(4)*rhov_n(i-4,j,k)
             Krhow(i,j,k)= d9(0)*rhow_n(i,j,k)   &
                  + d9(1)*rhow_n(i+1,j,k)+d9(2)*rhow_n(i+2,j,k)+d9(3)*rhow_n(i+3,j,k)+d9(4)*rhow_n(i+4,j,k) &
                  + d9(1)*rhow_n(i-1,j,k)+d9(2)*rhow_n(i-2,j,k)+d9(3)*rhow_n(i-3,j,k)+d9(4)*rhow_n(i-4,j,k)
             Krhoe(i,j,k)= d9(0)*rhoe_n(i,j,k)   &
                  + d9(1)*rhoe_n(i+1,j,k)+d9(2)*rhoe_n(i+2,j,k)+d9(3)*rhoe_n(i+3,j,k)+d9(4)*rhoe_n(i+4,j,k) &
                  + d9(1)*rhoe_n(i-1,j,k)+d9(2)*rhoe_n(i-2,j,k)+d9(3)*rhoe_n(i-3,j,k)+d9(4)*rhoe_n(i-4,j,k)
          enddo
       enddo
       ! 6-th order centered filter
       i=nx-3
       do k=1,nz
          do j=1,ny
             Krho(i,j,k) = d7(0)*rho_n(i,j,k)   &
                  + d7(1)*rho_n(i+1,j,k)+d7(2)*rho_n(i+2,j,k)+d7(3)*rho_n(i+3,j,k) &
                  + d7(1)*rho_n(i-1,j,k)+d7(2)*rho_n(i-2,j,k)+d7(3)*rho_n(i-3,j,k)
             Krhou(i,j,k)= d7(0)*rhou_n(i,j,k)   &
                  + d7(1)*rhou_n(i+1,j,k)+d7(2)*rhou_n(i+2,j,k)+d7(3)*rhou_n(i+3,j,k) &
                  + d7(1)*rhou_n(i-1,j,k)+d7(2)*rhou_n(i-2,j,k)+d7(3)*rhou_n(i-3,j,k)
             Krhov(i,j,k)= d7(0)*rhov_n(i,j,k)   &
                  + d7(1)*rhov_n(i+1,j,k)+d7(2)*rhov_n(i+2,j,k)+d7(3)*rhov_n(i+3,j,k) &
                  + d7(1)*rhov_n(i-1,j,k)+d7(2)*rhov_n(i-2,j,k)+d7(3)*rhov_n(i-3,j,k)
             Krhow(i,j,k)= d7(0)*rhow_n(i,j,k)   &
                  + d7(1)*rhow_n(i+1,j,k)+d7(2)*rhow_n(i+2,j,k)+d7(3)*rhow_n(i+3,j,k) &
                  + d7(1)*rhow_n(i-1,j,k)+d7(2)*rhow_n(i-2,j,k)+d7(3)*rhow_n(i-3,j,k)
             Krhoe(i,j,k)= d7(0)*rhoe_n(i,j,k)   &
                  + d7(1)*rhoe_n(i+1,j,k)+d7(2)*rhoe_n(i+2,j,k)+d7(3)*rhoe_n(i+3,j,k) &
                  + d7(1)*rhoe_n(i-1,j,k)+d7(2)*rhoe_n(i-2,j,k)+d7(3)*rhoe_n(i-3,j,k)
          enddo
       enddo
       ! 4-th order centered filter
       i=nx-2
       do k=1,nz
          do j=1,ny
             Krho(i,j,k) = d5(0)*rho_n(i,j,k)   &
                  + d5(1)*rho_n(i+1,j,k)+d5(2)*rho_n(i+2,j,k) &
                  + d5(1)*rho_n(i-1,j,k)+d5(2)*rho_n(i-2,j,k)
             Krhou(i,j,k)= d5(0)*rhou_n(i,j,k)   &
                  + d5(1)*rhou_n(i+1,j,k)+d5(2)*rhou_n(i+2,j,k) &
                  + d5(1)*rhou_n(i-1,j,k)+d5(2)*rhou_n(i-2,j,k)
             Krhov(i,j,k)= d5(0)*rhov_n(i,j,k)   &
                  + d5(1)*rhov_n(i+1,j,k)+d5(2)*rhov_n(i+2,j,k) &
                  + d5(1)*rhov_n(i-1,j,k)+d5(2)*rhov_n(i-2,j,k)
             Krhow(i,j,k)= d5(0)*rhow_n(i,j,k)   &
                  + d5(1)*rhow_n(i+1,j,k)+d5(2)*rhow_n(i+2,j,k) &
                  + d5(1)*rhow_n(i-1,j,k)+d5(2)*rhow_n(i-2,j,k)
             Krhoe(i,j,k)= d5(0)*rhoe_n(i,j,k)   &
                  + d5(1)*rhoe_n(i+1,j,k)+d5(2)*rhoe_n(i+2,j,k) &
                  + d5(1)*rhoe_n(i-1,j,k)+d5(2)*rhoe_n(i-2,j,k)
          enddo
       enddo
       ! no filter for i=nx-1 & i=nx -> initialize array
       do j=1,ny
           Krho(nx-1,j,:)=0.0_wp
          Krhou(nx-1,j,:)=0.0_wp
          Krhov(nx-1,j,:)=0.0_wp
          Krhow(nx-1,j,:)=0.0_wp
          Krhoe(nx-1,j,:)=0.0_wp
          
           Krho(nx,j,:)=0.0_wp
          Krhou(nx,j,:)=0.0_wp
          Krhov(nx,j,:)=0.0_wp
          Krhow(nx,j,:)=0.0_wp
          Krhoe(nx,j,:)=0.0_wp
       enddo
    endif
    
    ! Filtering along j-direction
    ! ===========================
    
    ! BC at jmin
    ! ----------
    if (is_boundary(2,1).and.(BC_face(2,1)%sort.ne.-6)) then
       ! no filter for j=1 & j=2
       
       ! 4-th order centered filter
       j=3
       do k=1,nz
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d5(0)*rho_n(i,j,k)   &
                  + d5(1)*rho_n(i,j+1,k)+d5(2)*rho_n(i,j+2,k) &
                  + d5(1)*rho_n(i,j-1,k)+d5(2)*rho_n(i,j-2,k)
             Krhou(i,j,k)= Krhou(i,j,k)  +d5(0)*rhou_n(i,j,k)   &
                  + d5(1)*rhou_n(i,j+1,k)+d5(2)*rhou_n(i,j+2,k) &
                  + d5(1)*rhou_n(i,j-1,k)+d5(2)*rhou_n(i,j-2,k)
             Krhov(i,j,k)= Krhov(i,j,k)  +d5(0)*rhov_n(i,j,k)   &
                  + d5(1)*rhov_n(i,j+1,k)+d5(2)*rhov_n(i,j+2,k) &
                  + d5(1)*rhov_n(i,j-1,k)+d5(2)*rhov_n(i,j-2,k)
             Krhow(i,j,k)= Krhow(i,j,k)  +d5(0)*rhow_n(i,j,k)   &
                  + d5(1)*rhow_n(i,j+1,k)+d5(2)*rhow_n(i,j+2,k) &
                  + d5(1)*rhow_n(i,j-1,k)+d5(2)*rhow_n(i,j-2,k)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d5(0)*rhoe_n(i,j,k)   &
                  + d5(1)*rhoe_n(i,j+1,k)+d5(2)*rhoe_n(i,j+2,k) &
                  + d5(1)*rhoe_n(i,j-1,k)+d5(2)*rhoe_n(i,j-2,k)
          enddo
       enddo
       ! 6-th order centered filter
       j=4
       do k=1,nz
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d7(0)*rho_n(i,j,k)   &
                  + d7(1)*rho_n(i,j+1,k)+d7(2)*rho_n(i,j+2,k)+d7(3)*rho_n(i,j+3,k) &
                  + d7(1)*rho_n(i,j-1,k)+d7(2)*rho_n(i,j-2,k)+d7(3)*rho_n(i,j-3,k)
             Krhou(i,j,k)= Krhou(i,j,k)  +d7(0)*rhou_n(i,j,k)   &
                  + d7(1)*rhou_n(i,j+1,k)+d7(2)*rhou_n(i,j+2,k)+d7(3)*rhou_n(i,j+3,k) &
                  + d7(1)*rhou_n(i,j-1,k)+d7(2)*rhou_n(i,j-2,k)+d7(3)*rhou_n(i,j-3,k)
             Krhov(i,j,k)= Krhov(i,j,k)  +d7(0)*rhov_n(i,j,k)   &
                  + d7(1)*rhov_n(i,j+1,k)+d7(2)*rhov_n(i,j+2,k)+d7(3)*rhov_n(i,j+3,k) &
                  + d7(1)*rhov_n(i,j-1,k)+d7(2)*rhov_n(i,j-2,k)+d7(3)*rhov_n(i,j-3,k)
             Krhow(i,j,k)= Krhow(i,j,k)  +d7(0)*rhow_n(i,j,k)   &
                  + d7(1)*rhow_n(i,j+1,k)+d7(2)*rhow_n(i,j+2,k)+d7(3)*rhow_n(i,j+3,k) &
                  + d7(1)*rhow_n(i,j-1,k)+d7(2)*rhow_n(i,j-2,k)+d7(3)*rhow_n(i,j-3,k)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d7(0)*rhoe_n(i,j,k)   &
                  + d7(1)*rhoe_n(i,j+1,k)+d7(2)*rhoe_n(i,j+2,k)+d7(3)*rhoe_n(i,j+3,k) &
                  + d7(1)*rhoe_n(i,j-1,k)+d7(2)*rhoe_n(i,j-2,k)+d7(3)*rhoe_n(i,j-3,k)
          enddo
       enddo
       ! 8-th order centered filter
       j=5
       do k=1,nz
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d9(0)*rho_n(i,j,k)   &
                  + d9(1)*rho_n(i,j+1,k)+d9(2)*rho_n(i,j+2,k)+d9(3)*rho_n(i,j+3,k)+d9(4)*rho_n(i,j+4,k) &
                  + d9(1)*rho_n(i,j-1,k)+d9(2)*rho_n(i,j-2,k)+d9(3)*rho_n(i,j-3,k)+d9(4)*rho_n(i,j-4,k)
             Krhou(i,j,k)= Krhou(i,j,k)  +d9(0)*rhou_n(i,j,k)   &
                  + d9(1)*rhou_n(i,j+1,k)+d9(2)*rhou_n(i,j+2,k)+d9(3)*rhou_n(i,j+3,k)+d9(4)*rhou_n(i,j+4,k) &
                  + d9(1)*rhou_n(i,j-1,k)+d9(2)*rhou_n(i,j-2,k)+d9(3)*rhou_n(i,j-3,k)+d9(4)*rhou_n(i,j-4,k)
             Krhov(i,j,k)= Krhov(i,j,k)  +d9(0)*rhov_n(i,j,k)   &
                  + d9(1)*rhov_n(i,j+1,k)+d9(2)*rhov_n(i,j+2,k)+d9(3)*rhov_n(i,j+3,k)+d9(4)*rhov_n(i,j+4,k) &
                  + d9(1)*rhov_n(i,j-1,k)+d9(2)*rhov_n(i,j-2,k)+d9(3)*rhov_n(i,j-3,k)+d9(4)*rhov_n(i,j-4,k)
             Krhow(i,j,k)= Krhow(i,j,k)  +d9(0)*rhow_n(i,j,k)   &
                  + d9(1)*rhow_n(i,j+1,k)+d9(2)*rhow_n(i,j+2,k)+d9(3)*rhow_n(i,j+3,k)+d9(4)*rhow_n(i,j+4,k) &
                  + d9(1)*rhow_n(i,j-1,k)+d9(2)*rhow_n(i,j-2,k)+d9(3)*rhow_n(i,j-3,k)+d9(4)*rhow_n(i,j-4,k)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d9(0)*rhoe_n(i,j,k)   &
                  + d9(1)*rhoe_n(i,j+1,k)+d9(2)*rhoe_n(i,j+2,k)+d9(3)*rhoe_n(i,j+3,k)+d9(4)*rhoe_n(i,j+4,k) &
                  + d9(1)*rhoe_n(i,j-1,k)+d9(2)*rhoe_n(i,j-2,k)+d9(3)*rhoe_n(i,j-3,k)+d9(4)*rhoe_n(i,j-4,k)
          enddo
       enddo
    endif

    ! Interior points
    ! ---------------
    ! 10-th order centered filter
    do k=1,nz
       do j=ndy,nfy
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  + d11(0)*rho_n(i,j,k) &
                  + d11(1)*( rho_n(i,j+1,k)+rho_n(i,j-1,k) )&
                  + d11(2)*( rho_n(i,j+2,k)+rho_n(i,j-2,k) )&
                  + d11(3)*( rho_n(i,j+3,k)+rho_n(i,j-3,k) )&
                  + d11(4)*( rho_n(i,j+4,k)+rho_n(i,j-4,k) )&
                  + d11(5)*( rho_n(i,j+5,k)+rho_n(i,j-5,k) )

             Krhou(i,j,k)= Krhou(i,j,k)  + d11(0)*rhou_n(i,j,k) &
                  + d11(1)*( rhou_n(i,j+1,k)+rhou_n(i,j-1,k) )&
                  + d11(2)*( rhou_n(i,j+2,k)+rhou_n(i,j-2,k) )&
                  + d11(3)*( rhou_n(i,j+3,k)+rhou_n(i,j-3,k) )&
                  + d11(4)*( rhou_n(i,j+4,k)+rhou_n(i,j-4,k) )&
                  + d11(5)*( rhou_n(i,j+5,k)+rhou_n(i,j-5,k) )

             Krhov(i,j,k)= Krhov(i,j,k)  + d11(0)*rhov_n(i,j,k) &
                  + d11(1)*( rhov_n(i,j+1,k)+rhov_n(i,j-1,k) )&
                  + d11(2)*( rhov_n(i,j+2,k)+rhov_n(i,j-2,k) )&
                  + d11(3)*( rhov_n(i,j+3,k)+rhov_n(i,j-3,k) )&
                  + d11(4)*( rhov_n(i,j+4,k)+rhov_n(i,j-4,k) )&
                  + d11(5)*( rhov_n(i,j+5,k)+rhov_n(i,j-5,k) )

             Krhow(i,j,k)= Krhow(i,j,k)  + d11(0)*rhow_n(i,j,k) &
                  + d11(1)*( rhow_n(i,j+1,k)+rhow_n(i,j-1,k) )&
                  + d11(2)*( rhow_n(i,j+2,k)+rhow_n(i,j-2,k) )&
                  + d11(3)*( rhow_n(i,j+3,k)+rhow_n(i,j-3,k) )&
                  + d11(4)*( rhow_n(i,j+4,k)+rhow_n(i,j-4,k) )&
                  + d11(5)*( rhow_n(i,j+5,k)+rhow_n(i,j-5,k) )

             Krhoe(i,j,k)= Krhoe(i,j,k)  + d11(0)*rhoe_n(i,j,k) &
                  + d11(1)*( rhoe_n(i,j+1,k)+rhoe_n(i,j-1,k) )&
                  + d11(2)*( rhoe_n(i,j+2,k)+rhoe_n(i,j-2,k) )&
                  + d11(3)*( rhoe_n(i,j+3,k)+rhoe_n(i,j-3,k) )&
                  + d11(4)*( rhoe_n(i,j+4,k)+rhoe_n(i,j-4,k) )&
                  + d11(5)*( rhoe_n(i,j+5,k)+rhoe_n(i,j-5,k) )
          enddo
       enddo
    enddo

    ! BC at jmax
    ! ----------
    if (is_boundary(2,2).and.(BC_face(2,2)%sort.ne.-6)) then
       ! 8-th order centered filter
       j=ny-4
       do k=1,nz
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d9(0)*rho_n(i,j,k)   &
                  + d9(1)*rho_n(i,j+1,k)+d9(2)*rho_n(i,j+2,k)+d9(3)*rho_n(i,j+3,k)+d9(4)*rho_n(i,j+4,k) &
                  + d9(1)*rho_n(i,j-1,k)+d9(2)*rho_n(i,j-2,k)+d9(3)*rho_n(i,j-3,k)+d9(4)*rho_n(i,j-4,k)
             Krhou(i,j,k)= Krhou(i,j,k)  +d9(0)*rhou_n(i,j,k)   &
                  + d9(1)*rhou_n(i,j+1,k)+d9(2)*rhou_n(i,j+2,k)+d9(3)*rhou_n(i,j+3,k)+d9(4)*rhou_n(i,j+4,k) &
                  + d9(1)*rhou_n(i,j-1,k)+d9(2)*rhou_n(i,j-2,k)+d9(3)*rhou_n(i,j-3,k)+d9(4)*rhou_n(i,j-4,k)
             Krhov(i,j,k)= Krhov(i,j,k)  +d9(0)*rhov_n(i,j,k)   &
                  + d9(1)*rhov_n(i,j+1,k)+d9(2)*rhov_n(i,j+2,k)+d9(3)*rhov_n(i,j+3,k)+d9(4)*rhov_n(i,j+4,k) &
                  + d9(1)*rhov_n(i,j-1,k)+d9(2)*rhov_n(i,j-2,k)+d9(3)*rhov_n(i,j-3,k)+d9(4)*rhov_n(i,j-4,k)
             Krhow(i,j,k)= Krhow(i,j,k)  +d9(0)*rhow_n(i,j,k)   &
                  + d9(1)*rhow_n(i,j+1,k)+d9(2)*rhow_n(i,j+2,k)+d9(3)*rhow_n(i,j+3,k)+d9(4)*rhow_n(i,j+4,k) &
                  + d9(1)*rhow_n(i,j-1,k)+d9(2)*rhow_n(i,j-2,k)+d9(3)*rhow_n(i,j-3,k)+d9(4)*rhow_n(i,j-4,k)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d9(0)*rhoe_n(i,j,k)   &
                  + d9(1)*rhoe_n(i,j+1,k)+d9(2)*rhoe_n(i,j+2,k)+d9(3)*rhoe_n(i,j+3,k)+d9(4)*rhoe_n(i,j+4,k) &
                  + d9(1)*rhoe_n(i,j-1,k)+d9(2)*rhoe_n(i,j-2,k)+d9(3)*rhoe_n(i,j-3,k)+d9(4)*rhoe_n(i,j-4,k)
          enddo
       enddo
       ! 6-th order centered filter
       j=ny-3
       do k=1,nz
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d7(0)*rho_n(i,j,k)   &
                  + d7(1)*rho_n(i,j+1,k)+d7(2)*rho_n(i,j+2,k)+d7(3)*rho_n(i,j+3,k) &
                  + d7(1)*rho_n(i,j-1,k)+d7(2)*rho_n(i,j-2,k)+d7(3)*rho_n(i,j-3,k)
             Krhou(i,j,k)= Krhou(i,j,k)  +d7(0)*rhou_n(i,j,k)   &
                  + d7(1)*rhou_n(i,j+1,k)+d7(2)*rhou_n(i,j+2,k)+d7(3)*rhou_n(i,j+3,k) &
                  + d7(1)*rhou_n(i,j-1,k)+d7(2)*rhou_n(i,j-2,k)+d7(3)*rhou_n(i,j-3,k)
             Krhov(i,j,k)= Krhov(i,j,k)  +d7(0)*rhov_n(i,j,k)   &
                  + d7(1)*rhov_n(i,j+1,k)+d7(2)*rhov_n(i,j+2,k)+d7(3)*rhov_n(i,j+3,k) &
                  + d7(1)*rhov_n(i,j-1,k)+d7(2)*rhov_n(i,j-2,k)+d7(3)*rhov_n(i,j-3,k)
             Krhow(i,j,k)= Krhow(i,j,k)  +d7(0)*rhow_n(i,j,k)   &
                  + d7(1)*rhow_n(i,j+1,k)+d7(2)*rhow_n(i,j+2,k)+d7(3)*rhow_n(i,j+3,k) &
                  + d7(1)*rhow_n(i,j-1,k)+d7(2)*rhow_n(i,j-2,k)+d7(3)*rhow_n(i,j-3,k)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d7(0)*rhoe_n(i,j,k)   &
                  + d7(1)*rhoe_n(i,j+1,k)+d7(2)*rhoe_n(i,j+2,k)+d7(3)*rhoe_n(i,j+3,k) &
                  + d7(1)*rhoe_n(i,j-1,k)+d7(2)*rhoe_n(i,j-2,k)+d7(3)*rhoe_n(i,j-3,k)
          enddo
       enddo
       ! 4-th order centered filter
       j=ny-2
       do k=1,nz
          do i=1,nx
             Krho(i,j,k)= Krho(i,j,k)  +d5(0)*rho_n(i,j,k)   &
                  + d5(1)*rho_n(i,j+1,k)+d5(2)*rho_n(i,j+2,k) &
                  + d5(1)*rho_n(i,j-1,k)+d5(2)*rho_n(i,j-2,k)
             Krhou(i,j,k)= Krhou(i,j,k)  +d5(0)*rhou_n(i,j,k)   &
                  + d5(1)*rhou_n(i,j+1,k)+d5(2)*rhou_n(i,j+2,k) &
                  + d5(1)*rhou_n(i,j-1,k)+d5(2)*rhou_n(i,j-2,k)
             Krhov(i,j,k)= Krhov(i,j,k)  +d5(0)*rhov_n(i,j,k)   &
                  + d5(1)*rhov_n(i,j+1,k)+d5(2)*rhov_n(i,j+2,k) &
                  + d5(1)*rhov_n(i,j-1,k)+d5(2)*rhov_n(i,j-2,k)
             Krhow(i,j,k)= Krhow(i,j,k)  +d5(0)*rhow_n(i,j,k)   &
                  + d5(1)*rhow_n(i,j+1,k)+d5(2)*rhow_n(i,j+2,k) &
                  + d5(1)*rhow_n(i,j-1,k)+d5(2)*rhow_n(i,j-2,k)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d5(0)*rhoe_n(i,j,k)   &
                  + d5(1)*rhoe_n(i,j+1,k)+d5(2)*rhoe_n(i,j+2,k) &
                  + d5(1)*rhoe_n(i,j-1,k)+d5(2)*rhoe_n(i,j-2,k)
          enddo
       enddo
       ! no filter for j=ny-1 & j=ny
    endif

    !****************
    if (is_2D) return
    !****************
    
    ! Filtering along k-direction
    ! ===========================
    
    ! BC at kmin
    ! ----------
    if (is_boundary(3,1).and.(BC_face(3,1)%sort.ne.-6)) then
       ! no filter for k=1 
       ! 2nd order centered filter
       k=2
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d3(0)*rho_n(i,j,k)   &
                  + d3(1)*rho_n(i,j,k+1)+d3(1)*rho_n(i,j,k-1)
             Krhou(i,j,k)= Krhou(i,j,k)  +d3(0)*rhou_n(i,j,k)   &
                  + d3(1)*rhou_n(i,j,k+1)+d3(1)*rhou_n(i,j,k-1)
             Krhov(i,j,k)= Krhov(i,j,k)  +d3(0)*rhov_n(i,j,k)   &
                  + d3(1)*rhov_n(i,j,k+1)+d3(1)*rhov_n(i,j,k-1)
             Krhow(i,j,k)= Krhow(i,j,k)  +d3(0)*rhow_n(i,j,k)   &
                  + d3(1)*rhow_n(i,j,k+1)+d3(1)*rhow_n(i,j,k-1)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d3(0)*rhoe_n(i,j,k)   &
                  + d3(1)*rhoe_n(i,j,k+1)+d3(1)*rhoe_n(i,j,k-1)
          enddo
       enddo
       ! 4-th order centered filter
       k=3
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d5(0)*rho_n(i,j,k)   &
                  + d5(1)*rho_n(i,j,k+1)+d5(2)*rho_n(i,j,k+2) &
                  + d5(1)*rho_n(i,j,k-1)+d5(2)*rho_n(i,j,k-2)
             Krhou(i,j,k)= Krhou(i,j,k)  +d5(0)*rhou_n(i,j,k)   &
                  + d5(1)*rhou_n(i,j,k+1)+d5(2)*rhou_n(i,j,k+2) &
                  + d5(1)*rhou_n(i,j,k-1)+d5(2)*rhou_n(i,j,k-2)
             Krhov(i,j,k)= Krhov(i,j,k)  +d5(0)*rhov_n(i,j,k)   &
                  + d5(1)*rhov_n(i,j,k+1)+d5(2)*rhov_n(i,j,k+2) &
                  + d5(1)*rhov_n(i,j,k-1)+d5(2)*rhov_n(i,j,k-2)
             Krhow(i,j,k)= Krhow(i,j,k)  +d5(0)*rhow_n(i,j,k)   &
                  + d5(1)*rhow_n(i,j,k+1)+d5(2)*rhow_n(i,j,k+2) &
                  + d5(1)*rhow_n(i,j,k-1)+d5(2)*rhow_n(i,j,k-2)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d5(0)*rhoe_n(i,j,k)   &
                  + d5(1)*rhoe_n(i,j,k+1)+d5(2)*rhoe_n(i,j,k+2) &
                  + d5(1)*rhoe_n(i,j,k-1)+d5(2)*rhoe_n(i,j,k-2)
          enddo
       enddo
       ! 6-th order centered filter
       k=4
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d7(0)*rho_n(i,j,k)   &
                  + d7(1)*rho_n(i,j,k+1)+d7(2)*rho_n(i,j,k+2)+d7(3)*rho_n(i,j,k+3) &
                  + d7(1)*rho_n(i,j,k-1)+d7(2)*rho_n(i,j,k-2)+d7(3)*rho_n(i,j,k-3)
             Krhou(i,j,k)= Krhou(i,j,k)  +d7(0)*rhou_n(i,j,k)   &
                  + d7(1)*rhou_n(i,j,k+1)+d7(2)*rhou_n(i,j,k+2)+d7(3)*rhou_n(i,j,k+3) &
                  + d7(1)*rhou_n(i,j,k-1)+d7(2)*rhou_n(i,j,k-2)+d7(3)*rhou_n(i,j,k-3)
             Krhov(i,j,k)= Krhov(i,j,k)  +d7(0)*rhov_n(i,j,k)   &
                  + d7(1)*rhov_n(i,j,k+1)+d7(2)*rhov_n(i,j,k+2)+d7(3)*rhov_n(i,j,k+3) &
                  + d7(1)*rhov_n(i,j,k-1)+d7(2)*rhov_n(i,j,k-2)+d7(3)*rhov_n(i,j,k-3)
             Krhow(i,j,k)= Krhow(i,j,k)  +d7(0)*rhow_n(i,j,k)   &
                  + d7(1)*rhow_n(i,j,k+1)+d7(2)*rhow_n(i,j,k+2)+d7(3)*rhow_n(i,j,k+3) &
                  + d7(1)*rhow_n(i,j,k-1)+d7(2)*rhow_n(i,j,k-2)+d7(3)*rhow_n(i,j,k-3)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d7(0)*rhoe_n(i,j,k)   &
                  + d7(1)*rhoe_n(i,j,k+1)+d7(2)*rhoe_n(i,j,k+2)+d7(3)*rhoe_n(i,j,k+3) &
                  + d7(1)*rhoe_n(i,j,k-1)+d7(2)*rhoe_n(i,j,k-2)+d7(3)*rhoe_n(i,j,k-3)
          enddo
       enddo
       ! 8-th order centered filter
       k=5
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d9(0)*rho_n(i,j,k)   &
                  + d9(1)*rho_n(i,j,k+1)+d9(2)*rho_n(i,j,k+2)+d9(3)*rho_n(i,j,k+3)+d9(4)*rho_n(i,j,k+4) &
                  + d9(1)*rho_n(i,j,k-1)+d9(2)*rho_n(i,j,k-2)+d9(3)*rho_n(i,j,k-3)+d9(4)*rho_n(i,j,k-4)
             Krhou(i,j,k)= Krhou(i,j,k)  +d9(0)*rhou_n(i,j,k)   &
                  + d9(1)*rhou_n(i,j,k+1)+d9(2)*rhou_n(i,j,k+2)+d9(3)*rhou_n(i,j,k+3)+d9(4)*rhou_n(i,j,k+4) &
                  + d9(1)*rhou_n(i,j,k-1)+d9(2)*rhou_n(i,j,k-2)+d9(3)*rhou_n(i,j,k-3)+d9(4)*rhou_n(i,j,k-4)
             Krhov(i,j,k)= Krhov(i,j,k)  +d9(0)*rhov_n(i,j,k)   &
                  + d9(1)*rhov_n(i,j,k+1)+d9(2)*rhov_n(i,j,k+2)+d9(3)*rhov_n(i,j,k+3)+d9(4)*rhov_n(i,j,k+4) &
                  + d9(1)*rhov_n(i,j,k-1)+d9(2)*rhov_n(i,j,k-2)+d9(3)*rhov_n(i,j,k-3)+d9(4)*rhov_n(i,j,k-4)
             Krhow(i,j,k)= Krhow(i,j,k)  +d9(0)*rhow_n(i,j,k)   &
                  + d9(1)*rhow_n(i,j,k+1)+d9(2)*rhow_n(i,j,k+2)+d9(3)*rhow_n(i,j,k+3)+d9(4)*rhow_n(i,j,k+4) &
                  + d9(1)*rhow_n(i,j,k-1)+d9(2)*rhow_n(i,j,k-2)+d9(3)*rhow_n(i,j,k-3)+d9(4)*rhow_n(i,j,k-4)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d9(0)*rhoe_n(i,j,k)   &
                  + d9(1)*rhoe_n(i,j,k+1)+d9(2)*rhoe_n(i,j,k+2)+d9(3)*rhoe_n(i,j,k+3)+d9(4)*rhoe_n(i,j,k+4) &
                  + d9(1)*rhoe_n(i,j,k-1)+d9(2)*rhoe_n(i,j,k-2)+d9(3)*rhoe_n(i,j,k-3)+d9(4)*rhoe_n(i,j,k-4)
          enddo
       enddo
    endif

    ! Interior points
    ! ---------------
    ! 10-th order centered filter
    do k=ndz,nfz
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  + d11(0)*rho_n(i,j,k) &
                  + d11(1)*( rho_n(i,j,k+1)+rho_n(i,j,k-1) )&
                  + d11(2)*( rho_n(i,j,k+2)+rho_n(i,j,k-2) )&
                  + d11(3)*( rho_n(i,j,k+3)+rho_n(i,j,k-3) )&
                  + d11(4)*( rho_n(i,j,k+4)+rho_n(i,j,k-4) )&
                  + d11(5)*( rho_n(i,j,k+5)+rho_n(i,j,k-5) )

             Krhou(i,j,k)= Krhou(i,j,k)  + d11(0)*rhou_n(i,j,k) &
                  + d11(1)*( rhou_n(i,j,k+1)+rhou_n(i,j,k-1) )&
                  + d11(2)*( rhou_n(i,j,k+2)+rhou_n(i,j,k-2) )&
                  + d11(3)*( rhou_n(i,j,k+3)+rhou_n(i,j,k-3) )&
                  + d11(4)*( rhou_n(i,j,k+4)+rhou_n(i,j,k-4) )&
                  + d11(5)*( rhou_n(i,j,k+5)+rhou_n(i,j,k-5) )

             Krhov(i,j,k)= Krhov(i,j,k)  + d11(0)*rhov_n(i,j,k) &
                  + d11(1)*( rhov_n(i,j,k+1)+rhov_n(i,j,k-1) )&
                  + d11(2)*( rhov_n(i,j,k+2)+rhov_n(i,j,k-2) )&
                  + d11(3)*( rhov_n(i,j,k+3)+rhov_n(i,j,k-3) )&
                  + d11(4)*( rhov_n(i,j,k+4)+rhov_n(i,j,k-4) )&
                  + d11(5)*( rhov_n(i,j,k+5)+rhov_n(i,j,k-5) )

             Krhow(i,j,k)= Krhow(i,j,k)  + d11(0)*rhow_n(i,j,k) &
                  + d11(1)*( rhow_n(i,j,k+1)+rhow_n(i,j,k-1) )&
                  + d11(2)*( rhow_n(i,j,k+2)+rhow_n(i,j,k-2) )&
                  + d11(3)*( rhow_n(i,j,k+3)+rhow_n(i,j,k-3) )&
                  + d11(4)*( rhow_n(i,j,k+4)+rhow_n(i,j,k-4) )&
                  + d11(5)*( rhow_n(i,j,k+5)+rhow_n(i,j,k-5) )

             Krhoe(i,j,k)= Krhoe(i,j,k)  + d11(0)*rhoe_n(i,j,k) &
                  + d11(1)*( rhoe_n(i,j,k+1)+rhoe_n(i,j,k-1) )&
                  + d11(2)*( rhoe_n(i,j,k+2)+rhoe_n(i,j,k-2) )&
                  + d11(3)*( rhoe_n(i,j,k+3)+rhoe_n(i,j,k-3) )&
                  + d11(4)*( rhoe_n(i,j,k+4)+rhoe_n(i,j,k-4) )&
                  + d11(5)*( rhoe_n(i,j,k+5)+rhoe_n(i,j,k-5) )
          enddo
       enddo
    enddo

    ! BC at kmax
    ! ----------
    if (is_boundary(3,2).and.(BC_face(3,2)%sort.ne.-6)) then
       ! 8-th order centered filter
       k=nz-4
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d9(0)*rho_n(i,j,k)   &
                  + d9(1)*rho_n(i,j,k+1)+d9(2)*rho_n(i,j,k+2)+d9(3)*rho_n(i,j,k+3)+d9(4)*rho_n(i,j,k+4) &
                  + d9(1)*rho_n(i,j,k-1)+d9(2)*rho_n(i,j,k-2)+d9(3)*rho_n(i,j,k-3)+d9(4)*rho_n(i,j,k-4)
             Krhou(i,j,k)= Krhou(i,j,k)  +d9(0)*rhou_n(i,j,k)   &
                  + d9(1)*rhou_n(i,j,k+1)+d9(2)*rhou_n(i,j,k+2)+d9(3)*rhou_n(i,j,k+3)+d9(4)*rhou_n(i,j,k+4) &
                  + d9(1)*rhou_n(i,j,k-1)+d9(2)*rhou_n(i,j,k-2)+d9(3)*rhou_n(i,j,k-3)+d9(4)*rhou_n(i,j,k-4)
             Krhov(i,j,k)= Krhov(i,j,k)  +d9(0)*rhov_n(i,j,k)   &
                  + d9(1)*rhov_n(i,j,k+1)+d9(2)*rhov_n(i,j,k+2)+d9(3)*rhov_n(i,j,k+3)+d9(4)*rhov_n(i,j,k+4) &
                  + d9(1)*rhov_n(i,j,k-1)+d9(2)*rhov_n(i,j,k-2)+d9(3)*rhov_n(i,j,k-3)+d9(4)*rhov_n(i,j,k-4)
             Krhow(i,j,k)= Krhow(i,j,k)  +d9(0)*rhow_n(i,j,k)   &
                  + d9(1)*rhow_n(i,j,k+1)+d9(2)*rhow_n(i,j,k+2)+d9(3)*rhow_n(i,j,k+3)+d9(4)*rhow_n(i,j,k+4) &
                  + d9(1)*rhow_n(i,j,k-1)+d9(2)*rhow_n(i,j,k-2)+d9(3)*rhow_n(i,j,k-3)+d9(4)*rhow_n(i,j,k-4)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d9(0)*rhoe_n(i,j,k)   &
                  + d9(1)*rhoe_n(i,j,k+1)+d9(2)*rhoe_n(i,j,k+2)+d9(3)*rhoe_n(i,j,k+3)+d9(4)*rhoe_n(i,j,k+4) &
                  + d9(1)*rhoe_n(i,j,k-1)+d9(2)*rhoe_n(i,j,k-2)+d9(3)*rhoe_n(i,j,k-3)+d9(4)*rhoe_n(i,j,k-4)
          enddo
       enddo
       ! 6-th order centered filter
       k=nz-3
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d7(0)*rho_n(i,j,k)   &
                  + d7(1)*rho_n(i,j,k+1)+d7(2)*rho_n(i,j,k+2)+d7(3)*rho_n(i,j,k+3) &
                  + d7(1)*rho_n(i,j,k-1)+d7(2)*rho_n(i,j,k-2)+d7(3)*rho_n(i,j,k-3)
             Krhou(i,j,k)= Krhou(i,j,k)  +d7(0)*rhou_n(i,j,k)   &
                  + d7(1)*rhou_n(i,j,k+1)+d7(2)*rhou_n(i,j,k+2)+d7(3)*rhou_n(i,j,k+3) &
                  + d7(1)*rhou_n(i,j,k-1)+d7(2)*rhou_n(i,j,k-2)+d7(3)*rhou_n(i,j,k-3)
             Krhov(i,j,k)= Krhov(i,j,k)  +d7(0)*rhov_n(i,j,k)   &
                  + d7(1)*rhov_n(i,j,k+1)+d7(2)*rhov_n(i,j,k+2)+d7(3)*rhov_n(i,j,k+3) &
                  + d7(1)*rhov_n(i,j,k-1)+d7(2)*rhov_n(i,j,k-2)+d7(3)*rhov_n(i,j,k-3)
             Krhow(i,j,k)= Krhow(i,j,k)  +d7(0)*rhow_n(i,j,k)   &
                  + d7(1)*rhow_n(i,j,k+1)+d7(2)*rhow_n(i,j,k+2)+d7(3)*rhow_n(i,j,k+3) &
                  + d7(1)*rhow_n(i,j,k-1)+d7(2)*rhow_n(i,j,k-2)+d7(3)*rhow_n(i,j,k-3)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d7(0)*rhoe_n(i,j,k)   &
                  + d7(1)*rhoe_n(i,j,k+1)+d7(2)*rhoe_n(i,j,k+2)+d7(3)*rhoe_n(i,j,k+3) &
                  + d7(1)*rhoe_n(i,j,k-1)+d7(2)*rhoe_n(i,j,k-2)+d7(3)*rhoe_n(i,j,k-3)
          enddo
       enddo
       ! 4-th order centered filter
       k=nz-2
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)  +d5(0)*rho_n(i,j,k)   &
                  + d5(1)*rho_n(i,j,k+1)+d5(2)*rho_n(i,j,k+2) &
                  + d5(1)*rho_n(i,j,k-1)+d5(2)*rho_n(i,j,k-2)
             Krhou(i,j,k)= Krhou(i,j,k)  +d5(0)*rhou_n(i,j,k)   &
                  + d5(1)*rhou_n(i,j,k+1)+d5(2)*rhou_n(i,j,k+2) &
                  + d5(1)*rhou_n(i,j,k-1)+d5(2)*rhou_n(i,j,k-2)
             Krhov(i,j,k)= Krhov(i,j,k)  +d5(0)*rhov_n(i,j,k)   &
                  + d5(1)*rhov_n(i,j,k+1)+d5(2)*rhov_n(i,j,k+2) &
                  + d5(1)*rhov_n(i,j,k-1)+d5(2)*rhov_n(i,j,k-2)
             Krhow(i,j,k)= Krhow(i,j,k)  +d5(0)*rhow_n(i,j,k)   &
                  + d5(1)*rhow_n(i,j,k+1)+d5(2)*rhow_n(i,j,k+2) &
                  + d5(1)*rhow_n(i,j,k-1)+d5(2)*rhow_n(i,j,k-2)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d5(0)*rhoe_n(i,j,k)   &
                  + d5(1)*rhoe_n(i,j,k+1)+d5(2)*rhoe_n(i,j,k+2) &
                  + d5(1)*rhoe_n(i,j,k-1)+d5(2)*rhoe_n(i,j,k-2)
          enddo
       enddo
       ! 2-th order centered filter
       k=nz-1
       do j=1,ny
          do i=1,nx
             Krho(i,j,k) = Krho(i,j,k)   +d3(0)*rho_n(i,j,k)   &
                  + d3(1)*rho_n(i,j,k+1) +d3(1)*rho_n(i,j,k-1)
             Krhou(i,j,k)= Krhou(i,j,k)  +d3(0)*rhou_n(i,j,k)   &
                  + d3(1)*rhou_n(i,j,k+1)+d3(1)*rhou_n(i,j,k-1)
             Krhov(i,j,k)= Krhov(i,j,k)  +d3(0)*rhov_n(i,j,k)   &
                  + d3(1)*rhov_n(i,j,k+1)+d3(1)*rhov_n(i,j,k-1)
             Krhow(i,j,k)= Krhow(i,j,k)  +d3(0)*rhow_n(i,j,k)   &
                  + d3(1)*rhow_n(i,j,k+1)+d3(1)*rhow_n(i,j,k-1)
             Krhoe(i,j,k)= Krhoe(i,j,k)  +d3(0)*rhoe_n(i,j,k)   &
                  + d3(1)*rhoe_n(i,j,k+1)+d3(1)*rhoe_n(i,j,k-1)
          enddo
       enddo
       ! no filter for k=nz
    endif
        
  end subroutine filtering_11pts

end submodule smod_filtering_11pts
