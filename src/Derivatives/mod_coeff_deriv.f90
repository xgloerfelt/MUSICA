!==============================================================================
module mod_coeff_deriv
!==============================================================================
  !> Module for coefficients of derivative schemes
!==============================================================================
  use precision
  implicit none
  ! ---------------------------------------------------------------------------
  ! Coefficients for first derivatives
  real(wp) :: a3(-1:1),a5(-2:2),a7(-3:3),a9(-4:4),a11(-5:5)
  real(wp), dimension(2)  :: a01
  real(wp), dimension(3)  :: a02,a20
  real(wp), dimension(5)  :: a13,a04,a31,a40
  real(wp), dimension(7)  :: a24,a15,a06,a42,a51,a60
  real(wp), dimension(9)  :: a35,a26,a17,a08
  real(wp), dimension(11) :: a46,a37,a28,a19,a010
  ! ---------------------------------------------------------------------------
  ! Extrapolation coefficients for bc_wall (in cartesian)
  real(wp), dimension(3,2)  :: cextrp2,cextrp3
  ! ---------------------------------------------------------------------------
  integer, parameter :: iFD=0
  
contains

  !===============================================================
  subroutine init_coeff_deriv(stencil,is_DRP)
  !===============================================================
    !> Initialize derivative scheme coefficients
  !===============================================================
    use warnstop
    implicit none
    ! ------------------------------------------------------------
    ! Scheme parameters
    integer, intent(in)  :: stencil
    logical, intent(in)  :: is_DRP
    ! ------------------------------------------------------------

    ! First-order derivatives
    ! =======================

    ! Boundary scheme o1 / 2pts
    ! -------------------------
    a01(1)=-1.0_wp
    a01(2)= 1.0_wp

    ! Standard schemes on 3-point stencil
    ! -----------------------------------
    ! order 2 (centered)
    a3( 1)=  0.5_wp
    a3( 0)=  0.0_wp
    a3(-1)= -a3(1)

    ! order 2 (decentered 0-2)
    a02(1)= -3.0_wp/2.0_wp
    a02(2)=  2.0_wp
    a02(3)= -1.0_wp/2.0_wp
    ! order 2 (decentered 2-0)
    a20 = -a02

    ! Standard schemes on 5-point stencil
    ! -----------------------------------
    ! order 4 (centered)
    a5( 2)= -1.0_wp/12.0_wp
    a5( 1)=  2.0_wp/3.0_wp
    a5( 0)=  0.0_wp
    a5(-1)= -a5(1)
    a5(-2)= -a5(2)

    ! order 4 (decentered 1-3)
    a13(1)= -1.0_wp/4.0_wp
    a13(2)= -5.0_wp/6.0_wp
    a13(3)=  3.0_wp/2.0_wp
    a13(4)= -1.0_wp/2.0_wp
    a13(5)=  1.0_wp/12.0_wp
    ! order 4 (decentered 3-1)
    a31 = -a13

    ! order 4 (decentered 0-4)
    a04(1)= -25.0_wp/12.0_wp
    a04(2)=  4.0_wp
    a04(3)= -3.0_wp
    a04(4)=  4.0_wp/3.0_wp
    a04(5)= -1.0_wp/4.0_wp
    ! order 4 (decentered 4-0)    
    a40 = -a04

    if (stencil<7) return
    
    ! Standard schemes on 7-point stencil
    ! -----------------------------------
    ! order 6 (centered)
    a7( 1) =  3.0_wp/4.0_wp
    a7( 2) = -3.0_wp/20.0_wp
    a7( 3) =  1.0_wp/60.0_wp
    a7( 0) =  0.0_wp
    a7(-1) = -a7(1)
    a7(-2) = -a7(2)
    a7(-3) = -a7(3)

    ! order 6 (decentered 2-4)
    a24(1) =  1.0_wp/30.0_wp
    a24(2) = -2.0_wp/5.0_wp
    a24(3) = -7.0_wp/12.0_wp
    a24(4) =  4.0_wp/3.0_wp
    a24(5) = -1.0_wp/2.0_wp
    a24(6) =  2.0_wp/15.0_wp
    a24(7) = -1.0_wp/60.0_wp
    ! order 6 (decentered 4-2)
    a42 = -a24

    ! order 6 (decentered 1-5)
    a15(1) = -1.0_wp/6.0_wp
    a15(2) =-77.0_wp/60.0_wp
    a15(3) =  5.0_wp/2.0_wp
    a15(4) = -5.0_wp/3.0_wp
    a15(5) =  5.0_wp/6.0_wp
    a15(6) = -1.0_wp/4.0_wp
    a15(7) =  1.0_wp/30.0_wp
    ! order 6 (decentered 5-1)
    a51 = -a15
 
    ! order 6 (decentered 0-6)
    a06(1) =-49.0_wp/20.0_wp
    a06(2) =  6.0_wp
    a06(3) =-15.0_wp/2.0_wp
    a06(4) = 20.0_wp/3.0_wp
    a06(5) =-15.0_wp/4.0_wp
    a06(6) =  6.0_wp/5.0_wp
    a06(7) = -1.0_wp/6.0_wp
    ! order 6 (decentered 6-0)
    a60 = -a06

    ! if DRP (Dispersion Relation Preserving) and 7-pt stencil,
    ! replace by optimized scheme
    ! ~> Tam's scheme [Tam & Webb JCP 1993]
    if ((stencil==7).and.(is_DRP)) then
       ! Tam's scheme (centered)
       a7( 1) =  0.770882380518_wp
       a7( 2) = -0.166705904415_wp
       a7( 3) =  0.020843142770_wp
       a7( 0) =  0.0_wp
       a7(-1) = -a7(1)
       a7(-2) = -a7(2)
       a7(-3) = -a7(3)
       ! Tam's scheme (decentered 2-4)
       a24(1) =  0.049041958_wp
       a24(2) = -0.468840357_wp
       a24(3) = -0.474760914_wp
       a24(4) =  1.273274737_wp
       a24(5) = -0.518484526_wp
       a24(6) =  0.166138533_wp
       a24(7) = -0.026369431_wp
       ! Tam's scheme (decentered 1-5)
       a15(1) = -0.209337622_wp
       a15(2) = -1.084875676_wp
       a15(3) =  2.147776050_wp
       a15(4) = -1.388928322_wp
       a15(5) =  0.768949766_wp
       a15(6) = -0.281814650_wp
       a15(7) =  0.048230454_wp
       ! Tam's scheme (decentered 0-6)
       a06(1) = -2.192280339_wp
       a06(2) =  4.748611401_wp
       a06(3) = -5.108851915_wp
       a06(4) =  4.461567104_wp
       a06(5) = -2.833498741_wp
       a06(6) =  1.128328861_wp
       a06(7) = -0.203876371_wp
       ! Tam's scheme (decentered 4-2)
       a42 = -a24
       ! Tam's scheme (decentered 5-1)
       a51 = -a15
       ! Tam's scheme (decentered 6-0)
       a60 = -a06
    end if
    
    if (stencil<9) return
    
    ! Standard schemes on 9-point stencil
    ! -----------------------------------
    ! order 8 (centered)
    a9( 1) =  4.0_wp/5.0_wp
    a9( 2) = -1.0_wp/5.0_wp
    a9( 3) =  4.0_wp/105.0_wp
    a9( 4) = -1.0_wp/280.0_wp
    a9( 0) =  0.0_wp
    a9(-1) = -a9(1)
    a9(-2) = -a9(2)
    a9(-3) = -a9(3)
    a9(-4) = -a9(4)

    ! order 8 (decentered 3-5)
    a35(1) = -1.0_wp/168.0_wp
    a35(2) =  1.0_wp/14.0_wp
    a35(3) = -1.0_wp/2.0_wp
    a35(4) = -9.0_wp/20.0_wp
    a35(5) =  5.0_wp/4.0_wp
    a35(6) = -1.0_wp/2.0_wp
    a35(7) =  1.0_wp/6.0_wp
    a35(8) = -1.0_wp/28.0_wp
    a35(9) =  1.0_wp/280.0_wp

    ! order 8 (decentered 2-6)
    a26(1) =  1.0_wp/56.0_wp
    a26(2) = -2.0_wp/7.0_wp
    a26(3) =-19.0_wp/20.0_wp
    a26(4) =  2.0_wp/1.0_wp
    a26(5) = -5.0_wp/4.0_wp
    a26(6) =  2.0_wp/3.0_wp
    a26(7) = -1.0_wp/4.0_wp
    a26(8) =  2.0_wp/35.0_wp
    a26(9) = -1.0_wp/168.0_wp

    ! order 8 (decentered 1-7)
    a17(1) = -1.0_wp/8.0_wp
    a17(2) =-223.0_wp/140.0_wp
    a17(3) =  7.0_wp/2.0_wp
    a17(4) = -7.0_wp/2.0_wp
    a17(5) = 35.0_wp/12.0_wp
    a17(6) = -7.0_wp/4.0_wp
    a17(7) =  7.0_wp/10.0_wp
    a17(8) = -1.0_wp/6.0_wp
    a17(9) =  1.0_wp/56.0_wp

    ! order 8 (decentered 0-8)
    a08(1) =-761.0_wp/280.0_wp
    a08(2) =  8.0_wp
    a08(3) =-14.0_wp
    a08(4) = 56.0_wp/3.0_wp
    a08(5) =-35.0_wp/2.0_wp
    a08(6) = 56.0_wp/5.0_wp
    a08(7) =-14.0_wp/3.0_wp
    a08(8) =  8.0_wp/7.0_wp
    a08(9) = -1.0_wp/8.0_wp

    ! if DRP (Dispersion Relation Preserving) and 9-pt stencil,
    ! replace by optimized scheme
    ! ~> [Bogey & Bailly JCP 2004] / boundary schemes not defined ~> standard
    if ((stencil==9).and.(is_DRP)) then
       ! 9-points optimized scheme o(4)
       a9(1) =  0.841570125482_wp
       a9(2) = -0.244678631765_wp
       a9(3) =  0.059463584768_wp
       a9(4) = -0.007650904064_wp
       a9(0) =  0.0_wp
       a9(-1) = -a9(1)
       a9(-2) = -a9(2)
       a9(-3) = -a9(3)
       a9(-4) = -a9(4)
    end if
    
    if (stencil<9) return
    
    ! Standard schemes on 11-point stencil
    ! -----------------------------------
    ! order 10 (centered)
    a11( 1) =  5.0_wp/6.0_wp
    a11( 2) = -5.0_wp/21.0_wp
    a11( 3) =  5.0_wp/84.0_wp
    a11( 4) = -5.0_wp/504.0_wp
    a11( 5) =  1.0_wp/1260.0_wp
    a11(-1) = -a11(1)
    a11(-2) = -a11(2)
    a11(-3) = -a11(3)
    a11(-4) = -a11(4)
    a11(-5) = -a11(5)
    ! 11-points optimized scheme decentered 4-6
    ! [Berland, Marsden, Bogey & Bailly JCP 2007]
    a46( 1)= 0.016756572303_wp
    a46( 2)=-0.117478455239_wp
    a46( 3)= 0.411034935097_wp
    a46( 4)=-1.130286765151_wp
    a46( 5)= 0.341435872100_wp
    a46( 6)= 0.556396830543_wp
    a46( 7)=-0.082525734207_wp
    a46( 8)= 0.003565834658_wp
    a46( 9)= 0.001173034777_wp
    a46(10)=-0.000071772607_wp
    a46(11)=-0.000000352272_wp
    ! 11-points optimized scheme decentered 3-7
    ! [Berland, Marsden, Bogey & Bailly JCP 2007]
    a37( 1)=-0.013277273810_wp
    a37( 2)= 0.115976072920_wp
    a37( 3)=-0.617479187931_wp
    a37( 4)=-0.274113948206_wp
    a37( 5)= 1.086208764655_wp
    a37( 6)=-0.402951626982_wp
    a37( 7)= 0.131066986242_wp
    a37( 8)=-0.028154858354_wp
    a37( 9)= 0.002596328316_wp
    a37(10)= 0.000128743150_wp
    a37(11)= 0.0_wp
    ! 11-points optimized scheme decentered 2-8
    ! [Berland, Marsden, Bogey & Bailly JCP 2007]
    a28( 1)= 0.046246319744_wp
    a28( 2)=-0.462989982072_wp
    a28( 3)=-0.459203180244_wp
    a28( 4)= 1.205900619436_wp
    a28( 5)=-0.423956587692_wp
    a28( 6)= 0.102329382027_wp
    a28( 7)=-0.006253229685_wp
    a28( 8)=-0.002025942780_wp
    a28( 9)=-0.000016793609_wp
    a28(10)=-0.000015302561_wp
    a28(11)=-0.000015302561_wp
    ! 11-points optimized scheme decentered 1-9
    ! [Berland, Marsden, Bogey & Bailly JCP 2007]
    a19( 1)=-0.180022054228_wp
    a19( 2)=-1.237550583044_wp
    a19( 3)= 2.484731692990_wp
    a19( 4)=-1.810320814061_wp
    a19( 5)= 1.112990048440_wp
    a19( 6)=-0.481086916514_wp
    a19( 7)= 0.126598690230_wp
    a19( 8)=-0.015510730165_wp
    a19( 9)= 0.000021609059_wp
    a19(10)= 0.000156447571_wp
    a19(11)=-0.000007390277_wp
    ! 11-points optimized scheme decentered 0-10
    ! [Berland, Marsden, Bogey & Bailly JCP 2007]
    a010( 1)=-2.391602219538_wp
    a010( 2)= 5.832490322294_wp
    a010( 3)=-7.650218001182_wp
    a010( 4)= 7.907810563576_wp
    a010( 5)=-5.922599052629_wp
    a010( 6)= 3.071037015445_wp
    a010( 7)=-1.014956769726_wp
    a010( 8)= 0.170022256519_wp
    a010( 9)= 0.002819958377_wp
    a010(10)=-0.004791009708_wp
    a010(11)=-0.000013063429_wp

    ! if DRP (Dispersion Relation Preserving) and 11-pt stencil,
    ! replace by optimized scheme
    if ((stencil==11).and.(is_DRP)) then
       ! 11-points optimized scheme o(4)
       ! [Bogey & Bailly JCP 2004]
       a11( 1) =  0.872756993962_wp
       a11( 2) = -0.286511173973_wp
       a11( 3) =  0.090320001280_wp
       a11( 4) = -0.020779405824_wp
       a11( 5) =  0.002484594688_wp
       a11( 0) =  0.0_wp
       a11(-1) = -a11(1)
       a11(-2) = -a11(2)
       a11(-3) = -a11(3)
       a11(-4) = -a11(4)
       a11(-5) = -a11(5)
       ! 11-points optimized scheme decentered 4-6
       ! [Berland, Marsden, Bogey & Bailly JCP 2007]
       a46( 1)= 0.016756572303_wp
       a46( 2)=-0.117478455239_wp
       a46( 3)= 0.411034935097_wp
       a46( 4)=-1.130286765151_wp
       a46( 5)= 0.341435872100_wp
       a46( 6)= 0.556396830543_wp
       a46( 7)=-0.082525734207_wp
       a46( 8)= 0.003565834658_wp
       a46( 9)= 0.001173034777_wp
       a46(10)=-0.000071772607_wp
       a46(11)=-0.000000352272_wp
       ! 11-points optimized scheme decentered 3-7
       ! [Berland, Marsden, Bogey & Bailly JCP 2007]
       a37( 1)=-0.013277273810_wp
       a37( 2)= 0.115976072920_wp
       a37( 3)=-0.617479187931_wp
       a37( 4)=-0.274113948206_wp
       a37( 5)= 1.086208764655_wp
       a37( 6)=-0.402951626982_wp
       a37( 7)= 0.131066986242_wp
       a37( 8)=-0.028154858354_wp
       a37( 9)= 0.002596328316_wp
       a37(10)= 0.000128743150_wp
       a37(11)= 0.0_wp
       ! 11-points optimized scheme decentered 2-8
       ! [Berland, Marsden, Bogey & Bailly JCP 2007]
       a28( 1)= 0.046246319744_wp
       a28( 2)=-0.462989982072_wp
       a28( 3)=-0.459203180244_wp
       a28( 4)= 1.205900619436_wp
       a28( 5)=-0.423956587692_wp
       a28( 6)= 0.102329382027_wp
       a28( 7)=-0.006253229685_wp
       a28( 8)=-0.002025942780_wp
       a28( 9)=-0.000016793609_wp
       a28(10)=-0.000015302561_wp
       a28(11)=-0.000015302561_wp
       ! 11-points optimized scheme decentered 1-9
       ! [Berland, Marsden, Bogey & Bailly JCP 2007]
       a19( 1)=-0.180022054228_wp
       a19( 2)=-1.237550583044_wp
       a19( 3)= 2.484731692990_wp
       a19( 4)=-1.810320814061_wp
       a19( 5)= 1.112990048440_wp
       a19( 6)=-0.481086916514_wp
       a19( 7)= 0.126598690230_wp
       a19( 8)=-0.015510730165_wp
       a19( 9)= 0.000021609059_wp
       a19(10)= 0.000156447571_wp
       a19(11)=-0.000007390277_wp
       ! 11-points optimized scheme decentered 0-10
       ! [Berland, Marsden, Bogey & Bailly JCP 2007]
       a010( 1)=-2.391602219538_wp
       a010( 2)= 5.832490322294_wp
       a010( 3)=-7.650218001182_wp
       a010( 4)= 7.907810563576_wp
       a010( 5)=-5.922599052629_wp
       a010( 6)= 3.071037015445_wp
       a010( 7)=-1.014956769726_wp
       a010( 8)= 0.170022256519_wp
       a010( 9)= 0.002819958377_wp
       a010(10)=-0.004791009708_wp
       a010(11)=-0.000013063429_wp
    end if
    
    if (iFD.eq.1) then
       ! DF 3 points
       a11(1) =  0.5_wp
       a11(2) =  0.0_wp
       a11(3) =  0.0_wp
       a11(4) =  0.0_wp
       a11(5) =  0.0_wp
       a11(0) =  0.0_wp
       a11(-1) = -a11(1)
       a11(-2) = -a11(2)
       a11(-3) = -a11(3)
       a11(-4) = -a11(4)
       a11(-5) = -a11(5)
       a9(1) =  0.5_wp
       a9(2) = -0.0_wp
       a9(3) =  0.0_wp
       a9(4) = -0.0_wp
       a9(0) =  0.0_wp
       a9(-1) = -a9(1)
       a9(-2) = -a9(2)
       a9(-3) = -a9(3)
       a9(-4) = -a9(4)
       a7( 1) = 0.5_wp
       a7( 2) = 0.0_wp
       a7( 3) = 0.0_wp
       a7( 0) = 0.0_wp
       a7(-1) = -a7(1)
       a7(-2) = -a7(2)
       a7(-3) = -a7(3)
       a5(1) =  0.5
       a5(2) =  0.
       a5(0) =  0.
       a5(-1) = -a5(1)
       a5(-2) = -a5(2)
    else if (iFD.eq.2) then
       ! DF 5 points
       a11(1) =  2.0_wp/3.0_wp
       a11(2) = -1.0_wp/12.0_wp
       a11(3) =  0.0_wp
       a11(4) =  0.0_wp
       a11(5) =  0.0_wp
       a11(0) =  0.0_wp
       a11(-1) = -a11(1)
       a11(-2) = -a11(2)
       a11(-3) = -a11(3)
       a11(-4) = -a11(4)
       a11(-5) = -a11(5)
       a9(1) =  2.0_wp/3.0_wp
       a9(2) = -1.0_wp/12.0_wp
       a9(3) =  0.0_wp
       a9(4) =  0.0_wp
       a9(0) =  0.0_wp
       a9(-1) = -a9(1)
       a9(-2) = -a9(2)
       a9(-3) = -a9(3)
       a9(-4) = -a9(4)
       a7( 1) =  2.0_wp/3.0_wp
       a7( 2) = -1.0_wp/12.0_wp
       a7( 3) = 0.0_wp
       a7( 0) = 0.0_wp
       a7(-1) = -a7(1)
       a7(-2) = -a7(2)
       a7(-3) = -a7(3)
    else if (iFD.eq.3) then
       ! DF 7 points
       a11(1) =  3.0_wp/4.0_wp
       a11(2) = -3.0_wp/20.0_wp
       a11(3) =  1.0_wp/60.0_wp
       a11(4) =  0.
       a11(5) =  0.
       a11(0) =  0.
       a11(-1) = -a11(1)
       a11(-2) = -a11(2)
       a11(-3) = -a11(3)
       a11(-4) = -a11(4)
       a11(-5) = -a11(5)
       a9(1) =  3.0_wp/4.0_wp
       a9(2) = -3.0_wp/20.0_wp
       a9(3) =  1.0_wp/60.0_wp
       a9(4) =  0.0_wp
       a9(0) =  0.0_wp
       a9(-1) = -a9(1)
       a9(-2) = -a9(2)
       a9(-3) = -a9(3)
       a9(-4) = -a9(4)
    else if (iFD.eq.4) then
       ! DF 9 points
       a11(1) =  4.0_wp/5.0_wp
       a11(2) = -1.0_wp/5.0_wp
       a11(3) =  4.0_wp/105.0_wp
       a11(4) = -1.0_wp/280.0_wp
       a11(5) =  0.0_wp
       a11(0) =  0.0_wp
       a11(-1) = -a11(1)
       a11(-2) = -a11(2)
       a11(-3) = -a11(3)
       a11(-4) = -a11(4)
       a11(-5) = -a11(5)
    endif
  end subroutine init_coeff_deriv
  
  !===============================================================
  subroutine init_coeff_wall_cart
  !===============================================================
    !> Initialize extrapolation coefficients for bc_wall
    !> for cartesian solver
  !===============================================================
    use mod_bc
    use mod_grid
    use mod_constant
    use mod_mpi
    implicit none
    ! ------------------------------------------------------------
    real(wp) :: ry
    ! ------------------------------------------------------------

    if (.not.is_curv) then
       ! imin
       if (is_bc_wall(1,1)) then
          ry = (x(3)-x(2))/(x(2)-x(1))
          cextrp2(1,1) = (1.0_wp+ry)**2/(ry*(2.0_wp+ry))
          cextrp3(1,1) =  1.0_wp       /(ry*(2.0_wp+ry))
       endif
       ! imax
       if (is_bc_wall(1,2)) then
          ry = (x(nx-2)-x(nx-1))/(x(nx-1)-x(nx))
          cextrp2(1,2) = (1.0_wp+ry)**2/(ry*(2.0_wp+ry))
          cextrp3(1,2) =  1.0_wp       /(ry*(2.0_wp+ry))
       endif
       ! jmin
       if (is_bc_wall(2,1)) then
          ry = (y(3)-y(2))/(y(2)-y(1))
          cextrp2(2,1) = (1.0_wp+ry)**2/(ry*(2.0_wp+ry))
          cextrp3(2,1) =  1.0_wp       /(ry*(2.0_wp+ry))
       endif
       ! jmax
       if (is_bc_wall(2,2)) then
          ry = (y(ny-2)-y(ny-1))/(y(ny-1)-y(ny))
          cextrp2(2,2) = (1.0_wp+ry)**2/(ry*(2.0_wp+ry))
          cextrp3(2,2) =  1.0_wp       /(ry*(2.0_wp+ry))
       endif
    endif
    ! if 3D
    if (nz.gt.1) then
       ! kmin
       if (is_bc_wall(3,1)) then
          ry = (z(3)-z(2))/(z(2)-z(1))
          cextrp2(3,1) = (1.0_wp+ry)**2/(ry*(2.0_wp+ry))
          cextrp3(3,1) =  1.0_wp       /(ry*(2.0_wp+ry))
       endif
       ! kmax
       if (is_bc_wall(3,2)) then
          ry = (z(nz-2)-z(nz-1))/(z(nz-1)-z(nz))
          cextrp2(3,2) = (1.0_wp+ry)**2/(ry*(2.0_wp+ry))
          cextrp3(3,2) =  1.0_wp       /(ry*(2.0_wp+ry))
       endif
    endif

  end subroutine init_coeff_wall_cart

end module mod_coeff_deriv
