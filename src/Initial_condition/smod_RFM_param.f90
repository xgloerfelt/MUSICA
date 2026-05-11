!===============================================================================
submodule (mod_RFM) smod_RFM_param
!===============================================================================
  !> author: XG & AB
  !> date: November 2024
  !> Generation of Random Fourier Modes (RFM)
  !> Read RFM param file and display summary
!=============================================================================== 
  use warnstop
  
contains

  !===============================================================================
  module subroutine read_param_RFM
  !===============================================================================
    !> Read parameters in param_RFM.ini
  !===============================================================================
    use mod_utils ! <- for numchar
    implicit none
    ! ----------------------------------------------------------------------------
    integer :: iblc
    logical :: iexist
    ! ----------------------------------------------------------------------------
    ! Temp
    character(100) :: test_str

    ! Read param_RFM.ini
    ! ===================
    inquire(file=trim(dirDATA)//'param_RFM.ini', exist=iexist)
    if (.not.iexist) then
       call mpistop('Paramfile param_RFM.ini does not exist!', 0)
    endif

    !=============================================================================
    open(30,file=trim('param_RFM.ini'))
    !=============================================================================
    read(30,*) !=============================================================
    read(30,*) !=============================================================
    read(30,*) ! RANDOM FOURIER MODES (RFM): fill parameters
    read(30,*) !=============================================================
    read(30,*) !=============================================================
    read(30,*) ! RFM imposed only at boundary condition imin (temporary)
    read(30,*) ! --> Number of RFM modes:
    read(30,*) !    ~> between 80 and 150, important computational overhead
    read(30,*) !       if Nmode is too large
    read(30,*) !    ~> parameter shared by the 2 applications
    read(30,*) ! --> Integral length scale & FST intensity Tu
    read(30,*) ! --> Kolmogorov microscale
    read(30,*) !    ~> for dissipation range and bottleneck
    read(30,*) !    ~> directly estimated if put to 0
    read(30,*) ! ---------------------------
    read(30,*) ! --> Injection zone for FST:
    read(30,*) !    ~> Restriction possible only in direction j
    read(30,*) !    ~> 'ndy_RFM nfy_RFM h_damp(1) h_damp(2)'
    read(30,*) !    ~> 1 line per block
    read(30,*) !    ~> If FST no activated in a block, specify '-1 -1 -1 -1'
    read(30,*) !    ~> If no injection restriction, specify '0 0 0 0'
    read(30,*) !    ~> If wall & laminar boundary layer, specify:
    read(30,*) !       _ ndy_RFM such as yg(ndy_RFM)/d_99 > 1.0
    read(30,*) !       _ h_damp ~ 0.15*d_99
    read(30,*) !    ~> If wall & turbulent boundary layer, specify:
    read(30,*) !       _ ndy_RFM=1,h_damp(1)=0 or nfy_RFM=ngy,h_damp(2)=0
    read(30,*) !    ~> If non reflective BC, specify:
    read(30,*) !       _ ndy_RFM > 20 & outside streching zone
    read(30,*) !       _ nfy_RFM < ngy-20 & outside streching zone
    read(30,*) !       _ h_damp ~ 2*delta_y
    read(30,*) ! ---------------------------
    read(30,*) ! --> Modes parametrization:
    read(30,*) ! Init. of modes, orientation/k-components, discretization
    read(30,*) !    a) Directly prescribed in vkm.bin file
    read(30,*) !      ~> put is_init_modes to F
    read(30,*) !    b) Calculated in solver with specified borns kmin/kmax
    read(30,*) !      ~> put is_init_modes to T & is_km_given to T
    read(30,*) !      ~> Give kmin & kmax in dimensional
    read(30,*) !    c) Calculated in solver without specifying kmin/kmax
    read(30,*) !      ~> put is_init_modes to T & is_km_given to F
    read(30,*) !      ~> user must verify dimensions of the domain and
    read(30,*) !         resolution at inlet are sufficient:
    read(30,*) !        _ Ly/Lz > =9*Lf & max(dx,dy,dz) ~ 0.25*kmax
    read(30,*) !      ~> kmin calculated as 2*pi/(9*Lf)
    read(30,*) !      ~> kmax calculated as 7*(2*pi/Lf)
    read(30,*) ! ---------------------------
    read(30,*) ! --> Turbulence time evolution:
    read(30,*) !    ~> hypothesis of unfrozen turbulence
    read(30,*) ! ---------------------------
    read(30,*) ! --> Turbulence anisotropy
    read(30,*) !
    read(30,*) ! ------------------------------------------------------------
    read(30,*) ! Additional choices
    read(30,*) ! ------------------------------------------------------------
    read(30,*) ! --> Check convergence of rms profiles
    read(30,*) !    ~> Preprocessing step to ensure RFM is properly
    read(30,*) !       generating the FST
    read(30,*) ! --> Velocity field initialization
    read(30,*) !    ~> For CHAN, all the field is initialized with turbulence
    read(30,*) !    ~> For other cases, only the first processor at imin
    read(30,*) !    ~> Help reduce the simulation transient
    read(30,*) !=============================================================
    read(30,*) !=============================================================
    read(30,*) ! Number of RFM modes: Nmode
    read(30,*) Nmode
    read(30,*) ! ---------------------------
    read(30,*) ! Main parameters
    read(30,*) ! ---------------------------
    read(30,*) ! Turbulence intensity Tu
    read(30,*) Tu_RFM
    read(30,*) ! Integral length scale [m]
    read(30,*) Lf_int
    read(30,*) ! Kolmogorov microscale [m] (estimated if put to 0)
    read(30,*) xkkol
    read(30,*) ! ---------------------------
    read(30,*) ! Injection zone
    read(30,*) ! ---------------------------
    read(30,*) ! ndy_RFM nfy_RFM h_damp(1) h_damp(2)    # 1 block per line
    ndy_RFM=0; nfy_RFM=0; h_damp = 0.0_wp
    do iblc=1,nbloc
       if (iblc==nob(iproc)) then
          read(30,*) ndy_RFM, nfy_RFM, h_damp(1), h_damp(2)
       else
          read(30,*)
       endif
    enddo
    read(30,*) ! ---------------------------
    read(30,*) ! Modes parametrization
    read(30,*) ! ---------------------------
    read(30,*) ! is_init_modes
    read(30,*) is_init_modes
    read(30,*) ! is_km_given kmin [/m] kmax [/m] (only if is_init_modes)
    read(30,*) is_xkm_given, xkmin, xkmax
    read(30,*) ! Discretization: linear ('lin') or logarithmic ('log')
    read(30,*) kdist
    read(30,*) ! ---------------------------
    read(30,*) ! Turbulence time evolution
    read(30,*) ! ---------------------------
    read(30,*) ! Choice of method for turbulence time evolution: time_turb
    read(30,*) ! ['K': Kolmogorov time; 'H': Heisenberg time; 'N': none]
    read(30,*) time_turb
    read(30,*) ! ---------------------------
    read(30,*) ! Turbulence anisotropy
    read(30,*) ! ---------------------------
    read(30,*) ! Method to impose anisotropy
    read(30,*) ! ['S': Smirnov et al. transformation; 'W': simple weighting function; 'N': none]
    read(30,*) anisotropy
    read(30,*) ! Database for CHAN (channel flow): base
    read(30,*) ! [CHAN: 'MKM'; 'V&K']        **** only MKM implemented ****
    read(30,*) base_FST
    read(30,*) ! local Reynolds number: Re_prof_FST
    read(30,*) ! [based on half-width and u_tau]
    read(30,*) Re_prof_FST
    read(30,*) !=============================================================
    read(30,*) !                     ADDITIONAL CHOICES
    read(30,*) !=============================================================
    read(30,*) ! check convergence of rms profiles: is_check_conv
    read(30,*) is_check_conv
    read(30,*) ! velocity field initialization: is_field
    read(30,*) is_field

    ! Verifications
    ! -------------

    ! check
    if ((kdist.ne.'log').and.(kdist.ne.'lin')) &
         call mpistop('Wrong choice for the wavenumber discretization in param_RFM !',0)

    ! check
    if ((time_turb.ne.'K').and.(time_turb.ne.'H').and.(time_turb.ne.'N')) &
         call mpistop('problem with definition of turbulence time, please check!',0)
    
    !print *,'before verif',is_RFM
    ! No injection zone
    if (ndy_RFM.eq.0) ndy_RFM=1
    if (nfy_RFM.eq.0) nfy_RFM=ngy
    ! No FST injected in the block
    if (bl(nob(iproc))%BC(1).ge.0) is_RFM=.false.
    !print *,'after 1 verif',is_RFM
    if ((nfy_RFM.lt.0).or.(nfy_RFM.lt.0)) is_RFM=.false.
    !print *,'after 2 verif',is_RFM
    ! Bad specification of injection zone
    if (nfy_RFM.gt.ngy) call mpistop('ndy_RFM can''t be superior to ngy ~> param_RFM.ini to be modified...',1)
    ! Check on damping height
    if ((h_damp(1).lt.0.0_wp).or.(h_damp(2).lt.0.0_wp)) h_damp = 0.0_wp
    if (ndy_RFM.eq.1) h_damp(1)=0.0_wp
    if (nfy_RFM.eq.ngy) h_damp(2)=0.0_wp
    ! For the moment, anisotropy in FST mode only available for CHAN
    ! If is_RFM_FST and not CHAN, anisotropy must be put to F
    ! Anisotropy other than based on BL needs to be implemented
    if ((.not.CHAN).and.(anisotropy.ne.'N')) call mpistop('Anistropy can only be imposed on CHAN for the moment',0)
    ! No damping if is_RFM_TBL ~> the Reynolds stresses naturally go to 0 in the FST
    if (.not.is_RFM_FST) is_damping=.false.
    ! Check BC for which is_RFM_TBL is .true.
    !if ((is_RFM_TBL(1)).and.(Re_prof_TBL(1).le.0)) is_RFM_TBL(1)=.false.
    !if ((is_RFM_TBL(2)).and.(Re_prof_TBL(2).le.0)) is_RFM_TBL(2)=.false.
    ! Check on TBL specified
    !if ((coord(2).eq.0).and.(.not.is_bc_wall(2,1)).and.(is_RFM_TBL(1))) &
    !     call mpistop('TBL cannot be applied at jmin in block '//trim(numchar(nob(iproc)))//' because it is not a wall',1)
    !if ((coord(2).eq.ndomy-1).and.(.not.is_bc_wall(2,2)).and.(is_RFM_TBL(2))) &
    !     call mpistop('TBL cannot be applied at jmax in block '//trim(numchar(nob(iproc)))//' because it is not a wall',1)
    !print *,'after all verif',is_RFM

    if (CHAN) then
       is_RFM=.true.
       if (iproc==0) print *,'force is_RFM to .true. for CHAN',is_RFM
    endif
       
  end subroutine read_param_RFM

  !===============================================================================
  module subroutine display_RFM_summary
  !===============================================================================
    !> Display on screen information summary on RFM
  !===============================================================================
    implicit none
    ! ----------------------------------------------------------------------------
    character(len=100) :: out_str
    integer :: ib,nr
    ! ----------------------------------------------------------------------------

    nr=1
    
    print *,''
    print *,repeat('=',70)
    print *,repeat(' ',22),'Random Fourier Modes (RFM)'
    print *,repeat('=',70)

    if (nbloc.gt.1) then
       out_str = ' RFM applied in block(s): '
       if (is_RFM_blocks(1))  write(out_str(len_trim(out_str)+1:), '(A,I0)') '',1
       do ib=2,nbloc
           if (is_RFM_blocks(ib))  write(out_str(len_trim(out_str)+1:), '(A,I0)') ', ',ib
       end do
       print *,out_str
    endif

    out_str = ' Application of RFM to generate '
    out_str = trim(out_str) ! Remove trailing spaces
    if ((is_RFM_FST).and.((is_RFM_TBL(1)).or.(is_RFM_TBL(2)))) then
       write(out_str(len_trim(out_str)+1:), '(A)') ' FST & TBL'
    else if (is_RFM_FST) then
       write(out_str(len_trim(out_str)+1:), '(A)') ' FST'
    else if (is_RFM_TBL(1).or.is_RFM_TBL(2)) then
       write(out_str(len_trim(out_str)+1:), '(A)') ' TBL without FST'
    endif
    write(*, '(A)') out_str

    if ((is_RFM_FST).or.(is_RFM_TBL(1)).or.(is_RFM_TBL(2))) then
       write(*, '(A)') ' ------------------------'
       write(*, '(A)') ' General parameterization'
       write(*, '(A)') ' ------------------------'
       write(*, '(A,I0)') ' _ Number of modes: ',Nmode
       write(*, '(A,I0,A,I0)') ' _ Injection :   ndy_RFM=',ndy_RFM,', nfy_RFM=',nfy_RFM
    endif

    if (is_RFM_FST) then
       write(*, '(A)') ' -------------------'
       write(*, '(A)') ' FST parameterization'
       write(*, '(A)') ' --------------------'
       if (is_init_modes) then
          write(*, '(A)') ' _ Generation of modes discretization:'
          if (is_xkm_given) then
             write(*, '(A)') '   ~> kmin and kmax specified'
          else
             write(*, '(A)') '   ~> kmin and kmax automatically calculated'
          endif
          if (kdist.eq.'log') then
             write(*, '(A)') '   ~> logarithmic distribution'
          else
             write(*, '(A)') '   ~> linear distribution'
          endif
       else
          write(*, '(A)') ' _ Modes discretization prescribed with vkm.bin file'
       endif
       ! Inlet spectra
       write(*, '(A)') ' _ Characteristics of inlet target spectra:'
       write(*, '(A,F8.5)') '   ~> Integral length scale [mm]: Lf=',Lf_int*1000
       write(*, '(A,I0)')   '   ~> Reynolds based on Lf and reference values: ', &
            int(Lf_int*rho_ref*(u_m**2+v_m**2+w_m**2)**0.5/mu_ref)
       ! FST intensity
       write(*, '(A,F4.1,A)') ' _ Freestream turbulence intensity: ',Tu_RFM*100,' %'
    endif

    if ((is_RFM_TBL(1)).or.(is_RFM_TBL(2))) then
       write(*, '(A)') ' --------------------'
       write(*, '(A)') ' TBL parameterization'
       write(*, '(A)') ' --------------------'
       ! Turbulence intensity
       write(*, '(A,F4.1,A)') ' _ Turbulence intensity: ',Tu_TBL*100,' %'
       if (is_RFM_TBL(1)) then
          write(*, '(A)') ' _ Characteristics of inlet TBL at imin:'
          write(*, '(A,F8.5)') '   ~> delta_99 [mm]: d99=',d99_TBL(nr)*1.0e3_wp
          write(*, '(A,I0)')   '   ~> Reynolds based on d99 and reference values: ', &
               int(d99_TBL(nr)*rho_ref*(u_m**2+v_m**2+w_m**2)**0.5/mu_ref)
       if (is_RFM_TBL(2)) then
          write(*, '(A)') ' _ Characteristics of inlet TBL at imax:'
          write(*, '(A,F8.5)') '   ~> delta_99 [mm]: d99=',d99_TBL(nr)*1.0e3_wp
          write(*, '(A,I0)')   '   ~> Reynolds based on d99 and reference values: ', &
               int(d99_TBL(nr)*rho_ref*(u_m**2+v_m**2+w_m**2)**0.5/mu_ref)
       endif
       endif
    endif

  end subroutine display_RFM_summary

end submodule smod_RFM_param
