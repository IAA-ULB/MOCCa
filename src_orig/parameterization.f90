!===============================================================================
!     __  __  ___   ____ ____
!    |  \/  |/ _ \ / ___/ ___|__ _
!    | |\/| | | | | |  | |   / _` |
!    | |  | | |_| | |__| |__| (_| |
!    |_|  |_|\___/ \____\____\__,_|
!
!    Copyright (C) 2026 W. Ryssens and M. Bender
!
!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU Affero General Public License as published
!    by the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU Affero General Public License for more details.
!
!    You should have received a copy of the GNU Affero General Public License
!    along with this program.  If not, see <https://www.gnu.org/licenses/>.
!
!===============================================================================
module parameterization
 !==============================================================================
 ! Hephaestos keywords:
 ! 
 ! PARAMDECL  = [too long to be copied]
 ! READPARAMS = [too long to be copied]
 ! PRINTPARAMS= [too long to be copied]
 ! CHECKPARAMS= [too long to be copied]
 ! BCASTPARAMS= [too long to be copied]
 ! RESETPARAMS= [too long to be copied]
 !==============================================================================
 
 use iso_fortran_env
 use pairingcutoffs
 use nucleon_charge_form_factors, only: FF_GAUSSIAN, FF_FW, nucleon_ff_selection, &
 &                                     nucleon_ff_id, folding_exact_interpolation, &
 &                                     ff_proton, ff_neutron
 
 implicit none
    
    !---------------------------------------------------------------------------
    ! Automatically generated parameters of the parameterization
$PARAMDECL
    !---------------------------------------------------------------------------
    ! Constants that enter the game, together with the e2 from the Coulomb
    ! module.
    !---------------------------------------------------------------------------
    real(KIND=dp) :: hbm(2)         = 20.73551910_dp 
    real(KIND=dp) :: nucleonmass(2) = (/939.565379_dp , 938.272046_dp /)
    ! Hbar times the speed of light, in units of MeV fm
    ! Only used for calculating moments of inertia
    real(KIND=dp) :: hbarclum       = 197.32697_dp 
    !---------------------------------------------------------------------------
    ! Treatment options for the corrections for spurious collective motion
    ! (i) the movement of the center of mass
    !   (a) the one-body part
    !       COM1BODY
    !       --------
    !       0: not included
    !       1: perturbatively included
    !       2: included self-consistently
    integer       :: COM1body = 2
    !   (b) the two-body part
    !       COM1BODY
    !       --------
    !       0: not included
    !       1: perturbatively included
    !       2: included self-consistently
    integer       :: COM2body = 0
    !
    ! (ii)  rotational motion
    !       rotcorr
    !       --------
    !       0: no rotational correction included in the mean-field calculation
    !       1: rotational correction based on the Belyaev moment of inertia
    integer       :: RotCorr  = 0
    ! (iii) vibrational motion
    !       vibcorr
    !       --------
    !       0: no vibrational correction included in the mean-field calculation
    !       1: vibrational correction based on the Belyaev moment of inertia
    !          for rotational motion
    !       2: vibrational correction based on the Belyaev moment of inertia
    !          associated with the quadrupole deformation
    integer       :: Vibcorr   = 0
    !---------------------------------------------------------------------------
    ! Further options for the rotational correction when rotcorr = 1
    ! See G. Scamps et al., Eur. Phys. J. A (2021) 57:333
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Parameters
    real(KIND=dp) :: RotcorrB    = 0, rotcorrC = 0
    ! Whether or not to use a cutoff in the definition of the rotational correction.
    logical       :: rotcorr_cut = .true.
    ! Parameters of the cutoff for the rotational correction
    ! These are initialised to -1,-1, but get set to the corresponding values
    ! of the pairing cutoff if not read from the .param file.
    real(KIND=dp) :: rotcutwindow(2) = -1.0d0 , rotcutmu(2) = -1.0d0
    !---------------------------------------------------------------------------
    ! Further options for the rotational correction when vibcorr = 1
    ! See W. Ryssens et al., Eur. Phys. J. A (2022) 58:246
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    real(KIND=dp) :: vibcorrB = 0, vibcorrL=0, vibcorrD = 0
    !---------------------------------------------------------------------------
    ! Integer, whether or not coulomb is added
    integer       :: coultreatment = 1  
    ! Order of the finite difference discretisation of the laplacian for the 
    ! Coulomb solver
    integer :: CoulOrder = 2
    !---------------------------------------------------------------------------
    ! Stabilisation factors for the stabilised pairing scheme from 
    ! J. Erler et al., EPJA 37, 81-86 (2008).
    real*8 :: Estabp = 0.0d0, Estabn= 0.0d0
    !---------------------------------------------------------------------------
    ! Value of the electron charge, squared
    real(KIND=dp) :: e2 =1.43996446_dp 
    !---------------------------------------------------------------------------
    ! Effective size of the proton to take into account. 
    ! The proton density is folded with a Gaussian
    !   G(r = |r1 - r2|) = (r0 * sqrt(pi))**(-1) * exp[-(r/r0)**2]
    ! If r0 = 0, this is a delta-function and no folding is performed.
    real(KIND=dp) :: protonsize(2) = 0.0
    !---------------------------------------------------------------------------
    ! Parameters governing the charge form factor of the neutron.
    ! It is the difference of two Gaussians with different width
    ! See
    !   Chandra et al, PRC 13, 1976, 245
    !   
    ! G(r = |r1 - r2|) = (r_+ * sqrt(pi))**(-1) * exp[-(r/r_+)**2]
    !                  - (r_+ * sqrt(pi))**(-1) * exp[-(r/r_-)**2]
    !
    ! This array stores the r_+ and r_-  (in that order).
    !---------------------------------------------------------------------------
    real(KIND=dp) :: neutronsize(2) = 0.0
    !---------------------------------------------------------------------------
    ! Selection of the nucleon charge form factors used in the folding, read
    ! from the single string keyword "nucleon_form_factor" of the .param file:
    !   'gaussian' : Gaussians with the protonsize/neutronsize sizes (default)
    !   'galster'  : dipole form factor for protons, Galster for neutrons
    !   'dipole'   : dipole form factor for both species
    ! The selection is case-insensitive. All other ingredients of the folding
    ! (expansion accuracy, kernel construction) are determined internally.
    !---------------------------------------------------------------------------
    character(len=20) :: nucleon_form_factor = 'gaussian'
    !---------------------------------------------------------------------------
    ! Deprecated integer switch of the old .param files (0 = gaussian,
    ! 1 = galster, 2 = fw). Not a documented keyword: the reader remaps it
    ! onto the string above with a deprecation notice.
    !---------------------------------------------------------------------------
    integer :: nucleon_form_factor_old = -1
    !---------------------------------------------------------------------------
    ! Deprecated keyword, retained for backwards compatibility of older .param
    ! files: when .false., the legacy non-exact gauss_1D folding route is used
    ! instead of the (default) exact gamma_1D interpolation.
    logical :: exact_coulomb_folding = .true.
    !---------------------------------------------------------------------------
    ! Deprecated keyword; no longer supported (the harmonic-oscillator COM
    ! correction is not implemented by the Gaussian-expansion folding). Only
    ! present so that old .param files with hocomform=.false. still read;
    ! hocomform=.true. aborts the run.
    logical :: hocomform_old = .false.
    !---------------------------------------------------------------------------
    ! The internal selection and the Gaussian expansions of the form factors
    ! live in nucleon_charge_form_factors (nucleon_ff_id, folding_exact_
    ! interpolation, ff_proton, ff_neutron); they are set by the reader below.
    !---------------------------------------------------------------------------
    ! Whether to treat the inclusion of the nucleon form factors in the Coulomb
    ! module selfconsistently or not.
    logical       :: nucleonsize_selfconsistent=.true.
    !---------------------------------------------------------------------------
    ! Small non-zero value that can be used in a .func file to safeguard against
    ! division by zero in density dependent terms. 
    real(KIND=dp) :: eps =1d-20
    !===========================================================================
    ! ATTENTION: the following parameters are all intended to reenable 
    !            functionality that was found to be "suboptimal". Either these
    !            were true errors or things that did not work as desired. 
    !            Calculations with these flags enables should be handled with
    !            utmost care.
    ! 
    ! NeutronCoulombError:
    ! -------------------- 
    !   If you set this to .true., the charge form factor of the neutron will 
    !   not be taken into account correctly for single-particle hamiltonian. 
    !   This was the way the original GSk1 and GSk2 parameterizations were 
    !   fitted, and this is retained here for reproducing those calculations.
    logical :: neutroncoulomberror = .false.
    !===========================================================================
    ! Overloading the pow() and lr_pow functions to safely take powers of real 
    ! and complex functions on the mesh.
    interface pow
      module procedure pow_real
      module procedure pow_complex
    end interface
    interface lr_pow
       module procedure lr_pow_real
      module procedure lr_pow_complex
    end interface
    !===========================================================================

contains
    
   subroutine readparameterization(name_param, func_name) 
    !---------------------------------------------------------------------------
    ! Read the parameterization information from the .param file.
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input:
    !   name_param :  character, name of the parameterization
    !   func_name  :  character, name of the functional file used to 
    !                 compile the code. Used for consistency checking.
    ! Side-effects:
    !  - folding matrices for dealing with nucleon form factors get allocated 
    !    if needed for this parameterization
    !---------------------------------------------------------------------------
    use nucleon_charge_form_factors, only: nucleon_ff_expansions

    character(len=20) :: name, func_file, toopen, toread
    character(len=*), intent(in) :: name_param, func_name
    integer           :: io
    logical           :: exists, dep_file
#if(USE_MPI>0)
    integer                             :: mpi_err
#endif

    ! predefined options
    namelist /skf/ name, func_file, hbm, e2, COM1body, COM2body, coultreatment,&
    &              protonsize, nucleonsize_selfconsistent, neutronsize,        &
    &              exact_coulomb_folding, nucleon_form_factor,                 &
    &              nucleon_form_factor_old, hocomform_old, rotcorr, rotcorrb, rotcorrc,&
    &              coulorder,Estabp, Estabn, neutroncoulomberror, cutneutron,  &
    &              cutproton, CutType,  rotcorr_cut, rotcutwindow, rotcutmu,   &
    &              vibcorr, vibcorrb, vibcorrl, vibcorrd, eps, pairingmu,      &
    ! Those generated by Hephaestos
    $READPARAMS                        

    ! Only the very first MPI rank does the reading 
    if(MPI_RANK.eq.0) then
      ! Trying some options for the .param file
      ! - name_param.param
      ! - NAME_PARAM.param (transfer everything to caps)
      ! - name_param.param (transfer everything to lowercase)
      ! - forces.param
      ! If none of these options work, stop.
      toopen = trim(name_param)//'.param'
      inquire(exist=exists, file=toopen)
      if( .not. exists) then   
        toopen = trim(to_upper(name_param))//'.param'
        inquire(exist=exists, file=toopen)
        if(.not.exists) then
          toopen = trim(to_lower(name_param))//'.param'
          inquire(exist=exists, file=toopen)
          if(.not.exists) then
            toopen = trim('forces.param')  
            inquire(exist=exists, file=toopen)
            if(.not.exists) then
              print *, 'No parameterization file found.'
              print *, 'Valid filenames:'
              print *, ' - {param}.param (as-is)'
              print *, ' - {PARAM}.param (all uppercase)'
              print *, ' - {param}.param (all lowercase)'
              print *, ' - forces.param'
              call stp('')
            endif
          endif
        endif
      endif  
          
      !---------------------------------------------------------------------------
      ! Deprecation screen: the .param file may still use the retired integer
      ! nucleon_form_factor switch or hocomform. Those cannot be read into
      ! the character keyword, so when present the file is copied with the
      ! deprecated keywords renamed onto their _old placeholders, which the
      ! namelist below declares as well; a deprecation notice is printed.
      !---------------------------------------------------------------------------
      toread = toopen
      dep_file = .false.
      call screen_deprecated_ff(toopen, toread, dep_file)

      open(unit=12, file=toread,iostat=io)

      if (io.ne.0) then
        call stp("Problem opening the parameterization file!")
      endif

      do 
        read (unit=12, nml=skf, iostat=io)        ! Read the parameterization info
        if(io.ne. 0 .and. io.ne.iostat_end .and.  &
          &    (adjustl(to_upper(name_param)) .eq. adjustl(to_upper(name)))) then

          call find_nml_error('&skf', 12)

        elseif(io .ne. 0 .and. io.ne.iostat_end) then
          ! Something went wrong, but the file isn't at its end yet
          ! Maybe we read a parameter that doesn't exist for this EDF-type?
          ! Maybe something else; in any case, we proceed to the next &SKF/ 
          call resetparameterization()
          cycle
        elseif(io.eq.iostat_end) then
          call stp('Parameterization not found on .param file.')
        endif
          
        name = to_upper(name)  ; func_file = to_upper(func_file)
        if(adjustl(to_upper(name_param)) .eq. adjustl(name)) then 
          ! Found the parameterization
          exit
        else
         ! Reset all values
          call resetparameterization()
        endif
      enddo
      if (dep_file) then
        ! remove the rewritten temporary copy, never the original file
        close(12, status='delete', iostat=io)
      else
        close(12)
      endif
      !-------------------------------------------------------------------------
      ! Some sanity checks
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! a) does the type of functional match the compiled code?
      if(adjustl(func_file) .ne. adjustl(func_name)) then
        print *, '============================================================='
        print *, ' .func file used for compilation      = ', adjustl(func_name)
        print *, ' .func file for this parameterization = ', adjustl(func_file)
        print *, '============================================================='
        call stp('')
      endif 
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! b) does the name of the parameterization match the file?
      if(adjustl(to_upper(name_param)) .ne. adjustl(name)) then
        print *, '============================================================='
        print *, ' .param asked for = ', adjustl(name_param)
        print *, ' .param read      = ', adjustl(name)
        print *, '============================================================='
        call stp('')
      endif 
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! c) Have all requested parameters been read?
      !    Hephaestos generates a list of 'if' conditions to check what 
      !    parameters are equal to their initializer values
$CHECKPARAMS
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! d) Are the Coulomb options consistent? 
      ! -> periodic boundary calculations without neutralizing electron 
      !    background will fail.
      ! -> the implementation of the Slater approximation is simply incorrect
      !    when (i)  including finite-size effects for the charge densities
      !         (ii) including electron background in pasta calculations
#if(PASTA == 0) 
#if(USE_Periodic == 1)
      if(coultreatment .ne. 0) then 
        print *, '============================================================='
        print *, ' The current implementation does not support using periodic '
        print *, ' boundary conditions for calculations of finite nuclei.     '
        print *, ' Without a neutralizing background of electrons, the Coulomb'
        print *, ' potential is not periodic. '
        print *, '============================================================='
        call stp('')
      endif
#endif
#endif

      if((any(protonsize.ne.0.0d0) .or. any(neutronsize.ne.0.0d0)).and. &
      &                                                 coultreatment.eq.1) then
        print *, '============================================================='
        print *, ' The current implementation of the Slater Coulomb exchange   '
        print *, ' is incorrect when the finite size of the nucleonic charge   '
        print *, ' densities are included.'
        print *, '============================================================='
        call stp('')
      endif

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! e) deprecated form-factor keywords and resolution of the selection
      if (nucleon_form_factor_old >= 0) then
        print *, 'DEPRECATION WARNING: integer nucleon_form_factor = ', &
        &        nucleon_form_factor_old, ' in ', adjustl(toopen)
        print *, '  Use the string keyword instead:                          '
        print *, '    nucleon_form_factor = ''gaussian'' / ''galster'' / ''dipole'''
        if (adjustl(to_upper(nucleon_form_factor)) .eq. 'GAUSSIAN') then
          ! the string keyword was not set explicitly: remap the integer
          select case (nucleon_form_factor_old)
          case (0)
            nucleon_form_factor = 'gaussian'
          case (1)
            nucleon_form_factor = 'galster'
          case (2)
            nucleon_form_factor = 'fw'
          case default
            print *, '============================================================='
            print *, ' Unknown integer nucleon_form_factor = ', &
            &        nucleon_form_factor_old
            print *, '============================================================='
            call stp('')
          end select
        end if
      end if

      if (hocomform_old) then
        print *, '============================================================='
        print *, ' hocomform is no longer supported: the harmonic-oscillator   '
        print *, ' COM correction is not implemented by the folding routines.  '
        print *, '============================================================='
        call stp('')
      end if

      if (.not. exact_coulomb_folding) then
        print *, 'DEPRECATION WARNING: exact_coulomb_folding = .false. selects '
        print *, ' the legacy, non-exact gauss_1D folding route; this option   '
        print *, ' will be retired.                                            '
      end if

      if ((nucleon_ff_id .ne. FF_GAUSSIAN .or. &
      &    any(abs(protonsize) .gt. 0.0_dp) .or. any(abs(neutronsize) .gt. 0.0_dp)) &
      &   .and. coultreatment .eq. 1) then
        print *, 'WARNING: the Slater Coulomb exchange energy is computed as  '
        print *, ' rho_charge**(4/3); a folded charge density takes negative  '
        print *, ' values and this energy will be NaN.                        '
      end if

      folding_exact_interpolation = exact_coulomb_folding

      ! Resolve the string keyword onto the internal selection.
      nucleon_ff_id = nucleon_ff_selection(nucleon_form_factor)
      if (nucleon_ff_id < 0) then
        print *, '============================================================='
        print *, ' Unknown nucleon_form_factor = "', adjustl(nucleon_form_factor),&
        &        '" in parameterization ', adjustl(name), '.'
        print *, ' Valid selections: gaussian, galster, dipole.               '
        print *, '============================================================='
        call stp('')
      else if (nucleon_ff_id == FF_FW) then
        print *, '============================================================='
        print *, ' The Friedrich-Walcher (fw) nucleon form factor has no       '
        print *, ' Gaussian expansion and cannot be used for folding.          '
        print *, '============================================================='
        call stp('')
      end if


#if(PASTA > 0)
      if(coultreatment.eq.1) then
        print *, '============================================================='
        print *, ' The current implementation of the Slater Coulomb exchange   '
        print *, ' is incorrect when the electron background is included.      '
        print *, '============================================================='
        call stp('')
      endif
#endif
    endif
    
#if(USE_MPI > 0)
    !---------------------------------------------------------------------------
    ! Broadcasting all relevant variables
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -   
    ! a) generic parameterization options
    call MPI_BCAST(hbm      , 2, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(COM1body , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(COM2body , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(eps      , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -   
    ! b) Coulomb options
    call MPI_BCAST(coultreatment      , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(coulorder          , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(protonsize         , 2, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(neutronsize        , 2, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(hocomform_old      , 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(exact_coulomb_folding, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(nucleon_ff_id, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    
    call MPI_BCAST(neutroncoulomberror       , 1, MPI_LOGICAL, 0, &
    &                                                MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(nucleonsize_selfconsistent, 1, MPI_LOGICAL, 0, &
    &                                                MPI_COMM_WORLD, mpi_err)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -   
    ! c) collective correction options
    call MPI_BCAST(rotcorr      , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(vibcorr      , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(rotcorrb     , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(rotcorrc     , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(rotcutwindow , 2, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(rotcutmu     , 2, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(vibcorrb     , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(vibcorrl     , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(vibcorrd     , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)

    call MPI_BCAST(hocomform_old, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(rotcorr_cut  , 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(nucleonsize_selfconsistent, 1, MPI_LOGICAL, 0, &
    &                                                MPI_COMM_WORLD, mpi_err)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -   
    ! d) pairing options
    call MPI_BCAST(Estabp      , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(Estabn      , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(cutneutron  , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(cutproton   , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(pairingmu   , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(cuttype     , 1, MPI_integer, 0, MPI_COMM_WORLD, mpi_err)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -   
    ! e) parameters of the Skyrme EDF
    !    Note: these broadcast calls are auto-generated by Hephaestos  
$BCASTPARAMS
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -   
    ! Nobody moves until everybody has the correct parameters ...
    call MPI_barrier(MPI_COMM_WORLD, mpi_err)
#endif
    
    !---------------------------------------------------------------------------
    ! Bookkeeping to be done by all MPI_ranks
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! a) setting the rotcutwindow and rotcorrmu parameters
    !    (when not read from the .param file)
    if(any(rotcutwindow .lt. 0.0d0)) then
      rotcutwindow(1) = cutneutron
      rotcutwindow(2) = cutproton
    endif
    if(any(rotcutmu .lt. 0.0d0)) then
      rotcutmu = pairingmu
    endif
    ! b) building the Gaussian expansions of the nucleon charge form factors
    !    for the resolved selection; these are handed to the folding routines
    !    by the callers.
    call nucleon_ff_expansions(nucleon_ff_id, protonsize, neutronsize, &
    &                          ff_proton, ff_neutron)
   
  end subroutine readparameterization

  subroutine screen_deprecated_ff(filename, toread, rewritten)
    !---------------------------------------------------------------------------
    ! Screen a .param file for deprecated form-factor keywords that cannot be
    ! read by the current namelist:
    !   - an integer value for nucleon_form_factor (the keyword is now a
    !     string; gfortran rejects the integer literal for a character member)
    !   - hocomform (retired keyword, renamed onto the hocomform_old
    !     placeholder so that old files keep reading)
    ! If any of these are found, a rewritten copy "<file>.ffdep" is produced
    ! in which the offending keyword names are renamed; the caller reads that
    ! copy instead of the original file (and deletes it afterwards).
    !---------------------------------------------------------------------------
    character(len=*), intent(in)  :: filename
    character(len=*), intent(out) :: toread
    logical, intent(out)          :: rewritten

    character(len=2048) :: line
    integer             :: io, iin, iout
    logical             :: nff_num, hocom

    toread     = filename
    rewritten  = .false.
    nff_num    = .false.
    hocom      = .false.

    open(newunit=iin, file=filename, status='old', action='read', iostat=io)
    if (io .ne. 0) return

    ! First pass: does the file use any of the deprecated keywords?
    do
      read(iin, '(A)', iostat=io) line
      if (io .ne. 0) exit
      if (.not. nff_num) nff_num = nff_numeric_value(line)
      if (.not. hocom)   hocom   = keyword_assigned(line, 'HOCOMFORM')
    end do
    rewind(iin)

    if (.not. nff_num .and. .not. hocom) then
      close(iin)
      return
    end if

    ! Second pass: copy the file, renaming the deprecated keywords.
    open(newunit=iout, file=trim(filename)//'.ffdep', status='replace', &
    &    action='write', iostat=io)
    if (io .ne. 0) then
      close(iin)
      call stp('Cannot create the deprecation copy of the .param file.')
    end if

    do
      read(iin, '(A)', iostat=io) line
      if (io .ne. 0) exit
      if (nff_num .and. nff_numeric_value(line)) then
        call rename_keyword(line, 'NUCLEON_FORM_FACTOR')
      end if
      if (hocom .and. keyword_assigned(line, 'HOCOMFORM')) then
        call rename_keyword(line, 'HOCOMFORM')
      end if
      write(iout, '(A)') trim(line)
    end do

    close(iin)
    close(iout)

    rewritten = .true.
    toread    = trim(filename)//'.ffdep'

    print *, 'DEPRECATION WARNING in ', adjustl(filename), ':'
    if (nff_num) then
      print *, ' - integer nucleon_form_factor switch found; use the string  '
      print *, '   keyword nucleon_form_factor = ''gaussian''/''galster''/''dipole'''
    end if
    if (hocom) then
      print *, ' - hocomform found; it is no longer supported and is ignored '
      print *, '   (the run aborts if it was set to .true.).                  '
    end if

  end subroutine screen_deprecated_ff

  function nff_numeric_value(line) result(is_num)
    !---------------------------------------------------------------------------
    ! True when the line assigns an unquoted, numeric value to the
    ! nucleon_form_factor keyword (case-insensitive comparison).
    !---------------------------------------------------------------------------
    character(len=*), intent(in) :: line
    logical :: is_num
    character(len=len(line)) :: upper
    integer :: p, q

    is_num = .false.
    upper  = to_upper(line)
    p = index(upper, 'NUCLEON_FORM_FACTOR')
    if (p .eq. 0) return
    q = p + len('NUCLEON_FORM_FACTOR')
    if (q .le. len(line)) then
      if (upper(q:q) .eq. '_') return   ! a longer name, e.g. ..._OLD
    end if
    q = value_position(upper, q)
    if (q .eq. 0) return
    ! quoted values are strings, not the deprecated integer
    if (upper(q:q) .eq. '''' .or. upper(q:q) .eq. '"') return
    is_num = scan(upper(q:q), '+-.0123456789') .gt. 0
  end function nff_numeric_value

  function keyword_assigned(line, keyword) result(found)
    !---------------------------------------------------------------------------
    ! True when the (uppercased comparison of the) line contains
    ! "<keyword> =".
    !---------------------------------------------------------------------------
    character(len=*), intent(in) :: line, keyword
    logical :: found
    character(len=len(line)) :: upper
    integer :: p, q

    found = .false.
    upper = to_upper(line)
    p = index(upper, trim(keyword))
    if (p .eq. 0) return
    q = p + len_trim(keyword)
    q = value_position(upper, q)
    found = (q .ne. 0)
  end function keyword_assigned

  function value_position(upper, from) result(pos)
    !---------------------------------------------------------------------------
    ! Position of the first non-blank character following the '=' that comes
    ! after position "from"; 0 when the '=' is missing or the line runs out.
    !---------------------------------------------------------------------------
    character(len=*), intent(in) :: upper
    integer, intent(in)          :: from
    integer :: pos, q

    pos = 0
    q = from
    do while (q .le. len(upper) .and. upper(q:q) .eq. ' ')
      q = q + 1
    end do
    if (q .gt. len(upper)) return
    if (upper(q:q) .ne. '=') return
    q = q + 1
    do while (q .le. len(upper) .and. &
    &         (upper(q:q) .eq. ' ' .or. upper(q:q) .eq. achar(9)))
      q = q + 1
    end do
    if (q .gt. len(upper)) return
    pos = q
  end function value_position

  subroutine rename_keyword(line, keyword)
    !---------------------------------------------------------------------------
    ! Rename the first occurrence of <keyword> in the line to
    ! <keyword>//'_OLD' (the value is untouched).
    !---------------------------------------------------------------------------
    character(len=*), intent(inout) :: line
    character(len=*), intent(in)    :: keyword
    character(len=len(line))        :: rest
    integer :: p

    p = index(to_upper(line), trim(keyword))
    if (p .eq. 0) return
    rest = line(p + len_trim(keyword):)
    line = line(:p-1)//trim(keyword)//'_OLD'//rest
  end subroutine rename_keyword
    
  subroutine resetparameterization()
    !---------------------------------------------------------------------------
    ! Reset all values that can be read from a .param file to defaults.
    !---------------------------------------------------------------------------
    ! Reset physical constants 
    hbm            = 20.73551910_dp 
    nucleonmass(1) = 939.565379_dp 
    nucleonmass(2) = 938.272046_dp 
    hbarclum       = 197.32697_dp 
    e2             = 1.43996446_dp 
    ! COM treatment
    COM1body = 2      ;  COM2body = 0
    ! Coulomb
    coultreatment = 1 ; coulorder = 2
    neutroncoulomberror = .false.
    protonsize = 0.0d0 ; neutronsize= 0.0d0 
    nucleonsize_selfconsistent = .true.
    hocomform_old = .false.
    exact_coulomb_folding = .true.
    folding_exact_interpolation = .true.
    nucleon_form_factor = 'gaussian'
    nucleon_form_factor_old = -1
    nucleon_ff_id = FF_GAUSSIAN
    if (allocated(ff_proton%term))  deallocate(ff_proton%term)
    if (allocated(ff_neutron%term)) deallocate(ff_neutron%term)
    ! Numerical safeguard
    eps        = 1d-20
    ! Rotational and vibrational corrections
    rotcorr    = 0
    rotcorrb   = 0 ; rotcorrc = 0
    vibcorrb   = 0 ; vibcorrl = 0 ; vibcorrd = 0
    rotcorr_cut  = .true.
    rotcutwindow = -1 
    rotcutmu     = -1.0d0
    ! Pairing options
    cutneutron = 5.0 ; cutproton  = 5.0
    cuttype    = 1
    PairingCut = 0   ; PairingMu =0.5
    Estabn = 0.0 ; Estabp = 0.0
    
    ! Reset paramets generated by Hephaestos
$RESETPARAMS 
  end subroutine resetparameterization
  
  subroutine printparameterization(param_name, func_name)
    !---------------------------------------------------------------------------
    ! Printing the available information on the parameterization/functional.
    !
    !---------------------------------------------------------------------------
    character(len=*), intent(in) :: param_name, func_name
    
    1 format (80('-'))
    2 format (' Parameterization name',  5x, 20a)
    3 format (' Functional name      ',  5x, 20a)
    4 format (' - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -')
    5 format (' Parameters' )
    
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -    
    7  format (' Coulomb Treatment = ', i2)
    70 format ('   No direct, nor exchange energy.')
    71 format ('   Direct and exchange included.')
    72 format ('   Only Direct contribution included.') 
  
    73 format ('   Discretisation of laplacian: ', i3, '-point stencil.')

    8  format ('   Protonsize  = ', 2f8.3, /,                                  &
    &          '   Neutronsize = ', 2f8.3 )
    ! To be modified with the new form factors but I'm not sure to understant the logic with the different neutron size ... Emilien
    80 format ('   Nucleon form factor  = ', a)
    81 format ('   Proton form factor  = One Gaussian')
    82 format ('   Proton form factor  = Difference of two Gaussians')
    83 format ('   Neutron form factor = One Gaussian')
    84 format ('   Neutron form factor = Difference of two Gaussians')
    
    85 format ('   Folding included self-consistently.')
    86 format ('   Folding not included self-consistently.')

    88 format ('   Legacy (non-exact) gauss_1D folding route selected.')
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -    
    9  format (' Center-of-mass options')
    93 format ('   One-body: self-consistent')
    92 format ('   One-body: perturbative')
    91 format ('   One-body: not included')
    96 format ('   Two-body: self-consistent')
    95 format ('   Two-body: perturbative')
    94 format ('   Two-body: not included')
#if(PASTA > 0)
    97 format ('   Nuclear pasta calculation: all COM1/2BODY options inactive')
#endif
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -    
    103 format(' Rotational & vibrational correction ')
    104 format('    Not included.')
    105 format('    Included.    ')
   1051 format('     -> Attention: only calculated every ', i3, ' iterations.') 
    106 format('    Rot. Param. b =', f6.3)
    107 format('                c =', f6.3)
   1071 format('    Vib. Param. d =', f6.3)
   1072 format('                l =', f6.3)
   1073 format('                b =', f6.3)
    108 format('    Cutoff :     ACTIVE')
   1081 format('      window      =', 2f6.3, ' (MeV)')
   1082 format('      mu          =', 2f6.3, ' (MeV)')
    109 format('    Cutoff : NOT ACTIVE')
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -    
    100 format( ' Elementary Constants')
    101 format(" e^2            = ", f11.8 ,' (sqrt(MeV fm)) ')
    102 format(" hbar^2/(2*mn)  = ", f11.8 ,' (MeV fm^2)'&
    &           ,/," hbar^2/(2*mp)  = ", f11.8 ,' (MeV fm^2)')
    200 format( ' Numerical details ')
    201 format( '   epsilon = ', es15.8) 

    999 format ('!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!',/&
    &           '!  Attention: neutroncoulomberror = .true.',                 /&
    &           '!  Neutron finite size not correctly propagated to sp-ham.', /&
    &           '!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!-!')  
    
    
    print 1
    print 2, adjustl(param_name)
    print 3, adjustl(func_name)
    print 4
    print 5
    
$PRINTPARAMS
    
    print 4

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! All coulomb options
    print 7, coultreatment
    select case(Coultreatment)
    case(0)
      print 70
    case(1)
      print 71
    case(2)
      print 72
    end select 

    print 73, 2*coulorder+1
    
    print 8, protonsize, neutronsize
    print 80, adjustl(nucleon_form_factor)
    if(any(protonsize.ne.0.0d0) .or. any(neutronsize.ne.0.0d0)) then
        if(protonsize(2).ne.0.0d0) then
            print 82
        elseif(protonsize(1).ne.0.0d0) then
            print 81
        endif
        if(neutronsize(2).ne.0.0d0) then
            print 84
        elseif(neutronsize(1).ne.0.0d0) then
            print 83
        endif
      if(nucleonsize_selfconsistent) then
        print 85
      else
        print 86
      endif
      if(.not. exact_coulomb_folding) then
          print 88
      endif
    endif

    if(neutroncoulomberror .and. nucleonsize_selfconsistent) then
      print 999
    endif
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    print 4
    print 9
    select case (COM1body)
    case(0)
      print 91
    case(1)
      print 92
    case(2)
      print 93
    end select
    select case (COM2body)
    case(0)
      print 94
    case(1)
      print 95
      print 1051, printiter
    case(2)
      print 96
      call stp('Self-consistent inclusion of the two-body center of mass',  &
      &        ' correction is not available.')
    end select
#if(PASTA > 0)
    print 97
#endif
  
    print 4
    print 103
    select case(rotcorr)
    case(0)
      print 104
    case(1)   
      print 105
      print 1051, printiter
      print 106, rotcorrb
      print 107, rotcorrc
      print 1071, vibcorrd
      print 1072, vibcorrl
      print 1073, vibcorrb
      
      if(rotcorr_cut) then
          print 108
          print 1081, rotcutwindow
          print 1082, rotcutmu
      else
          print 109
      endif      
    case DEFAULT
      call stp( 'Illegal value of RotCorr')
    end select
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -    
    ! Constants
    print 4
    print 100
    print 101, e2
    print 102, hbm
    
    print 200
    print 201, eps
  end subroutine printparameterization

  !=============================================================================
  ! Functions for safely taking powers of densities, avoiding negative numbers 
  ! raised to powers that are 0 or negative. This is located in this file
  ! becasue the safeguard parameter eps is part of a parameterization.
  !============================================================================= 
  pure function pow_real(f,alpha) result(pf)
    !---------------------------------------------------------------------------
    ! Safely take powers of a REAL density f, avoiding the raising of negative 
    ! numbers to powers that are 0 or negative. This is achieved by adding a 
    ! small (positive value) to the density.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in) :: f(mv), alpha
    real(KIND=dp)             :: pf(mv)

    if(alpha .lt. 0) then
      pf = (f + eps)**(alpha)
    else
      pf = (f)**(alpha)
    endif
  end function pow_real

  pure function pow_complex(f,alpha) result(pf)
    !---------------------------------------------------------------------------
    ! Take powers of a COMPLEX density.
    !
    ! No safeguard is necessary; complex exponentiation is well-defined; it
    ! is maintained however to as closely replicate pow_real
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in) :: f(mv)
    real(KIND=dp), intent(in)    :: alpha
    complex(KIND=dp)             :: pf(mv)

    if(alpha .lt. 0) then
      pf = (f + eps)**(alpha)
    else
      pf = (f)**(alpha)
    endif
  end function pow_complex

  pure function lr_pow_real(f,df, alpha) result(pf)
    !---------------------------------------------------------------------------
    ! Safely calculate the linearisation of the power of a REAL density f, while
    ! avoiding the raising of negative numbers to powers that are 0 or negative. T
    ! This is achieved by adding a small (positive value) to the density.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(in) :: f(mv), df(mv), alpha
    real(KIND=dp)             :: pf(mv)

    if((alpha-1) .lt. 0) then
      pf = alpha * (f + eps)**(alpha - 1) * df
    else
      pf = alpha * (f)**(alpha-1)         * df
    endif
  end function lr_pow_real

  pure function lr_pow_complex(f,df,alpha) result(pf)
    !---------------------------------------------------------------------------
    ! Safely calculate the linearisation of the power of a REAL density f, while
    ! avoiding the raising of negative numbers to powers that are 0 or negative. T
    ! This is achieved by adding a small (positive value) to the density.
    !---------------------------------------------------------------------------
    complex(KIND=dp), intent(in) :: f(mv), df(mv)
    real(KIND=dp), intent(in) :: alpha
    complex(KIND=dp)             :: pf(mv)

    if((alpha-1) .lt. 0) then
      pf = alpha * (f + eps)**(alpha - 1) * df
    else
      pf = alpha * (f)**(alpha-1)         * df
    endif
  end function lr_pow_complex

  !=============================================================================
  ! Various functions that might be useful to define coupling constants in 
  ! the .func files.
  !=============================================================================
  
  real(KIND=dp) function Cc(t,x,p,s,it) result(c)
    !---------------------------------------------------------------------------
    ! Michaels convention for coupling coefficients of central Skyrme terms.
    ! 
    !
    ! C^+/-_cST       +              -
    !              t      tx      t    tx
    !       
    !    c00     +3/8     0     +5/8  +1/2 
    !    c01     -1/8   -1/4    +1/8  +1/4
    !    c10     -1/8   +1/4    +1/8  +1/4
    !    c11     -1/8     0     +1/8   0
    !---------------------------------------------------------------------------
    
    integer, intent(in)      :: p,s,it
    real(KIND=dp),intent(in) :: t,x
    
    c = 0
    
    select case(p)
    !---------------------------------------------------------------------------
    case(+1) ! C^+_c
      select case(s)          ! C^+_cS  
        case(0)               ! C^+_c0 
          select case(it)     ! C^+_c0T
          case(0)
            c = +3.0/8.0 * t                     ! C^+_c00
          case(1)
            c = -1.0/8.0 * t  - 1.0/4.0 * t * x  ! C^+_c01 
          end select
        case(1)               ! C^+_c1 
          select case(it)     ! C^+_c1T
          case(0)
            c = -1.0/8.0 * t  + 1.0/4.0 * t * x  ! C^+_c10
          case(+1)
            c = -1.0/8.0 * t                     ! C^+_c11
          end select
      end select
    !---------------------------------------------------------------------------
    case(-1) ! C^-_c
      select case(s)          ! C^-_cS  
        case(0)               ! C^-_c0 
          select case(it)     ! C^-_c0T
          case(0)
            c = +5.0/8.0 * t  + 1.0/2.0 * t * x  ! C^-_c00
          case(1)
            c = +1.0/8.0 * t  + 1.0/4.0 * t * x  ! C^-_c01 
          end select
        case(1)               ! C^-_c1 
          select case(it)     ! C^-_c1T
          case(0)
            c = +1.0/8.0 * t  + 1.0/4.0 * t * x  ! C^-_c10
          case(+1)
            c = +1.0/8.0 * t                     ! C^-_c11
          end select
      end select
    end select
    !---------------------------------------------------------------------------
  end function Cc

  real(KIND=dp) function Ct(t,p,it) result(c)
    !--------------------------------------------------------------------------
    ! Generic coupling coefficients of tensor and LS Skyrme terms.
    !--------------------------------------------------------------------------
    ! C^+/-_tST    +       -
    !              t       t        
    !    c10     +1/4    +3/4
    !    c11     -1/4    +1/4
    !--------------------------------------------------------------------------
    integer, intent(in)      :: p,it
    real(KIND=dp),intent(in) :: t
    
    c = 0

    select case(p)
    !--------------------------------------------------------------------------
    case(+1) ! C^+_t
      select case(it)
      case(0)
        c =  1.0_dp/4.0_dp * t  ! C^+_t10
      case(+1)
        c = -1.0_dp/4.0_dp * t  ! C^+_t11
      end select
    !--------------------------------------------------------------------------
    case(-1) ! C^-_t
      select case(it)
      case(0)
        c =  3.0_dp/4.0_dp * t  ! C^-_t10
      case(+1)
        c =  1.0_dp/4.0_dp * t  ! C^-_t11
      end select
    end select

  end function Ct


end module parameterization
