module functional
 !==============================================================================
 !
 ! Module containing the means to calculate (and print) the mean-field energy, 
 ! as well as all the mean-field potentials.
 !
 ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 ! Hephaestos keywords
 !
 ! NTERMS           : $NTERMS
 ! QUADRI           : $QUADRI
 ! Declaration      : [WAY TOO LONG TO INCLUDE HERE]
 ! Calccoef         : [WAY TOO LONG TO INCLUDE HERE]
 ! Calculation      : [WAY TOO LONG TO INCLUDE HERE]
 ! Total_EVEN       : [WAY TOO LONG TO INCLUDE HERE]
 ! Total_ODD        : [WAY TOO LONG TO INCLUDE HERE]
 ! Total_BI         : [WAY TOO LONG TO INCLUDE HERE]
 ! Total_TRI        : [WAY TOO LONG TO INCLUDE HERE]
 ! Total_QUAD       : [WAY TOO LONG TO INCLUDE HERE]
 ! Total_DD         : [WAY TOO LONG TO INCLUDE HERE]
 ! PAIRTOTAL_PROTON : [WAY TOO LONG TO INCLUDE HERE]
 ! PAIRTOTAL_NEUTRON: [WAY TOO LONG TO INCLUDE HERE]
 !
 ! PrintCOEF_iso    : [WAY TOO LONG TO INCLUDE HERE]
 ! PrintCOEF_pair   : [WAY TOO LONG TO INCLUDE HERE]
 ! Print            : [WAY TOO LONG TO INCLUDE HERE]
 ! Calcpotentials   : [WAY TOO LONG TO INCLUDE HERE]
 ! Calcpotentials_PERTURBED   : [WAY TOO LONG TO INCLUDE HERE]
 ! SkyrmeAction     : [WAY TOO LONG TO INCLUDE HERE]
 ! PairingAction    : [WAY TOO LONG TO INCLUDE HERE]
 ! ERear            : [WAY TOO LONG TO INCLUDE HERE]
 !
 ! POTENTIALPRECON  : [WAY TOO LONG TO INCLUDE HERE]
 ! CLEANING         : [WAY TOO LONG TO INCLUDE HERE]
 ! POTENTIALNUMBER  : [WAY TOO LONG TO INCLUDE HERE]
 ! WRITEPOTENTIALS  : [WAY TOO LONG TO INCLUDE HERE]
 ! READPOTENTIALS   : [WAY TOO LONG TO INCLUDE HERE]
 ! 
 ! WRITEPOTENTIALS_HDF5 : [WAY TOO LONG TO INCLUDE HERE]
 ! READPOTENTIALS_HDF5 : [WAY TOO LONG TO INCLUDE HERE]
 ! 
 !
 ! TR               : $TR
 ! NTR              : $NTR
 ! N2               : $N2
 ! N3               : $N3
 ! N1DELTA          : $N1DELTA
 ! N2DELTA          : $N2DELTA
 ! N3DELTA          : $N3DELTA
 ! SYMDELTA         : $SYMDELTA
 !
 ! DTEMPSPH         : $DTEMPSPH
 ! D2TEMPSPH        : $D2TEMPSPH
 ! D3TEMPSPH        : $D3TEMPSPH
 ! LAPTEMPSPH       : $LAPTEMPSPH
 !
 ! D1TEMPDELTA      : $D1TEMPDELTA
 ! D2TEMPDELTA      : $D2TEMPDELTA
 ! D3TEMPDELTA      : $D3TEMPDELTA
 ! LAPTEMPDELTA     : $LAPTEMPDELTA
 !
 ! TAUSCALAR        : $TAUSCALAR
 ! TAUTENSOR        : $TAUTENSOR
 ! TAUPRESENT       : $TAUPRESENT
 !
 ! K2POT            : [WAY TOO LONG TO INCLUDE HERE]
 ! K4POT            : [WAY TOO LONG TO INCLUDE HERE]
 !------------------------------------------------------------------------------
 ! A density F_L_R is stored as
 !
 !      F_L_R (mv, [cartesian indices], [isospin indices])
 !             |     |                            |
 !             > spatial indices                  |
 !                   |                            |
 !                   > all cartesian indices      |
 !                                                > isospin indices
 !                                                  4 for normal densities
 !                                                     (n, p, 0, 1)
 !                                                  2 for pairing densities
 !                                                     (n,p)
 !
 !==============================================================================
 use compilation, only: dp
 use geninfo, only: dv, dx, inversetemp, meshgrid, meshindex,          &
                    mpi_rank, mv, neutrons, nx, ny, nz, pi, protons,   &
                    reduZ, rps, simulate_spherical_bc,                 &
                    store_derivatives, stp
 use densities, only: CompNablaMelements, denddpsi, denpsi,              &
                     Density, print_maxval,                            &
                     sx_rho, sx_rho_antisym, sy_rho, sy_rho_antisym,    &
                     sz_rho, sz_rho_antisym
 ! The raw EDF couplings (t0, x3, sigma_b, t1n2, ...) are functional-
 ! dependent: which names exist and are referenced by the generated code
 ! differs per .func file.  Hephaestos therefore fills in the only:-list
 ! of the coupling names here via a dedicated marker, and, in the
 ! generated parameterization, declares the full union of couplings over
 ! all .func files so that these names exist in every build.
 use parameterization, only: Cc, COM1body, COM2body,              &
                            Estabn, Estabp, hbarclum, hbm,          &
                            neutronsize, nucleonmass,               &
                            nucleonsize_selfconsistent,              &
                            printparameterization, protonsize,     &
                            readparameterization, RotCorr, RotcorrB, &
                            rotcorrC, Vibcorr, vibcorrB, vibcorrD,   &
                            vibcorrL, pow, lr_pow,                   &
                            $COUPLINGS
 use pairing, only: Bogoliubov, CalcEntropy, calcpairingenergy,           &
                   CanTransfo, entropy, FermiEnergy, kappa_can,         &
                   PairingType, rho_can, rho_pairing
 use BCS, only: delta_action_BCS
 use HFB, only: conjugp, delta_action_HFB
 use timing, only: start_timer, stop_timer, T_COM, T_COM1, T_COM2,      &
                   T_COM2_summation, T_energy, T_MOI, T_pot_precon,     &
                   T_potentials, T_sphamil
 use transform, only: changeboxsize_function, sym_transfo_needed
 use vectors, only: DensityVector, PotentialVector, memory
 use preconditioning, only: PreconditionPotential,                   &
                          KerkerPreconditionPotential
 use wavefunctions, only: hfblocks, hfblocks_global, hfddpsi, hfpsi,    &
                         nwn, nwt, nwt_local, spwf_map
 use Cranking, only: crank_current_potential, crank_spin_potential,     &
                     crankenergy_cut
 use pairing_strengths, only: vmicro, vmicro_stored
#if(USE_MPI>0)
 ! The MPI entities used in the generated code reached module functional
 ! transitively through geninfo before the split; import them directly.
 use mpi_f08, only: MPI_ALLREDUCE, MPI_Bcast,                       &
                   MPI_CHARACTER, MPI_COMM_WORLD, MPI_IN_PLACE,    &
                   MPI_INTEGER, MPI_REAL8, MPI_SUM
#endif
#if(USE_HDF5>0)
 use HDF5, only: hid_t
#endif

 implicit none

    !===========================================================================
    ! PARAMETERIZATION DEFINITION OPTIONS
    !===========================================================================
    !---------------------------------------------------------------------------
    ! Name of the parameterization
    character(len=30) :: name_param
    ! Name of the parameterization used to generate the .wf file
    character(len=30) :: ini_name_param=''
    ! Name of the functional file this code was compiled with
    character(len=20), parameter :: func_name = $FUNC_NAME
    !---------------------------------------------------------------------------
    ! Definition of global contributions to the energy
    real(KIND=dp) :: Kinetic(2), Skyrme, Ehistory(5)
    ! Variational mean-field energy: kinetic + Skyrme + Coulomb, without
    ! any perturbative corrections; the convergence checks monitor it
    real(KIND=dp) :: variational_energy
    ! Perturbative corrections to the energy (rotational, vibrational and
    ! two-body COM), calculated at the end of the calculation and kept out
    ! of variational_energy
    real(KIND=dp) :: perturbative_E
    ! The total energy of the calculation: variational_energy + perturbative_E
    real(KIND=dp) :: total_energy
    real(KIND=dp) :: ElectronEnergyKin, ElectronEnergyExch
    real(KIND=dp) :: ElectronChempotKin, ElectronChempotExch
    real(KIND=dp), parameter :: Qnp=1.29335236d0 !Mn-Mp
    real(KIND=dp) :: tot_even  , tot_odd
    real(KIND=dp) :: bilinear, trilinear, quadrilinear, densitydependent
    real(KIND=dp) :: COMCorrection(2,2), CoulombDirect, CoulombExchange
    ! Separation of 2-body Centre-of-mass correction into particle-hole
    ! and pairing parts for diagnostic printing
    real(KIND=dp) :: COM2pp(2), COM2ph(2)
    ! Debugging quantities for the COM2body correction: a separation of all
    ! these energies according to Cartesian direction
    real(KIND=dp) :: COM2_pp_debug(3,2), COM2_ph_debug(3,2)
    ! Two definitions of the pairingenergy: one obtained by summing the gaps
    ! and one by integrating the particle-particle part of the functional
    real(KIND=dp) :: PairingEnergy(2), PairDenEnergy(2)
    ! Same thing, but with the added stabilization
    real(KIND=dp) :: PairE_stab(2), PairDenE_stab(2)
    !---------------------------------------------------------------------------
    ! Rotational correction
    real(KIND=dp) :: RotCorrection(3)
    ! and vibrational correction
    real(KIND=dp) :: VibCorrection
    !---------------------------------------------------------------------------
    ! Value of the Routhian
    real(KIND=dp) :: Routhian, RHistory(5)
    ! Value of the free energy F = E - TS when finite temperature is active
    real(KIND=dp) :: FreeEner, FHistory(5)
    ! Value of the energy as calculated from the spwfs
    real(KIND=dp) :: SpwfEnergy, SpwfHistory(5)
    !===========================================================================
    ! NUMERICAL OPTIONS
    !===========================================================================
    !---------------------------------------------------------------------------
    ! Numerical parameter of the preconditioning of the Skyrme potentials
#if(PASTA > 0)
    ! The 'optimal' default value for potential preconditioning in pasta 
    ! calculations is higher than for finite nuclei; this is not currently
    ! understood. 
    real(KIND=dp) :: preconfactor = 4.0_dp
#else
    real(KIND=dp) :: preconfactor = 1.0_dp
#endif
    ! Kerker parameter for the preconditioning of the Coulomb potential
    ! Nuclei => don't do kerker by default
    ! Pasta  => do Kerker by default
    real(KIND=dp) :: kerker_k0    = 0.0d0 ! typical screening length ~ 100 fm
    real(KIND=dp) :: mixstepsize  = 1.0d0
    !---------------------------------------------------------------------------
    ! Stabilisation factor for the pairing:
    !    f = E_cut^2 / E_pair^2
    real(KIND=dp) :: pairstabfactor(2) = 0.0
    !===========================================================================
    ! Potential vectors that are predefined
    !===========================================================================
    type(PotentialVector) :: potentials,potentials_out
    type(PotentialVector) :: potentials_read
    type(PotentialVector), allocatable :: potential_iterates(:)
    type(PotentialVector), allocatable :: potential_updates(:)
    !===========================================================================
    ! SINGLE-PARTICLE POTENTIALS associated with other parts of the code
    ! W.R. 28/01/2023: moved here for consistency reasons.
    !===========================================================================
    !-----------------------------------------------------------------------------
    ! Contribution to the single-particle Hamiltonian by the constraints
    !  a) Electric multipole => Constraint_I_I => F_I_I
    !-----------------------------------------------------------------------------
    real(kind=dp), allocatable, target :: Constraint_I_I(:,:)
    !===========================================================================
    ! AUTOMATICALLY GENERATED DECLARATIONS
    !===========================================================================
    !---------------------------------------------------------------------------
    ! Declaration of
    ! a) Coupling constants
    ! b) Terms in the energy
    ! All automatically generated by Hephaestos
    !---------------------------------------------------------------------------
    real(KIND=dp) :: coupl_constant($NTERMS) = 0
$DECLARATION
    !---------------------------------------------------------------------------
    
    interface operator (+)
      !Overloading "+" to be used to add potential vectors.
      module procedure Add_potentialvector
    end interface

    interface operator (*)
      !Overloading "*" to be used to multiply potential vectors with scalars
      module procedure multiply_potentialvector
    end interface

    interface INM_k2_pot
      module procedure INM_k2_pot_real
      module procedure INM_k2_pot_complex
    end interface

    interface INM_k4_pot
      module procedure INM_k4_pot_real
      module procedure INM_k4_pot_complex
    end interface 
  interface
    !-------------------------------------------------------------------
    ! The following procedures are implemented in submodules (files
    ! src_orig/functional_{energy,potentials,fields,io}.f90).
    !-------------------------------------------------------------------
    ! ---- functional_energy
    module subroutine CalcEnergy(Rin, Fin, calc_expensive)
    logical, intent(in) :: calc_expensive
    type(DensityVector), intent(in)   :: Rin
    type(PotentialVector), intent(in) :: Fin
  end subroutine CalcEnergy
    module subroutine CompSkyrme(R, F, S, T_even, T_odd, PE)
    type(DensityVector), intent(in)   :: R
    type(PotentialVector), intent(in) :: F
    real(KIND=dp), intent(out)        :: S, T_even, T_odd, PE(2)
  end subroutine CompSkyrme
    module subroutine PrintSkyrme()
  end subroutine PrintSkyrme
    module function CompKinetic_spwfs() result(kinetic)
    real(KIND=dp)    :: kinetic(2)
  end function CompKinetic_spwfs
    module function CompKinetic_density(Rin) result(kinetic)
    real(KIND=dp)                   :: kinetic(2)
    type(DensityVector), intent(in) :: Rin
  end function CompKinetic_density
    module function calculate_epasta(nucE) result(Epasta)
    real(KIND=dp), intent(in) :: nucE
    real(KIND=dp)             :: Epasta
  end function calculate_epasta
    module function calcspwfenergy() result(spwfenergy)
    real(KIND=dp) :: spwfenergy
  end function calcspwfenergy
    module subroutine CompCOMCorrection(kin, override_2body, Comcorr)
    real(KIND=dp), intent(out)    :: Comcorr(2,2)
    logical, intent(in)           :: override_2body
    real(KIND=dp), intent(in)     :: kin(2)
  end subroutine CompCOMCorrection
    module function calc_rotational_correction(rot_option) result(Erot)
    integer, intent(in)        :: rot_option
    real(KIND=dp)              :: Erot(3)
  end function calc_rotational_correction
    module function calc_vibrational_correction(vib_option) result(Evib)
    integer, intent(in)        :: vib_option
    real(KIND=dp)              :: Evib
  end function calc_vibrational_correction
    module pure function inv_mat(A) result(Ainv)
    real(KIND=dp), intent(in) :: A(2,2)
    real(KIND=dp)             :: Ainv(2,2)
  end function inv_mat
    module function classical_MOI(N,Z) result(MOI)
    real(KIND=dp), intent(in) :: N,Z
    real(KIND=dp)             :: MOI
  end function classical_MOI
    module function CompStabilisingFactor(PairE) result(stab)
    real(KIND=dp)             :: stab(2)
    real(KIND=dp), intent(in) :: PairE(2)
  end function CompStabilisingFactor
    module subroutine verify_COM_motion()
  end subroutine verify_COM_motion
    module subroutine calcElectronEnergy()
  end subroutine calcElectronEnergy
    module subroutine update_E_history()
  end subroutine update_E_history
    
    ! ---- functional_potentials
    module function calcPotentials(R, Fread) result(F)
    type(DensityVector), intent(in)             :: R
    type(PotentialVector), intent(in), optional :: Fread
    type(PotentialVector)                       :: F
  end function calcPotentials
    module subroutine calc_perturbed_potentials( R, dRs, dRa, dR_pp_plus,        &
    &                                     dR_pp_minus, dFs, dFa,         &
    &                                     dF_pp_plus, dF_pp_minus)
    type (DensityVector), intent(in) :: R, dRs, dRa, dR_pp_plus, dR_pp_minus
    type (PotentialVector)           :: dFs, dFa, dF_pp_plus, dF_pp_minus
  end subroutine calc_perturbed_potentials
    module function calc_perturbed_potentials_oneoff(R,R_pert) result (F)
    type (DensityVector), intent(in) :: R, R_pert
    type (PotentialVector)           :: F
  end function calc_perturbed_potentials_oneoff
    module subroutine combine_potentials(F)
    type(PotentialVector), intent(inout) :: F
  end subroutine combine_potentials
    module subroutine add_constraint_potential(F)
    type(PotentialVector), intent(inout) :: F
  end subroutine add_constraint_potential
    module subroutine add_coulomb_potential(F)
    type(PotentialVector), intent(inout) :: F
  end subroutine add_coulomb_potential
    module subroutine add_cranking_potentials(F)
    type(PotentialVector), intent(inout) :: F
  end subroutine add_cranking_potentials
    module function precondition_potentials(F_in, F_out) result(F)
    type(PotentialVector), intent(in) :: F_in, F_out
    type(PotentialVector)             :: F
  end function precondition_potentials
    module subroutine clean_potentials()
  end subroutine clean_potentials
    module subroutine save_potential_history(F_in, F_out)
    type(PotentialVector), intent(in) :: F_in, F_out
  end subroutine save_potential_history
    
    ! ---- functional_fields
    module function Add_potentialvector(F1, F2) result(F)
    type(PotentialVector), intent(in) :: F1, F2
    type(PotentialVector)             :: F
  end function Add_potentialvector
    module function multiply_potentialvector(a, F1) result(F)
    type(PotentialVector), intent(in) :: F1
    real(KIND=dp), intent(in)         :: a
    type(PotentialVector)             :: F
  end function multiply_potentialvector
    module function PVectorInproduct(F1, F2) result(x)
    type(PotentialVector), intent(in) :: F1,F2
    real(KIND=dp) :: x
  end function PVectorInproduct
    
    ! ---- functional_io
    module subroutine WritePotentials(chan, F)
    type(PotentialVector), intent(in) :: F
    integer, intent(in) :: chan
  end subroutine WritePotentials
#if(USE_HDF5>0 && $FAM == 0)
    module subroutine write_hdf5_potentials(file_id, F)
    type(PotentialVector), intent(in) :: F
    integer(hid_t), intent(in)        :: file_id
  end subroutine write_hdf5_potentials
#endif
    module function ReadPotentials(chan, filenx, fileny, filenz, sym_transfo_needed) result(F)
    integer, intent(in)   :: chan, filenx, fileny, filenz
    logical, intent(in)   :: sym_transfo_needed
    type(PotentialVector) :: F
  end function ReadPotentials
#if(USE_HDF5 > 0)
    module function read_potentials_hdf5(file_id, filenx, fileny, filenz, sym_transfo_needed) result(F)
    integer(hid_t), intent(in)   :: file_id
    integer, intent(in)          :: filenx, fileny, filenz
    logical, intent(in)          :: sym_transfo_needed
    type(PotentialVector)      :: F
    end function read_potentials_hdf5
    module subroutine hdf5_readpot(id, name, dset, n)
    character(len=*), intent(in) :: name
    integer(hid_t), intent(in)   :: id
    integer, intent(in)          :: n
    real(kind=dp), intent(inout) :: dset(n)
  end subroutine hdf5_readpot
#endif
    module function readpotentials_separate(chan, ifn) result(F)
    type(PotentialVector)        :: F
    integer, intent(in)          :: chan
    character(len=*), intent(in) :: ifn
  end function readpotentials_separate

    ! ---- functional_coefs
    module subroutine calcedfcoefs()
  end subroutine calcedfcoefs

  end interface

contains
 subroutine readfunctional(file_number)
    !---------------------------------------------------------------------------
    ! Initializes the functional
    ! a) read the details of the parameterization from file
    ! b) calculate the coupling constants
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   file_number : optional integer. If present, read from (open) channel
    !                 with this number. If absent, read from STDIN.
    !---------------------------------------------------------------------------
    integer(dp), intent(in), optional   :: file_number
#if(USE_MPI>0)
    integer                             :: mpi_err
#endif

    namelist /func/ name_param

    if(MPI_RANK.eq.0) then
      ! Only the very first MPI rank reads stuff
      if(present(file_number)) then
        read(unit=file_number, nml=func)
      else
        read(unit=*, nml=func)
      endif
    endif
#if(USE_MPI > 0)
    ! broadcasting the name of the parameterization for consistency
    call MPI_Bcast(name_param, len(name_param), MPI_CHARACTER, 0, &
    &                                                   MPI_COMM_WORLD, mpi_err)
#endif

    ! Only the very first MPI rank goes on to read the .param file, but this
    ! is handled inside the readparameterization subroutine
    call readparameterization(name_param, func_name)

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Bookkeeping operations, including the calculation of the coupling
    ! coefficients, that are to be executed by all MPI ranks
    call calcedfcoefs()

    ! Put the pairing routines pointers to the action of Delta
    delta_action_BCS => delta_action
    delta_action_HFB => delta_action
 end subroutine readfunctional


    nucleonmass = 0.5d0*(nucleonmass(1) + nucleonmass(2))

 end subroutine calcedfcoefs

 subroutine update_E_history()
    !---------------------------------------------------------------------------
    ! Update the history of the module with the values of various things
    ! currently in storage.
    !---------------------------------------------------------------------------
    integer :: i

    ! Move old values
    do i=4,1,-1
        Ehistory(i+1)    = Ehistory(i)
        Rhistory(i+1)    = Rhistory(i)
        Fhistory(i+1)    = Fhistory(i)
        Spwfhistory(i+1) = Spwfhistory(i)
    enddo
    Ehistory(1)    = TotalE
    Rhistory(1)    = Routhian
    Fhistory(1)    = FreeEner
    SpwfHistory(1) = SpwfEnergy
 end subroutine update_E_history
 
 subroutine printfunctional
    !---------------------------------------------------------------------------
    ! Print all information on the functional.
    !---------------------------------------------------------------------------
    call printparameterization(name_param, func_name)
    call printedfcoefs

 end subroutine printfunctional


 subroutine printedfcoefs
    !---------------------------------------------------------------------------
    ! Print the values of the EFD coefs used.
    !---------------------------------------------------------------------------
    1 format (' - - - - - - - - - - -')
    2 format (2x, 78('_'))
    3 format (' EDF coupling constants ')
    4 format (40x, 'Particle-hole terms')
   41 format (2x, 'Term', 35x, 'Isospin', 5x, '# #G', 5x,' Value ')
    5 format (40x, 'Pairing terms')

   97 format (2x, a38,'|', 2a2, 5x ,'|', 2i3,'|', 1x, f21.12)
   98 format (2x, a38,'|', 3a2, 3x ,'|', 2i3,'|', 1x, f21.12)
$QUADRI   99 format (2x, a38,'|', 4a2, 1x ,'|', 2i3,'|', 1x, f21.12)

     print 1
     print 3
     print 2
     print 4
     print 41
     print 2
     ! This part is automatically generated by Hephaestos.
$PRINTCOEF_PH
     print 2
     print 5
     print 2
$PRINTCOEF_PAIR
     print 2
 end subroutine printedfcoefs


 subroutine PrintEnergy()
    !---------------------------------------------------------------------------
    ! Print all of the information on the energy.
    !---------------------------------------------------------------------------
    use Coulombmod

    1 format (91('-'))
    5 format (40x, '    neutron             proton              total')
    6 format (15x, ' Kinetic Energy:', 3f20.6)
   61 format (15x, '     COM 1-body:', 3f20.6)
   62 format (15x, '     COM 2-body:', 3f20.6)
  621 format (15x, '             ph:', 3f20.6)
  622 format (15x, '             pp:', 3f20.6)

   63 format (15x, '  Rotational  '  , a1, ':', 40x, f20.6)
  631 format (15x, '  Rotational  T:',          40x, f20.6)
  
   65 format (15x, '  Collective T: ',          40x, f20.6)
  
    7 format (15x, ' Coulomb Direct:', 3f20.6)
   !71 format (15x, '   Dir. (point):', 3f20.6)
    8 format (15x, '       Exchange:', 3f20.6)
   !81 format (15x, '   Exc. (point):', 3f20.6)  

   !    64 format (15x, '  Vibrational '   , a1, ':', 30x, f15.6)
  641 format (15x, '  Vibrational T:',          30x, f15.6)

    9 format (15x, 'Pairing (delta):', 3f20.6)
   91 format (15x, 'Pairing (densi):', 40x, f20.6)
   92 format ( 7x, 'Pair. (delta, no stab.):', 3f20.6)
   93 format ( 7x, 'Pair. (densi, no stab.):', 40x, f20.6)
   94 format ( 7x, 'Pair. (delta,    stab.):', 3f20.6)
   95 format ( 7x, 'Pair. (densi,    stab.):', 40x, f20.6)

   99 format (15x, '   Total energy:', 40x, f20.6)
  991 format (15x, '    (no corr.) :', 40x, f20.6)
  100 format (15x, '     from spwfs:', 40x, f20.6)
  101 format (15x, '    Free Energy:', 40x, f20.6)
  102 format (15x, '        Entropy:', 3f20.6)
  103 format (15x, '    E_fu - E_sp:', 40x, e20.6)
  104 format (15x, '          dE   :', 40x, e20.6)
  105 format (15x, '       Routhian:', 40x, f20.6)
  106 format (15x, '          dR   :', 40x, e20.6)           

#if(PASTA > 0)
  107 format (40x, '         FOR PASTA CALCULATIONS    ')
  108 format (15x, '        e_pasta=(Total energy + electrons - Z[Mn-Mp])/A - Mn')
  109 format (15x, '        e_pasta:', 40x, f20.6)
  110 format (15x, '   Electron kin:', 40x, f20.6) 
  111 format (15x, '  Electron exch:', 40x, f20.6) 
  112 format (15x, 'Chempot_e total:', 40x, f20.6)
  113 format (15x, '      Chempot_n:', 40x, f20.6)
  114 format (15x, '      Chempot_p:', 40x, f20.6)
  115 format (15x, ' Chempot_p β-eq:', 40x, f20.6)
  116 format (15x, '       Pressure:', 40x, f20.6)
#endif

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Only the very first MPI rank needs to print to STDOUT
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    call printSkyrme

    print 1
    print 5
    print 6, Kinetic, sum(Kinetic)
    print 61, COMcorrection(1,:), sum(COMcorrection(1,:))
    if(any(COMcorrection(2,:).ne.0)) then
     print 62 , COMcorrection(2,:), sum(COMcorrection(2,:))
     print 621, COM2ph(:), sum(COM2ph(:))
     print 622, COM2pp(:), sum(COM2pp(:))

     !print *, 'DEBUG'
     !print ('(a3, 3f15.6)'), 'ph X',COM2_ph_debug(1,:)
     !print ('(a3, 3f15.6)'), 'ph Y',COM2_ph_debug(2,:)
     !print ('(a3, 3f15.6)'), 'ph Z',COM2_ph_debug(3,:)
     !print ('(a3, 3f15.6)'), 'pp X',COM2_pp_debug(1,:)
     !print ('(a3, 3f15.6)'), 'pp Y',COM2_pp_debug(2,:)
     !print ('(a3, 3f15.6)'), 'pp Z',COM2_pp_debug(3,:)
     !print *
    endif

    if(rotcorr .ne.  0 .or. vibcorr .ne. 0) then
      print 65, sum(Rotcorrection) + Vibcorrection
      print *
      print 631, sum(Rotcorrection)
      print 63, 'X',  Rotcorrection(1)
      print 63, 'Y',  Rotcorrection(2)
      print 63, 'Z',  Rotcorrection(3)
      print *
      print 641, Vibcorrection
!       print 64, 'X',  Vibcorrection(1)
!       print 64, 'Y',  Vibcorrection(2)
!       print 64, 'Z',  Vibcorrection(3)
      print *
    endif

    print *
    print 7, 0.0d0, CoulombDirect, CoulombDirect
    !if(protonsize(1).ne.0 .and. (.not. nucleonsize_selfconsistent)) then
    !  temp = CoulombEnergy_Direct(Density, Potentials)
    !  print 71, 0.0d0, temp, temp
    !endif
    print 8, 0.0d0, CoulombExchange, CoulombExchange
    !if(protonsize(1).ne.0 .and. (.not. nucleonsize_selfconsistent)) then
    !  temp = CoulombEnergy_Exchange(Density)
    !  print 81, 0.0d0, temp, temp
    !endif

    print *
    if( abs(Estabp).lt.1d-10 .and. abs(Estabn).lt.1d-10) then
      print 9 , PairingEnergy, sum(PairingEnergy)
      print 91, sum(PairDenEnergy)
    else
      print 92, PairingEnergy, sum(PairingEnergy)
      print 93, sum(PairDenEnergy)
      print 94, PairE_stab, sum(PairE_stab)
      print 95, sum(PairdenE_stab)
    endif
    print 1
    print  99, total_energy
    print 991, variational_energy
    print 100, spwfenergy
    print 103, variational_energy - spwfenergy

    if(inversetemp .ne. -1) then
        ! F = E - T * S
        print 101, FreeEner
        print 102, entropy, sum(entropy)
    endif
    print 105, Routhian

    print 104,  variational_energy   - Ehistory(1)
    print 106,  Routhian - Rhistory(1)
#if(PASTA==1)
    print 1
    print 107
    print 1
    print 108
    print 109, calculate_epasta(total_energy)
    print 110, ElectronEnergyKin
    print 111, ElectronEnergyExch
    print 112, ElectronChempotKin+ElectronChempotExch
    print 113, FermiEnergy(1)
    print 114, FermiEnergy(2)
    print 115, FermiEnergy(1)-ElectronChempotKin-            &
    &                     ElectronChempotExch+Qnp
    print 116, (-total_energy-ElectronEnergyKin-ElectronChempotExch&
    &                          +dble(neutrons)*FermiEnergy(1)&
    &                          +dble(protons)*(FermiEnergy(2)&
    &       +ElectronChempotKin+ElectronChempotExch))/(mv*dv)
#endif

    print 1
end subroutine PrintEnergy

#if(PASTA==1)

  function effmass_pot(F_in) result(em_pot)
    !---------------------------------------------------------------------------
    ! From a given set of mean-field potentials F_in, determine the F^{(N,N)}
    ! potential in infinite nuclear matter with the same density at each 
    ! mesh point. This is abstracted in a routine since 
    !
    ! (a) F_Nm_Nm is not always represented in a calculation
    ! (b) This is "cooking" in the sense that there is probably no unique 
    !     recipe; it might be changed in the future.
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - --
    ! Input:
    !  F_in   : potentialvector
    ! Output:
    !  em_pot : the potential associated with F^{N,N} in infinite nuclear matter
    !---------------------------------------------------------------------------
    type(PotentialVector), intent(in) :: F_in
    real(KIND=dp) :: em_pot(mv,4)
    
    !----------------------------------------------------------------------------
    ! F_Nm_Nm is represented explicitly, just use that
    !----------------------------------------------------------------------------
$TAUSCALAR em_pot = F_in%F_Nm_Nm
    !----------------------------------------------------------------------------
    ! F_N_N is represented; we take the scalar part of this tensor
    !----------------------------------------------------------------------------
$TAUTENSOR em_pot = (F_in%F_N_N(:,1,1,:)+F_in%F_N_N(:,2,2,:)+F_in%F_N_N(:,3,3,:))/3
    
  end function effmass_pot
#endif

  subroutine CompCOMCorrection(kin, override_2body, Comcorr)
    !---------------------------------------------------------------------------
    ! Calculation of the centre-of-mass correction, both one-body and two-body.
    ! General reference for the actual calculation of the entire correction
    !
    ! M. Bender et al., Eur. Phys. J. A 7, 467-478 (2000)
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    !  Input:
    ! -------- 
    !  kin           : real     Kinetic energy for the scaling of the 1-body COM
    !
    !  override_2body: logical. If true, skip the 2-body COM calculation, even 
    !                           if the functional requires it.
    !  Output:
    ! --------
    !  ComCorr : 2x2 array, 1/2-body centre-of-mass correction for p/n 
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -  
    ! REMARK FOR FUTURE GENERALISATIONS
    ! ----------------------------------
    ! For all current symmetry options available, the calculation as implemented
    ! is complete and correct to the best of my (W.R.) knowledge.
    ! HOWEVER, once time-reversal and parity both are broken, the expectation
    ! value of the total momentum of the nucleus is no longer restricted by
    ! symmetry, i.e.
    !
    !             < P > != 0
    !
    ! although individual components might still be restricted by remaining
    ! symmetries.
    !
    ! If that is the case, the correction calculated here should have an extra
    ! contribution that still needs to be implemented namely,
    !
    !        extra term =  - f < P >^2
    !
    ! which will, however, be computationally cheap as it is the square of a
    ! one-body expectation value.
    !
    ! TODO:
    ! -------
    !  (a) add <P>^2 term to the 2-body COM calculation for parity and
    !       time-reversal broken calculations.
    !  (b) allow computation for Hartree-Fock calculations
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    !
    ! For future reference (all sums over the entire sp. space, unless
    ! explicitly mentioned)
    !
    !  E_cm = - f < P^2 >     ( f^{-1} = 2 m A)
    !
    !       = - f (sum_{ijkl} P_ij P_kl < a^dagger_i a_j a^dagger_k a_l >
    !
    !  The Wick theorem gives us
    !
    !   < a^dagger_i a_j a^dagger_k a_l >
    !     =    rho_{ji}      rho_{lk}            (a)
    !       -  kappa^*_{ik}  kappa_{lj}          (b)
    !       +  rho_{li} ( delta_{jk} - rho_{jk}) (c1) and (c2)
    !
    ! In the canonical basis, each of these gives rise to
    !
    ! (a) => -f  ( sum_i P_ii rho_ii )^2 = 0  as it is the square of <P>
    !
    ! The one-body component is given by (c1)
    !
    ! (c1) => -f  sum_ij P_ij P_ji rho_{ii}
    !       = -f sum_i P^2_ii rho_ii
    !       = -f (-i hbar)^2 sum_i Delta_ii rho_ii
    !       = +f hbar^2 sum_i Delta_ii rho_ii
    !
    ! The ph-part of the two-body component is given by (c2)
    !
    ! (c2) => +f sum_ij rho_ii rho_jj P_ij P_ji
    !       = +f (-i hbar)^2 sum_ij rho_ii rho_jj Nabla_ij Nabla_ji
    !       = -f hbar^2 sum_ij rho_ii rho_jj Nabla_ij Nabla_ji
    !
    !   (noting that Nabla_ji = - Nabla_ij^*)
    !       = +f hbar^2 sum_ij rho_ii rho_jj |Nabla_ij|^2
    !
    ! The pp-part of the two-body component is given by (b)
    !
    ! (b) => +f sum_ij P_ij P_{ibar jbar}  kappa^*_{i ibar} kappa_{jbar j}
    !      = +f (-i hbar)^2 sum_ij kappa^*_{i ibar} kappa_{jbar j}
    !                                       Nabla_{i j} \Nabla_{ibar jbar}
    !      = -f hbar^2 sum_ij kappa^*{i ibar} kappa^*_{i ibar} kappa_{jbar j}
    !                                       Nabla_{i j} \Nabla_{ibar jbar}
    !
    !     where ibar and jbar are the canonical partners of i and j.
    !
    ! Note
    ! (*) that no symmetries have been used yet at this point
    ! (*) I have not explicitly kept track of the vector nature of P.
    ! (*) The matrix elements of nabla are calculated in compnablamelements
    !     in the densities module.
    !---------------------------------------------------------------------------
    ! There is also a phenomenological way to include the two-body part as a
    ! rescaling of the one-body part, as documented in
    !
    !  M. Butler, D. Sprung and J. Martorell
    !  A improved approximate treatment of c.m. motion in DDHF calculations.
    !  Nucl. Phys. A422 157-166 (1984).
    !
    ! The one-body part is obtained as
    !
    !   hbar^2/2m => hbar^2/(2*m) * (1 - f(A)/A)
    !
    ! with
    !
    !   f(A) = 2/(t + 1/(3t)) with t = (1.5 * A)**(1/3).
    !
    ! It is activated by putting COM1Body = 3, COM2BODY = 0.
    !---------------------------------------------------------------------------
    real(KIND=dp), intent(out)    :: comcorr(2,2)
    logical, intent(in)           :: override_2body
    real(KIND=dp), intent(in)     :: kin(2)

    integer       :: it, i,j
$NTR integer       :: B, ibar, jbar, ii, jj, N, N2, N3, N4, si
    real(KIND=dp) :: NablaMElements(3,2,nwt,nwt), fac
    real(KIND=dp) :: Butler_t, Butler_f, prefac(2)

    call start_timer(T_com)
    call start_timer(T_com1)

    !Only reset the one-body part
    COMCorr(1,:) = 0.0_dp

    select case(COM1Body)
    case(0)
      ! No contribution
    case(1,2)
      ! Deduce 1-body COM correction from the Kinetic Energy
      COMCorr(1,:) = - Kin(:) * nucleonmass/ &
      &                 (neutrons * nucleonmass(1) + protons * nucleonmass(2))
    case(3)
      ! Deduce 1-body COM correction from the Kinetic Energy with Butlers
      ! formula.

      Butler_t = (1.5d0 * (neutrons + protons))**(1.d0/3.d0)
      Butler_f = 2.d0/(Butler_t + 1.d0/(3*Butler_t))

      COMCorr(1,:) = - Kin(:) * nucleonmass * Butler_f/ &
      &                 (neutrons * nucleonmass(1) + protons * nucleonmass(2))
    end select

    call stop_timer(T_com1)

    ! The calculations is not yet implemented for Hartree-Fock calculations
$NTR    if(COM2body .ne. 0 .and. pairingtype .eq. 0) then
$NTR      call stp('Two-body COM not implemented yet for Hartree-Fock calculations with time-reversal breaking.')
$NTR    endif
    
    if((COM2body .eq. 1) .and. (.not. override_2body)) then
      !-------------------------------------------------------------------------
      ! The 2-body COM correction, calculated as discussed above
      !-------------------------------------------------------------------------
      call start_timer(T_com2)

      NablaMElements = compNablaMelements()
      call start_timer(T_com2_summation)

      COMCorrection(2,:) = 0.0
      COM2pp = 0.0 ; COM2ph = 0.0 ; COM2_pp_debug = 0.0 ; COM2_ph_debug=0.0
      do i=1,nwt
         ! We sum over all possible (i,j) pairs, the matrix elements are
         ! correctly calculated either way.
         it = 1
         if(i.gt.nwn) it = 2
         do j=1,nwt
            ! + sum_ij rho_ii rho_jj |Nabla_ij|^2
            ! v^2 v^2 part
            fac = rho_can(i)*rho_can(j)
$TR         fac = fac / 4.0d0 ! rho_can is twice too large if T is conserved
            COM2_ph_debug(1,it) = COM2_ph_debug(1,it) + fac*NablaMElements(1,1,i,j)**2
            COM2_ph_debug(2,it) = COM2_ph_debug(2,it) + fac*NablaMElements(2,2,i,j)**2
            COM2_ph_debug(3,it) = COM2_ph_debug(3,it) + fac*NablaMElements(3,1,i,j)**2
$TR         ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
$TR         ! - sum_ij kappa^*{i ibar} kappa^*_{i ibar} kappa_{jbar j}
$TR         !                                    Nabla_{i j} \Nabla_{ibar jbar}
$TR         ! uv uv part
$TR         ! (in the case of conserved time-reversal)
$TR         fac = kappa_can(i)*kappa_can(j)
$TR         COM2_pp_debug(1,it) = COM2_pp_debug(1,it) + fac*NablaMElements(1,1,i,j)**2
$TR         COM2_pp_debug(2,it) = COM2_pp_debug(2,it) + fac*NablaMElements(2,2,i,j)**2
$TR         COM2_pp_debug(3,it) = COM2_pp_debug(3,it) + fac*NablaMElements(3,1,i,j)**2
         enddo
      enddo

$NTR      si = 0
$NTR      do B=1,8,4 ! This is essentially an isospin loop now
$NTR        N  = HFblocks_global(B) ; if(N.eq.0) cycle
$NTR        N2 = HFblocks_global(B+1)
$NTR        N3 = HFblocks_global(B+2)
$NTR        N4 = HFblocks_global(B+3)
$NTR        it = 1  ; if(B .eq.5) it = 2
$NTR        ! We simply loop over all possible combinations of spwfs
$NTR        ! as the NablaMElements array is zero in the right places
$NTR        do i=1, N+N2+N3+N4
$NTR          ii   = si + i
$NTR          ibar = conjugp(ii) ; if(ibar .eq.0) cycle
$NTR          do j=1,  N+N2+N3+N4
$NTR            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
$NTR            ! - sum_ij kappa^*{i ibar} kappa^*_{i ibar} kappa_{jbar j}
$NTR            !                                Nabla_{i j} \Nabla_{ibar jbar}
$NTR            ! (in the case of broken time-reversal)
$NTR            jj   = si +  j
$NTR            jbar = conjugp(jj) ; if(jbar .eq.0) cycle
$NTR            fac = -  kappa_can(ii)*kappa_can(jbar)
$NTR            COM2_pp_debug(3,it) = COM2_pp_debug(3,it) &
$NTR            &                   + fac * NablaMElements(3,1,ii,jj)          &
$NTR            &                         * NablaMElements(3,1,ibar,jbar)
$NTR            COM2_pp_debug(1,it) = COM2_pp_debug(1,it) &
$NTR            &                   + fac * NablaMElements(1,1,ii,jj)          &
$NTR            &                         * NablaMElements(1,1,ibar,jbar)
$NTR            COM2_pp_debug(2,it) = COM2_pp_debug(2,it) &
$NTR            &                   - fac * NablaMElements(2,2,ii,jj)          &
$NTR            &                         * NablaMElements(2,2,ibar,jbar)
$NTR            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
$NTR          enddo
$NTR        enddo
$NTR        si = si + N + N2 + N3 + N4
$NTR      enddo
      call stop_timer(T_com2_summation)

      ! The prefactor f
      prefac=hbm*nucleonmass/(neutrons*nucleonmass(1) + protons*nucleonmass(2))
      do it=1,2
        COM2_ph_debug(:,it) = prefac(it) * COM2_ph_debug(:,it)
        COM2_pp_debug(:,it) = prefac(it) * COM2_pp_debug(:,it)
      enddo
      ! In the case of Time-reversal conservation, we summed over only half
      ! the states
$TR   COM2_ph_debug = 2*COM2_ph_debug
$TR   COM2_pp_debug = 2*COM2_pp_debug

      ! Summing the three directions
      do it=1,2
        COM2ph(it) = sum(COM2_ph_debug(:,it))
        COM2pp(it) = sum(COM2_pp_debug(:,it))
      enddo

      ! The final relevant energy is the sum of ph and pp contributions
      do it=1,2
        COMCorrection(2,it) = COM2ph(it) + COM2pp(it)
      enddo
      call stop_timer(T_com2)
     endif
     call stop_timer(T_com)

  end subroutine CompCOMCorrection

  function calc_rotational_correction(rot_option) result(Erot)
    !---------------------------------------------------------------------
    !
    ! Input:
    !   rot_option
    ! Output:
    !   Erot:
    !---------------------------------------------------------------------
    use momentsofinertia, only: select_J2_and_MOI

    integer, intent(in)        :: rot_option
    real(KIND=dp)              :: Erot(3)

    real(KIND=dp)              :: B(3),f_rot(3)
    real(KIND=dp)              :: J2(3), MOI(3), MOI_c

    Erot = 0.0d0
    select case(rot_option)
    case(0)
      !----------------------------------------------------------------------
      ! No rotational correction
      return
    case(1)
      !----------------------------------------------------------------------
      ! Calculate a phenomenological collective correction based on the
      ! perturbative Belyaev moment of inertia.
      !
      !    Erot = - \sum_{\mu} f^rot_mu <J_mu^2>/(2 * I_{\mu})
      !
      ! where
      !      * the sum is over all three Cartesian directions
      !      *  < J^2_{mu} > is the expectation value of the angular momentum
      !                      squared in a given direction
      !      *  I_mu is the Belyaev moment of inertia along a given direction
      !      * f^rot_mu is a cutoff function for the rotational correction
      !
      ! We take
      !
      !      f^rot_mu = b tanh( c B_mu )
      !
      ! where B_mu = I_mu / I_c is the ratio between the calculated Belyaev
      ! moment of inertia and (one third of) the classical moment of inertia,
      ! and the parameters b and c are encoded as rotcorrb and rotcorrc.
      call select_J2_and_MOI(J2,MOI)
      MOI_c = classical_MOI(neutrons,protons)
      B = MOI/MOI_c * 3.0d0
      f_rot         = rotcorrb * tanh(rotcorrc * B)
      Erot          = - f_rot * J2/(2*MOI)
    case DEFAULT
      call stp('Unknown value for rot_opion in calc_rotational_correction')
    end select

  end function calc_rotational_correction

  function calc_vibrational_correction(vib_option) result(Evib)
    !---------------------------------------------------------------------------
    ! Calculate the energy correction for spurious vibrational motion.
    !
    ! Input:
    !  vib_option: type of vibrational correction to calculate
    !          (0) : no correction
    !          (1) : simple formula based on the rotational one
    !          (2) : correction inspired by the ZPE of a collective Hamiltonian
    ! Output:
    !   Evib: the total vibrational correction
    !---------------------------------------------------------------------------
    use momentsofinertia, only :  select_J2_and_MOI
    use fission_MOI, only      :  M2, M3

    integer, intent(in)        :: vib_option
    real(KIND=dp)              :: Evib

    real(KIND=dp)              :: MOI_c, fvib(3), MOI(3), J2(3), B(3)
    real(KIND=dp)              :: M3_temp(2,2), M3_inv(2,2), temp(2,2)

    select case(vib_option)
    case (0)
      ! No vibrational correction include
      Evib = 0
      return
    case (1)
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Simple vibrational correction based on the rotational moment of inertia
      !
      ! Evib = - \sum_{\mu}  f^vib_mu  <J_mu^2>/(2 * I_{\mu}
      !
      ! where
      !      * the sum is over all three Cartesian directions
      !      *  < J^2_{mu} > is the expectation value of the angular momentum
      !                      squared in a given direction
      !      *  I_mu is the Belyaev moment of inertia along a given direction
      !      *  f^vib_mu = d B_mu exp ( -l  (B - b_vib)**2  )
      !
      ! The quantity  B_mu = I_mu / I_c is the ratio between the calculated
      ! Belyaev moment of inertia and one third of the classical moment of
      ! inertia, 1.0/3.0 * I_c as calculated in the function classical_MOI.
      !
      ! The free parameters are d, l and b_vib; these are specified by a
      !  parameterization and are called vibcorrd, vibcorrl and vibcorrb in
      !  parameterization.f90.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      MOI_c = classical_MOI(neutrons, protons)
      call select_J2_and_MOI(J2, MOI)
      B     = MOI/MOI_c * 3.0d0

      fvib  = vibcorrd * B * exp( - vibcorrl * (B - vibcorrb)**2)
      Evib  = - sum(fvib * J2/(2*MOI))
    case (2)
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Vibrational correction from the zero-point energy of a collective Hamiltonian
      !
      !  Evib = - 1/4 * d * Trace M_3^{-1} M_2
      !
      ! where
      !  - M_{n} are the QRPA-like response matrices for the Q20 and Q22
      !     collective degrees of freedom; see the fission_moi.f90 file.
      !  - d is a free parameter that is encoded as vibcorrd in the .param files
      !
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Original reference: M. Girod and B. Grammaticos, NPA 330 (1979).
      ! More practical:     T. Niksic et al. PRC 79, 034303 (2009)
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! ATTENTION: hardcoded assumption that the (1:2,1:2) submatrices of
      !            M_3 and M2 as calculated in fission_MOI represent Q20 and Q22!
      M3_temp = M3(1:2,1:2,3)
      M3_inv  = inv_mat(M3_temp)

      temp = matmul(M3_inv, M2(1:2,1:2,3))
      Evib = - 0.25d0 * vibcorrd *  (temp(1,1) + temp(2,2))
    end select
  end function calc_vibrational_correction

  pure function inv_mat(A) result(Ainv)
    !
    ! Analytical inverse of a 2x2 matrix
    !

    real(KIND=dp), intent(in) :: A(2,2)
    real(KIND=dp)             :: Ainv(2,2)
    real(KIND=dp)             :: det

    ! Calculate the inverse (!) of the determinant
    det = 1/(A(1,1)*A(2,2) - A(1,2)*A(2,1))

    ! Calculate the inverse of the matrix
    Ainv(1,1) = +det * A(2,2)
    Ainv(2,1) = -det * A(2,1)
    Ainv(1,2) = -det * A(1,2)
    Ainv(2,2) = +det * A(1,1)

  end function inv_mat

  function classical_MOI(N,Z) result(MOI)
      !------------------------------------------------------------------------
      ! Calculate the classical rotational moment of inertia.
      !
      !  I_c = 2/5 * m_n * A * R**2/(hbar c**2)
      !   with R = (1.2 * A)**3
      !------------------------------------------------------------------------
      real(KIND=dp), intent(in) :: N,Z
      real(KIND=dp)             :: MOI
      real(KIND=dp)             :: A, R

      A   = N + Z
      R   = 1.2d0 * (A)**(1.d0/3.d0)
      MOI = 2.0d0/5.0d0 * sum(nucleonmass)/2 * (A)*R**2
      MOI = MOI/(hbarclum**2)
  end function classical_MOI

  function calcPotentials(R, Fread) result(F)
    !---------------------------------------------------------------------------
    ! Calculate all of the Skyrme potentials and the Coulomb potential
    ! corresponding to the input densityvector R.
    !
    ! Input: 
    !    R        : density-vector for the calculation of the fields
    !    Fread    : optional Potentialvector.
    !               If present, this potentialvector is used to initialize 
    !               the calculated potentialvector; only the fields that 
    !               are detected to be completely zero are then recalculated
    ! Output: 
    !    F        : a fresh potentialvector 
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! 
    ! Notes
    ! (1)  this function does not do any preconditioning, mixing or anything 
    !      else to the calculated fields. They are calculated "as is" from
    !      the density vector passed in.
    !
    ! (2)  The Coulomb potential is part of the field-vector, and hence 
    !      gets calculated here as well. 
    !---------------------------------------------------------------------------
    use Coulombmod, only : solve_coulomb
    use Coulombmod, only : Coulomb_read_from_file
    use pairing_strengths, only : vmicro, vmicro_stored, dvmicro_stored
    use moments

    type(DensityVector), intent(in)             :: R
    type(PotentialVector), intent(in), optional :: Fread
    type(PotentialVector)                       :: F
    real(KIND=dp)                               :: radius
    integer                                     :: i

    call start_timer(T_potentials)

    ! Copy all the relevant information if this information was presented
    if(present(Fread)) F = Fread

    ! Signal that microscopic pairing strengths have to be recalculated
    vmicro_stored = .false.
    dvmicro_stored = .false.

    ! Prepare the density response of the microscopic pairing strengths at the
    ! new densities (the linearised pairing field needs it in FAM runs)
$FAMVMICRO call prepare_vmicro_response(R)

    !---------------------------------------------------------------------------
    ! Calculate all contributions to the potentials due to the Skyrme EDF
$CALCPOTENTIALS

    !---------------------------------------------------------------------------
    ! Calculate the Coulomb potentials
    !---------------------------------------------------------------------------
    if((.not. present(Fread)) .or. (.not. Coulomb_read_from_file)) then
        call solve_coulomb(R,F,sx_rho, sy_rho, sz_rho)
    endif
    !---------------------------------------------------------------------------
    ! Simulation of spherical boundary conditions
    if(simulate_spherical_bc) then 
      if(reduZ .eq. 1) then
        if(nx.ne.nz) then
          call stp('Spherical boundary conditions are only meaningful for cubic meshes.')
        endif
      else
        if(2*nx.ne.nz) then
          call stp('Spherical boundary conditions are only meaningful for cubic meshes.')
        endif
      endif
      if(nx.ne.ny) then
          call stp('Spherical boundary conditions are only meaningful for cubic meshes.')
      endif

      do i=1,mv 
        radius = sqrt(sum(meshgrid(i,:)**2))
        if(radius .gt. (nx + 0.5d0) * dx) then 
          F%F_I_I(i,1) = F%F_I_I(i,1) + 1000.0d0
          F%F_I_I(i,2) = F%F_I_I(i,2) + 1000.0d0
          F%F_I_I(i,3) = F%F_I_I(i,1) + F%F_I_I(i,2)
          F%F_I_I(i,4) = F%F_I_I(i,1) - F%F_I_I(i,2)
        endif
      enddo
    endif

    call stop_timer(T_potentials)

  end function calcPotentials

#if($FAM == 1)
#if($VMICRORESP == 1)
  subroutine prepare_vmicro_response(R)
    !---------------------------------------------------------------------------
    ! Prepare the density response of the microscopic pairing strengths at the
    ! densities R: dvmicro_storage(i,iso,q) = d vmicro / d rho_q, for both
    ! isospins. The linearised pairing field of the FAM needs these to include
    ! the response of the density-dependent pairing strength (the induced
    ! pairing term); see pairing_strengths.f90 and the org item 148.
    !
    ! The INM potentials U2 and U4 are handed to the response preparation as
    ! callbacks, so that their own density dependence is included in the
    ! finite differences.
    !
    ! Input:
    !   R : density-vector at which the response is to be evaluated; only the
    !       real part is used, as the microscopic pairing strengths are real
    !       functions of the (real) mean-field densities.
    !---------------------------------------------------------------------------
    use pairing_strengths, only : prepare_dvmicro

    type(DensityVector), intent(in) :: R

    real(KIND=dp) :: rho(mv,4)
    integer       :: iso

    rho = DBLE(R%D_I_I)

    do iso=1,2
      call prepare_dvmicro(rho, INM_k2_pot_real, INM_k4_pot_real, iso, ptype, &
      &                    interpolationtype, integrationtype)
    enddo

  end subroutine prepare_vmicro_response
#endif

  subroutine calc_perturbed_potentials(  R, dRs, dRa, dR_pp_plus, dR_pp_minus, &
  &                                         dFs, dFa, dF_pp_plus, dF_pp_minus)
    !---------------------------------------------------------------------------
    ! Calculate the linearised response of the potentials (dFs, dFa) around
    ! a set of mean-field densities (R) that are affected by perturbations
    ! (dRs, dRa).
    !
    ! There is a clear separation between so-called symmetric and antisymmetric
    ! quantities, both for the densities and potentials. The TOTAL perturbation
    ! is in both cases the sum of the symmetric and antisymmetric parts, but
    ! these parts have different symmetry properties such that we cannot simply
    ! sum them everywhere.
    !
    ! For the potentials, the expressions for the symmetric and antisymmetric
    ! part are identical; this routine is thus not much more than a wrapper
    ! around two function calls to calc_perturbed_potentials.
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input:
    !   R   : density-vector containing the mean-field densities
    !   dRs : density-vector containing the symmetric perturbing particle-hole densities
    !   dRa : density-vector containing the antisymmetric perturbing particle-hole densities
    !   dR_pp_plus : density-vector containing the perturbing particle-particle densities deduced from kappa
    !   dR_pp_minus: density-vector containing the perturbing particle-particle densities deduced from kappa^*
    !
    ! Output:
    !   dFs : potential-vector containing the symmetric part of the linearised
    !         response of the mean-field potentials
    !   dFa : potential-vector containing the antisymmetric part of the linearised
    !         response of the mean-field potentials
    !   dF_pp_plus : potential-vector containing the linearised response of the pp potentials with kappa
    !   dF_pp_minus: potential-vector containing the linearised response of the pp potentials with kappa^*
    ! 
    !---------------------------------------------------------------------------
    use CoulombMod, only : solve_coulomb_linear_response

    type (DensityVector), intent(in) :: R, dRs, dRa, dR_pp_plus, dR_pp_minus
    type (PotentialVector)           :: dFs, dFa, dF_pp_plus, dF_pp_minus
    
    dFs  = calc_perturbed_potentials_oneoff(R,dRs)  ! perturbation of symmetric ph potentials
    dFa  = calc_perturbed_potentials_oneoff(R,dRa)  ! perturbation of antisymmetric ph potentials

    call solve_coulomb_linear_response(R, dRs,dFs,sx_rho        ,sy_rho        ,sz_rho)          ! Coulomb response to symmetric ph densities
    call solve_coulomb_linear_response(R, dRa,dFa,sx_rho_antisym,sy_rho_antisym,sz_rho_antisym)  ! Coulomb response to antisymmetric ph densities

    dF_pp_plus  = calc_perturbed_potentials_oneoff(R,dR_pp_plus) ! perturbation of pp potentials with kappa
    dF_pp_minus = calc_perturbed_potentials_oneoff(R,dR_pp_minus)! perturbation of pp potentials with kappa^*

    !call print_maxval('F_I_I', dFs%F_I_I, dFa%F_I_I)
    !call print_maxval('F_Nm_Nm', dFs%F_Nm_Nm, dFa%F_Nm_Nm)

    !call print_maxval('F_I_Sx', dFs%F_I_S(:,1,:), dFa%F_I_S(:,1,:))
    !call print_maxval('F_I_Sy', dFs%F_I_S(:,2,:), dFa%F_I_S(:,2,:))
    !call print_maxval('F_I_Sz', dFs%F_I_S(:,3,:), dFa%F_I_S(:,3,:))

    !call print_maxval('G_I_Nx', dFs%G_I_N(:,1,:), dFa%G_I_N(:,1,:))
    !call print_maxval('G_I_Ny', dFs%G_I_N(:,2,:), dFa%G_I_N(:,2,:))
    !call print_maxval('G_I_Nz', dFs%G_I_N(:,3,:), dFa%G_I_N(:,3,:))

    !call print_maxval('G_I_NS', dFs%G_I_NS, dFa%G_I_NS)
    
    !print *, 'MAXVAL dRs Re', maxval(ABS(DBLE(dRs%chargedensity)))
    !print *, 'MAXVAL dRs Im', maxval(ABS(AIMAG(dRs%chargedensity)))
    !print *, 'MAXVAL dRa Re', maxval(ABS(DBLE(dRa%chargedensity)))
    !print *, 'MAXVAL dRa Im', maxval(ABS(AIMAG(dRa%chargedensity)))
    
    !print *, 'MAXVAL Fc Re', maxval(ABS(DBLE(dFs%CoulombPotential(:,:,:))))
    !print *, 'MAXVAL Fc Im', maxval(ABS(AIMAG(dFs%CoulombPotential(:,:,:))))
    !print *, 'MAXVAL Fa Re', maxval(ABS(DBLE(dFa%CoulombPotential(:,:,:))))
    !print *, 'MAXVAL Fa Im', maxval(ABS(AIMAG(dFa%CoulombPotential(:,:,:))))

  end subroutine calc_perturbed_potentials

  function calc_perturbed_potentials_oneoff(R,R_pert) result (F)
    !---------------------------------------------------------------------------
    ! Calculate the perturbed potential vector (F) around a set of mean-field
    ! densities (R) affected by a perturbation (R_pert).
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input:
    !   R    : density-vector containing the mean-field densities
    !   R_pert: density-vector containig the perturbation to the densities
    ! Output:
    !   F: potential-vector containing the linearised response of the mean-field
    !      potentials/
    !---------------------------------------------------------------------------
    use Coulombmod       , only : solve_coulomb
    
    type (DensityVector), intent(in) :: R, R_pert
    type (PotentialVector)           :: F
    
$CALCPOTENTIALS_PERTURBED
    
  end function calc_perturbed_potentials_oneoff
#endif 
  subroutine combine_potentials(F)
    !----------------------------------------------------------------------------
    ! This routine makes sure that the potential vector F is ready to be used
    ! in the single-particle hamiltonian by summing various contributions that
    ! get calculated separately.
    !
    ! 1. add Coulomb potentials to F_I_I
    ! 2. add contribution from constraints to F_I_I (and possibly others)
    ! 3. add cranking contribution to F_I_S and G_I_N
    !
    ! Input:
    !   F : potentialvector, fresh from the calculation routines after possibly
    !       passing through preconditioning and mixing
    ! Output:
    !   F : potentialvector, ready to be used in the action of the single-particle
    !       hamiltonian
    !----------------------------------------------------------------------------
    type(PotentialVector), intent(inout) :: F

    ! Add the coulomb potential to F_I_I
    call add_coulomb_potential(F)
    ! Add the contribution of the multipole constraints
    call add_constraint_potential(F)
    ! cranking constraints add stuff to the spin and current potentials
    call add_cranking_potentials(F)

  end subroutine combine_potentials

  subroutine add_constraint_potential(F)
    !----------------------------------------------------------------------------
    ! Add the contribution of constraints on the mass electric multipole moments
    ! to a potentialvector.
    !
    ! Input:
    !   F :  potentialvector with F_I_I
    ! Output:
    !   F : where the new F_I_I = old F_I_I + constraint contribution
    !-----------------------------------------------------------------------------
    use moments

    type(PotentialVector), intent(inout) :: F

    ! Add the contribution from the constraints on the multipole moments
    ! This line also sets Constraint_I_I globally!
    Constraint_I_I = constraints_sph_elmult(.false.)
    F%F_I_I(:,1:2) = F%F_I_I(:,1:2) + Constraint_I_I(:,1:2)

    ! We added stuff to the proton and neutron potentials, we should be
    ! consistent with the isospin 0 and 1 potentials
    F%F_I_I(:,3) = F%F_I_I(:,1) + F%F_I_I(:,2)
    F%F_I_I(:,4) = F%F_I_I(:,1) - F%F_I_I(:,2)

  end subroutine add_constraint_potential

  subroutine add_coulomb_potential(F)
    !----------------------------------------------------------------------------
    ! Add the Coulomb contribution to the potential F_I_I.
    ! The index juggling is ugly, but necessary, because the Coulomb potential is
    ! defined on a larger mesh than F_I_I.
    !
    ! Input:
    !   F :  potentialvector with F_I_I (= associated with the Skyrme EDF)
    !        and calculated Coulomb potentials
    ! Output:
    !   F : where the new F_I_I = old F_I_I + coulomb potentials
    !-----------------------------------------------------------------------------
    type(PotentialVector), intent(inout) :: F

    F%F_I_I = F%F_I_I + transfer_coulomb_mesh(F, .true.) &
    &                 + transfer_coulomb_mesh(F, .false.)
  
  end subroutine add_coulomb_potential

  subroutine add_cranking_potentials(F)
    !-----------------------------------------------------------------------------
    ! Add the cranking contributions to the
    !   F_I_S (spin potential)
    !   G_I_N (current potential)
    !
    ! Input:
    !    F : potentialvector
    ! Output:
    !    F : potentialvector, with modified F_I_S and G_I_N.
    !-----------------------------------------------------------------------------
    type(PotentialVector), intent(inout) :: F
$TR real(KIND=dp)                        :: trash
$TR trash = F%F_I_I(1,1) ! to stop compiler complaints when time-reversal is conserved
!
$TAUSCALAR $NTR F%F_I_S = F%F_I_S + crank_spin_potential()
$TAUSCALAR $NTR F%G_I_N = F%G_I_N + crank_current_potential()

$TAUTENSOR $NTR F%F_I_S = F%F_I_S + crank_spin_potential()
$TAUTENSOR $NTR F%G_I_N = F%G_I_N + crank_current_potential()

  end subroutine add_cranking_potentials

#if( $FAM == 0 )
  function precondition_potentials(F_in, F_out) result(F)
    !---------------------------------------------------------------------------
    ! Precondition the change in potentials from one iteration to the next. 
    ! All code generated by Hephaestos. 
    !
    ! Input:
    !   F_in : input potentials for an SCF iteration
    !   F_out: output potentials for an SCF iteration
    !
    ! Output:
    !   F    : set of preconditioned potentials. For every 
    !            F_a = F_in,a + P_a [F_out,a - F_in,a]
    !          where P_a is the preconditioning operator for µ
    !          mean-field potential a.
    !------------------------------------------ ---------------------------------
    
    type(PotentialVector), intent(in) :: F_in, F_out
    type(PotentialVector)             :: F
    real(KIND=dp), allocatable        :: update(:,:)
    real(KIND=dp)                     :: coul_in(mv,4), coul_out(mv,4)

    call start_timer(T_potentials)
    call start_timer(T_pot_precon)

    !---------------------------------------------------------------------------
    ! Everything which is not specifically preconditioned below just gets 
    ! explicitly copied from the new values.
    F = F_out
    !---------------------------------------------------------------------------
    ! Preconditioning for the Skyrme potentials: we safeguard against 
    ! short wavelength modes with a high-pass filter.
$POTENTIALPRECON

    !---------------------------------------------------------------------------
    ! Preconditioning for the Coulomb potential
    ! TODO: also apply the preconditioners to the exchange potential!
    !---------------------------------------------------------------------------
    ! 1. get coulomb potentials on a typical mesh
    coul_out = transfer_coulomb_mesh(F_out,.false.) 
    coul_in  = transfer_coulomb_mesh(F_in,.false.)
    ! 2. calculate the difference
    update = coul_out - coul_in

    if(kerker_k0 .gt. 0.0d0) then    
      ! 3a. precondition with Kerker preconditioner 
      update = KerkerPreconditionPotential(update,mixstepsize,kerker_k0,sx_rho,sy_rho,sz_rho)
    endif

    ! 3b. precondition with the same preconditioner as F_I_I 
    ! OPTIONAL CHANGE FOR later
    ! update = PreconditionPotential(update,-preconfactor,1.0_dp, sx_rho,sy_rho,sz_rho)

    ! 4. save the result
    update = coul_in + update
    call set_coul(update(:,1:2), F)
    !---------------------------------------------------------------------------

    call stop_timer(T_pot_precon)
    call stop_timer(T_potentials)
 
  end function precondition_potentials
#endif

  function transfer_coulomb_mesh(F, exchange) result(pot)
    !---------------------------------------------------------------------------
    ! Restrict a Coulomb potential defined on the large grid defined as a 3D 
    ! array to the grid of the rest of the code. This is abstracted because of 
    ! the "if" statements  below.
    ! 
    ! Input:
    !   F  : potentialvector containing the relevant fields
    !   exchange : logical, determines whether to ask for the exchange or 
    !              direct coulomb potential
    ! Output:
    !   pot: the requested coulomb field on the grid of the Skyrme potentials.
    !---------------------------------------------------------------------------
    use coulombmod

    Type(PotentialVector), intent(in) :: F
    logical, intent(in)               :: exchange
    integer                           :: i,j,k, ox, oy, oz, it
#if($FAM == 0)
    ! Coulomb potentials are real for mean-field calculations
    real(KIND=dp)                     :: pot(mv,4) 
#else
    ! Coulomb potentials are complex for FAM calculations
    complex(KIND=dp)                  :: pot(mv,4)
#endif
    pot = 0.0d0    
    if((all(protonsize.eq.0.0d0) .and. all(neutronsize.eq.0.0d0)) .or.     &
      &                             (.not. nucleonsize_selfconsistent)) then

      !------------------------------------------------------------------------
      ! Protons and neutrons are treated as point particles
      !------------------------------------------------------------------------
      ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z
      do k=1,nz
        do j=1,ny
          do i=1,nx
            if(.not. exchange) then
              pot(meshindex(i,j,k),2)=  F%CoulombPotential(i+ox,j+oy,k+oz)
            else
              pot(meshindex(i,j,k),2)=  F%ExchangePotential(i,j,k)
            endif
          enddo
        enddo
      enddo
    else
      !-----------------------------------------------------------------------
      ! Use the folded coulombpotential, for full self-consistency.
      ! Note that both protons and neutrons feel a Coulomb force if their
      !  charge form factor is taken into account.
      !-----------------------------------------------------------------------
      if(.not. allocated(F%foldedcoul)) then
        call stp('Nucleonsize_selfconsistent cannot be .false. if the protons are not point particles.')
      endif
      do it=1, 2
        do k=1,nz
          do j=1,ny
            do i=1,nx
              if(.not. exchange) then
                pot(meshindex(i,j,k),it)= F%FoldedCoul(i,j,k,it)
              else
                pot(meshindex(i,j,k),it)= F%FoldedExchange(i,j,k,it)
              endif
            enddo
          enddo
        enddo
      enddo
    endif
    
    ! Make sure the potentials are consistent among neutron/proton and isospin 0/1 channels.
    pot(:,3) = pot(:,1) + pot(:,2)
    pot(:,4) = pot(:,1) - pot(:,2)
    
  end function transfer_coulomb_mesh
  

  subroutine set_coul(coul, F)
    !---------------------------------------------------------------------------
    ! Set the Coulombpotential of potentialvector F to the input function coul, 
    ! at least within the zone that corresponds to the mesh of the other
    ! potentials. This subroutine achieves more or less the inverse of 
    ! transfer_coulomb_mesh.
    !
    ! Input:
    !   coul :  Coulomb potential, defined on a (nx*ny*nz,4) grid
    !      F : potentialvector
    ! Output:
    !      F : potentialvector with its direct Coulomb potential equal 
    !          coul (with the exception of the points on the boundary.)
    !---------------------------------------------------------------------------
    use coulombmod
    
    real(KIND=dp), intent(in)            :: coul(nx*ny*nz,4)
    Type(PotentialVector), intent(inout) :: F
    integer                              :: i,j,k, ox, oy, oz, it

    if((all(protonsize.eq.0.0d0) .and. all(neutronsize.eq.0.0d0)) .or.     &
      &                             (.not. nucleonsize_selfconsistent)) then
      !------------------------------------------------------------------------
      ! Protons and neutrons are treated as point particles
      !------------------------------------------------------------------------
      ox = coul_offset_x ; oy = coul_offset_y ; oz = coul_offset_z
      do k=1,nz
        do j=1,ny
          do i=1,nx
            F%CoulombPotential(i+ox,j+oy,k+oz) = coul(meshindex(i,j,k),2) 
          enddo
        enddo
      enddo
    else
      !-----------------------------------------------------------------------
      ! Use the folded coulombpotential, for full self-consistency.
      ! Note that both protons and neutrons feel a Coulomb force if their
      !  charge form factor is taken into account.
      !-----------------------------------------------------------------------
      if(.not. allocated(F%foldedcoul)) then
        call stp('Nucleonsize_selfconsistent cannot be .false. if the protons are not point particles.')
      endif
      do it=1,2
        do k=1,nz
          do j=1,ny
            do i=1,nx
              F%FoldedCoul(i,j,k,it) =coul(meshindex(i,j,k),it) 
            enddo
          enddo
        enddo
      enddo
    endif
  
  end subroutine set_coul


  function INM_k2_pot_real(rho) result(pot)
    !-----------------------------------------------------------------
    ! Imagine homogeneous and unpolarised infinite nuclear matter:
    ! if one restricts itselfs to fourth order in gradients, the
    ! single-particle energies are:
    !
    !       e(k) = U_0 + U_2 k^2 + U_4 k^4
    !
    ! where the U_i are k-indepedent but possibly rho dependent.
    ! This routine calculates the potential U_2 in this expression
    ! as a function of the density on the mesh, starting only from
    ! the density D_I_I and using the local density approximation
    ! to get higher order densities.
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   rho : density at every point on the mesh
    ! Output:
    !   pot : U_2 at every point on the mesh, assuming
    !         homogeneous unpolarised INM at that specific density.
    !-----------------------------------------------------------------
    real(KIND=dp), intent(in) :: rho(mv,4)
    real(KIND=dp)             :: pot(mv,4)
    real(KIND=dp)             :: kfn(mv), kfp(mv)

    kfn=(3.d0*pi**2*rho(:,1))**(1.0d0/3.0d0) ! Neutron density
    kfp=(3.d0*pi**2*rho(:,2))**(1.0d0/3.0d0) ! Proton  density

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Initialize to zero
    pot = 0.0d0

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Calculation of isospin 0 and 1
$K2POT

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Recombine to proton and neutron potentials
    pot(:,1) = pot(:,3) + pot(:,4)
    pot(:,2) = pot(:,3) - pot(:,4)
  end function INM_k2_pot_real


  function INM_k2_pot_complex(rho) result (pot)
    ! Same as above, but for complex densities.
    complex(KIND=dp), intent(in) :: rho(mv,4)
    real(KIND=dp)                :: pot(mv,4)
    real(KIND=dp)                :: kfn(mv), kfp(mv)

    kfn=(3.d0*pi**2*DBLE(rho(:,1)))**(1.0d0/3.0d0) ! Neutron density
    kfp=(3.d0*pi**2*DBLE(rho(:,2)))**(1.0d0/3.0d0) ! Proton  density

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Initialize to zero
    pot = 0.0d0

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Calculation of isospin 0 and 1
$K2POT

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Recombine to proton and neutron potentials
    pot(:,1) = pot(:,3) + pot(:,4)
    pot(:,2) = pot(:,3) - pot(:,4)
  end function INM_k2_pot_complex


  function INM_k4_pot_real(rho) result(pot)
    !-----------------------------------------------------------------
    ! Imagine homogeneous and unpolarised infinite nuclear matter:
    ! if one restricts itselfs to fourth order in gradients, the
    ! single-particle energies are:
    !
    !       e(k) = U_0 + U_2 k^2 + U_4 k^4
    !
    ! where the U_i are k-indepedent but possibly rho dependent.
    ! This routine calculates the potential U_4 in this expression
    ! as a function of the density on the mesh, starting only from
    ! the density D_I_I and using the local density approximation
    ! to get higher order densities.
    !
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   rho : density at every point on the mesh
    ! Output:
    !   pot : U_4 at every point on the mesh, assuming
    !         homogeneous unpolarised INM at that specific density.
    !-----------------------------------------------------------------
    real(KIND=dp), intent(in) :: rho(mv,4)
    real(KIND=dp)             :: pot(mv,4)
    real(KIND=dp)             :: kfn(mv), kfp(mv)

    kfn=(3.d0*pi**2*rho(:,1))**(1.0d0/3.0d0) ! Neutron density
    kfp=(3.d0*pi**2*rho(:,2))**(1.0d0/3.0d0) ! Proton  density

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Initialize to zero
    pot = 0.0d0

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Calculation of isospin 0 and 1
$K4POT

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Recombine to proton and neutron potentials
    pot(:,1) = pot(:,3) + pot(:,4)
    pot(:,2) = pot(:,3) - pot(:,4)
end function INM_k4_pot_real


function INM_k4_pot_complex(rho) result(pot)
  ! 
  complex(KIND=dp), intent(in) :: rho(mv,4)
  real(KIND=dp)                :: pot(mv,4)
  real(KIND=dp)             :: kfn(mv), kfp(mv)

  kfn=(3.d0*pi**2*DBLE(rho(:,1)))**(1.0d0/3.0d0) ! Neutron density
  kfp=(3.d0*pi**2*DBLE(rho(:,2)))**(1.0d0/3.0d0) ! Proton  density

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Initialize to zero
    pot = 0.0d0

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Calculation of isospin 0 and 1
$K4POT

    !- - - - - - - - - - - - - - - - - - - - - -
    ! Recombine to proton and neutron potentials
    pot(:,1) = pot(:,3) + pot(:,4)
    pot(:,2) = pot(:,3) - pot(:,4)
end function INM_k4_pot_complex


  function apply_sphamil(psi, dpsi, ddpsi, &
$N3                                 dddpsi, &
&                                        sx,sy,sz,iso, onthefly, Fin) result(hpsi)
    !---------------------------------------------------------------------------
    ! Apply the single-particle hamiltonian to a single-particle wavefunction.
    ! - - - - - - - - - - - -- - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !          psi : spwf to act on with h
    !  d/dd/dddpsi : arrays containing the first, second and third derivatives
    !                of the spwf. ddpsi does not need to be a "full" matrix
    !                when dealing with standard NLO EDFs. dddpsi is only used
    !                when dealing with N3LO EDFs.
    ! sx/sy/sz     : signs under reflection symmetry for this particular spwf
    !                not referenced when onthefly = .false.
    ! onthefly     : if .true., recalculate the derivatives of psi and store
    !                them in the array psi.
    ! Fin          : a set of mean-field potentials determining the
    !                singleparticle hamiltonian
    ! - - - - - - - - - - - -- - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Output:
    !    hpsi      : h | psi >
    !  d/dd/dddpsi : arrays containing the derivatives of psi
    !                if onthefly = .true.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Important notes:
    ! - the input values of the derivative matrices dpsi/ddpsi/dddpsi are not
    !   relevant if onthefly=.true. These arrays will be overwritten on output
    !   in case the derivatives can serve afterwards.
    ! - the array of third derivatives is only necessary for N3LO calculation, a
    !   and Hephaestos comments them out of the interface of this function when
    !   possible. This is why the function declaration above is spread across
    !   a few lines.
    !---------------------------------------------------------------------------

    use derivatives

    ! Logical indicating if the derivatives need to be calculated before
    ! applying h.
    ! If false, the derivatives are passed in. If True, the derivatives are not
    ! passed in and need to be calculated.
    logical, intent(in)               :: onthefly 
    real(KIND=dp), intent(in)         :: psi(mv,4)
    real(KIND=dp), intent(inout)      :: dpsi(mv,3,4),ddpsi(mv,6,4)
$N3 real(KIND=dp), intent(inout)      :: dddpsi(mv,10,4)
    integer, intent(in)               :: sx(4),sy(4),sz(4), iso
    type(PotentialVector), intent(in) :: Fin
    type(PotentialVector)             :: F

    real(KIND=dp)             :: hpsi(mv,4)
    !
    ! This variant combines the potentials itself; it is the entry point
    ! for callers that do not manage the combined potentials themselves.
    ! Callers acting with h on many spwfs for unchanged potentials should
    ! combine once and use apply_sphamil_prec below, per spwf.
    call start_timer(T_sph_copy)
    F = Fin
    call combine_potentials(F)
    call stop_timer(T_sph_copy)

    hpsi = apply_sphamil_prec(psi, dpsi, ddpsi,                         &
$N3 &                                 dddpsi,                           &
&                                        sx,sy,sz,iso, onthefly, F)

  end function apply_sphamil

  function apply_sphamil_prec(psi, dpsi, ddpsi,                         &
$N3                                 dddpsi,                             &
&                                        sx,sy,sz,iso, onthefly, F) result(hpsi)
    !---------------------------------------------------------------------------
    ! Apply the single-particle hamiltonian to a spwf, taking a set of
    ! potentials F that has ALREADY been processed by combine_potentials
    ! (Coulomb, constraints and cranking folded into the EDF fields).
    ! - - - - - - - - - - - -- - - - - - - - - - - - - - - - - - - - - - - - -
    ! Interface and semantics are otherwise identical to apply_sphamil,
    ! which wraps this routine and performs the F = Fin copy + combination
    ! for callers that pass an uncombined potential vector.
    ! All T_sphamil (sub)timers are started here.
    ! - - - - - - - - - - - -- - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !          psi : spwf to act on with h
    !  d/dd/dddpsi : arrays containing the first, second and third derivatives
    !                of the spwf. ddpsi does not need to be a "full" matrix
    !                when dealing with standard NLO EDFs. dddpsi is only used
    !                when dealing with N3LO EDFs.
    ! sx/sy/sz     : signs under reflection symmetry for this particular spwf
    !                not referenced when onthefly = .false.
    ! onthefly     : if .true., recalculate the derivatives of psi and store
    !                them in the array psi.
    ! F            : combined mean-field potentials determining the
    !                singleparticle hamiltonian
    ! Output:
    !    hpsi      : h | psi >
    !  d/dd/dddpsi : arrays containing the derivatives of psi
    !                if onthefly = .true.
    !---------------------------------------------------------------------------

    use derivatives

    ! Logical indicating if the derivatives need to be calculated before
    ! applying h.
    ! If false, the derivatives are passed in. If True, the derivatives are not
    ! passed in and need to be calculated.
    logical, intent(in)               :: onthefly
    real(KIND=dp), intent(in)         :: psi(mv,4)
    real(KIND=dp), intent(inout)      :: dpsi(mv,3,4),ddpsi(mv,6,4)
$N3 real(KIND=dp), intent(inout)      :: dddpsi(mv,10,4)
    integer, intent(in)               :: sx(4),sy(4),sz(4), iso
    type(PotentialVector), intent(in) :: F

    real(KIND=dp)             :: hpsi(mv,4)
    real(KIND=dp)             :: temp(mv,4)
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Declaration of temporary spinors
    !
    ! Technical note: these arrays are declared with the spinor indices (1-4)
    !                 BEFORE the derivative indices (3). This is to aid the
    !                 memory locality of operations in this particular function
    !                 and is OPPOSITE the conventions of the rest of the code.
    integer         :: sym(4)
$DTEMPSPH     real(KIND=dp)   ::   dtemp(mv,4,3)
$D2TEMPSPH    real(KIND=dp)   ::  ddtemp(mv,4,3,3)
$D3TEMPSPH    real(KIND=dp)   :: dddtemp(mv,4,3,3,3)
$LAPTEMPSPH   real(KIND=dp)   :: laptemp(mv,4)

    real(KIND=dp)             :: ReducedMass
#if(PASTA == 0)
    real(KIND=dp)             :: Butler_t, Butler_f
#endif
    integer :: it, i,k

    call start_timer(T_sphamil)
    !---------------------------------------------------------------------------
    ! Determine the isospin index
    it = (iso + 3)/2
    !---------------------------------------------------------------------------
    ! Reduced mass in case of self-consistent 1-body COM correction
    ! If doing pasta calculations, just skip.
    Reducedmass = 1.0_dp
#if(PASTA == 0)
    select case(COM1Body)
    case(0,1)
      Reducedmass = 1.0_dp
    case(2)
      Reducedmass = (1.0_dp-nucleonmass(it)/                                   &
      &                      (neutrons*nucleonmass(1)+protons*nucleonmass(2)))
    case(3)
      Butler_t = (1.5d0 * (neutrons + protons))**(1.d0/3.d0)
      Butler_f = 2.d0/(Butler_t + 1.d0/(3*Butler_t))
      Reducedmass = (1.0_dp-nucleonmass(it) * Butler_f/                        &
      &                      (neutrons*nucleonmass(1)+protons*nucleonmass(2)))
    end select
#endif
    !---------------------------------------------------------------------------

    if(OnTheFly) then
      call start_timer(T_sph_dtot)
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Calculate the derivatives of this spwf on the fly
#if(USE_Periodic==0)
      ! Original Lagrange mesh boundary conditions
      do k=1,4
$N2        call Derive_tot(psi(:,k),sx(k),sy(k),sz(k),dpsi(:,:,k),ddpsi(:,:,k))
$N3        call Derive_tot(psi(:,k),sx(k),sy(k),sz(k),dpsi(:,:,k),ddpsi(:,:,k),&
$N3        &                                     dddpsi(:,:,k))
      enddo
#else
      !NS: for periodic boundary conditions
      do k=1,2
$N2        call Derive_tot_periodic(psi(:,   (2*k-1):2*k), &
$N2             &                         sx((2*k-1):2*k), &
$N2             &                         sy((2*k-1):2*k), &
$N2             &                         sz((2*k-1):2*k), &
$N2             &                   dpsi(:,:,(2*k-1):2*k), &
$N2             &                  ddpsi(:,:,(2*k-1):2*k))
      enddo
#endif
      call stop_timer(T_sph_dtot)
    endif
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    !---------------------------------------------------------------------------
    call start_timer(T_sph_action)
    ! Action of the kinetic energy
    do k=1,4
        do i=1,mv
            hpsi(i,k) = - hbm(it)* reducedmass *       (ddpsi(i,1,k) &
            &                                         + ddpsi(i,4,k) &
            &                                         + ddpsi(i,6,k))
        enddo
    enddo
    !---------------------------------------------------------------------------
    ! Action of the Skyrme potentials
    !
    ! Note that 
    ! a) Coulomb is included in the F_I_I potential
    ! b) Every density contains the contributions from constraints on that 
    !    density. 
    ! c) The kinetic energy is NOT included in the F_N_N potential, because 
    !    a constant is not in the Lagrange basis; so the current way of
    !    deriving stuff is not correct for a term of the form
    !          hbar^2_2m
    !---------------------------------------------------------------------------
$SKYRMEACTION

    call stop_timer(T_sph_action)
    call stop_timer(T_sphamil)

  end function apply_sphamil_prec


  function delta_action(        psi,   &
$N1DELTA                   &   dpsi,   &
$N2DELTA                   &  ddpsi,   &
$N3DELTA                   & dddpsi,   &
$SYMDELTA                  & sx,sy,sz, &
&                                         iso, onthefly, F) result(deltapsi)
    !---------------------------------------------------------------------------
    ! 
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    ! ----------
    !         psi :
    !           spwf to act on with delta
    !  d/dd/dddpsi :
    !           arrays containing the first, second and third derivatives
    !           of the spwf. 
    ! sx/sy/sz :
    !           signs under reflection symmetry for this particular spwf
    !           not referenced when onthefly = .false.
    ! iso :
    !   isospin of the spwf: +1 for protons, -1 for neutrons
    !
    ! onthefly:
    !   Logical indicating if the derivatives need to be calculated before
    !   applying delta. If false, the derivatives are passed in. If True, the
    !   derivatives are not passed in and need to be calculated.
    !   NOT IMPLEMENTED YET 
    !
    ! F :
    !   potentialvector containing the pairing fields
    !
    ! Output:
    ! --------
    !   deltapsi :
    !     delta | psi >
    !---------------------------------------------------------------------------
    logical, intent(in)               :: onthefly 
    integer, intent(in)               :: iso
    type(PotentialVector), intent(in) :: F
    real(KIND=dp), intent(in)         :: psi(:,:)  
$N1DELTA    real(KIND=dp), intent(inout) :: dpsi(:,:,:)
$N2DELTA    real(KIND=dp), intent(inout) :: ddpsi(:,:,:)
$N3DELTA    real(KIND=dp), intent(inout) :: dddpsi(:,:,:)
$SYMDELTA    integer, intent(in)          :: sx(:),sy(:),sz(:)
    real(KIND=dp), allocatable   :: deltapsi(:,:)
    real(KIND=dp)                ::    temp(mv,4)
$D1TEMPDELTA    real(KIND=dp)    ::   dtemp(mv,3,4)
$D2TEMPDELTA    real(KIND=dp)    ::  ddtemp(mv,3,3,4)
$D3TEMPDELTA    real(KIND=dp)    :: dddtemp(mv,3,3,3,4)
$LAPTEMPDELTA   real(KIND=dp)    :: laptemp(mv,4)
    integer                      :: it,i

    !---------------------------------------------------------------------------
    ! Determine the isospin index
    it = (iso + 3)/2

    if(onthefly) then
      call stp('On the fly calculation of derivatives in delta_action not implemented.')
    endif
    !---------------------------------------------------------------------------
    ! Start by zeroing the array
    allocate(deltapsi(mv,4))
    deltapsi = 0.0

$PAIRINGACTION

  end function delta_action

  function calcspwfenergy() result(spwfenergy)
    !---------------------------------------------------------------------------
    ! Calculates the total energy from the single-particle energies.
    ! TODO: define inputs!
    !---------------------------------------------------------------------------

    use wavefunctions
    use moments

    integer       :: wave, wave2
    real(KIND=dp) :: spwfenergy, e_rear

    ! Start by summing the single-particle energies
    spwfenergy = 0
    if(pairingtype.lt.2) then
      do wave=1,nwt
        spwfenergy = spwfenergy + rho_can(wave) * spenergies(wave)
      enddo
    elseif(allocated(canenergies)) then
      do wave=1,nwt
        spwfenergy = spwfenergy + rho_can(wave) * canenergies(wave)
      enddo
    else 
      ! Safeguard case
      do wave=1,nwt 
        do wave2=1,nwt 
          spwfenergy = spwfenergy + rho_pairing(wave,wave2) * sphamil(wave2,wave)
        enddo
      enddo
$TR   spwfenergy = 2 * spwfenergy      
    endif
    !
    spwfenergy = 0.5d0 * spwfenergy

    ! Calculation of rearrangement energy (without Coulomb Exchange)
    e_rear = 0
    e_rear = e_rear - 0.5d0*  trilinear
    e_rear = e_rear -         quadrilinear
$EREAR


    spwfenergy = spwfenergy + e_rear
    ! Add kinetic and CoulombExchange contributions
    spwfenergy = spwfenergy + 0.5d0 * sum(kinetic) + CoulombExchange/3.d0

    ! Add the 1-body COMcorrection. 
    if(COM1body.eq.1) then
        ! Perturbative use: add it completely
        SpwfEnergy = SpwfEnergy  + sum(COMCorrection(1,:))
    else if(COM1body.eq.2) then
        ! self-consistent use; add only half
        SpwfEnergy = SpwfEnergy  + sum(COMCorrection(1,:))/2.0_dp
    endif

    if(COM2body.gt.0) then
        SpwfEnergy = SpwfEnergy  + sum(COMCorrection(2,:))
    endif

    ! Subtract contribution by multipole constraints
    Constraint_I_I = constraints_sph_elmult(.false.)
    SpwfEnergy = SpwfEnergy - &
    &          sum(Constraint_I_I(:,1:2) * DBLE(Density%D_I_I(:,1:2)))*dv/2.0_dp

    ! Subtract contribution by cranking constraints
    SpwfEnergy = SpwfEnergy - sum(crankenergy_cut)/2.0_dp

    ! Add the pairing energy (with the stabilisation)
    if(abs(Estabp).gt.1d-10 .or. abs(Estabn).gt.1d-10) then
      SpwfEnergy = SpwfEnergy + sum(PairdenE_stab)
    else
      SpwfEnergy = SpwfEnergy + sum(PairdenEnergy)
    endif
    ! Add the rotational correction
    Spwfenergy = Spwfenergy + sum(Rotcorrection)
    ! And the vibrational correction
    Spwfenergy = Spwfenergy + vibcorrection
  end function calcspwfenergy

  subroutine output_Edensity(Edensity, N)
    !---------------------------------------------------------------------------
    ! Write the energydensity to a file with name N.
    !
    !
    !---------------------------------------------------------------------------
    character(len=*), intent(in)   :: N
    real(KIND=dp), intent(in), target ::  Edensity(nx*ny*nz,3)
    real(KIND=dp), pointer :: w(:,:,:,:)

    real(KIND=dp) :: r,x
    integer       :: i

    w(1:nx,1:ny,1:nz,1:3) => Edensity

    open(12, File=N)

    do i=1,nx
      x = dx/2 + (i-1)*dx
      r = sqrt(3*x**2)
      write(12, '(5f10.5)') r, w(i,i,i,1),  w(i,i,i,2),  w(i,i,i,3)
    enddo
    close(12)
  end subroutine output_Edensity


end module functional
