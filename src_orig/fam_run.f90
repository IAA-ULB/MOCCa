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
program run_FAM
  !===========================
  ! TODO: document the module
  !===========================
  use compilation, only : dp

  ! Input/output imports
  use IO,          only : ReadWavefunction, ReadInput, setBelyaevProcedure
  use IO,          only : PrintInput, init_fam_file, xyfile, denfile, famfile
  use IO,          only : init_xy_file, init_perturbed_denfile, xyinfile
  use IO,          only : Finfile, Foutfile, dhoutfile
  use IO,          only : append_fam_file, append_xy_file, append_perturbed_denfile
  use IO_wf,       only : readHFBinfofile

  use version,     only : print_header
  use MOCCa,       only : full_printout
  use MOCCa,       only : update_spwf_properties_HF, update_spwf_properties_CAN
  
  ! Actual fam quantities
  use fam
  use gmres
  use fam_testing, only : run_FAM_tests, test_L_Linv, test_RP_commutator

  use timing,      only : initialize_all_timers

  1 format(86('-'))
  11 format(/,24('='), ' omega = ', f5.2, ' MeV ', 24('='),/)
  2 format('FAM iteration = ', i5)
  3 format(' S_',i1,i1,' (', f5.2, ') = ', es10.3)
  4 format(' ------------------------- WARNING ------------------------------------ ')
  5 format(' The Bogoliubov transformation was not taken from the wavefunction file.')
  6 format(' All observables will be correct, but you might incur arbitrary phases  ')
  7 format('  in the X and Y amplitudes as well as in the matrix elements of F.     ')

  implicit none (type, external)

  integer :: iter, num_iter, ifail, scheme
  logical :: is_converged, is_divergent
  real(kind=dp) :: omega_curr
  integer :: omega_num, omega_index
  real(kind=dp) :: strength_free

  complex(KIND=dp) :: S_complex_decomp(8) = 0
  real(KIND=dp) :: S_decomp(8) = 0

  integer :: fam_verbose_saved

  complex(KIND=dp), allocatable :: dH_flat(:), dH_flat_next(:)
  real(KIND=dp) :: fam_residual

  ! integer :: ifail ! Future dev: required for HFB

  ! Print a nice header with all kinds of relevant info
  call print_header(.true.)

  !------------------------------------------------------------------------------
  ! starting all timers
  !
  ! -> This is necessary since subroutines below make use of the timers
  !
  call initialize_all_timers(.true.) ! optinal argument .true. starts FAM timers
  call start_timer(T_fam)


  !-----------------------------------------------------------------------------
  ! Read input from STDIN
  call ReadInput()

  !-----------------------------------------------------------------------------
  ! Initalize the matrices for performing derivatives on the mesh
  call inilag()

  !------------------------------------------------------------------------------
  ! Read all information from a .wf file
  call ReadWavefunction()
  !------------------------------------------------------------------------------
  ! Print all relevant input gleaned from STDIN and the wf file.
  call PrintInput()

  ! The on-the-fly treatment of the spwf derivatives covers the HF/NLO FAM
  ! chain only: the HFB off-diagonal pairing densities and the N2/N3LO delta
  ! matrix elements still read stored derivatives.
  if(.not. store_derivatives .and. pairingtype /= 0) then
    call stp('store_derivatives = .false. is not implemented for (Q)FAM with pairing', routine='run_FAM')
  endif

  !-----------------------------------------------------------------------------
  ! Step 0: calculate mean-field quantities and prepare the spwf states
  ! Provide memory for the derivatives of the spwfs
  ! Derive all single-particle wavefunctions on the mesh
  call allocate_memory_derivatives(PairingType)
  if(store_derivatives) call deriveHF()
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Solve the pairing problem
  !
  ! Note: if HFB is active, we do NOT rediagonalize the HFB Hamiltonian unless
  !       it is absolutely necessary. The reason is that any such diagonalisation
  !       might result in arbitrary phases occuring in the Bogoliubov transformation.
  !       Such phases do not affect the calculated strength, but they do propagate
  !       into the forward and backward amplitudes and the matrix elements of
  !       the external perturbation - this renders postanalysis very hard.
  !
  !       Thus, we take the Bogoliubov transformation as read from file.
  scheme = -1
  if( .not. Bogofromfile .or. (.not. readHFBinfofile)) then
    print 4
    print 5
    print 6
    print 7
    print 4
    scheme = 0
  endif

  call SolvePairing(scheme, ifail)
  ! NOTE: we DO NOT construct the canonical basis here since we want to save on memory

  ! if doing HF, we construct the full HF densities rather than the merely the vector rho_can
  if (pairingtype == 0) call iniHFdensities()
  ! Mean-field densities and potentials
  Density = densit_offdiag_restricted(rho_pairing, kappa_pairing)
  call CalculateMoments(Density,.true.)           ! necessary here if constraints are included
  Potentials  = calcPotentials(Density)

  if(pairingtype==0) then
    !----------------------------------------------------------------------------------
    ! Perform an explicit diagonalisation of the single-particle hamiltonian
    !  to ensure a "clean" start for FAM-RPA calculations
    !
    ! ATTENTION: this explicit diagonalisation can break the apparent agreement
    !            between proton and neutron matices since the LAPACK diagonalisation
    !            might perform different rotations of the spwfs dependent on small
    !            numerical details.

    ! Construct the matrix of the single-particle hamiltonian
    sphamil     = Calc_Sphamil(potentials, .true.)
    ! Diagonalise and transform spwf states
    call apply_subspace_rotation(sphamil, HFTransfo, spenergies)
    if(store_derivatives) call deriveHF() ! and update derivatives
    ! diagonalisation done; now recalculate other quantities
    call SolvePairing(pairingscheme, ifail)
    ! ... make sure the full density matrix gets repopulated!
    if (pairingtype == 0) call iniHFdensities()

    Density = densit_offdiag_restricted(rho_pairing, kappa_pairing)
    Potentials  = calcPotentials(Density)
  endif

  ! Explicitly recalculate dispersion to provide an idea of the quality of the mean-field state
  dispersions = calculate_spwf_dispersions(potentials)
  ! ... further update mean-field quantities and print a full summary
  call update_spwf_properties_HF () !
  print_adv_spwf_properties = .true.
  call setBelyaevProcedure()
  ! Calculate the energy ... but do not include expensive contributions that have to be calculated in the canonical basis - which is not constructed in FAM runs.
  call CalcEnergy(Density,Potentials,pairingtype/=2)
  ! call calc_avg_gap()
  call full_printout(0,.false.,print_adv_spwf_properties)

  !---------------------------------------------------------------------------------
  ! Evaluate the energy-weighted sum rule
  ewsr = calc_EWSR(Density)

  !---------------------------------------------------------------------------------
  ! create the FAM output file
  call init_fam_file(famfile)

  !---------------------------------------------------------------------------------
  ! allocate the flattend single-particle hamiltonians (+pairing fields)
  if(.not. allocated(dH_flat)) then
    if(pairingtype==0) then
      allocate(dH_flat(nwt * nwt))
    else
      allocate(dH_flat(3 * nwt * nwt))
    endif
  endif

  if(.not. allocated(dH_flat_next)) then
    if(pairingtype==0) then
      allocate(dH_flat_next(nwt * nwt))
    else
      allocate(dH_flat_next(3 * nwt * nwt))
    endif
  endif

  ! print * , 'test [R,P] = i'
  ! call test_RP_commutator

  !---------------------------------------------------------------------------------
  ! solving FAM for a range of omega frequencies
  omega_num = int((omega_max - omega_min) / omega_step) + 1

  omega_curr = omega_min

  print *, "Starting the FAM calculation over ", omega_num, " frequencies from ", omega_min, " to ", omega_max, " MeV "
  do omega_index=1, omega_num

    print 11, omega_curr

    !-------------------------------------------------------------------------------
    ! initialise FAM matrices end set perturbing external field

    num_iter = 0
    call inifam(omega_curr, Density, Finfile)


    !-------------------------------------------------------------------------------
    ! calculate the free response by running one FAM loop starting from dh = 0

    print *, 'Calculate the free response'
    dH_flat = 0
    call iterate_dHsp(dH_flat, dH_free_flat)
    print *, 'S_free =', strength
    ! this also sets all other quantities like drho, dkappa, X, Y, dH20 to their free value


    !-------------------------------------------------------------------------------
    ! optional : read X and Y from XYinfile if provided

    if (XYinfile /= '') then
      call read_XY(XYinfile, X, Y)
      call store_XY_hist(X,Y)

      strength =  calc_strength()
      print * , 'strength at initialising X, Y :', strength

      ! perform partial FAM loop to obtain dH from X and Y
      call FAM_XY_to_dH(X, Y, dH_flat)
      ! dH_flat serves as the initialisation for the upcoming iterative FAM solvers

    else
      ! If XYinfile is not present, then the free response is used as initalisation
      ! of dH_flat in the iterative solvers

      dH_flat = dH_free_flat

    endif

    !-------------------------------------------------------------------------------
    ! Run all kinds of unit tests; should be made optional as this includes a stop statement
    if(unit_test) call run_FAM_tests() ! Note: contains a stop statement!

    !-------------------------------------------------------------------------------
    ! if XYtoF, calculate F staring from XY

    if (XYtoF) then
      ! check if there is an XY input
      if (XYinfile == '') then
        print *, "ERROR: Cannot calculate F from XY if no input file XYinfile is provided. Stopping..."
        stop
      endif

      ! Compute F from XY, passing dH_flat since is already computed with read XY
      call Multiply_XY_with_QRPAmat(X, Y, dcmplx(omega_curr,smear), F, dH_flat)

      ! BODGE : set fam_mixingscheme to -1 to skip all iterative FAM solvers
      fam_mixingscheme = -1

    endif


    is_converged = .false.
    is_divergent = .false.

    !-------------------------------------------------------------------------------
    ! start the iterative solver unless maxiter = 0 providing the free response.
    if (fam_mixingscheme == 0 .and. fam_maxiter > 1) then

      !---------------------------------------------------------------------------------
      ! OPTION 0 : GMRES on implicit matrix*vector procedure one_minus_T()
      !---------------------------------------------------------------------------------

      call alloc_gmres(one_minus_T, dH_free_flat, fam_maxiter, fam_maxhist, &
           &           fam_precision, norm_dH, ScProd_dH)

      fam_verbose_saved = fam_verbose
      fam_verbose = 0

      call init_gmres(dH_flat)


      do iter=1, gmres_itermax
        !---------------------------------------------------------------------------------
        ! Perform one GMRES iteration
        call iterate_gmres()

        !---------------------------------------------------------------------------------
        ! stop on breakdown : the Krylov subspace is invariant and the current
        ! approximant is the exact solution within it
        if (gmres_breakdown) then
          print 1
          print *, "   GMRES breakdown, stopping."
          num_iter = iter
          print 1
          exit
        endif

        !---------------------------------------------------------------------------------
        ! test convergenence
        if (gmres_res < gmres_precision) then
          print 1
          print *, "Hooray! GMRES is converged! "
          num_iter = iter
          print 1
          exit
        endif

        if (iter == gmres_itermax) then
          print 1
          print 1
          print *, "   Reached maximal number of iterations, ", fam_maxiter
          num_iter = - gmres_itermax
        endif

      enddo


      !---------------------------------------------------------------------------------
      ! obtain the GMRES solution and perform one last iteration
      call extract_x_gmres()

      print *, "One final FAM iteration based on GMRES solution:  "
      fam_verbose = fam_verbose_saved
      call iterate_dHsp(x_gmres, dH_flat_next)
      fam_residual = norm_dH(dH_flat_next - x_gmres) / norm_dH(x_gmres)
      print *, "Convergence check : || FAM(dH) - dH || / ||dH|| = ", fam_residual

      call dealloc_gmres()


    else if (fam_mixingscheme == 1) then

      !---------------------------------------------------------------------------------
      ! OPTION 1 : linear mixing while employing iterate_dHsp()
      !---------------------------------------------------------------------------------

      ! initialise the sp hamiltonians to the ones of the free response
      dH_flat_next = 0

      ! Start of the iterations
      do iter=1, fam_maxiter

        print 1
        print 2, iter

        ! iterate the single-particle Hamiltonian by one complete FAM loop dH -> T(dH) + dH_free
        call iterate_dHsp(dH_flat, dH_flat_next)

        ! simple linear mixing of sp hamiltonians dH[i+1] = a * dH[i+1] + (1-a) * dH[i]
        dH_flat_next = fam_lin_mix * dH_flat_next + (1.0_dp - fam_lin_mix) * dH_flat

        !---------------------------------------------------------------------------------
        ! test convergence

        ! Exit the loop if convergence is achieved.
        if (iter > 1) then ! at least two iterations to be able to compare
          call test_convergence(is_converged, is_divergent)
          fam_residual = norm_dH(dH_flat_next - dH_flat) / norm_dH(dH_flat)
          print *, "Convergence check : || FAM(dH) - dH || / ||dH|| = ", fam_residual

          if(is_converged) then
            print 1
            print 1
            print *, "   Hooray! FAM is converged! "
            num_iter = iter
            exit
          endif
          if(is_divergent) then
            print 1
            print 1
            print *, "   FAM diverges, exiting"
            num_iter = - iter
            exit
          endif
        endif
        if (iter == fam_maxiter) then
          print 1
          print 1
          print *, "   Reached maximal number of iterations, ", fam_maxiter
          num_iter = - fam_maxiter
        endif

        ! shift dH to prepare for the next iteration
        dH_flat = dH_flat_next

      enddo
    endif

    call check_box_size()


    !---------------------------------------------------------------------------------
    ! store the converged strength
    !---------------------------------------------------------------------------------

    ! strength = calc_strength()
    call calc_strength_decomp(S_complex_decomp, S_decomp)

    call printfam_end(S_decomp, num_iter, fam_residual)

    ! call append_fam_file(S_decomp, num_iter, trim(famfile)//'.inclSM')


    ! subtract the spurious mode
    if (remove_spurious) call subtract_spurious_modes()

    call calc_strength_decomp(S_complex_decomp, S_decomp)

    call printfam_end(S_decomp, num_iter, fam_residual)

    call append_fam_file(S_decomp, num_iter, famfile)

    if(xyfile /= '') then
      call init_xy_file(xyfile)
      call append_xy_file(xyfile)
    endif

    if(denfile /= '') then
      call init_perturbed_denfile(denfile)
      call append_perturbed_denfile(dRs, dRa, denfile)
    endif

    if(dhoutfile .ne. '') then 
      call init_xy_file(dhoutfile)
      call append_xy_file(dhoutfile, dH(:,:,1), dH(:,:,2))
    endif

  
    !call test_L_Linv(X, Y, F, dcmplx(omega_curr,smear))

    omega_curr = omega_curr + omega_step

  enddo ! end loop over omega

  if(foutfile .ne. '') then 
    call init_xy_file(foutfile)
    call append_xy_file(foutfile, F(:,:,1), F(:,:,2))
  endif


  print *, "Reached the end successfully"

  call stop_timer(T_fam)
  call print_all_timers()


  ! end of one FAM calculation;

end program run_FAM
