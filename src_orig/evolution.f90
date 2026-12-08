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
module evolution
!==============================================================================
!
! Module that governs the evolution of the single-particle wavefunctions from 
! one SCF iteration to the next. This evolution is determined principally by
! one single keyword in the Evolution namelist.
! 
! This can currently take the following values:
!     IMTIME => Gradient Descent/Imaginary Time
!     HEAVYB => Heavy-ball dynamics
!
! Note that setting these keywords has many consequences, from convergence speed
! to memory requirements, the way a calculation scales to multiple MPI ranks 
! up to the very definition of what constitutes an "iteration". Be sure to 
! spend some time thinking about what option to choose!
!
! These settings are "catch-all" and by default define many things about the 
! evolution, althought several other flags can determine specific aspects of 
! evolution. 
!
! TODO: complete documentation
! 
! 1. ortho_strategy      : 
! 2. subspace_rotation   :
! 3. spwf_preconditioning:
! 
! Not all combinations of options are valid inputs!
!
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! Hephaestos keywords
!
! N2               : $N2
! N3               : $N3
!===============================================================================

    use wavefunctions
    use functional
    use spectrum_count_module, only : chebyshev_count
    use spectrum_lobpcg_module, only : lobpcg_solve
    use preconditioning
    use timing
    use HFB, only : estimategradparams, gradient_stepsize,             &
                    gradient_safety, gradient_mu
    use pairing, only : qpenergies, hfbgaps
    use BCS, only : BCSgaps
    use Cranking, only : CrankType, crank_smooth, CrankValues,          &
                        TotalAngMom, totalangmom_dens, J2_sp,          &
                        CrankScaleFactor

    implicit none

    !---------------------------------------------------------------------------
    ! Parameters of the iteration scheme
    real(KIND=dp):: dt    =  0.01d0
    real(KIND=dp):: hbar  =  6.58211928_dp
    real(KIND=dp):: stepsize_safety = 0.9d0
    !---------------------------------------------------------------------------
    ! Default value of the momentum factor.
    real(KIND=dp) :: momentum=0.0d0
    !---------------------------------------------------------------------------
    ! Norm of the gradient and weighted sum of the dispersions
    real(KIND=dp) :: gradientnorm, d2h
    !---------------------------------------------------------------------------
    ! Strategy determination for the evolution of the spwfs
    ! Strategy = the "global" selection of algorithm 
    !   IMTIME    => Gradient Descent/Imaginary Time
    !   HEAVYBALL => Heavy-ball dynamics
    !   HBSANE    => "Sane" heavy-ball dynamics
    !   LOBPCG    => fixed-block LOBPCG diagonalization per SCF iteration
#if(USE_MPI > 0)
    character(len=20) :: Strategy = 'HBSANE'
#else
    character(len=20) :: Strategy = 'HEAVYBALL'
#endif
    !
    ! Orthonormalisation strategy
    ! - - - - - - - - - - - - - - -
    !   GRAMSCHMIDT => Gram-Schmidt "sequential" orthonormalisation
    !   CHOLESKY    => Cholesky decomposition
#if(USE_MPI > 0)
    character(len=20)               :: ortho_strategy = 'CHOLESKY'
#else
    character(len=20)               :: ortho_strategy = 'GRAMSCHMIDT'
#endif
    !
    ! Subspace rotation 
    ! - - - - - - - - - - -
    !    whether or not to throw in an explicit diagonalisation of the 
    !    single-particle hamiltonian in the subspace spanned by the spwfs
    !    in memory.
#if(USE_MPI > 0)
    logical :: subspace_rotation = .true.
#else
    logical :: subspace_rotation = .false.
#endif

    !
    ! TODO: describe inner_iterations
    !
    integer :: max_inner_iter = 1
    !---------------------------------------------------------------------------
    !Procedure that determines the evolution of a Spwf under imaginary time.
    abstract interface
      subroutine Evolve_interface(F,Iteration)
        import PotentialVector
        type(PotentialVector), intent(in) :: F
        integer, intent(in)               :: iteration
      end subroutine
    end interface
    procedure(Evolve_Interface),pointer :: Evolve_subspace
    !---------------------------------------------------------------------------
    ! Allow MOCCa to estimate the runtime parameters of the heavy-ball
    ! algorithm for the linear subproblem or stay faithful to those specified 
    ! by the user. 
    logical :: EstimateParams     = .true.
    !---------------------------------------------------------------------------
    ! Inverse of the second order derivative matrices with appropriate constants
    real*8, allocatable :: preconX(:,:,:,:)
    real*8, allocatable :: preconY(:,:,:,:)
    real*8, allocatable :: preconZ(:,:,:,:)
    !---------------------------------------------------------------------------
    ! Parameter controlling the locking behaviour
    !  if locking_treshold < 0 -> no locking
    !  else, lock spwf if dispersion d2h < locking_treshold
    real(KIND=dp)        :: locking_treshold = -1
    !  SPECTRUM mode: fraction of a state's residual criterion at which it
    !  locks as a deflation constraint of the LOBPCG solve. The constraints'
    !  error floors every still-iterating state's honest residual, so the
    !  fraction must stay well below 1 (see the spectrum page of the user
    !  guide for the full error-control chain).
    real(KIND=dp)        :: lobpcg_lock_fraction = 1.0e-2_dp
    !  LOBPCG evolution strategy: the per-state residual criterion
    !  sqrt(||r||^2), in MeV, of the per-SCF-iteration solve for the
    !  OCCUPIED states. It bounds every eigenvalue error (Krylov-Weinstein)
    !  and, occupation-weighted, the dispersion d2H the convergence test
    !  judges: at 1E-4 each dispersion is ~1E-8, far below disp_prec.
    real(KIND=dp)        :: lobpcg_residual_criterion = 1.0e-4_dp
    !  LOBPCG evolution strategy, fixed-iteration mode: a positive value
    !  caps every per-SCF-iteration solve at that many LOBPCG iterations
    !  instead of full convergence - the next iteration warm-starts from
    !  the partially converged states. <= 0 solves every block to its
    !  criteria in one go.
    integer              :: lobpcg_inner_iter = -1
    !  LOBPCG evolution strategy: use the kinetic shift-Laplacian
    !  preconditioner (lobpcg_apply_m) in the per-SCF-iteration solves.
    !  .false. runs the unpreconditioned LOBPCG, where the basis holds only
    !  the current iterate and the residual per active state.
    logical              :: lobpcg_precondition = .true.
    !  LOBPCG evolution strategy: the per-state residual criterion, in MeV,
    !  for the UNOCCUPIED states. They carry no physics (the density, the
    !  energy and the convergence tests see occupied states only), so they
    !  are judged loosely; they must still converge well enough that the
    !  occupied/tail classification against the Fermi energy is unambiguous.
    real(KIND=dp)        :: lobpcg_tail_criterion = 1.0_dp
    !  LOBPCG evolution strategy: on-the-fly occupied/tail classification
    !  with a tail cache. The tier of every honestly-solved state is
    !  re-derived inside the solve from the thetas each iteration computes
    !  anyway (no re-solve rounds), and converged tail states safely above
    !  the Fermi energy (by more than lobpcg_cache_margin) skip the
    !  pre-pass h application of the next solve entirely: they enter
    !  neither the basis nor the constraint block, only the spectrum.
    !  Occupied states are always solved honestly; a solve that did not
    !  converge disables the cache for the next iteration.
    logical              :: lobpcg_tail_cache = .false.
    real(KIND=dp)        :: lobpcg_cache_margin = 2.0_dp
    logical, allocatable :: tail_cache_mask(:)
    integer, allocatable :: tail_cache_age(:)
    logical              :: tail_cache_ready = .false.

    !  Stagnation fallback: an active spwf whose dispersion has not improved
    !  for stagnation_iter consecutive iterations is locked as well. Grows
    !  from the heavy-ball + GS structure: once a state's h-residual points
    !  only along locked spwfs, its updates are annihilated by the
    !  orthonormalisation and it can never improve further.
    integer              :: stagnation_iter = 0
    real(KIND=dp), allocatable :: best_dispersion(:)
    integer, allocatable      :: stagnation_counter(:)
    !  Per-spwf heavy-ball parameters as last used by Evolve_spectrum;
    !  kept for diagnostics printing only.
    real(KIND=dp), allocatable :: dt_states(:), mu_states(:)

contains
    
    subroutine ReadEvolution(file_number)
        !-----------------------------------------------------------------------
        ! Read the information on the evolution of the spwfs. 
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! Input:
        !   file_number : optional integer. If present, read from (open) channel
        !                 with this number. If absent, read from STDIN.
        !-----------------------------------------------------------------------
        use geninfo

        integer(dp), intent(in), optional   :: file_number
#if(USE_MPI>0)
        integer                             :: mpi_err
#endif

        namelist /evolution/ dt, momentum,                                     &
        &                    gradient_stepsize, gradient_mu,                   &
        &                    maxiter, printiter, strategy,                     &
        &                    estimateparams, estimategradparams,               &
        &                    gradient_safety, efficientHFB,                    &
        &                    stepsize_safety, freezeiter,                      &
        &                    ortho_strategy, subspace_rotation, d2H_freeze,    &
        &                    max_inner_iter, locking_treshold,                &
        &                    lobpcg_lock_fraction, stagnation_iter,           &
        &                    lobpcg_residual_criterion, lobpcg_inner_iter,    &
        &                    lobpcg_precondition, lobpcg_tail_criterion,      &
        &                    lobpcg_tail_cache, lobpcg_cache_margin
        !-----------------------------------------------------------------------
        ! Only the very first MPI rank reads the input
        if(MPI_RANK.eq.0) then
          if(present(file_number)) then
            read(unit=file_number, nml=evolution)
          else
            read(unit=*, nml=evolution)
          endif
        endif
#if(USE_MPI > 0)
        !-----------------------------------------------------------------------
        ! Broadcasting from rank 0 to the rest
        call MPI_BCAST(dt       , 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(momentum , 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(gradient_stepsize, 1, MPI_REAL8, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(gradient_safety  , 1, MPI_REAL8, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(stepsize_safety  , 1, MPI_REAL8, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)

        call MPI_BCAST(estimateparams,     1, MPI_LOGICAL, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(estimategradparams, 1, MPI_LOGICAL, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(efficientHFB      , 1, MPI_LOGICAL, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)
        
        call MPI_BCAST(strategy  ,len(strategy), MPI_CHARACTER, 0, & 
        &                                               MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(ortho_strategy, len(ortho_strategy), MPI_CHARACTER, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(subspace_rotation, 1, MPI_LOGICAL, 0, &
        &                                               MPI_COMM_WORLD, mpi_err)

        call MPI_BCAST(maxiter   , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(max_inner_iter, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(lobpcg_precondition, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(lobpcg_tail_criterion, 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(lobpcg_tail_cache, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(lobpcg_cache_margin, 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(printiter , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(freezeiter, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(d2H_freeze, 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpi_err)
        !-----------------------------------------------------------------------
#endif
        !-----------------------------------------------------------------------
        ! Bookkeeping that each rank should do
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! a) Assign the correct preconditioner
!        Precondition = to_upper(Precondition )
!        if(adjustl(Precondition) .eq. 'PG' ) then
!            Precon => Precondition_PG
!        else 
!            Precon => Precondition_none
!        endif
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! b) assign the correct evolution routine
#if( $FAM == 0)
        Strategy = to_upper(Strategy)
        if(adjustl(Strategy) .eq. 'IMTIME' ) then
            Evolve_subspace => Evolve_graddesc
        elseif(adjustl(Strategy) .eq. 'HEAVYBALL') then
            Evolve_subspace => Evolve_momentum
        elseif(adjustl(Strategy) .eq. 'HBSANE') then
            Evolve_subspace => Evolve_momentum_sane
        elseif(adjustl(Strategy) .eq. 'LOBPCG') then
            Evolve_subspace => Evolve_lobpcg
        else
            call stp('STRATEGY NOT RECOGNIZED.')
        endif
#endif
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! d) assign the correct orthonormalisation routine
        ortho_strategy = to_upper(ortho_strategy)
        if(adjustl(ortho_strategy) .eq. 'GRAMSCHMIDT' ) then
            Orthonormalize => GramSchmidt
        elseif(adjustl(ortho_strategy) .eq. 'LOEWDIN') then
            call stp('Implementation error')
!            Orthonormalize => Loewdin
        elseif(adjustl(ortho_strategy) .eq. 'CHOLESKY') then
            Orthonormalize => Cholesky_orthonormalisation
        else
            call stp('Orthonormalisation strategy not recognized.')
        endif
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    end subroutine ReadEvolution

    subroutine PrintEvolution
        !-----------------------------------------------------------------------
        ! Print the information on the way the spwfs are evolved in this 
        ! calculation.
        !-----------------------------------------------------------------------

        1 format(80('-'))
        2 format(' Evolution strategy: ', a20 )
        3 format('   dt= ', f7.4, ' mu= ', f7.4 )
       31 format('   maxiter =', i5, ' printiter = ', i5, ' max_inner_iter = ', i5)
       32 format('   freezeiter= ', i5, ' d2H_freeze = ', es10.3)
        4 format('   Estimate (dt,mu) linear subproblem  : ', a3)
       41 format('   Safety factor for linear subproblem : ', f7.4)
       42 format('   Estimate (dt,mu) pairing subproblem : ', a3)
       43 format('   Safety HFB-gradient                 : ', f7.4)

!        5 format(' Preconditioning   : ', a20 )
        6 format(' Diagonalise the s.p. hamiltonian: ', a3)
        7 format(' EfficientHFB : ACTIVE! ')

        8 format(' Orthonormalisation strategy: ', a20)
        9 format(' Subspace rotation          :   ACTIVE')
       10 format(' Subspace rotation          : INACTIVE')
       44 format(' Locking: dispersion treshold = ', es10.3)
       45 format(' LOBPCG residual criterion  : ', es10.3, ' (MeV)')
       46 format(' LOBPCG iterations per SCF step : ', i0, ' (fixed)')
       47 format(' LOBPCG preconditioner      : OFF')
       48 format(' LOBPCG tail cache          : ON, margin = ', f6.2, ' MeV')
        print 1
        print 2, adjustl(Strategy)
        if(adjustl(Strategy) .eq. 'LOBPCG') then
           print 45, lobpcg_residual_criterion
           if(lobpcg_inner_iter > 0) print 46, lobpcg_inner_iter
           if(.not. lobpcg_precondition) print 47
           if(lobpcg_tail_cache) print 48, lobpcg_cache_margin
        endif
        print 31, maxiter, printiter, max_inner_iter
        print 32, freezeiter, d2H_freeze
        if( EstimateParams) then
          print 4, 'YES'
          print 41, stepsize_safety
        else 
          print 4, ' NO'
          print 3, dt, momentum
        endif

        if( EstimateGRADParams) then
          print 42, 'YES'
          print 43, gradient_safety
        else 
          print 42, ' NO'
          print 3, gradient_stepsize, gradient_mu
        endif
!        print 5, adjustl(Precondition)

        if(efficientHFB) print 7
        if(diagsphamil) then
            print 6, 'YES'
        else
            print 6, 'NO'
        endif
        print 8, ortho_strategy
        
        if(subspace_rotation) then
            print 9
        else
            print 10
        endif

        if(locking_treshold > 0) print 44, locking_treshold

    end subroutine PrintEvolution

!===============================================================================
! Evolution routines 
!===============================================================================
    !  #if( $FAM == 0) NOTE: to renable
    subroutine Evolve_graddesc(F,iteration)
        !-----------------------------------------------------------------------
        ! 
        ! a) For every wave-function do a gradient step
        !    
        !    psi => ( 1 - dt/hbar h ) psi
        !
        ! b) Calculate values:
        !
        !    < psi | h   | psi >
        !    < psi | h^2 | psi >
        !
        ! c) Orthonormalize within symmetry blocks
        !
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Input:
        !  F        : potentials determining the single-particle hamiltonian
        !  iteration: iteration count
        !-----------------------------------------------------------------------

        use wavefunctions
        
        type(PotentialVector), intent(in) :: F
        type(PotentialVector)             :: Fcombined
        integer, intent(in)               :: iteration
        integer             :: wave, iso, iter
        real(KIND = dp)     :: hpsi(nx*ny*nz,4)

        gradientnorm = 0.0_dp
        d2h          = 0.0_dp

        iter = iteration      ! To get around the unused variable warnings
                              ! from compilers. Note that the variable needs to
                              ! be declared for the procedure pointers to work.

#if(USE_MPI > 0)
        call stp('Subroutine evolve_graddesc is not ready for use in MPI calculations.')
#endif
        ! All spwfs see the same potentials: combine once, then apply.
        Fcombined = F
        call combine_potentials(Fcombined)
        do wave=1,nwt
            if(wave .le. nwn) then
                iso = -1
            else
                iso = +1
            endif

            hpsi = apply_sphamil_prec( hfpsi(:,:,wave),                      &
            &              hfdpsi(:,:,:,wave)    ,                           &
            &              hfddpsi(:,:,:,wave)   ,                           &
$N3         &              hfdddpsi(:,:,:,wave)  ,                           &
            &              sx(:,wave), sy(:,wave), sz(:,wave),iso,.false.,   &
            &              Fcombined)

            spenergies(wave)  = sum(hfpsi(:,:,wave) * hpsi(:,:)) * dv
            dispersions(wave) = sum( hpsi(:,:)**2)  * dv   -spenergies(wave)**2          

            select case(pairingtype)
            case(0,1)
              d2h          = d2h + rho_can(wave)*dispersions(wave)
              gradientnorm = gradientnorm + rho_can(wave) *                    &
              & sum((spenergies(wave) * hfpsi(:,:,wave) - hpsi(:,:))**2)*dv
            case(2) 
              d2h          = d2h + rho_pairing(wave,wave)*dispersions(wave)
              gradientnorm = gradientnorm + rho_pairing(wave,wave) *           &
              & sum((spenergies(wave) * hfpsi(:,:,wave) - hpsi(:,:))**2)*dv
            end select
              
            hpsi =   hpsi - spenergies(wave) * hfpsi(:,:,wave)
            !hpsi =   Precon(hpsi, sx(:,wave), sy(:,wave), sz(:,wave), iso)    

            hfpsi(:,:,wave) = hfpsi(:,:,wave) -  dt/hbar * hpsi
        enddo
    
        gradientnorm = sqrt(gradientnorm)/(neutrons + protons)  

        call orthonormalize

    end subroutine Evolve_graddesc

    subroutine Evolve_momentum(F, iteration)
        !-----------------------------------------------------------------------
        ! 
        ! Evolution of the single-particle wavefunctions in memory through
        ! heavy-ball evolution. 
        !
        ! (0) If asked for, estimate the evolution parameters dt and mu.
        ! (1) For every wave-function do a gradient step, but with and added 
        !     momentum term 
        !
        !    psi^(i+1) => psi^(i) - dt/hbar * g^(i)  + mu * deltapsi
        !    
        !    where 
        !      *) deltapsi is the difference  psi^(i) - psi^(i-1)
        !      *) g^(i) is the relevant gradient of the s.p. wavefunction.
        !
        !
        !    g^(i) can have two different forms:
        !      (i) If the code is attempting to diagonalize the s.p. hamiltonian
        !          completely, then the gradient is the "full" gradient:
        !
        !          g^(i) =  h^(i) | psi^(i) > - eps^i  | psi^(i) > 
        !          eps^i =  < psi^(i) | h^(i) | psi^(i) >
        !          
        !          where the subtraction just takes away the gradient in the
        !          direction of the spwf itself.
        !
        !     (ii) If the code is trying to construct the space spanned by 
        !          the lowest eigenstates of h (without resolving the 
        !          individual eigenstates by iteration), then we take 
        !     
        !           g^(i) =  h^(i) | psi^(i) > - \sum_j \lambda_j | psi_j > 
        !           lambda_j =  < psi^(j) | h^(i) | psi^(i) >
        !
        !           where the sum runs over ALL single-particle states in 
        !           memory. Hence, we are only exploring "new" directions that
        !           can actually lower the Routhian, without shuffling around
        !           single-particle states in memory.
        !
        ! (2) To end the evolution, orthonormalize all the s.p.w.fs.
        !
        ! As side-effects, the code calculates 
        !
        !   (a) The Hartree-Fock transformation linking the spwfs in memory
        !       to the Hartree-Fock basis. If we diagsphamil =.true., then this
        !       is the trivial transformation. Otherwise, this array is 
        !       constructed by diagonalising the sp. hamiltonian in the 
        !       subspace of the spwfs in memory, BEFORE the heavy-ball 
        !       evolution. Hence, it diagonalizes
        !
        !         h_ij = <psi_i | h | \psi_j >
        !
        !   (b) spenenergies array
        !       If diagonalizing the sp hamiltonian:
        !            spenergies(i )=  < psi^(i) | h^(i) | psi^(i) >     
        !       Else, the eigenvalues of the sphamiltonian obtained from the 
        !       diagonalisation mentioned above.
        !
        !   (c) gradientnorm
        !       Convergence measure that measures the size of the gradients.
        !   (d) d2h:
        !       Weighted dispersion of the spwfs, only calculated when
        !       diagsphamil = .true.
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Input:
        !  F        : potentials determining the single-particle hamiltonian
        !  iteration: iteration count
        !-----------------------------------------------------------------------

        use wavefunctions

        ! Explicit declaration of linear algebra routines
        external :: DSYEV
        
        type(PotentialVector), intent(in) :: F
        type(PotentialVector)             :: Fcombined
        integer, intent(in)               :: iteration
        integer, allocatable              :: indices(:)
        integer               :: wave, iso, B, si, N, wave2, lwork, ifail

        integer               :: current_batch, cutoff_batch
        integer               :: wg, wg2, der_index
        logical               :: on_the_fly, all_lower_converged
#if(USE_MPI>0)
        integer               :: mpi_err
#endif
        real(KIND=dp), allocatable :: work(:)
        real(KIND=dp)              :: hpsi(nx*ny*nz,4) 

        call start_timer(T_evolution)

        if(.not.allocated(Momentum_Updates)) then
          ! we only store the history for the LOCALLY stored wavefunctions
          allocate(Momentum_Updates(nx*ny*nz,4,nwt_local))
          Momentum_Updates = 0.0_dp
        endif

        if(.not.allocated(sphamil)) then 
          allocate(sphamil(nwt,nwt)) ; sphamil = 0.0d0
        endif

        ! Locked spwfs become active again unless they are sacrificial
        where(iteration_status == ITS_LOCKED) iteration_status = ITS_ACTIVE
        ! Check what spwfs we can lock
        if(locking_treshold > 0) then
          if(allocated(stagnation_counter)) then
             if(size(stagnation_counter) < nwt)                                  &
     &                     deallocate(stagnation_counter, best_dispersion)
          endif
          if(.not.allocated(stagnation_counter)) then
             allocate(stagnation_counter(nwt), best_dispersion(nwt))
             stagnation_counter = 0       ; best_dispersion = huge(1.0_dp)
          endif
          si = 0
          do B=1,8
             N = HFBlocks(B)
             if(N.eq.0) cycle
             indices = OrderSpwfsSym(B)
             ! A spwf is lockable if converged, or if its dispersion has
             ! stopped improving (new best) for stagnation_iter iterations.
             do wave=1,N
                if(stagnation_iter > 0                                       &
     &               .and. dispersions(indices(wave)) < 0.9_dp               &
     &                                       * best_dispersion(indices(wave))) then
                   best_dispersion(indices(wave)) = dispersions(indices(wave))
                   stagnation_counter(indices(wave))  = 0
                elseif(stagnation_iter > 0) then
                   stagnation_counter(indices(wave))                          &
     &                  = stagnation_counter(indices(wave)) + 1
                endif
                if(stagnation_iter > 0 .and.                                  &
     &               stagnation_counter(indices(wave)) == stagnation_iter) then
                   print '(a,i6,a,es12.4,a,f9.3)', ' Stagnation: locking spwf ',  &
     &                  indices(wave), ' at dispersion',                        &
     &                  dispersions(indices(wave)), ', spenergy',             &
     &                  spenergies(indices(wave))
                endif
             enddo
             do wave=1,N
                all_lower_converged = .true.
                do wave2=1,wave
                  if(.not. ( dispersions(indices(wave2)) <= locking_treshold   &
     &                 .or. (stagnation_iter > 0 .and.                        &
     &                 stagnation_counter(indices(wave2)) >= stagnation_iter)  &
     &                 ) ) then
                     all_lower_converged = .false.
                  endif
                enddo
                if(all_lower_converged .and.                          &
                     &    iteration_status(indices(wave)) /= ITS_SACRIFICIAL) then
                   iteration_status(indices(wave)) = ITS_LOCKED
                endif
             enddo
             !print ('(1a10, 99es10.2)'), 'dispersions = ', dispersions(si+1:si+N)
             !print ('(1a10, 99es10.2)'), 'spenergies  = ', spenergies(si+1:si+N)
             si = si + N
          enddo
        else
           where(iteration_status == ITS_LOCKED) iteration_status = ITS_ACTIVE
        endif

        if(EstimateParams) call IterativeEstimation(F,iteration)

        si           = 0
        gradientnorm = 0.0_dp
        d2h          = 0.0_dp

        ! Zero everything about the evolving spwfs
        do wave=1,nwt
           if(iteration_status(wave) == ITS_LOCKED) cycle
           hftransfo(wave,:) = 0.0d0
           hftransfo(:,wave) = 0.0d0
           spenergies(wave)  = 0.0d0
           dispersions(wave) = 0.0d0
           sphamil(wave,:)   = 0.0d0
           sphamil(:,wave)   = 0.0d0
        enddo

        ! All spwfs see the same potentials: combine once, then apply.
        Fcombined = F
        call combine_potentials(Fcombined)

        do B=1,8                       !<---- this loops over local spwf indices
          N = HFblocks(B) ; if(N.eq.0) cycle
          iso = -1
          if(B.gt.4) iso = +1
          do wave=si+1,si+N     ! = local index of the spwf
            wg = spwf_map(wave) ! = global index of the spwf

            if(iteration_status(wave) == ITS_LOCKED) then
              ! Don't evolve if locked, but do track contribution to weighted dispersion
              select case(pairingtype)
              case(0,1)
                d2h          = d2h + rho_can(wg)*dispersions(wg)
              case(2)
                d2h          = d2h + rho_pairing(wg,wg)*dispersions(wg)
              end select
              cycle ! go to the next spwf
            endif

            if(store_derivatives) then
              ! We have the derivatives precalculated
              der_index = wave
              on_the_fly = .false.
            else
              ! We do not have the derivatives precalculated
              der_index  = 1
              on_the_fly = .true.
            endif
            !-------------------------------------------------------------------
            ! Calculate the action of the single-particle hamiltonian.
            hpsi = apply_sphamil_prec(  hfpsi(:,:,wave)     ,                        &
            &                     hfdpsi(:,:,:,der_index),                          &
            &                    hfddpsi(:,:,:,der_index),                          &
$N3         &                   hfdddpsi(:,:,:,der_index),                         &
            &                  sx(:,wave), sy(:,wave), sz(:,wave),iso,on_the_fly,     &
            &                  Fcombined)


            ! 27/10/'26 : this is no longer hidden behind a condition
            !
            !       spenergies  : <psi|h  | psi>
            !       dispersions : <psi|h h| psi> - spenergies**2
            !
            ! Note: if diagsphamil == .false., then spenergies
            !       will get overwritten below by the diagonalisation of h
            spenergies(wg)  = sum(hfpsi(:,:,wave) * hpsi(:,:)) * dv
            dispersions(wg) = sum(hpsi(:,:)**2)*dv - spenergies(wg)**2

            ! d2h can be calculated as a convergence measure in this case
            select case(pairingtype)
            case(0,1)
               d2h          = d2h + rho_can(wg)*dispersions(wg)
            case(2)
               d2h          = d2h + rho_pairing(wg,wg)*dispersions(wg)
            end select

#if(PASTA == 0)
            !-------------------------------------------------------------------
            ! We construct the matrix elements of the single-particle 
            ! hamiltonian in the basis of s.p. wavefunctions in memory.
#if(USE_MPI>0)
            call stp('Evolve_momentum is not yet ready for MPI calculations.')
#else
            do wave2=wave,si+N           ! local index
                wg2 = spwf_map(wave2)    ! global index
                sphamil(wg2,wg)  = sum(hfpsi(:,:,wave2) * hpsi(:,:))* dv
                sphamil(wg ,wg2) = sphamil(wg2,wg)
            enddo
#endif
#else 
            !-------------------------------------------------------------------
            ! ... but this is very costly when nwt is large, i.e. when doing 
            ! pasta  calculations, so we do something simple instead.
            !-------------------------------------------------------------------
            sphamil(wg,wg) = spenergies(wg)
#endif
            !-------------------------------------------------------------------
            if(diagsphamil) then
              ! We are diagonalising the s.p. hamiltonian completely, i.e.
              ! also in the space spanned by the s.p. wavefunctions in memory
              ! We simply move in the direction of h|psi\rangle
              hpsi =   hpsi - spenergies(wg) * hfpsi(:,:,wave)
            else
              ! We do not diagonalise the s.p. hamiltonian, we only try to 
              ! construct the subspace spanned by its lowest eigenstates. 
              ! Hence, our update should only take us into "new" directions.
              ! So, we orthogonalise the update direction to all spwfs in
              ! storage.
              call start_timer(T_Hortho)
              do wave2=si+1,si+N          ! local index
                wg2 = spwf_map(wave2)     ! global index
                hpsi = hpsi - sphamil(wg,wg2)*hfpsi(:,:,wave2)
              enddo
              call stop_timer(T_Hortho)
              ! The norm of the gradient can always be calculated as a 
              ! convergence measure.
              gradientnorm = gradientnorm + sum(hpsi**2)*dv
            endif

            !-------------------------------------------------------------------
            ! Add some history and 'momentum' to the update. 
            momentum_updates(:,:,wave) = &
            &               momentum*momentum_updates(:,:,wave) - dt/hbar * hpsi
          enddo

          do wave=si+1, si+N
            !-------------------------------------------------------------------
            ! Update the wavefunctions. Locked spwfs skip the gradient step
            ! above; their momentum_updates entry is stale and must not be
            ! applied either, or locked spwfs drift away from norm one.
            if(iteration_status(wave) == ITS_LOCKED) cycle
            hfpsi(:,:,wave) = hfpsi(:,:,wave) + momentum_updates(:,:,wave)
          enddo
          si = si + N
        enddo                     !<---- end of the loop over local spwf indices

        !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Bookkeeping for convergence criteria
        gradientnorm = sqrt(gradientnorm) 
        d2h          = d2h/(neutrons+protons)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Orthonormalize the new spwf basis.
        call orthonormalize
#if(USE_MPI > 0)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! Collecting all arrays on all MPI ranks. The ALLREDUCE calls are valid, 
        ! since we zeroed the initial arrays at the top of this routine.
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! nwt-scalars
        call MPI_ALLREDUCE(MPI_IN_PLACE,d2h         , 1, MPI_REAL8, MPI_SUM, &
        &                                                MPI_COMM_WORLD,mpi_err)
        call MPI_ALLREDUCE(MPI_IN_PLACE,gradientnorm, 1, MPI_REAL8, MPI_SUM, &
        &                                                MPI_COMM_WORLD,mpi_err)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! nwt-vectors
        call MPI_ALLREDUCE(MPI_IN_PLACE,dispersions , nwt, MPI_REAL8,          &
        &                                       MPI_SUM, MPI_COMM_WORLD,mpi_err)
        if(diagsphamil) then
          call MPI_ALLREDUCE(MPI_IN_PLACE,spenergies,                          &
          &                  nwt, MPI_REAL8,MPI_SUM, MPI_COMM_WORLD,mpi_err)
        endif
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! nwt-Matrices
        ! Note, this can be done block-wise in order to save on communication
        !       it CANNOT be included in the previous loop since it relies on 
        !       global indices
        call MPI_ALLREDUCE(MPI_IN_PLACE,sphamil , nwt**2, MPI_REAL8,       &
        &                                       MPI_SUM, MPI_COMM_WORLD,mpi_err)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
#endif

        !-----------------------------------------------------------------------
        ! Treatment of the HF transformation
        ! Note: this has been separated from the previous loop since it really
        !       needs to consider the entire sphamiltonian in a given subblock.
        !       Hence a new loop over symmetry blocks.
        !-----------------------------------------------------------------------
        si = 0
        do B=1,8                      !<---- this loops over global spwf indices
          N = HFblocks_global(B) ; if(N.eq.0) cycle
          iso = -1
          if(B.gt.4) iso = +1
          if(diagsphamil) then
              ! The HF-transfo we use is trivial, i.e. the s.p. wavefunctions
              ! in memory constitute the HF basis.
              do wave=1,N
                  hftransfo(si+wave,si+wave) = 1.0d0
              enddo
          else
              ! The s.p. wavefunctions in memory do not constitute the HF-basis.
              ! We diagonalise the single-particle hamiltonian (*) to 
              ! obtain the unitary transformation into that basis.
              !
              ! (*) Actually, the single-particle hamiltonian BEFORE the 
              !     heavy-ball evolution.
              call start_timer(T_HFdiag)

              HFtransfo(si+1:si+N,si+1:si+N) = sphamil(si+1:si+N, si+1:si+N)

              lwork = -1; allocate(work(1))
              call DSYEV( 'V', 'U', N, HFtransfo(si+1:si+N,si+1:si+N), N, &
              &                       spenergies(si+1:si+N),work,lwork,ifail)
              lwork = int(work(1)); deallocate(work) ; allocate(work(lwork))
              call DSYEV( 'V', 'U', N, HFtransfo(si+1:si+N,si+1:si+N), N, &
              &                       spenergies(si+1:si+N),work,lwork,ifail)
              deallocate(work)

              call stop_timer(T_HFdiag)
          endif

          si = si + N
        enddo

        call stop_timer(T_evolution)

    end subroutine Evolve_momentum

    subroutine Evolve_spectrum(F, iteration)
        !-----------------------------------------------------------------------
        ! Heavy-ball evolution of the spwfs for scfscheme = 'SPECTRUM' (frozen-potential
        ! spectrum runs): diagonalize a time-independent single-particle
        ! hamiltonian with locking, sacrificial spwfs and a growing spwf set.
        !
        ! Same update scheme as Evolve_momentum - psi^(i+1) => psi^(i)
        ! - dt/hbar * g^(i) + mu * deltapsi, with g^(i) = h |psi^(i)>
        ! - eps^i |psi^(i)> for diagsphamil = .true. - but the locking ladder,
        ! stagnation fallback and the ITS_SACRIFICIAL exemptions only make
        ! sense for time-independent h, so they live here rather than in the
        ! mean-field routine.
        !
        ! Output, as for Evolve_momentum: spenergies, dispersions, sphamil,
        ! hftransfo (HF basis per block via block diagonalisation when
        ! diagsphamil = .false.), gradientnorm and the occupation-weighted
        ! dispersion d2h.
        !-----------------------------------------------------------------------
        ! Input:
        !  F        : potentials determining the single-particle hamiltonian
        !  iteration: iteration count
        !-----------------------------------------------------------------------

        use wavefunctions

        ! Explicit declaration of linear algebra routines
        external :: DSYEV
        
        type(PotentialVector), intent(in) :: F
        integer, intent(in)               :: iteration
        integer, allocatable              :: indices(:)
        integer               :: wave, iso, B, si, N, wave2, lwork, ifail

        integer               :: current_batch, cutoff_batch
        integer               :: wg, wg2, der_index
        logical               :: on_the_fly, all_lower_converged
#if(USE_MPI>0)
        integer               :: mpi_err
#endif
        real(KIND=dp), allocatable :: work(:)
        real(KIND=dp)              :: hpsi(nx*ny*nz,4) 
        real(KIND=dp)              :: hdefl
        real(KIND=dp)              :: dt_i(nwt), mu_i(nwt)
        logical                    :: fresh_momentum

        call start_timer(T_evolution)
        fresh_momentum = .not.allocated(Momentum_Updates)

        if(.not.allocated(Momentum_Updates)) then
          ! we only store the history for the LOCALLY stored wavefunctions
          allocate(Momentum_Updates(nx*ny*nz,4,nwt_local))
          Momentum_Updates = 0.0_dp
        endif

        if(.not.allocated(sphamil)) then 
          allocate(sphamil(nwt,nwt)) ; sphamil = 0.0d0
        endif

        ! Locked spwfs become active again unless they are sacrificial
        where(iteration_status == ITS_LOCKED) iteration_status = ITS_ACTIVE
        ! Check what spwfs we can lock
        call start_timer(T_lock_ladder)
        if(locking_treshold > 0) then
          if(allocated(stagnation_counter)) then
             if(size(stagnation_counter) < nwt)                                  &
     &                     deallocate(stagnation_counter, best_dispersion)
          endif
          if(.not.allocated(stagnation_counter)) then
             allocate(stagnation_counter(nwt), best_dispersion(nwt))
             stagnation_counter = 0       ; best_dispersion = huge(1.0_dp)
          endif
          si = 0
          do B=1,8
             N = HFBlocks(B)
             if(N.eq.0) cycle
             indices = OrderSpwfsSym(B)
             ! A spwf is lockable if converged, or if its dispersion has
             ! stopped improving (new best) for stagnation_iter iterations.
             do wave=1,N
                if(stagnation_iter > 0                                       &
     &               .and. dispersions(indices(wave)) < 0.9_dp               &
     &                                       * best_dispersion(indices(wave))) then
                   best_dispersion(indices(wave)) = dispersions(indices(wave))
                   stagnation_counter(indices(wave))  = 0
                elseif(stagnation_iter > 0) then
                   stagnation_counter(indices(wave))                          &
     &                  = stagnation_counter(indices(wave)) + 1
                endif
                if(stagnation_iter > 0 .and.                                  &
     &               stagnation_counter(indices(wave)) == stagnation_iter) then
                   print '(a,i6,a,es12.4,a,f9.3)', ' Stagnation: locking spwf ',  &
     &                  indices(wave), ' at dispersion',                        &
     &                  dispersions(indices(wave)), ', spenergy',             &
     &                  spenergies(indices(wave))
                endif
             enddo
             do wave=1,N
                all_lower_converged = .true.
                do wave2=1,wave
                  if(.not. ( dispersions(indices(wave2)) <= locking_treshold   &
     &                 .or. (stagnation_iter > 0 .and.                        &
     &                 stagnation_counter(indices(wave2)) >= stagnation_iter)  &
     &                 ) ) then
                     all_lower_converged = .false.
                  endif
                enddo
                if(all_lower_converged .and.                          &
                     &    iteration_status(indices(wave)) /= ITS_SACRIFICIAL) then
                   iteration_status(indices(wave)) = ITS_LOCKED
                endif
             enddo
             !print ('(1a10, 99es10.2)'), 'dispersions = ', dispersions(si+1:si+N)
             !print ('(1a10, 99es10.2)'), 'spenergies  = ', spenergies(si+1:si+N)
             si = si + N
          enddo
        else
           where(iteration_status == ITS_LOCKED) iteration_status = ITS_ACTIVE
        endif
        call stop_timer(T_lock_ladder)

        if(EstimateParams) then
          ! With frozen potentials the spectral bound only changes at a
          ! growth; add_spwfs deallocated Momentum_Updates, so an
          ! unallocated array marks the first call after (re)start/growth.
          ! In between, only the per-state parameters are refreshed.
          if(fresh_momentum) call IterativeEstimation(F,iteration)
          if(iteration .eq. 1) then
             ! Same caution as the global estimator: wild starting point.
             dt_i = dt       ; mu_i = momentum
          else
             call spectrum_dt_mu(dt_i, mu_i)
          endif
        else
          dt_i = dt       ; mu_i = momentum
        endif

        if(allocated(dt_states)) then
           if(size(dt_states) < nwt) deallocate(dt_states, mu_states)
        endif
        if(.not.allocated(dt_states)) then
           allocate(dt_states(nwt), mu_states(nwt))
        endif
        dt_states = dt_i      ; mu_states = mu_i

        si           = 0
        gradientnorm = 0.0_dp
        d2h          = 0.0_dp

        call start_timer(T_ev_book)
        ! Zero everything about the evolving spwfs
        do wave=1,nwt
           if(iteration_status(wave) == ITS_LOCKED) cycle
           hftransfo(wave,:) = 0.0d0
           hftransfo(:,wave) = 0.0d0
           spenergies(wave)  = 0.0d0
           dispersions(wave) = 0.0d0
           sphamil(wave,:)   = 0.0d0
           sphamil(:,wave)   = 0.0d0
        enddo
        call stop_timer(T_ev_book)

        do B=1,8                       !<---- this loops over local spwf indices
          N = HFblocks(B) ; if(N.eq.0) cycle
          iso = -1
          if(B.gt.4) iso = +1
          call start_timer(T_sph_pairs)
          do wave=si+1,si+N     ! = local index of the spwf
            wg = spwf_map(wave) ! = global index of the spwf

            if(iteration_status(wave) == ITS_LOCKED) then
              ! Don't evolve if locked, but do track contribution to weighted dispersion
              select case(pairingtype)
              case(0,1)
                d2h          = d2h + rho_can(wg)*dispersions(wg)
              case(2)
                d2h          = d2h + rho_pairing(wg,wg)*dispersions(wg)
              end select
              cycle ! go to the next spwf
            endif

            if(store_derivatives) then
              ! We have the derivatives precalculated
              der_index = wave
              on_the_fly = .false.
            else
              ! We do not have the derivatives precalculated
              der_index  = 1
              on_the_fly = .true.
            endif
            !-------------------------------------------------------------------
            ! Calculate the action of the single-particle hamiltonian.
            hpsi = apply_sphamil(  hfpsi(:,:,wave)       ,                          &
            &                     hfdpsi(:,:,:,der_index),                          &
            &                    hfddpsi(:,:,:,der_index),                          &
$N3         &                   hfdddpsi(:,:,:,der_index),                          &
            &                      sx(:,wave), sy(:,wave), sz(:,wave),iso,on_the_fly,F)


            ! 27/10/'26 : this is no longer hidden behind a condition
            !
            !       spenergies  : <psi|h  | psi>
            !       dispersions : <psi|h h| psi> - spenergies**2
            !
            ! Note: if diagsphamil == .false., then spenergies
            !       will get overwritten below by the diagonalisation of h
            spenergies(wg)  = sum(hfpsi(:,:,wave) * hpsi(:,:)) * dv
            dispersions(wg) = sum(hpsi(:,:)**2)*dv - spenergies(wg)**2

            ! Deflated dispersion for the locking criterion: the components
            ! of the residual along the locked spwfs of this block lie
            ! outside the set the iteration can reach. Counting them leaves
            ! fully-deflated spwfs frozen at a heavy-ball fixed point.
            if(locking_treshold > 0) then
               do wave2=si+1,si+N
                  if(iteration_status(wave2) /= ITS_LOCKED) cycle
                  hdefl = sum(hfpsi(:,:,wave2)*hpsi(:,:))*dv
                  dispersions(wg) = dispersions(wg) - hdefl*hdefl
               enddo
            endif

            ! d2h can be calculated as a convergence measure in this case
            select case(pairingtype)
            case(0,1)
               d2h          = d2h + rho_can(wg)*dispersions(wg)
            case(2)
               d2h          = d2h + rho_pairing(wg,wg)*dispersions(wg)
            end select

#if(PASTA == 0)
            !-------------------------------------------------------------------
            ! We construct the matrix elements of the single-particle 
            ! hamiltonian in the basis of s.p. wavefunctions in memory.
#if(USE_MPI>0)
            call stp('Evolve_spectrum is not yet ready for MPI calculations.')
#else
            do wave2=wave,si+N           ! local index
                wg2 = spwf_map(wave2)    ! global index
                sphamil(wg2,wg)  = sum(hfpsi(:,:,wave2) * hpsi(:,:))* dv
                sphamil(wg ,wg2) = sphamil(wg2,wg)
            enddo
#endif
#else 
            !-------------------------------------------------------------------
            ! ... but this is very costly when nwt is large, i.e. when doing 
            ! pasta  calculations, so we do something simple instead.
            !-------------------------------------------------------------------
            sphamil(wg,wg) = spenergies(wg)
#endif
            !-------------------------------------------------------------------
            if(diagsphamil) then
              ! We are diagonalising the s.p. hamiltonian completely, i.e.
              ! also in the space spanned by the s.p. wavefunctions in memory
              ! We simply move in the direction of h|psi\rangle
              hpsi =   hpsi - spenergies(wg) * hfpsi(:,:,wave)
            else
              ! We do not diagonalise the s.p. hamiltonian, we only try to 
              ! construct the subspace spanned by its lowest eigenstates. 
              ! Hence, our update should only take us into "new" directions.
              ! So, we orthogonalise the update direction to all spwfs in
              ! storage.
              call start_timer(T_Hortho)
              do wave2=si+1,si+N          ! local index
                wg2 = spwf_map(wave2)     ! global index
                hpsi = hpsi - sphamil(wg,wg2)*hfpsi(:,:,wave2)
              enddo
              call stop_timer(T_Hortho)
              ! The norm of the gradient can always be calculated as a 
              ! convergence measure.
              gradientnorm = gradientnorm + sum(hpsi**2)*dv
            endif

            !-------------------------------------------------------------------
            ! Add some history and 'momentum' to the update. 
            momentum_updates(:,:,wave) = &
            &               mu_i(wg)*momentum_updates(:,:,wave) - dt_i(wg)/hbar * hpsi
          enddo
          call stop_timer(T_sph_pairs)

            call start_timer(T_mom_apply)
          do wave=si+1, si+N
            !-------------------------------------------------------------------
            ! Update the wavefunctions. Locked spwfs skip the gradient step
            ! above; their momentum_updates entry is stale and must not be
            ! applied either, or locked spwfs drift away from norm one.
            if(iteration_status(wave) == ITS_LOCKED) cycle
            hfpsi(:,:,wave) = hfpsi(:,:,wave) + momentum_updates(:,:,wave)
          enddo
        call stop_timer(T_mom_apply)
          si = si + N
        enddo                     !<---- end of the loop over local spwf indices

        !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Bookkeeping for convergence criteria
        gradientnorm = sqrt(gradientnorm) 
        d2h          = d2h/(neutrons+protons)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Orthonormalize the new spwf basis.
        call orthonormalize
#if(USE_MPI > 0)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! Collecting all arrays on all MPI ranks. The ALLREDUCE calls are valid, 
        ! since we zeroed the initial arrays at the top of this routine.
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! nwt-scalars
        call MPI_ALLREDUCE(MPI_IN_PLACE,d2h         , 1, MPI_REAL8, MPI_SUM, &
        &                                                MPI_COMM_WORLD,mpi_err)
        call MPI_ALLREDUCE(MPI_IN_PLACE,gradientnorm, 1, MPI_REAL8, MPI_SUM, &
        &                                                MPI_COMM_WORLD,mpi_err)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! nwt-vectors
        call MPI_ALLREDUCE(MPI_IN_PLACE,dispersions , nwt, MPI_REAL8,          &
        &                                       MPI_SUM, MPI_COMM_WORLD,mpi_err)
        if(diagsphamil) then
          call MPI_ALLREDUCE(MPI_IN_PLACE,spenergies,                          &
          &                  nwt, MPI_REAL8,MPI_SUM, MPI_COMM_WORLD,mpi_err)
        endif
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
        ! nwt-Matrices
        ! Note, this can be done block-wise in order to save on communication
        !       it CANNOT be included in the previous loop since it relies on 
        !       global indices
        call MPI_ALLREDUCE(MPI_IN_PLACE,sphamil , nwt**2, MPI_REAL8,       &
        &                                       MPI_SUM, MPI_COMM_WORLD,mpi_err)
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
#endif

        !-----------------------------------------------------------------------
        ! Treatment of the HF transformation
        ! Note: this has been separated from the previous loop since it really
        !       needs to consider the entire sphamiltonian in a given subblock.
        !       Hence a new loop over symmetry blocks.
        !-----------------------------------------------------------------------
        si = 0
        do B=1,8                      !<---- this loops over global spwf indices
          N = HFblocks_global(B) ; if(N.eq.0) cycle
          iso = -1
          if(B.gt.4) iso = +1
          if(diagsphamil) then
              ! The HF-transfo we use is trivial, i.e. the s.p. wavefunctions
              ! in memory constitute the HF basis.
              do wave=1,N
                  hftransfo(si+wave,si+wave) = 1.0d0
              enddo
          else
              ! The s.p. wavefunctions in memory do not constitute the HF-basis.
              ! We diagonalise the single-particle hamiltonian (*) to 
              ! obtain the unitary transformation into that basis.
              !
              ! (*) Actually, the single-particle hamiltonian BEFORE the 
              !     heavy-ball evolution.
              call start_timer(T_HFdiag)

              HFtransfo(si+1:si+N,si+1:si+N) = sphamil(si+1:si+N, si+1:si+N)

              lwork = -1; allocate(work(1))
              call DSYEV( 'V', 'U', N, HFtransfo(si+1:si+N,si+1:si+N), N, &
              &                       spenergies(si+1:si+N),work,lwork,ifail)
              lwork = int(work(1)); deallocate(work) ; allocate(work(lwork))
              call DSYEV( 'V', 'U', N, HFtransfo(si+1:si+N,si+1:si+N), N, &
              &                       spenergies(si+1:si+N),work,lwork,ifail)
              deallocate(work)

              call stop_timer(T_HFdiag)
          endif

          si = si + N
        enddo

        call stop_timer(T_evolution)

    end subroutine Evolve_spectrum

    subroutine spectrum_dt_mu(dt_i, mu_i)
        !-----------------------------------------------------------------------
        ! Per-spwf heavy-ball parameters for spectrum runs: with a frozen
        ! hamiltonian, every spwf knows its current Ritz energy, and the
        ! global formulas of IterativeEstimation apply state by state:
        ! the contamination band of a single spwf lies between its own
        ! energy and the spectral maximum of h, while the slowest mode it
        ! must resolve is the separation to the nearest other Ritz energy
        ! of the same symmetry block. All safeguards are those of the
        ! global estimator.
        !-----------------------------------------------------------------------
        ! Output: dt_i, mu_i - (nwt) per-spwf step size and momentum factor
        !-----------------------------------------------------------------------
        real(KIND=dp), intent(out) :: dt_i(nwt), mu_i(nwt)
        integer                    :: B, N, si, i, j, it
        real(KIND=dp)              :: emax_i, relE_i, kappa

        dt_i = dt       ; mu_i = momentum
        si = 0
        do B=1,8
          N = HFBlocks(B) ; if(N.eq.0) cycle
          it = (B+3)/4                       ! isospin of the block
          do i=si+1,si+N
             if(iteration_status(i) == ITS_LOCKED) cycle
             emax_i = estimated_max_spe(it) - spenergies(i)
             relE_i = huge(1.0_dp)
             do j=si+1,si+N
                if(j.eq.i) cycle
                relE_i = min(relE_i, abs(spenergies(j) - spenergies(i)))
             enddo
             if(relE_i < 0.20_dp) relE_i = 0.20_dp
             if(emax_i < relE_i) emax_i = relE_i
             if(estimated_max_spe(it) - spenergies(i) < relE_i) then
                ! Spwf above (or at) the estimated spectral maximum: fresh
                ! random states saturate the floors, kappa = 1 and a
                ! step size orders of magnitude beyond stable. Use the
                ! proven global parameters instead.
                dt_i(i) = dt
                mu_i(i) = momentum
             else
                kappa = relE_i/emax_i
                dt_i(i) = 4.0_dp/(emax_i+relE_i+2.0_dp*sqrt(emax_i*relE_i)) &
     &                   * hbar * stepsize_safety
                mu_i(i) = ((sqrt(kappa)-1.0_dp)/(sqrt(kappa)+1.0_dp))**2
             endif
          enddo
          si = si + N
        enddo

    end subroutine spectrum_dt_mu

    
    subroutine Evolve_momentum_sane(F, iteration)
      !-------------------------------------------------------------------------
      ! Evolution of the single-particle wavefunctions in memory with 
      ! MODIFIED heavy-ball evolution.
      !
      ! Step 0: If asked for, estimate the evolution parameters dt and mu.
      ! Step 1: construct the updates of all spwfs
      !           d|psi>^(i)  = -dt/hbar * h |psi>^(i) + mu d |\psi>^(i-1)
      ! Step 2: apply the updates
      !            |phi>^(i+1)= |psi>^(i) + d|psi>^(i)  
      ! Step 3: orthonormalise, move from the |phi>^(i+1) -> |psi>^(i+1)
      !
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      !
      ! As side-effects, the code calculates 
      !
      !   (a) dispersions: 
      !       norm of the residual of each spwf, i.e. the square of the norm
      !       of the following vector
      !         h | psi >^(i+1) - | psi >^(i+1) < psi^(i+1) | h | psi^(i+1) >
      !   (b) d2H: 
      !       occupation-weighted sum of the norm of the residuals.
      !
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Other notes:
      !   
      !  1. This evolution routine is not yet compatible with the HFB gradient
      !     solver; one would need orthonormalisation of the updates w.r.t. 
      !     to the original spwfs (which is costly for pasta calculations).
      !
      !-------------------------------------------------------------------------

      use wavefunctions

      type(PotentialVector), intent(in) :: F
      integer, intent(in)        :: iteration
      integer                    :: si, m, B, N, iso, wave, inner_iter
      real(KIND=dp), allocatable :: hpsi(:,:,:)
      logical                    :: on_the_fly = .false.
#if(USE_MPI > 0)
      integer                    :: mpi_err
#endif

      call start_timer(T_evolution)

      if(.not.allocated(Momentum_Updates)) then
          ! we only store the history for the LOCALLY stored wavefunctions
          allocate(Momentum_Updates(nx*ny*nz,4,nwt_local))
          Momentum_Updates = 0.0_dp
      endif

      d2h         = 0.0d0
      dispersions = 0.0d0
      if(EstimateParams) call IterativeEstimation(F, iteration)

      do inner_iter=1, max_inner_iter
        !-------------------------------------------------------------------------
        ! Step 1: construct all updates
        si = 0
        do B=1,8
          N = HFBlocks(B) ; if(N.eq.0) cycle
          iso = -1        ; if(B.gt.4) iso = +1
          allocate(hpsi(mv,4,N))
          wave = spwf_map(si+1)-1 !  global index = wave +1 , local_index = si+1
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! Obtain the action of the s.p.h. on the spwfs using precomputed derivatives
          if(inner_iter .eq. 1) then
            on_the_fly = .false.
          else
            on_the_fly = .true.
          endif
          if(store_derivatives) then
            call apply_sphamil_block(N,HFpsi(:,:,si+1:si+N),hpsi,&
            &                          sx(:,si+1),sy(:,si+1),sz(:,si+1),iso, &
            &                          HFdpsi(:,:,:,si+1:si+N),              &
            &                          HFddpsi(:,:,:,si+1:si+N),on_the_fly, F)
          else
            call apply_sphamil_block_no_derivative_storage                   &
            &                         (N,HFpsi(:,:,si+1:si+N),hpsi,&
            &                          sx(:,si+1),sy(:,si+1),sz(:,si+1),iso, &
            &                          HFdpsi(:,:,:,1), HFddpsi(:,:,:,1), F)
          endif
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! Construct the residual
          do m=1,N
            ! TODO: replace by BLAS call
            hpsi(:,:,m)=hpsi(:,:,m) - sum(hpsi(:,:,m)*HFpsi(:,:,si+m))*dv*HFPsi(:,:,si+m)
            dispersions(wave+m) =sum(hpsi(:,:,m)**2)*dv
            select case(pairingtype)
            case(0,1)
                d2h          = d2h + rho_can(si+m)*dispersions(si+m)
            case(2)
                d2h          = d2h + rho_pairing(si+m,si+m)*dispersions(si+m)
            end select
          enddo
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! Add some history and 'momentum' to the update.
          momentum_updates(:,:,si+1:si+N) = &
          &     - dt/hbar * hpsi      +  momentum*momentum_updates(:,:,si+1:si+N)
          deallocate(hpsi)
          si = si + N
        enddo
        d2h          = d2h/(neutrons+protons)
        !-------------------------------------------------------------------------
        ! Step 2: perform the update
        HFPSI = HFPSI + momentum_updates
      enddo
      !-------------------------------------------------------------------------
      ! Step 3: orthonormalize
    ! ... but first transfer to 2D layout when MPI is active
#if(USE_MPI > 0)
      call transfer_1D_to_2D(HFPsi, HFPsi_2D)
#endif
      call orthonormalize
#if(USE_MPI > 0)
      call transfer_2D_to_1D(HFPsi_2D, HFPsi)
#endif
      !-------------------------------------------------------------------------
#if(USE_MPI > 0)
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! Collecting all arrays on all MPI ranks. The ALLREDUCE calls are valid, 
      ! since we zeroed the initial arrays at the top of this routine.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! nwt-scalars
      call MPI_ALLREDUCE(MPI_IN_PLACE,d2h         , 1, MPI_REAL8, MPI_SUM, &
      &                                                MPI_COMM_WORLD,mpi_err)
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! nwt-vectors
      call MPI_ALLREDUCE(MPI_IN_PLACE,dispersions , nwt, MPI_REAL8,          &
      &                                       MPI_SUM, MPI_COMM_WORLD,mpi_err)
#endif

      call stop_timer(T_evolution)
    end subroutine Evolve_momentum_sane 

    subroutine Evolve_lobpcg(F, iteration)
        !-----------------------------------------------------------------------
        ! Mean-field SCF step by fixed-block LOBPCG (prototype): at every
        ! iteration the mesh hamiltonian of the current potentials is
        ! diagonalized per symmetry block, warm-started from the spwfs in
        ! memory. The wavefunctions enter the next iteration as the exact
        ! lowest eigenstates of h, so the spwf evolution is exact and the
        ! SCF iteration reduces to the potential self-consistency alone;
        ! the heavy-ball step-size machinery is unused.
        !
        ! Same driver pattern as spectrum_lobpcg_blocks: h acts through
        ! apply_sphamil with the block's reflection signs, derivatives on
        ! the fly, kinetic shift-Laplacian preconditioner. States below the
        ! Fermi surface carry the strict residual criterion
        ! lobpcg_residual_criterion, whose occupation-weighted residual
        ! squares form the dispersions and d2h/gradientnorm the convergence
        ! test judges; unoccupied states are judged loosely, and the
        ! occupied/tail mask is re-derived from the converged Ritz values
        ! and re-solved warm until stable. With lobpcg_inner_iter > 0 every
        ! solve is truncated at that many LOBPCG iterations instead of
        ! running to its criteria - a fixed amount of spwf work per SCF
        ! iteration, with the warm start carrying the progress over.
        !
        ! Side effects as for the other evolution routines: hfpsi,
        ! spenergies and dispersions are overwritten (spenergies ascending
        ! within every block), gradientnorm and d2h set (Evolve_momentum's
        ! normalization of d2h).
        !
        ! Prototype: serial only; the spwf evolution ignores the pairing
        ! field, so HF/BCS runs only.
        !-----------------------------------------------------------------------
        use geninfo,   only : mv, dv, neutrons, protons, stp
        use wavefunctions, only : nwt
        use pairing,   only : rho_can, rho_pairing, PairingType, FermiEnergy
        use parameterization, only : COM1Body, nucleonmass, hbm
        use derivatives, only : Derive_inv_lap

        type(PotentialVector), intent(in) :: F
        integer, intent(in)               :: iteration

        integer               :: b, si, i1, wg, iso, it, n, k, j, nround
        type(PotentialVector) :: Fcombined
        real(dp), allocatable :: dpr(:,:,:), ddpr(:,:,:)
$N3   real(dp), allocatable :: dddpr(:,:,:)
        real(dp), allocatable :: x(:,:,:), thetas(:), resids(:), shift(:)
        real(dp), allocatable :: tolerances(:)
        logical, allocatable  :: strict(:)
        logical, allocatable  :: use_cache(:)
        real(dp), allocatable :: cached_theta(:), cached_residual(:)
        logical               :: block_converged, cache_ok
        real(dp)              :: reducedmass, a_kin, butler_t, butler_f

        real(dp), parameter :: precond_shift_floor = 2.0_dp ! MeV
        ! Residual criterion for the unoccupied states: they carry no
        ! physics (the density and the energy see occupied states only),
        ! so they are judged loosely like the spectrum driver's
        ! overallocated tail; the reclassification below re-solves any
        ! that turns out to belong to the occupied set.

#if(USE_MPI > 0)
        call stp('Evolve_lobpcg is not ready for MPI calculations.',        &
             &   'Evolve_lobpcg')
#endif
        if(lobpcg_tail_cache .and. lobpcg_inner_iter > 0)                   &
             &   call stp('lobpcg_tail_cache is incompatible with the '     &
             &            //'fixed-iteration mode.', 'Evolve_lobpcg')
        if(PairingType == 2)                                                &
             &   call stp('LOBPCG evolution is not implemented for HFB.',   &
             &               'Evolve_lobpcg')

        call start_timer(T_evolution)

        ! All blocks see the same potentials: combine once, then apply.
        Fcombined = F
        call combine_potentials(Fcombined)

        allocate(dpr(mv,3,4), ddpr(mv,6,4))
$N3   allocate(dddpr(mv,10,4))

        ! Tail-cache memory: which states the last CONVERGED solve left in
        ! the tail tier. The first call runs honestly (no cache yet).
        if(lobpcg_tail_cache) then
           if(.not. allocated(tail_cache_mask)) then
              allocate(tail_cache_mask(nwt), tail_cache_age(nwt))
              tail_cache_mask = .false.
              tail_cache_age  = 0
           endif
           cache_ok = tail_cache_ready
        endif

        si           = 0
        gradientnorm = 0.0_dp
        d2h          = 0.0_dp
        do b=1,8
           n = HFBlocks(b) ; if(n == 0) cycle
           iso = -1
           if(b > 4) iso = +1
           i1 = si + 1
           si = si + n

           allocate(x(mv,4,n), thetas(n), resids(n), shift(n))
           x = hfpsi(:,:,i1:si)

           ! Kinetic preconditioner: M^{-1} = (b_k + a D)^{-1} per state,
           ! a = -hbm*reducedmass the frozen mesh kinetic coefficient,
           ! b_k = |theta_k| of the current spectrum (floored), the shift
           ! making the operator positive definite on the mesh. Same
           ! reduced mass as apply_sphamil.
           it = (iso+3)/2
           Reducedmass = 1.0_dp
#if(PASTA == 0)
           select case(COM1Body)
           case(2)
              Reducedmass = (1.0_dp-nucleonmass(it)/                         &
              &             (neutrons*nucleonmass(1)+protons*nucleonmass(2)))
           case(3)
              Butler_t = (1.5d0 * (neutrons + protons))**(1.d0/3.d0)
              Butler_f = 2.d0/(Butler_t + 1.d0/(3*Butler_t))
              Reducedmass = (1.0_dp-nucleonmass(it) * Butler_f/              &
              &             (neutrons*nucleonmass(1)+protons*nucleonmass(2)))
           end select
#endif
           a_kin = -hbm(it) * Reducedmass
           do wg=i1,si
              shift(wg-i1+1) = max(abs(spenergies(spwf_map(wg))),            &
              &                    precond_shift_floor)
           enddo

           ! Per-state residual criterion: strict for the occupied states
           ! (they carry the density, the energy and the convergence
           ! criteria), loose for the unoccupied ones - the box-continuum
           ! states there converge slowly against the excluded higher
           ! states and contribute nothing to the physics. The mask is
           ! predicted from the input spenergies and re-derived from the
           ! converged Ritz values, re-solving warm until stable, as in
           ! the spectrum driver.
           allocate(tolerances(n), strict(n))
           strict = spenergies(spwf_map(i1:si)) < FermiEnergy(it)
           if(lobpcg_tail_cache) then
              ! Single solve with on-the-fly classification: the tier of
              ! every honestly-solved state is re-derived inside the solve
              ! from the thetas each iteration computes anyway; converged
              ! tail states farther than lobpcg_cache_margin above the
              ! Fermi energy skip the pre-pass h application entirely.
              tolerances = merge(lobpcg_residual_criterion,                   &
              &                  lobpcg_tail_criterion, strict)
              allocate(use_cache(n), cached_theta(n), cached_residual(n))
              use_cache = .false.
              if(cache_ok) then
                 do wg=i1,si
                    k = spwf_map(wg) ; j = wg - i1 + 1
                    ! Age expiry: a state sitting out is honestly re-solved
                    ! at least every 3rd SCF iteration, bounding how far
                    ! its cached theta may have rotted while the
                    ! potentials move.
                    use_cache(j) = tail_cache_mask(k) .and.                   &
                    &   (tail_cache_age(k) <= 2) .and.                         &
                    &   (spenergies(k) > FermiEnergy(it) + lobpcg_cache_margin)
                    cached_theta(j) = spenergies(k)
                    cached_residual(j) = sqrt(max(dispersions(k), 0.0_dp))
                 enddo
              endif
              if(lobpcg_precondition) then
                 call lobpcg_solve(lobpcg_apply_h, mv, n, dv, x,             &
                      &            tolerances(1), thetas, resids,            &
                      &            apply_m = lobpcg_apply_m,                 &
                      &            tolerances = tolerances,                  &
                      &            lock_fraction = lobpcg_lock_fraction,     &
                      &            converged = block_converged,              &
                      &            fermi_energy = FermiEnergy(it),           &
                      &            promote_margin = 0.0_dp,     &
                      &            use_cache = use_cache,                    &
                      &            cached_theta = cached_theta,              &
                      &            cached_residual = cached_residual)
              else
                 call lobpcg_solve(lobpcg_apply_h, mv, n, dv, x,             &
                      &            tolerances(1), thetas, resids,            &
                      &            tolerances = tolerances,                  &
                      &            lock_fraction = lobpcg_lock_fraction,     &
                      &            converged = block_converged,              &
                      &            fermi_energy = FermiEnergy(it),           &
                      &            promote_margin = 0.0_dp,     &
                      &            use_cache = use_cache,                    &
                      &            cached_theta = cached_theta,              &
                      &            cached_residual = cached_residual)
              endif
              do wg=i1,si
                 k = spwf_map(wg) ; j = wg - i1 + 1
                 tail_cache_mask(k) = thetas(j) >= FermiEnergy(it)
                 tail_cache_age(k)  = merge(tail_cache_age(k) + 1, 0,         &
                      &                     use_cache(j))
              enddo
              if(.not. block_converged) cache_ok = .false.
              deallocate(use_cache, cached_theta, cached_residual)
           else
           do nround=1,2
              tolerances = merge(lobpcg_residual_criterion,                   &
              &                  lobpcg_tail_criterion, strict)
              if(lobpcg_inner_iter > 0) then
                 if(lobpcg_precondition) then
                    call lobpcg_solve(lobpcg_apply_h, mv, n, dv, x,          &
                         &            tolerances(1), thetas, resids,         &
                         &            apply_m = lobpcg_apply_m,              &
                         &            tolerances = tolerances,               &
                         &            itmax = lobpcg_inner_iter,             &
                         &            lock_fraction = lobpcg_lock_fraction,  &
                         &            converged = block_converged)
                 else
                    call lobpcg_solve(lobpcg_apply_h, mv, n, dv, x,          &
                         &            tolerances(1), thetas, resids,         &
                         &            tolerances = tolerances,               &
                         &            itmax = lobpcg_inner_iter,             &
                         &            lock_fraction = lobpcg_lock_fraction,  &
                         &            converged = block_converged)
                 endif
              else
                 if(lobpcg_precondition) then
                    call lobpcg_solve(lobpcg_apply_h, mv, n, dv, x,          &
                         &            tolerances(1), thetas, resids,         &
                         &            apply_m = lobpcg_apply_m,              &
                         &            tolerances = tolerances,               &
                         &            lock_fraction = lobpcg_lock_fraction)
                 else
                    call lobpcg_solve(lobpcg_apply_h, mv, n, dv, x,          &
                         &            tolerances(1), thetas, resids,         &
                         &            tolerances = tolerances,               &
                         &            lock_fraction = lobpcg_lock_fraction)
                 endif
              endif
              if(all(strict .eqv. (thetas < FermiEnergy(it))))                 &
              &   exit
              if(nround == 2) then
                 print '(a)', ' LOBPCG: occupied/tail classification '//       &
              &        'unstable after 2 rounds; accepting the last solve.'
                 exit
              endif
              strict = thetas < FermiEnergy(it)
           enddo
           endif

           hfpsi(:,:,i1:si) = x
           do wg=i1,si
              k = spwf_map(wg)
              spenergies(k)  = thetas(wg - i1 + 1)
              dispersions(k) = resids(wg - i1 + 1)**2
              select case(pairingtype)
              case(0,1)
                 d2h          = d2h + rho_can(k)*dispersions(k)
                 gradientnorm = gradientnorm + rho_can(k)*dispersions(k)
              case(2)
                 d2h          = d2h + rho_pairing(k,k)*dispersions(k)
                 gradientnorm = gradientnorm + rho_pairing(k,k)*dispersions(k)
              end select
           enddo
           deallocate(x, thetas, resids, shift, tolerances, strict)
        enddo

        gradientnorm = sqrt(gradientnorm)/(neutrons + protons)
        d2h          = d2h/(neutrons + protons)
        if(lobpcg_tail_cache) tail_cache_ready = cache_ok

        call stop_timer(T_evolution)

      contains

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! h acting on one mesh spinor of the current block, via
      ! apply_sphamil_prec with the block's reflection signs and the once-
      ! combined potentials; derivatives are recalculated on the fly.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      function lobpcg_apply_h(m, xx) result(hxx)
        integer, intent(in)  :: m
        real(dp), intent(in) :: xx(m,4)
        real(dp)             :: hxx(m,4)

        hxx = apply_sphamil_prec(xx, dpr, ddpr,                               &
$N3                             dddpr,                                       &
        &                   sx(:,i1), sy(:,i1), sz(:,i1), iso, .true.,        &
        &                   Fcombined)
      end function lobpcg_apply_h

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! M^{-1} acting on the residual of state k: per spinor component,
      ! p = (b_k + a_kin D)^{-1} r = (1/a_kin)(D + b_k/a_kin)^{-1} r, the
      ! shifted Kronecker inverse Laplacian applied directly - one exact
      ! application where the kinetic shift-Laplacian preconditioner was
      ! previously approximated by a per-component CG solve.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      subroutine lobpcg_apply_m(m, r, k, mr)
        integer, intent(in)  :: m, k
        real(dp), intent(in) :: r(m,4)
        real(dp), intent(out):: mr(m,4)

        real(dp) :: b_k
        integer  :: c

        b_k = shift(k)
        do c=1,4
           call Derive_inv_lap(r(:,c), sx(c,i1), sy(c,i1), sz(c,i1),         &
                &              mr(:,c), shift=b_k/a_kin)
           mr(:,c) = mr(:,c)/a_kin
        enddo

      end subroutine lobpcg_apply_m

    end subroutine Evolve_lobpcg

    subroutine update_sphamil_constraints(sph)
        !-----------------------------------------------------------------------
        ! TODO: document & add cranking constraints
        !
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Input:
        !    sph : current matrix elements of the single-particle hamiltonian.
        ! Output:
        !    sph : updated matrix elements that now account for a change in 
        !          the Lagrange multipliers of the constraints.
        !-----------------------------------------------------------------------
        use moments, only : constraints_sph_elmult
        use wavefunctions

        real(KIND=dp), intent(inout) :: sph(nwt,nwt)
        real(KIND=dp)                :: update(nwt,nwt)
        integer                      :: si, it, m, k, B, N, wave
        real(KIND=dp), allocatable   :: hpsi(:,:,:)
        real(KIND=dp)                :: pot_elmult(mv,2)
#if(USE_MPI > 0)
        integer                    :: mpi_err
#endif
        
        call start_timer(T_update_sph)
        
        ! Obtain the difference in potential due to the multipole moments
        pot_elmult = constraints_sph_elmult(.true.)

        ! Work with this array to make the MPI-implementation easier
        update = 0.0
        
        si = 0
        do B=1,8
            N  = HFBlocks(B) ; if(N.eq.0) cycle
            it = +1          ; if(B.gt.4) it = 2
            wave = spwf_map(si+1) -1 ! global index of the spwf = wave +1 

            allocate(hpsi(mv,4,N))
            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            ! Obtain the action of the new s.p.h. on the spwfs
            !
            !  h'_ij = \epilson \delta_ij + 
            !       <\psi_j | (Constraint_I_I_new - Constraint_I_I_old)| psi_i>
            !
            ! TODO: rewrite with BLAS calls
            do m=1,N
              do k=1,4
                hpsi(:,k,m) = pot_elmult(:,it)*HFPsi(:,k,si+m)
              enddo
            enddo
            ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
            ! Calculate matrix elements by way of a BLAS call
            call DGEMM('t', 'n', N, N, 4*mv, dv, hfpsi(:,:,si+1:si+N), 4*mv, &
            &                                     hpsi(:,:,1:N), 4*mv, 0.0d0,& 
            &                                     update(wave+1:wave+N,wave+1:wave+N),N)
            deallocate(hpsi)
            si = si + N
        enddo

#if(USE_MPI > 0)
      call MPI_ALLREDUCE(MPI_IN_PLACE,update,nwt**2, MPI_REAL8, MPI_SUM, &
      &                                                MPI_COMM_WORLD,mpi_err)
#endif
        ! Perform the update for ALL numbers; this is wasteful since we are
        ! spending quite some effort adding zeros. TODO: update!
        sph = sph + update

        call stop_timer(T_update_sph)

    end subroutine update_sphamil_constraints
!===============================================================================
! Utility routines 
!===============================================================================
    ! TODO: Document why this mess of apply_sphamil_block routines exist!

    subroutine apply_sphamil_block(m, x,hx,sx,sy,sz,iso, dx, ddx, onthefly, F)
      !-------------------------------------------------------------------------
      ! Apply the single-particle hamiltonian as specified by the potentials  
      ! currently in memory to a set of vectors in single-particle space with 
      ! common symmetry properties.
      !
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      !
      ! Input:
      !        m :  number of vectors to compute h|psi> for
      !        x :  a set of vectors in s.p. space, i.e. a matrix of dimension
      !          (nx*ny*nz,4,m)
      !  sx/sy/sz:  the symmetries under plane reflections of the vectors, i.e.
      !             4 integers in each case.
      !       iso:  the isospin of the vectors.
      !
      !        dx: array containing the gradient of x, if precalculated
      !       ddx: array containing the second derivative of x, if precalculated
      !  onthefly: Recalculate derivatives inside apply_sphamil (.true.) or 
      !            take precalculated derivatives (.false.)
      !         F: set of mean-field potentials specifying the sphamil
      ! Output: 
      !      hx : the application of the s.p. hamiltonian to the vectors, a new
      !           matrix of dimension (nx*ny*nz,4,m)
      !       dx: array containing the gradient of x
      !           (not overwritten from input if precalculated)
      !      ddx: array containing the second derivative of x, if precalculated
      !           (not overwritten from input if precalculated)
      !
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Optional TODO: write an additional routine that takes as input the
      ! fully vectorized spwfs, i.e. psi(4*nx*ny*nz,m).
      !-------------------------------------------------------------------------
      integer, intent(in)                  ::  m, sx(4), sy(4), sz(4), iso
      real(KIND=dp), intent(in), target    ::  x(mv,4,m)
      real(KIND=dp), intent(inout)         :: dx(mv,3,4,m), ddx(mv,6,4,m)
      real(KIND=dp), intent(out), target   :: hx(mv,4,m)
      logical, intent(in)                  :: onthefly
      integer                              :: wave
      type(PotentialVector), intent(in)    :: F
      type(PotentialVector)                :: Fwork

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! The potentials are identical for all vectors: combine once.
      Fwork = F
      call combine_potentials(Fwork)
      do wave=1,m
        hx(:,:,wave)=apply_sphamil_prec(x(:,:,wave),dx(:,:,:,wave),           &
        &                          ddx(:,:,:,wave),                          &
        &                          sx,sy,sz,iso,onthefly,Fwork)
      enddo
    end subroutine apply_sphamil_block

    subroutine apply_sphamil_block_no_derivative_storage &
    &                                         (m, x,hx,sx,sy,sz,iso, dx, ddx, F)
      !-------------------------------------------------------------------------
      ! Apply the single-particle hamiltonian as specified by the potentials  
      ! currently in memory to a set of vectors in single-particle space with 
      ! common symmetry properties.
      !
      ! Identical to the previous routine, but does not rely on storage for 
      ! the derivatives having been allocated.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      !
      ! Input:
      !        m :  number of vectors to compute h|psi> for
      !        x :  a set of vectors in s.p. space, i.e. a matrix of dimension
      !          (nx*ny*nz,4,m)
      !  sx/sy/sz:  the symmetries under plane reflections of the vectors, i.e.
      !             4 integers in each case.
      !       iso:  the isospin of the vectors.
      !
      !        dx: array containing the gradient of x, if precalculated
      !       ddx: array containing the second derivative of x, if precalculated
      !         F: set of mean-field potentials specifying the sphamil
      ! Output: 
      !      hx : the application of the s.p. hamiltonian to the vectors, a new
      !           matrix of dimension (nx*ny*nz,4,m)
      !       dx: array containing the gradient of x
      !           (not overwritten from input if precalculated)
      !      ddx: array containing the second derivative of x, if precalculated
      !           (not overwritten from input if precalculated)
      !
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Optional TODO: write an additional routine that takes as input the
      ! fully vectorized spwfs, i.e. psi(4*nx*ny*nz,m).
      !-------------------------------------------------------------------------
      integer, intent(in)                  ::  m, sx(4), sy(4), sz(4), iso
      real(KIND=dp), intent(in), target    ::  x(mv,4,m)
      real(KIND=dp), intent(inout)         :: dx(mv,3,4), ddx(mv,6,4)
      real(KIND=dp), intent(out), target   :: hx(mv,4,m)
      integer                              :: wave
      type(PotentialVector), intent(in)    :: F
      type(PotentialVector)                :: Fwork

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! The potentials are identical for all vectors: combine once.
      Fwork = F
      call combine_potentials(Fwork)
      do wave=1,m
        hx(:,:,wave)=apply_sphamil_prec(x(:,:,wave),dx(:,:,:),ddx(:,:,:), &
        &                          sx,sy,sz,iso,.true.,Fwork)
      enddo
    end subroutine apply_sphamil_block_no_derivative_storage

!    subroutine diag_sph(m,n,x,hx,upd,eigenvalues)
!      !------------------------------------------------------------------------
!      ! 
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      !
!      ! Input:
!      !       m : number of vectors passed in that span the reduced space
!      !       n : number of eigenstates to construct
!      !       x : a set of vectors in s.p. space, 
!      !           i.e. a matrix of dimension (nx*ny*nz,4,m)
!      !      hx : the application of h on the vectors x, 
!      !           i.e. another matrix of dimension (nx*ny*nz,4,m)
!      !      upd: a set of vectors that needs to undergo the same unitary 
!      !           transformation as x      !
!      ! Output: 
!      !           x: the first n columns are the lowest n eigenstates of h 
!      !              in the reduced space
!      !          hx: the first n columns are the application of h on the 
!      !              lowest n eigenvectors.
!      ! eigenvalues: eigenvalues of the s.p. hamiltonian in the reduced space
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! Technical notes:
!      !  This routine accepts spinors on the mesh in the format
!      !      x(4*mv, m)
!      !  while the rest of the code operates
!      !      x(mv, 4,m)
!      !  The reason is to (i) make the Lapack calls more transparent and (ii)
!      !  to aid compiler vectorisation.
!      !------------------------------------------------------------------------
!
!      integer, intent(in)          ::  m, n
!      real(KIND=dp), intent(inout) ::  x(mv*4,m)
!      real(KIND=dp), intent(inout) :: hx(mv*4,m), upd(mv*4,m)
!      real(KIND=dp), intent(out)   :: eigenvalues(n)
!      real(KIND=dp)                :: sph(m,m), temp(4*mv,m), tempe(m)!!
!
!      integer                      :: lwork, info
!      real(KIND=dp), allocatable   :: work(:)
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! Populate the full matrix sph 
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! This BLAS call does not exploit the symmetry of the problem, it 
!      ! explicitly computes all elements of sph even though we know that 
!      !    sph(i,j) = sph(j,i)^*
!      ! TODO: figure out whether this BLAS call outperforms a symmetric 
!      !       implementation with many matrix-vector calls. 
!      !
!      call DGEMM('t', 'n', m, m, 4*mv, dv, x(:,:), 4*mv, &
!      &                                   hx(:,:), 4*mv,0.0d0,sph,m)
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! Diagonalise the sphamiltonian
!      ! 
!      ! First inquire about working memory
!      allocate(work(1))
!      call DSYEV('V','L', m ,sph,m,tempe,work,-1,info)
!      lwork=int(work(1))
!      deallocate(work)
!      allocate(work(lwork))
!      ! ..... and now do the actual work
!      call DSYEV('V','L', m ,sph,m,tempe,work,lwork,info)
!      if(info.ne.0) then
!        print *, info
!        call stp('Issue with diagonalising in eval_sph.')
!      endif
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! Now we construct the n lowest eigenvectors
!      temp = x! temporary copy
!      call DGEMM('n','n',4*mv,n,m, 1.0d0,temp, 4*mv,sph(:,1:n), m, 0.0d0, & 
!      &                                        x(:,1:n), 4*mv)
!      ! ... and aply the same transformation to upd
!      temp = upd ! temporary copy
!      call DGEMM('n','n',4*mv,n,m, 1.0d0,temp, 4*mv,sph(:,1:n), m, 0.0d0, & 
!      &                                        upd(:,1:n), 4*mv)
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! Bookkeeping
!      eigenvalues = tempe(1:n)
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!    end subroutine diag_sph
    
    function calc_sphamil(F, onthefly) result(sph)
        !------------------------------------------------------------------------
        ! Calculate all matrix elements of the single-particle hamiltonian in the 
        ! reduced subspace spanned by the single-particle wavefunctions in memory
        ! using the mean-field potentials currently in memory.
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! 
        ! Input:
        !           F: a set of mean-field potentials
        !   Onthefly : use precalculated derivatives of spwfs to evaluate the 
        !              action of the single-particle hamiltonian (.false.) or 
        !              recalculate derivatives on the fly (.true.)
        !
        ! Output:
        !   sphamil  : nwt x nwt matrix containing all matrix elements of the 
        !              single-particle
        ! 
        ! Side-effects:
        !         -  if onthefly == .true., then the derivatives of wavefunctions
        !            are updated in memory. 
        !
        !------------------------------------------------------------------------
        type(PotentialVector), intent(in) :: F
        type(PotentialVector)             :: Fcombined
        logical, intent(in)        :: onthefly

        real(KIND=dp), allocatable :: sph(:,:)
        integer                    :: si, B, N, iso
        real(KIND=dp), allocatable :: hpsi(:,:,:)
#if(USE_MPI > 0)
        integer                    :: xs, ys
        integer, external          :: NUMROC
        real(KIND=dp), allocatable :: hpsi_2d(:,:)
#else
        integer                    :: active_count, wave, i, j, der_index
        integer                    :: active_indices(maxval(HFBlocks))
        real(KIND=dp), allocatable :: temp_wfs(:,:,:), active_sph(:,:)
#endif

        if(.not. onthefly) then
          if(.not. store_derivatives) then
            call stp('Onthefly needs to be activated if store_derivatives is false.')
          endif
        endif
    
        call start_timer(T_calc_sph)
#if(USE_MPI > 0)
        if(MYROW_2D .ne.-1) then
          xs = NUMROC(MPI_BLOCK_SIZE,BLOCK_FACTOR_ROW,MYROW_2D,0,NROW_2D)
          ys = NUMROC(MPI_BLOCK_SIZE,BLOCK_FACTOR_COL,MYCOL_2D,0,NCOL_2D)
          allocate(sph(xs,ys))
        else
          ! this rank stores no real information on sph, but it should not
          ! be left unallocated
          allocate(sph(1,1)) ; sph = 0.0d0
        endif
#else
        allocate(sph(nwt,nwt))
#endif
        sph = 0.0d0
        ! All spwfs see the same potentials: combine once, then apply.
        Fcombined = F
        call combine_potentials(Fcombined)
        si = 0
        do B=1,8                      !<---- this loops over local spwf indices
#if(USE_MPI == 0)
          N = HFBlocks(B) ; if(N.eq.0) cycle
          iso = -1        ; if(B.gt.4) iso = +1

          ! Set sph to be "diagonal"-like for locked wavefunctions
          do wave = si+1,si+N
            if(iteration_status(wave) == ITS_LOCKED)                 &
     &                                  sph(wave, wave) = spenergies(wave)
          enddo

          active_count = 0
          do i = 1, N
            if (iteration_status(si + i) /= ITS_LOCKED) then
                active_count = active_count + 1
                active_indices(active_count) = i
            endif
          enddo
          if(active_count .eq. 0) then
             si = si + N
             cycle
          endif

          allocate(hpsi(mv,4,active_count))
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
          ! Obtain the action of the s.p.h. on the spwfs in block-wise fashion
          ! Create temporary array with only active wavefunctions
          allocate(temp_wfs(mv,4,active_count))
          do i = 1, active_count
             wave = si + active_indices(i)
             if(store_derivatives) then
                der_index = wave
             else
                der_index = 1
             endif
             temp_wfs(:,:,i) = hfpsi(:,:,wave)
             hpsi(:,:,i) = apply_sphamil_prec(temp_wfs(:,:,i),     &
                  &                      HFdPsi(:,:,:,der_index) , &
                  &                      HFddPsi(:,:,:,der_index), &
                  &                      sx(:,wave),sy(:,wave),sz(:,wave), &
                  &                      iso,.not.store_derivatives,Fcombined)
          enddo
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! Calculate matrix elements by way of a BLAS call
          ! TODO: hide this behind interface to recast the (mv,4) vectors
          !       into (4*mv) ones
          call start_timer(T_calc_sph_me)
          allocate( active_sph(active_count, active_count) )
          call DGEMM('t', 'n', active_count, active_count,&
               &               4*mv, dv,  temp_wfs, 4*mv, &
          &                    hpsi, 4*mv, 0.0d0,&
          &                    active_sph,active_count)
          call stop_timer(T_calc_sph_me)

          ! Build complete sph
          ! -> matrix elements between active spwfs have been calculated
          do i = 1, active_count
            do j = 1, active_count
                sph(si+active_indices(i), si+active_indices(j)) = active_sph(i,j)
            enddo
          enddo
          deallocate(hpsi, temp_wfs, active_sph)
          si = si + N
#else
          if(B .ne. MPI_SYM_BLOCK) cycle
          iso = -1; if(B.gt.4) iso = +1
          N   = nwt_local
          allocate(hpsi(mv,4,N))
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
          ! Obtain the action of the s.p.h. on the spwfs in block-wise fashion
          if(store_derivatives) then
            call apply_sphamil_block(N,HFpsi,hpsi,sx,sy,sz,iso,    &
            &                          HFdpsi,HFddpsi, onthefly, F)
          else
            call apply_sphamil_block_no_derivative_storage(        &
            &                          N,HFpsi,hpsi,sx,sy,sz,iso,  &
            &                          HFdpsi,HFddpsi, F)          
          endif
          N    = MPI_BLOCK_SIZE
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
          ! Calculate matrix elements using the 2D layout
          call transfer_1D_to_2D(hpsi, hpsi_2D)
          if(MYROW_2D .ne. -1) then
            call start_timer(T_calc_sph_me)
            call PDGEMM ('T', 'N', N, N, 4*mv, dv,     &
            &             hpsi_2d , 1, 1, desc_psi_2d, &
            &             HFpsi_2d, 1, 1, desc_psi_2d, &
            &             0.0d0,                       &
            &             sph, 1, 1, desc_mat_2d)
            call stop_timer(T_calc_sph_me)
          endif
          deallocate(hpsi, hpsi_2D)
#endif
      enddo 
      call stop_timer(T_calc_sph)
    end function calc_sphamil
    
    subroutine spectrum_ritz(F)
        !-----------------------------------------------------------------------
        ! Report the joint Rayleigh-Ritz spectrum of all spwfs in memory.
        ! Per symmetry block, apply h to every spwf (locked and active
        ! together), diagonalize the full block matrix and list the Ritz
        ! eigenvalues with their residual norms sqrt(||h u||^2 - theta^2).
        ! The residual is the Krylov-Weinstein bound on the eigenvalue
        ! error; it is honest for the locked spwfs in a way the individual
        ! (deflated-constrained) spenergies are not.
        !-----------------------------------------------------------------------
        ! Input:  F - the (frozen) mean-field potentials
        ! Side-effect: prints one table per isospin, sorted by energy.
        !-----------------------------------------------------------------------
        type(PotentialVector), intent(in) :: F
        real(KIND=dp), allocatable :: wfs(:,:,:), hpsi(:,:,:), hu(:,:,:)
        real(KIND=dp), allocatable :: S(:,:), work(:)
        real(KIND=dp)             :: ritz(nwt), resid(nwt)
        integer                    :: B, N, si, wave, iso, lwork, info
        integer                    :: k, i, j, der_index

        external :: DSYEV

        ritz = 0.0_dp ; resid = 0.0_dp
        si = 0
        do B=1,8
          N = HFBlocks(B) ; if(N.eq.0) cycle
          iso = -1 ; if(B.gt.4) iso = +1
          allocate(wfs(mv,4,N), hpsi(mv,4,N), S(N,N))
          do wave=1,N
             wfs(:,:,wave) = hfpsi(:,:,si+wave)
             if(store_derivatives) then
                der_index = si+wave
             else
                der_index = 1
             endif
             hpsi(:,:,wave) = apply_sphamil(wfs(:,:,wave),                 &
                  &                     HFdPsi(:,:,:,der_index),          &
                  &                    HFddPsi(:,:,:,der_index),          &
$N3         &                   HFdddPsi(:,:,:,der_index),                &
                  &                      sx(:,si+wave), sy(:,si+wave),      &
                  &                      sz(:,si+wave), iso,                &
                  &                      .not.store_derivatives, F)
          enddo
          call DGEMM('t','n', N, N, 4*mv, dv, wfs, 4*mv, hpsi, 4*mv,      &
               &      0.0_dp, S, N)
          lwork = -1 ; allocate(work(1))
          call DSYEV('V','U', N, S, N, ritz(si+1:si+N), work, lwork, info)
          if(info.ne.0) then
             print *, 'DSYEV workspace query failed, info =', info
          endif
          lwork = int(work(1)) ; deallocate(work) ; allocate(work(lwork))
          call DSYEV('V','U', N, S, N, ritz(si+1:si+N), work, lwork, info)
          if(info.ne.0) then
             print *, 'Joint Ritz diagonalisation failed for block ', B,   &
                  &    ' , info =', info
          endif
          deallocate(work)
          ! Keep the Ritz vectors: HFtransfo links the spwfs in memory to
          ! the joint Ritz basis, so the final properties and spwf
          ! trimming rotate the states with this matrix.
          hftransfo(si+1:si+N,si+1:si+N) = S
          ! Ritz vectors as combinations of h|psi>: residual of the k-th
          ! Ritz pair is sqrt(||h u_k||^2 - theta_k^2).
          allocate(hu(mv,4,N))
          call DGEMM('n','n', 4*mv, N, N, 1.0_dp, hpsi, 4*mv, S, N,      &
               &      0.0_dp, hu, 4*mv)
          do k=1,N
             resid(si+k) = sum(hu(:,:,k)**2)*dv - ritz(si+k)**2
             if(resid(si+k) > 0.0_dp) resid(si+k) = sqrt(resid(si+k))
          enddo
          deallocate(wfs, hpsi, hu, S)
          si = si + N
        enddo

        ! Back-substitute the joint Ritz result into the per-spwf arrays:
        ! spenergies become the honest block eigenvalues and dispersions
        ! the residual bounds, so the final spwf table reports spectrum
        ! quality rather than the deflated-constrained iteration values.
        spenergies(1:nwt) = ritz(1:nwt)
        do k=1,nwt
           dispersions(k) = resid(k)**2
        enddo

        call print_ritz_table('Neutrons', 1, nwn, ritz, resid)
        call print_ritz_table('Protons', nwn+1, nwt, ritz, resid)

    end subroutine spectrum_ritz

    subroutine print_ritz_table(label, lo, hi, ritz, resid)
        !-----------------------------------------------------------------------
        ! Sorted printout of the joint Ritz spectrum for one isospin.
        !-----------------------------------------------------------------------
        ! Input: label - table header
        !        lo,hi - global spwf index range of the isospin
        !        ritz, resid - (nwt) Ritz energies and residual bounds
        !-----------------------------------------------------------------------
        character(*),   intent(in) :: label
        integer,        intent(in) :: lo, hi
        real(KIND=dp),  intent(in) :: ritz(nwt), resid(nwt)
        integer, allocatable      :: order(:)
        integer                   :: nn, k, i, j

        nn = hi - lo + 1
        if(nn.le.0) return
        allocate(order(nn))
        forall (k=1:nn) order(k) = lo - 1 + k
        do i=1,nn-1                        ! selection sort by ascending energy
           j = i
           do k=i+1,nn
              if(ritz(order(k)) < ritz(order(j))) j = k
           enddo
           if(j.ne.i) then
              k = order(i) ; order(i) = order(j) ; order(j) = k
           endif
        enddo
        print '(a,a,a,i5,a)', ' Final joint Rayleigh-Ritz spectrum, ', label,  &
             &    ' (', nn, ') states'
        print '(a)', '       E_ritz   resid_bound'
        do i=1,nn
           print '(i6,f11.3,es12.3)', i, ritz(order(i)), resid(order(i))
        enddo
        deallocate(order)

    end subroutine print_ritz_table

    subroutine spectrum_count_blocks(F, cutoff, counts)
      !-----------------------------------------------------------------------
      ! Counts, per symmetry block and isospin, the eigenvalues of the
      ! frozen mesh hamiltonian below cutoff(isospin) = FermiEnergy +
      ! spectrum_ecut, by stochastic Chebyshev trace estimation
      ! (spectrum_count_module). Sizes the fixed spwf set of spectrum
      ! runs (item 007, step 0); the count is a property of the
      ! DISCRETIZED hamiltonian, as trim_spectrum applies it.
      !
      ! Probes live in the block's reflection sector by construction:
      ! the stored mesh is the symmetry wedge, and a random spinor on the
      ! wedge together with the block's sx/sy/sz sign vector IS a general
      ! state of the sector - no symmetrization of the probe (do not
      ! reflect wedge points; they are not stored). See development item
      ! 023. h acts through apply_sphamil with the block's signs, so the
      ! recurrence stays in-sector and the probe expectation values
      ! converge to the trace of h restricted to the sector.
      !
      ! Spectral bounds, per block: the maximum from a power iteration in
      ! the block's sector (the global estimator of IterativeEstimation
      ! covers the first block's sector only), the minimum from the input
      ! spenergies minus a margin - a too-low bound only widens the
      ! interval, a too-high one destabilizes the recurrence.
      !
      ! Serial: spectrum runs are not MPI-ready yet (see Evolve_spectrum).
      !-----------------------------------------------------------------------
      ! Input:
      !   F      - the frozen mean-field potentials
      !   cutoff - FermiEnergy + spectrum_ecut per isospin (neutron, proton)
      ! Output:
      !   counts - per symmetry block, the count estimate rounded up
      !-----------------------------------------------------------------------
      use geninfo, only : mv, stp
      use pairing, only : FermiEnergy

      type(PotentialVector), intent(in) :: F
      real(KIND=dp), intent(in)         :: cutoff(2)
      integer, intent(out)              :: counts(8)

      integer, parameter  :: nprobes = 24    ! Stochastic probes (item 007: 20-32)
      integer, parameter  :: kdegree = 300   ! Chebyshev degree of the damped step
      integer, parameter  :: npower_max = 2000  ! emax power-iteration ceiling
      real(dp), parameter :: emax_tol = 1.0e-5_dp   ! relative RQ stability
      real(dp), parameter :: emin_margin = 15.0_dp  ! Below the input spectrum
      real(dp), parameter :: emax_margin = 5.0_dp   ! Above the power iteration
      real(dp), parameter :: emax_safety = 0.005_dp ! Fractional, on top of the margin

      integer               :: b, si, i1, iso, it, s
      integer, allocatable  :: seed(:)
      real(dp), allocatable :: dpr(:,:,:), ddpr(:,:,:)
$N3   real(dp), allocatable :: dddpr(:,:,:)
      real(dp)              :: v(mv,4), hv(mv,4), emax, emin, lmin, rq
      real(dp)              :: count_est

      if(mv <= 0) call stp('spectrum_count_blocks: mesh not initialized.',    &
           &               'spectrum_count_blocks')

      ! Lower bound: the input spenergies must bracket the frozen
      ! hamiltonian's lowest level from above; garbage (unset) energies
      ! would silently destabilize the recurrence - fail loudly instead.
      emin = minval(spenergies(1:nwt))
      if(emin > FermiEnergy(1) .or. emin > FermiEnergy(2))                    &
           &   call stp('spectrum_count_blocks: input spenergies are not '//  &
           &            'available; a spectrum run must start from a spwf '// &
           &            'file carrying spenergies.', 'spectrum_count_blocks')
      lmin = emin - emin_margin

      allocate(dpr(mv,3,4), ddpr(mv,6,4))
$N3   allocate(dddpr(mv,10,4))

      counts = 0
      si = 0
      do b=1,8
         if(HFBlocks(b) == 0) cycle
         iso = -1
         if(b > 4) iso = +1
         i1 = si + 1
         si = si + HFBlocks(b)

         ! Upper bound: power iteration with the block's signs, seeded per
         ! block after the house pattern (reproducible, golden_diff-safe).
         ! The mesh top eigenvalues form near-degenerate clusters, so a
         ! fixed step count stalls BELOW the true maximum (observed:
         ! 80 steps short by 6.5 MeV on a 1052 MeV spectrum edge, Pb208
         ! 20^3) - and a too-tight bound destabilizes the Chebyshev
         ! recurrence into garbage counts. Iterate to relative stability
         ! instead; the emax_margin covers the residual gap.
         call random_seed(size=s)
         allocate(seed(s)) ; seed = 961 + b
         call random_seed(put=seed) ; deallocate(seed)
         call random_number(v)
         v = v / sqrt(sum(v*v))
         emax = 0.0_dp
         do it=1,npower_max
            hv  = count_apply_h(mv, v)
            rq  = sum(v*hv)
            if(abs(rq - emax) < emax_tol*abs(rq)) then
               emax = rq
               exit
            endif
            emax = rq
            v   = hv / sqrt(sum(hv*hv))
         enddo
         emax = emax + max(emax_margin, emax_safety*abs(emax))

         ! The estimate is a state count: it must lie in (0, 4*mv), the
         ! dimension of the block's sector. A diverged Chebyshev
         ! recurrence (spectral bounds too tight, see the module header)
         ! produces garbage of arbitrary sign; converting it with
         ! ceiling would overflow the integer and the wrapped negative
         ! count, re-overflowing positive in the extra_blocks sum,
         ! reaches add_spwfs as a garbage array size (the LUCIA
         ! segfault). Fail loudly instead.
         count_est = chebyshev_count(count_apply_h, mv, lmin, emax,         &
              &                    cutoff((b+3)/4), nprobes, kdegree)
         if(count_est <= 0.0_dp .or. count_est > real(4*mv, dp))            &
              &   call stp('spectrum_count_blocks: the Chebyshev count '//  &
              &            'estimate is not a physical state count; the '// &
              &            'spectral bounds do not contain the block '//    &
              &            'spectrum and the recurrence diverged.',         &
              &            'spectrum_count_blocks')
         counts(b) = ceiling(count_est)
         print '(a,i0,a,i0,a,f9.2)', '  spectrum count, block ', b,         &
              &                 ': ', counts(b), ' states (emax bound ', emax, ' MeV)'
         flush(6)
      enddo

      deallocate(dpr, ddpr)
$N3   deallocate(dddpr)

    contains

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! h acting on one mesh spinor of the current block, via apply_sphamil
      ! with the block's reflection signs and the frozen potentials;
      ! derivatives are recalculated on the fly.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      function count_apply_h(m, x) result(hx)
        integer, intent(in)  :: m
        real(dp), intent(in) :: x(m,4)
        real(dp)             :: hx(m,4)

        hx = apply_sphamil(x, dpr, ddpr,                                     &
$N3    &                              dddpr,                                  &
        &                     sx(:,i1), sy(:,i1), sz(:,i1), iso, .true., F)
      end function count_apply_h

    end subroutine spectrum_count_blocks

    subroutine spectrum_lobpcg_blocks(F, cutoff)
      !-----------------------------------------------------------------------
      ! Fixed-block LOBPCG solve of the frozen mesh hamiltonian, per
      ! symmetry block and isospin (item 007, step 2): the subspace
      ! dimension is the block's spwf count, from the Chebyshev count;
      ! the solve either converges - every residual below sqrt of the
      ! locking_treshold, uniformly - or errors out. Replaces the
      ! heavy-ball/locking Evolve_spectrum in the spectrum scheme.
      !
      ! h acts through apply_sphamil with the block's reflection signs
      ! and the frozen potentials, derivatives recalculated on the fly
      ! (same pattern as spectrum_count_blocks). The converged spwfs and
      ! the Ritz values / residual norms are written back to hfpsi,
      ! spenergies and dispersions.
      !
      ! Serial: spectrum runs are not MPI-ready.
      !-----------------------------------------------------------------------
      ! Input:
      !   F      - the frozen mean-field potentials
      !   cutoff - FermiEnergy + spectrum_ecut per isospin (neutron, proton)
      !-----------------------------------------------------------------------
      use geninfo, only : mv, stp, dv, neutrons, protons, maxiter
      use derivatives, only : Derive_lap
      use parameterization, only : COM1body, nucleonmass, hbm

      type(PotentialVector), intent(in) :: F
      real(KIND=dp), intent(in)         :: cutoff(2)

      integer               :: b, si, i1, wg, iso, it, n, nround
      real(dp), allocatable :: dpr(:,:,:), ddpr(:,:,:)
$N3   real(dp), allocatable :: dddpr(:,:,:)
      real(dp), allocatable :: x(:,:,:), thetas(:), resids(:), shift(:)
      real(dp), allocatable :: tolerances(:)
      logical, allocatable  :: strict(:)
      real(dp)              :: reducedmass, a_kin, butler_t, butler_f

      integer, parameter   :: precond_cg_iter = 200 ! CG ceiling per component
      real(dp), parameter  :: precond_cg_tol = 1d-10  ! relative CG tolerance
      real(dp), parameter  :: spectrum_precond_shift_floor = 2.0_dp ! MeV
      ! Residual criterion for the overallocated block tail above the
      ! cutoff: the box-continuum states there converge slowly (rate
      ! ~0.99) and the straddle check, not this solve, certifies them.
      real(dp), parameter  :: spectrum_tolerance_above = 1.0_dp ! MeV
      ! locking_treshold when the input leaves it unset (its MEANFIELD
      ! default -1 means "no locking"). The solve ends when every state
      ! meets its criterion, so this value IS the kept dispersions'
      ! magnitude: 1E-6 puts them at the level where the trimmed-spectrum
      ! energy reproduces the MEANFIELD energy to ~1E-5 MeV.
      real(dp), parameter  :: spectrum_default_treshold = 1.0e-6_dp
      real(dp)             :: lock_treshold

#if(USE_MPI>0)
      call stp('spectrum_lobpcg_blocks is not yet ready for MPI '//         &
           &   'calculations.', 'spectrum_lobpcg_blocks')
#endif

      if(locking_treshold <= 0) then
         lock_treshold = spectrum_default_treshold
         print '(a,es9.2)',                                             &
             &'  spectrum_lobpcg_blocks: locking_treshold unset, using ',&
             &  lock_treshold
      else
         lock_treshold = locking_treshold
      endif
      if(lobpcg_lock_fraction <= 0 .or. lobpcg_lock_fraction >= 1)          &
           &   call stp('spectrum_lobpcg_blocks: lobpcg_lock_fraction '//   &
           &               'must lie in (0,1); it sets how far below the '//&
           &               'criterion states lock as deflation '//          &
           &               'constraints.', 'spectrum_lobpcg_blocks')

      allocate(dpr(mv,3,4), ddpr(mv,6,4))
$N3   allocate(dddpr(mv,10,4))

      si = 0
      do b=1,8
         n = HFBlocks(b) ; if(n == 0) cycle
         iso = -1
         if(b > 4) iso = +1
         i1 = si + 1
         si = si + n

         allocate(x(mv,4,n), thetas(n), resids(n), shift(n))
         x = hfpsi(:,:,i1:si)

         ! Kinetic preconditioner (item 007, step 2): M^{-1} = (b_k + a D)^{-1}
         ! per state, a = -hbm*reducedmass the frozen mesh kinetic
         ! coefficient, b_k = |theta_k| of the input spectrum (floored).
         ! Frozen for the whole solve; the shift makes the operator
         ! positive definite on the mesh (D is negative semidefinite).
         ! Same reduced mass as apply_sphamil.
         it = (iso+3)/2
         Reducedmass = 1.0_dp
#if(PASTA == 0)
         select case(COM1Body)
         case(2)
            Reducedmass = (1.0_dp-nucleonmass(it)/                             &
            &             (neutrons*nucleonmass(1)+protons*nucleonmass(2)))
         case(3)
            Butler_t = (1.5d0 * (neutrons + protons))**(1.d0/3.d0)
            Butler_f = 2.d0/(Butler_t + 1.d0/(3*Butler_t))
            Reducedmass = (1.0_dp-nucleonmass(it) * Butler_f/                  &
            &             (neutrons*nucleonmass(1)+protons*nucleonmass(2)))
         end select
#endif
         a_kin = -hbm(it) * reducedmass
         do wg=i1,si
            shift(wg-i1+1) = max(abs(spenergies(spwf_map(wg))),                &
            &                    spectrum_precond_shift_floor)
         enddo

         ! Per-state residual criterion: strict below the cutoff (these
         ! states carry the physics and are trimmed into the output),
         ! loose above it (overallocated box-continuum tail, judged only
         ! through the final straddle check). The mask is predicted from
         ! the input spenergies - unoccupied ones are not variational,
         ! so a state predicted above the cutoff can converge BELOW it:
         ! reclassify from the converged Ritz values and re-solve the
         ! block (warm start) until the mask is stable, so every kept
         ! state carries the strict residual.
         allocate(tolerances(n), strict(n))
         strict = spenergies(spwf_map(i1:si)) < cutoff(it)
         do nround=1,6
            tolerances = merge(sqrt(lock_treshold),                        &
            &                  spectrum_tolerance_above, strict)
            call lobpcg_solve(lobpcg_apply_h, mv, n, dv, x,                   &
                 &            sqrt(lock_treshold), thetas, resids,         &
                 &            apply_m = lobpcg_apply_m,                       &
                 &            tolerances = tolerances, itmax = maxiter,       &
                 &            lock_fraction = lobpcg_lock_fraction)
            if(all(strict .eqv. (thetas < cutoff(it))))                       &
                 &   exit
            if(nround == 6)                                                   &
                 &   call stp('spectrum_lobpcg_blocks: the kept/tail '//      &
                 &               'classification did not stabilize under '//  &
                 &               're-solving; a state sits at the cutoff.',   &
                 &               'spectrum_lobpcg_blocks')
            strict = thetas < cutoff(it)
         enddo

         hfpsi(:,:,i1:si) = x
         do wg=i1,si
            spenergies(spwf_map(wg))  = thetas(wg - i1 + 1)
            dispersions(spwf_map(wg)) = resids(wg - i1 + 1)**2
         enddo
         deallocate(x, thetas, resids, shift, tolerances, strict)
      enddo

      deallocate(dpr, ddpr)
$N3   deallocate(dddpr)

    contains

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! h acting on one mesh spinor of the current block, via apply_sphamil
      ! with the block's reflection signs and the frozen potentials;
      ! derivatives are recalculated on the fly.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      function lobpcg_apply_h(m, xx) result(hxx)
        integer, intent(in)  :: m
        real(dp), intent(in) :: xx(m,4)
        real(dp)             :: hxx(m,4)

        hxx = apply_sphamil(xx, dpr, ddpr,                                   &
$N3                             dddpr,                                       &
        &                   sx(:,i1), sy(:,i1), sz(:,i1), iso, .true., F)
      end function lobpcg_apply_h

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! M^{-1} acting on the residual of state k: per spinor component, a
      ! conjugate-gradient solve of (b_k + a_kin D) p = r. b_k > 0 and
      ! a_kin < 0 make the operator positive definite on the mesh (D is
      ! negative semidefinite), and its inverse damps the high-mesh-frequency
      ! content of the residual - the kinetic part of a shift-Laplacian
      ! preconditioner. The block's reflection signs keep every component
      ! in-sector.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      subroutine lobpcg_apply_m(m, r, k, mr)
        integer, intent(in)  :: m, k
        real(dp), intent(in) :: r(m,4)
        real(dp), intent(out):: mr(m,4)

        real(dp) :: res(m), dir(m), adir(m), b_k
        real(dp) :: initnorm, newnorm, oldnorm, acg, bcg
        integer  :: c, iter

        b_k = shift(k)
        mr  = 0.0_dp
        do c=1,4
           res      = r(:,c)
           initnorm = sum(res**2)*dv
           if(initnorm < 1d-30) cycle
           newnorm  = initnorm
           dir      = res
           do iter=1,precond_cg_iter
              call Derive_lap(dir, sx(c,i1), sy(c,i1), sz(c,i1), adir)
              adir = b_k*dir + a_kin*adir
              acg  = newnorm/(sum(dir*adir)*dv)
              mr(:,c)   = mr(:,c)   + acg*dir
              res       = res       - acg*adir
              oldnorm   = newnorm
              newnorm   = sum(res**2)*dv
              bcg       = newnorm/oldnorm
              dir       = res + bcg*dir
              if(newnorm < precond_cg_tol*initnorm) exit
           enddo
        enddo

      end subroutine lobpcg_apply_m

    end subroutine spectrum_lobpcg_blocks

    subroutine apply_subspace_rotation(sph, transfo, eigenvalues) 
      !-------------------------------------------------------------------------
      ! TODO: document
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! 
      ! Input:
      ! sph        : the full matrix of the single-particle hamiltonian in the
      !              reduced subspace.
      ! Output:
      ! sph        : the full matrix of the single-particle hamiltonian i the
      !              reduced subspace; which is now diagonal.
      ! transfo    : trivial HF transformation on output 
      ! eigenvalues: single-particle energies resulting from the diagonalisation
      !-------------------------------------------------------------------------
      real(KIND=dp), intent(inout) :: sph(:,:)
      real(KIND=dp), intent(out)   :: transfo(:,:), eigenvalues(nwt)
      integer                      :: si, B, N
      integer                      :: lwork, info
      real(KIND=dp), allocatable   :: work(:)
#if(USE_MPI == 0)
      integer                      :: active_count, i,j, active_i, active_j, k
      integer, allocatable         :: active_indices(:)
      real(KIND=dp), allocatable   :: active_sph(:,:), active_eigenvalues(:)
      real(KIND=dp), allocatable   :: temp_wfs(:,:), temp_mom(:,:)
      real(KIND=dp), allocatable   :: temp_wfs_in(:,:), temp_mom_in(:,:)
#else
      integer                      :: mpi_err, xs, ys, wave
      integer, external            :: NUMROC
      real(KIND=dp), allocatable   :: eigenvectors(:,:), mom_2D(:,:), temp(:,:)
#endif

      call start_timer(T_subspace_rotation)
  
      transfo = 0.0d0 ;  eigenvalues=0.0d0

      si = 0
      do B=1,8
#if(USE_MPI == 0)
          N = HFBlocks(B) ; if(N.eq.0) cycle

          ! Count how many of the spwfs are "active", i.e. not locked
          active_count = 0
          do i = 1, N
             if (.not. iteration_status(si + i) == ITS_LOCKED) active_count = active_count + 1
          enddo

          ! If all wavefunctions are locked, skip this block entirely
          if (active_count == 0) then
             ! But still need to set transfo and eigenvalues for spwfs
             do i = 1, N
              transfo(si+i, si+i) = 1.0d0
              eigenvalues(si+i) = sph(si+i, si+i)  ! Keep current diagonal element
             enddo
             si = si + N
             cycle
          endif

          ! gather the indices of the spwfs that are active
          allocate(active_indices(active_count))
          active_count = 0
          do i = 1, N
            if (iteration_status(si + i) /= ITS_LOCKED) then
              active_count = active_count + 1
              active_indices(active_count) = i
            endif
          enddo

          ! Extract active subspace from full hamiltonian matrix
          allocate(active_sph(active_count, active_count))
          do active_i = 1, active_count
             do active_j = 1, active_count
                i = active_indices(active_i)
                j = active_indices(active_j)
                active_sph(active_i, active_j) = sph(si+i, si+j)
             enddo
          enddo

          call start_timer(T_subrot_diag) 
          allocate(work(1), active_eigenvalues(active_count))
          call DSYEV('V','L', active_count ,active_sph,&
          &                   active_count, active_eigenvalues,work,-1,info)
          lwork=int(work(1))
          deallocate(work)
          allocate(work(lwork))
          ! ..... and now do the actual work
          call DSYEV('V','L', active_count ,active_sph,&
          &                   active_count, active_eigenvalues,work,lwork,info)
          if(info.ne.0) then
            print *, 'SPH matrix for this block:'
            do i = 1, N
              print '(100(f10.6,1x))', sph(si+i, si+1:si+N)
            enddo
            print *, 'INFO = ', info
            call stp('Issue with diagonalising in apply_subspace_rotation.')
          endif
         deallocate(work)
         call stop_timer(T_subrot_diag) 
         ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
         ! Now we construct the lowest eigenvectors
         call start_timer(T_subrot_transfo)
         allocate(temp_wfs(4*mv, active_count))
         if(allocated(momentum_updates)) allocate(temp_mom(4*mv, active_count))
         ! Copy active wavefunctions to temporary storage
         do active_i = 1, active_count
            i = active_indices(active_i)
            ! Copy HFPsi(:, :, si+i) to temp_wfs(:, active_i)
            do k = 1, 4
               temp_wfs((k-1)*mv+1:k*mv, active_i) = HFPsi(:, k, si+i)
            enddo
            if (allocated(Momentum_Updates)) then
               do k = 1, 4
                  temp_mom((k-1)*mv+1:k*mv, active_i) = momentum_updates(:, k, si+i)
               enddo
            endif
         enddo

         temp_wfs_in = temp_wfs
         call DGEMM('n','n',4*mv, active_count, active_count, 1.0d0,temp_wfs_in, 4*mv,&
         &                          active_sph, active_count, 0.0d0,temp_wfs   , 4*mv)
         ! ... and aply the same transformation to momentum_updates
         if(allocated(Momentum_Updates)) then
            temp_mom_in = temp_mom
            call DGEMM('n','n',4*mv, active_count, active_count, 1.0d0,temp_mom_in, 4*mv,&
            &                          active_sph, active_count, 0.0d0,temp_mom   , 4*mv)
         endif

         ! Copy transformed wavefunctions back to original positions
         do active_i = 1, active_count
            i = active_indices(active_i)
            do k = 1, 4
               HFPsi(:, k, si+i) = temp_wfs((k-1)*mv+1:k*mv, active_i)
               if (allocated(Momentum_Updates)) then
                  momentum_updates(:, k, si+i) = temp_mom((k-1)*mv+1:k*mv, active_i)
               endif
            enddo
         enddo
         call stop_timer(T_subrot_transfo)
         ! ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
         ! ! Populate sphamil and hftransfo for future use
         transfo(si+1:si+N,si+1:si+N) = 0.0d0
         ! do m=1,N
         !   sph(si+m,si+m)     = eigenvalues(si+m)
         !   transfo(si+m,si+m) = 1.0d0
         ! enddo

         ! --- NEW: Update output arrays for active and locked wavefunctions ---
         do i = 1, N
          if (iteration_status(si + i) /= ITS_LOCKED) then
              ! For active wavefunctions: use results from diagonalization
              j = findloc(active_indices, i, dim=1)  ! Find position in active list
              sph(si+i, si+i) = active_eigenvalues(j)
              transfo(si+i, si+i) = 1.0d0
              eigenvalues(si+i) = active_eigenvalues(j)
          else
              ! For locked wavefunctions: keep existing values
              transfo(si+i, si+i) = 1.0d0
              eigenvalues(si+i) = sph(si+i, si+i)
          endif
       enddo

       ! Clean up temporary arrays for this block
      deallocate(active_indices, active_sph, active_eigenvalues)
      deallocate(temp_wfs, temp_wfs_in)
      if(allocated(momentum_updates)) deallocate(temp_mom, temp_mom_in)
#else
         if(B .ne. MPI_SYM_BLOCK) cycle
         ! cycle if the rank is not part of the 2D distribution
         ! note: we can't return early because there is additional work to be
         !       done after the loop

         call start_timer(T_subrot_diag) 
         N = MPI_BLOCK_SIZE
         wave = sum(HFBLOCKS_GLOBAL(1:B-1))

         if(MYROW_2D.ne.-1) then
          xs = NUMROC(N,block_factor_row,MYROW_2D,0,NROW_2D)
          ys = NUMROC(N,block_factor_col,MYCOL_2D,0,NCOL_2D)
          allocate(eigenvectors(xs,ys))

          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! Inquire about work size
          allocate(work(1))
          CALL PDSYEV ('V','L',N,sph,1,1,desc_mat_2D, &
          &            eigenvalues(wave+1:wave+N), &
          &            eigenvectors, 1,1,desc_mat_2D, work,-1,info)

          lwork=int(work(1))
          deallocate(work)
          allocate(work(lwork))
          ! .... and now do the actual work
          CALL PDSYEV ('V','L',N,sph,1,1,desc_mat_2D, &
          &            eigenvalues(wave+1:wave+N), &
          &            eigenvectors, 1,1, desc_mat_2D, work,lwork,info)

          ! Dirty trick: the eigenvalues will get all_reduced below, so where we
          !              divide by the number of processes in this symmetry block
          !              such that we don't have to code complicated stuff
          eigenvalues(wave+1:wave+N)=eigenvalues(wave+1:wave+N)/MPI_BLOCK_NPROCS_2D

          deallocate(work)
         endif
         call stop_timer(T_subrot_diag)
         ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
         ! Now we construct the lowest eigenvectors
         call start_timer(T_subrot_transfo)
         if(MYROW_2D.ne.-1) then
          temp = HFPSI_2D
          call PDGEMM ('N', 'N',4*mv, N, N, 1.0d0,       &
          &             temp        , 1, 1, desc_psi_2d, &
          &             eigenvectors, 1, 1, desc_mat_2d, &
          &             0.0d0,                           &
          &             HFPSI_2D, 1, 1, desc_psi_2d)
          deallocate(temp)
         endif
         ! ... and apply the same transformation to the momentum_updates
         ! Unfortunately, this requires MPI communication: taking the
         ! momentum_updates array into a 2D layout and back.
         call transfer_1D_to_2D(momentum_updates, mom_2D)
         if(MYROW_2D.ne.-1) then
          temp = mom_2D
          call PDGEMM ('N', 'N',4*mv, N, N, 1.0d0,       &
          &             temp        , 1, 1, desc_psi_2d, &
          &             eigenvectors, 1, 1, desc_mat_2d, &
          &             0.0d0,                           &
          &             mom_2D , 1, 1, desc_psi_2d)
          deallocate(temp)
         endif
         call transfer_2D_to_1D(mom_2D,momentum_updates)
         deallocate(mom_2D)
         call stop_timer(T_subrot_transfo)
         ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
         ! TODO= Populate sphamil and hftransfo for future use
         !sph(wave+1:wave+N,wave+1:wave+N) = 0.0d0
         !do m=1,N
         !  sph(wave+m,wave+m)     = eigenvalues(wave+m)
         !  transfo(wave+m,wave+m) = 1.0d0
         !enddo
#endif
         si = si + N
      enddo 
#if(USE_MPI > 0)
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! Collecting all arrays on all MPI ranks. The ALLREDUCE call is valid, 
      ! since we zeroed the initial array at the top of this routine.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      call start_timer(T_allreduce)
      call MPI_ALLREDUCE(MPI_IN_PLACE,eigenvalues, nwt, MPI_REAL8,          &
      &                                       MPI_SUM, MPI_COMM_WORLD,mpi_err)
      call stop_timer(T_allreduce)

      ! Have to transfer back into the 
      call transfer_2D_to_1D(HFPSI_2D,HFPSI)
#endif
      call stop_timer(T_subspace_rotation)
    end subroutine apply_subspace_rotation

    function calculate_spwf_dispersions(F) result(spwf_dispersions)
      !-------------------------------------------------------------------------
      ! Calculate the single-particle wavefunction dispersions explicitly. 
      ! Attention: this requires the application of the single-particle 
      !   hamiltonian on all spwfs; this routine comes at a CPU cost.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
      ! Input:
      !   None (uses global variables)
      ! Output:
      !   spwf_dispersions: array containing the dispersions of all spwfs
      !-------------------------------------------------------------------------
      type(PotentialVector), intent(in) :: F
      type(PotentialVector)             :: Fcombined
      integer                    :: wave , iso, wave_global
      real(KIND=dp), allocatable :: hpsi(:,:)
      real(KIND=dp), allocatable :: spwf_dispersions(:)
      real(KIND=dp)              :: energy
#if(USE_MPI > 0)
      integer                    :: mpi_err
#endif

      allocate(spwf_dispersions(nwt))
      ! All spwfs see the same potentials: combine once, then apply.
      Fcombined = F
      call combine_potentials(Fcombined)
      do wave=1,nwt_local
          wave_global = spwf_map(wave)
          if(wave_global .le. nwn) then
              iso = -1
          else
              iso = +1
          endif

          hpsi = apply_sphamil_prec( hfpsi(:,:,wave),                      &
          &              hfdpsi(:,:,:,wave)    ,                           &
          &              hfddpsi(:,:,:,wave)   ,                           &
$N3       &              hfdddpsi(:,:,:,wave)  ,                           &
          &              sx(:,wave), sy(:,wave), sz(:,wave),iso,.false.,   &
          &              Fcombined)

          energy = sum(hfpsi(:,:,wave) * hpsi(:,:)) * dv
          spwf_dispersions(wave_global) = sum(hpsi**2)*dv - energy**2
      enddo

#if(USE_MPI > 0)
     call MPI_ALLREDUCE(MPI_IN_PLACE,spwf_dispersions, nwt, MPI_REAL8,        &
      &                                       MPI_SUM, MPI_COMM_WORLD,mpi_err)
#endif
    end function calculate_spwf_dispersions

    !subroutine diag_sph_block(m,sph,x,upd,eigenvalues)
    !  !------------------------------------------------------------------------
    !  ! TODO: document
    !  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    !  !
    !  ! Input:
    !  !       m : number of vectors passed in that span the reduced space
    !  !      sph: matrix to diagonalize, dimension m x m
    !  !       x : a set of vectors in s.p. space, 
    !  !           i.e. a matrix of dimension (nx*ny*nz,4,m)
    !  !      upd: a set of vectors that needs to undergo the same unitary 
    !  !           transformation as x      
    !  ! Output: 
    !  !           x: the m eigenstates of h in the reduced space
    !  !         sph: 
    !  !         upd:
    !  ! eigenvalues: eigenvalues of the s.p. hamiltonian in the reduced space
    !  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    !  ! Technical notes:
    !  !  This routine accepts spinors on the mesh in the format
    !  !      x(4*mv, m)
    !  !  while the rest of the code operates
    !  !      x(mv, 4,m)
    !  !  Two reasons
    !  !  (i)  make the Lapack calls more transparent
    !  !  (ii) to aid compiler vectorisation.
    !  !------------------------------------------------------------------------
!
!      integer, intent(in)          :: m
!      real(KIND=dp), intent(inout) :: x(mv*4,m), upd(mv*4,m), sph(m,m)
!      real(KIND=dp), intent(out)   :: eigenvalues(m)
!      real(KIND=dp)                :: temp(4*mv,m), tempe(m)
!      integer                      :: lwork, info
!      real(KIND=dp), allocatable   :: work(:)

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Diagonalise the sphamiltonian
      ! 
      ! First inquire about working memory
!      allocate(work(1))
!      call DSYEV('V','L', m ,sph,m,tempe,work,-1,info)
!      lwork=int(work(1))
!      deallocate(work)
!      allocate(work(lwork))
!      ! ..... and now do the actual work
!      call DSYEV('V','L', m ,sph,m,tempe,work,lwork,info)
!      if(info.ne.0) then
!        print *, 'INFO = ', info
!        call stp('Issue with diagonalising in eval_sph.')
!      endif
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! Now we construct the n lowest eigenvectors
!      temp = x! temporary copy
!      call DGEMM('n','n',4*mv,m,m, 1.0d0,temp, 4*mv,sph, m, 0.0d0,   x, 4*mv)
!      ! ... and aply the same transformation to upd
!      temp = upd ! temporary copy
!      call DGEMM('n','n',4*mv,m,m, 1.0d0,temp, 4*mv,sph, m, 0.0d0, upd, 4*mv)
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!      ! Bookkeeping
!      eigenvalues = tempe(1:m)
!      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!    end subroutine diag_sph_block
!
    subroutine IterativeEstimation(F, Iteration)
      !-------------------------------------------------------------------------
      ! Estimate optimum parameters (dt,mu) of the heavy-ball iterative process
      ! to try and achieve optimal convergence rate.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Input:
      !   Iteration : integer, outer iteration counter. Used to decide whether 
      !               to allocate things, yes or no. 
      !-------------------------------------------------------------------------

      use wavefunctions

      1 format ('-------------------------------------------------------------------')
      2 format (' Warning: maximum eigenvalues of h could not be estimated.         ')
      3 format (' Isospin = ', i3, ' maxE = ', f20.3,  ' convergence =', es10.3)

      4 format (' Warning: at least on of the maximum eigenvalues of h is negative. ')
      5 format ('          This probably means these potentials are not physical.   ')
        

      type(PotentialVector), intent(in):: F
      type(PotentialVector)            :: Fcombined
      integer, intent(in)              :: iteration

      real(KIND=dp), allocatable, save :: maxspwf(:,:,:)
      real(KIND=dp), allocatable, save :: update(:,:), actionofh(:,:)
      real(KIND=dp), allocatable, save ::   dmax(:,:,:)
      real(KIND=dp), allocatable, save ::  ddmax(:,:,:)
$N3   real(KIND=dp), allocatable, save :: dddmax(:,:,:)

      integer       :: estiter, iter, ii, i, it, iso, s
      integer, allocatable :: seed(:)
      real(KIND=dp) :: con(2), maxE, compare, relE, kappa
      !-------------------------------------------------------------------------
      ! Step 1: Solve the auxiliary problem for the largest single-particle 
      !         energy on the mesh
      if(Iteration .eq.1) then

          if(allocated(maxspwf))   deallocate(maxspwf)
          if(allocated(update))    deallocate(update)
          if(allocated(actionofh)) deallocate(actionofh)
          if(allocated(dmax))      deallocate(dmax)
          if(allocated(ddmax))     deallocate(ddmax)
$N3       if(allocated(dddmax))    deallocate(dddmax)

          ! Initialize with a random spwf at the start.
          allocate(maxspwf(nx*ny*nz,4,2)) 
          allocate(update(nx*ny*nz,4)) ; allocate(actionofh(nx*ny*nz,4))
          allocate(dmax(nx*ny*nz,3,4))
          allocate(ddmax(nx*ny*nz,6,4))
$N3       allocate(dddmax(nx*ny*nz,10,4))

          ! Randomize - but in a reproducible way - this spwf
          call random_seed(size=s)
          allocate(seed(s))
          seed = 961
          call random_seed(put=seed)
          call random_number(maxspwf)
          deallocate(seed)
          do it=1,2
            maxspwf(:,:,it) = &                                      ! normalize
                        & 1.0d0/sqrt(sum(maxspwf(:,:,it)**2)*dv) * maxspwf(:,:,it)
          enddo
      endif

      estiter = 500
      update  = 0.0
      maxE              = 100.0 ! Initialize some value to avoid compiler complaints
      estimated_max_spe = 100.0
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Iterative estimation of the maximal energy: evolve two single-particle
      ! wavefunctions (one for each isospin) to guess at the maximal eigenvalue
      ! of the single-particle hamiltonian.
      estimated_max_spe = 0.0d0
      ! The potentials do not change during the iteration: combine once.
      Fcombined = F
      call combine_potentials(Fcombined)
      do it = 1,2
        con(it) = 1
        iso     = 2*it-3
        do iter=1,estiter
          !---------------------------------------------------------------------
          ! Two notes on this call to sphamil
          ! - onthefly = .true., such that derivatives are calculated
          ! - sx/y/z_max are set in the set_spwf_symmetries routine and are
          !   assumed to be the reflection quantum numbers of the very first
          !   symmetry block.
          actionofh = apply_sphamil_prec(maxspwf(:,:,it), dmax, ddmax,        &
$N3       &                                         dddmax,                    &
          &                           sx_max,sy_max,sz_max,iso,.true.,        &
          &                           Fcombined)
          con(it)                  = estimated_max_spe(it)
          estimated_max_spe(it)    = sum(actionofh * maxspwf(:,:,it)) * dv
          con(it)                  = con(it) - estimated_max_spe(it)
          !---------------------------------------------------------------------
          ! Simple power iteration seems to better than gradient descent          
          maxspwf(:,:,it)  = actionofh 
          !---------------------------------------------------------------------
          ! Normalize
          maxspwf(:,:,it) = 1.0d0/sqrt(sum(maxspwf(:,:,it)**2)*dv)*maxspwf(:,:,it)
          !---------------------------------------------------------------------
          ! Don't be to picky about convergence, within the order of an MeV is
          ! good enough.
          if(abs(con(it)).lt. 1d-2) exit
        enddo
      enddo
      !-------------------------------------------------------------------------
      ! Convergence and sense check
      if(MPI_RANK.eq.0 .and. any(abs(con) .gt. 1d-2)) then
          print 1
          print 2
          print 3, -1, estimated_max_spe(1), con(1)
          print 3, +1, estimated_max_spe(2), con(2)
      endif
      if(MPI_RANK.eq.0 .and. any(estimated_max_spe .lt. 0.0d0)) then
          print 4
          print 5
          print 3, -1, estimated_max_spe(1), con(1)
          print 3, +1, estimated_max_spe(2), con(2)
          call stp('')
      endif
      !-------------------------------------------------------------------------
      ! Take the maximum value of both isospins
      maxE = maxval(estimated_max_spe)
      !-------------------------------------------------------------------------
      ! Step 2: estimate the minimal relevant energy
      relE = 100000000
      select case(PairingType)
      case(0)   
          ! HF calculation: look at the difference in spwf energies
          do i=1,nwt
            if(abs(rho_can(i)).lt.0.5d0) cycle
            do ii=1,nwt
                if(abs(rho_can(ii)).gt.0.5d0) cycle
                compare = spenergies(ii)  - spenergies(i) 
                if(compare .gt. 0.0d0) then
                  relE = min(relE, compare)
                endif
            enddo
          enddo
      case(1,2)
          ! BCS or HFB calculation: look at quasiparticle energies
          relE = minval(abs(QPenergies))
      end select
      ! Safeguard the difference
      if(relE .lt. 0.20d0) relE = 0.50d0
      !-------------------------------------------------------------------------
      ! Step 3: use these estimations to determine a value for dt and mu.
      maxE  = maxE - minval(spenergies)
      kappa = relE/maxE
      
      if(Iteration.eq.1) then
        ! Don't mess up with a too large step at the start of the iterations
        dt = 2.0d0/maxE*hbar * stepsize_safety
        momentum = 0.0d0
      else        
        momentum = ((sqrt(kappa) - 1)/(sqrt(kappa)+1))**2
        dt    = 4.0d0/(maxE+relE+2*sqrt(maxE*relE))*hbar *  stepsize_safety
      endif  
  end subroutine IterativeEstimation
!#endif ! TO renable!
!===============================================================================
! Projection on the feasible subspace routine
!===============================================================================  
  subroutine FeasibleProject(Rin)
  !-----------------------------------------------------------------------------
  ! Subroutine performing one (or more) alternate step for the alternating
  ! constraints. The idea is a a simple gradient step in the direction of a
  ! satisfied constraint, meaning that the objective function being minimized is
  !
  !  ( < O > - O_target )^2
  ! 
  ! and we update the single-particle wavefunctions according to 
  !
  ! psi = ( 1 - epsilon \hat{O} ) psi
  !  
  ! with
  !
  ! epsilon = 1/2 * ( <C> - C )/( < C^2 >)
  !
  ! where < C >^2 is the one-body part of the two-body operator C.
  !-----------------------------------------------------------------------------

   use wavefunctions
   use moments

   type(DensityVector), intent(in) :: Rin
   type(Moment),pointer  :: Current
   real(KIND=dp)         :: multipole(nx*ny*nz,2), update(nx*ny*nz,2)
   real(KIND=dp)         :: mpsi(nx*ny*nz,4), jpsi(nx*ny*nz,4)
   real(KIND=dp)         :: O2, value, des, scale, crankfactor(3), J
   integer               :: wave, k, B, si, N, it, i

   call start_timer(T_feasible)

   !----------------------------------------------------------------------------
   ! (i) The contribution of the multipole moments to the update
   Current    => Root
   multipole = 0.0_dp
   call compcutoff(Rin)
   
   do while(associated(Current%Next))
    Current => Current%next
   
    if(Current%ConstraintType.lt.2) cycle

    select case(Current%isoswitch)
    case(0)
      Value = sum(Current%Value)                    ! Total value
      O2    = sum(Current%Squared)                  ! < C^2 >
    case(1,2)
      it    = Current%isoswitch
      Value = Current%Value(it)                     
      O2    = Current%Squared(it)                  ! < C^2 >
    end select
    Des   = Current%Constraint                      ! Desired final value
    scale = Current%Scalefactor                     ! Scale factor
    
    update = 0.0
    select case(Current%isoswitch)
    case(0)
      do it=1,2
        Update(:,it) = 0.5d0*(Value-Des)/O2*Cutoff(:,it)*Current%SpherHarm*scale
      enddo
    case(1,2)
      ! only one nucleon species feels the constraint
      it = Current%isoswitch
      Update(:,it) = 0.5d0*(Value-Des)/O2*Cutoff(:,it)*Current%SpherHarm*scale
    end select
    multipole = multipole + Update
   enddo
   
   !----------------------------------------------------------------------------
   ! (ii) The contribution of the cranking constraints to the update
   do i=1,3
     if(CrankType(i).ne.1) cycle ! Only include cranking for cranktype=1
     
     if(crank_smooth) then
      J = TotalAngMom_dens(i)
     else
      J = TotalAngMom(i)
     endif
     CrankFactor(i)= 0.5d0*( J -CrankValues(i))/J2_sp(i)
     ! Rescale with a factor
     Crankfactor(i) = Crankfactor(i)*CrankScaleFactor(i)
   enddo
   
   !----------------------------------------------------------------------------
   ! We evolve the spwfs
   si = 0   
   do B=1,8
    N = HFBlocks(B) ; if(N.eq.0) cycle
    it = 1 ;  if(B.gt.4) it = 2

    do wave=1,N
      do k=1,4
        mpsi(:,k) = multipole(:,it) * HFPsi(:,k,si+wave)
      enddo
      
      jpsi = 0.0d0
      do i=1,3
        if(cranktype(i) .ne. 1) cycle
        ! Add J_i | psi >
        jpsi = jpsi + crankfactor(i) &
        &          * AngMomOperator(HFpsi(:,:,si+wave), HFdpsi(:,:,:,si+wave),i)
      enddo
      do k=1,4
        jpsi(:,k) = cutoff(:,it) * jpsi(:,k)      
      enddo
      
      ! Substituting the correction
      HFPsi(:,:,si+wave) = HFPsi(:,:,si+wave) - mpsi - jpsi
 
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -      
      !HFPsi(:,:,si+wave) = HFPsi(:,:,si+wave) - 2 * mpsi
      ! The factor two is a historical accident, and could be of course 
      ! accomodated by a redefinition of the Update above, but I prefer to 
      ! include it here and leave a trace of this happy (?) mistake.
      
      ! 22/07/21: turns out the factor two was not a happy mistake. For 
      ! quadrupole constraints in EV8/CR8-mode, the code worked fine. For 
      ! EV4-like calculations, this turned out to be too aggressive.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -      
    enddo
    si = si + N
   enddo
   !---------------------------------------------------------------------------
   ! Finally, orthonormalisation
   call orthonormalize

   call stop_timer(T_feasible)

  end subroutine feasibleproject

    subroutine clean_evolution()
      if(allocated(preconx)) deallocate(preconx)
      if(allocated(precony)) deallocate(precony)
      if(allocated(preconz)) deallocate(preconz)
      if(allocated(momentum_updates)) deallocate(momentum_updates)
    end subroutine clean_evolution
end module evolution
