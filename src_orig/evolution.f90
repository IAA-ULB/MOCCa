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
!     CHEBYSHEV => Chebyshev-filtered subspace iteration
!     CADM => Direct minimization of the energy (nonlinear CG)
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
    use spectrum_count_module, only : chebyshev_count, deterministic_start, i64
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
    !   CHEBYSHEV => Chebyshev-filtered subspace iteration
    !   CADM      => Direct minimization of the frozen-potential energy
    !                (conjugate gradient on the spwf subspace)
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
    ! Degree of the Chebyshev filter polynomial of the CHEBYSHEV strategy.
    ! With chebyshev_adaptive, the degree becomes per state (soft locking):
    ! the Freitag-Spence inner-outer tolerance principle applied to the SCF
    ! iteration (cf. the ChASE library's locking, minus the frozen vectors).
    ! The outer residual is the norm of the potential update of the previous
    ! SCF step (chebyshev_outer_res, written by the SCF driver); the inner
    ! residual is the state's dispersion w.r.t. the current field, obtained
    ! for free from the recurrence's own applications of h. A state leaves
    ! the recurrence once its residual dropped below (chebyshev_theta *
    ! chebyshev_outer_res)**2 and it has run at least chebyshev_degree_min
    ! steps; chebyshev_degree is the ceiling. No state is ever frozen: the
    ! test is re-evaluated against the current field at every iteration, so
    ! a potential update simply pushes states back into the recurrence.
    integer :: chebyshev_degree = 8
    logical :: chebyshev_adaptive   = .false.
    integer :: chebyshev_degree_min = 2
    real(KIND=dp) :: chebyshev_theta = 1.0e-2_dp
    ! Outer residual: norm of the last potential update.
    real(KIND=dp) :: chebyshev_outer_res = 0.0_dp
    !---------------------------------------------------------------------------
    ! CADM: direct minimization of the frozen-potential energy over the spwf
    ! subspace by nonlinear conjugate gradient. cadm_backtracks bounds the
    ! line-search halvings of the trial step. cadm_happs counts the
    ! frozen-potential applications of h (one batch over the full spwf set
    ! per measurement). cadm_dlast/cadm_glast hold the previous step and
    ! gradient for the CG recurrence.
    integer :: cadm_backtracks = 5
    real(KIND=dp), allocatable :: cadm_dlast(:,:,:), cadm_glast(:,:,:)
    logical :: cadm_have_last = .false.
    integer :: cadm_happs = 0
    !---------------------------------------------------------------------------
    ! Warm-start vectors of the per-block emax power iteration feeding the
    ! CHEBYSHEV strategy, and their seeding bookkeeping.
    real(KIND=dp), allocatable :: cheb_emax_warm(:,:,:)
    logical                    :: cheb_emax_seeded(8) = .false.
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
        &                    chebyshev_degree, chebyshev_adaptive,            &
        &                    chebyshev_degree_min, chebyshev_theta,           &
        &                    cadm_backtracks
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
        call MPI_BCAST(chebyshev_degree, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(chebyshev_adaptive, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(chebyshev_degree_min, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
        call MPI_BCAST(chebyshev_theta, 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpi_err)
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
        elseif(adjustl(Strategy) .eq. 'CHEBYSHEV') then
            Evolve_subspace => Evolve_chebyshev
        elseif(adjustl(Strategy) .eq. 'CADM') then
            Evolve_subspace => Evolve_cadm
        else
            call stp('STRATEGY NOT RECOGNIZED.')
        endif
        if(adjustl(Strategy) .eq. 'CADM' .and. cadm_backtracks < 0)          &
        &     call stp('CADM: cadm_backtracks must be non-negative.')
        if(adjustl(Strategy) .eq. 'CHEBYSHEV' .and. chebyshev_degree < 1)    &
        &     call stp('CHEBYSHEV: the filter degree must be at least 1.')
        if(adjustl(Strategy) .eq. 'CHEBYSHEV' .and. chebyshev_adaptive) then
          if(chebyshev_degree_min < 1 .or.                                        &
          &   chebyshev_degree_min > chebyshev_degree)                            &
          &  call stp('CHEBYSHEV: 1 <= chebyshev_degree_min <= chebyshev_'//     &
          &            'degree required.')
          if(chebyshev_theta <= 0.0_dp)                                           &
          &  call stp('CHEBYSHEV: chebyshev_theta must be positive.')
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
        print 1
        print 2, adjustl(Strategy)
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
       45 format(' Chebyshev filter degree     : ', i5)
       46 format('   adaptive degree: YES (min = ', i3, ', theta = ', es9.2, ')')
       47 format('   adaptive degree:  NO')
        if(adjustl(Strategy) .eq. 'CHEBYSHEV') then
          print 45, chebyshev_degree
          if(chebyshev_adaptive) then
            print 46, chebyshev_degree_min, chebyshev_theta
          else
            print 47
          endif
        endif

       48 format(' CADM max line-search backtracks: ', i5)
        if(adjustl(Strategy) .eq. 'CADM') then
          print 48, cadm_backtracks
        endif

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

    subroutine Evolve_chebyshev(F, iteration)
      !-------------------------------------------------------------------------
      ! Evolution of the single-particle wavefunctions in memory through
      ! Chebyshev-filtered subspace iteration (Zhou & Saad).
      !
      ! Each SCF iteration applies p(h) of degree chebyshev_degree to every
      ! spwf, with p = T_m mapped exactly as in the CheFSI scheme (Zhou,
      ! Chelikowsky & Saad): the damped interval [e_cut, emax] starts ABOVE
      ! THE WHOLE REPRESENTED SPECTRUM (e_cut = largest spenergy of the
      ! block's isospin, the analog of CheFSI's blow = largest Ritz value)
      ! and ends at the spectral maximum emax. Every spwf thus maps to
      ! t < -1, where |T_m| grows geometrically with depth, while the box
      ! states inside [e_cut, emax] are damped, |T_m| <= 1: the represented
      ! subspace always beats the box states and converges to the lowest
      ! eigenstates of the current h. The damped interval must NOT start
      ! below the represented spectrum (e.g. at the HOMO): the states
      ! between the HOMO and the cutoff would fall inside the damped
      ! interval, where the equioscillation points of T_m act as attractors
      ! that beat the frontier states and scramble the occupations.
      ! The three-term recurrence costs one application of h per degree.
      !
      ! With chebyshev_adaptive, the filter degree becomes per state (soft
      ! locking): every state leaves the recurrence once its residual is
      ! below the Freitag-Spence target (theta * ||Delta F||)^2 and it has
      ! run at least chebyshev_degree_min steps; the remaining recurrence
      ! steps are applied to the shrunken active set only. The test is
      ! re-evaluated against the current field at every iteration - no
      ! state is frozen, so a moving potential cannot strand stale
      ! vectors.
      ! Spectral bounds per symmetry block: emax from a power iteration in
      ! the block's sector (chebyshev_emax_block, warm-started across
      ! iterations), e_cut from the largest spenergy of the block's
      ! isospin plus a margin. A missed spectral maximum would leave
      ! states outside the damped interval; the power iteration's
      ! stability criterion and margin guard against that.
      !
      ! As side-effects, the code calculates, from the FILTERED spwfs:
      !   (a) spenergies: the Rayleigh quotients <psi|h|psi>
      !   (b) dispersions: the residual norms ||h psi - eps psi||^2
      !   (c) d2h: the occupation-weighted sum of the residuals
      !
      ! Other notes:
      !   1. Serial only, like Evolve_graddesc/Evolve_momentum.
      !   2. The locking machinery is not used: all spwfs evolve every
      !      iteration, as in Evolve_momentum_sane.
      !   3. Works with or without the subspace rotation; the rotation
      !      (Rayleigh-Ritz step) is the recommended companion: it reorders
      !      the filtered spwfs into the block's Ritz eigenvectors, which
      !      keeps the spenergy ordering meaningful for the pairing solve.
      !-------------------------------------------------------------------------

      use wavefunctions

      type(PotentialVector), intent(in) :: F
      integer, intent(in)        :: iteration
      integer                    :: si, B, N, iso, wg, j, i1
      integer                    :: k, nact, nkeep
      real(KIND=dp)              :: scale, shift, e_cut, emax_b, eps
      real(KIND=dp)              :: target, nrm, rsq
      real(KIND=dp), allocatable :: hpsi(:,:,:), u0(:,:,:), u1(:,:,:), u2(:,:,:)
      integer,       allocatable :: idx(:)

#if(USE_MPI > 0)
      call stp('Subroutine Evolve_chebyshev is not ready for MPI calculations.')
#endif

      call start_timer(T_evolution)

      d2h          = 0.0d0
      dispersions  = 0.0d0
      gradientnorm = 0.0d0

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Adaptive degree: the per-state settle target of the soft locking,
      ! from the Freitag-Spence inner-outer tolerances: the filter must
      ! contract each state's residual below (theta * ||Delta F||)^2, with
      ! ||Delta F|| the norm of the potential update of the previous SCF
      ! step. First call or frozen potentials give a vanishing target: no
      ! state settles and the full degree is applied.
      target = 0.0_dp
      if(chebyshev_adaptive .and. chebyshev_outer_res > 0.0_dp) then
        target = (chebyshev_theta*chebyshev_outer_res)**2
      endif

      si = 0
      do B=1,8
        N = HFBlocks(B) ; if(N.eq.0) cycle
        iso = -1        ; if(B.gt.4) iso = +1
        i1 = si + 1

        allocate(u0(mv,4,N), u1(mv,4,N), u2(mv,4,N), hpsi(mv,4,N), idx(N))

        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Spectral bounds of h restricted to this block's sector.
        call chebyshev_emax_block(F, B, iso, i1, iteration, emax_b)
        e_cut = -huge(1.0_dp)
        do wg=1,nwt
          if((wg <= nwn .and. iso < 0) .or. (wg > nwn .and. iso > 0)) then
            e_cut = max(e_cut, spenergies(wg))
          endif
        enddo
        if(e_cut == -huge(1.0_dp))                                             &
        &   call stp('Evolve_chebyshev: no spwfs found for this isospin; '//  &
        &            'the filter cutoff is undefined.', 'Evolve_chebyshev')
        e_cut = min(e_cut + 1.0_dp, emax_b - 1.0_dp)
        scale = 2.0_dp/(emax_b - e_cut)
        shift = -(emax_b + e_cut)/(emax_b - e_cut)

        u0 = HFpsi(:,:,i1:si+N)

        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! The Chebyshev recurrence u1 = T1 u0, u2 = 2 T1 u1 - u0, with
        ! T1 = scale*h + shift. All applications beyond the first are on
        ! the fly: the intermediate vectors are not stored spwfs.
        call apply_sphamil_hpsi(N,u0,hpsi,.not.store_derivatives)
        u1 = scale*hpsi + shift*u0

        if(chebyshev_adaptive) then
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! Soft locking: the recurrence runs only as long as the states
          ! still need it. A state whose residual met the target leaves the
          ! iteration; only the surviving states are carried through the
          ! remaining recurrence steps. The states' residuals are obtained
          ! for free from the applications of h the recurrence performs
          ! anyway.
          nact = N
          do k=1,N
            idx(k) = k
          enddo
          do j=2,chebyshev_degree
            if(nact == 0) exit
            call apply_sphamil_hpsi(nact,u1,hpsi,.true.)
            u2(:,:,:nact) = 2.0_dp*(scale*hpsi(:,:,:nact)                   &
            &                      + shift*u1(:,:,:nact)) - u0(:,:,:nact)
            nkeep = 0
            do k=1,nact
              wg  = spwf_map(i1+idx(k)-1)
              nrm = sum(u1(:,:,k)**2)*dv
              eps = sum(hpsi(:,:,k)*u1(:,:,k))*dv/nrm
              rsq = sum((hpsi(:,:,k) - eps*u1(:,:,k))**2)*dv/nrm
              if(rsq <= target) then
                HFpsi(:,:,i1+idx(k)-1) = u1(:,:,k)/sqrt(nrm)
                spenergies(wg)  = eps
                dispersions(wg) = rsq
                select case(pairingtype)
                case(0,1)
                  d2h = d2h + rho_can(wg)*rsq
                case(2)
                  d2h = d2h + rho_pairing(wg,wg)*rsq
                end select
              else
                nkeep = nkeep + 1
                idx(nkeep)    = idx(k)
                u0(:,:,nkeep) = u1(:,:,k)
                u1(:,:,nkeep) = u2(:,:,k)
              endif
            enddo
            nact = nkeep
          enddo
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! The survivors: renormalize and take their residuals.
          if(nact > 0) then
            do k=1,nact
              u1(:,:,k) = u1(:,:,k)/sqrt(sum(u1(:,:,k)**2)*dv)
              HFpsi(:,:,i1+idx(k)-1) = u1(:,:,k)
            enddo
            call apply_sphamil_hpsi(nact,u1,hpsi,.true.)
            do k=1,nact
              wg = spwf_map(i1+idx(k)-1)
              eps = sum(hpsi(:,:,k)*u1(:,:,k))*dv
              spenergies(wg)  = eps
              dispersions(wg) = sum((hpsi(:,:,k) - eps*u1(:,:,k))**2)*dv
              select case(pairingtype)
              case(0,1)
                d2h = d2h + rho_can(wg)*dispersions(wg)
              case(2)
                d2h = d2h + rho_pairing(wg,wg)*dispersions(wg)
              end select
            enddo
          endif
        else
          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! The recurrence scales each spwf by its amplification |T_m|,
          ! which differs by orders of magnitude between deep and frontier
          ! states: renormalize before the side effects.
          do j=1,N
            u1(:,:,j) = u1(:,:,j)/sqrt(sum(u1(:,:,j)**2)*dv)
          enddo
          HFpsi(:,:,i1:si+N) = u1

          ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
          ! Rayleigh quotients / residuals of the FILTERED spwfs: the
          ! occupations of the next iteration follow from these, and the
          ! stale pre-filter values would feed the pairing solve states
          ! the filter has just reshuffled.
          call apply_sphamil_hpsi(N,u1,hpsi,.true.)
          do j=1,N
            wg = spwf_map(i1+j-1)
            eps = sum(hpsi(:,:,j)*u1(:,:,j))*dv
            spenergies(wg)  = eps
            dispersions(wg) = sum((hpsi(:,:,j) - eps*u1(:,:,j))**2)*dv
            select case(pairingtype)
            case(0,1)
              d2h = d2h + rho_can(wg)*dispersions(wg)
            case(2)
              d2h = d2h + rho_pairing(wg,wg)*dispersions(wg)
            end select
          enddo
        endif
        deallocate(u0,u1,u2,hpsi,idx)
        si = si + N
      enddo

      d2h = d2h/(neutrons+protons)

      call orthonormalize

      call stop_timer(T_evolution)

    contains

    subroutine apply_sphamil_hpsi(N, x, hx, onthefly)
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Action of the single-particle hamiltonian on N mesh spinors of the
      ! block currently being filtered (F, the block's signs and isospin
      ! come from the host). onthefly recalculates the derivatives instead
      ! of using the stored ones - mandatory for the recurrence steps,
      ! whose vectors are not stored spwfs.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      integer, intent(in)        :: N
      real(KIND=dp), intent(in)  :: x(mv,4,N)
      real(KIND=dp), intent(out) :: hx(mv,4,N)
      logical, intent(in)        :: onthefly

      if(store_derivatives .and. .not. onthefly) then
        call apply_sphamil_block(N,x,hx,sx(:,i1),sy(:,i1),sz(:,i1),iso,        &
        &                          HFdpsi(:,:,:,i1:si+N),                      &
        &                          HFddpsi(:,:,:,i1:si+N),.false.,F)
      else
        call apply_sphamil_block_no_derivative_storage                         &
        &                         (N,x,hx,sx(:,i1),sy(:,i1),sz(:,i1),iso,      &
        &                          HFdpsi(:,:,:,1),HFddpsi(:,:,:,1),F)
      endif
    end subroutine apply_sphamil_hpsi

    end subroutine Evolve_chebyshev

    subroutine Evolve_cadm(F, iteration)
      !-------------------------------------------------------------------------
      ! Direct minimization of the energy over the spwf subspace (CADM):
      ! per SCF iteration, max_inner_iter steps of nonlinear conjugate
      ! gradient (Hestenes-Stiefel) on the occupied subspace at the FROZEN
      ! potential, each accepted through a backtracking search on the
      ! frozen-potential energy.
      !
      ! At frozen potentials the spwfs enter the energy only through the
      ! trace of h over the represented subspace,
      !   E_F = sum_wg <psi_wg | h(F) | psi_wg>,
      ! a function on the Grassmann manifold of the occupied subspace. Its
      ! Riemannian gradient is the horizontal residual
      !   grad = (1 - |psi><psi|) h |psi>,
      ! built from the same application of h that produces the
      ! spenergies/dispersions side effects - so one inner step costs one
      ! application of h over the full spwf set, trial included. The CG
      ! direction combines the gradient with the previous step transported
      ! by the horizontal projection (the gauge the orthonormalization
      ! re-introduces every step is projected out, not accumulated); a
      ! nonpositive <y,s> or a lost descent property restarts the
      ! recurrence at the steepest-descent direction (the IMTIME step). A
      ! rejected trial halves the step length; a fully failed search ends
      ! the inner loop with the last accepted state. E_F has an exact
      ! minimum at frozen potentials, which gives the strategy the fixed
      ! point at frozen potentials that the heavy ball lacks.
      !
      ! As side-effects, the code calculates, from the last ACCEPTED spwfs:
      !   (a) spenergies: the Rayleigh quotients <psi|h|psi>
      !   (b) dispersions: the residual norms ||h psi - eps psi||^2
      !   (c) d2h: the occupation-weighted sum of the residuals
      !   (d) gradientnorm: the root of the occupation-weighted residual sum
      ! cadm_happs accumulates the frozen-potential applications of h: one
      ! batch over the full spwf set per measurement.
      !
      ! Other notes:
      !   1. Serial only, like Evolve_graddesc/Evolve_momentum.
      !   2. The locking machinery is not used: all spwfs evolve every
      !      inner step.
      !-------------------------------------------------------------------------

      use wavefunctions

      type(PotentialVector), intent(in) :: F
      integer, intent(in)        :: iteration
      integer                    :: si, B, N, iso, i1, inner, attempt, nsteps
      logical                    :: accepted
      real(KIND=dp)              :: Ecur, Etry, lambda, lambda0, d2h0, gnorm0
      real(KIND=dp), allocatable :: hpsi(:,:,:), G(:,:), grad(:,:,:)
      real(KIND=dp), allocatable :: gradn(:,:,:), dir(:,:,:), Sold(:,:,:)
      real(KIND=dp), allocatable :: spen0(:), disp0(:)

#if(USE_MPI > 0)
      call stp('Subroutine Evolve_cadm is not ready for MPI calculations.')
#endif

      call start_timer(T_evolution)

      allocate(hpsi(mv,4,nwt_local), G(nwt,nwt), grad(mv,4,nwt_local))
      allocate(gradn(mv,4,nwt_local), dir(mv,4,nwt_local), Sold(mv,4,nwt_local))
      allocate(spen0(nwt), disp0(nwt))

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Measurement of the incoming state: the first gradient comes with it.
      ! The CG recurrence restarts at every SCF iteration: the potential has
      ! changed, so the previous curvature information belongs to another
      ! Hamiltonian.
      cadm_have_last = .false.
      call cadm_measure(.not.store_derivatives, hpsi, G, Ecur)
      call cadm_grad(hpsi, G, grad)
      Sold = HFpsi
      spen0 = spenergies ; disp0 = dispersions
      d2h0 = d2h ; gnorm0 = gradientnorm
      nsteps = 0

      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! The inner loop: CG steps on the frozen-potential problem.
      do inner=1,max_inner_iter
        call cadm_direction(grad, dir)
        ! One lambda unit moves the state as far as one IMTIME step: the
        ! horizontal direction's norm measures the gradient plus the
        ! within-subspace recombination the IMTIME step never makes.
        lambda0 = dt/hbar*sqrt(sum(dispersions)/(sum(grad**2)*dv))
        if(lambda0 <= 0.0_dp) exit
        accepted = .false.
        lambda = lambda0
        do attempt=0,cadm_backtracks
          HFpsi = Sold + lambda*dir
          call Orthonormalize
          call cadm_measure(.true., hpsi, G, Etry)
          if(Etry < Ecur) then
            accepted = .true.
            exit
          endif
          HFpsi  = Sold
          lambda = 0.5_dp*lambda
        enddo
        if(.not. accepted) then
          ! The direction is worthless at any step length: restore the
          ! last accepted state and its measurement, and stop the inner
          ! loop.
          spenergies = spen0 ; dispersions = disp0
          d2h = d2h0 ; gradientnorm = gnorm0
          exit
        endif
        ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
        ! Curvature pair of the accepted step, in ambient coordinates:
        ! projected on the next step's subspace at use.
        call cadm_grad(hpsi, G, gradn)
        if(.not. allocated(cadm_dlast)) then
          allocate(cadm_dlast(mv,4,nwt_local), cadm_glast(mv,4,nwt_local))
        endif
        cadm_dlast = lambda*dir
        cadm_glast = grad
        cadm_have_last = .true.
        grad = gradn
        Ecur = Etry
        Sold = HFpsi
        spen0 = spenergies ; disp0 = dispersions
        d2h0 = d2h ; gnorm0 = gradientnorm
        nsteps = nsteps + 1
      enddo

      print '(a,i5,a,i3,a,f6.3,a,es11.4,a,i8)', ' CADM it', iteration,        &
      &     ' steps', nsteps, '  lambda', lambda, '  E_F', Ecur,              &
      &     '  happs', cadm_happs

      deallocate(hpsi,G,grad,gradn,dir,Sold,spen0,disp0)

      call stop_timer(T_evolution)

    contains

    subroutine cadm_measure(onthefly, hout, Gout, merit)
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Frozen-potential measurement of the current HFpsi: one application
      ! of h over the full spwf set. Fills spenergies, dispersions, d2h and
      ! gradientnorm from the diagonal residuals, and the trace
      ! psi^dag h psi; optionally returns h|psi> and the Gram matrix
      ! psi^dag h psi (block-diagonal by symmetry).
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      logical, intent(in)          :: onthefly
      real(KIND=dp), intent(out), allocatable, optional :: hout(:,:,:)
      real(KIND=dp), intent(out), allocatable, optional :: Gout(:,:)
      real(KIND=dp), intent(out)   :: merit

      integer       :: B, N, j, k, wg
      real(KIND=dp) :: occ, eps, wsum
      real(KIND=dp), allocatable :: hb(:,:,:)

      d2h          = 0.0_dp
      dispersions  = 0.0_dp
      gradientnorm = 0.0_dp
      merit        = 0.0_dp
      wsum         = 0.0_dp
      if(present(hout)) then
        if(.not. allocated(hout)) allocate(hout(mv,4,nwt_local))
        hout = 0.0_dp
      endif
      if(present(Gout)) then
        if(.not. allocated(Gout)) allocate(Gout(nwt,nwt))
        Gout = 0.0_dp
      endif
      cadm_happs = cadm_happs + 1

      si = 0
      do B=1,8
        N = HFBlocks(B) ; if(N.eq.0) cycle
        iso = -1        ; if(B.gt.4) iso = +1
        i1 = si + 1
        allocate(hb(mv,4,N))
        call apply_sphamil_hpsi(N, HFpsi(:,:,i1:si+N), hb, onthefly)
        do j=1,N
          wg  = spwf_map(i1+j-1)
          eps = sum(HFpsi(:,:,si+j)*hb(:,:,j))*dv
          if(present(hout)) hout(:,:,si+j) = hb(:,:,j)
          if(present(Gout)) then
            do k=1,N
              Gout(si+k,si+j) = sum(HFpsi(:,:,si+k)*hb(:,:,j))*dv
            enddo
          endif
          hb(:,:,j) = hb(:,:,j) - eps*HFpsi(:,:,si+j)
          dispersions(wg) = sum(hb(:,:,j)**2)*dv
          select case(pairingtype)
          case(0,1)
            occ = rho_can(wg)
          case(2)
            occ = rho_pairing(wg,wg)
          end select
          d2h   = d2h + occ*dispersions(wg)
          wsum  = wsum + occ*dispersions(wg)
          merit = merit + eps
          spenergies(wg) = eps
        enddo
        deallocate(hb)
        si = si + N
      enddo
      d2h = d2h/(neutrons+protons)
      gradientnorm = sqrt(wsum)/(neutrons+protons)

    end subroutine cadm_measure

    subroutine cadm_grad(hin, Gin, gg)
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Riemannian gradient of the frozen-potential energy at the current
      ! HFpsi: the horizontal projection of h|psi>,
      !   grad_j = h psi_j - sum_k psi_k <psi_k|h|psi_j>,
      ! from the measurement's h|psi> and Gram matrix.
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      real(KIND=dp), intent(in)  :: hin(mv,4,nwt_local), Gin(nwt,nwt)
      real(KIND=dp), intent(out) :: gg(mv,4,nwt_local)

      integer :: B, N, j, k

      si = 0
      do B=1,8
        N = HFBlocks(B) ; if(N.eq.0) cycle
        do j=1,N
          gg(:,:,si+j) = hin(:,:,si+j)
          do k=1,N
            gg(:,:,si+j) = gg(:,:,si+j) - Gin(si+k,si+j)*HFpsi(:,:,si+k)
          enddo
        enddo
        si = si + N
      enddo
    end subroutine cadm_grad

    subroutine cadm_direction(gg, dd)
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! CG step direction: the Hestenes-Stiefel combination of the gradient
      ! and the previous step, both transported to the current subspace by
      ! the horizontal projection. A nonpositive <y,s> or a lost descent
      ! property restarts the recurrence at the steepest-descent direction
      ! (the IMTIME step).
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      real(KIND=dp), intent(in)  :: gg(mv,4,nwt_local)
      real(KIND=dp), intent(out) :: dd(mv,4,nwt_local)

      integer       :: j
      real(KIND=dp) :: beta, sy, yy
      real(KIND=dp), allocatable :: yt(:,:,:), st(:,:,:), dtr(:,:,:)

      if(.not. cadm_have_last) then
        dd = -dt/hbar*gg
        return
      endif
      allocate(yt(mv,4,nwt_local), st(mv,4,nwt_local), dtr(mv,4,nwt_local))
      call cadm_project(cadm_glast, yt)
      yt = gg - yt
      call cadm_project(cadm_dlast, st)
      sy = sum(st*yt)*dv
      yy = sum(yt*yt)*dv
      beta = 0.0_dp
      if(sy > 0.0_dp .and. yy > 0.0_dp) beta = sum(gg*yt)*dv/sy
      call cadm_project(cadm_dlast, dtr)
      dd = -gg + beta*dtr
      if(sum(gg*dd)*dv >= 0.0_dp) then
        ! Barzilai-Borwein fallback: the scalar step adapts to the observed
        ! curvature where the CG combination lost its descent property.
        if(sy > 0.0_dp .and. yy > 0.0_dp) then
          dd = -sy/yy*gg
        else
          dd = -dt/hbar*gg
        endif
      endif
      deallocate(yt,st,dtr)
    end subroutine cadm_direction

    subroutine cadm_project(x, px)
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Horizontal projection x -> (1 - |psi><psi|) x against the current
      ! spwf set: removes the gauge components the orthonormalization
      ! introduced into the stored pairs and directions.
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      real(KIND=dp), intent(in)  :: x(mv,4,nwt_local)
      real(KIND=dp), intent(out) :: px(mv,4,nwt_local)

      integer       :: i, j
      real(KIND=dp) :: c(nwt)

      do j=1,nwt
        do i=1,nwt
          c(i) = sum(HFpsi(:,:,i)*x(:,:,j))*dv
        enddo
        px(:,:,j) = x(:,:,j)
        do i=1,nwt
          px(:,:,j) = px(:,:,j) - c(i)*HFpsi(:,:,i)
        enddo
      enddo
    end subroutine cadm_project

    subroutine apply_sphamil_hpsi(N, x, hx, onthefly)
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Action of the single-particle hamiltonian on N mesh spinors of the
      ! block currently being minimized (F, the block's signs and isospin
      ! come from the host). onthefly recalculates the derivatives instead
      ! of using the stored ones - mandatory for the trial states, whose
      ! vectors are not stored spwfs.
      !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      integer, intent(in)        :: N
      real(KIND=dp), intent(in)  :: x(mv,4,N)
      real(KIND=dp), intent(out) :: hx(mv,4,N)
      logical, intent(in)        :: onthefly

      if(store_derivatives .and. .not. onthefly) then
        call apply_sphamil_block(N,x,hx,sx(:,i1),sy(:,i1),sz(:,i1),iso,        &
        &                          HFdpsi(:,:,:,i1:si+N),                      &
        &                          HFddpsi(:,:,:,i1:si+N),.false.,F)
      else
        call apply_sphamil_block_no_derivative_storage                         &
        &                         (N,x,hx,sx(:,i1),sy(:,i1),sz(:,i1),iso,      &
        &                          HFdpsi(:,:,:,1),HFddpsi(:,:,:,1),F)
      endif
    end subroutine apply_sphamil_hpsi

    end subroutine Evolve_cadm
    subroutine chebyshev_emax_block(F, b, iso, i1, iteration, emax)
      !-----------------------------------------------------------------------
      ! Upper spectral bound of h restricted to symmetry block b, by power
      ! iteration in the block's sector: the estimator of
      ! spectrum_count_blocks, warm-started across SCF iterations (the
      ! field changes slowly, so after the first call a handful of steps
      ! re-stabilizes the bound). The start vector is drawn from the
      ! deterministic xorshift64 stream - namespace 2^22+b, disjoint from
      ! the spectrum count's 2^20+s and 2^21+b - so the trajectory is
      ! reproducible under every compiler.
      ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      ! Input:
      !   F         - the mean-field potentials
      !   b, iso    - symmetry block and isospin
      !   i1        - global index of the block's first spwf (reflection signs)
      !   iteration - SCF iteration count (seeds the stream when 1)
      ! Output:
      !   emax      - the spectral maximum plus a safety margin
      !-----------------------------------------------------------------------
      use spectrum_count_module, only : deterministic_start, i64

      type(PotentialVector), intent(in) :: F
      integer, intent(in)          :: b, iso, i1, iteration
      real(KIND=dp), intent(out)   :: emax

      integer, parameter  :: npower_max  = 2000 ! Step ceiling
      integer, parameter  :: npower_cold = 50   ! Steps before stability counts (cold)
      integer, parameter  :: npower_warm = 5    ! ... warm start
      integer, parameter  :: nstable     = 5    ! Consecutive stable steps required
      real(KIND=dp), parameter :: emax_tol    = 1.0e-5_dp ! relative RQ stability
      real(KIND=dp), parameter :: emax_margin = 5.0_dp    ! Above the power iteration
      real(KIND=dp), parameter :: emax_safety = 0.005_dp  ! Fractional, on top of the margin

      real(dp)            :: v(mv,4), hv(mv,4)
      real(dp), allocatable, save :: dpr(:,:,:), ddpr(:,:,:)
$N3   real(dp), allocatable, save :: dddpr(:,:,:)
      integer             :: it, nstab, npower_min
      real(dp)            :: rq, rq_old
      logical             :: converged

      if(.not.allocated(dpr)) then
        allocate(dpr(mv,3,4), ddpr(mv,6,4))
$N3     allocate(dddpr(mv,10,4))
      endif
      if(.not.allocated(cheb_emax_warm)) then
        allocate(cheb_emax_warm(mv,4,8))
        cheb_emax_seeded = .false.
      endif

      if(.not. cheb_emax_seeded(b) .or. iteration <= 1) then
        call deterministic_start(ishft(1_i64,22) + b, mv, v)
        cheb_emax_seeded(b) = .true.
        npower_min = npower_cold
      else
        v = cheb_emax_warm(:,:,b)
        npower_min = npower_warm
      endif
      v = v/sqrt(sum(v*v)*dv)

      nstab      = 0
      rq_old     = huge(1.0_dp)
      rq         = 0.0_dp
      converged  = .false.
      do it=1,npower_max
        hv = apply_sphamil(v, dpr, ddpr,                                    &
$N3    &                            dddpr,                                  &
        &                  sx(:,i1), sy(:,i1), sz(:,i1), iso, .true., F)
        rq = sum(v*hv)*dv
        if(it > npower_min .and. abs(rq - rq_old) < emax_tol*abs(rq)) then
          nstab = nstab + 1
          if(nstab >= nstable) then
            converged = .true.
            exit
          endif
        else
          nstab = 0
        endif
        rq_old = rq
        v = hv/sqrt(sum(hv*hv)*dv)
      enddo
      if(.not. converged)                                                   &
      &   call stp('chebyshev_emax_block: the emax power iteration did '//  &
      &            'not stabilize within the step ceiling; the spectral '// &
      &            'bound would be unreliable.', 'chebyshev_emax_block')

      cheb_emax_warm(:,:,b) = v
      emax = rq + max(emax_margin, emax_safety*abs(rq))

    end subroutine chebyshev_emax_block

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
      integer, parameter  :: npower_min = 50    ! Iterations before stability counts
      integer, parameter  :: nstable    = 5     ! Consecutive stable steps required
      real(dp), parameter :: emax_tol = 1.0e-5_dp   ! relative RQ stability
      real(dp), parameter :: emin_margin = 15.0_dp  ! Below the input spectrum
      real(dp), parameter :: emax_margin = 5.0_dp   ! Above the power iteration
      real(dp), parameter :: emax_safety = 0.005_dp ! Fractional, on top of the margin

      integer               :: b, si, i1, iso, it, nstab
      real(dp), allocatable :: dpr(:,:,:), ddpr(:,:,:)
$N3   real(dp), allocatable :: dddpr(:,:,:)
      real(dp)              :: v(mv,4), hv(mv,4), emax, emin, lmin, rq
      real(dp)              :: count_est
      logical               :: converged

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
         ! block from the deterministic xorshift64 stream (namespace 2^21+b,
         ! disjoint from the probes' 2^20+s): unlike random_number, the
         ! stream is identical under every compiler, so the trajectory
         ! validated on one machine transfers to the others.
         ! The mesh top eigenvalues form near-degenerate clusters, so a
         ! fixed step count stalls BELOW the true maximum (observed:
         ! 80 steps short by 6.5 MeV on a 1052 MeV spectrum edge, Pb208
         ! 20^3) - and a too-tight bound destabilizes the Chebyshev
         ! recurrence into garbage counts. Iterate to relative stability
         ! over several consecutive steps instead: inside a near-degenerate
         ! cluster the Rayleigh quotient beats, and two consecutive values
         ! can agree while the iterate is still climbing (the LUCIA block-7
         ! divergence); the emax_margin covers the residual gap.
         call deterministic_start(ishft(1_i64,21) + b, mv, v)
         emax = 0.0_dp
         nstab = 0
         converged = .false.
         do it=1,npower_max
            hv  = count_apply_h(mv, v)
            rq  = sum(v*hv)
            if(it > npower_min .and. abs(rq - emax) < emax_tol*abs(rq)) then
               nstab = nstab + 1
               if(nstab >= nstable) then
                  emax = rq
                  converged = .true.
                  exit
               endif
            else
               nstab = 0
            endif
            emax = rq
            v   = hv / sqrt(sum(hv*hv))
         enddo
         emax = emax + max(emax_margin, emax_safety*abs(emax))
         if(.not. converged)                                             &
              &   call stp('spectrum_count_blocks: the emax power '//    &
              &            'iteration did not stabilize within the '//   &
              &            'step ceiling; the spectral bounds would be '//&
              &            'unreliable.', 'spectrum_count_blocks')

         ! The estimate is a state count: it must lie in (0, 4*mv), the
         ! dimension of the block's sector. A diverged Chebyshev
         ! recurrence (spectral bounds too tight, see the module header)
         ! produces garbage of arbitrary sign; converting it with
         ! ceiling would overflow the integer and the wrapped negative
         ! count, re-overflowing positive in the extra_blocks sum,
         ! reaches add_spwfs as a garbage array size (the LUCIA
         ! segfault). Fail loudly instead.
         ! The bound is printed BEFORE the count: a diverging block must
         ! reveal its bound and iteration count in the log (the LUCIA
         ! block-7 aborts were invisible here).
         print '(a,i0,a,f9.2,a,i0,a)', '  spectrum count, block ', b,       &
              &                 ': emax bound ', emax,                      &
              &                 ' MeV, stabilized after ', it, ' steps'
         flush(6)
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
      if(allocated(cheb_emax_warm)) deallocate(cheb_emax_warm)
      cheb_emax_seeded = .false.
    end subroutine clean_evolution
end module evolution
