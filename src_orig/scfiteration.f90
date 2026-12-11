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
module SCFiteration
!===============================================================================
! 
! This module is the central control center for the treatment of the evolution 
! of the mean-field potentials and densities from one iteration to the next. 
!
!===============================================================================

  use functional
  use densities
  use evolution, only : locking_treshold, diagsphamil
  use geninfo,   only : to_upper

  implicit none
  
  !-----------------------------------------------------------------------------
  ! Determine the SCF-evolution scheme
  !  'MEANFIELD'  => SCF iteration: update the potentials from the
  !                  densities (with potential preconditioning)
  !  'SPECTRUM'   => No updates of potentials/densities at all: evolve the
  !                  spwfs on frozen potentials to diagonalize h and grow
  !                  the spwf space to the spectrum cutoff.
  character(len=20) :: scfscheme = 'MEANFIELD'
  !-----------------------------------------------------------------------------
  ! Growth of the spwf space during scfscheme = 'SPECTRUM' (frozen-potential
  ! spectrum iteration). The spwf set is sized once, before the iteration:
  ! a Chebyshev count of the discretized spectrum below FermiEnergy +
  ! spectrum_ecut per symmetry block and isospin, plus an overallocation.
  !   spectrum_ecut > 0  : size the set up to that excitation energy in MeV
  !   spectrum_ecut <= 0  : no sizing at all
  !   spectrum_batch      : overallocation, in spwfs per symmetry block
  real(dp)  :: spectrum_ecut = -1.0
  integer   :: spectrum_batch = 5
  !-----------------------------------------------------------------------------
  ! Determine what to do with mixing of the potentials
  integer  :: mixingscheme = 0
  !-----------------------------------------------------------------------------
  ! Whitening of the mixing metric: the different components of the
  ! potentialvector (units, mesh sizes) are rescaled with their own
  ! root-mean-square before the mixing inproducts are taken, so that all
  ! components contribute comparably to the least-squares/secant problem.
  ! The scales are determined at the first mixing step and frozen: the
  ! Broyden corrections are only consistent within a fixed metric.
  logical  :: whitening = .false.
  real(dp) :: mixscale(32) = 1.0_dp
  real(dp) :: whitfloor    = 0.3_dp
  logical  :: mixscale_set = .false.
  ! Broyden correction pairs (u_k, v_k) representing the accumulated
  ! approximate inverse Jacobian, in whitened coordinates.
  type(PotentialVector), allocatable :: broyden_u(:), broyden_v(:)
  integer  :: broyden_ncorr = 0

contains

  subroutine readscfiteration(file_number)
    !---------------------------------------------------------------------------
    ! Read the namelist determining the SCF-update.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Input:
    !   file_number : optional integer. If present, read from (open) channel
    !                 with this number. If absent, read from STDIN.
    !---------------------------------------------------------------------------
    integer(dp), intent(in), optional   :: file_number   
#if(USE_MPI>0)
    integer                             :: mpi_err
#endif

    namelist /scfiteration/ preconfactor, mixingscheme,mixstepsize, memory, &
    &                       whitening, whitfloor, kerker_k0, scfscheme,    &
    &                       spectrum_ecut, spectrum_batch

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Only the very first MPI rank reads the input
    if(MPI_RANK.eq.0) then
      if(present(file_number)) then
        read (unit=file_number, nml=scfiteration)
      else
        read (unit=*, nml=scfiteration)
      endif

      ! Sanity checks
      scfscheme = to_upper(adjustl(scfscheme))
      select case(trim(scfscheme))
      case('MEANFIELD','SPECTRUM')
      case default
        call stp("Invalid scfscheme value : use 'MEANFIELD' or 'SPECTRUM'.")
      end select

      if(locking_treshold > 0 .and. trim(scfscheme) /= 'SPECTRUM') then
         call stp('Locking is not compatible with evolving potentials.')
      endif

      if(spectrum_ecut > 0 .and. trim(scfscheme) /= 'SPECTRUM') then
         call stp("Spectrum growth (spectrum_ecut) requires scfscheme = 'SPECTRUM'.")
      endif
      if(spectrum_batch < 1) then
         call stp('spectrum_batch must be at least 1.')
      endif
      if(mixingscheme < 0 .or. mixingscheme > 2) then
         call stp("Invalid mixingscheme value : use 0 (none), 1 (Anderson) or 2 (Broyden).")
      endif
    endif
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Broadcasting the MPI information
#if(USE_MPI > 0)
    call MPI_BCAST(preconfactor, 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(kerker_k0   , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(mixingscheme, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(mixstepsize , 1, MPI_REAL8  , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(memory      , 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(whitening   , 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(whitfloor   , 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(scfscheme   , len(scfscheme), MPI_CHARACTER, 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(spectrum_ecut, 1, MPI_REAL8 , 0, MPI_COMM_WORLD, mpi_err)
    call MPI_BCAST(spectrum_batch, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, mpi_err)
#endif
  
  end subroutine readscfiteration

  subroutine printscfiteration
    !---------------------------------------------------------------------------
    ! Print some info on the SCF-update.
    !---------------------------------------------------------------------------
    
    1 format(80('-'))
    2 format(' SCF iteration strategy: ',/, 2x, a30 )
    !3 format('   denmix= '            , f7.4)        
    4 format('   Preconfactor= '      , f7.4)
    5 format('   Kerker k0   = '      , f7.4)
    6 format('   Spectrum sized to Fermi + ', f6.2, ' MeV by Chebyshev count, overallocation ', i4, ' spwfs/block')
    7 format('   Mixing scheme = ', i2, ' (0=none, 1=Anderson, 2=Broyden)')
    8 format('   Mixing whitening: ', a3)

    print 1
    select case(trim(scfscheme))
    case('MEANFIELD')
      print 2, ' Potential preconditioning'
      print 4, preconfactor
      print 5, kerker_k0
      print 7, mixingscheme
      if(whitening) then
        print 8, 'YES'
      else
        print 8, ' NO'
      endif
    case('SPECTRUM')
      print 2, ' Frozen-potential spectrum'
      if(spectrum_ecut > 0) print 6, spectrum_ecut, spectrum_batch
    end select
  end subroutine printscfiteration

#if( $FAM == 0)
  function AndersonMixPotentials( iterates, updates, stepsize, Nsaved) result(F)
    !---------------------------------------------------------------------------
    ! Perform an Anderson Mixing step on the potential vectors to accelerate
    ! convergence. This particular implementation is based on the description
    ! in 
    ! 
    ! M. F. Herbst and A. Levitt, 
    ! A robust and efficient line search for self-consistent field iterations
    ! arXiv:2109.14018 (unpublished at the time of typing)
    ! 
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! For every self-consistent field iteration we write the starting = input
    ! potentialvector as F_n. The output of the iteration is then 
    !
    !                F(R(F_n))
    !
    ! where R(F_n) is the density-vector generated from an iteration, and F is  
    ! the potentialvector calculated from the density-vector R(F_n).
    ! Denoting further 
    !
    !         delta F_n = P^{-1} [ F(R(F_n)) - F_n ] 
    !
    ! where P^{-1} is the preconditioner acting on (the difference of) the 
    ! functional vectors.
    !
    ! This routine produces a new potential vector, built out of a linear 
    ! combinations of the past n previous updates.
    !
    !  F    = M_n + a^{-1} \sum_{i=1}^{n-1} beta_i M_i
    !  M_i  = F_i + alpha delta F_i 
    !
    ! where alpha is a step-size parameter, that MOCCa generally puts to 1.
    ! The beta_i are determined by an optimisation: 
    !
    !    || delta F_n + \sum_{i=1}^{n-1} beta_i [ delta F_(n-i) - delta F_n] ||
    !
    ! which yields the system of linear equations
    !
    !      A beta = b
    !
    ! with matrix 
    !   A_ij = <  delta F_(n-i) - delta F_n |  delta F_(n-j) - delta F_n >
    ! and rhs 
    !    b_i = - < delta F_n | delta F_(n-i) - delta F_n > 
    !
    ! Key to making this thing work is making sure the conditioning number of 
    ! the least-square problems. This means (i) not too much iterates and (ii)
    ! actively checking the conditioning number.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    ! Input:
    !   iterates: the potentialvectors that were the inputs at every iteration
    !             F_i, including the current one (F_n).
    !   updates : the updates produced by previous iterations,
    !              delta F_i, including the current one (delta F_n).
    !              NOTE: these are the proposed updates without any kind of
    !                    Anderson mixing, but WITH preconditioning applied
    !                    for ease of use. 
    !   stepsize: parameter for the size of the update, alpha in the equations
    !             above. Typically set to one.
    !   Nsaved  : number of updates already in memory
    ! Output: 
    !   F       : a new potentialvector, suited for starting the next iteration.
    !---------------------------------------------------------------------------
    
    type(Potentialvector), intent(in)  :: iterates(:), updates(:)
    real(KIND=dp), intent(in)          :: stepsize
    type(Potentialvector)              :: F
    integer, intent(in)                :: Nsaved

    type(PotentialVector), allocatable :: X(:)
    type(PotentialVector)              :: u1w
    integer                    :: N, info, i, j, lwork
    integer, allocatable       :: ipiv(:)
    real(KIND=dp), allocatable :: beta(:), A(:,:), Acopy(:,:), eigval(:), rhs(:)
    real(KIND=dp), allocatable :: work(:)
    real(KIND=dp)              :: cond
    
    N = min(size(iterates), Nsaved)
    
    if(N .eq. 1) then
      ! If the history is just a single iteration, just take that update
      F = iterates(1) + stepsize * updates(1)
      return
    endif
     
    allocate(beta(N-1)) ; beta = 0.0d0
    allocate(A(N-1,N-1)); A    = 0.0d0
    allocate(X(N-1))
    
    !---------------------------------------------------------------------------
    ! We introduce the shorthand 
    ! X(i) = delta F(n-i) - delta F(n)
    do i=1,N-1
      X(i) = updates(i+1) + (-1.0d0) * updates(1)
    enddo    

    !---------------------------------------------------------------------------
    ! Whitening of the mixing metric: rescale every component of the LS
    ! vectors with its own root-mean-square scale, so that the components
    ! with the largest amplitude do not dominate the inproducts wholesale.
    ! The coefficients beta are metric-independent: the linear combination
    ! below acts on the raw potential vectors as before.
    if(whitening) then
      call SetWhitening(updates(1))
      u1w = ScalePVector(updates(1), mixscale)
      do i=1,N-1
        X(i) = ScalePVector(X(i), mixscale)
      enddo
    else
      u1w = updates(1)
    endif

    !---------------------------------------------------------------------------
    ! We build the complete matrix of the linear system
    do i=1,N-1
      do j=i,N-1
        A(i,j) = PVectorInproduct(X(i), X(j))
        A(j,i) = A(i,j)
      enddo
    enddo  
    Acopy = A

    !---------------------------------------------------------------------------
    ! Then, we investigate the condition number of the matrix A.
    ! Since this matrix is not big (N ~ 10 at most) and symmetric, we don't mess
    ! around with sophisticated methods 
    allocate(eigval(N-1))    
    lwork = 100 !3*(N-1) - 1
    allocate(Work(lwork))
    ! We simply diagonalize the matrix...
    call DSYEV( 'V', 'U', N-1, Acopy, N-1, eigval, work, lwork,info)

    if(info .ne. 0) then
      print *, 'Problem with call to DSYEV in AndersonMixPotentials'
      print *, 'INFO = ', info      
      stop
    endif
    deallocate(work)
    !... and calculate the condition number directly
    cond = sqrt(eigval(N-1))/sqrt(eigval(1))
    print *, 'condition number of A', cond, eigval(N-1), eigval(1)
    print *, '2x2 submatrix', A(1,1:2)
    print *, '2x2 submatrix', A(2,1:2)
    !
    ! MAYBE DO SOMETHING WITH THIS INFORMATION?
    !
    !---------------------------------------------------------------------------
    ! And then we solve the linear system: 
    allocate(rhs(N-1)) ; rhs = 0.0d0  
    do i=1,N-1
      rhs(i) = - PVectorInproduct(X(i), u1w)
    enddo
    
    allocate(Ipiv(N-1))
    allocate(work(1))
    call dsysv ('U', N-1, 1, A, N-1, ipiv, rhs, N-1, work, -1,info)
    lwork = int(work(1)) ; deallocate(work) ; allocate(work(lwork))
    call dsysv ('U', N-1, 1, A, N-1, ipiv, rhs, N-1, work, lwork,info)
    
    if(info .ne. 0) then
      print *, 'Problem with call to DSYSV in AndersonMixPotentials'
      print *, 'INFO = ', info      
      stop
    endif
    
    print *, 'MIXCOEFFS', rhs
    
    !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! rhs now contains the solution to the linear system, i.e. the mixing 
    ! values beta_i.
    F = iterates(1) +  stepsize * updates(1)
    do i=1,N-1
      F = F +               rhs(i) * (iterates(i+1) + (-1.0d0) * iterates(1)) &
       &    +   stepsize * (rhs(i) * (updates(i+1)  + (-1.0d0) * updates(1)))
    enddo

    return 
  end function AndersonMixPotentials

  subroutine SetWhitening(f)
    !---------------------------------------------------------------------------
    ! Fix the whitening scales of the potentialvector components from the
    ! root-mean-square of the first residual seen. Frozen afterwards: the
    ! Broyden corrections are only consistent within a fixed metric.
    !---------------------------------------------------------------------------
    type(PotentialVector), intent(in) :: f

    integer :: k
    real(KIND=dp) :: rms(32), rmsmax

    if(mixscale_set) return
    rms = PVectorComponentRMS(f)
    rmsmax = maxval(rms)
    mixscale = 1.0_dp
    if(rmsmax > 0.0_dp) then
      do k=1,32
        mixscale(k) = 1.0_dp/max(rms(k), whitfloor*rmsmax)
      enddo
    endif
    mixscale_set = .true.
  end subroutine SetWhitening

  function BroydenMixPotentials( iterates, updates, stepsize, Nsaved) result(F)
    !---------------------------------------------------------------------------
    ! Broyden mixing of the potential vectors: a rank-one (inverse secant)
    ! approximation of the Jacobian of the (preconditioned) SCF map,
    ! accumulated over the iterations in the spirit of
    !
    ! D. D. Johnson, PRB 38, 12807 (1988).
    !
    ! With f_n = updates(1) the current residual, the mixing step is
    !
    !    F_{n+1} = F_n - B f_n ,   B = -stepsize*1 + sum_k u_k v_k^T
    !
    ! where the correction pair of each completed step k follows from the
    ! secant condition B Df = DF:
    !
    !    u_k = DF - B_prev Df ,   v_k = Df / (Df.Df) ,
    !
    ! with Df = f_n - f_{n-1} and DF = F_n - F_{n-1} taken from the stored
    ! history. With whitening, all of this happens in the rescaled
    ! coordinates and the step is transformed back afterwards; the history
    ! is a limited window of `memory` corrections.
    !
    ! Input:
    !   iterates: the potentialvectors that were the inputs at every
    !             iteration F_i, including the current one (F_n).
    !   updates : the (preconditioned) residuals f_i = P^-1[F(R(F_i)) - F_i],
    !             including the current one.
    !   stepsize: the mixing parameter alpha.
    !   Nsaved  : number of updates already in memory.
    ! Output:
    !   F       : a new potentialvector, suited for starting the next
    !             iteration.
    !---------------------------------------------------------------------------
    type(Potentialvector), intent(in)  :: iterates(:), updates(:)
    real(KIND=dp), intent(in)          :: stepsize
    type(PotentialVector)              :: F
    integer, intent(in)                :: Nsaved

    type(PotentialVector) :: fw, step_w, dfw, dfw_step, ucor
    integer :: N, k
    real(KIND=dp) :: dfnorm

    N = min(size(iterates), Nsaved)

    if(whitening) call SetWhitening(updates(1))
    fw = updates(1)
    if(whitening) fw = ScalePVector(updates(1), mixscale)

    if(N .eq. 1) then
      F = iterates(1) + stepsize * updates(1)
      return
    endif

    !---------------------------------------------------------------------------
    ! The correction of the last completed step, from the secant condition
    ! on the history pair (f_n - f_{n-1}, F_n - F_{n-1}).
    if(whitening) then
      dfw = ScalePVector(updates(1) + (-1.0_dp)*updates(2), mixscale)
      dfw_step = ScalePVector(iterates(1) + (-1.0_dp)*iterates(2), mixscale)
    else
      dfw = updates(1) + (-1.0_dp)*updates(2)
      dfw_step = iterates(1) + (-1.0_dp)*iterates(2)
    endif
    dfnorm = PVectorInproduct(dfw, dfw)
    if(dfnorm > 0.0_dp) then
      ucor = dfw_step + stepsize * dfw
      do k=1,broyden_ncorr
        ucor = ucor + (-1.0_dp)*PVectorInproduct(broyden_v(k), dfw)*broyden_u(k)
      enddo
      call AppendBroydenCorrection(ucor, (1.0_dp/dfnorm)*dfw)
    endif

    !---------------------------------------------------------------------------
    ! The Broyden step, applied in the whitened coordinates ...
    step_w = stepsize * fw
    do k=1,broyden_ncorr
      step_w = step_w + (-1.0_dp)*PVectorInproduct(broyden_v(k), fw)*broyden_u(k)
    enddo
    ! ... and transformed back.
    F = iterates(1) + ScalePVector(step_w, 1.0_dp/mixscale)

    return 
  end function BroydenMixPotentials

  subroutine AppendBroydenCorrection(u, v)
    !---------------------------------------------------------------------------
    ! Store a rank-one correction pair of the Broyden inverse, dropping the
    ! oldest one once the window of `memory` corrections is full.
    !---------------------------------------------------------------------------
    type(PotentialVector), intent(in) :: u, v

    integer :: k

    if(.not. allocated(broyden_u)) then
      allocate(broyden_u(max(memory,1)), broyden_v(max(memory,1)))
      broyden_ncorr = 0
    endif
    if(broyden_ncorr == max(memory,1)) then
      do k=1,max(memory,1)-1
        broyden_u(k) = broyden_u(k+1)
        broyden_v(k) = broyden_v(k+1)
      enddo
      broyden_ncorr = max(memory,1) - 1
    endif
    broyden_ncorr = broyden_ncorr + 1
    broyden_u(broyden_ncorr) = u
    broyden_v(broyden_ncorr) = v
  end subroutine AppendBroydenCorrection
#endif
end module
