!===============================================================================
! Fixed-block LOBPCG for the lowest eigenvalues of a mesh single-particle
! hamiltonian, per symmetry block of spectrum runs; see development item 007.
!
! The subspace has dimension exactly n (the block's spwf count, from the
! Chebyshev count) with the basis {X, R, P}: X the current eigenvector
! approximations, R = hX - X Theta the residuals, P the previous step
! directions (state-local: each state's own residual and previous step
! carried through the same Ritz columns that rotate X). One dense
! projected eigensolve per iteration (DGEMM + DSYEV); the preconditioner M
! enters through an optional procedure argument applying M^{-1} to one
! residual column (column index passed along, so the caller can use
! per-state parameters). Without it the residual block carries raw R and
! convergence is locally linear (Knyazev 2001); with it, the block carries
! M^{-1} R and the rate improves accordingly.
!
! The basis is orthonormalized (modified Gram-Schmidt over all its columns,
! in the dv-weighted mesh metric) BEFORE h acts on it, so the Ritz rotation
! keeps the new X dv-orthonormal and the projected problem is the standard
! one. A column whose post-orthogonalization norm falls below
! orthonormalize_drop_tol is replaced by a fresh random spinor: this covers
! the residual of a converged state (round-off noise) AND the hX column of
! a warm start that already contains eigenvector-quality states, where
! h x_k is parallel to x_k to round-off and the surviving remainder has
! norm ~ eps*|theta|. Without the repair such a column is renormalized
! from its round-off component along x_k, the basis is non-orthonormal by
! construction, and the standard eigensolve on it returns Ritz values
! outside the true spectrum - one broken iteration poisons the solve.
!
! The X-block shortcut hy = hx_store (h on the new X comes from the Ritz
! rotation of hY by the same coefficient matrix) is valid only while X
! stays orthonormal through the MGS pass; the basis repair and the
! X-orthonormality check guard exactly that condition, and h is recomputed
! on the X block whenever it is violated.
!
! Residuals are computed directly as ||h x - theta x||: the equivalent
! identity sqrt(||hX||^2 - theta^2) cancels catastrophically for deep
! states (|theta| >> 1) and its max(0,...) clip can report a spurious
! exact-zero residual, i.e. silent false convergence.
!
! The application of h is supplied as a procedure argument, so this module
! is self-contained: the spectrum driver passes apply_sphamil with the
! block's reflection signs and the frozen potentials, a unit test a
! standalone operator. h preserves the block's symmetry sector by
! construction, so the projected matrix is symmetric and every basis
! vector stays in-sector - no symmetrization of basis states.
!
! Serial: spectrum runs are not MPI-ready (item 007); the caller keeps
! the serial-only guard.
!===============================================================================
module spectrum_lobpcg_module

  use compilation, only : dp
  use geninfo,     only : stp, dv

  implicit none

  private
  public :: lobpcg_solve

  integer, parameter :: lobpcg_max_iter = 200   ! Iteration ceiling of the solve
  ! Post-orthogonalization norm below which a basis column is replaced by a
  ! fresh random spinor; eps*|theta| of a round-off-parallel hX column sits
  ! orders of magnitude below it for any physically reachable |theta|.
  real(dp), parameter :: orthonormalize_drop_tol = 1.0e-10_dp
  ! X-block orthonormality defect above which the hy = hx_store shortcut is
  ! refused and h is recomputed on the X block.
  real(dp), parameter :: x_orth_defect_tol = 1.0e-10_dp

  ! Distinct seed per random_state call: the same column index must draw a
  ! different vector in every iteration and warm-restart round.
  integer, save :: random_state_calls = 0

  abstract interface
     !-------------------------------------------------------------------------
     ! Apply h to m mesh spinors, each of the form (mv,4); common symmetry
     ! properties per block and isospin are the caller's business.
     !-------------------------------------------------------------------------
     function apply_h_interface(mv, x) result(hx)
       import dp
       integer, intent(in)  :: mv
       real(dp), intent(in) :: x(mv,4)
       real(dp)             :: hx(mv,4)
     end function apply_h_interface
  end interface

  abstract interface
     !-------------------------------------------------------------------------
     ! Apply M^{-1} to one mesh spinor (the residual of state k); the column
     ! index lets the caller use per-state parameters.
     !-------------------------------------------------------------------------
     subroutine apply_precond_interface(mv, r, k, mr)
       import dp
       integer, intent(in)  :: mv, k
       real(dp), intent(in) :: r(mv,4)
       real(dp), intent(out):: mr(mv,4)
     end subroutine apply_precond_interface
  end interface

contains

  !-----------------------------------------------------------------------------
  ! Solves for the n lowest eigenpairs of h in the block by fixed-block LOBPCG.
  ! The mesh integration weight dv enters only in the projected matrix and
  ! the residual norms, so thetas and residuals carry energy units and the
  ! residual norm matches the locking criterion ||r||^2 < locking_treshold.
  !-----------------------------------------------------------------------------
  ! Input:
  !   apply_h   - applies h to one mesh spinor (see apply_h_interface)
  !   apply_m   - optional: applies M^{-1} to one residual column (see
  !               apply_precond_interface); absent means M = identity
  !   mv        - mesh-spinor dimension
  !   n         - subspace dimension: the block's spwf count
  !   dv        - mesh integration weight
  !   x         - initial guesses, (mv,4,n)
  !   tolerance - residual criterion on sqrt(||r||^2) for states without
  !               their own entry in tolerances
  ! Output:
  !   x         - the lowest-n eigenvectors, orthonormal, ascending theta
  !   thetas    - the Ritz eigenvalues
  !   residuals - the residual norms ||h x - theta x||
  !   iterations - optional: the iteration count at convergence
  ! Errors out (stp) at the iteration ceiling: the caller's overallocation
  ! covers the count, so non-convergence means the solve failed - no silent
  ! truncation of the spectrum.
  !-----------------------------------------------------------------------------
  subroutine lobpcg_solve(apply_h, mv, n, dv, x, tolerance, thetas, residuals, &
       &                 apply_m, tolerances, iterations)

    procedure(apply_h_interface)      :: apply_h
    procedure(apply_precond_interface), optional :: apply_m
    integer, intent(in)          :: mv, n
    real(dp), intent(in)         :: dv
    real(dp), intent(inout)      :: x(mv,4,n)
    real(dp), intent(in)         :: tolerance
    real(dp), intent(out)        :: thetas(n), residuals(n)
    ! Per-state residual criteria: states the caller does not need converged
    ! (the overallocated block tail above the cutoff) get a loose one, so
    ! their slow tail convergence cannot stall the block; the same value
    ! decides when the state's residual column counts as noise and is
    ! replaced by a fresh random spinor.
    real(dp), intent(in), optional :: tolerances(n)
    integer, intent(out), optional :: iterations

    real(dp), allocatable :: y(:,:,:), hy(:,:,:), g(:,:), c(:,:), work(:)
    real(dp), allocatable :: hx_store(:,:,:), p_store(:,:,:), r_store(:,:,:)
    real(dp), allocatable :: ynew(:,:), xov(:,:)
    real(dp), allocatable :: w(:), tolv(:)
    logical, allocatable  :: replaced(:)
    real(dp)              :: defect
    integer               :: m, k, it, lwork, info
    logical               :: x_broken

    external :: DSYEV

    if(mv <= 0) call stp('lobpcg_solve: mesh not initialized.',                  &
         &               'lobpcg_solve')
    if(n  <= 0) call stp('lobpcg_solve: empty block.', 'lobpcg_solve')

    allocate(tolv(n))
    if(present(tolerances)) then
       tolv = tolerances
    else
       tolv = tolerance
    endif

    ! Allocatable locals persist across calls (one call per symmetry block);
    ! reallocate for this block's mv and n.
    if(allocated(y)) deallocate(y, hy, hx_store, p_store, r_store)
    allocate(y(mv,4,3*n), hy(mv,4,3*n), hx_store(mv,4,n),                    &
         &   p_store(mv,4,n), r_store(mv,4,n), ynew(mv,4), xov(n,n),         &
         &   replaced(3*n))
    y = 0.0_dp

    do it=1, lobpcg_max_iter

       m = merge(3*n, 2*n, it > 2)

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The basis: {X, hX} cold, {X, R} at it = 2 (no P exists yet), and
       ! {X, R, P} from it = 3 on - P = R would duplicate the R block,
       ! since R is recomputed from the same x and thetas. With a
       ! preconditioner the residual block carries M^{-1} R. A state whose
       ! residual already meets its own criterion contributes a round-off
       ! residual column; it is replaced by a fresh random spinor, while its
       ! state-local P column is kept (it still carries direction).
       ! Orthonormalized before h acts on it; degenerate columns are
       ! repaired inside the orthonormalization.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       if(it == 1) then
          y(:,:,1:n) = x
          do k=1,n
             y(:,:,n+k) = apply_h(mv, y(:,:,k))
          enddo
       else
          y(:,:,1:n)     = x
          y(:,:,n+1:2*n) = r_store
          if(it > 2) y(:,:,2*n+1:3*n) = p_store
          do k=1,n
             if(residuals(k) < tolv(k)) y(:,:,n+k) = random_state(mv, k)
          enddo
          if(present(apply_m)) then
             do k=n+1,2*n
                call apply_m(mv, y(:,:,k), k-n, ynew)
                y(:,:,k) = ynew
             enddo
          endif
       endif

       ! Is the X block orthonormal before the MGS pass? If not, the pass
       ! modifies the X columns and the hx_store shortcut below is invalid
       ! (its h belongs to the pre-MGS x) - h must be recomputed on them.
       ! The same holds when the MGS repair replaces an X column.
       call block_overlap(mv, n, dv, y, xov)
       do k=1,n
          xov(k,k) = xov(k,k) - 1.0_dp
       enddo
       defect = maxval(abs(xov))
       x_broken = defect > x_orth_defect_tol

       call orthonormalize_block(mv, m, dv, y, replaced)
       x_broken = x_broken .or. any(replaced(1:n))

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The action of h on the whole basis. The X block is free while x is
       ! a rotation of the previous orthonormal basis and hx_store of the
       ! previous hY by the SAME coefficient matrix: h x = hx_store. If the
       ! MGS pass modified the X block, that identity is broken and h is
       ! recomputed on it - a stale hx_store here is self-sustaining (it is
       ! rotated forward forever) and turns one bad iteration into
       ! permanent garbage.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       if(it > 1 .and. x_broken) then
          do k=1,n
             hy(:,:,k) = apply_h(mv, y(:,:,k))
          enddo
       else if(it > 1) then
          hy(:,:,1:n) = hx_store
       endif
       do k=merge(n+1, 1, it > 1 .and. .not. x_broken), m
          hy(:,:,k) = apply_h(mv, y(:,:,k))
       enddo

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The projected matrix G = Y^T hY and its lowest 2n Ritz pairs: the
       ! first n update X, the next n seed the next P.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       if(allocated(g)) deallocate(g, c, w)
       allocate(g(m,m), c(m,n), w(m))
       call DGEMM('t','n', m, m, 4*mv, dv, y, 4*mv, hy, 4*mv,                   &
            &      0.0_dp, g, m)
       lwork = -1 ; allocate(work(1))
       call DSYEV('V', 'U', m, g, m, w, work, lwork, info)
       lwork = int(work(1)) ; deallocate(work) ; allocate(work(lwork))
       call DSYEV('V', 'U', m, g, m, w, work, lwork, info)
       deallocate(work)
       if(info /= 0) call stp('lobpcg_solve: projected eigensolve '//           &
            &                 'failed.', 'lobpcg_solve')

       c(1:m,1:n) = g(1:m,1:n)
       call rotate_basis(mv, m, n, y, c, x)
       thetas = w(1:n)
       ! h on the new X comes from the rotation of hY, so hx_store is h x
       ! to round-off; it seeds the next residual block.
       call rotate_basis(mv, m, n, hy, c, hx_store)

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! Residuals of the new X, computed directly as r = h x - theta x:
       ! the identity sqrt(||hX||^2 - theta^2) cancels catastrophically for
       ! deep states and its clip can report a spurious zero. r_store is
       ! the next iteration's R block, so this is the only place the
       ! residual is ever formed.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       do k=1,n
          r_store(:,:,k) = hx_store(:,:,k) - thetas(k)*x(:,:,k)
          residuals(k)   = sqrt(dv*sum(r_store(:,:,k)**2))
       enddo
       ! State-local conjugate directions: each state's P is its own
       ! residual and previous step carried forward through the SAME Ritz
       ! columns that rotate X, p = R C_R + P C_P. Never a Ritz-position
       ! assignment: the position-indexed vectors rotate arbitrarily inside
       ! near-degenerate clusters, and the iteration map chatters instead
       ! of contracting there. At it = 1 there is no previous step: P is
       ! the state's own residual.
       if(it == 1) then
          p_store = r_store
       else
          call rotate_basis(mv, m-n, n, y(:,:,n+1:m), c(n+1:m,1:n),             &
               &            p_store)
       endif

       print '(a,i0,a,es10.2)', ' LOBPCG iteration ', it,                       &
            &                  ', max residual ', maxval(residuals)
       if(all(residuals < tolv)) then
          if(present(iterations)) iterations = it
          return
       endif

    enddo

    call stp('lobpcg_solve: the solve did not converge within the '//           &
         &   'iteration ceiling; the block solve failed numerically.',          &
         &   'lobpcg_solve')

  end subroutine lobpcg_solve

  !-----------------------------------------------------------------------------
  ! Rotates the basis y by the coefficient columns c: x = y c.
  !-----------------------------------------------------------------------------
  subroutine rotate_basis(mv, m, n, y, c, x)
    integer, intent(in)  :: mv, m, n
    real(dp), intent(in)  :: y(mv,4,m), c(m,n)
    real(dp), intent(out) :: x(mv,4,n)

    call DGEMM('n','n', 4*mv, n, m, 1.0_dp, y, 4*mv, c, m, 0.0_dp, x, 4*mv)

  end subroutine rotate_basis

  !-----------------------------------------------------------------------------
  ! The dv-weighted Gram matrix of the first n basis columns.
  !-----------------------------------------------------------------------------
  subroutine block_overlap(mv, n, dv, y, s)
    integer, intent(in)  :: mv, n
    real(dp), intent(in) :: dv, y(mv,4,n)
    real(dp), intent(out):: s(n,n)

    call DGEMM('t','n', n, n, 4*mv, dv, y, 4*mv, y, 4*mv, 0.0_dp, s, n)

  end subroutine block_overlap

  !-----------------------------------------------------------------------------
  ! A fresh random mesh spinor: reproducible per call (a module counter
  ! advances the seed), golden_diff-safe, and distinct across the
  ! iterations and warm-restart rounds that hit the same column.
  !-----------------------------------------------------------------------------
  function random_state(mv, k) result(v)
    integer, intent(in)  :: mv, k
    real(dp)             :: v(mv,4)

    integer               :: s
    integer, allocatable  :: seed(:)
    real(dp)              :: u(mv,4)

    random_state_calls = random_state_calls + 1
    call random_seed(size=s)
    allocate(seed(s)) ; seed = 961 + 7919*random_state_calls + k
    call random_seed(put=seed) ; deallocate(seed)
    call random_number(u)
    v = u / sqrt(sum(u*u))

  end function random_state

  !-----------------------------------------------------------------------------
  ! Modified Gram-Schmidt orthonormalization of m mesh-spinor columns in the
  ! dv-weighted mesh metric: y_i^T dv y_j = delta_ij. A column whose
  ! post-orthogonalization norm falls below orthonormalize_drop_tol carries
  ! no direction of its own (round-off remainder of a converged state's
  ! residual, or of an hX parallel to its own X in a warm start); it is
  ! replaced by a fresh random spinor, orthogonalized against the columns
  ! before it. replaced(k) flags each such repair, so the caller knows the
  ! basis columns are not the ones h acted on.
  !-----------------------------------------------------------------------------
  subroutine orthonormalize_block(mv, m, dv, y, replaced)
    integer, intent(in)     :: mv, m
    real(dp), intent(in)    :: dv
    real(dp), intent(inout) :: y(mv,4,m)
    logical, intent(out)    :: replaced(m)

    real(dp) :: hn
    integer  :: k, j

    do k=1,m
       do j=1,k-1
          y(:,:,k) = y(:,:,k) - dv*sum(y(:,:,j) * y(:,:,k)) * y(:,:,j)
       enddo
       hn = sqrt(dv*sum(y(:,:,k)**2))
       if(hn < orthonormalize_drop_tol) then
          y(:,:,k) = random_state(mv, k)
          do j=1,k-1
             y(:,:,k) = y(:,:,k) - dv*sum(y(:,:,j) * y(:,:,k)) * y(:,:,j)
          enddo
          hn = sqrt(dv*sum(y(:,:,k)**2))
          if(hn < orthonormalize_drop_tol)                                 &
               &   call stp('orthonormalize_block: degenerate basis '//    &
               &                'column cannot be repaired.',              &
               &                'orthonormalize_block')
          replaced(k) = .true.
       else
          replaced(k) = .false.
       endif
       y(:,:,k) = y(:,:,k) / hn
    enddo

  end subroutine orthonormalize_block

end module spectrum_lobpcg_module
