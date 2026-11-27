!===============================================================================
! Fixed-block LOBPCG for the lowest eigenvalues of a mesh single-particle
! hamiltonian, per symmetry block of spectrum runs; see development item 007.
!
! The active subspace carries the states still above their tolerance:
! {X, R, P} per active state, with the converged (locked) vectors prefixing
! the basis as orthogonality constraints and frozen out of the search - the
! deflated Rayleigh-Ritz of Knyazev's locking variant. The locked vectors
! cost no h applications; one dense projected eigensolve per iteration
! (DGEMM + DSYEV); the preconditioner M enters through an optional
! procedure argument applying M^{-1} to one residual column (column index
! passed along, so the caller can use per-state parameters). Without it the
! residual block carries raw R and convergence is locally linear (Knyazev
! 2001); with it, the block carries M^{-1} R and the rate improves
! accordingly. Convergence when the residuals ||h x - theta x|| of all
! states are below the tolerance, uniformly over the block.
!
! The basis is orthonormalized (modified Gram-Schmidt over all its columns,
! in the dv-weighted mesh metric) BEFORE h acts on it, so the Ritz rotation
! keeps the new X dv-orthonormal and the residual identity
! ||hX||^2_dv - theta^2 is exact.
!
! States already below their tolerance deflate: they keep only their X
! column in the basis, so the search space is carried by the unconverged
! states.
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
  ! A state locks when its residual is this factor below its tolerance:
  ! a vector frozen at tolerance accuracy contaminates its near-degenerate
  ! partners at order residual/gap, which is fatal in the dense clusters
  ! near the cutoff (item 034).
  real(dp), parameter :: lobpcg_lock_factor = 0.01_dp
  ! Drop threshold of the MGS orthonormalization, relative to the unit
  ! mesh-metric norm of the basis vectors.
  real(dp), parameter :: orthonormalize_drop_tol = 1.0e-10_dp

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
  !   tolerance - uniform residual criterion on sqrt(||r||^2)
  ! Output:
  !   x         - the lowest-n eigenvectors, orthonormal, ascending theta
  !   thetas    - the Ritz eigenvalues
  !   residuals - the residual norms sqrt(dv ||h x||^2 - theta^2)
  !   iterations - optional: the iteration count at convergence
  ! Errors out (stp) at the iteration ceiling: the caller's overallocation
  ! covers the count, so non-convergence means the solve failed - no silent
  ! truncation of the spectrum.
  !-----------------------------------------------------------------------------
  subroutine lobpcg_solve(apply_h, mv, n, dv, x, tolerance, thetas, residuals, &
       &                 apply_m, cutoff, tail_tolerance, iterations)

    procedure(apply_h_interface)      :: apply_h
    procedure(apply_precond_interface), optional :: apply_m
    integer, intent(in)          :: mv, n
    real(dp), intent(in)         :: dv
    real(dp), intent(inout)      :: x(mv,4,n)
    real(dp), intent(in)         :: tolerance
    real(dp), intent(out)        :: thetas(n), residuals(n)
    ! Live two-tier criterion (item 034): with cutoff and tail_tolerance
    ! present, a state gets the loose tail tolerance as soon as its CURRENT
    ! Ritz value sits above the cutoff - the classification follows the
    ! solve, not the input spectrum. An input spectrum predicted below the
    ! cutoff but converging above it therefore relaxes mid-solve instead of
    ! stalling the uniform criterion.
    real(dp), intent(in), optional :: cutoff, tail_tolerance
    integer, intent(out), optional :: iterations

    real(dp), allocatable :: y(:,:,:), hy(:,:,:), g(:,:), c(:,:), work(:)
    real(dp), allocatable :: hx_store(:,:,:), p_store(:,:,:), wlock(:,:,:)
    real(dp), allocatable :: ynew(:,:)
    real(dp), allocatable :: xnew(:,:,:), hxnew(:,:,:)
    real(dp), allocatable :: pnew(:,:,:)
    real(dp), allocatable :: w(:)
    real(dp), allocatable :: tolerances(:)
    integer               :: m, ma, nlock, na, col, ja, k, it, lwork, info, np
    integer               :: act(n)
    logical               :: locked(n), lock

    external :: DSYEV

    if(mv <= 0) call stp('lobpcg_solve: mesh not initialized.',                  &
         &               'lobpcg_solve')
    if(n  <= 0) call stp('lobpcg_solve: empty block.', 'lobpcg_solve')
    if(present(cutoff) .neqv. present(tail_tolerance))                           &
         &   call stp('lobpcg_solve: cutoff and tail_tolerance go together.',    &
         &               'lobpcg_solve')

    ! Allocatable locals persist across calls (one call per symmetry block);
    ! reallocate for this block's mv and n.
    if(allocated(y)) deallocate(y, hy, hx_store, p_store, wlock, pnew,        &
         &                      xnew, hxnew)
    allocate(y(mv,4,3*n), hy(mv,4,3*n), hx_store(mv,4,n),                    &
         &   p_store(mv,4,n), wlock(mv,4,n), ynew(mv,4), pnew(mv,4,n),        &
         &   xnew(mv,4,n), hxnew(mv,4,n))
    y = 0.0_dp

    ! Cold start: every state active, none locked.
    na = n
    nlock = 0
    locked = .false.
    do k=1,n
       act(k) = k
    enddo

    do it=1, lobpcg_max_iter

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The basis: {X, hX} cold; afterwards the locked vectors prefix it as
       ! orthogonality constraints and the active states carry {X, R, P}.
       ! With a preconditioner the residual block carries M^{-1} R.
       ! Orthonormalized before h acts on it.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       if(it == 1) then
          y(:,:,1:n) = x
          do k=1,n
             y(:,:,n+k) = apply_h(mv, y(:,:,k))
          enddo
          m = 2*n
       else
          do k=1,nlock
             y(:,:,k) = wlock(:,:,k)
          enddo
          do ja=1,na
             k = act(ja)
             y(:,:,nlock+ja)       = x(:,:,k)
             y(:,:,nlock+na+ja)    = hx_store(:,:,k) - thetas(k)*x(:,:,k)
             if(present(apply_m)) then
                call apply_m(mv, y(:,:,nlock+na+ja), k, ynew)
                y(:,:,nlock+na+ja) = ynew
             endif
             y(:,:,nlock+2*na+ja)  = p_store(:,:,k)
          enddo
          ! Drop conjugate-direction columns whose norm collapsed: for a
          ! converged state the step is round-off noise, and normalizing
          ! it would inject junk into the basis (the original random-
          ! replacement disease, one channel over).
          np = 0
          do ja=1,na
             if(sqrt(dv*sum(y(:,:,nlock+2*na+ja)**2)) > 1.0e-8_dp) then
                np = np + 1
                y(:,:,nlock+2*na+np) = y(:,:,nlock+2*na+ja)
             endif
          enddo
          m = nlock + 2*na + np
       endif
       call orthonormalize_block(mv, m, dv, y)

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The action of h on the active block only: the active X columns are
       ! free (x is a rotation of the previous basis and hx_store of the
       ! previous hY by the SAME coefficient matrix, so h x = hx_store), the
       ! locked prefix is frozen, only R and P need applications. On the
       ! cold start hx_store is the hX block of the basis itself.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       if(it == 1) then
          do k=1,m
             hy(:,:,k) = apply_h(mv, y(:,:,k))
          enddo
          hx_store = hy(:,:,1:n)
       else
          do ja=1,na
             hy(:,:,nlock+ja) = hx_store(:,:,act(ja))
          enddo
          do k=nlock+na+1,m
             hy(:,:,k) = apply_h(mv, y(:,:,k))
          enddo
       endif

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The projected matrix G = Y^T hY over the active block; its lowest na
       ! Ritz pairs update X, the next na seed the next P.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ma = m - nlock
       if(allocated(g)) deallocate(g, c, w)
       allocate(g(ma,ma), c(ma,na), w(ma))
       call DGEMM('t','n', ma, ma, 4*mv, dv, y(:,:,nlock+1:m), 4*mv,           &
            &      hy(:,:,nlock+1:m), 4*mv, 0.0_dp, g, ma)
       lwork = -1 ; allocate(work(1))
       call DSYEV('V', 'U', ma, g, ma, w, work, lwork, info)
       lwork = int(work(1)) ; deallocate(work) ; allocate(work(lwork))
       call DSYEV('V', 'U', ma, g, ma, w, work, lwork, info)
       deallocate(work)
       if(info /= 0) call stp('lobpcg_solve: projected eigensolve '//          &
            &                 'failed.', 'lobpcg_solve')

       c = g
       call rotate_basis(mv, ma, na, y(:,:,nlock+1:m), c, xnew)
       ! h on the new X comes from the rotation of hY, so the residual
       ! identity ||hX||^2 - theta^2 is exact; it also seeds the next R.
       call rotate_basis(mv, ma, na, hy(:,:,nlock+1:m), c, hxnew)
       ! The conjugate directions come from the SAME lowest Ritz vectors,
       ! their residual and previous-step rows only: p = R C_R + P C_P.
       ! State-local by construction - no assignment by Ritz position,
       ! which chatters inside near-degenerate clusters (item 034).
       call rotate_basis(mv, na+np, na, y(:,:,nlock+na+1:m),                  &
            &            c(nlock+na+1:ma,1:na), pnew)
       do ja=1,na
          k = act(ja)
          x(:,:,k)        = xnew(:,:,ja)
          hx_store(:,:,k) = hxnew(:,:,ja)
          p_store(:,:,k)  = pnew(:,:,ja)
          thetas(k)       = w(ja)
       enddo

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! Residuals of the new X, and the convergence measure. The tier is
       ! recomputed each iteration from the current thetas (live two-tier);
       ! locked states keep the tier they locked at, their thetas frozen.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       if(present(cutoff)) then
          tolerances = merge(tolerance, tail_tolerance, thetas < cutoff)
       else
          if(.not. allocated(tolerances)) allocate(tolerances(n))
          tolerances = tolerance
       endif
       do ja=1,na
          k = act(ja)
          residuals(k) = sqrt(max(0.0_dp, dv*sum(hxnew(:,:,ja)**2)            &
           &                                      - thetas(k)**2))
       enddo

       print '(a,i0,a,es10.2)', ' LOBPCG iteration ', it,                      &
            &                ', max residual ', maxval(residuals(act(1:na)))

       ! Locking: a state that is comfortably below its tier's tolerance
       ! leaves the search for good, its vector frozen into the constraint
       ! block. Tail states (thetas above the cutoff) lock at their loose
       ! tier: they are judged by the straddle check, not refined further.
       do ja=1,na
          k = act(ja)
          if(present(cutoff)) then
             if(thetas(k) < cutoff) then
                lock = residuals(k) < lobpcg_lock_factor*tolerances(k)
             else
                lock = residuals(k) < tolerances(k)
             endif
          else
             lock = residuals(k) < tolerances(k)
          endif
          if(lock) locked(k) = .true.
       enddo
       col = na ; na = 0
       do ja=1,col
          k = act(ja)
          if(.not. locked(k)) then
             na = na + 1
             act(na) = k
          else
             nlock = nlock + 1
             wlock(:,:,nlock) = x(:,:,k)
          endif
       enddo
       if(na == 0) then
          if(present(iterations)) iterations = it
          return
       endif
       ! The worst normalized residual names the state that keeps the solve
       ! alive; only useful with the live two-tier criterion.
       if(present(cutoff)) then
          ja = maxloc(residuals(act(1:na)) / tolerances(act(1:na)), 1)
          k = act(ja)
          print '(a,i0,a,es10.2)', '   worst offender: state ', k,             &
               &                  ', residual ', residuals(k)
       endif

    enddo

    ! The per-state residual table of the last iteration, for diagnosis of
    ! non-converging solves (item 034): the identity residual against the
    ! direct norm ||hX - theta X||. A disagreement means the identity is
    ! stale, not the vector.
    do k=1,n
       ynew = apply_h(mv, x(:,:,k)) - thetas(k)*x(:,:,k)
       print '(a,i6,3es12.3)', ' lobpcg_solve diagnostic: ', k,                &
            &                 thetas(k), residuals(k),                         &
            &                 sqrt(dv*sum(ynew**2))
    enddo
    call stp('lobpcg_solve: the solve did not converge within the '//           &
         &   'iteration ceiling; the spwf set does not span the cutoff.',       &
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
  ! X Theta as mesh-spinor columns.
  !-----------------------------------------------------------------------------
  function state_times_theta(mv, n, x, thetas) result(xt)
    integer, intent(in)  :: mv, n
    real(dp), intent(in)  :: x(mv,4,n), thetas(n)
    real(dp)              :: xt(mv,4,n)

    integer :: k

    do k=1,n
       xt(:,:,k) = thetas(k)*x(:,:,k)
    enddo

  end function state_times_theta

  !-----------------------------------------------------------------------------
  ! A fresh random mesh spinor, seeded per column after the house pattern:
  ! reproducible, golden_diff-safe.
  !-----------------------------------------------------------------------------
  function random_state(mv, k) result(v)
    integer, intent(in)  :: mv, k
    real(dp)             :: v(mv,4)

    integer               :: s
    integer, allocatable  :: seed(:)
    real(dp)              :: u(mv,4)

    call random_seed(size=s)
    allocate(seed(s)) ; seed = 961 + k
    call random_seed(put=seed) ; deallocate(seed)
    call random_number(u)
    v = u / sqrt(sum(u*u))

  end function random_state

  !-----------------------------------------------------------------------------
  ! Modified Gram-Schmidt orthonormalization of m mesh-spinor columns in the
  ! dv-weighted mesh metric: y_i^T dv y_j = delta_ij.
  !-----------------------------------------------------------------------------
  subroutine orthonormalize_block(mv, m, dv, y)
    integer, intent(in)     :: mv
    real(dp), intent(in)    :: dv
    real(dp), intent(inout) :: y(mv,4,m)
    integer,  intent(inout) :: m

    real(dp) :: hn
    integer  :: k, j, k_live

    ! Modified Gram-Schmidt with dropping: a column whose projection
    ! against the live set collapses (nearly linearly dependent -- the
    ! residual or step of a converged state) is discarded instead of
    ! normalized into round-off noise; m returns the live count, with the
    ! live columns compacted to the front.
    k_live = 0
    do k=1,m
       do j=1,k_live
          y(:,:,k) = y(:,:,k) - dv*sum(y(:,:,j) * y(:,:,k)) * y(:,:,j)
       enddo
       hn = sqrt(dv*sum(y(:,:,k)**2))
       if(hn < orthonormalize_drop_tol) cycle
       k_live = k_live + 1
       y(:,:,k_live) = y(:,:,k)/hn
    enddo
    m = k_live

  end subroutine orthonormalize_block

end module spectrum_lobpcg_module
