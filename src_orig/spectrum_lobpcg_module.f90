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
! Deflation: a state whose deflated residual meets a fraction of its own
! tolerance AND of the strict baseline tolerance is locked - it leaves the active subspace
! and its Ritz vector joins a constraint block that prefixes the blocked
! CGS2 pass. The deflated residual - with the state's components along the
! constraint columns projected out - is the criterion because those
! components are the constraints' own locking error: <y_c, r> = <r_c, x>
! for a state orthogonal to the constraints, so they are invisible to the
! deflated iteration and freeze the full residual at the constraints'
! error level (the Evolve_spectrum precedent, item 009). Locking judges
! the deflated residual at a fraction of the criterion (default
! lobpcg_lock_fraction_default, overridable per call), so that
! floor stays far below every state's honest criterion; the residuals
! reported to the caller are the honest full ones. The strict floor
! matters: a loosely-converged state (residual near
! a loose tail tolerance) is a mixture of nearby true eigenvectors, and
! freezing it as a constraint removes those components from the search
! space of the states still to be converged. The active basis is
! orthogonal to the constraints by construction, so the projected problem
! is h restricted to their orthogonal complement and the locked states
! cost no further basis columns, h applications, or projected space. A
! deflation pre-pass locks warm-start states from their Rayleigh
! quotients before the first iteration. A column whose
! post-orthogonalization norm falls below orthonormalize_drop_tol is
! still replaced by a fresh random spinor: this covers the hX column of
! a warm start that contains eigenvector-quality states not yet locked,
! where h x_k is parallel to x_k to round-off and the surviving remainder
! has norm ~ eps*|theta|. Without the repair such a column is renormalized
! from its round-off component along x_k, the basis is non-orthonormal by
! construction, and the standard eigensolve on it returns Ritz values
! outside the true spectrum - one broken iteration poisons the solve.
!
! The X-block shortcut hy = hx_store (h on the new X comes from the Ritz
! rotation of hY by the same coefficient matrix) is valid only while X
! stays orthonormal through the orthonormalization pass; the basis repair and the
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
  use timing,      only : start_timer, stop_timer, T_lobpcg_ortho, T_lobpcg_proj, &
                          T_lobpcg_precon

  implicit none

  private
  public :: lobpcg_solve

  integer, parameter :: lobpcg_iter_floor = 200 ! Iteration ceiling floor, sized on the Ca40 blocks
  ! Default ceiling: the floor scaled by the block size, so a Pb208-scale
  ! block (214 states) is not suffocated at the Ca40-tuned value (item 043).
  ! Used when the caller does not pass itmax; the spectrum driver passes
  ! the input's maxiter instead. The ceiling is a guarantee, not a knob.
  integer, parameter :: lobpcg_iter_per_state = 2
  ! Default fraction below the state criteria at which states lock as
  ! deflation constraints; overridable per call through the optional
  ! lock_fraction argument. The full residual of a deflated-converged
  ! state floors at the constraints' own error (<y_c, r> = <r_c, x>), so
  ! locking AT the criterion would make that very criterion unattainable
  ! for the states still iterating (item 043: the Pb208 stall at 1.33E-03).
  real(dp), parameter :: lobpcg_lock_fraction_default = 1.0e-2_dp
  ! Post-orthogonalization norm below which a basis column is replaced by a
  ! fresh random spinor; eps*|theta| of a round-off-parallel hX column sits
  ! orders of magnitude below it for any physically reachable |theta|.
  real(dp), parameter :: orthonormalize_drop_tol = 1.0e-10_dp
  ! Column width of the blocked CGS2 orthonormalization: the within-block
  ! scalar MGS costs m*blockwidth inner products, the block projections
  ! run as DGEMMs.
  integer, parameter  :: orthonormalize_blockwidth = 64
  ! X-block orthonormality defect above which the hy = hx_store shortcut is
  ! refused and h is recomputed on the X block.
  real(dp), parameter :: x_orth_defect_tol = 1.0e-10_dp
  ! Orthonormality defect above which the Cholesky orthonormalization
  ! falls back on the two-pass CGS routine: the factorization is trusted
  ! only an order of magnitude below the defect the caller tolerates in
  ! the X block.
  real(dp), parameter :: orthonormalize_cholesky_defect_tol = 1.0e-11_dp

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
  !   residuals - the honest residual norms ||h x - theta x||; the
  !               deflated residual decides only the LOCK criterion (see
  !               the module header)
  !   iterations - optional: the iteration count at convergence
  !   itmax     - optional: the iteration ceiling, user-specified (the
  !               spectrum driver passes the input's maxiter). Absent:
  !               the internal guarantee max(lobpcg_iter_floor, 2*n).
  !   lock_fraction - optional: fraction of the state criteria at which
  !               states lock as deflation constraints (see the module
  !               header). Absent: lobpcg_lock_fraction_default.
  !   converged - optional: whether every state met its criterion. Present:
  !               hitting the iteration ceiling returns the current state of
  !               the block with converged = .false. instead of erroring out
  !               - the caller owns the decision (the mean-field driver
  !               truncates the solve on purpose and warm-starts the next
  !               SCF iteration from the partial result).
  ! Errors out (stp) at the iteration ceiling when converged is ABSENT: the
  ! spectrum caller's overallocation covers the count, so non-convergence
  ! means the solve failed - no silent truncation of the spectrum.
  !-----------------------------------------------------------------------------
  subroutine lobpcg_solve(apply_h, mv, n, dv, x, tolerance, thetas, residuals, &
       &                 apply_m, tolerances, iterations, itmax, lock_fraction,&
       &                 converged, fermi_energy, promote_margin, use_cache,   &
       &                 cached_theta, cached_residual)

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
    integer, intent(in), optional  :: itmax
    real(dp), intent(in), optional :: lock_fraction
    logical, intent(out), optional :: converged
    !  On-the-fly occupied/tail classification with a tail cache (the
    !  Evolve_lobpcg driver). fermi_energy present switches the mode on:
    !  the tier of every honestly-solved state is re-derived in-flight
    !  from the thetas the iteration computes anyway, and a state whose
    !  Ritz value drops below fermi_energy - promote_margin is promoted
    !  to the strict criterion mid-solve instead of through a caller-side
    !  re-solve round. States flagged in use_cache (converged tail states
    !  of the previous solve, safely above the Fermi energy) skip the
    !  pre-pass h application entirely: their cached theta/residual stand
    !  in, and they join neither the basis nor the constraint block - a
    !  loosely-converged tail state must not become a deflation
    !  constraint (see the module header).
    real(dp), intent(in), optional  :: fermi_energy, promote_margin
    logical, intent(in), optional   :: use_cache(n)
    real(dp), intent(in), optional  :: cached_theta(n), cached_residual(n)

    real(dp), allocatable :: y(:,:,:), hy(:,:,:), yc(:,:,:), g(:,:), c(:,:), work(:)
    real(dp), allocatable :: hx_store(:,:,:), p_store(:,:,:), r_store(:,:,:)
    real(dp), allocatable :: hp_store(:,:,:)
    real(dp), allocatable :: ynew(:,:), xt(:,:,:), hxt(:,:,:), pt(:,:,:)
    real(dp), allocatable :: hyc(:,:,:)
    real(dp), allocatable :: hpt(:,:,:)
    real(dp), allocatable :: w(:), tolv(:), pcoef(:)
    logical, allocatable  :: replaced(:), locked(:), skip(:)
    integer, allocatable  :: act(:)
    real(dp)              :: defect, theta, dres, ov
    real(dp)              :: lfrac, pmargin
    integer               :: ma, na, nc, k, j, jc, it, iceil, lwork, info
    logical               :: all_converged, caching, h_ok

    external :: DSYEV

    if(present(lock_fraction)) then
       lfrac = lock_fraction
    else
       lfrac = lobpcg_lock_fraction_default
    endif

    ! Iteration ceiling: the caller's user-specified value (the spectrum
    ! driver passes the input's maxiter), or the internal size-dependent
    ! guarantee.
    if(present(itmax)) then
       iceil = itmax
    else
       iceil = max(lobpcg_iter_floor, lobpcg_iter_per_state*n)
    endif
    if(mv <= 0) call stp('lobpcg_solve: mesh not initialized.',                  &
         &               'lobpcg_solve')
    if(n  <= 0) call stp('lobpcg_solve: empty block.', 'lobpcg_solve')

    allocate(tolv(n), locked(n), act(n), skip(n), pcoef(n))
    caching = present(fermi_energy)
    if(caching) then
       pmargin = merge(promote_margin, 0.0_dp, present(promote_margin))
    endif
    if(present(tolerances)) then
       tolv = tolerances
    else
       tolv = tolerance
    endif

    ! Allocatable locals persist across calls (one call per symmetry block);
    ! reallocate for this block's mv and n.
    if(allocated(y)) deallocate(y, hy, hx_store, p_store, r_store, yc,      &
         &                      hp_store, hyc)
    allocate(y(mv,4,3*n), hy(mv,4,3*n), yc(mv,4,n), hx_store(mv,4,n),        &
         &   p_store(mv,4,n), r_store(mv,4,n), ynew(mv,4),                &
         &   xt(mv,4,n), hxt(mv,4,n), pt(mv,4,n), replaced(3*n),             &
         &   hp_store(mv,4,n), hpt(mv,4,n),                &
         &   hyc(mv,4,n))

    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! Deflation pre-pass: the residuals of the input states, from their
    ! Rayleigh quotients. States already converged (warm starts) lock
    ! immediately - their vector joins the constraint block - so a
    ! reclassification round on an already-converged block costs one h
    ! application and zero iterations. Locking judges the DEFLECTED
    ! residual: against the constraints locked before it, a warm state's
    ! constraint-direction components are those constraints' own error.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    locked = .false.
    skip = .false.
    nc = 0
    do k=1,n
       ! Cached tail state: no h application, no basis column, no
       ! constraint - only its cached spectrum data stand in.
       if(caching .and. present(use_cache) .and. present(cached_theta)       &
       &                     .and. present(cached_residual)) then
          if(use_cache(k)) then
             skip(k) = .true.
             thetas(k) = cached_theta(k)
             residuals(k) = cached_residual(k)
             cycle
          endif
       endif
       hx_store(:,:,k) = apply_h(mv, x(:,:,k))
       theta = dv*sum(x(:,:,k) * hx_store(:,:,k))
       ! In-flight promotion: a state carried as tail whose fresh Ritz
       ! value sits decisively below the Fermi energy is occupied - it
       ! joins the strict tier for this solve instead of triggering a
       ! caller-side re-solve round. The reverse demotion is deliberately
       ! not done: over-solving a state is merely wasteful, under-solving
       ! an occupied one corrupts the density.
       if(caching) then
          if(tolv(k) > tolerance .and. theta < fermi_energy - pmargin)        &
          &   tolv(k) = tolerance
       endif
       r_store(:,:,k) = hx_store(:,:,k) - theta*x(:,:,k)
       residuals(k) = sqrt(dv*sum(r_store(:,:,k)**2))
       dres = residuals(k)**2
       do j=1,nc
          ov = dv*sum(yc(:,:,j) * r_store(:,:,k))
          dres = dres - ov*ov
       enddo
       dres = sqrt(max(dres, 0.0_dp))
       ! Lock a factor below the criterion: the constraints' error floors
       ! every other state's HONEST residual (see the module header).
       if(dres < lfrac*min(tolv(k), tolerance)) then
          locked(k) = .true.      ! Strict floor: no loose-tolerance locking
          nc = nc + 1
          yc(:,:,nc) = x(:,:,k)
          ! The h of a constraint column: hx_store is exact here (the
          ! pre-pass applied it to this very x).
          hyc(:,:,nc) = hx_store(:,:,k)
          thetas(k) = theta
       endif
    enddo
    act = 0
    na = count(.not. locked .and. .not. skip)
    act(1:na) = pack([(k, k=1,n)], .not. locked .and. .not. skip)
    if(na == 0) then
       all_converged = .true.
       if(present(iterations)) iterations = 0
    else if(all(residuals < tolv)) then
       ! Every state already meets its criterion: exit before iterating
       ! (a reclassification round on a converged block costs nothing).
       all_converged = .true.
       if(present(iterations)) iterations = 0
    else
       all_converged = .false.
    endif

    do it=1, iceil
       if(na == 0) exit
       ! In caching mode a pre-pass where every state already meets its
       ! (possibly updated) criterion ends the solve here: the cached
       ! states pass by construction, so re-iterating the honest ones
       ! would spend 2*na h applications on noise-level moves.
       if(caching .and. all(residuals < tolv)) exit

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The active basis: {X, R} at it = 1 (the pre-pass already produced
       ! the residuals), {X, R, P} from it = 2 on - P = R would duplicate
       ! the R block, since R is recomputed from the same x and thetas.
       ! With a preconditioner the residual block carries M^{-1} R. The
       ! constraints yc are not part of the basis: the orthonormalization
       ! below projects every active column onto their complement.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ma = merge(3*na, 2*na, it > 1)
       do j=1,na
          k = act(j)
          y(:,:,j)     = x(:,:,k)
          hy(:,:,j)    = hx_store(:,:,k)
          y(:,:,na+j)  = r_store(:,:,k)
       enddo
       if(it > 2) then
          do j=1,na
             y(:,:,2*na+j)  = p_store(:,:,act(j))
             hy(:,:,2*na+j) = hp_store(:,:,act(j))
          enddo
       elseif(it == 2) then
          do j=1,na
             y(:,:,2*na+j) = p_store(:,:,act(j))
          enddo
       endif
       ! The preconditioner acts on the residual block at assembly, BEFORE
       ! the orthonormalization; the column index stays the ORIGINAL state
       ! index, so the caller's per-state parameters survive the active-set
       ! compaction.
       if(present(apply_m)) then
          call start_timer(T_lobpcg_precon)
          do j=1,na
             call apply_m(mv, y(:,:,na+j), act(j), ynew)
             y(:,:,na+j) = ynew
          enddo
          call stop_timer(T_lobpcg_precon)
       endif

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The action of h on the active basis. The X block is free while
       ! hx_store is exact (the pre-pass applied it; the Ritz rotation
       ! propagates it). The residual block is genuinely new at every
       ! iteration: its h is applied here, on the UNORTHONORMALIZED column
       ! (h is linear, and the orthonormalization below transforms hy
       ! along y). The P block needs an application only at it = 2, where
       ! it enters as the raw residual of it = 1 (a direction outside the
       ! previous span); from it = 3 on it is a rotation of stored h
       ! columns and rides on hp_store.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       do j=1,na
          hy(:,:,na+j) = apply_h(mv, y(:,:,na+j))
       enddo
       if(it == 2) then
          do j=1,na
             hy(:,:,2*na+j) = apply_h(mv, y(:,:,2*na+j))
             hp_store(:,:,act(j)) = hy(:,:,2*na+j)
          enddo
       endif

       call start_timer(T_lobpcg_ortho)
       call orthonormalize_block(mv, ma, nc, dv, yc, y, replaced, hy, hyc,   &
            &                    h_ok)
       call stop_timer(T_lobpcg_ortho)
       ! A failed factorization leaves hy untransformed: recompute from
       ! the orthonormalized basis. The same for repaired columns, whose
       ! random replacement is invisible to the h map.
       if(.not. h_ok) then
          do j=1,ma
             hy(:,:,j) = apply_h(mv, y(:,:,j))
          enddo
       endif
       do j=1,ma
          if(replaced(j)) hy(:,:,j) = apply_h(mv, y(:,:,j))
       enddo

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! The projected matrix G = Y^T hY over the active basis only: the
       ! basis is orthogonal to the constraints, so this is the projected
       ! h on their orthogonal complement. Its lowest na Ritz pairs update
       ! X; the next na seed the next P.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       if(allocated(g)) deallocate(g, c, w)
       allocate(g(ma,ma), c(ma,na), w(ma))
       call start_timer(T_lobpcg_proj)
       call DGEMM('t','n', ma, ma, 4*mv, dv, y, 4*mv, hy, 4*mv,                 &
            &      0.0_dp, g, ma)
       lwork = -1 ; allocate(work(1))
       call DSYEV('V', 'U', ma, g, ma, w, work, lwork, info)
       lwork = int(work(1)) ; deallocate(work) ; allocate(work(lwork))
       call DSYEV('V', 'U', ma, g, ma, w, work, lwork, info)
       deallocate(work)
       if(info /= 0) call stp('lobpcg_solve: projected eigensolve '//           &
            &                 'failed.', 'lobpcg_solve')

       c(1:ma,1:na) = g(1:ma,1:na)
       call rotate_basis(mv, ma, na, y, c, xt)
       thetas(act(1:na)) = w(1:na)
       ! h on the new X comes from the rotation of hY, so hx_store is h x
       ! to round-off; it seeds the next residual block.
       call rotate_basis(mv, ma, na, hy, c, hxt)
       call stop_timer(T_lobpcg_proj)

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! Residuals of the new X, computed directly as r = h x - theta x:
       ! the identity sqrt(||hX||^2 - theta^2) cancels catastrophically for
       ! deep states and its clip can report a spurious zero. r_store is
       ! the next iteration's R block, so this is the only place the
       ! residual is ever formed.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       do j=1,na
          k = act(j)
          x(:,:,k)       = xt(:,:,j)
          hx_store(:,:,k) = hxt(:,:,j)
          r_store(:,:,k) = hxt(:,:,j) - thetas(k)*xt(:,:,j)
          residuals(k)   = sqrt(dv*sum(r_store(:,:,k)**2))
       enddo
       ! In-flight promotion from the freshly rotated Ritz values (see the
       ! pre-pass): no extra h application, the information is already here.
       if(caching) then
          do j=1,na
             k = act(j)
             if(tolv(k) > tolerance .and. thetas(k) < fermi_energy - pmargin)  &
             &   tolv(k) = tolerance
          enddo
       endif
       ! State-local conjugate directions: each state's P is its own
       ! residual and previous step carried forward through the SAME Ritz
       ! columns that rotate X, p = R C_R + P C_P. Never a Ritz-position
       ! assignment: the position-indexed vectors rotate arbitrarily inside
       ! near-degenerate clusters, and the iteration map chatters instead
       ! of contracting there. At it = 1 there is no previous step: P is
       ! the state's own (raw) residual - a direction outside the previous
       ! basis span, which the preconditioned residual cannot offer; its h
       ! is applied once at the it = 2 assembly, and the P recurrence from
       ! then on is a rotation of stored h columns.
       if(it == 1) then
          do j=1,na
             p_store(:,:,act(j)) = r_store(:,:,act(j))
          enddo
       else
          call rotate_basis(mv, ma-na, na, y(:,:,na+1:ma),                      &
               &            c(na+1:ma,1:na), pt)
          call rotate_basis(mv, ma-na, na, hy(:,:,na+1:ma),                     &
               &            c(na+1:ma,1:na), hpt)
          do j=1,na
             k = act(j)
             p_store(:,:,k)  = pt(:,:,j)
             hp_store(:,:,k) = hpt(:,:,j)
          enddo
       endif

       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       ! Deflation: a state whose residual met its criterion leaves the
       ! active set; its Ritz vector joins the constraint block (projected
       ! against the constraints already there, so the block stays
       ! orthonormal to round-off). The R and P stores of a locked state
       ! are never read again. The lock criterion is the DEFLECTED
       ! residual - the full residual's constraint components are the
       ! constraints' own error, invisible to the deflated iteration (see
       ! the module header) - at the lock fraction below the criterion,
       ! so the floor it induces stays well below every state's honest
       ! criterion. The state reports its honest full residual.
       ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
       do j=na,1,-1
          k = act(j)
          ! The deflated residual decides for every active state: gating on
          ! the full residual would exclude the hovering states, whose full
          ! residual FAILS the criterion precisely because it carries the
          ! constraints' error.
          dres = residuals(k)**2
          do jc=1,nc
             ov = dv*sum(yc(:,:,jc) * r_store(:,:,k))
             dres = dres - ov*ov
          enddo
          dres = sqrt(max(dres, 0.0_dp))
          ! Strict floor: no loose-tolerance locking
          if(dres < lfrac*min(tolv(k), tolerance)) then
             ! Project x against the constraints; the SAME overlaps drive
             ! the h projection (h linear), so they are captured first.
             do jc=1,nc
                pcoef(jc) = dv*sum(yc(:,:,jc)*x(:,:,k))
                x(:,:,k) = x(:,:,k) - pcoef(jc)*yc(:,:,jc)
             enddo
             nc = nc + 1
             yc(:,:,nc) = x(:,:,k)
             ! h of the new constraint: the same projection applied to
             ! hx_store (h is linear, the overlaps are the ones above).
             hyc(:,:,nc) = hx_store(:,:,k)
             do jc=1,nc-1
                hyc(:,:,nc) = hyc(:,:,nc) - pcoef(jc)*hyc(:,:,jc)
             enddo
             act(j:na-1) = act(j+1:na)
             na = na - 1
          endif
       enddo

       print '(a,i0,a,es10.2)', ' LOBPCG iteration ', it,                       &
            &                  ', max residual ', maxval(residuals)
       ! Diagnostics (item 043): the strict tier's worst ACTIVE state, so
       ! a state hovering just above its criterion is visible next to the
       ! tail; its deflated residual distinguishes a constraint-floor
       ! hover from a genuine stall.
       k = 0
       do j=1,na
          if(tolv(act(j)) > tolerance) cycle
          if(k == 0) then
             k = act(j)
          elseif(residuals(act(j)) > residuals(k)) then
             k = act(j)
          endif
       enddo
       if(k > 0) then
          dres = residuals(k)**2
          do jc=1,nc
             ov = dv*sum(yc(:,:,jc) * r_store(:,:,k))
             dres  = dres - ov*ov
          enddo
          print '(a,i0,a,es10.2,a,f12.5,a,es10.2)',                           &
               &               ' LOBPCG strict tier: state ', k,              &
               &               ', residual ', residuals(k), ', theta ',       &
               &               thetas(k), ', deflated ', sqrt(max(dres,0.0_dp))
       endif
       if(all(residuals < tolv)) then
          if(present(iterations)) iterations = it
          all_converged = .true.
          exit
       endif

    enddo

    ! Ascending-theta output: the Ritz rotation orders only the active
    ! states among themselves, not against the locked ones (which carry
    ! their pre-pass or earlier-round values). Kept ahead of the
    ! convergence handling so a truncated (fixed-iteration) solve also
    ! returns its block ordered.
    do k=1,n-1
       j = k - 1 + minloc(thetas(k:n), dim=1)
       if(j == k) cycle
       theta = thetas(k) ; thetas(k) = thetas(j) ; thetas(j) = theta
       theta = residuals(k) ; residuals(k) = residuals(j) ; residuals(j) = theta
       do jc=1,mv
          ynew(jc,:) = x(jc,:,k) ; x(jc,:,k) = x(jc,:,j) ; x(jc,:,j) = ynew(jc,:)
       enddo
    enddo

    if(.not. all_converged) then
       if(present(converged)) then
          converged = .false.
          return
       endif
       call stp('lobpcg_solve: the solve did not converge within the '//       &
       &             'iteration ceiling; the block solve failed '//           &
       &             'numerically.', 'lobpcg_solve')
    endif
    if(present(converged)) converged = .true.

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
  ! Block orthonormalization of m mesh-spinor columns in the dv-weighted
  ! mesh metric, against the nc deflation constraint columns yc (taken as
  ! given: already orthonormal among themselves) and against each other:
  ! y_i^T dv y_j = delta_ij.
  ! Primary path: Cholesky of the Gram matrix. One DGEMM assembles
  ! G = Y^T D Y, DPOTRF factors G = L L^T, and a triangular solve maps
  ! Y -> Y L^{-T}; the L diagonal is exactly the modified-Gram-Schmidt
  ! residual norm, so a column with a tiny L_ii is dependent and repaired
  ! by a fresh random spinor (replaced(k) flags each such repair, so the
  ! caller knows the basis columns are not the ones h acted on). The
  ! resulting defect max|(Y L^{-T})^T D (Y L^{-T}) - I| is verified
  ! against orthonormalize_cholesky_defect_tol.
  ! The h columns hy are transformed with the SAME map: the constraint
  ! projection subtracts hyc weighted by the y-overlaps (h linear), the
  ! Cholesky solve is a second DTRSM on hy. On return hy = h(y) exactly,
  ! so the caller's h stores stay valid without reapplication.
  ! Fallback path: blocked classical Gram-Schmidt with a second pass
  ! (CGS2, orthonormalize_block_cgs2) whenever the factorization fails
  ! or the defect exceeds the tolerance - the robust route for
  ! near-degenerate bases, at twice the projection work. The map is not
  ! tracked there: h_ok comes back .false. and the caller recomputes hy.
  !-----------------------------------------------------------------------------
  subroutine orthonormalize_block(mv, m, nc, dv, yc, y, replaced, hy, hyc,  &
       &                          h_ok)
    integer, intent(in)     :: mv, m, nc
    real(dp), intent(in)    :: dv
    real(dp), intent(in)    :: yc(mv,4,nc)
    real(dp), intent(inout) :: y(mv,4,m)
    logical, intent(out)    :: replaced(m)
    real(dp), intent(inout) :: hy(mv,4,m)
    real(dp), intent(in)    :: hyc(mv,4,nc)
    logical, intent(out)    :: h_ok

    real(dp), allocatable   :: gram(:,:), coef(:,:), ldiag(:)
    real(dp)                :: defect, hn, proj
    integer                 :: info, i, j
    logical                 :: broken
    external :: DPOTRF

    allocate(gram(m,m), coef(max(m,nc),m), ldiag(m))
    h_ok = .true.

    ! Project the deflation constraints out of every column; the same
    ! y-overlap coefficients drive the h projection (h linear).
    if(nc > 0) then
       call DGEMM('t','n', nc, m, 4*mv, dv, yc, 4*mv, y, 4*mv,             &
            &      0.0_dp, coef, max(m,nc))
       call DGEMM('n','n', 4*mv, m, nc, -1.0_dp, yc, 4*mv, coef,           &
            &      max(m,nc), 1.0_dp, y, 4*mv)
       call DGEMM('n','n', 4*mv, m, nc, -1.0_dp, hyc, 4*mv, coef,          &
            &      max(m,nc), 1.0_dp, hy, 4*mv)
    endif

    ! G = Y^T D Y, in-place factorization G = L L^T (lower triangular).
    call DGEMM('t','n', m, m, 4*mv, dv, y, 4*mv, y, 4*mv,                  &
         &      0.0_dp, gram, m)
    call DPOTRF('l', m, gram, m, info)
    broken = info /= 0

    if(.not. broken) then
       call DTRSM('r','l','t','n', 4*mv, m, 1.0_dp, gram, m, y, 4*mv)
       call DTRSM('r','l','t','n', 4*mv, m, 1.0_dp, gram, m, hy, 4*mv)
       ! Keep the L diagonal: it carries the MGS residual norms the
       ! dependent-column repair tests against.
       do i=1,m
          ldiag(i) = gram(i,i)
       enddo
       ! Defect of the factorized basis; round-off leaves O(eps) behind.
       call block_overlap(mv, m, dv, y, gram)
       do i=1,m
          gram(i,i) = gram(i,i) - 1.0_dp
       enddo
       defect = maxval(abs(gram))
       broken = defect > orthonormalize_cholesky_defect_tol
    endif

    if(broken) then
       ! Near-degenerate basis: fall back to the second classical pass;
       ! its map is not tracked, so the caller must rebuild hy.
       h_ok = .false.
       call orthonormalize_block_cgs2(mv, m, nc, dv, yc, y, replaced)
       return
    endif

    ! A small L_ii is a dependent column: replace it by a fresh random
    ! spinor, projected against the constraints and the orthonormalized
    ! columns before it. L_ii = sqrt(ldiag(i)) holds the MGS residual
    ! norm of column i.
    replaced(1:m) = .false.
    do i=1,m
       if(sqrt(ldiag(i)) >= orthonormalize_drop_tol) cycle
       y(:,:,i) = random_state(mv, i)
       do j=1,nc
          proj = dv*sum(yc(:,:,j)*y(:,:,i))
          y(:,:,i) = y(:,:,i) - proj*yc(:,:,j)
       enddo
       do j=1,i-1
          proj = dv*sum(y(:,:,j)*y(:,:,i))
          y(:,:,i) = y(:,:,i) - proj*y(:,:,j)
       enddo
       hn = sqrt(dv*sum(y(:,:,i)**2))
       if(hn < orthonormalize_drop_tol)                                    &
            &   call stp('orthonormalize_block: degenerate basis '//       &
            &                'column cannot be repaired.',                 &
            &                'orthonormalize_block')
       y(:,:,i) = y(:,:,i) / hn
       replaced(i) = .true.
    enddo

    deallocate(gram, coef, ldiag)

  end subroutine orthonormalize_block

  !-----------------------------------------------------------------------------
  ! The blocked classical Gram-Schmidt fallback: two full projection
  ! passes over blocks of orthonormalize_blockwidth columns, the
  ! within-block orthonormalization column-by-column. Linear scalar work
  ! in m; robust to near-degenerate bases at twice the projection cost
  ! of the Cholesky path.
  !-----------------------------------------------------------------------------
  subroutine orthonormalize_block_cgs2(mv, m, nc, dv, yc, y, replaced)
    integer, intent(in)     :: mv, m, nc
    real(dp), intent(in)    :: dv
    real(dp), intent(in)    :: yc(mv,4,nc)
    real(dp), intent(inout) :: y(mv,4,m)
    logical, intent(out)    :: replaced(m)

    real(dp), allocatable   :: yb(:,:,:), coef(:,:)
    real(dp)                :: hn
    integer                 :: k0, k1, s, k, j, p
    integer,  parameter     :: nb = orthonormalize_blockwidth

    allocate(yb(mv,4,nb), coef(max(m,nc),nb))
    replaced(1:m) = .false.

    do k0=1,m,nb
       k1 = min(k0+nb-1, m)
       s  = k1 - k0 + 1
       yb(:,:,1:s) = y(:,:,k0:k1)

       ! Pass 1: project the block against the constraints and the
       ! orthonormalized columns before it (classical Gram-Schmidt).
       if(nc > 0) then
          call DGEMM('t','n', nc, s, 4*mv, dv, yc, 4*mv, yb, 4*mv,           &
               &      0.0_dp, coef, max(m,nc))
          call DGEMM('n','n', 4*mv, s, nc, -1.0_dp, yc, 4*mv, coef,          &
               &      max(m,nc), 1.0_dp, yb, 4*mv)
       endif
       p = k0 - 1
       if(p > 0) then
          call DGEMM('t','n', p, s, 4*mv, dv, y, 4*mv, yb, 4*mv,             &
               &      0.0_dp, coef, max(m,nc))
          call DGEMM('n','n', 4*mv, s, p, -1.0_dp, y, 4*mv, coef,            &
               &      max(m,nc), 1.0_dp, yb, 4*mv)
       endif

       ! Within-block MGS with the drop-tolerance repair (nb columns at
       ! most: linear scalar work over the whole basis).
       call mgs_repair(mv, s, k0-1, dv, yb, replaced(k0:k1))

       ! Pass 2: the second classical projection; a column whose norm
       ! collapses here was dependent on the prefix to below round-off.
       if(nc > 0) then
          call DGEMM('t','n', nc, s, 4*mv, dv, yc, 4*mv, yb, 4*mv,           &
               &      0.0_dp, coef, max(m,nc))
          call DGEMM('n','n', 4*mv, s, nc, -1.0_dp, yc, 4*mv, coef,          &
               &      max(m,nc), 1.0_dp, yb, 4*mv)
       endif
       if(p > 0) then
          call DGEMM('t','n', p, s, 4*mv, dv, y, 4*mv, yb, 4*mv,             &
               &      0.0_dp, coef, max(m,nc))
          call DGEMM('n','n', 4*mv, s, p, -1.0_dp, y, 4*mv, coef,            &
               &      max(m,nc), 1.0_dp, yb, 4*mv)
       endif
       do k=1,s
          hn = sqrt(dv*sum(yb(:,:,k)**2))
          if(hn < orthonormalize_drop_tol) then
             yb(:,:,k) = random_state(mv, k0+k-1)
             do j=1,nc
                yb(:,:,k) = yb(:,:,k)                                         &
                     &        - dv*sum(yc(:,:,j)*yb(:,:,k))*yc(:,:,j)
             enddo
             do j=1,p
                yb(:,:,k) = yb(:,:,k)                                         &
                     &        - dv*sum(y(:,:,j)*yb(:,:,k))*y(:,:,j)
             enddo
             do j=1,k-1
                yb(:,:,k) = yb(:,:,k)                                         &
                     &        - dv*sum(yb(:,:,j)*yb(:,:,k))*yb(:,:,j)
             enddo
             hn = sqrt(dv*sum(yb(:,:,k)**2))
             if(hn < orthonormalize_drop_tol)                                 &
                  &   call stp('orthonormalize_block: degenerate basis '//    &
                  &                'column cannot be repaired.',              &
                  &                'orthonormalize_block')
             replaced(k0+k-1) = .true.
          endif
          yb(:,:,k) = yb(:,:,k) / hn
       enddo
       y(:,:,k0:k1) = yb(:,:,1:s)
    enddo

    deallocate(yb, coef)

  end subroutine orthonormalize_block_cgs2

  !-----------------------------------------------------------------------------
  ! Column-by-column MGS orthonormalization of s mesh-spinor columns,
  ! with the drop-tolerance random repair; used inside each block of
  ! orthonormalize_block. koff is the block's global column offset, for
  ! distinct random_state seeds.
  !-----------------------------------------------------------------------------
  subroutine mgs_repair(mv, s, koff, dv, yb, rep)
    integer, intent(in)     :: mv, s, koff
    real(dp), intent(in)    :: dv
    real(dp), intent(inout) :: yb(mv,4,s)
    logical, intent(out)    :: rep(s)

    real(dp) :: hn
    integer  :: k, j

    do k=1,s
       do j=1,k-1
          yb(:,:,k) = yb(:,:,k) - dv*sum(yb(:,:,j) * yb(:,:,k)) * yb(:,:,j)
       enddo
       hn = sqrt(dv*sum(yb(:,:,k)**2))
       if(hn < orthonormalize_drop_tol) then
          yb(:,:,k) = random_state(mv, koff+k)
          do j=1,k-1
             yb(:,:,k) = yb(:,:,k) - dv*sum(yb(:,:,j) * yb(:,:,k)) * yb(:,:,j)
          enddo
          hn = sqrt(dv*sum(yb(:,:,k)**2))
          if(hn < orthonormalize_drop_tol)                                 &
               &   call stp('orthonormalize_block: degenerate basis '//    &
               &                'column cannot be repaired.',              &
               &                'orthonormalize_block')
          rep(k) = .true.
       else
          rep(k) = .false.
       endif
       yb(:,:,k) = yb(:,:,k) / hn
    enddo

  end subroutine mgs_repair

end module spectrum_lobpcg_module
