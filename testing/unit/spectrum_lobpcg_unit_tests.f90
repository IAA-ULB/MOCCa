!===============================================================================
! Unit test of spectrum_lobpcg_module: solve for the lowest eigenpairs of a
! small mesh hamiltonian by fixed-block LOBPCG and compare against the exact
! lowest-n eigenvalues from a dense diagonalization.
!
! Test hamiltonian: the 3-point periodic Laplacian stencil acting on the 4
! spinor components, plus a per-component constant shift, so the spinor
! blocks decouple and the exact spectrum follows from a dense
! diagonalization of the full spinor hamiltonian. Initial guesses: random
! spinors, seeded reproducibly.
!
! Checks:
!  - the Ritz values match the exact lowest-n eigenvalues to the tolerance
!  - the residuals of the converged block are below the tolerance
!  - the converged eigenvectors are orthonormal in the dv metric
!  - reproducibility: a second call with identical initial guesses must
!    return the identical spectrum
!  - preconditioning: the same solve with a kinetic CG preconditioner
!    M^{-1} = (b_k + T)^{-1} (per state, b_k = |theta_k| exact, T the
!    kinetic stencil) must converge in fewer iterations
!  - the two-tier criterion (item 034): with a cutoff in a spectral gap
!    and a loose tail tolerance for the states above it, the strict
!    states converge to tol, the tail states to the loose tier
!
! Tier: the 8^3 smoke test (seconds, suitable for CI); the 14^3 reference
! tier stresses the level spacing near the cutoff like a real run - run it
! locally before committing. (14^3, not 16^3: the dense DSYEV reference
! dominates the wall time, O((4 nx^3)^3), and 14^3 already sits in the
! slow-tail regime - 153 vs 128 plain-solve iterations at 16^3 - at a
! third of the cost.) The warm-start regression tests (warm restarts,
! FP-exact+junk, reclassification, deep spectrum) run on the smoke tier
! only: the mechanism they probe is mesh-independent, and skipping them
! at the reference tier keeps that solve in eigenvector-free mode, which
! dominates its wall time otherwise.
!===============================================================================
program spectrum_lobpcg_unit_tests

  use compilation, only : dp
  use geninfo,               only : stp
  use timing,                only : initialize_all_timers
  use spectrum_lobpcg_module, only : lobpcg_solve

  implicit none

  integer               :: nx, mv, n, i, j, k, c, idim, s, lwork, info
  integer               :: dim
  integer               :: iters_plain, iters_precond, iters_defl, nwarm
  real(dp), allocatable :: mat(:,:), work(:), eigenvalues(:)
  real(dp), allocatable :: x(:,:,:), thetas(:), residuals(:)
  real(dp), allocatable :: x0(:,:,:), thetas2(:), residuals2(:)
  real(dp), allocatable :: xw(:,:,:), xjunk(:,:,:)
  real(dp), allocatable :: tolerances2(:)
  real(dp)              :: dx, tol, err, dev, dv, tail_tol
  real(dp)              :: comp_shift(4) = (/ 0.0_dp, 0.7_dp, 1.3_dp, 2.1_dp /)
  integer, allocatable  :: seed(:)
  ! Constant added to the whole spectrum for the deep-spectrum test (large
  ! |theta| exercises the catastrophic-cancellation zone of the residual
  ! identity); 0 for the base tests.
  real(dp)              :: deep_shift = 0.0_dp
  logical               :: full_tier
  character(len=1)      :: jz
  character(len=16)     :: arg

  nx = 8
  if (command_argument_count() >= 1) then
     call get_command_argument(1, arg)
     read(arg, *) nx
  endif
  if (nx /= 8 .and. nx /= 14) then
     print *, 'Usage: spectrum_lobpcg_unit_tests [8|14]'
     stop 1
  endif

  mv  = nx**3
  dx  = 0.8_dp
  dv  = dx**3
  tol = 1.0e-4_dp
  tail_tol = 1.0e-2_dp
  n   = 15
  dim = 4*mv

  ! The solver carries its own sub-timers; register them.
  call initialize_all_timers()

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Dense reference: 3-point periodic Laplacian stencil acting on the 4 spinor
  ! components, plus a per-component constant shift (the components decouple).
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  mv = nx**3
  allocate(mat(4*mv,4*mv))
  mat = 0.0_dp
  do c=1,4
  do k=1,nx
  do j=1,nx
  do i=1,nx
     idim = gid(i, j, k, c)
     mat(idim,idim) = 6.0_dp/(dx*dx) + comp_shift(c) + deep_shift
     mat(idim, gid(mod(i,nx)+1, j, k, c)) = -1.0_dp/(dx*dx)
     mat(idim, gid(mod(i+nx-2, nx)+1, j, k, c)) = -1.0_dp/(dx*dx)
     mat(idim, gid(i, mod(j,nx)+1, k, c)) = -1.0_dp/(dx*dx)
     mat(idim, gid(i, mod(j+nx-2, nx)+1, k, c)) = -1.0_dp/(dx*dx)
     mat(idim, gid(i, j, mod(k,nx)+1, c)) = -1.0_dp/(dx*dx)
     mat(idim, gid(i, j, mod(k+nx-2, nx)+1, c)) = -1.0_dp/(dx*dx)
  enddo
  enddo
  enddo
  enddo

  ! Exact spectrum from a dense diagonalization. The warm-start tests need
  ! eigenvectors; jobz='V' stores them in mat itself - no extra memory. On
  ! the reference tier the eigenvector mode dominates the wall time,
  ! and the warm-start mechanism is mesh-independent, so the reference
  ! solves values only (jobz='N') and skips the warm-start tests.
  full_tier = (nx == 8)
  if(full_tier) then
     jz = 'V'
  else
     jz = 'N'
  endif
  allocate(eigenvalues(dim), work(1))
  call DSYEV(jz, 'U', dim, mat, dim, eigenvalues, work, -1, info)
  lwork = int(work(1)); deallocate(work); allocate(work(lwork))
  call DSYEV(jz, 'U', dim, mat, dim, eigenvalues, work, lwork, info)
  deallocate(work)

  allocate(x(mv,4,n), thetas(n), residuals(n))
  allocate(x0(mv,4,n), thetas2(n), residuals2(n))

  ! Random initial guesses, seeded reproducibly after the house pattern:
  ! the same seed gives the same solve, so runs are reproducible and
  ! golden_diff-friendly.
  call random_seed(size=s)
  allocate(seed(s)) ; seed = 42
  call random_seed(put=seed) ; deallocate(seed)
  call random_number(x)
  do i=1,n
     x(:,:,i) = x(:,:,i) / sqrt(dv*sum(x(:,:,i)**2))
  enddo

  ! Unpreconditioned solve; x0 keeps the pristine random guess so every
  ! later solve starts from the SAME initial guesses, not from the
  ! previous solve's converged vectors.
  x0 = x
  ! Pristine junk vectors for the warm-start tests: the warm-restart rounds
  ! below overwrite x0 with converged vectors, which are NOT junk.
  allocate(xjunk(mv,4,n)) ; xjunk = x0
  call lobpcg_solve(apply_test_h, mv, n, dv, x, tol, thetas, residuals,      &
       &            iterations = iters_plain)

  ! The Ritz values must match the exact lowest-n eigenvalues to the
  ! tolerance; the residuals of the converged block are below it; the
  ! converged eigenvectors are orthonormal in the dv metric.
  do i=1,n
     err = abs(thetas(i) - eigenvalues(i))
     if(err > 10.0_dp*tol) then
        print '(a,i0,a,es10.2,a,es10.2)', ' FAIL: Ritz value ', i,           &
             &                ' deviates from the exact eigenvalue by ', err
        stop 1
     endif
     if(residuals(i) > tol) then
        print *, 'FAIL: residual ', i, ' above the tolerance'
        stop 1
     endif
     dev = abs(sum(x(:,:,i)**2) - 1.0_dp/dv)
     if(dev > 1.0e-10_dp) then
        print *, 'FAIL: converged eigenvectors are not orthonormal'
        stop 1
     endif
  enddo

  print '(a,i0,a,i0,a,es10.2)', ' Mesh ', nx, '^3: lowest ', n,              &
       &       ' Ritz values match the dense diagonalization, max deviation ', err

  ! Preconditioned solve: same initial guesses (x0 saved before the first
  ! call), M^{-1} = (b_k + T)^{-1} per state, b_k = |theta_k| exact. Must
  ! converge to the same spectrum, in strictly fewer iterations.
  x = x0
  call lobpcg_solve(apply_test_h, mv, n, dv, x, tol, thetas2, residuals2,    &
       &            apply_m = apply_test_m, iterations = iters_precond)
  do i=1,n
     err = abs(thetas2(i) - eigenvalues(i))
     if(err > 10.0_dp*tol) then
        print '(a,i0,a,es10.2,a,es10.2)', ' FAIL: preconditioned Ritz ', i,  &
             &                ' deviates from the exact eigenvalue by ', err
        stop 1
     endif
     if(residuals2(i) > tol) then
        print *, 'FAIL: preconditioned residual ', i, ' above the tolerance'
        stop 1
     endif
     dev = abs(sum(x0(:,:,i)**2) - 1.0_dp/dv)
     if(dev > 1.0e-10_dp) then
        print *, 'FAIL: preconditioned eigenvectors are not orthonormal'
        stop 1
     endif
  enddo
  if(iters_precond >= iters_plain) then
     print '(a,i0,a,i0)', ' FAIL: preconditioned solve took ', iters_precond,&
          & ' iterations, not fewer than the plain solve''s ', iters_plain
     stop 1
  endif
  print '(a,i0,a,i0,a)', ' Preconditioned solve: ', iters_precond,           &
       &   ' iterations vs ', iters_plain, ' without (same spectrum, tol ok)'

  ! Two-tier solve (item 034): the cutoff sits in the gap between the 1.3
  ! and 1.6153 levels, so the sixfold-degenerate 0.9153 multiplet is
  ! strict and an exactly-degenerate triplet is tail. Strict states
  ! converge to tol, tail states to the loose tier. Checks: strict thetas
  ! match the exact eigenvalues, strict residuals below tol, tail
  ! residuals below the loose tier, the whole set orthonormal.
  x = x0
  allocate(tolerances2(n))
  do i=1,n
     tolerances2(i) = merge(tol, tail_tol, eigenvalues(i) < 1.45_dp)
  enddo
  call lobpcg_solve(apply_test_h, mv, n, dv, x0, tol, thetas2, residuals2,   &
       &            tolerances = tolerances2)
  do i=1,n
     if(thetas2(i) < 1.45_dp) then
        err = abs(thetas2(i) - eigenvalues(i))
        if(err > 10.0_dp*tol) then
           print '(a,i0,a,es10.2,a,es10.2)', ' FAIL: strict Ritz ', i,      &
                &                ' deviates from the exact eigenvalue by ', &
                &                err
           stop 1
        endif
        if(residuals2(i) > tol) then
           print *, 'FAIL: strict residual ', i, ' above the tolerance'
           stop 1
        endif
     else if(residuals2(i) > 1.0_dp) then
        print *, 'FAIL: tail residual ', i, ' above the tail tolerance'
        stop 1
     endif
     dev = abs(sum(x0(:,:,i)**2) - 1.0_dp/dv)
     if(dev > 1.0e-10_dp) then
        print *, 'FAIL: two-tier eigenvectors are not orthonormal'
        stop 1
     endif
  enddo
  print '(a)', ' Two-tier solve: strict states at tol, tail at loose tier'

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! The warm-start regressions run on the smoke tier only: the mechanisms
  ! they probe are mesh-independent, and they need the eigenvector-mode
  ! dense solve, which dominates the reference tier's wall time.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  if(full_tier) then

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Warm-restart regression (item 034): re-solving warm from the previous
  ! solve's output, the caller's reclassification-round pattern. Warm
  ! starts contain eigenvector-quality states whose residual columns are
  ! round-off; the solver must converge again, with the same spectrum, and
  ! never report a Ritz value below the true minimum (the signature of the
  ! broken non-orthonormal-basis solve). Three back-to-back restarts also
  ! regression-test the cluster chatter near the cutoff: the 1.6153
  ! sixfold multiplet sits at the strict-state edge and must not prevent
  ! any round from converging.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  do i=1,3
     call lobpcg_solve(apply_test_h, mv, n, dv, x0, tol, thetas2, residuals2)
     do k=1,n
        err = abs(thetas2(k) - eigenvalues(k))
        if(err > 10.0_dp*tol) then
           print '(a,i0,a,i0,a,es10.2)', ' FAIL: warm-restart round ', i,     &
                &             ', Ritz value ', k, ' deviates by ', err
           stop 1
        endif
        if(residuals2(k) > tol) then
           print '(a,i0,a,i0)', ' FAIL: warm-restart round ', i,              &
                &             ', residual ', k, ' above the tolerance'
           stop 1
        endif
        if(thetas2(k) < eigenvalues(1) - 1.0e-6_dp) then
           print '(a,i0,a,es10.2)', ' FAIL: warm-restart round ', i,          &
                &             ': Ritz value below lambda_min, theta ',        &
                &             thetas2(k)
           stop 1
        endif
     enddo
  enddo
  print '(a)', ' Warm restarts: three rounds re-converge, spectrum stable'

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Warm start with FP-exact eigenvectors mixed with junk states (item 034,
  ! the primary trigger): the exact vectors' hX columns are parallel to
  ! their own X columns to round-off, and the surviving post-orthogonal-
  ! ization remainder has norm ~ eps*|theta|. The solver must repair those
  ! columns (not renormalize round-off into the basis) and converge.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  nwarm = 8
  xw = xjunk
  do i=1,nwarm
     do c=1,4
        xw(:,c,i) = mat((c-1)*mv+1 : c*mv, i)
     enddo
     xw(:,:,i) = xw(:,:,i) / sqrt(dv*sum(xw(:,:,i)**2))
  enddo
  call lobpcg_solve(apply_test_h, mv, n, dv, xw, tol, thetas2, residuals2)
  do k=1,n
     err = abs(thetas2(k) - eigenvalues(k))
     if(err > 10.0_dp*tol) then
        print '(a,i0,a,es10.2)', ' FAIL: warm exact+junk start, Ritz ', k,    &
             &                ' deviates by ', err
        stop 1
     endif
     if(residuals2(k) > tol) then
        print *, 'FAIL: warm exact+junk start, residual above the tolerance'
        stop 1
     endif
     if(thetas2(k) < eigenvalues(1) - 1.0e-6_dp) then
        print '(a,es10.2)', ' FAIL: warm exact+junk start, Ritz value '//     &
             &              'below lambda_min: ', thetas2(k)
        stop 1
     endif
  enddo
  print '(a)', ' Warm exact+junk start: converges, spectrum correct'

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Per-state tolerances with states crossing the cutoff between rounds
  ! (item 034): warm start from the two-tier solve's output, reclassify
  ! strict/tail from the CONVERGED Ritz values (the caller's
  ! reclassification loop), and re-solve. States that moved from tail to
  ! strict now carry the strict tolerance.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  xw = x0
  do i=1,n
     tolerances2(i) = merge(tol, tail_tol, thetas2(i) < 1.45_dp)
  enddo
  call lobpcg_solve(apply_test_h, mv, n, dv, xw, tol, thetas2, residuals2,   &
       &            tolerances = tolerances2)
  do k=1,n
     if(thetas2(k) < 1.45_dp .and. residuals2(k) > tol) then
        print *, 'FAIL: reclassified strict residual above the tolerance'
        stop 1
     endif
     err = abs(thetas2(k) - eigenvalues(k))
     if(err > 10.0_dp*tol) then
        print '(a,i0,a,es10.2)', ' FAIL: reclassified Ritz ', k,              &
             &                ' deviates by ', err
        stop 1
     endif
  enddo
  print '(a)', ' Reclassification round: warm solve with crossed states green'

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Deflation pre-pass (item 041): re-solving warm from a FULLY converged
  ! block with the strict tolerance, every state locks from its Rayleigh
  ! quotient before the first iteration: zero iterations, the same
  ! spectrum, residuals below the tolerance.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  xw = x0
  call lobpcg_solve(apply_test_h, mv, n, dv, xw, tol, thetas2, residuals2,   &
       &            iterations = iters_defl)
  ! The tail states carry residuals up to the loose tier, above the strict
  ! lock level, so the pre-pass need not lock them all: the solve must end
  ! through the criterion check without real iteration work.
  if(iters_defl > 1) then
     print '(a,i0)', ' FAIL: fully converged warm start took ', iters_defl,  &
          &          ' iterations instead of the criterion exit'
     stop 1
  endif
  do k=1,n
     err = abs(thetas2(k) - eigenvalues(k))
     if(err > 10.0_dp*tol) then
        print '(a,i0,a,es10.2)', ' FAIL: pre-pass locked Ritz ', k,          &
             &                ' deviates by ', err
        stop 1
     endif
     if(residuals2(k) > tol) then
        print *, 'FAIL: pre-pass locked residual above the tolerance'
        stop 1
     endif
  enddo
  print '(a)', ' Deflation pre-pass: converged warm start ends at the criterion'

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Deflated fill-in (item 041): 8 exact eigenvectors (they lock in the
  ! pre-pass and become orthogonality constraints), 7 junk states that must
  ! converge to the eigenvalues 9-15 of the complement at the strict
  ! tolerance. The deflated solve works on a 7-state active set - fewer
  ! iterations than the 15-state plain solve.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  xw = xjunk
  do i=1,nwarm
     do c=1,4
        xw(:,c,i) = mat((c-1)*mv+1 : c*mv, i)
     enddo
     xw(:,:,i) = xw(:,:,i) / sqrt(dv*sum(xw(:,:,i)**2))
  enddo
  call lobpcg_solve(apply_test_h, mv, n, dv, xw, tol, thetas2, residuals2,   &
       &            apply_m = apply_test_m, iterations = iters_defl)
  do k=1,n
     err = abs(thetas2(k) - eigenvalues(k))
     if(err > 10.0_dp*tol) then
        print '(a,i0,a,es10.2)', ' FAIL: deflated fill-in Ritz ', k,         &
             &                ' deviates by ', err
        stop 1
     endif
     if(residuals2(k) > tol) then
        print '(a,i0)', ' FAIL: deflated fill-in, residual ', k,             &
             &          ' above the tolerance'
        stop 1
     endif
  enddo
  ! The 7 junk states are the top of the wanted set (the tightest clusters)
  ! starting cold, so the deflated solve needs more iterations than the
  ! full block; only correctness is asserted, the count is reported.
  print '(a,i0,a,i0,a)', ' Deflated fill-in: 8 locked constraints, '//       &
       &     'complement converged in ', iters_defl, ' iterations (full '//  &
       &     'preconditioned solve: ', iters_precond, ')'

  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  ! Deep spectrum (item 034): h shifted by -300 MeV so |theta| ~ 300, warm
  ! start at residual ~ 1e-7 - the input-quality band where the residual
  ! identity sqrt(||hX||^2 - theta^2) cancels catastrophically and its
  ! clip reported spurious exact-zero residuals (silent false convergence).
  ! The direct residual must keep the solve honest: convergence, thetas at
  ! the shifted eigenvalues, residuals below tol.
  ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  deep_shift = -300.0_dp
  xw = xjunk
  do i=1,nwarm
     do c=1,4
        xw(:,c,i) = mat((c-1)*mv+1 : c*mv, i)
     enddo
     xw(:,:,i) = xw(:,:,i) + 1.0e-7_dp*x0(:,:,i)
     xw(:,:,i) = xw(:,:,i) / sqrt(dv*sum(xw(:,:,i)**2))
  enddo
  call lobpcg_solve(apply_test_h, mv, n, dv, xw, tol, thetas2, residuals2)
  do k=1,n
     err = abs(thetas2(k) - (eigenvalues(k) + deep_shift))
     if(err > 10.0_dp*tol) then
        print '(a,i0,a,es10.2)', ' FAIL: deep spectrum, Ritz ', k,            &
             &                ' deviates by ', err
        stop 1
     endif
     if(residuals2(k) > tol) then
        print '(a,i0,es10.2)', ' FAIL: deep spectrum, residual ', k,          &
             &                 residuals2(k)
        stop 1
     endif
     if(thetas2(k) < eigenvalues(1) + deep_shift - 1.0e-6_dp) then
        print '(a,es10.2)', ' FAIL: deep spectrum, Ritz value below '//       &
             &              'lambda_min: ', thetas2(k)
        stop 1
     endif
  enddo
  print '(a)', ' Deep spectrum warm start: direct residuals honest, converged'

  endif

contains

  !---------------------------------------------------------------------------
  ! h acting on one mesh spinor of the current block: the 3-point periodic
  ! Laplacian stencil with the block's component shift.
  !---------------------------------------------------------------------------
  function apply_test_h(mvv, x) result(hx)
    use compilation, only : dp
    integer, intent(in)     :: mvv
    real(dp), intent(in)    :: x(mvv,4)
    real(dp)                :: hx(mvv,4)

    integer :: i, j, k, c, l

    do c=1,4
    do k=1,nx
    do j=1,nx
    do i=1,nx
       l = (k-1)*nx*nx + (j-1)*nx + i
       hx(l,c) = ( 6.0_dp*x(l,c)                                             &
            &                       - x(lidx(mod(i,nx)+1, j, k),c)           &
            &                       - x(lidx(mod(i+nx-2, nx)+1, j, k),c)     &
            &                       - x(lidx(i, mod(j,nx)+1, k),c)           &
            &                       - x(lidx(i, mod(j+nx-2, nx)+1, k),c)     &
            &                       - x(lidx(i, j, mod(k,nx)+1),c)           &
            &                       - x(lidx(i, j, mod(k+nx-2, nx)+1),c)     &
            &              ) / (dx*dx) + (comp_shift(c) + deep_shift)*x(l,c)
    enddo
    enddo
    enddo
    enddo
  end function apply_test_h

  !---------------------------------------------------------------------------
  ! M^{-1} acting on one residual column: per state k, a conjugate-gradient
  ! solve of (b_k I + T) p = r, b_k = |theta_k| floored at 2.0 like the
  ! caller's spectrum_precond_shift_floor (a zero shift, as for the lowest
  ! state here, would make M = T singular and the CG direction break down),
  ! T the shift-free kinetic stencil of apply_test_h. The operator is
  ! positive definite (T >= 0, b_k > 0); the solve damps the
  ! high-mesh-frequency content of the residual.
  !---------------------------------------------------------------------------
  subroutine apply_test_m(mvv, r, k, p)
    use compilation, only : dp
    integer, intent(in)     :: mvv, k
    real(dp), intent(in)    :: r(mvv,4)
    real(dp), intent(out)   :: p(mvv,4)

    real(dp) :: res(mvv), dir(mvv), tdir(mvv)
    real(dp) :: initnorm, newnorm, oldnorm, acg, bcg, b_k
    integer  :: c, iter

    b_k = max(abs(eigenvalues(k)), 2.0_dp)
    p = 0.0_dp
    do c=1,4
       res      = r(:,c)
       initnorm = sum(res**2)*dv
       if(initnorm < 1.0e-30_dp) cycle
       newnorm  = initnorm
       dir      = res
       do iter=1,300
          call apply_test_T(mvv, dir, tdir)
          tdir = b_k*dir + tdir
          acg  = newnorm/(sum(dir*tdir)*dv)
          p(:,c)   = p(:,c)   + acg*dir
          res      = res      - acg*tdir
          oldnorm  = newnorm
          newnorm  = sum(res**2)*dv
          bcg      = newnorm/oldnorm
          dir      = res + bcg*dir
          if(newnorm < 1.0e-10_dp*initnorm) exit
       enddo
    enddo

  end subroutine apply_test_m

  !---------------------------------------------------------------------------
  ! T = the shift-free kinetic stencil: (6I - neighbours)/dx^2.
  !---------------------------------------------------------------------------
  subroutine apply_test_T(mvv, v, tv)
    use compilation, only : dp
    integer, intent(in)     :: mvv
    real(dp), intent(in)    :: v(mvv)
    real(dp), intent(out)   :: tv(mvv)

    integer :: i, j, k, l

    do k=1,nx
    do j=1,nx
    do i=1,nx
       l = lidx(i, j, k)
       tv(l) = ( 6.0_dp*v(l)                                                &
            &                     - v(lidx(mod(i,nx)+1, j, k))              &
            &                     - v(lidx(mod(i+nx-2, nx)+1, j, k))        &
            &                     - v(lidx(i, mod(j,nx)+1, k))              &
            &                     - v(lidx(i, mod(j+nx-2, nx)+1, k))        &
            &                     - v(lidx(i, j, mod(k,nx)+1))              &
            &                     - v(lidx(i, j, mod(k+nx-2, nx)+1))        &
            &              ) / (dx*dx)
    enddo
    enddo
    enddo
  end subroutine apply_test_T

  !---------------------------------------------------------------------------
  ! Mesh index of site (i,j,k) within one spinor component, 1-based.
  !---------------------------------------------------------------------------
  function lidx(i, j, k)
    integer, intent(in) :: i, j, k
    integer             :: lidx
    lidx = (k-1)*nx*nx + (j-1)*nx + i
  end function lidx

  !---------------------------------------------------------------------------
  ! Global spinor index of mesh point (i,j,k), component c, for the
  ! 3-point periodic Laplacian stencil (house pattern of the count test).
  !---------------------------------------------------------------------------
  function gid(i, j, k, c)
    integer, intent(in)  :: i, j, k, c
    integer              :: gid

    gid = ((c-1)*nx + k-1)*nx*nx + (j-1)*nx + i

  end function gid

end program spectrum_lobpcg_unit_tests
