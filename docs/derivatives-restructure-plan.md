# Restructuring plan: `derivatives.f90` and the Coulomb finite differences

Status: **in progress** — this document tracks the restructuring of the
derivative machinery of MOCCa and the steps that remain.

## Goal

1. Make the `derivatives` module **unit-testable in isolation**: a test
   driver should be able to link `compilation.f90`, `geninfo.f90`,
   `derivatives.f90` and its submodule alone, and exercise the derivative
   operators against analytic results without building (or even compiling)
   the rest of MOCCa.
2. Move the finite-difference machinery that currently lives in
   `coulomb.f90` into a **submodule of `derivatives`**, so that the Coulomb
   discretisation is owned by the derivatives module, is applied with the
   same usage pattern as the Lagrange derivatives (initialize once, then
   apply), and no longer depends on private state of the Coulomb module.

## What has been done (branch `vibe/derivatives-submodule-f0dd85`)

- `src_orig/derivatives.f90`
  - Explicitly declares its dependency on `geninfo` (mesh geometry and the
    error routine `stp`); everything else is module-local.
  - Declares the module data of the enlarged Coulomb box: the number of
    boundary points `BC` (with the same `USE_Periodic`-dependent defaults as
    before) and the offsets `coul_offset_x/y/z` of the physical mesh inside
    the enlarged box.
  - Declares the finite-difference interface as separate module procedures:
    `initialize_fd_laplacian(order)` and `coulomb_laplacian(f,sx,sy,sz)`.
- `src_orig/derivatives_fd.f90` (new): `submodule(derivatives) derivatives_fd`
  - Holds the stencil coefficients (`CoulCoefs_3/5/7/9`, including the
    legacy CR8 normalisation of the 9-point stencil, moved verbatim from
    `coulomb.f90`) and the half-width `fd_order`; both are private to the
    submodule.
  - `initialize_fd_laplacian(order)`: builds the stencil for the requested
    order and sets `BC`; idempotent (repeated calls are no-ops), replacing
    the lazy `if(.not.allocated(CoulCoefs))` block of `coulomb_solver`.
  - `coulomb_laplacian(f,sx,sy,sz)`: moved verbatim from `coulomb.f90`; the
    `$REDUX/$REDUY/$REDUZ` comment markers were replaced by run-time
    branches on the `reduX/reduY/reduZ` parameters of `geninfo` (compile-time
    constants after preprocessing, so the optimiser removes the dead
    branches). This makes the boundary treatment visible in every
    compilation, instead of appearing only in Coulomb-solver compilations.
  - `clean_fd_laplacian()`: releases the stencil.
- `src_orig/coulomb.f90`
  - No longer owns any finite-difference state: `CoulCoefs`, `BC` and the
    `coul_offset_*` variables, the four hardcoded stencil arrays and the
    `coulomb_laplacian` function were removed.
  - Reaches the operator and the box geometry by use association from
    `derivatives`; `coulomb_solver` calls `initialize_fd_laplacian(coulorder)`.
    All call sites (`conjug_grad`, `setup_coulomb`, `IO.f90`,
    `functional.f90`, ...) are unchanged.
- Build system
  - `Makefile`: `derivatives_fd.f90` added to `MF_SRC` and `FAM_SRC`
    (immediately after `derivatives.f90`, so module files are generated in
    the right order).
  - `src_heph/preprocess.py`: `derivatives_fd.f90` added to
    `no_process_files` (the submodule is template-free by construction).

## Verification performed

- `make mf` and `make fam` (gnu-serial, `configs/default.py`) build cleanly;
  no changes in compiler diagnostics.
- Numerical properties of the moved machinery, checked to machine precision:
  - every stencil satisfies `sum(CoulCoefs) = 0` and
    `sum(l^2 CoulCoefs(l)) = 2`, hence quadratic functions are
    differentiated exactly on the interior and on the reflected boundary
    planes of the enlarged box, for stencil orders 1-4;
  - linear functions (with the odd-reflection treatment) differentiate to
    zero exactly.
- Spectral accuracy of the Lagrange derivatives is unchanged: the first
  derivatives and the laplacian of an even Gaussian `exp(-r^2/2)` on the
  mesh (dx = 0.8 fm) match the analytic results to ~2e-4.

## Next steps (for the next instance)

1. **Unit test** (skipped in this PR on request): add
   `testing/unit/derivatives_unit_test.f90` plus a documented
   `testing/unit/derivatives_unit_tests.sh` driver, following
   `docs/user-guide/test-writing.md`. The driver should compile
   `compilation.f90`, `geninfo.f90`, `derivatives.f90` and
   `derivatives_fd.f90` from `build/$(CONFIG)/src_mf/` (after
   `make all_src CONFIG=$(CONFIG)`), set `nx/ny/nz/dx` directly, and check:
   - `initialize_fd_laplacian(order)` for order 1-4: `BC == order`;
   - `coulomb_laplacian` on quadratics: exactly `6.0` on the covered planes
     (machine precision), for both the reflected and the Dirichlet
     (non-reduced axes) path; the latter needs a temporary config with
     `REDUCE = [0,0,0]`;
   - `coulomb_laplacian` on linear functions: exactly `0.0`;
   - `derive_X/derive_lap` of an even Gaussian: agreement with the analytic
     results to 2e-3 (measured: ~6e-4 and ~2e-4).
2. **Make the `geninfo` re-export explicit**: `derivatives.f90` currently
   uses `geninfo` as a whole, which silently re-exports everything to all
   consumers of `derivatives` (e.g. `precondition.f90` receives `dv`
   through it). Switching to an explicit only-list breaks those hidden
   channels; audit every consumer of `derivatives` (precondition,
   cranking, densities, functional, gennilsson, mocca, moments,
   wavefunctions, IO) with the compiler and add the missing names.
3. **Periodic case** (secondary): the periodic branch of
   `coulomb_laplacian` still uses the wrapped `cycle` construction; give it
   the same run-time treatment as the nonperiodic one and cover it by the
   unit test (a `PASTA` build).
4. **Documentation**: mention the finite-difference operators of the
   derivatives module in `docs/user-guide/` alongside the Lagrange
   derivatives.
