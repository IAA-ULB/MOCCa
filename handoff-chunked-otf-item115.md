# Handoff — chunked OTF derivative cache (item 115), WIP with an unresolved bug

## RESOLVED (2026-12-18, second session)

The bug was not the chunking. Three rewritten marker lines carried a
spurious `!$` prefix, which Hephaestos does not recognize as a marker
(markers must start at column 1):

- `src_orig/densities_perturbed.f90`: `!$TR  weight_sym = 2*weight_sym` -> the
  TR factor-two became a commented line; densities came out EXACTLY half
  of the correct value (verified by checksum instrumentation), which
  corrupted the potentials, the sphamil diagonalization, the iteration-0
  listing and S_free. This also explains why the failure was independent
  of kcach (kcach=1 failed identically).
- `src_orig/densities_offdiag.f90`: same for `weight_asym`.
- `src_orig/densities_sphamil.f90` (x2): `!$OMP_DENSITY_VARS` -> the first
  generated private variable (D_I_I) was lost from the OMP PRIVATE clause
  (race in OpenMP builds only).

Fix: bare `$TR` / `$OMP_DENSITY_VARS` at column 1. Verified:
fam_store_derivatives.sh passes in NLO and NLO-T; fam_unit_tests.sh NLO
(--parameterisation SLy4) passes; fprettify/fortitude clean. Pitfall
recorded in docs/map.md (Gotchas). Remaining: throughput re-benchmark
(400-state, 1/4/8/32 threads) against handoff-benchmark-store-derivatives.md.

The "contradictory observations" below were red herrings caused by the
halved densities; the debugging artifacts are kept for reference only.

Repo: `/home/ryssens/Documents/Codes/MOCCa`, branch `vibe/fam-store-derivatives-false`
(uncommitted working-tree changes). Org item: `spectrum/115_fam_otf_granularity_plan.org`.
Read that item first; this file is the implementation-state companion.

## Design being implemented (approved)

`store_derivatives=.false.` in FAM recomputes spwf derivatives inside pair
loops: O(n^2) `Derive_tot` calls per GMRES mat-vec where O(n) would do, and
the parallelism rides on small DGEMMs (thread contention: x3.7 wall time at
32 OMP threads). Fix: chunked derivative cache — per symmetry block, cache
the derivatives of `kcach = 32` inner (J-side) waves in a SHARED scratch
(`DendPsiJ(:,:,:,:)` 4-dim, `kcach` slots, allocated once per call), pair the
cache against each outer (I-side) wave whose derivatives live in a
thread-private single slot. Derive calls drop to n + n^2/kcach. Cache memory
is fixed (~40 MB), independent of symmetry breaking (this was the design
requirement: no per-block slab, blocks can be ~n/2 in low-symmetry builds).

## Changes made (working tree, NOT committed)

- `src_heph/heph_densities.py`: the 6 OTF expression variants now take the
  J-side slot index from the variable `c` instead of literals ('2'->'c'
  offdiag, '1'->'c' sphamil ME). I-side index stays '1'.
- `src_orig/densities.f90`: added `integer, parameter :: kcach = 32` after
  `implicit none`.
- `src_orig/densities_perturbed.f90` (densit_offdiag_ph_symmetric),
  `src_orig/densities_offdiag.f90` (densit_offdiag_ph_antisymmetric):
  restructured OTF branch: chunk loop `do jc = si, si+N-1, kcach`, OMP DO
  fill of the cache, OMP DO over outer wave_i, inner c loop with weights and
  `$EXPRESSION_OFFDIAG_*_OTF`. DendPsiI now (mv,3,4,1) private per thread.
- `src_orig/densities_sphamil.f90` (calc_sphamil_me_sym/_antisym): same
  restructure; expressions `$EXPRESSION_SPH_SYM_OTF`/`$EXPRESSION_SPH_ANTISYM_OTF`.
  Note: OMP PARALLEL clause was rewritten (added c, jc, nw to PRIVATE;
  DendPsiJ/DenddPsiJ to SHARED).
- evolution.f90 was deliberately NOT touched (already O(n) per wave).

Builds pass: NLO, NLO-T, LO (mf+fam). Unit tests pass
(`testing/unit/fam_unit_tests.sh NLO --parameterisation SLy4`; the script's
default t0t3 param requires the LO exe - unrelated).

## THE BUG (unresolved)

`testing/integration/fam_store_derivatives.sh -e NLO` fails with the new
code: S_free(otf) = 1.3903264309389511 vs stored 1.4158332904777500;
S(omega) 3.49 vs 1.83. Without the changes (git stash) the test passes.

Reproduces deterministically in a plain serial debug build
(`make INCLUDE=gnu-debug CONFIG=NLO fam`, -fbounds-check: NO out-of-bounds
triggered) in /tmp/vcheck. The corruption is visible already in the
iteration-0 spwf listing (`full_printout(0)` in fam_run.f90:178): neutron
state 8 shows E=-8.116, d2h=6.4E+00 instead of E=-20.554, d2h=7.6E-07. The
listing energies come from `apply_subspace_rotation` over
`sphamil = Calc_Sphamil(potentials, .true.)` — which resolves to
evolution.f90's `calc_sphamil`, NOT touched by the changes. The stored leg of
the same binary on the same mf.wf is fine.

Contradictory observations that may guide the next agent:
- One famtest_keep run produced a CORRECT free response (S_free=1.4158, 8
  GMRES iterations, final dh 3.036E+01 = stored value) but still failed the
  strength check; a clean rerun produced a wrong free response (1.3903).
  The harness fam logs all overwrite
  `testing/integration/logs/fam_store_derivatives={true,false}.NLO.fam.out`,
  so always check timestamps before trusting a log.
- IMPORTANT PITFALL: all my earlier "passing" A/B runs in /tmp/fambench* ran
  a STALE binary (commit bc311929, built 09:51, no current changes) — the
  A/B conclusions from those runs are void. Verify any run's binary via the
  banner (commit hash + OpenMP flags) before trusting it.
- MF runs also look nondeterministic at first sight (mf.wf md5 differs per
  run) but this is likely benign (header metadata or LAPACK rotations;
  stored legs agree to 1e-13 in S_free). User points out HF
  diagonalisation (apply_subspace_rotation, LAPACK) is not deterministic
  across thread counts — phase/degenerate-space choices only, must not
  affect the strength.

## Debug artifacts (all gitignored or /tmp, safe to delete)

- `/tmp/vcheck/`  : clean A/B with the new binary; reproduces the failure
  (o_true.txt correct, o_false.txt wrong; o_dbg.txt = debug build).
- `/tmp/fambench/{dbg,probe,bisect,decisive}/` : earlier manual A/B dirs
  (STALE binaries — do not trust their results).
- `testing/integration/famtest_keep.sh`, `testing/functions_keep.sh` :
  harness copies that keep work dirs (functions_keep.sh replaces teardown
  rm by `mv work work-kept`). `integration/otf_work.tar`,
  `integration/otf_mf.md5`, `integration/work-kept/` : snapshots.
- `integration/mf.wf`, `integration/work-kept/work/` : frozen states from
  failing runs.

## Suggested next steps

1. Reproduce: `/tmp/vcheck` has everything; or rerun the integration test.
2. Diff the OLD vs NEW generated OTF expressions carefully
   (build/NLO/src_fam/densities_*.f90; regenerate old ones via
   `git stash && make CONFIG=NLO fam` if needed) — verify the J/I pairing
   and that `c` indexes the J cache consistently in ALL expression variants
   (sphamil sym/antisym, offdiag sym/antisym; beware generator
   symmetrization variants that may swap sides).
3. Check the weights/globals: in densities_perturbed the weight uses
   `spwf_map(wave_j)` — make sure the fill phase and eval phase agree on
   wave_j and that `wave_global_*` are set in the right loops.
4. If still stuck, bisect: revert densities_sphamil.f90 to HEAD, add a dummy
   `c = 1` compatibility (keeps old O(n^2) behavior, generator consistent),
   rebuild, test. Then the same for the density files.
5. After the fix: fam_store_derivatives.sh in NLO AND NLO-T, unit tests,
   then the throughput re-benchmark (400-state, 1/4/8/32 threads) against
   `handoff-benchmark-store-derivatives.md`, and update org item 115.
