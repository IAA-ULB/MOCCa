# Hand-off: LOBPCG mean-field evolution — status and the mixing plan

Working notes for a future instance picking up the LOBPCG evolution work
on the branch `vibe/lobpcg-meanfield-fd9e2b`. Assumes AGENTS.md context.
The org registry item for the plan below is
`spectrum/069_lobpcg_anderson_mixing.org` (ID 069).

- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

## 1. Where things stand

All of this is on `vibe/lobpcg-meanfield-fd9e2b`, merged from
`derivatives-submodule-dev` (67abd3b5):

1. `Evolve_lobpcg` (src_orig/evolution.f90): fixed-block LOBPCG per
   symmetry block, warm-started, dispatch by `strategy='LOBPCG'` in
   `&evolution`. Serial and HF/BCS only; errors out for MPI and HFB.
2. The preconditioner `lobpcg_apply_m` applies the shifted Kronecker
   inverse Laplacian directly, `(b_k + a_kin D)^-1 =
   (1/a_kin)(D + b_k/a_kin)^-1` per spinor component via `Derive_inv_lap`
   (commit 29af8357). This replaced a per-component CG solve.
3. The potentials are combined once per solve; `lobpcg_apply_h` uses
   `apply_sphamil_prec` (commit 8d4fd10a).
4. Fixed on the way (blocking, pre-existing): the item-043 diagnostics in
   `spectrum_lobpcg_module.f90` evaluated `residuals(k)` with `k=0`
   inside a single `.or.` — Fortran does not short-circuit; every
   `Evolve_lobpcg` run crashed under bounds checking. Nested branches.

### Benchmarks (minimal.sh NLO variant with `strategy='LOBPCG'`)

O16/SLy4, 12^3 mesh, gfortran -O3, serial, idle machine, 3 runs each:

| Configuration                          | Wall clock     |
|----------------------------------------|----------------|
| CG preconditioner                      | 28.2–29.7 s    |
| Direct inverse-Laplacian preconditioner | 11.3–11.4 s   |
| + one-time combine (commit 8d4fd10a)   | 10.7–10.9 s    |
| Heavy-ball (default strategy)           | 2.9–3.1 s      |

Key observations from the timer tables:

- The SCF trajectory is bit-identical between CG and direct
  preconditioner (617 SCF iterations, 614 inner LOBPCG iterations,
  energy -128.513125 MeV): the CG was already near-exact, the 2.5x is
  purely cheaper preconditioner applications.
- Steady state is ~1 inner LOBPCG iteration per symmetry block per SCF
  update (6 summed over the active blocks; 35 on the cold first
  iteration, decaying within ~18 SCF iterations). That is the floor the
  algorithm admits; capping via `lobpcg_inner_iter` buys nothing here.
- After the preconditioner fix the bottleneck is the h applications
  (~48% of the run: potential action 26%, on-the-fly derivatives 22%),
  then the projected eigensolve (11%), then preconditioner (7%) and
  orthonormalization (6.5%). The projected-eigensolve items (org 042)
  matter at hundreds of states per block, not here.

### Open loose ends

- ~~A clean idle-machine timing of commit 8d4fd10a~~ Resolved:
  11.26–11.37 s → 10.70–10.93 s (~4.3%, the copy+combine share),
  trajectory and energy unchanged.
- ~~Benchmarking recipe (nothing committed)~~ Committed as
  `testing/benchmarks/scf_strategy_bench.sh` (harness) and
  `testing/benchmarks/scf_strategy_bench_plots.py` (plots).
- The local `make.inc` was switched from -O0 (bounds check) to -O3 for
  the benchmarks. Revert the OPTFLAGS line for debug work; a make.inc
  change does not trigger recompiles (AGENTS.md).

### State-count scaling on the minimal test (this branch, commit 051e0d1)

The three strategies run on the minimal.sh case (O16/SLy4, 12^3 mesh,
gfortran -O3, serial, empty `&scfiteration`/`&pairing`) with
`nwn = nwp` = 10 to 30 in steps of 5, 3 runs each, all converging to
-128.513125 MeV. The preconditioned/unpreconditioned LOBPCG pair is
selected by `lobpcg_precondition` in `&evolution`; total h applications
are counted in `apply_sphamil_prec` (printed at the end of every run).
Raw numbers: `docs/assets/scf_strategy_benchmark/results.csv`; plots:
`plot_iterations.png`, `plot_walltime.png`, `plot_happs.png` there.

| n/block | Heavy-ball (iters / h-apps / s) | LOBPCG (iters / h-apps / s) | LOBPCG + precond. (iters / h-apps / s) |
|--------:|--------------------------------|-----------------------------|----------------------------------------|
| 10 | 86 / 2 541 / 0.91 | 117 / 16 366 / 4.66 | 111 / 7 734 / 2.51 |
| 15 | 86 / 3 401 / 1.27 | 116 / 22 672 / 6.30 | 114 / 10 266 / 3.41 |
| 20 | 86 / 4 261 / 1.50 | 114 / 26 594 / 7.96 | 114 / 12 378 / 3.96 |
| 25 | 86 / 5 121 / 1.80 | 114 / 37 448 / 12.33 | 114 / 17 006 / 5.75 |
| 30 | 86 / 5 981 / 2.07 | 115 / 48 202 / 18.02 | 114 / 21 526 / 7.86 |

Observations:

- The SCF iteration count is essentially independent of the block size
  for all three strategies (86 for heavy-ball, ~114 for LOBPCG): on this
  spherical, small-gap case the outer iteration count is set by the
  potential self-consistency alone, not by the spectrum size. The cost
  of extra states is purely per-iteration work.
- Heavy-ball is the cheapest at every size on this case, and its total
  h applications scale linearly (~2 per spwf per SCF iteration plus a
  fixed estimation overhead). Its SCF trajectory is the slowest to
  converge per iteration in principle, but the per-iteration cost is so
  much lower that LOBPCG does not compete here — as expected, the route
  by which LOBPCG beats heavy-ball is §2 (Anderson mixing), not the
  exact eigensolve itself.
- The preconditioner halves both the h applications and the wall time
  at every block size (e.g. 48 202 → 21 526 applications at 30
  states/block, 18.0 → 7.9 s): the unpreconditioned basis needs many
  more LOBPCG iterations per block solve, while the shifted
  inverse-Laplacian preconditioner keeps the steady state near one
  inner iteration per block.
- The SCF trajectory is bit-identical across repeats (deterministic
  RNG seeding); only the wall time fluctuates, and by <5% between
  repeats.
- The ~114-SCF-iteration trajectory here is much shorter than the 617
  recorded above for the earlier prototype; the SCF path of the
  evolution has changed since those numbers were taken. The wall times
  above are therefore not comparable to the benchmark table above
  either (different machine and toolchain in addition).

### Fixed-budget runs: 48Ti, 16^3 mesh, 200 SCF iterations (commit e3a62d3)

Same three strategies on 48Ti (Z=22, N=26, SLy4), 16^3 mesh, dx = 1 fm,
with the state counts of both isospins grown in lockstep:
(nwp, nwn) = (15,20), (20,25), (25,30), (30,35). maxiter = 200, 3 runs
each; no run is stopped early, but the achieved state is reported
instead of convergence: the final energy E, the last per-iteration
energy change DE and the average spwf dispersion d2h of the final
iteration. Raw numbers: `results_Ti48.csv` next to the O16 CSV; plots
`Ti48_plot_d2h.png`, `Ti48_plot_DE.png`, `Ti48_plot_walltime.png`,
`Ti48_plot_happs.png`.

All strategies reach the same energy to within 3E-7 MeV,
E = -418.325974 MeV, but the quality of the achieved state differs
sharply:

| (nwp,nwn) | Heavy-ball (s / d2h / h-apps) | LOBPCG (s / d2h / h-apps) | LOBPCG + precond. (s / d2h / h-apps) |
|----------:|------------------------------|---------------------------|--------------------------------------|
| 15/20 | 6.5 / 2.0E-07 / 8 186 | 39.4 / 6.1E-09 / 55 936 | 15.8 / 2.9E-11 / 20 395 |
| 20/25 | 8.1 / 2.0E-07 / 10 186 | 55.5 / 5.4E-09 / 70 487 | 20.6 / 2.7E-11 / 25 506 |
| 25/30 | 9.7 / 2.0E-07 / 12 186 | 76.3 / 5.2E-09 / 88 291 | 27.6 / 2.5E-11 / 31 098 |
| 30/35 | 12.0 / 2.0E-07 / 14 186 | 104.2 / 5.1E-09 / 107 491 | 35.4 / 2.4E-11 / 36 962 |

Observations:

- Both LOBPCG variants satisfy ALL of the code's convergence criteria
  (including the 1E-11 MeV energy target) within the 200-iteration
  budget, at every state count: `DE` of the last iteration is ~7E-12
  MeV. Heavy-ball does not: its d2h stalls at 2E-07 (independent of
  the state count, i.e. the plateau is potential-mixing-limited, not
  spectrum-limited) and its last DE is 4.6E-11 MeV, just outside the
  energy criterion.
- The achieved d2h hierarchy is 2.5E-11 (preconditioned LOBPCG) <
  5E-09 (plain LOBPCG) < 2E-07 (heavy-ball): the exact eigensolve
  buys 2-4 orders of magnitude of dispersion at equal iteration
  budget, and the preconditioner buys another ~200x over the
  unpreconditioned basis at ~2.6x fewer h applications and ~3x less
  wall time.
- Heavy-ball remains the fastest per run at every state count (its
  per-iteration cost is one h application per spwf), but it is the
  only strategy that fails the convergence test in 200 iterations.
- Caveat (org 043 pathology in sight): on the SAME nucleus with a
  20^3 mesh and (nwp,nwn) = (15,20), the preconditioned LOBPCG had
  NOT converged by iteration ~740 (energy frozen at -451.878 MeV,
  0.3 MeV above the converged -452.172 MeV of heavy-ball, which
  needed 1929 iterations there). The stall appears when the mesh (and
  with it the weakly-bound box spectrum) grows; at 16^3 it is absent.
  Worth a dedicated investigation before trusting LOBPCG at Pb208
  scale.
- Negative result: loosening the tail criterion does nothing. With
  `lobpcg_tail_criterion` = 10 MeV instead of 1 MeV (now an input,
  default unchanged), the (30/35) run above reproduces the same
  trajectory bit-for-bit at the same cost (36 730 vs 36 962 h
  applications, same 92 SCF iterations, same energy): the tail states
  were never the binding constraint.
- Negative result: capping the reclassification rounds changes
  nothing. With the `nround` loop capped at 2 (and a warning print
  replacing the abort when the classification does not stabilize),
  the (30/35) run is again bit-identical (36 962 h applications,
  92 SCF iterations, same energy, same d2h) and the cap never
  engages: the strict/tail mask is stable after ONE round at every
  SCF iteration, cold phase included. The earlier reading of a
  6-round churn (~23 solve calls per SCF iteration) was a parsing
  error - those were the inner LOBPCG iterations, not solve calls.
  The reclassification machinery is not a cost driver here.
- Where the h applications actually go at (30/35): ~4 solve calls per
  SCF iteration (one per block), each opening with a deflation
  pre-pass that applies h to ALL states of the block: 4 x 65 = ~260
  of the ~400 per-SCF-iteration applications are pre-pass re-checks,
  two-thirds of them on unoccupied states; the remainder are the
  inner LOBPCG iterations of the active set (~20 early, decaying to
  1 per block). The structural lever that matters is therefore the
  pre-pass: cache converged tail states across SCF iterations (their
  only role is the classification; skip their h application unless
  they sit within a margin of the Fermi energy or the mask moved).
- Positive result: the strict criterion is loose in an exactly
  bounded way. With `lobpcg_residual_criterion` = 1E-3 instead of
  1E-4 MeV (cache off), the (30/35) run keeps the IDENTICAL
  92-iteration SCF trajectory at 28 314 h applications (-23%) and
  28.0 s (-21%); the energy agrees with the 1E-4 run to 1E-10 MeV and
  the plateau d2h is unchanged (2.6E-11 vs 2.4E-11). The plateau
  dispersion is set by the potential self-consistency, not by the
  spwf residual criterion: the warm-started solves exit at residuals
  far below the criterion, so loosening it only trims the early-phase
  iterations. The free range ends near 1E-2, where the per-state
  dispersion (~criterion^2) meets the 1E-5 d2H convergence target.
- The free range extends to 1E-2: 93 SCF iterations (one more than
  baseline), 21 725 h applications (-41%), 19.8 s, energy agreeing to
  2.5E-8 MeV, d2h plateau 3.75E-09. Head-to-head with heavy-ball at
  the same (30/35) case: heavy-ball needs 229 SCF iterations
  (16 187 h applications, ~8 s wall, d2h plateauing at 1.8E-08 - its
  mixing-limited floor). Per dispersion quality LOBPCG@1E-2 is
  cheaper from d2h ~1E-7 down (it reaches 1E-07 with ~9 300
  applications where heavy-ball needs ~14 800, and heavy-ball can
  never go below ~1.8E-08); for plain full convergence heavy-ball
  remains ~25% cheaper in h applications and ~2.5x faster in wall
  time, because its per-iteration cost is ~3x lower (71 vs 234
  applications/iteration).
- The optimum is near 1E-2: at 1E-1 the trajectory lengthens (113 SCF
  iterations, 17 021 h applications, 16.6 s), the energy drifts to
  -418.3259726324 (+2E-6 MeV) and the d2h plateau degrades to
  4.3E-07 - WORSE than heavy-ball's 1.8E-08 mixing floor. Below the
  sweet spot the extra precision is paid for but wasted (the plateau
  is set by the self-consistency); above it the sloppy near-Fermi
  states pollute the density and the SCF needs more iterations to
  drag them along. The criterion should scale with the convergence
  target, and 1E-2 (d2h ~ 4E-09) is the spot for this class of case.
- Anderson mixing (mixingscheme=1, Kerker-preconditioned updates,
  mixstepsize=1.0) under LOBPCG@1E-2 + preconditioner, 48Ti (30/35),
  16^3: depth 10 converges in 57 SCF iterations (vs 93 plain, 229
  heavy-ball - the section-2 thesis confirmed), 39 825 h applications,
  43.5 s, at a MACHINE-PRECISION fixed point: d2h = 1.4E-16, energy
  -418.3259746662 (2E-7 below the plain-mixing values, which carry
  their residual noise). Depth 5: 69 iterations, 47 245 applications,
  d2h 8.2E-17 - depth 10 is better, as the plan expected. Caveat: the
  extrapolated potential steps are large, so the warm-started inner
  solves work ~3x harder per iteration (699 vs 234 applications per
  SCF iteration): in h applications AND wall time, plain 1E-2 mixing
  (21 725, 19.8 s) still beats Anderson on this small case, and
  heavy-ball remains cheapest of all (~8 s). The combination to
  explore next: Anderson + the cheap per-iteration levers (criterion
  scaled to the step size, or fixed-iteration inner solves whose
  residual noise sits below the Anderson residual), which is exactly
  plan item 5.
- Prototype status (on-the-fly classification + tail cache, flagged
  `lobpcg_tail_cache`, default off and verified bit-identical when
  off): NOT working yet. Both variants tried - promotion margin 2 MeV,
  and margin-0 promotion with a 3-iteration cache age expiry - fail
  the same way: the SCF needs >200 iterations instead of 92 (d2h
  plateaus at ~2E-09). The in-solve promotion is not equivalent to
  the caller's re-solve rounds; the remaining divergence channel is
  not pinned down (suspects: cached states' stale thetas feeding the
  strict-mask prediction and the Fermi-energy criterion, and the
  pre-pass early-exit path interacting with the endgame). Diagnose
  before trusting; the flag keeps the default path safe meanwhile.

The follow-up scope that this session's evidence motivated - a
Chebyshev-filtered evolution, HFB-first, with Anderson now and Broyden
as the mixer upgrade - lives in `chebyshev-evolution-scope.md`.

## 2. The plan: Anderson/DIIS mixing under LOBPCG

### 2.1 What exists already

No new algorithm is needed. `AndersonMixPotentials`
(src_orig/scfiteration.f90, compiled for $FAM == 0) is Anderson
acceleration on preconditioned potential updates, in the Herbst–Levitt
formulation (arXiv:2109.14018). It is dispatched by `mixingscheme = 1`
in `&scfiteration`, depth from `memory`, step from `mixstepsize`. The
history (`Potential_iterates`, `Potential_updates`) is maintained by
`save_potential_history` (functional_potentials.f90); the stored updates
are already preconditioned by `precondition_potentials` (Kerker-type
high-pass, `kerker_k0`; Skyrme fields via the $POTENTIALPRECON block).

So the input keywords already exist; no interface change is needed
unless their semantics change.

### 2.2 Why it never worked with heavy-ball (and why LOBPCG is different)

Anderson/DIIS requires a deterministic fixed-point map: the density —
hence the output potentials — must be a single-valued function of the
input potentials, i.e. the spwfs fed to the density must be the exact
eigenstates of the current potential. With heavy-ball they lag (partial
gradient-flow step plus momentum), so R(V_n) depends on the whole spwf
trajectory, not on V_n alone. The residual `δF_n = P^-1(F(R_n) - V_n)`
then conflates potential self-consistency error with spwf lag; the lag
is history-dependent, so the Anderson subspace mixes iterates that do
not lie on any single fixed-point map. Ill-conditioned Gram matrices
(the routine prints a condition number for exactly this reason) and
extrapolation that amplifies instead of accelerating follow.

With the LOBPCG evolution the spwfs are the (near-)exact lowest
eigenstates of the current potentials at every SCF iteration, so
V -> F(R(V)) is a true single-valued fixed-point map and `δF_n` measures
pure potential inconsistency. This is the standard DFT pairing —
converged inner eigensolve + preconditioned DIIS/Anderson outer loop.
Expectation: the 617-iteration SCF trajectory on minimal.sh compresses
substantially; this is the route by which LOBPCG could beat heavy-ball
overall.

### 2.3 Work items

In dependency order:

1. **Regularize the least-squares.** `AndersonMixPotentials` already
   diagonalizes the Gram matrix for its condition diagnostic and then
   ignores it, solving with DSYSV instead. Solve in the eigenbasis and
   drop eigenvalues below a cutoff (regularized pseudo-inverse). Few
   lines; the DSYEV is already there. This is the classic DIIS
   robustness fix and the reason the condition number was printed.
2. **Silence the debug output.** The condition number, `MIXCOEFFS` and
   2x2-submatrix prints fire every SCF iteration; put them behind
   `printiter` or delete them.
3. **Clear the history on regime jumps.** Stale iterates poison the
   subspace whenever the map changes discontinuously: the potential
   freeze logic (`freezeiter` / `d2H_freeze` release in
   iterate_mean_field), pairing-window changes, spectrum reclassification
   events. Add a history reset at those points.
4. **Failure guard.** Herbst–Levitt's paper is actually about a robust
   line search; MOCCa took the mixing without it. Cheap fallback: if
   the new residual norm is worse than the plain preconditioned
   update's, take the plain update and reset the history.
5. **Inner-solve noise floor.** `lobpcg_residual_criterion` is 1e-4;
   the Anderson Gram matrix is built from potential differences that
   shrink toward that noise level exactly when acceleration matters
   most. Decide (with Ryssens): tighten the criterion when
   `mixingscheme > 0`, or scale it to the convergence target, or
   budget the final precision explicitly.
6. **Optionally:** depth and step-size defaults. `memory` controls the
   subspace; keep it modest (5–10). Memory cost is `memory` x full
   potential vector; the Gram matrix costs O(memory^2 * mv) per
   iteration — negligible next to the block solves.

Both `Evolve_lobpcg` and `AndersonMixPotentials` are serial; no MPI
conflict. No `$`-marker regions are touched by items 1–4 beyond the
existing $POTENTIALPRECON preconditioning path; build at least NLO and
one TR-broken/parity config anyway per AGENTS.md.

### 2.4 Test plan and acceptance

1. minimal.sh NLO variant, `strategy='LOBPCG'` + `mixingscheme=1`,
   depth 5: SCF iteration count should drop well below 617 at
   unchanged final energy (-128.513125 MeV, 1 keV tolerance). Minimal
   is spherical and easy — treat the gain here as a lower bound.
2. A denser-spectrum case (deformed nucleus, weakly-bound states;
   Pb208-scale once org 043's classification stall is under control).
   Watch: the occupied/tail reclassification under Anderson-steered
   potentials, and the inner-iterations-per-block count (should stay
   near 1; a growth means the preconditioner is weakening, see item 046
   remarks).
3. Regression: heavy-ball runs with `mixingscheme=1` must not get worse
   than before (they were already bad; just do not corrupt anything),
   and `mixingscheme=0` paths must be bit-identical.
4. Determinism helps: same binary + input reproduces bit-identical
   trajectories, so A/B is exact, not statistical.

### 2.5 Open questions for Ryssens

- Should the Anderson residual use the same Kerker preconditioner as
  the plain mixing, or a lighter one (the direct inverse Laplacian of
  item 046 makes (B + A*D)^-1 cheap enough to reconsider the choice)?
- Item 5 above: fixed tighter `lobpcg_residual_criterion` under
  Anderson, or coupled to the SCF convergence target?
- HFB: `Evolve_lobpcg` is HF/BCS only; pairing correlations enter the
  map only through the density. Is BCS-with-Anderson in scope, or does
  HFB wait for an HFB-capable LOBPCG evolution?

### 2.6 Related org items

- 046 (numerics): Kronecker inverse Laplacian — the preconditioner and
  potential-preconditioning technology used above.
- 042 (spectrum): projected-eigensolve cost — the next per-iteration
  lever at larger blocks, NOT for the minimal case.
- 043 (spectrum): Pb208-scale LOBPCG stall — the pathology to watch in
  step 2 of the test plan.
- 062 (spectrum): batched h application — the structural per-iteration
  fix at larger N.
- 069 (spectrum, this plan): the org-registry entry.
