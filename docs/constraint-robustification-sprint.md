# Sprint: constraint-robustification (exact feasible projection)

Design source: the analysis document on branch
`vibe/constraint-analysis-b3a812` (`constraint_convergence_analysis.org`
at its root), of which this sprint implements Phase 1 (projection
exactness) and the multiplier safeguard that opens Phase 2.

## What changed and why

### Exact projection in `FeasibleProject` (`src_orig/evolution.f90`)

The old routine performed one linearised minimum-norm gradient step per
constraint, using the moment values of the previous iteration, followed
by one orthonormalisation. The analysis document explains why this worked
at all: the step undershoots, and the first heavy-ball step afterwards
runs with stale stored derivatives, whose operator mismatch acts as an
uncontrolled augmentation of the constraint with beneficial sign. That
accident made `store_derivatives = .false.` runs slow and made the
scheme's behaviour emergent rather than designed.

The new routine:

- performs up to 3 sweeps of `psi <- psi - eps*O*psi` with
  `eps = (<O> - O*)/(2 <O^2>)`, **re-measuring the constrained moments on
  the projected waves after every sweep** (one extra occupation-weighted
  density pass, O(nwt*mesh), plus one mesh-pair allreduce per sweep);
- stops once every constraint is on target to `1e-4*sqrt(<O^2>)`
  (relative tolerance, no absolute scales);
- caps each spwf step by a trust region `||delta psi|| <= 0.25*||psi||`
  per sweep;
- sweeps in the basis in which the moments are measured: `HFPsi` for
  HF/BCS/efficientHFB, `CanPsi` for two-basis HFB. In the latter case
  the projected canonical basis is pushed back with one application of
  `cantransfo` (`CanPsi = cantransfo^T HFPsi`), so the evolution keeps
  acting on `HFPsi`;
- keeps the cranking constraints as a single linearised step on `HFPsi`
  after the sweeps: their operator needs spwf derivatives, which are
  not refreshed inside the routine.

The multiplier dynamics in `Readjust` (`src_orig/moments.f90`) are
unchanged: dual ascent with the type-2 gain 2.0 - measured better than
the analysis document's suggested reduction to 1 (see numbers below).

## Negative results (recorded so nobody retries blind)

Three multiplier-dynamics prototypes were built, measured and reverted
on 2026-12-11. All three left the exact projection in place and only
touched `Readjust`:

- **Gain reduction to 1.0** (type 2): triples iteration counts (BCS
  505 vs 288; HFB 827 vs 622). The predicted projection/gain
  oscillation channel at gain 2 never materialised beyond a harmless
  1e-3-scale tail wiggle. Keep 2.0.
- **Secant multiplier update**: mid-phase the true Newton step exceeds
  any sane cap because the one-iteration state lag makes the residual
  response to lambda much softer than the heuristic intensity; near
  convergence it fires on heavy-ball noise and holds the run in a
  limit cycle above `moment_prec` (529+ iterations without
  converging vs 288). Needs a residual-smoothness test, a
  `moment_prec` deadband and bracketing.
- **Phase-2 adaptive gain** (halve on alternating residual signs,
  regrow after monotone steps; both regrowth variants tried):
  free on BCS (288, bit-identical) but any perturbation of the
  lambda build-up stretches the HFB energy tail past maxiter - the
  `continuation_wf` test failed at maxiter=1000 with constraints
  converged to 1e-6 but the 1e-10 energy criterion unmet. Two traps
  found: the printed `dev` in the iteration summary is an absolute
  value, so sign alternations are invisible in the logs (use
  `Value - Constraint`, not `deviation`, when diagnosing); and the
  healthy approach transient *does* alternate sign at growing
  amplitude, so sign-based damping fires on healthy runs and
  envelope-based regrowth then never triggers.
  Conclusion: the lambda channel is razor-thin on the HFB path;
  multiplier safeguards need the document's Phase 0 diagnostics and a
  genuinely oscillating production case before another attempt.

## Verification summary (2026-12-11, gfortran serial)

Setup: 24+24, Q20 = 50 and Q22 = 20, `continuation_wf` geometry.
`continuation_wf.sh BXL BSkG3` passes in isolation with the final code.

Iterations to convergence (energy agreement < 1e-4 MeV, all constraint
deviations at the 1e-6..1e-4 level, same constrained solution):

| case                     | baseline | exact proj (gain 2) | exact proj, gain 1 |
|--------------------------|----------|--------------------|--------------------|
| BCS (NLO, SLy4)           | 159      | 288                | 505                |
| HFB two-basis (BXL,BSkG3)| 534      | 622                | 827                |

- `store_derivatives` invariance: BCS 277 (.false.) vs 288 (.true.);
  HFB 639 vs 622. The historical efficiency loss of constrained runs
  under `.false.` is gone; the on-the-fly-first-step rule from the
  document's Phase 1 is therefore not implemented (measured
  unnecessary).
- Trust region: dormant in the above runs; exercised for a
  far-from-natural target (Q20 = 200): 28 activations, raw steps up to
  0.50, target still reached.
- `store_derivatives` invariance was verified with the final code.

## Negative results (recorded so nobody retries blind)

See the section above: gain 1.0, secant update and the Phase-2
adaptive gain were all tried and reverted. The `Readjust` code on this
branch is byte-identical to the baseline.

## Open items

- Cranking through the projection still uses stale `HFdpsi`; the
  per-wave indexing goes out of bounds of the single scratch slot when
  `store_derivatives = .false.` with `cranktype = 1` (flagged in the
  analysis document, unfixed; `testing/integration/cranking.sh` is the
  validation case to run first when touched).
- Remaining Phase 2 items (analysis document): sufficient-decrease
  safeguard on the Lagrangian; heavy-ball momentum restart after field
  or lambda updates.
- CI coverage: the constrained-path benchmarks above are not wired into
  any test script; `continuation_wf.sh` covers the HFB path. A
  BCS-with-constraints case (the invariance check) would be the natural
  addition to the CI batch, if deemed worth the runtime.

## Experiment: measure-before-projection for multiplier update

**Hypothesis:** The exact projection resets constrained moments to their
target values every iteration, masking the deviation signal that
`Readjust` relies on for the Lagrange multiplier update. By moving
`ReadjustAllMoments` to *before* `FeasibleProject` (i.e., using the
moment values from the previous iteration's `CalculateMoments` call,
which are the pre-projection values), the multiplier can respond to the
accumulated deviation instead of only the single-step evolution
deviation.

**Change:** In `src_orig/mocca.f90`, `ReadjustAllMoments(1)` and
`ReadjustAllMoments(2)` are moved from after `CalculateMoments` (end of
iteration) to before `FeasibleProject` (start of iteration). The
constraint potential is added fresh in `combine_potentials` (inside
`Evolve_momentum`) using current λ values, so the updated multipliers
take effect in the same iteration's evolution — no additional lag.

**Result (2026-12-20, gfortran serial, BXL/BSkG3):**

| variant | iterations (from scratch) |
|---------|---------------------------|
| baseline (development) | 534 |
| exact projection (8da3f35) | 622 |
| measure-before-projection (9170a13) | **633** |

**Negative result.** Measuring before projection did not recover the
iteration count; it slightly worsened it (633 vs 622). The hypothesis that
the projection masks the multiplier signal was not confirmed on this test
case. The change is kept on the branch for reference but should be reverted
or rethought.

## Experiment: multiplier gain sweep (fixed gain values)

**Hypothesis:** The sprint doc shows gain 1.0 is much worse than 2.0
(BCS 505 vs 288, HFB 827 vs 622). Higher gain is untested. Sweep gain
values 3.0, 4.0, 5.0 on the HFB two-basis test case.

**Results (continuation_wf.sh, BXL/BSkG3, gfortran serial):**

| gain | HFB iterations | status |
|------|----------------|--------|
| 2.0 (current) | 622 | converged |
| 3.0 | **550** | converged — best |
| 4.0 | 831 | converged — worse |
| 5.0 | — | **failed to converge** (maxiter) |

**Finding:** There is a clear optimum around gain 3.0 for this case, with
a stability boundary between 3 and 4. Gain 5.0 diverges. But the optimal
gain is case-dependent and will not generalize across nuclei, functionals,
and constraint types.

## Experiment: cheap adaptive gain (deviation-based)

**Hypothesis:** Adapt the gain online without extra cost: halve when the
constraint deviation grows, regrow slowly (1.1x) when it shrinks. Uses only
moment values already computed — zero extra `apply_sphamil` calls.

**Result:** Failed to converge within maxiter=1000 on the HFB test case.
This confirms the sprint doc's existing negative result on the Phase-2
adaptive gain: the deviation oscillates during the approach transient,
causing the gain to oscillate and never settle. The lambda channel is
razor-thin on the HFB path.

## Experiment: double-take (re-apply multiplier update within iteration)

**Hypothesis:** The commented-out "double take" block in `mocca.f90`
re-applies subspace rotation, gap calculation, and density reconstruction
after the multiplier update, within the same iteration. The new lambda
takes effect immediately instead of waiting a full iteration.

**Change:** Uncommented the block and added `update_sphamil_constraints`
to the imports in `iterate_mean_field`.

**Result (continuation_wf.sh, BXL/BSkG3, gfortran serial):**

| variant | HFB iterations |
|---------|----------------|
| exact projection, gain 2.0 | 622 |
| exact projection + double-take | **598** |
| exact projection, gain 3.0 | 550 |
| baseline (development) | 534 |

**Finding:** The double-take improves on exact projection alone (598 vs
622) but does not beat the fixed gain increase (550 at gain 3.0). It costs
roughly one extra `apply_sphamil` per iteration (subspace rotation), so
the cost per iteration roughly doubles. The iteration count benefit does
not clearly justify the cost.


