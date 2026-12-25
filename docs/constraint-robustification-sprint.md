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

## Re-run on a fresh branch off development (2026-12-25)

This sprint was re-based onto a fresh branch (`vibe/constraint-alm-13e4e3`)
carrying the current `development` head (8b52df4), to shed the
accumulated experimental states of this branch. The cherry-picked exact
projection (8da3f35) is followed by three changes:

- `projtol` tied to `moment_prec` (`0.1*moment_prec` relative, was a
  hardcoded `1e-4`), exhaustion of `maxsweeps` no longer silent, a
  `stp` guard for the unsupported cranking/`store_derivatives=.false.`
  combination, and a documented trust-region coupling.
- The item-133 memory term ported on top of the exact projection
  (`ph_gap * Intensity * (history - value)` restoring force, from
  branch `vibe/augmented-lagrangian-penalty-5f9745`).
- New input `mom_proj_ortho` (evolution namelist, default `.false.`):
  after `FeasibleProject`, the component of the stored heavy-ball
  momentum along the projection displacement is removed per spwf (the
  tangential component is kept — a directional restart, not a zeroing).
  Without it, the momentum term re-injects the pre-projection drift
  into the post-projection state, since `FeasibleProject` leaves
  `Momentum_Updates` untouched. (Not yet in `docs/user-guide/namelists/`
  — the evolution.md stub is awaiting the documentation rewrite.)

All runs: `continuation_wf` geometry, HFB two-basis, BXL/BSkG3,
Q20 = 50, Q22 = 20, gfortran serial, 12^3 mesh. All variants converge
to the same solution: total energy -408.5267 MeV, pairwise agreement
~1e-5 MeV. `continuation_wf.sh BXL BSkG3` passes on the final branch.

| variant                                   | sd | iters |
|-------------------------------------------|----|-------|
| development baseline (legacy projection)  | T  | 512   |
| development baseline (legacy projection)  | F  | 505   |
| exact projection, memory term off         | T  | 637   |
| exact projection, memory term off + ortho | T  | 682   |
| exact projection + memory term            | T  | 665   |
| exact projection + memory term            | F  | 636   |
| exact proj + memory term + ortho          | T  | 618   |
| exact proj + memory term + ortho          | F  | 660   |

Findings (negative, recorded so nobody retries blind):

1. **The premise has shifted.** On current `development` the
   `store_derivatives` efficiency asymmetry of constrained runs is
   GONE: the legacy scheme converges in 505 (.false.) vs 512 (.true.)
   iterations. The asymmetry this sprint set out to remove no longer
   exists; the moments-bug fixes on `development` (5f945c1, 485e584)
   are the likely cause. Part of what the analysis attributed to the
   stale-derivative augmentation was plausibly a manifestation of those
   bugs. Any further robustification work must first re-derive the
   mechanics on the current code.
2. **The exact projection is a regression against the current
   baseline**: 637 vs 512 iterations (~25%), even with the memory term
   absent. The legacy scheme it was measured against (534 iterations,
   with the asymmetry) no longer exists.
3. **The memory term does not replace the augmentation on top of the
   exact projection**: 665 vs 637 without it. Its recorded results
   (item 133-era) were measured with the legacy projection, where it
   repaired `store_derivatives=.false.` divergence; combined with the
   exact projection it slightly hurts. The (history - value) damping
   and the exact projection interact: the projection deletes the
   residual the memory term would act on within the same iteration.
4. **The momentum restart is not a robust win.** With the memory term
   it recovers 47 iterations (665 -> 618); without it, it costs 45
   (637 -> 682). The transient sensitivity is large (~10% of the
   iteration count) and single-case evidence cannot rank these
   variants. The flag stays default-off pending a multi-case study.

Conclusion: none of the exact-projection variants beats the current
legacy baseline on the reference case. The exact projection should NOT
be merged for efficiency reasons; it remains valuable for the
store_derivatives invariance *if* that property is ever needed, and the
Phase-2 structural direction (folding the projection into the
heavy-ball step with a residual-proportional ALM force) remains the
only untried principled alternative — gated on re-deriving the
mechanics on the current code first (Phase 0 diagnostics).

### Bisection addendum (2026-12-25, corrects finding 1 above)

The attribution of the missing asymmetry to the recent moments-bug fixes
was WRONG. Bisection by building every first-parent merge point between
the old sprint base and the current head gives BIT-IDENTICAL results at
every commit (continuation_wf HFB reference case):

| commit | merge | sd=T | sd=F |
|--------|-------|------|------|
| ae1d844 | #169 (old sprint base) | 512 | 505 |
| b76d46e | #186 sphamil fusion | 512 | 505 |
| 48e78f2 | #184 moments bugfixes | 512 | 505 |
| e862d6c | #155 anisotropic mesh | 512 | 505 |
| 3d53cb6 | #187 pairing DGEMM + serial Cholesky | 512 | 505 |
| 8b52df4 | #190 (current development) | 512 | 505 |

The asymmetry is absent at the OLD base too, in this environment. The
analysis document (recovered from PR 156) contains no measurement of the
asymmetry on this case; the old sprint's own "invariance" numbers were
already only +/-3% (BCS 277/288, HFB 639/622). The 534 legacy baseline
recorded by the sprint against the same nominal code and input differs
from today's 512 by 4% — same environment-chaos band as the mom_proj_ortho
experiment (+/-45 iterations from a perturbation of the momentum at the
1e-14 scale in early iterations). Iteration counts of the constrained
scheme near the critical dual gain are chaotic-sensitive at the +/-5-10%
level; cross-environment (library version) comparisons at that level are
noise. The fission case on current development shows no sd asymmetry
either (both modes plateau at 500 iterations, E = -1805.6511 vs
-1805.6511, agreement 1e-4 MeV, pairingscheme=1).

What remains real: the item-133 divergence (exact projection +
pairingscheme=0 full-h solver + store_derivatives=.false. on the fission
case) — reproduced on the constraint-robustification branch, repaired by
the memory term. The sd asymmetry as a *gradual efficiency loss on the
mild reference case* was never above the transient noise band.
