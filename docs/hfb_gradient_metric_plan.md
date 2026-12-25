# Plan: field-refreshed, metric-preconditioned inner loop for the HFB gradient solver

Status: draft plan, on branch `vibe/hfb-gradient-metric-977ed6` (PR against
`development`). Companion notes: development-notes item 134 (Barzilai-Borwein
prototype and all measurements quoted below).

## 1. Motivation and evidence

The HFB gradient solver currently takes one heavy-ball step per field rebuild,
with the step size and momentum estimated from the raw quasiparticle spectrum
(`maxqp`/`minqp` in `solvepairing_HFB_gradient`). The measurements collected on
the BB prototype branch quantify the weaknesses of this scheme:

1. **The qp-energy preconditioner is unusable for blocked systems.** It reads
   the spectrum off the current state (`diagonalise_H_free`), whose
   quasiparticle energies are exactly what blocking corrupts: blocked
   quasiparticles sit near E = 0, equal-filling blocks mix 11 and 20 content,
   and `<N>(lambda)` loses monotonicity. `gradient_precon` existed but could
   not even be enabled from input.
2. **The heavy-ball parameters are inconsistent with the preconditioner.**
   With the `(E_mu+E_nu)^-1` metric the natural step is O(1); the spectral
   estimate `1/maxqp` mis-scales it by orders of magnitude. On Cr48 this
   pinned the BB step at the window bound for the entire tail and stalled the
   convergence short of the energy criterion.
3. **Large steps break the particle-number machinery without a guard.** At
   O(1) steps the Brent bracketing of `<N>(lambda)` fails (strong pairing
   makes `<N>` flat); the failure was silently ignored, the executed step
   left a multi-particle deviation, and the correction step could fail in
   turn, aborting the run (silent FERMI exit) on the Pu240 fission-isomer
   case.
4. **The coupled iteration stalls on pairing-sector reorganisations.** With
   production criteria the BB fission run stopped on a transient plateau
   (134 keV above the minimum at SCF level); with tighter energy criteria it
   descends through and converges properly. The HFB gradient norm does not
   discriminate these stalls (both stop at gradn ~ 0.02), so no new criterion
   on the existing diagnostics catches them.
5. **The tail of the coupled iteration is not potential-limited.** In the
   control runs the potential sector is stationary (dE ~ 1e-8, dmu ~ 1e-5)
   from iteration ~120 while the run continues to ~144 on the |spg| < 1
   criterion (spwf-evolution sector; a separate block of work). Kerker-type
   potential preconditioning therefore gains nothing for finite nuclei
   (consistent with the existing defaults: Kerker on for pasta, off for
   nuclei) and is retracted as a candidate.

Validated components that carry over (all on this branch, ported to
`development`):

- `gradient_bb`: spectrum-free Barzilai-Borwein step sizes (BB2 with a
  (s,y) > 0 safeguard), driven entirely by the update/gradient sequences via
  the `U^dagger prev U` transport convention of `diagonalise_H_free`.
- Precon-aware window scaling: with the qp preconditioner on, initial step
  1 and a two-decade window; without, the spectral estimate with a
  [0.1, 5] window.
- The particle-number feasibility guard (`bb_dn_tol`): if `<N>` deviates by
  more than the tolerance after the step, the step size shrinks by four and
  the evolution step is retried with a fresh Fermi search, within the same
  frozen fields. This converts the silent FERMI abort into a controlled
  step reduction.
- `gradient_precon` exposed in `&evolution`.

## 2. The scheme

Replace the single stale-field step per outer iteration by an **inner loop at
fixed spwf set**, with the fields refreshed inside the loop:

```
outer loop (unchanged): spwf evolution, density/potential machinery
  inner loop (new, at fixed spwf set):
    1. rebuild fields from the current state:
       densities (PairingMatrices + density machinery)
         -> potentials (calcPotentials) and gaps (CalcGaps)
    2. rebuild the metric from the current fields:
       assemble the HFB Hamiltonian per isospin block (h, Delta, lambda),
       diagonalise (DSYEV), keep the positive-branch spectrum E^f and the
       eigenbasis
    3. build the gradient (buildgrad as now), transform it to the metric
       basis by the same congruences, divide by (E^f_mu + E^f_nu), transform
       back
    4. BB step (bb_step as now) + Fermi search + feasibility guard
    5. monitor: HFBgradnorm (the true pairing gradient norm) against an
       inner tolerance; exit the inner loop when met or after a maximum
       number of inner steps
```

Design rules (the blocking-robustness core):

- **The metric is positive and state-independent.** It uses only the
  positive branch of the frozen/current HFB spectrum, which the +/- pairing
  symmetry of the Bogoliubov eigenproblem guarantees non-negative. The
  negative quasiparticle energies that blocked calculations produce live in
  state-based estimates (W^T H W diagonals, `diagonalise_H_free` Eqp's);
  the metric never consults them.
- **The signs live in the gradient, not the metric.** The occupation
  weights (1 - f_mu - f_nu) that `buildgrad` already carries do all the
  variational work: they flatten the blocked-pair gauge directions (EFA,
  f = 1/2 + 1/2), and for fully blocked quasiparticles (f = 1; odd-odd)
  they turn the descent along those modes into the ascent the saddle
  requires. The preconditioner must only ever be applied to the f-projected
  gradient — never precondition the raw vacuum gradient, or the blocked
  configuration is walked into the vacuum.
- **A floor on (E^f_mu + E^f_nu) is physics, not a bandage**: it is only
  needed in the gapless limit (pairing dead on a level at the Fermi
  surface), where the true stiffness genuinely vanishes.
- **No staleness**: every inner step's gradient is evaluated on the fields
  generated by the state it acts on. The former one-step-per-rebuild rule
  was a proxy for this; with cheap field refreshes the proxy is retired.
- The inner fixed point (fields self-consistent with the state at fixed
  spwf set) is the HFB solution within the spwf representation: the inner
  loop is a continuous, non-jumping version of the direct solver's
  fixed-point iteration — its exactness without its configuration jumps.

### What the metric still omits

The current-fields Hessian is the exact metric of the quadratic surrogate;
the residual-interaction contribution (the field response within a step,
i.e. the (1 - chi0 V) structure of the full EDF Hessian) is handled by the
field-refresh coupling, not by the metric. The inner loop therefore
converges at Picard rate for the residual part. The full-Newton upgrade —
the static QRPA matrix as metric — is a later phase; it is the same
infrastructure the real-valued FAM Hessian item and the gentlest-ascent
(saddle) project need, so the staging is deliberate.

## 3. Implementation phases

- **Phase A (this PR):** port the BB machinery to `development`
  (`HFB_gradient.f90`, `HFB.f90` driver state + call sites, `evolution.f90`
  namelist/broadcast through the explicit `use HFB, only` list). No
  behaviour change with `gradient_bb` unset.
- **Phase B:** inner-loop wiring in the driver: per-step field refresh
  (densities -> calcPotentials/CalcGaps), inner-loop depth/tolerance knobs
  (e.g. `hfb_inner_iter`, `hfb_inner_tol` in `&evolution`), HFBgradnorm as
  the inner convergence monitor, the correction step retired in favour of
  the inner loop's own lambda handling (to be decided, see open questions).
- **Phase C:** the metric: per-isospin HFB matrix assembly (the
  `correct_ordering_eqp` construction), DSYEV, congruence transport of the
  11/20 gradient components (the `diagonalise_H_free` transport pattern),
  division by (E^f_mu + E^f_nu) with an optional physical floor, transport
  back, BB step in the exact metric.
- **Phase D:** validation matrix, iteration counts + observables against
  the integration-test tolerances:
  - Cr48 (hfb_direct_gradient setup): BB / heavy ball / metric scheme, with
    `pairingscheme=0` + `HFBmix` as the control;
  - the fission-isomer Pu240 case (the stall/plateau case);
  - odd-A blocked and odd-odd EFA cases (the robustness targets);
  - regression: `gradient_bb` unset reproduces `development` exactly.
- **Phase E:** docs (`docs/user-guide/namelists/evolution.md` is an empty
  stub on master — document `gradient_bb`, `gradient_precon` and the new
  knobs when the namelist pages are written), tests pinning the new
  behaviour to a reference commit, benchmark case in the benchmarks
  repository.

## 4. Open decisions (Ryssens)

1. Inner-loop depth and tolerance defaults; should the inner loop run to
   full pairing convergence at fixed spwfs, or a fixed small number of
   steps?
2. Does the per-step field refresh replace the correction step (and the
   `find_fermi_brent`-based pre-step prediction), or do they coexist?
3. Constraint interplay: are the Lagrange multipliers readjusted per inner
   step or only in the outer loop? (Per inner step is the consistent
   choice; cost is negligible.)
4. EFA: the metric transport for the f = 1/2 blocks — `diagonalise_H_free`
   diagonalises 11 and 20 jointly there; the metric should reuse exactly
   that block structure.
5. f = 1 (and 1+1) cases: confirm the metric-positive rule suffices for
   the blocked runs as they exist today, and defer the true saddle
   convergence to the gentlest-ascent project rather than overloading this
   scheme.
6. Performance accounting: per-step cost (field rebuild + 2nwt DSYEV +
   step) against the iteration gains; benchmark case design.
