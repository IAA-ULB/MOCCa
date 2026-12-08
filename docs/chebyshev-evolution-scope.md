# Scope: Chebyshev-filtered evolution — HFB-first, Anderson now, Broyden next

Scope for replacing the per-state adaptive LOBPCG evolution with a
Chebyshev-filtered subspace iteration, grown out of the LOBPCG-mixing
work (see `lobpcg-mixing-handoff.md`). Assumes AGENTS.md context.
Org registry item: TBD — needs registration (line of 069).

- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

## 1. Why (the evidence)

The LOBPCG-mixing-handoff benchmarks established, on 48Ti/SLy4:

- The spwf-precision plateau is set by the POTENTIAL SELF-CONSISTENCY,
  not by the inner solver: loosening `lobpcg_residual_criterion`
  1E-4 → 1E-2 left the SCF trajectory identical (93 vs 92 iterations)
  at 41% fewer h applications. Precision above the plateau is wasted.
- Anderson + LOBPCG reaches a machine-precision fixed point (d2h
  1.4E-16) in 57 SCF iterations, but the extrapolated potential steps
  make the warm-started inner solves work ~3x harder per iteration:
  outer-loop compression does not pay for itself in h applications at
  HF scale.
- LOBPCG's failure mode is real (the 20^3 stall) and lives in its
  per-state machinery: residual criteria, occupied/tail tiers,
  reclassification, locking. That machinery is also why `Evolve_lobpcg`
  is serial-only and HF/BCS-only (hard `stp`s), and why its solver
  workspace is ~13 spwf-sets per block.

The general case is HFB, the target metric is throughput (memory
bandwidth), and the tuning above does not transfer across nuclei. A
Chebyshev-filtered subspace iteration answers all three: uniform
predictable work (~3 spwf-sets of workspace), no per-state machinery
to stall, a noise floor budgeted by the filter degree, HFB-compatible
operator structure, and MPI decomposition identical to the existing
Chebyshev count (spectrum_count_module).

Strategy positioning (measured, 48Ti (30/35) 16^3):

| | heavy-ball | LOBPCG@1e-2 + Anderson | Chebyshev (target) |
|---|---|---|---|
| SCF iterations | 229 | 57 | ~60 |
| h applications | 16 187 | 39 825 | ~15-20k |
| d2h floor | 1.8E-08 (mixing) | 1.4E-16 | degree-budgeted |
| HFB / MPI / memory | yes / yes / ~10 sets | no / no / ~13 sets | yes / yes / ~3-4 sets |

## 2. Algorithm

Per SCF iteration, per symmetry block (driver pattern of
`spectrum_lobpcg_blocks`):

1. Warm start X = previous spwfs.
2. Chebyshev filter: Y = p_m(h) X by the three-term recurrence
   T_{k+1} = 2 (h - c)/e T_k - T_{k-1}, with [a, b] the filter window
   and c = (a+b)/2, e = (b-a)/2 scaled spectrum. The recurrence
   machinery (coefficient assembly, spectral-interval discipline,
   Jackson damping) exists in `spectrum_count_module` (`step_coefficients`,
   `chebyshev_count`) and is unit-tested.
3. Orthonormalize (Cholesky, shared), rotate, write back hfpsi /
   spenergies / dispersions exactly as Evolve_lobpcg does.
4. Residuals r = hx - theta x once per SCF iteration (one h
   application per state, kept from the last recurrence step where
   possible); rho-weighted squares form d2h/gradientnorm for the
   existing convergence test - no new criteria anywhere.

Key properties:

- No occupied/tail tiers, no locking, no active sets, no
  reclassification: every state is filtered every iteration. The org-043
  stall mechanism does not exist.
- Work per SCF iteration is deterministic: m applications of h per
  state, m fixed a priori. The residual noise floor is a DEGREE
  budget: r_m/r_0 ~ 1/T_m(R) with R = (b-a)/(window_top - a). This is
  plan item 5 ("budget the precision explicitly") realized
  structurally.
- Single-valued fixed-point map (exact eigenstates per iteration once
  converged): Anderson-compatible; §2.2 of the hand-off doc applies
  unchanged.

Window and degree:

- a = bottom of the mesh spectrum (deep states; cheap Gershgorin or
  one Lanczos pass on the frozen mesh at start-up).
- b = window_top + margin, window_top = E_F + ecut with ecut from
  `spectrum_ecut` semantics; the top of the TRUE spectrum is NOT the
  filter top (that was the count module's lesson: the recurrence's
  stability region must cover what is amplified; states above b are
  damped, not excluded).
- Default degree from the analytic bound for target residual eps:
  m = arcosh(1/eps) / arcosh(2R - 1) style, eps coupled to the SCF
  convergence target (the 1E-2 finding says eps ~ 1E-2..1E-3 MeV is
  the useful band at HF). Overridable by input; the sweep machinery
  from the hand-off benchmarks is the calibration tool.

## 3. Data layout and memory

Per block, in spwf-set units (one set = (mv,4) doubles):

- Chebyshev: T_k, T_{k-1}, scratch ≈ 3 sets + caller arrays. ~3-4 total.
- LOBPCG (today): ~13 sets (y, hy at 3n plus 7 stores).
- Heavy-ball: spwfs + Momentum_Updates + stored derivatives
  (HFdpsi/HFddpsi ~9 sets) when `store_derivatives`; on-the-fly
  otherwise.

Throughput notes:

- apply_sphamil streams 4·mv doubles per application: the filter is a
  bandwidth-bound kernel; the uniform all-state pass is the natural
  batching shape for org 062 (one sweep over the whole block array per
  filter step, Fcombined unchanged). v1 works with the per-spinor
  apply_sphamil_prec; a batched variant is the follow-up multiplier.
- On-the-fly derivatives (Evolve_lobpcg's pattern, ~26% + 22% of O16
  wall in derivative kernels) vs stored (heavy-ball's pattern, more
  memory, less recompute): make it the `store_derivatives` switch and
  MEASURE both - on bandwidth-bound machines either can win.

MPI: the recurrence and Cholesky orthonormalization decompose exactly
like the count machinery (domain-decomposed mv, partial sums);
`Evolve_lobpcg`'s serial-only restriction is not inherited.

## 4. Staging (HFB-first means designed-for, not built-first)

Phase 0 — shared prerequisites (mixer-side, mixer-agnostic):
  Anderson hardening, hand-off doc §2.3 items 1-4: regularized
  least-squares solve, debug-output gating, history resets on regime
  jumps, the plain-update fallback guard.

Phase 1 — HF Chebyshev evolution (`strategy='CHEBYSHEV'`):
  Evolve_chebyshev in evolution.f90, dispatched in ReadEvolution
  alongside IMTIME/HEAVYBALL/HBSANE/LOBPCG. Inputs: filter window
  (ecut, margin), degree m (input or auto), eps target. Acceptance:
  - O16 minimal.sh NLO green.
  - 48Ti (30/35) 16^3: converges within ~150 SCF iterations, energy
    within 1E-6 MeV of -418.325974646, d2h at the degree budget.
  - h applications within ~2x of LOBPCG@1e-2 plain (21 725) on this
    case; no stall on ANY case tried.

Phase 2 — the robustness case (where the decision is made):
  48Ti 20^3 (15,20) - the org-043 stall case: LOBPCG grinds past 740
  iterations frozen 0.3 MeV high; heavy-ball needs 1929. Chebyshev +
  Anderson must converge there routinely. Then one deformed
  weakly-bound case (Pb208-scale once 043's classification stall is
  understood, or a mid-mass deformed nucleus).

Phase 3 — BCS, then HFB:
  a) BCS (PairingType 1): fractional occupations via rho_pairing
     bookkeeping, filter still on h alone; the window top must respect
     the pairing cutoff (pairingcutoffs.f90) so every partially
     occupied state sits in the amplified region. Convergence test
     pattern already exists (Evolve_lobpcg's select case(2) d2h
     branch).
  b) Full HFB (PairingType 2): quasiparticle columns (u,v) as two
     (mv,4) sets; operator application = h via apply_sphamil_prec and
     Delta via delta_action_HFB (functional.f90 / HFB.f90 - exists);
     the HFB matrix [[h-L, D],[D+, -(h-L)]] is Hermitian, so the
     filter targets its lowest algebraic branch (the occupied
     quasiparticles) - window bounds from the same start-up pass on
     the HFB matrix. Memory: ~3 sets of DOUBLE columns. Acceptance:
     reproduce heavy-ball-HFB energies on the CI pairing cases.

Phase 4 — Broyden mixing as the Anderson upgrade:
  `mixingscheme=2`, restarted rank-one Broyden (Johnson, 1988)
  alongside AndersonMixPotentials in scfiteration.f90, reusing
  save_potential_history's potential iterates/updates. Rationale: the
  1E-2 finding means the cheapest filter settings are also the
  noisiest; DIIS/Anderson subspace mixing degrades when the residual
  history carries solve noise, while Broyden's damped Jacobian update
  is tolerant of it. A/B: Anderson vs Broyden at matched filter
  degree, on the noisy settings, on the stall case. Item 5's
  noise-floor question becomes an empirical choice between mixers
  instead of a criterion fight.

## 5. Risks and open questions

- Degree blow-up on open-shell / small-gap nuclei (the same physics
  that starves LOBPCG's strict tier): mitigations - window narrowing,
  Anderson absorbing slow filters, block-wise degrees.
- Continuum states just above the window top: damped, not excluded;
  the classification they feed (occupations) must be checked for
  sensitivity to the damping bias (the count module's caveat applies).
- HFB negative-branch bounds: the middle of the +/- spectrum is not a
  natural bound; needs the start-up spectral pass to be robust
  (stochastic probe reuse from the count module is the candidate).
- Pairing-field lag in BCS+Chebyshev mirrors the heavy-ball discussion
  (§2.2): only the occupied/pairing-active states feed the map.
- mixstepsize/Anderson defaults were tuned on minimal; re-validate on
  48Ti before the Broyden A/B.

## 6. Related items

- 007 (spectrum): Chebyshev count - the recurrence kernel reused here.
- 042 (spectrum): projected-eigensolve cost - LOBPCG-niche item; the
  Chebyshev driver has no projected eigensolve.
- 043 (spectrum): the stall - phase 2's acceptance case.
- 062 (spectrum): batched h application - the throughput multiplier;
  the filter is its ideal customer.
- 069 (spectrum): Anderson plan - phases 0 and 4 are its items 1-4
  and 5, mixer- and strategy-agnostic.
