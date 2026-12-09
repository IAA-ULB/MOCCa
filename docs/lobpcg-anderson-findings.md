# LOBPCG + Anderson mixing: consolidated benchmark findings

One document for everything measured about the LOBPCG evolution strategy
and its Anderson/DIIS mixing, December 2026. Sources: the one-off branch
`vibe/lobpcg-scf-benchmark-b44f56` (its `docs/lobpcg-mixing-handoff.md`
results section, absorbed here), the harness-driven 48Ti/Pu240 campaign,
and the code changes they motivated on branch `prec-criterion` (worktree
`MOCCa-lobpcg-bench`). Every number is a committed CSV in the
`mocca_benchmarks` repository or a unit-test run; nothing is recalled
from memory.

## Setup

- Executable: `MOCCa.NLO.exe`, gfortran -O3, serial (OMP off), SLy4,
  empty pairing, Nilsson start, 1 MOCCa rank.
- Systems: O16 (12^3, dx=1.0, 15/15 states), 48Ti (30/35, 16^3, dx=1.0),
  Pu240 (nwp=80/nwn=140, 16^3, dx=0.8).
- Harness: `mocca_tools.benchmarks` (repetitions, wall time, the
  h-application counter of the timing table, the per-iteration history
  from stdout); cases and immutable results in the `mocca_benchmarks`
  repository; cross-sprint notes in org item 075.

## Findings

1. **The strict criterion has a wide free range; the optimum is 1E-2.**
   Loosening `lobpcg_residual_criterion` from 1E-4 to 1E-3/1E-2 leaves
   the SCF trajectory and the converged energy unchanged (to 1E-8 MeV)
   while cutting h applications 23-41%: warm-started solves exit far
   below the criterion anyway, so loosening only trims early-phase work.
   At 1E-1 the near-Fermi states pollute the density, the trajectory
   lengthens and the d2h plateau degrades below heavy-ball's mixing
   floor. The plateau is set by the potential self-consistency, not by
   the inner criterion.

2. **The potential-update high-pass filter (`preconfactor`) works
   AGAINST Anderson mixing.** Tuned for heavy-ball (default 1.0), it
   monotonically lengthens the Anderson trajectory: 48Ti m10 scan,
   pf = 0/0.5/1/2/4 -> 41/42/58/82/135 SCF iterations. It dampens
   exactly the short-wavelength potential changes the mixing history
   extrapolates; with a converged inner eigensolve it protects nothing.
   `IO.f90` now neutralizes it (and caps the criterion at 1E-2) whenever
   `mixingscheme > 0`.

3. **Cholesky orthonormalization of the LOBPCG basis.** The two-pass
   blocked CGS is replaced by a Gram Cholesky (DPOTRF + DTRSM,
   defect-checked at 1E-11 with CGS2 as fallback); the orthonormalization
   map is applied to the h columns as well, keeping every stored h
   column exact. Effect: orthonormalization 212 -> 98 s on Pu240 (2.2x).

4. **h-on-P rotation.** With the map tracked, the conjugate block's h is
   a rotation everywhere except its it=2 seed (the raw residual, whose h
   is genuinely new information), and the it=1 X application is dropped
   (hx_store is already exact from the pre-pass). Net effect on Pu240:
   -51% h applications and -17% wall time at an unchanged trajectory;
   heavy-ball is untouched. The preconditioned-residual seed
   (Knyazev-style, all rotations, no applications at all) was tried and
   REJECTED: it lives inside the previous basis span and doubled the
   Pu240 Anderson trajectory (160 -> 323 iterations) despite the lower
   per-iteration cost.

5. **The unoccupied tier was over-solving - and there is an interior
   optimum.** `lobpcg_tail_criterion` = 10 eV (default 1 eV) cuts Pu240
   to 114 SCF iterations and -29% wall time at an unchanged d2h plateau;
   at 100 eV the run REGRESSES (9+ MeV from the fixed point after 200
   iterations - the sloppy tail states contaminate the SCF map itself).
   The bracket: 1 eV works, 10 eV is optimal, 100 eV fails.

6. **Locking has an interior optimum at the default 1E-2.** Raising
   `lobpcg_lock_fraction` to 0.1 is counterproductive: 4x the Pu240
   trajectory and a d2h plateau degraded to 6.4E-7 (the frozen
   constraints' error floors every other state's deflated iteration -
   the module header's warning, now measured). Lowering it to 1E-3 also
   lengthens the trajectory past the baseline (no convergence within 200
   iterations): tighter locking keeps states in the active set (paying
   the pre-pass h) longer. The default sits at the optimum from both
   sides.

7. **Dispersion quality: LOBPCG dominates heavy-ball.** At the same
   converged energy, Pu240 heavy-ball plateaus at d2h = 1E-5 (its
   mixing-limited floor) against LOBPCG+Anderson's 5.6E-9; 48Ti: 1.8E-8
   vs 4.2E-9. Per dispersion quality LOBPCG is also cheaper below d2h ~
   1E-7 (it reaches 1E-7 with ~9300 h applications on 48Ti where
   heavy-ball needs ~14800, and can never go below its floor). If d2h is
   the convergence measure, heavy-ball at full convergence is the worse
   solution.

8. **Preconditioner timers (O16, 12^3).** The CG preconditioner and the
   direct inverse-Laplacian preconditioner give bit-identical SCF
   trajectories (617 iterations, E = -128.513125 MeV); the 2.5x wall
   gain (28.2-29.7 s -> 11.3-11.4 s, 10.7-10.9 s with the one-time
   combine) is purely cheaper preconditioner applications. Steady state
   is ~1 inner LOBPCG iteration per symmetry block per SCF update;
   capping via `lobpcg_inner_iter` buys nothing.

## Throughput status

Pu240, 16^3 dx=0.8, to convergence, serial laptop:

| configuration                          | walltime | SCF iters | h applications |
|----------------------------------------|----------|-----------|----------------|
| heavy-ball                             | 206 s    | 614       | 138k           |
| LOBPCG+Anderson m8 (findings 1-4)      | 345 s    | 160       | 203k           |
| LOBPCG+Anderson m8 + finding 5         | 278 s    | 114       | 162k           |

(The tuned configuration of the table's last row converges within a
200-iteration budget; the extreme variants of findings 5/6 - tail 100
eV, lock 1E-3, or both - do not, sitting 7-10 MeV high at the cap with
identical per-iteration cost.)

The remaining walltime gap to heavy-ball is the h-application count per
SCF iteration (~2.2x) and the dense algebra share (~54%: orthonormalized
basis rotations and the projected eigensolve). On threading: MOCCa's own
`$OMP` regions cover only the densities (~2% of the run); the dense
algebra threads through a threaded BLAS/LAPACK library instead - the
lever for the 54%, but its small tall-skinny DGEMM shapes need a scaling
measurement first.

The next structural lever is **lock persistence across SCF iterations**:
`nc` resets every solve, so all states re-pay the pre-pass h application
every iteration; a caller-side persistent lock keyed on the Anderson
potential-step norm attacks that floor. Finding 6 calibrates the
persistence criterion: it must invalidate early (strict), or it
reproduces the lock-fraction disaster at the SCF scale. Planned, not
implemented.

## Dead ends (measured, do not revisit without new evidence)

- The tail cache (`lobpcg_tail_cache`, flag-gated off): both variants
  double the trajectory; the in-solve promotion is not equivalent to the
  caller's re-solve rounds and the divergence channel is not pinned
  down. Diagnose before trusting.
- The preconditioned-residual P seed: see finding 4.
- `lobpcg_inner_iter` caps: no gain (finding 8).
- Loose lock fractions: see finding 6.

## Code changes (branch `prec-criterion`, verified by unit tests 8/14
## under -fcheck=all and a green minimal.sh)

- e7574170: criterion default 1E-2 under mixing (was 1E-7).
- ddfe5c3f: `preconfactor = 0` under mixing.
- 66760aa7: Cholesky orthonormalization with map-tracked h columns.
- eff70d81: h-on-P rotation, raw-residual seed.
- Implementation trap worth remembering: the orthonormalizer's
  constraint-projection workspace must be sized (max(m,nc) x m), not
  (max(m,nc) x max(nc,1)) - the nc x m product overflows when the basis
  exceeds the constraint count and corrupts the heap, surfacing as a
  bogus 'Cannot allocate memory' many iterations later.

## Provenance and disposition

- Results: `mocca_benchmarks/results/{scf_strategy,ti48}/<case>_
  <machine>_<commit>.csv`; notes: org item 075; harness:
  `mocca_tools.benchmarks`.
- The follow-up scope that motivated this work - a Chebyshev-filtered
  evolution, HFB-first, Anderson now, Broyden as the mixer upgrade -
  lives in `docs/chebyshev-evolution-scope.md`.
- The one-off branch is fully contained in `prec-criterion`'s history;
  it can be deleted once this branch is pushed. Not kept: the tail cache
  (dead end) and its CSV/plotting machinery (superseded by the harness).
