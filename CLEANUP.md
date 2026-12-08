# CLEANUP.md — deletion backlog

Legacy machinery whose deletion is agreed in principle but gated on
migrating or retiring its remaining consumers. One entry per item,
closed by deletion (or by an explicit keep-verdict recorded here).
Background and gates live in DECISIONS.md and the design summary
sections referenced - this file is only the queue.

## CompNablaMelements (densities.f90) — D-3, FAM phase

The legacy dense gradient-ME routine, superseded by the linear_momentum
generator (design 15). Deletion gate (DECISIONS D-3), reference
inventory as of 2026-12-08:

- fam.f90 `case('zmomentum')` - the ONE live production consumer. Needs
  the both-halves complex packaging of nabla_z from the generator
  before this can go; no test in the tree exercises 'zmomentum', so the
  migration comes with its own FAM-phase net.
- fam_testing.f90 `test_RP_commutator` - call site commented out in
  fam_run.f90 (D-4); migrates or dies with the same step.
- linear_momentum_testing.f90 - the per-element A/B oracle. Goes with
  the deletion once the arm's own assertions (mirror oracle, accessor
  and window contracts) are judged sufficient as the only referee.
- functional.f90 stale import - REMOVED 2026-12-08 (no call existed).

## Transfer_psi / Transfer_derpsi / Transfer_derpsi_complete (wavefunctions.f90)

The rank-transfer wrappers of the legacy dense ME loops. NOT deletable
with CompNablaMelements - the two reference sets are disjoint:

- The only live callers are the legacy dense legs of
  calcJ2andBelyaev_HFB (momentsofinertia.f90, 24 call sites) - the legs
  parked until the qp phase (DECISIONS D-9).
- CompNablaMelements calls the lowercase transfer_psi/transfer_derpsi
  variants inside its own body (case-insensitive grep, the trap of
  2026-12-08: a case-sensitive grep undercounts Fortran references).

Policy question to settle before deletion: the MPI rank arguments
serve USE_MPI=1 builds (the cray-mpi machine template); stripping them
removes MPI support from the remaining legacy legs. Either migrate the
legs and delete the wrappers wholesale, or keep the serial branch as
plain copies - a user decision, not a cleanup rider.
