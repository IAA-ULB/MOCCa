# DECISIONS.md — decision queue for Wouter

One numbered entry per decision. Entries are closed by replacing status with
DECIDED, the date and one line of resolution - the entry then stays as the
record. Do not delete entries; do not open duplicates of closed ones.
Background lives in the design summary sections referenced - read those
before deciding.

## Open - user to decide

### D-10 Block-matrix generators are not MPI-valid — DECIDED (2026-12-09, option C)

Wouter: skip the J/spin property machinery on MPI, like PASTA already
does — these quantities are not needed on MPI runs. The `parallel` CI
job is disabled (`if: false`, comment points back here); re-enable it
once the generators are made MPI-valid (option A: designated-rank
block fills via the transfer routines, keeping block_matrix_module
rank-free) — that work is deferred, not lost. The interim
NPROCS == 1 guards at both update_spwf_properties call sites in
mocca.f90 stand as the permanent shape for the property machinery.
Still true and worth fixing when MPI work resumes: the dense
calcJ2andBelyaev path silently reads wrong slots on MPI ranks.

Evidence: the ifx `parallel (NLO, ifx)` CI job (runs 48093170929,
48257346276) segfaults at startup; reproduced locally in the oneapi
container with resolved tracebacks. Root cause: `Jm_derive` (and every
`HFPsi(:, :, g)` read with a global index in the block fillers) assumes
all spwfs are resident; under MPI `HFdPsi` is allocated `nwt_local`
(wavefunctions.f90:422) and `HFPsi` holds only the rank's share beyond
its `nwt_local` slots - out-of-bounds read (crash) or wrong-slot read
(silent garbage). The legacy loops of calcJ2andBelyaev were MPI-aware
(rank_map/spwf_inverse + transfer_psi/transfer_derpsi, see
b157aff9^ momentsofinertia.f90:270-283); the block-matrix migration
(b157aff9, c2902b87) dropped that. Serial builds are unaffected
(global == local), which is why only the parallel job is red.

Interim guards landed (uncommitted): update_spwf_properties_HF/CAN
skipped on NPROCS > 1 at both mocca.f90 call sites - these are
diagnostics, and skipping matches the PASTA precedent. NOT sufficient:
calcJ2andBelyaev runs on every print iteration via CalcEnergy
(calc_expensive), and its MOI corrections feed the energy the parallel
test compares; a skip would change MPI energies, not just crash.

Options:
- A. Make the generators MPI-aware: per stored block, the designated
  rank (rank_map of the block's first spwf) computes it, fetching
  partner spinors/derivatives through the existing transfer_psi /
  transfer_derpsi pattern; result broadcast. Consumers unchanged; the
  biggest effort, and it must respect D-8 (marker-free consumers).
- B. Keep a dedicated MPI-aware fill arm for the block-served
  consumers under MPI (the legacy loops, $MPI-guarded), block path for
  serial. Dual paths; smallest physics risk.
- C. Serial-only sprint, stated: guard calcJ2andBelyaev off under MPI
  and accept that the parallel test cannot run its energy comparison
  until A or B - the job then tests nothing and should be disabled.

Constraint from AGENTS.md: block_matrix_module stays rank-free; the
sprint is declared serial-only, so whichever option lands, the module
itself must not grow rank logic - the MPI awareness belongs in the
generator family (angular_momentum.f90) or the caller.

### D-1 Folded-composite class labelling (JxT/JyT) — DECIDED (2026-12-07, by implementation)

The measured folded-kinds resolution (design §14.1/§14.2/§2d) is operational,
not principled: both folded kernels measure symmetric kind +1 storage, and the
class bookkeeping that expresses this inside the type is a convention pinned
by measurement - J_x.T is tagged HERMITIAN x STY_EVEN, while J_y.T combines
symmetric kind with STY_ODD and therefore carries herm = ANTIHERMITIAN purely
as the kind-completing label (herm = kind * sty), not as a physical adjoint
class (the §2a kind machinery does not transfer to antilinear composites).

Question: is overloading `herm` as a storage label acceptable as the permanent
resolution, or should the type grow an explicit folded-composite constructor
path that names the antilinear composites honestly?

Constraint whichever way: the kernel-transpose oracle (and for derivatives
the mirror-kind oracle) stays the arbiter of every kind sign - never re-derive,
re-measure.

Resolution (2026-12-07, commit 08780ae2): neither of the two originally
framed options - the type grows a `lin` classification component
(LINEAR / ANTILINEAR, optional init input, default LINEAR). The kind rule
branches on the species: kind = herm*sty for LINEAR objects, kind = herm
for ANTILINEAR ones, whose `herm` is the adjoint class in the antilinear
sense - HERMITIAN for every TR composite of a hermitian linear operator,
by the fermionic-T theorem (O.T)† = −(T²)(O.T) = +(O.T). The
ANTIHERMITIAN kind-completing label is retired; `herm` states a physical
adjoint class for every object the type can hold. Guards: init refuses an
unrecognised lin and ANTILINEAR without TR_composite; rotate refuses
ANTILINEAR objects (bilinear U^T A U law, no consumer). The oracle
constraint above is unchanged - the theorem replaces only the label, never
a measurement. Design amendments: sections 2a, 2d, 3, 14.1, 15.2 of this
date; user-guide "Linear and antilinear operators".

Addendum (2026-12-08): the rotate refusal is LIFTED. The refusal's
stated reason ("no rotation consumer exists") was invalidated by the
step-22 consumer migration itself: calcJ2andBelyaev_HFB's cantransfo
legs rotate the TR-folded J composites, and landing them against the
honest generators instead (structurally zero while T is conserved)
zeroed the jx/jy content of every TR-conserving HFB run - the CI-red
of 2026-12-07, see design 3/6a/14.3 amendments of this date. The
composites' entries form a bilinear form, which the real
sector-diagonal rotations transform exactly as U^T A U - the same
block arithmetic rotate applies to a linear map; the fermionic-T
theorem and the oracle constraint above are unchanged.

### D-7 Time-reversal representation of operator matrices — DECIDED (2026-11-20)

Current state is producer-side and per-family: each generator module hands
out five informative objects (honest trio + the section-2d folded pair;
the sixth, nabla_z.T, is the structurally-zero corollary), with class tags
(word, herm, sty, kind, tau) hardcoded as init constants and pinned by
oracle assertions. tau, honest-vs-folded identity and the `$TR`/`$NTR`
branch selection live outside the type, so a consumer holding a block_matrix
cannot decide e.g. whether its trace equals the numerical trace x 2,
mirrors its partner, or vanishes by symmetry - the D-5 factor-2/fac-4
questions are the same deficit at the contraction level.

Proposal (Wouter): revert to storing the composites <a|O T|b> as the
T-conserving representation - less lean, more transparent to human users.

Options that were on the table: A type-level metadata + central
contracts; B folded twins as uniform first-class objects; C eager
full-basis matrices (the rejected prior section-15.8 wording).

Resolution (2026-11-20): shape A, with C as a debug/verification window
only. NOT a new storage representation - B is rejected, the five-object
convention and lean half-storage stand. block_matrix gains two
producer-supplied descriptive TR components (`tau`, `folded`) and
centrally implemented, oracle-audited contracts, including the honest
operator's doubled-basis trace Tr_full = Tr_stored + tau*conj(Tr_stored)
(section 15.8 mechanism 1); the complete doubled-basis matrix becomes a
per-family one-call debug window (the check_fullbox of 14.2b
generalised), for the gradient family discharging the deferred 15.6
opposite-half adjudication. The fold/mirror contraction contracts stay
D-5-gated. D-1 stays a separate labelling decision, resolved on its
own. Design amendments of this date: sections 2d, 3, 15.8.
Implementation is a new sprint step; the consuming migration
(calcJ2andBelyaev_HFB, section 14.4 row 3) follows it.

Addendum (2026-11-20, second round): (i) the per-family public
interface collapses to three honest generators plus one accessor -
the five-object interface was a landing-order artifact (the twins
predate the 15.8 implicit contract), the twin entry points demote
behind the accessor serving fold content packaged as the named twins
(sections 14.3/15.8 amendments of this date); the angular-momentum
accessor is the preamble to the row-3 migration. (ii) T-broken
handling: goodqn grows bit 4, "T good", iff the T generator is in
SYMSTRING (section 2c amendment; the STy classes stay valid in every
build since NLO-T conserves STy). Bit 4 set: the doubling layer is
defined; bit 4 clear: the accessor, debug window and trace contract
degenerate to stored-basis semantics and the physical trace is the
numerical trace. Runtime block counts are an unsound proxy for the
T scenario (a transient NLO-T basis holds only q(Rz) = +i seeds) -
the injected bit is the one honest source for marker-free code.

### D-8 ME-consumer marker-freedom — DECIDED (user directive, 2026-11-20)

Wouter values the ME/expect-value consumer code being free of Hephaestos
gates ($TR/$NTR branches, build-dependent slots) enormously - stated as a
standing design constraint, not a one-off: the honest-vs-folded scenario
is to be handled at the producer/generator layer and through injected data
(goodqn bit 4, the D-7 addendum's one honest source), never by branching
at the consumer. Consequence for the upcoming rows (§14.4 row 3
calcJ2andBelyaev_HFB and any later ME consumer): land them marker-free
and scenario-blind from the start, not as a later cleanup. Accessor/api
designs must be judged against this constraint.

FOLLOW-UP DISCHARGED 2026-12-08 (SPRINT row 25, user direction): the
folded flag of Nabla_half_fm is gone - the choice on goodqn bit 4
inside the producer, the $TR/$NTR gate at the CompCOMCorrection call
site deleted. The $TR/$NTR contraction gates of the migrated
calcJ2andBelyaev_HFB (J2_pairing_cut loops) stay PARKED on D-5 by user
direction: they encode distinct physics (half- vs full-density
weights, folded x/y pairing terms only while T is conserved), not a
flag residue.

### D-9 Angular-momentum house-cleaning: the diagonal-only path — DECIDED (2026-12-08, user directive)

The remaining mesh-space angular-momentum matrices scattered over
wavefunctions/mocca/cranking/HFB (the HF_*/can_* per-spwf diagonals fed by
update_spwf_properties) are to be rebuilt on the block machinery, not
mechanically moved. User directives of 2026-12-08:

- Rebuild only: the angmom/spin kernels stay in wavefunctions.f90; no
  move into angular_momentum.f90.
- The diagonal path is a FILL-TIME option of block_matrix (materialise
  only the sector-diagonal blocks' diagonal elements), not an
  on-demand pair accessor.
- Consumers: the spwf property tables (printing/IO, via
  update_spwf_properties), the cranking J2_sp/TotalAngMom sums, and the
  still-mesh-based calcJ2andBelyaev_BCS/HF loops. update_qp_angmom (qp_J)
  stays as is - it reads the HF_J diagonal and is served by the same
  migration for free.

Two corrections the survey forced onto the original framing:

- calcJ2andBelyaev_BCS/HF need the FULL off-diagonal content
  (|<i|J|j>|^2 weighted sums), so they cannot ride the diagonal-only
  path: they migrate to the scenario-blind Jmu_spme dense route, the
  step-20 pattern.
- J^2/JJ and the spin diagonals stay mesh-based: a block J.J product
  presumes the truncated basis resolves J|i> (the Q^2 argument), and
  spin has no design section yet. Registered as follow-ups, not losses.

Frame facts (user-confirmed 2026-12-08, corrected same day by the
cranking A/B): the CAN basis coincides with the HF basis in the HF/BCS
cases - but update_spwf_properties_CAN is gated on PairingType == 2
(HFB), where cantransfo is NOT trivial: the CAN slots must take the
full fill + rotate-by-cantransfo route (the first landing filled them
stored-frame and drifted every HFB run's canonical tables and cranked
trajectory; fixed after the cranking.sh A/B caught it). Only the
perform_transfo=.true. branch (diagsphamil=.false.) of the HF call
needs the HFtransfo rotation.

Addendum (2026-12-08, second user directive): the spin observables
follow into angular_momentum.f90 as a third family - explicitly NOT
a third module (printing/diagnostics only, not important enough for
a parallel rebuild). Design section 14.6; landed ungated first, the
arm and A/B gates to run when the machine frees up.

### D-2 Qlm_spme deletion gate — OPEN (design §13.2)

Purely a decision now. The routine's only remaining reference is the
off-by-default spme_oracle hook in fission_MOI.f90. Either Qlm_spme and the
oracle go together, or both stay permanently as the production-scale
cross-check of Qlm_spme_matrix. The moments unit net covers the generator
either way.

### D-3 CompNablaMelements deletion (design §15.5 row 4) — OPEN, deferred to the FAM phase

The remaining references are exactly: fam.f90 zmomentum, fam_testing.f90
test_RP_commutator (both user-deferred FAM phase), the definition in
densities.f90, and linear_momentum_testing's A/B oracle. Take the deletion
decision together with the FAM work.

### D-4 Dead code: verify_COM_motion and test_RP_commutator — OPEN

Both remain call-less (verify_COM_motion is a pushing-model diagnostic with
no call site anywhere; test_RP_commutator is commented out in fam_run.f90).
Enabling either - e.g. RP as an NLO-P zcom net - is a user decision, out of
the migration's scope. Both have been migrated to the generators so they are
build-clean if ever enabled.

### D-6 Sprint-source superfluous complexity — DECIDED (2026-11-20)

Cleanup sweep of the sprint's marker-free modules for over-engineering
(call audit 2026-11-20, against the design's planned consumers of §14.4
row 3 and §15.8). Candidates:

- a) `sym_block%transposed`: never set .true. by any code path, ignored
  by every reader (dense, print_dense) - the "partner access at access
  time" phase it was drafted for was superseded by the kind formula
  A(s',s) = kind * A(s,s')^T. DELETE recommended: type component, the
  init reset, two comment apologies, one unit-net assertion.
- b) `new_block_matrix` constructor sugar: zero callers outside its own
  unit test (every producer uses init + fill_blocks - the §14.3 wording
  "new_block_matrix-style constructors" landed as init/fill TBP pairs).
  DELETE recommended, together with its test_sugar arm; or keep as public
  convenience.
- c) `fill_elements` + the `element_filler` interface: the §5
  per-element fallback, "tests and prototypes only" - but no prototype
  ever used it; its only caller is its own unit test. DELETE recommended
  with test_fill_elements, or keep as the frozen-contract test path.
- d) `Nabla_basis_pointers`: called from exactly one place
  (Nabla_basis_derive); INLINE recommended, saves one routine.

Kept as load-bearing (audit verdict, do not re-litigate): the §15.8
retrieval contract of get_nabla_block + its four sector-image helpers
(serving CompCOMCorrection `$TR` per §15.8, arbitrated by the unit
arm), the whole §6a rotation machinery (feeds §14.4 row 3), print_dense
(the only human debug window, used by the moments dense-dump scenario),
sector_of. Rejected: consolidating the AX_X/Y/Z constants of the two
generator modules - block_matrix_module stays physics-agnostic and a
shared home for three ints buys nothing.

Constraint: deletions in block_matrix_module must amend design §5/§6
in the same commit (protocol rule 7); gates are the block matrix unit
net plus a frozen-build compile of the touched configs.

Resolution (2026-11-20): all four candidates approved and removed;
the keep/reject verdicts above stand. a-c in commit 2ccb5f4c,
d in the follow-up commit of the same date.

### D-16 qp-space rotations and the Bogoliubov state type — OPEN (proposal from the HFB module review)

Question: design §6a (amendment 2026-12-07) defers "the generalized,
pair-mixing successor of init_pair" to the qp/Bogoliubov phase. Should
that successor be a *generalization of sym_rotation*, or a sibling
type pair? The proposal (from a full review of the HFB module,
recorded in `docs/hfb_module_sprint.md`, targeted at `development` by
PR #200) is: a sibling pair, `bogoliubov_state` + `qp_rotate`, and a
re-scoping of the design language.

Findings the proposal rests on (code refs against `development` at
8b52df4):

- U and V are classifiable in the selection-rule sense: **U is op
  word 0** (nonzero only between sp sector s and qp sector s), **V is
  op word 1** (connects opposite signature blocks; conserves parity
  and isospin - P commutes with T, so Delta_{i jbar} couples equal
  parities; hence the HFB block pairs (1,2), (3,4), (5,6), (7,8)).
  The qp labels inherit the sector grading, so the "qp bookkeeping"
  of the §6a open door is definable.
- They are nevertheless NOT `block_matrix` objects: rectangular
  sp->qp, no adjoint class - the kind system's partner reconstruction
  `A(s',s) = k A(s,s')^T` does not apply. Their storage economies are
  two other relations: the **Kramers-image folding** when TR is
  conserved (store `U_r, V_r`; image blocks reconstructed *without
  transpose*, with the fermionic -1: `V_{ibar,kbar} = -V*_{i,k}`;
  the `PairingMatrices` technical-note convention), and the
  **symplectic-orthogonality constraints that couple U and V across
  objects** (`U^T U + V^T V = 1`, `U V^T + V U^T = 0` per block pair).
  h (word 0, hermitian) and Delta (word 1, antisymmetric) ARE genuine
  `block_matrix` material - collapsing the three hand-written
  encodings of the HFB Hamiltonian block structure, and giving the
  "Mystery sign" of `calcHFBgaps` (HFB.f90:1768,1803) a home as an
  oracle-pinned storage-kind convention.
- Blocking wrinkle: a blocked qp has its u-part on the opposite
  signature (the remark in `solvepairing_HFB_gradient`'s comment (i) -
  the origin of `grad_blocks`). The exchange is canonicalisable:
  `(u_k, v_k, f_k) -> (v_k, u_k, 1 - f_k)` leaves rho and kappa
  invariant (the k <-> kbar, E -> -E relabelling the configmatrix
  already exploits via `C(i) = 1 - C(i+N+N2)`). The type can choose
  the word-clean canonical form: every column stored with u on the
  qp's own signature, blocking carried entirely by `f_k`. That
  retires `grad_blocks` (and its `.wf` serialization,
  IO_wf.f90:838,1066).

Proposal (option B, recommended):

- `bogoliubov_state`: (U, V, f, eqp) per Kramers pair over the qp
  bookkeeping; Kramers-image folding when TR conserved; owns
  `complete()` (the left-half materialisation - structurally the same
  contract as `get_nabla_block`'s implicit complete matrix over the
  doubled basis) and the heavy-ball/Thouless evolution (state-changing,
  NOT a rotation; `ortho_bogo` the projection back onto the manifold).
- `qp_rotate`: the *state-preserving re-expressions*. Orthogonal per
  (occupation-block, Kramers-pair-signature) subblock; pair-mixing
  allowed only within f = 1/2 subblocks (the EFA leg of
  `diagonalise_H_free`), gated on the TR scenario bit, D-8 style.
  Acts as right multiplication `U -> U O`, `V -> V O` with the same
  block per qp sector; `f` unchanged; `eqp` recomputed; the momentum
  `prev` conjugated as `O^T prev O` on the doubled space
  (HFB_gradient.f90:1240-1250 by hand today); the ordering
  restorations - including the first-half reversal
  `transfo(T:1:-1,1:T)` of `permute_columns` - belong here.
- `sym_rotation` stays ungeneralyzed; its sector-mixing refusals stand.

Options:
- A. Generalize `sym_rotation` with a pair-mixing mode: one type, but
  weakens the refusals that are load-bearing bug-catchers for every
  existing consumer (see the 2026-12-07 defect - rotating the honest
  generators, structurally zero while T conserved, NaN'ing every
  TR-conserving HFB run), and forces occupation-awareness (`f`) into
  a type whose semantics are operator-basis changes.
- B. Sibling `qp_rotate` + `bogoliubov_state` (recommended): one
  invariant set and one refusal set per type; `init_pair`'s pattern
  (per-pair seed, checked-vanishing coupling) carries over as the
  constructor seed; consumers of qp-space objects (prev, FAM
  amplitudes, the J20/J11 qp images) get one shared re-expression
  machinery.
- C. No first-class rotation type: qp-basis changes as methods on
  `bogoliubov_state`. Smallest surface, but the auxiliaries listed
  under B need the same re-expression machinery - a method-only shape
  either duplicates it or makes the state type a grab bag.

Constraints whichever way: sector-word bookkeeping + `goodqn` shared
with `block_matrix`; every folding/kind sign oracle-pinned, never
re-derived (including the `calcHFBgaps` mystery sign and the `$TR`
forks in `GradUpdate`/`calcH20`/`calcN20`/`symmetrize_bogo`); D-9
sequencing stands; the type holds no mesh pointers and its fills keep
the MPI-safe ALLREDUCE paths until D-10; a gauge-fixing capability in
`qp_rotate` (canonical sign per column) would give `mix_pairing`'s
kappa-sign guard (HFB.f90:1437-1441 TODO) a principled basis.

## Open - technical adjudications (deciding test named; no user input needed)

### D-5 fac/4 and 2x TR factors in CompCOMCorrection (design §15.6) — RESOLVED (2026-12-09, user statement)

The factors are pure bookkeeping, not an unadjudicated mechanism:
`fac/4` is the canonical-occupation convention (rho_can carries the
Kramers-pair occupation, twice the per-state occupation of the doubled
basis) and the closing `2x` is the doubled-basis contraction itself.
No residual fermionic-T pairing phase; the signs are pinned by the
bit-identical A/B against the pre-change binaries (HF and BCS, $TR).
Both factors are kept verbatim in the block-native rewrite of the
routine; the rewrite itself is commit-referenced in SPRINT.md.

## Decided / resolved (record)

- 2026-12-08: D-9 — sequencing constraint (user directive): no HFB/Bogoliubov
  work is tackled before a complete HF calculation is operational. The
  qp/Bogoliubov-phase deferrals (cutoff round trip, jx_can_cut legs, the
  pair-mixing successor of init_pair) stay parked until then; the remaining
  HF-side sym_rotation consumers (FAM qp-space factor, Ksum/momentsofinertia
  chains) are unaffected and remain the NEXT UP work.
- 2026-11-19: matvec and matmat are DROPPED from block_matrix and the plan -
  the consumer audit found no caller (design §6/§10, commit 1230f34a).
- 2026-11-19: basis rotations are sector-diagonal real orthogonal ONLY
  (complex unitaries fall out of the STy-invariant model; signature-mixing
  rotations need a basis no config produces) - design §6a.
- 2026-11-19: the suspected K_x fill bug is REFUTED by A/B measurement -
  the symmetric `$TR` fill is correct; design §14.4 row 1 cancelled,
  §14.2 carries the audit.
- 2026-11-19: the angmom opposite-half O(1) purity prints were
  reduced-mesh chamber residues, not kernel errors (design §14.2b RESOLVED);
  the "jz_ij is always a real number" premise is judged green. One genuine
  transcription bug existed in a dead kernel and was fixed (caller-less,
  former F-2, commit 2421931f; the measure-never-trust-the-tag lesson
  lives in the personal notes registry's pitfalls file).
- 2026-11-19: parity-odd FAM fields in parity-conserving builds NaN by
  construction, identically in the parked pre-refactor anchor - not a
  regression; making them available is a long-term goal of this refactor.
- 2026-11-19: parity-broken merged blocks: only blocks 1 and 5 are populated
  at runtime, every stored state q(Rz) = +i - the s = block - 1 encoding
  stands in every build (design §2b/§2d).
