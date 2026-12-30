# Sprint: HFB module consolidation (the direct/gradient solver split)

## Scope and motivation

A full review of the HFB pairing subproblem on `development`:
`src_orig/HFB.f90` (2399 lines), `src_orig/HFB_direct.f90` (1201),
`src_orig/HFB_gradient.f90` (1606), plus their call sites
(`pairing.f90` dispatch, `evolution.f90`, `IO_wf.f90`, `printing.f90`).

The layering itself is sound:

- `pairing.f90` dispatches on `pairingscheme` (0 -> direct, +/-1 ->
  gradient);
- `HFB.f90` holds the two drivers `solvepairing_HFB_direct` /
  `solvepairing_HFB_gradient` plus all shared infrastructure
  (`calcHFBgaps`, `PairingMatrices`, `Canonical`, `mix_pairing`,
  `calc_dispersion_HFB`);
- `HFB_direct` owns block diagonalisation + Fermi search +
  configuration construction; `HFB_gradient` owns the heavy-ball
  evolution and the H^{11}/H^{20}/N^{11}/N^{20} algebra.

The structural debt is concentrated in the **middle layer** and in the
**interfaces between the two solvers**, not in the solver modules
themselves. Each solver is internally coherent; the rot is where they
meet and where they duplicate each other.

## Finding 1: two diverged copies of Brent's method

`FindFermi_Brent`/`BrentBisection` (`HFB_direct.f90:531-870`) and
`find_fermi_brent`/`Brent_bisection` (`HFB_gradient.f90:449-710`) are
near copy-paste, differing only in the objective evaluation (one
`diagbyblock` vs one heavy-ball `GradUpdate`). They have already
drifted in ways that matter:

- The direct version evaluates only the moving bracket boundary
  (commit `50012c6`, `HFB_direct.f90:610-612`); the gradient version
  re-evaluates *both* boundaries every bracketing pass
  (`HFB_gradient.f90:549-556`), doubling the cost of the most
  expensive phase.
- Tolerances have silently diverged: `eps = 1.d-15`, step `0.01`,
  FailCount limit 300 (direct) vs `eps = 1.d-9`, step `0.1`,
  FailCount limit 76 (gradient). Some of this may be intentional, but
  nothing records why.

**Plan.** Factor one generic Brent driver taking the objective as a
procedure pointer; the direct path passes `diagbyblock`-based
evaluation, the gradient path passes a heavy-ball-update-based one.
Port the moving-boundary fix to the gradient path in the same stroke.
The diverged constants get a single home with the differences
documented (or removed).

## Finding 2: three Bogoliubov orderings and the index juggling between them

1. the direct-solver convention after `reorganise_matrices`;
2. the gradient-solver "ordered" convention with `grad_blocks`
   (`reorganise_Bogo_gradient`);
3. the textbook energy ordering used inside `diagonalise_H_free` /
   `permute_columns`.

Each boundary has its own hand-written permutation code
(`reorganise_matrices`, `reorganise_Bogo_gradient`,
`correct_ordering_eqp`, `symmetrize_bogo`, `permute_columns`). The
TODO at `HFB_gradient.f90:57-70` already admits the historical cause:
the gradient solver initially supported only f_mu = 0 and juggled
columns to compensate. Since it now accepts general occupation
factors, the column juggling and the whole notion of `grad_blocks`
should be retirable. Note `grad_blocks` is serialized into `.wf`
files (`IO_wf.f90:838,1066`), so the cleanup has a file-format
dimension.

**Plan.** One ordering convention everywhere; retire `grad_blocks`;
migrate the `.wf` attribute with a backward-compatible read (absent
attribute -> `grad_blocks = HFBlocks_global`).

## Finding 3: blocking identification is split-brained

`HFB_direct::find_partner` and Part 2 of
`figure_out_blocking_structure` (`HFB.f90:940-995`) implement the same
"closest-to-time-reversal-partner" search twice, in two different
index conventions. Worse, the gradient version pays for a *full
diagonalisation of both isospin HFB Hamiltonians plus a full
2nwt x 2nwt matmul* (`HFB.f90:744-837`) every SCF iteration merely to
identify blocked qps that the direct solver tracks for free.

**Plan.** One shared partner-finding routine. Once Finding 2 lands,
the blocked-qp identity can be tracked through the reorganisation and
the double diagonalisation disappears entirely.

## Finding 4: solver state has no single owner

History lives in `HFB` globals; gradient momentum (`Z_updates`),
step size and `grad_blocks` in `HFB_gradient` globals - but
`Z_updates` is *allocated in the HFB driver* (`HFB.f90:513-515`) and
`grad_blocks` crosses into the `.wf` file format. `blockJ`, a user
namelist parameter, is a module variable of `HFB_direct`
(`pairing.f90:125` notes the coupling itself).

**Plan.** Collect the gradient solver's state into a single derived
type (or at minimum a single module) owned by one layer.

## Dead code and objects

Confirmed unused anywhere in `src_orig/`:

- `construct_generalized_density` (`HFB.f90:2179`) - never called.
- `print_spme_real`, `print_spme_real_superblock`
  (`HFB.f90:2268,2366`) - only the complex variants are used (from
  `fam.f90`).
- `disp_bogo` (`HFB_gradient.f90:1109-1155`) - fully commented out,
  still advertised in the module header.
- `Bogoliubov_history` - **write-only** (`HFB.f90:250,526`);
  `mix_pairing` uses only `rho_history`/`kappa_history`. 2*nwt^2
  doubles copied every iteration for nothing.
- `qp_JTR`, `qp_JTI` - allocated, zeroed, and *printed*
  (`printing.f90:490,550`), but `update_qp_angmom`
  (`HFB.f90:2221-2266`) only ever accumulates `qp_J`. Permanent zero
  stubs in the output. (Note: the in-flight `matrix_refactor` branch
  supersedes this machinery - its step 23 serves the J/JTR/JTI slots
  from the block machinery, with `qp_J` reading the block-served
  `HF_J` diagonal unchanged by user direction. On a rebase this item
  shrinks to deleting the legacy HFB-side code; see the second side
  station.)
- Dead control flow: the `else` branch at `HFB.f90:239-244` saves the
  history, which is then unconditionally overwritten at
  `HFB.f90:246-250`.
- Dead variables: `it` computed but unused (`HFB.f90:342,774,855`);
  `blockindices` accepted by the gradient driver but only touched via
  the `trash = 0.0d0` suppress-unused hack (`HFB.f90:509`).
- Commented-out fossils: the left-half copy block
  (`HFB.f90:497-516`), the alternative `conjugp` constructions in
  `Canonical` (`HFB.f90:2050-2090`).
- Borderline: `FindFermi_secant` is reachable via
  `FermiSolver='SECANT'` but untested and undocumented; blocktype 5
  (`blockJ`) likewise. Decide: keep and test, or remove and `stp`.

## Performance opportunities (time), ranked

1. **`PairingMatrices` (`HFB.f90:1541-1566`) is a scalar O(nwt^3)
   triple loop** executed every SCF iteration by *both* solvers.
   rho = U f U^T + V^* (1-f) V^T and kappa are two DGEMMs per block
   pair each. Commit `bd6b9b0` did exactly this transformation for
   `calcHFBgaps`; this is the remaining hot spot of the same kind.
2. **`ortho_bogo` (`HFB_gradient.f90:731-810`) is Gram-Schmidt with
   scalar inner-product loops**, O(N^3) scalar, and it sits inside
   `GradUpdate`, which the Brent bracketing calls dozens of times per
   SCF iteration - the cost multiplies with item 3.
3. **Port the moving-boundary fix to the gradient Brent finder**
   (`HFB_gradient.f90:549-556`); or supersede via Finding 1's unified
   driver.
4. **`correct_ordering_eqp` (`HFB.f90:1095-1204`) squares the HFB
   Hamiltonian explicitly** (one extra 2T^3 matmul per block per
   iteration) just to obtain diag(W^T H^2 W). Since
   diag(W^T H^2 W)_i = ||H w_i||^2, compute `prod = H W` once (needed
   for the energies anyway) and take
   `disp(i) = sum(prod(:,i)**2) - eigen(i)^2`. Its own comment at
   `HFB.f90:1135-1137` also flags the full 2nwt^2 allocation that
   should be per-block.
5. **`figure_out_blocking_structure` diagonalises the full HFB
   Hamiltonian twice per iteration** (`HFB.f90:744-770`) when
   blocking is active - see Finding 3.
6. **DSYEV workspace churn.** `diagbyblock` sizes its workspace once
   per call; `obtain_eqp` (`HFB.f90:1048-1055`), `Canonical`
   (`HFB.f90:1997-2003`) and `diagonalise_H_free`
   (`HFB_gradient.f90:1200-1215`) still do the
   query-call-alloc-realloc pattern per block per call, inside Brent
   loops and per-iteration paths. Hoist to saved workspaces and
   settle the DSYEV vs DSYEVD inconsistency between the two solver
   paths.
7. Small, free wins: back-to-back `N20`/`N11` recomputation
   (`HFB_gradient.f90:324,327`); the precon block at the top of
   `gradient_step` computes all four H/N components that the loop
   then recomputes; `rho = 1.0_dp * rho` self-assignments
   (`HFB.f90:1460,1466`).

## Performance opportunities (memory)

- Drop `Bogoliubov_history`: -2 nwt^2 doubles persistent, minus one
  full copy per iteration.
- `HFBHamil` in `solvepairing_HFB_direct` is an **automatic array** of
  2 nwt^2 doubles (`HFB.f90:334`): ~130 MB requested on the stack at
  nwt = 2000 - a stack-overflow hazard on typical HPC shells. Make it
  allocatable.
- `figure_out_blocking_structure` holds a full 2nwt^2 HFB Hamiltonian
  *and* a full 2nwt^2 Bogoliubov matrix simultaneously
  (`HFB.f90:759-763`); per-block working arrays cut its footprint
  ~4x.

## Suspected bug to verify before anything else

`ConstructConfiguration`, case(1,3,5) (`HFB_direct.f90:207-214`): the
max-search *tests* `Bogo(sb+bi, sb+i)**2` but *stores*
`compare = Bogo(sb+bi+N, sb+i)**2` - condition and tracked value are
different matrix elements (U-part vs V-part of the column). The
comparison state is therefore inconsistent: a candidate can win the
test while `compare` records an unrelated (possibly tiny) value, so a
later genuinely-better column can lose. Affects blocked-qp
identification for index-based blocking (blocktypes 1/3/5) in the
direct solver. Verify with a degenerate configuration before touching
anything else there; the `! Please read the note ... before you start
tinkering` warnings in case(7) suggest this ordering has bitten
before.

## Side station: mesh-agnostic orthonormalisation infrastructure

The orthonormalisation sprint, this review, and the LOBPCG branch are
heading for a **fourth** (respectively fifth) separate
implementation of the same mathematical object:

1. `GramSchmidt` (`wavefunctions.f90`) - serial default, mesh space,
   ordered, lock-aware.
2. `Cholesky_orthonormalisation` (`wavefunctions.f90`) - MPI
   default, mesh space, dense but unordered, lock-unaware.
3. `ortho_bogo` (`HFB_gradient.f90:731`) - configuration space,
   hand-rolled scalar MGS, the BLAS-ification target of item 2
   below.
4. The LOBPCG branch's blocked CGS2 `orthonormalize_block`.

All four compute: an orthonormal basis for a set of columns, per
symmetry block, optionally orthogonalised against a **fixed** set of
columns. The core is always

    S = X^T X (DGEMM/DSYRK) -> L = chol(S) (dpotrf) -> X <- X L^-T (DTRSM)

with the "frozen set" variant being the block-bordered construction of
section (b) of `docs/orthonormalisation_sprint.md`: `Qi = Q_l^T Q_a`
(DGEMM), `Ca = Q_a^T Q_a - Qi^T Qi` (DSYRK), `dpotrf`,
`X_a = (Q_a - Q_l Qi) Ca^-T`.

The observation that makes the abstraction real rather than forced:
**`ortho_bogo`'s symplectic partner constraint is exactly the
frozen-set pattern.** Each Bogoliubov column must be normalised,
mutually orthogonal, and orthogonal to its time-reversed partner
(V^*, U^*)^T - and that partner column is never modified, i.e. it is a
"locked" column. The same kernel with an optional frozen-set argument
covers the mesh case (locked spwfs) and the configuration case (TR
partners); both are Gram-Schmidt with an invariant subspace.

### What to share, what to keep at the call sites

Share (a small utility module, Hephaestos-agnostic, plain rank-2
arrays):

- `orthonormalise_block(X, [frozen])`: overlap + factorisation +
  triangular solve, block-bordered variant when `frozen` is present.
- One rank-deficiency fallback (pairing collapse in the Bogo case,
  near-linear dependence in the mesh case): pivoted Cholesky or
  GS-with-reorthogonalisation, defined once.
- One home for the denormal/tail-flushing question raised in the
  orthonormalisation sprint - it applies identically to every
  consumer.

Keep in the callers (where the physics lives):

- **Ordering and slot semantics**: energy-ordered spwfs,
  `OrderSpwfsSym`, `spwf_map` renumbering. The orthonormalisation
  sprint established that ordering feeds locking and Fermi filling,
  i.e. physics trajectories; a naive shared abstraction would break
  exactly this.
- **Layout**: the mesh case obtains its contiguous `(4mv, N)` operand
  by pointer remap (`HFPsi` is memory-identical to it); the Bogo
  case's right-half slices are strided, so it copies the block to
  scratch first - O(N*2T), negligible next to the O(N^3)
  factorisation.
- **Parallel layout**: mesh columns are MPI-distributed, the
  Bogoliubov matrices are replicated; keeping distribution policy in
  the callers is what makes the shared kernel feasible at all.
- **Frozen-set construction**: locked-spwf bookkeeping vs the
  TR-partner gymnastics (with their `$TR`/`$NTR` sign conventions)
  stay at the call sites.

### Caveats

1. **Numerical acceptance is per call site, not per kernel.**
   Swapping `ortho_bogo`'s MGS for a Cholesky kernel changes rounding
   in a heavy-ball evolution that feeds Brent Fermi searches; the
   gradient solver's trajectories need the same bit-level golden
   treatment as the serial-default switch in the orthonormalisation
   sprint, not just an `X^T X = I` check.
2. **Freeze the interface only after the LOBPCG branch's CGS2 is
   evaluated as a third consumer.** A kernel designed around two
   consumers risks not fitting the third and spawning a fifth
   implementation - the exact failure mode this is meant to prevent.

### Placement in the plan

Fold this into step 2 below: when `PairingMatrices` and `ortho_bogo`
get BLAS-ified, put the dense core into the shared module rather than
into `HFB_gradient` - near-zero extra cost at that point, and it
retires one of the four implementations immediately. The remaining
consumers (mesh GS/Cholesky, LOBPCG CGS2) migrate as follow-ups.

## Side station: the qp/Bogoliubov phase of `matrix_refactor`

The in-flight `matrix_refactor` branch (open PR #146) reserves a
landing pad for exactly this consolidation: `init_pair`
(`sym_rotation`'s Kramers-pair constructor) is "the deliberate
two-blocks-at-a-time seed for the Bogoliubov machinery", and the
design summary §6a defers "the generalized, pair-mixing successor of
this constructor" to "the qp/Bogoliubov phase", together with the
dense-to-block packer problem. D-9 sequences it: HF operational
before any HFB/Bogoliubov work. The type work below therefore
belongs to that phase, not to this sprint - this section records the
design implications so the two efforts do not collide.

### What `matrix_refactor` establishes that bears on the type

- `block_matrix` (`src_orig/block_matrix_module.f90`, design §2-§6):
  operators stored per symmetry sector over the sector word
  `s = 0..7` (Rz-signature, parity, isospin), XOR selection rules,
  the `goodqn` mask, storage kind `k = herm x sty` (one half stored,
  partner reconstructed as `A(s',s) = k A(s,s')^T`), and
  `lin = LINEAR/ANTILINEAR` with fermionic `T^2 = -1`. Runtime
  surface: exactly `dense()`, `rotate`, `contract(wrow, wcol,
  isplit)`.
- `sym_rotation` (§6a): sector-diagonal real-orthogonal basis frames;
  `init_pair` extracts a Kramers pair and refuses mixed pairs.
- A stored/complete duality: the gradient family's
  `get_nabla_block` implements an implicit complete-matrix contract
  over the doubled basis (stored states plus their time-reversal
  images), phase conventions pinned by oracle, "never re-derive a
  composite kind sign".
- D-8 (scenario-blind consumers, producer-side gating on `goodqn`
  bits) and D-10 (block-matrix generators are MPI-invalid; the CI
  `parallel` job is disabled).

### Implications for the type definition

1. **The type is the qp phase's deliverable.** If the HFB
   consolidation introduced its own block layout first, the
   dual-bookkeeping problem the review criticises (`grad_blocks` vs
   `HFBlocks_global`) would reappear one level up: two sector
   bookkeepings coexisting.

2. **Frame vs columns.** U and V are *not* `block_matrix` objects -
   but not because they are unclassifiable. They are classifiable in
   the selection-rule sense: **U is op word 0** (nonzero only between
   sp sector `s` and qp sector `s`), **V is op word 1** (connects
   opposite signature blocks, conserves parity and isospin - which is
   why the HFB block pairs are (1,2), (3,4), (5,6), (7,8): P commutes
   with T, so Delta_{i jbar} couples equal parities). What they lack
   is the *kind* system: they are rectangular sp->qp, not
   (anti)hermitian, so the partner reconstruction
   `A(s',s) = k A(s,s')^T` - the storage economy of `block_matrix` -
   does not apply. Their storage economies are two other relations:
   the **Kramers-image folding** when TR is conserved (store
   `U_r, V_r`; image blocks follow *without transpose*, with the
   fermionic -1: `V_{ibar,kbar} = -V*_{i,k}`), and the **symplectic
   unitarity that couples U and V across objects** (`U^T U + V^T V = 1`,
   `U V^T + V U^T = 0` per block pair). So U, V live on the
   `sym_rotation`-successor side of the family as a Kramers-folded,
   sector-graded transformation *pair*, while h (word 0, hermitian)
   and Delta (word 1, antisymmetric) are genuine `block_matrix`
   objects - which collapses the review's "three encodings of the
   block structure" into word arithmetic, and gives the
   `calcHFBgaps` mystery sign (`HFB.f90:1768,1803`) a home: it is a
   storage-kind convention, to be pinned by oracle like every other
   kind sign.

3. **The stored/complete duality already exists.** "Left half not
   stored, reconstruct on demand" is structurally the same contract
   as `get_nabla_block`'s implicit complete matrix over the doubled
   basis. The `$TR`/`$NTR` sign forks in `GradUpdate`, `calcH20`,
   `calcN20`, `symmetrize_bogo` retire the D-8 way: choice
   producer-side, consumers scenario-blind.

4. **`rotate()` must not express the Thouless evolution.** Design §6a
   already states the full Bogoliubov image `U^T O U - V^T O^T V +/-
   ...` is NOT a rotation. The heavy-ball step changes the state;
   `rotate` handles only the sector-diagonal orthogonal basis changes
   (`cantransfo`, the HF-diagonal frame), and the §6a user direction
   stands: `Canonical` becomes a native producer filling the frame by
   `set_sector` during the diagonalisation.

5. **MPI: keep the type qp-space and replicated.** The HFB module is
   MPI-safe today precisely because everything it solves on is
   replicated (gaps via blockwise ALLREDUCE). The type holds no mesh
   pointers; its fills *from* mesh quantities must keep the
   ALLREDUCE paths, not the generator fill pattern, until D-10.

### The qp-space rotation type: `qp_rotate`, not a generalized `sym_rotation`

The design's "generalized pair-mixing successor" language is right
about the constructor pattern and wrong (in my assessment) about the
type. The qp phase needs **`bogoliubov_state` + `qp_rotate`**:

- `qp_rotate` holds the *state-preserving re-expressions*: same
  physics, different qp labels. Orthogonal per (occupation-block,
  Kramers-pair-signature) subblock; pair-mixing allowed only within
  f = 1/2 subblocks, where f is proportional to identity on the pair
  (the EFA leg of `diagonalise_H_free`), gated on the TR scenario
  bit. Acts as right multiplication `U -> U O`, `V -> V O` with the
  *same* block per qp sector (U and V share their column space - the
  word structure above pays off here); `f` unchanged; `eqp`
  recomputed; the momentum `prev` conjugated as `O^T prev O` on the
  doubled space (`diagonalise_H_free:1240-1250` does this by hand
  today), and the ordering restorations - including the first-half
  reversal `transfo(T:1:-1,1:T)` of `permute_columns`, which only
  makes sense on the doubled basis - belong here.
- Not a `qp_rotate`: the left-half completion (`symmetrize_bogo` -
  given the right half, canonicity determines the left half; no
  freedom to rotate; it becomes the state type's `complete()`) and
  the heavy-ball/Thouless updates (state-changing; the state type's
  own evolution operation, with `ortho_bogo` the projection back onto
  the manifold).
- Why not generalize `sym_rotation`: its refusals are load-bearing
  bug-catchers (the 2026-12-07 defect - rotating honest generators
  that are structurally zero while T conserved - was exactly a
  rotation-semantics blur); a pair-mixing mode would weaken the
  guarantee every existing consumer relies on, or split the type into
  flag-gated personalities. And it would force occupation-awareness
  (`f`) into a type whose semantics are operator-basis changes -
  `qp_rotate`'s block structure *is* occupation-block x signature by
  construction.

Four types, one invariant set and one refusal set each:
`block_matrix` (classifiable operators), `sym_rotation` (sp-side
frames), `qp_rotate` (state-preserving qp re-expressions),
`bogoliubov_state` (the state; owns `complete()` and the evolution).

### The blocking wrinkle, and why it is canonicalisable

The word structure of the *stored* U, V is clean only for the
unblocked vacuum: a blocked qp has its u-part on the opposite
signature (the remark in `solvepairing_HFB_gradient`'s comment (i) -
the origin of `grad_blocks`). But the exchange is a convention, not
physics: the relabelling

    (u_k, v_k, f_k) -> (v_k, u_k, 1 - f_k)

leaves rho and kappa invariant (it is the k <-> kbar, E -> -E
relabelling the configmatrix already exploits via
`C(i) = 1 - C(i+N+N2)`). The type can therefore *choose* the
word-clean canonical form: every column stored with u on the qp's own
signature sector, blocking carried entirely by `f_k`. That is the
decision that retires `grad_blocks`: blocking then perturbs `f`,
never the signature balance of the stored columns.

### Bonus: gauge fixing

A `qp_rotate` with an explicit gauge-fixing capability (canonical
sign per column, e.g. largest component positive) would give
`mix_pairing`'s kappa-sign guard a principled basis, replacing the
`1.2 * minval` heuristic whose TODO (`HFB.f90:1437-1441`) suspects a
phase-convention inconsistency.

### Collisions with this sprint's plan

- Steps 1-2 of the order of attack are kernel work, untouched.
- Step 4's ordering-convention and `grad_blocks` items are the qp
  phase's material (D-9); the Brent-driver and partner-finding
  unification are orthogonal to the storage abstraction and can land
  first.
- The `qp_JTR`/`qp_JTI` dead-code item is superseded by
  `matrix_refactor` step 23 (see the dead-code list).
- The proposal is filed as D-16 on the `matrix_refactor` branch
  (DECISIONS.md); a design-summary amendment will be needed there
  before any code.

## Order of attack

1. Zero-risk cleanup, no numerical change: delete the dead objects,
   the double recomputations, the fossils; `HFBHamil` -> allocatable;
   fix or explicitly stub the `qp_JTR`/`qp_JTI` printing.
2. BLAS-ify `PairingMatrices` and `ortho_bogo`, extracting the dense
   core into the shared orthonormalisation module of the side station
   above (pin with `hfb_direct_gradient.sh` plus a fresh reference
   commit; benchmark).
3. Verify the `ConstructConfiguration` compare bug; fix with a test.
4. The structural refactor (Findings 1-4): one Brent driver, one
   partner-finding routine, one ordering convention, `grad_blocks`
   retired, gradient state co-located. The Brent-driver and
   partner-finding unification are orthogonal to the storage
   abstraction and can land first; the ordering convention and
   `grad_blocks` retirement belong to the qp/Bogoliubov phase of the
   in-flight `matrix_refactor` branch (D-9 sequencing) - see the
   second side station and the D-16 proposal there. The known
   "Mystery sign" in `calcHFBgaps` (`HFB.f90:1768,1803`) is of the
   same family and should ride along, per its own comment.

Every step that changes numerical output needs a fresh reference
commit and the validation matrix of
`docs/orthonormalisation_sprint.md` (goldens, locking on/off,
`diagsphamil` on/off, one MPI build).

## Non-goals

- No change to the physics: the solvers' mathematics, convergence
  criteria and output formats stay as they are.
- No FAM-side refactoring beyond consuming the shared utilities.
- No `.wf` format break: `grad_blocks` disappears from the code
  before it disappears from the readers.
