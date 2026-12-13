# Inventory: symmetry-block loops in the mean-field layer

A read-only survey of every remaining plain symmetry-block loop
(`do B = 1, 8` and family) in `src_orig/*.f90`, classified against the
block-matrix technology landed in this sprint (steps 0-29). Purpose:
decide, before the FAM phase, which sites are worth migrating and which
are not `block_matrix` material at all. About 114 raw hits across 23
files; every site was read and classified against the current surface:
`block_matrix` TBPs (`init`, `fill_blocks`, `dense`, `full_trace`,
`contract`, `diag`, `rotate`, `sector_of`), the producer families
(`Qlm_spme_matrix`/`fm`, `Nabla_half_bm`, `Jmu`/`Smu`,
`Pairing_half_bm`, `hfb_matrix`) and `sym_rotation` (`init`,
`init_pair`, `init_from_dense`, `set_sector`).

## A. Already on the block machinery - no action

| Site | What it is | Verdict |
|---|---|---|
| `momentsofinertia.f90:734` | `J_canonical_cut` pair-rotation driver | Step 24; the loops are `init_pair` + `rotate` - the idiom itself, not legacy residue |
| `angular_momentum.f90:1307/1322/1341` | the three loops in `J_canonical_cut` (to-HF-diagonal frame, back, canonical) | Same as above; all `init_pair` + `rotate` |
| `HFB.f90` three assembly sites (`solvepairing_HFB_direct` ~345, `figure_out_blocking_structure` ~767, `obtain_eqp` ~1040) | per-pair HFB supermatrix assembly | Migrated in design 16.7 row 3 (`ConstructHFBHamil_bm`); legacy `ConstructHFBHamil` kept as oracle |
| `HFB.f90:1833` `Pairing_half_bm` | pairing-family ME producer | Row 2 |

## B. Replaceable today, mechanically, with existing TBPs

| Site | What it is | Replacement |
|---|---|---|
| `basis_transform.f90:122/161` (`transform_mat`) | M' = C^T M C per superblock pair after a basis change | Exactly `sym_rotation%init_pair` + `rotate`; the dense-array twin of what step 24 already does on objects |
| `densities_sphamil.f90:121/200/272` (`calc_sphamil_me*`, `calc_delta_me`) | per-block/per-pair mesh integrations writing dense arrays with mirror fills and the mystery sign | The established producer pattern: `init` + `fill_blocks` + `block_filler` callbacks, with the `$TR`/`$NTR` loop shapes mapping onto XOR blocks + kind. Same shape as `Qlm_spme_matrix`/`Nabla_half_bm`/`Jmu` |
| `printing.f90:86` | HFBgaps transformation by HFtransfo (C^T gaps C per pair) | With `Pairing_half_bm` + `sym_rotation` now existing: `init_pair` + `rotate` on the pair object |

## C. Expressible, but a design decision is needed first

| Site | What it is | What is missing |
|---|---|---|
| `basis_transform.f90:194` (`transform_vec`), `:224` (`transform_diag`) | V' = C^T V per block (vector = diagonal operator) | D-9 deliberately kept vectors/diagonal operators out of `block_matrix`. Expressible as diagonal-fill + `rotate` + `dense`, but that needs the vector-layer decision, not new math |
| `cranking.f90:263` (`$NTR` `TotalAngMom`/`J2_sp`) | per-state J^2 sums reading `rho_can*HF_J` diagonal | HF_J is now block-served; the sum is `contract`/`full_trace` material, but the loop extracts per-state scalars from a diagonal - same vector-layer question as `transform_vec` |
| `densities_diag.f90:208/242`, `densities_offdiag.f90:151/182/282` (`densit*`) | kappa_cut = kappa*Pcutoffs*Pcutoffs^T per pair, then mesh accumulation sum kappa_ij phi_i phi_j | The kappa_cut step is a **diagonal similarity scaling**, not an orthogonal rotation - no TBP exists. A precedent already exists: `Jm_dress` (`angular_momentum.f90:1361`) dresses stored blocks element-wise with `cutw(i)*cutw(j)` - consumer-side, not a TBP. Promoting it (e.g. `dress`) is a small module-surface decision. The mesh accumulation is quadratic-form work per mesh point, outside the type's operator scope by design |
| `densities.f90:392` (`gen_unitary_transform`) | random symmetry-respecting unitary per sector (test utility) | Exactly the `random_orthogonal` + `sym_rotation` pattern used in the unit tests. Mechanical, but its value is test-only - fold into the D-4 dead-code question rather than migrate for its own sake |

## D. Not block_matrix material - per-state, qp-phase, bookkeeping

| Site | What it is | Why not |
|---|---|---|
| `evolution.f90:507/553/709/807/915` | locking threshold, locked-state handling, `diagsphamil` branching, hpsi per block | Per-state/per-vector work, not ME matrices |
| `functional_energy.f90:315` | per-state energy sums | Per-state scalars |
| `BCS.f90:434/467` | blocking candidate selection per block | Configuration bookkeeping |
| `printing.f90:457` | qp printing per block (maxloc/sum over Bogoliubov columns) | qp-phase, row-5 material |
| `HFB.f90` remaining loops (~873/988/1122/1233/1299) | blocking-structure location, config/occupation bookkeeping, per-block lambda slicing, `Canonical` per-pair rho diagonalization (DSYEV + `rho_can` extraction + kappa canonicalization), `reorganise_matrices` | qp-phase/blocking management; row-5 material, not block_matrix operations |
| `wavefunctions.f90:504-849, :1204` | rank assignment, `blocks_local` distribution, spwf-rank maps | MPI bookkeeping |
| `transform.f90:234-462` | `rank_map`/`spwf_inverse` bookkeeping, dispersion vector reshuffling | MPI bookkeeping |
| `timing.f90:488`, `IO_wf.f90:1603`, `mocca.f90:625` (commented) | per-block timers, blocking-structure consistency check | Infrastructure |

## E. Known-deferred / row-5

| Site | What it is | Status |
|---|---|---|
| `densities.f90:795/1147`, `functional_energy.f90:684` | `CompNablaMelements` (legacy gradient ME routine) | D-3: deletion deferred to the FAM phase |
| `fission_MOI.f90:759/817` | U/V extraction from Bogoliubov per superblock | Row 5's `bogo_transformation` carrier material (D-14) |

## Gaps in the current technology

1. **No diagonal-scaling (`dress`) TBP** - the kappa_cut steps in
   `densit*` need A -> D A D with diagonal D per block. `Jm_dress`
   already does this consumer-side; promoting it into
   `block_matrix_module` is a small but real surface decision.
2. **No vector/diagonal-operator rotation path** - `transform_vec`/
   `transform_diag`/cranking sums all live in a layer D-9 explicitly
   kept out of the type.
3. **Mesh-space contractions** (sum kappa_ij phi_i phi_j) are
   quadratic-form work per mesh point - outside the type's operator
   scope by design; the densities assembly tail stays consumer-side
   regardless.

## Mechanical vs needs-a-design

- **Mechanical follow-ups** (existing TBPs suffice, no new design
  section): `basis_transform transform_mat` -> `sym_rotation`;
  `densities_sphamil` ME producers -> `fill_blocks` + filler
  callbacks; `printing.f90:86` gaps -> `init_pair` + `rotate`.
- **Needs a design decision** (new section or D-9 extension, per the
  AGENTS.md prefer-asking rule): the vector/diagonal-operator layer;
  `dress` promotion to a TBP; whether `gen_unitary_transform`
  migrates or falls under D-4.
- **Already in the sprint plan as rows 4-5**: FAM pair images,
  `bogo_transformation` - the remaining qp-phase loops above are their
  consumers, not block_matrix material.

## Suggested next step before FAM

The mechanical cluster in **B**: `basis_transform` (one `sym_rotation`
consumer, about 30 lines) plus the `densities_sphamil` ME producers
(one new producer family exercising `fill_blocks` on a sphamil-shaped
operator - exactly the pattern the FAM pair images will need). That
retires the last plain `do B = 1, 8` ME-matrix loops in the mean-field
layer and leaves only the two design questions (vector layer, `dress`)
plus the D-3 deletion for the FAM phase.

Recorded 2026-12-13, matrix_refactor sprint, after design 16.7 row 3.
