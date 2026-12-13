# SPRINT.md — matrix_refactor sprint: status snapshot

Status of the symmetry-block-matrix refactor sprint. One row per landed step;
detailed narrative lives in the git commit messages and in the design document's
amendment sections - never restated here.

- Authoritative design: `mocca-symmetry-block-matrix-design-summary.md`
  (repo root). Read it before touching block_matrix_module or any generator.
- Sprint constraints and operational workflow: sections below.
- Open user decisions: `DECISIONS.md`. Out-of-scope findings: registered
  in the personal cross-sprint notes registry (former FOUND_BUGS.md,
  removed from the repo 2026-11; F-1..F-12 remain traceable in git
  history), with F-3/F-7/F-8 cross-referenced as items 076/079/080 there.
- Machine-local state (executables, anchors, scratch dirs):
  `NOTES.local.md` (gitignored).

Maintenance rule ( AGENTS.md "Documentation protocol" is binding ):
this file is REWRITTEN when a step lands - flip the status column, move the
NEXT UP pointer - never appended to as a diary.

## Step table

| # | Step (design ref) | Status | Commit(s) | Gate(s) executed |
|---|---|---|---|---|
| 0 | Park FAM anchor `fam.NLO.reference.exe` (§13.3 row 0) | LANDED | tree at b719453e | none needed |
| 1 | Core block_matrix types, classifiability init, fill machinery (§3-§5, §10 steps 1-2) | LANDED | 395bde9d, 55272151 | block_matrix unit net |
| 2 | goodqn mask + injected `$GOODQN` (§2c, §10 step 3 / §13.3 row 1) | LANDED | 6a6d92c8 | masked-init unit tests; 4 configs compile |
| 3 | Multipole generator Qlm_spme_matrix/fm, both halves, chamber-weighted fill, spme_oracle hook, inertia switch, units flip (§13.3 rows 2-5) | LANDED | 9faf8238, 810986ab, d7f42ff2, 59ae4252, c0262789, 0b6de03f | golden minimal NLO 4849/4849 bit-identical; oracle agreement ~1e-15 (NLO/NLO-T/NLO-P); O16 inertia bit-identical vs legacy; fission.sh via CI vs pre-move baseline |
| 4 | Full-box reconstruction oracle, both halves (§10 step 4, amended) | LANDED | 497b1d94 | test_Qlm_fullbox green on NLO/NLO-T/NLO-P (identity ~1e-13 reassociation level, opposite halves <= 6.1e-16) |
| 5 | FAM get_qpme_op fed from Qlm_spme_fm ('multipole' and 'zcom') (§10 step 5) | LANDED | 20fca2e5 | fam unit tests SLy4; A/B vs parked fam anchor: Q20/Q22 famfiles bit-identical, GMRES residuals identical |
| 6 | Legacy Qlm_spme call-site cleanup (verify_COM_motion, test_RP_commutator) (§13.2) | LANDED | 4ca0f181 | golden minimal identical; fam + moments nets green; compiles |
| 7 | Basis rotations: sym_rotation + rotate (§6a, §10 step 7) | LANDED | aa95fb26 | unit net 53562 checks + 8 refusal scenarios; golden minimal identical; moments suite green incl. cross-build; all 4 configs compile |
| 8 | Angular-momentum generators + kernel-transpose oracle arm (§14.4 row 2; row 1 K_x fix CANCELLED by measurement §14.2) | LANDED | 51fa4e00 | arm green NLO (debug), NLO-T (debug), NLO-P (frozen -O3); symmetries.sh A/B for the K_x audit |
| 9 | 14.2b adjudication: dead-kernel pairing fix + check_fullbox full-box oracle (§14.2b, §14.3) | LANDED | 2421931f, 0792d678 | opposite halves <= 2.1e-17 all builds; "jz is real" premise judged green; kernels fixed stay caller-less |
| 10 | Gradient generators (honest nabla trio + folded twins, get_nabla_block, tau contract) + arm (§15.5 row 1) | LANDED | de496fd0 | arm green NLO/NLO-T (debug, legacy agreement 2-5e-15), NLO-P (frozen -O3); NLO-TP compile |
| 11 | CompCOMCorrection fed from linear_momentum generators (§15.5 row 2) | LANDED | 0a36d261 | row-0 scenarios vs parked pre-migration binaries: energies bit-identical ($TR), log body bit-identical ($NTR cranked Mg24); golden minimal identical |
| 12 | verify_COM_motion migrated to Nabla_half_fm (§15.5 row 3) | LANDED | b68ba67b | source-level; NLO/NLO-T mf compiles |
| 13 | D-6 dead-surface simplification: transposed flag / new_block_matrix / fill_elements dropped, Nabla_basis_pointers inlined (design §3/§5/§6 amended) | LANDED | 2ccb5f4c, 7771f3be | block unit net 50254 checks green; 4-config frozen -O3 mf compile; golden minimal 4849/4849 identical |
| 14 | COMMENT CLEANUP of the sprint's production modules (parked deferral discharged; the testing arms keep their verification-contract banners) | LANDED | f3fbe9f1, 38cb86f6, df48b5c4 | frozen -O3 NLO mf compile per module; block matrix unit net green |
| 15 | block_matrix developer reference: docs/user-guide/block-matrix.md + nav | LANDED | b9483982 | none (documentation; mkdocs build blocked locally by missing pymdownx) |
| 16 | D-7 row 1 (design §15.9): type layer - `$GOODQN` bit 4 in Hephaestos, tau/folded components + TAU_EVEN/TAU_ODD, mandatory tau at every init call site, the bit-4-gated honest-trace contract full_trace (+ the folded-composite refusal) | LANDED | ccf485d4 | block unit net 50260 checks 0 failures, refusal scenarios 1-9 all refused; 4-config frozen -O3 mf compile 0 errors, per-config masks as recorded in design §2c; golden minimal NLO 4849/4849 identical |
| 17 | D-7 row 2 (design §15.9): interface collapse - the get_J_block accessor in the get_nabla_block shape (F-12 fix: effective-word gate in both accessors), Jt_spme_matrix deleted, NablaT_spme_matrix private behind Nabla_half_fm, arms build their own folded twins and assert the accessor packaging + the production lane | LANDED | 67a0d31d | arms green NLO/NLO-T/NLO-P with moments net + cross-build 0 (fold agreement 0.0 on NLO and NLO-P, tau both-ways 4.4e-16/1.1e-16, halffm lane 0.0); NLO-TP mf compile; NLO mf+fam compile 0 errors; golden minimal NLO 4849/4849 identical; block unit net 50260/0 |
| 18 | D-7 row 3 (design 15.9): debug windows - get_J_complete/get_nabla_complete, the eager doubled-basis complete-matrix materialisation per family (bit-4-cleared init, honest kernels on materialised T-images); arms assert window/accessor agreement per block, the full_trace contract and the bit-4-clear degeneration; the gradient fullbox_nabla_me + check_fullbox discharges the 15.6 opposite-half adjudication | LANDED | 7179a85c | arms green NLO/NLO-T/NLO-P with moments net + cross-build 0 (window vs accessor 0.0-4.4e-16 with image-image blocks at FULL tau coverage, degeneration exact, trace contract holds; 15.6 verdict: residues, no kernel bug, numbers in design 15.6); NLO-TP mf compile; NLO mf+fam compile; golden minimal NLO 4849/4849 identical; block unit net 50260/0 |
| 19 | NAME UNIFICATION (user-directed cleanup, not a design step): sym_matrix type + *_sym_matrix procedures -> block_matrix everywhere; docs/user-guide/sym-matrix.md -> block-matrix.md; zero remaining sym_matrix occurrences | LANDED | 963e6d3a | block unit net + refusal scenarios green; moments net + cross-build green NLO/NLO-T/NLO-P; NLO-TP + NLO fam compile; golden minimal NLO 4849/4849 PASS (0.17% tolerance) |
| 20 | Consumer migration (design 14.4 row 3, D-8): calcJ2andBelyaev_HFB fills jx/jy/jz from the scenario-blind Jmu_spme - honest trio in T-broken builds, honest J_z plus the folded pair in T-conserving ones, the choice on goodqn bit 4 inside the producer; j-matrix fill source marker-free, kernel arithmetic and contraction gates unchanged | LANDED | e3501416, 7aab4b63 (rename) | symmetries.sh SLy4 (four builds, cross-build consistency 0) with pre-migration worktree A/B: all four logs bit-identical in physical content, timers and 1e-15 commutator residues excepted; golden minimal NLO 4849/4849 identical; block unit net 50260/0; NLO fam + 4-config frozen mf compile |
| 21 | D-1 RESOLVED BY IMPLEMENTATION: the lin classification field (LINEAR/ANTILINEAR) with the branched kind rule - kind = herm for ANTILINEAR TR composites, herm the antilinear adjoint class (fermionic-T theorem); the sty-odd ANTIHERMITIAN kind-completing label retired; init guards (unrecognised lin, ANTILINEAR without TR_composite) and rotate refusal (bilinear U^T A U); design 2a/2d/3/14.1/15.2 + user-guide amended | LANDED | 08780ae2 | block unit net 50420/0 + refusal scenarios 1-12; 4-config frozen -O3 mf compile + NLO fam compile; moments + angular/linear arms green NLO/NLO-T/NLO-P (folded twins kind 1 as measured, oracle agreements 1e-13..1e-15); golden minimal NLO: converged energies/deformations/residual tables identical, token diff environmental (reference built on Ubuntu gfortran 13.3, this checkout Debian 16.2 - degenerate-eigenvector choices, the F-9 mechanism; no golden reference exists for this toolchain) |
| 22 | sym_rotation consumer migration, first legs (design 6a amendment): the pair constructor init_pair (Kramers pair from a dense C, coupling checked vanishing, identity elsewhere - the deliberate two-blocks-at-a-time seed for the Bogoliubov machinery); calcJ2andBelyaev_HFB's first cantransfo legs rotate the Jmu_spme_matrix objects per pair, the J2 contraction served from the rotated dense expansions; the HFtransfo cutoff round trip and the jx_can_cut legs stay dense (the packer's tau/TR_composite init inputs are producer knowledge - D-8), deferred to the qp phase | LANDED + FIXED | 50a6181e, fe8767ee (defect fix) | block unit net 50490/0 + refusal scenarios 1-12 (incl. the mixed-pair refusal) + test_init_pair + the antilinear bilinear-law rotate check; 4-config frozen -O3 mf compile (per-config wipe: the init_pair TBP invalidates consumer vtables, F-4); golden minimal NLO physical content bit-identical vs the pre-migration binary on this toolchain (banner+timers only; vs the committed reference the token diff stays environmental, see row 21); moments + angular/linear arms green NLO/NLO-T/NLO-P (the defect-fix arm adds the blind-packaging twin check); blocking.sh BXL/BXL-T ALL PASS on the defect-fix build (the CI-red test of 2026-12-07: the 2026-12-07 landing rotated the honest generators, structurally zero while T conserved, NaN'ing every TR-conserving HFB run - corrected legs A/B-clean vs the step-21 binary, design 6a CORRECTED); symmetries/fission/continuation deferred to CI (limited local capacity) |

| 23 | D-9 ANGULAR-MOMENTUM HOUSE-CLEANING (design 14.5, DECISIONS D-9): the diagonal_only init option + diag accessor in block_matrix (dense/rotate refuse such objects, full_trace stays valid); the Jmu_spme_diagonal producer (the printing convention: the T-folded composite diagonal for x/y in every build, honest J_z; fold route via the accessor's stored-row/image-column service, t-kernels direct while T broken) + the J_spwf_properties consumer service (stored-frame diagonal, or full fill + rotate by HFtransfo/cantransfo); update_spwf_properties' J/JTR/JTI slots filled from the block machinery (J^2/JJ/spin/r2/P stay mesh-based - the Q^2 truncation argument, no spin design section); calcJ2andBelyaev_BCS/HF on the Jmu_spme dense route, the $NTR HF z-loop double-count fix (registry item 068, user-directed; J2_pairing_cut(3) only, Belyaev(3) never affected); plus the SPIN family (design 14.6, user directive - third family inside angular_momentum.f90, no parallel module): honest trio/composites/get_S_block/Smu_spme_diagonal + S_spwf_properties, the spin/STR/STI slots served from the block machinery in both frames, the test_spin arm block (mirror-kind oracle, fold-vs-t-kernel assertions) | LANDED + FIXED | 9f232e82, 1a944230, 8daeb254 (CAN-frame defect fix), b157aff9, dc62c544 (+arm fix) | block unit net 52060/0 + refusal scenarios 1-14; angular arm green NLO/NLO-T/NLO-P incl. the diagonal and spin tests (fold, t-kernel and identity-rotation routes all identical to the legacy per-state kernels; the spin identity-rotation check first failed on unzeroed test slots - test-side, fixed); moments net + cross-build green (HF; the BCS variant's NLO-T refusal "BCS not allowed when breaking T" is pre-existing input validation); minimal NLO A/B vs a pre-step worktree build: physical content bit-identical (timers only), incl. the SxT/SyT/Sz columns; cranking.sh NLO-T (J/omega/gradient Mg24): the J family after its defect fix passes its hardcoded checks with final energies matching the anchor to 9+ digits and reassociation-level trajectory drift, the spin family fully bit-identical in all three scenarios; 4-config frozen -O3 mf compile + NLO mf+fam compile 0 errors; golden reference not comparable on this toolchain (astropc19-keyed, NOTES.local); fission/symmetries/blocking/fam nets deferred to CI |

| 24 | Ksum & momentsofinertia (design 6a amendment): survey verdict - the Ksum family has no rotation-shaped chains (Bogoliubov images and transposed V terms are qp-phase material), the migration target is the deferred legs of calcJ2andBelyaev_HFB; the producer-side J_canonical_cut service (per-Kramers-pair init_pair round trip through the HF-diagonal frame, skipped when diagsphamil, cutoff dress by cutw weights, cantransfo rotations) returns the DRESSED stored-basis expansions plus the canonical ones - the legacy dressed the matrices in place and calcJ20/calcJ11 consume the dressed inputs, so the canonical-only first shape lost the cutoff suppression of the printed Belyaev (+0.78% uniform at iteration 0, design 6a CORRECTED 2026-12-08, fixed before commit); consumer's dense jx/jy/jz fills and the cut_cr helper removed | LANDED | 7054ae67 | cranking.sh NLO-T A/B vs the pre-cut parked anchor: J/omega/gradient bit-identical in physical content (timers only); minimal.sh NLO A/B bit-identical vs pre-step anchor; moments net + cross-build green; 4-config frozen mf compile + NLO mf+fam compile 0 errors; fission/symmetries/blocking/fam nets deferred to CI |

| 25 | D-8 FOLLOW-UP, folded flag (design 15.9 row 2 amendment, DECISIONS D-8): Nabla_half_fm scenario-blind - honest z always, honest x/y while T broken, the TR-folded composite while conserved, the choice on goodqn bit 4 inside the producer; the $TR/$NTR gate at the CompCOMCorrection call site and the explicit .false. at the Psp call deleted; the arm's explicit folded access moves to the public NablaT_half_fm reference and check_halffm additionally asserts the scenario-blind lane serves the twin while bit 4 is set; the J2_pairing_cut $TR/$NTR gates stay PARKED on D-5 (distinct physics: half- vs full-density weights, folded x/y terms only while T conserved - user direction) | LANDED | 595f3c8e | moments net + cross-build green NLO/NLO-T/NLO-P, halffm twin and scenario-lane checks exact 0.0 (lane check armed on NLO/NLO-P, skipped by design on NLO-T); minimal.sh NLO A/B vs the step-24 anchor bit-identical in physical content (0 diff lines); 4-config frozen mf compile + NLO mf+fam compile 0 errors; fprettify/fortitude clean; CompCOMCorrection's own numerical A/B (no local scenario arms COM2body) deferred to CI with blocking/fission |

| 26 | CompCOMCorrection block-native cleanup + D-5 (design 6 amendment, DECISIONS D-5 RESOLVED by user statement 2026-12-09): the block_matrix `contract(wrow, wcol, isplit) result(s(2))` op - weighted Frobenius sum over the REPRESENTED matrix: stored blocks plus the kind partners of off-diagonal ones (dense() semantics; the partner's weighted square equals the stored block's - transpose permutes the weights, the kind sign squares away), split by global row group at isplit; the scenario-blind block-valued accessor Nabla_half_bm (Nabla_half_fm becomes its dense() wrapper, kept for the arm's production-lane check; Psp of verify_COM_motion takes the block lane's dense()); the ph and $TR pp legs of CompCOMCorrection rewritten as contract calls, no dense nwt^2 loops and no isospin-mask vectors (the split is the isplit argument); the $TR factors kept verbatim per the D-5 resolution: fac/4 = rho_can pair-occupation convention, tail 2x = the doubled-basis contraction; the module-level COM2_ph/pp_debug arrays and the commented-out debug prints deleted; the $NTR mirrored pp leg stays dense - registry item 077 | LANDED | 2d6b36c8 | block unit net green (incl. refusal scenarios 1-14); HF O16 A/B vs the pre-step worktree anchor: physical content identical (42 timer lines only); BCS O16 A/B exercising the $TR pp leg with nonzero kappa: physics identical (42 timer lines only); 3-config frozen -O3 mf compile; two A/B-caught defects fixed during the step (unrestored isospin-mask weights in the intermediate masked shape - eliminated by the final no-mask shape; partner blocks missing from the contraction); golden minimal not comparable on this toolchain (astropc19-keyed reference, row-21 environmental token diff) - the A/B is the gate; $NTR cranked-Mg24 HFB A/B not run (registry item 077) |
| 27 | Design 16 row 1: the pair species (PARTICLE_HOLE / PARTICLE_PARTICLE / HOLE_HOLE, D-15) - the `channel` component, init's branched kind rule (pair kind derived: honest -1 / folded +1), herm required/refused per channel, the diag and diagonal_only/lin refusals; unit net + refusal scenarios 15-19 | LANDED | f0fc573 | block unit net 52636/0 + refusals 1-19; 4-config compile on the LOCAL conda gfortran -O3 (deviation from "frozen make.inc" - no anchor on this toolchain, noted); minimal.sh NLO A/B vs pre-step build bit-identical physical content; golden reference astropc19-keyed not comparable (row-21 mechanism, pre-existing) - the A/B is the gate |
| 28 | Design 16 row 2: the pairing family - TAU_PAIRFAM = TAU_ODD settled in the 16.2 class table (the pair tensor's T-image content kappa_Tu,Tv = -conj(kappa_uv) at the storage Kramers phases; D-7 descriptive metadata here, never read: the honest word-1 object has no diagonal blocks and full_trace refuses TR composites), the scenario-blind producer Pairing_half_bm beside calcHFBgaps (verbatim gather of the storage-basis dense arrays; word 0 folded / 1 honest by goodqn bit 4, the D-8 pattern; classes: sty STY_EVEN per the kernel theorem, kind derived honest -1 / folded +1), the pairing_testing arm wired into unit_testing before the moments suite (class table, packaging oracle dense() vs the legacy arrays at the machine-precision bar - the legacy mirror fills accumulate independently, fold symmetry Delta_iTj = Delta_jTi measured on the real fold, honest full_trace = 0); no production call sites | LANDED | 9c92384 | pairing arm green on moments_unit_tests.sh NLO --pairing HFB: NLO fold 4 blocks, NLO-T honest 4 blocks, NLO-P merged-parity fold 2 blocks, all suite statuses 0, cross-build 0; block unit net 52636/0 + refusals 1-19; fortitude clean; 4-config compile on the LOCAL conda gfortran -O3 (no frozen anchor on this toolchain, noted); A/B vs the pre-step worktree build: minimal.sh NLO (HF) and an O16 HFB 10-iteration scenario both bit-identical in physical content (90/95 timer-table lines only); golden reference astropc19-keyed not comparable (row-21 mechanism, pre-existing) - the A/B is the gate |

| 29 | Design 16.7 row 3: the static supermatrix - the `hfb_matrix` composition type in block_matrix_module (the four Nambu slots + static_mode per design 16.5; D-11 option A: two stored constituents, the hole side served by the 15.8 mechanism-1 mirror contracts, never stored; init_static guards the shared basis (n/st/goodqn), the m11 word-0 honesty and the pairing family's word contract - fold word 0 / honest word 1 per bit 4, plus the fold's stored-half premise); `dense()` = the ConstructHFBHamil arrangement verbatim (the four diagonal groups, the pairing slots at the legacy positions, the untransposed (2,1)/(4,3) slots); `apply` = the supermatrix matvec in the dense() layout (the (X, Y) consumer layout a row-4/5 question); `rotate` = the delegation; the three ConstructHFBHamil call sites migrated to `ConstructHFBHamil_bm` (Sphamil_half_bm beside Pairing_half_bm), obtain_eqp's post-assembly lambda correction retired (D-12 discharged: the caller-side shifted h, the shift riding the mirror to the second Nambu diagonal) | LANDED | 87e3ac9 | block unit net 52690/0 + refusal scenarios 1-24 (test_hfb_matrix: dense() bit-identical to the replicated legacy arithmetic on all 7 patterns honest+fold; the D-12 shifted-m11 assembly bit-identical to the legacy post-assembly correction; apply vs the assembled matvec at the reassociation level; the rotate delegation); instrumented in-run A/B (27 H-assembly comparisons on the O16 HFB direct + gradient scenarios) maxdiff = 0.0 exactly, instrumentation removed after the gate; minimal.sh NLO PASS; A/B vs the pre-step worktree binary: HF, HFB-direct and HFB-gradient scenarios bit-identical in physical content (banner + timers only); 4-config mf compile on the LOCAL conda gfortran -O3 (deviation from "frozen make.inc" - no anchor on this toolchain, noted); pairing arm green on the moments suite NLO/NLO-T/NLO-P, cross-build 0; golden reference astropc19-keyed not comparable (row-21 mechanism, pre-existing) - the A/B is the gate |

Test-infrastructure commits alongside: cd8d9b8e (moments_testing + unit_test
flag to &mesh/), 7dcc6118 + 57217a28 (cross-build runscript + CI job),
b64a9707 (block_matrix CI job), ed8cac5f (fam golden reference for the
spurious-mode scenario).

## NEXT UP

1. Design 16.7 row 4: the FAM pair images F20/F02 (the inherited
   classification of 16.3) behind the existing transform_sp_to_qp
   lanes; the general mode of hfb_matrix lands there (init_general,
   the four independently classified members of the FAM supermatrix),
   and with it the (X, Y) amplitude-pair layout of the supermatrix's
   apply - row 3's apply is the dense()-layout matvec, the mode-blind
   shape. Gates: fam unit tests; A/B vs the parked fam anchor.
2. Design 16.7 row 5: the Bogoliubov-transformation carrier (D-14:
   the eager init_from_dense, to_qp/to_sp on (X, Y) pairs, the
   supermatrix similarity transform composed at the caller); family
   oracle vs the dense bogo chains (transform_sp_to_qp, calc_Q20).
3. The remaining sym_rotation consumers of §6a: the J2_pairing_cut
   `$TR`/`$NTR` contraction gates of calcJ2andBelyaev_HFB are
   UNBLOCKED (D-5 resolved 2026-12-09); fission.sh stays the heavy
   gate at the end of the chain.
4. The D-9 leftovers: the spin-family and diagonal t-kernels
   (angmom_xt_real/angmom_yt_imag and their spin twins) are
   oracle-only references of the testing arm and the $NTR migration
   paths - their deletion is D-2-adjacent. qp_J reads the
   block-served HF_J diagonal unchanged (user direction).
5. Then the §13.5 deferred items (odd-m / Im-operator FAM fields end
   to end, Im-operator Ksum/calc_Q20 generalisation), or first dispose of the
   remaining Qlm_spme reference (DECISIONS.md D-2).

Deferred / parked (not lost - do not re-litigate):
- ConstructHFBHamil is caller-less since row 3; its deletion (or
  permanent status as the production-scale oracle, the D-2 pattern)
  is a user decision alongside D-2. The measured layout caveat: the
  pairing slots presume N2 = 0 or N = N2 per superblock pair - true
  for every basis the tree produces (Kramers pairing); recorded in
  design 16.5's landing record.
- The $NTR mirrored pp leg of CompCOMCorrection stays dense (registry
  item 077 in the personal notes registry): a mirrored double-block
  sum through conjugp, not a contract shape; user-deferred 2026-12-09,
  gated by a cranked-Mg24 HFB scenario that must be rebuilt first.
- §15.4 DEN-vs-cantransfo audit; sym_rotation production consumers
  (candidates in design §6a).
- FAM rows beyond step 5 (CompNablaMelements deletion, test_RP_commutator)
  - deferred by user direction; see DECISIONS.md D-3/D-4.
- Spin operators beyond J (the spin_* kernels) - no design section yet.
- MPI validity of the block-matrix generators (D-10, 2026-12-09): the
  generators read spwf storage with global indices; under MPI that
  crashes/garbles. Property updates are skipped on NPROCS > 1
  (mocca.f90), the CI `parallel` job is disabled - re-enable together
  with MPI-aware generator fills. See DECISIONS.md D-10.

## Conventions (user-confirmed; full reasoning in commit messages and design)

- Folded meshes: TR/conservative builds carry the z-fold in dv, so nz=12 is a
  24 fm z box; parity-broken builds store z UNFOLDED and need nz=24 for the
  same box (nz=12 converges to a different truncated-box state, ~88 keV off
  for O16/SLy4 - broken input, not new physics). Broken-symmetry inputs also
  demand even nwn/nwp and allowtransform=.true. in &IO/.
- MOCCa's time reversal is FERMIONIC: T**2 = -1 (design §14). The antilinear
  composite J_mu.T is HERMITIAN as operator; both folded twins MEASURE kind +1
  symmetric storage; K_y = J_y.T carries herm = ANTIHERMITIAN purely as the
  kind-completing label (herm = kind * sty). All kind signs are test
  assertions settled by oracle, never re-derived (design §14.1/§14.2).
- Odd-m multipole operators are structurally zero in TR-conserving builds
  (stored sectors all q(Rz)=+i, XOR partners empty). Their wobbling-relevant
  content exists only when TR-broken blocks are populated.
- One-body Q^2 through sp matrices presumes the truncated basis RESOLVES Q|i>
  - false for any MOCCa basis (failure ~1e4 relative, worst at high l). No
  Qlm^2-vs-mesh Squared test exists or can exist.
- Cross-build comparisons are meaningful only through basis-independent
  invariants (traces) of common operators (even m) on the SAME state: the
  moments suite compares the three builds on their common initialisation with
  maxiter=0 (motivated by a CI failure where each build stopped at a different
  point of a near-flat convergence landscape - environment-sensitive by
  construction, not a machinery error).
- Parity-odd FAM FIELDS in parity-conserving builds NaN by construction (the
  FAM machinery cannot represent a parity-breaking excitation; identical in
  the parked pre-refactor anchor). The working scenario is the parity-broken
  build. NLO-P fam validation scenarios: see registry item 079 and
  NOTES.local.
- The unit_test flag lives in &mesh/ (geninfo) and arms every executable's
  own suite: moments from Run_MOCCa, fam from fam_run, plus the
  angular-momentum and linear-momentum arms (wired in mocca.f90, before
  run_moments_tests).
- Storage single-node by design (design §1/§12); keep block_matrix_module
  free of rank-dependent logic and of `$`-markers; the sprint is serial-only.

## Operational workflow

- Quick compile iterations: debug profile -
  `make CONFIG=X clean` then `make CONFIG=X mf INCLUDE=gnu-debug` (-O0,
  bounds checks, no HDF5). The debug profile is again usable for every
  CONFIG now that the Coulomb crash (former F-1, fixed in 0d883c19) is fixed.
- The root `make.inc` stays frozen (-O3 + HDF5) and must back every numerical
  gate or golden comparison (it is the trust anchor for the golden logs and
  parked executables). make.inc is outside the dependency graph: an
  INCLUDE= switch without clean yields mixed binaries silently.
- Ancestors/anchors live in exec/ (gitignored, machine-local): see
  NOTES.local.md for what is validated and what is stale.
- Oracle-run recipe (spme_oracle hook in fission_MOI): copy the
  parameterization (e.g. SLy4.param) next to the executable; even nwn/nwp +
  allowtransform=.true. for broken-symmetry builds; arm with N_inertia>=5 in
  &IO/, an &inertia/ namelist (first four moments hardcoded Q20/Q22/Q30/Q32)
  and spme_oracle=.true. Production-like NLO-T scenario: Mg24 HFB
  pairingscheme=1, omegaZ=0.3292333881 (cranking.sh style; pure HF inputs
  force diagsphamil on, which reshuffles the stored basis within blocks
  mid-run - judge oracle numbers on production-like inputs only). The hook
  fires per calc_collective_inertia call - keep maxiter small in dev runs.
- fam_unit_tests.sh needs --parameterisation SLy4 under NLO fam builds - the
  t0t3 default stops silently without running anything (former F-6, fixed
  in b10916c8).
