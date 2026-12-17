# Handoff — item 032: `store_derivatives=.false.` in the FAM executable

Repo: `/home/wouter/Codes/MOCCa`, branch `vibe/fam-store-derivatives-false`
(off `development` @ 2fe2f14e). Org note:
`/home/wouter/Nextcloud/org/mocca/spectrum/032_store_derivatives_false.org`
(item 033 = constraints combination, explicitly out of scope for this session).

## Goal / success criterion

Run an NLO FAM calculation with `store_derivatives=.false.` and get the same
strength as with `.true.`. Benchmarking/optimisation is a LATER session.
Constraints (item 033) are NOT to be handled.

## Diagnosis (complete — trust this)

In the NLO FAM path the stored `HFdPsi/HFddPsi` are consumed by exactly four
places:

1. `calc_sphamil_me_sym/_antisym` (`src_orig/densities_sphamil.f90`) — called
   from `fam.f90` `FAM_XY_to_dh` (~lines 726/734), `onthefly` dummy arg was
   "[NOT IMPLEMENTED YET]".
2. `densit_offdiag_ph_symmetric` — lives in `src_orig/densities_perturbed.f90`
   (easy to miss; NOT in densities_offdiag.f90). Uses module pointers
   `DenPsi/DendPsi/DenddPsi` (case-insensitive Fortran: `DenDPsi` == `DendPsi`)
   with `der_index_i/j` wave slots.
3. `densit_offdiag_ph_antisymmetric` (`src_orig/densities_offdiag.f90`), same
   pointer/slot scheme.
4. `calculate_spwf_dispersions` (`src_orig/evolution.f90` ~1560) — passes
   `hfdpsi(:,:,:,wave)` slices to `apply_sphamil_prec` with `onthefly=.false.`.

With `store_derivatives=.false.`, `allocate_memory_derivatives`
(`wavefunctions.f90:397`) allocates `HFdPsi/HFddPsi` with last dim 1 (a
one-spwf scratch) — the arrays ARE allocated, just tiny. The pre-existing
mean-field on-the-fly pattern is: `der_index = 1`, derive the current spwf
into slot 1 with `Derive_tot(psi(:,k), sx(k,wave), sy(k,wave), sz(k,wave),
dpsi(:,:,k), ddpsi(:,:,k))` before the mesh loop (see `densities_diag.f90`
~line 90 and `calc_sphamil` in `evolution.f90` ~1230).

Double-summation routines need TWO spwfs' derivatives simultaneously ⇒ two
private scratch arrays, which the generated expressions cannot reference ⇒
Hephaestos must emit on-the-fly (OTF) expression variants.

## What was implemented (all on the branch)

- `src_heph/heph_densities.py`:
  - `GenDensityExpression` gained `left_der_suffix=None, right_der_suffix=None`;
    when set and that side's operator has derorder>0, the derivative array name
    gets the suffix appended (`DendPsi` → `DendPsiJ` etc.). Undifferentiated
    `DenPsi` refs are untouched.
  - OTF twin expressions generated and exported via new dic keys:
    `EXPRESSION_SPH_SYM_OTF` (der waves '1','1'; suffixes 'J','I'),
    `EXPRESSION_SPH_ANTISYM_OTF` (same), `EXPRESSION_OFFDIAG_SYMMETRIC_OTF`
    (der waves '2','1'; suffixes 'J','I'), `EXPRESSION_OFFDIAG_ANTISYMMETRIC_OTF`
    (same as symmetric).
- `src_orig/densities_sphamil.f90`: `calc_sphamil_me_sym/_antisym` got an
  `if(onthefly)` branch: separate OMP region, outer loop wave_j derived into
  `DendPsiJ/DenddPsiJ` (slot 1), inner wave_i into `DendPsiI/DenddPsiI`
  (slot 1 — the sph OTF expressions use slot '1' for BOTH sides; the two
  sides are DIFFERENT arrays), then `$EXPRESSION_SPH_*_OTF`. Banners updated.
- `src_orig/densities_perturbed.f90` and `src_orig/densities_offdiag.f90`:
  `densit_offdiag_ph_symmetric/_antisymmetric` got `if(store_derivatives)`
  branches (stored branch = unchanged COLLAPSE(2) code; OTF branch: outer
  wave_i derived into `DendPsiI(:,:,:,1)`, inner wave_j into
  `DendPsiJ(:,:,:,2)` — note the OFFDIAG convention is I=slot 1, J=slot 2,
  matching the generator's '2','1' der waves).
- `src_orig/evolution.f90`: dispersions now use the one-slot scratch +
  `onthefly=.true.` when `.not. store_derivatives` (mirrors `calc_sphamil`).
- `src_orig/fam.f90`: both `calc_sphamil_me` call sites pass
  `onthefly = .not. store_derivatives`. `calc_delta_me` still gets `.false.`
  (its NLO expressions contain no derivative references — verified; true only
  for NLO, would need its own OTF treatment for N2/N3LO QFAM).

Both `make CONFIG=NLO fam` and `make mf` (default) compile cleanly.

## Current status — ONE KNOWN BUG LEFT

Test setup (files kept in `testing/integration/work/`):
`MOCCa.NLO.exe`, `fam.NLO.exe`, `SLy4.param`; `mf.data` (O16 HF, SLy4,
8^3 box dx=0.8, output mf.wf, freezeiter run) → `fam_true.data` /
`fam_false.data` (differ only in `store_derivatives` and famfile name;
Q_20 @ omega=25, smear=1, GMRES). Run from `testing/integration/work/`.
NOTE: the sandbox command guard may require user approval for running the
executables; run them as short separate `bash` calls (`cd ... && ./exe <
input > out`), not compound commands.

Diagnostic prints still in `src_orig/fam.f90` (TEMPORARY, remove before
commit): `DIAGRHO` after `densit_offdiag` in `FAM_XY_to_dh`, printing
`sum(|drho|)`, `sum(|dRs%D_I_I|)`, `sum(|dRa%D_I_S|)`, `sum(|dRa%C_I_N|)`,
`sum(|dRa%D_Nk_NkS|)`; plus a `DIAGH` block comparing `apply_sphamil_prec`
stored vs OTF (prints `DIAGH max|d(stored) - d(otf)|`, exact 0 in both
modes) and `DIAGW` weight prints inside the two offdiag templates
(`densities_offdiag.f90`, print after the `$TR` doubling, in BOTH branches).

Verified so far (clean mf.wf from the stored-derivative MF run):
- Unperturbed stage: identical (spwf tables, EWSR, energies).
- `DIAGH` = 0 in both modes: `apply_sphamil_prec` OTF is exact.
- Free response: `drho` and `dRs` bit-identical between the two FAM runs;
  `S_free` bit-identical (0.62468634895854303).
- **REMAINING BUG**: at the free-response iterate, `dRa` (antisymmetric
  perturbed densities) is EXACTLY 2x too large in the OTF run (all three
  components D_I_S, C_I_N, D_Nk_NkS; e.g. 0.3235 -> 0.6470; squared norms
  showed x4 earlier). Symmetric part is exact.

### Leading hypothesis for the x2 (NOT yet confirmed)

A factor-2 overcount in the OTF branch of `densit_offdiag_ph_antisymmetric`
in `densities_offdiag.f90`. The weight lines (incl. the `$TR
weight_asym = 2 * weight_asym`) appear once per branch in the generated code
(lines ~498 stored / ~634 OTF of build/NLO/src_fam/densities_offdiag.f90) and
the DIAGW weight sequences were identical up to the free response in the last
clean-ish comparison (partly polluted runs, re-verify). An earlier bug of the
same family was found and fixed: `Expression_offdiag_antisymmetric_otf` was
accumulated TWICE per density in `heph_densities.py` (each density block twice
in the marker expansion -> exactly the x2). That fix is applied but NOT yet
rebuilt/tested — the session was interrupted by an approval timeout right at
`make CONFIG=NLO fam` + rerun. FIRST ACTION: rebuild
(`make CONFIG=NLO fam`), rerun `fam_true.data`/`fam_false.data`, compare the
`DIAGRHO` lines — if dRa now matches, remove all DIAG prints, rerun, and
expect `total strength` to agree bit-for-bit (last known good reference:
`total strength` true = 6.811335E-01 with the clean mf.wf; `S_free`
0.62468634895854303).

### If the x2 persists after the double-accumulation fix

Check, in order:
1. Whether `$TR weight_asym = 2 * weight_asym` is somehow active twice in the
   OTF branch (count occurrences in the generated OTF region between
   `else` and `endif` of `densit_offdiag_ph_antisymmetric`).
2. Whether the OTF loop structure visits pairs twice (compare a
   per-(wave_i,wave_j) printout of `R%D_I_S` accumulation between branches).
3. Whether `densit_offdiag` calls `ph_antisymmetric` more than once per FAM
   loop in one mode vs the other (count `DIAGW 1 1` resets per run: expected
   equal; observed 16 vs 13 in polluted runs).

## Verification checklist for "done"

- `make CONFIG=NLO fam`, `make mf` build clean; also build one more marked
  config (e.g. `NLO-T fam` or `NLO-TP`) since templates carry `$TR` lines and
  generated expressions differ per build.
- A/B run (recipe above): identical `S_free` AND identical converged
  `total strength` (strengths printed twice per omega in the .out).
- Remove DIAG prints; final clean A/B.
- Then: integration test following `docs/user-guide/test-writing.md`
  conventions (suggest extending `testing/integration/store_derivatives.sh`
  or a new `fam_store_derivatives.sh`), add to the CI batch, update
  `docs/map.md` if a contract changed (the `onthefly` argument of
  `calc_sphamil_me*` is now implemented — banner promises in
  `densities_sphamil.f90`), and update the org note 032
  (`Remarks` + resolution) and possibly
  `docs/derivatives-restructure-plan.md`.
- Opened question for the user/session notes: `calc_delta_me` + QFAM
  (pairingtype=2) with `store_derivatives=.false.` still relies on the NLO
  delta expressions having no derivative references; HFB FAM (offdiag
  pairing densities use `DenDPsi` with slot 1 only, HFB branch of
  `densit_offdiag`) is NOT treated — decide whether to stp() on it.

## Environment notes

- `make.inc` was temporarily modified during debugging (OPTFLAGS
  `-O2 -g -fbacktrace -ffpe-trap=...`); it was restored to `OPTFLAGS = -O3`.
  Double-check `git diff make.inc` is empty (file is gitignored, but restore
  anyway). `-ffpe-trap` is NOT usable for this code: `inilag`
  (derivatives.f90 ~378, benign i==j division) and the Coulomb exchange `pow`
  trap identically in healthy runs.
- Scratchpad of this session: this file. Working files in
  `testing/integration/work/` (gitignored, transient).
- Hephaestos gotcha: `$MARKER`-looking strings in template COMMENTS get
  substituted (twice bitten: banner comments in densities_sphamil.f90 and
  densities_offdiag.f90 had to be reworded to avoid literal marker names).
- After generator changes, the Makefile regenerates automatically on rebuild;
  no touch needed (unlike functional_* submodule edits).
