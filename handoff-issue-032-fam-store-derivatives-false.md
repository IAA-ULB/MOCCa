# Handoff — item 032: `store_derivatives=.false.` in the FAM executable (v2)

Repo: `/home/wouter/Codes/MOCCa`, branch `vibe/fam-store-derivatives-false`
(committed so far: only the first handoff doc, e51c0e91; all code changes are
UNCOMMITTED working-tree changes). Org note:
`/home/wouter/Nextcloud/org/mocca/spectrum/032_store_derivatives_false.org`.
Item 033 (constraints) is explicitly out of scope.

## Goal

Run an NLO FAM calculation with `store_derivatives=.false.` giving the same
strength as `.true.`. Benchmarking/optimisation later.

## MAJOR NEW FINDING SINCE HANDOFF v1 (read this first)

The factor-2 bug from v1 is FIXED (double accumulation of
`Expression_offdiag_antisymmetric_otf` in `heph_densities.py` removed).
After that fix, a systematic A/B (O16 HF SLy4, 8^3 box dx=0.8, Q_20 @ 25 MeV)
still gave different converged strengths: true 6.811335E-01 vs false
6.744267E-01 (~1%), while the free response (`S_free` = 0.62468634895854303)
and all symmetric perturbed densities are bit-identical.

Extensive diagnostics (probe prints, all still in the working tree, tagged
`DIAGPROBE/DIAGDH/DIAGME/DIAGARR/DIAGRHO/DIAGW/DIAGDERIVE/DIAGROUND`) traced
the difference to **pre-existing corruption of the shared scratch slot 1 of
`HFdPsi`**:

- `HFdPsi/HFddPsi` are allocated with last dim 1 when
  `store_derivatives=.false.` (one-spwf scratch), full `nwt_local` otherwise.
- The probe sequence in the TRUE (stored) run:
  - `after deriveHF`: wave-1 FIRST derivatives fresh (0.0); second-derivative
    numbers are unreliable (see stale-slot note below).
  - `FAMXY start`, `before densit`, `after densit`: first derivatives 0.0.
  - `before calc_sphamil_me`: first derivatives CORRUPTED (8.63e-2, entry
    HFdpsi(mesh=(1,1,3)), mu=3 (z), comp=1, wave 1).
  - The corrupter is inside `calc_perturbed_potentials` (between the
    `densit_offdiag` call and step (6) of `FAM_XY_to_dh` in `fam.f90`).
- Probes were added inside `src_orig/functional_potentials.f90`
  `calc_perturbed_potentials` (pot-enter / after-skyme / after-coulomb) BUT
  THEY NEVER RAN: **the functional_* submodule regeneration trap** —
  per-file regeneration of functional_*.f90 submodules is a silent no-op;
  after editing them you must `touch src_orig/functional.f90` before
  `make`. The rebuild with the touch was interrupted.

**Interpretation (probable, not yet proven)**: something in the perturbed-
potential chain (likely the generated `$CALCPOTENTIALS_PERTURBED` expressions
in `functional_potentials.f90`/`functional_fields.f90`, or Coulomb linear
response) uses the module pointer `DenDPsi => HFdPsi` slot 1 as on-the-fly
derivative scratch and writes garbage there, corrupting wave 1's stored
derivatives. In the STORED reference run this corrupts wave 1's matrix
elements in `calc_sphamil_me` from the FIRST FAM iteration on — i.e. **the
reference (`store_derivatives=.true.`) FAM strengths are themselves computed
with corrupted wave-1 derivatives**. The OTF run computes wave 1's matrix
elements with fresh correct derivatives, hence the difference. If this
holds, the OTF result is the physically correct one and the discrepancy is a
PRE-EXISTING bug of the stored path, not of the new OTF implementation.

### Corollary for closing out

Decide/verify which side is correct (the OTF side almost certainly), then
either (a) fix the scratch clobbering in the perturbed-potential chain so
BOTH modes agree, or (b) document the pre-existing bug and accept the OTF
numbers as reference. To find the exact writer: run the probes in
`functional_potentials.f90` (already inserted) after
`touch src_orig/functional.f90 && make CONFIG=NLO fam`, which will localise
the corruption to `calc_perturbed_potentials_oneoff` (Skyme part) vs
`solve_coulomb_linear_response`. Then grep the generated
`build/NLO/src_fam/functional_*.f90` for writes through `DenDPsi`/`DendPsi`
or `dpsi(:,:,:,1)`-style scratch usage.

### Stale-slot note (explains weird diagnostic numbers)

`Derive_tot_3D` (`src_orig/derivatives.f90:746`) fills only the DIAGONAL
second-derivative slots 1 (xx), 4 (yy), 6 (zz) in this build; the
off-diagonal block is gated by `$N2ALL` and is COMMENTED OUT in the NLO
generated code (checked in `build/NLO/src_fam/derivatives.f90:811`). With
`intent(out)` gfortran does not zero them ⇒ any comparison involving
second-derivative slots 2/3/5 against fresh locals compares UNINITIALIZED
memory (the 7e307 / 5.9e-2 / 0.55 / 125.4 DIAGPROBE second numbers are this
artifact). The NLO sphamil/offdiag/density EXPRESSIONS never reference
`DenddPsi` at all (verified by grep of the generated files), so this staleness
is harmless for NLO physics. Do not chase the second-derivative "deviations".

Also: `DIAGH` (apply_sphamil_prec stored vs otf) is a NO-OP test — with
`onthefly=.true.` the routine recomputes derivatives and never reads the
passed arrays, so it trivially returns 0. Do not trust it as a check of the
stored arrays.

## Implementation state (all uncommitted, on top of e51c0e91)

- `src_heph/heph_densities.py`: `GenDensityExpression` gained
  `left_der_suffix`/`right_der_suffix` (append to derivative array names when
  that side's derorder>0); OTF twin expressions exported via dic keys
  `EXPRESSION_SPH_SYM_OTF`, `EXPRESSION_SPH_ANTISYM_OTF` (der waves '1','1';
  suffixes 'J','I'), `EXPRESSION_OFFDIAG_SYMMETRIC_OTF` and
  `EXPRESSION_OFFDIAG_ANTISYMMETRIC_OTF` (der waves '2','1'; suffixes 'J','I').
  NOTE THE SLOT CONVENTIONS DIFFER between the sphamil and offdiag variants —
  the templates match them.
- `src_orig/densities_sphamil.f90`: `calc_sphamil_me_sym/_antisym` have an
  `if(onthefly)` branch: outer loop wave_j → `DendPsiJ/DenddPsiJ` (slot 1),
  inner wave_i → `DendPsiI/DenddPsiI` (slot 1, separate arrays); separate OMP
  region (stored branch untouched, keeps COLLAPSE(2)). Verified exact against
  fresh full storage (DIAGME=0 in the false run).
- `src_orig/densities_perturbed.f90` (`densit_offdiag_ph_symmetric`) and
  `src_orig/densities_offdiag.f90` (`densit_offdiag_ph_antisymmetric`):
  `if(store_derivatives)` branches; OTF: outer wave_i → `DendPsiI(:,:,:,1)`,
  inner wave_j → `DendPsiJ(:,:,:,2)`. Symmetric part verified bit-exact
  (DIAGRHO/DIAGDEN dRs identical); antisymmetric verified exact after the
  double-accumulation fix.
- `src_orig/evolution.f90`: `calculate_spwf_dispersions` uses the one-slot
  scratch + `onthefly=.true.` when `.not. store_derivatives`.
- `src_orig/fam.f90`: `calc_sphamil_me` calls pass
  `onthefly = .not. store_derivatives`; `calc_delta_me` keeps `.false.`
  (NLO delta expressions have no derivative references — true for NLO only;
  QFAM/HFB out of scope).
- `src_orig/fam_run.f90`: probe calls (`probe_wave1`, defined at the end of
  module `fam` in `fam.f90`); `fam_run` imports it via `use fam`.
- `src_orig/functional_potentials.f90`: three probe blocks inserted in
  `calc_perturbed_potentials` (NOT YET COMPILED/RUN — needs the touch).
- `src_orig/wavefunctions.f90`: `deriveHF` contains a DIAGDERIVE probe block;
  `update_spwf_properties` contains a DIAGROUND probe block (revealed
  `perform_transfo=.false.` in FAM runs — that routine is innocent).

## Test setup

`testing/integration/work/`: `MOCCa.NLO.exe`, `fam.NLO.exe`, `SLy4.param`,
`mf.data` (O16 HF, output mf.wf, freezeiter), `fam_true.data`/`fam_false.data`
(differ in `store_derivatives` and famfile; Q_20, omega=25, smear=1, GMRES).
Run individually (`cd work && ./exe < input > out`); the sandbox command
guard intermittently blocks compound commands and executables — split calls
and let the user approve. `mf.wf` must be regenerated by the STORED-mode MF
run (`mf.data`) before the A/B.

## Known reference numbers (clean mf.wf, Q_20 @ 25 MeV, SLy4 NLO)

- `S_free` (bit-identical both modes): 0.62468634895854303
- converged `total strength`: stored 6.811335E-01 / OTF 6.744267E-01
  (differ due to the wave-1 corruption above — NOT an OTF implementation bug)

## Next steps, in order

1. `cd /home/wouter/Codes/MOCCa && touch src_orig/functional.f90 && make
   CONFIG=NLO fam` (picks up the functional_potentials probes).
2. Rerun `fam_true.data`; read the pot-enter/after-skyme/after-coulomb
   probes → localise the HFdPsi slot-1 writer.
3. Inspect the identified generated code; fix the scratch clobber (e.g. give
   the potential chain its own scratch instead of `DenDPsi` slot 1). Rerun
   A/B: expect bit-identical converged strengths.
4. Remove ALL diagnostic prints: fam.f90 (DIAGDH/DIAGME/DIAGRHO blocks +
   probe_wave1), fam_run.f90 (probe calls + `use fam, only: probe_wave1`),
   functional_potentials.f90 (3 blocks), wavefunctions.f90 (DIAGDERIVE in
   deriveHF, DIAGROUND in update_spwf_properties), densities_offdiag.f90 and
   densities_perturbed.f90 (DIAGW prints in both branches).
5. Final clean A/B (both strengths + S_free identical), then also run one
   more marked config (`NLO-T fam`) to cover `$TR` variants.
6. Follow-up work: integration test per `docs/user-guide/test-writing.md`
   (extend `store_derivatives.sh` or new `fam_store_derivatives.sh`), add to
   CI batch, `docs/map.md` contract updates (`onthefly` now implemented in
   calc_sphamil_me*), org-note 032 update, and consider stp() guards for
   QFAM/HFB with `store_derivatives=.false.` (HFB offdiag pairing densities
   and N2/N3LO delta_me are NOT treated).
7. Commit (subject ≤60 chars, imperative; body ≤5 lines, why only).

## Traps encountered (do not rediscover)

- `$MARKER`-like strings in template COMMENTS get substituted by Hephaestos —
  never write literal marker names in comments (bit twice).
- functional_* submodule edits are silently not regenerated unless
  `touch src_orig/functional.f90`.
- The sandbox command guard: run executables as short standalone bash calls;
  compound commands with heredocs/`&&` chains may be blocked or need user
  approval (timeouts auto-deny; wait for the user).
- `-ffpe-trap` unusable on this code (benign traps in `inilag` and Coulomb
  `pow` in healthy runs).
- Derive_tot leaves second-derivative off-diagonal slots unwritten in NLO
  builds ($N2ALL commented) — never compare full dd arrays against fresh
  locals.
