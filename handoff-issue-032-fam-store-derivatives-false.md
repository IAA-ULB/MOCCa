# Handoff — item 032: `store_derivatives=.false.` in the FAM executable (v3, RESOLVED)

Repo: `/home/wouter/Codes/MOCCa`, branch `vibe/fam-store-derivatives-false`.
Org note: `/home/wouter/Nextcloud/org/mocca/spectrum/032_store_derivatives_false.org`.
Item 033 (constraints) is explicitly out of scope.

## Status: RESOLVED

Commit f4f3f681 implements the on-the-fly (OTF) spwf derivative treatment for
the full HF/NLO FAM chain. Final validation, all with clean (probe-free)
executables:

- NLO, O16 SLy4, 8^3 box dx=0.8, l=2 m=0 @ 25 MeV, smear=1:
  stored and OTF runs give the SAME total strength and bit-identical
  `S_free` (e.g. 6.744267E-01 / 0.62468634895854303 in the pre-test setup;
  the committed test `fam_store_derivatives.sh` uses t0t3/SLy4 boxes from
  fam_t0t3 and passes with bit-identical strengths).
- NLO-T build: A/B strengths and S_free identical (5.402233E-02 /
  0.10522244097514964 with the reconstructed O16 SLy4 input).
- `fam_linearity.sh` fails identically on master and with these changes in
  this sandbox (missing t0t3.param / LO.FUNC mismatch) - environmental,
  unrelated; CI only runs it with LO anyway.

## What the v2 handoff got wrong (do NOT chase)

The "~1% strength difference" and the "pre-existing corruption of HFdPsi
slot 1 inside calc_perturbed_potentials" were artifacts of the DIAGH
diagnostic block in `FAM_XY_to_dh` (fam.f90): it called

    apply_sphamil_prec(hfpsi(:,:,wv), HFdpsi(:,:,:,1), HFddpsi(:,:,:,1), ..., .true., Fc)

and `apply_sphamil_prec` with `onthefly=.true.` WRITES freshly derived
derivatives into its `dpsi`/`ddpsi` arguments (`intent(inout)`,
functional.f90). So the diagnostic itself clobbered the shared slot 1 in the
stored run, every FAM iteration, between the "after densit" and
"before calc_sphamil_me" probes - exactly the observed corruption window.
`calc_perturbed_potentials`, `combine_potentials` and the Coulomb response
were innocent; there is NO pre-existing bug in the stored path.

Two traps cost time here; both now in `docs/map.md`:
- `apply_sphamil_prec(onthefly=.true.)` writes into its dpsi/ddpsi arguments.
- The `work/` directory is destroyed by every test's `teardown_test_env`;
  sharing one `work/` between manual A/B runs and a test run loses files.
  Also: after rebuilding `exec/fam.<CONFIG>.exe`, remember that manual runs
  must use the freshly copied executable (a stale copy in `work/` silently
  runs old code).

## What changed (commit f4f3f681)

- `src_heph/heph_densities.py`: OTF twin expressions
  (`EXPRESSION_*_OTF`) with per-side derivative-array suffixes.
- `densities_sphamil.f90`: `calc_sphamil_me_sym/_antisym` onthefly branch
  (outer wave_j -> DendPsiJ slot 1, inner wave_i -> DendPsiI).
- `densities_perturbed.f90` / `densities_offdiag.f90`: onthefly branches of
  the symmetric/antisymmetric offdiag ph densities.
- `evolution.f90`: dispersions use the one-slot scratch when OTF.
- `fam.f90`: `calc_sphamil_me` called with `onthefly = .not.
  store_derivatives`; `calc_delta_me` keeps `.false.` (NLO-only OK).
- `fam_run.f90`: stops when (Q)FAM with pairing is combined with
  `store_derivatives = .false.` (HFB offdiag pairing densities and
  N2/N3LO delta_me are NOT treated).
- `testing/integration/fam_store_derivatives.sh`: new A/B test, wired into
  CI batch 2 (LO/t0t3 and NLO/SLy4).
- `docs/map.md`: contracts for the one-slot scratch and the
  `apply_sphamil_prec` inout trap.

## Open / follow-up

- Item 033: combining `store_derivatives=.false.` with constraints.
- OTF path for HFB pairing densities and N2/N3LO delta_me (currently
  guarded by the run_FAM stp for pairing; delta_me limitation holds for
  any OTF call beyond NLO).
- Branch not yet merged; CI on the push will exercise the new test.
