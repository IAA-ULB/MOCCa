# The SPECTRUM mode: frozen-potential single-particle spectra

Beside the default `MEANFIELD` scheme, MOCCa offers a *spectrum* mode: a run that converges the mean-field solution first, then solves for the single-particle spectrum of the *frozen* mean-field Hamiltonian up to a requested excitation energy above the Fermi level. The result is a wavefunction (`.wf`) file containing a clean, converged set of single-particle states — the natural starting point for linear-response (FAM) calculations, blocking studies, or any application that consumes individual spwf's rather than the self-consistent density alone.

The mode is selected with `scfscheme='SPECTRUM'` in the `&scfiteration/` namelist. It works for Hartree-Fock, BCS and HFB calculations alike. MOCCa is a two-basis method: the spectrum scheme solves for eigenstates of the frozen *single-particle* hamiltonian $h$ only — never of the full HFB hamiltonian. For a pairing calculation the mode relies on one premise: the mean-field run's spwf set must represent all states inside the pairing window, so that every state the spectrum solve adds beyond it is unoccupied and carries no pairing content. The mode certifies this premise (see the pairing section below).

## Pairing calculations (BCS and HFB)

The two-step workflow is unchanged: converge a standard `MEANFIELD` calculation with `Type='BCS'` or `Type='HFB'`, then rerun with `scfscheme='SPECTRUM'`, reading the wavefunction file through `inputfilename`. The sizing, the fixed-block LOBPCG solve, the final Rayleigh-Ritz pass and the trim all act on the frozen $h$ and are pairing-agnostic; the pairing-specific steps are:

- **Window check.** Before the sizing, the run verifies that `spectrum_ecut` exceeds the pairing window (`cutneutron`/`cutproton` of the parameterization) by at least ten cutoff diffusenesses `pairingmu`: states between the window edge and the cutoff carry exponentially small but nonzero occupations $v^2$, and the trim may only drop states with $v^2 \lesssim 10^{-4}$. A window that does not clear this margin aborts the run before any spectrum is computed — raise `spectrum_ecut`.
- **Pairing rebuild.** The trimmed output file must pair the written Ritz states with a consistent Bogoliubov transformation, so after the trim the pairing of the frozen solution is rebuilt in the output basis: the gap matrix elements are recomputed from the frozen pairing field, and the direct pairing solve reproduces the occupations of the converged mean-field run. This is why pairing spectrum runs need `store_derivatives` at its default `.true.` (the gap routines apply the pairing field with per-spwf derivative arrays and no on-the-fly path).
- **Energy diagnostic.** As for HF, the total energy printed at the end is a diagnostic of the frozen-potential spectrum. When the premise holds — the mean-field run represented every state the trim keeps — the diagnostic reproduces the mean-field energy: for a well-bound nucleus the trimmed energy matches the mean-field energy to well below a keV (measured: tens of µeV for BCS, ~0.1 keV for HFB on $^{48}$Cr with `spectrum_ecut=12`). A visibly collapsed pairing content ($v^2=0$, energy near the unpaired value) means the premise failed or the cutoff sits inside the pairing window.

Use `pairingscheme=0` in the spectrum stage: the rebuild is a direct solve from the frozen single-particle diagonal and gap matrix; a gradient pairing step would evolve the pairing away from the frozen solution.

## Relevant input flags

All spectrum-specific keywords live in namelists you already know:

Keyword | Namelist | Meaning
--------|----------|--------
`scfscheme` | `&scfiteration/` | Set to `'SPECTRUM'` to activate the mode (default `'MEANFIELD'`).
`qp_pair_energy_cut` | `&scfiteration/` | Pair energy cut in MeV, shared with the FAM response. In SPECTRUM mode: states are solved up to $E_F + $ `qp_pair_energy_cut`, per isospin, and it sizes the single-particle space. Not set (or non-positive): no sizing.
`spectrum_batch` | `&scfiteration/` | Overallocation in spwf's per symmetry block, added on top of the count (default 5). These *tail* states above the cutoff make the straddle check meaningful, see below.
`locking_treshold` | `&evolution/` | The residual criterion of the LOBPCG solve: every kept state must reach a residual norm $\|h x - \theta x\|$ below $\sqrt{\mathtt{locking\_treshold}}$; the solve *ends* when they do. In SPECTRUM mode, leaving it unset selects the default $10^{-6}$ (kept dispersions at $10^{-6}$); a negative value retains its MEANFIELD meaning "no locking".
`lobpcg_lock_fraction` | `&evolution/` | Fraction of a state's criterion at which it locks as a deflation constraint, default $10^{-2}$. Must lie strictly between 0 and 1; see the error-control section before touching it.
`maxiter` | `&evolution/` | In SPECTRUM mode this is also the *iteration ceiling of each LOBPCG block solve*, not only of the mean-field iterations. When absent, the solver falls back on an internal guarantee of $\max(200, 2n)$ iterations for a block of $n$ states.
`store_derivatives` | `&nucleus/` | For HF: setting it to `.false.` is safe and saves memory, since the spectrum solve applies the Hamiltonian directly on the mesh. For BCS/HFB it must stay `.true.`: the pairing rebuild recomputes gap matrix elements with per-spwf derivative arrays.

A spectrum run is a *two-step* affair. First run a standard `MEANFIELD` calculation to convergence and write its wavefunction file. Then rerun with `scfscheme='SPECTRUM'`, reading that file through `inputfilename` in the `&IO/` namelist — see the integration tests `testing/integration/spectrum_ca40.sh` and `spectrum_pb208.sh` for complete working examples.

## What the run does

One pass through the (otherwise single-iteration) loop consists of:

1. **Sizing.** At the first iteration, the code counts — per symmetry block and isospin — the eigenvalues of the *frozen mesh Hamiltonian* below $E_F + $ `qp_pair_energy_cut`, by a stochastic Chebyshev estimator. The single-particle set is extended to that count plus `spectrum_batch` states per block. There is no growth ladder: the set is fixed from here on.
2. **Block LOBPCG solves.** Each symmetry block's states are solved by a fixed-block LOBPCG iteration with a kinetic preconditioner, either to convergence or not at all: the run *errors out* rather than silently writing an incomplete spectrum.
3. **Reclassification.** The strict/loose split of the states (see below) is predicted from the input file's energies. A state predicted above the cutoff may converge below it (and vice versa), so the classification is redone from the converged Ritz values and the block re-solved (warm-started) until the classification is stable.
4. **Final Rayleigh-Ritz.** A joint RR pass over the whole single-particle space overwrites the energies and rotates the spwf's, so the output file contains eigenvalues that belong to the vectors written next to them.
5. **Straddle check and trim.** The code verifies that the highest *solved* state per isospin lies above $E_F + $ `qp_pair_energy_cut` — the fixed set spans the window, so trimming cannot silently drop requested states. Finally the set is cut back to the states below the cutoff and written.

!!! Warning
    The spectrum is computed for the frozen mean-field potential of the converged `MEANFIELD` run. It is *not* a self-consistent iteration: the potentials are never updated during the solve, and the total energy printed at the end is a diagnostic of the frozen-potential spectrum, not a new variational minimum.

## Error control

The accuracy of the final spectrum is governed by a small chain of thresholds, and it pays to understand which one sets the number you see in the output.

The `locking_treshold` (a squared-residual criterion, consistent with its `MEANFIELD` meaning) translates into a per-state residual criterion of $\sqrt{\mathtt{locking\_treshold}}$ for every state *below* the cutoff — the states that survive the trim. States of the overallocated tail above the cutoff are held to a loose 1 MeV criterion instead; they exist so that the spectrum has room to straddle the cutoff, and their quality is certified by the straddle check rather than by the solve.

Within the solve, a state stops iterating once its residual reaches a factor `lobpcg_lock_fraction` (input, default $10^{-2}$) *below* its criterion, at which point it is locked and serves as a deflation constraint for the remaining states. Because the deflated iteration is blind to the constraint components, the full residual of any converged state floors at the constraints' own error; locking constraints a factor below the criterion keeps that floor from blocking the states still iterating. The solve terminates as soon as *every* state's residual is below its own criterion — the criteria are the exit condition, not a flag checked after the fact.

Consequently the printed *max dispersion of the kept states* sits at the criterion itself,

$$
\max_{\text{kept}} \|h x - \theta x\|^2 \;\lesssim\; \texttt{locking\_treshold},
$$

i.e. $10^{-6}$ for the default. Two caveats:

!!! Note "The reported dispersion is honest"
    The value printed per state is the state's *full* residual norm, including the constraint-error component — it is not flattered by the deflation. Since the solve exits when the criteria are met, the kept dispersions cluster just under $\mathtt{locking\_treshold}$; a solve that grinds near the iteration ceiling indicates a slowly-converging state, visible in the per-iteration diagnostic lines of the log.

!!! Note "Choosing the threshold"
    The default `locking_treshold=1e-6` puts the kept dispersions at $10^{-6}$: trimmed-spectrum total energies reproduce the converged mean-field energy to a few $10^{-5}$ MeV at Ca40 and Pb208 scales. Loosening to `1e-4` buys a little speed for two orders of magnitude in reported dispersion with no measurable energy gain — the measured solve time difference is ~20%. Remember that `maxiter` caps every block solve: a stricter criterion needs headroom, and a solve killed at the ceiling is a hard error, not a warning.

!!! Warning "Do not raise `lobpcg_lock_fraction` towards 1"
    The fraction buys speed: the larger it is, the earlier states lock and the fewer iterations the solve needs. But the locked states' error is *frozen into the deflation*: their constraint-direction components are removed from the search space of the states still iterating, so a loosely-converged constraint is a mixture of nearby true eigenvectors that the remaining states can never separate again. The fraction must stay comfortably below 1 — with the default $10^{-2}$ the reported dispersions already sit at the constraint floor, so raising it trades reported accuracy for deflation error one-for-one. If you raise it, check the trimmed-spectrum energy against the `MEANFIELD` run's.
