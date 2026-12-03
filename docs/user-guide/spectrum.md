# The SPECTRUM mode: frozen-potential single-particle spectra

Beside the default `MEANFIELD` scheme, MOCCa offers a *spectrum* mode: a run that converges the mean-field solution first, then solves for the single-particle spectrum of the *frozen* mean-field Hamiltonian up to a requested excitation energy above the Fermi level. The result is a wavefunction (`.wf`) file containing a clean, converged set of single-particle states — the natural starting point for linear-response (FAM) calculations, blocking studies, or any application that consumes individual spwf's rather than the self-consistent density alone.

The mode is selected with `scfscheme='SPECTRUM'` in the `&scfiteration/` namelist. It is HF-only: it is not implemented for the BCS/HFB bookkeeping.

## Relevant input flags

All spectrum-specific keywords live in namelists you already know:

Keyword | Namelist | Meaning
--------|----------|--------
`scfscheme` | `&scfiteration/` | Set to `'SPECTRUM'` to activate the mode (default `'MEANFIELD'`).
`spectrum_ecut` | `&scfiteration/` | Excitation-energy window in MeV: states are solved up to $E_F + $ `spectrum_ecut`, per isospin. Positive values required in SPECTRUM mode; also sizes the single-particle space.
`spectrum_batch` | `&scfiteration/` | Overallocation in spwf's per symmetry block, added on top of the count (default 5). These *tail* states above the cutoff make the straddle check meaningful, see below.
`locking_treshold` | `&evolution/` | The residual criterion of the LOBPCG solve: every kept state must reach a residual norm $\|h x - \theta x\|$ below $\sqrt{\mathtt{locking\_treshold}}$. In SPECTRUM mode, leaving it unset selects the default $10^{-4}$ (kept dispersions at $10^{-8}$); a negative value retains its MEANFIELD meaning "no locking".
`lobpcg_lock_fraction` | `&evolution/` | Fraction of a state's criterion at which it locks as a deflation constraint, default $10^{-2}$. Must lie strictly between 0 and 1; see the error-control section before touching it.
`maxiter` | `&evolution/` | In SPECTRUM mode this is also the *iteration ceiling of each LOBPCG block solve*, not only of the mean-field iterations. When absent, the solver falls back on an internal guarantee of $\max(200, 2n)$ iterations for a block of $n$ states.
`store_derivatives` | `&nucleus/` | Setting it to `.false.` is safe and saves memory: the spectrum solve applies the Hamiltonian directly on the mesh and does not need the derivative arrays of the iterative scheme.

A spectrum run is a *two-step* affair. First run a standard `MEANFIELD` calculation to convergence and write its wavefunction file. Then rerun with `scfscheme='SPECTRUM'`, reading that file through `inputfilename` in the `&IO/` namelist — see the integration tests `testing/integration/spectrum_ca40.sh` and `spectrum_pb208.sh` for complete working examples.

## What the run does

One pass through the (otherwise single-iteration) loop consists of:

1. **Sizing.** At the first iteration, the code counts — per symmetry block and isospin — the eigenvalues of the *frozen mesh Hamiltonian* below $E_F + $ `spectrum_ecut`, by a stochastic Chebyshev estimator. The single-particle set is extended to that count plus `spectrum_batch` states per block. There is no growth ladder: the set is fixed from here on.
2. **Block LOBPCG solves.** Each symmetry block's states are solved by a fixed-block LOBPCG iteration with a kinetic preconditioner, either to convergence or not at all: the run *errors out* rather than silently writing an incomplete spectrum.
3. **Reclassification.** The strict/loose split of the states (see below) is predicted from the input file's energies. A state predicted above the cutoff may converge below it (and vice versa), so the classification is redone from the converged Ritz values and the block re-solved (warm-started) until the classification is stable.
4. **Final Rayleigh-Ritz.** A joint RR pass over the whole single-particle space overwrites the energies and rotates the spwf's, so the output file contains eigenvalues that belong to the vectors written next to them.
5. **Straddle check and trim.** The code verifies that the highest *solved* state per isospin lies above $E_F + $ `spectrum_ecut` — the fixed set spans the window, so trimming cannot silently drop requested states. Finally the set is cut back to the states below the cutoff and written.

!!! Warning
    The spectrum is computed for the frozen mean-field potential of the converged `MEANFIELD` run. It is *not* a self-consistent iteration: the potentials are never updated during the solve, and the total energy printed at the end is a diagnostic of the frozen-potential spectrum, not a new variational minimum.

## Error control

The accuracy of the final spectrum is governed by a small chain of thresholds, and it pays to understand which one sets the number you see in the output.

The `locking_treshold` (a squared-residual criterion, consistent with its `MEANFIELD` meaning) translates into a per-state residual criterion of $\sqrt{\mathtt{locking\_treshold}}$ for every state *below* the cutoff — the states that survive the trim. States of the overallocated tail above the cutoff are held to a loose 1 MeV criterion instead; they exist so that the spectrum has room to straddle the cutoff, and their quality is certified by the straddle check rather than by the solve.

Within the solve, a state stops iterating once its residual reaches a factor `lobpcg_lock_fraction` (input, default $10^{-2}$) *below* its criterion, at which point it is locked and serves as a deflation constraint for the remaining states. Because the deflated iteration is blind to the constraint components, the full residual of any converged state floors at the constraints' own error: pushing constraints to $\sqrt{\mathtt{locking\_treshold}}/$ `lobpcg_lock_fraction` guarantees this floor stays below every state's honest criterion.

Consequently the printed *max dispersion of the kept states* is expected to sit around

$$
\texttt{lobpcg\_lock\_fraction}^2 \times \texttt{locking\_treshold},
$$

i.e. $10^{-10}$ for the default-recommended `locking_treshold=1e-6`. Two caveats:

!!! Note "The reported dispersion is honest, but partly structural"
    The value printed per state is the state's *full* residual norm, including the constraint-error component — it is not flattered by the deflation. But since converged states sit at the floor, a max-disersion report at the structural value does not tell you how hard individual states worked; blocks that converged quickly and blocks that ground to the iteration ceiling print the same number. The solve census in the log (iterations per block solve) is the place to look for cost.

!!! Note "Choosing the threshold"
    The default `locking_treshold=1e-4` puts the kept dispersions at $10^{-8}$: trimmed-spectrum total energies reproduce the converged mean-field energy to a few $10^{-5}$ MeV at Ca40 and Pb208 scales, which practical work rarely needs to beat. Setting `locking_treshold=1e-6` (kept dispersions at $10^{-10}$) buys the same energies only through the deep refinement of the slow box-tail states — measurably more iterations for no measurable gain. Remember that `maxiter` caps every block solve: a stricter criterion needs headroom, and a solve killed at the ceiling is a hard error, not a warning.

!!! Warning "Do not raise `lobpcg_lock_fraction` towards 1"
    The fraction buys speed: the larger it is, the earlier states lock and the fewer iterations the solve needs. But the locked states' error is *frozen into the deflation*: their constraint-direction components are removed from the search space of the states still iterating, so a loosely-converged constraint is a mixture of nearby true eigenvectors that the remaining states can never separate again. The fraction must stay comfortably below 1 — with the default $10^{-2}$ the reported dispersions already sit at the constraint floor, so raising it trades reported accuracy for deflation error one-for-one. If you raise it, check the trimmed-spectrum energy against the `MEANFIELD` run's.
