# Density, potentials and snapshot (`.hdf5`) files

MOCCa writes three kinds of standalone HDF5 files carrying the mean-field
state, on top of the full wavefunction restart (`.hdf5`) file:

| file                    | keyword (`&IO`)        | contents                                                       |
|-------------------------|------------------------|----------------------------------------------------------------|
| `<ofn>.dens.hdf5`       | `writedensfile=.true.` | particle-hole densities                                         |
| `<ofn>.pot.hdf5`        | `writepotfile=.true.`  | all potentials                                                  |
| `<ofn>.snapshot.hdf5`   | `writesnapshotfile=.true.` | densities + potentials + constraint fields + multipoles + energies |

Here `<ofn>` is `OutputFilename` with its extension (if any) replaced. All
three are written at the end of a converged run, in machine precision, for
post-processing and for the reduced-basis emulation of the PES.

## Common metadata

All MOCCa HDF5 files — the three standalone files above **and** the full
wavefunction restart file — share one metadata convention, written by
`write_hdf5_file_metadata` as attributes on the root group:

| attribute          | type    | meaning                                             |
|--------------------|---------|-----------------------------------------------------|
| `file_type`        | char    | `wavefunction` \| `density` \| `potentials` \| `snapshot` |
| `format_version`   | integer | version of this metadata convention (currently 1)   |
| `nx`, `ny`, `nz`   | integer | mesh points of the stored (symmetry-reduced) wedge  |
| `dx`, `dy`, `dz`   | double  | mesh spacings [fm]                                  |
| `neutrons`, `protons` | double | particle numbers of the state                     |
| `func_name`        | char    | functional (config) the data belong to              |
| `name_param`       | char    | parameterization the data belong to                 |
| `SYM_CODE`         | char    | symmetry scenario of the stored wedge               |

The files are **nested**: the density file's datasets are a subset of the
snapshot file's, which are a subset of the full wavefunction restart
file's, all under the same group names:

```
/fields/densities/    one flat 1D dataset per stored density
/fields/potentials/   one flat 1D dataset per potential
/fields/              + Constraint_I_I (snapshot and full file)
/multipoles/          moment values, constraints, deviations, multipliers
```

So any of the smaller files can be extracted from the full restart file by
copying the corresponding groups (plus the common attributes), and a
calculation can be warm-started from the densities of any of them
(`InputFilename = <file>`; a `potentials` file is rejected — it carries no
densities).

The full restart file additionally carries the energies of the state as
root attributes: `variational_energy` and `routhian` (also written by the
snapshot file).

## Datasets

The density and potential datasets are written "as stored", i.e. on the
symmetry wedge of the calculation that wrote them, flattened in Fortran
(column-major) order, in the same convention as the integration measure
`dv = dx*dy*dz*2**$NUMSYM` used everywhere in MOCCa. The set of datasets is
determined by the functional (config): e.g. for the NLO config the density
file contains `D_I_I`, `D_Nm_Nm`, `C_I_NS`. The potentials include the
constraint (and, when present, cranking) contributions of the run; the
snapshot file's `Constraint_I_I` dataset holds the multipole-constraint
Lagrange fields, from which the bare EDF fields can be reconstructed.

> **The pairing field is not covered (yet)**
>
> **Density and snapshot files do not contain the pairing densities (the
> anomalous density $\tilde{\kappa}$), and a calculation started from one
> of these files does not read any pairing information: the pairing field
> and the gaps are re-determined by the run itself, exactly as in a
> calculation started from scratch or from a `.pot` file.** The code
> prints a notice to this effect when it reads a density file. Likewise
> the divergence of the current, $\nabla\cdot\mathbf{J}$, is a
> wavefunction-level quantity and is not read from the file. The pairing
> *fields* (part of the potentials) do ride along in the
> potentials/snapshot files as auxiliary data. Starting a paired (HFB/BCS)
> calculation from a density or snapshot file therefore warm starts the
> particle-hole sector only; the converged solution is unaffected, but the
> pairing field converges from its guessed starting point.

## Warm start from densities

Set `InputFilename = '<name>.dens.hdf5'` (or `<name>.dens`,
`<name>.snapshot.hdf5`). The calculation starts from the Nilsson
wavefunctions as usual, but the particle-hole densities of the seed are
overwritten by the ones on file, their derived components (gradients,
laplacians, isospin representation) are recomputed from the read values,
and the mean-field potentials are built from them before the first
iteration. The energy of the read densities, evaluated from the densities
alone, is printed at startup
(`Energy of the read densities (density-only evaluation)`). The mesh
(`&mesh`) and the spwf counts (`&wfs`) must be provided in the input file,
as for a calculation started from scratch.

The file's mesh, mesh spacing, symmetry scenario, proton/neutron numbers
and functional/parameterization must match the requesting calculation;
otherwise the code stops with an error. Densities are never
symmetry-transformed: the `SYM_CODE` on file must equal that of the
running executable.

Densities and potentials are shared across MPI ranks (only the spwfs are
distributed), so the files are written by rank 0 and are valid in MPI runs.

## Standalone evaluation mode

Set `EvaluateOnly = .true.` in the `&IO` namelist to run MOCCa as a
*density oracle*: the code sets up the mean-field state exactly as for a
density warm start (including the density-only energy printout and the
restoration of the constraint Lagrange fields from a snapshot or full
restart file), prints the full state (energies, Routhian, multipole
moments) for the read densities, and **stops before any SCF iteration**.
No output files are written.

This is the ground-truth oracle for density-based emulation: given a
density (a superposition of snapshot densities, say) written as a
`.dens.hdf5` file, the printed
`Energy of the read densities (density-only evaluation)` is the exact
variational energy functional evaluated on that density, and the printed
moments are its multipole moments. When the input file carries constraint
Lagrange fields (a snapshot or full restart file), the
`Routhian of the read densities (density-only evaluation)` line prints
the Routhian including the `λ·Q` constraint terms of the calculation that
wrote the file.

> **Careful**: the files carry all *local* densities, including the pairing
> density $\tilde{\kappa}$ (`DP_I_I`); a calculation started from one of
> these files therefore starts from the file's pairing densities as well.
> The pairing *state* (the gaps, the canonical basis) is still
> re-determined by the run itself, exactly as in a calculation started
> from scratch or from a `.pot` file; the code prints a notice to this
> effect when it reads a density file. The divergence of the current,
> $\nabla\cdot\mathbf{J}$, is a wavefunction-level quantity and is not
> read from the file. The pairing *fields* (part of the potentials) ride
> along in the potentials/snapshot files; the pairing energy evaluated
> from the read $\tilde{\kappa}$ is the bare pairing functional
> (pairing stabilisation, when activated in the parameterization, is
> recomputed with the local factor of the state being evaluated).

## Warm start from densities

Set `InputFilename = '<name>.dens.hdf5'` (or `<name>.dens`,
`<name>.snapshot.hdf5`). The calculation starts from the Nilsson
wavefunctions as usual, but the particle-hole densities of the seed are
overwritten by the ones on file, their derived components (gradients,
laplacians, isospin representation) are recomputed from the read values,
and the mean-field potentials are built from them before the first
iteration. The energy of the read densities, evaluated from the densities
alone, is printed at startup
(`Energy of the read densities (density-only evaluation)`). The mesh
(`&mesh`) and the spwf counts (`&wfs`) must be provided in the input file,
as for a calculation started from scratch.

The file's mesh, mesh spacing, symmetry scenario, proton/neutron numbers
and functional/parameterization must match the requesting calculation;
otherwise the code stops with an error. Densities are never
symmetry-transformed: the `SYM_CODE` on file must equal that of the
running executable.

Densities and potentials are shared across MPI ranks (only the spwfs are
distributed), so the files are written by rank 0 and are valid in MPI runs.

## Standalone evaluation mode

Set `EvaluateOnly = .true.` in the `&IO` namelist to run MOCCa as a
*density oracle*: the code sets up the mean-field state exactly as for a
density warm start (including the density-only energy printout and the
restoration of the constraint Lagrange fields from a snapshot or full
restart file), prints the full state (energies, Routhian, multipole
moments) for the read densities, and **stops before any SCF iteration**.
No output files are written.

This is the ground-truth oracle for density-based emulation: given a
density (a superposition of snapshot densities, say) written as a
`.dens.hdf5` file, the printed
`Energy of the read densities (density-only evaluation)` is the exact
variational energy functional evaluated on that density, and the printed
moments are its multipole moments. When the input file carries constraint
Lagrange fields (a snapshot or full restart file), the
`Routhian of the read densities (density-only evaluation)` line prints
the Routhian including the `λ·Q` constraint terms of the calculation that
wrote the file.

> **Careful**: for paired calculations the evaluation is the variational
> energy of the *read* state $(\rho, \tilde{\kappa})$; the pairing state
> (gaps) of a follow-up SCF is still re-determined by the run (see
> above).
