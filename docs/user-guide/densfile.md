# Density (`.dens.hdf5`) files

Density files are standalone HDF5 files containing the local **particle-hole**
one-body densities of a converged (or any) mean-field state. They serve two
purposes:

- **Warm start**: a calculation started with `InputFilename` pointing to a
  density file reads the densities and builds the mean-field potentials from
  them, in the same way as a calculation started from a potential (`.pot`)
  file. This is useful to chain calculations along a constrained PES, or to
  restart from densities of a run whose wavefunction file is unavailable.
- **Post-processing**: the densities are written in machine precision with
  mesh metadata, for use by external tools.

## Writing a density file

Set the logical keyword `writedensfile = .true.` in the `&IO` namelist. At
the end of the calculation the densities are written to
`<OutputFilename>.dens.hdf5` (the extension of `OutputFilename`, if any, is
replaced by `.dens.hdf5`).

## Starting from a density file

Set `InputFilename = '<name>.dens.hdf5'` (or `<name>.dens`). The calculation
starts from the Nilsson wavefunctions as usual, but the particle-hole
densities of the seed are overwritten by the ones on file, their derived
components (gradients, laplacians, isospin representation) are recomputed
from the read values, and the mean-field potentials are built from them
before the first iteration. The energy of the read densities, evaluated
from the densities alone, is printed at startup
(`Energy of the read densities (density-only evaluation)`). The mesh
(`&mesh`) and the spwf counts (`&wfs`) must be provided in the input file,
as for a calculation started from scratch.

The file's mesh, mesh spacing, symmetry scenario, proton/neutron numbers and
functional/parameterization must match the requesting calculation; otherwise
the code stops with an error. Density files cannot be symmetry-transformed:
the `SYM_CODE` on file must equal that of the running executable.

> **The pairing field is not covered (yet)**
>
> **Density files do not contain the pairing densities (the anomalous
> density $\tilde{\kappa}$), and a calculation started from a density file
> does not read any pairing information: the pairing field and the gaps are
> re-determined by the run itself, exactly as in a calculation started from
> scratch or from a `.pot` file.** The code prints a notice to this effect
> when it reads a density file. Likewise the divergence of the current,
> $\nabla\cdot\mathbf{J}$, is a wavefunction-level quantity and is not read
> from the file. Starting a paired (HFB/BCS) calculation from a density
> file therefore warm starts the particle-hole sector only; the converged
> solution is unaffected, but the pairing field converges from its guessed
> starting point.

## File contents

The file is serial HDF5 with this layout:

```
/                          attributes (see below)
/fields/densities/         one dataset per particle-hole density,
                           flattened 1D arrays in Fortran (column-major)
                           order over the stored (symmetry-reduced) mesh
```

The root-group attributes are:

| attribute          | type    | meaning                                        |
|--------------------|---------|------------------------------------------------|
| `densfile_version` | integer | format version (currently 1)                   |
| `description`      | char    | summary of the file contents                   |
| `nx`, `ny`, `nz`   | integer | mesh points of the stored wedge                |
| `dx`, `dy`, `dz`   | double  | mesh spacings [fm]                             |
| `neutrons`, `protons` | double | particle numbers of the state                |
| `func_name`        | char    | functional (config) the densities belong to    |
| `name_param`       | char    | parameterization the densities belong to       |
| `SYM_CODE`         | char    | symmetry scenario of the stored wedge          |

The density datasets are written "as stored", i.e. on the symmetry wedge of
the calculation that wrote them, in the same convention as the integration
measure `dv = dx*dy*dz*2**$NUMSYM` used everywhere in MOCCa. Densities from
files with different symmetry scenarios cannot be combined.

The set of density datasets is determined by the functional (config): it
contains every stored particle-hole density the EDF needs (e.g. for the NLO
config: `D_I_I`, `D_Nm_Nm`, `C_I_NS`), **but never the pairing densities**.
