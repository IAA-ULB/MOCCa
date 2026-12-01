# The .param file

The `.param` file defines the energy density functional (EDF) and the
options that belong to it: the coupling constants, the Coulomb treatment,
and the nucleon charge form factors used when folding the densities and
Coulomb potentials.

The file is organised as Fortran namelists; the central one is `&skf`:

```
&skf
name      = 'SLy4'
func_file = 'NLO.func'
t0 = ...,  t1 = ..., (EDF coupling constants)
coultreatment = 1
nucleon_form_factor = 'gaussian'
protonsize = 0.0, 0.0
neutronsize = 0.0, 0.0
/
```

## Nucleon charge form factors

The point-particle densities can be folded with the charge form factors
of the nucleons. A single string keyword selects the parameterisation:

```
nucleon_form_factor    'gaussian'        ! or 'galster', 'dipole'
```

| value      | proton form factor             | neutron form factor            |
|------------|--------------------------------|--------------------------------|
| `gaussian` | user Gaussians (`protonsize`)  | user Gaussians (`neutronsize`) |
| `galster`  | dipole                          | Galster                        |
| `dipole`   | dipole                          | dipole                         |

- The selection is **case-insensitive**; values may be quoted or unquoted.
- Unknown values abort the run with the offending value and the
  parameterization name in the error message.
- Everything else — the accuracy of the Gaussian expansions, the kernel
  construction — is determined internally; there are no user knobs for it.
- `gaussian` is the default. With the default `protonsize = neutronsize =
  0, 0` no folding is performed (point particles).

### Sizes for the `gaussian` selection

`protonsize` and `neutronsize` each hold two widths, `(r_+, r_-)`; a
nonzero second width turns the form factor into the difference of two
Gaussians, `G(r_+) - G(r_-)` (the two-Gaussian neutron charge form
factor of Chandra et al., PRC 13, 1976, 245). Note the historical
conventions, kept for reproducibility of older results:

- `neutronsize` stores **squared** widths: the Gaussian widths are
  `sqrt(r_+^2)` and `sqrt(r_-^2)`.
- `protonsize` stores widths, rescaled internally by `sqrt(2/3)`.

### Deprecated keywords

- The **integer** form of the switch (`nucleon_form_factor = 0`, `1` or
  `2`) still reads, is remapped onto `gaussian` / `galster` / `fw` with a
  deprecation notice, and will be retired. There is no Gaussian
  expansion for the Friedrich-Walcher (`2` / `'fw'`) form factor: runs
  abort with a message.
- `exact_coulomb_folding = .false.` selects the legacy, non-exact
  `gauss_1D` folding route instead of the (default) exact interpolation;
  deprecated, kept to reproduce older results.
- `hocomform` is no longer supported; `hocomform = .true.` aborts the
  run, `.false.` is accepted silently for backwards compatibility.

### Coulomb exchange

The Slater approximation of the Coulomb exchange energy is implemented
for point-particle (unfolded) densities. A folded charge density takes
negative values, for which the Slater energy is undefined (NaN); use
`coultreatment = 2` (direct term only) when folding is active.
