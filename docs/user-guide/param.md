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

The point-particle densities can be folded with the charge form factors of
the nucleons. The `nucleon_form_factor` keyword selects the
parameterisation (`'gaussian'`, `'galster'` or `'delta'`, case-insensitive),
and `protonsize`/`neutronsize` hold the widths of the `gaussian` form
factors:

```
nucleon_form_factor = 'gaussian'
protonsize = 0.0, 0.0
neutronsize = 0.0, 0.0
```

The form factors, the folding machinery, the restrictions of the analytic
selections, and the Coulomb exchange with folded densities are documented
on their own page: [Nucleon charge form factors](form-factors.md).
