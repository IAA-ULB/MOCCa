# Nucleon charge form factors and folding

MOCCa can fold the point-particle charge densities with finite-size charge
form factors of the nucleons. The folding affects the Coulomb potential, the
Coulomb exchange energy, and the charge part of the single-particle
potentials. This page describes the physics of the available form factors
and the folding machinery; the input keywords themselves are documented with
[the .param file](param.md).

## Selecting the form factors

A single string keyword in the `&skf` namelist of the `.param` file selects
the parameterisation:

```
nucleon_form_factor    'gaussian'        ! or 'galster', 'delta'
```

| value      | proton form factor             | neutron form factor            |
|------------|--------------------------------|--------------------------------|
| `gaussian` | user Gaussians (`protonsize`)  | user Gaussians (`neutronsize`) |
| `galster`  | dipole                         | Galster                        |
| `delta`    | delta peak (point proton)      | none                           |

The selection is case-insensitive, and `gaussian` with vanishing sizes (the
default) is equivalent to point particles: no folding is performed.

!!! Note "A dipole form factor for the neutron does not exist"
    The dipole form factor describes the proton only. The `galster`
    selection therefore pairs the dipole *proton* form factor with the
    Galster *neutron* form factor below; there is deliberately no selection
    that applies the dipole to both species.

## The analytic form factors

### Proton: the dipole form factor

The `galster` selection folds the proton charge with the dipole form factor,

$$
G_{Ep}(q^2) = \left(1 + \frac{q^2}{\Lambda}\right)^{-2},
\qquad \Lambda = m_D^2 = 0.71\ \text{GeV}^2,
$$

documented in C.F. Perdrisat, V. Punjabi and M. Vanderhaeghen, *Progress in
Particle and Nuclear Physics* **59**, 694-764 (2007). MOCCa never folds the
dipole kernel directly: the form factor is expanded in Gaussians and folded
through the exact interpolation route below, together with the Galster
neutron form factor it is paired with.

### Neutron: the Galster form factor

The neutron charge form factor of the `galster` selection is the
Friedrich-Walcher refit of the original Galster form,

$$
G_{En}(q^2) = \frac{a_G\,\tau}{1 + b_G\,\tau}\; G_{Ep}(q^2),
\qquad \tau = \frac{q^2}{4 m_n^2},
$$

with the fitted values $a_G = 1.73$ and $b_G = 4.59$ of J. Friedrich and Th.
Walcher, *The European Physical Journal A* **17**, 607-623 (2003). The
refit is chosen such that the form factor reproduces the experimental mean
square charge radius of the neutron, $\langle r_n^2\rangle = -0.115\
\text{fm}^2$ as measured by S. Kopecky et al., *Phys. Rev. C* **56**,
2229-2237 (1997); the current experimental value is $-0.116\ \text{fm}^2$
(Particle Data Group). MOCCa's own folding of this form factor gives
$\langle r_n^2\rangle = -0.1144\ \text{fm}^2$ at the working mesh spacing.

All physical parameters of the analytic form factors are hard-coded; there
are no user knobs for them.

## Folding machinery

Because the Coulomb solver works on a 3D mesh, each form factor is expanded
in a sum of Gaussians (Gauss-Laguerre quadrature for the analytic form
factors, tuned to machine accuracy internally) and the density is folded
one Cartesian axis at a time. Two routes exist:

| route   | keyword                           | status |
|---------|-----------------------------------|--------|
| exact   | `exact_coulomb_folding = .true.`  | default |
| legacy  | `exact_coulomb_folding = .false.` | deprecated, reproduction only |

The **exact** route replaces each Gaussian by an interpolation function
that is exact on the mesh; it is required by both analytic selections (see
the restrictions below) and by the dressed Coulomb exchange. The **legacy**
route folds with the Gaussians as-is; it is kept to reproduce older results
(warned as deprecated at run time) and is the only route available for
periodic boundary conditions, where the exact interpolation has no periodic
kernel yet.

!!! Warning "Restrictions on the selections"
    - `galster` requires the exact route: the Gaussian expansion of the
      Galster form factor relies on large cancelling coefficients that the
      legacy route loses, dispersing the calculation.
    - `delta` requires the exact route and finite nuclei: the zero-range
      Gaussian of the proton cannot be folded by the legacy route, and the
      exact interpolation is not implemented for periodic boundary
      conditions.
    - On periodic builds the folding always falls back to the legacy route
      (with a run-time note), which also rules out the analytic selections.

## Coulomb exchange with folded densities

The Slater approximation of the Coulomb exchange energy is defined for
positive densities only, while a folded charge density takes negative
values (the neutron form factor integrates to zero, and the folded proton
density undershoots). For this reason:

- with folding active, use `coultreatment = 2` (direct term only) unless
  the exchange dressing described here is active;
- the `galster` and `gaussian` selections support the **dressed Slater
  exchange**: the exchange is evaluated with local-density correction
  factors derived from the form-factor-dressed interaction, evaluated at
  the point densities (evaluating them on the folded density is not
  defined, since it takes negative values). This is
  the default for `coultreatment = 1` and requires the exact folding route.
- the `delta` selection reduces the dressing to its point-nucleon values
  while still exercising the full folding machinery.

## Reproduction-only options

Two combinations exist solely to reproduce published calculations:

- `hocomform = .true.` removes the harmonic-oscillator centre-of-mass
  variance from the folded Gaussian widths,
  $r \to \sqrt{r^2 - w^2}$ with $w^2 = 1/(0.5\,(\hbar\omega/\bar m)\,A)$
  and $\hbar\omega = 41\ \text{MeV}\, A^{-1/3}$. It requires the `gaussian`
  selection and the legacy folding route — the combination the BSkG1/2
  mass tables were produced with.
- the deprecated integer form of `nucleon_form_factor` (`= 0, 1, 2`) is no
  longer read; such `.param` files fail with a namelist error.

Any other combination of these options aborts the run with a message
pointing at the offending keyword.
