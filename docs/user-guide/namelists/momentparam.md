# The MomentParam namelist

This namelist contains the general parameters of the multipole moments
module: how many moments are computed, how the constraint cutoff is
dressed, and how the dimensionless deformation parameters beta_lm are
defined.

| Parameter        | Type      | Default          | Explanation |
|------------------|-----------|------------------|-------------|
| `MaxMoment`      | integer   | 10 (nuclei), 2 (pasta) | Maximum multipole order `l` of the mass/electric moments. |
| `maxmoment_mag`  | integer   | 3 (nuclei), 0 (pasta)  | Maximum multipole order of the magnetic moments. |
| `maxmoment_divJ` | integer   | 4 (nuclei), 0 (pasta)  | Maximum multipole order of the moments of div J. |
|                  |           |                  | |
| `cutofftype`     | integer   | 0 (nuclei), 2 (pasta)  | Cutoff dressing of the constraint potentials: 0 = density-dependent cutoff (Rutz et al.), 1 = spherical cutoff, 2 = no cutoff. |
| `radd`           | real*8    | 4.0              | Cutoff radius in fm (types 0 and 1). |
| `acut`           | real*8    | 0.4              | Cutoff diffuseness in fm (types 0 and 1). |
| `cutfac`         | real*8    | 10.0             | The density threshold of the type-0 cutoff is max(density)/`cutfac`. |
|                  |           |                  | |
| `R0`             | real*8    | 0.0              | Reference radius in fm entering the dimensionless deformations beta_lm (see [momentconstraint.md](momentconstraint.md)). 0 (default) uses the liquid-drop estimate 1.2 * A**(1/3) with A the total particle number. Set `R0` > 0 to override it, e.g. with a cell radius in pasta calculations where the full-box A is meaningless. |
|                  |           |                  | |
| `follow_COM`     | logical   | .false.          | If .true., recenter the spherical harmonics on the center of mass at every iteration. |
| `ContinueAll`    | logical   | .false.          | If .true., take all constraint information from the wavefunction file on restart. |
| `neck_length`    | real*8    | 1.0              | Width in fm of the Gaussian neck operator (l = -6). |
| `MoreConstraints`| logical   | .false.          | Signals that constraint blocks follow; set in input, not intended as a user option. |

The default cutoff parameters are those of K. Rutz et al., Nucl. Phys. A590
(1995) 690.
