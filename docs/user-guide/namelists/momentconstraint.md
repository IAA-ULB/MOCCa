# The MomentConstraint namelist

Each `&MomentConstraint` block defines one constraint on a multipole
moment. Blocks are chained by setting `MoreConstraints=.true.` in every
block but the last one. The moments themselves are the electric (mass)
multipole moments Q_lm; special moments with negative `l` are the squared
radius (l = -2), the fourth radial moment (l = -4) and the neck operator
(l = -6).

The constraint target can be given in two equivalent ways:

* `Constraint`: the target value of Q_lm itself, in fm**l.
* `Beta_lm`: the target of the dimensionless deformation

  ```
  Beta_lm = 4 * pi / (3 * R0**l * A) * <Q_lm>
  ```

  with A the total particle number and R0 the reference radius of
  [MomentParam](momentparam.md) (default 1.2 * A**(1/3)). `Beta_lm` is
  converted to a Q_lm target with exactly the same factor that is used
  for the beta_lm values printed in the output, so input and output use
  the same convention. Exactly one of `Constraint` and `Beta_lm` may be
  given; if neither is given the target defaults to zero. For
  `isoswitch` = 1 or 2 the beta of the neutrons or protons respectively
  is constrained, for `isoswitch` = 0 the total (neutrons + protons).

| Parameter        | Type      | Default     | Explanation |
|------------------|-----------|-------------|-------------|
| `l`, `m`         | integer   | 0           | Multipole quantum numbers of the moment to constrain. |
| `Impart`         | logical   | .false.     | If .true., constrain the imaginary part of Q_lm. |
| `Constraint`     | real*8    | 0.0         | Target value of Q_lm in fm**l. Alternative to `Beta_lm`. |
| `Beta_lm`        | real*8    | (unset)     | Target dimensionless deformation. Alternative to `Constraint`; see above. |
| `ConstraintType` | integer   | 2           | 0 = unconstrained, 1 = augmented Lagrangian, 2 = projection on the feasible set. |
| `Intensity`      | real*8    | 0.0         | Intensity of the augmented Lagrangian. 0 selects an automatic heuristic based on the moment of the previous iteration. |
| `isoswitch`      | integer   | 0           | 0 = constrain the total (neutrons + protons), 1 = neutrons only, 2 = protons only. |
| `iq1`, `iq2`     | real*8    | (unset)     | Legacy (EV8-style) quadrupole input for the Q20/Q22 constraints; takes precedence over `Constraint`/`Beta_lm` for those moments. Both must be given together. |
| `Iteration`      | integer   | -1          | If >= 0, the constraint is temporary and is switched off after this iteration. |
| `multfromfile`   | logical   | .false.     | If .true., read the Lagrange multiplier from the wavefunction file on restart. |
| `continue`       | logical   | .false.     | If .true., continue the constraint values from the wavefunction file on restart. |
| `scalefactor`    | real*8    | 1.0         | Scaling of the projection on the feasible set in the evolution. |
| `intensityfactor`| real*8    | 1.0         | Scaling of the automatic intensity heuristic. |
| `MoreConstraints`| logical   | .false.     | Set .true. to read a further constraint block. |

Constraints on the center-of-mass moments (l = 1) and on the orientation
moments Re/Im Q21 and Im Q22 are set automatically; constraining them in
input is not necessary.
