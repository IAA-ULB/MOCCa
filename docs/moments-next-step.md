# Next step: moment_set for the moments registry

After the operator-layer split (mesh factory in `multipole_operators`,
single-particle matrix elements in `multipole_spme`), the next structural
step is to replace the linked lists of the `moments` module with an
array + lookup-table container.

## Proposal

One `moment_set` derived type per family (electric / magnetic / divJ):

- `items(:)` — allocatable array of the moments that exist, kept in the
  current canonical order (l, m, ImPart, then the l = -2/-4/-6 special
  moments appended), so printed output and restart files stay identical.
- `lut(l, m, impart)` — integer map from the quantum numbers to the index
  in `items`, 0 for symmetry-restricted (absent) moments.
- `find(l, m, impart)` — O(1) lookup replacing the recursive `FindMoment`
  and its start-moment fallback.

## Why

- The collection is static after `IniMoments`; nothing is inserted or
  removed at runtime, so the linked list's insertion advantage is unused.
- Access is dominated by key lookup and full iteration — an array + index
  fits directly.
- The list layout currently leaks into the logic: `CalculateTotalQl`
  accumulates by walking `Next` until `l` changes, and `CalcQuadrupoleAlt`
  searches relative to Q20. A LUT makes both explicit loops over `m`.
- The ~8 hand-rolled pointer traversals collapse into one array iteration.

## Scope note

Purely structural: no change to printed output, restart files or
numerics. Independent of the beta_lm input work landed on `development`.

## Later: runtime quantisation axis

`QuantisationAxis`/`SecondaryAxis` are still compilation parameters
(`$QUANT_AX`/`$SECOND_AX` substituted by Hephaestos into `moments.f90`).
Since the operator classification and moment list now derive everything
from the reflection characters of the harmonics
(`multipole_reflection_signs`), the axis only needs to be known at runtime:
move both to a `&MomentParam` namelist input, generate the mesh harmonics
with the runtime axis, and drop the compilation options and the Hephaestos
substitution. One build could then serve all quantisation axes.
