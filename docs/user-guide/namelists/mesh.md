# The mesh namelist

 This namelist contains the parameters determining the spatial mesh on
 which the single-particle wavefunctions and all densities are represented.

| Parameter | Type      | Default     | Explanation                                                        |
|-----------|-----------|-------------|--------------------------------------------------------------------|
| `nx`      | integer   | 30          | The number of mesh points in the x-direction                       |
| `ny`      | integer   | 30          | The number of mesh points in the y-direction                       |
| `nz`      | integer   | 30          | The number of mesh points in the z-direction                       |
| `dx`      | real*8    | 0.8         | The mesh spacing in the x-direction, in fm                         |
| `dy`      | real*8    | = `dx`      | The mesh spacing in the y-direction, in fm                         |
| `dz`      | real*8    | = `dx`      | The mesh spacing in the z-direction, in fm                         |



Some further remarks of general interest:

 1. The mesh spacings are independent in the three Cartesian directions. If
    `dy` and/or `dz` are not specified in the input file, they default to
    `dx`, i.e. a calculation that specifies only `dx` runs on a cubic mesh
    with equal spacing in every direction.

 2. The number of mesh points specified in MOCCa's input file always
    corresponds to the number of points that are actually represented in the
    computer's memory; conserved reflection symmetries halve the relevant
    extent of the mesh (see [breaking symmetries](../breaking-symmetries.md)).

 3. Note that not all features of the code are compatible with non-cubic
    meshes: spherical boundary conditions and the interpolation of input
    wavefunctions require `dx = dy = dz`.
