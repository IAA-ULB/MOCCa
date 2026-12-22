#-------------------------------------------------------------------------------
# Perform a set of calculations on meshes with different mesh spacings in each
# of the three Cartesian directions to check the anisotropic generalization
# of the mesh.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                              Target                     Tolerance
#  --------                              ------                     ---------
#  - total energy (anisotropic mesh)     <equal under permutation     1 keV
#                                         of the Cartesian axes>
#  - total energy (dx only)               <equal to dx=dy=dz input>    1 keV
#  - quadrupole deformation \beta_20     0.0                          0.0001
#  - quadrupole deformation \beta_22     0.0                          0.0001
#
# The total energy of a nucleus cannot depend on which Cartesian direction
# happens to be called 'x', 'y' or 'z'. The first two runs therefore use
# anisotropic meshes that are the same box up to a cyclic permutation of the
# axes, and their converged energies have to agree. The second pair of runs
# checks that omitting dy and dz from the input yields exactly the cubic mesh
# dx = dy = dz. The quadrupole deformations of the anisotropic calculation
# check that a spherical nucleus stays spherical on a non-cubic mesh.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash anisotropic_mesh.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the  suffix of the executable to be used
#            Example: "BXL" for "MOCCa.BXL.exe".
#
# Dependencies: none
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : opened by the anisotropic-mesh PR
# Reference commit hash: n/a - self-consistent comparisons only
#-------------------------------------------------------------------------------

set -e
#- - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# Set up
setup_test_env "anisotropic_mesh" "$1" "SLy4"

# Create runtime data:
# a) an anisotropic mesh (dx,dy,dz) = (1.0,0.8,0.7) with (nx,ny,nz) = (10,12,14)
cat << EOF > mocca.a.data
&nucleus
neutrons=8, protons=8
energy_prec=1e-10
moment_prec=0.001
/
&mesh
nx=10, ny=12, nz=14, dx=1.0, dy=0.8, dz=0.7
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=1000
/
&scfiteration
/
&wfs
nwn = 25, nwp = 25
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash_a'
/
&MomentParam
/
&Cranking
/
EOF

# b) the same mesh, but with the axes cyclically permuted:
#    (nx,dx)=(14,0.7), (ny,dy)=(10,1.0), (nz,dz)=(12,0.8)
cat << EOF > mocca.b.data
&nucleus
neutrons=8, protons=8
energy_prec=1e-10
moment_prec=0.001
/
&mesh
nx=14, ny=10, nz=12, dx=0.7, dy=1.0, dz=0.8
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=1000
/
&scfiteration
/
&wfs
nwn = 25, nwp = 25
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash_b'
/
&MomentParam
/
&Cranking
/
EOF

# c) a cubic mesh specifying only dx
cat << EOF > mocca.c.data
&nucleus
neutrons=8, protons=8
energy_prec=1e-10
moment_prec=0.001
/
&mesh
nx=12, ny=12, nz=12, dx=0.8
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=1000
/
&scfiteration
/
&wfs
nwn = 25, nwp = 25
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash_c'
/
&MomentParam
/
&Cranking
/
EOF

# d) the same cubic mesh, but with dx, dy and dz all specified explicitly
cat << EOF > mocca.d.data
&nucleus
neutrons=8, protons=8
energy_prec=1e-10
moment_prec=0.001
/
&mesh
nx=12, ny=12, nz=12, dx=0.8, dy=0.8, dz=0.8
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=1000
/
&scfiteration
/
&wfs
nwn = 25, nwp = 25
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash_d'
/
&MomentParam
/
&Cranking
/
EOF

# Run all four calculations
./$exe < mocca.a.data > $outfile.a
mocca_check_a=$?
./$exe < mocca.b.data > $outfile.b
mocca_check_b=$?
./$exe < mocca.c.data > $outfile.c
mocca_check_c=$?
./$exe < mocca.d.data > $outfile.d
mocca_check_d=$?

#- - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - - -
# Starting the checking
# a) The two anisotropic calculations are the same physical problem up to a
#    permutation of the axes and must yield the same total energy.
Ea=$(get_total_energy_stdout $outfile.a)
Eb=$(get_total_energy_stdout $outfile.b)
compare_floats $Ea $Eb 0.001
check_permutation=$?
# b) Specifying only dx must give exactly the cubic mesh dx=dy=dz.
Ec=$(get_total_energy_stdout $outfile.c)
Ed=$(get_total_energy_stdout $outfile.d)
compare_floats $Ec $Ed 0.001
check_default=$?
# c) A spherical nucleus remains spherical on an anisotropic mesh.
B20=$(get_B20_stdout $outfile.a)
compare_floats $B20 0.0 0.0001
check_B20=$?
B22=$(get_B22_stdout $outfile.a)
compare_floats $B22 0.0 0.0001
check_B22=$?

# remove working directory and traces of these calculations
teardown_test_env

#- - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the checks failed
exit $(($mocca_check_a || $mocca_check_b || $mocca_check_c || $mocca_check_d \
        || $check_permutation || $check_default || $check_B20 || $check_B22 ))
