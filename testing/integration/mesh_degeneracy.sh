#!/usr/bin/env sh
#-------------------------------------------------------------------------------
# Check that the total energy of Ti48 is invariant under permutations of the
# mesh axes: a box of (10,12,14) points with dx=1.4 fm must give the same
# energy for all six permutations of (nx,ny,nz).
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                              Target                     Tolerance
#  --------                              ------                     ---------
#  - total energy                        identical for all six       1 keV
#                                          axis permutations
#
# The axis lengths differ (10,12,14), so this exercises the non-cubic code
# paths of the Lagrange mesh, the per-axis operators of the dense-algebra
# derivatives and the Coulomb solver on an anisotropic box, none of which
# are touched by the cubic-box tests.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash mesh_degeneracy.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the  suffix of the executable to be used
#            Example: "BXL" for "MOCCa.BXL.exe".
#
# Dependencies: none
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
#-------------------------------------------------------------------------------

#- - - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# Tolerance for the energy comparison (1 keV; the observed spread across
# permutations on the converged solutions is of order 1e-5 MeV, and bc only
# accepts plain decimal notation)
tol=0.001

#- - - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - -
# Run the six permutations of the (10,12,14) mesh

iperm=0
while read nx ny nz; do
  iperm=$((iperm+1))

  setup_test_env "mesh_degeneracy.perm$iperm" "$1" "SLy4"

  cat << EOF > mocca.data
&nucleus
neutrons=26, protons=22
/
&mesh
nx=$nx, ny=$ny, nz=$nz, dx=1.4
/
&func
name_param='SLy4'
/
&pairing
type='HFB'
/
&evolution
maxiter=1000
dt=0.0209, momentum=0.5746
/
&scfiteration
/
&wfs
nwn = 30, nwp = 30
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash'
/
&MomentParam
/
&Cranking
/
EOF

  echo "Running permutation $iperm: nx=$nx ny=$ny nz=$nz"
  ./$exe < mocca.data > $outfile
  # .... and immediately check if MOCCa reported back some error codes
  mocca_check_iperm=$?
  eval "mocca_check_$iperm=\$mocca_check_iperm"

  Eperm=$(get_total_energy_stdout $outfile)
  eval "E_$iperm=\$Eperm"
  echo "perm $iperm (nx=$nx,ny=$ny,nz=$nz) : E = $Eperm"

  teardown_test_env
done << 'EOF'
10 12 14
12 14 10
14 10 12
10 14 12
12 10 14
14 12 10
EOF

#- - - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - -
# Compare all five remaining energies against the first one

echo '------------------------------------------------'
echo ' Mesh degeneracy check '
echo '------------------------------------------------'
E1=$(eval echo "\$E_1")
fail=0
for iperm in 1 2 3 4 5 6; do
  check_i=$(eval echo "\$mocca_check_$iperm")
  if [ $check_i -ne 0 ]; then
    printf ' perm %d : MOCCa exit status %d \n' $iperm $check_i
    fail=1
  fi
done
for iperm in 2 3 4 5 6; do
  Ei=$(eval echo "\$E_$iperm")
  compare_floats $Ei $E1 $tol
  check=$?
  printf ' perm 1 vs perm %d  ->  %1d \n' $iperm $check
  if [ $check -ne 0 ]; then
    fail=1
  fi
done
echo '------------------------------------------------'
printf ' Success?                     ->  %1d \n' $fail
echo '------------------------------------------------'

# Return exit code 1 if any of the runs or comparisons failed
exit $fail
