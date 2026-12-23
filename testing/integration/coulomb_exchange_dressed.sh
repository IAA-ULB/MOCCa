#!/usr/bin/env bash
#-------------------------------------------------------------------------------
# Smoke test for the dressed Slater Coulomb exchange: 
# the same O16 calculation as minimal.sh, but with the Gaussian folding of
# the charge densities (protonsize/neutronsize) and CoulTreatment = 1. The
# plain Slater exchange on a folded charge density takes negative values and
# produced a NaN energy from iteration 0; the dressed exchange must not.
#
#  Quantity                              Target                     Tolerance
#  --------                              ------                     ---------
#  Coulomb exchange energy in vacuum     NaN-check                  finite
#  Number of protons                     20                         0.0001
#  |E_fu - E_sp|                         0                          1e-3 MeV
#    (the dressed exchange residual of the spwf energy reconstruction
#     must close the functional/single-particle energy difference)
#
# Useage
# ------
#
#  bash coulomb_exchange_dressed.sh [EXESUFFIX]
#
# Dependencies: gfortran, python3, a valid configs/$CONFIG.py
#-------------------------------------------------------------------------------
# Owner                 : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: commit c1da513b
#-------------------------------------------------------------------------------
refZ=20.0     # number of protons in Ca40

set -e

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# Set up
setup_test_env "coulomb_exchange_dressed" "$1" "SLy4exch"

# Create runtime data
cat << EOF > mocca.data
&nucleus
neutrons=20, protons=20
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SLy4exch'
/
&pairing
Type="BCS"
/
&evolution
maxiter=200
/
&scfiteration
/
&wfs
ini_strategy='NILSSON'
nwn = 12, nwp = 12
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash'
/
&MomentParam
/
&MomentConstraint
/
&Cranking
/
EOF

# Run the calculation
./$exe < mocca.data > $outfile
# .... and immediately check if MOCCa reported back some error codes
mocca_check=$?

# Get the Coulomb direct and exchange energies; the exchange must be finite
Ex=$(grep "Exchange:" $outfile | tail -1 | awk '{print $3}')
Ecv=$(grep "Coulomb Direct:"   $outfile | tail -1 | awk '{print $4}')
Z=$(get_Z_stdout $outfile)

echo "coulomb direct     :" $Ecv
echo "coulomb exchange   :" $Ex
echo "finite exchange?   :" $(echo "$Ex" | grep -qi nan && echo no || echo yes)
check_Z=0
compare_floats $Z $refZ 0.0001 || check_Z=1

# The functional and single-particle energies must agree once the dressed
# exchange residual is included.
E_fu_diff=$(get_E_fu_diff_stdout $outfile)
abs_E_fu_diff=$(echo "$E_fu_diff" | LC_ALL=C awk '{v = ($1 < 0 ? -$1 : $1); printf "%.20f", v}')
echo "E_fu - E_sp        :" $E_fu_diff
compare_floats $abs_E_fu_diff 0 0.001 || check_E_fu=1

# remove working directory and traces of these calculations
teardown_test_env
# Return exit code 1 if the run failed, the exchange energy is NaN, the
# proton number is off, or the energy consistency check failed
check_nan=$(echo "$Ex" | grep -qi nan && echo 1 || echo 0)
exit $(($mocca_check || $check_Z || ${check_E_fu:-0} || $check_nan))
