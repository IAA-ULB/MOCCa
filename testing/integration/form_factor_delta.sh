#!/usr/bin/env bash
#-------------------------------------------------------------------------------
# Delta-form-factor consistency test: an O16 calculation with the trivial
# (delta) nucleon form factor - which runs the full folding machinery on the
# charge densities and the Coulomb potential, with the dressed Slater
# exchange active - must reproduce the point-nucleon calculation without
# folding, CoulTreatment = 1 in both cases.
#
#  Quantity                              Tolerance
#  --------                              ---------
#  Total energy                          1e-8 MeV
#  Coulomb direct + exchange energy      1e-8 MeV
#  Charge rms radius                     1e-8 fm
#
# Useage
# ------
#
#  bash form_factor_delta.sh [EXESUFFIX]
#
# Dependencies: gfortran, a valid configs/$CONFIG.py
#-------------------------------------------------------------------------------
# Owner                 : W. Ryssens [wouter.ryssens@ulb.be]
#-------------------------------------------------------------------------------
set -e

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

write_data () {
cat << EOF > mocca.data
&nucleus
neutrons=8, protons=8
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='$1'
/
&pairing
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
}

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Reference calculation: point nucleons, no folding (SLy4)
setup_test_env "form_factor_delta_point" "$1" "SLy4"
write_data "SLy4"
echo "Running $exe without folding"
./$exe < mocca.data > $outfile
mocca_check=$?
refE=$(get_total_energy_stdout $outfile)
refCv=$(grep "Coulomb Direct:" $outfile | tail -1 | awk '{print $4}')
refEx=$(grep "Exchange:" $outfile | tail -1 | awk '{print $3}')
refR=$(get_rms_stdout $outfile)
refZ=$(get_Z_stdout $outfile)
teardown_test_env

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Test calculation: delta form factor, folding runs (SLy4delta)
setup_test_env "form_factor_delta_delta" "$1" "SLy4delta"
write_data "SLy4delta"
echo "Running $exe with the delta form factor"
./$exe < mocca.data > $outfile
mocca_check=$(($mocca_check || $?))
testE=$(get_total_energy_stdout $outfile)
testCv=$(grep "Coulomb Direct:" $outfile | tail -1 | awk '{print $4}')
testEx=$(grep "Exchange:" $outfile | tail -1 | awk '{print $3}')
testR=$(get_rms_stdout $outfile)
testZ=$(get_Z_stdout $outfile)
teardown_test_env

#- - - - - - - - - - - - - - - - - - - - - - -  - - - - - - - - - - - - - - - -
echo "total energy  (no folding / delta) :" $refE  $testE
echo "coulomb direct                :" $refCv $testCv
echo "coulomb exchange              :" $refEx $testEx
echo "rms radius                    :" $refR  $testR
echo "number of protons             :" $refZ  $testZ

compare_floats $testE  $refE  1.0e-8 ; checkE=$?
compare_floats $testCv $refCv 1.0e-8 ; checkCv=$?
compare_floats $testEx $refEx 1.0e-8 ; checkEx=$?
compare_floats $testR  $refR  1.0e-8 ; checkR=$?
compare_floats $testZ  $refZ  0.0001 ; checkZ=$?

#- - - - - - - - - - - - - - - - - - - - - - -  - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the runs or checks failed
exit $(($mocca_check || $checkE || $checkCv || $checkEx || $checkR || $checkZ))
