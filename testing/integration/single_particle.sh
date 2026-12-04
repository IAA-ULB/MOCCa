#-------------------------------------------------------------------------------
# Verify that a single blocked nucleon carries no binding energy: for a
# nucleus with one neutron (or one proton) the total energy at iteration 0
# must equal the kinetic energy of that nucleon.
#
# The single particle is placed with full blocking in a time-reversal breaking
# executable; the parameterization is SIII_NC (no Coulomb, density dependence
# sigma equal to an integer power).
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                              Target                     Tolerance
#  --------                              ------                     ---------
#  - total energy (one neutron)          kinetic energy (neutron)   1 keV
#  - total energy (one proton)           kinetic energy (proton)    1 keV
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash single_particle.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the  suffix of the executable to be used
#            Example: "NLO-T" for "MOCCa.NLO-T.exe".
#
# Dependencies: SIII_NC parameterization; a time-reversal breaking executable
#               with the 'Rz,P,STy' symmetries (NLO-T, BXL-T, ...).
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: commit af6467356bb24026987ac9caa11bfb0ed8bfc472
#-------------------------------------------------------------------------------
# Tolerance for the comparisons, in MeV
E_tol=0.001

#-------------------------------------------------------------------------------
# Basic starting point of all testing scripts
source ../functions.sh

# Set up
setup_test_env "single_particle" "$1" "SIII_NC"

#-------------------------------------------------------------------------------
# Neutron: one neutron, no protons, blocked lowest neutron qp
cat << EOF > mocca.data
&nucleus
neutrons=1, protons=0
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SIII_NC'
/
&pairing
Type='HFB'
blocktype=2
blocknumber=1
/
&indices
blocklowest='n-'
/
&evolution
maxiter=0
/
&scfiteration
/
&wfs
nwn = 14, nwp = 14
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash'
allowtransform=.true.
/
&MomentParam
/
&Cranking
/
EOF

# Run the calculation
./$exe < mocca.data > $outfile.neutron
mocca_check_neutron=$?

#-------------------------------------------------------------------------------
# Proton: one proton, no neutrons, blocked lowest proton qp
cat << EOF > mocca.data
&nucleus
neutrons=0, protons=1
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SIII_NC'
/
&pairing
Type='HFB'
blocktype=2
blocknumber=1
/
&indices
blocklowest='p-'
/
&evolution
maxiter=0
/
&scfiteration
/
&wfs
nwn = 14, nwp = 14
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash'
allowtransform=.true.
/
&MomentParam
/
&Cranking
/
EOF

# Run the calculation
./$exe < mocca.data > $outfile.proton
mocca_check_proton=$?

#-------------------------------------------------------------------------------
# Starting the checking
# a) total energy versus the kinetic energy of the blocked nucleon
E_neutron=$(get_total_energy_stdout $outfile.neutron)
read kne kpt ktot <<< $(get_kinetic_stdout $outfile.neutron)
compare_floats $E_neutron $kne $E_tol
check_neutron=$?

E_proton=$(get_total_energy_stdout $outfile.proton)
read kpn kpe ktot <<< $(get_kinetic_stdout $outfile.proton)
compare_floats $E_proton $kpe $E_tol
check_proton=$?

# remove working directory and traces of these calculations
teardown_test_env

#-------------------------------------------------------------------------------
# Print summary of the results
echo ""
echo "==============================================================================="
echo "                        SINGLE PARTICLE TEST SUMMARY"
echo "==============================================================================="
echo ""
echo "One neutron:"
echo "  Total energy:     $E_neutron MeV"
echo "  Kinetic energy:   $kne MeV"
if [ $check_neutron -eq 0 ] && [ $mocca_check_neutron -eq 0 ]; then
  echo "  Status:           PASS"
else
  echo "  Status:           FAIL"
fi
echo ""
echo "One proton:"
echo "  Total energy:     $E_proton MeV"
echo "  Kinetic energy:   $kpe MeV"
if [ $check_proton -eq 0 ] && [ $mocca_check_proton -eq 0 ]; then
  echo "  Status:           PASS"
else
  echo "  Status:           FAIL"
fi
echo ""
echo "==============================================================================="
echo ""

# Return exit code 1 if any of the checks failed
exit $(($mocca_check_neutron || $check_neutron || $mocca_check_proton || $check_proton))
