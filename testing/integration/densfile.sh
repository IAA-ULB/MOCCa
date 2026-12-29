#-------------------------------------------------------------------------------
# Testing the standalone density (.dens.hdf5) files and the density warm start:
#  1. a converged O16 (SLy4, HF) calculation with writedensfile=.true. writes
#     ref.dens.hdf5;
#  2. a second calculation with InputFilename='ref.dens.hdf5' warm starts from
#     the densities in that file.
#
# The density files carry the particle-hole densities only: they do NOT
# contain pairing densities (kappa-tilde) nor divJ. A calculation warm
# started from a density file therefore re-determines its pairing field,
# exactly like a calculation started from scratch or from a .pot file. This
# script verifies the HF round trip, where the particle-hole densities
# determine the energy completely.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                                          Target         Tolerance
#  --------                                          ------         ---------
#  - Total energy of run 1 (writes the file)      -128.513125 MeV    1 keV
#  - Total energy of run 2 (warm started)       = run 1 energy       1 keV
#  - run 2 takes no more iterations than run 1
#  - the pairing-density notice is printed by run 2
#  - the density-only evaluation of the read densities reproduces the
#    reference energy to 1 keV
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash densfile.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the suffix of the executable to be used
#            Example: "NLO" for "MOCCa.NLO.exe".
#
# Dependencies: the executable must be compiled with HDF5 support
# (USE_HDF5=1); the intel CI builds are compiled without it, so this test
# runs on the gfortran builds only.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: (this branch; obtained on vibe/density-warm-start, base 9cd78e31bd98f45ef1c2d9c1ebfcf548ac4ec9a8)
#-------------------------------------------------------------------------------
refE=-128.513125 # Total energy of O16 in MeV

set -e
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# Set up
setup_test_env "densfile" "$1" "SLy4"

# Create runtime data for the reference calculation
cat << EOF > mocca1.data
&nucleus
neutrons=8, protons=8
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=300
/
&scfiteration
/
&wfs
nwn = 15, nwp = 15
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='ref'
writedensfile=.true.
writepotfile=.true.
writesnapshotfile=.true.
/
&MomentParam
/
&Cranking
/
EOF

# Create runtime data for the warm-started calculation
cat << EOF > mocca2.data
&nucleus
neutrons=8, protons=8
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=300
/
&scfiteration
/
&wfs
nwn = 15, nwp = 15
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='ref.dens.hdf5'
OutputFilename='warm'
/
&MomentParam
/
&Cranking
/
EOF

# Run the reference calculation; this writes ref.dens.hdf5
if ! ./$exe < mocca1.data > $outfile; then
  echo "FAIL: the reference calculation failed; last lines of its output:"
  tail -20 $outfile
  exit 1
fi
mocca_check=0
if [ ! -f ref.dens.hdf5 ]; then
  echo "FAIL: the density file ref.dens.hdf5 was not written."
  exit 1
fi

# Run the warm-started calculation
if ! ./$exe < mocca2.data > warm.out; then
  echo "FAIL: the warm-started calculation failed; last lines of its output:"
  tail -20 warm.out
  exit 1
fi

# Run the warm-started calculation from the SNAPSHOT file (same density
# datasets, common metadata; a 'wavefunction' file would work the same way)
sed "s/InputFilename='ref.dens.hdf5'/InputFilename='ref.snapshot.hdf5'/" mocca2.data > mocca3.data
if ! ./$exe < mocca3.data > warm3.out; then
  echo "FAIL: the snapshot warm-started calculation failed; last lines of its output:"
  tail -20 warm3.out
  exit 1
fi
for f in ref.pot.hdf5 ref.snapshot.hdf5; do
  if [ ! -f $f ]; then
    echo "FAIL: the file $f was not written."
    exit 1
  fi
done

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Starting the checking
# a) Total energy of the reference calculation
E=$(get_total_energy_stdout $outfile)
compare_floats $E $refE 0.001
check_E=$?

# b) Total energy of the warm-started calculation: identical to run 1
Ew=$(get_total_energy_stdout warm.out)
compare_floats $Ew $E 0.001
check_Ew=$?

# c) The warm start does not need more iterations than the reference run
it1=$(grep -c "Iteration = " $outfile)
it2=$(grep -c "Iteration = " warm.out)
if [ $it2 -gt $it1 ]; then
  echo "FAIL: warm start took more iterations ($it2) than the reference run ($it1)."
  check_iter=1
else
  echo "Warm start iterations: $it2 (reference run: $it1)."
  check_iter=0
fi

# d) The pairing-density notice was printed
if grep -q "NO pairing" warm.out; then
  check_notice=0
else
  echo "FAIL: the pairing-density notice was not printed."
  check_notice=1
fi

# e) The density-only evaluation of the read densities (EnergyOfDensities,
#    printed by the warm-started run) reproduces the reference energy to
#    1 keV. The residual w.r.t. the SCF energy is the kinetic-energy
#    discretisation difference between the tau-density and spwf
#    evaluations (cf. the "E_fu - E_sp" line of the output).
Eread=$(grep "density-only evaluation" warm.out | grep -oE '[-+]?[0-9]+([.][0-9]+)?' | tail -1)
compare_floats $Eread $refE 0.001
check_Eread=$?

# f) the snapshot-file warm start gives the same density-only energy
Eread3=$(grep "density-only evaluation" warm3.out | grep -oE '[-+]?[0-9]+([.][0-9]+)?' | tail -1)
compare_floats $Eread3 $refE 0.001
check_Eread3=$?

# remove working directory and traces of these calculations
teardown_test_env
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the checks failed
exit $(($mocca_check || $check_E || $check_Ew || $check_iter || $check_notice || $check_Eread || $check_Eread3))
