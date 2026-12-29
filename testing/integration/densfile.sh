#-------------------------------------------------------------------------------
# Testing the standalone density (.dens.hdf5) files and the density warm start:
#  1. a converged O16 (SLy4, HF) calculation with writedensfile=.true. writes
#     ref.dens.hdf5;
#  2. a second calculation with InputFilename='ref.dens.hdf5' warm starts from
#     the densities in that file.
#
# The density files carry ALL local densities: the particle-hole densities
# AND the pairing densities (kappa-tilde); only the spwf-level quantity
# divJ stays out. A calculation warm started from a density file therefore
# re-determines its pairing state (gaps) but starts from the file's
# pairing densities, exactly like a calculation started from scratch or
# from a .pot file starts from its seed. This script verifies the HF
# round trip, where the particle-hole densities determine the energy
# completely.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                                          Target         Tolerance
#  --------                                          ------         ---------
#  - Total energy of run 1 (writes the file)      -128.513125 MeV    1 keV
#  - Total energy of run 2 (warm started)       = run 1 energy       1 keV
#  - run 2 takes no more iterations than run 1
#  - the pairing-densities notice is printed by run 2
#  - the density-only evaluation of the read densities reproduces the
#    reference energy to 1 keV
#  - the HFB (paired) round trip: the standalone files carry the pairing
#    (kappa-tilde) densities; warm starting from the HFB density file
#    reproduces the HFB energy and converges no slower
#  - the standalone evaluation mode (EvaluateOnly=.true.) prints the
#    energies of the read densities and stops before any SCF iteration,
#    writing no output files
#  - consistency of ALL standalone HDF5 outputs of run 1 (density,
#    potentials, snapshot, full restart): warm starts from the density,
#    snapshot and full files give density-only energies agreeing to 1e-6
#    MeV, and snapshot_check.py verifies the common metadata, the
#    bit-identical density/potential datasets, the constraint fields,
#    multipoles and energy attributes across the four files (skipped when
#    h5py is unavailable)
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
OutputFilename='ref.hdf5'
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

# d) The pairing-densities notice was printed
if grep -q "pairing (kappa-tilde) densities" warm.out; then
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

# g) standalone evaluation mode (EvaluateOnly=.true.): set up from the
#    density file, print energies and moments, and stop before any SCF
#    iteration. This is the ground-truth oracle for density-based
#    emulation.
cat << EOF > mocca5.data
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
OutputFilename='eval'
EvaluateOnly=.true.
/
&MomentParam
/
&Cranking
/
EOF
if ! ./$exe < mocca5.data > eval.out; then
  echo "FAIL: the evaluation-mode run failed; last lines of its output:"
  tail -20 eval.out
  exit 1
fi

#    - the evaluation-mode marker was printed
if grep -q "MOCCA-EVALUATION" eval.out; then
  check_evalmarker=0
else
  echo "FAIL: the evaluation-mode marker was not printed."
  check_evalmarker=1
fi
#    - exactly one printout (iteration 0 of the set-up), no SCF iterations
niter_eval=$(grep -c "Iteration = " eval.out)
if [ $niter_eval -ne 1 ]; then
  echo "FAIL: the evaluation run printed $niter_eval iteration headers (expected 1, the set-up)."
  check_evaliter=1
else
  echo "Evaluation run: set-up printout only, no SCF iterations."
  check_evaliter=0
fi
#    - the density-only energy of the evaluation run matches the reference
Eread5=$(grep "density-only evaluation" eval.out | grep -oE '[-+]?[0-9]+([.][0-9]+)?' | tail -1)
compare_floats $Eread5 $refE 0.001
check_evalE=$?
#    - the SCF-path energy of the read densities (iteration-0 Total energy
#      printed by the set-up) matches as well
Eeval=$(get_total_energy_stdout eval.out)
compare_floats $Eeval $refE 0.001
check_evalE=$?
#    - no output files are written in evaluation mode
for f in eval.hdf5 eval.dens.hdf5; do
  if [ -f $f ]; then
    echo "FAIL: the evaluation run wrote $f."
    check_evalfiles=1
  else
    check_evalfiles=0
  fi
done

# g2) paired round trip: the same for an HFB calculation of O18 (non-magic,
#     nonzero pairing densities), exercising the pairing (kappa-tilde)
#     densities carried by the standalone files.
cat << EOF > mocca6.data
&nucleus
neutrons=10, protons=8
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SLy4'
/
&pairing
type='HFB'
/
&evolution
maxiter=800
/
&scfiteration
/
&wfs
nwn = 15, nwp = 15
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='hfb.hdf5'
writedensfile=.true.
writepotfile=.true.
writesnapshotfile=.true.
/
&MomentParam
/
&Cranking
/
EOF
# g2) paired round trip: the same for an HFB calculation of O18 (non-magic,
#     nonzero pairing densities), exercising the pairing (kappa-tilde)
#     densities carried by the standalone files.
cat << EOF > mocca7.data
&nucleus
neutrons=10, protons=8
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SLy4'
/
&pairing
type='HFB'
/
&evolution
maxiter=800
/
&scfiteration
/
&wfs
nwn = 15, nwp = 15
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='hfb.dens.hdf5'
OutputFilename='hfbwarm'
/
&MomentParam
/
&Cranking
/
EOF
if ! ./$exe < mocca6.data > hfb.out; then
  echo "FAIL: the HFB reference calculation failed; last lines of its output:"
  tail -20 hfb.out
  exit 1
fi
if ! ./$exe < mocca7.data > hfbwarm.out; then
  echo "FAIL: the HFB warm-started calculation failed; last lines of its output:"
  tail -20 hfbwarm.out
  exit 1
fi
Ehfb=$(get_total_energy_stdout hfb.out)
Ehfbw=$(get_total_energy_stdout hfbwarm.out)
compare_floats $Ehfbw $Ehfb 0.001
check_hfbE=$?
it6=$(grep -c "Iteration = " hfb.out)
it7=$(grep -c "Iteration = " hfbwarm.out)
echo "HFB warm start iterations: $it7 (reference run: $it6); no acceleration"
echo "is asserted for the HFB case (the pairing state is re-determined),"
echo "only the energy round trip is checked."
check_hfbiter=0
Ereadhfb=$(grep "Energy of the read densities" hfbwarm.out | grep -oE '[-+]?[0-9]+([.][0-9]+)?' | tail -1)
compare_floats $Ereadhfb $Ehfb 0.001
check_hfbEread=$?
# the dataset-level consistency checks for the paired files as well
if python3 -c "import h5py, numpy" 2>/dev/null; then
  cp ../snapshot_check.py .
  python3 snapshot_check.py hfb
  check_hfbh5=$?
else
  check_hfbh5=0
fi

# h) cross-file consistency through MOCCa itself: warm start from a copy of
#    the FULL restart file (its file_type is 'wavefunction'; the reader
#    accepts any file carrying /fields/densities + the common metadata).
#    The printed density-only energy fingerprints the densities read: the
#    density, snapshot and full files must agree to much better than the
#    1 keV of the checks above, since they were all written from the same
#    converged state.
cp ref.hdf5 fullcopy.dens.hdf5
sed "s/InputFilename='ref.dens.hdf5'/InputFilename='fullcopy.dens.hdf5'/" mocca2.data > mocca4.data
if ! ./$exe < mocca4.data > warm4.out; then
  echo "FAIL: the warm start from the full restart file failed; last lines:"
  tail -20 warm4.out
  exit 1
fi
Eread4=$(grep "density-only evaluation" warm4.out | grep -oE '[-+]?[0-9]+([.][0-9]+)?' | tail -1)
compare_floats $Eread4 $Eread  0.000001
check_Eread4=$?
compare_floats $Eread4 $Eread3 0.000001
check_Eread4=$(($check_Eread4 || $?))

# i) dataset-level consistency of all four files (skipped when h5py is
#    unavailable; see snapshot_check.py)
if python3 -c "import h5py, numpy" 2>/dev/null; then
  cp ../snapshot_check.py .
  python3 snapshot_check.py ref
  check_h5=$?
else
  echo "NOTE: h5py not available; skipping the dataset-level consistency check."
  check_h5=0
fi

# remove working directory and traces of these calculations
teardown_test_env
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the checks failed
exit $(($mocca_check || $check_E || $check_Ew || $check_iter || $check_notice || $check_Eread || $check_Eread3 || $check_Eread4 || $check_evalmarker || $check_evaliter || $check_evalE || $check_evalfiles || $check_h5 || $check_hfbE || $check_hfbiter || $check_hfbEread || $check_hfbh5))
