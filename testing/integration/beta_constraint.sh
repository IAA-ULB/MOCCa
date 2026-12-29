#-------------------------------------------------------------------------------
# Perform spherical O16 calculations with SLy4 in a minimal box, constraining
# the quadrupole deformation beta_20 = 0.1 in three equivalent ways, and check
# that they all give the same physical result.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                              Target                     Tolerance
#  --------                              ------                     ---------
#  - beta_20, Constraint= vs Beta_lm=    identical                    1e-4
#  - beta_20, target value               0.1                        1e-4
#  - beta_20, R0 override vs target      0.1                        1e-4
#  - total energy, Constraint= vs Beta_lm=  identical               1 keV
#  - the Routhian of the read densities: a standalone evaluation run
#    (EvaluateOnly=.true.) warm-started from run A's density file prints
#    the density-only Routhian; it must agree with the SCF-path Routhian
#    of the same densities and constraint state (same run, iteration 0)
#    to 1e-5 MeV, pinning the routhian option of EnergyOfDensities
#    including the nontrivial lambda*Q constraint term
#
# The runs are:
#  A: &MomentConstraint with Constraint=Q_target, where Q_target is the Q20
#     value corresponding to beta_20 = 0.1 for A = 16 with the default
#     reference radius R0 = 1.2 * A**(1/3). This run also writes a
#     standalone density file (writedensfile).
#  B: &MomentConstraint with Beta_lm=0.1 (same physical constraint as A).
#  C: like B, but with R0=3.0 in &MomentParam; the printed beta must still
#     reach the target since input and output share the same reference radius.
#  D: standalone evaluation (EvaluateOnly=.true.) of run A's converged
#     densities, with the same constraint in the input: the density-only
#     Routhian and the SCF-path Routhian of the same state must agree.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash beta_constraint.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the  suffix of the executable to be used
#            Example: "BXL" for "MOCCa.BXL.exe".
#
# Dependencies: bash, awk, the MOCCa executable and the SLy4 parameterization
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : Mistral Vibe (agent for W. Ryssens)
# Reference commit hash: commit 5f945c12dd2b1096cfc28431a1d7c077e7e7e654
#-------------------------------------------------------------------------------

# Basic starting point of all testing scripts
source ../functions.sh

# Set up
setup_test_env "beta_constraint" "$1" "SLy4"

# Hard-coded answers
refBeta=0.1        # target quadrupole deformation
tolBeta=0.0001     # tolerance on the beta values
tolE=0.001         # tolerance on the energy difference in MeV

# Q20 target corresponding to refBeta for A = 16 with R0 = 1.2 * A**(1/3)
Qtarget=$(awk -v b="$refBeta" 'BEGIN{A=16; R=1.2*(A^(1/3)); printf "%.10f", b*3*R^2*A/(4*3.14159265358979323846)}')

# Common input; the constraint block differs per run
make_input () {
cat << EOF > "$1"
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
maxiter=1000
/
&scfiteration
/
&wfs
nwn = 15, nwp = 15
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash'
$4
/
&MomentParam
MoreConstraints=.true.$2
/
&MomentConstraint
l=2, m=0, $3
/
&Cranking
/
EOF
}

logA="../logs/beta_constraint.A.$1.out"
logB="../logs/beta_constraint.B.$1.out"
logC="../logs/beta_constraint.C.$1.out"

# The density/snapshot files need HDF5 support at compilation; the intel
# builds are compiled without it (see the densfile test).
case "$1" in
  *ifx*) hdf5=false ;;
  *)     hdf5=true ;;
esac

# Run A: constraint in Q20 units; writes trash.dens.hdf5 and
# trash.snapshot.hdf5 for the evaluation-mode run D (HDF5 builds only)
if $hdf5; then
  make_input moccaA.data "" "Constraint=$Qtarget" "writedensfile=.true., writesnapshotfile=.true."
else
  make_input moccaA.data "" "Constraint=$Qtarget"
fi
./$exe < moccaA.data > $logA 2>&1
mocca_check_A=$?

# Run D: standalone evaluation (EvaluateOnly=.true.) of run A's converged
# densities, read from the SNAPSHOT file (which also stores the converged
# constraint Lagrange fields). The Routhian of the read densities must
# reproduce run A's converged Routhian. (HDF5 builds only: the snapshot
# file requires HDF5.)
if $hdf5; then
  make_input moccaD.data "" "Constraint=$Qtarget" "InputFilename='trash.snapshot.hdf5', EvaluateOnly=.true."
fi

# Run B: same constraint in dimensionless beta units
make_input moccaB.data "" "Beta_lm=$refBeta"
./$exe < moccaB.data > $logB 2>&1
mocca_check_B=$?

# Run C: like B, with an explicit reference radius R0
make_input moccaC.data ", R0=3.0" "Beta_lm=$refBeta"
./$exe < moccaC.data > $logC 2>&1
mocca_check_C=$?

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Starting the checking
B20A=$(get_B20_stdout $logA)
B20B=$(get_B20_stdout $logB)
B20C=$(get_B20_stdout $logC)
EA=$(get_total_energy_stdout $logA)
EB=$(get_total_energy_stdout $logB)

# a) The two input conventions must give the same beta_20
compare_floats $B20A $B20B $tolBeta
check_conv=$?
# b) The Beta_lm target must be reached
compare_floats $B20B $refBeta $tolBeta
check_target=$?
# c) The R0 override must be self-consistent with the printed beta
compare_floats $B20C $refBeta $tolBeta
check_R0=$?
# d) The two input conventions must give the same total energy
compare_floats $EA $EB $tolE
check_energy=$?

# e) Evaluation-mode run D: warm start from run A's density file, no SCF
#    iterations (HDF5 builds only)
logD="../logs/beta_constraint.D.$1.out"
if ! $hdf5; then
  teardown_test_env
  exit $(($mocca_check_A || $mocca_check_B || $mocca_check_C || $check_conv || $check_target || $check_R0 || $check_energy))
fi
if ! ./$exe < moccaD.data > $logD; then
  echo "FAIL: the evaluation-mode run D failed; last lines of its output:"
  tail -20 $logD
  exit 1
fi
if [ ! -f trash.snapshot.hdf5 ]; then
  echo "FAIL: run A did not write the snapshot file trash.snapshot.hdf5."
  exit 1
fi
EreadD=$(grep "Energy of the read densities" $logD | grep -oE '[-+]?[0-9]+([.][0-9]+)?' | tail -1)
RouthD=$(grep "Routhian of the read densities" $logD | grep -oE '[-+]?[0-9]+([.][0-9]+)?' | tail -1)
B20D=$(get_B20_stdout $logD)
# e1) the density-only energy of the read (converged, constrained)
#     densities reproduces run A's converged total energy
compare_floats $EreadD $EA $tolE
check_evalE=$?
# e2) the density-only Routhian (constraint fields restored from the
#     snapshot file) agrees with run A's converged Routhian
RouthA=$(grep " Routhian:" $logA | tail -1 | grep -oE '[-+]?[0-9]+([.][0-9]+)?')
compare_floats $RouthD $RouthA 0.00001
check_routh=$?
echo "Routhian (density-only): $RouthD, run A converged: $RouthA"
# e3) the moments of the read densities reproduce the constraint target
compare_floats $B20D $refBeta $tolBeta
check_evalB=$?
# e4) the evaluation run performed no SCF iterations
niterD=$(grep -c "Iteration = " $logD)
if [ $niterD -ne 1 ]; then
  echo "FAIL: the evaluation run printed $niterD iteration headers (expected 1)."
  check_evaliter=1
else
  check_evaliter=0
fi

# remove working directory and traces of these calculations
teardown_test_env
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the checks failed
exit $(($mocca_check_A || $mocca_check_B || $mocca_check_C || $check_conv || $check_target || $check_R0 || $check_energy || ${check_evalE:-0} || ${check_routh:-0} || ${check_evalB:-0} || ${check_evaliter:-0}))
