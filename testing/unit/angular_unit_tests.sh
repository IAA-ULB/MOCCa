#!/usr/bin/env sh
#-------------------------------------------------------------------------------
# Run the angular-momentum unit tests for an O16 nucleus in a minimal box, for
# three symmetry configurations describing the same physical box: the
# time-reversal- and parity-conserving build, the time-reversal-broken build
# and the parity-broken build. The per-run tests are defined in the Fortran
# code of the angular_momentum_testing module (design summary section 14):
# the kernel-transpose mirror oracle pinning the class tags, the
# structure/value/partner/purity checks of the honest and folded generators,
# the retrieval-contract checks and the arm-owned complete-matrix window
# against the lean accessor (design 15.8).
#
# The unit tests are armed with unit_test=.true. in the &mesh/ namelist: each
# run executes the tests on the final mean-field state and stops with the
# exit status of the test suite.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash angular_unit_tests.sh [SUFFIX [SUFFIX_T SUFFIX_P]] [--pairing
#                             HF|BCS|HFB] [--maxiter N]
#
# where
# SUFFIX           : executable suffix of the conservative build, e.g. "NLO"
#                    for MOCCa.NLO.exe (default: NLO)
# SUFFIX_T, SUFFIX_P: the TR-broken and parity-broken executables. Default:
#                    derived from SUFFIX (MOCCa.NLO-T.exe / MOCCa.NLO-P.exe);
#                    CI passes them explicitly, since its suffix scheme puts
#                    the configuration first.
#
# Dependencies: none - but the executables must exist.
#-------------------------------------------------------------------------------
suffix="NLO"
pairing="HF"
maxiter=0

args=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --pairing)
      shift
      if [[ "$1" == "HF" || "$1" == "BCS" || "$1" == "HFB" ]]; then
        pairing="$1"
      else
        echo "Error: --pairing must be HF, BCS or HFB"
        exit 1
      fi
      shift
      ;;
    --maxiter)
      shift
      if [[ "$1" =~ ^[0-9]+$ ]]; then
        maxiter="$1"
      else
        echo "Error: --maxiter must be a positive integer"
        exit 1
      fi
      shift
      ;;
    *)
      args+=("$1")
      shift
      ;;
  esac
done
set -- "${args[@]}"
if [[ "$1" != "" ]]; then
  suffix="$1"
fi
suffixT="${2:-$suffix-T}"
suffixP="${3:-$suffix-P}"

#- - - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# Set up: copies MOCCa.$suffix.exe + the parameterization; the broken-symmetry
#  executables are added by hand.
# ATTENTION: this script lives in testing/unit, one level deeper than the
#  testing/integration scripts that setup_test_env's relative EXECDIR is
#  written for: correct it for use after the cd into work/.
setup_test_env "angular_unit_tests" "$suffix" "SLy4"
EXECDIR="../../../exec/"
if [ ! -f "$EXECDIR/MOCCa.$suffixT.exe" ] || [ ! -f "$EXECDIR/MOCCa.$suffixP.exe" ]; then
  echo "Error: this test needs MOCCa.$suffix.exe, MOCCa.$suffixT.exe and MOCCa.$suffixP.exe."
  exit 1
fi
cp $EXECDIR/MOCCa.$suffixT.exe .
cp $EXECDIR/MOCCa.$suffixP.exe .
exeT="MOCCa.$suffixT.exe"
exeP="MOCCa.$suffixP.exe"
outfileT="../logs/angular_unit_tests.$suffixT.out"
outfileP="../logs/angular_unit_tests.$suffixP.out"

# - - - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - -
# Input files: the same O16/SLy4 nucleus in the same physical 24 fm box for
#  all three runs. The TR-broken and parity-broken builds demand even numbers
#  of spwfs and allowtransform=.true. in &IO/ (the goodqn/transform recipes);
#  the same even nwn/nwp is used for the conservative run for comparability.
#  The parity-broken run unfolds the z-axis: nz=24 covers the box that the
#  folded runs cover with nz=12.
for run in "mocca.data" "moccaT.data" "moccaP.data"; do
  extra=""
  nzval=12
  if [ "$run" = "moccaT.data" ]; then
    extra="allowtransform=.true."
  fi
  if [ "$run" = "moccaP.data" ]; then
    extra="allowtransform=.true."
    nzval=24
  fi
  cat << EOF > $run
&nucleus
neutrons=8, protons=8
/
&mesh
nx=12, ny=12, nz=$nzval, dx=1.0
unit_test=.true.
/
&func
name_param='SLy4'
/
&pairing
type="$pairing"
/
&evolution
maxiter=$maxiter
/
&scfiteration
/
&wfs
nwn = 16, nwp = 16
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='trash'
$extra
/
&MomentParam
/
&Cranking
/
EOF
done

# - - - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - -
# The three runs. Each exits with the status of its own test suite.
./MOCCa.$suffix.exe < mocca.data  > $outfile
mocca_check=$?
./$exeT  < moccaT.data > $outfileT
moccaT_check=$?
./$exeP  < moccaP.data > $outfileP
moccaP_check=$?

teardown_test_env

echo ""
echo "========= Test Summary ========"
echo "angular unit tests status ($suffix)  : $mocca_check"
echo "angular unit tests status ($suffixT): $moccaT_check"
echo "angular unit tests status ($suffixP): $moccaP_check"
echo "logs at testing/unit/logs/angular_unit_tests.$suffix.out , $suffixT.out , $suffixP.out"
echo "==============================="

[ $mocca_check -eq 0 ] && [ $moccaT_check -eq 0 ] && [ $moccaP_check -eq 0 ]
exit $?
