#-------------------------------------------------------------------------------
# Magic-formula validation: at convergence, the energy computed from the
# functional (E_fu) must coincide with the energy reconstructed from the
# single-particle wavefunctions (E_sp) to within a tight tolerance.
# This is a strong internal consistency check of the solver: it fails if
# the energy build-up, the densities, or the spwf bookkeeping disagree.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Run for the well-deformed open-shell nucleus 162Dy (Z=66, N=96),
# initialized from anisotropic Nilsson orbitals; not part of CI (realistic
# battery, minutes per functional). By default the battery covers all five
# BSkG functionals; a single case can be selected through arguments.
#
# Useage
# ------
#   bash magic_formula.sh               # full battery: BSkG1-5
#   bash magic_formula.sh BSkG3 BXL     # single case: parameterization + config
#
#   $1 => parameterization name (X of X.param),   default: full battery
#   $2 => configuration name (X of MOCCa.X.exe)
#
# Dependencies: none
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
#-------------------------------------------------------------------------------

set -e
#- - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

#- - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - -
# Tolerance on |E_fu - E_sp| at convergence, in MeV
TOL=1e-5

run_test () {
# $1 => functional (parameterization name)
# $2 => configuration name (X of MOCCa.X.exe)
  setup_test_env "magic_formula_$1" "$2" "$1"

  cat << EOF > mocca.data
&nucleus
neutrons=96, protons=66
/
&mesh
nx=18, ny=18, nz=18, dx=0.8
/
&func
name_param='$1'
/
&pairing
Type='HFB'
/
&evolution
maxiter=200
/
&scfiteration
/
&wfs
nwp=90
nwn=110
osc_freq = 0.2, 0.2, 0.16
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

  ./$exe < mocca.data > $outfile

  diff=$(get_E_fu_diff_stdout $outfile)
  echo "$1/$2: E_fu - E_sp = $diff MeV (tolerance $TOL)"
  teardown_test_env
  if ! compare_floats $diff 0.0 $TOL ; then
    echo "$1/$2: |E_fu - E_sp| exceeds tolerance"
    return 1
  fi
}

# Each run lives in a subshell: setup_test_env cds into work/, and the
# relative paths of the next call must resolve from testing/validation again.
if [ $# -gt 0 ] ; then
  if [ $# -ne 2 ] ; then
    echo "Usage: bash magic_formula.sh [parameterization config]"
    exit 1
  fi
  run_test "$1" "$2"
else
  FAILED=0
  (run_test BSkG1 BXL     ) || FAILED=$((FAILED+1))
  (run_test BSkG2 BXL     ) || FAILED=$((FAILED+1))
  (run_test BSkG3 BXL     ) || FAILED=$((FAILED+1))
  (run_test BSkG4 BXL     ) || FAILED=$((FAILED+1))
  (run_test BSkG5 BXL-N2LO) || FAILED=$((FAILED+1))

  if [ $FAILED -gt 0 ]; then
    echo "magic_formula: $FAILED of 5 functional checks failed"
    exit 1
  fi
fi
