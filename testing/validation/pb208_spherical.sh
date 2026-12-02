#-------------------------------------------------------------------------------
# Spherical 208Pb in HF, run with the five BSkG functionals, compared to the
# published mass-table values.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests (published grid: nx=ny=nz=18, dx=0.8 fm; pairing Type='HF';
# isotropic HO initialization; form factors as specified by the .param files):
#  Functional  Config      Quantity              Target           Tolerance
#  ----------  ----------  --------------------  ---------------  ---------
#  BSkG1       BXL         total energy          -1637.9557 MeV   1 keV
#                          charge radius          +5.4970 fm      0.005 fm
#  BSkG2       BXL         total energy          -1637.2193 MeV   1 keV
#                          charge radius          +5.5030 fm      0.005 fm
#  BSkG3       BXL         total energy          -1637.5027 MeV   1 keV
#                          charge radius          +5.4980 fm      0.005 fm
#  BSkG4       BXL         total energy          -1637.9668 MeV   1 keV
#                          charge radius          +5.4977 fm      0.005 fm
#  BSkG5       BXL-N2LO    total energy          -1637.3023 MeV   1 keV
#                          charge radius          +5.4962 fm      0.005 fm
#
# Targets: Mass_Table_BSkG{1,2,3,4,5}.dat, rows Z=82, N=126 (doubly magic, so
# the tabulated HFB values have vanishing pairing gaps and HF reproduces them).
#
# Not part of CI: realistic battery of tests; requires the BXL and BXL-N2LO
# executables (~minutes per functional).
#
# Known deviation: the published tables include the harmonic-oscillator COM
# correction to the nucleon size (hocomform), which the folding routines of
# the form_factors branch do not implement (item 042). This script disables
# hocomform in its work copies of the .param files; the rc comparison
# documents the deviation until that correction is reimplemented.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash pb208_spherical.sh
#
# Dependencies: none
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
#-------------------------------------------------------------------------------

set -e
#- - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

#- - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - -
# Published reference values, per functional
run_test () {
# $1 => functional (parameterization name)
# $2 => configuration name (X of MOCCa.X.exe)
# $3 => published total energy (MeV)
# $4 => published charge radius (fm)
  setup_test_env "pb208_spherical_$1" "$2" "$1"

  # The folding routines do not implement the hocomform correction yet
  # (item 042): disable it in the work copy so the run can proceed.
  sed -i 's/^\(hocomform\s*=\s*\)\.\(true\|True\|T\)/\1.false./i' "$1.param"

  cat << EOF > mocca.data
&nucleus
neutrons=126, protons=82
energy_prec=1e-06
moment_prec=0.0001
/
&mesh
nx=18, ny=18, nz=18, dx=0.8
/
&func
name_param='$1'
/
&pairing
Type='HF'
/
&evolution
maxiter=200
gradient_safety=1
/
&scfiteration
/
&wfs
nwp=130
nwn=220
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

  ./$exe < mocca.data > $outfile
  mocca_check=$?
  if [ $mocca_check -ne 0 ]; then
    echo "$1/$2: MOCCa exited with error code $mocca_check"
    exit 1
  fi

  E=$(get_total_energy_stdout $outfile)
  rmsarr=(`grep "RMS radius" $outfile | tail -1`)
  rc=${rmsarr[4]}

  echo "$1/$2: E = $E MeV (target $3), rc = $rc fm (target $4)"
  if compare_floats $E $3 0.001 && compare_floats $rc $4 0.005; then
    return 0
  fi
  return 1
}

# Each run lives in a subshell: setup_test_env cds into work/, and the
# relative paths of the next call must resolve from testing/validation again.
# While the hocomform reimplementation is pending (item 042), deviations from
# the tables are expected; the battery runs all five functionals and fails
# at the end, so the full deviation picture is documented.
FAILED=0
(run_test BSkG1 BXL      -1637.9557 5.4970) || FAILED=$((FAILED+1))
(run_test BSkG2 BXL      -1637.2193 5.5030) || FAILED=$((FAILED+1))
(run_test BSkG3 BXL      -1637.5027 5.4980) || FAILED=$((FAILED+1))
(run_test BSkG4 BXL      -1637.9668 5.4977) || FAILED=$((FAILED+1))
(run_test BSkG5 BXL-N2LO -1637.3023 5.4962) || FAILED=$((FAILED+1))

if [ $FAILED -gt 0 ]; then
  echo "pb208_spherical: $FAILED of 5 functional checks failed"
  exit 1
fi
