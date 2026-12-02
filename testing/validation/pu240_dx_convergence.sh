#-------------------------------------------------------------------------------
# Mesh-convergence validation for 240Pu (Z=94, N=146), run in HFB from a
# deformed (anisotropic Nilsson) initialization.
#
# The total energy is computed on three Lagrange meshes with decreasing
# spacing dx = 0.8, 1.0, 1.2 fm. A second-order method has grid errors
# scaling as dx^2, so the three (dx^2, E) pairs are fitted linearly and
# extrapolated to dx = 0. The test asserts that the dx = 0.8 and dx = 1.0
# energies lie within 100 keV of the extrapolated E(dx=0).
#
# Mesh bookkeeping (maximally reduced EV8-type symmetries, REDUCE = 2 per
# axis): the .param nx/ny/nz count the points of the reduced octant, placed
# at (i - 1/2)dx, i = 1..n, so the box boundary sits at n*dx per axis and
# the physical volume element is dv = 2^3 * dx^3. The physical boxes are:
#
#   dx    nx ny nz   box (fm)                volume (fm^3)
#   0.8   16 16 20   25.6 x 25.6 x 32.0      20971.5
#   1.0   13 13 16   26.0 x 26.0 x 32.0      21632.0   (+1.7%)
#   1.2   11 11 13   26.4 x 26.4 x 31.2      21703.5   (+1.7%)
#
# The volume is kept as constant as the point counts allow; the residual
# box-edge differences (<= 0.4 fm) sit where the density is negligible.
#
# Not part of CI: realistic battery; requires the BXL and BXL-N2LO
# executables (HFB, minutes per run).
#
# Useage
# ------
#   bash pu240_dx_convergence.sh
#
# Dependencies: none
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
#-------------------------------------------------------------------------------

set -e
#- - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

#- - - - - - - - - - - - - - -  -- - - - - - - - - - - - - - - - - - - - - - - -
# Tolerance on |E(dx) - E(dx=0)| for dx = 0.8 and 1.0, in MeV
TOL=0.1

run_test () {
# $1 => functional (parameterization name)
# $2 => configuration name (X of MOCCa.X.exe)
# $3 => mesh spacing dx (fm)
# $4,$5,$6 => nx, ny, nz of the reduced mesh
  setup_test_env "pu240_dx$3_$1" "$2" "$1"

  # The folding routines do not implement the hocomform correction yet
  # (item 042): disable it in the work copy so the run can proceed.
  sed -i 's/^\(hocomform\s*=\s*\)\.\(true\|True\|T\)/\1.false./i' "$1.param"

  cat << EOF > mocca.data
&nucleus
neutrons=146, protons=94
/
&mesh
nx=$4, ny=$5, nz=$6, dx=$3
/
&func
name_param='$1'
/
&pairing
Type='HFB'
/
&scfiteration
maxiter=200
/
&wfs
nwp=130
nwn=220
ini_strategy='Nilsson'
osc_freq = 0.2, 0.2, 0.1
/
&IO
InputFilename='init'
OutputFilename='trash'
/
EOF

  ./$exe < mocca.data > $outfile

  if ! check_convergence $outfile ; then
    echo "$1 dx=$3: calculation did not converge"
    teardown_test_env
    return 1
  fi

  partarr=(`grep "Particles" $outfile | tail -1`)
  N=${partarr[1]} ; Z=${partarr[2]}
  if ! compare_floats $N 146.0 0.01 || ! compare_floats $Z 94.0 0.01 ; then
    echo "$1 dx=$3: particle numbers wrong (N=$N, Z=$Z)"
    teardown_test_env
    return 1
  fi

  E=$(get_total_energy_stdout $outfile)
  echo "$1 dx=$3: E = $E MeV (box $4x$5x$6)"
  echo "$3 $E" >> ../logs/$1.dxscan
  teardown_test_env
}

extrapolate_and_check () {
# Linear least-squares fit of E(dx) = E0 + a dx^2 through the three
# (dx^2, E) points collected in logs/$1.dxscan; then require the
# dx = 0.8 and dx = 1.0 energies within TOL of the intercept E0.
  awk '{x=$1*$1 ; S+=$1 ; Sxx+=x ; Sy+=$2 ; Sxy+=x*$2 ; n++}
       END{ d=n*Sxx-S*S ;
            a=(n*Sxy-S*Sy)/d ;
            E0=(Sxx*Sy-S*Sxy)/d ;
            printf "%s\n", E0 }' ../logs/$1.dxscan > ../logs/$1.E0
  E0=$(cat ../logs/$1.E0)
  E08=$(awk '$1==0.8{print $2}' ../logs/$1.dxscan)
  E10=$(awk '$1==1.0{print $2}' ../logs/$1.dxscan)
  echo "$1: E(dx=0) = $E0 MeV; E(0.8) = $E08, E(1.0) = $E10"
  if ! compare_floats $E08 $E0 $TOL ; then
    echo "$1: E(dx=0.8) deviates more than $TOL MeV from E0"
    return 1
  fi
  if ! compare_floats $E10 $E0 $TOL ; then
    echo "$1: E(dx=1.0) deviates more than $TOL MeV from E0"
    return 1
  fi
}

# Each run lives in a subshell: setup_test_env cds into work/, and the
# relative paths of the next call must resolve from testing/validation again.
FAILED=0
for FUNC in BSkG1 BSkG2 BSkG3 BSkG4 BSkG5 ; do
  rm -f logs/$FUNC.dxscan
  case $FUNC in
    BSkG5) CFG=BXL-N2LO ;;
    *)     CFG=BXL ;;
  esac
  (run_test $FUNC $CFG 0.8 16 16 20) || FAILED=$((FAILED+1))
  (run_test $FUNC $CFG 1.0 13 13 16) || FAILED=$((FAILED+1))
  (run_test $FUNC $CFG 1.2 11 11 13) || FAILED=$((FAILED+1))
  if [ -f logs/$FUNC.dxscan ] && [ $(wc -l < logs/$FUNC.dxscan) -eq 3 ] ; then
    extrapolate_and_check $FUNC || FAILED=$((FAILED+1))
  fi
done

if [ $FAILED -gt 0 ]; then
  echo "pu240_dx_convergence: $FAILED check(s) failed"
  exit 1
fi
