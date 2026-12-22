#!/usr/bin/env bash
#--------------------------------------------------------------------------------
# Verify that an NLO FAM calculation with store_derivatives = .false. gives the
# same strength as the corresponding calculation with store_derivatives = .true.
# for O16 with SLy4 in a minimal box.
#
# Note that this test does not check the results w.r.t. a hardcoded reference
# value, but rather checks that results are identical in both modes, up to a
# tolerance far below the numerical noise of the calculation.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#
#  Quantity                              Answer                     Tolerance
#  --------                              ------                     ---------
#  Free strength S_free               < the stored-mode value  >    1e-12
#  Total strength at omega            < the stored-mode value  >    1e-8
#
# Dependencies: none
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#
#  bash fam_store_derivatives.sh -p param -e exec [-v/--verbose]
#
# -p param: specify a parameterization name (default: SLy4)
# -e exec : specify the  suffix of the executable
#           Example: "NLO" for "MOCCa.NLO.exe" and "fam.NLO.exe".
#
#  Attention: the MF exe being called should be able to auto-initialise, i.e. to
#             start from scratch without reading a .wf file!
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: f4f3f681
#--------------------------------------------------------------------------------
usage() { echo "Usage: $0 -p param -e exec [-v/--verbose]" 1>&2; exit 1; }

param='SLy4'
verbose=false
args=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -v|--verbose)
            verbose=true
            ;;
        -p)
            param="$2"
            shift
            ;;
        -e)
            exec="$2"
            shift
            ;;
        *)
            usage
            ;;
    esac
    shift
done
if [ -z "$exec" ]; then usage; fi

#--------------------------------------------------------------------------------
# Extract the free strength from a fam STDOUT file
get_Sfree_stdout (){
    awk '/S_free/ {print $3; exit}' "$1"
}

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh
LC_NUMERIC="en_US.UTF-8" # Important to deal with floats and particularly with scientific notation

omega=25.0

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Shared input data; $1 = value of store_derivatives, $2 = famfile name
write_mf_data()
{
cat << EOF > mf.data
&nucleus
neutrons=8, protons=8
energy_prec=1e-16
/
&mesh
nx=8, ny=8, nz=8, dx=0.8
/
&func
name_param="$param"
/
&pairing
type='HF'
/
&evolution
maxiter=100
dt=0.0209, momentum=0.5746
Estimateparams=.false.
/
&scfiteration
/
&wfs
nwn = 14, nwp = 14
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='mf.wf'
allowtransform=.true.
/
&MomentParam
/
&Cranking
/
EOF
}

write_freeze_data()
{
cat << EOF > mf.data
&nucleus
neutrons=8, protons=8
energy_prec=1e-20
/
&mesh
nx=8, ny=8, nz=8, dx=0.8
/
&func
name_param="$param"
/
&pairing
type='HF'
/
&evolution
maxiter=1000
dt=0.0209, momentum=0.5746
Estimateparams=.false.
freezeiter=1000
/
&scfiteration
/
&wfs
nwn = 14, nwp = 14
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='mf.wf'
OutputFilename='mf.wf'
allowtransform=.true.
/
&MomentParam
/
&Cranking
/
EOF
}

write_fam_data()
{
cat << EOF > fam.data
&nucleus
neutrons=8, protons=8
store_derivatives=$1
/
&mesh
nx=8, ny=8, nz=8, dx=0.8
/
&func
name_param="$param"
/
&pairing
/
&evolution
maxiter=1000
/
&scfiteration
/
&wfs
nwn = 14, nwp = 14
/
&IO
InputFilename='mf.wf'
OutputFilename='trash'
allowtransform=.true.
famfile='$2'
/
&MomentParam
/
&Cranking
/
&fam
omega_min=$omega
omega_max=$omega
smear=1.0
l=2
m=0
maxiter=30
fam_precision=1e-8
/
EOF
}

#----------------------------------------------------------------------------------
# Setting up the reference (stored derivatives) calculation
setup_test_env_fam "fam_store_derivatives=true" "$exec" "$exec" "$param"
write_mf_data
echo "Running MF with $exe"
./$exe < mf.data > $mfoutfile
mocca_check=$?
write_freeze_data
./$exe < mf.data > $mfoutfile.bis
mocca_check=$(($mocca_check || $?))

# Run the FAM calculation with stored derivatives
write_fam_data '.true.' 'S_20_stored.fam'
echo "Running FAM with store_derivatives=true"
./$exefam < fam.data > $famoutfile
mocca_check=$(($mocca_check || $?))
refS=$(get_strength 'S_20_stored.fam' $omega)
refSfree=$(get_Sfree_stdout $famoutfile)
# We keep the wf file for the on-the-fly leg
mv mf.wf ../
teardown_test_env

#----------------------------------------------------------------------------------
# Setting up the on-the-fly calculation
setup_test_env_fam "fam_store_derivatives=false" "$exec" "$exec" "$param"
cp ../mf.wf .
write_fam_data '.false.' 'S_20_otf.fam'
echo "Running FAM with store_derivatives=false"
./$exefam < fam.data > $famoutfile
mocca_check_false=$?
testS=$(get_strength 'S_20_otf.fam' $omega)
testSfree=$(get_Sfree_stdout $famoutfile)
teardown_test_env

#----------------------------------------------------------------------------------
# Starting the checking
echo '------------------------------------------'
echo ' Runtime checks                           '
echo '------------------------------------------'
printf ' store_derivatives = .true.   ->  %1d \n' $mocca_check
printf ' store_derivatives = .false.  ->  %1d \n' $mocca_check_false

# a) Free strength must agree to 1e-12 (it is computed from the same X,Y amplitudes)
compare_floats $testSfree $refSfree 1e-12
check_free=$?
# b) Total strength must agree to 1e-8
compare_floats $testS $refS 1e-8
check_strength=$?

echo '------------------------------------------'
if $verbose; then
  printf ' S_free   (stored) = %s \n' "$refSfree"
  printf ' S_free   (otf)    = %s \n' "$testSfree"
  printf ' S(omega) (stored) = %s \n' "$refS"
  printf ' S(omega) (otf)    = %s \n' "$testS"
fi
printf ' Free strength consistency    ->  %1d \n' $check_free
printf ' Strength consistency         ->  %1d \n' $check_strength
echo '------------------------------------------'

exitcode=$(( $mocca_check || $mocca_check_false || $check_free || $check_strength ))

printf ' Success?                     ->  %1d \n' $exitcode
echo '------------------------------------------'

# Return exit code 1 if any of the checks failed
exit $exitcode
