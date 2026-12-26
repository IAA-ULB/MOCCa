################################################################################
# Boilerplate functions for writing a MOCCa testing script
#
################################################################################

# Locale pin: all numeric parsing below assumes dot decimals regardless of
# the user's environment (mawk truncates at ',' under e.g. nl_BE.UTF-8,
# bash printf is LC_NUMERIC-aware). Exported so every child process of
# every script sourcing this file inherits it.
export LC_NUMERIC=C

# Hard-coded variables that guarantee the correct working of the functions below
# TODO: find some way to not hardcode this
EXECDIR=../../exec/
PARAMDIR=../../parameterizations/

# Warn when an executable predates the solver sources: the run then silently
# tests stale code instead of the checkout. Non-fatal on purpose - testing
# an older binary deliberately is legitimate; ignoring the warning is not.
# The run's version banner (commit tag) is the arbiter of what actually ran.
warn_stale_exe () {
if [ -n "$(find ../../src_orig ../../src_heph ../../configs -type f \( -name '*.f90' -o -name '*.py' \) -newer "$1" -print -quit 2>/dev/null)" ]; then
  echo "WARNING: $1 predates some solver sources/configs - the executable may be stale."
  echo "         Rebuild (make CONFIG=<X> mf|fam) or re-copy the fresh binary;"
  echo "         check the run's version banner for the commit that was built."
fi
}

setup_test_env () {
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Setting up for running a mean-field calculation test:
# 1. define a few standard environment variables
#    - outfile
#    - exe
#    - param
# 2. create a work directory and logging directory
# 3. copy the relevant executable and .param file there
#
# Arguments are:
#  $1 => naming scheme, i.e. strings to use for filenames
#  $2 => configuration file name, or rather the X in MOCCa.X.exe
#  $3 => parameterization name, or rather the X in X.param
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

#1. environment variables
outfile="../logs/$1.$2.out"      # output file; doubles as log file
exe="MOCCa.$2.exe"              # full name of the mean-field executable
param="$3"                         # name of the parameterization

#2. create working and logging directory
if [ ! -d "work/" ]; then
  mkdir work
fi
if [ ! -d "logs/" ]; then
  mkdir logs
fi

#3. copy executable and parameterization file
cp $EXECDIR/$exe             work/
warn_stale_exe $EXECDIR/$exe
cp $PARAMDIR/"$param.param"  work/

cd work
}

setup_test_env_fam() {
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Setting up for running a test:
# 1. define a few standard environment variables
#    - outfile
#    - exe
#    - exefam
#    - param
#
# 2. create a work directory and logging directory
# 3. copy the relevant executable and .param file there
#
# Arguments are:
#  $1 => naming scheme, i.e. strings to use for filenames
#  $2 => configuration file name for the mean-field code, or rather the X in MOCCa.X.exe
#  $3 => configuration file name for the FAM code, or rather the X in fam.X.exe
#  $4 => parameterization name, or rather the X in X.param
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

#1. environment variables
mfoutfile="../logs/$1.$2.out"      # output file; doubles as log file
exe="MOCCa.$2.exe"              # full name of the mean-field executable
famoutfile="../logs/$1.$3.fam.out" # output file; doubles as log file
exefam="fam.$3.exe"                # full name of the fam executable
param="$4"                         # name of the parameterization

#2. create working and logging directory
if [ ! -d "work/" ]; then
  mkdir work
fi
if [ ! -d "logs/" ]; then
  mkdir logs
fi

#3. copy executable and parameterization file
cp $EXECDIR/$exe             work/
warn_stale_exe $EXECDIR/$exe
cp $EXECDIR/$exefam          work/
warn_stale_exe $EXECDIR/$exefam
cp $PARAMDIR/"$param.param"  work/

cd work
}

setup_test_env_dep () {
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Setting up for running a test:
# 1. define a few standard environment variables
# 2. create a work directory and logging directory
# 3. copy the relevant executable and .param file there
#
# Arguments are:
#  $1 => configuration file name, or rather the X in MOCCa.X.exe
#  $2 => parameterization name, or rather the X in X.param
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

#1. environment variables
outfile="../logs/$1.$2.out"       # output file; doubles as log file
exe="MOCCa.$2.exe"             # full name of the executable
param="$3"                        # name of the parameterization
pot="$4"						  # potential file name

#2. create working and logging directory
if [ ! -d "work/" ]; then
  mkdir work
fi
if [ ! -d "logs/" ]; then
  mkdir logs
fi

#3. copy executable and parameterization file
cp $EXECDIR/$exe             work/
warn_stale_exe $EXECDIR/$exe
cp $PARAMDIR/"$param.param"  work/
cp $pot                      work/

cd work
}



teardown_test_env() {
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Remove all trace from the calculations we've just performed.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
if [[ `basename $PWD` == 'work' ]] ; then
cd ../
rm -r work/
fi
}


setup_test_env_dep () {
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Setting up for running a test:
# 1. define a few standard environment variables
# 2. create a work directory and logging directory
# 3. copy the relevant executable and .param file there
#
# Arguments are:
#  $1 => configuration file name, or rather the X in MOCCa.X.exe
#  $2 => parameterization name, or rather the X in X.param
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

#1. environment variables
outfile="../logs/$1.$2.out"       # output file; doubles as log file
exe="MOCCa.$2.exe"             # full name of the executable
param="$3"                        # name of the parameterization
pot="$4"						  # potential file name

#2. create working and logging directory
if [ ! -d "work/" ]; then
  mkdir work
fi
if [ ! -d "logs/" ]; then
  mkdir logs
fi

#3. copy executable and parameterization file
cp $EXECDIR/$exe             work/
warn_stale_exe $EXECDIR/$exe
cp $PARAMDIR/"$param.param"  work/
cp $pot                      work/

cd work
}


teardown_test_env() {
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Remove all trace from the calculations we've just performed.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
if [[ `basename $PWD` == 'work' ]] ; then
cd ../
rm -r work/
fi
}

get_total_energy_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the final total energy from the MOCCa STDOUT as a float
#
# Input:
#    $1: filename of tantalus STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  echo `grep "Total energy:" $1  | tail -1 | grep -oE '[+-][0-9]+([.][0-9]+)?'`
}

get_coulomb_energy_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the final Coulomb energy from the MOCCa STDOUT as a float
#
# Input:
#    $1: filename of tantalus STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  coularr=(`grep "Coulomb Direct:" $1  | tail -1`) 
  echo ${coularr[3]}
}

get_Z_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the Z from the MOCCa STDOUT as a float
#
# Input:
#    $1: filename of tantalus STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  partarr=(`grep "Particles" $1  | tail -1`) 
  echo ${partarr[2]}
}

get_rms_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the rms from the MOCCa STDOUT as a float
#
# Input:
#    $1: filename of tantalus STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  rmsarr=(`grep "RMS radius" $1  | tail -1`) 
  echo ${rmsarr[4]}
}


get_B20_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the quadrupole deformation \beta_{20} from a MOCCa STDOUT
#
# Input:
#    $1: filename of tantalus STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  B20arr=(`grep "Beta_{ 2 0}" $1  | tail -1`) # The () force the grep result into array
  echo ${B20arr[6]}                           # echo the last result
}

get_B22_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the quadrupole deformation \beta_{22} from a MOCCa STDOUT
#
# Input:
#    $1: filename of tantalus STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  B20arr=(`grep "Beta_{ 2 2}" $1  | tail -1`) # The () force the grep result into array
  echo ${B20arr[6]}                           # echo the last result
}

get_muz_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the z-component of the magnetic moment
#
# Input:
#    $1: filename of tantalus STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  muarr=(`grep "mu_z  t" $1  | tail -1`) # The () forces the grep result into array
  echo ${muarr[2]}                       # echo the last result
}

get_strength (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the strength from a .fam output file at given energy
#
# Input:
#    $1: filename of .fam output file
#    $2: omega
#
#  The localisation commands LC_NUMERIC ensure that numbers with points as
# decimal indicators get accepted on all systems!
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    local file="$1"
    local omega=$(printf "%.3f" "$2")

    local strength_value=$(awk -v omega="$omega" '
    $1 == omega {
        print $10
        exit
    }
    ' "$file")

printf "%.20f" "$strength_value"
}

get_Belyaev_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the total Belyaev moment of inertia from a MOCCa STDOUT
#
# Input:
#    $1: filename of MOCCa STDOUT
#    $2: Cartesian direction, i.e. "X/Y/Z"
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  Bearr=(`grep "I_B $2" $1  | tail -2 | head -1 `) # The () force the grep result into array
  echo ${Bearr[4]}                                # echo the last result
}

get_DJ2_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the total "ordinary" dispersion of J^2 from a MOCCa STDOUT
#
# Input:
#    $1: filename of MOCCa STDOUT
#    $2: Cartesian direction, i.e. "X/Y/Z"
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  Bearr=(`grep "J2_$2" $1  | tail -3 | head -1 `) # The () force the grep result into array
  echo ${Bearr[3]}                                # echo the last result
}

get_inertia_components() {
# Arguments:
#   $1 -> filename of MOCCa STDOUT
# Outputs the inertia tensor components 2020, 2030, 3030

    # Extract the components from the table
    I_2020=$(grep "I_Q20 |" $1 | awk '{printf "%.8f", $3}') # printf with specific format string to transform scientific notation to standard one
    I_2030=$(grep "I_Q20 |" $1 | awk '{printf "%.8f", $5}')
    I_3030=$(grep "I_Q30 |" $1 | awk '{printf "%.8f", $5}')

    # Output the results
    printf "%.8f %.8f %.8f\n" "$I_2020" "$I_2030" "$I_3030"
}

get_neck_stdout (){
# Get the neck value from a MOCCa STDOUT
# Input:
#   $1 -> filename of MOCCa STDOUT
    neck=(`grep "Neck (z)" $1  | tail -1`) # The () force the grep result into array
    echo ${neck[5]}                              # echo the last result
}

# Function to extract strength components from .fam file
extract_strength_components() {
    local file="$1"
    # Extract S_complex_re (4th column) and S_complex_im (5th column)
    # Use LC_NUMERIC to ensure proper handling of scientific notation
    # Print both real and imaginary parts separated by space
awk 'NR>0 {if($1 ~ /^[+-]?[0-9]/) {printf "%.8f %.8f", $4, $5; exit}}' "$file"
}

check_convergence() {
#
# Check if MOCCa has converged by looking for "Converged" in the STDOUT
# Input:
#   $1 -> filename of MOCCa STDOUT
    if grep -q "Convergence criteria satisfied" "$1"; then
        return 0  # Converged
    else
        return 1  # Not converged
    fi
}

get_E_fu_diff_stdout (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Get the difference E_fu - E_sp from the MOCCa STDOUT as a float
# This represents the difference between energy calculated through the functional
# and by way of the spwfs.
#
# Input:
#    $1: filename of MOCCa STDOUT
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  echo `grep "E_fu - E_sp:" $1 | tail -1 | grep -oE '[+-]?[0-9]+([.][0-9]+)?([Ee][+-]?[0-9]+)?'`
}

compare_floats (){
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Compare two floating point numbers for equality within a given tolerance.
# I.e. the exit status of this function is whether or not the following is true
#    | $1 - $2 |  <  $3 
# Caveat: this function relies on the limited bash basic calculator.
#
# Input:
#   $1, $2 : numbers to be compared
#   $3     : tolerance for the comparison
#
# Return codes:
#   0      : comparison is true
#   1      : comparison is false
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Calculate the difference with awk: bc does not understand scientific
# notation such as the Fortran 1.0E-06 format, awk does.
awk -v a="$1" -v b="$2" -v tol="$3" 'BEGIN{d=a-b; if(d<0) d=-d; exit (d<tol)?0:1}'
}
