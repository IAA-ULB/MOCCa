#!/usr/bin/env bash
#-------------------------------------------------------------------------------
# Unit tests of the Coulomb module, run standalone (no MOCCa executable).
# The test driver testing/unit/coulomb_unit_test.f90 is compiled against the
# Hephaestos-generated sources of a configuration and LINKED AGAINST THAT
# CONFIGURATION'S MEAN-FIELD OBJECTS: Coulombmod reaches the density/potential
# vector types through densities, whose dependency fan-out (wavefunctions,
# pairing, HFB, ...) is too wide for a hand-picked module list. The objects
# are built (incrementally) by make mf; the driver then only needs the mod
# directory on the include path. The program unit (run_single.f90) is left
# out of the link.
#
# The driver checks (see its header for the full list): Slater-exchange
# exactness, the coultreatment=0 no-op, zero-source consistency, linearity of
# the Poisson solve, the multipole boundary expansion against an independent
# accumulation, the complex gateway, and the setup/teardown cycle. The checks
# are convention-free; absolute far-field normalisations of the stored-wedge
# reflection conventions are NOT asserted (see org item numerics/114).
#
# Usage
# -----
#   bash coulomb_unit_tests.sh [CONFIG]
#
# where CONFIG selects the build configuration whose generated sources and
# objects are tested (default: NLO). The symmetry paths exercised depend on
# the REDUCE flags of the configuration: all-reduced configurations (NLO)
# cover the reflected planes, configurations with a full-line axis (NLO-TP)
# cover the Dirichlet interior path. Run both to cover everything.
# Non-periodic configurations only: setup_coulomb builds no geometry tables
# for USE_Periodic=1.
#
# Dependencies
# ------------
#   - the toolchain of make.inc (compiler + BLAS/LAPACK through
#     LINEAR_ALGEBRA_LIB); the flags are queried from the Makefile itself
#   - make mf CONFIG=<CONFIG>: the script builds the objects if they are
#     not there yet
#   - no MPI, no HDF5: the objects are built with the serial, HDF5-free
#     preprocessing of the default Makefile invocation
#
# Expected output
# ---------------
#   "ALL COULOMB UNIT TESTS PASSED" and exit status 0. Any "FAIL:" line
#   or a non-zero exit status indicates a failure. Logs are written to
#   logs/coulomb_unit_tests.<CONFIG>.out.
#
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: <this commit>
#-------------------------------------------------------------------------------

CONFIG=${1:-NLO}
MOCCAROOT=../..

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Toolchain flags, taken from the same machinery that builds the executables
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
CXX=$(make -s -C $MOCCAROOT print-CXX CONFIG=$CONFIG)
CXXFLAGS=$(make -s -C $MOCCAROOT print-CXXFLAGS CONFIG=$CONFIG)
OPTFLAGS=$(make -s -C $MOCCAROOT print-OPTFLAGS CONFIG=$CONFIG)
PP=$(make -s -C $MOCCAROOT print-PREPROCESSOR CONFIG=$CONFIG)
LA=$(make -s -C $MOCCAROOT print-LINEAR_ALGEBRA_LIB CONFIG=$CONFIG)

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Build the configuration's mean-field objects (incremental)
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
if [ ! -f $MOCCAROOT/build/$CONFIG/obj_mf/coulomb.o ]; then
  make -s -C $MOCCAROOT mf CONFIG=$CONFIG > /dev/null || { echo "ERROR: make mf failed"; exit 1; }
fi

mkdir -p work logs

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Compile the driver against the configuration's modules, link against its
# objects (everything but the program unit).
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# The object list of the mf executable itself (MF_OBJ from the Makefile):
# never glob the obj directory, which can hold stale objects of folded-away
# submodules (BCS_quantities.o) that break the link with duplicate symbols.
OBJECTS=$(make -s -C $MOCCAROOT print-MF_OBJ CONFIG=$CONFIG)
OBJECTS=$(echo "$OBJECTS" | tr ' ' '\n' | grep -v run_single \
          | sed "s|[^ ]*|$MOCCAROOT/&|" | tr '\n' ' ')
$CXX $OPTFLAGS $CXXFLAGS $PP -J work -I $MOCCAROOT/build/$CONFIG/mod_mf \
  -o work/coulomb_unit_test coulomb_unit_test.f90 $OBJECTS $LA \
  || { echo "ERROR: compilation of the coulomb unit test failed"; exit 1; }

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Run
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
./work/coulomb_unit_test | tee logs/coulomb_unit_tests.$CONFIG.out
status=${PIPESTATUS[0]}

echo ""
echo "========= Coulomb unit tests ($CONFIG) ========"
echo "Exit status            : $status"
echo "==========================================="

exit $status
