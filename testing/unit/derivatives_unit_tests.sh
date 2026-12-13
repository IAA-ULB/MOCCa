#!/usr/bin/env bash
#-------------------------------------------------------------------------------
# Unit tests of the derivatives module, run standalone (no MOCCa executable).
# The test driver testing/unit/derivatives_unit_test.f90 is compiled against
# the Hephaestos-generated sources of a configuration and executed; it checks
# (see the driver header for the full list):
#   1. initialize_fd_laplacian sets BC == order for orders 1-4;
#   2. the finite-difference Coulomb laplacian is exact on quadratics (6.0)
#      and linear functions (0.0) on every plane the stencil covers, to
#      machine precision (1e-10) - both the interior/Dirichlet path and the
#      reflected planes of symmetry-reduced axes;
#   3. the Lagrange derivatives reproduce the first derivative and laplacian
#      of an even Gaussian to 2e-3 (spectral accuracy).
#
# Usage
# -----
#   bash derivatives_unit_tests.sh [CONFIG]
#
# where CONFIG selects the build configuration whose generated sources are
# tested (default: NLO). The symmetry paths exercised depend on the REDUCE
# flags of the configuration: all-reduced configurations (NLO, default)
# cover the reflected planes, configurations with a full-line axis (NLO-TP)
# cover the Dirichlet interior path. Run both to cover everything.
#
# Dependencies
# ------------
#   - the toolchain of make.inc (compiler + BLAS/LAPACK through
#     LINEAR_ALGEBRA_LIB); the flags are queried from the Makefile itself
#   - make all_src CONFIG=<CONFIG>: the script generates the sources if
#     they are not there yet
#   - no MPI, no HDF5: the driver links compilation, timing, geninfo,
#     derivatives, derivatives_fd and precondition only
#
# Expected output
# ---------------
#   "ALL DERIVATIVES UNIT TESTS PASSED" and exit status 0. Any "FAIL:" line
#   or a non-zero exit status indicates a failure. Logs are written to
#   logs/derivatives_unit_tests.<CONFIG>.out.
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
# Generate the processed sources of the configuration if needed
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
if [ ! -f $MOCCAROOT/build/$CONFIG/src_mf/derivatives.f90 ]; then
  make -s -C $MOCCAROOT all_src CONFIG=$CONFIG > /dev/null || { echo "ERROR: make all_src failed"; exit 1; }
fi

mkdir -p work logs

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Compile the driver against the generated module sources. One gfortran
# invocation per file: no .mod file produced by an earlier file in the same
# invocation is visible to a later one, so module sources compile one by one
# and the driver links against the objects.
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
for src in compilation geninfo timing derivatives derivatives_fd derivatives_ext precondition; do
  $CXX $OPTFLAGS $CXXFLAGS $PP -J work -c ../../build/$CONFIG/src_mf/$src.f90 \
    -o work/$src.o \
    || { echo "ERROR: compilation of $src failed"; exit 1; }
done
$CXX $OPTFLAGS $CXXFLAGS $PP -J work -o work/derivatives_unit_test \
  derivatives_unit_test.f90 work/*.o $LA \
  || { echo "ERROR: compilation of the derivatives unit test failed"; exit 1; }

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Run
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
./work/derivatives_unit_test | tee logs/derivatives_unit_tests.$CONFIG.out
status=${PIPESTATUS[0]}

echo ""
echo "========= Derivatives unit tests ($CONFIG) ========"
echo "Exit status            : $status"
echo "==========================================="

exit $status
