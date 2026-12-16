#!/usr/bin/env bash
#-------------------------------------------------------------------------------
# Unit tests of the pure Coulomb kernels, run standalone (no MOCCa executable,
# no Hephaestos pass). The test driver testing/unit/coulomb_kernel_tests.f90
# is compiled directly against src_orig/coulomb_kernels.f90 and src_orig/
# compilation.f90 and executed; it checks (see the driver header for the full
# list):
#   1. the boundary-point mask for both full and symmetry-reduced axes;
#   2. the Slater exchange potential: analytic value, treatment options,
#      odd extension to negative densities (1e-13);
#   3. the linear response of the exchange potential: analytic value and
#      finite-difference consistency (1e-6);
#   4. the direct and exchange Coulomb energies: interior sums with offsets,
#      the Slater virial relation, complex/real consistency (1e-13);
#   5. the multipole boundary values: monopole against e2 Q/r (1e-12),
#      vanishing higher moments for a spherical source up to quadrature
#      noise (1e-4), off-center source against a direct-sum reference
#      (1e-3, limited by the l=8 truncation), independence of garbage in
#      the incoming potential (1e-14) and reduced-axis geometry;
#   6. the complex split of the Coulomb problem against a fake solver,
#      including zeroed work arrays on entry.
#
# Usage
# -----
#   bash coulomb_unit_tests.sh
#
# No configuration is needed: the kernels are free of Hephaestos markers, so
# the test compiles the unprocessed sources directly and is independent of
# the build configurations.
#
# Dependencies
# ------------
#   - a Fortran compiler (gfortran from the environment)
#
# Expected output
# ---------------
#   "ALL COULOMB KERNEL UNIT TESTS PASSED" and exit status 0. Any "FAIL:" line
#   or a non-zero exit status indicates a failure. Logs are written to
#   logs/coulomb_unit_tests.out.
#
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: <this commit>
#-------------------------------------------------------------------------------

mkdir -p work logs

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Compile the driver against the unprocessed kernel sources. One gfortran
# invocation per module file: no .mod file produced by an earlier file in
# the same invocation is visible to a later one.
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
for src in compilation coulomb_kernels; do
  gfortran -O0 -g -Wall -Wno-uninitialized -fbacktrace -fbounds-check -J work \
    -c ../../src_orig/$src.f90 -o work/$src.o \
    || { echo "ERROR: compilation of $src failed"; exit 1; }
done
gfortran -O0 -g -Wall -Wno-uninitialized -fbacktrace -fbounds-check -J work \
  -o work/coulomb_kernel_test coulomb_kernel_tests.f90 work/*.o \
  || { echo "ERROR: compilation of the coulomb kernel test failed"; exit 1; }

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Run
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
./work/coulomb_kernel_test | tee logs/coulomb_unit_tests.out
status=${PIPESTATUS[0]}

echo ""
echo "========= Coulomb kernel unit tests ========"
echo "Exit status            : $status"
echo "==========================================="

rm -rf work
exit $status
