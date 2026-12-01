#!/usr/bin/env bash
#-------------------------------------------------------------------------------
# Unit tests of the folding module (item 035): Gaussian-expansion folding.
# Compiles compilation.f90, nucleon_charge_form_factors.f90, folding.f90 and the
# driver on the fly with gfortran; no MOCCa executable and no Hephaestos
# processing involved. Success conditions are defined in the Fortran driver
# (exit status 0 = all tests passed).
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Usage
# ------
#   bash folding_unit_tests.sh
#
# Dependencies: gfortran, BLAS/LAPACK
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
#-------------------------------------------------------------------------------

# Basic starting point of all testing scripts
source ../functions.sh

WORKDIR=work/folding_unit_tests
rm -rf ${WORKDIR}
mkdir -p ${WORKDIR}
cd ${WORKDIR}

SRC=../../../../src_orig
DRIVER=../..

echo "Compiling the folding unit tests"
gfortran -cpp -O2 -o folding_unit_tests.x \
  ${SRC}/compilation.f90 \
  ${SRC}/gaussian_expansions.f90 \
  ${SRC}/nucleon_charge_form_factors.f90 \
  ${SRC}/folding.f90 \
  ${DRIVER}/folding_unit_tests.f90 \
  -llapack -lblas
if [ $? -ne 0 ]; then
  echo "Compilation of the folding unit tests FAILED"
  exit 1
fi

echo "Running the folding unit tests"
./folding_unit_tests.x
STATUS=$?

cd ../..
rm -rf ${WORKDIR}
exit ${STATUS}
