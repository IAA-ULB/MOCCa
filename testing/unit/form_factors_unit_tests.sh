#!/usr/bin/env bash
#-------------------------------------------------------------------------------
# Unit tests for the nucleon charge form factors and folding modules.
#
# Unlike a stub-based approach, this uses the REAL geninfo module:
# Hephaestos preprocesses src_orig/geninfo.f90 (and folding.f90,
# nucleon_charge_form_factors.f90) with the chosen config, then we compile
# the preprocessed sources + the test into one binary.
#
# Usage:
#   bash form_factors_unit_tests.sh [CONFIG]
#
#   CONFIG : Hephaestos configuration (default: BXL)
#
# Dependencies: gfortran, python3, a valid configs/$CONFIG.py
#-------------------------------------------------------------------------------
set -euo pipefail

CONFIG="${1:-BXL}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$SCRIPT_DIR/../.."
SRC_ORIG="$ROOT/src_orig"

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
mkdir -p "$TMP/src"

# --- Preprocess the needed source files with Hephaestos (real geninfo) ---
cd "$ROOT"
for f in compilation.f90 gaussian_expansions.f90 geninfo.f90 nucleon_charge_form_factors.f90 folding.f90 coulomb_exchange_dressing.f90; do
    python3 Hephaestos.py "$CONFIG" mf 0 "$TMP/src" "$SRC_ORIG/$f" > /dev/null
done

# --- Compile preprocessed sources + test ---
cd "$TMP"
gfortran -cpp -c -ffree-line-length-none src/compilation.f90            -o compilation.o -J.
gfortran -cpp -c -ffree-line-length-none src/gaussian_expansions.f90   -o ge.o -J. -I.
gfortran -cpp -c -ffree-line-length-none src/geninfo.f90               -o geninfo.o -J. -I.
gfortran -cpp -c -ffree-line-length-none src/nucleon_charge_form_factors.f90 -o ff.o      -J. -I.
gfortran -cpp -c -ffree-line-length-none src/folding.f90                -o folding.o -J. -I.
gfortran -cpp -c -ffree-line-length-none src/coulomb_exchange_dressing.f90 -o dressing.o -J. -I.
gfortran -cpp -ffree-line-length-none \
    "$SCRIPT_DIR/test_form_factors.f90" folding.o ff.o ge.o dressing.o geninfo.o \
    -o test_ff -J. -I. -llapack -lblas

./test_ff
