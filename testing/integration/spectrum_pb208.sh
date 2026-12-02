#-------------------------------------------------------------------------------
# Frozen-potential spectrum calculation of Pb208 with SLy4, Hartree-Fock
# (PairingType 0), on a 16^3 mesh, solving the discretized spectrum up to
# Fermi + 20 MeV excitation. LARGE-SCALE test: NOT wired into CI; run it
# locally to stress the fixed-block LOBPCG solver's scaling (states, mesh).
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                              Target                     Tolerance
#  --------                              ------                     ---------
#  - HF energy (run 1)                   -1635.699864 MeV           1 keV
#  - Chebyshev sizing runs               SPECTRUM SIZING banner     present
#  - certified straddle check            no error at end of run     pass
#  - trim to the cutoff                  Trimming output spectrum   present
#  - total energy (trimmed Ritz set)     = HF energy of run 1       1 keV
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash spectrum_pb208.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the  suffix of the executable to be used
#            Example: "NLO" for "MOCCa.NLO.exe".
#
# Dependencies: none
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: n/a (item 042: large-scale LOBPCG stress test)
#-------------------------------------------------------------------------------

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# ENSURE small number of THREADS
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}

# Hard-coded reference: HF energy of Pb208 (16^3 mesh, SLy4)
refE=-1635.699864

# Set up
setup_test_env "spectrum_pb208" "$1" "SLy4"

# First run: converged HF ground state, written to file for the spectrum
# continuation. The spectrum run needs the file's spenergies as the lower
# spectral bound of the Chebyshev count. allowtransform keeps the script
# usable for the T-broken configs (the NIL8 start is transformed).
cat << EOF > mocca.data
&nucleus
neutrons=126, protons=82
store_derivatives=.false.
energy_prec=1e-10
/
&mesh
nx=16, ny=16, nz=16, dx=1.0
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=1000
/
&scfiteration
/
&wfs
nwn = 190, nwp = 126
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='init'
OutputFilename='hf'
allowtransform=.true.
/
&MomentParam
/
&Cranking
/
EOF

# Second run: frozen-potential spectrum on the same mesh. The spwf set is
# sized by the Chebyshev count to Fermi + 20 MeV (plus one batch of
# overallocation), solved with the fixed-block LOBPCG, straddle-checked and
# trimmed to the cutoff before the output file is written.
cat << EOF > mocca.spectrum.data
&nucleus
neutrons=126, protons=82
store_derivatives=.false.
/
&mesh
nx=16, ny=16, nz=16, dx=1.0
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=1000
locking_treshold=1e-6
/
&scfiteration
scfscheme='SPECTRUM'
spectrum_ecut=20.0
/
&wfs
nwn = 190, nwp = 126
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='hf'
OutputFilename='trash'
allowtransform=.true.
/
&MomentParam
/
&Cranking
/
EOF

# Run the HF calculation from scratch
./$exe < mocca.data > $outfile.a
mocca_check=$?

# ... and the spectrum run continuing from its wavefunctions
./$exe < mocca.spectrum.data > $outfile.b
mocca_spectrum_check=$?

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Checking
# a) The HF run reproduces the reference energy
Ehf=$(get_total_energy_stdout $outfile.a)
compare_floats $Ehf $refE 0.001
check_ref=$?
# b) The spectrum run went through the Chebyshev sizing
grep -q 'SPECTRUM SIZING' $outfile.b
check_sizing=$?
# c) It reached the certified straddle check and trimmed to the cutoff
grep -q 'Trimming output spectrum' $outfile.b
check_trim=$?
# d) The trimmed Ritz spectrum reproduces the HF total energy of run 1
Espectrum=$(get_total_energy_stdout $outfile.b)
compare_floats $Espectrum $Ehf 0.001
check_energy=$?

# remove working directory and traces of these calculations
teardown_test_env
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the checks failed
exit $(($mocca_check || $mocca_spectrum_check || $check_ref || $check_sizing || $check_trim || $check_energy ))
