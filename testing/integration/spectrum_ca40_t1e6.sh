#-------------------------------------------------------------------------------
# Frozen-potential spectrum calculation of Ca40 with SLy4, Hartree-Fock
# (PairingType 0), starting from a converged HF wavefunction file and
# solving the discretized spectrum up to Fermi + 20 MeV excitation.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                              Target                     Tolerance
#  --------                              ------                     ---------
#  - HF energy (run 1)                   -344.255841 MeV            1 keV
#  - Chebyshev sizing runs               SPECTRUM SIZING banner     present
#  - certified straddle check            no error at end of run     pass
#  - trim to the cutoff                  Trimming output spectrum   present
#  - total energy (trimmed Ritz set)     = HF energy of run 1       1 keV
#
# The HF reference energy is the TR-conserved Ca40 solution (12^3, SLy4).
# With a time-reversal-broken executable (e.g. NLO-T) the NIL8 start is
# transformed into the T-broken block structure (allowtransform), but the
# converged solution conserves time reversal and must give the identical
# result: the reference check enforces that identity.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash spectrum_ca40.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the  suffix of the executable to be used
#            Example: "BXL" for "MOCCa.BXL.exe".
#
# Dependencies: none
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: n/a (item 007: Chebyshev count + fixed-block LOBPCG)
#-------------------------------------------------------------------------------

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# ENSURE small number of THREADS
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}

# Hard-coded reference: HF energy of the TR-conserved Ca40 solution
# (12^3 mesh, SLy4)
refE=-344.255841

# Set up
setup_test_env "spectrum_ca40" "$1" "SLy4"

# First run: converged HF ground state, written to file for the spectrum
# continuation. The spectrum run needs the file's spenergies as the lower
# spectral bound of the Chebyshev count.
cat << EOF > mocca.data
&nucleus
neutrons=20, protons=20
store_derivatives=.false.
energy_prec=1e-10
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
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
nwn = 40, nwp = 40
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
neutrons=20, protons=20
store_derivatives=.false.
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=2000
locking_treshold=1e-6
/
&scfiteration
scfscheme='SPECTRUM'
qp_pair_energy_cut=20.0
/
&wfs
nwn = 40, nwp = 40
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
# a) The HF run reproduces the TR-conserved reference energy (identical
#    results in the TR-broken configuration)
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
