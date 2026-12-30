#-------------------------------------------------------------------------------
# Frozen-potential spectrum calculations with active pairing: generalization
# of the SPECTRUM scheme to BCS (PairingType 1) and HFB (PairingType 2),
# starting from converged BCS / HFB mean-field wavefunction files.
#
# MOCCa is a two-basis method: the spectrum scheme only needs eigenstates of
# the frozen single-particle hamiltonian h (apply_sphamil), not of the full
# HFB hamiltonian. For a well-bound nucleus the BCS and HFB mean-field
# solutions nearly coincide, so the frozen-potential spectra solved from
# the two starting points must be essentially identical up to the cutoff.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                                              Target            Tolerance
#  --------                                              ------            ---------
#  - BCS vs HFB mean-field total energy                  equal             0.5 MeV
#  - SPECTRUM runs go through Chebyshev sizing           SIZING banner     present
#    and trim to the cutoff                              TRIM banner       present
#  - trimmed-spectrum total energy (BCS/HFB)             = MF energy       0.05 MeV
#  - BCS vs HFB Ritz spectrum, level by level,           equal             0.1 MeV/level
#    both isospins, below Fermi + qp_pair_energy_cut
#  - qp_pair_energy_cut inside the pairing window       run aborts with   exit != 0
#    (negative test, cut = 2 MeV < 5 MeV window)         window message
#
# The trimmed-spectrum energy must reproduce the mean-field energy: the
# kept states are the h-eigenstates the mean-field run already represented
# (to 1e-11), and the rebuilt pairing consumes the same frozen fields.
#
# Nucleus: 48Cr (N=Z=24, open shell, well-bound, active pairing with the
# SLy4 contact pairing, default symmetric-Fermi cutoff window of 5 MeV),
# 12^3 mesh, unconstrained: the adaptive constraint multipliers of a
# constrained mean-field run are not carried through the .wf file, so a
# constrained spectrum stage would act on a different frozen hamiltonian
# than the one the mean-field run converged (level shifts of O(0.1) MeV).
# Both pairing types use identical unconstrained setups, so the BCS/HFB
# comparison is unaffected.
# qp_pair_energy_cut = 12 MeV sits safely above the 5 MeV pairing window: the
# occupations of the trimmed tail states are < 1e-4, so the trimmed
# spectrum carries the full pairing content of the mean-field solution.
# store_derivatives keeps its default (.true.): the pairing gap routines
# (CalcBCSGaps/calcHFBgaps) apply delta_action with per-spwf derivative
# arrays and no on-the-fly path.
#
# NOTE on tolerances: pinned against a reference run in the sandbox
# (reference commit below): BCS vs HFB mean-field energies agree to 0.1 keV,
# the trimmed-spectrum energies sit within 0.2 keV of their mean-field
# energies, and the Ritz spectra agree level-by-level to at most 1 keV (the
# print resolution of the Ritz tables) - all comfortably inside the
# tolerances above. The comparison cutoff is Fermi + 12 MeV.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash spectrum_bcs_hfb.sh [EXESUFFIX]
#
# where EXESUFFIX specifies the  suffix of the executable to be used
#            Example: "BXL" for "MOCCa.BXL.exe".
#
# Dependencies: none
# Configurations: time-reversal conserving only (NLO). BCS is not allowed
# when breaking T, so the BCS-vs-HFB comparison is undefined for e.g. NLO-T.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: a7c468c (pairing rebuild on a changed spectrum basis)
#-------------------------------------------------------------------------------

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh

# ENSURE small number of THREADS
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}

# Pairing window of the symmetric-Fermi cutoff (default cutneutron/cutproton
# of SLy4.param) and the spectrum excitation window, per isospin.
window=5.0
ecut=12.0

# Set up
setup_test_env "spectrum_bcs_hfb" "$1" "SLy4"

# Input writer. Arguments:
#   $1 = pairing type (BCS|HFB), $2 = input wf file stem ('init' to start
#   from scratch), $3 = output wf file stem, $4 = maxiter,
#   $5 = scfscheme ('MEANFIELD' -> empty options; 'SPECTRUM' -> $6 = ecut)
write_data()
{
specopts=""
if [ "$5" = "SPECTRUM" ] ; then
  specopts="scfscheme='SPECTRUM'
qp_pair_energy_cut=$6"
fi
cat << EOF > mocca.data
&nucleus
neutrons=24, protons=24
/
&mesh
nx=12, ny=12, nz=12, dx=1.0
/
&func
name_param="$param"
/
&pairing
Type='$1'
pairingscheme=0
/
&evolution
maxiter=$4
/
&scfiteration
$specopts
/
&wfs
nwn = 40, nwp = 40
osc_freq = 0.2, 0.2, 0.2
/
&IO
InputFilename='$2'
OutputFilename='$3'
/
&MomentParam
/
&Cranking
/
EOF
}

# Run 1: converged BCS ground state, written to file for the spectrum
# continuation. The spectrum run needs the file's spenergies as the lower
# spectral bound of the Chebyshev count, and its converged gaps/Fermi
# energies to rebuild the pairing of the frozen solution.
write_data BCS init bcs 1500 MEANFIELD
echo "Running BCS mean-field"
./$exe < mocca.data > $outfile.a
mocca_check_bcs_mf=$?
Ebcs_mf=$(get_total_energy_stdout $outfile.a)

# Run 2: frozen-potential BCS spectrum, sized to Fermi + ecut by the
# Chebyshev count, solved with the fixed-block LOBPCG, straddle-checked
# and trimmed to the cutoff.
write_data BCS bcs trash_bcs 2000 SPECTRUM $ecut
echo "Running BCS spectrum"
./$exe < mocca.data > $outfile.b
mocca_check_bcs_spec=$?
Ebcs_spec=$(get_total_energy_stdout $outfile.b)

# Run 3: converged HFB ground state.
write_data HFB init hfb 1500 MEANFIELD
echo "Running HFB mean-field"
./$exe < mocca.data > $outfile.c
mocca_check_hfb_mf=$?
Ehfb_mf=$(get_total_energy_stdout $outfile.c)

# Run 4: frozen-potential HFB spectrum.
write_data HFB hfb trash_hfb 2000 SPECTRUM $ecut
echo "Running HFB spectrum"
./$exe < mocca.data > $outfile.d
mocca_check_hfb_spec=$?
Ehfb_spec=$(get_total_energy_stdout $outfile.d)

# Run 5 (negative test): a spectrum window that does NOT sit safely above
# the pairing window must fail loudly, before any spectrum is written.
write_data HFB hfb trash_small 2000 SPECTRUM 2.0
echo "Running HFB spectrum with the window inside the pairing window (must abort)"
./$exe < mocca.data > $outfile.e
rc_small=$?
# The window check fires before the Chebyshev count; the run must stop.
if [ $rc_small -eq 0 ] ; then
  grep -q 'qp_pair_energy_cut must exceed the pairing window' $outfile.e
  check_window_msg=$?
  check_window_rc=1
else
  grep -q 'qp_pair_energy_cut must exceed the pairing window' $outfile.e
  check_window_msg=$?
  check_window_rc=0
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Parsing the final joint Rayleigh-Ritz tables of the two spectrum runs.
# One table per isospin, sorted by ascending energy:
#   Final joint Rayleigh-Ritz spectrum, Neutrons (  nn) states
#          E_ritz   resid_bound
#      1   -38.123    1.23E-06
# The tables are captured per isospin into <stem>.n / <stem>.p (one energy
# per line), the stated state count per table bounding the capture.
parse_ritz_tables ()
{
awk -v out_n="$2.n" -v out_p="$2.p" '
  /Final joint Rayleigh-Ritz spectrum, Neutrons/ {
      mode="n" ; nn=$(NF-1) ; gsub(/\)/,"",nn) ; nn += 0 ; got=0 ; next}
  /Final joint Rayleigh-Ritz spectrum, Protons/ {
      mode="p" ; nn=$(NF-1) ; gsub(/\)/,"",nn) ; nn += 0 ; got=0 ; next}
  mode != "n" && mode != "p" {next}
  $1 ~ /^[0-9]+$/ && got < nn {
      file = (mode == "n") ? out_n : out_p
      print $2 > file ; got++
      if(got >= nn) mode=""
  }
' "$1"
}

# The trim line reports the actual cutoffs per isospin:
#   Trimming output spectrum: keeping X + Y spwfs (cutoff at Fermi + 12.000
#   MeV =  -14.321 /  -12.500 MeV)
get_cutoffs ()
{
  line=$(grep 'Trimming output spectrum' "$1")
  cutn=$(echo "$line" | grep -oE '=[[:space:]]*-?[0-9]+\.[0-9]+' | head -1 | grep -oE '\-?[0-9]+\.[0-9]+')
  cutp=$(echo "$line" | awk '{for(i=1;i<=NF;i++) if($i=="/") print $(i+1)}')
  echo "$cutn $cutp"
}

parse_ritz_tables $outfile.b bcs_ritz
parse_ritz_tables $outfile.d hfb_ritz
read cutn_bcs cutp_bcs <<< $(get_cutoffs $outfile.b)
read cutn_hfb cutp_hfb <<< $(get_cutoffs $outfile.d)

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Checking
# a) The BCS and HFB mean-field solutions agree (well-bound nucleus):
compare_floats $Ebcs_mf $Ehfb_mf 0.5
check_mf_energy=$?
# b) The spectrum runs went through the Chebyshev sizing and trimmed:
grep -q 'SPECTRUM SIZING' $outfile.b ; check_sizing_bcs=$?
grep -q 'Trimming output spectrum' $outfile.b ; check_trim_bcs=$?
grep -q 'SPECTRUM SIZING' $outfile.d ; check_sizing_hfb=$?
grep -q 'Trimming output spectrum' $outfile.d ; check_trim_hfb=$?
# c) The trimmed spectra reproduce the mean-field energies (the kept set
#    carries the full pairing content; the trimmed tail states are empty):
compare_floats $Ebcs_spec $Ebcs_mf 0.05
check_energy_bcs=$?
compare_floats $Ehfb_spec $Ehfb_mf 0.05
check_energy_hfb=$?
# d) BCS vs HFB spectra, level by level below the respective cutoffs, per
#    isospin. The kept state counts must agree to within 2 states (a level
#    straddling the cutoff may classify differently at the MeV scale of the
#    BCS/HFB Fermi-energy difference); every common level must agree to
#    within 0.1 MeV.
spectrum_compare=0
for iso in n p ; do
  if [ "$iso" = "n" ] ; then cutb=$cutn_bcs ; cuth=$cutn_hfb ; else cutb=$cutp_bcs ; cuth=$cutp_hfb ; fi
  awk -v cut="$cutb" '$1 <= cut' bcs_ritz.$iso > work_cmp_bcs.$iso
  awk -v cut="$cuth" '$1 <= cut' hfb_ritz.$iso > work_cmp_hfb.$iso
  nb=$(grep -c . work_cmp_bcs.$iso) ; nh=$(grep -c . work_cmp_hfb.$iso)
  if [ "$nb" -eq 0 ] || [ "$nh" -eq 0 ] ; then
    spectrum_compare=1
    echo "  empty kept-state table, isospin $iso (cutoffs $cutb / $cuth)"
  fi
  if [ $((nb - nh)) -gt 2 ] || [ $((nh - nb)) -gt 2 ] ; then
    spectrum_compare=1
    echo "  kept-state count mismatch, isospin $iso: BCS $nb vs HFB $nh (cutoffs $cutb / $cuth)"
  fi
  dev=$(paste work_cmp_bcs.$iso work_cmp_hfb.$iso | awk '
      NF<2 {next}
      {d=$1-$2; if(d<0) d=-d; if(d>m) m=d; n++}
      END{if(n>0) printf "%.4f", m; else printf "999"}
    ')
  common=$(paste work_cmp_bcs.$iso work_cmp_hfb.$iso | awk 'NF>=2' | wc -l)
  echo "  spectrum comparison, isospin $iso: $nb / $nh kept states ($common common), max deviation $dev MeV"
  bigger=$(awk -v d="$dev" 'BEGIN{print (d>=0.1)?1:0}')
  spectrum_compare=$(( $spectrum_compare || $bigger ))
done

# remove working directory and traces of these calculations
teardown_test_env
#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the checks failed
exit $(($mocca_check_bcs_mf || $mocca_check_bcs_spec || $mocca_check_hfb_mf || \
        $mocca_check_hfb_spec || $check_mf_energy || $check_sizing_bcs || \
        $check_trim_bcs || $check_sizing_hfb || $check_trim_hfb || \
        $check_energy_bcs || $check_energy_hfb || $check_window_rc || \
        $check_window_msg || $spectrum_compare))
