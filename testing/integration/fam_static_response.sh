#!/usr/bin/env sh
#-------------------------------------------------------------------------------
# Cross-check the QFAM static susceptibility against a static (constrained)
# HFB response, for any (l,m) multipole of even multipolarity that couples to
# the normal densities. This validates the physics of the induced pairing
# term (the density response of the microscopic pairing strengths) end-to-end:
# the constrained solve contains the full nonlinear functional, the QFAM limit
# only its linearisation, and the two agree to O(lambda^2) when the induced
# term is present.
#
# Method:
#   1. Converge the reference HFB state (no constraint) and read q0 = <Q_lm>.
#   2. Converge two constrained states with <Q_lm> = q0 +- dq and read the
#      converged Lagrange multipliers lam_+, lam_-. The static susceptibility
#      follows from the central difference
#          chi_static = +(q+ - q-) / (lam_+ - lam_-)
#      (the constraint field enters the energy as -lambda<Q>; the envelope
#      theorem gives dE/dq = lambda, hence chi = dq/dlambda. The central
#      difference in lambda cancels the linear-constraint feedback. This
#      route was validated against the energy curvature of the PURE
#      functional energy (the "(no corr.)" print): they agree exactly.
#      Never take dE/dq from the "Total energy" print: it adds the
#      perturbative COM/rotational corrections, which are q-dependent and
#      can swallow a large fraction of the deformation energy at the
#      MeV.e-3 level.)
#   3. Grow the virtual spectrum: a frozen-potential SPECTRUM run sized to
#      FermiEnergy + ecut. Without this stage the QFAM response space is the
#      stored canonical basis only, and the static susceptibility is
#      underconverged (spectral truncation, org item 149).
#   4. Run the QFAM for the same multipole with unit effective charges on a
#      small grid of real frequencies, with the SAME qp_pair_energy_cut, and
#      extrapolate Re S_complex to w -> 0 (linear fit in w^2), giving
#      chi_qfam. Every converged frequency must report a positive iteration
#      count (negative num_iter = silently unconverged, org item 112).
#   5. Compare: |chi_qfam - chi_static| / |chi_static| < tolerance.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# This script tests:
#  Quantity                                Target        Tolerance
#  --------                                ------        ---------
#  |chi_QFAM(0) - chi_static|/|chi_static|  0            --tolerance
#  (with --expect-mismatch the comparison is inverted: the test passes when
#   the two disagree by MORE than the tolerance, used to demonstrate that the
#   test is sensitive to the induced pairing term on decoupled builds.)
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Useage
# ------
#   bash fam_static_response.sh [MF_EXESUFFIX] [FAM_EXESUFFIX]
#        [--parameterisation PARAM] [--pairing HF|HFB]
#        [--neutrons N] [--protons Z] [--nx NX] [--dx DX] [--nw NW]
#        [--l L] [--m M] [--dq DQ] [--ecut ECUT]
#        [--omega-max WMAX] [--omega-step DW] [--tolerance TOL]
#        [--expect-mismatch] [-v/--verbose]
#
# where
#   MF_EXESUFFIX      : config of the mean-field executable  (MOCCa.<X>.exe)
#   FAM_EXESUFFIX     : config of the FAM executable         (fam.<X>.exe)
#   --parameterisation: parameterization name (default: t0t3)
#   --pairing         : HF or HFB (default: HFB)
#   --neutrons/--protons : the nucleus (default: 20 / 22)
#   --nx, --dx        : mesh points and spacing, same in all 3 directions
#                       (default: 8 / 1.0)
#   --nw              : number of single-particle wavefunctions per species
#                       for the mean-field stage (default: 30); the QFAM runs
#                       on the SPECTRUM-sized set, not on nw
#   --l, --m          : multipole of the perturbing operator (default: 2 / 0);
#                       both must be even for the static comparison to make
#                       sense (time-reversal conserving, diagonal blocks)
#   --dq              : constraint step on <Q_lm> (default: 1.0)
#   --ecut            : spectrum cutoff above the Fermi energy (default: 60);
#                       must exceed the pairing window (pairingcut + 10*mu)
#                       AND be large enough for the static susceptibility to
#                       converge: chi_QFAM rises steeply with ecut (Ca40 HF,
#                       BSkG3, 8^3: 3.3 at ecut=20, 50.5 at 60, vs
#                       chi_static = 51.5) — an ecut that is too small makes
#                       the comparison fail by truncation, not by physics
#   --omega-max       : largest QFAM frequency (default: 0.08)
#   --omega-step      : QFAM frequency step (default: 0.01)
#   --tolerance       : relative tolerance on |chi_qfam - chi_static| (default: 0.05)
#   --expect-mismatch : invert the comparison (sensitivity check)
#   -v or --verbose   : print the values which are compared
#
# Dependencies: python3 with numpy
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: n/a - self-consistent comparison of two response
#                         routes of the same build (no external reference)
#-------------------------------------------------------------------------------

# - - - - - - - - - - - - - - -
# Default values for options
verbose=false
expect_mismatch=false
parameterisation="t0t3"
pairing="HFB"
neutrons=20
protons=22
nx=8
dx=1.0
nw=30
l=2
m=0
dq=1.0
ecut=60.0
omega_max=0.08
omega_step=0.01
tolerance=0.05
# - - - - - - - - - - - - - - -

# Temporary array to hold positional arguments
args=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    -v|--verbose)
      verbose=true
      shift
      ;;
    --expect-mismatch)
      expect_mismatch=true
      shift
      ;;
    --parameterisation)
      parameterisation="$2"
      shift 2
      ;;
    --pairing)
      pairing="$2"
      shift 2
      ;;
    --neutrons)
      neutrons="$2"
      shift 2
      ;;
    --protons)
      protons="$2"
      shift 2
      ;;
    --nx)
      nx="$2"
      shift 2
      ;;
    --dx)
      dx="$2"
      shift 2
      ;;
    --nw)
      nw="$2"
      shift 2
      ;;
    --l)
      l="$2"
      shift 2
      ;;
    --m)
      m="$2"
      shift 2
      ;;
    --dq)
      dq="$2"
      shift 2
      ;;
    --ecut)
      ecut="$2"
      shift 2
      ;;
    --omega-max)
      omega_max="$2"
      shift 2
      ;;
    --omega-step)
      omega_step="$2"
      shift 2
      ;;
    --tolerance)
      tolerance="$2"
      shift 2
      ;;
    *)
      args+=("$1")
      shift
      ;;
  esac
done

if [[ ${#args[@]} -lt 2 ]]; then
  echo "Error: two positional arguments required: MF_EXESUFFIX FAM_EXESUFFIX"
  exit 1
fi
if (( l % 2 != 0 || m % 2 != 0 )); then
  echo "Error: l and m must both be even (time-reversal conserving static check)."
  exit 1
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Basic starting point of all testing scripts
source ../functions.sh
LC_NUMERIC="en_US.UTF-8" # Important to deal with floats and particularly with scientific notation

# Set up
setup_test_env_fam "fam_static_response" "${args[0]}" "${args[1]}" "$parameterisation"

# Tag used in the output files for the constrained multipole: the printing
# format is Q_{ll mm} with each index zero-padded to two characters (2i2).
ltag=$(printf "%2d" "$l")
mtag=$(printf "%2d" "$m")

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (1) Run the unconstrained mean-field calculation: reference state and q0.
#     This state must be CONVERGED: the SPECTRUM stage freezes its potentials,
#     and the QFAM linearises around it.

cat << EOF > mf.data
&nucleus
neutrons=$neutrons, protons=$protons
energy_prec=1e-12
/
&mesh
nx=$nx, ny=$nx, nz=$nx, dx=$dx
/
&func
name_param='$parameterisation'
/
&pairing
type="$pairing"
/
&evolution
maxiter=20000
/
&scfiteration
/
&wfs
nwn = $nw, nwp = $nw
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

./$exe < mf.data > $mfoutfile
mocca_check=$?
if ! check_convergence "$mfoutfile"; then
  echo "Unconstrained mean-field calculation did not converge."
  mocca_check=1
fi

# Reference value q0 of the constrained multipole moment (total, last printed)
q0=$(grep "Q_{$ltag$mtag}" "$mfoutfile" | tail -1 | awk '{print $NF}')
if [[ -z "$q0" ]]; then
  echo "Could not parse Q_{$l $m} from $mfoutfile"
  exit 1
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (2) Run the constrained calculations at q0 +- dq, starting from the
#     unconstrained wavefunctions, and read the converged multipliers.
#     Constraint multipliers are not carried through .wf files, so these
#     runs stay plain MEANFIELD (evolving potentials).

for sign in + -; do
  if [ "$sign" == "+" ]; then
    qtarget=$(awk -v a="$q0" -v b="$dq" 'BEGIN{printf "%.10f", a+b}')
    outfile=$mfoutfile.plus
  else
    qtarget=$(awk -v a="$q0" -v b="$dq" 'BEGIN{printf "%.10f", a-b}')
    outfile=$mfoutfile.minus
  fi

  cat << EOF > mf_c.data
&nucleus
neutrons=$neutrons, protons=$protons
energy_prec=1e-10
/
&mesh
nx=$nx, ny=$nx, nz=$nx, dx=$dx
/
&func
name_param='$parameterisation'
/
&pairing
type="$pairing"
/
&evolution
maxiter=10000
/
&scfiteration
/
&wfs
nwn = $nw, nwp = $nw
/
&IO
InputFilename='mf.wf'
OutputFilename='mf_c_$sign.wf'
allowtransform=.true.
/
&MomentParam
moreconstraints=.true.
cutofftype=2
/
&MomentConstraint
l=$l
m=$m
constraint=$qtarget
/
&Cranking
/
EOF

  ./$exe < mf_c.data > $outfile
  check=$?
  mocca_check=$((mocca_check || check))
  if ! check_convergence "$outfile"; then
    echo "Constrained mean-field calculation ($sign) did not converge."
    mocca_check=1
  fi

  if [ "$sign" == "+" ]; then
    lambda_p=$(grep "La_{$ltag$mtag}" "$outfile" | tail -1 | awk '{print $NF}')
  else
    lambda_m=$(grep "La_{$ltag$mtag}" "$outfile" | tail -1 | awk '{print $NF}')
  fi
done

if [[ -z "$lambda_p" || -z "$lambda_m" ]]; then
  echo "Could not parse the Lagrange multipliers from the constrained runs."
  exit 1
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (3) Grow the virtual spectrum on the frozen mean-field potentials:
#     the QFAM response space is the stored spwf set, and without this stage
#     the static susceptibility is truncated to the nw stored states.

cat << EOF > spectrum.data
&nucleus
neutrons=$neutrons, protons=$protons
/
&mesh
/
&func
name_param='$parameterisation'
/
&pairing
type="$pairing"
/
&evolution
maxiter=2000
/
&scfiteration
scfscheme='SPECTRUM'
qp_pair_energy_cut=$ecut
/
&wfs
/
&IO
InputFilename='mf.wf'
OutputFilename='mf_spec.wf'
allowtransform=.true.
/
&MomentParam
/
&Cranking
/
EOF

./$exe < spectrum.data > $mfoutfile.spectrum
check=$?
mocca_check=$((mocca_check || check))
if ! grep -q "Trimming output spectrum" "$mfoutfile.spectrum"; then
  echo "SPECTRUM stage did not report a trim to the cutoff."
  mocca_check=1
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (4) Run the QFAM calculation for the same multipole with unit effective
#     charges, on a grid of small real frequencies. The response uses the
#     same qp_pair_energy_cut as the spectrum stage; the GMRES budget must
#     span more than one Krylov cycle (org item 112). The QFAM reads the
#     SPECTRUM-written wavefunctions (mf_spec.wf), NOT mf.wf: the SPECTRUM
#     stage stores the enlarged, transformed basis and overwriting the
#     ground-state file would break any later plain MEANFIELD run on it.

cat << EOF > qfam.data
&nucleus
neutrons=$neutrons, protons=$protons
/
&mesh
/
&func
name_param='$parameterisation'
/
&pairing
type="$pairing"
/
&evolution
maxiter=1000
/
&scfiteration
qp_pair_energy_cut=$ecut
/
&wfs
/
&IO
InputFilename='mf_spec.wf'
OutputFilename='trash'
allowtransform=.true.
famfile='Q.fam'
/
&MomentParam
/
&Cranking
/
&fam
omega_min=$omega_step
omega_max=$omega_max
omega_step=$omega_step
smear=0.0
l=$l
m=$m
maxiter=300
maxhist=60
fam_precision=1e-8
eff_charge_n=1.0
eff_charge_p=1.0
/
EOF

./$exefam < qfam.data > $famoutfile
fam_check=$?

# Fail on any silently unconverged frequency (negative num_iter column)
if grep -q " -[0-9]" <(awk '!/^#/ {print $3}' Q.fam 2>/dev/null); then
  echo "QFAM returned unconverged strengths (negative iteration count)."
  fam_check=1
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (5) Compare the static susceptibilities
#
# Quick inline python script
cat << EOF > analyse.py
import numpy as np

lambda_p = float("$lambda_p")
lambda_m = float("$lambda_m")
dq       = float("$dq")
tol      = float("$tolerance")
expect_mismatch = "$expect_mismatch" == "true"

# Static susceptibility from the central difference in the multiplier.
# The constraint adds -lambda*Q to the energy; the envelope theorem gives
# dE/dq = lambda, hence chi = dq/dlambda = +delta_q/delta_lambda.
chi_static = (2.0 * dq) / (lambda_p - lambda_m)

# QFAM susceptibility: Re S_complex extrapolated to omega = 0.
dat = np.loadtxt("Q.fam")
omega = dat[:, 0]
s_re  = dat[:, 3]
# chi(omega) = chi(0) + c * omega^2 + ... : linear fit in omega^2
coeffs = np.polyfit(omega**2, s_re, 1)
chi_qfam = -coeffs[1]

rel_diff = abs(chi_qfam - chi_static) / abs(chi_static)

if expect_mismatch:
    ifail = 0 if rel_diff > tol else 1
else:
    ifail = 0 if rel_diff < tol else 1

# Print results for bash to capture: chi_static chi_qfam rel_diff ifail
print(f"{chi_static} {chi_qfam} {rel_diff} {ifail}")
EOF

read chi_static chi_qfam rel_diff ifail <<< $(python analyse.py)

# Report results
if $verbose; then
  echo "----------------------------------------"
  echo "Static-response cross-check (Q_$l$m):"
  echo "  Lagrange multipliers : lambda_+ = $lambda_p MeV, lambda_- = $lambda_m MeV"
  echo "  chi_static           : $chi_static"
  echo "  chi_QFAM (w -> 0)    : $chi_qfam"
  echo "  relative difference  : $rel_diff (tolerance $tolerance)"
  if (($ifail == 0)) ; then
    if $expect_mismatch; then
      echo "Result: PASS - responses differ beyond the tolerance (induced term probed)"
    else
      echo "Result: PASS - static and QFAM susceptibilities agree"
    fi
  else
    if $expect_mismatch; then
      echo "Result: FAIL - responses agree within the tolerance (test not sensitive)"
    else
      echo "Result: FAIL - static and QFAM susceptibilities disagree"
    fi
  fi
  echo "----------------------------------------"
fi

# Clean up
#teardown_test_env

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Return exit code 1 if any of the checks failed
fail=$(($mocca_check || $fam_check || $ifail))

if (($fail == 0)) ; then
  echo -e "test FAM static response cross-check :\033[1;32m success \033[0m"
else
  echo -e "test FAM static response cross-check :\033[1;31m failed ! exit status : mf = $mocca_check, fam = $fam_check, chi = $ifail \033[0m"
fi

exit $fail
