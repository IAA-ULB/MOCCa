#!/usr/bin/env sh
#-------------------------------------------------------------------------------
# Sum-rule check of the QFAM strength distribution through the Hinohara
# contour (PRC 91, 2015), for any even (l,m) multipole coupling to the normal
# densities. The strength S(z) is sampled on the first-quadrant contour
# (inner arc A2, imaginary axis I1, outer arc A1) plus a small real-frequency
# grid, and the contour moments m_1 and m_-1 are computed with the
# mocca_tools fam.sumrules machinery:
#
#   m_1  (A1 arc)    vs the analytic EWSR printed by the fam itself in the
#                    Q.fam header (Hinohara PRC 100 formulas: m1_kin +
#                    pairing enhancement kappa from the ground state).
#                    Tests the operator normalisation and, together with
#                    self-consistency of the linearised response, the
#                    cancellation behind the double-commutator sum rule.
#   m_-1 (A2 arc)    vs the w -> 0 extrapolation of Re S on the real-axis
#                    grid (w^2 fit): both are the static susceptibility of
#                    the SAME truncated response space, so this checks the
#                    contour machinery and the small-w behaviour without an
#                    ecut-truncation offset.
#
# The central question (org item 149): a CONSISTENT config (MF and FAM
# functional identical, i.e. the induced pairing term accounted for in the
# linearised response) satisfies these sum rules; an INCONSISTENT config
# (decoupled FAM build on a coupled MF state) violates them, visibly through
# the residue of the unstable mode its enlarged linearised HFB matrix hosts.
# Run the same chain on the coupled and decoupled FAM executables on the
# same ground state; --expect-mismatch inverts the comparisons.
#
# Useage
# ------
#   bash fam_sumrule_contour.sh [MF_EXESUFFIX] [FAM_EXESUFFIX]
#        [--parameterisation PARAM] [--pairing HF|HFB]
#        [--neutrons N] [--protons Z] [--nx NX] [--dx DX] [--nw NW]
#        [--l L] [--m M] [--ecut ECUT]
#        [--r-in RIN] [--r-out ROUT] [--n-i1 N] [--n-a1 N] [--n-a2 N]
#        [--omega-max WMAX] [--omega-step DW]
#        [--tol-anchor TOL] [--tol-static TOL] [--expect-mismatch]
#        [--mocca-tools PATH] [-v/--verbose]
#
# Dependencies: python3 with numpy; the private mocca_tools repository
# (fam.sumrules contour machinery), passed with --mocca-tools or the
# MOCCA_TOOLS environment variable. The contour sampling resumes: points
# already present in contour_data.dat are skipped, so an interrupted run
# continues where it stopped.
#
# Owner                : W. Ryssens [wouter.ryssens@ulb.be]
# Reference commit hash: n/a - internal consistency comparison (no external
#                         reference values); the anchors are the fam's own
#                         analytic EWSR print and the real-axis extrapolation.
#-------------------------------------------------------------------------------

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
ecut=60.0
r_in=0.3
r_out=140.0
n_i1=5
n_a1=7
n_a2=5
omega_max=0.08
omega_step=0.01
tol_anchor=0.25
tol_static=0.10
mocca_tools="${MOCCA_TOOLS:-}"
# - - - - - - - - - - - - - - - -

args=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    -v|--verbose)      verbose=true; shift ;;
    --expect-mismatch) expect_mismatch=true; shift ;;
    --parameterisation) parameterisation="$2"; shift 2 ;;
    --pairing)          pairing="$2"; shift 2 ;;
    --neutrons)         neutrons="$2"; shift 2 ;;
    --protons)          protons="$2"; shift 2 ;;
    --nx)   nx="$2";  shift 2 ;;
    --dx)   dx="$2";  shift 2 ;;
    --nw)   nw="$2";  shift 2 ;;
    --l)    l="$2";   shift 2 ;;
    --m)    m="$2";   shift 2 ;;
    --ecut) ecut="$2"; shift 2 ;;
    --r-in)  r_in="$2";  shift 2 ;;
    --r-out) r_out="$2"; shift 2 ;;
    --n-i1)  n_i1="$2"; shift 2 ;;
    --n-a1)  n_a1="$2"; shift 2 ;;
    --n-a2)  n_a2="$2"; shift 2 ;;
    --omega-max)  omega_max="$2"; shift 2 ;;
    --omega-step) omega_step="$2"; shift 2 ;;
    --tol-anchor) tol_anchor="$2"; shift 2 ;;
    --tol-static) tol_static="$2"; shift 2 ;;
    --mocca-tools) mocca_tools="$2"; shift 2 ;;
    *) args+=("$1"); shift ;;
  esac
done

if [[ ${#args[@]} -lt 2 ]]; then
  echo "Error: two positional arguments required: MF_EXESUFFIX FAM_EXESUFFIX"
  exit 1
fi
if (( l % 2 != 0 || m % 2 != 0 )); then
  echo "Error: l and m must both be even (time-reversal conserving contour check)."
  exit 1
fi
if [[ -z "$mocca_tools" || ! -d "$mocca_tools/src/mocca_tools/fam" ]]; then
  echo "Error: mocca_tools not found (pass --mocca-tools PATH or set MOCCA_TOOLS);"
  echo "the fam.sumrules contour machinery is a required dependency."
  exit 1
fi

source ../functions.sh
LC_NUMERIC="en_US.UTF-8"

tag="${args[1]}"
if [ -d "work_$tag" ] && [ ! -d work ]; then
  mv "work_$tag" work
fi
if [ -d work ] && [ -f work/.leg ] && [ "$(cat work/.leg)" != "$tag" ]; then
  mv work "work_$(cat work/.leg)"
fi
setup_test_env_fam "fam_sumrule_contour_${args[1]}" "${args[0]}" "${args[1]}" "$parameterisation"
echo "$tag" > .leg

ltag=$(printf "%2d" "$l")
mtag=$(printf "%2d" "$m")

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (1) Unconstrained mean-field calculation: the reference state. Must be
#     CONVERGED: the SPECTRUM stage freezes its potentials and the QFAM
#     linearises around it.

if [[ ! -s mf.wf ]]; then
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
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (2) Grow the virtual spectrum on the frozen mean-field potentials: the QFAM
#     response space must go beyond the stored canonical basis (org item 149).

if [[ ! -s mf_spec.wf ]]; then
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
  mocca_check=$((mocca_check || $?))
  if ! grep -q "Trimming output spectrum" "$mfoutfile.spectrum"; then
    echo "SPECTRUM stage did not report a trim to the cutoff."
    mocca_check=1
  fi
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (3) Sample the first-quadrant Hinohara contour with the QFAM. The fam
#     evaluates S at z = omega + i*smear exactly (fam.f90 denominators), so
#     every contour point is one fam invocation with (omega, smear) set.
#     Points are appended to contour_data.dat as they converge; existing
#     points are skipped so an interrupted run resumes.

cdf="contour_data_${args[1]}.dat"

python3 - << EOF > points.dat
import numpy as np, os
r_in, r_out = $r_in, $r_out
pts = []
for g in np.linspace(r_in, r_out, $n_i1 + 2)[1:-1]:
    pts.append((0.0, g))
for th in np.linspace(0.0, np.pi/2, $n_a1):
    pts.append((r_out*np.cos(th), r_out*np.sin(th)))
for th in np.linspace(0.0, np.pi/2, $n_a2):
    pts.append((r_in*np.cos(th),  r_in*np.sin(th)))
w = $omega_step
while w <= $omega_max + 1e-9:
    pts.append((w, 0.0)); w += $omega_step
done = set()
if os.path.exists("$cdf"):
    for line in open("$cdf"):
        f = line.split()
        if len(f) >= 2:
            done.add((round(float(f[0]), 3), round(float(f[1]), 3)))
for om, g in pts:
    if (round(om, 3), round(g, 3)) not in done:
        print(f"{om:.6f} {g:.6f}")
EOF

fam_check=0
while read -r om ga; do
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
omega=$om
smear=$ga
l=$l
m=$m
maxiter=300
maxhist=60
fam_precision=1e-8
eff_charge_n=1.0
eff_charge_p=1.0
/
EOF
  ./$exefam < qfam.data > $famoutfile.pt
  check=$?
  fam_check=$((fam_check || check))
  if ! grep -q "total number of iterations" "$famoutfile.pt"; then
    echo "fam run for omega=$om smear=$ga produced no strength line."
    fam_check=1
    continue
  fi
  iter=$(grep "total number of iterations" "$famoutfile.pt" | tail -1 | awk '{print $NF}')
  if [ "$iter" -lt 0 ] 2>/dev/null; then
    echo "QFAM unconverged (negative iteration count) at omega=$om smear=$ga."
    fam_check=1
  fi
  line=$(grep -v "^#" Q.fam | tail -1)
  echo "$line" >> $cdf
done < points.dat

# Anchor m1 printed by the fam itself in the Q.fam header (same for every
# invocation of this chain; take it from the last run's file).
anchor_m1=$(grep -A1 "# sum rules" Q.fam | tail -1 | awk '{print $NF}')

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# (4) Contour moments with the mocca_tools machinery, and the comparisons:
#       m1  = m1_contour                  vs anchor (fam's analytic EWSR print)
#       chi = 2 * m-1_contour = -S(0)     vs chi_real (w^2 extrapolant)
#     (conventions pinned with an exact separable-residue toy: the contour
#     returns m1_physical and chi/2 for full=False quarter-arc sampling.)
#
cat << EOF > analyse.py
import sys, numpy as np, pandas as pd
sys.path.insert(0, "$mocca_tools/src")
from mocca_tools.fam.sumrules import calc_moment_contour

r_in, r_out = $r_in, $r_out
w_max       = $omega_max
anchor_m1   = $anchor_m1
tol_anchor  = $tol_anchor
tol_static  = $tol_static
expect_mismatch = "$expect_mismatch" == "true"

dat = pd.read_csv("$cdf", sep=r"\s+", names=["omega", "gamma", "iter", "S_complex_re", "S_complex_im", "S_n_p", "S_n_m", "S_p_p", "S_p_m", "S_tot"], usecols=[0, 1, 2, 3, 4])
rho2 = dat.omega**2 + dat.gamma**2

df_A1 = dat[abs(1 - rho2/r_out**2) < 1e-2].sort_values(by="gamma", ascending=True)
df_A2 = dat[abs(1 - rho2/r_in**2)  < 1e-2].sort_values(by="gamma", ascending=False)
df_I1 = dat[(dat.omega == 0) & (dat.gamma > 0) & (dat.gamma < r_out - 1e-3)]
empty = df_A1.iloc[0:0]

m1  = calc_moment_contour(df_A1, df_A2, df_I1, empty, moment= 1, full=False)
mm1 = calc_moment_contour(df_A1, df_A2, df_I1, empty, moment=-1, full=False)
chi_contour = 2.0 * mm1

real = dat[(dat.gamma == 0) & (dat.omega > 0) & (dat.omega <= w_max)]
c = np.polyfit(real.omega**2, real.S_complex_re, 1)
chi_real = -c[1]

rel_anchor = abs(m1 - anchor_m1) / abs(anchor_m1)
rel_static = abs(chi_contour - chi_real) / abs(chi_real)

if expect_mismatch:
    ifail = 0 if (rel_anchor > tol_anchor and rel_static > tol_static) else 1
else:
    ifail = 0 if (rel_anchor < tol_anchor and rel_static < tol_static) else 1

print(f"{anchor_m1} {m1} {rel_anchor} {chi_real} {chi_contour} {rel_static} {ifail}")
EOF

read anchor_p m1_c rel_a chi_r chi_c rel_s ifail <<< $(python3 analyse.py)

if $verbose; then
  echo "----------------------------------------"
  echo "Sum-rule contour check (Q_$l$m):"
  echo "  sampled contour points : $(wc -l < $cdf)"
  echo "  m1  contour            : $m1_c"
  echo "  m1  analytic anchor    : $anchor_p"
  echo "  relative difference    : $rel_a (tolerance $tol_anchor)"
  echo "  chi contour (2*m-1)    : $chi_c"
  echo "  chi real-axis (w^2)    : $chi_r"
  echo "  relative difference    : $rel_s (tolerance $tol_static)"
  if (($ifail == 0)) ; then
    if $expect_mismatch; then
      echo "Result: PASS - sum rules violated beyond tolerance (inconsistent config probed)"
    else
      echo "Result: PASS - contour moments satisfy both sum rules"
    fi
  else
    if $expect_mismatch; then
      echo "Result: FAIL - sum rules satisfied within tolerance (test not sensitive)"
    else
      echo "Result: FAIL - contour moments violate the sum rules"
    fi
  fi
  echo "----------------------------------------"
fi

#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
fail=$(($mocca_check + $fam_check + $ifail))

if (($fail == 0)) ; then
  echo -e "test FAM contour sum-rule check       :\033[1;32m success \033[0m"
else
  echo -e "test FAM contour sum-rule check       :\033[1;31m failed ! exit status : mf = $mocca_check, fam = $fam_check, sumrule = $ifail \033[0m"
fi

exit $fail
