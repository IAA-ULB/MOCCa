#!/bin/bash
#-------------------------------------------------------------------------------
# Benchmark: SCF strategies as a function of the number of states per isospin
# block, on the minimal.sh test case by default (O16, SLy4, spherical, empty
# &pairing, &scfiteration).
#
# Strategies:
#   heavyball      strategy='HEAVYBALL'  (serial default)
#   lobpcg         strategy='LOBPCG', lobpcg_precondition=.false.
#   lobpcg_prec    strategy='LOBPCG'     (kinetic shift-Laplacian precond.)
#
# For every (strategy, state count) the run is repeated REPS times; the solver
# is deterministic (RNG seeded from a call counter), so the SCF trajectory,
# dispersion and hamiltonian-application count are identical between repeats
# and only the wall time fluctuates.
#
# Two reporting modes:
#   - Convergence mode (default, MAXITER=1000): 'Needed N iterations' and the
#     converged energy are extracted.
#   - Fixed-budget mode (MAXITER set to a small value, e.g. 200): no run is
#     expected to converge; the achieved state is reported instead - the
#     initial and final energies, the last per-iteration energy change DE and
#     the average spwf dispersion D2H of the final iteration.
#
# State counts: NWP_LIST/NWN_LIST (comma-separated, same number of entries;
# the i-th run uses nwp=entry_i, nwn=entry_i). Defaults reproduce the O16
# scan 10..30 in steps of 5.
#
# Other system choices via environment variables (defaults in parentheses):
#   NUC      output tag (O16)          NPROT, NNEUT (8, 8)
#   NX, NY, NZ, DX             mesh    (12, 12, 12, 1.0)
#   OSCFREQ                    Nilsson initialization (0.2)
#   MAXITER                    &evolution maxiter (1000)
#
# Results: docs/assets/scf_strategy_benchmark/results_${NUC}.csv
# Plots:   testing/benchmarks/scf_strategy_bench_plots.py <results.csv>
#
# Useage
# ------
#   bash scf_strategy_bench.sh [EXESUFFIX] [REPS]
#
# Dependencies: none
#-------------------------------------------------------------------------------

EXESUFFIX=${1:-NLO}
REPS=${2:-3}
NUC=${NUC:-O16}
NPROT=${NPROT:-8}
NNEUT=${NNEUT:-8}
NX=${NX:-12} ; NY=${NY:-12} ; NZ=${NZ:-12} ; DX=${DX:-1.0}
OSCFREQ=${OSCFREQ:-0.2}
MAXITER=${MAXITER:-1000}
NWP_LIST=${NWP_LIST:-10,15,20,25,30}
NWN_LIST=${NWN_LIST:-10,15,20,25,30}

OUTDIR=$(cd "$(dirname "$0")/../.." && pwd)/docs/assets/scf_strategy_benchmark
EXECDIR=../../exec/
PARAMDIR=../../parameterizations/

export LC_NUMERIC=C

if [ ! -d "work/" ]; then mkdir work; fi
cp $EXECDIR/MOCCa.$EXESUFFIX.exe work/
cp $PARAMDIR/SLy4.param work/
cd work

export OMP_NUM_THREADS=1
if [ "$MAXITER" -lt 1000 ]; then
  echo "strategy,nwp,nwn,reps,walltime_s,E_init,E_final,DE_final,d2h_final,h_apps,tmocca_s,converged" > results.csv
else
  echo "strategy,nwp,nwn,reps,walltime_s,scf_iters,h_apps,tmocca_s,energy" > results.csv
fi

run_one () {
  strat=$1
  nwp=$2
  nwn=$3
  rep=$4
  d=bench_${strat}_${nwp}_${nwn}_${rep}
  mkdir -p $d
  cp MOCCa.$EXESUFFIX.exe SLy4.param $d/
  case $strat in
    heavyball)     evo="strategy='HEAVYBALL'";;
    lobpcg)        evo="strategy='LOBPCG'
lobpcg_precondition=.false.";;
    lobpcg_prec)   evo="strategy='LOBPCG'";;
  esac
  cat <<EOF > $d/mocca.data
&nucleus
neutrons=$NNEUT, protons=$NPROT
/
&mesh
nx=$NX, ny=$NY, nz=$NZ, dx=$DX
/
&func
name_param='SLy4'
/
&pairing
/
&evolution
maxiter=$MAXITER
$evo
/
&scfiteration
/
&wfs
nwn = $nwn, nwp = $nwp
osc_freq = $OSCFREQ, $OSCFREQ, $OSCFREQ
/
&IO
InputFilename='init'
OutputFilename='trash'
/
&MomentParam
/
&Cranking
/
EOF
  cd $d
  start=$(date +%s.%N)
  ./MOCCa.$EXESUFFIX.exe < mocca.data > out.log 2>&1
  rc=$?
  end=$(date +%s.%N)
  wall=$(python3 -c "print(f'{$end-$start:.3f}')")
  tmocca=$(grep -oP '^\s*1 MOCCa\s+\S+\s+\K[0-9.]+' out.log | head -1)
  happs=$(grep -oP 'applications:\s+\K[0-9]+' out.log | head -1)
  if grep -q "^ *E     =" out.log; then
    e_init=$(grep -oP '^\s*E\s+=\s+\K-?[0-9.]+' out.log | head -1)
    e_fin=$(grep -oP '^\s*E\s+=\s+\K-?[0-9.]+' out.log | tail -1)
    de_fin=$(grep -oP 'DE\s+=\s+\K-?[0-9.E+-]+' out.log | tail -1)
    d2h_fin=$(grep -oP 'D2H\s+=\s+\K-?[0-9.E+-]+' out.log | tail -1)
    conv=$(grep -c "Convergence criteria satisfied" out.log)
    cd ..
    echo "$strat,$nwp,$nwn,$rep,$wall,$e_init,$e_fin,$de_fin,$d2h_fin,$happs,$tmocca,$conv" >> results.csv
    echo "$strat nwp=$nwp nwn=$nwn rep=$rep rc=$rc wall=$wall E:$e_init->$e_fin DE=$de_fin D2H=$d2h_fin happs=$happs conv=$conv"
  else
    iters=$(grep -oP 'Needed\s+\K[0-9]+' out.log | head -1)
    energy=$(grep -oP 'Total energy:\s+\K-?[0-9.]+' out.log | tail -1)
    cd ..
    echo "$strat,$nwp,$nwn,$rep,$wall,$iters,$happs,$tmocca,$energy" >> results.csv
    echo "$strat nwp=$nwp nwn=$nwn rep=$rep rc=$rc wall=$wall iters=$iters happs=$happs E=$energy"
  fi
}

IFS=',' read -ra WPLIST <<< "$NWP_LIST"
IFS=',' read -ra WNLIST <<< "$NWN_LIST"
for strat in heavyball lobpcg lobpcg_prec; do
  for i in "${!WPLIST[@]}"; do
    for rep in $(seq $REPS); do
      run_one $strat "${WPLIST[$i]}" "${WNLIST[$i]}" $rep
    done
  done
done

cp results.csv $OUTDIR/results_${NUC}.csv
cd ..
rm -rf work
echo "Results in $OUTDIR/results_${NUC}.csv; plots via scf_strategy_bench_plots.py $OUTDIR/results_${NUC}.csv"
