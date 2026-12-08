#!/bin/bash
#-------------------------------------------------------------------------------
# Benchmark: SCF strategies on the minimal.sh test case (O16, SLy4, 12^3 mesh,
# spherical, empty &pairing, &scfiteration) as a function of the number of
# states per isospin block.
#
# Strategies:
#   heavyball      strategy='HEAVYBALL'  (serial default)
#   lobpcg         strategy='LOBPCG', lobpcg_precondition=.false.
#   lobpcg_prec    strategy='LOBPCG'     (kinetic shift-Laplacian precond.)
#
# For every (strategy, state count) the run is repeated REPS times; the solver
# is deterministic (RNG seeded from a call counter), so SCF iterations and
# single-particle hamiltonian applications are identical between repeats and
# only the wall time fluctuates.
#
# Results: docs/assets/scf_strategy_benchmark/results.csv
# Plots:   testing/benchmarks/scf_strategy_bench_plots.py
#
# Useage
# ------
#   bash scf_strategy_bench.sh [EXESUFFIX] [REPS]
#
# Dependencies: none
#-------------------------------------------------------------------------------

REPS=${2:-3}
STATES="10 15 20 25 30"
OUTDIR=../../docs/assets/scf_strategy_benchmark
EXECDIR=../../exec/
PARAMDIR=../../parameterizations/
EXESUFFIX=${1:-NLO}

export LC_NUMERIC=C

if [ ! -d "work/" ]; then mkdir work; fi
cp $EXECDIR/MOCCa.$EXESUFFIX.exe work/
cp $PARAMDIR/SLy4.param work/
cd work

export OMP_NUM_THREADS=1
echo "strategy,nst,reps,walltime_s,scf_iters,h_apps,tmocca_s,energy" > results.csv

run_one () {
  strat=$1
  n=$2
  rep=$3
  d=bench_${strat}_${n}_${rep}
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
neutrons=8, protons=8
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
$evo
/
&scfiteration
/
&wfs
nwn = $n, nwp = $n
osc_freq = 0.2, 0.2, 0.2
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
  iters=$(grep -oP 'Needed\s+\K[0-9]+' out.log | head -1)
  happs=$(grep -oP 'applications:\s+\K[0-9]+' out.log | head -1)
  tmocca=$(grep -oP '^\s*1 MOCCa\s+\S+\s+\K[0-9.]+' out.log | head -1)
  energy=$(grep -oP 'Total energy:\s+\K-?[0-9.]+' out.log | tail -1)
  cd ..
  echo "$strat,$n,$rep,$wall,$iters,$happs,$tmocca,$energy" >> results.csv
  echo "$strat n=$n rep=$rep rc=$rc wall=$wall iters=$iters happs=$happs E=$energy"
}

for strat in heavyball lobpcg lobpcg_prec; do
  for n in $STATES; do
    for rep in $(seq $REPS); do
      run_one $strat $n $rep
    done
  done
done

cp results.csv $OUTDIR/results.csv
cd ..
rm -rf work
echo "Results in $OUTDIR/results.csv; plots via scf_strategy_bench_plots.py"
