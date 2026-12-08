#!/usr/bin/env python3
# Plots for the SCF-strategy benchmark (scf_strategy_bench.sh): SCF
# iterations to convergence, wall time and total single-particle hamiltonian
# applications as a function of the number of states per isospin block.
# Reads docs/assets/scf_strategy_benchmark/results.csv and writes the three
# plot_*.png files next to it.

import csv
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "../../docs/assets/scf_strategy_benchmark/results.csv")
OUTDIR = os.path.dirname(os.path.abspath(CSV))

rows = list(csv.DictReader(open(CSV)))
acc = defaultdict(lambda: defaultdict(list))
for r in rows:
    acc[(r["strategy"], int(r["nst"]))]["wall"].append(float(r["walltime_s"]))
    acc[(r["strategy"], int(r["nst"]))]["iters"].append(int(r["scf_iters"]))
    acc[(r["strategy"], int(r["nst"]))]["happs"].append(int(r["h_apps"]))

strategies = [
    ("heavyball", "Heavy-ball", "tab:green", "o", "-"),
    ("lobpcg", "LOBPCG", "tab:red", "s", "--"),
    ("lobpcg_prec", "LOBPCG + preconditioner", "tab:blue", "^", "-"),
]
nvals = sorted({int(r["nst"]) for r in rows})

def series(key, field):
    means = [sum(acc[(key, n)][field]) / len(acc[(key, n)][field]) for n in nvals]
    lows = [min(acc[(key, n)][field]) for n in nvals]
    highs = [max(acc[(key, n)][field]) for n in nvals]
    return means, lows, highs

plt.rcParams.update({"font.size": 11, "figure.dpi": 150})

def plot(field, ylabel, fname, logy=False):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for s, label, color, marker, ls in strategies:
        if not any((s, n) in acc for n in nvals):
            continue
        m, lo, hi = series(s, field)
        ax.errorbar(nvals, m, yerr=[list(map(lambda a, b: a - b, m, lo)),
                                   list(map(lambda a, b: a - b, hi, m))],
                    color=color, marker=marker, ls=ls, capsize=3,
                    label=label)
    ax.set_xticks(nvals)
    ax.set_xlabel("States per isospin block $n_{wn}=n_{wp}$")
    ax.set_ylabel(ylabel)
    if logy:
        ax.set_yscale("log")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(OUTDIR, fname))
    print(os.path.join(OUTDIR, fname))

plot("iters", "SCF iterations to convergence", "plot_iterations.png")
plot("wall", "Wall time (s)", "plot_walltime.png", logy=True)
plot("happs", "Total single-particle hamiltonian applications", "plot_happs.png")
