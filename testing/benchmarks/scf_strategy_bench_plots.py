#!/usr/bin/env python3
# Plots for the SCF-strategy benchmarks (scf_strategy_bench.sh).
#
# Useage: scf_strategy_bench_plots.py [RESULTS.csv]
#
# Two CSV schemas are supported (auto-detected from the header):
#   - Convergence mode: strategy,nwp,nwn,reps,walltime_s,scf_iters,h_apps,...
#     plots: SCF iterations to convergence, wall time, h applications.
#   - Fixed-budget mode: strategy,nwp,nwn,reps,walltime_s,E_init,E_final,
#     DE_final,d2h_final,h_apps,tmocca_s,converged
#     plots: achieved d2h, achieved |DE|, wall time, h applications.
# The PNG files are written next to the CSV; in fixed-budget mode they carry
# the NUC tag of the CSV filename (results_<tag>.csv).

import csv
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else
                      os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                   "../../docs/assets/scf_strategy_benchmark/results_O16.csv"))
OUTDIR = os.path.dirname(CSV)
TAG = os.path.basename(CSV).replace("results_", "").replace(".csv", "")

rows = list(csv.DictReader(open(CSV)))
budget_mode = "d2h_final" in rows[0]

acc = defaultdict(lambda: defaultdict(list))
for r in rows:
    key = (r["strategy"], int(r["nwp"]), int(r["nwn"]))
    acc[key]["wall"].append(float(r["walltime_s"]))
    acc[key]["happs"].append(int(r["h_apps"]))
    if budget_mode:
        acc[key]["d2h"].append(float(r["d2h_final"].replace("E", "e")))
        acc[key]["de"].append(abs(float(r["DE_final"].replace("E", "e"))))
    else:
        acc[key]["iters"].append(int(r["scf_iters"]))

strategies = [
    ("heavyball", "Heavy-ball", "tab:green", "o", "-"),
    ("lobpcg", "LOBPCG", "tab:red", "s", "--"),
    ("lobpcg_prec", "LOBPCG + preconditioner", "tab:blue", "^", "-"),
]
scan = sorted({(nwp, nwn) for (_, nwp, nwn) in acc})

def series(key, field):
    means = [sum(acc[(key, nwp, nwn)][field]) / len(acc[(key, nwp, nwn)][field])
             for (nwp, nwn) in scan]
    lows = [min(acc[(key, nwp, nwn)][field]) for (nwp, nwn) in scan]
    highs = [max(acc[(key, nwp, nwn)][field]) for (nwp, nwn) in scan]
    return means, lows, highs

plt.rcParams.update({"font.size": 11, "figure.dpi": 150})
xticklabels = [f"{nwp}/{nwn}" for (nwp, nwn) in scan]

def plot(field, ylabel, fname, logy=False):
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for s, label, color, marker, ls in strategies:
        if not any((s, nwp, nwn) in acc for (nwp, nwn) in scan):
            continue
        m, lo, hi = series(s, field)
        err_lo = [max(0.0, a - b) for a, b in zip(m, lo)]
        err_hi = [max(0.0, a - b) for a, b in zip(hi, m)]
        ax.errorbar(range(len(scan)), m,
                    yerr=[err_lo, err_hi],
                    color=color, marker=marker, ls=ls, capsize=3,
                    label=label)
    ax.set_xticks(range(len(scan)))
    ax.set_xticklabels(xticklabels)
    ax.set_xlabel(r"States per block $n_{wp}/n_{wn}$ (protons/neutrons)")
    ax.set_ylabel(ylabel)
    if logy:
        ax.set_yscale("log")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    out = os.path.join(OUTDIR, f"{TAG}_{fname}" if budget_mode else fname)
    fig.savefig(out)
    print(out)

if budget_mode:
    plot("d2h", "Achieved average spwf dispersion $d_2h$", "plot_d2h.png", logy=True)
    plot("de", r"Achieved $|$DE$|$ of the last iteration (MeV)", "plot_DE.png", logy=True)
else:
    plot("iters", "SCF iterations to convergence", "plot_iterations.png")
plot("wall", "Wall time (s)", "plot_walltime.png", logy=True)
plot("happs", "Total single-particle hamiltonian applications", "plot_happs.png")
