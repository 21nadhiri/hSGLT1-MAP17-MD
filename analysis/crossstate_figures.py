#!/usr/bin/env python3
"""
crossstate_figures.py -- publication-quality figures from crossstate_analysis.py outputs.

Reads, from a results directory, for each system:
    {system}_rmsf.csv              (resid, rmsf_mean_A, rmsf_sd_A, rmsf_rN_A...)
    {system}_r*_crossstate.csv     (t_ns, rmsd_<ref>_A..., <gate>_A..., [el5c_saltbridge_A])
    {system}_crossstate.json       (across-replica means + SEM)
and writes vector PDF + 300-dpi PNG. This is PLOTTING ONLY -- no re-analysis, so it never
changes a number; it visualises exactly what the analysis wrote.

    python crossstate_figures.py --results crossstate_results --systems inward occluded t395a

Design (publication / colour-blind safe):
  * Okabe & Ito (2008) qualitative palette, assigned in fixed order, never cycled.
  * one y-axis per panel; every series has a legend entry or a direct label.
  * thin lines (1.2 pt), light recessive grid, error bars = SEM across replicas (n=3, t).
  * each figure saved as .pdf (vector, for the thesis/paper) and .png (300 dpi, for slides).
Figures are only drawn from data that is present: the EL5c panel appears only when the
crossstate CSVs carry an 'el5c_saltbridge_A' column.
"""
import os
import sys
import csv
import glob
import json
import argparse
import numpy as np

# Okabe-Ito colour-blind-safe qualitative palette (fixed order)
OKABE = ["#000000", "#E69F00", "#56B4E9", "#009E73",
         "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]
REP_COLORS = [OKABE[5], OKABE[1], OKABE[3]]      # r1 blue, r2 orange, r3 green
STATE_COLORS = {"outward": OKABE[6], "occluded": OKABE[5],
                "inward": OKABE[2], "t395a": OKABE[3]}
SALT_BRIDGE_CUTOFF = 4.0

# functional residues to mark on the RMSF trace (hSGLT1 numbering)
LANDMARKS = {
    "Na3 (D204/T395/S396)": [204, 395, 396],
    "Na2 (A76/I79/S389/S393)": [76, 79, 389, 393],
    "EL5c (R267/D268)": [267, 268],
    "outer gate (F453/Q457/I98/F101)": [98, 101, 453, 457],
}


def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 9, "font.family": "sans-serif", "axes.linewidth": 0.8,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "figure.dpi": 120,
    })
    return plt


def _read_csv(path):
    with open(path) as f:
        r = csv.DictReader(f)
        rows = list(r)
        return r.fieldnames, rows


def _col(rows, name):
    return np.array([float(x[name]) for x in rows])


def _save(fig, outdir, stem):
    for ext in ("pdf", "png"):
        p = os.path.join(outdir, f"{stem}.{ext}")
        fig.savefig(p, bbox_inches="tight", dpi=300)
    return os.path.join(outdir, f"{stem}.pdf")


def fig_rmsf(plt, results, system, outdir):
    path = os.path.join(results, f"{system}_rmsf.csv")
    if not os.path.exists(path):
        return None
    _, rows = _read_csv(path)
    resid0 = _col(rows, "resid").astype(int)
    mean0 = _col(rows, "rmsf_mean_A")
    rep_cols = [c for c in rows[0] if c.startswith("rmsf_r") and c.endswith("_A")]
    reps0 = np.vstack([_col(rows, c) for c in rep_cols]) if rep_cols else None
    # place values on a GAPPED full-range axis so unmodeled loops break the line
    # (NaN) instead of being drawn as a straight interpolation across the gap.
    resid = np.arange(int(resid0.min()), int(resid0.max()) + 1)
    pos = {r: i for i, r in enumerate(resid)}
    mean = np.full(resid.shape, np.nan)
    for r, v in zip(resid0, mean0):
        mean[pos[int(r)]] = v
    reps = None
    if reps0 is not None:
        reps = np.full((reps0.shape[0], resid.size), np.nan)
        for j, r in enumerate(resid0):
            reps[:, pos[int(r)]] = reps0[:, j]
    fig, ax = plt.subplots(figsize=(7.2, 2.8))
    if reps is not None and reps.shape[0] > 1:
        ax.fill_between(resid, reps.min(0), reps.max(0), color="0.8", lw=0,
                        label="replica min-max")
    ax.plot(resid, mean, color=OKABE[0], lw=1.2, label="mean (n=%d)" %
            (reps.shape[0] if reps is not None else 1))
    ymax = float(np.nanmax(mean)) * 1.15
    for i, (lab, res) in enumerate(LANDMARKS.items()):
        xs = [r for r in res if r in set(int(x) for x in resid0)]
        if xs:
            ax.plot(xs, [ymax * 0.97] * len(xs), marker="v", ls="none",
                    ms=4, color=OKABE[(i % 6) + 1], label=lab)
    ax.set_xlabel("residue number"); ax.set_ylabel(r"C$\alpha$ RMSF ($\mathrm{\AA}$)")
    ax.set_ylim(0, ymax); ax.set_title(f"{system}: per-residue flexibility", loc="left")
    ax.grid(axis="y", color="0.9", lw=0.6)
    ax.legend(ncol=2, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.28))
    return _save(fig, outdir, f"{system}_rmsf")


def fig_el5c(plt, results, system, outdir):
    csvs = sorted(glob.glob(os.path.join(results, f"{system}_r*_crossstate.csv")))
    series = []
    for p in csvs:
        cols, rows = _read_csv(p)
        if "el5c_saltbridge_A" not in cols:
            return None
        series.append((_col(rows, "t_ns"), _col(rows, "el5c_saltbridge_A")))
    if not series:
        return None
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    for i, (t, d) in enumerate(series):
        formed = 100 * float(np.mean(d < SALT_BRIDGE_CUTOFF))
        ax.plot(t, d, lw=1.0, color=REP_COLORS[i % 3],
                label=f"r{i+1} (formed {formed:.0f}%)")
    ax.axhline(SALT_BRIDGE_CUTOFF, ls="--", lw=0.9, color="0.4",
               label=f"salt-bridge cutoff {SALT_BRIDGE_CUTOFF:g} $\\mathrm{{\\AA}}$")
    ax.set_xlabel("time (ns)")
    ax.set_ylabel(r"Asp268(O$\delta$)-Arg267(N) min distance ($\mathrm{\AA}$)")
    ax.set_title(f"{system}: EL5c selectivity salt bridge", loc="left")
    ax.grid(axis="y", color="0.9", lw=0.6); ax.legend(fontsize=7)
    return _save(fig, outdir, f"{system}_el5c_saltbridge")


def fig_rmsd_bars(plt, results, systems, outdir):
    data = {}
    for s in systems:
        jp = os.path.join(results, f"{s}_crossstate.json")
        if not os.path.exists(jp):
            continue
        j = json.load(open(jp))
        rr = j.get("across_replicas", {}).get("rmsd_ref", {})
        if rr:
            data[s] = {k: (v["mean"], v["sem"]) for k, v in rr.items()}
    if not data:
        return None
    refs = list(next(iter(data.values())).keys())
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    x = np.arange(len(data)); w = 0.8 / max(1, len(refs))
    for i, ref in enumerate(refs):
        m = [data[s][ref][0] for s in data]; e = [data[s][ref][1] for s in data]
        ax.bar(x + i * w, m, w, yerr=e, capsize=2.5, color=STATE_COLORS.get(ref, OKABE[i + 1]),
               label=f"to {ref}", error_kw=dict(lw=0.8))
    ax.set_xticks(x + w * (len(refs) - 1) / 2); ax.set_xticklabels(list(data))
    ax.set_ylabel(r"RMSD to reference ($\mathrm{\AA}$)")
    ax.set_title("Cross-state RMSD-to-endpoint (mean $\\pm$ SEM, n=3)", loc="left")
    ax.grid(axis="y", color="0.9", lw=0.6); ax.legend(fontsize=7)
    return _save(fig, outdir, "rmsd_to_endpoint")


def fig_gate_bars(plt, results, systems, outdir):
    data = {}
    for s in systems:
        jp = os.path.join(results, f"{s}_crossstate.json")
        if not os.path.exists(jp):
            continue
        g = json.load(open(jp)).get("across_replicas", {}).get("gate", {})
        if g:
            data[s] = {k: (v["mean"], v["sem"]) for k, v in g.items()}
    if not data:
        return None
    gates = list(next(iter(data.values())).keys())
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    x = np.arange(len(data)); w = 0.8 / max(1, len(gates))
    for i, gt in enumerate(gates):
        m = [data[s][gt][0] for s in data]; e = [data[s][gt][1] for s in data]
        ax.bar(x + i * w, m, w, yerr=e, capsize=2.5, color=OKABE[i + 1],
               label=gt, error_kw=dict(lw=0.8))
    ax.set_xticks(x + w * (len(gates) - 1) / 2); ax.set_xticklabels(list(data))
    ax.set_ylabel(r"gate CV: COM-COM distance ($\mathrm{\AA}$)")
    ax.set_title("Gate collective variables (mean $\\pm$ SEM, n=3)", loc="left")
    ax.grid(axis="y", color="0.9", lw=0.6); ax.legend(fontsize=7)
    return _save(fig, outdir, "gate_cvs")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default="crossstate_results")
    ap.add_argument("--systems", nargs="+", required=True)
    ap.add_argument("--out", default=None, help="output dir (default: --results)")
    a = ap.parse_args()
    outdir = a.out or a.results
    os.makedirs(outdir, exist_ok=True)
    plt = _mpl()
    made = []
    for s in a.systems:
        for fn in (fig_rmsf, fig_el5c):
            p = fn(plt, a.results, s, outdir)
            if p:
                made.append(p)
    for fn in (fig_rmsd_bars, fig_gate_bars):
        p = fn(plt, a.results, a.systems, outdir)
        if p:
            made.append(p)
    print("wrote:")
    for p in made:
        print("  ", p, "(+ .png)")
    if not made:
        print("  (nothing -- check --results path and that the CSV/JSON files exist)")


if __name__ == "__main__":
    main()
