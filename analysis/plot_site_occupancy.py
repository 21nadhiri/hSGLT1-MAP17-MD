#!/usr/bin/env python3
"""
plot_site_occupancy.py  --  OPTION B: site-centric occupancy vs time.

Reads the cache written by extract_fig_data.py (instant; no trajectories or
mdanalysis env needed).

  python extract_fig_data.py    --stride 2 --cache fig_cache   # slow, via sbatch
  python plot_site_occupancy.py --cache fig_cache              # fast

One row per SITE, coloured by which ion occupies it, plus a "both-loaded" strip.
The strip is the doubly-loaded definition behind Table 2, so this panel is
numerically identical to Table 2 by construction.
"""

import os, glob, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

FIG_TOOL_VERSION = "cache-reader-2026-10-27"   # grep this to confirm you have the new file

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7.5, "axes.labelsize": 8, "axes.titlesize": 8.5,
    "xtick.labelsize": 7, "ytick.labelsize": 6.5, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.0,
    "xtick.major.size": 2.5, "ytick.major.size": 0.0,
    "savefig.dpi": 300, "figure.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
CM = 1 / 2.54
C_EMPTY = "#f2f2f2"; C_NA3 = "#0072B2"; C_NA2 = "#D55E00"; C_OTHER = "#9e9e9e"; C_BOTH = "#2b2b2b"
CODE_COLOR = {0: C_EMPTY, 1: C_NA3, 2: C_NA2, 3: C_OTHER}
PRETTY = {"apo": "apo hSGLT1", "complex": "hSGLT1-MAP17",
          "dapa1": "dapagliflozin-hSGLT1-MAP17", "t1dapa": "dapagliflozin-hSGLT1-MAP17",
          "t395a": "T395A-MAP17"}


def load_system(cache, name, stride):
    rows = []
    for cp in sorted(glob.glob(os.path.join(cache, f"{name}_r*_s{stride}.npz"))):
        z = np.load(cp, allow_pickle=True)
        rep = os.path.basename(cp).split("_r")[1].split("_")[0]
        rows.append(dict(rep=rep, t=z["t"], step=float(z["step"]),
                         c_na3=z["code3"], c_na2=z["code2"], both=z["both"]))
    rows.sort(key=lambda r: r["rep"])
    return rows


def draw_row(ax, y, h, codes, t, step):
    runs = {}
    k, n = 0, len(codes)
    while k < n:
        j = k
        while j < n and codes[j] == codes[k]:
            j += 1
        runs.setdefault(int(codes[k]), []).append((t[k] - step / 2.0, t[j - 1] + step / 2.0 - (t[k] - step / 2.0)))
        k = j
    for code, spans in runs.items():
        if code == 0:
            continue
        ax.broken_barh(spans, (y, h), facecolors=CODE_COLOR[code], edgecolor="none")


def draw_both(ax, y, h, both, t, step):
    runs, k, n = [], 0, len(both)
    while k < n:
        j = k
        while j < n and both[j] == both[k]:
            j += 1
        if both[k]:
            runs.append((t[k] - step / 2.0, t[j - 1] + step / 2.0 - (t[k] - step / 2.0)))
        k = j
    if runs:
        ax.broken_barh(runs, (y, h), facecolors=C_BOTH, edgecolor="none")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default="fig_cache")
    ap.add_argument("--system", nargs="*", default=["apo", "complex", "dapa1", "t395a"])
    ap.add_argument("--stride", type=int, default=2)
    ap.add_argument("--window", type=float, default=float(os.environ.get("MATCH_NS") or 0) or 300.0)
    ap.add_argument("--out", default="fig_site_occupancy")
    a = ap.parse_args()

    data = {}
    for name in a.system:
        rows = load_system(a.cache, name, a.stride)
        if rows:
            data[name] = rows
        else:
            print(f"  no cache for {name} (stride {a.stride}) in {a.cache}/ "
                  f"-- run extract_fig_data.py first")
    if not data:
        print("no cached data found"); return

    nsys = len(data)
    nrep = max(len(v) for v in data.values())
    H_SITE, H_BOTH, GAP = 1.0, 0.5, 0.9
    unit_cm = 0.42
    panel_units = nrep * (2 * H_SITE + H_BOTH + GAP)
    fig_h = nsys * (panel_units * unit_cm + 0.9)
    fig, axes = plt.subplots(nsys, 1, figsize=(18 * CM, fig_h * CM), squeeze=False)
    for pi, (name, reps) in enumerate(data.items()):
        ax = axes[pi][0]
        yticks, ylabels = [], []
        tmax = max(r["t"][-1] for r in reps)
        ytop = 0.0
        for r in reps[::-1]:
            y = ytop
            draw_both(ax, y, H_BOTH, r["both"], r["t"], r["step"])
            yticks.append(y + H_BOTH / 2); ylabels.append("both")
            y += H_BOTH
            draw_row(ax, y, H_SITE, r["c_na2"], r["t"], r["step"])
            yticks.append(y + H_SITE / 2); ylabels.append("Na2")
            y += H_SITE
            draw_row(ax, y, H_SITE, r["c_na3"], r["t"], r["step"])
            yticks.append(y + H_SITE / 2); ylabels.append(f"Na3  (r{r['rep']})")
            y += H_SITE + GAP
            ytop = y
        ax.axvline(a.window, color="0.35", ls="--", lw=0.7)
        ax.set_xlim(-tmax * 0.005, tmax)
        ax.set_ylim(-0.3, ytop)
        ax.set_yticks(yticks); ax.set_yticklabels(ylabels, fontsize=6.5)
        ax.set_title(PRETTY.get(name, name), loc="left", fontsize=8.5)
        if pi == nsys - 1:
            ax.set_xlabel("time (ns)")
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.set_facecolor(C_EMPTY)

    handles = [Patch(facecolor=C_NA3, label="Na3-built ion"),
               Patch(facecolor=C_NA2, label="Na2-built ion"),
               Patch(facecolor=C_OTHER, label="another ion"),
               Patch(facecolor=C_EMPTY, label="site empty"),
               Patch(facecolor=C_BOTH, label="both sites loaded")]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False,
               bbox_to_anchor=(0.5, -0.03))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.out}.{ext}")
    print(f"wrote {a.out}.pdf and {a.out}.png")


if __name__ == "__main__":
    main()