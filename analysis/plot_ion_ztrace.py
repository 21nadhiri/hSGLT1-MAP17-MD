#!/usr/bin/env python3
"""
plot_ion_ztrace.py  --  OPTION A: ion z along the membrane normal vs time.

Reads the cache written by extract_fig_data.py, so it is instant and needs
neither the trajectories nor the mdanalysis env (runs on the login node).
Re-run freely to tweak the figure.

  python extract_fig_data.py --stride 2 --cache fig_cache     # slow, via sbatch
  python plot_ion_ztrace.py  --cache fig_cache                # fast

The field-standard view of spontaneous ion release/relocation in unbiased MD
(KcsA / NaChBac; Zomot 2015; Watanabe 2010; Li & Tajkhorshid 2009). One line per
ion, Na3/Na2 sites as shaded bands, extracellular up, a doubly-loaded strip with
the per-replica % (the Table-2 quantity). Shows co-occupancy, Na3->Na2
relocation, and escape DIRECTION in one panel.
"""

import os, glob, argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe

FIG_TOOL_VERSION = "cache-reader-2026-10-27"   # grep this to confirm you have the new file

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7.5, "axes.labelsize": 8, "axes.titlesize": 8.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "savefig.dpi": 300, "figure.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
CM = 1 / 2.54
C_NA3 = "#0072B2"; C_NA2 = "#D55E00"; B_NA3 = "#9ecae1"; B_NA2 = "#fdbe85"; C_BOTH = "#2b2b2b"
PRETTY = {"apo": "apo hSGLT1", "complex": "hSGLT1-MAP17",
          "dapa1": "dapagliflozin-hSGLT1-MAP17", "t1dapa": "dapagliflozin-hSGLT1-MAP17",
          "t395a": "T395A-MAP17"}
SHORT = {"apo": "apo", "complex": "complex", "dapa1": "+dapa",
         "t1dapa": "+dapa", "t395a": "T395A"}


def load_system(cache, name, stride):
    rows = []
    for cp in sorted(glob.glob(os.path.join(cache, f"{name}_r*_s{stride}.npz"))):
        z = np.load(cp, allow_pickle=True)
        rep = os.path.basename(cp).split("_r")[1].split("_")[0]
        rows.append(dict(rep=rep, t=z["t"], step=float(z["step"]),
                         z3=z["z3"].astype(float),
                         z2=(z["z2"].astype(float) if bool(z["has2"]) else None),
                         c3=float(z["c3"]), c2=float(z["c2"]), both=z["both"],
                         oriented=bool(z["oriented"])))
    rows.sort(key=lambda r: r["rep"])
    return rows


def draw_both_strip(ax, ystrip, h, both, t, step, color=C_BOTH):
    runs, k, n = [], 0, len(both)
    while k < n:
        j = k
        while j < n and both[j] == both[k]:
            j += 1
        if both[k]:
            runs.append((t[k] - step / 2.0, t[j - 1] + step / 2.0 - (t[k] - step / 2.0)))
        k = j
    if runs:
        ax.broken_barh(runs, (ystrip, h), facecolors=color, edgecolor="none", zorder=5)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default="fig_cache")
    ap.add_argument("--system", nargs="*", default=["apo", "complex", "dapa1", "t395a"])
    ap.add_argument("--stride", type=int, default=2)
    ap.add_argument("--window", type=float, default=float(os.environ.get("MATCH_NS") or 0) or 300.0)
    ap.add_argument("--zoom", type=float, nargs=2, default=None,
                    metavar=("LO", "HI"), help="fixed ion-z range (A); default auto from site bands")
    ap.add_argument("--out", default="fig_ion_ztrace")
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

    allc3 = [r["c3"] for reps in data.values() for r in reps if np.isfinite(r["c3"])]
    allc2 = [r["c2"] for reps in data.values() for r in reps if np.isfinite(r["c2"])]
    g3 = float(np.median(allc3)) if allc3 else -3.0
    g2 = float(np.median(allc2)) if allc2 else 3.0
    gw = 1.2
    # FIXED site-zoom range, identical in every panel. The Na2-built ion escapes
    # to bulk (|z| up to ~100 A); here it simply runs off the top (extracellular)
    # or bottom (intracellular) edge -- that IS the escape -- while the site region
    # where Na3->Na2 relocation happens stays legible. Override with --zoom lo hi.
    if a.zoom:
        zlo, zhi = a.zoom
    else:
        zlo, zhi = min(g3, g2) - 8.0, max(g3, g2) + 11.0
    nsys = len(data)
    ncol = max(len(v) for v in data.values())
    fig = plt.figure(figsize=(18 * CM, (3.8 * nsys + 1.0) * CM))
    # reserve a clear band at the bottom for the legend, below the x-axis labels
    leg_frac = 1.0 / (3.8 * nsys + 1.0)
    outer = fig.add_gridspec(nsys, ncol, hspace=0.55, wspace=0.2,
                             left=0.085, right=0.985, top=0.955,
                             bottom=leg_frac + 0.055)
    for ri, (name, reps) in enumerate(data.items()):
        for ci in range(ncol):
            if ci >= len(reps):
                continue
            r = reps[ci]
            inner = outer[ri, ci].subgridspec(2, 1, height_ratios=[6, 0.8], hspace=0.06)
            axT = fig.add_subplot(inner[0])
            axS = fig.add_subplot(inner[1], sharex=axT)
            # trace axes: bulk zones (top/bottom), site bands, window, ions
            axT.axhspan(zhi - 2.3, zhi, color="0.93", lw=0, zorder=0)
            axT.axhspan(zlo, zlo + 2.0, color="0.965", lw=0, zorder=0)
            axT.axhspan(g3 - gw, g3 + gw, color=B_NA3, alpha=0.6, lw=0, zorder=0.5)
            axT.axhspan(g2 - gw, g2 + gw, color=B_NA2, alpha=0.6, lw=0, zorder=0.5)
            axT.axvline(a.window, color="0.35", ls="--", lw=0.7, zorder=1)
            if r["z2"] is not None:
                axT.plot(r["t"], r["z2"], color=C_NA2, lw=0.5, zorder=3)
            axT.plot(r["t"], r["z3"], color=C_NA3, lw=0.6, zorder=4)
            axT.set_ylim(zlo, zhi)
            axT.set_xlim(r["t"][0], r["t"][-1])
            # doubly-loaded fraction over the matched window, shown in the
            # panel title so it never sits on the strip's own data: a gap in
            # the strip is real signal and must not read as a label backdrop
            win = r["t"] <= a.window
            pct = 100.0 * (r["both"][win].mean() if win.any() else float("nan"))
            # the strip is a strided series, so claim no more precision than
            # it carries, and never round a value that is neither 0 nor 100
            # into a bare 0% or 100%; Table 3 holds full-resolution values
            if not np.isfinite(pct):
                lab = "n/a"
            elif pct >= 100.0:
                lab = "100%"
            elif pct <= 0.0:
                lab = "0%"
            elif round(pct) >= 100:
                lab = ">99%"
            elif round(pct) <= 0:
                lab = "<1%"
            else:
                lab = f"{round(pct):.0f}%"
            axT.set_title(f"r{r['rep']}", fontsize=7.5, pad=2)
            axT.tick_params(labelbottom=False)
            for s in ("top", "right"):
                axT.spines[s].set_visible(False)
            if ci == 0:
                axT.set_ylabel(f"{SHORT.get(name, name)}\nion z (" + r"$\mathrm{\AA}$)")
            if ci == 0 and r["oriented"]:
                axT.text(0.015, 0.97, "extracellular", transform=axT.transAxes,
                         va="top", ha="left", fontsize=5.5, color="0.45")
                axT.text(0.015, 0.03, "intracellular", transform=axT.transAxes,
                         va="bottom", ha="left", fontsize=5.5, color="0.45")
            # strip axes: doubly-loaded + per-replica %
            draw_both_strip(axS, 0.0, 1.0, r["both"], r["t"], r["step"])
            axS.set_ylim(0, 1)
            axS.set_xlim(r["t"][0], r["t"][-1])
            axS.set_yticks([])
            # bare label, no backdrop: colour it against whatever lies under
            # the right end of the strip, with a thin contrasting outline so
            # it still reads where the glyphs straddle the bar's edge
            bth = np.asarray(r["both"], dtype=bool)
            tail = bth[int(0.82 * len(bth)):]
            on_bar = bool(tail.mean() > 0.6) if tail.size else False
            axS.text(0.985, 0.5, f"both {lab}", transform=axS.transAxes,
                     va="center", ha="right", fontsize=5.5, zorder=6,
                     color=("white" if on_bar else C_BOTH),
                     path_effects=[pe.withStroke(
                         linewidth=1.1,
                         foreground=(C_BOTH if on_bar else "white"))])
            for s in ("top", "right", "left"):
                axS.spines[s].set_visible(False)
            if ci == 0:
                axS.set_ylabel("both ", fontsize=5.5, rotation=0, ha="right", va="center")
            if ri == nsys - 1:
                axS.set_xlabel("time (ns)")

    handles = [Line2D([0], [0], color=C_NA3, lw=1.4, label="Na3-built ion"),
               Line2D([0], [0], color=C_NA2, lw=1.4, label="Na2-built ion"),
               Patch(facecolor=B_NA3, alpha=0.55, label="Na3 site"),
               Patch(facecolor=B_NA2, alpha=0.55, label="Na2 site"),
               Patch(facecolor=C_BOTH, label="doubly-loaded"),
               Line2D([0], [0], color="0.35", ls="--", lw=0.8, label=f"{a.window:g} ns window")]
    fig.legend(handles=handles, loc="lower center", ncol=6, frameon=False,
               bbox_to_anchor=(0.5, leg_frac * 0.12))
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.out}.{ext}")
    print(f"wrote {a.out}.pdf and {a.out}.png")


if __name__ == "__main__":
    main()