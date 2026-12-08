#!/usr/bin/env python3
"""
na3_na2_itinerary.py

Two jobs in one pass, for the retention-kinetics reframing:

  1. FATE OF BOTH IONS.  Follows SOD 901 (built at Na2) and SOD 902 (built at
     Na3) over the FULL trajectory and classifies each per frame as
     NA3 / NA2 / PROT / BULK.  This answers the open question: if 902 ends up
     at Na2, where did 901 go?  Prints per-window fractions for both ions.

  2. EXTENDED ITINERARY FIGURE.  Redraws the Fig-3A timeline but over the WHOLE
     trajectory instead of the matched window (300 ns; MATCH_NS overrides), with both ions on
     separate rows and a dashed line at the window end marking where the published
     analysis stopped.  This shows the Na3 -> Na2 relocation and its MAP17 /
     inhibitor dependence directly, turning the late-window objection into the
     figure that answers it.

Colours match the manuscript Fig 3A:
    blue = Na3 site, orange = Na2 site, light grey = protein-bound (no site),
    dark grey = bulk.

Run (headless on WCSS):
    mamba activate mdanalysis
    python na3_na2_itinerary.py            # apo, complex, dapa, t395a
    python na3_na2_itinerary.py complex    # one system

Outputs: fig3_extended_itinerary.png (300 dpi) and .pdf, plus the fate table
to stdout.
"""

import os
import sys
import glob
import numpy as np
import MDAnalysis as mda

_W = float(os.environ.get("MATCH_NS") or 0) or 300.0   # matched window (ns); MATCH_NS overrides
from MDAnalysis.lib.distances import distance_array

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

BASE = os.environ.get("SGLT_MD_ROOT", "/path/to/trajectories")
RC = 3.13
MIN_RES = 2
BULK_R = 6.0
STRIDE = 10          # 1 ns

DIR_MAP = {"SGLT1R": "apo", "SGLT17R": "complex", "T395A": "t395a",
           "t1dapa": "dapa"}
NO_THR395 = {"t395a"}
DEFAULT = ["apo", "complex", "dapa", "t395a"]
LABELS = {"apo": "apo hSGLT1", "complex": "hSGLT1-MAP17",
          "dapa": "dapagliflozin-hSGLT1-MAP17", "t395a": "T395A-MAP17"}

STATE_COL = {"NA3": "#2166ac", "NA2": "#d6792a",
             "PROT": "#c6c6c6", "BULK": "#4d4d4d"}
STATE_I = {"NA3": 0, "NA2": 1, "PROT": 2, "BULK": 3}


def excluded(p):
    low = p.replace("\\", "/").lower()
    return "/meta/" in low or os.path.basename(low).startswith("step6")


def discover():
    inv = {}
    for psf in sorted(glob.glob(os.path.join(BASE, "**", "step5_input.psf"),
                                recursive=True)):
        if excluded(psf):
            continue
        top = os.path.relpath(psf, BASE).split(os.sep)[0]
        if top not in DIR_MAP:
            continue
        name, d = DIR_MAP[top], os.path.dirname(psf)
        dcds = [x for x in glob.glob(os.path.join(d, "**", "*.dcd"),
                                     recursive=True)
                if not excluded(x) and "pro" in os.path.basename(x).lower()]
        byrep = {}
        for x in sorted(dcds):
            rel = os.path.relpath(x, d).lower()
            r = next((i for i in (1, 2, 3)
                      if f"replica{i}" in rel or f"/r{i}/" in f"/{rel}"), 1)
            byrep.setdefault(r, []).append(x)
        inv[name] = {r: (psf, sorted(v)) for r, v in byrep.items()}
    return inv


def pick_seg(u):
    for s in sorted({a.segid for a in u.atoms if a.segid}):
        if (len(u.select_atoms(f"segid {s} and resid 204")) and
                len(u.select_atoms(f"segid {s} and resid 396"))):
            return s
    return "PROA"


def classify(p, na3, na2, prot, box):
    if sum(1 for m in na3
           if distance_array(p, m.positions, box=box).min() < RC) >= MIN_RES:
        return "NA3"
    if sum(1 for m in na2
           if distance_array(p, m.positions, box=box).min() < RC) >= MIN_RES:
        return "NA2"
    if distance_array(p, prot.positions, box=box).min() < BULK_R:
        return "PROT"
    return "BULK"


def analyse(name, r, psf, dcds):
    u = mda.Universe(psf, dcds)
    seg = pick_seg(u)
    m3 = [f"segid {seg} and resid 204 and name OD1 OD2",
          f"segid {seg} and resid 396 and name OG"]
    if name not in NO_THR395:
        m3.insert(1, f"segid {seg} and resid 395 and name OG1")
    na3 = [x for x in (u.select_atoms(s) for s in m3) if len(x)]
    na2 = [x for x in (u.select_atoms(
        f"segid {seg} and resid {rr} and name {aa}")
        for rr, aa in ((76, "O"), (79, "O"), (389, "O"),
                       (392, "OG"), (393, "OG"))) if len(x)]
    prot = u.select_atoms(f"segid {seg} and protein and not name H*")
    i902 = u.select_atoms("resname SOD and resid 902")
    i901 = u.select_atoms("resname SOD and resid 901")

    t, s902, s901 = [], [], []
    n = len(u.trajectory)
    for ts in u.trajectory[:n:STRIDE]:
        box = ts.dimensions
        t.append(ts.frame * 0.1)
        s902.append(classify(i902.positions[:1], na3, na2, prot, box)
                    if len(i902) else "BULK")
        s901.append(classify(i901.positions[:1], na3, na2, prot, box)
                    if len(i901) else "BULK")
    return np.array(t), s901, s902


def fate_table(name, r, t, s901, s902):
    s901, s902 = np.array(s901), np.array(s902)
    edges = [(0, _W), (_W, 500), (500, 800), (800, 1000)]
    for tag, st in (("901 (Na2-built)", s901), ("902 (Na3-built)", s902)):
        row = f"  {name:<9} r{r}  SOD{tag:<16}"
        for a, b in edges:
            if a >= t[-1]:
                continue
            k = (t >= a) & (t < b)
            if k.sum():
                dom = max(("NA3", "NA2", "PROT", "BULK"),
                          key=lambda s: (st[k] == s).mean())
                row += f"{dom}:{100*(st[k]==dom).mean():3.0f}%  "
        print(row)


def runs(states, times):
    out, cur, t0 = [], states[0], times[0]
    for s, tt in zip(states[1:], times[1:]):
        if s != cur:
            out.append((cur, t0, tt))
            cur, t0 = s, tt
    out.append((cur, t0, times[-1]))
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    order = [a for a in args if a in DIR_MAP.values()] or DEFAULT
    inv = discover()

    data = {}
    print("=" * 78)
    print("ION FATE - both site ions, full trajectory, dominant state per window")
    print("=" * 78)
    for s in order:
        if s not in inv:
            continue
        data[s] = {}
        for r in sorted(inv[s]):
            psf, dcds = inv[s][r]
            try:
                t, s901, s902 = analyse(s, r, psf, dcds)
                data[s][r] = (t, s901, s902)
                fate_table(s, r, t, s901, s902)
            except Exception as e:
                print(f"  [{s} r{r}] FAILED: {e}")

    # ---- figure ----
    systems = [s for s in order if data.get(s)]
    fig, axes = plt.subplots(len(systems), 1,
                             figsize=(9, 2.1 * len(systems)), squeeze=False)
    axes = axes[:, 0]
    for ax, s in zip(axes, systems):
        reps = sorted(data[s])
        ylabels, y = [], 0
        tmax = max(data[s][r][0][-1] for r in reps)
        for r in reps:
            t, s901, s902 = data[s][r]
            for st, lab in ((s902, f"r{r} Na3-built"),
                            (s901, f"r{r} Na2-built")):
                for state, a, b in runs(st, list(t)):
                    ax.broken_barh([(a, b - a)], (y - 0.4, 0.8),
                                   facecolors=STATE_COL[state])
                ylabels.append(lab)
                y += 1
            y += 0.4
        ax.axvline(_W, ls="--", lw=1.0, color="black", alpha=0.6)
        ax.set_yticks(range(len(ylabels)))
        ax.set_yticklabels(ylabels, fontsize=7)
        ax.set_ylim(-0.8, len(ylabels) - 0.2 + 0.4 * len(reps))
        ax.set_xlim(0, tmax)
        ax.set_xlabel("time (ns)", fontsize=8)
        ax.set_title(LABELS.get(s, s), fontsize=9, loc="left")
        ax.tick_params(labelsize=7)
        ax.invert_yaxis()

    handles = [Patch(fc=STATE_COL[k], label=lab) for k, lab in
               (("NA3", "Na3 site"), ("NA2", "Na2 site"),
                ("PROT", "protein-bound, no site"), ("BULK", "bulk"))]
    handles.append(plt.Line2D([0], [0], ls="--", color="black",
                              label=f"{_W:g} ns matched window"))
    fig.legend(handles=handles, loc="upper center", ncol=5,
               fontsize=7, frameon=False, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    for ext in ("png", "pdf"):
        fig.savefig(f"fig3_extended_itinerary.{ext}", dpi=300,
                    bbox_inches="tight")
    print("\nWrote fig3_extended_itinerary.png / .pdf")
    print(f"Dashed line = {_W:g} ns matched window. Na3-built ion (902) turning "
          "from blue to orange is the Na3 -> Na2 relocation; compare its "
          "timing across systems.")


if __name__ == "__main__":
    main()
