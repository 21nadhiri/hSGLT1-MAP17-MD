#!/usr/bin/env python3
"""
thr395_rotamer_full.py -- Thr395 chi1 rotamer and OG1-Na3 distance over the
FULL trajectory, in the layout of the published figure.

WHY THIS EXISTS

The manuscript's Thr395 figure covers three systems (apo hSGLT1, hSGLT1-MAP17,
dapagliflozin-hSGLT1-MAP17) over the matched analysis window (300 ns; MATCH_NS overrides). Because
that window is a fifth of the apo and complex trajectories, a referee can
reasonably ask whether the rotamer assignment survives the full production run.

This script redraws exactly that figure over the full trajectory and prints the
full-window and matched-window populations side by side, with an explicit
per-replica verdict on whether the dominant rotamer changed.

LAYOUT (matches the published figure)

  columns = systems      apo hSGLT1 | hSGLT1-MAP17 | dapa-hSGLT1-MAP17
  rows    = replicas     r1 / r2 / r3
  each cell, upper      Thr395 chi1 (mod 360), sectors shaded and labelled
  each cell, lower      Thr395 OG1 to the ion occupying Na3, with rc = 3.13 A
  dashed vertical       MATCHED_NS, where the published window ended

ROTAMER CONVENTION

chi1 for threonine is N-CA-CB-OG1, displayed mod 360 as in the published
figure, with the staggered sectors

    p   0   <= chi1 < 120
    t   120 <= chi1 < 240
    m   240 <= chi1 < 360

This binning is identical to the +/-180 form used in paper1_analysis.py
(p [0,120), m [-120,0), t otherwise); only the display convention differs.
Sector definitions follow the Richardson rotamer libraries:
  Lovell, Word, Richardson & Richardson, Proteins 40:389-408 (2000)
  Hintze, Lewis, Richardson & Richardson, Proteins 84:1177-1189 (2016)
    doi:10.1002/prot.25039  -- the current MolProbity/PHENIX library

Na3 OCCUPANCY (for the OG1 distance panel)

An Na+ ion occupies Na3 when it lies within rc = 3.13 A of marker atoms
belonging to at least min_res = 2 distinct marker residues, the manuscript
definition. hSGLT1 markers are Asp204 OD1/OD2, Thr395 OG1 and Ser396 OG.
Because min_res = 2, an ion can qualify through Asp204 and Ser396 without
Thr395, which is exactly the apo case the figure is built to show: Na3
occupied while OG1 sits well outside the shell.

Frames with no ion in Na3 leave a gap in the distance trace, as in the
published figure.

dihedral, chi_sector and circ_mean_deg are copied verbatim from
paper1_analysis.py so values are bit-identical to the published pipeline.

SKIPPED

  t395a   Thr395 is alanine; no OG1, no chi1.
  dapa2   hSGLT2 carries alanine at the equivalent position.
Both are reported, not silently dropped.

SEGID TRAP

In dapa1 the transporter spans PROA/PROB/PROC and the residue of interest is
not in PROA. Every protein segment is searched; ambiguity or absence fails
loudly rather than returning an empty selection.

USAGE

    mamba activate mdanalysis

    python thr395_rotamer_full.py --stride 10      # fast sanity pass first
    python thr395_rotamer_full.py                  # full run
    python thr395_rotamer_full.py --systems apo complex dapa1 occluded inward

OUTPUT (into --out, default thr395_rotamer/)

    thr395_rotamer_full.png        the figure, full trajectory
    thr395_rotamer_matched.png     the same figure cropped to MATCHED_NS
    rotamer_overview.png           stacked p/t/m bars, every replica
    thr395_rotamer_summary.csv     one row per system/replica, full vs matched
    thr395_rotamer.json            every number, machine readable
    chi1_<system>_r<N>.csv         per-frame time, chi1, OG1-Na3 distance
"""

import os
import sys
import json
import glob
import argparse
import re

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array


# =====================================================================
# Verbatim from paper1_analysis.py. Do not "improve" these: the point is
# that this script reproduces the published pipeline exactly.
# =====================================================================
def dihedral(p0, p1, p2, p3):
    b0 = p0 - p1
    b1 = (p2 - p1) / np.linalg.norm(p2 - p1)
    b2 = p3 - p2
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def chi_sector(c):
    """Staggered sectors, no library modal values needed:
    p [0,120), m [-120,0), t otherwise."""
    if 0.0 <= c < 120.0:
        return "p"
    if -120.0 <= c < 0.0:
        return "m"
    return "t"


def circ_mean_deg(x):
    r = np.radians(np.asarray(x, float))
    return float(np.degrees(np.arctan2(np.sin(r).mean(), np.cos(r).mean())))


def circ_sd_deg(x):
    """Circular standard deviation in degrees, sqrt(-2 ln R)."""
    r = np.radians(np.asarray(x, float))
    R = np.hypot(np.sin(r).mean(), np.cos(r).mean())
    return float(np.degrees(np.sqrt(-2.0 * np.log(min(max(R, 1e-12), 1.0)))))


def natural_key(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


def expand(patterns, base):
    out = []
    for p in patterns:
        for h in sorted(glob.glob(os.path.join(base, p)), key=natural_key):
            if h not in out:
                out.append(h)
    return out


def sysdir(cfg, name):
    return os.path.join(cfg.get("root", "."), cfg["systems"][name]["dir"])


def find_config(path):
    here = os.path.dirname(os.path.abspath(__file__))
    cands = [path, os.path.join("paper1", path),
             os.path.join(here, path), os.path.join(here, "paper1", path)]
    for c in cands:
        if os.path.isfile(c):
            return c
    sys.exit("could not find %s. Tried:\n  %s\nPass the full path with --config."
             % (path, "\n  ".join(cands)))


# =====================================================================
RESID = 395
MATCHED_NS = float(os.environ.get("MATCH_NS") or 0) or 300.0   # matched window (ns); MATCH_NS overrides
SECTORS = ("p", "t", "m")

# the three systems of the published figure, in its column order
DEFAULT_SYSTEMS = ["apo", "complex", "dapa1"]
PRETTY = {"apo": "apo hSGLT1", "complex": "hSGLT1-MAP17",
          "dapa1": "dapa-hSGLT1-MAP17", "dapa2": "dapa-hSGLT2-MAP17",
          "occluded": "occluded hSGLT1-MAP17", "inward": "inward hSGLT1-MAP17",
          "t395a": "T395A-MAP17"}

# mod-360 sector spans, as drawn in the published figure
SECTOR_SPAN = {"p": (0, 120), "t": (120, 240), "m": (240, 360)}
SECTOR_COLOR = {"p": "#0072B2", "t": "#E69F00", "m": "#009E73"}   # Okabe-Ito
SECTOR_LABEL = {"p": "p  (gauche+)", "t": "t  (trans)", "m": "m  (gauche-)"}
DIST_COLOR = "#333333"        # deliberately not a sector colour
RC_COLOR = "#D55E00"          # vermilion, so the 3.13 A threshold reads at a glance

# hSGLT1 Na3 markers, from paper1_analysis.py SITES
NA3_MARKERS = [(204, "OD1"), (204, "OD2"), (395, "OG1"), (396, "OG")]


def find_thr395(u):
    """Locate THR 395 across every protein segment."""
    sel = u.select_atoms(f"protein and resid {RESID}")
    if len(sel) == 0:
        raise RuntimeError(f"no protein residue {RESID} in this system")
    thr = [r for r in sel.residues if r.resname == "THR"]
    if not thr:
        names = "/".join(sorted({r.resname for r in sel.residues}))
        segs = "/".join(sorted({r.segid for r in sel.residues}))
        raise RuntimeError(f"residue {RESID} is {names} in segid(s) {segs}, "
                           f"not THR -- no OG1, no chi1")
    if len(thr) > 1:
        raise RuntimeError(f"residue {RESID} THR ambiguous across segids "
                           f"{'/'.join(r.segid for r in thr)}")
    res = thr[0]
    atoms = {}
    for n in ("N", "CA", "CB", "OG1"):
        a = res.atoms.select_atoms(f"name {n}")
        if len(a) != 1:
            raise RuntimeError(f"THR{RESID} {res.segid}: expected one atom "
                               f"named {n}, found {len(a)}")
        atoms[n] = a[0]
    return atoms, res.segid


def find_na3_markers(u, segid):
    """Marker atom indices grouped by residue, within the transporter segment."""
    groups, missing = [], []
    for resid, name in NA3_MARKERS:
        a = u.select_atoms(f"segid {segid} and resid {resid} and name {name}")
        if len(a) == 1:
            groups.append((resid, a[0].index))
        else:
            missing.append(f"{resid}:{name}({len(a)})")
    if missing:
        print(f"      note: Na3 markers not resolved uniquely: {', '.join(missing)}")
    if not groups:
        raise RuntimeError("no Na3 marker atoms found")
    return groups


def analyse_replica(psf, dcds, dt_ns, stride, rc, min_res, verbose=False):
    u = mda.Universe(psf, dcds)
    atoms, segid = find_thr395(u)
    idx = [atoms[n].index for n in ("N", "CA", "CB", "OG1")]
    og1 = atoms["OG1"].index

    groups = find_na3_markers(u, segid)
    gres = np.array([g[0] for g in groups])
    gidx = np.array([g[1] for g in groups])
    ures = np.unique(gres)

    sod = u.select_atoms("name SOD or resname SOD")
    if len(sod) == 0:
        sod = u.select_atoms("name NA or resname NA")
    if verbose:
        print(f"      THR{RESID} in segid {segid}; {len(sod)} Na+ ions; "
              f"{len(groups)} Na3 marker atoms over {len(ures)} residues")

    chi, dist = [], []
    for ts in u.trajectory[::stride]:
        P = ts.positions
        chi.append(dihedral(*(P[i] for i in idx)))

        d = np.nan
        if len(sod):
            # distance from every Na+ to every marker atom
            D = distance_array(sod.positions, P[gidx], box=u.dimensions)
            near = D <= rc                                   # (nion, nmarker)
            # count DISTINCT marker residues satisfied, per ion
            nres = np.zeros(len(sod), int)
            for r in ures:
                nres += near[:, gres == r].any(axis=1)
            occ = np.where(nres >= min_res)[0]
            if occ.size:
                # if several qualify, take the one closest to the site centre
                best = occ[np.argmin(D[occ].min(axis=1))]
                d = float(distance_array(P[og1].reshape(1, 3),
                                         sod.positions[best].reshape(1, 3),
                                         box=u.dimensions)[0, 0])
        dist.append(d)

    chi = np.asarray(chi, float)
    dist = np.asarray(dist, float)
    t = np.arange(len(chi)) * dt_ns * stride
    return t, chi, dist, segid


def populations(chi):
    sec = np.array([chi_sector(c) for c in chi])
    n = len(chi)
    pct = {s: 100.0 * float((sec == s).sum()) / n for s in SECTORS}
    dom = max(SECTORS, key=lambda s: pct[s])
    sub = chi[sec == dom]
    return {"n_frames": int(n), "pct": pct, "dominant": dom,
            "circ_mean_all_deg": circ_mean_deg(chi),
            "circ_sd_all_deg": circ_sd_deg(chi),
            "circ_mean_dominant_deg": circ_mean_deg(sub) if len(sub) else float("nan"),
            "circ_sd_dominant_deg": circ_sd_deg(sub) if len(sub) else float("nan")}, sec


def bar(pct, width=30):
    out = "".join(s.upper() * int(round(width * pct[s] / 100.0)) for s in SECTORS)
    return out[:width].ljust(width, ".")


# ---------------------------------------------------------------- figure
def plot_grid(results, order, outpath, rc, xmax_ns=None, mark_matched=True,
              title=None):
    """Published layout plus per-panel distributions.

    systems as columns, replicas as rows; each cell is a 2x2 block:
        upper left   chi1 (mod 360) vs time, points coloured by sector
        upper right  chi1 histogram, sectors shaded, % of frames annotated
        lower left   Thr395 OG1 to the ion occupying Na3, with rc
        lower right  distance histogram, with rc
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    cols = [s for s in order if s in results]
    if not cols:
        return
    reps = sorted({r for s in cols for r in results[s]["replicas"]})
    nR, nC = len(reps), len(cols)

    # one distance scale for the whole figure: comparing apo against the
    # complex is the point, and per-panel autoscaling would distort it
    dtop = 10.0
    for sname in cols:
        for d in results[sname]["replicas"].values():
            k = d["t"] <= (xmax_ns if xmax_ns else d["t"].max())
            v = d["dist"][k]
            if np.isfinite(v).any():
                dtop = max(dtop, float(np.nanmax(v)) * 1.06)

    fig = plt.figure(figsize=(5.15 * nC + 0.6, 3.05 * nR + 1.55))
    outer = GridSpec(nR, nC, figure=fig, hspace=0.40, wspace=0.155,
                     left=0.062, right=0.962, top=0.880, bottom=0.092)

    for ci, sysname in enumerate(cols):
        for ri, rep in enumerate(reps):
            d = results[sysname]["replicas"].get(rep)
            inner = GridSpecFromSubplotSpec(
                2, 2, subplot_spec=outer[ri, ci],
                height_ratios=[1.35, 1.0], width_ratios=[3.5, 1.0],
                hspace=0.09, wspace=0.045)
            axC = fig.add_subplot(inner[0, 0])
            axCh = fig.add_subplot(inner[0, 1], sharey=axC)
            axD = fig.add_subplot(inner[1, 0], sharex=axC)
            axDh = fig.add_subplot(inner[1, 1], sharey=axD)
            if d is None:
                for ax in (axC, axCh, axD, axDh):
                    ax.set_axis_off()
                continue

            t = d["t"]
            chi360 = d["chi"] % 360.0
            sec = d["sector"]
            dist = d["dist"]
            xmax = xmax_ns if xmax_ns else t.max()
            keep = t <= xmax
            pct = (d["matched"] if xmax_ns else d["full"])["pct"]

            # ---- chi1 time series, sector bands then sector-coloured points
            for ax in (axC, axCh):
                for s in SECTORS:
                    lo, hi = SECTOR_SPAN[s]
                    ax.axhspan(lo, hi, color=SECTOR_COLOR[s], alpha=0.10, zorder=0)
                for b in (120, 240):
                    ax.axhline(b, color="0.6", lw=0.7, ls=":", zorder=1)
                ax.set_ylim(0, 360)
            for s in SECTORS:
                msk = keep & (sec == s)
                if msk.any():
                    axC.plot(t[msk], chi360[msk], ".", ms=1.5,
                             color=SECTOR_COLOR[s], rasterized=True, zorder=3)
            axC.set_yticks([0, 120, 240, 360])
            axC.set_xlim(0, xmax)
            axC.tick_params(labelbottom=False, labelsize=8)

            # ---- chi1 histogram with percentages
            axCh.hist(chi360[keep], bins=np.arange(0, 364, 4),
                      orientation="horizontal", color="0.35", zorder=3)
            axCh.tick_params(labelleft=False, labelsize=7.5)
            axCh.set_xticks([])
            for s in SECTORS:
                lo, hi = SECTOR_SPAN[s]
                axCh.text(0.96, (lo + hi) / 2.0, f"{pct[s]:.1f}%",
                          transform=axCh.get_yaxis_transform(), ha="right",
                          va="center", fontsize=8.5, fontweight="bold",
                          color=SECTOR_COLOR[s], zorder=6,
                          bbox=dict(boxstyle="round,pad=0.16", fc="white",
                                    ec="none", alpha=0.85))

            # ---- OG1-Na3 distance
            fin = np.isfinite(dist[keep])
            top = dtop
            for ax in (axD, axDh):
                ax.axhline(rc, color=RC_COLOR, lw=1.0, ls="--", zorder=4)
                ax.set_ylim(0, top)
            axD.plot(t[keep], dist[keep], ".", ms=1.5, color=DIST_COLOR,
                     rasterized=True, zorder=3)
            axD.set_xlim(0, xmax)
            axD.tick_params(labelsize=8)

            if fin.any():
                axDh.hist(dist[keep][fin], bins=np.linspace(0, top, 46),
                          orientation="horizontal", color=DIST_COLOR,
                          alpha=0.75, zorder=3)
            axDh.tick_params(labelleft=False, labelsize=7.5)
            axDh.set_xticks([])
            occ = d.get("na3_occ_pct_matched" if xmax_ns else "na3_occ_pct_full")
            if occ is None:
                occ = d.get("na3_occ_pct_full")
            if occ is not None:
                axDh.text(0.96, 0.94, f"Na3 {occ:.0f}%", transform=axDh.transAxes,
                          ha="right", va="top", fontsize=8, color=DIST_COLOR,
                          zorder=6, bbox=dict(boxstyle="round,pad=0.16",
                                              fc="white", ec="none", alpha=0.85))

            if mark_matched and xmax > MATCHED_NS:
                for ax in (axC, axD):
                    ax.axvline(MATCHED_NS, color="0.25", lw=1.0, ls="-.", zorder=5)

            if ci == 0:
                axC.set_ylabel(f"r{rep}\n" + r"$\chi_1$ ($^\circ$)", fontsize=9)
                axD.set_ylabel(r"OG1$-$Na$^+$ ($\AA$)", fontsize=9)
            if ci == nC - 1:
                for s in SECTORS:
                    lo, hi = SECTOR_SPAN[s]
                    axCh.text(1.06, (lo + hi) / 2.0, s,
                              transform=axCh.get_yaxis_transform(), ha="left",
                              va="center", fontsize=15, fontweight="bold",
                              color=SECTOR_COLOR[s], clip_on=False)
            if ri == 0:
                axC.set_title(PRETTY.get(sysname, sysname), fontsize=11.5,
                              pad=7, loc="center")
            if ri == nR - 1:
                axD.set_xlabel("time (ns)", fontsize=9)

    handles = [Patch(facecolor=SECTOR_COLOR[s], alpha=0.55, label=SECTOR_LABEL[s])
               for s in SECTORS]
    handles += [Line2D([], [], marker="o", ls="", color=DIST_COLOR, ms=5,
                       label="Thr395 OG1 to the ion in Na3 (frames with Na3 occupied)"),
                Line2D([], [], ls="--", color=RC_COLOR,
                       label=r"$r_c$ = " + f"{rc} " + r"$\AA$")]
    if mark_matched and (xmax_ns is None):
        handles.append(Line2D([], [], ls="-.", color="0.25",
                              label=f"{MATCHED_NS:g} ns, end of published window"))
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
               fontsize=9.5, bbox_to_anchor=(0.5, 0.998))

    fig.text(0.5, 0.012,
             r"$\chi_1$ = N-CA-CB-OG1, plotted mod 360$^\circ$; sectors "
             r"p [0,120), t [120,240), m [240,360) "
             r"(Lovell et al. 2000; Hintze et al. 2016). "
             r"Percentages are the fraction of frames in each sector.",
             ha="center", fontsize=8.2)
    if title:
        fig.text(0.5, 0.952, title, ha="center", fontsize=11.5)
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


def plot_overview(results, order, outpath):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    rows = []
    for name in [s for s in order if s in results]:
        for rep in sorted(results[name]["replicas"]):
            rows.append((f"{PRETTY.get(name, name)}  r{rep}",
                         results[name]["replicas"][rep]))
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(9.5, 0.46 * len(rows) + 2.1))
    y = np.arange(len(rows))
    left = np.zeros(len(rows))
    for s in SECTORS:
        w = np.array([r[1]["full"]["pct"][s] for r in rows])
        ax.barh(y, w, left=left, color=SECTOR_COLOR[s], edgecolor="white", lw=0.6)
        for i, (wi, li) in enumerate(zip(w, left)):
            if wi >= 9:
                ax.text(li + wi / 2, i, f"{s}\n{wi:.0f}%", ha="center", va="center",
                        fontsize=9, fontweight="bold", color="white")
        left += w
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=9)
    ax.invert_yaxis(); ax.set_xlim(0, 100)
    ax.set_xlabel("% of frames, full trajectory")
    ax.set_title(r"Thr395 $\chi_1$ rotamer populations, full production", fontsize=11)
    ax.legend(handles=[Patch(facecolor=SECTOR_COLOR[s], label=SECTOR_LABEL[s])
                       for s in SECTORS],
              loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3,
              frameon=False, fontsize=10)
    fig.tight_layout()
    fig.savefig(outpath, dpi=220)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="paper1_systems.json")
    ap.add_argument("--out", default="thr395_rotamer")
    ap.add_argument("--systems", nargs="*", default=None,
                    help=f"default: {' '.join(DEFAULT_SYSTEMS)} "
                         f"(the three of the published figure)")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--matched-ns", type=float, default=MATCHED_NS)
    ap.add_argument("--no-plots", action="store_true")
    a = ap.parse_args()

    cfgpath = find_config(a.config)
    cfg = json.load(open(cfgpath))
    rc = float(cfg.get("rc", 3.13))
    min_res = int(cfg.get("min_res", 2))
    os.makedirs(a.out, exist_ok=True)

    order = a.systems or DEFAULT_SYSTEMS
    print(f"config  : {os.path.abspath(cfgpath)}")
    print(f"output  : {os.path.abspath(a.out)}")
    print(f"systems : {' '.join(order)}")
    print(f"chi1    : THR{RESID} N-CA-CB-OG1, sectors p [0,120) t [120,240) m [240,360)")
    print(f"Na3     : rc = {rc} A, min_res = {min_res}, markers "
          f"{', '.join(f'{r}:{n}' for r, n in NA3_MARKERS)}")
    print(f"matched : {a.matched_ns:g} ns\n")

    results, skipped = {}, []
    for name in order:
        if name not in cfg["systems"]:
            print(f"=== {name}: not in config, skipping ===\n")
            skipped.append((name, "not in config")); continue
        S = cfg["systems"][name]
        dt_ns = float(S["dt_ns"]); base = sysdir(cfg, name)
        psf = os.path.join(base, S["psf"])
        print(f"=== {name}  ({S.get('paralogue')}) ===")

        per_rep = {}
        for rep in sorted(S["replicas"]):
            dcds = expand(S["replicas"][rep]["dcd"], base=base)
            if not dcds:
                print(f"   r{rep}: no DCDs matched, skipping"); continue
            try:
                t, chi, dist, segid = analyse_replica(
                    psf, dcds, dt_ns, a.stride, rc, min_res,
                    verbose=(rep == sorted(S["replicas"])[0]))
            except RuntimeError as e:
                print(f"   SKIP {name}: {e}")
                skipped.append((name, str(e))); per_rep = {}; break

            full, sec = populations(chi)
            nm = min(int(round(a.matched_ns / (dt_ns * a.stride))), len(chi))
            matched, _ = populations(chi[:nm])
            occ = 100.0 * float(np.isfinite(dist).sum()) / len(dist)
            # Na3 occupancy over the matched window as well, so a cropped figure
            # is not annotated with a full-trajectory statistic.
            occ_m = 100.0 * float(np.isfinite(dist[:nm]).sum()) / max(nm, 1)

            per_rep[rep] = {"t": t, "chi": chi, "dist": dist, "sector": sec,
                            "segid": segid, "full": full, "matched": matched,
                            "length_ns": float(t.max()), "na3_occ_pct_full": occ,
                            "na3_occ_pct_matched": occ_m}

            np.savetxt(os.path.join(a.out, f"chi1_{name}_r{rep}.csv"),
                       np.column_stack([t, chi, chi % 360.0, dist]),
                       delimiter=",", comments="",
                       header="time_ns,chi1_deg_pm180,chi1_deg_mod360,og1_na3_A",
                       fmt="%.4f")

            f, m = full["pct"], matched["pct"]
            print(f"   r{rep} {t.max():7.1f} ns {full['n_frames']:6d} fr "
                  f"|FULL p{f['p']:5.1f} t{f['t']:5.1f} m{f['m']:5.1f}| "
                  f"|{a.matched_ns:.0f}ns p{m['p']:5.1f} t{m['t']:5.1f} m{m['m']:5.1f}| "
                  f"dom {full['dominant']} {full['circ_mean_dominant_deg']:+7.1f}"
                  f"+/-{full['circ_sd_dominant_deg']:.1f} deg  Na3 occ {occ:5.1f}%")
            print(f"        {bar(f)}")

        if per_rep:
            results[name] = {"paralogue": S.get("paralogue"), "replicas": per_rep}
        print()

    # ---------------- verdict ----------------
    print("=" * 96)
    print("Does the matched-window rotamer assignment survive the full trajectory?")
    print("=" * 96)
    changed = 0
    for name in [s for s in order if s in results]:
        for rep in sorted(results[name]["replicas"]):
            d = results[name]["replicas"][rep]
            df, dm = d["full"]["dominant"], d["matched"]["dominant"]
            ok = df == dm
            changed += (not ok)
            print(f"   {PRETTY.get(name, name):<22} r{rep}  "
                  f"{a.matched_ns:.0f} ns: {dm}   full ({d['length_ns']:.0f} ns): {df}"
                  f"   {'SAME' if ok else '*** CHANGED ***'}")
    print("-" * 96)
    print(f"   {changed} of the replicas analysed changed dominant rotamer.\n"
          if changed else "   No replica changed dominant rotamer.\n")

    if skipped:
        print("Skipped:")
        for n, why in skipped:
            print(f"   {n}: {why}")
        print()

    lines = ["system,replica,length_ns,n_frames_full,full_p,full_t,full_m,"
             "matched_p,matched_t,matched_m,dominant_full,dominant_matched,"
             "dominant_circ_mean_deg,dominant_circ_sd_deg,na3_occ_pct_full,"
             "na3_occ_pct_matched"]
    for name in [s for s in order if s in results]:
        for rep in sorted(results[name]["replicas"]):
            d = results[name]["replicas"][rep]
            f, m = d["full"]["pct"], d["matched"]["pct"]
            lines.append(
                f"{name},{rep},{d['length_ns']:.1f},{d['full']['n_frames']},"
                f"{f['p']:.2f},{f['t']:.2f},{f['m']:.2f},"
                f"{m['p']:.2f},{m['t']:.2f},{m['m']:.2f},"
                f"{d['full']['dominant']},{d['matched']['dominant']},"
                f"{d['full']['circ_mean_dominant_deg']:.2f},"
                f"{d['full']['circ_sd_dominant_deg']:.2f},"
                f"{d['na3_occ_pct_full']:.2f},"
                f"{d.get('na3_occ_pct_matched', float('nan')):.2f}")
    with open(os.path.join(a.out, "thr395_rotamer_summary.csv"), "w") as fh:
        fh.write("\n".join(lines) + "\n")

    dump = {n: {"paralogue": r["paralogue"],
                "replicas": {k: {kk: vv for kk, vv in v.items()
                                 if kk in ("segid", "full", "matched",
                                           "length_ns", "na3_occ_pct_full",
                                           "na3_occ_pct_matched")}
                             for k, v in r["replicas"].items()}}
            for n, r in results.items()}
    dump["_meta"] = {"resid": RESID, "matched_ns": a.matched_ns, "rc": rc,
                     "min_res": min_res, "stride": a.stride,
                     "config": os.path.abspath(cfgpath),
                     "sectors_mod360": "p [0,120), t [120,240), m [240,360)",
                     "na3_markers": NA3_MARKERS, "skipped": skipped}
    with open(os.path.join(a.out, "thr395_rotamer.json"), "w") as fh:
        json.dump(dump, fh, indent=1)

    if not a.no_plots:
        try:
            plot_grid(results, order, os.path.join(a.out, "thr395_rotamer_full.png"),
                      rc, xmax_ns=None, title=None)
            plot_grid(results, order, os.path.join(a.out, "thr395_rotamer_matched.png"),
                      rc, xmax_ns=a.matched_ns, mark_matched=False)
            plot_overview(results, order, os.path.join(a.out, "rotamer_overview.png"))
            print(f"figures written to {a.out}/")
        except Exception as e:
            print(f"plotting failed ({e}); numbers are in "
                  f"{a.out}/thr395_rotamer_summary.csv")

    print(f"wrote {a.out}/thr395_rotamer_summary.csv")
    print(f"wrote {a.out}/thr395_rotamer.json")


if __name__ == "__main__":
    main()
