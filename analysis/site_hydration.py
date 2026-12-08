#!/usr/bin/env python3
"""
site_hydration.py -- the Watanabe-style coupling figure: water floods the Na3 site as
Na+ leaves. For each replica it tracks, per frame:
  * Na3 bound (0/1): a Na+ coordinated by >= min_res distinct Na3 marker residues within rc
  * water_in_site: TIP3 oxygens within --rsite of the Na3 marker centroid
and plots water_in_site vs time with the Na3-bound periods shaded -- so water rising exactly
where/when Na3 is released is visible directly (cf. Watanabe et al., Nature 2010, vSGLT;
Li & Tajkhorshid; SGLT1 water transport, PMC10342062).

    python site_hydration.py --config paper1_systems.json --system complex --out site_hydration
    python site_hydration.py --config paper1_systems.json --system inward  --out site_hydration

Uses the SAME Na3 markers, rc and min_res as paper1_analysis (imported), minimum-image distances.
"""
import os, sys, argparse, warnings
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_analysis as P   # noqa: E402


def markers(u, S):
    """Return (atom_indices, residue_ids) for the Na3 markers of this system's paralogue."""
    tsel = f"protein and segid {' '.join(S['transporter_segids'])}"
    idx, res = [], []
    for resid, name, rname in P.SITES[S["paralogue"]]["Na3"]["markers"]:
        g = u.select_atoms(f"{tsel} and resid {resid} and name {name}")
        if len(g) != 1 or g[0].resname != rname:
            sys.exit(f"ABORT: Na3 marker {rname}{resid}:{name} not unique/correct in {S['label']}")
        idx.append(g[0].index); res.append(resid)
    return np.array(idx), np.array(res)


def analyse(cfg, name, outdir, stride, rsite):
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import distance_array
    warnings.simplefilter("ignore")
    S = cfg["systems"][name]
    base = P.sysdir(cfg, name)
    psf = os.path.join(base, S["psf"])
    rc, min_res = cfg["rc"], cfg["min_res"]
    dt_ns = float(S["dt_ns"]); discard = int(round(cfg.get("discard_ns", 50.0) / dt_ns))
    print(f"SYSTEM {name}: {S['label']}  (rsite={rsite} A, rc={rc} A, min_res={min_res})")
    series = {}
    for rep in sorted(S["replicas"]):
        dcds = P.expand(S["replicas"][rep]["dcd"], base)
        u = mda.Universe(psf, dcds)
        midx, mres = markers(u, S)
        ions = u.select_atoms(f"name SOD and segid {' '.join(S['ion_segids'])}")
        watO = u.select_atoms("resname TIP3 and name OH2")
        if len(ions) == 0 or len(watO) == 0:
            sys.exit(f"ABORT: {name} r{rep}: ions {len(ions)} / waters {len(watO)}")
        _nfr = u.trajectory.n_frames
        _cap = float(__import__("os").environ.get("MATCH_NS") or 0) or S.get("max_ns")
        if _cap: _nfr = min(_nfr, int(round(float(_cap) / dt_ns)))
        frames = list(range(discard, _nfr, stride))
        t = np.array(frames) * dt_ns
        bound = np.zeros(len(frames)); nwat = np.zeros(len(frames))
        for fi, ts in enumerate(u.trajectory[frames]):
            box = ts.dimensions
            mpos = ts.positions[midx]
            cen = mpos.mean(0).reshape(1, 3)
            # Na3 bound: any ion within rc of >= min_res distinct marker residues
            D = distance_array(ions.positions, mpos, box=box)        # (n_ion, n_marker)
            for i in range(D.shape[0]):
                if len(set(mres[D[i] <= rc])) >= min_res:
                    bound[fi] = 1.0; break
            # water within rsite of the site centroid
            dw = distance_array(cen, watO.positions, box=box)[0]
            nwat[fi] = int((dw <= rsite).sum())
        series[rep] = (t, nwat, bound)
        rel = "never" if bound.all() else (f"{t[np.argmax(bound < 1)]:.0f} ns" if bound[0] else "from start")
        print(f"     r{rep}: {len(frames)} frames; Na3 bound {100*bound.mean():.0f}% of time; "
              f"site water mean {nwat.mean():.1f} (bound {nwat[bound==1].mean() if (bound==1).any() else float('nan'):.1f}, "
              f"released {nwat[bound==0].mean() if (bound==0).any() else float('nan'):.1f}); first release {rel}")
        np.savetxt(os.path.join(outdir, f"{name}_r{rep}_sitehydration.csv"),
                   np.column_stack([t, nwat, bound]), delimiter=",", comments="",
                   header="t_ns,water_in_site,Na3_bound", fmt="%.4f")
    figure(name, S["label"], series, outdir, rsite)
    return series


def figure(name, label, series, outdir, rsite):
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt
    reps = sorted(series)
    fig, axes = plt.subplots(len(reps), 1, figsize=(7.6, 1.9 * len(reps) + 0.4),
                             sharex=False, constrained_layout=True)
    if len(reps) == 1:
        axes = [axes]
    BLUE, GREY, BLACK = "#0072B2", "0.86", "#111111"
    for ax, rep in zip(axes, reps):
        t, nwat, bound = series[rep]
        win = max(3, int(round(5.0 / (t[1] - t[0])))) if len(t) > 1 else 3   # ~5 ns running mean
        ws = np.convolve(nwat, np.ones(win) / win, mode="same")
        # shade Na3-bound intervals (the ion-state indicator; flickering shown as-is)
        in_b = False
        for i in range(len(t)):
            if bound[i] and not in_b:
                start = t[i]; in_b = True
            if in_b and (i == len(t) - 1 or not bound[i]):
                ax.axvspan(start, t[i], color=GREY, lw=0, zorder=0); in_b = False
        ax.plot(t, nwat, color=BLUE, lw=0.4, alpha=0.30, zorder=2)
        ax.plot(t, ws, color=BLUE, lw=1.8, zorder=3)
        wb = nwat[bound == 1].mean() if (bound == 1).any() else float("nan")
        wr = nwat[bound == 0].mean() if (bound == 0).any() else float("nan")
        ax.set_ylabel("waters in\nNa3 site", fontsize=8.5)
        ax.text(0.01, 0.93, f"replica {rep}", transform=ax.transAxes, fontsize=9,
                va="top", fontweight="bold")
        ax.text(0.99, 0.08, f"bound {wb:.1f}  |  released {wr:.1f} waters",
                transform=ax.transAxes, fontsize=7.5, color=BLACK, ha="right", va="bottom")
        ax.set_ylim(bottom=0); ax.grid(axis="y", color="0.93", lw=0.5)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[-1].set_xlabel("time (ns)")
    axes[0].set_title(f"{label}: water in the Na3 site vs time   "
                      f"(grey = Na3 bound; blue = site water, 5 ns mean; within {rsite:g} \u00c5 of the site)",
                      loc="left", fontsize=9)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, f"{name}_site_hydration.{ext}"), bbox_inches="tight", dpi=300)
    print(f"     wrote {name}_site_hydration.pdf/.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=P.DEFAULT_CONFIG)
    ap.add_argument("--system", default="complex")
    ap.add_argument("--rsite", type=float, default=5.0)
    ap.add_argument("--stride", type=int, default=5)
    ap.add_argument("--discard", type=float, default=None,
                    help="override discard_ns (use 0 to match the full-window "
                         "convention used by paper1_analysis occupancy)")
    ap.add_argument("--out", default="site_hydration")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cfg = P.load_config(a.config)
    if a.discard is not None:
        cfg["discard_ns"] = a.discard
        print(f"[discard] discard_ns overridden to {a.discard} ns")
    if a.system not in cfg["systems"]:
        sys.exit(f"unknown system {a.system}; have {list(cfg['systems'])}")
    analyse(cfg, a.system, a.out, a.stride, a.rsite)


if __name__ == "__main__":
    main()