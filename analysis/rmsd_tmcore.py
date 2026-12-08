#!/usr/bin/env python
"""rmsd_tmcore.py -- Ca RMSD against the first production frame, over the matched
window, for (a) the TM-core atom set used by the PCA and (b) the bundle+hash
domains alone. Reproduces the three quantities quoted in Methods:

    "the Ca RMSD of the 339 TM-core atoms is X-Y A across all replicas (mean M),
     and of the bundle and hash domains alone X-Y A (mean M) ...
     Fitted over the second half of the window, the residual gradient of the
     TM-core RMSD never exceeds G A per 100 ns and has a median magnitude of g."

Superposition is on the atom set being measured, as the Methods state. Helix
spans and the bundle/hash assignment are copied verbatim from pca_analysis.py so
the selection is identical to the one the PCA uses.

Usage
    MATCH_NS=300 python rmsd_tmcore.py paper1_systems_300.json
    MATCH_NS=200 python rmsd_tmcore.py paper1_systems.json     # 200 ns check

hSGLT2 uses a different residue numbering, so the hSGLT1 TM spans do not
transfer to it. Those replicas are measured and printed but excluded from the
pooled statistics; the pooled line is over the hSGLT1 replicas, which is the
set the TM-core selection is defined for.
"""
import glob, json, os, re, sys
import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis.align import rotation_matrix

# --- verbatim from pca_analysis.py -------------------------------------------
TM_ALL = {"TM0": (26, 48), "TM1": (67, 87), "TM2": (97, 118), "TM3": (139, 169),
          "TM4": (177, 198), "TM5": (199, 220), "TM6": (276, 302), "TM7": (307, 331),
          "TM8": (377, 410), "TM9": (424, 445), "TM10": (452, 477), "TM11": (482, 505),
          "TM12": (526, 547), "TM13": (641, 664)}
BUNDLE_TM = {"TM1": (67, 87), "TM2": (97, 116), "TM6": (276, 298), "TM7": (310, 329)}
HASH_TM = {"TM3": (141, 169), "TM4": (177, 200), "TM8": (377, 405), "TM9": (424, 444)}


def inany(r, ranges):
    return any(lo <= r <= hi for lo, hi in ranges.values())


def natural_key(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


def resolve_dcds(patterns, base):
    """The config lists dcd entries as glob patterns; resolve them in run order."""
    out = []
    for pat in patterns:
        for h in sorted(glob.glob(os.path.join(base, pat)), key=natural_key):
            if h not in out:
                out.append(h)
    return out


def modelled_ca(psf, segs, excl):
    """CA resids present in the topology, minus the rmsd_exclude span."""
    u = mda.Universe(psf)
    lo, hi = excl
    return {int(a.resid) for a in u.select_atoms(f"name CA and segid {segs}")
            if not (lo is not None and lo <= a.resid <= hi)}


def rmsd_series(u, sel, n_frames):
    """RMSD (A) of `sel` against frame 0, each frame superposed on `sel` itself."""
    u.trajectory[0]
    ref = sel.positions.copy()
    ref -= ref.mean(0)
    out = np.empty(n_frames)
    for i, _ in enumerate(u.trajectory[:n_frames]):
        p = sel.positions.copy()
        p -= p.mean(0)
        R, rms = rotation_matrix(p, ref)
        out[i] = rms
    return out


def main():
    cfg_path = sys.argv[1] if len(sys.argv) > 1 else "paper1_systems_300.json"
    cfg = json.load(open(cfg_path))
    root = cfg["root"]
    win = float(os.environ.get("MATCH_NS") or 0) or 300.0
    print(f"window {win:g} ns   config {cfg_path}\n")

    # pass 1: residues modelled in EVERY hSGLT1 system, as pca_analysis.py does,
    # so the TM-core set matches the one the PCA reports.
    sets = []
    for S in cfg["systems"].values():
        if not S.get("paralogue", "hSGLT1").startswith("hSGLT1"):
            continue
        sets.append(modelled_ca(os.path.join(root, S["dir"], S["psf"]),
                                " ".join(S["transporter_segids"]),
                                S.get("rmsd_exclude", [None, None])))
    common = set.intersection(*sets)
    CORE = sorted(r for r in common if inany(r, TM_ALL))
    BH = sorted(r for r in common
                if inany(r, BUNDLE_TM) or inany(r, HASH_TM))
    print(f"common hSGLT1 CA set {len(common)}; TM-core {len(CORE)}; "
          f"bundle+hash {len(BH)}\n")

    pooled = {"core": [], "bh": [], "grad": []}
    hdr = f"{'system':10s} {'rep':3s} {'nCA':>5s} {'TMcore':>14s} {'bundle+hash':>14s} {'grad A/100ns':>13s}"
    print(hdr); print("-" * len(hdr))

    for name, S in cfg["systems"].items():
        dt = float(S["dt_ns"])
        nf = int(round(win / dt))
        psf = os.path.join(root, S["dir"], S["psf"])
        segs = " ".join(S["transporter_segids"])
        lo, hi = S.get("rmsd_exclude", [None, None])
        is_h1 = S.get("paralogue", "hSGLT1").startswith("hSGLT1")

        for rep, R in sorted(S["replicas"].items()):
            dcds = resolve_dcds(R["dcd"], os.path.join(root, S["dir"]))
            if not dcds:
                print(f"{name:10s} {rep:3s}   no DCD matched {R['dcd']}, skipped")
                continue
            u = mda.Universe(psf, dcds)
            if is_h1:
                core_ids, bh_ids = CORE, BH
            else:   # different numbering: use this system's own modelled set
                own = modelled_ca(psf, segs, (lo, hi))
                core_ids = sorted(r for r in own if inany(r, TM_ALL))
                bh_ids = sorted(r for r in own if inany(r, BUNDLE_TM)
                                or inany(r, HASH_TM))
            sel_core = u.select_atoms(
                f"name CA and segid {segs} and resid " + " ".join(map(str, core_ids)))
            sel_bh = u.select_atoms(
                f"name CA and segid {segs} and resid " + " ".join(map(str, bh_ids)))

            n = min(nf, len(u.trajectory))
            rc = rmsd_series(u, sel_core, n)
            rb = rmsd_series(u, sel_bh, n)

            t = np.arange(n) * dt
            half = n // 2
            grad = np.polyfit(t[half:], rc[half:], 1)[0] * 100.0   # A per 100 ns

            tag = "" if is_h1 else "  (hSGLT2 numbering, excluded from pool)"
            print(f"{name:10s} {rep:3s} {len(sel_core):5d} "
                  f"{rc.mean():7.2f}+/-{rc.std():<5.2f} "
                  f"{rb.mean():7.2f}+/-{rb.std():<5.2f} "
                  f"{grad:+13.3f}{tag}")
            if is_h1:
                pooled["core"].append(rc.mean())
                pooled["bh"].append(rb.mean())
                pooled["grad"].append(grad)

    c, b, g = (np.array(pooled[k]) for k in ("core", "bh", "grad"))
    print("\n" + "=" * 72)
    print(f"pooled over {len(c)} hSGLT1 replicas, window {win:g} ns")
    print(f"  TM-core Ca RMSD     {c.min():.2f}-{c.max():.2f} A   mean {c.mean():.2f}")
    print(f"  bundle+hash Ca RMSD {b.min():.2f}-{b.max():.2f} A   mean {b.mean():.2f}")
    print(f"  residual gradient   max |{np.abs(g).max():.2f}| A/100 ns, "
          f"median |{np.median(np.abs(g)):.2f}|")


if __name__ == "__main__":
    main()
