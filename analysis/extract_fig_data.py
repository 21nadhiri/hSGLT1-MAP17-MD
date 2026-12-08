#!/usr/bin/env python3
"""
extract_fig_data.py  --  SLOW step (run once, via sbatch).

Runs paper1_analysis.py's verified `analyse_replica` once per replica and caches
the small arrays the two figure scripts need, so plotting afterwards is instant
and re-runnable (and needs neither the trajectories nor the mdanalysis env).

Because the full pipeline is heavy, do NOT run all 12 long trajectories in one
interactive shell (it will hit the SLURM time limit). Submit this with sbatch,
ideally ONE system per job so they run in parallel:

    # four small jobs
    for s in apo complex dapa1 t395a; do
        sbatch --time=04:00:00 --wrap="python extract_fig_data.py --system $s --stride 2 --cache fig_cache"
    done
    # or everything in one longer job:
    sbatch --time=16:00:00 --wrap="python extract_fig_data.py --stride 2 --cache fig_cache"

It is idempotent: a replica whose .npz already exists is skipped (use --force to
recompute). The per-replica doubly-loaded % it prints should match Table 2.

Then render (fast, runs on the login node):
    python plot_ion_ztrace.py     --cache fig_cache
    python plot_site_occupancy.py --cache fig_cache
"""

import os, sys, re, argparse
from collections import Counter
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_analysis as P
import MDAnalysis as mda

DEF_SYS = ["apo", "complex", "dapa1", "t395a"]   # the four outward hSGLT1 systems


def original_ions(A):
    orig = {}
    for s in A["occ"]:
        first = list(A["occ"][s][: max(1, int(round(1.0 / A["step_ns"])))])
        cand = [int(x) for x in first if int(x) in set(A["struct"])]
        orig[s] = int(Counter(cand).most_common(1)[0][0]) if cand else None
    return orig


def ion_by_resid(A, resid):
    for idx in A["struct"]:
        m = re.search(r"(\d+)\s*$", str(A["struct_labels"].get(int(idx), "")))
        if m and int(m.group(1)) == resid:
            return int(idx)
    return None


def pick_ions(A, na3_resid, na2_resid):
    orig = original_ions(A)
    i3 = ion_by_resid(A, na3_resid) or orig.get("Na3")
    i2 = ion_by_resid(A, na2_resid)
    if i2 is None:
        i2 = orig.get("Na2")
    if i2 is None:
        others = [int(s) for s in A["struct"] if int(s) != i3]
        i2 = others[0] if others else None
    return i3, i2


def band(z, mask):
    v = np.asarray(z)[np.asarray(mask, bool)]
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan
    return float(np.median(v)), float(np.clip(np.std(v) if v.size > 2 else 0.8, 0.5, 2.0))


def codes_for_site(occ, i3, i2):
    occ = np.asarray(occ)
    out = np.zeros(len(occ), np.int8)
    other = occ >= 0
    if i3 is not None:
        out[occ == i3] = 1; other &= (occ != i3)
    if i2 is not None:
        out[occ == i2] = 2; other &= (occ != i2)
    out[other] = 3
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=P.DEFAULT_CONFIG)
    ap.add_argument("--system", nargs="*", default=DEF_SYS)
    ap.add_argument("--stride", type=int, default=2)
    ap.add_argument("--cache", default="fig_cache")
    ap.add_argument("--na3-resid", type=int, default=902)
    ap.add_argument("--na2-resid", type=int, default=901)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    _W = float(__import__("os").environ.get("MATCH_NS") or 0) or 300.0
    os.environ.pop("MATCH_NS", None)
    cfg = P.load_config(a.config)
    os.makedirs(a.cache, exist_ok=True)

    def log(*_): pass

    for name in a.system:
        if name not in cfg["systems"]:
            print(f"  skip unknown system {name} "
                  f"(valid: {sorted(cfg['systems'])})"); continue
        S = cfg["systems"][name]
        S["_first_rep"] = sorted(S["replicas"])[0]
        S["max_ns"] = None
        base = P.sysdir(cfg, name)
        psf = os.path.join(base, S["psf"])
        if not os.path.exists(psf):
            print(f"  ABORT {name}: {psf} not found"); continue
        print(f"--- {name} ---")
        for rep in sorted(S["replicas"]):
            cp = os.path.join(a.cache, f"{name}_r{rep}_s{a.stride}.npz")
            if os.path.exists(cp) and not a.force:
                print(f"  [{name} r{rep}] cached, skip ({cp})"); continue
            dcds = P.expand(S["replicas"][rep]["dcd"], base)
            if not dcds:
                print(f"  ABORT {name} r{rep}: no DCD"); continue
            print(f"  [{name} r{rep}] reading @ stride {a.stride} ...", flush=True)
            u = mda.Universe(psf, dcds)
            A = P.analyse_replica(u, S, cfg, rep, a.stride, log)
            i3, i2 = pick_ions(A, a.na3_resid, a.na2_resid)
            if i3 is None:
                labs = [A["struct_labels"].get(int(s)) for s in A["struct"]]
                print(f"    skip {name} r{rep}: Na3-built ion not found ({labs})"); continue
            has2 = i2 is not None
            t = np.asarray(A["t"], float)
            ref = np.nanmedian(A["z248"]) if np.isfinite(A["z248"]).any() else np.nan
            zfac = np.sign(ref) if (A.get("orient_ok") and np.isfinite(ref) and ref != 0) else 1.0
            z3 = np.asarray(A["zrel"][i3], float) * zfac
            z2 = (np.asarray(A["zrel"][i2], float) * zfac) if has2 else np.zeros_like(z3)
            occ3, occ2 = np.asarray(A["occ"]["Na3"]), np.asarray(A["occ"]["Na2"])
            c3, w3 = band(z3, occ3 == i3)
            c2, w2 = (band(z2, occ2 == i2) if has2 else (np.nan, np.nan))
            both = (occ3 >= 0) & (occ2 >= 0) & (occ3 != occ2)
            code3 = codes_for_site(occ3, i3, i2)
            code2 = codes_for_site(occ2, i3, i2)
            np.savez_compressed(
                cp, t=t, step=float(A["step_ns"]), total_ns=float(A["total_ns"]),
                z3=z3.astype(np.float32), z2=z2.astype(np.float32), has2=has2,
                code3=code3, code2=code2, both=both,
                c3=c3, w3=w3, c2=c2, w2=w2,
                lab3=A["struct_labels"].get(i3, str(i3)),
                lab2=(A["struct_labels"].get(i2, str(i2)) if has2 else "n/a"),
                oriented=bool(zfac != 1.0 or A.get("orient_ok", False)))
            print(f"      saved {cp}  Na3-built={A['struct_labels'].get(i3)} "
                  f"Na2-built={A['struct_labels'].get(i2) if has2 else 'n/a'}  "
                  f"both={100*both[t<=_W].mean():.1f}% (<={_W:.0f} ns)", flush=True)
    print("\ndone. Now: python plot_ion_ztrace.py --cache", a.cache,
          "  and  python plot_site_occupancy.py --cache", a.cache)


if __name__ == "__main__":
    main()
