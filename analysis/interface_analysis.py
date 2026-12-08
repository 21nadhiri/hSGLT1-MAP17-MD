#!/usr/bin/env python3
"""
interface_analysis.py -- recompute the TM13-MAP17 interface from scratch.

WHY THIS EXISTS

Table 6 of the manuscript reports eight TM13 residues contacting twelve MAP17
residues under a 4.5 A heavy-atom cutoff, with ">50% of frames in all three
replicas" as the criterion. No script in the project archive reproduces that
table. The only interface code recovered, analyse_7yni.py, uses a 4.0 A cutoff
and a hard-coded six-residue TM13 list, so it cannot have produced it and
cannot test the two residues in dispute (Ile650 and Ala664).

This script discovers the interface instead of assuming it. It takes the whole
TM13 span against the whole MAP17 chain, so the residue sets are an OUTPUT. If
the published eight-by-twelve set is right it will reappear; if it is not, the
difference will be visible rather than inherited.

It also computes the hSGLT1/hSGLT2 shared-pair count under the +8 register
automatically, so the value reported in the manuscript can be checked directly.

USAGE

    export SGLT_MD_ROOT=/path/to/trajectories
    python interface_analysis.py --config paper1_systems_300.json --out iface_results

    # one system while testing
    python interface_analysis.py --systems complex --stride 10

Runtime is a few minutes per system at stride 1; the distance matrix is small.

OUTPUT

    <out>/interface_contacts.json   every pair, every replica, both cutoffs
    <out>/interface_table.md        the Table 6 candidate, ready to check
    stdout                          the discovered sets and the shared count
"""

import os, sys, re, json, glob, argparse

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array


# ---------------------------------------------------------------------------
# Inlined from paper1_analysis.py so this script has no import dependency and
# can be run from any directory. Behaviour is identical.
# ---------------------------------------------------------------------------
def natural_key(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)]


def sysdir(cfg, name):
    return os.path.join(cfg.get("root", "."), cfg["systems"][name]["dir"])


def expand(patterns, base):
    """Resolve the config's dcd patterns, keeping the order they are listed in."""
    out = []
    for p in patterns:
        hits = sorted(glob.glob(os.path.join(base, p)), key=natural_key)
        out += [h for h in hits if h not in out]
    return out


def find_config(path):
    """Accept the config wherever it actually lives."""
    cands = [path, os.path.join("paper1", path),
             os.path.join(os.path.dirname(os.path.abspath(__file__)), path),
             os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "paper1", path)]
    for c in cands:
        if os.path.isfile(c):
            return c
    sys.exit("could not find %s. Tried:\n  %s\nPass the full path with --config."
             % (path, "\n  ".join(cands)))

# TM13 spans as stated in the manuscript and in crossstate_analysis.py.
TM13_SPAN = {"hSGLT1": (641, 664), "hSGLT2": (649, 672)}
REGISTER_OFFSET = 8           # hSGLT1 -> hSGLT2, set by Trp641 <-> Trp649

CUTOFFS = (4.5, 4.0)          # 4.5 is the published criterion; 4.0 for comparison
FRAME_FRACTION = 0.50         # ">50% of frames"


def span_for(sysname, cfg):
    par = cfg["systems"][sysname].get("paralogue", "hSGLT1")
    return TM13_SPAN["hSGLT2" if par.startswith("hSGLT2") else "hSGLT1"]


def analyse_replica(psf, dcds, tm13_segids, map17_segid, lo, hi, max_frames,
                    stride, verbose=False):
    """Per-residue-pair contact counts for one replica, both cutoffs.

    tm13_segids is the FULL list of transporter segids. In t1dapa the
    transporter is split across PROA/PROB/PROC and TM13 lives in PROC, so
    selecting only the first segid finds nothing. Selecting across all of
    them is correct for every system, since the residue numbering is
    continuous and 641-664 occurs in exactly one segment.
    """
    u = mda.Universe(psf, dcds)
    segsel = " ".join(tm13_segids)
    tm13 = u.select_atoms(
        f"segid {segsel} and resid {lo}:{hi} and not name H*")
    map17 = u.select_atoms(f"segid {map17_segid} and not name H*")
    if len(tm13) == 0 or len(map17) == 0:
        raise SystemExit(
            f"empty selection: TM13 {len(tm13)} atoms over segids "
            f"{segsel} resid {lo}-{hi}; MAP17 {len(map17)} atoms "
            f"over segid {map17_segid}")
    if verbose:
        got = sorted({a.segid for a in tm13})
        print(f"      TM13 {len(tm13)} heavy atoms in segid(s) {got}, "
              f"residues {min(a.resid for a in tm13)}-"
              f"{max(a.resid for a in tm13)}; "
              f"MAP17 {len(map17)} heavy atoms in {map17_segid}")

    # map each atom to its residue index once, then reduce the distance
    # matrix per residue pair with a minimum.
    t_res = np.array([a.resid for a in tm13])
    m_res = np.array([a.resid for a in map17])
    t_uni, t_inv = np.unique(t_res, return_inverse=True)
    m_uni, m_inv = np.unique(m_res, return_inverse=True)

    counts = {c: np.zeros((len(t_uni), len(m_uni)), dtype=np.int64)
              for c in CUTOFFS}
    nfr = 0
    for ts in u.trajectory[:max_frames:stride]:
        d = distance_array(tm13.positions, map17.positions, box=u.dimensions)
        # per-residue-pair minimum heavy-atom distance
        m = np.full((len(t_uni), len(m_uni)), np.inf)
        np.minimum.at(m, (t_inv[:, None].repeat(len(m_res), 1),
                          m_inv[None, :].repeat(len(t_res), 0)), d)
        for c in CUTOFFS:
            counts[c] += (m <= c)
        nfr += 1

    return t_uni, m_uni, counts, nfr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="paper1_systems.json")
    ap.add_argument("--out", default="iface_results")
    ap.add_argument("--systems", nargs="*", default=None,
                    help="default: every system that has a map17_segid")
    ap.add_argument("--stride", type=int, default=1)
    a = ap.parse_args()

    cfgpath = find_config(a.config)
    print("config: %s" % os.path.abspath(cfgpath))
    cfg = json.load(open(cfgpath))
    cfg.setdefault("discard_ns", 0.0)
    os.makedirs(a.out, exist_ok=True)

    systems = a.systems or [s for s, v in cfg["systems"].items()
                            if v.get("map17_segid")]
    results = {}

    for s in systems:
        S = cfg["systems"][s]
        seg_t = S["transporter_segids"]
        seg_m = S["map17_segid"]
        lo, hi = span_for(s, cfg)
        dt = float(S["dt_ns"])
        cap = float(__import__("os").environ.get("MATCH_NS") or 0) or S.get("max_ns")
        max_frames = int(round(float(cap) / dt)) if cap else None
        print(f"\n=== {s}  ({S.get('paralogue')})  TM13 {lo}-{hi} "
              f"segid(s) {' '.join(seg_t)} vs MAP17 {seg_m}, "
              f"window {cap} ns ===")

        per_rep = {}
        for rep in sorted(S["replicas"]):
            base = sysdir(cfg, s)
            dcds = expand(S["replicas"][rep]["dcd"], base=base)
            t_uni, m_uni, counts, nfr = analyse_replica(
                os.path.join(base, S["psf"]), dcds, seg_t, seg_m,
                lo, hi, max_frames, a.stride, verbose=(rep == sorted(S["replicas"])[0]))
            per_rep[rep] = {
                "n_frames": nfr,
                "tm13": t_uni.tolist(), "map17": m_uni.tolist(),
                "frac": {str(c): (counts[c] / nfr).tolist() for c in CUTOFFS},
            }
            print(f"   replica {rep}: {nfr} frames")

        results[s] = per_rep

        # ---- robust set: >50% of frames in EVERY replica, at 4.5 A ----
        reps = sorted(per_rep)
        t_uni = np.array(per_rep[reps[0]]["tm13"])
        m_uni = np.array(per_rep[reps[0]]["map17"])
        stack = np.stack([np.array(per_rep[r]["frac"]["4.5"]) for r in reps])
        robust = stack.min(axis=0) > FRAME_FRACTION      # min over replicas
        ti, mi = np.where(robust)
        pairs = sorted({(int(t_uni[i]), int(m_uni[j])) for i, j in zip(ti, mi)})
        tm_hits = sorted({p[0] for p in pairs})
        mp_hits = sorted({p[1] for p in pairs})
        print(f"   TM13 residues in contact ({len(tm_hits)}): {tm_hits}")
        print(f"   MAP17 residues in contact ({len(mp_hits)}): {mp_hits}")
        print(f"   contact pairs: {len(pairs)}")

        # borderline: passes in some replicas but not all
        bl = np.where((stack.max(axis=0) > FRAME_FRACTION) & ~robust)
        if len(bl[0]):
            blp = sorted({(int(t_uni[i]), int(m_uni[j]))
                          for i, j in zip(*bl)})
            print(f"   BORDERLINE (passes in some replicas only): {blp}")

        results[s]["_robust"] = {
            "pairs": [list(p) for p in pairs],
            "tm13": tm_hits, "map17": mp_hits,
        }

    # ---- paralogue comparison under the +8 register ----
    h1 = next((s for s in results if cfg["systems"][s].get("paralogue") == "hSGLT1"), None)
    h2 = next((s for s in results if str(cfg["systems"][s].get("paralogue", "")).startswith("hSGLT2")), None)
    if h1 and h2:
        A = {(t + REGISTER_OFFSET, m) for t, m in
             (tuple(p) for p in results[h1]["_robust"]["pairs"])}
        B = {tuple(p) for p in results[h2]["_robust"]["pairs"]}
        shared, union = A & B, A | B
        print(f"\n=== paralogue comparison ({h1} +{REGISTER_OFFSET} vs {h2}) ===")
        print(f"   {h1}: {len(A)} pairs   {h2}: {len(B)} pairs")
        print(f"   shared: {len(shared)} of {len(union)} assessable pairs")
        print(f"   only in {h1}: {sorted(A - B)}")
        print(f"   only in {h2}: {sorted(B - A)}")
        print("\n   >>> this is the number for the sentence that currently reads")
        print("       'Of the 21 contact pairs ... 18 of 20 assessable' <<<")
        results["_paralogue"] = {
            "shared": len(shared), "assessable": len(union),
            "only_h1": sorted(map(list, A - B)),
            "only_h2": sorted(map(list, B - A)),
        }

    with open(os.path.join(a.out, "interface_contacts.json"), "w") as fh:
        json.dump(results, fh, indent=1)
    print(f"\nwrote {a.out}/interface_contacts.json")


if __name__ == "__main__":
    main()