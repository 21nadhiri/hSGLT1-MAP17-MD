 #!/usr/bin/env python3
"""
na3_fate.py - where does the Na3-built ion GO after the matched window (300 ns; MATCH_NS overrides)?

Part A showed Na3 is empty in every complex replica by 800-1000 ns. That is
compatible with two very different readings:

  RELEASE   the ion leaves along the transport path - Na3 -> Na2 -> and out
            on the INTRACELLULAR side. Then the late-window emptiness is the
            transport cycle proceeding, and the paper is about retention
            kinetics along a real pathway.

  RELAXATION the ion escapes sideways or back out the EXTRACELLULAR side, or
            straight to bulk without passing Na2. Then it is the model
            shedding a placed ion, and the occupancy numbers describe decay
            of the starting structure.

This script follows SOD 901 (built at Na2) and SOD 902 (built at Na3) over
the FULL trajectory and classifies each frame as:

    NA3   >=2 of the Na3 markers within rc
    NA2   >=2 of the Na2 markers within rc
    PROT  a protein heavy atom within 6 A, but in neither site
    BULK  no protein heavy atom within 6 A

and records z relative to the bilayer midplane, with the extracellular
direction determined from the gate residues rather than assumed.

It also asks whether ANY sodium re-enters Na3 later, i.e. whether the loss
is one-way.

Run:
    mamba activate mdanalysis
    python na3_fate.py 2>&1 | tee na3_fate.log
"""

import os
import sys
import time
import glob
import numpy as np
import MDAnalysis as mda

_W = float(os.environ.get("MATCH_NS") or 0) or 300.0   # matched window (ns); MATCH_NS overrides
from MDAnalysis.lib.distances import distance_array

BASE = os.environ.get("SGLT_MD_ROOT", "/path/to/trajectories")
RC = 3.13
MIN_RES = 2
BULK_R = 6.0
STRIDE = 10         # 1.0 ns resolution - ample for an itinerary over 100s of ns

DIR_MAP = {"SGLT1R": "apo", "SGLT17R": "complex", "T395A": "t395a",
           "t1dapa": "dapa", "7YNI": "occluded"}
NO_THR395 = {"t395a"}

# complex (the claim) and apo (the control) are the two 1 us systems that
# decide the question, so they run FIRST and by default. The 300-500 ns
# systems are optional:  python na3_fate.py complex apo dapa t395a occluded
DEFAULT_ORDER = ["complex", "apo"]
ALL_ORDER = ["complex", "apo", "dapa", "t395a", "occluded"]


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
    s3 = sum(1 for m in na3
             if distance_array(p, m.positions, box=box).min() < RC)
    if s3 >= MIN_RES:
        return "NA3"
    s2 = sum(1 for m in na2
             if distance_array(p, m.positions, box=box).min() < RC)
    if s2 >= MIN_RES:
        return "NA2"
    if distance_array(p, prot.positions, box=box).min() < BULK_R:
        return "PROT"
    return "BULK"


def runs(states, times):
    """Collapse a state sequence into (state, t_start, t_end) runs."""
    out = []
    cur, t0 = states[0], times[0]
    for s, t in zip(states[1:], times[1:]):
        if s != cur:
            out.append((cur, t0, t))
            cur, t0 = s, t
    out.append((cur, t0, times[-1]))
    return out


def analyse(name, r, psf, dcds):
    t_start = time.perf_counter()
    u = mda.Universe(psf, dcds)
    seg = pick_seg(u)
    nf = len(u.trajectory)
    print(f"\n  [{name} r{r}]  loading {nf} frames ({nf*0.1:.0f} ns) "
          f"from {len(dcds)} dcd, sampling every {STRIDE*0.1:.1f} ns ...",
          flush=True)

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
    phos = u.select_atoms("resname POPC and name P")
    ex = u.select_atoms(f"segid {seg} and resid 453 457 and name CA")
    inn = u.select_atoms(f"segid {seg} and resid 290 291 and name CA")
    ion902 = u.select_atoms("resname SOD and resid 902")
    ion901 = u.select_atoms("resname SOD and resid 901")
    allsod = u.select_atoms("resname SOD")
    if not len(ion902):
        print(f"  [{name} r{r}] no SOD 902")
        return

    n = len(u.trajectory)
    st902, st901, z902, times, na3_any = [], [], [], [], []
    sign = 1.0
    for ts in u.trajectory[:n:STRIDE]:
        box = ts.dimensions
        mid = float(np.mean(phos.positions[:, 2])) if len(phos) else 0.0
        if len(ex) and len(inn):
            sign = 1.0 if np.mean(ex.positions[:, 2]) > np.mean(
                inn.positions[:, 2]) else -1.0
        p = ion902.positions[:1]
        st902.append(classify(p, na3, na2, prot, box))
        z902.append(sign * (float(p[0, 2]) - mid))
        if len(ion901):
            st901.append(classify(ion901.positions[:1], na3, na2, prot, box))
        # is ANY sodium in Na3 this frame?
        sat = np.zeros(len(allsod), int)
        for m in na3:
            sat += (distance_array(allsod.positions, m.positions,
                                   box=box).min(axis=1) < RC).astype(int)
        na3_any.append(bool(sat.max() >= MIN_RES))
        times.append(ts.frame * 0.1)

    times = np.array(times)
    st902 = np.array(st902)
    na3_any = np.array(na3_any)

    print(f"      done in {time.perf_counter()-t_start:.0f} s "
          f"({len(times)} samples)")

    # state fractions per window
    edges = [(0, _W), (_W, 500), (500, 800), (800, 1000)]
    hdr = "".join(f"{f'{a:g}-{b:g}':>12}" for a, b in edges if a < times[-1])
    print(f"      SOD902 state {hdr}")
    for s in ("NA3", "NA2", "PROT", "BULK"):
        row = ""
        for a, b in edges:
            if a >= times[-1]:
                continue
            k = (times >= a) & (times < b)
            row += f"{100.0*(st902[k] == s).mean():11.1f}%" if k.sum() else \
                   f"{'-':>12}"
        print(f"      {s:<12} {row}")

    # itinerary
    seq = [x for x in runs(list(st902), list(times)) if x[2] - x[1] >= 1.0]
    short = " -> ".join(f"{s}({t0:.0f}-{t1:.0f})" for s, t0, t1 in seq[:8])
    print(f"      itinerary: {short}" + (" ..." if len(seq) > 8 else ""))

    # exit side, if it ever reaches bulk
    kb = np.where(st902 == "BULK")[0]
    if len(kb):
        z = z902[kb[0]]
        side = "EXTRACELLULAR" if z > 0 else "INTRACELLULAR"
        print(f"      first BULK at {times[kb[0]]:.0f} ns, "
              f"z = {z:+.1f} A -> {side}")
        # did it pass through NA2 before leaving?
        pre = st902[:kb[0]]
        print(f"      passed through NA2 before leaving: "
              f"{'YES' if 'NA2' in pre else 'NO'}")
    else:
        print(f"      never reaches bulk; final state {st902[-1]}")

    # one-way?
    k_last = times >= max(0.0, times[-1] - 100)
    print(f"      ANY sodium in Na3 over last 100 ns: "
          f"{100.0*na3_any[k_last].mean():.1f}%  "
          f"(SOD902 {100.0*(st902[k_last] == 'NA3').mean():.1f}%)")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    if "--all" in sys.argv:
        order = ALL_ORDER
    elif args:
        order = [a for a in args if a in ALL_ORDER]
    else:
        order = DEFAULT_ORDER
    inv = discover()
    print("=" * 78)
    print("Na3 ION FATE - release along the path, or model relaxation?")
    print(f"systems: {', '.join(order)}   "
          f"(add names, or --all, to include the shorter runs)")
    print("=" * 78)
    for s in order:
        if s not in inv:
            continue
        print(f"\n--- {s} ---")
        for r in sorted(inv[s]):
            psf, dcds = inv[s][r]
            try:
                analyse(s, r, psf, dcds)
            except Exception as e:
                print(f"  [{s} r{r}] FAILED: {e}")
    print("\n" + "=" * 78)
    print("READ: NA3 -> NA2 -> BULK on the INTRACELLULAR side, with NA2")
    print("passed through, supports release along the transport path.")
    print("Straight NA3 -> PROT/BULK, or exit EXTRACELLULAR, supports")
    print("relaxation of a modelled ion placement.")


if __name__ == "__main__":
    main()