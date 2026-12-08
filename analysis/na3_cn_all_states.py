#!/usr/bin/env python3
"""
na3_cn_all_states.py  (v2 - self-discovering)

STEP 1 of the revision: resolve the occluded-state contradiction (reviewer M1).

v2 no longer assumes a directory layout. It walks BASE, finds every
step5_input.psf, locates the DCDs beneath it, infers the system name and
replica index from the path, and prints the inventory before analysing.

  python na3_cn_all_states.py --list     # show what it found, analyse nothing
  python na3_cn_all_states.py            # discover, then analyse

If a system is mislabelled in the inventory, fix NAME_RULES at the top
(first matching rule wins) and re-run.

Computes, per system and replica over the matched window (300 ns; MATCH_NS=<ns> overrides):
  1. Na3 bound fraction        (paper definition: >=2 of 3 markers within rc)
  2. Na3 coordination number   split into CN_protein and CN_water
  3. Per-ligand contact fraction over Na3-BOUND frames, auto-discovered,
     so the answer does not depend on guessing the ligand list.

The M1 question: in the OCCLUDED state Thr395 Og1 sits 4.7-4.8 A away, yet
Na3 is occupied 66-94% of frames. WHICH oxygen completes that shell instead?

Run on WCSS:
    mamba activate mdanalysis
    python na3_cn_all_states.py 2>&1 | tee na3_cn_all_states.log
"""

import os
import re
import sys
import glob
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

# ----------------------------------------------------------------------------
BASE = os.environ.get("SGLT_MD_ROOT", "/path/to/trajectories")

RC = 3.13          # first-shell cutoff, A
MIN_RES = 2        # markers required for "bound"
NFRAMES = int(round((float(__import__("os").environ.get("MATCH_NS") or 0) or 300.0) / 0.1))   # 300 ns at 100 ps/frame unless MATCH_NS is set
# Ground truth established from psf_inventory.py (atom counts match Table 8):
#   SGLT1R  = apo      (122485 atoms, no MAP17 segment)
#   SGLT17R = complex  (123418 atoms, PROB = MAP17, 34 res, resid 22-55)
# Keyed on the first path component under BASE; overrides any heuristic.
DIR_MAP = {
    "SGLT1R":  "apo",
    "SGLT17R": "complex",
    "7YNI":    "occluded",
    "7SLA":    "inward",
    "T395A":   "t395a",
    "t1dapa":  "dapa",
    "t2dapa":  "dapa_sglt2",
}

# NOTE (segid trap): in t1dapa the transporter is split PROA(18-482) +
# PROB(483-575) + PROC(621-664) and MAP17 is PROD. The Na2/Na3 markers all
# fall inside PROA, so sodium analysis is safe, but TM13 (650-664) is in
# PROC. Never assume PROA/PROB across systems - resolve by residue.
SEG_CANDIDATES = ["PROA", "PRO1", "A"]   # fallback only

# First matching rule wins. Tested against the lowercased path.
NAME_RULES = [
    ("t395a",      ["t395a"]),
    ("dapa_sglt2", ["t2dapa", "sglt2-dapa", "dapa_sglt2"]),
    ("dapa",       ["dapa", "t1dapa"]),
    ("occluded",   ["7yni"]),
    ("inward",     ["7sla"]),
    ("complex",    ["sglt1-map17", "sglt1_map17", "map17"]),
    ("apo",        ["sglt1"]),
]

# systems analysed for Na3 (hSGLT2 excluded: different residue numbering)
NA3_SYSTEMS = ["apo", "complex", "dapa", "t395a", "occluded", "inward"]
NO_THR395 = {"t395a"}

REP_PATTERNS = [r"replica[_\-]?(\d+)", r"/r(\d+)/", r"rep[_\-]?(\d+)", r"run[_\-]?(\d+)"]


def infer_name(path):
    low = path.lower()
    for name, keys in NAME_RULES:
        if any(k in low for k in keys):
            return name
    return None


def infer_replica(path):
    for pat in REP_PATTERNS:
        m = re.search(pat, path.lower())
        if m:
            return int(m.group(1))
    return None


def is_excluded(path):
    """Metadynamics walkers and equilibration are not production data."""
    low = path.replace("\\", "/").lower()
    if "/meta/" in low or low.endswith("/meta"):
        return True
    base = os.path.basename(low)
    if base.startswith("step6") or "equilibration" in base:
        return True
    return False


def psf_facts(psf):
    """Topology only: transporter segid, MAP17 segid and span, key residues."""
    out = dict(map17=None, m17seg=None, m17span=None, natoms=0,
               res395=None, res204=None, seg=None)
    try:
        u = mda.Universe(psf)
    except Exception:
        return out
    out["natoms"] = len(u.atoms)
    seg = pick_seg(u)
    out["seg"] = seg
    s17, n17, lo, hi = find_map17(u, seg)
    out["map17"] = s17 is not None
    out["m17seg"] = s17
    if s17:
        out["m17span"] = f"{lo}-{hi} ({n17} res)"
    if seg:
        for rid, key in ((395, "res395"), (204, "res204")):
            sel = u.select_atoms(f"segid {seg} and resid {rid}")
            if len(sel):
                out[key] = sel.residues[0].resname
    return out


def classify(relpath, facts):
    """Directory name decides (ground truth); PSF facts are for verification."""
    first = relpath.replace("\\", "/").split("/")[0]
    if first in DIR_MAP:
        return DIR_MAP[first]
    low = relpath.lower()
    if "t395a" in low:
        return "t395a"
    if "t2dapa" in low:
        return "dapa_sglt2"
    if "dapa" in low:
        return "dapa"
    if "7yni" in low:
        return "occluded"
    if "7sla" in low:
        return "inward"
    if facts.get("map17") is True:
        return "complex"
    if facts.get("map17") is False:
        return "apo"
    return infer_name(relpath)


def discover(base):
    """Return {system: {replica: (psf, [dcds], facts)}}."""
    inv = {}
    psfs = [p for p in glob.glob(os.path.join(base, "**", "step5_input.psf"),
                                 recursive=True) if not is_excluded(p)]
    for psf in sorted(psfs):
        psfdir = os.path.dirname(psf)
        facts = psf_facts(psf)
        sysname = classify(os.path.relpath(psf, base), facts)
        if sysname is None:
            continue
        dcds = [d for d in glob.glob(os.path.join(psfdir, "**", "*.dcd"),
                                     recursive=True) if not is_excluded(d)]
        # production files are named *_prod.dcd in some replicas and *_pro.dcd
        # in others (t1dapa r2/r3), and prodN.dcd in the 7YNI/7SLA/T395A runs.
        # Match the "pro" stem so every convention is caught; equilibration and
        # metadynamics are already removed by is_excluded().
        prod = [d for d in dcds if "pro" in os.path.basename(d).lower()]
        dcds = prod if prod else dcds
        byrep = {}
        for d in sorted(dcds):
            r = infer_replica(os.path.relpath(d, psfdir)) or infer_replica(d) or 1
            byrep.setdefault(r, []).append(d)
        if byrep:
            inv.setdefault(sysname, {})
            for r, ds in byrep.items():
                if r not in inv[sysname] or len(ds) > len(inv[sysname][r][1]):
                    inv[sysname][r] = (psf, sorted(ds), facts)
    return inv


def print_inventory(inv):
    print("=" * 74)
    print("DISCOVERED INVENTORY")
    print("=" * 74)
    if not inv:
        print(f"  nothing found under {BASE}")
        print("  -> check BASE, or that *.psf / *.dcd exist beneath it")
        return
    for s in sorted(inv):
        f0 = inv[s][sorted(inv[s])[0]][2]
        print(f"\n{s}:   atoms={f0.get('natoms')} seg={f0.get('seg')} "
              f"MAP17={f0.get('m17seg')} span={f0.get('m17span')} "
              f"res204={f0.get('res204')} res395={f0.get('res395')}")
        for r in sorted(inv[s]):
            psf, dcds, _ = inv[s][r]
            # frames inferred from file size: natoms * 3 coords * 4 bytes
            na = inv[s][r][2].get("natoms") or 0
            per = na * 12
            est = sum(max(0, os.path.getsize(d) - 276) // per
                      for d in dcds) if per else 0
            print(f"   r{r}: {len(dcds)} dcd, ~{est} frames "
                  f"(~{est * 0.1:.0f} ns)   psf={os.path.relpath(psf, BASE)}")
            for d in dcds[:4]:
                print(f"        dcd={os.path.relpath(d, BASE)}")
            if len(dcds) > 4:
                print(f"        ... +{len(dcds) - 4} more dcd")
    print("\nCheck the bracketed facts: 'complex' must show MAP17=True and the")
    print("apo system MAP17=False; hSGLT1 systems show res204=ASP, and res395")
    print("is THR except in t395a (ALA). Fix classify() if any row is wrong.")


def pick_seg(u):
    """Segid holding the Na3 markers: must contain resid 204 AND 396.

    Resolved by residue, not by name, because t1dapa splits the transporter
    across PROA/PROB/PROC and names MAP17 PROD.
    """
    segs = sorted({a.segid for a in u.atoms if a.segid})
    for s in segs:
        if not len(u.select_atoms(f"segid {s} and protein")):
            continue
        if (len(u.select_atoms(f"segid {s} and resid 204")) and
                len(u.select_atoms(f"segid {s} and resid 396"))):
            return s
    for s in SEG_CANDIDATES:
        if len(u.select_atoms(f"segid {s} and protein")) > 0:
            return s
    return None


def find_map17(u, main):
    """MAP17 = a protein segment, not the transporter, with max resid <= 120.

    In these builds MAP17 is modelled as only 28-34 residues (resid 22-55,
    or 27-54 in 7YNI), so a residue-count floor misses it; the resid range
    is the reliable signal and also excludes transporter fragments such as
    t1dapa PROB(483-575) and PROC(621-664).
    """
    for s in sorted({a.segid for a in u.atoms if a.segid}):
        if s == main:
            continue
        sel = u.select_atoms(f"segid {s} and protein")
        if len(sel) and sel.residues.resids.max() <= 120:
            return s, len(sel.residues), int(sel.residues.resids.min()), \
                int(sel.residues.resids.max())
    return None, 0, None, None


def oxy_label(at):
    return f"{at.resname}{at.resid}:{at.name}"


def analyse(sysname, r, psf, dcds):
    try:
        u = mda.Universe(psf, dcds)
    except Exception as e:
        print(f"  [{sysname} r{r}] LOAD FAILED: {e}")
        return None

    seg = pick_seg(u)
    if seg is None:
        print(f"  [{sysname} r{r}] SKIP - no protein segid found")
        return None

    marker_sels = [f"segid {seg} and resid 204 and name OD1 OD2",
                   f"segid {seg} and resid 396 and name OG"]
    if sysname not in NO_THR395:
        marker_sels.insert(1, f"segid {seg} and resid 395 and name OG1")
    markers = [u.select_atoms(s) for s in marker_sels]
    markers = [m for m in markers if len(m) > 0]
    if len(markers) < 2:
        print(f"  [{sysname} r{r}] SKIP - marker atoms missing (segid {seg})")
        return None

    sodium = u.select_atoms("resname SOD")
    prot_o = u.select_atoms(f"segid {seg} and name O OD1 OD2 OG OG1 OE1 OE2 OH")
    wat_o = u.select_atoms("resname TIP3 and name OH2")
    if len(sodium) == 0:
        print(f"  [{sysname} r{r}] SKIP - no SOD ions")
        return None

    nb, cn_p, cn_w, lig = 0, [], [], {}
    nf = min(NFRAMES, len(u.trajectory))
    for ts in u.trajectory[:nf]:
        box = ts.dimensions
        # vectorised over every sodium at once: one distance_array per marker
        sod_pos = sodium.positions
        sat = np.zeros(len(sodium), dtype=int)
        for m in markers:
            d = distance_array(sod_pos, m.positions, box=box)
            sat += (d.min(axis=1) < RC).astype(int)
        bi = int(np.argmax(sat))
        if sat[bi] < MIN_RES:
            continue
        nb += 1
        pos = sod_pos[bi][None, :]
        dp = distance_array(pos, prot_o.positions, box=box)[0]
        dw = distance_array(pos, wat_o.positions, box=box)[0]
        cn_p.append(int((dp < RC).sum()))
        cn_w.append(int((dw < RC).sum()))
        for idx in np.where(dp < RC)[0]:
            k = oxy_label(prot_o[idx])
            lig[k] = lig.get(k, 0) + 1

    if nb == 0:
        print(f"  [{sysname} r{r}] frames={nf}  Na3 never bound")
        return dict(sys=sysname, rep=r, nf=nf, bound=0.0,
                    cnp=float("nan"), cnw=float("nan"), ligands={})

    res = dict(sys=sysname, rep=r, nf=nf, bound=100.0 * nb / nf,
               cnp=float(np.mean(cn_p)), cnw=float(np.mean(cn_w)),
               ligands={k: 100.0 * v / nb for k, v in lig.items()})
    print(f"  [{sysname} r{r}] frames={nf} bound={res['bound']:.1f}%  "
          f"CNprot={res['cnp']:.2f} CNwater={res['cnw']:.2f} "
          f"CNtot={res['cnp'] + res['cnw']:.2f}")
    for k, v in sorted(res["ligands"].items(), key=lambda kv: -kv[1])[:8]:
        print(f"        {k:<16s} {v:5.1f}%")
    return res


def main():
    inv = discover(BASE)
    print_inventory(inv)
    if "--list" in sys.argv:
        return
    if not inv:
        sys.exit(1)

    allres = []
    print("\n" + "=" * 74)
    print(f"Na3 coordination - {NFRAMES * 0.1:.0f} ns matched window, rc = 3.13 A")
    print("=" * 74)
    for s in NA3_SYSTEMS:
        if s not in inv:
            print(f"\n--- {s} --- (not discovered)")
            continue
        print(f"\n--- {s} ---")
        for r in sorted(inv[s]):
            psf, dcds, _ = inv[s][r]
            out = analyse(s, r, psf, dcds)
            if out:
                allres.append(out)

    print("\n" + "=" * 74)
    print("SUMMARY - Na3 coordination (means over bound frames)")
    print("=" * 74)
    print(f"{'System':<12}{'bound % (r1/r2/r3)':>24}{'CNprot':>9}"
          f"{'CNwater':>9}{'CNtot':>9}")
    for s in NA3_SYSTEMS:
        rs = sorted([x for x in allres if x["sys"] == s], key=lambda x: x["rep"])
        if not rs:
            continue
        b = " / ".join(f"{x['bound']:.1f}" for x in rs)
        ok = [x for x in rs if x["bound"] > 0]
        if ok:
            cp = np.mean([x["cnp"] for x in ok])
            cw = np.mean([x["cnw"] for x in ok])
            print(f"{s:<12}{b:>24}{cp:>9.2f}{cw:>9.2f}{cp + cw:>9.2f}")
        else:
            print(f"{s:<12}{b:>24}{'-':>9}{'-':>9}{'-':>9}")

    print("\n" + "=" * 74)
    print("M1 CHECK - what completes the Na3 shell without Thr395 Og1?")
    print("=" * 74)
    for s in ("occluded", "t395a", "complex"):
        rs = [x for x in allres if x["sys"] == s and x["bound"] > 0]
        if not rs:
            continue
        agg = {}
        for x in rs:
            for k, v in x["ligands"].items():
                agg.setdefault(k, []).append(v)
        print(f"\n{s}: mean contact % over Na3-bound frames (n_rep={len(rs)})")
        for k, vals in sorted(agg.items(), key=lambda kv: -np.mean(kv[1]))[:10]:
            m = np.mean(vals)
            if m >= 5.0:
                print(f"   {k:<16s} {m:5.1f}%")
        thr = [np.mean(v) for k, v in agg.items() if k.upper().startswith("THR395")]
        print(f"   --> Thr395 OG1 in shell: {thr[0]:.1f}%" if thr
              else "   --> Thr395 OG1 NEVER in shell")

    np.save("na3_cn_all_states.npy", np.array(allres, dtype=object))
    print("\nSaved raw results to na3_cn_all_states.npy")


if __name__ == "__main__":
    main()