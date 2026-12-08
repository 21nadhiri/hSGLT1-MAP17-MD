#!/usr/bin/env python3
"""
bsa_interface.py -- buried surface area of a two-chain interface, reported under
BOTH conventions so the denominator of any percentage is never ambiguous.

Why this exists
---------------
"PISA assigns X A^2 of buried surface area, of which TM13 accounts for Y A^2 (Z%)"
is ambiguous unless it says which X the percentage is taken over. Three different
numbers are in circulation for the same interface:

    dSASA_A   buried on chain A only          (A's contribution)
    dSASA_B   buried on chain B only          (B's contribution)
    total     dSASA_A + dSASA_B               ("total buried surface area")
    interface (dSASA_A + dSASA_B) / 2         (PISA's "Interface area")

A TM13 percentage is only meaningful against dSASA_A, because TM13 is part of
chain A and can only bury chain-A surface. Quoting it against `total` or
`interface` understates it by roughly a factor of two.

Method: Shrake-Rupley numerical SASA (Shrake & Rupley, J Mol Biol 79:351, 1973)
as implemented in Biopython's Bio.PDB.SASA, probe radius 1.4 A. Hydrogens and
waters are stripped so the result is comparable with PISA, which works on
heavy atoms.

    BSA(residue) = SASA(residue | chain alone) - SASA(residue | complex)

Usage
-----
    # crystal structure
    python bsa_interface.py --pdb 7wmv.pdb --chain-a A --chain-b B \\
        --region 641-664 --region-name TM13

    # same quantity averaged over an MD trajectory
    python bsa_interface.py --psf step5_input.psf --traj prod_r1.dcd \\
        --seg-a PROA --seg-b PROB --region 641-664 --region-name TM13 \\
        --stride 10

    # compare the two and get the correlation quoted in the paper
    python bsa_interface.py ... --compare crystal_per_residue.csv
"""
import argparse, os, sys, warnings
import numpy as np

PROBE = 1.40
N_POINTS = 960          # Shrake-Rupley sphere points; 960 is Biopython's default-ish


def parse_region(spec):
    lo, hi = spec.split("-")
    return int(lo), int(hi)


# ----------------------------------------------------------------- crystal ---
def sasa_per_residue(structure, level="R"):
    from Bio.PDB.SASA import ShrakeRupley
    sr = ShrakeRupley(probe_radius=PROBE, n_points=N_POINTS)
    sr.compute(structure, level=level)
    return structure


def load_clean(path, keep_chains):
    """Read a PDB/mmCIF, keep the named chains, drop waters, hetero and hydrogens."""
    from Bio.PDB import PDBParser, MMCIFParser, Select, PDBIO
    warnings.simplefilter("ignore")
    parser = MMCIFParser(QUIET=True) if path.lower().endswith((".cif", ".mmcif")) \
        else PDBParser(QUIET=True)
    s = parser.get_structure("x", path)
    model = next(s.get_models())
    for ch in list(model):
        if ch.id not in keep_chains:
            model.detach_child(ch.id)
            continue
        for res in list(ch):
            if res.id[0] != " ":                     # HETATM, waters, ions
                ch.detach_child(res.id)
                continue
            for at in list(res):
                if at.element == "H":
                    res.detach_child(at.get_id())
    present = [c.id for c in model]
    missing = [c for c in keep_chains if c not in present]
    if missing:
        sys.exit(f"ABORT: chain(s) {missing} not found in {path}; present: {present}")
    return s, model


def chain_only(path, chain):
    s, model = load_clean(path, [chain])
    return s


def crystal_bsa(path, ca, cb, region, region_name):
    import copy
    s_cplx, model = load_clean(path, [ca, cb])
    sasa_per_residue(s_cplx)
    cplx = {(ch.id, r.id[1]): r.sasa for ch in model for r in ch}

    alone = {}
    for c in (ca, cb):
        s1 = chain_only(path, c)
        sasa_per_residue(s1)
        m1 = next(s1.get_models())
        for ch in m1:
            for r in ch:
                alone[(ch.id, r.id[1])] = r.sasa

    per_res = {k: alone[k] - cplx[k] for k in cplx if k in alone}
    dA = sum(v for (c, _), v in per_res.items() if c == ca)
    dB = sum(v for (c, _), v in per_res.items() if c == cb)

    print(f"\n=== {os.path.basename(path)}: chain {ca} vs chain {cb} "
          f"(Shrake-Rupley, probe {PROBE} A, heavy atoms) ===")
    print(f"  buried on chain {ca} (dSASA_A) : {dA:9.1f} A^2")
    print(f"  buried on chain {cb} (dSASA_B) : {dB:9.1f} A^2")
    print(f"  total buried (A + B)           : {dA+dB:9.1f} A^2")
    print(f"  interface area, PISA convention: {(dA+dB)/2:9.1f} A^2   <- PISA 'Interface area'")

    if region:
        lo, hi = region
        reg = sum(v for (c, r), v in per_res.items() if c == ca and lo <= r <= hi)
        print(f"\n  {region_name} ({ca} {lo}-{hi})             : {reg:9.1f} A^2")
        print(f"    as % of chain {ca}'s buried surface : {100*reg/dA:6.1f} %   <- the ONLY "
              f"denominator that makes sense for {region_name}")
        print(f"    as % of total buried               : {100*reg/(dA+dB):6.1f} %")
        print(f"    as % of PISA interface area        : {100*reg/((dA+dB)/2):6.1f} %")
        print(f"\n  Quote the first of those three, and say so explicitly in the text.")
    return per_res, dA, dB


# ---------------------------------------------------------------------- MD ---

# --------------------------------------------------------------- fast SASA ---
# Vectorised Shrake-Rupley. Validated against Bio.PDB.SASA on PDB 7WMV:
# totals agree to 0.01 %. Used for the trajectory loop, where Biopython's
# per-frame Structure building and PDB round-trip dominate the cost.
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.20}


def _golden(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


def sasa_fast(coords, radii, probe=PROBE, n_points=N_POINTS):
    from scipy.spatial import cKDTree
    R = radii + probe
    sph = _golden(n_points)
    tree = cKDTree(coords)
    nbrs = tree.query_ball_point(coords, r=2 * R.max())
    out = np.empty(len(coords))
    for i, nb in enumerate(nbrs):
        nb = [j for j in nb if j != i]
        pts = coords[i] + R[i] * sph
        if nb:
            d = np.linalg.norm(pts[:, None, :] - coords[nb][None, :, :], axis=2)
            acc = (d >= R[nb][None, :]).all(axis=1)
        else:
            acc = np.ones(n_points, bool)
        out[i] = 4 * np.pi * R[i] ** 2 * acc.mean()
    return out


def elements_from_names(names):
    out = []
    for nm in names:
        c = next((ch for ch in nm if ch.isalpha()), "C")
        out.append(VDW.get(c.upper(), 1.70))
    return np.array(out)


def md_bsa(psf, dcds, segs_a, seg_b, stride, maxframes, label_a="A", label_b="B",
           region=None, shell=12.0, n_points=N_POINTS):
    """Mean per-residue BSA over a trajectory.

    Only the interface region is scored: whole residues within `shell` of the
    region of interest or of the partner. SASA is local, so atoms beyond about
    2*(r_vdW + probe) ~ 6.4 A cannot affect it; a 12 A shell therefore returns
    the same answer as the whole protein. Checked on 7WMV, where an 8 A shell
    reproduced the full-protein TM13 BSA to 0.00 % using 933 atoms of 4862.
    """
    import MDAnalysis as mda
    from scipy.spatial import cKDTree
    warnings.simplefilter("ignore")
    u = mda.Universe(psf, dcds)
    gA = u.select_atoms(f"protein and segid {' '.join(segs_a)} and not name H*")
    gB = u.select_atoms(f"protein and segid {seg_b} and not name H*")
    if len(gA) == 0 or len(gB) == 0:
        sys.exit(f"ABORT: empty selection. transporter {segs_a} -> {len(gA)} atoms, "
                 f"MAP17 {seg_b} -> {len(gB)} atoms. Segids present: "
                 f"{sorted(set(u.atoms.segids))}")
    if len(segs_a) > 1:
        seen = {}
        for sg in segs_a:
            rs = set(u.select_atoms(f"segid {sg} and name CA").resids.tolist())
            for other, ors in seen.items():
                clash = rs & ors
                if clash:
                    sys.exit(f"ABORT: segids {other} and {sg} share residue numbers "
                             f"{sorted(clash)[:8]}. Per-residue BSA would merge them.")
            seen[sg] = rs

    # ---- fix the interface region once, from the first frame ----
    u.trajectory[0]
    lo, hi = region if region else (gA.resids.min(), gA.resids.max())
    core = gA[(gA.resids >= lo) & (gA.resids <= hi)] + gB
    tree = cKDTree(np.vstack([gA.positions, gB.positions]))
    near = set()
    for pt in core.positions:
        near.update(tree.query_ball_point(pt, shell))
    allat = gA + gB
    keep_res = {(allat[i].segid, allat[i].resid) for i in near}
    keep_mask = np.fromiter(
        ((sg, rd) in keep_res for sg, rd in zip(allat.segids, allat.resids)),
        bool, count=len(allat))
    sel = allat[keep_mask]
    isA = np.array([at.segid in segs_a for at in sel])
    radii = elements_from_names(sel.names)
    resids = sel.resids
    print(f"   {u.trajectory.n_frames} frames on disk; interface shell {shell:g} A keeps "
          f"{len(sel)} of {len(allat)} atoms ({isA.sum()} transporter, {(~isA).sum()} MAP17)",
          flush=True)

    frames = list(range(0, u.trajectory.n_frames, stride))[:maxframes]
    acc = {}
    for i, fi in enumerate(frames, 1):
        u.trajectory[fi]
        X = sel.positions.astype(float)
        cp = sasa_fast(X, radii, PROBE, n_points)
        al = np.empty(len(X))
        al[isA] = sasa_fast(X[isA], radii[isA], PROBE, n_points)
        al[~isA] = sasa_fast(X[~isA], radii[~isA], PROBE, n_points)
        d = al - cp
        for k in range(len(X)):
            key = (label_a if isA[k] else label_b, int(resids[k]))
            acc.setdefault(key, []).append(d[k])
        if i % 10 == 0 or i == len(frames):
            print(f"   {i}/{len(frames)} frames", flush=True)
    # sum atom contributions per residue, then average over frames
    nf = len(frames)
    per = {}
    for key, vals in acc.items():
        per[key] = per.get(key, 0.0) + float(np.sum(vals)) / nf
    dA = sum(v for (c, _), v in per.items() if c == label_a)
    dB = sum(v for (c, _), v in per.items() if c == label_b)
    print(f"   buried: transporter {dA:8.1f} A^2, MAP17 {dB:8.1f} A^2, "
          f"total {dA+dB:8.1f} A^2, PISA-convention interface {(dA+dB)/2:8.1f} A^2")
    return per, dA, dB


def compare(cryst, md, region, region_name, ca):
    from scipy.stats import pearsonr
    lo, hi = region
    keys = [k for k in cryst if k[0] == ca and lo <= k[1] <= hi and k in md]
    if len(keys) < 3:
        print("\n  too few shared residues to correlate"); return
    x = np.array([cryst[k] for k in keys]); y = np.array([md[k] for k in keys])
    r, p = pearsonr(x, y)
    nz = x > 1.0
    dev = 100*np.abs(y[nz]-x[nz])/x[nz]
    print(f"\n=== crystal vs MD, {region_name} per-residue BSA ===")
    print(f"  residues compared : {len(keys)}")
    print(f"  Pearson r         : {r:+.3f}  (p = {p:.1e})")
    print(f"  median deviation  : {np.median(dev):.0f} %   (over {nz.sum()} residues with "
          f"crystal BSA > 1 A^2)")
    print(f"\n  {'resid':>6} {'crystal':>9} {'MD':>9} {'dev %':>7}")
    for k in sorted(keys, key=lambda z: z[1]):
        d = 100*abs(md[k]-cryst[k])/cryst[k] if cryst[k] > 1.0 else float('nan')
        print(f"  {k[1]:6d} {cryst[k]:9.1f} {md[k]:9.1f} {d:7.0f}")


TM13 = {"hSGLT1": (641, 664), "hSGLT2": (649, 672)}   # +8 register, Trp641/Trp649 anchor


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", help="cryo-EM structure for the reference interface")
    ap.add_argument("--chain-a", default="A", help="transporter chain in --pdb")
    ap.add_argument("--chain-b", default="B", help="MAP17 chain in --pdb")
    ap.add_argument("--config", default="paper1_systems.json",
                    help="paper1_systems.json; psf, dcd list and segids are read from it")
    ap.add_argument("--system", help="one system name, or use --all")
    ap.add_argument("--all", action="store_true",
                    help="every system in the config that has a MAP17 segid")
    ap.add_argument("--replica", default=None, help="replica key (default: the first)")
    ap.add_argument("--stride", type=int, default=20)
    ap.add_argument("--maxframes", type=int, default=50)
    ap.add_argument("--region", help="override the TM13 range, e.g. 641-664")
    ap.add_argument("--region-name", default="TM13")
    ap.add_argument("--shell", type=float, default=12.0,
                    help="interface shell in A for the trajectory scoring (default 12)")
    ap.add_argument("--n-points", type=int, default=N_POINTS,
                    help=f"Shrake-Rupley sphere points (default {N_POINTS}; 256 is ~1%% "
                         f"and much faster)")
    a = ap.parse_args()

    cryst = None
    if a.pdb:
        reg = parse_region(a.region) if a.region else TM13["hSGLT1"]
        cryst, _, _ = crystal_bsa(a.pdb, a.chain_a, a.chain_b, reg, a.region_name)

    if not (a.system or a.all):
        if not a.pdb:
            ap.error("give --pdb, or --system/--all, or both")
        return

    sys.path.insert(0, os.path.dirname(os.path.abspath(a.config)) or ".")
    import paper1_analysis as P
    cfg = P.load_config(a.config)
    names = ([s_ for s_, S in cfg["systems"].items() if S.get("map17_segid")]
             if a.all else [a.system])
    for name in names:
        S = cfg["systems"].get(name)
        if S is None:
            sys.exit(f"ABORT: '{name}' not in {a.config}. Defined: "
                     f"{', '.join(sorted(cfg['systems']))}")
        mp = S.get("map17_segid")
        if not mp:
            print(f"\n--- {name}: no MAP17 in this system, skipped ---"); continue
        base = P.sysdir(cfg, name)
        psf = os.path.join(base, S["psf"])
        rep = a.replica or sorted(S["replicas"])[0]
        dcds = P.expand(S["replicas"][rep]["dcd"], base)
        para = S.get("paralogue", "hSGLT1").replace("_T395A", "")
        reg = parse_region(a.region) if a.region else TM13.get(para, TM13["hSGLT1"])
        print(f"\n=== {name} ({para}), replica {rep} ===")
        print(f"   transporter segids {S['transporter_segids']}, MAP17 segid {mp}")
        print(f"   {a.region_name} residues {reg[0]}-{reg[1]}")
        md, dA, dB = md_bsa(psf, dcds, S["transporter_segids"], mp,
                            a.stride, a.maxframes, a.chain_a, a.chain_b,
                            region=reg, shell=a.shell, n_points=a.n_points)
        lo, hi = reg
        regsum = sum(v for (c, r), v in md.items() if c == a.chain_a and lo <= r <= hi)
        print(f"   {a.region_name} buried {regsum:8.1f} A^2 = "
              f"{100*regsum/dA:.1f} % of the transporter's buried surface")
        if cryst and para == "hSGLT1":
            compare(cryst, md, reg, a.region_name, a.chain_a)


if __name__ == "__main__":
    main()