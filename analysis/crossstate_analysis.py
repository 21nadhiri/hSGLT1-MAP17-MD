#!/usr/bin/env python3
"""
crossstate_analysis.py -- cross-conformational-state descriptive analysis for the
human SGLT1 transport cycle (outward / occluded / inward) and the T395A variant.

Built ON TOP OF the verified paper1_analysis.py: it re-uses that module's config
loader, path expansion and constants, so the sodium-site occupancy / coordination /
Thr395 analysis stays in paper1_analysis.py (run it on the new systems via the patched
config). This file ADDS only the conformational descriptors that Paper 1 did not have:

  1. CA RMSF per residue  (two-pass: superpose to the MEAN structure, then fluctuate
     about it -- the standard definition; flexible termini `rmsd_exclude` dropped).
  2. RMSD of each trajectory to the three conformational ENDPOINTS
     (outward 7WMV, occluded 7YNI, inward 7SLA), minimised on the common transporter
     CA set -> places every system on the alternating-access cycle.
  3. Gate collective variables: extracellular- and intracellular-gate COM distances
     from a literature-defined residue set (Cui et al., Nat. Commun. 2023), VERIFIED
     on load (every residue's identity is printed; a missing residue aborts).

METHOD NOTES (why this matches the systems and what to expect)
  * PBC: the production runs use wrapAll/wrapWater OFF, so each protein is already whole
    -- superposition is valid directly. The script still CHECKS this per replica
    (largest consecutive CA(i)-CA(i+1) distance) and aborts with guidance if a protein
    looks periodically split, so a fit is never done on a wrapped molecule.
  * Superposition uses MDAnalysis' Kabsch (align.rotation_matrix / rms.rmsd), the same
    routines Paper 1 already relies on.
  * n = 3: every quantity is reported per replica AND as an across-replica mean +/- SEM
    with a Student-t 95% CI (df = n-1), exactly as paper1_analysis.py does. A result
    that is not reproducible across the three replicas is not a result.
  * Expected signatures: RMSD-to-endpoint should be LOWEST for the state a trajectory
    was built in and stay flattest there; the outer-gate CV should be larger in the
    outward state and the inner-gate CV larger in the inward state (alternating access);
    EL5c (read straight off the RMSF trace) is the most mobile extracellular element.

    python crossstate_analysis.py --config paper1_systems.json --system inward \
           --refs outward=/path/7WMV.pdb occluded=/path/7YNI.pdb inward=/path/7SLA.pdb \
           --out crossstate_results
"""
import os
import sys
import json
import argparse
import warnings
from collections import OrderedDict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_analysis as P   # noqa: E402  (config loader, expand, sysdir, AKMA_PS, T975)

# --- gate collective variables (hSGLT1 / T395A share numbering) -------------
# Residues that form the two gates of hSGLT1, from Cui et al., Nat. Commun. 14, 2920
# (2023), occluded-state gating analysis. Each gate CV is the distance between the
# centres of mass of group A and group B CA atoms. VERIFY the printed resnames before
# trusting the numbers; edit here if your numbering differs.
GATES_HSGLT1 = {
    "outer_gate_CA": (["resid 453", "resid 457"],            # TM10 extracellular (F453, Q457)
                      ["resid 98", "resid 101"]),            # TM2  extracellular (I98, F101)
    "inner_gate_CA": (["resid 290", "resid 291"],            # TM6/7 intracellular (Y290, W291)
                      ["resid 78", "resid 296"]),            # TM1a/TM8 intracellular (N78, V296)
}

# --- EL5c selectivity salt bridge -------------------------------------------
# EL5c is the C-terminal end of extracellular loop 5 (connecting TM5->TM6). In hSGLT1,
# Asp268 forms a salt bridge with the conserved Arg267 (Bisignano et al., Nat. Commun. 9,
# 5245 (2018), doi:10.1038/s41467-018-07700-1, outward-facing SiaT-based model). hSGLT2 has
# His268 instead (aromatic cage, NOT a salt bridge) -- SAME residue number, i.e. the +8
# TM13/MAP17 offset does NOT apply here. CV = minimum distance between the Arg267
# guanidinium N atoms and the Asp268 carboxylate O atoms (intramolecular; minimum image).
EL5C = {
    "hSGLT1":       {"acid": (268, "ASP", ["OD1", "OD2"]), "base": (267, "ARG", ["NH1", "NH2", "NE"])},
    "hSGLT1_T395A": {"acid": (268, "ASP", ["OD1", "OD2"]), "base": (267, "ARG", ["NH1", "NH2", "NE"])},
}
SALT_BRIDGE_CUTOFF = 4.0   # A, N--O; standard geometric salt-bridge definition
                           # (Barlow & Thornton 1983 JMB; Kumar & Nussinov 2002 ChemBioChem)


def log_open(outdir, name):
    os.makedirs(outdir, exist_ok=True)
    fh = open(os.path.join(outdir, f"{name}_crossstate_log.txt"), "w")

    def log(s=""):
        print(s)
        fh.write(str(s) + "\n")
    return log, fh


def kabsch_rmsd(mob, ref):
    """Minimised RMSD (A) of mob onto ref (both N x 3), centroids removed + optimal rotation."""
    from MDAnalysis.analysis.align import rotation_matrix
    a = mob - mob.mean(0)
    b = ref - ref.mean(0)
    R, _ = rotation_matrix(a, b)
    return float(np.sqrt((((a @ R.T) - b) ** 2).sum(1).mean()))


def ca_selection(S):
    tseg = " ".join(S["transporter_segids"])
    sel = f"protein and segid {tseg} and name CA"
    exl = S.get("rmsd_exclude")
    if exl:
        sel += f" and not resid {exl[0]}:{exl[1]}"
    return sel


def load_reference(path, want_resids, log):
    """Return {resid: CA position} for the transporter chain of a reference structure,
    picking the chain/segid whose CA resids best overlap the trajectory's."""
    import MDAnalysis as mda
    u = mda.Universe(path)
    ca = u.select_atoms("name CA and protein")
    if len(ca) == 0:
        sys.exit(f"ABORT: reference {path}: no protein CA atoms")
    best, best_seg = {}, None
    for seg in sorted(set(ca.segids)):
        g = ca.select_atoms(f"segid {seg}")
        res = {int(a.resid): a.position.copy() for a in g}
        ov = len(set(res) & set(want_resids))
        if ov > len(best):
            best, best_seg = res, seg
    log(f"     reference {os.path.basename(path)}: using segid {best_seg} "
        f"({len(best)} CA, {len(set(best) & set(want_resids))} shared with the trajectory)")
    return best


def analyse(cfg, name, refs, outdir, stride):
    import MDAnalysis as mda
    warnings.simplefilter("ignore")
    S = cfg["systems"][name]
    base = P.sysdir(cfg, name)
    psf = os.path.join(base, S["psf"])
    if not os.path.exists(psf):
        sys.exit(f"ABORT: {psf} not found")
    log, fh = log_open(outdir, name)
    if refs and not str(S.get("paralogue", "")).startswith("hSGLT1"):
        log("     !! " + name + " is " + str(S.get("paralogue")) +
            " but the cryo-EM anchors are hSGLT1. Residues are matched by NUMBER and the")
        log("        numbering differs non-uniformly between paralogues (TM13 641-664 vs")
        log("        649-672; Na3 204 vs 201), so RMSD-to-endpoint would compare")
        log("        non-corresponding atoms. SKIPPING rmsd_ref for this system.")
        refs = {}
    log(f"crossstate_analysis.py  (paper1_analysis {P.VERSION})")
    log(f"SYSTEM {name}: {S['label']}  ({S['paralogue']}, {base})")

    casel = ca_selection(S)
    dt_ns = float(S["dt_ns"])
    discard = int(round(cfg.get("discard_ns", 50.0) / dt_ns))
    par = S["paralogue"]
    gates = GATES_HSGLT1 if par.startswith("hSGLT1") else {}

    # reference CA (shared resid set decided from the FIRST replica's CA resids below)
    per_rep = OrderedDict()
    rmsf_stack, resids_ref = [], None

    for rep in sorted(S["replicas"]):
        dcds = P.expand(S["replicas"][rep]["dcd"], base)
        if not dcds:
            sys.exit(f"ABORT: replica {rep}: no DCD matches {S['replicas'][rep]['dcd']}")
        u = mda.Universe(psf, dcds)
        ca = u.select_atoms(casel)
        resids = ca.resids.copy()
        if resids_ref is None:
            resids_ref = resids
            # load references once, against this CA resid set (static reference positions)
            ref_ca = {}
            for tag, path in refs.items():
                r = load_reference(path, set(int(x) for x in resids_ref), log)
                common = [i for i, rr in enumerate(resids_ref) if int(rr) in r]
                ref_ca[tag] = (np.array(common, int),
                               np.array([r[int(resids_ref[i])] for i in common]))
        elif not np.array_equal(resids, resids_ref):
            sys.exit(f"ABORT: replica {rep} CA resid set differs from replica "
                     f"{sorted(S['replicas'])[0]} -- same topology expected")

        # Gate + EL5c atom groups are REBUILT for THIS replica's Universe. They are bound
        # to u; a group kept from another replica's Universe reads that Universe's frame,
        # which is NOT advanced by this replica's trajectory loop -> stale, constant values.
        first_rep = (rep == sorted(S["replicas"])[0])
        seg = " ".join(S["transporter_segids"])
        gate_atoms = {}
        for gname, (gA, gB) in gates.items():
            A = u.select_atoms("(" + ") or (".join(f"{s} and name CA and segid " + seg for s in gA) + ")")
            B = u.select_atoms("(" + ") or (".join(f"{s} and name CA and segid " + seg for s in gB) + ")")
            if len(A) == 0 or len(B) == 0:
                sys.exit(f"ABORT: gate {gname}: group A {len(A)} / B {len(B)} CA atoms")
            if first_rep:
                log(f"     gate {gname}: A = {[f'{a.resname}{a.resid}' for a in A]}  "
                    f"B = {[f'{a.resname}{a.resid}' for a in B]}")
            gate_atoms[gname] = (A, B)
        el5c_atoms = None
        el5c = EL5C.get(par) if par.startswith("hSGLT1") else None
        if el5c:
            (ar, an, aat) = el5c["acid"]
            (br, bn, bat) = el5c["base"]
            aca = u.select_atoms(f"segid {seg} and resid {ar} and name CA")
            bca = u.select_atoms(f"segid {seg} and resid {br} and name CA")
            if len(aca) != 1 or aca[0].resname != an:
                sys.exit(f"ABORT: EL5c acid resid {ar} is "
                         f"{list(aca.resnames) if len(aca) else 'absent'}, expected {an}")
            if len(bca) != 1 or bca[0].resname != bn:
                sys.exit(f"ABORT: EL5c base resid {br} is "
                         f"{list(bca.resnames) if len(bca) else 'absent'}, expected {bn}")
            aO = u.select_atoms(f"segid {seg} and resid {ar} and name " + " ".join(aat))
            bN = u.select_atoms(f"segid {seg} and resid {br} and name " + " ".join(bat))
            if len(aO) == 0 or len(bN) == 0:
                sys.exit(f"ABORT: EL5c atoms empty (acid O {len(aO)}, base N {len(bN)})")
            if first_rep:
                log(f"     EL5c salt bridge: {bn}{br}({'/'.join(bat)}) -- {an}{ar}({'/'.join(aat)})")
            el5c_atoms = (aO, bN)

        nfr = u.trajectory.n_frames
        _cap = float(__import__("os").environ.get("MATCH_NS") or 0) or S.get("max_ns")
        if _cap: nfr = min(nfr, int(round(float(_cap) / dt_ns)))
        frames = list(range(discard, nfr, stride))
        if len(frames) < 10:
            log(f"     !! replica {rep}: only {len(frames)} frames after discarding "
                f"{cfg.get('discard_ns', 50.0):g} ns -- too short for stable statistics")
        # one pass: store fitted CA (vs frame-0 ref) + RMSD-to-endpoints + gate CVs
        ca0 = None
        coords = np.empty((len(frames), len(ca), 3), np.float32)
        rmsd_ref = {tag: np.empty(len(frames)) for tag in refs}
        gate_cv = {g: np.empty(len(frames)) for g in gates}
        el5c_d = np.empty(len(frames)) if el5c_atoms is not None else None
        wholeness = 0.0
        consec = np.where(np.diff(resids) == 1)[0]     # pairs of truly consecutive residues
        for fi, ts in enumerate(u.trajectory[frames]):
            x = ca.positions
            if consec.size:
                dd = np.linalg.norm(x[consec + 1] - x[consec], axis=1)
                wholeness = max(wholeness, float(dd.max()))
            xc = x - x.mean(0)
            if ca0 is None:
                ca0 = xc.copy()
            from MDAnalysis.analysis.align import rotation_matrix
            R, _ = rotation_matrix(xc, ca0)
            coords[fi] = xc @ R.T
            for tag, (idx, refpos) in ref_ca.items():
                rmsd_ref[tag][fi] = kabsch_rmsd(x[idx], refpos)
            for g, (A, B) in gate_atoms.items():
                gate_cv[g][fi] = float(np.linalg.norm(A.center_of_mass() - B.center_of_mass()))
            if el5c_atoms is not None:
                from MDAnalysis.lib.distances import distance_array
                el5c_d[fi] = float(distance_array(el5c_atoms[1].positions,
                                                  el5c_atoms[0].positions,
                                                  box=ts.dimensions).min())

        # a periodic split jumps by ~a box length (tens-hundreds of A); even a very
        # mobile loop keeps bonded-neighbour CA well under this, so 25 A separates them.
        if wholeness > 25.0:
            sys.exit(f"ABORT: replica {rep}: largest consecutive CA-CA distance is "
                     f"{wholeness:.1f} A (>25) -- the protein looks periodically split. "
                     "These runs should be wrapAll OFF (whole protein); if a chunk was "
                     "wrapped, re-image it (reuse paper1_analysis.py fragment reassembly) "
                     "before RMSF/RMSD.")
        log(f"     replica {rep}: {len(frames)} frames; max consecutive CA-CA "
            f"{wholeness:.2f} A (whole protein OK)")

        # RMSF about the MEAN structure (refit stored coords to the mean, in memory)
        mean = coords.mean(0)
        sq = np.zeros(len(ca))
        from MDAnalysis.analysis.align import rotation_matrix
        for fi in range(len(frames)):
            R, _ = rotation_matrix(coords[fi] - coords[fi].mean(0), mean - mean.mean(0))
            fit = (coords[fi] - coords[fi].mean(0)) @ R.T
            sq += ((fit - (mean - mean.mean(0))) ** 2).sum(1)
        rmsf = np.sqrt(sq / len(frames))
        rmsf_stack.append(rmsf)

        per_rep[rep] = {"rmsd_ref": {t: float(np.mean(v)) for t, v in rmsd_ref.items()},
                        "rmsd_ref_sd": {t: float(np.std(v, ddof=1)) for t, v in rmsd_ref.items()},
                        "gate": {g: float(np.mean(v)) for g, v in gate_cv.items()},
                        "gate_sd": {g: float(np.std(v, ddof=1)) for g, v in gate_cv.items()},
                        "n_frames": len(frames)}
        if el5c_atoms is not None:
            per_rep[rep]["el5c_saltbridge_A"] = float(np.mean(el5c_d))
            per_rep[rep]["el5c_saltbridge_sd_A"] = float(np.std(el5c_d, ddof=1))
            per_rep[rep]["el5c_formed_frac"] = float(np.mean(el5c_d < SALT_BRIDGE_CUTOFF))
        # per-replica time series CSV
        t = np.array(frames) * dt_ns
        cols = OrderedDict([("t_ns", t)])
        for tag in refs:
            cols[f"rmsd_{tag}_A"] = rmsd_ref[tag]
        for g in gates:
            cols[f"{g}_A"] = gate_cv[g]
        if el5c_atoms is not None:
            cols["el5c_saltbridge_A"] = el5c_d
        np.savetxt(os.path.join(outdir, f"{name}_r{rep}_crossstate.csv"),
                   np.column_stack(list(cols.values())), delimiter=",",
                   header=",".join(cols), comments="", fmt="%.4f")
        log(f"     r{rep} RMSD-to-endpoint (A): "
            + "  ".join(f"{t_}={per_rep[rep]['rmsd_ref'][t_]:.2f}" for t_ in refs)
            + "   gates: " + "  ".join(f"{g}={per_rep[rep]['gate'][g]:.2f}" for g in gates))
        if el5c_atoms is not None:
            log(f"     r{rep} EL5c Asp268-Arg267 salt bridge: "
                f"{per_rep[rep]['el5c_saltbridge_A']:.2f} A  "
                f"(formed {100*per_rep[rep]['el5c_formed_frac']:.0f}% of frames, "
                f"<{SALT_BRIDGE_CUTOFF:g} A)")

    # ---- across-replica summary (n=3) + per-residue RMSF -------------------
    def across(getter):
        vals = [getter(per_rep[r]) for r in per_rep]
        m, n = float(np.mean(vals)), len(vals)
        if n >= 2:
            sem = float(np.std(vals, ddof=1) / np.sqrt(n))
            tt = P.T975.get(n, 2.0)
            return m, sem, (m - tt * sem, m + tt * sem), (min(vals), max(vals))
        return m, float("nan"), (float("nan"), float("nan")), (m, m)

    summary = {"system": name, "label": S["label"], "paralogue": par,
               "discard_ns": cfg.get("discard_ns", 50.0), "per_replica": per_rep,
               "across_replicas": {"rmsd_ref": {}, "gate": {}}}
    log("\n  ACROSS REPLICAS (mean +/- SEM, 95% CI, spread):")
    for tag in refs:
        m, sem, ci, sp = across(lambda R, t=tag: R["rmsd_ref"][t])
        summary["across_replicas"]["rmsd_ref"][tag] = {"mean": m, "sem": sem, "ci95": ci, "spread": sp}
        log(f"     RMSD to {tag:9s}: {m:.2f} +/- {sem:.2f} A   95% CI [{ci[0]:.2f}, {ci[1]:.2f}]"
            f"   spread {sp[0]:.2f}-{sp[1]:.2f}")
    for g in gates:
        m, sem, ci, sp = across(lambda R, gg=g: R["gate"][gg])
        summary["across_replicas"]["gate"][g] = {"mean": m, "sem": sem, "ci95": ci, "spread": sp}
        log(f"     {g:14s}: {m:.2f} +/- {sem:.2f} A   95% CI [{ci[0]:.2f}, {ci[1]:.2f}]"
            f"   spread {sp[0]:.2f}-{sp[1]:.2f}")
    if any("el5c_saltbridge_A" in per_rep[r] for r in per_rep):
        m, sem, ci, sp = across(lambda R: R["el5c_saltbridge_A"])
        fm, fsem, fci, fsp = across(lambda R: R["el5c_formed_frac"])
        summary["across_replicas"]["el5c"] = {
            "saltbridge_A": {"mean": m, "sem": sem, "ci95": ci, "spread": sp},
            "formed_frac": {"mean": fm, "sem": fsem, "ci95": fci, "spread": fsp}}
        log(f"     EL5c saltbridge : {m:.2f} +/- {sem:.2f} A   95% CI [{ci[0]:.2f}, {ci[1]:.2f}]"
            f"   spread {sp[0]:.2f}-{sp[1]:.2f}   formed {100*fm:.0f}% (spread {100*fsp[0]:.0f}-{100*fsp[1]:.0f}%)")
    closest = min(summary["across_replicas"]["rmsd_ref"],
                  key=lambda t: summary["across_replicas"]["rmsd_ref"][t]["mean"]) if refs else None
    if closest:
        log(f"\n  -> closest endpoint on average: {closest} "
            "(the conformation this system sits in)")
        summary["closest_endpoint"] = closest

    # per-residue RMSF: mean over replicas + spread
    rmsf_arr = np.vstack(rmsf_stack)                          # n_rep x n_res
    rmsf_mean = rmsf_arr.mean(0)
    rmsf_sd = rmsf_arr.std(0, ddof=1) if rmsf_arr.shape[0] > 1 else np.zeros_like(rmsf_mean)
    hdr = "resid,rmsf_mean_A,rmsf_sd_A," + ",".join(f"rmsf_r{r}_A" for r in per_rep)
    np.savetxt(os.path.join(outdir, f"{name}_rmsf.csv"),
               np.column_stack([resids_ref, rmsf_mean, rmsf_sd, rmsf_arr.T]),
               delimiter=",", header=hdr, comments="", fmt="%.4f")
    log(f"\n  wrote {name}_rmsf.csv (per-residue CA RMSF, {rmsf_arr.shape[0]} replicas)")

    with open(os.path.join(outdir, f"{name}_crossstate.json"), "w") as jf:
        json.dump(summary, jf, indent=1, default=str)
    log(f"  wrote {name}_crossstate.json, per-replica CSVs, {name}_crossstate_log.txt")
    fh.close()
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=P.DEFAULT_CONFIG)
    ap.add_argument("--system", required=True)
    ap.add_argument("--refs", nargs="*", default=[], metavar="tag=PATH",
                    help="endpoint references, e.g. outward=7WMV.pdb occluded=7YNI.pdb inward=7SLA.pdb")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--no-refs", action="store_true",
                    help="accept a run without cryo-EM anchors (gates/EL5c/RMSF only)")
    ap.add_argument("--out", default="crossstate_results")
    a = ap.parse_args()
    cfg = P.load_config(a.config)
    if a.system not in cfg["systems"]:
        sys.exit(f"unknown system {a.system}; have {list(cfg['systems'])}")
    refs = OrderedDict()
    for item in a.refs:
        if "=" not in item:
            sys.exit(f"--refs item '{item}' must be tag=PATH")
        tag, path = item.split("=", 1)
        if not os.path.exists(path):
            sys.exit(f"reference not found: {path}")
        refs[tag] = path
    if not refs and not a.no_refs:
        sys.exit("ABORT: no --refs given, so RMSD-to-endpoint would be empty and the\n"
                 "run would silently produce only gates/EL5c/RMSF. Pass e.g.\n"
                 "  --refs outward=<SGLT17R>/step5_input.pdb \\\n"
                 "         occluded=<7YNI>/step5_input.pdb \\\n"
                 "         inward=<7SLA>/step5_input.pdb\n"
                 "or pass --no-refs to accept gates/EL5c/RMSF only.")
    analyse(cfg, a.system, refs, a.out, a.stride)


if __name__ == "__main__":
    main()