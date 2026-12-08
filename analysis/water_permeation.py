#!/usr/bin/env python3
"""water_permeation.py -- full transmembrane water permeation, route attribution
and lumen hydration profiles for hSGLT1, by conformational state.

PROTOCOL, AND WHERE EACH CHOICE COMES FROM
------------------------------------------
Permeation event. Only full traversals are counted, following Li et al. (PNAS
2013;110:7696, doi:10.1073/pnas.1218986110, Tajkhorshid lab): "a water molecule
has to traverse the entire membrane span to be counted as a permeation event",
between two planes "about 25-30 A apart". Sever & Merzel (Int J Mol Sci
2023;24:10528, doi:10.3390/ijms241310528) use the same construction for SGLT1
with the planes 25 A apart, symmetric about the bilayer midplane. Here the planes
sit at +/- --half-span (default 12.5 A, i.e. 25 A) from the POPC phosphate
midplane, recomputed every frame.

An earlier version anchored the planes to the gate residues. Because the inner
gate lies only ~3 A below the midplane, that region ended near -8 A and treated
the closed intracellular cavity of outward-facing states as bulk, which counts
entry into the cavity as permeation. That geometry is withdrawn.

Detection. Each water carries a state machine: it must be seen above one plane,
then continuously between the planes, then below the other plane. No detection
slabs are used, so the count does not depend on catching a water inside a thin
slab at a sampled frame, and a periodic-image jump (above -> below with no frame
between the planes) is never counted. Frames must be dense enough that a
traversal spends at least one frame between the planes; the run refuses
--stride > 1 unless --allow-stride is given, and then labels counts as lower
bounds. In the first run at 0.5 ns per frame, median transits of 1-4 ns sat
against the sampling floor, which is the signature of censored events.

Route attribution. Li et al. confine counting to a cylinder over the lumen;
Sever & Merzel exclude the protein-lipid interface. Both are implemented by
recording, while a water is in the membrane core (|z| < --core-half, default
5 A), its minimum radial distance from the pathway axis and its minimum
distance to transporter and to MAP17 heavy atoms. Each completed event is then
assigned to one route:
    lumen         within --rcyl of the pathway axis in the core
    map17         otherwise within --contact of MAP17
    transporter   otherwise within --contact of the transporter (outer surface)
    lipid         none of these (bilayer leak; the control)
    unresolved    never sampled inside the core; reported, never reassigned
Lumen counts are also reported at rcyl 10 and 12 A, so a reader can see whether
the lumen/other split depends on the radius.

Hydration profile. The number of waters per 1 A slice within --rcyl of the
pathway axis, averaged over frames, as in the water number-density profiles of
Sever & Merzel (their Fig. 2) and the pore-hydration annotation of CHAP
(Klesse, Rao, Sansom & Tucker, J Mol Biol 2019;431:3353,
doi:10.1016/j.jmb.2019.06.003). The minimum of the profile inside the planes is
the hydration bottleneck of that replica.

Permeability. p_d = v_w q0 with q0 the unidirectional rate (events / 2 / time),
pooled over replicas per system, with an exact Poisson (Garwood) 95% interval.
A system with zero events gets an upper bound, not a zero. p_f is not computed:
the event-MSD estimator was tested on synthetic uncorrelated event streams over
300 ns windows and returned p_f/p_d with ~55% scatter at every event count.

Equilibrium check. The two directions must agree within binomial error; a net
flux at equilibrium indicates a counting or simulation fault.

Statistics. The replica is the sampling unit. A pooled Poisson interval is
reported only when an index-of-dispersion test does not reject a common rate
across replicas; otherwise per-replica values and their range are the result.
Planned contrasts (CONTRASTS) use an exact one-sided rank test; with three
replicas per system the smallest attainable p is 0.05, which is stated rather
than hidden.

Event and timing outputs. water_events.csv records every event with its time,
route, closest-approach position relative to the pathway axis and the nearest
transporter residue, which identifies non-lumen routes. water_gate_wetting_1ns.csv
records the waters in the lumen on each side of the core in 1 ns blocks, so
events can be placed against transient wetting of the gates, the test Li et
al. (2013) use for transient water-conducting states.

Scope. Residue numbers for the pathway axis and gates are hSGLT1 numbering
(pore_analysis.py). hSGLT2 numbering differs non-uniformly, so systems whose
config "paralogue" is not hSGLT1 are skipped with a message, as in
crossstate_analysis.py and the TM-geometry analysis.

Analysis window. Taken, in order of priority, from --window-ns, the MATCH_NS
environment variable, or the config "max_ns". The source and value are printed,
and a replica shorter than the window is flagged.

    MATCH_NS=300 python water_permeation.py --out water_results
    python water_permeation.py --window-ns 300 --out water_results
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_analysis as P   # noqa: E402
from pore_analysis import CAVITY, OUTER, INNER, _sel_ca   # noqa: E402

V_WATER_CM3 = 18.07 / 6.02214076e23   # cm3 per molecule; p_d = v_w * q0
HSGLT1_PARALOGUES = {"hSGLT1", "hSGLT1_T395A"}

ABOVE, BELOW, MID = 1, -1, 0
ROUTES = ("lumen", "map17", "transporter", "lipid", "unresolved")
RCYL_SENSITIVITY = (10.0, 12.0)
PROFILE_EDGES = np.arange(-25.0, 25.0 + 1.0, 1.0)

# Preferred display order: outward-facing set, then the other states.
DISPLAY_ORDER = ["apo", "complex", "t395a", "dapa1", "occluded", "inward"]
# Okabe-Ito, with a distinct line style per system so identity never rests on colour.
STYLE = {
    "apo":      ("#E69F00", "-"),
    "complex":  ("#56B4E9", "-"),
    "t395a":    ("#CC79A7", "--"),
    "dapa1":    ("#009E73", "--"),
    "occluded": ("#D55E00", "-."),
    "inward":   ("#0072B2", ":"),
}


def window_ns(args, S):
    if args.window_ns:
        return float(args.window_ns), "--window-ns"
    env = os.environ.get("MATCH_NS")
    if env:
        return float(env), "MATCH_NS environment variable"
    return float(S["max_ns"]), "config max_ns"


def xy_delta(xy, centre, box):
    """Minimum-image xy displacement of each row of ``xy`` from ``centre``."""
    d = xy - centre
    if box is not None and box[0] > 0 and box[1] > 0:
        d[:, 0] -= box[0] * np.round(d[:, 0] / box[0])
        d[:, 1] -= box[1] * np.round(d[:, 1] / box[1])
    return d


def xy_dist(xy, centre, box):
    """Minimum-image xy distance from each row of ``xy`` to ``centre``."""
    d = xy_delta(xy, centre, box)
    return np.hypot(d[:, 0], d[:, 1])


def dispersion_p(counts):
    """Poisson index-of-dispersion test across replicas.

    Under a common Poisson rate, sum((x - mean)^2) / mean ~ chi2(n - 1). A small
    p means the replicas do not share one rate (bursty, replica-specific
    conduction), and a pooled Poisson interval would understate the
    uncertainty. Returns nan when every count is zero.
    """
    from scipy.stats import chi2
    x = np.asarray(counts, dtype=float)
    m = x.mean()
    if m == 0 or x.size < 2:
        return float("nan")
    return float(chi2.sf(((x - m) ** 2).sum() / m, x.size - 1))


def exact_rank_test(a, b):
    """One-sided exact Mann-Whitney test that ``a`` exceeds ``b``.

    Enumerates every relabelling of the pooled replicas, so it is exact at any
    n. With three replicas against three the smallest attainable one-sided p is
    1/20 = 0.05, which is reported as a design limit, not hidden.
    Returns (U, U_max, p).
    """
    import itertools
    a, b = list(a), list(b)

    def u(x, y):
        return sum((i > j) + 0.5 * (i == j) for i in x for j in y)

    obs = u(a, b)
    pool = a + b
    hits = total = 0
    for idx in itertools.combinations(range(len(pool)), len(a)):
        x = [pool[i] for i in idx]
        y = [pool[i] for i in range(len(pool)) if i not in idx]
        total += 1
        hits += u(x, y) >= obs - 1e-9
    return obs, len(a) * len(b), hits / total


def garwood(k, conf=0.95):
    """Exact two-sided Poisson interval for a count k."""
    from scipy.stats import chi2
    a = 1.0 - conf
    lo = 0.0 if k == 0 else chi2.ppf(a / 2, 2 * k) / 2
    hi = chi2.ppf(1 - a / 2, 2 * k + 2) / 2
    return float(lo), float(hi)


class PermeationCounter:
    """Full traversals between two planes, with per-event route data.

    A water entering MID records the side it came from and resets its core
    record. While in the core it accumulates the minimum radial distance to the
    pathway axis and minimum distances to transporter and MAP17. Leaving MID to
    the opposite side completes an event.
    """

    def __init__(self, n):
        self.prev = np.full(n, 2, dtype=np.int8)        # 2 = not yet seen
        self.entry = np.zeros(n, dtype=np.int8)
        self.t_entry = np.zeros(n, dtype=np.int64)
        self.rmin = np.full(n, np.inf)
        self.dprot = np.full(n, np.inf)
        self.dmap = np.full(n, np.inf)
        self.seen_core = np.zeros(n, dtype=bool)
        # Where the water was at its closest approach to the midplane: xy offset
        # from the pathway axis and the nearest transporter residue. This is
        # what identifies a non-lumen route.
        self.zmin = np.full(n, np.inf)
        self.cdx = np.full(n, np.nan)
        self.cdy = np.full(n, np.nan)
        self.cres = np.full(n, -1, dtype=np.int64)
        self.events: list[dict] = []

    def update(self, region, step, core_idx, r_core, dprot_core, dmap_core,
               absz_core=None, dxy_core=None, res_core=None):
        first = self.prev == 2
        entering = (region == MID) & (self.prev != MID) & ~first
        self.entry[entering] = 0
        self.entry[entering & (self.prev == ABOVE)] = ABOVE
        self.entry[entering & (self.prev == BELOW)] = BELOW
        self.t_entry[entering] = step
        for arr, val in ((self.rmin, np.inf), (self.dprot, np.inf), (self.dmap, np.inf)):
            arr[entering] = val
        self.seen_core[entering] = False
        self.zmin[entering] = np.inf
        self.cres[entering] = -1

        if core_idx.size:
            self.rmin[core_idx] = np.minimum(self.rmin[core_idx], r_core)
            self.dprot[core_idx] = np.minimum(self.dprot[core_idx], dprot_core)
            self.dmap[core_idx] = np.minimum(self.dmap[core_idx], dmap_core)
            self.seen_core[core_idx] = True
            if absz_core is not None:
                closer = absz_core < self.zmin[core_idx]
                w = core_idx[closer]
                self.zmin[w] = absz_core[closer]
                self.cdx[w] = dxy_core[closer, 0]
                self.cdy[w] = dxy_core[closer, 1]
                self.cres[w] = res_core[closer]

        leaving = (self.prev == MID) & (region != MID)
        done = leaving & (self.entry != 0) & (region == -self.entry)
        for i in np.flatnonzero(done):
            self.events.append({
                "step": step,
                "direction": "in_to_out" if self.entry[i] == BELOW else "out_to_in",
                "transit_steps": int(step - self.t_entry[i]),
                "seen_core": bool(self.seen_core[i]),
                "rmin": float(self.rmin[i]),
                "dprot": float(self.dprot[i]),
                "dmap": float(self.dmap[i]),
                "core_dx": float(self.cdx[i]),
                "core_dy": float(self.cdy[i]),
                "core_nearest_resid": int(self.cres[i]),
            })
        self.entry[leaving] = 0
        self.prev = region.copy()


def route(ev, rcyl, contact):
    if not ev["seen_core"]:
        return "unresolved"
    if ev["rmin"] <= rcyl:
        return "lumen"
    if ev["dmap"] <= contact:
        return "map17"
    if ev["dprot"] <= contact:
        return "transporter"
    return "lipid"


def analyse_replica(u, S, args, stop, stride, segids, map17):
    from MDAnalysis.lib.distances import capped_distance

    cav = _sel_ca(u, segids, CAVITY)
    outer = _sel_ca(u, segids, OUTER)
    inner = _sel_ca(u, segids, INNER)
    popcP = u.select_atoms("resname POPC and name P")
    watO = u.select_atoms("resname TIP3 and name OH2")
    prot = u.select_atoms(f"segid {' '.join(segids)} and not name H*")
    mapA = (u.select_atoms(f"segid {map17} and not name H*") if map17
            else u.select_atoms("resname NONE_SELECTED"))
    for name, g in (("cavity", cav), ("outer gate", outer), ("inner gate", inner),
                    ("POPC P", popcP), ("water", watO), ("transporter", prot)):
        if g.n_atoms == 0:
            sys.exit(f"ABORT: empty selection: {name}")

    H, ch = args.half_span, args.core_half
    counter = PermeationCounter(watO.n_atoms)
    prof = np.zeros(PROFILE_EDGES.size - 1)
    occ, zo_l, zi_l = [], [], []
    # Waters in the lumen cylinder on each side of the core, per frame: the
    # wetting of the intracellular (-H..-ch) and extracellular (ch..H) halves.
    wet_ic, wet_ec = [], []
    prot_resids = prot.resids
    n = 0
    for step, _ in enumerate(u.trajectory[:stop:stride]):
        box = u.dimensions
        mid = popcP.positions[:, 2].mean()
        sign = 1.0 if outer.positions[:, 2].mean() > inner.positions[:, 2].mean() else -1.0
        cxy = cav.positions[:, :2].mean(axis=0)
        zo_l.append((outer.positions[:, 2].mean() - mid) * sign)
        zi_l.append((inner.positions[:, 2].mean() - mid) * sign)

        pos = watO.positions
        # Production ran with wrapAll/wrapWater off, so coordinates are
        # unwrapped and a water can reach the transporter from a periodic
        # image of the box (z near +/-L). Map every water into the primary
        # image relative to the bilayer midplane before classifying it;
        # otherwise those waters are miscounted as bulk and crossings made
        # through an image of the transporter are missed.
        dz = pos[:, 2] - mid
        Lz = float(box[2]) if box is not None and box[2] > 0 else 0.0
        if Lz:
            n_out = int(np.count_nonzero(np.abs(dz) > Lz / 2))
            dz -= Lz * np.round(dz / Lz)
        else:
            n_out = 0
        if step == 0:
            outside_first = n_out
        outside_last = n_out
        wz = dz * sign
        region = np.full(wz.shape, MID, dtype=np.int8)
        region[wz > H] = ABOVE
        region[wz < -H] = BELOW

        dxy = xy_delta(pos[:, :2].copy(), cxy, box[:2])
        r = np.hypot(dxy[:, 0], dxy[:, 1])
        incyl = r <= args.rcyl
        prof += np.histogram(wz[incyl], bins=PROFILE_EDGES)[0]
        occ.append(int(np.count_nonzero(incyl & (np.abs(wz) <= H))))
        wet_ic.append(int(np.count_nonzero(incyl & (wz >= -H) & (wz < -ch))))
        wet_ec.append(int(np.count_nonzero(incyl & (wz > ch) & (wz <= H))))

        core_idx = np.flatnonzero(np.abs(wz) < ch)
        dprot_c = np.full(core_idx.size, np.inf)
        dmap_c = np.full(core_idx.size, np.inf)
        res_c = np.full(core_idx.size, -1, dtype=np.int64)
        if core_idx.size:
            cut = args.contact + 3.0
            pr, dd = capped_distance(pos[core_idx], prot.positions, cut,
                                     box=box, return_distances=True)
            if len(pr):
                np.minimum.at(dprot_c, pr[:, 0], dd)
                # nearest transporter residue per core water: sort by distance,
                # keep the first pair for each water
                o = np.lexsort((dd, pr[:, 0]))
                first = np.r_[True, pr[o, 0][1:] != pr[o, 0][:-1]]
                res_c[pr[o, 0][first]] = prot_resids[pr[o, 1][first]]
            if mapA.n_atoms:
                pr, dd = capped_distance(pos[core_idx], mapA.positions, cut,
                                         box=box, return_distances=True)
                if len(pr):
                    np.minimum.at(dmap_c, pr[:, 0], dd)
        counter.update(region, step, core_idx, r[core_idx], dprot_c, dmap_c,
                       np.abs(wz[core_idx]), dxy[core_idx], res_c)
        n += 1

    prof /= max(n, 1)
    inside = (PROFILE_EDGES[:-1] >= -H) & (PROFILE_EDGES[1:] <= H)
    wet = np.column_stack([wet_ic, wet_ec]).astype(float)
    return counter.events, prof, wet, {
        "waters_outside_primary_image_first_frame": outside_first,
        "waters_outside_primary_image_last_frame": outside_last,
        "n_waters": int(watO.n_atoms),
        "frames": n,
        "mean_waters_in_lumen": float(np.mean(occ)),
        "lumen_bottleneck_waters_per_A": float(prof[inside].min()),
        "lumen_bottleneck_z_A": float(PROFILE_EDGES[:-1][inside][np.argmin(prof[inside])] + 0.5),
        "z_outer_gate_A": float(np.mean(zo_l)),
        "z_inner_gate_A": float(np.mean(zi_l)),
    }


def analyse_system(cfg, name, args):
    import MDAnalysis as mda
    warnings.simplefilter("ignore")
    S = cfg["systems"][name]
    para = S.get("paralogue", "hSGLT1")
    if para not in HSGLT1_PARALOGUES:
        print(f"SKIP {name}: paralogue {para}. Pathway and gate residues are hSGLT1 "
              f"numbering and do not map onto it by resid.")
        return [], None, [], []
    base = P.sysdir(cfg, name)
    psf = os.path.join(base, S["psf"])
    if not os.path.exists(psf):
        sys.exit(f"ABORT: {psf} not found")
    dt = float(S["dt_ns"])
    w, src = window_ns(args, S)
    stop_req = int(round(w / dt))
    print(f"SYSTEM {name}: {S['label']}  window {w:g} ns from {src}, "
          f"frame {dt * args.stride:g} ns")

    rows, profiles, ev_rows, wet_rows = [], [], [], []
    for rep in sorted(S["replicas"]):
        dcds = P.expand(S["replicas"][rep]["dcd"], base)
        if not dcds:
            sys.exit(f"ABORT: {name}/{rep}: no DCD")
        u = mda.Universe(psf, dcds)
        nfr = u.trajectory.n_frames
        if nfr < stop_req:
            print(f"   !! r{rep}: only {nfr * dt:.1f} ns available, window {w:g} ns")
        stop = min(nfr, stop_req)
        events, prof, wet, geo = analyse_replica(u, S, args, stop, args.stride,
                                                 S["transporter_segids"], S.get("map17_segid"))
        t_ns = geo["frames"] * dt * args.stride
        dts = dt * args.stride
        for ev in events:
            ev_rows.append({
                "system": name, "replica": rep,
                "time_ns": round(ev["step"] * dts, 2),
                "direction": ev["direction"],
                "route": route(ev, args.rcyl, args.contact),
                "transit_ns": round(ev["transit_steps"] * dts, 2),
                "rmin_axis_A": round(ev["rmin"], 2),
                "dmin_transporter_A": round(ev["dprot"], 2) if np.isfinite(ev["dprot"]) else "",
                "dmin_map17_A": round(ev["dmap"], 2) if np.isfinite(ev["dmap"]) else "",
                "core_dx_A": round(ev["core_dx"], 2) if np.isfinite(ev["core_dx"]) else "",
                "core_dy_A": round(ev["core_dy"], 2) if np.isfinite(ev["core_dy"]) else "",
                "core_nearest_resid": ev["core_nearest_resid"] if ev["core_nearest_resid"] >= 0 else "",
            })
        # gate-region wetting averaged into 1 ns blocks, to keep files small
        blk = max(1, int(round(1.0 / dts)))
        nb = wet.shape[0] // blk
        if nb:
            wb = wet[: nb * blk].reshape(nb, blk, 2).mean(axis=1)
            for i, (ic, ec) in enumerate(wb):
                wet_rows.append({"system": name, "replica": rep,
                                 "time_ns": round((i + 0.5) * blk * dts, 2),
                                 "waters_intracellular_half": round(float(ic), 3),
                                 "waters_extracellular_half": round(float(ec), 3)})
        by = {k: 0 for k in ROUTES}
        for ev in events:
            by[route(ev, args.rcyl, args.contact)] += 1
        lumen_sens = {f"lumen_rcyl{int(rc)}": sum(1 for ev in events if ev["rmin"] <= rc)
                      for rc in RCYL_SENSITIVITY}
        n_oi = sum(ev["direction"] == "out_to_in" for ev in events)
        n_io = len(events) - n_oi
        z = (n_io - n_oi) / np.sqrt(len(events)) if len(events) >= 10 else float("nan")
        transits = [ev["transit_steps"] * dts for ev in events]
        row = {
            "system": name, "label": S["label"], "replica": rep,
            "window_ns": round(t_ns, 1), "frame_ns": dts,
            "events_all": len(events),
            **{f"events_{k}": by[k] for k in ROUTES},
            **lumen_sens,
            "out_to_in": n_oi, "in_to_out": n_io,
            "balance_z": round(z, 2) if np.isfinite(z) else "",
            "median_transit_ns": round(float(np.median(transits)), 2) if transits else "",
            "events_not_seen_in_core": sum(not ev["seen_core"] for ev in events),
            **{k: round(v, 2) for k, v in geo.items() if k != "frames"},
        }
        rows.append(row)
        profiles.append(prof)
        print(f"   r{rep}: {t_ns:6.1f} ns  events {len(events):3d}  "
              f"lumen {by['lumen']:3d}  map17 {by['map17']:2d}  "
              f"transporter {by['transporter']:2d}  lipid {by['lipid']:2d}  "
              f"<N_lumen> {geo['mean_waters_in_lumen']:5.1f}  "
              f"bottleneck {geo['lumen_bottleneck_waters_per_A']:.2f}/A "
              f"at z {geo['lumen_bottleneck_z_A']:+.1f}  "
              f"waters outside primary image: first {geo['waters_outside_primary_image_first_frame']}, "
              f"last {geo['waters_outside_primary_image_last_frame']} of {geo['n_waters']}")
        if np.isfinite(z) and abs(z) > 2.58:
            print(f"   !! r{rep}: directional imbalance z = {z:+.2f}")
    return rows, np.array(profiles), ev_rows, wet_rows


def pooled(rows, args):
    """Per-system summary with the replica as the sampling unit.

    A pooled Poisson interval is only valid if the replicas share one rate. The
    index-of-dispersion test checks that; when it fails (p < 0.05) the pooled
    interval is withheld and the per-replica values and their range are the
    result, as in the replica-level reporting of Grossfield et al. (Living J
    Comput Mol Sci 2018;1:5067).
    """
    out = []
    for name in dict.fromkeys(r["system"] for r in rows):
        rr = [r for r in rows if r["system"] == name]
        T = sum(r["window_ns"] for r in rr)
        counts = [r["events_lumen"] for r in rr]
        k = sum(counts)
        disp = dispersion_p(counts)
        overdispersed = np.isfinite(disp) and disp < 0.05
        lo, hi = garwood(k)
        f = V_WATER_CM3 / 2.0 / T * 1e9 * 1e15          # pooled events -> 1e-15 cm3/s
        per_rep = [c * V_WATER_CM3 / 2.0 / r["window_ns"] * 1e9 * 1e15
                   for c, r in zip(counts, rr)]
        if k == 0:
            stmt = f"< {hi * f:.3f}e-15 cm3/s (95% upper bound, no events)"
        elif overdispersed:
            stmt = (f"replicas {min(per_rep):.3f}-{max(per_rep):.3f}e-15 cm3/s; "
                    f"pooled interval withheld (over-dispersed, p = {disp:.2g})")
        else:
            stmt = f"{k * f:.3f}e-15 cm3/s (95% {lo * f:.3f}-{hi * f:.3f})"
        out.append({
            "system": name, "label": rr[0]["label"], "n_replicas": len(rr),
            "total_ns": round(T, 1),
            "lumen_events_per_replica": " ".join(str(c) for c in counts),
            "lumen_events_pooled": k,
            "other_route_events_pooled": sum(r["events_all"] - r["events_lumen"] for r in rr),
            "dispersion_p": round(disp, 4) if np.isfinite(disp) else "",
            "p_d_lumen_per_replica_1e-15": " ".join(f"{v:.3f}" for v in per_rep),
            "p_d_lumen_pooled_1e-15": round(k * f, 4),
            "p_d_lumen_pooled_95ci_1e-15": ("withheld" if overdispersed
                                            else f"{lo * f:.4f}-{hi * f:.4f}"),
            "p_d_statement": stmt,
            "mean_waters_in_lumen": round(float(np.mean([r["mean_waters_in_lumen"] for r in rr])), 2),
            "mean_waters_in_lumen_range": f"{min(r['mean_waters_in_lumen'] for r in rr):.1f}-"
                                          f"{max(r['mean_waters_in_lumen'] for r in rr):.1f}",
            "bottleneck_waters_per_A_range": f"{min(r['lumen_bottleneck_waters_per_A'] for r in rr):.2f}-"
                                             f"{max(r['lumen_bottleneck_waters_per_A'] for r in rr):.2f}",
        })
    return out


# Planned contrasts, fixed before seeing the data's direction: each isolates
# one construction difference between two systems.
CONTRASTS = (
    ("complex", "dapa1", "dapagliflozin bound (same MAP17 complex)"),
    ("apo", "complex", "MAP17 absent vs present"),
    ("t395a", "complex", "T395A vs wild type"),
    ("complex", "occluded", "outward-facing vs occluded"),
    ("inward", "occluded", "inward-facing vs occluded"),
)


def contrasts(rows):
    out = []
    for a, b, what in CONTRASTS:
        A = [r for r in rows if r["system"] == a]
        B = [r for r in rows if r["system"] == b]
        if not A or not B:
            continue
        for key in ("events_lumen", "mean_waters_in_lumen"):
            va = [r[key] for r in A]
            vb = [r[key] for r in B]
            U, Umax, p = exact_rank_test(va, vb)
            out.append({"contrast": f"{a} > {b}", "question": what, "metric": key,
                        "values_a": " ".join(f"{v:g}" for v in va),
                        "values_b": " ".join(f"{v:g}" for v in vb),
                        "U": U, "U_max": Umax,
                        "complete_separation": U == Umax,
                        "p_one_sided_exact": round(p, 4),
                        "p_min_attainable": round(1.0 / __import__("math").comb(len(va) + len(vb), len(va)), 4)})
    return out


def figure(rows, profiles, path, args, events=(), wetting=()):
    """Publication figure to the PLOS specification.

    PLOS figure requirements: TIFF (LZW) or EPS, 300-600 dpi, width at most
    7.5 in, height at most 8.75 in, Arial/Times/Symbol at 8-12 pt, RGB without
    alpha. The canvas here is fixed at 7.5 x 8.6 in with no tight-bbox
    cropping, every text element is >= 8 pt, and the TIFF is written as
    flattened 8-bit RGB with LZW compression. Arial is used when installed;
    otherwise Liberation Sans, which is metric-compatible with Arial.

    A  lumen hydration profile per system (mean, replica range).
    B  lumen occupancy per replica.
    C  full permeation events per replica, lumen against other routes.
    D  event raster: each row is one replica; the shading is the number of
       waters in the half of the lumen that is closed in that state (the drier
       half, chosen from the data), and each tick is one lumen permeation
       event. This puts timing and its structural cause on one axis, the
       coupling tested in the text, rather than timing alone.
    """
    import io
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator
    from PIL import Image

    # Register bundled fonts (fonts/*.ttf beside this script). Liberation Sans
    # is metric-compatible with Arial and SIL OFL licensed, so the figure
    # renders identically on a cluster that has neither Arial nor Liberation
    # installed, instead of falling back to the wider DejaVu Sans.
    from matplotlib import font_manager
    fdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")
    if os.path.isdir(fdir):
        for f in sorted(os.listdir(fdir)):
            if f.lower().endswith(".ttf"):
                font_manager.fontManager.addfont(os.path.join(fdir, f))

    FS = 8.0                      # PLOS minimum; nothing below this
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
        "font.size": FS, "axes.labelsize": FS + 1, "axes.titlesize": FS + 2,
        "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS,
        "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.color": "black", "ytick.color": "black", "axes.labelcolor": "black",
        "text.color": "black", "axes.edgecolor": "black",
        "pdf.fonttype": 42, "ps.fonttype": 42,     # embedded, editable TrueType
        "mathtext.default": "regular",
    })

    systems = [s for s in DISPLAY_ORDER if s in profiles] + \
              [s for s in profiles if s not in DISPLAY_ORDER]
    zc = 0.5 * (PROFILE_EDGES[:-1] + PROFILE_EDGES[1:])
    W_IN, H_IN = 7.5, 8.6
    fig = plt.figure(figsize=(W_IN, H_IN), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.04, h_pad=0.06, hspace=0.04, wspace=0.03)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.25, 1.0, 1.25])
    axA = fig.add_subplot(gs[0, :])
    axB = fig.add_subplot(gs[1, 0])
    axC = fig.add_subplot(gs[1, 1])
    axD = fig.add_subplot(gs[2, :])

    def title(ax, letter, text):
        ax.set_title(f"{letter}   {text}", loc="left", fontweight="bold", pad=4)

    # ---- A: hydration profile -------------------------------------------------
    for s in systems:
        col, ls = STYLE.get(s, ("0.3", "-"))
        p = profiles[s]
        axA.fill_between(zc, p.min(axis=0), p.max(axis=0), color=col, alpha=0.18, lw=0)
        axA.plot(zc, p.mean(axis=0), color=col, ls=ls, lw=1.7, label=s)
    zo = np.mean([r["z_outer_gate_A"] for r in rows])
    zi = np.mean([r["z_inner_gate_A"] for r in rows])
    for zz in (-args.half_span, args.half_span):
        axA.axvline(zz, color="0.55", lw=0.8, zorder=0, ymax=0.86)
    for zz, lab in ((zi, "inner gate"), (zo, "outer gate")):
        axA.axvline(zz, color="black", lw=0.9, ls=(0, (3, 2)), zorder=0, ymax=0.86)
        axA.text(zz - 0.3, 0.04, lab, transform=axA.get_xaxis_transform(), rotation=90,
                 ha="right", va="bottom", fontsize=FS, color="black",
                 bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.85))
    pmax = max(float(profiles[s].max()) for s in systems)
    axA.set_xlim(PROFILE_EDGES[0], PROFILE_EDGES[-1])
    axA.set_ylim(0, pmax * 1.28)   # top band reserved for the legend
    axA.text(0.005, -0.13, "intracellular", transform=axA.transAxes, ha="left", va="top")
    axA.text(0.995, -0.13, "extracellular", transform=axA.transAxes, ha="right", va="top")
    axA.set_xlabel("z from bilayer midplane (\u00c5)")
    axA.set_ylabel("waters per \u00c5 in lumen")
    title(axA, "A", "Lumen hydration profile")
    axA.legend(frameon=False, ncol=6, loc="upper center", handlelength=2.2,
               handletextpad=0.5, columnspacing=1.0, borderaxespad=0.2)

    x = np.arange(len(systems), dtype=float)

    def per(s, key):
        return np.array([float(r[key]) for r in rows if r["system"] == s])

    # ---- B: lumen occupancy -----------------------------------------------------
    for i, s in enumerate(systems):
        col, _ = STYLE.get(s, ("0.3", "-"))
        v = per(s, "mean_waters_in_lumen")
        axB.bar(i, v.mean(), 0.62, color=col, alpha=0.35, lw=0, zorder=1)
        axB.plot(np.full(v.size, i), v, "o", ms=5, mfc=col, mec="black", mew=0.6, zorder=3)
    axB.set_ylabel(f"waters in lumen (|z| \u2264 {args.half_span:g} \u00c5)")
    title(axB, "B", "Lumen occupancy")

    # ---- C: events by route -----------------------------------------------------
    rng = np.random.default_rng(0)
    for i, s in enumerate(systems):
        col, _ = STYLE.get(s, ("0.3", "-"))
        lum = per(s, "events_lumen")
        oth = per(s, "events_all") - lum
        jit = rng.uniform(-0.08, 0.08, lum.size)
        axC.plot(i - 0.15 + jit, lum, "o", ms=5.5, mfc=col, mec="black", mew=0.6, zorder=3)
        axC.plot(i + 0.15 + jit, oth, "^", ms=5.5, mfc="white", mec="black", mew=0.8, zorder=3)
    cmax = max(max(per(s, "events_all").max(), 1.0) for s in systems)
    axC.set_ylim(-0.8, cmax * 1.12 + 1.5)
    axC.yaxis.set_major_locator(MaxNLocator(integer=True))
    axC.set_ylabel("permeation events per replica")
    title(axC, "C", "Events by route")
    axC.legend(handles=[Line2D([], [], marker="o", ls="", ms=5.5, mfc="0.6", mec="black",
                               label="lumen"),
                        Line2D([], [], marker="^", ls="", ms=5.5, mfc="white", mec="black",
                               label="other routes")],
               frameon=False, loc="upper center", ncol=2, borderaxespad=0.2)
    for ax in (axB, axC):
        ax.set_xticks(x)
        ax.set_xticklabels(systems, rotation=35, ha="right", rotation_mode="anchor")

    # ---- D: event raster over closed-gate hydration ------------------------------
    wet = [w for w in wetting if w["system"] in systems]
    if wet:
        cols = ("waters_intracellular_half", "waters_extracellular_half")
        half = {}
        for s in systems:
            ws = [w for w in wet if w["system"] == s]
            means = [np.mean([float(w[c]) for w in ws]) if ws else np.inf for c in cols]
            half[s] = int(np.argmin(means))          # the drier, i.e. closed, half
        order = [(s, r["replica"]) for s in systems for r in rows if r["system"] == s]
        T = max(float(r["window_ns"]) for r in rows)
        nb = int(round(T))
        M = np.full((len(order), nb), np.nan)
        for k, (s, rep) in enumerate(order):
            for w in wet:
                if w["system"] == s and str(w["replica"]) == str(rep):
                    j = int(float(w["time_ns"]))
                    if 0 <= j < nb:
                        M[k, j] = float(w[cols[half[s]]])
        vmax = max(1.0, float(np.nanpercentile(M, 98)))
        im = axD.imshow(M, aspect="auto", cmap="Blues", vmin=0, vmax=vmax,
                        extent=(0, T, len(order), 0), interpolation="nearest")
        for k, (s, rep) in enumerate(order):
            t = [float(e["time_ns"]) for e in events
                 if e["system"] == s and str(e["replica"]) == str(rep) and e["route"] == "lumen"]
            if t:
                axD.vlines(t, k + 0.12, k + 0.88, color="#D55E00", lw=1.1, zorder=3)
        starts = [0]
        for k in range(1, len(order)):
            if order[k][0] != order[k - 1][0]:
                axD.axhline(k, color="black", lw=0.8)
                starts.append(k)
        axD.set_yticks(np.arange(len(order)) + 0.5)
        axD.set_yticklabels([f"r{rep}" for _, rep in order])
        ends = starts[1:] + [len(order)]
        for a0, a1 in zip(starts, ends):
            s = order[a0][0]
            axD.text(-0.075, (a0 + a1) / 2, s, transform=axD.get_yaxis_transform(),
                     ha="right", va="center", fontweight="bold")
            axD.text(1.005, (a0 + a1) / 2, "IC" if half[s] == 0 else "EC",
                     transform=axD.get_yaxis_transform(), ha="left", va="center")
        axD.set_xlim(0, T)
        axD.set_xlabel("time (ns)")
        title(axD, "D", "Lumen events over closed-gate hydration")
        cb = fig.colorbar(im, ax=axD, location="right", pad=0.045, fraction=0.025, aspect=18)
        cb.set_label("waters in closed\nhalf of lumen")
        cb.outline.set_linewidth(0.6)
        # The event key belongs to the colour key, not the title line: it sits
        # in the right-hand column directly above the colour bar, so neither
        # can collide with the panel title whatever the font metrics.
        cb.ax.legend(handles=[Line2D([], [], color="#D55E00", lw=1.6, marker="|",
                                     ms=0, label="event")],
                     frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.02),
                     handlelength=1.0, handletextpad=0.4, borderaxespad=0.0)
    else:
        axD.set_axis_off()

    for ax in (axA, axB, axC):
        ax.grid(axis="y", color="0.9", lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    # Fixed canvas: no tight cropping, so the delivered size is exactly W_IN x H_IN.
    base = os.path.splitext(path)[0]
    fig.savefig(base + ".pdf", facecolor="white")
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=600, facecolor="white")
    plt.close(fig)
    buf.seek(0)
    img = Image.open(buf).convert("RGB")                  # flatten: no alpha channel
    img.save(base + ".tif", compression="tiff_lzw", dpi=(600, 600))
    img.save(base + ".png", dpi=(600, 600))
    w_in, h_in = img.size[0] / 600.0, img.size[1] / 600.0
    ok = w_in <= 7.5 + 1e-6 and h_in <= 8.75 + 1e-6
    print(f"figure: {img.size[0]} x {img.size[1]} px = {w_in:.2f} x {h_in:.2f} in at 600 dpi, "
          f"RGB, TIFF LZW, {os.path.getsize(base + '.tif') / 1e6:.1f} MB  "
          f"{'within' if ok else 'EXCEEDS'} PLOS 7.5 x 8.75 in")


def replot(folder, args):
    """Rebuild the figure from saved CSVs, so a layout change costs seconds,
    not a pass over the trajectories."""
    def read(name):
        with open(os.path.join(folder, name), newline="") as fh:
            return list(csv.DictReader(fh))
    num = ("window_ns", "events_lumen", "events_all", "mean_waters_in_lumen",
           "z_outer_gate_A", "z_inner_gate_A")
    rows = [{**r, **{k: float(r[k]) for k in num}} for r in read("water_permeation_replicas.csv")]
    events = [{**e, "time_ns": float(e["time_ns"])} for e in read("water_events.csv")]
    prof = {}
    for r in read("water_profiles.csv"):
        prof.setdefault(r["system"], []).append(
            [float(v) for k, v in r.items() if k not in ("system", "replica")])
    profiles = {k: np.array(v) for k, v in prof.items()}
    wpath = os.path.join(folder, "water_gate_wetting_1ns.csv")
    wetting = read("water_gate_wetting_1ns.csv") if os.path.exists(wpath) else []
    out = os.path.join(folder, "water_permeation.png")
    figure(rows, profiles, out, args, events, wetting)
    print(f"figure rebuilt: {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=P.DEFAULT_CONFIG)
    ap.add_argument("--system", nargs="+")
    ap.add_argument("--out", default="water_results")
    ap.add_argument("--window-ns", type=float, dest="window_ns")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--allow-stride", action="store_true",
                    help="permit stride > 1; counts are then lower bounds")
    ap.add_argument("--half-span", type=float, default=12.5, dest="half_span",
                    help="plane position from the midplane, A (25 A apart)")
    ap.add_argument("--core-half", type=float, default=5.0, dest="core_half",
                    help="membrane core |z| used for route attribution, A")
    ap.add_argument("--rcyl", type=float, default=8.0,
                    help="lumen radius about the pathway axis, A")
    ap.add_argument("--contact", type=float, default=5.0,
                    help="water O to heavy-atom contact distance, A")
    ap.add_argument("--replot", metavar="DIR",
                    help="rebuild the figure from a finished output folder; no trajectories read")
    a = ap.parse_args()
    if a.replot:
        replot(a.replot, a)
        return
    if a.stride > 1 and not a.allow_stride:
        sys.exit("ABORT: --stride > 1 censors short traversals. Use --stride 1, or "
                 "--allow-stride to accept lower-bound counts.")

    cfg = P.load_config(a.config)
    names = a.system or list(cfg["systems"])
    os.makedirs(a.out, exist_ok=True)
    rows, profiles, events, wetting = [], {}, [], []
    for name in names:
        r, p, ev, wt = analyse_system(cfg, name, a)
        if r:
            rows.extend(r)
            profiles[name] = p
            events.extend(ev)
            wetting.extend(wt)
    if not rows:
        sys.exit("nothing analysed")

    def write(fname, recs):
        if recs:
            with open(os.path.join(a.out, fname), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(recs[0]))
                w.writeheader()
                w.writerows(recs)

    write("water_events.csv", events)
    write("water_gate_wetting_1ns.csv", wetting)
    con = contrasts(rows)
    write("water_contrasts.csv", con)

    with open(os.path.join(a.out, "water_permeation_replicas.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summ = pooled(rows, a)
    with open(os.path.join(a.out, "water_permeation_systems.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0]))
        w.writeheader()
        w.writerows(summ)
    zc = 0.5 * (PROFILE_EDGES[:-1] + PROFILE_EDGES[1:])
    with open(os.path.join(a.out, "water_profiles.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "replica", *[f"{v:+.1f}" for v in zc]])
        for s, arr in profiles.items():
            reps = [r["replica"] for r in rows if r["system"] == s]
            for rep, prof in zip(reps, arr):
                w.writerow([s, rep, *[f"{v:.4f}" for v in prof]])
    with open(os.path.join(a.out, "water_permeation.json"), "w") as fh:
        json.dump({"parameters": vars(a) | {"v_water_cm3": V_WATER_CM3,
                                            "rcyl_sensitivity": RCYL_SENSITIVITY},
                   "systems": summ, "replicas": rows, "contrasts": con},
                  fh, indent=2, default=str)
    figure(rows, profiles, os.path.join(a.out, "water_permeation.png"), a, events, wetting)

    print("\nPer system (lumen route; replica is the sampling unit):")
    for s in summ:
        print(f"  {s['system']:9s} {s['total_ns']:6.0f} ns  events {s['lumen_events_per_replica']:>9s}"
              f"  p_d {s['p_d_statement']}   <N_lumen> {s['mean_waters_in_lumen_range']}")
    print("\nPlanned contrasts (exact one-sided rank test; 3 vs 3 cannot go below p = 0.05):")
    for c in con:
        print(f"  {c['contrast']:20s} {c['metric']:21s} U {c['U']:g}/{c['U_max']}  "
              f"p {c['p_one_sided_exact']:.3f}  [{c['values_a']}] vs [{c['values_b']}]")
    print(f"\nWritten to {a.out}/")


if __name__ == "__main__":
    main()
