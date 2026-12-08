#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
pca_analysis.py -- cross-state conformational landscape (the transport-cycle figure).

Combined-ensemble Cartesian CA PCA over the residues modelled in ALL systems
(confirm_topology.py common set). This is the standard same-protein multi-state
workflow of Roccatano 2025 (WIREs Comput. Mol. Sci., Box 1): CA coords -> structural
alignment -> mean-centre -> covariance -> eigendecomposition -> projection. (The
superposition-free DDM route of Licht 2024, "They all rock", Structure, is needed only
for CROSS-protein, low-identity comparisons; here every structure is the same hSGLT1
sequence with an identical atom set, so Cartesian superposition is appropriate.)

  1. Each state subsampled to the same number of frames (--nper) so one long run cannot
     dominate the covariance.
  2. ITERATIVE alignment to the ensemble mean (not a single arbitrary frame), to remove
     the reference/alignment bias both reviews flag (Roccatano 2025 Table 1).
  3. PCA (SVD == covariance eigendecomp); every state + the cryo-EM reference structures
     (outward/occluded/inward step5_input.pdb) projected onto PC1/PC2.
  4. Bundle-vs-hash ROCK angle per frame (Licht 2024 method: superpose on the hash,
     measure the residual bundle rotation), correlated with PC1 to test directly whether
     PC1 IS the rock.
  5. Outputs: PC1-PC2 scatter coloured by state + references as stars; a -kT ln P
     landscape; a PC1-vs-rock panel with its Pearson r; variance explained + cumulative;
     eigenvalue ratios (mode-mixing guard, Roccatano Table 1); and PC1 cosine content per
     state (non-convergence / random-diffusion guard, Hess 2002).

INTERPRETATION (what PC1 is, and is NOT, for hSGLT1):
  PC1 is expected to capture the global outward<->inward reconfiguration -- the
  conserved bundle(TM1,2,6,7)-vs-hash(TM3,4,8,9) rearrangement that Licht 2024 show is
  the dominant feature of the O->I transition in every LeuT-fold transporter. It is NOT
  to be labelled a "TM1a swing": Licht Fig. 5G shows the SGLT TM1a barely moves (TM-1
  and TM13 sterically limit it, unlike LeuT/MntH/SERT which swing TM1a ~32-35 deg); the
  SGLT inward opening is instead bundle-toward-hash + inner-TM8 opening. PC1's physical
  meaning is therefore VERIFIED by its correlation with the measured bundle-hash rock
  angle (panel C), not asserted as a specific helix motion. The -kT ln P map is a
  combined-ensemble density, NOT a converged PMF.

    python pca_analysis.py --config paper1_systems.json \
        --systems complex dapa1 t395a occluded inward \
        --refs outward=/../SGLT17R/step5_input.pdb occluded=/../7YNI/step5_input.pdb \
               inward=/../7SLA/step5_input.pdb \
        --out pca_results --nper 400
"""
import os, sys, time, argparse, warnings
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_analysis as P   # noqa: E402

# residues modelled in ALL five builds (confirm_topology.py). Override with --resids.
COMMON_RESIDS = "19:48 63:193 200:573 630:664"
# COLOR encodes the conformational (cycle) state; MARKER encodes the system within a state.
# 3 cycle colors (Okabe-Ito; CVD-validated worst adjacent dE 11.4 protan) separate the states
# far better than look-alike hues, and the outward systems share one colour so the figure
# reads "one outward state probed several ways" -- see Result 1. Every system passed in
# --systems MUST have a SYS_CYCLE entry; main() aborts otherwise, because a missing entry
# silently renders that system grey and omits it from both legends.
SYS_CYCLE  = {"apo": "outward", "complex": "outward", "dapa1": "outward",
              "t395a": "outward", "occluded": "occluded", "inward": "inward"}
CYCLE_COLOR = {"outward": "#E69F00", "occluded": "#009E73", "inward": "#0072B2"}
CYCLE_ORDER = ["outward", "occluded", "inward"]
SYS_MARKER = {"apo": "D", "complex": "o", "dapa1": "^", "t395a": "s",
              "occluded": "o", "inward": "o"}
# 'complex' is hSGLT1 WITH MAP17. It was previously labelled "outward apo", which named
# it as the one thing it is not, while the real apo system had no entry at all and so
# fell through scol() to grey with no legend entry.
NICE = {"apo": "apo hSGLT1", "complex": "hSGLT1-MAP17", "dapa1": "+dapagliflozin",
        "t395a": "T395A", "occluded": "occluded", "inward": "inward"}
def scol(s):  return CYCLE_COLOR.get(SYS_CYCLE.get(s, s), "0.4")
REFMARK = {"outward": "*", "occluded": "P", "inward": "X"}
REFCOL  = {"outward": "#E69F00", "occluded": "#009E73", "inward": "#0072B2"}
# the occluded and inward anchors project close together; push their labels apart
REF_OFF = {"outward": (9, -12), "occluded": (-8, 11), "inward": (10, -5)}
# default cryo-EM anchors: tag -> which system's step5_input.pdb is that conformation's deposited model
REF_FROM = {"outward": "complex", "occluded": "occluded", "inward": "inward"}

# LeuT bundle/hash helices for the rock CV, hSGLT1 numbering. Ranges = ours (sglt1_topology.py,
# refined vs our z/RMSF/DSSP + literature) INTERSECT OPM(7SLA) -- i.e. consensus-helical in both
# the outward-refined and the inward (OPM) definitions; the common-set mask trims further so the
# CV uses only atoms modelled in all 5 builds. Bundle/hash assignment: Licht 2024 Structure p.1529
# (bundle TM1,2,6,7; hash TM3,4,8,9). The rock = bundle rotation after superposing on the hash
# barely swings (Licht Fig 5G) -- the rock is reported as a relative inter-domain rotation, not a
# bundle swing.
BUNDLE_TM = {"TM1": (67, 87), "TM2": (97, 116), "TM6": (276, 298), "TM7": (310, 329)}
HASH_TM = {"TM3": (141, 169), "TM4": (177, 200), "TM8": (377, 405), "TM9": (424, 444)}
# all 14 TM helices (hSGLT1, sglt1_topology.py) -- used by --tmcore to run the PCA on the
# membrane helices only, excluding the high-RMSF lid loops (EL3/EL4), N-term and TM12-13 linker
# that otherwise load onto the PCs and dilute PC1's overlap with the rock.
TM_ALL = {"TM0": (26, 48), "TM1": (67, 87), "TM2": (97, 118), "TM3": (139, 169),
          "TM4": (177, 198), "TM5": (199, 220), "TM6": (276, 302), "TM7": (307, 331),
          "TM8": (377, 410), "TM9": (424, 445), "TM10": (452, 477), "TM11": (482, 505),
          "TM12": (526, 547), "TM13": (641, 664)}


def _inany(r, ranges):
    return any(lo <= r <= hi for lo, hi in ranges.values())


def rock_angle(frame, ref, bmask, hmask):
    """Bundle-vs-hash rock (deg) of `frame` relative to `ref`: superpose on the HASH, then the
    residual BUNDLE rotation is the rock (Licht 2024). Both are (Nat,3) common-set CA, same order."""
    from MDAnalysis.analysis.align import rotation_matrix
    fh, rh = frame[hmask], ref[hmask]
    cfh = fh.mean(0)
    Rh, _ = rotation_matrix(fh - cfh, rh - rh.mean(0))        # hash-based superposition
    fa = (frame - cfh) @ Rh.T + rh.mean(0)                    # whole frame into ref's hash frame
    fb, rb = fa[bmask], ref[bmask]
    Rb, _ = rotation_matrix(fb - fb.mean(0), rb - rb.mean(0))  # residual bundle rotation = the rock
    return float(np.degrees(np.arccos(np.clip((np.trace(Rb) - 1) / 2.0, -1.0, 1.0))))


def ca_common(u, segids, resids):
    sel = f"protein and name CA and segid {' '.join(segids)} and resid {resids}"
    return u.select_atoms(sel)


def superpose(x, ref):
    """Kabsch-superpose coordinates x (n,3) onto centred reference ref (n,3); return centred, rotated x."""
    from MDAnalysis.analysis.align import rotation_matrix
    xc = x - x.mean(0)
    R, _ = rotation_matrix(xc, ref)
    return xc @ R.T


def cosine_content(p):
    """Cosine content of a 1-D PC projection time series (Hess 2000/2002). ~1 => diffusion artifact."""
    n = len(p)
    if n < 3:
        return float("nan")
    t = np.arange(n)
    num = (np.sum(np.cos(np.pi * (t + 0.5) / n) * p)) ** 2
    den = np.sum(p ** 2)
    return float(2.0 / n * num / den) if den > 0 else float("nan")


def main():
    import MDAnalysis as mda
    warnings.simplefilter("ignore")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=P.DEFAULT_CONFIG)
    ap.add_argument("--systems", nargs="+", required=True)
    ap.add_argument("--refs", nargs="*", default=[], metavar="tag=PATH")
    ap.add_argument("--resids", default=COMMON_RESIDS)
    ap.add_argument("--nper", type=int, default=400, help="frames sampled per state")
    ap.add_argument("--stride", type=int, default=None,
                    help="read every Nth frame instead of deriving the stride from --nper. "
                         "Use this for a quick look (e.g. --stride 50); --nper is then ignored.")
    ap.add_argument("--align", default=None, help="which system's first frame is the superposition reference (default: first system)")
    ap.add_argument("--rockref", default="outward", help="cryo-EM anchor used as the rock-angle zero (default: outward)")
    ap.add_argument("--tmcore", action="store_true", help="run PCA on TM helices only (drop flexible loops); outputs get a _tmcore suffix")
    ap.add_argument("--out", default="pca_results")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cfg = P.load_config(a.config)

    known = cfg.get("systems", {})
    missing = [s_ for s_ in a.systems if s_ not in known]
    if missing:
        sys.exit("ABORT: not defined in " + a.config + ": " + repr(missing) +
                 "\nDefined there: " + ", ".join(sorted(known)))

    _pal = {s: cfg["systems"][s].get("paralogue", "?") for s in a.systems}
    _base = {p.replace("_T395A", "") for p in _pal.values()}
    if len(_base) > 1:
        sys.exit("ABORT: --systems spans more than one paralogue " + repr(_pal) +
                 ". Residues are selected by NUMBER, and hSGLT1/hSGLT2 numbering\n"
                 "differs non-uniformly (TM13 641-664 vs 649-672; Na3 204 vs 201),\n"
                 "so a mixed PCA superposes non-corresponding atoms. Run one\n"
                 "paralogue at a time.")

    unmapped = [s_ for s_ in a.systems if s_ not in SYS_CYCLE]
    if unmapped:
        sys.exit("ABORT: no SYS_CYCLE entry for " + repr(unmapped) + ".\n"
                 "Without one, scol() falls back to grey and the system is drawn with no\n"
                 "legend entry and no basin contour. Add it to SYS_CYCLE, SYS_MARKER and\n"
                 "NICE at the top of this file before running.")

    refs = {}
    if a.refs:                                    # explicit tag=PATH overrides
        for item in a.refs:
            tag, path = item.split("=", 1)
            if not os.path.exists(path):
                sys.exit(f"reference not found: {path}")
            refs[tag] = path
    else:                                         # default: each conformation's own step5_input.pdb
        for tag, sysname in REF_FROM.items():
            if sysname not in a.systems:
                continue
            Sr = cfg["systems"][sysname]; br = P.sysdir(cfg, sysname)
            pdb = os.path.join(br, Sr["psf"])[:-4] + ".pdb"
            if os.path.exists(pdb):
                refs[tag] = pdb
            else:
                print(f"   (note: no cryo-EM anchor for {tag}: {pdb} absent)")
    print("cryo-EM reference anchors: " + (", ".join(f"{k}<-{os.path.basename(os.path.dirname(v))}" for k, v in refs.items()) or "none"))

    # ---- decide the FINAL common residue set: present in every system AND every ref ----
    # The residue set needs the TOPOLOGY only, so no trajectory is opened here, and each
    # system's PSF is parsed exactly once and then reused for every replica below via
    # load_new(). The previous version parsed each PSF 1 + n_replicas times (24 parses for
    # six systems), which on a 200k-atom membrane PSF was most of the run time.
    resid_sets = []
    uni = {}
    for s in a.systems:
        S = cfg["systems"][s]; base = P.sysdir(cfg, s)
        t0 = time.time()
        u = mda.Universe(os.path.join(base, S["psf"]))      # topology only
        uni[s] = (u, S)
        resid_sets.append(set(int(x) for x in ca_common(u, S["transporter_segids"], a.resids).resids))
        print(f"   {s:9s} topology: {len(u.atoms)} atoms ({time.time() - t0:.1f} s)", flush=True)
    for tag, path in refs.items():
        ur = mda.Universe(path)
        # reference pdb: pick the transporter segid used by the first system
        seg0 = cfg["systems"][a.systems[0]]["transporter_segids"]
        resid_sets.append(set(int(x) for x in ca_common(ur, seg0, a.resids).resids))
    common = sorted(set.intersection(*resid_sets))
    suffix = ""
    if a.tmcore:                                   # keep only TM-helix residues (drop flexible loops)
        common = [r for r in common if _inany(r, TM_ALL)]
        suffix = "_tmcore"
    rsel = "resid " + " ".join(str(r) for r in common)
    print(f"PCA common CA set: {len(common)} residues" + (" (TM helices only; loops excluded)" if a.tmcore else ""))

    # ---- collect CA coords per state ------------------------------------------------
    # Frames are read by strided FORWARD iteration. Random access (trajectory[i]) over a
    # ChainReader spanning many DCD segments can reopen and skip through a segment for
    # every frame; a forward stride touches each segment once.
    # Each replica contributes the same number of frames, which is what the matched
    # analysis window intends; --nper fixes the total per state so no one state can
    # dominate the covariance. --stride overrides it for a quick look.
    raw = []; labels = []
    for s in a.systems:
        u, S = uni[s]                                  # topology already parsed, reused here
        base = P.sysdir(cfg, s)
        seg = S["transporter_segids"]; dt_ns = float(S["dt_ns"])
        discard = int(round(cfg.get("discard_ns", 50.0) / dt_ns))
        reps = sorted(S["replicas"])
        per_rep = int(np.ceil(a.nper / len(reps)))
        g = u.select_atoms(f"protein and name CA and segid {' '.join(seg)} and {rsel}")
        got = []
        for rep in reps:
            t0 = time.time()
            u.load_new(P.expand(S["replicas"][rep]["dcd"], base))   # swap trajectory, no re-parse
            nfr = u.trajectory.n_frames
            cap = float(os.environ.get("MATCH_NS") or 0) or S.get("max_ns")
            if cap:
                nfr = min(nfr, int(round(float(cap) / dt_ns)))
            avail = max(0, nfr - discard)
            if avail == 0:
                print(f"   {s} {rep}: SKIPPED, no frames after the {discard}-frame discard", flush=True)
                continue
            stride = a.stride if a.stride else max(1, avail // per_rep)
            n = 0
            for _ts in u.trajectory[discard:nfr:stride]:
                got.append(g.positions.copy()); n += 1
                if a.stride is None and n >= per_rep:
                    break
            print(f"   {s} {rep}: {n} frames, stride {stride}, "
                  f"from {avail} available ({avail * dt_ns:.0f} ns)  [{time.time() - t0:.1f} s]",
                  flush=True)
        if not got:
            sys.exit(f"ABORT: {s} yielded no frames")
        if a.stride is None and len(got) > a.nper:     # trim evenly to exactly nper
            sel = np.linspace(0, len(got) - 1, a.nper).round().astype(int)
            got = [got[i] for i in sel]
        raw.extend(got); labels.extend([s] * len(got))
        print(f"   {s}: {len(got)} frames kept", flush=True)
    raw = np.asarray(raw); labels = np.asarray(labels)      # (nf, Nat, 3)
    nper_state = {s: int((labels == s).sum()) for s in a.systems}
    if len(set(nper_state.values())) > 1:
        print(f"   NOTE: unequal frames per state {nper_state}; the state with more frames "
              f"carries more weight in the covariance", flush=True)

    # ---- iterative alignment to the ENSEMBLE MEAN (removes single-reference/alignment bias:
    #      Roccatano 2025 Table 1 'alignment bias -> ensemble/iterative superposition';
    #      cf. the superposition-free rationale of Licht 2024). Seed from --align / first frame. ----
    seed = a.align
    r0 = raw[0] if seed is None else raw[np.argmax(labels == seed)]
    ref = r0 - r0.mean(0)
    for it in range(6):
        aligned = np.stack([superpose(raw[i], ref) for i in range(len(raw))])
        newref = aligned.mean(0); newref -= newref.mean(0)
        shift = float(np.sqrt(((newref - ref) ** 2).sum(1)).mean())
        ref = newref
        if shift < 1e-3:
            break
    print(f"   iterative-mean alignment converged in {it+1} iter(s) (last shift {shift:.1e} A)")
    aligned = np.stack([superpose(raw[i], ref) for i in range(len(raw))])   # final pass to converged mean
    X = aligned.reshape(len(raw), -1); refX = ref

    # ---- PCA by SVD on mean-centred combined ensemble (== covariance eigendecomp, Roccatano Box 1) ----
    mu = X.mean(0); Xc = X - mu
    U, Sv, Vt = np.linalg.svd(Xc, full_matrices=False)
    var = Sv ** 2 / np.sum(Sv ** 2); cum = np.cumsum(var)
    PC = Xc @ Vt.T                                  # projections (nframes, ncomp)
    print(f"   variance explained: PC1 {100*var[0]:.1f}%  PC2 {100*var[1]:.1f}%  PC3 {100*var[2]:.1f}%")
    print(f"   cumulative: PC1-2 {100*cum[1]:.0f}%  PC1-3 {100*cum[2]:.0f}%  PC1-5 {100*cum[min(4,len(cum)-1)]:.0f}%")
    # mode-mixing guard (Roccatano Table 1): eigenvalue ratios near 1 => near-degenerate, mixed PCs
    print(f"   eigenvalue ratios (>~1.5 = well separated): PC1/PC2 {var[0]/var[1]:.2f}  PC2/PC3 {var[1]/var[2]:.2f}")

    # project reference structures onto the same PCs (aligned to the converged mean)
    refproj = {}
    for tag, path in refs.items():
        ur = mda.Universe(path)
        seg0 = cfg["systems"][a.systems[0]]["transporter_segids"]
        g = ur.select_atoms(f"protein and name CA and segid {' '.join(seg0)} and {rsel}")
        v = superpose(g.positions, refX).ravel()
        refproj[tag] = (v - mu) @ Vt.T

    # cosine content of PC1 per state (ordered within each state as collected)
    print("   PC1 cosine content (|c|~1 => likely random diffusion / not converged):")
    for s in a.systems:
        p1 = PC[labels == s, 0]
        print(f"     {s:9s} c1 = {cosine_content(p1):+.2f}")

    # ---- bundle-vs-hash ROCK angle per frame (what PC1 physically is) ----
    angles = None; rock_refvals = {}; rock_r = float("nan")
    bmask = np.array([_inany(r, BUNDLE_TM) for r in common])
    hmask = np.array([_inany(r, HASH_TM) for r in common])
    if a.rockref in refs and bmask.sum() >= 8 and hmask.sum() >= 8:
        seg0 = cfg["systems"][a.systems[0]]["transporter_segids"]
        urr = mda.Universe(refs[a.rockref])
        refpos = urr.select_atoms(f"protein and name CA and segid {' '.join(seg0)} and {rsel}").positions
        angles = np.array([rock_angle(raw[i], refpos, bmask, hmask) for i in range(len(raw))])
        rock_r = float(np.corrcoef(PC[:, 0], angles)[0, 1])
        print(f"   bundle-hash rock (bundle {bmask.sum()} CA, hash {hmask.sum()} CA; zero = {a.rockref} cryo-EM):")
        for s in a.systems:
            av = angles[labels == s]
            print(f"     {s:9s} rock {av.mean():5.1f} +/- {av.std():4.1f} deg")
        for tag, path in refs.items():
            g = mda.Universe(path).select_atoms(f"protein and name CA and segid {' '.join(seg0)} and {rsel}")
            rock_refvals[tag] = rock_angle(g.positions, refpos, bmask, hmask)
            print(f"     cryo-EM {tag:9s} rock {rock_refvals[tag]:5.1f} deg")
        print(f"   PC1 vs rock-angle Pearson r = {rock_r:+.2f}  (|r|->1 means PC1 IS the bundle-hash rock)")
    else:
        print(f"   rock CV skipped (rockref '{a.rockref}' absent, or too few bundle/hash CA)")

    # save projections (+ rock angle when computed)
    cols = [np.arange(len(labels)), PC[:, 0], PC[:, 1], PC[:, 2]]
    hdr = "idx,PC1,PC2,PC3"
    if angles is not None:
        cols.append(angles); hdr += ",rock_deg"
    np.savetxt(os.path.join(a.out, f"pca_projections{suffix}.csv"), np.column_stack(cols),
               delimiter=",", comments="", header=hdr, fmt="%.4f")
    with open(os.path.join(a.out, f"pca_labels{suffix}.csv"), "w") as f:
        f.write("idx,state\n")
        for i, l in enumerate(labels):
            f.write(f"{i},{l}\n")
    # cryo-EM anchor projections, so figures can be rebuilt without rerunning the trajectories
    with open(os.path.join(a.out, f"pca_refproj{suffix}.csv"), "w") as f:
        f.write("tag,PC1,PC2,rock_deg\n")
        for tag, v in refproj.items():
            f.write(f"{tag},{v[0]:.4f},{v[1]:.4f},{rock_refvals.get(tag, float('nan')):.4f}\n")

    figure(a.systems, labels, PC, var, refproj, a.out, angles, rock_refvals, rock_r, suffix)


def figure(systems, labels, PC, var, refproj, outdir, angles=None, rock_refvals=None, rock_r=float("nan"), suffix=""):
    """Three-panel transport-cycle figure.

    Layout notes, because the previous version collided:
      * matplotlib's constrained_layout reserves vertical room for a title but not
        horizontal room, so a long loc="left" title overruns its own axes and prints
        across the next panel's title. Every title here is therefore short.
      * the convergence caveat moved from panel B's title into the panel itself,
        where it also has room to say that white regions are unsampled, not barriers.
      * the colour-bar label was shortened so it clears panel C's y-label.
    """
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import FancyArrowPatch
    try:
        from scipy.stats import gaussian_kde
    except Exception:
        gaussian_kde = None
    plt.rcParams.update({
        "font.size": 10,
        "font.family": "sans-serif",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "legend.frameon": False,
        "mathtext.default": "regular",
        "pdf.fonttype": 42,          # embed as TrueType, not Type 3 (journal requirement)
    })

    def anno(axx, tag, xy, fs=8):
        """Anchor label, offset per tag because occluded and inward sit close together."""
        dx, dy = REF_OFF.get(tag, (9, 7))
        axx.annotate(tag, xy, textcoords="offset points", xytext=(dx, dy),
                     fontsize=fs, fontweight="bold", zorder=6,
                     ha="right" if dx < 0 else "left",
                     bbox=dict(facecolor="white", alpha=0.75, edgecolor="none", pad=0.6))

    ncol = 3 if angles is not None else 2
    fig, axes = plt.subplots(1, ncol, figsize=(6.2 * ncol, 5.8), constrained_layout=True)
    fig.get_layout_engine().set(w_pad=0.14, h_pad=0.06, wspace=0.06)
    ax, axf = axes[0], axes[1]
    cycles = [c for c in CYCLE_ORDER if any(SYS_CYCLE.get(s) == c for s in systems)]
    cen = {c: PC[np.isin(labels, [s for s in systems if SYS_CYCLE.get(s) == c]), :2].mean(0) for c in cycles}

    # ---- panel A: scatter (colour = state, marker = system) + basin outlines + cycle arrow ----
    for s in systems:
        m = labels == s
        ax.scatter(PC[m, 0], PC[m, 1], s=12, alpha=0.32, color=scol(s), marker=SYS_MARKER.get(s, "o"),
                   edgecolors="white", linewidths=0.25, zorder=2)
    if gaussian_kde is not None:
        gx = np.linspace(PC[:, 0].min()-4, PC[:, 0].max()+4, 200)
        gy = np.linspace(PC[:, 1].min()-4, PC[:, 1].max()+4, 200)
        GX, GY = np.meshgrid(gx, gy); grid = np.vstack([GX.ravel(), GY.ravel()])
        for c in cycles:
            m = np.isin(labels, [s for s in systems if SYS_CYCLE.get(s) == c])
            if m.sum() < 5:
                continue
            Z = gaussian_kde(PC[m, :2].T)(grid).reshape(GX.shape); Z /= Z.max()
            ax.contour(GX, GY, Z, levels=[0.25, 0.6], colors=[CYCLE_COLOR[c]], linewidths=1.4, zorder=3)
    for a0, b0 in zip(cycles, cycles[1:]):
        ax.add_patch(FancyArrowPatch(posA=cen[a0], posB=cen[b0],
                                     connectionstyle="arc3,rad=0.20", arrowstyle="-|>",
                                     mutation_scale=16, color="0.30", lw=1.8,
                                     linestyle=(0, (5, 2.5)), zorder=4))
    for tag, v in refproj.items():
        ax.scatter(v[0], v[1], marker=REFMARK.get(tag, "*"), s=260, color=REFCOL.get(tag, "black"),
                   edgecolors="black", linewidths=1.3, zorder=5)
        anno(ax, tag, (v[0], v[1]))
    ax.set_xlabel(f"PC1 ({100*var[0]:.0f}% of variance)")
    ax.set_ylabel(f"PC2 ({100*var[1]:.0f}% of variance)")
    ax.set_title("Conformational basins", loc="left", fontsize=11, pad=10)
    ax.grid(color="0.93", lw=0.5, zorder=0)
    state_h = [Line2D([0], [0], marker="o", color="none", markerfacecolor=CYCLE_COLOR[c],
                      markersize=9, label=c) for c in cycles]
    leg1 = ax.legend(handles=state_h, title="state (colour)", loc="upper left",
                     fontsize=8, title_fontsize=8)
    ax.add_artist(leg1)
    multi = [s for s in systems if SYS_CYCLE.get(s) == "outward"]
    if len(multi) > 1:
        sys_h = [Line2D([0], [0], marker=SYS_MARKER.get(s, "o"), color="none", markerfacecolor="0.45",
                        markeredgecolor="0.3", markersize=8, label=NICE.get(s, s)) for s in multi]
        ax.legend(handles=sys_h, title="outward system (marker)", loc="lower left",
                  fontsize=7.5, title_fontsize=7.5)

    # ---- panel B: apparent -kT lnP surface ----
    if gaussian_kde is not None:
        D = gaussian_kde(PC[:, :2].T)(grid).reshape(GX.shape)
        with np.errstate(divide="ignore"):
            G = -0.596 * np.log(D + 1e-12)                       # kT ~ 0.596 kcal/mol at 300 K
        G -= G.min(); G = np.where(D > D.max()*0.02, G, np.nan)  # mask UNSAMPLED gaps (not barriers)
        cf = axf.contourf(GX, GY, np.clip(G, 0, 3.0), levels=np.linspace(0, 3, 13), cmap="YlOrRd_r")
        cl = axf.contour(GX, GY, np.clip(G, 0, 3.0), levels=[0.5, 1.0, 1.5, 2.0, 2.5],
                         colors="0.25", linewidths=0.6)
        axf.clabel(cl, fmt="%.1f", fontsize=6.5)
        cb = fig.colorbar(cf, ax=axf, shrink=0.88, pad=0.02, aspect=28)
        cb.set_label(r"$-k_\mathrm{B}T\ln P$  (kcal mol$^{-1}$)", fontsize=8.5)
        cb.ax.tick_params(labelsize=7.5)
        axf.text(0.015, 0.015, "apparent only: depths and barriers not converged;\n"
                               "white regions are unsampled, not barriers",
                 transform=axf.transAxes, ha="left", va="bottom", fontsize=7,
                 style="italic", color="0.25", zorder=6,
                 bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=1.2))
    for tag, v in refproj.items():
        axf.scatter(v[0], v[1], marker=REFMARK.get(tag, "*"), s=200, color="black",
                    edgecolors="white", linewidths=1.0, zorder=5)
        anno(axf, tag, (v[0], v[1]))
    axf.set_xlabel(f"PC1 ({100*var[0]:.0f}%)"); axf.set_ylabel(f"PC2 ({100*var[1]:.0f}%)")
    axf.set_title("Apparent free-energy surface", loc="left", fontsize=11, pad=10)

    # ---- panel C: PC1 vs bundle-hash rock ----
    if angles is not None:
        axr = axes[2]
        for s in systems:
            m = labels == s
            axr.scatter(PC[m, 0], angles[m], s=12, alpha=0.32, color=scol(s),
                        marker=SYS_MARKER.get(s, "o"), edgecolors="white",
                        linewidths=0.25, zorder=2)
        for tag, yv in (rock_refvals or {}).items():
            if tag in refproj:
                axr.scatter(refproj[tag][0], yv, marker=REFMARK.get(tag, "*"), s=220,
                            color=REFCOL.get(tag, "black"), edgecolors="black",
                            linewidths=1.3, zorder=5)
                anno(axr, tag, (refproj[tag][0], yv))
        axr.set_xlabel(f"PC1 ({100*var[0]:.0f}%)")
        axr.set_ylabel("bundle-hash rock angle (deg)")
        axr.set_title("PC1 tracks the rock", loc="left", fontsize=11, pad=10)
        # bottom-right: clear of the inward cluster, which sits top-right
        axr.text(0.97, 0.05, f"r = {rock_r:+.2f}", transform=axr.transAxes,
                 ha="right", va="bottom", fontsize=11, fontweight="bold", zorder=6,
                 bbox=dict(facecolor="white", alpha=0.9, edgecolor="0.65",
                           boxstyle="round,pad=0.35", lw=0.8))
        axr.grid(color="0.93", lw=0.5, zorder=0)
        means = np.array([[PC[labels == s, 0].mean(), angles[labels == s].mean()] for s in systems])
        if len(means) > 2:
            rm = float(np.corrcoef(means[:, 0], means[:, 1])[0, 1])
            print(f"   PC1 vs rock across the {len(means)} system means: r = {rm:+.2f}")
            print(f"   CAPTION must quote r = {rock_r:+.2f} (frames) and r = {rm:+.2f} (system means)")

    for letter, axx in zip("ABC", axes):
        axx.text(-0.085, 1.045, letter, transform=axx.transAxes,
                 fontsize=13, fontweight="bold", va="bottom", ha="left")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, f"pca_landscape{suffix}.{ext}"), dpi=600)
    print(f"   wrote pca_landscape{suffix}.pdf/.png, pca_projections{suffix}.csv, pca_refproj{suffix}.csv")


if __name__ == "__main__":
    main()