#!/usr/bin/env python3
"""
pore_analysis.py -- permeation-pathway profile per state: pore radius and water
density along the membrane normal. This is the structural mechanism behind the gate
CVs -- it shows the pathway opening/closing outward -> occluded -> inward.

    python pore_analysis.py --config paper1_systems.json \
        --systems complex dapa1 t395a occluded inward --out pore_results --stride 10

Method (self-contained; no external binary required):
  * Membrane normal = z (CHARMM-GUI bilayer); z is referenced to the POPC phosphate
    midplane each frame, and the sign is oriented so EXTRACELLULAR (outer gate) is +z.
  * Pore radius R(z): in each 1-A z-slab, a HOLE-style largest-empty-circle search --
    on a grid around the cavity centre, R = max over grid points of the distance to the
    nearest transporter heavy atom (capped at --maxr). (Smart et al., J. Mol. Graph. 1996;
    same quantity CHAP/HOLE report: Klesse, Tucker & Sansom, J. Mol. Biol. 2019.)
  * Water density rho(z): TIP3 oxygens within --rcyl of the cavity axis (minimum
    image in x, y and z: the trajectories are unwrapped),
    per unit cylinder volume.
  * Averaged over frames, then over replicas (mean +/- SEM, Student-t, n=3).
Optional --method hole uses MDAnalysis' HOLE2 wrapper if the `hole` binary is on PATH.

Writes, per system: <sys>_pore.csv (z, R_mean, R_sem, rho_mean, rho_sem) and a combined
figure pore_profiles.(pdf|png).
"""
import os, sys, argparse, warnings
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_analysis as P   # noqa: E402

# central permeation-pathway residues (hSGLT1 numbering): Na2/Na3 ligands + the two gates.
# Used only to locate the cavity centre in xy; identity is not asserted (CA may be missing
# in a given build -- we just take the COM of whatever CA are present).
CAVITY = [76, 79, 389, 393, 204, 395, 396, 98, 101, 453, 457, 78, 290, 291, 296]
OUTER = [453, 457, 98, 101]      # extracellular gate (to orient +z)
INNER = [290, 291, 78, 296]      # intracellular gate

# Residues modelled in ALL five builds (confirm_topology.py). Using this common set for the
# pore WALL makes the cross-state radius comparison fair: a loop unmodelled in one state
# (e.g. occluded 194-199) is then dropped from every state, not just that one, so it cannot
# make one state's pore look artificially wider. Pass --fullwall to use every modelled residue.
COMMON_RESIDS = "19:48 63:193 200:573 630:664"


def _sel_ca(u, segids, resids):
    s = " ".join(segids)
    r = " ".join(str(x) for x in resids)
    return u.select_atoms(f"segid {s} and name CA and resid {r}")


def pore_frame(prot_xyz, prot_z, cxy0, zbins, dz, maxr, rcyl, wat_xy, wat_z, box_xy=None):
    """Return R(z) and water-density(z) for one frame. prot_z / wat_z are midplane-relative."""
    from scipy.spatial import cKDTree
    nb = len(zbins)
    R = np.full(nb, np.nan); rho = np.full(nb, np.nan)
    VDW = 1.5     # representative heavy-atom vdW radius; accessible R = dist_to_atom_centre - VDW
    # Search grid kept CLOSE to the cavity centre (+/- span) so the largest-empty-circle
    # stays inside the channel and cannot escape into a side pocket or bulk solvent.
    span, step = 4.0, 0.5
    gx = np.arange(cxy0[0] - span, cxy0[0] + span + 1e-6, step)
    gy = np.arange(cxy0[1] - span, cxy0[1] + span + 1e-6, step)
    GX, GY = np.meshgrid(gx, gy)
    grid = np.column_stack([GX.ravel(), GY.ravel()])
    # Lateral distance of every water from the cavity axis, under the minimum
    # image convention. Production ran with wrapAll off, so xy is unwrapped and
    # a water that has crossed the periodic cell laterally -- after 300 ns that
    # is most bulk water -- sits hundreds of angstrom away in raw coordinates
    # and is lost from the count. Confined pathway water is barely affected,
    # mobile water almost entirely, so the error grows with distance from the
    # pathway and distorts the profile rather than scaling it.
    _dx = wat_xy[:, 0] - cxy0[0]
    _dy = wat_xy[:, 1] - cxy0[1]
    if box_xy is not None and box_xy[0] > 0 and box_xy[1] > 0:
        _dx -= box_xy[0] * np.round(_dx / box_xy[0])
        _dy -= box_xy[1] * np.round(_dy / box_xy[1])
    wat_r = np.hypot(_dx, _dy)
    for bi, zc in enumerate(zbins):
        m = np.abs(prot_z - zc) <= 1.5 * dz
        if m.sum() < 4:
            continue
        tree = cKDTree(prot_xyz[m, :2])
        d, _ = tree.query(grid, k=1)          # nearest heavy-atom centre to each grid point
        k = int(np.argmax(d))
        R[bi] = float(np.clip(d[k] - VDW, 0.0, maxr))
        # Water occupancy: waters in this 1-A slab within rcyl of the STABLE cavity axis
        # (cxy0), counted directly (molecules per A). Using the fixed axis -- not the
        # per-slab empty-circle centre, which wanders -- gives a robust hydration profile.
        wm = (np.abs(wat_z - zc) <= 0.5 * dz) & (wat_r <= rcyl)
        rho[bi] = wm.sum()
    return R, rho


def analyse(cfg, name, outdir, stride, zlo, zhi, dz, maxr, rcyl, common_wall=True,
            include_ligand=False):
    import MDAnalysis as mda
    warnings.simplefilter("ignore")
    S = cfg["systems"][name]
    base = P.sysdir(cfg, name)
    psf = os.path.join(base, S["psf"])
    if not os.path.exists(psf):
        sys.exit(f"ABORT: {psf} not found")
    segids = S["transporter_segids"]
    dt_ns = float(S["dt_ns"])
    discard = int(round(cfg.get("discard_ns", 50.0) / dt_ns))
    zbins = np.arange(zlo, zhi + 1e-6, dz)
    print(f"SYSTEM {name}: {S['label']}  ({base})")
    per_rep_R, per_rep_rho = [], []
    for rep in sorted(S["replicas"]):
        dcds = P.expand(S["replicas"][rep]["dcd"], base)
        if not dcds:
            sys.exit(f"ABORT: replica {rep}: no DCD")
        u = mda.Universe(psf, dcds)
        wall_sel = f"segid {' '.join(segids)} and not name H*"
        if common_wall:
            wall_sel += f" and resid {COMMON_RESIDS}"
        prot = u.select_atoms(wall_sel)
        if include_ligand:
            _lig = sorted(sg for sg in set(u.atoms.segids)
                          if sg.startswith('HET')
                          and u.select_atoms('segid ' + sg).n_atoms > 10)
            if _lig:
                _la = u.select_atoms('segid ' + ' '.join(_lig) + ' and not name H*')
                prot = prot + _la
                print('     + ligand in pore wall: segid ' + ' '.join(_lig)
                      + ' (' + str(_la.n_atoms) + ' heavy atoms) -> ACCESSIBLE radius')
            else:
                print('     + no cavity ligand (no HET* segid >10 atoms); protein-only')
        cav = _sel_ca(u, segids, CAVITY)
        outer = _sel_ca(u, segids, OUTER); inner = _sel_ca(u, segids, INNER)
        popcP = u.select_atoms("resname POPC and name P")
        watO = u.select_atoms("resname TIP3 and name OH2")
        if len(cav) == 0 or len(popcP) == 0 or len(watO) == 0:
            sys.exit(f"ABORT: {name} r{rep}: empty selection "
                     f"(cavity {len(cav)}, POPC-P {len(popcP)}, water {len(watO)})")
        _n_outside = 0          # waters outside the primary periodic image (diagnostic)
        nfr = u.trajectory.n_frames
        _cap = float(__import__("os").environ.get("MATCH_NS") or 0) or S.get("max_ns")
        if _cap: nfr = min(nfr, int(round(float(_cap) / dt_ns)))
        frames = list(range(discard, nfr, stride))
        Rs = np.full((len(frames), len(zbins)), np.nan)
        rhos = np.full((len(frames), len(zbins)), np.nan)
        for fi, ts in enumerate(u.trajectory[frames]):
            mid = popcP.positions[:, 2].mean()
            flip = -1.0 if (outer.positions[:, 2].mean() < inner.positions[:, 2].mean()) else 1.0
            pz = (prot.positions[:, 2] - mid) * flip
            # unwrapped trajectories (wrapAll off): map waters into the
            # primary image about the midplane before binning along z
            _dz = watO.positions[:, 2] - mid
            _Lz = float(u.dimensions[2]) if u.dimensions is not None else 0.0
            if _Lz > 0:
                _n_outside = int(np.count_nonzero(np.abs(_dz) > _Lz / 2))
                _dz -= _Lz * np.round(_dz / _Lz)
            wz = _dz * flip
            cxy0 = cav.positions[:, :2].mean(0)
            Rs[fi], rhos[fi] = pore_frame(prot.positions, pz, cxy0, zbins, dz, maxr, rcyl,
                                          watO.positions[:, :2], wz,
                                          box_xy=(u.dimensions[:2] if u.dimensions is not None
                                                  else None))
        per_rep_R.append(np.nanmean(Rs, 0))
        per_rep_rho.append(np.nanmean(rhos, 0))
        print(f"     r{rep}: {len(frames)} frames; min pore radius "
              f"{np.nanmin(per_rep_R[-1]):.2f} A at z={zbins[np.nanargmin(per_rep_R[-1])]:+.0f} A; "
              f"{_n_outside} of {len(watO)} waters remapped into the primary image on the last frame; "
              f"total pathway water {np.nansum(per_rep_rho[-1]):.1f}")
        if _n_outside == 0:
            print("     !! no water was outside the primary image. Production ran with "
                  "wrapAll off, so this is expected only for a wrapped trajectory; "
                  "check that this script carries the periodic-image mapping.")
    R = np.vstack(per_rep_R); rho = np.vstack(per_rep_rho)
    n = R.shape[0]; tt = P.T975.get(n, 2.0)
    out = np.column_stack([zbins,
                           np.nanmean(R, 0), tt * np.nanstd(R, 0, ddof=1) / np.sqrt(n),
                           np.nanmean(rho, 0), tt * np.nanstd(rho, 0, ddof=1) / np.sqrt(n)])
    path = os.path.join(outdir, f"{name}_pore.csv")
    np.savetxt(path, out, delimiter=",", comments="",
               header="z_A,R_mean_A,R_ci95_A,water_perA_mean,water_perA_ci95", fmt="%.4f")
    # alternating-access asymmetry: mean pore radius over the outer-gate vs inner-gate band
    Rm = np.nanmean(R, 0)
    re = np.nanmean(Rm[(zbins >= 6) & (zbins <= 13)])
    ri = np.nanmean(Rm[(zbins >= -13) & (zbins <= -6)])
    tag = "extracellular open" if re - ri > 0.15 else ("intracellular open" if re - ri < -0.15 else "~symmetric")
    print(f"     wrote {path}")
    print(f"     asymmetry R(extra)-R(intra) = {re:.2f} - {ri:.2f} = {re-ri:+.2f} A  ({tag})")
    return zbins, Rm, np.nanmean(rho, 0)


def figure(results, outdir):
    """Publication figure: pore radius | water occupancy (shared z) | gate asymmetry.
    Convention follows Coronel et al. Nat. Commun. 2025 and CHAP (Klesse/Tucker/Sansom,
    JMB 2019): states overlaid on one axis; reference ion radii as shaded band/line;
    a dewetted region = radius adequate but water occupancy collapses (hydrophobic gate)."""
    import io
    import matplotlib
    matplotlib.use("Agg"); import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib import font_manager
    from PIL import Image
    _fd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")
    if os.path.isdir(_fd):
        for _f in sorted(os.listdir(_fd)):
            if _f.lower().endswith(".ttf"):
                font_manager.fontManager.addfont(os.path.join(_fd, _f))
    OK = {"apo": "#009E73", "complex": "#D55E00", "dapa1": "#CC79A7", "t395a": "#E69F00",
          "occluded": "#0072B2", "inward": "#56B4E9"}
    NICE = {"apo": "outward apo", "complex": "outward complex", "dapa1": "outward +dapa",
            "t395a": "outward T395A", "occluded": "occluded", "inward": "inward"}
    LS = {"apo": (0, (5, 1.5, 1, 1.5)), "dapa1": (0, (4, 1.5)),
          "t395a": (0, (1, 1))}      # outward variants de-emphasised
    order = [k for k in ["apo", "complex", "dapa1", "t395a", "occluded", "inward"] if k in results]
    # PLOS: max 7.5 x 8.75 in, 300-600 dpi, Arial/Times/Symbol at 8-12 pt, RGB, no alpha.
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
                         "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8.5,
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "text.color": "black", "axes.labelcolor": "black",
                         "xtick.color": "black", "ytick.color": "black",
                         "axes.edgecolor": "black", "mathtext.default": "regular"})
    fig, ax = plt.subplots(1, 3, figsize=(7.5, 3.9),
                           gridspec_kw={"width_ratios": [2.1, 1.6, 1.5]}, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.03, h_pad=0.03, wspace=0.03)
    a0, a1, a2 = ax
    a0.sharey(a1)
    a0.axhspan(-18, 18, color="0.955", zorder=0)
    a0.axvspan(0, 1.15, color="0.82", alpha=0.55, zorder=0)       # bare Na+ (impermeable)
    a0.axvline(2.30, ls="--", lw=1, color="0.55", zorder=1)       # hydrated Na+ threshold
    a1.axhspan(-18, 18, color="0.955", zorder=0)
    zmax = 0
    for name in order:
        z, R, rho = results[name]; zmax = max(zmax, float(np.nanmax(z)))
        a0.plot(R, z, color=OK[name], lw=1.5, ls=LS.get(name, "-"), label=NICE[name], zorder=3)
        a1.plot(rho, z, color=OK[name], lw=1.5, ls=LS.get(name, "-"), zorder=3)
    for a in (a0, a1):
        a.axhline(0, color="0.6", lw=0.8, ls=":")
        a.grid(axis="y", color="0.93", lw=0.5)
    BLACK = "#111111"
    # Reference-radius labels sit in the clear top headroom (above all curves), each directly
    # above its feature: "bare Na+" over the grey impermeable band, "hydrated Na+" over the
    # dashed threshold line. Horizontal, so they never cross a trend or the axis.
    a0.text(0.9, zmax + 2.8, "bare Na$^+$", ha="center", va="bottom", fontsize=8, color=BLACK)
    a0.text(2.45, zmax + 2.8, "hydrated Na$^+$", ha="left", va="bottom", fontsize=8, color=BLACK)
    a0.text(5.9, zmax - 1.5, "extracellular", fontsize=8, color=BLACK, ha="right", style="italic")
    a0.text(5.9, -zmax + 6.0, "intracellular", fontsize=8, color=BLACK, ha="right", va="top", style="italic")
    a0.set_xlim(0.5, 6.0); a0.set_ylim(-zmax - 3, zmax + 5)
    a0.set_xlabel(r"pore radius ($\mathrm{\AA}$)")
    a0.set_ylabel(r"z relative to membrane midplane ($\mathrm{\AA}$)")
    a1.set_xlabel(r"water occupancy (molecules per $\mathrm{\AA}$)")
    a0.set_title("A   Permeation-pathway radius", loc="left", fontweight="bold")
    a1.set_title("B   Pore hydration", loc="left", fontweight="bold")
    fig.legend(*a0.get_legend_handles_labels(), loc="outside lower center", ncol=6,
               handlelength=2.2, columnspacing=1.0)
    # asymmetry panel
    asy = []
    for name in order:
        z, R, rho = results[name]
        asy.append(float(np.nanmean(R[(z >= 6) & (z <= 13)]) - np.nanmean(R[(z >= -13) & (z <= -6)])))
    y = np.arange(len(order))[::-1]
    a2.barh(y, asy, color=[OK[n] for n in order], height=0.6)
    a2.axvline(0, color="0.3", lw=1)
    a2.set_yticks(y); a2.set_yticklabels([NICE[n] for n in order])
    a2.set_title("C   Radius asymmetry", loc="left", fontweight="bold")
    a2.grid(axis="x", color="0.93", lw=0.5)
    xlo = min(-0.6, min(asy) - 0.3); xhi = max(0.6, max(asy) + 0.3)
    a2.set_xlim(xlo, xhi); a2.set_ylim(-0.7, len(order) - 0.2 + 0.9)
    # Sign convention (positive = wider extracellular opening) is stated in the
    # caption; repeating it here does not fit the panel at PLOS column width.
    a2.set_xlabel(r"R$_{extra}-$R$_{intra}$ ($\mathrm{\AA}$)")
    # Fixed canvas, no tight cropping, so the delivered size is exactly 7.5 in wide.
    base = os.path.join(outdir, "pore_profiles")
    fig.savefig(base + ".pdf", facecolor="white")
    _buf = io.BytesIO()
    fig.savefig(_buf, format="png", dpi=600, facecolor="white")
    plt.close(fig)
    _buf.seek(0)
    _img = Image.open(_buf).convert("RGB")        # flatten: PLOS forbids an alpha channel
    _img.save(base + ".tif", compression="tiff_lzw", dpi=(600, 600))
    _img.save(base + ".png", dpi=(600, 600))
    print(f"     wrote pore_profiles.tif/.pdf/.png: {_img.size[0]} x {_img.size[1]} px = "
          f"{_img.size[0]/600:.2f} x {_img.size[1]/600:.2f} in at 600 dpi (PLOS max 7.5 x 8.75)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=P.DEFAULT_CONFIG)
    ap.add_argument("--systems", nargs="+", required=True)
    ap.add_argument("--out", default="pore_results")
    ap.add_argument("--stride", type=int, default=10)
    ap.add_argument("--zlo", type=float, default=-22.0)
    ap.add_argument("--zhi", type=float, default=22.0)
    ap.add_argument("--dz", type=float, default=1.0)
    ap.add_argument("--maxr", type=float, default=8.0)
    ap.add_argument("--rcyl", type=float, default=6.0)
    ap.add_argument("--fullwall", action="store_true",
                    help="use every modelled residue for the pore wall (default: common set across all systems)")
    ap.add_argument("--include-ligand", action="store_true",
                    help="add any cavity ligand (HET* segid >10 atoms, e.g. dapagliflozin) "
                         "to the pore wall. OFF = PROTEIN-LINED cavity; ON = ACCESSIBLE "
                         "radius. Report both: an inhibitor props the protein cavity open "
                         "while blocking the path through it.")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    cfg = P.load_config(a.config)
    print("pore wall:", "ALL modelled residues (--fullwall)" if a.fullwall
          else f"common set (resid {COMMON_RESIDS})")
    results = {}
    for s in a.systems:
        if s not in cfg["systems"]:
            sys.exit(f"unknown system {s}; have {list(cfg['systems'])}")
        results[s] = analyse(cfg, s, a.out, a.stride, a.zlo, a.zhi, a.dz, a.maxr, a.rcyl,
                             common_wall=not a.fullwall, include_ligand=a.include_ligand)
    figure(results, a.out)


if __name__ == "__main__":
    main()