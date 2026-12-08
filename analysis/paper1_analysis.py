#!/usr/bin/env python3
"""
paper1_analysis.py -- sodium-site release statistics and MD quality control
for the four Paper 1 systems (apo hSGLT1, hSGLT1-MAP17, dapa-hSGLT1-MAP17,
dapa-hSGLT2-MAP17), three replicas each.

WORKFLOW (run from the project root on WCSS)
    1. python paper1_analysis.py --inventory
         lists every PSF / DCD / NAMD config / NAMD log it finds under each
         system folder, reads each DCD header (frames, start step, save
         interval, time per frame) and prints the segid census of the PSF,
         including which segids hold SOD and at which resids.
         -> fill paper1_systems.json from this output. Nothing is guessed.
    2. python paper1_analysis.py --system apo      (one system per job;
       ... --system complex / dapa1 / dapa2         use the sbatch array)
    3. python paper1_analysis.py --report
         merges the four systems, writes the summary tables, the QC report
         and the figures.

WHAT IS MEASURED, AND HOW (no hidden assumptions)
  Site occupancy. For each site a MARKER set of ligand oxygens is fixed in the
  config (hSGLT1 Na3: Asp204 OD1/OD2, Thr395 OG1, Ser396 OG; Na2: Ala76 O,
  Ile79 O, Ser389 O, Ser392 OG, Ser393 O; hSGLT2 Na2: Ala73 O, Ile76 O,
  Ala389 O, Ser392 OG, Ser393 OG). Ser392 OG is included in all Na2
  marker sets (validated: Watanabe 2013 S392C raises Kd 6-fold; Hiraizumi
  2024 cryo-EM). Ser392 backbone O is NOT in Na3 markers, so no dual-site
  ambiguity arises. hSGLT1 uses Ser393 backbone O (Watanabe 2013: S393
  mutations had no effect on Na+ affinity); hSGLT2 uses Ser393 sidechain
  OG (Hiraizumi 2024 cryo-EM structure).
  A Na+ is BOUND at a site in a frame when oxygens from at least MIN_RES
  distinct marker residues lie within rc = 3.13 A (the manuscript's RDF
  cutoff). MIN_RES = 2 is the primary criterion; MIN_RES = 1 (any single
  marker oxygen) is reported alongside as a sensitivity check. Every
  sodium in the box is tested, so bulk entry is detected, not assumed away.

  Events. A binding event is a run of consecutive bound frames. Runs are
  counted raw and "sustained" (>= DWELL, default 1 ns). The first release
  time is the first frame at which the ORIGINAL (placed/inherited) ion is no
  longer the site occupant -- raw, and sustained for >= DWELL.

  Identity. The occupant of each site is recorded per frame, so the analysis
  distinguishes (a) the original ion, (b) the other structural ion
  migrating between sites, and (c) a bulk ion entering.

  Timing. Frame spacing is read from the DCD headers (save interval x
  timestep) and checked against the value in the config; chunk continuity
  is checked from each header's start step.

  Quality control follows
    Soares et al., J. Chem. Inf. Model. 2023, doi:10.1021/acs.jcim.3c00599
    Commun. Biol. 6, 268 (2023), doi:10.1038/s42003-023-04653-0
"""

import os
import re
import sys
import json
import glob
import hashlib
import argparse
from collections import Counter, OrderedDict

import numpy as np

VERSION = "2026-10-19-a"        # bump when analysis output format changes
AKMA_PS = 0.04888821          # 1 AKMA time unit in ps (DCD 'delta' field)
RC = 3.13                     # first-shell cutoff, manuscript Sec. 3.3.1
CONTACT = 4.5                 # interface contact cutoff (calibrated, manuscript Sec. 3.3.3)
COULOMB = 332.0636            # kcal mol-1 A e-2, as defined in NAMD src/common.h
BULK = 6.0                    # ion counted as in bulk when no protein heavy atom is within 6 A
TM13 = {"hSGLT1": (641, 664), "hSGLT2": (649, 672), "hSGLT1_T395A": (641, 664)}
NA3_RES = {"hSGLT1": [204, 392, 395, 396], "hSGLT2": [201, 392, 393, 395, 396],
           "hSGLT1_T395A": [204, 392, 395, 396]}


def hr(t):
    print("\n" + "=" * 78)
    print("  " + t)
    print("=" * 78)


def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def expand(patterns, base):
    out = []
    for p in patterns:
        hits = sorted(glob.glob(os.path.join(base, p)), key=natural_key)
        out += [h for h in hits if h not in out]
    return out


# ---------------------------------------------------------------------------
# site definitions: residue, atom name. Ser392 OG now INCLUDED in Na2 (see docstring)
# ---------------------------------------------------------------------------
SITES = {
    # (resid, atom, expected CHARMM resname). hSGLT1 identities verified against the
    # built PSFs earlier in the project; hSGLT2 A73/I76/A389/S392/S393 from
    # Hiraizumi et al. 2024, A395 from Bisignano et al. 2018, D201/S396 from the
    # manuscript. A mismatch aborts the run.
    "hSGLT1": {
        "Na3": {"markers": [(204, "OD1", "ASP"), (204, "OD2", "ASP"), (395, "OG1", "THR"),
                            (396, "OG", "SER")]},
        # Na2: 5 ligands per Watanabe et al. 2013 (PNAS 110:11337). S392 OG = sidechain
        # (S392C raises Kd 6-fold). S393 O = backbone (S393 mutations no effect on Na+).
        "Na2": {"markers": [(76, "O", "ALA"), (79, "O", "ILE"), (389, "O", "SER"),
                            (392, "OG", "SER"), (393, "O", "SER")]},
    },
    "hSGLT2": {
        "Na3": {"markers": [(201, "OD1", "ASP"), (201, "OD2", "ASP"), (393, "O", "SER"),
                            (395, "O", "ALA"), (396, "O", "SER")]},
        # Na2: 5 ligands per Hiraizumi et al. 2024 (Nat Struct Mol Biol). Both S392 and
        # S393 coordinate via sidechain OG (cryo-EM density).
        "Na2": {"markers": [(73, "O", "ALA"), (76, "O", "ILE"), (389, "O", "ALA"),
                            (392, "OG", "SER"), (393, "OG", "SER")]},
    },
    # Thr395->Ala variant (hSGLT1 numbering). Na3 loses the Thr395 OG1 marker (Ala has
    # no OG1); with min_res=2 an ion must still satisfy Asp204 AND Ser396 to count as
    # "Na3" -- i.e. this asks, correctly, whether anything still holds at the Na3 site.
    # Na2 is unchanged. The Thr395 chi1 block is skipped automatically (par != "hSGLT1").
    "hSGLT1_T395A": {
        "Na3": {"markers": [(204, "OD1", "ASP"), (204, "OD2", "ASP"),
                            (396, "OG", "SER")]},
        # Na2: same as hSGLT1 (S392 OG sidechain, S393 O backbone)
        "Na2": {"markers": [(76, "O", "ALA"), (79, "O", "ILE"), (389, "O", "SER"),
                            (392, "OG", "SER"), (393, "O", "SER")]},
    },
}


# ===== reused, tested QC blocks (from analyse_7yni.py) =====
T975 = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776}   # two-sided 95%, df = n-1


# ---------------------------------------------------------------- statistics
def autocorr_g(x):
    """Statistical inefficiency g = 1 + 2*sum rho(k), summed until rho first
    drops below zero (initial-positive-sequence truncation). N_eff = N/g."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 10 or np.std(x) == 0:
        return 1.0
    y = x - x.mean()
    f = np.fft.rfft(y, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    g = 1.0
    for k in range(1, n // 2):
        if acf[k] <= 0:
            break
        g += 2.0 * acf[k] * (1.0 - k / n)
    return max(1.0, g)


def block_sem(x, nblocks=5):
    x = np.asarray(x, float)
    L = len(x) // nblocks
    if L < 2:
        return float("nan")
    m = [x[i * L:(i + 1) * L].mean() for i in range(nblocks)]
    return float(np.std(m, ddof=1) / np.sqrt(nblocks))


def series_stats(x):
    x = np.asarray(x, float)
    n = len(x)
    g = autocorr_g(x)
    h = n // 2
    a, b = x[:h], x[h:]
    sa, sb = block_sem(a), block_sem(b)
    comb = np.sqrt(sa ** 2 + sb ** 2) if np.isfinite(sa + sb) else float("nan")
    diff = b.mean() - a.mean()
    drift = bool(np.isfinite(comb) and abs(diff) > 2 * max(comb, 1e-12))
    return {"mean": float(x.mean()), "sd": float(x.std(ddof=1)),
            "g": float(g), "n_eff": float(n / g),
            "sem_acf": float(x.std(ddof=1) / np.sqrt(n / g)),
            "sem_block": block_sem(x),
            "half1": float(a.mean()), "half2": float(b.mean()),
            "half_diff": float(diff), "half_sem": float(comb),
            "drift": drift}


def circ_mean_deg(x):
    r = np.radians(np.asarray(x, float))
    return float(np.degrees(np.arctan2(np.sin(r).mean(), np.cos(r).mean())))


# ---------------------------------------------------------------- system
def qc_system(u, report):
    hr("QC-1  SYSTEM COMPOSITION  [JCIM: box, atom count, solvent, salt]")
    L = []
    L.append(("atoms", f"{len(u.atoms)}"))
    try:
        q = float(u.atoms.charges.sum())
        L.append(("net charge (PSF)", f"{q:+.4f} e"
                  + ("" if abs(q) < 1e-3 else "   <-- NOT NEUTRAL")))
    except Exception:
        L.append(("net charge (PSF)", "NOT FOUND (no charges in topology)"))
    for seg in sorted(set(u.atoms.segids)):
        g = u.select_atoms(f"segid {seg}")
        L.append((f"segid {seg}", f"{len(g)} atoms, {len(g.residues)} residues"))
    wat = u.select_atoms("resname TIP3 and name OH2")
    L.append(("water (TIP3)", f"{len(wat)} molecules"))
    memb = u.select_atoms("segid MEMB")
    if len(memb):
        from collections import Counter as _C
        lip = _C(memb.residues.resnames)
        L.append(("lipids", ", ".join(f"{k} {v}" for k, v in sorted(lip.items()))
                  + f"  (total {sum(lip.values())})"))
    ions = u.select_atoms("segid IONS")
    if len(ions):
        from collections import Counter as _C
        ic = _C(ions.resnames)
        L.append(("bulk ions", ", ".join(f"{k} {v}" for k, v in sorted(ic.items()))))
        ncl = ic.get("CLA", 0)
        if len(wat) and ncl:
            # approximate: moles salt per litre water, 55.5 mol/L water
            L.append(("approx. [NaCl]",
                      f"{1000 * ncl / (len(wat) / 55.5):.0f} mM "
                      "(from Cl- count / water count; ignores excluded volume)"))
    for k, v in L:
        print(f"  {k:22s} {v}")
    report.append(("System composition", L))


# ---------------------------------------------------------------- params
KEYS = ["timestep", "rigidBonds", "rigidTolerance", "nonbondedFreq",
        "fullElectFrequency", "stepspercycle", "cutoff", "switching",
        "switchdist", "vdwForceSwitching", "pairlistdist", "PME",
        "PMEGridSpacing", "langevin", "langevinDamping", "langevinTemp",
        "langevinHydrogen", "langevinPiston", "langevinPistonTarget",
        "langevinPistonPeriod", "langevinPistonDecay",
        "langevinPistonTemp", "useGroupPressure", "useFlexibleCell",
        "useConstantRatio", "useConstantArea", "wrapAll", "wrapWater",
        "seed", "temperature", "firsttimestep", "dcdfreq", "restartfreq",
        "outputEnergies", "run", "numsteps", "constraints", "colvars",
        "CUDASOAintegrate", "structure", "coordinates", "bincoordinates",
        "binvelocities", "extendedSystem", "margin"]


def read_namd_config(path):
    """Keyword/value pairs from a NAMD config, with simple Tcl `set`
    substitution. Returns ({key_lower: value}, [parameter files])."""
    tclvars, kv, params = {}, {}, []
    for raw in open(path, errors="replace"):
        line = raw.split("#")[0].split(";")[0].strip()
        if not line:
            continue
        tok = line.split(None, 1)
        key = tok[0]
        val = tok[1].strip() if len(tok) > 1 else ""

        def sub(s):
            for _ in range(5):
                s2 = re.sub(r"\$\{?(\w+)\}?",
                            lambda m: tclvars.get(m.group(1), m.group(0)), s)
                if s2 == s:
                    break
                s = s2
            return s
        val = sub(val)
        if key.lower() == "set":
            p = val.split(None, 1)
            if len(p) == 2:
                tclvars[p[0]] = p[1].strip()
            continue
        if key.lower() == "parameters":
            params.append(val)
            continue
        kv[key.lower()] = val
    return kv, params


def read_namd_log(path):
    info, E, cols = [], [], None
    version, warn, err, ended, wall = None, 0, 0, False, None
    for line in open(path, errors="replace"):
        if line.startswith("Info:"):
            info.append(line[5:].strip())
            if version is None and "NAMD" in line and "for" in line:
                version = line[5:].strip()
        elif line.startswith("ETITLE:"):
            cols = line.split()[1:]
        elif line.startswith("ENERGY:") and cols:
            v = line.split()[1:]
            if len(v) == len(cols):
                try:
                    E.append([float(t) for t in v])
                except ValueError:
                    pass
        elif line.startswith("Warning:") or line.startswith("WARNING"):
            warn += 1
        elif line.startswith("ERROR") or "FATAL ERROR" in line:
            err += 1
        if "End of program" in line:
            ended = True
        if line.startswith("WallClock:"):
            wall = line.strip()
    Earr = np.array(E) if E else None
    return {"info": info, "cols": cols, "E": Earr, "version": version,
            "warn": warn, "err": err, "ended": ended, "wall": wall}


INFO_PATTERNS = [
    ("software", r"^NAMD \S+"),
    ("atoms", r"^\d+ ATOMS$"),
    ("timestep", r"^TIMESTEP\s+"),
    ("seed", r"^RANDOM NUMBER SEED\s+"),
    ("cutoff", r"CUTOFF"),
    ("switching", r"^SWITCHING (ON|OFF|ACTIVE)"),
    ("switchdist", r"^SWITCHING ON\s+"),
    ("vdw force switching", r"VDW FORCE SWITCHING"),
    ("pairlist", r"^PAIRLIST DISTANCE"),
    ("PME", r"PARTICLE MESH EWALD"),
    ("PME grid", r"^PME GRID DIMENSIONS"),
    ("rigid bonds", r"^RIGID BONDS"),
    ("rigid water", r"RIGID WATER|SETTLE"),
    ("thermostat", r"^LANGEVIN (DYNAMICS ACTIVE|TEMPERATURE)"),
    ("damping", r"^LANGEVIN DAMPING"),
    ("barostat", r"LANGEVIN PISTON PRESSURE CONTROL ACTIVE"),
    ("target P", r"^TARGET PRESSURE"),
    ("piston period", r"^OSCILLATION PERIOD"),
    ("piston decay", r"^DECAY TIME"),
    ("cell", r"CELL|CONSTANT RATIO|CONSTANT AREA"),
    ("first step", r"FIRST TIMESTEP"),
    ("colvars", r"[Cc]olvars"),
    ("harmonic restraints", r"HARMONIC CONSTRAINTS ACTIVE"),
]



def qc_independence(snap, report):
    """Returns the set of replica pairs that are identical copies."""
    hr("QC-3  ARE THE REPLICAS INDEPENDENT?  [JCIM, CB: >=3 replicas]")
    reps = sorted(snap)
    rows = []
    dupes = set()
    for key, label in (("first", "first saved frame"), ("10ns", "at 10 ns")):
        for i in range(len(reps)):
            for j in range(i + 1, len(reps)):
                A, B = snap[reps[i]].get(key), snap[reps[j]].get(key)
                if A is None or B is None:
                    continue
                d = float(np.sqrt(((A - B) ** 2).sum(1).mean()))
                flag = ("   <-- IDENTICAL: same seed, these are copies"
                        if d < 1e-3 else "")
                if d < 1e-3:
                    dupes.add((reps[i], reps[j]))
                print(f"  r{reps[i]} vs r{reps[j]}  {label:18s} "
                      f"CA RMSD (no fit) {d:7.3f} A{flag}")
                rows.append((f"r{reps[i]}-r{reps[j]} {label}", f"{d:.3f} A{flag}"))
    print("""
  Starting COORDINATES: check the Methods. If all replicas branch from one
  equilibrated structure they differ in initial VELOCITIES only. [JCIM] asks
  for replicas 'ideally starting from different coordinates and velocities';
  [CB] asks for 'different configurations'. Acceptable when disclosed.""")
    rows.append(("starting coordinates",
                 "state in Methods whether replicas share one equilibrated structure"))
    report.append(("Replica independence", rows))
    return dupes


# ---------------------------------------------------------------- time series
def qc_timeseries(series, discard_ns, report, dupes=()):
    hr(f"QC-4  CONVERGENCE  [CB: time-course + statistics]   "
       f"(first {discard_ns:g} ns discarded)")
    print("""  Per replica: mean, SEM from 5 blocks, statistical inefficiency g
  (N_eff = N/g), and first-half vs second-half means. DRIFT means the halves
  differ by more than 2 combined block SEMs -- the observable has not reached
  a stationary value in this replica, so its mean is NOT yet a result.
""")
    reps = sorted(series)
    names = []
    for r in reps:
        for n in series[r]:
            if n not in names:
                names.append(n)
    rows = []
    for n in names:
        print(f"  {n}")
        means = []
        for r in reps:
            if n not in series[r]:
                continue
            x = np.asarray(series[r][n], float)
            if len(x) < 20:
                continue
            s = series_stats(x)
            means.append(s["mean"])
            print(f"    r{r}: {s['mean']:9.3f} +/- {s['sem_block']:.3f} (block)  "
                  f"g={s['g']:6.1f} N_eff={s['n_eff']:6.1f}   halves "
                  f"{s['half1']:.3f} -> {s['half2']:.3f}"
                  f"   {'DRIFT' if s['drift'] else 'stationary'}"
                  + ("   (N_eff<10: SEM unreliable)" if s["n_eff"] < 10 else ""))
            rows.append((f"{n} r{r}",
                         f"{s['mean']:.3f} +/- {s['sem_block']:.3f}; "
                         f"g={s['g']:.1f}; {'DRIFT' if s['drift'] else 'stationary'}"))
        if len(means) >= 2:
            m = np.mean(means)
            sd = np.std(means, ddof=1)
            sem = sd / np.sqrt(len(means))
            t = T975.get(len(means), 2.0)
            if dupes:
                print(f"    !! replicas {sorted(dupes)} are copies: the "
                      "across-replica SEM and CI below are NOT valid")
            print(f"    across replicas (n={len(means)}): {m:.3f} +/- {sem:.3f} "
                  f"(SEM)   95% CI [{m - t * sem:.3f}, {m + t * sem:.3f}]"
                  f"   replica spread {min(means):.3f}-{max(means):.3f}")
            rows.append((f"{n} across replicas",
                         f"{m:.3f} +/- {sem:.3f} SEM, 95% CI "
                         f"[{m - t * sem:.3f}, {m + t * sem:.3f}] (t, df={len(means) - 1})"))
        print()
    report.append(("Convergence statistics", rows))


# ---------------------------------------------------------------- deposition
def qc_manifest(psf, reps, per, report, max_mb=500):
    hr("QC-5  FILES TO DEPOSIT  [JCIM: inputs in a DOI repository]")
    files = [psf, psf.replace(".psf", ".pdb"), psf.replace(".psf", ".crd")]
    files += glob.glob("toppar/*") + glob.glob("toppar.str")
    for r in reps:
        files += per[r]["cfg"][:1]
        files += glob.glob(f"r{r}/*.coor") + glob.glob(f"r{r}/*.vel") \
            + glob.glob(f"r{r}/*.xsc")
    rows = []
    for f in sorted(set(f for f in files if os.path.isfile(f))):
        mb = os.path.getsize(f) / 1e6
        if mb <= max_mb:
            h = hashlib.sha256(open(f, "rb").read()).hexdigest()[:16]
        else:
            h = "(large; hash separately)"
        print(f"  {f:55s} {mb:9.2f} MB  sha256:{h}")
        rows.append((f, f"{mb:.2f} MB sha256:{h}"))
    print("\n  Also required but not checkable here: ligand CGenFF .str with "
          "penalty scores, analysis scripts (this file), and a DOI (Zenodo).")
    report.append(("Deposition manifest", rows))


def write_report(report, path, title="7YNI occluded hSGLT1-MAP17"):
    with open(path, "w") as fh:
        fh.write(f"# {title} -- MD quality report\n\n")
        fh.write("Checked against: Soares et al., J. Chem. Inf. Model. 2023 "
                 "(doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) "
                 "(doi:10.1038/s42003-023-04653-0).\n\n")
        for title, rows in report:
            fh.write(f"## {title}\n\n| item | value |\n|---|---|\n")
            for k, v in rows:
                fh.write(f"| {k} | {str(v).replace('|', '/')} |\n")
            fh.write("\n")




# ===========================================================================
#  CONFIG
# ===========================================================================
DEFAULT_CONFIG = "paper1_systems.json"


def load_config(path):
    if not os.path.exists(path):
        sys.exit(f"{path} not found. Run --inventory first and fill it in.")
    with open(path) as fh:
        cfg = json.load(fh)
    bad = [f"{n}.{k}" for n, S in cfg.get("systems", {}).items()
           for k, v in S.items() if "FILL" in json.dumps(v)]
    if bad:
        sys.exit(f"{path}: fields still marked FILL -> {bad}. Take them from --inventory.")
    cfg.setdefault("rc", RC)
    cfg.setdefault("min_res", 2)
    cfg.setdefault("dwell_ns", 1.0)
    cfg.setdefault("discard_ns", 0.0)   # full window, no discard (production unrestrained from frame 0)
    return cfg


def sysdir(cfg, name):
    return os.path.join(cfg.get("root", "."), cfg["systems"][name]["dir"])


# ===========================================================================
#  INVENTORY
# ===========================================================================
def dcd_header(path):
    from MDAnalysis.coordinates.DCD import DCDReader
    r = DCDReader(path)
    h = r._file.header
    dt_ps = h["delta"] * h["nsavc"] * AKMA_PS
    out = {"n_frames": r.n_frames, "natoms": h["natoms"], "istart": h["istart"],
           "nsavc": h["nsavc"], "timestep_fs": h["delta"] * AKMA_PS * 1000,
           "dt_ps": dt_ps}
    r.close()
    return out


def psf_census(psf):
    import MDAnalysis as mda
    u = mda.Universe(psf)
    rows = []
    for seg in sorted(set(u.atoms.segids)):
        g = u.select_atoms(f"segid {seg}")
        res = g.residues.resids
        rows.append((seg, len(g), len(g.residues), int(res.min()), int(res.max()),
                     Counter(g.residues.resnames).most_common(3)))
    sod = u.select_atoms("name SOD")
    sodseg = Counter(sod.segids)
    small = {s: sorted(int(x) for x in u.select_atoms(f"name SOD and segid {s}").resids)
             for s in sodseg if sodseg[s] <= 5}
    return len(u.atoms), rows, dict(sodseg), small


def inventory(cfg_path, dirs):
    hr("INVENTORY -- use this to fill paper1_systems.json; nothing is inferred")
    if os.path.exists(cfg_path):
        cfg = json.load(open(cfg_path))
        base = cfg.get("root", ".")
        dirs = dirs or [s["dir"] for s in cfg["systems"].values()]
    else:
        base = "."
    for d in dirs:
        full = os.path.join(base, d)
        print(f"\n### {full}")
        if not os.path.isdir(full):
            print("   NOT FOUND")
            continue
        files = []
        for root, subdirs, fnames in os.walk(full):
            if root[len(full):].count(os.sep) > 2:
                subdirs[:] = []
                continue
            files += [os.path.join(root, f) for f in fnames]
        files.sort(key=natural_key)
        rel = lambda p: os.path.relpath(p, full)
        psfs = [f for f in files if f.endswith(".psf")]
        dcds = [f for f in files if f.endswith(".dcd")]
        cfgs = [f for f in files if f.endswith((".inp", ".conf", ".namd"))]
        logs = [f for f in files if f.endswith((".log", ".out"))]
        print(f"   PSF : {[rel(p) for p in psfs]}")
        for p in psfs[:2]:
            try:
                n, rows, sodseg, small = psf_census(p)
                print(f"   census of {rel(p)}: {n} atoms")
                for seg, na, nr, r0, r1, top in rows:
                    print(f"      {seg:6s} {na:7d} atoms {nr:6d} res  resid {r0}-{r1}  {top}")
                print(f"      SOD by segid: {sodseg}   small SOD segids (resids): {small}")
            except Exception as e:
                print(f"      could not read: {e}")
        print("   DCD (frames, natoms, start step, save interval, timestep fs, ps/frame):")
        for f in dcds:
            try:
                h = dcd_header(f)
                print(f"      {rel(f):48s} {h['n_frames']:6d} {h['natoms']:7d} "
                      f"{h['istart']:>11d} {h['nsavc']:>7d} {h['timestep_fs']:6.2f} "
                      f"{h['dt_ps']:8.2f}")
            except Exception as e:
                print(f"      {rel(f):48s} unreadable: {e}")
        print(f"   NAMD configs: {[rel(c) for c in cfgs]}")
        namdlogs = []
        for f in logs:
            try:
                with open(f, errors="replace") as fh:
                    head = fh.read(400000)
                if "ETITLE:" in head or "Info: NAMD" in head:
                    namdlogs.append(rel(f))
            except Exception:
                pass
        print(f"   NAMD logs   : {namdlogs}")
    print("\nFill in, per system: dir, psf, paralogue (hSGLT1/hSGLT2), ion_segids "
          "(the segid holding the 1-2 structural SOD), map17_segid, transporter_segids, "
          "and per replica the dcd/cfg/log globs IN RUN ORDER.")


# ===========================================================================
#  GEOMETRY HELPERS
# ===========================================================================
def dihedral(p0, p1, p2, p3):
    b0 = p0 - p1
    b1 = (p2 - p1) / np.linalg.norm(p2 - p1)
    b2 = p3 - p2
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def chi_sector(c):
    """Staggered sectors, no library modal values needed:
    p [0,120), m [-120,0), t otherwise."""
    if 0.0 <= c < 120.0:
        return "p"
    if -120.0 <= c < 0.0:
        return "m"
    return "t"


def runs(mask):
    """(start, length) of consecutive True runs."""
    m = np.asarray(mask, bool)
    if not m.any():
        return []
    d = np.diff(np.concatenate(([0], m.astype(int), [0])))
    starts = np.where(d == 1)[0]
    ends = np.where(d == -1)[0]
    return list(zip(starts, ends - starts))


# ===========================================================================
#  ANALYSIS OF ONE SYSTEM
# ===========================================================================
def select_one(u, seltxt, what):
    g = u.select_atoms(seltxt)
    if len(g) != 1:
        found = [(a.segid, a.resid, a.resname, a.name) for a in g][:6]
        sys.exit(f"ABORT: {what}: '{seltxt}' matched {len(g)} atoms {found}. "
                 "Check the residue numbering / atom names for this system.")
    return g


def analyse_replica(u, S, cfg, rep, stride, log):
    from MDAnalysis.lib.distances import distance_array
    from MDAnalysis.analysis.align import rotation_matrix

    rc = cfg["rc"]
    min_res = cfg["min_res"]
    par = S["paralogue"]
    tseg = " ".join(S["transporter_segids"])
    tsel = f"protein and segid {tseg}"

    # ---- frame timing from headers ---------------------------------------
    readers = getattr(u.trajectory, "readers", [u.trajectory])
    hdrs = []
    for r in readers:
        h = r._file.header
        hdrs.append((r.filename, r.n_frames, h["istart"], h["nsavc"],
                     h["delta"] * h["nsavc"] * AKMA_PS / 1000.0))
    dts = sorted(set(round(x[4], 6) for x in hdrs))
    log(f"  replica {rep}: {len(hdrs)} DCD chunk(s), {sum(x[1] for x in hdrs)} frames")
    for fn, n, ist, nsv, dtn in hdrs:
        log(f"     {os.path.basename(fn):40s} frames {n:6d} start {ist:>11d} "
            f"save {nsv:>6d}  {dtn * 1000:.2f} ps/frame")
    if len(dts) != 1:
        sys.exit(f"ABORT: replica {rep} mixes frame spacings {dts} ns; "
                 "stride them to a common spacing before analysis.")
    dt_ns = dts[0]
    gaps = []
    for (f1, n1, i1, s1, _), (f2, n2, i2, s2, _) in zip(hdrs, hdrs[1:]):
        exp = i1 + n1 * s1
        if i2 != exp:
            gaps.append(f"{os.path.basename(f1)} -> {os.path.basename(f2)}: "
                        f"start {i2}, expected {exp} ({(i2 - exp) * dt_ns / s1:+.2f} ns)")
    for g in gaps:
        log(f"     !! CHUNK DISCONTINUITY {g}")
    if abs(dt_ns - S["dt_ns"]) > 0.01 * S["dt_ns"]:
        log(f"     !! header spacing {dt_ns} ns differs from config dt_ns "
            f"{S['dt_ns']}; the HEADER value is used")
    total_ns = u.trajectory.n_frames * dt_ns
    log(f"     raw frames cover {total_ns:.1f} ns before de-duplication/truncation")

    # ---- selections --------------------------------------------------------
    sites = SITES[par]
    mk = {}
    for site, d in sites.items():
        atoms, res_of = [], []
        for resid, name, rname in d["markers"]:
            g = select_one(u, f"{tsel} and resid {resid} and name {name}",
                           f"{par} {site} marker")
            if g[0].resname != rname:
                sys.exit(f"ABORT: {par} {site} marker resid {resid} is {g[0].resname}, "
                         f"expected {rname}. Numbering or paralogue setting is wrong.")
            atoms.append(g[0].index)
            res_of.append(resid)
        ures = sorted(set(res_of))
        R = np.array([[1 if r == ur else 0 for r in res_of] for ur in ures], bool)
        mk[site] = {"idx": np.array(atoms), "res_matrix": R, "residues": ures,
                    "labels": [f"{u.atoms[i].resname}{u.atoms[i].resid}:{u.atoms[i].name}"
                               for i in atoms]}
    if rep == S["_first_rep"]:
        for site in mk:
            log(f"     {site} markers: {mk[site]['labels']}")

    sod = u.select_atoms("name SOD")
    struct = u.select_atoms(f"name SOD and segid {' '.join(S['ion_segids'])}")
    if len(struct) == 0:
        sys.exit(f"ABORT: no SOD in ion_segids {S['ion_segids']}")
    struct_set = set(struct.indices)
    protO = u.select_atoms("protein and name O*")
    watO = u.select_atoms("resname TIP3 and name OH2")
    othO = u.select_atoms("name O* and not protein and not resname TIP3")
    prot = u.select_atoms(tsel)
    exl = S.get("rmsd_exclude", [])
    casel = f"{tsel} and name CA" + (f" and not resid {exl[0]}:{exl[1]}" if exl else "")
    ca = u.select_atoms(casel)
    thr = None
    if par == "hSGLT1":
        thr = {n: select_one(u, f"{tsel} and resid 395 and name {n}", "Thr395")[0]
               for n in ("N", "CA", "CB", "OG1")}

    # interface: TM13 x MAP17 heavy-atom residue contacts
    iface = None
    if S.get("map17_segid"):
        a0, a1 = TM13[par]
        tmh = u.select_atoms(f"{tsel} and resid {a0}:{a1} and not name H*")
        mph = u.select_atoms(f"segid {S['map17_segid']} and not name H*")
        if len(tmh) == 0 or len(mph) == 0:
            sys.exit(f"ABORT: interface selection empty (TM13 {len(tmh)}, MAP17 {len(mph)})")

        def groups(g):
            rid = g.resids
            st = np.r_[0, np.where(np.diff(rid) != 0)[0] + 1]
            return st, rid[st]
        tst, tres = groups(tmh)
        mst, mres = groups(mph)
        iface = {"tm": tmh, "mp": mph, "tst": tst, "mst": mst, "tres": tres,
                 "mres": mres, "count": np.zeros((len(tres), len(mres)), int)}
    # Na3 per-residue electrostatics (PSF charges; unshifted Coulomb, eps_r = 1)
    elec_res = {}
    try:
        _ = u.atoms.charges
        for r in NA3_RES[par]:
            g = u.select_atoms(f"{tsel} and resid {r}")
            if len(g):
                elec_res[r] = g
    except Exception:
        log("     !! no charges in topology: electrostatics skipped")

    R_opt = S["replicas"][rep]
    ignore_labels = bool(R_opt.get("ignore_step_labels", False))
    max_ns = S.get("max_ns")

    # ---- seam check: is each chunk the physical continuation of the previous?
    from MDAnalysis.analysis.align import rotation_matrix as _rm
    cas = u.select_atoms(f"{tsel} and name CA")

    def fitted(i, j):
        u.trajectory[i]
        a = cas.positions - cas.positions.mean(0)
        u.trajectory[j]
        b = cas.positions - cas.positions.mean(0)
        Rm, _ = _rm(b, a)
        return float(np.sqrt((((b @ Rm.T) - a) ** 2).sum(1).mean()))
    starts = np.cumsum([0] + [h[1] for h in hdrs])
    base = [fitted(k, k + 1) for k in range(0, min(hdrs[0][1] - 1, 50), 10)]
    b_med = float(np.median(base)) if base else float("nan")
    log(f"     frame-to-frame CA RMSD within chunk 1 (baseline): {b_med:.2f} A")
    seams = []
    for k in range(1, len(hdrs)):
        sr = fitted(starts[k] - 1, starts[k])
        bad = sr > max(3 * b_med, 1.0)
        seams.append((os.path.basename(hdrs[k][0]), sr, bad))
        log(f"     seam {os.path.basename(hdrs[k - 1][0])} -> {os.path.basename(hdrs[k][0])}: "
            f"CA RMSD {sr:.2f} A" + ("   !! NOT A CONTINUATION -- check this chunk" if bad else ""))
    if any(b for _, _, b in seams):
        sys.exit(f"ABORT: replica {rep}: a chunk boundary is not continuous (see seams above).")

    # keep frames by NAMD step so frames re-written after a restart are used once,
    # unless this replica's step labels are known to be unreliable
    keep, steps, last = [], [], None
    g0 = 0
    if ignore_labels:
        log("     step labels IGNORED for this replica (config): frames taken in chunk "
            "order; continuity verified by the seam check above")
        nsv0 = hdrs[0][3]
        for fn, n, ist, nsv, _ in hdrs:
            for j in range(n):
                keep.append(g0 + j)
                steps.append(hdrs[0][2] + len(steps) * nsv0)
            g0 += n
        hdrs_iter = []
    else:
        hdrs_iter = hdrs
    for fn, n, ist, nsv, _ in hdrs_iter:
        dup = 0
        for j in range(n):
            st = ist + j * nsv
            if last is None or st > last:
                keep.append(g0 + j)
                steps.append(st)
                last = st
            else:
                dup += 1
        if dup:
            log(f"     !! {os.path.basename(fn)}: {dup} frame(s) repeat step labels already "
                "read; they were DROPPED. If this chunk's config restarts from the previous "
                "chunk's restart file with an unchanged firsttimestep (labels repeat, physics "
                "continues), set \"ignore_step_labels\": true for this replica.")
        g0 += n
    if max_ns:
        nmax = int(round(max_ns / dt_ns))
        if len(keep) > nmax:
            log(f"     truncated to {max_ns} ns: {len(keep)} -> {nmax} frames")
            keep, steps = keep[:nmax], steps[:nmax]
        elif len(keep) < nmax:
            log(f"     !! only {len(keep) * dt_ns:.1f} ns available, target {max_ns} ns")
    keep = keep[::stride]
    steps = np.array(steps[::stride])
    frames = keep
    nF = len(frames)
    # wrap safety: a transporter made of several molecules (chain breaks) is wrapped
    # fragment by fragment by NAMD when wrapAll is on; reassemble every frame
    # bond-connected molecules (from the PSF), not segids: NAMD wraps per molecule
    whole = u.select_atoms("protein")
    if S.get("ligand_segid"):
        whole = whole | u.select_atoms(f"segid {S['ligand_segid']}")
    frags = [f for f in whole.fragments if len(f) > 1]
    frags.sort(key=lambda f: -len(f))
    frag_off = None
    n_reassembled = 0
    heavy = u.select_atoms("protein and not name H*")
    phos = u.select_atoms("name P and not protein")
    n248 = u.select_atoms(f"{tsel} and resid 248 and name CA and resname ASN") if par.startswith("hSGLT1") else \
        u.select_atoms(f"{tsel} and resid 0")
    dprot = {int(i): np.zeros(nF) for i in struct.indices}
    zrel = {int(i): np.zeros(nF) for i in struct.indices}   # z to midplane, time-unwrapped
    zr_prev = {int(i): None for i in struct.indices}        # previous raw ion-z relative to COM
    zuw = {int(i): 0.0 for i in struct.indices}             # accumulated unwrapped ion-z rel COM
    z248 = np.full(nF, np.nan)
    orient_ok = None
    pup = np.full(nF, np.nan)
    plo = np.full(nF, np.nan)
    occ = {s: np.full(nF, -1, int) for s in mk}
    occ1 = {s: np.full(nF, -1, int) for s in mk}
    ncont = {s: np.zeros(nF, int) for s in mk}
    nprotO = {s: np.full(nF, np.nan) for s in mk}
    nwat = {s: np.full(nF, np.nan) for s in mk}
    noth = {s: np.full(nF, np.nan) for s in mk}
    dcen = {int(i): {s: np.zeros(nF) for s in mk} for i in struct.indices}
    dcom = {int(i): np.zeros(nF) for i in struct.indices}
    og1 = np.full(nF, np.nan)
    chi = np.full(nF, np.nan)
    rmsd = np.zeros(nF)
    vol = np.zeros(nF)
    ca_ref = None
    snap = {}
    elec = {r: np.full(nF, np.nan) for r in elec_res}
    box0 = None
    k10 = int(round(10.0 / (dt_ns * stride)))

    def mimg(d, L):
        return d - L * np.round(d / L)

    for fi, ts in enumerate(u.trajectory[frames]):
        box = ts.dimensions
        P = ts.positions
        if len(frags) > 1:
            if not np.allclose(box[3:], 90.0):
                sys.exit("ABORT: fragment reassembly implemented for orthorhombic boxes only")
            coms = [P[f.indices].mean(0) for f in frags]     # geometric centres
            if frag_off is None:
                frag_off = [mimg(c - coms[0], box[:3]) for c in coms]
            for f, c, o in zip(frags, coms, frag_off):
                n = np.round(((c - coms[0]) - o) / box[:3])
                if np.any(n != 0):
                    P[f.indices] -= n * box[:3]
                    n_reassembled += 1
            ts.positions = P
        if fi == 0 and not np.isfinite(P).all():
            sys.exit("ABORT: non-finite coordinates in the first analysed frame")
        spos = P[sod.indices]
        com = prot.center_of_mass().reshape(1, 3)
        if not np.isfinite(com).all():
            sys.exit("ABORT: protein centre of mass is not finite (masses missing from PSF?)")
        # bilayer midplane from phosphorus atoms, taken relative to the protein centre
        if len(phos):
            dzp = mimg(P[phos.indices, 2] - com[0, 2], box[2])
            zu, zl = np.median(dzp[dzp > 0]), np.median(dzp[dzp < 0])
            mid = com[0, 2] + 0.5 * (zu + zl)
            pup[fi], plo[fi] = 0.5 * (zu - zl), -0.5 * (zu - zl)
        else:
            mid = com[0, 2]
        if len(n248):
            z248[fi] = mimg(P[n248[0].index, 2] - mid, box[2])
            if fi == 0:
                # topology cross-check: Asn248 is the N-glycosylated (extracellular) residue
                # and the N-terminus is extracellular (Turk et al. 1996, JBC 271:1925)
                nter = u.select_atoms(f"{tsel} and name CA")
                nter = nter[np.argmin(nter.resids)]
                zn = mimg(P[nter.index, 2] - mid, box[2])
                same = (np.sign(zn) == np.sign(z248[0])) and abs(zn) > 5.0 and abs(z248[0]) > 5.0
                log(f"     orientation: Asn248 CA z = {z248[0]:+.1f} A, N-terminal "
                    f"{nter.resname}{nter.resid} CA z = {zn:+.1f} A relative to the midplane -> "
                    + ("consistent (both extracellular side)" if same else
                       "!! not decisive (opposite signs or a landmark within 5 A of the midplane): "
                       "sides reported relative to Asn248 only"))
                orient_ok = bool(same)
        for i in struct.indices:
            ii = int(i)
            dprot[ii][fi] = distance_array(P[i].reshape(1, 3), P[heavy.indices], box=box).min()
            # position along the membrane normal, unwrapped in time in the protein frame:
            # distances use minimum image, but a *position* trace must be made continuous or an
            # ion drifting past half the box in bulk folds to the wrong leaflet (JCTC 2023, 19:3406).
            zr = float(P[i, 2] - com[0, 2])
            if zr_prev[ii] is None:
                zuw[ii] = zr - box[2] * round(zr / box[2])          # nearest image at t0
            else:
                dz = zr - zr_prev[ii]
                dz -= box[2] * round(dz / box[2])                   # continuous increment
                zuw[ii] += dz
            zr_prev[ii] = zr
            zrel[ii][fi] = zuw[ii] - (mid - com[0, 2])             # relative to midplane
        for s, m in mk.items():
            mpos = P[m["idx"]]
            D = distance_array(mpos, spos, box=box)            # markers x sod
            W = D <= rc
            resW = (m["res_matrix"].astype(int) @ W.astype(int)) > 0   # res x sod
            cnt = resW.sum(0)
            dmin = D.min(0)
            for crit, arr in ((min_res, occ), (1, occ1)):
                cand = np.where(cnt >= crit)[0]
                if len(cand):
                    best = cand[np.lexsort((dmin[cand], -cnt[cand]))[0]]
                    arr[s][fi] = int(sod.indices[best])
            if occ[s][fi] >= 0:
                j = int(np.where(sod.indices == occ[s][fi])[0][0])
                ncont[s][fi] = int(cnt[j])
                ip = spos[j].reshape(1, 3)
                nprotO[s][fi] = int((distance_array(ip, P[protO.indices], box=box) <= rc).sum())
                nwat[s][fi] = int((distance_array(ip, P[watO.indices], box=box) <= rc).sum())
                noth[s][fi] = (int((distance_array(ip, P[othO.indices], box=box) <= rc).sum())
                               if len(othO) else 0)
            cen = mpos.mean(0).reshape(1, 3)
            for i in struct.indices:
                dcen[int(i)][s][fi] = distance_array(P[i].reshape(1, 3), cen, box=box)[0, 0]
        for i in struct.indices:
            dcom[int(i)][fi] = distance_array(P[i].reshape(1, 3), com, box=box)[0, 0]
        if thr is not None:
            chi[fi] = dihedral(*(P[thr[n].index] for n in ("N", "CA", "CB", "OG1")))
            if occ["Na3"][fi] >= 0:
                og1[fi] = distance_array(P[thr["OG1"].index].reshape(1, 3),
                                         P[occ["Na3"][fi]].reshape(1, 3), box=box)[0, 0]
        c = ca.positions - ca.positions.mean(0)
        if ca_ref is None:
            ca_ref = c.copy()
        R, _ = rotation_matrix(c, ca_ref)
        rmsd[fi] = np.sqrt((((c @ R.T) - ca_ref) ** 2).sum(1).mean())
        vol[fi] = float(np.prod(box[:3]))
        if box0 is None:
            box0 = [float(x) for x in box[:3]]
        if iface is not None:
            W = distance_array(P[iface["tm"].indices], P[iface["mp"].indices], box=box) <= CONTACT
            Wr = np.logical_or.reduceat(W, iface["tst"], axis=0)
            Wr = np.logical_or.reduceat(Wr, iface["mst"], axis=1)
            iface["count"] += Wr
        if elec_res and occ["Na3"][fi] >= 0:
            ion = occ["Na3"][fi]
            qi = float(u.atoms[ion].charge)
            ip = P[ion].reshape(1, 3)
            for r, g in elec_res.items():
                d = distance_array(ip, P[g.indices], box=box)[0]
                elec[r][fi] = COULOMB * qi * float(np.sum(g.charges / d))
        if fi == 0:
            snap["first"] = u.select_atoms(f"{tsel} and name CA").positions.copy()
        if fi == k10:
            snap["10ns"] = u.select_atoms(f"{tsel} and name CA").positions.copy()

    zmax = max((float(np.nanmax(np.abs(zrel[int(i)]))) for i in struct.indices), default=0.0)
    half = 0.5 * box0[2] if box0 else float("nan")
    log(f"     PBC: distances use the minimum-image convention; ion positions along the normal are "
        f"time-unwrapped in the protein frame. max |z-midplane| = {zmax:.1f} A (half-box {half:.1f} A)"
        + ("  -- unwrapping resolved at least one periodic fold" if zmax > half
           else "  -- no ion crossed half-box"))
    log(f"     wrapping: {len(frags)} bonded protein/ligand molecule(s) reassembled about the "
        f"largest; {n_reassembled} molecule-frame image shifts undone"
        + ("" if n_reassembled == 0 else " (coordinates were wrapped per molecule)"))
    step = dt_ns * stride
    nsv0 = hdrs[0][3]
    t = (steps - hdrs[0][2] + nsv0) / nsv0 * dt_ns    # ns, from NAMD step numbers
    return {"t": t, "step_ns": step, "occ": occ, "occ1": occ1, "ncont": ncont,
            "nprotO": nprotO, "nwat": nwat, "noth": noth, "dcen": dcen, "dcom": dcom,
            "og1": og1, "chi": chi, "rmsd": rmsd, "vol": vol, "snap": snap,
            "struct": sorted(struct_set), "gaps": gaps, "total_ns": nF * step,
            "struct_labels": {int(a.index): f"{a.segid}{a.resid}" for a in struct},
            "labels": {s: mk[s]["labels"] for s in mk},
            "box0": box0, "elec": elec, "dprot": dprot, "zrel": zrel, "z248": z248,
            "orient_ok": orient_ok, "nfrag": len(frags), "n_reassembled": n_reassembled, "pup": pup, "plo": plo,
            "iface": (None if iface is None else
                      {"tm": [int(x) for x in iface["tres"]], "mp": [int(x) for x in iface["mres"]],
                       "occ": (iface["count"] / nF).tolist()})}


def itinerary(A, ion, dwell_ns):
    """Per-frame state of one structural ion -> segments >= dwell (shorter ones merged)."""
    step = A["step_ns"]
    dwell = max(1, int(round(dwell_ns / step)))
    st = np.full(len(A["t"]), "protein", dtype=object)
    st[A["dprot"][ion] > BULK] = "bulk"
    st[A["occ"]["Na2"] == ion] = "Na2"
    st[A["occ"]["Na3"] == ion] = "Na3"
    lab = list(st)
    runs_, k = [], 0
    while k < len(lab):
        j = k
        while j < len(lab) and lab[j] == lab[k]:
            j += 1
        runs_.append([lab[k], k, j])
        k = j
    # one pass: a run shorter than the dwell takes the state of the last long run
    # (or, at the very start, of the first long run)
    long_states = [r[0] for r in runs_ if r[2] - r[1] >= dwell]
    prev = long_states[0] if long_states else runs_[0][0]
    for r in runs_:
        if r[2] - r[1] >= dwell:
            prev = r[0]
        else:
            for q in range(r[1], r[2]):
                lab[q] = prev
    segs, k = [], 0
    while k < len(lab):
        j = k
        while j < len(lab) and lab[j] == lab[k]:
            j += 1
        segs.append((lab[k], float(A["t"][k] - step), float(A["t"][j - 1])))
        k = j
    exit_ns, side = None, None
    for sname, a, b in segs:
        if sname == "bulk":
            exit_ns = a
            fi = int(round(a / step))
            fi = min(max(fi, 0), len(A["t"]) - 1)
            z = A["zrel"][ion][fi]
            ref = np.nanmedian(A["z248"]) if np.isfinite(A["z248"]).any() else np.nan
            if np.isfinite(ref) and A.get("orient_ok"):
                side = "extracellular" if np.sign(z) == np.sign(ref) else "intracellular"
            elif np.isfinite(ref):
                side = "Asn248 side" if np.sign(z) == np.sign(ref) else "opposite Asn248"
            else:
                side = "above midplane" if z > 0 else "below midplane"
            break
    return {"segments": [[x, round(a, 1), round(b, 1)] for x, a, b in segs],
            "exit_bulk_ns": exit_ns, "exit_side": side, "final_state": segs[-1][0],
            "final_dprot_A": float(np.median(A["dprot"][ion][-max(1, int(round(10 / step))):]))}


def placement(S, psf):
    """Where each structural ion sits in the BUILT structure (step5_input.pdb)."""
    import MDAnalysis as mda
    pdb = psf[:-4] + ".pdb"
    if not os.path.exists(pdb):
        return {}
    u = mda.Universe(psf, pdb)
    tsel = f"protein and segid {' '.join(S['transporter_segids'])}"
    out = {}
    cents = {}
    for site, d in SITES[S["paralogue"]].items():
        g = sum((u.select_atoms(f"{tsel} and resid {r} and name {n}") for r, n, _ in d["markers"]),
                u.atoms[[]])
        cents[site] = g.positions.mean(0) if len(g) else None
    for a in u.select_atoms(f"name SOD and segid {' '.join(S['ion_segids'])}"):
        dd = {site: (float(np.linalg.norm(a.position - c)) if c is not None else None)
              for site, c in cents.items()}
        near = min((v, k) for k, v in dd.items() if v is not None)
        out[f"{a.segid}{a.resid}"] = {"dist_A": dd,
                                      "placed_at": near[1] if near[0] < 3.5 else "no site"}
    return out


def site_stats(A, site, dwell_ns, original):
    """Release/binding statistics for one site in one replica."""
    step = A["step_ns"]
    dwell = max(1, int(round(dwell_ns / step)))
    o = A["occ"][site]
    bound = o >= 0
    rr = runs(bound)
    sus = [(s, l) for s, l in rr if l >= dwell]
    out = OrderedDict()
    out["bound_frac"] = float(bound.mean())
    out["bound_frac_anymarker"] = float((A["occ1"][site] >= 0).mean())
    out["bound_ns"] = float(bound.sum() * step)
    out["events_raw"] = len(rr)
    out["events_sustained"] = len(sus)
    out["longest_bound_ns"] = float(max((l for _, l in rr), default=0) * step)
    out["last_bound_ns"] = float(A["t"][np.where(bound)[0][-1]]) if bound.any() else None
    out["bound_at_end"] = bool(bound[-1])
    out["original_ion"] = original
    if original is not None:
        notorig = o != original
        out["first_release_raw_ns"] = (float(A["t"][np.argmax(notorig)])
                                       if notorig.any() else None)
        rel = [(s, l) for s, l in runs(notorig) if l >= dwell]
        out["first_release_sustained_ns"] = float(A["t"][rel[0][0]]) if rel else None
        out["original_frac"] = float((o == original).mean())
        dc = A["dcen"][original][site]
        tail = max(1, int(round(10.0 / step)))
        out["original_final_dist_site_A"] = float(np.median(dc[-tail:]))
        out["original_max_dist_site_A"] = float(dc.max())
    occupants = Counter(int(x) for x in o[o >= 0])
    struct = set(A["struct"])
    out["occupants_frames"] = {str(k): int(v) for k, v in occupants.items()}
    out["bulk_ion_frames"] = int(sum(v for k, v in occupants.items() if k not in struct))
    out["other_structural_frames"] = int(sum(v for k, v in occupants.items()
                                             if k in struct and k != original))
    if bound.any():
        out["mean_protein_O"] = float(np.nanmean(A["nprotO"][site][bound]))
        out["mean_water"] = float(np.nanmean(A["nwat"][site][bound]))
        out["mean_other_O"] = float(np.nanmean(A["noth"][site][bound]))
        out["mean_CN"] = out["mean_protein_O"] + out["mean_water"] + out["mean_other_O"]
    return out


# ===========================================================================
#  QC-2 for runs made of several restart segments
# ===========================================================================
PHYSICS_KEYS = ["timestep", "rigidbonds", "nonbondedfreq", "fullelectfrequency",
                "cutoff", "switching", "switchdist", "vdwforceswitching",
                "pairlistdist", "pme", "pmegridspacing", "pmeinterporder",
                "langevin", "langevindamping", "langevintemp", "langevinhydrogen",
                "langevinpiston", "langevinpistontarget", "langevinpistonperiod",
                "langevinpistondecay", "langevinpistontemp", "usegrouppressure",
                "useflexiblecell", "useconstantratio", "useconstantarea",
                "exclude", "1-4scaling", "constraints", "colvars", "wrapall", "wrapwater",
                "wrapnearest", "dcdfreq"]
INFO_PHYS = ["software", "timestep", "cutoff", "switching", "switchdist",
             "vdw force switching", "pairlist", "PME", "rigid bonds",
             "rigid water", "thermostat", "damping", "barostat", "target P",
             "piston period", "piston decay"]


def qc_params_segments(S, base, report, log):
    hr_ = "QC-2  SIMULATION CONDITIONS, EVERY SEGMENT, READ FROM FILES  [JCIM]"
    log("\n" + "=" * 78 + "\n  " + hr_ + "\n" + "=" * 78)
    rows, per, all_seeds = [], {}, []
    phys_cfg, phys_info = {}, {}
    for rep, R in S["replicas"].items():
        cfgs = expand(R.get("cfg", []), base)
        logs = []
        for lg in expand(R.get("log", []), base):
            L = read_namd_log(lg)
            if L["cols"]:
                L["file"] = lg
                c = {n: i for i, n in enumerate(L["cols"])}
                L["ts0"] = L["E"][0, c["TS"]] if L["E"] is not None else np.inf
                logs.append(L)
        logs.sort(key=lambda L: L["ts0"])
        per[rep] = {"cfg": cfgs, "logs": logs}
        log(f"\n  replica {rep}: {len(cfgs)} config(s), {len(logs)} NAMD log(s)")
        seeds_rep = []
        for L in logs:
            info = L["info"]
            seed = next((s.split()[-1] for s in info if s.startswith("RANDOM NUMBER SEED")), None)
            first = next((s.split()[-1] for s in info if "FIRST TIMESTEP" in s), None)
            c = {n: i for i, n in enumerate(L["cols"])}
            last = int(L["E"][-1, c["TS"]]) if L["E"] is not None else None
            restr = any("HARMONIC CONSTRAINTS ACTIVE" in s for s in info)
            colv = any("olvars" in s for s in info)
            log(f"     {os.path.relpath(L['file'], base):46s} seed {seed}  "
                f"steps {first}->{last}  finished {L['ended']}  "
                f"warn {L['warn']} err {L['err']}"
                + ("  !! HARMONIC RESTRAINTS" if restr else "")
                + ("  !! COLVARS" if colv else ""))
            seeds_rep.append(seed)
            all_seeds.append((rep, seed))
            rows.append((f"r{rep} {os.path.basename(L['file'])}",
                         f"seed {seed}; steps {first}-{last}; finished {L['ended']}; "
                         f"warnings {L['warn']}; errors {L['err']}"
                         + ("; HARMONIC RESTRAINTS" if restr else "")))
            for label, pat in INFO_PATTERNS:
                if label in INFO_PHYS:
                    hit = next((s for s in info if re.search(pat, s)), None)
                    phys_info.setdefault(label, set()).add(hit)
        dup = [s for s, n in Counter(x for x in seeds_rep if x).items() if n > 1]
        if dup:
            log(f"     !! seed(s) {dup} reused across segments of this replica "
                "(Freddolino, namd-l 2008: accumulating drift in Langevin forces)")
        for cf in cfgs:
            kv, params = read_namd_config(cf)
            for k in PHYSICS_KEYS:
                if k in kv:
                    phys_cfg.setdefault(k, set()).add(kv[k])
            per[rep].setdefault("params", params)
            if kv.get("constraints", "off").lower() in ("on", "yes", "true"):
                log(f"     !! {os.path.relpath(cf, base)}: constraints ON")
            if kv.get("colvars", "off").lower() in ("on", "yes", "true"):
                log(f"     !! {os.path.relpath(cf, base)}: colvars ON")
    cross = [s for s, n in Counter(s for _, s in all_seeds if s).items() if n > 1]
    if cross:
        log(f"\n  !! seed(s) {cross} appear in more than one segment/replica")
    log("\n  Physics settings across ALL segments and replicas "
        "(one value = consistent):")
    for k in PHYSICS_KEYS:
        if k in phys_cfg:
            v = phys_cfg[k]
            flag = "" if len(v) == 1 else "   <-- CHANGES BETWEEN SEGMENTS/REPLICAS"
            log(f"     cfg  {k:22s} {sorted(v)}{flag}")
            rows.append((f"cfg {k}", f"{sorted(v)}{flag}"))
    for k in INFO_PHYS:
        if k in phys_info:
            v = sorted(x for x in phys_info[k] if x) or ["NOT FOUND"]
            flag = "" if len(phys_info[k]) == 1 else "   <-- DIFFERS"
            log(f"     log  {k:22s} {v}{flag}")
            rows.append((f"log {k}", f"{v}{flag}"))
    params = next((p["params"] for p in per.values() if p.get("params")), [])
    if params:
        rows.append(("force-field files", "; ".join(os.path.basename(p) for p in params)))
        if not any("36m" in p for p in params):
            log("     !! no par_all36m file in 'parameters' -- confirm CHARMM36m")
    log("\n  Thermodynamics over the concatenated production (ENERGY lines):")
    for rep, d in per.items():
        if not d["logs"]:
            log(f"     r{rep}: no NAMD logs found")
            continue
        cols = d["logs"][0]["cols"]
        E = np.vstack([L["E"] for L in d["logs"] if L["E"] is not None
                       and L["cols"] == cols])
        c = {n: i for i, n in enumerate(cols)}
        ts = E[:, c["TS"]]
        try:
            spn = 1e6 / float(sorted(phys_cfg.get("timestep", {"2.0"}))[0])
        except ValueError:
            spn = 5e5
        for name in ("TEMP", "PRESSAVG", "VOLUME", "POTENTIAL"):
            if name in c:
                x = E[:, c[name]]
                q = max(1, len(x) // 4)
                sl = np.polyfit(ts - ts[0], x, 1)[0] * spn
                log(f"     r{rep} {name:9s} mean {x.mean():14.3f} sd {x.std():10.3f}  "
                    f"first-q {x[:q].mean():14.3f} last-q {x[-q:].mean():14.3f}  "
                    f"trend {sl:+.3g}/ns")
                rows.append((f"r{rep} {name}", f"{x.mean():.3f} +/- {x.std():.3f}; "
                             f"trend {sl:+.3g}/ns"))
    report.append(("Simulation conditions (all segments)", rows))
    return per


# ===========================================================================
#  DRIVER: one system
# ===========================================================================
def run_system(cfg, name, stride, outdir):
    import MDAnalysis as mda
    import warnings
    warnings.simplefilter("ignore")
    S = cfg["systems"][name]
    base = sysdir(cfg, name)
    psf = os.path.join(base, S["psf"])
    if not os.path.exists(psf):
        sys.exit(f"ABORT: {psf} not found")
    S["_first_rep"] = sorted(S["replicas"])[0]
    os.makedirs(outdir, exist_ok=True)
    lines = []

    def log(s=""):
        print(s)
        lines.append(s)

    log(f"paper1_analysis.py VERSION {VERSION}")
    log(f"SYSTEM {name}: {S['label']}   ({S['paralogue']}, {base})")
    log(f"criteria: rc={cfg['rc']} A, bound = >= {cfg['min_res']} distinct marker "
        f"residues (sensitivity: >= 1), dwell {cfg['dwell_ns']} ns")
    report = []
    u0 = mda.Universe(psf)

    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()) as f:
        qc_system(u0, report)
    log(f.getvalue())
    per = qc_params_segments(S, base, report, log)

    results, series, snaps = {}, {}, {}
    placed = placement(S, psf)
    for k, v in placed.items():
        log(f"  built structure: {k} placed at {v['placed_at']}  "
            + "  ".join(f"d({s_})={d_:.2f} A" for s_, d_ in v["dist_A"].items() if d_ is not None))
    for rep in sorted(S["replicas"]):
        dcds = expand(S["replicas"][rep]["dcd"], base)
        if not dcds:
            sys.exit(f"ABORT: replica {rep}: no DCD matches {S['replicas'][rep]['dcd']}")
        u = mda.Universe(psf, dcds)
        A = analyse_replica(u, S, cfg, rep, stride, log)
        orig = {}
        for s in A["occ"]:
            first = A["occ"][s][: max(1, int(round(1.0 / A["step_ns"])))]
            cand = [x for x in first if x in A["struct"]]
            orig[s] = int(Counter(cand).most_common(1)[0][0]) if cand else None
        for s in A["occ"]:
            if orig[s] is None:
                near = [(A["struct_labels"][i], round(float(A["dcen"][i][s][0]), 2))
                        for i in A["struct"]]
                log(f"     {s}: no structural ion satisfies the site criterion in the "
                    f"first 1 ns (structural ion distances to the {s} centroid at frame 0: "
                    f"{near}); release statistics not defined for this site")
            else:
                log(f"     {s}: original occupant {A['struct_labels'][orig[s]]}")
        R = {s: site_stats(A, s, cfg["dwell_ns"], orig[s]) for s in A["occ"]}
        both = (A["occ"]["Na3"] >= 0) & (A["occ"]["Na2"] >= 0) & \
               (A["occ"]["Na3"] != A["occ"]["Na2"])
        R["both_frac"] = float(both.mean())
        R["total_ns"] = A["total_ns"]
        R["chunk_gaps"] = A["gaps"]
        R["struct_labels"] = {str(k): v for k, v in A["struct_labels"].items()}
        R["box0"] = A["box0"]
        R["n_transporter_fragments"] = A["nfrag"]
        R["n_image_shifts_undone"] = A["n_reassembled"]
        R["orientation_consistent"] = A["orient_ok"]
        R["placement"] = placed
        R["itinerary"] = {A["struct_labels"][i]: itinerary(A, i, cfg["dwell_ns"])
                          for i in A["struct"]}
        for lab_, it in R["itinerary"].items():
            log(f"     {lab_} (built at {placed.get(lab_, {}).get('placed_at', '?')}): " +
                " | ".join(f"{x} {a:.0f}-{b:.0f}" for x, a, b in it["segments"]) +
                (f"   -> bulk at {it['exit_bulk_ns']:.1f} ns ({it['exit_side']})"
                 if it["exit_bulk_ns"] is not None else ""))
        R["iface"] = A["iface"]
        if A["elec"]:
            b3 = A["occ"]["Na3"] >= 0
            secs = np.array([chi_sector(c) for c in A["chi"]]) if S["paralogue"] == "hSGLT1" else None
            R["na3_elec"] = {}
            for r, e in A["elec"].items():
                d = {"all_bound": float(np.nanmean(e[b3])) if b3.any() else None,
                     "n_bound": int(b3.sum())}
                if secs is not None:
                    for k in "ptm":
                        m = b3 & (secs == k)
                        d[k] = float(np.nanmean(e[m])) if m.any() else None
                        d[f"n_{k}"] = int(m.sum())
                R["na3_elec"][str(r)] = d
        R["original"] = {st: orig[st] for st in orig}
        if S["paralogue"] == "hSGLT1":
            sec = np.array([chi_sector(c) for c in A["chi"]])
            b3 = A["occ"]["Na3"] >= 0
            R["thr395"] = {
                "sector_all": {k: float((sec == k).mean()) for k in "ptm"},
                "sector_Na3bound": ({k: float((sec[b3] == k).mean()) for k in "ptm"}
                                    if b3.any() else None),
                "og1_in_shell_frac_bound": (float((A["og1"][b3] <= cfg["rc"]).mean())
                                            if b3.any() else None),
                "og1_median_bound_A": (float(np.nanmedian(A["og1"][b3]))
                                       if b3.any() else None),
                "first_frame_sector": str(sec[0]),
                "circ_mean_chi1": circ_mean_deg(A["chi"])}
        results[rep] = R
        snaps[rep] = A["snap"]
        cut = slice(int(round(cfg["discard_ns"] / A["step_ns"])), None)
        series[rep] = {"Na3 bound (0/1)": (A["occ"]["Na3"] >= 0).astype(float)[cut],
                       "Na2 bound (0/1)": (A["occ"]["Na2"] >= 0).astype(float)[cut],
                       "CA RMSD (A)": A["rmsd"][cut],
                       "box volume (A^3)": A["vol"][cut]}
        if S["paralogue"] == "hSGLT1":
            series[rep]["Thr395 OG1-Na3 (A, bound frames)"] = \
                A["og1"][cut][~np.isnan(A["og1"][cut])]
        # per-frame CSV for figures
        csv = os.path.join(outdir, f"{name}_r{rep}_timeseries.csv")
        cols = OrderedDict([("t_ns", A["t"]), ("ca_rmsd", A["rmsd"])])
        for s in A["occ"]:
            cols[f"{s}_occupant"] = A["occ"][s]
            cols[f"{s}_occupant_anymarker"] = A["occ1"][s]
            cols[f"{s}_is_original"] = (A["occ"][s] == (orig[s] if orig[s] is not None else -99)).astype(int)
            cols[f"{s}_water"] = A["nwat"][s]
        for i in A["struct"]:
            for s in A["occ"]:
                cols[f"ion{i}_d_{s}"] = A["dcen"][i][s]
            cols[f"ion{i}_d_proteinCOM"] = A["dcom"][i]
            cols[f"ion{i}_d_protein_heavy"] = A["dprot"][i]
            cols[f"ion{i}_z_midplane"] = A["zrel"][i]
        cols["asn248_z"] = A["z248"]
        cols["P_upper_z"] = A["pup"]
        cols["P_lower_z"] = A["plo"]
        if S["paralogue"] == "hSGLT1":
            cols["thr395_og1_na3"] = A["og1"]
            cols["thr395_chi1"] = A["chi"]
        arr = np.column_stack(list(cols.values()))
        np.savetxt(csv, arr, delimiter=",", header=",".join(cols), comments="",
                   fmt="%.4f")
        log(f"     wrote {csv}")
        summarise_replica(name, rep, R, log)

    with contextlib.redirect_stdout(io.StringIO()) as f:
        dupes = qc_independence(snaps, report) if len(snaps) > 1 else set()
        qc_timeseries(series, cfg["discard_ns"], report, dupes)
    log(f.getvalue())
    manifest(S, base, psf, per, report, log)
    with open(os.path.join(outdir, f"{name}_results.json"), "w") as fh:
        json.dump({"system": name, "version": VERSION,
                   "label": S["label"], "paralogue": S["paralogue"],
                   "criteria": {k: cfg[k] for k in ("rc", "min_res", "dwell_ns", "discard_ns")},
                   "replicas": results, "qc": report}, fh, indent=1, default=str)
    write_report(report, os.path.join(outdir, f"{name}_QC.md"), S["label"])
    with open(os.path.join(outdir, f"{name}_log.txt"), "w") as fh:
        fh.write("\n".join(lines))
    log(f"\nwrote {outdir}/{name}_results.json, {name}_QC.md, {name}_log.txt")


def summarise_replica(name, rep, R, log):
    log(f"     --- {name} r{rep}: {R['total_ns']:.1f} ns ---")
    for s in ("Na3", "Na2"):
        x = R[s]
        fr = x.get("first_release_sustained_ns")
        log(f"     {s}: bound {x['bound_ns']:7.1f} ns ({100 * x['bound_frac']:5.1f}%; "
            f"any-marker {100 * x['bound_frac_anymarker']:5.1f}%)  events raw "
            f"{x['events_raw']} sustained {x['events_sustained']}  longest "
            f"{x['longest_bound_ns']:.1f} ns  first release "
            f"{'none' if fr is None else f'{fr:.1f} ns'}  bulk-ion frames "
            f"{x['bulk_ion_frames']}  other-structural frames {x['other_structural_frames']}")
    log(f"     both sites, distinct ions: {100 * R['both_frac']:.1f}%")
    if "thr395" in R:
        t = R["thr395"]
        log(f"     Thr395 sectors all frames {t['sector_all']}  Na3-bound "
            f"{t['sector_Na3bound']}  OG1 in shell (bound) {t['og1_in_shell_frac_bound']}  "
            f"first-frame sector {t['first_frame_sector']}")


def manifest(S, base, psf, per, report, log, max_mb=500):
    log("\n" + "=" * 78 + "\n  QC-5  FILES TO DEPOSIT  [JCIM]\n" + "=" * 78)
    files = [psf, psf[:-4] + ".pdb", psf[:-4] + ".crd"]
    files += glob.glob(os.path.join(base, "toppar", "*"))
    files += glob.glob(os.path.join(base, "*.str"))
    for rep, d in per.items():
        files += d["cfg"]
    for rep in S["replicas"]:
        for dcd in expand(S["replicas"][rep]["dcd"], base)[-1:]:
            dd = os.path.dirname(dcd)
            for ext in ("coor", "vel", "xsc"):
                files += sorted(glob.glob(os.path.join(dd, f"*.{ext}")), key=natural_key)[-1:]
    rows = []
    for f in sorted(set(f for f in files if os.path.isfile(f))):
        mb = os.path.getsize(f) / 1e6
        h = hashlib.sha256(open(f, "rb").read()).hexdigest()[:16] if mb <= max_mb else "(large)"
        empty = "  <-- EMPTY FILE" if os.path.getsize(f) == 0 else ""
        log(f"  {os.path.relpath(f, base):55s} {mb:9.2f} MB sha256:{h}{empty}")
        rows.append((os.path.relpath(f, base), f"{mb:.2f} MB sha256:{h}{empty}"))
    report.append(("Deposition manifest", rows))


# ===========================================================================
#  REPORT: all systems
# ===========================================================================
def fmt(x, nd=1):
    return "--" if x is None else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))


def make_report(cfg, outdir):
    res = {}
    for name in cfg["systems"]:
        p = os.path.join(outdir, f"{name}_results.json")
        if os.path.exists(p):
            res[name] = json.load(open(p))
        else:
            print(f"  missing {p} -- run --system {name} first")
    if not res:
        sys.exit("nothing to report")
    stale = [n for n, d in res.items()
             if not any(rr.get("itinerary") for rr in d["replicas"].values())]
    if stale:
        print("\n  !! these results predate ion-path tracking: " + ", ".join(stale))
        print("     the summary tables below are still valid, but the itinerary/z/distance figures")
        print("     and the QC and system-composition tables need the CURRENT script. Re-run:")
        print("        for s in apo complex dapa1 dapa2; do \\")
        print("          python paper1_analysis.py --config paper1_systems.json --system $s --out "
              + outdir + "; done")
        print("     then --report again.\n")
    L = ["# Paper 1 -- sodium-site statistics, all systems\n",
         f"Criteria: rc = {cfg['rc']} A; bound = marker oxygens from >= {cfg['min_res']} "
         f"distinct residues within rc (sensitivity column: >= 1); sustained = >= "
         f"{cfg['dwell_ns']} ns. Na2 markers: 5 ligands (Ser392 OG included; "
         f"hSGLT1 Ser393 backbone O, hSGLT2 Ser393 sidechain OG). All sodium "
         "ions in the box are tested.\n"]
    for site in ("Na3", "Na2"):
        L.append(f"\n## {site}\n")
        L.append("| system | rep | length (ns) | bound (ns) | bound % | any-marker % | "
                 "events raw / sustained | longest (ns) | first release, sustained (ns) | "
                 "bound at end | original ion final distance to site (A) | bulk-ion frames | "
                 "other structural ion frames |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for name, d in res.items():
            for rep, R in sorted(d["replicas"].items()):
                x = R[site]
                L.append(f"| {d['label']} | {rep} | {R['total_ns']:.0f} | {x['bound_ns']:.1f} | "
                         f"{100 * x['bound_frac']:.1f} | {100 * x['bound_frac_anymarker']:.1f} | "
                         f"{x['events_raw']} / {x['events_sustained']} | "
                         f"{x['longest_bound_ns']:.1f} | "
                         f"{fmt(x.get('first_release_sustained_ns'))} | "
                         f"{'yes' if x['bound_at_end'] else 'no'} | "
                         f"{fmt(x.get('original_final_dist_site_A'))} | {x['bulk_ion_frames']} | "
                         f"{x['other_structural_frames']} |")
    L.append("\n## Both sites occupied by distinct ions\n")
    L.append("| system | rep 1 | rep 2 | rep 3 |\n|---|---|---|---|")
    for name, d in res.items():
        v = [f"{100 * d['replicas'][r]['both_frac']:.1f}%" for r in sorted(d["replicas"])]
        L.append(f"| {d['label']} | " + " | ".join(v) + " |")
    L.append("\n## Thr395 (hSGLT1 systems): chi1 sector fractions, all frames and "
             "Na3-bound frames; OG1 within rc of the Na3 occupant\n")
    L.append("| system | rep | first frame | all: p / t / m | Na3-bound: p / t / m | "
             "OG1 in shell (bound) | OG1 median (A) |\n|---|---|---|---|---|---|---|")
    for name, d in res.items():
        for rep, R in sorted(d["replicas"].items()):
            t = R.get("thr395")
            if not t:
                continue
            a = t["sector_all"]
            b = t["sector_Na3bound"]
            L.append(f"| {d['label']} | {rep} | {t['first_frame_sector']} | "
                     f"{a['p']:.2f} / {a['t']:.2f} / {a['m']:.2f} | "
                     + (f"{b['p']:.2f} / {b['t']:.2f} / {b['m']:.2f}" if b else "--")
                     + f" | {fmt(t['og1_in_shell_frac_bound'], 2)} | "
                     f"{fmt(t['og1_median_bound_A'], 2)} |")
    total = sum(R["total_ns"] for d in res.values() for R in d["replicas"].values())
    L.append(f"\nCumulative production analysed: {total / 1000:.2f} us "
             f"({sum(len(d['replicas']) for d in res.values())} replicas).\n")
    out = os.path.join(outdir, "paper1_sodium_summary.md")
    open(out, "w").write("\n".join(L))
    print("\n".join(L))
    print(f"\nwrote {out}")
    make_figures(cfg, res, outdir)


# ---- figure style: colours validated with the dataviz validate_palette.js
# (light surface; CVD separation, normal-vision floor, lightness, chroma, contrast)
C_NA3 = "#0072B2"     # Okabe-Ito blue       : Na3 site / ion built at Na3
C_NA2 = "#D55E00"     # Okabe-Ito vermillion : Na2 site / ion built at Na2
C_PROT = "#BDBDBD"    # neutral: protein-bound elsewhere (not a categorical hue)
C_BULK = "#404040"    # neutral: bulk solvent
C_REP = ["#4a3aa7", "#c2427a", "#008300"]   # replicas 1-3 (all six checks pass)
INK, INK2 = "#1a1a1a", "#555555"
STATE_COL = {"Na3": C_NA3, "Na2": C_NA2, "protein": C_PROT, "bulk": C_BULK}


def _style(plt):
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7,
                         "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                         "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.6,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "savefig.facecolor": "white",
                         "font.family": "DejaVu Sans", "mathtext.default": "regular"})


def _site_names(par):
    return {"Na3": "Na3", "Na2": "Na2"} if par.startswith("hSGLT1") else {"Na3": "Na3-eq.", "Na2": "Na2"}


def _ions_by_build(R):
    """[(atom-index str, label, built site)] ordered Na3-built, Na2-built, others."""
    lab = R.get("struct_labels", {})
    pl = R.get("placement", {}) or {}
    orig = {v: k for k, v in (R.get("original") or {}).items() if v not in (None, "None")}
    out = []
    for idx, name in lab.items():
        site = pl.get(name, {}).get("placed_at")
        if site is None:                       # no step5_input.pdb: fall back to t = 0
            site = orig.get(int(idx), "no site")
        out.append((idx, name, site))
    order = {"Na3": 0, "Na2": 1}
    return sorted(out, key=lambda x: (order.get(x[2], 2), x[1]))


def _any_offsite(res, names):
    """True if any structural ion was built away from both sites (rendered grey)."""
    for n in names:
        for r in res[n]["replicas"].values():
            for _, _, site in _ions_by_build(r):
                if site not in ("Na3", "Na2"):
                    return True
    return False


def _load(outdir, name, rep):
    return np.genfromtxt(os.path.join(outdir, f"{name}_r{rep}_timeseries.csv"),
                         delimiter=",", names=True)


def _cols_present(outdir, res, names):
    """Column names available in the first readable per-replica CSV, or empty set."""
    for name in names:
        for rep in sorted(res[name]["replicas"]):
            p = os.path.join(outdir, f"{name}_r{rep}_timeseries.csv")
            if os.path.exists(p):
                try:
                    return set(np.genfromtxt(p, delimiter=",", names=True, max_rows=1).dtype.names)
                except Exception:
                    pass
    return set()


def make_figures(cfg, res, outdir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
        from matplotlib.lines import Line2D
    except ImportError:
        print("matplotlib not available -- figures skipped (tables are complete)")
        return
    _style(plt)
    main = [n for n in cfg.get("main_systems", list(res)) if n in res]
    sets = [("main", main)]
    if set(res) - set(main):
        sets.append(("all", list(res)))
    def guard(fn, *a):
        try:
            fn(*a)
        except Exception as e:
            print(f"  figure {fn.__name__} skipped ({type(e).__name__}: {e})")
    cols = _cols_present(outdir, res, [n for _, n in [(0, k) for k in res]])
    have_z = any(c.endswith("_z_midplane") for c in cols)
    have_d = any(c.startswith("ion") and "_d_Na" in c for c in cols)
    if not have_z:
        print("  z figures skipped: no ion z-position columns in these CSVs "
              "(re-run --system with the current script)")
    if not have_d:
        print("  distance figures skipped: no ion-distance columns in these CSVs "
              "(re-run --system with the current script)")
    for tag, names in sets:
        guard(_fig_itinerary, plt, Patch, cfg, res, outdir, names, tag)
        if have_z:
            guard(_fig_z, plt, Line2D, cfg, res, outdir, names, tag)
        if have_d:
            guard(_fig_dist, plt, Line2D, cfg, res, outdir, names, tag)
    h1 = [n for n in main if res[n]["paralogue"] == "hSGLT1"]
    if h1:
        guard(_fig_thr, plt, Line2D, Patch, cfg, res, outdir, h1)


def _fig_itinerary(plt, Patch, cfg, res, outdir, names, tag):
    """State raster: one row per structural Na+ per replica, coloured by state."""
    rows_per = {n: sum(len(res[n]["replicas"][r].get("itinerary", {})) for r in res[n]["replicas"])
                for n in names}
    if sum(rows_per.values()) == 0:
        print(f"  itinerary figure ({tag}) skipped: no ion-path data in these results "
              "(re-run --system with the current script)")
        return
    fig, axes = plt.subplots(len(names), 1, figsize=(7.0, 0.9 + 0.32 * sum(rows_per.values())
                                                     + 0.35 * len(names)),
                             squeeze=False,
                             gridspec_kw={"height_ratios": [max(1, rows_per[n]) for n in names]})
    for k, name in enumerate(names):
        ax = axes[k, 0]
        d = res[name]
        sn = _site_names(d["paralogue"])
        yt, yl, y = [], [], 0
        tmax = 0.0
        for rep in sorted(d["replicas"]):
            R = d["replicas"][rep]
            tmax = max(tmax, R["total_ns"])
            for idx, ionname, site in _ions_by_build(R):
                it = R["itinerary"].get(ionname)
                if it is None:
                    continue
                for st, a, b in it["segments"]:
                    ax.broken_barh([(a, b - a)], (y + 0.12, 0.76), facecolors=STATE_COL[st],
                                   edgecolor="none")
                if it.get("exit_bulk_ns") is not None:
                    ax.plot(it["exit_bulk_ns"], y + 0.5, marker="|", ms=9, mew=1.2, color=INK)
                yt.append(y + 0.5)
                built = sn.get(site, site)
                yl.append(f"r{rep}  {ionname} (built at {built})")
                y += 1
            y += 0.4
        ax.set_yticks(yt)
        ax.set_yticklabels(yl)
        ax.set_ylim(y - 0.2, -0.2)
        ax.set_xlim(0, tmax)
        ax.set_title(d["label"], loc="left", fontweight="bold")
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("time (ns)")
    par_all = {res[n]["paralogue"] for n in names}
    h = [Patch(color=C_NA3, label="in Na3 site" + (" (Na3-eq. in hSGLT2)" if "hSGLT2" in par_all else "")),
         Patch(color=C_NA2, label="in Na2 site"),
         Patch(color=C_PROT, label="protein-bound, no site"),
         Patch(color=C_BULK, label=f"bulk (no protein heavy atom within {BULK:.0f} \u00c5)")]
    fig.legend(handles=h, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), fontsize=6.5,
               handlelength=1.2)
    fig.text(0.5, 0.005, f"Site = marker O from \u2265{cfg['min_res']} residues within "
             f"{cfg['rc']} \u00c5; excursions < {cfg['dwell_ns']} ns merged; "
             "tick = first entry into bulk.", ha="center", fontsize=6, color=INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.96))
    p = os.path.join(outdir, f"paper1_sodium_itinerary_{tag}.png")
    fig.savefig(p, dpi=300)
    fig.savefig(p[:-4] + ".pdf")
    plt.close(fig)
    print(f"wrote {p}")


def _grid(plt, res, names, h=1.55):
    nrep = max(len(res[n]["replicas"]) for n in names)
    fig, axes = plt.subplots(nrep, len(names), figsize=(2.45 * len(names) + 0.6, h * nrep + 0.8),
                             sharex="col", sharey="row", squeeze=False)
    return fig, axes, nrep


def _fig_z(plt, Line2D, cfg, res, outdir, names, tag):
    """Na+ position along the membrane normal; bilayer = median phosphate planes."""
    fig, axes, nrep = _grid(plt, res, names)
    lim = 0
    for j, name in enumerate(names):
        d = res[name]
        for i, rep in enumerate(sorted(d["replicas"])):
            ax = axes[i, j]
            R = d["replicas"][rep]
            D = _load(outdir, name, rep)
            t = D["t_ns"]
            sgn = 1.0
            if "asn248_z" in D.dtype.names and np.isfinite(D["asn248_z"]).any():
                sgn = float(np.sign(np.nanmedian(D["asn248_z"]))) or 1.0
            if "P_upper_z" in D.dtype.names:
                up = np.nanmedian(D["P_upper_z"])
                ax.axhspan(-up, up, color="#ececec", lw=0, zorder=0)
            for idx, ionname, site in _ions_by_build(R):
                col = f"ion{idx}_z_midplane"
                if col not in D.dtype.names:
                    continue
                c = {"Na3": C_NA3, "Na2": C_NA2}.get(site, INK2)
                ax.plot(t, sgn * D[col], lw=0.6, color=c, zorder=2)
                lim = max(lim, np.nanmax(np.abs(D[col])))
            ax.axhline(0, lw=0.4, color=INK2, ls=":", zorder=1)
            if i == 0:
                ax.set_title(d["label"], fontweight="bold")
            if j == 0:
                ax.set_ylabel(f"r{rep}\nz (\u00c5)")
            if i == nrep - 1:
                ax.set_xlabel("time (ns)")
            ax.set_xlim(0, t[-1])
    lim = lim if lim > 1 else 1.0
    for ax in axes.flat:
        ax.set_ylim(-lim * 1.05, lim * 1.05)
    h = [Line2D([], [], color=C_NA3, lw=1.5, label="Na$^+$ built at Na3"),
         Line2D([], [], color=C_NA2, lw=1.5, label="Na$^+$ built at Na2"),
         Line2D([], [], color="#ececec", lw=6, label="bilayer (median phosphate planes)")]
    if _any_offsite(res, names):
        h.insert(2, Line2D([], [], color=INK2, lw=1.5, label="Na$^+$ built away from a site"))
    fig.legend(handles=h, loc="upper center", ncol=len(h), bbox_to_anchor=(0.5, 1.0))
    ok = all(res[n]["replicas"][r].get("orientation_consistent") for n in names
             for r in res[n]["replicas"] if res[n]["paralogue"] == "hSGLT1")
    txt = ("positive = extracellular (side of the N-glycosylated Asn248\nand of the N-terminus; "
           "Turk et al. 1996)" if ok else
           "positive = side of Asn248 (extracellular side NOT confirmed\nby the N-terminus "
           "cross-check; see log)")
    fig.text(0.5, 0.005, "z relative to the bilayer midplane; " + txt + ".\nIon positions unwrapped "
             "in the protein frame (continuous; no periodic folds).",
             ha="center", fontsize=6, color=INK2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.94))
    p = os.path.join(outdir, f"paper1_sodium_z_{tag}.png")
    fig.savefig(p, dpi=300)
    fig.savefig(p[:-4] + ".pdf")
    plt.close(fig)
    print(f"wrote {p}")


def _fig_dist(plt, Line2D, cfg, res, outdir, names, tag):
    """Distance of each structural Na+ to BOTH site centroids (log axis, nothing clipped)."""
    fig, axes, nrep = _grid(plt, res, names, h=1.7)
    hi = 1.0
    for j, name in enumerate(names):
        d = res[name]
        for i, rep in enumerate(sorted(d["replicas"])):
            ax = axes[i, j]
            R = d["replicas"][rep]
            D = _load(outdir, name, rep)
            t = D["t_ns"]
            for idx, ionname, site in _ions_by_build(R):
                c = {"Na3": C_NA3, "Na2": C_NA2}.get(site, INK2)
                for s, ls in (("Na3", "-"), ("Na2", (0, (1.2, 1.2)))):
                    col = f"ion{idx}_d_{s}"
                    if col in D.dtype.names:
                        y = np.maximum(D[col], 0.5)
                        ax.plot(t, y, lw=0.8, color=c, ls=ls)
                        hi = max(hi, np.nanmax(y))
            ax.axhline(cfg["rc"], lw=0.5, color=INK2, ls="--")
            ax.set_yscale("log")
            if i == 0:
                ax.set_title(d["label"], fontweight="bold")
            if j == 0:
                ax.set_ylabel(f"r{rep}\ndistance (\u00c5)")
            if i == nrep - 1:
                ax.set_xlabel("time (ns)")
            ax.set_xlim(0, t[-1])
    for ax in axes.flat:
        ax.set_ylim(0.5, hi * 1.3)
    h = [Line2D([], [], color=C_NA3, lw=1.5, label="Na$^+$ built at Na3"),
         Line2D([], [], color=C_NA2, lw=1.5, label="Na$^+$ built at Na2"),
         Line2D([], [], color=INK, lw=1, ls="-", label="to Na3-site centroid"),
         Line2D([], [], color=INK, lw=1, ls=(0, (1.2, 1.2)), label="to Na2-site centroid"),
         Line2D([], [], color=INK2, lw=0.8, ls="--", label=f"{cfg['rc']} \u00c5")]
    if _any_offsite(res, names):
        h.insert(2, Line2D([], [], color=INK2, lw=1.5, ls="-", label="ion built away from a site"))
    fig.legend(handles=h, loc="upper center", ncol=len(h), bbox_to_anchor=(0.5, 1.0))
    fig.text(0.5, 0.005, "Site centroid = mean position of the marker oxygens;\nminimum-image "
             "distances; log scale, no clipping.", ha="center", fontsize=6, color=INK2)
    fig.tight_layout(rect=(0, 0.035, 1, 0.92))
    p = os.path.join(outdir, f"paper1_sodium_distance_{tag}.png")
    fig.savefig(p, dpi=300)
    fig.savefig(p[:-4] + ".pdf")
    plt.close(fig)
    print(f"wrote {p}")


def _fig_thr(plt, Line2D, Patch, cfg, res, outdir, names):
    """Thr395: chi1 (top) and OG1-Na3 occupant distance (bottom), separate axes."""
    nrep = max(len(res[n]["replicas"]) for n in names)
    fig = plt.figure(figsize=(2.45 * len(names) + 0.6, 2.3 * nrep + 0.8))
    outer = fig.add_gridspec(nrep, len(names), hspace=0.45, wspace=0.15)
    shade = {"p": "#f4f4f4", "t": "#e4e4e4", "m": "#f4f4f4"}
    for j, name in enumerate(names):
        d = res[name]
        for i, rep in enumerate(sorted(d["replicas"])):
            g = outer[i, j].subgridspec(2, 1, height_ratios=[1.3, 1], hspace=0.08)
            a1 = fig.add_subplot(g[0])
            a2 = fig.add_subplot(g[1], sharex=a1)
            D = _load(outdir, name, rep)
            t = D["t_ns"]
            chi = np.mod(D["thr395_chi1"], 360.0)   # p [0,120) t [120,240) m [240,360)
            for y0, y1, lb in ((0, 120, "p"), (120, 240, "t"), (240, 360, "m")):
                a1.axhspan(y0, y1, color=shade[lb], lw=0, zorder=0)
                if j == len(names) - 1:
                    a1.text(1.01, (y0 + y1) / 720, lb, transform=a1.transAxes, fontsize=6.5,
                            va="center", color=INK2)
            a1.plot(t, chi, ls="none", marker=".", ms=0.8, color=INK, rasterized=True)
            a1.set_ylim(0, 360)
            a1.set_yticks([0, 120, 240, 360])
            plt.setp(a1.get_xticklabels(), visible=False)
            og = D["thr395_og1_na3"]
            a2.plot(t, og, ls="none", marker=".", ms=0.8, color=C_NA3, rasterized=True)
            a2.axhline(cfg["rc"], lw=0.5, color=INK2, ls="--")
            a2.set_ylim(0, 8)
            a2.set_xlim(0, t[-1])
            if i == 0:
                a1.set_title(d["label"], fontweight="bold")
            if j == 0:
                a1.set_ylabel(f"r{rep}\n\u03c7$_1$ (\u00b0)")
                a2.set_ylabel("OG1-Na$^+$ (\u00c5)")
            else:
                plt.setp(a1.get_yticklabels(), visible=False)
                plt.setp(a2.get_yticklabels(), visible=False)
            if i == nrep - 1:
                a2.set_xlabel("time (ns)")
    h = [Line2D([], [], ls="none", marker="o", ms=3, color=INK, label="Thr395 \u03c7$_1$ (mod 360\u00b0)"),
         Line2D([], [], ls="none", marker="o", ms=3, color=C_NA3,
                label="Thr395 OG1 to the ion in Na3 (frames with Na3 occupied)"),
         Line2D([], [], color=INK2, lw=0.8, ls="--", label=f"{cfg['rc']} \u00c5")]
    fig.legend(handles=h, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0))
    fig.text(0.5, 0.005, "\u03c7$_1$ = N-CA-CB-OG1; sectors p [0,120), t [120,240), "
             "m [240,360) (Lovell et al. 2000).", ha="center", fontsize=6, color=INK2)
    p = os.path.join(outdir, "paper1_thr395.png")
    fig.subplots_adjust(top=1 - 0.75 / fig.get_figheight(), bottom=0.6 / fig.get_figheight(),
                        left=0.12, right=0.95)
    fig.savefig(p, dpi=300)
    fig.savefig(p[:-4] + ".pdf")
    plt.close(fig)
    print(f"wrote {p}")


# ===========================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=DEFAULT_CONFIG)
    ap.add_argument("--inventory", nargs="*", metavar="DIR",
                    help="list files; optional folder names if no config yet")
    ap.add_argument("--system")
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--out", default="paper1_results")
    ap.add_argument("--max-ns",dest="max_ns",type=float,default=None,help="one common analysed window for every system")
    ap.add_argument("--version", action="store_true", help="print the script version and exit")
    a = ap.parse_args()
    if a.version:
        print(VERSION)
        return
    if a.inventory is not None:
        inventory(a.config, a.inventory)
        return
    cfg = load_config(a.config)
    if a.max_ns:
        for _S in cfg["systems"].values(): _S["max_ns"]=a.max_ns
        print("[matched-window] max_ns =",a.max_ns,"ns for all systems")
    if a.system:
        if a.system not in cfg["systems"]:
            sys.exit(f"unknown system {a.system}; have {list(cfg['systems'])}")
        run_system(cfg, a.system, a.stride, a.out)
    if a.report:
        make_report(cfg, a.out)
    if not (a.system or a.report):
        ap.print_help()


if __name__ == "__main__":
    main()