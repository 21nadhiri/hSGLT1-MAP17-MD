#!/usr/bin/env python3
"""
relocation_fulllength.py  -- full-length Na3 release / Na3->Na2 arrival times,
using paper1_analysis.py's OWN functions, uncapped.

WHY THIS EXISTS
  The Oct-19 run used max_ns = 200 (matched window) for every system, so its
  release times are within-window. Section 2.5 reports FULL-LENGTH relocation
  (apo 54/101/321, complex 421/770, T395A 156/254). This wrapper reproduces
  those numbers on the complete trajectories, under the manuscript's exact
  definitions, WITHOUT modifying the verified paper1_analysis.py and WITHOUT
  touching the 200 ns results used for Tables 1-5 (it writes to its own --out).

WHAT IT DOES (no re-implementation)
  For each replica it calls, from paper1_analysis.py:
    - analyse_replica()  (the exact per-frame engine: occupancy, itinerary, PBC
      unwrap, seam/duplicate-frame checks)
    - the SAME 'original ion' rule as the pipeline (most common structural ion
      in the first 1 ns)
    - site_stats()  -> first_release_sustained_ns for Na3
    - itinerary()   -> segments + first Na2 arrival + bulk exit side
  The only change from the pipeline is max_ns = None (full trajectory).

USAGE (on WCSS, mdanalysis env; keep paper1_analysis.py + paper1_systems.json
       in the same folder as this script)
    python relocation_fulllength.py                      # apo, complex, t395a
    python relocation_fulllength.py --system complex
    python relocation_fulllength.py --stride 1           # exact (slow); default 2
    python relocation_fulllength.py --out results_full

SPEED
  This calls the FULL per-frame engine (analyse_replica), which computes much
  more than relocation needs (interface matrix, electrostatics, CN, RMSD). The
  only safe speed lever that does NOT touch the verified code or the definitions
  is the SAMPLE STRIDE:
     --stride 10  (1.0 ns)  1 us -> 1000 frames  ~half the 200 ns-run cost; quick preview
     --stride  5  (0.5 ns)  1 us -> 2000 frames  == the Oct-19 200 ns-run cost   [DEFAULT]
     --stride  2  (0.2 ns)  1 us -> 5000 frames  tighter merge, slower
     --stride  1  (0.1 ns)  1 us -> 10000 frames the pipeline's native sampling; slowest
  Relocation times are reported to the nearest ns and are insensitive to the
  stride; the 1 ns dwell/merge scales with the sample spacing exactly as in the
  pipeline (dwell = round(1.0 / (0.1*stride)) frames). Stride does NOT change
  the per-frame occupancy definition or break the seam/duplicate-frame checks
  (dedup happens before striding). stride 5 reliably answers the 2/3-vs-3/3
  question; re-confirm the final numbers once at --stride 1 or 2 if you want the
  native-sampling values for the manuscript.
"""

import os
import sys
import json
import argparse
from collections import Counter, OrderedDict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_analysis as P   # the verified, unmodified pipeline

import MDAnalysis as mda


def original_ions(A):
    """The pipeline's exact rule (paper1_analysis lines 1266-1270):
    the most common STRUCTURAL ion occupying each site in the first 1 ns."""
    orig = {}
    for s in A["occ"]:
        first = A["occ"][s][: max(1, int(round(1.0 / A["step_ns"])))]
        cand = [x for x in first if x in A["struct"]]
        orig[s] = int(Counter(cand).most_common(1)[0][0]) if cand else None
    return orig


def first_na2_arrival(itin):
    """From the Na3-built ion's itinerary, the start of its first sustained
    'Na2' segment = 'first arrival at the Na2 site' (the Section 2.5 quantity)."""
    for state, a, b in itin["segments"]:
        if state == "Na2":
            return float(a)
    return None


def run_system(cfg, name, stride, outdir, log):
    S = cfg["systems"][name]
    S["_first_rep"] = sorted(S["replicas"])[0]
    S["max_ns"] = None                       # <-- the ONLY change: full length
    base = P.sysdir(cfg, name)
    psf = os.path.join(base, S["psf"])
    if not os.path.exists(psf):
        print(f"  ABORT {name}: {psf} not found")
        return None

    rows = []
    for rep in sorted(S["replicas"]):
        dcds = P.expand(S["replicas"][rep]["dcd"], base)
        if not dcds:
            print(f"  ABORT {name} r{rep}: no DCD matches {S['replicas'][rep]['dcd']}")
            continue
        import time
        t0 = time.perf_counter()
        print(f"  [{name} r{rep}] {len(dcds)} chunk(s), reading full length "
              f"@ stride {stride} ({0.1*stride:.1f} ns) ...", flush=True)
        u = mda.Universe(psf, dcds)
        A = P.analyse_replica(u, S, cfg, rep, stride, log)
        orig = original_ions(A)
        na3 = P.site_stats(A, "Na3", cfg["dwell_ns"], orig["Na3"])
        ion = orig["Na3"]
        itin = P.itinerary(A, ion, cfg["dwell_ns"]) if ion is not None else None
        rel = na3.get("first_release_sustained_ns")
        arr = first_na2_arrival(itin) if itin else None
        rows.append(OrderedDict(
            system=name, rep=rep, total_ns=round(A["total_ns"], 1),
            na3_original_ion=A["struct_labels"].get(ion),
            na3_first_release_ns=rel,
            na3_to_na2_first_arrival_ns=arr,
            na3_bound_at_end=na3.get("bound_at_end"),
            exit_bulk_ns=(itin["exit_bulk_ns"] if itin else None),
            exit_side=(itin["exit_side"] if itin else None),
            final_state=(itin["final_state"] if itin else None),
            segments=(itin["segments"] if itin else None)))
        print(f"      done in {time.perf_counter()-t0:.0f} s  |  "
              f"Na3 first release = {rel}  Na2 first arrival = {arr}  "
              f"exit = {rows[-1]['exit_bulk_ns']} ({rows[-1]['exit_side']})",
              flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=P.DEFAULT_CONFIG)
    ap.add_argument("--system", nargs="*",
                    default=["apo", "complex", "t395a"],
                    help="systems with full-length relocation (default: the Section 2.5 three)")
    ap.add_argument("--stride", type=int, default=5)
    ap.add_argument("--out", default="results_full")
    a = ap.parse_args()
    os.environ.pop("MATCH_NS", None)          # make sure no env cap is active
    cfg = P.load_config(a.config)
    os.makedirs(a.out, exist_ok=True)

    def log(s=""):   # analyse_replica needs a log callable; keep its chatter quiet
        pass

    print("=" * 78)
    print("FULL-LENGTH Na3 release / Na3->Na2 arrival  (paper1_analysis functions, "
          "max_ns=None)")
    print(f"published Section 2.5: apo 54/101/321, complex 421/770 (+1 none), "
          f"T395A 156/254 (2/3)")
    print("=" * 78)
    allrows = []
    for name in a.system:
        if name not in cfg["systems"]:
            print(f"  skip unknown system {name}")
            continue
        print(f"\n--- {name} ---")
        rows = run_system(cfg, name, a.stride, a.out, log)
        if rows:
            allrows += rows

    print("\n" + "=" * 78)
    print("SUMMARY  (ns; '--' = original ion still the Na3 occupant throughout)")
    print("=" * 78)
    print(f"{'system':<10}{'rep':>4}{'total':>7}{'Na3 release':>13}"
          f"{'Na2 arrival':>13}{'exit(side)':>22}{'end':>8}")
    for r in allrows:
        rel = f"{r['na3_first_release_ns']:.0f}" if r['na3_first_release_ns'] is not None else "--"
        arr = f"{r['na3_to_na2_first_arrival_ns']:.0f}" if r['na3_to_na2_first_arrival_ns'] is not None else "--"
        ex = (f"{r['exit_bulk_ns']:.0f} ({r['exit_side']})"
              if r['exit_bulk_ns'] is not None else "no bulk exit")
        print(f"{r['system']:<10}{r['rep']:>4}{r['total_ns']:>7.0f}{rel:>13}"
              f"{arr:>13}{ex:>22}{str(r['na3_bound_at_end']):>8}")

    with open(os.path.join(a.out, "relocation_fulllength.json"), "w") as fh:
        json.dump(allrows, fh, indent=1, default=str)
    print(f"\nwrote {os.path.join(a.out, 'relocation_fulllength.json')}")
    print("These use paper1_analysis.py's own site_stats()/itinerary(); the "
          "200 ns tables in results_oct19/ are untouched.")


if __name__ == "__main__":
    main()