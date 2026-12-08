#!/usr/bin/env bash
# =============================================================================
# run_all_300ns.sh - re-run every windowed Paper 1 analysis on a 300 ns window
#
# Kaijage & Kraszewski, "MAP17 completes the Na3 coordination shell and enables
# dual sodium loading in human SGLT1". Code: https://doi.org/10.5281/zenodo.24637458
#
# What it does
#   Runs the windowed analyses in dependency order with ONE analysis window for
#   every system and replica (default 300 ns = 3000 frames at 0.1 ns/frame).
#   The window reaches each script through two routes that agree:
#     * paper1_systems_300.json  (max_ns = 300 for every system), and
#     * MATCH_NS=300             (read by scripts that do not use max_ns).
#   Each stage writes into its own folder under $OUT and its own log. A failed
#   stage is recorded and the next stage still runs; the summary at the end
#   lists what passed and failed. Nothing in the original 200 ns results is
#   touched.
#
# Not re-run (do not depend on the analysis window)
#   check_builds.py, confirm_topology.py   built structures and topology only
#   check_ion_history.py                   equilibration / first production frames
#   relocation_fulllength.py               full trajectory by design (max_ns=None)
#
# Usage
#   export SGLT_MD_ROOT=/path/to/trajectories  REQUIRED: where the trajectories live
#   bash run_all_300ns.sh --list               show the stages
#   bash run_all_300ns.sh                      run every stage
#   bash run_all_300ns.sh core pore water      run selected stages only
#   WINDOW_NS=200 bash run_all_300ns.sh core   200 ns robustness re-run
#   sbatch --time=48:00:00 --wrap="bash run_all_300ns.sh"
#
# Set REF_OUTWARD / REF_OCCLUDED / REF_INWARD below (or export them) to the
# cryo-EM reference structures used by the crossstate and pca stages.
# =============================================================================
set -uo pipefail

CODE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PY:-python}"
WINDOW_NS="${WINDOW_NS:-300}"
OUT="${OUT:-$PWD/results_${WINDOW_NS}ns}"
CONFIG="${CONFIG:-}"        # default: paper1_systems_<W>.json, else generated below
export SGLT_MD_ROOT="${SGLT_MD_ROOT:-/path/to/trajectories}"   # trajectory root (set before running)
ROOT_DIR="$SGLT_MD_ROOT"

# cryo-EM anchors (as used for Fig. PCA and the cross-state RMSD); edit if needed
REF_OUTWARD="${REF_OUTWARD:-$ROOT_DIR/SGLT17R/step5_input.pdb}"
REF_OCCLUDED="${REF_OCCLUDED:-$ROOT_DIR/7YNI/step5_input.pdb}"
REF_INWARD="${REF_INWARD:-$ROOT_DIR/7SLA/step5_input.pdb}"

ALL_SYSTEMS="apo complex dapa1 dapa2 t395a occluded inward"   # core pipeline
HSGLT1="apo complex dapa1 t395a occluded inward"               # hSGLT1 numbering
THR395_SYSTEMS="apo complex dapa1 occluded inward"          # T395A has no Thr395; dapa2 is hSGLT2
PAPER_FIG="apo complex dapa1 t395a"                           # systems in the published ion figures
SITEHYD_SYSTEMS="${SITEHYD_SYSTEMS:-$HSGLT1}"

STAGES="core thr395 na3cn sitehyd iface crossstate pca pore water figdata ionfate"

describe() {
  cat <<EOF
  core        paper1_analysis.py, every system, then --report  (Tables 1-5, site occupancy)
  thr395      thr395_rotamer_full.py  ($THR395_SYSTEMS)  (Thr395 chi1)
  na3cn       na3_cn_all_states.py                              (Na3 coordination, all states)
  sitehyd     site_hydration.py  ($SITEHYD_SYSTEMS)              (site water counts)
  iface       interface_analysis.py                             (TM13-MAP17 interface)
  crossstate  crossstate_analysis.py + crossstate_figures.py    (RMSD to anchors, gates, RMSF)
  pca         pca_analysis.py --tmcore                          (PCA, rock angle)
  pore        pore_analysis.py --stride 10                      (pore radius, hydration; Fig 4)
  water       water_permeation.py --window-ns $WINDOW_NS        (permeation; stride 1 required)
  figdata     extract_fig_data.py, plot_ion_ztrace.py, plot_site_occupancy.py
  ionfate     na3_fate.py, na3_na2_itinerary.py
              (full length; first bin and dashed line = the window)
EOF
}

if [[ "${1:-}" == "--list" || "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  describe; exit 0
fi
SELECTED="${*:-$STAGES}"
for s in $SELECTED; do
  [[ " $STAGES " == *" $s "* ]] || { echo "unknown stage: $s (use --list)"; exit 2; }
done

export MATCH_NS="$WINDOW_NS"
export PYTHONPATH="$CODE${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg
mkdir -p "$OUT/logs"
if [[ -z "$CONFIG" ]]; then
  # the shipped 300 ns config with root = $SGLT_MD_ROOT and max_ns = the requested window
  CONFIG="$OUT/logs/paper1_systems_${WINDOW_NS}.json"
  $PY -c 'import json,sys; c=json.load(open(sys.argv[1])); c["root"]=sys.argv[4]
for s in c["systems"].values(): s["max_ns"]=float(sys.argv[3])
json.dump(c,open(sys.argv[2],"w"),indent=2)' "$CODE/paper1_systems_300.json" "$CONFIG" "$WINDOW_NS" "$SGLT_MD_ROOT" || exit 1
fi
SUMMARY="$OUT/logs/summary.tsv"
: > "$SUMMARY"

# ---------------------------------------------------------------- provenance
{
  echo "date         $(date -Is)"
  echo "host         $(hostname)"
  echo "window_ns    $WINDOW_NS"
  echo "config       $CONFIG"
  echo "stages       $SELECTED"
  echo "python       $($PY -c 'import sys; print(sys.version.split()[0])')"
  echo "MDAnalysis   $($PY -c 'import MDAnalysis as m; print(m.__version__)' 2>/dev/null)"
  echo "numpy        $($PY -c 'import numpy as n; print(n.__version__)' 2>/dev/null)"
  echo "matplotlib   $($PY -c 'import matplotlib as m; print(m.__version__)' 2>/dev/null)"
  echo "paper1_analysis $($PY "$CODE/paper1_analysis.py" --version 2>/dev/null)"
  echo "--- md5 of code and config"
  (cd "$CODE" && md5sum ./*.py ./*.json ./*.sh)
} > "$OUT/logs/provenance.txt"

# ---------------------------------------------------------------- preflight
fail_pre=0
$PY - "$CONFIG" "$WINDOW_NS" <<'EOF' || fail_pre=1
import json, sys
cfg, w = json.load(open(sys.argv[1])), float(sys.argv[2])
bad = {k: v.get("max_ns") for k, v in cfg["systems"].items() if float(v.get("max_ns") or 0) != w}
if bad:
    sys.exit(f"preflight: max_ns in config differs from WINDOW_NS={w:g}: {bad}")
print(f"preflight: config max_ns = {w:g} ns for all {len(cfg['systems'])} systems")
EOF
[[ -d "$CODE/fonts" ]] || echo "preflight: WARNING fonts/ missing; figures fall back to DejaVu Sans (wider than Arial)"
if [[ " $SELECTED " == *" crossstate "* || " $SELECTED " == *" pca "* ]]; then
  for r in "$REF_OUTWARD" "$REF_OCCLUDED" "$REF_INWARD"; do
    [[ -f "$r" ]] || { echo "preflight: reference not found: $r (set REF_* )"; fail_pre=1; }
  done
fi
(( fail_pre )) && { echo "preflight failed; nothing was run"; exit 1; }
# the na3_* scripts find their DCDs by search, not from the config; record the
# segment order they will read so it can be checked against the run order
if [[ " $SELECTED " == *" na3"* || " $SELECTED " == *" ionfate "* ]]; then
  $PY "$CODE/na3_cn_all_states.py" --list > "$OUT/logs/na3_inventory.txt" 2>&1 \
    && echo "preflight: na3 trajectory inventory (segment order) -> $OUT/logs/na3_inventory.txt"
fi

# ---------------------------------------------------------------- runner
run() {   # run <stage> <label> <workdir> <command...>
  local stage="$1" label="$2" wd="$3"; shift 3
  local log="$OUT/logs/${stage}__${label}.log" t0=$SECONDS rc
  mkdir -p "$wd"
  echo "[$(date +%H:%M:%S)] $stage/$label  ->  $log"
  ( cd "$wd" && echo "# cwd: $wd" && echo "# cmd: $*" && echo "# MATCH_NS=$MATCH_NS" && "$@" ) > "$log" 2>&1
  rc=$?
  printf "%s\t%s\t%s\t%ss\n" "$stage" "$label" "$([[ $rc -eq 0 ]] && echo ok || echo "FAIL($rc)")" \
         "$((SECONDS - t0))" >> "$SUMMARY"
  # any replica shorter than the window is reported by the scripts; surface it
  grep -H -m3 -E "only .* ns available|EXCEEDS|SKIP|Traceback" "$log" || true
  return 0
}

want() { [[ " $SELECTED " == *" $1 "* ]]; }

if want core; then
  for s in $ALL_SYSTEMS; do
    run core "$s" "$OUT/core" $PY "$CODE/paper1_analysis.py" --config "$CONFIG" \
        --system "$s" --max-ns "$WINDOW_NS" --out "$OUT/core/paper1_results"
  done
  run core report "$OUT/core" $PY "$CODE/paper1_analysis.py" --config "$CONFIG" \
      --report --max-ns "$WINDOW_NS" --out "$OUT/core/paper1_results"
fi

want thr395 && run thr395 all "$OUT/thr395" $PY "$CODE/thr395_rotamer_full.py" \
    --config "$CONFIG" --systems $THR395_SYSTEMS --out "$OUT/thr395/thr395_rotamer" --matched-ns "$WINDOW_NS"

want na3cn  && run na3cn all  "$OUT/na3cn"  $PY "$CODE/na3_cn_all_states.py"

if want sitehyd; then
  for s in $SITEHYD_SYSTEMS; do
    run sitehyd "$s" "$OUT/sitehyd" $PY "$CODE/site_hydration.py" --config "$CONFIG" \
        --system "$s" --out "$OUT/sitehyd/site_hydration"
  done
fi

want iface && run iface all "$OUT/iface" $PY "$CODE/interface_analysis.py" \
    --config "$CONFIG" --out "$OUT/iface/iface_results"

if want crossstate; then
  for s in $HSGLT1; do
    run crossstate "$s" "$OUT/crossstate" $PY "$CODE/crossstate_analysis.py" --config "$CONFIG" \
        --system "$s" --refs outward="$REF_OUTWARD" occluded="$REF_OCCLUDED" inward="$REF_INWARD" \
        --out "$OUT/crossstate/crossstate_results"
  done
  run crossstate figures "$OUT/crossstate" $PY "$CODE/crossstate_figures.py" \
      --results "$OUT/crossstate/crossstate_results" --systems $HSGLT1
fi

want pca && run pca tmcore "$OUT/pca" $PY "$CODE/pca_analysis.py" --config "$CONFIG" \
    --systems $HSGLT1 --tmcore --nper 400 \
    --refs outward="$REF_OUTWARD" occluded="$REF_OCCLUDED" inward="$REF_INWARD" \
    --out "$OUT/pca/pca_results"

want pore && run pore all "$OUT/pore" $PY "$CODE/pore_analysis.py" --config "$CONFIG" \
    --systems $HSGLT1 --stride 10 --out "$OUT/pore/pore_results"

want water && run water all "$OUT/water" $PY "$CODE/water_permeation.py" --config "$CONFIG" \
    --window-ns "$WINDOW_NS" --out "$OUT/water/water_results"

if want figdata; then
  run figdata extract "$OUT/figdata" $PY "$CODE/extract_fig_data.py" --config "$CONFIG" \
      --system $HSGLT1 --stride 2 --cache "$OUT/figdata/fig_cache"
  # published figures (four outward systems) and the same figures for all six hSGLT1 systems
  run figdata ztrace "$OUT/figdata" $PY "$CODE/plot_ion_ztrace.py" --system $PAPER_FIG \
      --cache "$OUT/figdata/fig_cache" --window "$WINDOW_NS" --out "$OUT/figdata/fig_ion_ztrace"
  run figdata occupancy "$OUT/figdata" $PY "$CODE/plot_site_occupancy.py" --system $PAPER_FIG \
      --cache "$OUT/figdata/fig_cache" --window "$WINDOW_NS" --out "$OUT/figdata/fig_site_occupancy"
  run figdata ztrace_all "$OUT/figdata" $PY "$CODE/plot_ion_ztrace.py" --system $HSGLT1 \
      --cache "$OUT/figdata/fig_cache" --window "$WINDOW_NS" --out "$OUT/figdata/fig_ion_ztrace_all"
  run figdata occupancy_all "$OUT/figdata" $PY "$CODE/plot_site_occupancy.py" --system $HSGLT1 \
      --cache "$OUT/figdata/fig_cache" --window "$WINDOW_NS" --out "$OUT/figdata/fig_site_occupancy_all"
fi

if want ionfate; then
  run ionfate na3_fate      "$OUT/ionfate" $PY "$CODE/na3_fate.py" --all
  run ionfate itinerary     "$OUT/ionfate" $PY "$CODE/na3_na2_itinerary.py"
fi

echo
echo "================ summary  (window $WINDOW_NS ns, results in $OUT)"
column -t -s $'\t' "$SUMMARY" 2>/dev/null || cat "$SUMMARY"
grep -q FAIL "$SUMMARY" && exit 1 || exit 0
