# Analysis scripts

All windowed analyses read `paper1_systems_300.json` (systems, replicas, trajectory
paths, 300 ns window). Set `SGLT_MD_ROOT` to the trajectory root, then run
`run_all_300ns.sh`. It writes a log per stage and a `provenance.txt` with package
versions and the MD5 of every script.

| Script | Produces | Output in `data/derived/` |
|---|---|---|
| `paper1_analysis.py` | Na⁺ site occupancy, coordination numbers, convergence QC | `sodium_sites/` |
| `thr395_rotamer_full.py` | Thr395 χ₁ sector populations, Oγ1–Na3 distances | `thr395_rotamer/` |
| `na3_cn_all_states.py` | Na3 coordination number across all states | `sodium_sites/na3_cn_all_states.npy` |
| `site_hydration.py` | Na2 / Na3 site hydration time series | `hydration/` |
| `interface_analysis.py` | TM13–MAP17 contact map | `interface/` |
| `bsa_interface.py` | buried surface area, cryo-EM vs trajectories | – |
| `crossstate_analysis.py`, `crossstate_figures.py` | gate distances, EL5c salt bridge, Cα RMSD to cryo-EM endpoints | `crossstate/` |
| `pca_analysis.py` | TM-core conformational landscape | `pca/` |
| `rmsd_tmcore.py` | TM-core Cα RMSD and drift (Methods) | – |
| `pore_analysis.py` | pore radius profiles | `pore/` |
| `water_permeation.py` | water permeation events and profiles | `water/` |
| `extract_fig_data.py` | per-frame ion cache for the figures | `fig3_cache/` |
| `plot_ion_ztrace.py`, `plot_site_occupancy.py` | ion trajectory and occupancy figures | (figures) |
| `na3_fate.py`, `na3_na2_itinerary.py`, `relocation_fulllength.py` | full-length Na3 fate and relocation | – |

`bsa_interface.py`, `rmsd_tmcore.py` and `relocation_fulllength.py` are run on
their own, not by the driver.
