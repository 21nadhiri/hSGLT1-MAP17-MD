# MAP17 and sodium loading in human SGLT1: molecular dynamics

[![Checks](../../actions/workflows/checks.yml/badge.svg)](../../actions/workflows/checks.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24637458.svg)](https://doi.org/10.5281/zenodo.24637458)
[![Code licence: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data licence: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)

Analysis code, simulation configuration and derived data for

> Kaijage, N. and Kraszewski, S. *MAP17 completes the Na3 coordination shell and
> enables dual sodium loading in human SGLT1.* (submitted)

Part of the PhD project of Nadhiri Kaijage, Department of Biomedical Engineering,
Faculty of Fundamental Problems of Technology, Wrocław University of Science and
Technology, Poland.

The archived, citable version of this work, including the full system build
files, is on Zenodo: **<https://doi.org/10.5281/zenodo.24637458>**.

---

## Repository layout

```
.
├── analysis/                 analysis scripts and the pipeline driver
│   ├── paper1_systems_300.json   systems, replicas, trajectory paths, 300 ns window
│   ├── run_all_300ns.sh          runs every analysis stage in order
│   └── *.py                      one script per analysis (see analysis/README.md)
├── data/derived/             numerical results behind every figure and table
├── simulation/
│   ├── namd/<system>/        NAMD equilibration and production configs, per replica
│   └── ligand_parameters/    CGenFF parameters for dapagliflozin (dap, le6)
├── environment.yml           Python environment for the analysis
└── CITATION.cff
```

Some files are kept only on Zenodo because of their size. They are the solvated
PSF/PDB/CRD files and positional-restraint references (about 600 MB), the CHARMM36
`toppar` set, and the NAMD `.xst` cell trajectories. Download `inputs_structures.zip`,
`forcefield.zip` and `inputs_namd.zip` from the DOI above to re-run the simulations.

## The seven systems

Each system was run in three independent replicas.

| Name | Built from | Description | Production per replica |
|---|---|---|---|
| `apo` | 7WMV, MAP17 removed | outward-open hSGLT1 alone | 1000 ns |
| `complex` | 7WMV | outward-open hSGLT1 with MAP17 | 1000 ns |
| `dapa1` | 7WMV, ligand docked | dapagliflozin in the hSGLT1 orthosteric site | 500 ns |
| `dapa2` | 8HEZ | dapagliflozin-bound hSGLT2 with MAP17 | 500 ns |
| `occluded` | 7YNI | occluded, glucose-analogue-bound hSGLT1 | 300 ns |
| `inward` | 7SLA, nanobody removed, MAP17 grafted from 7WMV | inward-open hSGLT1 | 300 ns |
| `t395a` | 7WMV, Thr395Ala | the complex with the Thr395Ala substitution | 300 ns |

Every quantitative comparison uses a **300 ns window matched across all 21
replicas**, the longest interval available in all of them.

## Simulation protocol

Systems were built in CHARMM-GUI in a POPC bilayer with TIP3P water and 0.15 M NaCl.
They were run with NAMD 3.0.2, CHARMM36m (protein), CHARMM36 (lipids) and the
standard CHARMM36 ion parameters, including the NBFIX corrections for Na⁺ with
carboxylate, ester and phosphate oxygens. The timestep was 2 fs with
`rigidBonds all`, with PME electrostatics at 303.15 K, and frames were saved
every 100 ps.

The NAMD configs in `simulation/namd/` are the files that were actually submitted,
so their relative paths reflect the original layout on the cluster.

## Reproducing the analysis

```bash
conda env create -f environment.yml
conda activate sglt1-md

# figures from the deposited derived data (no trajectories needed)
cd analysis
python plot_ion_ztrace.py     --cache ../data/derived/fig3_cache --system apo complex dapa1 t395a
python plot_site_occupancy.py --cache ../data/derived/fig3_cache --system apo complex dapa1 t395a

# full pipeline from trajectories
export SGLT_MD_ROOT=/path/to/trajectories
bash run_all_300ns.sh --list      # show stages
bash run_all_300ns.sh             # run all stages; logs and provenance in results_300ns/
```

The production trajectories (several TB) are not public. They are available from
the corresponding author on reasonable request. Every number in the manuscript can
be recovered from `data/derived/` without them.

> **Segment identifiers differ between builds.** Residue selections written for one
> system can silently return nothing on another. The scripts search across all
> protein segments, and code built on top of them should do the same.

## Citation

If you use this code or data, please cite the manuscript and the Zenodo deposit
(see [`CITATION.cff`](CITATION.cff), or use **"Cite this repository"** on GitHub).

## Licence

- Code (`analysis/`): [MIT](LICENSE)
- Data and simulation inputs (`data/`, `simulation/`): [CC BY 4.0](LICENSE-DATA)

## Contact

Nadhiri Kaijage, Department of Biomedical Engineering, Wrocław University of Science
and Technology. Questions about the simulations, the code or access to the
trajectories are welcome; please open an issue.
