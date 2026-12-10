# Manuscript analysis: ChEMBL33 and VEGFR2

This folder reproduces the results, tables and figures of the SCORA manuscript
(*Scaling Maximum Common Substructure Clustering for Systematic R-Group Extraction from Large Chemical Libraries*).

| Experiment | Input | Method | Config |
|---|---|---|---|
| 1. Full library | 299,525 compounds, ChEMBL33 compound-target pairs, BF_100 subset | hybrid BitBIRCH-hierarchical MCS | [`configs/hybrid.json`](configs/hybrid.json) |
| 2. Single target | 6,090 VEGFR2 (CHEMBL279) compounds | hierarchical MCS | [`configs/hierarchical.json`](configs/hierarchical.json) |

## Data

The inputs and the SCORA outputs are too large for git. Download them from Zenodo:
**[https://doi.org/10.5281/zenodo.25072158](https://doi.org/10.5281/zenodo.25072158)**.
Put the three input files in `paper/data/` and unzip `hybrid_clustering.zip` and `mcs_clustering.zip` there,
so that the folder looks like this:

```
paper/data/
├── ChEMBL33_CTI_literature_only_BF_100_cmpds.csv.gz               # Experiment 1 input
├── ChEMBL33_CTI_literature_only_BF_100_target_cmpd_pairs.csv.gz   # target annotations (Fig 4)
├── CHEMBL279_assay.csv                                            # Experiment 2 input
├── hybrid_clustering/   # Experiment 1 output
└── mcs_clustering/      # Experiment 2 output
```

The inputs come from ChEMBL 33 (https://doi.org/10.1093/nar/gkad1004) through the compound-target pairs dataset
(https://doi.org/10.1038/s41597-024-03582-9). They are shared under the ChEMBL licence, CC BY-SA 3.0.

## Reproduce

Run every command from the repository root, after `uv sync`.

**1. Clustering and R-group extraction.** Skip this step to use the outputs from Zenodo.

```bash
# Experiment 1: full library (hybrid)
uv run python main.py \
  -i paper/data/ChEMBL33_CTI_literature_only_BF_100_cmpds.csv.gz \
  -o paper/data/hybrid_clustering/ \
  --params paper/configs/hybrid.json

# Experiment 2: VEGFR2 (hierarchical)
uv run python main.py \
  -i paper/data/CHEMBL279_assay.csv \
  -o paper/data/mcs_clustering/ \
  --params paper/configs/hierarchical.json
```

Both configs set `min_rgroup_occurrence` to 1, so `rgroup_summary` keeps every R-group, as counted in the manuscript.
The CLI default of 2 drops R-groups seen once: with it, Experiment 2 reports 813 R-groups instead of 2,252.

**2. Figures.** Each script writes PNG panels to `paper/figs/`.

```bash
uv run python paper/generate_method_figures.py                    # Fig 1, Fig 2
uv run --with upsetplot python paper/analyze_hybrid_results.py    # Fig 3b-c, Fig 4, Fig 7; prints the statistics
uv run python paper/sar_figures.py                                # Fig 3a, Fig 5, Fig 6
```

The published multi-panel figures were assembled from these panels by hand.

| Figure | Panel files | Script |
|---|---|---|
| 1 | `fig1_workflow.png` | `generate_method_figures.py` |
| 2a, 2b | `fig2a_hierarchical_mcs.png`, `fig2b_hybrid_bitbirch.png` | `generate_method_figures.py` |
| 3a | `series1457_core.png`, `series1457_members.png` | `sar_figures.py` |
| 3b | `molecules_per_core_pie.png` | `analyze_hybrid_results.py` |
| 3c | `core_properties.png` | `analyze_hybrid_results.py` |
| 4a | `target_class_pie.png` | `analyze_hybrid_results.py` |
| 4b | `target_class_upset.png` | `analyze_hybrid_results.py` |
| 5 | `series258_core.png`, `series258_sar_heatmap.png` | `sar_figures.py` |
| 6 | `series58_core.png`, `series58_members.png`, `series58_pchembl_dist.png` | `sar_figures.py` |
| 7a | `rgroup_transformations_log.png` | `analyze_hybrid_results.py` |
| 7b | `top_50_rgroups.png` | `analyze_hybrid_results.py` |

## Expected results (Table 3)

| Metric | Experiment 1 (ChEMBL33) | Experiment 2 (VEGFR2) |
|---|---|---|
| Compounds | 299,525 | 6,090 |
| Chemical series | 4,230 | 297 |
| Compounds assigned to a series | 168,527 (56.3%) | 5,001 (82.1%) |
| Unique R-groups | 59,788 | 2,252 |
| Unique R-group transformations | 10,270,387 | 58,229 |

Series IDs (`mcs_cluster_id`) are those of the deposited outputs. Because MCS uses a one-second timeout per call,
a re-run on a slower machine can produce a slightly different set of series, and different IDs.
