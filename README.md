# SCORA

_SCORA_ (**Systematic Core and R‑group Analysis**) is a cheminformatics toolkit for navigating large chemical libraries. SCORA uses **Maximum Common Substructure (MCS) clustering** to find the central scaffolds shared by diverse molecules. It then extracts the **R‑groups** on each scaffold for structure–activity relationship (SAR) analysis.

## Features

- **Hierarchical MCS Clustering**: direct hierarchical clustering for small datasets (< 10k molecules)
- **Two-Stage Butina Clustering**: Butina pre-clustering, then MCS within each cluster (10k–100k molecules)
- **Hybrid BitBIRCH Clustering**: near-linear BitBIRCH tree, then MCS per node (> 100k molecules)
- **R-group Decomposition**: extract the substituents of each chemical series
- **R-group Network Analysis**: find SAR relationships, privileged fragments and library gaps
- **Parallel Processing**: multi-core support

## Installation

**Requirements**: Python 3.12+ and [uv](https://docs.astral.sh/uv/).

```bash
git clone https://github.com/johnsonandjohnson/scora.git
cd scora
uv sync
```

`uv sync` installs every dependency (RDKit, BitBIRCH (`bblean`), scikit-learn, pandas, networkx and others) into `.venv`. Run the test suite (tests, lint, dependency, config and doc checks) with `uv run pytest -q`.

## Quick Start

**Input formats**: CSV with a SMILES column (auto-detected, or set `--smiles-col`), or `.smi` / `.txt` files (`SMILES [ID]` per line). Try the commands below on `examples/test_data/small_molecules.csv`, or run `examples/run_examples.sh` for a tour of every option.

### Run MCS clustering

```bash
# Using the config file
uv run python main.py -i molecules.csv -o output/ --params config.json

# CLI arguments override config values
uv run python main.py -i molecules.csv -o output/ --params config.json --method hybrid

# Or specify parameters directly
uv run python main.py -i molecules.csv -o output/ --method hierarchical --n-jobs 8
```

`config.json` holds every parameter with its default, grouped by section. Change `method` there to switch algorithms. See [`CONFIG.md`](CONFIG.md) for what each parameter does and how to tune it.

### Extract R-groups

```bash
# Integrated with clustering
uv run python main.py -i molecules.csv -o output/ --extract-rgroups

# Or standalone from existing clustering results
uv run python extract_rgroups.py -s output/clusters.parquet -m output/compounds.parquet -o output/
```

The R-group summary keeps R-groups that occur at least twice. Change the cutoff with `--min-rgroup-occurrence` in `main.py` or `--min-occurrence` in `extract_rgroups.py`. Both default to 2.

### R-group network analysis

```bash
# Integrated with clustering (implies --extract-rgroups)
uv run python main.py -i molecules.csv -o output/ --analyze-network

# Or standalone from existing clustering results
uv run python extract_rgroups.py -s output/clusters.parquet -m output/compounds.parquet -o output/ --analyze-network
```

## Clustering Methods

Choose a method based on dataset size. `main.py` warns you when the method does not fit the dataset size. Add `--force` to skip the warning.

| Method | Flag | Dataset Size | Scaling | Notes |
| --- | --- | --- | --- | --- |
| Hierarchical | `--method hierarchical` | < 10k | O(n²) | Default. Most accurate, computes the full distance matrix |
| Two-Stage Butina | `--method two-stage` | 10k–100k | O(n²) per chunk | Butina pre-clustering (`--butina-cutoff`), then MCS |
| Hybrid BitBIRCH | `--method hybrid` | > 100k | ~O(N) | BitBIRCH tree (`--bb-threshold`), MCS per node, hierarchical fallback and re-clustering |

### Key Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `--min-cluster-size` | 5 | Minimum molecules per series |
| `--max-cluster-size` | 100 | Maximum molecules per series |
| `--core-mol-ratio` | 0.5 | The core must be at least this fraction of the molecule size |
| `--population` | 0.8 | Minimum fraction of a cluster that meets `--core-mol-ratio` |
| `--cmr-threshold` | 0.5 | Core-to-molecule ratio used when molecules are assigned to series |
| `--atom-match` | any | Atom matching mode (`any` or `exact`) |
| `--bond-match` | exact | Bond matching mode (`any` or `exact`) |
| `--n-jobs` | 8 | Number of parallel workers |

Run `uv run python main.py --help` for all options, or see [`CONFIG.md`](CONFIG.md) for the full parameter reference.

## Output Files

| File | Description | When |
| --- | --- | --- |
| `compounds.parquet` | Molecules with series assignments | Always |
| `clusters.parquet` | Chemical series with SMARTS patterns | Always |
| `rgroup_summary.parquet` | Unique R-groups with occurrence counts | `--extract-rgroups` |
| `rgroups_by_series.parquet` | R-groups organized by series and position | `--extract-rgroups` |
| `rgroup_transformations.parquet` | R-group transformation pairs | `--extract-rgroups` |
| `network_centrality.parquet` | Hub R-groups ranked by centrality | `--analyze-network` |
| `network_communities.parquet` | Louvain communities of R-groups | `--analyze-network` |
| `network_gaps.parquet` | Underexplored R-group pairs | `--analyze-network` |
| `network_paths.parquet` | Shortest transformation paths between hub R-groups | `--analyze-network` |
| `network_summary.parquet` | Network statistics (`metric`, `value`) | `--analyze-network` |

Use `--output-format csv` to write CSV files instead.

### Output Format Details

**compounds.parquet**: one row per input molecule. All input columns are kept, and SCORA adds:

| Column | Description |
| --- | --- |
| `scora_cmpd_id` | Compound identifier (row index of the input) |
| `mcs_cluster_ids` | List of matched series IDs |
| `num_cluster_matched` | Number of series matched |
| `bb_cluster_id` | BitBIRCH cluster (hybrid only) |

**clusters.parquet**: one row per identified chemical series:

| Column | Description |
| --- | --- |
| `mcs_cluster_id` | Series identifier |
| `SMARTS` | Core scaffold as a SMARTS pattern |
| `mcs_mol_ids` | List of `scora_cmpd_id` values that match the SMARTS |
| `cluster_size` | Number of molecules in the series |
| `num_atoms` | Number of atoms in the core |
| `method` | How the series was found: `hierarchical`, `two-stage`, or for the hybrid method `mcs_direct` / `mcs_hierarchical` / `mcs_re_bitbirch` |

Extra columns per method:
- Hierarchical: `Node_id`, the node in the clustering tree.
- Two-stage: `Node_id` and `butina_cluster_id`.
- Hybrid: `bb_mcs_mol_ids` (the molecules grouped by BitBIRCH fingerprint similarity, alongside the structure-matched `mcs_mol_ids`), `bb_node_id`, `bb_depth` and `is_leaf`.

**rgroup_summary.parquet**: one row per unique R-group:

| Column | Description |
| --- | --- |
| `Rgroup_SMILES` | R-group SMILES |
| `Occurrence_Count` | Total occurrences across all series |
| `Transformations` | Number of transformation pairs involving this R-group |

**rgroups_by_series.parquet**: R-groups organized by series and position:

| Column | Description |
| --- | --- |
| `mcs_cluster_id` | Series identifier |
| `rgroup_position` | Position label (`Core`, `R1`, `R2`, ...) |
| `rgroup_smiles_list` | List of R-group SMILES at this position |

**rgroup_transformations.parquet**: one row per R-group substitution pair:

| Column | Description |
| --- | --- |
| `rg_1` | First R-group SMILES |
| `rg_2` | Second R-group SMILES |
| `occurrence_count` | Number of times this substitution occurs |

**network_centrality.parquet**: hub R-groups ranked by centrality:

| Column | Description |
| --- | --- |
| `Rgroup_SMILES` | R-group SMILES |
| `degree` | Number of direct connections |
| `weighted_degree` | Sum of edge weights |
| `betweenness_centrality` | How often the R-group lies on shortest paths |
| `eigenvector_centrality` | Centrality from connections to other central nodes |
| `hub_score` | Composite score: 0.4 × degree + 0.3 × betweenness + 0.3 × eigenvector, each normalized |
| `Occurrence_Count` | Total occurrences across all series |
| `*_rank` | Rank for each of the five metrics above |

**network_communities.parquet**: `Rgroup_SMILES`, `community_id`, `community_size`, `Occurrence_Count` and `degree`. Set `--community-resolution` higher to get more, smaller communities.

**network_gaps.parquet**: underexplored R-group pairs:

| Column | Description |
| --- | --- |
| `rg_1`, `rg_2` | R-group pair |
| `gap_score` | Likelihood this pair should exist: 0.5 if in the same community + 0.3 × shared-neighbor Jaccard + 0.2 × prevalence |
| `same_community` | Whether both R-groups are in the same community |
| `shared_neighbor_count` | Number of R-groups connected to both |
| `rg_1_occurrence`, `rg_2_occurrence` | Occurrence count of each R-group |
| `rg_1_community`, `rg_2_community` | Community of each R-group |

`--max-gaps` and `--min-gap-score` limit the rows.

**network_paths.parquet**: `source`, `target`, `path`, `path_length`, `path_weight` (sum of 1 / edge weight, lower means more common substitutions) and `min_edge_weight`.

## Documentation

- `uv run python main.py --help` and `uv run python extract_rgroups.py --help`: the full option reference
- [`CONFIG.md`](CONFIG.md): the parameter reference, with tuning guidance
- [`config.json`](config.json): every parameter with its default
- [`examples/`](examples/): test data, `examples/run_examples.sh` and `examples/inspect_results.py`
- [`paper/`](paper/): the scripts, configs and data pointer that reproduce the SCORA manuscript
