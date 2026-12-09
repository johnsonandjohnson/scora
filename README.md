# SCORA

_SCORA_ (**Systematic Core and R‑group Analysis**) is a cheminformatics toolkit for navigating large chemical libraries. Leveraging **Maximum Common Substructure (MCS) clustering**, SCORA identifies central scaffolds across diverse molecules and systematically extracts associated **R‑groups** for structure–activity relationship (SAR) analysis.

## Features

- **Hierarchical MCS Clustering** — Direct hierarchical clustering for small datasets (< 10k molecules)
- **Hybrid BitBIRCH Clustering** — Near-linear O(N) algorithm for large datasets (> 10k molecules, recommended)
- **Two-Stage Butina Clustering** — Divide-and-conquer Butina + MCS approach for large datasets
- **R-group Decomposition** — Extract and analyze substituents from identified chemical series
- **R-group Network Analysis** — Discover SAR relationships, privileged fragments, and library gaps
- **Parallel Processing** — Multi-core support for efficient computation

## Installation

**Requirements**: Python 3.12+

```bash
git clone <repository-url>
cd scora
pip install -e .
```

All dependencies (RDKit, scikit-learn, pandas, networkx, etc.) are installed automatically.

## Quick Start

**Input formats**: CSV with a SMILES column, or `.smi` files (`SMILES [ID]` per line).

### Run MCS clustering

```bash
# Using config file (recommended)
python main.py -i molecules.csv -o output/ --params config.json

# CLI arguments override config values
python main.py -i molecules.csv -o output/ --params config.json --method hybrid

# Or specify parameters directly
python main.py -i molecules.csv -o output/ --method hierarchical --n-jobs 8
```

Edit `config.json` to customize the clustering method and parameters. See [`CONFIG.md`](CONFIG.md) for details.

### Extract R-groups

```bash
# Integrated with clustering
python main.py -i molecules.csv -o output/ --method hierarchical --extract-rgroups

# Or standalone from existing clustering results
python extract_rgroups.py -s output/clusters.parquet -m output/compounds.parquet -o output/
```

### R-group network analysis

```bash
# Integrated with clustering
python main.py -i molecules.csv -o output/ --method hierarchical --analyze-network

# Or standalone from existing clustering results
python extract_rgroups.py -s output/clusters.parquet -m output/compounds.parquet -o output/ --analyze-network
```

## Clustering Methods

Choose a method based on dataset size:

| Method | Flag | Dataset Size | Scaling | Notes |
| --- | --- | --- | --- | --- |
| Hierarchical | `--method hierarchical` | < 10k | O(n²) | Most accurate, computes full distance matrix |
| Hybrid BitBIRCH | `--method hybrid` | > 10k | O(N) | **Recommended** for large datasets |
| Two-Stage Butina | `--method two-stage` | > 10k | O(n²) chunks | Alternative divide-and-conquer strategy |


### Key Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `--min-cluster-size` | 5 | Minimum molecules per series |
| `--max-cluster-size` | 100 | Maximum molecules per series |
| `--core-mol-ratio` | 0.5 | Core must be ≥ this fraction of molecule size |
| `--population` | 0.8 | Minimum fraction of a cluster meeting `--core-mol-ratio` |
| `--atom-match` | any | Atom matching mode (`any` or `exact`) |
| `--bond-match` | exact | Bond matching mode (`any` or `exact`) |
| `--n-jobs` | 8 | Number of parallel workers |

Run `python main.py --help` for all options, or see [`CONFIG.md`](CONFIG.md) for detailed parameter documentation.

## Output Files

| File | Description | When |
| --- | --- | --- |
| `compounds.parquet` | Molecules with series assignments | Always |
| `clusters.parquet` | Chemical series with SMARTS patterns | Always |
| `rgroup_summary.parquet` | Unique R-groups with occurrence counts | `--extract-rgroups` |
| `rgroups_by_series.parquet` | R-groups organized by series and position | `--extract-rgroups` |
| `rgroup_transformations.parquet` | R-group transformation pairs | `--extract-rgroups` |
| `network_*.parquet` | Community, centrality, gap, and path analyses | `--analyze-network` |

CSV output is also available with `--output-format csv`.

### Output Format Details

**compounds.parquet** — One row per input molecule:

| Column | Description |
| --- | --- |
| `scora_cmpd_id` | Compound identifier |
| `SMILES` | Input SMILES string |
| `mcs_cluster_ids` | List of matched series IDs |
| `num_cluster_matched` | Number of series matched |

**clusters.parquet** — One row per identified chemical series:

| Column | Description |
| --- | --- |
| `mcs_cluster_id` | Series identifier |
| `SMARTS` | Core scaffold as SMARTS pattern |
| `mcs_mol_ids` | List of `scora_cmpd_id` values matching the SMARTS |
| `cluster_size` | Number of molecules in series |
| `num_atoms` | Number of atoms in core |
| `method` | How the series was found — `hierarchical`, `two-stage`, or for the hybrid method `mcs_direct` / `mcs_hierarchical` / `mcs_re_bitbirch` |

The hybrid method adds `bb_mcs_mol_ids` (molecules grouped by BitBIRCH fingerprint similarity), alongside the structure-matched `mcs_mol_ids`. Two-stage adds `butina_cluster_id`.

**rgroup_summary.parquet** — One row per unique R-group:

| Column | Description |
| --- | --- |
| `Rgroup_SMILES` | R-group SMILES |
| `Occurrence_Count` | Total occurrences across all series |
| `Transformations` | Number of transformation pairs involving this R-group |

**rgroups_by_series.parquet** — R-groups organized by series and position:

| Column | Description |
| --- | --- |
| `mcs_cluster_id` | Series identifier |
| `rgroup_position` | Position label (`Core`, `R1`, `R2`, ...) |
| `rgroup_smiles_list` | List of R-group SMILES at this position |

**rgroup_transformations.parquet** — One row per R-group substitution pair:

| Column | Description |
| --- | --- |
| `rg_1` | First R-group SMILES |
| `rg_2` | Second R-group SMILES |
| `occurrence_count` | Number of times this substitution occurs |

**network_centrality.parquet** — Hub R-groups ranked by centrality:

| Column | Description |
| --- | --- |
| `Rgroup_SMILES` | R-group SMILES |
| `degree` | Number of direct connections |
| `weighted_degree` | Sum of edge weights |
| `betweenness_centrality` | Frequency on shortest paths |
| `eigenvector_centrality` | Centrality from connections to central nodes |
| `hub_score` | Composite score (0.4 × degree + 0.3 × betweenness + 0.3 × eigenvector) |

**network_gaps.parquet** — Underexplored R-group pairs:

| Column | Description |
| --- | --- |
| `rg_1`, `rg_2` | R-group pair |
| `gap_score` | Likelihood this pair should exist |
| `same_community` | Whether both R-groups are in the same community |
| `shared_neighbor_count` | Number of R-groups connected to both |

## Documentation

- [`CONFIG.md`](CONFIG.md) — Full parameter reference
- [`NETWORK_ANALYSIS.md`](dev_docs/NETWORK_ANALYSIS.md) — R-group network analysis algorithms and interpretation
- [`examples/`](examples/) — Example workflows and test data
- [`CLAUDE.md`](CLAUDE.md) — Architecture and developer documentation

## Citation

If you use SCORA in your research, please cite:

```bibtex
@article{scora2026,
  title     = {SCORA: Systematic Core and R-group Analysis},
  author    = {Li, Xinhao},
  journal   = {},
  year      = {2026},
  doi       = {}
}
```

## License

This project is licensed under the MIT License — see [LICENSE.txt](LICENSE.txt) for details.
