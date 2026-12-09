# SCORA Configuration Reference

SCORA supports JSON configuration files with both **flat** and **nested** formats. Keys starting with `_` are treated as comments and ignored.

## Usage

```bash
# Use the config file
python main.py -i molecules.csv -o output/ --params config.json

# CLI arguments override config file values
python main.py -i molecules.csv -o output/ --params config.json --method hybrid
```

To switch methods, change the `method` field in `config.json` (or override with `--method` on the CLI).

---

## Parameter Reference

### Method Selection

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `method` | string | `"hierarchical"` | Clustering algorithm: `"hierarchical"`, `"two-stage"`, or `"hybrid"` |
| `force` | bool | `false` | Skip dataset size warnings for method selection |

**Method guidance:**
- **hierarchical** — Best accuracy. O(n^2) complexity. Use for < 10k molecules.
- **two-stage** — Butina pre-clustering + MCS. Use for 10k-100k molecules.
- **hybrid** — BitBIRCH + MCS. Near-linear O(N). Use for > 100k molecules.

### Input Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `smiles_col` | string/null | `null` | SMILES column name in CSV (auto-detected if null) |
| `skip_smiles_validation` | bool | `false` | Skip SMILES validation for faster loading |

### MCS Parameters (all methods)

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `min_cluster_size` | int | `5` | 2+ | Minimum molecules to form a series. Lower = more niche series. |
| `max_cluster_size` | int | `100` | 10+ | Maximum molecules per series. Prevents large scale FindMCS attempt |
| `core_mol_ratio` | float | `0.5` | 0.0-1.0 | MCS core must be >= this fraction of molecule size. Higher = more specific cores. |
| `population` | float | `0.8` | 0.0-1.0 | Fraction of cluster members that must satisfy `core_mol_ratio`. Lower = tolerate more outliers. |
| `cmr_threshold` | float | `0.5` | 0.0-1.0 | Core-to-molecule ratio for the assignment phase (matching molecules to series SMARTS). |
| `atom_match` | string | `"any"` | `"any"`, `"exact"` | `"any"` = element-agnostic (larger cores). `"exact"` = same element required (smaller, specific cores). |
| `bond_match` | string | `"any"` | `"any"`, `"exact"` | `"any"` = bond-type agnostic. `"exact"` = single/double/aromatic must match. |

### Hierarchical-Specific Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `subseries` | bool | `false` | Find nested sub-series within larger series. Increases runtime. |
| `calc_intra_dist` | bool | `false` | Calculate intra-cluster Tanimoto distances for quality assessment. |

### Two-Stage-Specific Parameters

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `butina_cutoff` | float | `0.85` | 0.0-1.0 | Tanimoto distance threshold for Butina pre-clustering. Higher = fewer, larger chunks. Lower = many small, tight chunks. |

### Hybrid-Specific Parameters

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `bb_threshold` | float | `0.35` | 0.0-1.0 | BitBIRCH clustering threshold. 0.3-0.4 for ECFP4, 0.5-0.65 for RDKit FPs. |
| `hierarchical_threshold` | int | `1000` | 100+ | Max cluster size for hierarchical fallback. Larger = better MCS quality but slower. |
| `bb_threshold_increment` | float | `0.1` | 0.05-0.2 | Threshold increase when re-clustering oversized leaves. |
| `allow_subseries` | bool | `false` | | Find nested sub-series within hybrid-identified series. |
| `branching_factor` | int | `50` | 10+ | Max subclusters per BitBIRCH tree node. Higher = flatter tree, more memory. |

### R-group Extraction

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `extract_rgroups` | bool | `false` | Decompose molecules into core + R-groups for SAR analysis. |
| `min_rgroup_occurrence` | int | `2` | Minimum occurrence count for R-group summary inclusion. |

### Network Analysis

Requires `extract_rgroups: true` (or `analyze_network: true` which implies it).

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `analyze_network` | bool | `false` | | Run R-group co-occurrence network analysis. |
| `min_edge_occurrence` | int | `1` | 1+ | Minimum transformation count for a network edge. Higher = filter noise. |
| `community_resolution` | float | `1.0` | 0.1+ | Louvain resolution. Higher = more, smaller communities. |
| `max_gaps` | int | `1000` | 1+ | Maximum underexplored R-group pairs to report. |
| `min_gap_score` | float | `0.1` | 0.0-1.0 | Minimum gap score threshold. |

### Performance

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `n_jobs` | int | `8` | CPU cores for parallel processing. Set to 1 for debugging. |
| `chunksize` | int | `10000` | Molecules per batch during assignment. Larger = more memory, less overhead. |

### Output Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `output_format` | string | `"parquet"` | `"parquet"` (recommended) or `"csv"` (human-readable). |

---

## Config File Format

Both flat and nested formats are supported:

**Nested (recommended for readability):**
```json
{
  "_description": "My experiment config",
  "method": "hybrid",
  "mcs_parameters": {
    "min_cluster_size": 10,
    "core_mol_ratio": 0.5
  },
  "hybrid_parameters": {
    "bb_threshold": 0.4
  }
}
```

**Flat (also works):**
```json
{
  "method": "hybrid",
  "min_cluster_size": 10,
  "core_mol_ratio": 0.5,
  "bb_threshold": 0.4
}
```

Section names (`mcs_parameters`, `hybrid_parameters`, etc.) are arbitrary — only the leaf key names matter. The loader recursively flattens all nested dicts.
