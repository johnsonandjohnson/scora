# SCORA Configuration Reference

Every parameter can be set in a JSON file passed with `--params`, or on the command line. The same name works in both places: `min_cluster_size` in JSON is `--min-cluster-size` on the CLI. [`config.json`](config.json) lists every parameter with its default.

## Usage

```bash
# Use the config file
uv run python main.py -i molecules.csv -o output/ --params config.json

# A CLI argument you type overrides the config file
uv run python main.py -i molecules.csv -o output/ --params config.json --method hybrid
```

Precedence: a CLI argument you type > a value in the config file > the built-in default. To switch methods, change `method` in the config file or pass `--method`.

---

## Parameter Reference

### Method Selection

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `method` | string | `"hierarchical"` | Clustering algorithm: `"hierarchical"`, `"two-stage"` or `"hybrid"` |
| `force` | bool | `false` | Skip the dataset size checks for method selection |

**Method guidance:**
- **hierarchical**: best accuracy, O(n²). Use for < 10k molecules. Above 10k, `main.py` warns and asks you to confirm, unless `force` is set.
- **two-stage**: Butina pre-clustering, then hierarchical MCS inside each Butina cluster. Use for 10k–100k molecules.
- **hybrid**: BitBIRCH tree on ECFP4 fingerprints, then MCS per tree node. Near-linear. Use for > 100k molecules.

Two-stage and hybrid only accept cores with complete rings. Hierarchical also accepts cores that cut through a ring. All three methods match ring atoms only to ring atoms.

### Input Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `smiles_col` | string/null | `null` | SMILES column name in a CSV file (auto-detected if null) |
| `skip_smiles_validation` | bool | `false` | Skip SMILES validation. Faster, but an invalid SMILES can crash the run. |

### MCS Parameters (all methods)

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `min_cluster_size` | int | `5` | 2+ | Minimum molecules to form a series. Lower = more niche series. |
| `max_cluster_size` | int | `100` | 10+ | Maximum molecules per series. Larger groups are split before MCS runs, which keeps FindMCS calls small. |
| `core_mol_ratio` | float | `0.5` | (0, 1] | The MCS core must be at least this fraction of a molecule's heavy atoms. Higher = more specific cores. |
| `population` | float | `0.8` | (0, 1] | Fraction of the group that must satisfy `core_mol_ratio`. Lower = tolerate more outliers. |
| `cmr_threshold` | float | `0.5` | 0.0–1.0 | Core-to-molecule ratio for the assignment phase, where every input molecule is matched against each series SMARTS. |
| `atom_match` | string | `"any"` | `"any"`, `"exact"` | `"any"` = element-agnostic (larger cores). `"exact"` = same element required (smaller, more specific cores). |
| `bond_match` | string | `"exact"` | `"any"`, `"exact"` | `"any"` = bond-type agnostic. `"exact"` = single, double and aromatic bonds must match. |

`core_mol_ratio` and `population` outside (0, 1], or an unknown `atom_match` / `bond_match` value, stop the run with an error.

### Hierarchical-Specific Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `subseries` | bool | `false` | After a series is found, keep searching below it for nested sub-series. Gives more, overlapping series and a longer runtime. |
| `calc_intra_dist` | bool | `false` | Add an `IntraClusterDist` column to `clusters.parquet` with the average-linkage Tanimoto distance at which the series' tree node merged. Lower = tighter series. |

### Two-Stage-Specific Parameters

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `butina_cutoff` | float | `0.85` | 0.0–1.0 | Tanimoto distance cutoff for Butina pre-clustering. Higher = fewer, larger clusters. Lower = many small, tight clusters. |

Two-stage never searches for sub-series.

### Hybrid-Specific Parameters

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `bb_threshold` | float | `0.35` | 0.0–1.0 | BitBIRCH Tanimoto similarity threshold on ECFP4. Higher = tighter, smaller clusters. 0.3–0.4 suits ECFP4. |
| `hierarchical_threshold` | int | `1000` | 100+ | A leaf larger than `max_cluster_size` but at most this size gets hierarchical MCS. A larger leaf is re-clustered with BitBIRCH. Larger = better MCS quality but slower. |
| `bb_threshold_increment` | float | `0.1` | 0.05–0.2 | How much `bb_threshold` rises each time an oversized leaf is re-clustered. |
| `allow_subseries` | bool | `false` | | After a series is found at a non-leaf node, keep searching its children for nested sub-series. |
| `branching_factor` | int | `50` | 10+ | Max subclusters per BitBIRCH tree node. Higher = flatter tree, more memory. |

The `method` column of `clusters.parquet` records which path found each hybrid series: `mcs_direct` (MCS on a tree node), `mcs_hierarchical` (hierarchical fallback on a leaf) or `mcs_re_bitbirch` (after re-clustering).

### R-group Extraction

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `extract_rgroups` | bool | `false` | Decompose molecules into core + R-groups for SAR analysis. |
| `min_rgroup_occurrence` | int | `2` | Minimum occurrence count for an R-group to appear in `rgroup_summary`. 1 keeps all. `extract_rgroups.py` calls this `--min-occurrence`, with the same default. |

### Network Analysis

`analyze_network: true` also turns on `extract_rgroups`.

| Parameter | Type | Default | Range | Description |
|-----------|------|---------|-------|-------------|
| `analyze_network` | bool | `false` | | Run R-group co-occurrence network analysis. |
| `min_edge_occurrence` | int | `1` | 1+ | Minimum transformation count for a network edge. Higher = less noise. |
| `community_resolution` | float | `1.0` | 0.1+ | Louvain resolution. Higher = more, smaller communities. |
| `max_gaps` | int | `1000` | 1+ | Maximum underexplored R-group pairs to report. |
| `min_gap_score` | float | `0.1` | 0.0–1.0 | Minimum gap score for a pair to be reported. |

### Performance

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `n_jobs` | int | `8` | CPU cores for parallel processing. Set to 1 for debugging. |
| `chunksize` | int | `10000` | Molecules per batch when molecules are assigned to series. Larger = more memory, less overhead. |

### Output Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `output_format` | string | `"parquet"` | `"parquet"` (recommended) or `"csv"` (human-readable). |

---

## Config File Format

Both flat and nested formats work.

**Nested (easier to read):**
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

**Flat:**
```json
{
  "method": "hybrid",
  "min_cluster_size": 10,
  "core_mol_ratio": 0.5,
  "bb_threshold": 0.4
}
```

The loader flattens nested sections, so section names (`mcs_parameters`, `hybrid_parameters` and so on) are only for grouping. Only the leaf key names matter. Keys starting with `_` are comments and are skipped.

**A misspelled key is silently ignored**, and the default is used instead. The run does not print its parameters, so compare your keys with the tables above, or with `config.json`, if a setting seems to have no effect.
