# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

SCORA (Systematic Core and R-group Analysis) is a chemoinformatics toolkit for navigating large chemical libraries. It uses Maximum Common Substructure (MCS) clustering to identify central scaffolds across diverse molecules and systematically extract associated R-groups.

## Development Commands

This project uses Python 3.12+ and hatchling as the build system.

**Installation (editable mode):**
```bash
pip install -e .
```

**Build the package:**
```bash
python -m build
```

**Install dependencies:**
All dependencies are properly listed in pyproject.toml and will be installed automatically:
- bblean: BitBIRCH clustering for large-scale molecular data
- joblib: Parallel processing backend
- networkx: Graph algorithms for R-group network analysis
- pandas: Data handling and analysis
- polars: High-performance DataFrame operations
- pyarrow: Parquet file I/O
- rdkit: Chemistry toolkit for molecular operations
- scikit-learn: Hierarchical clustering algorithms
- tqdm: Progress bars
- upsetplot: UpSet plot visualizations

Use `uv` for package management:
```bash
uv add <package>  # Add new dependencies
uv run python <script.py>  # Run scripts with uv
```

**Run the tests:**
```bash
uv run --with pytest pytest -q
```
`pytest` is not declared in `pyproject.toml`, so `--with pytest` is needed.
`matplotlib` and `seaborn` are also imported by `src/scora/sar.py` without being
declared — the SAR tests pass only because those packages happen to be present
in the environment.

### Unified Workflow (RECOMMENDED)

**main.py** is the new unified entry point for all clustering methods. It provides:
- Single interface for hierarchical, two-stage, and hybrid methods
- Standardized output format (parquet or CSV)
- Optimized assignment algorithm (50-100x faster)
- Automatic method selection guidance
- Config file support

**Basic usage:**
```bash
# Hierarchical clustering (< 10k molecules)
python main.py -i molecules.csv -o output/ --method hierarchical

# Two-stage clustering (10k-100k molecules)
python main.py -i molecules.smi -o output/ --method two-stage

# Hybrid clustering (> 100k molecules)
python main.py -i molecules.csv -o output/ --method hybrid
```

**Common options:**
```bash
# Adjust clustering parameters
python main.py -i input.csv -o output/ --method hierarchical \
  --min-cluster-size 10 \
  --max-cluster-size 100 \
  --core-mol-ratio 0.5 \
  --n-jobs 8

# Use CSV output format
python main.py -i input.csv -o output/ --method two-stage --output-format csv

# Use config file
python main.py -i input.csv -o output/ --params config.json

# View all options
python main.py --help
```

**Configuration**: A unified `config.json` is available at the project root with all parameters organized by section (mcs_parameters, hierarchical_parameters, two_stage_parameters, hybrid_parameters, rgroup_options, network_options, performance). See `CONFIG.md` for detailed parameter explanations.

**Output files:**
- `compounds.parquet` (or `compounds.csv`) - Molecules with series assignments
- `clusters.parquet` (or `clusters.csv`) - Identified chemical series with SMARTS
- `rgroup_summary.parquet` (if --extract-rgroups) - Unique R-groups with occurrence counts
- `rgroup_transformations.parquet` (if --extract-rgroups) - R-group transformation pairs

**Extract R-groups from clustering results:**
```bash
# Integrated into main.py (RECOMMENDED)
python main.py -i molecules.csv -o output/ --method hierarchical --extract-rgroups

# Or use standalone script
python extract_rgroups.py -s output/clusters.parquet -m output/compounds.parquet -o rgroup_output --output-format parquet
```

**Example workflows** are available in `examples/`:
```bash
# Run all example scenarios
./examples/run_examples.sh

# Inspect results
python examples/inspect_results.py example_output_1/
```

See `examples/README.md` and `examples/EXAMPLES_GUIDE.md` for detailed usage.

## Code Architecture

### Core Algorithm Flow

The main clustering workflow (in `src/scora/mcs.py`) follows this sequence:

1. **Distance Matrix Computation** (`calc_dist_matrix`): Converts SMILES to Morgan fingerprints and computes pairwise Tanimoto distances
2. **Hierarchical Clustering** (`clustering`): Applies UPGMA (average linkage) agglomerative clustering
3. **Cluster Assignment** (`calc_size_and_assignment`): Traverses the dendrogram to assign molecules to nodes
4. **MCS Extraction** (`determine_relevant_mcs`): Identifies relevant clusters based on size constraints and computes MCS for each
5. **Core Validation** (`mcs_from_mollist`): Validates that the MCS core meets core-to-molecule ratio requirements

### Module Organization

**`src/scora/mcs.py`** - Main clustering and MCS extraction logic
- `clustering()` - Primary entry point for the full workflow
- `calc_dist_matrix()` - Pairwise distance computation
- `mcs_from_mollist()` - Finds MCS for a list of molecules with filtering by core_mol_ratio and population
- `determine_relevant_mcs()` - Hierarchical traversal to find relevant clusters and extract their MCS
- `calc_intra_dist()` - Computes intra-cluster distances for quality assessment
- `validate_mcs_ring_consistency()` - Rejects an MCS that cuts through a fused ring system
- `get_complete_fused_system_size()` - Size of the fused ring system touched by a match

**`src/scora/params.py`** - MCS parameter object
- `MCSParams` - Frozen dataclass bundling the seven MCS settings (`atom`, `bond`,
  `ring_matches_ring_only`, `complete_rings_only`, `core_mol_ratio`,
  `population`, `validate_ring_consistency`). Passed as the `params=` argument
  to `clustering()` and `clustering_bitbirch_hybrid()`.
  `cluster_two_stage_mcs()` still takes the individual `core_mol_ratio`,
  `population`, `atom` and `bond` keywords and builds an `MCSParams`
  internally. Validates its ranges on construction, so a
  swapped `core_mol_ratio`/`population` raises instead of silently changing the
  chemical series.

**`src/scora/utils.py`** - Utility functions
- `mapper()` - Abstraction for parallel/serial execution using multiprocessing.Pool
- `smi2mol()` - Parallel SMILES to RDKit Mol conversion
- `collect_fps()` - Generates Morgan fingerprints (ECFP6, 2048 bits) in parallel
- `smiles_to_aligned_mols()` - Converts SMILES to Mol objects aligned on a common core

**`src/scora/mcs_butina.py`** - Butina clustering and two-stage MCS workflow
- `butina_cluster()` - Non-hierarchical clustering with distance threshold
- `butina_cluster_with_cutoffs()` - Multi-cutoff clustering for creating hierarchy
- `cluster_two_stage_mcs()` - Complete two-stage workflow (Butina → MCS → Deduplication)
- `deduplicate_series_by_smarts()` - Merge duplicate series across Butina clusters

**`src/scora/core.py`** - Molecule-to-series assignment
- `mol_has_core()` - Check if molecule contains core with sufficient CMR
- `mols_have_core()` - Batch core matching for molecule list
- `assign_mols_to_series()` - Assign molecules to series by core matching
- `assign_mols_to_series_optimized()` - High-performance assignment with pre-parsing and parallelization (50-100x faster)
- `get_generic_scaffold()` - Reduce a SMARTS core to its generic topology skeleton

**`src/scora/rgroup.py`** - R-group decomposition and analysis

- `decompose_series_rgroups_optimized()` - Decompose molecules into core and R-groups (accepts pre-converted Mol objects)
- `collect_rgroups_from_clustering()` - Extract R-groups with chunked parallel decomposition (10-20x faster, 2-4x additional speedup for >50 series)
- `save_rgroups()` - Save R-groups in flat format (parquet or CSV, auto-detects)
- `load_rgroups()` - Load R-groups and reconstruct dict structure (auto-detects format)
- `_process_single_series()` - Helper for single series R-group decomposition
- `uniquify()` - Remove duplicate R-groups based on SMILES
- `rg_filters()` - Filter out invalid R-groups (multiple attachment points)
- `uniquify_with_smiles()` / `rg_filters_with_smiles()` - Same, returning the SMILES alongside the Mol objects so callers avoid a second `MolToSmiles` pass
- `isolated_ring_atoms_checker()` - Fix MCS artifacts in ring systems
- `convert_to_asterisks()` - Normalize R-group attachment-point notation to `*`
- `enumerate_all_products()` - Enumerate core x R-group combinations (not used by the pipeline)

**`src/scora/io.py`** - I/O utilities for loading and saving
- `load_molecules()` - Load from .smi, .csv, or .txt with auto-detection
- `save_clustering_results()` - Save results in parquet or CSV format
- `load_clustering_results()` - Load previously saved clustering results
- `detect_smiles_column()` - Auto-detect SMILES column in DataFrames
- `is_smiles_column()` - Validate if column contains SMILES strings
- `validate_smiles_parallel()` - Parallel SMILES validity check used by `load_molecules()`

**`src/scora/workflow_utils.py`** - Workflow utilities
- `select_method_with_validation()` - Method selection with size-based warnings
- `build_compounds_dataframe()` - Build standardized compounds output
- `build_clusters_dataframe()` - Build standardized clusters output
- `print_summary_statistics()` - Display clustering summary

**`src/scora/network.py`** - R-group co-occurrence network analysis
- `build_rgroup_network()` - Construct weighted graph from transformation data
- `detect_communities()` - Louvain community detection for R-group families
- `compute_centrality_metrics()` - Hub identification via degree/betweenness/eigenvector centrality
- `analyze_network_gaps()` - Identify underexplored R-group pairs for library enumeration
- `find_transformation_paths()` - Weighted shortest paths for SAR progression
- `analyze_rgroup_network()` - Orchestrator running all analyses with parallel computation

**`src/scora/sar.py`** - SAR analysis and visualization

- `decompose_series_per_molecule()` - Per-molecule R-group decomposition linked to bioactivity data
- `sar_heatmap()` - SAR heatmap with structure rendering, colored position labels, and drug highlights
- `HeatmapStyle` - Dataclass bundling the heatmap display options (`style=` argument)

**`src/scora/mcs_bblean.py`** - Hybrid BitBIRCH-Hierarchical MCS clustering
- `clustering_bitbirch_hybrid()` - Main entry point for hybrid O(N) clustering algorithm
- `fps_from_smiles_with_mols()` - Efficient fingerprint and mol object generation in single pass
- `build_bb_assignments()` - Build molecule-to-cluster assignments from BitBIRCH tree
- `traverse_tree_hybrid()` - Core hybrid algorithm: traverses BitBIRCH tree with hierarchical fallback
- `apply_hierarchical_clustering()` - Hierarchical clustering fallback for small clusters
- `recluster_large_leaf()` - Re-cluster large leaf nodes with stricter BitBIRCH thresholds

### Key Parameters and Design Decisions

**MCS Extraction**:
- `core_mol_ratio` (default 0.5): The core must be at least this fraction of the molecule size
- `population` (default 0.8): Minimum fraction of molecules in a cluster that must meet the core_mol_ratio
- `atom` and `bond` (on `MCSParams`): Control MCS matching strictness ('any' vs 'exact')
- `ring_matches_ring_only`: Ensures ring systems match properly
- `complete_rings_only`: Whether to require complete ring matches

**Clustering**:
- Uses Tanimoto distance (1 - Tanimoto similarity) on Morgan fingerprints
- UPGMA linkage for hierarchical clustering
- Cluster size bounds: `min_cluster_size` (default 5) and `max_cluster_size` (default inf)
- `subseries` flag: Whether to identify nested sub-series within larger series

### Parallel Processing

The codebase uses multiprocessing for computationally intensive operations:
- Fingerprint generation (`collect_fps`)
- SMILES to Mol conversion (`smi2mol`)
- Distance matrix computation leverages RDKit's bulk operations
- **Molecule-to-series assignment** (`assign_mols_to_series_optimized`) - Series-level parallelization
- Default `n_jobs=8` for parallel operations

### Assignment Performance Optimization

**Problem**: A naive assignment loop has O(molecules × series) complexity with redundant SMARTS parsing on every inner loop iteration. For 100k molecules × 100 series, this resulted in 10 million redundant SMARTS parse operations.

**Solution**: `assign_mols_to_series_optimized()` implements four key optimizations:

1. **Molecule-first parallelization** - Workers receive SMILES strings and core metadata (strings and ints only), so no Mol object is ever pickled across a process boundary
2. **Core preparation once per worker** - `AdjustQueryProperties` runs once per core per worker, not once per (molecule, core) pair
3. **Early CMR pre-filtering** - Cheap atom-count check before the expensive `HasSubstructMatch`
4. **Chunked processing** - Bounded worker memory and visible progress

**Performance**: 50-100x faster than the original implementation for typical datasets.

**Usage**:
```python
from src.scora.core import assign_mols_to_series_optimized

assignments_df, series_mol_map = assign_mols_to_series_optimized(
    smi_list,
    series_df,  # DataFrame with 'SMARTS' column
    cmr_threshold=0.5,
    chunksize=50000,  # default
    n_jobs=8
)

# Returns:
# - assignments_df: DataFrame with [compound_idx, MCS_Series, num_series_matched]
# - series_mol_map: Dict mapping series_id -> list of molecule indices
```


### Hybrid BitBIRCH-Hierarchical Workflow for Very Large Datasets

**Use case**: Datasets with > 100k molecules requiring near-linear scaling while maintaining MCS quality.

**Problem**: Even the two-stage Butina approach struggles with very large datasets, and Butina's quadratic memory usage (O(n²)) becomes prohibitive.

**Solution**: The `src/scora/mcs_bblean.py` module implements a hybrid algorithm combining BitBIRCH (O(N)) and hierarchical clustering (O(n²) on small subsets):

**Algorithm Phases**:
1. **BitBIRCH Initial Clustering**: Fast O(N) clustering to build hierarchical tree structure
2. **Tree Traversal with MCS Detection**: Top-down traversal attempting direct MCS on valid-sized clusters
3. **Hierarchical Fallback**: When direct MCS fails on leaf clusters ≤ hierarchical_threshold, apply hierarchical clustering
4. **Re-clustering Large Leaves**: Clusters > hierarchical_threshold are re-clustered with stricter BitBIRCH thresholds

**Key innovations**:
- Uses BitBIRCH for scalable initial clustering (O(N) complexity)
- Applies hierarchical clustering only on small targeted subsets (n ≤ 1000)
- Automatically handles large leaf clusters through recursive re-clustering
- Preserves MCS quality while achieving near-linear scaling

**Key parameters**:
- `bb_threshold`: BitBIRCH clustering threshold (0.3-0.4 for ECFP4, 0.5-0.65 for RDKit FPs)
- `hierarchical_threshold`: Maximum size for hierarchical fallback (default 1000)
- `bb_threshold_increment`: Threshold increase for re-clustering (default 0.1)
- `allow_subseries`: Whether to find sub-series within identified series
- All standard MCS parameters (min_cluster_size, max_cluster_size, and the MCSParams bundle)

**Usage example**:
```python
from src.scora.mcs_bblean import clustering_bitbirch_hybrid
from src.scora.params import MCSParams

mcs_df, bb_assignments, tree = clustering_bitbirch_hybrid(
    smiles_list,
    bb_threshold=0.35,
    min_cluster_size=10,
    max_cluster_size=100,
    hierarchical_threshold=1000,
    params=MCSParams(core_mol_ratio=0.5, population=0.8)
)
```

**Outputs**:
- `mcs_df`: DataFrame with identified series (`cluster_id`, `SMARTS`, `bb_node_id`,
  `cluster_size`, `bb_depth`, `is_leaf`, `method`, `bb_mcs_mol_ids`)
- `bb_assignments`: DataFrame mapping molecules to BitBIRCH leaf clusters
- `tree`: Fitted BitBIRCH tree object

**Method tracking**:
Each identified series includes a `method` field indicating how it was found:
- `mcs_direct`: Found through direct MCS on BitBIRCH cluster
- `mcs_hierarchical`: Found through hierarchical clustering fallback
- `mcs_re_bitbirch`: Found through re-clustering of large leaf

**Dual mol_ids Tracking**:
In `clusters.parquet` the hybrid method carries two lists of molecule IDs per series, enabling comparison between fingerprint-based clustering and structure-based matching:

- **`bb_mcs_mol_ids`**: Original molecules grouped together by BitBIRCH (fingerprint similarity)
  - Represents the molecules that were co-clustered based on Morgan fingerprint Tanimoto distance
  - Smaller, more conservative set
  - Hybrid only — this is the column the hybrid method returns in `mcs_df`

- **`mcs_mol_ids`**: All molecules matching the SMARTS pattern (structure-based)
  - Added by `build_clusters_dataframe()` from the assignment phase, which re-matches the discovered SMARTS against the entire dataset
  - Captures molecules with the same scaffold that may have been in different BitBIRCH clusters
  - Typically larger than `bb_mcs_mol_ids`
  - `cluster_size` is derived from this column

**Example comparison:**
```
Series 0:
  bb_mcs_mol_ids: [2, 3, 4, 7, 8]           # 5 molecules from BitBIRCH
  mcs_mol_ids:    [2, 3, 4, 5, 7, 8, 11]    # 7 molecules match SMARTS
  Additional:     [5, 11]                    # Found by structure matching

Series 1:
  bb_mcs_mol_ids: [15, 1, 14]               # 3 molecules from BitBIRCH
  mcs_mol_ids:    [1, 2, 3, 4, 5, ...]      # 12 molecules match SMARTS
  Additional:     [2, 3, 4, 5, ...]         # 9 more found!
```

This dual tracking provides insights into:
- **Coverage**: How many additional molecules match the scaffold?
- **Clustering quality**: Does fingerprint clustering capture all structurally similar molecules?
- **Scaffold prevalence**: True size of each chemical series in the dataset

**Note**: Hierarchical and two-stage methods only use `mcs_mol_ids` (SMARTS-based matching) as they don't have an initial fingerprint clustering step. Their `method` column holds `hierarchical` or `two-stage`; the `mcs_direct` / `mcs_hierarchical` / `mcs_re_bitbirch` values above are hybrid-only.

### R-group Extraction Workflow

**Use case**: After identifying chemical series, decompose molecules into core scaffolds and substituent R-groups for SAR analysis.

**Integrated Approach (RECOMMENDED)**:
Use the `--extract-rgroups` flag in main.py:

```bash
python main.py -i molecules.csv -o output/ --method hierarchical --extract-rgroups
```

This will:
1. Run MCS clustering as normal
2. Automatically extract R-groups from identified series
3. Write the per-series R-groups to `rgroups_by_series.parquet`
4. Generate additional R-group analysis files

Note that R-groups are stored in their own flat file rather than as a nested
`rgroups` column in `clusters.parquet` — nested per-series dicts stall the
parquet writer. Use `load_rgroups()` to read them back (see below).

**Standalone Script**:
The `extract_rgroups.py` script can also be used independently for compatibility with legacy outputs:

```bash
# Works with both parquet and CSV formats
python extract_rgroups.py -s output/clusters.parquet -m output/compounds.parquet -o rgroup_output --output-format parquet

# Or with legacy CSV files
python extract_rgroups.py -s output/chemical_series.csv -m output/molecules_with_series.csv -o rgroup_output --output-format csv
```

**Algorithm Steps**:
1. **Core Preparation**: Parse SMARTS cores and fix any MCS artifacts (isolated ring atoms)
2. **Decomposition**: Apply R-group decomposition to all molecules in each series
3. **Filtering**: Remove invalid R-groups (multiple attachment points)
4. **Analysis**: Count R-group occurrences and transformations across all series

**Key parameters**:
- `--extract-rgroups`: (main.py) Enable R-group extraction
- `--min-occurrence`: (extract_rgroups.py) Minimum occurrence count to include in summary
- `--output-format`: Output format (parquet or csv)

**Known gap**: `main.py` accepts `--min-rgroup-occurrence` (and `config.json` has
the matching `min_rgroup_occurrence` key), but nothing reads the value — the
summary is never filtered. Use `extract_rgroups.py --min-occurrence` instead.
This predates the refactor.

**Outputs**:
- `rgroup_summary.parquet`: All unique R-groups with occurrence counts and transformation statistics
- `rgroup_transformations.parquet`: All R-group transformation pairs (substitutions at same position)
- `rgroups_by_series.parquet`: R-groups organized by series in flat format (separate file)

### R-group Network Analysis

**Use case**: After R-group extraction, analyze co-occurrence patterns to discover SAR relationships, privileged fragments, library gaps, and substitution progressions.

**Usage**:
```bash
# Integrated into main.py
python main.py -i molecules.csv -o output/ --method hierarchical --analyze-network

# Or standalone after R-group extraction
python extract_rgroups.py -s clusters.parquet -m compounds.parquet -o output/ --analyze-network
```

**Key parameters**:
- `--analyze-network`: Enable network analysis (implies `--extract-rgroups` in main.py)
- `--min-edge-occurrence`: Minimum transformation count for network edges (default: 1)
- `--community-resolution`: Louvain resolution (higher = more communities, default: 1.0)
- `--max-gaps`: Maximum gaps to report (default: 1000)
- `--min-gap-score`: Minimum gap score threshold (default: 0.1)

**Outputs**:
- `network_communities.parquet`: R-group community assignments (Louvain)
- `network_centrality.parquet`: Hub scores and centrality metrics for all R-groups
- `network_gaps.parquet`: Underexplored R-group pairs ranked by gap score
- `network_paths.parquet`: Shortest transformation paths between key R-groups
- `network_summary.parquet`: Graph-level summary metrics

### R-group Extraction Performance Optimization

**Problem**: The original R-group extraction was extremely slow and had reliability issues:
1. Sequential processing of series (no parallelization)
2. Redundant SMILES→Mol conversion for molecules appearing in multiple series
3. Repeated SMARTS parsing for each series
4. Inefficient DataFrame filtering
5. Unoptimized regex operations in inner loops
6. **Memory spikes** from multiprocessing backend pickling large data
7. **Hanging issues** when saving nested dicts to parquet

**Solution**: `collect_rgroups_from_clustering()` has been completely redesigned:

1. **Pre-conversion of molecules** - All SMILES converted to Mol objects once upfront (parallel)
2. **SMARTS caching** - All unique SMARTS patterns pre-parsed before processing
3. **Chunked parallel decomposition** - Series processed in chunks across workers (safe parallelization)
4. **Automatic fallback** - Sequential processing for small datasets (<50 series)
5. **Explicit memory cleanup** - Immediate freeing of memory after processing
6. **Flat parquet storage** - R-groups saved as separate file with efficient structure
7. **Better progress indicators** - Real-time progress bars for all phases

**Performance**: **10-20x faster** than original, **2-4x additional speedup** for datasets with >50 series, **no memory issues**, **no hanging**.

**Note**: Uses loky backend for robust parallelization with controlled memory overhead (`n_jobs × mol_dict_size`). Automatically falls back to sequential for small datasets.

**Memory usage**: ~1-2x molecule dataset size (predictable and controlled)
- 10k molecules: ~1 GB
- 100k molecules: ~10 GB
- 1M molecules: ~100 GB

**Storage format**: R-groups saved as `rgroups_by_series.parquet` with flat structure:
```
mcs_cluster_id | rgroup_position | rgroup_smiles_list
42             | Core            | ['c1ccccc1']
42             | R1              | ['*C', '*CC', '*CCC']
42             | R2              | ['*N', '*O']
```

**Loading R-groups**:
```python
from src.scora.rgroup import load_rgroups

# Load all series (auto-detects parquet or CSV)
all_rgroups = load_rgroups('output/rgroups_by_series.parquet')
series_42_rgroups = all_rgroups[42]

# Or with CSV
all_rgroups = load_rgroups('output/rgroups_by_series.csv')

# Load specific series only
series_42_rgroups = load_rgroups('output/rgroups_by_series.parquet', series_id=42)
print(series_42_rgroups['R1'])  # ['*C', '*CC', '*CCC']
```

**Usage**:
```bash
# Automatic in main.py
python main.py -i input.csv -o output/ --extract-rgroups --n-jobs 8

# Or standalone
python extract_rgroups.py -s clusters.parquet -m compounds.parquet -o rgroups/ --n-jobs 8

# Disable parallelization (for debugging)
python extract_rgroups.py -s clusters.parquet -m compounds.parquet -o rgroups/ --n-jobs 1
```

**Troubleshooting**:
- **If SMILES conversion is slow**: Increase `--n-jobs` for faster parallel conversion
- **If out of memory during SMILES conversion**: Reduce `--n-jobs`
- **R-group decomposition uses chunked parallelization**: Automatically parallelizes for datasets with >50 series, falls back to sequential for smaller datasets

### Dependencies

Critical external dependencies:
- **bblean**: BitBIRCH clustering implementation for large-scale molecular data
- **joblib**: Parallel processing backend for series-level parallelization
- **networkx**: Graph algorithms for R-group network analysis (community detection, centrality, paths)
- **pandas**: Result DataFrames and data manipulation
- **polars**: High-performance DataFrame operations
- **pyarrow**: Parquet file I/O
- **RDKit**: Core chemistry operations (Mol objects, fingerprints, MCS)
- **scikit-learn**: AgglomerativeClustering for hierarchical clustering
- **numpy**: Distance matrix operations and array handling
- **tqdm**: Progress bars for long-running operations
- **upsetplot**: UpSet plot visualizations for R-group analysis

**Package management:**
This project uses `uv` for fast, reliable Python package management:
- `uv add <package>` - Add new dependencies
- `uv run python <script.py>` - Run scripts with uv
- `uv sync` - Synchronize environment with lockfile