# SCORA Examples Guide

Complete guide for running example workflows and exploring SCORA functionality.

## 📦 What's Included

### Configuration File

A single unified configuration file, **`../config.json`**, holds all parameters
grouped by section (`mcs_parameters`, `hierarchical_parameters`,
`two_stage_parameters`, `hybrid_parameters`, `rgroup_options`,
`network_options`, `performance`).

Select the clustering algorithm with its `method` key — `hierarchical` for small
datasets (< 10k molecules), `two-stage` for medium (10k–100k), or `hybrid` for
large (> 100k) — or override it on the command line with `--method`.

See `../CONFIG.md` for detailed parameter explanations.

### Test Data (in `test_data/`)

1. **small_molecules.csv** - 25 molecules in CSV format with metadata
2. **small_molecules.smi** - Same molecules in SMI format

The test set includes:
- Benzene derivatives (alkyl, phenolic, amine, carbonyl)
- Xylenes (ortho, para)
- Polycyclic aromatics (naphthalene, anthracene)
- Aliphatic controls

### Example Scripts

1. **run_examples.sh** - Automated example suite (7 scenarios)
2. **inspect_results.py** - Python tool to inspect clustering results

## 🚀 Quick Start

### Option 1: Single Command Example

```bash
# From repository root
python main.py -i examples/test_data/small_molecules.csv -o example_output/
```

This runs hierarchical clustering with default parameters on the test dataset.

### Option 2: Automated Example Suite

```bash
# From repository root
./examples/run_examples.sh
```

Runs all 7 example scenarios:
1. Default parameters
2. Config file usage
3. SMI format input
4. CSV output format
5. Custom parameters
6. R-group extraction
7. Two-stage method

### Option 3: Manual Examples

```bash
# From repository root

# Example with config file
python main.py -i examples/test_data/small_molecules.csv -o my_output/ --params config.json

# Example with R-group extraction
python main.py -i examples/test_data/small_molecules.csv -o my_output/ --extract-rgroups

# Inspect results
python examples/inspect_results.py my_output/
```

## 📊 Inspecting Results

### Quick Inspection (Command Line)

```bash
python examples/inspect_results.py example_output_1/
```

Output shows:
- Number of compounds assigned vs unassigned
- Number of series found
- Series size distribution
- Top series by size
- SMARTS patterns

### Detailed Inspection (Python)

```python
import pandas as pd

# Load results
compounds = pd.read_parquet('example_output_1/compounds.parquet')
clusters = pd.read_parquet('example_output_1/clusters.parquet')

# Explore compounds
print(f"Total molecules: {len(compounds)}")
print(f"Assigned: {(compounds['num_series_matched'] > 0).sum()}")
print(compounds[['compound_id', 'SMILES', 'num_series_matched']].head(10))

# Explore clusters
print(f"\nSeries found: {len(clusters)}")
print(clusters.sort_values('cluster_size', ascending=False))

# Look at a specific series
series_0 = clusters[clusters['mcs_cluster_id'] == 0].iloc[0]
print(f"\nSeries 0:")
print(f"  SMARTS: {series_0['SMARTS']}")
print(f"  Size: {series_0['cluster_size']} molecules")
print(f"  Atoms: {series_0['num_atoms']}")
print(f"  Molecules: {series_0['mcs_mol_ids']}")

# Find molecules in this series
mol_ids = series_0['mcs_mol_ids']
series_compounds = compounds.iloc[mol_ids]
print(series_compounds[['compound_id', 'SMILES', 'name']])
```

### Inspecting R-groups (when extracted)

```python
import pandas as pd

# Load R-group results
rgroups = pd.read_parquet('example_output_6/rgroup_summary.parquet')
transformations = pd.read_parquet('example_output_6/rgroup_transformations.parquet')

# View most common R-groups
print("Top 10 R-groups:")
print(rgroups.head(10))

# View most common transformations
print("\nTop 10 transformations:")
print(transformations.head(10))

# R-groups per series live in their own file, not in clusters.parquet
from src.scora.rgroup import load_rgroups

all_rgroups = load_rgroups('example_output_6/rgroups_by_series.parquet')
print(f"\nSeries with R-groups: {len(all_rgroups)}")

# Inspect one series
series_id = next(iter(all_rgroups))
print(f"Series {series_id}: {all_rgroups[series_id]}")
```

## ✅ Expected Results

For the test dataset (25 molecules), you should typically find:

- **3-5 chemical series** depending on parameters
- **~70-80% assignment rate** (benzene derivatives)
- **~20-30% unassigned** (aliphatics and unique structures)

Common series found:
- Benzene (monosubstituted): ~10-15 molecules
- Phenols/ethers: ~5-8 molecules
- Aliphatics: ~4-6 molecules
- Polycyclics: 2 molecules (naphthalene, anthracene may not cluster)

## 🔧 Parameter Tuning

### Finding Too Few Series?

Try decreasing stringency:

```bash
python main.py -i examples/test_data/small_molecules.csv -o output/ \
  --min-cluster-size 3 \
  --core-mol-ratio 0.4 \
  --population 0.7
```

### Finding Too Many Series?

Try increasing stringency:

```bash
python main.py -i examples/test_data/small_molecules.csv -o output/ \
  --min-cluster-size 10 \
  --core-mol-ratio 0.6 \
  --population 0.9
```

## 🧪 Example Scenarios

### Example 1: Basic Functionality
```bash
python main.py -i examples/test_data/small_molecules.csv -o example_output_1/
```
Verifies: Basic workflow, default parameters, parquet output

### Example 2: Config File Support
```bash
python main.py -i examples/test_data/small_molecules.csv -o example_output_2/ --params config.json
```
Verifies: JSON config loading, parameter override

### Example 3: SMI Format
```bash
python main.py -i examples/test_data/small_molecules.smi -o example_output_3/
```
Verifies: SMI file parsing, ID extraction

### Example 4: CSV Output
```bash
python main.py -i examples/test_data/small_molecules.csv -o example_output_4/ --output-format csv
```
Verifies: CSV output format, backward compatibility

### Example 5: Parameter Override
```bash
python main.py -i examples/test_data/small_molecules.csv -o example_output_5/ --min-cluster-size 3 --core-mol-ratio 0.4
```
Verifies: CLI parameter override, sensitivity

### Example 6: R-group Extraction
```bash
python main.py -i examples/test_data/small_molecules.csv -o example_output_6/ --extract-rgroups
```
Verifies: R-group decomposition, transformation analysis

### Example 7: Two-Stage Method
```bash
python main.py -i examples/test_data/small_molecules.csv -o example_output_7/ --method two-stage --force
```
Verifies: Method selection, two-stage workflow, force flag

## 📈 Performance Benchmarks

**Reference hardware:** Apple M3 Pro (11 cores), 18 GB RAM, macOS, Python 3.12,
`n_jobs=8` (the default). Timings scale with core count and will differ on other
machines; treat them as an order-of-magnitude guide rather than a target.

Measured on the test dataset (25 molecules), hierarchical method:

| Operation | Time (approx) |
|-----------|---------------|
| Interpreter + RDKit import | ~2s |
| Loading | < 0.1s |
| Clustering | ~1s |
| Assignment | ~1s |
| **Total wall clock** | **~11s** |

Note that total wall clock exceeds the sum of the phases: with such a small
input, process startup and shutdown of the parallel worker pool dominate the
actual computation. Running with `--n-jobs 1` is faster for datasets this small
(~5s versus ~11s on the reference hardware).

For larger datasets the figures below are **rough estimates**, not measured
benchmarks, and are intended only to guide method selection:

| Dataset Size | Hierarchical | Two-Stage | Hybrid |
|--------------|-------------|-----------|---------|
| 1k molecules | ~10s | ~15s | ~20s |
| 10k molecules | ~2-5 min | ~1-2 min | ~1-2 min |
| 100k molecules | Not recommended | ~10-20 min | ~10-15 min |
| 1M molecules | Not feasible | Not recommended | ~1-2 hours |

## 🐛 Troubleshooting

### Problem: "No series found"

**Solutions:**
1. Check molecule validity: `python -c "from rdkit import Chem; print([Chem.MolFromSmiles(s) for s in smiles_list])"`
2. Decrease `--min-cluster-size` to 3
3. Decrease `--core-mol-ratio` to 0.3
4. Check for chemical diversity (need similar structures for series)

### Problem: "Output files not created"

**Solutions:**
1. Check write permissions: `ls -ld output_dir/`
2. Check disk space: `df -h`
3. Look for error messages in console output
4. Try absolute paths: `python main.py -i /full/path/to/input.csv -o /full/path/to/output/`

### Problem: "Memory error"

**Solutions:**
1. Decrease `--chunksize` to 5000
2. Use two-stage or hybrid method instead of hierarchical
3. Decrease `--max-cluster-size`
4. Increase system memory or use smaller dataset

### Problem: "Too slow"

**Solutions:**
1. Increase `--n-jobs` to use more cores
2. Use two-stage or hybrid method for large datasets
3. Increase `--min-cluster-size` to reduce series count
4. Check if running in parallel (top/htop should show multiple Python processes)

## 📝 Validation Checklist

After running examples, verify:

- [ ] Output directory created
- [ ] Compounds file present (parquet or CSV)
- [ ] Clusters file present (parquet or CSV)
- [ ] Console shows summary statistics
- [ ] Number of series found > 0
- [ ] Assignment rate reasonable (> 50% for test data)
- [ ] SMARTS patterns look chemically valid
- [ ] Molecule IDs match input data
- [ ] inspect_results.py runs without errors
- [ ] R-groups extracted when --extract-rgroups used

## 🎯 Next Steps

After validating with example data:

1. **Try your own dataset:**
   ```bash
   python main.py -i your_molecules.csv -o your_output/ --method two-stage
   ```

2. **Adjust parameters** based on your chemical space - see `../CONFIG.md`

3. **Experiment with methods:**
   - Small (<10k): hierarchical
   - Medium (10k-100k): two-stage
   - Large (>100k): hybrid

4. **Extract R-groups** for SAR analysis:
   ```bash
   python main.py -i your_molecules.csv -o output/ --extract-rgroups
   ```

## 📚 Additional Resources

- **CONFIG.md** - Detailed parameter explanations
- **CLAUDE.md** - Architecture and development guide
- **README.md** - Project overview and installation
- **pyproject.toml** - Dependency information

## 📧 Getting Help

If you encounter issues:

1. Check error messages carefully
2. Try with example data first to isolate issues
3. Review CONFIG.md for parameter guidance
4. Check CLAUDE.md for architecture details
5. Report issues on GitHub with example data and error logs
