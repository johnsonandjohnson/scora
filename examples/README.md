# SCORA Examples

This directory contains example workflows, test data, and utilities for exploring SCORA functionality.

## Contents

### Test Data (`test_data/`)
- **small_molecules.csv** - 25 molecules in CSV format with compound IDs, SMILES, names, and categories
- **small_molecules.smi** - Same molecules in SMI format (SMILES + ID)

The test dataset includes diverse molecular scaffolds:
- Benzene derivatives (alkyl-substituted, phenols, ethers)
- Polycyclic aromatics (naphthalene, anthracene)
- Aliphatic compounds

### Scripts

#### run_examples.sh
Automated workflow demonstrating 7 different usage scenarios:

```bash
./examples/run_examples.sh
```

Runs:
1. Basic hierarchical clustering
2. Config file usage
3. SMI format input
4. CSV output format
5. Custom parameters
6. R-group extraction
7. Two-stage method

#### inspect_results.py
Utility to quickly inspect clustering results:

```bash
python examples/inspect_results.py example_output_1/
```

Shows:
- Compound assignment statistics
- Series distribution
- Top series by size
- SMARTS patterns

## Quick Start

### Run a single example:

```bash
# From repository root
python main.py -i examples/test_data/small_molecules.csv -o my_output/
```

### Run all examples:

```bash
# From repository root
./examples/run_examples.sh
```

### Inspect results:

```bash
python examples/inspect_results.py my_output/
```

## Documentation

- **EXAMPLES_GUIDE.md** - Comprehensive guide with usage examples and troubleshooting
- **../CONFIG.md** - Configuration file documentation
- **../CLAUDE.md** - Architecture and development guide

## Expected Results

For the test dataset, you should typically find:
- 3-5 chemical series
- 70-80% of molecules assigned to series
- Common series: benzenes, phenols, aliphatics

## Using Your Own Data

Once you've validated with the test data, try your own molecules:

```bash
python main.py -i your_molecules.csv -o your_output/ \
  --method two-stage \
  --extract-rgroups
```

See **EXAMPLES_GUIDE.md** for detailed parameter tuning guidance.
