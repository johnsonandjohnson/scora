#!/bin/bash
# SCORA Example Workflows - Demonstrate main.py usage with small test dataset

set -e  # Exit on error

echo "========================================"
echo "SCORA Example Workflows"
echo "========================================"
echo ""

# Clean up old example outputs
echo "Cleaning up old example outputs..."
rm -rf example_output_* 2>/dev/null || true

# Example 1: Basic hierarchical clustering with default parameters
echo ""
echo "Example 1: Hierarchical clustering (default parameters)"
echo "Command: python main.py -i examples/test_data/small_molecules.csv -o example_output_1/"
python main.py -i examples/test_data/small_molecules.csv -o example_output_1/

# Example 2: Hierarchical with config file
echo ""
echo "========================================"
echo "Example 2: Hierarchical clustering (config file)"
echo "Command: python main.py -i examples/test_data/small_molecules.csv -o example_output_2/ --params config.json"
python main.py -i examples/test_data/small_molecules.csv -o example_output_2/ --params config.json

# Example 3: SMI format input
echo ""
echo "========================================"
echo "Example 3: SMI format input"
echo "Command: python main.py -i examples/test_data/small_molecules.smi -o example_output_3/"
python main.py -i examples/test_data/small_molecules.smi -o example_output_3/

# Example 4: CSV output format
echo ""
echo "========================================"
echo "Example 4: CSV output format"
echo "Command: python main.py -i examples/test_data/small_molecules.csv -o example_output_4/ --output-format csv"
python main.py -i examples/test_data/small_molecules.csv -o example_output_4/ --output-format csv

# Example 5: Custom parameters
echo ""
echo "========================================"
echo "Example 5: Custom parameters"
echo "Command: python main.py -i examples/test_data/small_molecules.csv -o example_output_5/ --min-cluster-size 3 --core-mol-ratio 0.4"
python main.py -i examples/test_data/small_molecules.csv -o example_output_5/ --min-cluster-size 3 --core-mol-ratio 0.4

# Example 6: R-group extraction
echo ""
echo "========================================"
echo "Example 6: With R-group extraction"
echo "Command: python main.py -i examples/test_data/small_molecules.csv -o example_output_6/ --extract-rgroups"
python main.py -i examples/test_data/small_molecules.csv -o example_output_6/ --extract-rgroups

# Example 7: Two-stage method (with force flag)
echo ""
echo "========================================"
echo "Example 7: Two-stage method (small dataset)"
echo "Command: python main.py -i examples/test_data/small_molecules.csv -o example_output_7/ --method two-stage --force"
python main.py -i examples/test_data/small_molecules.csv -o example_output_7/ --method two-stage --force

echo ""
echo "========================================"
echo "All examples completed successfully!"
echo "========================================"
echo ""
echo "Example outputs created:"
ls -d example_output_* 2>/dev/null | while read dir; do
    echo "  $dir/"
    if [ -f "$dir/compounds.parquet" ]; then
        echo "    ✓ compounds.parquet"
        echo "    ✓ clusters.parquet"
    elif [ -f "$dir/molecules_with_series.csv" ]; then
        echo "    ✓ molecules_with_series.csv"
        echo "    ✓ chemical_series.csv"
    fi
done
echo ""
echo "To inspect results:"
echo "  python examples/inspect_results.py example_output_1/"
echo ""
echo "To clean up example outputs:"
echo "  rm -rf example_output_*"
echo ""
