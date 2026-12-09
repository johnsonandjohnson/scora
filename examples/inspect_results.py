#!/usr/bin/env python3
"""
Quick script to inspect SCORA clustering results
"""

import sys
from pathlib import Path
import pandas as pd


def inspect_results(output_dir: str):
    """Inspect clustering results from output directory"""

    output_path = Path(output_dir)

    if not output_path.exists():
        print(f"Error: Directory not found: {output_dir}")
        sys.exit(1)

    print(f"\n{'='*60}")
    print(f"Inspecting results in: {output_dir}")
    print(f"{'='*60}\n")

    # Try to load parquet first, fall back to CSV
    compounds_file = output_path / 'compounds.parquet'
    clusters_file = output_path / 'clusters.parquet'

    if compounds_file.exists():
        print("Format: Parquet")
        compounds = pd.read_parquet(compounds_file)
        clusters = pd.read_parquet(clusters_file)
    else:
        compounds_file = output_path / 'molecules_with_series.csv'
        clusters_file = output_path / 'chemical_series.csv'

        if compounds_file.exists():
            print("Format: CSV")
            compounds = pd.read_csv(compounds_file)
            clusters = pd.read_csv(clusters_file)
        else:
            print("Error: No output files found")
            sys.exit(1)

    # Compounds summary
    print(f"\nCOMPOUNDS ({len(compounds)} molecules)")
    print("-" * 60)
    n_assigned = (compounds['num_cluster_matched'] > 0).sum()
    n_unassigned = len(compounds) - n_assigned

    print(f"Assigned to series:   {n_assigned:5d} ({100*n_assigned/len(compounds):5.1f}%)")
    print(f"Unassigned:           {n_unassigned:5d} ({100*n_unassigned/len(compounds):5.1f}%)")

    if n_assigned > 0:
        avg_series = compounds[compounds['num_cluster_matched'] > 0]['num_cluster_matched'].mean()
        print(f"Avg series/molecule:  {avg_series:5.2f}")

    print("\nSample compounds:")
    print(compounds.head(10).to_string(index=False))

    # Clusters summary
    print(f"\n\nCLUSTERS ({len(clusters)} series)")
    print("-" * 60)

    if len(clusters) > 0:
        print(f"Average size:         {clusters['cluster_size'].mean():5.1f} molecules")
        print(f"Median size:          {clusters['cluster_size'].median():5.0f} molecules")
        print(f"Size range:           {clusters['cluster_size'].min()}-{clusters['cluster_size'].max()} molecules")

        print("\nLargest series:")
        top_clusters = clusters.nlargest(5, 'cluster_size')[
            ['mcs_cluster_id', 'SMARTS', 'cluster_size', 'num_atoms']
        ]
        print(top_clusters.to_string(index=False))

        print("\nAll clusters:")
        print(clusters[['mcs_cluster_id', 'SMARTS', 'cluster_size', 'num_atoms']].to_string(index=False))
    else:
        print("No clusters found!")

    # Additional data
    additional_files = []
    for pattern in ['bitbirch_assignments.*', 'distance_matrix.*']:
        additional_files.extend(output_path.glob(pattern))

    if additional_files:
        print(f"\n\nADDITIONAL DATA")
        print("-" * 60)
        for f in additional_files:
            print(f"  {f.name}")

    print(f"\n{'='*60}\n")


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: python inspect_results.py OUTPUT_DIR")
        print("\nExamples:")
        print("  python inspect_results.py test_output_1/")
        print("  python inspect_results.py test_output_csv/")
        sys.exit(1)

    inspect_results(sys.argv[1])
