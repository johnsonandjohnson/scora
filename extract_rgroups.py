#!/usr/bin/env python
"""
Extract R-groups from MCS clustering results.

This script takes the output from main.py and decomposes the identified chemical
series into core scaffolds and R-groups.

Compatible with both parquet and CSV outputs from main.py.
"""

import time
import pandas as pd
from pathlib import Path
from argparse import ArgumentParser
import ast

from src.scora.rgroup import collect_rgroups_from_clustering


def build_parser():
    """Build the command-line argument parser."""
    parser = ArgumentParser(
        description="Extract R-groups from MCS clustering results",
        epilog="""
Examples:
  # From main.py parquet output (default)
  python extract_rgroups.py -s output/clusters.parquet -m output/compounds.parquet -o rgroups/

  # From main.py CSV output
  python extract_rgroups.py -s output/chemical_series.csv -m output/molecules_with_series.csv -o rgroups/

  # From legacy workflow output
  python extract_rgroups.py -s output/chemical_series.csv -m output/molecules_with_series.csv -o rgroups/
        """
    )

    # Input files
    parser.add_argument("-s", "--series", required=True,
                        help="Path to clusters.parquet/.csv or chemical_series.csv from clustering")
    parser.add_argument("-m", "--molecules", required=True,
                        help="Path to compounds.parquet/.csv or molecules_with_series.csv from clustering")

    # Output
    parser.add_argument("-o", "--output-dir", default="./rgroup_output",
                        help="Output directory for R-group results (default: ./rgroup_output)")

    parser.add_argument("--output-format", default="parquet",
                        choices=["parquet", "csv"],
                        help="Output file format (default: parquet)")

    # Options
    parser.add_argument("--min-occurrence", type=int, default=1,
                        help="Minimum occurrence count to include R-group in summary (default: 1)")

    parser.add_argument("--n-jobs", type=int, default=8,
                        help="Number of parallel jobs for R-group decomposition (default: 8, use 1 to disable)")

    parser.add_argument("--smiles-col", default=None,
                        help="SMILES column name in molecules file (auto-detected if not provided)")

    # Network analysis
    parser.add_argument("--analyze-network", action="store_true",
                        help="Run R-group co-occurrence network analysis after extraction")
    parser.add_argument("--min-edge-occurrence", type=int, default=1,
                        help="Minimum edge occurrence count in network (default: 1)")
    parser.add_argument("--community-resolution", type=float, default=1.0,
                        help="Louvain community resolution (default: 1.0)")
    parser.add_argument("--max-gaps", type=int, default=1000,
                        help="Maximum number of network gaps to report (default: 1000)")
    parser.add_argument("--min-gap-score", type=float, default=0.1,
                        help="Minimum gap score threshold (default: 0.1)")

    return parser


def load_inputs(args):
    """Load and normalise the series and molecules tables.

    :param args: Parsed command-line arguments
    :return: Tuple of (series_df, molecules_df)
    """
    series_path = Path(args.series)
    molecules_path = Path(args.molecules)

    if not series_path.exists():
        raise FileNotFoundError(f"Series file not found: {args.series}")
    if not molecules_path.exists():
        raise FileNotFoundError(f"Molecules file not found: {args.molecules}")

    print(f"Loading series from {args.series}...")
    series_df = _read_table(series_path)
    print(f"Loaded {len(series_df)} chemical series")

    print(f"\nLoading molecules from {args.molecules}...")
    molecules_df = _read_table(molecules_path)
    print(f"Loaded {len(molecules_df)} molecules")

    # Parse list columns if stored as strings (CSV only)
    _parse_list_column(molecules_df, 'mcs_cluster_ids')
    _parse_list_column(series_df, 'mcs_mol_ids')

    return series_df, molecules_df


def _read_table(path):
    """Read a parquet or CSV table, chosen by file extension."""
    if path.suffix == '.parquet':
        return pd.read_parquet(path)
    return pd.read_csv(path)


def _parse_list_column(df, column):
    """Convert a string-encoded list column back to real lists, in place."""
    if column in df.columns:
        df[column] = df[column].apply(
            lambda x: ast.literal_eval(x) if isinstance(x, str) and x.startswith('[') else x
        )


def save_outputs(args, output_dir, rgroup_summary, rgroups_by_series, transformation_df):
    """Write the summary, per-series and transformation files.

    :return: The possibly filtered rgroup_summary
    """
    # Filter by minimum occurrence
    if args.min_occurrence > 1:
        print(f"\nFiltering R-groups with occurrence >= {args.min_occurrence}")
        rgroup_summary = rgroup_summary[
            rgroup_summary['Occurrence_Count'] >= args.min_occurrence
        ].reset_index(drop=True)

    output_ext = f".{args.output_format}"
    summary_file = output_dir / f"rgroup_summary{output_ext}"
    _write_table(rgroup_summary, summary_file, args.output_format)

    print(f"\nR-group summary saved to: {summary_file}")
    print(f"Total unique R-groups: {len(rgroup_summary)}")

    # Save detailed R-groups by series (flat format for both parquet and CSV)
    # Note: incremental saving already wrote rgroups_by_series file if output_dir was provided
    # If not already saved incrementally, save now
    detailed_file = output_dir / f"rgroups_by_series{output_ext}"
    if not detailed_file.exists():
        from src.scora.rgroup import save_rgroups
        print(f"Saving detailed R-groups to flat {args.output_format} format...", flush=True)
        save_rgroups(rgroups_by_series, detailed_file, output_format=args.output_format)
        print(f"Detailed R-groups by series saved to: {detailed_file}")

    # Save transformation results
    if transformation_df is not None and len(transformation_df) > 0:
        transformation_file = output_dir / f"rgroup_transformations{output_ext}"
        _write_table(transformation_df, transformation_file, args.output_format)

        print(f"\nR-group transformations saved to: {transformation_file}")
        print(f"Total unique transformations: {len(transformation_df)}")

    return rgroup_summary


def _write_table(df, path, output_format):
    """Write a table as parquet or CSV."""
    if output_format == "parquet":
        df.to_parquet(path, index=False)
    else:
        df.to_csv(path, index=False)


def print_statistics(rgroup_summary, transformation_df, total_elapsed):
    """Print the closing summary of the extraction."""
    print(f"\n{'='*60}")
    print(f"R-GROUP EXTRACTION COMPLETE ({total_elapsed:.1f}s)")
    print(f"{'='*60}")
    print(f"\nTotal unique R-groups: {len(rgroup_summary)}")
    if len(rgroup_summary) > 0:
        print(f"Most common R-group occurs: {rgroup_summary['Occurrence_Count'].max()} times")
        print(f"Average occurrence per R-group: {rgroup_summary['Occurrence_Count'].mean():.1f}")
        print(f"Median occurrence per R-group: {rgroup_summary['Occurrence_Count'].median():.0f}")

        # Show transformation stats if available
        if 'Transformations' in rgroup_summary.columns:
            print(f"\nR-groups with most transformations: {rgroup_summary['Transformations'].max()}")
            print(f"Average transformations per R-group: {rgroup_summary['Transformations'].mean():.1f}")

        print("\nTop 10 most common R-groups:")
        print(rgroup_summary.head(10).to_string(index=False))

    # Add transformation statistics
    if transformation_df is not None and len(transformation_df) > 0:
        print("\n=== Transformation Statistics ===")
        print(f"Total unique transformations: {len(transformation_df)}")
        print(f"Most common transformation occurs: {transformation_df['occurrence_count'].max()} times")
        print(f"Average occurrence per transformation: {transformation_df['occurrence_count'].mean():.1f}")

        print("\nTop 10 most common transformations:")
        print(transformation_df.head(10).to_string(index=False))


def main():
    args = build_parser().parse_args()

    total_start = time.time()

    series_df, molecules_df = load_inputs(args)

    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    print(f"\nOutput directory: {output_dir}")

    # Extract R-groups (with incremental saving to output_dir)
    print("\nExtracting R-groups from chemical series...")
    rgroup_summary, rgroups_by_series, transformation_df = collect_rgroups_from_clustering(
        series_df,
        molecules_df,
        collect_transformation=True,
        n_jobs=args.n_jobs,
        output_dir=str(output_dir),
        output_format=args.output_format
    )

    rgroup_summary = save_outputs(args, output_dir, rgroup_summary,
                                  rgroups_by_series, transformation_df)

    # Network analysis (if requested)
    if args.analyze_network:
        if transformation_df is not None and len(transformation_df) > 0:
            from src.scora.network import analyze_rgroup_network
            analyze_rgroup_network(
                transformation_df=transformation_df,
                rgroup_summary_df=rgroup_summary,
                output_dir=str(output_dir),
                output_format=args.output_format,
                min_edge_occurrence=args.min_edge_occurrence,
                community_resolution=args.community_resolution,
                max_gaps=args.max_gaps,
                min_gap_score=args.min_gap_score,
                n_jobs=args.n_jobs,
                verbose=True,
            )
        else:
            print("\nWarning: No transformation data available for network analysis.")

    print_statistics(rgroup_summary, transformation_df, time.time() - total_start)


if __name__ == "__main__":
    main()
