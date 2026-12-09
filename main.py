#!/usr/bin/env python3
"""
SCORA: Unified MCS Clustering Workflow

Single entry point for all clustering methods:
- hierarchical: Direct MCS clustering (< 10k molecules)
- two-stage: Butina chunking + MCS (10k-100k molecules)
- hybrid: BitBIRCH + MCS (> 100k molecules)
"""

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, Any, Tuple, Optional, List
import pandas as pd

from src.scora.io import load_molecules, save_clustering_results
from src.scora.workflow_utils import (
    select_method_with_validation,
    build_compounds_dataframe,
    build_clusters_dataframe,
    print_summary_statistics
)
from src.scora import mcs, mcs_butina, mcs_bblean
from src.scora.params import MCSParams
from src.scora.core import assign_mols_to_series_optimized
from src.scora.rgroup import collect_rgroups_from_clustering, filter_rgroup_summary


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line argument parser"""
    parser = argparse.ArgumentParser(
        description='SCORA: Systematic Core and R-group Analysis - MCS Clustering Workflow',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Hierarchical clustering (small dataset < 10k molecules)
  python main.py -i molecules.csv -o output/ --method hierarchical

  # Two-stage clustering (medium dataset 10k-100k molecules)
  python main.py -i molecules.smi -o output/ --method two-stage --butina-cutoff 0.85

  # Hybrid clustering (large dataset > 100k molecules)
  python main.py -i molecules.csv -o output/ --method hybrid --bb-threshold 0.35

  # With R-group extraction
  python main.py -i molecules.csv -o output/ --method two-stage --extract-rgroups

  # Use parameter file
  python main.py -i molecules.csv -o output/ --params config.json

  # CSV output instead of Parquet
  python main.py -i molecules.csv -o output/ --output-format csv
        """
    )

    # Required arguments
    parser.add_argument(
        '-i', '--input',
        required=True,
        help='Input file (.smi, .csv, or .txt with SMILES)'
    )
    parser.add_argument(
        '-o', '--output-dir',
        required=True,
        help='Output directory for results'
    )

    # Method selection
    parser.add_argument(
        '--method',
        default='hierarchical',
        choices=['hierarchical', 'two-stage', 'hybrid'],
        help='Clustering method (default: hierarchical)'
    )
    parser.add_argument(
        '--force',
        action='store_true',
        help='Skip size warnings for method selection'
    )

    # Input options
    parser.add_argument(
        '--smiles-col',
        default=None,
        help='SMILES column name (CSV only, auto-detected if not provided)'
    )
    parser.add_argument(
        '--skip-smiles-validation',
        action='store_true',
        help='Skip SMILES validation (faster but may crash on invalid SMILES)'
    )

    # Output options
    parser.add_argument(
        '--output-format',
        default='parquet',
        choices=['parquet', 'csv'],
        help='Output format (default: parquet)'
    )
    parser.add_argument(
        '--extract-rgroups',
        action='store_true',
        help='Extract R-groups from identified series and save rgroup_summary and rgroup_transformations'
    )
    parser.add_argument(
        '--analyze-network',
        action='store_true',
        help='Run R-group co-occurrence network analysis (implies --extract-rgroups)'
    )

    # Common MCS parameters
    parser.add_argument(
        '--min-cluster-size',
        type=int,
        default=5,
        help='Minimum molecules per series (default: 5)'
    )
    parser.add_argument(
        '--max-cluster-size',
        type=int,
        default=100,
        help='Maximum molecules per series (default: 100)'
    )
    parser.add_argument(
        '--core-mol-ratio',
        type=float,
        default=0.5,
        help='Minimum core-to-molecule ratio for MCS (default: 0.5)'
    )
    parser.add_argument(
        '--population',
        type=float,
        default=0.8,
        help='Minimum fraction of molecules meeting CMR (default: 0.8)'
    )
    parser.add_argument(
        '--cmr-threshold',
        type=float,
        default=0.5,
        help='CMR threshold for assignment phase (default: 0.5)'
    )
    parser.add_argument(
        '--atom-match',
        default='any',
        choices=['any', 'exact'],
        help='Atom matching mode (default: any)'
    )
    parser.add_argument(
        '--bond-match',
        default='exact',
        choices=['any', 'exact'],
        help='Bond matching mode (default: exact)'
    )

    # Method-specific: Hierarchical
    hierarchical = parser.add_argument_group('hierarchical method options')
    hierarchical.add_argument(
        '--subseries',
        action='store_true',
        help='[hierarchical] Find sub-series within series'
    )
    hierarchical.add_argument(
        '--calc-intra-dist',
        action='store_true',
        help='[hierarchical] Calculate intra-cluster distances'
    )

    # Method-specific: Two-stage
    two_stage = parser.add_argument_group('two-stage method options')
    two_stage.add_argument(
        '--butina-cutoff',
        type=float,
        default=0.85,
        help='[two-stage] Butina clustering distance cutoff (default: 0.85)'
    )

    # Method-specific: Hybrid
    hybrid = parser.add_argument_group('hybrid method options')
    hybrid.add_argument(
        '--bb-threshold',
        type=float,
        default=0.35,
        help='[hybrid] BitBIRCH threshold (default: 0.35)'
    )
    hybrid.add_argument(
        '--hierarchical-threshold',
        type=int,
        default=1000,
        help='[hybrid] Max size for hierarchical fallback (default: 1000)'
    )
    hybrid.add_argument(
        '--bb-threshold-increment',
        type=float,
        default=0.1,
        help='[hybrid] Threshold increment for re-clustering (default: 0.1)'
    )
    hybrid.add_argument(
        '--allow-subseries',
        action='store_true',
        help='[hybrid] Allow sub-series identification'
    )
    hybrid.add_argument(
        '--branching-factor',
        type=int,
        default=50,
        help='[hybrid] BitBIRCH branching factor (default: 50)'
    )

    # Performance
    parser.add_argument(
        '--n-jobs',
        '-j',
        type=int,
        default=8,
        help='Number of parallel jobs (default: 8)'
    )
    parser.add_argument(
        '--chunksize',
        type=int,
        default=10000,
        help='Chunk size for batch processing (default: 10000)'
    )

    # R-group parameters
    rgroup = parser.add_argument_group('R-group extraction options')
    rgroup.add_argument(
        '--min-rgroup-occurrence',
        type=int,
        default=2,
        help='Minimum R-group occurrence for summary (default: 2)'
    )

    # Network analysis options
    network = parser.add_argument_group('Network analysis options')
    network.add_argument(
        '--min-edge-occurrence',
        type=int,
        default=1,
        help='Minimum edge occurrence count in network (default: 1)'
    )
    network.add_argument(
        '--community-resolution',
        type=float,
        default=1.0,
        help='Louvain community resolution (higher = more communities, default: 1.0)'
    )
    network.add_argument(
        '--max-gaps',
        type=int,
        default=1000,
        help='Maximum number of network gaps to report (default: 1000)'
    )
    network.add_argument(
        '--min-gap-score',
        type=float,
        default=0.1,
        help='Minimum gap score threshold (default: 0.1)'
    )

    # Config file
    parser.add_argument(
        '--params',
        default=None,
        help='JSON file with parameters (any explicitly given CLI argument '
             'takes precedence over the file)'
    )

    return parser


def parse_args():
    """Parse command-line arguments"""
    parser = build_parser()
    return parser, parser.parse_args()


def flatten_config(config: dict) -> dict:
    """Flatten nested config dict into flat key-value pairs.
    Skips keys starting with '_' (comments/metadata)."""
    flat = {}
    for key, value in config.items():
        if key.startswith('_'):
            continue
        if isinstance(value, dict):
            flat.update(flatten_config(value))
        else:
            flat[key] = value
    return flat


def load_params_from_json(json_path: str) -> Dict[str, Any]:
    """Load parameters from JSON config file.
    Supports both flat and nested formats (nested dicts are flattened)."""
    with open(json_path) as f:
        params = json.load(f)
    return flatten_config(params)


def merge_params(
    args: argparse.Namespace,
    parser: Optional[argparse.ArgumentParser] = None,
    argv: Optional[List[str]] = None
) -> Dict[str, Any]:
    """
    Merge CLI args with JSON params if provided.

    Precedence is CLI > JSON file > argparse defaults: values from the file
    replace the defaults, but any argument the user actually typed on the
    command line wins. Determining which arguments were "actually typed"
    requires re-parsing argv against a defaults-suppressed parser, since
    argparse itself does not record whether a value came from the command
    line or from a default.

    :param args: Parsed arguments
    :param parser: The parser that produced ``args``; if omitted, JSON values
        override all CLI arguments (legacy behaviour)
    :param argv: Argument list to inspect, defaulting to ``sys.argv[1:]``
    :return: Merged parameter dictionary
    """
    params = vars(args).copy()

    # Load JSON params if specified
    if params.get('params'):
        json_params = load_params_from_json(params['params'])

        if parser is not None:
            explicit_keys = find_explicit_args(parser, argv)

            # File values fill in defaults only; explicit CLI args win
            json_params = {
                k: v for k, v in json_params.items() if k not in explicit_keys
            }

        params.update(json_params)

    return params


def find_explicit_args(
    parser: argparse.ArgumentParser,
    argv: Optional[List[str]] = None
) -> set:
    """
    Identify which options were explicitly given on the command line.

    argparse does not record whether a value came from the command line or from
    a default, so argv is re-parsed against a copy of the parser whose defaults
    are all suppressed. Only the options actually typed then appear.

    :param parser: The parser to mirror
    :param argv: Argument list to inspect, defaulting to ``sys.argv[1:]``
    :return: Set of dest names given on the command line
    """
    defaults_suppressed = argparse.ArgumentParser(add_help=False)
    for action in parser._actions:
        if not action.option_strings or action.dest == 'help':
            continue
        if isinstance(action, (argparse._StoreTrueAction,
                               argparse._StoreFalseAction,
                               argparse._StoreConstAction)):
            # Flags: record presence only
            defaults_suppressed.add_argument(
                *action.option_strings,
                dest=action.dest,
                action='store_true',
                default=argparse.SUPPRESS,
            )
        else:
            defaults_suppressed.add_argument(
                *action.option_strings,
                dest=action.dest,
                default=argparse.SUPPRESS,
                required=False,
            )
    explicit, _ = defaults_suppressed.parse_known_args(argv)
    return set(vars(explicit))


def build_mcs_params(params: dict, complete_rings_only: bool = False) -> MCSParams:
    """Bundle the MCS settings from the CLI parameter dict.

    :param params: Parameter dictionary from parse_args/merge_params
    :param complete_rings_only: Value for the MCSParams field of the same name.
        The hierarchical method used False, the hybrid method True.
    :return: MCSParams instance
    """
    return MCSParams(
        atom=params['atom_match'],
        bond=params['bond_match'],
        complete_rings_only=complete_rings_only,
        core_mol_ratio=params['core_mol_ratio'],
        population=params['population'],
    )


def run_hierarchical_clustering(
    smi_list: list,
    params: dict
) -> Tuple[pd.DataFrame, Dict]:
    """
    Run hierarchical MCS clustering.

    :param smi_list: List of SMILES strings
    :param params: Parameter dictionary
    :return: Tuple of (series_df, additional_data)
    """
    print(f"\n{'='*60}")
    print("RUNNING HIERARCHICAL MCS CLUSTERING")
    print(f"{'='*60}\n")

    series_df, _, distance_matrix = mcs.clustering(
        smi_list,
        min_cluster_size=params['min_cluster_size'],
        max_cluster_size=params['max_cluster_size'],
        subseries=params.get('subseries', False),
        calc_intra_distance=params.get('calc_intra_dist', False),
        params=build_mcs_params(params),
        n_jobs=params['n_jobs']
    )

    additional_data = {}
    if distance_matrix is not None:
        # Save distance matrix as additional data
        additional_data['distance_matrix'] = pd.DataFrame(distance_matrix)

    return series_df, additional_data


def run_two_stage_clustering(
    smi_list: list,
    params: dict
) -> Tuple[pd.DataFrame, Dict]:
    """
    Run two-stage Butina + MCS clustering.

    :param smi_list: List of SMILES strings
    :param params: Parameter dictionary
    :return: Tuple of (series_df, additional_data)
    """
    print(f"\n{'='*60}")
    print("RUNNING TWO-STAGE (BUTINA + MCS) CLUSTERING")
    print(f"{'='*60}\n")

    series_df = mcs_butina.cluster_two_stage_mcs(
        smi_list,
        butina_cutoff=params.get('butina_cutoff', 0.85),
        min_cluster_size=params['min_cluster_size'],
        max_cluster_size=params['max_cluster_size'],
        core_mol_ratio=params['core_mol_ratio'],
        population=params['population'],
        atom=params['atom_match'],
        bond=params['bond_match'],
        n_jobs=params['n_jobs'],
        verbose=True
    )

    return series_df, {}


def run_hybrid_clustering(
    smi_list: list,
    params: dict
) -> Tuple[pd.DataFrame, Dict]:
    """
    Run hybrid BitBIRCH + MCS clustering.

    :param smi_list: List of SMILES strings
    :param params: Parameter dictionary
    :return: Tuple of (series_df, additional_data)
    """
    print(f"\n{'='*60}")
    print("RUNNING HYBRID (BITBIRCH + MCS) CLUSTERING")
    print(f"{'='*60}\n")

    series_df, bb_assignments, _ = mcs_bblean.clustering_bitbirch_hybrid(
        smi_list,
        bb_threshold=params.get('bb_threshold', 0.35),
        min_cluster_size=params['min_cluster_size'],
        max_cluster_size=params['max_cluster_size'],
        hierarchical_threshold=params.get('hierarchical_threshold', 1000),
        bb_threshold_increment=params.get('bb_threshold_increment', 0.1),
        branching_factor=params.get('branching_factor', 50),
        allow_subseries=params.get('allow_subseries', False),
        params=build_mcs_params(params, complete_rings_only=True)
    )

    # bb_assignments is kept for internal use (populating bb_cluster_id in compounds)
    # but excluded from being saved as a separate file (see save_clustering_results)
    additional_data = {
        'bitbirch_assignments': bb_assignments
    }

    return series_df, additional_data


def _write_table(df, path, output_format):
    """Write a DataFrame as parquet or CSV."""
    if output_format == 'parquet':
        df.to_parquet(path, index=False)
    else:
        df.to_csv(path, index=False)


def run_rgroup_extraction(params, output_dir, clusters_df, compounds_df, saved_files):
    """
    Extract R-groups from the identified series, then optionally analyse the
    R-group co-occurrence network.

    :param params: Merged parameter dictionary
    :param output_dir: Directory for output files
    :param clusters_df: Identified chemical series
    :param compounds_df: Molecules with their series assignments
    :param saved_files: Dict of written files, extended in place
    """
    print("\n" + "="*60)
    print("EXTRACTING R-GROUPS")
    print("="*60)

    # Extract R-groups (with incremental saving to output_dir)
    output_format = params.get('output_format', 'parquet')
    print("\nExtracting R-groups from chemical series...")
    rgroup_summary, _, transformation_df = collect_rgroups_from_clustering(
        clusters_df,
        compounds_df,
        collect_transformation=True,
        n_jobs=params.get('n_jobs', 8),
        output_dir=str(output_dir),
        output_format=output_format
    )

    # The network keeps every R-group (it prunes by --min-edge-occurrence); dropping
    # nodes here would let transformation edges re-create them without counts.
    saved_summary = filter_rgroup_summary(rgroup_summary, params.get('min_rgroup_occurrence', 1))

    # Save R-group summary
    output_ext = f".{output_format}"
    rgroup_summary_file = output_dir / f"rgroup_summary{output_ext}"
    _write_table(saved_summary, rgroup_summary_file, output_format)

    print(f"R-group summary saved to: {rgroup_summary_file}", flush=True)
    print(f"Total unique R-groups: {len(saved_summary)}", flush=True)

    # rgroups_by_series already saved incrementally by collect_rgroups_from_clustering
    saved_files['rgroup_summary'] = rgroup_summary_file
    saved_files['rgroups_by_series'] = output_dir / f"rgroups_by_series{output_ext}"

    has_transformations = transformation_df is not None and len(transformation_df) > 0
    if has_transformations:
        transformation_file = output_dir / f"rgroup_transformations{output_ext}"
        _write_table(transformation_df, transformation_file, output_format)

        print(f"R-group transformations saved to: {transformation_file}")
        print(f"Total unique transformations: {len(transformation_df)}")

        saved_files['rgroup_transformations'] = transformation_file

    print_rgroup_statistics(saved_summary)

    # Network analysis (if requested)
    if not params.get('analyze_network'):
        return
    if not has_transformations:
        print("\nWarning: No transformation data available for network analysis.")
        return

    from src.scora.network import analyze_rgroup_network
    network_results = analyze_rgroup_network(
        transformation_df=transformation_df,
        rgroup_summary_df=rgroup_summary,
        output_dir=str(output_dir),
        output_format=output_format,
        min_edge_occurrence=params.get('min_edge_occurrence', 1),
        community_resolution=params.get('community_resolution', 1.0),
        max_gaps=params.get('max_gaps', 1000),
        min_gap_score=params.get('min_gap_score', 0.1),
        n_jobs=params.get('n_jobs', 8),
        verbose=True,
    )
    for name in network_results:
        saved_files[name] = output_dir / f"{name}.{output_format}"


def print_rgroup_statistics(rgroup_summary):
    """Print the R-group occurrence and transformation summary."""
    print("\n=== R-group Statistics ===")
    print(f"Total unique R-groups: {len(rgroup_summary)}")
    if len(rgroup_summary) == 0:
        return

    print(f"Most common R-group occurs: {rgroup_summary['Occurrence_Count'].max()} times")
    print(f"Average occurrence per R-group: {rgroup_summary['Occurrence_Count'].mean():.1f}")

    if 'Transformations' in rgroup_summary.columns:
        print(f"\nR-groups with most transformations: {rgroup_summary['Transformations'].max()}")
        print(f"Average transformations per R-group: {rgroup_summary['Transformations'].mean():.1f}")


def main():
    """Main workflow execution"""
    parser, args = parse_args()
    params = merge_params(args, parser)

    # --analyze-network implies --extract-rgroups
    if params.get('analyze_network') and not params.get('extract_rgroups'):
        params['extract_rgroups'] = True

    print(f"\n{'='*60}")
    print("SCORA: Systematic Core and R-group Analysis")
    print(f"{'='*60}\n")

    # Load molecules
    print("Loading molecules...")
    try:
        smi_list, input_df = load_molecules(
            params['input'],
            smiles_col=params.get('smiles_col'),
            smiles_valid_check=not params.get('skip_smiles_validation', False)
        )
    except Exception as e:
        print(f"\nError loading molecules: {e}")
        sys.exit(1)

    # Validate method selection
    method = select_method_with_validation(
        params['method'],
        len(smi_list),
        params.get('force', False)
    )

    # Run clustering
    try:
        if method == 'hierarchical':
            series_df, additional_data = run_hierarchical_clustering(smi_list, params)
        elif method == 'two-stage':
            series_df, additional_data = run_two_stage_clustering(smi_list, params)
        elif method == 'hybrid':
            series_df, additional_data = run_hybrid_clustering(smi_list, params)
        else:
            raise ValueError(f"Unknown method: {method}")

    except Exception as e:
        print(f"\nError during clustering: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

    # Check if any series were found
    if len(series_df) == 0:
        print("\nWarning: No chemical series were identified.")
        print("Consider adjusting parameters:")
        print("  - Decrease --min-cluster-size")
        print("  - Decrease --core-mol-ratio or --population")
        print("  - Increase --max-cluster-size")
        sys.exit(0)

    # Assign molecules to series
    print(f"\n{'='*60}")
    print("ASSIGNING MOLECULES TO SERIES")
    print(f"{'='*60}\n")

    assignments_df, series_mol_map = assign_mols_to_series_optimized(
        smi_list,
        series_df,
        cmr_threshold=params.get('cmr_threshold', 0.5),
        chunksize=params.get('chunksize', 10000),
        n_jobs=params['n_jobs'],
        verbose=True
    )

    # Build output DataFrames
    print("\nBuilding output DataFrames...")

    bb_assignments = additional_data.get('bitbirch_assignments')
    compounds_df = build_compounds_dataframe(
        input_df,
        assignments_df,
        bb_assignments=bb_assignments,
        method=method
    )

    # R-groups are deliberately not embedded in clusters_df: nested per-series
    # dicts stall the parquet writer, so extraction (below) saves them to a
    # separate flat rgroups_by_series file instead.
    clusters_df = build_clusters_dataframe(
        series_df,
        series_mol_map,
        rgroups_data=None,
        method=method
    )

    # Print summary statistics
    print_summary_statistics(compounds_df, clusters_df, method)

    # Save results
    print("Saving results...")
    output_dir = Path(params['output_dir'])
    saved_files = save_clustering_results(
        output_dir,
        compounds_df,
        clusters_df,
        format=params.get('output_format', 'parquet'),
        additional_data=additional_data
    )

    # R-group extraction (if requested)
    if params.get('extract_rgroups'):
        run_rgroup_extraction(params, output_dir, clusters_df, compounds_df, saved_files)

    # Success message
    print(f"\n{'='*60}")
    print("✓ CLUSTERING COMPLETE")
    print(f"{'='*60}")
    print(f"\nResults saved to: {output_dir}")
    print("\nOutput files:")
    for data_type, file_path in saved_files.items():
        print(f"  - {data_type}: {file_path.name}")
    print()


if __name__ == '__main__':
    main()
