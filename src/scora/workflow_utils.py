"""Workflow utilities for method selection and DataFrame building"""

import sys
import pandas as pd
from typing import Dict, List, Any, Optional


def select_method_with_validation(
    method: str,
    n_molecules: int,
    force: bool = False
) -> str:
    """
    Validate method selection and provide warnings for suboptimal choices.

    :param method: Selected clustering method ('hierarchical', 'two-stage', or 'hybrid')
    :param n_molecules: Number of molecules in dataset
    :param force: Skip warnings if True
    :return: Validated method name
    :raises SystemExit: If user declines to proceed with suboptimal method
    """
    valid_methods = ['hierarchical', 'two-stage', 'hybrid']

    if method not in valid_methods:
        raise ValueError(
            f"Invalid method: '{method}'. "
            f"Valid methods: {', '.join(valid_methods)}"
        )

    # Warning for hierarchical with large datasets
    if method == 'hierarchical' and n_molecules > 10000 and not force:
        print(f"\n{'='*60}")
        print(f"⚠️  WARNING: Using hierarchical method with {n_molecules:,} molecules")
        print(f"{'='*60}")
        print("The hierarchical method has O(n²) complexity and may be very slow")
        print("for datasets larger than 10,000 molecules.")
        print()
        print("Recommended alternatives:")
        print("  • --method two-stage   (for 10k-100k molecules)")
        print("  • --method hybrid      (for >100k molecules)")
        print()
        print("Add --force flag to skip this warning.")
        print(f"{'='*60}\n")

        try:
            response = input("Do you want to continue anyway? [y/N]: ")
            if response.lower() not in ['y', 'yes']:
                print("\nAborting. Please choose a different method or add --force flag.")
                sys.exit(1)
        except (EOFError, KeyboardInterrupt):
            print("\n\nAborting.")
            sys.exit(1)

    # Info for two-stage with small datasets
    if method == 'two-stage' and n_molecules < 5000 and not force:
        print(f"\nℹ️  INFO: Using two-stage method with only {n_molecules:,} molecules")
        print("   The 'hierarchical' method may be simpler and faster for small datasets.")
        print("   (Two-stage adds Butina pre-clustering overhead)\n")

    # Info for hybrid with small datasets
    if method == 'hybrid' and n_molecules < 10000 and not force:
        print(f"\nℹ️  INFO: Using hybrid method with only {n_molecules:,} molecules")
        print("   The 'hierarchical' method may be simpler for datasets < 10k molecules.\n")

    return method


def build_compounds_dataframe(
    input_df: pd.DataFrame,
    assignments_df: pd.DataFrame,
    bb_assignments: Optional[pd.DataFrame] = None,
    method: str = 'hierarchical'
) -> pd.DataFrame:
    """
    Build standardized compounds output DataFrame.

    Output columns:
        - scora_cmpd_id: Compound identifier
        - SMILES: SMILES string
        - mcs_cluster_ids: List of matched cluster IDs
        - num_cluster_matched: Count of matched clusters
        - bb_cluster_id: (hybrid only) BitBIRCH cluster assignment

    :param input_df: Original input DataFrame with SMILES and ID columns
    :param assignments_df: DataFrame from assign_mols_to_series_optimized
    :param bb_assignments: Optional BitBIRCH assignments (hybrid method only)
    :param method: Clustering method used
    :return: Standardized compounds DataFrame
    """
    compounds_df = input_df.copy()

    # Aggregate assignments: molecule -> list of clusters
    if len(assignments_df) > 0:
        # Group by compound_idx to get list of clusters for each molecule
        mol_to_clusters = assignments_df.groupby('compound_idx')['MCS_Series'].apply(list).to_dict()

        compounds_df['mcs_cluster_ids'] = compounds_df.index.map(
            lambda idx: mol_to_clusters.get(idx, [])
        )
        compounds_df['num_cluster_matched'] = compounds_df['mcs_cluster_ids'].apply(len)
    else:
        compounds_df['mcs_cluster_ids'] = [[] for _ in range(len(compounds_df))]
        compounds_df['num_cluster_matched'] = 0

    # Add BitBIRCH cluster if hybrid method
    if method == 'hybrid' and bb_assignments is not None:
        bb_map = bb_assignments.set_index('compound_idx')['bb_cluster_id'].to_dict()
        compounds_df['bb_cluster_id'] = compounds_df.index.map(
            lambda idx: bb_map.get(idx, None)
        )

    return compounds_df


def build_clusters_dataframe(
    series_df: pd.DataFrame,
    series_mol_map: Dict[Any, List[int]],
    rgroups_data: Optional[Dict] = None,
    method: str = 'hierarchical'
) -> pd.DataFrame:
    """
    Build standardized clusters output DataFrame.

    Output columns:
        - mcs_cluster_id: Cluster identifier
        - SMARTS: SMARTS pattern
        - mcs_mol_ids: List of molecule indices from SMARTS re-matching (structure-based)
        - cluster_size: Number of molecules (from mcs_mol_ids)
        - num_atoms: Number of atoms in core
        - method: Discovery method
        - butina_cluster_id: (two-stage only) Originating Butina cluster
        - bb_mcs_mol_ids: (hybrid only) Molecules from BitBIRCH clustering (fingerprint-based)
        - bb_node_id: (hybrid only) BitBIRCH node identifier
        - bb_depth: (hybrid only) Depth in BitBIRCH tree
        - rgroups: (if extract_rgroups=True) R-group decomposition data

    :param series_df: DataFrame with identified series from clustering
    :param series_mol_map: Dict mapping series_id -> list of molecule indices (from SMARTS re-matching)
    :param rgroups_data: Optional R-group decomposition data
    :param method: Clustering method used
    :return: Standardized clusters DataFrame
    """
    clusters_df = series_df.copy()

    # Handle cluster_id → mcs_cluster_id (for hybrid method)
    if 'cluster_id' in clusters_df.columns and 'mcs_cluster_id' not in clusters_df.columns:
        clusters_df = clusters_df.rename(columns={'cluster_id': 'mcs_cluster_id'})

    # Ensure mcs_cluster_id exists
    if 'mcs_cluster_id' not in clusters_df.columns:
        # Use index as cluster ID
        clusters_df['mcs_cluster_id'] = clusters_df.index

    # Add mcs_mol_ids from SMARTS re-matching (all methods use structure-based matching)
    # For hybrid: bb_mcs_mol_ids contains fingerprint-based clustering, mcs_mol_ids gets SMARTS re-match
    clusters_df['mcs_mol_ids'] = clusters_df['mcs_cluster_id'].map(
        lambda sid: series_mol_map.get(sid, [])
    )

    # Recalculate cluster_size from SMARTS re-matching results
    clusters_df['cluster_size'] = clusters_df['mcs_mol_ids'].apply(len)

    # Ensure num_atoms column exists
    if 'num_atoms' not in clusters_df.columns and 'SMARTS' in clusters_df.columns:
        # Calculate num_atoms from SMARTS if not present
        from rdkit import Chem
        clusters_df['num_atoms'] = clusters_df['SMARTS'].apply(
            lambda s: Chem.MolFromSmarts(s).GetNumAtoms() if Chem.MolFromSmarts(s) else 0
        )

    # Add method column if not present (useful for tracking)
    if 'method' not in clusters_df.columns:
        clusters_df['method'] = method

    # Add R-groups if provided
    if rgroups_data:
        clusters_df['rgroups'] = clusters_df['mcs_cluster_id'].map(
            lambda sid: rgroups_data.get(sid, None)
        )

    # Order columns consistently
    column_order = ['mcs_cluster_id', 'SMARTS', 'mcs_mol_ids', 'cluster_size', 'num_atoms', 'method']

    # Add optional columns that might exist (in preferred order)
    optional_cols = ['butina_cluster_id', 'bb_mcs_mol_ids', 'bb_node_id', 'bb_depth', 'rgroups']
    for col in optional_cols:
        if col in clusters_df.columns:
            column_order.append(col)

    # Reorder columns, keeping any additional ones at the end
    existing_cols = [col for col in column_order if col in clusters_df.columns]
    other_cols = [col for col in clusters_df.columns if col not in existing_cols]
    final_order = existing_cols + other_cols

    clusters_df = clusters_df[final_order]

    return clusters_df


def print_summary_statistics(
    compounds_df: pd.DataFrame,
    clusters_df: pd.DataFrame,
    method: str
):
    """
    Print summary statistics about clustering results.

    :param compounds_df: Compounds DataFrame
    :param clusters_df: Clusters DataFrame
    :param method: Clustering method used
    """
    print(f"\n{'='*60}")
    print(f"CLUSTERING SUMMARY ({method.upper()} METHOD)")
    print(f"{'='*60}")

    # Compound statistics
    n_total = len(compounds_df)
    n_assigned = (compounds_df['num_cluster_matched'] > 0).sum()
    n_unassigned = n_total - n_assigned

    print("\nMolecules:")
    print(f"  Total:                {n_total:,}")
    print(f"  Assigned to clusters: {n_assigned:,} ({100*n_assigned/n_total:.1f}%)")
    print(f"  Unassigned:           {n_unassigned:,} ({100*n_unassigned/n_total:.1f}%)")

    if n_assigned > 0:
        avg_clusters_per_mol = compounds_df[compounds_df['num_cluster_matched'] > 0]['num_cluster_matched'].mean()
        print(f"  Avg clusters/molecule: {avg_clusters_per_mol:.2f}")

    # Cluster statistics
    n_clusters = len(clusters_df)
    print("\nChemical Series:")
    print(f"  Total series found:   {n_clusters:,}")

    if n_clusters > 0:
        avg_size = clusters_df['cluster_size'].mean()
        median_size = clusters_df['cluster_size'].median()
        min_size = clusters_df['cluster_size'].min()
        max_size = clusters_df['cluster_size'].max()

        print(f"  Average size:         {avg_size:.1f} molecules")
        print(f"  Median size:          {median_size:.0f} molecules")
        print(f"  Size range:           {min_size}-{max_size} molecules")

        # Size distribution
        if n_clusters >= 5:
            print("\nSize distribution:")
            bins = [0, 10, 20, 50, 100, float('inf')]
            labels = ['1-9', '10-19', '20-49', '50-99', '100+']

            for i, (low, high) in enumerate(zip(bins[:-1], bins[1:])):
                count = ((clusters_df['cluster_size'] > low) & (clusters_df['cluster_size'] <= high)).sum()
                label = f"  {labels[i]} molecules:".ljust(20)
                print(f"{label}{count:,} series")

    # Method-specific statistics
    if method == 'hybrid' and 'bb_cluster_id' in compounds_df.columns:
        n_bb_clusters = compounds_df['bb_cluster_id'].nunique()
        print("\nBitBIRCH Statistics:")
        print(f"  Initial BB clusters:  {n_bb_clusters:,}")

    print(f"{'='*60}\n")
