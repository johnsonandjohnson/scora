"""Butina clustering and two-stage MCS workflow for large datasets"""

import numpy as np
import pandas as pd
from tqdm import tqdm
from typing import List, Dict, Tuple
from rdkit import Chem
from rdkit.Chem import DataStructs
from rdkit.ML.Cluster import Butina

from .utils import collect_fps, smi2mol
from .params import MCSParams


def butina_cluster(smi_list, distance_cutoff=0.85, n_jobs=8):
    """
    Perform Butina clustering on a list of SMILES strings.

    Butina clustering is a non-hierarchical clustering algorithm that creates
    clusters such that every cluster member is within a distance threshold
    of the cluster centroid.

    :param smi_list: List of SMILES strings
    :param distance_cutoff: Distance threshold for clustering (default 0.85)
    :param n_jobs: Number of CPU cores for parallel processing
    :return: List of lists, where each inner list contains indices of molecules in a cluster
    """
    # Generate fingerprints
    fps = collect_fps(smi_list, n_jobs=n_jobs)

    # Calculate distance matrix
    nfps = len(fps)
    distance_matrix = []

    for i in range(1, nfps):
        distances = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i], returnDistance=True)
        distance_matrix.extend(distances)

    # Perform Butina clustering
    clusters = Butina.ClusterData(distance_matrix, nfps, distance_cutoff, isDistData=True)

    return clusters


def butina_cluster_with_cutoffs(smi_list, distance_cutoffs=[0.85], n_jobs=8):
    """
    Perform Butina clustering with multiple distance cutoffs.

    Creates a hierarchy of clusters by applying multiple distance thresholds.
    Molecules are assigned to the most stringent (lowest) cutoff where they cluster.

    :param smi_list: List of SMILES strings
    :param distance_cutoffs: List of distance cutoffs to try (from most to least stringent)
    :param n_jobs: Number of CPU cores for parallel processing
    :return: Dictionary mapping each distance cutoff to cluster assignments (array of cluster IDs)
    """
    # Generate fingerprints once
    fps = collect_fps(smi_list, n_jobs=n_jobs)
    nfps = len(fps)

    # Calculate distance matrix once
    distance_matrix = []
    for i in range(1, nfps):
        distances = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i], returnDistance=True)
        distance_matrix.extend(distances)

    # Cluster at each cutoff
    result = {}
    for cutoff in sorted(distance_cutoffs):
        clusters = Butina.ClusterData(distance_matrix, nfps, cutoff, isDistData=True)

        # Convert cluster list to assignment array
        assignments = np.zeros(nfps, dtype=int)
        for cluster_id, cluster_members in enumerate(clusters):
            for member_idx in cluster_members:
                assignments[member_idx] = cluster_id

        result[cutoff] = assignments

    return result


def deduplicate_series_by_smarts(series_list: List[pd.DataFrame]) -> pd.DataFrame:
    """
    Deduplicate series with identical SMARTS patterns across different source clusters.

    When running MCS on multiple Butina clusters independently, the same chemical
    series (scaffold) might be discovered in multiple clusters. This function
    merges duplicate series based on their SMARTS representation.

    :param series_list: List of DataFrames containing series information
    :return: Deduplicated DataFrame with unique series, sorted by size
    """
    if len(series_list) == 0:
        return pd.DataFrame(columns=['mcs_cluster_id', 'SMARTS', 'num_atoms', 'cluster_size'])

    # Combine all series
    combined = pd.concat(series_list, ignore_index=True)

    if len(combined) == 0:
        return combined

    # Deduplicate by SMARTS pattern
    # Keep the first occurrence (usually the largest cluster)
    deduplicated = combined.drop_duplicates(subset=['SMARTS'], keep='first').reset_index(drop=True)

    # Renumber series IDs
    deduplicated['mcs_cluster_id'] = range(len(deduplicated))

    # Sort by number of molecules (descending)
    if 'cluster_size' in deduplicated.columns:
        deduplicated = deduplicated.sort_values('cluster_size', ascending=False).reset_index(drop=True)
        deduplicated['mcs_cluster_id'] = range(len(deduplicated))

    return deduplicated


def _mcs_on_butina_chunk(cluster_id, cluster_assignments, smi_list, min_cluster_size,
                         max_cluster_size, mcs_params, n_jobs, verbose):
    """Run hierarchical MCS on the molecules of one Butina cluster.

    :return: Series DataFrame tagged with butina_cluster_id, or None if the
        chunk is too small, yields no series, or fails.
    """
    from .mcs import clustering  # Import here to avoid circular dependency

    cluster_indices = np.nonzero(cluster_assignments == cluster_id)[0]
    cluster_smiles = [smi_list[i] for i in cluster_indices]

    # Skip small clusters
    if len(cluster_smiles) < min_cluster_size:
        return None

    try:
        series_df, _, _ = clustering(
            cluster_smiles,
            min_cluster_size=min_cluster_size,
            max_cluster_size=max_cluster_size,
            subseries=False,
            calc_intra_distance=False,
            params=mcs_params,
            n_jobs=n_jobs
        )
    except Exception as e:
        if verbose:
            print(f"\nWarning: Failed to process Butina cluster {cluster_id}: {e}")
        return None

    if len(series_df) == 0:
        return None

    # Track which Butina cluster this series came from
    series_df['butina_cluster_id'] = cluster_id
    return series_df


def cluster_two_stage_mcs(
    smi_list: List[str],
    butina_cutoff: float = 0.85,
    min_cluster_size: int = 10,
    max_cluster_size: int = 100,
    core_mol_ratio: float = 0.5,
    population: float = 0.8,
    atom: str = 'any',
    bond: str = 'exact',
    n_jobs: int = 8,
    verbose: bool = True
) -> pd.DataFrame:
    """
    Two-stage clustering workflow for large datasets (10k-100k molecules).

    Stage 1: Fast Butina clustering to divide dataset into manageable chunks
    Stage 2: Hierarchical MCS clustering within each chunk
    Stage 3: Deduplicate series discovered across different chunks

    This approach is faster than direct hierarchical MCS clustering for large datasets
    while still identifying high-quality chemical series.

    :param smi_list: List of SMILES strings
    :param butina_cutoff: Distance threshold for Butina clustering (default 0.85)
    :param min_cluster_size: Minimum molecules per series (default 10)
    :param max_cluster_size: Maximum molecules per series (default 100)
    :param core_mol_ratio: Core must be ≥ this fraction of molecule size (default 0.5)
    :param population: Minimum fraction of molecules meeting core_mol_ratio (default 0.8)
    :param atom: Atom matching mode - 'any' or 'exact' (default 'any')
    :param bond: Bond matching mode - 'any' or 'exact' (default 'exact')
    :param n_jobs: Number of CPU cores for parallel processing (default 8)
    :param verbose: Print progress information (default True)
    :return: DataFrame with columns [mcs_cluster_id, SMARTS, num_atoms, cluster_size, butina_cluster_id]

    Example:
        >>> series_df = cluster_two_stage_mcs(
        ...     smiles_list,
        ...     butina_cutoff=0.85,
        ...     min_cluster_size=10,
        ...     n_jobs=8
        ... )
    """
    # Stage 1: Butina clustering to create chunks
    if verbose:
        print(f"\n=== Stage 1: Butina Clustering (cutoff={butina_cutoff}) ===")
        print(f"Clustering {len(smi_list):,} molecules...")

    cluster_result = butina_cluster_with_cutoffs(
        smi_list,
        distance_cutoffs=[butina_cutoff],
        n_jobs=n_jobs
    )

    cluster_assignments = cluster_result[butina_cutoff]
    n_butina_clusters = len(set(cluster_assignments))

    if verbose:
        print(f"Created {n_butina_clusters:,} Butina clusters")

    # Stage 2: Run MCS on each chunk
    if verbose:
        print("\n=== Stage 2: MCS Clustering on Each Butina cluster ===")

    # Historical behaviour of this stage: ringMatchesRingOnly and
    # completeRingsOnly were both hard-coded True in the clustering() call.
    mcs_params = MCSParams(atom=atom, bond=bond, complete_rings_only=True,
                           core_mol_ratio=core_mol_ratio, population=population)

    all_series = []
    clusters = sorted(set(cluster_assignments))

    iterator = clusters
    if verbose:
        iterator = tqdm(clusters, desc="Processing Butina clusters")

    for cluster_id in iterator:
        chunk_series = _mcs_on_butina_chunk(
            cluster_id, cluster_assignments, smi_list, min_cluster_size,
            max_cluster_size, mcs_params, n_jobs, verbose)
        if chunk_series is not None:
            all_series.append(chunk_series)

    # Stage 3: Deduplicate series across chunks
    if verbose:
        print("\n=== Stage 3: Deduplication ===")

    if len(all_series) == 0:
        if verbose:
            print("Warning: No series found")
        return pd.DataFrame(columns=['mcs_cluster_id', 'SMARTS', 'num_atoms', 'cluster_size', 'butina_cluster_id'])

    combined_series = deduplicate_series_by_smarts(all_series)

    if verbose:
        print(f"Found {sum(len(s) for s in all_series):,} series before deduplication")
        print(f"Found {len(combined_series):,} unique series after deduplication")

    return combined_series
