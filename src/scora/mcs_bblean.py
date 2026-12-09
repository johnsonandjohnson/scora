"""
Hybrid BitBIRCH-Hierarchical MCS Clustering Algorithm

This module combines BitBIRCH clustering (O(N) complexity) with hierarchical clustering
(O(N²) complexity) strategically to identify Maximum Common Substructure (MCS) patterns
in large molecular datasets.

Key innovations:
1. Uses BitBIRCH for initial large-scale clustering (O(N))
2. Applies hierarchical clustering only for small, targeted subsets (O(n²) where n << N)
3. Handles large leaf clusters with re-clustering
4. Provides hierarchical fallback when direct MCS fails

See SOLUTION_EXPLANATION.md for detailed algorithm description.
"""

from dataclasses import dataclass

import pandas as pd
import numpy as np
from typing import List, Dict, Tuple, Optional
import bblean
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator, MolFromSmiles, SanitizeFlags, SanitizeMol
from sklearn.cluster import AgglomerativeClustering
from numpy.typing import NDArray

# Import MCS functions from the original mcs.py
from .mcs import mcs_from_mollist, calc_size_and_assignment, determine_relevant_mcs
from .params import MCSParams


def _get_generator(kind: str, n_features: int):
    """Return the RDKit fingerprint generator for a fingerprint kind.

    Replicates bblean._get_generator.
    """
    generators = {
        'rdkit': lambda: rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=n_features),
        'ecfp4': lambda: rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=n_features),
        'ecfp6': lambda: rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=n_features),
    }
    if kind not in generators:
        raise ValueError(f"Unknown kind {kind}. Should be one of 'rdkit|ecfp4|ecfp6'")
    return generators[kind]()


def _get_sanitize_flags(sanitize: str):
    """Return the RDKit sanitization flags for a sanitization mode.

    Replicates bblean._get_sanitize_flags.
    """
    if sanitize == "all":
        return SanitizeFlags.SANITIZE_ALL
    if sanitize == "minimal":
        return SanitizeFlags.SANITIZE_CLEANUP | SanitizeFlags.SANITIZE_SYMMRINGS
    raise ValueError("Unknown 'sanitize', must be one of 'all', 'minimal'")


def fps_from_smiles_with_mols(
    smiles: List[str],
    kind: str = 'ecfp4',
    n_features: int = 2048,
    sanitize: str = 'all',
    skip_invalid: bool = False,
    pack: bool = True,
) -> Tuple[NDArray[np.uint8], List[Chem.Mol]]:
    """
    Generate packed fingerprints and mol objects from SMILES strings in a single pass.

    This is more efficient than calling fps_from_smiles() and smi2mol() separately
    because it avoids parsing and sanitizing molecules twice.

    Args:
        smiles: List of SMILES strings
        kind: Fingerprint type ('ecfp4', 'ecfp6', 'rdkit')
        n_features: Number of bits in fingerprint (default: 2048)
        sanitize: Sanitization mode ('all' or 'minimal')
        skip_invalid: If True, skip invalid molecules; if False, raise error
        pack: If True, pack fingerprints to uint8 (8x compression)

    Returns:
        Tuple of (packed_fingerprints, mol_objects):
        - packed_fingerprints: np.ndarray of packed fingerprints
        - mol_objects: List of RDKit Mol objects (aligned with fingerprints)

    Note:
        This function reuses bblean's logic but also returns mol objects.
        Invalid molecules are excluded from both outputs if skip_invalid=True.
    """
    if n_features < 1 or n_features % 8 != 0:
        raise ValueError("n_features must be a multiple of 8, and greater than 0")

    fpg = _get_generator(kind, n_features)
    sanitize_flags = _get_sanitize_flags(sanitize)

    # Pre-allocate arrays
    fps = np.empty((len(smiles), n_features), dtype=np.uint8)
    mols = []
    invalid_idxs = []

    # Generate fingerprints and collect mol objects
    for i, smi in enumerate(smiles):
        mol = MolFromSmiles(smi, sanitize=False)
        if mol is None:
            if not skip_invalid:
                raise ValueError(f"Unable to parse smiles {smi}")
            invalid_idxs.append(i)
            continue

        try:
            SanitizeMol(mol, sanitizeOps=sanitize_flags)
            fps[i, :] = fpg.GetFingerprintAsNumPy(mol)
            mols.append(mol)  # Store mol object
        except Exception:
            if not skip_invalid:
                raise
            invalid_idxs.append(i)

    # Remove invalid entries
    if invalid_idxs:
        fps = np.delete(fps, invalid_idxs, axis=0)

    # Pack fingerprints if requested
    if pack:
        fps = bblean.pack_fingerprints(fps)

    return fps, mols

def build_bb_assignments(tree: bblean.BitBirch, smi_list: List[str]) -> pd.DataFrame:
    """
    Build molecule-to-cluster assignment DataFrame from BitBIRCH tree.

    Each molecule is assigned to exactly one leaf cluster (the finest granularity).

    Args:
        tree: Fitted BitBirch tree
        smi_list: List of SMILES strings

    Returns:
        DataFrame with columns:
        - compound_idx: Original molecule index
        - smiles: SMILES string
        - bb_cluster_id: BitBIRCH cluster ID (leaf cluster ID)
    """
    if not tree.is_init:
        raise ValueError("BitBirch tree must be fitted before building assignments")

    assignments = []
    cluster_id = 0

    def traverse_node(node):
        nonlocal cluster_id
        for subcluster in node._subclusters:
            current_cluster_id = cluster_id
            cluster_id += 1

            is_leaf = subcluster.child is None

            # Only collect assignments from leaf clusters to avoid duplicates
            if is_leaf:
                for mol_idx in subcluster.mol_indices:
                    assignments.append({
                        'compound_idx': mol_idx,
                        'smiles': smi_list[mol_idx].strip(),
                        'bb_cluster_id': current_cluster_id
                    })
            else:
                # Continue traversing to find leaves
                traverse_node(subcluster.child)

    traverse_node(tree._root)

    return pd.DataFrame(assignments).sort_values('compound_idx').reset_index(drop=True)


def apply_hierarchical_clustering(
    mol_indices: List[int],
    mols: List[Chem.Mol],
    fps_packed: np.ndarray,
    min_cluster_size: int = 5,
    max_cluster_size: int = 100,
    params: Optional[MCSParams] = None
) -> List[Dict]:
    """
    Apply hierarchical clustering to a subset of molecules.

    This is used as a fallback when:
    1. Direct MCS fails on a valid-sized leaf cluster
    2. A large leaf cluster is below hierarchical_threshold

    Args:
        mol_indices: List of molecule indices to cluster
        mols: Full list of RDKit Mol objects
        fps_packed: Full packed fingerprints array
        min_cluster_size: Minimum cluster size for MCS
        max_cluster_size: Maximum cluster size for MCS
        params: MCSParams with the MCS settings

    Returns:
        List of dictionaries with MCS results:
        - SMARTS: SMARTS pattern
        - bb_mcs_mol_ids: Original molecule indices from BitBIRCH clustering
        - method: 'mcs_hierarchical'
        - node_id: Hierarchical node ID
    """
    if params is None:
        params = MCSParams(complete_rings_only=True)

    n_mols = len(mol_indices)

    if n_mols < min_cluster_size:
        return []

    # Unpack fingerprints for this subset
    fps_subset_packed = fps_packed[mol_indices]
    fps_subset = bblean.unpack_fingerprints(fps_subset_packed)

    # Calculate distance matrix
    from rdkit.Chem import DataStructs
    nfps = len(fps_subset)
    distances = np.zeros((nfps, nfps))

    # Convert unpacked fingerprints to RDKit ExplicitBitVect for Tanimoto calculation
    from rdkit import DataStructs as ds
    fp_size = fps_subset.shape[1]
    fps_bitvect = []
    for fp in fps_subset:
        bv = ds.ExplicitBitVect(fp_size)
        on_bits = np.nonzero(fp == 1)[0].tolist()
        bv.SetBitsFromList(on_bits)
        fps_bitvect.append(bv)

    for i in range(1, nfps):
        dist = DataStructs.BulkTanimotoSimilarity(fps_bitvect[i], fps_bitvect[:i], returnDistance=True)
        distances[i, :i] = dist
        distances[:i, i] = dist

    # Apply UPGMA clustering
    cluster = AgglomerativeClustering(
        n_clusters=2,
        compute_full_tree=True,
        metric='precomputed',
        linkage='average'
    )
    cluster.fit(distances)

    # Get cluster assignments
    mols_subset = [mols[i] for i in mol_indices]
    n_data = len(mols_subset)
    _, mol_dict = calc_size_and_assignment(cluster.children_, n_data)

    # Find MCS for valid clusters
    mcs_dict = determine_relevant_mcs(
        n_data=n_data,
        children=cluster.children_,
        mol_dict=mol_dict,
        moldata=mols_subset,
        min_cluster_size=min_cluster_size,
        max_cluster_size=max_cluster_size,
        subseries=False,  # Don't search for sub-series in hierarchical fallback
        params=params
    )

    # Convert to result format
    results = []
    for node_id, smarts in mcs_dict.items():
        # Map back to original indices
        original_indices = [mol_indices[i] for i in mol_dict[node_id]]

        # Validate cluster size (defensive check)
        if len(original_indices) >= min_cluster_size:
            results.append({
                'SMARTS': smarts,
                'bb_mcs_mol_ids': original_indices,  # Molecule indices from BitBIRCH clustering
                'method': 'mcs_hierarchical',
                'node_id': f'h_{node_id}'
            })

    return results


def recluster_large_leaf(
    mol_indices: List[int],
    mols: List[Chem.Mol],
    fps_packed_full: np.ndarray,
    current_threshold: float,
    branching_factor: int,
    threshold_increment: float,
    min_cluster_size: int,
    max_cluster_size: int,
    hierarchical_threshold: int,
    params: MCSParams,
    depth: int = 0
) -> List[Dict]:
    """
    Re-cluster a large leaf cluster with stricter BitBIRCH threshold.

    Used when a leaf cluster exceeds hierarchical_threshold and cannot be
    efficiently processed with hierarchical clustering.

    Args:
        mol_indices: Molecule indices in the large cluster (in original dataset coordinates)
        mols: Full list of RDKit Mol objects
        fps_packed_full: Full packed fingerprints array (original dataset)
        current_threshold: Current BitBIRCH threshold
        branching_factor: BitBIRCH branching factor
        threshold_increment: Amount to increase threshold
        min_cluster_size: Minimum cluster size for MCS
        max_cluster_size: Maximum cluster size for MCS
        hierarchical_threshold: Max size for hierarchical fallback
        params: MCSParams with the MCS settings
        depth: Recursion depth (for node ID generation)

    Returns:
        List of MCS result dictionaries
    """
    # Extract fingerprints for this subset using original indices
    fps_subset = fps_packed_full[mol_indices]

    # Create new BitBIRCH tree with stricter threshold
    new_threshold = current_threshold + threshold_increment
    subtree = bblean.BitBirch(
        threshold=new_threshold,
        branching_factor=branching_factor
    )
    subtree.fit(fps_subset)

    # Recursively traverse the new tree
    results = traverse_tree_hybrid(
        tree=subtree,
        mols=mols,
        fps_packed_full=fps_packed_full,  # Always use full array
        mol_index_mapping=mol_indices,  # Map back to original indices
        min_cluster_size=min_cluster_size,
        max_cluster_size=max_cluster_size,
        hierarchical_threshold=hierarchical_threshold,
        bb_threshold_increment=threshold_increment,
        allow_subseries=False,
        params=params,
        node_id_prefix=f'r{depth}_',
        depth=depth + 1
    )

    return results


@dataclass
class _TraversalContext:
    """Settings shared by the hybrid traversal helpers.

    traverse_tree_hybrid() previously held these in closures, but a nested
    function's branches count toward its parent's cognitive complexity, so the
    helpers are module-level and receive this object instead.
    """

    tree: 'bblean.BitBirch'
    mols: List[Chem.Mol]
    fps_packed_full: np.ndarray
    mol_index_mapping: Optional[List[int]]
    min_cluster_size: int
    max_cluster_size: int
    hierarchical_threshold: int
    bb_threshold_increment: float
    allow_subseries: bool
    params: MCSParams

    def original_ids(self, mol_indices):
        """Map local indices to original ones for a re-clustered subtree."""
        if self.mol_index_mapping is None:
            return mol_indices
        return [self.mol_index_mapping[i] for i in mol_indices]


def _record_hierarchical_results(results, hierarchical_results, node_id,
                                current_depth, is_leaf):
    """Append hierarchical-fallback series to the running result list."""
    for hr in hierarchical_results:
        results.append({
            'cluster_id': len(results),
            'SMARTS': hr['SMARTS'],
            'bb_node_id': f"{node_id}_{hr['node_id']}",
            'cluster_size': len(hr['bb_mcs_mol_ids']),
            'bb_depth': current_depth,
            'is_leaf': is_leaf,
            'method': 'mcs_hierarchical',
            'bb_mcs_mol_ids': hr['bb_mcs_mol_ids']  # Molecule indices from BitBIRCH clustering
        })


def _record_recluster_results(results, recluster_results):
    """Append re-clustered series to the running result list."""
    for rr in recluster_results:
        rr['method'] = 'mcs_re_bitbirch'
        rr['cluster_id'] = len(results)
        results.append(rr)


def _run_hierarchical_fallback(ctx, results, mol_ids, node_id, current_depth, is_leaf):
    """Hierarchical clustering on one cluster, appending each series found."""
    _record_hierarchical_results(results, apply_hierarchical_clustering(
        mol_indices=mol_ids,
        mols=ctx.mols,
        fps_packed=ctx.fps_packed_full,
        min_cluster_size=ctx.min_cluster_size,
        max_cluster_size=ctx.max_cluster_size,
        params=ctx.params
    ), node_id, current_depth, is_leaf)


def _handle_large_cluster(ctx, results, mol_ids, node_id, n_mols, current_depth, is_leaf):
    """Handle a cluster above max_cluster_size.

    :return: True if the caller should traverse this subcluster's children.
    """
    if not is_leaf:
        return True  # Not a leaf - can traverse children

    if n_mols <= ctx.hierarchical_threshold:
        # LEAF NODE SPECIAL HANDLING: use hierarchical clustering
        _run_hierarchical_fallback(ctx, results, mol_ids, node_id, current_depth, is_leaf)
    else:
        # Re-cluster with stricter BitBIRCH threshold
        _record_recluster_results(results, recluster_large_leaf(
            mol_indices=mol_ids,
            mols=ctx.mols,
            fps_packed_full=ctx.fps_packed_full,  # Always use full array
            current_threshold=ctx.tree.threshold,
            branching_factor=ctx.tree.branching_factor,
            threshold_increment=ctx.bb_threshold_increment,
            min_cluster_size=ctx.min_cluster_size,
            max_cluster_size=ctx.max_cluster_size,
            hierarchical_threshold=ctx.hierarchical_threshold,
            params=ctx.params,
            depth=current_depth + 1
        ))
    return False


def _visit_subcluster(ctx, results, subcluster, node_id, current_depth):
    """Classify one subcluster and act on it.

    :return: True to traverse this subcluster's children, else False.
    """
    n_mols = subcluster.n_samples
    is_leaf = subcluster.child is None
    mol_ids = ctx.original_ids(subcluster.mol_indices)

    # SIZE CHECK: Skip if too small
    if n_mols < ctx.min_cluster_size:
        return False

    # LARGE CLUSTER HANDLING
    if n_mols > ctx.max_cluster_size:
        return _handle_large_cluster(ctx, results, mol_ids, node_id, n_mols,
                                     current_depth, is_leaf)

    # MCS DETECTION: Try direct MCS if within size constraints
    smarts = mcs_from_mollist([ctx.mols[i] for i in mol_ids], ctx.params)
    if smarts:
        # Found valid MCS
        results.append({
            'cluster_id': len(results),
            'SMARTS': smarts,
            'bb_node_id': node_id,
            'cluster_size': n_mols,
            'bb_depth': current_depth,
            'is_leaf': is_leaf,
            'method': 'mcs_direct',
            'bb_mcs_mol_ids': mol_ids  # Molecule indices from BitBIRCH clustering
        })
        # Don't traverse children unless sub-series are wanted
        return ctx.allow_subseries and not is_leaf

    # HIERARCHICAL FALLBACK: MCS failed on valid-sized leaf
    # the check is not strictly necessary as max_cluster_size <= hierarchical_threshold, but ensures we only apply hierarchical clustering to manageable cluster sizes
    if is_leaf and n_mols <= ctx.hierarchical_threshold:
        _run_hierarchical_fallback(ctx, results, mol_ids, node_id, current_depth, is_leaf)
        return False  # Stop traversing this branch

    # Continue traversing if has children and meets size constraints
    return not is_leaf


def traverse_tree_hybrid(
    tree: bblean.BitBirch,
    mols: List[Chem.Mol],
    fps_packed_full: np.ndarray,
    mol_index_mapping: Optional[List[int]] = None,
    min_cluster_size: int = 5,
    max_cluster_size: int = 100,
    hierarchical_threshold: int = 1000,
    bb_threshold_increment: float = 0.1,
    allow_subseries: bool = False,
    params: Optional[MCSParams] = None,
    node_id_prefix: str = '',
    depth: int = 0
) -> List[Dict]:
    """
    Traverse BitBIRCH tree with hierarchical fallback for MCS detection.

    This is the core function implementing the hybrid algorithm. It:
    1. Traverses the BitBIRCH tree top-down
    2. Attempts direct MCS on valid-sized clusters
    3. Falls back to hierarchical clustering when appropriate
    4. Re-clusters large leaf nodes with stricter thresholds

    Args:
        tree: Fitted BitBirch tree
        mols: List of RDKit Mol objects
        fps_packed_full: Full packed fingerprints array (original dataset)
        mol_index_mapping: Maps local indices to original indices (for re-clustered subtrees)
        min_cluster_size: Minimum cluster size for MCS
        max_cluster_size: Maximum cluster size for MCS
        hierarchical_threshold: Maximum size for hierarchical clustering fallback
        bb_threshold_increment: Threshold increase for re-clustering
        allow_subseries: Whether to find sub-series within identified series
        params: MCSParams with the MCS settings
        node_id_prefix: Prefix for node IDs (used in recursion)
        depth: Tree depth (used for node ID generation)

    Returns:
        List of dictionaries with MCS results containing:
        - cluster_id: Sequential cluster ID
        - SMARTS: SMARTS pattern
        - bb_node_id: BitBIRCH node identifier
        - cluster_size: Number of molecules in cluster
        - bb_depth: Depth in BitBIRCH tree
        - is_leaf: Whether from leaf cluster
        - method: 'mcs_direct' | 'mcs_hierarchical' | 'mcs_re_bitbirch'
        - bb_mcs_mol_ids: List of molecule indices from BitBIRCH clustering
    """
    if params is None:
        params = MCSParams(complete_rings_only=True)

    if not tree.is_init:
        raise ValueError("BitBirch tree must be fitted before traversing")

    results = []
    node_counter = [0]

    ctx = _TraversalContext(
        tree=tree,
        mols=mols,
        fps_packed_full=fps_packed_full,
        mol_index_mapping=mol_index_mapping,
        min_cluster_size=min_cluster_size,
        max_cluster_size=max_cluster_size,
        hierarchical_threshold=hierarchical_threshold,
        bb_threshold_increment=bb_threshold_increment,
        allow_subseries=allow_subseries,
        params=params,
    )

    def traverse_node(node, current_depth):
        """Recursively traverse the tree from a node"""
        for subcluster in node._subclusters:
            node_id = f"{node_id_prefix}{node_counter[0]}"
            node_counter[0] += 1

            if _visit_subcluster(ctx, results, subcluster, node_id, current_depth):
                traverse_node(subcluster.child, current_depth + 1)

    # Start traversal from root
    traverse_node(tree._root, depth)

    return results


def clustering_bitbirch_hybrid(
    smi_list: List[str],
    bb_threshold: float = 0.35,
    branching_factor: int = 50,
    min_cluster_size: int = 5,
    max_cluster_size: int = 100,
    hierarchical_threshold: int = 1000,
    bb_threshold_increment: float = 0.1,
    allow_subseries: bool = False,
    params: Optional[MCSParams] = None
) -> Tuple[pd.DataFrame, pd.DataFrame, bblean.BitBirch]:
    """
    Hybrid BitBIRCH-Hierarchical MCS clustering for large molecular datasets.

    This function combines the scalability of BitBIRCH (O(N)) with the precision
    of hierarchical clustering (O(N²)) by using each method where it's most effective:
    - BitBIRCH for initial large-scale clustering
    - Hierarchical clustering only for small, targeted subsets (n ≤ hierarchical_threshold)

    Algorithm phases:
    1. Generate packed fingerprints and fit BitBIRCH tree
    2. Traverse tree top-down with MCS detection
    3. Apply hierarchical fallback when appropriate:
       - When direct MCS fails on valid-sized leaf clusters
       - When large leaf clusters are below hierarchical_threshold
    4. Re-cluster large leaves (> hierarchical_threshold) with stricter BitBIRCH threshold

    Parameters:
        smi_list: List of SMILES strings
        bb_threshold: BitBIRCH clustering threshold (0.3-0.4 for ECFP4, 0.5-0.65 for RDKit FPs)
        branching_factor: Maximum subclusters per BitBIRCH node (default: 50)
        min_cluster_size: Minimum cluster size for MCS calculation (default: 5)
        max_cluster_size: Maximum cluster size for MCS calculation (default: 100)
        hierarchical_threshold: Maximum size for hierarchical clustering fallback (default: 1000)
            - Clusters ≤ this size use hierarchical clustering when needed
            - Clusters > this size are re-clustered with stricter BitBIRCH
        bb_threshold_increment: Amount to increase threshold for re-clustering (default: 0.1)
        allow_subseries: Whether to find sub-series within identified series (default: False)
        params: MCSParams with the MCS settings (default:
            MCSParams(bond='exact', complete_rings_only=True))

    Returns:
        Tuple of (mcs_df, bb_assignments_df, tree):

        mcs_df: DataFrame with MCS results
            - cluster_id: Sequential ID for each identified series
            - SMARTS: SMARTS pattern
            - bb_node_id: BitBIRCH node identifier
            - cluster_size: Number of molecules in cluster
            - bb_depth: Depth in BitBIRCH tree
            - is_leaf: Whether from leaf cluster
            - method: 'mcs_direct' | 'mcs_hierarchical' | 'mcs_re_bitbirch'
            - bb_mcs_mol_ids: List of molecule indices from BitBIRCH clustering (fingerprint-based)

        bb_assignments_df: DataFrame with molecule-to-cluster mapping
            - compound_idx: Original molecule index
            - smiles: SMILES string
            - bb_cluster_id: BitBIRCH cluster ID (leaf cluster assignment)

        tree: Fitted BitBirch tree object

    Example:
        >>> smiles = ["CCO", "CCCO", "CCCCO", "CC(C)O", "CC(C)CO"]
        >>> mcs_df, assignments_df, tree = clustering_bitbirch_hybrid(
        ...     smiles,
        ...     bb_threshold=0.35,
        ...     min_cluster_size=2,
        ...     max_cluster_size=100,
        ...     hierarchical_threshold=1000
        ... )
        >>> print(mcs_df[['cluster_id', 'SMARTS', 'method']])

    See Also:
        SOLUTION_EXPLANATION.md: Detailed algorithm documentation
        mcs.py: Original hierarchical clustering implementation
        mcs_bitbirch.py: BitBIRCH-only implementation
    """
    if params is None:
        params = MCSParams(bond='exact', complete_rings_only=True)

    # PHASE 1: Initial BitBIRCH Clustering
    print(f"Phase 1: Generating fingerprints and molecules for {len(smi_list)} molecules...")

    # Generate packed fingerprints and mol objects in a single pass (more efficient)
    fps_packed, mols = fps_from_smiles_with_mols(smi_list, pack=True, kind='ecfp4')

    print(f"Phase 1: Fitting BitBIRCH tree (threshold={bb_threshold})...")

    # Fit BitBIRCH tree
    tree = bblean.BitBirch(threshold=bb_threshold, branching_factor=branching_factor)
    tree.fit(fps_packed)

    # PHASE 2: Tree Traversal & MCS Detection
    print("Phase 2: Traversing tree and detecting MCS patterns...")

    results = traverse_tree_hybrid(
        tree=tree,
        mols=mols,
        fps_packed_full=fps_packed,
        mol_index_mapping=None,
        min_cluster_size=min_cluster_size,
        max_cluster_size=max_cluster_size,
        hierarchical_threshold=hierarchical_threshold,
        bb_threshold_increment=bb_threshold_increment,
        allow_subseries=allow_subseries,
        params=params
    )

    # PHASE 3: Output Generation
    print("Phase 3: Building output DataFrames...")

    # Build MCS results DataFrame
    if results:
        mcs_df = pd.DataFrame(results)
        # bb_mcs_mol_ids are kept as lists (native support in parquet)
    else:
        # Empty DataFrame with correct schema
        mcs_df = pd.DataFrame(columns=[
            'cluster_id', 'SMARTS', 'bb_node_id', 'cluster_size',
            'bb_depth', 'is_leaf', 'method', 'bb_mcs_mol_ids'
        ])

    # Build BitBIRCH cluster assignments
    bb_assignments_df = build_bb_assignments(tree, smi_list)

    print(f"Complete! Found {len(mcs_df)} chemical series.")
    print(f"  - Direct MCS: {sum(mcs_df['method'] == 'mcs_direct')}")
    print(f"  - Hierarchical fallback: {sum(mcs_df['method'] == 'mcs_hierarchical')}")
    print(f"  - Re-clustered: {sum(mcs_df['method'] == 'mcs_re_bitbirch')}")

    return mcs_df, bb_assignments_df, tree


if __name__ == "__main__":

    smiles_list = bblean.load_smiles("./examples/chembl-33-natural-products-subset.smi", max_num=60000)

    # Run hybrid clustering
    mcs_df, bb_assignments, tree = clustering_bitbirch_hybrid(
        smiles_list,
        bb_threshold=0.35,
        min_cluster_size=10,
        max_cluster_size=100,
        hierarchical_threshold=500,
        allow_subseries=False,
        params=MCSParams(bond='exact', complete_rings_only=True,
                         core_mol_ratio=0.5, population=0.8)
    )

    print("\nMCS Results:")
    print(mcs_df[['cluster_id', 'SMARTS', 'method', 'cluster_size']])
    mcs_df.to_csv('./examples/mcs_results.csv', index=False)
    print("\nBitBIRCH Cluster Assignments (first 10):")
    print(bb_assignments.head(10))
    bb_assignments.to_csv('./examples/bb_assignments.csv',index=False)
