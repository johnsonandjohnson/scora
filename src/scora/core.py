"""Functions for assigning molecules to chemical series and R-group analysis"""

import numpy as np
import pandas as pd
from rdkit import Chem
from functools import partial
from collections import defaultdict
from joblib import Parallel, delayed
from tqdm import tqdm
from typing import List, Dict, Tuple, Any, Optional
from .utils import mapper


def mol_has_core(mol, core_mol, cmr_threshold=0.5):
    """
    Check if a molecule contains a core structure with sufficient size ratio.

    :param mol: RDKit Mol object
    :param core_mol: RDKit Mol object (from SMARTS pattern)
    :param cmr_threshold: Core-to-molecule ratio threshold (default 0.5)
    :return: True if molecule has the core and meets ratio threshold
    """
    # Apply ring count adjustments to enforce StrictRingFusion behavior
    # This ensures ring atoms match with the same number of rings as in MCS finding
    params = Chem.AdjustQueryParameters.NoAdjustments()
    params.adjustRingCount = True
    adjusted_core = Chem.AdjustQueryProperties(core_mol, params)

    if mol.HasSubstructMatch(adjusted_core):
        cmr = core_mol.GetNumAtoms() / mol.GetNumHeavyAtoms()
        if cmr >= cmr_threshold:
            return True
    return False


def mols_have_core(mols, core_smarts, cmr_threshold=0.5):
    """
    Check which molecules in a list contain a given core structure.

    :param mols: List of RDKit Mol objects
    :param core_smarts: SMARTS string defining the core
    :param cmr_threshold: Core-to-molecule ratio threshold
    :return: List of boolean values indicating which molecules have the core
    """
    core_mol = Chem.MolFromSmarts(core_smarts)
    if core_mol is None:
        return [False] * len(mols)

    return [mol_has_core(mol, core_mol, cmr_threshold) for mol in mols]


def _match_mol_batch_to_all_cores(
    smi_batch: List[str],
    idx_batch: List[int],
    core_smarts_data: List[Tuple[Any, str, int]],
    cmr_threshold: float
) -> Dict[Any, List[int]]:
    """
    Worker function: match a batch of molecules against ALL cores.

    Molecule-first parallelization — each worker receives SMILES strings (trivial to
    pickle) instead of Mol objects. Cores are parsed and adjusted once per worker
    invocation, not once per (molecule, core) pair.

    :param smi_batch: List of SMILES strings for this batch
    :param idx_batch: Global molecule indices for this batch
    :param core_smarts_data: List of (series_id, smarts_str, n_core_atoms) tuples
    :param cmr_threshold: Core-to-molecule ratio threshold
    :return: Dict mapping series_id -> list of matching molecule indices
    """
    # Parse and adjust ALL cores ONCE per worker (not per molecule)
    params = Chem.AdjustQueryParameters.NoAdjustments()
    params.adjustRingCount = True

    adjusted_cores = []
    for series_id, smarts, n_core_atoms in core_smarts_data:
        core_mol = Chem.MolFromSmarts(smarts)
        if core_mol is None:
            continue
        adjusted = Chem.AdjustQueryProperties(core_mol, params)
        adjusted_cores.append((series_id, adjusted, n_core_atoms))

    # Match each molecule against all cores
    results = defaultdict(list)
    for smi, mol_idx in zip(smi_batch, idx_batch):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        n_heavy = mol.GetNumHeavyAtoms()

        for series_id, adj_core, n_core_atoms in adjusted_cores:
            # Early CMR pre-filter BEFORE expensive substructure match
            if n_core_atoms / n_heavy < cmr_threshold:
                continue
            if mol.HasSubstructMatch(adj_core):
                results[series_id].append(mol_idx)

    return dict(results)


def _prepare_core_metadata(series_df, smarts_col, series_id_col, verbose):
    """Parse each series SMARTS once and keep only picklable metadata.

    :return: List of (series_id, smarts_str, n_core_atoms) tuples
    """
    if verbose:
        print(f"Pre-parsing {len(series_df)} SMARTS patterns...")

    core_smarts_data = []
    for idx, row in series_df.iterrows():
        series_id = row[series_id_col] if series_id_col else idx
        smarts = row[smarts_col]

        core_mol = Chem.MolFromSmarts(smarts)
        if core_mol is None:
            if verbose:
                print(f"Warning: Invalid SMARTS for series {series_id}: {smarts}")
            continue

        core_smarts_data.append((series_id, smarts, core_mol.GetNumAtoms()))

    if verbose and core_smarts_data:
        print(f"Validated {len(core_smarts_data)} SMARTS patterns")

    return core_smarts_data


def _build_assignments_df(all_series_matches):
    """Turn {series_id: [mol_idx, ...]} into the assignments DataFrame."""
    mol_assignments = []
    mol_series_count = {}

    for series_id, mol_indices in all_series_matches.items():
        for mol_idx in mol_indices:
            mol_assignments.append({
                'compound_idx': mol_idx,
                'MCS_Series': series_id
            })
            mol_series_count[mol_idx] = mol_series_count.get(mol_idx, 0) + 1

    if len(mol_assignments) == 0:
        return pd.DataFrame(columns=['compound_idx', 'MCS_Series', 'num_series_matched'])

    assignments_df = pd.DataFrame(mol_assignments)
    assignments_df['num_series_matched'] = assignments_df['compound_idx'].map(mol_series_count)
    return assignments_df


def assign_mols_to_series_optimized(
    smi_list: List[str],
    series_df: pd.DataFrame,
    cmr_threshold: float = 0.5,
    chunksize: int = 50000,
    n_jobs: int = 8,
    smarts_col: str = 'SMARTS',
    series_id_col: Optional[str] = None,
    verbose: bool = True
) -> Tuple[pd.DataFrame, Dict[Any, List[int]]]:
    """
    Optimized molecule-to-series assignment with molecule-first parallelization.

    Key optimizations over previous implementation:
    1. Molecule-first parallelization — zero Mol object pickling across processes
    2. AdjustQueryProperties called once per core per worker, not per (mol, core) pair
    3. Early CMR pre-filtering before expensive HasSubstructMatch
    4. Chunked processing for progress visibility and bounded worker memory

    :param smi_list: List of SMILES strings
    :param series_df: DataFrame with SMARTS column containing series cores
    :param cmr_threshold: Core-to-molecule ratio threshold (default 0.5)
    :param chunksize: Molecules per chunk for progress reporting and memory control (default 50000)
    :param n_jobs: Number of CPU cores for parallel processing (default 8)
    :param smarts_col: Column name containing SMARTS patterns (default 'SMARTS')
    :param series_id_col: Column name for series IDs (uses index if None)
    :param verbose: Show progress bars (default True)
    :return: Tuple of (assignments_df, series_mol_map) where:
        - assignments_df: DataFrame with columns [compound_idx, MCS_Series, num_series_matched]
        - series_mol_map: Dict mapping series_id -> list of molecule indices

    Example:
        >>> series_df = pd.DataFrame({
        ...     'mcs_cluster_id': ['S1', 'S2'],
        ...     'SMARTS': ['c1ccccc1', 'c1ccccc1C']
        ... })
        >>> assignments_df, series_map = assign_mols_to_series_optimized(
        ...     smiles_list, series_df, cmr_threshold=0.5, n_jobs=8
        ... )
    """
    # Determine series ID column
    if series_id_col is None:
        if 'mcs_cluster_id' in series_df.columns:
            series_id_col = 'mcs_cluster_id'

    # Extract core metadata: (series_id, smarts_str, n_core_atoms)
    # Only strings and ints — trivial to pickle across process boundaries
    core_smarts_data = _prepare_core_metadata(series_df, smarts_col, series_id_col, verbose)

    if len(core_smarts_data) == 0:
        return pd.DataFrame(columns=['compound_idx', 'MCS_Series', 'num_series_matched']), {}

    # Initialize results
    all_series_matches = {t[0]: [] for t in core_smarts_data}

    # Chunked molecule-first parallelization
    n_chunks = (len(smi_list) + chunksize - 1) // chunksize

    iterator = range(0, len(smi_list), chunksize)
    if verbose:
        iterator = tqdm(iterator, desc="Assigning molecules to series", total=n_chunks)

    for chunk_start in iterator:
        chunk_end = min(chunk_start + chunksize, len(smi_list))
        chunk_smi = smi_list[chunk_start:chunk_end]
        chunk_indices = list(range(chunk_start, chunk_end))

        # Split chunk across n_jobs workers (molecule-first)
        batch_size = max(1, (len(chunk_smi) + n_jobs - 1) // n_jobs)
        batches = [
            (chunk_smi[b:b + batch_size], chunk_indices[b:b + batch_size])
            for b in range(0, len(chunk_smi), batch_size)
        ]

        # Parallel dispatch: each worker gets SMILES strings (not Mol objects)
        # and ALL core metadata. Workers parse cores + molecules locally.
        batch_results = Parallel(n_jobs=n_jobs, backend='loky')(
            delayed(_match_mol_batch_to_all_cores)(
                batch_smi, batch_idx, core_smarts_data, cmr_threshold
            )
            for batch_smi, batch_idx in batches
        )

        # Merge chunk results into running totals
        for result_dict in batch_results:
            for series_id, mol_indices in result_dict.items():
                all_series_matches[series_id].extend(mol_indices)

    # Build molecule assignments DataFrame
    return _build_assignments_df(all_series_matches), all_series_matches


def assign_mols_to_series(smi_list, series_df, cmr_threshold=0.5, n_jobs=8):
    """
    Assign molecules to chemical series based on core matching.

    :param smi_list: List of SMILES strings
    :param series_df: DataFrame with 'SMARTS' column containing series cores
    :param cmr_threshold: Core-to-molecule ratio threshold
    :param n_jobs: Number of CPU cores for parallel processing
    :return: List of lists, where each entry contains series indices that match that molecule
    """
    # Convert SMILES to Mol objects
    from .utils import smi2mol
    mols = smi2mol(smi_list, n_jobs=n_jobs)

    # For each series, determine which molecules match
    mol_assignments = [[] for _ in range(len(mols))]

    for series_idx, row in series_df.iterrows():
        core_smarts = row['SMARTS']
        matches = mols_have_core(mols, core_smarts, cmr_threshold)

        for mol_idx, has_match in enumerate(matches):
            if has_match:
                mol_assignments[mol_idx].append(series_idx)

    return mol_assignments


def get_generic_scaffold(smarts):
    """
    Reduce a SMARTS core to its generic topology skeleton.

    Atom identities are discarded (every atom becomes a generic ring ``[R]`` or
    non-ring ``[!R]`` query) while bonds and ring membership are preserved. Two
    cores that differ only in their elements therefore collapse onto the same
    skeleton, which makes the result usable as a grouping key for detecting
    series whose scaffolds share one topology::

        >>> get_generic_scaffold('c1ccccc1C')
        '[R]1[R][R][R][R][R]1[!R]'
        >>> get_generic_scaffold('C1CCCCC1N')   # same skeleton, different atoms
        '[R]1[R][R][R][R][R]1[!R]'

    Typical use is to find clusters that describe the same topology and would
    be candidates for manual merging::

        clusters = pd.read_parquet('output/clusters.parquet')
        clusters['skeleton'] = clusters['SMARTS'].apply(get_generic_scaffold)

        # Groups of clusters sharing a topology
        duplicates = clusters.groupby('skeleton').filter(lambda x: len(x) > 1)
        for skeleton, group in duplicates.groupby('skeleton'):
            print(skeleton)
            print(group[['mcs_cluster_id', 'SMARTS', 'cluster_size']])

            # Union the molecule IDs of the group to merge it
            all_mols = set()
            for mol_ids in group['mcs_mol_ids']:
                all_mols.update(mol_ids)

    Note that a shared skeleton means only that two cores are topologically
    alike, not that they are chemically equivalent; review groups before
    merging them.

    :param smarts: SMARTS pattern of a series core, e.g. from the ``SMARTS``
        column of ``clusters.parquet``
    :return: SMARTS string of the generic skeleton, with all atoms replaced by
        ``[R]``/``[!R]`` queries
    :raises ValueError: If ``smarts`` is not a valid SMARTS pattern
    """
    q = Chem.MolFromSmarts(smarts)
    if q is None:
        raise ValueError(f"Invalid SMARTS pattern: {smarts!r}")
    params = Chem.AdjustQueryParameters.NoAdjustments()
    params.makeAtomsGeneric = True
    params.adjustRingChain = True
    generic_q = Chem.AdjustQueryProperties(q, params)
    return Chem.MolToSmarts(generic_q)