"""
R-group decomposition functions for extracting substituents from chemical series.

This module provides functions to decompose molecules into core scaffolds and R-groups,
based on identified chemical series from MCS clustering.
"""

import pandas as pd
from tqdm import tqdm
import re
import ast
import time
import itertools
from collections import defaultdict
from pathlib import Path
from joblib import Parallel, delayed

from rdkit import Chem
from rdkit.Chem import rdRGroupDecomposition
from rdkit.Chem import rdqueries
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

# Pre-compile regex for performance
_ASTERISK_PATTERN = re.compile(r"\[\*:\d+\]")

# Shared query atom for attachment point filtering (thread-safe, read-only)
_DUMMY_ATOM_QUERY = rdqueries.AtomNumEqualsQueryAtom(0)


def uniquify(rgs):
    """
    Keep unique R-groups based on canonical SMILES.
    from https://greglandrum.github.io/rdkit-blog/posts/2022-03-14-rgd-and-molzip.html

    :param rgs: List of RDKit Mol objects
    :return: List of unique Mol objects
    """
    mols, _ = uniquify_with_smiles(rgs)
    return mols


def uniquify_with_smiles(rgs):
    """
    Keep unique R-groups based on canonical SMILES, returning both Mol objects and SMILES.
    Avoids redundant MolToSmiles calls downstream.

    :param rgs: List of RDKit Mol objects
    :return: Tuple of (unique_mols, unique_smiles) where each element corresponds
    """
    seen = set()
    keep_mols = []
    keep_smiles = []
    for rg in rgs:
        smi = Chem.MolToSmiles(rg)
        if smi not in seen:
            keep_mols.append(rg)
            keep_smiles.append(smi)
            seen.add(smi)
    return keep_mols, keep_smiles


def rg_filters(rgs):
    """
    Remove R-groups with more than one attachment point.
    Multiple attachments can cause generation of invalid molecules.

    :param rgs: List of RDKit Mol objects
    :return: Filtered list of Mol objects
    """
    mols, _ = rg_filters_with_smiles(rgs)
    return mols


def rg_filters_with_smiles(rgs):
    """
    Remove R-groups with more than one attachment point, returning both Mols and SMILES.
    Single-pass MolToSmiles — avoids the triple canonicalization of the original pipeline.

    :param rgs: List of RDKit Mol objects
    :return: Tuple of (filtered_mols, filtered_smiles)
    """
    unique_mols, unique_smiles = uniquify_with_smiles(rgs)
    # Keep only R-groups with exactly one attachment point
    filtered_mols = []
    filtered_smiles = []
    for mol, smi in zip(unique_mols, unique_smiles):
        if len(mol.GetAtomsMatchingQuery(_DUMMY_ATOM_QUERY)) == 1:
            filtered_mols.append(mol)
            filtered_smiles.append(smi)
    return filtered_mols, filtered_smiles


def isolated_ring_atoms_checker(smarts_mol, mol):
    """
    Fix MCS-generated scaffolds that have lone atoms attached to rings.

    The MCS algorithm can generate scaffolds with isolated atoms attached to rings
    (https://github.com/rdkit/rdkit/issues/3693). This causes ring breaking during
    R-group decomposition. This function identifies and removes such atoms.

    :param smarts_mol: Core scaffold as RDKit Mol from SMARTS
    :param mol: Example molecule containing the core
    :return: Corrected core Mol object
    """
    smart_ring_atoms = [a.GetIdx() for a in smarts_mol.GetAtoms() if a.IsInRing()]
    mol_ring_atoms = [a.GetIdx() for a in mol.GetAtoms() if a.IsInRing()]
    matched_atoms = mol.GetSubstructMatch(smarts_mol)
    not_matched_atoms = []

    for idx, at in enumerate(matched_atoms):
        if at in mol_ring_atoms and idx not in smart_ring_atoms:
            not_matched_atoms.append(idx)

    if len(not_matched_atoms) > 0:
        edit_core = Chem.rdchem.RWMol(smarts_mol)
        # Remove isolated ring atoms (must go in reverse order to maintain indices)
        for at in sorted(not_matched_atoms, reverse=True):
            edit_core.RemoveAtom(at)
        return edit_core.GetMol()
    else:
        return smarts_mol


def convert_to_asterisks(s: str) -> str:
    """
    Convert all attachment point labels [*:idx] to simple asterisks (*).

    :param s: SMILES string with labeled attachment points
    :return: SMILES string with unlabeled attachment points
    """
    return _ASTERISK_PATTERN.sub("*", s)


def decompose_series_rgroups_optimized(series_id, smarts_mol, mols):
    """
    Optimized version that accepts pre-parsed SMARTS and pre-converted Mol objects.
    Uses single-pass MolToSmiles via uniquify_with_smiles / rg_filters_with_smiles.

    :param series_id: Identifier for the series
    :param smarts_mol: Pre-parsed SMARTS Mol object
    :param mols: List of pre-converted RDKit Mol objects
    :return: Dictionary with 'Core' and R-group keys, each containing lists of SMILES
    """
    if len(mols) == 0:
        return None

    if smarts_mol is None:
        return None

    # Fix isolated ring atoms issue — only if SMARTS has ring atoms
    if any(a.IsInRing() for a in smarts_mol.GetAtoms()):
        smarts_mol = isolated_ring_atoms_checker(smarts_mol, mols[0])

    try:
        # Perform R-group decomposition (parameters created per-call for thread safety)
        ps = rdRGroupDecomposition.RGroupDecompositionParameters()
        ps.substructMatchParams.useChirality = False
        ps.allowMultipleRGroupsOnUnlabelled = True
        rgd, failed = rdRGroupDecomposition.RGroupDecompose(
            [smarts_mol],
            mols,
            asRows=False,
            asSmiles=False,
            options=ps
        )

        if len(failed) > 0:
            print(f"Warning: {len(failed)}/{len(mols)} molecules failed decomposition in series {series_id}")

        # Process cores — single-pass MolToSmiles
        _, core_smiles = uniquify_with_smiles(rgd['Core'])

        # Process R-groups — single-pass MolToSmiles via rg_filters_with_smiles
        rgroups_smiles = {}
        rgroups_smiles['Core'] = core_smiles

        for rgroup_key in list(rgd.keys())[1:]:  # Skip 'Core'
            _, filtered_smiles = rg_filters_with_smiles(rgd[rgroup_key])
            rgroups_smiles[rgroup_key] = filtered_smiles

        return rgroups_smiles

    except Exception as e:
        print(f"Error decomposing series {series_id}: {e}")
        return None


def _count_rgroups_and_transformations(rgroups, collect_transformation):
    """Count R-group occurrences and, optionally, transformation pairs.

    :param rgroups: {position: [rgroup SMILES]} from decomposition
    :param collect_transformation: Whether to collect transformation pairs
    :return: Tuple of (rgroup_counts, transformation_counts or None)
    """
    local_rgroup_counts = defaultdict(int)
    local_transformation_counts = defaultdict(int) if collect_transformation else None

    for rg_key, rg_smiles_list in rgroups.items():
        if rg_key == 'Core':
            continue

        # Convert R-group SMILES
        position_rgroups = []
        for rg_smi in rg_smiles_list:
            rg_smi = convert_to_asterisks(rg_smi)
            local_rgroup_counts[rg_smi] += 1

            if collect_transformation:
                position_rgroups.append(rg_smi)

        # Calculate transformations (only if requested)
        if collect_transformation and len(position_rgroups) > 1:
            # Remove [H]*
            filtered_rgroups = [rg for rg in position_rgroups if rg != '[H]*']

            # Use itertools.combinations (more efficient than nested loops)
            for rg1, rg2 in itertools.combinations(filtered_rgroups, 2):
                pair = tuple(sorted([rg1, rg2]))
                local_transformation_counts[pair] += 1

    return local_rgroup_counts, local_transformation_counts


def _process_single_series(series_tuple, mol_dict, smarts_cache, collect_transformation):
    """
    Helper function to process a single series (for parallel execution).

    :param series_tuple: Tuple of (mcs_cluster_id, SMARTS, mcs_mol_ids)
    :param mol_dict: Dictionary mapping compound_id -> Mol object
    :param smarts_cache: Dictionary mapping SMARTS string -> parsed Mol object
    :param collect_transformation: Whether to collect transformation pairs
    :return: Tuple of (series_id, smarts, rgroups, rgroup_counts, transformation_counts)
    """
    series_id, smarts, mol_ids = series_tuple

    # Get pre-parsed SMARTS
    smarts_mol = smarts_cache.get(smarts)
    if smarts_mol is None:
        return None

    if mol_ids is None or len(mol_ids) == 0:
        return None

    # Get pre-converted Mol objects
    mols = [mol_dict[mid] for mid in mol_ids if mid in mol_dict and mol_dict[mid] is not None]

    if len(mols) == 0:
        return None

    # Decompose R-groups
    rgroups = decompose_series_rgroups_optimized(series_id, smarts_mol, mols)

    if rgroups is None:
        return None

    # Count R-groups and transformations
    local_rgroup_counts, local_transformation_counts = _count_rgroups_and_transformations(
        rgroups, collect_transformation)

    return (series_id, smarts, rgroups, local_rgroup_counts, local_transformation_counts)


def _process_single_series_with_progress(series_tuple, mol_dict, smarts_cache, collect_transformation, progress_bar):
    """
    Wrapper around _process_single_series that updates a shared progress bar.
    Only usable with threading backend (shared memory).
    """
    result = _process_single_series(series_tuple, mol_dict, smarts_cache, collect_transformation)
    progress_bar.update(1)
    return result


def _save_rgroups_batch(rows, output_path, output_format, is_first_batch):
    """
    Save a batch of R-group rows incrementally.

    :param rows: List of dicts with keys: mcs_cluster_id, rgroup_position, rgroup_smiles_list
    :param output_path: Path to save file
    :param output_format: 'parquet' or 'csv'
    :param is_first_batch: Whether this is the first batch (writes header for CSV)
    """
    if len(rows) == 0:
        return

    df = pd.DataFrame(rows)

    if output_format == 'csv':
        df.to_csv(output_path, index=False, mode='a' if not is_first_batch else 'w',
                  header=is_first_batch)
    elif output_format == 'parquet':
        # For parquet, we accumulate and write at the end (no native append)
        # This is handled by the caller
        pass


def _parse_smarts_cache(series_df):
    """Parse each unique SMARTS once. Returns {smarts_string: Mol}."""
    unique_smarts = series_df['SMARTS'].unique()
    smarts_cache = {}
    for smarts in tqdm(unique_smarts, desc="  Parsing SMARTS"):
        smarts_mol = Chem.MolFromSmarts(smarts)
        if smarts_mol is not None:
            smarts_cache[smarts] = smarts_mol
        else:
            print(f"  Warning: Invalid SMARTS: {smarts}")
    return smarts_cache, len(unique_smarts)


def _build_series_tuples(series_df):
    """Build lightweight (series_id, smarts, mol_ids) tuples.

    mcs_mol_ids is parsed here rather than inside workers, so ast.literal_eval
    runs once per series instead of once per worker.
    """
    series_tuples = []
    for _, row in series_df.iterrows():
        mol_ids = row.get('mcs_mol_ids')
        if mol_ids is not None and isinstance(mol_ids, str):
            mol_ids = ast.literal_eval(mol_ids)
        series_tuples.append((row['mcs_cluster_id'], row['SMARTS'], mol_ids))
    return series_tuples


def _decompose_all_series(series_tuples, mol_dict, smarts_cache,
                          collect_transformation, n_jobs):
    """Decompose every series, in parallel when there are enough of them."""
    if n_jobs > 1 and len(series_tuples) > 50:
        # Threading backend: shared mol_dict (no pickling), tqdm-friendly progress
        print(f"  Parallel processing: {n_jobs} threads, {len(series_tuples)} series", flush=True)

        with tqdm(total=len(series_tuples), desc="  Decomposing R-groups") as pbar:
            results = Parallel(n_jobs=n_jobs, backend='threading')(
                delayed(_process_single_series_with_progress)(
                    t, mol_dict, smarts_cache, collect_transformation, pbar
                )
                for t in series_tuples
            )

        return [r for r in results if r is not None]

    print(f"  Sequential processing: {len(series_tuples)} series", flush=True)
    results = []
    for t in tqdm(series_tuples, desc="  Decomposing R-groups"):
        result = _process_single_series(t, mol_dict, smarts_cache, collect_transformation)
        if result is not None:
            results.append(result)
    return results


def _flat_rows_for_series(series_id, rgroups):
    """Flatten one series' R-groups into rows for the flat output file."""
    return [
        {
            'mcs_cluster_id': series_id,
            'rgroup_position': position,
            'rgroup_smiles_list': smiles_list
        }
        for position, smiles_list in rgroups.items()
    ]


def _merge_counts(rgroup_counts, transformation_counts, local_rgroup_counts,
                  local_transformation_counts):
    """Add one series' counts into the running totals."""
    for rg_smi, count in local_rgroup_counts.items():
        rgroup_counts[rg_smi] += count

    if transformation_counts is not None and local_transformation_counts:
        for pair, count in local_transformation_counts.items():
            transformation_counts[pair] += count


def _aggregate_results(results, collect_transformation, rgroups_file, output_format):
    """Merge per-series counts and write the per-series R-group file.

    :param results: Per-series tuples from _decompose_all_series()
    :param collect_transformation: Whether transformation pairs were collected
    :param rgroups_file: Destination for rgroups_by_series, or None to skip
    :param output_format: 'parquet' or 'csv'
    :return: Tuple of (rgroup_counts, transformation_counts, all_rgroups_by_series)
    """
    rgroup_counts = defaultdict(int)
    transformation_counts = defaultdict(int) if collect_transformation else None
    all_rgroups_by_series = []
    incremental_rows = []
    is_first_batch = True
    batch_size = 100  # flush every 100 series

    for series_id, smarts, rgroups, local_rgroup_counts, local_transformation_counts in tqdm(results, desc="  Aggregating"):
        _merge_counts(rgroup_counts, transformation_counts,
                      local_rgroup_counts, local_transformation_counts)

        # Store R-groups by series
        all_rgroups_by_series.append({
            'mcs_cluster_id': series_id,
            'SMARTS': smarts,
            'Rgroups': rgroups
        })

        # Incremental saving: accumulate rows for flat format
        if rgroups_file is None:
            continue

        incremental_rows.extend(_flat_rows_for_series(series_id, rgroups))

        # Flush batch for CSV (parquet written at end)
        if output_format == 'csv' and len(incremental_rows) >= batch_size:
            _save_rgroups_batch(incremental_rows, rgroups_file, output_format, is_first_batch)
            is_first_batch = False
            incremental_rows = []

    # Final flush for incremental saving
    if rgroups_file is not None:
        if output_format == 'csv' and len(incremental_rows) > 0:
            _save_rgroups_batch(incremental_rows, rgroups_file, output_format, is_first_batch)
        elif output_format == 'parquet' and len(incremental_rows) > 0:
            pd.DataFrame(incremental_rows).to_parquet(rgroups_file, index=False)
        print(f"  Saved rgroups_by_series to: {rgroups_file}", flush=True)

    return rgroup_counts, transformation_counts, all_rgroups_by_series


def _build_transformation_outputs(rgroup_summary, transformation_counts):
    """Add the Transformations column and build the transformation DataFrame.

    :return: The transformation DataFrame, or None when there are no pairs
    """
    # Count how many transformations each R-group participates in
    rgroup_transformation_counts = defaultdict(int)
    if transformation_counts:
        for rg1, rg2 in transformation_counts:
            rgroup_transformation_counts[rg1] += 1
            rgroup_transformation_counts[rg2] += 1

    # Add transformations column to summary
    rgroup_summary['Transformations'] = rgroup_summary['Rgroup_SMILES'].map(
        lambda x: rgroup_transformation_counts.get(x, 0)
    )

    if not transformation_counts:
        return None

    return pd.DataFrame([
        {'rg_1': pair[0], 'rg_2': pair[1], 'occurrence_count': count}
        for pair, count in transformation_counts.items()
    ]).sort_values('occurrence_count', ascending=False).reset_index(drop=True)


def filter_rgroup_summary(rgroup_summary, min_occurrence):
    """Keep R-groups with Occurrence_Count >= min_occurrence; values <= 1 keep all."""
    if min_occurrence <= 1:
        return rgroup_summary
    return rgroup_summary[
        rgroup_summary['Occurrence_Count'] >= min_occurrence
    ].reset_index(drop=True)


def collect_rgroups_from_clustering(
    series_df, molecules_df, collect_transformation=False, n_jobs=8,
    output_dir=None, output_format='parquet'
):
    """
    Extract R-groups from all chemical series identified by MCS clustering.

    Optimized version with:
    - Threading backend (no mol_dict pickling, ~8x memory reduction)
    - Single-pass MolToSmiles (no redundant canonicalization)
    - Lightweight data extraction (no full DataFrame copy)
    - Pre-parsed mcs_mol_ids
    - Incremental saving of R-group results
    - Per-phase progress tracking

    :param series_df: DataFrame from clusters.parquet with columns:
                      mcs_cluster_id, SMARTS, cluster_size, mcs_mol_ids
    :param molecules_df: DataFrame from compounds.parquet with columns:
                         SMILES, scora_cmpd_id, mcs_cluster_ids
    :param collect_transformation: If True, also collect R-group transformations
    :param n_jobs: Number of parallel jobs (default: 8)
    :param output_dir: Optional output directory for incremental saving of rgroups_by_series
    :param output_format: Output format for incremental saving ('parquet' or 'csv')
    :return: Tuple of (rgroup_summary_df, all_rgroups_by_series, transformation_df or None)
    """
    phase_times = {}
    total_start = time.time()

    n_series = len(series_df)
    print(f"Processing {n_series} chemical series for R-group decomposition...", flush=True)

    # ── Phase 1/4: Pre-convert all molecules ─────────────────────────────
    phase_start = time.time()
    print("\n[Phase 1/4] Pre-converting all molecules from SMILES to Mol objects...", flush=True)

    def convert_smiles(smiles):
        try:
            return Chem.MolFromSmiles(smiles)
        except Exception:
            return None

    if n_jobs == 1:
        mols = [convert_smiles(smi) for smi in tqdm(molecules_df['SMILES'], desc="  Converting molecules")]
    else:
        mols = list(tqdm(
            Parallel(n_jobs=n_jobs, backend='threading', prefer='threads')(
                delayed(convert_smiles)(smi)
                for smi in molecules_df['SMILES']
            ),
            total=len(molecules_df),
            desc="  Converting molecules"
        ))

    # Build dictionary
    mol_dict = {
        cmpd_id: mol
        for cmpd_id, mol in zip(molecules_df['scora_cmpd_id'], mols)
        if mol is not None
    }
    del mols  # free the list; mol_dict holds the references

    phase_times['molecule_conversion'] = time.time() - phase_start
    print(f"  Converted {len(mol_dict)}/{len(molecules_df)} molecules ({phase_times['molecule_conversion']:.1f}s)", flush=True)

    # ── Phase 2/4: Pre-parse SMARTS patterns ─────────────────────────────
    phase_start = time.time()
    print("\n[Phase 2/4] Pre-parsing SMARTS patterns...", flush=True)
    smarts_cache, n_unique_smarts = _parse_smarts_cache(series_df)

    phase_times['smarts_parsing'] = time.time() - phase_start
    print(f"  Parsed {len(smarts_cache)}/{n_unique_smarts} unique SMARTS ({phase_times['smarts_parsing']:.1f}s)", flush=True)

    # ── Prepare lightweight series tuples (avoid full DataFrame copy) ────
    series_tuples = _build_series_tuples(series_df)

    # ── Phase 3/4: Decompose R-groups ────────────────────────────────────
    phase_start = time.time()
    print(f"\n[Phase 3/4] Decomposing R-groups from {n_series} series...", flush=True)

    # Set up incremental saving
    rgroups_file = None
    if output_dir is not None:
        rgroups_file = Path(output_dir) / f"rgroups_by_series.{output_format}"

    results = _decompose_all_series(series_tuples, mol_dict, smarts_cache,
                                    collect_transformation, n_jobs)

    phase_times['decomposition'] = time.time() - phase_start
    print(f"  Decomposed {len(results)}/{len(series_tuples)} series ({phase_times['decomposition']:.1f}s)", flush=True)

    # Explicit memory cleanup
    del mol_dict
    del smarts_cache
    import gc
    gc.collect()

    # ── Phase 4/4: Aggregate results and save ────────────────────────────
    phase_start = time.time()
    print("\n[Phase 4/4] Aggregating results and saving...", flush=True)

    rgroup_counts, transformation_counts, all_rgroups_by_series = _aggregate_results(
        results, collect_transformation, rgroups_file, output_format)

    # Create summary DataFrame
    rgroup_summary = pd.DataFrame({
        'Rgroup_SMILES': list(rgroup_counts.keys()),
        'Occurrence_Count': list(rgroup_counts.values())
    }).sort_values('Occurrence_Count', ascending=False).reset_index(drop=True)

    # Add transformation counts and create transformation DataFrame if requested
    transformation_df = None
    if collect_transformation:
        transformation_df = _build_transformation_outputs(rgroup_summary, transformation_counts)

    phase_times['aggregation'] = time.time() - phase_start
    total_elapsed = time.time() - total_start

    print(f"\n  Extracted {len(rgroup_summary)} unique R-groups from {len(all_rgroups_by_series)} series", flush=True)
    print("\n  Timing breakdown:", flush=True)
    print(f"    Phase 1 (molecule conversion): {phase_times['molecule_conversion']:.1f}s", flush=True)
    print(f"    Phase 2 (SMARTS parsing):      {phase_times['smarts_parsing']:.1f}s", flush=True)
    print(f"    Phase 3 (R-group decomp):      {phase_times['decomposition']:.1f}s", flush=True)
    print(f"    Phase 4 (aggregation/saving):   {phase_times['aggregation']:.1f}s", flush=True)
    print(f"    Total:                          {total_elapsed:.1f}s", flush=True)

    return rgroup_summary, all_rgroups_by_series, transformation_df


def save_rgroups(rgroups_by_series, output_path, output_format='parquet'):
    """
    Save R-groups in flat format (parquet or CSV).

    Converts nested dict structure to flat rows for efficient storage.
    Each row represents one R-group position in one series.

    :param rgroups_by_series: List of dicts with keys: 'mcs_cluster_id', 'SMARTS', 'Rgroups'
    :param output_path: Path to save file (str or Path)
    :param output_format: 'parquet' or 'csv' (default: 'parquet')
    :return: DataFrame that was saved

    Example output structure:
        mcs_cluster_id | rgroup_position | rgroup_smiles_list
        42             | Core            | ['c1ccccc1']
        42             | R1              | ['*C', '*CC', '*CCC']
        42             | R2              | ['*N', '*O']
    """
    rows = []
    for entry in rgroups_by_series:
        series_id = entry['mcs_cluster_id']
        rgroups = entry.get('Rgroups', {})

        for position, smiles_list in rgroups.items():
            rows.append({
                'mcs_cluster_id': series_id,
                'rgroup_position': position,
                'rgroup_smiles_list': smiles_list
            })

    df = pd.DataFrame(rows)

    if output_format == 'parquet':
        df.to_parquet(output_path, index=False)
    elif output_format == 'csv':
        df.to_csv(output_path, index=False)
    else:
        raise ValueError(f"Unsupported output_format: {output_format}. Use 'parquet' or 'csv'.")

    return df


def _read_rgroups_table(file_path):
    """Read the flat R-group table, parsing CSV list columns back to lists."""
    if file_path.suffix == '.parquet':
        return pd.read_parquet(file_path)
    if file_path.suffix == '.csv':
        df = pd.read_csv(file_path)
        # Parse list column if stored as string
        if 'rgroup_smiles_list' in df.columns:
            df['rgroup_smiles_list'] = df['rgroup_smiles_list'].apply(
                lambda x: ast.literal_eval(x) if isinstance(x, str) and x.startswith('[') else x
            )
        return df
    raise ValueError(f"Unsupported file format: {file_path.suffix}. Use .parquet or .csv")


def load_rgroups(file_path, series_id=None):
    """
    Load R-groups from flat format (parquet or CSV) and reconstruct dict structure.

    Automatically detects file format based on file extension.

    :param file_path: Path to rgroups_by_series file (.parquet or .csv)
    :param series_id: Optional - if provided, return R-groups for specific series only
    :return: If series_id specified: dict with R-group structure for that series
             If series_id=None: dict mapping series_id -> R-groups dict

    Example usage:
        # Load all series (auto-detects format)
        all_rgroups = load_rgroups('output/rgroups_by_series.parquet')
        series_42_rgroups = all_rgroups[42]

        # Load specific series
        series_42_rgroups = load_rgroups('output/rgroups_by_series.csv', series_id=42)
        print(series_42_rgroups['R1'])  # ['*C', '*CC', '*CCC']
    """
    file_path = Path(file_path)

    # Auto-detect file format from extension
    df = _read_rgroups_table(file_path)

    if series_id is not None:
        # Return single series R-groups dict
        series_data = df[df['mcs_cluster_id'] == series_id]
        if len(series_data) == 0:
            return None

        return dict(zip(series_data['rgroup_position'],
                        series_data['rgroup_smiles_list']))
    else:
        # Return all series as dict mapping (single-pass groupby)
        result = {}
        for sid, group in df.groupby('mcs_cluster_id'):
            rgroups = dict(zip(group['rgroup_position'], group['rgroup_smiles_list']))
            result[sid] = rgroups
        return result

def enumerate_all_products(cores, *rgroups):
    """
    Enumerate all combinatorial products from cores and R-group lists via molzip.

    :param cores: List of RDKit Mol objects representing core scaffolds
    :param rgroups: Variable number of R-group lists (each a list of RDKit Mol objects)
    :yields: RDKit Mol objects for each valid combinatorial product
    """

    # Materialise the combinations. itertools.product returns a one-shot
    # iterator, so reusing it for a second core would yield nothing.
    order = list(itertools.product(*rgroups))

    for core in cores:
        for tpl in order:
            tm = Chem.RWMol(core)
            for r in tpl:
                tm.InsertMol(r)
            prod = Chem.molzip(tm)
            if prod is not None:
                yield prod


