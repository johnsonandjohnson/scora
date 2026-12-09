"""I/O utilities for loading molecules and saving clustering results"""

import gzip

import pandas as pd
from pathlib import Path
from typing import Tuple, List, Dict, Optional
from rdkit import Chem


def is_smiles_column(series: pd.Series, sample_size: int = 100) -> bool:
    """
    Check if a pandas Series likely contains SMILES strings.

    :param series: Pandas Series to check
    :param sample_size: Number of rows to sample for validation
    :return: True if column appears to contain SMILES
    """
    sample = series.dropna().head(sample_size)

    if len(sample) == 0:
        return False

    # Check if at least 70% of sampled values are valid SMILES
    valid_count = 0
    for value in sample:
        if not isinstance(value, str):
            continue
        # Try to parse as SMILES
        mol = Chem.MolFromSmiles(str(value))
        if mol is not None:
            valid_count += 1

    return (valid_count / len(sample)) >= 0.7


def detect_smiles_column(df: pd.DataFrame) -> str:
    """
    Auto-detect the SMILES column in a DataFrame.

    :param df: DataFrame to search
    :return: Name of the SMILES column
    :raises ValueError: If no SMILES column can be detected
    """
    # Check common column names first
    candidates = ['standardized_smiles','SMILES', 'smiles', 'Smiles', 'smi', 'SMI', 'canonical_smiles', 'CANONICAL_SMILES', 'Structure', 'structure', 'Compound Structure']
    for col in candidates:
        if col in df.columns:
            return col

    # Try to detect by content
    for col in df.columns:
        if df[col].dtype == 'object':  # Only check string columns
            if is_smiles_column(df[col]):
                return col

    raise ValueError(
        "Could not auto-detect SMILES column. "
        "Please specify the column name using --smiles-col parameter."
    )


def _is_valid_smiles(smi):
    """
    Check if a SMILES string is valid with full sanitization.
    Module-level function for multiprocessing compatibility.

    :param smi: SMILES string to validate
    :return: True if valid, False otherwise
    """
    if pd.isna(smi) or not isinstance(smi, str) or smi.strip() == '':
        return False
    try:
        mol = Chem.MolFromSmiles(smi)  # sanitize=True by default
        return mol is not None
    except Exception:
        return False


def validate_smiles_parallel(smiles_list: List[str], n_jobs: int = 8) -> List[bool]:
    """
    Validate SMILES strings in parallel with full sanitization check.

    :param smiles_list: List of SMILES strings
    :param n_jobs: Number of parallel jobs
    :return: List of boolean (True = valid, False = invalid)
    """
    from .utils import mapper

    valid_flags = mapper(n_jobs)(_is_valid_smiles, smiles_list)
    return valid_flags


def _split_extension(file_path: Path) -> Tuple[str, bool]:
    """Return the meaningful extension and whether the file is gzipped.

    :param file_path: Path to inspect
    :return: Tuple of (extension, is_compressed), e.g. ('.csv', True) for
        'mols.csv.gz'
    """
    suffixes = [s.lower() for s in file_path.suffixes]
    if suffixes[-1:] == ['.gz'] and len(suffixes) >= 2:
        return suffixes[-2], True  # e.g. '.csv' from '.csv.gz'
    return file_path.suffix.lower(), False


def _read_smi(file_path: Path, is_compressed: bool, smiles_col) -> pd.DataFrame:
    """Load .smi format: SMILES followed by an optional ID."""
    smiles_list = []
    opener = gzip.open if is_compressed else open
    with opener(file_path, 'rt') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            parts = line.split()
            if len(parts) >= 1:
                smiles_list.append(parts[0])

    return pd.DataFrame({'SMILES': smiles_list})


def _read_txt(file_path: Path, is_compressed: bool, smiles_col) -> pd.DataFrame:
    """Load plain text: one SMILES per line."""
    smiles_list = []
    opener = gzip.open if is_compressed else open
    with opener(file_path, 'rt') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                smiles_list.append(line)

    return pd.DataFrame({'SMILES': smiles_list})


def _read_csv(file_path: Path, is_compressed: bool, smiles_col) -> pd.DataFrame:
    """Load CSV and normalise the SMILES column name.

    pandas handles .csv.gz natively via compression='infer', so is_compressed
    is unused here.
    """
    df = pd.read_csv(file_path)

    # Auto-detect SMILES column if not specified
    if smiles_col is None:
        smiles_col = detect_smiles_column(df)
        print(f"Auto-detected SMILES column: '{smiles_col}'")

    # Verify column exists
    if smiles_col not in df.columns:
        raise ValueError(
            f"SMILES column '{smiles_col}' not found. "
            f"Available columns: {', '.join(df.columns)}"
        )

    # Rename to standard 'SMILES'
    if smiles_col != 'SMILES':
        df = df.rename(columns={smiles_col: 'SMILES'})

    return df


# Dispatch table for the supported input formats.
_READERS = {'.smi': _read_smi, '.csv': _read_csv, '.txt': _read_txt}


def load_molecules(
    input_path: str,
    smiles_col: Optional[str] = None,
    smiles_valid_check: bool = True
) -> Tuple[List[str], pd.DataFrame]:
    """
    Load molecules from .smi, .csv, or .txt files.

    :param input_path: Path to input file
    :param smiles_col: Column name for SMILES (CSV only). Auto-detected if None.
    :param smiles_valid_check: If True, validate SMILES with full sanitization (default True).
                               Set to False to skip validation (faster but may crash downstream).
    :return: Tuple of (smi_list, df) where:
        - smi_list: List of valid SMILES strings
        - df: DataFrame with 'SMILES' and 'scora_cmpd_id' columns
    """
    file_path = Path(input_path)

    if not file_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    file_ext, is_compressed = _split_extension(file_path)

    reader = _READERS.get(file_ext)
    if reader is None:
        raise ValueError(
            f"Unsupported file format: {file_ext}. "
            f"Supported formats: .smi, .csv, .txt (optionally gzipped)"
        )

    df = reader(file_path, is_compressed, smiles_col)

    # Remove any rows with missing SMILES
    initial_count = len(df)
    df = df.dropna(subset=['SMILES']).reset_index(drop=True)
    removed_na = initial_count - len(df)

    if removed_na > 0:
        print(f"Warning: Removed {removed_na} rows with missing SMILES")

    # Validate SMILES if requested
    if smiles_valid_check:
        print("Validating SMILES strings (with full sanitization check)...")
        smiles_list_temp = df['SMILES'].tolist()
        valid_flags = validate_smiles_parallel(smiles_list_temp, n_jobs=8)

        invalid_count = sum(not v for v in valid_flags)
        if invalid_count > 0:
            df = df[valid_flags].reset_index(drop=True)
            print(f"Warning: Removed {invalid_count} rows with invalid SMILES")
    else:
        print("⚠️  Warning: SMILES validation skipped. Invalid SMILES will cause errors downstream!")

    # Create stable compound ID from final cleaned index
    df['scora_cmpd_id'] = df.index

    smiles_list = df['SMILES'].tolist()
    print(f"Loaded {len(smiles_list):,} valid molecules from {file_path.name}")

    return smiles_list, df


def save_clustering_results(
    output_dir: Path,
    compounds_df: pd.DataFrame,
    clusters_df: pd.DataFrame,
    format: str = 'parquet',
    additional_data: Optional[Dict[str, pd.DataFrame]] = None,
    exclude_keys: Optional[List[str]] = None
) -> Dict[str, Path]:
    """
    Save clustering results in standardized format.

    :param output_dir: Output directory path
    :param compounds_df: DataFrame with molecule assignments
    :param clusters_df: DataFrame with cluster/series information
    :param format: Output format - 'parquet' or 'csv' (default 'parquet')
    :param additional_data: Optional dict of additional DataFrames to save
    :param exclude_keys: Keys in additional_data to exclude from saving (internal-only data)
    :return: Dict mapping data type to saved file path
    """
    # Default exclusions: internal-only data not meant for file output
    if exclude_keys is None:
        exclude_keys = ['bitbirch_assignments', 'distance_matrix']
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    saved_files = {}

    if format == 'parquet':
        # Save as parquet with native list support
        compounds_path = output_dir / 'compounds.parquet'
        clusters_path = output_dir / 'clusters.parquet'

        compounds_df.to_parquet(compounds_path, index=False)
        clusters_df.to_parquet(clusters_path, index=False)

        saved_files['compounds'] = compounds_path
        saved_files['clusters'] = clusters_path

        print(f"Saved compounds to: {compounds_path}")
        print(f"Saved clusters to: {clusters_path}")

    else: 
        # Save as CSV (lists will be converted to strings)
        compounds_path = output_dir / 'compounds.csv'
        clusters_path = output_dir / 'clusters.csv'

        compounds_df.to_csv(compounds_path, index=False)
        clusters_df.to_csv(clusters_path, index=False)

        saved_files['compounds'] = compounds_path
        saved_files['clusters'] = clusters_path

        print(f"Saved compounds to: {compounds_path}")
        print(f"Saved clusters to: {clusters_path}")

    # Save additional data if provided (excluding internal-only data)
    if additional_data:
        for key, data_df in additional_data.items():
            # Skip keys that are excluded (internal-only data)
            if key in exclude_keys:
                continue

            if format == 'parquet':
                path = output_dir / f'{key}.parquet'
                data_df.to_parquet(path, index=False)
            else:
                path = output_dir / f'{key}.csv'
                data_df.to_csv(path, index=False)

            saved_files[key] = path
            print(f"Saved {key} to: {path}")

    return saved_files


def load_clustering_results(
    output_dir: Path,
    format: str = 'parquet'
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Load previously saved clustering results.

    :param output_dir: Output directory containing results
    :param format: Format to load - 'parquet' or 'csv' (default 'parquet')
    :return: Tuple of (compounds_df, clusters_df)
    """
    output_dir = Path(output_dir)

    if format == 'parquet':
        compounds_path = output_dir / 'compounds.parquet'
        clusters_path = output_dir / 'clusters.parquet'

        compounds_df = pd.read_parquet(compounds_path)
        clusters_df = pd.read_parquet(clusters_path)

    else: 
        compounds_path = output_dir / 'compounds.csv'
        clusters_path = output_dir / 'clusters.csv'

        compounds_df = pd.read_csv(compounds_path)
        clusters_df = pd.read_csv(clusters_path)

    return compounds_df, clusters_df
