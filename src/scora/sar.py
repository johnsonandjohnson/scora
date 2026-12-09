"""
SAR (Structure-Activity Relationship) analysis and visualization functions.

This module provides functions for per-molecule R-group decomposition linked
to bioactivity data, and SAR heatmap visualizations for chemical series.
"""

from dataclasses import dataclass
from typing import Optional, Tuple

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from matplotlib.offsetbox import OffsetImage, AnnotationBbox

from rdkit import Chem
from rdkit.Chem import Draw, rdRGroupDecomposition
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

from scora.rgroup import isolated_ring_atoms_checker, convert_to_asterisks


def _clean_rgroup_label(smi):
    """Convert R-group SMILES to a readable label."""
    if smi in ('[H]*', '[H][*]', '[H]'):
        return 'H'
    # Remove attachment point for display
    return smi.replace('[*]', '*').replace('*', '')  if len(smi) < 8 else smi


def decompose_series_per_molecule(series_id, clusters_df, compounds_df,
                                  smiles_col='SMILES',
                                  activity_col='pchembl_value_mean_BF',
                                  name_col='parent_pref_name'):
    """
    Decompose a chemical series into per-molecule R-group assignments with activity data.

    Unlike the existing rgroup.py functions that return unique R-groups per position,
    this function returns one row per molecule with its specific R-group combination
    and associated bioactivity, enabling SAR analysis.

    :param series_id: MCS cluster ID to decompose
    :param clusters_df: DataFrame from clusters.parquet (needs mcs_cluster_id, SMARTS, mcs_mol_ids)
    :param compounds_df: DataFrame from compounds.parquet (needs SMILES, activity, name columns)
    :param smiles_col: Column name containing SMILES strings
    :param activity_col: Column name containing activity values (e.g., pIC50)
    :param name_col: Column name for compound names (e.g., drug names), or None to skip
    :return: DataFrame with columns: scora_cmpd_id, activity_col, [drug_name], Core, R1, R2, ...
    """
    # 1. Get series info
    series_rows = clusters_df[clusters_df['mcs_cluster_id'] == series_id]
    if len(series_rows) == 0:
        raise ValueError(f"Series {series_id} not found in clusters_df")
    row = series_rows.iloc[0]
    smarts_str = row['SMARTS']
    mol_ids = row['mcs_mol_ids']

    # 2. Get compound data (mol_ids are positional indices into compounds_df)
    subset = compounds_df.iloc[mol_ids].copy()
    smiles_list = subset[smiles_col].tolist()

    # 3. Parse core SMARTS and convert SMILES to Mol objects
    smarts_mol = Chem.MolFromSmarts(smarts_str)
    if smarts_mol is None:
        raise ValueError(f"Invalid SMARTS for series {series_id}: {smarts_str}")

    mols = [Chem.MolFromSmiles(s) for s in smiles_list]
    valid_mask = [m is not None for m in mols]
    valid_mols = [m for m in mols if m is not None]

    if len(valid_mols) == 0:
        raise ValueError(f"No valid molecules for series {series_id}")

    # Fix MCS ring artifacts
    smarts_mol = isolated_ring_atoms_checker(smarts_mol, valid_mols[0])

    # 4. RGroupDecompose with asRows=True for per-molecule assignments
    ps = rdRGroupDecomposition.RGroupDecompositionParameters()
    ps.substructMatchParams.useChirality = False
    ps.allowMultipleRGroupsOnUnlabelled = True
    rgd_rows, failed = rdRGroupDecomposition.RGroupDecompose(
        [smarts_mol], valid_mols,
        asRows=True, asSmiles=True,
        options=ps
    )

    if len(rgd_rows) == 0:
        raise ValueError(f"R-group decomposition failed for all molecules in series {series_id}")

    # 5. Build DataFrame from per-molecule decomposition
    rg_df = pd.DataFrame(rgd_rows)

    # Normalize R-group SMILES: strip attachment point labels [*:N] -> *
    for col in rg_df.columns:
        if col != 'Core':
            rg_df[col] = rg_df[col].apply(convert_to_asterisks)

    # 6. Join with compound metadata
    valid_subset = subset[valid_mask].reset_index(drop=True)
    success_indices = [i for i in range(len(valid_mols)) if i not in failed]

    rg_df['scora_cmpd_id'] = valid_subset.iloc[success_indices]['scora_cmpd_id'].values
    if activity_col in compounds_df.columns:
        rg_df[activity_col] = valid_subset.iloc[success_indices][activity_col].values
    if name_col and name_col in compounds_df.columns:
        rg_df['drug_name'] = valid_subset.iloc[success_indices][name_col].values

    n_failed = len(failed)
    if n_failed > 0:
        print(f"Warning: {n_failed}/{len(valid_mols)} molecules failed R-group decomposition in series {series_id}")

    return rg_df


@dataclass
class HeatmapStyle:
    """Display options for sar_heatmap().

    These control appearance only; none of them changes which data is plotted,
    apart from the two max_* limits that cap the number of rows and columns.

    :param render_structures: Render R-group structure images on the x-axis
    :param highlight_compounds: Drug names to highlight, e.g. {'SORAFENIB': '*'}
    :param max_main_rgroups: Max R-groups on the x-axis (by frequency)
    :param max_minor_combos: Max minor position combos on the y-axis (by frequency)
    :param cmap: Matplotlib colormap name
    :param img_size: Size for R-group structure images (width, height)
    :param img_zoom: Zoom factor for structure images
    :param figsize: Figure size, auto-computed when None
    :param vmin: Colormap minimum
    :param vmax: Colormap maximum
    :param title: Figure title
    :param show_counts: Annotate cells with the observation count
    """

    render_structures: bool = True
    highlight_compounds: Optional[dict] = None
    max_main_rgroups: int = 25
    max_minor_combos: int = 25
    cmap: str = 'YlOrRd'
    img_size: Tuple[int, int] = (200, 150)
    img_zoom: float = 0.35
    figsize: Optional[Tuple[float, float]] = None
    vmin: Optional[float] = None
    vmax: Optional[float] = None
    title: Optional[str] = None
    show_counts: bool = True


def _render_structure_band(ax, matrix, main_position, n_rows, n_cols, style):
    """Draw R-group structure images below the heatmap, in place of x tick labels."""
    ax.set_xticklabels([])
    ax.set_xlabel('')
    ax.tick_params(axis='x', length=0)

    # Calculate structure band height in data coords
    # Place structures below the heatmap with a gap
    struct_gap = max(1.5, n_rows * 0.12)  # gap between heatmap and structures
    struct_y = n_rows + struct_gap  # top edge of structure band

    for i, rg_smi in enumerate(matrix.columns):
        mol = Chem.MolFromSmiles(rg_smi)
        if mol is None:
            ax.text(i + 0.5, struct_y + 0.3, rg_smi, ha='center', va='top',
                    fontsize=6, rotation=90, clip_on=False)
            continue
        img = Draw.MolToImage(mol, size=style.img_size)
        imagebox = OffsetImage(np.array(img), zoom=style.img_zoom)
        ab = AnnotationBbox(
            imagebox, (i + 0.5, struct_y),
            xycoords='data',
            frameon=False,
            box_alignment=(0.5, 0.0),
            pad=0.0
        )
        ax.add_artist(ab)

    # Expand axis limits to include structure band
    ax.set_xlim(-0.5, n_cols + 0.5)
    ax.set_ylim(n_rows + struct_gap + 4, -0.5)  # extra space below for structures

    # Add x-axis label below structures
    ax.text(n_cols / 2, n_rows + struct_gap + 3.5,
            f'{main_position} (main position)',
            ha='center', va='top', fontsize=10, clip_on=False)


def _render_ylabels(ax, matrix, position_colors):
    """Draw per-row labels, colouring each position segment separately."""
    ax.set_yticklabels([])  # Clear default text labels
    ax.tick_params(axis='y', length=0)  # Remove tick marks

    for idx, label_text in enumerate(matrix.index):
        segments = label_text.split(' | ')
        # Build a compact colored label using colored boxes per segment
        parts = []
        for segment in segments:
            pos_name = segment.split(':')[0]
            val = segment.split(':')[1] if ':' in segment else segment
            parts.append((pos_name, val))

        # Render each segment as colored text next to the row
        y_pos = idx + 0.5
        x_offset = 0
        for part_idx, (pos_name, val) in enumerate(reversed(parts)):
            color = position_colors.get(pos_name, 'black')
            label = f"{pos_name}:{val}"
            if part_idx > 0:
                label = label + "  "
            ax.text(-0.3 - x_offset, y_pos, label,
                    transform=ax.get_yaxis_transform(),
                    fontsize=7, color=color, va='center', ha='right',
                    fontweight='bold', clip_on=False)
            x_offset += len(label) * 0.013


def _highlight_drugs(ax, df, matrix, main_position, highlight_compounds):
    """Mark the cells of named reference compounds with a star and a label."""
    for drug_name, marker_style in highlight_compounds.items():
        drug_rows = df[df['drug_name'] == drug_name]
        if len(drug_rows) == 0:
            continue
        drug_main_val = drug_rows[main_position].iloc[0]
        drug_minor_val = drug_rows['minor_combo'].iloc[0]

        if drug_main_val not in matrix.columns or drug_minor_val not in matrix.index:
            continue

        x_idx = list(matrix.columns).index(drug_main_val) + 0.5
        y_idx = list(matrix.index).index(drug_minor_val) + 0.5
        ax.plot(x_idx, y_idx, marker='*', markersize=18,
                color='black', markeredgecolor='white',
                markeredgewidth=0.5, zorder=10)
        ax.annotate(
            drug_name, (x_idx, y_idx),
            xytext=(5, -5), textcoords='offset points',
            fontsize=7, fontweight='bold',
            color='black',
            bbox={'boxstyle': 'round,pad=0.2', 'facecolor': 'white',
                  'edgecolor': 'gray', 'alpha': 0.8}
        )


COLOR_PALETTE = ['#2196F3', '#F44336', '#4CAF50', '#FF9800', '#9C27B0',
                 '#00BCD4', '#795548', '#607D8B']


def _build_minor_combos(df, minor_positions):
    """Label each row by its combination of minor R-group positions.

    :return: Tuple of (minor_combo Series, {position: colour})
    """
    position_colors = {
        pos: COLOR_PALETTE[i % len(COLOR_PALETTE)]
        for i, pos in enumerate(minor_positions)
    }

    def build_minor_label(row):
        parts = [f"{pos}:{_clean_rgroup_label(row.get(pos, '[H]*'))}"
                 for pos in minor_positions]
        return ' | '.join(parts)

    return df.apply(build_minor_label, axis=1), position_colors


def _build_sar_matrix(df, main_position, activity_col, agg_func, style):
    """Pivot the filtered data into the activity matrix and the count matrix.

    Rows and columns are limited to the most frequent values and ordered by
    frequency.

    :return: Tuple of (matrix, count_matrix)
    """
    # --- Filter to top N by frequency ---
    top_main = df[main_position].value_counts().head(style.max_main_rgroups).index.tolist()
    top_minor = df['minor_combo'].value_counts().head(style.max_minor_combos).index.tolist()

    df_filtered = df[df[main_position].isin(top_main) & df['minor_combo'].isin(top_minor)]

    # --- Pivot to SAR matrix ---
    matrix = df_filtered.pivot_table(
        index='minor_combo', columns=main_position,
        values=activity_col, aggfunc=agg_func,
    )
    count_matrix = df_filtered.pivot_table(
        index='minor_combo', columns=main_position,
        values=activity_col, aggfunc='count',
    )

    # Reorder columns and rows by frequency
    ordered_main = [c for c in top_main if c in matrix.columns]
    ordered_minor = [r for r in top_minor if r in matrix.index]
    matrix = matrix.loc[ordered_minor, ordered_main]
    count_matrix = count_matrix.reindex(index=ordered_minor, columns=ordered_main)

    return matrix, count_matrix


def sar_heatmap(rgroup_df, main_position, minor_positions,
                activity_col='pchembl_value_mean_BF',
                agg_func='mean',
                style=None,
                ax=None):
    """
    Create a SAR heatmap with R-group structures on x-axis and combined minor positions on y-axis.

    :param rgroup_df: DataFrame from decompose_series_per_molecule() with R-group + activity columns
    :param main_position: str, R-group position for x-axis (e.g., 'R3' -- the one with many variants)
    :param minor_positions: list[str], R-group positions combined on y-axis (e.g., ['R1', 'R2'])
    :param activity_col: str, column name for activity values (used for coloring)
    :param agg_func: str, aggregation function for duplicate R-group combinations ('mean', 'median')
    :param style: HeatmapStyle with the display options (defaults to HeatmapStyle())
    :param ax: matplotlib Axes or None (creates new figure if None)
    :return: matplotlib Figure
    """
    if style is None:
        style = HeatmapStyle()

    # Local aliases keep the plotting code below unchanged.
    render_structures = style.render_structures
    highlight_compounds = style.highlight_compounds
    figsize = style.figsize
    title = style.title
    show_counts = style.show_counts

    df = rgroup_df.copy()

    # Filter to rows with valid activity data
    df = df[df[activity_col].notna()].copy()

    # --- Step A: Build minor_combo column ---
    df['minor_combo'], position_colors = _build_minor_combos(df, minor_positions)

    # --- Steps B & C: Filter to top N by frequency, then pivot ---
    matrix, count_matrix = _build_sar_matrix(df, main_position, activity_col,
                                             agg_func, style)

    # --- Step D: Create figure ---
    n_cols = len(matrix.columns)
    n_rows = len(matrix.index)

    if figsize is None:
        w = max(10, n_cols * 0.8 + 6)
        h = max(8, n_rows * 0.6 + (6 if render_structures else 2))
        figsize = (w, h)

    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.get_figure()

    # Build annotation array (count per cell)
    annot = None
    if show_counts:
        annot = count_matrix.fillna(0).astype(int).replace(0, '').astype(str)
        annot = annot.replace('0', '')

    # Draw heatmap
    sns.heatmap(
        matrix, cmap=style.cmap, ax=ax,
        mask=matrix.isna(),
        vmin=style.vmin, vmax=style.vmax,
        annot=annot if show_counts else None,
        fmt='s' if show_counts else '',
        annot_kws={'fontsize': 7, 'color': 'black'},
        cbar_kws={'label': activity_col, 'shrink': 0.8},
        linewidths=0.5, linecolor='white'
    )

    # --- Step E: Render R-group structures on x-axis ---
    if render_structures:
        _render_structure_band(ax, matrix, main_position, n_rows, n_cols, style)
    else:
        ax.set_xticklabels([_clean_rgroup_label(s) for s in matrix.columns],
                           rotation=45, ha='right', fontsize=8)

    # --- Step F: Color-coded y-axis labels ---
    _render_ylabels(ax, matrix, position_colors)

    # Add legend for position colors
    legend_patches = [mpatches.Patch(color=position_colors[pos], label=pos)
                      for pos in minor_positions]
    ax.legend(handles=legend_patches, title='Position', loc='upper left',
              bbox_to_anchor=(1.15, 1.0), fontsize=8, title_fontsize=9)

    # --- Step G: Highlight drug compounds ---
    if highlight_compounds and 'drug_name' in df.columns:
        _highlight_drugs(ax, df, matrix, main_position, highlight_compounds)

    # --- Step H: Title and labels ---
    if title:
        ax.set_title(title, fontsize=12, fontweight='bold', pad=10)
    if not render_structures:
        ax.set_xlabel(f'{main_position} (main position)', fontsize=10)
    ax.set_ylabel('Minor position combinations', fontsize=10)

    fig.tight_layout()
    return fig
