#!/usr/bin/env python3
"""
Draw the example-series panels of the SCORA manuscript.

Panels (manuscript figure in brackets):
  series1457_core.png, series1457_members.png   [Fig 3a]  hybrid clustering, ChEMBL33
  series258_core.png, series258_sar_heatmap.png [Fig 5]   hierarchical clustering, VEGFR2
  series58_core.png, series58_members.png,
  series58_pchembl_dist.png                     [Fig 6]   hierarchical clustering, VEGFR2

The panels were arranged into the published multi-panel figures by hand.

Usage (from the repository root):
    uv run python paper/sar_figures.py
"""

from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw, rdDepictor
from rdkit.Chem import rdRGroupDecomposition

from scora.sar import HeatmapStyle, decompose_series_per_molecule, sar_heatmap

RDLogger.DisableLog('rdApp.*')
rdDepictor.SetPreferCoordGen(True)

PAPER_DIR = Path(__file__).resolve().parent
DATA_DIR = PAPER_DIR / "data"
FIGS_DIR = PAPER_DIR / "figs"
FIGS_DIR.mkdir(parents=True, exist_ok=True)

ACTIVITY_COL = 'pchembl_value_mean_BF'
NAME_COL = 'parent_pref_name'


def load_results(folder):
    clusters = pd.read_parquet(DATA_DIR / folder / "clusters.parquet")
    compounds = pd.read_parquet(DATA_DIR / folder / "compounds.parquet")
    return clusters, compounds


def series_members(series_id, clusters, compounds):
    row = clusters[clusters.mcs_cluster_id == series_id].iloc[0]
    members = compounds[compounds.scora_cmpd_id.isin(row.mcs_mol_ids)]
    return row.SMARTS, members


def draw_core(smarts, members, save_path, template_index=None):
    """Draw the specific core with its labelled R-group positions (R1:1, R2:2, ...).

    By default all members are decomposed together, so every variable position is labelled.
    With template_index, only the positions substituted in that one member are labelled.
    """
    smiles = members.SMILES if template_index is None else members.SMILES.iloc[[template_index]]
    rgd, _ = rdRGroupDecomposition.RGroupDecompose(
        [Chem.MolFromSmarts(smarts)], [Chem.MolFromSmiles(s) for s in smiles],
        asRows=False, asSmiles=False,
    )
    core = rgd['Core'][0]
    rdDepictor.Compute2DCoords(core)
    Draw.MolToFile(core, str(save_path), size=(450, 350))
    print(f"  Saved: {save_path}")


def draw_members(smarts, members, save_path, n=24, per_row=6):
    """Draw series members, named compounds first, with the core highlighted.

    The hybrid-clustering input carries no compound names; its members are drawn in file order.
    """
    if NAME_COL in members:
        ordered = members.assign(_named=members[NAME_COL].notna())
        ordered = ordered.sort_values(['_named', NAME_COL], ascending=[False, True]).head(n)
        legends = [name if isinstance(name, str) else '' for name in ordered[NAME_COL]]
    else:
        ordered = members.head(n)
        legends = None
    query = Chem.MolFromSmarts(smarts)
    mols = [Chem.MolFromSmiles(s) for s in ordered.SMILES]
    # Draw every member with its core in the same orientation as the first one.
    reference = mols[0]
    rdDepictor.Compute2DCoords(reference)
    for mol in mols[1:]:
        rdDepictor.GenerateDepictionMatching2DStructure(
            mol, reference, refPatt=query, acceptFailure=True
        )
    highlights = [list(m.GetSubstructMatch(query)) for m in mols]
    img = Draw.MolsToGridImage(
        mols, molsPerRow=per_row, subImgSize=(250, 200),
        legends=legends, highlightAtomLists=highlights,
    )
    img.save(save_path)
    print(f"  Saved: {save_path}")


def draw_activity_histogram(series_id, members, save_path):
    values = members[ACTIVITY_COL].dropna()
    median = values.median()
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.hist(values, bins=20, color='#4C72B0', edgecolor='white')
    ax.axvline(median, color='red', linestyle='--', linewidth=1.5)
    ax.text(median, ax.get_ylim()[1] * 0.95, f' median={median:.1f}', color='red',
            fontsize=9, fontweight='bold', va='top')
    ax.set_xlabel('pChEMBL Value (pIC$_{50}$)', fontweight='bold')
    ax.set_ylabel('Number of Compounds', fontweight='bold')
    ax.set_title(f'Series {series_id}: pIC$_{{50}}$ Distribution', fontweight='bold')
    ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {save_path}")


def fig3a_hybrid_series(series_id=1457):
    clusters, compounds = load_results("hybrid_clustering")
    smarts, members = series_members(series_id, clusters, compounds)
    draw_core(smarts, members, FIGS_DIR / f"series{series_id}_core.png")
    draw_members(smarts, members, FIGS_DIR / f"series{series_id}_members.png", n=16, per_row=4)


def fig5_sar_heatmap(series_id=258):
    clusters, compounds = load_results("mcs_clustering")
    smarts, members = series_members(series_id, clusters, compounds)
    draw_core(smarts, members, FIGS_DIR / f"series{series_id}_core.png")
    rgroup_df = decompose_series_per_molecule(
        series_id, clusters, compounds,
        smiles_col='SMILES', activity_col=ACTIVITY_COL, name_col=NAME_COL,
    )
    style = HeatmapStyle(
        highlight_compounds={'SORAFENIB': '*', 'REGORAFENIB': '*'},
        cmap='RdYlGn',  # green = potent, red = weak, as in the manuscript
        img_size=(150, 150),
        figsize=(36, 12),
        title=f'SAR Heatmap - Series {series_id}',
    )
    fig = sar_heatmap(
        rgroup_df, main_position='R3', minor_positions=['R1', 'R2'],
        activity_col=ACTIVITY_COL, style=style,
    )
    save_path = FIGS_DIR / f"series{series_id}_sar_heatmap.png"
    fig.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {save_path}")


def fig6_series_overview(series_id=58):
    clusters, compounds = load_results("mcs_clustering")
    smarts, members = series_members(series_id, clusters, compounds)
    draw_core(smarts, members, FIGS_DIR / f"series{series_id}_core.png")
    draw_members(smarts, members, FIGS_DIR / f"series{series_id}_members.png")
    draw_activity_histogram(series_id, members, FIGS_DIR / f"series{series_id}_pchembl_dist.png")


def main():
    print("Fig 3a: hybrid series 1457")
    fig3a_hybrid_series()
    print("Fig 5: VEGFR2 series 258")
    fig5_sar_heatmap()
    print("Fig 6: VEGFR2 series 58")
    fig6_series_overview()


if __name__ == '__main__':
    main()
