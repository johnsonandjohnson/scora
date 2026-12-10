#!/usr/bin/env python3
"""
Analyze hybrid clustering results from SCORA and generate figures.

Produces 7 figure panels (manuscript figure in brackets):
1. Core properties histograms (num_atoms, num_rings, num_rotatable_bonds)  [Fig 3c]
2. Binned molecules per core pie chart                                    [Fig 3b]
3. Target class nested pie chart (L1 inner, L2 outer)                     [Fig 4a]
4. UpSet plot of target class overlaps across series                      [Fig 4b]
5. R-group properties (2x2: num_atoms, num_rings, mw, num_rotatable_bonds) [not in the manuscript]
6. Transformation log-scale histogram                                     [Fig 7a]
7. Top 50 most common R-groups grid                                       [Fig 7b]

Usage (from the repository root):
    uv run --with upsetplot python paper/analyze_hybrid_results.py
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')  # Non-interactive backend for saving figures
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from collections import defaultdict
from tqdm import tqdm

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Draw
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

from upsetplot import from_contents, UpSet

# ============================================================
# Publication Style
# ============================================================
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 10,
    'axes.titlesize': 12,
    'axes.labelsize': 11,
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.linewidth': 0.8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'figure.dpi': 150,
    'savefig.dpi': 150,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.1,
})

# Consistent color palette
HIST_COLOR = '#4C72B0'
HIST_EDGE = '#2F4F7F'
ACCENT_COLOR = '#DD5548'
KDE_COLOR = '#C44E52'


# ============================================================
# Configuration
# ============================================================
PAPER_DIR = Path(__file__).resolve().parent
DATA_DIR = PAPER_DIR / "data"
CLUSTERING_DIR = DATA_DIR / "hybrid_clustering"
COMPOUNDS_FILE = DATA_DIR / "ChEMBL33_CTI_literature_only_BF_100_cmpds.csv.gz"
TARGETS_FILE = DATA_DIR / "ChEMBL33_CTI_literature_only_BF_100_target_cmpd_pairs.csv.gz"
FIGS_DIR = PAPER_DIR / "figs"
FIGS_DIR.mkdir(parents=True, exist_ok=True)

L1_CLASSES = ['Enzyme', 'Membrane receptor', 'Ion channel',
              'Transcription factor', 'Epigenetic regulator']


# ============================================================
# Data Loading
# ============================================================
def load_data():
    """Load clustering results, original compound data, and target data."""
    print("Loading clustering results...")
    clusters = pd.read_parquet(CLUSTERING_DIR / "clusters.parquet")
    compounds = pd.read_parquet(CLUSTERING_DIR / "compounds.parquet")
    rgroup_summary = pd.read_parquet(CLUSTERING_DIR / "rgroup_summary.parquet")

    print("Loading original compound data...")
    original_cmpds = pd.read_csv(COMPOUNDS_FILE)

    print("Loading target-compound pair data...")
    targets = pd.read_csv(TARGETS_FILE)

    print(f"  Clusters: {len(clusters)} series")
    print(f"  Compounds: {len(compounds)} molecules")
    print(f"  R-groups: {len(rgroup_summary)} unique")
    print(f"  Target pairs: {len(targets)}")

    return clusters, compounds, rgroup_summary, original_cmpds, targets


def build_id_mapping(compounds, original_cmpds):
    """
    Build mapping from scora_cmpd_id to parent_molregno.
    SCORA assigns scora_cmpd_id as the row index of the input file,
    so we merge on SMILES to recover the original compound ID.
    """
    # The original file column was renamed to SMILES by SCORA,
    # and original_cmpds has canonical_smiles
    mapping = compounds[['scora_cmpd_id', 'SMILES']].merge(
        original_cmpds[['parent_molregno', 'canonical_smiles']],
        left_on='SMILES', right_on='canonical_smiles',
        how='left'
    )
    return dict(zip(mapping['scora_cmpd_id'], mapping['parent_molregno']))


# ============================================================
# Core Property Analysis
# ============================================================
def extract_specific_core(smarts_str, smi_list):
    """Extract the first specific core SMILES from a SMARTS pattern."""
    smarts_mol = Chem.MolFromSmarts(smarts_str)
    if smarts_mol is None:
        return None

    for smi in smi_list[:20]:  # Try first 20 molecules
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        match_atoms = mol.GetSubstructMatch(smarts_mol)
        if not match_atoms:
            continue
        try:
            frag_smi = Chem.MolFragmentToSmiles(
                mol, match_atoms, kekuleSmiles=True, isomericSmiles=False
            )
            # Sanitize
            frag_mol = Chem.MolFromSmiles(frag_smi)
            if frag_mol is not None:
                return Chem.MolToSmiles(frag_mol, canonical=True)
        except Exception:
            continue
    return None


def compute_core_properties(clusters, compounds):
    """Compute num_rings and num_rotatable_bonds for each series' representative core."""
    print("Computing core properties...")
    num_rings = []
    num_rotatable_bonds = []

    # Build a fast lookup: scora_cmpd_id -> SMILES
    id_to_smi = dict(zip(compounds['scora_cmpd_id'], compounds['SMILES']))

    for _, row in tqdm(clusters.iterrows(), total=len(clusters), desc="Core properties"):
        mol_ids = row['mcs_mol_ids']
        if isinstance(mol_ids, str):
            import ast
            mol_ids = ast.literal_eval(mol_ids)

        # Get SMILES for first few molecules in this series
        smi_list = [id_to_smi[mid] for mid in mol_ids[:20] if mid in id_to_smi]

        core_smi = extract_specific_core(row['SMARTS'], smi_list)
        if core_smi:
            mol = Chem.MolFromSmiles(core_smi)
            num_rings.append(mol.GetRingInfo().NumRings())
            num_rotatable_bonds.append(Lipinski.NumRotatableBonds(mol))
        else:
            num_rings.append(np.nan)
            num_rotatable_bonds.append(np.nan)

    clusters['num_rings'] = num_rings
    clusters['num_rotatable_bonds'] = num_rotatable_bonds
    return clusters


# ============================================================
# Target Class Analysis
# ============================================================
def get_dominant_targets(mol_ids, id_map, target_df):
    """Get the dominant target and target classes for a set of molecule IDs."""
    molregnos = [id_map.get(mid) for mid in mol_ids if id_map.get(mid) is not None]
    sub = target_df[target_df['parent_molregno'].isin(molregnos)]

    # Normalize L1 classes
    sub = sub.copy()
    sub['target_class_l1'] = sub['target_class_l1'].apply(
        lambda x: x if x in L1_CLASSES else 'Other'
    )
    sub.loc[sub['target_class_l1'] == 'Other', 'target_class_l2'] = 'Other'

    results = []
    for col in ['target_pref_name', 'target_class_l1', 'target_class_l2']:
        vc = sub[col].value_counts()
        results.append(vc.index[0] if len(vc) > 0 else 'None')
    return results


def annotate_target_classes(clusters, compounds, id_map, targets):
    """Annotate each series with its dominant target class."""
    print("Annotating target classes...")
    dominant_target = []
    dominant_l1 = []
    dominant_l2 = []

    for _, row in tqdm(clusters.iterrows(), total=len(clusters), desc="Target annotation"):
        mol_ids = row['mcs_mol_ids']
        if isinstance(mol_ids, str):
            import ast
            mol_ids = ast.literal_eval(mol_ids)

        result = get_dominant_targets(mol_ids, id_map, targets)
        dominant_target.append(result[0])
        dominant_l1.append(result[1])
        dominant_l2.append(result[2])

    clusters['dominant_target'] = dominant_target
    clusters['dominant_target_class_l1'] = dominant_l1
    clusters['dominant_target_class_l2'] = dominant_l2
    return clusters


def get_targets_per_cluster(clusters, id_map, targets):
    """Build dict of {target_class_l1: set(cluster_ids)} for UpSet plot."""
    ans = defaultdict(set)
    for _, row in clusters.iterrows():
        mol_ids = row['mcs_mol_ids']
        if isinstance(mol_ids, str):
            import ast
            mol_ids = ast.literal_eval(mol_ids)

        molregnos = [id_map.get(mid) for mid in mol_ids if id_map.get(mid) is not None]
        sub = targets[targets['parent_molregno'].isin(molregnos)]

        for tc in sub['target_class_l1'].dropna().unique():
            key = tc if tc in L1_CLASSES else 'Other'
            ans[key].add(row['mcs_cluster_id'])

    return ans


# ============================================================
# Figure Generation
# ============================================================
def fig1_core_properties(clusters, save_path):
    """Figure 1: Core properties histograms (num_atoms, num_rings, num_rotatable_bonds)."""
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.5))

    props = [
        ('num_atoms', 'Heavy Atom Count'),
        ('num_rings', 'Ring Count'),
        ('num_rotatable_bonds', 'Rotatable Bond Count'),
    ]

    for idx, (col, xlabel) in enumerate(props):
        ax = axs[idx]
        data = clusters[col].dropna()

        sns.histplot(data=data, ax=ax, color=HIST_COLOR, edgecolor=HIST_EDGE,
                     linewidth=0.5, stat='count')

        # Add median line
        med = data.median()
        ax.axvline(med, color=ACCENT_COLOR, ls='--', lw=1.2)
        ax.text(med, 0.92, f'median={med:.0f}',
                ha='left', va='top', fontsize=8, color=ACCENT_COLOR,
                transform=ax.get_xaxis_transform())

        ax.set_xlabel(xlabel)
        ax.set_ylabel('Number of Series' if idx == 0 else '')
        ax.text(-0.08, 1.05, chr(97 + idx), transform=ax.transAxes,
                fontsize=14, fontweight='bold', va='top')

    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)
    print(f"  Saved: {save_path}")


def fig2_molecules_per_core_pie(clusters, save_path):
    """Figure 2: Pie chart of binned number of molecules per core."""
    bins = [-np.inf, 50, 100, 200, 500, np.inf]
    labels = ['<50', '50\u2013100', '100\u2013200', '200\u2013500', '>500']
    colors = ['#4C72B0', '#55A868', '#C44E52', '#8172B2', '#CCB974']

    clusters['binned_num_mols'] = pd.cut(clusters['cluster_size'], bins=bins, labels=labels)
    counts = clusters['binned_num_mols'].value_counts().sort_index()

    fig, ax = plt.subplots(figsize=(7, 6))

    def autopct_with_count(pct):
        total_n = sum(counts)
        cnt = int(round(pct * total_n / 100.0))
        return f'{pct:.1f}%\n(n={cnt:,})'

    wedges, texts, autotexts = ax.pie(
        counts, labels=counts.index, autopct=autopct_with_count,
        colors=colors, startangle=90,
        wedgeprops=dict(edgecolor='white', linewidth=1.5),
        pctdistance=0.65, labeldistance=1.12,
        textprops={'fontsize': 10}
    )
    for at in autotexts:
        at.set_fontsize(8)

    ax.set_title("Distribution of Series by Molecule Count", fontsize=13, fontweight='bold', pad=15)

    fig.savefig(save_path)
    plt.close(fig)
    print(f"  Saved: {save_path}")


def fig3_target_class_pie(clusters, save_path):
    """Figure 3: Nested pie chart — inner ring L1, outer ring L2 with annotated labels."""
    import colorsys

    categories = L1_CLASSES + ['Other']
    color_map = {
        "Enzyme": "#d62728",
        "Membrane receptor": "#ff7f0e",
        "Ion channel": "#bcbd22",
        "Transcription factor": "#17becf",
        "Epigenetic regulator": "#9467bd",
        "Other": "#7f7f7f"
    }

    # Inner ring: L1 sizes
    l1_counts = clusters['dominant_target_class_l1'].value_counts()
    inner_sizes = [l1_counts.get(cat, 0) for cat in categories]
    inner_colors = [color_map[cat] for cat in categories]

    # Outer ring: L2 sizes grouped by L1, with shade variations
    outer_sizes = []
    outer_colors = []
    outer_labels = []

    def _shades(hex_color, n):
        """Generate n shades from a base color (lighter to darker)."""
        r, g, b = int(hex_color[1:3], 16)/255, int(hex_color[3:5], 16)/255, int(hex_color[5:7], 16)/255
        h, l, s = colorsys.rgb_to_hls(r, g, b)
        shades = []
        for i in range(n):
            # Vary lightness from brighter to darker
            factor = 0.35 + 0.5 * i / max(n - 1, 1)
            new_l = min(max(l * (1.3 - factor), 0.2), 0.85)
            nr, ng, nb = colorsys.hls_to_rgb(h, new_l, s)
            shades.append(f"#{int(nr*255):02x}{int(ng*255):02x}{int(nb*255):02x}")
        return shades

    for cat in categories:
        sub = clusters[clusters['dominant_target_class_l1'] == cat]
        l2_counts = sub['dominant_target_class_l2'].value_counts()
        shades = _shades(color_map[cat], len(l2_counts))
        for idx, (l2_name, count) in enumerate(l2_counts.items()):
            outer_sizes.append(count)
            outer_colors.append(shades[idx] if shades else color_map[cat])
            outer_labels.append(f"{l2_name} ({count})")

    fig, ax = plt.subplots(figsize=(14, 10), subplot_kw={'aspect': 'equal'})

    # Inner ring (L1)
    inner_wedges, _ = ax.pie(
        inner_sizes, radius=0.85, colors=inner_colors,
        wedgeprops=dict(width=0.3, edgecolor='w', linewidth=1.5),
        startangle=90
    )

    # Outer ring (L2)
    outer_wedges, _ = ax.pie(
        outer_sizes, radius=1.25, colors=outer_colors,
        wedgeprops=dict(width=0.3, edgecolor='w', linewidth=1.0),
        startangle=90
    )

    # Annotate outer ring with leader lines
    for i, (wedge, label) in enumerate(zip(outer_wedges, outer_labels)):
        ang = (wedge.theta2 + wedge.theta1) / 2.0
        ang_rad = np.deg2rad(ang)

        # Skip very small slices
        if outer_sizes[i] / sum(outer_sizes) < 0.015:
            continue

        # Point on outer edge of the outer ring
        x = 1.3 * np.cos(ang_rad)
        y = 1.3 * np.sin(ang_rad)

        # Label position further out
        x_text = 1.65 * np.cos(ang_rad)
        y_text = 1.65 * np.sin(ang_rad)

        ha = 'left' if x_text >= 0 else 'right'

        ax.annotate(
            label,
            xy=(x, y),
            xytext=(x_text, y_text),
            fontsize=7,
            ha=ha, va='center',
            arrowprops=dict(
                arrowstyle='-',
                color='gray',
                lw=0.8,
                connectionstyle='arc3,rad=0.1'
            )
        )

    # Legend for L1 classes (bottom right)
    total = sum(inner_sizes)
    legend_labels = [
        f"{cat} ({inner_sizes[i]:,} / {inner_sizes[i]/total*100:.1f}%)"
        for i, cat in enumerate(categories) if inner_sizes[i] > 0
    ]
    legend_wedges = [
        inner_wedges[i] for i, cat in enumerate(categories) if inner_sizes[i] > 0
    ]
    ax.legend(
        legend_wedges, legend_labels,
        title="Target Class (L1)",
        loc="lower right",
        bbox_to_anchor=(1.35, -0.05),
        fontsize=9,
        title_fontsize=10,
        frameon=True,
        fancybox=True,
        shadow=False,
        edgecolor='lightgray'
    )

    ax.set_title("Dominant Target Class Distribution Across Series\n(Inner: L1, Outer: L2)",
                  fontsize=13, fontweight='bold', pad=20)

    fig.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {save_path}")


def fig4_upset_plot(clusters, id_map, targets, save_path):
    """Figure 4: UpSet plot of target class overlaps across series."""
    target_cores = get_targets_per_cluster(clusters, id_map, targets)
    upset_data = from_contents({k: v for k, v in target_cores.items()})

    upset = UpSet(
        upset_data, subset_size="count",
        show_counts=True,
        sort_categories_by='input',
        sort_by='degree',
        min_subset_size=45
    )
    upset.style_subsets(min_degree=1, facecolor="#93E1D8")
    upset.style_subsets(min_degree=2, facecolor="#83c9f4")
    upset.style_subsets(min_degree=3, facecolor="#FFA69E")

    fig = plt.figure(figsize=(12, 6))
    upset.plot(fig=fig)
    fig.savefig(save_path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved: {save_path}")


def fig5_rgroup_properties(rgroup_summary, save_path):
    """Figure 5: R-group properties (2x2 grid)."""
    print("Computing R-group properties...")
    num_atoms = []
    num_rings = []
    mw = []
    num_rotatable_bonds = []

    for smi in tqdm(rgroup_summary['Rgroup_SMILES'], desc="R-group properties"):
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            num_atoms.append(mol.GetNumHeavyAtoms())
            num_rings.append(mol.GetRingInfo().NumRings())
            mw.append(Descriptors.MolWt(mol))
            num_rotatable_bonds.append(Lipinski.NumRotatableBonds(mol))
        else:
            num_atoms.append(np.nan)
            num_rings.append(np.nan)
            mw.append(np.nan)
            num_rotatable_bonds.append(np.nan)

    rgroup_summary['num_atoms'] = num_atoms
    rgroup_summary['num_rings'] = num_rings
    rgroup_summary['mw'] = mw
    rgroup_summary['num_rotatable_bonds'] = num_rotatable_bonds

    fig, axs = plt.subplots(2, 2, figsize=(9, 8))

    props = [
        ('num_atoms', 'Heavy Atom Count', False),
        ('num_rings', 'Ring Count', True),
        ('mw', 'Molecular Weight (Da)', False),
        ('num_rotatable_bonds', 'Rotatable Bond Count', True),
    ]

    for idx, (col, xlabel, discrete) in enumerate(props):
        ax = axs[idx // 2, idx % 2]
        data = rgroup_summary[col].dropna()

        sns.histplot(data=data, ax=ax, color=HIST_COLOR, edgecolor=HIST_EDGE,
                     linewidth=0.4, stat='count', discrete=discrete)

        med = data.median()
        ax.axvline(med, color=ACCENT_COLOR, ls='--', lw=1.2)
        ax.text(med, 0.92, f'median={med:.1f}',
                ha='left', va='top', fontsize=8, color=ACCENT_COLOR,
                transform=ax.get_xaxis_transform())

        ax.set_xlabel(xlabel)
        ax.set_ylabel('Count' if idx % 2 == 0 else '')
        ax.text(-0.08, 1.05, chr(97 + idx), transform=ax.transAxes,
                fontsize=14, fontweight='bold', va='top')

    fig.suptitle("R-group Properties", fontsize=14, fontweight='bold', y=1.01)
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)
    print(f"  Saved: {save_path}")

    return rgroup_summary


def fig6_transformation_log_histogram(rgroup_summary, save_path):
    """Figure 6: Transformation count distribution (log scale)."""
    rg = rgroup_summary[rgroup_summary['Transformations'] > 0].copy()
    rg['log10_trans'] = rg['Transformations'].apply(np.log10)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    sns.histplot(data=rg, x="log10_trans", color=HIST_COLOR, edgecolor=HIST_EDGE,
                 linewidth=0.4, kde=True, ax=ax)

    med = rg['log10_trans'].median()
    ax.axvline(med, color=ACCENT_COLOR, ls='--', lw=1.2)
    ax.text(med + 0.05, 0.92,
            f'median={10**med:.0f}', ha='left', va='top',
            fontsize=9, color=ACCENT_COLOR,
            transform=ax.get_xaxis_transform())

    ax.set_title("Distribution of R-group Transformations", fontsize=13, fontweight='bold')
    ax.set_xlabel(r"Transformation Count ($\log_{10}$ scale)")
    ax.set_ylabel("Number of R-groups")

    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)
    print(f"  Saved: {save_path}")


def fig7_top_rgroups(rgroup_summary, save_path, top_n=50):
    """Figure 7: Grid image of top N most common R-groups."""
    top = rgroup_summary.sort_values('Transformations', ascending=False).head(top_n)

    mols = []
    legends = []
    for _, row in top.iterrows():
        mol = Chem.MolFromSmiles(row['Rgroup_SMILES'])
        if mol is not None:
            mols.append(mol)
            legends.append(f"{int(row['Transformations']):,}")
        else:
            # Placeholder for unparseable SMILES
            mols.append(Chem.MolFromSmiles('*'))
            legends.append(f"{int(row['Transformations']):,}")

    img = Draw.MolsToGridImage(
        mols, legends=legends,
        molsPerRow=10, subImgSize=(150, 150),
        useSVG=False
    )
    img.save(save_path)
    print(f"  Saved: {save_path}")


# ============================================================
# Main
# ============================================================
def main():
    print("=" * 60)
    print("ChEMBL33 Hybrid Clustering Analysis")
    print("=" * 60)

    # Load data
    clusters, compounds, rgroup_summary, original_cmpds, targets = load_data()

    # Build ID mapping (scora_cmpd_id -> parent_molregno)
    print("\nBuilding ID mapping...")
    id_map = build_id_mapping(compounds, original_cmpds)
    print(f"  Mapped {sum(1 for v in id_map.values() if pd.notna(v))}/{len(id_map)} compound IDs")

    # Compute core properties
    clusters = compute_core_properties(clusters, compounds)

    # Annotate target classes
    clusters = annotate_target_classes(clusters, compounds, id_map, targets)

    # Generate figures
    print("\n" + "=" * 60)
    print("Generating figures...")
    print("=" * 60)

    fig1_core_properties(clusters, FIGS_DIR / "core_properties.png")
    fig2_molecules_per_core_pie(clusters, FIGS_DIR / "molecules_per_core_pie.png")
    fig3_target_class_pie(clusters, FIGS_DIR / "target_class_pie.png")
    fig4_upset_plot(clusters, id_map, targets, FIGS_DIR / "target_class_upset.png")
    rgroup_summary = fig5_rgroup_properties(rgroup_summary, FIGS_DIR / "rgroup_properties.png")
    fig6_transformation_log_histogram(rgroup_summary, FIGS_DIR / "rgroup_transformations_log.png")
    fig7_top_rgroups(rgroup_summary, FIGS_DIR / "top_50_rgroups.png")

    print("\n" + "=" * 60)
    print("All figures saved to:", FIGS_DIR)
    print("=" * 60)

    # Print summary
    print("\nSummary:")
    print(f"  Total series: {len(clusters)}")
    print(f"  Median cluster size: {clusters['cluster_size'].median():.0f}")
    print(f"  Median core atoms: {clusters['num_atoms'].median():.0f}")
    print(f"  Total unique R-groups: {len(rgroup_summary)}")

    l1_counts = clusters['dominant_target_class_l1'].value_counts()
    print("\n  Target class distribution:")
    for cls, count in l1_counts.items():
        print(f"    {cls}: {count} series ({count/len(clusters)*100:.1f}%)")


if __name__ == '__main__':
    main()
