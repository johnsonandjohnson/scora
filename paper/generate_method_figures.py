#!/usr/bin/env python3
"""
Generate publication-ready methodology diagrams for SCORA manuscript.

Figures:
  Fig 1:  SCORA overall workflow
  Fig 2a: Hierarchical MCS clustering flowchart
  Fig 2b: Hybrid BitBIRCH-Hierarchical MCS flowchart

Usage (from the repository root):
    uv run python paper/generate_method_figures.py
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from pathlib import Path

FIGS_DIR = Path(__file__).resolve().parent / "figs"
FIGS_DIR.mkdir(parents=True, exist_ok=True)
DPI = 300

# ============================================================
# Color palette
# ============================================================
C = {
    'input':    '#4A90D9',
    'fp':       '#5BA0E0',
    'cluster':  '#E8734A',
    'mcs':      '#D64545',
    'series':   '#2EAF6E',
    'assign':   '#3EAA78',
    'rgroup':   '#9B59B6',
    'network':  '#8E44AD',
    'decision': '#F5C842',
    'fallback': '#E67E22',
    'text':     '#2C3E50',
    'arrow':    '#566573',
    'fade':     '#95A5A6',
}


# ============================================================
# Drawing helpers
# ============================================================
def _box(ax, x, y, w, h, text, color, fs=8.5, bold=False, tc='white'):
    """Rounded rectangle with centred text."""
    p = FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                       boxstyle="round,pad=0.08", facecolor=color,
                       edgecolor='white', linewidth=1.3, zorder=2)
    ax.add_patch(p)
    ax.text(x, y, text, ha='center', va='center', fontsize=fs,
            color=tc, weight='bold' if bold else 'normal', zorder=3)


def _diamond(ax, x, y, w, h, text, color=None, fs=7.5, tc=None):
    """Diamond decision node."""
    if color is None:
        color = C['decision']
    if tc is None:
        tc = C['text']
    pts = [(x, y + h / 2), (x + w / 2, y), (x, y - h / 2), (x - w / 2, y)]
    d = plt.Polygon(pts, facecolor=color, edgecolor='white', lw=1.3, zorder=2)
    ax.add_patch(d)
    ax.text(x, y, text, ha='center', va='center', fontsize=fs,
            color=tc, weight='bold', zorder=3)


def _arr(ax, x1, y1, x2, y2, label=None, color=None, lw=1.5,
         cs='arc3,rad=0', lab_side='above', lab_offset=0.12):
    """Arrow with optional label."""
    if color is None:
        color = C['arrow']
    a = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>',
                        connectionstyle=cs, color=color, lw=lw,
                        mutation_scale=12, zorder=1)
    ax.add_patch(a)
    if label:
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        va = 'bottom' if lab_side == 'above' else 'top'
        off = lab_offset if lab_side == 'above' else -lab_offset
        ax.text(mx, my + off, label, ha='center', va=va,
                fontsize=6.5, color=C['text'], style='italic', zorder=3)


def _elbow_v(ax, x1, y1, x2, y2, color=None, lw=1.0):
    """Elbow connector: vertical then horizontal."""
    if color is None:
        color = C['fade']
    ax.plot([x1, x1], [y1, y2], lw=lw, color=color, zorder=1)
    _arr(ax, x1, y2, x2, y2, color=color, lw=lw)


def _elbow_h(ax, x1, y1, x2, y2, color=None, lw=1.0):
    """Elbow connector: horizontal then vertical."""
    if color is None:
        color = C['fade']
    ax.plot([x1, x2], [y1, y1], lw=lw, color=color, zorder=1)
    _arr(ax, x2, y1, x2, y2, color=color, lw=lw)


def _complexity(ax, x, y, text, warn=False):
    """Small complexity badge."""
    fc = '#FDEDEC' if warn else '#ECF0F1'
    tc = '#E74C3C' if warn else '#7F8C8D'
    ax.text(x, y, text, ha='center', va='center', fontsize=7,
            color=tc, style='italic', weight='bold' if warn else 'normal',
            bbox=dict(boxstyle='round,pad=0.2', facecolor=fc, edgecolor='none'))


# ============================================================
# Figure 1: SCORA Overall Workflow
# ============================================================
def fig1_workflow(save_path):
    fig, ax = plt.subplots(figsize=(15, 4.5))
    ax.set_xlim(-0.2, 15.2)
    ax.set_ylim(-0.8, 4.2)
    ax.axis('off')
    ax.set_aspect('equal')

    bw, bh = 1.8, 0.65
    ym = 1.8                    # main row
    yt = 3.0                    # top branch
    yb = 0.6                    # bottom branch

    # --- Stage 1: Input ---
    x1 = 1.0
    _box(ax, x1, ym, bw, bh, 'SMILES\nLibrary', C['input'], fs=9, bold=True)

    # --- Stage 2: Fingerprints ---
    x2 = 3.3
    _box(ax, x2, ym, bw, bh, 'Morgan\nFingerprints', C['fp'], fs=8.5)
    _arr(ax, x1 + bw / 2, ym, x2 - bw / 2, ym)

    # --- Stage 3: Clustering (two branches) ---
    x3 = 5.9
    bw3 = bw + 0.4
    _box(ax, x3, yt, bw3, bh, 'Hierarchical MCS\nClustering', C['cluster'], fs=8.5, bold=True)
    ax.text(x3, yt - bh / 2 - 0.08, '(\u2264 10 k molecules)', ha='center', va='top',
            fontsize=6.5, color=C['text'], style='italic')
    _box(ax, x3, yb, bw3, bh, 'Hybrid BitBIRCH-\nHierarchical MCS', C['cluster'], fs=8.5, bold=True)
    ax.text(x3, yb - bh / 2 - 0.08, '(> 10 k molecules)', ha='center', va='top',
            fontsize=6.5, color=C['text'], style='italic')
    _arr(ax, x2 + bw / 2, ym, x3 - bw3 / 2, yt, cs='arc3,rad=-0.2')
    _arr(ax, x2 + bw / 2, ym, x3 - bw3 / 2, yb, cs='arc3,rad=0.2')

    # --- Stage 4: Chemical Series ---
    x4 = 8.5
    _box(ax, x4, ym, bw, bh, 'Chemical\nSeries', C['series'], fs=9, bold=True)
    ax.text(x4, ym - bh / 2 - 0.08, '(SMARTS cores)', ha='center', va='top',
            fontsize=6.5, color=C['text'], style='italic')
    _arr(ax, x3 + bw3 / 2, yt, x4 - bw / 2, ym, cs='arc3,rad=0.2')
    _arr(ax, x3 + bw3 / 2, yb, x4 - bw / 2, ym, cs='arc3,rad=-0.2')

    # --- Stage 4b: Assignment (below series, small) ---
    ya = ym - 1.1
    bha = 0.5
    _box(ax, x4, ya, bw + 0.1, bha, 'Molecule-to-Series\nAssignment', C['assign'], fs=7)
    _arr(ax, x4, ym - bh / 2, x4, ya + bha / 2, lw=1.2)
    # Feedback arrow: go left from assignment, then up to input
    ax.plot([x4 - (bw + 0.1) / 2, x1], [ya, ya], lw=0.8, color=C['fade'],
            ls='--', zorder=1)
    _arr(ax, x1, ya, x1, ym - bh / 2, color=C['fade'], lw=0.8)
    ax.text((x4 + x1) / 2, ya + 0.12, 're-match all molecules',
            ha='center', va='bottom', fontsize=6, color=C['fade'], style='italic')

    # --- Stage 5: R-Group Extraction ---
    x5 = 10.8
    _box(ax, x5, ym, bw, bh, 'R-Group\nExtraction', C['rgroup'], fs=9, bold=True)
    _arr(ax, x4 + bw / 2, ym, x5 - bw / 2, ym)

    # --- Stage 6: Network Analysis ---
    x6 = 13.3
    bw6 = bw + 0.3
    _box(ax, x6, ym, bw6, bh, 'Network\nAnalysis', C['network'], fs=9, bold=True)
    _arr(ax, x5 + bw / 2, ym, x6 - bw6 / 2, ym)

    # Sub-items stacked above, connected by small arrows
    subs = ['Communities', 'Centrality', 'Gap Analysis']
    scols = ['#A569BD', '#8E44AD', '#7D3C98']
    bhs = 0.32
    for i, (s, sc) in enumerate(zip(subs, scols)):
        yi = ym + bh / 2 + 0.22 + i * (bhs + 0.1)
        _box(ax, x6, yi, bw6 - 0.15, bhs, s, sc, fs=7)
        if i == 0:
            _arr(ax, x6, ym + bh / 2, x6, yi - bhs / 2, lw=1.0)
        else:
            _arr(ax, x6, yi - bhs / 2 - 0.1, x6, yi - bhs / 2, lw=0.8,
                 color='#7D3C98')

    # Title
    ax.text(7.5, 4.05, 'Figure 1.  SCORA Workflow Overview',
            ha='center', va='bottom', fontsize=12, weight='bold', color=C['text'])

    fig.savefig(save_path, dpi=DPI, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  Saved: {save_path}")


# ============================================================
# Figure 2a: Hierarchical MCS Clustering
# ============================================================
def fig2a_hierarchical(save_path):
    fig, ax = plt.subplots(figsize=(5.5, 9))
    ax.set_xlim(-1.2, 6.8)
    ax.set_ylim(0.0, 11.5)
    ax.axis('off')

    bw, bh = 2.6, 0.6
    xc = 2.8
    dw, dh = 2.2, 0.75  # diamond size

    # Linear pipeline
    y = 10.8; _box(ax, xc, y, bw, bh, 'Input SMILES', C['input'], bold=True)
    y1 = y

    y -= 1.1;  _box(ax, xc, y, bw, bh, 'Morgan Fingerprints\n(radius 2, 2048 bits)', C['fp'])
    _arr(ax, xc, y1 - bh / 2, xc, y + bh / 2)
    _complexity(ax, -0.3, y, 'O(N)')
    y2 = y

    y -= 1.1;  _box(ax, xc, y, bw, bh, 'Pairwise Tanimoto\nDistance Matrix', C['fp'])
    _arr(ax, xc, y2 - bh / 2, xc, y + bh / 2)
    _complexity(ax, -0.3, y, 'O(N\u00b2)', warn=True)
    y3 = y

    y -= 1.1;  _box(ax, xc, y, bw, bh, 'UPGMA Hierarchical\nClustering', C['cluster'], bold=True)
    _arr(ax, xc, y3 - bh / 2, xc, y + bh / 2)
    _complexity(ax, -0.3, y, 'O(N\u00b2)', warn=True)
    y4 = y

    y -= 1.1;  _box(ax, xc, y, bw, bh, 'Dendrogram\nTraversal', C['cluster'])
    _arr(ax, xc, y4 - bh / 2, xc, y + bh / 2)
    y_trav = y

    # Decision 1: size in bounds?
    y -= 1.1
    _diamond(ax, xc, y, dw, dh, 'Min \u2264 size \u2264 Max?')
    _arr(ax, xc, y_trav - bh / 2, xc, y + dh / 2)
    y_d1 = y

    # No → loop back to traversal
    x_loop = 5.6
    ax.text(x_loop, y_d1, 'Traverse\nchildren', ha='center', va='center',
            fontsize=6.5, color=C['text'],
            bbox=dict(boxstyle='round,pad=0.2', facecolor='#ECF0F1', edgecolor=C['fade']))
    _arr(ax, xc + dw / 2, y_d1, x_loop - 0.45, y_d1, label='No', lab_offset=0.15)
    ax.plot([x_loop, x_loop], [y_d1 + 0.25, y_trav], lw=0.8, color=C['fade'],
            ls='--', zorder=1)
    _arr(ax, x_loop, y_trav, xc + bw / 2, y_trav, color=C['fade'], lw=0.8)

    # Yes → MCS
    y -= 1.1
    _box(ax, xc, y, bw, bh, 'FindMCS\nComputation', C['mcs'], bold=True)
    _arr(ax, xc, y_d1 - dh / 2, xc, y + bh / 2, label='Yes')
    y_mcs = y

    # Decision 2: validation
    y -= 1.1
    _diamond(ax, xc, y, dw, dh, 'CMR \u2265 0.5 &\nRing Check?')
    _arr(ax, xc, y_mcs - bh / 2, xc, y + dh / 2)
    y_d2 = y

    # Fail → reject
    ax.text(x_loop, y_d2, 'Reject &\ncontinue', ha='center', va='center',
            fontsize=6.5, color=C['text'],
            bbox=dict(boxstyle='round,pad=0.2', facecolor='#ECF0F1', edgecolor=C['fade']))
    _arr(ax, xc + dw / 2, y_d2, x_loop - 0.45, y_d2, label='Fail', lab_offset=0.15)

    # Pass → series
    y -= 1.1
    _box(ax, xc, y, bw, bh, 'Chemical Series\n(SMARTS)', C['series'], bold=True)
    _arr(ax, xc, y_d2 - dh / 2, xc, y + bh / 2, label='Pass')

    # Title
    ax.text(xc, 11.4, 'Figure 2a.  Hierarchical MCS Clustering',
            ha='center', va='bottom', fontsize=11, weight='bold', color=C['text'])

    fig.savefig(save_path, dpi=DPI, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  Saved: {save_path}")


# ============================================================
# Figure 2b: Hybrid BitBIRCH-Hierarchical MCS Clustering
# ============================================================
def fig2b_hybrid(save_path):
    fig, ax = plt.subplots(figsize=(10, 14))
    ax.set_xlim(-1.5, 11.0)
    ax.set_ylim(-0.5, 16.0)
    ax.axis('off')

    bw, bh = 2.5, 0.6
    dw, dh = 2.3, 0.75
    xc = 4.5   # centre column (main flow)
    xl = 2.0   # left column (hierarchical fallback)
    xr = 8.0   # right column (re-cluster)

    # --- Phase 1: BitBIRCH (top, centre) ---
    y = 15.2; _box(ax, xc, y, bw, bh, 'Input SMILES', C['input'], bold=True); y_prev = y
    y -= 1.0; _box(ax, xc, y, bw, bh, 'Morgan Fingerprints\n(radius 2, 2048 bits)', C['fp'])
    _arr(ax, xc, y_prev - bh / 2, xc, y + bh / 2); y_prev = y
    y -= 1.0; _box(ax, xc, y, bw + 0.5, bh, 'BitBIRCH Clustering\n(threshold = 0.35)', C['cluster'], bold=True)
    _arr(ax, xc, y_prev - bh / 2, xc, y + bh / 2)
    _complexity(ax, -0.6, y, 'O(N)')
    y_prev = y
    y -= 1.0; _box(ax, xc, y, bw, bh, 'CF Tree\nTraversal', C['cluster'])
    _arr(ax, xc, y_prev - bh / 2, xc, y + bh / 2)
    y_trav = y

    # Phase 1 badge
    ax.text(-0.8, 14.2, 'Phase 1\nBitBIRCH', ha='center', va='center', fontsize=8,
            color=C['cluster'], weight='bold',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='#FDE8E2',
                      edgecolor=C['cluster'], lw=0.8))

    # --- Decision 1: Size in bounds? ---
    y -= 1.2
    _diamond(ax, xc, y, dw, dh, 'Min \u2264 size \u2264 Max?')
    _arr(ax, xc, y_trav - bh / 2, xc, y + dh / 2)
    y_d1 = y

    # Yes → Direct MCS (centre column continues down)
    y -= 1.2
    _box(ax, xc, y, bw, bh, 'Direct MCS\nComputation', C['mcs'], bold=True)
    _arr(ax, xc, y_d1 - dh / 2, xc, y + bh / 2, label='Yes')
    y_dmcs = y

    # Decision 2: CMR check
    y -= 1.1
    _diamond(ax, xc, y, dw, dh, 'CMR \u2265 0.5 &\nRing Check?')
    _arr(ax, xc, y_dmcs - bh / 2, xc, y + dh / 2)
    y_d2 = y

    # Pass → Series (mcs_direct)
    y -= 1.1
    _box(ax, xc, y, bw, bh * 0.9, 'Series\n(mcs_direct)', C['series'], bold=True)
    _arr(ax, xc, y_d2 - dh / 2, xc, y + bh * 0.9 / 2, label='Pass')
    y_s1 = y

    # Phase 2 badge
    ax.text(-0.8, y_d1, 'Phase 2\nTraversal\n& MCS', ha='center', va='center', fontsize=8,
            color=C['mcs'], weight='bold',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='#FDEDEC',
                      edgecolor=C['mcs'], lw=0.8))

    # --- Right branch: No from D1 / Fail from D2 → merge → leaf decision ---

    # No from D1 → right to xr
    _arr(ax, xc + dw / 2, y_d1, xr, y_d1, label='No', lab_offset=0.15)

    # Fail from D2 → right to xr
    _arr(ax, xc + dw / 2, y_d2, xr, y_d2, label='Fail', lab_offset=0.15)

    # Decision 3: Leaf & size check (below merge)
    y_d3 = y_d2 - 1.5
    _diamond(ax, xr, y_d3, dw + 0.3, dh, 'Leaf &\nsize \u2264 1000?')

    # Vertical merge line from No arrow down to diamond top
    ax.plot([xr, xr], [y_d1, y_d3 + dh / 2], lw=1.3, color=C['arrow'], zorder=1)

    # --- Yes from D3 → Hierarchical Fallback (left column) ---
    y_hfb = y_d3 - 1.3
    _box(ax, xl, y_hfb, bw + 0.5, bh, 'Hierarchical MCS\nFallback (O(n\u00b2))', C['fallback'], bold=True)
    # Arrow: left out of diamond, then down to fallback
    _arr(ax, xr - (dw + 0.3) / 2, y_d3, xl, y_d3, label='Yes', lab_side='below', lab_offset=0.15)
    _arr(ax, xl, y_d3, xl, y_hfb + bh / 2, color=C['arrow'])

    y_s2 = y_hfb - 1.1
    _box(ax, xl, y_s2, bw + 0.2, bh * 0.9, 'Series\n(mcs_hierarchical)', C['series'], bold=True)
    _arr(ax, xl, y_hfb - bh / 2, xl, y_s2 + bh * 0.9 / 2)

    # --- No from D3 → Re-cluster (right column) ---
    y_rc = y_d3 - 1.3
    _box(ax, xr, y_rc, bw + 0.3, bh, 'Re-cluster\n(stricter threshold)', C['fallback'], bold=True)
    _arr(ax, xr, y_d3 - dh / 2, xr, y_rc + bh / 2, label='No')

    y_s3 = y_rc - 1.1
    _box(ax, xr, y_s3, bw + 0.2, bh * 0.9, 'Series\n(mcs_re_bitbirch)', C['series'], bold=True)
    _arr(ax, xr, y_rc - bh / 2, xr, y_s3 + bh * 0.9 / 2)

    # Recursive loop: re-cluster → back to CF Tree Traversal
    x_loop = 10.0
    ax.plot([xr + (bw + 0.3) / 2, x_loop], [y_rc, y_rc], lw=0.8, color=C['fade'],
            ls='--', zorder=1)
    ax.plot([x_loop, x_loop], [y_rc, y_trav], lw=0.8, color=C['fade'],
            ls='--', zorder=1)
    _arr(ax, x_loop, y_trav, xc + bw / 2, y_trav, color=C['fade'], lw=0.8)
    ax.text(x_loop + 0.15, (y_rc + y_trav) / 2, 'recursive',
            fontsize=6.5, color=C['fade'], rotation=90, ha='left', va='center',
            style='italic')

    # --- Collection box at bottom ---
    y_out = min(y_s1, y_s2, y_s3) - 1.2
    bx_left, bx_w = 0.2, 9.5
    out = FancyBboxPatch((bx_left, y_out - 0.35), bx_w, 0.7,
                         boxstyle="round,pad=0.15", facecolor='#EAFAF1',
                         edgecolor=C['series'], lw=1.5, zorder=1)
    ax.add_patch(out)
    ax.text(bx_left + bx_w / 2, y_out,
            'All identified chemical series collected (SMARTS patterns)',
            ha='center', va='center', fontsize=9, color=C['text'], weight='bold')

    # Arrows from each series box to collection
    for sx, sy in [(xc, y_s1), (xl, y_s2), (xr, y_s3)]:
        _arr(ax, sx, sy - bh * 0.9 / 2, sx, y_out + 0.35,
             color=C['series'], lw=1.0)

    # Title
    ax.text(4.5, 15.8, 'Figure 2b.  Hybrid BitBIRCH-Hierarchical MCS Clustering',
            ha='center', va='bottom', fontsize=11, weight='bold', color=C['text'])

    fig.savefig(save_path, dpi=DPI, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  Saved: {save_path}")


# ============================================================
# Main
# ============================================================
def main():
    print("Generating methodology figures...")
    fig1_workflow(FIGS_DIR / "fig1_workflow.png")
    fig2a_hierarchical(FIGS_DIR / "fig2a_hierarchical_mcs.png")
    fig2b_hybrid(FIGS_DIR / "fig2b_hybrid_bitbirch.png")
    print(f"\nAll figures saved to: {FIGS_DIR}")


if __name__ == '__main__':
    main()
