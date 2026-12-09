"""Smoke tests for the SAR heatmap.

sar_heatmap() is not exercised by the pipeline, so the golden-master harness
does not cover it. These tests render a small heatmap through every branch of
the function to prove the refactored helpers are wired up correctly.
"""

import unittest

import matplotlib
matplotlib.use('Agg')  # No display in CI

import pandas as pd

from src.scora.sar import sar_heatmap, HeatmapStyle


def make_frame():
    """A tiny R-group table with two minor positions and one reference drug."""
    return pd.DataFrame({
        'R1': ['*C', '*C', '*CC', '*CC'],
        'R2': ['*N', '*O', '*N', '*O'],
        'R3': ['c1ccccc1', 'c1ccncc1', 'c1ccccc1', 'c1ccncc1'],
        'pchembl_value_mean_BF': [7.1, 6.4, 8.2, 5.9],
        'drug_name': ['DRUG_A', None, None, None],
    })


class TestSarHeatmap(unittest.TestCase):

    def test_renders_with_structures(self):
        fig = sar_heatmap(make_frame(), main_position='R3', minor_positions=['R1', 'R2'])
        ax = fig.axes[0]
        # Tick text is blanked because structure images take its place.
        self.assertEqual([t.get_text() for t in ax.get_xticklabels()], ['', ''])

        # The axes must be sized from the matrix shape: 2 R3 values (columns)
        # and 4 R1/R2 combinations (rows). Asserting the limits pins the
        # row/column arguments in the right order, which a bare "did not
        # raise" check cannot do.
        n_rows, n_cols = 4, 2
        struct_gap = max(1.5, n_rows * 0.12)
        self.assertEqual(ax.get_xlim(), (-0.5, n_cols + 0.5))
        self.assertEqual(ax.get_ylim(), (n_rows + struct_gap + 4, -0.5))

        # One structure image per column.
        self.assertEqual(len(ax.artists), n_cols)

    def test_renders_without_structures(self):
        fig = sar_heatmap(make_frame(), main_position='R3', minor_positions=['R1', 'R2'],
                          style=HeatmapStyle(render_structures=False))
        self.assertIsNotNone(fig)
        self.assertTrue(fig.axes[0].get_xlabel())  # label kept when no images

    def test_highlights_named_drug(self):
        fig = sar_heatmap(make_frame(), main_position='R3', minor_positions=['R1', 'R2'],
                          style=HeatmapStyle(render_structures=False,
                                             highlight_compounds={'DRUG_A': '*'}))
        self.assertIsNotNone(fig)

    def test_absent_drug_is_ignored(self):
        fig = sar_heatmap(make_frame(), main_position='R3', minor_positions=['R1', 'R2'],
                          style=HeatmapStyle(render_structures=False,
                                             highlight_compounds={'NOT_PRESENT': '*'}))
        self.assertIsNotNone(fig)

    def test_title_and_counts_options(self):
        fig = sar_heatmap(make_frame(), main_position='R3', minor_positions=['R1', 'R2'],
                          style=HeatmapStyle(render_structures=False, show_counts=False,
                                             title='SAR', vmin=5.0, vmax=9.0))
        self.assertEqual(fig.axes[0].get_title(), 'SAR')

    def test_invalid_smiles_falls_back_to_text(self):
        # An unparsable R-group must render as text, not raise.
        frame = make_frame()
        frame.loc[0, 'R3'] = 'not_a_smiles'
        fig = sar_heatmap(frame, main_position='R3', minor_positions=['R1', 'R2'])
        self.assertIsNotNone(fig)


if __name__ == '__main__':
    unittest.main()
