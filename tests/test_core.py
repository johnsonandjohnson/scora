"""Unit tests for core module - particularly optimized assignment functions"""

import unittest
import pandas as pd
import numpy as np
from rdkit import Chem

from src.scora.core import (
    mol_has_core,
    assign_mols_to_series_optimized,
    _match_mol_batch_to_all_cores,
    get_generic_scaffold,
)


class TestMolHasCore(unittest.TestCase):
    """Test the mol_has_core function"""

    def test_simple_match(self):
        """Test that benzene matches benzene core"""
        mol = Chem.MolFromSmiles('c1ccccc1')
        core = Chem.MolFromSmarts('c1ccccc1')
        self.assertTrue(mol_has_core(mol, core, cmr_threshold=0.5))

    def test_substructure_match(self):
        """Test that toluene matches benzene core"""
        mol = Chem.MolFromSmiles('c1ccccc1C')
        core = Chem.MolFromSmarts('c1ccccc1')
        # Benzene = 6 atoms, toluene = 7 heavy atoms, ratio = 6/7 = 0.857 > 0.5
        self.assertTrue(mol_has_core(mol, core, cmr_threshold=0.5))

    def test_cmr_threshold(self):
        """Test that CMR threshold is enforced"""
        mol = Chem.MolFromSmiles('c1ccccc1CCCCCCCCCC')  # Benzene with long alkyl chain
        core = Chem.MolFromSmarts('c1ccccc1')
        # Benzene = 6 atoms, total = 16 heavy atoms, ratio = 6/16 = 0.375 < 0.5
        self.assertFalse(mol_has_core(mol, core, cmr_threshold=0.5))
        # But should pass with lower threshold
        self.assertTrue(mol_has_core(mol, core, cmr_threshold=0.3))

    def test_no_match(self):
        """Test that ethanol doesn't match benzene core"""
        mol = Chem.MolFromSmiles('CCO')
        core = Chem.MolFromSmarts('c1ccccc1')
        self.assertFalse(mol_has_core(mol, core, cmr_threshold=0.5))


class TestMatchMolBatchToAllCores(unittest.TestCase):
    """Test the molecule-first batch matching worker function"""

    def test_worker_function(self):
        """Test that worker function correctly identifies matches"""
        smiles = ['c1ccccc1', 'c1ccccc1C', 'c1ccccc1CC', 'CCO']
        core = Chem.MolFromSmarts('c1ccccc1')

        result = _match_mol_batch_to_all_cores(
            smi_batch=smiles,
            idx_batch=[0, 1, 2, 3],
            core_smarts_data=[('S1', 'c1ccccc1', core.GetNumAtoms())],
            cmr_threshold=0.5
        )

        self.assertIn('S1', result)
        self.assertEqual(set(result['S1']), {0, 1, 2})  # All benzene derivatives

    def test_worker_with_invalid_smiles(self):
        """Test that worker handles invalid SMILES gracefully"""
        smiles = ['c1ccccc1', 'INVALID', 'c1ccccc1C']
        core = Chem.MolFromSmarts('c1ccccc1')

        result = _match_mol_batch_to_all_cores(
            smi_batch=smiles,
            idx_batch=[0, 1, 2],
            core_smarts_data=[('S1', 'c1ccccc1', core.GetNumAtoms())],
            cmr_threshold=0.5
        )

        self.assertEqual(set(result['S1']), {0, 2})  # Skip the invalid


class TestAssignMolsToSeriesOptimized(unittest.TestCase):
    """Test the optimized assignment function"""

    def test_basic_assignment(self):
        """Test basic assignment functionality"""
        smiles = [
            'c1ccccc1',      # Benzene - matches S1
            'c1ccccc1C',     # Toluene - matches S1 and S2
            'c1ccccc1CC',    # Ethylbenzene - matches S1
            'CCO',           # Ethanol - matches neither
        ]

        series_df = pd.DataFrame({
            'Series_id': ['S1', 'S2'],
            'SMARTS': ['c1ccccc1', 'c1ccccc1C'],  # Benzene, toluene
        })

        assignments_df, series_map = assign_mols_to_series_optimized(
            smiles, series_df, cmr_threshold=0.5, n_jobs=1, verbose=False,
            series_id_col='Series_id'
        )

        # Check series_map
        self.assertIn('S1', series_map)
        self.assertIn('S2', series_map)
        self.assertEqual(set(series_map['S1']), {0, 1, 2})  # Benzene, toluene, ethylbenzene
        # Note: SMARTS 'c1ccccc1C' matches benzene with at least one C attached
        # So both toluene (c1ccccc1C) and ethylbenzene (c1ccccc1CC) match
        self.assertEqual(set(series_map['S2']), {1, 2})  # Toluene and ethylbenzene

        # Check assignments_df
        self.assertGreater(len(assignments_df), 0)
        self.assertIn('compound_idx', assignments_df.columns)
        self.assertIn('MCS_Series', assignments_df.columns)
        self.assertIn('num_series_matched', assignments_df.columns)

        # Molecule 1 (toluene) should match 2 series
        toluene_assignments = assignments_df[assignments_df['compound_idx'] == 1]
        self.assertEqual(toluene_assignments['num_series_matched'].iloc[0], 2)

    def test_no_matches(self):
        """Test behavior when no molecules match any series"""
        smiles = ['CCO', 'CC', 'C']  # Simple alkanes/alcohols

        series_df = pd.DataFrame({
            'Series_id': ['S1'],
            'SMARTS': ['c1ccccc1'],  # Benzene
        })

        assignments_df, series_map = assign_mols_to_series_optimized(
            smiles, series_df, cmr_threshold=0.5, n_jobs=1, verbose=False,
            series_id_col='Series_id'
        )

        self.assertEqual(len(assignments_df), 0)
        self.assertEqual(series_map['S1'], [])

    def test_invalid_smarts(self):
        """Test handling of invalid SMARTS patterns"""
        smiles = ['c1ccccc1', 'c1ccccc1C']

        series_df = pd.DataFrame({
            'Series_id': ['S1', 'S2'],
            'SMARTS': ['c1ccccc1', '[invalid]'],  # One valid, one invalid
        })

        assignments_df, series_map = assign_mols_to_series_optimized(
            smiles, series_df, cmr_threshold=0.5, n_jobs=1, verbose=False,
            series_id_col='Series_id'
        )

        # Should only have S1 in results
        self.assertIn('S1', series_map)
        self.assertEqual(len(series_map), 1)  # S2 was invalid and skipped

    def test_chunked_processing(self):
        """Test that chunked processing works correctly"""
        smiles = ['c1ccccc1'] * 100  # 100 benzenes

        series_df = pd.DataFrame({
            'Series_id': ['S1'],
            'SMARTS': ['c1ccccc1'],
        })

        assignments_df, series_map = assign_mols_to_series_optimized(
            smiles, series_df, cmr_threshold=0.5, chunksize=25, n_jobs=1, verbose=False,
            series_id_col='Series_id'
        )

        # All 100 molecules should match
        self.assertEqual(len(series_map['S1']), 100)
        self.assertEqual(len(assignments_df), 100)

    def test_series_id_col_parameter(self):
        """Test using custom series_id_col"""
        smiles = ['c1ccccc1', 'c1ccccc1C']

        series_df = pd.DataFrame({
            'custom_id': ['Series1', 'Series2'],
            'SMARTS': ['c1ccccc1', 'c1ccccc1C'],
        })

        assignments_df, series_map = assign_mols_to_series_optimized(
            smiles, series_df, cmr_threshold=0.5, n_jobs=1,
            series_id_col='custom_id', verbose=False
        )

        # Should use custom_id values
        self.assertIn('Series1', series_map)
        self.assertIn('Series2', series_map)

    def test_parallel_consistency(self):
        """Test that parallel and serial execution give same results"""
        smiles = ['c1ccccc1C' + 'C' * i for i in range(20)]  # Benzenes with varying chain lengths

        series_df = pd.DataFrame({
            'Series_id': ['S1', 'S2', 'S3'],
            'SMARTS': ['c1ccccc1', 'c1ccccc1C', 'c1ccccc1CC'],
        })

        # Serial execution
        assignments_serial, series_map_serial = assign_mols_to_series_optimized(
            smiles, series_df, cmr_threshold=0.5, n_jobs=1, verbose=False
        )

        # Parallel execution
        assignments_parallel, series_map_parallel = assign_mols_to_series_optimized(
            smiles, series_df, cmr_threshold=0.5, n_jobs=4, verbose=False
        )

        # Results should be identical
        self.assertEqual(len(assignments_serial), len(assignments_parallel))
        for series_id in series_map_serial:
            self.assertEqual(
                set(series_map_serial[series_id]),
                set(series_map_parallel[series_id])
            )


class TestGetGenericScaffold(unittest.TestCase):
    """Test the generic topology skeleton reduction"""

    def test_docstring_examples(self):
        """Test the examples given in the docstring"""
        self.assertEqual(
            get_generic_scaffold('c1ccccc1C'),
            '[R]1[R][R][R][R][R]1[!R]'
        )
        self.assertEqual(
            get_generic_scaffold('C1CCCCC1N'),
            '[R]1[R][R][R][R][R]1[!R]'
        )

    def test_atom_identity_is_discarded(self):
        """Cores differing only in element collapse onto the same skeleton"""
        self.assertEqual(
            get_generic_scaffold('c1ccccc1N'),
            get_generic_scaffold('c1ccccc1O')
        )

    def test_topology_is_preserved(self):
        """Cores with different topologies give different skeletons"""
        self.assertNotEqual(
            get_generic_scaffold('c1ccccc1C'),       # 6-ring + substituent
            get_generic_scaffold('c1ccc(cc1)c1ccccc1')  # biphenyl
        )

    def test_invalid_smarts_raises(self):
        """Invalid SMARTS raises a clear ValueError"""
        with self.assertRaises(ValueError):
            get_generic_scaffold('c1ccccc1(')


if __name__ == '__main__':
    unittest.main()
