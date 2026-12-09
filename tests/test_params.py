"""Tests for the MCSParams parameter object."""

import dataclasses
import unittest

from src.scora.params import MCSParams


class TestMCSParamsDefaults(unittest.TestCase):
    """The defaults must match the values the functions used before."""

    def test_defaults_match_historical_values(self):
        params = MCSParams()
        self.assertEqual(params.atom, 'any')
        self.assertEqual(params.bond, 'any')
        self.assertTrue(params.ring_matches_ring_only)
        self.assertFalse(params.complete_rings_only)
        self.assertEqual(params.core_mol_ratio, 0.5)
        self.assertEqual(params.population, 0.8)
        self.assertTrue(params.validate_ring_consistency)


class TestMCSParamsValidation(unittest.TestCase):
    """Validation exists to catch a silent parameter mix-up.

    core_mol_ratio and population are both floats near 0.5-1.0, so swapping
    them raises nothing and silently changes the chemical series. Ratios are
    therefore range-checked, and the string fields are checked against the
    values RDKit accepts.
    """

    def test_rejects_out_of_range_core_mol_ratio(self):
        for bad in (0.0, -0.1, 1.5):
            with self.assertRaises(ValueError):
                MCSParams(core_mol_ratio=bad)

    def test_rejects_out_of_range_population(self):
        for bad in (0.0, -1.0, 1.01):
            with self.assertRaises(ValueError):
                MCSParams(population=bad)

    def test_rejects_unknown_atom_or_bond_mode(self):
        with self.assertRaises(ValueError):
            MCSParams(atom='approximate')
        with self.assertRaises(ValueError):
            MCSParams(bond='loose')

    def test_accepts_boundary_values(self):
        MCSParams(core_mol_ratio=1.0, population=1.0)

    def test_catches_swapped_argument_when_out_of_range(self):
        # A swap is only detectable when one value leaves the valid range.
        # Guards the common mistake of passing (population, core_mol_ratio).
        with self.assertRaises(ValueError):
            MCSParams(core_mol_ratio=0.0, population=0.5)


class TestMCSParamsImmutability(unittest.TestCase):
    """The object is threaded through recursive calls, so it must not be
    mutated part-way down a call chain."""

    def test_is_frozen(self):
        params = MCSParams()
        with self.assertRaises(dataclasses.FrozenInstanceError):
            params.core_mol_ratio = 0.9

    def test_replace_returns_a_new_object(self):
        params = MCSParams(core_mol_ratio=0.5)
        stricter = params.replace(core_mol_ratio=0.7)
        self.assertEqual(params.core_mol_ratio, 0.5)
        self.assertEqual(stricter.core_mol_ratio, 0.7)


class TestMCSParamsPositionalOrder(unittest.TestCase):
    """Positional construction must keep the historical argument order, because
    existing calls pass these values positionally."""

    def test_positional_order_is_atom_then_bond(self):
        params = MCSParams('exact', 'exact')
        self.assertEqual(params.atom, 'exact')
        self.assertEqual(params.bond, 'exact')


if __name__ == '__main__':
    unittest.main()
