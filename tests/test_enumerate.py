"""Tests for combinatorial product enumeration.

enumerate_all_products() had no coverage, which hid an exhausted-iterator bug:
itertools.product is consumed by the first core, so every later core produced
nothing. Any test with more than one core catches it.
"""

import unittest

from rdkit import Chem

from src.scora.rgroup import enumerate_all_products


def smiles_set(mols):
    return sorted(Chem.MolToSmiles(m) for m in mols)


class TestEnumerateAllProducts(unittest.TestCase):

    def setUp(self):
        self.cores = [Chem.MolFromSmiles('[*:1]c1ccccc1[*:2]'),
                      Chem.MolFromSmiles('[*:1]c1ccncc1[*:2]')]
        self.r1 = [Chem.MolFromSmiles('C[*:1]'), Chem.MolFromSmiles('CC[*:1]')]
        self.r2 = [Chem.MolFromSmiles('N[*:2]')]

    def test_every_core_is_enumerated(self):
        # 2 cores x 2 R1 x 1 R2 = 4 products. A one-shot iterator gives 2.
        products = list(enumerate_all_products(self.cores, self.r1, self.r2))
        self.assertEqual(len(products), 4)
        self.assertEqual(smiles_set(products),
                         ['CCc1ccccc1N', 'CCc1ccncc1N', 'Cc1ccccc1N', 'Cc1ccncc1N'])

    def test_single_core(self):
        products = list(enumerate_all_products(self.cores[:1], self.r1, self.r2))
        self.assertEqual(smiles_set(products), ['CCc1ccccc1N', 'Cc1ccccc1N'])

    def test_no_cores_yields_nothing(self):
        self.assertEqual(list(enumerate_all_products([], self.r1, self.r2)), [])


if __name__ == '__main__':
    unittest.main()
