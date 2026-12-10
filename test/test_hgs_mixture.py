#!/usr/bin/env python
#
# HGSpy tests test_hgs_mixture.
#
# Unit tests of hgs_mixture.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import unittest
import copy

import numpy as np
from unittest.mock import patch
from test.mock_database import mock_data
from HGSpy.hgs_mixture import hgs_add_mixture
from HGSpy.hgs import HGSData

class TestAddMixtureData(unittest.TestCase):


    @patch('builtins.print')
    @patch('HGSpy.HGSData.id')
    def test_hgs_add_mixture_already_exist(self, mock_hgs_id, mock_print):
        test_data = HGSData().new(**copy.deepcopy(mock_data))
        mock_hgs_id.return_value = 1
        with self.assertRaises(SystemExit):
            hgs_add_mixture("mock_mixture", ["species1", "species2"], [10,90],hgs_data=test_data)


    @patch('builtins.print')
    @patch('HGSpy.HGSData.id')
    def test_hgs_add_mixture_no_exist_species(self, mock_hgs_id, mock_print):
        test_data = HGSData().new(**copy.deepcopy(mock_data))
        mock_hgs_id.side_effect = [None, [None,1]]
        with self.assertRaises(SystemExit):
            hgs_add_mixture("mock_mixture", ["species3", "species2"], [10, 90], hgs_data=test_data)

    @patch('builtins.print')
    @patch('HGSpy.HGSData.id')
    def test_hgs_add_mixture(self, mock_hgs_id, mock_print):
        test_data = HGSData().new(**copy.deepcopy(mock_data))
        mock_hgs_id.side_effect = [None, [0, 1]]
        hgs_add_mixture("mock_mixture", ["species1", "species2"], [10, 90], hgs_data=test_data)
        self.assertIn("mock_mixture", test_data["comb"])


class TestAddMixtureRealData(unittest.TestCase):

    def setUp(self):
        # A fresh copy of the packaged database keeps the default one unchanged.
        self.db = HGSData.load()

    def test_add_mixture_by_index(self):
        n2, o2 = self.db.id(['N2', 'O2'])
        hgs_add_mixture('air_by_index', [n2, o2], [79, 21], hgs_data=self.db)
        self.assertEqual(self.db['cspec'][-1], ['N2', 'O2'])
        # A mixture index expands into its components.
        hgs_add_mixture('rp1_air', [self.db.id('RP1'), n2], [50, 50], hgs_data=self.db)
        self.assertEqual(self.db['cspec'][-1], ['C10H22', 'C10H18', 'N2'])
        np.testing.assert_allclose(self.db['cper'][-1], [30.625, 19.375, 50.])

    def test_add_mixture_rounded_percentages(self):
        # 70.1 + 20.1 + 9.8 is 99.99999999999999 in floating point.
        hgs_add_mixture('rounded', ['N2', 'O2', 'Ar'], [70.1, 20.1, 9.8], hgs_data=self.db)
        self.assertEqual(self.db['comb'][-1], 'rounded')

    @patch('builtins.print')
    def test_add_mixture_wrong_total(self, mock_print):
        with self.assertRaises(SystemExit):
            hgs_add_mixture('wrong', ['N2', 'O2'], [79, 20], hgs_data=self.db)


class TestRebuildOrder(unittest.TestCase):

    def test_rebuild_keeps_first_appearance(self):
        from HGSpy import rebuild
        species = ['C10H22', 'C10H18', 'N2', 'O2', 'CO2']
        for names in (['RP1', 'air7921', 'CO2'], ['RP1', 'air7921', 'O2', 'CO2']):
            out, n = rebuild(names, [1., 1.] + [0.] * (len(names) - 2))
            self.assertEqual(out, species)
            np.testing.assert_allclose(n, [0.6125, 0.3875, 0.79, 0.21, 0.])

    def test_rebuild_state_keeps_first_appearance(self):
        from HGSpy.hgs import _DEFAULT_DATA
        from HGSpy.hgs_mixture import _rebuild_state
        # Components at different temperatures stay separate to keep the inlet enthalpy.
        out, n, T = _rebuild_state(['RP1', 'air7921', 'O2', 'CO2'], [1., 1., 0., 0.],
                                   [300., 400., 300., 300.], _DEFAULT_DATA)
        self.assertEqual(out, ['C10H22', 'C10H18', 'N2', 'O2', 'O2', 'CO2'])
        self.assertEqual(T, [300., 300., 400., 400., 300., 300.])


if __name__ == '__main__':
    unittest.main()
