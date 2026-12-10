#!/usr/bin/env python
#
# HGSpy tests test_hgs_id.
#
# Unit tests of hgs_id.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import unittest
from unittest.mock import patch
import HGSpy.cr as cr_module
import HGSpy.hgs_id as hgs_id_module
from test.mock_database import mock_data, mock_data_mixture
from HGSpy.hgs_id import hgs_id, find_hgs_id
from HGSpy.hgs import HGSData
import copy

class HGSIdTestCase(unittest.TestCase):


    @patch.object(hgs_id_module, 'find_hgs_id')
    def test_hgs_id(self, mock_find_hgs_id):
        data = HGSData.new(**copy.deepcopy(mock_data))
        _ = hgs_id(['species1', 'species2'], raise_error=True, hgs_data=data)
        mock_find_hgs_id.assert_called()
        self.assertEqual(mock_find_hgs_id.call_count, 2)

    @patch.object(hgs_id_module, 'find_hgs_id')
    def test_hgs_id_str(self, mock_find_hgs_id):
        data = HGSData.new(**copy.deepcopy(mock_data))
        _ = hgs_id('species1', raise_error=True, hgs_data=data)
        mock_find_hgs_id.assert_called()
        self.assertEqual(mock_find_hgs_id.call_count, 1)

    @patch.object(hgs_id_module, 'find_hgs_id')
    def test_hgs_id_mixture(self, mock_find_hgs_id):
        data = HGSData.new(**copy.deepcopy(mock_data_mixture), )
        _ = hgs_id(['mixture1'], raise_error=True, hgs_data=data)
        mock_find_hgs_id.assert_called()
        self.assertEqual(mock_find_hgs_id.call_count, 1)

    @patch.object(cr_module, 'cr_stop')
    @patch('builtins.print')
    def test_hgs_id_fail(self, mock_print, mock_cr):
        data = HGSData.new(**copy.deepcopy(mock_data_mixture))
        with self.assertRaises(SystemExit):
            _ = hgs_id([1], raise_error=True, hgs_data=data)

    def test_elements(self):
        from HGSpy import elements
        data = HGSData.new(**copy.deepcopy(mock_data))
        expected = (['atom1', 'atom2'], [3, 1])
        index = hgs_id('species2', hgs_data=data)
        self.assertEqual(elements('species2', hgs_data=data), expected)
        self.assertEqual(elements(index, hgs_data=data), expected)
        self.assertEqual(elements('CO2'), (['C', 'O'], [1, 2]))

    def test_find_hgsdata(self):
        data = HGSData.new(**copy.deepcopy(mock_data_mixture))
        tmp = find_hgs_id('species1', data, True,[], True)
        self.assertEqual(tmp, 0)
        tmp = find_hgs_id('mixture1', data, True, [], True)
        self.assertEqual(tmp, 3)

    @patch('builtins.print')
    def test_find_hgsdata_2(self, mock_print):
        data = HGSData.new(**copy.deepcopy(mock_data))
        tmp = find_hgs_id('species2', data, False,[], True)
        self.assertEqual(tmp, 1)

    @patch('builtins.print')
    def test_find_hgsdata_on_fail(self, mock_print):
        data = HGSData.new(**copy.deepcopy(mock_data_mixture))
        with self.assertRaises(SystemExit):
            find_hgs_id('mixture4', data, True, [], True)

        tmp = find_hgs_id('mixture4', data, True, [], False)
        self.assertIsNone(tmp)

class HGSIdRealDataTestCase(unittest.TestCase):

    def test_species_and_mixtures(self):
        from HGSpy.hgs import _DEFAULT_DATA as db
        self.assertEqual(hgs_id(['H2O', 'N2'], hgs_data=db), [db['name'].index('H2O'), db['name'].index('N2')])
        self.assertEqual(hgs_id('RP1', hgs_data=db), len(db) + db['comb'].index('RP1'))
        self.assertIsNone(hgs_id('not a species', raise_error=False, hgs_data=db))


if __name__ == '__main__':
    unittest.main()
