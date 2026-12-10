#!/usr/bin/env python
#
# HGSpy tests test_hgs.
#
# Unit tests of hgs.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import unittest
from unittest.mock import patch
import HGSpy.hgs_id as hgs_id_module
from HGSpy import g
from HGSpy.hgs import HGSData
from io import StringIO
import sys
import copy

from test.mock_database import mock_data
class TestHGSData(unittest.TestCase):

    def setUp(self):
        # Create a sample data dictionary
        self.sample_data = copy.deepcopy(mock_data)

    def test_init(self):
        hgs_data = HGSData(self.sample_data)
        self.assertEqual(len(hgs_data), 3)

    def test_name_index(self):
        db = HGSData.new(**copy.deepcopy(mock_data))
        db.append_dict({'name': 'species1'})
        # A repeated name keeps its first index, and an unknown name gives None.
        self.assertEqual(db._name_index('species1'), 0)
        self.assertIsNone(db._name_index('species4'))
        # Appending or replacing a field rebuilds the table.
        db.append_dict({'name': 'species4'})
        self.assertEqual(db._name_index('species4'), 4)
        db['name'] = ['species4', 'species1']
        self.assertEqual(db._name_index('species4'), 0)

    def test_new_databases_are_independent(self):
        first, second = HGSData.new(), HGSData.new()
        first.append_dict({'name': 'species1'})
        self.assertEqual(second['name'], [])
        self.assertEqual(HGSData.new()['name'], [])
        # The fields are copies, so the arguments stay unchanged.
        comb = ['mixture1']
        third = HGSData.new(comb=comb)
        third['comb'].append('mixture2')
        self.assertEqual(comb, ['mixture1'])
        self.assertIsNot(HGSData()._data, HGSData()._data)

    def test_len(self):
        hgs_data = HGSData(self.sample_data)
        self.assertEqual(len(hgs_data), 3)

    def test_str(self):
        hgs_data = HGSData(self.sample_data)
        self.assertEqual(str(hgs_data), str(self.sample_data))

    def test_getitem(self):
        hgs_data = HGSData(self.sample_data)
        self.assertEqual(hgs_data['name'], ['species1', 'species2', 'species3'])

    def test_setitem(self):
        hgs_data = HGSData(self.sample_data)
        hgs_data['name'] = ['new_species1', 'new_species2']
        self.assertEqual(hgs_data['name'], ['new_species1', 'new_species2'])

    @patch.object(hgs_id_module, 'hgs_id')
    def test_id(self, mock_hgs_id):
        hgs_data = HGSData(self.sample_data)
        mock_hgs_id.return_value = [0, 1]
        self.assertEqual(hgs_data.id(['species1', 'species2']), [0, 1])

    @patch('HGSpy.hgs_add_mixture')
    @patch('HGSpy.hgs_subt_mixture')
    def test_add_subt_mixture(self, mock_hgs_subt_mixture , mock_hgs_add_mixture):
        hgs_data = HGSData(self.sample_data)

        if self.assertRaises(Exception,
            hgs_data.add('mixture_name', ['species1', 'species2'], [50, 50])):
            self.assertTrue(False)

        if self.assertRaises(Exception,
            hgs_data.subt('mixture_name')):
            self.assertTrue(False)


    def test_rebuild(self):
        db = HGSData(self.sample_data)
        self.assertEqual(db.rebuild(['species1', 'species2'], [0.5, 0.5]),
                         (['species1', 'species2'], [0.5, 0.5]))

    @patch('HGSpy.hgs_print_info')
    def test_print_info(self, mock_hgs_print_info):

        captured_output = StringIO()

        sys.stdout = captured_output


        hgs_data = HGSData(self.sample_data)
        if self.assertRaises(Exception,hgs_data.print_info('species1')):
            self.assertTrue(False)
        captured_output.seek(0)
        output = captured_output.getvalue()

        self.assertIn("Species = <species1>   code = 0\n"
                      "- Composition:  atom1-2   atom2-1   \n"
                      "- Mm = 12.0000 \n"
                      " -----------------", output)


    def test_coefs(self):
        hgs_data = HGSData(self.sample_data)
        self.assertEqual(hgs_data.coefs(0, 500, all=True), ([1, 2, 3, 4, 5, 6,7], [7, 8, 9,10, 11, 12, 13]))

    def test_cp(self):
        hgs_data = HGSData(self.sample_data)
        self.assertAlmostEqual(hgs_data.cp(0, 500), 2602432881.4693513, places=4)

    def test_cp_from_coefficients(self):
        from HGSpy import R, cp
        self.assertAlmostEqual(cp([1, 2, 3, 4, 5, 6, 7], 2.), 129 * R)
        db = HGSData(self.sample_data)
        for T, interval in [(999., 'lv'), (1000., 'lv'), (1001., 'hv')]:
            with self.subTest(T=T):
                self.assertEqual(db.cp(0, T), cp(self.sample_data[interval][0], T))

    def test_cv_from_cp(self):
        from HGSpy import R, cv
        self.assertAlmostEqual(cv(0.030), 0.030 - R)

    def test_cv(self):
        hgs_data = HGSData(self.sample_data)
        self.assertAlmostEqual(hgs_data.cv(0, 500), 2602432881.4610367, places=4)

    def test_h_from_coefficients(self):
        from HGSpy import R, h
        self.assertAlmostEqual(h([1, 2, 3, 4, 5, 6, 7], 2.), 68 * R)
        db = HGSData(self.sample_data)
        for T, interval in [(999., 'lv'), (1000., 'lv'), (1001., 'hv')]:
            with self.subTest(T=T):
                self.assertEqual(db.h(0, T), h(self.sample_data[interval][0], T))

    def test_h(self):
        hgs_data = HGSData(self.sample_data)
        self.assertAlmostEqual(hgs_data.h(0, 500), 260347635896.8351, places=4)

    def test_s_from_coefficients(self):
        from math import log
        from HGSpy import R, s
        a = [1., 1., 2., 3., 4., 99., 5.]
        standard = R * (log(2.) + 35.)
        self.assertAlmostEqual(s(a, 2., 0., 'G'), standard)
        self.assertAlmostEqual(s(a, 2., 4., 'S'), standard)
        self.assertAlmostEqual(s(a, 2., 4., 'G'), standard - R * log(4.))
        self.assertAlmostEqual(s(a, 2., 4., 'G', Pref=2.), standard - R * log(2.))
        with self.assertRaises(TypeError):
            s(a, 2., 4., 'G', 2.)

    def test_s(self):
        hgs_data = HGSData(self.sample_data)
        self.assertAlmostEqual(hgs_data.s(0, 500, 1), 650956221.5934553, places=4)

    def test_g_from_properties(self):
        self.assertAlmostEqual(g(0.2, 10., 300.), -50.)
        db = HGSData(self.sample_data)
        S = db.s(0, 500., 4., Pref=2.)
        self.assertEqual(db.g(0, 500., 4., Pref=2.), g(S, db.h(0, 500.), 500.))

    def test_g(self):
        hgs_data = HGSData(self.sample_data)
        self.assertAlmostEqual(hgs_data.g(0, 500, 1), -65130474899.89255, places=4)


if __name__ == '__main__':
    unittest.main()
