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
