#!/usr/bin/env python
#
# HGSpy tests test_hgs_eq.
#
# Unit tests of hgs_eq.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import unittest
from unittest.mock import patch, MagicMock
import HGSpy.hgs_eq as hgs_eq_module
from HGSpy.hgs_eq import parameters_min, hgs_eq_ids, hgs_eq, options
from HGSpy.hgs import HGSData
from test.mock_database import mock_data
import numpy as np
import copy


class HGSeqTestCase(unittest.TestCase):
    def test_parameters_min(self):
        data = HGSData().new(**mock_data)
        bound, dictionary = parameters_min([0,1],[1,1], data)
        self.assertTrue(np.array_equal(bound.lb,[0]*2))
        self.assertTrue(np.array_equal(bound.ub, [np.inf] * 2))

        func = dictionary['fun']

        self.assertTrue(np.array_equal(func([3,2]), [7,3]))
        self.assertTrue(np.array_equal(func([1, 2]), [3, 1]))

    def test_hgs_eq_ids(self):
        from HGSpy.hgs import _DEFAULT_DATA as db
        ids = db.id(['CO2','CO','O2'])
        amounts,gibbs = hgs_eq_ids(ids,[1.,0.,0.],[2500.]*3,1.,options,db)
        self.assertAlmostEqual(amounts[1],0.12988808768,places=8)
        self.assertTrue(np.isfinite(gibbs))

    def test_hgs_eq(self):
        species = ['CO2','CO','O2']
        for scale,T in zip((1.e-9,1.,1.e6),(2500.,[2500.],[2500.]*3)):
            _,amounts,_ = hgs_eq(species,[scale,0.,0.],T,1.)
            self.assertAlmostEqual(amounts[1]/scale,0.12988808768,places=8)

    def test_iteration_limit(self):
        settings = {**options,'options':{'maxiter':1}}
        with self.assertRaises(RuntimeError):
            hgs_eq(['CO2','CO','O2'],[1.,0.,0.],2500.,1.,settings)

    @patch('builtins.print')
    def test_hgs_eq_fail(self, mock_print):

        class TmpClass:
            x = np.array([1.])
            success =  True
            fun = 0.

        data = HGSData().new(**copy.deepcopy(mock_data))

        with self.assertRaises(SystemExit),  patch.object(hgs_eq_module, 'minimize', return_value=TmpClass()) as mock_minimize:
            x, fun = hgs_eq([0, 1], [1, 2, 3], 3000, 12, options, hgs_data=data)



if __name__ == '__main__':
    unittest.main()
