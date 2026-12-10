#!/usr/bin/env python
#
# HGSpy tests test_hgs_solver.
#
# Unit tests of hgs_solver.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import copy
import unittest
from unittest.mock import patch
import HGSpy.hgs_solver as hgs_solver_module
from HGSpy.hgs_solver import options, hastobezeroH_frozen, hastobezeroS_frozen, \
    hastobezeroH_shifting, hastobezeroS_shifting, _eqcond_ids
from HGSpy.hgs import HGSData
from test.mock_database import mock_data


class EqcondInterfaceTest(unittest.TestCase):
    def test_enthalpy_and_entropy(self):
        import HGSpy as hgs
        opts = dict(xmin=500., xmax=1300., epsy=1.e-12, epsx=1.e-7)
        for key, flow in [('H', 'shifting'), ('S', 'frozen')]:
            target = hgs.prop(['N2'], [1.], 900., 2., key)
            for species in (['N2'], hgs.id(['N2'])):
                T, output, n, flag = hgs.eqcond(species, [1.], key, target, 2., flow, opts)
                self.assertEqual(output, species)
                self.assertEqual(flag, 1)
                self.assertAlmostEqual(T, 900., places=4)
                self.assertAlmostEqual(n[0], 1.)

    def test_failed_scipy_temperature(self):
        import HGSpy as hgs
        import numpy as np
        for status in (1,5):
            with patch('scipy.optimize.fsolve',return_value=(np.array([500.]),{},status,'')):
                T,_,_,flag = hgs.eqcond(['N2'],[1.],'H',1.,2.,'frozen',solver='fsolve')
                self.assertEqual((T,flag),([], -1))

    def test_frozen_expansion_is_scale_independent(self):
        import HGSpy as hgs
        for amount in (1.e-6,1.,1.e6):
            T,_,_,mach,flag,_ = hgs.isentropic(['N2'],[amount],3000.,10.,'frozen','P',8.)
            self.assertEqual(flag,1)
            # The default temperature search stops within its 1 K bracket tolerance.
            self.assertAlmostEqual(T,2853.3877,delta=1.)
            self.assertGreater(mach,0.)

    def test_mixture(self):
        import HGSpy as hgs
        db = hgs.HGSData.load()
        db.add('EqcondTestAir', ['N2', 'O2'], [80, 20])
        H = hgs.prop('EqcondTestAir', 1., 900., 1., 'H', hgs_data=db)
        for mixture in ('EqcondTestAir', db.id('EqcondTestAir')):
            T, species, n, flag = hgs.eqcond(mixture, 1., 'H', H, 1., 'frozen',
                                             {'epsy': 1.e-12, 'epsx': 1.e-7}, hgs_data=db)
            self.assertEqual((species, n, flag), (['N2', 'O2'], [0.8, 0.2], 1))
            self.assertAlmostEqual(T, 900., places=4)


class FlowCheckTest(unittest.TestCase):

    @patch('builtins.print')
    def test_misspelled_flow(self, mock_print):
        import HGSpy as hgs
        for flow in ('shiftng', 'froze'):
            with self.assertRaises(SystemExit):
                hgs.eqcond(['N2'], [1.], 'H', 0., 1., flow)
            self.assertIn(f'<{flow}>', mock_print.call_args[0][0])

    def test_flow_ignores_case(self):
        import HGSpy as hgs
        H = hgs.prop('N2', 1., 1000., 1., 'H')
        T, _, _, flag = hgs.eqcond(['N2'], [1.], 'H', H, 1., 'Frozen', {'epsx': 1.e-9, 'epsy': 1.e-9})
        self.assertEqual(flag, 1)
        self.assertAlmostEqual(T, 1000., places=6)


class HGSSolveTestCase(unittest.TestCase):

    def setUp(self):
        self.data = mock_data

    def test_hastobezeroH_shifting(self):
        with patch.object(hgs_solver_module, 'hgs_prop_ids') as mock_prop, \
              patch.object(hgs_solver_module, 'hgs_eq_ids') as mock_eq:
            mock_eq.side_effect = [[1,2]]
            _ = hastobezeroH_shifting(300, 12, [1, 1], [0, 1], 0, options,
                                  HGSData().new(copy.deepcopy(self.data)))

    @patch.object(hgs_solver_module, 'hgs_prop_ids')
    def test_hastobezeroH_frozen(self, mock_hgs_prop):
        hastobezeroH_frozen(300, 12, [1, 1], [0, 1], 0, options,
                            HGSData().new(copy.deepcopy(self.data)))

    @patch.object(hgs_solver_module, 'hgs_prop_ids')
    @patch.object(hgs_solver_module, 'hgs_eq_ids')
    def test_hastobezeroS_shifting(self, mock_hgs_eq, mock_hgs_prop):
        mock_hgs_eq.side_effect = [[1, 2]]
        hastobezeroS_shifting(300, 12, [1, 1], [0, 1], 0, options,
                              HGSData().new(copy.deepcopy(self.data)))

    @patch.object(hgs_solver_module, 'hgs_prop_ids')
    def test_hastobezeroS_frozen(self, mock_hgs_prop):
        hastobezeroS_frozen(300, 12, [1, 1], [0, 1], 0, options,
                            HGSData().new(copy.deepcopy(self.data)))

    @patch.object(hgs_solver_module, 'hgs_secant')
    def test_hgs_solver_H(self, mock_hgs_secant):
        mock_hgs_secant.side_effect = [[1,2,3]]
        _eqcond_ids(
            [0, 1],
            [1, 1],
            'H',
            0,
            12,
            flow='shifting',
            solver='hgs_secant',
            Tstar=3000,
            opt_sec=options,
            hgs_data=HGSData().new(copy.deepcopy(self.data))
        )
    @patch.object(hgs_solver_module, 'hgs_secant')
    def test_hgs_solver_S(self, mock_hgs_secant):
        mock_hgs_secant.side_effect = [[1,2,3]]
        _eqcond_ids(
            [0, 1],
            [1, 1],
            'H',
            0,
            12,
            flow='shifting',
            solver='hgs_secant',
            Tstar=3000,
            opt_sec=options,
            hgs_data=HGSData().new(copy.deepcopy(self.data))
        )

    @patch.object(hgs_solver_module, 'hgs_secant')
    def test_hgs_solver_frozen(self, mock_hgs_secant):
        mock_hgs_secant.side_effect = [[1, 2, 3]]
        _eqcond_ids(
            [0, 1],
            [1, 1],
            'H',
            0,
            12,
            flow='frozen',
            solver='hgs_secant',
            Tstar=3000,
            opt_sec=options,
            hgs_data=HGSData().new(copy.deepcopy(self.data))
        )

    @patch('builtins.print')
    def test_hgs_solver_no_prop(self, mock_print):
        with self.assertRaises(SystemExit):
            _eqcond_ids(
                [0, 1],
                [1, 1],
                'G',
                0,
                12,
                flow='frozen',
                solver='hgs_secant',
                Tstar=3000,
                opt_sec=options,
                hgs_data=HGSData().new(copy.deepcopy(self.data))
            )



if __name__ == '__main__':
    unittest.main()
