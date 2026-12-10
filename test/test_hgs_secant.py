#!/usr/bin/env python
#
# HGSpy tests test_hgs_secant.
#
# Unit tests of hgs_secant.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import unittest
from unittest.mock import patch
import HGSpy.hgs_secant as hgs_secant_module

import numpy as np

from HGSpy.hgs_secant import hgs_secant


class HGSSecantTestCase(unittest.TestCase):
    def test_public_defaults_and_overrides(self):
        from HGSpy import secant

        calls = []
        def residual(x, n):
            calls.append(x)
            return x - 900., n

        self.assertIs(secant, hgs_secant)
        self.assertEqual(secant(residual, [1.]), (900., [1.], 1))
        self.assertEqual(calls[:3], [300, 4000, 2150])
        calls.clear()
        settings = {"xmin": 100., "maxrange": 5000.}
        self.assertEqual(secant(residual, [1.], settings, ilevel=1), (900., [1.], 1))
        self.assertEqual(calls, [100., 4000, 900.])
        self.assertEqual(settings, {"xmin": 100., "maxrange": 5000.})


    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant(self, mock_block):
        def fun(x,l):
            return x -20, l
        opt_sec = {
            'xmin': 0,
            'xmax': 30,
            'maxiter': 1000,
            'epsx': 0.1,
            'epsy': 0.001,
            'fchange': 1,
            'info': 0,
            'dTp': 1

        }
        res, *_ = hgs_secant(fun, [3], opt_sec, ilevel=0)

        self.assertEqual(res, 20)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_squared(self, mock_block):
        def fun(x, l):
            return 0.0000001*x**2+ 2*x- 90, l

        opt_sec = {
            'xmin': -500,
            'xmax': 1500,
            'maxiter': 10000,
            'epsx': 0.1,
            'epsy': 0.001,
            'fchange': 1,
            'info': 0,
            'dTp': 1

        }
        res, *_ = hgs_secant(fun, [3], opt_sec, ilevel=0)

        self.assertAlmostEqual(res, 44.9999, places=4)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_squared_2(self, mock_block):
        def fun(x, l):
            return -0.0000001 * x ** 2 - 2 * x + 90, l

        opt_sec = {
            'xmin': -500,
            'xmax': 1500,
            'maxiter': 10000,
            'epsx': 0.1,
            'epsy': 0.001,
            'fchange': 1,
            'info': 0,
            'dTp': 1

        }
        res, *_ = hgs_secant(fun, [3], opt_sec, ilevel=0)

        self.assertAlmostEqual(res, 44.9999, places=4)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_no_sign_change(self, mock_block):
        def fun(x, l):
            return x - 20, l

        opt_sec = {
            'xmin': 25,
            'xmax': 30,
            'maxiter': 1000,
            'epsx': 0.1,
            'epsy': 0.001,
            'fchange': 1,
            'info': 0,
            'dTp': 1

        }

        with self.assertRaises(RuntimeError):
            hgs_secant(fun, [3], opt_sec, ilevel=0)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_nonfinite_end(self, mock_block):
        def fun(x, l):
            return (np.nan if x == 0. else x - 1.), l

        with self.assertRaises(RuntimeError):
            hgs_secant(fun, [3], {'xmin': 0., 'xmax': 2.}, ilevel=0)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_out_of_iter(self, mock_block):
        calls = []
        def fun(x, l):
            calls.append(x)
            return x**5 - 1., l

        opt_sec = {
            'xmin': 0.,
            'xmax': 2.,
            'maxiter': 3,
            'epsx': 1.e-9,
            'epsy': 1.e-12,
            'fchange': 1.e-9,
            'info': 0,
            'dTp': 1
        }
        self.assertEqual(hgs_secant(fun, [3], opt_sec, ilevel=0), ([], [], -1))
        self.assertEqual(len(calls), 5)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_bracket_below_epsx(self, mock_block):
        calls = []
        def fun(x, l):
            calls.append(x)
            return (-1. if x < 1. else 1.), l

        opt_sec = {
            'xmin': 0.,
            'xmax': 2.,
            'maxiter': 1000,
            'epsx': 1.e-3,
            'epsy': 0.5,
            'fchange': 1.e-9,
            'info': 0,
            'dTp': 1
        }
        # The step residual never meets epsy, so the search stops on the bracket width.
        root, n, flag = hgs_secant(fun, [3], opt_sec, ilevel=0)
        self.assertEqual(flag, 1)
        self.assertAlmostEqual(root, 1., delta=1.e-3)
        self.assertLess(len(calls), 20)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_accepted_refinement(self, mock_block):
        calls = []
        def fun(x, n):
            calls.append((x, n))
            return 1.e-4 * (x - 900.) * (x + 5000.), ('n', x)

        root, n, flag = hgs_secant(fun, ('n0', None), {'epsx': 1.e-9, 'epsy': 1.e-9}, ilevel=0)

        self.assertEqual(flag, 1)
        self.assertAlmostEqual(root, 900., places=6)
        np.testing.assert_allclose([x for x, _ in calls[:5]], [300., 4000., 2150., 800., 1000.])
        # The first secant step starts from the composition of the adopted bracket end.
        self.assertEqual(calls[5][1][0], 'n')
        self.assertAlmostEqual(calls[5][1][1], 800.)

    @patch.object(hgs_secant_module, 'cr_block')
    def test_hgs_secant_rejected_refinement(self, mock_block):
        calls = []
        def fun(x, n):
            calls.append((x, n))
            return (x / 1000.)**3 - 0.216, ('n', x)

        root, n, flag = hgs_secant(fun, ('n0', None), {'epsx': 1.e-9, 'epsy': 1.e-9, 'dTp': 10.}, ilevel=0)

        self.assertEqual(flag, 1)
        self.assertAlmostEqual(root, 600., places=4)
        # The candidate bracket misses the root, so the original end compositions are kept.
        self.assertTrue(800. < calls[3][0] < calls[4][0] < 4000.)
        self.assertEqual(calls[5][1], ('n', 300))

if __name__ == '__main__':
    unittest.main()
