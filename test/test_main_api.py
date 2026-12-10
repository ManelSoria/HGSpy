#!/usr/bin/env python
#
# HGSpy tests test_main_api.
#
# Unit tests of the public interface of the package.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import unittest

import numpy as np
import HGSpy as hgs
from HGSpy.hgs_isentropic import hgs_isentropic
from HGSpy.hgs_Tp import hgs_Tp


class MainAPITest(unittest.TestCase):
    def test_composition(self):
        name = 'TestMainAPIMixture'
        self.assertIsNone(hgs.add_mixture(name, ['N2', 'O2'], [80, 20]))
        try:
            self.assertEqual(hgs.id([name]), [hgs.id(name)])
            species, amounts = hgs.rebuild(name, 2.)
            self.assertEqual(species, ['N2', 'O2'])
            np.testing.assert_allclose(amounts, [1.6, 0.4])
            expected = hgs.prop(species, amounts, 300., 1., 'H')
            expected += hgs.single('Ar', 'h', 500., 1.)
            result = hgs.prop([name, 'Ar'], [2., 1.], [300., 500.], 1., 'H')
            self.assertTrue(np.isscalar(result))
            np.testing.assert_allclose(result, expected)
        finally:
            self.assertIsNone(hgs.subt_mixture(name))
        self.assertIsNone(hgs.id(name, raise_error=False))

    def test_property_selection(self):
        state = ['N2'], [1.], 300., 1.
        all_values = hgs.prop(*state)
        self.assertIsInstance(all_values, list)
        self.assertEqual(len(all_values), 9)
        self.assertEqual(hgs.prop(*state, 'Cp'), all_values[1])
        self.assertEqual(hgs.prop(*state, 'Cp', 'Mm'), [all_values[1], all_values[0]])

    def test_temperature_and_expansion(self):
        temperature = dict(xmin=250., xmax=1400., epsx=1.e-6, epsy=1.e-10, fchange=3.)
        pressure = dict(xmin=0.8, xmax=4.5, epsx=1.e-9, epsy=1.e-7)
        self.assertIs(hgs.Tp, hgs_Tp)
        self.assertIs(hgs.isentropic, hgs_isentropic)
        Tp, species, amounts, flag = hgs_Tp(['N2'], [1.], 'T', 1000., 5., temperature,
                                            flow='frozen')
        self.assertEqual((species, amounts, flag), (['N2'], [1.], 1))
        self.assertAlmostEqual(Tp, 1000., places=4)
        args = species, amounts, Tp, 5., 'frozen'
        T, species, amounts, P, flag, v = hgs_isentropic(*args, 'M', 1., temperature, pressure)
        self.assertEqual((species, amounts, flag), (['N2'], [1.], 1))
        T2, _, _, mach, flag, v2 = hgs_isentropic(*args, 'P', P, temperature)
        self.assertEqual(flag, 1)
        np.testing.assert_allclose([T2, mach, v2], [T, 1., v], rtol=1.e-5)
