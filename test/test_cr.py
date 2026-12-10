#!/usr/bin/env python
#
# HGSpy tests test_cr.
#
# Unit tests of cr.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import os
import tempfile
import unittest

from HGSpy.cr import channel, cr_block, cr_report, cr_reset, CHANNEL_DICT


class TestCr(unittest.TestCase):

    def tearDown(self):
        cr_reset()

    def test_channel_add(self):
        first, second = channel('ch', 3., 1., 4., 2, 0), channel('ch', 5., 0.5, 6., 3, 0)
        total = first + second
        self.assertEqual((total.nop, total.tmin, total.tmax, total.tsum), (5, 0.5, 5., 10.))
        # Adding leaves both operands unchanged.
        self.assertEqual((first.nop, first.tsum), (2, 4.))

    def test_report_file(self):
        cr_reset()
        for _ in range(2):
            with cr_block('test.report'):
                pass
        self.assertGreater(CHANNEL_DICT['test.report'].tsum, 0.)
        with tempfile.TemporaryDirectory() as folder:
            fname = os.path.join(folder, 'report.csv')
            cr_report(fname)
            with open(fname) as file:
                lines = file.read().splitlines()
        self.assertEqual(lines[0], '# name, n, tmin, tmax, tavg, tsum')
        self.assertEqual(len(lines), 2)
        self.assertTrue(lines[1].startswith('test.report'))
        self.assertEqual(int(lines[1].split(',')[1]), 2)


if __name__ == '__main__':
    unittest.main()
