#!/usr/bin/env python
#
# HGSpy tests test_downloader.
#
# Unit tests of downloader.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

import unittest

from HGSpy.data import download


class TestDownload(unittest.TestCase):

    def test_download_starts_without_mixtures(self):
        # Parse the packaged raw file instead of downloading it.
        db = download(download=False)
        self.assertEqual(len(db), 2966)
        self.assertEqual(db['comb'], [])
        # The mixtures of Ex00_download.py can then be added.
        db.add('air7921', ['N2', 'O2'], [79, 21])
        db.add('air', ['N2', 'O2', 'Ar', 'CO2'], [78.084, 20.946, 0.9340, 0.036])
        db.add('RP1', ['C10H22', 'C10H18'], [61.25, 38.75])
        self.assertEqual(db['comb'], ['air7921', 'air', 'RP1'])


if __name__ == '__main__':
    unittest.main()
