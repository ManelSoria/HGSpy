#!/usr/bin/env python
#
# HGSpy tests mock_database.
#
# Small mock databases for the unit tests.
#
# By Caleb Fuster, Manel Soria and Arnau Miró.
#
# Last rev: 10/12/2026

mock_data = \
    {
            'name': ['species1', 'species2', 'species3'],
            'state': ["G", "G", "S"],
            'lim': [[300, 1000, 5000], [200, 800, 4000], [300, 1000, 5000]],
            'ena': [["atom1", "atom2"], ["atom1", "atom2"], ["atom1", "atom2"]],
            'nat': [[2,1], [3,1], [3,2]],
            'lv': [[1, 2, 3,4, 5, 6,7], [7, 8, 9,10, 11, 12, 13],[13,14,15,16,17,18,19]],
            'hv': [[7, 8, 9,10, 11, 12, 13], [1, 2, 3,4, 5, 6,7], [13,14,15,16,17,18,19]],
            'mm': [12,23, 24],
            'comb': [],
            'cspec': [],
            'cper': []

        }

mock_data_mixture = \
    {
            'name': ['species1', 'species2', 'species3'],
            'state': ["G", "G", "S"],
            'lim': [[300, 1000, 5000], [200, 800, 4000], [300, 1000, 5000]],
            'ena': [["atom1", "atom2"], ["atom1", "atom2"], ["atom1", "atom2"]],
            'nat': [[2,1], [3,1], [3,2]],
            'lv': [[1, 2, 3,4, 5, 6,7], [7, 8, 9,10, 11, 12, 13],[13,14,15,16,17,18,19]],
            'hv': [[7, 8, 9,10, 11, 12, 13], [1, 2, 3,4, 5, 6,7], [13,14,15,16,17,18,19]],
            'mm': [12,23, 24],
            'comb': ['mixture1'],
            'cspec': [['species1', 'species2']],
            'cper': [[1,4]]

        }