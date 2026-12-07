"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import os

# Paths to important files
DATAPATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
HGSDATA = os.path.join(DATAPATH, "data.hgs")
RAWDATA = os.path.join(DATAPATH, "DATA_7_coef.txt")

from . import data
from HGSpy.hgs import HGSData
from HGSpy.definitions import R
from HGSpy.cr import cr_start, cr_stop, cr_reset, cr_info
from HGSpy.utils import set_options, get_options

# HGS functions
from HGSpy.hgs_id import hgs_id as _lookup_ids
from HGSpy.hgs_find import hgs_find
from HGSpy.hgs_mixture import hgs_add_mixture, hgs_subt_mixture, hgs_rebuild
from HGSpy.hgs_print import hgs_print_info
from HGSpy.hgs_prop import hgs_prop as prop, hgs_single as single
from HGSpy.hgs_eq import hgs_eq as eq
from HGSpy.hgs_Tp import hgs_Tp as Tp
from HGSpy.hgs_isentropic import hgs_isentropic as isentropic
from HGSpy.hgs_nozzle import hgs_nozzle as nozzle
from HGSpy.hgs_solver import options


def id(species, hgs_data=HGSData.load(), raise_error=True):
    '''Look up species and mixture indices.

    Args:
        species (str or list[str]): Name or names to look up.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.
        raise_error (bool): Raise an error for an unknown name. False gives None for that entry.

    Returns:
        list: Zero-based indices in input order.
    '''
    return _lookup_ids(species, hgs_data, raise_error)


def add_mixture(name, species, percent, hgs_data=HGSData.load()):
    '''Register a mixture in the supplied database.

    Args:
        name (str): New mixture name.
        species (list[str]): Species names in composition order.
        percent (sequence): Mole percentages of the components, in species order.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        HGSData: Updated database.
    '''
    return hgs_add_mixture(name, species, percent, hgs_data)


def subt_mixture(name, hgs_data=HGSData.load()):
    '''Remove a named mixture from the supplied database.

    Args:
        name (str): Existing mixture name.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        HGSData: Updated database.
    '''
    return hgs_subt_mixture(name, hgs_data)


def rebuild(species, n, T, hgs_data=HGSData.load()):
    '''Expand named mixtures and sum the amounts of repeated species.

    Args:
        species (list[str]): Species names in composition order.
        n (sequence): Amount of each species (mol).
        T (float or sequence): Temperature (K), shared or per input component.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Species, amounts (mol) and expanded temperatures (K). Temperatures are not merged
            when repeated species are combined.
    '''
    return hgs_rebuild(species, n, T, hgs_data)


def print_info(name, hgs_data=HGSData.load()):
    '''Print the elemental composition and molar mass of a species or the percentages of a mixture.

    Args:
        name (str): Database name.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.
    '''
    return hgs_print_info(name, hgs_data)


def find(name, complete=False, hgs_data=HGSData.load()):
    '''Print species and mixtures whose names contain a substring.

    Args:
        name (str): Case-sensitive search string.
        complete (bool): Search the full database names when True.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.
    '''
    return hgs_find(name, complete, hgs_data)


del os, hgs, definitions, cr, utils
del hgs_id, hgs_prop, hgs_solver, hgs_mixture, hgs_print
del hgs_eq, hgs_Tp, hgs_isentropic, hgs_nozzle
