"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS Mixture main functions

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import numpy as np

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.cr import cr
from HGSpy.utils import raiseError


# Absolute tolerance (%) on the total of the mixture percentages.
PERCENT_TOL = 1.e-6


@cr("HGS.add_mixture")
def hgs_add_mixture(name, species, percent, *, hgs_data=_DEFAULT_DATA):
    '''Register a mixture in the supplied database.

    Args:
        name (str): New mixture name.
        species (list[str] or list[int]): Species or mixture names, or zero-based database
            indices, in composition order.
        percent (sequence): Mole percentages of the components, in species order.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.
    '''
    # Integer entries are database indices of species or mixtures.
    if type(species) is list and all(isinstance(s,(int,np.integer)) for s in species):
        ns      = len(hgs_data)
        species = [hgs_data["name"][i] if i < ns else hgs_data["comb"][i - ns] for i in species]

    if hgs_data.id(name, raise_error=False) is not None:
        raiseError("Ups,.. this name is already used")

    ids = hgs_data.id(species, raise_error=False)
    if None in ids:
        raiseError("Ups,.. at least one of the species is not in the hgs_data")

    # The percentages must add up to 100 within rounding.
    if abs(np.sum(percent) - 100.) > PERCENT_TOL:
        raiseError("Ups,... The total percentage is not 100%")

    if name is not str:
        name = name[:]

    lm = len(hgs_data["mm"])
    if np.max(ids) >= lm:
        buildS, buildP = [], []
        for ii in range(len(ids)):
            if ids[ii] >= lm:
                for jj in range(len(hgs_data["cspec"][ids[ii] - lm])):
                    buildS.append(hgs_data["cspec"][ids[ii] - lm][jj])
                    buildP.append(hgs_data["cper"][ids[ii] - lm][jj] * percent[ii] / 100)
            else:
                buildS.append(species[ii])
                buildP.append(percent[ii])

        species = buildS
        percent = buildP

    hgs_data["comb"].append(name)
    hgs_data["cspec"].append(species)
    hgs_data["cper"].append(percent)


@cr("HGS.subt_mixture")
def hgs_subt_mixture(name, *, hgs_data=_DEFAULT_DATA):
    '''Remove a named mixture from the supplied database.

    Args:
        name (str): Existing mixture name.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.
    '''
    ids = hgs_data.id(name, raise_error=False)
    if ids is None or ids < len(hgs_data):
        raiseError("Expected the name of a registered mixture")

    delet = ids - len(hgs_data["mm"])
    hgs_data["comb"].pop(delet)
    hgs_data["cspec"].pop(delet)
    hgs_data["cper"].pop(delet)


@cr("HGS.rebuild")
def hgs_rebuild(species, n, *, hgs_data=_DEFAULT_DATA):
    '''Expand named mixtures and sum the amounts of repeated species.

    Each mixture is expanded where it appears, and a repeated species is merged into its
    first appearance, so ['RP1','air7921','O2'] gives ['C10H22','C10H18','N2','O2'].

    Args:
        species (list[str]): Species names in composition order.
        n (sequence): Amount of each species (mol).
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Expanded species and corresponding amounts (mol), in order of first appearance.
    '''
    if type(species) is str:
        species = [species]
    if type(n) in (float, int, np.float64, np.float32):
        n = [n]
    if type(species[0]) is int:
        nspec = [None] * len(species)
        for ii in range(len(species)):
            if species[ii] < len(hgs_data):
                nspec[ii] = hgs_data["name"][species[ii]]
            else:
                nspec[ii] = hgs_data["comb"][species[ii] - len(hgs_data)]
        species = nspec

    # Expand each mixture in place; the dictionary keeps the order of first appearance.
    amounts = {}
    for name, amount in zip(species, n):
        index = hgs_data.id(name)
        if index >= len(hgs_data):
            index -= len(hgs_data)
            for component, percent in zip(hgs_data["cspec"][index], hgs_data["cper"][index]):
                amounts[component] = amounts.get(component, 0.) + amount * percent / 100
        else:
            amounts[name] = amounts.get(name, 0.) + amount

    return list(amounts), list(amounts.values())


def _rebuild_state(species, n, T, hgs_data):
    '''Expand an inlet composition while keeping each component at its inlet temperature.'''
    if len(set(T)) == 1:
        names, amounts = hgs_data.rebuild(species, n)
        return names, amounts, [T[0]] * len(names)

    # Combine only components at the same temperature to preserve inlet enthalpy.
    amounts = {}
    for name, amount, temperature in zip(species, n, T):
        names, moles = hgs_data.rebuild([name], [amount])
        for component, moles_i in zip(names, moles):
            key = component, temperature
            amounts[key] = amounts.get(key, 0.) + moles_i
    return [k[0] for k in amounts], list(amounts.values()), [k[1] for k in amounts]
