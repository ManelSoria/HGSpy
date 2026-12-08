"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS Equilibrium algorithm

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

from functools import lru_cache

import numpy as np
from scipy.optimize import minimize, Bounds

from HGSpy.cr import cr
from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.hgs_mixture import _rebuild_state
from HGSpy.utils import raiseError, raiseWarning
from HGSpy.definitions import R


options = {
    "method": "SLSQP",
    "tol": 1e-9,
    "options": {"disp": False},
}


# Parameters minimization
@lru_cache(maxsize=1)
def _element_matrix(composition):
    elements = sorted({element for species in composition for element,count in species})
    rows = {element:i for i,element in enumerate(elements)}
    matrix = np.zeros((len(elements),len(composition)))
    for column,species in enumerate(composition):
        for element,count in species:
            matrix[rows[element],column] += count
    matrix.setflags(write=False)
    return matrix


def parameters_min(ids, n0, hgs_data):
    '''Build the constraints for Gibbs energy minimisation.

    Args:
        ids (sequence): Species indices in composition order.
        n0 (sequence): Initial amount of each species (mol). Include possible products at zero
            mol.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Nonnegative SciPy bounds and an elemental balance equality constraint.
    '''
    # Bounds
    bounds = Bounds([0] * len(ids), [np.inf] * len(ids))

    # Equality
    names = hgs_data["ena"]
    counts = hgs_data["nat"]
    composition = tuple(tuple(zip(names[i],counts[i])) for i in ids)
    Aeq = _element_matrix(composition)
    beq = Aeq @ n0
    linear = {"type":"eq","fun":lambda x: Aeq @ x - beq,"jac":lambda x: Aeq}

    return bounds, linear


def hgs_eq_ids(ids, n0, T, P, options, hgs_data):
    """
    Main function for hgs_eq working with ids instead of species
    """
    # Entropy uses ideal gas partial pressures for every species.
    if any(hgs_data["state"][i] != "G" for i in ids):
        raiseError("Ups,.. Right now entropy can be calculated only for gas mixtures")

    T  = np.asarray(T)
    H  = np.array([hgs_data.h(i,Ti) for i,Ti in zip(ids,T)])
    S0 = np.array([hgs_data.s(i,Ti,1.) for i,Ti in zip(ids,T)])

    def minG(n):
        partial = P * n / np.sum(n)
        # Zero partial pressure skips the pressure correction in HGS.
        logp = np.log(partial,out=np.zeros_like(partial),where=partial != 0.)
        return np.dot(n,H - T * (S0 - R * logp))

    # Function minimization parameter
    bounds, linear = parameters_min(ids, n0, hgs_data)
    res = minimize(
        minG,
        n0,
        method=options["method"],
        tol=options["tol"],
        constraints=linear,
        options=options["options"],
        bounds=bounds,
    )

    if not res.success:
        raiseWarning("Ups,... minimize has failed in hgs_eq.")

    return res.x, res.fun


@cr("HGS.eq")
def hgs_eq(species, n0, T, P, options=options, *, hgs_data=_DEFAULT_DATA):
    '''Minimise Gibbs energy at fixed temperature and pressure while conserving each element.

    Args:
        species (list[str]): Species names in composition order.
        n0 (sequence): Initial amount of each species (mol). Include possible products at zero
            mol.
        T (float): Temperature (K).
        P (float): Absolute pressure (bar).
        options (dict): Minimiser settings: method, tol and options. The default method is
            SLSQP.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Species, equilibrium amounts (mol) and minimum total Gibbs energy (kJ).
    '''
    if len(species) != len(n0):
        raiseError("Ups..., Species and mols have not the same length. Check it")
    if type(T) in (float, int, np.float64, np.float32):
        T = [T] * len(species)
    if len(T) == 1:
        T = [T[0]] * len(species)

    ids = hgs_data.id(species)
    # Rebuild mixtures
    if np.max(ids) >= len(hgs_data):
        species, n0, T = _rebuild_state(species, n0, T, hgs_data)
        ids = hgs_data.id(species)

    return species, *hgs_eq_ids(ids, n0, T, P, options, hgs_data)
