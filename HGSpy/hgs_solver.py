"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS Solvers

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import numpy as np, scipy.optimize

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.cr import cr, cr_start, cr_stop
from HGSpy.utils import raiseError
from HGSpy.hgs_secant import hgs_secant
from HGSpy.hgs_eq import hgs_eq_ids, options as opt_eq
from HGSpy.hgs_prop import hgs_prop_ids


_secant_defaults = options = {
    "xmin": 300,
    "xmax": 4000,
    "maxiter": 200,
    "epsx": 5,
    "epsy": 1,
    "fchange": 500,
    "info": 0,
    "dTp": 100,
}


def hastobezeroH_shifting(T, P, ni, ids, V0, opt_eq, hgs_data):
    """
    Function that must be zero for tipo == H
    """
    ni, _ = hgs_eq_ids(ids, ni, [T] * len(ids), P, opt_eq, hgs_data)
    return hgs_prop_ids(ids, ni, [T] * len(ids), P, ["H"], hgs_data)[0] - V0, ni


def hastobezeroH_frozen(T, P, ni, ids, V0, opt_eq, hgs_data):
    """
    Function that must be zero for tipo == H
    """
    return hgs_prop_ids(ids, ni, [T] * len(ids), P, ["H"], hgs_data)[0] - V0, ni


def hastobezeroS_shifting(T, P, ni, ids, V0, opt_eq, hgs_data):
    """
    Function that must be zero for tipo == S
    """
    ni, _ = hgs_eq_ids(ids, ni, [T] * len(ids), P, opt_eq, hgs_data)
    return hgs_prop_ids(ids, ni, [T] * len(ids), P, ["S"], hgs_data)[0] - V0, ni


def hastobezeroS_frozen(T, P, ni, ids, V0, opt_eq, hgs_data):
    """
    Function that must be zero for tipo == S
    """
    return hgs_prop_ids(ids, ni, [T] * len(ids), P, ["S"], hgs_data)[0] - V0, ni


@cr("HGS.solver")
def _eqcond_ids(
    ids,
    n0,
    typ,
    V0,
    P,
    flow="shifting",
    solver="hgs_secant",
    Tstar=3000,
    opt_eq=opt_eq,
    opt_sci={},
    opt_sec=options,
    hgs_data=_DEFAULT_DATA,
):
    '''Find a temperature that meets an enthalpy or entropy constraint.

    Args:
        ids (sequence): Species indices in composition order.
        n0 (sequence): Initial amount of each species (mol). Include possible products at zero
            mol.
        typ (str): 'H' for enthalpy or 'S' for entropy.
        V0 (float): Target total enthalpy (kJ) or entropy (kJ/K).
        P (float): Absolute pressure (bar).
        flow (str): Composition model, 'shifting' for local equilibrium or 'frozen' for fixed
            composition.
        solver (str): Temperature solver, normally 'hgs_secant'.
        Tstar (float): Initial temperature estimate (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options.
        opt_sci (dict): Additional keyword arguments for the selected SciPy solver.
        opt_sec (dict): HGS secant solver settings, including the bracket and tolerances.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Temperature (K), amounts (mol) and solver status. Solver status: 1 for
            convergence, -1 for the iteration limit, -2 for an unbracketed root.
    '''
    if typ not in ["H", "S"]:
        raiseError(f"Wrong type = {typ}")

    if flow.lower() == "shifting":
        hastobezero = hastobezeroH_shifting if typ == "H" else hastobezeroS_shifting
    else:
        hastobezero = hastobezeroH_frozen if typ == "H" else hastobezeroS_frozen

    if solver == "hgs_secant":
        Tp, n, flag = hgs_secant(
            lambda Ti, ni: hastobezero(Ti, P, ni, ids, V0, opt_eq, hgs_data), n0, opt_sec
        )
    else:
        # Use a solver from the scipy.optimize package
        Tp = getattr(scipy.optimize, solver)(
            lambda Ti: hastobezero(Ti[0], P, n0, ids, V0, opt_eq, hgs_data)[0], Tstar, **opt_sci
        )
        n = hastobezero(Tp[0], P, n0, ids, V0, opt_eq, hgs_data)[1]
        flag = 1
    return Tp, n, flag


def hgs_eqcond(species, n0, typ, V0, P, flow="shifting", options=None, *,
               solver="hgs_secant", Tstar=3000, opt_eq=opt_eq, opt_sci=None,
               hgs_data=_DEFAULT_DATA):
    '''Find the temperature at a specified total enthalpy or entropy.

    Args:
        species (sequence): Species or mixture names, or zero-based database indices.
        n0 (sequence): Initial amounts (mol), one per entry in species.
        typ (str): H for enthalpy or S for entropy.
        V0 (float): Target total enthalpy (kJ) or entropy (kJ/K).
        P (float): Absolute pressure (bar).
        flow (str): Shifting equilibrium or frozen composition.
        options (dict): Overrides for the secant bracket, tolerances and iteration settings.
        solver (str): Temperature solver. The default is hgs_secant.
        Tstar (float): Initial temperature (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings for shifting flow.
        opt_sci (dict): Additional SciPy temperature solver options.
        hgs_data (HGSData): Species database.

    Returns:
        tuple: Temperature (K), species, amounts (mol) and status. Status 1 means
            convergence, -1 the iteration limit and -2 an unbracketed root.
            Named mixtures expand into their component species.
    '''
    species = np.atleast_1d(species).tolist()
    n0 = np.atleast_1d(n0).tolist()
    if not species or len(species) != len(n0):
        raiseError("eqcond needs one initial amount per species")
    if all(isinstance(item, int) for item in species):
        ids = species
        if min(ids) < 0 or max(ids) >= len(hgs_data) + len(hgs_data["comb"]):
            raiseError("Species index outside the database in eqcond")
    else:
        ids = hgs_data.id(species)
    if max(ids) >= len(hgs_data):
        species, n0 = hgs_data.rebuild(species, n0)
        ids = hgs_data.id(species)

    settings = {**_secant_defaults, "epsx": 0.1, "fchange": 5, **(options or {})}
    Tp, n, flag = _eqcond_ids(ids, n0, typ, V0, P, flow or "shifting", solver,
                              Tstar, opt_eq, opt_sci or {}, settings, hgs_data)
    return Tp, species, n, flag
