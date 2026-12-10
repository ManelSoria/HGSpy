#!/usr/bin/env python
#
# HGSpy hgs_Tp.
#
# Adiabatic flame temperature.
#
# By Caleb Fuster, Manel Soria and Arnau Miró, ESEIAAT UPC.
#
# Last rev: 10/12/2026

import numpy as np

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.hgs_mixture import _rebuild_state
from HGSpy.cr import cr
from HGSpy.utils import raiseError
from HGSpy.hgs_prop import hgs_prop_ids
from HGSpy.hgs_eq import options as opt_eq
from HGSpy.hgs_solver import _eqcond_ids, options as opt_sec


def hgs_Tp_ids(ids, n0, typ, V0, P, flow, solver, Tstar, opt_eq, opt_sci, opt_sec, hgs_data):
    '''Find the adiabatic temperature with species given as database indices.

    Args:
        ids (sequence): Species indices in composition order.
        n0 (sequence): Initial amount of each species (mol).
        typ (str): 'T' for inlet temperatures or 'H' for the total inlet enthalpy.
        V0 (sequence): Inlet temperature of each species (K), or the total inlet enthalpy (kJ)
            as its first entry.
        P (float): Absolute pressure (bar).
        flow (str): Composition model, 'shifting' or 'frozen'.
        solver (str): Temperature solver, normally 'hgs_secant'.
        Tstar (float): Initial temperature estimate (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options.
        opt_sci (dict): Keyword arguments for the selected SciPy temperature solver.
        opt_sec (dict): HGS secant solver settings.
        hgs_data (HGSData): Thermodynamic database.

    Returns:
        tuple: Temperature (K), amounts (mol) and solver status, 1 for convergence and -1 for
            a failed search.
    '''
    # Compute initial enthalpy
    H = hgs_prop_ids(ids, n0, V0, P, ["H"], hgs_data)[0] if typ == "T" else V0[0]
    # Solve for adiabatic flame temperature
    Tp, n, flag = _eqcond_ids(
        ids,
        n0,
        "H",
        H,
        P,
        flow=flow,
        opt_sci=opt_sci,
        solver=solver,
        Tstar=Tstar,
        opt_sec=opt_sec,
        opt_eq=opt_eq,
        hgs_data=hgs_data,
    )
    return Tp, n, flag


@cr("HGS.Tp")
def hgs_Tp(
    species,
    n0,
    typ,
    V0,
    P,
    options=None,
    *,
    flow="shifting",
    solver="hgs_secant",
    Tstar=3000,
    opt_eq=opt_eq,
    opt_sci={},
    opt_sec=opt_sec,
    hgs_data=_DEFAULT_DATA,
):
    '''Find the adiabatic reaction temperature at fixed pressure and inlet enthalpy.

    Args:
        species (list[str]): Species names in composition order.
        n0 (sequence): Initial amount of each species (mol). Include possible products at zero
            mol.
        typ (str): 'T' for inlet temperature or 'H' for total inlet enthalpy.
        V0 (float or sequence): Inlet temperature (K), shared or per species, or total inlet
            enthalpy (kJ).
        P (float): Absolute pressure (bar).
        options (dict): Optional settings for the temperature search.
        flow (str): Frozen or shifting composition.
        solver (str): Temperature solver, normally 'hgs_secant'.
        Tstar (float): Initial temperature estimate (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options.
        opt_sci (dict): Keyword arguments for the selected SciPy temperature solver.
        opt_sec (dict): HGS secant solver settings, including the bracket and tolerances.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Temperature (K), species, amounts (mol) and solver status. Solver status: 1 for
            convergence, -1 for a failed search. An unbracketed root raises RuntimeError.
    '''
    if typ not in ["H", "T"]:
        raiseError(f"Wrong type = {typ}")
    if type(V0) in (float, int, np.float64, np.float32):
        V0 = [V0] * len(species)
    if len(V0) == 1:
        V0 = [V0[0]] * len(species)

    ids = hgs_data.id(species)
    # Rebuild mixtures
    if np.max(ids) >= len(hgs_data):
        species, n0, V0 = _rebuild_state(species, n0, V0, hgs_data)
        ids = hgs_data.id(species)

    opt_sec = {**opt_sec, **(options or {})}
    Tp, n, flag = hgs_Tp_ids(
        ids, n0, typ, V0, P, flow, solver, Tstar, opt_eq, opt_sci, opt_sec, hgs_data
    )

    # Return output
    return Tp, species, n, flag
