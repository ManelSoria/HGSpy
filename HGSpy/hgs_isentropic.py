#!/usr/bin/env python
#
# HGSpy hgs_isentropic.
#
# Isentropic expansion to a given pressure or Mach number.
#
# By Caleb Fuster, Manel Soria and Arnau Miró, ESEIAAT UPC.
#
# Last rev: 10/12/2026

import numpy as np

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.hgs_mixture import _rebuild_state
from HGSpy.cr import cr
from HGSpy.utils import raiseError, raiseWarning
from HGSpy.hgs_prop import hgs_prop_ids
from HGSpy.hgs_eq import hgs_eq_ids, options as opt_eq
from HGSpy.hgs_solver import _eqcond_ids, FLOWS
from HGSpy.hgs_secant import hgs_secant


# Temperature search defaults of an isentropic expansion. epsy=None scales the entropy
# tolerance with the largest inlet amount.
ISENTROPIC_OPTIONS = {
    "xmin": 300,
    "xmax": 5000,
    "maxiter": 50,
    "epsx": 1,
    "epsy": None,
    "fchange": 25,
    "maxrange": 1500,
    "info": 0,
    "dTp": 100,
}


def hastobeS_shifting(S, Tstar, Pstar, ids, ni, hgs_data, opt_eq=opt_eq):
    '''Entropy residual at a trial temperature with the composition in equilibrium.

    Args:
        S (float): Target entropy (kJ/K).
        Tstar (float): Trial temperature (K).
        Pstar (float): Absolute pressure (bar).
        ids (sequence): Species indices in composition order.
        ni (sequence): Amount of each species (mol). They set the element inventory.
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options. Defaults to the
            module settings.

    Returns:
        tuple: Entropy minus the target (kJ/K) and the equilibrium amounts (mol).
    '''
    ni, _ = hgs_eq_ids(ids, ni, [Tstar] * len(ni), Pstar, opt_eq, hgs_data)
    Si = hgs_prop_ids(ids, ni, [Tstar] * len(ni), Pstar, ["S"], hgs_data)[0]
    return Si - S, ni


def hastobeM_shifting(V1, m, h1, Pstar, S, ids, n, hgs_data, opt_eq=opt_eq, temperature_options=ISENTROPIC_OPTIONS):
    '''Mach residual at a trial pressure with the composition in equilibrium. Solves the
    isentropic temperature at the trial pressure and compares the outlet Mach number with
    the target.

    Args:
        V1 (float): Target Mach number.
        m (float): Mixture mass (kg).
        h1 (float): Inlet specific enthalpy (kJ/kg).
        Pstar (float): Trial pressure (bar).
        S (float): Inlet entropy (kJ/K).
        ids (sequence): Species indices in composition order.
        n (sequence): Starting amounts for the temperature search (mol).
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options. Defaults to the
            module settings.
        temperature_options (dict): Temperature search settings.

    Returns:
        tuple: Target minus outlet Mach number and the outlet amounts (mol).

    Raises:
        RuntimeError: The temperature search fails.
    '''
    Tstar, n, flag = hgs_secant(
        lambda Ti, ni: hastobeS_shifting(S, Ti, Pstar, ids, ni, hgs_data, opt_eq=opt_eq),
        n,
        temperature_options,
        ilevel=1,
    )
    # A failed temperature search raises an error the caller can catch.
    if flag != 1:
        raise RuntimeError(f"HGS.isentropic temperature search failed at <{Pstar:g} bar> (status {flag})")
    a, H2 = hgs_prop_ids(ids, n, [Tstar] * len(n), Pstar, ["a", "H"], hgs_data)
    v2 = np.sqrt(2 * 1000 * (h1 - H2 / m))
    M1 = v2 / a
    # print('Pstar=%e Tstar=%e n(3)=%e V1(goal)=%e M=%e \n'%(Pstar,Tstar,n(3),V1,M1))
    return V1 - M1, n


def hastobeS_frozen(S, Tstar, Pstar, ids, ni, hgs_data, opt_eq=None):
    '''Entropy residual at a trial temperature with a fixed composition.

    Args:
        S (float): Target entropy (kJ/K).
        Tstar (float): Trial temperature (K).
        Pstar (float): Absolute pressure (bar).
        ids (sequence): Species indices in composition order.
        ni (sequence): Amount of each species (mol).
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Optional and not used, so both composition models take the same call.

    Returns:
        tuple: Entropy minus the target (kJ/K) and the unchanged amounts (mol).
    '''
    Si = hgs_prop_ids(ids, ni, [Tstar] * len(ni), Pstar, ["S"], hgs_data)[0]
    return Si - S, ni


def hastobeM_frozen(V1, m, h1, Pstar, S, ids, n, hgs_data, opt_eq=None, temperature_options=ISENTROPIC_OPTIONS):
    '''Mach residual at a trial pressure with a fixed composition. Solves the isentropic
    temperature at the trial pressure and compares the outlet Mach number with the target.

    Args:
        V1 (float): Target Mach number.
        m (float): Mixture mass (kg).
        h1 (float): Inlet specific enthalpy (kJ/kg).
        Pstar (float): Trial pressure (bar).
        S (float): Inlet entropy (kJ/K).
        ids (sequence): Species indices in composition order.
        n (sequence): Starting amounts for the temperature search (mol).
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Optional and not used, so both composition models take the same call.
        temperature_options (dict): Temperature search settings.

    Returns:
        tuple: Target minus outlet Mach number and the unchanged amounts (mol).

    Raises:
        RuntimeError: The temperature search fails.
    '''
    Tstar, n, flag = hgs_secant(
        lambda Ti, ni: hastobeS_frozen(S, Ti, Pstar, ids, ni, hgs_data),
        n,
        temperature_options,
        ilevel=1,
    )
    # A failed temperature search raises an error the caller can catch.
    if flag != 1:
        raise RuntimeError(f"HGS.isentropic temperature search failed at <{Pstar:g} bar> (status {flag})")
    a, H2 = hgs_prop_ids(ids, n, [Tstar] * len(n), Pstar, ["a", "H"], hgs_data)
    v2 = np.sqrt(2 * 1000 * (h1 - H2 / m))
    M1 = v2 / a
    # print('Pstar=%e Tstar=%e n(3)=%e V1(goal)=%e M=%e \n'%(Pstar,Tstar,n(3),V1,M1))
    return V1 - M1, n


def hgs_isentropic_ids(
    ids, n0, T0, P0, type, V1, flow, solver, Tstar, opt_eq, opt_sci, opt_sec, hgs_data, options2=None,
    *, inlet=None
):
    '''Expand isentropically with species given as database indices.

    Args:
        ids (sequence): Species indices in composition order.
        n0 (sequence): Inlet amount of each species (mol).
        T0 (sequence): Inlet temperature of each species (K).
        P0 (float): Absolute inlet pressure (bar).
        type (str): Outlet constraint, 'P' for pressure or 'M' for Mach number.
        V1 (float): Outlet pressure (bar) for 'P', or outlet Mach number for 'M'.
        flow (str): Composition model, 'shifting' or 'frozen'.
        solver (str): Temperature solver, normally 'hgs_secant'.
        Tstar (float): Initial temperature estimate (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options.
        opt_sci (dict): Keyword arguments for the selected SciPy temperature solver.
        opt_sec (dict): Temperature search settings. epsy=None scales the entropy tolerance
            with the largest inlet amount.
        hgs_data (HGSData): Thermodynamic database.
        options2 (dict): Pressure search overrides for a prescribed Mach number.
        inlet (sequence): Inlet entropy (kJ/K), molar mass (g/mol) and enthalpy (kJ), to skip
            computing them again in a pressure sweep.

    Returns:
        tuple: Temperature (K), amounts (mol), outlet velocity (m/s), Mach number for 'P' or
            pressure (bar) for 'M', and status: 1 for convergence, -1 for a failed temperature
            search and -3 for a failed pressure search.
    '''
    # A misspelled composition model must not fall back to either one.
    if flow.lower() not in FLOWS:
        raiseError(f"Flow <{flow}> not understood: use shifting or frozen")

    # Compute initial entropy and enthalpy
    if inlet is None:
        inlet = hgs_prop_ids(ids, n0, T0, P0, ["S", "Mm", "H"], hgs_data)
    S, Mm1, H1 = inlet
    m1 = np.sum(n0) * Mm1 * 1e-3
    h1 = H1 / m1
    # The default entropy tolerance scales with the largest inlet amount (kJ/K).
    if opt_sec.get("epsy") is None:
        opt_sec = {**opt_sec,"epsy":10.**(np.ceil(np.log10(np.max(n0))) - 1) * 1.e-4}

    if type == "P":
        P1 = V1
        Tp, n, flag = _eqcond_ids(
            ids,
            n0,
            "S",
            S,
            P1,
            flow=flow,
            solver=solver,
            opt_sci=opt_sci,
            Tstar=Tstar,
            opt_sec=opt_sec,
            opt_eq=opt_eq,
            hgs_data=hgs_data,
        )
        if flag != 1:
            return [], [], [], [], flag
        Mm2, a2, H2 = hgs_prop_ids(
            ids, n, [Tp] * len(ids), P1, ["Mm", "a", "H"], hgs_data
        )  # Outlet properties
        m2 = np.sum(n) * Mm2 * 1e-3
        h2 = H2 / m2
        if not np.isfinite(h1 - h2) or h2 > h1:
            return [], [], [], [], -1
        v2 = np.sqrt(2 * 1000 * (h1 - h2))  # Enthalpy must be en J / kg !
        V2 = v2 / a2
    elif type == "M":
        M2 = V1
        # To avoid problems with imaginary numbers
        hastobeM = hastobeM_shifting
        if flow.lower() == "frozen":
            P0 *= 0.9
            hastobeM = hastobeM_frozen
        # Update settings to find pressure change
        opt_sec2 = opt_sec.copy()
        opt_sec2["xmin"] = 0.1
        opt_sec2["xmax"] = P0
        opt_sec2["maxiter"] = 50
        opt_sec2["epsx"] = 0.01
        opt_sec2["epsy"] = 0.001
        opt_sec2["fchange"] = 1
        opt_sec2.update(options2 or {})
        # Pressure search, imposing M
        P1, n, flag = hgs_secant(
            lambda Pi, ni: hastobeM(V1, m1, h1, Pi, S, ids, ni, hgs_data, opt_eq=opt_eq, temperature_options=opt_sec), n0, opt_sec2
        )
        # Flag error return
        if flag != 1:
            raiseWarning("HGSisentropic error in finding pressure")
            return [], [], [], [], flag - 2
        # T calculation
        Tp, n, flag = _eqcond_ids(
            ids,
            n,
            "S",
            S,
            P1,
            flow=flow,
            solver=solver,
            opt_sci=opt_sci,
            Tstar=Tstar,
            opt_sec=opt_sec,
            opt_eq=opt_eq,
            hgs_data=hgs_data,
        )
        if flag != 1:
            return [], [], [], [], flag
        a2 = hgs_prop_ids(ids, n, [Tp] * len(ids), P1, ["a"], hgs_data)[0]  # Outlet properties
        v2 = M2 * a2
        V2 = P1

    return Tp, n, v2, V2, flag


@cr("HGS.isentropic")
def hgs_isentropic(
    species,
    n0,
    T0,
    P0,
    flow,
    typeexit,
    V1,
    options1=None,
    options2=None,
    *,
    solver="hgs_secant",
    Tstar=3000,
    opt_eq=opt_eq,
    opt_sci={},
    opt_sec=ISENTROPIC_OPTIONS,
    hgs_data=_DEFAULT_DATA,
):
    '''Expand a mixture isentropically to a specified pressure or Mach number.

    Args:
        species (list[str]): Species names in composition order.
        n0 (sequence): Initial amount of each species (mol). Include possible products at zero
            mol.
        T0 (float or sequence): Inlet temperature (K), shared or per species.
        P0 (float): Absolute inlet pressure (bar).
        flow (str): Composition model, 'shifting' for local equilibrium or 'frozen' for fixed
            composition.
        typeexit (str): Outlet constraint, 'P' for pressure or 'M' for Mach number.
        V1 (float): Outlet pressure (bar) for 'P', or outlet Mach number for 'M'.
        options1 (dict): Temperature search settings. Defaults: xmin=300, xmax=5000,
            maxiter=50, epsx=1, fchange=25, maxrange=1500 and dTp=100. The default epsy
            is 1.e-4 times the power of ten below the largest inlet amount (kJ/K).
        options2 (dict): Pressure search settings for a prescribed Mach number.
        solver (str): Temperature solver, normally 'hgs_secant'.
        Tstar (float): Initial temperature estimate (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options.
        opt_sci (dict): Keyword arguments for the selected SciPy temperature solver.
        opt_sec (dict): HGS secant solver settings, including the bracket and tolerances.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Temperature (K), species, amounts (mol), complementary outlet quantity
            (Mach for P, pressure in bar for M), solver status and outlet velocity (m/s).
            Solver status: 1 for convergence, -1 for a failed temperature search and -3 for a
            failed outer pressure search. An unbracketed root raises RuntimeError.
    '''
    typ = typeexit.upper()
    if typ not in ["P", "M"]:
        raiseError(f"Wrong type = {typ}")
    if type(T0) in (float, int, np.float64, np.float32):
        T0 = [T0] * len(species)
    if len(T0) == 1:
        T0 = [T0[0]] * len(species)

    ids = hgs_data.id(species)
    # Rebuild mixtures
    if np.max(ids) >= len(hgs_data):
        species, n0, T0 = _rebuild_state(species, n0, T0, hgs_data)
        ids = hgs_data.id(species)

    opt_sec = {**opt_sec, **(options1 or {})}
    Tp, n, v2, V2, flag = hgs_isentropic_ids(
        ids, n0, T0, P0, typ, V1, flow, solver, Tstar, opt_eq, opt_sci, opt_sec, hgs_data, options2
    )

    return Tp, species, n, V2, flag, v2
