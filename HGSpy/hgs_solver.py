#!/usr/bin/env python
#
# HGSpy hgs_solver.
#
# Temperature at a given enthalpy or entropy.
#
# By Caleb Fuster, Manel Soria and Arnau Miró, ESEIAAT UPC.
#
# Last rev: 10/12/2026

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
    "epsx": 0.1,
    "epsy": 1.,
    "fchange": 5,
    "info": 0,
    "dTp": 100,
}


# Relative tolerance for extensive H and S residuals.
THERMO_RTOL = 1.e-8

# Composition models, compared in lower case.
FLOWS = ["shifting","frozen"]

def _thermal_options(settings,target,n0):
    '''Merge temperature solver settings with the defaults.

    Args:
        settings (dict): Solver overrides.
        target (float): Target enthalpy (kJ) or entropy (kJ/K).
        n0 (sequence): Initial amount of each species (mol).

    Returns:
        dict: Settings. epsy=None becomes THERMO_RTOL times the larger of the absolute target
            and the initial mole count.
    '''
    settings = {**options,**settings}
    if settings["epsy"] is None:
        # A per-mole floor keeps zero targets usable and scales with the batch.
        settings["epsy"] = THERMO_RTOL * max(abs(target),np.sum(n0))
    return settings


def hastobezeroH_shifting(T, P, ni, ids, V0, hgs_data, opt_eq=opt_eq):
    '''Enthalpy residual at a trial temperature with the composition in equilibrium.

    Args:
        T (float): Trial temperature (K).
        P (float): Absolute pressure (bar).
        ni (sequence): Amount of each species (mol). They set the element inventory.
        ids (sequence): Species indices in composition order.
        V0 (float): Target enthalpy (kJ).
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options. Defaults to the
            module settings.

    Returns:
        tuple: Enthalpy minus the target (kJ) and the equilibrium amounts (mol).
    '''
    ni, _ = hgs_eq_ids(ids, ni, [T] * len(ids), P, opt_eq, hgs_data)
    return hgs_prop_ids(ids, ni, [T] * len(ids), P, ["H"], hgs_data)[0] - V0, ni


def hastobezeroH_frozen(T, P, ni, ids, V0, hgs_data, opt_eq=None):
    '''Enthalpy residual at a trial temperature with a fixed composition.

    Args:
        T (float): Trial temperature (K).
        P (float): Absolute pressure (bar).
        ni (sequence): Amount of each species (mol).
        ids (sequence): Species indices in composition order.
        V0 (float): Target enthalpy (kJ).
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Optional and not used, so both composition models take the same call.

    Returns:
        tuple: Enthalpy minus the target (kJ) and the unchanged amounts (mol).
    '''
    return hgs_prop_ids(ids, ni, [T] * len(ids), P, ["H"], hgs_data)[0] - V0, ni


def hastobezeroS_shifting(T, P, ni, ids, V0, hgs_data, opt_eq=opt_eq):
    '''Entropy residual at a trial temperature with the composition in equilibrium.

    Args:
        T (float): Trial temperature (K).
        P (float): Absolute pressure (bar).
        ni (sequence): Amount of each species (mol). They set the element inventory.
        ids (sequence): Species indices in composition order.
        V0 (float): Target entropy (kJ/K).
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options. Defaults to the
            module settings.

    Returns:
        tuple: Entropy minus the target (kJ/K) and the equilibrium amounts (mol).
    '''
    ni, _ = hgs_eq_ids(ids, ni, [T] * len(ids), P, opt_eq, hgs_data)
    return hgs_prop_ids(ids, ni, [T] * len(ids), P, ["S"], hgs_data)[0] - V0, ni


def hastobezeroS_frozen(T, P, ni, ids, V0, hgs_data, opt_eq=None):
    '''Entropy residual at a trial temperature with a fixed composition.

    Args:
        T (float): Trial temperature (K).
        P (float): Absolute pressure (bar).
        ni (sequence): Amount of each species (mol).
        ids (sequence): Species indices in composition order.
        V0 (float): Target entropy (kJ/K).
        hgs_data (HGSData): Thermodynamic database.
        opt_eq (dict): Optional and not used, so both composition models take the same call.

    Returns:
        tuple: Entropy minus the target (kJ/K) and the unchanged amounts (mol).
    '''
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
            convergence, -1 for a failed search. An unbracketed root raises RuntimeError.
    '''
    if typ not in ["H", "S"]:
        raiseError(f"Wrong type = {typ}")
    # A misspelled composition model must not fall back to either one.
    if flow.lower() not in FLOWS:
        raiseError(f"Flow <{flow}> not understood: use shifting or frozen")

    if flow.lower() == "shifting":
        hastobezero = hastobezeroH_shifting if typ == "H" else hastobezeroS_shifting
    else:
        hastobezero = hastobezeroH_frozen if typ == "H" else hastobezeroS_frozen

    opt_sec = _thermal_options(opt_sec,V0,n0)
    # Evaluate each trial against the original elemental inventory.
    if solver == "hgs_secant":
        Tp, n, flag = hgs_secant(
            lambda Ti, ni: hastobezero(Ti, P, n0, ids, V0, hgs_data, opt_eq=opt_eq), n0, opt_sec
        )
    else:
        # Use a solver from the scipy.optimize package
        def residual(value):
            return hastobezero(float(np.asarray(value).item()),P,n0,ids,V0,hgs_data,opt_eq=opt_eq)[0]

        settings = dict(opt_sci)
        if solver == "fsolve":
            settings["full_output"] = True
            settings.setdefault("xtol",opt_sec["epsx"] / max(abs(Tstar),1.))
            root,_,status,_ = scipy.optimize.fsolve(residual,Tstar,**settings)
            success = status == 1
        elif solver == "newton":
            settings.update(full_output=True,disp=False)
            settings.setdefault("tol",opt_sec["epsx"])
            root,result = scipy.optimize.newton(residual,Tstar,**settings)
            success = result.converged
        else:
            result = getattr(scipy.optimize,solver)(residual,Tstar,**settings)
            root = getattr(result,"x",result)
            success = getattr(result,"success",True)
        Tp = float(np.asarray(root).item())
        if not success or not np.isfinite(Tp):
            return [], [], -1
        error,n = hastobezero(Tp,P,n0,ids,V0,hgs_data,opt_eq=opt_eq)
        if not np.isfinite(error) or abs(error) > opt_sec["epsy"]:
            return [], [], -1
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
        options (dict): Temperature solver overrides. By default epsx is 0.1 K and
            epsy is 1, an absolute tolerance in kJ for H or kJ/K for S. epsy=None
            selects 1.e-8 times the larger of the absolute H or S target and the
            initial mole count in numerical units.
        solver (str): Temperature solver. The default is hgs_secant.
        Tstar (float): Initial temperature (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings for shifting flow.
        opt_sci (dict): Additional SciPy temperature solver options.
        hgs_data (HGSData): Species database.

    Returns:
        tuple: Temperature (K), species, amounts (mol) and status. Status 1 means
            convergence and -1 a failed search. An unbracketed root raises RuntimeError.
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

    settings = {**_secant_defaults, **(options or {})}
    Tp, n, flag = _eqcond_ids(ids, n0, typ, V0, P, flow or "shifting", solver,
                              Tstar, opt_eq, opt_sci or {}, settings, hgs_data)
    return Tp, species, n, flag
