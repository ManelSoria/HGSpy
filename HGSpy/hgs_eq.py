#!/usr/bin/env python
#
# HGSpy hgs_eq.
#
# Chemical equilibrium by Gibbs energy minimisation.
#
# By Caleb Fuster, Manel Soria and Arnau Miró, ESEIAAT UPC.
#
# Last rev: 10/12/2026

from functools import lru_cache

import numpy as np
from scipy.optimize import minimize, Bounds, least_squares
from scipy.special import logsumexp

from HGSpy.cr import cr
from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.hgs_mixture import _rebuild_state
from HGSpy.utils import raiseError
from HGSpy.definitions import R


options = {
    "method": "SLSQP",
    "tol": 1e-10,
    "options": {"disp": False, "maxiter": 300},
}


# Parameters minimization
@lru_cache(maxsize=1)
def _element_matrix(composition):
    '''Build the element balance matrix of an ordered composition. The last result is cached.

    Args:
        composition (tuple): For each species, a tuple of (element, count) pairs.

    Returns:
        np.ndarray: Read-only atom counts, one row per element in sorted order and one column
            per species.
    '''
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


def _refine_gas_equilibrium(A,b,estimate,g0,pressure,tol):
    '''Refine the ideal gas stationarity and element balances in logarithmic variables.

    Args:
        A (np.ndarray): Element balance matrix, elements by species.
        b (np.ndarray): Amount of each element.
        estimate (np.ndarray): Amounts from the Gibbs minimiser.
        g0 (np.ndarray): Standard Gibbs energy of each species divided by the energy scale.
        pressure (float): Absolute pressure (bar).
        tol (float): Largest accepted residual of the refined equations.

    Returns:
        np.ndarray: Refined amounts, zero for species that carry an absent element.

    Raises:
        RuntimeError: The refined element balances miss the tolerance.
    '''
    # An element with zero inventory excludes every species carrying that element.
    present = b > 0.
    allowed = ~np.any(A[~present] > 0.,axis=0)
    atoms = A[present][:,allowed]
    inventory = b[present]
    log_atoms = np.full(atoms.shape,-np.inf)
    np.log(atoms,out=log_atoms,where=atoms > 0.)
    offset = g0[allowed] + np.log(pressure)

    # Fit element potentials to the abundant species from the Gibbs minimizer.
    x = estimate[allowed]
    total = np.sum(x)
    active = x > total * 1.e-10
    weights = np.sqrt(x[active]/total)
    potentials = np.linalg.lstsq(weights[:,None]*atoms[:,active].T,
                                 weights*(offset[active] + np.log(x[active]/total)),rcond=None)[0]

    def residual(z):
        log_y = atoms.T @ z[:-1] - offset
        return np.r_[logsumexp(log_y),z[-1] + logsumexp(log_atoms + log_y,axis=1) - np.log(inventory)]

    def jacobian(z):
        log_y = atoms.T @ z[:-1] - offset
        weights = log_atoms + log_y
        jac = np.ones((len(z),len(z)))
        jac[0,:-1] = atoms @ np.exp(log_y - logsumexp(log_y))
        jac[0,-1] = 0.
        jac[1:,:-1] = np.exp(weights - logsumexp(weights,axis=1)[:,None]) @ atoms.T
        return jac

    result = least_squares(residual,np.r_[potentials,np.log(total)],jac=jacobian,
                           ftol=None,xtol=1.e-14,gtol=1.e-14)
    if np.max(np.abs(result.fun)) > max(tol,1.e-12):
        raise RuntimeError("HGSpy.eq could not satisfy the elemental balances at equilibrium")
    amounts = np.zeros_like(estimate)
    amounts[allowed] = np.exp(result.x[-1] + atoms.T @ result.x[:-1] - offset)
    return amounts


def hgs_eq_ids(ids, n0, T, P, options, hgs_data):
    '''Minimise Gibbs energy with species given as database indices.

    Args:
        ids (sequence): Species indices in composition order.
        n0 (sequence): Initial amount of each species (mol).
        T (sequence): Temperature of each species (K).
        P (float): Absolute pressure (bar).
        options (dict): Minimiser settings: method, tol and options.
        hgs_data (HGSData): Thermodynamic database.

    Returns:
        tuple: Equilibrium amounts (mol) and minimum total Gibbs energy (kJ).

    Raises:
        ValueError: The total initial amount is not positive and finite.
        RuntimeError: The minimiser fails or the refined balances miss the tolerance.
    '''
    # Entropy uses ideal gas partial pressures for every species.
    if any(hgs_data["state"][i] != "G" for i in ids):
        raiseError("Ups,.. Right now entropy can be calculated only for gas mixtures")

    T  = np.asarray(T)
    H  = np.array([hgs_data.h(i,Ti) for i,Ti in zip(ids,T)])
    S0 = np.array([hgs_data.s(i,Ti,1.) for i,Ti in zip(ids,T)])

    # Scale both extensive quantities so solver tolerances are independent of batch size.
    amount = np.sum(n0)
    if amount <= 0. or not np.isfinite(amount):
        raise ValueError("Equilibrium requires a positive finite total amount")
    initial = np.asarray(n0) / amount
    energy = R * np.max(T)

    def minG(n):
        partial = P * n / np.sum(n)
        # Zero partial pressure skips the pressure correction in HGS.
        logp = np.log(partial,out=np.zeros_like(partial),where=partial != 0.)
        return np.dot(n,H - T * (S0 - R * logp)) / energy

    def gradient(n):
        total = np.sum(n)
        partial = P * n / total
        # The derivative at a vanishing amount is approached from the gas phase.
        if P == 0.:
            return (H - T*S0) / energy
        logp = np.log(np.maximum(partial,np.finfo(float).eps))
        return (H - T*S0 + R*(T*(logp + 1.) - np.dot(n,T)/total)) / energy

    # Function minimization parameter
    bounds, linear = parameters_min(ids, initial, hgs_data)
    res = minimize(
        minG,
        initial,
        method=options["method"],
        tol=options["tol"],
        jac=gradient,
        constraints=linear,
        options=options["options"],
        bounds=bounds,
    )

    A = linear["jac"](initial)
    refine = options["method"].upper() == "SLSQP" and np.all(T == T[0]) and np.all(A >= 0.) and P > 0.
    # A stalled SLSQP line search can still seed the independent gas equilibrium equations.
    stalled = not res.success and refine and res.status == 8
    if (not res.success and not stalled) or not np.isfinite(res.fun) or not np.all(np.isfinite(res.x)):
        raise RuntimeError(f"HGSpy.eq failed at {P:g} bar: {res.message}")

    if refine:
        solution = _refine_gas_equilibrium(A,A @ initial,res.x,(H - T*S0)/energy,P,options["tol"])
        return amount * solution, amount * energy * minG(solution)
    return amount * res.x, amount * energy * res.fun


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
            SLSQP. Isothermal neutral gas solves refine the element potentials and verify
            the balances. The default SLSQP tolerance is 1.e-10 on the objective scaled by the initial
            amount and R times the maximum species temperature. Failed solves raise RuntimeError.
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
