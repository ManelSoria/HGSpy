"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS Adiabatic flame temperature algorithm

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import numpy as np

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.hgs_mixture import _rebuild_state
from HGSpy.cr import cr
from HGSpy.utils import raiseError, raiseWarning
from HGSpy.definitions import g0
from HGSpy.hgs_prop import hgs_prop_ids
from HGSpy.hgs_eq import options as opt_eq
from HGSpy.hgs_solver import hgs_solver, options as opt_sec
from HGSpy.hgs_isentropic import hgs_isentropic_ids


@cr("HGS.nozzle")
def hgs_nozzle(
    species,
    n0,
    T0,
    P0,
    P,
    Pa,
    flow="shifting",
    *,
    solver="hgs_secant",
    Tstar=3000,
    opt_eq=opt_eq,
    opt_sci={},
    opt_sec=opt_sec,
    hgs_data=_DEFAULT_DATA,
):
    '''Evaluate an isentropic nozzle expansion at each requested outlet pressure.

    Args:
        species (list[str]): Species names in composition order.
        n0 (sequence): Inlet molar flow rate of each species (mol/s).
        T0 (float or sequence): Inlet temperature (K), shared or per species.
        P0 (float): Absolute inlet pressure (bar).
        P (sequence of float): Absolute outlet pressures (bar). Supply floating point values for
            floating point output arrays.
        Pa (float): Absolute ambient pressure (bar).
        flow (str): Composition model, 'shifting' for local equilibrium or 'frozen' for fixed
            composition.
        solver (str): Temperature solver, normally 'hgs_secant'.
        Tstar (float): Initial temperature estimate (K) for a SciPy solver.
        opt_eq (dict): Equilibrium minimiser settings: method, tol and options.
        opt_sci (dict): Keyword arguments for the selected SciPy temperature solver.
        opt_sec (dict): HGS secant solver settings, including the bracket and tolerances.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        tuple: Species, molar flow rates (mol/s, species by pressure), temperature (K), velocity
            (m/s), Mach number, area (m²), thrust (N) and velocity divided by standard gravity
            (s), in that order.
    '''
    if type(T0) in (float, int, np.float64, np.float32):
        T0 = [T0] * len(species)
    if len(T0) == 1:
        T0 = [T0[0]] * len(species)

    ids = hgs_data.id(species)
    # Rebuild mixtures
    if np.max(ids) >= len(hgs_data):
        species, n0, T0 = _rebuild_state(species, n0, T0, hgs_data)
        ids = hgs_data.id(species)

    # Total mass
    mm = hgs_prop_ids(ids, n0, T0, P0, ["Mm"], hgs_data)[0]  # g/mol
    m = np.sum(n0) * mm * 1e-3  # kg/s

    # Preallocate
    P = np.array(P)
    T = np.zeros_like(P)
    n = np.zeros((len(species), len(P)))
    M = np.zeros_like(P)
    v = np.zeros_like(P)
    A = np.zeros_like(P)
    F = np.zeros_like(P)
    Isp = np.zeros_like(P)

    # Run loop
    for ii in range(len(P)):
        print("P = %f,  %i /%i" % (P[ii], ii + 1, len(P)))
        T[ii], n[:, ii], _, M[ii], flag = hgs_isentropic_ids(
            ids, n0, T0, P0, "P", P[ii], flow, solver, Tstar, opt_eq, opt_sci, opt_sec, hgs_data
        )
        if not flag == 1:
            raiseWarning("HGSnozzle failed to converge/1 flag=%d", flag)
        Rg, a, Mm = hgs_prop_ids(
            ids, n[:, ii], [T[ii]] * len(ids), P[ii], ["Rg", "a", "Mm"], hgs_data
        )  # kJ/(kg*K), m/s, g/mol
        rho = P[ii] * 1e5 / (Rg * 1000 * T[ii])  # kg/m^3 Convert bar to Pa g 2 kG
        v[ii] = M[ii] * a  # m/s
        A[ii] = m / (v[ii] * rho)  # m^2
        F[ii] = m * v[ii] + A[ii] * (P[ii] - Pa) * 1e5  # Convert bar to Pa
        Isp[ii] = v[ii] / g0

    return species, n, T, v, M, A, F, Isp
