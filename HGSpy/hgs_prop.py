"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS Prop main functions

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import numpy as np

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.hgs_mixture import _rebuild_state
from HGSpy.cr import cr
from HGSpy.utils import raiseError
from HGSpy.definitions import R


# Recognized property keys, compared in lower case.
PROPERTIES = ["mm","cp","cv","h","s","g","rg","gamma","a","coef"]


## ---------- Properties ---------- #
def rg(mm):
    """
    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

    Rg = prop_rg(mm)

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

    prop_rg calculates the specific R from a mixture

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Inputs:
    -----------------------------------------------------------------------------
    mm --> [g/mol] Molar mass

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Outputs:
    -----------------------------------------------------------------------------
    Rg --> [kJ/(kg*K)] Specific R

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    * Python HGS 1.0 from Matlab HGS 2.0
    * By Caleb Fuster, Manel Soria and Arnau Miró
    * ESEIAAT UPC
    """
    return R / mm * 1000.0


def gamma(cp, cv):
    """
    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

    gamma = prop_gamma(cp, cv)

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

    prop_gamma calculates adiabatic expansion coefficient from cp and cv

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Inputs:
    -----------------------------------------------------------------------------
    cp --> [kJ/K] Constant pressure coefficient
    cv --> [kJ/K] Constant volume coefficient

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Outputs:
    -----------------------------------------------------------------------------
    gamma --> adiabatic expansion coefficient

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    * Python HGS 1.0 from Matlab HGS 2.0
    * By Caleb Fuster, Manel Soria and Arnau Miró
    * ESEIAAT UPC
    """
    return cp / cv


def sound(gamma, rg, T):
    """
    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

    a = prop_a(gamma, rg, T)

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

    prop_gamma calculates the sound velocity

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Inputs:
    -----------------------------------------------------------------------------
    gamma --> adiabatic expansion coefficient
    Rg --> [kJ/(kg*K)] Specific R
    T --> [K] Temperature

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Outputs:
    -----------------------------------------------------------------------------
    a --> [m/s] Sound speed

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    * Python HGS 1.0 from Matlab HGS 2.0
    * By Caleb Fuster, Manel Soria and Arnau Miró
    * ESEIAAT UPC
    """
    return np.sqrt(gamma * T * rg * 1.0e3)


def partial(n, P, ids, hgs_data):
    """
    Compute partial pressure of gas mixtures
    """
    # Check that  the mixture only contains gases
    st = [hgs_data["state"][i] == "G" for i in ids]
    if not np.all(st):
        raiseError("Ups,.. Right now entropy can be calculated only for gas mixtures")
    # Compute partial pressure
    nt = np.sum(n)
    return [P * nn / nt for nn in n]


## ---------- Function   ---------- #
def hgs_prop_ids(ids, n, T, P, args, hgs_data):
    """
    Main function for hgs_prop working with ids instead of species
    """
    keys = [key.lower() for key in args] or ["mm","cp","cv","h","s","g","rg","gamma","a"]
    # Every key must be known so that the outputs follow the request order.
    for key,name in zip(keys,args):
        if key not in PROPERTIES:
            raiseError(f"Property <{name}> not understood")
    requested = set(keys)
    values = {}

    if requested & {"mm","rg","a"}:
        masses = [hgs_data["mm"][i] for i in ids]
        values["mm"] = np.dot(n,masses) / np.sum(n)
    if requested & {"rg","a"}:
        values["rg"] = rg(values["mm"])
    if requested & {"cp","gamma","a"}:
        values["cp"] = np.dot(n,[hgs_data.cp(i,Ti) for i,Ti in zip(ids,T)])
    if requested & {"cv","gamma","a"}:
        values["cv"] = np.dot(n,[hgs_data.cv(i,Ti) for i,Ti in zip(ids,T)])
    if requested & {"gamma","a"}:
        values["gamma"] = gamma(values["cp"],values["cv"])
    if "a" in requested:
        Tm = np.dot(T,n) / np.sum(n)
        values["a"] = sound(values["gamma"],values["rg"],Tm)

    if "h" in requested:
        values["h"] = np.dot(n,[hgs_data.h(i,Ti) for i,Ti in zip(ids,T)])
    if requested & {"s","g"}:
        pressures = partial(n,P,ids,hgs_data)
    if "s" in requested:
        values["s"] = np.dot(n,[hgs_data.s(i,Ti,p) for i,Ti,p in zip(ids,T,pressures)])
    if "g" in requested:
        values["g"] = np.dot(n,[hgs_data.g(i,Ti,p) for i,Ti,p in zip(ids,T,pressures)])
    if "coef" in requested:
        values["coef"] = [hgs_data.coefs(i,Ti) for i,Ti in zip(ids,T)]

    return [values[key] for key in keys]


@cr("HGS.single")
def hgs_single(species, prop, T, P, *, hgs_data=_DEFAULT_DATA):
    '''Evaluate one thermodynamic property on a one-mole basis.

    Args:
        species (str): Species name.
        prop (str): Property key: mm, cp, cv, h, s, g, rg, gamma, a or coef (case-insensitive).
        T (float): Temperature (K).
        P (float): Absolute pressure (bar).
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        float or list: Molar mass (g/mol), Cp, Cv or S (kJ/(mol K)), H or G (kJ/mol), Rg
            (kJ/(kg K)), gamma or sound speed (m/s), according to prop. coef gives a list with
            the NASA polynomial coefficients of each component for the interval containing T.
    '''
    # The key must be a known property.
    if not prop.lower() in PROPERTIES:
        raiseError(f"Property <{prop}> not understood")
    if type(T) in (float, int, np.float64, np.float32):
        T = [T]

    species = [species] if isinstance(species, str) else species
    ids = hgs_data.id(species)
    n = [1]
    # Rebuild mixtures
    if np.max(ids) >= len(hgs_data):
        species, n, T = _rebuild_state(species, [1], T, hgs_data)
        ids = hgs_data.id(species)

    return hgs_prop_ids(ids, n, T, P, [prop], hgs_data)[0]


@cr("HGS.prop")
def hgs_prop(species, n, T, P, *args, hgs_data=_DEFAULT_DATA):
    '''Evaluate thermodynamic properties for the specified amounts.

    Entropy and Gibbs energy use gas partial pressures. An unknown property key raises an
    error.

    Args:
        species (list[str]): Species names in composition order.
        n (sequence): Amount of each species (mol).
        T (float or sequence): Temperature (K), shared or per species.
        P (float): Absolute pressure (bar).
        args (str): Property keys in return order (case-insensitive). coef gives a list with
            the NASA polynomial coefficients of each species for the interval containing its
            temperature. With no keys, return Mm (g/mol), Cp and Cv (kJ/K), H (kJ), S (kJ/K),
            G (kJ), Rg (kJ/(kg K)), gamma (dimensionless) and a (m/s) in this order.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        float or list: A scalar for one requested property, otherwise a list in request order.
    '''
    if type(species) is str:
        species = [species]
    if type(n) in (float, int, np.float64, np.float32):
        n = [n]
    if type(T) in (float, int, np.float64, np.float32):
        T = [T] * len(species)
    if len(T) == 1:
        T = [T[0]] * len(species)

    # Each species needs one amount.
    if len(n) != len(species):
        raiseError(
            "Ups..., Species (%d) and mols (%d) lengths are not the same!" % (len(species), len(n))
        )

    ids = hgs_data.id(species)
    # Rebuild mixtures
    if np.max(ids) >= len(hgs_data):
        species, n, T = _rebuild_state(species, n, T, hgs_data)
        ids = hgs_data.id(species)

    # Return properties
    values = hgs_prop_ids(ids, n, T, P, args, hgs_data)
    if len(args) == 1 and values:
        return values[0]
    return values
