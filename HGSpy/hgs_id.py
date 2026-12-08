"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

Find the ID of species in the HGS database

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import numpy as np

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.cr import cr, cr_stop
from HGSpy.utils import raiseError


def find_hgs_id(name, hgs_data, combination, ns, raise_error):
    """
    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

     ids = find_hgs_id(name, hgs_data, combination, ns)

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*

     ismember returns which index a string is found in a list of the database

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Inputs:
    -----------------------------------------------------------------------------
     name --> String to find
     hgs_data --> Database
     combination --> Boolean to determinate if exist mixtures
     ns --> Length of the database

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
    Outputs:
    -----------------------------------------------------------------------------
     ids --> Index where the string was found

    *+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*+*
     * Python HGS 1.0 from Matlab HGS 2.0
     * By Caleb Fuster, Manel Soria and Arnau Miró
     * ESEIAAT UPC
    """
    search = np.array([name == s for s in hgs_data["name"]])
    search1 = np.array([name == s for s in hgs_data["comb"]] if combination else [0])

    if np.any(search) == 0 and np.any(search1) == 0:
        if raise_error:
            cr_stop("HGS.id", 0)
            raiseError(f"hgs_id: {name} not found in the data base")
        else:
            return None

    ns = len(hgs_data["mm"])
    return np.where(search)[0][0] if np.any(search) else ns + np.where(search1)[0][0]


def hgs_elements(name, *, hgs_data=_DEFAULT_DATA):
    '''Read the elemental composition of one species.

    Args:
        name (str or int): Species name or zero-based species index.
        hgs_data (HGSData): Thermodynamic database.

    Returns:
        tuple: Two lists in database order, giving element symbols and the
            corresponding atom counts per molecule.
    '''
    if isinstance(name, str):
        index = hgs_id(str(name), hgs_data=hgs_data)
    elif isinstance(name, (int, np.integer)) and not isinstance(name, bool):
        index = name
    else:
        raise TypeError("Expected one species name or integer index")
    if not 0 <= index < len(hgs_data["ena"]):
        raise IndexError("Expected an index for an individual species")
    return list(hgs_data["ena"][index]), list(hgs_data["nat"][index])


@cr("HGS.id")
def hgs_id(species, *, raise_error=True, hgs_data=_DEFAULT_DATA):
    '''Look up species and mixture indices.

    Args:
        species (str or list[str]): Name or names to look up.
        raise_error (bool): Raise an error for an unknown name. False gives None for that entry.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.

    Returns:
        int or list: Zero-based index for a name, or indices for a list of names.
    '''
    combination = not len(hgs_data["comb"]) == 0

    if type(species) is list and all(type(s) is str for s in species):
        return [find_hgs_id(s, hgs_data, combination, len(hgs_data), raise_error) for s in species]

    if type(species) is str:
        return find_hgs_id(species, hgs_data, combination, len(hgs_data), raise_error)

    cr_stop("HGS.id", 0)
    raiseError("uhh ? hgs_id wrong data type")
