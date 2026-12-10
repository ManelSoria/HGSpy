"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS main class

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import numpy as np, pickle as pkl

from . import HGSDATA
from .utils import raiseError
from .definitions import R


def cp(a, T:float) -> float:
    '''Calculate molar heat capacity at constant pressure.

    Args:
        a (sequence): NASA polynomial coefficients for the applicable temperature interval.
        T (float): Temperature (K).

    Returns:
        float: Molar heat capacity at constant pressure (kJ/(mol K)).
    '''
    return R * (a[0] + T * (a[1] + T * (a[2] + T * (a[3] + T * a[4]))))


def cv(Cp:float) -> float:
    '''Calculate molar heat capacity at constant volume from its constant-pressure value.

    Args:
        Cp (float): Molar heat capacity at constant pressure (kJ/(mol K)).

    Returns:
        float: Molar heat capacity at constant volume (kJ/(mol K)).
    '''
    return Cp - R


def h(a, T:float) -> float:
    '''Calculate molar enthalpy from NASA polynomial coefficients.

    Args:
        a (sequence): NASA polynomial coefficients for the applicable temperature interval.
        T (float): Temperature (K).

    Returns:
        float: Molar enthalpy (kJ/mol).
    '''
    return R * (a[5] + T * (a[0] + T * (a[1] / 2 + T * (a[2] / 3 + T * (a[3] / 4 + T * a[4] / 5)))))


def s(a, T:float, P:float, state:str, *, Pref:float=1.0) -> float:
    '''Calculate molar entropy including the gas pressure correction.

    Args:
        a (sequence): NASA polynomial coefficients for the applicable temperature interval.
        T (float): Temperature (K).
        P (float): Absolute pressure (bar). Zero skips the pressure correction.
        state (str): Database phase code. 'G' selects the ideal gas pressure correction.
        Pref (float): Reference pressure (bar). Defaults to 1 bar.

    Returns:
        float: Molar entropy (kJ/(mol K)).
    '''
    S = R * (a[6] + a[0] * np.log(T) + T * (a[1] + T * (a[2] / 2 + T * (a[3] / 3 + T * a[4] / 4))))
    if state == 'G' and P != 0:
        S -= R * np.log(P / Pref)
    return S


def g(S:float, H:float, T:float) -> float:
    '''Calculate molar Gibbs energy from entropy, enthalpy and temperature.

    Args:
        S (float): Molar entropy (kJ/(mol K)).
        H (float): Molar enthalpy (kJ/mol).
        T (float): Temperature (K).

    Returns:
        float: Molar Gibbs energy (kJ/mol).
    '''
    return H - T * S


class HGSData:
    r'''Species properties, polynomial coefficients and named mixtures.

    Args:
        data (dict): Database fields indexed by name.
    '''

    def __init__(self, data=None):
        # A new dictionary for each instance keeps databases independent.
        self._data  = {} if data is None else data
        self._index = None  # Species name to index, built on the first lookup.

    def __len__(self):
        return len(self._data["name"])

    def __str__(self):
        return self._data.__str__()

    # Set and get functions
    def __getitem__(self, key):
        """
        Recover the value of a variable given its key
        """
        return self._data[key]

    def __setitem__(self, key, value):
        """
        Set the value of a variable given its key
        """
        self._data[key] = value
        self._index     = None

    # -- IDs --
    def _name_index(self, name):
        '''Find the index of a species name with a lookup table instead of a scan.

        The table is built on the first lookup and again after __setitem__ or append_dict.
        Renaming an entry in place after a lookup is not seen.

        Args:
            name (str): Species name.

        Returns:
            int or None: Zero-based index of the first species with that name, or None.
        '''
        if self._index is None:
            self._index = {}
            # A repeated name keeps its first index.
            for index, species in enumerate(self._data["name"]):
                self._index.setdefault(species, index)
        return self._index.get(name)

    def id(self, species, raise_error=True):
        '''Look up species and mixture indices.

        Args:
            species (str or list[str]): Name or names to look up.
            raise_error (bool): Raise an error for an unknown name. False gives None for that
                entry.

        Returns:
            int or list: Zero-based index for a name, or indices for a list of names.
        '''
        from .hgs_id import hgs_id
        return hgs_id(species, raise_error=raise_error, hgs_data=self)

    # -- Add, remove and rebuild --
    def add(self, name, species, percent):
        '''Register a mixture in the supplied database.

        Args:
            name (str): New mixture name.
            species (list[str]): Species names in composition order.
            percent (sequence): Mole percentages of the components, in species order.

        '''
        from .hgs_mixture import hgs_add_mixture
        return hgs_add_mixture(name, species, percent, hgs_data=self)

    def subt(self, name):
        '''Remove a named mixture from the supplied database.

        Args:
            name (str): Existing mixture name.

        '''
        from .hgs_mixture import hgs_subt_mixture
        return hgs_subt_mixture(name, hgs_data=self)

    def rebuild(self, species, n):
        '''Expand named mixtures and sum the amounts of repeated species.

        Args:
            species (list[str]): Species names in composition order.
            n (sequence): Amount of each species (mol).

        Returns:
            tuple: Expanded species and corresponding amounts (mol).
        '''
        from .hgs_mixture import hgs_rebuild
        return hgs_rebuild(species, n, hgs_data=self)

    def print_info(self, name):
        '''Print the elemental composition and molar mass of a species or the percentages of a mixture.

        Args:
            name (str): Database name.
        '''
        from .hgs_print import hgs_print_info
        hgs_print_info(name, hgs_data=self)

    # -- Properties --
    def coefs(self, ids, T, all=False):
        '''Select the NASA polynomial coefficients for one species.

        Args:
            ids (int): Zero-based species index.
            T (float): Temperature (K).
            all (bool): Return both temperature ranges.

        Returns:
            sequence or tuple: Selected coefficients, or both low and high sets.
        '''
        if all:
            return self._data["lv"][ids], self._data["hv"][ids]

        lims = self._data["lim"][ids]
        if T < lims[0] or T > lims[2]:
            raiseError(
                f"hgs_single: Ups... Temperature {T} is not between the limits ({lims[0]:.2f}K-{lims[2]:.2f}K) for {self._data['name'][ids]}"
            )

        return self._data["lv"][ids] if T <= lims[1] else self._data["hv"][ids]

    def cp(self, ids, T):
        '''Calculate molar constant-pressure heat capacity for one species.

        Args:
            ids (int): Zero-based species index.
            T (float): Temperature (K).

        Returns:
            float: Molar constant-pressure heat capacity (kJ/(mol K)).
        '''
        return cp(self.coefs(ids, T), T)

    def cv(self, ids, T):
        '''Calculate molar constant-volume heat capacity for one species.

        Args:
            ids (int): Zero-based species index.
            T (float): Temperature (K).

        Returns:
            float: Molar constant-volume heat capacity (kJ/(mol K)).
        '''
        return cv(self.cp(ids, T))  # [kJ/(mol*K)]

    def h(self, ids, T):
        '''Calculate molar enthalpy for one species.

        Args:
            ids (int): Zero-based species index.
            T (float): Temperature (K).

        Returns:
            float: Molar enthalpy (kJ/mol).
        '''
        return h(self.coefs(ids, T), T)

    def s(self, ids, T, P, Pref=1.0):
        '''Calculate molar entropy for one species.

        Args:
            ids (int): Zero-based species index.
            T (float): Temperature (K).
            P (float): Absolute pressure (bar).
            Pref (float): Reference pressure (bar).

        Returns:
            float: Molar entropy (kJ/(mol K)).
        '''
        return s(self.coefs(ids, T), T, P, self._data["state"][ids], Pref=Pref)

    def g(self, ids, T, P, Pref=1.0):
        '''Calculate molar Gibbs energy for one species.

        Args:
            ids (int): Zero-based species index.
            T (float): Temperature (K).
            P (float): Absolute pressure (bar).
            Pref (float): Reference pressure (bar).

        Returns:
            float: Molar Gibbs energy (kJ/mol).
        '''
        H = self.h(ids, T)
        S = self.s(ids, T, P, Pref=Pref)
        return g(S, H, T)  # [kJ/mol]

    # -- Utilities --
    def append_dict(self, d):
        '''Append the supplied entries to their corresponding database fields.

        Args:
            d (dict): Field names and values for one record.
        '''
        for key in d.keys():
            self._data[key].append(d[key])
        self._index = None

    def save(self, fname=HGSDATA):
        '''Write the database to a pickle file.

        Args:
            fname (str): Database file path.
        '''
        file = open(fname, "wb")
        pkl.dump(self._data, file)
        file.close()

    @classmethod
    def load(cls, fname=HGSDATA):
        '''Read a thermodynamic database from a pickle file.

        Args:
            fname (str): Database file path.

        Returns:
            HGSData: Loaded database.
        '''
        file = open(fname, "rb")
        data = pkl.load(file)
        file.close()
        return cls(data=data)

    @classmethod
    def new(
        cls,
        name=(),
        nameback=(),
        state=(),
        lim=(),
        ena=(),
        nat=(),
        lv=(),
        hv=(),
        mm=(),
        comb=(),
        cspec=(),
        cper=(),
    ):
        '''Construct a database from its component fields.

        Args:
            name (list): Species names.
            nameback (list): Original database names.
            state (list): Phase codes.
            lim (list): Lower, transition and upper temperature bounds (K).
            ena (list): Element symbols per species.
            nat (list): Atom counts per species.
            lv (list): Low-temperature polynomial coefficients.
            hv (list): High-temperature polynomial coefficients.
            mm (list): Molar masses (g/mol).
            comb (list): Mixture names.
            cspec (list): Species in each mixture.
            cper (list): Mole percentages in each mixture.

        Returns:
            HGSData: New database. Each field is a new list, so appending to it leaves the
                arguments and other databases unchanged.
        '''
        data = {
            "name": list(name),
            "nameback": list(nameback),
            "state": list(state),
            "lim": list(lim),
            "ena": list(ena),
            "nat": list(nat),
            "lv": list(lv),
            "hv": list(hv),
            "mm": list(mm),
            "comb": list(comb),
            "cspec": list(cspec),
            "cper": list(cper),
        }
        return cls(data=data)


_DEFAULT_DATA = HGSData.load()
