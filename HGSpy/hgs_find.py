"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS Mixture main functions

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

from HGSpy.hgs import _DEFAULT_DATA
from HGSpy.cr import cr


@cr("HGS.find")
def hgs_find(name, complete=False, *, hgs_data=_DEFAULT_DATA):
    '''Print species and mixtures whose names contain a substring.

    Args:
        name (str): Case-sensitive search string.
        complete (bool): Search the full database names when True.
        hgs_data (HGSData): Thermodynamic database. Pass the same instance to share custom
            mixtures.
    '''
    name_base = hgs_data["name"] if not complete else hgs_data["nameback"]

    # Search species
    cap = True  # in case there is no name with the string
    print("Species that contain %s" % name)
    for ii, n in enumerate(name_base):
        if name in n:
            cap = False
            print("<%d>  %s" % (ii, n))
    if cap:  # Print None to be a fancy list
        print("None")

    # Search combinations
    cap = True
    print("Mixtures that contain %s" % name)
    for ii, n in enumerate(hgs_data["comb"]):
        if name in n:
            cap = False
            print("<%d>  %s" % (len(hgs_data) + ii, n))
    if cap:  # Print None to be a fancy list
        print("None")
