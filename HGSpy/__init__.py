"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

__version__ = "1.1"

import os

# Paths to important files
DATAPATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
HGSDATA = os.path.join(DATAPATH, "data.hgs")
RAWDATA = os.path.join(DATAPATH, "DATA_7_coef.txt")

from . import data
from HGSpy.hgs import HGSData, cp, cv, h, s, g
from HGSpy.definitions import R
from HGSpy.cr import cr_block, cr_start, cr_stop, cr_reset, cr_info
from HGSpy.utils import set_options, get_options

# HGS functions
from HGSpy.hgs_id import hgs_elements as elements, hgs_id as id
from HGSpy.hgs_find import hgs_find
from HGSpy.hgs_mixture import hgs_add_mixture, hgs_subt_mixture, hgs_rebuild
from HGSpy.hgs_print import hgs_print_info
from HGSpy.hgs_prop import hgs_prop as prop, hgs_single as single
from HGSpy.hgs_eq import hgs_eq as eq
from HGSpy.hgs_Tp import hgs_Tp as Tp
from HGSpy.hgs_isentropic import hgs_isentropic as isentropic
from HGSpy.hgs_nozzle import hgs_nozzle as nozzle
from HGSpy.hgs_secant import hgs_secant as secant
from HGSpy.hgs_solver import hgs_eqcond as eqcond, options

add_mixture = hgs_add_mixture
subt_mixture = hgs_subt_mixture
rebuild = hgs_rebuild
print_info = hgs_print_info
find = hgs_find

del os, hgs, definitions, cr, utils
del hgs_id, hgs_prop, hgs_solver, hgs_mixture, hgs_print
del hgs_eq, hgs_Tp, hgs_isentropic, hgs_nozzle, hgs_secant
