#!/usr/bin/env python
#
# HGSpy utils.
#
# Package options, errors and warnings.
#
# By Caleb Fuster, Manel Soria and Arnau Miró, ESEIAAT UPC.
#
# Last rev: 10/12/2026

import sys

OPTS = {"warnings": True, "errors": True}


def set_options(key, value):
    '''Set a package option.

    Args:
        key (str): Option name, such as warnings or errors.
        value (bool): Whether to enable the option.
    '''
    OPTS[key.lower()] = value


def get_options(key):
    '''Read a package option.

    Args:
        key (str): Option name, such as warnings or errors.

    Returns:
        bool: Current setting.
    '''
    return OPTS[key.lower()]


def raiseError(errmsg):
    '''Print an error message and stop the program when errors are enabled. With errors
    disabled the call returns and execution continues.

    Args:
        errmsg (str): Error message.
    '''
    if OPTS["errors"]:
        print("Error: %s" % (errmsg), file=sys.stderr, flush=True)
        sys.exit(1)


def raiseWarning(warnmsg):
    '''Print a warning message when warnings are enabled.

    Args:
        warnmsg (str): Warning message.
    '''
    if OPTS["warnings"]:
        print("Warning: %s" % (warnmsg), file=sys.stderr, flush=True)
