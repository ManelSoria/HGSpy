"""
***************************************************************************************************
HGS CHEMICAL EQUATION SOLVER

HGS Solvers

By Caleb Fuster, Manel Soria and Arnau Miró
ESEIAAT UPC      
***************************************************************************************************
"""

import numpy as np

from HGSpy.cr import cr_block


# Secant algorithm
# @cr('HGS.secant')
def hgs_secant(fun, n0, options=None, *, ilevel=0):
    '''Find a bracketed root using secant and bisection steps.

    Args:
        fun (callable): Function of trial value and composition returning residual and updated
            composition.
        n0 (sequence): Initial amount of each species (mol). Include possible products at zero
            mol.
        options (dict): Optional overrides. The default bracket is [300, 4000], with
            maxiter=200, epsx=5 and epsy=1. The solve succeeds when the residual is
            within epsy, and fails when the trial value comes within epsx of both
            bracket ends first. The bisection threshold fchange is 50. Brackets wider
            than maxrange=1500 trigger a quadratic estimate with half-width dTp=100.
            Set info=1 to print iterations (default 0).
        ilevel (int): Suffix distinguishing nested timing channels.

    Returns:
        tuple: Root, composition at the root and solver status. Solver status: 1 for
            convergence, -1 for the iteration limit, a bracket narrower than epsx, a
            nonfinite residual or a stalled step.

    Raises:
        RuntimeError: The bracket ends give a nonfinite residual or no sign change.
    '''
    with cr_block("HGS.secant",ilevel):
        return _secant(fun,n0,options or {})


def _secant(fun,n0,settings):
    x1 = settings.get("xmin", 300)
    x2 = settings.get("xmax", 4000)
    maxiter = settings.get("maxiter", 200)
    epsx = settings.get("epsx", 5)
    epsy = settings.get("epsy")
    if epsy is None:
        epsy = 1.  # Generic residual units for a standalone secant call.
    fchange = settings.get("fchange", 50)
    info = settings.get("info", 0)
    dTp = settings.get("dTp", 100)

    y1, n1 = fun(x1, n0)
    y2, n2 = fun(x2, n0)

    # Both ends need a finite residual to define a bracket.
    if not np.isfinite(y1) or not np.isfinite(y2):
        raise RuntimeError(f"HGS.secant found a nonfinite residual in bracket <[{x1}, {x2}]>: y1={y1}, y2={y2}")
    # A root at an end returns that end, for example (300, n1, 1).
    if y1 == 0.:
        return x1, n1, 1
    if y2 == 0.:
        return x2, n2, 1
    # The ends must bracket a sign change.
    if y1 * y2 > 0:
        raise RuntimeError(f"HGS.secant found no sign change in bracket <[{x1}, {x2}]>: y1={y1:e}, y2={y2:e}")

    if x2 - x1 > settings.get("maxrange", 1500):  # Try to fit to a parabola and solve the eq.
        x3 = (x2 + x1) / 2
        y3, _ = fun(x3, n0)
        a = (y1 - (y2 - y3) / (x2 - x3) * x1 - y3 + x3 * (y2 - y3) / (x2 - x3)) / (
            x1**2 + (x1 - x3) * (x3**2 - x2**2) / (x2 - x3) - x3**2
        )
        b = (y2 - y3 + a * x3**2 - a * x2**2) / (x2 - x3)
        c = y3 - a * x3**2 - b * x3

        disc = b**2 - 4 * a * c

        # A linear residual (a = 0) or a parabola without real roots gives no estimate.
        if a != 0 and disc >= 0:
            # The parabola crosses zero once between the ends; only that root can narrow the bracket.
            roots  = [(-b + np.sqrt(disc)) / (2 * a),(-b - np.sqrt(disc)) / (2 * a)]
            inside = [x for x in roots if x1 < x < x2]
            if inside:
                # Keep the narrower bracket inside the original one.
                x1p = max(inside[0] - dTp,x1)
                x2p = min(inside[0] + dTp,x2)
                y1p, n1p = fun(x1p, n0)
                y2p, n2p = fun(x2p, n0)
                # Adopt the narrower bracket and its compositions only if it still brackets the root.
                if y1p * y2p < 0:
                    x1, y1, n1 = x1p, y1p, n1p
                    x2, y2, n2 = x2p, y2p, n2p

    Bisec = False
    for ii in range(maxiter):

        if Bisec:  # If limits are close, switch to bisection algorithm
            xc = (x1 + x2) / 2
            Bisec = False
        else:
            xc = x1 - y1 * (x2 - x1) / (y2 - y1)  # Secant method

        if xc - x1 < x2 - xc:  # Next iteration is closer to x1
            n = n1
        else:
            n = n2

        yc, n = fun(xc, n)  # Compute next value

        if info:
            print(
                f"ii={ii} x1={x1:.2E} y1={y1:.2E} xc={xc:.2E} yc={yc:.2E} x2={x2:.2E} y2={y2:.2E} tolx={x2-x1:.2E}"
                f" toly={yc:.2E}\n"
            )

        # The residual is within epsy: returns the root, for example (2853.39, n, 1).
        if abs(yc) <= epsy:
            return xc, n, 1

        # A nonfinite residual or a step onto an end cannot progress: returns ([], [], -1).
        if not np.isfinite(yc) or xc == x1 or xc == x2:
            return [], [], -1
        # The trial value is within epsx of both ends while the residual is above epsy: returns ([], [], -1).
        if xc - x1 < epsx and x2 - xc < epsx:
            return [], [], -1

        if yc * y1 > 0:  # Change limits
            if x2 - xc < fchange or xc - x1 < fchange:
                Bisec = True
            y1 = yc
            x1 = xc
            n1 = n
        else:
            if x2 - xc < fchange or xc - x1 < fchange:
                Bisec = True
            y2 = yc
            x2 = xc
            n2 = n

    # The iteration limit was reached: returns ([], [], -1).
    return [], [], -1
