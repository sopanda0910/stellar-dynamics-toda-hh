"""Orbit integration and surfaces of section for the 2D potentials.

Tolerances are deliberately tight (rtol ~1e-11): FrontiersPython's
rtol=1e-5 is fine for pictures but not for actions/frequencies.
"""
import numpy as np
from scipy.integrate import solve_ivp

from .potentials import POTENTIALS, make_rhs


def start_on_x0(E, y, py, phi, px_sign=+1):
    """Initial condition on the section x = 0 with given (y, py) and energy E."""
    ke = 2.0 * (E - phi(0.0, y)) - py * py
    if ke < 0:
        raise ValueError("(y, py) not allowed at this energy")
    return np.array([0.0, y, px_sign * np.sqrt(ke), py])


def integrate(w0, t_end, pot="toda", n_out=None, rtol=1e-11, atol=1e-12,
              section=True):
    """Integrate an orbit. Returns the solve_ivp solution; if section=True the
    crossings of x=0 with px>0 are in sol.y_events[0] (columns x,y,px,py)."""
    phi, force = POTENTIALS[pot]
    rhs = make_rhs(force)
    events = None
    if section:
        def xcross(t, w):
            return w[0]
        xcross.direction = 1
        events = xcross
    t_eval = None if n_out is None else np.linspace(0.0, t_end, n_out)
    return solve_ivp(rhs, (0.0, t_end), w0, method="DOP853", rtol=rtol,
                     atol=atol, events=events, t_eval=t_eval)


def sos_points(E, y, py, t_end=2000.0, pot="toda"):
    """(y, py) section points of the orbit launched at (y, py) on x=0."""
    phi, _ = POTENTIALS[pot]
    sol = integrate(start_on_x0(E, y, py, phi), t_end, pot=pot)
    ev = sol.y_events[0]
    return ev[:, 1], ev[:, 3]
