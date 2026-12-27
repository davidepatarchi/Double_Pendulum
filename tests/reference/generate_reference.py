#!/usr/bin/env python3
"""
Independent reference solutions for the double-pendulum regression tests.

NOTHING here is taken from the C++ code under test.  The equations of motion
are derived symbolically from the Lagrangian (sympy), integrated with a
high-order adaptive explicit Runge-Kutta scheme (DOP853, tight tolerances) and
cross-checked with a different, implicit method (Radau).  The two solvers agree
to ~1e-12, which is far below every tolerance used in the C++ tests.  The
printed numbers are pasted into tests/test_dynamics.cpp.

Conventions (identical to the project, see README):
  theta_i : angle from the DOWNWARD vertical, absolute (not relative),
  omega_i = d theta_i / dt,
  g       : 9.81 m/s^2,
  m1 = m2 = 1 and L1 = L2 = 1.

Usage:   python3 generate_reference.py            (needs numpy, scipy, sympy)
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

G = 9.81

# ----------------------------------------------------------------------------
# 1. Equations of motion from the Lagrangian  L = T - V  (symbolic)
# ----------------------------------------------------------------------------
t = sp.symbols("t")
g = sp.symbols("g", positive=True)
th1, th2 = sp.Function("th1")(t), sp.Function("th2")(t)

x1, y1 = sp.sin(th1), -sp.cos(th1)
x2, y2 = x1 + sp.sin(th2), y1 - sp.cos(th2)

T = sp.Rational(1, 2) * (x1.diff(t) ** 2 + y1.diff(t) ** 2) \
  + sp.Rational(1, 2) * (x2.diff(t) ** 2 + y2.diff(t) ** 2)
V = g * (y1 + y2)
Lag = T - V

eqs = [sp.diff(Lag.diff(q.diff(t)), t) - Lag.diff(q) for q in (th1, th2)]
acc = sp.solve(eqs, [th1.diff(t, 2), th2.diff(t, 2)], dict=True)[0]

w1, w2, a, b = sp.symbols("w1 w2 a b")
subs = {th1.diff(t): w1, th2.diff(t): w2, th1: a, th2: b}
alpha1 = acc[th1.diff(t, 2)].subs(subs)
alpha2 = acc[th2.diff(t, 2)].subs(subs)
rhs = sp.lambdify((a, b, w1, w2, g),
                  [w1, w2, alpha1, alpha2], "numpy")

# Energy with V = 0 at the stable equilibrium (theta1 = theta2 = 0)
E_expr = (T + V + 3 * g) \
    .subs({th1.diff(t): w1, th2.diff(t): w2}).subs({th1: a, th2: b})
energy = sp.lambdify((a, b, w1, w2, g), E_expr, "numpy")


def f(_t, y):
    return rhs(*y, G)


def solve(y0, t_eval, method="DOP853", tol=1e-13):
    sol = solve_ivp(f, (0.0, t_eval[-1]), y0, method=method,
                    t_eval=t_eval, rtol=tol, atol=tol)
    assert sol.success
    return sol.y.T


# ----------------------------------------------------------------------------
# 2. Reference cases (same initial states as the C++ regression tests)
# ----------------------------------------------------------------------------
CASES = {
    # "simulation(45, 60, ...)"
    "release_45_60": dict(
        y0=[np.radians(45.0), np.radians(60.0), 0.0, 0.0],
        times=[0.5, 1.0, 2.0, 3.0]),
    # Large amplitude and non-zero initial velocities: every term of the
    # equations contributes.
    "large_amplitude": dict(
        y0=[2.0, -1.0, 0.5, -0.3],
        times=[0.5, 1.0, 2.0]),
    # Both bobs launched with large angular velocities: the angles leave
    # [-pi, pi] several times, exercising the wrap-around in evolution().
    # (Angles printed here are UNWRAPPED; the C++ test compares modulo 2 pi.)
    "rotating_wraps_angles": dict(
        y0=[0.0, 0.0, 10.0, 6.0],
        times=[0.5, 1.0, 2.0]),
}


def main():
    for name, c in CASES.items():
        y0, times = c["y0"], np.array(c["times"])
        ref = solve(y0, times, "DOP853", 1e-13)
        alt = solve(y0, times, "Radau", 1e-13)
        e0 = energy(*y0, G)
        print(f"\n=== {name}")
        print(f"y0 = {y0}")
        print(f"E(0) = {e0:.17g}")
        spread = np.max(np.abs(ref - alt))
        print(f"max |DOP853 - Radau|        = {spread:.2e}")
        for tt, row in zip(times, ref):
            e = energy(*row, G)
            print(f"t = {tt:4.1f}:  {{{row[0]:.17g}, {row[1]:.17g}, "
                  f"{row[2]:.17g}, {row[3]:.17g}}},   "
                  f"|dE/E0| = {abs(e - e0) / e0:.1e}")


if __name__ == "__main__":
    main()
