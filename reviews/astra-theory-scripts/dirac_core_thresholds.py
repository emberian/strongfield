"""First 1s diving radius for two finite Coulomb cores, in reduced Compton units."""

from math import atan, cos, expm1, pi, sin, sqrt

from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def depth(x, radius, coupling, profile):
    if profile == "sphere":
        if x < radius:
            return coupling * (3 - (x / radius) ** 2) / (2 * radius)
        return coupling / x
    if profile == "exponential":
        if x == 0:
            return coupling / radius
        return -coupling * expm1(-x / radius) / x
    raise ValueError(profile)


def mismatch(radius, coupling, profile, tol=2e-10, tail_scale=1.0):
    def v(x):
        return depth(x, radius, coupling, profile)

    # The turning point is well conditioned for the ground branch near diving.
    turn = brentq(lambda x: v(x) - 2, 0, coupling)
    far = tail_scale * max(5 * coupling, 40 * radius, 150)
    start = 1e-7

    def slope(x, angle):
        t = angle[0]
        return [2 * cos(t) ** 2 - v(x) - sin(2 * t) / x]

    def propagate(x0, x1, theta):
        # Split at the sphere surface so the integrator sees smooth coefficients.
        path = [x0]
        if profile == "sphere" and min(x0, x1) < radius < max(x0, x1):
            path.append(radius)
        path.append(x1)
        for a, b in zip(path, path[1:]):
            sol = solve_ivp(slope, (a, b), [theta], method="DOP853",
                            rtol=tol, atol=tol * 0.05)
            if not sol.success:
                raise ArithmeticError(sol.message)
            theta = sol.y[0, -1]
        return theta

    inner = propagate(start, turn, (2 - v(0)) * start / 3)
    outer = propagate(far, turn, -pi / 2 + atan(sqrt(coupling / (2 * far))))
    return inner - outer


def critical_radius(coupling, profile, tol=2e-10, tail_scale=1.0):
    if coupling <= 1:
        raise ValueError("This calculation assumes a supercritical 1s channel.")
    ceiling = coupling * (0.75 if profile == "sphere" else 0.5)
    upper = ceiling * (1 - 1e-7)
    lower = upper * 0.9
    while mismatch(lower, coupling, profile, tol, tail_scale) > 0:
        lower *= 0.85
    return brentq(mismatch, lower, upper, args=(coupling, profile, tol, tail_scale),
                  xtol=1e-10)


if __name__ == "__main__":
    for z in (1, 2, 3):
        for core in ("sphere", "exponential"):
            result = critical_radius(34.259 * z, core)
            print(f"{z}  {core:12}  {result:.8f}", flush=True)
