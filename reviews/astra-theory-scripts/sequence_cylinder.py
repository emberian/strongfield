"""Neutral sequences and a local H/He swap in the Medin-Lai uniform cylinder.

Atomic units except where printed. The sharp cleavage uses the local kinetic
energy of the cylinder model. It has no electronic surface-gradient energy.
"""

from itertools import combinations
from math import exp, expm1, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import j1


HARTREE_EV = 27.211386246
B_AU = 2.35052e9
ASPECT_PURE = exp(1.5 + np.euler_gamma - 5 / 8) / 2


def cylinder(mean, madelung_correction, field):
    ratio = ASPECT_PURE * exp(madelung_correction / mean**2)
    radius = (8 * pi**2 * mean / (3 * (field / B_AU)**2 * ratio))**0.2
    spacing = radius * ratio
    return radius, spacing, -1.25 * mean**2 / spacing


def finite_cut_and_crossing(field=1e13):
    # Equimolar H/He. Lengths below are in spacings and energies in e²/a.
    radius, spacing, _ = cylinder(1.5, -0.25 * log(2), field)
    r = radius / spacing
    unit = HARTREE_EV / spacing

    def electrostatic_overlap(k):
        if k < 1e-7:
            return -1 / 16
        u = exp(-k / 2)
        disk = (1.5 / k) * (2 * j1(k*r) / (k*r))
        den = -expm1(-2*k)
        return ((u + 2*u**3)/den - disk) * ((2*u + u**3)/den - disk)

    cut = -quad(electrostatic_overlap, 0, 450, epsabs=1e-10, limit=500)[0]
    # At any slit width h, W(h) <= integral of (L-R)^2/4 = 1/8.
    print("cut at infinity, upper bound at any slit width (eV)", cut*unit, unit/8)

    def spectators(n):
        j = np.r_[np.arange(-n, 0), np.arange(2, n+2)]
        return j, np.where(j % 2 == 0, 1, 2), 1/abs(j) + 2/abs(j-1)

    j, charges, ref = spectators(6000)

    def crossing(v):
        z, x, y = v
        near = 2/(x+y) - 2 + 1.5 * (x**2 + 2*y**2)/r**2
        other = sum(charges * (1/np.hypot(j-z, x) + 2/np.hypot(j-z, y) - ref))
        return near + other

    sol = minimize(crossing, (0.5, 0.8*r, 0.4*r),
                   bounds=[(0, 1), (1e-8, r), (1e-8, r)], tol=1e-10)
    print("crossing (z, rho_H, rho_He)/a, trial crossing energy (eV)", sol.x, sol.fun*unit)

    # Lower bound for every crossing with both ions in the cylinder between
    # their original axial sites. Bound spectator terms on eight z intervals.
    n = 128
    j, charges, ref = spectators(n)
    spectator_bounds = []
    for k in range(8):
        farthest = np.maximum(abs(j - k/8), abs(j - (k+1)/8))
        spectator_bounds.append(sum(charges * (3/np.hypot(farthest, r) - ref)))
    pair_and_confinement = 2 * (1.5 * r**(-2/3) - 1)
    # Each site's displacement is <= hypot(1,r), so each tail reciprocal
    # changes by at most hypot(1,r)/j² for a spectator j sites from the pair.
    tail = 12 * sqrt(1+r**2) / n
    print("crossing lower bound (eV)",
          (pair_and_confinement + min(spectator_bounds) - tail) * unit)


if __name__ == "__main__":
    for x, y in combinations((1, 2, 6, 8), 2):
        mean, delta = (x+y)/2, (x-y)/2
        s = -delta**2 * log(2)
        e_ab = cylinder(mean, s, 1e13)[2]
        e_aabb = cylinder(mean, s/2, 1e13)[2]
        pure = (cylinder(x, 0, 1e13)[2] + cylinder(y, 0, 1e13)[2])/2
        print((x, y), (e_ab - pure)*HARTREE_EV, (e_aabb - e_ab)*HARTREE_EV)
    finite_cut_and_crossing()
