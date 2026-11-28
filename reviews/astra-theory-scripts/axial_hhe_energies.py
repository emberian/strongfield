"""Clamped-nuclei LLL HF calculation in the spin-polarized m=0..N-1 branch.

Distances are in Bohr radii and energies in hartrees. Requires NumPy and SciPy.
Usage: python3 -B axial_hhe_energies.py 10 999 1.8
Arguments are B/1e12 G, number of internal sine-grid points, and box half-width.
Optional trailing arguments are ordered charge lists, for example 1,6,1 1,1,6.
"""

import sys
from math import factorial, sqrt

import numpy as np
from scipy.fft import dst, irfft, next_fast_len, rfft
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.special import eval_genlaguerre, eval_laguerre, roots_legendre


class AxialIntegrals:
    def __init__(self, b12, n, half_width, orbitals=4):
        ell = sqrt(0.00235052 / b12)
        h = 2 * half_width / (n + 1)
        self.h = h
        self.z = np.arange(1, n + 1) * h - half_width
        self.kin = 0.5 * (np.arange(1, n + 1) * np.pi / (2 * half_width)) ** 2
        self.scale = np.sqrt(12 + self.kin)

        s, w = roots_legendre(224)
        k, w = (s + 1) * 7 / ell, w * 7 / ell
        u = (k * ell) ** 2 / 2
        ff = np.array([np.exp(-u) * eval_laguerre(m, u) for m in range(orbitals)])

        # Primitive of the on-axis nucleus kernel. Odd extension gives its
        # integral across a longitudinal cell, including a cell containing an ion.
        distance = np.linspace(0, 2 * half_width + 1,
                               int((2 * half_width + 1) / min(ell / 25, h / 3)) + 2)
        primitive = (-np.expm1(-distance[:, None] * k)) @ ((w / k) * ff).T
        self.ion_primitives = CubicSpline(distance, primitive, axis=0)

        self.fft_len = next_fast_len(2 * n)
        kh = k * h
        cell = (-np.expm1(-kh) / kh) ** 2
        weights = np.empty((n, len(k)))
        weights[0] = 2 * (kh + np.expm1(-kh)) / kh**2
        weights[1:] = np.exp(-np.arange(n - 1)[:, None] * kh) * cell
        weights *= w

        def transform(form):
            line = weights @ form
            buf = np.zeros(self.fft_len)
            buf[:n], buf[-n+1:] = line, line[:0:-1]
            return rfft(buf).real

        self.direct = {}
        self.exchange = {}
        for i in range(orbitals):
            for j in range(i + 1, orbitals):
                d = j - i
                self.direct[i, j] = transform(ff[i] * ff[j])
                self.exchange[i, j] = transform(
                    np.exp(-2*u) * factorial(i) / factorial(j)
                    * u**d * eval_genlaguerre(i, d, u) ** 2)

    def ion(self, position, norb):
        a, b = self.z - position - self.h / 2, self.z - position + self.h / 2
        primitive = self.ion_primitives
        kernel = (np.sign(b)[:, None] * primitive(abs(b))[:, :norb]
                  - np.sign(a)[:, None] * primitive(abs(a))[:, :norb]) / self.h
        derivative = (primitive(abs(a), 1)[:, :norb]
                      - primitive(abs(b), 1)[:, :norb]) / self.h
        return kernel.T, derivative.T


def energy(integrals, charges, initial_spacing=0.13):
    z = integrals.z
    n, ne, na = len(z), sum(charges), len(charges)
    origin = na // 2
    transform = lambda x: dst(x, type=1, norm="ortho", axis=-1)
    guess = np.array([np.exp(-np.sqrt((z / (0.12 + 0.035 * m))**2 + 0.01))
                      for m in range(ne)])
    guess /= np.linalg.norm(guess, axis=1)[:, None]
    u0 = transform(guess) * integrals.scale
    gap_scale = np.array([initial_spacing / sqrt(charges[i] * charges[i + 1])
                          for i in range(na - 1)])
    x0 = np.r_[initial_spacing / gap_scale, u0.ravel()]
    pairs = [(i, j) for i in range(ne) for j in range(i+1, ne)]

    def objective(vector):
        pos = np.r_[0., np.cumsum(vector[:na-1] * gap_scale)]
        pos -= pos[origin]
        spec = vector[na-1:].reshape(ne, n) / integrals.scale
        norms = np.linalg.norm(spec, axis=1)[:, None]
        spec = spec / norms
        f = transform(spec)
        density = f**2
        force_derivative = np.zeros(na)
        local = np.zeros_like(f)
        en = np.sum(spec**2 * integrals.kin)
        for a, (charge, position) in enumerate(zip(charges, pos)):
            v, vd = integrals.ion(position, ne)
            local -= charge * v
            force_derivative[a] -= charge * np.sum(density * vd)
            for b in range(a):
                gap = position - pos[b]
                pair = charge * charges[b] / gap
                en += pair
                force_derivative[a] -= pair / gap
                force_derivative[b] += pair / gap
        en += np.sum(local * density)
        field = local * f
        if pairs:
            size = integrals.fft_len
            direct = np.zeros((ne, size//2 + 1), dtype=complex)
            rho_k = rfft(density, n=size)
            overlap = np.array([f[i] * f[j] for i, j in pairs])
            overlap_k = rfft(overlap, n=size)
            for p, (i, j) in enumerate(pairs):
                jk = integrals.direct[i, j]
                direct[i] += jk * rho_k[j]
                direct[j] += jk * rho_k[i]
                overlap_k[p] *= integrals.exchange[i, j]
            hartree = irfft(direct, n=size)[:, :n]
            exch = irfft(overlap_k, n=size)[:, :n]
            en += np.sum(density * hartree) / 2 - np.sum(overlap * exch)
            field += hartree * f
            for p, (i, j) in enumerate(pairs):
                field[i] -= f[j] * exch[p]
                field[j] -= f[i] * exch[p]

        ds = transform(field) + spec * integrals.kin
        du = 2 * (ds - spec * np.sum(ds * spec, axis=1)[:, None]) / (norms * integrals.scale)
        dgaps = [sum(force_derivative[i+1:]) - (sum(force_derivative) if i < origin else 0)
                 for i in range(na-1)]
        return en, np.r_[dgaps * gap_scale, du.ravel()]

    bounds = [(0.025 / scale, 0.8 / scale) for scale in gap_scale] + [(None, None)] * (n*ne)
    sol = minimize(objective, x0, method="L-BFGS-B", jac=True, bounds=bounds,
                   options={"gtol": 3e-7, "ftol": 5e-14, "maxiter": 650, "maxcor": 18})
    return sol.fun, sol.x[:na-1] * gap_scale, np.max(np.abs(sol.jac)), sol.success


if __name__ == "__main__":
    b12, n, width = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    species = [tuple(map(int, arg.split(","))) for arg in sys.argv[4:]]
    if not species:
        species = [(1,), (2,), (1, 1), (1, 2), (2, 2), (1, 2, 1), (1, 1, 2)]
    integrals = AxialIntegrals(b12, n, width, max(map(sum, species)))
    for charges in species:
        val, gaps, residual, ok = energy(integrals, charges,
                                         initial_spacing=0.058 if b12 >= 100 else 0.13)
        print(charges, f"{val * 27.211386246:.6f} eV", gaps, f"{residual:.2g}", ok,
              flush=True)
