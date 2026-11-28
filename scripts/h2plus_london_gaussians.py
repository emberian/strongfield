"""Variational upper bounds for H2+ in a uniform magnetic field at any tilt.

One electron, field b (atomic units) along +z, clamped protons. The basis is
anisotropic s-type London Gaussians

    exp(-i A_C . r) exp(-a |rho - C_rho|^2 - c (z - C_z)^2),  A = (b/2)(-y, x, 0),

on both nuclei and on equally spaced points of the internuclear line. Overlap
and kinetic integrals are closed-form moments of a Gaussian with a complex
linear term. The attraction uses 1/r = (2/sqrt(pi)) int_0^inf exp(-u^2 r^2) du
and Gauss-Legendre quadrature in u. Energies are spin-down totals in Hartree:
eigenvalue plus proton repulsion minus b/2.

Run: uv run --with numpy --with scipy scripts/h2plus_london_gaussians.py
"""
import numpy as np
import scipy.linalg as la


def one_d(al, C, kap):
    """Moments I[s][t] of (x - C_m)^s (x - C_n)^t over conj(w_m) w_n in one dimension."""
    am, an = al[:, None], al[None, :]
    Cm, Cn = C[:, None], C[None, :]
    p = am + an
    q = 2 * am * Cm + 2 * an * Cn + 1j * (kap[:, None] - kap[None, :])
    k0 = -am * Cm**2 - an * Cn**2
    m0 = np.sqrt(np.pi / p) * np.exp(q * q / (4 * p) + k0)
    m1 = q / (2 * p) * m0
    m2 = (1 / (2 * p) + q * q / (4 * p * p)) * m0
    return p, q, k0, [[m0, m1 - Cn * m0], [m1 - Cm * m0, m2 - (Cm + Cn) * m1 + Cm * Cn * m0]]


def energy(b, centers, exponents, nuclei, nq=500, thresh=1e-7):
    """Lowest spin-down total energy. nuclei is a list of (charge, position)."""
    fn = [(C, a, c) for C in centers for (a, c) in exponents]
    Cs = np.array([f[0] for f in fn], float)
    a = np.array([f[1] for f in fn])
    c = np.array([f[2] for f in fn])
    px, qx, kx, Ix = one_d(a, Cs[:, 0], -0.5 * b * Cs[:, 1])
    py, qy, ky, Iy = one_d(a, Cs[:, 1], 0.5 * b * Cs[:, 0])
    pz, qz, kz, Iz = one_d(c, Cs[:, 2], np.zeros(len(fn)))
    S = Ix[0][0] * Iy[0][0] * Iz[0][0]
    am, an = a[:, None], a[None, :]
    # (p + A) w = exp(-i A_C . r) [2ia(x-Cx) - (b/2)(y-Cy), 2ia(y-Cy) + (b/2)(x-Cx), 2ic(z-Cz)] g
    T = 0.5 * ((4 * am * an + b * b / 4) * (Ix[1][1] * Iy[0][0] + Ix[0][0] * Iy[1][1]) * Iz[0][0]
               + 1j * b * (am + an) * (Ix[1][0] * Iy[0][1] - Ix[0][1] * Iy[1][0]) * Iz[0][0]
               + 4 * c[:, None] * c[None, :] * Ix[0][0] * Iy[0][0] * Iz[1][1])
    t, w = np.polynomial.legendre.leggauss(nq)
    t, w = 0.5 * (t + 1), 0.5 * w
    scale = (px * py * pz) ** (1 / 3)
    V = np.zeros_like(S)
    for tk, wk in zip(t, w):
        u2 = scale * tk**2 / (1 - tk**2)
        jac = np.sqrt(scale) * (1 - tk**2) ** -1.5
        for Z, N in nuclei:
            ex, pref = 0, 1
            for p, q, k0, Nd in ((px, qx, kx, N[0]), (py, qy, ky, N[1]), (pz, qz, kz, N[2])):
                ex = ex + (q + 2 * u2 * Nd) ** 2 / (4 * (p + u2)) + k0 - u2 * Nd * Nd
                pref = pref * np.sqrt(np.pi / (p + u2))
            V -= Z * 2 / np.sqrt(np.pi) * wk * jac * pref * np.exp(ex)
    H = T + V
    H, S = 0.5 * (H + H.conj().T), 0.5 * (S + S.conj().T)
    d = np.sqrt(np.diag(S).real)
    S, H = S / d[:, None] / d[None, :], H / d[:, None] / d[None, :]
    s, U = la.eigh(S)
    X = U[:, s > thresh] / np.sqrt(s[s > thresh])
    e = la.eigvalsh(X.conj().T @ H @ X)[0]
    rep = sum(Za * Zb / np.linalg.norm(np.subtract(Na, Nb))
              for i, (Za, Na) in enumerate(nuclei) for (Zb, Nb) in nuclei[:i])
    return e + rep - b / 2


def exponents(b, count=18):
    """Isotropic exponent al plus a Landau-like transverse part, two aspect ratios each."""
    out = []
    for al in np.geomspace(0.02, 2e4 * max(1, b / 10), count):
        for be in ((0.5, 1.0, 1.7) if b > 1.5 else (0.0, 0.6, 1.2)):
            out += [(al + be * b / 4, al), (al + be * b / 4, al / 5)]
    return out


def ion(b, r, theta_deg, between=5):
    th = np.radians(theta_deg)
    half = np.array([np.sin(th), 0, np.cos(th)]) * r / 2
    line = [tuple(half * (2 * i / (between + 1) - 1)) for i in range(between + 2)]
    return energy(b, line, exponents(b), [(1, line[0]), (1, line[-1])])


# (field, tilt in degrees, separation in bohr) as in Lopez Vieyra and Turbiner, Tables I-III.
CASES = [(1, 0, 1.752), (1, 45, 1.667), (1, 90, 1.635),
         (10, 0, 0.957), (10, 45, 0.812), (10, 90, 0.772),
         (100, 0, 0.448), (100, 45, 0.337), (100, 90, 0.320)]
ATOM = {1: -0.831168896733, 10: -1.747797163714, 100: -3.789804236305}

if __name__ == "__main__":
    for b in (1, 10, 100):
        at = [(0, 0, 0)]
        aside = [(0, 0, 0), (0.5 / b**0.5, 0, 0), (-0.2 / b**0.5, 0.6 / b**0.5, 0.3 / b**0.5)]
        moved = (0.3, -0.2, 0.1)
        print(f"b={b} H atom: {energy(b, at, exponents(b), [(1, at[0])]):.7f}"
              f"  displaced: {energy(b, [moved], exponents(b), [(1, moved)]):.7f}"
              f"  with off-nucleus centres: {energy(b, aside, exponents(b), [(1, at[0])]):.7f}"
              f"  exact: {ATOM[b]:.7f}", flush=True)
    for b, theta, r in CASES:
        print(f"b={b} theta={theta} R={r}: {ion(b, r, theta):.6f}", flush=True)
