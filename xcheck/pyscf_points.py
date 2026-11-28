#!/usr/bin/env python
"""Independent reference energies for strongfield, computed with PySCF integrals.

Three independent solution paths are used on the PySCF side:

  spin1    zero field, real integrals, PySCF `fci.direct_spin1`.
  nosym    finite field with every nucleus on the field axis through the gauge origin:
           the Hamiltonian is transformed to complex-spherical (L_z-adapted) orbitals, where it
           is REAL but has only (pq|rs) = (rs|pq) symmetry, and solved with `fci.direct_nosym`.
  generic  any field direction, common gauge origin: complex Hermitian Hamiltonian in real
           Gaussians, solved with the small determinant FCI in this file (dense or Lanczos).
  fq2      two electrons, any field: dense diagonalisation of the first-quantised Hamiltonian on
           C[a, b] (singlet sector (1,1): all n^2 products; triplet (0,2): antisymmetric pairs).
  fq3      (n_alpha, n_beta) = (1, 2) only, any field: first-quantised three-electron Hamiltonian
           on the tensor C[q, a, b] (alpha orbital q, beta pair a, b, antisymmetric in a, b), in
           RHF orbitals of the two-electron cation, Davidson. Cost n^5 per Hamiltonian product, so
           it reaches the 75-orbital uncontracted aug-cc-pVTZ H3 where `direct_spin1` /
           `direct_nosym` (dense n^4 x n_det intermediates) take about an hour per point.

The finite-field one-electron Hamiltonian (electron charge -1, atomic units, gauge origin O) is

    h = T + V + 1/2 B . L_O + 1/8 [ B^2 r_O^2 - (B . r_O)^2 ],     L_O = -i r_O x nabla,

and the spin-Zeeman energy  + |B| * M_s  (g = 2 exactly) is added as a constant, which is the
convention of strongfield's  0.25 * g_spin * |B| * (n_alpha - n_beta)  with g_spin = 2.

Usage:  python pyscf_points.py [group,group,...] [basis,basis,...]     groups: selftest z0 par perpcgo cbs
Prints one `PY tag=... basis=... method=... E=...` line per case.
"""
import itertools
import sys
import time

import numpy as np
import scipy
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from pyscf import ao2mo, fci, gto, lib, scf

np.set_printoptions(linewidth=200)
RNG = np.random.default_rng(20261128)


# --------------------------------------------------------------------------- molecule / basis
def make_basis(name, symbols):
    out = {}
    for sym in set(symbols):
        if name.startswith("un-"):
            shells = gto.uncontract(gto.load(name[3:], sym))
            seen, uniq = set(), []
            for sh in shells:  # [l, [exp, 1.0]]
                key = (sh[0], round(float(np.log(sh[1][0])), 10))
                if key not in seen:
                    seen.add(key)
                    uniq.append(sh)
            out[sym] = uniq
        else:
            out[sym] = gto.load(name, sym)
    return out


def make_mol(atoms, basis, nelec):
    """atoms: list of (symbol, (x, y, z)) in bohr; nelec = (n_alpha, n_beta)."""
    mol = gto.Mole()
    mol.unit = "Bohr"
    mol.atom = [(s, tuple(float(c) for c in xyz)) for s, xyz in atoms]
    mol.basis = make_basis(basis, [s for s, _ in atoms])
    mol.cart = False
    ztot = sum(gto.charge(s) for s, _ in atoms)
    mol.charge = ztot - sum(nelec)
    mol.spin = nelec[0] - nelec[1]
    mol.symmetry = False
    mol.verbose = 0
    mol.max_memory = 8000
    mol.build()
    return mol


# --------------------------------------------------------------------------- field Hamiltonian
def field_ops(mol, origin):
    """L (3, n, n) Hermitian and rr (3, 3, n, n) about `origin`."""
    n = mol.nao
    with mol.with_common_orig(origin):
        rxnabla = mol.intor("int1e_cg_irxp", comp=3)  # real antisymmetric: (mu| r_O x nabla |nu)
        rr = mol.intor("int1e_rr", comp=9).reshape(3, 3, n, n)
    L = -1j * rxnabla
    assert np.abs(L - L.conj().transpose(0, 2, 1)).max() < 1e-11
    return L, rr


def hcore_field(mol, bvec, origin=(0.0, 0.0, 0.0)):
    bvec = np.asarray(bvec, float)
    h = (mol.intor("int1e_kin") + mol.intor("int1e_nuc")).astype(complex)
    if np.linalg.norm(bvec) == 0.0:
        return h
    L, rr = field_ops(mol, origin)
    h += 0.5 * np.einsum("x,xij->ij", bvec, L)
    dia = (bvec @ bvec) * np.eye(3) - np.outer(bvec, bvec)
    h += 0.125 * np.einsum("xy,xyij->ij", dia, rr)
    return h


def check_operator_conventions():
    """Pin the sign/origin conventions of the PySCF integrals used above."""
    mol = make_mol([("H", (0.3, -0.2, 0.5))], "cc-pvtz", (0, 1))
    o = np.array([0.4, 0.1, -0.7])
    L0, rr0 = field_ops(mol, (0, 0, 0))
    Lo, rro = field_ops(mol, o)
    s = mol.intor("int1e_ovlp")
    r = mol.intor("int1e_r", comp=3)
    # rr about O: (r-O)_x (r-O)_y
    ref = rr0 - np.einsum("x,yij->xyij", o, r) - np.einsum("y,xij->xyij", o, r) + np.einsum("x,y,ij->xyij", o, o, s)
    e_rr = np.abs(rro - ref).max()
    # L about O = L about 0 - O x p,  p = -i nabla
    nabla = -mol.intor("int1e_ipovlp", comp=3)  # (mu| nabla |nu) = -(nabla mu| nu)
    p = -1j * nabla
    ref_l = L0 - np.einsum("xyz,y,zij->xij", levi(), o, p)
    e_l = np.abs(Lo - ref_l).max()
    # sign: an atom at the gauge origin, (p_x + i p_y) has L_z = +1
    mol2 = make_mol([("H", (0, 0, 0))], "cc-pvdz", (0, 1))
    L, _ = field_ops(mol2, (0, 0, 0))
    lab = mol2.ao_labels()
    ix = [i for i, t in enumerate(lab) if "px" in t][0]
    iy = [i for i, t in enumerate(lab) if "py" in t][0]
    v = np.zeros(mol2.nao, complex)
    v[ix], v[iy] = 1.0, 1.0j
    s2 = mol2.intor("int1e_ovlp")
    lz = (v.conj() @ L[2] @ v).real / (v.conj() @ s2 @ v).real
    print(f"PYCHECK rr_origin_shift_err={e_rr:.2e} L_origin_shift_err={e_l:.2e} Lz(px+ipy)={lz:+.12f}")
    assert e_rr < 1e-10 and e_l < 1e-10 and abs(lz - 1.0) < 1e-10


def levi():
    e = np.zeros((3, 3, 3))
    e[0, 1, 2] = e[1, 2, 0] = e[2, 0, 1] = 1.0
    e[0, 2, 1] = e[2, 1, 0] = e[1, 0, 2] = -1.0
    return e


# --------------------------------------------------------------------------- integral transforms
def mo_eri(mol, c):
    """(pq|rs) = int p*(1) q(1) r*(2) s(2) / r12 for (possibly complex) MO coefficients c."""
    n = mol.nao
    g = ao2mo.restore(1, mol.intor("int2e", aosym="s8"), n)
    cc = c.conj()
    g = np.tensordot(cc.T, g, axes=(1, 0))  # p nu lam sig
    g = np.tensordot(g, c, axes=(1, 0))  # p lam sig q
    g = np.tensordot(g, cc, axes=(1, 0))  # p sig q r
    g = np.tensordot(g, c, axes=(1, 0))  # p q r s
    return np.ascontiguousarray(g)


def lz_adapted_transform(mol):
    """U (nao x nao, complex) from PySCF real spherical AOs to L_z eigenfunctions, plus their m."""
    n = mol.nao
    u = np.zeros((n, n), complex)
    ms = np.zeros(n, int)
    loc = mol.ao_loc_nr()
    for ib in range(mol.nbas):
        l = mol.bas_angular(ib)
        nctr = mol.bas_nctr(ib)
        # PySCF order: l = 1 is (x, y, z) = m (+1, -1, 0); otherwise m = -l .. l
        order = [1, -1, 0] if l == 1 else list(range(-l, l + 1))
        for ic in range(nctr):
            off = loc[ib] + ic * (2 * l + 1)
            pos = {m: off + k for k, m in enumerate(order)}
            u[pos[0], pos[0]] = 1.0
            ms[pos[0]] = 0
            for m in range(1, l + 1):
                c, s = pos[m], pos[-m]  # ~cos(m phi), ~sin(m phi)
                u[c, c], u[s, c] = 1 / np.sqrt(2), 1j / np.sqrt(2)  # column c: (cos + i sin)
                u[c, s], u[s, s] = 1 / np.sqrt(2), -1j / np.sqrt(2)  # column s: (cos - i sin)
                ms[c], ms[s] = m, -m
    return u, ms


# --------------------------------------------------------------------------- generic complex FCI
def strings(norb, nocc):
    return list(itertools.combinations(range(norb), nocc))


def excitation_table(norb, nocc):
    """All (pq, I, I', sign) with  E_pq |I'> = sign |I>  within one spin."""
    strs = strings(norb, nocc)
    index = {s: i for i, s in enumerate(strs)}
    pq, bra, ket, sgn = [], [], [], []
    for ik, s in enumerate(strs):
        occ = set(s)
        for q in s:
            rest = [x for x in s if x != q]
            sq = (-1) ** s.index(q)
            for p in range(norb):
                if p in occ and p != q:
                    continue
                new = tuple(sorted(rest + [p]))
                sp_ = (-1) ** new.index(p)
                pq.append(p * norb + q)
                bra.append(index[new])
                ket.append(ik)
                sgn.append(sq * sp_)
    return len(strs), np.array(pq, int), np.array(bra, int), np.array(ket, int), np.array(sgn, float)


class GenericFCI:
    """Determinant FCI for a complex Hermitian Hamiltonian
    H = sum h_pq E_pq + 1/2 sum (pq|rs) (E_pq E_rs - delta_qr E_ps),  E_pq = sum_sigma p^+ q."""

    def __init__(self, h, g, norb, nelec):
        na, nb = nelec
        self.norb = n = norb
        n2 = n * n
        g2 = g.reshape(n2, n2)
        k = h - 0.5 * np.einsum("prrq->pq", g)
        self.nsa, pqa, ia, ka, sa = excitation_table(n, na)
        self.nsb, pqb, ib, kb, sb = excitation_table(n, nb)
        self.ha = self._same_spin(k, g2, self.nsa, pqa, ia, ka, sa)
        self.hb = self._same_spin(k, g2, self.nsb, pqb, ib, kb, sb)
        # alpha-beta coupling  sum_pqrs (pq|rs) Ea_pq (x) Eb_rs
        self.b1 = sp.csr_matrix((sb, (pqb * self.nsb + ib, kb)), shape=(n2 * self.nsb, self.nsb))
        self.a3 = sp.csr_matrix((sa, (ia, pqa * self.nsa + ka)), shape=(self.nsa, n2 * self.nsa))
        self.g2 = g2
        self.ndet = self.nsa * self.nsb

    @staticmethod
    def _same_spin(k, g2, ns, pq, bra, ket, sgn):
        n2 = g2.shape[0]
        hs = np.zeros((ns, ns), complex)
        if len(pq) == 0:
            return hs
        evec = sp.csr_matrix((sgn, (pq, bra * ns + ket)), shape=(n2, ns * ns))
        hs += np.asarray(evec.T @ k.reshape(n2)).reshape(ns, ns)
        elist = sp.csr_matrix((sgn, (pq * ns + bra, ket)), shape=(n2 * ns, ns))
        chunk = max(1, int(2e8 // (16 * ns * ns)))
        for lo in range(0, n2, chunk):
            hi = min(n2, lo + chunk)
            gd = np.asarray((evec.T @ g2[lo:hi].T).T).reshape(hi - lo, ns, ns)  # sum_rs g[pq,rs] E_rs
            for j in range(hi - lo):
                e_pq = elist[(lo + j) * ns:(lo + j + 1) * ns]
                if e_pq.nnz:
                    hs += 0.5 * (e_pq @ gd[j])
        return hs

    def sigma(self, c):
        n2 = self.norb ** 2
        c = c.reshape(self.nsa, self.nsb)
        out = self.ha @ c + c @ self.hb.T
        if self.b1.nnz and self.a3.nnz:
            x = (self.b1 @ c.T).reshape(n2, self.nsb * self.nsa)
            y = (self.g2 @ x).reshape(n2, self.nsb, self.nsa).transpose(0, 2, 1).reshape(n2 * self.nsa, self.nsb)
            out = out + self.a3 @ y
        return out.reshape(-1)

    def kernel(self, nroots=3, dense_max=2600):
        nroots = min(nroots, self.ndet)
        if self.ndet <= dense_max:
            hmat = np.empty((self.ndet, self.ndet), complex)
            unit = np.zeros(self.ndet, complex)
            for i in range(self.ndet):
                unit[i] = 1.0
                hmat[:, i] = self.sigma(unit)
                unit[i] = 0.0
            herm = np.abs(hmat - hmat.conj().T).max()
            assert herm < 1e-7, herm  # MO-transformation rounding, ~1e-9 in the uncontracted basis
            w = sla.eigvalsh(0.5 * (hmat + hmat.conj().T))
            return w[:nroots], "dense"
        op = spla.LinearOperator((self.ndet, self.ndet), matvec=self.sigma, dtype=complex)
        v0 = RNG.standard_normal(self.ndet) + 1j * RNG.standard_normal(self.ndet)
        w = spla.eigsh(op, k=nroots, which="SA", tol=1e-12, ncv=max(60, 4 * nroots), v0=v0, maxiter=20000,
                       return_eigenvectors=False)
        return np.sort(w), "lanczos"


# --------------------------------------------------------------------------- solvers
def emit(tag, basis, method, mol, e, roots=None, extra=""):
    r = "" if roots is None else " roots=" + ",".join(f"{x:.10f}" for x in roots)
    print(f"PY tag={tag} basis={basis} method={method} n_ao={mol.nao} E={e:.10f}{r} {extra}".rstrip(), flush=True)


def solve_spin1(mol, nelec, nroots=1):
    s = mol.intor("int1e_ovlp")
    h = mol.intor("int1e_kin") + mol.intor("int1e_nuc")
    _, c = sla.eigh(h, s)
    n = c.shape[1]
    h1 = c.T @ h @ c
    if sum(nelec) == 1:
        return np.sort(sla.eigvalsh(h1))[:nroots] + mol.energy_nuc()
    eri = ao2mo.kernel(mol, c)
    solver = fci.direct_spin1.FCI()
    solver.conv_tol = 1e-12
    solver.max_cycle = 500
    solver.max_space = 30
    solver.max_memory = 8000
    e, _ = solver.kernel(h1, eri, n, nelec, nroots=nroots)
    return np.atleast_1d(e) + mol.energy_nuc()


def solve_nosym(mol, nelec, bz, nroots=3):
    """All nuclei on z through the gauge origin: real Hamiltonian in L_z-adapted orbitals."""
    for _, xyz in mol._atom:
        assert abs(xyz[0]) < 1e-12 and abs(xyz[1]) < 1e-12
    s = mol.intor("int1e_ovlp")
    h = hcore_field(mol, (0, 0, bz))
    u, ms = lz_adapted_transform(mol)
    sc = u.conj().T @ s @ u
    hc = u.conj().T @ h @ u
    L, _ = field_ops(mol, (0, 0, 0))
    lzc = u.conj().T @ L[2] @ u
    assert np.abs(lzc - sc * ms[None, :]).max() < 1e-10, "U is not L_z adapted"
    assert np.abs(sc.imag).max() < 1e-11 and np.abs(hc.imag).max() < 1e-11
    blocked = np.abs(np.where(ms[:, None] != ms[None, :], hc, 0)).max()
    assert blocked < 1e-10, blocked
    n = mol.nao
    cc = np.zeros((n, n))
    eps = np.zeros(n)
    col = 0
    for m in sorted(set(ms)):
        idx = np.where(ms == m)[0]
        w, v = sla.eigh(hc.real[np.ix_(idx, idx)], sc.real[np.ix_(idx, idx)])
        cc[idx, col:col + len(idx)] = v
        eps[col:col + len(idx)] = w
        col += len(idx)
    order = np.argsort(eps)
    c = u @ cc[:, order]
    h1 = c.conj().T @ h @ c
    zee = bz * 0.5 * (nelec[0] - nelec[1])
    if sum(nelec) == 1:
        return np.sort(sla.eigvalsh(h1))[:nroots] + mol.energy_nuc() + zee, 0.0
    g = mo_eri(mol, c)
    imag = max(np.abs(h1.imag).max(), np.abs(g.imag).max())
    assert imag < 1e-9, imag
    solver = fci.direct_nosym.FCI()
    solver.conv_tol = 1e-12
    solver.max_cycle = 1000
    solver.max_space = 12 * nroots + 20
    solver.max_memory = 8000
    na = fci.cistring.num_strings(n, nelec[0])
    nb = fci.cistring.num_strings(n, nelec[1])
    nroots = min(nroots, na * nb)
    ci0 = [RNG.standard_normal((na, nb)) for _ in range(nroots)]  # spans every M_L / spin symmetry
    e, _ = solver.kernel(h1.real.copy(), g.real.copy(), n, nelec, nroots=nroots, ci0=ci0)
    conv = bool(np.all(solver.converged))
    return np.sort(np.atleast_1d(e)) + mol.energy_nuc() + zee, (imag, conv)


def solve_generic(mol, nelec, bvec, origin=(0, 0, 0), nroots=3):
    s = mol.intor("int1e_ovlp")
    h = hcore_field(mol, bvec, origin)
    _, c = sla.eigh(h, s)
    h1 = c.conj().T @ h @ c
    zee = np.linalg.norm(bvec) * 0.5 * (nelec[0] - nelec[1])
    if sum(nelec) == 1:
        return np.sort(sla.eigvalsh(h1))[:nroots] + mol.energy_nuc() + zee, "1e"
    g = mo_eri(mol, c)
    w, how = GenericFCI(h1, g, mol.nao, nelec).kernel(nroots=nroots)
    return w + mol.energy_nuc() + zee, how


def solve_fq2(mol, nelec, bvec, origin=(0, 0, 0), nroots=3):
    """Two electrons, dense. (1,1): alpha in a, beta in b; (0,2): antisymmetric beta pairs."""
    assert nelec in ((1, 1), (0, 2))
    n = mol.nao
    s = mol.intor("int1e_ovlp")
    h = hcore_field(mol, bvec, origin)
    _, c = sla.eigh(h, s)
    h1 = c.conj().T @ h @ c
    g = mo_eri(mol, c)  # (pq|rs)
    eye = np.eye(n)
    hm = g.transpose(0, 2, 1, 3).copy()  # [a, b, c, d] = (ac|bd)
    hm += np.einsum("ac,bd->abcd", h1, eye) + np.einsum("ac,bd->abcd", eye, h1)
    hm = hm.reshape(n * n, n * n)
    if nelec == (0, 2):
        ia, ib = np.triu_indices(n, 1)
        t = np.zeros((n * n, len(ia)))
        t[ia * n + ib, np.arange(len(ia))] = 1 / np.sqrt(2)
        t[ib * n + ia, np.arange(len(ia))] = -1 / np.sqrt(2)
        hm = t.T @ hm @ t
    herm = np.abs(hm - hm.conj().T).max()  # rounding of the MO transformation; ~1e-9 in the uncontracted basis
    assert herm < 1e-7, herm
    w = sla.eigvalsh(0.5 * (hm + hm.conj().T), subset_by_index=[0, min(nroots, hm.shape[0]) - 1])
    return w + mol.energy_nuc() + np.linalg.norm(bvec) * 0.5 * (nelec[0] - nelec[1]), herm


def solve_fq3(mol, bvec, origin=(0, 0, 0), nroots=1):
    """Three electrons, one alpha and two beta, complex Hermitian Hamiltonian, any field."""
    nelec = (1, 2)
    n = mol.nao
    h = hcore_field(mol, bvec, origin)
    cation = mol.copy()
    cation.charge = mol.charge + 1
    cation.spin = 0
    cation.build()
    mf = scf.RHF(cation)
    mf.get_hcore = lambda *a, **k: h
    mf.conv_tol = 1e-10
    mf.init_guess = "1e"
    mf.kernel()
    c = mf.mo_coeff
    s = mol.intor("int1e_ovlp")
    assert np.abs(c.conj().T @ s @ c - np.eye(n)).max() < 1e-8
    h1 = c.conj().T @ h @ c
    g = mo_eri(mol, c)
    gm = np.ascontiguousarray(g.transpose(0, 2, 1, 3).reshape(n * n, n * n))  # [(p,a),(q,c)] = (pq|ac)
    gmt = np.ascontiguousarray(gm.T)
    del g

    def antisym(t):
        return 0.5 * (t - t.transpose(0, 2, 1))

    def aop(x):
        t = x.reshape(n, n, n)
        sig = np.einsum("pq,qab->pab", h1, t) + np.einsum("ac,qcb->qab", h1, t) + np.einsum("bc,qac->qab", h1, t)
        sig += (gm @ t.reshape(n * n, n)).reshape(n, n, n)  # alpha - beta(1)
        sig += (gm @ np.ascontiguousarray(t.transpose(0, 2, 1)).reshape(n * n, n)).reshape(n, n, n).transpose(0, 2, 1)
        sig += (t.reshape(n, n * n) @ gmt).reshape(n, n, n)  # beta(1) - beta(2)
        return antisym(sig).ravel()

    hd = h1.diagonal().real
    jd = gm.diagonal().real.reshape(n, n)
    diag = (hd[:, None, None] + hd[None, :, None] + hd[None, None, :]
            + jd[:, :, None] + jd[:, None, :] + jd[None, :, :])
    offd = ~np.eye(n, dtype=bool)
    order = np.argsort(np.where(offd[None, :, :], diag, np.inf).ravel())
    x0 = []
    for k in range(nroots):
        t = np.zeros((n, n, n), complex)
        q, a, b = np.unravel_index(order[2 * k], (n, n, n))
        t[q, a, b] = 1.0
        # small component in every symmetry sector, damped for high-energy configurations
        noise = RNG.standard_normal((n, n, n)) + 1j * RNG.standard_normal((n, n, n))
        t += 1e-3 / np.sqrt(n ** 3) * noise / (1.0 + np.maximum(diag - diag.ravel()[order[0]], 0.0))
        t = antisym(t)
        x0.append((t / np.linalg.norm(t)).ravel())
    dflat = diag.ravel()

    def precond(r, e0, x):
        d = dflat - e0
        d[np.abs(d) < 1e-4] = 1e-4
        return antisym((r / d).reshape(n, n, n)).ravel()

    conv, e, _ = lib.davidson1(lambda xs: [aop(x) for x in xs], x0, precond, tol=1e-13, tol_residual=1e-7,
                               max_cycle=400, max_space=24 + 8 * nroots, nroots=nroots, lindep=1e-14, verbose=0)
    zee = np.linalg.norm(bvec) * 0.5 * (nelec[0] - nelec[1])
    return np.sort(np.real(np.atleast_1d(e))) + mol.energy_nuc() + zee, bool(np.all(conv))


def solve_rhf(mol, bvec):
    h = hcore_field(mol, bvec)
    mf = scf.RHF(mol)
    mf.get_hcore = lambda *a, **k: h
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-8
    mf.max_cycle = 200
    mf.init_guess = "1e"
    e = mf.kernel()
    return float(np.real(e)), mf.converged


# --------------------------------------------------------------------------- cases
def chain_z(zs, shift=(0, 0, 0)):
    return [("H", (shift[0], shift[1], shift[2] + z)) for z in zs]


def chain_x(xs):
    return [("H", (x, 0.0, 0.0)) for x in xs]


R_H2 = 1.40


def group_selftest():
    check_operator_conventions()
    # generic complex FCI against PySCF direct_spin1 at zero field
    for atoms, nelec in [(chain_z([-0.7, 0.7]), (1, 1)), (chain_z([-1.757, 0, 1.757]), (1, 2))]:
        mol = make_mol(atoms, "cc-pvdz", nelec)
        e1 = solve_spin1(mol, nelec)[0]
        e2 = solve_generic(mol, nelec, (0, 0, 0))[0][0]
        print(f"PYCHECK generic_vs_spin1 nelec={nelec} spin1={e1:.10f} generic={e2:.10f} diff={e2 - e1:+.2e}", flush=True)
        assert abs(e1 - e2) < 1e-8
    for nelec in [(1, 1), (0, 2)]:
        mol = make_mol(chain_x([-0.7, 0.7]), "aug-cc-pvdz", nelec)
        e1 = solve_generic(mol, nelec, (0.3, -0.2, 0.4), (0.5, 0.25, -0.3))[0]
        e2, _ = solve_fq2(mol, nelec, (0.3, -0.2, 0.4), (0.5, 0.25, -0.3))
        print(f"PYCHECK fq2_vs_generic nelec={nelec} tilted field, 3 roots max diff={np.abs(e1 - e2).max():.2e}", flush=True)
        assert np.abs(e1 - e2).max() < 1e-8
    mol = make_mol(chain_x([-1.757, 0, 1.757]), "cc-pvdz", (1, 2))
    e1 = solve_generic(mol, (1, 2), (0, 0, 0.5))[0][0]
    e2, conv = solve_fq3(mol, (0, 0, 0.5))
    print(f"PYCHECK fq3_vs_generic perp B=0.5 generic={e1:.10f} fq3={e2[0]:.10f} diff={e2[0] - e1:+.2e} conv={conv}", flush=True)
    assert abs(e1 - e2[0]) < 1e-8


BASES = ["cc-pvdz", "aug-cc-pvdz", "cc-pvtz", "un-aug-cc-pvtz"]


def group_z0():
    for basis in BASES:
        cases = [("z0.H", chain_z([0.0]), (0, 1)), ("z0.H2_1.400", chain_z([-R_H2 / 2, R_H2 / 2]), (1, 1))]
        for r in (1.700, 1.757, 1.800):
            cases.append((f"z0.H3_{r:.3f}", chain_z([-r, 0.0, r]), (1, 2)))
        for tag, atoms, nelec in cases:
            t0 = time.time()
            mol = make_mol(atoms, basis, nelec)
            if nelec == (1, 2):
                e, conv = solve_fq3(mol, (0, 0, 0))
                emit(tag, basis, "fq3", mol, e[0], e, f"info={conv} wall_s={time.time() - t0:.1f}")
                if basis == "un-aug-cc-pvtz":
                    continue
                t0 = time.time()
            e = solve_spin1(mol, nelec)
            emit(tag, basis, "spin1", mol, e[0], e, f"wall_s={time.time() - t0:.1f}")


def group_par():
    for basis in BASES:
        cases = []
        for b in (0.5, 1.0):
            cases.append((f"par.H.B{b:.2f}", chain_z([0.0]), (0, 1), b, 3))
            cases.append((f"par.H2s.B{b:.2f}", chain_z([-R_H2 / 2, R_H2 / 2]), (1, 1), b, 3))
            cases.append((f"par.H2t.B{b:.2f}", chain_z([-R_H2 / 2, R_H2 / 2]), (0, 2), b, 3))
        for b in (0.2, 0.5, 1.0):
            cases.append((f"par.H3.B{b:.2f}", chain_z([-1.757, 0.0, 1.757]), (1, 2), b, 3))
        for tag, atoms, nelec, b, nroots in cases:
            mol = make_mol(atoms, basis, nelec)
            ndet = fci.cistring.num_strings(mol.nao, nelec[0]) * fci.cistring.num_strings(mol.nao, nelec[1])
            if nelec == (1, 2):
                t0 = time.time()
                e, conv = solve_fq3(mol, (0, 0, b), nroots=nroots)
                emit(tag, basis, "fq3", mol, e[0], e, f"info={conv} wall_s={time.time() - t0:.1f}")
            if sum(nelec) == 2:
                t0 = time.time()
                e, herm = solve_fq2(mol, nelec, (0, 0, b), nroots=nroots)
                emit(tag, basis, "fq2", mol, e[0], e, f"info=dense,herm_defect={herm:.1e} wall_s={time.time() - t0:.1f}")
            # direct_nosym: dense n^4 x n_det intermediates (minutes beyond 1e4 determinants), and in
            # the uncontracted basis it did not converge 3 roots from random vectors within 8 minutes
            if ndet <= 10000 and basis != "un-aug-cc-pvtz":
                t0 = time.time()
                e, info = solve_nosym(mol, nelec, b, nroots)
                emit(tag, basis, "nosym", mol, e[0], e, f"info={info[1] if sum(nelec) > 1 else '1e'} wall_s={time.time() - t0:.1f}")
            if ndet <= 1600:  # dense build of the generic solver
                t0 = time.time()
                e, how = solve_generic(mol, nelec, (0, 0, b), nroots=nroots)
                emit(tag, basis, "generic", mol, e[0], e, f"info={how} wall_s={time.time() - t0:.1f}")


def group_perpcgo():
    for basis in ["cc-pvdz", "aug-cc-pvdz"]:
        cases = []
        for b in (0.5, 1.0):
            cases.append((f"perpcgo.H2s.B{b:.2f}", chain_x([-R_H2 / 2, R_H2 / 2]), (1, 1), (0, 0, b), (0, 0, 0)))
            cases.append((f"perpcgo.H2t.B{b:.2f}", chain_x([-R_H2 / 2, R_H2 / 2]), (0, 2), (0, 0, b), (0, 0, 0)))
            cases.append((f"perpcgo.H3.B{b:.2f}", chain_x([-1.757, 0.0, 1.757]), (1, 2), (0, 0, b), (0, 0, 0)))
        tilt = [("H", (0.1, -0.6, 0.2)), ("H", (0.4, 0.5, -0.5))]
        cases.append(("perpcgo.H2s.tilted", tilt, (1, 1), (0.3, -0.2, 0.4), (0.5, 0.25, -0.3)))
        cases.append(("perpcgo.H2t.tilted", tilt, (0, 2), (0.3, -0.2, 0.4), (0.5, 0.25, -0.3)))
        for tag, atoms, nelec, bvec, origin in cases:
            mol = make_mol(atoms, basis, nelec)
            ndet = fci.cistring.num_strings(mol.nao, nelec[0]) * fci.cistring.num_strings(mol.nao, nelec[1])
            if nelec == (1, 2):
                t0 = time.time()
                e, conv = solve_fq3(mol, bvec, origin, nroots=3)
                emit(tag, basis, "fq3", mol, e[0], e, f"info={conv} wall_s={time.time() - t0:.1f}")
            if ndet <= 1600:  # dense build of the generic solver
                t0 = time.time()
                e, how = solve_generic(mol, nelec, bvec, origin, nroots=3)
                emit(tag, basis, "generic", mol, e[0], e, f"info={how} wall_s={time.time() - t0:.1f}")


def group_cbs():
    """Same-basis (un-aug-cc-pVTZ) PySCF values for the cases that are also compared with HelFEM."""
    basis = "un-aug-cc-pvtz"
    for b in (0.0, 0.5, 1.0, 2.25):
        mol = make_mol(chain_z([0.0]), basis, (0, 1))
        e, _ = solve_generic(mol, (0, 1), (0, 0, b))
        emit(f"cbs.H.B{b:.2f}", basis, "generic", mol, e[0], e)
    for b in (0.0, 1.0):
        mol = make_mol(chain_z([-0.876, 0.876]), basis, (0, 1))
        e, _ = solve_generic(mol, (0, 1), (0, 0, b))
        emit(f"cbs.H2+.B{b:.2f}", basis, "generic", mol, e[0], e)
        mol = make_mol(chain_z([-R_H2 / 2, R_H2 / 2]), basis, (1, 1))
        e, conv = solve_rhf(mol, (0, 0, b))
        emit(f"cbs.H2.B{b:.2f}", basis, "RHF", mol, e, None, f"converged={conv}")
        mol = make_mol([("He", (0, 0, 0))], basis, (1, 1))
        e, conv = solve_rhf(mol, (0, 0, b))
        emit(f"cbs.He.B{b:.2f}", basis, "RHF", mol, e, None, f"converged={conv}")


if __name__ == "__main__":
    import pyscf

    print(f"PYINFO pyscf={pyscf.__version__} numpy={np.__version__} scipy={scipy.__version__}", flush=True)
    groups = sys.argv[1].split(",") if len(sys.argv) > 1 else ["selftest", "z0", "par", "perpcgo", "cbs"]
    table = {"selftest": group_selftest, "z0": group_z0, "par": group_par, "perpcgo": group_perpcgo, "cbs": group_cbs}
    if len(sys.argv) > 2:  # restrict the z0 / par groups to these basis sets
        BASES[:] = sys.argv[2].split(",")
    for gname in groups:
        table[gname]()
