<!-- Written by GPT-6.2 Astra (codex) for the strongfield session, 2026-11-28 ~00:08 local, from the brief scratch/astra-theory-tst-landau.md. Copied from the session scratch on harvest; script links point at reviews/astra-theory-scripts/. -->

Three results change the physical interpretation.

- **Magnetic transition-state theory has two distinct classical fluxes.** The instantaneous flux through the Hessian dividing plane is independent of the velocity coupling at fixed potential. The locally no-recrossing flux is smaller by exactly \(\lambda^\ddagger/|\omega_0^\ddagger|\). The quantum parabolic-barrier correction uses \(\lambda^\ddagger\).
- **Neutral sequences have measurable ordering energies, and the sign of mixing depends on the comparison.** In a spin-polarized lowest-Landau-level Hartree–Fock calculation, H–He–H lies below H–H–He by **25.8, 53.3, and 98.4 eV** at \(10^{12},10^{13},10^{14}\) G. An extension of Medin and Lai’s uniform-cylinder model favors separation into pure bulk chains for all six equimolar binaries, even though alternation is favored over an AABB sequence in every case. The bulk result is model-dependent.
- **A unit Dirac monopole is already deeply supercritical.** The point-source operator needs a boundary condition at the origin. For the specified heavy-source models I obtain **\(R_{\rm crit}=24.815595\,\hbar/(mc)\)** for the uniform sphere and **\(\mu_{\rm crit}^{-1}=14.761952\,\hbar/(mc)\)** for the exponential core.

## 1. Magnetic normal modes and transition-state theory

### Quadratic Hamiltonian and the unstable mode

Combine the nuclear Cartesian coordinates into one vector. Write \(x=R-R_*\), \(M=\operatorname{diag}(M_I I_3)\), \(K=\nabla^2 V(R_*)\), and define the sign of the effective curvature by
\[
G_{ij}=\partial_i A^{\rm eff}_j-\partial_j A^{\rm eff}_i,
\qquad M\ddot R=-\nabla V+G\dot R .
\]
Here \(V\) includes any diagonal Born–Oppenheimer scalar correction retained in the model. Antisymmetry applies to the full matrix, \(G_{IJ}=-G_{JI}^{T}\). An individual interatomic block can have a symmetric part. This matters when constructing \(G\) numerically. [Culpitt et al., Eqs. 57–63](https://arxiv.org/abs/2104.14861)

At a stationary point at rest, a constant gauge shift and a quadratic gauge function put the linearized connection in the form \(A^{\rm eff}=-Gx/2\). The quadratic theory is therefore
\[
\begin{aligned}
L_2&=\tfrac12\dot x^TM\dot x+\tfrac12 x^TG\dot x
                 -V_*-\tfrac12x^TKx,\\
p&=M\dot x-\tfrac12Gx,\\
H_2&=V_*+\tfrac12(p+\tfrac12Gx)^TM^{-1}(p+\tfrac12Gx)
                      +\tfrac12x^TKx .
\end{aligned}
\]
Derivatives of \(G\) first enter beyond this order. The polynomial and canonical symplectic eigenproblems are
\[
\boxed{(s^2M-sG+K)u=0},\qquad
J\nabla^2H_2\,w=sw,\qquad
J=\begin{pmatrix}0&I\\-I&0\end{pmatrix}.
\]
A stable vibration has \(s=i\omega\), hence \((K-\omega^2M-i\omega G)u=0\). Its polarization can be complex even with real \(K,M,G\). The growth rate of the barrier is the positive real root \(s=\lambda^\ddagger\). If frequencies are quoted in cycles per second, \(\nu^\ddagger=\lambda^\ddagger/(2\pi)\). [Tellgren et al., *Molecular vibrations in the presence of velocity-dependent forces*](https://arxiv.org/abs/2212.10246)

For the following determinant formulas, reduce genuine symmetry modes consistently and suppose the remaining \(K^\ddagger\) is nonsingular with index one. Let \(D=M^{-1/2}KM^{-1/2}\), \(C=M^{-1/2}GM^{-1/2}\), and write the negative eigenvalue of \(D^\ddagger\) as \(-\omega_b^2\). There is precisely one unstable pair. Indeed, the characteristic determinant is negative at \(s=0\) and positive at large positive \(s\). The conserved quadratic energy has only one negative direction. Its restriction to the real unstable subspace vanishes, since every trajectory in that subspace tends to zero under backward evolution. Such a totally isotropic subspace has dimension at most one.

For the real mass-weighted unstable eigenvector \(v\), antisymmetry gives
\[
(\lambda^\ddagger)^2=-\frac{v^TD^\ddagger v}{v^Tv}\leq\omega_b^2 .
\]
Thus a finite gyroscopic coupling can slow the crossing, and a nonsingular index-one saddle retains its instability. Equality holds precisely when the bare negative-curvature eigenvector is annihilated by \(C\).

There is also a practical scalar equation for the shift. In the Hessian eigenbasis, write
\[
D^\ddagger=\begin{pmatrix}-\omega_b^2&0\\0&D_s\end{pmatrix},
\qquad C=\begin{pmatrix}0&b^T\\-b&C_s\end{pmatrix}.
\]
Eliminating the stable coordinates gives
\[
\boxed{\lambda^2\!\left[1+b^T(\lambda^2I+D_s-\lambda C_s)^{-1}b\right]=\omega_b^2.}
\]
For one transverse mode with frequency \(\omega_t\) and coupling \(g\),
\[
\lambda^2=\frac{\sqrt{A^2+4\omega_b^2\omega_t^2}-A}{2},
\qquad A=\omega_t^2-\omega_b^2+g^2.
\]
This gives \(\lambda\sim\omega_b\omega_t/|g|\) at large coupling with curvatures held fixed. The actual field also changes those curvatures and the barrier height, so the bound on \(\lambda/\omega_b\) implies no monotonicity of the overall rate with \(B\).

### Classical flux

For a configuration-space dividing surface \(f(R)=0\), the positive canonical flux is
\[
\Phi_f^+=h^{-n}\int dR\,dP\,e^{-\beta H}
       \delta(f)\,\Theta(\dot f)\dot f,\qquad
\dot f=\nabla f^TM^{-1}(P-A^{\rm eff}).
\]
At each \(R\), shifting the integration variable to \(\pi=P-A^{\rm eff}(R)\) has unit Jacobian. In particular the momentum integral is
\[
(2\pi/\beta)^{n/2}\sqrt{\det M}\,
\sqrt{\frac{\nabla f^TM^{-1}\nabla f}{2\pi\beta}} .
\]
The shift works for the equilibrium integral even though the mechanical momenta have noncanonical Poisson brackets. For the dividing plane orthogonal to the negative Hessian eigenvector, division by the harmonic reactant population gives
\[
k_{\rm plane}=
\frac{\omega_b}{2\pi}\sqrt{\frac{\det D_a}{|\det D^\ddagger|}}\,
e^{-\beta\Delta V}.
\]

The no-recrossing dividing surface for the quadratic Hamiltonian is \(Q_u=0\) in *canonical saddle normal coordinates*. In the original variables it generally depends on momentum. With \(n\) stable dynamical frequencies at the reactant and \(n-1\) at the saddle,
\[
\boxed{\displaystyle
k_{\rm nr}^{\rm cl}
=\frac{1}{2\pi}\frac{\prod_{j=1}^n\omega_{a,j}}
                       {\prod_{j=1}^{n-1}\omega^\ddagger_j}
 e^{-\beta\Delta V}
=\frac{\lambda^\ddagger}{2\pi}
 \sqrt{\frac{\det D_a}{|\det D^\ddagger|}}\,e^{-\beta\Delta V}.}
\]
The second equality follows by evaluating the two characteristic polynomials at zero. In particular,
\[
\kappa_{\rm mag}=\frac{k_{\rm nr}^{\rm cl}}{k_{\rm plane}}
=\frac{\lambda^\ddagger}{\omega_b}\leq1 .
\]
This is the conservative analogue of the Grote–Hynes frequency ratio. No friction coefficient enters. Multiplying the dynamical-frequency product by \(\kappa_{\rm mag}\) a second time would count the same reduction twice. Anharmonic trajectories can still recross outside the saddle neighborhood. [Pollak’s normal-mode derivation of the reactive-frequency factor](https://weizmann.elsevierpure.com/en/publications/theory-of-activated-rate-processes-a-new-derivation-of-kramers-ex/)

### Quantum harmonic rate and rotations

Set \(q(\omega)=[2\sinh(\beta\hbar\omega/2)]^{-1}\). This convention includes zero-point energy, with \(\Delta V\) measured between the bottoms of the scalar potential expansions. For the quadratic saddle the transmission at longitudinal energy \(\epsilon\) relative to its top is
\[
{\cal T}(\epsilon)=\frac{1}{1+\exp[-2\pi\epsilon/(\hbar\lambda^\ddagger)]}.
\]
Writing \(x=\beta\hbar\lambda^\ddagger/2\), integration gives
\(\beta\int_{-\infty}^\infty e^{-\beta\epsilon}{\cal T}(\epsilon)d\epsilon=x/\sin x\). Hence
\[
\boxed{\displaystyle
k_{\rm par}^{q}=\frac{k_BT}{h}\,
e^{-\beta\Delta V}
\frac{\prod_{j=1}^{n-1}q(\omega^\ddagger_j)}
     {\prod_{j=1}^n q(\omega_{a,j})}
\frac{x}{\sin x},\qquad 0<x<\pi .}
\]
The Wigner factor is \(1+(\beta\hbar\lambda^\ddagger)^2/24+O(\hbar^4)\). The divergence at \(T_c=\hbar\lambda^\ddagger/(2\pi k_B)\) comes from extending the inverted parabola to arbitrarily negative energy. Below crossover the barrier shape away from its top is essential. [Hill and Wheeler, parabolic-barrier penetration](https://doi.org/10.1103/PhysRev.89.1102)

For rotations, the count depends on the molecule and the stationary orientation. The general classical rigid-orientation partition function, for \(d\) angular coordinates with kinetic metric \(I(\theta)\), is
\[
q_{\rm or}^{\rm cl}=
\frac{(2\pi/\beta)^{d/2}}{\sigma h^d}
\int d^d\theta\,\sqrt{\det I(\theta)}
 e^{-\beta[V(\theta)-V_{\min}]} .
\]
It gives the free nonlinear rotor when \(V\) is constant. A nonlinear body in a uniform field has an \(SO(2)\) orbit of equivalent orientations and generically two transverse librations. In the separable, strongly aligned limit, its contribution per set of \(g\) equivalent wells is
\[
q_{\rm or}\simeq \frac{g}{\sigma}\,
q_{\rm az}\,q(\omega_1)q(\omega_2),\qquad
q_{\rm az}^{\rm cl}=\frac{\sqrt{2\pi I_{\rm az}/\beta}}{\hbar}.
\]
A separable quantum azimuthal rotor has
\(q_{\rm az}=\sum_{l\in\mathbb Z}\exp[-\beta(\hbar l-a_\psi)^2/(2I_{\rm az})]\), where \(2\pi a_\psi\) is the effective connection integrated around the orbit. With appreciable coupling one resolves the conserved angular momentum and takes the joint rovibrational trace.

A **linear** molecule has orientation space \(S^2\). At a field-parallel minimum it has two small tilt coordinates and no independent azimuthal rotor. At a tilted ring of minima it has one azimuthal rotor and one libration. Across the intermediate regime its classical orientation integral is simply
\[
q_{\rm or,lin}^{\rm cl}=\frac{2\pi I}{\sigma\beta h^2}
                \int_{S^2}d\Omega\,e^{-\beta[V(\Omega)-V_{\min}]}.
\]
Monzel et al. illustrate why the intermediate regime matters. For H₂ at \(0.2B_0\), their trajectories initialized at \(2.8\) and \(3.5\) millihartree showed libration and hindered rotation, respectively. [Monzel et al., Fig. 3](https://doi.org/10.1063/5.0097800)

For \(A\to\ddagger\) the statistical factor is \(q^\ddagger/q_A\). For \(A+B\to\ddagger\) it is \((q^\ddagger/{\cal V})/[(q_A/{\cal V})(q_B/{\cal V})]\), giving a rate constant in volume per time. Apply the orientation integral separately to each species and the complex. When neutral free translation separates, the bimolecular ratio contains \(\Lambda_\mu^3\), with \(\Lambda_\mu=h/\sqrt{2\pi\mu k_BT}\). When internal energies disperse with neutral pseudomomentum, use \(\int d^3K/(2\pi\hbar)^3\sum_j e^{-\beta E_j(K)}\) per unit volume. Deleting three translations and three rotations from every Cartesian spectrum can discard physical modes or count a libration twice. [Lai and Salpeter on transverse pseudomomentum](https://arxiv.org/abs/astro-ph/9510123)

## 2. Neutral heteronuclear chains in the lowest Landau level

### Off-axis electron–nucleus matrix element

Use Gaussian electromagnetic units, write \(u=e^2\), \(\ell=\sqrt{\hbar c/(eB)}\), and take the electron orbitals in Medin and Lai’s convention,
\[
W_m(\rho,\phi)=\frac{1}{\sqrt{2\pi\ell^2m!}}
 \left(\frac{\rho}{\sqrt2\ell}\right)^m
 e^{-\rho^2/(4\ell^2)}e^{-im\phi},\qquad m\geq0 .
\]
All kernels below are exact **within the LLL projection**. The many-electron HF or approximate KS solution introduces a further approximation. At \(10^{12}\) G, \(B/(Z^2B_0)\) is only about \(6.6\) for oxygen. At the upper end of the field range, nonrelativistic longitudinal kinetics also requires \(p_z\ll m_ec\), even though the transverse LLL form survives relativistically. [Medin and Lai I, Eqs. 8–16](https://arxiv.org/abs/astro-ph/0607166)

For transverse wave number \(k\), put
\[
t=k^2\ell^2/2,\quad d=|m-n|,\quad l=\min(m,n),\quad h_m=\max(m,n),
\qquad
A_{mn}(k)=e^{-t}\sqrt{\frac{l!}{h_m!}}\,
 t^{d/2}L_l^{d}(t).
\]
The transverse plane-wave matrix element is
\[
F_{mn}(\mathbf k)=
\langle W_m|e^{i\mathbf k\cdot\boldsymbol\rho}|W_n\rangle
=i^d e^{i(m-n)\phi_k} A_{mn}(k).
\]
This follows by doing the polar-angle integral first and integrating the resulting Bessel function against the radial Gaussian. Inserting the transverse Fourier transform \(2\pi e^{-k|z-z_A|}/k\) of the Coulomb potential gives
\[
\boxed{\displaystyle
V^{\rm ne,A}_{mn}(z)=
-Z_Au\,e^{i(m-n)\phi_A}
\int_0^\infty dk\, e^{-k|z-z_A|}
             J_d(k\rho_A)\,A_{mn}(k).}
\]
Sum this matrix over all nuclei. At \(\rho_A=0\), \(J_d(0)=\delta_{d0}\) restores the diagonal Medin–Lai kernel. A small displacement couples \(\Delta m=\pm1\) linearly and higher \(|\Delta m|\) at the corresponding power of \(\rho_A\). Freezing the \(m\) occupations and using only diagonal nuclear integrals removes the leading electronic response to a bypass.

### Direct, exchange, and multichannel equations

Define kernels with the Coulomb constant \(u\) included and let \(s=|z-z'|\). For axial orbitals,
\[
\boxed{\begin{aligned}
U_{mn}(s)&=u\int_0^\infty dk\,
 e^{-ks-2t}L_m(t)L_n(t),\\
K_{mn}(s)&=u\int_0^\infty dk\,
 e^{-ks-2t}\frac{l!}{h_m!}\,t^d[L_l^d(t)]^2 .
\end{aligned}}
\]
The first uses \(F_{mm}(\mathbf k)F_{nn}(-\mathbf k)\). The second uses \(|F_{mn}(\mathbf k)|^2\) and enters the same-spin Fock energy with a minus sign. Both are finite at \(s=0\). In particular
\[
U_{00}(s)=K_{00}(s)=\frac{u\sqrt\pi}{2\ell}
             \operatorname{erfcx}\!\left(\frac{s}{2\ell}\right).
\]
The coincident-orbital equality enforces one-electron self-interaction cancellation. The on-axis \(m=0\) *nuclear* kernel instead has magnitude \(Z_Au\sqrt{\pi/2}\,\operatorname{erfcx}(s/\sqrt2\ell)/\ell\). Confusing the two Gaussian widths produces a finite error even on a perfect longitudinal grid. [Medin and Lai I, Appendix A](https://arxiv.org/abs/astro-ph/0607166) · [Lai, Salpeter and Shapiro, axial Hartree–Fock](https://doi.org/10.1103/PhysRevA.45.4832)

For displaced nuclei the required object is the four-index kernel
\[
{\cal C}_{mn,pq}(s)=u\int_0^\infty dk\,e^{-ks}
  \int_0^{2\pi}\frac{d\phi_k}{2\pi}
            F_{mn}(\mathbf k)F_{pq}(-\mathbf k).
\]
Its common-axis selection rule is \(m-n+p-q=0\), even when the nuclear positions break axial symmetry. Expand \(\psi_i=\sum_m W_m f_{im}(z)\) and define
\(P_{mn}(z,z')=\sum_i n_i f_{im}(z)f_{in}^*(z')\). The projected HF operator acting on any longitudinal orbital vector \(f\) is
\[
\begin{aligned}
(H_{\rm HF}f)_m(z)
={}&-\frac{\hbar^2}{2m_e}f_m''(z)
 +\sum_n\big[V^{\rm ne}_{mn}(z)+H_{mn}(z)\big]f_n(z)\\
&-\sum_{npq}\int dz'\,{\cal C}_{mp,qn}(s)P_{pq}(z,z')f_n(z'),\\
H_{mn}(z)={}&\sum_{pq}\int dz'\,{\cal C}_{mn,pq}(s)P_{qp}(z',z').
\end{aligned}
\]
Add \(u\sum_{A<B}Z_A Z_B/|R_A-R_B|\) to the total energy and occupy \(\sum_A Z_A\) electrons for a neutral finite chain. In local KS theory the last, nonlocal Fock term is replaced by \(\langle W_m|v_{\rm xc}[n;B]|W_n\rangle_\perp\), with \(n(\boldsymbol\rho,z)=\sum_{mn}W_mP_{mn}(z,z)W_n^*\). For a sequence repeated with period \(L\), impose \(f_{ik,m}(z+L)=e^{ikL}f_{ik,m}(z)\) and fill the Bloch bands to neutrality per period. A heteronuclear cell can have a dipole, so a homonuclear far-cell quadrupole formula cannot be carried over unchanged. [Medin and Lai II, Eqs. 35–40](https://arxiv.org/abs/astro-ph/0607277)

A compact representation consists of `nucleus[A] = (Z,x,y,z)`, complex `f[band,kz,m,iz]`, occupations `occ[band,kz]`, and real radial form factors indexed by `(|Δm|,min(m,n),kperp)`. The angular phase is analytic. Direct and exchange convolutions can use tabulated longitudinal separations without materializing a dense four-index array for every pair of grid points. High \(m\) calls for normalized Laguerre recurrences. Sharp nuclear cells benefit from cell-integrated kernels. A displaced \(m=0\) coherent orbital occupies a Poisson distribution of common-origin \(m\)'s with mean \(\rho_A^2/(2\ell^2)\), so a cutoff adequate for an axial minimum can severely overestimate the energy of a displaced saddle.

### Two parallel chains

Let \(\rho_i=\sum_A Z_A\delta(\mathbf r-R_A)-n_i(\mathbf r)\) be signed charge-number densities in the chains’ own frames, and \(\mathbf d=(\mathbf D_\perp,\Delta z)\). The exact electrostatic energy of these specified densities is
\[
E_{\rm es}(\mathbf d)=u\iint
\frac{\rho_1(\mathbf r)\rho_2(\mathbf r')}
 {|\mathbf r-\mathbf r'-\mathbf d|}\,d^3r\,d^3r'.
\]
For a common period \(L\), Fourier coefficients defined with \(L^{-1}\int_{\rm cell} d^3r\) give the particularly simple registry formula
\[
\frac{E_{\rm es}}{L}=
4\pi u\sum_{G=2\pi j/L}\int\frac{d^2k}{(2\pi)^2}
\frac{\operatorname{Re}\!\left[
 \rho_{1,G}^*(\mathbf k)\rho_{2,G}(\mathbf k)
 e^{-i(\mathbf k\cdot\mathbf D_\perp+G\Delta z)}\right]}
     {k^2+G^2}.
\]
Only \(G\ne0\) carries longitudinal registry. Neutrality must be applied to the **combined** ionic and electronic charge before evaluating the small-wave-number term.

For orthonormal occupied orbitals divided into two sets, let \(\gamma_{i\sigma}\) be their one-body density matrices, with the second set translated. The HF cross exchange is exactly
\[
E_{\rm x,12}=-u\sum_\sigma\iint
 \frac{\gamma_{1\sigma}(\mathbf r,\mathbf r')
       \gamma_{2\sigma}(\mathbf r',\mathbf r)}
      {|\mathbf r-\mathbf r'|}\,d^3r\,d^3r'.
\]
In symmetric gauge the translated electron orbital is
\[
(T_{\mathbf d}\psi)(\mathbf r)=
 e^{-ie(\mathbf B\times\mathbf D_\perp)\cdot\mathbf r/(2\hbar c)}
 \psi(\mathbf r-\mathbf d).
\]
That phase cancels in electrostatics and survives in exchange. If the two isolated occupied sets overlap, the projector of their combined Slater determinant is \(\Phi S^{-1}\Phi^\dagger\), \(S=\Phi^\dagger\Phi\). The physical adiabatic interaction includes orthogonalization, charge transfer, and orbital relaxation through \(E_{12}^{\rm SCF}(\mathbf d)-E_1-E_2\). The nuclear sequences and the two displacements alone do not specify an exact exchange energy. Medin and Lai’s condensed-matter calculation used superposed chain densities and approximate overlap contributions. [Medin and Lai II, Sec. V](https://arxiv.org/abs/astro-ph/0607277)

### Mixing and sequence-isomer energy estimates

For a periodic sequence \(s\) with fractions \(x_Z\), the zero-pressure bulk comparison per nucleus is
\[
\Delta e_{\rm mix}(s)=e_s^{\rm relaxed}-\sum_Zx_Ze_{Z,\infty}^{\rm relaxed}.
\]
Medin and Lai’s pure-chain cohesive energies at \(10^{12}\) G are \(59.6\) eV for H, \(58.9\) eV for He and about \(26\) eV for C. They report a comparison H calculation giving \(28.9\) eV at the same field. Their tables contain H, He, C and Fe. They supply neither an O-chain reference nor a mixed-chain energy. Charged H/He chains in the Turbiner calculations have different electron counts. [Medin and Lai II, Tables I–IV](https://arxiv.org/abs/astro-ph/0607277) · [Turbiner et al., charged chains](https://arxiv.org/abs/0909.1910)

**An analytic bulk estimate.** Extend Medin and Lai’s uniform electronic cylinder to equal-spaced sites of charge \(Z_j=\bar Z+\delta_j\). In atomic units let \(a\) be site spacing, \(R\) the cylinder radius and \(b=B/B_0\). A uniform electronic density sees only \(\bar Z\). The sequence-dependent ion–ion term per site is \(S/a\), with
\[
S=\sum_{n\ge1}\frac{\langle\delta_j\delta_{j+n}\rangle_j}{n}
  =-\sum_{q\ne0}|\delta_q|^2\ln\!\left(2|\sin(q/2)|\right),
\]
where the discrete Fourier coefficients use \(1/K\) normalization. Consequently,
\[
e(R,a)=\frac{2\pi^2\bar Z^3}{3b^2R^4a^2}
-\frac{\bar Z^2}{a}\left[\ln(2a/R)-\gamma_E+\frac58\right]+\frac{S}{a}.
\]
Minimization gives
\[
\frac aR=2.13629\,e^{S/\bar Z^2},\qquad
R^4a=\frac{8\pi^2\bar Z}{3b^2},\qquad
\boxed{e_s=-0.35410\,\bar Z^{9/5}b^{2/5}e^{-4S/(5\bar Z^2)}\ {\rm hartree}.}
\]
For equimolar \(A,B\), set \(d=(Z_A-Z_B)/2\). Alternation gives \(S_{AB}=-d^2\ln2\), while \(S_{AABB}=-d^2\ln2/2\). Thus alternation lowers the energy of the mixed cylinder, while separate pure cylinders gain energy by optimizing their own radii and electron densities. This extension uses the uniform model of Sec. II, rather than the paper’s self-consistent band calculation. [Medin and Lai II, Eqs. 2–3](https://arxiv.org/abs/astro-ph/0607277)

| Pair | Cylinder \(\Delta e_{\rm mix}(AB)\), eV/site at \(10^{13}\) G | Cylinder \(e_{AABB}-e_{AB}\), eV/site at \(10^{13}\) G | Finite HF \(E_{AB}-(E_{AA}+E_{BB})/2\), eV/dimer at \(10^{14}\) G |
|---|---:|---:|---:|
| H, He | +9.4 | 18.2 | +121 |
| H, C | +116 | 455 | +931 |
| H, O | +177 | 882 | +543 |
| He, C | +107 | 254 | +306 |
| He, O | +199 | 573 | −168 |
| C, O | +30.0 | 51.6 | −212 |

The two cylinder columns scale as \(B^{2/5}\). **All six alternating cylinders lie above their pure-chain tie lines in this approximation.** Longitudinal charge redistribution, exchange, shell filling and species-dependent spacings are all capable of changing a difference of this size. The finite-dimer comparison illustrates the danger of extrapolation, especially for He/O and C/O. At finite temperature the ideal equimolar configurational entropy scale \(k_BT\ln2\) is \(6.0\) to \(59.7\) eV/site from \(10^5\) to \(10^6\) K.

**Independent finite-chain calculation.** I minimized the axial projected HF energy over all longitudinal orbitals and all adjacent spacings in the polarized branch with one electron in each \(m=0,\ldots,N_e-1\). I used a sine representation longitudinally, cell-integrated Coulomb kernels and nonlocal Fock exchange. This gives branch energies. Other occupations, correlation, nuclear zero-point motion, and transverse nuclear relaxation can change physical splittings. The numerical grid refinement changed the quoted H/He trimer differences by less than \(0.1\) eV. [Finite-chain calculation](astra-theory-scripts/axial_hhe_energies.py)

| \(B\), G | HHe dimer mixing comparison, eV | \(E_{\rm H-H-He}-E_{\rm H-He-H}\), eV | H–He–H to lowest calculated neutral atom+dimer threshold, eV |
|---|---:|---:|---:|
| \(10^{12}\) | −7.55 | 25.76 | 42.12 |
| \(10^{13}\) | +22.29 | 53.26 | 241.60 |
| \(10^{14}\) | +121.05 | 98.37 | 764.90 |

At \(10^{14}\) G, placing C in the middle of H–C–H lowers the branch energy by **374 eV** relative to H–H–C. Placing O in the middle lowers H–O–H by **446 eV** relative to H–H–O. These examples give a concrete scale for finite-chain sequence discrimination. A trimer includes two ends, so its splitting does not yield a bulk energy per written symbol.

### Does a swap beat scission?

For an initially bound sequence \(s\), the intact-chain barrier is
\[
\Delta E^\ddagger_{\rm swap}
=\inf_{\Gamma:\,s\to s'\ {\rm intact}}\ 
      \max_t [V(\Gamma(t))-V(s)].
\]
Every adjacent interchange crosses \(z_A=z_B\), where the bare pair energy is \(Z_AZ_Bu/D_\perp\). Strict axial confinement therefore makes swapping impossible at finite energy. With transverse motion restored, \(u/\ell=561\sqrt{B/(10^{12}\,{\rm G})}\) eV gives the bare unit-charge repulsion at one magnetic length. Electronic screening and the optimal lateral distance both matter. A scission threshold compares relaxed fragments, and a scission *barrier* also includes any maximum along separation.

A quantitative comparison is possible in the same uniform-cylinder model. Take the alternating H/He chain at \(10^{13}\) G, keep the electronic cylinder and spectator ions fixed, and allow the exchanging H and He to move inside the cylinder between their original axial sites. The equilibrium parameters are \(a=0.12726\,a_0\), \(R=0.06434\,a_0\). At the compulsory equal-\(z\) crossing, the minimized example gives **356 eV** above the initial chain. A lower bound over that whole crossing region is **176.9 eV**. Opening a frozen cut midway between the two sites costs **25.3 eV** at infinite separation and at most **26.8 eV** at any opening.

The bounds have simple origins. In units of \(a\) and \(u/a\), write \(r=R/a\), and let \(x,y\le r\) be the lateral radii of H and He. Their mutual repulsion plus their confinement cost at equal \(z\) is bounded below by
\[
\min_{x,y\ge0}
 \left[\frac{2}{x+y}-2+\frac{3}{2r^2}(x^2+2y^2)\right]
 =2\left(\frac32r^{-2/3}-1\right).
\]
Adding the spectator Coulomb changes gives the stated lower bound. For cleavage, let \(L(k),R(k)\) be the transverse Fourier and longitudinal Laplace transforms of the two signed half-chain charges measured from the cut. Opening a gap \(h\) costs \(\int_0^\infty (e^{-kh}-1)L(k)R(k)\,dk\). The identical half-cylinder electron contributions cancel in \(L-R\), giving \(|L-R|=[2\cosh(k/2)]^{-1}\). Therefore every opening costs at most \(\int_0^\infty(L-R)^2dk/4=1/8\) in units of \(u/a\). [Cylinder calculation, crossing bound and cleavage integral](astra-theory-scripts/sequence_cylinder.py)

**Scission wins over this local frozen-cylinder swap.** The model gives the cut no electronic surface-gradient energy, and the crossing bound restricts both ions to the cylinder while freezing the spectators. In the physical chain, electronic and nuclear relaxation change both sides of the inequality. The finite HF trimer energies establish an endothermic lower bound of \(53.3\) eV for H–He–H to H–H–He at \(10^{13}\) G, leaving a substantial interval below the \(241.6\) eV neutral scission threshold. The ordering of the fully relaxed barriers remains undetermined by the axial results.

## 3. Heavy-source monopole Dirac spectrum

### Radial operator and the origin

For purely magnetic charges, electromagnetic duality maps this static problem to the ordinary attractive vector Coulomb problem. The two charges are both magnetic, so ordinary spinor spherical harmonics apply. Let
\[
a=Z_m\alpha_g,\qquad \lambda_C=\frac{\hbar}{mc},\qquad
x=\frac r{\lambda_C},\qquad \epsilon=\frac E{mc^2},\qquad v=-\frac V{mc^2}.
\]
The point tail is \(v=a/x\). Use upper and lower radial components \(P,Q\) in the spinor \(r^{-1}(P\Omega_{\kappa m_j},iQ\Omega_{-\kappa m_j})^T\). Then
\[
\boxed{\begin{aligned}
P'+\frac{\kappa}{x}P&=(1+\epsilon+v)Q,\\
Q'-\frac{\kappa}{x}Q&=(1-\epsilon-v)P ,
\end{aligned}}
\qquad
\int_0^\infty(|P|^2+|Q|^2)\,dx<\infty .
\]
For a specified core, every discrete gap energy is a zero of the determinant between the solution regular at zero and the solution decaying at infinity. In \(-1<\epsilon<1\), the latter has \(Q/P\to-\sqrt{(1-\epsilon)/(1+\epsilon)}\). [Godunov, Machet and Vysotsky, radial equations and supercritical resonances](https://arxiv.org/abs/1707.07497)

For the point source insert \(P,Q\propto x^s\). The indicial system gives
\[
(s+\kappa)P=aQ,\qquad(s-\kappa)Q=-aP,\qquad
s=\pm\gamma,\qquad \gamma=\sqrt{\kappa^2-a^2}.
\]
The positive exponent is square-integrable at zero. The negative one is also square-integrable exactly when \(\operatorname{Re}\gamma<1/2\), including imaginary \(\gamma\). At \(\gamma=0\) the second solution is logarithmic and still integrable. Infinity is limit point. Thus each radial channel is essentially self-adjoint precisely for \(a^2\le\kappa^2-1/4\), and the full minimal point-source operator on smooth spinors supported away from zero is essentially self-adjoint precisely for
\[
\boxed{|a|\le\sqrt3/2.}
\]
At \(Z_m=1\), all channels \(1\le|\kappa|\le34\) already have imaginary exponent. Their solutions oscillate in \(\ln r\). Both branches have finite radial norm, and the radial boundary form \(P_1^*Q_2-Q_1^*P_2\) requires a boundary condition. In a fixed supercritical channel this fixes a relative phase between \(r^{i|\gamma|}\) and \(r^{-i|\gamma|}\). A numerical inner grid cutoff silently selects such a phase. The point charge and the particle mass alone therefore specify no unique spectrum. [Voronov, Gitman and Tyutin, *Dirac Hamiltonian with superstrong Coulomb field*](https://arxiv.org/abs/quant-ph/0608221)

### First \(1s\) dive for two finite cores

Write \(R\) in units of \(\lambda_C\). The two positive depths are
\[
v_{\rm sph}(x)=
\begin{cases}
\dfrac{a}{2R}\left(3-\dfrac{x^2}{R^2}\right),&x<R,\\[2pt]
a/x,&x\ge R ,
\end{cases}
\qquad
v_{\rm exp}(x)=\frac{a}{x}(1-e^{-x/R}).
\]
For the exponential profile, \(R=(\mu\lambda_C)^{-1}\). Both potentials are bounded at the origin and give a unique self-adjoint Hamiltonian. The critical size refers to the \(1s\) branch followed downward from the gap as the core shrinks.

At \(\epsilon=-1,\ \kappa=-1\), the regular solution has
\[
P=x+O(x^3),\qquad Q=(2-v(0))x^2/3+O(x^3).
\]
In the Coulomb exterior, eliminating \(Q\) gives
\[
x^2P''+xP'+(a^2-\kappa^2-2ax)P=0 .
\]
The threshold solution decaying at infinity is
\[
P_{\rm out}=K_{2\gamma}(\sqrt{8ax}),\qquad
Q_{\rm out}=(xP'_{\rm out}+\kappa P_{\rm out})/a .
\]
For the sphere the **exact critical-radius equation** is
\[
P_{\rm reg}(R)Q_{\rm out}(R)-Q_{\rm reg}(R)P_{\rm out}(R)=0 .
\]
Select the largest radius on the nodeless \(1s\) branch. For the exponential core the same Wronskian condition holds at any common matching point after inward propagation through the smooth tail.

For numerical evaluation I used the unwrapped angle \(\theta=\arg(P+iQ)\). At threshold it satisfies
\[
\theta'=2\cos^2\theta-v(x)+\frac{\kappa}{x}\sin(2\theta).
\]
Matching the regular and decaying angles avoids poles of \(Q/P\) and distinguishes the first dive from higher radial roots. An independent scale check follows by eliminating \(Q\) and integrating by parts,
\[
\int_0^\infty\left[\frac{|P'+\kappa P/x|^2}{v}
                     +(2-v)|P|^2\right]dx=0.
\]
A dive therefore requires \(v(0)>2\), giving \(R_{\rm crit}<3a/4\) for the sphere and \(R_{\rm crit}<a/2\) for the exponential.

| \(Z_m\) | \(a=34.259Z_m\) | Uniform sphere \(R_{\rm crit}/\lambda_C\) | Exponential \(\mu_{\rm crit}^{-1}/\lambda_C\) |
|---:|---:|---:|---:|
| 1 | 34.259 | 24.815595 | 14.761952 |
| 2 | 68.518 | 50.516280 | 31.264384 |
| 3 | 102.777 | 76.212620 | 47.955262 |

The different radius offsets are physically intelligible. The broad uniform sphere has a quadratic potential minimum. Expanding the positive-energy branch about the center gives \(R_{\rm crit}=3a/4-\sqrt3/2+o(1)\) at large \(a\). The exponential profile has a linear radial minimum, giving an Airy ground-state correction and \(R_{\rm crit}=a/2-(2^{1/3}|z_1|/4)a^{1/3}+o(a^{1/3})\), with \(|z_1|=2.3381\). These reproduce the direction and size of the offsets in the table. [Critical-radius calculation](astra-theory-scripts/dirac_core_thresholds.py)

For the project note’s illustrative \(mc^2=1.5\) TeV, \(\lambda_C=1.3155\times10^{-19}\) m. The \(Z_m=1\) thresholds are **\(3.265\times10^{-18}\) m** for the sphere and **\(1.942\times10^{-18}\) m** for the exponential length. Shrinking either profile through its threshold sends the \(1s\) level into the lower continuum. Higher Coulomb-tail levels can still exist in the gap. These numbers answer the static heavy-source problem. A comparable-mass monopole pair additionally requires a relativistic two-body interaction and short-distance physics, and the interpretation of a dived level requires the particle–antiparticle sector.