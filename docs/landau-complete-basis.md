# Electronic structure in a Landau and sine basis

All energies use clamped point nuclei, Hartree atomic units, a uniform field along $+z$, and electron spin $g=2$. The field parameter $b=B/B_0$ gives the magnetic length $\ell=b^{-1/2}$. Molecular energies include internuclear repulsion. A spin-down electron at rest at the bottom of the lowest Landau band has zero total energy. The nonrelativistic model can be evaluated at $10^4 B_0$.

## Transverse states and matrix elements

With $t=\rho^2/(2\ell^2)$, the phase convention in the code is

$$
\Phi_{nm}=\frac{(-1)^n}{\sqrt{2\pi}\ell}
\sqrt{\frac{n!}{(n+|m|)!}}\,t^{|m|/2} L_n^{|m|}(t)e^{-t/2}e^{im\phi}.
$$

The two circular oscillator occupation numbers are $u=n+\max(m,0)$ and $v=n+\max(-m,0)$. The orbital kinetic energy is $b(u+1/2)$. A positive $m$ channel with $n=0$ therefore has a cyclotron excitation. The rectangular cutoff in $(n,m)$ includes every channel in the specified range.

The plane wave is a product of oscillator displacements. Write $x=k^2\ell^2/2$, $l=\min(i,j)$, $h=|i-j|$, and

$$
D_{ij}(x)=e^{-x/2}x^{h/2}\sqrt{l!/(l+h)!}\,L_l^h(x).
$$

For $a=(u,v)$, $c=(s,t)$, $d=m_c-m_a$, the real Hankel amplitude and complex form factor are

$$
I_{ac}=(-1)^{(|u-s|+|v-t|-|d|)/2}D_{us}D_{vt},
\qquad F_{ac}(\mathbf k)=i^{|d|}e^{id\phi_k}I_{ac}.
$$

The normalized Laguerre recurrence carries the Gaussian weight and factorial ratio throughout. For a nucleus with charge $Z_A$, height $z_A$, radius $R_A$, and azimuth $\phi_A$, angular integration in the two-dimensional Fourier representation of $1/r$ gives

$$
V^A_{ac}(z)=-Z_A e^{id\phi_A}\int_0^\infty dk\,
 I_{ac}(k)J_{|d|}(k R_A)e^{-k|z-z_A|}.
$$

The Fourier transform $2\pi e^{-k|z|}/k$ cancels the radial Jacobian. In the electron–electron integral the second plane wave has momentum $-\mathbf k$. The angular integral enforces $m_a-m_c=m_f-m_e$ in $(ac|ef)$, and the two powers of $i$ then cancel. The remaining kernel is $\int dk\,I_{ac}I_{ef}e^{-k|z-z'|}$. This retains the dipole and every higher transfer supported by the orbital space. Composite 16-point Gauss–Legendre quadrature resolves the small-$k$ box scale, the oscillator turning region, and the off-axis Bessel oscillations.

## Longitudinal representation and open-boundary convolution

Put $x=z+L/2$ in $[0,L]$ and use $u_j(x)=\sqrt{2/L}\sin(j\pi x/L)$, $1\le j\le N_z$. The free Hamiltonian has one diagonal entry per primitive state, $b(u+1/2)+(j\pi/L)^2/2$. For $p_s=s\pi/L$ and $X=z_A+L/2$, the nuclear cosine moment is

$$
C_s(k,X)=\frac{k[2\cos(p_s X)-e^{-kX}-(-1)^s e^{-k(L-X)}]}
                     {L(k^2+p_s^2)}.
$$

The product of two sines gives $C_{|i-j|}-C_{i+j}$. This integration handles a nuclear cusp at any $X$. The one-electron Davidson solver applies the nuclear blocks by odd FFT extension, with transform length greater than $4N_z$ to avoid aliasing. Energy residuals are in Hartree.

A longitudinal transition density is a finite cosine series $L^{-1}\sum_s d_s\cos(p_s x)$ through $s=2N_z$. FFTs recover its coefficients from the product on the dealiased grid. The isolated-box exponential convolution, projected onto two such series, has matrix

$$
G_{st}=\delta_{st}\frac{2k w_s}{L(k^2+p_s^2)}
 -\frac{[1+(-1)^{s+t}][1-(-1)^s e^{-kL}]k^2}
 {L^2(k^2+p_s^2)(k^2+p_t^2)},\qquad
 w_0=1,\quad w_{s>0}=1/2 .
$$

To derive the endpoint term, integrate $e^{-k|x-y|}\cos(p_t y)$ over $y$. The result is $k[2\cos(p_t x)-e^{-kx}-(-1)^t e^{-k(L-x)}]/(k^2+p_t^2)$. A second cosine projection gives the expression above. At each quadrature point the first term is diagonal, and the endpoint correction has rank one per parity. Thus a longitudinal convolution takes $O(N_z\log N_z)$ including transforms. Preparing many orbital-pair integrals still takes a Gram matrix product in each angular and parity sector.

## Correlation, spin and geometry

For many-electron work, the longitudinal and radial functions within each signed $m$ and reflection parity can be contracted using Coulomb Sturmians. The reference attraction is the molecular potential projected into that sector. Diagonalize $(T-E_*)^{-1/2} V (T-E_*)^{-1/2}$, with $E_*=b/2-E_{\rm bind}$, map the retained vectors back with $(T-E_*)^{-1/2}$, then orthonormalize them in the ordinary norm. $E_{\rm bind}$ sets an energy scale for compression. The primitive space contains no fitted exponents. Increasing the retained rank to the sector dimension recovers the primitive space. For perpendicular dimers the angular components of the molecular gerade and ungerade one-electron solutions enrich the contraction.

Two-electron CI uses all normalized symmetric or antisymmetric orbital pairs in the specified sector. Parallel ${}^1\Sigma_g^+$ and ${}^3\Sigma_u^+$ use $M=0$ and opposite inversion parities. The lowest spin-polarized state in an unrestricted angular space can have another $M$. Perpendicular $A_g$ and $B_u$ use even $z$ reflection and the corresponding inversion parity. The triplet includes the spin energy $-b$. London comparisons use the same symmetry projectors, internuclear separations and Cartesian uncontracted augmented basis as the perpendicular regression.

The many-electron surface uses unrestricted HF. Both the direct and exchange matrices contract the complete complex density in angular-transfer blocks. A fixed orbital space across a geometry series makes the stationary HF gradient a Hellmann–Feynman contraction with the derivative of the nuclear potential plus the derivative of nuclear repulsion. Relative trimer coordinates fix the nuclear center of charge and one azimuth. An off-axis stationary trimer has five internal coordinates. The saddle calculation tests the full reduced Hessian and follows both signs of its unstable mode to identify the endpoint isomers. Scission uses independently optimized fragments at infinite separation.

## Reference conventions

* Atomic $1s_0$ reference values are spin-down energies relative to the free-electron threshold. For the excited $2p_{-1}$ state, Liu et al. remove the linear orbital Zeeman term in their tabulated eigenvalue. Subtract $b/2$ for orbital angular momentum and $b/2$ for spin to compare Table 2 with a spin-down energy. [Kravchenko, Liberman & Johansson, Phys. Rev. A 54, 287 (1996)](https://doi.org/10.1103/PhysRevA.54.287) · [Liu et al., Tables 1–2](https://doi.org/10.1007/s11467-006-0045-5)
* The ion calculations use the equilibrium separation that López Vieyra & Turbiner tabulate for each tilt, with the tilt $\theta$ measured from the field. Their $E_b=B-E_T$ in Ry belongs to the spinless Hamiltonian, so the spin-down Born–Oppenheimer energy is $-E_b/2$ in Hartree. Each of their energies is a variational upper bound from one real trial function, with ten variational parameters for the parallel ion and fifteen when tilted, counting $R$ and two gauge parameters. For the parallel ion they report agreement with Wille's 500-term expansion to a relative $10^{-4}$–$10^{-5}$. At $45^\circ$ they had no other calculation to compare with, and the bound is much looser there (table below). The $100 B_0$ perpendicular stationary molecule can lie above the separated H + p threshold. [López Vieyra & Turbiner, Tables I–III](https://arxiv.org/pdf/astro-ph/0212463) · [Medel Cobaxin, Alijah & Turbiner, Table 1](https://arxiv.org/pdf/1409.6204)
* The independent $10^{12}$ G hydrogen check uses $161$ eV from Lai's Table I. HelFEM's diatomic data compare axial HF states, with geometry, correlation level and angular symmetry specific to that study. Their reported Gaussian errors for H₂ at $10 B_0$ reach hundreds of kcal/mol for the triplet. The thousand-kcal/mol scale in that paper applies to heavier species. [Lai, Table I](https://doi.org/10.1103/RevModPhys.73.629) · [Lehtola, Dimitrova & Sundholm, Fig. 2 and Table 1](https://arxiv.org/pdf/1812.06274)
* The perpendicular London comparators are $D_e=4.554\,\mathrm{m}E_h$ at $b=1,R=2.578\,a_0$ and about $38$ kJ/mol at $b=2.25,R=92$ pm. The dissociation threshold for the spin-down triplet is two spin-down H atoms. [Furness et al., Table III](https://arxiv.org/pdf/1505.07989) · [Lange et al., Science 337, 327 (2012)](https://doi.org/10.1126/science.1219703)

### Tilted ion: three upper bounds

The ion is one electron in a fixed linear basis, so every number in this table is an upper bound to the same exact energy, and the lowest entry in a row is the best bound. The second column is the trial-function bound above. At $B_0$ a later 13-parameter function of the same family gives $-0.974937$, $-0.959670$ and $-0.949532$ at separations within $0.005\,a_0$ of these. The third column is `scripts/h2plus_london_gaussians.py`: 108 anisotropic s-type London Gaussians on each proton and on five points of the line between them, with closed-form overlap and kinetic integrals and a one-dimensional quadrature for the attraction. It shares no code, gauge treatment or basis with `landau_full`. With the same exponents it gives the hydrogen atom $10^{-7}$, $1.3\times10^{-6}$ and $9\times10^{-6}\,E_h$ above the exact $1s_0$ energy at $1$, $10$ and $100\,B_0$, and going from five to seven centres changes the ion by at most $5\times10^{-5}\,E_h$. The last column is the largest basis in the `ion_*` checkpoints, $n\le12$, $|m|\le9$ ($m=0$ when parallel) and 80 sine modes.

| $b$ | $\theta$ | $R/a_0$ | trial function | London Gaussians | Landau and sine |
|---:|---:|---:|---:|---:|---:|
| 1 | 0° | 1.752 | −0.974955 | −0.974988 | −0.964052 |
| 1 | 45° | 1.667 | −0.959247 | −0.962126 | −0.952037 |
| 1 | 90° | 1.635 | −0.949555 | −0.950511 | −0.941104 |
| 10 | 0° | 0.957 | −2.174880 | −2.174986 | −2.172595 |
| 10 | 45° | 0.812 | −1.988350 | −2.009217 | −2.007695 |
| 10 | 90° | 0.772 | −1.884150 | −1.888334 | −1.886750 |
| 100 | 0° | 0.448 | −5.145200 | −5.146079 | −5.144021 |
| 100 | 45° | 0.337 | −4.147600 | −4.196150 | −4.195614 |
| 100 | 90° | 0.320 | −3.632715 | −3.656674 | −3.655427 |

The two basis-set calculations agree to $2.4\,\mathrm{m}E_h$ or better from $10 B_0$ up, with the Gaussians lower in every row. The trial function is within $1\,\mathrm{m}E_h$ of them for the parallel ion and above them by $3$, $21$ and $49\,\mathrm{m}E_h$ at $45^\circ$, and by $1$, $4$ and $24\,\mathrm{m}E_h$ at $90^\circ$, for $b=1$, $10$ and $100$. A Landau energy below the trial-function column is therefore expected for a tilted ion. At $B_0$ the single-centre Landau expansion is still $10\,\mathrm{m}E_h$ from the Gaussian bound. There the one-electron London FCI of this repository in the uncontracted aug-cc-pVTZ basis gives $-0.974463$, $-0.961713$ and $-0.950178$ at $0^\circ$, $45^\circ$ and $90^\circ$, also below the trial function for both tilted geometries.

A magnetic translation carries a nucleus on the axis to any other position without changing the spectrum, and a rotation about the field does the same for the azimuth. The unit tests compare the hydrogen atom on the axis and displaced by up to $0.4\,a_0$, the parallel ion on and off the axis, and the perpendicular ion at three azimuths. The displaced atom stays above the exact energy and within $1\,\mathrm{m}E_h$ of the atom on the axis.

The optional spin-down Kohn–Sham solver integrates the Medin–Lai local functional over the full density in cylindrical coordinates. It resolves the meridional plane with radial Gauss–Legendre and longitudinal midpoint quadratures and evaluates the azimuthal harmonics explicitly. The grid refinement parameter scales all three directions. Hermite interpolation of the exchange-correlation energy per electron in $\log n$ supplies a consistent density derivative. Higher radial channels enter the orbitals and Hartree potential while the local functional retains its lowest-Landau-level uniform-gas assumption. For $t\ge 10^{-4}$ the exchange integral uses the published integrand $\arctan(1/x)-(x/2)\log(1+x^{-2})$. [Medin & Lai, Eqs. 22–27](https://arxiv.org/pdf/astro-ph/0607166)

## Reproduction

Run the unit tests and the ignored bridge study binary in release mode:

~~~sh
cargo test --release --lib landau_full::
cargo test --release --bin landau_bridge calculate -- --exact --ignored --nocapture
uv run --with numpy --with scipy scripts/h2plus_london_gaussians.py
~~~

The study checkpoints completed cases under `target/landau-bridge`. Set `LANDAU_CASE` to a case prefix to run a subset, or to `collect` to assemble completed cases into `results/landau_bridge_and_swap.json`. Field and angle are explicit in each result. The gap cuts include the spin-down $M=-1$ triplet at the parallel separations in Detmer et al. [Detmer, Schmelcher & Cederbaum, Table IV](https://arxiv.org/pdf/physics/9711003)
