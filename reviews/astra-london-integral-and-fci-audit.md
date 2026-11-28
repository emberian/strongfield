# Mathematical review of the strongfield London orbital implementation

The review began at `0d2f3e28cc15328188813892b0498c52506bd519`. It includes the concurrent working-tree changes to `boys.rs` (Git blob `5f5ff874`) and `fci.rs` (`3bae5f89`). The London phase signs, Hermite recurrence signs, spherical shell coefficients, complex exchange indices, and FCI adjoint order agree with the underlying operators. The consequential failures occur in numerical evaluation, screening, eigensolver root selection, and the consistency of the reported GHF state.

Line numbers refer to that working-tree snapshot. Numerical examples labeled **binary64** are independent scalar transcriptions of the formulas and panel rules, using the nodes and weights in the source. Last digits can depend on complex arithmetic and summation order. References are analytic identities or independent high-precision evaluations. No Rust executable or repository test was run.

## Complex Boys functions

Write $a=n+\tfrac12$. Substituting $u=t^2$ gives
$$
 F_n(z)=\tfrac12\int_0^1u^{a-1}e^{-zu}\,du
       =\frac{{}_1F_1(a;a+1;-z)}{2n+1}.
$$
Kummer's transformation gives the independent left-half-plane reference $e^zF_n(z)={}_1F_1(1;a+1;z)/(2n+1)$. I evaluated these references at 80 decimal digits. The code returns the latter quantity with `shift=z` on the left and $F_n$ with zero shift on the right, including the imaginary axis. Compare $e^{-\mathrm{shift}}\mathrm{out}[n]$ when crossing the imaginary axis. The scaled output itself carries a phase change there. For nonreal inputs, conjugation takes each test to its reflection across the real axis with the same error. [boys.rs lines 19–23 and 61–105](src/boys.rs:61)

**Small arguments.** Lines 85–106 and 171–183 integrate the exponential series termwise. If $K$ is the last included term, the omitted absolute tail is bounded by the magnitude of the first omitted term divided by $1-|z|/(K+2)$ whenever that denominator is positive. Integrating $\frac{d}{dt}(t^{2n-1}e^{-zt^2})$ gives $(2n-1)F_{n-1}=2zF_n+e^{-z}$. The scaled left recurrence replaces $e^{-z}$ by 1. A top-value error at order $N$ reaches order $m$ multiplied by $\prod_{j=m+1}^N 2z/(2j-1)$. This explains why the small disk works and why the design's claim of unconditional downward stability fails. On this disk the maximum absolute propagation factor for any such contiguous product is $25/3$. The comment “condition number < 5” also fails for the series itself. At $z=2.5,n=12$ the sum of absolute terms divided by the absolute sum is $F_{12}(-2.5)/F_{12}(2.5)=102.1972$. The binary64 relative error of the top value was $1.33\times10^{-15}$ in this example. [boys.rs](src/boys.rs:85)

**Right half-plane.** The principal square root $w=\sqrt z$ has positive real part on the active branch. With $c=\sqrt\pi e^{w^2}\operatorname{erfc}(w)$, $F_0=(\sqrt\pi-e^{-z}c)/(2w)$. Lines 190–215 implement $c=1/(w+(1/2)/(w+1/(w+\cdots)))$. The upward recurrence transports an absolute seed error by $(2n+1)/(2z)$ per step. The guard is exactly $|z|\ge30$ **and** $|z|>2N+10$. The intermediate quadrature instead uses $P=\min(64,\max(4,\lceil\sqrt{|z|/2}\rceil))$. Its bound on $|z|h^2$ controls the quadratic phase across a panel. The linear phase change near $t=1$ is approximately $2|\Im z|h$ and the width due to $t^{2N}$ alone is of order $1/(2N)$. Both affect accuracy. [boys.rs](src/boys.rs:109)

**Left half-plane.** The revised code switches to a continued fraction at $|z|\ge36$ and $|z|>2N+10$. For $s^2=z$ it evaluates $e^zF_0=(\sqrt\pi e^z-c(s))/(2s)$ followed by $\widetilde F_{n+1}=((2n+1)\widetilde F_n-1)/(2z)$. That identity is correct. The half-plane condition for the continued fraction matters: for **negative real** $z$ the chosen $s$ is purely imaginary. On this line every finite convergent is normally purely imaginary, while $\Re c(s)=\sqrt\pi e^z$. More importantly the finite fraction has poles there. This produces a low-order failure within the molecular integral path. [boys.rs](src/boys.rs:138)

**At $z=-36.68661269614479$, $N=n=0$, the new branch gives $0.0120040684810+1.7\times10^{-17}i$ versus the real reference $0.0138228667357$. The relative error is 13.16%.** The example uses the source's 79 Lentz updates and the binary64 operation order of its `num-complex` division. The reason for that input follows directly from the denominator polynomials. Write $D_0=1,D_1=s,D_{j+1}=sD_j+(j/2)D_{j-1}$. Then $D_j(-ix)=(-i)^j2^{-j}H_j(x)$ for the physicists' Hermite polynomial. The reciprocal continued fraction after 79 updates has denominator $D_{80}$. One positive zero of $H_{80}$ is $x\simeq6.056947473451029$. Thus $z=-x^2$ places the evaluation near a pole of the rational approximation although the scaled Boys function is regular there. The stopping criterion runs to its iteration cap. At the adjacent input $-36.6866126961448$ the relative error is about 9.52%. A treatment based on Dawson's integral on the negative real axis, or endpoint quadrature in a neighborhood of this axis, avoids these particular poles. [boys.rs iteration](src/boys.rs:190)

The error survives the outer Gaussian factor. Take normalized exponent-one $s$ orbitals at $(\mp1/2,0,0)$, $O=C=0$, and $B_z=34.263269054143585$. The nuclear Coulomb argument is $z=-k_y^2/8$ with $k_y=B_z/2$. The positive $1/r_C$ element is $\sqrt{8/\pi}\,e^{-1/2}\widetilde F_0(z)$. In binary64 the working-tree formula gives about $0.01161853259$ against $0.01337891632$ hartree for a unit nucleus, an absolute discrepancy of $0.00176038$ hartree. This also occurs in the intermediate-field regime. Dilating all distances by 4, dividing the exponents and field by 16, leaves $z$ and the Gaussian product damping unchanged and divides the nuclear matrix element by 4. With centers at $(\mp2,0,0)$, exponent $1/16$, and $B_z=2.141454315883974$, the discrepancy is $0.00044010$ hartree. [integrals.rs](src/integrals.rs:465)

The other left branch discards $0\le t<t_0$ with $t_0=\sqrt{\max(0,1-42/|\Re z|)}$ for the relevant negative real parts. Its omitted absolute contribution is at most $e^{-42}t_0^{2n+1}/(2n+1)$ whenever there is a discarded interval. The retained interval uses uniform panels, capped at 96. Phase resolution and the width of $t^{2N}$ are still limiting when the top order disables the continued fraction. At $z=-0.1+5000i$, $N=2496$, the last panel spans about 104 radians with 16 nodes. [boys.rs](src/boys.rs:249)

| $z$ | requested top $N$ | order reported | branch | relative error |
|---|---:|---:|---|---:|
| $200i$ | 12 | 0, 12 | continued fraction | $1.2\times10^{-16}$, $5.0\times10^{-17}$ |
| $-0.1+200i$ | 12 | 0, 12 | continued fraction | $1.9\times10^{-16}$, $7.6\times10^{-17}$ |
| $-0.1+5000i$ | 12 | 0, 12 | continued fraction | $2.5\times10^{-16}$, $7.8\times10^{-17}$ |
| $5000i$ | 12 | 0, 12 | continued fraction | $2.1\times10^{-16}$, $1.3\times10^{-17}$ |
| $-2000+300i$ | 12 | 0, 12 | continued fraction | $4.7\times10^{-16}$, $7.4\times10^{-17}$ |
| $-10^5+10^4i$ | 12 | 0, 12 | continued fraction | $2.4\times10^{-16}$, $7.8\times10^{-17}$ |
| $-10^{18}$ | 12 | 0, 12 | continued fraction | $7.1\times10^{-17}$, $1.1\times10^{-16}$ |
| $-36.68661269614479$ | 0 | 0 | continued fraction | $0.132$ |
| $200i$ | 95 | 0, 95 | 10 panels | $1.32\times10^{-5}$, $5.59\times10^{-6}$ |
| $1000i$ | 495 | 0, 495 | 23 panels | $0.717$, $0.0523$ |
| $-0.1+2000i$ | 996 | 0, 12 | 96 panels | $1.07\times10^{-5}$, $1.54\times10^{-3}$ |
| $-0.1+5000i$ | 2496 | 0, 12 | 96 panels | $2.04$, $20.99$ |
| $-3$ | 1000 | 1000 | 6 panels | $0.228$ |

For $-0.1+5000i$, $N=2496$, order 12, quadrature gives $0.00192911077-0.00072712529i$ and the scaled reference is $0.000000231999053+0.0000999995078i$. The large-$N$ examples concern the public Boys API. The embedded $f$-shell ERI path needs at most $N=12$. For comparison, at the starting commit all large left-half-plane calls used quadrature, including $N=12$ at $-0.1+5000i$ (relative error 20.99 at order 12) and $N=0$ at $-10^{18}$ (zero from a rounded-away integration interval). Those two specific low-order failures were fixed by the concurrent change.

**Both radial seams.** For $N=6$, $z=r(\pm0.6\pm0.8i)$, the relative errors at orders 0 and 6 were below $9\times10^{-16}$ on both sides of $r=2.5$ at $r=2.5\pm10^{-6}$. At $r=30\pm10^{-5}$ those errors were below $6\times10^{-15}$ for all four sign choices. On the imaginary axis, $N=6,n=1$, the error immediately below 30 at $29.999999i$ was $1.29\times10^{-14}$; at $30i$ the maximum over orders 0–6 was $1.1\times10^{-16}$. For $N=12$ the point $30i$ still uses four panels and has $1.45\times10^{-14}$ relative error at order 1. Its continued-fraction switch is just **above** 34. The two existing test points $2.499-0.1i$ and $2.501-0.1i$ both have modulus above 2.5. Both $29.99+5i$ and $30.01+5i$ have modulus above 30. The reference in that test is another binary64 GL16 rule. The extreme-left unit test compares to a two-term asymptotic with tolerance $5\times10^{-5}$. [boys.rs tests](src/boys.rs:290)

**A floating-point limit of upward recursion.** With the locally installed `num-complex` 0.4.6 implementation of complex division, $z=10^{160},N=1$ gives `inv_2z=0` because the denominator's squared norm overflows. The expected $F_1\simeq\sqrt\pi/(4z^{3/2})=4.43\times10^{-241}$ is representable. The analogous $z=-10^{160},N=1$ loses the representable scaled first order $\simeq5\times10^{-161}$ for the same reason. This limit is separate from the stability of the mathematical recurrence. The unscaled public wrapper explicitly has a restricted range because it forms $e^{-z}$ before multiplication. [boys.rs](src/boys.rs:121) · [complex division](<local-path>)

## Basis normalization and all twelve real harmonics

In one dimension $\int x^{2l}e^{-2a x^2}dx=\sqrt{\pi/(2a)}(2l-1)!!/(4a)^l$. Its inverse square root reproduces `norm_1d`, including $l=0$. Multiplying the three independent factors proves `cartesian_gto_norm` for positive diagonal exponents. The plane wave has unit modulus. For co-centered **isotropic** exponents $a_i,a_j$ and total degree $L$, the normalized radial overlap is $R_{ij}=[2\sqrt{a_i a_j}/(a_i+a_j)]^{L+3/2}$. Each normalized spherical row has the same radial factor. Thus `radial_scale` is $(c^TRc)^{-1/2}$ and lines 644–679 apply it once. All 48 embedded basis/element tables have matching coefficient and exponent lengths. The largest observed ratio $\sum|c_i c_j R_{ij}|/(c^TRc)$ was 1.764. For unrestricted public primitive angular inputs, $l=18$ already makes $35!!$ overflow the `u64` accumulator. The embedded tables reach $L=3$. [basis.rs primitive normalization](src/basis.rs:202) · [contraction](src/basis.rs:457)

**Uncontracting.** `lookup_raw_shells` removes the `un-` prefix. Lines 285–309 of `BasisSet::build` reset the list for each nucleus, preserve first occurrence, distinguish $L$, and replace each unique radial primitive's coefficient by 1. I compared the tolerance-based grouping against equality of parsed binary64 exponents across all 48 tables. Every merged pair was exactly equal. As a general deduplication rule it can merge distinct exponents, for example $10^{-10}$ and $1.5\times10^{-10}$ at the same $L$. The absolute floor is $10^{-10}$ for exponents below 1. The shipped H `un-aug-cc-pVTZ` has 6 radial $s$, 3 $p$, and 2 $d$ exponents, giving 27 Cartesian or 25 spherical functions per atom. [basis.rs](src/basis.rs:273) · [basis tables](src/basis_data.rs:10)

Let $G_{ijk}$ denote **individually normalized** co-centered Cartesians. The following rows give every nonzero coefficient in source order. All omitted coefficients are zero.

| row | expansion |
|---|---|
| $d_{xy}$ | $G_{110}$ |
| $d_{yz}$ | $G_{011}$ |
| $d_{z^2}$ | $G_{002}-G_{200}/2-G_{020}/2$ |
| $d_{xz}$ | $G_{101}$ |
| $d_{x^2-y^2}$ | $\sqrt3(G_{200}-G_{020})/2$ |
| $f_{-3}$ | $3G_{210}/\sqrt8-\sqrt{5/8}\,G_{030}$ |
| $f_{-2}$ | $G_{111}$ |
| $f_{-1}$ | $\sqrt{6/5}\,G_{012}-\sqrt{3/40}\,G_{210}-\sqrt{3/8}\,G_{030}$ |
| $f_0$ | $G_{003}-3(G_{201}+G_{021})/(2\sqrt5)$ |
| $f_{+1}$ | $\sqrt{6/5}\,G_{102}-\sqrt{3/8}\,G_{300}-\sqrt{3/40}\,G_{120}$ |
| $f_{+2}$ | $\sqrt3(G_{201}-G_{021})/2$ |
| $f_{+3}$ | $\sqrt{5/8}\,G_{300}-3G_{120}/\sqrt8$ |

For $d$, the three squared-axis Cartesians have diagonal overlap 1 and pairwise overlap $1/3$. Both coefficient vectors in this block sum to zero, so the metric acts on them as $2I/3$. Each vector has Euclidean squared length $3/2$ and their dot product is zero. The three mixed-axis rows each have unit norm and distinct coordinate parity from each other and the axial block. This gives the entire $5\times5$ Gram matrix $I_5$. [basis.rs](src/basis.rs:510)

For $f$, strip off the common radial factor and use unnormalized monomials with Gaussian variance one. For any permutation $(a,b,c)$ of the axes, the block $(a^3,ab^2,ac^2)$ has Gram matrix
$$
 M=\begin{pmatrix}15&3&3\\3&3&1\\3&1&3\end{pmatrix}.
$$
The remaining $xyz$ block has Gram entry 1. Normalizing a polynomial to squared length 15 in this metric multiplies each monomial coefficient by $\sqrt{(2i-1)!!(2j-1)!!(2k-1)!!/15}$ in normalized Cartesian coordinates, exactly `conv`. In the odd-$x$ block, the raw vectors for $+1,+3$ are $(-1,-1,4)$ and $(1,-3,0)$, with squared lengths 40 and 24 and mutual inner product zero ($M(1,-3,0)^T=(6,-6,0)^T$). Multiplication by $\sqrt{3/8}$ and $\sqrt{5/8}$ respectively gives 15 in each case. The odd-$y$ block has the same vectors, with the second reversed in sign, proving the $-1,-3$ rows. In the odd-$z$ block, $(1,-3/2,-3/2)$ has length squared 15, $(0,1,-1)$ has length squared 4, and their overlap is zero. The latter's multiplier is $\sqrt{15}/2$. Finally $\sqrt{15}\,xyz$ has length squared 15. Different blocks have opposite parity on at least one axis. The Gram matrix is $I_7$. The polynomials are harmonic, e.g. applying $\nabla^2$ to $4xz^2-x^3-xy^2$ gives $8x-6x-2x=0$; the other rows follow immediately from their displayed polynomials or axis permutations. Inversion also makes all same-center $d$–$f$ overlaps zero. Orthogonality here is within a shell; two radial contractions of equal angular symmetry can overlap. The scratch calculation in the code comment at line 546 gives a wrong intermediate $3/\sqrt{40}$ for $G_{210}$; the executable code gives $3/\sqrt8$. [basis.rs](src/basis.rs:575)

The anisotropic generator uses Cartesian rows along fixed laboratory $z$ and the standard builder uses isotropic exponents. The documented extra “tightened” transverse primitive can actually be looser, e.g. H, $|B|=1,k=1$ gives $a_\parallel=0.06(1+0.15\log2)2.6\simeq0.1722$, with the ordinary transverse primitive at $0.25$ and the extra at $0.45$; increasing nuclear charge raises $a_\parallel$ above both (e.g. carbon gives about $1.03$ and an extra $0.45$). This affects what the generator's comment promises. Also, Stopkowicz explicitly used **Cartesian** GIAOs with uncontracted basis sets. Choosing `Spherical` to reproduce that paper on the authority of the line 246 comment changes the variational space. [basis.rs generator](src/basis.rs:339) · [basis convention](src/basis.rs:241) · [Stopkowicz et al., Sec. IV](https://arxiv.org/html/1505.08045)

## Primitive London integrals

Use the chemists' convention $g_{ab,cd}=(ab|cd)$ and the code's sign $k=k_b-k_a$. In each Cartesian direction set $p=a+b$, $P=(aA+bB)/p$. The product is
$$
 e^{-ab(A-B)^2/p}\,(x-A)^{l_a}(x-B)^{l_b} e^{-p(x-P)^2} e^{-ikx}.
$$
The sign follows by conjugating the bra. For $\Lambda_t=\partial_P^t e^{-p(x-P)^2}$, multiplication by $x-A$ gives $\Lambda_{t+1}/(2p)+(P-A)\Lambda_t+t\Lambda_{t-1}$. Consequently the new coefficient at index $t$ is $E_{t-1}/(2p)+(P-A)E_t+(t+1)E_{t+1}$. Raising the ket replaces $A$ by $B$. The starting coefficient $E_0=e^{-ab(A-B)^2/p}$ includes separation damping exactly once. This verifies both loops and their boundary terms in lines 256–305. [integrals.rs](src/integrals.rs:256)

### Overlap and kinetic energy

Fourier integration gives $\int e^{-p(x-P)^2}e^{-ikx}dx=\sqrt{\pi/p}\,e^{-k^2/(4p)-ikP}$. Differentiating at fixed $k$ multiplies this by $(-ik)^t$. Multiplying the three axis sums $\sqrt{\pi/p}\,e^{-k^2/(4p)-ikP}\sum_t E_t(-ik)^t$ gives `prim_overlap_unnorm` exactly. Lines 313–315 restore the original norms. The AO contractions multiply by real coefficients, and the nuclear wrapper multiplies the positive kernel by $-Z$. [integrals.rs overlap](src/integrals.rs:313) · [contractions](src/integrals.rs:187)

Let $G_{\ell}$ here include the plane wave and omit normalization. For cyclic $(i,j,k)$, differentiating the polynomial, Gaussian and plane wave separately gives
$$
 \Pi_i G_\ell=[A_i(C)-k_{C,i}]G_\ell-i\ell_iG_{\ell-e_i}
 +2ia_iG_{\ell+e_i}+\tfrac12 B_jG_{\ell+e_k}
 -\tfrac12 B_kG_{\ell+e_j},\quad \mathbf A(C)=\tfrac12\mathbf B\times(C-O).
$$
These are the five slots at lines 388–425. The constant cancels for a London center and survives in common-origin Gaussian mode. Integration by parts has zero surface term and gives $\tfrac12\sum_i\langle\Pi_i a|\Pi_i b\rangle$; lines 359–368 conjugate the bra coefficient and use **unrenormalized** shifted primitives, then multiply by $N_aN_b$ once. Expanding the square returns $-\nabla^2/2+\mathbf B\cdot\mathbf L_O/2+|\mathbf B\times(\mathbf r-O)|^2/8$. At one center an isotropic normalized $s$ function has $T=3a/2+B^2/(16a)$, and $p_x\pm i p_y$ split by $B_z$. These checks also give the signs of the orbital Zeeman and diamagnetic terms. [integrals.rs](src/integrals.rs:350) · [Lange et al., Eqs. 2–3](paperbin/lange-2012-paramagnetic-bonding-science-337-327.txt:93)

Gauge cancellation is exact algebraically. There is a finite-coordinate limit in the stored wavevectors. For $\mathbf B=(0,0,2)$, $A=(0,0,0)$, $B_{\rm center}=(1,0,0)$, and $O=(2^{54},0,0)$, both stored $k_y$ round to $-2^{54}$. Their exact difference is 1. For normalized $s$ orbitals of exponent 1 the computed overlap becomes $e^{-1/2}$ instead of $e^{-5/8}$. For matched London primitives the pair wavevector can be formed from the center difference directly. [basis.rs](src/basis.rs:78) · [integrals.rs](src/integrals.rs:319)

### Isotropic nuclear attraction and electron repulsion

Complete the square with $P'=P-ik_1/(2p)$ and $Q'=Q-ik_2/(2q)$. Below, $D\cdot D$ is the **bilinear** square. Define $R^n$ by applying center derivatives to the seeds in this table, holding the wavevectors and exponents fixed. The real Gaussian product damping stays in $E$.

| integral | $D$ | $\lambda$ | seed $R^n_{\mathbf0}$ |
|---|---|---:|---|
| $1/r_C$ | $P'-C$ | $p$ | $\frac{2\pi}{p}e^{-k_1^2/(4p)-ik_1\cdot P}(-2p)^n F_n(pD\cdot D)$ |
| $1/r_{12}$ | $P'-Q'$ | $pq/(p+q)$ | $\frac{2\pi^{5/2}}{pq\sqrt{p+q}}e^{-k_1^2/(4p)-k_2^2/(4q)-i(k_1\cdot P+k_2\cdot Q)}(-2\lambda)^n F_n(\lambda D\cdot D)$ |

The prefactors follow from $1/r=(2/\sqrt\pi)\int_0^\infty e^{-u^2r^2}du$ and Gaussian integration. For example the one-electron substitution $s=u/\sqrt{p+u^2}$ leaves $(2\pi/p)\int_0^1 e^{-pD^2s^2}ds$. For two electrons, integrating out their common center gives exponent $\lambda$ for the difference coordinate and a factor $(\pi/(p+q))^{3/2}$, then the same substitution gives the second row. The code subtracts `shift` from the exponent before multiplying the scaled Boys values. In the negative-real regime the combined **real** exponent is $-p|P-C|^2$ for one electron and $-\lambda|P-Q|^2-|k_1+k_2|^2/[4(p+q)]$ for two. These identities also supply cancellation-free alternatives to subtracting two large exponents. [1e seed](src/integrals.rs:465) · [2e seed and ssss path](src/integrals.rs:722) · [Tellgren et al., Eqs. 6–16](paperbin/tellgren-2008-nonperturbative-london-orbitals-jcp-129-154114.txt:159)

For one Cartesian coordinate, write $a$ and $b$ for its $P$- and $Q$-derivative orders. Using $F_n'=-F_{n+1}$, $\partial_P D=1$ and $\partial_Q D=-1$ gives
$$
\begin{aligned}
 R^n_{a+1,b}&=-\mathrm i k_1 R^n_{ab}+D R^{n+1}_{ab}
               +a R^{n+1}_{a-1,b}-b R^{n+1}_{a,b-1},\\
 R^n_{a,b+1}&=-\mathrm i k_2 R^n_{ab}-D R^{n+1}_{ab}
               -a R^{n+1}_{a-1,b}+b R^{n+1}_{a,b-1}.
\end{aligned}
$$
The source builds all the first-center derivatives of an axis while the second-center order is zero, so the $-b$ term in the first row vanishes. The second row needs both its $-a$ and $+b$ terms. The one-electron recurrence is the first row at $b=0$.

| direction | first-center increment | second-center increment |
|---|---|---|
| $x$, $(t,\tau)$ | lines 799–810: $-ik_{1x},+D_x,+t$ | 812–826: $-ik_{2x},-D_x,-t,+\tau$ |
| $y$, $(u,\nu)$ | 834–845: $-ik_{1y},+D_y,+u$ | 849–864: $-ik_{2y},-D_y,-u,+\nu$ |
| $z$, $(v,\phi)$ | 874–885: $-ik_{1z},+D_z,+v$ | 889–904: $-ik_{2z},-D_z,-v,+\phi$ |

The strides in 782–784 and 912–930 both order the indices $(t,\tau,u,\nu,v,\phi)$. Each axis leaves enough Boys orders for all later increments. After completing $x$, every stored $x$ pair is available through at least the total remaining $y,z$ order; after $y$, every $x,y$ pair is available through the remaining $z$ order. The one-electron loops at 500–552 obey the same invariant. Contracting the $n=0$ slice with the $E$ coefficients therefore introduces no additional parity sign. [1e recursion](src/integrals.rs:500) · [2e recursion](src/integrals.rs:796)

**Loss of digits in the Hermite reconstruction.** Take normalized primitives of exponent 1 at $(\mp1/2,0,0)$, both with Cartesian powers $(0,3,0)$, $O=C=0$, and $\mathbf B=(0,0,2k)$. The product contains $y^6 e^{-iky}$. A reference independent of the Hermite recurrence is
$$
 I(k)=-N_{030}^2\,\pi e^{-1/2}\frac{d^6}{dk^6}\,{}_1F_1(1;3/2;-k^2/8),
 \qquad N_{030}^2=(2/\pi)^{3/2}\,64/15.
$$
The minus sign is $i^6$. Using the revised Boys seed, for $k=64$ the binary64 recurrence gives about $-1.75\times10^{-11}$ versus $-2.99298551379\times10^{-10}$ (94% relative error). For $k=140$, it gives about $-4.54\times10^{-9}$ versus $-5.65514360636\times10^{-13}$. The latter has $z=-2450$, far from the continued-fraction pole near $-36.69$. Repeated differences of much larger terms and the final Cartesian contraction amplify small absolute errors. These are supported angular momenta at fields of 128 and 280 atomic units. At the starting commit the same recurrence with the old quadrature seed even reversed the sign at $k=100$. [integrals.rs](src/integrals.rs:516)

### Anisotropic Laplace integrals

For each axis the one-electron Gaussian integral, after the Hermite product coefficient is removed, is
$$
 b=\sqrt{\frac{\pi}{p+u^2}}\exp[-k_1^2/(4p)-ik_1P-\gamma D^2],
 \quad \gamma=\frac{pu^2}{p+u^2},\quad D=P'-C.
$$
Writing $\partial_P^t b=bH_t$ gives $H_0=1$, $H_1=\Phi_P=-ik_1-2\gamma D$, and $H_{t+1}=\Phi_P H_t-2\gamma tH_{t-1}$. This verifies the denominator and every polynomial coefficient in 650–672. [integrals.rs](src/integrals.rs:648)

For two electrons the quadratic form in each pair of coordinates has diagonal $(p+u^2,q+u^2)$ and off-diagonal $-u^2$. Its determinant is $d=pq+(p+q)u^2$. Thus
$$
 b=\frac{\pi}{\sqrt d}\exp[-k_1^2/(4p)-k_2^2/(4q)-i(k_1P+k_2Q)-\gamma D^2],
 \quad\gamma=pqu^2/d,\quad D=P'-Q'.
$$
Now $\Phi_Q=-ik_2+2\gamma D$. The second logarithmic derivatives are $\partial_P\Phi_P=\partial_Q\Phi_Q=-2\gamma$ and $\partial_Q\Phi_P=\partial_P\Phi_Q=+2\gamma$. Hence
$$
 H_{t+1,0}=\Phi_P H_{t,0}-2\gamma tH_{t-1,0},\qquad
 H_{t,\tau+1}=\Phi_Q H_{t,\tau}+2\gamma tH_{t-1,\tau}-2\gamma\tau H_{t,\tau-1}.
$$
In particular $H_{1,1}=\Phi_P\Phi_Q+2\gamma$. This verifies the bivariate signs and reuse of the table. Both routines use $u=\sqrt{s}\,\xi/\sqrt{1-\xi^2}$ with $du/d\xi=\sqrt{s}(1-\xi^2)^{-3/2}$ and multiply the result by $2/\sqrt\pi$ once. The geometric mean $s$ uses the three $p$ values in 1e and the three $pq/(p+q)$ values in 2e. These are exact integral representations. Each executable rule uses 6 panels of 16 points. [1e map](src/integrals.rs:630) · [2e map and recurrence](src/integrals.rs:989)

**Accuracy at transverse-to-longitudinal ratio 1000.** Use normalized $s$ primitives of exponents $(1000,1000,1)$ and zero field. In 1e both orbitals are at the origin and the nucleus is $(R,0,0)$, evaluating the positive $1/r$ kernel. In 2e use $(aa|cc)$ with $a$ at the origin and $c$ at $(R,0,0)$. Neither has overlap damping between the two charge centers. For a normalized Gaussian charge with effective exponents $(A,A,C)$, the substitution $u=\sqrt C\,s/\sqrt{1-s^2}$ independently gives, with $d(s)=A+(C-A)s^2$,
$$
 V(R)=\frac{2A\sqrt C}{\sqrt\pi}\int_0^1
 \frac{\exp[-R^2ACs^2/d(s)]}{d(s)}\,ds .
$$
For 1e $(A,C)=(2000,2)$, and for 2e convolution of the two densities gives $(1000,1)$. At $R=0$ the reference is also elementary, $2\sqrt{C/\pi}\,\operatorname{atanh}\sqrt{1-C/A}/\sqrt{1-C/A}$. For displaced centers I evaluated the last integral at 42 decimal digits.

| kernel | transverse $R$ in bohr | six-panel binary64 | reference | relative error magnitude |
|---|---:|---:|---:|---:|
| 1e | 0 | 6.620606193489609 | 6.620606193489611 | $3.9\times10^{-16}$ |
| 1e | 3 | 0.328968386709673 | 0.328968386882064 | $5.24\times10^{-10}$ |
| 1e | 10 | 0.0998066856089373 | 0.0998758195266847 | $6.92\times10^{-4}$ |
| 2e | 0 | 4.681475534982158 | 4.681475534982160 | $4.2\times10^{-16}$ |
| 2e | 3 | 0.325035317855761 | 0.325035317856699 | $2.89\times10^{-12}$ |
| 2e | 10 | 0.0997617032922621 | 0.0997530001780595 | $8.72\times10^{-5}$ |

At large separation the important part of the integrand moves toward $\xi=0$ on scale $1/(R\sqrt{s_{\rm ref}})$. The absolute errors at 10 bohr are $6.91\times10^{-5}$ and $8.70\times10^{-6}$ hartree for unit charges. The source test at lines 1070–1094 uses isotropic exponents, nearby centers and a modest field. Its agreement is a check of the formulas; the displaced examples exercise a different quadrature scale. [integrals.rs test](src/integrals.rs:1070)

The public primitive interface also admits angular inputs larger than the scratch arrays support. For example an anisotropic pair with powers $(5,0,0)$ and $(4,0,0)$ requests `h_mat[9][0]` from a $9\times9$ array in 2e. The isotropic and overlap routines have separate 16-element per-axis $E$ buffers and 24/32-element 1e/2e Boys buffers. All embedded $s,p,d,f$ shells fit, including the shifts in the kinetic calculation. [integrals.rs](src/integrals.rs:999)

### ERI symmetry and Cauchy Schwarz screening

With $\rho_{ab}=\phi_a^*\phi_b$, swapping electron coordinates preserves $(ab|cd)$, and complex conjugation reverses **both** orbital pairs. Thus the four destinations in lines 169–172 receive $(ab|cd)$, $(cd|ab)$, $(ba|dc)$, $(dc|ba)$ with values $v,v,v^*,v^*$. Lexicographic minimization selects exactly one representative per orbit. If conjugation fixes a quartet, its exact value is real. The fill will keep the last conjugated roundoff imaginary part if destinations coincide. The 1e upper-triangle fill has the correct conjugation too. [integrals.rs](src/integrals.rs:93) · [ERI fill](src/integrals.rs:126)

In the positive Coulomb inner product $\langle f,g\rangle_C=\iint f^*(1)g(2)/r_{12}$, $(ab|cd)=\langle\rho_{ba},\rho_{cd}\rangle_C$ and $\|\rho_{ba}\|_C^2=(ab|ba)$. Thus $|(ab|cd)|\le Q_{ab}Q_{cd}$. Line 111 computes exactly the required quartet. Lines 117–123 use a debug-only tolerance and clamp its computed real part before taking the square root. **Line 136 discards all partners on $Q_{ab}<T$ alone.** A normalized AO can have $Q_{cc}>1$; then this shortcut can discard an integral larger than $T$. [integrals.rs](src/integrals.rs:106)

An exact example at the usual $T=10^{-13}$ uses three normalized isotropic $s$ orbitals $a,b,c$ in that index order, with common exponent $\alpha=4\pi$, zero field and $c$ at the midpoint of $a,b$. Write $s=e^{-\alpha R^2/2}=3T/8$, or $R=2.21814905195$ bohr. Then $\rho_{ab}=s\rho_{cc}$, $(cc|cc)=2\sqrt{\alpha/\pi}=4$, $Q_{cc}=2$, and $Q_{ab}=2s=3T/4$. The canonical quartet $(0,1,2,2)$ is skipped with all symmetry images, although $(ab|cc)=4s=3T/2$. Reordering the AOs with $c$ first even changes which pair the shortcut examines. The product test at line 143 is sufficient. A safe early exit can use $Q_{ab}\max_{cd}Q_{cd}<T$. This is an exact screening defect independent of Boys or quadrature error. [integrals.rs](src/integrals.rs:133)

## Complex Hartree Fock

With spinor coefficients $C_{\mu s,i}$ the density is $P^{st}_{\mu\nu}=\sum_i C_{\mu s,i} C^*_{\nu t,i}$. Thus `build_density` gives $wC_{\rm occ}C_{\rm occ}^\dagger$, $\operatorname{Tr}(PS)=wN_{\rm occ}$ and $\operatorname{Tr}(Ph)=w\sum_i(C^\dagger hC)_{ii}$. Lines 350–358 contract the axes in this trace order. The canonical orthogonalizer retains $s_k>\text{thresh}$, and $X=U_{\rm kept}s_{\rm kept}^{-1/2}$ gives $X^\dagger SX=I$. Diagonalizing the Hermitian part of $X^\dagger FX$ followed by $C=XU$ is the correct projected generalized eigenproblem. [scf.rs orthogonalization](src/scf.rs:92) · [density](src/scf.rs:278)

**Coulomb and exchange.** Expanding the direct charge at coordinate 2 gives $\sum_{\lambda\sigma}\phi_\lambda^*(2)\phi_\sigma(2)P_{\sigma\lambda}$. Expanding the exchange density kernel with ket spin $s$ at coordinate 1 and conjugated spin $t$ at coordinate 2 gives $\sum_{\lambda\sigma}\phi_\lambda(1)\phi_\sigma^*(2)P^{st}_{\lambda\sigma}$. Therefore the code needs these two different index orders:
$$
 J_{\mu\nu}[P]=\sum_{\lambda\sigma}(\mu\nu|\lambda\sigma)P_{\sigma\lambda},
 \qquad K_{\mu\nu}[P]=\sum_{\lambda\sigma}(\mu\lambda|\sigma\nu)P_{\lambda\sigma}.
$$
Lines 332–338 do just that, including the two independent reads of `p`. The variation of the Slater-determinant energy yields $G^{st}=\delta_{st}J[P^{\alpha\alpha}+P^{\beta\beta}]-K[P^{st}]$. Although $P^{\alpha\beta}$ may be non-Hermitian, $K[P]^\dagger=K[P^\dagger]$ by the ERI symmetries. The four assignments at 737–741 respect this identity. For example the occupied spinor $(|\mu,\alpha\rangle+i|\nu,\beta\rangle)/\sqrt2$ in an orthonormal AO basis has $P^{\alpha\beta}_{\mu\nu}=-i/2$ and $P^{\alpha\beta}_{\nu\mu}=0$ for $\mu\ne\nu$. Its upper-right exchange is $+i(a\mu|\nu b)/2$ in Fock element $ab$. Using the conjugate of the transposed entry of this spin block would lose the term. The actual implementation retains it. RHF's $P$ includes a factor 2, hence $G=J-K/2$; in UHF each spin gets $J_{\rm tot}-K_\sigma$. All three energy expressions use the right two-body factor $1/2$. [scf.rs J and K](src/scf.rs:318) · [RHF](src/scf.rs:384) · [UHF](src/scf.rs:567) · [GHF](src/scf.rs:724)

**Spin Zeeman and spin expectations.** For an electron in atomic units, $H_Z=(g_s/2)\mathbf B\cdot\mathbf S=(g_s/4)\mathbf B\cdot\boldsymbol\sigma$. In field-aligned UHF/FCI labels the shifts are $\pm g_s|\mathbf B|/4$ per electron. Spin-down is lower for positive $g_s$. A shift by $c$ in a nonorthogonal AO basis requires $cS$, as at UHF lines 573–574. The energy shift $g_s|\mathbf B|(N_\alpha-N_\beta)/4$ is counted once. For negative laboratory $B_z$, the UHF field-aligned $\alpha$ corresponds to laboratory spin down. In the fixed laboratory frame GHF uses diagonal $\pm B_z$ and off-diagonal $B_x\mp iB_y$, all multiplied by $g_s S/4$. Its eigenvalues reproduce the UHF splitting for any direction. The factor in the UHF docstring at line 450 and the Pauli-matrix formula at design line 58 are both twice the correct value. [scf.rs UHF](src/scf.rs:549) · [GHF](src/scf.rs:696) · [Stopkowicz et al., Eq. 1](paperbin/stopkowicz-2015-coupled-cluster-strong-magnetic-fields-1505.08045.txt:95)

Put $u=\operatorname{Tr}(P^{\alpha\beta}S)$; the reverse-block trace is $u^*$. Tracing $P$ with each Pauli operator gives $\langle S_x\rangle=\Re u$, $\langle S_y\rangle=-\Im u$, and $\langle S_z\rangle=\tfrac12\operatorname{Tr}[(P^{\alpha\alpha}-P^{\beta\beta})S]$. In particular $(1,i)/\sqrt2$ has $u=-i/2$ and $\langle S_y\rangle=+1/2$. Lines 788–799 return these signs. The UHF diagnostic at 642–650 is the usual determinant $\langle S^2\rangle=|M_s|(|M_s|+1)+N_{\min}-\|C_{\alpha,\rm occ}^\dagger S C_{\beta,\rm occ}\|_F^2$. The public field comment at line 71 describes a different observable, $L_z$. [scf.rs](src/scf.rs:784)

**DIIS.** Writing a retained-space density as $P=XP'X^\dagger$ gives $X^\dagger(FPS-SPF)X=[X^\dagger FX,P']$. The residual is anti-Hermitian. Lines 155–169 minimize the squared Frobenius norm of a real linear combination of residuals with unit coefficient sum, using $B_{ij}=\Re\operatorname{Tr}(e_i^\dagger e_j)$. The two $-1$ constraint signs and right-hand side $-1$ are consistent. The UHF form adds the two spin Gram matrices before solving once. Hermitization after extrapolation preserves the intended structure. These are the correct residuals and inner products for complex orbitals. [scf.rs DIIS](src/scf.rs:130) · [coupled DIIS](src/scf.rs:211) · [residual call sites](src/scf.rs:394)

**GHF returns the preceding energy.** Lines 743–744 evaluate $E[P_{\rm old}]$, lines 754–779 update the orbitals and density, and lines 801–810 return the old energy with the new spinor. If the loop exhausts during its first three steps, the reported spin can also belong to a damped density different from the orbital projector. For a concrete one-step case take one normalized $s$ AO of exponent $\pi/4$, one electron, $g_s=2$, $\mathbf B=(0,0,1)$, `max_iter=1` and `damping=0`. Then $(11|11)=1$. Write the density as $(I+\mathbf n\cdot\boldsymbol\sigma)/2$. The artificial seed at 709–717 gives $\mathbf n_0$ antiparallel to $(0.015\cos1,0.015\sin2,0.5)$. Exchange makes the next Fock spin part $(\hat{\mathbf z}-\mathbf n_0)\cdot\boldsymbol\sigma/2$. Measured from the common spatial $h_{11}$, the returned energy is $-0.499748471539$, while the returned normalized orbital has energy $-0.499937113930$. Self-interaction cancels in each pure-state energy. At convergence the lag is usually small, but the returned quantities should be evaluated on the same state. With `max_iter=0` the returned electronic energy is identically zero regardless of the seed orbital energy. Also, GHF without DIIS assigns `err_norm=0` at line 751, so its advertised residual gate is vacuous. RHF and UHF compute the norm on that branch. [scf.rs](src/scf.rs:743)

**Other SCF options and state consistency.** `level_shift` is declared and defaulted at lines 22 and 34 and has no use in the solver. Setting it to 1 and setting it to 0 execute identical arithmetic. UHF tries a warm density if supplied, the core guess, and two fixed perturbations. Line 527 prioritizes converged results and then lower energy subject to a $10^{-9}$ tie tolerance. This is a search over seeds without a global-minimum or state-overlap guarantee. RHF/UHF recompute energy from the final stored density, but if either exhausts its iteration budget during active damping its returned orbitals describe `new_p` while its returned density and energy describe the mixture. UHF with zero iterations additionally returns zero MO coefficient matrices. [scf.rs options](src/scf.rs:17) · [seed selection](src/scf.rs:481) · [damping](src/scf.rs:620)

## Full configuration interaction

**Integrals and strings.** With $\psi_p=\sum_a\phi_a C_{ap}$, the one-body matrices are $C^\dagger hC,C^\dagger TC$. The four ERI factors are $C^*_{ap}C_{bq}C^*_{cr}C_{ds}$. Lines 76–90, 92–112, 114–133 and 135–149 apply these in that order, carrying packed trailing indices $bcd,cd,d$ and finally $s$. The scalar accessors use row-major indexing even though the source one-electron matrices are nalgebra matrices; the explicit $(p,q)$ copies are correct. The determinant Hilbert space assumes $C^\dagger SC=I$. The public optional input is accepted unchecked. A supplied one-orbital $S=1,C=2,h=-1$ yields a one-electron energy $-4$ for an orbital whose normalized energy is $-1$. This is a caller precondition on the optional coefficients. The default now diagonalizes the projected core Hamiltonian in the canonically orthogonalized space, preserving orthonormality and its span. [fci.rs](src/fci.rs:61) · [solver input](src/fci.rs:247)

Combinations are sorted masks, so the binary searches return the correct string index. Removing occupied $q$ contributes $(-1)^{\#I_{<q}}$; creating $p$ in $I\setminus\{q\}$ contributes $(-1)^{\#(I\setminus\{q\})_{<p}}$. Lines 207–228 use these masks in that order. The occupied $p=q$ entry has sign $+1$, an occupied distinct destination is excluded, and the vacuum string has an empty excitation list. For example $E_{20}|0,1\rangle=-|1,2\rangle$. Each spin excitation has even fermionic parity, so splitting a determinant into an ordered $\alpha$ string and $\beta$ string introduces no inter-string sign for these operators. [fci.rs](src/fci.rs:168)

**Normal ordering and diagonal.** Define $E_{pq}^s=a^\dagger_{ps}a_{qs}$. Anticommutation gives
$$
 E_{pq}^\sigma E_{rs}^\tau
 =\delta_{\sigma\tau}\delta_{qr}E_{ps}^\sigma+
 a^\dagger_{p\sigma}a^\dagger_{r\tau}a_{s\tau}a_{q\sigma}.
$$
Therefore $k_{pq}=h_{pq}-\tfrac12\sum_r(pr|rq)$ makes
$$
 H=\sum_{pq\sigma}k_{pq}E^\sigma_{pq}
 +\tfrac12\sum_{pqrs\sigma\tau}(pq|rs)E^\sigma_{pq}E^\tau_{rs}
$$
the spatial electronic Hamiltonian. Lines 291–299 use exactly this contraction. Lines 308–338 add $h_{pp}$ per occupied spin, $(pp|pp)$ once for double occupancy, $J_{pq}-K_{pq}$ for equal spins with $p<q$, and $J_{pq}$ for each opposite-spin pair with $p<q$. Here $J_{pq}=(pp|qq)$, $K_{pq}=(pq|qp)$ are real. This is the exact determinant diagonal for the supplied tensor before the small alpha-only cutoff below. Field-aligned spin Zeeman and nuclear repulsion are determinant-independent scalars added to the eigenvalues. [fci.rs](src/fci.rs:287)

**Exact adjoint order.** The destination string in the source is the final bra $I$. Take a stored transition $E_{e.p,e.q}|I\rangle=s_1|M\rangle$, followed by $E_{f.p,f.q}|M\rangle=s_2|K\rangle$. The adjoint of the walked product gives
$$
 \langle I|E_{e.q,e.p}E_{f.q,f.p}|K\rangle=s_1s_2
$$
for this path through $M$ (equivalently insert $|M\rangle\langle M|$). Thus the **first stored entry supplies the left operator**, and the second supplies the right operator. Both pairs must be reversed individually. The coefficient is $(e.q\,e.p|f.q\,f.p)$ with no further conjugation of the ERI. For example a bra electron in 0 can be walked $0\to1\to2$; the resulting forward ket matrix element is $\langle0|E_{01}E_{12}|2\rangle=1$. Interchanging those two operators gives zero. This distinguishes the ordering even in a one-electron sector.

| contribution | source lines | result in the output row |
|---|---|---|
| $\alpha$ one-body | 412–421 | $s_1 k_{e.q,e.p} C_{M,I_\beta}$ |
| $\alpha\alpha$ | 424–441 | $\tfrac12s_1s_2(e.q\,e.p\mid f.q\,f.p)C_{K,I_\beta}$ |
| $\beta$ one-body and $\beta\beta$ | 444–463 | identical order with $I_\alpha$ fixed and the beta index gathered |
| mixed $\alpha\beta$ | 485–502 | $s_a s_b(e_a.q\,e_a.p\mid e_b.q\,e_b.p) C_{M_a,M_b}$; the two commuting spin orders and pair-swap symmetry cancel the factor $1/2$ |
| `include_2e=false` | 374–394 | plain $T_{e.q,e.p}$ singles in each spin and an early return; no $k$ correction or ERI contribution |

The dense and Davidson paths take $\Re\sum_I C_I^*(TC)_I$ for the kinetic expectation and use $E_{\rm spatial}-\langle T\rangle+E_{nn}$ for electrostatics. Thus `ground_kinetic_mag` includes orbital Zeeman and diamagnetism; the separately reported spin Zeeman must be added to compare to Lange's Eq. 2 definition of total kinetic energy including spin. The sum of the two reported components plus spin Zeeman recovers the reported total. [fci.rs sigma](src/fci.rs:362) · [dense observables](src/fci.rs:531) · [iterative observables](src/fci.rs:686)

**A real asymmetry in the pure-spin terms.** Line 433 skips an $\alpha\alpha$ path when $|\tfrac12(pq|rs)|<10^{-16}$. The beta loop takes the same-sized term and `k_mo` always includes its correction. For one MO, $h=0$, $(11|11)=10^{-16}$, and zero field, one $\alpha$ electron therefore receives $-5\times10^{-17}$ of spurious electron repulsion, while one $\beta$ electron receives exactly zero. Each omitted path is small. Exact spin interchange and exact one-electron cancellation are lost algebraically. [fci.rs](src/fci.rs:432)

**Two Davidson failures above 600 determinants.**

1. For $m=25,N_\alpha=N_\beta=1$, there are 625 determinants. Request 13 roots. Line 564 caps the seed space at 12, and the first sweep accesses `ord[12]` at line 615. It panics before the subspace can grow. This case does not depend on the integral values. [fci.rs](src/fci.rs:564)
2. In the same-size space, request **one** root and supply $S=C=I$, zero ERIs, field and nuclear energy, and a one-body matrix with a zero $23\times23$ block and a disjoint $\left(\begin{smallmatrix}1&2\\2&1\end{smallmatrix}\right)$ block. This is a noninteracting test Hamiltonian for the solver. The lowest determinant diagonals have both electrons in the first 23 orbitals. The entire initial subspace, including the complex perturbation over eight extra determinants, is confined there. $H=0$ on that subspace, so every residual vanishes on iteration 1 and the code returns `converged=true` with ground energy 0. The last block has a one-body eigenvalue $-1$, which both spins can occupy. The exact ground energy is **$-2$ hartree**. The new default core-orbital rotation would expose this particular state if `c_mo_opt=None`. Supplying $C=I$ is an ordinary supported choice. [fci.rs seeds](src/fci.rs:569) · [stopping condition](src/fci.rs:655)

The same problem can arise with **diagonal core orbitals**. Set $h=\operatorname{diag}(0,\ldots,0,1,1.2)$ in 25 orbitals and take the model ERIs $(pq|rs)=4\delta_{pq}\delta_{rs}+M_{pq}M_{rs}$, with $M_{23,24}=M_{24,23}=2$ (zero-based indices) and all other entries zero. This tensor has the ERI symmetries and is positive semidefinite as a Coulomb Gram matrix. In the $(1,1)$ sector the pair operator is $4I+M\otimes M$, also positive semidefinite. All low-orbital seed states are exact eigenvectors of energy 4. The hidden block on $|23_\alpha23_\beta\rangle,|24_\alpha24_\beta\rangle$ is $\left(\begin{smallmatrix}6&4\\4&6.4\end{smallmatrix}\right)$ with lowest eigenvalue $6.2-\sqrt{16.04}\simeq2.1950$. The other hidden block has lowest eigenvalue 2.2. Thus 4 is a wrong ground energy even in the eigenbasis of $h$. This is an algebraic solver counterexample; it requires no claim that the model ERIs come from a particular molecule. A small residual certifies proximity to some eigenvalue. Establishing the lowest root also requires access to competing invariant sectors.

For small spaces lines 513–528 construct columns with unit vectors, Hermitize and diagonalize. In larger spaces lines 594–638 use $V^\dagger HV$, complex inner products and residual $H\psi-\theta\psi$. The correction $-r/(\mathrm{diag}-\theta)$ has the correct sign, and 660–682 restart on retained Ritz vectors then orthogonalize corrections. The residual tolerance is $10^{-9}$, with at most 160 iterations and a convergence flag. The unit test at 745–805 uses three H atoms in 6-31G, six spatial functions and at most $\binom62\cdot6=90$ determinants, so its orbital-rotation check exercises the dense branch. The second portion at 807–818 compares GHF and RHF at one field only. The public function calls the transformation before validating dimensions. A supplied matrix with zero MO columns reaches a zero-size parallel chunk, and $m=121$ hits the 120-orbital assertion. [fci.rs](src/fci.rs:96) · [bitmask assertion](src/fci.rs:168) · [tests](src/fci.rs:745)

## Claims in the design document

| design lines | verification against the code and the references |
|---|---|
| 5–18 | The atomic field conversion and the nonrelativistic London Hamiltonian are consistent. Exactness applies to the analytic integral representations. The computed Coulomb values have the errors quantified above. The three SCF variants and spatial FCI exist. CISD, explicit stability analysis, overlap-selected SCF occupations and an NEB saddle driver are described beyond the functionality exposed by these solvers. A finite collection of SCF guesses gives no proof of the global ground state. |
| 24–40 | The actual field has a `london` selector, the primitive stores `exponents: [f64; 3]`, and a contracted AO stores an atom index, label and a list of weighted primitives that can have different angular powers. The tabulated and $z$-aligned anisotropic builders are distinct. The spherical attribution to Stopkowicz in `basis.rs` conflicts with the paper's explicit Cartesian convention. |
| 42–53 | The allocating `boys_complex_vec` takes two arguments; the caller-supplied output buffer belongs to `boys_scaled_into`. The implemented seams are 2.5, 30, 36 and top-order-dependent guards. There is a left continued fraction with upward scaled recursion and there is no Miller backend. Left quadrature uses uniform-width panels on a truncated interval. The fourfold dense ERI store and pair-product bound exist. The separate pair-only prune invalidates the claimed screening guarantee, and the code still allocates $16n^4$ bytes for ERIs even when many quartets are screened. There is no sparse/direct/Cholesky execution branch in `compute_molecular_integrals`. |
| 54–62 | GHF's Pauli coefficient is $g_s/4$. Pulay uses a Lagrange multiplier, so the constrained solution has $Bc=\lambda\mathbf1$, with $\mathbf1^Tc=1$. Setting $Bc=0$ in general would require a vanishing residual combination. FCI asserts $m\le120$, caps the iterative subspace at 48 and holds both $V$ and $HV$. Its diagonal has the advertised Slater–Condon meaning. |
| 64–69 | The displayed lowest-Landau transverse mode has unit norm by the substitution $v=\rho^2/(2\rho_B^2)$ and $\int_0^\infty v^m e^{-v}dv=m!$. The current chain interface specifies a finite longitudinal box; the kinetic operator source builds a finite-difference matrix. The periodic Bloch, Kohn–Sham and FFT claims do not describe this path. The separate monopole module exposes a regulated Dirac solver. Imaginary radial exponent indicates failure of **essential** self-adjointness of the minimal point-source operator; choosing a self-adjoint extension is a separate issue. These observations concern the document's scope, not numerical validation of those solvers. |
| 73–82 | The anisotropic ERI primitive actually uses 96 quadrature points. For $n$ AOs and $m$ MOs the four quarter transforms cost $\Theta(n^4 m+n^3 m^2+n^2 m^3+n m^4)$ for generic dense coefficients. The first intermediate contains $mn^3$ complex numbers. The quoted $4nm^4$ work and $32m^4$ bytes of transformation workspace assume comparable dimensions. One sigma application loops over products of excitation-list lengths, with $L_s=N_s(m-N_s+1)$, giving work of order $N_{\rm det}(L_\alpha^2+L_\beta^2+L_\alpha L_\beta+L_\alpha+L_\beta)$ before numerical skips. The quoted scaling omits the second power of occupation in the general case. For $m=69,(2,1)$ there are exactly 161,874 determinants. The documented 92 and 138 Cartesian functions for two and three H atoms also disagree with this revision's `un-aug-cc-pVTZ` tables (54 and 81). Wall times are outside a no-build source review. |
| 86–102 | The prohibition on negative-real upward recursion and the assertion of unconditional downward stability misstate the actual conditioning. In the scaled left recurrence there is no exponentially large $e^{-z}$ to subtract. The tests use neither a 128-bit independent oracle nor derivative tests across every boundary. The Schwarz assertions use debug-only $10^{-10}$ imaginary and $-10^{-12}$ real tolerances. For exact integrals, absolute-value screening is gauge-origin invariant even if the bound is wrong; the damage is uncontrolled omission. A finite spin sector, finite basis, thresholded overlap space and selected Davidson seed space bound any benchmark claim. The default overlap cutoff is indeed $10^{-8}$. |
| 103–105 | The classical force on a positive bare nucleus is $+Z\,\mathbf v\times\mathbf B$. The minus sign in the design's written force reverses it. For $B_z>0$ and velocity along $+x$ the force points along $-y$. The separate nuclear Lorentz tensor has $\Omega_{xy}=+ZB_z$ and $\Omega_{yx}=-ZB_z$, giving this force when applied to velocity. The sign of $i\omega$ in a mode equation also depends on the chosen Fourier convention. |

The 2008 Tellgren paper supplies the Fourier overlap and complex-center Hermite derivatives. Lange's Eq. 2 fixes the sign and spin content of its kinetic-energy observable, and its calculation uses uncontracted Cartesian London Gaussians. Stopkowicz describes reduced ERI permutation symmetry and explicitly identifies the uncontracted Cartesian basis in its applications. These establish operator and basis conventions. Quantitative molecular benchmark agreement would additionally require matched geometry, field, spin sector, basis and a converged state. [DESIGN.md](DESIGN.md:42) · [Tellgren et al.](paperbin/tellgren-2008-nonperturbative-london-orbitals-jcp-129-154114.txt:159) · [Lange et al.](paperbin/lange-2012-paramagnetic-bonding-science-337-327.txt:189) · [Stopkowicz et al.](https://arxiv.org/html/1505.08045) · [chain discretization](src/landau.rs:270) · [nuclear Lorentz tensor](src/vibrations.rs:195)
