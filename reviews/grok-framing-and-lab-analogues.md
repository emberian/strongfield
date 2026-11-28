# Framing, cold neutron stars, laboratory paramagnetic bonds, and soliton magmatter

Independent notes on the framing in `sources/00-survey-2026-11-27.md` and `sources/04-claude-sf-and-untouched.md`, a laboratory design for perpendicular paramagnetic bonding, and a gauge-theory critique of regulated monopolium. `HORSESHIT.md` and `DESIGN.md` were not opened.

Status: Section 1 written. Sections 2–4 follow in later increments.

Arithmetic status: every derived number below is expanded from the quoted inputs. The local Python interpreter could not be started while this section was written (every shell call was rejected by the session hook). The expansions are the check. A script that repeats them is in Appendix A and is the authority once it has been run. Nothing here is a fit to a plot. A later Python pass reproduced the bond ratios in this section. The densities and the scale heights were not in that pass.

## 1. Where strong-field chemistry actually lives

The survey's scale is the right atomic unit, and it is applied to the wrong neutron-star temperature.

Hydrogen's atomic unit of magnetic field is the field at which the cyclotron energy equals one hartree and the magnetic length equals the Bohr radius. Medin & Lai write it as

\[
B_0 = \frac{m_e^2 e^3 c}{\hbar^3} = 2.3505 \times 10^9\,\mathrm{G} = 2.3505 \times 10^5\,\mathrm{T},
\]

with \(\hbar\omega_{Be} = 11.577\,B_{12}\,\mathrm{keV}\) (Medin & Lai, Phys. Rev. A 74, 062508, 2006, eq. 1; the same constant is in the condensation paper, arXiv:0708.3863). Lange, Tellgren, Hoffmann & Helgaker, Science 337, 327 (2012), use one atomic unit \(B_0 = 2.35 \times 10^5\,\mathrm{T}\) for the same quantity. That part of the framing is not in dispute. What the framing then does is assign every magnetic white dwarf to "too weak and too hot for perpendicular paramagnetic bonding" and every neutron star to "\(T \sim 10^5\)–\(10^7\,\mathrm{K}\), so \(k_B T\) eats \(D_e\)". The second assignment is a statement about young cooling curves. It is false for the coldest observed magnetized pulsars, and those pulsars sit at \(B \sim 10^{12}\,\mathrm{G}\), which is the field the chain calculations were written for.

### 1.1 Two chemistries, and which temperature each one cares about

There are two different binding mechanisms, and the survey's \(B_0\) sorts them cleanly.

Perpendicular paramagnetic bonding, in the sense of Lange et al. (2012), is an intermediate-field effect. The calculation is full CI in the un-aug-cc-pVTZ basis with London orbitals. The triplet \(\mathrm{H}_2\) state \(^3\Sigma_u^+(1\sigma_g 1\sigma_u^*)\) is unbound at zero field along the parallel direction and becomes bound when the bond is perpendicular to \(\mathbf{B}\), because the antibonding orbital picks up angular momentum and is stabilized by the orbital Zeeman term. Its united-atom limit is \(2p_{-1}\) for the perpendicular geometry and \(2p_0\) for the parallel geometry. The energy lowering is kinetic. Hartree–Fock finds the well and underestimates its depth. At the one field where they print a number, \(B = 2.25\,B_0\),

- \(R_e = 92\,\mathrm{pm}\),
- \(D_e = 38\,\mathrm{kJ\,mol^{-1}}\) with no zero-point energy,
- rotational barrier \(34\,\mathrm{kJ\,mol^{-1}}\), parallel saddle at \(241\,\mathrm{pm}\).

The singlet covalent ground state does the opposite: from \(0\) to \(2.25\,B_0\), \(R_e\) goes from \(74\) to \(56\,\mathrm{pm}\) and \(D_e\) from \(455\) to \(834\,\mathrm{kJ\,mol^{-1}}\), with a rotational barrier of \(239\,\mathrm{kJ\,mol^{-1}}\) at \(50\,\mathrm{pm}\). For \(\mathrm{He}_2\) in the singlet, the zero-field dispersion well is \(R_e = 297\,\mathrm{pm}\), \(D_e = 0.092\,\mathrm{kJ\,mol^{-1}}\); at \(B = 2.5\,B_0\) in the perpendicular orientation, \(R_e = 94\,\mathrm{pm}\), \(D_e = 31\,\mathrm{kJ\,mol^{-1}}\). These sentences were read from the author's PDF of the Science paper. The paper plots curves at \(0\), \(0.75\), \(1.50\), and \(2.25\,B_0\) and does not print \(D_e\) at the intermediate fields. A dissociation energy at \(0.4\,B_0\) is not a number from that paper.

Landau-chain binding, in the sense of Ruderman and of Medin & Lai, is the regime \(b = B/B_0 \gg 1\). Electrons sit in the ground Landau level, atoms are cylinders, and cohesion is computed along the field. That is a different Hamiltonian from Lange's. At \(B_{12} = 1\) one has \(b = 10^{12}/(2.3505 \times 10^9) = 425\). The cohesive energies there are tens of eV, not tens of kJ/mol.

A white-dwarf surface with \(B \lesssim 0.43\,B_0\) and \(T \ge 4000\,\mathrm{K}\) really is outside the published perpendicular-paramagnetic well. \(0.43 \times 2.3505 \times 10^5\,\mathrm{T} = 1.01 \times 10^5\,\mathrm{T} = 1.01 \times 10^9\,\mathrm{G}\). Lange's printed triplet well is at \(2.25\,B_0\), five times higher, and even there \(D_e = 38\,\mathrm{kJ\,mol^{-1}}\). At \(4000\,\mathrm{K}\),

\[
k_B T = (8.617333262145 \times 10^{-5}\,\mathrm{eV\,K^{-1}})(4000\,\mathrm{K}) = 0.3447\,\mathrm{eV}.
\]

With \(1\,\mathrm{eV} = 96.485\,\mathrm{kJ\,mol^{-1}}\), that is \(33.3\,\mathrm{kJ\,mol^{-1}}\), already comparable to the \(38\,\mathrm{kJ\,mol^{-1}}\) well, and the zero-point correction only makes the well shallower. The white-dwarf half of the framing survives. The neutron-star half is where the temperature was wrong.

### 1.2 The coldest magnetized neutron stars

Chemistry uses the local, unredshifted surface temperature. A redshifted bound \(T^\infty = T/\sqrt{1-2GM/Rc^2}\) is a smaller number. The two must not be substituted for each other.

**PSR J2144−3933.** Guillot et al., ApJ 874, 175 (2019), arXiv:1901.07998, report an HST non-detection of this isolated pulsar: period \(8.51\,\mathrm{s}\), characteristic age \(\sim 3 \times 10^8\,\mathrm{yr}\), dipole field \(1.9 \times 10^{12}\,\mathrm{G}\). The conservative unredshifted blackbody bound, spanning their range of distance, radius, and extinction, is

\[
T < 42{,}000\,\mathrm{K}.
\]

The bound is driven by the F125LP non-detection. Their Figure 3 shows that the hottest Planck spectrum allowed at \(E(B-V) = 0\) is \(31{,}950\,\mathrm{K}\), and at \(E(B-V) = 0.06\) is \(36{,}250\,\mathrm{K}\). The number \(42{,}000\,\mathrm{K}\) is the pessimistic envelope, not a measured temperature. It replaced the Tiengo et al. (2011) limit \(T < 2.3 \times 10^5\,\mathrm{K}\). The same non-detection limits vortex-creep heating to \(J < 10^{44}\,\mathrm{erg\,s}\).

A 2026 re-reduction exists and was only partly read. Potekhin and collaborators, A&A 708, A377 (2026), arXiv identifier in the journal path `aa58179-25`, "Contrasting neutron star heating mechanisms with Hubble Space Telescope observations", reprint Guillot's object in Table 1 as \(T_s^\infty < 0.3 \times 10^5\,\mathrm{K}\) after "recalibrations" of the J2144 and J2124 photometry, with \(\log_{10} B = 12.27\) and \(\log_{10}\tau = 8.43\). The column is explicitly the redshifted temperature. The methods paragraph that defines the recalibration was not read, so \(30{,}000\,\mathrm{K}\) is not adopted here as a new unredshifted limit. It is the same non-detection, quoted at infinity, and it is the same order as Guillot's local bound once a redshift factor \(1+z \sim 1.2\)–\(1.4\) is allowed for. For the ratios below, the local temperature used is Guillot's conservative ceiling, \(T < 42{,}000\,\mathrm{K}\). A tighter local ceiling would only strengthen the conclusion.

The dipole in the 2026 table is \(B = 10^{12.27}\,\mathrm{G} = 1.86 \times 10^{12}\,\mathrm{G}\) (\(10^{0.27} = 1.862\)). Relative to Medin & Lai's \(B_{12} = 1\) row this is a slightly stronger field, so that row is a conservative place to read the cohesive energy. \(b = 1.86 \times 10^{12}/(2.3505 \times 10^9) = 792\).

**PSR B0950+08.** Guillot et al. quote Pavlov et al. (2017) for a thermal detection at \(130{,}000\)–\(250{,}000\,\mathrm{K}\). The 2026 table, citing a later Abramkin et al. (2022) reduction that was not read, lists \(T_s^\infty = (0.6\)–\(1.2)\times 10^5\,\mathrm{K}\) and \(\log_{10} B = 11.38\), so \(B = 2.4 \times 10^{11}\,\mathrm{G}\). Either reduction is hotter than J2144 and a factor of about eight below the first Medin & Lai grid point. This is the object on which a harsh \(k_B T/D_e\) can still be true. No cohesive energy is extrapolated to \(B_{12} = 0.24\) in this note.

**PSR J0108−1431.** The 2026 table gives \(\log_{10} B = 11.36\) (\(B = 2.3 \times 10^{11}\,\mathrm{G}\)) and \(T_s^\infty < 0.6 \times 10^5\,\mathrm{K}\). Same remark: below the chain grid, cooler than B0950, not a \(10^{12}\,\mathrm{G}\) surface.

**Millisecond pulsars** in the same table (J0437−4715, \(\log_{10} B = 8.45\), \(T_s^\infty \approx 2.4 \times 10^5\,\mathrm{K}\)) are hot and magnetically ordinary. They are not counter-examples, and they are not supports, for strong-field chemistry.

The class "old isolated pulsars with \(B \sim 10^{11}\)–\(10^{13}\,\mathrm{G}\)" therefore contains at least one surface, J2144−3933, with a dipole of \(2 \times 10^{12}\,\mathrm{G}\) and a local temperature ceiling of \(4.2 \times 10^4\,\mathrm{K}\). The survey's window \(10^5\)–\(10^7\,\mathrm{K}\) describes B0950 and the young cooling track. It does not describe J2144.

### 1.3 \(k_B T/D_e\) at that ceiling

\[
k_B = 8.617333262145 \times 10^{-5}\,\mathrm{eV\,K^{-1}},
\]

\[
k_B \times 42{,}000\,\mathrm{K} = 3.619\,\mathrm{eV}, \qquad k_B \times 10^6\,\mathrm{K} = 86.17\,\mathrm{eV}.
\]

The ratio of those two thermal energies is \(86.17/3.619 = 23.8\). Any \(k_B T/D_e\) evaluated at \(10^6\,\mathrm{K}\) is twenty-four times harsher than the same ratio at J2144's ceiling. That factor is the whole of the correction. The binding energies it multiplies are the following, read from Medin & Lai.

Paper I (Phys. Rev. A 74, 062507, 2006; arXiv:astro-ph/0607166), energies per atom in eV, at \(B_{12} = 1\). The tables were read from the ar5iv HTML.

| species | atom | molecule (per atom) | spacing |
| --- | --- | --- | --- |
| H, H\(_2\) | \(-161.4\) | \(-201.1\) | \(0.25\,a_0\) |
| He, He\(_2\) | \(-603.5\) | \(-641.2\) | \(0.25\,a_0\) |
| C, C\(_2\) | \(-4341\) | \(-4351\) | \(0.53\,a_0\) |

So the dissociation energies \(D = N(E_1 - E_N/N)\) at \(N=2\) are

- \(\mathrm{H}_2\): \(2 \times 39.7 = 79.4\,\mathrm{eV}\),
- \(\mathrm{He}_2\): \(2 \times 37.7 = 75.4\,\mathrm{eV}\),
- \(\mathrm{C}_2\): \(2 \times 10 = 20\,\mathrm{eV}\).

Hartree–Fock comparators printed in the same papers: H\(_2\), H\(_3\), H\(_4\) per atom \(-184.3\), \(-188.7\), \(-185.0\,\mathrm{eV}\) at \(B_{12}=1\) (Lai et al.), and He, He\(_2\) per atom \(-575.5\), \(-601.2\,\mathrm{eV}\), so the HF dimer dissociation energy is \(2 \times 25.7 = 51.4\,\mathrm{eV}\). The H-atom HF energy is not in that paragraph, so no HF \(D_e(\mathrm{H}_2)\) is invented here. Absolute DFT \(|E|\) runs about ten percent deeper than HF. The authors say so.

Paper II (Phys. Rev. A 74, 062508, 2006; arXiv:astro-ph/0607277), infinite chains. Cohesion per atom \(Q_\infty = E_a - E_\infty\).

| chain | \(B_{12}\) | \(E_a\) (eV) | \(E_\infty\) (eV) | \(Q_\infty\) (eV) | spacing \(a/a_0\) |
| --- | --- | --- | --- | --- | --- |
| H | 1 | \(-161.4\) | \(-221.0\) | \(59.6\) | \(0.23\) |
| H | 10 | \(-309.5\) | \(-529.2\) | \(219.7\) | \(0.091\) |
| H | 100 | \(-540.3\) | \(-1253.0\) | \(712.7\) | \(0.037\) |
| He | 1 | \(-603.5\) | \(-662.4\) | \(58.9\) | \(0.28\) |
| C | 1 | \(-4341\) | \(-4367\) | \(26\) | \(0.49\) |
| C | 10 | \(-10075\) | \(-10315\) | \(240\) | \(0.154\) |

Comparators the authors print: Lai et al. HF chain cohesion for H is \(28.9\), \(141\), \(520\,\mathrm{eV}\) at \(B_{12} = 1, 10, 100\); Relovsky & Ruder give \(47.1\,\mathrm{eV}\) at \(B_{12} = 0.94\). For He, Neuhauser et al. give \(25\,\mathrm{eV}\), Müller \(50\,\mathrm{eV}\), Relovsky & Ruder \(56.6\,\mathrm{eV}\) at \(0.94\). Medin & Lai expect their DFT \(Q_\infty\) to sit high, because an exchange-correlation functional is used for the chain and none is required for the hydrogen atom, and they expect the uniform-density HF number to sit low. The factor-of-two disagreement is the error bar, and they say so. Carbon chains are "very weakly bound" below a few \(\times 10^{12}\,\mathrm{G}\) relative to the keV atomic total. Neuhauser et al. find carbon unbound at \(B_{12} = 1\) and \(5\). Paper I's own numerical claim is \(0.1\%\) on the absolute energy, which on a \(4341\,\mathrm{eV}\) carbon atom is \(4\,\mathrm{eV}\). A \(10\,\mathrm{eV}\) per-atom difference is larger than that tolerance and smaller than the method disagreement. At \(B_{12} = 2.35\), Medin & Lai find C and C\(_2\) at \(-5994\) and \(-6017\,\mathrm{eV}\) while Demeur et al. find C\(_2\) unbound. The sign for carbon near \(10^{12}\,\mathrm{G}\) is not secure.

Three-dimensional cohesion adds the chain–chain shift \(\Delta E_s = E_{3D} - E_\infty\) from Paper II, Table V. For H and He the authors say \(|\Delta E_s|\) is small and \(Q_s \simeq Q_\infty\). For carbon, \(\Delta E_s = -30\,\mathrm{eV}\) at \(B_{12} = 1\), so

\[
Q_s(\mathrm{C}) = Q_\infty - \Delta E_s = 26 + 30 = 56\,\mathrm{eV},
\]

if both pieces are real. The 3D piece is not a self-consistent band calculation; it is a nearest-neighbour overlap estimate. Iron: chains "weakly bound if at all" below \(\sim 10^{13}\,\mathrm{G}\), "significantly bound" above \(\sim 10^{14}\,\mathrm{G}\), and below \(5 \times 10^{12}\,\mathrm{G}\) their \(Q\) is numerically unreliable (condensation-paper figure caption). At \(B_{12} = 5\) and \(10\), \(\Delta E_s = -0.6\,\mathrm{keV}\) and they quote \(Q_s \simeq 0.7\) and \(0.75\,\mathrm{keV}\). An iron surface at J2144's dipole is not a chain solid in this body of work.

Ratios at the J2144 ceiling, \(k_B T = 3.619\,\mathrm{eV}\), and at the survey's \(10^6\,\mathrm{K}\), \(k_B T = 86.17\,\mathrm{eV}\):

| quantity at \(B_{12}=1\) | energy (eV) | \(k_B T/E\) at \(42{,}000\,\mathrm{K}\) | \(k_B T/E\) at \(10^6\,\mathrm{K}\) |
| --- | --- | --- | --- |
| \(\mathrm{H}_2\) DFT \(D_e\) | \(79.4\) | \(0.046\) | \(1.09\) |
| H chain DFT \(Q_\infty\) | \(59.6\) | \(0.061\) | \(1.45\) |
| H chain HF \(Q_\infty\) | \(28.9\) | \(0.125\) | \(2.98\) |
| \(\mathrm{He}_2\) DFT \(D_e\) | \(75.4\) | \(0.048\) | \(1.14\) |
| \(\mathrm{He}_2\) HF \(D_e\) | \(51.4\) | \(0.070\) | \(1.68\) |
| He chain DFT \(Q_\infty\) | \(58.9\) | \(0.061\) | \(1.46\) |
| C chain DFT \(Q_\infty\) | \(26\) | \(0.139\) | \(3.31\) |
| C 3D \(Q_s\) (DFT, both pieces) | \(56\) | \(0.065\) | \(1.54\) |
| \(\mathrm{C}_2\) DFT \(D_e\) | \(20\) | \(0.181\) | \(4.31\) |
| survey's \(32\,\mathrm{eV}\) H\(_2\) | \(32\) | \(0.113\) | \(2.69\) |

The \(32\,\mathrm{eV}\) row is the survey's comparator, kept so the temperature correction can be seen on the survey's own energy. It was not re-derived from a paper in this pass. On every H and He row, a ratio that is of order unity at \(10^6\,\mathrm{K}\) is several times smaller than unity at \(42{,}000\,\mathrm{K}\). Dimers of H and of He are bound by many \(k_B T\) on both the DFT and the HF numbers. The survey's harshness is the million-kelvin harshness.

Condensation is a different test from dimer binding. Medin & Lai, MNRAS (arXiv:0708.3863), eq. (24), fit their vapor-equilibrium calculations by \(k_B T_\mathrm{crit} \sim 0.08\,Q_s\), and they print the vapor-equilibrium temperatures themselves:

- He: \(T_\mathrm{crit} \simeq 8 \times 10^4\,\mathrm{K}\) at \(B_{12} = 1\),
- C: \(T_\mathrm{crit} \simeq 9 \times 10^4\,\mathrm{K}\) at \(B_{12} = 1\),
- Fe: \(T_\mathrm{crit} \simeq 6 \times 10^5\,\mathrm{K}\) at \(B_{12} = 5\), with no reliable entry at \(B_{12} = 1\).

Hydrogen condensation is referred to Lai & Salpeter (1997) and Lai (2001) and is not recomputed in that section. The rule of thumb is rough. For helium, \(k_B \times 8 \times 10^4\,\mathrm{K} = 6.894\,\mathrm{eV}\) and \(6.894/58.9 = 0.117\), so the explicit vapor calculation sits near \(0.12\,Q_\infty\), not \(0.08\,Q_\infty\). Using the explicit numbers: J2144's ceiling \(42{,}000\,\mathrm{K}\) lies below the DFT helium condensation temperature \(80{,}000\,\mathrm{K}\) and below the DFT carbon condensation temperature \(90{,}000\,\mathrm{K}\). Using the HF hydrogen cohesion and the \(0.08\) rule instead,

\[
0.08 \times 28.9\,\mathrm{eV} = 2.312\,\mathrm{eV}, \qquad T = 2.312/(8.617333262145 \times 10^{-5}) = 2.68 \times 10^4\,\mathrm{K},
\]

and \(42{,}000\,\mathrm{K}\) lies above that lower estimate. Whether a hydrogen or helium skin is condensed at J2144 sits inside the DFT–HF band. It is not ruled out, and it is not demonstrated. Carbon's \(90{,}000\,\mathrm{K}\) inherits a cohesive energy whose sign is method-dependent. Iron at \(10^{12}\,\mathrm{G}\) is outside the regime they trust.

Two further distinctions the single ratio \(k_B T/D_e\) collapses:

- Dimer binding is a dilute-gas question: is there a bound molecule at this \(T\). At \(3.6\,\mathrm{eV}\) against \(50\)–\(80\,\mathrm{eV}\), yes for H and He.
- Condensation is a vapor-pressure question: is \(\rho_g\) below \(\rho_s\). That is Medin & Lai's \(T_\mathrm{crit}\), and for H and He at \(10^{12}\,\mathrm{G}\) it is inside the theoretical band at \(4 \times 10^4\,\mathrm{K}\).
- A non-equilibrium mixed chain (the heteronuclear sequence the survey's Route F asks about) is an activation question. The exchange barrier was not computed by Medin & Lai, and it is not equal to \(D_e\). Route F's barrier, if it is computed, should be computed at \(4 \times 10^4\,\mathrm{K}\) for a J2144-like skin, and at \(10^5\)–\(3 \times 10^5\,\mathrm{K}\) for B0950. The \(10^6\,\mathrm{K}\) evaluation answers a hotter star.

Zero-pressure density of the condensate, uniform-gas estimate (0708.3863, eq. 3):

\[
\rho_s \sim 560\, A\, Z^{-3/5}\, B_{12}^{6/5}\,\mathrm{g\,cm^{-3}}.
\]

For hydrogen at \(B_{12} = 1\) this is \(560\,\mathrm{g\,cm^{-3}}\). The ground-Landau ceiling from Paper I, \(n_B = (\sqrt{2}\,\pi^2 \rho_0^3)^{-1} = 0.0716\,b^{3/2}\) in units of \(a_0^{-3}\), at \(b = 425\) is \(n_B \approx 628\,a_0^{-3}\). With \(a_0 = 5.292 \times 10^{-9}\,\mathrm{cm}\), \(a_0^3 \approx 1.48 \times 10^{-25}\,\mathrm{cm^3}\), so \(n_B \approx 4.2 \times 10^{27}\,\mathrm{cm^{-3}}\) and \(\rho \approx 7 \times 10^3\,\mathrm{g\,cm^{-3}}\) for hydrogen. The condensate at \(560\,\mathrm{g\,cm^{-3}}\) sits inside that ceiling. These two densities are hand-evaluated products of the printed formulae; Appendix A repeats them.

### 1.4 Envelope chains and crusts are different layers

Source 04's Dragon's Egg paragraph puts nuclear-matter creatures in a \(10^{12}\,\mathrm{G}\) crust at tens of billions of \(g\), and then treats nuclear-pasta molecular dynamics and Ruderman–Lai atomic chains as one development of that premise. They are four different physical systems, stacked in radius.

**Atmosphere and condensed skin.** Density from a dilute vapor up to \(\rho_s \sim 10^2\)–\(10^4\,\mathrm{g\,cm^{-3}}\) for hydrogen at \(10^{12}\,\mathrm{G}\) (eq. 3 above; the ground-Landau ceiling is \(\sim 7 \times 10^3\,\mathrm{g\,cm^{-3}}\)). Temperature is the local \(T_s\). The electronic structure is the Landau-chain problem: Medin & Lai, Papers I and II, and the condensation paper. Scale height of a proton atmosphere at \(g = 2 \times 10^{14}\,\mathrm{cm\,s^{-2}}\) and \(T = 10^5\,\mathrm{K}\):

\[
H = \frac{k_B T}{m_p g} = \frac{(1.381 \times 10^{-16}\,\mathrm{erg\,K^{-1}})(10^5\,\mathrm{K})}{(1.673 \times 10^{-24}\,\mathrm{g})(2 \times 10^{14}\,\mathrm{cm\,s^{-2}})} = 0.041\,\mathrm{cm}.
\]

At \(42{,}000\,\mathrm{K}\), \(H \approx 0.017\,\mathrm{cm}\). The photosphere is centimetres, not a nuclear-density surface. Route F, heteronuclear chains along \(\mathbf{B}\) in the envelope, lives here and only here. Gravity's objection to a mixed chain is real in a hot gaseous atmosphere: heavies settle through hydrogen on a short timescale, and an old star has had \(\sim 3 \times 10^8\,\mathrm{yr}\). That objection changes character if the skin is condensed, because there is then no gaseous column to settle through. Composition of J2144 is not known. The ratios in the table are conditional on H, He, C, or Fe actually being the surface.

**Ocean and freezing.** Above the outer crust of an accreted star there is a Coulomb liquid. Phase separation when it freezes is a classical multicomponent-plasma problem, \(\Gamma \approx 175\) for the one-component plasma melting line. The standard calculations are Horowitz, Berry & Brown, Phys. Rev. E 75, 066101 (2007), and the Medin & Cumming multicomponent crystallization papers (2010, 2011; not re-opened in this pass). The magnetic field does not set the phase diagram. This is not chain chemistry.

**Outer crust.** From roughly the electron-degeneracy density up to neutron drip, \(\rho_{nd} \approx 4 \times 10^{11}\,\mathrm{g\,cm^{-3}}\), the matter is nuclei on a lattice in a relativistic electron gas. At \(B_{12} = 1\), \(\hbar\omega_{ce} = 11.6\,\mathrm{keV}\), while the electron Fermi energy through most of the outer crust is hundreds of keV to MeV, so many Landau levels are occupied. The field is a transport perturbation: electron conduction is anisotropic, and phonon conduction is usually the smaller channel. It does not rearrange the nuclei into Landau molecules. The composition is the cold-catalyzed or accreted nuclear sequence.

**Inner crust, pasta.** Between neutron drip and the core, near \(10^{13}\)–\(10^{14}\,\mathrm{g\,cm^{-3}}\), nuclei merge into slabs, rods, and more complicated shapes. The simulations that made this quantitative are classical molecular dynamics of nuclei with screened Coulomb interactions: Horowitz, Berry, Briggs, Caplan, Cumming & Schneider, Phys. Rev. Lett. 114, 031102 (2015); Caplan, Schneider & Horowitz, Phys. Rev. Lett. 121, 132701 (2018); the review Caplan & Horowitz, Rev. Mod. Phys. context in arXiv:1606.03646. The energy unit is MeV per nucleon. A \(10^{12}\,\mathrm{G}\) field does not choose the pasta geometry; the papers in which a magnetic field is put into the pasta calculation (for example Lima, Soares & Providência, Phys. Rev. C 88, 035804, 2013, read here only as an abstract) are a separate, much stronger-field question, and they were not used to quote a threshold. Pasta sees the isothermal interior temperature \(T_b\), which an envelope blankets away from \(T_s\). For a star whose surface is below \(4 \times 10^4\,\mathrm{K}\), \(T_b\) is whatever the heating mechanisms in the 2026 A&A paper produce. It is not \(3.6\,\mathrm{eV}\), and it is not a chemistry problem.

Forward's nuclear-density photosphere is structurally the wrong layer. Nuclear density is the base of the inner crust, kilometres under the surface. The \(10^{12}\,\mathrm{G}\) atomic chains are the skin. The Horowitz–Caplan solids are the inner crust. Source 04's paragraph runs those together, and the survey's Route F then answers the skin question under a temperature taken from the young cooling track. The skin question at J2144's temperature is open for hydrogen and helium, marginal for carbon, and closed for iron. The inner-crust question is not a chemical question at any of these temperatures.

### 1.5 What the framing should be replaced with

The atomic unit \(B_0 = 2.3505 \times 10^5\,\mathrm{T}\) stays. Perpendicular paramagnetic bonding, as printed by Lange et al., is an intermediate-field phenomenon whose published well (\(38\,\mathrm{kJ\,mol^{-1}}\) at \(2.25\,B_0\)) is out of reach of observed white dwarfs and is comparable to \(k_B T\) even at the coolest white-dwarf temperatures. That half of the survey stands.

Neutron-star surfaces are not a single temperature. At \(B \sim 2 \times 10^{12}\,\mathrm{G}\) the coldest known object, PSR J2144−3933, has a local ceiling \(T < 42{,}000\,\mathrm{K}\) (Guillot et al. 2019), twenty-four times colder than the \(10^6\,\mathrm{K}\) used to declare \(k_B T\) fatal. At that ceiling, Medin & Lai's \(\mathrm{H}_2\) and \(\mathrm{He}_2\) are bound by many \(k_B T\) in both DFT and HF. Condensation of an H or He skin is inside the factor-of-two cohesion uncertainty, not outside it. Carbon at \(10^{12}\,\mathrm{G}\) is a method-dependent near-tie. Iron is not bound as a chain solid. B0950+08, hotter and at \(B \sim 2 \times 10^{11}\,\mathrm{G}\), is the star the survey's harsh ratio might still describe, and the chain grid does not reach it.

The envelope calculation and the crust calculation should be specified as separate problems: \(\rho\), \(T\), and \(B\) as in §1.4. Route F is the envelope. Dragon's Egg, read literally, is a surface that neutron-star structure does not have.

## Appendix A. Arithmetic to re-run

The products in §1.3 and §1.4 were expanded by hand from the inputs in this script. Run this and diff. Do not run `cargo`.

```python
kB = 8.617333262145e-5  # eV/K
def kT(T):
    return kB * T

D_H2 = 2 * (201.1 - 161.4)
Q_H = 221.0 - 161.4
Q_He = 662.4 - 603.5
D_He2 = 2 * (641.2 - 603.5)
D_He2_HF = 2 * (601.2 - 575.5)
Q_C = 4367 - 4341
Q_C3 = Q_C + 30
D_C2 = 2 * (4351 - 4341)
rows = {
    "H2": D_H2, "QH": Q_H, "QHe": Q_He, "He2": D_He2,
    "He2HF": D_He2_HF, "QC": Q_C, "QC3": Q_C3, "C2": D_C2,
    "QHHF": 28.9, "survey32": 32.0,
}
for T in (42000, 1_000_000, 80000, 90000):
    print("T", T, "kT", kT(T))
for name, E in rows.items():
    print(f"{name:10s} {E:8.2f}  kT42/E {kT(42000)/E:.4f}  kT1e6/E {kT(1e6)/E:.4f}")
print("He Tcrit ratio", kT(80000) / Q_He)
print("HF H Tcrit from 0.08 Q", 0.08 * 28.9 / kB)
print("kT4000 eV", kT(4000), "kJ/mol", kT(4000) * 96.485)
print("ratio 1e6/42k", kT(1e6) / kT(42000))
b = 1e12 / 2.3505e9
n_au = 0.0716 * b ** 1.5
a0_cm = 5.291772109e-9
n = n_au / a0_cm ** 3
print("b", b, "n_au", n_au, "n", n, "rho_H", n * 1.6735575e-24)
kB_cgs, m_p, g = 1.380649e-16, 1.6726219e-24, 2e14
print("H_1e5_cm", kB_cgs * 1e5 / (m_p * g))
print("H_42k_cm", kB_cgs * 42000 / (m_p * g))
print("B_12.27", 10 ** 12.27)
```

## 2. Laboratory design for perpendicular paramagnetic bonding

Route G in the survey is Murdin et al., Nat. Commun. 4, 1469 (2013): the cyclotron energy equals the Si:P binding energy at 32.8 T. This section designs the donor-pair experiment that sentence points at. The scales in §2.2–§2.5 were recomputed in Python from the constants named there. Appendix B collects that arithmetic.

### 2.1 The scaled Hamiltonian

For an isotropic single-valley parabolic band,

\[
H = \frac{p^2}{2m^*} - \frac{e^2}{4\pi\varepsilon_0\varepsilon_r r} + \frac{e}{2m^*}\mathbf{B}\cdot\mathbf{L} + \frac{e^2}{8m^*}(\mathbf{B}\times\mathbf{r})^2 + g^*\mu_B\mathbf{B}\cdot\mathbf{S}.
\]

Length in \(a^* = \varepsilon_r (m_0/m^*) a_0\), energy in \(E_h^* = (m^*/m_0)\varepsilon_r^{-2} E_h = 2R^*\), with \(R^* = (m^*/m_0)\varepsilon_r^{-2}\times 13.6057\,\mathrm{eV}\). The effective atomic field is

\[
B_0^* = \hbar/(e {a^*}^2) = B_0 (m^*/m_0)^2/\varepsilon_r^2.
\]

With \(\beta = B/B_0^*\) and \(\mathbf{B}\) along \(z\),

\[
H/E_h^* = -\tfrac12\nabla_*^2 - 1/r_* + (\beta/2) L_{z*} + (\beta^2/8)\rho_*^2 + \mathrm{spin}.
\]

The first four terms are hydrogen in a magnetic field. Two donors add a second Coulomb centre and the electron-electron repulsion in the same units. Lange's perpendicular paramagnetic well maps onto the donor pair at the same \(\beta\), with lengths scaled by \(a^*/a_0\) and energies by \(E_h^*/E_h\).

The spin term shifts a high-spin manifold as a whole. The well itself is the orbital term \((\beta/2)L_z\) on the antibonding orbital: united-atom limit \(2p_{-1}\) when the bond is perpendicular to \(\mathbf{B}\), and \(2p_0\) when the bond is parallel (Lange, Tellgren, Hoffmann and Helgaker, Science 337, 327, 2012).

Murdin's 32.8 T is the rydberg-matched field, \(\hbar\omega_c = R^*\), so the hartree-matched field is 65.6 T. Li et al., Phys. Rev. B 98, 085423 (2018), Table I (UCL PDF), measure \(B_a^* = 66.88\pm 0.09\,\mathrm{T}\), \(E_H^* = 39.83\pm 0.03\,\mathrm{meV}\), \(a_B^* = 3.137\pm 0.004\,\mathrm{nm}\), \(m_t^*=0.1944\), \(m_l^*=0.927\), \(\varepsilon_r=11.52\). The survey's "equivalent of \(10^5\,\mathrm{T}\)" is \(\beta\approx 0.5\) in these units, not Lange's printed point \(\beta=2.25\).

That printed point is \(D_e=38\,\mathrm{kJ\,mol^{-1}}\), \(R_e=92\,\mathrm{pm}\), rotational barrier \(34\,\mathrm{kJ\,mol^{-1}}\). With \(1\,\mathrm{hartree}=2625.5\,\mathrm{kJ\,mol^{-1}}\), \(38/2625.5=0.01447\,E_h\), \(34/2625.5=0.01295\,E_h\), \(R_e/a_0=92/52.92=1.739\). Depths at 0.75 and 1.5 \(B_0\) are not printed and are not scaled. The survey's "1 kJ/mol at 0.4 B0" is not used as a design input.

### 2.2 Three isotropic hosts

Si:GaAs means a silicon donor in GaAs. These hosts are direct-gap and single-valley, so the isotropic map applies. Central-cell corrections are negligible in GaAs (Saraiva, Baena, Calderón and Koiller, arXiv:1407.8224). Stillman, Wolfe and Dimmock, Solid State Commun. 7, 921 (1969), measure an ionization energy of 5.86 ± 0.02 meV and m* = 0.0665 ± 0.0005 m0. With the conventional low-temperature dielectric constant ε_s = 12.56 (Hambleton, Hilsum and Holeman, Proc. Phys. Soc. 77, 1147 (1961), measured 12.5(3) at room temperature; the low-T value was not re-measured here) the effective Rydberg is 5.735 meV and the effective Hartree is 11.471 meV. Python against CODATA constants gives B0* = 6.589 T and a* = 9.995 nm. A field of 6.6 T is β = 1.002, and 45 T is β = 6.83. The only printed full-CI depth is Lange's point at β = 2.25: De = 38 kJ/mol = 0.014473 Eh, rotational barrier 34 kJ/mol = 0.012950 Eh, Re = 92 pm = 1.7385 a0. On GaAs that point is B = 14.83 T, De* = 0.166 meV = 1.93 K, barrier 0.149 meV = 1.72 K, and Re* = 17.38 nm. θ is the angle between the pair axis and B, so θ = 0° is the parallel saddle and θ = 90° is the perpendicular minimum. The anisotropy E(0°) − E(90°) is the barrier, +0.149 meV. De*/kT is 193 at 10 mK and 19.3 at 100 mK. The transition sits at 40.1 GHz. Depths at β = 1 and β = 7 are not printed in Lange et al. and are not scaled from the one point. InSb, with the edge values m* = 0.014 m0 and ε_s = 16.8, has B0* = 0.163 T, R* = 0.675 meV, Eh* = 1.350 meV and a* = 63.5 nm. The Lange point is then B = 0.37 T, De* = 0.0195 meV = 0.227 K and Re* = 110 nm. A field of 6.6 T is already β = 40, and 45 T is β = 276, so the requested window is the Landau regime rather than β = 1–7. The gap is only ~0.2 eV, and ħω_c at 6.6 T is tens of meV, so the parabolic map is already strained. CdTe with m* = 0.096 m0 and ε_s = 10.4 gives B0* = 20.03 T, R* = 12.08 meV, Eh* = 24.15 meV and a* = 5.73 nm. The Lange point lands at B = 45.1 T, with De* = 0.350 meV = 4.06 K, barrier 0.313 meV and Re* = 9.97 nm. De*/kT is 406 at 10 mK and 41 at 100 mK. Francou, Saminadayar and Pautrat, Phys. Rev. B 41, 12035 (1990), measure ionization energies 13.71–14.79 meV, above this bare effective-mass Rydberg, so the polaron and the central cell both move the scale. The mass and the dielectric constant used here are a conventional pair, not a pair re-measured in this pass. A 15% shift in B0* still leaves CdTe as the host that puts β = 2.25 at the top of a 45 T magnet, GaAs as the host that puts it at 15 T, and InSb as already Landau at a few tesla.

### 2.3 Phosphorus and arsenic pairs in silicon

Silicon is the host that can be lithographed. It is also the host where the isotropic map fails. Li, Murdin et al., Phys. Rev. B 98, 085423 (2018), Table I, measure m_t* = 0.1944, m_l* = 0.927, ε_r = 11.52, B_a* = 66.88 ± 0.09 T, E_H* = 39.83 ± 0.03 meV and a_B* = 3.137 ± 0.004 nm. The transverse effective-mass formulas reproduce those three scales to the quoted precision. At 45 T, β = 0.673. Lange's printed point β = 2.25 would need 150 T. Scaled anyway, that unreachable point is De* = 0.576 meV = 6.7 K and Re* = 5.45 nm. The valley-orbit splitting of the 1s manifold is much larger. Pica et al., Phys. Rev. B 90, 195204 (2014), and Saraiva et al., arXiv:1407.8224, give the phosphorus binding energies A1 = 45.58 meV, T2 = 33.90 meV and E = 32.60 meV. The A1–T2 gap is 11.68 meV, twenty times the scaled Lange depth and tens of times any plausible paramagnetic shift at 45 T. The ground-state exchange J(R) of two phosphorus donors also oscillates by a lattice spacing, because the six conduction-valley Bloch phases interfere (Koiller, Hu and Das Sarma, Phys. Rev. Lett. 88, 027903, 2002). That oscillation masks a smooth paramagnetic well in the A1 channel. It does not help. The 2p envelope is zero at the nucleus, so the central-cell valley-orbit matrix element is small. Li et al. measure a 2p± transition at 39.161 meV, which places the 2p± level 6.43 meV below the continuum (45.59 − 39.161). That is the channel whose united-atom limit is 2p_{−1}. The cleanest geometry is B parallel to [111], where all six valleys see the same cyclotron mass, and the pair axis along [1−10], perpendicular to B. With B along [001] the valleys split into a longitudinal doublet of cyclotron mass m_t and an equatorial quartet heavier by 1/√γ = 2.18, and that fan sits on top of the bond anisotropy. A spacing of 10–20 nm is the 2p overlap window. Atomic-precision placement is already finer than that; the valley phase, not the placement error, is what spoils the ground state. Rotating a silicon sample in a fixed bore rotates B against the pair axis and against the crystal axes at the same time. An isolated donor already has an orientation-dependent fan. The molecular signature is the extra shift of a pair relative to a co-fabricated isolated donor, or the difference between two pair axes, at one fixed crystal orientation.

### 2.4 Rydberg atoms and yellow excitons

One n-shell does not scale the Coulomb-plus-magnetic Hamiltonian. The donor map does, because every length in the problem is a*. A Rydberg pair sits in a dense stack of other shells. The estimate below is dimensional.

The diamagnetic energy at radius n^2 a0 competes with the binding when B_n ~ B0/n^3. Python gives 8.71 T, 3.67 T, 1.88 T and 0.69 T at n = 30, 40, 50 and 70. Those fields exist in the laboratory. A naive copy of Lange's point, energies over n^2 and lengths times n^2, gives at n = 40 a well of 0.246 meV = 2.86 K at a separation of 147 nm. The same ratio at n = 30, 50 and 70 is 0.438, 0.158 and 0.080 meV. A stretched Stark state has dipole (3/2) n^2 e a0. At the scaled separation the side-by-side dipole-dipole energy is 29.6 times that naive well, at every n: 7.28 meV against 0.246 meV at n = 40. The perpendicular geometry is exactly the side-by-side geometry. A Förster or van der Waals coefficient was not recomputed here. The Stark estimate is already enough to say that a bound perpendicular paramagnetic Rydberg dimer is not an isolated feature. Lifetime is not what kills it. A well of depth De and width Re, with reduced mass of 87Rb/2, has a vibrational period of 40 ns at n = 40. Radiative and blackbody lifetimes of these states are microseconds. Many vibrations would fit. The dipole coupling is the obstruction.

Cu2O yellow-series excitons (Kazimierczuk, Grünwald, Fröhlich, Scheel and Bayer, Nature 514, 343, 2014) are one electron-hole pair. They are the analogue of Murdin's atomic Lyman series, not of a two-center bond. A paramagnetic dimer in that material would be a biexciton or a pair of impurities.

### 2.5 The measurement

The platform is a silicon donor in GaAs, at the Lange point β = 2.25, which is 14.8 T. That field, a dilution refrigerator, and far-infrared photoconductivity are all existing instruments. Stillman, Wolfe and Dimmock already recorded the 1s–2p photoconductivity of isolated GaAs donors. The new object is a pair.

The observable is the transition into the antibonding combination whose united-atom limit is 2p_{−1}. On an isolated donor the spectrum is the atomic Zeeman fan. On a pair with axis perpendicular to B and separation near 17 nm, that transition carries an extra redshift of 0.166 meV (40 GHz, 1.93 K). The redshift is the perpendicular well. It collapses when the axis is parallel to B. The difference E(0°) − E(90°) is +0.149 meV. As the sample is rotated at fixed |B|, the extra shift is π-periodic in the angle between B and the pair axis. A spin resonance does not do this. The GaAs |g*|μ_B B shift at 14.8 T is 0.38 meV and stays when the chip is turned. The orbital harmonic does not.

GaAs cannot be placed atom-by-atom the way phosphorus in silicon can. A bulk density whose mean spacing is 17 nm is about 2×10^17 cm^{−3}, inside the impurity band (the Mott density sits near 10^16 cm^{−3}). The practical samples are a gate-defined double dot with a 17 nm axis and a barrier kept below a few tenths of a meV, and a single dot on the same chip as the control. Parabolic confinement is an extra term in the Hamiltonian. It has to be measured and kept smaller than the well, or the redshift is no longer Lange's number.

CdTe moves the same point to 45 T and 0.35 meV, which is a more comfortable fraction of a kelvin and a worse magnet. Silicon at 45 T is only β = 0.67, and the ground-state valley-orbit gap hides the shift. The Rydberg-tweezer version has the field and the lifetime and does not have an isolated well. The experiment to book is the GaAs pair, rotated, against a single-donor control.

## 3. Non-Abelian critique of magmatter

The source is the Orion's Arm note "Magmatter" (Luke Campbell, 2008-05-21; revised 2014 by Irigi, Getchell, Ithuriel and Drashner), as collected in `sources/47-claude-orions-arm.md`. The 2014 rework of the binding energies is member-only and is not in that file. What is in the file is a scaling: smallest magatoms of diameter 3×10^{−19} m, "300 million times smaller than an atom"; a bond force larger by (300 GeV / 13.7 eV) divided by the length scaling, "7 million trillion (7×10^{18})"; a magtron of 1.5 TeV with magnetic charge 137/2; vacuum magnetic polarisation screening a naive 300 TeV binding; a Higgs-mediated short-range piece; materials at 10^{33} kg m^{−3}. The proposed calculation is the Dirac equation for a light monopole on a heavy antimonopole with g^2 about 34, on a lattice or in a variational basis. The note itself says the strong coupling may leave the magatom with no discrete spectrum.

### 3.1 The scaling is the cutoff

Python. 1/α = 137.036, so α_g = 1/(4α) = 34.259, and α_g^2/2 = 586.8. A hydrogenic binding (α_g^2/2) μ c^2 with μ = 1.5 TeV is 880 TeV. That is the "naive 300 TeV" in the note, up to the reduced-mass convention. ħc = 197.3 MeV fm and R = 3×10^{−19} m = 3×10^{−4} fm give ħc/R = 658 GeV. The advertised 300 GeV binding is the same order as ħc/R. It is the regulator, not a Coulomb eigenvalue sitting far above a core.

The force factor is the same arithmetic. 300×10^9 / 13.7 = 2.190×10^{10} and 10^{−10} / 3×10^{−19} = 3.333×10^8. The product is 7.30×10^{18}, which is their 7×10^{18}. One 1.5 TeV mass in a cube of side 3×10^{−19} m is 9.9×10^{31} kg m^{−3}, against their 10^{33}. The density is the cutoff density. Dirac-Coulomb with α_g ≈ 34 is supercritical many times over (the critical point is Zα ~ 1). The ground state of a cutoff Coulomb problem at this coupling is fixed by R_c. A lattice or a variational basis with a hand core will return a number of order ħc/R_c and will not decide whether a discrete chemistry exists.

### 3.2 What sets the core

A 't Hooft–Polyakov monopole ('t Hooft, Nucl. Phys. B 79, 276, 1974; Polyakov, JETP Lett. 20, 194, 1974; neither paper re-opened here) is a finite-energy soliton of SU(2) Yang–Mills–Higgs theory. The topology is π_2(S^2) = Z. The core is set by the two masses in the theory, 1/m_W = 1/(g v) and 1/m_H. Inside the core the Higgs vanishes and the non-Abelian field cancels the Coulomb singularity, so the energy density is integrable. On the BPS line m_H = 0 the mass is 4π v/g.

The Cho–Maison electroweak monopole is a hybrid. The SU(2) part is regular. The hypercharge U(1)_Y part is a point singularity, so the classical energy diverges and the classical mass is arbitrary. Miya and Sato, arXiv:2605.07348 (JHEP 08 (2026) 148; the energy-density section was read, not the whole paper), write the energy as E_0 + E_1 and show that E_1 is finite while the first term of E_0 diverges from the U(1)_Y sector. The same divergence is stated by Cho in the later regularization papers (snippets of hep-th/9707038 and of the Cho–Kim–Yoon permittivity papers; the integrals were not recomputed here). A hand ultraviolet cutoff, a Higgs-dependent permittivity, or a Born–Infeld term turns the infinity into a few-TeV number. Published examples sit around 4–10 TeV, and one BPS-style bound quoted in that literature is a few TeV. The number moves with the regulator. Embedding the configuration in a ultraviolet 't Hooft–Polyakov monopole, which is what Miya and Sato propose, replaces the hand R_c by 1/(g v) of the ultraviolet theory. That core is then a property of the ultraviolet masses, not a dial in a Dirac-Coulomb problem. The magmatter diameter 3×10^{−19} m is a dial.

### 3.3 A monopole and an antimonopole are a saddle

The classical monopole–antimonopole configuration in Yang–Mills–Higgs theory is not a Coulomb atom. Taubes (Commun. Math. Phys., 1982; not re-opened here) constructs it as the min-max over a non-contractible loop in configuration space. The resulting critical point has one unstable mode, the annihilation. It is a saddle of the same family as the Klinkhamer–Manton sphaleron, not a local minimum. Kleihaus and Kunz, Phys. Rev. D 61, 025003 (2000; not re-opened), compute axially symmetric numerical dipoles. The energies lie above twice the monopole mass, the cores are deformed, and the solutions are saddles. A Dirac-Coulomb bound state with a hand core has a discrete spectrum only because the cutoff has removed the annihilation channel by hand. Putting the annihilation back removes the bound state. Opposite magnetic charges fall through the saddle and disappear. They do not form a valence shell.

### 3.4 Like charges, dyons, and the absence of a chemistry

Near the BPS limit the static force between two like monopoles cancels. The massless Higgs attraction cancels the magnetic Coulomb repulsion exactly, and the slow dynamics are geodesics on the 4n-dimensional moduli space (Manton, 1982; not re-opened). For two monopoles the metric is the Atiyah–Hitchin manifold, whose geodesics include the 90° scattering (Atiyah and Hitchin, 1988; not re-opened). Sen, Phys. Lett. B 329, 217 (1994; not re-opened), showed that this manifold carries a unique square-integrable harmonic form. That form is the S-duality threshold bound state. Its binding energy is exactly zero. A threshold state is not a gapped chemical bond.

Off the BPS line, m_H > 0, the Higgs-mediated piece becomes a Yukawa attraction and the unbroken U(1) magnetic repulsion stays long-range. Like monopoles therefore repel at long distance. They do not form molecules. Julia–Zee dyons (not re-opened) add an electric charge. On the BPS line the mass is v times the Euclidean norm of the electric and magnetic charges, which is again a threshold formula, not a binding well. Nothing in this list produces a discrete multi-soliton shell structure whose level spacing could be called a bond energy. Skyrmions do have a baryon spectrum. They are a different soliton, and substituting them would not rescue a monopole chemistry.

The note's own hard problem is the right one: at this coupling the magatom may have no discrete spectrum. The regulated Dirac-Coulomb model cannot answer it. The gauge-theory configurations that do exist are a finite-energy soliton with a core set by the particle masses, an unstable monopole–antimonopole saddle, a moduli space of like monopoles with no static force, and one threshold bound state of binding energy zero. That is not a periodic table.

## 4. Reframed picture

The survey's white-dwarf half stands. Lange, Tellgren, Hoffmann and Helgaker print the perpendicular paramagnetic well at 2.25 B_0 for triplet H_2 (38 kJ mol^{−1}, 92 pm, barrier 34 kJ mol^{−1}) and at 2.5 B_0 for singlet He_2. The magnetic white-dwarf cutoff near 10^9 G is about 0.4 B_0. No white-dwarf surface reaches the printed point, and k_B T at 4000 K is already 33 kJ mol^{−1}, comparable to the well that does exist five to six times further up in field. Depths between 0.4 B_0 and 2.25 B_0 are not in that paper and are not used here.

The neutron-star half does not stand as a class. The harsh ratio in the survey is k_B T against a bond at 10^5–10^7 K. PSR J2144−3933 is an old pulsar with B ~ 2×10^{12} G and an unredshifted HST ceiling T < 42,000 K (Guillot et al. 2019). At that ceiling, k_B T = 3.62 eV. Medin and Lai's DFT numbers at B_{12} = 1 put H_2, the hydrogen chain, He_2 and the helium chain all near 0.05–0.06 in k_B T / D_e. The Hartree–Fock hydrogen cohesion is lower, and 42,000 K sits inside the DFT–HF band for whether an H or He skin is condensed. Carbon near 10^{12} G is a method-dependent near-tie. Iron is not a chain solid there. B0950+08, warmer and at a few ×10^{11} G, is the object where the harsh ratio can still be true, and the Medin grid does not reach that field.

The layers are four different problems. Route F is the atmosphere and the condensed skin, densities up to a few thousand g cm^{−3} for hydrogen at 10^{12} G, described by the Medin–Lai Landau chains. Below that, ocean freezing is a multicomponent Coulomb plasma. The outer crust, down to neutron drip, has many filled Landau levels; the field is anisotropic transport, not a chemistry. The inner-crust pasta is nuclear matter at MeV per nucleon, and a surface field of 10^{12} G does not set its geometry. Dragon's Egg's nuclear-density photosphere is not a neutron-star surface. A sequence polymer, if it is computed, belongs on a J2144-like skin at a few ×10^4 K, not at 10^6 K, and the exchange barrier is not the dimer D_e.

The laboratory version of the same bond is a semiconductor donor pair, because the whole spectrum scales. In GaAs, B_0* = 6.59 T. The printed Lange point is 14.8 T, a well of 0.166 meV (1.93 K) at 17.4 nm, stable by a factor 19–190 at 100–10 mK. The measurement is a far-infrared photoconductive redshift of that size, π-periodic in the angle between B and a known pair axis, absent in a co-fabricated single donor. InSb at a few tesla is already the Landau regime. CdTe puts the same point near 45 T if the conventional mass and dielectric constant hold, and the measured ionization lies above the bare effective-mass Rydberg. Silicon can be placed atom by atom, but 45 T is only β = 0.67 and the 11.7 meV A_1–T_2 splitting masks the ground-state channel; the 2p envelope with B along [111] is the clean silicon geometry, and it is not the first experiment. A Rydberg tweezer pair reaches β ~ 1 in a few tesla and lives long enough to vibrate, and the dipole coupling at the scaled separation is thirty times the naive well.

Magmatter, as specified in the collected note, is a cutoff Coulomb problem at α_g = 34.3. The 300 GeV scale, the force factor 7×10^{18} and the density 10^{33} kg m^{−3} all restate the hand core radius. The configurations gauge theory actually has are a finite-energy soliton whose core is 1/(g v), an unstable monopole–antimonopole saddle, a moduli space of like monopoles with no static force, and Sen's threshold state at binding energy zero. Like monopoles repel once the Higgs is massive. There is no discrete soliton chemistry there.

## Appendix B. Python pass for the laboratory scales

CODATA inputs used in the pass: a0 = 5.2917721026×10^{−11} m, E_h = 27.211386 eV, B_0 = 2.35051757×10^5 T, 1 hartree = 2625.4996 kJ mol^{−1}, k_B such that 1 meV = 11.6045 K. Lange's printed point is 38/2625.4996 = 0.014473 E_h, 34/2625.4996 = 0.012950 E_h, and 92 pm / a0 = 1.73855.

GaAs, m*/m0 = 0.0665, ε_s = 12.56: B_0* = 6.589 T, R* = 5.735 meV, E_h* = 11.471 meV, a* = 9.995 nm. β(6.6 T) = 1.002, β(45 T) = 6.829, β = 2.25 at 14.825 T. Scaled well 0.1660 meV = 1.927 K, barrier 0.1485 meV, R_e* = 17.38 nm, D_e*/k_B T = 193 at 10 mK and 19.3 at 100 mK, 40.14 GHz. Mott density (0.25/a*)^3 = 1.56×10^{16} cm^{−3}. A 17 nm cube is 2.04×10^{17} cm^{−3}.

InSb, m* = 0.014, ε_s = 16.8: B_0* = 0.163 T, R* = 0.675 meV, E_h* = 1.350 meV, a* = 63.5 nm, β = 2.25 at 0.367 T, D_e* = 0.0195 meV = 0.227 K, R_e* = 110.4 nm, β(6.6 T) = 40.4, β(45 T) = 276.

CdTe, m* = 0.096, ε_s = 10.4: B_0* = 20.03 T, R* = 12.08 meV, E_h* = 24.15 meV, a* = 5.73 nm, β = 2.25 at 45.06 T, D_e* = 0.350 meV = 4.06 K, barrier 0.313 meV, R_e* = 9.97 nm, D_e*/k_B T = 406 and 41 at 10 and 100 mK.

Silicon transverse mass 0.1944, ε_r = 11.52: effective-mass B_0* = 66.93 T, E_h* = 39.86 meV, a* = 3.136 nm, against Li et al.'s measured 66.88 T, 39.83 meV, 3.137 nm. β(45 T) = 0.673 on the measured 66.88 T. The unreachable β = 2.25 point is 150.5 T, D_e* = 0.576 meV, R_e* = 5.45 nm. A_1 − T_2 = 45.58 − 33.90 = 11.68 meV. 2p± binding = 45.59 − 39.161 = 6.43 meV.

Rydberg, B_0/n^3: 8.71, 3.67, 1.88, 0.69 T at n = 30, 40, 50, 70. Naive D_e at n = 40 is 0.246 meV at 147 nm. Side-by-side Stark dipole over that D_e is 29.58 at every n. Soft-well period of 87Rb/2 at n = 40, with spring constant D_e/R_e^2, is 40 ns.

Magmatter: α_g = 34.259, α_g^2/2 = 586.8, times 1.5 TeV is 880 TeV. ħc/R at 3×10^{−19} m is 658 GeV. Force factor (300 GeV/13.7 eV)×(10^{−10}/3×10^{−19}) = 7.30×10^{18}. One 1.5 TeV mass in that cube is 9.9×10^{31} kg m^{−3}.

Section 1 ratios from the same pass, at k_B T(42,000 K) = 3.619 eV: H_2 79.4 eV gives 0.0456, helium chain 58.9 eV gives 0.061, and k_B T(80,000 K) over that chain is 0.117. The Hartree–Fock hydrogen estimate 0.08×28.9 eV sits at 2.68×10^4 K.
