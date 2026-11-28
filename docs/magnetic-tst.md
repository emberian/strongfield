# Magnetic Transition State Theory: derivation and trajectory test

This note is the self-contained derivation behind `compute_atom_diatom_magnetic_tst`
(`src/reactions.rs`) and the direct trajectory verification implemented by
`flux_transmission_mc`.

## 1. Hamiltonian with electronic Berry curvature

On the clamped-nuclei Born-Oppenheimer surface V(R) in a uniform field B, the nuclear
Lagrangian acquires a velocity-dependent coupling through the electronic Berry
connection A(R) = i<Phi(R)|grad_R Phi(R)> plus the bare nuclear charge term. In
symmetric gauge A_tot(x) = (1/2) Omega x to linear order about a stationary point,
with Omega = Omega^nuc + Omega^int the antisymmetric (3N x 3N) curvature tensor.
The canonical Hamiltonian is

    H = (1/2) (p - (1/2) Omega x)^T M^{-1} (p - (1/2) Omega x) + V(x),

and the equations of motion are the Lorentz-Berry system

    M R'' = -grad V(R) + Omega(R) R' .

## 2. Bohr-van Leeuwen invariance of the planar one-way flux

The velocity shift pi = p + (1/2) Omega x is a shear in phase space with unit
Jacobian, so the equilibrium flux through the configuration-space dividing plane
s = u^T x (the unstable Hessian eigenvector) is INDEPENDENT of Omega:

    k_plane(T) = (k_B T / h) (qTS_cl / (q_A q_B)) exp(-beta dV),  d_Omega k_plane = 0.

This is the classical Bohr-van Leeuwen statement: a constant magnetic field cannot
change any equilibrium flux through a fixed configuration surface. All magnetic rate
suppression enters only through dynamical recrossing of that plane.

## 3. Normal-mode decoupling: the quadratic eigenvalue problem

Linearizing M x'' = Omega x' - H x with x ~ e^{s t} gives the QEP

    (s^2 M - s Omega + H_TS) u = 0.

In the mass-weighted 2d x 2d state-space linearization A = [[0, I], [-H~, Omega~]],
oscillatory bound modes appear as conjugate pairs +/- i omega_j(Omega) and the
unstable mode as a real pair +/- lambda(Omega) with

    0 < lambda(Omega) <= omega_b = sqrt(-lambda_min(H~)).

## 4. Transmission coefficient kappa_mag

For linear dynamics that preserve the Boltzmann distribution (which the gyroscopic
term does), the Kramers-Langer result is that the rate equals the unstable growth
rate lambda times an equilibrium factor, so against the plane rate of section 2

    kappa_mag(B) = k^cl / k_plane = lambda(Omega) / omega_b.

This note does not derive that; section 5 measures it. lambda <= omega_b held in every
case computed and is not proved here. The quantum rate uses the QEP-mode partition
functions q_j = [2 sinh(beta omega_j / 2)]^{-1} with the Bell/parabolic tunneling
factor x/sin(x), x = beta lambda / 2, or Wigner 1 + (beta lambda)^2/24 below the
crossover T_c = hbar lambda / (2 pi k_B).

## 5. Trajectory verification (what flux_transmission_mc does)

Thermal dividing-plane initial conditions (bound-mode Gaussians
sigma_y = sqrt(kT/omega_i^2), velocities N(0,kT), |v_s| from the flux-weighted
distribution v exp(-v^2/2kT)) are propagated with a Boris-type velocity-Verlet map

    v -> v + (dt/2) F(y);  v -> C(Omega~, dt) v;  y -> y + dt v;  v -> v + (dt/2) F(y),
    C = (I - (dt/2) Omega~)^{-1} (I + (dt/2) Omega~),

until |s| > s_commit. A magnetic force breaks time-reversal symmetry, so the
transmission coefficient is the reactive-flux one,

    kappa = P(product | v_s > 0) - P(product | v_s < 0),

with each sample run for both signs of v_s. The first version of this code counted
only the forward ensemble; its quadratic-saddle test failed when it was first run.

- (a) Exact quadratic saddle V = -0.5 w_b^2 s^2 + 0.5 w_t^2 t^2, uniform Omega:
  kappa_traj -> lambda/omega_b exactly; verified in
  test_traj_kappa_matches_qep_quadratic against the closed-form 2D QEP root
  s^2 = (-g^2 + sqrt(g^4 + 4))/2.
- (b) Anharmonic Eckart barrier V = D sech^2(s/a) + 0.5 w_t^2 t^2 fitted to the FCI
  H3 saddle curvature: the measured deviation |kappa_traj^anh - lambda/omega_b|
  quantifies the anharmonic correction (test_traj_eckart_anharmonic).

The H + H2 barrier driver is `src/bin/h3_barrier.rs`; it reports lambda and omega_b from
the quadratic eigenvalue problem at each saddle. No trajectories have been run on the
ab initio surface.
