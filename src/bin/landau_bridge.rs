//! Reproduce the field-bridge energies. Individual cases checkpoint in target.
use serde_json::{json, Value};
use std::{fs, path::PathBuf};
use strongfield::{
    basis::{Nucleus, B0_GAUSS, BOHR_TO_PM, HARTREE_TO_EV},
    landau_full::*,
};

fn dimer(r: f64, theta: i32) -> Vec<Nucleus> {
    let a = (theta as f64).to_radians();
    let z = if theta == 90 { 0. } else { r * 0.5 * a.cos() };
    [-1., 1.]
        .iter()
        .map(|&s| Nucleus::new(1, [s * r * 0.5 * a.sin(), 0., s * z]))
        .collect()
}
fn atom(b: f64) -> Result<Value, String> {
    let fields = [1., 10., 100., 1000., 10000., 2.25, 1e12 / B0_GAUSS];
    let idx = fields
        .iter()
        .position(|&f| (f - b).abs() < 1e-6)
        .ok_or("unknown atomic field")?;
    let reference_s = [
        Some(-0.831168896733),
        Some(-1.747797163714),
        Some(-3.789804236305),
        Some(-7.662423247755),
        None,
        None,
        None,
    ];
    let reference_p = [
        Some(-0.456597058424),
        Some(-1.12542234184),
        Some(-2.634760661),
        Some(-5.6384202),
        None,
        None,
        None,
    ];
    let mut rows = vec![];
    let length = if b < 5. {
        30.
    } else if b <= 10. {
        20.
    } else if b <= 100. {
        13.
    } else {
        9.
    };
    for (n_max, nz) in [(2, 40), (8, 72), (20, 112), (36, 144)] {
        for (m, refs) in [(0, &reference_s), (-1, &reference_p)] {
            let cfg = Basis {
                b,
                n_max,
                m_min: m,
                m_max: m,
                nz,
                length,
            };
            let h = OneBody::new(cfg, &[Nucleus::new(1, [0.; 3])])?;
            let sol = h.lowest(None, 5e-8)?;
            let e = sol.energy - b / 2.;
            rows.push(json!({"basis":cfg,"m":m,"energy_ha":e,"reference_ha":refs[idx],"residual_ha":sol.residual}));
        }
    }
    Ok(json!(rows))
}
/// Both comparison values are variational upper bounds to the exact energy
/// at the tabulated separation: the trial function of Lopez Vieyra and
/// Turbiner (their E_b in Ry) and `scripts/h2plus_london_gaussians.py`.
fn ion(b: f64, theta: i32) -> Result<Value, String> {
    let (r, eb, gaussians) = match (b as i32, theta) {
        (1, 0) => (1.752, 1.94991, -0.974988),
        (1, 45) => (1.667, 1.918494, -0.962126),
        (1, 90) => (1.635, 1.89911, -0.950511),
        (10, 0) => (0.957, 4.34976, -2.174986),
        (10, 45) => (0.812, 3.97670, -2.009217),
        (10, 90) => (0.772, 3.76830, -1.888334),
        (100, 0) => (0.448, 10.2904, -5.146079),
        (100, 45) => (0.337, 8.29520, -4.196150),
        (100, 90) => (0.320, 7.26543, -3.656674),
        _ => return Err("unknown ion case".into()),
    };
    let nuclei = dimer(r, theta);
    let mut rows = vec![];
    for (n, m, nz) in [(3, 3, 40), (7, 6, 60), (12, 9, 80)] {
        let m = if theta == 0 { 0 } else { m };
        let cfg = Basis {
            b,
            n_max: n,
            m_min: -m,
            m_max: m,
            nz,
            length: if b == 1. {
                20.
            } else if b == 10. {
                12.
            } else {
                8.
            },
        };
        let h = OneBody::new(cfg, &nuclei)?;
        let sol = h.lowest(None, 2e-8)?;
        rows.push(json!({"basis":cfg,"theta_deg":theta,"r_bohr":r,"energy_ha":sol.energy+h.nuclear_energy-b/2.,
            "trial_function_bound_ha":-eb/2.,"london_gaussian_bound_ha":gaussians,"residual_ha":sol.residual}));
    }
    Ok(json!(rows))
}
fn cut_radius(b: f64) -> f64 {
    if b == 1. {
        2.578
    } else if b == 2.25 {
        92. / BOHR_TO_PM
    } else if b == 10. {
        0.82
    } else if b == 50. {
        0.48
    } else {
        0.38
    }
}
fn pi_reference(b: f64) -> Option<f64> {
    match b as i32 {
        10 => Some(-3.466244),
        50 => Some(-6.383491),
        100 => Some(-8.236318),
        _ => None,
    }
}

fn molecule(b: f64, theta: i32, level: usize) -> Result<Value, String> {
    let (n, m, nz, rank) = [(2, 2, 28, 2), (5, 4, 40, 3), (9, 6, 52, 4)][level];
    let cfg = Basis {
        b,
        n_max: n,
        m_min: -m,
        m_max: m,
        nz,
        length: if b < 5. {
            18.
        } else if b <= 10. {
            12.
        } else {
            8.
        },
    };
    let mut rows = vec![];
    // Matched singlet/triplet cuts at the perpendicular London test separation.
    let r = cut_radius(b);
    let geom = dimer(r, theta);
    let h = OneBody::new(cfg, &geom)?;
    let binding = if b < 5. {
        1.
    } else if b == 10. {
        2.
    } else {
        4.
    };
    let mut orbitals = sturmians(cfg, &geom, rank, binding)?;
    if theta == 90 {
        add_dimer_orbitals(&h, &mut orbitals)?;
    }
    let ints = Interaction::new(cfg, orbitals)?;
    let displaced = OneBody::new(cfg, &geom[..1])?;
    let atom_projected = displaced
        .project(&ints.orbitals)?
        .symmetric_eigen()
        .eigenvalues
        .min()
        - b / 2.;
    let atom_primitive = displaced.lowest(None, 2e-8)?.energy - b / 2.;
    let mut states = vec![(false, 0), (true, 0)];
    if theta == 0 && b >= 10. {
        states.push((true, -1));
    }
    for (triplet, total_m) in states {
        let eta = if triplet { -1 } else { 1 };
        let sector = Sector {
            triplet,
            total_m: (theta == 0).then_some(total_m),
            inversion: Some(eta),
            z_parity: (theta == 90).then_some(1),
        };
        let state = ints.two_electron_ci(&h, sector, 2e-8)?;
        rows.push(json!({"basis":cfg,"theta_deg":theta,"r_bohr":r,"triplet":triplet,"M":sector.total_m,"rank_per_parity":rank,
            "detmer_reference_ha":if total_m==-1 {pi_reference(b)}else{None},"atom_projected_down_ha":atom_projected,"atom_primitive_down_ha":atom_primitive,"orbitals":ints.orbitals.len(),"configurations":state.configurations,"energy_ha":state.energy,"residual_ha":state.residual}));
    }
    Ok(json!(rows))
}
fn london(b: f64, theta: i32) -> Result<Value, String> {
    use nalgebra::DMatrix;
    use num_complex::Complex64 as C;
    use strongfield::{
        basis::{AngularBasis, BasisSet, MagneticField},
        fci::{run_fci, transform_ao_to_mo},
        integrals::compute_molecular_integrals,
        scf::canonical_orthogonalizer,
    };
    let field = MagneticField::along_z(b);
    let r = cut_radius(b);
    let geom = dimer(r, theta);
    let basis = BasisSet::build(&geom, "un-aug-cc-pvtz", &field, AngularBasis::Cartesian)?;
    let ints = compute_molecular_integrals(&basis, &geom, &field, 1e-14);
    let x = canonical_orthogonalizer(&ints.overlap, 1e-9);
    let n = basis.len();
    // Diagonalize commuting symmetry operators jointly. In the axial case
    // use Lz + 8 Pz. In the perpendicular case use C2(z) + 8 Pz.
    let mut label = DMatrix::<C>::zeros(n, n);
    for (j, ao) in basis.aos.iter().enumerate() {
        let (coeff, g) = &ao.primitives[0];
        let [lx, ly, lz] = g.angular;
        let find = |center, powers| {
            basis
                .aos
                .iter()
                .position(|a| {
                    a.atom_idx == center
                        && a.primitives[0].1.angular == powers
                        && a.primitives[0].1.exponents == g.exponents
                })
                .unwrap()
        };
        let zref = if theta == 0 {
            1 - ao.atom_idx
        } else {
            ao.atom_idx
        };
        label[(find(zref, g.angular), j)] += C::from(if lz % 2 == 0 { 8. } else { -8. });
        if theta == 0 {
            for (mult, pow) in [
                (ly as i32, [lx + 1, ly.saturating_sub(1), lz]),
                (-(lx as i32), [lx.saturating_sub(1), ly + 1, lz]),
            ] {
                if mult != 0 {
                    let i = find(ao.atom_idx, pow);
                    let (c2, g2) = &basis.aos[i].primitives[0];
                    label[(i, j)] += C::new(0., -(mult as f64) * coeff * g.norm / (c2 * g2.norm));
                }
            }
        } else {
            label[(find(1 - ao.atom_idx, g.angular), j)] +=
                C::from(if (lx + ly) % 2 == 0 { 1. } else { -1. });
        }
    }
    let sym = x.adjoint() * &ints.overlap * label * &x;
    if (&sym - sym.adjoint()).norm() > 1e-7 {
        return Err("non-Hermitian London symmetry representation".into());
    }
    let eig = sym.symmetric_eigen();
    let mut m = vec![];
    let mut z = vec![];
    for &v in eig.eigenvalues.iter() {
        if (v - v.round()).abs() > 1e-7 {
            return Err("incomplete Gaussian rotation block".into());
        }
        let parity = if v > 0. { 1 } else { -1 };
        z.push(parity);
        m.push(v.round() as i32 - 8 * parity);
    }
    let mo = transform_ao_to_mo(&ints, &(x * eig.eigenvectors));
    let h = DMatrix::from_fn(mo.n_mo, mo.n_mo, |p, q| mo.h(p, q));
    let atom = [Nucleus::new(1, [0.; 3])];
    let ba = BasisSet::build(&atom, "un-aug-cc-pvtz", &field, AngularBasis::Cartesian)?;
    let ia = compute_molecular_integrals(&ba, &atom, &field, 1e-14);
    let eh = run_fci(&ia, 0, 1, &field, 1, 1e-9, None)?.energies_total[0];
    let mut rows = vec![];
    let mut states = vec![(false, 0), (true, 0)];
    if theta == 0 && b >= 10. {
        states.push((true, -1));
    }
    for (triplet, total_m) in states {
        let inv = if triplet { -1 } else { 1 };
        let mut configs = vec![];
        for p in 0..mo.n_mo {
            for q in 0..=p {
                if triplet && p == q {
                    continue;
                }
                let zp = z[p] * z[q];
                if (theta == 0
                    && m[p] + m[q] == total_m
                    && zp * (if total_m % 2 == 0 { 1 } else { -1 }) == inv)
                    || (theta == 90 && m[p] * m[q] == inv && zp == 1)
                {
                    configs.push((p, q));
                }
            }
        }
        let sol =
            exchange_adapted_ci(&h, &configs, triplet, |p, q, r, s| mo.eri(p, q, r, s), 2e-8)?;
        let energy = sol.energy + ints.e_nuc + if triplet { -b } else { 0. };
        rows.push(json!({"b":b,"theta_deg":theta,"r_bohr":r,"triplet":triplet,"M":(theta==0).then_some(total_m),"energy_ha":energy,"atom_down_ha":eh,
            "residual_ha":sol.residual,"basis":"un-aug-cc-pvtz Cartesian","configurations":configs.len()}));
    }
    Ok(json!(rows))
}

fn centered(mut geom: Vec<Nucleus>) -> Vec<Nucleus> {
    let charge: f64 = geom.iter().map(|n| n.charge).sum();
    for j in 0..3 {
        let c: f64 = geom.iter().map(|n| n.charge * n.position[j]).sum::<f64>() / charge;
        for n in &mut geom {
            n.position[j] -= c;
        }
    }
    geom
}
/// He at the origin before removing charge translation. Fix the azimuth of the
/// exchanging H. The fifth coordinate tilts the spectator out of the xz plane.
fn trimer(u: &[f64]) -> Vec<Nucleus> {
    centered(vec![
        Nucleus::new(1, [u[0], u.get(4).copied().unwrap_or(0.), u[1]]),
        Nucleus::new(2, [0.; 3]),
        Nucleus::new(1, [u[2], 0., u[3]]),
    ])
}
fn point(
    surface: &Surface<'_>,
    electrons: usize,
    x: &[f64],
    geom: &impl Fn(&[f64]) -> Vec<Nucleus>,
) -> Result<(f64, nalgebra::DVector<f64>), String> {
    let nuclei = geom(x);
    let hf = surface.hf(&nuclei, 0, electrons, 2e-7)?;
    let grad = surface.gradient(&nuclei, &hf.density)?;
    // All geometry maps in this study are affine after fixing translations.
    let g = nalgebra::DVector::from_fn(x.len(), |i, _| {
        let mut u = x.to_vec();
        u[i] += 1.;
        geom(&u)
            .iter()
            .zip(&nuclei)
            .zip(&grad)
            .map(|((a, b), g)| {
                (0..3)
                    .map(|k| (a.position[k] - b.position[k]) * g[k])
                    .sum::<f64>()
            })
            .sum()
    });
    Ok((hf.energy, g))
}
fn curvature(
    x: &nalgebra::DVector<f64>,
    eval: &impl Fn(&[f64]) -> Result<(f64, nalgebra::DVector<f64>), String>,
) -> Result<nalgebra::DMatrix<f64>, String> {
    let step = 0.00025;
    let mut h = nalgebra::DMatrix::zeros(x.len(), x.len());
    for i in 0..x.len() {
        let mut u = x.clone();
        u[i] += step;
        let (_, plus) = eval(u.as_slice())?;
        u[i] -= 2. * step;
        let (_, minus) = eval(u.as_slice())?;
        h.set_column(i, &((plus - minus) / (2. * step)));
    }
    Ok((&h + h.transpose()) * 0.5)
}
struct Stationary {
    x: nalgebra::DVector<f64>,
    energy: f64,
    gradient: f64,
    curvatures: Vec<f64>,
    mode: nalgebra::DVector<f64>,
}
fn stationary(
    surface: &Surface<'_>,
    electrons: usize,
    initial: &[f64],
    saddle: bool,
    geom: impl Fn(&[f64]) -> Vec<Nucleus>,
) -> Result<Stationary, String> {
    use nalgebra::{DMatrix, DVector};
    let mut x = DVector::from_column_slice(initial);
    let eval = |u: &[f64]| point(surface, electrons, u, &geom);
    let (mut e, mut g) = eval(x.as_slice())?;
    let mut h = curvature(&x, &eval)?;
    for iter in 0..48 {
        if iter > 0 && (iter % 6 == 0 || g.amax() < 8e-4) {
            h = curvature(&x, &eval)?;
        }
        let eig = h.clone().symmetric_eigen();
        let mut ix: Vec<_> = (0..x.len()).collect();
        ix.sort_by(|&i, &j| eig.eigenvalues[i].total_cmp(&eig.eigenvalues[j]));
        let ev: Vec<_> = ix.iter().map(|&i| eig.eigenvalues[i]).collect();
        if g.amax() < 8e-4 && ev.iter().filter(|&&v| v < -1e-3).count() == usize::from(saddle) {
            return Ok(Stationary {
                x,
                energy: e,
                gradient: g.amax(),
                curvatures: ev,
                mode: eig.eigenvectors.column(ix[0]).into_owned(),
            });
        }
        let mut dx = DVector::zeros(x.len());
        for (j, &i) in ix.iter().enumerate() {
            let v = eig.eigenvectors.column(i);
            let uphill = saddle && j == 0;
            dx +=
                v * (v.dot(&g) * if uphill { 1. } else { -1. } / eig.eigenvalues[i].abs().max(2.));
        }
        if dx.norm() > 0.065 {
            dx *= 0.065 / dx.norm();
        }
        let mut accepted = None;
        for _ in 0..12 {
            let u = &x + &dx;
            let (en, gn) = eval(u.as_slice())?;
            if saddle || en <= e + 1e-11 {
                accepted = Some((u, en, gn));
                break;
            }
            dx *= 0.5;
        }
        let (u, en, gn) = accepted.ok_or("minimum line search exhausted")?;
        let xi = &gn - &g - &h * &dx;
        let a = dx.norm_squared();
        let b = xi.dot(&dx);
        // Powell symmetric Broyden update between numerical force Hessians.
        if a > 1e-17 {
            let update: DMatrix<f64> = (&xi * dx.transpose() + &dx * xi.transpose()) / a
                - (&dx * dx.transpose()) * (b / (a * a));
            h += update;
        }
        e = en;
        g = gn;
        x = u;
        eprintln!(
            "geometry {iter}: E {e:.8} |g|max {:.3e} at {:?}",
            g.amax(),
            x.as_slice()
        );
    }
    Err(format!(
        "stationary point unconverged, E={e}, gradient={}, coordinates={:?}",
        g.amax(),
        x.as_slice()
    ))
}
fn swap(level: usize) -> Result<Value, String> {
    let b = 1e12 / B0_GAUSS;
    let (m, nz, rank) = [(4, 34, 2), (5, 48, 3)][level];
    let cfg = Basis {
        b,
        n_max: 1,
        m_min: -m,
        m_max: 1,
        nz,
        length: 5.,
    };
    let reference = trimer(&[0., -0.25, 0., 0.25]);
    let ints = Interaction::for_surface(cfg, sturmians(cfg, &reference, rank, 9.)?, 0.85)?;
    let surface = Surface::new(&ints)?;
    let axial_hheh = stationary(&surface, 4, &[0.25], false, |x| {
        trimer(&[0., -x[0], 0., x[0]])
    })?;
    let axial_hehh = stationary(&surface, 4, &[0.50, 0.24], false, |x| {
        trimer(&[0., -x[0], 0., -x[1]])
    })?;
    let min_hheh_3d = stationary(&surface, 4, &[-0.046, -0.239, 0.046, 0.239], false, trimer)?;
    let min_hehh_3d = stationary(&surface, 4, &[0.101, -0.431, 0.056, -0.217], false, trimer)?;
    let mut frag = vec![];
    for (diatom, other) in [([1, 2], 1), ([1, 1], 2)] {
        let geom = |x: &[f64]| {
            centered(vec![
                Nucleus::new(diatom[0], [0., 0., 0.]),
                Nucleus::new(diatom[1], [0., 0., x[0]]),
            ])
        };
        let opt = stationary(
            &surface,
            (diatom[0] + diatom[1]) as usize,
            &[0.25],
            false,
            geom,
        )?;
        let atomic = surface.hf(&[Nucleus::new(other, [0.; 3])], 0, other as usize, 2e-7)?;
        frag.push(json!({"diatom":diatom,"atom":other,"r_bohr":opt.x[0],"atom_ha":atomic.energy,"diatom_ha":opt.energy,
            "delta_vs_3d_hheh_ev":(opt.energy+atomic.energy-min_hheh_3d.energy)*HARTREE_TO_EV,
            "delta_vs_axial_hheh_ev":(opt.energy+atomic.energy-axial_hheh.energy)*HARTREE_TO_EV}));
    }
    let saddle = stationary(&surface, 4, &[-0.025, -0.28, 0.17, 0.0], true, trimer)?;
    let mut coords = saddle.x.as_slice().to_vec();
    coords.push(0.);
    let (_, g) = point(&surface, 4, &coords, &trimer)?;
    let h = curvature(&nalgebra::DVector::from_column_slice(&coords), &|u| {
        point(&surface, 4, u, &trimer)
    })?;
    let mut ev = h.symmetric_eigen().eigenvalues.as_slice().to_vec();
    ev.sort_by(f64::total_cmp);
    if ev.iter().filter(|&&v| v < 0.).count() != 1 {
        return Err(format!("full internal Hessian has wrong index: {ev:?}"));
    }
    let hf = surface.hf(&trimer(&coords), 0, 4, 2e-7)?;
    let (hartree, n1) = surface.polarization(&hf.density);
    let mut descents = vec![];
    for sign in [-1., 1.] {
        let start = &saddle.x + &saddle.mode * (sign * 0.04);
        let end = stationary(&surface, 4, start.as_slice(), false, trimer)?;
        descents.push(json!({"coordinates":end.x.as_slice(),"energy_ha":end.energy}));
    }
    let ends: Vec<_> = descents
        .iter()
        .map(|d| d["energy_ha"].as_f64().unwrap())
        .collect();
    if ![min_hheh_3d.energy, min_hehh_3d.energy]
        .iter()
        .all(|&e| ends.iter().any(|&f| (e - f).abs() < 5e-5))
    {
        return Err(format!(
            "unstable mode did not connect both 3D sequence minima ({}, {}): {ends:?}",
            min_hheh_3d.energy, min_hehh_3d.energy
        ));
    }
    Ok(
        json!({"basis":cfg,"rank_per_parity":rank,"orbitals":ints.orbitals.len(),"electrons_down":4,"method":"UHF",
        "HHeH_axial":{"energy_ha":axial_hheh.energy,"r_bohr":axial_hheh.x[0],"gradient":axial_hheh.gradient,"axial_curvatures":axial_hheh.curvatures},
        "HeHH_axial":{"energy_ha":axial_hehh.energy,"H_relative_to_He_bohr":[-axial_hehh.x[0],-axial_hehh.x[1]],"gradient":axial_hehh.gradient},
        "HHeH_3d":{"energy_ha":min_hheh_3d.energy,"coordinates_bohr":min_hheh_3d.x.as_slice(),"gradient":min_hheh_3d.gradient,"curvatures":min_hheh_3d.curvatures,
            "buckling_stabilization_ev":(axial_hheh.energy-min_hheh_3d.energy)*HARTREE_TO_EV},
        "HeHH_3d":{"energy_ha":min_hehh_3d.energy,"coordinates_bohr":min_hehh_3d.x.as_slice(),"gradient":min_hehh_3d.gradient,"curvatures":min_hehh_3d.curvatures,
            "buckling_stabilization_ev":(axial_hehh.energy-min_hehh_3d.energy)*HARTREE_TO_EV},
        "isomer_splitting_3d_ev":(min_hehh_3d.energy-min_hheh_3d.energy)*HARTREE_TO_EV,
        "saddle":{"nuclei":trimer(&coords),"gradient_max_ha_per_bohr":g.amax(),"internal_hessian_ha_per_bohr2":ev,
            "energy_ha":hf.energy,"barrier_from_hheh_3d_ev":(hf.energy-min_hheh_3d.energy)*HARTREE_TO_EV,
            "barrier_from_hehh_3d_ev":(hf.energy-min_hehh_3d.energy)*HARTREE_TO_EV,
            "nonzero_transfer_hartree_ha":hartree,
            "higher_radial_population":n1,"downhill_minima":descents},"neutral_scission":frag}),
    )
}

fn run_case(id: &str) -> Result<Value, String> {
    let s: Vec<_> = id.split('_').collect();
    match s.as_slice() {
        ["swap", l] => swap(l.parse().map_err(|_| "bad swap level")?),
        ["london", b, t] => london(
            b.parse().map_err(|_| "bad field")?,
            t.parse().map_err(|_| "bad angle")?,
        ),
        ["H", b] => atom(b.parse().map_err(|_| "bad field")?),
        ["ion", b, t] => ion(
            b.parse().map_err(|_| "bad field")?,
            t.parse().map_err(|_| "bad angle")?,
        ),
        ["ci", b, t, l] => molecule(
            b.parse().map_err(|_| "bad field")?,
            t.parse().map_err(|_| "bad angle")?,
            l.parse().map_err(|_| "bad level")?,
        ),
        _ => Err(format!("unknown case {id}")),
    }
}
fn cases() -> Vec<String> {
    let mut cases = vec![];
    for b in [1., 2.25] {
        for t in [0, 90] {
            cases.push(format!("london_{b}_{t}"));
        }
    }
    for b in [1., 2.25, 10., 100., 1000., 10000., 1e12 / B0_GAUSS] {
        cases.push(format!("H_{b}"));
    }
    for b in [10, 50, 100] {
        cases.push(format!("london_{b}_0"));
    }
    for b in [1, 10, 100] {
        for t in [0, 45, 90] {
            cases.push(format!("ion_{b}_{t}"));
        }
    }
    for b in [1., 2.25, 10., 50., 100.] {
        for t in [0, 90] {
            for l in 0..3 {
                cases.push(format!("ci_{b}_{t}_{l}"));
            }
        }
    }
    cases.extend(["swap_0".to_string(), "swap_1".to_string()]);
    cases
}
fn study(filter: &str) -> Result<(), String> {
    let checkpoint = PathBuf::from("target/landau-bridge");
    fs::create_dir_all(&checkpoint).map_err(|e| e.to_string())?;
    let all = cases();
    let mut records = serde_json::Map::new();
    let mut matched = false;
    for id in &all {
        let path = checkpoint.join(format!("{id}.json"));
        if filter == "all" || id.starts_with(filter) {
            matched = true;
            if !path.exists() {
                eprintln!("computing {id}");
                let v = run_case(id)?;
                let tmp = path.with_extension(format!("{}.tmp", std::process::id()));
                fs::write(&tmp, serde_json::to_vec(&v).unwrap()).map_err(|e| e.to_string())?;
                fs::rename(tmp, &path).map_err(|e| e.to_string())?;
                eprintln!("finished {id}");
            }
        }
        if filter == "collect" || filter == "all" {
            let bytes = fs::read(path).map_err(|e| format!("{id}: {e}"))?;
            records.insert(
                id.clone(),
                serde_json::from_slice::<Value>(&bytes).map_err(|e| e.to_string())?,
            );
        }
    }
    if !records.is_empty() {
        fs::create_dir_all("results").map_err(|e| e.to_string())?;
        let output = json!({"units":"Hartree, bohr, atomic magnetic field","spin_g":2,"hartree_ev":HARTREE_TO_EV,"cases":records});
        fs::write(
            "results/landau_bridge_and_swap.json",
            serde_json::to_string_pretty(&output).unwrap() + "\n",
        )
        .map_err(|e| e.to_string())?;
    } else if !matched {
        return Err(format!("no case matching {filter}"));
    }
    Ok(())
}
fn main() -> Result<(), String> {
    study(&std::env::args().nth(1).unwrap_or_else(|| "all".into()))
}
#[test]
#[ignore = "production Landau structure calculation"]
fn calculate() {
    study(&std::env::var("LANDAU_CASE").unwrap_or_else(|_| "all".into())).unwrap();
}
