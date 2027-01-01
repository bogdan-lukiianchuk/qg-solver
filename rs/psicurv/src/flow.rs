//! Equations for rho1, rho2, rho_y at the fixed point and y'/y.
//! (2 + eta_ψ) rho_i + B_i(rho) = 0, eta_ψ = - dZ(rho); (2 - m(rho)) rho_y + B_y = 0, m - the Yukawa loop; y'/y = eta_ψ + eta_phi / 2 + m. B - coefficients of the curvature operators after subtracting the form factors D-slash^3 and phi ψ-bar D-slash^2 ψ.
use crate::{point::*, sphere, wave::*};
pub struct Grids { a: Grid, b: Grid, c: Grid }
impl Grids {
    pub fn new(nt: usize, nf: usize) -> Grids { std::thread::scope(|s| { let b = s.spawn(move || Grid::new(Conf::B, nt, nf)); let (a, c) = (Grid::new(Conf::A, nt, 1), Grid::new(Conf::C, nt, 1)); Grids { a, b: b.join().unwrap(), c } }) }
}
type P10 = [f64; 10];
/// Polynomials in rho1, rho2 at eta_ψ = 0 and 1 in the ψ regulator: dZ, B1, B2, slopes Z1, Y1 and mass: [without rho_y, with rho_y] at R^0 and R^1.
#[derive(Clone, Debug)]
pub struct Coef { pub z: [P10; 2], pub b1: [P10; 2], pub b2: [P10; 2], pub z1: [P10; 2], pub y1: [[P10; 2]; 2] }
pub fn poly(v: &P10, r: [f64; 2]) -> f64 { MON.iter().zip(v).map(|(m, v)| v * r[0].powi(m.0 as i32) * r[1].powi(m.1 as i32)).sum() }
pub const G: f64 = 1. / (16. * std::f64::consts::PI * std::f64::consts::PI);
/// Does not depend on p.eta: the answer is linear in eta_ψ and is taken at 0 and 1.
pub fn coef(p: &Point, g: &Grids, n: usize) -> Coef {
    let zero = [[0.; 10]; 2]; let mut o = Coef { z: zero, b1: zero, b2: zero, z1: zero, y1: [zero; 2] };
    for e in 0..2 { let q = Point { eta: e as f64, ..p.clone() }; let (mut c1, mut c12, mut c123) = ([0.; 10], [0.; 10], [0.; 10]);
        for (z, w) in p.line(n, 0.) { let f = q.fs(z); let (a, b, c) = (g.a.eval(&f), g.b.eval(&f), g.c.eval(&f)); let m = g.a.mass(&f); let w = w * G; for k in 0..10 { o.z[e][k] += w * z * a[0][k][0].v[1][1]; o.z1[e][k] += w * a[0][k][0].v[1][3]; c1[k] += w * a[1][k][0].v[1][3]; c12[k] += w * b[1][k][1].v[1][3]; c123[k] += w * c[1][k][0].v[1][3]; for i in 0..2 { o.y1[i][e][k] += w * m[i][k].v[1][2]; } } }
        for k in 0..10 { let z1 = o.z1[e][k]; let (c2, c3) = (c12[k] - c1[k], c123[k] - c12[k]); o.b2[e][k] = (c3 - z1) / 2.; o.b1[e][k] = (c2 + z1 / 2. + o.b2[e][k] / 2.) / 6.; } }
    o
}
/// Mass on the sphere: [[at R^0, at R^1] without rho_y, same with rho_y], slope already subtracted.
pub fn mass(p: &Point, c: &Coef, n: usize, r: [f64; 2], eta: f64) -> [[f64; 2]; 2] {
    let q = Point { eta, ..p.clone() }; let mut o = [[0.; 2]; 2]; for (y, w) in p.line(n, 0.) { let e = sphere::eval(&q.fy(y), r[0], r[1]); for i in 0..2 { for k in 0..2 { o[i][k] += G * w * e[i + 1].v[1][2 * k]; } } }
    for i in 0..2 { o[i][1] -= at(&c.y1[i], r, eta) / 3.; } o
}
/// Coefficients at a given eta_ψ.
pub fn mix(v: &[P10; 2], e: f64) -> P10 { std::array::from_fn(|k| v[0][k] + e * (v[1][k] - v[0][k])) }
/// Polynomial at a given eta_ψ (linear in it).
pub fn at(v: &[P10; 2], r: [f64; 2], eta: f64) -> f64 { let (a, b) = (poly(&v[0], r), poly(&v[1], r)); a + eta * (b - a) }
/// Self-consistent eta_ψ = - dZ(rho, eta_ψ).
pub fn eta(c: &Coef, r: [f64; 2]) -> f64 { let (a, b) = (poly(&c.z[0], r), poly(&c.z[1], r)); -a / (1. + b - a) }
/// Left sides of the equations; k - share of the loops at rho (the source is full anyway), k = 0 - dimension only.
fn left(c: &Coef, r: [f64; 2], k: f64) -> [f64; 2] { let e = eta(c, [k * r[0], k * r[1]]); [&c.b1, &c.b2].map(|b| at(b, [k * r[0], k * r[1]], e)).iter().zip(r).map(|(b, r)| (2. + e) * r + b).collect::<Vec<_>>().try_into().unwrap() }
/// Solution continued continuously from rho = - source / 2; None - the branch ended before k = 1.
pub fn solve(c: &Coef) -> Result<[f64; 2], (f64, [f64; 2])> {
    let mut r = [0.; 2]; let n = 400; for i in 0..=n { let k = i as f64 / n as f64; let mut ok = false; let old = r;
        for _ in 0..40 { let f = left(c, r, k); let h = 1e-6; let j: [[f64; 2]; 2] = std::array::from_fn(|m| { let mut a = r; let mut b = r; a[m] += h; b[m] -= h; let (x, y) = (left(c, a, k), left(c, b, k)); [(x[0] - y[0]) / (2. * h), (x[1] - y[1]) / (2. * h)] }); let det = j[0][0] * j[1][1] - j[1][0] * j[0][1]; let d = [(f[0] * j[1][1] - f[1] * j[1][0]) / det, (f[1] * j[0][0] - f[0] * j[0][1]) / det]; r = [r[0] - d[0], r[1] - d[1]]; if d[0].abs() + d[1].abs() < 1e-11 * (1. + r[0].abs() + r[1].abs()) { ok = true; break; } }
        if !ok || (i > 0 && (r[0] - old[0]).hypot(r[1] - old[1]) > 0.2 * (1. + old[0].hypot(old[1]))) { return Err((k, old)); } }
    Ok(r)
}
/// rho_y from the equation at given rho; the root smaller in modulus. m0 + rho_y m1 - the Yukawa loop.
pub fn yukawa(m: &[[f64; 2]; 2]) -> f64 { let (a, b, c) = (-m[1][0], 2. - m[0][0] + m[1][1], m[0][1]); let d = b * b - 4. * a * c; if d < 0. { return f64::NAN; } -2. * c / (b + b.signum() * d.sqrt()) }
