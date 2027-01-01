//! Matter loops with couplings rho, sigma in <hh> on a flat background (right side of the rs/fluct equations): forward scattering of a graviton of momentum q on a field with a closed field line. Vertices - the flat part of wave::Base, the field regulator does not depend on h, as in fluct::matter.
//! L = -c int k (amplitude) x (propagator rate), amplitude = ½ (h^2 vertex) - (h vertex) G (h vertex); couplings are numbers.
use crate::{num::*, trace::Kind, wave::*};
use std::f64::consts::PI;
/// Monomials: 1, c0, c1, c0^2, c0 c1, c1^2.
const MONO: [[f64; 2]; 6] = [[0., 0.], [1., 0.], [-1., 0.], [0., 1.], [0., -1.], [1., 1.]];
type E = [[f64; 4]; 4];
fn flat(m: &[M; 3]) -> [E; 3] { m.each_ref().map(|m| m.map(|r| r.map(|x| x.v[0][0]))) }
fn put(m: &[E; 3], c: [f64; 2], v: &[f64; 4]) -> [f64; 4] { std::array::from_fn(|i| (0..4).map(|j| (m[0][i][j] + c[0] * m[1][i][j] + c[1] * m[2][i][j]) * v[j]).sum()) }
fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
/// L from one field (Dirac or real scalar) at external z: [monomial][spin 2, scalar]; n - nodes in |l| per segment and in angle.
pub fn respond(kind: Kind, a: f64, eta: f64, z: f64, n: (usize, usize)) -> [[f64; 2]; 6] {
    let b = Base::with([1., 0., 0., 0.], 1., [0.; 4], if kind == Kind::Dirac { crate::geo::Geo::vier } else { crate::geo::Geo::kin }, false); let ed: Vec<[[E; 3]; 3]> = b.flat.iter().map(|(e, _)| [6, 4, 2].map(|m| flat(&e[m]))).collect();
    let s = z.sqrt(); let reg = |y: f64| { let r = a * (-y * y).exp(); (y + r, r, 2. * r * (1. + 2. * y * y)) }; let mut cut = vec![0., 0.3, 0.8, 1.3, 1.8, 2.6]; if s < 2.6 { cut.push(s); cut.sort_by(f64::total_cmp); }
    let (rad, ang) = (loops::sum::gauss(n.0), loops::sum::gauss(n.1)); let mut v = [[0.; 2]; 6];
    for w in cut.windows(2) { if w[1] - w[0] < 1e-9 { continue; } for (x, wr) in &rad { let l = w[0] + 0.5 * (w[1] - w[0]) * (x + 1.); let y = l * l; let (p, r, rd) = reg(y);
        // propagator rate with a minus sign and statistics; for Dirac - G_ψ = 1 / sqrt(z P)
        let vel = if kind == Kind::Dirac { -16. * (0.5 * rd / (p * (y * p).sqrt()) - eta * ((p / y).sqrt() - 1.) / p) } else { 2. * (rd - eta * r) / (p * p) };
        for (t, wt) in &ang { let t = 0.5 * PI * (t + 1.); let q = [l * t.cos(), l * t.sin(), 0., 0.]; let k = [q[0] + s, q[1], 0., 0.]; let y1 = dot(&k, &k); let p1 = reg(y1).0; let mid: [f64; 4] = std::array::from_fn(|i| 0.5 * (q[i] + k[i])); let m = -vel * 2. * l.powi(3) * 0.5 * (w[1] - w[0]) * wr * 0.5 * PI * wt * 2. / PI * t.sin().powi(2) / (16. * PI * PI);
            for (i, e) in ed.iter().enumerate() { let m = if i < 5 { 0.2 * m } else { m }; for (v, c) in v.iter_mut().zip(MONO) { let c = [c[0] * z, c[1] * z];
                let amp = if kind == Kind::Dirac { let (u, w) = (put(&e[1], c, &mid), put(&e[2], c, &mid)); 0.5 * dot(&q, &put(&e[0], c, &q)) - (dot(&q, &u) * dot(&k, &w) + dot(&q, &w) * dot(&k, &u) - dot(&q, &k) * dot(&u, &w)) / (y1 * p1).sqrt() } else { 0.5 * dot(&q, &put(&e[0], c, &q)) - dot(&k, &put(&e[1], c, &q)) * dot(&k, &put(&e[2], c, &q)) / p1 };
                v[(i == 5) as usize] += m * amp; } } } } }
    let half = |a: [f64; 2], b: [f64; 2], k: f64| [0, 1].map(|i| 0.5 * (a[i] + k * b[i])); let (a1, b1) = (half(v[1], v[2], -1.), half(v[3], v[4], -1.)); let (a2, b2) = ([0, 1].map(|i| 0.5 * (v[1][i] + v[2][i]) - v[0][i]), [0, 1].map(|i| 0.5 * (v[3][i] + v[4][i]) - v[0][i])); [v[0], a1, b1, a2, [0, 1].map(|i| v[5][i] - v[0][i] - a1[i] - b1[i] - a2[i] - b2[i]), b2]
}
#[cfg(test)]
mod tests { use super::*;
    /// Without couplings - the fluct loops at the same z, with eta and without.
    #[test]
    fn bare() { let zs = [0.04, 0.5, 2., 9.]; for (kind, f, per) in [(Kind::Scalar, 0, 1.), (Kind::Dirac, 1, 2.)] { let mut mix = [0.; 3]; mix[f] = per; let t = fluct::matter::Table::to(&zs, &mix, false, 1).mix(fluct::hh::Reg::gauss(1.), 0.); for (z, t) in zs.iter().zip(&t) { for eta in [0., 0.4] { let o = respond(kind, 1., eta, *z, (14, 48))[0]; for s in 0..2 { let e = t[0][s] + eta * t[1 + f][s]; assert!((o[s] - e).abs() < 1e-9 * (1. + e.abs()), "{kind:?} z {z} eta {eta} mode {s}: {} vs {e}", o[s]); } } } } }
    /// The second coupling is a metric shift: first-order S^{ab} equals ½ z h for spin 2 and -¼ z h for the scalar mode, the second-order trace is minus h S. So the term linear in it is the loop without couplings x (-z, z / 2) for a scalar and x (-2 z, z) for Dirac.
    /// The first coupling for spin 2 enters only through the tadpole sqrt g R, that is through the shift of M_F; 192 pi^2 w = -M_F (at dM_F = -60 w grows), so L = -z dM_F / 96 pi^2.
    #[test]
    fn metric_shift() { for (kind, k) in [(Kind::Scalar, 1.), (Kind::Dirac, 2.)] { for eta in [0., 0.4] { let m = -crate::trace::mass(kind, 1., eta, None) / (96. * PI * PI); for z in [0.04, 0.5, 2., 9.] { let o = respond(kind, 1., eta, z, (14, 48)); for (s, c) in [-k * z, 0.5 * k * z].into_iter().enumerate() { let e = c * o[0][s]; assert!((o[2][s] - e).abs() < 1e-8 * (1. + e.abs()), "{kind:?} z {z} mode {s}: {} vs {e}", o[2][s]); } assert!((o[1][0] - z * m).abs() < 1e-5 * z * (1. + m.abs()), "{kind:?} z {z} eta {eta}: {} vs {}", o[1][0], z * m); } } } }
    /// Scalar mode at z = 2, eta = 0 against an independent calculation on the diagonal metric e^{2 s_i a cos px}: R and S^{ab} up to second order - from the Ricci formulas, without geo.
    #[test]
    fn diagonal_metric() { for (kind, v) in [(Kind::Scalar, vec![(1, -1.4018e-3), (3, 2.2299e-2)]), (Kind::Dirac, vec![(1, 8.4984e-3), (3, -0.20915), (4, -1.3024e-2), (5, 2.1368e-3)])] { let o = respond(kind, 1., 0., 2., (14, 48)); for (m, e) in v { assert!((o[m][1] / e - 1.).abs() < 1e-4, "{kind:?} monomial {m}: {} vs {e}", o[m][1]); } for m in [3, 4] { assert!(o[m][0].abs() < 1e-12, "spin 2 has no first-order R"); } } }
}
