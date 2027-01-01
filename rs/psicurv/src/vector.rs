//! Vector couplings to curvature ¼ F^2 (1 + k1 R) + ½ k2 S^{ab} F_ac F_bc + ¼ k3 C^{abcd} F_ab F_cd: their linear contribution to the vector loop in <hh> on a flat background (right side of rs/fluct). Vertices as in fluct::matter: the regulator does not depend on h, Feynman polarizations (the vertices are transverse).
use std::f64::consts::PI;
type M = [[f64; 4]; 4];
fn m(f: impl Fn(usize, usize) -> f64) -> M { std::array::from_fn(|i| std::array::from_fn(|j| f(i, j))) }
fn mul(a: &M, b: &M) -> M { m(|i, j| (0..4).map(|k| a[i][k] * b[k][j]).sum()) }
fn on(a: &M, v: &[f64; 4]) -> [f64; 4] { std::array::from_fn(|i| dot(&a[i], v)) }
fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
/// tr(s F_i(q) F_j(k)^T) for symmetric s, F_i(q)_ab = q_a d_bi - q_b d_ai: all i, j at once.
fn pair(s: &M, q: &[f64; 4], k: &[f64; 4]) -> M { let (sq, sk) = (on(s, q), on(s, k)); let (a, b) = (dot(k, &sq), dot(q, k)); m(|i, j| if i == j { a } else { 0. } - q[j] * sk[i] - k[i] * sq[j] + b * s[i][j]) }
/// L from one vector at external z: [without couplings, k1, k2, k3][spin 2, scalar].
pub fn respond(a: f64, eta: f64, z: f64, n: (usize, usize)) -> [[f64; 2]; 4] {
    let ext = fluct::geom::modes([0., 1.]); let l = z.sqrt(); let mut cut = vec![0., 0.3, 0.8, 1.3, 1.8, 2.6]; if l < 2.6 { cut.push(l); cut.sort_by(f64::total_cmp); } let reg = |y: f64| { let r = a * (-y * y).exp(); (y + r, r, 2. * r * (1. + 2. * y * y)) }; let (rad, ang) = (loops::sum::gauss(n.0), loops::sum::gauss(n.1)); let mut o = [[0.; 2]; 4];
    // wave of momentum l along axis 3: first-order R, S, Weyl (d -> i l) and average second-order R and S
    let p = [0., 0., 0., l]; let geo: Vec<_> = ext.iter().map(|h| { let h = m(|i, j| h[4 * i + j]); let hp: [f64; 4] = std::array::from_fn(|i| (0..4).map(|j| h[i][j] * p[j]).sum()); let r1: f64 = -(0..4).map(|i| p[i] * hp[i]).sum::<f64>(); let ric = m(|i, j| 0.5 * (z * h[i][j] - p[i] * hp[j] - p[j] * hp[i])); let d = |i: usize, j: usize| (i == j) as u8 as f64; let s = m(|i, j| ric[i][j] - 0.25 * r1 * d(i, j));
        let weyl = |a: usize, b: usize, c: usize, e: usize| -0.5 * (p[b] * p[c] * h[a][e] + p[a] * p[e] * h[b][c] - p[a] * p[c] * h[b][e] - p[b] * p[e] * h[a][c]) - 0.5 * (d(a, c) * ric[b][e] + d(b, e) * ric[a][c] - d(a, e) * ric[b][c] - d(b, c) * ric[a][e]) + r1 / 6. * (d(a, c) * d(b, e) - d(a, e) * d(b, c)); let c: Vec<f64> = (0..256).map(|i| weyl(i / 64, i / 16 % 4, i / 4 % 4, i % 4)).collect(); let tr = (0..4).map(|i| h[i][i]).sum::<f64>(); let (h2, hs) = (mul(&h, &h), mul(&h, &s)); (h, r1, s, c, h2, hs, tr) }).collect();
    for w in cut.windows(2) { if w[1] - w[0] < 1e-9 { continue; } for (x, wr) in &rad { let q0 = w[0] + 0.5 * (w[1] - w[0]) * (x + 1.); let y = q0 * q0; let (p0, r, rd) = reg(y); let vel = (rd - eta * r) / (p0 * p0);
        for (t, wt) in &ang { let t = 0.5 * PI * (t + 1.); let q = [0., 0., q0 * t.sin(), q0 * t.cos()]; let k = [0., 0., q[2], q[3] + l]; let y1 = k.iter().map(|x| x * x).sum::<f64>(); let g1 = 1. / reg(y1).0; let wt = 2. * 2. * q0.powi(3) * 0.5 * (w[1] - w[0]) * wr * 0.5 * PI * wt * 2. / PI * t.sin().powi(2) / (16. * PI * PI) * vel;
            let one = pair(&m(|i, j| (i == j) as u8 as f64), &q, &k); for (n, (h, r1, s, c, h2, hs, tr)) in geo.iter().enumerate() { let (s_, wt) = ((n == 5) as usize, if n < 5 { 0.2 * wt } else { wt });
                // second-order <R>, <S> of the wave h cos(px): S^{ab} T_ab on top, hence -h S - S h to the trace; <R_2> = -(w sqrt g R) - for spin 2 -¼ z h h, for the scalar mode +⅛ z h h
                let rr = z * if n < 5 { -0.25 } else { 0.125 };
                // sums over polarizations i: sum F_i F_i^T = 2 q q + q^2, sum tr(a F_i b F_i^T) = (q a q) tr b + (q b q) tr a - 2 (a q)(b q); S traceless
                let (hq, sq) = (on(h, &q), on(s, &q)); let full = |a: &M| 2. * dot(&q, &on(a, &q)) + y * (0..4).map(|i| a[i][i]).sum::<f64>(); let qhq = dot(&q, &hq);
                let u = [0.5 * full(h2) + qhq * tr - dot(&hq, &hq), 0.5 * rr * 6. * y, -full(hs) - dot(&q, &sq) * tr + 2. * dot(&hq, &sq), 0.];
                // C^{abcd} F_ab F_cd = 4 C^{aicj} q_a k_c; q and k lie in the (2, 3) plane
                let (vh, vs) = (pair(h, &q, &k), pair(s, &q, &k)); let mut v = [0.; 4]; for i in 0..4 { for j in 0..4 { let base = -vh[i][j]; let mut w = 0.; for a in 2..4 { for b in 2..4 { w += c[64 * a + 16 * i + 4 * b + j] * q[a] * k[b]; } } for (v, x) in v.iter_mut().zip([0.5 * base, 0.5 * r1 * one[i][j], vs[i][j], 2. * w]) { *v += 2. * base * x; } } }
                for i in 0..4 { o[i][s_] -= wt * (u[i] - g1 * v[i]); } } } } } o
}
#[cfg(test)]
mod tests { use super::*;
    /// Without couplings - the vector loop in fluct; k2 - metric shift, that is the same multiplied by (-z, z/2) (as for sigma2, hh::metric_shift); k1 for spin 2 - the tadpole, three scalars with the same coupling.
    #[test]
    fn known() { let zs = [0.04, 0.5, 2., 9.]; let t = fluct::matter::Table::to(&zs, &[0., 0., 1.], false, 1).mix(fluct::hh::Reg::gauss(1.), 0.); for (z, t) in zs.iter().zip(&t) { for eta in [0., 0.4] { let o = respond(1., eta, *z, (14, 48)); let s = crate::hh::respond(crate::trace::Kind::Scalar, 1., eta, *z, (14, 48)); if eta == 0. { println!("z {z}: {o:?}"); } assert!((o[1][0] / (3. * s[1][0]) - 1.).abs() < 1e-9);
        for i in 0..2 { let e = t[0][i] + eta * t[3][i]; assert!((o[0][i] - e).abs() < 1e-9 * (1. + e.abs()), "{z} {i}: {} {e}", o[0][i]); let e = [-z, 0.5 * z][i] * e; assert!((o[2][i] - e).abs() < 1e-9 * (1e-3 + e.abs()), "{z} {i}: {} {e}", o[2][i]); } } } }
}
