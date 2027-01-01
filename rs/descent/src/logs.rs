//! S_C and S_D near zero: everything in them that is not smooth in z = p^2 is known exactly.
//! S_C = L (C(z) - C(0)) + Q (C(z) - C(0))^2 + (L / 6)(D(z) - D(0)) + G z C'(z) + 192 pi^2 eps D'(z) + b_C z ln z + smooth part, S_D = 1920 pi^2 eps D'(z) + b_D z ln z + smooth part; the next non-smooth term is z^2 ln z.
//! z ln z is born at p << q << 1: the propagator with regulator is constant there, only the projectors onto modes are nonlocal. The vertices w and -nabla^2 are of second degree in momenta, C and D of fourth, so the term p^6 ln p in the trace corresponds to one second-order insertion in the wave; A - residues of its average over directions of q (term p^6 / q^4) at b = inf.
//! L, Q and G - slow curvature of the wave R: in the Hessian w -> w + C(p^2) R, the direct term C(p^2) R^2 delta^2 sqrt g and C'(p^2) R^2 <delta^2 (-nabla^2)>.
use crate::{asym::{scalar_mode, shift}, engine::NB, flow::{ratio, NEAR}, mf::scalar, tables::{dphi, phi}};
/// Rows - S_C and S_D: -nabla^2 on TT and on the scalar, vertex w on TT and the scalar, its derivative in c = (1 - s) / 2, ghosts.
const A: [[f64; 7]; 2] = [[-25. / 18., -85. / 36., 5. / 12., 7. / 12., -5. / 4., -1., -1. / 4.], [17. / 108., -31. / 540., 1. / 36., -13. / 360., -1. / 36., -1. / 45., 1. / 120.]];
#[derive(Clone, Copy, Debug)]
pub struct Logs { pub b: [f64; 2], pub l: f64, pub q: f64, pub g: f64, pub eps: f64, /** factor at z C(z)^2 */ pub x: f64 }
/// Set functions at points z, P(z) and a: independent of the state.
pub struct Prep { a: f64, b: f64, at: Vec<(f64, f64, [[f64; NB]; 4])>, /** second derivative of the functions at P */ bend: Vec<[f64; NB]>, edge: [[f64; NB]; 2], zero: [f64; NB], /** nodes near zero and the functions at them */ pub z: Vec<f64>, node: Vec<[f64; NB]>, /** derivatives of the functions at zero and at the nodes */ slope: Vec<[f64; NB]> }
fn dot(p: &[f64; NB], v: &[f64]) -> f64 { p.iter().zip(v).map(|(p, v)| p * v).sum() }
impl Prep {
    /// a - regulator factor, b - gauge, z - nodes near zero (z > 0).
    pub fn new(a: f64, b: f64, z: &[f64]) -> Prep {
        let line = [0., 0.03, 0.06, 0.1, 0.15, 0.22, 0.32, 0.45, 0.62, 0.82, 1.02, 1.22, 1.42, 1.65, 1.9, 2.15, 2.5f64]; let at: Vec<(f64, f64, [[f64; NB]; 4])> = line.windows(2).flat_map(|e| kern::num::gauss(16, e[0], e[1])).map(|(y, q)| { let z = y * y; let p = z + a * (-z * z).exp(); (z, 2. * y * q, [phi(z), dphi(z), phi(p), dphi(p)]) }).collect();
        let bend = at.iter().map(|(z, _, _)| { let p = z + a * (-z * z).exp(); let h = 1e-4; let (u, v) = (dphi(p + h), dphi(p - h)); std::array::from_fn(|i| (u[i] - v[i]) / (2. * h)) }).collect(); Prep { a, b, at, bend, edge: [phi(a), dphi(a)], zero: phi(0.), z: z.to_vec(), node: z.iter().map(|z| phi(*z)).collect(), slope: std::iter::once(&0.).chain(z).map(|z| dphi(*z)).collect() }
    }
    /// x - u (with factor s), w, coefficients C and D; k = (1 - s) / 2; eps - shift of the singular point (asym::shift).
    pub fn logs(&self, k: f64, x: &[f64], eps: f64) -> Logs {
        let (a, b) = (self.a, self.b); let (u, w, c, d) = (x[0], x[1], &x[2..2 + NB], &x[2 + NB..2 + 2 * NB]); let ms = scalar_mode(b);
        let br = |m: [f64; 3], f: &[f64]| { let (f, f1) = (dot(&self.edge[0], f), dot(&self.edge[1], f)); let (r, r1) = (a * (m[1] * w + m[2] * f * a), m[2] * a * (2. * f + a * f1)); let q = m[0] * u + r; (2. * r1 / q - 4. * r * r1 / (q * q), 8. * r / (q * q)) }; let ((xt, zt), (xs, zs)) = (br([-1., 1., 1.], d), br(ms, c));
        let lb = [0, 1].map(|i| { let v = &A[i]; -0.5 * [16., 240.][i] * (v[0] * xt + v[1] * xs - w * ((v[2] + k * v[4]) * zt + (v[3] + k * v[5]) * zs) + v[6] * 2. / a) });
        let g0 = dot(&self.zero, c) + dot(&self.zero, d) / 6.; let t = 1. / (1. + 3. / (b * b)); let (mut l, mut q2, mut g, mut bub) = (0., 0., 0., 0.); let no = (0., 0.);
        for ((z, q, ph), bend) in self.at.iter().zip(&self.bend) { let (z, q) = (*z, *q); let e = a * (-z * z).exp(); let (p, pp) = (z + e, 1. - 2. * z * e); let [cz, dz] = [c, d].map(|v| ph.each_ref().map(|p| dot(p, v)));
            let leg = |m: [f64; 3], [fz, gz, fp, gp]: [f64; 4]| { let r = m[1] * w * (p - z) + m[2] * (fp * p * p - fz * z * z); let r1 = m[1] * w * (pp - 1.) + m[2] * ((2. * fp * p + gp * p * p) * pp - 2. * fz * z - gz * z * z); (m[0] * u + m[1] * w * p + m[2] * fp * p * p, 4. * r - 2. * z * r1) };
            let ((kt, yt), (ks, ys)) = (leg([-1., 1., 1.], dz), leg(ms, cz));
            // TT loop with two vertices C(p^2), second order in p: 144 int z dz Y / kappa^2 (5/2 z^2 g' + 5/8 z^3 g'' + (15 s / 4 - 5 / 16) z g), g = 1 / kappa_T
            { let (f, f1, f2) = (dz[2], dz[3], dot(bend, d)); let ppp = e * (4. * z * z - 2.); let (k1, k2) = (w + 2. * f * p + f1 * p * p, 2. * f + 4. * f1 * p + f2 * p * p); let (k1, k2) = (k1 * pp, k2 * pp * pp + k1 * ppp); let (g0, g1, g2) = (1. / kt, -k1 / (kt * kt), 2. * k1 * k1 / (kt * kt * kt) - k2 / (kt * kt)); bub += 144. * q * z * yt / (kt * kt) * (2.5 * z * z * g1 + 0.625 * z * z * z * g2 + (3.75 * (1. - 2. * k) - 0.3125) * z * g0); }
            for (n, h, kap, yy, kr, x0, xr, v) in [(5., -5. / 6., kt, yt, 2. * w / 3. + z * dz[0] / 3. - k * w, z, 2. / 3. - k, 0.25 * (1. - k)), (1., 2. * t / 3. + 1. / 6., ks, ys, scalar(b, u, w, 0., 0., z, (cz[0], cz[1]), (dz[0], dz[1])).1 - k * w, ms[1] * z, scalar(b, 0., 1., 0., 0., z, no, no).1 - k, 0.25 * (1. - k) - 3. / 16.)] {
                let k2 = kap * kap; l += 36. * q * (-(h * x0 + z * n * xr) * yy / k2 + 2. * z * n * yy * kr * x0 / (k2 * kap) + (0.5 - k) * z * n * yy / k2); q2 += 36. * q * z * n * yy * x0 * x0 / (k2 * kap); g += 72. * q * z * n * yy / k2 * v; } }
        Logs { b: lb, l: l + 2. * g0 * q2, q: q2, g, eps, x: bub }
    }
    /// S_C(0) at mu = 0 (D smooth near zero) by nodes. Everything known exactly is subtracted from S_C; the remainder goes through C(p^2) itself, because the TT denominator is small and the next order in p^2 is large: 1, z C^2, z C, z. On the solution at s = 0 it fits nine nodes to within 0.6 at S_C up to 540, and S_C(0) does not depend on the number of nodes and functions (-11.7 +- 0.3); the form 1, z, z ln z, z^2, z^2 ln z errs there by up to 7 and gives 0.
    pub fn near(&self, l: &Logs, x: &[f64]) -> Near { self.around(l, x, crate::flow::moving()) }
    /// moving - flow: C' and D' are taken from the functions themselves, not from the fixed-point equations. The response to coupling rates goes through the same weights without subtracting its own steep terms: on the solution at s = 0 this is an S_C(0) error of 0.13 % at dw/dt = 0.02.
    pub fn around(&self, l: &Logs, x: &[f64], moving: bool) -> Near {
        let n = self.z.len(); assert_eq!(n, NEAR); let (c, d) = (&x[2..2 + NB], &x[2 + NB..2 + 2 * NB]); let (c0, d0) = (dot(&self.zero, c), dot(&self.zero, d)); let e = l.eps;
        let rows: Vec<Vec<f64>> = (0..n).map(|i| { let (z, v) = (self.z[i], dot(&self.node[i], c)); vec![1., z * v * v, z * v, z] }).collect(); let mut unit = [0.; 4]; unit[0] = 1.; let w = weights(&self.z, &rows, &unit);
        // S_D / z = g / (z + eps) without a singularity: sum (f(z) - f(-eps)) / (z + eps)
        let top = self.z[n - 1]; let rows: Vec<Vec<f64>> = self.z.iter().map(|z| ratio(z / top, -e / top).to_vec()).collect(); let v = weights(&self.z, &rows, &ratio(1e-9, if e.abs() < 1e-9 { -1e-6 } else { -e / top })); let pi = 1152. * std::f64::consts::PI.powi(2);
        let mut o = Near { c: [0.; NEAR], d: [0.; NEAR], k: 0., e: 0. }; let sd = if moving { crate::flow::onto(&self.z)[1] } else { [0.; NEAR] }; for i in 0..n { let z = self.z[i]; let (cz, dz) = (dot(&self.node[i], c) - c0, dot(&self.node[i], d) - d0); o.c[i] = w[i] * (1. - l.g / pi); o.d[i] = 0.1 * e / z * (w[i] - v[i]); o.k -= w[i] * (l.l * cz + l.q * cz * cz + l.l / 6. * dz + l.b[0] * z * z.ln());
            if moving { let turn = e * (dot(&self.slope[1 + i], d) - dot(&self.slope[0], d)); o.c[i] = w[i]; o.d[i] = 0.; o.k -= w[i] * (l.g * z * dot(&self.slope[1 + i], c) + pi / 6. * turn); o.e += sd[i] * pi / 0.6 * turn; } } o
    }
}
/// S_C(0) = sum c S_C + d S_D over nodes near zero + k.
#[derive(Clone, Copy, Debug)]
pub struct Near { pub c: [f64; NEAR], pub d: [f64; NEAR], pub k: f64, /** flow: contribution 1920 pi^2 eps (D'(z) - D'(0)) to the continuation of S_D to zero, it must be subtracted */ pub e: f64 }
impl Near { /** s - S_C(0), S_C at the nodes; d - the same for S_D */ pub fn at(&self, s: &[f64], d: &[f64]) -> f64 { self.k + (0..NEAR).map(|i| self.c[i] * s[1 + i] + self.d[i] * d[1 + i]).sum::<f64>() } }
/// Weights of the values at the nodes giving the sum at . (fit coefficients by the rows functions).
fn weights(z: &[f64], rows: &[Vec<f64>], at: &[f64]) -> Vec<f64> { let m = at.len(); let q: Vec<f64> = z.iter().map(|z| (0.003 + 0.1 * z).powi(-2)).collect(); let big: Vec<f64> = (0..m).map(|i| rows.iter().map(|r| r[i].abs()).fold(0., f64::max)).collect(); let mut a: Vec<Vec<f64>> = (0..m).map(|i| (0..m).map(|j| rows.iter().zip(&q).map(|(r, q)| q * r[i] * r[j] / (big[i] * big[j])).sum()).collect()).collect(); let mut v: Vec<f64> = at.iter().zip(&big).map(|(a, b)| a / b).collect(); crate::num::solve(&mut a, &mut v); rows.iter().zip(&q).map(|(r, q)| q * (0..m).map(|i| r[i] * v[i] / big[i]).sum::<f64>()).collect() }
/// The same without preparations.
pub fn logs(a: f64, b: f64, s: f64, x: &[f64]) -> Logs { Prep::new(a, b, &[]).logs(0.5 * (1. - s), x, shift(a, b, x[0], x[1], &x[2..2 + NB], &x[2 + NB..2 + 2 * NB]).0) }
#[cfg(test)]
mod tests {
    use super::*;
    /// Constant C and D, tr h = 0: numbers of the program loops. b are checked against a fit of direct sums at p = 0.09-0.41 (fit spread up to 1), L and G against the response of S_C(p = 0.03) to a narrow change of C: -278.3 and 26.0; -94.8 and 146.9; 3488.4 and 443.1.
    #[test]
    fn known() { for (s, m, w, c, d, a, want) in [(0.5, 0.5, -0.2, -0.2, 0.1, 1., [22.1914, -22.8621, -278.056, 26.561]), (1., 1., -0.3, -0.1, 0.2, 2., [8.6011, -16.0794, -94.154, 147.780]), (0., 0., 0.2, 0.3, 0.05, 2., [-44.3852, 8.1704, 3491.731, 443.837]), (0., 0., 0.3, 0., 0., 1., [-20., 102., f64::NAN, f64::NAN])] {
        let mut x = vec![0.; 2 + 2 * NB]; (x[0], x[1], x[2], x[2 + NB]) = (-m, w, c, d); let o = logs(a, -1e12, s, &x); let e = match (s, a as i32) { (0.5, 1) => -109.952, (1., 2) => 603.564, (0., 2) => -4598.814, _ => f64::NAN }; assert!(e.is_nan() || (o.x / e - 1.).abs() < 1e-4, "{} {e}", o.x); for (v, e) in [o.b[0], o.b[1], o.l, o.g].iter().zip(want) { assert!(e.is_nan() || (v - e).abs() < 3e-4 * (1. + e.abs()), "{o:?}: {v} {e}"); } } }
    /// Factor at z C(z)^2 with changing D: derivatives of 1 / kappa_T(P(z)) by differences in z, integral by own grid.
    #[test]
    fn bubble_varying() { for (s, u, w, a) in [(0.5, -0.5, -0.2, 1.), (0., 0., 0.2, 2.)] { let mut x = vec![0.; 2 + 2 * NB]; (x[0], x[1], x[2 + NB]) = (u, w, 0.1); for i in 1..NB { x[2 + NB + i] = 0.01 / (1. + i as f64); } let d = x[2 + NB..].to_vec(); let f = |z: f64| dot(&phi(z), &d); let k = |z: f64| w * z + z * z * f(z); let p = |z: f64| z + a * (-z * z).exp();
        let g = |z: f64| 1. / (-u + k(p(z))); let r = |z: f64| k(p(z)) - k(z); let h = 1e-3; let mut sum = 0.; for i in 0..60 { for (z, q) in kern::num::gauss(8, 0.1 * i as f64, 0.1 * (i + 1) as f64) { if z < h { continue; } let (g0, gp, gm) = (g(z), g(z + h), g(z - h)); let y = 4. * r(z) - z * (r(z + h) - r(z - h)) / h; sum += 144. * q * z * y * g0 * g0 * (2.5 * z * z * (gp - gm) / (2. * h) + 0.625 * z.powi(3) * (gp + gm - 2. * g0) / (h * h) + (3.75 * s - 0.3125) * z * g0); } }
        let o = logs(a, -1e12, s, &x); assert!((o.x / sum - 1.).abs() < 1e-3, "{} {sum}", o.x); } }
    /// The condition finds S_C(0) when S_D = z h(z) with a logarithm and S_C is assembled from the exact terms and the forms z C^2, z C, z.
    #[test]
    fn origin() { let z = [0.0004, 0.0009, 0.0025, 0.01, 0.0225, 0.04, 0.0784, 0.1296, 0.1936]; let p = Prep::new(2., -999., &z); let mut x = vec![0.; 2 + 2 * NB]; (x[1], x[2], x[2 + NB]) = (0.2, 0.3, 0.05); for i in 1..NB { x[2 + i] = 0.02 / (1. + i as f64); x[2 + NB + i] = -0.002 / (1. + i as f64); } let pi2 = std::f64::consts::PI.powi(2); let (f, g) = (|z: f64| dot(&phi(z), &x[2..2 + NB]), |z: f64| dot(&phi(z), &x[2 + NB..]));
        for eps in [-0.0849, 0.02, 1e-6] { let l = p.logs(0.5, &x, eps); let n = p.near(&l, &x); let h = |z: f64| ratio(z / 0.1936, -eps / 0.1936).iter().zip([-700., 65., 300., -40., 20.]).map(|(a, b)| a * b).sum::<f64>(); for s0 in [0., -11.7] { let sd: Vec<f64> = std::iter::once(0.).chain(z.iter().map(|z| z * h(*z))).collect(); let h0 = h(1e-9);
            let sc: Vec<f64> = std::iter::once(0.).chain(z.iter().map(|&z| { let (c, d) = (f(z) - f(0.), g(z) - g(0.)); (s0 + 0.1 * eps * h0 + l.l * c + l.q * c * c + l.l / 6. * d + l.b[0] * z * z.ln() - 0.1 * eps * h(z) - 1.7e6 * z * f(z).powi(2) + 5e4 * z * f(z) - 70. * z) / (1. - l.g / (1152. * pi2)) })).collect(); let got = n.at(&sc, &sd); assert!((got - s0).abs() < 1e-4, "eps {eps}: {got} {s0}");
            // flow: C' and D' are derivatives of the functions themselves, S_D does not enter the condition
            let m = p.around(&l, &x, true); let df = |z: f64, at: usize| dot(&dphi(z), &x[at..at + NB]); let sc: Vec<f64> = std::iter::once(0.).chain(z.iter().map(|&z| { let (c, d) = (f(z) - f(0.), g(z) - g(0.)); s0 + l.l * c + l.q * c * c + l.l / 6. * d + l.g * z * df(z, 2) + 192. * pi2 * eps * (df(z, 2 + NB) - df(0., 2 + NB)) + l.b[0] * z * z.ln() - 1.7e6 * z * f(z).powi(2) + 5e4 * z * f(z) - 70. * z })).collect(); let got = m.at(&sc, &[1e9; NEAR + 1]); assert!((got - s0).abs() < 1e-4, "flow, eps {eps}: {got} {s0}");
            // S_D = smooth part + 1920 pi^2 eps D': continues to zero without error
            let sd: Vec<f64> = z.iter().map(|&z| -300. + 90. * z - 40. * z * z.ln() + 1920. * pi2 * eps * df(z, 2 + NB)).collect(); let got = crate::flow::onto(&z)[1].iter().zip(&sd).map(|(w, s)| w * s).sum::<f64>() - m.e; let want = -300. + 1920. * pi2 * eps * df(0., 2 + NB); assert!((got - want).abs() < 1e-4, "S_D(0), eps {eps}: {got} {want}"); } } }
}
