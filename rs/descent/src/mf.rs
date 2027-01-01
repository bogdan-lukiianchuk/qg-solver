//! M_F of gravitons by a single integral, without spheres and a curvature fit. M_F is the coefficient of int sqrt g R, any background gives it; here S^4, where the TT modes and the scalar do not mix and the second order of the action is known exactly for any C(-nabla^2), D(-nabla^2).
//! Action in units of kappa: f(R) = 2u - 2wR + R gam(-nabla^2) R, gam = -C - D/6, and 2 S_ab D(-nabla^2) S^ab, S - traceless part of Ric. On S^4 S = 0, so of the last only (delta S)^2 remains. On constant R gam(0) acts.
//! TT: kappa_T = z(...) + R d_T, d_T = 2w/3 + z (C(0) + D(0)/6 + D(z)/3); z - eigenvalue of -nabla^2 on the tensor, as in the regulator.
//! Scalar: h = (nabla_a nabla_b - g nabla^2/4) sigma + alpha g sigma, alpha from the gauge div h = (1 + b)/4 d tr h. It equals L_v g + g omega, v = grad sigma/2; the L_v g part is given by covariance of the action through the background equation of motion.
//! Trace of a function W(z): TT 5 int z W - 5/6 R int W, scalar int z W + R/6 int W (heat kernel).
use crate::{asym::scalar_mode, engine::NB, tables::{dphi, phi}};
use std::ops::{Add, Div, Mul, Sub};

/// A number and the derivative in R at R = 0.
#[derive(Clone, Copy)]
pub struct Du(pub f64, pub f64);
impl Add for Du { type Output = Du; fn add(self, o: Du) -> Du { Du(self.0 + o.0, self.1 + o.1) } }
impl Sub for Du { type Output = Du; fn sub(self, o: Du) -> Du { Du(self.0 - o.0, self.1 - o.1) } }
impl Mul for Du { type Output = Du; fn mul(self, o: Du) -> Du { Du(self.0 * o.0, self.0 * o.1 + self.1 * o.0) } }
impl Div for Du { type Output = Du; fn div(self, o: Du) -> Du { let q = self.0 / o.0; Du(q, (self.1 - q * o.1) / o.0) } }
impl Mul<f64> for Du { type Output = Du; fn mul(self, k: f64) -> Du { Du(self.0 * k, self.1 * k) } }

/// kappa of the scalar on S^4 at eigenvalue z of the tensor -nabla^2: value and derivative in R. c, d - (function, derivative) at z, c0, d0 - at zero.
pub fn scalar(b: f64, u: f64, w: f64, c0: f64, d0: f64, z: f64, c: (f64, f64), d: (f64, f64)) -> Du {
    let r = Du(0., 1.); let k = |x: f64| Du(x, 0.); let t = 1. / (1. + 3. / (b * b)); let up = 2. * t / 3.;      // z = l - (2/3) t R: t - fraction of the traceless part
    let l = Du(z, up); let m = l - r * (1. / 3.); let al = m * (-0.75 / b); let om = al + l * 0.25; let n = l * m * 0.75 + al * al * 4.;
    let (c, d1, d2) = (Du(c.0, c.1 * up), Du(d.0, d.1 * up), Du(d.0, d.1 * (up - 2. / 3.)));
    let f = k(2. * u) - r * (2. * w); let f1 = k(-2. * w) - r * (2. * c0 + d0 / 3.); let f2 = c * -2. - d1 * (1. / 3.); let e = f * 0.5 - f1 * r * 0.25; let s = l * 3. - r;
    let q = k(0.) - e * (l * l * 0.5 - r * l * 0.25) - e * l * om * 2. + om * om * 2. * (f + f1 * (l * 1.5 - r) + f2 * s * s * 0.5) + d2 * l * m * om * om * 3.; q / n
}
/// Numbers in the state: u (with factor s), w, C, D - in the same order as the response columns after the first: there in place of u stands the value itself.
const NV: usize = 2 + 2 * NB;
/// One branch (TT or scalar) at one point z: everything is linear in the state. k - denominator, y = 4 rho - 2 z rho', r - response of rho to coupling rates, g - d kappa/dR.
struct Leg { k: [f64; NV], y: [f64; NV], r: [f64; NV], g: [f64; NV] }
/// M_F and M_U of gravitons together with ghosts at any state; c = (1 - s)/2 - insertion, it shifts kappa by -c w R for all six modes. The accuracy is round-off; on the spheres the curvature fit gave M_F with error 1e-3, and in S near zero M_F enters with the factor 10/z.
pub struct Full { pub c: f64, at: Vec<(f64, f64, [Leg; 2])>, ghost: [f64; 2], part: f64 }
impl Full {
    pub fn new(reg: &[f64], b: f64, c: f64) -> Full {
        assert!(reg.len() == 2 && reg[1] == 2., "regulator z + a e^(-z^2)"); let a = reg[0]; let ms = scalar_mode(b); let t = 1. / (1. + 3. / (b * b)); let p0 = phi(0.);
        let line: Vec<(f64, f64)> = [0., 0.03, 0.06, 0.1, 0.15, 0.22, 0.32, 0.45, 0.62, 0.82, 1.02, 1.22, 1.42, 1.65, 1.9, 2.15, 2.5].windows(2).flat_map(|w| kern::num::gauss(16, w[0], w[1])).map(|(x, q)| (x * x, 2. * x * q)).collect();      // z = x^2
        let at = line.iter().map(|&(z, q)| { let e = a * (-z * z).exp(); let (p, pp) = (z + e, 1. - 2. * z * e); let (fz, gz, fp, gp) = (phi(z), dphi(z), phi(p), dphi(p));
            let leg = |s: usize| { let m = if s == 0 { [-1., 1., 1.] } else { ms }; let mut o = Leg { k: [0.; NV], y: [0.; NV], r: [0.; NV], g: [0.; NV] }; o.k[0] = m[0]; let mut put = |i: usize, k: f64, r: f64, r1: f64| { o.k[i] = k; o.r[i] = r; o.y[i] = 4. * r - 2. * z * r1; }; put(1, m[1] * p, m[1] * (p - z), m[1] * (pp - 1.));
                for i in 0..NB { put(if s == 0 { 2 + NB + i } else { 2 + i }, m[2] * fp[i] * p * p, m[2] * (fp[i] * p * p - fz[i] * z * z), m[2] * ((2. * fp[i] * p + gp[i] * p * p) * pp - 2. * fz[i] * z - gz[i] * z * z)); }
                if s == 0 { o.g[1] = 2. / 3.; for i in 0..NB { o.g[2 + i] = z * p0[i]; o.g[2 + NB + i] = z * (p0[i] / 6. + fz[i] / 3.); } }
                else { let no = (0., 0.); o.g[0] = scalar(b, 1., 0., 0., 0., z, no, no).1; o.g[1] = scalar(b, 0., 1., 0., 0., z, no, no).1; for i in 0..NB { o.g[2 + i] = scalar(b, 0., 0., p0[i], 0., z, (fz[i], gz[i]), no).1; o.g[2 + NB + i] = scalar(b, 0., 0., 0., p0[i], z, no, (fz[i], gz[i])).1; } } o };
            (z, q, [leg(0), leg(1)]) }).collect();
        // ghosts: W = dP/dt / P; for transverse ones the argument is -nabla^2 - R/4, for longitudinal ones l - R/(4 (1 - be)) in the operator and l - R/(4 (1 - 2 be + 4 be^2)) in the norm of the gauge condition, be = (1 + b)/4
        let w = |z: f64| { let e = a * (-z * z).exp(); 2. * (1. + 2. * z * z) * e / (z + e) }; let be = (1. + b) / 4.; let (i1, i2) = line.iter().fold((0., 0.), |s, (z, q)| (s.0 + q * w(*z), s.1 + q * z * w(*z)));
        Full { c, at, ghost: [-6. * i1 * (7. / 12. + 0.25 / (1. - be) - 0.125 / (1. - 2. * be + 4. * be * be)), -4. * i2], part: 2. * t / 3. + 1. / 6. }
    }
    /// [M_F, M_U]: values and responses to the rates w, C, D (the first column is the value), their derivatives in u, w, C, D and whether the denominator changes sign.
    pub fn eval(&self, x: &[f64]) -> ([[f64; NV]; 2], [[f64; NV]; 2], bool) {
        let (mut o, mut d, mut ok) = ([[0.; NV]; 2], [[0.; NV]; 2], true); let mut sign = [0.; 2]; let dot = |a: &[f64; NV]| a.iter().zip(x).map(|(a, b)| a * b).sum::<f64>();
        for (z, q, legs) in &self.at { for (s, l) in legs.iter().enumerate() {
            let (n, h) = if s == 0 { (5., -5. / 6.) } else { (1., self.part) }; let (k, y, g) = (dot(&l.k), dot(&l.y), dot(&l.g) - self.c * x[1]); if sign[s] == 0. { sign[s] = k; } ok &= k * sign[s] > 0.;
            let (f, u) = (3. * q * (h / k - z * n * g / (k * k)), q * z * n / k); let (fk, fg, uk) = (3. * q * (-h / (k * k) + 2. * z * n * g / (k * k * k)), -3. * q * z * n / (k * k), -q * z * n / (k * k));      // f and u - factors at y, their derivatives in k and g
            o[0][0] += f * y; o[1][0] += u * y; for i in 1..NV { o[0][i] += f * l.r[i]; o[1][i] += u * l.r[i]; }
            for i in 0..NV { d[0][i] += f * l.y[i] + y * (fk * l.k[i] + fg * (l.g[i] - if i == 1 { self.c } else { 0. })); d[1][i] += u * l.y[i] + y * uk * l.k[i]; } } }
        for (o, g) in o.iter_mut().zip(self.ghost) { o[0] += g; } (o, d, ok)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn state() -> Vec<f64> { let mut x = vec![0.; NV]; (x[0], x[1], x[2], x[2 + NB]) = (-0.1, 0.012, 0.3, 0.02); for i in 1..NB { x[2 + i] = 0.03 / (1. + i as f64); x[2 + NB + i] = -0.002 / (1. + i as f64); } x }
    /// Derivatives against differences.
    #[test]
    fn slope() { let q = Full::new(&[2., 2.], -999., 0.4); let x = state(); let (_, d, ok) = q.eval(&x); assert!(ok); for i in 0..NV { let h = 1e-5; let f = |t: f64| { let mut y = x.clone(); y[i] += t; q.eval(&y).0 }; let (a, b) = (f(h), f(-h)); for k in 0..2 { let n = (a[k][0] - b[k][0]) / (2. * h); assert!((n - d[k][i]).abs() < 1e-6 * (1. + n.abs()), "{k} {i}: {n} {}", d[k][i]); } } }
    /// Responses: at a state of the couplings themselves the rate v adds to y the quantity rho(v). Ghosts have no responses. Number for a constant: 3.5 J + correction 1/b, J = 2 int ln(1 + a e^(-z^2)/z) dz.
    #[test]
    fn ghosts() { for (a, j) in [(1., 2.6361163670), (2., 3.7497995055)] { let q = Full::new(&[a, 2.], -999., 0.); let want = -(3.5 + 1. / 167. - 1. / 332668.) * j; assert!((q.ghost[0] - want).abs() < 1e-9, "{} {want}", q.ghost[0]); } }
    /// At R = 0 the scalar on S^4 is the flat mode of the same gauge.
    #[test]
    fn flat() { for b in [-999., -5., -1.] { let m = scalar_mode(b); let (u, w, c, d, z) = (-0.3, 0.2, 0.7, 0.4, 1.3); let k = scalar(b, u, w, 0.5, 0.9, z, (c, 0.1), (d, 0.2)).0; let want = m[0] * u + m[1] * w * z + m[2] * c * z * z; assert!((k - want).abs() < 1e-12, "{b}: {k} {want}"); } }
}
