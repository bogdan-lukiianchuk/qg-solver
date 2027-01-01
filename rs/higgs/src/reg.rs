//! Regulator form: r(z) = a (form shares e^(-z^2), e^(-z), z / (e^z - 1)), P = z + r. The old form is computed by the old formulas, bit for bit.
/// Multiplier a = r(0) and form shares (sum 1); shares between forms - for a continuous transition from one to another.
/// own = [t, c_T, c_S, u] - graviton regulator: R = (1 - t) (kappa(P) - kappa(z)) + t c g(z), g = r / a, c - numbers in units of k^4; for the scalar g(z / (1 + u)): it is wider, so that kappa + R does not approach zero anywhere. At t = 0 the regulator is the old one. own does not touch the matter and ghost regulators.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reg { pub a: f64, pub mix: [f64; 3], pub own: [f64; 4] }
pub const GAUSS: [f64; 3] = [1., 0., 0.];
pub const EXP: [f64; 3] = [0., 1., 0.];
pub const BOSE: [f64; 3] = [0., 0., 1.];
/// z / (e^z - 1) and its derivative; at small z - the Bernoulli series.
fn bose(z: f64) -> (f64, f64) {
    if z < 0.3 { let y = z * z; return (1. - 0.5 * z + y * (1. / 12. - y * (1. / 720. - y * (1. / 30240. - y * (1. / 1209600. - y / 47900160.)))), -0.5 + z * (1. / 6. - y * (1. / 180. - y * (1. / 5040. - y * (1. / 151200. - y / 4790016.))))); }
    if z > 300. { let e = (-z).exp(); return (z * e, (1. - z) * e); } let e = z.exp_m1(); (z / e, (e - z * (e + 1.)) / (e * e))
}
/// A number is the old form with this a.
impl From<f64> for Reg { fn from(a: f64) -> Reg { Reg::gauss(a) } }
impl Reg {
    pub fn new(a: f64, mix: [f64; 3]) -> Reg { Reg { a, mix, own: [0.; 4] } }
    /// The same matter regulator, and for the graviton R = c g(z).
    pub fn with(self, c: [f64; 2]) -> Reg { Reg { own: [1., c[0], c[1], 0.], ..self } }
    /// Share t and constant additions to kappa: t c g and its derivative with respect to z, for spin 2 and scalar.
    pub fn add(&self, z: f64) -> (f64, [[f64; 2]; 2]) { let [t, c, d, u] = self.own; if t == 0. { return (0., [[0.; 2]; 2]); } let x = self.r(z); let y = if u == 0. { x } else { let (r, e) = self.r(z / (1. + u)); (r, e / (1. + u)) }; (t, [(c, x), (d, y)].map(|(c, (r, e))| [t * c * r / self.a, t * c * e / self.a])) }
    pub fn gauss(a: f64) -> Reg { Reg::new(a, GAUSS) }
    /// r and dr/dz.
    pub fn r(&self, z: f64) -> (f64, f64) {
        let (mut r, mut d) = (0., 0.); let m = self.mix; if m[0] != 0. { let e = m[0] * (-z * z).exp(); r += e; d -= 2. * z * e; } if m[1] != 0. { let e = m[1] * (-z).exp(); r += e; d -= e; } if m[2] != 0. { let (b, c) = bose(z); r += m[2] * b; d += m[2] * c; } (self.a * r, self.a * d)
    }
    /// P, dP/dz, rate dP/dln k at constant momentum 2 r - 2 z r'.
    pub fn at(&self, z: f64) -> [f64; 3] { if self.mix == GAUSS { let r = self.a * (-z * z).exp(); return [z + r, 1. - 2. * z * r, 2. * r * (1. + 2. * z * z)]; } let (r, d) = self.r(z); [z + r, 1. + d, 2. * (r - z * d)] }
    /// Tail longer than e^(-z^2): grids in |q| are needed up to FAR, not up to 2.6-2.7.
    pub fn far(&self) -> bool { self.mix[1] != 0. || self.mix[2] != 0. || self.own[3] > 0. }
    /// Strength S = r(0) / z*, r(z*) = z*: independent of a shift of k.
    pub fn strength(&self) -> f64 { let (mut l, mut h) = (0., self.a); for _ in 0..60 { let z = 0.5 * (l + h); if self.r(z).0 > z { l = z } else { h = z } } self.a / l }
    /// a of the same form with strength s > 1.
    pub fn like(mix: [f64; 3], s: f64) -> f64 { let (mut l, mut h) = (1e-6, 1e3); for _ in 0..80 { let a = 0.5 * (l + h); if (Reg::new(a, mix)).strength() < s { l = a } else { h = a } } l }
}
/// Limit of |q| for forms with an e^(-z) tail: r there is 2e-12 a.
pub const FAR: f64 = 5.2;
#[cfg(test)]
mod tests { use super::*;
    /// Derivative - against differences, both bose branches join, the rate equals 2 r - 2 z r'.
    #[test]
    fn slopes() { for mix in [GAUSS, EXP, BOSE, [0.2, 0.5, 0.3]] { let g = Reg::new(1.7, mix); for z in [1e-3, 0.2, 0.2999, 0.3001, 1.3, 7.] { let h = 1e-4 * z; let d = (g.r(z + h).0 - g.r(z - h).0) / (2. * h); let (r, e) = g.r(z); let [p, dp, v] = g.at(z); assert!((d - e).abs() < 1e-7 && (p - z - r).abs() < 1e-14 && (dp - 1. - e).abs() < 1e-14 && (v - 2. * r + 2. * z * e).abs() < 1e-14, "{mix:?} {z}: {d} {e}"); } }
        let (a, b) = (bose(0.3 - 1e-12), bose(0.3)); let c = Reg::new(1., BOSE).at(900.); assert!(c == [900., 1., 0.], "{c:?}"); assert!((a.0 - b.0).abs() < 1e-11 && (a.1 - b.1).abs() < 1e-11 && bose(0.) == (1., -0.5)); }
    /// Addition t c g against explicit formulas at a not equal to 1: g(0) = 1, multiplier t, slope.
    #[test]
    fn added() { let (t, c, d, z) = (0.25, 0.7, -0.3, 0.6f64); for (mix, g, s) in [(GAUSS, (-z * z).exp(), -2. * z * (-z * z).exp()), (EXP, (-z).exp(), -(-z).exp())] { let (u, v) = Reg { own: [t, c, d, 0.], ..Reg::new(1.7, mix) }.add(z); assert!(u == t); let w = Reg { own: [t, c, d, 0.5], ..Reg::new(1.7, mix) }.add(1.5 * z).1; assert!(w[1][0] == v[1][0] && (1.5 * w[1][1] - v[1][1]).abs() < 1e-15 && w[0][0] != v[0][0], "scalar width"); for (v, c) in v.iter().zip([c, d]) { assert!((v[0] - t * c * g).abs() < 1e-15 && (v[1] - t * c * s).abs() < 1e-15, "{v:?}"); } } assert!(Reg::new(1.7, EXP).add(z) == (0., [[0.; 2]; 2])); }
    /// Strength: for e^(-z^2) at a = 1 z e^(z^2) = 1; for e^(-z) S = e^(z*); independent of the scale k - r(z) = a e^(-z) and its stretching give the same S.
    #[test]
    fn strengths() { let s = Reg::gauss(1.).strength(); assert!((s - 1.531584).abs() < 1e-5, "{s}"); for mix in [EXP, BOSE] { for t in [1.5316, 2.2331] { let a = Reg::like(mix, t); let g = Reg::new(a, mix); println!("{mix:?} S {t}: a = {a:.4}"); let z = a / t; assert!((g.r(z).0 - z).abs() < 1e-9); } } assert!((Reg::like(EXP, 2.) - 2. * 2f64.ln()).abs() < 1e-9); }
}
