//! Quadratic part of the matter action W2 = int Ric f1(-nabla^2) Ric + R f2(-nabla^2) R, f_i = a_i ln + c_i, and its four-leg vertex.
//! This vertex is already in the graviton loops of the flow (functions D and C, rs/soft/src/vert.rs, rs/descent), so it has to be subtracted from the full matter loop.
use crate::{geo::*, num::gl, vert::{chains, Plan}};
/// Scalar coefficients in units of 1/(16 pi^2): [a1, c1, a2, c2]; logarithm ln(p^2) with the 1/ε pole dropped.
pub const SCALAR: [f64; 4] = [1. / 120., -23. / 900., 1. / 240., -1. / 3600.];
/// Argument of ln: a number or "zero momentum" (a zero whose logarithm is a given number).
#[derive(Clone, Copy, Debug)]
pub struct Lev { pub z: f64, pub l: f64 }
fn d1(x: Lev, y: Lev) -> f64 { if x.z > 0. && y.z > 0. { let u = (x.z - y.z) / (x.z + y.z); let r = if u.abs() < 1e-3 { let v = u * u; 1. + v / 3. + v * v / 5. } else { u.atanh() / u }; 2. * r / (x.z + y.z) } else { (x.l - y.l) / (x.z - y.z) } }
/// Divided difference of the logarithm on 1 - 3 arguments.
pub fn dd(v: &[Lev], rule: &[(f64, f64)]) -> f64 { match v { [x] => x.l, [x, y] => d1(*x, *y), [x, y, z] => { let mut s = [*x, *y, *z]; s.sort_by(|a, b| a.z.total_cmp(&b.z)); let [a, b, c] = s;
    if a.z > 0. && c.z < 1.5 * a.z { let m = b.z; -rule.iter().map(|(t, w)| w * m * (1. - t) / s.iter().map(|x| x.z * (1. - t) + m * t).product::<f64>()).sum::<f64>() } else { (d1(b, c) - d1(a, b)) / (c.z - a.z) } } _ => unreachable!() } }
pub struct W2 { plan: Plan, rule: Vec<(f64, f64)>, full: usize }
impl W2 {
    pub fn new(full: usize) -> W2 { W2 { plan: Plan::full(full), rule: gl(14, 0., 1.), full } }
    /// Coefficient of the product of legs; l0 - logarithm of the "zero momentum" of the pair (p, -p). Returns [Ric ln Ric, Ric Ric, R ln R, R R].
    pub fn parts(&self, k: [V4; 4], h: &[M4], l0: f64) -> [f64; 4] { self.parts2(k, h, l0).0 }
    /// The same and the derivative with respect to l0.
    pub fn parts2(&self, k: [V4; 4], h: &[M4], l0: f64) -> ([f64; 4], [f64; 4]) {
        let mut g = Geo::new(k, false); for (i, h) in h.iter().enumerate() { g.set(i, h); } for s in 1..=self.full { if s & self.full == s { g.fill(s); } } self.geo(&g, l0)
    }
    /// The same from ready geometry.
    pub fn geo(&self, g: &Geo, l0: f64) -> ([f64; 4], [f64; 4]) {
        let n = self.plan.list.len(); let (mut rr, mut tt) = (vec![0.; n], vec![0.; n]); chains(g, &self.plan, &mut rr, &mut tt);
        let lev = |s: usize, l0: f64| { let z = dot(&g.k[s], &g.k[s]); if z < 1e-24 { Lev { z: 0., l: l0 } } else { Lev { z, l: z.ln() } } };
        let (mut o, mut e) = ([0.; 4], [0.; 4]);
        for (i, c) in self.plan.list.iter().enumerate() { let v: Vec<Lev> = c.iter().map(|s| lev(*s, l0)).collect(); let d = dd(&v, &self.rule); if v.iter().any(|x| x.z == 0.) { let v: Vec<Lev> = c.iter().map(|s| lev(*s, l0 + 1.)).collect(); let d1 = dd(&v, &self.rule); e[0] += tt[i] * (d1 - d); e[2] += rr[i] * (d1 - d); } o[0] += tt[i] * d; o[2] += rr[i] * d; if c.len() == 1 { o[1] += tt[i]; o[3] += rr[i]; } }
        (o, e)
    }
}
#[cfg(test)]
mod tests { use super::*;
    #[test]
    fn differences() { let r = gl(14, 0., 1.); let l = |z: f64| Lev { z, l: z.ln() };
        for v in [[1., 1., 1.], [1., 1.2, 1.4], [1., 1.0000001, 2.], [0.3, 5., 0.31], [1., 1.49, 1.51]] { let s: Vec<Lev> = v.iter().map(|z| l(*z)).collect(); let q = -crate::num::ends(60).iter().map(|(t, u, w)| w * u / v.iter().map(|x| x * u + t).product::<f64>()).sum::<f64>(); assert!((dd(&s, &r) - q).abs() < 1e-10, "{v:?} {} {q}", dd(&s, &r)); }
        let z = Lev { z: 0., l: 0.7 }; assert!((dd(&[z, l(2.)], &r) - (2f64.ln() - 0.7) / 2.).abs() < 1e-15);
    }
}
