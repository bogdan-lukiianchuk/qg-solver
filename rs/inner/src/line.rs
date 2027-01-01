//! Remainder of the couplings of three and four h in the graviton line: S3 -> S3 + dV3, S4 -> S4 + dV4 in the formula for dL (loops.rs), first order in the deltas. dV - integral along the ray of the difference "matter loop minus S[L]", L - matter loop with two h (ratio.rs).
use super::{field::*, loops::*, ratio::through, state::State};
use fluct::hh::{diffs, dn};
use gamma2::{geo::{M4, V4}, kernel::par, num::gl};
use std::f64::consts::PI;
/// Points along the ray: near zero - a polynomial in t^2, further on - Gauss in ln t.
struct Ray { lo: f64, near: usize, far: Vec<(f64, f64)>, ts: Vec<f64> }
impl Ray {
    fn new(big: f64) -> Ray { let lo = (0.5 / big).min(1.); let near = 6; let far: Vec<(f64, f64)> = if lo < 1. { let u = (1. / lo).ln(); let n = (u / 1.2).ceil() as usize; (0..n).flat_map(|i| gl(5, lo.ln() + u * i as f64 / n as f64, lo.ln() + u * (i + 1) as f64 / n as f64)).collect() } else { vec![] }; let ts = (1..=near).map(|i| lo * (i as f64 / near as f64).sqrt()).chain(far.iter().map(|x| x.0.exp())).collect(); Ray { lo, near, far, ts } }
    /// V from W' = (a - d/dln t) V. The p^4 order of the difference without field eta is zero by symmetry: its noise would grow on division by the small a - 4, so it is subtracted on the whole ray (without subtraction of the far part the modes diverge at p -> 0); with field eta about 10 % of V is lost. The eta_h term (+eta_h/2 S3[kappa], +eta_h S4[kappa]) is absent: it is assigned to the uncomputed remainder of the graviton loops.
    fn sum(&self, a: f64, w: &dyn Fn(usize) -> f64) -> f64 { let n = self.near; let x: Vec<f64> = self.ts[..n].iter().map(|t| (t / self.lo).powi(2)).collect(); let y: Vec<f64> = (0..n).map(w).collect(); let c: Vec<f64> = through(&x, &y).iter().enumerate().map(|(i, c)| c / self.lo.powi(2 * i as i32)).collect(); let mut o = c[0] / a + c[1] / (a - 2.) - (3..n).map(|i| c[i] * self.lo.powf(2. * i as f64 - a) / (2. * i as f64 - a)).sum::<f64>(); for (i, (u, g)) in self.far.iter().enumerate() { let t = u.exp(); o -= g * t.powf(-a) * (w(n + i) - c[0] - c[1] * t * t - c[2] * t.powi(4)); } o }
}
/// Everything that defines the calculation.
pub struct Set<'a> { pub ln: &'a Links, pub s: &'a State, /** kappa - matter loop */ pub l: &'a State, pub ball: &'a Ball, pub on: [bool; 3], pub e: [f64; 3], pub eta: f64 }
impl Set<'_> {
    /// Difference "matter loop - S[L]" at a point: three h by list, four h [external][internal]; and the loop with three h itself.
    fn rate(&self, x: &Spot, list: &[[usize; 3]], four: bool) -> (Vec<f64>, [f64; 4], Vec<f64>) {
        let mut n = blank(self.ln, x, 0, 1., list); let a = self.s.a; if four { if self.on[0] { matter::<Scalar>(self.ball, a, x, list, &mut n); } if self.on[1] { matter::<Weyl>(self.ball, a, x, list, &mut n); } if self.on[2] { matter::<Vector>(self.ball, a, x, list, &mut n); } } else { if self.on[0] { third::<Scalar>(self.ball, a, x, list, &mut n.three); } if self.on[1] { third::<Weyl>(self.ball, a, x, list, &mut n.three); } if self.on[2] { third::<Vector>(self.ball, a, x, list, &mut n.three); } }
        let zp = dot(&x.p, &x.p); let cd = |z: f64| self.l.cd(z); let mut d = vec![]; let n2 = self.ln.two.len(); diffs(&cd, &[zp, n.z[0], 0., n.z[2], n.z[1]], &self.ln.two.list, &mut d); let w4 = std::array::from_fn(|j| if four { blend(&n.four[j / 2][j % 2], &self.e) - dn(&n.b[j * n2..(j + 1) * n2], self.l.link(), 0., &d) } else { 0. }); let s3 = self.ln.three(self.l, x, list); let w: Vec<f64> = n.three.iter().map(|v| blend(v, &self.e)).collect(); (w.iter().zip(&s3).map(|(w, s)| w - s).collect(), w4, w)
    }
    /// Matter loop with three h, symmetric under rotations in the plane (0, 1). Ball takes one azimuth of q in this plane: that is enough for contraction with S3, but not for the product of two loops (dV3 with W3'). The modes are rotated; four angles remove the harmonics 2, 4 and 6, and also the reflection-odd Weyl part: Ball takes half of the points, and with one angle of 45° it would remain.
    fn even(&self, p: f64, r: f64, th: f64, list: &[[usize; 3]]) -> Vec<f64> { let mut o = vec![0.; list.len()]; for j in 0..4 { let (s, c) = (j as f64 * PI / 4.).sin_cos(); let turn = |m: &[M4; 6]| m.map(|h| { let mut o = h; for b in 0..4 { (o[b], o[4 + b]) = (c * h[b] - s * h[4 + b], s * h[b] + c * h[4 + b]); } let h = o; for a in 0..4 { (o[4 * a], o[4 * a + 1]) = (c * h[4 * a] - s * h[4 * a + 1], s * h[4 * a] + c * h[4 * a + 1]); } o }); let x = Spot::new(p, r, th); let x = Spot { inn: turn(&x.inn), out: turn(&x.out), ext: turn(&x.ext), ..x }; for (o, w) in o.iter_mut().zip(self.rate(&x, list, false).2) { *o += 0.25 * w; } } o }
    /// [dV3 by list, dV4, loop with three h at the point itself].
    fn delta(&self, p: f64, r: f64, th: f64, list: &[[usize; 3]], four: bool) -> (Vec<f64>, [f64; 4], Vec<f64>) { let ray = Ray::new(p.max(r)); let v: Vec<_> = ray.ts.iter().map(|t| self.rate(&Spot::new(t * p, t * r, th), list, four)).collect(); let here = self.even(p, r, th, list); ((0..list.len()).map(|h| ray.sum(4. - 1.5 * self.eta, &|i| v[i].0[h])).collect(), std::array::from_fn(|j| if four { ray.sum(4. - 2. * self.eta, &|i| v[i].1[j]) } else { 0. }), here) }
    /// Shift of the vertex h - scalar - scalar at constant h from dV3 at point l: the same normalization of h as in loops::norms.
    fn unit(&self, r: f64, th: f64) -> f64 {
        let x = Spot::new(0., r, th); let k = self.s.den(x.z); let of = |i: usize| k[(i == 5) as usize]; let e = 1e-3; let q: V4 = [0., 0., 0., e]; let list: Vec<[usize; 3]> = triples().into_iter().filter(|t| t[0] == 5).collect(); let d = self.delta(0., r, th, &list, false).0; let (l, m) = (x.l, neg(&x.l)); let tree = Scalar::ratio(&Scalar::vert(&Scalar::co(&[(&x.ext[5], [0.; 4])]), &q, &q), e);
        -list.iter().zip(&d).map(|([_, a, b], d)| { let legs = [(&x.inn[*b], l), (&x.out[*a], m)]; let c = Scalar::full(&legs); let c: Vec<_> = c.iter().collect(); let ks: Vec<V4> = sums(&[l, m]).iter().map(|k| plus(&q, k)).collect(); let g: Vec<f64> = ks.iter().map(|k| Scalar::line(self.s.a, 1., dot(k, k)).g).collect(); 2. * d * Scalar::ratio(&forward::<Scalar>(&c, &ks, &g, 0), e) / (of(*a) * of(*b)) }).sum::<f64>() / tree
    }
    /// Contribution of the deltas to dL at momentum p <= 1: [four h in the legs, three h in the legs, three h with matter loop, normalization of h][spin 2, scalar].
    pub fn run(&self, p: f64, radii: &[(f64, f64)], angles: &[(f64, f64)], nt: usize) -> [[f64; 2]; 4] {
        assert!(p <= 1.); let list = triples(); let at: Vec<(f64, f64, f64)> = radii.iter().flat_map(|(r, wr)| angles.iter().map(move |(t, wt)| (*r, *t, wr * wt * 2. * r.powi(3) / (8. * PI * PI)))).collect(); let own = two(self.s, self.ball, self.on, &self.e, p);
        let part = par(at.len(), nt, |j| { let (r, t, w) = at[j]; let x = Spot::new(p, r, t); let (d3, d4, w3) = self.delta(p, r, t, &list, true); let v3 = self.ln.three(self.s, &x, &list); let (k, k1) = (self.s.den(x.z), self.s.den(x.z1)); let y = two(self.s, self.ball, self.on, &self.e, r); let mut o = [[0.; 2]; 4];
            for m in 0..2 { for i in 0..2 { o[0][m] -= w * y[i] / (k[i] * k[i]) * d4[2 * m + i]; } } for (h, [q, a, b]) in list.iter().enumerate() { let (c, m) = if *q < 5 { (0.2, 0) } else { (1., 1) }; let (i, j) = ((*b == 5) as usize, (*a == 5) as usize); let g = w * c * 4. / (k[i] * k1[j]); o[1][m] += g * 2. * v3[h] * d3[h] * y[i] / k[i]; o[2][m] -= g * d3[h] * w3[h]; }
            let u = self.unit(r, t); for m in 0..2 { o[3][m] -= w * u * own[m]; } o });
        part.iter().fold([[0.; 2]; 4], |o, x| std::array::from_fn(|i| std::array::from_fn(|m| o[i][m] + x[i][m])))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// Ray: W' = a V - V' in t returns V(1) for any exponents; the p^4 order of V is taken as zero, and an addition to W of this order does not affect the answer.
    #[test]
    fn ray() {
        let v = |t: f64| 0.3 + 0.7 * t * t + 0.1 * t.powi(6) * (-0.5 * t * t).exp(); let d = |t: f64| 1.4 * t * t + 0.1 * (6. - t * t) * t.powi(6) * (-0.5 * t * t).exp(); for big in [0.4, 3.] { let r = Ray::new(big); let at = |t: f64| t * big; for a in [4.3, 4.4] { for c in [0., 0.1] { let x = r.sum(a, &|i| { let t = at(r.ts[i]); a * v(t) - d(t) + c * t.powi(4) }); assert!((x - v(big)).abs() < 5e-3 * v(big), "{big} {a}: {x} {}", v(big)); } } }
    }
    /// At p -> 0 the contribution of the deltas is the same for spin 2 and scalar (one mass of h), although their h^3 and h^4 vertices differ; this holds for each part separately. The field is a scalar: it is cheap, but its contribution is small, so the threshold is relative.
    #[test]
    fn slow_modes() {
        let s = State::read(&crate::state::plain()); let ball = Ball::new([6, 6, 6]); let on = [true, false, false]; let e = [0.1, 0., 0.]; let l = crate::ratio::of_matter(&s, &ball, on, &e, 4); let ln = Links::new(); let w = Set { ln: &ln, s: &s, l: &l, ball: &ball, on, e, eta: -0.2 }; let o = w.run(0.05, &[(0.8, 0.5), (2., 1.)], &Grid { nr: 1, na: 6, top: 0. }.angles(), 4); println!("{o:?}");
        for i in 0..4 { assert!((o[i][0] - o[i][1]).abs() < 0.05 * o[1][0].abs(), "{i}: {o:?}"); } assert!(o[1][0].abs() > 1e-7);
    }
}
