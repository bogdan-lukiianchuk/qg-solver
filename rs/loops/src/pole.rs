//! "Scalar q - TT k" exchange in S_D at s = 0 by the exact vertex (docs/formulas.md, 4). At the zero of the TT denominator it gives -G / sqrt(m), and the table grid does not resolve the sphere |k| = p0 of thickness sqrt(m / b) (error up to 30 %). So the flow takes the almost singular part of the exchange from here and subtracts it from the table sums on their grid. The whole exchange cannot be taken out: it grows as p^2 and cancels with terms that are not here.
use crate::sum::{gauss, Ready};
const PI: f64 = std::f64::consts::PI;
/// Beyond this q there is no regulator (sum::TOP = 6.3 = q^2).
const REACH: f64 = 2.5;
const EDGE: f64 = 0.3;
/// Sums over the five polarizations of the wave e and the five modes h: AA, AB, AX, BB, BX, XX are polynomials in c = cos(p, k); A = e:h, B = k.e.h.p, X = (p.h.p)(k.e.k) at unit p and k.
fn poly() -> &'static [[f64; 9]; 6] { static P: std::sync::OnceLock<[[f64; 9]; 6]> = std::sync::OnceLock::new(); P.get_or_init(|| {
    let at: [f64; 9] = std::array::from_fn(|i| (PI * (i as f64 + 0.5) / 9.).cos()); let v = at.map(raw); let mut o = [[0.; 9]; 6]; for (j, o) in o.iter_mut().enumerate() { let s = crate::func::solve(at.iter().map(|c| (0..9).map(|n| c.powi(n)).collect()).collect(), v.iter().map(|v| v[j]).collect()); o.copy_from_slice(&s); } o }) }
/// The same sums directly over the basis.
fn raw(c: f64) -> [f64; 6] { let s = (1. - c * c).sqrt(); type T = [[f64; 4]; 4];
    let basis = |n: [f64; 2]| -> Vec<T> { let v = [[-n[1], n[0], 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]]; let r = 0.5f64.sqrt(); let u = 6f64.sqrt().recip(); let m = |k: &[(usize, usize, f64)]| -> T { let mut o = [[0.; 4]; 4]; for (i, j, k) in k { for a in 0..4 { for b in 0..4 { o[a][b] += k * v[*i][a] * v[*j][b]; } } } o }; vec![m(&[(0, 1, r), (1, 0, r)]), m(&[(0, 2, r), (2, 0, r)]), m(&[(1, 2, r), (2, 1, r)]), m(&[(1, 1, r), (2, 2, -r)]), m(&[(0, 0, 2. * u), (1, 1, -u), (2, 2, -u)])] };
    let (p, k) = ([1., 0., 0., 0.], [c, s, 0., 0.]); let mut o = [0.; 6]; for e in basis([1., 0.]) { for h in basis([c, s]) { let (mut a, mut b, mut x, mut y) = (0., 0., 0., 0.); for i in 0..4 { for j in 0..4 { a += e[i][j] * h[i][j]; x += p[i] * h[i][j] * p[j]; y += k[i] * e[i][j] * k[j]; for l in 0..4 { b += k[i] * e[i][j] * h[j][l] * p[l]; } } } let x = x * y; for (o, v) in o.iter_mut().zip([a * a, a * b, a * x, b * b, b * x, x * x]) { *o += v; } } } o }
/// Integrand at external momentum p: q^2 = z is the scalar with Y, k2 is TT. outer - instead of this Y at TT (q), the scalar inside (k); only for cross-checking with the tables.
struct Point { p: f64, w: f64, dp: f64, /** D' where both hard momenta coincide; otherwise from the state */ tan: Option<f64> }
impl Point {
    fn new(x: &Ready, p: f64) -> Point { Point { p, w: x.x.w, dp: x.x.d.at(p * p), tan: None } }
    /// Sum of the squares of the vertex / 5: z is the scalar, k2 is TT; c, d are C(z) and D(z), dk is D(k2).
    fn square(&self, z: f64, k2: f64, c: f64, d: f64, dk: f64, x: &Ready) -> f64 {
        let pp = self.p * self.p; let (pk, qp, qk) = (0.5 * (z - pp - k2), 0.5 * (k2 - z - pp), 0.5 * (pp - z - k2)); let div = |a: f64, b: f64, u: f64, v: f64| if (a - b).abs() < 1e-4 * (1. + a) { x.slope(0.5 * (a + b)) } else { (u - v) / (a - b) };
        let (gk, gp, gg) = (2. * k2 * div(z, k2, d, dk), 2. * pp * div(z, pp, d, self.dp), pp * k2 * self.tan.unwrap_or_else(|| div(pp, k2, self.dp, dk)));
        let a = 3. * pp * z * c + self.w * pp + 2. * qk * pp * (self.w + self.dp * pp) / z + gk * qp * (qp + 0.5 * pp) + gp * qk * (qk + 0.5 * k2) - 0.5 * gg * (pp + k2 + z); let m = self.p * k2.sqrt(); let (b, h) = ((2. * gk * qp + 2. * gp * qk - 2. * gg) * m, (gk + gp) * m * m);
        let t = (pk / m).clamp(-1., 1.); let v = poly().each_ref().map(|q| q.iter().rev().fold(0., |s, q| s * t + q)); (a * a * v[0] + 2. * a * b * v[1] + 2. * a * h * v[2] + b * b * v[3] + 2. * b * h * v[4] + h * h * v[5]) / 5. }
    /// near - only the almost singular part: 1/m replaced by 1/m - 1/sqrt(m^2 + EDGE^2), m = 2 A_T / (w k^2); far from the dip it falls as m^-3.
    fn term(&self, z: f64, k2: f64, x: &Ready, near: bool) -> f64 { let (u, v) = (x.four(z), x.four(k2)); let m = 2. * v.2 / (self.w * k2); let g = if near { 1. - m / m.hypot(EDGE) } else { 1. }; g * u.5 / (u.3 * u.3 * v.2) * self.square(z, k2, u.0, u.1, v.1, x) }
    fn outer(&self, z: f64, k2: f64, x: &Ready) -> f64 { let (u, v) = (x.four(z), x.four(k2)); u.4 / (u.2 * u.2 * v.3) * self.square(k2, z, v.0, v.1, u.1, x) }
}
/// Narrowest place of the TT denominator: k and the width sqrt(m / b), where 2 A_T / (w k^2) = m + b (k - k0)^2.
pub fn dip(x: &Ready, last: f64) -> (f64, f64) { let f = |k: f64| 2. * x.four(k * k).2 / (x.x.w * k * k); let n = ((last - 1.5) / 0.02) as usize; let k = (0..n).map(|i| 1.5 + 0.02 * i as f64).min_by(|a, b| f(*a).total_cmp(&f(*b))).unwrap_or(1.5); let b = (f(k + 0.05) + f(k - 0.05) - 2. * f(k)) / 0.005; if b <= 0. { return (k, 0.5); } let k0 = k - 0.05 * (f(k + 0.05) - f(k - 0.05)) / (2. * (f(k + 0.05) + f(k - 0.05) - 2. * f(k))); let k0 = k0.clamp(k - 0.02, k + 0.02); (k0, (f(k0).max(1e-9) / b).sqrt().min(0.5)) }
/// 2 A_T / (w k^2) at k = k0: bottom of the dip; non-positive - the denominator changed sign.
pub fn depth(x: &Ready, k0: f64) -> f64 { 2. * x.four(k0 * k0).2 / (x.x.w * k0 * k0) }
/// Almost singular part of the exchange by exact quadrature: d^4q = 4 pi y (k q / p) dk dq, y is the distance to the axis, at the edges in q there is a root; in k the nodes are refined at dip as sinh, in q - Gauss in the angle t, q = q0 + (q1 - q0) (1 + sin t) / 2. In q 48 nodes are needed: A_S is small at q = 0, and with 20 nodes at p close to k0 the error is 1 %.
pub fn fine(x: &Ready, p: f64, (k0, s): (f64, f64)) -> f64 {
    static G: std::sync::OnceLock<[Vec<(f64, f64)>; 2]> = std::sync::OnceLock::new(); let [gk, gq] = G.get_or_init(|| [gauss(28), gauss(48)]); let o = Point::new(x, p); let (lo, hi) = ((p - REACH).max(0.), p + REACH); let mut e = vec![lo, p, hi]; if REACH > p { e.push(REACH - p); } if k0 > lo && k0 < hi { e.push(k0); } e.sort_by(f64::total_cmp); let mut sum = 0.;
    for e in e.windows(2) { if e[1] - e[0] < 1e-9 { continue; } let (a, b) = (((e[0] - k0) / s).asinh(), ((e[1] - k0) / s).asinh()); for (t, u) in gk { let t = 0.5 * (a + b + t * (b - a)); let k = k0 + s * t.sinh(); let wk = 0.5 * u * (b - a) * s * t.cosh(); let (q0, q1) = ((p - k).abs(), (p + k).min(REACH)); if q1 <= q0 || k < 1e-6 { continue; }
        for (r, v) in gq { let (sn, cs) = (0.5 * PI * r).sin_cos(); let q = 0.5 * (q0 + q1 + sn * (q1 - q0)); let y = (4. * p * p * k * k - (p * p + k * k - q * q).powi(2)).max(0.).sqrt() / (2. * p); sum += wk * 0.25 * PI * cs * v * (q1 - q0) * 4. / PI * y * k * q / p * o.term(q * q, k * k, x, true); } } }
    2.5 * sum / p.powi(4) }
/// Repulsion of the dip k0 with curvature b (2 A_T / (w k^2) = m + b (k - k0)^2) in dm/dtau = -A + sum_i B_i f(q_i, s) / sqrt(m), s = sqrt(m / b): pairs (q_i, B_i), q is the soft momentum of the scalar. B_i is the limit m -> 0, an integral over the sphere |k| = |p| = k0; in the vertex D(k0^2) = -w / k0^2, D' = w / k0^4.
pub fn walls(x: &Ready, k0: f64, b: f64) -> Vec<(f64, f64)> { let z0 = k0 * k0; let w = x.x.w; let o = Point { p: k0, w, dp: -w / z0, tan: Some(w / (z0 * z0)) }; let top = REACH.min(2. * k0); let unit = 2.5 / (z0 * z0) * 4. / PI * 2. * PI / (w * z0 * b.sqrt()) * z0 / (960. * PI * PI * w); [0., 0.1, 0.2, 0.35, 0.55, 0.8, 1.1, 1.5, 1.95, 2.5f64].map(|q| q / REACH * top).windows(2).flat_map(|c| gauss(12).into_iter().map(|(t, u)| (c[0] + 0.5 * (c[1] - c[0]) * (1. + t), 0.5 * u * (c[1] - c[0]))).collect::<Vec<_>>()).map(|(q, u)| { let z = q * q; let v = x.four(z); let y = q * (1. - z / (4. * z0)).max(0.).sqrt(); (q, unit * u * y * q * v.5.abs() / (v.3 * v.3) * o.square(z, z0, v.0, v.1, -w / z0, x)) }).collect() }
/// Finite width s of the dip: |k - k0| not greater than q, and int sqrt(q^2 - t^2) / (m + b t^2) dt = pi q / sqrt(m b) f(q, s), f = sqrt(1 + s^2 / q^2) - s / q. A narrow dip - f = 1, a wide one - q / (2 s).
pub fn wide(q: f64, s: f64) -> f64 { let r = s / q; 1. / ((1. + r * r).sqrt() + r) }
/// Sum walls: B of a narrow dip.
pub fn wall(x: &Ready, k0: f64, b: f64) -> f64 { walls(x, k0, b).iter().map(|v| v.1).sum() }
/// The same on the table grid at (sum::grid); all - the exchange as a whole, with both orders, for cross-checking with the tables.
pub fn coarse(x: &Ready, p: f64, at: &[(f64, f64, f64)], all: bool) -> f64 { let o = Point::new(x, p); 2.5 / p.powi(4) * at.iter().map(|(a, y, w)| { let z = a * a + y * y; if z > REACH * REACH { return 0.; } 0.5 * w * [a - p, a + p].iter().map(|b| { let k2 = b * b + y * y; o.term(z, k2, x, !all) + if all { o.outer(z, k2, x) } else { 0. } }).sum::<f64>() }).sum::<f64>() }
#[cfg(test)]
mod tests {
    use super::*; use crate::{func::*, sum::*};
    fn some() -> State { let p: Vec<f64> = (0..60).map(|i| (0.02 * ((0.15 * i as f64).exp() - 1.)).sqrt()).collect(); State { s: 0., m: 0., w: 0.06, c: Fun::engine(&p, &p.iter().map(|p| 0.03 + 0.2 / (1. + p * p)).collect::<Vec<_>>(), 2., 8.), d: Fun::engine(&p, &p.iter().map(|p| -0.012 / (1. + 0.02 * p.powi(4))).collect::<Vec<_>>(), 2., 8.), reg: 2. } }
    fn star() -> State { State { s: 0., m: 0., w: 0.022, c: Fun::constant(0.05), d: Fun::constant(0.), reg: 2. } }
    /// The same sum as that of the tables: vertex, measures and factors; the remainder of 0.7 % is the gauge of the tables b = -999, the vertex is derived at tr h = 0.
    #[test]
    fn table() { let ib = 4. / -998.; let (x, y) = (some(), star()); for p in [1.3, 3.] { let r = x.with(&y, [1., 0.], ib, top(p)); assert!(r.clean); let t = shared(p, 0, ib, 0.25).parts(&r, 4)[2]; let c = coarse(&r, p, &grid(p, 0.25), true); assert!((c / t - 1.).abs() < 1e-2, "p {p}: {c} {t}"); } }
    /// B is the limit m -> 0 and does not depend on the margin of the state itself, at large w too: the leading terms of the vertex of order w^2 cancel, and a slope of D not at m = 0 would give an extra of order m w. Both states have the same C, curvature and D at soft q.
    #[test]
    fn wall_flat() { let y = star(); let (w, z0) = (40., 1000.); let v: Vec<f64> = [3e-3, 1e-5].iter().map(|m| { let p: Vec<f64> = (0..140).map(|i| 0.3 * i as f64).collect(); let x = State { w, d: Fun::engine(&p, &p.iter().map(|p| { let z = p * p; let r = z / z0; -w / z0 * (2. - r) * (1. + (m - m * (1. - r).powi(2)) * -1.) }).collect::<Vec<_>>(), 2., 8.), ..some() }; let r = x.with(&y, [1., 0.], 0., 1500.); wall(&r, z0.sqrt(), 1e-3) }).collect(); assert!((v[0] / v[1] - 1.).abs() < 0.02, "{v:?}"); }
    /// The limit wall is the slope of fine in 1 / sqrt(m) at p = k0. D is a polynomial in z without nodes: spline ripples between nodes, 1e-5, would be larger than m itself.
    #[test]
    fn wall_slope() { let y = star(); let v: Vec<(f64, f64, f64)> = [4e-4f64, 1e-4, 2.5e-5].iter().map(|m| { let k = 0.06 * (m - 1.); let p: Vec<f64> = (0..400).map(|i| 0.0125 * i as f64).collect(); let x = State { d: Fun::engine(&p, &p.iter().map(|p| k / 7. * (2. - p * p / 7.)).collect::<Vec<_>>(), 2., 8.), ..some() }; let r = x.with(&y, [1., 0.], 0., 24.); let at = dip(&r, 4.); let f = |k: f64| depth(&r, k); let b = (f(at.0 + 0.03) + f(at.0 - 0.03) - 2. * f(at.0)) / 1.8e-3; (-at.0 * at.0 * fine(&r, at.0, at) / (960. * PI * PI * 0.06), f(at.0).sqrt().recip(), wall(&r, at.0, b)) }).collect(); let g: Vec<f64> = v.windows(2).map(|v| (v[1].0 - v[0].0) / (v[1].1 - v[0].1) / v[1].2).collect(); assert!((g[1] - 1.).abs() < 0.03 && (g[1] - 1.).abs() < (g[0] - 1.).abs() + 0.005, "{g:?} {v:?}"); }
    /// Exact quadrature against a dense grid where both converge, and the law -G / sqrt(m) at margin down to 1e-5.
    #[test]
    fn limit() { let ib = 4. / -998.; let y = star(); let x = some(); let r = x.with(&y, [1., 0.], ib, 60.); assert!(r.clean); let at = dip(&r, 6.); for p in [0.8, 1.7, 2.4, 2.6, 3.5] { let (a, b) = (fine(&r, p, at), coarse(&r, p, &grid(p, 4.), false)); assert!((a / b - 1.).abs() < 1e-4, "p {p}: {a} {b}"); }
        let g: Vec<f64> = [1e-3f64, 1e-4, 1e-5].iter().map(|m| { let k = 0.06 * (m - 1.); let u = |z: f64| (k / 7. * (2. - z / 7.)).max(-1.); let p: Vec<f64> = (0..80).map(|i| 0.1 * i as f64).collect(); let x = State { d: Fun::engine(&p, &p.iter().map(|p| u(p * p)).collect::<Vec<_>>(), 2., 8.), ..some() }; let r = x.with(&y, [1., 0.], ib, 60.); assert!(r.clean); let at = dip(&r, 4.); let f = |k: f64| 2. * r.four(k * k).2 / (0.06 * k * k); (fine(&r, 2.6, at), f(at.0).sqrt().recip()) }).collect::<Vec<_>>().windows(2).map(|w| (w[1].0 - w[0].0) / (w[1].1 - w[0].1)).collect(); assert!(g[0] < 0. && (g[1] / g[0] - 1.).abs() < 0.05, "{g:?}"); }
}
