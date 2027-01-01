//! Cubes of curvature R^3, R S^2, R C^2, S^3, C S S, C^3 (S - traceless Ricci, C - Weyl) in the couplings of three and four h on a flat background: g = e^h, tr h = 0.
//! Curvature starts at first order in h, so the cubes do not change the propagator, h^3 is the product of three linear curvatures, in h^4 one of the three is of second order.
//! In the frame e^{h/2} the Riemann tensor is three 3 x 3 matrices: A = W+ + R/12, C = W- + R/12, B - traceless Ricci; the indices are the self-dual and anti-self-dual parts of a pair.
//! Each curvature is smeared: f(-D^2) Riem, f(z) = (1 + z / b)^-n. This is covariant for any f, and n = 0 means constant coefficients.
use gamma2::geo::{dot, mm, M4, V4};
type M3 = [f64; 9];
/// Coefficients of sqrt g R^3, R S^2, R C^2, S^3, C S S, C^3 in the action - w R - C R^2 / 2 + ... in units of k^-2, width b and smearing degree n.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cubes { pub c: [f64; 6], pub b: f64, pub n: i32 }
/// Curvature A, B, C.
#[derive(Clone, Copy, Debug)]
struct Riem { a: M3, b: M3, c: M3 }
/// The same curvature for the cubes: R, W+, W-, B.
#[derive(Clone, Copy, Debug)]
struct Split { r: f64, p: M3, q: M3, b: M3 }
/// Smeared curvature v and its derivative b d/db: rate v + own; a single wave has no own.
#[derive(Clone, Copy, Debug)]
pub struct Soft { v: Split, rate: f64, own: Option<Split> }
/// One wave: h, momentum, unsmeared curvature, connection and smeared curvature.
#[derive(Clone, Copy, Debug)]
pub struct Wave { h: M4, k: V4, raw: Riem, w: Conn, pub soft: Soft }
/// Connection omega_m or a one-index form: [m][self-dual (3), anti-self-dual (3)].
type Conn = [[f64; 6]; 4];
/// Two-index form by the pairs PAIRS.
type Two = [[f64; 6]; 6];
impl Riem {
    const ZERO: Riem = Riem { a: [0.; 9], b: [0.; 9], c: [0.; 9] };
    #[inline(always)] fn add(&mut self, k: f64, o: &Riem) { for i in 0..9 { self.a[i] += k * o.a[i]; self.b[i] += k * o.b[i]; self.c[i] += k * o.c[i]; } }
    #[inline(always)] fn split(&self, f: f64) -> Split { let t = (self.a[0] + self.a[4] + self.a[8]) / 3.; let weyl = |m: &M3| { let mut m = *m; for i in 0..3 { m[4 * i] -= t; } m.map(|x| f * x) }; Split { r: 12. * f * t, p: weyl(&self.a), q: weyl(&self.c), b: self.b.map(|x| f * x) } }
}
#[inline(always)] fn cross(a: &[f64], b: &[f64]) -> [f64; 3] { [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]] }
/// Parts of the antisymmetric matrix X: x_i = eta^i_bc X_bc / 4, eta^i_jk = eps_ijk, eta^i_j3 = +-delta_ij; here X = a b^T - b a^T.
#[inline(always)] fn wedge(a: &V4, b: &[f64]) -> [f64; 6] { let s = cross(a, b); let mut o = [0.; 6]; for i in 0..3 { let t = a[i] * b[3] - a[3] * b[i]; o[i] = 0.5 * (s[i] + t); o[3 + i] = 0.5 * (s[i] - t); } o }
#[inline(always)] fn mul(a: &M3, b: &M3) -> M3 { let mut o = [0.; 9]; for i in 0..3 { for k in 0..3 { let x = a[3 * i + k]; for j in 0..3 { o[3 * i + j] += x * b[3 * k + j]; } } } o }
#[inline(always)] fn tr2(a: &M3, b: &M3) -> f64 { let mut s = 0.; for i in 0..9 { s += a[i] * b[i]; } s }
#[inline(always)] fn on(m: &M4, v: &V4) -> V4 { let mut o = [0.; 4]; for i in 0..4 { for j in 0..4 { o[i] += m[4 * i + j] * v[j]; } } o }
/// Pairs of form indices: their parts are assembled the same way, s + t and s - t.
const PAIRS: [(usize, usize); 6] = [(1, 2), (2, 0), (0, 1), (0, 3), (1, 3), (2, 3)];
/// From the components by form pairs - the matrices A, B, C.
#[inline(always)] fn gather(r: &Two) -> Riem { let mut o = Riem::ZERO; for i in 0..3 { let (x, y) = (&r[i], &r[3 + i]); for j in 0..3 { o.a[3 * i + j] = x[j] + y[j]; o.b[3 * i + j] = x[3 + j] + y[3 + j]; o.c[3 * i + j] = x[3 + j] - y[3 + j]; } } o }
/// Add -c (k_m w_n - k_n w_m).
#[inline(always)] fn curl(o: &mut Two, c: f64, k: &V4, w: &Conn) { for (o, (m, n)) in o.iter_mut().zip(PAIRS) { let (x, y) = (c * k[n], c * k[m]); for i in 0..6 { o[i] += x * w[m][i] - y * w[n][i]; } } }
/// Rotation of the curvature by the connection: [w, T] over the form and group indices; in parts [x, y] = -2 x X y.
#[inline(always)] fn turn(w: &[f64; 6], r: &Riem) -> Riem {
    let side = |x: &[f64], y: &[f64], m: &M3| -> M3 { let mut o = [0.; 9]; for j in 0..3 { let c = cross(x, &[m[j], m[3 + j], m[6 + j]]); for i in 0..3 { o[3 * i + j] -= 2. * c[i]; } } for i in 0..3 { let c = cross(y, &m[3 * i..3 * i + 3]); for j in 0..3 { o[3 * i + j] -= 2. * c[j]; } } o };
    let (p, q) = (&w[..3], &w[3..]); Riem { a: side(p, p, &r.a), b: side(p, q, &r.b), c: side(q, q, &r.c) }
}
impl Cubes {
    /// "c1/c2/c3/c4/c5/c6/b/n".
    pub fn read(s: &str) -> Cubes { let v: Vec<f64> = s.split('/').map(|x| x.parse().unwrap_or_else(|_| panic!("cubes: not a number {x}"))).collect(); assert!(v.len() == 8 && v[6] > 0. && v[7] >= 0. && v[7].fract() == 0., "cubes: six coefficients, width b > 0 and integer degree n, separated by /, not {s}"); Cubes { c: v[..6].try_into().unwrap(), b: v[6], n: v[7] as i32 } }
    /// Solution line with the prefix "cubes=...:" before the number: [cubes, line without the prefix]. Zero coefficients are the same as without cubes.
    pub fn split(line: &str) -> (Option<Cubes>, &str) { match line.strip_prefix("cubes=") { None => (None, line), Some(l) => { let (c, rest) = l.split_once(':').expect("cubes=...:solution line"); (Some(Cubes::read(c)).filter(|c| c.c != [0.; 6]), rest) } } }
    /// Prefix for split.
    pub fn tag(&self) -> String { format!("cubes={}/{}/{}:", self.c.map(|x| format!("{x}")).join("/"), self.b, self.n) }
    /// f(z) and b df/db.
    #[inline(always)] fn soft(&self, z: f64) -> [f64; 2] { if self.n == 0 { return [1., 0.]; } let u = self.b / (self.b + z); let f = u.powi(self.n); [f, self.n as f64 * f * (1. - u)] }
    /// Divided difference f[x, y] and its b d/db.
    #[inline(always)] fn slope(&self, x: f64, y: f64) -> [f64; 2] { let (u, v) = (self.b / (self.b + x), self.b / (self.b + y)); let mut o = [0.; 2]; for k in 1..=self.n { let t = -u.powi(k) * v.powi(self.n + 1 - k) / self.b; o[0] += t; o[1] += t * (k as f64 * (1. - u) + (self.n + 1 - k) as f64 * (1. - v) - 1.); } o }
    pub fn wave(&self, h: &M4, k: &V4) -> Wave {
        debug_assert!((h[0] + h[5] + h[10] + h[15]).abs() < 1e-9 * (1. + dot(h, h)), "trace of h is not zero"); let w: Conn = std::array::from_fn(|m| wedge(k, &h[4 * m..4 * m + 4]).map(|x| -0.5 * x)); let mut r = [[0.; 6]; 6]; curl(&mut r, 1., k, &w); let raw = gather(&r); let f = self.soft(dot(k, k)); Wave { h: *h, k: *k, raw, w, soft: Soft { v: raw.split(f[0]), rate: f[1] / f[0], own: None } }
    }
    /// Smeared curvature, bilinear in two waves.
    pub fn pair(&self, x: &Wave, y: &Wave) -> Soft {
        let sum: V4 = std::array::from_fn(|i| x.k[i] + y.k[i]); let (xy, xk, yk) = (mm(&x.h, &y.h), on(&x.h, &y.k), on(&y.h, &x.k)); let yx: M4 = std::array::from_fn(|i| xy[4 * (i % 4) + i / 4]); let both: M4 = std::array::from_fn(|i| 0.125 * (xy[i] + yx[i]));
        // (d e^c)(E_a, E_b) of second order for the frame e = e^{h/2} is a sum of terms v_a M_bc - v_b M_ac, each with the connection (v_a (M - M^T)_bc - v_b (M + M^T)_ac + v_c (M + M^T)_ab) / 2
        let mut w: Conn = [[0.; 6]; 4]; let quarter: V4 = std::array::from_fn(|i| -0.25 * (y.k[i] - x.k[i])); let skew: M4 = std::array::from_fn(|i| xy[i] - yx[i]); let part = { let m = &skew; let s = [m[6], m[8], m[1]]; let t = [m[3], m[7], m[11]]; let mut o = [0.; 6]; for i in 0..3 { o[i] = 0.25 * (s[i] + t[i]); o[3 + i] = 0.25 * (s[i] - t[i]); } o };
        for a in 0..4 { let row = 4 * a..4 * a + 4; let mut add = |k: f64, v: &V4, m: &[f64]| { let u = wedge(v, m); for i in 0..6 { w[a][i] -= k * u[i]; } }; add(1., &sum, &both[row.clone()]); add(-0.25, &xk, &y.h[row.clone()]); add(-0.25, &yk, &x.h[row.clone()]); let near: V4 = std::array::from_fn(|c| xy[4 * a + c] + yx[4 * a + c]); add(-0.125, &sum, &near); for i in 0..6 { w[a][i] += quarter[a] * part[i]; } }
        // R(E_a, E_b) = E_a w_b - E_b w_a + (d e^c)(E_a, E_b) w_c + [w_a, w_b]; [,] = -2 X, and the square of i gives another minus
        let mut r = [[0.; 6]; 6]; curl(&mut r, 1., &sum, &w); curl(&mut r, -0.5, &xk, &y.w); curl(&mut r, -0.5, &yk, &x.w); let on_w = |h: &M4, w: &Conn| -> Conn { let mut o = [[0.; 6]; 4]; for a in 0..4 { for c in 0..4 { let k = h[4 * a + c]; for i in 0..6 { o[a][i] += k * w[c][i]; } } } o }; curl(&mut r, 0.5, &y.k, &on_w(&y.h, &x.w)); curl(&mut r, 0.5, &x.k, &on_w(&x.h, &y.w));
        for (r, (m, n)) in r.iter_mut().zip(PAIRS) { for s in [0, 3] { let (a, b) = (cross(&x.w[m][s..], &y.w[n][s..]), cross(&y.w[m][s..], &x.w[n][s..])); for i in 0..3 { r[s + i] += 2. * (a[i] + b[i]); } } }
        let r = gather(&r); let z = dot(&sum, &sum); if self.n == 0 { return Soft { v: r.split(1.), rate: 0., own: None }; } let f = self.soft(z); let mut o = [Riem::ZERO; 2]; for (o, f) in o.iter_mut().zip(f) { o.add(f, &r); }
        // -D^2 of first order in wave q on the curvature of wave p: -K q k + (K + k)_m w_m
        for (p, q, hk) in [(x, y, &yk), (y, x, &xk)] { let mut a = [0.; 6]; for m in 0..4 { let k = sum[m] + p.k[m]; for i in 0..6 { a[i] += k * q.w[m][i]; } } let mut d = turn(&a, &p.raw); d.add(-dot(&sum, hk), &p.raw); for (o, f) in o.iter_mut().zip(self.slope(dot(&p.k, &p.k), z)) { o.add(f, &d); } } Soft { v: o[0].split(1.), rate: 0., own: Some(o[1].split(1.)) }
    }
    /// Coefficient of the product of three different curvatures in the sum of cubes.
    #[inline(always)] fn cube(&self, x: &Split, y: &Split, z: &Split) -> f64 {
        let c = &self.c; let l = [x, y, z]; let mut o = 6. * c[0] * x.r * y.r * z.r;
        if c[1] != 0. || c[2] != 0. { for i in 0..3 { let (j, k) = (l[(i + 1) % 3], l[(i + 2) % 3]); o += 8. * l[i].r * (c[1] * tr2(&j.b, &k.b) + c[2] * (tr2(&j.p, &k.p) + tr2(&j.q, &k.q))); } }
        if c[3] != 0. { let mut s = 0.; for (a, b, d) in [(x, y, z), (y, z, x), (z, x, y)] { let (u, v) = (cross(&b.b[3..6], &d.b[6..]), cross(&d.b[3..6], &b.b[6..])); for i in 0..3 { s += a.b[i] * (u[i] + v[i]); } } o += S3 * c[3] * s; }
        if c[4] != 0. { let mut s = 0.; for i in 0..3 { let (b, d) = (&l[(i + 1) % 3].b, &l[(i + 2) % 3].b); s += tr2(&mul(&l[i].p, b), d) + tr2(&mul(b, &l[i].q), d); } o += CSS * c[4] * s; }
        if c[5] != 0. { o += 48. * c[5] * (tr2(&mul(&x.p, &y.p), &z.p) + tr2(&mul(&x.q, &y.q), &z.q)); } o
    }
    /// Vertex from three smeared curvatures and its b d/db.
    pub fn form(&self, x: &Soft, y: &Soft, z: &Soft) -> [f64; 2] { let v = self.value(x, y, z); let mut o = [v, (x.rate + y.rate + z.rate) * v]; if let Some(d) = &x.own { o[1] += self.cube(d, &y.v, &z.v); } if let Some(d) = &y.own { o[1] += self.cube(&x.v, d, &z.v); } if let Some(d) = &z.own { o[1] += self.cube(&x.v, &y.v, d); } o }
    /// The same without the derivative.
    pub fn value(&self, x: &Soft, y: &Soft, z: &Soft) -> f64 { self.cube(&x.v, &y.v, &z.v) }
    /// Four-h vertex: over one pair of waves in second order.
    pub fn four(&self, w: [&Wave; 4]) -> [f64; 2] { let mut o = [0.; 2]; for (i, j, k, l) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (1, 2, 0, 3), (1, 3, 0, 2), (2, 3, 0, 1)] { let v = self.form(&self.pair(w[i], w[j]), &w[k].soft, &w[l].soft); for a in 0..2 { o[a] += v[a]; } } o }
    /// The same vertex for h(p) h(-p) i(q) i(-q): x, i - waves at p and q, j - i at -q, two - the pair (h, h). The curvature at -k is the same, so there are two different mixed pairs.
    pub fn twice(&self, x: &Wave, i: &Wave, j: &Wave, two: &Soft) -> [f64; 2] { let (a, b) = (&x.soft, &i.soft); let v = [self.form(two, b, b), self.form(&self.pair(j, i), a, a), self.form(&self.pair(x, i), a, b), self.form(&self.pair(x, j), a, b)]; std::array::from_fn(|m| v[0][m] + v[1][m] + 2. * (v[2][m] + v[3][m])) }
    /// Rate of the vertex with the full graviton line: (4 - eta) V - sum q dV/dq; V(λ q; b) = λ^6 V(q; b / λ^2).
    pub fn rate(v: &[f64; 2], eta: f64) -> f64 { -(2. + eta) * v[0] + 2. * v[1] }
}
/// tr S^3 = S3 det B.
const S3: f64 = -24.;
/// C_abcd S_ac S_bd = CSS / 2 (tr W+ B B^T + tr B W- B^T).
const CSS: f64 = 8.;
#[cfg(test)]
#[path = "exact/cubes.rs"]
mod exact;
#[cfg(test)]
#[path = "exact/coords.rs"]
mod coords;
