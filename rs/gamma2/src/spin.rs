//! Fields with spin in the metric 1 + sum e_i h_i: symmetric frame, spin connection, operator K = -(d + w)_a sqrt g g^{ab} (d + w)_b + E, symmetric and real.
//! Weyl: one chirality, 2 x 2 matrices as quaternions, E = sqrt g R/4, W = -1/2 Tr ln K (Dirac - two Weyls). Vec1: vector in the frame, E = sqrt g Ric, W = 1/2 Tr ln K; the ghosts of the vector field give -2 scalars.
use crate::{diag::*, geo::*, poly::*, verts::{gamma2, scalar}};
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Field { Scalar, Weyl, Vec1 }
impl Field {
    /// Factor at Tr ln K.
    pub fn coef(self) -> f64 { if self == Field::Weyl { -0.5 } else { 0.5 } }
    /// Quadratic part of W2: [a1, c1, a2, c2] in units of 1/(16 pi^2); the check is checks::two_point_spin.
    pub fn w2(self) -> [f64; 4] { match self { Field::Scalar => crate::w2::SCALAR, Field::Weyl => [1. / 40., -3. / 50., -1. / 120., 77. / 3600.], Field::Vec1 => [7. / 60., -71. / 450., -1. / 40., 2. / 75.] } }
}
pub const ALL: [Field; 3] = [Field::Scalar, Field::Weyl, Field::Vec1];
/// Frame (e e = g), its inverse and the connection w_a^{ij} (d = i k, w = i w^) over proper subsets of legs: [s][a] - matrix ij. All legs at once give a loop with one vertex, it is zero.
pub fn frame(g: &Geo, h: &[M4], all: bool) -> ([M4; 16], [[M4; 4]; 16]) {
    let f = (1usize << h.len()) - !all as usize; let (mut e, mut n, mut w) = ([[0.; 16]; 16], [[0.; 16]; 16], [[[0.; 16]; 4]; 16]); e[0] = ID; n[0] = ID;
    for s in 1..f { let mut x = [0.; 16]; if s.count_ones() == 1 { acc(&mut x, 0.5, &h[s.trailing_zeros() as usize]); } let mut y = [0.; 16];
        for a in subs(s) { if a != 0 && a != s { acc(&mut x, -0.5, &mm(&e[a], &e[s ^ a])); } } e[s] = x;
        for a in subs(s) { if a != s { acc(&mut y, -1., &mm(&n[a], &e[s ^ a])); } } n[s] = y; }
    for s in 1..f { for a in 0..4 { let cov = |t: usize| -> M4 { let mut o = [0.; 16]; acc(&mut o, g.k[t][a], &n[t]); for u in subs(t) { if u != 0 { let m: M4 = std::array::from_fn(|i| g.gam[u][16 * (i / 4) + 4 * a + i % 4]); acc(&mut o, 1., &mm(&m, &n[t ^ u])); } } o };
        for t in subs(s) { if t != 0 { let c = mm(&e[s ^ t], &cov(t)); acc(&mut w[s][a], 1., &c); } } } }
    (n, w)
}
type Q = [f64; 4];
/// Geometry of one set of polarizations, common to all fields.
pub struct Prep { pub g: Geo, n: [M4; 16], w: [[M4; 4]; 16], d: [M4; 16], full: usize, /** subset whose vertex is not needed */ skip: usize, pub dens: Dens }
/// For half-densities: g^(-1/4) by subsets and their momenta.
pub type Dens = Option<([f64; 16], [R2; 16])>;
/// Field vertices by subsets: K = (q + b) G (q + a) + (2q + a + b).up + c, up^x = G^{xy} w_y, c = w.up + E.
pub struct Vt<const N: usize> { pub d: [M4; 16], pub sg: [f64; 16], pub up: Vec<[[f64; N]; 4]>, pub c: Vec<[f64; N]>, pub dens: Dens }
impl Prep {
    pub fn new(k: &[R2], h: &[M4]) -> Prep { Prep::make(k, h, false) }
    /// For a function of the operator rather than a logarithm: operator on half-densities and the vertex with all legs at once.
    pub fn dense(k: &[R2], h: &[M4]) -> Prep { Prep::make(k, h, true) }
    fn make(k: &[R2], h: &[M4], all: bool) -> Prep {
        let nl = h.len(); let full = 1usize << nl; let k4: [V4; 4] = std::array::from_fn(|i| if i < nl { [k[i][0], k[i][1], 0., 0.] } else { [0.; 4] });
        let mut g = Geo::new(k4, false); for (i, h) in h.iter().enumerate() { g.set(i, h); } for s in 1..full { g.fill(s); } let (n, w) = frame(&g, h, all);
        let d = std::array::from_fn(|s| { let mut m = [0.; 16]; if s < full { for a in subs(s) { acc(&mut m, g.sg[a], &g.gi[s ^ a]); } }  m });
        let dens = all.then(|| { let mut r = [0.; 16]; r[0] = 1.; for s in 1..full { let two = |t: usize, r: &[f64; 16]| subs(t).map(|a| r[a] * r[t ^ a]).sum::<f64>(); r[s] = -0.5 * subs(s).map(|t| two(t, &r) * g.sg[s ^ t]).sum::<f64>(); } (r, std::array::from_fn(|s| [g.k[s][0], g.k[s][1]])) });
        Prep { g, n, w, d, full, skip: if all { usize::MAX } else { full - 1 }, dens }
    }
    pub fn scalar(&self) -> Vt<1> { Vt { d: self.d, sg: self.g.sg, up: vec![[[0.]; 4]; self.full], c: vec![[0.]; self.full], dens: self.dens } }
    pub fn weyl(&self) -> Vt<4> {
        static G: std::sync::OnceLock<[[M4; 4]; 4]> = std::sync::OnceLock::new(); let ga = G.get_or_init(|| gamma2(0));
        let qw: Vec<[Q; 4]> = (0..self.full).map(|s| std::array::from_fn(|a| { let mut o = [0.; 4]; for i in 0..4 { for j in 0..4 { if i != j { for c in 0..4 { o[c] += 0.25 * self.w[s][a][4 * i + j] * ga[i][j][4 * c]; } } } } o })).collect();
        self.build(&qw, qmul, |s| [0.25 * self.g.sr[s], 0., 0., 0.])
    }
    pub fn vector(&self) -> Vt<16> {
        // E = sqrt g n Ric n: first n Ric, then with n and with sqrt g
        let (g, n) = (&self.g, &self.n); let f = self.skip; let conv = |x: &dyn Fn(usize, usize) -> M4| -> Vec<M4> { (0..self.full).map(|s| { let mut o = [0.; 16]; if s != f { for a in subs(s) { if a != s { acc(&mut o, 1., &x(a, s ^ a)); } } } o }).collect() };
        let a = conv(&|a, r| mm(&n[a], &g.ric[r])); let b = conv(&|c, r| mm(&a[r], &n[c])); let e = conv(&|z, r| b[r].map(|x| x * g.sg[z])); self.build(&self.w, |a, b| mm(a, b), |s| e[s])
    }
    fn build<const N: usize>(&self, w: &[[[f64; N]; 4]], mul: impl Fn(&[f64; N], &[f64; N]) -> [f64; N], e: impl Fn(usize) -> [f64; N]) -> Vt<N> {
        let (d, f, top) = (&self.d, self.skip, self.full - 1);
        let up: Vec<[[f64; N]; 4]> = (0..=top).map(|s| std::array::from_fn(|x| { let mut o = [0.; N]; if s != f { for t in subs(s) { if t != 0 { for y in 0..4 { let c = d[s ^ t][4 * x + y]; if c != 0. { acc(&mut o, c, &w[t][y]); } } } } } o })).collect();
        let c = (0..=top).map(|s| { let mut o = [0.; N]; if s != f { o = e(s); for t in subs(s) { if t != 0 && t != s { for x in 0..4 { acc(&mut o, 1., &mul(&w[t][x], &up[s ^ t][x])); } } } } o }).collect(); Vt { d: self.d, sg: self.g.sg, up, c, dens: self.dens }
    }
}
/// Field vertex for a given set of legs and polarizations.
pub fn vertex(f: Field, k: &[R2], h: &[M4]) -> Vfun<'static> { match f { Field::Scalar => scalar(h), Field::Weyl => wrap(Prep::new(k, h).weyl(), |i| i == 0, 2), Field::Vec1 => wrap(Prep::new(k, h).vector(), |i| i % 5 == 0, 4) } }
fn wrap<const N: usize>(v: Vt<N>, diag: impl Fn(usize) -> bool + 'static, dim: usize) -> Vfun<'static> {
    Box::new(move |s, a, b| { let bil = Poly::bilinear(a, &v.d[s], b, v.sg[s]); let u = &v.up[s];
        Some(Mp { dim, e: (0..N).map(|i| { let mut p = Poly::linear([2. * u[0][i], 2. * u[1][i], 2. * u[2][i], 0.], (a[0] + b[0]) * u[0][i] + (a[1] + b[1]) * u[1][i] + v.c[s][i]); if diag(i) { p.add(1., &bil); } p }).collect() }) })
}
/// Product of quaternions in the representation of left multiplications, as in gamma2.
pub fn qmul(a: &Q, b: &Q) -> Q { [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] + a[2] * b[0] + a[3] * b[1] - a[1] * b[3], a[0] * b[3] + a[3] * b[0] + a[1] * b[2] - a[2] * b[1]] }
#[cfg(test)]
mod tests { use super::*;
    #[test]
    fn quaternions() { let g = gamma2(0); let col = |m: &M4| -> Q { std::array::from_fn(|c| m[4 * c]) }; for (a, b, x, y) in [(0, 1, 1, 2), (2, 3, 3, 1), (1, 2, 0, 3)] { let (p, q) = (&g[a][b], &g[x][y]); let z = qmul(&col(p), &col(q)); let w = col(&mm(p, q)); for i in 0..4 { assert!((z[i] - w[i]).abs() < 1e-14); } } }
    /// Frame and connection: e e = g, w is antisymmetric.
    #[test]
    fn frames() { let h: Vec<M4> = (0..4).map(|i| std::array::from_fn(|j| { let (a, b) = (j / 4, j % 4); ((a + b + 3 * a * b + 7 * i) as f64).sin() })).collect(); let k = [[1., 0.2, 0., 0.], [-0.4, 0.3, 0., 0.], [0.5, -1.1, 0., 0.], [0.3, 0.7, 0., 0.]];
        let mut g = Geo::new(k, false); for i in 0..4 { g.set(i, &h[i]); } for s in 1..16 { g.fill(s); } let (_, w) = frame(&g, &h, false); let mut big = 0f64; for s in 1..15 { for a in 0..4 { for i in 0..16 { big = big.max(w[s][a][i].abs()); assert!((w[s][a][i] + tp(&w[s][a])[i]).abs() < 1e-11, "{s} {a} {i}"); } } } assert!(big > 0.1); }
}
