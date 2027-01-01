//! Polynomials in the loop momentum: q = (q0, q1, q2, 0) in 4D plus s = square of the extra components of dimensional regularization.
//! The plane of external momenta is (0, 1); q3 = 0 can be set in advance, because the sum over polarizations depends only on q2^2 + q3^2.
use std::sync::OnceLock;
pub const DEG: usize = 8;
pub struct Tab { pub mon: Vec<[u8; 4]>, idx: Vec<u16>, /** number of a product of monomials of degrees at most 4: rows of 1 << 8 */ pub prod: Vec<u16>, /** how many monomials of degree at most d */ pub upto: [usize; DEG + 1] }
fn at(m: [u8; 4]) -> usize { ((m[0] as usize * 9 + m[1] as usize) * 9 + m[2] as usize) * 5 + m[3] as usize }
pub fn tab() -> &'static Tab {
    static T: OnceLock<Tab> = OnceLock::new();
    T.get_or_init(|| {
        let (mut mon, mut idx, mut upto) = (vec![], vec![u16::MAX; 9 * 9 * 9 * 5], [0; DEG + 1]);
        for d in 0..=DEG as u8 { for m in 0..=d / 2 { for i in 0..=d - 2 * m { for j in 0..=d - 2 * m - i { let e = [i, j, d - 2 * m - i - j, m]; idx[at(e)] = mon.len() as u16; mon.push(e); } } } upto[d as usize] = mon.len(); }
        let n4 = upto[4]; assert!(n4 <= 256); let mut prod = vec![0; n4 << 8]; for i in 0..n4 { for j in 0..n4 { let (m, n): ([u8; 4], [u8; 4]) = (mon[i], mon[j]); prod[i << 8 | j] = idx[at(std::array::from_fn(|k| m[k] + n[k]))]; } }
        Tab { mon, idx, prod, upto }
    })
}
pub fn index(m: [u8; 4]) -> usize { tab().idx[at(m)] as usize }
#[derive(Clone, Debug)]
pub struct Poly { pub d: usize, pub c: Vec<f64> }
impl Poly {
    pub fn zero(d: usize) -> Poly { Poly { d, c: vec![0.; tab().upto[d]] } }
    pub fn cst(x: f64) -> Poly { Poly { d: 0, c: vec![x] } }
    pub fn put(&mut self, m: [u8; 4], x: f64) { self.c[tab().idx[at(m)] as usize] += x; }
    pub fn add(&mut self, k: f64, b: &Poly) { if b.d > self.d { self.d = b.d; self.c.resize(b.c.len(), 0.); } for (x, y) in self.c.iter_mut().zip(&b.c) { *x += k * y; } }
    /// o += k self b; degrees of the factors at most 4.
    pub fn mul_to(&self, b: &Poly, k: f64, o: &mut Poly) {
        let t = tab(); let d = self.d + b.d; assert!(self.d <= 4 && b.d <= 4); if o.d < d { o.d = d; o.c.resize(t.upto[d], 0.); }
        for (i, &x) in self.c.iter().enumerate() { if x != 0. { let x = k * x; for (j, y) in t.prod[i << 8..(i + 1) << 8].iter().zip(&b.c) { o.c[*j as usize] += x * y; } } }
    }
    /// (q + a) M (q + b) + s e, M - a 4 x 4 matrix, a and b - in the plane.
    pub fn bilinear(a: [f64; 2], m: &[f64; 16], b: [f64; 2], e: f64) -> Poly {
        let mut o = Poly::zero(2); let u = |i: usize| { let mut x = [0u8; 4]; x[i] = 1; x };
        for i in 0..3 { for j in 0..3 { let x = m[4 * i + j]; if x == 0. { continue; } let (p, q) = (u(i), u(j)); o.put(std::array::from_fn(|k| p[k] + q[k]), x); if j < 2 { o.put(p, x * b[j]); } if i < 2 { o.put(q, x * a[i]); } if i < 2 && j < 2 { o.put([0; 4], x * a[i] * b[j]); } } }
        o.put([0, 0, 0, 1], e); o
    }
    /// v.q + c
    pub fn linear(v: [f64; 4], c: f64) -> Poly { let mut o = Poly::zero(1); for i in 0..3 { let mut x = [0u8; 4]; x[i] = 1; o.put(x, v[i]); } o.put([0; 4], c); o }
}
/// Averaging with the Gaussian weight exp(-s k^2), q = k - R: the coefficient at s^{-M} is a polynomial in R = (R0, R1). reg - the ordinary part, eva - the factor at -ε (extra components).
#[derive(Clone)]
pub struct Wick { pub reg: [Rp; 9], pub eva: [Rp; 9] }
/// Polynomial in (R0, R1): c[i][j].
#[derive(Clone, Copy)]
pub struct Rp { pub d: usize, pub c: [[f64; 9]; 9] }
impl Rp {
    const Z: Rp = Rp { d: 0, c: [[0.; 9]; 9] };
    #[inline] pub fn at(&self, x: f64, y: f64) -> f64 { let mut s = 0.; for i in (0..=self.d).rev() { let mut t = 0.; for j in (0..=self.d - i).rev() { t = t * y + self.c[i][j]; } s = s * x + t; } s }
    pub fn is_zero(&self) -> bool { self.c.iter().flatten().all(|x| *x == 0.) }
}
/// Moments instead of values: number of the coefficient at R0^i R1^j s^{-M}, i + j <= deg - 2 M.
pub fn flat(w: &Wick, deg: usize) -> (Vec<f64>, Vec<f64>) { let mut o = (vec![], vec![]); for m in 0..=deg / 2 { let k = deg - 2 * m; for i in 0..=k { for j in 0..=k - i { o.0.push(w.reg[m].c[i][j]); o.1.push(w.eva[m].c[i][j]); } } } o }
pub fn wick(p: &Poly) -> Wick {
    let mut w = Wick { reg: [Rp::Z; 9], eva: [Rp::Z; 9] };
    let bin = |n: usize, k: usize| (0..k).fold(1., |a, i| a * (n - i) as f64 / (i + 1) as f64);
    let g = |i: usize, u: usize| bin(i, 2 * u) * (0..u).map(|k| (2 * k + 1) as f64 * 0.5).product::<f64>() * if i % 2 == 1 { -1. } else { 1. };
    let fact = |k: usize| (1..=k).map(|x| x as f64).product::<f64>();
    for (c, m) in p.c.iter().zip(&tab().mon) { if *c == 0. || m[2] % 2 == 1 { continue; } let (i, j, k, s) = (m[0] as usize, m[1] as usize, m[2] as usize / 2, m[3] as usize);
        for u in 0..=i / 2 { for v in 0..=j / 2 { let mm = u + v + k + s; let x = c * g(i, u) * g(j, v) * fact(k);
            let r = if s == 0 { &mut w.reg[mm] } else { &mut w.eva[mm] }; let x = if s == 0 { x } else { x * fact(s - 1) };
            r.c[i - 2 * u][j - 2 * v] += x; r.d = r.d.max(i + j - 2 * u - 2 * v); } } }
    w
}
