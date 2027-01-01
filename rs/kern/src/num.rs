//! Gauss nodes, complex matrices, Hermitian eigenvalue problem (Jacobi), orthonormalization with selection, least squares.
use std::ops::{Add, AddAssign, Mul, Neg, Sub};

/// Gauss - Legendre nodes and weights on (a, b) in increasing order.
pub fn gauss(n: usize, a: f64, b: f64) -> Vec<(f64, f64)> {
    (0..n).map(|i| { let mut x = -(std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos(); let mut d = 1.;
        for _ in 0..100 { let (mut p, mut q) = (1., 0.); for j in 0..n { let t = ((2 * j + 1) as f64 * x * p - j as f64 * q) / (j + 1) as f64; q = p; p = t; } d = n as f64 * (x * p - q) / (x * x - 1.); let e = p / d; x -= e; if e.abs() < 1e-15 { break; } }
        (0.5 * (a + b) + 0.5 * (b - a) * x, (b - a) / ((1. - x * x) * d * d)) }).collect()
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct C(pub f64, pub f64);
pub const Z: C = C(0., 0.);
impl Add for C { type Output = C; #[inline(always)] fn add(self, o: C) -> C { C(self.0 + o.0, self.1 + o.1) } }
impl Sub for C { type Output = C; #[inline(always)] fn sub(self, o: C) -> C { C(self.0 - o.0, self.1 - o.1) } }
impl Mul for C { type Output = C; #[inline(always)] fn mul(self, o: C) -> C { C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) } }
impl Mul<f64> for C { type Output = C; #[inline(always)] fn mul(self, o: f64) -> C { C(self.0 * o, self.1 * o) } }
impl Neg for C { type Output = C; #[inline(always)] fn neg(self) -> C { C(-self.0, -self.1) } }
impl AddAssign for C { #[inline(always)] fn add_assign(&mut self, o: C) { self.0 += o.0; self.1 += o.1; } }
impl C { #[inline(always)] pub fn cj(self) -> C { C(self.0, -self.1) } #[inline(always)] pub fn n2(self) -> f64 { self.0 * self.0 + self.1 * self.1 } }

/// Matrix by rows.
#[derive(Clone, Debug)]
pub struct M { pub r: usize, pub c: usize, pub d: Vec<C> }
impl M {
    pub fn zero(r: usize, c: usize) -> M { M { r, c, d: vec![Z; r * c] } }
    pub fn one(n: usize) -> M { let mut m = M::zero(n, n); for i in 0..n { m.d[i * n + i] = C(1., 0.); } m }
    #[inline(always)] pub fn at(&self, i: usize, j: usize) -> C { self.d[i * self.c + j] }
    pub fn row(&self, i: usize) -> &[C] { &self.d[i * self.c..(i + 1) * self.c] }
    pub fn mul(&self, o: &M) -> M { assert_eq!(self.c, o.r); let mut z = M::zero(self.r, o.c); for i in 0..self.r { for k in 0..self.c { let w = self.at(i, k); if w == Z { continue; } for (z, x) in z.d[i * o.c..(i + 1) * o.c].iter_mut().zip(o.row(k)) { *z += w * *x; } } } z }
    pub fn dag(&self) -> M { let mut z = M::zero(self.c, self.r); for i in 0..self.r { for j in 0..self.c { z.d[j * self.r + i] = self.at(i, j).cj(); } } z }
    pub fn lin(&self, a: f64, o: &M, b: f64) -> M { assert!(self.r == o.r && self.c == o.c); M { r: self.r, c: self.c, d: self.d.iter().zip(&o.d).map(|(x, y)| *x * a + *y * b).collect() } }
    pub fn herm(&self) -> M { self.lin(0.5, &self.dag(), 0.5) }
    /// Rows and columns from lists.
    pub fn pick(&self, r: &[usize], c: &[usize]) -> M { M { r: r.len(), c: c.len(), d: r.iter().flat_map(|i| c.iter().map(move |j| self.at(*i, *j))).collect() } }
    pub fn stack(&self, o: &M) -> M { assert_eq!(self.c, o.c); M { r: self.r + o.r, c: self.c, d: self.d.iter().chain(&o.d).copied().collect() } }
}
/// Eigenvalues in increasing order and eigenvectors (columns) of a Hermitian matrix.
pub fn eigh(a: &M) -> (Vec<f64>, M) {
    let n = a.r; let mut a = a.herm(); let mut v = M::one(n);
    for _ in 0..60 {
        let (mut off, mut all) = (0., 0.); for i in 0..n { for j in 0..n { let x = a.at(i, j).n2(); all += x; if i != j { off += x; } } } if off <= 1e-32 * all { break; }
        for p in 0..n { for q in p + 1..n {
            let x = a.at(p, q); let g = x.n2().sqrt(); if g <= 1e-300 { continue; } let u = x * (1. / g);                       // phase: a_pq = g u
            let th = (a.at(q, q).0 - a.at(p, p).0) / (2. * g); let t = if th == 0. { 1. } else { th.signum() / (th.abs() + (th * th + 1.).sqrt()) }; let c = 1. / (t * t + 1.).sqrt(); let s = t * c;
            // new columns: p' = c p - s conj(u) q, q' = s u p + c q
            for m in [&mut a, &mut v] { for k in 0..n { let (y, z) = (m.d[k * n + p], m.d[k * n + q]); m.d[k * n + p] = y * c - z * u.cj() * s; m.d[k * n + q] = y * u * s + z * c; } }
            for k in 0..n { let (y, z) = (a.d[p * n + k], a.d[q * n + k]); a.d[p * n + k] = y * c - z * u * s; a.d[q * n + k] = y * u.cj() * s + z * c; }
        } }
    }
    let mut id: Vec<usize> = (0..n).collect(); id.sort_by(|i, j| a.at(*i, *i).0.total_cmp(&a.at(*j, *j).0)); let all: Vec<usize> = (0..n).collect(); (id.iter().map(|i| a.at(*i, *i).0).collect(), v.pick(&all, &id))
}
type Vc = Vec<C>;
fn nrm(x: &Vc) -> f64 { x.iter().map(|c| c.n2()).sum::<f64>().sqrt() }
fn off(x: &mut Vc, b: &Vc) { let d = b.iter().zip(x.iter()).fold(Z, |s, (b, x)| s + b.cj() * *x); for (x, b) in x.iter_mut().zip(b) { *x = *x - *b * d; } }
/// Gram - Schmidt with choice of the largest remainder: adds to q vectors from rest while the remainder is larger than tol.
fn grow(q: &mut Vec<Vc>, mut rest: Vec<Vc>, tol: f64) {
    for b in q.iter() { for y in &mut rest { off(y, b); off(y, b); } }
    while let Some(i) = (0..rest.len()).max_by(|i, j| nrm(&rest[*i]).total_cmp(&nrm(&rest[*j]))) {
        if nrm(&rest[i]) <= tol { break; } let mut x = rest.swap_remove(i); for _ in 0..2 { let s = 1. / nrm(&x); for x in &mut x { *x = *x * s; } for b in q.iter() { off(&mut x, b); } } let s = 1. / nrm(&x); for x in &mut x { *x = *x * s; }
        for y in &mut rest { off(y, &x); off(y, &x); } q.push(x);
    }
}
/// Orthonormal basis of the matrix kernel (columns): complement to the space of its conjugate rows; tol - threshold of the row remainder.
pub fn null(a: &M, tol: f64) -> M {
    let n = a.c; let mut q = vec![]; grow(&mut q, (0..a.r).map(|i| a.row(i).iter().map(|x| x.cj()).collect()).collect(), tol); let r = q.len();
    grow(&mut q, (0..n).map(|i| (0..n).map(|j| C(if i == j { 1. } else { 0. }, 0.)).collect()).collect(), 1e-8); assert_eq!(q.len(), n);
    let mut m = M::zero(n, n - r); for (j, v) in q[r..].iter().enumerate() { for i in 0..n { m.d[i * (n - r) + j] = v[i]; } } m
}
/// Least squares min |A x - y| by Householder reflections; A - m x n by rows, columns y - rhs of them. Returns n x rhs.
pub fn lsq(a: &[f64], y: &[f64], n: usize, rhs: usize) -> Vec<f64> {
    let m = a.len() / n; let w = n + rhs; let mut t: Vec<f64> = (0..m).flat_map(|i| a[i * n..(i + 1) * n].iter().chain(&y[i * rhs..(i + 1) * rhs]).copied().collect::<Vec<_>>()).collect();
    for k in 0..n { let s = (k..m).map(|i| t[i * w + k].powi(2)).sum::<f64>().sqrt(); let d = if t[k * w + k] > 0. { -s } else { s }; let mut v: Vec<f64> = (k..m).map(|i| t[i * w + k]).collect(); v[0] -= d; let h = v.iter().map(|x| x * x).sum::<f64>(); if h == 0. { continue; }
        for j in k..w { let c = 2. * v.iter().enumerate().map(|(i, v)| v * t[(k + i) * w + j]).sum::<f64>() / h; for (i, v) in v.iter().enumerate() { t[(k + i) * w + j] -= c * v; } } }
    let mut x = vec![0.; n * rhs]; for r in 0..rhs { for k in (0..n).rev() { let s: f64 = (k + 1..n).map(|j| t[k * w + j] * x[j * rhs + r]).sum(); x[k * rhs + r] = (t[k * w + n + r] - s) / t[k * w + k]; } } x
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn algebra() {
        for n in [1, 2, 18, 40, 300] { let g = gauss(n, 0., 2.); assert!(g.windows(2).all(|w| w[0].0 < w[1].0)); let k = (2 * n - 1).min(9) as i32; let s: f64 = g.iter().map(|(x, w)| w * x.powi(k)).sum(); assert!((s / (2f64.powi(k + 1) / (k + 1) as f64) - 1.).abs() < 1e-13, "{n}"); }
        let n = 7; let a = M { r: 4, c: n, d: (0..4 * n).map(|i| C((i as f64 * 1.7).sin(), (i as f64 * 0.9 + 1.).cos())).collect() }; let mut b = a.clone(); for j in 0..n { b.d[3 * n + j] = b.d[j] * 2. - b.d[n + j]; }
        let k = null(&b, 1e-9); assert_eq!(k.c, n - 3); assert!(b.mul(&k).d.iter().all(|x| x.n2() < 1e-28)); assert!(k.dag().mul(&k).lin(1., &M::one(n - 3), -1.).d.iter().all(|x| x.n2() < 1e-28));
        let h = a.dag().mul(&a); let (l, v) = eigh(&h); let hv = h.mul(&v); for i in 0..n { for j in 0..n { assert!((hv.at(i, j) - v.at(i, j) * l[j]).n2() < 1e-24); } } assert!(l.windows(2).all(|w| w[0] <= w[1])); assert!(l[..3].iter().all(|x| x.abs() < 1e-13));
    }
}
