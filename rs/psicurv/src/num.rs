//! Series numbers: t^0..t^3 in external momenta and the dual part tau (derivative in regulators, d-tilde). Everything is truncated exactly, there are no finite differences.
use loops::func::Jet;
use std::ops::*;
pub const T: usize = 4;
/// v[0] - value, v[1] - coefficient of tau; inside - orders in t.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct N { pub v: [[f64; T]; 2] }
pub const O: N = N { v: [[0.; T]; 2] };
pub type V = [N; 4];
pub type M = [[N; 4]; 4];
impl N {
    pub fn r(x: f64) -> N { let mut o = O; o.v[0][0] = x; o }
    /// x t^k
    pub fn t(x: f64, k: usize) -> N { let mut o = O; o.v[0][k] = x; o }
    pub fn zero(&self) -> bool { self.v.iter().flatten().all(|x| *x == 0.) }
    pub fn k(self, x: f64) -> N { N { v: self.v.map(|r| r.map(|v| v * x)) } }
    /// Without the part constant in t: nilpotent increment of the argument.
    fn nil(mut self) -> N { self.v[0][0] = 0.; self }
    pub fn inv(self) -> N { let a = 1. / self.v[0][0]; let d = self.k(a) - N::r(1.); let mut o = N::r(1.); for _ in 0..5 { o = N::r(1.) - d * o; } o.k(a) }
    pub fn sqrt(self) -> N { let a = self.v[0][0]; let d = self.k(1. / a).nil(); let mut o = N::r(1.); let mut p = N::r(1.); let mut c = 1.; for k in 1..6 { p = p * d; c *= (1.5 - k as f64) / k as f64; o = o + p.k(c); } o.k(a.sqrt()) }
    #[inline(always)]
    pub fn axpy(&mut self, a: N, b: N) { let [o, t] = &mut self.v; row(o, &a.v[0], &b.v[0]); row(t, &a.v[0], &b.v[1]); row(t, &a.v[1], &b.v[0]); }
}
/// o += a b, series in t.
#[inline(always)]
fn row(o: &mut [f64; T], a: &[f64; T], b: &[f64; T]) { o[0] += a[0] * b[0]; o[1] += a[0] * b[1] + a[1] * b[0]; o[2] += a[0] * b[2] + a[1] * b[1] + a[2] * b[0]; o[3] += a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0]; }
impl Add for N { type Output = N; fn add(self, b: N) -> N { N { v: std::array::from_fn(|i| std::array::from_fn(|j| self.v[i][j] + b.v[i][j])) } } }
impl Sub for N { type Output = N; fn sub(self, b: N) -> N { N { v: std::array::from_fn(|i| std::array::from_fn(|j| self.v[i][j] - b.v[i][j])) } } }
impl Neg for N { type Output = N; fn neg(self) -> N { self.k(-1.) } }
impl Mul for N {
    type Output = N;
    #[inline(always)]
    fn mul(self, b: N) -> N { let mut o = O; o.axpy(self, b); o }
}
/// Series without the tau part: the geometry has none, and multiplication is three times shorter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct R { pub v: [f64; T] }
pub const R0: R = R { v: [0.; T] };
impl R {
    pub fn r(x: f64) -> R { R { v: [x, 0., 0., 0.] } }
    pub fn of(x: N) -> R { debug_assert!(x.v[1] == [0.; T], "tau part in geometry"); R { v: x.v[0] } }
    pub fn n(self) -> N { N { v: [self.v, [0.; T]] } }
    pub fn zero(&self) -> bool { self.v == [0.; T] }
    pub fn k(self, x: f64) -> R { R { v: self.v.map(|v| v * x) } }
    #[inline(always)]
    pub fn axpy(&mut self, a: R, b: R) { row(&mut self.v, &a.v, &b.v); }
}
impl Add for R { type Output = R; fn add(self, b: R) -> R { R { v: std::array::from_fn(|i| self.v[i] + b.v[i]) } } }
impl Neg for R { type Output = R; fn neg(self) -> R { self.k(-1.) } }
impl Mul for R { type Output = R; #[inline(always)] fn mul(self, b: R) -> R { let mut o = R0; o.axpy(self, b); o } }
/// Function by Taylor series: value and its dual part. at(z) - f(z), dd(a, b) - f[a, b]; series are taken around z0, and z - z0 is nilpotent.
#[derive(Clone, Copy)]
pub struct F { pub z0: f64, pub j: [Jet; 2] }
impl F {
    pub fn at(&self, z: N) -> N { self.sum(&[z], 0) }
    pub fn dd(&self, a: N, b: N) -> N { self.sum(&[a, b], 1) }
    /// Divided difference over n + 1 arguments - the sum J_{k+n} h_k, h - complete symmetric polynomials of the increments.
    fn sum(&self, z: &[N], n: usize) -> N {
        debug_assert!(z.iter().all(|z| (z.v[0][0] - self.z0).abs() < 1e-9 * (1. + self.z0)));
        let mut h = [O; 5]; h[0] = N::r(1.); for z in z { let d = z.nil(); for k in 1..5 { h[k] = h[k] + d * h[k - 1]; } }
        let mut o = O; for k in 0..5 { let mut c = O; c.v[0][0] = self.j[0][k + n]; c.v[1][0] = self.j[1][k + n]; o = o + c * h[k]; } o
    }
    /// 1 / f
    pub fn inv(&self) -> F { let mut one = [0.; loops::func::J]; one[0] = 1.; let g = loops::func::div(&one, &self.j[0]); let g2 = loops::func::mul(&g, &g); F { z0: self.z0, j: [g, loops::func::mulk(&loops::func::mul(&g2, &self.j[1]), -1.)] } }
}
pub fn dot(a: &V, b: &V) -> N { let mut o = O; for i in 0..4 { o.axpy(a[i], b[i]); } o }
pub fn lin(x: N, a: &V, y: N, b: &V) -> V { std::array::from_fn(|i| x * a[i] + y * b[i]) }
pub fn add(a: &V, b: &V) -> V { std::array::from_fn(|i| a[i] + b[i]) }
pub fn sc(a: &V, k: f64) -> V { a.map(|x| x.k(k)) }
pub fn mv(m: &M, v: &V) -> V { std::array::from_fn(|i| dot(&m[i], v)) }
pub fn mm(a: &M, b: &M) -> M { std::array::from_fn(|i| std::array::from_fn(|j| { let mut o = O; for l in 0..4 { o.axpy(a[i][l], b[l][j]); } o })) }
pub fn mat(f: impl Fn(usize, usize) -> N) -> M { std::array::from_fn(|i| std::array::from_fn(|j| f(i, j))) }
pub fn madd(a: &M, b: &M, k: f64) -> M { mat(|i, j| a[i][j] + b[i][j].k(k)) }
pub fn tr(a: &M, b: &M) -> N { let mut o = O; for i in 0..4 { for j in 0..4 { o.axpy(a[i][j], b[i][j]); } } o }
/// Vector part of the product a-slash b-slash c-slash; the 3-form vanishes after integration over q: it cannot be built from two external vectors.
pub fn gam(a: &V, b: &V, c: &V) -> V { let (x, y, z) = (dot(b, c), dot(a, c), dot(a, b)); std::array::from_fn(|i| a[i] * x - b[i] * y + c[i] * z) }
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn algebra() {
        let x = N { v: [[2., 0.3, -0.1, 0.5], [0.7, 0.2, 0.1, -0.4]] }; let e = |a: N, b: N| a.v.iter().flatten().zip(b.v.iter().flatten()).fold(0f64, |m, (a, b)| m.max((a - b).abs()));
        assert!(e(x * x.inv(), N::r(1.)) < 1e-14 && e(x.sqrt() * x.sqrt(), x) < 1e-14);
        // f = z^3 + tau z^2 around z0 = 2
        let f = F { z0: 2., j: [[8., 12., 6., 1., 0., 0., 0., 0., 0., 0.], [4., 4., 1., 0., 0., 0., 0., 0., 0., 0.]] }; let tau = N { v: [[0.; T], [1., 0., 0., 0.]] }; let y = N { v: [[2., -0.2, 0.6, 0.1], [0., 0.3, 0., 0.]] };
        assert!(e(f.at(x), x * x * x + tau * x * x) < 1e-13); assert!(e(f.dd(x, y), x * x + x * y + y * y + tau * (x + y)) < 1e-13); assert!(e(f.at(x) * f.inv().at(x), N::r(1.)) < 1e-13);
    }
}
