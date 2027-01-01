//! num.rs series for four z at once: T orders in t, S - without the tau part, D - with it. The geometry does not depend on z and is stored as ordinary numbers.
use loops::four::F4;
#[derive(Clone, Copy)] pub struct S<const T: usize>(pub [F4; T]);
#[derive(Clone, Copy)] pub struct D<const T: usize>(pub [S<T>; 2]);
/// Geometry number: series in t.
pub type E = [f64; 4];
/// Series of a function around a point: itself and its tau part. Nothing above the third derivative is needed: the argument increment starts with t.
pub type J = [[F4; 4]; 2];
const O: F4 = F4::ZERO;
impl<const T: usize> S<T> {
    pub const ZERO: S<T> = S([O; T]);
    #[inline(always)] pub fn num(x: F4) -> S<T> { let mut o = S::ZERO; o.0[0] = x; o }
    #[inline(always)] pub fn of(e: &E) -> S<T> { S(std::array::from_fn(|i| F4::all(e[i]))) }
    /// x + y t
    #[inline(always)] pub fn line(x: F4, y: f64) -> S<T> { let mut o = S::num(x); o.0[1] = F4::all(y); o }
    #[inline(always)] pub fn add(self, b: S<T>) -> S<T> { S(std::array::from_fn(|i| self.0[i] + b.0[i])) }
    #[inline(always)] pub fn sub(self, b: S<T>) -> S<T> { S(std::array::from_fn(|i| self.0[i] - b.0[i])) }
    #[inline(always)] pub fn by(self, x: F4) -> S<T> { S(self.0.map(|v| v * x)) }
    /// self + a x
    #[inline(always)] pub fn plus(self, a: S<T>, x: F4) -> S<T> { S(std::array::from_fn(|i| a.0[i].madd(x, self.0[i]))) }
    #[inline(always)] pub fn axpy(&mut self, a: &S<T>, b: &S<T>) { for i in 0..T { for j in 0..=i { self.0[i] = a.0[j].madd(b.0[i - j], self.0[i]); } } }
    #[inline(always)] pub fn mul(&self, b: &S<T>) -> S<T> { let mut o = S::ZERO; o.axpy(self, b); o }
    /// k t self
    #[inline(always)] pub fn up(&self, k: f64) -> S<T> { let mut o = S::ZERO; for i in 1..T { o.0[i] = self.0[i - 1] * k; } o }
    /// Without the part constant in t.
    #[inline(always)] fn nil(mut self) -> S<T> { self.0[0] = O; self }
}
impl<const T: usize> D<T> {
    pub const ZERO: D<T> = D([S::ZERO; 2]);
    #[inline(always)] pub fn num(x: [F4; 2]) -> D<T> { D(x.map(S::num)) }
    #[inline(always)] pub fn add(self, b: D<T>) -> D<T> { D([self.0[0].add(b.0[0]), self.0[1].add(b.0[1])]) }
    #[inline(always)] pub fn by(self, x: F4) -> D<T> { D(self.0.map(|v| v.by(x))) }
    #[inline(always)] pub fn plus(self, a: D<T>, x: F4) -> D<T> { D([self.0[0].plus(a.0[0], x), self.0[1].plus(a.0[1], x)]) }
    #[inline(always)] pub fn axpy(&mut self, a: &D<T>, b: &S<T>) { self.0[0].axpy(&a.0[0], b); self.0[1].axpy(&a.0[1], b); }
    #[inline(always)] pub fn axpd(&mut self, a: &D<T>, b: &D<T>) { self.0[0].axpy(&a.0[0], &b.0[0]); self.0[1].axpy(&a.0[0], &b.0[1]); self.0[1].axpy(&a.0[1], &b.0[0]); }
    #[inline(always)] pub fn mul(&self, b: &S<T>) -> D<T> { let mut o = D::ZERO; o.axpy(self, b); o }
    #[inline(always)] pub fn times(&self, b: &D<T>) -> D<T> { let mut o = D::ZERO; o.axpd(self, b); o }
}
#[inline(always)] pub fn dot<const T: usize>(a: &[S<T>; 4], b: &[S<T>; 4]) -> S<T> { let mut o = S::ZERO; for i in 0..4 { o.axpy(&a[i], &b[i]); } o }
/// Function at argument z, whose series are taken around its constant part.
#[inline(always)] pub fn at<const T: usize>(j: &J, z: &S<T>) -> D<T> { sum(j, 0, &powers(&z.nil())) }
/// Divided difference f[a, b], the constant parts of a and b are equal.
#[inline(always)] pub fn dd<const T: usize>(j: &J, a: &S<T>, b: &S<T>) -> D<T> { assert!(T < 4); let mut h = powers(&a.nil()); let b = b.nil(); for k in 1..T { let p = h[k - 1]; h[k].axpy(&b, &p); } sum(j, 1, &h) }
#[inline(always)] fn powers<const T: usize>(d: &S<T>) -> [S<T>; T] { let mut h = [S::num(F4::all(1.)); T]; for k in 1..T { h[k] = h[k - 1].mul(d); } h }
#[inline(always)] fn sum<const T: usize>(j: &J, n: usize, h: &[S<T>; T]) -> D<T> { D([0, 1].map(|s| { let mut o = S::ZERO; for k in 0..T { o = o.plus(h[k], j[s][k + n]); } o })) }
type P = [F4; 4];
#[inline(always)] fn pmul(a: &P, b: &P) -> P { S(*a).mul(&S(*b)).0 }
/// r = a e^{-y^2} and dr = 2 r (1 + 2 y^2) as series around y.
#[inline(always)] fn cutoff(a: f64, y: F4) -> [P; 2] { let mut r = [O; 4]; r[0] = F4::set(y.get().map(|y| a * (-y * y).exp())); for k in 0..3 { let low = if k > 0 { r[k - 1] } else { O }; r[k + 1] = y.madd(r[k], low) * (-2. / (k as f64 + 1.)); } let yy = [y * y * 4. + 2., y * 8., F4::all(4.), O]; [r, pmul(&r, &yy)] }
/// Series in x of the function z G(z x) around x0: factors z^{i + 1} for the series of G in y = z x.
#[inline(always)] fn stretch(j: J, z: F4) -> J { let mut p = z; let mut o = j; for i in 0..4 { o[0][i] = j[0][i] * p; o[1][i] = j[1][i] * p; p = p * z; } o }
/// phi::prop: G = 1 / (y + r), rate -G^2 r (2 (1 + 2 y^2) - eta).
#[inline(always)] pub fn scalar(a: f64, eta: f64, z: F4, x0: F4) -> J { let y = z * x0; let [r, dr] = cutoff(a, y); let mut p = r; p[0] += y; p[1] += F4::all(1.); let mut g = [p[0].inv(); 4]; for k in 1..4 { let mut s = O; for j in 1..=k { s = p[j].madd(g[k - j], s); } g[k] = -(s * g[0]); } let v: P = std::array::from_fn(|i| r[i] * eta - dr[i]); stretch([g, pmul(&pmul(&g, &g), &v)], z) }
/// Point::psi: G = (y (y + r))^{-1/2}, rate -G^2 y [dr G / 2 - eta ((y + r) G - 1)].
#[inline(always)] pub fn spinor(a: f64, eta: f64, z: F4, x0: F4) -> J {
    let y = z * x0; let [r, dr] = cutoff(a, y); let mut p = r; p[0] += y; p[1] += F4::all(1.); let u: P = [y, F4::all(1.), O, O]; let s = pmul(&p, &u); let own = s[0].inv(); let mut g = [own.root(); 4];
    for k in 1..4 { let mut t = O; for j in 1..=k { t = (s[j] * g[k - j]).madd(F4::all(0.5 * j as f64 - k as f64), t); } g[k] = t * own * (1. / k as f64); }
    let mut v = pmul(&dr, &g).map(|v| v * 0.5); let f = pmul(&p, &g); for i in 0..4 { v[i] -= f[i] * eta; } v[0] += F4::all(eta); let v = pmul(&pmul(&pmul(&g, &g), &u), &v); stretch([g, v.map(|v| -v)], z)
}
#[cfg(test)]
mod tests {
    use super::*;
    /// The propagators are the same series as in Point::psi and phi::prop, including at small and large y.
    #[test]
    fn propagators() { let z = [0.0004, 0.3, 1.7, 9.]; for x in [0.01, 0.8, 2.3] { let eta = -0.37; let p = { let mut p = crate::checks::toy(); p.eta = eta; p }; let (s, f) = (spinor(p.a, eta, F4::set(z), F4::all(x)), scalar(p.a, eta, F4::set(z), F4::all(x))); for (l, z) in z.iter().enumerate() { let a = p.psi(*z, x); let b = crate::phi::prop(p.a, eta, z * x); for t in 0..2 { for i in 0..4 { let b = b.j[t][i] * z.powi(i as i32 + 1); let near = |u: f64, v: f64| (u - v).abs() < 1e-11 * (v.abs() + a.j[0][0].abs()); assert!(near(s[t][i].get()[l], a.j[t][i]) && near(f[t][i].get()[l], b), "z {z} x {x} {t} {i}: {} {}, {} {b}", s[t][i].get()[l], a.j[t][i], f[t][i].get()[l]); } } } } }
    /// Series of a function of series - as in num::F.
    #[test]
    fn functions() { let j: J = [[1., 0.5, -0.3, 0.7], [0.2, -1., 0.4, 0.1]].map(|r| r.map(F4::all)); let f = crate::num::F { z0: 2., j: [0, 1].map(|s| std::array::from_fn(|i| if i < 4 { j[s][i].get()[0] } else { 0. })) }; let (a, b) = ([2., 0.3, -0.2, 0.], [2., -0.6, 0.5, 0.]); let n = |e: &E| crate::num::N { v: [*e, [0.; 4]] }; let (u, v) = (at::<3>(&j, &S::of(&a)), dd::<3>(&j, &S::of(&a), &S::of(&b))); let (p, q) = (f.at(n(&a)), f.dd(n(&a), n(&b))); for s in 0..2 { for t in 0..3 { assert!((u.0[s].0[t].get()[1] - p.v[s][t]).abs() < 1e-14 && (v.0[s].0[t].get()[2] - q.v[s][t]).abs() < 1e-14); } } }
}
