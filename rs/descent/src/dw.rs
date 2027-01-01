//! Double precision (sum of two f64) for the nodal set on the spheres: the S(0) fit amplifies the trace error 2e10 times, and the set weights reach 5e4 and cancel each other.
use crate::tables::{Edge, C};
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
pub struct Dw(pub f64, pub f64);
pub const fn r(x: f64) -> Dw { Dw(x, 0.) }
fn norm(a: f64, b: f64) -> Dw { let s = a + b; Dw(s, b - (s - a)) }
impl Add for Dw { type Output = Dw; #[inline(always)] fn add(self, o: Dw) -> Dw { let two = |a: f64, b: f64| { let s = a + b; let t = s - a; (s, (a - (s - t)) + (b - t)) }; let ((s, e), (t, g)) = (two(self.0, o.0), two(self.1, o.1)); let q = norm(s, e + t); norm(q.0, q.1 + g) } }
impl Neg for Dw { type Output = Dw; #[inline(always)] fn neg(self) -> Dw { Dw(-self.0, -self.1) } }
impl Sub for Dw { type Output = Dw; #[inline(always)] fn sub(self, o: Dw) -> Dw { self + -o } }
impl Mul for Dw { type Output = Dw; #[inline(always)] fn mul(self, o: Dw) -> Dw { let p = self.0 * o.0; norm(p, self.0.mul_add(o.0, -p) + (self.0 * o.1 + self.1 * o.0)) } }
impl Div for Dw { type Output = Dw; fn div(self, o: Dw) -> Dw { let a = self.0 / o.0; let q = self - o * r(a); let b = q.0 / o.0; let q = q - o * r(b); norm(a, b) + r(q.0 / o.0) } }
impl Dw { pub fn sqrt(self) -> Dw { let x = r(self.0.sqrt()); (x + self / x) * r(0.5) } }

/// Complex number.
type Z = (Dw, Dw);
fn mul(a: Z, b: Z) -> Z { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn inv(a: Z) -> Z { let n = a.0 * a.0 + a.1 * a.1; (a.0 / n, -(a.1 / n)) }
/// Root with positive real part: approximation in f64 and two Heron steps.
fn sqrt(y: Z) -> Z {
    if y.1 .0 == 0. && y.0 .0 > 0. { return (y.0.sqrt(), r(0.)); }
    let re = (0.5 * (y.0 .0.hypot(y.1 .0) + y.0 .0)).sqrt(); let mut s = (r(re), r(0.5 * y.1 .0 / re));
    for _ in 0..2 { let q = mul(y, inv(s)); s = ((s.0 + q.0) * r(0.5), (s.1 + q.1) * r(0.5)); } s
}
const LN2: Dw = Dw(std::f64::consts::LN_2, 2.319_046_813_846_299_6e-17);
/// e^x: the power of two separately, series for x / 1024 and ten squarings.
fn exp(x: Z) -> Z {
    let k = (x.0 .0 / LN2.0).round(); let q = r(1. / 1024.); let y = ((x.0 - LN2 * r(k)) * q, x.1 * q); let mut s = (r(1.), r(0.));
    for i in (1..=11).rev() { let v = mul(s, y); let d = r(1.) / r(i as f64); s = (r(1.) + v.0 * d, v.1 * d); }
    for _ in 0..10 { s = mul(s, s); } let e = r(2f64.powi(k as i32)); (s.0 * e, s.1 * e)
}
/// ln w, w not on the negative axis: approximation in f64 and one Newton step, ln w = a + (w e^(-a) - 1).
fn ln(w: Z) -> Z { let a = (r(w.0 .0.hypot(w.1 .0).ln()), r(w.1 .0.atan2(w.0 .0))); let e = mul(w, exp((-a.0, -a.1))); (a.0 + (e.0 - r(1.)), a.1 + e.1) }
/// Nodal set tables::Nodal: centers, inverse widths and weights.
pub struct Basis { t: Vec<Dw>, w: Vec<Vec<Dw>>, l: f64, low: f64, ih: Vec<Dw>, line: bool, pole: Vec<Dw> }
/// Largest number of set functions.
pub const MOST: usize = if crate::engine::NB < 40 { 40 } else { crate::engine::NB };
/// x = ln((1 + z/low) / (1 + z/l)) and dx/dz.
fn axis(z: Z, l: f64, low: f64) -> (Z, Z) {
    let one = |a: f64| (r(1.) + z.0 / r(a), z.1 / r(a)); let (a, b) = (one(low), inv(one(l))); let d = mul(inv(a), b); let c = r(1.) / r(low) - r(1.) / r(l); (ln(mul(a, b)), (d.0 * c, d.1 * c))
}
impl Basis {
    pub fn new(zn: &[f64], l: f64, h: f64) -> Basis { Basis::with(zn, (l, h, 0.), Edge::Last, &[]) }
    /// Edge::Line: instead of the function of the last node - linear t/h. Edge::Fall(p): additional support points beyond the edge (tables::beyond), the value there is the value at the last node multiplied by (z_N/z)^p. All functions fall off, including the zeroth one: phi_0 = 1 + u, phi_i = 1 + u + l_i, where u = (z_N/z)^p - 1 at the additional points and 0 at the nodes (row 0 of the weights is u).
    /// pole: instead of the roots of the first nodes there are 1/(1 + z/a), see tables::poles.
    /// low > 0: variable with a logarithm at zero and an own width for each node, see tables::axis and tables::widths.
    pub fn with(zn: &[f64], (l, h, low): (f64, f64, f64), edge: Edge, pole: &[f64]) -> Basis {
        let nf = zn.len(); let mut zn = zn.to_vec(); if let Edge::Fall(_) = edge { zn.extend(crate::tables::beyond(zn[nf - 1])); } let n = zn.len(); let t: Vec<Dw> = zn.iter().map(|z| if low > 0. { axis((r(*z), r(0.)), l, low).0 .0 } else { r(*z) / (r(*z) + r(l)) }).collect(); let ih: Vec<Dw> = crate::tables::widths(&t.iter().map(|t| t.0).collect::<Vec<_>>(), h, low).iter().map(|h| r(1.) / r(*h)).collect();
        let line = edge == Edge::Line; let pole: Vec<Dw> = pole.iter().map(|a| r(1.) / r(*a)).collect(); assert!(pole.len() + 2 < nf); let g = |j: usize, k: usize| if j == 0 { r(1.) } else if j <= pole.len() { r(1.) / (r(1.) + r(zn[k]) * pole[j - 1]) } else { let x = t[k]; if line && j == n - 1 { x * ih[j] } else { let u = (x - t[j]) * ih[j]; (r(1.) + u * u).sqrt() } };
        // Gauss with row selection for all right-hand sides at once
        let mut a: Vec<Vec<Dw>> = (0..n).map(|k| (0..n).map(|j| g(j, k)).chain((0..n).map(|i| r((i == k) as u8 as f64))).collect()).collect();
        for k in 0..n {
            let p = (k..n).max_by(|&x, &y| a[x][k].0.abs().total_cmp(&a[y][k].0.abs())).unwrap(); a.swap(p, k); let v = a[k].clone();
            for (i, row) in a.iter_mut().enumerate() { if i != k { let q = row[k] / v[k]; for (x, v) in row.iter_mut().zip(&v).skip(k) { *x = *x - q * *v; } } }
        }
        let mut w: Vec<Vec<Dw>> = (0..n).map(|i| (0..n).map(|j| a[j][n + i] / a[j][j]).collect()).collect(); let far = w.split_off(nf); w[0] = vec![r(0.); n];   // without an edge phi_0 = 1
        if let Edge::Fall(p) = edge { for (i, e) in far.into_iter().enumerate() { let q = r((zn[nf - 1] / zn[nf + i]).powf(p)); for (j, b) in e.into_iter().enumerate() { w[nf - 1][j] = w[nf - 1][j] + q * b; let u = (q - r(1.)) * b; for row in w.iter_mut() { row[j] = row[j] + u; } } } } Basis { t, w, l, low, ih, line, pole }
    }
    /// Weights of the support points, rounded to f64.
    pub fn weights(&self) -> Vec<Vec<f64>> { self.w.iter().map(|r| r.iter().map(|x| x.0).collect()).collect() }
    /// phi_i(z) and phi_i'(z).
    pub fn at(&self, z: C, f: &mut [C], d: &mut [C]) { if z.1 == 0. { self.real(z.0, f, d) } else { self.complex(z, f, d) } }
    fn real(&self, z: f64, f: &mut [C], d: &mut [C]) {
        let n = self.t.len(); let l = r(self.l); let (t, dt) = if self.low > 0. { let (t, d) = axis((r(z), r(0.)), self.l, self.low); (t.0, d.0) } else { let q = r(1.) / (r(z) + l); (r(z) * q, q * q * l) }; let mut g = [[r(0.); 2]; MOST]; g[0][0] = r(1.);
        for j in 1..n { let ih = self.ih[j]; let u = (t - self.t[j]) * ih; let s = (r(1.) + u * u).sqrt(); g[j] = [s, u / s * (dt * ih)]; } for (g, a) in g[1..].iter_mut().zip(&self.pole) { let q = r(1.) / (r(1.) + r(z) * *a); *g = [q, -(q * q * *a)]; } if self.line { let ih = self.ih[n - 1]; g[n - 1] = [t * ih, dt * ih]; }
        for i in 0..self.w.len() { let mut o = [r(1.), r(0.)]; { for (w, g) in self.w[i].iter().zip(&g[..n]) { for (o, g) in o.iter_mut().zip(g) { *o = *o + *w * *g; } } } f[i] = C(o[0].0, 0.); d[i] = C(o[1].0, 0.); }
    }
    fn complex(&self, z: C, f: &mut [C], d: &mut [C]) {
        let n = self.t.len(); let l = r(self.l); let z = (r(z.0), r(z.1)); let (t, dt) = if self.low > 0. { axis(z, self.l, self.low) } else { let q = inv((z.0 + l, z.1)); let q2 = mul(q, q); (mul(z, q), (q2.0 * l, q2.1 * l)) };
        let mut g = [[r(0.); 4]; MOST]; g[0][0] = r(1.);
        for j in 1..n { let ih = self.ih[j]; let u = ((t.0 - self.t[j]) * ih, t.1 * ih); let mut y = mul(u, u); y.0 = y.0 + r(1.); let s = sqrt(y); let v = mul(mul(u, inv(s)), (dt.0 * ih, dt.1 * ih)); g[j] = [s.0, s.1, v.0, v.1]; } for (g, a) in g[1..].iter_mut().zip(&self.pole) { let q = inv((r(1.) + z.0 * *a, z.1 * *a)); let v = mul(q, q); *g = [q.0, q.1, -(v.0 * *a), -(v.1 * *a)]; } if self.line { let ih = self.ih[n - 1]; g[n - 1] = [t.0 * ih, t.1 * ih, dt.0 * ih, dt.1 * ih]; }
        for i in 0..self.w.len() { let mut o = [r(1.), r(0.), r(0.), r(0.)]; { for (w, g) in self.w[i].iter().zip(&g[..n]) { for (o, g) in o.iter_mut().zip(g) { *o = *o + *w * *g; } } } f[i] = C(o[0].0, o[1].0); d[i] = C(o[2].0, o[3].0); }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// Exact identities: (sqrt 2)^2 = 2, (1/3)*3 = 1, (1 + 2^-80) - 1 = 2^-80.
    #[test]
    fn arithmetic() {
        let s = r(2.).sqrt(); assert!((s * s - r(2.)).0.abs() < 1e-30); assert!((r(1.) / r(3.) * r(3.) - r(1.)).0.abs() < 1e-31); let e = 2f64.powi(-80); assert_eq!((r(1.) + r(e) - r(1.)).0, e);
        for y in [(3., 4.), (-3., 4.), (-1., 1e-3)] { let y = (r(y.0), r(y.1)); let s = sqrt(y); let q = mul(s, s); assert!(s.0 .0 > 0. && (q.0 - y.0).0.abs() + (q.1 - y.1).0.abs() < 1e-28, "{y:?}"); }
    }
    /// At the nodes phi_i is one plus the Kronecker symbol; a function from the set itself is reproduced at any z, including complex.
    #[test]
    fn reproduces_own_functions() {
        let p = [0.2f64, 0.4, 0.65, 0.8, 1., 1.25, 1.6, 1.8, 2., 2.5, 2.8, 3., 3.2, 3.4, 3.6, 3.9, 4.2, 4.7, 5.1, 5.5, 6.2, 6.8, 7.5, 10., 12.5, 16.]; let zn: Vec<f64> = std::iter::once(0.).chain(p.iter().map(|p| p * p)).collect(); let n = zn.len();
        let (l, h) = (8., 0.1); let b = Basis::new(&zn, l, h); let old = crate::tables::Nodal::with(&zn, (l, h), Edge::Last); let (mut f, mut d) = (vec![C(0., 0.); n], vec![C(0., 0.); n]);
        for (k, z) in zn.iter().enumerate() { b.at(C(*z, 0.), &mut f, &mut d); for i in 1..n { assert!((f[i].0 - 1. - (i == k) as u8 as f64).abs() < 1e-15, "{i} {k}"); } }
        let g = |j: usize, z: C| -> C { let q = C(z.0 + l, z.1).inv(); let t = z * q; let u = C(t.0 - zn[j] / (zn[j] + l), t.1).k(1. / h); let y = C(1., 0.) + u * u; let re = (0.5 * (y.0.hypot(y.1) + y.0)).sqrt(); C(re, 0.5 * y.1 / re) };
        for z in [C(0.03, 0.), C(0.3, 0.), C(3.1, 0.), C(17., 0.), C(150., 0.), C(0.2, 0.35), C(1.1, -0.4)] {
            b.at(z, &mut f, &mut d); let (mut fo, mut fd) = (f.clone(), d.clone()); old.plain(z, &mut fo, &mut fd); let m = f.iter().zip(&fo).map(|(a, b)| (a.0 - b.0).hypot(a.1 - b.1)).fold(0., f64::max); println!("z {} {}: error of the former calculation {m:.1e}", z.0, z.1); assert!(m < 1e-7);
            if z.1 == 0. { b.complex(z, &mut fo, &mut fd); assert!((0..n).all(|i| (f[i].0 - fo[i].0).abs() + (d[i].0 - fd[i].0).abs() < 1e-14 * (1. + d[i].0.abs()))); }
            for j in [1, 5, 20] { let v: Vec<f64> = zn.iter().map(|z| g(j, C(*z, 0.)).0).collect(); let c = crate::tables::Nodal::coef(&v); let (mut a, e) = (C(0., 0.), g(j, z)); for (c, f) in c.iter().zip(&f) { a = a + f.k(*c); } assert!((a.0 - e.0).hypot(a.1 - e.1) < 2e-12 * (1. + e.0.abs()), "{j}: {a:?} {e:?}"); }
        }
    }
}
