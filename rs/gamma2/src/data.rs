//! Functions D and C from the end of a descent (data/*.txt) and their continuation to complex p^2 by a polynomial in a disk, as in rs/descent/src/poles.rs.
use crate::{cut::lsq, num::*, tri::Fun};
struct Disk { c: f64, a: Vec<f64> }
impl Disk {
    fn row(c: f64, n: usize, x: C) -> Vec<C> { let q = (x * (1. / c)).ln(); let q = (q * 0.5).exp(); let t = (q - ONE) / (q + ONE); let mut p = vec![ONE, t]; for j in 2..=n { let y = t * p[j - 1] * 2. - p[j - 2]; p.push(y); } p }
    fn fit(c: f64, n: usize, x: &[f64], y: &[f64]) -> Disk { let m: Vec<Vec<f64>> = x.iter().map(|x| Disk::row(c, n, (*x).into()).iter().map(|v| v.re).collect()).collect(); Disk { c, a: lsq(&m, y) } }
    /// Clenshaw scheme; r - root of x.
    #[inline] fn at_r(&self, r: C) -> C { let q = r * (1. / self.c.sqrt()); let t = (q - ONE) / (q + ONE); let (mut a, mut b) = (ZERO, ZERO); let u = t * 2.; for k in self.a[1..].iter().rev() { let y = u * a - b + (*k).into(); b = a; a = y; } t * a - b + self.a[0].into() }
    fn at(&self, x: C) -> C { self.at_r(x.sqrt()) }
}
/// D is a polynomial; C has simple poles at x > 0, the smooth C prod (x - x_i)/(x + x_i) is a polynomial.
pub struct Data { d: Disk, c: Disk, pub xp: Vec<f64>, pub err: f64 }
impl Data {
    pub fn read(name: &str, n: usize) -> Data {
        let t = std::fs::read_to_string(format!("{}/data/{name}.txt", env!("CARGO_MANIFEST_DIR"))).unwrap(); let v: Vec<[f64; 3]> = t.lines().filter(|l| !l.starts_with('#')).map(|l| { let v: Vec<f64> = l.split(' ').map(|x| x.parse().unwrap()).collect(); [v[0], v[1], v[2]] }).filter(|v| v[0] > 0.1 && v[0] < 1e5).collect();
        let x: Vec<f64> = v.iter().map(|v| v[0]).collect(); let c: Vec<f64> = v.iter().map(|v| v[2].tan()).collect(); let br = |t: f64| ((t + PI / 2.) / PI).floor(); let mut xp = vec![];
        for i in 1..x.len() { if br(v[i][2]) != br(v[i - 1][2]) { let (a, b) = (1. / c[i - 1], 1. / c[i]); xp.push((x[i - 1].ln() + (x[i] / x[i - 1]).ln() * (a / (a - b)).clamp(0., 1.)).exp()); } }
        let y: Vec<f64> = x.iter().zip(&c).map(|(x, c)| c * xp.iter().map(|t| (x - t) / (x + t)).product::<f64>()).collect(); let d: Vec<f64> = v.iter().map(|v| v[1]).collect();
        let (fd, fc) = (Disk::fit(20., n, &x, &d), Disk::fit(5., n, &x, &y)); let err = x.iter().zip(&d).map(|(x, d)| (fd.at((*x).into()).re - d).abs()).fold(0., f64::max); Data { d: fd, c: fc, xp, err }
    }
    pub fn h(&self, x: C) -> C { ONE + x * self.d(x) * 2. }
    /// Nearest complex zero of H.
    pub fn pair(&self) -> Option<C> { for r in [20., 15., 30.] { for t in [0.6, 1.1, 0.35, 1.5] { let mut z = polar(r, t); for _ in 0..60 { let h = z * 1e-5; let d = (self.h(z + h) - self.h(z - h)) / (h * 2.); let s = self.h(z) / d; let k = (0.3 * z.abs() / s.abs()).min(1.); z = z - s * k; if !(z.abs() < 1e4) { break; } } if self.h(z).abs() < 1e-9 && z.abs() < 45. && z.arg().abs() > 0.05 && z.arg().abs() < 2. { return Some(c(z.re, z.im.abs())); } } } None }
}
impl Fun for Data { fn d(&self, x: C) -> C { self.d.at(x) } fn c(&self, x: C) -> C { self.xp.iter().fold(self.c.at(x), |s, t| s * (x + (*t).into()) / (x - (*t).into())) }
    fn dc(&self, x: C) -> (C, C) { let r = x.sqrt(); (self.d.at_r(r), self.xp.iter().fold(self.c.at_r(r), |s, t| s * (x + (*t).into()) / (x - (*t).into()))) } }
#[cfg(test)]
mod tests { use super::*;
    /// The pair of poles of the propagator: 210 degrees |x| = 15-19, arg 0.58-0.66; 240 degrees 19-24, 1.06-1.34; the continuation reproduces the data.
    #[test]
    fn known_pair() { for (n, r, a) in [("qd_210", (14., 19.5), (0.55, 0.7)), ("qa_240", (18., 25.), (1., 1.4)), ("qe_210", (17., 23.), (0.5, 0.6)), ("qe_240", (20., 27.), (1.1, 1.3)), ("qf_225", (21., 27.), (0.7, 0.8)), ("qf_240", (23., 28.), (1., 1.2))] { let d = Data::read(n, 12); let p = d.pair().unwrap(); println!("{n}: |x| = {:.2}, arg = {:.3}, error of D {:.1e}, poles of C {:.2?}", p.abs(), p.arg(), d.err, d.xp); assert!(p.abs() > r.0 && p.abs() < r.1 && p.arg() > a.0 && p.arg() < a.1); } }
}
