//! Complex numbers and quadratures.
use std::ops::*;
pub use std::f64::consts::PI;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct C { pub re: f64, pub im: f64 }
pub fn c(re: f64, im: f64) -> C { C { re, im } }
pub const ONE: C = C { re: 1., im: 0. };
pub const ZERO: C = C { re: 0., im: 0. };
impl From<f64> for C { fn from(x: f64) -> C { c(x, 0.) } }
impl Add for C { type Output = C; fn add(self, o: C) -> C { c(self.re + o.re, self.im + o.im) } }
impl Sub for C { type Output = C; fn sub(self, o: C) -> C { c(self.re - o.re, self.im - o.im) } }
impl Neg for C { type Output = C; fn neg(self) -> C { c(-self.re, -self.im) } }
impl Mul for C { type Output = C; fn mul(self, o: C) -> C { c(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re) } }
impl Mul<f64> for C { type Output = C; fn mul(self, o: f64) -> C { c(self.re * o, self.im * o) } }
impl Div for C { type Output = C; fn div(self, o: C) -> C { let n = o.re * o.re + o.im * o.im; c((self.re * o.re + self.im * o.im) / n, (self.im * o.re - self.re * o.im) / n) } }
impl AddAssign for C { fn add_assign(&mut self, o: C) { self.re += o.re; self.im += o.im; } }
impl C {
    pub fn abs(self) -> f64 { self.re.hypot(self.im) }
    pub fn arg(self) -> f64 { self.im.atan2(self.re) }
    pub fn ln(self) -> C { c(self.abs().ln(), self.arg()) }
    /// Principal branch of the root.
    pub fn sqrt(self) -> C { let r = self.abs(); if r == 0. { return self; } let a = (0.5 * (r + self.re.abs())).sqrt(); let b = 0.5 * self.im.abs() / a; let (x, y) = if self.re >= 0. { (a, b) } else { (b, a) }; c(x, if self.im < 0. { -y } else { y }) }
    pub fn exp(self) -> C { polar(self.re.exp(), self.im) }
}
pub fn polar(r: f64, t: f64) -> C { c(r * t.cos(), r * t.sin()) }
/// Gauss-Legendre nodes and weights on [a, b].
pub fn gl(n: usize, a: f64, b: f64) -> Vec<(f64, f64)> {
    (0..n).map(|i| {
        let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos(); let mut d = 1.;
        for _ in 0..60 { let (mut p, mut q) = (1., 0.); for k in 0..n { let r = q; q = p; p = ((2 * k + 1) as f64 * x * q - k as f64 * r) / (k + 1) as f64; } d = n as f64 * (x * p - q) / (x * x - 1.); let s = p / d; x -= s; if s.abs() < 1e-16 { break; } }
        (0.5 * (a + b) - 0.5 * (b - a) * x, (b - a) / ((1. - x * x) * d * d))
    }).collect()
}
/// Nodes on [0, 1] clustered towards both ends: x = t^4 (35 - 84 t + 70 t^2 - 20 t^3), dx/dt = 140 (t (1 - t))^3. The second number is 1 - x without loss of digits.
/// The substitution is a polynomial: the fractional variants t^p/(t^p + (1-t)^p) have poles near the segment, convergence is three times slower.
pub fn ends(n: usize) -> Vec<(f64, f64, f64)> { let f = |t: f64| t.powi(4) * (35. - t * (84. - t * (70. - 20. * t))); gl(n, 0., 1.).into_iter().map(|(t, w)| (f(t), f(1. - t), w * 140. * (t * (1. - t)).powi(3))).collect() }
#[cfg(test)]
mod tests { use super::*;
    #[test]
    fn quadratures() {
        assert!((gl(12, 0., 2.).iter().map(|(x, w)| w * x.powi(9)).sum::<f64>() - 102.4).abs() < 1e-10);
        assert!((ends(30).iter().map(|(x, _, w)| w * x.ln()).sum::<f64>() + 1.).abs() < 1e-9);
        assert!((ends(30).iter().map(|(_, y, w)| w * y.ln()).sum::<f64>() + 1.).abs() < 1e-9);
    }
}
