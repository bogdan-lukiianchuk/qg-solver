//! Complex numbers four points at a time.
use crate::four::F4;
use std::ops::{Add, AddAssign, Mul, Neg, Sub};
pub const L: usize = 4;
pub type R4 = [f64; L];
#[derive(Clone, Copy, Debug)]
pub struct C4 { pub re: R4, pub im: R4 }
pub const O: C4 = C4 { re: [0.; L], im: [0.; L] };
fn z(f: impl Fn(usize) -> f64) -> R4 { std::array::from_fn(f) }
/// Operations on the quadruples are processor instructions, in the same order and without fusing multiplication with addition: exact zeros (which are skipped) remain zeros.
#[inline(always)] fn two(a: &C4) -> [F4; 2] { [F4::set(a.re), F4::set(a.im)] }
#[inline(always)] fn four(re: F4, im: F4) -> C4 { C4 { re: re.get(), im: im.get() } }
impl C4 {
    pub fn r(x: f64) -> C4 { C4 { re: [x; L], im: [0.; L] } }
    pub fn v(x: R4) -> C4 { C4 { re: x, im: [0.; L] } }
    #[inline(always)] pub fn conj(self) -> C4 { C4 { re: self.re, im: self.im.map(|x| -x) } }
    #[inline(always)] pub fn scale(self, k: f64) -> C4 { let ([a, b], k) = (two(&self), F4::all(k)); four(a * k, b * k) }
    /// i k self for real k.
    #[inline(always)]
    pub fn ik(self, k: &R4) -> C4 { { let ([a, b], k) = (two(&self), F4::set(*k)); four(-b * k, a * k) } }
    /// self += a b
    #[inline(always)]
    pub fn acc(&mut self, a: C4, b: C4) { let ([s, t], [a, b], [c, d]) = (two(self), two(&a), two(&b)); *self = four(s + (a * c - b * d), t + (a * d + b * c)); }
    #[inline(always)] pub fn zero(&self) -> bool { self.re == [0.; L] && self.im == [0.; L] }
    pub fn inv(self) -> C4 { let n = z(|l| self.re[l] * self.re[l] + self.im[l] * self.im[l]); C4 { re: z(|l| self.re[l] / n[l]), im: z(|l| -self.im[l] / n[l]) } }
}
impl Add for C4 { type Output = C4; #[inline(always)] fn add(self, b: C4) -> C4 { let ([a, b], [c, d]) = (two(&self), two(&b)); four(a + c, b + d) } }
impl Sub for C4 { type Output = C4; #[inline(always)] fn sub(self, b: C4) -> C4 { let ([a, b], [c, d]) = (two(&self), two(&b)); four(a - c, b - d) } }
impl Neg for C4 { type Output = C4; #[inline(always)] fn neg(self) -> C4 { self.scale(-1.) } }
impl Mul for C4 { type Output = C4; #[inline(always)] fn mul(self, b: C4) -> C4 { let mut o = O; o.acc(self, b); o } }
impl AddAssign for C4 { #[inline(always)] fn add_assign(&mut self, b: C4) { *self = *self + b; } }
