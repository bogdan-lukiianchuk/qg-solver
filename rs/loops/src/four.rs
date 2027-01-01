//! Four double precision numbers at once: the sum without derivatives (wide) takes four points at a time.
use std::ops::*;
#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
mod four {
    use std::arch::x86_64::*;
    /// The processor has the instructions: the module is compiled only with them.
    #[derive(Clone, Copy)] #[repr(transparent)] pub struct F4(__m256d);
    impl F4 {
        pub const ZERO: F4 = F4(unsafe { std::mem::transmute::<[f64; 4], __m256d>([0.; 4]) });
        #[inline(always)] pub fn set(v: [f64; 4]) -> F4 { F4(unsafe { _mm256_loadu_pd(v.as_ptr()) }) }
        #[inline(always)] pub fn get(self) -> [f64; 4] { let mut o = [0.; 4]; unsafe { _mm256_storeu_pd(o.as_mut_ptr(), self.0) } o }
        #[inline(always)] pub fn all(x: f64) -> F4 { F4(unsafe { _mm256_set1_pd(x) }) }
        #[inline(always)] pub fn plus(self, o: F4) -> F4 { F4(unsafe { _mm256_add_pd(self.0, o.0) }) }
        #[inline(always)] pub fn less(self, o: F4) -> F4 { F4(unsafe { _mm256_sub_pd(self.0, o.0) }) }
        #[inline(always)] pub fn by(self, o: F4) -> F4 { F4(unsafe { _mm256_mul_pd(self.0, o.0) }) }
        #[inline(always)] pub fn over(self, o: F4) -> F4 { F4(unsafe { _mm256_div_pd(self.0, o.0) }) }
        #[inline(always)] pub fn madd(self, b: F4, c: F4) -> F4 { F4(unsafe { _mm256_fmadd_pd(self.0, b.0, c.0) }) }
        #[inline(always)] pub fn sq(self) -> F4 { F4(unsafe { _mm256_sqrt_pd(self.0) }) }
        #[inline(always)] pub fn least(self, o: F4) -> F4 { F4(unsafe { _mm256_min_pd(self.0, o.0) }) }
        /// Four rows of four numbers into four columns.
        #[inline(always)] pub fn turn(r: [F4; 4]) -> [F4; 4] { unsafe { let (a, b, c, d) = (_mm256_unpacklo_pd(r[0].0, r[1].0), _mm256_unpackhi_pd(r[0].0, r[1].0), _mm256_unpacklo_pd(r[2].0, r[3].0), _mm256_unpackhi_pd(r[2].0, r[3].0)); [F4(_mm256_permute2f128_pd(a, c, 0x20)), F4(_mm256_permute2f128_pd(b, d, 0x20)), F4(_mm256_permute2f128_pd(a, c, 0x31)), F4(_mm256_permute2f128_pd(b, d, 0x31))] } }
    }
}
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma")))]
mod four {
    #[derive(Clone, Copy)] pub struct F4([f64; 4]);
    impl F4 {
        pub const ZERO: F4 = F4([0.; 4]);
        #[inline(always)] fn zip(self, o: F4, f: impl Fn(f64, f64) -> f64) -> F4 { F4(std::array::from_fn(|i| f(self.0[i], o.0[i]))) }
        #[inline(always)] pub fn set(v: [f64; 4]) -> F4 { F4(v) }
        #[inline(always)] pub fn get(self) -> [f64; 4] { self.0 }
        #[inline(always)] pub fn all(x: f64) -> F4 { F4([x; 4]) }
        #[inline(always)] pub fn plus(self, o: F4) -> F4 { self.zip(o, |a, b| a + b) }
        #[inline(always)] pub fn less(self, o: F4) -> F4 { self.zip(o, |a, b| a - b) }
        #[inline(always)] pub fn by(self, o: F4) -> F4 { self.zip(o, |a, b| a * b) }
        #[inline(always)] pub fn over(self, o: F4) -> F4 { self.zip(o, |a, b| a / b) }
        #[inline(always)] pub fn madd(self, b: F4, c: F4) -> F4 { F4(std::array::from_fn(|i| self.0[i].mul_add(b.0[i], c.0[i]))) }
        #[inline(always)] pub fn sq(self) -> F4 { F4(self.0.map(f64::sqrt)) }
        #[inline(always)] pub fn least(self, o: F4) -> F4 { self.zip(o, f64::min) }
        #[inline(always)] pub fn turn(r: [F4; 4]) -> [F4; 4] { std::array::from_fn(|i| F4(std::array::from_fn(|j| r[j].0[i]))) }
    }
}
pub use four::F4;
impl F4 { /** sum of four */ #[inline(always)] pub fn total(self) -> f64 { let v = self.get(); (v[0] + v[1]) + (v[2] + v[3]) } }
impl Add for F4 { type Output = F4; #[inline(always)] fn add(self, o: F4) -> F4 { self.plus(o) } }
impl Sub for F4 { type Output = F4; #[inline(always)] fn sub(self, o: F4) -> F4 { self.less(o) } }
impl Mul for F4 { type Output = F4; #[inline(always)] fn mul(self, o: F4) -> F4 { self.by(o) } }
impl Neg for F4 { type Output = F4; #[inline(always)] fn neg(self) -> F4 { F4::ZERO.less(self) } }
impl Add<f64> for F4 { type Output = F4; #[inline(always)] fn add(self, o: f64) -> F4 { self.plus(F4::all(o)) } }
impl Sub<f64> for F4 { type Output = F4; #[inline(always)] fn sub(self, o: f64) -> F4 { self.less(F4::all(o)) } }
impl Mul<f64> for F4 { type Output = F4; #[inline(always)] fn mul(self, o: f64) -> F4 { self.by(F4::all(o)) } }
impl AddAssign for F4 { #[inline(always)] fn add_assign(&mut self, o: F4) { *self = self.plus(o); } }
impl SubAssign for F4 { #[inline(always)] fn sub_assign(&mut self, o: F4) { *self = self.less(o); } }
impl F4 {
    #[inline(always)] pub fn inv(self) -> F4 { F4::all(1.).over(self) }
    #[inline(always)] pub fn root(self) -> F4 { self.sq() }
    #[inline(always)] pub fn cap(self, x: f64) -> F4 { self.least(F4::all(x)) }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// Operations on a quadruple are the same operations on each number, turn is a transposition of rows and columns.
    #[test]
    fn as_f64() { let (a, b) = ([1.5, -2., 3.25, 0.1], [0.3, 7., -1.1, 2.]); let (x, y) = (F4::set(a), F4::set(b)); let same = |v: F4, f: &dyn Fn(f64, f64) -> f64| for (i, v) in v.get().into_iter().enumerate() { assert!((v - f(a[i], b[i])).abs() < 1e-15 * (1. + v.abs()), "{i}: {v}"); }; same(x + y, &|a, b| a + b); same(x - y, &|a, b| a - b); same(x * y, &|a, b| a * b); same(-x, &|a, _| -a); same(x.madd(y, x), &|a, b| a * b + a); same(y.inv(), &|_, b| 1. / b); same((y * y).root(), &|_, b| b.abs()); same(x.cap(1.), &|a, _| a.min(1.)); same(x * 2. + 1. - 0.5, &|a, _| 2. * a + 0.5); assert!((x.total() - a.iter().sum::<f64>()).abs() < 1e-15);
        let r: [F4; 4] = std::array::from_fn(|i| F4::set(std::array::from_fn(|j| (4 * i + j) as f64))); for (i, c) in F4::turn(r).iter().enumerate() { assert_eq!(c.get(), std::array::from_fn(|j| (4 * j + i) as f64)); } }
}
