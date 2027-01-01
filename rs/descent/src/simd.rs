//! Vector of four f64. On x86-64 with AVX2 and FMA these are the processor instructions themselves, elsewhere (ARM and others) the same functions in ordinary Rust, which the compiler turns into the instructions it has.
//! Both give the same bits: every operation rounds once, as in IEEE 754. So the engine has one text for all processors.
//! x86-64 without AVX2 and FMA is most often a build from the wrong folder, therefore it is refused unless asked for: RUSTFLAGS="--cfg plain_simd". The same key turns on ordinary Rust on a processor with AVX2, for comparison.
#[cfg(all(target_arch = "x86_64", not(all(target_feature = "avx2", target_feature = "fma")), not(plain_simd)))]
compile_error!("AVX2 and FMA are needed: build from the project folder, where .cargo/config.toml sets target-cpu=native. For a processor without them: RUSTFLAGS=\"--cfg plain_simd\", slow");

#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma", not(plain_simd)))]
pub use std::arch::x86_64::*;
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma", not(plain_simd))))]
pub use plain::*;

/// Clock for timing a few hundred instructions, and its unit: cycles on x86-64, elsewhere nanoseconds.
#[cfg(target_arch = "x86_64")]
pub fn ticks() -> u64 { use std::arch::x86_64::{_mm_lfence, _rdtsc}; unsafe { _mm_lfence(); _rdtsc() } }
#[cfg(target_arch = "x86_64")]
pub const TICK: &str = "cycles";
#[cfg(not(target_arch = "x86_64"))]
pub fn ticks() -> u64 { static T: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new(); T.get_or_init(std::time::Instant::now).elapsed().as_nanos() as u64 }
#[cfg(not(target_arch = "x86_64"))]
pub const TICK: &str = "nanoseconds";

/// Names and meaning as in std::arch::x86_64; unsafe only so that calls look the same. Also built for the tests, where it is compared with the instructions.
#[cfg(any(test, not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma", not(plain_simd)))))]
#[allow(non_camel_case_types, dead_code)]
mod plain {
    use std::array::from_fn;
    #[derive(Clone, Copy)] #[repr(C, align(32))]
    pub struct __m256d([f64; 4]);
    type V = __m256d;
    pub const _CMP_GT_OQ: i32 = 30;
    #[inline(always)] fn two(a: V, b: V, f: impl Fn(f64, f64) -> f64) -> V { __m256d(from_fn(|i| f(a.0[i], b.0[i]))) }
    #[inline(always)] fn bits(a: V, b: V, f: impl Fn(u64, u64) -> u64) -> V { two(a, b, |x, y| f64::from_bits(f(x.to_bits(), y.to_bits()))) }
    #[inline(always)] pub unsafe fn _mm256_setzero_pd() -> V { __m256d([0.; 4]) }
    #[inline(always)] pub unsafe fn _mm256_set1_pd(x: f64) -> V { __m256d([x; 4]) }
    #[inline(always)] pub unsafe fn _mm256_setr_pd(a: f64, b: f64, c: f64, d: f64) -> V { __m256d([a, b, c, d]) }
    #[inline(always)] pub unsafe fn _mm256_broadcast_sd(x: &f64) -> V { __m256d([*x; 4]) }
    #[inline(always)] pub unsafe fn _mm256_loadu_pd(p: *const f64) -> V { __m256d(p.cast::<[f64; 4]>().read()) }
    #[inline(always)] pub unsafe fn _mm256_load_pd(p: *const f64) -> V { p.cast::<V>().read() }
    #[inline(always)] pub unsafe fn _mm256_storeu_pd(p: *mut f64, a: V) { p.cast::<[f64; 4]>().write(a.0) }
    #[inline(always)] pub unsafe fn _mm256_add_pd(a: V, b: V) -> V { two(a, b, |x, y| x + y) }
    #[inline(always)] pub unsafe fn _mm256_sub_pd(a: V, b: V) -> V { two(a, b, |x, y| x - y) }
    #[inline(always)] pub unsafe fn _mm256_mul_pd(a: V, b: V) -> V { two(a, b, |x, y| x * y) }
    #[inline(always)] pub unsafe fn _mm256_div_pd(a: V, b: V) -> V { two(a, b, |x, y| x / y) }
    /// The second number if they are equal or one is NaN: unlike f64::max.
    #[inline(always)] pub unsafe fn _mm256_max_pd(a: V, b: V) -> V { two(a, b, |x, y| if x > y { x } else { y }) }
    /// a b + c, a b - c, c - a b with one rounding.
    #[inline(always)] pub unsafe fn _mm256_fmadd_pd(a: V, b: V, c: V) -> V { __m256d(from_fn(|i| a.0[i].mul_add(b.0[i], c.0[i]))) }
    #[inline(always)] pub unsafe fn _mm256_fmsub_pd(a: V, b: V, c: V) -> V { __m256d(from_fn(|i| a.0[i].mul_add(b.0[i], -c.0[i]))) }
    #[inline(always)] pub unsafe fn _mm256_fnmadd_pd(a: V, b: V, c: V) -> V { __m256d(from_fn(|i| (-a.0[i]).mul_add(b.0[i], c.0[i]))) }
    #[inline(always)] pub unsafe fn _mm256_xor_pd(a: V, b: V) -> V { bits(a, b, |x, y| x ^ y) }
    #[inline(always)] pub unsafe fn _mm256_and_pd(a: V, b: V) -> V { bits(a, b, |x, y| x & y) }
    /// (not a) and b.
    #[inline(always)] pub unsafe fn _mm256_andnot_pd(a: V, b: V) -> V { bits(a, b, |x, y| !x & y) }
    /// Ones in all bits where a > b.
    #[inline(always)] pub unsafe fn _mm256_cmp_pd<const OP: i32>(a: V, b: V) -> V { const { assert!(OP == _CMP_GT_OQ) }; two(a, b, |x, y| f64::from_bits(if x > y { !0 } else { 0 })) }
    /// Sign bits.
    #[inline(always)] pub unsafe fn _mm256_movemask_pd(a: V) -> i32 { (0..4).map(|i| ((a.0[i].to_bits() >> 63) as i32) << i).sum() }
    #[inline(always)] pub unsafe fn _mm256_unpacklo_pd(a: V, b: V) -> V { __m256d([a.0[0], b.0[0], a.0[2], b.0[2]]) }
    #[inline(always)] pub unsafe fn _mm256_unpackhi_pd(a: V, b: V) -> V { __m256d([a.0[1], b.0[1], a.0[3], b.0[3]]) }
    /// Lower halves (0x20) or upper halves (0x31) of a and b.
    #[inline(always)] pub unsafe fn _mm256_permute2f128_pd<const HALF: i32>(a: V, b: V) -> V { const { assert!(HALF == 0x20 || HALF == 0x31) }; let i = if HALF == 0x20 { 0 } else { 2 }; __m256d([a.0[i], a.0[i + 1], b.0[i], b.0[i + 1]]) }
}

#[cfg(all(test, target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
mod tests {
    use super::plain as p;
    use std::arch::x86_64 as x;
    /// Ordinary Rust gives the same bits as the instructions, on zeros of both signs, infinities, NaN and the smallest numbers too. NaN is compared as NaN: its bits are not fixed by Rust.
    #[test]
    fn plain_same() {
        let odd = [0., -0., 1., -1., f64::INFINITY, f64::NEG_INFINITY, f64::NAN, 5e-324, 1e308, -1e308, 1. + f64::EPSILON, 1. / 3.]; let mut s = 7u64;
        let mut r = || { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); let k = (s >> 33) as usize; if k % 3 == 0 { odd[k / 3 % odd.len()] } else { ((s >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 10f64.powi((k / 3 % 9) as i32 - 4) } };
        #[repr(align(32))] struct A([f64; 4]);
        for _ in 0..20000 { let [a, b, c] = [(); 3].map(|_| A(std::array::from_fn(|_| r()))); unsafe {
            let (a, b, c) = (a.0.as_ptr(), b.0.as_ptr(), c.0.as_ptr());
            macro_rules! same { ($n:expr, $q:ident => $e:expr) => {{ let (mut o, mut w) = ([0f64; 4], [0f64; 4]); { use p as $q; $q::_mm256_storeu_pd(o.as_mut_ptr(), $e); } { use x as $q; $q::_mm256_storeu_pd(w.as_mut_ptr(), $e); } for i in 0..4 { assert!(o[i].to_bits() == w[i].to_bits() || ($n && o[i].is_nan() && w[i].is_nan()), "{} {i}: {} {}", stringify!($e), o[i], w[i]); } }} }
            macro_rules! pair { ($n:expr, $($f:ident)*) => { $(same!($n, q => q::$f(q::_mm256_load_pd(a), q::_mm256_loadu_pd(b)));)* } }
            macro_rules! three { ($($f:ident)*) => { $(same!(true, q => q::$f(q::_mm256_loadu_pd(a), q::_mm256_loadu_pd(b), q::_mm256_loadu_pd(c)));)* } }
            pair!(true, _mm256_add_pd _mm256_sub_pd _mm256_mul_pd _mm256_div_pd); pair!(false, _mm256_max_pd _mm256_xor_pd _mm256_and_pd _mm256_andnot_pd _mm256_unpacklo_pd _mm256_unpackhi_pd); three!(_mm256_fmadd_pd _mm256_fmsub_pd _mm256_fnmadd_pd);
            same!(false, q => q::_mm256_cmp_pd::<{ q::_CMP_GT_OQ }>(q::_mm256_loadu_pd(a), q::_mm256_loadu_pd(b))); same!(false, q => q::_mm256_permute2f128_pd::<0x20>(q::_mm256_loadu_pd(a), q::_mm256_loadu_pd(b))); same!(false, q => q::_mm256_permute2f128_pd::<0x31>(q::_mm256_loadu_pd(a), q::_mm256_loadu_pd(b)));
            same!(false, q => q::_mm256_setzero_pd()); same!(false, q => q::_mm256_set1_pd(*a)); same!(false, q => q::_mm256_broadcast_sd(&*a)); same!(false, q => q::_mm256_setr_pd(*a, *b, *c, *a.add(1)));
            assert_eq!(p::_mm256_movemask_pd(p::_mm256_loadu_pd(a)), x::_mm256_movemask_pd(x::_mm256_loadu_pd(a)));
        } }
    }
}
