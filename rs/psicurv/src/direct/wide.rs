//! ray::bare_by for four mode sets at once: momenta and propagations are common to the sets. The steps are the same and in the same order.
use super::{ray::{triple, Amp, Props, SETS}, *};
#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
mod lane { use std::arch::x86_64::*; #[derive(Clone, Copy)] pub struct W(__m256d);
    impl W { #[inline(always)] pub fn all(x: f64) -> W { unsafe { W(_mm256_set1_pd(x)) } } #[inline(always)] pub fn of(x: [f64; 4]) -> W { unsafe { W(_mm256_loadu_pd(x.as_ptr())) } } #[inline(always)] pub fn get(self) -> [f64; 4] { let mut o = [0.; 4]; unsafe { _mm256_storeu_pd(o.as_mut_ptr(), self.0) }; o }
        #[inline(always)] pub fn add(self, b: W) -> W { unsafe { W(_mm256_add_pd(self.0, b.0)) } } #[inline(always)] pub fn sub(self, b: W) -> W { unsafe { W(_mm256_sub_pd(self.0, b.0)) } } #[inline(always)] pub fn mul(self, b: W) -> W { unsafe { W(_mm256_mul_pd(self.0, b.0)) } }
        /// self + a b and self - a b.
        #[inline(always)] pub fn plus(self, a: W, b: W) -> W { unsafe { W(_mm256_fmadd_pd(a.0, b.0, self.0)) } } #[inline(always)] pub fn less(self, a: W, b: W) -> W { unsafe { W(_mm256_fnmadd_pd(a.0, b.0, self.0)) } } } }
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma")))]
mod lane { #[derive(Clone, Copy)] pub struct W([f64; 4]);
    impl W { pub fn all(x: f64) -> W { W([x; 4]) } pub fn of(x: [f64; 4]) -> W { W(x) } pub fn get(self) -> [f64; 4] { self.0 } pub fn add(self, b: W) -> W { W(std::array::from_fn(|i| self.0[i] + b.0[i])) } pub fn sub(self, b: W) -> W { W(std::array::from_fn(|i| self.0[i] - b.0[i])) } pub fn mul(self, b: W) -> W { W(std::array::from_fn(|i| self.0[i] * b.0[i])) } pub fn plus(self, a: W, b: W) -> W { self.add(a.mul(b)) } pub fn less(self, a: W, b: W) -> W { self.sub(a.mul(b)) } } }
pub use lane::W;
pub type Mat4 = [W; 16]; type Q4 = [W; 4]; type T4 = [Q4; 2];
/// Four matrices into one.
pub fn pack(m: [&M4; 4]) -> Mat4 { std::array::from_fn(|i| W::of(m.map(|m| m[i]))) }
#[inline(always)] fn zero() -> W { W::all(0.) }
#[inline(always)] fn neg(x: W) -> W { zero().sub(x) }
#[inline(always)] fn acc(o: &mut T4, x: &T4) { for t in 0..2 { for i in 0..4 { o[t][i] = o[t][i].add(x[t][i]); } } }
#[inline(always)] fn fma(o: &mut Q4, c: W, x: &Q4) { for i in 0..4 { o[i] = o[i].plus(c, x[i]); } }
/// m v for numeric v.
#[inline(always)] fn on(m: &Mat4, v: &V4) -> Q4 { let v = v.map(W::all); std::array::from_fn(|i| m[4 * i].mul(v[0]).plus(m[4 * i + 1], v[1]).plus(m[4 * i + 2], v[2]).plus(m[4 * i + 3], v[3])) }
#[inline(always)] fn on_wide(m: &Mat4, v: &Q4) -> Q4 { std::array::from_fn(|i| m[4 * i].mul(v[0]).plus(m[4 * i + 1], v[1]).plus(m[4 * i + 2], v[2]).plus(m[4 * i + 3], v[3])) }
#[inline(always)] fn dot4(k: &V4, v: &Q4) -> W { let k = k.map(W::all); k[0].mul(v[0]).plus(k[1], v[1]).plus(k[2], v[2]).plus(k[3], v[3]) }
#[inline(always)] fn mm4(a: &Mat4, b: &Mat4) -> Mat4 { std::array::from_fn(|n| { let (i, j) = (4 * (n / 4), n % 4); a[i].mul(b[j]).plus(a[i + 1], b[4 + j]).plus(a[i + 2], b[8 + j]).plus(a[i + 3], b[12 + j]) }) }
/// Product of quaternions.
#[inline(always)] fn qm4(a: &Q4, b: &Q4) -> Q4 { [a[0].mul(b[0]).less(a[1], b[1]).less(a[2], b[2]).less(a[3], b[3]), a[0].mul(b[1]).plus(a[1], b[0]).plus(a[2], b[3]).less(a[3], b[2]), a[0].mul(b[2]).less(a[1], b[3]).plus(a[2], b[0]).plus(a[3], b[1]), a[0].mul(b[3]).plus(a[1], b[2]).less(a[2], b[1]).plus(a[3], b[0])] }
/// Odd times odd or times even: one formula.
#[inline(always)] fn cross(a: &T4, b: &T4) -> T4 { [qm4(&a[0], &b[1]), qm4(&a[1], &b[0])] }
/// Imaginary unit i, on the left; 0 - unity.
#[inline(always)] fn unit(i: usize, x: &Q4) -> Q4 { match i { 0 => *x, 1 => [neg(x[1]), x[0], neg(x[3]), x[2]], 2 => [neg(x[2]), x[3], x[0], neg(x[1])], _ => [neg(x[3]), neg(x[2]), x[1], x[0]] } }
#[inline(always)] fn slash4(v: &Q4) -> T4 { [*v, [v[0], neg(v[1]), neg(v[2]), neg(v[3])]] }
/// Amp::flat numbers of the four sets; ks - leg momenta, common.
pub fn bare_wide(line: &Props, ks: &[V4], legs: &[&Mat4]) -> [W; Amp::N] {
    let nl = legs.len(); let n = 1usize << nl; let full = n - 1; let z0 = zero(); let none: T4 = [[z0; 4]; 2]; let mut k = [[0.; 4]; SETS]; for b in 1..n { let i = b.trailing_zeros() as usize; let r = b & (b - 1); k[b] = std::array::from_fn(|d| k[r][d] + ks[i][d]); }
    // symmetric products of modes, e^{h/2}, e^{-h/2}, e^{-h}
    let mut s = [[z0; 16]; SETS]; for i in 0..4 { s[0][5 * i] = W::all(1.); } for b in 1..n { if b & (b - 1) == 0 { s[b] = *legs[b.trailing_zeros() as usize]; continue; } let mut o = [z0; 16]; for (i, l) in legs.iter().enumerate() { if b >> i & 1 == 1 { let x = mm4(l, &s[b ^ 1 << i]); for j in 0..16 { o[j] = o[j].add(x[j]); } } } s[b] = o; }
    const FACT: [f64; 5] = [1., 1., 2., 6., 24.]; let up: [f64; 5] = std::array::from_fn(|m| 0.5f64.powi(m as i32) / FACT[m]); let sign = |b: usize| if b.count_ones() % 2 == 1 { -1. } else { 1. };
    let mut t = [[z0; 4]; SETS]; for m in 1..n { if m & (m - 1) == 0 { continue; } let low = m & m.wrapping_neg(); let mut a = (m - 1) & m; while a > 0 { if a & low != 0 { let r = m ^ a; let b = mm4(&s[a], &s[r]); let c = up[a.count_ones() as usize] * up[r.count_ones() as usize]; let d: V4 = std::array::from_fn(|i| k[a][i] - k[r][i]); for (j, y) in CYCLE.iter().enumerate() { let [x, y, z] = *y; let g = if j % 2 == 1 { -c } else { c }; let p = |u: usize, v: usize| b[4 * u + v].sub(b[4 * v + u]); t[m][j] = t[m][j].plus(W::all(g * d[x]), p(y, z)).plus(W::all(g * d[y]), p(z, x)).plus(W::all(g * d[z]), p(x, y)); } } a = (a - 1) & m; } }
    let tri = triple(); let (mut half, mut e, mut base) = ([[z0; 16]; SETS], [[z0; 16]; SETS], [none; SETS]);
    for b in 1..n { let c = b.count_ones() as usize; let (h, f) = (W::all(up[c] * sign(b)), W::all(sign(b) / FACT[c])); for j in 0..16 { half[b][j] = h.mul(s[b][j]); e[b][j] = f.mul(s[b][j]); } let mut a = [z0; 4]; let mut r = b; while r > 0 { if r & (r - 1) != 0 { let x = b ^ r; fma(&mut a, W::all(up[x.count_ones() as usize]), &on_wide(&s[x], &t[r])); } r = (r - 1) & b; }
        let v = on(&half[b], &k[b]); for i in 0..4 { let g = if i % 2 == 1 { -0.25 } else { 0.25 }; let sg = if i == 0 { 0.5 } else { -0.5 }; base[b][0][i] = v[i].mul(W::all(0.5)).plus(a[i], W::all(g * tri[0][i])); base[b][1][i] = v[i].mul(W::all(sg)).plus(a[i], W::all(g * tri[1][i])); } }
    let dirac = |a: usize, b: usize| -> T4 { let mut o = base[b]; acc(&mut o, &slash4(&on(&half[b], &k[a]))); o }; let col = |b: usize, i: usize| -> T4 { slash4(&[half[b][i], half[b][4 + i], half[b][8 + i], half[b][12 + i]]) };
    let (mut phi, mut psi, mut slope, mut yuk) = (on(&e[full], &k[full]), base[full], std::array::from_fn::<T4, 4, _>(|i| col(full, i)), none);
    let (mut f, mut df, mut fy, mut ph) = ([none; SETS], [[none; 4]; SETS], [none; SETS], [[z0; 4]; SETS]);
    for a in 1..full { if (a & 1 != 0) == (a & 2 != 0) { continue; } let (mut v, mut d, mut y) = (base[a], std::array::from_fn::<T4, 4, _>(|i| col(a, i)), none); let mut w = on(&e[a], &k[a]);
        let mut b = (a - 1) & a; while b > 0 { let r = a ^ b; if (r & 1 != 0) != (r & 2 != 0) { let x = dirac(r, b); acc(&mut v, &cross(&x, &f[r])); acc(&mut y, &cross(&x, &fy[r])); for i in 0..4 { acc(&mut d[i], &cross(&x, &df[r][i])); acc(&mut d[i], &cross(&col(b, i), &f[r])); } fma(&mut w, dot4(&k[a], &on(&e[b], &k[r])), &ph[r]); } b = (b - 1) & a; }
        let z = dot(&k[a], &k[a]).max(1e-12); let [g, dg, gb] = line[a]; let ks = slash4(&k[a].map(W::all)); let kv = cross(&ks, &v); let ky = cross(&ks, &y); let (mg, gz) = (W::all(-g), W::all(g * g * z)); for c in 0..2 { for j in 0..4 { f[a][c][j] = mg.mul(kv[c][j]); fy[a][c][j] = mg.mul(ky[c][j]).plus(gz, v[c][j]); } }
        for i in 0..4 { let (x, u) = (cross(&ks, &d[i]), [unit(i, &v[1]), unit(i, &v[0])]); let c2 = W::all(2. * k[a][i] * dg); let back = i > 0; for c in 0..2 { for j in 0..4 { let sum = if c == 1 && back { x[c][j].sub(u[c][j]) } else { x[c][j].add(u[c][j]) }; df[a][i][c][j] = mg.mul(sum).less(c2, kv[c][j]); } } } ph[a] = w.map(|x| x.mul(W::all(-gb)));
        let b = full ^ a; let x = dirac(a, b); acc(&mut psi, &cross(&x, &f[a])); acc(&mut yuk, &cross(&x, &fy[a])); for i in 0..4 { acc(&mut slope[i], &cross(&x, &df[a][i])); acc(&mut slope[i], &cross(&col(b, i), &f[a])); } fma(&mut phi, dot4(&k[full], &on(&e[b], &k[a])), &ph[a]); }
    let mut o = [z0; Amp::N]; o[..4].copy_from_slice(&phi); for (i, t) in [&psi, &yuk].into_iter().chain(&slope).enumerate() { for c in 0..2 { o[4 + 8 * i + 4 * c..][..4].copy_from_slice(&t[c]); } } o
}
