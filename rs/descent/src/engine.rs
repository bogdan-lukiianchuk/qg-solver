//! Traces at given couplings. Everything is linear in the couplings, so per point: contraction of the base matrices, three inversions 10 x 10, scalar products.
//! A = A0 + eps A1 + eps^2 A2, Y likewise; (A^-1 Y) on the middle cell m: order 0 - X Y0; order 2 - X Y2 - sum_s X A1s Xs Y1s^T + (sum_s X A1s Xs A1s^T - X A2) X Y0.
//! Order 0 is not needed further and is not computed. The point tables lie in strips of 12 numbers (strip, row, 12): the contraction over couplings reads memory in sequence, four states per pass.
//! The trace is linear in Y, so the response to the coupling derivatives (NY numbers) is obtained from the same matrices without new inversions.
#[path = "cengine.rs"]
pub mod cx;
#[path = "grad.rs"]
mod grad;
pub use grad::Slope;
use crate::{num::*, tables::*};
use std::{arch::x86_64::*, fs::File, io::Read, path::{Path, PathBuf}, sync::atomic::{AtomicUsize, Ordering}, time::Instant};
#[cfg(not(all(target_feature = "avx2", target_feature = "fma")))]
compile_error!("AVX2 and FMA are needed: build from the project folder, where .cargo/config.toml sets target-cpu=native");

pub const NB: usize = if cfg!(feature = "nodal") { crate::flow::count(option_env!("QG_NB"), crate::flow::NP) } else if cfg!(feature = "nb13") { 13 } else { 9 };  // functions in the set for C(z) and D(z); nodal - one per node
pub const NC: usize = 3 + 2 * NB;                                // 1, u, w, C, D
pub const NY: usize = 1 + 2 * NB;                                // w, C, D
pub const LA: usize = 420;                                           // 55 (mm0) + 55 (--) + 55 (++) + 100 (m-) + 100 (m+) + 55 (mm2)
pub const LY: usize = 310;                                           // 55 (mm0) + 100 (m-) + 100 (m+) + 55 (mm2)
pub const ST: usize = 1 + NC * LA + 2 * NY * LY;                     // in the file: weight, A, Y by rows
const VL: usize = 12;
const PY: usize = 312;                                           // LY padded to a whole number of strips
const TA: usize = NC * LA;
const TP: usize = (TA + 2 * NY * PY).div_ceil(8) * 8;                              // in memory: A strips, Y strips; the weight separately
const GR: usize = 4;                                             // states per pass
pub const NW: usize = 1 + NY;                                    // base and NY responses
const CH: usize = 16;                                            // points in one portion

#[derive(Clone, Copy)]
pub struct Case { pub a: [f64; NC], pub y: [f64; NY] }
impl Case {
    pub fn new(u: f64, w: f64, c: &[f64], d: &[f64]) -> Case {
        let mut k = Case { a: [0.; NC], y: [0.; NY] };
        k.a[0] = 1.; k.a[1] = u; k.a[2] = w; k.a[3..3 + c.len()].copy_from_slice(c); k.a[3 + NB..3 + NB + d.len()].copy_from_slice(d);
        k.y.copy_from_slice(&k.a[2..]); k
    }
}
/// t[wave][base, responses] (order 2) for each p and the trace on each sphere; ok = false if the matrix is singular.
#[derive(Clone)]
pub struct Out { /** round-off error of the sums s: the exact value is s + sc */ pub sc: [[[f64; NW]; 11]; 2], pub t: Vec<[[f64; NW]; 2]>, pub s: [[[f64; NW]; 11]; 2], /** additions to M_F, M_C(0), M_D(0) from the parametrization; at Engine::full the first is the whole M_F, the fourth is M_U */ pub x: [[f64; NW]; 4], /** shift of the singular point of the equation for D (asym::shift), only at QG_ZERO=reg */ pub eps: f64, /** condition S_C(0) = 0 by logs, only at QG_ZERO=reg1 */ pub near: Option<crate::logs::Near>, pub ok: bool }

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct Line([f64; 8]);
/// A point in dense storage: starts in f, e and g (function rows, shared by points with the same momenta), patterns of the places of A and Y, block ranks.
#[derive(Clone, Copy)]
struct Pt { f: u32, e: u32, g: u32, a: u16, y: u16, rk: [u8; RK] }
/// Traversal of a point in the expanded layout: (rows, row length, start in the pattern, pattern: 0 - A, 1 - Y, 2 - coefficients, 3 - common function rows; double precision).
fn walk(rk: &[u8; RK], ins: bool, mut go: impl FnMut(usize, usize, usize, u8, bool)) {
    let k = rank(rk); go(1, LA, 0, 0, true); go(2, LA, 0, 0, false); go(2, LY, 0, 1, false); go(k, NB, 0, 3, true);
    let mut blk = |q: u8, h: usize, m: usize, o: usize, w: u8| if q == RAW { go(if w == 9 { 1 } else { h * NB }, m, o, w % 9, false); } else { go(q as usize, m, o, w, false); go(q as usize, h * k, 0, 2, rk[RK - 1] >= WTWO); };
    for g in 0..2 { for (b, (o, m)) in BA.into_iter().enumerate() { blk(rk[g * 6 + b], 1, m, o, 0); } }
    for g in 0..2 { for (b, (o, m)) in BY.into_iter().enumerate() { blk(rk[12 + g * 4 + b], 2, m, o, 1); } }
    if ins { blk(RAW, 1, LA - 165, 165, 9); for g in 0..2 { for (b, (o, m)) in BI.into_iter().enumerate() { blk(rk[20 + g * 3 + b], 1, m, o, 0); } } }
}
/// A point from the seal layout (without common function rows) into dense storage; pat - the common list of patterns.
fn shrink(x: &[f64], rk: [u8; RK], ins: bool, wide: bool, pat: &std::sync::Mutex<Vec<Vec<u16>>>, f: &mut Vec<f32>, e: &mut Vec<f64>) -> Pt {
    let mut hit = [vec![false; LA], vec![false; LY]]; let mut at = 0;
    walk(&rk, ins, |n, m, o, w, _| { if w == 3 { return; } if w < 2 { for r in x[at..at + n * m].chunks_exact(m) { for (h, v) in hit[w as usize][o..].iter_mut().zip(r) { *h |= *v != 0.; } } } at += n * m; });
    let id = [0, 1].map(|w: usize| { let h = &hit[w]; let v: Vec<u16> = (0..h.len()).filter(|i| h[*i]).map(|i| i as u16).collect(); let mut p = pat.lock().unwrap(); p.iter().position(|q| *q == v).unwrap_or_else(|| { p.push(v.clone()); p.len() - 1 }) });
    let p = Pt { f: f.len() as u32, e: e.len() as u32, g: 0, a: id[0] as u16, y: id[1] as u16, rk }; let on = hit; at = 0;
    walk(&rk, ins, |n, m, o, w, two| { if w == 3 { return; } for r in x[at..at + n * m].chunks_exact(m) { for (j, v) in r.iter().enumerate() { if w == 2 || on[w as usize][o + j] { if two || wide { e.push(*v); } else { f.push(*v as f32); } } } } at += n * m; }); p
}
pub struct Wave { pub n: [usize; 2], v: [f64; 2], wt: Vec<f64>, d: Vec<Line>, /** compressed storage: start of the point in d (rows of 8 numbers) and block ranks */ ix: Vec<Pt>, /** matrices without constant zeros */ f: Vec<f32>, /** row 1, factors and matrices at small p: single precision is not enough for them */ e: Vec<f64>, /** function rows: one for points with the same momenta */ g: Vec<f64>, /** occupied places: patterns of A and Y */ pat: Vec<Vec<u16>>, /** insertion factor for compressed storage */ r: f64 }
/// Lossless compression: the rows of the set functions in each block are R Q, Q - a few common rows. Blocks A (start, length) and Y.
pub const LR: bool = cfg!(feature = "lr");
const BA: [(usize, usize); 6] = [(0, 55), (55, 55), (110, 55), (165, 100), (265, 100), (365, 55)];
const BY: [(usize, usize); 4] = [(0, 55), (55, 100), (155, 100), (255, 55)];
const BI: [(usize, usize); 3] = [(165, 100), (265, 100), (365, 55)];   // insertion: order 0 on the middle and neighboring momenta is zero
const RAW: u8 = 255;
/// Dropping accuracy relative to the largest row of the block. 1e-7 is not enough: at p >= 14 S_D errs by 2e-3...7e-3 instead of 1e-4, while the memory is only 1-5 % less.
const LRTOL: f64 = 1e-9;
/// The same at p <= fine: the sum is divided by p^4. Replacing 1e-13 together with the faint threshold changes S_D on solutions by up to 8e-4 at p = 0.02 (measured only with nodal,lr).
const LRFINE: f64 = 1e-11;
fn lrtol() -> f64 { if crate::tables::is_exact() { LRFINE } else { LRTOL } }
/// Wave points with a smaller Y contribution (in fractions of p^4) do not enter the compressed tables. For the nodal set 1e-7 instead of 1e-8 changes S_D at p >= 0.02 by up to 3e-4.
fn faint() -> f64 { if W32 { 1e-7 } else if LR { 1e-12 } else { 1e-14 } }
/// The nodal set is almost without cancellations: single precision is enough for the factors at the common rows (except p <= fine), for the matrices at p > WIDE. Near small propagator denominators this is amplified; the check is QG_FINE=100 QG_WIDE=100, then everything is in double.
const W32: bool = LR && cfg!(feature = "nodal");
const WIDE: f64 = if W32 { 0.15 } else { 1e9 };
pub(crate) fn wide() -> f64 { static S: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_WIDE").map_or(WIDE, |v| v.parse().unwrap())) }
/// Ranks per point: 26 blocks and the common rank of the coefficients.
const RK: usize = 27;
/// Mark at the common rank: the point factors are in double precision (small p, where the sum is divided by p^4).
const WTWO: u8 = 128;
fn rank(rk: &[u8; RK]) -> usize { (rk[RK - 1] % WTWO) as usize }
/// Rows t (of m numbers) through a few common ones: t_i = sum over r c[r n + i] q_r, q orthonormal. Stop when the row remainders are less than tol of the largest. t is spoiled.
pub(crate) fn span(t: &mut [f64], m: usize, tol: f64) -> (Vec<f64>, Vec<f64>) {
    let nm = |v: &[f64]| dot8(v, v).sqrt(); let mut ns: Vec<f64> = t.chunks_exact(m).map(nm).collect(); let n = ns.len(); let top = ns.iter().copied().fold(0., f64::max); let (mut q, mut c) = (vec![], vec![]);
    loop {
        let (i, x) = ns.iter().copied().enumerate().fold((0, 0.), |a, b| if b.1 > a.1 { b } else { a }); if x <= tol * top || q.len() >= m * m.min(n) { return (q, c); }
        let mut e: Vec<f64> = t[i * m..(i + 1) * m].iter().map(|v| v / x).collect(); for q in q.chunks_exact(m) { let k = dot8(&e, q); axpy(-k, q, &mut e); } let k = 1. / nm(&e); for v in &mut e { *v *= k; }
        for (row, x) in t.chunks_exact_mut(m).zip(&mut ns) { let mut k = 0.; if *x > 0. { for _ in 0..2 { let q = dot8(row, &e); k += q; axpy(-q, &e, row); } *x = nm(row); } c.push(k); } q.extend(e);
    }
}
/// w - n rows of m numbers; in d: Q (r x m), then R over the rows of Q (r x n); RAW - the rows as they are, if that is shorter and they are at the functions themselves (own).
fn squeeze(w: &mut [f64], n: usize, m: usize, own: bool, d: &mut Vec<f64>) -> u8 {
    let raw = if own { w.to_vec() } else { vec![] }; let (q, c) = span(w, m, lrtol()); let r = q.len() / m; if own && r * (m + n) >= n * m { d.extend(raw); return RAW; } d.extend(q); d.extend(c); r as u8
}
/// Block length: h - how many times NB functions, k - common rank of the point.
fn size_of(r: u8, h: usize, m: usize, k: usize) -> usize { if r == RAW { h * NB * m } else { r as usize * (h * k + m) } }
/// Coefficients in the set functions are converted to coefficients in the common rows g and back.
#[inline(always)]
fn coef(g: &[f64], v: [&[f64]; 2]) -> [[f64; NB]; 2] { let mut o = [[0.; NB]; 2]; for (i, r) in g.chunks_exact(NB).enumerate() { for h in 0..2 { o[h][i] = dot8(r, v[h]); } } o }
#[inline(always)]
fn back(g: &[f64], u: &[f64], o: &mut [f64]) { for (r, u) in g.chunks_exact(NB).zip(u) { axpy(*u, r, o); } }
/// Nodal set: the functions and their differences are in double precision at any p. They have large weights, in ordinary precision S_D at p ~ 1 errs by 0.04 instead of 0.001; the build is 3 % longer.
fn precise<T>(f: impl FnOnce() -> T) -> T { let was = crate::tables::is_exact(); crate::tables::exact(was || W32); let v = f(); crate::tables::exact(was); v }
/// A point before packing: common rows A (1, u, w) and Y (w), compressed blocks (rank, h, m, squeeze numbers) for C and D, insertion at w.
struct Cut { o: Vec<f64>, bl: Vec<(u8, usize, usize, Vec<f64>)>, raw: Vec<f64> }
fn cut(r: &Rows) -> Cut {
    let (n, a, y) = (r.n, &r.a, &r.y); let ny = 1 + 2 * n; let mut o: Vec<f64> = a[..3 * LA].to_vec(); for k in 0..2 { o.extend(&y[k * ny * LY..k * ny * LY + LY]); } let mut bl = vec![];
    let mut put = |mut w: Vec<f64>, h: usize, m: usize| { let mut d = vec![]; let r = squeeze(&mut w, h * n, m, n == NB, &mut d); bl.push((r, h, m, d)); };
    for g in 0..2 { for (at, m) in BA { put((0..n).flat_map(|j| { let q = (3 + g * n + j) * LA + at; a[q..q + m].iter().copied() }).collect(), 1, m); } }
    for g in 0..2 { for (at, m) in BY { put((0..2 * n).flat_map(|j| { let q = ((j / n) * ny + 1 + g * n + j % n) * LY + at; y[q..q + m].iter().copied() }).collect(), 2, m); } }
    let v = &r.v; if !v.is_empty() { assert!(v.chunks(LA).all(|r| r[..165].iter().all(|x| *x == 0.))); for g in 0..2 { for (at, m) in BI { put((0..n).flat_map(|j| { let q = (1 + g * n + j) * LA + at; v[q..q + m].iter().copied() }).collect(), 1, m); } } }
    Cut { o, bl, raw: v.get(165..LA).map_or(vec![], |v| v.to_vec()) }
}
/// Common orthonormal function rows for all blocks of points c; block coefficients are replaced by factors at them. The accuracy is relative to the largest row of its own block. n - columns in the blocks, g - the columns themselves through the functions (empty means they are the functions).
fn joint(c: &mut [Cut], n: usize, g: &[f64]) -> Vec<f64> {
    let nm = |v: &[f64]| dot8(v, v).sqrt(); let (mut t, mut top) = (vec![], vec![]);
    for (r, h, m, d) in c.iter().flat_map(|c| &c.bl) { if *r != RAW { let c = &d[*r as usize * m..]; let q = c.chunks_exact(h * n).map(nm).fold(0., f64::max); t.extend(c.iter().map(|v| v / q)); top.resize(t.len() / n, q); } }
    let (q, w) = span(&mut t, n, lrtol()); let (k, l) = (q.len() / n, top.len()); assert!(k <= NB && k < WTWO as usize); let mut at = 0; for (r, h, m, d) in c.iter_mut().flat_map(|c| &mut c.bl) { if *r != RAW { let r = *r as usize; d.truncate(r * *m); for i in at..at + r * *h { d.extend((0..k).map(|q| w[q * l + i] * top[i])); } at += r * *h; } }
    if g.is_empty() { return q; } let mut o = vec![0.; k * NB]; for (o, q) in o.chunks_exact_mut(NB).zip(q.chunks_exact(n)) { for (q, g) in q.iter().zip(g.chunks_exact(NB)) { axpy(*q, g, o); } } o
}
/// A point after joint in the expanded layout without common function rows: 3 rows A (1, u, w), 2 rows Y (w), blocks A for C and D, blocks Y for C and D, insertion. k - number of common rows.
fn seal(c: Cut, k: usize) -> (Vec<f64>, [u8; RK]) {
    let mut o = c.o; let mut rk = [0u8; RK]; rk[RK - 1] = k as u8 + if W32 && !crate::tables::is_exact() { 0 } else { WTWO }; for (i, (r, _, _, d)) in c.bl.into_iter().enumerate() { if i == 20 { o.extend(&c.raw); } rk[i] = r; o.extend(d); } (o, rk)
}
#[inline(always)]
fn axpy(k: f64, x: &[f64], o: &mut [f64]) { for (o, x) in o.iter_mut().zip(x) { *o = x.mul_add(k, *o); } }
fn ylen(rk: &[u8; RK]) -> usize { (0..8).map(|i| size_of(rk[12 + i], 2, BY[i % 4].1, rank(rk))).sum() }
/// Scalar product with eight accumulators.
#[inline(always)]
pub(crate) fn dot8(a: &[f64], b: &[f64]) -> f64 { let mut s = [0f64; 8]; let (x, y) = (a.chunks_exact(8), b.chunks_exact(8)); let t: f64 = x.remainder().iter().zip(y.remainder()).map(|(a, b)| a * b).sum(); for (a, b) in x.zip(y) { for i in 0..8 { s[i] = a[i].mul_add(b[i], s[i]); } } s.iter().sum::<f64>() + t }
fn point_lr<const N: usize>(x: &[f64], rk: &[u8; RK], iv: Option<f64>, h: f64, c: &[Case], r: &mut [[f64; NW]; GR]) -> [bool; GR] {
    let mut a = [[0f64; LA]; N]; for n in 0..N { for i in 0..3 { axpy(c[n].a[i], &x[i * LA..(i + 1) * LA], &mut a[n]); } } let yw = &x[3 * LA..3 * LA + 2 * LY]; let mut at = 3 * LA + 2 * LY; let k = rank(rk); let gm = &x[at..at + k * NB]; at += k * NB; let gc: [_; N] = std::array::from_fn(|n| coef(gm, [&c[n].a[3..3 + NB], &c[n].a[3 + NB..3 + 2 * NB]]));
    for g in 0..2 { for (b, (o, m)) in BA.into_iter().enumerate() { let q = rk[g * 6 + b]; let l = size_of(q, 1, m, k); let v = &x[at..at + l]; at += l;
        for n in 0..N { let cf = &c[n].a[3 + g * NB..3 + (g + 1) * NB]; let o = &mut a[n][o..o + m]; if q == RAW { for (k, v) in cf.iter().zip(v.chunks_exact(m)) { axpy(*k, v, o); } } else { let (e, t) = v.split_at(q as usize * m); for (e, t) in e.chunks_exact(m).zip(t.chunks_exact(k.max(1))) { axpy(dot8(t, &gc[n][g][..k]), e, o); } } } } }
    if let Some(s) = iv { let mut at = at + ylen(rk); for n in 0..N { axpy(s * c[n].a[2], &x[at..at + LA - 165], &mut a[n][165..]); } at += LA - 165;
        for g in 0..2 { for (b, (o, m)) in BI.into_iter().enumerate() { let q = rk[20 + g * 3 + b]; let l = size_of(q, 1, m, k); let v = &x[at..at + l]; at += l;
            for n in 0..N { let cf = &c[n].a[3 + g * NB..3 + (g + 1) * NB]; let o = &mut a[n][o..o + m]; if q == RAW { for (k, v) in cf.iter().zip(v.chunks_exact(m)) { axpy(s * k, v, o); } } else { let (e, t) = v.split_at(q as usize * m); for (e, t) in e.chunks_exact(m).zip(t.chunks_exact(k.max(1))) { axpy(s * dot8(t, &gc[n][g][..k]), e, o); } } } } } }
    let mut q = [[0f64; PY]; GR]; let ok = unsafe { weights(std::array::from_fn(|n| &a[if n < N { n } else { 0 }]), &mut q) }; let mut t = [[0f64; 2 * NY]; N];
    for n in 0..N { for k in 0..2 { t[n][k * NY] = dot8(&yw[k * LY..(k + 1) * LY], &q[n][..LY]); } }
    for g in 0..2 { for (b, (o, m)) in BY.into_iter().enumerate() { let e = rk[12 + g * 4 + b]; let l = size_of(e, 2, m, k); let v = &x[at..at + l]; at += l;
        for n in 0..N { let w = &q[n][o..o + m]; let mut u = [0f64; 2 * NB]; if e == RAW { for (u, v) in u.iter_mut().zip(v.chunks_exact(m)) { *u = dot8(v, w); } } else { let (e, f) = v.split_at(e as usize * m); let mut z = [0f64; 2 * NB]; for (e, f) in e.chunks_exact(m).zip(f.chunks_exact(2 * k.max(1))) { axpy(dot8(e, w), f, &mut z); } for h in 0..2 { back(gm, &z[h * k..(h + 1) * k], &mut u[h * NB..(h + 1) * NB]); } } for k in 0..2 { for j in 0..NB { t[n][k * NY + 1 + g * NB + j] += u[k * NB + j]; } } } } }
    for n in 0..N { let y = &c[n].y; let mut b = 0.; for j in 0..NY { b += y[j] * t[n][j]; r[n][1 + j] = h * t[n][NY + j]; } r[n][0] = h * b; } ok
}
/// Numbers as bytes for saved tables.
trait Num: Copy {} impl Num for u8 {} impl Num for u16 {} impl Num for u32 {} impl Num for u64 {} impl Num for f32 {} impl Num for f64 {}
fn raw<T: Num>(v: &[T]) -> &[u8] { unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, std::mem::size_of_val(v)) } }
fn fill<T: Num>(h: &mut impl Read, v: &mut [T]) { h.read_exact(unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, std::mem::size_of_val(v)) }).expect("the saved table is truncated"); }
fn fill_ok<T: Num>(h: &mut impl Read, v: &mut [T]) -> Option<()> { h.read_exact(unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, std::mem::size_of_val(v)) }).ok() }
impl Wave {
    /// Whether a point with weight w and largest |Y| y is negligible.
    pub(crate) fn light(w: f64, y: f64, p: f64) -> bool { 0.5 * w.abs() * y < faint() * p.powi(4) }
/// Point i, expanded into a buffer.
    fn lr(&self, i: usize, x: &mut Vec<f64>) -> &[u8; RK] {
        let p = &self.ix[i]; let pt = [&self.pat[p.a as usize][..], &self.pat[p.y as usize][..]]; let (mut f, mut e) = (&self.f[p.f as usize..], &self.e[p.e as usize..]); x.clear(); let wide = self.f.is_empty();   // at small p everything in double precision: the sum is divided by p^4
        walk(&p.rk, self.r != 0., |n, m, o, w, two| { let at = x.len(); if w == 3 { x.extend_from_slice(&self.g[p.g as usize..][..n * m]); return; } if w == 2 { if two || wide { let (a, b) = e.split_at(n * m); x.extend_from_slice(a); e = b; } else { let (a, b) = f.split_at(n * m); x.extend(a.iter().map(|v| *v as f64)); f = b; } return; } x.resize(at + n * m, 0.);
            let q = pt[w as usize]; let (lo, hi) = (q.partition_point(|v| (*v as usize) < o), q.partition_point(|v| (*v as usize) < o + m)); let q = &q[lo..hi]; for r in x[at..].chunks_exact_mut(m) {
                if two || wide { let (a, b) = e.split_at(q.len()); for (j, v) in q.iter().zip(a) { r[*j as usize - o] = *v; } e = b; } else { let (a, b) = f.split_at(q.len()); for (j, v) in q.iter().zip(a) { r[*j as usize - o] = *v as f64; } f = b; } } }); &p.rk
    }
    fn at(&self, i: usize) -> &[f64; TP] { assert!(!LR, "compressed tables: only a real calculation at fixed s"); let p = self.d.as_ptr() as *const f64; assert!((i + 1) * TP <= self.d.len() * 8); unsafe { &*(p.add(i * TP) as *const [f64; TP]) } }
    /// Selection of points with noticeable weight and repacking into strips. Threshold: the contribution of a point to S is at most ~1e-10 (S = 240 T/p^4).
    fn lanes(x: &[f64], p: f64, d: &mut Vec<Line>) -> bool {
        let y = &x[1 + TA..]; if Wave::light(x[0], y.iter().fold(0f64, |a, b| a.max(b.abs())), p) { return false; }
        let mut o = [0f64; TP];
        for s in 0..LA / VL { for i in 0..NC { for l in 0..VL { o[(s * NC + i) * VL + l] = x[1 + i * LA + s * VL + l]; } } }
        for s in 0..PY / VL { for i in 0..2 * NY { for l in 0..VL { if s * VL + l < LY { o[TA + (s * 2 * NY + i) * VL + l] = y[i * LY + s * VL + l]; } } } }
        d.extend(o.chunks_exact(8).map(|c| Line(c.try_into().unwrap()))); true
    }
    /// Table of one p from raw kernels, without an intermediate file.
    fn build(f: &Path, p: f64, s: &Set, nt: usize) -> Wave {
        let keep = std::env::var("QG_CACHE").ok().filter(|_| LR && *kern::wave::GROW.read().unwrap() == [1.; 3] && kern::wave::PART.get() == [0, 1]).map(|d| PathBuf::from(d).join(format!("wave_{}_{:016x}.bin", pname(p), Wave::key(f, p, s, nt)))); if let Some(w) = keep.as_ref().and_then(|c| Wave::restore(c)) { let _ = File::options().append(true).open(keep.as_ref().unwrap()).and_then(|f| f.set_modified(std::time::SystemTime::now())); return w; }
        #[derive(Default)] struct Side { /** ghosts of order 2 */ v: f64, wt: Vec<f64>, d: Vec<Line>, ix: Vec<Pt>, f: Vec<f32>, e: Vec<f64> } type Part = (usize, [Side; 2], Vec<f64>);
        let t0 = Instant::now(); let pat = std::sync::Mutex::new(vec![]); let gen = made(f); let raw = if gen { vec![] } else { read(f) }; let mesh = if gen { (0..2).map(|w| kern::poly::mesh(p, w, 0.)).collect() } else { vec![] }; let kn = gen.then(|| kern::poly::Kern::get(nt));
        let n0 = if gen { [0, 1].map(|w: usize| mesh[w].x.len() * mesh[w].y.len()) } else { [int(raw[0]), int(raw[1])] }; let g = if gen { &[] } else { &raw[2..] }; assert!(gen || g.len() == (n0[0] + n0[1]) * GL, "size {}", f.display());
        let (next, tot) = (AtomicUsize::new(0), n0[0] + n0[1]); let ins = s.ins.iter().find(|v| v.0 == p).map(|v| &v.1); assert!(s.ins.is_empty() || ins.is_some()); let low: Vec<Low> = ins.iter().flat_map(|v| v.iter()).map(Low::new).collect();
        // without a file a portion is all directions of waves A and B at one q_x: points with the same |q_perp| have common momenta and function differences
        let nx = if gen { mesh[1].x.len() } else { 0 }; if gen { assert!(mesh[0].x.len() % nx == 0 && mesh[0].x.iter().enumerate().all(|(i, x)| x.1 == mesh[1].x[i % nx].1) && mesh[0].y == mesh[1].y); }
        let point = |rows: &[(usize, &[f64])], q: &mut Part, b: &mut (Rows, Vec<f64>)| {
            let same = [rows[0].1[1], rows[0].1[2], rows[0].1[3]]; if !LR { for (w, r) in rows { let e = row_ins(s, r, p * p, ins.map(|v| &v[*w]), &mut b.1, None); let o = &mut q.1[*w]; o.v += e[1]; if Wave::lanes(&b.1, p, &mut o.d) { o.wt.push(b.1[0]); } } return; }
            let t = Instant::now(); let ft = precise(|| Feat::new(s, same, p * p, &low)).span(); tick(5, t); let mut c: Vec<(usize, f64, Cut)> = vec![];
            for (w, r) in rows { debug_assert!(r[1..4] == same); let t = Instant::now(); let e = crate::tables::rows(s, r, &ft, low.get(*w).map(|l| (l, *w)), &mut b.0, &|y| Wave::light(r[0], y, p)); tick(2, t); q.1[*w].v += e[1]; if b.0.a.is_empty() { continue; } let t = Instant::now(); c.push((*w, r[0], cut(&b.0))); tick(3, t); }
            if c.is_empty() { return; } let t = Instant::now(); let (mut id, mut cs): (Vec<_>, Vec<_>) = c.into_iter().map(|(w, h, c)| ((w, h), c)).unzip(); let g = joint(&mut cs, ft.n, &ft.g); let (at, k) = (q.2.len() as u32, g.len() / NB); q.2.extend(g); tick(3, t);
            let t = Instant::now(); for ((w, h), c) in id.drain(..).zip(cs) { let (x, rk) = seal(c, k); let o = &mut q.1[w]; o.ix.push(Pt { g: at, ..shrink(&x, rk, ins.is_some(), crate::tables::is_exact() && p <= wide(), &pat, &mut o.f, &mut o.e) }); o.wt.push(h); } tick(4, t);
        };
        let mut part: Vec<Part> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..nt).map(|_| sc.spawn(|| { let _keep = crate::pool::Keep::new(); crate::tables::exact(p <= fine()); let mut r: Vec<Part> = vec![]; let mut b = (Rows::default(), vec![0f64; if LR { 0 } else { ST }]);
                let dirs: Vec<(usize, usize)> = if gen { (0..2).flat_map(|w| (0..mesh[w].x.len() / nx).map(move |d| (w, d))).collect() } else { vec![] }; let mut ln: Vec<kern::poly::Line> = dirs.iter().map(|_| Default::default()).collect(); let mut pt = vec![vec![0f64; GL]; dirs.len()];
                loop {
                    let a = next.fetch_add(1, Ordering::Relaxed); let mut q: Part = (a, Default::default(), vec![]);
                    if gen { if a >= nx { return r; }
                        let t = Instant::now(); let wx: Vec<f64> = dirs.iter().zip(&mut ln).map(|((w, d), ln)| { let l = &mesh[*w].x[d * nx + a]; kn.unwrap().line(l.0, l.1, p, ln); l.2 }).collect(); tick(1, t);
                        for (y, wy) in &mesh[0].y { let h = ln[0].head(*y); if idle(s, &[0., h[0], h[1], h[2]]) { continue; } let t = Instant::now(); for ((ln, pt), wx) in ln.iter().zip(&mut pt).zip(&wx) { ln.at(*y, wx * wy, pt); } tick(0, t); let rows: Vec<(usize, &[f64])> = dirs.iter().zip(&pt).map(|(d, p)| (d.0, &p[..])).collect(); point(&rows, &mut q, &mut b); }
                    } else { if a * CH >= tot { return r; } for i in a * CH..(a * CH + CH).min(tot) { let x = &g[i * GL..(i + 1) * GL]; if !idle(s, x) { point(&[((i >= n0[0]) as usize, x)], &mut q, &mut b); } } }
                    r.push(q);
                } })).collect();
            h.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });
        drop(raw); part.sort_by_key(|x| x.0); let len = |f: &dyn Fn(&Side) -> usize| part.iter().flat_map(|x| &x.1).map(f).sum::<usize>();
        let mut w = Wave { n: [0; 2], v: [0.; 2], wt: Vec::with_capacity(len(&|x| x.wt.len())), d: Vec::with_capacity(len(&|x| x.d.len())), ix: Vec::with_capacity(len(&|x| x.ix.len())), f: Vec::with_capacity(len(&|x| x.f.len())), e: Vec::with_capacity(len(&|x| x.e.len())), g: Vec::with_capacity(part.iter().map(|x| x.2.len()).sum()), pat: pat.into_inner().unwrap(), r: if s.ins.is_empty() { 0. } else { 1. } };
        let at: Vec<u32> = part.iter_mut().map(|x| { let a = u32::try_from(w.g.len()).unwrap(); w.g.extend(std::mem::take(&mut x.2)); a }).collect();
        for j in 0..2 { for (x, g) in part.iter_mut().zip(&at) { let x = std::mem::take(&mut x.1[j]); let (lf, le) = (u32::try_from(w.f.len()).unwrap(), u32::try_from(w.e.len()).unwrap()); w.ix.extend(x.ix.into_iter().map(|p| Pt { f: p.f + lf, e: p.e + le, g: p.g + g, ..p })); w.f.extend(x.f); w.e.extend(x.e); w.n[j] += x.wt.len(); w.v[j] += x.v; w.wt.extend(x.wt); w.d.extend_from_slice(&x.d); } }
        if timing() { let u = SPENT.each_ref().map(|x| x.swap(0, Ordering::Relaxed) as f64 / 1e9); eprintln!("p {p}: {:.1} s on {nt} threads, points {} of {tot}; s per thread: point {:.1}, line {:.1}, differences {:.1}, row {:.1}, compression {:.1}, packing {:.1}", t0.elapsed().as_secs_f64(), w.wt.len(), u[0] / nt as f64, u[1] / nt as f64, u[5] / nt as f64, u[2] / nt as f64, u[3] / nt as f64, u[4] / nt as f64); }
        if let Some(c) = keep { w.store(&c); } w
    }
    /// Fingerprint of everything a finished table depends on: raw kernels (size and write time), p, nodes and kind of functions, regulator, insertion, tolerances; without files - kernel coefficients. When editing rows, Feat, Low, precise, span, cut, squeeze, joint, seal or shrink raise the version number.
    fn key(f: &Path, p: f64, s: &Set, nt: usize) -> u64 {
        const VERSION: u64 = 8; let mut v = vec![VERSION, NB as u64, ST as u64, GL as u64, LRTOL.to_bits(), LRFINE.to_bits(), faint().to_bits(), W32 as u64, wide().to_bits(), p.to_bits(), (p <= fine()) as u64]; if crate::tables::graded() { v.push(1); } if made(f) { v.push(kern::poly::Kern::get(nt).mark()); for w in 0..2 { let m = kern::poly::mesh(p, w, 0.); for (_, x, w) in &m.x { v.extend([x.to_bits(), w.to_bits()]); } for (y, w) in &m.y { v.extend([y.to_bits(), w.to_bits()]); } } } else { let m = std::fs::metadata(f).unwrap_or_else(|e| panic!("{}: {e}", f.display())); v.extend([m.len(), m.modified().unwrap().duration_since(std::time::UNIX_EPOCH).unwrap().as_nanos() as u64]); }
        s.mark(p, &mut v); v.iter().flat_map(|x| x.to_le_bytes()).fold(0xcbf29ce484222325, |h, b| (h ^ b as u64).wrapping_mul(0x100000001b3))
    }
    fn store(&self, f: &Path) {
        let n = 88 + 8 * (self.wt.len() + self.e.len() + self.g.len() + self.pat.len()) + (16 + RK) * self.ix.len() + 4 * self.f.len() + 2 * self.pat.iter().map(|p| p.len()).sum::<usize>(); if !room(f.parent().unwrap(), n as f64, keep_gb()) { return; }
        let t = f.with_extension(format!("tmp{}", std::process::id())); let r = self.write(&t).and_then(|_| std::fs::rename(&t, f)); if let Err(e) = r { eprintln!("{}: {e}; table not saved, the calculation goes on", f.display()); let _ = std::fs::remove_file(&t); }
    }
    fn write(&self, t: &Path) -> std::io::Result<()> {
        std::fs::create_dir_all(t.parent().unwrap())?; let mut o = std::io::BufWriter::with_capacity(1 << 22, File::create(t)?);
        let head = [self.n[0], self.n[1], self.wt.len(), self.ix.len(), self.f.len(), self.e.len(), self.pat.len(), self.g.len()].map(|x| x as u64); let mut n = |b: &[u8]| std::io::Write::write_all(&mut o, b);
        assert!(self.d.is_empty()); n(raw(&head))?; n(raw(&[self.v[0], self.v[1], self.r]))?; n(raw(&self.wt))?; for p in &self.ix { n(raw(&[p.f, p.e, p.g]))?; n(raw(&[p.a, p.y]))?; n(&p.rk)?; } n(raw(&self.f))?; n(raw(&self.e))?; n(raw(&self.g))?; for p in &self.pat { n(raw(&[p.len() as u64]))?; n(raw(p))?; }
        o.into_inner().map_err(|e| e.into_error())?; Ok(())
    }
    /// Insertion factor for compressed storage.
    pub fn scale(&mut self, k: f64) { self.r *= k; }
    /// None - the file is absent or truncated: the table will be built anew.
    fn restore(f: &Path) -> Option<Wave> {
        let len = std::fs::metadata(f).ok()?.len(); let mut hd = [0u64; 8]; if len < 88 { return None; } fill_ok(&mut File::open(f).ok()?, &mut hd)?; let need = |k: usize, b: u64| hd[k].checked_mul(b); let sum = [(2, 8), (3, 16 + RK as u64), (4, 4), (5, 8), (6, 8), (7, 8)].into_iter().try_fold(88u64, |s, (k, b)| s.checked_add(need(k, b)?))?; if sum > len || len - sum > 2 * hd[6].saturating_mul(LA as u64) { eprintln!("{}: file is corrupted, the table is built anew", f.display()); return None; }
        let mut h = std::io::BufReader::with_capacity(1 << 22, File::open(f).ok()?); let mut hd = [0u64; 8]; let mut v = [0f64; 3]; fill_ok(&mut h, &mut hd)?; fill_ok(&mut h, &mut v)?; let n = hd.map(|x| x as usize);
        let mut w = Wave { n: [n[0], n[1]], v: [v[0], v[1]], wt: vec![0.; n[2]], d: vec![], ix: Vec::with_capacity(n[3]), f: vec![0.; n[4]], e: vec![0.; n[5]], g: vec![0.; n[7]], pat: vec![], r: v[2] };
        fill_ok(&mut h, &mut w.wt)?; for _ in 0..n[3] { let (mut a, mut b, mut rk) = ([0u32; 3], [0u16; 2], [0u8; RK]); fill_ok(&mut h, &mut a)?; fill_ok(&mut h, &mut b)?; fill_ok(&mut h, &mut rk)?; w.ix.push(Pt { f: a[0], e: a[1], g: a[2], a: b[0], y: b[1], rk }); }
        fill_ok(&mut h, &mut w.f)?; fill_ok(&mut h, &mut w.e)?; fill_ok(&mut h, &mut w.g)?; for _ in 0..n[6] { let mut l = [0u64; 1]; fill_ok(&mut h, &mut l)?; if l[0] > LA as u64 { return None; } let mut p = vec![0u16; l[0] as usize]; fill_ok(&mut h, &mut p)?; w.pat.push(p); }
        (h.read(&mut [0u8; 1]).ok()? == 0).then_some(w)
    }
    /// Reading a table in the other file format, without the header of this program: needed only for verification.
    fn new(f: &Path, p: f64) -> Wave {
        let mut h = std::io::BufReader::with_capacity(1 << 20, File::open(f).unwrap_or_else(|e| panic!("{}: {e}", f.display())));
        let mut get = |v: &mut [f64]| h.read_exact(unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, v.len() * 8) }).unwrap();
        let mut hd = [0f64; 6]; get(&mut hd);
        let n0 = [int(hd[0]), int(hd[1])];
        assert_eq!(std::fs::metadata(f).unwrap().len() as usize, 8 * (6 + (n0[0] + n0[1]) * ST), "table size p = {p}");
        let (mut n, mut wt, mut d, mut x) = ([0; 2], vec![], Vec::with_capacity((n0[0] + n0[1]) * TP / 8), vec![0f64; ST]);
        for j in 0..2 { for _ in 0..n0[j] {
            get(&mut x);
            if Wave::lanes(&x, p, &mut d) { wt.push(x[0]); n[j] += 1; }
        } }
        Wave { n, v: [hd[3], hd[5]], wt, d, ix: vec![], f: vec![], e: vec![], g: vec![], pat: vec![], r: 0. }
    }
}
struct Grp { m: usize, n: usize, at: usize }
struct Sph { k: usize, i: usize, v: f64, g: Vec<Grp>, /** rows of functions and regulators of the sphere (LR) */ f: [usize; 2], y: [usize; 2] }
struct Var { run: Vec<(u32, u32)>, d: Vec<f64>, r: f64 }
impl Var {
    /// Places where table a differs from b: segments and a - b. Row numbers and sizes lie in the same table as integers; if they differ, the difference cannot be added - it is not an insertion but different tables.
    fn of(a: &[f64], b: &[f64]) -> Var {
        assert_eq!(a.len(), b.len()); u32::try_from(a.len()).expect("sphere table is longer than 2^32 numbers"); let n = a.iter().zip(b).filter(|(a, b)| a.to_bits() != b.to_bits()).count(); let (mut run, mut d): (Vec<(u32, u32)>, _) = (vec![], Vec::with_capacity(n));
        for (i, (a, b)) in a.iter().zip(b).enumerate() { if a.to_bits() != b.to_bits() { assert!([a, b].iter().all(|x| **x == 0. || x.to_bits() >> 32 != 0), "sphere tables with and without insertion are organized differently: place {i}"); match run.last_mut() { Some(q) if (q.0 + q.1) as usize == i => q.1 += 1, _ => run.push((i as u32, 1)) } d.push(a - b); } } run.shrink_to_fit(); Var { run, d, r: 1. }
    }
}
pub struct Engine { pub waves: Vec<Wave>, /** loops by formulas instead of wave tables (QG_QUICK); the tables are then empty */ pub fast: Option<crate::quick::Fast>, sph: Vec<Sph>, sd: Vec<f64>, jobs: Vec<Job>, pub threads: usize, /** common passes for several tasks (many) */ pub hub: Option<crate::many::Hub<Ask, Ans>>, /** parametrization: additions that are absent on the spheres */ pub par: Option<Par>, /** M_F and M_U by formula instead of spheres (mf): the sphere tables are then empty, there is no S(0) from the spheres, QG_ZERO is needed */ pub full: Option<crate::mf::Full>, /** nodes near zero for the condition S_C(0) = 0 (logs), full is needed */ pub near: Option<crate::logs::Prep>, /** regulator and gauge for eps, only at QG_ZERO=reg */ pub soft: Option<(f64, f64)>, /** sphere places depending on the insertion: segments, values without insertion, insertion; factor */ var: Option<Var> }
/// M_F from the insertion -c w R: 3 c w sum_i int z dz kappa'_i/kappa_i^2 (6 modes); m0 - additions to M_C(0) and M_D(0), set from outside.
pub struct Par { pub c: f64, pub m0: [f64; 2], /** scalar coefficients at w and C: at b = -999 they are 0.6 % larger than the limiting -0.5 and -1.5, and with the limiting ones M_F erred by 0.006 at s = 0.01 */ pub(crate) sc: [f64; 2], nd: Vec<(f64, f64, [f64; 1 + NB], [f64; 1 + NB], [f64; 1 + NB])> }
impl Par {
    /// Nodes q = sqrt(z), weights q dq -> z dz; functions: 1 and phi_j; K(P), K' and rho.
    pub fn new(c: f64, s: &Set, gl: &[(f64, f64)]) -> Par {
        let kf = |z: f64| -> ([f64; 1 + NB], [f64; 1 + NB]) { let (f, d) = (phi(z), dphi(z)); (std::array::from_fn(|j| if j == 0 { z } else { f[j - 1] * z * z }), std::array::from_fn(|j| if j == 0 { 1. } else { d[j - 1] * z * z + 2. * f[j - 1] * z })) };
        Par { c, m0: [0.; 2], sc: s.scalar(), nd: gl.iter().map(|(x, w)| { let z = x * x; let [p, pp] = s.reg(z); let ((kz, dz), (kp, dp)) = (kf(z), kf(p)); let rho: [f64; 1 + NB] = std::array::from_fn(|j| kp[j] - kz[j]); (z, w * 2. * x * z, kp, std::array::from_fn(|j| 4. * rho[j] - 2. * z * (dp[j] * pp - dz[j])), rho) }).collect() }
    }
    fn mf(&self, c: &Case) -> [f64; NW] {
        let mut o = [0.; NW]; let k = 3. * self.c * c.a[2];
        for (_, w, kp, kd, rho) in &self.nd { for (n, cw, cf, at) in [(5., 1., 1., 2 + NB), (1., self.sc[0], self.sc[1], 2)] {
            let f = |v: &[f64; 1 + NB]| cw * c.a[2] * v[0] + cf * (0..NB).map(|j| c.a[at + 1 + j] * v[1 + j]).sum::<f64>();
            let g = k * w * n / (f(kp) - c.a[1]).powi(2); o[0] += g * f(kd); o[1] += g * cw * rho[0]; for j in 0..NB { o[at + j] += g * cf * rho[1 + j]; }
        } } o
    }
}
/// Request to the engine: real couplings (waves, spheres) or complex.
pub enum Ask { Re(Vec<Case>, bool, bool), Cx(Vec<cx::Zc>), /** with derivatives */ Grad(Case, bool, bool) }
pub enum Ans { Re(Vec<Out>), Cx(Vec<[Out; 2]>), Grad(Box<Slope>) }
#[derive(Clone, Copy)]
enum Job { W(usize, usize, usize, usize), S(usize, usize, usize, usize) }

pub fn read(p: &Path) -> Vec<f64> {                                  // integers in the file are the same 8 bytes
    let mut f = File::open(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    let n = f.metadata().unwrap().len() as usize / 8;
    let mut v = vec![0f64; n];
    let b = unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, n * 8) };
    f.read_exact(b).unwrap(); v
}
/// Limit of the finished tables folder (QG_CACHE_GB, default 12), bytes.
fn keep_gb() -> f64 { static S: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_CACHE_GB").map_or(12., |v| v.parse::<f64>().expect("QG_CACHE_GB - number of gigabytes")) * 1e9) }
/// Whether this table file is ours: wave_<p>_<16 hexadecimal digits>.bin. Tables of the other format are called wave_<p>.bin and are not touched.
fn ours(n: &str) -> bool { n.strip_prefix("wave_").and_then(|n| n.strip_suffix(".bin")).and_then(|n| n.rsplit_once('_')).is_some_and(|(p, h)| p.parse::<f64>().is_ok() && h.len() == 16 && h.bytes().all(|c| c.is_ascii_hexdigit())) }
/// A day in seconds; an unfinished file lives that long, and a table that was not read lives seven days.
const DAY: u64 = 86400;
/// Whether folder d has room for n bytes under the limit top. Only own tables not read for seven days are deleted, starting from the oldest; if it is still tight, the new one is not written: otherwise sets that together exceed the limit would erase each other in turn.
fn room(d: &Path, n: f64, top: f64) -> bool {
    let mut v = vec![]; for e in std::fs::read_dir(d).into_iter().flatten().flatten() { let name = e.file_name(); let name = name.to_string_lossy(); let Ok(m) = e.metadata() else { continue }; let age = m.modified().ok().and_then(|t| t.elapsed().ok()).map_or(0, |a| a.as_secs());
        if name.split_once(".tmp").is_some_and(|(a, b)| ours(&format!("{a}.bin")) && b.bytes().all(|c| c.is_ascii_digit())) { if age > DAY { let _ = std::fs::remove_file(e.path()); } } else if ours(&name) { v.push((age, m.len() as f64, e.path())); } }
    let mut s = n + v.iter().map(|x| x.1).sum::<f64>(); v.sort_by_key(|x| std::cmp::Reverse(x.0));
    for (age, n, p) in v { if s <= top || age <= 7 * DAY { break; } if std::fs::remove_file(p).is_ok() { s -= n; } } s <= top
}
/// QG_TIME=1: where the table build time goes (ns over all threads).
static SPENT: [std::sync::atomic::AtomicU64; 6] = [const { std::sync::atomic::AtomicU64::new(0) }; 6];
fn timing() -> bool { static T: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *T.get_or_init(|| std::env::var("QG_TIME").is_ok()) }
fn tick(i: usize, t: Instant) { if timing() { SPENT[i].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed); } }
/// Kernel folder "gen" (--raw gen) - there are no files, wave kernels are taken from polynomials (kern::poly), sphere kernels are computed in place.
fn made(f: &Path) -> bool { f.parent().is_some_and(|d| d.as_os_str() == "gen") }
/// Sphere kernels: from file f, and at raw = "gen" computed (at QG_ZERO=reg without S^3: S(0) there is taken from the waves, and the room goes to smaller curvatures, on which M_F depends); c - insertion coefficient, xs - curvature factor with which the constants were assembled.
pub fn balls(raw: &Path, f: &Path, b: f64, c: f64, xs: f64, threads: usize) -> Vec<f64> { if raw.as_os_str() == "gen" { kern::sphere::data_of(b, &[c], xs, kern::sphere::NQ, threads, !crate::flow::regular()).0.remove(0) } else { let v = read(f); agree(&v, f, b, c, xs, threads); v } }
/// The sphere file does not record at which curvatures it was computed: it is checked against the direct calculation (fractions of a second). The number of points also depends on the curvatures.
pub fn agree(v: &[f64], f: &Path, b: f64, c: f64, xs: f64, threads: usize) {
    let q = kern::sphere::data(b, &[c], xs, kern::sphere::NQ, threads).0.remove(0); assert!(q.len() == v.len(), "{}: computed with a different curvature factor (needed {xs}: QG_XS, line XS) or with a different --nq; --raw gen is more reliable", f.display());
    let top = q.iter().filter(|x| x.abs() > 1e-300 && x.is_finite()).fold(0f64, |a, x| a.max(x.abs())); let bad = v.iter().zip(&q).map(|(x, y)| (x - y).abs()).fold(0f64, f64::max); assert!(bad < 1e-6 * top, "{}: computed not with the curvature factor {xs} (QG_XS, line XS) or not with c = {c}", f.display());
}
/// Up to which p the nodal functions are computed in double precision (QG_FINE): the sum is divided by p^4, and round-off, amplified by the transition to the nodal set, is visible at small p.
pub(crate) fn fine() -> f64 { static S: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_FINE").map_or(0.55, |v| v.parse().unwrap())) }
/// The point is known to be negligible: the regulator exp(-z^2) is small at all three momenta (exp(-45) ~ 3e-20, at the edge of the working grid kern::wave at least 4e-19; the extended GROW is cut by this). No row is built for it.
fn idle(s: &Set, x: &[f64]) -> bool { s.gauss() && x[1..4].iter().all(|z| *z > 45f64.sqrt()) }
fn int(x: f64) -> usize { x.to_bits() as usize }

/// Name of the number p in files - as Python prints it.
pub fn pname(p: f64) -> String { if p.fract() == 0. { format!("{p:.1}") } else { format!("{p}") } }
/// Sphere tables from their kernels. Computed before the waves: their temporary memory does not lie on top of the waves.
fn packed(s: &Set, sph: &[f64], threads: usize) -> Vec<f64> { let t = Instant::now(); let sd = spheres(s, sph, threads); if timing() { eprintln!("sphere tables: {:.1} s, {:.2} GB, kernels {:.2} GB", t.elapsed().as_secs_f64(), sd.len() as f64 * 8e-9, sph.len() as f64 * 8e-9); } sd }
impl Engine {
    /// Tables from the raw kernels: waves one by one (each by all threads), then the spheres.
    pub fn build(raw: &Path, k: &crate::flow::Const, s: &Set, threads: usize) -> Engine { k.settings(raw); let b = k.g("B")[0]; let sd = packed(s, &balls(raw, &raw.join(format!("sph_{b:.0}.bin")), b, 0., k.xs(), threads), threads); Engine::join(raw, k.g("PS"), s, sd, threads) }   // sphere kernels (up to 3 GB) are freed before the waves are built
    /// The same with given sphere kernels.
    pub fn with(raw: &Path, ps: &[f64], s: &Set, sph: &[f64], threads: usize) -> Engine { Engine::join(raw, ps, s, packed(s, sph, threads), threads) }
    /// sd - finished sphere tables.
    fn join(raw: &Path, ps: &[f64], s: &Set, sd: Vec<f64>, threads: usize) -> Engine {
        assert!(crate::tables::sat() == 0., "QG_SAT: differences beyond the last node are taken from the unsaturated function, the tables would be wrong"); let skip = crate::far::skip(); let quick = crate::quick::dens();   // far nodes are computed by formula (far), their tables are not built
        let waves = ps.iter().map(|p| if quick.is_some() || p * p >= skip { Wave { n: [0; 2], v: [0.; 2], wt: vec![], d: vec![], ix: vec![], f: vec![], e: vec![], g: vec![], pat: vec![], r: 1. } } else { Wave::build(&raw.join(format!("geom_{}.bin", pname(*p))), *p, s, threads) }).collect();
        let mut e = Engine::new(waves, sd, threads); e.soft = crate::flow::regular().then(|| s.soft()); if let (Some(d), false) = (quick, ps.is_empty()) { assert!(crate::flow::regular(), "QG_QUICK needs QG_ZERO=reg1"); e.fast = Some(crate::quick::Fast::new(s.soft().0, ps, skip, d, threads)); } e
    }
    pub fn load(dir: &Path, ps: &[f64], threads: usize) -> Engine {
        let waves: Vec<Wave> = std::thread::scope(|s| {
            let h: Vec<_> = ps.iter().map(|p| s.spawn(move || Wave::new(&dir.join(format!("wave_{}.bin", pname(*p))), *p))).collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        Engine::new(waves, read(&dir.join("sphere.bin")), threads)
    }
    fn new(waves: Vec<Wave>, sd: Vec<f64>, threads: usize) -> Engine {
        let (mut o, mut sph) = (0, vec![]);
        while o < sd.len() {
            let (k, i, ng, v) = (int(sd[o]), int(sd[o + 1]), int(sd[o + 2]), sd[o + 3]);
            o += 4; let (mut f, mut y) = ([o; 2], [o; 2]); if LR { let (a, b) = (o + 2, o + 2 + int(sd[o]) * NB); f = [a, b]; y = [b, b + int(sd[o + 1]) * YL]; o = y[1]; }
            let mut g = vec![];
            for _ in 0..ng { let (m, n) = (int(sd[o]), int(sd[o + 1])); g.push(Grp { m, n, at: o + 2 }); o += 2 + n * sst(m); }
            sph.push(Sph { k, i, v, g, f, y });
        }
        let mut jobs = vec![];
        for (p, w) in waves.iter().enumerate() { for j in 0..2 { for a in (0..w.n[j]).step_by(CH) { jobs.push(Job::W(p, j, a, (a + CH).min(w.n[j]))); } } }
        for (q, s) in sph.iter().enumerate() { for (j, g) in s.g.iter().enumerate() { for a in (0..g.n).step_by(128) { jobs.push(Job::S(q, j, a, (a + 128).min(g.n))); } } }
        Engine { waves, fast: None, sph, sd, jobs, threads, hub: None, par: None, full: None, near: None, soft: None, var: None }
    }
    fn pool(&self, q: usize) -> Pool<'_> { let s = &self.sph[q]; Pool { f: &self.sd[s.f[0]..s.f[1]], y: &self.sd[s.y[0]..s.y[1]] } }
    /// Wave table of one momentum p from another folder in place of all former ones (grid comparison).
    pub fn swap(&mut self, raw: &Path, p: f64, s: &Set) { self.waves = vec![]; self.waves = vec![Wave::build(&raw.join(format!("geom_{}.bin", pname(p))), p, s, self.threads)]; self.jobs.retain(|j| matches!(j, Job::S(..))); let w = &self.waves[0]; for j in 0..2 { for a in (0..w.n[j]).step_by(CH) { self.jobs.push(Job::W(0, j, a, (a + CH).min(w.n[j]))); } } }
    /// Engine with insertion, ready for rescale without a base one: the sphere table without insertion (s0, sph0) is needed only for the places of difference and is freed at once, the waves are built last.
    pub fn with_base(raw: &Path, ps: &[f64], s: &Set, sph: Vec<f64>, s0: &Set, sph0: Vec<f64>, threads: usize) -> Engine {
        let sd = spheres(s, &sph, threads); drop(sph); let base = spheres(s0, &sph0, threads); drop(sph0); let var = Var::of(&sd, &base); drop(base);
        let mut e = Engine::with(raw, ps, s, &[], threads); let w = std::mem::take(&mut e.waves); let (soft, fast) = (e.soft, e.fast.take()); let mut e = Engine::new(w, sd, threads); (e.soft, e.fast) = (soft, fast); e.var = Some(var); e
    }
    /// Wave and sphere tables are linear in the insertion: self = base + r (self - base). The base is not stored, so round-off accumulates over steps: after returning to the former r the numbers differ in the last digits, and S_D(0) by up to 1e-4 (the sphere fit amplifies).
    pub fn rescale(&mut self, base: &Engine, r: f64) { let ratio = r; if LR { for w in &mut self.waves { w.r *= r; } } else { for (w, b) in self.waves.iter_mut().zip(&base.waves) { assert_eq!(w.d.len(), b.d.len()); let n = w.d.len().div_ceil(self.threads); std::thread::scope(|sc| for (x, y) in w.d.chunks_mut(n).zip(b.d.chunks(n)) { sc.spawn(move || for (x, y) in x.iter_mut().zip(y) { for (x, y) in x.0.iter_mut().zip(&y.0) { *x = y + r * (*x - y); } }); }); }
        }
        if self.var.is_none() { self.var = Some(Var::of(&self.sd, &base.sd)); } let (sd, v) = (&mut self.sd, self.var.as_mut().unwrap()); let was = v.r; v.r *= r; let r = v.r - was;   // the base is not stored: x = base + r d, so x changes by (r - former r) d
        let n = v.d.len().div_ceil(self.threads).max(1); std::thread::scope(|sc| { let (mut x, mut at, mut k, mut i) = (&mut sd[..], 0, 0, 0); while i < v.run.len() {
            let (i0, k0) = (i, k); while i < v.run.len() && k - k0 < n { k += v.run[i].1 as usize; i += 1; } let end = (v.run[i - 1].0 + v.run[i - 1].1) as usize; let (a, b) = std::mem::take(&mut x).split_at_mut(end - at); x = b; let (run, d, o) = (&v.run[i0..i], &v.d[k0..k], at); at = end;
            sc.spawn(move || { let mut k = 0; for (p, l) in run { let (p, l) = (*p as usize, *l as usize); for (x, d) in a[p - o..p - o + l].iter_mut().zip(&d[k..k + l]) { *x += r * d; } k += l; } }); } });
        if let Some(p) = &mut self.par { p.c *= ratio; } if let Some(p) = &mut self.full { p.c *= ratio; }
    }
    /// Wave points, numbers per point, mean block ranks, GB of spheres.
    pub fn stat(&self) -> String { let n: usize = self.waves.iter().map(|w| w.wt.len()).sum(); let b: usize = self.waves.iter().map(|w| w.d.len() * 64 + w.f.len() * 4 + (w.e.len() + w.g.len()) * 8).sum(); let rk: Vec<String> = (0..RK).map(|i| format!("{:.1}", self.waves.iter().flat_map(|w| w.ix.iter()).map(|x| (x.rk[i] % if i == RK - 1 { WTWO } else { u8::MAX }) as f64).sum::<f64>() / n as f64)).collect(); format!("points {n}, bytes per point {}, spheres {:.2} GB, ranks {}", b / n, self.sd.len() as f64 * 8e-9, rk.join(" ")) }
    pub fn bytes(&self) -> usize { 8 * self.sd.len() + self.var.as_ref().map_or(0, |v| 8 * (v.d.len() + v.run.len())) + self.waves.iter().map(|w| w.d.len() * 64 + w.f.len() * 4 + (w.e.len() + w.g.len()) * 8 + w.ix.len() * std::mem::size_of::<Pt>()).sum::<usize>() }
    /// Insertion factor (1 - s) / 2 for the formulas.
    pub fn inset(&self) -> f64 { self.full.as_ref().expect("QG_QUICK without the M_F formula").c }
    pub fn eval(&self, cs: &[Case]) -> Vec<Out> { self.eval_part(cs, true, true) }
    pub fn eval_part(&self, cs: &[Case], wv: bool, sp: bool) -> Vec<Out> {
        let mut o = match self.hub.as_ref().filter(|_| !cs.is_empty()) { None => self.pass(cs, wv, sp), Some(h) => match h.submit(Ask::Re(cs.to_vec(), wv, sp), |q| self.passes(q)) { Ans::Re(o) => o, _ => unreachable!() } };
        if let Some(p) = &self.par { for (o, c) in o.iter_mut().zip(cs) { o.x[0] = p.mf(c); o.x[1][0] = p.m0[0]; o.x[2][0] = p.m0[1]; } } if let Some(f) = self.full.as_ref().filter(|_| sp) { for (o, c) in o.iter_mut().zip(cs) { let (v, _, ok) = f.eval(&c.a[1..]); o.x[0] = v[0]; o.x[3] = v[1]; o.ok &= ok; } } for (o, c) in o.iter_mut().zip(cs) { o.eps = self.eps(c); o.near = self.near(c, o.eps); o.ok &= self.inside(o.eps); } o
    }
    /// The condition QG_ZERO=reg is written for eps > 0; otherwise the singular point is inside the region and the state is not valid. QG_ZERO=reg0 takes both signs.
    pub fn inside(&self, eps: f64) -> bool { self.soft.is_none() || eps > 0. || crate::flow::plain() }
    pub fn near(&self, c: &Case, eps: f64) -> Option<crate::logs::Near> { let p = self.near.as_ref()?; let x = &c.a[1..]; Some(p.near(&p.logs(self.full.as_ref().expect("QG_ZERO=reg1 without the M_F formula").c, x, eps), x)) }
    /// Shift of the singular point for the state; 0 if it is not needed.
    pub fn eps(&self, c: &Case) -> f64 { self.eps_grad(c).map_or(0., |v| v.0) }
    /// The same with derivatives in u (already with the factor s), w and the coefficients C and D.
    pub fn eps_grad(&self, c: &Case) -> Option<(f64, Vec<f64>)> { self.soft.map(|(a, b)| crate::asym::shift(a, b, c.a[1], c.a[2], &c.a[3..3 + NB], &c.a[3 + NB..3 + 2 * NB])) }
    pub fn ceval(&self, cs: &[cx::Zc]) -> Vec<[Out; 2]> {
        let Some(h) = self.hub.as_ref().filter(|_| !cs.is_empty()) else { return self.cpass(cs); };
        match h.submit(Ask::Cx(cs.to_vec()), |q| self.passes(q)) { Ans::Cx(o) => o, _ => unreachable!() }
    }
    /// Collected requests: those of the same kind in one pass.
    fn passes(&self, q: Vec<Ask>) -> Vec<Ans> {
        let mut o: Vec<Option<Ans>> = q.iter().map(|_| None).collect();
        for f in [(true, true), (true, false), (false, true)] {
            let (at, g): (Vec<usize>, Vec<Case>) = q.iter().enumerate().filter_map(|(i, x)| match x { Ask::Grad(c, w, s) if (*w, *s) == f => Some((i, *c)), _ => None }).unzip(); if !g.is_empty() { for (i, r) in at.into_iter().zip(self.several::<true>(&g, f.0, f.1)) { o[i] = Some(Ans::Grad(Box::new(r))); } }
            let mut cs = vec![]; for x in &q { if let Ask::Re(c, w, s) = x { if (*w, *s) == f { cs.extend(c.iter().cloned()); } } }
            if cs.is_empty() { continue; }
            let mut r = self.pass(&cs, f.0, f.1).into_iter();
            for (x, o) in q.iter().zip(&mut o) { if let Ask::Re(c, w, s) = x { if (*w, *s) == f { *o = Some(Ans::Re(r.by_ref().take(c.len()).collect())); } } }
        }
        let cs: Vec<cx::Zc> = q.iter().flat_map(|x| if let Ask::Cx(c) = x { c.clone() } else { vec![] }).collect();
        if !cs.is_empty() { let mut r = self.cpass(&cs).into_iter(); for (x, o) in q.iter().zip(&mut o) { if let Ask::Cx(c) = x { *o = Some(Ans::Cx(r.by_ref().take(c.len()).collect())); } } }
        o.into_iter().map(|x| x.expect("request to an engine without waves and spheres")).collect()
    }
    fn pass(&self, cs: &[Case], wv: bool, sp: bool) -> Vec<Out> {
        if cs.len() == 1 && self.single() { let mut o = self.several::<false>(cs, wv, sp).pop().unwrap().o; o.x = [[0.; NW]; 4]; return vec![o]; }
        let next = AtomicUsize::new(0);
        let zero = || vec![Out { t: vec![[[0.; NW]; 2]; self.waves.len()], s: [[[0.; NW]; 11]; 2], sc: [[[0.; NW]; 11]; 2], x: [[0.; NW]; 4], eps: 0., near: None, ok: true }; cs.len()];
        let parts: Vec<Vec<Out>> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..self.threads).map(|_| sc.spawn(|| {
                let mut o = zero(); let mut buf = vec![];
                loop {
                    let j = next.fetch_add(1, Ordering::Relaxed);
                    if j >= self.jobs.len() { return o; }
                    match self.jobs[j] {
                        Job::W(p, k, a, b) => if wv { let w = &self.waves[p]; let at = if k == 1 { w.n[0] } else { 0 };
                            for i in at + a..at + b {
                                let h = 0.5 * w.wt[i]; let l = LR.then(|| { let k = w.lr(i, &mut buf); (&buf[..], k) }); let iv = (w.r != 0.).then_some(w.r); let x = if LR { None } else { Some(w.at(i)) };
                                let mut r = [[0f64; NW]; GR];
                                for (c, o) in cs.chunks(GR).zip(o.chunks_mut(GR)) {
                                    let ok = if let Some((x, k)) = l { match c.len() { 4 => point_lr::<4>(x, k, iv, h, c, &mut r), 3 => point_lr::<3>(x, k, iv, h, c, &mut r), 2 => point_lr::<2>(x, k, iv, h, c, &mut r), _ => point_lr::<1>(x, k, iv, h, c, &mut r) } } else { let x = x.unwrap(); match c.len() { 4 => point::<4>(x, h, c, &mut r), 3 => point::<3>(x, h, c, &mut r), 2 => point::<2>(x, h, c, &mut r), _ => point::<1>(x, h, c, &mut r) } };
                                    for (q, o) in o.iter_mut().enumerate() { o.ok &= ok[q]; for l in 0..NW { o.t[p][k][l] += r[q][l]; } }
                                }
                            } },
                        Job::S(q, g, a, b) => if sp { let s = &self.sph[q]; let g = &s.g[g]; let l = sst(g.m); let d = &self.sd[g.at + a * l..g.at + b * l]; for (c, o) in cs.chunks(GR).zip(o.chunks_mut(GR)) { let (mut r, mut e) = ([[0f64; NW]; GR], [[0f64; NW]; GR]); let ok = sphere(g.m, d, self.pool(q), c, &mut r, &mut e); for (n, o) in o.iter_mut().enumerate() { o.ok &= ok[n]; for l in 0..NW { add2(&mut o.s[s.k][s.i][l], &mut o.sc[s.k][s.i][l], r[n][l], e[n][l]); } } } },
                    }
                }
            })).collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        let mut o = zero();
        for part in &parts { for (a, b) in o.iter_mut().zip(part) {
            a.ok &= b.ok;
            for (x, y) in a.t.iter_mut().zip(&b.t) { for j in 0..2 { for l in 0..NW { x[j][l] += y[j][l]; } } }
            for j in 0..2 { for k in 0..11 { for l in 0..NW { add2(&mut a.s[j][k][l], &mut a.sc[j][k][l], b.s[j][k][l], b.sc[j][k][l]); } } }
        } }
        for a in o.iter_mut() {
            for (x, w) in a.t.iter_mut().zip(&self.waves) { for j in 0..2 { x[j][0] += w.v[j]; } }
            for s in &self.sph { add2(&mut a.s[s.k][s.i][0], &mut a.sc[s.k][s.i][0], s.v, 0.); }
        }
        if let Some(f) = self.fast.as_ref().filter(|_| wv) { for (o, c) in o.iter_mut().zip(cs) { o.ok &= f.fill(self.inset(), c, o, None, self.threads); } }
        o
    }
}

#[inline(always)]
fn sym(p: &[f64]) -> M10 { let mut m = M10::ZERO; let mut u = 0; for i in 0..10 { for j in i..10 { m.0[i][j] = p[u]; m.0[j][i] = p[u]; u += 1; } } m }
/// Contraction of the rows of table A with the coefficients of N states; 12 accumulators + 3 rows + factor = 16 registers.
#[inline(always)]
unsafe fn contract<const N: usize>(t: *const f64, c: &[Case], o: &mut [[f64; LA]; N]) {
    for s in 0..LA / VL {
        let mut a = [[_mm256_setzero_pd(); 3]; N];
        for i in 0..NC {
            let p = t.add((s * NC + i) * VL);
            let r = [_mm256_load_pd(p), _mm256_load_pd(p.add(4)), _mm256_load_pd(p.add(8))];
            for n in 0..N { let k = _mm256_broadcast_sd(c.get_unchecked(n).a.get_unchecked(i)); for j in 0..3 { a[n][j] = _mm256_fmadd_pd(k, r[j], a[n][j]); } }
        }
        for n in 0..N { for j in 0..3 { _mm256_storeu_pd(o[n].as_mut_ptr().add(s * VL + 4 * j), a[n][j]); } }
    }
}
/// Scalar products g[n] with all rows of table Y.
#[inline(always)]
unsafe fn dots<const N: usize>(t: *const f64, g: &[[f64; PY]; N], o: &mut [[f64; 2 * NY]; N]) {
    let mut a = [[_mm256_setzero_pd(); N]; 2 * NY];
    for s in 0..PY / VL {
        let mut v = [[_mm256_setzero_pd(); 3]; N];
        for n in 0..N { for j in 0..3 { v[n][j] = _mm256_loadu_pd(g[n].as_ptr().add(s * VL + 4 * j)); } }
        for i in 0..2 * NY {
            let p = t.add((s * 2 * NY + i) * VL);
            for n in 0..N { let mut x = a[i][n]; for j in 0..3 { x = _mm256_fmadd_pd(v[n][j], _mm256_load_pd(p.add(4 * j)), x); } a[i][n] = x; }
        }
    }
    for i in 0..2 * NY { for n in 0..N { let mut b = [0f64; 4]; _mm256_storeu_pd(b.as_mut_ptr(), a[i][n]); o[n][i] = (b[0] + b[1]) + (b[2] + b[3]); } }
}
/// One wave point for N states.
fn point<const N: usize>(x: &[f64; TP], h: f64, c: &[Case], r: &mut [[f64; NW]; GR]) -> [bool; GR] {
    assert!(c.len() == N);
    let mut a = [[0f64; LA]; N];
    unsafe { contract::<N>(x.as_ptr(), c, &mut a) };
    let mut q = [[0f64; PY]; GR];
    let ok = unsafe { weights(std::array::from_fn(|n| &a[if n < N { n } else { 0 }]), &mut q) };
    let g: &[[f64; PY]; N] = q[..N].try_into().unwrap();
    let mut t = [[0f64; 2 * NY]; N];
    unsafe { dots::<N>(x.as_ptr().add(TA), g, &mut t) };
    for n in 0..N { let y = &c[n].y; let mut b = 0.; for j in 0..NY { b += y[j] * t[n][j]; r[n][1 + j] = h * t[n][NY + j]; } r[n][0] = h * b; }
    ok
}
type V = __m256d;
type S10 = [[V; 10]; 10];                                        // 10 x 10 matrix, four states in each element
const PIV: f64 = 1e-4;                                           // a smaller pivot (in fractions of the largest diagonal one) - reliable calculation with permutations

#[inline(always)]
unsafe fn vz() -> S10 { [[_mm256_setzero_pd(); 10]; 10] }
#[inline(always)]
unsafe fn vsym(p: &[V]) -> S10 { let mut m = vz(); let mut u = 0; for i in 0..10 { for j in i..10 { m[i][j] = p[u]; m[j][i] = p[u]; u += 1; } } m }
/// c = a b (with addition to c); a is read by column k, ten independent accumulators.
#[inline(always)]
unsafe fn vmul(a: &S10, b: &S10) -> S10 {
    let mut c = vz();
    for i in 0..10 { let mut r = [_mm256_setzero_pd(); 10]; for k in 0..10 { let x = a[i][k]; for j in 0..10 { r[j] = _mm256_fmadd_pd(x, b[k][j], r[j]); } } c[i] = r; }
    c
}
/// c += a b^T, upper triangle only (the product is symmetric); bt = b^T.
#[inline(always)]
unsafe fn vupper(a: &S10, bt: &S10, c: &mut S10) {
    #[inline(always)]                                            // the row length is known at build time: the accumulators stay in registers
    unsafe fn row<const L: usize>(a: &[V; 10], bt: &S10, c: &mut [V; 10]) {
        let mut r: [V; L] = std::array::from_fn(|j| c[10 - L + j]);
        for k in 0..10 { for j in 0..L { r[j] = _mm256_fmadd_pd(a[k], bt[k][10 - L + j], r[j]); } }
        c[10 - L..].copy_from_slice(&r);
    }
    macro_rules! rows { ($($i:literal $l:literal),*) => { $(row::<$l>(&a[$i], bt, &mut c[$i]);)* } }
    rows!(0 10, 1 9, 2 8, 3 7, 4 6, 5 5, 6 4, 7 3, 8 2, 9 1);
}
#[inline(always)]
unsafe fn vt(a: &S10) -> S10 { let mut c = vz(); for i in 0..10 { for j in 0..10 { c[j][i] = a[i][j]; } } c }
/// Inversion of symmetric matrices by elimination along the diagonal (upper triangle). Lanes with a small pivot are recomputed with permutations.
#[inline(always)]
unsafe fn vinv(p: &[V], ok: &mut [bool; 4]) -> S10 {
    let sg = _mm256_set1_pd(-0.);
    let mut a = vsym(p);
    let mut top = _mm256_setzero_pd();
    for i in 0..10 { top = _mm256_max_pd(top, _mm256_andnot_pd(sg, a[i][i])); }
    let lim = _mm256_mul_pd(top, _mm256_set1_pd(PIV));
    let mut good = _mm256_cmp_pd::<_CMP_GT_OQ>(top, _mm256_setzero_pd());
    for k in 0..10 {
        let d = _mm256_div_pd(_mm256_set1_pd(1.), a[k][k]);
        good = _mm256_and_pd(good, _mm256_cmp_pd::<_CMP_GT_OQ>(_mm256_andnot_pd(sg, a[k][k]), lim));
        let mut b = [_mm256_setzero_pd(); 10];                   // column k from the upper triangle
        for i in 0..k { b[i] = a[i][k]; }
        for j in k + 1..10 { b[j] = a[k][j]; }
        for i in 0..10 {                                         // at i = k or j = k zero is subtracted, these places are written below
            let f = _mm256_mul_pd(b[i], d);
            for j in i..10 { a[i][j] = _mm256_fnmadd_pd(f, b[j], a[i][j]); }
        }
        for i in 0..k { a[i][k] = _mm256_mul_pd(b[i], d); }
        for j in k + 1..10 { a[k][j] = _mm256_mul_pd(b[j], d); }
        a[k][k] = _mm256_xor_pd(d, sg);
    }
    for i in 0..10 { for j in i..10 { let x = _mm256_xor_pd(a[i][j], sg); a[i][j] = x; a[j][i] = x; } }
    let g = _mm256_movemask_pd(good);
    if g != 15 { vfix(p, g, &mut a, ok); }
    a
}
#[cold]
#[inline(never)]
unsafe fn vfix(p: &[V], g: i32, a: &mut S10, ok: &mut [bool; 4]) {
    let el = |v: V| -> [f64; 4] { std::mem::transmute(v) };
    for n in 0..4 { if g >> n & 1 == 0 {
        let q: Vec<f64> = p[..55].iter().map(|v| el(*v)[n]).collect();
        match sym(&q).inv() { None => ok[n] = false, Some(x) => for i in 0..10 { for j in 0..10 { let mut e = el(a[i][j]); e[n] = x.0[i][j]; a[i][j] = _mm256_loadu_pd(e.as_ptr()); } } }
    } }
}
/// Factors g at Y in the order-2 trace (Y0, Y1-, Y1+, Y2) for four states at once:
/// B = A1s Xs, K = X B, Z = sum_s B A1s^T - A2, at Y0 stands X Z X, at Y1s - (-K), at Y2 - X.
#[inline(always)]
unsafe fn weights(a: [&[f64; LA]; 4], g: &mut [[f64; PY]; 4]) -> [bool; 4] {
    let tr = |r: [V; 4]| -> [V; 4] { let (a, b, c, d) = (_mm256_unpacklo_pd(r[0], r[1]), _mm256_unpackhi_pd(r[0], r[1]), _mm256_unpacklo_pd(r[2], r[3]), _mm256_unpackhi_pd(r[2], r[3])); [_mm256_permute2f128_pd::<0x20>(a, c), _mm256_permute2f128_pd::<0x20>(b, d), _mm256_permute2f128_pd::<0x31>(a, c), _mm256_permute2f128_pd::<0x31>(b, d)] };
    let mut v = [_mm256_setzero_pd(); LA];
    for i in (0..LA).step_by(4) { let r = tr(std::array::from_fn(|n| _mm256_loadu_pd(a[n].as_ptr().add(i)))); v[i..i + 4].copy_from_slice(&r); }
    let mut ok = [true; 4];
    let sg = _mm256_set1_pd(-0.);
    let xm = vinv(&v[..55], &mut ok);
    let xs = [vinv(&v[55..110], &mut ok), vinv(&v[110..165], &mut ok)];
    let mut o = [_mm256_setzero_pd(); PY];
    let mut z = vsym(&v[365..420]);
    for r in z.iter_mut() { for e in r.iter_mut() { *e = _mm256_xor_pd(*e, sg); } }
    for s in 0..2 {
        let p = &v[165 + 100 * s..265 + 100 * s];
        let a1: S10 = std::array::from_fn(|i| std::array::from_fn(|j| p[10 * i + j]));
        let b = vmul(&a1, &xs[s]);
        let k = vmul(&xm, &b);
        for i in 0..10 { for j in 0..10 { o[55 + 100 * s + 10 * i + j] = _mm256_xor_pd(k[i][j], sg); } }
        vupper(&b, &vt(&a1), &mut z);
    }
    for i in 0..10 { for j in 0..i { z[i][j] = z[j][i]; } }
    let mut t = vz();
    vupper(&vmul(&xm, &z), &xm, &mut t);
    let mut u = 0;
    for i in 0..10 { for j in i..10 { let f = |x: V| if i == j { x } else { _mm256_add_pd(x, x) }; o[u] = f(t[i][j]); o[255 + u] = f(xm[i][j]); u += 1; } }
    for i in (0..PY).step_by(4) { let r = tr([o[i], o[i + 1], o[i + 2], o[i + 3]]); for n in 0..4 { _mm256_storeu_pd(g[n].as_mut_ptr().add(i), r[n]); } }
    ok
}

const NG: usize = 2 + 2 * NB;                                    // matrices on the sphere: u, w, C, D
/// s + e += x + y keeping the round-off error in e.
#[inline(always)]
fn add2(s: &mut f64, e: &mut f64, x: f64, y: f64) { let t = *s + x; let b = t - *s; *e += (*s - (t - b)) + (x - b) + y; *s = t; }
/// Numbers per sphere block. LR: weight, 16 matrices, numbers of function rows (10 eigenvalues and l0) and of regulators (m items, low bit - tt); otherwise weight, matrices of all couplings and responses.
fn sst(m: usize) -> usize { if LR { 12 + 16 * m * m + m } else { 1 + NG * m * m + 2 * NY * m } }
/// Regulator row: base and response, w and NB functions.
pub(crate) const YL: usize = 2 * (NB + 1);
/// Rows common to the blocks of one sphere: f - functions (0 - values at zero, 1 - derivatives at zero, then differences), y - regulators.
#[derive(Clone, Copy)]
struct Pool<'a> { f: &'a [f64], y: &'a [f64] }
impl<'a> Pool<'a> {
    #[inline(always)]
    fn fun(&self, i: usize) -> &'a [f64] { &self.f[i * NB..(i + 1) * NB] }
    /// Regulator of row i of block x: start of the functions among C, D; base; response.
    #[inline(always)]
    fn reg(&self, x: &[f64], m: usize, i: usize) -> (usize, &'a [f64], &'a [f64]) { let v = int(x[12 + 16 * m * m + i]); let y = &self.y[(v >> 1) * YL..((v >> 1) + 1) * YL]; ((v & 1) * NB, &y[..NB + 1], &y[NB + 1..]) }
    /// Matrix of block x at couplings a (1, u, w, C, D).
    #[inline(always)]
    fn mat(&self, x: &[f64], m: usize, a: &[f64], p: &mut [f64]) {
        let mm = m * m; let id = &x[1 + 16 * mm..]; let (c, d) = (&a[3..3 + NB], &a[3 + NB..3 + 2 * NB]); let (f0, dl) = (self.fun(0), self.fun(int(id[10]))); let mut k = [0f64; 16];
        k[..6].copy_from_slice(&[a[1], a[2], dot8(c, f0), dot8(d, f0), 2. * dot8(d, self.fun(1)), -(dot8(c, dl) + 2. / 3. * dot8(d, dl))]); for q in 0..10 { k[6 + q] = 2. * dot8(d, self.fun(int(id[q]))); }
        for (k, h) in k.iter().zip(x[1..1 + 16 * mm].chunks_exact(mm)) { axpy(*k, h, p); }
        for i in 0..m { let (sh, _, y) = self.reg(x, m, i); p[i] += a[2] * y[0] + dot8(&a[3 + sh..3 + sh + NB], &y[1..]); }
    }
    /// Inverse to mat: g[i] += <dP/da_i, v>, i = u, w, C, D.
    #[inline(always)]
    fn mat_t(&self, x: &[f64], m: usize, v: &[f64], g: &mut [f64; NW]) {
        let mm = m * m; let id = &x[1 + 16 * mm..]; let k: [f64; 16] = std::array::from_fn(|i| dot8(&x[1 + i * mm..1 + (i + 1) * mm], v)); g[0] += k[0]; g[1] += k[1];
        for i in 0..m { let (sh, _, y) = self.reg(x, m, i); g[1] += v[i] * y[0]; axpy(v[i], &y[1..], &mut g[2 + sh..2 + sh + NB]); }
        let (c, d) = g[2..].split_at_mut(NB); let (f0, dl) = (self.fun(0), self.fun(int(id[10]))); axpy(k[2], f0, c); axpy(-k[5], dl, c); axpy(k[3], f0, d); axpy(2. * k[4], self.fun(1), d); axpy(-2. / 3. * k[5], dl, d); for q in 0..10 { axpy(2. * k[6 + q], self.fun(int(id[q])), d); }
    }
}
fn sphere(m: usize, d: &[f64], pl: Pool, c: &[Case], r: &mut [[f64; NW]; GR], z: &mut [[f64; NW]; GR]) -> [bool; GR] {
    macro_rules! sel { ($($m:literal)*) => { match m { $($m => unsafe { sph::<$m>(d, pl, c, r, z) },)* _ => panic!("block {m}") } } }
    sel!(1 2 3 4 5 6 7 8 9 10)
}
/// Minus the inverse of a hermitian M x M matrix (upper triangle) without permutations; the answer is the mask of lanes where the pivots are not small.
#[inline(always)]
unsafe fn gj<const M: usize>(p: &[V; 100], re: &mut [[V; M]; M], im: &mut [[V; M]; M]) -> i32 {
    let sg = _mm256_set1_pd(-0.);
    let mut u = 0;
    let mut top = _mm256_setzero_pd();
    for i in 0..M { re[i][i] = p[i]; top = _mm256_max_pd(top, _mm256_andnot_pd(sg, p[i])); for j in i + 1..M { re[i][j] = p[M + u]; im[i][j] = p[M + M * (M - 1) / 2 + u]; u += 1; } }
    let lim = _mm256_mul_pd(top, _mm256_set1_pd(PIV));
    let mut good = _mm256_cmp_pd::<_CMP_GT_OQ>(top, _mm256_setzero_pd());
    for k in 0..M {
        good = _mm256_and_pd(good, _mm256_cmp_pd::<_CMP_GT_OQ>(_mm256_andnot_pd(sg, re[k][k]), lim));
        let dk = _mm256_div_pd(_mm256_set1_pd(1.), re[k][k]);
        let (mut br, mut bi) = ([_mm256_setzero_pd(); M], [_mm256_setzero_pd(); M]);
        for i in 0..k { br[i] = re[i][k]; bi[i] = im[i][k]; }
        for j in k + 1..M { br[j] = re[k][j]; bi[j] = _mm256_xor_pd(im[k][j], sg); }
        for i in 0..M {                                      // a_ij -= b_i conj(b_j) / a_kk
            let (fr, fi) = (_mm256_mul_pd(br[i], dk), _mm256_mul_pd(bi[i], dk));
            for j in i..M {
                re[i][j] = _mm256_fnmadd_pd(fr, br[j], _mm256_fnmadd_pd(fi, bi[j], re[i][j]));
                im[i][j] = _mm256_fnmadd_pd(fi, br[j], _mm256_fmadd_pd(fr, bi[j], im[i][j]));
            }
        }
        for i in 0..k { re[i][k] = _mm256_mul_pd(br[i], dk); im[i][k] = _mm256_mul_pd(bi[i], dk); }
        for j in k + 1..M { re[k][j] = _mm256_mul_pd(br[j], dk); im[k][j] = _mm256_xor_pd(_mm256_mul_pd(bi[j], dk), sg); }
        re[k][k] = _mm256_xor_pd(dk, sg);
    }
    _mm256_movemask_pd(good)
}
/// Sphere matrices are hermitian, from 1 x 1 to 10 x 10; up to four states at once. Only the diagonal of the inverse matrix is needed.
unsafe fn sph<const M: usize>(d: &[f64], pl: Pool, c: &[Case], r: &mut [[f64; NW]; GR], z: &mut [[f64; NW]; GR]) -> [bool; GR] {
    let cv: [V; NG] = std::array::from_fn(|i| { let f = |n: usize| c[n.min(c.len() - 1)].a[1 + i]; _mm256_setr_pd(f(0), f(1), f(2), f(3)) });
    let mut ok = [true; GR];
    let mut s = [_mm256_setzero_pd(); NW]; let mut sc = [_mm256_setzero_pd(); NW]; let yv: [V; NY] = std::array::from_fn(|i| { let f = |n: usize| c[n.min(c.len() - 1)].y[i]; _mm256_setr_pd(f(0), f(1), f(2), f(3)) });
    let sg = _mm256_set1_pd(-0.);
    for x in d.chunks_exact(sst(M)) {
        let mut p = [_mm256_setzero_pd(); 100];
        if LR { let mut e = [[0f64; 100]; 4]; for n in 0..c.len() { pl.mat(x, M, &c[n].a, &mut e[n][..M * M]); } for n in c.len()..4 { e[n] = e[c.len() - 1]; } for i in 0..M * M { p[i] = _mm256_setr_pd(e[0][i], e[1][i], e[2][i], e[3][i]); } }
        else { for i in 0..NG { let t = &x[1 + i * M * M..1 + (i + 1) * M * M]; for (e, t) in p[..M * M].iter_mut().zip(t) { *e = _mm256_fmadd_pd(cv[i], _mm256_broadcast_sd(t), *e); } } }
        let (mut re, mut im) = ([[_mm256_setzero_pd(); M]; M], [[_mm256_setzero_pd(); M]; M]); let b = gj::<M>(&p, &mut re, &mut im);
        let mut g: [V; M] = std::array::from_fn(|i| _mm256_xor_pd(re[i][i], sg));
        if b != 15 { for n in 0..4 { if b >> n & 1 == 0 {
            let q: [f64; 100] = std::array::from_fn(|i| std::mem::transmute::<V, [f64; 4]>(p[i])[n]);
            let mut o = [0f64; 10];
            if !herm_inv_diag::<M>(&q[..M * M], &mut o) { ok[n] = false; }
            for i in 0..M { let mut e: [f64; 4] = std::mem::transmute(g[i]); e[n] = o[i]; g[i] = _mm256_loadu_pd(e.as_ptr()); }
        } } }
        let h = _mm256_set1_pd(0.5 * x[0]);
        let mut t = [_mm256_setzero_pd(); NW];                   // contribution of one block: 0 - contraction with y, then responses
        if LR { for i in 0..M { let f = _mm256_mul_pd(h, g[i]); let (sh, a, b) = pl.reg(x, M, i); let mut u = _mm256_setzero_pd(); for j in 0..=NB { let l = if j == 0 { 0 } else { sh + j }; u = _mm256_fmadd_pd(_mm256_broadcast_sd(&a[j]), yv[l], u); t[1 + l] = _mm256_fmadd_pd(f, _mm256_broadcast_sd(&b[j]), t[1 + l]); } t[0] = _mm256_fmadd_pd(f, u, t[0]); } }
        else { for i in 0..M { let f = _mm256_mul_pd(h, g[i]); let y = &x[1 + NG * M * M + i * 2 * NY..1 + NG * M * M + (i + 1) * 2 * NY];
            for j in 0..NY { t[0] = _mm256_fmadd_pd(_mm256_mul_pd(f, _mm256_broadcast_sd(&y[j])), yv[j], t[0]); t[1 + j] = _mm256_fmadd_pd(f, _mm256_broadcast_sd(&y[NY + j]), t[1 + j]); } } }
        for l in 0..NW { let q = _mm256_add_pd(s[l], t[l]); let b = _mm256_sub_pd(q, s[l]); sc[l] = _mm256_add_pd(sc[l], _mm256_add_pd(_mm256_sub_pd(s[l], _mm256_sub_pd(q, b)), _mm256_sub_pd(t[l], b))); s[l] = q; }
    }
    for n in 0..c.len() { for l in 0..NW { r[n][l] = std::mem::transmute::<V, [f64; 4]>(s[l])[n]; z[n][l] = std::mem::transmute::<V, [f64; 4]>(sc[l])[n]; } }
    ok
}

/// Cycles of the kernel parts for one point and four states (minimum over repeats, so foreign load hardly interferes).
pub fn micro(e: &Engine, c: Case) {
    let cs = [c; 4];
    let w = &e.waves[5];
    let mut best = [u64::MAX; 5];
    for _ in 0..200 { for i in 0..64 {
        let x = w.at(i + 300);
        let mut a = [[0f64; LA]; 4];
        let mut g = [[0f64; PY]; 4];
        let mut t = [[0f64; 2 * NY]; 4];
        let mut r = [[0f64; NW]; GR];
        unsafe {
            std::hint::black_box(point::<4>(x, 1., &cs, &mut r));  // cache warm-up
            let mut m = |k: usize, f: &mut dyn FnMut()| { _mm_lfence(); let t0 = _rdtsc(); f(); _mm_lfence(); best[k] = best[k].min(_rdtsc() - t0); };
            m(0, &mut || contract::<4>(x.as_ptr(), &cs, &mut a));
            m(1, &mut || { std::hint::black_box(weights(std::array::from_fn(|n| &a[n]), &mut g)); });
            m(2, &mut || dots::<4>(x.as_ptr().add(TA), &g, &mut t));
            m(3, &mut || { std::hint::black_box(point::<4>(x, 1., &cs, &mut r)); });
            let z: [V; 55] = std::array::from_fn(|i| _mm256_set1_pd(a[0][i]));
            let mut k = [true; 4];
            m(4, &mut || { std::hint::black_box(vinv(&z, &mut k)); });
        }
        std::hint::black_box((&t, &r));
    } }
    println!("cycles per point, 4 states: contraction {}, 10x10 matrices {} (one inversion of four {}), products with Y {}, all {}", best[0], best[1], best[4], best[2], best[3]);
}

/// One point from table row x (layout row) and insertion v at the set functions themselves: expanded layout, ranks, common rows.
#[cfg(test)]
fn pack_lr(x: &[f64], v: Option<&[f64]>) -> (Vec<f64>, [u8; RK], Vec<f64>) {
    pack_rows(&Rows { n: NB, a: x[1..1 + TA].to_vec(), y: x[1 + TA..].to_vec(), v: v.map_or(vec![], |v| v.to_vec()) })
}
#[cfg(test)]
fn pack_rows(r: &Rows) -> (Vec<f64>, [u8; RK], Vec<f64>) {
    let mut c = [cut(r)]; let g = joint(&mut c, NB, &[]); let [c] = c; let (mut o, rk) = seal(c, g.len() / NB); o.splice(3 * LA + 2 * LY..3 * LA + 2 * LY, g.iter().copied()); (o, rk, g)
}
#[cfg(test)]
mod tests {
    #[test]
    fn compact_points() {                                        // dense storage: row 1 and coefficients bit for bit, matrices with f32 precision, zeros in place
        let mut q = 5u64; let mut r = move || { q ^= q << 13; q ^= q >> 7; q ^= q << 17; (q >> 11) as f64 / (1u64 << 53) as f64 }; let hole = |j: usize| j % 5 == 2; let mut x = vec![0f64; ST]; for (i, v) in x.iter_mut().enumerate().skip(1) { let j = if i <= TA { (i - 1) % LA } else { (i - 1 - TA) % LY }; if !hole(j) { *v = r() - 0.5; } } let mut v = vec![0f64; NY * LA]; for (i, v) in v.iter_mut().enumerate() { if i % LA >= 165 && !hole(i % LA) { *v = r() - 0.5; } }
        for n in 0..NB { let k = 1. / (n + 1) as f64; for g in 0..2 { for j in 0..55 { x[1 + (3 + g * NB + n) * LA + j] = k * x[1 + LA + j]; } } }   // a block of rank 1: there are coefficients too
        for ins in [false, true] { let (a, rk, sh) = pack_lr(&x, ins.then_some(&v[..])); let pat = std::sync::Mutex::new(vec![]); let (mut f, mut e) = (vec![7f32; 3], vec![7f64; 2]); let (g, k) = (3 * LA + 2 * LY, rank(&rk) * NB); let p = shrink(&[&a[..g], &a[g + k..]].concat(), rk, ins, false, &pat, &mut f, &mut e); assert_eq!((p.f, p.e, rk[0]), (3, 2, 1));
            let w = Wave { n: [1, 0], v: [0.; 2], wt: vec![1.], d: vec![], ix: vec![p], f, e, g: sh, pat: pat.into_inner().unwrap(), r: ins as u8 as f64 }; let mut b = vec![9.; 5]; assert_eq!(*w.lr(0, &mut b), rk); assert!(b.len() <= a.len() && a[b.len()..].iter().all(|x| *x == 0.));
            let mut at = 0; walk(&rk, ins, |n, m, _, _, two| { for (x, y) in a[at..at + n * m].iter().zip(&b[at..]) { if two { assert_eq!(x, y); } else { assert!((x - y).abs() <= 6e-8 * x.abs() && (*x != 0. || *y == 0.)); } } at += n * m; }); assert_eq!(at, b.len()); assert!(w.f.len() < a.len()); }
    }
    use super::*;
    fn el(v: V) -> [f64; 4] { unsafe { std::mem::transmute(v) } }
    /// Four lanes: positive, indefinite, with a zero on the diagonal (permutations needed) and singular.
    /// Block compression: rows of rank 3 are restored, a full-rank block is stored as is.
    #[test]
    fn squeeze_exact() {
        let (n, m) = (24, 55); let f = |i: usize, j: usize, k: usize| ((i + 3 * j + 1) as f64 * (k + 1) as f64 * 0.731).sin(); let low: Vec<f64> = (0..n * m).map(|q| (0..3).map(|k| f(q / m, 0, k) * f(q % m, 1, k) * 10f64.powi(-2 * k as i32)).sum()).collect(); let mut d = vec![];
        let r = squeeze(&mut low.clone(), n, m, true, &mut d) as usize; assert_eq!(r, 3); assert_eq!(d.len(), 3 * (n + m)); let (e, t) = d.split_at(r * m); for i in 0..n { for j in 0..m { let v: f64 = (0..r).map(|k| t[k * n + i] * e[k * m + j]).sum(); assert!((v - low[i * m + j]).abs() < 1e-11); } }
        let mut u = 1u64; let full: Vec<f64> = (0..n * m).map(|_| { u = u.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (u >> 11) as f64 / (1u64 << 53) as f64 - 0.5 }).collect(); d.clear(); assert_eq!(squeeze(&mut full.clone(), n, m, true, &mut d), RAW); assert_eq!(d, full);
    }
    #[test]
    fn lane_inverse() {
        let mut s = 7u64;
        let mut rnd = || { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5 };
        for _ in 0..100 {
            let mut m = vec![[0f64; 4]; 55];
            let mut u = 0;
            for i in 0..10 { for j in i..10 { for n in 0..3 { m[u][n] = rnd() + if i == j { [8., if i % 3 == 0 { -8. } else { 8. }, 0.][n] } else { 0. }; } if i == j { m[u][2] = 0.; } m[u][3] = 1.; u += 1; } }
            let p: Vec<V> = m.iter().map(|x| unsafe { _mm256_loadu_pd(x.as_ptr()) }).collect();
            let mut ok = [true; 4];
            let (a, x) = unsafe { (vsym(&p), vinv(&p, &mut ok)) };
            assert_eq!(ok, [true, true, true, false]);
            for n in 0..3 { for i in 0..10 { for j in 0..10 { let e: f64 = (0..10).map(|k| el(a[i][k])[n] * el(x[k][j])[n]).sum(); assert!((e - (i == j) as u8 as f64).abs() < 1e-9, "{n} {e}"); } } }
        }
    }
    /// Table from the build (common function rows for four directions, compression) against the direct sum over all points, negligible ones too: rows at the functions themselves, without common rows. With an insertion in which to a few common matrices a small admixture own to each function is added.
    /// The signs of u, C, D are taken so that the propagator nowhere passes close to zero: at C, D > 0 at some points 1/A is 10^4 times larger than usual, and single precision gives 1e-4 instead of 1e-7. The same kernels from a file give the same. Without nodal the traces at p = 0.1 cancel down to 0.1, so the tolerance there is wider.
    #[test]
    fn shared_build() {
        let mut u = 9u64; let mut r = move || { u = u.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (u >> 11) as f64 / (1u64 << 53) as f64 - 0.5 }; *kern::wave::GROW.write().unwrap() = [0.25, 0.12, 1.]; let dir = std::env::temp_dir().join(format!("qg_shared_{}", std::process::id())); std::fs::create_dir_all(&dir).unwrap(); let mut bad = vec![];
        for (p, tol) in [(0.1, if W32 { 1e-10 } else { 1e-8 }), (0.3, 1e-6), (1.3, 1e-6), (14., 1e-6)] { let mut s = Set::new(-999., &[2., 2.]); let base: Vec<[f64; 100]> = (0..4).map(|_| std::array::from_fn(|_| 0.01 * p * p * r())).collect(); let (f0, f1) = (phi(p * p), phi(0.)); let mut mk = |a: usize| -> Vec<[f64; 100]> { (0..1 + 2 * NB).map(|i| std::array::from_fn(|e| if i == 0 { base[a][e] } else { let j = (i - 1) % NB; (f0[j] * base[a][e] + f1[j] * base[a + 1][e]) * if i > NB { 0.4 } else { 1. } + 3e-6 * p * p * r() })).collect() }; let one = Ins { o: mk(0), c: mk(2) }; let ins = [one.clone(), Ins { o: one.c, c: one.o }]; s.ins = vec![(p, ins.clone())];
            let mut c = Case::new(-0.18, 0.005, &[0.; NB], &[0.; NB]); for j in 0..NB { let v = if j == 0 { 1. } else { 0. }; (c.a[3 + j], c.a[3 + NB + j]) = (-0.012 * v + 5e-4 * r(), -0.003 * v + 2e-4 * r()); } c.y.copy_from_slice(&c.a[2..]); let sum = |f: &Path| { let e = Engine::new(vec![Wave::build(f, p, &s, 3)], vec![], 2); let o = e.eval_part(&[c], true, false).remove(0); assert!(o.ok && e.waves[0].n[0] > 2 * e.waves[0].n[1] && e.waves[0].n[1] > 5, "{:?}", e.waves[0].n); (e, o.t[0]) }; let (e, o) = sum(Path::new("gen/geom_x.bin"));
            let kn = kern::poly::Kern::get(2); let (mut ln, mut pt, mut x, low) = (kern::poly::Line::default(), vec![0f64; GL], Rows::default(), ins.each_ref().map(Low::new)); let mut file = vec![0f64; 2];
            for k in 0..2 { let m = kern::poly::mesh(p, k, 0.); file[k] = f64::from_bits((m.x.len() * m.y.len()) as u64); for (d, qx, wx) in &m.x { kn.line(*d, *qx, p, &mut ln); for (y, wy) in &m.y { ln.at(*y, wx * wy, &mut pt); file.extend(&pt); } } } let raw = dir.join("geom_x.bin"); std::fs::write(&raw, file.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<u8>>()).unwrap(); let (_, o1) = sum(&raw); std::fs::remove_file(&raw).unwrap();
            for k in 0..2 { let top = o[k].iter().fold(0f64, |a, x| a.max(x.abs())); let df = |a: &[f64; NW], b: &[f64; NW]| a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0., f64::max) / top; let v = df(&o[k], &o1[k]); if v > tol { bad.push(format!("p {p} wave {k}: from file {v:.1e}")); } if !LR { continue; }
                let q = e.several::<true>(&[c], true, false).remove(0); assert!(df(&o[k], &q.o.t[0][k]) < 1e-11); crate::tables::exact(true); let (mut all, mut lost) = ([0f64; NW], [0f64; NW]); let at = 2 + if k == 0 { 0 } else { int(file[0]) * GL }; for pt in file[at..at + int(file[k]) * GL].chunks_exact(GL) {
                    let f = Feat::new(&s, [pt[1], pt[2], pt[3]], p * p, &low[k..=k]); all[0] += crate::tables::rows(&s, pt, &f, Some((&low[k], 0)), &mut x, &|_| false)[1]; let gone = Wave::light(pt[0], x.top(&f), p); let mut t = [[0f64; NW]; GR]; let (l, rk, _) = pack_rows(&x); assert_eq!(point_lr::<1>(&l, &rk, Some(1.), 0.5 * pt[0], &[c], &mut t), [true; 4]); for i in 0..NW { all[i] += t[0][i]; if gone { lost[i] += t[0][i]; } } }
                crate::tables::exact(false); let v = df(&o[k], &all); if v > tol { bad.push(format!("p {p} wave {k}: direct sum {v:.1e}")); } let v = 240. / p.powi(4) * lost.iter().fold(0f64, |a, x| a.max(x.abs())); println!("p {p} wave {k}: largest trace {top:.1e}, difference {:.1e}, discarded {v:.1e}", df(&o[k], &all)); if v > 0.02 { bad.push(format!("p {p} wave {k}: discarded {v:.1e}")); } } }
        *kern::wave::GROW.write().unwrap() = [1.; 3]; std::fs::remove_dir_all(&dir).unwrap(); assert!(bad.is_empty(), "{bad:#?}");
    }
    #[test]
    fn stored_wave() {                                           // a finished table is read from disk bit for bit
        let w = Wave { n: [2, 1], v: [0.1, -3e-20], wt: vec![1., 2.5, -0.], d: vec![], ix: (0..3).map(|i| Pt { f: i, e: 7 * i, g: 5 * i, a: i as u16, y: 9, rk: std::array::from_fn(|k| k as u8 + i as u8) }).collect(), f: vec![1.5, -2e-30, 0.], e: vec![1e-300; 5], g: vec![-7., 0.3], pat: vec![vec![1, 5, 400], vec![], vec![7]], r: 1. };
        let f = std::env::temp_dir().join(format!("qg_wave_{}", std::process::id())).join("a.bin"); assert!(Wave::restore(&f).is_none()); w.store(&f); let u = Wave::restore(&f).unwrap(); let b = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!((u.n, b(&u.v), b(&u.wt), b(&u.e), b(&u.g), &u.pat, u.r), (w.n, b(&w.v), b(&w.wt), b(&w.e), b(&w.g), &w.pat, w.r)); assert_eq!(u.f, w.f); for (x, y) in u.ix.iter().zip(&w.ix) { assert_eq!((x.f, x.e, x.g, x.a, x.y, x.rk), (y.f, y.e, y.g, y.a, y.y, y.rk)); } std::fs::remove_dir_all(f.parent().unwrap()).unwrap();
    }
    /// A file of the wrong length is rejected without crashing; cleanup touches only own tables of past runs.
    #[test]
    fn cache_care() {
        let d = std::env::temp_dir().join(format!("qg_care_{}", std::process::id())); let w = Wave { n: [2, 1], v: [0.1, 2.], wt: vec![1.; 3], d: vec![], ix: (0..3).map(|i| Pt { f: i, e: i, g: 0, a: 0, y: 1, rk: [1; RK] }).collect(), f: vec![1.5; 4], e: vec![2.; 5], g: vec![3.; 2], pat: vec![vec![1, 5, 400], vec![7]], r: 1. };
        let name = |i: usize| d.join(format!("wave_0.{i}_{i:016x}.bin")); w.store(&name(1)); let b = std::fs::read(name(1)).unwrap(); let bad = d.join("bad"); for n in 0..b.len() { std::fs::write(&bad, &b[..n]).unwrap(); assert!(Wave::restore(&bad).is_none(), "{n}"); } std::fs::write(&bad, [&b[..], &[0]].concat()).unwrap(); assert!(Wave::restore(&bad).is_none());
        let now = std::time::SystemTime::now(); let old = |p: &Path, h: u64| File::options().append(true).open(p).unwrap().set_modified(now - std::time::Duration::from_secs(3600 * h)).unwrap(); let left = |n: &str| d.join(n).exists();
        for i in 2..5 { std::fs::write(name(i), &b).unwrap(); } let far = ["wave_0.5.bin", "wave_1.0.bin", "wave_0.1_x.bin", "wave_0.7_00000000000000ff.tmp12"]; for n in far { std::fs::write(d.join(n), &b).unwrap(); old(&d.join(n), 1000); } old(&name(2), 24 * 9); old(&name(3), 24 * 8); old(&name(4), 24 * 6); let one = b.len() as f64; let here = || [1, 2, 3, 4].map(|i| name(i).exists());
        assert!(room(&d, one, 5. * one) && here() == [true; 4]); assert!(far.map(left) == [true, true, true, false]); assert!(room(&d, one, 4. * one) && here() == [true, false, true, true]); assert!(!room(&d, one, 2. * one) && here() == [true, false, false, true]);
        let n = std::fs::read_dir(&d).unwrap().count(); let size = |w: &Wave| { w.store(&name(5)); std::fs::metadata(name(5)).unwrap().len() }; assert_eq!(size(&w), b.len() as u64); assert_eq!(std::fs::read_dir(&d).unwrap().count(), n + 1); std::fs::remove_dir_all(&d).unwrap();
    }
    /// Point build time: QG_PROF = raw kernel folder; QG_REF = file to which rows are written (if it does not exist) or against which they are checked.
    #[test] #[ignore = "timing, kernels needed: QG_PROF; run when editing the point build"]
    fn prof_build() {
        use std::io::{Read, Seek, SeekFrom}; let d = std::env::var("QG_PROF").unwrap(); let s = Set::new(-999., &[1., 2.]); let mut all: Vec<f64> = vec![]; let n = 200; let zn: Vec<f64> = [0., 0.2, 0.4, 0.65, 0.8, 1., 1.25, 1.6, 1.8, 2., 2.5, 2.8, 3., 3.2, 3.4, 3.6, 3.9, 4.2, 4.45, 4.7, 5.1, 5.5, 6.2, 6.8, 7.5, 10., 12., 14., 17.].iter().map(|p: &f64| p * p).collect(); assert_eq!(zn.len(), NB); crate::tables::NODAL.get_or_init(|| crate::tables::Nodal::new(&zn));
        for p in [0.2, 0.65, 1.25, 2.5, 4.2, 6.2, 10., 17.] {
            let mut f = File::open(format!("{d}/geom_{}.bin", pname(p))).unwrap(); let tot = f.metadata().unwrap().len() as usize / 8; let np = (tot - 2) / GL;
            let mut x = vec![0f64; ST]; let (mut a, mut c, mut lt, mut fast) = (0., 0., 0, 0); let mut rs = [0usize; 20];
            for i in 0..n { let at = i * np / n; f.seek(SeekFrom::Start(((2 + at * GL) * 8) as u64)).unwrap(); let mut b = vec![0u8; GL * 8]; f.read_exact(&mut b).unwrap(); let g: Vec<f64> = b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
                let t = std::time::Instant::now(); x.fill(0.); let e = row_ins(&s, &g, p * p, None, &mut x, None); a += t.elapsed().as_secs_f64(); all.extend(e); all.extend(&x); let l = Wave::light(x[0], x[1 + TA..].iter().fold(0f64, |a, b| a.max(b.abs())), p); if idle(&s, &g) { fast += 1; if !l { let k = 2 + all.len() - 2 - ST; let y = &x[1 + TA..]; let m = y.iter().enumerate().fold((0, 0f64), |a, b| if b.1.abs() > a.1 { (b.0, b.1.abs()) } else { a }); println!("p {p}, point {at}: Y up to {:.1e} (row {}, place {}), weight {:.1e}, z {:?}", m.1, m.0 / LY, m.0 % LY, x[0], &g[1..4]); let _ = k; } assert!(e[0].abs() + e[1].abs() < 1e-20, "{e:?}"); } if l { lt += 1; continue; }
                let t = std::time::Instant::now(); let rk = pack_lr(&x, None).1; c += t.elapsed().as_secs_f64(); for (r, k) in rs.iter_mut().zip(rk) { *r += k as usize; } }
            println!("p {p}: points {np}; negligible {lt} of {n}, recognized in advance {fast}; µs: row {:.0}, compression {:.0}; ranks {:?}", a / n as f64 * 1e6, c / (n - lt).max(1) as f64 * 1e6, rs.map(|r| r / (n - lt).max(1)));
        }
        if let Ok(f) = std::env::var("QG_REF") { let by = |v: &[f64]| -> Vec<u8> { v.iter().flat_map(|x| x.to_le_bytes()).collect() }; match std::fs::read(&f) { Err(_) => std::fs::write(&f, by(&all)).unwrap(), Ok(b) => {
            let o: Vec<f64> = b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect(); assert_eq!(o.len(), all.len()); let mut worst = 0f64; let mut same = 0; let mut big: Vec<f64> = vec![]; let mut bad: std::collections::BTreeMap<usize, (usize, f64)> = Default::default();
            for (a, b) in o.chunks(2 + ST).zip(all.chunks(2 + ST)) { let m = |r: std::ops::Range<usize>| -> f64 { let t = a[r.clone()].iter().fold(0f64, |s, x| s.max(x.abs())); if t == 0. { 0. } else { a[r.clone()].iter().zip(&b[r]).map(|(x, y)| (x - y).abs()).fold(0., f64::max) / t } };
                if a == b { same += 1; } let top = |u: &[f64]| u.iter().fold(0f64, |s, x| s.max(x.abs())); if top(&b[3 + LA..3 + TA]) == 0. { continue; } for i in 0..NC { let e = m(3 + i * LA..3 + (i + 1) * LA); if e > 1e-9 { big.push(e); *bad.entry(i).or_insert((0, 0f64)) = { let o = bad.get(&i).copied().unwrap_or((0, 0.)); (o.0 + 1, o.1.max(top(&a[3 + i * LA..3 + (i + 1) * LA]) / top(&a[3 + LA..3 + TA]))) }; } else { worst = worst.max(e); } } if top(&b[3 + LA..3 + TA]) == 0. { continue; } worst = worst.max(m(3 + TA..2 + ST)); }
            big.sort_by(f64::total_cmp); println!("differences > 1e-9: {} items, median {:?}, largest {:?}", big.len(), big.get(big.len() / 2), &big[big.len().saturating_sub(5)..]); println!("rows of A with difference > 1e-9 (number: cases, largest fraction of the whole A): {bad:?}");
            println!("check against the reference: points {}, bit for bit {same}, largest difference of a row of A or of the whole Y {worst:.1e}", o.len() / (2 + ST)); } } }
    }
}
