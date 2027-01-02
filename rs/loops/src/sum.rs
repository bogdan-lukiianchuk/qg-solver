//! Contribution of gravitons and ghosts to S_C and S_D: T = 1/2 Tr[Y G] of order eps^2 on the wave, S = 240 T / p^4 (wave A, contribution to D) and 16 T / p^4 (wave B, contribution to C). The pole 1/p^2 from M_F is not subtracted.
//! There are six modes: five transverse (TT) and one scalar. T is decomposed into the TT loop (together with the direct terms), the scalar loop, the scalar - TT exchange and the ghosts.
use crate::{alg::*, cx::*, frame::*, func::*};
pub const WAVES: [[f64; 4]; 2] = [[0., 1., -1., 0.], [-3., 1., 1., 1.]];
pub const AMP: [f64; 2] = [240., 16.];
/// Directions of the transverse momentum: wave A needs three (the average is exact up to the fourth power), wave B one.
pub fn dirs(wave: usize) -> Vec<[f64; 3]> { if wave == 1 { return vec![[1., 0., 0.]]; } let f = 0.5 * (1. + 5f64.sqrt()); let n = (1. + f * f).sqrt(); vec![[0., 1. / n, f / n], [f / n, 0., 1. / n], [1. / n, f / n, 0.]] }
/// Nodes of each order are computed once per process: quick::sphere takes the rule at each k, and the root search cost more than the sums themselves.
pub fn gauss(n: usize) -> Vec<(f64, f64)> { static G: std::sync::RwLock<std::collections::BTreeMap<usize, Vec<(f64, f64)>>> = std::sync::RwLock::new(std::collections::BTreeMap::new()); if let Some(g) = G.read().unwrap().get(&n) { return g.clone(); } let g = legendre(n); G.write().unwrap().entry(n).or_insert(g).clone() }
fn legendre(n: usize) -> Vec<(f64, f64)> { (0..n).map(|i| { let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos(); let mut d = 1.; for _ in 0..100 { let (mut a, mut b) = (1., x); for k in 2..=n { let c = ((2 * k - 1) as f64 * x * b - (k - 1) as f64 * a) / k as f64; a = b; b = c; } if n == 1 { b = x; a = 1.; } d = n as f64 * (x * b - a) / (x * x - 1.); let s = b / d; x -= s; if s.abs() < 1e-15 { break; } } (x, 2. / ((1. - x * x) * d * d)) }).collect() }
/// Polar coordinates around q = 0. In radius the segments are refined at q = p, where q_j passes through zero (up to q = 0.6, 14 points per segment: with 8, S_D at p = 0.07 was off by 0.5-3). At q = 0.6-2.6 segments of 0.15 and 9 points: at s = 0.01 the propagator is narrow in q, and the error is amplified by the M_F pole. Beyond 2.6 the grid goes to q = p + 2.2: q itself is without a regulator there, but the neighbour q - p is still under it (cutting off at 2.6 at p = 1.4 shifted S_C by 6 units, and refining the grid does not see this). In angle the points are refined at the axis, and their number grows with p.
fn polar(p: f64, dens: f64) -> Vec<(f64, f64, f64)> {
    let n = |n: f64| gauss((n * dens).ceil() as usize); let mut cut = vec![0., 0.5 * p, p, 1.5 * p]; while cut[cut.len() - 1] * 1.8 < 0.55 { cut.push(cut[cut.len() - 1] * 1.8); } let far = cut[cut.len() - 1]; cut.extend([0.55, 0.7, 0.85, 1., 1.15, 1.3, 1.45, 1.6, 1.75, 1.9, 2.1, 2.35, 2.6].iter().filter(|x| **x > far + 0.05 || (**x < far && [0.5 * p, p, 1.5 * p].iter().all(|q| (*x - q).abs() > 0.05)))); cut.sort_by(f64::total_cmp);
    let (a, b) = (cut[cut.len() - 1], p + 2.2); if b > a { let k = ((b - a) / 0.3).ceil(); cut.extend((1..=k as i32).map(|i| a + (b - a) * i as f64 / k)); }
    let angle: Vec<(f64, f64)> = n(if p < 0.45 { 13. } else if p < 1.2 { 18. } else { 26. }).into_iter().map(|(x, w)| { let t = (x + 1.) / 2.; let h = std::f64::consts::FRAC_PI_2; (h * t * t, w * h * t) }).collect();
    cut.windows(2).flat_map(|c| { let (a, h) = (c[0], c[1] - c[0]); n(if a > 0.5 && a > 0.3 * p { 9. } else { 14. }).into_iter().map(move |(x, w)| (a + h * (x + 1.) / 2., w * h / 2.)) }).flat_map(|(r, u)| angle.iter().map(move |(t, v)| { let (x, y) = (r * t.cos(), r * t.sin()); (x, y, u * v * r * y * y * 8. / std::f64::consts::PI) })).collect()
}
/// Up to this p the grid is polar, above it rectangular.
const FLAT: f64 = 2.35;
/// Points (q_x, |q_perp|, weight): q_x > 0 with weight 2, measure d^4q / pi^2. dens is a factor of the number of points. The segment (a, b, n) is refined at a as t^2: the soft modes q -> 0 and q_j -> 0 give a contribution of order p^4 / q^2. Factor 1.3: without it S_C and S_D at p = 3.7-6 are off by 0.1-0.25, and this shifts D at zero by 1-2 %.
pub fn grid(p: f64, dens: f64) -> Vec<(f64, f64, f64)> {
    const Q: f64 = 2.5; if p < FLAT { return polar(p, dens); } let dens = 1.3 * dens; let line = |e: &[(f64, f64, f64)]| -> Vec<(f64, f64)> { e.iter().flat_map(|&(a, b, n)| gauss((n * dens).ceil() as usize).into_iter().map(move |(x, w)| { let t = (x + 1.) / 2.; (a + (b - a) * t * t, w * (b - a).abs() * t) })).collect() }; let h = (p / 2.).min(Q);
    let (x, y) = (line(&[(0., h, 12.), (p, p - h, 12.), (p, p + Q, 24.)]), line(&[(0., Q, 30.)]));
    x.iter().flat_map(|(x, u)| y.iter().map(move |(y, v)| (*x, *y, u * v * y * y * 8. / std::f64::consts::PI))).collect()
}
/// Points only where q itself or the neighbour q - p is soft (less than 2.5: beyond that Y = 0), refined towards the sphere on which the second of them equals k0, as sinh with width s: loops with a narrow dip of the TT denominator at k0. The second domain is needed by the pair terms Y[q, q_j]. Suitable for p >= k0: otherwise the neighbour q + p falls on the sphere too. nk, nq - nodes per segment in k and in angle.
pub fn near(p: f64, k0: f64, s: f64, nk: usize, nq: usize) -> Vec<(f64, f64, f64)> {
    const Q: f64 = 2.5; let (gk, gq) = (gauss(nk), gauss(nq)); let pi = std::f64::consts::PI; let mut o = vec![];
    // k is the hard momentum, q the soft one; in the first domain it is itself the point, in the second the neighbour, and |k| > Q, so as not to count twice
    for swap in [false, true] { let (lo, hi) = if swap { (Q.max(p - Q), p + Q) } else { ((p - Q).max(0.), (p * p + Q * Q).sqrt()) }; let mut e: Vec<f64> = [k0, p, Q - p].into_iter().filter(|e| *e > lo && *e < hi).chain([lo, hi]).collect(); e.sort_by(f64::total_cmp);
        for e in e.windows(2) { if e[1] - e[0] < 1e-9 { continue; } let (a, b) = (((e[0] - k0) / s).asinh(), ((e[1] - k0) / s).asinh()); for (t, u) in &gk { let t = 0.5 * (a + b + t * (b - a)); let k = k0 + s * t.sinh(); let wk = 0.5 * u * (b - a) * s * t.cosh(); let q0 = if !swap && k > p { (k * k - p * p).sqrt() } else { (p - k).abs() }; let q1 = Q.min(p + k); if q1 <= q0 { continue; }
            for (r, v) in &gq { let (sn, cs) = (0.5 * pi * r).sin_cos(); let q = 0.5 * (q0 + q1 + sn * (q1 - q0)); let x = (q * q + p * p - k * k) / (2. * p); let y = (q * q - x * x).max(0.).sqrt(); if y < 1e-12 { continue; } o.push((if swap { p - x } else { x }, y, wk * v * 0.25 * pi * cs * (q1 - q0) * k * q / (p * y) * y * y * 8. / pi)); } } } } o
}
/// Numbers per point and direction: order 1 - two neighbours of 36 elements, each has w, 6 C keys and 6 D keys; order 2 - traces over TT and scalar: w and 21 keys each. Then the -nabla^2 matrices (26 per neighbour and 2 traces) and the ghosts (frame::ghosts).
/// The number of cubic vertices in a table row: six with --features cubes, otherwise none.
pub const CU: usize = if cfg!(feature = "cubes") { 6 } else { 0 };
/// Coefficients of the cubes R^3, R S^2, R C^2, S^3, C S S, C^3; they enter the action only with --features cubes. Global to the process: change between runs, not during one.
pub static CUB: std::sync::RwLock<[f64; 6]> = std::sync::RwLock::new([0.; 6]);
pub const E1: usize = 1 + 2 * K1.len() + CU;
pub(crate) const E2: usize = 1 + 2 * K2.len() + CU;
pub const ONE: usize = 2 * 36 * E1 + 2 * E2;
pub const AUX: usize = 2 * 26 + 2 + 3;
/// Change on any edit of elements, modes or ghosts. A forgotten change is caught by recomputing one point at reading (Table::same), file corruption by the checksum at its end.
const VERSION: u64 = 0x716c6f6f70730004 ^ (CU as u64) << 16; // the table row depends on the build with cubes
fn hash(w: &[u64]) -> u64 { w.iter().fold(w.len() as u64, |h, v| (h ^ v).wrapping_mul(0x100000001b3).rotate_left(23)) }
/// Place and length of element b in the row.
fn size(b: usize) -> (usize, usize) { if b < 72 { (b * E1, E1) } else { (72 * E1 + (b - 72) * E2, E2) } }
/// Elements without identically zero columns (65-96 % of them): key - key number inside an element, start - boundaries of the elements (72 of order 1, then 2 of order 2).
#[derive(PartialEq, Debug, Clone)]
struct Pack { key: Vec<u32>, start: Vec<u32>, v: Vec<f64> }
impl Pack {
    /// A column is considered zero if at every point it is less than 1e-11 of the largest number of the same element at the same point (subtractions give 1e-13). It cannot be compared with the largest over the whole table: at q = 0 and q_j = 0 the elements grow as 1 / q, and real columns end up below the threshold.
    fn new(x: &[f64]) -> Pack { let mut some = vec![false; ONE]; for r in x.chunks_exact(ONE) { for b in 0..74 { let (at, n) = size(b); let big = r[at..at + n].iter().fold(0f64, |m, x| m.max(x.abs())); for i in at..at + n { some[i] |= r[i].abs() > 1e-11 * big; } } } let (mut key, mut start, mut col) = (vec![], vec![0], vec![]); for b in 0..74 { let (at, n) = size(b); for i in 0..n { if some[at + i] { key.push(i as u32); col.push(at + i); } } start.push(key.len() as u32); } let v = x.chunks_exact(ONE).flat_map(|r| col.iter().map(move |c| r[*c])).collect(); Pack { key, start, v } }
    fn row(&self, i: usize) -> &[f64] { let n = self.key.len(); &self.v[i * n..(i + 1) * n] }
    /// Row i with all columns.
    fn full(&self, i: usize) -> Vec<f64> { let mut o = vec![0.; ONE]; let r = self.row(i); for b in 0..74 { for k in self.start[b] as usize..self.start[b + 1] as usize { o[size(b).0 + self.key[k] as usize] = r[k]; } } o }
    /// Element b of row r at couplings k.
    fn dot(&self, r: &[f64], b: usize, k: &[f64]) -> f64 { let (a, e) = (self.start[b] as usize, self.start[b + 1] as usize); r[a..e].iter().zip(&self.key[a..e]).map(|(x, i)| x * k[*i as usize]).sum() }
}
/// Directory of tables for tests: a table depends only on these files and keys, so between runs it lies on disk, and an edit of any of them gives a new directory. Directories not touched for three days are removed.
#[cfg(test)]
fn store() -> &'static str { static D: std::sync::OnceLock<String> = std::sync::OnceLock::new(); D.get_or_init(|| { let code: [&[u8]; 5] = [include_bytes!("sum.rs"), include_bytes!("alg.rs"), include_bytes!("frame.rs"), include_bytes!("cx.rs"), include_bytes!("four.rs")]; let h = code.iter().flat_map(|c| c.iter().chain(&[0])).fold(CU as u64 ^ 0xcbf29ce484222325, |h, b| (h ^ *b as u64).wrapping_mul(0x100000001b3)); let all = std::env::temp_dir().join("qg_loops_tables"); let own = all.join(format!("{h:016x}")); let _ = std::fs::create_dir_all(&own); let _ = std::fs::write(own.join("used"), "1"); /* an empty write over an empty file does not change its time under Windows */
    for d in std::fs::read_dir(&all).into_iter().flatten().flatten() { let old = std::fs::metadata(d.path().join("used")).and_then(|m| m.modified()).is_ok_and(|t| t.elapsed().is_ok_and(|t| t.as_secs() > 3 * 86400)); if old && d.path() != own { let _ = std::fs::remove_dir_all(d.path()); } } own.to_str().unwrap().to_string() }) }
/// Table for tests: one per process, however many tests ask for it. Building it is almost all of their time.
#[cfg(test)]
pub(crate) fn shared(p: f64, wave: usize, ib: f64, dens: f64) -> std::sync::Arc<Table> { use std::sync::*; type One = Arc<OnceLock<Arc<Table>>>; static ALL: Mutex<Vec<([u64; 4], One)>> = Mutex::new(vec![]); let key = [p.to_bits(), wave as u64, ib.to_bits(), dens.to_bits()]; let one = { let mut all = ALL.lock().unwrap(); match all.iter().find(|x| x.0 == key) { Some(x) => x.1.clone(), None => { let x = One::default(); all.push((key, x.clone())); x } } }; one.get_or_init(|| Arc::new(Table::cached(store(), p, wave, ib, dens, 4))).clone() }
/// Table of one p and one wave: points, elements at s = 1 (c = 0) and their derivative with respect to c = (1 - s) / 2.
#[derive(Clone)]
pub struct Table { pub ib: f64, pub p: f64, pub wave: usize, pub at: Vec<(f64, f64, f64)>, pub nd: usize, el: Pack, dc: Pack, aux: Vec<f64> }
fn name1(m: usize) -> char { match m { 1 | 2 | 12 | 13 => 'p', 4 => 'i', 8 => 'o', 5 | 6 => 'o', _ => 'i' } }
fn name2(m: usize) -> char { match m { 3 | 12 => '0', 1 | 2 | 13 | 14 => 'p', 4 | 8 | 7 | 11 => 'q', 6 | 9 => '+', _ => '-' } }
/// Points with indices c (grid point * number of directions + direction) in four tracks.
pub fn lanes(at: &[(f64, f64, f64)], ds: &[[f64; 3]], c: &[usize]) -> [R4; 4] { std::array::from_fn(|a| std::array::from_fn(|l| { let n = c[l.min(c.len() - 1)]; let (x, y, _) = at[n / ds.len()]; if a == 0 { x } else { y * ds[n % ds.len()][a - 1] } })) }
/// Key numbers of the elements of orders 1 and 2 and of their derivatives with respect to c: the latter goes with leg 4 instead of the pair 4, 8, so its masks are translated into the masks of the pair.
fn numbers() -> &'static [Keys; 4] { static K: std::sync::OnceLock<[Keys; 4]> = std::sync::OnceLock::new(); K.get_or_init(|| { let pair = |m: usize| (m & 3) | if m & 4 != 0 { 12 } else { 0 }; [Keys::new(&name1, &K1), Keys::new(&|m| name1(pair(m)), &K1), Keys::new(&name2, &K2), Keys::new(&|m| name2(pair(m)), &K2)] }) }
/// Elements at four points.
pub fn point(q: &[R4; 4], p: f64, wave: usize, ib: f64) -> [Vec<R4>; 3] {
    let sc = WAVES[wave]; let f = Fr::new(q, p, sc); let m = modes(&f, ib); let (mut el, mut dc, mut aux) = (vec![], vec![], vec![]); let zero = [0.; L]; let pp: [R4; 4] = [[p; L], zero, zero, zero]; let neg = |k: &[R4; 4]| k.map(|r| r.map(|x| -x));
    let col = |o: usize, j: usize, n: usize| -> Vec<C4> { (0..16).map(|c| m.u[o].at(16 * j + c, n)).collect() }; let bar = |v: Vec<C4>| v.into_iter().map(|x| x.conj()).collect::<Vec<_>>();
    let push = |a: &Act, o: &mut Vec<R4>| { o.push(a.w); o.extend(&a.c); o.extend(&a.d); o.extend(&a.u); };
    let keys = numbers();
    for (j, leg) in [(0, 1), (2, 2)] { let k = [pp, neg(&pp), neg(q), f.k[j]]; let full = 12 | leg; let k3 = [k[0], k[1], std::array::from_fn(|a| std::array::from_fn(|l| k[2][a][l] + k[3][a][l])), k[3]];
        // for the element (a, b) everything except the masks with both modes depends only on a or only on b
        let (km, km3, dr) = (Mom::new(&k), Mom::new(&k3), Dress::new(&sc, leg)); let left: Vec<Ser> = (0..6).map(|a| { let mut h = ser(); h[4] = Some(bar(col(0, 1, 6 + a))); h[4 | leg] = Some(bar(col(1, j, 6 + a))); h }).collect(); let right: Vec<Ser> = (0..6).map(|b| { let mut h = ser(); h[8] = Some(col(0, j, 6 * j + b)); h[8 | leg] = Some(col(1, 1, 6 * j + b)); h }).collect();
        let mut bare = Parts::default(); bare.grow(&km, &dr.first(&ser()), leg, full); let half = |h: &Ser, m: usize| { let g = dr.first(h); let mut p = bare.clone(); p.grow(&km, &g, m | leg, full); (g, p) }; let (gl, gr): (Vec<_>, Vec<_>) = (left.iter().map(|h| half(h, 4)).collect(), right.iter().map(|h| half(h, 8)).collect()); let mut wave = Parts::default(); wave.grow(&km3, &dr.second(&ser()), leg, 4 | leg);
        for (hl, (gl, pl)) in left.iter().zip(&gl) { for (hr, (gr, pr)) in right.iter().zip(&gr) { let mut g = gl.clone(); for m in [8, 8 | leg] { g[m] = gr[m].clone(); } let mut p = pl.join(pr); p.grow(&km, &g, full, full); push(&p.act(&km, full, &keys[0]), &mut el);
            let mut h = hl.clone(); for m in [8, 8 | leg] { h[m] = hr[m].clone(); } let c = dr.second(&h); let mut p = wave.clone(); p.grow(&km3, &c, 4 | leg, 4 | leg); push(&p.act(&km3, 4 | leg, &keys[1]), &mut dc); } } }
    let k = [pp, neg(&pp), neg(q), *q]; let k3 = [pp, neg(&pp), [zero; 4], *q]; let (km, km3, dr) = (Mom::new(&k), Mom::new(&k3), Dress::new(&sc, 3)); let (mut bare, mut bare3) = (Parts::default(), Parts::default()); bare.grow(&km, &dr.first(&ser()), 3, 15); bare3.grow(&km3, &dr.second(&ser()), 3, 7); let whole = |bare: &Parts, km: &Mom, g: &Ser, full: usize, keys: &Keys| { let mut p = bare.clone(); p.grow(km, g, full, full); p.act(km, full, keys) };
    for part in [0..5, 5..6] { let mut s = [vec![zero; E2], vec![zero; E2]]; for a in part { let n = 6 + a; let mut h = ser(); h[4] = Some(bar(col(0, 1, n))); h[6] = Some(bar(col(1, 2, n))); h[5] = Some(bar(col(1, 0, n))); h[7] = Some(bar(col(2, 1, n))); h[8] = Some(col(0, 1, n)); h[9] = Some(col(1, 2, n)); h[10] = Some(col(1, 0, n)); h[11] = Some(col(2, 1, n));
        let mut t = [vec![], vec![]]; push(&whole(&bare, &km, &dr.first(&h), 15, &keys[2]), &mut t[0]); push(&whole(&bare3, &km3, &dr.second(&h), 7, &keys[3]), &mut t[1]); for (s, t) in s.iter_mut().zip(&t) { for (s, t) in s.iter_mut().zip(t) { for l in 0..L { s[l] += t[l]; } } } } let [a, b] = s; el.extend(a); dc.extend(b); }
    for j in [0, 2] { for a in 0..5 { for b in 0..5 { aux.push(m.b[1].at(6 + a, 6 * j + b).re); } } aux.push(m.b[1].at(11, 6 * j + 5).re); } let mut tr = [0.; L]; for a in 0..5 { let x = m.b[2].at(6 + a, 6 + a).re; for l in 0..L { tr[l] += x[l]; } } aux.push(tr); aux.push(m.b[2].at(11, 11).re);
    aux.extend(ghosts(&f, ib)); [el, dc, aux]
}
/// Contractions of the elements of the tensor wave, averaged over its polarization (tr h = 0), for the neighbour k + p: for the TT and scalar branches the products x_i x_j (i <= j) of the numbers x = [w, C.. K1, D.. K1 at c = 0; the same - derivative with respect to c; -nabla^2], then the traces of order 2 [numbers E2; derivative with respect to c; -nabla^2] and three numbers of the ghosts; at the end the products x_i x_j of the exchange: mode k is TT, the neighbour scalar, and the other way round.
pub fn forms(p: f64, at: (f64, f64)) -> Vec<f64> {
    let ds = dirs(0); let n = 2 * E1 + 1; let mut o = vec![0.; 2 * (n * (n + 1) / 2 + 2 * E2 + 1) + 3 + n * (n + 1)];
    for d in 0..ds.len() { let [el, dc, aux] = point(&lanes(&[(at.0, at.1, 0.)], &ds, &[d]), p, 0, 0.); let k = 1. / ds.len() as f64; let mut i = 0;
        for tl in 0..2 { let mut sq = vec![0.; n * (n + 1) / 2]; for m in 0..36 { let (l, r) = (m / 6, m % 6); if (l == 5) as usize != tl || (r == 5) as usize != tl { continue; } let s = (36 + m) * E1; let b = 26 + if tl == 1 { 25 } else { 5 * l + r }; let x: Vec<f64> = (0..E1).map(|j| el[s + j][0]).chain((0..E1).map(|j| dc[s + j][0])).chain([aux[b][0]]).collect(); let mut t = 0; for a in 0..n { for b in a..n { sq[t] += x[a] * x[b]; t += 1; } } }
            let s = 72 * E1 + tl * E2; for v in sq.into_iter().chain((0..E2).map(|j| el[s + j][0])).chain((0..E2).map(|j| dc[s + j][0])).chain([aux[52 + tl][0]]) { o[i] += k * v; i += 1; } }
        for j in 0..3 { o[i + j] += k * aux[54 + j][0]; } i += 3;
        for tl in 0..2 { for m in 0..36 { let (l, r) = (m / 6, m % 6); if (l == 5) as usize != tl || (r == 5) as usize == tl { continue; } let s = (36 + m) * E1; let x: Vec<f64> = (0..E1).map(|j| el[s + j][0]).chain((0..E1).map(|j| dc[s + j][0])).chain([0.]).collect(); let mut t = i; for a in 0..n { for b in a..n { o[t] += k * x[a] * x[b]; t += 1; } } } i += n * (n + 1) / 2; } }
    o
}
/// Flat scalar mode h = al (1 - n n) + be n n at div h = grad tr h / ib: be = 3 al / (ib - 1). The action sees only al, so both coefficients -1/4 (w) and -3/4 (C) are multiplied by 12 al^2 / (3 al^2 + be^2).
pub fn norm(ib: f64) -> f64 { assert!(ib == 0. || (4. / ib - 1. < 3. && (4. / ib).abs() > 1e-9), "gauge: b < 3 and b != -1 are needed"); 12. / (3. + 9. / ((ib - 1.) * (ib - 1.))) }
/// Beyond this z the added term of the regulator e^{-z^2} is less than 1e-17.
pub(crate) const TOP: f64 = 6.3;
/// Couplings prepared for summation: series of C, D, rho and Y of both branches (0 - TT, 1 - scalar) and the ghost functions.
pub struct Ready<'a> { pub x: &'a State, /** the denominators of both branches do not change sign; otherwise the sum passes through a pole and means nothing */ pub clean: bool, ib: f64, top: f64, c: Series, d: Series, pub(crate) rho: [Series; 2], pub(crate) y: [Series; 2], gh: Series }
impl State {
    /// top is the largest z under the integral and among the external momenta.
    pub fn ready(&self, ib: f64, top: f64) -> Ready<'_> { self.with(self, [1., 0.], ib, top) }
    /// Response of the loops to the rates of the couplings v (d w / dt, dC / dt, dD / dt at constant z): S is linear in y, and the rates enter y as rho[v]. Sign and factor - as in y = 4 rho - 2 z rho' + rho[v].
    pub fn speed(&self, v: &State, ib: f64, top: f64) -> Ready<'_> { let mut o = self.ready(ib, top); let r = v.ready(ib, top).rho; o.y = r; o.gh = Series::new(&Fun::constant(0.), TOP + 1., 1., |_| con(0.)); o }
    /// The regulator is built not from the couplings themselves but from the given couplings by and the factor g[0] with g[1] = dln g / dln k (the "clean" regulator, 0910.5390): then the rates of the couplings do not enter the loops. At by = self, g = [1, 0] it is the usual one.
    pub fn with(&self, by: &State, g: [f64; 2], ib: f64, top: f64) -> Ready<'_> {
        let r = [Reg { f: &by.d, w: by.w, a: 0.5, b: 0.5, reg: self.reg }, Reg { f: &by.c, w: by.w, a: -0.25 * norm(ib), b: -0.75 * norm(ib), reg: self.reg }];
        let mut o = Ready { x: self, clean: true, ib, top, c: Series::new(&self.c, top, f64::INFINITY, |z| self.c.jet(&var(z))), d: Series::new(&self.d, top, f64::INFINITY, |z| self.d.jet(&var(z))), rho: r.each_ref().map(|r| Series::new(r.f, TOP + 1., 1., |z| mulk(&r.at(z).0, g[0]))), y: r.each_ref().map(|r| Series::new(r.f, TOP + 1., 1., |z| { let (a, y) = r.at(z); mulk(&add(&y, &mulk(&a, g[1])), g[0]) })), gh: ghost_series(self.reg) };
o.clean = o.positive(top); o
    }
}
/// Series of the ghosts: regulator factor 2 (1 + 2 z^2) reg e^{-z^2} / (z + reg e^{-z^2}).
fn ghost_series(reg: f64) -> Series { Series::new(&Fun::constant(0.), TOP + 1., 1., |z| { let v = var(z); let e = mulk(&exp(&mulk(&mul(&v, &v), -1.)), reg); mulk(&div(&mul(&add(&con(1.), &mulk(&mul(&v, &v), 2.)), &e), &add(&v, &e)), 2.) }) }
impl<'a> Ready<'a> {
    /// From ready series of C, D, rho and Y of both branches.
    pub(crate) fn of(x: &'a State, ib: f64, top: f64, sure: f64, c: Series, d: Series, rho: [Series; 2], y: [Series; 2]) -> Ready<'a> { let mut o = Ready { x, clean: true, ib, top, c, d, rho, y, gh: ghost_series(x.reg) }; o.clean = o.positive(sure); o }
    /// The denominators of both branches do not change sign.
    fn positive(&self, sure: f64) -> bool { let a = |z: f64| -> [f64; 2] { let k = self.kin(z).0; if z < TOP { [k[0] + self.rho[0].at(z), k[1] + self.rho[1].at(z)] } else { k } }; let first = a(0.).map(|x| x > 0.); self.c.edge.iter().copied().filter(|z| *z <= sure).chain([sure]).chain((0..(TOP / 0.02) as usize).map(|i| 0.02 * i as f64)).all(|z| { let v = a(z); v[0].is_finite() && v[1].is_finite() && (v[0] > 0.) == first[0] && (v[1] > 0.) == first[1] }) }
    /// Value and two derivatives of C and D.
    pub(crate) fn three(&self, z: f64) -> [[f64; 3]; 2] { [self.c.three(z), self.d.three(z)] }
}
impl Ready<'_> {
    /// Gauge in which the couplings were prepared.
    pub fn ib(&self) -> f64 { self.ib }
    /// C, D, A_T, A_S, Y_T, Y_S at z.
    pub fn four(&self, z: f64) -> (f64, f64, f64, f64, f64, f64) { let (c, d) = if z < self.top { (self.c.at(z), self.d.at(z)) } else { (self.x.c.at(z), self.x.d.at(z)) }; let w = self.x.w; let n = norm(self.ib); let k = [0.5 * (self.x.m + z * (w + d * z)), 0.5 * self.x.m - 0.25 * n * z * (w + 3. * c * z)]; if z < TOP { (c, d, k[0] + self.rho[0].at(z), k[1] + self.rho[1].at(z), self.y[0].at(z), self.y[1].at(z)) } else { (c, d, k[0], k[1], 0., 0.) } }
    /// D'(z).
    pub fn slope(&self, z: f64) -> f64 { self.x.d.jet(&var(z))[1] }
    /// Shift of the singular point: at zero -1920 pi^2 z D' = S_D turns into -1920 pi^2 (z + eps) D' = g(z), because S_D itself contains D'(z) (D stands between the Ric tensors, the connection of the wave shifts its argument). eps = -1/(32 pi^2) int z^2 dz (5/3 Y_T / A_T^2 + 1/12 Y_S / A_S^2), A are the denominators.
    pub fn eps(&self) -> f64 { assert!(self.ib.abs() < 0.04, "eps is derived for the gauge tr h = 0"); -self.line(|z| { let (k, _) = self.kin(z); let a = [k[0] + self.rho[0].at(z), k[1] + self.rho[1].at(z)]; z * z * (5. / 3. * self.y[0].at(z) / (a[0] * a[0]) + self.y[1].at(z) / (12. * a[1] * a[1])) }) / (32. * std::f64::consts::PI.powi(2)) }
    /// The coefficient of D'(z) in S_D at any z, over 1920 pi^2 (Bend::at); at z = 0 it is eps.
    pub fn bend(&self) -> Bend { assert!(self.ib.abs() < 0.04, "eps is derived for the gauge tr h = 0"); let g = gauss(24); let at = [0., 0.05, 0.2, 0.5, 1., 1.6, 2.4, 3.6, TOP].windows(2).flat_map(|e| g.iter().map(move |(t, q)| (e[0] + (e[1] - e[0]) * (t + 1.) / 2., q * (e[1] - e[0]) / 2.))).map(|(z, q)| { let (k, _) = self.kin(z); let v = |i: usize| q * self.y[i].at(z) / (k[i] + self.rho[i].at(z)).powi(2); (z, v(0), v(1)) }).collect(); Bend { at, c: 0.5 * (1. - self.x.s) } }
    /// M_F of gravitons and ghosts by one integral (derivation on S^4 - descent::mf): 3 int dz [h Y/k - z n Y g/k^2] over the branches, k = 2A is the denominator, g = dk/dR on the sphere, n = 5 and 1, h is the R term in the heat kernel. Through it, not through the pole 1/p^2 of the sums themselves: the estimate of the pole from momenta 0.02-0.05 is noisy, and in S_D the error enters as 10/p^2.
    pub fn mf(&self) -> f64 {
        let x = self.x; let b = 4. / self.ib - 1.; let t = 1. / (1. + 3. / (b * b)); let up = 2. * t / 3.; let (c0, d0) = (x.c.at(0.), x.d.at(0.)); let ins = 0.5 * (1. - x.s) * x.w;
        let g = gauss(16); let line = [0., 0.03, 0.06, 0.1, 0.15, 0.22, 0.32, 0.45, 0.62, 0.82, 1.02, 1.22, 1.42, 1.65, 1.9, 2.15, 2.5f64].windows(2).flat_map(|c| g.iter().map(move |(t, w)| { let y = c[0] + (c[1] - c[0]) * (t + 1.) / 2.; (y * y, y * w * (c[1] - c[0])) }));
        let be = (1. + b) / 4.; let ghost = -6. * (7. / 12. + 0.25 / (1. - be) - 0.125 / (1. - 2. * be + 4. * be * be));
        line.map(|(z, q)| {
            let k = self.kin(z).0; let (c, d) = (self.c.two(z), self.d.two(z)); let gs = [2. * x.w / 3. + z * (c0 + d0 / 6. + d.0 / 3.), curl(b, up, [-x.m, x.w, c0, d0], z, c, d)];
            let part: f64 = (0..2).map(|i| { let (n, h) = [(5., -5. / 6.), (1., up + 1. / 6.)][i]; let (k, y) = (2. * (k[i] + self.rho[i].at(z)), 2. * self.y[i].at(z)); y * (h / k - z * n * (gs[i] - ins) / (k * k)) }).sum();
            q * (3. * part + ghost * self.gh.at(z))
        }).sum()
    }
    /// Contribution of gravitons to the vacuum energy, 128 pi^2 u = S_U: int z dz (5 Y_T / A_T + Y_S / A_S - 4 W), W = d_t P / P are the ghosts.
    pub fn vac(&self) -> f64 { self.line(|z| { let (k, _) = self.kin(z); z * (5. * self.y[0].at(z) / (k[0] + self.rho[0].at(z)) + self.y[1].at(z) / (k[1] + self.rho[1].at(z)) - 4. * self.gh.at(z)) }) }
    /// Constant part of S_D of gravitons at large p - a trace of the fact that the regulator stands between the projectors onto TT and scalar: 10 int dz [rho' / A (4 - (2 z A' + 4 rho - 2 z rho') / A)] over the scalar branch, A(z) = m / 2 + K(P(z)). The crate descent with QG_TILT = z0 subtracts it with weight z^2 / (z^2 + z0^2).
    /// L, Q, G of the expansion of S_C at zero: S_C = L dC + Q (dC^2 + dC dD / 3 + dD^2 / 18) + G z C' + [B(p) - B(0)] C(z)^2 + 192 pi^2 eps D' + .. (docs/formulas.md, 2.2; tr h = 0).
    pub fn steep(&self) -> [f64; 3] {
        let x = self.x; let c = 0.5 * (1. - x.s); let k = |z: f64, i: usize| (2. * (self.kin(z).0[i] + self.rho[i].at(z)), 2. * self.y[i].at(z)); let nh = [(5., -5. / 6.), (1., 5. / 6.)]; let xi = |z: f64| [z, -0.5 * z]; let chi = [2. / 3. - c, 1. / 6. - c];
        let q = 36. * self.line(|z| (0..2).map(|i| { let (k, y) = k(z, i); z * nh[i].0 * y * xi(z)[i].powi(2) / k.powi(3) }).sum());
        let l = 36. * self.line(|z| { let (f, d) = (self.c.two(z), self.d.two(z)); let t = [2. * x.w / 3. + z * d.0 / 3. - c * x.w, x.w / 6. - 1.5 * z * f.0 + z * d.0 / 12. - z * z * (f.1 + d.1 / 6.) - c * x.w]; (0..2).map(|i| { let ((k, y), (n, h), v) = (k(z, i), nh[i], xi(z)[i]); -(h * v + z * n * chi[i]) * y / (k * k) + 2. * z * n * y * t[i] * v / k.powi(3) + 0.5 * x.s * z * n * y / (k * k) }).sum() }) + 2. * (x.c.at(0.) + x.d.at(0.) / 6.) * q;
        let g = 72. * self.line(|z| { let (a, b) = (k(z, 0), k(z, 1)); z * (1.25 * (1. - c) * a.1 / (a.0 * a.0) + (0.25 * (1. - c) - 3. / 16.) * b.1 / (b.0 * b.0)) }); [l, q, g]
    }
    /// bubble(p -> 0) = 180 int z^3 dz y_T / kappa_T^3.
    pub fn b0(&self) -> f64 { 180. * self.line(|z| 2. * self.y[0].at(z) * (z / (2. * (self.kin(z).0[0] + self.rho[0].at(z)))).powi(3)) }
    /// closed::bubble without the factor C(p^2)^2, with the regulator of these couplings.
    pub fn bubble(&self, p: f64, dens: f64) -> f64 { let s = self.x.s; let ay = |z: f64| if z < TOP { (self.kin(z).0[0] + self.rho[0].at(z), self.y[0].at(z)) } else { (self.kin(z).0[0], 0.) }; 18. * grid(p, dens).iter().map(|(x, r, w)| { let k = x * x + r * r; let (a, y) = ay(k); [-p, p].iter().map(|d| { let u = x + d; let q = u * u + r * r; let t = (x * u + r * r) / (k * q).sqrt(); let u = s * (k * q).sqrt() * (1. - t * t); let b2 = (0.25 - s) * p * p - 0.25 * (k + q); let (b1, b0) = (b2 * t + 0.5 * u, b2 * (1. + 2. * t * t) / 3. + 2. / 3. * u * t); y / (a * a * ay(q).0) * (2. * b2 * b2 + 2. * b1 * b1 + b0 * b0) }).sum::<f64>() * w }).sum::<f64>() }
    /// Smallest in absolute value denominators 2A of both branches under the regulator.
    pub fn least(&self) -> [f64; 2] { [0, 1].map(|i| (0..(TOP / 0.01) as usize).map(|n| { let z = 0.01 * n as f64; 2. * (self.kin(z).0[i] + self.rho[i].at(z)).abs() }).fold(f64::INFINITY, f64::min)) }
    /// For any Y: J = 10 int dz [Y' / A - rho' Y / A^2], derivative 10 int rho' / A with respect to the regulator; at Y = 4 rho - 2 z rho' this is the formula above after integration by parts.
    pub fn tilt(&self) -> f64 { 10. * self.line(|z| { let (k, d) = self.kin(z); let _ = d; let (r, r1) = self.rho[1].two(z); let (y, y1) = self.y[1].two(z); let g = k[1] + r; (y1 - r1 * y / g) / g }) }
    /// m / 2 + K(z) of both branches and K' of the scalar one.
    fn kin(&self, z: f64) -> ([f64; 2], f64) { let (x, n) = (self.x, norm(self.ib)); let (c, c1) = self.c.two(z); ([0.5 * (x.m + z * (x.w + self.d.at(z) * z)), 0.5 * x.m - 0.25 * n * z * (x.w + 3. * c * z)], -0.25 * n * (x.w + 6. * c * z + 3. * c1 * z * z)) }
    fn line(&self, f: impl Fn(f64) -> f64) -> f64 { let g = gauss(24); [0., 0.05, 0.2, 0.5, 1., 1.6, 2.4, 3.6, TOP].windows(2).flat_map(|c| g.iter().map(move |(t, w)| (c[0] + (c[1] - c[0]) * (t + 1.) / 2., w * (c[1] - c[0]) / 2.))).map(|(z, q)| q * f(z)).sum() }
}
/// d kappa/dR of the scalar mode on S^4 at R = 0: x = (u, w, C(0), D(0)), c and d are the value and derivative of C, D in z, up is the fraction 2/3 by which z is shifted from the eigenvalue.
fn curl(b: f64, up: f64, x: [f64; 4], z: f64, c: (f64, f64), d: (f64, f64)) -> f64 {
    type Du = [f64; 2]; let mul = |a: Du, b: Du| -> Du { [a[0] * b[0], a[0] * b[1] + a[1] * b[0]] }; let add = |a: Du, b: Du| -> Du { [a[0] + b[0], a[1] + b[1]] }; let k = |a: Du, q: f64| -> Du { a.map(|v| v * q) }; let [u, w, c0, d0] = x; let r = [0., 1.];
    let l = [z, up]; let m = [z, up - 1. / 3.]; let al = k(m, -0.75 / b); let om = add(al, k(l, 0.25)); let n = add(k(mul(l, m), 0.75), k(mul(al, al), 4.)); let (c, d1, d2) = ([c.0, c.1 * up], [d.0, d.1 * up], [d.0, d.1 * (up - 2. / 3.)]);
    let f = [2. * u, -2. * w]; let f1 = [-2. * w, -2. * c0 - d0 / 3.]; let f2 = add(k(c, -2.), k(d1, -1. / 3.)); let e = add(k(f, 0.5), k(mul(f1, r), -0.25)); let s = add(k(l, 3.), k(r, -1.)); let om2 = mul(om, om);
    let a = mul(e, add(k(mul(l, l), 0.5), k(mul(r, l), -0.25))); let g = mul(mul(e, l), om); let h = add(f, add(mul(f1, add(k(l, 1.5), k(r, -1.))), k(mul(f2, mul(s, s)), 0.5)));
    let q = add(add(k(a, -1.), k(g, -2.)), add(k(mul(om2, h), 2.), k(mul(mul(d2, mul(l, m)), om2), 3.))); (q[1] - q[0] / n[0] * n[1]) / n[0]
}
/// Largest z under the integral at external momentum p.
pub fn top(p: f64) -> f64 { let q = p + 2.5; (p + q).powi(2) + 2.5 * 2.5 + 0.1 }
/// w and divided differences of C and D by keys: in the same order as the numbers of an element.
pub(crate) fn keys<const N: usize>(x: &Ready, ks: &[&str], val: &dyn Fn(char) -> (f64, f64, f64)) -> [f64; N] { let mut o = [0.; N]; o[0] = x.x.w; let l = ks.len(); for (n, k) in ks.iter().enumerate() { let (mut a, mut c, mut d) = ([0.; 3], [0.; 3], [0.; 3]); let m = k.len(); for (i, ch) in k.chars().enumerate() { (a[i], c[i], d[i]) = val(ch); } o[1 + n] = x.c.dd(&a[..m], &c[..m]); o[1 + l + n] = x.d.dd(&a[..m], &d[..m]); } if CU > 0 { o[1 + 2 * l..].copy_from_slice(&*CUB.read().unwrap()); } o }
/// Grid, header and file of the table in directory dir.
fn place(dir: &str, p: f64, wave: usize, ib: f64, dens: f64) -> (Vec<(f64, f64, f64)>, Vec<u64>, std::path::PathBuf) { let at = grid(p, dens); let head: Vec<u64> = [VERSION, wave as u64, p.to_bits(), ib.to_bits(), dens.to_bits(), at.iter().fold(at.len() as u64, |h, (x, y, w)| [x, y, w].iter().fold(h, |h, v| (h ^ v.to_bits()).wrapping_mul(0x100000001b3)))].to_vec(); let f = std::path::Path::new(dir).join(format!("loops_{p}_{wave}_{:.4}_{dens}.bin", ib)); (at, head, f) }
impl Table {
    /// Whether a row from the middle of the table agrees with one recomputed now.
    fn same(&self) -> bool { let n = self.at.len() * self.nd / 2; let v = point(&lanes(&self.at, &dirs(self.wave), &[n]), self.p, self.wave, self.ib); let near = |a: &[f64], b: &[R4]| { let big = b.iter().fold(0f64, |m, x| m.max(x[0].abs())); a.iter().zip(b).all(|(a, b)| (a - b[0]).abs() <= 1e-9 * big) }; [&self.el, &self.dc].iter().zip(&v).all(|(p, v)| { let r = p.full(n); (0..74).all(|b| { let (at, l) = size(b); near(&r[at..at + l], &v[at..at + l]) }) }) && near(&self.aux[n * AUX..(n + 1) * AUX], &v[2]) }
    pub fn new(p: f64, wave: usize, ib: f64, dens: f64, threads: usize) -> Table { Table::on(p, wave, ib, grid(p, dens), threads) }
    /// The same on own points (q_x > 0, |q_perp|, weight), measures as in grid.
    pub fn on(p: f64, wave: usize, ib: f64, at: Vec<(f64, f64, f64)>, threads: usize) -> Table {
        let ds = dirs(wave); let nd = ds.len(); let next = std::sync::atomic::AtomicUsize::new(0); let jobs: Vec<Vec<usize>> = (0..at.len() * nd).collect::<Vec<_>>().chunks(L).map(|c| c.to_vec()).collect();
        let done: Vec<(usize, [Vec<R4>; 3])> = std::thread::scope(|s| { let h: Vec<_> = (0..threads.max(1)).map(|_| s.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); let Some(c) = jobs.get(i) else { return o }; let q = lanes(&at, &ds, c); o.push((i, point(&q, p, wave, ib))); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() });
        let n = at.len() * nd; let mut t = [vec![0.; n * ONE], vec![0.; n * ONE], vec![0.; n * AUX]]; for (i, v) in done { for (l, k) in jobs[i].iter().enumerate() { for ((o, v), n) in t.iter_mut().zip(&v).zip([ONE, ONE, AUX]) { for (o, v) in o[k * n..(k + 1) * n].iter_mut().zip(v) { *o = v[l]; } } } } let [el, dc, aux] = t; Table { ib, p, wave, at, nd, el: Pack::new(&el), dc: Pack::new(&dc), aux }
    }
    /// Table from the directory cached; None - it is not there, the file is corrupted or the elements were computed by other code.
    pub fn stored(dir: &str, p: f64, wave: usize, ib: f64, dens: f64) -> Option<Table> {
        let (at, head, f) = place(dir, p, wave, ib, dens); let nd = dirs(wave).len(); let n = at.len() * nd;
        if let Ok(b) = std::fs::read(&f) { let w: Vec<u64> = b.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect(); if b.len() % 8 == 0 && w.len() > head.len() + 2 && w[..head.len()] == head[..] && w[w.len() - 1] == hash(&w[..w.len() - 1]) { let w = &w[..w.len() - 1]; let mut at0 = head.len(); let mut take = |n: usize| { at0 += n; w.get(at0 - n..at0) }; let mut pack = || -> Option<Pack> { let k = take(1)?[0] as usize; let key: Vec<u32> = take(k)?.iter().map(|x| *x as u32).collect(); let start = take(75)?.iter().map(|x| *x as u32).collect(); let v = take(k.checked_mul(n)?)?.iter().map(|x| f64::from_bits(*x)).collect(); Some(Pack { key, start, v }) }; if let (Some(el), Some(dc)) = (pack(), pack()) { if let Some(a) = take(n * AUX) { let aux = a.iter().map(|x| f64::from_bits(*x)).collect(); if at0 == w.len() { let t = Table { ib, p, wave, at: at.clone(), nd, el, dc, aux }; if t.same() { return Some(t); } eprintln!("{}: the elements changed", f.display()); } } } } }
        None
    }
    /// The same with a disk cache: the table depends only on p, wave, b and dens, not on s, couplings and regulator. Reading is hundreds of times faster than computing.
    pub fn cached(dir: &str, p: f64, wave: usize, ib: f64, dens: f64, threads: usize) -> Table {
        if dir.is_empty() { return Table::new(p, wave, ib, dens, threads); } if let Some(t) = Table::stored(dir, p, wave, ib, dens) { return t; } let (_, head, f) = place(dir, p, wave, ib, dens);
        let t = Table::new(p, wave, ib, dens, threads); let mut o = head; for p in [&t.el, &t.dc] { o.push(p.key.len() as u64); o.extend(p.key.iter().chain(&p.start).map(|x| *x as u64)); o.extend(p.v.iter().map(|x| x.to_bits())); } o.extend(t.aux.iter().map(|x| x.to_bits())); o.push(hash(&o)); let tmp = f.with_extension(format!("{}.tmp", std::process::id())); let b: Vec<u8> = o.iter().flat_map(|x| x.to_le_bytes()).collect(); if let Err(e) = std::fs::create_dir_all(dir).and_then(|_| std::fs::write(&tmp, b)).and_then(|_| std::fs::rename(&tmp, &f)) { eprintln!("cache not written: {e}"); let _ = std::fs::remove_file(&tmp); } t
    }
    /// Largest difference of two tables of one grid, as a fraction of the largest number of the row; NaN - tables of different kinds. For cross-checking new code with old.
    pub fn differ(&self, o: &Table) -> f64 { if self.at != o.at || self.el.key != o.el.key || self.dc.key != o.dc.key { return f64::NAN; } let row = |a: &[f64], b: &[f64]| { let m = a.iter().filter(|x| x.is_finite()).fold(0f64, |m, x| m.max(x.abs())); a.iter().zip(b).fold(0f64, |d, (a, b)| if a == b || a.to_bits() == b.to_bits() { d } else { let e = (a - b).abs() / m; if e.is_nan() { f64::INFINITY } else { d.max(e) } }) }; (0..self.at.len() * self.nd).map(|i| row(self.el.row(i), o.el.row(i)).max(row(self.dc.row(i), o.dc.row(i))).max(row(&self.aux[i * AUX..(i + 1) * AUX], &o.aux[i * AUX..(i + 1) * AUX]))).fold(0., f64::max) }
    pub fn bytes(&self) -> usize { 8 * (self.el.v.len() + self.dc.v.len() + self.aux.len()) }
    /// S without subtraction of the pole by parts: TT loop, scalar loop, exchange, ghosts.
    pub fn parts(&self, x: &Ready, threads: usize) -> [f64; 4] { self.batch(&[x], threads)[0] }
    /// The same for several states in one pass over the table: the time of the Jacobian went into reading tables from memory, not into computing.
    pub fn batch(&self, xs: &[&Ready], threads: usize) -> Vec<[f64; 4]> {
        let next = std::sync::atomic::AtomicUsize::new(0); let size = if xs.len() > 1 { 8 } else { 64 }; let mut t = vec![[0.; 4]; xs.len()]; let mut part: Vec<(usize, Vec<[f64; 4]>)> = std::thread::scope(|s| { let h: Vec<_> = (0..threads.max(1)).map(|_| s.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i * size >= self.at.len() { return o; } o.push((i, xs.iter().map(|x| self.some(x, i * size..((i + 1) * size).min(self.at.len()))).collect())); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() });
        part.sort_by_key(|p| p.0); for (_, p) in part { for (t, p) in t.iter_mut().flatten().zip(p.iter().flatten()) { *t += p; } } t
    }
    fn some(&self, x: &Ready, range: std::ops::Range<usize>) -> [f64; 4] {
        assert!(x.ib == self.ib, "the couplings were prepared at another b"); assert!(x.clean, "the denominator changes sign: the sum passes through a pole"); let (st, c, pp) = (x.x, 0.5 * (1. - x.x.s), self.p * self.p); let mut t = [0.; 4]; let ext = [x.c.at(pp), x.d.at(pp), x.c.at(0.), x.d.at(0.)];
        for n in range { let (qx, y, wt) = &self.at[n];
            let z = [(qx - self.p).powi(2) + y * y, qx * qx + y * y, (qx + self.p).powi(2) + y * y]; let v: [(f64, f64); 3] = z.map(|z| (x.c.at(z), x.d.at(z)));
            // [point][branch]: rho and Y with derivatives; beyond TOP the regulator is zero
            let r = z.map(|z| [0, 1].map(|i| if z < TOP { (x.rho[i].two(z), x.y[i].two(z)) } else { ((0., 0.), (0., 0.)) })); let ks = [0.5, -0.25 * norm(self.ib), -0.75 * norm(self.ib)]; let g: [[f64; 2]; 3] = std::array::from_fn(|n| { let (z, r) = (z[n], &r[n]); [1. / (0.5 * st.m + ks[0] * z * (st.w + v[n].1 * z) + r[0].0.0), 1. / (0.5 * st.m + z * (ks[1] * st.w + ks[2] * v[n].0 * z) + r[1].0.0)] }); let w = z.map(|z| if z < TOP { x.gh.two(z) } else { (0., 0.) });
            // [neighbour][branch]: rho[q, q_j], rho[q, q_j, q], Y[..], Y[...]
            let two = |s: &Series, a: f64, b: f64, fa, fb| if a.max(b) < TOP { s.pair(a, b, fa, fb) } else { let d = (fb.0 - fa.0) / (b - a); (d, (d - fa.1) / (b - a)) }; let two = |s: &Series, a: f64, b: f64, fa: (f64, f64), fb: (f64, f64)| if a == b { if a < TOP { s.pair(a, b, fa, fb) } else { (0., 0.) } } else { two(s, a, b, fa, fb) };
            let dr: [[(f64, f64, f64, f64); 2]; 2] = std::array::from_fn(|j| { let (a, b) = (z[1], z[2 * j]); std::array::from_fn(|i| { let (p, q) = (&r[1][i], &r[2 * j][i]); let (u, v) = (two(&x.rho[i], a, b, p.0, q.0), two(&x.y[i], a, b, p.1, q.1)); (u.0, u.1, v.0, v.1) }) }); let dw: [f64; 2] = std::array::from_fn(|j| two(&x.gh, z[1], z[2 * j], w[1], w[2 * j]).1);
            let k1: [[f64; E1]; 2] = std::array::from_fn(|j| keys(x, &K1, &|ch| match ch { 'p' => (pp, ext[0], ext[1]), 'i' => (z[1], v[1].0, v[1].1), _ => (z[2 * j], v[2 * j].0, v[2 * j].1) })); let k2: [f64; E2] = keys(x, &K2, &|ch| match ch { 'p' => (pp, ext[0], ext[1]), '0' => (0., ext[2], ext[3]), 'q' => (z[1], v[1].0, v[1].1), '+' => (z[2], v[2].0, v[2].1), _ => (z[0], v[0].0, v[0].1) }); let k = wt / self.nd as f64 / 2.;
            for d in 0..self.nd { let i = n * self.nd + d; let (e, f, a) = (self.el.row(i), self.dc.row(i), &self.aux[i * AUX..(i + 1) * AUX]); let dot = |b: usize, k: &[f64]| self.el.dot(e, b, k) + c * self.dc.dot(f, b, k);
                let y0 = [r[1][0].1.0, r[1][1].1.0]; let g0 = g[1]; let mut sq = [[0.; 2]; 2];
                for j in 0..2 { let b = &a[26 * j..26 * j + 26]; for m in 0..36 { let (l, o) = (m / 6, m % 6); let (tl, to) = ((l == 5) as usize, (o == 5) as usize); let mut a1 = dot(36 * j + m, &k1[j]); let gj = g[2 * j][to]; if tl == to { let b = if tl == 1 { b[25] } else { b[5 * l + o] }; sq[tl][j] += b * b; a1 += dr[j][tl].0 * b; t[tl] -= k * dr[j][tl].2 * b * a1 * g0[tl] * gj; } t[if tl == to { tl } else { 2 }] += k * y0[tl] * g0[tl] * g0[tl] * a1 * a1 * gj; } }
                for i in 0..2 { let b2 = a[52 + i]; let (rho, y) = (r[1][i].0.1, r[1][i].1.1); let a2 = dot(72 + i, &k2) + rho * b2 + (0..2).map(|j| dr[j][i].1 * sq[i][j]).sum::<f64>(); let y2 = y * b2 + (0..2).map(|j| dr[j][i].3 * sq[i][j]).sum::<f64>(); t[i] += k * (y2 * g0[i] - y0[i] * g0[i] * g0[i] * a2); }
                t[3] -= k * (w[1].1 * a[56] + (0..2).map(|j| dw[j] * a[54 + j]).sum::<f64>());
            }
        }
        t.map(|t| t * AMP[self.wave] / (pp * pp))
    }
}
/// Couplings: m = s |u|, w, C(z), D(z), s and the factor of the regulator reg in P = z + reg e^{-z^2}.
#[derive(Clone)]
pub struct State { pub s: f64, pub m: f64, pub w: f64, pub c: Fun, pub d: Fun, pub reg: f64 }
/// S_D contains D'(z) at the external momentum: S_D = 1920 pi^2 eps(z) D'(z) + terms without D'(z), so the equation is -1920 pi^2 (z + eps(z)) D' = (terms without D'), and its singular point is the root of z + eps(z) = 0, not z = -eps(0) (docs/formulas.md, 2.4). at - points k, weights times Y / A^2 of spin 2 and of the scalar; c = (1 - s) / 2.
pub struct Bend { at: Vec<(f64, f64, f64)>, c: f64 }
impl Bend {
    /// Kernels of spin 2 and of the scalar: the rows D[z,z] and D[K',z,z] of the second-order vertices after the exact integral over the angle, x = k / z. The pole at K' = z is taken as the principal value: the rest of D[K',z,z] = (D[K',z] - D'(z)) / (K' - z) does not contain D'(z). The root is real outside 0 < x < 4, inside it is dropped. Far from zero the two parts cancel, there the series in 1 / x is used.
    fn kernel(&self, x: f64) -> [f64; 2] { let c = self.c; if x.abs() > 60. { let y = 1. / x; return [5. / 12. * x - 5. / 48. - 5. / 16. * c - y * (25. / 72. + y * (37. / 96. + 11. / 16. * y)), x / 48. + 1. / 192. - c / 16. - y * (17. / 288. + y * (19. / 192. + 23. / 96. * y))]; }
        let r = if x > 0. && x < 4. { 0. } else { (1. - 4. / x).sqrt() }; [5. / 32. - 5. / 16. * c + x * (-5. / 96. + x * (77. / 576. - x / 96.)) + r * (x - 4.) * (x * (6. * x - 41.) - 12.) / 576., 1. / 32. - c / 16. + x * (1. / 192. - x / 1152.) + r * (x * (x + 20.) + 12.) / 1152.] }
    /// eps(z) = -z / (8 pi^2) int k dk [kernel_T(k / z) Y_T / A_T^2 + kernel_S(k / z) Y_S / A_S^2]; of either sign of z.
    pub fn at(&self, z: f64) -> f64 { let q = 8. * std::f64::consts::PI.powi(2); if z == 0. { return -self.at.iter().map(|(k, t, s)| k * k * (5. / 12. * t + s / 48.)).sum::<f64>() / q; } -z * self.at.iter().map(|(k, t, s)| { let f = self.kernel(k / z); k * (f[0] * t + f[1] * s) }).sum::<f64>() / q }
    /// Root of z + eps(z) + shift = 0 nearest to zero along the way from -eps(0) - shift; None - not found between -1 and 1.
    pub fn turn(&self, shift: f64) -> Option<f64> { let f = |z: f64| z + self.at(z) + shift; let f0 = f(0.); if f0 == 0. { return Some(0.); } let h = -f0.signum() * 0.002; let (mut a, mut b) = (0., h); while f(b) * f0 > 0. { a = b; b += h; if b.abs() > 1. { return None; } } for _ in 0..60 { let m = 0.5 * (a + b); if f(m) * f0 > 0. { a = m } else { b = m } } Some(0.5 * (a + b)) }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// The coefficient of D' in S_D: eps at zero; its slope and curvature there are the coefficients of z D' and z^2 D' of the expansion (docs/formulas.md, 2.3: G^D and Y_G), which were derived without it; the two forms of the kernel meet at x = 60; the root of z + eps(z) is not -eps.
    #[test]
    fn bend() {
        for s in [0., 0.3, 1.] { let f = |c: f64, d: f64| Fun { c, pole: vec![(1.5, d)], l: 8., h: 0.05, ..Default::default() }; let x = State { s, m: 0., w: 0.03, c: f(0.05, 0.2), d: f(0.002, -0.02), reg: 1. }; let r = x.ready(0., 60.); assert!(r.clean); let b = r.bend(); let c = 0.5 * (1. - s); let rate = 1920. * std::f64::consts::PI.powi(2);
            let v = |z: f64| { let (_, _, at, as_, yt, ys) = r.four(z); [yt / (at * at), ys / (as_ * as_)] }; let g = r.line(|z| { let v = v(z); 0.5 * z * ((50. + 150. * c) * v[0] + (30. * c - 2.5) * v[1]) }) / rate; let y = r.line(|z| { let v = v(z); 0.5 * (500. / 3. * v[0] + 85. / 3. * v[1]) }) / rate;
            assert!((b.at(0.) / r.eps() - 1.).abs() < 1e-12); let h = 1e-3; let (p, q) = (b.at(h) - b.at(0.), b.at(-h) - b.at(0.)); let (one, two) = ((p - q) / (2. * h), (p + q) / (2. * h * h)); assert!((one / g - 1.).abs() < 2e-3, "{s}: {one} {g}"); assert!((two / y - 1.).abs() < 0.05, "{s}: {two} {y}");
            for (i, (a, b)) in b.kernel(60. * (1. - 1e-9)).iter().zip(b.kernel(60. * (1. + 1e-9))).enumerate() { assert!((a / b - 1.).abs() < 1e-7, "{i}: {a} {b}"); }
            let t = b.turn(0.).unwrap(); assert!((t + b.at(t)).abs() < 1e-12); assert!((t / -r.eps() - 1.).abs() > 0.1, "{s}: root {t}, -eps {}", -r.eps()); }
    }
    fn one(x: f64) -> R4 { [x; L] }
    fn some() -> [R4; 4] { std::array::from_fn(|a| std::array::from_fn(|l| [0.7, -0.4, 0.9, 0.3][a] + 0.2 * l as f64 * [1., -0.5, 0.3, 0.8][a])) }
    /// Flat Hessian: TT - w z / 2 + D z^2 / 2, scalar - -(w z + 3 C z^2) norm / 4, there are no off-diagonal elements.
    #[test]
    fn flat() { for ib in [0., -0.2] { let q = some(); let f = Fr::new(&q, 0.6, WAVES[0]); let m = modes(&f, ib); let zero = [one(0.); 4]; let neg = q.map(|r| r.map(|x| -x)); let k = [zero, zero, neg, q]; let col = |n: usize, bar: bool| -> Vec<C4> { (0..16).map(|c| { let x = m.u[0].at(16 + c, 6 + n); if bar { x.conj() } else { x } }).collect() };
        for a in 0..6 { for b in 0..6 { let mut h = ser(); h[4] = Some(col(a, true)); h[8] = Some(col(b, false)); let (g, c) = dress(&WAVES[0], 0, &h); let e = action(&k, &g, 12, &Keys::new(&|_| 'q', &["q"])); let dc = action(&[zero, zero, zero, zero], &c, 4, &Keys::new(&|_| 'q', &["q"]));
            for l in 0..L { let z: f64 = q.iter().map(|k| k[l] * k[l]).sum(); let want = if a != b { [0.; 3] } else if a < 5 { [0.5 * z, 0., 0.5 * z * z] } else { [-0.25 * z * norm(ib), -0.75 * z * z * norm(ib), 0.] }; for (x, y) in [e.w[l], e.c[0][l], e.d[0][l]].iter().zip(want) { assert!((x - y).abs() < 1e-12, "{ib} {a} {b}: {x} {y}"); } assert!(dc.w[l].abs() + dc.c[0][l].abs() + dc.d[0][l].abs() < 1e-12); } } } } }
    /// Direct vertex TT(k) - TT(k') from C(p^2): the curvature of the wave 3 p^2 eps cos px works as a correction to w. Second variation of sqrt g R on transverse modes, derived by hand:
    /// B = [(1/4 - s) p^2 - (k^2 + k'^2) / 4] e:e' - s k'.e.e'.k, vertex -(3/2) p^2 C(p^2) B.
    #[test]
    fn curvature_vertex() { let q = some(); let p = 0.6; let [el, dc, _] = point(&q, p, 1, 0.); let f = Fr::new(&q, p, WAVES[1]); let m = modes(&f, 0.); for (j, o) in [(0, 0), (1, 2)] { for s in [1., 0.3] { for a in 0..5 { for b in 0..5 { let at = (36 * j + 6 * a + b) * E1 + 1 + K1.iter().position(|k| *k == "p").unwrap(); let (e, g) = (|c: usize| m.u[0].at(16 + c, 6 + a), |c: usize| m.u[0].at(16 * o + c, 6 * o + b));
        for l in 0..L { let (k, h) = (&f.k[1], &f.k[o]); let sq = |k: &[R4; 4]| k.iter().map(|k| k[l] * k[l]).sum::<f64>(); let mut tr = 0.; let mut sand = 0.; for x in 0..4 { for y in 0..4 { tr += e(4 * x + y).re[l] * g(4 * x + y).re[l]; for z in 0..4 { sand += h[x][l] * e(4 * x + y).re[l] * g(4 * y + z).re[l] * k[z][l]; } } } let want = -1.5 * p * p * (((0.25 - s) * p * p - 0.25 * (sq(k) + sq(h))) * tr - s * sand); let got = el[at][l] + 0.5 * (1. - s) * dc[at][l]; assert!((got - want).abs() < 1e-12, "{j} {s} {a} {b}: {got} {want}"); } } } } } }
    /// A point with huge elements must not throw away columns small only next to it; the noise of subtractions is thrown away.
    #[test]
    fn pack() { let mut x = vec![0.; 3 * ONE]; for (r, big) in [(0, 1e13), (1, 1.), (2, 2.)] { x[r * ONE] = big; x[r * ONE + 3] = 0.5; x[r * ONE + 5] = 1e-14 * big; x[r * ONE + 72 * E1 + 7] = 0.1 * r as f64; } let p = Pack::new(&x); let k: Vec<f64> = (0..E2).map(|i| 1. + i as f64).collect(); assert_eq!(p.key, [0, 3, 7]); for (r, big) in [(0, 1e13), (1, 1.), (2, 2.)] { assert_eq!(p.dot(p.row(r), 0, &k), big + 2.); assert_eq!(p.dot(p.row(r), 1, &k), 0.); assert_eq!(p.dot(p.row(r), 72, &k), 0.1 * r as f64 * 8.); } }
    /// A table from disk is the same as the computed one; a file with a foreign header and a truncated file are not taken.
    #[test]
    fn cache() { let d = std::env::temp_dir().join(format!("loops_test_{}", std::process::id())); let dir = d.to_str().unwrap(); let get = |ib| Table::cached(dir, 1.3, 1, ib, 0.3, 2); let a = get(0.); let f = std::fs::read_dir(&d).unwrap().next().unwrap().unwrap().path(); let b = get(0.); assert!(a.el == b.el && a.dc == b.dc && a.aux == b.aux && a.at == b.at); let mut x = std::fs::read(&f).unwrap(); x.truncate(x.len() - 8); std::fs::write(&f, &x).unwrap(); assert!(get(0.).aux == a.aux); let mut x = std::fs::read(&f).unwrap(); x[0] ^= 1; std::fs::write(&f, &x).unwrap(); assert!(get(0.).aux == a.aux); let mut x = std::fs::read(&f).unwrap(); let n = x.len(); x[n / 2] ^= 4; std::fs::write(&f, &x).unwrap(); let c = get(0.); assert!(c.el == a.el && c.dc == a.dc);
        assert!(a.same()); let mut c = get(0.); for x in &mut c.el.v { *x *= 1. + 1e-6; } assert!(!c.same()); std::fs::remove_dir_all(&d).unwrap(); }
    /// The same at s = 1/2, w = -1/5, C = -1/5, D = 1/10, |u| = 1: all vertices and derivatives with respect to c work, at p = 0.4 the grid is polar.
    #[test]
    fn engine_all_vertices() { let x = State { s: 0.5, m: 0.5, w: -0.2, c: Fun::constant(-0.2), d: Fun::constant(0.1), reg: 1. }; let ib = 4. / -998.; for (p, want) in [(0.4, [37.7918, 148.1506]), (2., [36.9389, 50.6509])] { let r = x.ready(ib, top(p)); for (wave, want, tol) in [(1, want[0], 0.002), (0, want[1], 0.01)] { let t = shared(p, wave, ib, [[0.7, 1.], [0.6, 0.7]][(p > 1.) as usize][wave]); let s: f64 = t.parts(&r, 4).iter().sum(); assert!((s - want).abs() < tol, "{p} {wave}: {s} {want}"); } } }
    /// Clean regulator: with its own couplings it is the usual one; the factor and its rate; the bubble loop against closed::bubble.
    #[test]
    fn pure() { let x = State { s: 0.4, m: 0.7, w: 0.2, c: Fun::constant(-0.2), d: Fun::constant(0.1), reg: 1. }; let r = State { s: 0.4, m: 0.7, w: 0.3, c: Fun::constant(-0.1), d: Fun::constant(0.05), reg: 1. }; let (a, b) = (x.ready(0., 60.), x.with(&x, [1., 0.], 0., 60.)); for z in [0.1, 1., 2.] { assert!(a.rho[1].at(z) == b.rho[1].at(z)); } let c = x.with(&r, [2., -0.3], 0., 60.); let k = r.ready(0., 60.); for z in [0.1, 1., 2.] { for i in 0..2 { assert!((c.rho[i].at(z) - 2. * k.rho[i].at(z)).abs() < 1e-12 && (c.y[i].at(z) - 2. * (k.y[i].at(z) - 0.3 * k.rho[i].at(z))).abs() < 1e-12); } } let e = crate::closed::bubble(0.7, &x, 1.) / 0.04; assert!((a.bubble(0.7, 1.) / e - 1.).abs() < 1e-9); }
    /// A denominator passing through zero is noticed (test crossing).
    #[test]
    fn crossing() { let x = |w: f64, d: f64| State { s: 1., m: 1., w, c: Fun::constant(-0.1), d: Fun::constant(d), reg: 1. }; assert!(x(-0.3, 0.2).ready(0., 60.).clean && !x(-0.3, -0.01).ready(0., 60.).clean && !x(-2., 0.2).ready(0., 60.).clean); }
    /// Shift against the direct sum at constant C and D.
    #[test]
    fn shift() { let x = State { s: 1., m: 1., w: -0.3, c: Fun::constant(-0.1), d: Fun::constant(0.2), reg: 1. }; let (f, h) = (|z: f64| 0.5 + 0.5 * (-0.3 * z + 0.2 * z * z), |z: f64| 0.5 + 0.075 * z + 0.075 * z * z); let y = |f: &dyn Fn(f64) -> f64, z: f64| { let r = |z: f64| f(z + (-z * z).exp()) - f(z); 4. * r(z) - z * (r(z + 1e-5) - r(z - 1e-5)) / 1e-5 }; let n = 4000; let q = 6. / n as f64;
        let s: f64 = (0..n).map(|i| { let z = (i as f64 + 0.5) * q; let p = z + (-z * z).exp(); q * z * z * (5. / 3. * y(&f, z) / f(p).powi(2) + y(&h, z) / 12. / h(p).powi(2)) }).sum(); let e = x.ready(0., 60.).eps(); assert!((e + s / (32. * std::f64::consts::PI.powi(2))).abs() < 1e-7, "{e} {s}"); }
    /// Numbers of the test scalar_tilt of the program descent (measured by its tables): C = 0.01 or 0.03, D = 0, u, w; there the added term is divided by 960 pi^2.
    #[test]
    fn soft_scalar() { for (reg, u, w, c, e) in [(1., 0., 0.2, 0.01, -7.592e-4), (2., -0.018, 0.02, 0.03, 4.809e-4), (2., -0.009, 0.02, 0.03, 1.171e-4)] { let x = State { s: 0., m: -u, w, c: Fun::constant(c), d: Fun::constant(0.), reg }; let v = x.ready(0., 60.).tilt() / (960. * std::f64::consts::PI.powi(2)); assert!((v / e - 1.).abs() < 0.012, "{v} {e}"); } }
    /// Derivative with respect to c against the direct calculation with h + c h^2.
    #[test]
    fn second_order_field() { let q = some(); let sc = WAVES[1]; let f = Fr::new(&q, 0.6, sc); let m = modes(&f, -0.1); let pp = [one(0.6), one(0.), one(0.), one(0.)]; let neg = |k: &[R4; 4]| k.map(|r| r.map(|x| -x)); let k = [pp, neg(&pp), neg(&q), f.k[2]]; let col = |o: usize, j: usize, n: usize, bar: bool| -> Vec<C4> { (0..16).map(|c| { let x = m.u[o].at(16 * j + c, n); if bar { x.conj() } else { x } }).collect() };
        for (a, b) in [(1, 3), (5, 2), (5, 5)] { let mut h = ser(); h[4] = Some(col(0, 1, 6 + a, true)); h[6] = Some(col(1, 2, 6 + a, true)); h[8] = Some(col(0, 2, 12 + b, false)); h[10] = Some(col(1, 1, 12 + b, false)); let (g, _) = dress(&sc, 2, &h); let c = 0.3; let mut h2 = h.clone(); for (i, t) in matmul(&h, &h).into_iter().enumerate() { if i & 12 == 12 { h2[i] = t.map(|t| t.iter().map(|x| x.scale(c)).collect()); } } let (g2, _) = dress(&sc, 2, &h2); let (x, y) = (action(&k, &g, 14, &Keys::new(&name1, &K1)), action(&k, &g2, 14, &Keys::new(&name1, &K1)));
            let [_, dc, _] = point(&q, 0.6, 1, -0.1); let at = (36 + 6 * a + b) * E1; let all = |v: &Act| -> Vec<R4> { std::iter::once(v.w).chain(v.c.clone()).chain(v.d.clone()).collect() }; for (i, (x, y)) in all(&x).iter().zip(all(&y)).enumerate() { for l in 0..L { assert!((y[l] - x[l] - c * dc[at + i][l]).abs() < 1e-11, "{a} {b} {i}"); } } } }
    /// Numbers of a separately written code (b = -999, P = z + e^{-z^2}, s |u| = 1): C = 2, D = w = 0 at p = 2.
    #[test]
    fn engine() { let x = State { s: 1., m: 1., w: 0., c: Fun::constant(2.), d: Fun::constant(0.), reg: 1. }; for (wave, want) in [(1, -3265.3879), (0, -316.6885)] { let t = shared(2., wave, 4. / -998., [0.6, 0.7][wave]); let s: f64 = t.parts(&x.ready(4. / -998., top(2.)), 4).iter().sum(); assert!((s - want).abs() < 0.04, "{wave}: {s} {want}"); } }
    /// Several states in one pass give the same as one at a time.
    #[test]
    fn batch() { let x = |w: f64| State { s: 1., m: 1., w, c: Fun::constant(-0.1), d: Fun::constant(0.2), reg: 1. }; let (a, b) = (x(-0.3), x(0.1)); let t = Table::new(1.3, 1, 0., 0.3, 2); let r = [a.ready(0., top(1.3)), b.ready(0., top(1.3))]; for (r, o) in r.iter().zip(t.batch(&[&r[0], &r[1]], 3)) { for (p, q) in t.parts(r, 1).iter().zip(o) { assert!((p - q).abs() < 1e-9 * (1. + p.abs())); } } }
    /// M_F by formula against the pole of the loops themselves: the sums without its subtraction go as 2 M_F / p^2 and -10 M_F / p^2. The pole is from four p, together with the corrections p^2, p^2 ln p and p^4 ln p. C and D are variable: with constant ones the terms with C', D' and the difference of C(0) and C(z) drop out. The grid cannot be made sparser: at dens = 0.7 the error is already 0.1.
    #[test]
    #[ignore = "200 s of CPU time; run after an edit of sum.rs, alg.rs, frame.rs, func.rs (--include-ignored), the new path is checked by quick::tests::pole"]
    fn pole() {
        let ib = 4. / -998.; let f = |c: f64, d: f64, a: f64| Fun { pole: vec![(a, d)], ..Fun::constant(c) };
        for (i, (c, d)) in [(f(-0.2, 0., 1.), f(0.1, 0., 1.)), (f(-0.2, -0.1, 0.5), f(0.1, 0., 1.)), (f(-0.2, 0., 1.), f(0.1, 0.1, 0.8)), (f(-0.2, -0.1, 0.5), f(0.1, 0.1, 0.8))].into_iter().enumerate() {
            let x = State { s: 0.5, m: 0.5, w: -0.2, c, d, reg: 1. }; let r = x.ready(ib, 40.); let m = r.mf();
            for (wave, k) in [(1, 2.), (0, -10.)] { let p = [0.03, 0.045, 0.065, 0.09]; let v = p.map(|p| shared(p, wave, ib, 1.).parts(&r, 4).iter().sum::<f64>() * p * p / k); let e = solve(p.iter().map(|p| vec![1., p * p, p * p * p.ln(), p.powi(4) * p.ln()]).collect(), v.to_vec())[0]; println!("{i} {wave}: {v:.6?} -> {e:.6}, formula {m:.6}, difference {:+.1e}", e - m); assert!((e - m).abs() < 1e-4, "{i} {wave}: {e} {m}"); }
        }
    }
    /// The grid at the sphere gives the same loops as the usual one on a smooth state.
    #[test]
    fn near_grid() { let p: Vec<f64> = (0..60).map(|i| (0.02 * ((0.15 * i as f64).exp() - 1.)).sqrt()).collect(); let x = State { s: 0., m: 0., w: 0.06, c: Fun::engine(&p, &p.iter().map(|p| 0.03 + 0.2 / (1. + p * p)).collect::<Vec<_>>(), 2., 8.), d: Fun::constant(-0.0004), reg: 2. }; let ib = 4. / -998.; let r = x.ready(ib, 80.); assert!(r.clean); let a = Table::on(2.6, 1, ib, near(2.6, 2.6, 0.5, 18, 36), 4).parts(&r, 4); let b = shared(2.6, 1, ib, 0.7).parts(&r, 4); for (a, b) in a.iter().zip(&b).take(3) { println!("{:.1e}", (a - b).abs() / (1. + b.abs())); assert!((a - b).abs() < 3e-4 * (1. + b.abs()), "{a} {b}"); } }
}
