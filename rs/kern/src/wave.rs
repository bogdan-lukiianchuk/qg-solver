//! Waves: g = diag(e^{2 s_i a}), a = (eps/2) cos(p x), sum of s_i = 0. Operators are series in eps of blocks in momenta (q-p, q, q+p): order 0 - diagonal, order 1 - neighbouring blocks, order 2 - only the middle one.
//! geom_<p>.bin: number of points of waves A and B (i64), then rows of GL numbers each: weight, three momentum squares, kernels T and S, Hessians of Ric^2 and R^2 of order 0, Hessians of sqrt g and sqrt g R, Lap, div, dtr, tr, L, grad.
use crate::{num::gauss, sub::*};
use std::io::Write;

pub const WAVES: [[f64; 4]; 2] = [[0., 1., -1., 0.], [-3., 1., 1., 1.]];
pub const NK: usize = 33;
pub const GL: usize = 4 + 2 * NK * 100 + 600 + 3 * 800 + 320 + 320 + 80 + 320 + 32;
/// Blocks in order in the file: (order in eps, row, column).
pub const ORD: [(usize, usize, usize); 8] = [(0, 0, 0), (0, 1, 1), (0, 2, 2), (1, 0, 1), (1, 1, 0), (1, 1, 2), (1, 2, 1), (2, 1, 1)];
const K1: [&str; 6] = ["p", "ip", "op", "i", "io", "o"];
const K2: [&str; 21] = ["p", "0p", "0pq", "+p", "+pp", "+pq", "pq", "-p", "-pq", "-pp", "pp", "0", "0q", "q", "+q", "+qq", "-q", "-qq", "qq", "+", "-"];
/// Name of the momentum square of a mask: for the kernel of order 1 (full mask 13) and of order 2 (15).
fn label(full: usize, m: usize) -> char { if full == 13 { match m { 1 | 12 => 'p', 4 | 9 => 'i', _ => 'o' } } else { match m { 3 | 12 => '0', 5 | 10 => '+', 6 | 9 => '-', 4 | 8 | 7 | 11 => 'q', _ => 'p' } } }
/// Key index for a chain of masks (without order inside the chain).
pub fn key(full: usize, c: [usize; 3]) -> usize { let mut s: Vec<char> = c.iter().filter(|m| **m != 0).map(|m| label(full, *m)).collect(); s.sort(); let s: String = s.into_iter().collect(); if full == 13 { K1.iter().position(|k| *k == s) } else { K2.iter().position(|k| *k == s) }.unwrap_or_else(|| panic!("no key {s}")) }

/// Half-size of the grid at p >= 0.08 (smaller p - reach): exp(-Q^4) = 6e-14, further on the regulator is small.
const Q: f64 = 2.35;
/// The same for momentum p. Truncation spoils T by 5e-11: exp(-Q^4) is multiplied by powers of q from the derivatives. For S = 240 T/p^4 this is 0.1 at p = 0.02 and 1e-4 at 0.1, so near zero the region is wider (exp(-Q^4) = 4e-19).
fn reach(p: f64) -> f64 { if p < 0.08 { 2.55 } else { Q } }
/// Grid by the measured error (--dens 0): points on segments in q_x (see axes), in |q_perp| and shares of the uniform walk. The sharpest is the propagator: at s < 0.05 its denominator at P = 1.7 and 6.6 comes close to zero by 0.002-0.03, and the t^2 clustering near 0 and p leaves these places sparse.
/// Up to p = 0.35 the error of S is amplified by division by p^4, both clustering near zero and points are needed. A sparse grid is found by the solution itself: g(-eps) amplifies the error of S_D at these nodes by 100-2000 times, and on 84 x 56 a false point mu = 0 appeared on the solution line with an error of S_D(0,1) = 5 (0,003 for neighbouring solutions). There were too few points in |q_perp|. Error of S_D on these grids: up to 0.08 at p = 0.02 (eps = 0.004, at eps from 0.007 to 0.01), 0.04 at 0.03 and 0.2, 0.01 at other p.
fn lean(p: f64) -> Vec<f64> {
    if p <= 0.35 { let (y, x, e) = if p < 0.04 { (155., 85., 0.6) } else if p < 0.08 { (150., 85., 1.) } else if p < 0.16 { (110., 66., 1.) } else { (130., 66., 1.) }; return vec![10., 10., 1., y, 0., 0., 1e-6, x, 0., 0., e]; }
    let m = (8. + 11. * (p / 2.).min(Q)).ceil().min(32.); let (y, x) = if p <= 0.5 { (96., 42.) } else if p <= 1.21 { (68., 42.) } else if p <= 3. { (52., 36.) } else { (52., 30.) }; vec![m, m, 1., y, 0., 0., 1e-6, x, 0.6, 0.6, 0.6]
}
/// Nodes and weights: q_x > 0 (weight 2), |q_perp| < reach(p) over the directions dirs; clustering near 0 and p. wave: 0 - A (three directions), 1 - B (one). dens - how many times denser than usual along each axis.
pub fn grid(p: f64, wave: usize, dens: f64) -> Vec<([f64; 4], f64)> {
    let (x, y) = axes(p, dens); let dirs = crate::poly::dirs(wave);
    let mut o = vec![]; for d in &dirs { for (x, wx) in &x { for (y, wy) in &y { o.push(([*x, y * d[0], y * d[1], y * d[2]], wx * wy * y * y * 2. / dirs.len() as f64 * 4. / std::f64::consts::PI)); } } } o
}
/// By what factor there are more points in q_x and |q_perp| (in each segment) and by what factor the region (reach) is wider, for checking the grid of a ready solution; the working calculation is 1, 1, 1.
pub static GROW: std::sync::RwLock<[f64; 3]> = std::sync::RwLock::new([1.; 3]);
std::thread_local! {
    /// Part of the grid [i, n]: of the points in q_x every n-th, starting from i. The traces are sums over points, so the table can be built and computed in parts: n times less memory. Each thread has its own: the parts are computed simultaneously. The working calculation is [0, 1], the whole grid.
    pub static PART: std::cell::Cell<[usize; 2]> = const { std::cell::Cell::new([0, 1]) };
}
fn share(x: Vec<(f64, f64)>, [i, n]: [usize; 2]) -> Vec<(f64, f64)> { x.into_iter().skip(i).step_by(n).collect() }
/// Nodes and weights in q_x and |q_perp|.
pub fn axes(p: f64, dens: f64) -> (Vec<(f64, f64)>, Vec<(f64, f64)>) { let (g, part) = (*GROW.read().unwrap(), PART.get()); let (x, y) = axes_grown(p, dens, g); (share(x, part), y) }
fn axes_grown(p: f64, dens: f64, grow: [f64; 3]) -> (Vec<(f64, f64)>, Vec<(f64, f64)>) {
    let q = reach(p) * grow[2]; let mut x = vec![]; let env = std::env::var("QG_GRID").ok().map(|v| v.split(',').map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>());   // n1,n2,n3,ny[,cy,ny2[,cx,n4[,ey,ex,ef]]]: points on [0, h], [p - h, p], h = min(p/2, Q), on [p, p + Q] and in |q_perp|; the second segment in |q_perp| from cy and in x from p + cx. Walk e t + (1 - e) t^2 with clustering near 0, p and p + cx: ey in |q_perp|, ex inside [0, p], ef beyond p + cx; without them 0, 0, 1. At p > 4.7 the segments [0, p/2] and [p/2, p] are cut to h: the previous line of 8 numbers gives different nodes there
    let n = |k: f64| (k * dens).round(); let mut v = env.unwrap_or(if dens == 0. { lean(p) } else { vec![n(12.), n(12.), n(13.), n(18.)] }); for (i, v) in v.iter_mut().enumerate() { let g = if matches!(i, 3 | 5) { grow[1] } else if matches!(i, 4 | 6 | 8..) { 1. } else { grow[0] }; if g != 1. { *v = (*v * g).ceil(); } } let g = |i: usize| v.get(i).copied(); let (cy, cx) = (g(4).filter(|c| *c > 0. && *c < q), g(6).filter(|c| *c > 0. && *c < q));
    let e = [g(8).unwrap_or(0.), g(9).unwrap_or(0.), g(10).unwrap_or(1.)]; let h = (p / 2.).min(q);
    let mut xs = vec![(0., h, v[0], e[1]), (p, p - h, v[1], e[1]), (p, p + cx.unwrap_or(q), v[2], 0.)]; if let Some(c) = cx { xs.push((p + c, p + q, v[7], e[2])); } let mut ys = vec![(0., cy.unwrap_or(q), v[3], e[0])]; if let Some(c) = cy { ys.push((c, q, v[5], 1.)); }   // segment (a, b) clustered near a
    let line = |l: &[(f64, f64, f64, f64)]| -> Vec<(f64, f64)> { l.iter().flat_map(|&(a, b, k, e)| gauss(k as usize, 0., 1.).into_iter().map(move |(t, w)| (a + (b - a) * (e * t + (1. - e) * t * t), (b - a).abs() * (e + 2. * (1. - e) * t) * w))).collect() }; x.extend(line(&xs)); let y = line(&ys);
    (x, y)
}

// ---------- covariant derivatives in the orthonormal frame
type M3 = [[f64; 3]; 3];
fn m3(a: &M3, b: &M3) -> M3 { std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum())) }
/// Field of rank r: three orders in eps, in each [momentum block][4^r components][cols]; the common factor i^(number of derivatives) is omitted.
#[derive(Clone)]
struct Fl { r: usize, cols: usize, o: [Vec<V>; 3] }
/// al - connection at p = 1, it is proportional to p.
struct Fr { p: V, sc: [f64; 4], k: [[V; 4]; 3], al: [M3; 3], ex: [[M3; 3]; 4] }
impl Fr {
    fn new(q: &[V; 4], p: V, sc: [f64; 4]) -> Fr {
        let z = [[0.; 3]; 3]; let id: M3 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1. } else { 0. })); let sc3 = |a: &M3, c: f64| a.map(|r| r.map(|x| x * c));
        let a1: M3 = std::array::from_fn(|i| std::array::from_fn(|j| if i.abs_diff(j) == 1 { 0.25 } else { 0. })); let da: M3 = std::array::from_fn(|i| std::array::from_fn(|j| if i == j + 1 { 0.25 } else if j == i + 1 { -0.25 } else { 0. }));
        let ex = |c: f64| [id, sc3(&a1, c), sc3(&m3(&a1, &a1), c * c / 2.)]; let e0 = ex(-sc[0]);
        Fr { p, sc, k: std::array::from_fn(|j| [q[0] + p * (j as f64 - 1.), q[1], q[2], q[3]]), al: [z, da, m3(&e0[1], &da)], ex: std::array::from_fn(|a| ex(-sc[a])) }
    }
    /// Multiplication by a function of x (series of 3 x 3 matrices); out += c f t.
    fn mul(f: &[M3; 3], t: &Fl, c: f64, out: &mut Fl) {
        for o in 0..3 { for a in 0..=o { let n = t.o[0].len() / 3; for i in 0..3 { for j in 0..3 { let w = f[a][i][j] * c; if w == 0. { continue; } for (y, x) in out.o[o][i * n..(i + 1) * n].iter_mut().zip(&t.o[o - a][j * n..(j + 1) * n]) { *y += *x * w; } } } } }
    }
    fn zero(r: usize, cols: usize) -> Fl { Fl { r, cols, o: std::array::from_fn(|_| vec![O; 3 * cols << (2 * r)]) } }
    /// (nabla_a T)_{b...}
    fn nab(&self, t: &Fl, a: usize) -> Fl {
        let mut o = t.clone(); let n = o.o[0].len() / 3; for v in &mut o.o { for j in 0..3 { for x in &mut v[j * n..(j + 1) * n] { *x = *x * self.k[j][a]; } } }
        if self.sc[a] == 0. { return o; }
        let mut e = Fr::zero(t.r, t.cols); Fr::mul(&self.ex[a], &o, 1., &mut e); if a == 0 { return e; }
        let mut w = Fr::zero(t.r, t.cols); let s = self.sc[a];     // nab_i e_1 = s_i a' e_i, nab_i e_i = -s_i a' e_1
        for i in 0..t.r { let st = t.cols << (2 * (t.r - 1 - i)); for (w, t) in w.o.iter_mut().zip(&t.o) { for (w, t) in w.chunks_exact_mut(4 * st).zip(t.chunks_exact(4 * st)) { for e in 0..st { w[e] += t[a * st + e] * s; w[a * st + e] += t[e] * -s; } } } }
        for w in &mut w.o { for x in w { *x = *x * self.p; } } Fr::mul(&self.al, &w, -1., &mut e); e
    }
    fn grad(&self, t: &Fl) -> Fl { let mut o = Fr::zero(t.r + 1, t.cols); let n = t.o[0].len() / 3; for a in 0..4 { let g = self.nab(t, a); for (o, g) in o.o.iter_mut().zip(&g.o) { for j in 0..3 { o[(4 * j + a) * n..(4 * j + a + 1) * n].copy_from_slice(&g[j * n..(j + 1) * n]); } } } o }
    fn div(&self, t: &Fl) -> Fl { let mut o = Fr::zero(t.r - 1, t.cols); let n = o.o[0].len() / 3; for a in 0..4 { let g = self.nab(t, a); for (o, g) in o.o.iter_mut().zip(&g.o) { for j in 0..3 { for (x, y) in o[j * n..(j + 1) * n].iter_mut().zip(&g[(4 * j + a) * n..(4 * j + a + 1) * n]) { *x += *y; } } } } o }
}
fn trace(h: &Fl) -> Fl { let mut o = Fr::zero(0, h.cols); for (o, h) in o.o.iter_mut().zip(&h.o) { for j in 0..3 { for a in 0..4 { for c in 0..h.len() / 48 { o[j * h.len() / 48 + c] += h[(16 * j + 5 * a) * (h.len() / 48) + c]; } } } } o }
/// Lap = -nabla^2, div, d tr, tr on perturbations; L v = nab v + (nab v)^T; gradient of a scalar. Each is 8 blocks in a row.
fn frame(q: &[V; 4], p: V, sc: [f64; 4], out: &mut Vec<V>) {
    let w = Fr::new(q, p, sc); let b: [[[f64; 4]; 4]; 10] = std::array::from_fn(b10);
    let mut h = Fr::zero(2, 30); for j in 0..3 { for e in 0..16 { for i in 0..10 { h.o[0][(16 * j + e) * 30 + 10 * j + i] = V::c(b[i][e / 4][e % 4]); } } }
    let dh = w.grad(&h); let n = 64 * 30;
    for (o, bi, bj) in ORD { for r in 0..10 { for c in 0..10 {
        let mut s = O; let (cr, cc) = (10 * bi + r, 10 * bj + c); for a in 0..=o { for k in 0..3 { let zero = |ord: usize, col: usize| ord == 0 && k != col || ord == 1 && k == col; if zero(a, bi) || zero(o - a, bj) { continue; } let (x, y) = (&dh.o[a][k * n..], &dh.o[o - a][k * n..]); for e in 0..64 { s += x[e * 30 + cr] * y[e * 30 + cc]; } } }
        out.push(s); } } }
    let mut put = |t: &Fl, rows: usize, m: usize| for (o, i, j) in ORD { for r in 0..rows { for c in 0..m { out.push(t.o[o][(rows * i + r) * t.cols + m * j + c]); } } };
    let tr = trace(&h); put(&w.div(&h), 4, 10); put(&w.grad(&tr), 4, 10); put(&tr, 1, 10);
    let mut v = Fr::zero(1, 12); for j in 0..3 { for a in 0..4 { v.o[0][(4 * j + a) * 12 + 4 * j + a] = V::c(1.); } } let dv = w.grad(&v);
    let mut l = Fl { r: 0, cols: 12, o: std::array::from_fn(|_| vec![O; 3 * 10 * 12]) };
    for o in 0..3 { for j in 0..3 { for i in 0..10 { for c in 0..12 { let mut s = O; for e in 0..16 { let x = b[i][e / 4][e % 4]; if x != 0. { s += (dv.o[o][(16 * j + e) * 12 + c] + dv.o[o][(16 * j + 4 * (e % 4) + e / 4) * 12 + c]) * x; } } l.o[o][(10 * j + i) * 12 + c] = s; } } } }
    put(&l, 10, 4);
    let mut g = Fr::zero(0, 3); for j in 0..3 { g.o[0][3 * j + j] = V::c(1.); } put(&w.grad(&g), 4, 1);
}
/// Four rows of the file without the weight (GL - 1 columns of four points each).
pub fn rows(q: &[V; 4], p: f64, sc: [f64; 4]) -> Vec<V> { rows_at(q, V::c(p), sc) }
/// The same with different p at the four points.
pub fn rows_at(q: &[V; 4], p: V, sc: [f64; 4]) -> Vec<V> {
    let m: [[V; 4]; 3] = std::array::from_fn(|j| [q[0] + p * (j as f64 - 1.), q[1], q[2], q[3]]); let pp = [p, O, O, O]; let neg = |a: &[V; 4]| a.map(|x| -x);
    let mut o: Vec<V> = m.iter().map(|k| k[0] * k[0] + k[1] * k[1] + k[2] * k[2] + k[3] * k[3]).collect(); let at = o.len(); o.resize(at + 2 * NK * 100 + 600, O);
    let mut vol = vec![O; 1600];                                 // sqrt g and sqrt g R: 8 blocks
    let tp = |x: &[V; 100]| -> [V; 100] { std::array::from_fn(|e| x[10 * (e % 10) + e / 10]) };
    let run = |leg: [[V; 4]; 4], full: usize, from: usize, o: &mut Vec<V>| -> [[V; 100]; 2] { let g = Geo::new(full, &leg, &sc, &pol(full)); g.chains(|t, c, x| { let b = at + if t { 0 } else { NK * 100 } + (from + key(full, c)) * 100; for (o, x) in o[b..b + 100].iter_mut().zip(x) { *o += *x; } }); g.vol() };
    for (n, j) in [(0, 0), (1, 1)] { let v = run([pp, [O; 4], m[j], neg(&m[j + 1])], 13, 6 * n, &mut o); for (s, v) in v.iter().enumerate() { let (up, lo) = ([3, 5][j], [4, 6][j]); vol[s * 800 + lo * 100..][..100].copy_from_slice(v); vol[s * 800 + up * 100..][..100].copy_from_slice(&tp(v)); } }
    let v = run([pp, neg(&pp), *q, neg(q)], 15, 12, &mut o); for (s, v) in v.iter().enumerate() { let t = tp(v); for e in 0..100 { vol[s * 800 + 700 + e] = (v[e] + t[e]) * 0.5; } }
    for j in 0..3 { let g = Geo::new(12, &[[O; 4], [O; 4], m[j], neg(&m[j])], &sc, &pol(12)); g.chains(|t, _, x| { let b = at + 2 * NK * 100 + if t { 0 } else { 300 } + j * 100; for (o, x) in o[b..b + 100].iter_mut().zip(x) { *o += *x; } }); for (s, v) in g.vol().iter().enumerate() { vol[s * 800 + j * 100..][..100].copy_from_slice(v); } }
    o.extend(vol); frame(q, p, sc, &mut o); assert_eq!(o.len(), GL - 1); o
}
/// Whether the kernel file is ready: None - it does not exist, Some(false) - the number of points, weights or momenta are not those of the current grid.
pub fn ready(f: &std::path::Path, p: f64, dens: f64) -> Option<bool> { use std::io::{Read, Seek, SeekFrom}; let mut h = std::fs::File::open(f).ok()?; let g = [0, 1].map(|w| grid(p, w, dens)); let n = g.each_ref().map(|g| g.len() as u64); let mut b = [0u8; 16]; let ok = h.read_exact(&mut b).is_ok() && (0..2).all(|i| u64::from_le_bytes(b[8 * i..8 * i + 8].try_into().unwrap()) == n[i]) && h.metadata().ok()?.len() == 8 * (2 + (n[0] + n[1]) * GL as u64); if !ok { return Some(false); }
    let all: Vec<_> = g.iter().flatten().collect(); for i in (0..all.len()).step_by(all.len() / 97 + 1).chain([all.len() - 1]) { let (q, wt) = all[i]; let y = q[1] * q[1] + q[2] * q[2] + q[3] * q[3]; let want = [*wt, (q[0] - p).powi(2) + y, q[0] * q[0] + y, (q[0] + p).powi(2) + y]; let mut b = [0u8; 32]; h.seek(SeekFrom::Start(16 + 8 * (i * GL) as u64)).ok()?; if h.read_exact(&mut b).is_err() || !(0..4).all(|k| (f64::from_le_bytes(b[8 * k..8 * k + 8].try_into().unwrap()) - want[k]).abs() < 1e-9 * want[k].abs().max(1e-6)) { return Some(false); } } Some(true) }
/// Writes geom_<p>.bin; returns the number of points.
pub fn geom(path: &std::path::Path, p: f64, dens: f64, threads: usize) -> usize {
    let g = [grid(p, 0, dens), grid(p, 1, dens)]; let tmp = path.with_extension("tmp"); let mut f = std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp).unwrap()); for g in &g { f.write_all(&(g.len() as i64).to_le_bytes()).unwrap(); }
    for (w, g) in g.iter().enumerate() { for part in g.chunks(64 * threads) {
        let next = std::sync::atomic::AtomicUsize::new(0); let cut: Vec<_> = part.chunks(4).collect();
        let mut done: Vec<(usize, Vec<u8>)> = std::thread::scope(|s| { let h: Vec<_> = (0..threads).map(|_| s.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); let Some(c) = cut.get(i) else { return o };
            let q: [V; 4] = std::array::from_fn(|a| V(std::array::from_fn(|l| c[l.min(c.len() - 1)].0[a]))); let r = rows(&q, p, WAVES[w]); let mut b = Vec::with_capacity(c.len() * GL * 8);
            for (l, c) in c.iter().enumerate() { b.extend(c.1.to_le_bytes()); for x in &r { b.extend(x.0[l].to_le_bytes()); } } o.push((i, b)); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() });
        done.sort_by_key(|x| x.0); for (_, b) in done { f.write_all(&b).unwrap(); }
    } }
    f.flush().unwrap(); drop(f); std::fs::rename(tmp, path).unwrap(); g[0].len() + g[1].len()
}
#[cfg(test)]
mod tests {
    use super::*;
    fn at(r: &[V], from: usize, rc: (usize, usize), b: usize, i: usize, j: usize) -> f64 { r[from + b * rc.0 * rc.1 + i * rc.1 + j].0[0] }
    const LAP: usize = 3 + 6600 + 600 + 1600; const DIV: usize = LAP + 800; const DTR: usize = DIV + 320; const TR: usize = DTR + 320; const L: usize = TR + 80; const GR: usize = L + 320;
    #[test]
    fn operators() {                                             // L = -2 div^+; d tr = grad tr; Lap on h = B_ab phi / 1 agrees with the subset algebra
        let p = 0.8; let q = [0.3, -0.7, 0.45, 0.6].map(V::c); for sc in WAVES { let r = rows(&q, p, sc); assert_eq!(r.len(), GL - 1);
            for (b, (o, bi, bj)) in ORD.into_iter().enumerate() { let t = ORD.iter().position(|x| *x == (o, bj, bi)).unwrap();
                for i in 0..10 { for a in 0..4 { let (l, d) = (at(&r, L, (10, 4), b, i, a), at(&r, DIV, (4, 10), t, a, i)); assert!((l - 2. * d).abs() < 1e-13, "L {l} div {d}"); } }
                for a in 0..4 { for i in 0..10 { let (x, y) = (at(&r, DTR, (4, 10), b, a, i), at(&r, GR, (4, 1), b, a, 0) * if SYM[i].0 == SYM[i].1 { 1. } else { 0. }); assert!((x - y).abs() < 1e-14); } } }
            for (i, s) in SYM.iter().enumerate() { assert_eq!(at(&r, TR, (1, 10), 1, 0, i), (s.0 == s.1) as u8 as f64); }
        }
    }
    #[test]
    fn grown_axes() {                                            // factor 1 does not change the grid, 1.5 is denser only along its own axis, the segment ends are in place, the integral of a Gaussian is the same
        for p in [0.1, 0.3, 0.52, 1.06, 4.] { let q = |a: &[(f64, f64)]| a.iter().map(|(x, w)| w * (-x * x).exp()).sum::<f64>(); let a = axes(p, 0.); assert_eq!(a, axes_grown(p, 0., [1.; 3]));
            let (b, c) = (axes_grown(p, 0., [1.5, 1., 1.]), axes_grown(p, 0., [1., 1.5, 1.])); assert!(b.1 == a.1 && c.0 == a.0 && b.0.len() * 2 >= a.0.len() * 3 && c.1.len() * 2 >= a.1.len() * 3); for (x, y) in [(&b.0, &a.0), (&c.1, &a.1)] { assert!((q(x) - q(y)).abs() < 1e-10, "{p} {:e}", q(x) - q(y)); } }
    }
    #[test]
    fn parts() {                                                 // the grid parts together give all of it, each point once; [0, 1] is the grid itself
        let (x, _) = axes_grown(0.05, 0., [1.; 3]); assert_eq!(share(x.clone(), [0, 1]), x); for n in [2, 7, 8] { let mut v: Vec<(f64, f64)> = (0..n).flat_map(|i| share(x.clone(), [i, n])).collect(); let mut w = x.clone(); assert_eq!(v.len(), w.len()); for v in [&mut v, &mut w] { v.sort_by(|a, b| a.0.total_cmp(&b.0)); } assert_eq!(v, w); }
    }
    #[test]
    fn wide_axes() {                                             // wider by a factor of 1.2: q_x up to p + 1.2 Q, |q_perp| up to 1.2 Q (length and cube of the radius are exact), the Gaussian does not change from this
        for p in [0.03, 0.1, 0.52, 1.06, 5.1, 8.5] { let (x, y) = axes_grown(p, 0., [1.6, 1.6, 1.2]); let q = 1.2 * reach(p); let s = |a: &[(f64, f64)], f: &dyn Fn(f64) -> f64| a.iter().map(|(x, w)| w * f(*x)).sum::<f64>();
            let long = if p / 2. > q { 3. * q } else { p + q }; assert!((s(&x, &|_| 1.) - long).abs() < 1e-9 && (s(&y, &|y| 3. * y * y) - q.powi(3)).abs() < 1e-9, "{p}: {} {}", s(&x, &|_| 1.), s(&y, &|y| 3. * y * y));
            let g = |x: f64| (-(x - p).powi(4)).exp(); let a = axes(p, 0.); assert!((s(&x, &g) - s(&a.0, &g)).abs() < 1e-9, "{p}: {:e}", s(&x, &g) - s(&a.0, &g)); }
    }
    #[test]
    fn shift_zero() {                                            // int (2F(q) - F(q-p) - F(q+p)) d^4q = 0; the grid error is divided by p^4, as in S. 60 points in q_x at p = 0.02 give 0.23 and -0.97
        let f = |z: f64| (-z * z).exp() / ((z / 1.7 - 1.).powi(2) + 0.028);
        for p in [0.02, 0.03, 0.04, 0.05, 0.07, 0.1] { let (x, y) = axes_grown(p, 0., [1.; 3]); let (mut s, mut n) = (0f64, 0f64);
            for (x, u) in &x { for (y, v) in &y { let (w, r) = (u * v * y * y, y * y); let c = f(x * x + r); n += w * c; s += w * (2. * c - f((x - p).powi(2) + r) - f((x + p).powi(2) + r)); } }
            let e = s / n / p.powi(4); assert!(e.abs() < 0.05, "{p}: {e:.1e}"); }
    }
    #[test]
    fn cut_far() {                                               // int d_mu (q_mu f) d^4q = int (4 f + 2 z f') = 0, f = z^2 exp(-z^2): in T such total derivatives cancel at p = 0, but the cutoff leaves a boundary term which is not small in p. Error in units of S; with a cutoff of 2.35 at p = 0.02 it is 0.05
        for p in [0.02, 0.03, 0.05, 0.07, 0.1, 0.2] { let (x, y) = axes_grown(p, 0., [1.; 3]); let (mut s, mut n) = (0f64, 0f64);
            for (x, u) in &x { for (y, v) in &y { let (w, z) = (u * v * y * y, x * x + y * y); let g = (-z * z).exp(); n += w * g; s += w * (8. * z * z - 4. * z.powi(4)) * g; } }
            let e = 240. * s / n / p.powi(4); println!("{p}: {e:.1e}"); assert!(e.abs() < 2e-3, "{p}: {e:.1e}"); }
    }
    #[test]
    fn lean_grid() {                                             // volume and Gaussian centred at p, as with the dense grid
        for p in [0.2, 0.8, 1.6, 5.1, 17.] { for w in 0..2 { let f = |d: f64| { let g = grid(p, w, d); let r = |q: &[f64; 4]| (q[0] - p).powi(2) + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]; [g.iter().map(|x| x.1).sum::<f64>(), g.iter().map(|(q, w)| w * (-r(q)).exp()).sum(), g.iter().map(|(q, w)| w * r(q).sqrt() * (-r(q)).exp()).sum()] }; for (a, b) in f(0.).iter().zip(f(4.)) { assert!((a / b - 1.).abs() < 2e-4, "{p} {w}: {a} {b}"); } } }
    }
    #[test]
    fn near_poles() {                                            // narrow peaks of the propagator at P = 1.7 (width sqrt 0.028) and 6.6 (sqrt 0.0024) from both lines, as in the solutions at s = 0.017: working grid against a twice denser one
        let d = |z: f64| [(1.7, 0.028), (6.6, 0.0024)].iter().map(|(c, e)| 1. / ((z / c - 1.).powi(2) + e)).sum::<f64>();
        for p in [0.1, 0.4, 0.8, 1.2, 1.6, 2.4, 3.2, 5.1, 8.5, 17.] { let f = |g: [f64; 3]| { let (x, y) = axes_grown(p, 0., g); x.iter().map(|(x, u)| y.iter().map(|(y, v)| { let (a, b) = (x * x + y * y, (x - p).powi(2) + y * y); u * v * y * y * (d(a) * (-a * a).exp() + d(b) * (-b * b).exp()) }).sum::<f64>()).sum::<f64>() };
            let (a, b) = (f([1.; 3]), f([2., 2., 1.])); println!("{p} {:.1e}", a / b - 1.); assert!((a / b - 1.).abs() < 1e-4, "{p}: {a} {b}"); }
    }
    #[test]
    fn grid_volume() {                                           // int d^4q/pi^2 over q_x and the ball |q_perp| < Q: (4 pi Q^3/3)(2 (p + Q))/pi^2; Gaussian
        for w in 0..2 { for dens in [1., 1.5] { let g = grid(0.9, w, dens); assert_eq!(g.len(), if dens == 1. { 37 * 18 } else { 56 * 27 } * [3, 1][w]); let s: f64 = g.iter().map(|x| x.1).sum(); let e = 4. / 3. * 2.35f64.powi(3) * 2. * 3.25 / std::f64::consts::PI; assert!((s / e - 1.).abs() < 1e-12, "{s} {e}"); } }
    }
    #[test]
    fn keys() { assert_eq!(key(13, [4, 5, 0]), 4); assert_eq!(key(15, [4, 7, 0]), 18); assert_eq!(key(15, [3, 7, 0]), 12); let mut k = K2.to_vec(); k.sort(); k.dedup(); assert_eq!(k.len() + 2 * K1.len(), NK); }
}
#[cfg(test)]
mod poly {
    use super::*;
    /// Each number of a raw row (except the weight) is a homogeneous polynomial in q and p: degree and check.
    #[test]
    fn homogeneous() {
        let q = [0.37, -0.21, 0.55, 0.43]; let p = 0.8; let mut hist = std::collections::BTreeMap::new(); let mut bad = 0;
        for sc in WAVES { let f = |k: f64| -> Vec<f64> { rows(&q.map(|x| V::c(k * x)), k * p, sc).iter().map(|v| v.0[0]).collect() }; let (a, b, c) = (f(1.), f(2.), f(3.));
            for i in 0..a.len() { if a[i].abs() < 1e-13 && b[i].abs() < 1e-11 { *hist.entry(-1).or_insert(0) += 1; continue; } let d = (b[i] / a[i]).log2(); let n = d.round(); let e = (c[i] / a[i]).ln() / 3f64.ln(); if (d - n).abs() > 1e-9 || (e - n).abs() > 1e-9 { bad += 1; } *hist.entry(n as i32).or_insert(0) += 1; } }
        println!("degrees (-1 - zeros): {hist:?}; not homogeneous {bad}"); assert_eq!(bad, 0);
    }
    /// A polynomial of degree n in x: the finite difference of order n + 1 is zero.
    #[test]
    fn degree() {
        for sc in WAVES { let n = 10; let v: Vec<Vec<f64>> = (0..n + 1).map(|i| rows(&[0.1 + 0.3 * i as f64, 0.2, -0.3, 0.4].map(V::c), 0.7, sc).iter().map(|v| v.0[0]).collect()).collect();
            let mut top = [0f64; 11]; let mut d = v.clone(); for (k, t) in top.iter_mut().enumerate() { *t = d.iter().flat_map(|r| r.iter()).fold(0., |a: f64, b| a.max(b.abs())); if k == n { break; } d = d.windows(2).map(|w| w[1].iter().zip(&w[0]).map(|(a, b)| a - b).collect()).collect(); } println!("differences by order: {}", top.map(|x| format!("{x:.1e}")).join(" ")); assert!(top[6] > 1e-5 * top[0] && top[9] < 1e-12 * top[0], "degree not 6...8"); }
    }
}
