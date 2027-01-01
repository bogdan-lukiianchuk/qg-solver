//! Subtracted L(0, 0) from a table in |l|. At slow p and q the integrand is bilinear in the modes h(p) and h(q) (any traceless ones), for phi and ψ at s = 0 linear in p and q, for the Yukawa and the slope of ψ independent of them, and everything rotates together with l. So numbers in the frame where l is along axis 0 are enough: one table per solution instead of a calculation at every point.
use crate::{Grav, Heaps, Room, Side, Weight, M4, V4};
use psicurv::direct::{exact, ray::Amp, spin};
/// Traceless symmetric matrices in the basis.
const SYM: usize = 9;
/// Numbers of a pair of matrices: for the first 12 numbers of Amp::flat (phi and ψ at s = 0) - by the eight components of p and q, for the others one.
const LIN: usize = 12; const ALL: usize = 8 * LIN + Amp::N - LIN;
/// Leg momentum during construction; table nodes - uniform step STEP in place, polynomial over SIX nodes.
const EPS: f64 = 1e-4; const STEP: f64 = 0.07; const SIX: usize = 8;
type Q = [f64; 4];
fn qm(a: &Q, b: &Q) -> Q { [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]] }
fn conj(a: &Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
/// Orthonormal basis: six off-diagonal, three diagonal.
fn basis() -> [M4; SYM] { let mut o = [[0.; 16]; SYM]; let mut n = 0; let c = 0.5f64.sqrt(); for a in 0..4 { for b in a + 1..4 { o[n][4 * a + b] = c; o[n][4 * b + a] = c; n += 1; } } for d in 1..4 { let s = 1. / ((d * (d + 1)) as f64).sqrt(); for i in 0..d { o[n][5 * i] = s; } o[n][5 * d] = -(d as f64) * s; n += 1; } o }
/// Numbers of one Heaps part: which are nonzero and their values [node][number] in a row.
struct Part { list: Vec<[u8; 3]>, v: Vec<f64> }
/// Table.
pub struct Zero { e: [M4; SYM], part: Vec<Part>, nodes: usize }
/// Place of |l| = r in the table: logarithm, refined fivefold near r ~ 1, where the scalar line has a narrow maximum.
fn place(r: f64) -> f64 { (1. + r / 0.3).ln() + 1.5 * (((r - 0.95) / 0.5).atan() + 1.9f64.atan()) }
fn radius(i: usize) -> f64 { let u = (i as f64 + 0.5) * STEP; let (mut a, mut b) = (0., 1e6); for _ in 0..80 { let c = 0.5 * (a + b); if place(c) < u { a = c; } else { b = c; } } 0.5 * (a + b) }
impl Zero {
    /// Up to |l| = top; act - action of the fields.
    pub fn new(g: &Grav, act: (&exact::Act, &spin::Act), top: f64, nt: usize) -> Zero {
        let nodes = (place(top) / STEP).ceil() as usize + SIX; Zero::build(g, act, nodes, &(0..nodes).collect::<Vec<_>>(), nt)
    }
    /// Table of nodes nodes, only only of them computed, the rest zeros.
    fn build(g: &Grav, act: (&exact::Act, &spin::Act), nodes: usize, only: &[usize], nt: usize) -> Zero {
        let e = basis(); let parts = if g.marks.is_some() { crate::PARTS } else { 2 }; let all: Vec<Vec<f64>> = loops::quick::spread(only.len(), nt, |i| Zero::node(g, act, &e, radius(only[i]), parts));
        // zeros under rotations around l are not stored: the threshold is from the largest number of the node
        let size = SYM * SYM * ALL; let part = (0..parts).map(|k| { let mut on = vec![false; size]; for v in &all { let v = &v[k * size..][..size]; for lin in [true, false] { let near = |n: usize| (n % ALL < 8 * LIN) == lin; let top = v.iter().enumerate().filter(|(n, _)| near(*n)).fold(0f64, |m, (_, x)| m.max(x.abs())); for (n, x) in v.iter().enumerate() { if near(n) && x.abs() > 1e-8 * top { on[n] = true; } } } } let at: Vec<usize> = (0..size).filter(|n| on[*n]).collect(); Part { list: at.iter().map(|n| [(n / ALL / SYM) as u8, (n / ALL % SYM) as u8, (n % ALL) as u8]).collect(), v: { let mut o = vec![0.; nodes * at.len()]; for (i, v) in only.iter().zip(&all) { for (o, n) in o[i * at.len()..].iter_mut().zip(&at) { *o = v[k * size + n]; } } o } } }).collect(); Zero { e, part, nodes }
    }
    /// How many numbers a node stores, by parts.
    pub fn sizes(&self) -> Vec<usize> { self.part.iter().map(|p| p.list.len()).collect() }
    /// All numbers at l = (r, 0, 0, 0): [part][matrix p][matrix q][number].
    fn node(g: &Grav, act: (&exact::Act, &spin::Act), e: &[M4; SYM], r: f64, parts: usize) -> Vec<f64> {
        let size = SYM * SYM * ALL; let mut o = vec![0.; parts * size]; let get = |i: usize| e.get(i).copied().unwrap_or([0.; 16]); let l = [r, 0., 0., 0.]; let mut room = Room::default(); let eps = EPS * r.min(1.);
        for a in 0..SYM.div_ceil(4) { for b in 0..SYM.div_ceil(6) { let out: [M4; 4] = std::array::from_fn(|i| get(4 * a + i)); let m: [M4; 6] = std::array::from_fn(|i| get(6 * b + i)); let list: Vec<(usize, usize)> = (0..24).map(|n| (n / 6, n % 6)).filter(|(i, j)| 4 * a + i < SYM && 6 * b + j < SYM).collect();
            let mut run = |p: V4, q: V4| -> Heaps { let mut h = Heaps::default(); Side::of(g, (out, p), (m, q), list.clone()).at(g, act, &l, Weight { w: 1., part: 1., rest: 1. }, [true; 3], &mut room, &mut h); h };
            let mut put = |h: &Heaps, c: f64, at: &dyn Fn(usize) -> Option<usize>| for (k, h) in h[..parts].iter().enumerate() { for (i, j) in &list { let v = h[*i][*j].flat(); let to = &mut o[k * size + ((4 * a + i) * SYM + 6 * b + j) * ALL..][..ALL]; for (n, v) in v.iter().enumerate() { if let Some(n) = at(n) { to[n] += c * v; } } } };
            put(&run([0.; 4], [0.; 4]), 1., &|n| (n >= LIN).then(|| n + 7 * LIN)); for d in 0..8 { for s in [1., -1.] { let k: V4 = std::array::from_fn(|i| if i == d % 4 { s * eps } else { 0. }); let h = if d < 4 { run(k, [0.; 4]) } else { run([0.; 4], k) }; put(&h, 0.5 * s / eps, &|n| (n < LIN).then(|| 8 * n + d)); } } } }
        // the share |l| > 1 is a step, it cannot be drawn between nodes: the table holds the whole term, the step is in add
        if parts > 2 { let (a, b) = o.split_at_mut(crate::FAR4 * size); b[..size].copy_from_slice(&a[2 * size..]); } o
    }
}
/// Legs p and q of the table: their modes and momenta.
pub struct Slow<'a> { pub out: &'a [M4; 4], pub m: &'a [M4; 6], pub p: V4, pub q: V4, pub list: &'a [(usize, usize)] }
impl Zero {
    /// Add the subtracted term at momentum l with weight w. phi and ψ at s = 0 - at p and q themselves, without scale.
    pub fn add(&self, x: &Slow, l: &V4, w: Weight, o: &mut Heaps) {
        let r = l.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-12); let n: Q = l.map(|x| x / r); let back = conj(&n); let col: [Q; 4] = std::array::from_fn(|b| qm(&back, &std::array::from_fn(|i| (i == b) as u8 as f64))); // v -> n* v: l becomes directed along axis 0
        let turn = |h: &M4| -> [f64; SYM] { let mut t = [0.; 16]; for a in 0..4 { for b in 0..4 { let c = h[4 * a + b]; if c != 0. { for i in 0..4 { for j in 0..4 { t[4 * i + j] += c * col[a][i] * col[b][j]; } } } } } std::array::from_fn(|k| self.e[k].iter().zip(&t).map(|(e, t)| e * t).sum()) };
        let (ca, cb) = (x.out.each_ref().map(turn), x.m.each_ref().map(turn)); let (p, q) = (qm(&back, &x.p), qm(&back, &x.q)); let k: [f64; 8] = std::array::from_fn(|i| if i < 4 { p[i] } else { q[i - 4] });
        // nodes and weights in |l|
        let u = place(r) / STEP - 0.5; let i0 = (u.floor() as isize + 1 - SIX as isize / 2).clamp(0, (self.nodes - SIX) as isize) as usize; let t = u - i0 as f64; assert!(t < SIX as f64, "|l| beyond the table edge"); let c: [f64; SIX] = std::array::from_fn(|i| (0..SIX).filter(|j| *j != i).map(|j| (t - j as f64) / (i as f64 - j as f64)).product());
        for (h, tab) in self.part.iter().enumerate() { if h == crate::FAR4 && r <= 1. { continue; } let w = |b: usize| w.of(b, h >= 2); if x.list.iter().all(|x| w(x.1) == 0.) { continue; } let len = tab.list.len(); let rows: [&[f64]; SIX] = std::array::from_fn(|i| &tab.v[(i0 + i) * len..][..len]); let mut sum = [[0.; Amp::N]; 24];
            for (n, [i, j, k0]) in tab.list.iter().enumerate() { let mut v = 0.; for i in 0..SIX { v += c[i] * rows[i][n]; } let k0 = *k0 as usize; let (to, v) = if k0 < 8 * LIN { (k0 / 8, v * k[k0 % 8]) } else { (k0 - 7 * LIN, v) }; for (s, (a, b)) in sum.iter_mut().zip(x.list) { s[to] += v * ca[*a][*i as usize] * cb[*b][*j as usize]; } }
            for (s, (a, b)) in sum.iter().zip(x.list) { o[h][*a][*b].put(w(*b), &restore(&Amp::from(s), &n, &col)); } }
    }
}
/// Amplitude back to the former axes: vectors - by n on the left, a pair of odd blocks (A, B) -> (n A, B n*), of even ones (X, Y) -> (n X n*, Y).
fn restore(a: &Amp, n: &Q, col: &[Q; 4]) -> Amp { let b = conj(n); let odd = |t: &[Q; 2]| [qm(n, &t[0]), qm(&t[1], &b)]; let s = a.slope.each_ref().map(odd); Amp { phi: qm(n, &a.phi), psi: odd(&a.psi), yuk: [qm(&qm(n, &a.yuk[0]), &b), a.yuk[1]], slope: std::array::from_fn(|x| std::array::from_fn(|t| std::array::from_fn(|i| (0..4).map(|k| col[x][k] * s[k][t][i]).sum()))) } }
#[cfg(test)] fn size(x: &crate::Pairs) -> f64 { x.iter().flatten().flat_map(|a| a.flat()).fold(0., |m, x| m.max(x.abs())) }
#[cfg(test)]
mod tests { use super::*;
    /// Table against direct calculation at momenta compressed LOW times: at different points, all parts.
    #[test]
    fn table() {
        let st = crate::tests::state(); let bare = Grav::new(&st, [0.; 2], 0.); let whole = Grav::new(&st, [0.; 2], 0.).probe(); let (f, s) = (exact::Act::default(), spin::Act::default()); let (p, q) = ([0., 0., 0., 0.8], [0., 0., 1.16, 0.59]); let list: Vec<(usize, usize)> = crate::PAIRS.iter().map(|x| (x.0, x.1)).collect(); let (out, m) = (crate::outer(), crate::modes(&q)); let x = Slow { out: &out, m: &m, p, q, list: &list };
        let mut worst = 0f64;
        for (g, parts, l) in [(&whole, crate::PARTS, [0.3, -0.2, 0.5, 0.4]), (&bare, 2, [-0.05, 0.02, 0.01, 0.12])] { let r = l.iter().map(|x: &f64| x * x).sum::<f64>().sqrt(); let zero = Zero::around(g, (&f, &s), &[r]); let (mut a, mut b) = (Heaps::default(), Heaps::default()); zero.add(&x, &l, Weight { w: 0.7, part: 1.5, rest: 0.6 }, &mut a); let e = 2e-5; let mut room = Room::default();
            for sg in [1., -1.] { let mut h = Heaps::default(); Side::of(g, (out, [0., 0., 0., sg * e * 0.8]), (m, q.map(|q| sg * e * q)), list.clone()).at(g, (&f, &s), &l, Weight { w: 0.7, part: 1.5, rest: 0.6 }, [true; 3], &mut room, &mut h); for (b, h) in b.iter_mut().flatten().flatten().zip(h.iter().flatten().flatten()) { let mut h = *h; h.phi = h.phi.map(|v| sg * v / e); h.psi = h.psi.map(|q| q.map(|v| sg * v / e)); b.put(0.5, &h); } }
            // the part 'C and D' of h^3 at slow p and q is an exact zero, only rounding of differences remains of it: the threshold is from the largest part
            let most = (0..parts).map(|k| size(&b[k])).fold(0., f64::max); for k in 0..parts { let top = size(&b[k]); let bad = a[k].iter().flatten().zip(b[k].iter().flatten()).flat_map(|(a, b)| a.flat().into_iter().zip(b.flat())).fold(0f64, |m, (a, b)| m.max((a - b).abs())); println!("r {r:.2}, part {k}: {bad:.1e} of {top:.1e}; numbers {:?}", zero.sizes()); worst = worst.max((bad - 1e-9 * most.max(1.)).max(0.) / top.max(1e-30)); } }
        assert!(worst < 2e-5, "{worst:.1e}");
    }
}
impl Zero {
    /// Only the nodes near the given |l|: for checks.
    #[cfg(test)]
    pub fn around(g: &Grav, act: (&exact::Act, &spin::Act), rs: &[f64]) -> Zero { let mut only: Vec<usize> = rs.iter().flat_map(|r| { let i = ((place(*r) / STEP - 0.5).floor() as usize + 1).saturating_sub(SIX / 2); i..i + SIX }).collect(); only.sort(); only.dedup(); Zero::build(g, act, only[only.len() - 1] + 1, &only, 3) }
}
