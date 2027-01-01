//! Vertices g = (1 + s h)^(1/s) on a flat background with tr h = 0 (s = 0 - e^h, s = 1 - 1 + h), written as coefficients of the divided differences C and D: the functions in the vertices can then be changed without recomputing the geometry.
use crate::lanes::Fields;
use gamma2::{geo::*, vert::{chains, Plan}};
use loops::four::F4;
pub fn frame(n: [f64; 2]) -> [V4; 4] { [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., n[1], -n[0]], [0., 0., n[0], n[1]]] }
/// Modes for direction n in the (2, 3) plane: five of spin 2 and a scalar with zero trace, norm h_ab h_ab = 1.
pub fn modes(n: [f64; 2]) -> [M4; 6] {
    let e = frame(n); let lin = |l: &[(f64, usize, usize)]| -> M4 { let mut o = [0.; 16]; for (c, a, b) in l { for i in 0..16 { o[i] += c * 0.5 * (e[*a][i / 4] * e[*b][i % 4] + e[*b][i / 4] * e[*a][i % 4]); } } o };
    let (s2, s6, s12) = (2f64.sqrt(), 6f64.sqrt(), 12f64.sqrt()); [lin(&[(s2, 0, 1)]), lin(&[(s2, 0, 2)]), lin(&[(s2, 1, 2)]), lin(&[(1. / s2, 0, 0), (-1. / s2, 1, 1)]), lin(&[(1. / s6, 0, 0), (1. / s6, 1, 1), (-2. / s6, 2, 2)]), lin(&[(-1. / s12, 0, 0), (-1. / s12, 1, 1), (-1. / s12, 2, 2), (3. / s12, 3, 3)])]
}
/// Parity of modes under reflection of axes 0 (bit 1) and 1 (bit 2): a vertex with an odd product of modes is zero.
pub const ODD: [u8; 6] = [3, 1, 2, 0, 0, 0];
/// External waves at p along axis 3: mode number and weight; the first three are spin 2 (instead of averaging over the direction of q), the last is the scalar.
pub const WAVES: [(usize, f64); 4] = [(4, 0.2), (1, 0.4), (3, 0.4), (5, 1.)];
/// Factors at h^2, h^3, h^4 in g, multiplied by n!: for e^h ones, for 1 + h zeros.
fn powers(s: f64) -> [f64; 5] { let a = 1. - s; let b = a * (1. - 2. * s); [1., 1., a, b, b * (1. - 3. * s)] }
/// Composite leg: sum of products over permutations / n! with the factor of the metric form.
fn blend(h: &[M4; 4], mask: usize, c: &[f64; 5]) -> M4 {
    let l: Vec<usize> = (0..4).filter(|i| mask >> i & 1 == 1).collect(); if l.len() == 1 { return h[l[0]]; }
    fn go(h: &[M4; 4], left: &[usize], p: &M4, o: &mut M4) { if left.is_empty() { return acc(o, 1., p); } for (i, x) in left.iter().enumerate() { let mut r = left.to_vec(); r.remove(i); go(h, &r, &mm(p, &h[*x]), o); } }
    let mut o = [0.; 16]; go(h, &l, &ID, &mut o); o.map(|x| x * c[l.len()] / [1., 1., 2., 6., 24.][l.len()])
}
/// Partitions of the set of legs into composite ones; full - the common list of differences.
pub struct Parts { pub list: Vec<Vec<usize>>, /** metric form */ pub s: f64, f: usize, full: Plan, l: Vec<(Vec<usize>, Plan, Vec<usize>)> }
impl Parts {
    fn new(f: usize, full: Plan, cls: [usize; 16], s: f64) -> Parts {
        fn split(f: usize) -> Vec<Vec<usize>> { if f == 0 { return vec![vec![]]; } let a = f & f.wrapping_neg(); let mut o = vec![]; for s in subs(f ^ a) { for mut t in split(f ^ a ^ s) { t.push(a | s); o.push(t); } } o }
        // one composite leg gives only the volume, it is in volume; legs with a zero factor are skipped
        let c = powers(s); let l = split(f).into_iter().filter(|b| b.len() > 1 && b.iter().all(|m| c[m.count_ones() as usize] != 0.)).map(|b| { let n = b.len(); let c: [usize; 16] = std::array::from_fn(|s| if s >> n != 0 { 99 } else { cls[(0..n).filter(|i| s >> i & 1 == 1).map(|i| b[i]).sum::<usize>()] }); let p = Plan::new((1 << n) - 1, c); let at = p.list.iter().map(|x| full.list.iter().position(|y| y == x).unwrap()).collect(); (b, p, at) }).collect();
        Parts { list: full.list.clone(), s, f, full, l }
    }
    pub fn two(s: f64) -> Parts { Parts::new(15, Plan::two(), [9, 0, 0, 2, 1, 3, 4, 1, 1, 4, 3, 1, 2, 0, 0, 9], s) }
    pub fn one(s: f64) -> Parts { Parts::new(13, Plan::one(), [9, 0, 9, 9, 2, 1, 9, 9, 1, 2, 9, 9, 0, 9, 9, 9], s) }
    /// Number of coefficients: w, then by C and D for each difference, the last is m.
    pub fn len(&self) -> usize { 2 + 2 * self.list.len() }
    /// Coefficient of the action -(m / s) sqrt g - w R + Ric D Ric - R (C/2 + D/3) R for the product of legs; the legs are traceless.
    pub fn act(&self, k: &[V4; 4], h: &[M4; 4], o: &mut [f64], wt: f64) {
        if self.s == 0. { return self.many(k, &[std::array::from_fn(|i| &h[i])], o, wt); }
        *o.last_mut().unwrap() += wt * self.volume(h); let c = powers(self.s);
        for (b, p, at) in &self.l { let n = b.len(); let mut q = [[0.; 4]; 4]; for (i, m) in b.iter().enumerate() { for j in 0..4 { if m >> j & 1 == 1 { acc(&mut q[i], 1., &k[j]); } } }
            let mut g = Geo::new(q, false); for (i, m) in b.iter().enumerate() { g.set(i, &blend(h, *m, &c)); } let top = (1 << n) - 1; for s in 1..=top { g.fill(s); }
            o[0] -= wt * g.sr[top]; let m = p.list.len(); let (mut rr, mut tt) = (vec![0.; m], vec![0.; m]); chains(&g, p, &mut rr, &mut tt);
            for i in 0..m { o[1 + 2 * at[i]] -= wt * 0.5 * rr[i]; o[2 + 2 * at[i]] += wt * (tt[i] - rr[i] / 3.); } }
    }
    /// The same for many sets of legs at the same momenta: o - the coefficients of the sets in a row.
    pub fn many(&self, k: &[V4; 4], h: &[[&M4; 4]], o: &mut [f64], wt: f64) {
        let n = self.len(); assert!(o.len() == n * h.len()); if self.s != 0. { for (h, o) in h.iter().zip(o.chunks_mut(n)) { self.act(k, &h.map(|h| *h), o, wt); } return; }
        Fields::with(|g| { let mut sum = vec![]; for (h, o) in h.chunks(4).zip(o.chunks_mut(4 * n)) { g.set(self.f, k, h); sum.clear(); sum.resize(self.list.len(), [F4::ZERO; 2]); g.chains(&self.full, &mut sum); let r = g.scalar(self.f).get();
            for (l, o) in o.chunks_mut(n).enumerate() { o[0] -= wt * r[l]; } for (i, s) in sum.iter().enumerate() { let (r, t) = (s[0].get(), s[1].get()); for (l, o) in o.chunks_mut(n).enumerate() { o[1 + 2 * i] -= wt * 0.5 * r[l]; o[2 + 2 * i] += wt * (t[l] - r[l] / 3.); } } } })
    }
    /// Vertex of the term u sqrt g, u = -m / s: sqrt g = exp((1/2s) tr ln(1 + s h)), and -sqrt g / s = const + tr h^2 / 4 - s tr h^3 / 6 + s^2 tr h^4 / 8 - s (tr h^2)^2 / 32. The square gives kappa exactly the mass m, the higher ones vanish at s = 0.
    fn volume(&self, h: &[M4; 4]) -> f64 { let s = self.s; if s == 0. { return 0.; } let tr = |a: &M4, b: &M4| (0..16).map(|i| a[i] * b[(i % 4) * 4 + i / 4]).sum::<f64>(); let l: Vec<&M4> = (0..4).filter(|i| self.f >> i & 1 == 1).map(|i| &h[i]).collect();
        match l[..] { [a, b, c] => -s * tr(&mm(a, b), c), [a, b, c, d] => s * s * (tr(&mm(a, b), &mm(c, d)) + tr(&mm(a, b), &mm(d, c)) + tr(&mm(a, c), &mm(b, d))) - 0.25 * s * (tr(a, b) * tr(c, d) + tr(a, c) * tr(b, d) + tr(a, d) * tr(b, c)), _ => unreachable!() } }
}
/// Ghosts F[delta_c h], F h = (div h, trace) with a rigid gauge from the background.
pub fn lie(h: &M4, p: &V4, q: &V4, c: &V4) -> M4 { let hc: V4 = std::array::from_fn(|a| (0..4).map(|b| h[4 * a + b] * c[b]).sum()); let cp = dot(c, p); std::array::from_fn(|i| h[i] * cp + q[i / 4] * hc[i % 4] + q[i % 4] * hc[i / 4]) }
pub fn cond(d: &M4, k: &V4, e: &[V4; 4]) -> [f64; 4] { let v: V4 = std::array::from_fn(|a| (0..4).map(|b| d[4 * a + b] * k[b]).sum()); [dot(&v, &e[0]), dot(&v, &e[1]), dot(&v, &e[2]), 0.5 * dot(k, k).sqrt() * (d[0] + d[5] + d[10] + d[15])] }
fn anti(a: &M4, b: &M4) -> M4 { let (x, y) = (mm(a, b), mm(b, a)); std::array::from_fn(|i| x[i] + y[i]) }
pub fn first(s: f64, h: &M4, p: &V4, q: &V4, c: &V4) -> M4 { let mut d = lie(h, p, q, c); acc(&mut d, -0.5 * (1. - s), &anti(h, &lie(&ID, &[0.; 4], q, c))); d }
/// J = 1 + c2 A + c3 B, J^-1 = 1 - c2 A + (c2^2 A A - c3 B), A x = {h, x}, B x = h h x + h x h + x h h.
pub fn second(l: f64, (h, p): (&M4, &V4), (g, s): (&M4, &V4), q: &V4, c: &V4) -> M4 {
    if l == 1. { return [0.; 16]; } let (c2, c3) = (0.5 * (1. - l), (1. - l) * (1. - 2. * l) / 6.); let sum: V4 = std::array::from_fn(|i| p[i] + s[i]); let x = lie(&ID, &[0.; 4], q, c); let mut d = lie(&anti(h, g).map(|x| c2 * x), &sum, q, c); acc(&mut d, -c2, &anti(h, &lie(g, s, q, c))); acc(&mut d, -c2, &anti(g, &lie(h, p, q, c)));
    for (a, b) in [(h, g), (g, h)] { acc(&mut d, c2 * c2, &anti(a, &anti(b, &x))); let y = mm(a, b); for m in [mm(&y, &x), mm(&mm(a, &x), b), mm(&x, &y)] { acc(&mut d, -c3, &m); } } d
}
/// Loop point: z = q^2, z1 = (q + p)^2, zs = (q - p)^2, weight; a - first-order vertices, in a row by the list Table::idx; b - second-order: [external: spin 2, scalar][internal: spin 2, scalar]; g - ghosts (sum of squares, second order).
#[derive(Clone)]
pub struct Node { pub z: f64, pub z1: f64, pub zs: f64, pub w: f64, pub a: Vec<f64>, pub b: Vec<f64>, pub g: [[f64; 2]; 2] }
/// Nonzero first-order vertices: (external wave, output, input).
pub fn pairs() -> Vec<(usize, usize, usize)> { let mut o = vec![]; for w in 0..4 { for a in 0..6 { for b in 0..6 { if ODD[WAVES[w].0] ^ ODD[a] ^ ODD[b] == 0 { o.push((w, a, b)); } } } } o }
pub fn node(l: f64, r: f64, t: f64, w: f64, one: &Parts, two: &Parts) -> Node {
    let (n, m) = ([t.sin(), t.cos()], [r * t.sin(), r * t.cos() + l]); let z1 = m[0] * m[0] + m[1] * m[1]; let s = z1.sqrt(); let n1 = [m[0] / s, m[1] / s]; let (p, q, k): (V4, V4, V4) = ([0., 0., 0., l], [0., 0., r * n[0], r * n[1]], [0., 0., m[0], m[1]]); let neg = |x: V4| x.map(|v| -v);
    let (mi, mo, ext) = (modes(n), modes(n1), modes([0., 1.])); let s0 = one.s; let zero = [0.; 16]; let (ei, eo) = (frame(n), frame(n1)); let ls = pairs(); let (n1l, n2l) = (one.len(), two.len()); let (mut a, mut b, mut g) = (vec![0.; ls.len() * n1l], vec![0.; 4 * n2l], [[0.; 2]; 2]);
    one.many(&[p, [0.; 4], neg(k), q], &ls.iter().map(|(iw, jo, ji)| [&ext[WAVES[*iw].0], &zero, &mo[*jo], &mi[*ji]]).collect::<Vec<_>>(), &mut a, 1.);
    let mut four = vec![0.; 24 * n2l]; two.many(&[p, neg(p), neg(q), q], &(0..24).map(|n| { let (h, i) = (&ext[WAVES[n / 6].0], &mi[n % 6]); [h, h, i, i] }).collect::<Vec<_>>(), &mut four, 1.); for (n, c) in four.chunks(n2l).enumerate() { let x = 2 * (n / 6 == 3) as usize + (n % 6 == 5) as usize; for (o, c) in b[x * n2l..].iter_mut().zip(c) { *o += WAVES[n / 6].1 * c; } }
    for (iw, (at, wt)) in WAVES.iter().enumerate() { let h = &ext[*at]; let e = (iw == 3) as usize;
        let up: [[f64; 4]; 4] = std::array::from_fn(|c| cond(&first(s0, h, &p, &q, &ei[c]), &k, &eo)); let dn: [[f64; 4]; 4] = std::array::from_fn(|c| cond(&first(s0, h, &neg(p), &k, &eo[c]), &q, &ei));
        for c in 0..4 { for o in 0..4 { g[e][0] += wt * up[c][o] * dn[o][c]; } g[e][1] += wt * cond(&second(s0, (h, &p), (h, &neg(p)), &q, &ei[c]), &q, &ei)[c]; } }
    Node { z: r * r, z1, zs: r * r + l * l - 2. * r * l * n[1], w, a, b, g }
}
#[cfg(test)]
#[path = "exact/geom.rs"]
mod exact;
