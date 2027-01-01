//! Added term to the sources of vertices with two h (external p and -p) and with one, when the input of the outer loop is not the transition rule but a direct calculation of the vertex with h(p) and h(q).
use crate::{modes, outer, pairs, Grav, Heaps, AT3, AT33, AT4, TWINS, PAIRS, PARTS, UNITS, V4}; use psicurv::point::Point;
use joint::exact::{act, shapes_of}; use joint::TOP;
use psicurv::direct::{exact, kernel::*, ray::{gain_all, gain_one, guess, plane, tree, Amp, Gain}, spin, Verts};
/// Sources: two h - [spin 2, scalar][Yukawa, ψ, phi] in a row, then one h (scalar) - [Yukawa; ψ at s = 0, along, across; phi].
pub type Row = [f64; 11];
/// Place of the Yukawa with one h in Row.
const MASS_ONE: usize = 6;
/// How many kinds.
pub const WAYS: usize = 7 + 2 * UNITS + TWINS.len(); /// Starts of the kinds: shifts h^4, shifts h^3, products of h^3 shifts.
pub const SHIFT4: usize = 7; pub const SHIFT3: usize = SHIFT4 + UNITS; pub const SHIFT33: usize = SHIFT3 + UNITS;
/// What stands at the input. The kind '-p too' does not enter the answer: both external h on one tree of gravitons, the other terms of the same group (correction to the coupling h^3) are not computed here, and this arrangement alone grows as p^6. Kinds with the h^4 vertex are shares of the second kind and its response to unit shifts; h^3 shifts - response of both first kinds and of the places with h(-p) on the graviton line, in first and second order. The sources are a polynomial of second degree in the h^3 shift and first in h^4, so the kinds give them exactly at any shifts (shifted).
pub const KINDS: [&str; WAYS] = ["directly, without 'both on the graviton'", "'both on the graviton', -p on the field", "rule", "'both on the graviton', -p too", "of it h^4", "h^4, |l| > 1", "h^4 with the scalar mode", "h^4: w + 1", "h^4: C + 1", "h^4: D + 1", "h^3: w + 1", "h^3: C + 1", "h^3: D + 1", "h^3: w w", "h^3: w C", "h^3: w D", "h^3: C C", "h^3: C D", "h^3: D D"];
/// Weights of the kinds: the named ones, the rest are zero.
pub const fn only(x: &[(usize, f64)]) -> [f64; WAYS] { let mut o = [0.; WAYS]; let mut i = 0; while i < x.len() { o[x[i].0] = x[i].1; i += 1; } o }
/// Weights of the kinds at shifts [h^3: w, C, D; h^4: w, C, D], without the answer itself.
pub fn shifted(s: &[f64]) -> [f64; WAYS] { assert!(s.len() == 2 * UNITS); let mut o = [0.; WAYS]; for k in 0..UNITS { o[SHIFT3 + k] = s[k]; o[SHIFT4 + k] = s[UNITS + k]; } for (n, (i, j)) in TWINS.into_iter().enumerate() { o[SHIFT33 + n] = s[i] * s[j]; } o }
/// Sum of kinds that replaces the rule.
pub const SWAP: [f64; WAYS] = only(&[(0, 1.), (1, 1.), (2, -1.)]);
/// Vertex nodes: in |q| (Chebyshev in r / (1 + r)) and in angle, loop points per series, series, top |q| above p.
#[derive(Clone, Copy, Debug)] pub struct Dots { pub nr: usize, pub na: usize, pub n: usize, pub lots: usize, pub top: f64 }
/// How many loop points to give each node if its contribution to the noise of the answer at PILOT points is s: on average n per node in total, equally by benefit. The lattice noise falls as n^-0.75, so the share is s^0.8; powers of two from PILOT to 16 n, except 128: there all pairs are still at every point, and 256 cost the same.
pub fn split(s: &[f64], n: usize) -> Vec<usize> { let w: Vec<f64> = s.iter().map(|s| s.powf(0.8)).collect(); let sum: f64 = w.iter().sum(); let all = (n * s.len()) as f64; w.iter().map(|w| { let x = if sum > 0. { all * w / sum } else { n as f64 }; let x = 2usize.pow(x.max(1.).log2().round() as u32).clamp(PILOT.min(n), 16 * n); if x == 128 && n > 128 { 256 } else { x } }).collect() }
/// Points and series in the trial calculation; the numbers of its series start from FAR, otherwise there would be more points where the answers themselves happen to be large.
pub const PILOT: usize = 64; const TRIES: usize = 4; const FAR: usize = 1 << 20;
/// Series numbers of the trial calculation at node n.
fn trial(n: usize) -> std::ops::Range<usize> { FAR + TRIES * n..FAR + TRIES * (n + 1) }
impl Dots {
    /// Node i: momentum q and whether the loop points are reflected. For angles t and pi - t the points are reflections of each other, so the number of points and the series numbers are shared - those of node same.
    fn place(&self, top: f64, i: usize) -> (V4, bool) { let (u, a) = (cheb(self.nr, 0., top / (top + 1.))[i / self.na], cheb(self.na, 0., std::f64::consts::PI)[i % self.na]); let r = u / (1. - u); ([0., 0., r * a.sin(), r * a.cos()], self.same(i) != i) }
    fn same(&self, i: usize) -> usize { i / self.na * self.na + (i % self.na).min(self.na - 1 - i % self.na) }
    /// Nodes that own points: the first half of the angles.
    fn first(&self) -> Vec<usize> { (0..self.nr * self.na).filter(|i| self.same(*i) == *i).collect() }
    /// Compute all nodes, [node][series]: count(node, points, series number); points - points at the first nodes. Large nodes go first: otherwise the last thread finishes one alone.
    fn deal<T: Send + Sync>(&self, points: &[usize], nt: usize, count: &(dyn Fn(usize, usize, usize) -> T + Sync)) -> Vec<Vec<T>> {
        let first = self.first(); let size = |i: usize| points[first.iter().position(|k| *k == self.same(i)).unwrap()]; let all = self.nr * self.na; let mut order: Vec<usize> = (0..all).collect(); order.sort_by_key(|i| std::cmp::Reverse(size(*i))); let parts: Vec<(usize, usize)> = order.iter().flat_map(|i| (0..self.lots).map(move |l| (*i, l))).collect();
        let done = loops::quick::spread(parts.len(), nt, |k| { let (i, l) = parts[k]; count(i, size(i), self.lots * self.same(i) + l) }); let mut at: Vec<Vec<T>> = (0..all).map(|_| vec![]).collect(); for ((i, _), x) in parts.iter().zip(done) { at[*i].push(x); } at
    }
}
fn cheb(n: usize, a: f64, b: f64) -> Vec<f64> { (0..n).map(|i| 0.5 * (a + b) - 0.5 * (b - a) * (std::f64::consts::PI * (i as f64 + 0.5) / n as f64).cos()).collect() }
/// Weights of the Lagrange polynomial at the point t.
pub fn weights(x: &[f64], t: f64) -> Vec<f64> { (0..x.len()).map(|i| (0..x.len()).filter(|j| *j != i).map(|j| (t - x[j]) / (x[i] - x[j])).product()).collect() }
/// Reflection of axis 2 for the numbers Amp::flat: vector v -> v with v_2 reversed, for a pair of quaternions (a, b) -> (-n b n, -n a n), n is the imaginary unit 2.
fn mirror(a: &[f64; Amp::N]) -> [f64; Amp::N] { let mut o = *a; o[2] = -a[2]; for i in (4..Amp::N).step_by(8) { let s = if (36..44).contains(&i) { -1. } else { 1. }; for t in 0..2 { for k in 0..4 { o[i + 4 * t + k] = s * if k % 2 == 1 { -1. } else { 1. } * a[i + 4 * (1 - t) + k]; } } } o }
/// Signs with which waves and modes go into each other under reflection of axis 2 and angle q with the opposite sign: [wave][mode].
fn signs() -> [[f64; 6]; 4] { let turn = |m: &[f64; 16]| -> [f64; 16] { std::array::from_fn(|i| if (i / 4 == 2) != (i % 4 == 2) { -m[i] } else { m[i] }) }; let same = |a: &[f64; 16], b: &[f64; 16]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>().signum(); let out = outer(); let (a, b) = (fluct::geom::modes([0.6, 0.8]), fluct::geom::modes([-0.6, 0.8])); std::array::from_fn(|i| std::array::from_fn(|j| same(&turn(&out[i]), &out[i]) * same(&turn(&a[j]), &b[j]))) }
/// Polynomial in the angle between the nodes th. At an angle with the opposite sign the vertex is the same up to reflection, so its even part is a polynomial in cos, the odd one is sin times a polynomial in cos; a polynomial in the angle itself with six nodes already renders the third harmonic poorly. split - the numbers of a node as even and odd parts, at - their weights at angle t.
struct Turn { sign: [[f64; 6]; 4], c: Vec<f64>, s: Vec<f64> }
impl Turn {
    fn new(th: &[f64]) -> Turn { Turn { sign: signs(), c: th.iter().map(|t| t.cos()).collect(), s: th.iter().map(|t| t.sin()).collect() } }
    fn split(&self, a: &Flat) -> [Flat; 2] { [1., -1.].map(|e| a.iter().enumerate().map(|(n, a)| { let m = mirror(a); let e = e * self.sign[n / 6][n % 6]; std::array::from_fn(|i| 0.5 * (a[i] + e * m[i])) }).collect()) }
    fn at(&self, t: f64) -> [Vec<f64>; 2] { let w = weights(&self.c, t.cos()); let o = w.iter().zip(&self.s).map(|(w, s)| w * t.sin() / s).collect(); [w, o] }
}
/// First-order corrections t, the direct calculation is compared with them: Z and the Yukawa - by all vertices of the action, the remainder - by the rule.
pub struct Near { f: exact::Act, s: spin::Act, rest: Table, /** Yukawa constant with two h */ pub start: f64 }
type Flat = Vec<[f64; Amp::N]>;
/// Trace h(p) h'(q) for wave i and mode j.
fn trace(out: &[[f64; 16]; 4], m: &[[f64; 16]; 6], i: usize, j: usize) -> f64 { out[i].iter().zip(&m[j]).map(|(a, b)| a * b).sum() }
fn flat(f: impl Fn(usize, usize) -> Amp) -> Flat { (0..24).map(|i| f(i / 6, i % 6).flat()).collect() }
fn mass(a: &mut Amp, x: f64) { for k in 0..2 { a.yuk[k][0] += x; } }
impl Near {
    pub fn new(t: &Table) -> Near { let (f, s) = act(t); let u = shapes_of(&f, &s); let rest = Table::new(TOP * TOP, &|z| { let (a, b) = (t.at(z), u.at(z)); std::array::from_fn(|i| a[i] - b[i]) }); Near { f, s, rest, start: t.at(0.)[PAIR] } }
    /// Added term by the rule at all mode pairs.
    fn law(&self, rule: &Rule, p: f64, q: &V4) -> Flat {
        let (f0, s0) = (exact::Act::default(), spin::Act::default()); let (out, m) = (outer(), modes(q)); let some = !(self.f.z.is_empty() && self.s.z.is_empty() && self.s.y.is_empty()); let e = [false, true].map(|a| [false, true].map(|b| guess(&self.rest, rule, p, q, a, b)));
        flat(|i, j| { let legs = [(&out[i], [0., 0., 0., p]), (&m[j], *q)]; let b = tree(&f0, &s0, &legs); let e = &e[(i == 3) as usize][(j == 5) as usize]; let mut o = b.scaled([0., e[1], e[2]]); if some { o.put(1., &tree(&self.f, &self.s, &legs)); o.put(-1., &b); } mass(&mut o, e[0] * trace(&out, &m, i, j)); o })
    }
}
/// Contributions of the q points of the outer loop: |q|^2 of the point and [series][point][kind].
pub struct Gap { pub z: Vec<f64>, /** loop points at the nodes [radius x angle], the first half of the angles */ pub points: Vec<usize>, pub row: Vec<Vec<[Row; WAYS]>> }
impl Gap {
    /// All numbers in a row: points, z, then contributions.
    pub fn flat(&self) -> Vec<f64> { std::iter::once(self.z.len() as f64).chain(self.z.iter().copied()).chain(self.row.iter().flatten().flatten().flatten().copied()).collect() }
    /// Back from the start of v, lots series; what has been read is cut off from v.
    pub fn from(v: &mut &[f64], lots: usize) -> Gap { let mut take = |n: usize| { let (a, b) = v.split_at(n); *v = b; a }; let n = take(1)[0] as usize; let z = take(n).to_vec(); Gap { points: vec![], z, row: (0..lots).map(|_| (0..n).map(|_| { let x = take(WAYS * 11); std::array::from_fn(|k| std::array::from_fn(|i| x[11 * k + i])) }).collect()).collect() } }
    /// Sum of kinds with weights m over all q; w is an extra weight of |q|^2.
    pub fn sum(&self, lot: usize, m: [f64; WAYS], w: impl Fn(f64) -> f64) -> Row { let mut o = [0.; 11]; for (z, r) in self.z.iter().zip(&self.row[lot]) { let w = w(*z); for (m, r) in m.iter().zip(r) { for (o, r) in o.iter_mut().zip(r) { *o += w * m * r; } } } o }
}
/// Point q of the outer loop: node weights in radius and angle [even, odd part] and the response to the vertex. The response does not depend on the vertex loop, computed once.
struct Link { a: Vec<f64>, b: [Vec<f64>; 2], pull: Pull, /** response of the place with h(-p) on the graviton line at unit shifts of the h^3 vertex on it */ lift: Vec<Gain> }
/// Response of the sources to the numbers of the vertex: at point q or at a node, then it is the sum over all q.
struct Pull { two: [Gain; 2], one: Vec<[[f64; Amp::N]; 5]> }
impl Link { /// us - nodes in r / (1 + r).
    fn new(q: &V4, us: &[f64], turn: &Turn, pull: Pull, lift: Vec<Gain>) -> Link { let r = q[2].hypot(q[3]); Link { a: weights(us, r / (1. + r)), b: turn.at(q[2].atan2(q[3])), pull, lift } }
    fn node(l: &[Link], i: usize, na: usize) -> [Pull; 2] { std::array::from_fn(|e| { let mut o = Pull { two: [(); 2].map(|_| vec![[[0.; Amp::N]; 3]; 24]), one: vec![[[0.; Amp::N]; 5]; 6] }; for l in l { let w = l.a[i / na] * l.b[e][i % na]; for (o, x) in o.two.iter_mut().flatten().flatten().flatten().zip(l.pull.two.iter().flatten().flatten().flatten()) { *o += w * x; } for (o, x) in o.one.iter_mut().flatten().flatten().zip(l.pull.one.iter().flatten().flatten()) { *o += w * x; } } o }) } }
/// Add the response of the two-h vertex to the numbers a.
fn take(g: &Gain, a: &Flat, c: f64, o: &mut Row) { for (i, (g, a)) in g.iter().zip(a).enumerate() { for j in 0..3 { o[3 * (i / 6 == 3) as usize + j] += c * g[j].iter().zip(a).map(|(g, a)| g * a).sum::<f64>(); } } }
impl Pull { /// on - what to add up: for two h - with h(-p) on the field line, with it on the graviton line; one h.
    fn add(&self, a: &Flat, on: [bool; 3], o: &mut Row) { let sum = |g: &[f64; Amp::N], a: &[f64; Amp::N]| g.iter().zip(a).map(|(g, a)| g * a).sum::<f64>(); for (g, _) in self.two.iter().zip(on).filter(|x| x.1) { take(g, a, 1., o); } if on[2] { for (g, a) in self.one.iter().zip(&a[18..]) { for j in 0..5 { o[6 + j] += sum(&g[j], a); } } } }
}
/// What each part of Heaps touches: the first - all three responses; 'both on the graviton' and its shares - all except h(-p) on the graviton line.
const ALL: [bool; 3] = [true; 3]; const FIELD: [bool; 3] = [true, false, true];
/// Numbers of a node from the Heaps parts: the Yukawa constant start is returned, the pairs are multiplied by their weights, the numbers are split into even and odd parts.
fn node(x: &Heaps, q: &V4, turn: &Turn, start: f64) -> [[Flat; 2]; PARTS] { let (out, m) = (outer(), modes(q)); std::array::from_fn(|k| turn.split(&flat(|i, j| { let mut a = x[k][i][j]; if k == 0 { mass(&mut a, start * trace(&out, &m, i, j)); } let c = PAIRS.iter().find(|x| (x.0, x.1) == (i, j)).map_or(0., |x| x.2); a.scaled([c; 3]) }))) }
/// Contribution of point q by kinds: numbers of the nodes at [node][part][even, odd] as a polynomial to the point q, then the response; law - added term by the rule.
fn kinds<'a>(at: impl Iterator<Item = &'a [[Flat; 2]; PARTS]>, l: &Link, law: &Flat) -> [Row; WAYS] {
    let (na, mut amp) = (l.b[0].len(), [(); PARTS].map(|_| vec![[0.; Amp::N]; 24])); for (n, at) in at.enumerate() { for (o, at) in amp.iter_mut().zip(at) { for (b, at) in l.b.iter().zip(at) { let w = l.a[n / na] * b[n % na]; for (o, x) in o.iter_mut().flatten().zip(at.iter().flatten()) { *o += w * x; } } } }
    let mut o = [[0.; 11]; WAYS]; let mut put = |kind: usize, a: &Flat, on: [bool; 3]| l.pull.add(a, on, &mut o[kind]); put(0, &amp[0], ALL); put(1, &amp[1], FIELD); put(2, law, ALL); put(3, &amp[1], [false, true, false]); for k in 2..AT4 + UNITS { put(2 + k, &amp[k], FIELD); } for k in 0..UNITS { let to = 2 + AT3[0] + k; put(to, &amp[AT3[0] + k], ALL); put(to, &amp[AT3[1] + k], FIELD); } for (k, g) in l.lift.iter().enumerate() { let o = &mut o[2 + AT3[0] + k]; take(g, &amp[0], 1., o); take(g, law, -1., o); }
    for (n, (i, j)) in TWINS.into_iter().enumerate() { let to = SHIFT33 + n; l.pull.add(&amp[AT33 + n], FIELD, &mut o[to]); if l.lift.is_empty() { continue; } for (i, j) in [(i, j), (j, i)].into_iter().take(1 + (i != j) as usize) { take(&l.lift[i], &amp[AT3[0] + j], 1., &mut o[to]); } } o
}
/// State and, when the response is needed, the same with unit shifts of the h^3 vertex.
fn lifted(g: &Grav) -> Vec<Point> { let mut o = vec![g.p.clone()]; if g.probed() { for k in 0..UNITS { let mut p = g.p.clone(); p.lift[0][k] += 1.; o.push(p); } } o }
/// Response of the outer loop at point q and its change at each shift: the h^3 vertex stands only where h(-p) is on the graviton line.
fn gains(vs: &Verts, states: &[Point], p: f64, q: &V4, w: f64) -> ([Gain; 2], Vec<Gain>) { let mut all = gain_all(vs, states, (&exact::Act::default(), &spin::Act::default()), p, q, w).into_iter(); let base = all.next().unwrap(); let lift = all.map(|[_, mut g]| { for (g, b) in g.iter_mut().flatten().flatten().zip(base[1].iter().flatten().flatten()) { *g -= b; } g }).collect(); (base, lift) }
/// Sources at |p| = p. The direct calculation - between the q nodes by a polynomial, the rule - at the q points themselves: it has a kink at p = -q.
pub fn sources(g_: &Grav, near: &Near, rule: &Rule, p: f64, c: Dots, nt: usize) -> Gap {
    assert!(c.na % 2 == 0, "with an odd number of angles the middle one has no mirror, and its noise grows as 1 / p"); assert!(c.n.is_power_of_two() && c.n >= PILOT, "loop points are a power of two, at least {PILOT}"); assert!(c.lots * c.nr * c.na < FAR, "series numbers run into the trial calculation"); let (f0, s0) = (exact::Act::default(), spin::Act::default()); let top = p + c.top; let us = cheb(c.nr, 0., top / (top + 1.)); let th = cheb(c.na, 0., std::f64::consts::PI);
    // each node has its own loop points, the node errors are independent; only for angles t and pi - t the points are reflections of each other
    let turn = Turn::new(&th); let count = |i: usize, n: usize, lots: std::ops::Range<usize>, loud: bool| -> Vec<[[Flat; 2]; PARTS]> { let (q, flip) = c.place(top, i); 
        pairs(g_, (&f0, &s0), p, &q, (n, lots), flip, [true; 3], loud, 1).iter().map(|x| node(x, &q, &turn, near.start)).collect() };
    let vs = Verts::new(); let states = lifted(g_); let pts: Vec<(V4, f64)> = plane(p, top, 2, 3).into_iter().filter(|(q, _)| q[2].hypot(q[3]) <= top).collect(); let links: Vec<Link> = loops::quick::spread(pts.len(), nt, |i| { let (q, w) = &pts[i]; let (two, lift) = gains(&vs, &states, p, q, *w); Link::new(q, &us, &turn, Pull { two, one: gain_one(g_.p, (&f0, &s0), p, q, *w) }, lift) });
    // trial calculation with noisy pairs only: the noise of each node (shared by a pair of reflected ones) in all sources, then points according to it
    let noise: Vec<f64> = loops::quick::spread(c.nr * c.na, nt, |i| { let n = c.same(i); let mut r = vec![[0.; 11]; TRIES]; if n != i { return 0.; } for i in [n, n + c.na - 1 - 2 * (n % c.na)] { let k = Link::node(&links, i, c.na); for (r, x) in r.iter_mut().zip(count(i, PILOT, trial(n), true)) { for (e, k) in k.iter().enumerate() { k.add(&x[0][e], ALL, r); k.add(&x[1][e], FIELD, r); } } } (0..11).map(|j| { let m = r.iter().map(|r| r[j]).sum::<f64>() / TRIES as f64; r.iter().map(|r| (r[j] - m).powi(2)).sum::<f64>() }).sum::<f64>().sqrt() });
    let points = split(&c.first().iter().map(|i| noise[*i]).collect::<Vec<_>>(), c.n); let at = c.deal(&points, nt, &|i, n, lot| count(i, n, lot..lot + 1, false).remove(0));
    let by = loops::quick::spread(pts.len(), nt, |i| -> Vec<[Row; WAYS]> { let law = near.law(rule, p, &pts[i].0); (0..c.lots).map(|lot| kinds(at.iter().map(|at| &at[lot]), &links[i], &law)).collect() });
    Gap { points, z: pts.iter().map(|(q, _)| q[2] * q[2] + q[3] * q[3]).collect(), row: (0..c.lots).map(|lot| by.iter().map(|x| x[lot]).collect()).collect() }
}
/// Added term to the sources at any z from the p nodes (the first almost zero): between them linear in z / (1 + z), beyond the last - as at it or zero.
pub struct Swap { u: Vec<f64>, at: Vec<Row>, /** as p -> 0 over the q points */ low: Vec<(f64, Row)>, power: i32, hold: bool }
impl Swap {
    /// m - weights of the kinds, one - whether to change the one-h vertex too.
    pub fn new(ps: &[f64], all: &[Gap], rule: &Rule, lot: usize, m: [f64; WAYS], one: bool, hold: bool) -> Swap {
        assert!(ps.len() > 1 && ps.len() == all.len()); let cut = |mut r: Row| { if !one { r[6..].fill(0.); } r }; let power = match rule.two { Some(At::Limits(n)) => n, _ => panic!("the limit residue is written for the Limits rule") };
        let low = all[0].z.iter().zip(&all[0].row[lot]).map(|(z, r)| (*z, cut(std::array::from_fn(|i| (0..WAYS).map(|k| m[k] * r[k][i]).sum())))).collect(); Swap { u: ps.iter().map(|p| p * p / (1. + p * p)).collect(), at: all.iter().map(|g| cut(g.sum(lot, m, |_| 1.))).collect(), low, power, hold }
    }
    /// The kernel itself adds to the rule the shortfall of the exact limit p -> 0 with share share(|q|^2, z). With the direct calculation the shortfall is smaller by the same added term as p -> 0, so it is subtracted with the same share. For one h this is at the same time the difference from p = 0; its Yukawa has no shortfall in the kernel, the source is simply the difference, share 1.
    pub fn get(&self, z: f64) -> Row {
        let n = self.u.len(); let u = z / (1. + z); let j = self.u.iter().rposition(|x| *x <= u).unwrap_or(0).min(n - 2); let t = ((u - self.u[j]) / (self.u[j + 1] - self.u[j])).clamp(0., 1.); let past = u > self.u[n - 1] && !self.hold; let mut o: Row = std::array::from_fn(|i| if past { 0. } else { self.at[j][i] + t * (self.at[j + 1][i] - self.at[j][i]) });
        for (q, r) in &self.low { let w = share(*q, z, self.power); for (i, (o, r)) in o.iter_mut().zip(r).enumerate() { *o -= if i == MASS_ONE { *r } else { w * r }; } } o
    }
}
#[cfg(test)]
mod tests { use super::*; use psicurv::direct::ray::gain;
    /// Assembly of the sources: at the nodes - the vertex of the action itself with poles instead of the loop, each Heaps part having its own; against the direct sum over all 24 pairs without nodes, pair weights and parts. Catches the PAIRS weights, doubling and the response of the wrong line.
    #[test]
    fn assembly() {
        let st = crate::tests::state(); let vs = Verts::new(); let (f0, s0) = (exact::Act::default(), spin::Act::default()); let p = 0.8; let th = cheb(8, 0., std::f64::consts::PI); let us = cheb(8, 0., 0.7); let turn = Turn::new(&th); let out = outer(); let start = 0.3;
        let vert = |k: usize, q: &V4, i: usize, j: usize| -> Amp { let c = 1. + k as f64; let (f, s) = (exact::Act { z: vec![(0.3 * c, 2.)] }, spin::Act { z: vec![(0.2, 2. + c)], y: vec![(-0.4 * c, 2.5)] }); tree(&f, &s, &[(&out[i], [0., 0., 0., p]), (&modes(q)[j], *q)]) };
        let at: Vec<[[Flat; 2]; PARTS]> = us.iter().flat_map(|u| th.iter().map(move |t| (*u, *t))).map(|(u, t)| { let r = u / (1. - u); let q = [0., 0., r * t.sin(), r * t.cos()]; node(&Box::new(std::array::from_fn(|k| std::array::from_fn(|i| std::array::from_fn(|j| vert(k, &q, i, j))))), &q, &turn, start) }).collect();
        for q in [[0., 0., 0.7, 0.5], [0., 0., 1.3, -0.4]] { let states = lifted(&Grav::new(&st, [0.; 2], 0.).probe()); assert!(states.len() == 1 + UNITS && (0..UNITS).all(|k| states[1 + k].lift == [std::array::from_fn(|i| (i == k) as u8 as f64), [0.; 3]])); let (two, lift) = gains(&vs, &states, p, &q, 1.); let (one, by) = (gain_one(&st, (&f0, &s0), p, &q, 1.), gain_all(&vs, &states, (&f0, &s0), p, &q, 1.)); let whole = |k: usize| flat(|i, j| { let mut a = vert(k, &q, i, j); if k == 0 { mass(&mut a, start * trace(&out, &modes(&q), i, j)); } a }); let sum = |g: &[f64; Amp::N], a: &[f64; Amp::N]| g.iter().zip(a).map(|(g, a)| g * a).sum::<f64>();
            let need = |a: &Flat, lines: std::ops::Range<usize>, single: bool| -> Row { let mut o = [0.; 11]; for i in 0..4 { for j in 0..6 { for l in lines.clone() { for n in 0..3 { o[if i == 3 { 3 + n } else { n }] += sum(&two[l][6 * i + j][n], &a[6 * i + j]); } } if single && i == 3 { for n in 0..5 { o[6 + n] += sum(&one[j][n], &a[18 + j]); } } } } o };
            let law = whole(2); let link = Link::new(&q, &us, &turn, Pull { two: two.clone(), one: one.clone() }, lift); let got = kinds(at.iter(), &link, &law); let need: Vec<Row> = [need(&whole(0), 0..2, true), need(&whole(1), 0..1, true), need(&law, 0..2, true), need(&whole(1), 1..2, false)].into_iter().chain((2..AT3[0]).map(|k| need(&whole(k), 0..1, true))).chain((0..UNITS).map(|k| { let (a, b) = (need(&whole(AT3[0] + k), 0..2, true), need(&whole(AT3[1] + k), 0..1, true)); let mut o: Row = std::array::from_fn(|i| a[i] + b[i]); let (x, y) = (whole(0), whole(2)); for i in 0..24 { for n in 0..3 { for t in 0..Amp::N { o[3 * (i / 6 == 3) as usize + n] += (by[1 + k][1][i][n][t] - by[0][1][i][n][t]) * (x[i][t] - y[i][t]); } } } o })).chain(TWINS.into_iter().enumerate().map(|(n, (i, j))| { let mut o = need(&whole(AT33 + n), 0..1, true); for (i, j) in if i == j { vec![(i, i)] } else { vec![(i, j), (j, i)] } { let x = whole(AT3[0] + j); for m in 0..24 { for c in 0..3 { for t in 0..Amp::N { o[3 * (m / 6 == 3) as usize + c] += (by[1 + i][1][m][c][t] - by[0][1][m][c][t]) * x[m][t]; } } } } o })).collect();
            for (k, (g, n)) in got.iter().zip(&need).enumerate() { let top = n.iter().fold(0f64, |t, x| t.max(x.abs())); let bad = g.iter().zip(n).fold(0f64, |t, (g, n)| t.max((g - n).abs())); println!("{k}: {bad:.1e} of {top:.1e}"); assert!(top > 1e-3 && bad < 3e-3 * top, "{k}: {g:?} {n:?}"); } }
    }
    /// Distribution: each node has its own points and series, mirror angles have shared ones, the result is in its place; the mirror node has reversed q_3 and reflected points, series numbers do not repeat.
    #[test]
    fn dealt() {
        let c = Dots { nr: 3, na: 4, n: 64, lots: 2, top: 4. }; let points = [64, 1024, 256, 128, 512, 2048]; let at = c.deal(&points, 3, &|i, n, lot| (i, n, lot)); let mut seen = std::collections::BTreeMap::new();
        for (i, x) in at.iter().enumerate() { assert_eq!(x.len(), 2); let twin = i / 4 * 4 + 3 - i % 4; let ((a, f), (b, h)) = (c.place(5., i), c.place(5., twin)); assert!((a[2] - b[2]).abs() < 1e-12 && (a[3] + b[3]).abs() < 1e-12 && f != h && f == (a[3] < 0.)); for (l, (j, n, lot)) in x.iter().enumerate() { assert_eq!((*j, *n), (i, points[i / 4 * 2 + (i % 4).min(3 - i % 4)])); assert_eq!(*lot, at[twin][l].2); *seen.entry(*lot).or_insert(0) += 1; assert!(*lot < FAR); } }
        assert!(seen.len() == 12 && seen.values().all(|n| *n == 2), "{seen:?}"); let tries: Vec<usize> = (0..12).flat_map(trial).collect(); assert!(tries.len() == 12 * TRIES && tries.windows(2).all(|x| x[0] < x[1]) && tries[0] >= FAR);
    }
    /// Sources in full on a tiny grid: the direct calculation - all mode pairs from pairs with the same points, the rule - Near::law once. At shifts h^3 and h^4 the polynomial from kinds (shifted) - against the same calculation with shifted vertices and state.
    #[test]
    fn together() {
        let st = crate::tests::state(); let g = Grav::new(&st, [0.1, -0.05], 0.02); let t = Table::new(400., &|z| std::array::from_fn(|i| 1e-3 * (1. + i as f64) / (1. + z))); let near = Near { f: exact::Act::default(), s: spin::Act::default(), rest: t, start: 0.3 }; let c = Dots { nr: 1, na: 2, n: 64, lots: 1, top: 0.5 }; let p = 0.8; let got = sources(&g, &near, &FULL, p, c, 3); assert_eq!(got.points, [64]);
        // the same with the response and the same with shifted vertices
        let s = [-0.169, -0.0181, 0.332, 0.053, -0.011, 0.445]; let mut lift = st.clone(); lift.lift[0] = [s[0], s[1], s[2]]; let g = g.probe(); let by = |d: &[f64]| { let mut f = g.funcs().clone(); f.w += d[0]; f.scalar.end += d[1] + d[2] / 6.; f.tensor.end += d[2]; f }; let acts = [by(&s[..3]), by(&s[3..])]; let h = Grav::new(&lift, [0.1, -0.05], 0.02).vertices(acts);
        let (f0, s0) = (exact::Act::default(), spin::Act::default()); let turn = Turn::new(&cheb(2, 0., std::f64::consts::PI)); let run = |g: &Grav| -> Vec<_> { (0..2).map(|i| { let (q, flip) = c.place(p + c.top, i); node(&pairs(g, (&f0, &s0), p, &q, (64, 0..1), flip, [true; 3], false, 3)[0], &q, &turn, 0.3) }).collect() }; let (at, moved) = (run(&g), run(&h));
        let vs = Verts::new(); let pts: Vec<(V4, f64)> = plane(p, p + c.top, 2, 3).into_iter().filter(|(q, _)| q[2].hypot(q[3]) <= p + c.top).collect(); assert_eq!(pts.len(), got.z.len());
        for n in [0, pts.len() / 2, pts.len() - 1] { let (q, w) = &pts[n]; let law = near.law(&FULL, p, q); let link = |ps: &[Point]| { let (two, lift) = gains(&vs, ps, p, q, *w); Link::new(q, &[0.5], &turn, Pull { two, one: gain_one(&ps[0], (&f0, &s0), p, q, *w) }, lift) }; let need = kinds(at.iter(), &link(&lifted(&g)), &law); for k in 0..4 { let top = need[k].iter().fold(0f64, |t, x| t.max(x.abs())); assert!(top > 0., "{n} {k}"); for i in 0..11 { assert!((got.row[0][n][k][i] - need[k][i]).abs() < 1e-9 * top, "{n} {k} {i}: {:e} {:e}", got.row[0][n][k][i], need[k][i]); } }
            let sum = |x: &[Row; WAYS], m: &[f64; WAYS]| -> Row { std::array::from_fn(|i| (0..WAYS).map(|k| m[k] * x[k][i]).sum()) }; let mut m = shifted(&s); for (m, x) in m.iter_mut().zip(SWAP) { *m += x; } let (a, zero, b) = (sum(&need, &m), sum(&need, &SWAP), sum(&kinds(moved.iter(), &link(std::slice::from_ref(&lift)), &law), &SWAP)); let top = b.iter().zip(&zero).fold(0f64, |t, (x, y)| t.max((x - y).abs())); assert!(top > 0.); for i in 0..11 { assert!((a[i] - b[i]).abs() < 1e-7 * top, "{n} {i}: {:e} {:e}, shift up to {top:e}", a[i], b[i]); } }
    }
    /// Points by noise: more where it is larger, on average about n.
    #[test]
    fn shares() { let s = split(&[0., 1e-4, 1e-2, 1e-2, 0.1, 1.], 256); println!("{s:?}"); assert!(s.windows(2).all(|x| x[0] <= x[1]) && s[0] == PILOT && s.iter().all(|x| x.is_power_of_two())); let all: usize = s.iter().sum(); assert!(all > 256 * 3 && all < 256 * 12); assert_eq!(split(&[0.; 3], 256), [256; 3]); assert!(!s.contains(&128)); assert_eq!(split(&[0.; 3], 128), [128; 3]); }
    /// Writing and reading of contributions.
    #[test]
    fn kept() { let g = |n: usize| Gap { points: vec![], z: (0..n).map(|i| i as f64).collect(), row: (0..2).map(|l| (0..n).map(|i| std::array::from_fn(|k| std::array::from_fn(|j| (l * 1000 + i * 100 + k * 11 + j) as f64))).collect()).collect() }; let v: Vec<f64> = [g(3), g(5)].iter().flat_map(|g| g.flat()).collect(); let mut v = &v[..]; for n in [3, 5] { let x = Gap::from(&mut v, 2); assert!(x.z == g(n).z && x.row == g(n).row); } assert!(v.is_empty()); }
    /// Vertex of the action itself with poles between six angles: even and odd parts as polynomials in cos against the direct calculation. A polynomial in the angle is many times worse.
    #[test]
    fn angle() {
        let (f, s) = (exact::Act { z: vec![(0.3, 0.7)] }, spin::Act { z: vec![(0.2, 0.9)], y: vec![(-0.4, 0.5)] }); let th = cheb(6, 0., std::f64::consts::PI); let turn = Turn::new(&th); let out = outer(); let at = |t: f64| -> Flat { let q = [0., 0., 0.9 * t.sin(), 0.9 * t.cos()]; let m = modes(&q); flat(|i, j| tree(&f, &s, &[(&out[i], [0., 0., 0., 0.4]), (&m[j], q)])) }; let nodes: Vec<Flat> = th.iter().map(|t| at(*t)).collect(); let (mut bad, mut old, mut top) = (0f64, 0f64, 0f64);
        for t in [0.05, 0.6, 1.5, 2.2, 3.1] { let need = at(t); let (w, v) = (turn.at(t), weights(&th, t)); let (mut x, mut y) = (vec![[0.; Amp::N]; 24], vec![[0.; Amp::N]; 24]); for (n, a) in nodes.iter().enumerate() { for (b, a) in w.iter().zip(turn.split(a)) { for (o, a) in x.iter_mut().flatten().zip(a.iter().flatten()) { *o += b[n] * a; } } for (o, a) in y.iter_mut().flatten().zip(a.iter().flatten()) { *o += v[n] * a; } } for ((x, y), n) in x.iter().flatten().zip(y.iter().flatten()).zip(need.iter().flatten()) { bad = bad.max((x - n).abs()); old = old.max((y - n).abs()); top = top.max(n.abs()); } }
        println!("error {bad:.1e}, polynomial in the angle {old:.1e}, size {top:.1e}"); assert!(bad < 3e-3 * top && bad < 0.1 * old);
    }
    /// The rule through the response is the same as the kernel with this rule at input and output. Yukawa is zero at z = 0 (the kernel computes its constant separately, Start) and at z = p^2: there the kernel puts it also into the vertex with h(p) and h(-p) together, which the direct calculation does not replace.
    #[test]
    fn rule() {
        let p = crate::tests::state(); let (nr, na) = (3, 4); let k = &Kernel::new(std::slice::from_ref(&p), 4, (nr, na), (1, 1), 3)[0]; let e = 1e-3; let t = Table::new(400., &|z| { let mut o = [0.; WORN]; for i in 0..4 { o[TWO + i] = e * (1. + i as f64) / (1. + z); } for i in 0..2 { o[PAIR + i] = 30. * e * (2. - i as f64) * z * (z - k.z[1]) * (z - k.z[2]) / (2. + z).powi(3); } o });
        let r = Rule { one: false, line: false, pair: true, two: Some(At::Inner), ..ROUGH }; let (a, b) = (k.sources(Some((&t, &r)), 3), k.sources(None, 3)); let near = Near { f: exact::Act::default(), s: spin::Act::default(), rest: t, start: 0. }; let vs = Verts::new(); let (f, s) = (exact::Act::default(), spin::Act::default());
        for i in [1, 2] { let l = k.z[i].sqrt(); let pts = plane(l, psicurv::direct::UP + l, nr, na); let mut got = [[0.; 3]; 2];
            for x in loops::quick::spread(pts.len(), 3, |j| { let (q, w) = &pts[j]; let a = near.law(&r, l, q); let mut o = [[0.; 3]; 2]; for g in &gain(&vs, &p, (&f, &s), l, q, *w) { for (n, (g, a)) in g.iter().zip(&a).enumerate() { for j in 0..3 { o[(n / 6 == 3) as usize][j] += g[j].iter().zip(a).map(|(g, a)| g * a).sum::<f64>(); } } } o }) { for w in 0..2 { for j in 0..3 { got[w][j] += x[w][j]; } } }
            for w in 0..2 { for j in 0..3 { let need = a.two[0][i][w][j] - b.two[0][i][w][j]; println!("z {:.2} {w} {j}: {:+.3e} {need:+.3e}", k.z[i], got[w][j]); assert!((got[w][j] - need).abs() < 0.05 * (0.05 * e + need.abs()), "{i} {w} {j}"); } } }
    }
    /// Subtraction of the limit: as z -> 0 the added term vanishes, at large z the node sum remains.
    #[test]
    fn limit() { let g = |x: f64| Gap { points: vec![], z: vec![0.5, 2.], row: vec![vec![std::array::from_fn(|k| [[x, 0., 0., 9.][k.min(3)]; 11]); 2]] }; let all = [g(1.), g(3.)]; let s = Swap::new(&[0.01, 2.], &all, &FULL, 0, SWAP, true, true); assert!(s.get(1e-4).iter().all(|x| x.abs() < 1e-3)); let x = s.get(4.)[0]; let low = 0.25 / 16.25 + 4. / 20.; assert!((x - (6. - low)).abs() < 1e-12, "{x}"); assert!((s.get(4.)[MASS_ONE] - 4.).abs() < 1e-12); assert!(Swap::new(&[0.01, 2.], &all, &FULL, 0, SWAP, false, true).get(4.)[6..].iter().all(|x| *x == 0.)); let far = Swap::new(&[0.01, 2.], &all, &FULL, 0, SWAP, true, false).get(100.)[0]; assert!(far.abs() < 1e-3, "{far}"); }
}
