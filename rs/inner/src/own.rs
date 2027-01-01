//! Own functions w, C(z), D(z) at the vertices with three and with four h. A vertex with n legs is S_n[kappa] plus S_n[shift]; the shift is a sum of unit functions: w, constant C and D and several kappa poles. For the vertices with five and six h the shift is the same as for the fourth.
//! A common momentum multiplier t acts on S_n exactly, so the vertex equation (4 - n eta / 2 - d/dln t) V_n = W_n + S_n[matter L] on the given legs is linear in the shift V_n. The loop W_n is a polynomial in all shifts: a + 2b <= n, a and b - powers of the shifts of the third and fourth. It is built once from nodes, after that loops are not needed.
use crate::{loops::{neg, Spot}, rest::{waves, Net, Set}, state::State, tower::*};
use gamma2::{geo::{M4, V4}, kernel::par, num::gl};
fn dot(a: &M4, b: &M4) -> f64 { let mut s = 0.; for i in 0..16 { s += a[i] * b[i]; } s }
fn dot4(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
/// Poles for kappa: number, smallest, ratio. With eight, the loops differ from the calculation with ten by 0.3 - 1 %, with seven - by 1 - 2 % (test fits).
pub const POLES: (usize, f64, f64) = (8, 0.06, 2.5);
/// Unit functions in the order w, C, D, then C and D for each chosen pole: m / (z + m). The poles are the same as for kappa: the pass over vertices is common.
pub fn units(m: &[f64], pick: &[usize]) -> Vec<Funcs> {
    let fit = |c: f64, at: Option<usize>| Fit { end: if at.is_none() { c } else { 0. }, r: (0..m.len()).map(|i| if at == Some(i) { c * m[i] } else { 0. }).collect() }; let one = |w: f64, c: f64, d: f64, at| Funcs { w, m: m.to_vec(), scalar: fit(c + d / 6., at), tensor: fit(d, at) };
    let mut o = vec![one(1., 0., 0., None)]; for at in std::iter::once(None).chain(pick.iter().map(|i| Some(*i))) { o.push(one(0., 1., 0., at)); o.push(one(0., 0., 1., at)); } o
}
/// Size of the unit shift: the nodes stand on it, distances are measured by it.
fn size(i: usize) -> f64 { if i == 0 { 0.05 } else if i % 2 == 1 { 0.1 } else { 0.5 } }
const NODE: [f64; 5] = [0., 1., -1., 2., -2.];
/// Monomials: (variable index, power); u - number of variables of the third vertex, the same number for the fourth. The set is closed downwards, so the nodes NODE[power] determine the polynomial uniquely.
pub fn powers(u: usize, n: usize) -> Vec<Vec<(usize, usize)>> {
    fn go(i: usize, u: usize, left: usize, e: &mut Vec<(usize, usize)>, o: &mut Vec<Vec<(usize, usize)>>) { if i == 2 * u || left == 0 { o.push(e.clone()); return; } let c = 1 + i / u; go(i + 1, u, left, e, o); for k in 1..=left / c { e.push((i, k)); go(i + 1, u, left - c * k, e, o); e.pop(); } }
    let mut o = vec![]; go(0, u, n, &mut vec![], &mut o); o
}
/// Nodes: shifts of the third and fourth vertex, [vertex][function x node].
pub struct Nodes { n: usize, c: [Vec<f64>; 2] }
impl Nodes {
    pub fn of(u: usize, x: &[Vec<f64>]) -> Nodes { let n = x.len(); Nodes { n, c: [0, 1].map(|v| (0..u).flat_map(|i| x.iter().map(move |x| x[v * u + i])).collect()) } }
    pub fn grid(u: usize, n: usize) -> Nodes { Nodes::of(u, &powers(u, n).iter().map(|e| { let mut x = vec![0.; 2 * u]; for (i, k) in e { x[*i] = NODE[*k] * size(i % u); } x }).collect::<Vec<_>>()) }
}
/// Several polynomials with common monomials: c[quantity][monomial].
pub struct Polys { e: Vec<Vec<(usize, usize)>>, c: Vec<Vec<f64>> }
impl Polys {
    /// From the values at the nodes grid: v[quantity][node].
    pub fn new(u: usize, n: usize, v: &[Vec<f64>]) -> Polys {
        let e = powers(u, n); let rows = (0..e.len()).map(|i| e.iter().map(|m| m.iter().map(|(j, k)| e[i].iter().find(|x| x.0 == *j).map_or(0., |x| NODE[x.1].powi(*k as i32))).product::<f64>()).chain(v.iter().map(|v| v[i])).collect()).collect(); let s = solve(rows).expect("the nodes are unique");
        let c = (0..v.len()).map(|q| s.iter().zip(&e).map(|(s, e)| s[q] / e.iter().map(|(i, k)| size(i % u).powi(*k as i32)).product::<f64>()).collect()).collect(); Polys { e, c }
    }
    /// Powers 0..4 of each variable: the monomials take them from the table, not through powi.
    fn pow(x: &[f64]) -> Vec<[f64; 5]> { x.iter().map(|x| { let y = x * x; [1., *x, y, y * x, y * y] }).collect() }
    fn mono(&self, x: &[f64]) -> Vec<f64> { let x = Polys::pow(x); self.e.iter().map(|e| e.iter().map(|(i, k)| x[*i][*k]).product()).collect() }
    pub fn at(&self, x: &[f64]) -> Vec<f64> { let m = self.mono(x); self.c.iter().map(|c| c.iter().zip(&m).map(|(c, m)| c * m).sum()).collect() }
    /// [quantity][variable].
    pub fn slope(&self, x: &[f64]) -> Vec<Vec<f64>> {
        let n = x.len(); let x = Polys::pow(x); let mut o = vec![vec![0.; n]; self.c.len()]; for (k, e) in self.e.iter().enumerate() { for (a, (i, p)) in e.iter().enumerate() { let mut d = *p as f64 * x[*i][*p - 1]; for (b, (j, q)) in e.iter().enumerate() { if b != a { d *= x[*j][*q]; } } if d != 0. { for (o, c) in o.iter_mut().zip(&self.c) { o[*i] += c[k] * d; } } } } o
    }
    /// A part of the quantities (rows: index, multiplier) with a part of the variables: keep[variable] - new index, the others are zeros.
    fn part(&self, rows: &[(usize, f64)], keep: &[Option<usize>]) -> Polys { let on: Vec<usize> = (0..self.e.len()).filter(|k| self.e[*k].iter().all(|(i, _)| keep[*i].is_some())).collect(); Polys { e: on.iter().map(|k| self.e[*k].iter().map(|(i, p)| (keep[*i].unwrap(), *p)).collect()).collect(), c: rows.iter().map(|(r, g)| on.iter().map(|k| g * self.c[*r][*k]).collect()).collect() } }
    /// Minus the values of the same legs at the smallest t: low[leg set], each set has per rows in a row.
    fn less(&self, low: &Polys, per: usize) -> Polys { assert!(self.e == low.e && self.c.len() == per * low.c.len()); Polys { e: self.e.clone(), c: self.c.iter().enumerate().map(|(r, c)| c.iter().zip(&low.c[r / per]).map(|(a, b)| a - b).collect()).collect() } }
    /// Linear combinations of quantities: by[new][quantity].
    fn mix(&self, by: &[Vec<f64>]) -> Polys { Polys { e: self.e.clone(), c: by.iter().map(|b| (0..self.e.len()).map(|k| b.iter().zip(&self.c).map(|(b, c)| b * c[k]).sum()).collect()).collect() } }
}
/// Rows [A | right-hand sides]; None - degenerate system.
fn solve(mut a: Vec<Vec<f64>>) -> Option<Vec<Vec<f64>>> {
    let n = a.len(); let m = a[0].len();
    for c in 0..n { let p = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs())).unwrap(); a.swap(c, p); let d = a[c][c]; if !(d.abs() > 1e-14) { return None; } for j in c..m { a[c][j] /= d; } let row = std::mem::take(&mut a[c]); for r in a.iter_mut().filter(|r| !r.is_empty()) { let f = r[c]; if f != 0. { for (r, x) in r[c..].iter_mut().zip(&row[c..]) { *r -= f * x; } } } a[c] = row; }
    Some(a.into_iter().map(|r| r[n..].to_vec()).collect())
}
pub struct Bench { work: Work, out: Vec<[M4; 6]>, more: Vec<Vec<[M4; 6]>>, /** [t][u][function][6 x 6] */ m: Vec<f64>, l: Vec<[f64; 36]>, x: Vec<f64>, now: Vec<f64> }
impl Bench { pub fn new() -> Bench { Bench { work: Work::new(), out: vec![], more: vec![], m: vec![], l: vec![], x: vec![], now: vec![] } } }
/// Fields of the same legs: S_n, S_n[L] of matter and unit functions.
pub struct Legs<'a> { base: Back<'a>, l: Option<Back<'a>>, unit: Vec<Back<'a>>, /** legs p, -p, l, -l with pairwise equal modes */ pairs: bool }
impl<'a> Legs<'a> { pub fn new(set: &'a Set, u: &'a [Funcs], legs: &[(M4, V4)]) -> Legs<'a> { let (base, l) = set.fields(legs); let unit = u.iter().map(|u| base.with(u)).collect(); let pairs = legs.len() == 4 && [0, 2].iter().all(|i| legs[*i].0 == legs[i + 1].0 && legs[*i].1 == neg(&legs[i + 1].1)); Legs { base, l, unit, pairs } } }
impl Set<'_> {
    /// Graviton loop at momentum q at each node, per unit d^4q; added to o with weight wt. The same as grav, but between the vertices stand 6 x 6 matrices in modes.
    /// With legs p, -p, l, -l the vertex from set t to t + u is the same as from flip(all - t - u) to flip(all - t), where flip changes p to -p and l to -l: the line momenta coincide. So the vertices are computed only for t of zero and one leg, the others by transposition.
    pub fn fan(&self, b: &Legs, q: &V4, xs: &Nodes, wt: f64, w: &mut Bench, o: &mut [f64]) {
        let ns = b.base.sets(); let full = ns - 1; let n = xs.n; let nu = b.unit.len(); let nf = nu + 1; let z = dot4(q, q); let (k, y) = (self.s.den(z), self.pace(z)); let ps: Vec<V4> = (0..ns).map(|t| if t == full { *q } else { std::array::from_fn(|i| q[i] + b.base.momentum(t)[i]) }).collect(); let mut modes: Vec<[M4; 6]> = ps.iter().map(waves).collect(); let flip = |t: usize| (t & 5) << 1 | (t >> 1 & 5); if b.pairs { for t in 0..ns { let same = flip(full ^ t); if same < t { modes[t] = modes[same]; } } } let mut first = [[0.; 36]; 16];
        let others: Vec<&Back> = b.unit.iter().chain(&b.l).collect(); w.more.resize_with(others.len(), Vec::new); w.m.clear(); w.m.resize(ns * ns * nf * 36, 0.); w.l.clear(); w.l.resize(ns, [0.; 36]); let at = |t: usize, u: usize| (t * ns + u) * nf * 36;
        for t in 0..full {
            if b.pairs && t.count_ones() > 1 { continue; }
            let rest = full ^ t; b.base.apply_all(&mut w.work, &ps[t], &modes[t], rest, &mut w.out, &others, &mut w.more);
            let mut u = rest; while u != 0 { let m = &mut w.m[at(t, u)..][..36 * nf]; for (m, out) in m.chunks_exact_mut(36).zip(std::iter::once(&w.out).chain(&w.more)) { for a in 0..6 { for c in 0..6 { m[6 * a + c] = dot(&out[u][c], &modes[t | u][a]); } } } u = (u - 1) & rest; }
            if b.l.is_some() { let l = &w.more[nu]; for a in 0..6 { for c in 0..6 { w.l[t][6 * a + c] = dot(&l[rest][c], &modes[full][a]); } } if b.pairs && t == 0 { for u in 1..ns { for a in 0..6 { for c in 0..6 { first[u][6 * a + c] = dot(&l[u][c], &modes[u][a]); } } } } }
        }
        if b.pairs { for t in (0..full).filter(|t| t.count_ones() > 1) {
            let rest = full ^ t; let mut u = rest; while u != 0 { let (from, to) = (at(flip(rest ^ u), flip(u)), at(t, u)); for f in 0..nf { for a in 0..6 { for c in 0..6 { w.m[to + 36 * f + 6 * a + c] = w.m[from + 36 * f + 6 * c + a]; } } } u = (u - 1) & rest; }
            if b.l.is_some() { for a in 0..6 { for c in 0..6 { w.l[t][6 * a + c] = first[flip(rest)][6 * c + a]; } } }
        } }
        w.x.clear(); w.x.resize(ns * 36 * n, 0.); for a in 0..6 { w.x[7 * a * n..][..n].fill(1.); } w.now.resize(n, 0.);
        for t in 1..ns {
            let (from, to) = w.x.split_at_mut(t * 36 * n); let to = &mut to[..36 * n]; let mut s = (t - 1) & t;
            loop {
                let m = &w.m[at(s, t ^ s)..][..36 * nf]; let c = &xs.c[if (t ^ s).count_ones() == 1 { 0 } else { 1 }]; let from = &from[s * 36 * n..][..36 * n];
                for e in 0..36 { let (a, i) = (e / 6, e % 6); let now = &mut w.now[..n]; now.fill(m[e]); for (f, c) in c.chunks_exact(n).enumerate() { let m = m[36 * (f + 1) + e]; if m != 0. { for (v, c) in now.iter_mut().zip(c) { *v = m.mul_add(*c, *v); } } }
                    // from the empty set goes the wave itself: there it is the identity matrix
                    if s == 0 { if t == full && a != i { continue; } for (o, v) in to[e * n..][..n].iter_mut().zip(&*now) { *o += v; } continue; }
                    for l in 0..6 { if t == full && a != l { continue; } for ((o, m), x) in to[(6 * a + l) * n..][..n].iter_mut().zip(&*now).zip(&from[(6 * i + l) * n..][..n]) { *o = m.mul_add(*x, *o); } } }
                if s == 0 { break; } s = (s - 1) & t;
            }
            if t < full { let g = self.s.den(dot4(&ps[t], &ps[t])).map(|k| -2. / k); for a in 0..6 { let g = g[(a == 5) as usize]; for v in &mut to[6 * a * n..][..6 * n] { *v *= g; } } }
        }
        for a in 0..6 { let i = (a == 5) as usize; let f = -wt * y[i] / (k[i] * k[i]); for (o, x) in o.iter_mut().zip(&w.x[(full * 36 + 7 * a) * n..][..n]) { *o += f * x; } }
        if b.l.is_some() { for t in 0..full { for a in 0..6 { for c in 0..6 { let f = wt * w.l[t][6 * a + c] / k[(a == 5) as usize]; for (o, x) in o.iter_mut().zip(&w.x[(t * 36 + 6 * c + a) * n..][..n]) { *o += f * x; } } } } }
    }
}
/// Legs: angle between p and l, modes [external, out, internal]; with two legs - only external.
pub type Case = (f64, [usize; 3]);
pub fn cases(n: usize) -> Vec<Case> {
    match n {
        2 => vec![(1.1, [1, 9, 9]), (1.1, [5, 9, 9])],
        3 => [[4, 4, 4], [4, 1, 1], [1, 1, 4], [4, 5, 5], [5, 5, 5], [5, 1, 1], [5, 4, 4], [1, 5, 1], [1, 0, 2]].map(|c| (1.1, c)).into_iter().chain([[4, 5, 5], [5, 5, 5], [4, 1, 1]].map(|c| (2.2, c))).collect(),
        _ => [[1, 1], [1, 5], [4, 4], [4, 5], [5, 1], [5, 5], [5, 4], [5, 0]].map(|c| (1.1, c)).into_iter().chain([[1, 5], [5, 1], [5, 5], [4, 1]].map(|c| (2.2, c))).map(|(t, [e, i])| (t, [e, 9, i])).collect(),
    }
}
/// Legs at |p| = 0.5 t, |l| = t.
pub fn legs(n: usize, c: &Case, t: f64) -> Vec<(M4, V4)> {
    let x = Spot::new(0.5, 1., c.0); let [e, o, i] = c.1; let on = |v: &V4, k: f64| v.map(|x| k * t * x); let p = [(x.ext[e], on(&x.p, 1.)), (x.ext[e], on(&x.p, -1.))];
    match n { 2 => vec![p[0], (p[0].0, neg(&p[0].1))], 3 => vec![p[0], (x.inn[i], on(&x.l, 1.)), (x.out[o], on(&x.k, -1.))], _ => vec![p[0], p[1], (x.inn[i], on(&x.l, 1.)), (x.inn[i], on(&x.l, -1.))] }
}
/// S_n[f] on the legs and (4 - n eta / 2 - d/dln t) of it; the scale derivative - by a difference of sixth order.
fn tree(tape: &Tape, fs: &[&Funcs], n: usize, c: &Case, t: f64, eta: f64) -> Vec<[f64; 2]> {
    let at = |t: f64| -> Vec<f64> { let l = legs(n, c, t); let b = Back::new(tape, fs[0], &l[1..]); let full = (1 << (n - 1)) - 1; std::iter::once(b.slope(full)).chain(fs[1..].iter().map(|f| b.with(f).slope(full))).map(|s| dot(&s, &l[0].0)).collect() };
    let h = 0.01; let o = at(t); let d: Vec<Vec<f64>> = [1f64, -1., 2., -2., 3., -3.].iter().map(|k| at(t * (k * h).exp())).collect(); (0..fs.len()).map(|i| { let d = (45. * (d[0][i] - d[1][i]) - 9. * (d[2][i] - d[3][i]) + d[4][i] - d[5][i]) / (60. * h); [o[i], (4. - 0.5 * n as f64 * eta) * o[i] - d] }).collect()
}
/// Leg scale at which the p^0 order of the loops is taken: W_3 and W_4 have it (the regulator creates it), while w, C and D start with p^2. From the equation at each t the same equation at LOW is subtracted.
const LOW: f64 = 0.05;
/// Segments of |q| and the number of Gauss points on them: the density varies where the scalar denominator is small. The top 6 is for the matter rate. For spin 2 legs the segment 3 - 6 gives 1 - 12 % of the loop, for scalar ones at t about 1 and more - as much as the whole sum: the vertices S[L] are wrong there, and the rows with scalar legs at such t are unreliable.
const SHELL: [(f64, f64, usize); 7] = [(0., 0.6, 4), (0.6, 0.9, 4), (0.9, 1.15, 6), (1.15, 1.5, 6), (1.5, 2.2, 5), (2.2, 3.5, 3), (3.5, 6., 3)];
/// The same for a wide scalar regulator, width up to 2.
const WIDE: [(f64, f64, usize); 8] = [(0., 0.6, 4), (0.6, 0.9, 4), (0.9, 1.2, 6), (1.2, 1.6, 6), (1.6, 2.2, 5), (2.2, 3., 4), (3., 4.2, 3), (4.2, 6., 3)];
/// Grid in q: points per segment of |q| (multiplier), fraction out of the leg plane, angle in the plane, azimuth.
#[derive(Clone, Copy, Debug)]
pub struct Mesh { pub radial: f64, pub out: usize, pub turn: usize, pub side: usize }
impl Mesh {
    fn radii(&self, s: &State, matter: bool) -> Vec<(f64, f64)> { assert!(s.span <= 2., "the segments of |q| are chosen for a width up to 2"); let all: &[_] = if s.span > 1. { &WIDE } else { &SHELL }; all[..all.len() - if matter { 0 } else { 2 }].iter().flat_map(|(a, b, n)| gl((*n as f64 * self.radial).ceil() as usize, *a, *b)).collect() }
}
/// Loops W_n (graviton and ghosts) as polynomials in the shifts, on the legs list.
pub fn loops(set: &Set, u: &[Funcs], n: usize, list: &[(Case, f64)], mesh: Mesh, nt: usize) -> Polys { Polys::new(u.len(), n, &values(set, u, n, list, &Nodes::grid(u.len(), n), mesh, nt)) }
/// The same loops at the nodes: [legs][node].
fn values(set: &Set, u: &[Funcs], n: usize, list: &[(Case, f64)], xs: &Nodes, mesh: Mesh, nt: usize) -> Vec<Vec<f64>> {
    let net = Net::new(&[0., 1.], (1, mesh.out, mesh.turn, mesh.side), n != 3); let r0 = gl(1, 0., 1.)[0].0; let radii = mesh.radii(set.s, set.l.is_some()); let nr = radii.len();
    // far points of |q| and large t go interleaved: tasks of equal length, the order of the sums is fixed
    let v = par(list.len() * nr, nt, |j| { let ((c, t), (r, wr)) = (&list[j / nr], radii[j % nr]); let legs = legs(n, c, *t); let b = Legs::new(set, u, &legs); let mut w = Bench::new(); let mut o = vec![0.; xs.n]; let mut ghost = 0.; for (q, a) in &net.pts { let (q, a) = (q.map(|x| x * r / r0), a / 0.125 * wr * r.powi(3)); set.fan(&b, &q, xs, a, &mut w, &mut o); ghost += a * set.ghost(&legs, &b.base, &q); } for o in &mut o { *o += ghost; } o });
    v.chunks(nr).map(|v| { let mut s = vec![0.; xs.n]; for v in v { for (s, v) in s.iter_mut().zip(v) { *s += v; } } s }).collect()
}
/// Equation of one vertex on a set of legs: a x + b = W(shifts), b = (4 - n eta / 2 - d/dln t) S_n[kappa] - S_n[matter L]. The rows are already multiplied by the weight.
pub struct Law { pub a: Vec<Vec<f64>>, pub b: Vec<f64>, pub w: Polys }
/// How a branch ended: full equation; returned to the start; went far; goes no further; ran out of steps.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum End { Full, Closed, Far, Stuck, Steps }
/// Both vertices; x - shifts of the third, then of the fourth.
pub struct Pair { pub u: usize, pub law: [Law; 2] }
impl Pair {
    /// Residuals of all rows.
    pub fn gap(&self, x: &[f64]) -> Vec<f64> { self.law.iter().enumerate().flat_map(|(v, l)| { let w = l.w.at(x); let x = &x[v * self.u..][..self.u]; l.a.iter().zip(&l.b).zip(w).map(move |((a, b), w)| a.iter().zip(x).map(|(a, x)| a * x).sum::<f64>() + b - w).collect::<Vec<_>>() }).collect() }
    /// The same equations with row weights multiplied by random numbers from 1/2 to 2.
    pub fn jitter(&self, seed: u64) -> Pair { let mut r = 88172645463325252u64 ^ seed.wrapping_mul(0x9E3779B97F4A7C15); let mut next = || { r ^= r << 13; r ^= r >> 7; r ^= r << 17; 4f64.powf((r >> 11) as f64 / (1u64 << 53) as f64 - 0.5) }; Pair { u: self.u, law: [0, 1].map(|v| { let l = &self.law[v]; let g: Vec<f64> = l.b.iter().map(|_| next()).collect(); Law { a: l.a.iter().zip(&g).map(|(a, g)| a.iter().map(|a| a * g).collect()).collect(), b: l.b.iter().zip(&g).map(|(b, g)| b * g).collect(), w: Polys { e: l.w.e.clone(), c: l.w.c.iter().zip(&g).map(|(c, g)| c.iter().map(|c| c * g).collect()).collect() } } }) } }
    /// Remainder of each vertex in fractions of its loops.
    pub fn left(&self, x: &[f64]) -> [f64; 2] { self.left_on(x, |_, _| true) }
    /// The same only over the rows on(vertex, row).
    pub fn left_on(&self, x: &[f64], on: impl Fn(usize, usize) -> bool) -> [f64; 2] { let g = self.gap(x); let n = self.law[0].b.len(); [0, 1].map(|v| { let l = &self.law[v]; let norm = |a: &[f64]| a.iter().enumerate().filter(|a| on(v, a.0)).map(|a| a.1 * a.1).sum::<f64>().sqrt(); norm(&g[v * n..][..l.b.len()]) / norm(&l.w.at(x)) }) }
    /// What the functions w, C, D do not describe in the loops at shift x: the least-squares remainder of W(x) - b over the left-hand sides of the unit functions, in fractions of the loops.
    pub fn miss(&self, x: &[f64]) -> [f64; 2] { let norm = |v: &[f64]| v.iter().map(|v| v * v).sum::<f64>().sqrt(); [0, 1].map(|v| { let l = &self.law[v]; let w = l.w.at(x); let y: Vec<f64> = w.iter().zip(&l.b).map(|(w, b)| w - b).collect(); let c: Vec<f64> = inverse(&l.a).iter().map(|p| p.iter().zip(&y).map(|(p, y)| p * y).sum()).collect(); norm(&l.a.iter().zip(&y).map(|(a, y)| y - a.iter().zip(&c).map(|(a, c)| a * c).sum::<f64>()).collect::<Vec<_>>()) / norm(&w) }) }
    /// Vertex response in projection: the shift of each is the least squares of the left-hand side at the right-hand side W - b. [vertex]: (polynomials, constants).
    fn answer(&self) -> Vec<(Polys, Vec<f64>)> { self.law.iter().map(|l| { let by = inverse(&l.a); let b = by.iter().map(|p| p.iter().zip(&l.b).map(|(p, b)| p * b).sum()).collect(); (l.w.mix(&by), b) }).collect() }
    /// Branch from the vertices S_n: x = F(x) - (1 - eps) F(0), F - response. At eps = 0 the solution is x = 0, at eps = 1 - the full equation: the residual of S_n is switched on, not the loops themselves. If the whole response is multiplied by eps, then at eps < 1 the cancellation of the loops with what is needed is lost, and the branch folds even when there is a solution next to S_n.
    /// This is a path, not a selection: the solution at its end need not be the closest to S_n and depends on the row weights, so it is checked against the roots and with random weights.
    /// Step in arc length: folds are passed. Returns the points (eps, x) and how it ended.
    pub fn branch(&self, steps: usize) -> (Vec<(f64, Vec<f64>)>, End) {
        let u = self.u; let n = 2 * u; let map = self.answer(); let first: Vec<f64> = map.iter().flat_map(|(w, b)| w.at(&vec![0.; n]).iter().zip(b).enumerate().map(|(i, (w, b))| (w - b) / size(i)).collect::<Vec<_>>()).collect();
        // unknowns y = (x / size, eps); residual in the same units
        let gap = |y: &[f64]| -> (Vec<f64>, Vec<Vec<f64>>) { let x: Vec<f64> = (0..n).map(|i| y[i] * size(i % u)).collect(); let (mut g, mut p) = (vec![], vec![]); for (v, (w, b)) in map.iter().enumerate() { let (a, d) = (w.at(&x), w.slope(&x)); for i in 0..u { let f0 = first[v * u + i]; g.push((a[i] - b[i]) / size(i) - (1. - y[n]) * f0 - y[v * u + i]); p.push((0..n).map(|j| d[i][j] * size(j % u) / size(i) - (j == v * u + i) as usize as f64).chain([f0]).collect()); } } (g, p) };
        let norm = |g: &[f64]| g.iter().map(|g| g * g).sum::<f64>().sqrt(); let mut y = vec![0.; n + 1]; let mut dir = vec![0.; n + 1]; dir[n] = 1.; let mut h = 1e-3; let mut o = vec![(0., vec![0.; n])];
        // tangent: p t = 0, t dir = 1
        let along = |p: &[Vec<f64>], dir: &[f64]| -> Option<Vec<f64>> { let rows = p.iter().map(|p| p.iter().copied().chain([0.]).collect()).chain([dir.iter().copied().chain([1.]).collect()]).collect(); let t: Vec<f64> = solve(rows)?.into_iter().map(|r| r[0]).collect(); let s = norm(&t); Some(t.iter().map(|t| t / s).collect()) };
        for _ in 0..steps {
            let Some(t) = along(&gap(&y).1, &dir) else { return (o, End::Stuck) }; let mut next = None;
            while h > 1e-9 { let mut z: Vec<f64> = y.iter().zip(&t).map(|(y, t)| y + h * t).collect(); let mut good = false; for _ in 0..8 { let (g, p) = gap(&z); if norm(&g) < 1e-10 * (1. + norm(&z)) { good = true; break; } let side: f64 = z.iter().zip(&y).zip(&t).map(|((z, y), t)| (z - y) * t).sum::<f64>() - h; let rows = p.iter().zip(&g).map(|(p, g)| p.iter().copied().chain([-g]).collect()).chain([t.iter().copied().chain([-side]).collect()]).collect(); let Some(d) = solve(rows) else { break }; for (z, d) in z.iter_mut().zip(&d) { *z += d[0]; } }
                // turn of the tangent per step not more than 0.3: otherwise one can jump to another branch
                if good { if let Some(s) = along(&gap(&z).1, &t) { if s.iter().zip(&t).map(|(a, b)| a * b).sum::<f64>() > 0.955 { next = Some(z); break; } } } h *= 0.5; }
            let Some(z) = next else { return (o, End::Stuck) }; let (e0, e1) = (y[n], z[n]); let step: Vec<f64> = z.iter().zip(&y).map(|(z, y)| z - y).collect(); let len = norm(&step); let part = (-y.iter().zip(&step).map(|(y, s)| y * s).sum::<f64>() / (len * len)).clamp(0., 1.); let past = norm(&y.iter().zip(&step).map(|(y, s)| y + part * s).collect::<Vec<_>>()); let back = o.len() > 20 && past < 0.05 * len; dir = t; y = z; h = (h * 1.5).min(0.3); let x = |y: &[f64]| -> Vec<f64> { (0..n).map(|i| y[i] * size(i % u)).collect() };
            if e0 < 1. && e1 >= 1. { let mut z = y.clone(); z[n] = 1.; let mut good = false; for _ in 0..30 { let (g, p) = gap(&z); if norm(&g) < 1e-9 * (1. + norm(&z)) { good = true; break; } let Some(d) = solve(p.iter().zip(&g).map(|(p, g)| p[..n].iter().copied().chain([-g]).collect()).collect()) else { break }; for (z, d) in z.iter_mut().zip(&d) { *z += d[0]; } } let off = norm(&z.iter().zip(&y).map(|(z, y)| z - y).collect::<Vec<_>>()); if good && off < 2. * len + 1e-6 { o.push((1., x(&z))); return (o, End::Full); } return (o, End::Stuck); }
            o.push((e1, x(&y))); if back { return (o, End::Closed); } if norm(&y) > 300. { return (o, End::Far); }
        } (o, End::Steps)
    }
    /// Projection: the shift of each vertex is the least squares of the left-hand side at a given right-hand side. Roots of such equations from random points, the closest to zero first, with the number of hits.
    pub fn roots(&self, starts: usize, nt: usize) -> Vec<(Vec<f64>, usize)> {
        let u = self.u; let n = 2 * u; let part = starts.div_ceil(64); let map = self.answer();
        let gap = |x: &[f64]| -> Vec<f64> { map.iter().enumerate().flat_map(|(v, (w, b))| { let w = w.at(x); (0..u).map(move |i| (w[i] - b[i] - x[v * u + i]) / size(i)).collect::<Vec<_>>() }).collect() }; let norm = |g: &[f64]| g.iter().map(|g| g * g).sum::<f64>().sqrt();
        let root = |mut x: Vec<f64>| -> Option<Vec<f64>> { let mut g = gap(&x); let mut e = norm(&g); 'step: for _ in 0..100 { if e < 1e-12 { break; } let p: Vec<Vec<f64>> = map.iter().enumerate().flat_map(|(v, (w, _))| { let d = w.slope(&x); (0..u).map(|i| (0..n).map(|j| (d[i][j] - (j == v * u + i) as usize as f64) / size(i) * size(j % u)).chain([-g[v * u + i]]).collect()).collect::<Vec<_>>() }).collect(); let d = solve(p)?; let mut h = 1.; while h > 1e-5 { let y: Vec<f64> = (0..n).map(|i| x[i] + h * d[i][0] * size(i % u)).collect(); let f = gap(&y); let m = norm(&f); if m < e { x = y; g = f; e = m; continue 'step; } h *= 0.5; } break; } (e < 1e-8).then_some(x) };
        let found = par(64, nt, |j| { let mut r = 88172645463325252u64 ^ (j as u64 + 1).wrapping_mul(0x9E3779B97F4A7C15); (0..part).filter_map(|k| { let s = 4. * k as f64 / part as f64; root((0..n).map(|i| { r ^= r << 13; r ^= r >> 7; r ^= r << 17; size(i % u) * s * ((r >> 11) as f64 / (1u64 << 52) as f64 - 1.) }).collect()) }).collect::<Vec<_>>() });
        let mut o: Vec<(Vec<f64>, usize)> = vec![]; for r in found.iter().flatten() { match o.iter_mut().find(|(y, _)| (0..n).all(|i| (y[i] - r[i]).abs() < 1e-5 * size(i % u) * (1. + far(r, u)))) { Some(y) => y.1 += 1, None => o.push((r.clone(), 1)) } } o.sort_by(|a, b| far(&a.0, u).total_cmp(&far(&b.0, u))); o
    }
}
/// Shift size in steps of size.
pub fn far(x: &[f64], u: usize) -> f64 { x.iter().enumerate().map(|(i, x)| (x / size(i % u)).powi(2)).sum::<f64>().sqrt() }
/// Pseudoinverse of a (more rows than columns), columns normalized.
fn inverse(a: &[Vec<f64>]) -> Vec<Vec<f64>> { let n = a[0].len(); let s: Vec<f64> = (0..n).map(|j| a.iter().map(|a| a[j] * a[j]).sum::<f64>().sqrt()).collect(); let rows = (0..n).map(|i| (0..n).map(|j| a.iter().map(|a| a[i] * a[j]).sum::<f64>() / (s[i] * s[j])).chain(a.iter().map(|a| a[i] / s[i])).collect()).collect(); let o = solve(rows).expect("the unit functions are indistinguishable on these legs"); o.iter().zip(&s).map(|(o, s)| o.iter().map(|o| o / s).collect()).collect() }
/// Values of w, C, D of the shift at momentum z.
pub fn shift(m: &[f64], pick: &[usize], x: &[f64], z: f64) -> [f64; 3] { let f = |k: usize| x[k] + pick.iter().enumerate().map(|(i, p)| x[k + 2 * (i + 1)] * m[*p] / (z + m[*p])).sum::<f64>(); [x[0], f(1), f(2)] }
/// Polynomials in a file: the first line is everything they depend on, then one line per quantity.
fn save(path: &str, key: &str, w: &[Polys]) { let mut o = format!("{key}\n"); for c in w.iter().flat_map(|w| &w.c) { o += &(c.iter().map(|c| format!("{c:e}")).collect::<Vec<_>>().join(" ") + "\n"); } std::fs::write(path, o).unwrap(); }
/// rows - how many quantities each number of legs 2, 3, 4 has.
fn load(path: &str, key: &str, u: usize, rows: [usize; 3]) -> Option<Vec<Polys>> { let t = std::fs::read_to_string(path).ok()?; let mut l = t.lines(); if l.next()? != key { return None; } (2..5).zip(rows).map(|(n, r)| { let e = powers(u, n); let c = (0..r).map(|_| { let c: Vec<f64> = l.next()?.split(' ').map(|x| x.parse().ok()).collect::<Option<_>>()?; (c.len() == e.len()).then_some(c) }).collect::<Option<_>>()?; Some(Polys { e, c }) }).collect() }
/// Vertex functions from kappa; dw - w_S - w_T: the vertices have one w, the difference is moved into C. The exact addition dw / (3 z) is nonlocal, so dw / (3 (1 + z)) is taken.
fn vertex(s: &State, dw: f64) -> Funcs { Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0] + dw / (3. * (1. + z)), c[1][0]] }, 60., POLES.0, POLES.1, POLES.2).0 }
/// Legs of one vertex: (set, t) in a row and S_n on them - trees[row][kappa, matter L, unit functions] from tree.
pub struct Bed<'a> { pub list: &'a [(Case, f64)], pub trees: Vec<Vec<[f64; 2]>> }
impl Bed<'_> {
    /// The values at LOW are subtracted from S_n: the same way as from the loops.
    fn new<'a>(tape: &Tape, fs: &[&Funcs], n: usize, list: &'a [(Case, f64)], eta: f64) -> Bed<'a> { let trees = list.iter().map(|(c, t)| { let (o, low) = (tree(tape, fs, n, c, *t, eta), tree(tape, fs, n, c, LOW, eta)); o.iter().zip(&low).map(|(o, l)| [o[0] - l[0], o[1] - l[1]]).collect() }).collect(); Bed { list, trees } }
    /// Equation on the rows rows for the unit functions units; w - loops on the same rows, low - at LOW (subtracted from w, per rows per leg set), keep - new variable indices. Row weight - unit functions on these legs (by = 0) or t^-4.
    fn law(&self, (w, low, per): (&Polys, &Polys, usize), rows: &[usize], units: &[usize], keep: &[Option<usize>], by: usize) -> Law {
        let t = &self.trees; let g: Vec<(usize, f64)> = rows.iter().map(|r| (*r, if by == 0 { 1. / units.iter().map(|u| (t[*r][2 + u][0] * size(*u)).powi(2)).sum::<f64>().sqrt() } else { self.list[*r].1.powi(-4) })).collect();
        Law { a: g.iter().map(|(r, g)| units.iter().map(|u| g * t[*r][2 + u][1]).collect()).collect(), b: g.iter().map(|(r, g)| g * (t[*r][0][1] - t[*r][1][0])).collect(), w: w.less(low, per).part(&g, keep) }
    }
}
/// What the loop file depends on besides the command settings; the first number is the version: change it together with legs, vertex and the loops.
pub fn marks() -> String { format!("5 {LOW} {POLES:?} {SHELL:?} {WIDE:?} {:?}", [2, 3, 4].map(cases)) }
/// What the own command should compute.
pub struct Plan { /** leg scales t */ pub ts: Vec<f64>, /** pole indices of the shift */ pub pick: Vec<usize>, /** which variants to solve over the same loops: (poles from pick, largest t) */ pub tries: Vec<(Vec<usize>, f64)>, pub mesh: Mesh, /** polynomial file and key */ pub keep: Option<(String, String)>, pub nt: usize }
/// The own command: functions w, C, D of the vertices at a given propagator and the loops with two h at them.
pub fn run(s: &State, lm: &State, plan: &Plan) {
    let clock = std::time::Instant::now(); let Plan { ts, pick, tries, mesh, keep, nt } = plan; let (f, l) = (vertex(s, 0.), vertex(lm, lm.w[1] - lm.w[0])); let u = units(&f.m, pick); let nu = u.len(); let tape = Tape::new(6); let set = Set { tape: &tape, f: &f, s, l: Some((lm, &l)) };
    let on = |ts: &[f64]| [2, 3, 4].map(|n| cases(n).into_iter().flat_map(|c| ts.iter().map(move |t| (c, *t))).collect::<Vec<_>>()); let lists = on(ts); println!("functions of a vertex {nu}: w, constant C and D, poles {:.2?}; leg scales {ts:?}; grid {mesh:?}", pick.iter().map(|i| f.m[*i]).collect::<Vec<_>>());
    if let Some((p, _)) = keep { std::fs::create_dir_all(std::path::Path::new(p).parent().unwrap()).unwrap(); }
    let get = |lists: &[Vec<(Case, f64)>; 3], tail: &str| -> Vec<Polys> { let file = keep.as_ref().map(|(p, k)| (format!("{p}{tail}"), format!("{k}{tail}"))); file.as_ref().and_then(|(p, k)| load(p, k, nu, [0, 1, 2].map(|i| lists[i].len()))).unwrap_or_else(|| { let w: Vec<Polys> = (2..5).map(|n| { let o = loops(&set, &u, n, &lists[n - 2], *mesh, *nt); println!("{n} legs{tail}: {:.0} s", clock.elapsed().as_secs_f64()); o }).collect(); if let Some((p, k)) = &file { save(p, k, &w); } w }) };
    let low = get(&on(&[LOW]), ".low"); let all = get(&lists, "");
    let fs: Vec<&Funcs> = [&f, &l].into_iter().chain(&u).collect(); let beds = [3, 4].map(|n| Bed::new(&tape, &fs, n, &lists[n - 2], s.eta)); let norm = |v: &[f64]| v.iter().map(|v| v * v).sum::<f64>().sqrt();
    for n in [3, 4] { let zero = vec![0.; 2 * nu]; let (a, b) = (low[n - 2].at(&zero), all[n - 2].at(&zero)); println!("{n} legs, order p^0 in fractions of loops at t = {ts:?}: {:.3?}", (0..ts.len()).map(|j| norm(&a) / norm(&b.iter().skip(j).step_by(ts.len()).copied().collect::<Vec<_>>())).collect::<Vec<_>>()); }
    // kappa solves its own equation with the vertices S_n; with shifted vertices the loops with two h are different. The measure is the change of 2 W_2 in fractions of (4 - eta - d/dln t) kappa
    let need: Vec<f64> = lists[0].iter().map(|(c, t)| { let z = 0.25 * t * t; let i = (c.1[0] == 5) as usize; let h = 1e-4 * z; (4. - s.eta) * s.bare(z)[i] - (s.bare(z + h)[i] - s.bare(z - h)[i]) / h * z }).collect();
    for (some, top) in tries { for by in 0..2 {
        let poles: Vec<usize> = some.iter().map(|p| pick.iter().position(|q| q == p).expect("the pole is not among the computed ones")).collect(); let units: Vec<usize> = (0..3).chain(poles.iter().flat_map(|i| [3 + 2 * i, 4 + 2 * i])).collect(); let n = units.len(); let keep: Vec<Option<usize>> = (0..2 * nu).map(|i| units.iter().position(|u| *u == i % nu).map(|p| p + i / nu * n)).collect();
        let rows = |k: usize| (0..lists[k].len()).filter(|r| lists[k][*r].1 <= *top).collect::<Vec<_>>(); let pair = Pair { u: n, law: [0, 1].map(|v| beds[v].law((&all[v + 1], &low[v + 1], ts.len()), &rows(v + 1), &units, &keep, by)) };
        let two: Vec<(usize, f64)> = rows(0).into_iter().map(|r| (r, 2.)).collect(); let w2 = all[0].part(&two, &keep); let start = w2.at(&vec![0.; 2 * n]); let size2 = norm(&two.iter().map(|(r, _)| need[*r]).collect::<Vec<_>>()); let (own3, own4) = (rows(1), rows(2)); let text = |x: &[f64]| { let l = pair.left(x); let c = pair.left_on(x, |v, r| { let m = lists[v + 1][if v == 0 { own3[r] } else { own4[r] }].0.1; m.iter().filter(|m| **m == 5).count() > if v == 0 { 1 } else { 0 } && m[2] == 5 }); let d: Vec<f64> = w2.at(x).iter().zip(&start).map(|(a, b)| a - b).collect(); format!("remainder h^3 {:.3}, h^4 {:.3}, in rows with a scalar pair {:.3} {:.3}; change of propagator loops {:.3}", l[0], l[1], c[0], c[1], norm(&d) / size2) };
        let at = |x: &[f64], v: usize, z: f64| -> [f64; 2] { let (d, c) = (shift(&f.m, some, &x[v * n..][..n], z), s.cd(z)); [c[0][0] + d[1], c[1][0] + d[2]] };
        let show = |x: &[f64]| for (v, name) in [(0, "h^3"), (1, "h^4")] { println!("     {name}: w {:+.4}; z: C, D of vertex [of propagator]  {}", s.link() + x[v * n], [0.1, 0.3, 1., 2., 4.].map(|z| { let (d, c) = (at(x, v, z), s.cd(z)); format!("{z}: {:+.3} {:+.2} [{:+.3} {:+.2}]", d[0], d[1], c[0][0], c[1][0]) }).join("; ")); };
        let zero = vec![0.; 2 * n]; println!("-- poles {some:?}, t up to {top}, weights {}; without shift: remainder {:.3?}, loops larger than needed by a factor of {:.2?}; not described by the functions {:.3?}", ["by size of structures", "t^-4"][by], pair.left(&zero), pair.law.iter().map(|l| norm(&l.w.at(&zero)) / norm(&l.b)).collect::<Vec<_>>(), pair.miss(&zero));
        let (way, end) = pair.branch(3000); let last = way.last().unwrap(); let top = way.iter().map(|w| w.0).fold(0., f64::max); let roots = pair.roots(3000, *nt);
        println!("   branch from S_n: {end:?}, points {}, largest residual fraction {top:.4}, at the end {:.4}, size {:.2}; roots {}, closest {:.2}", way.len(), last.0, far(&last.1, n), roots.len(), roots.first().map_or(f64::NAN, |r| far(&r.0, n)));
        if end == End::Full { println!("     {}", text(&last.1)); show(&last.1); } for (x, hits) in roots.iter().take(2).filter(|r| end != End::Full || far(&r.0, n) < 0.999 * far(&last.1, n)) { println!("   root, size {:.2}, hits {hits}: {}", far(x, n), text(x)); show(x); }
        // the same answer with random row weights: end of the branch, if it got there
        let other = par(16, *nt, |i| { let (w, e) = pair.jitter(i as u64 + 1).branch(1500); (e == End::Full).then(|| w.last().unwrap().1.clone()) }); let good: Vec<&Vec<f64>> = other.iter().flatten().collect(); if good.len() > 2 { let span = |k: usize, v: usize| { let mut a: Vec<f64> = good.iter().map(|x| at(x, v, 0.1)[k]).collect(); a.sort_by(f64::total_cmp); format!("{:+.3} ({:+.3}...{:+.3})", a[a.len() / 2], a[a.len() / 4], a[(3 * a.len() / 4).min(a.len() - 1)]) }; println!("   random weights: reached {} of 16; branch ends at z = 0,1, median (quartiles): C3 {}, D3 {}, C4 {}, D4 {}", good.len(), span(0, 0), span(1, 0), span(0, 1), span(1, 1)); } else { println!("   random weights: reached {} of 16", good.len()); }
    } }
    println!("{:.0} s", clock.elapsed().as_secs_f64());
}
#[cfg(test)]
mod tests {
    use super::*;
    fn state(i: usize) -> State { let (file, line) = [("data/own72.txt", 4), ("data/wide72.txt", 0)][i]; State::read(std::fs::read_to_string(file).unwrap().lines().nth(line).unwrap()) }
    fn base(s: &State) -> Funcs { Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60., POLES.0, POLES.1, POLES.2).0 }
    /// The poles convey C and D where the loops are accumulated: the error of D is 0.3 - 0.4 %, while the loops themselves change by less than 1 % (test fits).
    #[test]
    fn poles() { for i in 0..2 { let s = state(i); let f = base(&s); let at = |f: &Fit, m: &[f64], z: f64| f.end + f.r.iter().zip(m).map(|(r, m)| r / (z + m)).sum::<f64>(); for k in 0..60 { let z = 0.1 * 1.08f64.powi(k); let c = s.cd(z); let d = at(&f.tensor, &f.m, z); let x = at(&f.scalar, &f.m, z) - d / 6.; assert!((d - c[1][0]).abs() < 5e-3 && (x - c[0][0]).abs() < 1e-3, "state {i}, z {z}: {x} {d} {} {}", c[0][0], c[1][0]); } } }
    /// Matrices between modes against the direct loop with the thing shifted by a sum of unit functions, for all vertices at once; three leg sets.
    #[test]
    fn same_loop() {
        let s = state(1); let f = base(&s); let pick = [1, 4]; let u = units(&f.m, &pick); let x: Vec<f64> = vec![0.02, -0.03, 0.4, 0.05, -0.3, 0.02, 0.6]; let sum = |k: &dyn Fn(&Funcs) -> f64| u.iter().zip(&x).map(|(u, x)| x * k(u)).sum::<f64>(); let mut g = f.clone(); g.w += sum(&|u| u.w); g.scalar.end += sum(&|u| u.scalar.end); g.tensor.end += sum(&|u| u.tensor.end); for i in 0..f.m.len() { g.scalar.r[i] += sum(&|u| u.scalar.r[i]); g.tensor.r[i] += sum(&|u| u.tensor.r[i]); }
        let mut l = f.clone(); l.w *= 0.3; l.tensor.end -= 0.4; l.scalar.r[2] *= -2.; let tape = Tape::new(6); let q = [0.3, -0.5, 0.4, 0.7]; let xs = Nodes::of(7, &[vec![0.; 14], [&x[..], &x[..]].concat()]);
        for n in 2..5 { let c = cases(n)[3.min(cases(n).len() - 1)]; let legs = legs(n, &c, 0.9); let set = Set { tape: &tape, f: &f, s: &s, l: Some((&s, &l)) }; let mut o = [0.; 2]; set.fan(&Legs::new(&set, &u, &legs), &q, &xs, 1., &mut Bench::new(), &mut o);
            for (f, o) in [(&f, o[0]), (&g, o[1])] { let set = Set { tape: &tape, f, s: &s, l: Some((&s, &l)) }; let b = set.fields(&legs); let need = set.at(&legs, &b, &q, &mut crate::rest::Room::new()) - set.ghost(&legs, &b.0, &q); assert!((o - need).abs() < 1e-9 * need.abs(), "{n} legs: {o} {need}"); } }
    }
    /// The polynomial assembled at the nodes, and its slope, against the loop at an outside point where the shifts of the third and fourth vertex differ.
    #[test]
    fn polynomial() {
        let s = state(0); let f = base(&s); let tape = Tape::new(6); let set = Set { tape: &tape, f: &f, s: &s, l: None }; let u = units(&f.m, &[3]); let q = [0.3, -0.5, 0.4, 0.7]; let x = vec![0.031, 0.12, -0.6, -0.1, 0.3, -0.044, 0.05, 1.1, 0.07, -0.4];
        for n in 2..5 { let legs = legs(n, &cases(n)[1], 0.9); let b = Legs::new(&set, &u, &legs); let mut w = Bench::new(); let xs = Nodes::grid(5, n); let mut v = vec![0.; xs.n]; set.fan(&b, &q, &xs, 1., &mut w, &mut v); let mut near = vec![x.clone()]; for i in 0..10 { for h in [1e-4, -1e-4] { let mut y = x.clone(); y[i] += h; near.push(y); } } let mut need = vec![0.; 21]; set.fan(&b, &q, &Nodes::of(5, &near), 1., &mut w, &mut need); let p = Polys::new(5, n, &[v]); let (o, d) = (p.at(&x)[0], p.slope(&x)); assert!((o - need[0]).abs() < 1e-8 * need[0].abs(), "{n} legs: {o} {}", need[0]); for i in 0..10 { let e = (need[1 + 2 * i] - need[2 + 2 * i]) / 2e-4; assert!((d[0][i] - e).abs() < 1e-5 * (need[0].abs() + e.abs()), "{n} legs, {i}: {} {e}", d[0][i]); } }
    }
    /// The leg scale acts on S_n exactly: for w the multiplier 2 - n eta / 2, for constant C and D -n eta / 2, for a pole -2 z f' is added (here - by a difference in m: z d/dz f(z / m) = -m d/dm).
    #[test]
    fn scaling() {
        let m = [0.5, 0.5 * 1.001, 0.5 / 1.001]; let tape = Tape::new(4); let u = units(&m, &[0, 1, 2]); let fs: Vec<&Funcs> = u.iter().collect(); let eta = -0.3; for n in [3, 4] { for c in &cases(n)[..6] { let o = tree(&tape, &fs, n, c, 0.8, eta); let e = -0.5 * n as f64 * eta; let all = o.iter().map(|o| o[0].abs()).fold(0., f64::max); for (i, k) in [(0, 2. + e), (1, e), (2, e)] { assert!((o[i][1] - k * o[i][0]).abs() < 1e-9 * all, "{n} {c:?} {i}: {:?}", o[i]); } for i in [3, 4] { let d = (o[i + 2][0] - o[i + 4][0]) / (2. * 1.001f64.ln()); let need = e * o[i][0] + 2. * d; assert!((o[i][1] - need).abs() < 1e-5 * all, "{n} {c:?} {i}: {} {need}", o[i][1]); } } }
    }
    /// Trial: loops at 7, 8 and 10 kappa poles on both states. cargo test --release -- own::tests::fits --ignored --nocapture
    #[test] #[ignore] fn fits() {
        for i in 0..2 { let s = state(i); let tape = Tape::new(6); let fs = [(7, 0.06, 2.8), POLES, (10, 0.05, 2.2)].map(|(n, m, q)| Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60., n, m, q).0);
            for n in 2..5 { let list: Vec<(Case, f64)> = cases(n).into_iter().take(6).flat_map(|c| [(c, 0.7), (c, 1.4)]).collect(); let v: Vec<Vec<f64>> = fs.iter().map(|f| { let set = Set { tape: &tape, f, s: &s, l: None }; let net = Net::new(&[0., 1.], (1, 2, 8, 2), n != 3); let r0 = gl(1, 0., 1.)[0].0; let radii = Mesh { radial: 1., out: 2, turn: 8, side: 2 }.radii(&s, false); par(list.len(), 4, |j| { let legs = legs(n, &list[j].0, list[j].1); let b = set.fields(&legs); let mut w = crate::rest::Room::new(); let mut o = 0.; for (r, wr) in &radii { for (q, a) in &net.pts { o += a / 0.125 * wr * r.powi(3) * set.at(&legs, &b, &q.map(|x| x * r / r0), &mut w); } } o }) }).collect(); let all = v[2].iter().map(|x| x * x).sum::<f64>().sqrt(); println!("state {i}, {n} legs: difference from 10 poles for 7 and 8, in fractions of the norm {:.1e} {:.1e}", v[0].iter().zip(&v[2]).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt() / all, v[1].iter().zip(&v[2]).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt() / all); } }
    }
    /// Distinguishability of the unit functions: eigenvalues of the normalized matrix of the left-hand side columns. cargo test --release -- own::tests::sight --ignored --nocapture
    #[test] #[ignore] fn sight() {
        let s = state(1); let f = base(&s); let tape = Tape::new(4); let ts = [0.4, 0.7, 1., 1.4, 1.9]; for pick in [vec![], vec![3], vec![4], vec![3, 5], vec![2, 4], vec![2, 5]] { let u = units(&f.m, &pick); let fs: Vec<&Funcs> = u.iter().collect(); for n in [3, 4] { for by in 0..2 {
            let rows: Vec<Vec<f64>> = cases(n).iter().flat_map(|c| ts.map(|t| { let o = tree(&tape, &fs, n, c, t, s.eta); let g = if by == 0 { 1. / o.iter().enumerate().map(|(i, r)| (r[0] * size(i)).powi(2)).sum::<f64>().sqrt() } else { t.powi(-4) }; o.iter().map(|o| g * o[1]).collect() })).collect(); let k = u.len(); let len: Vec<f64> = (0..k).map(|j| rows.iter().map(|r| r[j] * r[j]).sum::<f64>().sqrt()).collect(); let mut a: Vec<Vec<f64>> = (0..k).map(|i| (0..k).map(|j| rows.iter().map(|r| r[i] * r[j]).sum::<f64>() / (len[i] * len[j])).collect()).collect();
            for _ in 0..60 { for p in 0..k { for q in p + 1..k { if a[p][q].abs() < 1e-15 { continue; } let th = 0.5 * (2. * a[p][q]).atan2(a[q][q] - a[p][p]); let (s, c) = th.sin_cos(); for i in 0..k { let (x, y) = (a[i][p], a[i][q]); a[i][p] = c * x - s * y; a[i][q] = s * x + c * y; } for i in 0..k { let (x, y) = (a[p][i], a[q][i]); a[p][i] = c * x - s * y; a[q][i] = s * x + c * y; } } } } let mut e: Vec<f64> = (0..k).map(|i| a[i][i]).collect(); e.sort_by(f64::total_cmp); println!("poles {pick:?}, {n} legs, weight {by}: {}", e.iter().map(|e| format!("{e:.1e}")).collect::<Vec<_>>().join(" ")); } } }
    }
    /// Propagator equation term by term on a narrow solution: regulator loops, matter, S[L] and the matter line contribution from the solution file. cargo test --release -- own::tests::balance --ignored --nocapture
    #[test] #[ignore] fn balance() {
        let s = state(0); let mut rest: Vec<Vec<f64>> = std::fs::read_to_string("data/rest72_4.txt").unwrap().lines().map(|l| l.split(' ').map(|x| x.parse().unwrap()).collect()).collect(); rest.sort_by(|a, b| a[0].total_cmp(&b[0])); let extra = |z: f64, i: usize| { let j = rest.iter().position(|r| r[0] > z).unwrap(); let (a, b) = (&rest[j - 1], &rest[j]); a[1 + i] + (b[1 + i] - a[1 + i]) * (z - a[0]) / (b[0] - a[0]) };
        let ball = crate::loops::Ball::new([6, 8, 6]); let lm = crate::ratio::of_matter(&s, &ball, [true; 3], &[0.1073, -0.1186, -0.0042], 4); let f = base(&s); let c = Funcs::of(lm.link(), &|z| { let c = lm.cd(z); [c[0][0] + (lm.w[1] - lm.w[0]) / (3. * (1. + z)), c[1][0]] }, 60., POLES.0, POLES.1, POLES.2).0; let tape = Tape::new(4);
        for t in [0.4, 0.7, 1., 1.4, 1.9f64] { let z = 0.25 * t * t; let g = Set { tape: &tape, f: &f, s: &s, l: None }.two(z, 8, 16, 4.); let w = Set { tape: &tape, f: &f, s: &s, l: Some((&lm, &c)) }.two(z, 8, 16, 6.); for i in 0..2 { let h = 1e-4 * z; let d = (s.bare(z + h)[i] - s.bare(z - h)[i]) / (2. * h); let need = (4. - s.eta) * s.bare(z)[i] - 2. * z * d; let (m, e) = (lm.bare(z)[i], extra(z, i)); println!("z {z:.3} {}: needed {need:+.4}; regulator {:+.4}, S[L] {:+.4}, matter {m:+.4}, matter line {e:+.4}; sum {:+.4}", ["spin 2", "scalar"][i], g[i], w[i] - g[i], w[i] + m + e); } }
    }
    /// Segments of |q| against twice denser ones: three scalar legs with shifted vertices, one direction of q, small and medium legs. Denominators alone without vertices show no difference.
    #[test]
    fn segments_dense() {
        let tape = Tape::new(6); let xs = Nodes::of(5, &[vec![-0.05, 0., 0., -0.2, -0.6, 0.05, 0., 0., 0.3, -1.]]); let way = [0., 0.28, 0., 0.96];
        for i in 0..2 { let s = state(i); let f = base(&s); let u = units(&f.m, &[4]); let set = Set { tape: &tape, f: &f, s: &s, l: None }; for t in [0.1, 0.5, 1.] { let b = Legs::new(&set, &u, &legs(3, &(1.1, [5, 5, 5]), t)); let mut w = Bench::new(); let mut at = |radial| { let mut o = [0.]; for (r, wr) in (Mesh { radial, out: 1, turn: 1, side: 1 }).radii(&s, false) { set.fan(&b, &way.map(|v: f64| v * r), &xs, wr * r.powi(3), &mut w, &mut o); } o[0] }; let (a, b) = (at(1.), at(2.)); assert!((a - b).abs() < 0.01 * b.abs(), "state {i}, t {t}: {a} {b}"); } }
    }
    /// Grid convergence of the loops at large t: difference from a grid with a large number of angles in fractions of the norm over legs, for S_n and for shifted vertices. Without matter and in a common norm: rows with scalar legs are small and not visible here, at t = 1.9 they did not converge on the grid 4, 16, 2. LEGS=3|4 cargo test --release -- own::tests::meshes --ignored --nocapture
    #[test] #[ignore] fn meshes() {
        let s = state(1); let f = base(&s); let tape = Tape::new(6); let u = units(&f.m, &[]); let set = Set { tape: &tape, f: &f, s: &s, l: None }; let xs = [vec![0.; 6], vec![0.05, -0.05, 0.5, 0.05, 0.1, -0.5]]; let m = |radial, out, turn, side| Mesh { radial, out, turn, side }; let list = [m(1., 2, 16, 1), m(1., 4, 16, 2), m(1.5, 4, 16, 2), m(1., 4, 24, 2)];
        let n: usize = std::env::var("LEGS").map_or(3, |n| n.parse().unwrap()); for t in [1.4, 1.9] { let legs: Vec<(Case, f64)> = cases(n).into_iter().skip(1).step_by(2).take(3).map(|c| (c, t)).collect(); let v: Vec<Vec<f64>> = list.iter().map(|m| { let nodes = Nodes::of(3, &xs); values(&set, &u, n, &legs, &nodes, *m, 3).concat() }).collect(); let (best, rest) = v.split_last().unwrap(); println!("{n} legs, t {t}: {}", rest.iter().map(|v| { let o = [0, 1].map(|k| { let pick = |v: &[f64]| -> Vec<f64> { v.iter().skip(k).step_by(2).copied().collect() }; let (a, b) = (pick(v), pick(best)); (a.iter().zip(&b).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / b.iter().map(|b| b * b).sum::<f64>()).sqrt() }); format!("{:.3} {:.3}", o[0], o[1]) }).collect::<Vec<_>>().join(" | ")); }
    }
    /// On which legs the h^3 and h^4 loops differ from S_n: rows with the largest residual at each t. The loops are from the file KEEP with the key in the first line. cargo test --release -- own::tests::worst --ignored --nocapture
    #[test] #[ignore] fn worst() {
        let text = std::fs::read_to_string(std::env::var("KEEP").unwrap()).unwrap(); let key = text.lines().next().unwrap().to_string(); let s = state(1); let eta = [0.2107, -0.2253, 0.0012]; let lm = crate::ratio::of_matter(&s, &crate::loops::Ball::new([6, 8, 6]), [true; 3], &eta, 4); let f = base(&s); let c = Funcs::of(lm.link(), &|z| { let c = lm.cd(z); [c[0][0] + (lm.w[1] - lm.w[0]) / (3. * (1. + z)), c[1][0]] }, 60., POLES.0, POLES.1, POLES.2).0; let tape = Tape::new(6); let ts = [0.4, 0.7, 1., 1.4, 1.9]; let w = load(&std::env::var("KEEP").unwrap(), &key, 7, [10, 60, 60]).unwrap();
        for n in [3, 4] { for (k, c0) in cases(n).iter().enumerate() { println!("{n} legs, angle {}, modes {:?}: {}", c0.0, c0.1, ts.iter().enumerate().map(|(j, t)| { let o = tree(&tape, &[&f, &c], n, c0, *t, s.eta); let got = w[n - 2].at(&[0.; 14])[k * 5 + j] + o[1][0]; format!("t {t}: needed {:+.4} loops {got:+.4}", o[0][1]) }).collect::<Vec<_>>().join("; ")); } }
    }
    /// Loop with two legs against Set::two: grid weight, ghosts, L = 2 W.
    #[test]
    fn two_legs() { let s = state(1); let f = base(&s); let tape = Tape::new(4); let set = Set { tape: &tape, f: &f, s: &s, l: None }; let o = loops(&set, &units(&f.m, &[]), 2, &[(cases(2)[0], 1.1), (cases(2)[1], 1.1)], Mesh { radial: 1., out: 3, turn: 12, side: 1 }, 4).at(&[0.; 6]); let e = set.two(0.55 * 0.55, 5, 12, 3.); for (o, e) in o.iter().zip(e) { assert!((2. * o - e).abs() < 2e-3 * e.abs().max(0.01), "{o} {e}"); } }
    /// Equations with a known solution: the root is found, the residual at it is zero, an extra source leaves it; with weak loops the branch reaches the root, with strong ones it folds, and the place of the fold is the same as for the exact solution of the quadratic equation.
    #[test]
    fn known() {
        let u = 3; let mut r = 12345u64; let mut next = || { r ^= r << 13; r ^= r >> 7; r ^= r << 17; (r >> 11) as f64 / (1u64 << 52) as f64 - 1. }; let x: Vec<f64> = (0..6).map(|i| 0.6 * size(i % 3) * next()).collect(); let mut law = |n: usize, extra: f64| { let e = powers(u, n); let m: Vec<f64> = e.iter().map(|e| e.iter().map(|(i, k)| x[*i].powi(*k as i32)).product()).collect(); let (mut a, mut b, mut c) = (vec![], vec![], vec![]); for j in 0..12 { let row: Vec<f64> = (0..3).map(|i| next() / size(i)).collect(); let w: Vec<f64> = e.iter().map(|e| 0.02 * next() / e.iter().map(|(i, k)| size(i % 3).powi(*k as i32)).product::<f64>()).collect(); let y = &x[(n - 3) * 3..][..3]; b.push(w.iter().zip(&m).map(|(w, m)| w * m).sum::<f64>() - row.iter().zip(y).map(|(a, x)| a * x).sum::<f64>() + extra * (j as f64).sin()); a.push(row); c.push(w); } Law { a, b, w: Polys { e, c } } };
        let pair = Pair { u, law: [law(3, 0.), law(4, 0.)] }; assert!(pair.left(&x).iter().all(|l| *l < 1e-12)); let same = |y: &[f64]| (0..6).all(|i| (y[i] - x[i]).abs() < 1e-8); let roots = pair.roots(200, 2); assert!(roots.iter().any(|(y, _)| same(y)), "{roots:?} {x:?}"); let (way, how) = pair.branch(500); let end = way.last().unwrap(); assert!(how == End::Full && end.0 == 1. && same(&end.1), "{end:?} {x:?}"); let bad = Pair { u, law: [law(3, 0.3), law(4, 0.3)] }; assert!(bad.left(&x).iter().all(|l| *l > 0.1)); let (a, b, c) = (pair.miss(&x), bad.miss(&x), bad.left(&x)); assert!((0..2).all(|i| a[i] < 1e-12 && b[i] > 0.05 && b[i] <= c[i] + 1e-12), "{a:?} {b:?} {c:?}");
        // x = eps c + x^2 for w of the third vertex, the others zero: fold at eps = 1 / (4 c)
        for c in [0.2, 0.3, 4.] { let one = |n: usize, k: f64| { let e = powers(u, n); let w = (0..3).map(|i| e.iter().map(|e| if i == 0 && k > 0. { if e.is_empty() { k * size(0) } else if e[..] == [(0, 2)] { 1. / size(0) } else { 0. } } else { 0. }).collect()).collect(); Law { a: (0..3).map(|i| (0..3).map(|j| (i == j) as usize as f64).collect()).collect(), b: vec![0.; 3], w: Polys { e, c: w } } }; let (way, end) = Pair { u, law: [one(3, c), one(4, 0.)] }.branch(2000); assert!((end == End::Full) == (c < 0.25) && (c < 0.25 || end == End::Far), "{c}: {end:?}"); let top = way.iter().map(|w| w.0).fold(0., f64::max); let turn = 0.25 / c; if turn > 1. { let y = &way.last().unwrap().1; assert!(top == 1. && (y[0] / size(0) - (0.5 - (0.25 - c).sqrt())).abs() < 1e-9, "{c}: {y:?}"); } else { assert!(top <= turn + 1e-9 && top > 0.97 * turn, "{c}: {top} {turn}"); } }
    }
    /// A closed branch (in the shifts - a circle through the origin) is recognized rather than counted until the steps run out.
    #[test]
    fn closed() {
        // x = c eps + y^2 + b x, y = y + (x^2 + y^2 - 2 y) k: the curve (x, y) is the circle x^2 + (y - 1)^2 = 1, eps is bounded on it
        let (u, c, b, k) = (3, 10., 0., 0.7); let e = powers(u, 3); let find = |m: &[(usize, usize)]| e.iter().position(|e| e[..] == *m).unwrap(); let mut w = vec![vec![0.; e.len()]; 3]; let (s0, s1) = (size(0), size(1)); w[0][find(&[])] = c * s0; w[0][find(&[(1, 2)])] = s0 / (s1 * s1); w[0][find(&[(0, 1)])] = b; w[1][find(&[(1, 1)])] = 1. - 2. * k; w[1][find(&[(0, 2)])] = k * s1 / (s0 * s0); w[1][find(&[(1, 2)])] = k / s1;
        let unit = || (0..3).map(|i| (0..3).map(|j| (i == j) as usize as f64).collect()).collect::<Vec<Vec<f64>>>(); let e4 = powers(u, 4); let zero = Polys { c: vec![vec![0.; e4.len()]; 3], e: e4 }; let pair = Pair { u, law: [Law { a: unit(), b: vec![0.; 3], w: Polys { e, c: w } }, Law { a: unit(), b: vec![0.; 3], w: zero }] }; let (way, end) = pair.branch(3000); assert!(end == End::Closed && way.len() < 200, "{end:?} {}", way.len()); for (_, x) in &way { let (x, y) = (x[0] / s0, x[1] / s1); assert!((x * x + (y - 1.).powi(2) - 1.).abs() < 1e-8, "{x} {y}"); }
    }
    /// Assembly of the equation: the loops are given as the left-hand side for an action with known w, C and D (poles written out directly, without units) minus S_n of matter and plus its own constant for each leg set. The projection must return exactly this shift at both weights, the constant must vanish.
    #[test]
    fn returns() {
        let s = state(1); let f = base(&s); let mut l = f.clone(); l.w = -0.05; l.tensor.end -= 0.9; let m = &f.m; let (dw, c, d, cp, dp) = (0.03, -0.02, 0.3, 0.05, -0.4); let mut g = f.clone(); g.w += dw; g.scalar.end += c + d / 6.; g.tensor.end += d; g.scalar.r[2] += (cp + dp / 6.) * m[2]; g.tensor.r[2] += dp * m[2]; let u = units(m, &[2]); let fs: Vec<&Funcs> = [&f, &l].into_iter().chain(&u).collect(); let tape = Tape::new(4); let eta = -0.36; let x = [dw, c, d, cp, dp]; let ts = [0.4, 1.];
        for by in 0..2 { let mut law = vec![]; for n in [3, 4] { let list: Vec<(Case, f64)> = cases(n).into_iter().flat_map(|c| ts.map(|t| (c, t))).collect(); let bed = Bed::new(&tape, &fs, n, &list, eta); let side = |c: &Case, t: f64| { let o = tree(&tape, &[&g, &l], n, c, t, eta); o[0][1] - o[1][0] }; let e = powers(5, n); let flat = |v: Vec<f64>| Polys { c: v.iter().map(|v| (0..e.len()).map(|k| if e[k].is_empty() { *v } else { 0. }).collect()).collect(), e: e.clone() }; let own = |k: usize| 0.01 * (k as f64 + 1.); let w = flat(list.iter().enumerate().map(|(i, (c, t))| side(c, *t) + own(i / 2)).collect()); let low = flat(cases(n).iter().enumerate().map(|(i, c)| side(c, LOW) + own(i)).collect()); law.push(bed.law((&w, &low, 2), &(0..list.len()).collect::<Vec<_>>(), &[0, 1, 2, 3, 4], &(0..10).map(Some).collect::<Vec<_>>(), by)); }
            let pair = Pair { u: 5, law: law.try_into().ok().unwrap() }; for (v, (w, b)) in pair.answer().iter().enumerate() { for (i, (w, b)) in w.at(&[0.; 10]).iter().zip(b).enumerate() { assert!((w - b - x[i]).abs() < 1e-6, "weight {by}, vertex {v}, {i}: {} {}", w - b, x[i]); } } let j = pair.jitter(3); let g: Vec<f64> = j.law[0].b.iter().zip(&pair.law[0].b).map(|(a, b)| a / b).collect(); assert!(g.iter().all(|g| *g > 0.5 && *g < 2.) && g.iter().any(|g| *g > 1.5) && g.iter().any(|g| *g < 0.67)); assert!((j.answer()[0].0.at(&[0.; 10])[2] - j.answer()[0].1[2] - d).abs() < 1e-6); }
    }
    /// Loops on the grid against the direct sum Set::all over all directions: point weight, half of the directions for four legs, ghosts with their own sign.
    #[test]
    fn whole_loops() {
        let s = state(1); let f = base(&s); let mut l = f.clone(); l.w = -0.05; l.tensor.end -= 0.9; let tape = Tape::new(6); let set = Set { tape: &tape, f: &f, s: &s, l: Some((&s, &l)) }; let u = units(&f.m, &[]); let mesh = Mesh { radial: 0.1, out: 1, turn: 6, side: 1 }; let xs = Nodes::of(3, &[vec![0.; 6]]);
        for n in 2..5 { let c = cases(n)[1]; let o = values(&set, &u, n, &[(c, 0.9)], &xs, mesh, 2)[0][0]; let legs = legs(n, &c, 0.9); let mut w = crate::rest::Room::new(); let net = Net::new(&[0., 1.], (1, 1, 6, 1), false); let r0 = gl(1, 0., 1.)[0].0; let mut need = 0.; for (r, wr) in mesh.radii(&s, true) { for (q, a) in &net.pts { need += a / 0.125 * wr * r.powi(3) * set.all(&legs, &q.map(|x| x * r / r0), &mut w); } } assert!((o - need).abs() < 1e-9 * need.abs(), "{n} legs: {o} {need}"); }
    }
    /// Matter in the vertices: with the addition dw to C the scalar S_2 is closer to its kappa than without it.
    #[test]
    fn two_speeds() { let (w, dw) = (-0.055, 0.012); let line = crate::state::plain(); let mut s = State::read(&line); s.w = [w, w + dw]; let need = |z: f64| 0.5 * (s.bare(z)[1] - s.m); let tape = Tape::new(4); for t in [1.4, 1.9] { let z = 0.25 * t * t; let got = |dw: f64| { let f = vertex(&s, dw); let l = legs(2, &cases(2)[1], t); dot(&Back::new(&tape, &f, &l[1..]).slope(1), &l[0].0) }; let (a, b) = (got(dw) - need(z), got(0.) - need(z)); assert!(a.abs() < 0.7 * b.abs() && a * b > 0., "{t}: {a} {b}"); } }
    /// A part of the variables and rows: the same as the full polynomial with zeros for the others.
    #[test]
    fn fewer() { let e = powers(5, 4); let c: Vec<Vec<f64>> = (0..3).map(|j| (0..e.len()).map(|i| (1. + i as f64 + 7. * j as f64).sin()).collect()).collect(); let p = Polys { e, c }; let keep: Vec<Option<usize>> = (0..10).map(|i| (i % 5 < 3).then(|| i % 5 + i / 5 * 3)).collect(); let y = [0.3, -0.2, 0.5, 0.7, -0.4, 0.1]; let full: Vec<f64> = keep.iter().map(|k| k.map_or(0., |k| y[k])).collect(); let (o, all) = (p.part(&[(2, 2.), (0, -1.)], &keep).at(&y), p.at(&full)); assert!((o[0] - 2. * all[2]).abs() < 1e-12 && (o[1] + all[0]).abs() < 1e-12); }
    /// Writing and reading: the same numbers; a foreign key and a truncated file are not accepted.
    #[test]
    fn kept() {
        let w: Vec<Polys> = (2..5).map(|n| { let e = powers(3, n); let c = (0..n).map(|j| (0..e.len()).map(|i| (1. + i as f64 + 7. * j as f64).sin() / 3.).collect()).collect(); Polys { e, c } }).collect(); let p = std::env::temp_dir().join(format!("own_{}.txt", std::process::id())); let p = p.to_str().unwrap(); save(p, "key", &w); let o = load(p, "key", 3, [2, 3, 4]).unwrap(); for (a, b) in w.iter().zip(&o) { assert!(a.c == b.c && a.e == b.e); }
        assert!(load(p, "other", 3, [2, 3, 4]).is_none()); let t = std::fs::read_to_string(p).unwrap(); std::fs::write(p, &t[..t.len() - 60]).unwrap(); assert!(load(p, "key", 3, [2, 3, 4]).is_none()); std::fs::remove_file(p).unwrap();
    }
}
