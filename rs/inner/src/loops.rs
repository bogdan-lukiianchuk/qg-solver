//! Matter contribution to <hh> through the graviton line: a cut of the matter line in a loop with one graviton,
//! dL = int_l [W4' / K - 4 S3 W3' / (K K1)] + leg rate, W3', W4' - matter loops with three and four h, S3, S4 - graviton vertices.
//! Under the integral the field normalization (kinetic term at q = 0, its own for each) and the normalization of h (vertex h - scalar - scalar at p = 0, one for all fields, as in the condition on eta_h) are subtracted.
use crate::{field::*, state::State};
use fluct::{geom::{modes, Parts, ODD}, hh::{diffs, dn}, matter::MIX};
use gamma2::{geo::{subs, M4, V4}, kernel::par, num::gl};
use higgs::reg::{Reg, FAR};
use loops::four::F4;
use std::f64::consts::PI;
pub mod cubes;
/// Points in the field momentum: q with the measure weight d^4q / (2 pi)^4 after integration over the azimuth around the plane (p, l), four at a time. A chain read from the end is the same chain at -q, so one point is taken from each pair q, -q. The sign of q_0 does not matter while the modes are even under reflection of axis 0. For modes rotated in the plane (0, 1) this is not so: then a sum over angles symmetric with respect to the sign is needed (Set::even in line.rs), one value is wrong for Weyl.
pub struct Ball(Vec<(K4, F4)>, [usize; 3]);
impl Ball { pub fn new(n: [usize; 3]) -> Ball {
    let mut o: Vec<(V4, f64)> = vec![]; let be = gl(n[2], -1., 1.); for w in [0., 0.7, 1.3, 1.9, 2.6].windows(2) { for (r, wr) in gl(n[0], w[0], w[1]) { for i in 1..=n[1] { if 2 * i > n[1] + 1 { continue; } let t = PI * i as f64 / (n[1] + 1) as f64; let (s, c) = t.sin_cos(); let wt = wr * r.powi(3) * PI / (n[1] + 1) as f64 * s * s / (8. * PI.powi(3)) * if 2 * i == n[1] + 1 { 1. } else { 2. }; for (cb, wb) in &be { o.push(([r * s * (1. - cb * cb).sqrt(), 0., r * s * cb, r * c], wt * wb)); } } } }
    Ball(o.chunks(4).map(|c| { let at = |l: usize| c[l.min(c.len() - 1)]; (std::array::from_fn(|i| F4::set(std::array::from_fn(|l| at(l).0[i]))), F4::set(std::array::from_fn(|l| if l < c.len() { c[l].1 } else { 0. }))) }).collect(), n) } }
/// Momenta after absorbing subsets of legs (without q).
pub fn sums(l: &[V4]) -> Vec<V4> { (0..1usize << l.len()).map(|m| (0..l.len()).filter(|i| m >> i & 1 == 1).fold([0.; 4], |a, i| plus(&a, &l[i]))).collect() }
/// 2 W' (kappa units) for a list of leg sets with the same momenta: [without field eta, with eta]. reg - regulator multiplier, modes - mode numbers of each set: chain parts with the same modes are computed once. Four legs are always (p, -p, l, -l) with equal modes in pairs.
fn cut<T: Field>(ball: &Ball, a: Reg, reg: f64, mom: &[V4], legs: &[Vec<&M4>], modes: &[Vec<usize>], o: &mut [[f64; 2]]) {
    let ks = sums(mom); let n = ks.len(); let full = n - 1; let m = mom.len();
    // for each subset of legs s: the index of the distinct mode set of each set, its representative and the vertex
    let (id, rep): (Vec<Vec<usize>>, Vec<Vec<usize>>) = (0..n).map(|s| { let (mut seen, mut rep): (Vec<usize>, Vec<usize>) = (vec![], vec![]); let id = modes.iter().enumerate().map(|(j, v)| { let k = (0..m).filter(|i| s >> i & 1 == 1).fold(1, |k, i| 64 * k + v[i]); seen.iter().position(|x| *x == k).unwrap_or_else(|| { seen.push(k); rep.push(j); rep.len() - 1 }) }).collect(); (id, rep) }).unzip();
    let co: Vec<Vec<T::Co>> = (0..n).map(|s| rep[s].iter().map(|j| T::co(&(0..m).filter(|i| s >> i & 1 == 1).map(|i| (legs[*j][i], mom[i])).collect::<Vec<Leg>>())).collect()).collect();
    let mut k = vec![[F4::ZERO; 4]; n]; let mut g = vec![F4::ZERO; n]; let mut v: Vec<Vec<T::Wide>> = (0..n * n).map(|i| if i / n & i % n == 0 { vec![T::NIL; rep[i / n].len()] } else { vec![] }).collect(); let mut x: Vec<Vec<T::Wide>> = rep.iter().map(|r| vec![T::NIL; r.len()]).collect(); let mut y = x.clone(); let mut sum = vec![[F4::ZERO; 2]; o.len()];
    let half = T::MIRROR && m == 4; let size = |s: usize| s.count_ones(); let swap = |s: usize| (s & 5) << 1 | (s & 10) >> 1;
    // which vertices (legs b after r) are needed; with half - up to the middle of the chain
    let verts: Vec<(usize, usize)> = (1..n).flat_map(|b| subs(full ^ b).map(move |r| (b, r))).filter(|(b, r)| !half || *r == 0 || size(*r) == 1 && (size(*b) == 1 || size(*b) == 2 && { let l = full ^ b ^ r; l <= swap(*r) })).collect();
    for (q, w) in &ball.0 {
        for s in 0..n { k[s] = std::array::from_fn(|i| q[i] + ks[s][i]); if s > 0 && s < full && (!half || size(s) < 3) { let z = k[s].map(|k| k.get()); g[s] = F4::set(std::array::from_fn(|l| T::line(a, reg, (z[0][l] * z[0][l] + z[1][l] * z[1][l] + z[2][l] * z[2][l] + z[3][l] * z[3][l]).max(1e-24)).g)); } }
        let z = q.map(|k| k.get()); let l: [Line; 4] = std::array::from_fn(|l| T::line(a, reg, z[0][l] * z[0][l] + z[1][l] * z[1][l] + z[2][l] * z[2][l] + z[3][l] * z[3][l])); let rate = [0, 1].map(|e| *w * F4::set(std::array::from_fn(|i| l[i].v[e])));
        for (b, r) in &verts { for (o, c) in v[b * n + r].iter_mut().zip(&co[*b]) { *o = T::vert4(c, &k[*r], &k[r | b]); } }
        for s in 1..full { if half && size(s) > 2 { continue; } for u in 0..rep[s].len() { let j = rep[s][u]; let mut t = v[s * n][u]; let mut b = (s - 1) & s; while b != 0 { let r = s ^ b; T::acc4(&v[b * n + r][id[b][j]], &x[r][id[r][j]], &mut t); b = (b - 1) & s; } y[s][u] = t; x[s][u] = T::pass4(&k[s], g[s], &t); } }
        for (j, o) in sum.iter_mut().enumerate() { let mut t = T::close(&v[full * n][id[full][j]], q);
            if !half { let mut b = (full - 1) & full; while b != 0 { let r = full ^ b; t += T::trace(&v[b * n + r][id[b][j]], &x[r][id[r][j]], q); b = (b - 1) & full; } }
            else { // the chain tail after subset s is the transposed beginning with reversed momenta, that is, x at swap. Reflection maps (tail l, beginning r) into (swap r, swap l), so one of such pairs is taken
                let back = |l: usize| &x[swap(l)][id[swap(l)][j]]; for s in 1..full { match size(s) { 2 => t += T::meet(back(full ^ s), &y[s][id[s][j]]), 3 => { let u = T::meet(back(full ^ s), &v[s * n][id[s][j]]); t += u + u; } _ => {} } }
                for r in [1, 2, 4, 8] { for l in [1, 2, 4, 8] { if l == r || l > swap(r) { continue; } let b = full ^ l ^ r; let mut p = T::NIL; T::acc4(&v[b * n + r][id[b][j]], &x[r][id[r][j]], &mut p); let u = T::meet(back(l), &p); t += if l == swap(r) { u } else { u + u }; } } }
            for e in 0..2 { o[e] = rate[e].madd(t, o[e]); } }
    }
    for (o, s) in o.iter_mut().zip(&sum) { for e in 0..2 { o[e] += s[e].total(); } }
}
/// L of a field [spin 2, scalar][without eta, with eta] at momentum p; reg - regulator multiplier.
pub fn pair<T: Field>(ball: &Ball, a: Reg, reg: f64, p: f64) -> [[f64; 2]; 2] {
    let ms = modes([0., 1.]); let (k, m) = ([0., 0., 0., p], [0., 0., 0., -p]); let co: Vec<Vec<&M4>> = ms.iter().map(|h| vec![h, h]).collect(); let mut o = [[0.; 2]; 6]; cut::<T>(ball, a, reg, &[k, m], &co, &(0..6).map(|i| vec![i; 2]).collect::<Vec<_>>(), &mut o); [[0, 1].map(|e| MIX[T::F] * o[..5].iter().map(|o| o[e]).sum::<f64>() / 5.), o[5].map(|x| MIX[T::F] * x)]
}
/// Graviton vertices of three and four h.
pub struct Links { pub one: Parts, pub two: Parts }
impl Links { pub fn new() -> Links { Links { one: Parts::one(0.), two: Parts::two(0.) } } }
/// Geometry of one point: external momentum p along axis 3, l = r (sin t, cos t) in the plane of axes 2 and 3.
pub struct Spot { pub p: V4, pub l: V4, pub k: V4, pub z: f64, pub z1: f64, pub inn: [M4; 6], pub out: [M4; 6], pub ext: [M4; 6] }
pub fn neg(v: &V4) -> V4 { v.map(|x| -x) }
impl Spot { pub fn new(p: f64, r: f64, t: f64) -> Spot { let (s, c) = t.sin_cos(); let l = [0., 0., r * s, r * c]; let k = [0., 0., l[2], l[3] + p]; let z1 = dot(&k, &k); let n1 = z1.sqrt(); Spot { p: [0., 0., 0., p], l, k, z: r * r, z1, inn: modes([s, c]), out: modes([k[2] / n1, k[3] / n1]), ext: modes([0., 1.]) } } }
/// Triples (external, out, in) with a nonzero vertex.
pub fn triples() -> Vec<[usize; 3]> { let mut o = vec![]; for w in 0..6 { for a in 0..6 { for b in 0..6 { if ODD[w] ^ ODD[a] ^ ODD[b] == 0 { o.push([w, a, b]); } } } } o }
impl Links {
    pub fn three(&self, s: &State, x: &Spot, t: &[[usize; 3]]) -> Vec<f64> { let mut d = vec![]; diffs(&|z| s.cd(z), &[dot(&x.p, &x.p), x.z, x.z1], &self.one.list, &mut d); let zero = [0.; 16]; t.iter().map(|[w, a, b]| { let mut c = vec![0.; self.one.len()]; self.one.act(&[x.p, [0.; 4], neg(&x.k), x.l], &[x.ext[*w], zero, x.out[*a], x.inn[*b]], &mut c, 1.); dn(&c, s.link(), 0., &d) }).collect() }
}
/// Field kinetic term and vertex h - field - field at constant h from the loop with a graviton at one point l: [share of kinetic term, share of vertex], multiplier 1 / K inside. Only one-particle irreducible pieces.
fn norms<T: Field>(ln: &Links, s: &State, r: f64, t: f64) -> [f64; 2] {
    let x = Spot::new(0., r, t); let k = s.den(x.z); let of = |i: usize| k[(i == 5) as usize]; let e = 1e-3; let q = [0., 0., 0., e]; let (l, m) = (x.l, neg(&x.l)); let run = |legs: &[Leg], skip: usize| -> f64 { let c = T::full(legs); let c: Vec<&T::Co> = c.iter().collect(); let ks: Vec<V4> = sums(&legs.iter().map(|l| l.1).collect::<Vec<_>>()).iter().map(|k| plus(&q, k)).collect(); let g: Vec<f64> = ks.iter().map(|k| T::line(s.a, 1., dot(k, k)).g).collect(); T::ratio(&forward::<T>(&c, &ks, &g, skip), e) };
    let h = &x.ext[5]; let zero = [0.; 4]; let tree = T::ratio(&T::vert(&T::co(&[(h, zero)]), &q, &q), e); let list: Vec<[usize; 3]> = triples().into_iter().filter(|t| t[0] == 5).collect(); let s3 = ln.three(s, &x, &list);
    let c: f64 = (0..6).map(|i| run(&[(&x.inn[i], l), (&x.inn[i], m)], 0) / of(i)).sum(); let mut v: f64 = (0..6).map(|i| run(&[(h, zero), (&x.inn[i], l), (&x.inn[i], m)], 1 << 1 | 1 << 6) / of(i)).sum(); for ([_, a, b], s3) in list.iter().zip(&s3) { v -= 2. * s3 * run(&[(&x.inn[*b], l), (&x.out[*a], m)], 0) / (of(*a) * of(*b)); } [c, v / tree]
}
/// Normalizations norms summed over the angle, for rings |l| - the same at all external momenta: [ring][field][kinetic term, vertex - kinetic term]. The scalar is always there: h is normalized by its vertex.
pub struct Norms(std::collections::HashMap<u64, [[f64; 2]; 3]>);
impl Norms { pub fn new(ln: &Links, s: &State, sl: &[&Slice], on: [bool; 3], nt: usize) -> Norms {
    let mut r: Vec<f64> = sl.iter().flat_map(|s| s.rings.iter().map(|r| r.0)).collect(); r.sort_by(f64::total_cmp); r.dedup(); let g = Grid { nr: 1, na: 12, top: 0. };
    let v = par(r.len(), nt, |i| { let mut o = [[0.; 2]; 3]; for (t, wt) in g.angles() { for f in 0..3 { if f > 0 && !on[f] { continue; } let n = match f { 0 => norms::<Scalar>(ln, s, r[i], t), 1 => norms::<Weyl>(ln, s, r[i], t), _ => norms::<Vector>(ln, s, r[i], t) }; o[f][0] += wt * n[0]; o[f][1] += wt * (n[1] - n[0]); } } o }); Norms(r.iter().map(|r| r.to_bits()).zip(v).collect()) } }
/// Grid in the graviton momentum: points per segment and in the angle, top.
#[derive(Clone, Copy, Debug)]
pub struct Grid { pub nr: usize, pub na: usize, pub top: f64 }
impl Grid { /// The top of the fluct grid is a segment boundary: up to it fluct itself computes the leg rate.
    pub fn radii(&self) -> Vec<(f64, f64)> { let mut e = vec![0., 0.3, 0.6, 0.9, 1.3, 1.8, 2.5, 3.5, FAR]; while e[e.len() - 1] * 1.6 < self.top { e.push(e[e.len() - 1] * 1.5); } e.push(self.top); e.windows(2).flat_map(|w| gl(self.nr, w[0], w[1])).collect() }
    pub fn angles(&self) -> Vec<(f64, f64)> { (1..=self.na).map(|i| { let t = PI * i as f64 / (self.na + 1) as f64; (t, 2. / (self.na + 1) as f64 * t.sin().powi(2)) }).collect() } }
/// Shares without field eta and with eta of scalar, Weyl, vector.
pub type Etas = [f64; 4];
pub fn blend(v: &Etas, e: &[f64; 3]) -> f64 { v[0] + v[1] * e[0] + v[2] * e[1] + v[3] * e[2] }
/// Point of the graviton loop: measure weight, |l|^2, |l + p|^2, |l - p|^2; four h [external: spin 2, scalar][internal], three h - by the list triples; coefficients of the graviton vertices. Does not depend on the graviton state.
pub struct Node { pub w: f64, pub ring: usize, pub z: [f64; 3], pub four: [[Etas; 2]; 2], pub three: Vec<Etas>, pub a: Vec<f64>, pub b: Vec<f64> }
/// Everything at one external p: own - L of the fields [field][spin 2, scalar][without eta, with eta], ans - response to the field normalization, likewise.
pub struct Slice { pub p: f64, own: [[[f64; 2]; 2]; 3], ans: [[[f64; 2]; 2]; 3], rings: Vec<(f64, f64)>, legs: Vec<[Etas; 2]>, t: Vec<Node>, /** leg points beyond the top of the fluct grid with a sharp boundary and the rate there; empty - these legs are taken from t */ tail: Vec<Node>, last: Vec<[Etas; 2]> }
/// Add the loops of one field to a point.
pub fn matter<T: Field>(ball: &Ball, a: Reg, x: &Spot, list: &[[usize; 3]], o: &mut Node) {
    let mix = 0.5 * MIX[T::F]; let mom = [x.p, neg(&x.p), x.l, neg(&x.l)]; let co: Vec<Vec<&M4>> = (0..36).map(|j| vec![&x.ext[j / 6], &x.ext[j / 6], &x.inn[j % 6], &x.inn[j % 6]]).collect(); let mut v = vec![[0.; 2]; 36]; cut::<T>(ball, a, 1., &mom, &co, &(0..36).map(|j| vec![j / 6, j / 6, j % 6, j % 6]).collect::<Vec<_>>(), &mut v);
    for (j, v) in v.iter().enumerate() { let (e, c) = if j / 6 < 5 { (0, 0.2) } else { (1, 1.) }; let o = &mut o.four[e][(j % 6 == 5) as usize]; o[0] += mix * c * v[0]; o[1 + T::F] += mix * c * v[1]; }
    third::<T>(ball, a, x, list, &mut o.three);
}
/// Matter loop with two h [spin 2, scalar] at momentum p.
pub fn two(s: &State, ball: &Ball, on: [bool; 3], e: &[f64; 3], p: f64) -> [f64; 2] { let v = owns(ball, s.a, 1., p); [0, 1].map(|m| (0..3).filter(|f| on[*f]).map(|f| v[f][m][0] + e[f] * v[f][m][1]).sum()) }
/// Rate W3' - S3[m] along the ray: momenta (t p, t l); answer [t][index in list].
fn along(ln: &Links, s: &State, m: &State, (p, r, th): (f64, f64, f64), ts: &[f64], ball: &Ball, on: [bool; 3], e: &[f64; 3], list: &[[usize; 3]]) -> Vec<Vec<f64>> { ts.iter().map(|t| { let x = Spot::new(t * p, t * r, th); let mut v = vec![[0.; 4]; list.len()]; if on[0] { third::<Scalar>(ball, s.a, &x, list, &mut v); } if on[1] { third::<Weyl>(ball, s.a, &x, list, &mut v); } if on[2] { third::<Vector>(ball, s.a, &x, list, &mut v); } let b = ln.three(m, &x, list); v.iter().zip(&b).map(|(v, b)| blend(v, e) - b).collect() }).collect() }
/// Correction to the three-h vertex from the matter triangle: [1, p^2, rest]; W3' = (a - d/dln t) V3, a = 4 - 3 eta_h / 2. The terms of order p^4 in the difference break the symmetry and are returned separately, without division by the small a - 4. Values - by the list list.
pub fn delta3(ln: &Links, s: &State, m: &State, at: (f64, f64, f64), a: f64, ball: &Ball, on: [bool; 3], e: &[f64; 3], list: &[[usize; 3]]) -> Vec<[f64; 4]> {
    let big = at.0.max(at.1); let lo = (0.5 / big).min(1.); const N: usize = 6; let near: Vec<f64> = (1..=N).map(|i| lo * (i as f64 / N as f64).sqrt()).collect(); let far: Vec<(f64, f64)> = if lo < 1. { let u = (1. / lo).ln(); let parts = (u / 1.2).ceil() as usize; (0..parts).flat_map(|i| gl(5, lo.ln() + u * i as f64 / parts as f64, lo.ln() + u * (i + 1) as f64 / parts as f64)).collect() } else { vec![] };
    let ts: Vec<f64> = near.iter().copied().chain(far.iter().map(|x| x.0.exp())).collect(); let v = along(ln, s, m, at, &ts, ball, on, e, list); let x: Vec<f64> = near.iter().map(|t| (t / lo).powi(2)).collect();
    (0..list.len()).map(|h| { let y: Vec<f64> = (0..N).map(|i| v[i][h]).collect(); let c = crate::ratio::through(&x, &y); let c: Vec<f64> = c.iter().enumerate().map(|(n, c)| c / lo.powi(2 * n as i32)).collect(); let mut rest = -(3..N).map(|n| c[n] * lo.powf(2. * n as f64 - a) / (2. * n as f64 - a)).sum::<f64>(); for (i, (u, w)) in far.iter().enumerate() { let t = u.exp(); rest -= w * t.powf(-a) * (v[N + i][h] - c[0] - c[1] * t * t - c[2] * t.powi(4)); } [c[0] / a, c[1] / (a - 2.), rest, c[2]] }).collect()
}
/// Sum over l with weight 4 S3 / (K K1) per vertex: [external: spin 2, scalar][S3; delta: constant, p^2, rest, p^4 (rate)]. legs - with the "legs" weight: also y / K.
pub fn triangles(ln: &Links, s: &State, m: &State, p: f64, g: Grid, ball: &Ball, on: [bool; 3], e: &[f64; 3], a: f64, nt: usize) -> [[f64; 5]; 2] {
    let list = triples(); let mut at = vec![]; for (r, wr) in g.radii() { for (t, wt) in g.angles() { let w = wr * wt * 2. * r.powi(3) / (8. * PI * PI); if p <= 1. { at.push((r, t, w)); } else { let (x, y) = (r * t.sin(), r * t.cos() + p); let k = x.hypot(y); let f = k.powi(4) / (r.powi(4) + k.powi(4)); at.push((r, t, w * f)); at.push((k, x.atan2(-y), w * f)); } } }
    let part = par(at.len(), nt, |j| { let (r, t, w) = at[j]; let x = Spot::new(p, r, t); let v3 = ln.three(s, &x, &list); let (k, k1) = (s.den(x.z), s.den(x.z1)); let y = two(s, ball, on, e, r); let d = delta3(ln, s, m, (p, r, t), a, ball, on, e, &list);
        let mut o = [[0.; 5]; 2]; for (h, [q, i, n]) in list.iter().enumerate() { let (c, q) = if *q < 5 { (0.2, 0) } else { (1., 1) }; let n = (*n == 5) as usize; let g = w * c * 4. * v3[h] / (k[n] * k1[(*i == 5) as usize]) * y[n] / k[n]; o[q][0] += g * v3[h]; for u in 0..4 { o[q][1 + u] += g * d[h][u]; } } o });
    part.iter().fold([[0.; 5]; 2], |o, x| std::array::from_fn(|i| std::array::from_fn(|j| o[i][j] + x[i][j])))
}
/// Add the triangle of one field.
pub fn third<T: Field>(ball: &Ball, a: Reg, x: &Spot, list: &[[usize; 3]], o: &mut [Etas]) { let mix = 0.5 * MIX[T::F]; let mom = [x.p, x.l, neg(&x.k)]; let co: Vec<Vec<&M4>> = list.iter().map(|[w, a, b]| vec![&x.ext[*w], &x.inn[*b], &x.out[*a]]).collect(); let mut v = vec![[0.; 2]; list.len()]; cut::<T>(ball, a, 1., &mom, &co, &list.iter().map(|[w, a, b]| vec![*w, *b, *a]).collect::<Vec<_>>(), &mut v); for (o, v) in o.iter_mut().zip(&v) { o[0] += mix * v[0]; o[1 + T::F] += mix * v[1]; } }
/// Point with graviton vertices, without matter loops.
pub fn blank(ln: &Links, x: &Spot, ring: usize, w: f64, list: &[[usize; 3]]) -> Node {
    let far = plus(&x.p, &neg(&x.l)); let (n1, n2) = (ln.one.len(), ln.two.len()); let mut o = Node { w, ring, z: [x.z, x.z1, dot(&far, &far)], four: Default::default(), three: vec![[0.; 4]; list.len()], a: vec![0.; n1 * list.len()], b: vec![0.; 4 * n2] }; let zero = [0.; 16];
    ln.one.many(&[x.p, [0.; 4], neg(&x.k), x.l], &list.iter().map(|[w, a, b]| [&x.ext[*w], &zero, &x.out[*a], &x.inn[*b]]).collect::<Vec<_>>(), &mut o.a, 1.);
    let mut four = vec![0.; 36 * n2]; ln.two.many(&[x.p, neg(&x.p), neg(&x.l), x.l], &(0..36).map(|n| { let (h, i) = (&x.ext[n / 6], &x.inn[n % 6]); [h, h, i, i] }).collect::<Vec<_>>(), &mut four, 1.); for (n, c) in four.chunks(n2).enumerate() { let (j, t) = (2 * (n / 6 == 5) as usize + (n % 6 == 5) as usize, if n < 30 { 0.2 } else { 1. }); for (o, c) in o.b[j * n2..].iter_mut().zip(c) { *o += t * c; } } o
}
/// Version of the table files: raise on any edit of the matter vertices (field.rs) or of the order of numbers.
const VERSION: u32 = 2;
fn name(dir: &str, key: &str) -> String { let mut h = 0xcbf29ce484222325u64; for b in format!("{VERSION} {key}").bytes() { h = (h ^ b as u64).wrapping_mul(0x100000001b3); } format!("{dir}/inner_{h:016x}.bin") }
fn load(dir: &str, key: &str) -> Option<Vec<f64>> { if dir.is_empty() { return None; } let v = std::fs::read(name(dir, key)).ok()?; let n = u64::from_le_bytes(v.get(..8)?.try_into().ok()?) as usize; if v.len() != 8 * (n + 2) { return None; } let o: Vec<f64> = v[8..8 * (n + 1)].chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect(); (v[8 * (n + 1)..] == mark(&o).to_le_bytes()).then_some(o) }
/// Checksum of the table.
fn mark(v: &[f64]) -> u64 { v.iter().fold(0xcbf29ce484222325, |h, x| (h ^ x.to_bits()).wrapping_mul(0x100000001b3).rotate_left(23)) }
fn save(dir: &str, key: &str, v: &[f64]) { if dir.is_empty() { return; } let f = name(dir, key); let mut o = Vec::with_capacity(8 * v.len() + 8); o.extend((v.len() as u64).to_le_bytes()); for x in v { o.extend(x.to_le_bytes()); } o.extend(mark(v).to_le_bytes()); let tmp = format!("{f}.{}", std::process::id()); if std::fs::write(&tmp, &o).is_ok() { let _ = std::fs::rename(&tmp, &f); } }
fn etas(v: [[[f64; 2]; 2]; 3]) -> [Etas; 2] { [0, 1].map(|e| [v.iter().map(|v| v[e][0]).sum(), v[0][e][1], v[1][e][1], v[2][e][1]]) }
fn owns(ball: &Ball, a: Reg, cut: f64, p: f64) -> [[[f64; 2]; 2]; 3] { [pair::<Scalar>(ball, a, cut, p), pair::<Weyl>(ball, a, cut, p), pair::<Vector>(ball, a, cut, p)] }
/// Leg points beyond the top of the fluct grid at 1 < p <= 3.5: there the point pairs smear the boundary |l| = FAR, and the propagator at l + p ~ 0 is inside it. There are more points in the angle than for g: they have no matter loops.
fn tail(p: f64, g: Grid) -> Vec<(usize, f64, f64, f64)> { if !(p > 1. && p <= 3.5) { return vec![]; } let a = Grid { na: 2 * g.na, ..g }.angles(); g.radii().iter().enumerate().filter(|(_, r)| r.0 > FAR).flat_map(|(i, (r, wr))| a.iter().map(move |(t, wt)| (i, *r, *t, wr * wt * 2. * r.powi(3) / (8. * PI * PI)))).collect() }
fn nodes(ln: &Links, p: f64, at: &[(usize, f64, f64, f64)], list: &[[usize; 3]], nt: usize) -> Vec<Node> { par(at.len(), nt, |j| { let (ring, r, t, w) = at[j]; blank(ln, &Spot::new(p, r, t), ring, w, list) }) }
/// Fields that enter the calculation (for timing and checks).
pub const ALL: [bool; 3] = [true; 3];
impl Slice {
    /// At p > 1 the region is split equally between l near zero and near -p: the point l and its pair -(l + p) are taken with the same weight (l + p)^4 / (l^4 + (l + p)^4).
    pub fn new(ln: &Links, a: Reg, p: f64, g: Grid, ball: &Ball, on: [bool; 3], nt: usize, dir: &str) -> Slice {
        let g = Grid { top: g.top.max(6. * p), ..g }; let rings = g.radii(); let list = triples(); let mut at = vec![]; for (i, (r, wr)) in rings.iter().enumerate() { for (t, wt) in g.angles() { let w = wr * wt * 2. * r.powi(3) / (8. * PI * PI); if p <= 1. { at.push((i, *r, t, w)); } else { let (x, y) = (r * t.sin(), r * t.cos() + p); let k = x.hypot(y); let f = k.powi(4) / (r.powi(4) + k.powi(4)); at.push((i, *r, t, w * f)); at.push((i, k, (x).atan2(-y), w * f)); } } }
        let key = format!("{:?} {p} {g:?} {:?} {on:?}", a, ball.1); let far = tail(p, g); if let Some(v) = load(dir, &key) { return Slice::back(ln, p, rings, &at, &far, &list, v, nt); }
        let t = par(at.len(), nt, |j| { let (ring, r, t, w) = at[j]; let x = Spot::new(p, r, t); let mut o = blank(ln, &x, ring, w, &list);
            if on[0] { matter::<Scalar>(ball, a, &x, &list, &mut o); } if on[1] { matter::<Weyl>(ball, a, &x, &list, &mut o); } if on[2] { matter::<Vector>(ball, a, &x, &list, &mut o); } o });
        // the leg rate is needed at the paired points too, where |l| is its own: the integral over the field with two h is cheap
        let speed = |r: f64| { let mut v = owns(ball, a, 1., r); for f in 0..3 { if !on[f] { v[f] = Default::default(); } } etas(v) }; let legs = par(t.len(), nt, |j| speed(t[j].z[0].sqrt())); let last = par(rings.len(), nt, |i| if far.is_empty() || rings[i].0 < FAR { Default::default() } else { speed(rings[i].0) }); let h = 1e-3; let (x, y) = (owns(ball, a, 1. - h, p), owns(ball, a, 1. + h, p)); let ans = std::array::from_fn(|f| std::array::from_fn(|e| std::array::from_fn(|k| (x[f][e][k] - y[f][e][k]) / (2. * h)))); let o = Slice { p, own: owns(ball, a, 1., p), ans, tail: nodes(ln, p, &far, &list, nt), last, rings, legs, t }; save(dir, &key, &o.flat()); o
    }
    /// Everything that costs time: matter loops; the geometry of the graviton vertices is assembled again.
    fn flat(&self) -> Vec<f64> { let mut o: Vec<f64> = self.own.iter().chain(&self.ans).flatten().flatten().copied().collect(); for (n, l) in self.t.iter().zip(&self.legs) { o.extend(l.iter().flatten()); o.extend(n.four.iter().flatten().flatten()); o.extend(n.three.iter().flatten()); } o.extend(self.last.iter().flatten().flatten()); o }
    fn back(ln: &Links, p: f64, rings: Vec<(f64, f64)>, at: &[(usize, f64, f64, f64)], far: &[(usize, f64, f64, f64)], list: &[[usize; 3]], v: Vec<f64>, nt: usize) -> Slice {
        let part = |i: usize| -> [[[f64; 2]; 2]; 3] { std::array::from_fn(|f| std::array::from_fn(|e| std::array::from_fn(|k| v[i + 4 * f + 2 * e + k]))) }; let four = |v: &[f64]| -> Etas { v[..4].try_into().unwrap() }; let row = 24 + 4 * list.len(); let end = 24 + row * at.len(); assert!(v.len() == end + 8 * rings.len(), "table file from a different grid"); let v2 = &v[24..];
        let t = par(at.len(), nt, |j| { let (ring, r, t, w) = at[j]; let v = &v2[j * row..(j + 1) * row]; let mut o = blank(ln, &Spot::new(p, r, t), ring, w, list); for k in 0..4 { o.four[k / 2][k % 2] = four(&v[8 + 4 * k..]); } for (o, v) in o.three.iter_mut().zip(v[24..].chunks(4)) { *o = four(v); } o }); let legs = (0..at.len()).map(|j| [four(&v2[j * row..]), four(&v2[j * row + 4..])]).collect(); let last = v[end..].chunks(8).map(|v| [four(v), four(&v[4..])]).collect(); Slice { p, own: part(0), ans: part(12), tail: nodes(ln, p, far, list, nt), last, rings, legs, t }
    }
    /// Contribution [ring][legs up to the top of the fluct grid, legs beyond it, four h, three h, subtraction][spin 2, scalar] at state s and field eta e.
    pub fn at(&self, ln: &Links, s: &State, e: &[f64; 3], on: [bool; 3], nm: &Norms) -> Vec<[[f64; 2]; 5]> {
        let list = triples(); let (n1, n2) = (ln.one.len(), ln.two.len()); let zp = self.p * self.p; let mut o = vec![[[0.; 2]; 5]; self.rings.len()]; let cd = |z: f64| s.cd(z); let mut d = vec![];
        let near = !self.tail.is_empty(); let all = self.t.iter().zip(&self.legs).map(|(n, l)| (n, l, false)).chain(self.tail.iter().map(|n| (n, &self.last[n.ring], true)));
        for (n, l, tail) in all { let o = &mut o[n.ring]; let (k, k1) = (s.den(n.z[0]), s.den(n.z[1])); let y = [blend(&l[0], e), blend(&l[1], e)]; let mut legs = [0.; 2];
            diffs(&cd, &[zp, n.z[0], 0., n.z[2], n.z[1]], &ln.two.list, &mut d); for w in 0..2 { for i in 0..2 { let j = 2 * w + i; legs[w] -= n.w * y[i] / (k[i] * k[i]) * dn(&n.b[j * n2..(j + 1) * n2], s.link(), 0., &d); if !tail { o[2][w] += n.w * blend(&n.four[w][i], e) / k[i]; } } }
            diffs(&cd, &[zp, n.z[0], n.z[1]], &ln.one.list, &mut d); for (h, ([w, a, b], c)) in list.iter().zip(n.a.chunks(n1)).enumerate() { let s3 = dn(c, s.link(), 0., &d); let (m, c) = if *w < 5 { (0, 0.2) } else { (1, 1.) }; let (i, j) = ((*b == 5) as usize, (*a == 5) as usize); let g = n.w * c * 4. * s3 / (k[i] * k1[j]); legs[m] += g * s3 * y[i] / k[i]; if !tail { o[3][m] -= g * blend(&n.three[h], e); } }
            // with a separate tail all legs from t go into the first part, and the tail is subtracted from it
            let far = tail || !near && n.z[0] > FAR * FAR; for m in 0..2 { o[far as usize][m] += legs[m]; if tail { o[0][m] -= legs[m]; } } }
        for (o, (r, wr)) in o.iter_mut().zip(&self.rings) { let n = &nm.0[&r.to_bits()]; let w = 0.5 * wr * 2. * r.powi(3) / (8. * PI * PI); for f in 0..3 { if !on[f] { continue; } for m in 0..2 { let sum = |v: &[f64; 2]| v[0] + e[f] * v[1]; o[4][m] -= w * (n[f][0] * sum(&self.ans[f][m]) + 2. * n[0][1] * sum(&self.own[f][m])); } } } o
    }
    /// Matter loop with two h (as in fluct::matter): increment from the shift of field eta d in the regulators.
    pub fn matter(&self, d: &[f64; 3]) -> [f64; 2] { [0, 1].map(|m| (0..3).map(|f| d[f] * self.own[f][m][1]).sum()) }
    pub fn radius(&self, i: usize) -> f64 { self.rings[i].0 }
}
#[cfg(test)]
mod tests { use super::*;
    /// Matter loop with two h - the same as in fluct::matter, with the shares at field eta.
    #[test]
    fn older() { let a = Reg::gauss(1.); let z = [0.09, 1.7]; let t = fluct::matter::Table::to(&z, &MIX, false, 2).mix(a, 0.); let ball = Ball::new([10, 15, 12]); for (z, t) in z.iter().zip(&t) { let v = etas(owns(&ball, a, 1., z.sqrt())); for m in 0..2 { for k in 0..4 { println!("{z} {m} {k}: {:.6} {:.6}", v[m][k], t[k][m]); assert!((v[m][k] - t[k][m]).abs() < 2e-5, "{z} {m} {k}"); } } } }
    /// Increment from the shift of field eta - the same as in fluct::matter.
    #[test]
    fn shifted() { let a = Reg::gauss(1.); let z = [0.09, 1.7]; let d = [0.05, -0.08, 0.02]; let t = fluct::matter::Table::to(&z, &MIX, false, 2).mix(a, 0.); let ball = Ball::new([10, 16, 12]); for (z, t) in z.iter().zip(&t) { let s = Slice { p: z.sqrt(), own: owns(&ball, a, 1., z.sqrt()), ans: Default::default(), tail: vec![], last: vec![], legs: vec![], t: vec![], rings: vec![] }; let v = s.matter(&d); for m in 0..2 { let b: f64 = (0..3).map(|k| d[k] * t[1 + k][m]).sum(); assert!((v[m] - b).abs() < 5e-6 && b.abs() > 1e-4, "{z} {m}: {} {b}", v[m]); } } }
    fn small(p: f64, on: [bool; 3], top: f64, dir: &str) -> (Links, Slice) { let ln = Links::new(); let s = Slice::new(&ln, Reg::gauss(1.), p, Grid { nr: 1, na: 4, top }, &Ball::new([3, 6, 4]), on, 2, dir); (ln, s) }
    fn sum(ln: &Links, s: &Slice, on: [bool; 3]) -> Vec<[[f64; 2]; 5]> { let st = State::read(&crate::state::plain()); let e = [0.05, -0.03, -0.01]; s.at(ln, &st, &e, on, &Norms::new(ln, &st, &[s], on, 2)) }
    /// The table from disk is the same as the computed one, and different for a different grid.
    #[test]
    fn kept() { let dir = std::env::temp_dir().join(format!("inner_{}", std::process::id())); std::fs::create_dir_all(&dir).unwrap(); let d = dir.to_str().unwrap(); let on = [true, false, false]; for p in [0.4, 1.5] { let (ln, a) = small(p, on, 10., d); let files = || std::fs::read_dir(&dir).unwrap().count(); let n = files(); let (_, b) = small(p, on, 10., d); assert!(files() == n && n > 0); for (a, b) in sum(&ln, &a, on).iter().flatten().flatten().zip(sum(&ln, &b, on).iter().flatten().flatten()) { assert!(a == b); } small(p, on, 12., d); assert!(files() == n + 1); } std::fs::remove_dir_all(&dir).unwrap(); }
    /// Subtraction: the p-dependent part of the contribution per unit ln |l| at large |l| decays no slower than 1 / |l|, although each piece is large. This also checks the agreement of the vertices with three and four h.
    #[test]
    fn settles() { for f in 0..3 { let on = [0, 1, 2].map(|i| i == f); let part = |p: f64| { let (ln, s) = small(p, on, 40., ""); let v = sum(&ln, &s, on); s.rings.iter().zip(v).filter(|(r, _)| r.0 > 5.).map(|((r, w), v)| (*r, [0, 1].map(|m| (0..5).map(|k| v[k][m]).sum::<f64>() * r / w), v.iter().flatten().map(|x| x.abs()).fold(0., f64::max) * r / w)).collect::<Vec<_>>() }; let (a, b) = (part(0.9), part(0.1)); let d: Vec<(f64, f64, f64)> = a.iter().zip(&b).map(|(a, b)| (a.0, (0..2).map(|m| (a.1[m] - b.1[m]).abs()).fold(0., f64::max), a.2)).collect(); println!("field {f}: {d:.6?}"); let (x, y) = (d[0], d[d.len() - 1]); assert!(y.1 < 1.5 * x.1 * x.0 / y.0 && y.1 < 0.1 * y.2, "field {f}"); } }
    /// Momenta, field eta (large on purpose), top of |l| and the whole contribution [p][field][mode] by psicurv::direct::whole; recomputation - test whole_values.
    const PS: [f64; 2] = [0.4, 1.3]; const ETA: [f64; 3] = [0.5, -0.5, 0.4]; const TOP: f64 = 8.;
    const WHOLE: [[[f64; 2]; 3]; 2] = [[[-0.0001092, 0.0000095], [0.0031667, 0.0003013], [-0.0004837, -0.0006889]], [[-0.0021401, 0.0002459], [0.0315933, -0.0072511], [-0.0012228, -0.0011712]]];
    /// Reference numbers WHOLE. A minute and a half; run when editing WHOLE or psicurv::direct::whole. At nr = 4 the grid error is 2e-6 - above the tolerance.
    #[test]
    #[ignore]
    fn whole_values() { use psicurv::{direct::{finite::{Net, MIX}, whole, Verts}, own::Own}; let line = crate::state::plain(); let (o, a) = Own::read(&line); let w = o.wt; let ps = [o.point(a, w)]; let n = Net { nr: 7, na: 12, nu: 3, nb: 8 }; let v = Verts::new(); let (one, tree, part) = (whole::vertex(&v, &ps, TOP, n, 8), whole::bare(&ps, &[ETA], &PS), whole::close(&v, &ps, &[ETA], &PS, 4, TOP, n, 8));
        let got: [[[f64; 2]; 3]; 2] = std::array::from_fn(|at| std::array::from_fn(|f| std::array::from_fn(|m| MIX[f] * ((0..4).map(|k| part[0][at][m][k][f]).sum::<f64>() - 2. * one[0][0][1][0] * tree[0][at][0][m][f])))); println!("{got:.7?}"); for (a, b) in got.iter().flatten().flatten().zip(WHOLE.iter().flatten().flatten()) { assert!((a - b).abs() < 1e-6, "{a} {b}"); } }
    /// The whole contribution by fields against different code and a different form: whole integrates the field line last and does not know vertices with four h. The second momentum is above 1, where points are taken in pairs; the vector, the most expensive, is only there.
    #[test]
    fn other_code() { let (ln, st) = (Links::new(), State::read(&crate::state::plain())); for (p, need) in PS.iter().zip(&WHOLE) { for f in 0..3 { if *p < 1. && f == 2 { continue; } let on = [0, 1, 2].map(|i| i == f); let s = Slice::new(&ln, Reg::gauss(1.), *p, Grid { nr: 2, na: 8, top: TOP }, &Ball::new([3, 6, 4]), on, 2, ""); let v = s.at(&ln, &st, &ETA, on, &Norms::new(&ln, &st, &[&s], on, 2)); for m in 0..2 { let a: f64 = v.iter().map(|v| (0..5).map(|k| v[k][m]).sum::<f64>()).sum(); let b = need[f][m]; println!("p {p}, field {f}, mode {m}: {a:+.6} and {b:+.6}"); assert!((a - b).abs() < 1e-4 + 0.01 * b.abs(), "p {p}, field {f}, mode {m}: {a} {b}"); } } } }
    /// Legs beyond the top of the fluct grid at p > 1: separate points against three times denser ones.
    #[test]
    fn beyond() { let (ln, st) = (Links::new(), State::read(&crate::state::plain())); let ball = Ball::new([3, 6, 4]); let on = [true, false, false]; let run = |g: Grid| -> [f64; 2] { let list = triples(); let p = 1.6; let far = tail(p, g); let r = g.radii(); let last = r.iter().map(|r| { let v = pair::<Scalar>(&ball, Reg::gauss(1.), 1., r.0); let zero = Default::default(); etas([v, zero, zero]) }).collect(); let s = Slice { p, own: Default::default(), ans: Default::default(), tail: nodes(&ln, p, &far, &list, 2), last, legs: vec![], t: vec![], rings: r }; let v = s.at(&ln, &st, &[0.; 3], on, &Norms::new(&ln, &st, &[&s], on, 2)); [0, 1].map(|m| v.iter().map(|v| v[1][m]).sum()) }; let (a, b) = (run(Grid { nr: 3, na: 10, top: 12. }), run(Grid { nr: 6, na: 30, top: 12. })); println!("{a:?} {b:?}"); for m in 0..2 { assert!((a[m] - b[m]).abs() < 1e-3 * b[m].abs() && b[m].abs() > 1e-5); } }
}
