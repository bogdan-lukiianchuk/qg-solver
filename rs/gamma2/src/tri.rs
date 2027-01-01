//! The second diagram of the same order: the external graviton attaches to an internal graviton line.
//! First-order contribution in the remainder W3 = W - W2: Gamma = 1/2 Tr G[g] W3''[g]. Second variation in the background: 1/2 G W3'''' - G S''' G W3''' (W3'' = 0 on a flat background).
//! W3''' is transverse in each leg (Ward identity at W3'' = 0), so in the Landau limit the gauge part of S''' drops out and S''' is the variation of the invariant action.
//! Legs: 0 - external p (spin 2), 1 - l, 2 - l' = -p - l. Modes of the internal legs: spin 2 and scalar theta + rho omega; rho = 3(1 + b)/(3 - b): -3 at tr h = 0, 0 at b = -1.
use crate::{diag::*, geo::*, num::*, quick::*, spin::*, verts::{sum, sym}, vert::{chains, Plan}, w2::*};
/// Combinations of modes invariant under rotations around the plane (p, l): pairs (leg 1, leg 2) - spin 2 or scalar, and terms (weight, mode numbers).
/// Spin 2 modes: 0, 1 - (n e2), (n e3); 2, 3 - (e2 e3), (e2 e2 - e3 e3); 4 - longitudinal; scalar - 5.
pub fn invariants() -> Vec<([bool; 2], Vec<(f64, [usize; 3])>)> {
    let r = 0.5f64.sqrt(); let mut o = vec![([true, true], vec![(1., [4, 4, 4])])];
    for m in [[0, 1], [2, 3]] { for z in 0..3 { let f = |i: usize| { let mut a = [m[i]; 3]; a[z] = 4; a }; o.push(([true, true], vec![(r, f(0)), (r, f(1))])); } }
    for z in 0..3 { let f = |a: usize, b: usize, c: usize| { let mut o = [0; 3]; o[z] = c; o[(z + 1) % 3] = a; o[(z + 2) % 3] = b; o }; o.push(([true, true], vec![(0.5, f(0, 0, 3)), (-0.5, f(1, 1, 3)), (0.5, f(0, 1, 2)), (0.5, f(1, 0, 2))])); }
    for s in 1..3 { let t = 3 - s; let ty = if s == 1 { [false, true] } else { [true, false] }; let f = |i: usize| { let mut a = [i; 3]; a[s] = 5; a[t] = i; a }; o.push((ty, vec![(1., f(4))])); o.push((ty, vec![(r, f(0)), (r, f(1))])); o.push((ty, vec![(r, f(2)), (r, f(3))])); }
    o.push(([false, false], vec![(1., [4, 5, 5])])); o
}
/// Mode types of the invariants in order: spin 2 - true.
const TY: [[bool; 2]; 17] = { let mut t = [[true, true]; 17]; let mut i = 10; while i < 13 { t[i] = [false, true]; t[i + 3] = [true, false]; i += 1; } t[16] = [false, false]; t };
/// Amplitudes of one point (tau, angle): matter remainder and S''' geometry (sqrt g R, chains Ric f Ric and R f R) for each rho.
#[derive(Clone)]
pub struct Cell { pub tau: f64, pub tau2: f64, /** [field][invariant]: remainder W3''', p = 1 */ pub w: Vec<Vec<f64>>, /** [rho][invariant] */ pub s: Vec<Vec<Geo3>> }
#[derive(Clone)]
pub struct Geo3 { pub sr: f64, pub tt: Vec<f64>, pub rr: Vec<f64> }
fn modes(u: [f64; 2]) -> impl Fn(usize, f64) -> M4 { move |i, rho| { let r = 0.5f64.sqrt(); let (k, n, b, c): (V4, V4, V4, V4) = ([u[0], u[1], 0., 0.], [-u[1], u[0], 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]); let q = 2f64.sqrt(); let s = 6f64.sqrt().recip();
    match i { 0 => sum(&[(q, sym(&n, &b))]), 1 => sum(&[(q, sym(&n, &c))]), 2 => sum(&[(q, sym(&b, &c))]), 3 => sum(&[(r, sym(&b, &b)), (-r, sym(&c, &c))]), 4 => sum(&[(2. * s, sym(&n, &n)), (-s, sym(&b, &b)), (-s, sym(&c, &c))]), _ => sum(&[(1., sym(&n, &n)), (1., sym(&b, &b)), (1., sym(&c, &c)), (rho, sym(&k, &k))]) } } }
/// Leg momenta, invariant terms and polarizations at rho = 0.
pub fn combos3(tau: f64, t: f64) -> ([R2; 3], Vec<Combo>, Vec<[M4; 3]>) {
    let l = [tau.sqrt() * t.cos(), tau.sqrt() * t.sin()]; let m = [-1. - l[0], -l[1]]; let un = |a: R2| { let r = a[0].hypot(a[1]); [a[0] / r, a[1] / r] }; let md = [modes([1., 0.]), modes(un(l)), modes(un(m))]; let mut cs = vec![]; let mut hs = vec![];
    for (n, (_, v)) in invariants().iter().enumerate() { for (c, i) in v { cs.push(Combo { ch: n, w: *c, pol: [i[0] as u8, i[1] as u8, i[2] as u8, 0] }); hs.push(std::array::from_fn(|j| md[j](i[j], 0.))); } } ([[1., 0.], l, m], cs, hs)
}
pub fn cell(tau: f64, t: f64, rhos: &[f64], nf: usize, plan: &Plan, w2: &W2, fs: &[Field]) -> Cell {
    let l = [tau.sqrt() * t.cos(), tau.sqrt() * t.sin()]; let m = [-1. - l[0], -l[1]]; let k: [R2; 3] = [[1., 0.], l, m]; let len = |a: R2| a[0].hypot(a[1]); let un = |a: R2| [a[0] / len(a), a[1] / len(a)];
    let md = [modes([1., 0.]), modes(un(l)), modes(un(m))]; let inv = invariants(); let k4 = [[1., 0., 0., 0.], [l[0], l[1], 0., 0.], [m[0], m[1], 0., 0.], [0.; 4]];
    let pol = |i: &[usize; 3], rho: f64| -> [M4; 3] { std::array::from_fn(|j| md[j](i[j], rho)) };
    let mut cs = vec![]; let mut prep = vec![]; for (n, (_, v)) in inv.iter().enumerate() { for (c, i) in v { cs.push(Combo { ch: n, w: *c, pol: [i[0] as u8, i[1] as u8, i[2] as u8, 0] }); prep.push(Prep::new(&k, &pol(i, 0.))); } }
    let mut full = vec![0.; fs.len() * inv.len()]; let (q, r) = crate::kernel::rules(nf); if !fs.is_empty() { for t in all(&prep, fs, &cs, inv.len(), &k) { t.fast(q, r, 0., &mut full); } }
    let mut w: Vec<Vec<f64>> = full.chunks(inv.len()).map(|c| c.to_vec()).collect();
    for (c, p) in cs.iter().zip(&prep) { let x = w2.geo(&p.g, 0.).0; for (w, f) in w.iter_mut().zip(fs) { let s = f.w2(); for j in 0..4 { w[c.ch] -= c.w * s[j] * x[j]; } } }
    // the geometry depends on rho only if there is a scalar among the modes; for prep rho = 0
    let n = plan.list.len(); let one = |g: &Geo| { let (mut rr, mut tt) = (vec![0.; n], vec![0.; n]); chains(g, plan, &mut rr, &mut tt); Geo3 { sr: g.sr[7], tt, rr } }; let base: Vec<Geo3> = prep.iter().map(|p| one(&p.g)).collect(); let terms: Vec<&(f64, [usize; 3])> = inv.iter().flat_map(|x| &x.1).collect();
    let s = rhos.iter().map(|rho| { let mut o = vec![Geo3 { sr: 0., tt: vec![0.; n], rr: vec![0.; n] }; inv.len()];
        for ((c, (w, i)), b) in cs.iter().zip(terms.iter().map(|t| (t.0, &t.1))).zip(&base) { let new; let b = if *rho != 0. && i.contains(&5) { let mut g = Geo::new(k4, false); for (j, h) in pol(i, *rho).iter().enumerate() { g.set(j, h); } for s in 1..8 { g.fill(s); } new = one(&g); &new } else { b };
            let o = &mut o[c.ch]; o.sr += w * b.sr; for a in 0..n { o.tt[a] += w * b.tt[a]; o.rr[a] += w * b.rr[a]; } } o }).collect();
    Cell { tau, tau2: m[0] * m[0] + m[1] * m[1], w, s }
}
pub fn plan() -> Plan { Plan::full(7) }
/// Functions C and D of the descent at complex p^2, M = 1.
pub trait Fun: Sync { fn d(&self, x: C) -> C; fn c(&self, x: C) -> C; fn dc(&self, x: C) -> (C, C) { (self.d(x), self.c(x)) } }
/// GR: D = C = 0, or constants.
pub struct Const(pub f64, pub f64);
impl Fun for Const { fn d(&self, _: C) -> C { self.0.into() } fn c(&self, _: C) -> C { self.1.into() } }
/// Inverse propagators: spin 2 and scalar (mode theta + rho omega, independent of rho).
pub fn kt(f: &dyn Fun, x: C) -> C { x * (ONE + x * f.d(x) * 2.) * 0.25 }
pub fn ks(f: &dyn Fun, x: C) -> C { x * (ONE + x * f.c(x) * 6.) * -1.5 }
/// Sum over invariants of S''' W3'''/(K K') at external p^2 = x, averaged over the five polarizations, for each field; ir - number of rho.
pub fn sum3(cl: &Cell, f: &dyn Fun, x: C, ir: usize, plan: &Plan) -> Vec<C> {
    let z = [ONE.re, cl.tau, cl.tau2]; let lev = |s: usize| match s { 1 => 0, 2 => 1, 3 => 2, _ => unreachable!("{s}") };
    let val = |z: f64| -> [C; 2] { let y = x * z; let (d, c) = (f.d(y), f.c(y)); [d, d * (-1. / 3.) - c * 0.5] }; let v = z.map(val);
    let dd = |i: usize, j: usize| -> [C; 2] { let (a, b) = (z[i], z[j]); if (a - b).abs() < 2e-3 * (a + b) { let m = 0.5 * (a + b); let h = 2e-3 * m; let (p, q) = (val(m + h), val(m - h)); std::array::from_fn(|i| (p[i] - q[i]) * (0.5 / h)) } else { std::array::from_fn(|n| (v[i][n] - v[j][n]) * (1. / (a - b))) } };
    let fs: Vec<[C; 2]> = plan.list.iter().map(|c| if c.len() == 1 { v[lev(c[0])] } else { dd(lev(c[0]), lev(c[1])) }).collect();
    let k1 = [ks(f, x * cl.tau), kt(f, x * cl.tau)]; let k2 = [ks(f, x * cl.tau2), kt(f, x * cl.tau2)]; let mut o = vec![ZERO; cl.w.len()];
    for (n, (g, ty)) in cl.s[ir].iter().zip(&TY).enumerate() { let mut s = x * (-0.5 * g.sr); let mut q = ZERO; for (i, d) in fs.iter().enumerate() { q += d[0] * g.tt[i] + d[1] * g.rr[i]; } s += x * x * q; let y = s / (k1[ty[0] as usize] * k2[ty[1] as usize]) * 0.2; for (o, w) in o.iter_mut().zip(&cl.w) { *o += y * w[n]; } }
    o
}
/// Sum over invariants of the squares of W3''' with weight 1/(K K') for the content mix (field multipliers).
pub fn pair3(cl: &Cell, f: &dyn Fun, x: C, mix: &[f64]) -> C {
    let k1 = [ks(f, x * cl.tau), kt(f, x * cl.tau)]; let k2 = [ks(f, x * cl.tau2), kt(f, x * cl.tau2)]; let mut g = [[0.; 2]; 2];
    for (n, ty) in TY.iter().enumerate() { let w: f64 = cl.w.iter().zip(mix).map(|(w, m)| w[n] * m).sum(); g[ty[0] as usize][ty[1] as usize] += w * w; }
    let mut o = ZERO; for i in 0..2 { for j in 0..2 { o += C::from(g[i][j] * 0.2) / (k1[i] * k2[j]); } } o
}
/// D and C at the point y = x z and everything the assembly needs from them: functions at Ric Ric and R R, inverse propagators of the scalar and spin 2.
#[derive(Clone, Copy)]
pub struct Pt { z: f64, v: [C; 2], pub inv: [C; 2] }
impl Pt { pub fn new(f: &dyn Fun, x: C, z: f64) -> Pt { let y = x * z; let (d, c) = f.dc(y); Pt { z, v: [d, d * (-1. / 3.) - c * 0.5], inv: [ONE / (y * (ONE + y * c * 6.) * -1.5), ONE / (y * (ONE + y * d * 2.) * 0.25)] } } }
/// The same as sum3 for all gauges at once and pair3, from ready values at x, x tau, x tau2; t[ir * fields + field] += w * .., returns pair3.
pub fn both(cl: &Cell, f: &dyn Fun, x: C, p: [Pt; 3], plan: &Plan, mix: &[f64], wt: f64, t: &mut [C]) -> C {
    let nf = cl.w.len(); let dd = |i: usize, j: usize| -> [C; 2] { let (a, b) = (p[i].z, p[j].z); if (a - b).abs() < 2e-3 * (a + b) { let m = 0.5 * (a + b); let h = 2e-3 * m; let (u, v) = (Pt::new(f, x, m + h).v, Pt::new(f, x, m - h).v); std::array::from_fn(|n| (u[n] - v[n]) * (0.5 / h)) } else { std::array::from_fn(|n| (p[i].v[n] - p[j].v[n]) * (1. / (a - b))) } };
    let lev = |s: usize| s.trailing_zeros().max(s as u32 - 1) as usize; let mut fs = [[ZERO; 2]; 8]; let n = plan.list.len(); assert!(n <= 8); let x2 = x * x; for (o, c) in fs.iter_mut().zip(&plan.list) { let v = if c.len() == 1 { p[lev(c[0])].v } else { dd(lev(c[0]), lev(c[1])) }; *o = v.map(|v| v * x2); }
    let mut g = [[ZERO; 2]; 2]; for i in 0..2 { for j in 0..2 { g[i][j] = p[1].inv[i] * p[2].inv[j] * 0.2; } } let mut two = [[0.; 2]; 2];
    for (ir, s) in cl.s.iter().enumerate() { for (q, (s, ty)) in s.iter().zip(&TY).enumerate() { let mut y = x * (-0.5 * s.sr); for a in 0..n { y += fs[a][0] * s.tt[a] + fs[a][1] * s.rr[a]; } let y = y * g[ty[0] as usize][ty[1] as usize] * wt; for k in 0..nf { t[ir * nf + k] += y * cl.w[k][q]; } } }
    for (q, ty) in TY.iter().enumerate() { let mut w = 0.; for k in 0..nf { w += cl.w[k][q] * mix[k]; } two[ty[0] as usize][ty[1] as usize] += w * w; }
    let mut o = ZERO; for i in 0..2 { for j in 0..2 { o += g[i][j] * two[i][j]; } } o * wt
}
#[cfg(test)]
mod tests { use super::*;
    /// 17 invariants, weights normalized.
    #[test]
    fn basis() { let v = invariants(); assert_eq!(v.len(), 17); for (a, b) in v.iter().zip(TY) { assert_eq!(a.0, b); } for (_, t) in &v { assert!((t.iter().map(|x| x.0 * x.0).sum::<f64>() - 1.).abs() < 1e-12); } }
}
