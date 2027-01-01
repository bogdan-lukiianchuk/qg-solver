//! Matter with Z(p^2) at the fixed point: Z_k(p^2) = Z_k(0) zeta(p^2 / k^2), kinetic function F(z) = z zeta(z) of the covariant operator (for Weyl H = D-slash zeta(D-slash^2)).
//! The input is only the graviton branches (A, Y), as in higgs::ext, and the factor a of the regulator a e^(-z^2). From this come eta(z), the Yukawa coupling (Waves), matter loops in <hh> (Loops) and the propagations for the condition on eta_h (Waves::outer).
use crate::{avatar::Avatar, hh::leg, solve::{newton, size, Dim, Model}};
use gamma2::{kernel::par, num::gl};
use higgs::{ext::*, plan::{Both, Plan}, State};
use std::f64::consts::PI;
/// P, r, r_t at z.
#[inline]
fn at3(a: f64, z: f64) -> [f64; 3] { let r = a * (-z * z).exp(); [z + r, r, 2. * r * (1. + 2. * z * z)] }
/// Solution for the fields: eta, form factors and the form of the Yukawa coupling Y(p^2) at constant phi.
pub struct Waves { pub run: Run, pub f: Fields, pub a: f64 }
impl Waves {
    /// Constant eta without form factors.
    pub fn flat(a: f64, e: [f64; 3]) -> Waves { Waves { run: Run { z: vec![0., 1., 4.], e: vec![e; 3], omega: 0., mass: vec![1.; 3], far: 0., miss: 0., at: vec![] }, f: Fields::default(), a } }
    /// fixed - matter regulator Z(0) r(z) instead of Z(z) r(z); from - solution for close branches; plan - geometry (Waves::plan).
    pub fn solve(plan: &Plan, leg: Both, fixed: bool, from: Option<&Waves>, nt: usize) -> Waves {
        let zero = |_: f64| (0., 0.); let a = plan.a; let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a, frozen: false }; let run = plan.solve(leg, st.full_by(&|two, z, _, _| leg(z)[!two as usize], 24).eta, from.map(|w| &w.run), fixed, 60, nt);
        let f = Fields { phi: run.form(0), psi: run.form(1), a: run.form(2), mass: Mass::new(&run.z, &run.mass), fixed }; Waves { run, f, a }
    }
    /// Exchange geometry: grid - segments in |q| up to 2.7 (8 points each) and points in angle; depends only on a.
    pub fn plan(a: f64, grid: (usize, usize), nt: usize) -> Plan { Waves::plan_to(a, grid, 2.7, false, nt) }
    /// top - top of |q| for the graviton rate, own - the full rate for the fields themselves too (Plan::to).
    pub fn plan_to(a: f64, grid: (usize, usize), top: f64, own: bool, nt: usize) -> Plan { let z: Vec<f64> = std::iter::once(0.).chain(PS.iter().map(|p| p * p)).collect(); Plan::to(&z, a, grid, top, own, nt) }
    /// Dimensions in the regulator rate at z.
    pub fn eta(&self, z: f64) -> [f64; 3] { if self.f.fixed || self.run.at.is_empty() { self.run.e[0] } else { [&self.f.phi, &self.f.psi, &self.f.a].map(|f| f.eta(z)) } }
    fn form(&self, i: usize) -> &Form { [&self.f.phi, &self.f.psi, &self.f.a][i] }
    /// Propagation of field i at z and its rate (for Weyl - the factor at q-slash / |q|).
    fn leg(&self, i: usize, z: f64, zeta: f64) -> [f64; 2] { let g = legs2(zeta, z, at3(self.a, z), i == 1, self.f.fixed); [g[0], g[1] + g[2] * self.eta(z)[i]] }
    /// External field i with momentum p -> 0, metric - constant h0 and mode h with momentum k: both vertices give a factor p, and instead of 1 / (X + R), X = k e^(-h0) k, stands g(X) = zeta^2 / (X zeta + R) - (zeta - 1) / X. For a vector X is the matrix K, and the form factor is taken of G^-1 K, where G = sqrt g g^-1 is the metric in the field index; its h0 shift gives in addition zeta' R^2 / (F + R)^2 h0. Returns g, -dg/dX and this factor at X = z, each [value, rate]; at zeta = 1 these are 1 / P, 1 / P^2 and 0.
    pub fn outer(&self, i: usize, z: f64) -> [[f64; 2]; 3] {
        let f = self.form(i); let [_, r, rd] = at3(self.a, z); let zeta = f.zeta(z); let n = if self.f.fixed { 1. } else { zeta }; let (d, rt) = (z * zeta + n * r, n * (rd - self.eta(z)[i] * r)); // F + R and rate of R
        let (zp, f1) = (zeta * f.run(z).0 / (2. * z), f.f1(z)); let (t, tp) = ((zeta - 1.) / z, { let z = z.max(3e-3); let c = f.zeta(z); c * f.run(z).0 / (2. * z * z) - (c - 1.) / (z * z) }); // below 3e-3 the difference of two splines loses accuracy, and the contribution of the region is less than 1e-6
        let s = zeta * zeta;
        [[s / d - t, -s * rt / (d * d)], [-2. * zeta * zp / d + s * f1 / (d * d) + tp, 2. * rt / (d * d) * (zeta * zp - s * f1 / d)], { let q = n * r / d; [zp * q * q, 2. * zp * q * rt * z * zeta / (d * d)] }]
    }
    /// y'/y from gravitons: omega + eta_psi(0) + eta_phi(0) / 2.
    pub fn yuk(&self) -> f64 { self.run.yuk() }
}
/// Angle point: |q + l|^2, weight and vertices reduced by modes: [spin 2 on average, scalar] x [scalar: u, v; Weyl: u, tau at +-; vector: eight sums ext::bits].
struct Pt { y: f64, w: f64, v: [[f64; 13]; 2] }
/// Geometry of matter loops in <hh> at e^h: it does not depend on the field shapes or on the solution.
pub struct Loops { pub z: Vec<f64>, t: Vec<Vec<(f64, f64, Vec<Pt>)>>, flat: std::sync::Mutex<Option<(f64, [Vec<[f64; 2]>; 4])>> }
/// Segments in |q| with a boundary at the external momentum, as in matter::Table.
fn edges(l: f64) -> Vec<f64> { let mut e = vec![0., 0.3, 0.8, 1.3, 1.8, 2.6]; if l < 2.6 { e.push(l); e.sort_by(f64::total_cmp); } e }
impl Loops {
    /// (nr, na) - points per segment in |q| and in angle.
    pub fn new(z: &[f64], (nr, na): (usize, usize), nt: usize) -> Loops {
        let ang = gl(na, 0., PI); let t = par(z.len(), nt, |j| { let l = z[j].sqrt(); let mut o = vec![]; for e in edges(l).windows(2) { if e[1] - e[0] < 1e-9 { continue; } for (r, wr) in gl(nr, e[0], e[1]) { o.push((r * r, 2. * r.powi(3) * wr / (16. * PI * PI), ang.iter().map(|(t, wt)| {
            let (s, c) = t.sin_cos(); let q = [l * c, l * s, 0., 0.]; let k = [r + q[0], q[1], 0., 0.]; let y = dot(&k, &k); let ck = k[0] / y.sqrt(); let m = [r + 0.5 * q[0], 0.5 * q[1], 0., 0.]; let mut v = [[0.; 13]; 2];
            for (i, h) in modes(&[c, s, 0., 0.]).iter().enumerate() { let n = if i < 5 { 0.2 } else { 1. }; let o = &mut v[i / 5]; let he = mv(h, &[r, 0., 0., 0.]); let x = mv(h, &m); let (hh, x2, xk) = (dot(&he, &he), dot(&x, &x), x[0] * dot(&x, &k) / y.sqrt()); let tau = |g: f64| 0.25 * (x2 * (1. - g * ck) + 2. * g * xk);
                for (o, v) in o.iter_mut().zip([0.5 * hh, dot(&he, &k).powi(2), 0.125 * hh / r, tau(1.), tau(-1.)]) { *o += n * v; } for (o, b) in o[5..].iter_mut().zip(bits(h, r, &k, 0.5)) { *o += n * b; } }
            Pt { y, w: wt * 2. / PI * s * s, v } }).collect())); } } o }); Loops { z: z.to_vec(), t, flat: Default::default() }
    }
    fn sum(v: &[[[f64; 2]; 3]]) -> Vec<[f64; 2]> { v.iter().map(|v| [0, 1].map(|s| v.iter().map(|v| v[s]).sum())).collect() }
    /// Sum over fields with constant eta: linear in them, so the loops are computed once per a.
    fn plain(&self, a: f64, e: [f64; 3], nt: usize) -> Vec<[f64; 2]> { let mut k = self.flat.lock().unwrap(); if !k.as_ref().is_some_and(|k| k.0 == a) { let f = |e: [f64; 3]| Loops::sum(&self.run(&Waves::flat(a, e), &crate::matter::MIX, nt)); let o = f([0.; 3]); let d = |i: usize| -> Vec<[f64; 2]> { let mut e = [0.; 3]; e[i] = 1.; f(e).iter().zip(&o).map(|(a, b)| [a[0] - b[0], a[1] - b[1]]).collect() }; let t = [d(0), d(1), d(2)]; let [x, y, z] = t; *k = Some((a, [o, x, y, z])); } let t = &k.as_ref().unwrap().1; (0..self.z.len()).map(|j| [0, 1].map(|s| t[0][j][s] + (0..3).map(|i| e[i] * t[i + 1][j][s]).sum::<f64>())).collect() }
    /// Matter L: [z][field][spin 2, scalar], with the field count mix. The field is closed into a loop: ∂~G(q) (second variation of F on leg q - F[a, b]^2 (vertex)^2 G(q + l)).
    pub fn run(&self, w: &Waves, mix: &[f64; 3], nt: usize) -> Vec<[[f64; 2]; 3]> {
        par(self.t.len(), nt, |j| { let mut o = [[0.; 2]; 3]; for (a, wr, pts) in &self.t[j] { let (a, r) = (*a, a.sqrt()); let f = &w.f; let za = [f.phi.zeta(a), f.psi.zeta(a), f.a.zeta(a)]; let g = [0, 1, 2].map(|i| w.leg(i, a, za[i])[1]); let (p1, h1, v1) = (f.phi.f1(a), f.psi.h1(r), f.a.f1(a)); let va = (v1 - za[2]) / a;
            let mut x = [[0.; 2]; 3]; for p in pts { let b = p.y; let k = b.sqrt(); let zb = [f.phi.zeta(b), f.psi.zeta(b), f.a.zeta(b)]; let gb = [0, 1, 2].map(|i| legs2(zb[i], b, at3(w.a, b), i == 1, f.fixed)[0]);
                let (d1, d2) = f.phi.dif(a, b); let (s, t) = (f.psi.dirac(r, k), f.psi.dirac(r, -k)); let (c1, c2) = f.a.dif(a, b); let form = [c1, c2, za[2], va, v1, a * za[2], b * zb[2]];
                for m in 0..2 { let v = &p.v[m]; x[0][m] += p.w * (p1 * v[0] + (d2 - d1 * d1 * gb[0]) * v[1]); x[1][m] += p.w * (h1 * v[2] + 0.5 * ((s.1 - s.0 * s.0 * gb[1]) * v[3] + (t.1 + t.0 * t.0 * gb[1]) * v[4])); let (two, one) = join(&v[5..], &form); x[2][m] += p.w * 3. * (two - one * gb[2]); } }
            for i in 0..3 { let c = [2., -8., 2.][i] * mix[i] * wr * g[i]; for m in 0..2 { o[i][m] += c * x[i][m]; } } } o })
    }
}
/// eta(p^2) at p much larger than k: a fast field in a slow metric, <h h> is constant, t - its growth int(5 y_T / K_T^2 + y_S / K_S^2) with the sign -2 y / K^2; F ~ z^(1 + g), g = (eta(oo) - eta(0)) / 2. -eta(oo) = t x polynomial in g: second variation F(k e^-h k) minus exchange with propagation 1 / F.
pub fn far(t: f64, e0: [f64; 3]) -> [f64; 3] { let c = [[1. / 24., 0., -1. / 24.], [5. / 96., 1. / 24., -1. / 24.], [-1. / 18., 1. / 36., -1. / 24.]]; std::array::from_fn(|i| { let mut e = 0.; for _ in 0..200 { let g = 0.5 * (e - e0[i]); e = 0.5 * (e - t * (c[i][0] + g * (c[i][1] + g * c[i][2]))); } e }) }
/// t for far over the graviton branches.
pub fn slow(leg: Both) -> f64 { let mut o = 0.; for w in [0., 0.4, 0.8, 1.2, 1.6, 2., 2.4, 2.8].windows(2) { for (r, q) in gl(16, w[0], w[1]) { let z = r * r; let [(at, yt), (a, y)] = leg(z); o -= q * 2. * r * z / (16. * PI * PI) * (5. * yt / (at * at) + y / (a * a)); } } o }
/// Back reaction on the fluct equations: added terms to L [z][spin 2, scalar] and to eta_h from the condition [scalar, vector] against fields with constant eta.
pub struct Back { pub l: Vec<[f64; 2]>, pub need: [f64; 2] }
impl Waves {
    /// Fields on the propagator of state x of model m.
    pub fn of(plan: &Plan, m: &Model, x: &[f64], eta: f64, fixed: bool, from: Option<&Waves>, nt: usize) -> Waves { assert!(m.dress.is_none(), "the propagator shift from matter loops (dress) is not taken into account here"); assert!(m.reg.mix == higgs::reg::GAUSS && plan.a == m.a && m.start.s == 0., "matter fields - only at a e^(-z^2) and g = e^h"); let (f, g) = (m.fields(x), m.reg); Waves::solve(plan, &|z| leg(&|z| f.kin(z), g, eta, z).map(|l| (0.5 * l[0], 0.5 * l[1])), fixed, from, nt) }
    /// Fields at the rate of the whole graviton propagator (4 - eta) A - 2 z A' instead of the regulator rate; plan - with a top of about 17; eta - only the one with which x was found (vert::zero).
    pub fn whole(plan: &Plan, m: &Model, x: &[f64], eta: f64, fixed: bool, nt: usize) -> Waves { assert!(m.dress.is_none(), "the propagator shift from matter loops (dress) is not taken into account here"); let (f, g) = (m.fields(x), m.reg); Waves::solve(plan, &|z| { let k = f.kin(z); let l = leg(&|z| f.kin(z), g, eta, z); [0, 1].map(|i| (0.5 * l[i][0], 0.5 * (l[i][1] + (4. - eta) * k[i][0] - 2. * z * k[i][1]))) }, fixed, None, nt) }
    pub fn back(&self, m: &Model, lp: &Loops, x: &[f64], eta: f64, nt: usize) -> Back { assert!(m.dress.is_none(), "the propagator shift from matter loops (dress) is not taken into account here");
        let e = m.rates(x, eta, 24).eta; let e = [e.phi, e.psi, e.a]; let flat = Waves::flat(self.a, e); let mix = &crate::matter::MIX; let l = Loops::sum(&lp.run(self, mix, nt)).iter().zip(lp.plain(self.a, e, nt)).map(|(a, b)| [a[0] - b[0], a[1] - b[1]]).collect();
        let f = m.fields(x); let v: Vec<f64> = m.vert(x).iter().map(|v| m.tri.get() * v).collect(); let q = |w: &Waves| Avatar::eta(&m.q.av.waves(&v, &|z| f.kin(z), m.reg, eta, &|z| [w.outer(0, z), w.outer(2, z)])); let (a, b) = (q(self), q(&flat)); Back { l, need: [a[0] - b[0], a[1] - b[1]] }
    }
}
/// Solution of the fluct equations together with the matter fields: y - state and eta_h, D(0) is held fixed (as form --hold 1). The fields are recomputed until the state shift is less than tol in size units; otherwise None. bare - without added terms: the same solution with constant eta, the shift is measured from it (the file line differs by slackness along D(0)). show - at each round: fields, added term, state, grid residual.
#[allow(clippy::too_many_arguments)]
pub fn settle(m: &Model, (plan, lp): (&Plan, &Loops), y0: &[f64], dim: Dim, (fixed, bare): (bool, bool), (turns, tol): (usize, f64), nt: usize, show: &mut dyn FnMut(&Waves, &Back, &[f64], f64)) -> Option<Vec<f64>> {
    let nx = y0.len() - 1; let u = size(m.q.n()); let held = 3 + m.q.n(); let left = if turns == 0 { if !m.clear(&y0[..nx]) { return None; } vec![] } else { crate::form::sides(&m.miss(&y0[..nx], y0[nx], true)?.1, &u, &[held]).remove(0) }; let mut y = y0.to_vec(); y.push(0.); let mut unit = u.clone(); unit.extend([0.1, 0.01]);
    let mut old: Option<Waves> = None; let mut done = turns == 0; for turn in 0..=turns { let w = Waves::of(plan, m, &y[..nx], y[nx], fixed, old.as_ref(), nt); if w.run.miss > 1e-5 { return None; } let zero = |mut b: Back| { if bare { b.need = [0.; 2]; b.l.iter_mut().for_each(|l| *l = [0.; 2]); } b }; let b = zero(w.back(m, lp, &y[..nx], y[nx], nt)); show(&w, &b, &y[..=nx], y[nx + 1]); if turn == turns { break; } let add: Vec<f64> = { let [t, s] = m.orders(&b.l); let mut o = vec![-0.5 * (t.0[0] + s.0[0]), -t.0[1], 2. * s.0[1]]; o.extend(s.1.iter().map(|x| x / 1.5)); o.extend(t.1.iter().map(|x| -x)); o }; let e = dim.pick(b.need, 0.);
        let f = |y: &[f64], j: bool| { let (mut v, mut a) = m.whole(&y[..=nx], dim, j)?; v[nx] -= e; for i in 0..nx { v[i] += add[i] + y[nx + 1] * left[i] * u[i]; } v.push(y[held] - y0[held]); if j { for (r, a) in a.iter_mut().enumerate() { a.push(if r < nx { left[r] * u[r] } else { 0. }); } a.push((0..nx + 2).map(|i| (i == held) as u8 as f64).collect()); } Some((v, a)) };
        let (n, r) = newton(&f, &y, &unit, 25); if !(r < 1e-6) { return None; } let far = n.iter().zip(&y).zip(&unit).map(|((a, b), u)| ((a - b) / u).abs()).fold(0., f64::max); y = n; if far < tol { let w = Waves::of(plan, m, &y[..nx], y[nx], fixed, Some(&w), nt); let b = zero(w.back(m, lp, &y[..nx], y[nx], nt)); show(&w, &b, &y[..=nx], y[nx + 1]); done = true; break; } old = Some(w); }
    if !done { return None; } y.truncate(nx + 1); Some(y)
}
/// wave --from solution file --pick lines --fixed 0|1 (matter regulator Z(p^2) r or Z(0) r) --turns N (rounds of back reaction; 0 - functions only) --qn 8,32 (ext grid, eta error 1e-7) --ln 30,64 (grid of the <hh> loops: on 10,24 L itself is accurate to 1e-8, but its remainder near zero is divided by z^2, and the eta_h shift was overestimated by 20 %).
pub fn command(g: &dyn Fn(&str, &str) -> String) {
    let two = |k: &str, d: &str| { let v: Vec<usize> = g(k, d).split(',').map(|x| x.parse().unwrap()).collect(); (v[0], v[1]) }; let nt: usize = g("--threads", "2").parse().unwrap(); let q = crate::bare(g); let all = crate::kept(&g("--from", ""), &q.b); let grid = two("--qn", "8,32"); let turns: usize = g("--turns", "0").parse().unwrap(); if g("--do", "") == "whole" { let tops: Vec<f64> = g("--upto", "17").split(',').map(|x| x.parse().unwrap()).collect(); for i in g("--pick", "0").split(',').map(|x| x.parse::<usize>().unwrap()) { let (p, vert, e, x, a) = &all[i]; let m = Model::new(&q, crate::Point { a: *a, ..crate::load(&g("--dir", "."), *p) }, *vert); let n = q.n();
        { let eta = *e; let old = Waves::of(&Waves::plan(*a, grid, nt), &m, x, eta, false, None, nt); for (top, own) in tops.iter().flat_map(|t| g("--own", "0").split(',').map(|o| (t, o == "1")).collect::<Vec<_>>()) { assert!(top * top <= q.b.z[n - 1], "above the last node of the solution C and D are only continued"); let t = std::time::Instant::now(); let plan = Waves::plan_to(*a, grid, *top, own, nt); let w = Waves::whole(&plan, &m, x, eta, false, nt); println!("== D(0) {:.2}, eta_h of the solution {eta:+.4}, top {top}, rate of fields {}: direct contribution {:+.4} -> {:+.4}, y'/y from gravitons {:+.4} -> {:+.4}, residual {:.0e}, {:.1} s", x[3 + n], if own { "full" } else { "regulator" }, old.run.omega, w.run.omega, old.yuk(), w.yuk(), w.run.miss, t.elapsed().as_secs_f64());
            for (j, z) in w.run.z.iter().enumerate() { if [0, 5, 11, 14, 17, 20, 23, 25, 27, 29].contains(&j) { let y = |w: &Waves| { let f = &w.f; [f.phi.zeta(*z).ln(), f.psi.zeta(*z).ln(), f.a.zeta(*z).ln()] }; println!("    z {z:8.3}: eta {:+.4?} -> {:+.4?}; ln zeta {:+.3?} -> {:+.3?}; Y {:.4} -> {:.4}", old.run.e[j], w.run.e[j], y(&old), y(&w), old.run.mass[j], w.run.mass[j]); } } } } } return; }
    if turns > 0 { crate::build(&q); } let mut plan: Option<Plan> = None; let t = std::time::Instant::now(); let lp = Loops::new(&q.b.outer(g("--top", "0.02").parse().unwrap()).0, two("--ln", "30,64"), nt); println!("matter loops ready, {:.1} s", t.elapsed().as_secs_f64());
    for i in g("--pick", "0").split(',').map(|x| x.parse::<usize>().unwrap()) { let (p, vert, e, x, a) = &all[i]; let m = Model::new(&q, crate::Point { a: *a, ..crate::load(&g("--dir", "."), *p) }, *vert); if !plan.as_ref().is_some_and(|p| p.a == *a) { plan = Some(Waves::plan(*a, grid, nt)); } let plan = plan.as_ref().unwrap(); let kinds: Vec<(bool, bool)> = g("--fixed", "0").split(',').map(|x| x == "1").flat_map(|f| if turns > 0 { vec![(f, true), (f, false)] } else { vec![(f, false)] }).enumerate().filter(|(i, k)| *i == 0 || !k.1).map(|(_, k)| k).collect(); for (fixed, bare) in kinds { let mut y = x.clone(); y.push(*e); println!("== line {i}, a {a}, D(0) {:.3}, matter regulator {}{}", x[3 + q.n()], if fixed { "Z(0) r" } else { "Z(p^2) r" }, if bare { ", WITHOUT CORRECTION - the shift is measured from here" } else { "" }); let mut k = 0; let t = std::time::Instant::now();
        let o = settle(&m, (plan, &lp), &y, Dim::Scalar, (fixed, bare), (turns, 2e-3), nt, &mut |w, b, y, s| { let nx = y.len() - 1; let r = m.rates(&y[..nx], y[nx], 24); let n = q.n(); let f = &w.run; let near = |z: f64| (0..b.l.len()).min_by(|&i, &j| (lp.z[i] - z).abs().total_cmp(&(lp.z[j] - z).abs())).unwrap();
            println!("  round {k}: eta_h {:+.4} m {:+.5} w {:+.5} {:+.5} C(0) {:+.4} C,D(2,3) {:+.4} {:+.4} C,D(8) {:+.4} {:+.4} slackness {s:+.1e} | {:.1} s", y[nx], y[0], y[1], y[2], y[3], y[3 + q.b.near(2.3)], y[3 + n + q.b.near(2.3)], y[3 + q.b.near(8.)], y[3 + n + q.b.near(8.)], t.elapsed().as_secs_f64());
            println!("    numbers: eta {:+.4} {:+.4} {:+.4} direct {:+.4} y'/y {:+.5}; functions: eta(0) {:+.4} {:+.4} {:+.4} omega {:+.4} y'/y {:+.5}, residual {:.0e}", r.eta.phi, r.eta.psi, r.eta.a, r.yuk - r.eta.psi - 0.5 * r.eta.phi, r.yuk, f.e[0][0], f.e[0][1], f.e[0][2], f.omega, w.yuk(), f.miss);
            println!("    added term to eta_h {:+.4} {:+.4}; to L (spin 2, scalar): {}", b.need[0], b.need[1], [0., 0.36, 1.7, 5., 20., 324.].map(|z| { let j = near(z); format!("z {:.2} {:+.5} {:+.5}", lp.z[j], b.l[j][0], b.l[j][1]) }).join("; "));
            if k == 0 && !bare { let (fl, g, e) = (m.fields(&y[..nx]), m.reg, y[nx]); let lg = |z: f64| leg(&|z| fl.kin(z), g, e, z).map(|l| (0.5 * l[0], 0.5 * l[1])); println!("    eta at p >> k: {:+.4?}", far(slow(&lg), f.e[0])); for (j, z) in f.z.iter().enumerate() { println!("    z {z:8.4}: eta {:+.4} {:+.4} {:+.4} ln zeta {:+.4} {:+.4} {:+.4} Y {:.4} direct {:+.4}", f.e[j][0], f.e[j][1], f.e[j][2], w.f.phi.zeta(*z).ln(), w.f.psi.zeta(*z).ln(), w.f.a.zeta(*z).ln(), f.mass[j], if j == 0 { f.omega } else { f.at[j - 1].mass / f.mass[j] }); } } k += 1; }); if o.is_none() { println!("  NOT SOLVED"); } } }
}
#[cfg(test)]
pub mod tests { use super::*; use crate::{fun::Basis, matter};
    type M = [f64; 16];
    /// zeta = 1 + l z: F = z + l z^2, and the matter action is a polynomial in operators.
    pub fn poly(l: f64) -> Form { let z: Vec<f64> = std::iter::once(0.).chain((0..90).map(|i| 0.002 * (0.115 * i as f64).exp())).collect(); let e: Vec<f64> = z.iter().map(|z| 2. * l * z / (1. + l * z)).collect(); Form::new(&z, &e) }
    /// Fields with zeta = 1 + l z and constant dimensions e in the regulators (fixed) or eta(z) = e + 2 l z / (1 + l z).
    pub fn waves(a: f64, l: f64, e: [f64; 3], fixed: bool) -> Waves { let mut w = Waves::flat(a, e); let form = |e: f64| { let z: Vec<f64> = std::iter::once(0.).chain((0..90).map(|i| 0.002 * (0.115 * i as f64).exp())).collect(); Form::new(&z, &z.iter().map(|z| e + 2. * l * z / (1. + l * z)).collect::<Vec<_>>()) }; w.f = Fields { phi: form(e[0]), psi: form(e[1]), a: form(e[2]), mass: Mass::one(), fixed }; w.run.at = vec![Default::default()]; w }
    pub fn mul(a: &M, b: &M) -> M { gamma2::geo::mm(a, b) }
    pub fn add(a: &M, s: f64, b: &M) -> M { std::array::from_fn(|i| a[i] + s * b[i]) }
    const ID: M = gamma2::geo::ID;
    /// e^x as a series: x is small.
    pub fn exp(x: &M) -> M { let mut o = ID; let mut t = ID; for n in 1..9 { t = mul(&t, x).map(|v| v / n as f64); o = add(&o, 1., &t); } o }
    fn det(mut a: M) -> f64 { let mut d = 1.; for i in 0..4 { let p = (i..4).max_by(|&s, &t| a[4 * s + i].abs().total_cmp(&a[4 * t + i].abs())).unwrap(); if p != i { d = -d; for j in 0..4 { a.swap(4 * i + j, 4 * p + j); } } d *= a[5 * i]; if d == 0. { return 0.; } for s in i + 1..4 { let f = a[4 * s + i] / a[5 * i]; for j in i..4 { a[4 * s + j] -= f * a[4 * i + j]; } } } d }
    pub fn solve(a: &M, b: &V4) -> V4 { let d = det(*a); std::array::from_fn(|j| { let mut m = *a; for i in 0..4 { m[4 * i + j] = b[i]; } det(m) / d }) }
    pub fn on(m: &M, v: &V4) -> V4 { std::array::from_fn(|i| (0..4).map(|j| m[4 * i + j] * v[j]).sum()) }
    /// K of a vector between momenta k and p with the product of inverse metrics x (first pair) and y (second): action x_ac y_bd F_ab F_cd / 4 = A K A / 2.
    pub fn kin(k: &V4, p: &V4, x: &M, y: &M) -> M { let mut o = [0.; 16]; let (kyp, kxp) = (dot(k, &on(y, p)), dot(k, &on(x, p))); let (xk, xp, yk, yp) = (on(x, k), on(x, p), on(y, k), on(y, p)); for a in 0..4 { for b in 0..4 { o[4 * a + b] = 0.5 * (kxp * y[4 * a + b] + kyp * x[4 * a + b] - yp[a] * xk[b] - xp[a] * yk[b]); } } o }
    /// Without form factors - the old matter loops of fluct, for any constant eta.
    #[test]
    fn flat() { let z = [0.01, 0.6, 1.9, 9., 300.]; let e = [0.3, -0.2, -2.1]; let l = Loops::new(&z, (10, 24), 4); for a in [1., 2.] { let t = matter::Table::to(&z, &matter::MIX, false, 4).mix(a, 0.); let v = l.run(&Waves::flat(a, e), &matter::MIX, 4); for (v, t) in v.iter().zip(&t) { for s in 0..2 { let x: f64 = v.iter().map(|v| v[s]).sum(); let y = t[0][s] + (0..3).map(|f| e[f] * t[1 + f][s]).sum::<f64>(); println!("{x} {y}"); assert!((x - y).abs() < 1e-6 * (1. + y.abs()), "{x} {y}"); } } } }
    /// Identity: a constant traceless h is a change of coordinates. At l = 0 the loop must be the second derivative 2 W, W = 1/2 tr ln(F + R) for bosons and -ln v^2 for Weyl, where F contains the metric e^h and the regulator is from the flat background. On the right - matrices without divided differences.
    #[test]
    fn constant() { let (a, l) = (1.3, 0.4); let e = [0.3, -0.2, -0.7]; let lp = Loops::new(&[1e-9], (10, 16), 4); for fixed in [false, true] { let w = waves(a, l, e, fixed); let got = lp.run(&w, &[1.; 3], 4)[0]; let mut want = [[0.; 2]; 3];
        for (z, wr, pts) in &lp.t[0] { let (z, r) = (*z, z.sqrt()); let zeta = 1. + l * z; let n = if fixed { 1. } else { zeta }; let [p, rr, rd] = at3(a, z); let eta = w.eta(z); let q = [r, 0., 0., 0.];
            // the angles are nested in the points: direction of the external momentum (cos, sin, 0, 0)
            for (i, (t, wt)) in gl(pts.len(), 0., PI).iter().enumerate() { let g = pts[i].w; assert!((g - wt * 2. / PI * t.sin().powi(2)).abs() < 1e-12); for (m, h) in modes(&[t.cos(), t.sin(), 0., 0.]).iter().enumerate() { let h: M = std::array::from_fn(|i| h[i / 4][i % 4]); let c = wr * g * if m < 5 { 0.2 } else { 1. };
                let f = |ep: f64, tau: f64| -> [f64; 3] { let bos = |i: usize| n * (rr + tau * (rd - eta[i] * rr)); let inv = exp(&h.map(|x| -ep * x)); let x = dot(&q, &on(&inv, &q)); let s = 0.5 * (x + l * x * x + bos(0)).ln();
                    let sq = p.sqrt(); let rw = n * (sq - r + tau * (0.5 * rd / sq - eta[1] * (sq - r))); let q1 = on(&exp(&h.map(|x| -0.5 * ep * x)), &q); let y = dot(&q1, &q1); let v: V4 = std::array::from_fn(|i| q1[i] * (1. + l * y) + rw * q[i] / r); let ps = -dot(&v, &v).ln();
                    let k = kin(&q, &q, &inv, &inv); let up = exp(&h.map(|x| ep * x)); let mut b = add(&k, l, &mul(&mul(&k, &up), &k)); b[0] += z * zeta; for i in 0..4 { b[5 * i] += bos(2); } [s, ps, 0.5 * det(b).ln()] };
                let (d, u) = (2e-2, 1e-4); let g = |ep: f64| { let (x, y) = (f(ep, u), f(ep, -u)); [0, 1, 2].map(|i| (x[i] - y[i]) / (2. * u)) }; let (o, p1, m1, p2, m2) = (g(0.), g(d), g(-d), g(2. * d), g(-2. * d)); for i in 0..3 { want[i][m / 5] += c * 2. * (16. * (p1[i] + m1[i]) - p2[i] - m2[i] - 30. * o[i]) / (12. * d * d); } } } }
        for i in 0..3 { for s in 0..2 { println!("fixed {fixed}, field {i}, mode {s}: {:.7} {:.7}", got[i][s], want[i][s]); assert!((got[i][s] - want[i][s]).abs() < 3e-4 * (1e-3 + want[i][s].abs()) + 1e-7, "{} {}", got[i][s], want[i][s]); } } } }
    /// Trace of a product of slashes, divided by 4.
    fn tr(v: &[V4]) -> f64 { if v.is_empty() { return 1.; } let mut o = 0.; for i in 1..v.len() { let mut w: Vec<V4> = v[1..].to_vec(); w.remove(i - 1); o += if i % 2 == 1 { 1. } else { -1. } * dot(&v[0], &v[i]) * tr(&w); } o }
    /// Loops at finite external momentum with zeta = 1 + 0.4 z: explicit products of operators without divided differences.
    #[test]
    fn finite() { let (a, la) = (1.3, 0.4); let e = [0.3, -0.2, -0.7]; for l2 in [0.3f64, 1.7] { let l = l2.sqrt(); let lp = Loops::new(&[l2], (10, 24), 2); for fixed in [false, true] { let w = waves(a, la, e, fixed); let got = lp.run(&w, &[1.; 3], 2)[0]; let mut o = [[0.; 2]; 3];
        for ed in edges(l).windows(2) { for (r, wr) in gl(10, ed[0], ed[1]) { let z = r * r; let q: V4 = [r, 0., 0., 0.]; let ze = 1. + la * z; let [p, rr, rd] = at3(a, z);
            let et = |i: usize| if fixed { e[i] } else { e[i] + 2. * la * z / (1. + la * z) }; let n = if fixed { 1. } else { ze };
            let dg = |i: usize| -> f64 { if i == 1 { let s = p.sqrt(); let f = r * ze + n * (s - r); -n * (0.5 * rd / s - et(1) * (s - r)) / (f * f) } else { let f = z * ze + n * rr; -n * (rd - et(i) * rr) / (f * f) } };
            for (t, wt) in gl(24, 0., PI) { let (s, c) = t.sin_cos(); let lv = [l * c, l * s, 0., 0.]; let k: V4 = std::array::from_fn(|i| q[i] + lv[i]); let y = dot(&k, &k); let ky = y.sqrt(); let zk = 1. + la * y; let nk = if fixed { 1. } else { zk }; let [pk, rk, _] = at3(a, y); let gb = 1. / (y * zk + nk * rk); let gf = 1. / (ky * zk + nk * (pk.sqrt() - ky));
                let wei = wr * 2. * r.powi(3) / (16. * PI * PI) * wt * 2. / PI * s * s;
                for (m, h) in modes(&[c, s, 0., 0.]).iter().enumerate() { let nm = if m < 5 { 0.2 } else { 1. }; let mo = m / 5; let hq = mv(h, &q); let hk = mv(h, &k); let h2q = mv(h, &hq);
                    // scalar: O1 = -(q h k), O2 = q h h q / 2
                    let o1 = -dot(&hk, &q); let o2 = 0.5 * dot(&hq, &hq); let v2 = o2 * (1. + 2. * la * z) + la * o1 * o1; let v1 = o1 * (1. + la * (z + y)); o[0][mo] += 2. * wei * nm * dg(0) * (v2 - v1 * v1 * gb);
                    // Weyl: D1 = -1/2 h (q + k) / 2, D2 = h h q / 8
                    let v: V4 = std::array::from_fn(|i| -0.25 * (hq[i] + hk[i])); let u: V4 = h2q.map(|x| x / 8.); let mut x = 0.; for (c, t) in [(1. + 3. * la * z, vec![q, u]), (la, vec![q, v, v, q]), (0., vec![])] { if t.len() == 2 { x += c * tr(&t); } }
                    // D2 D D + D D2 D + D D D2 on the diagonal q: 2 z u + q u q; D1 D1 D + D1 D D1 + D D1 D1
                    x = tr(&[q, u]) + la * (2. * z * tr(&[q, u]) + tr(&[q, q, u, q])) + la * (2. * tr(&[q, v, v, q]) + tr(&[q, v, k, v]));
                    // H1(q, k) = v (1 + la (z + y)) + la q v k
                    let c0 = 1. + la * (z + y); let ex = c0 * c0 * tr(&[q, v, k, v]) + la * c0 * (tr(&[q, v, k, k, v, q]) + tr(&[q, q, v, k, k, v])) + la * la * tr(&[q, q, v, k, k, k, v, q]);
                    o[1][mo] += -8. * wei * nm * dg(1) * (x / r - ex / (r * ky) * gf);
                    // vector
                    let hm: M = std::array::from_fn(|i| h[i / 4][i % 4]); let mh = hm.map(|x| -x); let id = gamma2::geo::ID; let h2 = mul(&hm, &hm); let k0 = kin(&q, &q, &id, &id); let ks = kin(&k, &k, &id, &id);
                    let j = add(&kin(&k, &q, &mh, &id), 1., &kin(&k, &q, &id, &mh)); let jt: M = std::array::from_fn(|i| j[4 * (i % 4) + i / 4]); let k2 = add(&add(&kin(&q, &q, &h2, &id), 1., &kin(&q, &q, &id, &h2)), 2., &kin(&q, &q, &hm, &hm));
                    let mut t2 = 0.; let mut t1 = 0.; let hj = mul(&k0, &mul(&hm, &j)); let kk2 = mul(&k0, &k2); let jj = mul(&jt, &j); let khk = mul(&k0, &mul(&h2, &k0)); let v1 = add(&j, la, &add(&add(&mul(&ks, &j), 1., &mul(&j, &k0)), 1., &mul(&ks, &mul(&hm, &k0))));
                    // K0(q) h J1(q, k)..: indices - J(k <- q), on the left K0 h(q <- k)
                    for i in 0..4 { t2 += 0.5 * k2[5 * i] + la * (kk2[5 * i] + jj[5 * i] + 0.5 * khk[5 * i] + 2. * hj[5 * i]); } for x in v1 { t1 += x * x; }
                    o[2][mo] += 2. * wei * nm * dg(2) * (t2 - t1 * gb); let _ = on(&id, &q);
                } } } }
        for i in 0..3 { println!("l2 {l2} fixed {fixed} field {i}: {:?} {:?}", got[i], o[i]); } for i in 0..3 { for m in 0..2 { assert!((got[i][m] - o[i][m]).abs() < 2e-3 * (1e-3 + o[i][m].abs()), "field {i} mode {m}"); } } } } }
    /// The outer rates are the derivative of the values in R along the rate of R.
    #[test]
    fn rates() { let (a, la) = (1.3, 0.4); for fixed in [false, true] { let w = waves(a, la, [0.3, -0.2, -0.7], fixed); for i in [0, 2] { for z in [0.05f64, 0.8, 2.] { let ze = 1. + la * z; let [_, r, rd] = at3(a, z); let n = if fixed { 1. } else { ze }; let e = [0.3, 0., -0.7][i] + if fixed { 0. } else { 2. * la * z / ze }; let rt = n * (rd - e * r); let g = |x: f64, rr: f64| { let q = 1. + la * x; q * q / (x * q + rr) - la }; let f = |rr: f64| { let h = 1e-4; [g(z, rr), -(g(z + h, rr) - g(z - h, rr)) / (2. * h), la * (rr / (z * ze + rr)).powi(2)] }; let o = w.outer(i, z); let v = f(n * r); let (u, d) = (f(n * r + 1e-4 * rt), f(n * r - 1e-4 * rt)); for k in 0..3 { let t = (u[k] - d[k]) / 2e-4; println!("{fixed} {i} {z} {k}: {:?} {} {t}", o[k], v[k]); if z > 0.5 { assert!((o[k][0] - v[k]).abs() < 5e-3 * (0.1 + v[k].abs()) && (o[k][1] - t).abs() < 5e-3 * (0.1 + t.abs())); } } } } } }
    /// Branches similar to fluct solutions with R = c g.
    fn branch(d: f64) -> impl Fn(f64) -> [(f64, f64); 2] + Sync { move |z| { let k = |z: f64| [[0.025 - 0.028 * z + d * z * z, -0.028 + 2. * d * z], [0.025 + 0.009 * z - 0.09 * z * z, 0.009 - 0.18 * z]]; leg(&k, higgs::reg::Reg::gauss(1.).with([0.041, -0.08]), -0.14, z).map(|l| (0.5 * l[0], 0.5 * l[1])) } }
    /// Large p: eta(p^2) reaches the value given by a separate slow-metric formula; a start from a close solution leads there too; y'/y does not depend on the fermion momentum at which it is read.
    #[test]
    fn hard() { let plan = Waves::plan(1., (4, 24), 4); for (d, fixed) in [(0.5, true), (1.8, false)] { let (b, near) = (branch(d), branch(1.05 * d)); { let w = Waves::solve(&plan, &b, fixed, None, 4); let f = far(slow(&b), w.run.e[0]); let i = w.run.e.len() - 2; println!("D {d} fixed {fixed}: {:.5?} {f:.5?}", w.run.e[i]); for k in 0..3 { assert!((w.run.e[i][k] - f[k]).abs() < 4e-4, "{:?} {f:?}", w.run.e[i]); }
        if fixed { let u = Waves::solve(&plan, &b, fixed, Some(&Waves::solve(&plan, &near, fixed, None, 4)), 4); assert!((u.yuk() - w.yuk()).abs() < 1e-6); for (a, b) in u.run.e.iter().zip(&w.run.e) { for k in 0..3 { assert!((a[k] - b[k]).abs() < 1e-6); } } }
        let r = &w.run; for i in [8, 16, 20] { let z = r.z[i]; let (y, dy) = w.f.mass.at(z); let o = 2. * z * dy / y + r.at[i - 1].mass / y; println!("  omega at z {z:.2}: {o:.5} against {:.5}", r.omega); assert!((o - r.omega).abs() < 3e-4); } } } }
    /// Convergence and time over grids.
    #[test]
    #[ignore = "timing, not a check: when changing grids"]
    fn grids() { let b = branch(1.2); let mut old: Option<Waves> = None; for g in [(12, 64), (8, 32), (6, 32), (6, 24), (4, 24), (4, 16)] { let t = std::time::Instant::now(); let plan = Waves::plan(1., g, 3); let t0 = t.elapsed().as_secs_f64(); let w = Waves::solve(&plan, &b, false, None, 3); let t = t.elapsed().as_secs_f64() - t0; let o = old.get_or_insert_with(|| Waves::solve(&Waves::plan(1., (12, 64), 3), &b, false, None, 3)); let d = w.run.e.iter().zip(&o.run.e).map(|(a, b)| (0..3).map(|i| (a[i] - b[i]).abs()).fold(0., f64::max)).fold(0., f64::max); let y = w.run.mass.iter().zip(&o.run.mass).map(|(a, b)| (a - b).abs()).fold(0., f64::max); println!("{g:?}: geometry {t0:.2} s, solution {t:.2} s, eta {d:.1e}, Y {y:.1e}, y'/y {:.1e}", w.yuk() - o.yuk()); } let l = [0., 0.004, 0.35, 1.8, 5., 20., 324.]; let w = old.unwrap(); let mut o = vec![]; for g in [(16, 64), (10, 24), (8, 16), (6, 16), (6, 12), (5, 10)] { let lp = Loops::new(&l, g, 3); let t = std::time::Instant::now(); let v = lp.run(&w, &matter::MIX, 3); let t = t.elapsed().as_secs_f64(); if o.is_empty() { o = v.clone(); } let d = v.iter().flatten().flatten().zip(o.iter().flatten().flatten()).map(|(a, b)| (a - b).abs()).fold(0., f64::max); println!("loops {g:?}: {t:.3} s, {d:.1e}"); } }
    /// Condition on eta_h with form factors: without them - the old calculation; with them d~A = -field eta(0) from ext, that is, from entirely different code.
    #[test]
    fn condition() { let b = Basis::new(6, 1., 30.); let av = Avatar::to(&b, 0., 16, 12, false, 4); let v: Vec<f64> = (0..14).map(|i| ((i * 7 % 5) as f64 - 1.7) * 0.02).collect(); let k = |z: f64| [[0.03 + 0.02 * z + 0.3 * z * z, 0.02 + 0.6 * z], [-0.03 - 0.01 * z - 0.2 * z * z, -0.01 - 0.4 * z]]; let g = higgs::reg::Reg::gauss(1.3).with([0.05, -0.08]); let e = [0.3, -0.2, -0.7];
        let w = Waves::flat(1.3, e); let (x, y) = (av.waves(&v, &k, g, 0.1, &|z| [w.outer(0, z), w.outer(2, z)]), av.run(&v, &k, g, 0.1, e[0], e[2])); for i in 0..2 { for j in 0..2 { assert!((x[i][j] - y[i][j]).abs() < 1e-12 * (1. + y[i][j].abs()), "{x:?} {y:?}"); } }
        let ap = |two: bool, z: f64, _: f64, _: f64| { let l = leg(&k, g, 0.1, z)[!two as usize]; (0.5 * l[0], 0.5 * l[1]) }; let zero = |_: f64| (0., 0.); let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: 1.3, frozen: false };
        for fixed in [false, true] { let w = waves(1.3, 0.4, e, fixed); let o = av.waves(&v, &k, g, 0.1, &|z| [w.outer(0, z), w.outer(2, z)]); let r = [0.08, 0.04].map(|p| at_by(&st, &ap, &w.f, &|z| w.eta(z), p, 8, 24).eta); for (i, f) in [(0, 0), (1, 2)] { let t = (4. * r[1][f] - r[0][f]) / 3.; println!("fixed {fixed}: {} {}; B {}", -o[i][0], t, o[i][1]); assert!((o[i][0] + t).abs() < 2e-3 * (0.1 + t.abs()), "{} {t}", -o[i][0]); } } }
}
