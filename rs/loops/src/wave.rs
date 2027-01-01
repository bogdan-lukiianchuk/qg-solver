//! Matter in the descent with momentum-dependent dimensions: eta(p^2) = d ln Z(p^2) / d tau at constant physical p (higgs::ext), the regulator of each field is proportional to its Z.
//! Z(p^2) enters the vertices with the graviton, so its form is part of the state. Stored is M = ln Z - ln zeta*, the deviation from the form of the point, at the nodes of the state (Y::g: scalar, Weyl, vector): dM / d tau = eta - eta*, at the point M = 0 and stands exactly. A constant added term to M (overall growth of Z) does not enter the vertices.
//! eta(p^2) in a given state is the solution of a linear system (it itself enters the regulators under the integral), without iterations. Matter in M_F, S_C, S_D is linear in eta, the responses to its values at the nodes are computed once.
use crate::{func::*, solve::Spline, sum::*};
use higgs::{ext::*, plan::Plan, Card};
/// Nodes |p| for eta. Above the last one it is constant: only the regulator region enters the sum, and the nodes of the state move up and do not return.
pub use higgs::ext::PS;
const N: [f64; 3] = [4., 12., 24.];
type Three = [Vec<f64>; 3];
#[derive(Clone)]
pub struct Wave { star: State, z: Vec<f64>, plan: std::sync::Arc<Plan>, th: usize, /** form of the point: 2 z zeta'/zeta at nodes z */ form: Three, /** eta of the point at the nodes */ pub e0: Three, x: Vec<f64>, f: Three, s: [[Vec<Vec<f64>>; 3]; 2], /** F^4: l_2 in the current state and at the point (loops::photon) */ pub l2: [f64; 2], /** l_2 inside a descent step: polynomials in time from its start, one per state of Direct::rates, and the last node at the start. The nodes move as e^t, and the moment is seen from the last one (as in Direct::grow). None - l_2 stands */ pub run: Option<(Vec<[f64; 4]>, f64)>, /** the F^4 vertex carries zeta^((1 - hard) / 2) on each leg, and the contribution of l_2 is zeta(p^2)^(-hard) int .. zeta(z)^(-hard): at 0 it does not depend on p, at 1 the vertex is constant. Which is correct the approximation does not decide: the difference is its uncertainty. After a change - moved */ pub hard: f64, /** l_2 loop: node z, contribution to eta of the vector and the response to eta(z) */ tad: Vec<(f64, f64, f64)>, card: Card }
impl Wave {
    /// grid is the grid of the integral for eta (higgs::ext::at), last is the largest momentum where S_C and S_D are needed.
    pub fn new(star: &State, last: f64, grid: (usize, usize), th: usize) -> Wave {
        assert!(star.s == 0. && star.m == 0.); let z: Vec<f64> = std::iter::once(0.).chain(PS.iter().map(|p| p * p)).collect(); let card = Card::new(&z); let n = z.len();
        // responses on the grid ln(p + 0.1): Weyl has a term |p|
        let (a, b, m) = (0.1f64.ln(), (last + 0.1).ln(), 240); let x: Vec<f64> = (0..=m).map(|i| a + (b - a) * i as f64 / m as f64).collect(); let p2: Vec<f64> = x[1..].iter().map(|x| (x.exp() - 0.1).powi(2)).collect(); let top = z[n - 1];
        let add = |z: f64, q: f64, o: &mut [f64]| { let (row, cur) = o.split_at_mut(n); card.put(z.min(top), q, row, cur); };
        let one: Vec<Vec<Vec<f64>>> = kern::consts::charged_lin(&[star.reg, 2.], N, &p2, 2 * n, &add, th).into_iter().map(|v| v.into_iter().map(|mut v| { let cur = v.split_off(n); card.finish(&mut v, &cur); v }).collect()).collect(); // [field][output][node]
        let f = [0, 1, 2].map(|i| one[i][1].clone()); let s = [0, 1].map(|k| [0, 1, 2].map(|i| one[i][2 + k * (m + 1)..3 + m + k * (m + 1)].to_vec()));
        let e = crate::flow::eta_of(star, star); let plan = std::sync::Arc::new(Plan::new(&z, star.reg, grid, th)); let tad = quartic::drift::tadpole(star.reg); Wave { star: star.clone(), form: [0, 1, 2].map(|_| vec![0.; n]), e0: [e.phi, e.psi, e.a].map(|e| vec![e; n]), z, plan, th, x, f, s, l2: [0.; 2], run: None, hard: 0., tad, card }.moved(star) }
    /// The same point with the F^4 coupling: l_2 is its value at the point.
    pub fn with_four(mut self, l2: f64) -> Wave { self.l2 = [l2; 2]; let s = self.star.clone(); self.moved(&s) }
    /// The same for another point with the same regulator: the responses of matter and the grid do not depend on the point. The form of the point is found by iteration from the previous one; plain iteration with the form of the vector diverges, hence with acceleration.
    pub fn moved(mut self, star: &State) -> Wave { assert!(star.s == 0. && star.m == 0. && star.reg == self.star.reg); self.star = star.clone(); let n = self.z.len(); let mut hist = higgs::ext::Hist::new(); let mut x: Vec<[f64; 3]> = (0..n).map(|j| [0, 1, 2].map(|i| self.e0[i][j])).collect(); let r = star.ready(0., TOP); let mut miss = f64::NAN;
        for _ in 0..60 { self.form = [0, 1, 2].map(|i| x.iter().map(|e| e[i] - x[0][i]).collect()); self.e0 = self.eta_by(&r, &[], &[], self.l2[1]); let new: Vec<[f64; 3]> = (0..n).map(|j| [0, 1, 2].map(|i| self.e0[i][j])).collect(); miss = new.iter().zip(&x).flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).abs())).fold(0., |m: f64, d| if d.is_nan() { d } else { m.max(d) }); if miss < 1e-8 { return self; } if !miss.is_finite() { break; } x = higgs::ext::mix(&mut hist, &x, &new); }
        panic!("eta of the point did not converge, remainder {miss:.1e}") }
    /// Contribution of l_2 = 1 to eta of the vector: the constant and the response to eta at the nodes; f is the form of the vector.
    fn loop4(&self, f: &Form) -> (f64, Vec<f64>) { let (n, top) = (self.z.len(), self.z[self.z.len() - 1]); let (mut t, mut row, mut cur) = (0., vec![0.; n], vec![0.; n]); for &(z, a, b) in &self.tad { let u = if self.hard != 0. { f.zeta(z).powf(-self.hard) } else { 1. }; t += u * a; self.card.put(z.min(top), u * b, &mut row, &mut cur); } self.card.finish(&mut row, &cur); (t, row) }
    /// eta at nodes z for state x with deviation g of the form Z at momenta p (empty - form of the point).
    pub fn eta(&self, x: &State, p: &[f64], g: &[Vec<f64>]) -> Three { self.eta_by(&x.with(&self.star, [1., 0.], 0., TOP), p, g, self.l2[0]) }
    /// The same from ready series of the state with the regulator of the point.
    fn eta_by(&self, r: &Ready, p: &[f64], g: &[Vec<f64>], l2: f64) -> Three {
        let f = [0, 1, 2].map(|i| { let mut e = self.form[i].clone(); if !g.is_empty() { let m = Log::new(p, &g[i]); for (e, z) in e.iter_mut().zip(&self.z) { *e += 2. * z * m.at(*z).1; } } Form::new(&self.z, &e) });
        let (n, z) = (self.z.len(), &self.z); let rows = self.plan.run([&f[0], &f[1], &f[2]], &|z| { let (_, _, at, as_, yt, ys) = r.four(z); [(at, yt), (as_, ys)] }, self.th); let (t4, v4) = if l2 != 0. { self.loop4(&f[2]) } else { (0., vec![]) };
        [0, 1, 2].map(|i| { let mut a = vec![vec![0.; n]; n]; let mut b = vec![0.; n]; /* at zero - from the first two momenta, as in solve_eta */ let d = z[2] - z[1]; a[0][0] = 1.; a[0][1] = -z[2] / d; a[0][2] = z[1] / d; for (j, (c, k)) in rows.iter().enumerate() { for (a, k) in a[j + 1].iter_mut().zip(&k[i]) { *a = -k; } a[j + 1][j + 1] += 1.; b[j + 1] = c[i]; if i == 2 && l2 != 0. { let l2 = if self.hard != 0. { l2 * f[2].zeta(z[j + 1]).powf(-self.hard) } else { l2 }; b[j + 1] += l2 * t4; for (a, t) in a[j + 1].iter_mut().zip(&v4) { *a -= l2 * t; } } } solve(a, b) }) }
    /// Difference from the point: M_F, S_C and S_D at momenta ps and the rate g.
    pub fn more(&self, x: &State, ps: &[f64], g: &[Vec<f64>]) -> (f64, Vec<[f64; 2]>, Vec<Vec<f64>>) { self.more_by(&x.with(&self.star, [1., 0.], 0., TOP), ps, g, 0) }
    /// The same from ready series of the state with the regulator of the point.
    pub fn more_by(&self, r: &Ready, ps: &[f64], g: &[Vec<f64>], j: usize) -> (f64, Vec<[f64; 2]>, Vec<Vec<f64>>) {
        let l2 = self.run.as_ref().map_or(self.l2[0], |(a, p)| { let t = (ps[ps.len() - 1] / p).ln(); a[j].iter().rev().fold(0., |s, a| s * t + a) }); let e = self.eta_by(r, ps, g, l2); let d: Three = [0, 1, 2].map(|i| e[i].iter().zip(&self.e0[i]).map(|(a, b)| a - b).collect()); let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let s = [0, 1].map(|k| Spline::new(self.x.clone(), (0..self.x.len()).map(|j| (0..3).map(|i| dot(&self.s[k][i][j], &d[i])).sum()).collect())); let top = self.z[self.z.len() - 1];
        ((0..3).map(|i| dot(&self.f[i], &d[i])).sum(), ps.iter().map(|p| [0, 1].map(|k| s[k].at((p + 0.1).ln()))).collect(), d.iter().map(|d| { let f = higgs::Fun::new(&self.z, d, true); ps.iter().map(|p| f.at((p * p).min(top)).0).collect() }).collect()) }
    /// With another number of threads.
    pub fn threads(mut self, th: usize) -> Wave { self.th = th; self }
    /// Built for this point?
    pub fn at(&self, x: &State) -> bool { self.star.w == x.w && self.star.reg == x.reg }
    /// Squared momenta at which eta is carried.
    pub fn points(&self) -> &[f64] { &self.z }
    /// Matter of the point as a whole in the order of kern::consts::charged.
    pub fn matter(&self, p2: &[f64]) -> Vec<f64> { let top = self.z[self.z.len() - 1]; let f = [0, 1, 2].map(|i| higgs::Fun::new(&self.z, &self.e0[i], true)); let e = |i: usize| { let f = &f[i]; move |z: f64| f.at(z.min(top)).0 }; kern::consts::charged_run(&[self.star.reg, 2.], N, p2, [&e(0), &e(1), &e(2)]) }
}
/// ln Z between nodes p: spline in ln(z + 0.01), at large z a growth as ln z is a straight line. Value and derivative in z.
pub struct Log(higgs::Line);
const NEAR: f64 = 0.01;
impl Log { pub fn new(p: &[f64], y: &[f64]) -> Log { Log(higgs::Line::new(p.iter().map(|p| (p * p + NEAR).ln()).collect(), y)) } pub fn at(&self, z: f64) -> (f64, f64) { let (f, d) = self.0.at((z + NEAR).ln()); (f, d / (z + NEAR)) } }
/// Largest z of the graviton: last node of PS and the regulator segment 2.7.
const TOP: f64 = (PS[PS.len() - 1] + 2.8) * (PS[PS.len() - 1] + 2.8);
#[cfg(test)]
mod tests {
    use super::*; use crate::flow::*;
    fn y(e: f64) -> Y { let p: Vec<f64> = (0..70).map(|i| (0.02 * ((0.15 * i as f64).exp() - 1.)).sqrt()).collect(); Y { w: 0.022 * (1. + e), c: p.iter().map(|p| 0.2 * (1. + 5. * p * p).powf(-0.4) + e * (-p * p).exp()).collect(), d: p.iter().map(|p| -0.03 / (1. + p * p).powi(2) - 0.1 * e * (-p * p).exp()).collect(), g: vec![vec![0.; p.len()]; 3], p } }
    const GRID: (usize, usize) = (6, 16);
    /// Branches for the previous path, higgs::ext: in its formulas only s and a are needed from the state.
    fn legs<T>(star: &State, x: &State, f: impl FnOnce(&higgs::State, Legs) -> T) -> T { let r = x.with(star, [1., 0.], 0., TOP); let none = |_: f64| -> (f64, f64) { unreachable!() }; let st = higgs::State { s: 0., u: 0., w: x.w, c: &none, d: &none, a: star.reg, frozen: false }; f(&st, &|two, z, _, _| { let (_, _, at, as_, yt, ys) = r.four(z); if two { (at, yt) } else { (as_, ys) } }) }
    fn wave() -> &'static Wave { static W: std::sync::OnceLock<Wave> = std::sync::OnceLock::new(); W.get_or_init(|| Wave::new(&y(0.).state(), 60., GRID, 4)) }
    fn far(a: &Three, b: &Three) -> f64 { (0..3).flat_map(|i| a[i].iter().zip(&b[i])).fold(0., |m, (a, b)| m.max((a - b).abs())) }
    /// The branches from series are the same as higgs::State::legs_pure; the time of one calculation of eta is printed.
    #[test]
    fn same_legs() { let (a, b) = (y(0.).state(), y(0.05).state()); fn on(g: &Fun) -> impl Fn(f64) -> (f64, f64) + Sync + '_ { move |z| { let j = g.jet(&var(z)); (j[0], j[1]) } } let (c, d, c0, d0) = (on(&b.c), on(&b.d), on(&a.c), on(&a.d)); let st = |x: &State, c, d| higgs::State { s: 0., u: 0., w: x.w, c, d, a: 2., frozen: false }; let (h, h0) = (st(&b, &c, &d), st(&a, &c0, &d0)); let want = h.legs_pure(&h0); let got = b.with(&a, [1., 0.], 0., TOP); for z in [0.01f64, 0.3, 1.2, 4., 30., 250.] { let r = 2. * (-z * z).exp(); let f = got.four(z); for two in [true, false] { let (u, v) = (if two { (f.2, f.4) } else { (f.3, f.5) }, want(two, z, z + r, 1. - 2. * z * r)); assert!((u.0 - v.0).abs() < 1e-9 * v.0.abs() && (u.1 - v.1).abs() < 1e-8 * (1e-3 + v.1.abs()), "{z} {two}: {u:?} {v:?}"); } } let w = wave(); let t = std::time::Instant::now(); w.eta(&b, &[], &[]); println!("eta: {:.2} s", t.elapsed().as_secs_f64()); }
    /// moved is the same as building anew.
    #[test]
    fn moved_same() { let (a, b) = (y(0.).state(), y(0.01).state()); let (u, v) = (Wave::new(&a, 80., GRID, 4).moved(&b), Wave::new(&b, 80., GRID, 4)); for i in 0..3 { for (a, b) in u.e0[i].iter().zip(&v.e0[i]).chain(u.form[i].iter().zip(&v.form[i])) { assert!((a - b).abs() < 2e-5, "{a} {b}"); } } }
    /// l_2 raises eta of the vector by l_2 (t + sum v eta) at all momenta, and this added term goes through the same system: (1 - K)(e - e') = added term.
    #[test]
    fn light() { let s = y(0.03).state(); let mut w = Wave::new(&y(0.).state(), 60., GRID, 4); let e0 = w.eta(&s, &[], &[]); w.l2[0] = 2.; let e = w.eta(&s, &[], &[]); assert!(far(&[e0[0].clone(), e0[1].clone(), vec![]], &[e[0].clone(), e[1].clone(), vec![]]) == 0.); let f = [0, 1, 2].map(|i| Form::new(&w.z, &w.form[i])); let r = s.with(&w.star, [1., 0.], 0., TOP); let rows = w.plan.run([&f[0], &f[1], &f[2]], &|z| { let (_, _, a, b, c, d) = r.four(z); [(a, c), (b, d)] }, 4); let d: Vec<f64> = e[2].iter().zip(&e0[2]).map(|(a, b)| a - b).collect(); let v = quartic::drift::tadpole(2.); let g = higgs::Fun::new(&w.z, &e[2], true); let want = 2. * v.iter().map(|(z, t, v)| t + v * g.at(*z).0).sum::<f64>(); println!("eta {:.4} -> {:.4}, added term {want:.4}", e0[2][0], e[2][0]);
        for (j, (_, k)) in rows.iter().enumerate() { let u = d[j + 1] - k[2].iter().zip(&d).map(|(a, b)| a * b).sum::<f64>(); assert!((u - want).abs() < 1e-8 * want.abs(), "{j}: {u} {want}"); }
        // constant vertex: the added term is divided by zeta(p^2), and under the integral by zeta(z)
        w.hard = 1.; let e = w.eta(&s, &[], &[]); let g = higgs::Fun::new(&w.z, &e[2], true); let want = 2. * v.iter().map(|(z, t, v)| (t + v * g.at(*z).0) / f[2].zeta(*z)).sum::<f64>(); let d: Vec<f64> = e[2].iter().zip(&e0[2]).map(|(a, b)| a - b).collect(); let mut wide = 0f64; for (j, (_, k)) in rows.iter().enumerate() { let u = d[j + 1] - k[2].iter().zip(&d).map(|(a, b)| a * b).sum::<f64>(); let x = want / f[2].zeta(w.z[j + 1]); wide = wide.max((x / want - 1.).abs()); assert!((u - x).abs() < 1e-8 * want.abs(), "{j}: {u} {x}"); } assert!(wide > 0.1, "the form of the vector is too simple for a check"); }
    /// Gravitons stand at the point, the form Z is deviated: the form of the point attracts (sign of dM / dtau and transfer together).
    #[test]
    fn form_returns() { let (a, w) = (y(0.), wave()); let s = a.state(); let hold = |mut x: Y| { x.w = a.w; x.c = x.p.iter().map(|p| s.c.at(p * p)).collect(); x.d = x.p.iter().map(|p| s.d.at(p * p)).collect(); x }; let mut x = a.clone(); x.g = vec![x.p.iter().map(|p| 0.1 / (1. + 0.5 * p * p)).collect(); 3]; let size = |x: &Y| [0, 1, 2].map(|i| { let v: Vec<f64> = x.p.iter().zip(&x.g[i]).filter(|(p, _)| **p < 3.).map(|(_, g)| *g).collect(); v.iter().fold(f64::MIN, |m, v| m.max(*v)) - v.iter().fold(f64::MAX, |m, v| m.min(*v)) }); let was = size(&x); let n = x.p.len(); let v = |x: &Y| V { w: 0., c: vec![0.; n], d: vec![0.; n], g: w.more(&s, &x.p, &x.g).2 }; for _ in 0..6 { let m = hold(x.go(0.1, &v(&x), 0.1)); x = hold(x.go(0.2, &v(&m), 0.2)); } let now = size(&x); assert!((0..3).all(|i| now[i] < 0.75 * was[i]), "{was:?} {now:?}"); }
    /// The point stands: eta of the point from iterations and from the system is the same, the differences and rates of ln Z are zeros.
    #[test]
    fn point_stands() { let (w, y) = (wave(), y(0.)); for i in 0..3 { let f = w.form[i].iter().zip(&w.e0[i]).fold(0f64, |m, (f, e)| m.max((f + w.e0[i][0] - e).abs())); assert!(f < 1e-5, "{i}: form and eta differ by {f}"); } let (f, s, g) = w.more(&y.state(), &y.p, &y.g); assert!(f.abs() < 1e-9 && s.iter().flatten().all(|v| v.abs() < 1e-9) && g.iter().flatten().all(|v| v.abs() < 1e-9)); assert!(w.e0.iter().all(|e| e.iter().any(|v| (v - e[0]).abs() > 0.01))); }
    /// The solution of the system is stationary under direct substitution: at_by with these eta in the regulators gives them again, for a state not at the point and with a running form.
    #[test]
    fn system_solves() { let w = wave(); let mut b = y(0.05); b.w = 0.06; for i in 0..3 { b.g[i] = b.p.iter().map(|p| 0.3 * (i as f64 - 0.7) * (-0.5 * p * p).exp()).collect(); } let x = b.state(); let e = w.eta(&x, &b.p, &b.g); assert!(far(&e, &w.e0) > 0.05); 
        let form = |i: usize| { let m = Log::new(&b.p, &b.g[i]); Form::new(&w.z, &w.z.iter().zip(&w.form[i]).map(|(z, f)| f + 2. * z * m.at(*z).1).collect::<Vec<_>>()) }; let fd = Fields { phi: form(0), psi: form(1), a: form(2), mass: Mass::one(), fixed: false }; let f = [0, 1, 2].map(|i| higgs::Fun::new(&w.z, &e[i], true)); let top = w.z[w.z.len() - 1]; let en = |z: f64| [0, 1, 2].map(|i| f[i].at(z.min(top)).0);
        legs(&w.star, &x, |st, leg| for j in [0, 5, 14, 22] { let v = at_by(st, leg, &fd, &en, PS[j], GRID.0, GRID.1); for i in 0..3 { assert!((v.eta[i] - e[i][j + 1]).abs() < 1e-9 * (1. + e[i][j + 1].abs()), "{j} {i}: {} {}", v.eta[i], e[i][j + 1]); } }); }
    /// Sign and form of ln Z: the deviation -ln zeta* removes the form of the point, and eta is the same as without form factors at all; a constant added term changes nothing.
    #[test]
    fn form_removed() { let w = wave(); let a = y(0.); let x = a.state(); let g: Vec<Vec<f64>> = (0..3).map(|i| { let f = Form::new(&w.z, &w.form[i]); a.p.iter().map(|p| 0.4 - f.zeta(p * p).ln()).collect() }).collect(); let e = w.eta(&x, &a.p, &g); let bare = legs(&w.star, &x, |st, leg| solve_eta_by(st, leg, eta_of(&x, &x), &PS, false, GRID, 60, 4)); let want = [0, 1, 2].map(|i| bare.e.iter().map(|e| e[i]).collect::<Vec<_>>()); let (d, full) = (far(&e, &want), far(&w.e0, &want)); println!("without forms: {d}, the form itself changes eta by {full}"); assert!(full > 0.02 && d < 0.01 * full, "{d} {full}"); }
    /// Matter: responses against charged_run with the same eta.
    #[test]
    fn matter_linear() { let w = wave(); let mut b = y(0.05); b.w = 0.06; let x = b.state(); let (mf, s, _) = w.more(&x, &b.p, &b.g); let e = w.eta(&x, &b.p, &b.g); let top = w.z[w.z.len() - 1]; let f = [0, 1, 2].map(|i| higgs::Fun::new(&w.z, &e[i], true)); let en = |i: usize| { let f = &f[i]; move |z: f64| f.at(z.min(top)).0 }; let i = [3, 12, 25, 40, 55]; let p2: Vec<f64> = i.iter().map(|i| b.p[*i].powi(2)).collect(); let (a, o) = (kern::consts::charged_run(&[2., 2.], N, &p2, [&en(0), &en(1), &en(2)]), w.matter(&p2)); assert!((mf - a[1] + o[1]).abs() < 1e-8, "{mf} {}", a[1] - o[1]); assert!((s[0][0] - a[2] + o[2]).abs() < 1e-6 && (s[0][1] - a[8] + o[8]).abs() < 1e-6);
        for (j, i) in i.iter().enumerate() { for (k, at) in [(0, 3 + j), (1, 9 + j)] { let want = a[at] - o[at]; assert!((s[*i][k] - want).abs() < 1e-4 * (1. + want.abs()), "p {} {k}: {} {want}", b.p[*i], s[*i][k]); } } }
    /// l_2 inside a step: each state has its own polynomial in time, and the time is seen from the last node.
    #[test]
    fn l2_runs() { let (a, s) = (y(0.), y(0.03)); let mut w = Wave::new(&a.state(), 60., (6, 16), 4); let (star, x) = (a.state(), s.state()); let r = x.with(&star, [1., 0.], 0., TOP); let p: Vec<f64> = s.p.iter().map(|p| p * 0.2f64.exp()).collect(); let g = vec![vec![0.; p.len()]; 3]; let runs = vec![[1., 0., 0., 0.], [0.5, 2., -1., 3.]]; w.run = Some((runs, s.p[s.p.len() - 1])); let got = [0, 1].map(|j| w.more_by(&r, &p, &g, j)); w.run = None; for (got, l2) in got.iter().zip([1., 0.5 + 2. * 0.2 - 0.04 + 3. * 0.008]) { w.l2[0] = l2; let want = w.more_by(&r, &p, &g, 0); assert!((got.0 - want.0).abs() < 1e-10 && got.2.iter().flatten().zip(want.2.iter().flatten()).all(|(a, b)| (a - b).abs() < 1e-10)); } assert!((got[0].0 - got[1].0).abs() > 1e-6); }
    /// ln Z goes in the 5th-order step and in the transplant of nodes together with C and D.
    #[test]
    fn carried() { let rate = |y: &Y| Some((V { w: 2. * y.w, c: y.c.clone(), d: y.c.clone(), g: vec![y.g[0].clone(), y.p.clone(), y.c.clone()] }, [0.; 2])); let mut y = y(0.05); y.g[0] = y.c.clone(); y.g[2] = y.c.clone(); let c = y.c.clone(); let p = y.p.clone(); for _ in 0..10 { let k = rate(&y).unwrap().0; y = step5(&y, 0.1, &k, &rate).unwrap().0; } let e = 1f64.exp(); for i in 0..p.len() { assert!((y.g[0][i] - y.c[i]).abs() < 1e-14 && (y.g[0][i] - e * c[i]).abs() < 1e-7 && (y.g[1][i] - p[i] * (e - 1.)).abs() < 1e-6 * (1. + p[i])); } let n = y.p.len(); y.regrid_far(0.1, 0.22, 0.12, 3., 0.15); assert!(y.p.len() != n && y.g.iter().all(|g| g.len() == y.p.len())); let f = Log::new(&p.iter().map(|p| p * e).collect::<Vec<_>>(), &c); assert!(y.p.iter().zip(&y.g[0]).all(|(p, g)| (e * f.at(p * p).0 - g).abs() < 1e-6)); }
}
