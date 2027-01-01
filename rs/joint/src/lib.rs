//! Common system for matter fields on fluct solutions: eta(p^2) and the Yukawa form (higgs::plan), hh vertices as functions of momentum (psicurv::direct), exchange of two gravitons (higgs::pair) and, with an option, four-field couplings.
//! Each two-loop diagram enters once - by the line that is cut off last:
//! - a graviton inside a graviton or matter loop - in the full rate of the graviton line Y (Rate::Full);
//! - a graviton both of whose legs stand on the field, its vertices, or separately on the field and the graviton - in f(z) (Legs::Once). The same momentum dependence of the hh vertex is also in its forms, so together with f(z) the forms remain only in vertices with one h (Plan::all_by, split);
//! - the constant f(0) is removed by a field redefinition, and its part that has already entered Y through graviton loops is subtracted (Case::constant);
//! - the outer field lines - in eta(p^2) inside the exchange, the middle field line - in the exchange of two gravitons.
//!
//! Therefore the rate of the field itself here is only that of the regulator: the full one would repeat those arrangements of f where both legs stand on the field line. The one-h vertex is either approximate, through forms (Parts::forms), or complete (Parts::one); complete, it already contains eta(p^2) and the momentum-dependent Yukawa.
use higgs::{ext::{solve_with, Fields, Run, PS}, pair::Pair, plan::Plan, reg::Reg, Eta};
use psicurv::{direct::{zero::Start, line, pairs, single::{swap, Grow, Single, PARTS}, soft, Legs, Rate, Solved, Source, Verts}, own::Own, point::Point};
use std::cell::Cell;
pub mod exact;
pub mod woven;
/// Top of |q| for the exchange with full rate, as in psicurv::direct.
pub const TOP: f64 = psicurv::direct::UP;
/// Nodes of the sources B(z), points per segment of |q| and per segment of angle.
#[derive(Clone, Copy)]
pub struct Net { pub n: usize, pub nr: usize, pub na: usize }
/// Accuracy of y'/y about 0.0002 at D(0) = 1 and better at larger ones; 14 nodes at D(0) = 1 erred by 0.001.
pub const NET: Net = Net { n: 24, nr: 5, na: 6 };

/// Shifts [eta_phi, eta_ψ, eta_A, direct contribution to y'/y].
pub type Add = [f64; 4];
pub fn total(d: &Add) -> f64 { d[3] + d[1] + 0.5 * d[0] }
fn plus(a: &Add, b: &Add) -> Add { std::array::from_fn(|i| a[i] + b[i]) }

/// Vertex sources at (eta_ψ, eta_phi) = (0, 0), (1, 0), (0, 1): d-tilde is linear in eta. two - vertices with two h; one - vertex with one h and the fields themselves: B(z) - B(0) at the z nodes and B(0).
#[derive(Clone)]
pub struct Tables { two: [Source; 3], z: Vec<f64>, one: [(Vec<[f64; PARTS + 3]>, [f64; PARTS + 3]); 3] }
const SETS: [(f64, f64); 3] = [(0., 0.), (1., 0.), (0., 1.)];
/// Point with each of the sets SETS: (points, eta_phi).
fn sets(ps: &[&Point]) -> (Vec<Point>, Vec<f64>) { ps.iter().flat_map(|p| SETS.map(|(s, f)| (Point { eta: s, ..(*p).clone() }, f))).unzip() }
/// For all states and sets - in one pass over the points q.
pub fn tables(ps: &[&Point], net: Net, nt: usize) -> Vec<Tables> {
    let (q, e) = sets(ps); let mut two = Source::new(&q, &e, Rate::Full, net.n, (net.nr, net.na), nt, None).into_iter(); let (z, one) = Single::tables(&q, &e, Rate::Full, net.n, TOP, (net.nr + 1, net.na + 2), nt, None); let mut one = one.into_iter();
    ps.iter().map(|_| Tables { two: std::array::from_fn(|_| two.next().unwrap()), z: z.clone(), one: std::array::from_fn(|_| one.next().unwrap()) }).collect()
}
/// fluct solution and everything that does not depend on the field dimensions.
#[derive(Clone)]
pub struct Case {
    pub line: String, pub p: Point, pub eh: f64, pub d0: f64,
    src: Tables,
    /// Full B(0) (all arrangements) at the same sets, [y, ψ, phi]
    zero: [[f64; 3]; 3],
    /// f33(0), [y, ψ, phi]
    pub soft: [f64; 3],
    /// Graviton line at points z: weight ½ w z G (5, 1) x d-tilde G - the whole one (Y) and the one as in the <hh> graviton loops (R + matter L)
    z: Vec<f64>, full: Vec<[f64; 2]>, inner: Vec<[f64; 2]>,
    /// Vertex constants at zero momentum of h by the direct loop (Parts::zero); None - the one-h vertex is not corrected at zero, and the combination of the two-h constants is taken as zero
    pub start: Option<Start>,
    /// Shift from four-field couplings, open
    pub four: Add,
}
/// Common to all states with one a.
pub struct Kit { plan: Plan, pair: Pair, z: Vec<f64>, nt: usize }
impl Kit {
    pub fn a(&self) -> f64 { self.plan.a }
    /// top - top of |q| for the one-graviton exchange.
    pub fn new(a: f64, top: f64, nt: usize) -> Kit {
        let z: Vec<f64> = std::iter::once(0.).chain(PS.iter().map(|p| p * p)).collect();
        Kit { plan: Plan::to(&z, a, (8, 32), top, false, nt), pair: Pair::new(&Reg::gauss(a), 12, 16, 12), z, nt }
    }
}
pub fn cases(text: &str, net: Net, nt: usize) -> Vec<Case> { cases_by(text, net, net, nt) }
/// The same; src - grid of the sources f and of the one-h vertex: where woven later replaces them, the smallest is enough.
pub fn cases_by(text: &str, net: Net, src: Net, nt: usize) -> Vec<Case> {
    let ps: Vec<(String, Point, f64, f64)> = text.lines().filter(|l| !l.trim().is_empty()).map(|l| { let (o, a) = Own::cubed(l.trim()); let (w, eh, d0) = (o.wt, o.eta, o.cd(0.)[1][0]); (l.trim().to_string(), o.point(a, w), eh, d0) }).collect();
    let list: Vec<&Point> = ps.iter().map(|x| &x.1).collect(); let v = Verts::new(); let mut src = tables(&list, src, nt).into_iter(); let (q, e) = sets(&list); let fine = (net.nr + 1, net.na + 2);
    let mut zero = pairs(&v, &q, &e, (Rate::Full, Legs::All), NEAR, fine.0, fine.1, nt).into_iter().map(|b| b[1]); let own: Vec<Point> = ps.iter().map(|x| x.1.clone()).collect(); let mut f33 = soft(&v, &own, &vec![0.; own.len()], TOP, fine, nt).into_iter();
    let pts = psicurv::point::line_to(8, TOP); let z: Vec<f64> = pts.iter().map(|x| x.0).collect(); let mut loops: Vec<(f64, Vec<[[f64; 2]; 4]>)> = vec![];
    ps.into_iter().map(|(text, p, eh, d0)| {
        if !loops.iter().any(|t| t.0 == p.a) { loops.push((p.a, fluct::matter::Table::to(&z, &fluct::matter::MIX, false, nt).mix(Reg::gauss(p.a), 0.))); } let mat = &loops.iter().find(|t| t.0 == p.a).unwrap().1; let e = fluct_eta(&p);
        // line is 1 / a and d-tilde at a = ½ (kappa + R), so the matter L enters as a half
        let (full, inner) = pts.iter().zip(mat).map(|((z, w), t)| { let (f, c) = (line(&p, *z, Rate::Full), line(&p, *z, Rate::Cut)); let k = |m: usize, x: f64| 0.5 * w * z / (16. * std::f64::consts::PI.powi(2)) * [5., 1.][m] * x; let l = |m: usize| t[0][m] + (0..3).map(|i| e[i] * t[1 + i][m]).sum::<f64>(); ([0, 1].map(|m| k(m, f[m].1)), [0, 1].map(|m| k(m, c[m].1 - 0.5 * l(m) * c[m].0 * c[m].0))) }).unzip();
        Case { start: None, four: open(&text), line: text, p, eh, d0, src: src.next().unwrap(), zero: std::array::from_fn(|_| zero.next().unwrap()), soft: f33.next().unwrap(), z: z.clone(), full, inner }
    }).collect()
}
/// External momentum instead of zero in the constant parts.
const NEAR: f64 = 1e-3;
/// eta (phi, ψ, A) in its own way at fluct: a number without forms and corrections, top of |q| as in its solve (2.7).
pub fn fluct_eta(p: &Point) -> [f64; 3] { let leg = |two: bool, z: f64, _: f64, _: f64| { let g = line(p, z, Rate::Full)[!two as usize]; (1. / g.0, -g.1 / (g.0 * g.0)) }; let zero = |_: f64| (0., 0.); let e = higgs::State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: p.a, frozen: false }.full_by(&leg, 24).eta; [e.phi, e.psi, e.a] }
impl Case {
    fn source(&self, e: &[f64; 3]) -> Source { let [o, s, f] = &self.src.two; let at = |n: usize, i: usize, k: usize| { let b = o.b[n][i][k]; b + e[1] * (s.b[n][i][k] - b) + e[0] * (f.b[n][i][k] - b) }; Source { z: o.z.clone(), b: (0..o.z.len()).map(|n| std::array::from_fn(|i| std::array::from_fn(|k| at(n, i, k)))).collect() } }
    fn dims(&self, e: &[f64; 3], y: f64) -> [f64; 3] { [e[1] + 0.5 * e[0] - y + self.eh, e[1] + self.eh, e[0] + self.eh] }
    fn shift(d: &[[f64; 2]], f: impl Fn(usize) -> [[f64; 3]; 2]) -> Add { let mut o = [0.; 3]; for (n, d) in d.iter().enumerate() { let f = f(n); for k in 0..3 { o[k] += d[0] * f[0][k] + d[1] * f[1][k]; } } [-o[2], -o[1], 0., o[0]] }
    /// hh vertices without the constant f(0): it is removed by a field redefinition. e - eta (phi, ψ, A) at zero, y - the whole y'/y from gravitons in the vertex dimension.
    pub fn vertices(&self, e: &[f64; 3], y: f64) -> Add { let f = self.source(e).solved(self.dims(e, y)); Case::shift(&self.full, |n| f.at(self.z[n])) }
    /// Corrections to the one-h vertex and to the fields themselves as functions of z = p^2.
    pub fn single(&self, e: &[f64; 3], y: f64) -> Single {
        let [o, s, f] = &self.src.one; let mix = |o: &[f64; PARTS + 3], s: &[f64; PARTS + 3], f: &[f64; PARTS + 3]| -> [f64; PARTS + 3] { std::array::from_fn(|k| o[k] + e[1] * (s[k] - o[k]) + e[0] * (f[k] - o[k])) };
        let b: Vec<_> = (0..o.0.len()).map(|n| mix(&o.0[n], &s.0[n], &f.0[n])).collect(); let l = mix(&o.1, &s.1, &f.1); let v = self.start.map_or([0.; 2], |s| s.one); let mut o = Single::by(&self.src.z, &b, &[e[0], e[1], self.eh, y], [l[0], l[1] + e[1] + 0.5 * self.eh, l[4] + e[0] + 0.5 * self.eh]); o.start = [0., v[0], v[0], v[0], v[1]]; o
    }
    /// Change of the exchange from them at zero external momentum: one-h vertices in full, Z(p) and Y(p) on the field line. whole - vertices (1 + v)^2 as they are, otherwise first order in v.
    pub fn swapped(&self, e: &[f64; 3], y: f64, whole: bool) -> Add { let v = self.single(e, y); let p = Point { eta: e[1], ..self.p.clone() }; let o = swap(&p, e[0], Rate::Full, &|z| v.at(z, Grow::Own), TOP, !whole, false); [-o[2], -o[1], 0., o[0]] }
    /// Corrected vertices for loops at the found answer: one h - scalar mode, field with zero momentum; two h - to the tree-level 1/16 (ψ) and 1/4 (phi).
    fn ends(&self, e: &[f64; 3], y: f64) -> (Single, Solved) { (self.single(e, y), self.source(e).solved(self.dims(e, y))) }
    /// Residue of the constant at tr h^2: a field redefinition removed the whole f(0), and its part f33(0) - slow legs on the graviton line - remained in Y, in the graviton loops. There the lines have the rate R + matter L, and f33(0) is closed with it too.
    /// The constant of the two-h vertices at p = 0 (when start is known), [Yukawa, ψ, phi]. The redefinitions of phi and ψ remove two of the three, the combination c remains, recorded in the Yukawa; f33(0) is already in Y. The same vertex also stands inside the loops: separately the three constants grow as the logarithm of the top, in c the growth cancels.
    pub fn rest(&self) -> Option<[f64; 3]> { let c = |x: &[f64; 3]| x[0] - x[1] - 0.5 * x[2]; self.start.as_ref().map(|s| [c(&s.two) - c(&self.soft), 0., 0.]) }
    pub fn constant(&self) -> Add { if let Some(x) = self.rest() { return Case::shift(&self.full, |_| [x; 2]); } Case::shift(&self.inner, |_| [self.soft.map(|x| -x); 2]) }
    /// Measure of inaccuracy: redefinitions of phi and ψ do not remove the constant y - ψ - phi/2, for the exact solution it is zero. (remainders of the vertex equations at h0 [y, ψ, phi], their combination, its contribution to y'/y). The combination is a small difference, so this is not a correction.
    pub fn left(&self, e: &[f64; 3], y: f64) -> ([f64; 3], f64, f64) {
        let [o, s, f] = &self.zero; let d = self.dims(e, y); let r: [f64; 3] = std::array::from_fn(|k| o[k] + e[1] * (s[k] - o[k]) + e[0] * (f[k] - o[k]) + d[k] * [0., 1. / 16., 0.25][k]);
        let q = r[0] - r[1] - 0.5 * r[2]; (r, q, -q / d[0] * total(&Case::shift(&self.full, |_| [[1., 0., 0.]; 2])))
    }
    /// Exchange of two gravitons. The graviton lines are 1 / (kappa + R) without the shift Delta: it and the full rate are two records of one contribution.
    pub fn exchange(&self, k: &Kit, e: &[f64; 3]) -> Add { let t = k.pair.run(&|two, z| line(&self.p, z, Rate::Full)[!two as usize].0, &Eta { phi: e[0], psi: e[1], a: e[2] }); [t.eta.phi, t.eta.psi, t.eta.a, t.yuk] }
}
/// One-h vertex in the exchange: none; first order in the correction; in full.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum One { Off, First, Whole }
/// What enters the system.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Parts { /** eta and Yukawa are functions of p^2 (otherwise numbers) */ pub forms: bool, /** hh vertices without forms; with vertices - always */ pub split: bool, /** hh vertices together with the subtraction of the constant */ pub vertices: bool, pub pair: bool, /** one-h vertex in full instead of forms */ pub one: One, pub four: bool, /** how the shifts decay with the field momentum: s(z) = 1 / (1 + z / fade), 0 - they do not decay */ pub fade: f64 }
pub const NONE: Parts = Parts { forms: false, split: false, vertices: false, pair: false, one: One::Off, four: false, fade: 0. };
pub struct Answer { pub eta: [f64; 3], pub yuk: f64, /** shifts at the found eta: hh vertices, constant subtraction, exchange of two gravitons, four fields, one-h vertex */ pub add: [Add; 5], pub run: Run }
/// Self-consistent solution: the shifts are computed at the same eta that stand in the regulators; None - the iterations did not converge.
pub fn solve(k: &Kit, c: &Case, w: Parts, from: Option<&Run>) -> Option<Answer> {
    assert!(k.plan.a == c.p.a, "geometry at a different a"); assert!(w.one == One::Off || !w.forms, "the one-h vertex already contains forms"); let leg = |z: f64| line(&c.p, z, Rate::Full).map(|g| (1. / g.0, -g.1 / (g.0 * g.0))); let om = Cell::new(from.map_or(0., |r| r.omega)); let add = Cell::new([[0.; 4]; 5]); let step = Cell::new(f64::NAN);
    let eval = |f: &Fields, en: &(dyn Fn(f64) -> [f64; 3] + Sync)| {
        let e = en(0.); let mut v = k.plan.all_by(f, en, &leg, w.split || w.vertices, k.nt); let y = om.get() + e[1] + 0.5 * e[0];
        let x = [if w.vertices { c.vertices(&e, y) } else { [0.; 4] }, if w.vertices { c.constant() } else { [0.; 4] }, if w.pair { c.exchange(k, &e) } else { [0.; 4] }, if w.four { c.four } else { [0.; 4] }, if w.one != One::Off { c.swapped(&e, y, w.one == One::Whole) } else { [0.; 4] }]; add.set(x); let x = x.iter().fold([0.; 4], |o, x| plus(&o, x));
        for (v, z) in v.iter_mut().zip(&k.z[1..]) { let s = if w.fade > 0. { 1. / (1. + z / w.fade) } else { 1. }; for i in 0..3 { v.eta[i] += s * x[i]; } v.mass += s * x[3]; }
        let z = &k.z; let new = (z[2] * v[0].mass - z[1] * v[1].mass) / (z[2] - z[1]); step.set((new - om.get()).abs()); om.set(new); v
    };
    // without forms eta in the regulators is a number: the value at zero
    let r = solve_with(k.z.clone(), Eta::default(), from, w.forms, !w.forms, 80, &eval); if !(r.miss < 1e-7 && r.far < 1e-5 && step.get() < 1e-5) || !r.omega.is_finite() { return None; } Some(Answer { eta: r.e[0], yuk: r.yuk(), add: add.get(), run: r })
}
/// Nodes and weights on which the corrections to the vertices are compared: the graviton line suppresses large z.
fn probe() -> impl Iterator<Item = (f64, f64)> { (1..=24).map(|i| { let z = 0.02 * 1.4f64.powi(i); (z, z.sqrt() / (1. + z * z)) }) }
/// Shares of previous steps (sum 1) at which the combination of their residuals r is the smallest; steps with nearly dependent residuals are discarded, starting from the old ones.
fn blend(r: &[Vec<f64>]) -> Vec<f64> {
    let last = r.len() - 1; for first in 0..last { let d: Vec<Vec<f64>> = (first..last).map(|k| r[k].iter().zip(&r[last]).map(|(a, b)| a - b).collect()).collect(); let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>(); let n = d.len();
        let size: Vec<f64> = d.iter().map(|d| dot(d, d).sqrt()).collect(); if size.iter().any(|s| *s == 0.) { continue; } let c = loops::func::solve((0..n).map(|i| (0..n).map(|j| dot(&d[i], &d[j]) / (size[i] * size[j]) + if i == j { 1e-10 } else { 0. }).collect()).collect(), (0..n).map(|i| -dot(&d[i], &r[last]) / size[i]).collect());
        let c: Vec<f64> = c.iter().zip(&size).map(|(c, s)| c / s).collect(); if c.iter().all(|c| c.is_finite() && c.abs() < 5.) { let mut o = vec![0.; first]; o.extend(&c); o.push(1. - c.iter().sum::<f64>()); return o; } }
    let mut o = vec![0.; last]; o.push(1.); o
}
/// Whether the answer has settled: the last shift of y'/y is less than tol, the residual of the vertex corrections is less than 100 tol.
fn settled(y: &[f64], miss: f64, tol: f64) -> bool { y.len() > 1 && (y[y.len() - 1] - y[y.len() - 2]).abs() < tol && miss < 100. * tol }
/// Four-field couplings at zero momentum (quartic, 12 couplings): shift of eta beyond leading order and only from diagrams without a closed field loop. A closed loop is a graviton line with a matter loop, it is already in Y; the leading order without it is the exchange of two gravitons. Approximation: at zero momentum the leading order is three times larger than the exact one. No real point - NaN.
pub fn open(row: &str) -> Add {
    use quartic::*; let p = quartic::Point::fluct(fluct::cubes::Cubes::split(row).1); let o = p.own.as_ref().unwrap(); let tr = ours();
    let mut edge: Vec<f64> = (0..=12).map(|i| 0.225 * i as f64).collect(); while edge[edge.len() - 1] * 1.3 < TOP { edge.push(edge[edge.len() - 1] * 1.25); } edge.push(TOP); let g = loops::sum::gauss(16);
    let nd: Vec<(f64, f64, Legs)> = edge.windows(2).flat_map(|w| g.iter().map(move |(x, v)| { let h = 0.5 * (w[1] - w[0]); let q = w[0] + h * (x + 1.); (q * q, h * v * 2. * q.powi(3) / (16. * std::f64::consts::PI.powi(2))) }).collect::<Vec<_>>()).map(|(z, w)| { let mut g = p.legs(z); let (k, y) = (o.leg(p.a, z), o.whole(p.a, z)); g.t[1] = -y[0] / k[0][0].powi(2); g.s[1] = -y[1] / k[1][0].powi(2); (z, w, g) }).collect();
    let t = table(kinds(&tr), &nd); let (all, bare) = (Flow::new(&tr, &t, SM), Flow::new(&tr, &t, [0.; 3])); let mut e = [0.; 3]; for _ in 0..300 { e = all.eta(&[0.; N], e); }
    let mut g = [0.; N]; let mut last = f64::NAN; for _ in 0..300 { let Some(x) = all.quad(e, 1.).branch().0 else { return [f64::NAN; 4] }; g = std::array::from_fn(|i| x[i]); let n = all.eta(&g, e); last = (0..3).map(|i| (n[i] - e[i]).abs()).fold(0., f64::max); e = n; if last < 1e-11 { break; } } if !(last < 1e-8) { return [f64::NAN; 4]; }
    let q = all.quad([0.; 3], 0.); let lead: [f64; N] = std::array::from_fn(|i| -q.a[i] / 4.); let (a, b) = (bare.eta(&g, e), bare.eta(&lead, e)); [a[0] - b[0], a[1] - b[1], a[2] - b[2], 0.]
}
#[cfg(test)]
mod tests;
