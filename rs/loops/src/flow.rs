//! Flow in k at s = 0 with the regulator given once and for all by the couplings of the fixed point (docs/formulas.md, 10).
//! tau = -ln k; at constant physical p: dw/dtau = 2 w + M_F / 96 pi^2, dC/dtau = S_C / 576 pi^2, dD/dtau = -S_D / 960 pi^2.
//! The nodes stand at constant physical p, that is, p/k grows as e^tau; new ones are inserted into intervals that have grown, extra ones at the top are removed. There is no recomputation of the functions onto other nodes during a step: on fixed p/k it set off a sawtooth.
//! S is taken as a difference with the point, so the point stands exactly and the matter drops out; with the dimensions of matter (with_eta) its difference remains, because eta change along the path.
use crate::{func::*, pole, solve::Spline, sum::*};
const Q: f64 = std::f64::consts::PI * std::f64::consts::PI; const FAR: f64 = 8.;
/// Axes of the splines: S in ln(z + SOFT), nodes of C and D in ln(z + NEAR).
pub const SOFT: f64 = 0.004;
pub const NEAR: f64 = 0.01;
/// Top node: above the momenta where the denominators are checked (loops::sum::top), otherwise D beyond it is an extrapolation.
pub const HIGH: f64 = 60.;
/// Loop momenta, if no others are given.
pub const BASE: [f64; 28] = [0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.55, 0.75, 0.95, 1.15, 1.35, 1.55, 1.75, 1.95, 2.15, 2.4, 2.7, 3., 3.3, 3.7, 4.2, 4.7, 5.3, 6., 7., 8.5];
/// Strength of the regulator a in a e^{-z^2}: variable REG, 2 without it.
pub fn strength() -> f64 { static A: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *A.get_or_init(|| std::env::var("REG").map_or(2., |x| x.parse().unwrap())) }
/// Matter in M_F: 2 J0(a), J0 = 2 int_0^inf ln(1 + a e^{-z^2} / z) dz, z = t^2.
pub fn matter(a: f64) -> f64 { [(0., 1.), (1., 2.8)].iter().map(|(l, h)| gauss(40).iter().map(|(x, w)| { let t = l + 0.5 * (h - l) * (1. + x); w * 0.5 * (h - l) * 8. * t * (a * (-t.powi(4)).exp() / (t * t)).ln_1p() }).sum::<f64>()).sum() }
pub fn fun(p: &[f64], v: &[f64]) -> Fun { Fun::engine(p, v, 2., FAR) }
/// State: nodes p / k, w, C and D at the nodes.
#[derive(Clone)] pub struct Y { pub p: Vec<f64>, pub w: f64, pub c: Vec<f64>, pub d: Vec<f64>, /** deviations of ln Z of the scalar, Weyl and vector from the form of the point (wave), empty - the form does not run */ pub g: Vec<Vec<f64>> }
impl Y {
    pub fn state(&self) -> State { let [c, d]: [Fun; 2] = Fun::engines(&self.p, &[&self.c, &self.d], 2., FAR).try_into().ok().unwrap(); State { s: 0., m: 0., w: self.w, c, d, reg: strength() } }
    /// After h along p = const: nodes p e^h, values y + h k.
    pub fn go(&self, h: f64, k: &V, t: f64) -> Y { let e = t.exp(); let f = |a: &[f64], k: &[f64]| a.iter().zip(k).map(|(a, k)| a + h * k).collect(); Y { p: self.p.iter().map(|p| p * e).collect(), w: self.w + h * k.w, c: f(&self.c, &k.c), d: f(&self.d, &k.d), g: self.g.iter().zip(&k.g).map(|(a, k)| f(a, k)).collect() } }
    /// The same, but k.w is the rate of w e^{-2 t} (still): the nodes move exactly as e^t, and w must grow just as exactly, otherwise inside a step z D / w is off by 2 h^2 and a narrow dip of the denominator falsely changes sign.
    pub fn fly(&self, h: f64, k: &V, t: f64) -> Y { let mut y = self.go(h, k, t); y.w *= (2. * t).exp(); y }
    /// The nodes are uniform in x = ln(z + NEAR): at zero the density is in z, not in ln z, otherwise the term with eps D' requires a tiny step. In an interval that has grown beyond 1.35 dx a node is inserted in the middle; extra ones at the top are removed.
    pub fn regrid(&mut self, dx: f64) { self.regrid_at(dx, f64::INFINITY, 0., NEAR); }
    /// The same with near instead of NEAR and intervals in p / k not larger than 1.35 (dip + |p - k0| / 4) around k0.
    pub fn regrid_at(&mut self, dx: f64, dip: f64, k0: f64, near: f64) { self.regrid_far(dx, dx, dip, k0, near); }
    /// The same, but above p / k = 2.5 the step grows as p up to far: the functions there are smooth in ln z, and the diffusion of C and D in ln p from soft loops keeps the explicit step proportional to the square of the interval (examples/localj). The nodes move up, so extra ones there are removed: a node is dropped if without it the interval is not larger than 1.3 of the required one (insertion is at 1.35).
    pub fn regrid_far(&mut self, dx: f64, far: f64, dip: f64, k0: f64, near: f64) { let x = |p: f64| (p * p + near).ln(); let wide = |a: f64, b: f64| { let m = 0.5 * (a + b); ((x(b) - x(a)) / (dx * m / 2.5).min(far).max(dx)).max((b - a) / (dip + (m - k0).abs() / 4.)) };
        let gap: Vec<usize> = (1..self.p.len()).filter(|i| wide(self.p[*i - 1], self.p[*i]) > 1.35).collect(); if !gap.is_empty() { let (c, d) = (fun(&self.p, &self.c), fun(&self.p, &self.d)); let g: Vec<crate::wave::Log> = self.g.iter().map(|g| crate::wave::Log::new(&self.p, g)).collect(); for i in gap.into_iter().rev() { let z = (0.5 * (x(self.p[i]) + x(self.p[i - 1]))).exp() - near; self.p.insert(i, z.sqrt()); self.c.insert(i, c.at(z)); self.d.insert(i, d.at(z)); for (v, f) in self.g.iter_mut().zip(&g) { v.insert(i, f.at(z).0); } } }
        while self.p[self.p.len() - 2] > HIGH { self.p.pop(); self.c.pop(); self.d.pop(); for g in &mut self.g { g.pop(); } }
        if far > dx { let mut i = 1; while i + 1 < self.p.len() { if self.p[i] > 2.5 && wide(self.p[i - 1], self.p[i + 1]) < 1.3 { self.p.remove(i); self.c.remove(i); self.d.remove(i); for g in &mut self.g { g.remove(i); } } i += 1; } } }
    /// Smallest 1 + z D / w (spin 2 denominator without the regulator) from z = 6.3, where the regulator has vanished, to the top node, and p / k there. Step in ln z 0.005 against 0.1 and more at the nodes: a zero cannot hide between points.
    pub fn margin(&self) -> (f64, f64) { let d = fun(&self.p, &self.d); let (a, b) = (6.3f64.ln(), 2. * self.p[self.p.len() - 1].ln()); (0..=((b - a) / 0.005) as usize).map(|i| { let z = (a + 0.005 * i as f64).exp(); (1. + z * d.at(z) / self.w, z.sqrt()) }).fold((f64::INFINITY, 0.), |m, v| if v.0 < m.0 { v } else { m }) }
}
/// Rates of w, C and D at the nodes.
#[derive(Clone)] pub struct V { pub w: f64, pub c: Vec<f64>, pub d: Vec<f64>, pub g: Vec<Vec<f64>> }
/// Sum a_i k_i.
pub fn mix(k: &[V], a: &[f64]) -> V { let sum = |g: &dyn Fn(&V) -> &Vec<f64>| -> Vec<f64> { (0..g(&k[0]).len()).map(|n| k.iter().zip(a).map(|(k, a)| a * g(k)[n]).sum()).collect() }; V { w: k.iter().zip(a).map(|(k, a)| a * k.w).sum(), c: sum(&|v| &v.c), d: sum(&|v| &v.d), g: (0..k[0].g.len()).map(|i| sum(&|v| &v.g[i])).collect() } }
/// The window fades towards z = 1.5 smoothly: a jump of 1e-4 there gave the spline 0.3 units of S_C.
/// Known fast parts of S_C and S_D at zero (docs/formulas.md, 2.2) at momenta ps.
pub(crate) fn known(r: &Ready, x: &State, ps: &[f64]) -> [Vec<f64>; 2] {
    let (l, e, b0, c0, d0) = (r.steep(), r.eps(), r.b0(), x.c.at(0.), x.d.at(0.)); let v: Vec<[f64; 2]> = ps.iter().map(|p| { let z = p * p; if z >= 1.5 { return [0.; 2]; } let win = (1. - (z / 1.5).powi(4)).powi(3) / (1. + (z / 0.15).powi(4)); let (c, d) = (x.c.jet(&var(z)), x.d.jet(&var(z))); let (dc, dd) = (c[0] - c0, d[0] - d0); let b = if *p < 0.003 { 0. } else { r.bubble(*p, 1.) - b0 };
        [win * (l[0] * (dc + 0.2 * dd) + l[1] * (dc * dc + dc * dd / 3. + dd * dd / 18.) + l[2] * z * c[1] + b * c[0] * c[0] + 192. * Q * e * d[1]), win * 1920. * Q * e * d[1]] }).collect(); [0, 1].map(|k| v.iter().map(|v| v[k]).collect()) }
/// The fraction of the almost singular part of the "scalar - TT" exchange that the flow computes itself (pole::fine), not from the tables: at p = 0 the tables are enough, and division by p^4 is noisy.
fn part(p: f64) -> f64 { let t = (p / 0.7).powi(8); t / (1. + t) }
/// f(i) for i < n in th threads.
fn spread(n: usize, th: usize, f: impl Fn(usize) -> f64 + Sync) -> Vec<f64> { let mut o = vec![0.; n]; let th = th.max(1); let got: Vec<Vec<f64>> = std::thread::scope(|s| { let h: Vec<_> = (0..th).map(|t| { let f = &f; s.spawn(move || (t..n).step_by(th).map(f).collect()) }).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() }); for (t, g) in got.into_iter().enumerate() { for (j, v) in g.into_iter().enumerate() { o[t + j * th] = v; } } o }
/// Matter of the SM (4 scalars, 12 vectors, 24 Weyl) with the dimensions eta that the gravitons give in the current state: the regulators of matter are proportional to its Z. The point star must be solved together with eta. The contribution is linear in eta: per unit eta of the scalar, Weyl and vector, F (part of M_F) and splines of S_C, S_D in ln(p + 0.1) are stored: Weyl has a term |p|.
pub struct Dims { star: State, e0: higgs::Eta, f: [f64; 3], s: [[Spline; 3]; 2] }
impl Dims {
    pub fn new(star: &State, last: f64) -> Dims { let n = 500; let (a, b) = (0.1f64.ln(), (last + 0.1).ln()); let x: Vec<f64> = (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect(); let z: Vec<f64> = x[1..].iter().map(|x| (x.exp() - 0.1).powi(2)).collect(); let f = |e: [f64; 3]| kern::consts::charged(&[star.reg, 2.], [4., 12., 24.], &z, e); let b = f([0.; 3]); let one = [0, 1, 2].map(|i| { let mut e = [0.; 3]; e[i] = 1.; f(e).iter().zip(&b).map(|(x, y)| x - y).collect::<Vec<f64>>() });
        // order in charged: U, F, S_C(0), S_C(z), S_D(0), S_D(z)
        let s = [0, 1].map(|k| [0, 1, 2].map(|i| Spline::new(x.clone(), one[i][2 + k * (n + 1)..3 + n + k * (n + 1)].to_vec()))); let mut o = Dims { star: star.clone(), e0: higgs::Eta::default(), f: [0, 1, 2].map(|i| one[i][1]), s }; o.e0 = o.eta(star); o }
    /// eta of the scalar, Weyl and vector for state x.
    pub fn eta(&self, x: &State) -> higgs::Eta { eta_of(&self.star, x) }
    /// Difference of the matter from the point: in M_F and in S_C, S_D at momenta ps.
    pub fn more(&self, x: &State, ps: &[f64]) -> (f64, Vec<[f64; 2]>) { let (e, o) = (self.eta(x), self.e0); let e = [e.phi - o.phi, e.psi - o.psi, e.a - o.a]; ((0..3).map(|j| e[j] * self.f[j]).sum(), ps.iter().map(|p| [0, 1].map(|k| (0..3).map(|j| e[j] * self.s[k][j].at((p + 0.1).ln())).sum())).collect()) }
    /// M_F of the matter of the point beyond the matter without eta.
    fn extra(&self) -> f64 { self.e0.phi * self.f[0] + self.e0.psi * self.f[1] + self.e0.a * self.f[2] }
}
/// eta of the scalar, Weyl and vector that the gravitons of state x give; the regulator is from the point star.
pub fn eta_of(star: &State, x: &State) -> higgs::Eta { fn f<'a>(g: &'a Fun) -> impl Fn(f64) -> (f64, f64) + 'a { move |z| (g.at(z), g.slope_at(z)) } let (c, d, c0, d0) = (f(&x.c), f(&x.d), f(&star.c), f(&star.d)); let s = |w: f64, c, d| higgs::State { s: 0., u: 0., w, c, d, a: star.reg, frozen: false }; s(x.w, &c, &d).full_pure(&s(star.w, &c0, &d0), 24).eta }
/// w that the M_F of the point (gravitons mf) gives together with the matter: it coincides with the w of the point if that was solved with the same matter.
pub fn w_of_mf(mf: f64, reg: f64, eta: Option<&Dims>) -> f64 { -(mf + matter(reg) + eta.map_or(0., |e| e.extra())) / (192. * Q) }
/// Right-hand side of the flow: loop momenta at and their tables, the fixed point star and the sums at it. tilt is the fraction of the subtraction 10J.
pub struct Run { at: Vec<f64>, tb: Vec<[Table; 2]>, ib: f64, th: usize, tilt: f64, star: State, s0: Vec<f64>, pub mf0: f64, /** smallest denominators at the point */ pub low0: [f64; 2], at0: [Vec<f64>; 2], near0: [Spline; 2], /** the exchange is computed separately; it is itself at the fixed point in ln(z + SOFT) */ own: bool, pole0: Spline, pub eta: Option<Dims> }
/// Sums in one state: S_C and S_D at the loop momenta without the pole, without the subtraction tilt and without the exchange, which is computed separately; M_F; smallest denominators; known parts at the loop momenta and at the nodes; exchange at the nodes.
pub struct Sums { s: Vec<f64>, mf: f64, low: [f64; 2], ka: [Vec<f64>; 2], kn: [Vec<f64>; 2], pole: Vec<f64> }
impl Run {
    pub fn new(at: Vec<f64>, tb: Vec<[Table; 2]>, ib: f64, th: usize, tilt: f64, own: bool, star: State) -> Run {
        let mut q = Run { at, tb, ib, th, tilt, star: star.clone(), s0: vec![], mf0: 0., low0: [0.; 2], at0: Default::default(), near0: [0, 1].map(|_| Spline::new(vec![0., 1., 2.], vec![0.; 3])), own, pole0: Spline::new(vec![0., 1., 2.], vec![0.; 3]), eta: None }; let fine: Vec<f64> = std::iter::once(0.).chain((0..260).map(|i| 0.003 * 1.0235f64.powi(i))).collect();
        let a = q.sums(&star, &fine).expect("the denominator changes sign at the point"); q.s0 = a.s; q.mf0 = a.mf; q.low0 = a.low; q.at0 = a.ka; q.near0 = a.kn.map(|v| Spline::new(fine.iter().map(|p| (p * p + SOFT).ln()).collect(), v));
        let far: Vec<f64> = (0..330).map(|i| 0.2 * 1.019f64.powi(i)).collect(); let o = q.pole(&star, &far); q.pole0 = Spline::new(far.iter().map(|p| (p * p + SOFT).ln()).collect(), o); q }
    /// Matter with running dimensions (Dims).
    pub fn with_eta(mut self) -> Run { self.eta = Some(Dims::new(&self.star, self.last())); self }
    /// Last loop momentum: above it S is the tail law, not a calculation.
    pub fn last(&self) -> f64 { self.at[self.at.len() - 1] }
    fn ready<'a>(&'a self, x: &'a State) -> Ready<'a> { x.with(&self.star, [1., 0.], self.ib, top(self.at[self.at.len() - 1])) }
    /// Exchange at momenta ps multiplied by part.
    fn pole(&self, x: &State, ps: &[f64]) -> Vec<f64> { if !self.own { return vec![0.; ps.len()]; } let r = self.ready(x); let at = pole::dip(&r, ps[ps.len() - 1].max(4.)); spread(ps.len(), self.th, |i| { let u = part(ps[i]); if u < 1e-5 { 0. } else { u * pole::fine(&r, ps[i], at) } }) }
    pub fn sums(&self, x: &State, ps: &[f64]) -> Option<Sums> { let at = &self.at; let n = at.len(); let r = self.ready(x); if !r.clean { return None; } let mf = r.mf(); let e = r.tilt() * self.tilt; let mut o = vec![0.; 2 * n];
        for (i, p) in at.iter().enumerate() { let z = p * p; for k in 0..2 { o[i + k * n] = self.tb[i][k].parts(&r, self.th).iter().sum::<f64>() + [-2., 10.][k] * mf / z - if k == 1 { e * z * z / (z * z + 9.) } else { 0. }; } }
        if self.own { for (i, v) in spread(n, self.th, |i| { let u = part(at[i]); if u < 1e-5 { 0. } else { u * pole::coarse(&r, at[i], &self.tb[i][1].at, false) } }).into_iter().enumerate() { o[i + n] -= v; } }
        Some(Sums { s: o, mf, low: r.least(), ka: known(&r, x, at), kn: known(&r, x, ps), pole: self.pole(x, ps) }) }
    /// Rates at constant physical p.
    pub fn rate(&self, y: &Y) -> Option<(V, [f64; 2])> { let x = y.state(); let Sums { s, mf, low, ka, kn, pole } = self.sums(&x, &y.p)?; let at = &self.at; let n = at.len();
        let (more_f, more) = self.eta.as_ref().map_or((0., vec![[0.; 2]; n]), |e| e.more(&x, at));
        let mut v = [0, 1].map(|k| { let d: Vec<f64> = (0..n).map(|i| s[i + k * n] - self.s0[i + k * n] - ka[k][i] + self.at0[k][i] + more[i][k]).collect(); let near = |z: f64| [1., z, z * z.max(1e-300).ln()]; let a = solve((0..3).map(|i| near(at[i] * at[i]).to_vec()).collect(), d[..3].to_vec()); let sp = Spline::new(at.iter().map(|p| (p * p + SOFT).ln()).collect(), d.clone()); let zb = at[n - 1] * at[n - 1]; let star = [&self.star.c, &self.star.d][k];
            let unit = [1. / (576. * Q), -1. / (960. * Q)][k]; let own = |z: f64| 2. * z * star.jet(&var(z))[1]; let e0 = |z: f64| if k == 0 || z < 0.04 { 0. } else { unit * self.pole0.at((z + SOFT).ln()) }; let far = 1. + d[n - 1] * unit / own(zb);
            // above the last momentum it is the rate of the point itself multiplied by the ratio of the full S at that momentum: the point stands, and when the loops die out, the tail dies out too. The difference cannot be continued separately from 2 z C*', a false remainder does not die out; the law 1/z is wrong for C (S_C goes as C)
            y.p.iter().enumerate().map(|(i, p)| { let z = p * p; let e = if k == 0 { 0. } else { unit * pole[i] }; if z > zb { return own(z) * far + e - e0(z); } let q = if z < at[0] * at[0] { near(z).iter().zip(&a).map(|(x, y)| x * y).sum() } else { sp.at((z + SOFT).ln()) } + kn[k][i] - if z < 1.6 { self.near0[k].at((z + SOFT).ln()) } else { 0. }; own(z) - e0(z) + e + q * unit }).collect::<Vec<_>>() }).into_iter();
        Some((V { w: 2. * (y.w - self.star.w) + (mf - self.mf0 + more_f) / (96. * Q), c: v.next().unwrap(), d: v.next().unwrap(), g: vec![] }, low)) }
    /// Rate at constant p / k as one line [w, C, D].
    pub fn flat(&self, y: &Y) -> Vec<f64> { flat(y, self.rate(y).map(|v| v.0)) }
}
/// Rate at constant p / k from the rate v at constant p; no rate - NaN.
pub fn flat(y: &Y, v: Option<V>) -> Vec<f64> { let Some(v) = v else { return vec![f64::NAN; 1 + (2 + y.g.len()) * y.p.len()]; }; let mut o = vec![v.w]; for (f, v) in [(&y.c, &v.c), (&y.d, &v.d)] { let f = fun(&y.p, f); o.extend(y.p.iter().zip(v).map(|(p, v)| v - 2. * p * p * f.jet(&var(p * p))[1])); } for (g, v) in y.g.iter().zip(&v.g) { let f = crate::wave::Log::new(&y.p, g); o.extend(y.p.iter().zip(v).map(|(p, v)| v - 2. * p * p * f.at(p * p).1)); } o }
/// y + e v, v = [w, C, D, and if y has ln Z also ln Z of the three fields].
pub fn add(y: &Y, v: &[f64], e: f64) -> Y { let n = y.p.len(); let mut x = y.clone(); x.w += e * v[0]; for i in 0..n { x.c[i] += e * v[1 + i]; x.d[i] += e * v[1 + n + i]; } for (g, v) in x.g.iter_mut().zip(v[1 + 2 * n..].chunks(n)) { for (g, v) in g.iter_mut().zip(v) { *g += e * v; } } x }
/// 4th-order Runge - Kutta step; the second answer is the midpoint, for the error estimate.
pub fn step(y: &Y, h: f64, rate: &dyn Fn(&Y) -> Option<(V, [f64; 2])>) -> Option<(Y, Y, [f64; 2])> { let (k1, low) = rate(y)?; let (k2, _) = rate(&y.go(0.5 * h, &k1, 0.5 * h))?; let (k3, _) = rate(&y.go(0.5 * h, &k2, 0.5 * h))?; let (k4, _) = rate(&y.go(h, &k3, h))?; let mid = y.go(h, &k2, h); let k = mix(&[k1, k2, k3, k4], &[1. / 6., 1. / 3., 1. / 3., 1. / 6.]); Some((y.go(h, &k, h), mid, low)) }
/// Rate v of a state with the given w in the variable w e^{-2 t} at t after the start of the step.
pub fn still(v: &V, w: f64, t: f64) -> V { V { w: (v.w - 2. * w) * (-2. * t).exp(), ..v.clone() } }
/// Dormand - Prince 5(4) step: 5th-order answer, 4th-order answer for the error estimate and the rate at the end, which is the first one of the next step. first is the rate at the start.
/// The estimate of step measures the error of the midpoint (third power of h), not of the method itself, and reduces the step several times more than needed.
#[allow(clippy::type_complexity)]
pub fn step5(y: &Y, h: f64, first: &V, rate: &dyn Fn(&Y) -> Option<(V, [f64; 2])>) -> Option<(Y, Y, (V, [f64; 2]))> { step5_by(std::slice::from_ref(y), h, &[first], &|y| Some(vec![rate(&y[0])?]))?.pop() }
/// The same for several states on the same nodes: the rates are computed together (Direct::rates), the steps are shared, so the step error cancels in the difference of close states.
#[allow(clippy::type_complexity)]
pub fn step5_by(ys: &[Y], h: f64, first: &[&V], rate: &dyn Fn(&[Y]) -> Option<Vec<(V, [f64; 2])>>) -> Option<Vec<(Y, Y, (V, [f64; 2]))>> {
    const C: [f64; 6] = [0.2, 0.3, 0.8, 8. / 9., 1., 1.];
    const A: [[f64; 6]; 6] = [[0.2, 0., 0., 0., 0., 0.], [3. / 40., 9. / 40., 0., 0., 0., 0.], [44. / 45., -56. / 15., 32. / 9., 0., 0., 0.], [19372. / 6561., -25360. / 2187., 64448. / 6561., -212. / 729., 0., 0.], [9017. / 3168., -355. / 33., 46732. / 5247., 49. / 176., -5103. / 18656., 0.], [35. / 384., 0., 500. / 1113., 125. / 192., -2187. / 6784., 11. / 84.]];
    const B: [f64; 7] = [5179. / 57600., 0., 7571. / 16695., 393. / 640., -92097. / 339200., 187. / 2100., 1. / 40.];
    let mut k: Vec<Vec<V>> = ys.iter().zip(first).map(|(y, f)| vec![still(f, y.w, 0.)]).collect(); let mut end = vec![]; for (c, a) in C.iter().zip(&A) { let xs: Vec<Y> = ys.iter().zip(&k).map(|(y, k)| y.fly(h, &mix(k, a), c * h)).collect(); let vs = rate(&xs)?; for ((k, x), v) in k.iter_mut().zip(&xs).zip(&vs) { k.push(still(&v.0, x.w, c * h)); } end = xs.into_iter().zip(vs).collect(); }
    Some(ys.iter().zip(&k).zip(end).map(|((y, k), (new, last))| (new, y.fly(h, &mix(k, &B), h), last)).collect())
}
/// State at t after the start of a step h from a to b: for the explicit step a cubic polynomial over both ends and the rates at them, without the rate at the end a quadratic one. The nodes move as e^t.
pub fn within(a: &Y, b: &Y, h: f64, first: &V, last: Option<&V>, t: f64) -> Y {
    let f = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(x, y)| (y - x) / h).collect(); let all = V { w: (b.w * (-2. * h).exp() - a.w) / h, c: f(&a.c, &b.c), d: f(&a.d, &b.d), g: a.g.iter().zip(&b.g).map(|(x, y)| f(x, y)).collect() };
    let (k0, x) = (still(first, a.w, 0.), t / h); a.fly(h, &match last { Some(k) => mix(&[all, k0, still(k, b.w, h)], &[x * x * (3. - 2. * x), x * (1. - x) * (1. - x), -x * x * (1. - x)]), None => mix(&[all, k0], &[x * x, x - x * x]) }, t)
}
/// ROS34PW2 step (Rang, Angermann 2005): linearly implicit, 3rd order for any approximate Jacobian, 2nd-order answer for the error estimate. The Jacobian is taken of rank one, u (v . k): push = u is the rate per unit depth of the dip, depth(k) is the change of depth when the state changes by k, k.w is in the variable w e^{-2 t}, where the growth of w and the motion of the nodes cancel.
/// Needed where the dip of the TT denominator rests on the barrier -G / sqrt(m): it is one direction with rate A / 2m, and the explicit step shrinks together with m.
pub fn step_w(y: &Y, h: f64, first: &V, push: &V, depth: &dyn Fn(&V) -> f64, rate: &dyn Fn(&Y) -> Option<(V, [f64; 2])>) -> Option<(Y, Y)> {
    const G: f64 = 0.43586652150845900;
    const A: [[f64; 3]; 4] = [[0., 0., 0.], [0.87173304301691801, 0., 0.], [0.84457060015369423, -0.11299064236484185, 0.], [0., 0., 1.]];
    const C: [[f64; 3]; 4] = [[0., 0., 0.], [-0.87173304301691801, 0., 0.], [-0.90338057013044082, 0.054180672388095326, 0.], [0.24212380706095346, -1.2232505839045147, 0.54526025533510214]];
    const B: [f64; 4] = [0.24212380706095346, -1.2232505839045147, 1.5452602553351020, 0.43586652150845900];
    const E: [f64; 4] = [0.37810903145819369, -0.096042292212423178, 0.5, 0.21793326075422950];
    // k + e push
    let plus = |k: &V, e: f64| { let f = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a + e * b).collect(); V { w: k.w + e * push.w, c: f(&k.c, &push.c), d: f(&k.d, &push.d), g: k.g.iter().zip(&push.g).map(|(a, b)| f(a, b)).collect() } };
    let own = depth(push); if h * G * own >= 1. { return None; } let mut k: Vec<V> = vec![];
    for i in 0..4 { let f = if i == 0 { still(first, y.w, 0.) } else { let t = h * A[i].iter().sum::<f64>(); let x = y.fly(h, &mix(&k, &A[i]), t); still(&rate(&x)?.0, x.w, t) }; let f = if i == 0 { f } else { plus(&f, h * depth(&mix(&k, &C[i]))) }; let e = h * G * depth(&f) / (1. - h * G * own); k.push(plus(&f, e)); }
    Some((y.fly(h, &mix(&k, &B), h), y.fly(h, &mix(&k, &E), h)))
}
#[cfg(test)]
mod tests {
    use super::*;
    /// step_w: 3rd order for any, even wrong, rank-one Jacobian and moving nodes; for a stiff barrier dm/dtau = -a + b / sqrt(m) a step a hundred times larger than the limit of the explicit method keeps the equilibrium.
    #[test]
    fn order_w() { let p0: Vec<f64> = (0..9).map(|i| 0.2 * i as f64).collect(); let rate = |y: &Y| Some((V { w: 2. * y.w + y.d[3] * y.w, c: y.p.iter().zip(&y.c).map(|(p, c)| -p * p * c * c).collect(), d: y.d.iter().map(|d| d * (1. + y.w)).collect(), g: vec![] }, [0.; 2]));
        let run = |n: usize, e: f64| { let mut y = Y { p: p0.clone(), w: 0.3, c: p0.iter().map(|p| 1. + p).collect(), d: vec![-0.3; 9], g: vec![] }; let push = V { w: 0.3 * e, c: vec![-e; 9], d: vec![-2. * e; 9], g: vec![] }; for _ in 0..n { let k = rate(&y).unwrap().0; y = step_w(&y, 1. / n as f64, &k, &push, &|v| v.d[4] + v.w, &rate).unwrap().0; } y };
        let far = |a: &Y, b: &Y| a.c.iter().zip(&b.c).chain(a.d.iter().zip(&b.d)).fold((a.w - b.w).abs(), |m, (a, b)| m.max((a - b).abs())); let best = { let mut y = Y { p: p0.clone(), w: 0.3, c: p0.iter().map(|p| 1. + p).collect(), d: vec![-0.3; 9], g: vec![] }; for _ in 0..200 { let k = rate(&y).unwrap().0; y = step5(&y, 0.005, &k, &rate).unwrap().0; } y };
        for e in [0., 1.] { let (a, b) = (far(&run(40, e), &best), far(&run(80, e), &best)); assert!(a / b > 6.5 && a / b < 11., "Jacobian {e}: {a} {b}"); }
        let (a, b) = (2e-3, 6e-6); let still: f64 = (b / a) * (b / a); let f = |y: &Y| Some((V { w: 0., c: vec![0.; 2], d: vec![0., -a + b / y.d[1].max(1e-12).sqrt()], g: vec![] }, [0.; 2])); let mut y = Y { p: vec![0., 1.], w: 1., c: vec![0.; 2], d: vec![0., 1.3 * still], g: vec![] }; let fast = a / (2. * still); let h = 300. / fast; for _ in 0..6 { let push = V { w: 0., c: vec![0.; 2], d: vec![0., -0.5 * b / y.d[1].powf(1.5)], g: vec![] }; let k = f(&y).unwrap().0; y = step_w(&y, h, &k, &push, &|v| v.d[1], &f).unwrap().0; } assert!((y.d[1] / still - 1.).abs() < 0.01, "{} {still}", y.d[1]); }
    /// Above p / k = 2.5 the nodes thin out up to far, at the dip they stay frequent, below 2.5 they do not change; a repeated call does nothing, and the function on the remaining nodes is the same.
    #[test]
    fn thin_far() { let p: Vec<f64> = (0..).map(|i| (0.05 * ((0.08 * i as f64).exp() - 1.)).sqrt()).take_while(|p| *p < 1.05 * HIGH).collect(); let f = |p: &f64| 0.2 / (1. + p * p).powf(0.4); let mut y = Y { w: 1., c: p.iter().map(f).collect(), d: p.iter().map(|p| -f(p)).collect(), p: p.clone(), g: vec![] }; for _ in 0..4 { y.regrid_far(0.08, 0.22, 0.12, 6., 0.05); }
        let n = y.p.len(); let below = |p: &[f64]| p.iter().filter(|p| **p < 2.5).count(); assert_eq!(below(&y.p), below(&p)); assert!((n as f64) < 0.82 * p.len() as f64, "{n} of {}", p.len()); for q in y.p.windows(2).filter(|q| q[0] > 5.5 && q[1] < 6.5) { assert!(q[1] - q[0] < 1.35 * 0.25, "{q:?}"); } let old = y.p.clone(); y.regrid_far(0.08, 0.22, 0.12, 6., 0.05); assert_eq!(y.p, old);
        let g = fun(&y.p, &y.c); for q in p.iter().filter(|q| **q < y.p[n - 3]) { assert!((g.at(q * q) / f(q) - 1.).abs() < 5e-5, "p {q}: {} {}", g.at(q * q), f(q)); } }
    /// An inserted node stands in the middle in ln(z + near) for any near, and the values at it are from the same curve.
    #[test]
    fn insert_near() { for near in [NEAR, 0.05] { let p: Vec<f64> = (0..40).map(|i| (near * ((0.16 * i as f64).exp() - 1.)).sqrt()).collect(); let f = |p: &f64| 0.2 / (1. + p * p); let mut y = Y { w: 1., c: p.iter().map(f).collect(), d: p.iter().map(|p| -f(p)).collect(), p: p.clone(), g: vec![] }; y.regrid_at(0.1, f64::INFINITY, 0., near); assert_eq!(y.p.len(), 79); for (i, q) in y.p.iter().enumerate() { assert!((q * q - near * ((0.08 * i as f64).exp() - 1.)).abs() < 1e-9 * (1. + q * q)); assert!((y.c[i] - f(q)).abs() < 2e-4 && (y.d[i] + f(q)).abs() < 2e-4); } } }
    /// Inside a step: the ends are exact, the error with both rates falls 16 times at a twice smaller step, with the first one only 8 times.
    #[test]
    fn inside() { let at = |t: f64| Y { p: vec![0., t.exp()], w: 0.3 * (2. * t).exp() * (1. + t.sin()), c: vec![t.cos(); 2], d: vec![(1.3 * t).sin(); 2], g: vec![vec![t.exp(); 2]] }; let v = |t: f64| V { w: 2. * at(t).w + 0.3 * (2. * t).exp() * t.cos(), c: vec![-t.sin(); 2], d: vec![1.3 * (1.3 * t).cos(); 2], g: vec![vec![t.exp(); 2]] }; let far = |a: &Y, b: &Y| (a.w - b.w).abs().max((a.c[1] - b.c[1]).abs()).max((a.d[0] - b.d[0]).abs()).max((a.g[0][1] - b.g[0][1]).abs()).max((a.p[1] - b.p[1]).abs());
        for (last, least) in [(true, 13.), (false, 6.5)] { let miss = |h: f64, x: f64| far(&within(&at(0.), &at(h), h, &v(0.), last.then(|| v(h)).as_ref(), x * h), &at(x * h)); assert!(miss(0.2, 0.) < 1e-14 && miss(0.2, 1.) < 1e-14); let (a, b) = (miss(0.2, 0.5), miss(0.1, 0.5)); assert!(a / b > least && a < 1e-3, "{last}: {a} {b}"); } }
    /// The same problem for step5: the error falls 32 times or faster at a twice smaller step, the rate at the end is the rate at the new point, and the estimate is larger than the error.
    #[test]
    fn order5() { let p0: Vec<f64> = (0..9).map(|i| 0.2 * i as f64).collect(); let rate = |y: &Y| Some((V { w: 2. * y.w, c: y.p.iter().zip(&y.c).map(|(p, c)| -p * p * c).collect(), d: y.d.clone(), g: vec![] }, [0.; 2])); let e = 1f64.exp(); let big = |y: &Y| p0.iter().enumerate().fold(0f64, |m, (i, p)| m.max((y.c[i] - (1. + p) * (-p * p * (e * e - 1.) / 2.).exp()).abs()));
        let run = |n: usize| { let mut y = Y { p: p0.clone(), w: 0.02, c: p0.iter().map(|p| 1. + p).collect(), d: vec![-0.03; 9], g: vec![] }; let mut k = rate(&y).unwrap().0; let mut est = 0.; for _ in 0..n { let (x, one, (v, _)) = step5(&y, 1. / n as f64, &k, &rate).unwrap(); est += x.c.iter().zip(&one.c).fold(0f64, |m, (a, b)| m.max((a - b).abs())); let u = rate(&x).unwrap().0; assert!((u.w - v.w).abs() < 1e-14 && u.c.iter().zip(&v.c).all(|(a, b)| (a - b).abs() < 1e-12)); (y, k) = (x, v); } assert!((y.w / 0.02 / (e * e) - 1.).abs() < 1e-3); (big(&y), est) };
        let (a, b) = (run(16), run(32)); assert!(a.0 / b.0 > 24., "{} {}", a.0, b.0); assert!(a.1 > a.0 && b.1 > b.0); }
    /// Problem with a known answer: dC/dtau = -z C, dD/dtau = D, dw/dtau = 2 w at constant physical p. The error per unit tau falls 16 times at a twice smaller step, the nodes move as e^tau.
    #[test]
    fn order() { let p0: Vec<f64> = (0..9).map(|i| 0.2 * i as f64).collect(); let rate = |y: &Y| Some((V { w: 2. * y.w, c: y.p.iter().zip(&y.c).map(|(p, c)| -p * p * c).collect(), d: y.d.clone(), g: vec![] }, [0.; 2]));
        let run = |n: usize| { let mut y = Y { p: p0.clone(), w: 0.02, c: p0.iter().map(|p| 1. + p).collect(), d: vec![-0.03; 9], g: vec![] }; let h = 1. / n as f64; for _ in 0..n { y = step(&y, h, &rate).unwrap().0; } let e = 1f64.exp(); let mut m = [(y.w / 0.02 / (e * e) - 1.).abs(), 0., (y.d[4] / -0.03 / e - 1.).abs()]; for (i, p) in p0.iter().enumerate() { assert!((y.p[i] - p * e).abs() < 1e-12); m[1] = f64::max(m[1], (y.c[i] - (1. + p) * (-p * p * (e * e - 1.) / 2.).exp()).abs()); } m };
        let (a, b) = (run(60), run(120)); for i in 0..3 { let r = a[i] / b[i]; assert!((r - 16.).abs() < 2. && b[i] < 1e-5, "{i}: {r} {}", b[i]); } }
    /// New nodes lie on the same function, the top one stays not below HIGH, a known dip of the denominator is found.
    #[test]
    fn nodes() { let p: Vec<f64> = (0..90).map(|i| (NEAR * ((0.16 * i as f64).exp() - 1.)).sqrt()).collect(); let c = |z: f64| 0.2 / (1. + z); let d = |z: f64| -0.8 * z / (9. + z * z) / 3.; let mut y = Y { w: 0.15, c: p.iter().map(|p| c(p * p)).collect(), d: p.iter().map(|p| d(p * p)).collect(), p: p.iter().map(|p| p * 1.3).collect(), g: vec![] }; y.c = y.p.iter().map(|p| c(p * p)).collect(); y.d = y.p.iter().map(|p| d(p * p)).collect(); let old = y.p.len(); y.regrid(0.11); assert!(y.p.len() > old && y.p[y.p.len() - 1] >= HIGH && y.p.windows(2).all(|q| q[1] > q[0]));
        for (i, p) in y.p.iter().enumerate() { assert!((y.c[i] - c(p * p)).abs() < 2e-4 && (y.d[i] - d(p * p)).abs() < 1e-4, "{p}: {} {}", y.c[i] - c(p * p), y.d[i] - d(p * p)); } let (m, at) = y.margin(); let want = (1300..400000).map(|i| { let z = 0.005 * i as f64; 1. + z * d(z) / y.w }).fold(f64::INFINITY, f64::min); assert!((m - want).abs() < 2e-3, "{m} {want} at {at}"); }
    /// Full right-hand side on sparse tables: the point stands (the rate at constant p / k is zero to the accuracy of the spline of the known parts, 1e-7), above the last momentum too, and near it the rate at the loop momenta is the direct sum of the loops without subtractions and added terms of the known parts.
    #[test]
    fn point() { let ib = 4. / -998.; let at = vec![0.1, 0.2, 0.4, 0.8, 1.6]; let tb: Vec<[Table; 2]> = at.iter().map(|p| [1, 0].map(|w| (*shared(*p, w, ib, 0.2)).clone())).collect(); let p: Vec<f64> = (0..70).map(|i| (NEAR * ((0.16 * i as f64).exp() - 1.)).sqrt()).collect(); let (c, d) = (|z: f64| 0.2 * (1. + 5. * z).powf(-0.4), |z: f64| -0.03 / (1. + z).powi(2));
        let y = |e: f64| { let mut q: Vec<f64> = p.iter().copied().filter(|p| at.iter().all(|a| (p / a - 1.).abs() > 0.04)).chain(at.iter().copied()).collect(); q.sort_by(f64::total_cmp); Y { w: 0.022 * (1. + e), c: q.iter().map(|p| c(p * p) + e * (-p * p).exp()).collect(), d: q.iter().map(|p| d(p * p) - 0.1 * e * (-p * p).exp()).collect(), p: q, g: vec![] } };
        let (a, b) = (y(0.), y(0.02)); let q = Run::new(at.clone(), tb, ib, 4, 1., false, a.state()); let v = q.flat(&a); let hi = at.len() - 1; let n = a.p.iter().filter(|p| **p <= at[hi]).count(); let m = a.p.len(); for i in (0..1 + n).chain(1 + m..1 + m + n) { assert!(v[i].abs() < 3e-6, "{i}: {}", v[i]); }
        let v = q.rate(&b).unwrap().0; let s = |x: &State| q.sums(x, &[0.]).unwrap().s; let (s1, s0) = (s(&b.state()), s(&a.state())); for (i, p) in at.iter().enumerate() { let j = b.p.iter().position(|x| (x - p).abs() < 1e-9).unwrap(); for (k, (v, f, r)) in [(&v.c, &q.star.c, 576.), (&v.d, &q.star.d, -960.)].into_iter().enumerate() { let want = 2. * p * p * f.jet(&var(p * p))[1] + (s1[i + k * 5] - s0[i + k * 5]) / (r * Q); assert!((v[j] - want).abs() < 2e-5 * (1. + want.abs()), "p {p}, {k}: {} {want}", v[j]); } }
        for (i, v) in q.flat(&a)[1..1 + 2 * m].iter().enumerate() { assert!(v.abs() < 3e-6, "tail, {i}: {v}"); } }
    /// Running eta of matter: at the point there is no added term; near it it equals the difference of charged at the eta of the state and of the point; at large w eta go to zero as 1 / w.
    #[test]
    fn running() { let ib = 4. / -998.; let at = vec![0.1, 0.2, 0.4, 0.8, 1.6]; let tb = || at.iter().map(|p| [1, 0].map(|w| (*shared(*p, w, ib, 0.2)).clone())).collect::<Vec<_>>(); let p: Vec<f64> = (0..70).map(|i| (NEAR * ((0.16 * i as f64).exp() - 1.)).sqrt()).chain(at.iter().copied()).collect(); let mut p = p; p.sort_by(f64::total_cmp); p.dedup_by(|a, b| (*a / *b - 1.).abs() < 0.03);
        for a in &at { let i = p.iter().position(|x| (x / a - 1.).abs() < 0.031).unwrap(); p[i] = *a; } let y = |w: f64| Y { w, c: p.iter().map(|p| 0.2 * (1. + 5. * p * p).powf(-0.4)).collect(), d: p.iter().map(|p| -0.03 / (1. + p * p).powi(2)).collect(), p: p.clone(), g: vec![] };
        let (a, b) = (y(0.022), y(0.03)); let q = Run::new(at.clone(), tb(), ib, 4, 1., false, a.state()); let e = Run::new(at.clone(), tb(), ib, 4, 1., false, a.state()).with_eta(); let (va, vb, v0) = (e.rate(&a).unwrap().0, e.rate(&b).unwrap().0, q.rate(&b).unwrap().0); assert!(va.w.abs() < 1e-9 && va.w == q.rate(&a).unwrap().0.w);
        let (x, z) = ({ let d = e.eta.as_ref().unwrap(); d.eta(&b.state()) }, e.eta.as_ref().unwrap().eta(&a.state())); assert!(x.a < 0. && z.a < x.a); let zs: Vec<f64> = at.iter().map(|p| p * p).collect(); let m = |e: higgs::Eta| kern::consts::charged(&[2., 2.], [4., 12., 24.], &zs, [e.phi, e.psi, e.a]); let (m1, m0) = (m(x), m(z)); assert!((vb.w - v0.w - (m1[1] - m0[1]) / (96. * Q)).abs() < 1e-9);
        for (i, p0) in at.iter().enumerate() { let j = p.iter().position(|x| x == p0).unwrap(); for (g, h, u, k) in [(&vb.c, &v0.c, 576., 3), (&vb.d, &v0.d, -960., 9)] { let want = (m1[k + i] - m0[k + i]) / (u * Q); assert!((g[j] - h[j] - want).abs() < 1e-7 + 1e-6 * want.abs(), "{p0}: {} {want}", g[j] - h[j]); } }
        let (f, g) = (e.eta.as_ref().unwrap().eta(&y(100.).state()), e.eta.as_ref().unwrap().eta(&y(200.).state())); assert!(f.a.abs() < 0.01 && (f.a / g.a - 2.).abs() < 0.1, "{} {}", f.a, g.a); }
    /// J0 = 2.6361163670 at a = 1 and 3.7497995055 at a = 2 (docs/formulas.md, 2.1).
    #[test]
    fn matter_known() { for (a, j) in [(1., 2.6361163670), (2., 3.7497995055)] { assert!((matter(a) / 2. - j).abs() < 1e-6, "{a}: {}", matter(a) / 2.); } }
}
