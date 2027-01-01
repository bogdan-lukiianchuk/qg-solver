//! Common system with corrected vertices and field lines inside loops. The loops are decomposed into ready parts (psicurv::direct::kernel), so a step costs fractions of a second and different closures can be compared.
use super::*; use psicurv::direct::kernel::{Found, Kernel, Rule, Shapes, Sources, Table, WORN};
fn packed(z: &[f64], s: &Sources) -> Tables { Tables { two: std::array::from_fn(|e| Source { z: z.to_vec(), b: s.two[e].clone() }), z: z.to_vec(), one: std::array::from_fn(|e| (s.one[e].clone(), s.zero[e])) } }
/// Loop parts for all solutions.
pub fn kernels(cs: &[Case], net: Net, nt: usize) -> Vec<Kernel> { Kernel::new(&cs.iter().map(|c| c.p.clone()).collect::<Vec<_>>(), net.n, (net.nr, net.na), (net.nr + 1, net.na + 2), nt) }
/// System at eta as numbers (without forms): the exchange and the exchange of two gravitons are linear in the field eta, so they are computed once - at zero and at each eta = 1. The same as solve with forms: false.
pub struct Light { at: [Add; 4], pub parts: Parts }
/// eta (phi, ψ, A), y'/y and shifts, as in Answer::add.
#[derive(Clone, Copy, Debug)]
pub struct Found4 { pub eta: [f64; 3], pub yuk: f64, pub add: [Add; 5] }
impl Light {
    pub fn new(k: &Kit, c: &Case, w: Parts) -> Light {
        assert!(!w.forms && w.fade == 0.); let leg = |z: f64| line(&c.p, z, Rate::Full).map(|g| (1. / g.0, -g.1 / (g.0 * g.0))); let run = |e: [f64; 3]| -> Add { let v = k.plan.all_by(&Fields::default(), &|_| e, &leg, w.split || w.vertices, k.nt); let z = &k.z; let lim = |a: f64, b: f64| (z[2] * a - z[1] * b) / (z[2] - z[1]); let x = if w.pair { c.exchange(k, &e) } else { [0.; 4] }; std::array::from_fn(|i| if i < 3 { lim(v[0].eta[i], v[1].eta[i]) } else { lim(v[0].mass, v[1].mass) } + x[i]) };
        Light { at: [run([0.; 3]), run([1., 0., 0.]), run([0., 1., 0.]), run([0., 0., 1.])], parts: w }
    }
    /// Newton in (eta, vertex contribution to y'/y); None - did not converge.
    pub fn solve(&self, c: &Case, from: Option<&Found4>) -> Option<Found4> {
        let w = self.parts; let add = |e: &[f64; 3], y: f64| -> [Add; 5] { let no = [0.; 4]; [if w.vertices { c.vertices(e, y) } else { no }, if w.vertices { c.constant() } else { no }, no, if w.four { c.four } else { no }, if w.one != One::Off { c.swapped(e, y, w.one == One::Whole) } else { no }] };
        let miss = |x: &[f64; 4]| -> [f64; 4] { let e = [x[0], x[1], x[2]]; let a = add(&e, x[3] + x[1] + 0.5 * x[0]); std::array::from_fn(|i| self.at[0][i] + (0..3).map(|k| e[k] * (self.at[1 + k][i] - self.at[0][i])).sum::<f64>() + a.iter().map(|a| a[i]).sum::<f64>() - x[i]) };
        let mut x = from.map_or([0.; 4], |f| [f.eta[0], f.eta[1], f.eta[2], f.yuk - f.eta[1] - 0.5 * f.eta[0]]); let mut m = miss(&x);
        // Jacobian: by differences at the start and when a step with it hardly helped, in between - Broyden updates
        let mut jac: Option<[[f64; 4]; 4]> = None; let mut fresh = false;
        for _ in 0..40 { let size = |m: &[f64; 4]| m.iter().map(|x| x.abs()).fold(0., |a: f64, b| if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }); if size(&m) < 1e-10 { let e = [x[0], x[1], x[2]]; let y = x[3] + x[1] + 0.5 * x[0]; return Some(Found4 { eta: e, yuk: y, add: add(&e, y) }); }
            let h = 1e-5; let col = *jac.get_or_insert_with(|| { fresh = true; std::array::from_fn(|k| { let mut y = x; y[k] += h; let b = miss(&y); std::array::from_fn(|i| (b[i] - m[i]) / h) }) }); let d = loops::func::solve((0..4).map(|i| (0..4).map(|k| col[k][i]).collect()).collect(), m.iter().map(|x| -x).collect());
            // the step is shortened until the residual falls; with the old Jacobian - not more than one attempt
            let old = size(&m); let mut t = 1.; loop { let y: [f64; 4] = std::array::from_fn(|i| x[i] + t * d[i]); let n = miss(&y); let down = size(&n) < old; if down && (fresh || size(&n) < 0.3 * old) { let (s, r): ([f64; 4], [f64; 4]) = (std::array::from_fn(|i| y[i] - x[i]), std::array::from_fn(|i| n[i] - m[i])); let ss = s.iter().map(|s| s * s).sum::<f64>(); let j = jac.as_mut().unwrap(); let gap: [f64; 4] = std::array::from_fn(|i| r[i] - (0..4).map(|k| j[k][i] * s[k]).sum::<f64>()); for k in 0..4 { for i in 0..4 { j[k][i] += gap[i] * s[k] / ss; } } fresh = false; x = y; m = n; break; } if !fresh { jac = None; if down { x = y; m = n; } break; } t *= 0.5; if t < 1e-3 { return None; } } }
        None
    }
}
pub struct Woven { /** y'/y by steps: 0 - without corrections inside the loops or with the corrections from */ pub yuk: Vec<f64>, pub miss: Vec<f64>, /** whether it converged within the allotted steps */ pub done: bool, pub answer: Option<Found4>, /** found corrections */ pub shapes: Option<Table>, /** constants at p = 0 at the last step */ pub start: Option<Start> }
/// Fixed point by Anderson acceleration; stop when y'/y and the residual of the corrections have settled (tol and 100 tol).
pub fn solve_woven(light: &Light, c: &Case, kern: &Kernel, rule: &Rule, turns: usize, tol: f64, nt: usize) -> Woven { solve_added(light, c, kern, rule, turns, tol, nt, None) }
/// Addition to the sources at a node: one-h vertex (PARTS) and fields [Yukawa, ψ, phi]; two-h vertex [spin 2, scalar][Yukawa, ψ, phi].
#[derive(Clone, Copy, Default, Debug)]
pub struct Extra { pub one: [f64; 8], pub two: [[f64; 3]; 2] }
/// Additions to the sources over z nodes and to the constants at p = 0.
#[derive(Clone, Default, Debug)]
pub struct Added { pub at: Vec<Extra>, pub start: Start }
#[allow(clippy::too_many_arguments)]
pub fn solve_added(light: &Light, c: &Case, kern: &Kernel, rule: &Rule, turns: usize, tol: f64, nt: usize, extra: Option<&Added>) -> Woven { solve_from(light, c, kern, rule, turns, tol, nt, extra, None) }
/// The same, from - corrections to start from: ones found at close sources reduce the number of steps.
#[allow(clippy::too_many_arguments)]
pub fn solve_from(light: &Light, c: &Case, kern: &Kernel, rule: &Rule, turns: usize, tol: f64, nt: usize, extra: Option<&Added>, from: Option<&Table>) -> Woven {
    let packed = |z: &[f64], s: &Sources| -> Tables { let mut t = packed(z, s); if let Some(x) = extra { for e in 0..3 { for (i, x) in x.at.iter().enumerate() { for k in 0..8 { t.one[e].0[i][k] += x.one[k]; } for w in 0..2 { for k in 0..3 { t.two[e].b[i][w][k] += x.two[w][k]; } } } } } t };
    let held = |s: Start| extra.map_or(s, |x| Start { one: std::array::from_fn(|i| s.one[i] + x.start.one[i]), two: std::array::from_fn(|i| s.two[i] + x.start.two[i]) });
    let mut own = c.clone(); let mut src = kern.sources(from.map(|t| (t, rule)), nt); own.src = packed(&kern.z, &src); own.soft = src.soft; own.start = c.start.map(|_| held(src.start)); let mut out = Woven { yuk: vec![], miss: vec![], done: false, answer: light.solve(&own, None), shapes: None, start: own.start }; let mut g: Vec<Table> = vec![]; let mut mix: Vec<f64> = vec![]; let mut r: Vec<Vec<f64>> = vec![];
    let at = |g: &[Table], mix: &[f64], z: f64| -> Shapes { if g.is_empty() { return from.map_or([0.; WORN], |t| t.at(z)); } let mut o = [0.; WORN]; for (g, m) in g.iter().zip(mix) { if *m != 0. { let x = g.at(z); for i in 0..WORN { o[i] += m * x[i]; } } } o };
    for turn in 0..=turns {
        let Some(a) = &out.answer else { break }; out.yuk.push(a.yuk); let (one, two) = own.ends(&a.eta, a.yuk); let e = a.eta; let shear: Vec<f64> = (0..kern.z.len()).map(|i| src.shear[0][i] + e[1] * (src.shear[1][i] - src.shear[0][i]) + e[0] * (src.shear[2][i] - src.shear[0][i])).collect(); let mut f = Found::new(one, two, &kern.z, &shear, e[1] + 0.5 * own.eh); if let Some(x) = own.rest() { f.start = x; } let f = Table::new(TOP * TOP, &|z| f.at(z));
        let (mut d, mut size) = (vec![], 0.); for (z, w) in probe() { let (n, o) = (f.at(z), at(&g, &mix, z)); for i in 0..WORN { d.push(w * (n[i] - o[i])); size += (w * n[i]).powi(2); } } let miss = (d.iter().map(|x| x * x).sum::<f64>() / size.max(1e-300)).sqrt(); out.miss.push(miss); g.push(f); r.push(d);
        let y = &out.yuk; let done = settled(y, miss, tol); mix = blend(&r); let t = Table::new(TOP * TOP, &|z| rule.held(z, &|z| at(&g, &mix, z))); if done || turn == turns { out.done = done; out.shapes = Some(t); break; }
        src = kern.sources(Some((&t, rule)), nt); own.src = packed(&kern.z, &src); own.soft = src.soft; own.start = c.start.map(|_| held(src.start)); let next = light.solve(&own, out.answer.as_ref()); out.answer = next; out.start = own.start;
    }
    out
}
