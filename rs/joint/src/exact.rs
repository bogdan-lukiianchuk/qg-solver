//! Corrected vertices with the exact part: Z of the fields and the Yukawa as functions of momentum enter the loop with all vertices of the covariant action (psicurv::direct::{exact, spin}), and only the remainder by the transition rule.
use super::{woven::*, *}; use psicurv::direct::{bundle::{self, Lines}, exact, kernel::*, spin};
/// Poles M and coefficients c: f(z) = sum c z / (z + M).
const MS: [f64; 6] = [0.15, 0.8, 4., 20., 100., 600.];
fn fit(f: &dyn Fn(f64) -> f64) -> Vec<(f64, f64)> { let zs: Vec<f64> = (0..48).map(|i| 0.01 * 1.25f64.powi(i)).filter(|z| *z < 290.).collect(); let a = |z: f64, j: usize| z / (z + MS[j]); let n = MS.len(); let m = (0..n).map(|i| (0..n).map(|j| zs.iter().map(|z| a(*z, i) * a(*z, j)).sum::<f64>() + if i == j { 1e-5 } else { 0. }).collect()).collect(); let b = (0..n).map(|i| zs.iter().map(|z| a(*z, i) * f(*z)).sum()).collect(); loops::func::solve(m, b).into_iter().zip(MS).collect() }
/// Covariant action with the found Z and Y.
pub fn act(t: &Table) -> (exact::Act, spin::Act) { (exact::Act { z: fit(&|z| t.at(z)[ZF]) }, spin::Act { z: fit(&|z| t.at(z)[ZP]), y: fit(&|z| t.at(z)[YUK]) }) }
/// Corrections to the vertices that the action itself gives in the limit of a slow field and for p = -q.
pub fn shapes_of(f: &exact::Act, s: &spin::Act) -> Table { Table::new(TOP * TOP * 4., &|z| { let (a, (b, two)) = (exact::shapes(f, z), spin::slow(s, z)); let sum = |l: &[(f64, f64)]| l.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>(); let mut o = [0.; WORN]; o[ZF] = sum(&f.z); o[ZP] = sum(&s.z); o[YUK] = sum(&s.y); o[BEND] = s.z.iter().map(|(c, m)| c * z * m / (z + m).powi(2)).sum(); o[R] = a[0]; [o[MASS], o[A], o[ALONG], o[ACROSS], o[SHEAR]] = b; for w in 0..2 { o[PAIR + w] = two[w][0]; o[TWO + 2 * w] = two[w][1]; o[TWO + 2 * w + 1] = a[1 + w]; } o }) }
/// Exact loop minus the same by the rule, at the z nodes and in the constants at p = 0. The rule itself has Z on the field line only in first order, and the tadpole with h0 has a direction-averaged tensor.
pub fn extra(p: &Point, k: &Kernel, rule: &Rule, f: &exact::Act, s: &spin::Act, base: &[Extra], grid: &Grid, nt: usize) -> Added { let got = whole(p, grid, f, s, nt); let t = shapes_of(f, s); let (x, y) = (k.sources(Some((&t, rule)), nt), k.sources(None, nt)); let at = (0..k.z.len()).map(|i| { let mut o = Extra::default(); for j in 0..8 { o.one[j] = got[i].one[j] - base[i].one[j] - (x.one[0][i][j] - y.one[0][i][j]); } for w in 0..2 { for j in 0..3 { o.two[w][j] = got[i].two[w][j] - base[i].two[w][j] - (x.two[0][i][w][j] - y.two[0][i][w][j]); } } o }).collect(); Added { at, start: k.still_gap((&t, rule), f, s, nt) } }
/// Graviton line at all kernel nodes: independent of the corrections, so one for all passes and rules.
pub struct Grid { nodes: Vec<Lines>, /** limit p -> 0, common to the tops of all nodes */ low: Lines, ups: Vec<f64> }
impl Grid {
    pub fn new(p: &Point, k: &Kernel, net: (usize, usize), nt: usize) -> Grid { let ups: Vec<f64> = k.z.iter().map(|z| TOP + z.sqrt()).collect(); Grid { nodes: k.z.iter().zip(&ups).enumerate().map(|(i, (z, up))| Lines::mesh(p, (i > 0, true), z.sqrt(), *up, net, nt)).collect(), low: Lines::low(p, 1e-3, &ups, net, nt), ups } }
    pub fn bytes(&self) -> usize { self.nodes.iter().chain([&self.low]).map(|l| l.bytes()).sum() }
}
/// Sources of the exact loops: one h and fields - B(z) - B(0) at a common top, two h - B(z).
pub fn whole(p: &Point, g: &Grid, f: &exact::Act, s: &spin::Act, nt: usize) -> Vec<Extra> {
    let acts = (Some(f), Some(s)); let at = |l: &Lines| -> Vec<Extra> { let fields = bundle::fields(p, acts, l.l, &l.pts, nt); bundle::loops(p, acts, l, nt).into_iter().zip(fields).map(|((a, b), c)| Extra { one: [b[0], b[1], b[2], b[3], a[0], c[1], c[2], c[0]], two: [[b[4], b[5], a[1]], [b[6], b[7], a[2]]] }).collect() };
    let low = at(&g.low); g.nodes.iter().zip(&g.ups).enumerate().map(|(i, (l, up))| { let mut o = Extra::default(); for x in at(l) { for j in 0..8 { o.one[j] += x.one[j]; } for w in 0..2 { for j in 0..3 { o.two[w][j] += x.two[w][j]; } } } if i == 0 { o.one = [0.; 8]; } else { for (x, (q, _)) in low.iter().zip(&g.low.pts) { if q[2].hypot(q[3]) < *up { for j in 0..8 { o.one[j] -= x.one[j]; } } } } o }).collect()
}
/// Change of the graviton lines under a shift of the h^3 vertex (Point::lift) and exact loops with it without corrections to the fields. Everything is linear in the shift, so unit shifts are enough: mix.
pub struct Moves { nodes: Vec<Lines>, low: Lines, /** loops with fields without corrections: sums at nodes; at points low */ bare: [Vec<Extra>; 2] }
fn moved_loops(p: &Point, f: &exact::Act, s: &spin::Act, l: &Lines, nt: usize) -> Vec<Extra> { bundle::loops(p, (Some(f), Some(s)), l, nt).into_iter().map(|(a, b)| Extra { one: [b[0], b[1], b[2], b[3], a[0], 0., 0., 0.], two: [[b[4], b[5], a[1]], [b[6], b[7], a[2]]] }).collect() }
impl Extra { /// self += c x
    pub fn add(&mut self, c: f64, x: &Extra) { for (o, x) in self.one.iter_mut().chain(self.two.iter_mut().flatten()).zip(x.one.iter().chain(x.two.iter().flatten())) { *o += c * x; } } }
fn total_of(x: Vec<Extra>) -> Extra { let mut o = Extra::default(); for x in &x { o.add(1., x); } o }
impl Moves {
    /// p - state with shift, base - without it.
    pub fn new(p: &Point, base: &Point, k: &Kernel, net: (usize, usize), nt: usize) -> Moves {
        let ups: Vec<f64> = k.z.iter().map(|z| TOP + z.sqrt()).collect(); let less = |f: &dyn Fn(&Point) -> Lines| Lines::sum(&[(&f(p), 1.), (&f(base), -1.)]); let nodes: Vec<Lines> = k.z.iter().zip(&ups).enumerate().map(|(i, (z, up))| less(&|p| Lines::mesh(p, (i > 0, true), z.sqrt(), *up, net, nt))).collect(); let low = less(&|p| Lines::low_both(p, 1e-3, &ups, net, nt));
        let (f, s) = (exact::Act::default(), spin::Act::default()); let bare = [nodes.iter().map(|l| total_of(moved_loops(base, &f, &s, l, nt))).collect(), moved_loops(base, &f, &s, &low, nt)]; Moves { nodes, low, bare }
    }
    pub fn mix(units: &[Moves], c: &[f64]) -> Moves { assert!(units.len() == c.len()); let sum = |f: &dyn Fn(&Moves) -> &Lines| Lines::sum(&units.iter().zip(c).map(|(u, c)| (f(u), *c)).collect::<Vec<_>>()); let bare = [0, 1].map(|w| (0..units[0].bare[w].len()).map(|i| { let mut o = Extra::default(); for (u, c) in units.iter().zip(c) { o.add(*c, &u.bare[w][i]); } o }).collect()); Moves { nodes: (0..units[0].nodes.len()).map(|i| sum(&|u| &u.nodes[i])).collect(), low: sum(&|u| &u.low), bare } }
}
/// Change of extra under a shift of the h^3 vertex; ks - kernels without the shift and with it (fixed or moved). The limit p -> 0 is subtracted the same way as in the kernel: the sum of parts at point q with share share, for the Yukawa with one h - in full; the exact limit does not depend on the shift.
#[allow(clippy::too_many_arguments)]
pub fn extra_moved(p: &Point, by: &Moves, ks: [&Kernel; 2], rule: &Rule, f: &exact::Act, s: &spin::Act, nt: usize) -> Vec<Extra> {
    let Some(At::Limits(power)) = rule.two else { panic!("the limit residue is written for the Limits rule") }; let k = ks[0]; let at0: Vec<(f64, Extra)> = moved_loops(p, f, s, &by.low, nt).into_iter().zip(&by.bare[1]).zip(&by.low.pts).map(|((mut x, b), (q, _))| { x.add(-1., b); (q[2].hypot(q[3]), x) }).collect();
    let (t, zero) = (shapes_of(f, s), Table::new(TOP * TOP * 4., &|_| [0.; WORN])); let src = [(1, &t, -1.), (0, &t, 1.), (1, &zero, 1.), (0, &zero, -1.)].map(|(i, t, c)| (ks[i].sources(Some((t, rule)), nt), c));
    k.z.iter().enumerate().map(|(i, z)| { let up = TOP + z.sqrt(); let mut o = total_of(moved_loops(p, f, s, &by.nodes[i], nt)); o.add(-1., &by.bare[0][i]);
        for (q, a) in &at0 { if *q >= up { continue; } let c = share(q * q, *z, power); let whole = o.one[0] - a.one[0]; o.add(-c, a); o.one[0] = whole; }
        for (x, c) in &src { o.add(*c, &Extra { one: x.one[0][i][..8].try_into().unwrap(), two: x.two[0][i] }); } if i == 0 { o.one = [0.; 8]; } o }).collect()
}
/// Actions by which the "exact minus rule" addition is computed, from pass to pass. The addition oscillates around the answer, so the step length is taken from the last two residuals (Aitken); the fixed point itself does not depend on it. The poles are the same for all fits, only the weights change.
#[derive(Clone)]
pub struct Paces { pub at: (exact::Act, spin::Act), step: f64, last: Option<Vec<f64>> }
impl Paces {
    pub fn new(at: (exact::Act, spin::Act)) -> Paces { Paces { at, step: 1., last: None } }
    fn weights((f, s): &(exact::Act, spin::Act)) -> Vec<f64> { f.z.iter().chain(&s.z).chain(&s.y).map(|x| x.0).collect() }
    /// new - action of the solution obtained with the addition at self.at.
    pub fn next(&mut self, new: (exact::Act, spin::Act)) {
        let old = Self::weights(&self.at); let r: Vec<f64> = Self::weights(&new).iter().zip(&old).map(|(x, y)| x - y).collect();
        if let Some(r0) = &self.last { let (a, b) = r0.iter().zip(&r).fold((0., 0.), |(a, b), (x, y)| (a + x * (y - x), b + (y - x) * (y - x))); if b > 0. { self.step = (-self.step * a / b).clamp(0.3, 1.2); } }
        self.at = new; for ((x, o), r) in self.at.0.z.iter_mut().chain(self.at.1.z.iter_mut()).chain(self.at.1.y.iter_mut()).zip(old).zip(&r) { x.0 = o + self.step * r; } self.last = Some(r);
    }
}
/// To what accuracy to solve the intermediate passes: the next one starts from their corrections.
const MIDDLE: f64 = 2e-4;
/// Passes: solution, exact addition from its corrections, solution again. Returns the solution of each pass; the first is by the rule alone; each is called after each.
#[allow(clippy::too_many_arguments)]
pub fn passes(light: &Light, c: &Case, k: &Kernel, rule: &Rule, base: &[Extra], grid: &Grid, n: usize, nt: usize, each: &dyn Fn(&Woven)) -> Vec<Woven> {
    let mut o: Vec<Woven> = vec![]; let mut add: Option<Added> = None; let mut acts: Option<Paces> = None;
    for i in 0..=n {
        let w = solve_from(light, c, k, rule, 12, if i == 0 || i == n { 2e-5 } else { MIDDLE }, nt, add.as_ref(), o.last().and_then(|w| w.shapes.as_ref())); each(&w);
        if let (true, Some(t)) = (i < n, &w.shapes) { let new = act(t); match &mut acts { Some(a) => a.next(new), _ => acts = Some(Paces::new(new)) } let (f, s) = &acts.as_ref().unwrap().at; add = Some(extra(&c.p, k, rule, f, s, base, grid, nt)); }
        let stop = w.answer.is_none(); o.push(w); if stop { break; }
    }
    o
}
#[cfg(test)]
mod tests { use super::*;
    /// A map of weights that oscillates around the fixed point (multiplier -0.67, as for the addition in rs/ray): with its own step length it gets closer in 4 passes than plain ones in 12.
    #[test]
    fn paces() {
        let act = |w: &[f64]| (exact::Act { z: vec![(w[0], 0.2), (w[1], 3.)] }, spin::Act { z: vec![(w[2], 0.2)], y: vec![(w[3], 3.)] }); let fix = [0.3, -0.1, 0.05, 0.2]; let k = [-0.67, -0.6, -0.67, -0.5]; let g = |w: &[f64]| -> Vec<f64> { (0..4).map(|i| fix[i] + k[i] * (w[i] - fix[i])).collect() }; let far = |w: &[f64]| w.iter().zip(&fix).fold(0f64, |t, (a, b)| t.max((a - b).abs()));
        let mut p = Paces::new(act(&[0.; 4])); for _ in 0..4 { let w = Paces::weights(&p.at); p.next(act(&g(&w))); } let mut w = vec![0.; 4]; for _ in 0..12 { w = g(&w); } let got = far(&Paces::weights(&p.at)); assert!(got < far(&w) && got < 2e-3, "{got:.1e} {:.1e}", far(&w)); assert_eq!((p.at.0.z[1].1, p.at.1.y[0].1), (3., 3.));
    }
    /// Fitting the action from its own vertices returns the same vertices, although the scales M are different; for derivatives the threshold is wider.
    #[test]
    fn fitted() {
        let (f, s) = (exact::Act { z: vec![(-0.1, 1.5)] }, spin::Act { z: vec![(0.06, 3.)], y: vec![(-0.05, 1.)] }); let t = shapes_of(&f, &s); let (f, s) = act(&t); let g = shapes_of(&f, &s);
        for z in [0.03, 0.4, 2., 11., 90.] { let (x, y) = (g.at(z), t.at(z)); for i in 0..WORN { assert!((x[i] - y[i]).abs() < if [BEND, SLOPE, SLOPE + 1].contains(&i) { 3e-3 } else { 1e-3 }, "z {z} {i}: {} {}", x[i], y[i]); } }
    }
    /// Addition of the exact loops under a shift of the h^3 vertex: together with the kernel change - the difference of the loops themselves without the limit p -> 0, so at z -> 0 their sum vanishes; linear in the shift.
    #[test]
    fn extra_shifted() {
        let p = state(); let x = [0.05, -0.03, 0.4]; let lift = |c: f64| Point { lift: [x.map(|x| c * x), [0.; 3]], ..p.clone() }; let (a, b) = (lift(1.), lift(-2.)); let (net, nt) = ((2, 3), 4); let mut k = Kernel::new(&[p.clone(), a.clone(), b.clone()], 2, net, net, nt).into_iter(); let base = k.next().unwrap(); let [ka, kb] = [(); 2].map(|_| k.next().unwrap().fixed(&base));
        let (f, s) = (exact::Act { z: vec![(0.3, 0.6)] }, spin::Act { z: vec![(0.2, 0.9)], y: vec![(-0.4, 0.5)] }); let (f0, s0) = (exact::Act::default(), spin::Act::default()); let of = |q: &Moves, k: &Kernel| extra_moved(&p, q, [&base, k], &FULL, &f, &s, nt); let (ma, mb) = (Moves::new(&a, &p, &base, net, nt), Moves::new(&b, &p, &base, net, nt)); let (u, v) = (of(&ma, &ka), of(&mb, &kb)); let sum = of(&Moves::mix(&[ma, mb], &[0.5, 0.75]), &base.moved(&[ka.moved(&[], &[]), kb], &[0.5, 0.75])); let all = |x: &Extra| -> Vec<f64> { x.one.iter().chain(x.two.iter().flatten()).copied().collect() };
        let loops = |q: &Point, k: &Kernel| { let g = Grid::new(q, k, net, nt); (whole(q, &g, &f, &s, nt), whole(q, &g, &f0, &s0, nt)) }; let ((c, d), (e, g)) = (loops(&a, &ka), loops(&p, &base)); let (t, zero) = (shapes_of(&f, &s), Table::new(TOP * TOP * 4., &|_| [0.; WORN])); let src = |k: &Kernel, t: &Table| k.sources(Some((t, &FULL)), nt); let [h, i, j, l] = [(&ka, &t), (&base, &t), (&ka, &zero), (&base, &zero)].map(|(k, t)| src(k, t)); let n = base.z.len(); let mut size = [0f64; 2];
        for m in 0..n { for (x, y) in all(&u[m]).into_iter().zip(all(&v[m])) { assert!((y + 2. * x).abs() < 1e-8 * (1. + x.abs()), "not linear: {x} {y}"); } for (x, y) in all(&u[m]).into_iter().zip(all(&sum[m])) { assert!((x + y).abs() < 1e-8 * (1. + x.abs()), "0,5 - 2 * 0,75 = -1: {x} {y}"); }
            // for the Yukawa with one h whole subtracts the limit in full: there the addition is simply a difference of differences
            if m > 0 { let y = |x: &[Extra]| x[m].one[0]; let k = |s: &Sources| s.one[0][m][0]; let need = y(&c) - y(&d) - y(&e) + y(&g) - (k(&h) - k(&i) - k(&j) + k(&l)); assert!(need.abs() > 1e-5 && (u[m].one[0] - need).abs() < 1e-6 * need.abs(), "Yukawa: {} {need}", u[m].one[0]); for n in 5..8 { assert!(c[m].one[n] == e[m].one[n], "fields do not depend on the shift"); } }
            for w in 0..2 { for q in 0..3 { let plain = c[m].two[w][q] - d[m].two[w][q] - e[m].two[w][q] + g[m].two[w][q]; let sum = u[m].two[w][q] + h.two[0][m][w][q] - i.two[0][m][w][q] - j.two[0][m][w][q] + l.two[0][m][w][q]; if m == 0 { size[0] = size[0].max(plain.abs()); assert!(sum.abs() < 1e-7 + 2e-3 * plain.abs(), "z -> 0: {sum} of {plain}"); } else { size[1] = size[1].max(sum.abs()); } } } }
        assert!(size[0] > 1e-5 && size[1] > 1e-3, "{size:?}");
    }
    fn small() -> [(&'static str, exact::Act, spin::Act); 3] { let e = 1e-2; let l = || vec![(e, 0.6)]; let (f, s) = (exact::Act::default(), spin::Act::default()); [("Z ψ", f.clone(), spin::Act { z: l(), ..s.clone() }), ("Z phi", exact::Act { z: l() }, s.clone()), ("Y", f, spin::Act { y: l(), ..s })] }
    fn state() -> Point { let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); psicurv::own::Own { m: 0.024, cubes: None, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: true }.point(1., -0.029) }
    /// Small Z ψ, Z phi and Y separately at p -> 0: the response of the vertices with two h by the rule is the same as for the exact loops, and other fields do not feel the correction. Per unit of correction; for phi with Z phi 6e-4 remains that is not from the grid, extra takes it on.
    #[test]
    fn limit() {
        let p = state(); let net = (3, 4); let k = &Kernel::new(std::slice::from_ref(&p), 1, net, net, 4)[0]; let y = k.sources(None, 4); let (f0, s0) = (exact::Act::default(), spin::Act::default()); let run = |f: &exact::Act, s: &spin::Act| -> [[f64; 3]; 2] { let (a, b) = (spin::loops_of(&p, s, (false, true), 1e-3, TOP, net, 4), exact::loops_of(&p, f, (false, true), 1e-3, TOP, net, 4)); [[a[4], a[5], b[1]], [a[6], a[7], b[2]]] }; let base = run(&f0, &s0);
        for (name, f, s) in small() { let t = shapes_of(&f, &s); let x = k.sources(Some((&t, &FULL)), 4); let g = run(&f, &s); for w in 0..2 { for j in 0..3 { let (a, b) = (100. * (x.two[0][0][w][j] - y.two[0][0][w][j]), 100. * (g[w][j] - base[w][j])); println!("{name} {w} {j}: rule {a:+.5} exact {b:+.5}"); assert!((a - b).abs() < [3e-4, 1e-3, 1e-4][small().iter().position(|x| x.0 == name).unwrap()], "{name} {w} {j}: {a} {b}"); } }
            let d = [100. * (x.start.one[0] - y.start.one[0]), 100. * (x.start.one[1] - y.start.one[1]), 100. * (x.start.two[2] - 0.5 * x.start.one[1] - y.start.two[2] + 0.5 * y.start.one[1])]; println!("  constants ψ, phi, phi with two h: {d:+.5?}"); if name != "Z phi" { assert!(d[1].abs() < 1e-6 && d[2].abs() < 1e-6, "{name}: {d:?}"); } if name == "Z phi" { assert!(d[0].abs() < 1e-6 && d[1].abs() > 1e-4, "{d:?}"); } }
    }
    /// Without corrections the exact loops together with the residue at p -> 0 are the kernel sources.
    #[test]
    fn bare() {
        let p = state(); let net = (2, 5); let k = &Kernel::new(std::slice::from_ref(&p), 2, net, net, 4)[0]; let (x, y) = (whole(&p, &Grid::new(&p, k, net, 4), &Default::default(), &Default::default(), 4), k.sources(None, 4)); for i in 0..k.z.len() { for j in 0..8 { let (a, b) = (x[i].one[j], y.one[0][i][j]); assert!((a - b).abs() < 2e-5, "{i} {j}: {a} {b}"); } for w in 0..2 { for j in 0..3 { let (a, b) = (x[i].two[w][j], y.two[0][i][w][j]); assert!((a - b).abs() < 2e-5, "hh {i} {w} {j}: {a} {b}"); } } }
    }
    /// The rule together with extra is the exact loops; without corrections extra is zero.
    #[test]
    fn added() {
        let p = state(); let net = (2, 3); let k = &Kernel::new(std::slice::from_ref(&p), 2, net, net, 4)[0]; let (_, f, _) = &small()[1]; let s = &spin::Act { z: small()[0].2.z.clone(), y: small()[2].2.y.clone() }; let (f0, s0) = (exact::Act::default(), spin::Act::default()); let grid = &Grid::new(&p, k, net, 4); let base = whole(&p, grid, &f0, &s0, 4); let got = whole(&p, grid, f, s, 4); let e = extra(&p, k, &FULL, f, s, &base, grid, 4); let none = extra(&p, k, &FULL, &f0, &s0, &base, grid, 4); let t = shapes_of(f, s); let (x, y) = (k.sources(Some((&t, &FULL)), 4), k.sources(None, 4));
        for i in 0..k.z.len() { for j in 0..8 { let a = x.one[0][i][j] - y.one[0][i][j] + e.at[i].one[j]; let b = got[i].one[j] - base[i].one[j]; assert!((a - b).abs() < 1e-9 && none.at[i].one[j].abs() < 1e-12, "{i} {j}: {a} {b}"); assert!(i > 0 || b == 0., "residue at p = 0"); } for w in 0..2 { for j in 0..3 { let a = x.two[0][i][w][j] - y.two[0][i][w][j] + e.at[i].two[w][j]; let b = got[i].two[w][j] - base[i].two[w][j]; assert!((a - b).abs() < 1e-9 && none.at[i].two[w][j].abs() < 1e-12, "hh {i} {w} {j}: {a} {b}"); } } }
    }
}
