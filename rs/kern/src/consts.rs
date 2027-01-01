//! const.txt: nodes, set of functions and its pseudoinverse, sphere fits in x, continuation to small z, matter contribution. Lines of the previous file that are not here (FP_, EIG_, GROW_, LAM_) are carried over as they are.
use crate::{num::{gauss, lsq}, sphere::{scale, x2}};
use std::fmt::Write;

pub const PS12: [f64; 12] = [0.5, 0.65, 0.8, 1., 1.25, 1.6, 2., 2.5, 3.2, 4.2, 5.5, 7.5];
const PO: [f64; 4] = [3., 9., 27., 80.];
const GA: [(f64, f64); 8] = [(0., 2.5), (0., 4.5), (0., 7.), (0., 10.), (4., 1.8), (6., 2.2), (8.5, 3.), (12., 4.)];
/// Set function: 0 - one, 1..4 - poles, then bells.
pub fn bas(i: usize, z: f64) -> f64 { if i == 0 { 1. } else if i <= 4 { 1. / (1. + z / PO[i - 1]) } else { let (c, a) = GA[i - 5]; (-((z - c) / a).powi(2)).exp() } }
/// Regulator P = z + a [(1-l) e^{-z^n} + l e^{-z^3}] and dP = 2 r - 2 z r'.
pub fn gau(reg: &[f64], z: f64) -> (f64, f64) { let (a, n, l) = (reg[0], reg[1] as i32, reg.get(2).copied().unwrap_or(0.)); let (x, y) = (z.powi(n), z.powi(3)); (z + a * ((1. - l) * (-x).exp() + l * (-y).exp()), 2. * a * ((1. - l) * (-x).exp() * (1. + n as f64 * x) + l * (-y).exp() * (1. + 3. * y))) }
/// Matter contribution (scalars, vectors, Diracs) to the equations U, F, C(0), C(z_i), D(0), D(z_i).
pub fn matter(reg: &[f64], n: [f64; 3], p2: &[f64]) -> Vec<f64> { matter_by(reg, n, p2, 120) }
/// The same with a given quadrature order. At large z the integrand lives at the edges (t z < 5), so t = x^2 (3 - 2 x), the inner integral is exact (Panels); without the substitution 40 points erred at z = 289 by a factor of 1.3-2.
fn matter_by(reg: &[f64], n: [f64; 3], p2: &[f64], nq: usize) -> Vec<f64> {
    trace(&|z| { let (p, d) = gau(reg, z); d / p }, n, p2, nq, &gauss(300, 0., 30.))
}
/// Integrals A(y) = int_0^y W and B(y) = int_0^y s W ds on segments with a Gauss rule: the inner integral of the trace over r = s / y reduces to them, and the double sum at each z becomes a single one. The segments grow from zero (W with running eta changes there at z ~ 0.002, higgs::axis), up to z = 2 they are small because of the kinks of the third derivative of the eta spline, further FAR W is suppressed by the regulator (exp(-40) and less).
struct Panels { edge: Vec<f64>, rule: Vec<(f64, f64)> }
const FAR: f64 = 40.;
impl Panels {
    fn new() -> Panels { let mut edge = vec![0.]; edge.extend((0..62).map(|k| 0.0005 * 2f64.powf(k as f64 / 8.))); edge.extend((6..=100).map(|k| 0.02 * k as f64)); edge.extend((21..=80).map(|k| 0.1 * k as f64)); edge.sort_by(f64::total_cmp); edge.extend((9..=FAR as usize).map(|k| k as f64)); Panels { edge, rule: gauss(10, 0., 1.) } }
    /// Segment where y lies.
    fn at(&self, y: f64) -> usize { self.edge.partition_point(|e| *e <= y).max(1) - 1 }
    /// Nodes (s, weight) from the start of segment i to y; in the root of s, because for Weyl W contains sqrt(s).
    fn part(&self, i: usize, y: f64) -> impl Iterator<Item = (f64, f64)> + '_ { let a = self.edge[i].sqrt(); let l = y.sqrt() - a; self.rule.iter().map(move |(x, w)| { let q = a + l * x; (q * q, 2. * q * l * w) }) }
}
/// Nodes t = x^2 (3 - 2 x) of the trace: y = t (1 - t) z is the same for t and 1 - t, so half is taken.
fn halves(nq: usize) -> Vec<(f64, f64)> { gauss(nq, 0., 1.).iter().filter(|(x, _)| *x < 0.5 + 1e-9).map(|(x, w)| (x * x * (3. - 2. * x), w * 6. * x * (1. - x) * if *x > 0.5 - 1e-9 { 1. } else { 2. })).collect() }
/// Linear functional of W(z): trace of W(operator) over fields; line - nodes and weights in z for the equations U and F.
fn trace(w: &dyn Fn(f64) -> f64, n: [f64; 3], p2: &[f64], nq: usize, line: &[(f64, f64)]) -> Vec<f64> {
    let [s, v, d] = n; let f = 2. * d; let w0 = 0.5 * w(0.);
    let (q2, q1) = line.iter().fold((0., 0.), |(a, b), (z, g)| (a + g * z * w(*z), b + 0.5 * g * w(*z)));
    let gt = halves(nq); let pan = Panels::new(); let sum = |i: usize, y: f64| pan.part(i, y).fold((0., 0.), |(a, b), (s, g)| { let x = g * w(s); (a + x, b + s * x) }); let mut full = vec![(0., 0.)]; for i in 0..pan.edge.len() - 1 { let (a, b) = sum(i, pan.edge[i + 1]); let l = full[i]; full.push((l.0 + a, l.1 + b)); }
    let (mut c, mut e) = (vec![w0 * s], vec![w0 * (s + 6. * d + 12. * v)]);
    for z in p2 {
        let (mut i0, mut i1, mut i2) = (0., 0., 0.); for (t, a) in &gt { let y = t * (1. - t) * z; i0 += a * w(y); let i = pan.at(y); let (mut p, mut q) = full[i]; if y < FAR { let (a, b) = sum(i, y); p += a; q += b; } i1 += a * p; i2 += a * (y * p - q); }
        let (fr, fo, f) = (i2 / (z * z), i1 / (2. * z), i0); let g = f / 32. - fo / 4. - fr / 8.; let ru = -f / 4. + fo; let b = fr / 3. + g;
        c.push(36. * (s * b - d * (4. * (b + ru / 4. + f / 32.) - fo / 6.) + v * (4. * b + ru + f / 6. - fo / 3. - 2. * b)));
        e.push(60. * (s * 0.5 * fr - d * (2. * fr - fo) + v * (fr + f / 4. - 2. * fo)));
    }
    let mut o = vec![(s + 2. * v - 2. * f) * q2, (s - 4. * v + f) * q1]; o.extend(c); o.extend(e); o
}
/// Response of charged_run to eta: [field][output][m]; add(z, q, o) adds q f_b(z) to all m functions of the set, eta = sum of y_b f_b. The same nodes as in charged_run.
pub fn charged_lin(reg: &[f64], n: [f64; 3], p2: &[f64], m: usize, add: &(dyn Fn(f64, f64, &mut [f64]) + Sync), th: usize) -> Vec<Vec<Vec<f64>>> {
    let [s, v, d] = n; let boson = |z: f64| 1. - z / gau(reg, z).0; let weyl = |z: f64| 2. * (1. - (z / gau(reg, z).0).sqrt()); let line: Vec<(f64, f64)> = gauss(300, 0., 30f64.sqrt()).iter().map(|(x, g)| (x * x, 2. * x * g)).collect();
    let gt = halves(120); let pan = Panels::new(); let np = pan.edge.len();
    [(&boson as &(dyn Fn(f64) -> f64 + Sync), [s, 0., 0.]), (&weyl, [0., 0., d]), (&boson, [v, v, 0.])].iter().map(|(w, [s, v, d])| {
        let f = 2. * d; let zero = || vec![0.; m]; let (mut q2, mut q1, mut w0) = (zero(), zero(), zero()); for (z, g) in &line { let x = -w(*z); add(*z, g * z * x, &mut q2); add(*z, 0.5 * g * x, &mut q1); } add(0., -0.5 * w(0.), &mut w0); let k = |v: &[f64], q: f64| -> Vec<f64> { v.iter().map(|v| v * q).collect() };
        // A and B up to the start of each segment, by set functions
        let mut full = vec![[zero(), zero()]]; for i in 0..np - 1 { let mut l = full[i].clone(); for (s, g) in pan.part(i, pan.edge[i + 1]) { let x = -g * w(s); add(s, x, &mut l[0]); add(s, s * x, &mut l[1]); } full.push(l); }
        let row = |z: f64| -> [Vec<f64>; 2] { let (mut i0, mut i1, mut i2) = (zero(), zero(), zero()); let mut of = vec![(0., 0.); np]; for (t, a) in &gt { let y = t * (1. - t) * z; add(y, -a * w(y), &mut i0); let i = pan.at(y); of[i].0 += a; of[i].1 += a * y; if y < FAR { for (s, g) in pan.part(i, y) { let x = -a * g * w(s); add(s, x, &mut i1); add(s, (y - s) * x, &mut i2); } } }
            for ((p, q), [a, b]) in of.iter().zip(&full) { if *p == 0. { continue; } for j in 0..m { i1[j] += p * a[j]; i2[j] += q * a[j] - p * b[j]; } }
            let mut o = [zero(), zero()]; for j in 0..m { let (fr, fo, f) = (i2[j] / (z * z), i1[j] / (2. * z), i0[j]); let g = f / 32. - fo / 4. - fr / 8.; let ru = -f / 4. + fo; let b = fr / 3. + g; o[0][j] = 36. * (s * b - d * (4. * (b + ru / 4. + f / 32.) - fo / 6.) + v * (4. * b + ru + f / 6. - fo / 3. - 2. * b)); o[1][j] = 60. * (s * 0.5 * fr - d * (2. * fr - fo) + v * (fr + f / 4. - 2. * fo)); } o };
        let th = th.max(1); let mut got: Vec<(usize, [Vec<f64>; 2])> = std::thread::scope(|t| { let h: Vec<_> = (0..th).map(|j| { let row = &row; t.spawn(move || (j..p2.len()).step_by(th).map(|i| (i, row(p2[i]))).collect::<Vec<_>>()) }).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() }); got.sort_by_key(|v| v.0);
        let (mut c, mut e) = (vec![k(&w0, *s)], vec![k(&w0, s + 6. * d + 12. * v)]); for (_, [a, b]) in got { c.push(a); e.push(b); } let mut o = vec![k(&q2, s + 2. * v - 2. * f), k(&q1, s - 4. * v + f)]; o.extend(c); o.extend(e); o }).collect()
}
/// Matter with anomalous dimensions eta = - d ln Z / d ln k (scalar, Weyl, vector): the field regulator is proportional to its Z, so -eta R is added to the rate. W = dP / P goes into W - eta r / P, for Weyl with the regulator q-slash (sqrt(P / z) - 1) - into W - 2 eta (1 - sqrt(z / P)).
/// Choice: the gauge-fixing term has no Z, so for the vector Z stands only at the transverse modes, while the longitudinal one and the ghosts do not depend on eta: transverse = vector together with ghosts + 1 scalar. The Weyl term at small p contains |p|.
pub fn charged(reg: &[f64], n: [f64; 3], p2: &[f64], eta: [f64; 3]) -> Vec<f64> { charged_by(reg, n, p2, eta, 120) }
/// The same when eta depend on momentum. The regulator R = Z(z) r(z) and the kinetic function Z(z) z are taken of the same operator, so Z cancels in the trace and under the integral there is simply eta(z).
pub fn charged_run(reg: &[f64], n: [f64; 3], p2: &[f64], eta: [&dyn Fn(f64) -> f64; 3]) -> Vec<f64> {
    let [s, v, d] = n; let nq = 120; let mut o = matter_by(reg, n, p2, nq); let line: Vec<(f64, f64)> = gauss(300, 0., 30f64.sqrt()).iter().map(|(x, g)| (x * x, 2. * x * g)).collect();
    let boson = |z: f64| 1. - z / gau(reg, z).0; let weyl = |z: f64| 2. * (1. - (z / gau(reg, z).0).sqrt());
    for (w, n) in [(&(|z: f64| eta[0](z) * boson(z)) as &dyn Fn(f64) -> f64, [s, 0., 0.]), (&|z| eta[1](z) * weyl(z), [0., 0., d]), (&|z| eta[2](z) * boson(z), [v, v, 0.])] { for (o, r) in o.iter_mut().zip(trace(w, n, p2, nq, &line)) { *o -= r; } }
    o
}
fn charged_by(reg: &[f64], n: [f64; 3], p2: &[f64], eta: [f64; 3], nq: usize) -> Vec<f64> {
    let [s, v, d] = n; let mut o = matter_by(reg, n, p2, nq); let line: Vec<(f64, f64)> = gauss(300, 0., 30f64.sqrt()).iter().map(|(x, g)| (x * x, 2. * x * g)).collect();
    let boson = |z: f64| 1. - z / gau(reg, z).0; let weyl = |z: f64| 2. * (1. - (z / gau(reg, z).0).sqrt());
    for (e, w, n) in [(eta[0], &boson as &dyn Fn(f64) -> f64, [s, 0., 0.]), (eta[1], &weyl, [0., 0., d]), (eta[2], &boson, [v, v, 0.])] { if e != 0. { for (o, r) in o.iter_mut().zip(trace(w, n, p2, nq, &line)) { *o -= e * r; } } }
    o
}
/// Coefficients of 1, x, x^2 in the fit of the values on 11 backgrounds; log - whether to take x^2 ln x.
pub fn fit(x: &[f64], log: bool) -> Vec<f64> {
    let n = if log { 8 } else { 7 }; let m = x.len(); let col = |x: f64| { let l = x.ln(); let mut o = vec![1., x, x * x]; if log { o.push(x * x * l); } o.extend([x.powi(3), x.powi(3) * l, x.powi(4), x.powi(4) * l]); o };
    let rows: Vec<Vec<f64>> = x.iter().map(|x| col(*x)).collect(); let nn: Vec<f64> = (0..n).map(|j| rows.iter().map(|r| r[j].abs()).fold(0., f64::max)).collect(); let x0 = x.iter().copied().fold(9., f64::min);
    let (mut a, mut y) = (vec![], vec![0.; m * m]); for (i, r) in rows.iter().enumerate() { let w = (x0 / x[i]).powi(2); a.extend(r.iter().zip(&nn).map(|(r, n)| r / n * w)); y[i * m + i] = w; }
    let c = lsq(&a, &y, n, m); (0..3 * m).map(|e| c[e] / nn[e / m]).collect()
}
/// Values at the three smallest z from six: a z + b z^2 + c z^3 with weight z^2.
pub fn low(p2: &[f64]) -> Vec<f64> { let p = &p2[..6]; let (mut a, mut y) = (vec![], vec![0.; 36]); for (i, z) in p.iter().enumerate() { let w = z * z; a.extend([z * w, z * z * w, z * z * z * w]); y[7 * i] = w; } let c = lsq(&a, &y, 3, 6); (0..18).map(|e| (0..3).map(|k| p[e / 6].powi(k as i32 + 1) * c[6 * k + e % 6]).sum()).collect() }
/// The whole file. nb - 9 or 13 functions; mats - (name, content); raw_low - do not replace the values at small z by the fit.
pub fn table(ps: &[f64], b: f64, reg: &[f64], nb: usize, mats: &[(String, [f64; 3])], from: &str, raw_low: bool) -> String {
    let fz: Vec<f64> = std::iter::once(0.).chain((0..150).map(|i| 0.01 * (15000f64).powf(i as f64 / 149.))).collect(); let (n, mut a) = (fz.len(), vec![]); for z in &fz { a.extend((0..nb).map(|i| bas(i, *z))); } let fb = a.clone();
    for i in 0..nb { a.extend((0..nb).map(|j| if i == j { 1e-6 } else { 0. })); } let mut y = vec![0.; (n + nb) * n]; for i in 0..n { y[i * n + i] = 1.; } let fa = lsq(&a, &y, nb, n);
    let p2: Vec<f64> = ps.iter().map(|p| p * p).collect(); let x2 = x2(scale()); let x3: Vec<f64> = x2.iter().map(|x| x / 2.).collect(); let lw = if raw_low { (0..18).map(|e| (e % 6 == e / 6) as u8 as f64).collect() } else { low(&p2) };
    let mut o = String::new(); let mut w = |k: &str, v: &[f64]| { o.push_str(k); for x in v { write!(o, " {x:?}").unwrap(); } o.push('\n'); };
    w("FA", &fa); w("FB", &fb); w("FZ", &fz); w("P2", &p2); w("PS", ps); w("B", &[b]); w("XS", &[scale()]); w("REG", reg); w("FIT2", &fit(&x2, b > -9.)); w("FIT3", &fit(&x3, b > -9.)); w("LOW", &lw);
    for (k, n) in mats { w(&format!("MAT_{k}"), &matter(reg, *n, &p2)); }
    let own: Vec<String> = o.lines().map(|l| l.split(' ').next().unwrap().to_string()).collect();
    for l in from.lines() { let k = l.split(' ').next().unwrap(); if own.iter().any(|x| x == k) { continue; } if k.starts_with("MAT_") { eprintln!("{k}: content unknown, line not carried over (set --mat)"); continue; } o.push_str(l); o.push('\n'); }
    o
}
#[cfg(test)]
mod tests {
    use super::*; use crate::sphere::X2;
    fn near(a: f64, b: f64, e: f64) { assert!((a - b).abs() <= e * (1. + b.abs()), "{a} against {b}"); }
    #[test]
    fn matter_points() {                                         // matter contribution: the working number of points against twice that, both regulators, from small p to the grid edge
        let p2: Vec<f64> = [0.1, 0.2, 0.4, 0.65, 1., 1.6, 2.5, 5.1, 10., 17.].iter().map(|p: &f64| p * p).collect(); for a in [1., 2.] { let (x, y) = (matter(&[a, 2.], [4., 12., 22.5], &p2), matter_by(&[a, 2.], [4., 12., 22.5], &p2, 240)); let d = x.iter().zip(&y).map(|(x, y)| (x - y).abs() / (1. + y.abs())).fold(0., f64::max); println!("a = {a}: {d:.1e}"); assert!(d < 1e-6, "{d}"); }
    }
    #[test]
    fn fits_exact() {                                            // the fits are exact on functions of their own form
        for log in [false, true] { let f = fit(&X2, log); let g = |x: f64| 2. - 3. * x + 5. * x * x + if log { 7. * x * x * x.ln() } else { 0. } + 11. * x.powi(3); let y: Vec<f64> = X2.iter().map(|x| g(*x)).collect(); let c = |k: usize| (0..11).map(|i| f[11 * k + i] * y[i]).sum::<f64>(); near(c(0), 2., 1e-10); near(c(1), -3., 1e-7); near(c(2), 5., 1e-3); }
        let p: Vec<f64> = PS12.iter().map(|p| p * p).collect(); let l = low(&p); let g = |z: f64| 3. * z - z * z + 0.2 * z * z * z; for i in 0..3 { near((0..6).map(|j| l[6 * i + j] * g(p[j])).sum(), g(p[i]), 1e-12); }
    }
    #[test]
    fn matter_limits() {                                         // at z -> 0: C: 1 per scalar, 0 for massless Dirac and vector; D: 1, 6, 12; at large z the contribution dies out
        for reg in [&[1., 2.][..], &[2., 2.], &[1., 3.]] { for (n, c, d) in [([1., 0., 0.], 1., 1.), ([0., 1., 0.], 0., 12.), ([0., 0., 1.], 0., 6.)] { let m = matter(reg, n, &[1e-3, 400.]); near(m[2], n[0], 1e-14); near(m[3], c, 2e-3); near(m[6], d, 2e-2); assert!(m[7].abs() < 0.2 * d); } }
        let m = matter(&[1., 2.], [1., 0., 0.], &[1.]); let q = gauss(200, 0., 12.); let w = |z: f64| { let e = (-z * z).exp(); 2. * e * (1. + 2. * z * z) / (z + e) }; near(m[0], q.iter().map(|(z, g)| g * z * w(*z)).sum(), 1e-10); near(m[1], 0.5 * q.iter().map(|(z, g)| g * w(*z)).sum::<f64>(), 1e-10);
    }
    /// The quadrature converged at the far nodes, and S_D at z = 289 equals the one computed separately adaptively (scipy).
    #[test]
    fn matter_far() {
        let z = [1., 30.25, 100., 196., 289., 576.]; for (a, d) in [(1., 0.2497242), (2., 0.3677868)] { let f = |n| matter_by(&[a, 2.], [4., 12., 24.], &z, n); let (x, y) = (f(120), f(200)); for (x, y) in x.iter().zip(&y) { assert!((x - y).abs() < 3e-6, "{x} {y}"); } near(x[2 + 7 + 5], d, 1e-6); }
    }
    /// eta shares: at z = 0 - the known -2, -144, -78 in S_D (rs/higgs, matter) and -2, 0, -6 in S_C; the rest - against a separate program (numpy, 160 nodes). The quadrature order has no effect.
    #[test]
    fn charged_parts() {
        let (reg, n, z) = ([2., 2.], [4., 12., 24.], [0.0025, 0.25, 1., 9.]); let b = matter(&reg, n, &z); let one = |i: usize, nq: usize| -> Vec<f64> { let mut e = [0.; 3]; e[i] = 1.; charged_by(&reg, n, &z, e, nq).iter().zip(&b).map(|(x, y)| y - x).collect() };
        let known = [(2.137, 1.8034, [2., 2., 1.941, 1.772, -0.111], [2., 2., 1.982, 1.931, 1.301]), (-61.947, 29.2717, [0., -0.042, -0.41, -0.8, -2.678], [144., 142.334, 127.472, 111.437, 40.011]), (19.237, -16.231, [6., 5.999, 5.906, 5.634, 2.491], [78., 77.976, 75.649, 68.932, -5.759])];
        for (i, (u, f, c, d)) in known.iter().enumerate() { let v = one(i, 120); for (x, y) in v.iter().zip([*u, *f].iter().chain(c).chain(d)) { assert!((x - y).abs() < 1.1e-3, "{i}: {x} {y}"); } for (x, y) in v.iter().zip(one(i, 200)) { assert!((x - y).abs() < 1e-5, "{i}: {x} {y}"); } }
        assert_eq!(charged(&reg, n, &z, [0.; 3]), b);
        let e = [0.3, 0.1, -2.5]; let (x, y) = (charged(&reg, n, &z, e), charged_run(&reg, n, &z, [&|_| e[0], &|_| e[1], &|_| e[2]])); for (x, y) in x.iter().zip(&y) { assert!((x - y).abs() < 1e-9 * (1. + x.abs()), "{x} {y}"); }
    }
    #[test]
    fn projection() {                                            // FA FB = 1 up to the smoothing 1e-6
        let t = table(&PS12, -999., &[1., 2.], 9, &[], "FP_x 1 2\nP2 7\n", false); let g = |k: &str| -> Vec<f64> { t.lines().find(|l| l.starts_with(&format!("{k} "))).unwrap().split(' ').skip(1).map(|x| x.parse().unwrap()).collect() };
        let (a, b) = (g("FA"), g("FB")); let n = b.len() / 9; let c = [0.3, -1., 2., 0.5, -0.2, 0.7, 1., -0.4, 0.1]; let y: Vec<f64> = (0..n).map(|i| (0..9).map(|j| b[9 * i + j] * c[j]).sum()).collect(); let e: Vec<f64> = (0..9).map(|j| (0..n).map(|i| a[n * j + i] * y[i]).sum()).collect();
        for i in 0..n { near((0..9).map(|j| b[9 * i + j] * e[j]).sum(), y[i], 1e-5); } assert_eq!(g("FP_x"), [1., 2.]); assert_eq!(g("P2").len(), 12);
    }
}
