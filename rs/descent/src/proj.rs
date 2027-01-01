//! Descent through a pole of C(p^2): variable theta = arctg C, for it an infinite C is an ordinary point. The descent code is independent of flow.rs: explicit Runge - Kutta scheme, u - slow manifold.
//! dC/dt|_p = L (C + e)^2 + Q/576 pi^2 (t = -ln k): L = A (z^2 + sz)/(D z^2 + w z - u) from asym.rs, e = w z/3(z^2 + 4) -> w k^2/3p^2, remainder Q - from the engine, so as C -> infinity the rate of theta is finite.
//! The remainder is correct only while the loops see C itself, so above p^2 = rest k^2 it can be damped (--rest).
//! Into the loops goes C_m. hold: C = +-m from the first |C| = m and above. soft: C/(1 + (C/m)^4), at a pole it passes through zero and creates in the loop a false pole of the scalar line at C_m = -w/3z.
use crate::{asym, engine::*, flow::*, num::PI, tables::phi};
use std::io::Write;

const FC: f64 = 576. * PI * PI; const FD: f64 = 960. * PI * PI; const FW: f64 = 96. * PI * PI; const FU: f64 = 128. * PI * PI;
pub type Row = Vec<(usize, f64)>;
/// Hermite cubic with three-point slopes: weights of nodes x at point z.
fn herm(x: &[f64], z: f64) -> Row {
    let n = x.len(); let i = x.partition_point(|v| *v <= z).clamp(1, n - 1) - 1; let h = x[i + 1] - x[i]; let s = (z - x[i]) / h;
    let mut o: Row = vec![(i, (1. + 2. * s) * (1. - s) * (1. - s)), (i + 1, s * s * (3. - 2. * s))];
    let mut slope = |k: usize, c: f64| { let j = k.clamp(1, n - 2); let (a, b) = (x[j] - x[j - 1], x[j + 1] - x[j]); let e = x[k] - x[j];
        o.push((j - 1, c * (2. * e - b) / (a * (a + b)))); o.push((j, c * (b - a - 2. * e) / (a * b))); o.push((j + 1, c * (2. * e + a) / (b * (a + b)))); };
    slope(i, h * s * (1. - s) * (1. - s)); slope(i + 1, -h * s * s * (1. - s));
    o
}
pub fn app(r: &Row, f: &[f64]) -> f64 { r.iter().map(|(i, w)| w * f[*i]).sum() }
/// Linear maps: S at nodes -> S on the grid, function on the grid -> set coefficients, function on the grid -> values at nodes.
pub struct Maps { pub ext: Vec<Row>, pub fit: Vec<Vec<f64>>, pub dot: Vec<Vec<f64>>, pub zn: Vec<f64>, pub at: Vec<Row>, pub ph: Vec<[f64; NB]> }
/// Weighted fit by the set, so that a narrow feature at a pole does not spoil small z. Gram - Schmidt orthogonalization, twice.
fn pinv(fz: &[f64], wt: fn(f64) -> f64) -> Vec<f64> {
    let n = fz.len(); let w: Vec<f64> = fz.iter().map(|z| wt(*z)).collect();
    let mut q: Vec<Vec<f64>> = (0..NB).map(|b| fz.iter().zip(&w).map(|(z, w)| phi(*z)[b] * w).collect()).collect(); let mut r = vec![vec![0.; NB]; NB];
    for b in 0..NB { for _ in 0..2 { for a in 0..b { let d: f64 = q[a].iter().zip(&q[b]).map(|(x, y)| x * y).sum(); r[a][b] += d; let p = q[a].clone(); for (x, y) in q[b].iter_mut().zip(&p) { *x -= d * y; } } } let l = q[b].iter().map(|x| x * x).sum::<f64>().sqrt(); r[b][b] = l; for x in &mut q[b] { *x /= l; } }
    let mut o = vec![0.; NB * n];
    for j in 0..n { let mut c: Vec<f64> = (0..NB).map(|b| q[b][j] * w[j]).collect(); for a in (0..NB).rev() { for b in a + 1..NB { c[a] -= r[a][b] * c[b]; } c[a] /= r[a][a]; } for b in 0..NB { o[b * n + j] = c[b]; } }
    o
}
impl Maps {
    pub fn new(k: &Const) -> Maps {
        let mut zn = vec![0.]; zn.extend(k.g("P2")); let zm = zn[NP - 1]; let ln = |z: f64| (1. + z).ln();
        let x: Vec<f64> = zn.iter().map(|z| ln(*z)).collect(); let gx: Vec<f64> = k.zg.iter().map(|z| ln(*z)).collect();
        let ext = k.zg.iter().map(|&z| if z > zm { vec![(NP - 1, zm / z)] } else { herm(&x, ln(z)) }).collect();
        let fz = k.g("FZ"); let n = fz.len();
        let mk = |fa: Vec<f64>| { let mut fit = vec![vec![0.; NZ]; NB]; for (j, z) in fz.iter().enumerate() { for (i, w) in herm(&gx, ln(*z)) { for b in 0..NB { fit[b][i] += fa[b * n + j] * w; } } } fit };
        let fit = mk(pinv(fz, |z| 0.03 + 1. / (1. + (z / 2.7).powi(4)))); let dot = mk(pinv(fz, |z| 1e-4 + (-(z / 2.4).powi(4)).exp()));    // C(z) is needed at large z too (hard line), C'(z) - only under the regulator
        Maps { ext, fit, dot, at: zn.iter().map(|z| herm(&gx, ln(*z))).collect(), ph: zn.iter().map(|z| phi(*z)).collect(), zn }
    }
    pub fn cdot(&self, f: &[f64]) -> Vec<f64> { self.dot.iter().map(|r| crate::num::dot(r, f)).collect() }
    pub fn coef(&self, f: &[f64]) -> Vec<f64> { self.fit.iter().map(|r| crate::num::dot(r, f)).collect() }
}
#[derive(Clone)]
pub struct St { pub w: f64, pub th: Vec<f64>, pub d: Vec<f64> }
#[derive(Clone, Copy)]
pub struct Par { pub m: f64, pub s: f64, pub rest: f64, pub soft: bool }
struct Rate { w: f64, l: Vec<f64>, e: Vec<f64>, q: Vec<f64>, d: Vec<f64>, u: f64, uu: f64, s: Vec<f64>, a: f64, det: f64, y: Vec<f64> }
struct Path { name: String, t: f64, x: St, hist: Vec<(f64, f64)>, mode: Vec<[f64; 4]>, det: f64, end: Option<String> }
fn cap(c: f64, m: f64) -> (f64, f64) { let q = (c / m).powi(4); (c / (1. + q), (1. - 3. * q) / ((1. + q) * (1. + q))) }
/// C_m and its derivative on the whole grid.
fn caps(c: &[f64], q: Par) -> (Vec<f64>, Vec<f64>) {
    if q.soft { return c.iter().map(|c| cap(*c, q.m)).unzip(); }
    let i = c.iter().position(|c| c.abs() >= q.m).unwrap_or(c.len()); let v = if i < c.len() { q.m * c[i].signum() } else { 0. };
    (0..c.len()).map(|j| if j < i { (c[j], 1.) } else { (v, 0.) }).unzip()
}
/// w k^2/3p^2 at large z, smoothly as z -> 0: with this shift C adds up into the scalar propagator.
fn lift(w: f64, z: f64) -> f64 { w * z / (3. * (z * z + 4.)) }
/// u - U on the slow manifold, like flow::slow.
fn slow(h: &[(f64, f64)], mode: &[[f64; 4]], t: f64) -> f64 {
    let n = h.len(); let j = if n > 1 { (0.12 / (h[n - 1].0 - h[n - 2].0) - 1e-9).ceil() as usize } else { 1 };
    if n < 2 * j + 1 { return mode.iter().map(|[a, b, p, q]| { let (s, c) = (q * t).sin_cos(); -(p * t).exp() * (a * c - b * s) / 4. }).sum(); }
    let [(t0, a), (t1, b), (t2, c)] = [h[n - 1 - 2 * j], h[n - 1 - j], h[n - 1]]; let (d1, d2) = ((b - a) / (t1 - t0), (c - b) / (t2 - t1)); let q = (d2 - d1) / (t2 - t0);
    (d2 + q * (2. * t - t1 - t2)) / 4. + q / 8.
}
fn det(mut a: Vec<Vec<f64>>) -> f64 { let n = a.len(); let mut d = 1.; for k in 0..n { let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap(); if p != k { a.swap(k, p); d = -d; } d *= a[k][k]; for i in k + 1..n { let f = a[i][k] / a[k][k]; for j in k..n { a[i][j] -= f * a[k][j]; } } } d }
/// Rates at constant p^2. us - u - U, u0 - initial approximation.
fn rates(k: &Const, e: &Engine, m: &Maps, mat: &[f64], q: Par, xs: &[St], us: &[f64], u0: &[f64]) -> Vec<Option<Rate>> {
    let n = xs.len(); let (reg, b) = (k.g("REG"), k.g("B")[0]);
    struct P { c: Vec<f64>, dc: Vec<f64>, kc: Vec<f64>, kd: Vec<f64>, gc: Vec<f64>, gd: Vec<f64>, cn: Vec<f64> }
    let pre: Vec<P> = xs.iter().map(|x| { let c: Vec<f64> = x.th.iter().map(|t| t.tan()).collect(); let (ce, dc): (Vec<f64>, Vec<f64>) = caps(&c, q); let kc = m.coef(&ce);
        let cn = m.ph.iter().map(|p| crate::num::dot(p, &kc)).collect(); P { gc: k.grad(&ce), gd: m.cdot(&k.grad(&x.d)), kd: m.coef(&x.d), kc, c, dc, cn } }).collect();
    let mut u = u0.to_vec(); let mut last = vec![None::<(f64, f64)>; n]; let mut out: Vec<Option<Rate>> = (0..n).map(|_| None).collect(); let mut live: Vec<usize> = (0..n).collect();
    for it in 1..=15 {
        let cs: Vec<Case> = live.iter().map(|&i| Case::new(u[i], xs[i].w, &pre[i].kc, &pre[i].kd)).collect();
        let o = e.eval(&cs);
        let r: Vec<Option<Rate>> = std::thread::scope(|sc| { let h: Vec<_> = o.iter().zip(&live).map(|(o, &i)| { let (p, x, u) = (&pre[i], &xs[i], u[i]); sc.spawn(move || {
            if !o.ok { return None; }
            let l = linear(k, o, mat); let (a0, al) = asym::split(reg, b, u, x.w, &p.kc, &p.kd);
            let l1: Vec<f64> = k.zg.iter().zip(&x.d).map(|(&z, d)| (z * z + q.s * z) / (d * z * z + x.w * z - u)).collect();      // L = A l1
            let n1: Vec<f64> = m.zn.iter().zip(&m.at).zip(&p.cn).map(|((&z, r), c)| (z * z + q.s * z) / (app(r, &x.d) * z * z + x.w * z - u) * (c + lift(x.w, z)).powi(2)).collect();   // part of S_C/FC at the nodes already accounted for by the formula, divided by A
            let e1: Vec<f64> = k.zg.iter().map(|&z| lift(x.w, z)).collect(); let dm: Vec<f64> = k.zg.iter().map(|z| 1. / (1. + (z / q.rest).powi(4))).collect();
            // S = s + B y, A = a0 + al y, y = y1 + A y2 + T S: w' = -2w - S_F/96pi^2, C_m' = 2z dC_m/dz - cap' (L (C + e)^2 + Q/FC), D' = 2z dD/dz + S_D/960pi^2. The unknowns are S and A.
            let hard: Vec<f64> = (0..NZ).map(|i| { let c = p.c[i]; if c.abs() > 1e6 { 0. } else { -p.dc[i] * (l1[i] * (c + e1[i]).powi(2) - dm[i] * app(&m.ext[i], &n1)) } }).collect();
            let mut y1 = vec![-2. * x.w]; y1.extend(m.cdot(&p.gc)); y1.extend(&p.gd); let mut y2 = vec![0.; NY]; y2[1..1 + NB].copy_from_slice(&m.cdot(&hard));
            let mut tt = vec![vec![0.; NS + 1]; NY]; tt[0][2 * NP] = -1. / FW; for j in 0..NY { tt[j][NS] = y2[j]; }
            for j in 0..NB { for (i, r) in m.ext.iter().enumerate() { let f = m.dot[j][i]; if f != 0. { for (c, w) in r { tt[1 + j][*c] -= f * w * p.dc[i] * dm[i] / FC; tt[1 + NB + j][NP + *c] += f * w / FD; } } } }
            let row = |a: usize| -> &[f64] { if a < NS { &l.b[a] } else { &al } };
            let mut g: Vec<Vec<f64>> = (0..=NS).map(|a| (0..=NS).map(|c| (a == c) as u8 as f64 - (0..NY).map(|j| row(a)[j] * tt[j][c]).sum::<f64>()).collect()).collect(); let dt = det(g.clone());
            let mut s: Vec<f64> = (0..=NS).map(|a| if a < NS { l.s[a] } else { a0 } + crate::num::dot(row(a), &y1)).collect(); crate::num::solve(&mut g, &mut s);
            let y: Vec<f64> = (0..NY).map(|j| y1[j] + (0..=NS).map(|c| tt[j][c] * s[c]).sum::<f64>()).collect();
            let a = s.pop().unwrap(); let (lg, ln): (Vec<f64>, Vec<f64>) = (l1.iter().map(|x| a * x).collect(), n1.iter().map(|x| a * x).collect());
            let qn: Vec<f64> = (0..NP).map(|i| s[i] / FC - ln[i]).collect();
            let q = m.ext.iter().zip(&dm).map(|(r, d)| d * app(r, &qn)).collect();
            let d = m.ext.iter().map(|r| -app(r, &s[NP..2 * NP]) / FD).collect();
            Some(Rate { w: 2. * x.w + s[2 * NP] / FW, l: lg, e: e1, q, d, u, uu: s[2 * NP + 1] / FU, s, a, det: dt, y })
        }) }).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() });
        let mut next = vec![];
        for (r, &i) in r.into_iter().zip(&live) { let Some(r) = r else { continue; };
            let g = r.uu + us[i] - u[i]; if std::env::var("TRACE").is_ok() { eprintln!("{i} it {it}: u {:.4} residual {g:.2e}, derivatives w {:.2e} C {:?}, A {:.3}, det {:.3}, S_C {:?}", u[i], r.y[0], r.y[1..1 + NB].iter().map(|x| (x * 1e2).round() / 1e2).collect::<Vec<_>>(), r.a, r.det, r.s[..NP].iter().map(|x| (x / FC * 1e3).round() / 1e3).collect::<Vec<_>>()); } if !g.is_finite() || g.abs() > 1e3 { continue; }
            if g.abs() > 1e-6 * (1. + u[i].abs()) && it < 15 { let du = match last[i] { Some((u1, g1)) if (g - g1).abs() > 1e-12 => g * (u[i] - u1) / (g1 - g), _ => g }; last[i] = Some((u[i], g)); u[i] += if du.abs() < 0.3 + 0.5 * u[i].abs() { du } else { g.clamp(-0.1, 0.1) }; next.push(i); continue; }
            if g.abs() < 1e-3 * (1. + u[i].abs()) { out[i] = Some(r); }
        }
        live = next; if live.is_empty() { break; }
    }
    out
}
/// theta' = q cos^2 + L (sin + e cos)^2 on segment h; L, e and q - parabola through the values at the start, middle and end. Small step: up to 0.1 radian.
fn turn(mut th: f64, h: f64, l: [f64; 3], e: [f64; 3], q: [f64; 3]) -> f64 {
    let p = |v: [f64; 3], s: f64| v[0] * (1. - s) * (1. - 2. * s) + v[1] * 4. * s * (1. - s) + v[2] * s * (2. * s - 1.);
    let top = l.iter().chain(&q).fold(0f64, |a, b| a.max(b.abs())); let n = ((top * h / 0.1).ceil() as usize).clamp(1, 5000); let g = 1. / n as f64;
    for i in 0..n { let s = i as f64 * g; let c: [(f64, f64, f64); 3] = std::array::from_fn(|j| { let s = s + g / 2. * j as f64; (p(l, s), p(q, s), p(e, s)) });
        let f = |j: usize, t: f64| { let (a, b) = t.sin_cos(); h * g * (c[j].1 * b * b + c[j].0 * (a + c[j].2 * b).powi(2)) };
        let k1 = f(0, th); let k2 = f(1, th + k1 / 2.); let k3 = f(1, th + k2 / 2.); let k4 = f(2, th + k3); th += (k1 + 2. * k2 + 2. * k3 + k4) / 6.; }
    th
}
/// State after h: x is shifted by n nodes; r - rates at the start, middle and end with their shifts, v - weights for w and D.
fn mix(k: &Const, x: &St, n: usize, h: f64, r: [&Rate; 3], sh: [usize; 3], v: [f64; 3]) -> St {
    let mut o = St { w: x.w, th: k.shift(&x.th, n), d: k.shift(&x.d, n) };
    for i in 0..3 { if v[i] != 0. { o.w += r[i].w * h * v[i]; for (a, b) in o.d.iter_mut().zip(k.shift(&r[i].d, sh[i])) { *a += b * h * v[i]; } } }
    let l: [Vec<f64>; 3] = std::array::from_fn(|i| k.shift(&r[i].l, sh[i])); let q: [Vec<f64>; 3] = std::array::from_fn(|i| k.shift(&r[i].q, sh[i])); let e: [Vec<f64>; 3] = std::array::from_fn(|i| k.shift(&r[i].e, sh[i]));
    for j in 0..NZ { o.th[j] = turn(o.th[j], h, std::array::from_fn(|i| l[i][j]), std::array::from_fn(|i| e[i][j]), std::array::from_fn(|i| q[i][j])); }
    o
}
/// Mean of two rates at the middle of the step.
fn mean(a: &Rate, b: &Rate) -> Rate { let v = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(x, y)| (x + y) / 2.).collect(); Rate { w: (a.w + b.w) / 2., l: v(&a.l, &b.l), e: v(&a.e, &b.e), q: v(&a.q, &b.q), d: v(&a.d, &b.d), s: vec![], y: vec![], u: a.u, uu: a.uu, a: a.a, det: a.det } }
fn step(k: &Const, e: &Engine, m: &Maps, mat: &[f64], q: Par, ps: &mut Vec<Path>, n: usize, mut on: impl FnMut(&mut Path, &Rate)) {
    let h = 2. * n as f64 * k.dl;
    let go = |xs: Vec<St>, dt: f64, ps: &mut Vec<Path>| -> Vec<Option<Rate>> {
        let us: Vec<f64> = ps.iter().map(|p| slow(&p.hist, &p.mode, p.t + dt)).collect();
        let u0: Vec<f64> = ps.iter().zip(&us).map(|(p, s)| { let q = p.hist.len(); s + match q { 0 => -0.18, 1 => p.hist[0].1, _ => { let (a, b) = (p.hist[q - 2], p.hist[q - 1]); b.1 + (b.1 - a.1) * (p.t + dt - b.0) / (b.0 - a.0) } } }).collect();
        let r = rates(k, e, m, mat, q, &xs, &us, &u0);
        for (p, r) in ps.iter_mut().zip(&r) { if r.is_none() && p.end.is_none() { p.end = Some("rates not found".into()); } } r };
    let xs = ps.iter().map(|p| p.x.clone()).collect(); let k1 = go(xs, 0., ps);
    for (p, r) in ps.iter_mut().zip(&k1) { if let Some(r) = r { p.hist.push((p.t, r.uu)); on(p, r); } }
    let f = |ps: &[Path], a: &[Option<Rate>], n0: usize, n1: usize, h: f64| -> Vec<St> { ps.iter().zip(a).map(|(p, r)| match r { Some(r) => mix(k, &p.x, n0, h, [r; 3], [n1; 3], [0., 1., 0.]), None => p.x.clone() }).collect() };
    let x = f(ps, &k1, 2 * n, 2 * n, h / 2.); let k2 = go(x, h / 2., ps); let x = f(ps, &k2, 2 * n, 0, h / 2.); let k3 = go(x, h / 2., ps); let x = f(ps, &k3, 4 * n, 2 * n, h); let k4 = go(x, h, ps);
    for (i, p) in ps.iter_mut().enumerate() { if let (Some(a), Some(b), Some(c), Some(d)) = (&k1[i], &k2[i], &k3[i], &k4[i]) { p.x = mix(k, &p.x, 4 * n, h, [a, &mean(b, c), d], [4 * n, 2 * n, 0], [1. / 6., 2. / 3., 1. / 6.]); p.t += h; } }
}
fn start(k: &Const, lab: &str, ang: f64, r: f64) -> Path {
    let y0 = k.g(&format!("FP_{lab}")); let g0 = k.g(&format!("GROW_{lab}_0")); let g1 = k.m.get(&format!("GROW_{lab}_1")); let (sn, cs) = ang.to_radians().sin_cos();
    let md: Vec<(&[f64], f64, f64)> = if g0[1] != 0. { vec![(g0, r * cs, r * sn)] } else { vec![(g0, r * cs, 0.), (g1.expect("second mode"), r * sn, 0.)] };
    let mut y = y0.to_vec(); let mut mode = vec![];
    for (g, a, b) in &md { for i in 0..20 { y[i] += a * g[2 + i] - b * g[22 + i]; } let (x, z) = (a * g[0] - b * g[1], a * g[1] + b * g[0]); mode.push([-(x * g[2] - z * g[22]), -(x * g[22] + z * g[2]), g[0], g[1]]); }
    let f = |c: &[f64], z: f64| crate::num::dot(&phi(z.min(150.)), c);
    Path { name: format!("{ang}"), t: 0., x: St { w: y[1], th: k.zg.iter().map(|&z| (f(&y[2..11], z) * if z > 150. { (150. / z).sqrt() } else { 1. }).atan()).collect(), d: k.zg.iter().map(|&z| f(&y[11..20], z)).collect() }, hist: vec![], mode, det: 1., end: None }
}
/// Where C passes through infinity, zeros of the propagators at p^2 >= 0: spin 2 (D z^2 + w z - u) and scalar (w z + 3 C z^2 at w > 0).
fn line(k: &Const, p: &Path, r: &Rate) -> String {
    let x = &p.x; let br = |t: f64| ((t + PI / 2.) / PI).floor(); let mut poles = vec![]; let mut sc = vec![]; let mut kt = f64::MAX;
    for i in 1..NZ { let z = k.zg[i]; if i > 1 && br(x.th[i]) != br(x.th[i - 1]) { poles.push(format!("{z:.1}")); } kt = kt.min((x.d[i] * z * z + x.w * z - r.u) / -r.u);
        if i > 1 { let g = |i: usize| x.w * x.th[i].cos() + 3. * k.zg[i] * x.th[i].sin(); if g(i) * g(i - 1) < 0. { sc.push(format!("{z:.1}")); } } }
    let c = |z: f64| x.th[k.zg.partition_point(|v| *v <= z) - 1].tan();
    format!("{} t = {:.2}: u {:+.4} w {:+.5} C(0,1,4,10,56) {:.3} {:.3} {:.3} {:.3} {:.3} D(0) {:+.4}; A {:+.3}; min K_T/K_T(0) {kt:+.3}; poles of C at z = [{}], zeros of w + 3Cz: [{}]; det {:+.3}", p.name, p.t, r.u, x.w, x.th[0].tan(), c(1.), c(4.), c(10.), c(56.), x.d[0], r.a, poles.join(" "), sc.join(" "), r.det)
}
/// proj <const> --raw .. --mat p0 --ang 0,15,.. [--cap 1.5] [--form hold|soft] [--rest 3] [--sub 1.8] [--m 1] [--t 9] [--wmax 15] [--out f]
pub fn proj(k: &Const, e: &Engine, a: &[String], opt: fn(&[String], &str, &str) -> String) {
    let f = |n: &str, d: &str| opt(a, n, d).parse::<f64>().unwrap(); let (lab, n) = (opt(a, "--mat", "p0"), f("--m", "1") as usize); let (tm, wm, r, q) = (f("--t", "9"), f("--wmax", "15"), f("--r", ".003"), Par { m: f("--cap", "1.5"), s: f("--sub", "1.8"), rest: f("--rest", "3"), soft: opt(a, "--form", "hold") == "soft" });
    let (m, mat) = (Maps::new(k), k.g(&format!("MAT_{lab}")).to_vec()); let mut ps: Vec<Path> = opt(a, "--ang", "270").split(',').map(|x| start(k, &lab, x.parse().unwrap(), r)).collect();
    let mut o = std::io::BufWriter::new(std::fs::File::create(opt(a, "--out", "proj.tsv")).unwrap()); let pick: Vec<usize> = (0..NZ).step_by(4).collect();
    writeln!(o, "# name t u w S_C(13) S_D(13) theta({0}) D({0}); z = {1}", pick.len(), pick.iter().map(|i| format!("{:.6e}", k.zg[*i])).collect::<Vec<_>>().join(" ")).unwrap();
    let every = ((0.25 / (2. * n as f64 * k.dl)).round() as usize).max(1); let mut i = 0;
    while !ps.is_empty() && ps[0].t < tm {
        step(k, e, &m, &mat, q, &mut ps, n, |p, r| {
            let j = |v: &[f64]| v.iter().map(|x| format!("{x:.7e}")).collect::<Vec<_>>().join(" ");
            writeln!(o, "{} {:.6} {:.8e} {:.8e} {} {} {}", p.name, p.t, r.u, p.x.w, j(&r.s[..2 * NP]), j(&pick.iter().map(|i| p.x.th[*i]).collect::<Vec<_>>()), j(&pick.iter().map(|i| p.x.d[*i]).collect::<Vec<_>>())).unwrap();
            if p.x.w > wm { p.end = Some(format!("GR: w > {wm}")); } else if p.x.w < -0.3 { p.end = Some("w < -0.3".into()); } else if p.x.th[0].abs() > 1.54 { p.end = Some("|C(0)| > 30".into()); } else if r.det * p.det < 0. { p.end = Some("singular line: det changed sign".into()); }
            p.det = r.det; let l = line(k, p, r);
            if let Some(e) = &p.end { println!("END {e}: {l}"); } else if i % every == 0 { println!("{l}"); }
        });
        i += 1; o.flush().unwrap(); for p in ps.iter().filter(|p| p.end.as_deref() == Some("rates not found")) { println!("END rates not found: {} t = {:.2} w {:+.4}", p.name, p.t, p.x.w); }
        ps.retain(|p| p.end.is_none());
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// Exact on polynomials of second degree at any nodes.
    #[test]
    fn hermite_quadratic() { let x = [0., 0.3, 1., 1.4, 3.]; for z in [0.1, 0.5, 1.2, 2.9, 3.] { let v: f64 = herm(&x, z).iter().map(|(i, w)| w * (2. - x[*i] + 3. * x[*i] * x[*i])).sum(); assert!((v - (2. - z + 3. * z * z)).abs() < 1e-12); } }
    /// A function from the set is recovered exactly, however the weights are set.
    #[cfg(not(feature = "nodal"))]
    #[test]
    fn weighted_fit() { let z: Vec<f64> = (0..60).map(|i| 150f64.powf(i as f64 / 59.) - 1.).collect(); let a = pinv(&z, |z| 0.05 + 1. / (1. + z)); let c0 = [0.3, -0.2, 0.5, 0.1, -0.4, 0.2, 0.3, -0.1, 0.25];
        let y: Vec<f64> = z.iter().map(|z| phi(*z).iter().zip(c0).map(|(p, c)| p * c).sum()).collect(); for b in 0..NB { let c: f64 = (0..60).map(|j| a[b * 60 + j] * y[j]).sum(); assert!((c - c0[b]).abs() < 1e-6, "{b} {c}"); } }
    /// Limiter: derivative and limits.
    #[test]
    fn cap_limits() { for c in [-4., 0.3, 1., 7.] { let h = 1e-5; assert!(((cap(c + h, 2.).0 - cap(c - h, 2.).0) / 2. / h - cap(c, 2.).1).abs() < 1e-8); } assert!((cap(0.1, 3.).0 - 0.1).abs() < 1e-6 && cap(1e5, 3.).0.abs() < 1e-10); }
    /// C' = a C^2 + b: theta passes the pole and gives tg(sqrt(ab) t) sqrt(b/a) beyond it.
    #[test]
    fn through_pole() { let (a, b) = (2f64, 0.5f64); let t = turn(0., 2.5, [a; 3], [0.; 3], [b; 3]);
        assert!((t.tan() - (b / a).sqrt() * ((a * b).sqrt() * 2.5).tan()).abs() < 1e-5); }
    /// C' = a (C + e)^2: C + e = 1/(1/(C0 + e) - a t). Beyond the pole C approaches -e from below and does not cross it: there is no zero of w + 3Cz.
    #[test]
    fn lifted_square() { let (a, e, c0) = (2f64, 0.3f64, 0.5f64); for t in [0.3, 1., 5., 40.] { let c = turn(c0.atan(), t, [a; 3], [e; 3], [0.; 3]).tan(); let x = 1. / (1. / (c0 + e) - a * t) - e; assert!((c - x).abs() < 1e-4 * (1. + x * x), "{t} {c} {x}"); if t > 0.7 { assert!(c < -e); } } }
    /// hold: C itself up to the threshold, then a constant with the sign of the first crossing.
    #[test]
    fn hold_cap() { let (v, d) = caps(&[0.4, 1., 2., -50., -0.1], Par { m: 1.5, s: 0., rest: 1., soft: false }); assert_eq!((v, d), (vec![0.4, 1., 1.5, 1.5, 1.5], vec![1., 1., 0., 0., 0.])); }
}
