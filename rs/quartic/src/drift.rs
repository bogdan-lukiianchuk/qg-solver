//! Running of l(Y) along a ready gravity path: dl/dtau = 4 l - (4 + eta*) Y l' - [V(Y, l', Y l'') - V(0)], tau = ln(1/k). The graviton and vector regulators are frozen at the point (eta* - its eta_A),
//! the field factor is not taken out: l'(0) = Z differs from 1, and eta_A(k) = eta* + d ln Z/dtau = -V'(0)/Z. There is no back reaction of l on gravity here: the path is given.
//! Base::follow - the vector regulator grows together with its Z, as in the descent with eta(p^2) (loops::wave): then Z = 1 always, the current eta = -V'(0) stands in the equation instead of eta*, and it also stands in the regulator rate; V is linear in it.
//! V on a self-dual background - by a formula. In the three-dimensional space transverse to q the field is a vector e, the graviton (spin 2 and trace) is a symmetric tensor S, the second variation of F^2/4 depends only on S e, and the modes separate by the projection onto e:
//! 2 - they do not see the field; 1 (twice) - graviton and transverse photon; 0 - the direction (e S e), that is 2/3 of spin 2 and 1/3 of the trace, and the photon longitudinal to e, only in it X = Y l''. The determinants after cancellation:
//! V = 1/2 d~ int [2 ln(P + T r d Y/2) + ln(P + X z + g d Y (r + X z)) + 3 (n_v - 1) ln P], P = r + d z, d = l', r - vector regulator, T and S - propagators, g = (2 T + S)/3.
use super::Point;
use higgs::Fun;
/// Path record: tau, w, C, D at nodes p.
#[derive(Clone)]
pub struct Row { pub t: f64, pub w: f64, pub c: Vec<f64>, pub d: Vec<f64>, pub p: Vec<f64> }
fn num(s: &str) -> Vec<f64> { s.trim().split(',').map(|x| x.trim().parse().expect("number")).collect() }
/// Path file: tau w C,.. D,.. p,..
pub fn path(t: &str) -> Vec<Row> { t.lines().map(|l| { let q: Vec<&str> = l.split_whitespace().collect(); Row { t: q[0].parse().unwrap(), w: q[1].parse().unwrap(), c: num(q[2]), d: num(q[3]), p: num(q[4]) } }).collect() }
/// Point from a solution file (first line: number, then M_F, w, C and D at nodes - shifts from the value at p = 0); nodes - nodes p > 0.
pub fn star(t: &str, nodes: &str) -> Row { let mut p = vec![0.]; p.extend(num(nodes)); let m = p.len(); let v = num(t.lines().next().unwrap().split_whitespace().nth(1).unwrap()); assert_eq!(v.len(), 2 + 2 * m); let f = |k: usize| { let v = &v[2 + k * m..2 + (k + 1) * m]; let c: f64 = v.iter().sum(); (0..m).map(|i| if i == 0 { c } else { c + v[i] }).collect() }; Row { t: 0., w: v[1], c: f(0), d: f(1), p } }
impl Row {
    pub fn point(&self, a: f64, eta: f64) -> Point { let z: Vec<f64> = self.p.iter().map(|p| p * p).collect(); Point { name: "path", a, w: self.w, c: Fun::new(&z, &self.c, false), d: Fun::new(&z, &self.d, false), eta: [0., 0., eta], own: None } }
}
/// Ends of segments in |q|, 16 nodes each: denser near zero, because the graviton threshold at the bottom of the descent goes to q^2 ~ w*/w.
const CUT: [f64; 5] = [0., 0.05, 0.4, 1.35, 2.7];
const N: usize = 16 * (CUT.len() - 1);
/// Nodes z and weights int d^4q/(2 pi)^4 on the segments cut.
fn knots(cut: &[f64]) -> Vec<(f64, f64)> { let g = super::grid(1); let c = 16. * std::f64::consts::PI.powi(2); cut.windows(2).flat_map(|k| { let h = (k[1] - k[0]) / 2.7; let g = &g; g.iter().map(move |(z, w)| { let p = z.sqrt(); let q = k[0] + h * p; (q * q, w * c / (2. * p.powi(3)) * h * 2. * q.powi(3) / c) }).collect::<Vec<_>>() }).collect() }
/// Everything that does not depend on the state: nodes and weights, regulators of the point and their rates.
pub struct Base { z: [f64; N], q: [f64; N], /** K of the point (P) - K of the point (z), spin 2 and trace */ r: [[f64; N]; 2], y: [[f64; N]; 2], /** vector regulator and its rate */ a: [f64; N], da: [f64; N], /** rate of the vector regulator per unit eta_A */ de: [f64; N], pub eta: f64, /** the vector regulator follows Z */ pub own: bool }
impl Base { pub fn follow(mut self) -> Base { self.own = true; self } }
/// Gravity at nodes: w, C, D.
#[derive(Clone)]
pub struct Grav { w: f64, c: [f64; N], d: [f64; N], /** G - 1 and dG / dln(1/k): the graviton regulator is the regulator of the point multiplied by G */ pub up: (f64, f64) }
impl Base {
    pub fn new(p: &Point) -> Base { Base::by(p, &CUT) }
    fn by(p: &Point, cut: &[f64; CUT.len()]) -> Base { let g = knots(cut); let z: [f64; N] = std::array::from_fn(|i| g[i].0); let l = z.map(|z| p.legs(z)); let e = p.eta; let k = |two: bool| std::array::from_fn(|i| { let g = if two { l[i].t } else { l[i].s }; 1. / g[0] - p.kin(two, z[i]).0 }); let y = |two: bool| std::array::from_fn(|i| { let g = if two { l[i].t } else { l[i].s }; -g[1] / (g[0] * g[0]) });
        Base { z, q: std::array::from_fn(|i| 0.5 * g[i].1), r: [k(true), k(false)], y: [y(true), y(false)], a: std::array::from_fn(|i| z[i] / l[i].a[0] - z[i]), da: std::array::from_fn(|i| { let a = l[i].a; -z[i] * (a[1] + a[2] * e[0] + a[3] * e[1] + a[4] * e[2]) / (a[0] * a[0]) }), de: std::array::from_fn(|i| { let a = l[i].a; -z[i] * a[4] / (a[0] * a[0]) }), eta: e[2], own: false } }
    /// The same from ready C(z), D(z).
    pub fn grav_by(&self, w: f64, f: &dyn Fn(f64) -> (f64, f64)) -> Grav { let v = self.z.map(f); Grav { w, c: v.map(|v| v.0), d: v.map(|v| v.1), up: (0., 0.) } }
    pub fn grav(&self, r: &Row) -> Grav { let p = r.point(1., 0.); Grav { w: r.w, c: self.z.map(|z| p.c.at(z).0), d: self.z.map(|z| p.d.at(z).0), up: (0., 0.) } }
}
impl Grav { /** Between records - linear in tau (w and growing G - 1 and dG - in the logarithm). */ fn mix(a: &Grav, b: &Grav, s: f64) -> Grav { let f = |x: &[f64; N], y: &[f64; N]| std::array::from_fn(|i| (1. - s) * x[i] + s * y[i]); Grav { w: a.w * (b.w / a.w).powf(s), c: f(&a.c, &b.c), d: f(&a.d, &b.d), up: { let f = |a: f64, b: f64| if a > 0. && b > 0. { a * (b / a).powf(s) } else { (1. - s) * a + s * b }; (f(a.up.0, b.up.0), f(a.up.1, b.up.1)) } } } }
/// Contribution of l_2 to eta_A - a loop with one constant F^4 vertex, independent of the external momentum: l_2 (t + sum_j v_j eta_A(z_j)); returns t and pairs (z_j, v_j). a - regulator.
pub fn tadpole(a: f64) -> Vec<(f64, f64, f64)> { let sp = 3. * super::SM[1] + 1.; let g = knots(&CUT); let u = |z: f64| { let r = a * (-z * z).exp(); (r, z / (z + r).powi(2)) }; g.iter().map(|&(z, w)| { let (r, u) = u(z); (z, sp * w * u * 2. * r * (1. + 2. * z * z), -sp * w * u * r) }).collect() }
/// Nodes ln Y with step h. l_2 is taken from the first two, and its error is proportional to y0: at 1e-4 eta on the path is shifted by 0.004, at 1e-5 - by 0.0004.
pub struct Axis { pub y: Vec<f64>, h: f64 }
impl Axis { pub fn new(y0: f64, ym: f64, n: usize) -> Axis { let h = (ym / y0).ln() / n as f64; Axis { y: (0..=n).map(|i| y0 * (h * i as f64).exp()).collect(), h } } }
/// Equation at one gravity state, unknowns f = l/Y at the axis nodes.
pub struct Line<'a> { b: &'a Base, x: &'a Axis, /** T/2 and (2 T + S)/3, their rates */ g: [[f64; N]; 2], dg: [[f64; N]; 2], nv: f64, /** V'(0) = c0 + c1 l_2 + (eta - eta*) (c2 + c3 l_2) at Z = 1 */ c: [f64; 4], /** the signs of the graviton propagators are right: T > 0, S < 0 */ ok: bool }
/// Rate df/dtau, its derivatives in the neighbors (f_{i-1}, f_i, f_{i+1}), in Z and in eta.
#[derive(Default)]
struct Rate { g: Vec<f64>, j: Vec<[f64; 5]>, /** d eta / d f_1 = - d eta / d f_0 */ e: f64 }
impl Line<'_> {
    pub fn new<'a>(b: &'a Base, x: &'a Axis, s: &Grav) -> Line<'a> {
        let (mut g, mut dg) = ([[0.; N]; 2], [[0.; N]; 2]); let mut ok = true; let up = 1. + s.up.0; for i in 0..N { let z = b.z[i]; let r = [0, 1].map(|k| up * b.r[k][i]); let y = [0, 1].map(|k| up * b.y[k][i] - s.up.1 * b.r[k][i]); let t = 1. / (r[0] + 0.5 * z * (s.w + s.d[i] * z)); let u = 1. / (r[1] - 0.25 * z * (s.w + 3. * s.c[i] * z)); ok &= t > 0. && u < 0.; let (dt, du) = (-y[0] * t * t, -y[1] * u * u); g[0][i] = 0.5 * t; g[1][i] = (2. * t + u) / 3.; dg[0][i] = 0.5 * dt; dg[1][i] = (2. * dt + du) / 3.; }
        let mut l = Line { b, x, g, dg, nv: super::SM[1], c: [0.; 4], ok };
        if b.own { let sp = 3. * l.nv + 1.; for i in 0..N { let (z, r, q) = (b.z[i], b.a[i], b.q[i]); let p = r + z; let t = 2. * g[0][i] + g[1][i]; let dt = 2. * dg[0][i] + dg[1][i]; for (k, dr, on) in [(0, b.da[i], 1.), (2, b.de[i], 0.)] { l.c[k] += q * (on * dt * r / p + t * dr / p - t * r * dr / (p * p)); l.c[k + 1] -= q * 2. * sp * dr * z / (p * p); } } } // order Y: 2 ln(1 + T r Y/2 / P) + ln(1 + g r Y / P), and 3 n_v ln P + X z / P at d = 1 + 2 l_2 Y, X = 2 l_2 Y
        l
    }
    /// Z = l'(0) and l_2: near zero f = Z + l_2 Y.
    pub fn low(&self, f: &[f64]) -> (f64, f64) { let y = &self.x.y; let l2 = (f[1] - f[0]) / (y[1] - y[0]); (f[0] - l2 * y[0], l2) }
    /// eta at given l_2 and its derivative.
    fn eta(&self, l2: f64) -> (f64, f64) { if !self.b.own { return (self.b.eta, 0.); } let c = self.c; let s = self.b.eta; let (u, v) = (-(c[0] + c[1] * l2) + s * (c[2] + c[3] * l2), 1. + c[2] + c[3] * l2); (u / v, ((-c[1] + s * c[3]) - u / v * c[3]) / v) }
    #[cfg(test)]
    fn v(&self, y: f64, d: f64, x: f64) -> Option<[f64; 4]> { self.at(y, d, x, self.b.eta) }
    /// V and derivatives in d, x and eta; None - the determinant or the graviton propagator itself changed sign. Four nodes at once.
    fn at(&self, y: f64, d: f64, x: f64, eta: f64) -> Option<[f64; 4]> {
        if !self.ok { return None; } let b = self.b; let sp = 3. * (self.nv - 1.); let (mut s, mut sd, mut sx, mut se, mut low) = ([0.; 4], [0.; 4], [0.; 4], [0.; 4], [f64::INFINITY; 4]); let up_by = eta - b.eta;
        for k in (0..N).step_by(4) { for l in 0..4 { let i = k + l; let (z, r, dr, q) = (b.z[i], b.a[i], b.da[i] + up_by * b.de[i], b.q[i]); let p = r + d * z; let c = r + x * z;
            let (a1, a1d) = { let h = y * (self.dg[0][i] * r + self.g[0][i] * dr); (dr + d * h, h) }; let (b1, b1d) = { let h = y * self.g[0][i] * r; (p + d * h, z + h) };
            let (a0, a0d) = { let h = y * (self.dg[1][i] * c + self.g[1][i] * dr); (dr + d * h, h) }; let (b0, b0d) = { let h = y * self.g[1][i] * c; (p + x * z + d * h, z + h) }; let (a0x, b0x) = (d * y * self.dg[1][i] * z, z * (1. + d * y * self.g[1][i]));
            let (i1, i0, ip) = (1. / b1, 1. / b0, 1. / p); let (u1, u0, up) = (a1 * i1, a0 * i0, dr * ip);
            s[l] += q * (2. * u1 + u0 + sp * up); sd[l] += q * (2. * i1 * (a1d - u1 * b1d) + i0 * (a0d - u0 * b0d) - sp * ip * up * z); sx[l] += q * i0 * (a0x - u0 * b0x); se[l] += q * b.de[i] * (2. * i1 * (1. + d * y * self.g[0][i]) + i0 * (1. + d * y * self.g[1][i]) + sp * ip); let m = b1.min(b0).min(p); low[l] = if m < low[l] { m } else { low[l] }; } }
        if low.iter().all(|m| *m > 0.) { Some([s, sd, sx, se].map(|s| s.iter().sum())) } else { None }
    }
    /// None - the Hessian lost positivity.
    fn rate(&self, f: &[f64], o: &mut Rate) -> Option<()> {
        let n = f.len() - 1; let h = self.x.h; let e = (-h).exp(); let (h1, h2) = (2. * h.sinh(), 2. * (h.cosh() - 1.)); /* differences in ln Y, exact on 1 and Y: near zero f = Z + l_2 Y */ let (z, l2) = self.low(f); let (eta, el) = self.eta(l2); let [v0, vz, _, ve] = self.at(0., z, 0., eta)?; o.e = el / (self.x.y[1] - self.x.y[0]); o.g.clear(); o.j.clear();
        for i in 0..=n { let c = f[i]; let m = if i > 0 { f[i - 1] } else { c - (f[1] - c) * e }; let p = if i < n { f[i + 1] } else { c * c / m }; let (ft, s) = ((p - m) / h1, (p - 2. * c + m) / h2); let (d, x, y) = (c + ft, ft + s, self.x.y[i]); let [v, vd, vx, vn] = self.at(y, d, x, eta)?; o.g.push(4. * c - (4. + eta) * d - (v - v0) / y);
            let gd = -(4. + eta) - vd / y; let gx = -vx / y; let mut w = [-gd / h1 + gx * (-1. / h1 + 1. / h2), 4. + gd - 2. * gx / h2, gd / h1 + gx * (1. / h1 + 1. / h2), vz / y, -d - (vn - ve) / y];
            if i == 0 { w[1] += w[0] * (1. + e); w[2] -= w[0] * e; w[0] = 0.; } if i == n { let r = c / m; w[1] += w[2] * 2. * r; w[0] -= w[2] * r * r; w[2] = 0.; } o.j.push(w); }
        Some(())
    }
    pub fn speed(&self, f: &[f64]) -> Option<Vec<f64>> { let mut r = Rate::default(); self.rate(f, &mut r)?; Some(r.g) }
    /// f = b + c g(f) by Newton from guess; returns f and g.
    fn stage(&self, b: &[f64], c: f64, guess: &[f64]) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = b.len() - 1; let mut f = guess.to_vec(); let k = 1. / (self.x.h.exp() - 1.); let mut r = Rate::default(); let mut a: Vec<[f64; 6]> = Vec::with_capacity(n + 1); let mut x = Vec::with_capacity(n + 1); // Z = (1 + k) f_0 - k f_1
        for _ in 0..12 { self.rate(&f, &mut r)?; a.clear(); a.extend((0..=n).map(|i| { let j = r.j[i]; [-c * j[0], 1. - c * j[1], -c * j[2], -c * (j[3] * (1. + k) - j[4] * r.e), -c * (-j[3] * k + j[4] * r.e), b[i] + c * r.g[i] - f[i]] })); // row: f_{i-1}, f_i, f_{i+1}, f_0, f_1, right side
            for i in (2..=n).rev() { let w = a[i]; let q = a[i - 1][2] / w[1]; let u = &mut a[i - 1]; u[1] -= q * w[0]; for s in 3..6 { u[s] -= q * w[s]; } u[2] = 0.; }
            let (p, s, t) = (a[0][1] + a[0][3], a[0][2] + a[0][4], a[0][5]); let (u, v, w) = (a[1][0] + a[1][3], a[1][1] + a[1][4], a[1][5]); let det = p * v - s * u; x.clear(); x.push((t * v - s * w) / det); x.push((p * w - t * u) / det);
            for i in 2..=n { x.push((a[i][5] - a[i][3] * x[0] - a[i][4] * x[1] - a[i][0] * x[i - 1]) / a[i][1]); }
            let mut e = 0f64; for (f, x) in f.iter_mut().zip(&x) { *f += x; e = e.max((x / *f).abs()); } if !e.is_finite() || e > 1. || f.iter().any(|f| *f <= 0.) { return None; } if e < 1e-9 { let g = f.iter().zip(b).map(|(f, b)| (f - b) / c).collect(); return Some((f, g)); } }
        None
    }
    /// Rest: g(f) = 0 from a close f.
    pub fn settle(&self, f: &[f64]) -> Option<Vec<f64>> { Some(self.stage(f, 1e9, f)?.0) }
}
/// Record of the running: tau, w, Z, l_2, eta_A; eta_A at the same Z without l_2; f.
pub struct Mark { pub t: f64, pub w: f64, pub z: f64, pub l2: f64, pub eta: f64, pub bare: f64, pub f: Vec<f64> }
/// Point solution: eta_A* at which the rest gives Z = 1 (the vector regulator with its own eta_A), and f at the nodes. The solution is attracting, so it is approached by running at fixed gravity, where after each step Z is returned to 1, and eta* is taken from the current l; the start is a curve with the needed growth. Then secants in eta: Z is almost indifferent, they cannot be started from far away.
pub fn fixed(s: &Row, a: f64, x: &Axis) -> Option<(f64, Vec<f64>)> {
    let g = Base::new(&s.point(a, 0.)).grav(s); let mut eta = -0.5; let mut f: Vec<f64> = x.y.iter().map(|y| (1. + 23. * y).powf(0.13)).collect(); let (mut h, mut t) = (0.003, 0.);
    while t < 6. { let b = Base::new(&s.point(a, eta)); let l = Line::new(&b, x, &g); match l.stage(&f, h, &f) { Some((u, g)) => { let z = l.low(&u).0; eta += l.low(&g).0 / z; f = u.iter().map(|f| f / z).collect(); t += h; h = (1.4 * h).min(0.3); } None => { h *= 0.3; if h < 1e-7 { return None; } } } }
    let at = |eta: f64, f: &[f64]| { let b = Base::new(&s.point(a, eta)); let l = Line::new(&b, x, &g); let f = l.settle(f)?; Some((l.low(&f).0 - 1., f)) };
    let (mut e0, mut e1) = (eta, eta + 1e-5); let (mut z0, f) = at(e0, &f)?; let (mut z1, mut f) = at(e1, &f)?; for _ in 0..20 { let e = e1 - z1 * (e1 - e0) / (z1 - z0); (e0, z0) = (e1, z1); e1 = e; (z1, f) = at(e, &f)?; if z1.abs() < 1e-8 { return Some((e, f)); } } None
}
/// Running along rows from f; tol - step tolerance in f. The second - whether it reached the end. Steps do not jump over records: between them the path is smooth.
pub fn run(rows: &[Row], b: &Base, ax: &Axis, f: Vec<f64>, tol: f64) -> (Vec<Mark>, bool) { run_by(&rows.iter().map(|r| r.t).collect::<Vec<_>>(), &rows.iter().map(|r| b.grav(r)).collect::<Vec<_>>(), b, ax, f, tol) }
/// The same along the ready gravity gs at moments ts.
pub fn run_by(ts: &[f64], gs: &[Grav], b: &Base, ax: &Axis, mut f: Vec<f64>, tol: f64) -> (Vec<Mark>, bool) {
    const G: f64 = 0.435866521508459; let c2 = 0.5 * (1. + G); let v = [-(6. * G * G - 16. * G + 1.) / 4., (6. * G * G - 20. * G + 5.) / 4., G]; let e2 = (0.5 - G) / (c2 - G); let bh = [1. - e2, e2]; let n = f.len() - 1;
    let mark = |t: f64, s: &Grav, f: &[f64]| -> Option<Mark> { let l = Line::new(b, ax, s); let (z, l2) = l.low(f); let g = l.speed(f)?; let g0 = l.speed(&vec![z; n + 1]).map_or(f64::NAN, |g| g[0]); Some(Mark { t, w: s.w, z, l2, eta: if b.own { l.eta(l2).0 } else { b.eta + l.low(&g).0 / z }, bare: if b.own { l.eta(0.).0 } else { b.eta + g0 / z }, f: f.to_vec() }) };
    let mut o = vec![]; let Some(m) = mark(ts[0], &gs[0], &f) else { return (o, false) }; o.push(m); let mut h = 1e-3;
    for (r, w) in ts.windows(2).zip(gs.windows(2)) { let (t0, dt) = (r[0], r[1] - r[0]); let mut t = t0; while t < r[1] - 1e-12 { let s = f64::min(h, r[1] - t); let at = |c: f64| Line::new(b, ax, &Grav::mix(&w[0], &w[1], (t + c * s - t0) / dt)); let add = |k: &[(f64, &Vec<f64>)]| -> Vec<f64> { (0..=n).map(|i| f[i] + s * k.iter().map(|(c, k)| c * k[i]).sum::<f64>()).collect() };
            let step = || { let (x, k1) = at(G).stage(&f, G * s, &f)?; let (x, k2) = at(c2).stage(&add(&[(c2 - G, &k1)]), G * s, &x)?; let (x, _) = at(1.).stage(&add(&[(v[0], &k1), (v[1], &k2)]), G * s, &x)?; let l = add(&[(bh[0], &k1), (bh[1], &k2)]); let e = x.iter().zip(&l).map(|(x, l)| ((x - l) / x).abs()).fold(0., f64::max); Some((x, e)) };
            match step() { Some((x, e)) if e <= tol => { t += s; f = x; let k = (0.9 * (tol / e.max(1e-300)).powf(1. / 3.)).min(3.); if s == h || k < 1. { h *= k; } } Some((_, e)) => h = s * (0.9 * (tol / e).powf(1. / 3.)).clamp(0.1, 0.8), None => h = s * 0.3 }
            if h < 1e-9 { if let Some(m) = mark(t, &Grav::mix(&w[0], &w[1], (t - t0) / dt), &f) { o.push(m); } return (o, false); } }
        match mark(r[1], &w[1], &f) { Some(m) => o.push(m), None => return (o, false) } }
    (o, true)
}
#[cfg(test)]
mod tests {
    use super::*; use crate::{field::Field, ode::Ode, Legs};
    fn row(p: &Point) -> Row { let ps: Vec<f64> = (0..60).map(|i| 0.1 * i as f64).collect(); Row { t: 0., w: p.w, c: ps.iter().map(|q| p.c.at(q * q).0).collect(), d: ps.iter().map(|q| p.d.at(q * q).0).collect(), p: ps } }
    /// Formula against the 9 x 9 Hessian by blocks (ode.rs), a foreign state at the point regulator; derivatives - by differences.
    #[test]
    fn formula() { let p = &crate::points()[3]; let st = Point { name: "", a: p.a, w: p.w, c: p.c.clone(), d: p.d.clone(), eta: [0., 0., -0.47], own: None }; let mut r = row(p); r.w *= 3.; for (c, d) in r.c.iter_mut().zip(&mut r.d) { *c *= 0.7; *d += 0.01; } let q = r.point(p.a, 0.); let b = Base::by(&st, &[0., 0.675, 1.35, 2.025, 2.7]); let g = b.grav(&r); let ax = Axis::new(1e-4, 1e3, 100); let l = Line::new(&b, &ax, &g); let free = l.v(0., 1., 0.).unwrap()[0]; // ode.rs measures V from the free field
        let legs = |z: f64| -> Legs { let mut l = st.legs(z); let rg = st.a * (-z * z).exp(); for (two, g) in [(true, &mut l.t), (false, &mut l.s)] { let k = q.kin(two, z).0 + st.kin(two, z + rg).0 - st.kin(two, z).0; let y = -g[1] / (g[0] * g[0]); *g = [1. / k, -y / (k * k), 0., 0., 0.]; } l }; let o = Ode::new(&Field::by(&legs, st.eta, 1., 4, 16, 12.), -0.47, false, true);
        let mut no = 0; for y in [1e-3, 0.3, 5., 300.] { for (d, x) in [(1., 0.01), (1.4, 0.2), (2., -0.05), (0.7, 0.3), (1., -0.5), (1., -3.)] { let (u, v) = (o.slice(y, d, x, -0.47), l.v(y, d, x)); assert!(u.is_some() == v.is_some(), "{y} {d} {x}: positivity"); let (Some(u), Some(v)) = (u, v) else { no += 1; continue }; let u = Ode::v(&u, x); println!("{y}: {} {}", u.0, v[0] - free); assert!((v[0] - free - u.0).abs() < 1e-11 * (1. + free.abs()) && (v[2] / u.1 - 1.).abs() < 1e-9); let n = |d: f64, x: f64| l.v(y, d, x).unwrap()[0]; let e = 1e-5; assert!((v[1] - (n(d + e, x) - n(d - e, x)) / (2. * e)).abs() < 1e-6 * (1. + v[1].abs())); } } let mut bad = r.clone(); for d in bad.d.iter_mut() { *d -= 1.; } assert!(Line::new(&b, &ax, &b.grav(&bad)).v(1e-3, 1., 0.).is_none(), "T < 0"); println!("rejected {no}"); assert!(no > 0 && no < 16); }
    /// The point against the former solution (ode.rs) and its own grid; the rate derivatives are correct.
    #[test]
    fn rest() { let p = &crate::points()[3]; let r = row(p); let sol = |n: usize, y0: f64| { let ax = Axis::new(y0, 1e3, n); let (eta, f) = fixed(&r, p.a, &ax).unwrap(); let b = Base::new(&r.point(p.a, eta)); let l2 = Line::new(&b, &ax, &b.grav(&r)).low(&f).1; (eta, l2, f) }; let (eta, l2, f) = sol(160, 1e-4); let fine = sol(320, 1e-5); println!("eta {eta}, l2 {l2}; finer {} {}", fine.0, fine.1); assert!((fine.0 + 0.464527).abs() < 2e-4 && (fine.1 / 3.01343 - 1.).abs() < 2e-4 && (eta - fine.0).abs() < 4e-4);
        let ax = Axis::new(1e-4, 1e3, 160); let b = Base::new(&r.point(p.a, eta)); let l = Line::new(&b, &ax, &b.grav(&r)); let mut o = Rate::default(); l.rate(&f, &mut o).unwrap(); assert!(o.g.iter().all(|g| g.abs() < 1e-8)); let k = 1. / (ax.h.exp() - 1.);
        for j in [0, 1, 2, 40, 120, 160] { let q = 1e-6 * f[j]; let at = |s: f64| { let mut x = f.clone(); x[j] += s * q; l.speed(&x).unwrap() }; let (a, b) = (at(1.), at(-1.)); for i in 0..=160usize { let w = (a[i] - b[i]) / (2. * q); let z = o.j[i][3] * if j == 0 { 1. + k } else if j == 1 { -k } else { 0. }; let v = z + if j + 1 == i { o.j[i][0] } else if j == i { o.j[i][1] } else if j == i + 1 { o.j[i][2] } else { 0. }; assert!((w - v).abs() < 1e-3 * (1. + v.abs() + z.abs()), "{i} {j} {w} {v}"); } } }
    /// The regulator follows Z: the point is the same and stands still; eta = -V'(0); the rate and its derivatives off the point - against differences.
    #[test]
    fn follows() { let p = &crate::points()[3]; let r = row(p); let ax = Axis::new(1e-5, 1e3, 200); let (eta, f) = fixed(&r, p.a, &ax).unwrap(); let b = Base::new(&r.point(p.a, eta)).follow(); let g = b.grav(&r); let l = Line::new(&b, &ax, &g); assert!((l.eta(l.low(&f).1).0 - eta).abs() < 1e-3 && l.speed(&f).unwrap()[..150].iter().all(|g| g.abs() < 3e-3), "{:?}", l.eta(l.low(&f).1));
        let mut q = r.clone(); q.w *= 1.5; for c in q.c.iter_mut() { *c *= 0.8; } let g = b.grav(&q); let l = Line::new(&b, &ax, &g); for l2 in [0., 2.] { let e = 1e-6; let (eta, de) = l.eta(l2); let v = |y: f64| l.at(y, 1. + 2. * l2 * y, 2. * l2 * y, eta).unwrap()[0]; let n = (v(e) - v(-e)) / (2. * e); let t = tadpole(p.a); let add = l2 * t.iter().map(|x| x.1 + eta * x.2).sum::<f64>(); let bare = l.c[0] + (eta - b.eta) * l.c[2]; assert!((eta + bare - add).abs() < 1e-9 * (1. + bare.abs()), "{eta} {bare} {add}"); println!("{eta} {}", -n); assert!((n + eta).abs() < 1e-5 && (de - (l.eta(l2 + 1e-4).0 - l.eta(l2 - 1e-4).0) / 2e-4).abs() < 1e-6 * (1. + de.abs())); }
        let mut o = Rate::default(); l.rate(&f, &mut o).unwrap(); let k = 1. / (ax.h.exp() - 1.); for j in [0, 1, 2, 100] { let q = 1e-7 * f[j]; let at = |s: f64| { let mut x = f.clone(); x[j] += s * q; l.speed(&x).unwrap() }; let (a, b) = (at(1.), at(-1.)); for i in 0..=200usize { let w = (a[i] - b[i]) / (2. * q); let v = if j == 0 { o.j[i][3] * (1. + k) - o.j[i][4] * o.e } else if j == 1 { -o.j[i][3] * k + o.j[i][4] * o.e } else { 0. } + if j + 1 == i { o.j[i][0] } else if j == i { o.j[i][1] } else if j == i + 1 { o.j[i][2] } else { 0. }; let big = o.j[i][3].abs() * k + (o.j[i][4] * o.e).abs(); assert!((w - v).abs() < 1e-3 * (1. + v.abs() + big), "{i} {j} {w} {v}"); } } }
    /// Working nodes against dense ones (60 segments) on the l_2 source and on V'(0), w up to 30 (further the differences in Y drown in rounding).
    #[test]
    fn dense() { let z: Vec<f64> = vec![0., 1., 10., 100.]; let p = &crate::points()[3]; let star = Point { name: "", a: 2., w: p.w, c: p.c.clone(), d: p.d.clone(), eta: [0., 0., -0.47], own: None }; let ax = Axis::new(1e-4, 1e3, 100);
        for (w, up) in [(0.03, 0.), (0.3, 0.), (3., 0.), (30., 0.), (0.3, 0.7), (3., 40.)] { let r = if w < 1. { Row { w, ..row(p) } } else { Row { t: 0., w, c: vec![1.5; 4], d: vec![-0.25; 4], p: z.iter().map(|z| z.sqrt()).collect() } }; let q = r.point(2., 0.);
            let legs = |z: f64| -> Legs { let mut l = star.legs(z); let rg = star.a * (-z * z).exp(); for (two, g) in [(true, &mut l.t), (false, &mut l.s)] { let r = star.kin(two, z + rg).0 - star.kin(two, z).0; let k = q.kin(two, z).0 + (1. + up) * r; let y = -(1. + up) * g[1] / (g[0] * g[0]) - 2. * up * r; *g = [1. / k, -y / (k * k), 0., 0., 0.]; } l }; let u = Field::by(&legs, star.eta, 1., 60, 16, 12.).flow(&[], 2, 1e-3 * w.min(1.));
            let b = Base::new(&star); let mut g = b.grav(&r); g.up = (up, 2. * up); let l = Line::new(&b, &ax, &g); let e = 1e-4 * w.min(1.); let v = |y: f64| l.v(y, 1., 0.).unwrap()[0]; let (a, c, o) = (v(e), v(-e), v(0.)); let m = [(a - c) / (2. * e), (a + c - 2. * o) / (2. * e * e)]; println!("w {w}: {:.6} {:.6}, {:.4e} {:.4e}", u[0], m[0], u[1], m[1]); assert!((m[0] / u[0] - 1.).abs() < 2e-3 && (m[1] / u[1] - 1.).abs() < 1e-2); } }
    /// At fixed gravity l has no growing directions. There is one slow one: field stretching, l(Y) -> l(Y q), rate about -0.015; the rest decays faster than twofold per unit of tau.
    #[test]
    fn calm() { let p = &crate::points()[3]; let r = row(p);
        for n in [100usize, 200] { let ax = Axis::new(1e-4, 1e3, n); let (eta, base) = fixed(&r, p.a, &ax).unwrap(); let b = Base::new(&r.point(p.a, eta)); let rows: Vec<Row> = (0..=6).map(|i| Row { t: i as f64, ..r.clone() }).collect(); let far = 5 * n / 7; // up to Y = 10
            for (z, k) in [(0.05, 0.), (0., 0.05), (0., -0.05)] { let g: Vec<f64> = base.iter().zip(&ax.y).map(|(f, y)| f * (1. + z + k * y / (1. + y))).collect(); let (o, ok) = run(&rows, &b, &ax, g, 1e-6); assert!(ok);
                // remainder after fitting the stretching by Z: l(Y q)/Y = q f(Y q), q = Z
                let e: Vec<(f64, f64)> = o.iter().map(|m| { let s = m.z.ln() / ax.h; let q = |i: usize| { let x = (i as f64 + s).clamp(0., n as f64 - 1.); let j = x as usize; let u = x - j as f64; m.z * ((1. - u) * base[j] + u * base[j + 1]) }; (m.z.ln(), (0..far).map(|i| (m.f[i] / q(i) - 1.).abs()).fold(0., f64::max)) }).collect(); println!("grid {n}, {z} {k}: ln Z and remainder {e:.5?}"); let last = e[6].0.abs(); assert!(last < e[5].0.abs() + 1e-7 && e[6].1 < 0.15 * e[0].1.max(0.02)); } } }
    /// Source of l_2 at l = Y, pure GR and w -> oo: 2/(16 pi^2) per unit growth of ln q^2 of the window between the graviton and vector thresholds, multiplied by the sum f1 + .. + f4 from the table at A = 0 (-1/4); above the vector threshold (A = 1) the sum is zero.
    /// Frozen regulator: graviton threshold q^2 ~ k^4/M^2, vector ~ k^2, the window grows by 2. Own regulator: the thresholds move together, there is no source.
    #[test]
    fn far() { let z: Vec<f64> = vec![0., 1., 10., 100.]; let mk = |w: f64| Point { name: "", a: 2., w, c: Fun::new(&z, &[0.; 4], false), d: Fun::new(&z, &[0.; 4], false), eta: [0.; 3], own: None };
        let at = |w: f64, own: bool| { let (star, x) = (mk(1.), mk(w)); let l = |z: f64| { let mut l = x.legs(z); let r = x.a * (-z * z).exp(); let o = star.legs(z); for (b, g, h) in [(0.5, &mut l.t, o.t), (-0.25, &mut l.s, o.s)] { if own { g[1] += 2. * b * w * r * g[0] * g[0]; } else { let k = b * (w * z + r); *g = [1. / k, h[1] / (h[0] * h[0]) / (k * k), 0., 0., 0.]; } } l }; Field::by(&l, [0.; 3], 1., 60, 16, 12.).flow(&[], 2, 1e-3 * w)[1] * w * w * 16. * std::f64::consts::PI.powi(2) }; // own: k d/dk at constant M^2 = w k^2
        for w in [100., 1e3] { println!("w {w}: 16 pi^2 w^2 per l2 source: point regulator {:.4}, own {:.1e}", at(w, false), at(w, true)); }
        assert!((at(1e3, false) - 1.).abs() < 0.03 && at(1e3, true).abs() < 1e-4); }
}
