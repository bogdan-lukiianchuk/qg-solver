//! Graviton and ghost loops with two, three and four external h: W_n = ∂̃ ( ½ Tr ln S'' - Tr ln M ), ∂̃ - regulator rate. The line with the regulator stands at the start of the chain, so the integral over its momentum q converges as e^{-q^4}:
//! W = -Σ_i Y_i / K_i^2 <m_i, Σ_t M_{all - t} x_t>, x_0 = m_i, x_s = -(2 / K) Σ_t M_{s - t} x_t; for ghosts W = +Σ_c R' / P^2 <c, Σ_t M_{all - t} x_t>, x_s = -(1 / P) Σ_t M_{s - t} x_t.
use crate::{field::plus, loops::{neg, triples, Links, Spot}, ratio::through, state::State, tower::*};
use fluct::{geom::{modes, WAVES}, hh::{diffs, dn}};
use gamma2::{geo::{ID, M4, V4}, kernel::par, num::gl};
use std::f64::consts::PI;
fn dot4(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
fn dot(a: &M4, b: &M4) -> f64 { let mut s = 0.; for i in 0..16 { s += a[i] * b[i]; } s }
/// Six modes at any momentum: modes along axis 3, reflected so that axis 3 goes into the direction of q.
pub fn waves(q: &V4) -> [M4; 6] {
    let r = dot4(q, q).sqrt(); let m = modes([0., 1.]); let s = if q[3] > 0. { -1. } else { 1. }; let mut v: V4 = q.map(|x| x / r); v[3] -= s; let vv = dot4(&v, &v); let h: M4 = std::array::from_fn(|i| ID[i] - 2. * v[i / 4] * v[i % 4] / vv);
    m.map(|m| { let a: M4 = std::array::from_fn(|i| (0..4).map(|j| h[i / 4 * 4 + j] * m[4 * j + i % 4]).sum()); std::array::from_fn(|i| (0..4).map(|j| a[i / 4 * 4 + j] * h[4 * j + i % 4]).sum()) })
}
/// g[0] (spin 2 part) + g[1] (scalar) from a symmetric x at momentum k: the longitudinal parts are discarded.
fn line(x: &M4, k: &V4, g: [f64; 2]) -> M4 {
    let z = dot4(k, k); let u: V4 = std::array::from_fn(|a| (0..4).map(|b| x[4 * a + b] * k[b]).sum()); let uu = dot4(&u, k) / z; let tr = x[0] + x[5] + x[10] + x[15]; let t = (tr - uu) / 3.; let c = (4f64 / 3.).sqrt(); let s = c * (uu - 0.25 * tr);
    std::array::from_fn(|i| { let (a, b) = (i / 4, i % 4); let n = k[a] * k[b] / z; let d = if a == b { 1. } else { 0. }; let y = x[i] - (k[a] * u[b] + u[a] * k[b]) / z + n * uu; g[0] * (y - t * (d - n)) + g[1] * s * c * (n - 0.25 * d) })
}
/// Everything that defines the loops: vertices, propagator, regulators.
pub struct Set<'a> { pub tape: &'a Tape, pub f: &'a Funcs, pub s: &'a State, /** rate from matter: L with two h and vertices S[L]. The vertices are accurate only for |q| up to 2: further their contribution grows with the top, while that of the true matter loops does not. The poles are the same as for f: the pass over vertices is common */ pub l: Option<(&'a State, &'a Funcs)> }
impl Set<'_> {
    /// The whole line rate: regulator and matter.
    pub fn pace(&self, z: f64) -> [f64; 2] { let (y, l) = (self.s.pace(z), self.l.map_or([0.; 2], |l| l.0.bare(z))); [y[0] + l[0], y[1] + l[1]] }
    /// Graviton loop at momentum q of the line with the regulator, per unit d^4q. b - leg field, c - the same field with vertices S[L]: their rate is given by ½ Tr (S[L] G), G - the full propagator in the field.
    pub fn grav(&self, b: &Back, c: Option<&Back>, q: &V4, w: &mut Room) -> f64 {
        let ns = b.sets(); let full = ns - 1; let z = dot4(q, q); let (k, y) = (self.s.den(z), self.pace(z)); let m = waves(q); let mut sum = vec![[[0.; 16]; 6]; ns]; let mut o = 0.;
        for t in 0..full { let p: V4 = std::array::from_fn(|i| q[i] + b.momentum(t)[i]); let x = if t == 0 { m } else { let g = self.s.den(dot4(&p, &p)).map(|k| -2. / k); let x = sum[t].map(|x| line(&x, &p, g)); x };
            b.apply_to(&mut w.work, &p, &x, full ^ t, &mut w.out, c.map(|c| (c, &mut w.more))); if c.is_some() { for l in 0..6 { o += dot(&w.more[full ^ t][l], &m[l]) / k[(l == 5) as usize]; } } let mut u = full ^ t; while u != 0 { for l in 0..6 { for i in 0..16 { sum[t | u][l][i] += w.out[u][l][i]; } } u = (u - 1) & (full ^ t); } }
        for l in 0..6 { let i = (l == 5) as usize; o -= y[i] / (k[i] * k[i]) * dot(&sum[full][l], &m[l]); } o
    }
    /// Ghost loop: operator F[shift h], F h = (transverse div h, ½ |k| trace h).
    pub fn ghost(&self, legs: &[(M4, V4)], b: &Back, q: &V4) -> f64 {
        let ns = b.sets(); let full = ns - 1; let ks: Vec<V4> = (0..ns).map(|s| *b.momentum(s)).collect(); let [p0, _, rd] = fluct::hh::reg(self.s.a, dot4(q, q)); let bend = Bend::new(legs); let mut sum = vec![[[0.; 4]; 4]; ns]; let mut o = 0.;
        for t in 0..full { let p: V4 = std::array::from_fn(|i| q[i] + ks[t][i]); let g = -1. / fluct::hh::reg(self.s.a, dot4(&p, &p))[0];
            for c in 0..4 { let x: V4 = if t == 0 { std::array::from_fn(|i| (i == c) as usize as f64) } else { sum[t][c].map(|x| g * x) }; let rest = full ^ t; let d = shift_by(&bend, legs, &ks, &x, &p, rest);
                let mut u = rest; while u != 0 { let k: V4 = std::array::from_fn(|i| p[i] + ks[u][i]); let y = fix(&d[u], &k); for i in 0..4 { sum[t | u][c][i] += y[i]; } u = (u - 1) & rest; } } }
        for c in 0..4 { o += rd / (p0 * p0) * sum[full][c][c]; } o
    }
}
/// The rest command is a trial: the error over series is so far much larger than the answer, so this does not go into the solver. L of graviton and ghost loops, then the correction dL at each p with the error over series.
pub fn run(ln: &Links, s: &State, lm: &State, at: &[(f64, f64, f64)], ps: &[f64], (each, lots): (usize, usize), eta: f64, (nr, na, top): (usize, usize, f64), whole: bool, nt: usize) {
    let fit = |s: &State| { let (f, bad) = Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60., 6, 0.123, 2.81); println!("poles: error {bad:.1e}"); f }; let (f, l) = (fit(s), fit(lm)); let tape = Tape::new(6); let set = Set { tape: &tape, f: &f, s, l: if whole { Some((lm, &l)) } else { None } }; let c = std::time::Instant::now(); assert!(!whole || top * top == END, "the subtracted L and W must have the same top: {}", END.sqrt());
    let g = crate::ratio::of(s, "graviton and ghost loops", &|z| set.two(z, nr, na, top), nt); println!("{:.1} s", c.elapsed().as_secs_f64());
    for p in ps { for m in 0..2 { let c = std::time::Instant::now(); let v = set.rest(ln, &g, *p, m, at, each, eta, lots, true, nt); let n = lots as f64; let show = |f: &dyn Fn(&Out) -> f64| { let x: Vec<f64> = v.iter().map(|v| f(v)).collect(); let a = x.iter().sum::<f64>() / n; let e = (x.iter().map(|x| (x - a).powi(2)).sum::<f64>() / n / (n - 1.).max(1.)).sqrt(); format!("{a:+.5} ± {e:.5}") }; println!("p {p} {}: TOTAL {}; without p^4 {} (h^3 {}, h^4 {}); order p^4 {}; {:.0} s", ["spin 2", "scalar"][m], show(&|v| v.iter().flatten().flatten().sum()), show(&|v| (0..2).map(|n| v[n][0].iter().sum::<f64>()).sum()), show(&|v| v[0][0].iter().sum()), show(&|v| v[1][0].iter().sum()), show(&|v| (0..2).map(|n| v[n][1].iter().sum::<f64>()).sum()), c.elapsed().as_secs_f64());
        println!("  [loops, -S[L], eta_h] without p^4: h^3 {:+.5?}, h^4 {:+.5?}; p^4: h^3 {:+.5?}, h^4 {:+.5?}", [0, 1, 2].map(|k| v.iter().map(|v| v[0][0][k]).sum::<f64>() / n), [0, 1, 2].map(|k| v.iter().map(|v| v[1][0][k]).sum::<f64>() / n), [0, 1, 2].map(|k| v.iter().map(|v| v[0][1][k]).sum::<f64>() / n), [0, 1, 2].map(|k| v.iter().map(|v| v[1][1][k]).sum::<f64>() / n)); } }
}
impl Set<'_> {
    /// Rate of the ghost kinetic term from one graviton, in fractions of itself (z = p^2), [transverse ghost, longitudinal]: dM = ½ Σ_i M2(i, i) G_i - Σ_i M1(i) P^-1 M1(i) G_i, G_i = 2 / K_i; the rate is on the graviton line (with matter, if it is given) and on the ghost regulator.
    pub fn veil(&self, p: f64, nr: usize, na: usize, top: f64) -> [f64; 2] {
        let k: V4 = [0., 0., 0., p]; let mut e = vec![0., 0.35, 0.7, 1., 1.4, 2., 3.]; while e[e.len() - 1] * 1.7 < top { e.push(e[e.len() - 1] * 1.7); } e.push(top); for x in [p, 2. * p] { if x < top { let j = e.iter().position(|e| *e > x).unwrap(); if x - e[j - 1] > 0.1 * x { e.insert(j, x); } } } let mut o = [0.; 2];
        for s in e.windows(2) { for (r, wr) in gl(nr, s[0], s[1]) { for i in 1..=na { let a = PI * i as f64 / (na + 1) as f64; let w = wr * r.powi(3) / (8. * PI * PI) * 2. / (na + 1) as f64 * a.sin().powi(2); let q = [0., 0., r * a.sin(), r * a.cos()]; let z = r * r; let (kk, y) = (self.s.den(z), self.pace(z)); let m = waves(&q); let l: V4 = plus(&k, &q); let [pl, _, rl] = fluct::hh::reg(self.s.a, dot4(&l, &l));
            for (i, m) in m.iter().enumerate() { let j = (i == 5) as usize; let (g, dg) = (2. / kk[j], -2. * y[j] / (kk[j] * kk[j])); let legs = [(*m, q), (*m, neg(&q))]; let ks = [[0.; 4], q, neg(&q), [0.; 4]];
                for c in 0..4 { let x: V4 = std::array::from_fn(|a| (a == c) as usize as f64); let u = shift(&legs, &ks, &x, &k); let two = fix(&u[3], &k)[c]; let v = fix(&u[1], &l); let back = fix(&shift(&legs[1..], &ks[..1].iter().chain(&ks[2..3]).copied().collect::<Vec<_>>(), &v, &l)[1], &k)[c]; let d = 0.5 * dg * two - dg / pl * back + g * rl / (pl * pl) * back; o[(c == 3) as usize] += w * d * if c < 3 { 1. / 3. } else { 1. } / (p * p); } } } } } o
    }
}
/// Gauge condition as a vector: transverse part of div d and along k - ½ |k| trace d.
fn fix(d: &M4, k: &V4) -> V4 { let v: V4 = std::array::from_fn(|a| (0..4).map(|b| d[4 * a + b] * k[b]).sum()); let z = dot4(k, k); let l = 0.5 * (d[0] + d[5] + d[10] + d[15]) - dot4(&v, k) / z; std::array::from_fn(|i| v[i] + l * k[i]) }
/// Points along the ray and weights of the formula linear in W' for V from W' = (a - d/dln t) V: near zero - a polynomial in t^2, further on - Gauss in ln t. Parts: [without order p^4, order p^4].
pub struct Ray { pub ts: Vec<f64>, lo: f64, near: usize, far: Vec<(f64, f64)> }
impl Ray {
    pub fn new(big: f64) -> Ray { Ray::with(big, LOW, 5) }
    /// low - up to which leg momentum a polynomial, near - number of points on it.
    pub fn with(big: f64, low: f64, near: usize) -> Ray { let lo = (low / big).min(1.); let far: Vec<(f64, f64)> = if lo < 1. { let u = (1. / lo).ln(); let n = (u / 1.5).ceil() as usize; (0..n).flat_map(|i| gl(4, lo.ln() + u * i as f64 / n as f64, lo.ln() + u * (i + 1) as f64 / n as f64)).collect() } else { vec![] }; let ts = (0..near).map(|i| lo * (0.5 * (1. - (PI * (i as f64 + 0.5) / near as f64).cos())).sqrt()).chain(far.iter().map(|x| x.0.exp())).collect(); Ray { ts, lo, near, far } }
    /// Weights at given a: the formula is applied to unit sets.
    pub fn weights(&self, a: f64) -> Vec<[f64; 2]> { let n = self.near; let x: Vec<f64> = self.ts[..n].iter().map(|t| (t / self.lo).powi(2)).collect(); (0..self.ts.len()).map(|j| { let y: Vec<f64> = (0..n).map(|i| (i == j) as usize as f64).collect(); let c: Vec<f64> = through(&x, &y).iter().enumerate().map(|(i, c)| c / self.lo.powi(2 * i as i32)).collect();
        let mut o = c[0] / a + c[1] / (a - 2.) - (3..n).map(|i| c[i] * self.lo.powf(2. * i as f64 - a) / (2. * i as f64 - a)).sum::<f64>(); for (i, (u, g)) in self.far.iter().enumerate() { let t = u.exp(); o -= g * t.powf(-a) * ((n + i == j) as usize as f64 - c[0] - c[1] * t * t - c[2] * t.powi(4)); } [o, c[2] / (a - 4.)] }).collect() }
}
/// Up to which leg momentum the loop is a polynomial: the denominators change on the scale 0.15-0.3.
const LOW: f64 = 0.15;
/// Point in q: low indices - uniform in four dimensions (fractional parts), shift shift. A share tail of the points is the tail 1 / (1 + z) up to z = q^2 = END: further the matter rate dies out on averaging over angles while the spread grows; the rest - weight of the regulator, with scalar width span: with a narrow density the spread would be infinite; returns q and 1 / density over d^4q / (2 pi)^4.
fn aim(j: u64, shift: &[f64; 5], tail: f64, span: f64) -> (V4, f64) {
    let g = 1.1673039782614187f64; let u: [f64; 5] = std::array::from_fn(|i| (shift[i] + (j as f64 * g.powi(-(i as i32) - 1)).fract()).fract()); let a = 1.5 * span * span; let z = if u[4] < 1. - tail { (-a * (1. - u[0]).max(1e-15).ln()).sqrt() } else { (1. + END).powf(u[0]) - 1. }; let rho = (1. - tail) * 2. * z / a * (-z * z / a).exp() + if z < END { tail / ((1. + z) * (1. + END).ln()) } else { 0. };
    let (r, c) = (z.sqrt(), u[1]); let (r1, r2) = (r * c.sqrt(), r * (1. - c).sqrt()); let (f, h) = (2. * PI * u[2], 2. * PI * u[3]); ([r1 * f.cos(), r1 * f.sin(), r2 * h.cos(), r2 * h.sin()], z / (16. * PI * PI) / rho)
}
const END: f64 = 36.;
/// Signs +-1 from the index.
fn signs(j: u64) -> [f64; 11] { let mut x = j.wrapping_mul(0x9e3779b97f4a7c15) ^ 0x2545f4914f6cdd1d; for _ in 0..3 { x ^= x >> 30; x = x.wrapping_mul(0xbf58476d1ce4e5b9); x ^= x >> 27; } std::array::from_fn(|i| if x >> i & 1 == 1 { 1. } else { -1. }) }
fn mix(h: &[M4; 6], c: impl Fn(usize) -> f64) -> M4 { let mut o = [0.; 16]; for (i, h) in h.iter().enumerate() { let c = c(i); for (o, h) in o.iter_mut().zip(h) { *o += c * h; } } o }
/// One point (p, l) for external mode m: weights A at dV3 (by the list of triples) and B at dV4 (external mode, internal).
pub struct Spoke { x: Spot, a: [[[f64; 6]; 6]; 6], b: [[f64; 6]; 6], ray: Ray }
/// Contribution of the corrections to dL: [dV3, dV4][ray parts][loops, subtraction of S[L], eta_h term].
pub type Out = [[[f64; 3]; 2]; 2];
impl Set<'_> {
    pub fn spoke(&self, ln: &Links, p: f64, (r, th, w): (f64, f64, f64), m: usize) -> Spoke {
        let x = Spot::new(p, r, th); let list = triples(); let v = ln.three(self.s, &x, &list); let d = self.l.map(|l| ln.three(l.0, &x, &list)); let (k, k1, y) = (self.s.den(x.z), self.s.den(x.z1), self.pace(x.z)); let (mut a, mut b) = ([[[0.; 6]; 6]; 6], [[0.; 6]; 6]); let c = if m == 0 { 0.2 } else { 1. }; let own = |e: usize| (e == 5) as usize == m; let six = |i: usize| (i == 5) as usize;
        for (h, [e, o, i]) in list.iter().enumerate() { if own(*e) { let g = 4. * w * c / (k[six(*i)] * k1[six(*o)]); a[*e][*o][*i] = g * (2. * v[h] * y[six(*i)] / k[six(*i)] - d.as_ref().map_or(0., |d| d[h])); } } for e in 0..6 { if own(e) { for i in 0..6 { b[e][i] = -w * c * y[six(i)] / k[six(i)].powi(2); } } }
        Spoke { ray: Ray::new(p.max(r)), x, a, b }
    }
    /// Subtraction: S3 and S4 of state v with weights A and B at momenta multiplied by t.
    pub fn minus(&self, ln: &Links, v: &State, s: &Spoke, p: f64, r: f64, th: f64, t: f64) -> [f64; 2] {
        let x = Spot::new(t * p, t * r, th); let list: Vec<_> = triples().into_iter().filter(|[e, o, i]| s.a[*e][*o][*i] != 0.).collect(); let o3: f64 = ln.three(v, &x, &list).iter().zip(&list).map(|(v, [e, o, i])| v * s.a[*e][*o][*i]).sum();
        let far = plus(&x.p, &neg(&x.l)); let mut d = vec![]; diffs(&|z| v.cd(z), &[dot4(&x.p, &x.p), x.z, 0., dot4(&far, &far), x.z1], &ln.two.list, &mut d); let mut c = vec![0.; ln.two.len()]; for e in 0..6 { for i in 0..6 { if s.b[e][i] != 0. { ln.two.act(&[x.p, neg(&x.p), neg(&x.l), x.l], &[x.ext[e], x.ext[e], x.inn[i], x.inn[i]], &mut c, s.b[e][i]); } } } [o3, dn(&c, v.link(), 0., &d)]
    }
    /// dL at momentum p of external mode m from the remainders dV3, dV4 of graviton and ghost loops. g - L of the same loops with two h; at - points (r, angle, weight) over l; each - number of points q for each; eta - eta_h in the vertex dimensions. Returns the mean and independent series (their spread is the error).
    pub fn rest(&self, ln: &Links, g: &State, p: f64, m: usize, at: &[(f64, f64, f64)], each: usize, eta: f64, lots: usize, show: bool, nt: usize) -> Vec<Out> {
        let sp: Vec<Spoke> = at.iter().map(|a| self.spoke(ln, p, *a, m)).collect(); let (d3, d4) = (4. - 1.5 * eta, 4. - 2. * eta); let w: Vec<[Vec<[f64; 2]>; 2]> = sp.iter().map(|s| [s.ray.weights(d3), s.ray.weights(d4)]).collect();
        let fix = par(sp.len(), nt, |j| { let (s, (r, th, _)) = (&sp[j], at[j]); let mut o = [[[0.; 3]; 2]; 2]; for (i, t) in s.ray.ts.iter().enumerate() { let (v, k) = (self.minus(ln, g, s, p, r, th, *t), self.minus(ln, self.s, s, p, r, th, *t)); for n in 0..2 { for c in 0..2 { o[n][c][1] -= w[j][n][i][c] * v[n]; o[n][c][2] += w[j][n][i][c] * k[n] * eta * (n + 1) as f64 * 0.5; } } } o });
        let n = sp.len() * lots; let part = par(n, nt, |h| { let (j, lot) = (h % sp.len(), h / sp.len()); let s = &sp[j]; let (x, ts) = (&s.x, &s.ray.ts); let mut room = Room::new(); let shift: [f64; 5] = std::array::from_fn(|i| ((lot as f64 + 1.) * [0.7548776662, 0.5698402910, 0.4142135624, 0.7320508076, 0.2360679775][i]).fract()); let mut o = [[[0.; 3]; 2]; 2];
            for n in 0..each { let id = (j + n / 2 * sp.len()) as u64; let (q, wq) = aim(id, &shift, if self.l.is_some() { 0.5 } else { 0. }, self.s.span.max(1.)); let e = signs(id * 131 + lot as u64); let (wp, wl) = (|i: usize| if s.b[i][0] != 0. { e[i] } else { 0. }, |i: usize| if (i == 5) == (n % 2 == 0) { 2. * e[5 + i] } else { 0. }); let ext = mix(&x.ext, wp); let inn = mix(&x.inn, wl); let last = mix(&x.out, |o| (0..6).map(|a| (0..6).map(|b| wp(a) * 0.5 * wl(b) * s.a[a][o][b]).sum::<f64>()).sum()); let first = if s.b[5][0] != 0. { 5 } else { 0 }; let back = mix(&x.inn, |i| 0.5 * wl(i) * s.b[first][i]);
                for (i, t) in ts.iter().enumerate() { let on = |v: &V4, c: f64| v.map(|x| c * t * x); let (p1, l1) = (on(&x.p, 1.), on(&x.l, 1.)); let three = [(ext, p1), (inn, l1), (last, on(&x.k, -1.))]; let four = [(ext, p1), (ext, on(&x.p, -1.)), (inn, l1), (back, on(&x.l, -1.))]; for (n, legs) in [&three[..], &four[..]].into_iter().enumerate() { let v = self.all(legs, &q, &mut room) * wq / each as f64; for c in 0..2 { o[n][c][0] += w[j][n][i][c] * v; } } } } o });
        if show { let mut j = 0; while j < sp.len() { let r = at[j].0; let e = (j..sp.len()).find(|i| at[*i].0 != r).unwrap_or(sp.len()); let sum = |l: usize| (j..e).map(|j| (0..2).map(|n| part[l * sp.len() + j][n][0][0] + fix[j][n][0][1] + fix[j][n][0][2]).sum::<f64>()).sum::<f64>(); let v: Vec<f64> = (0..lots).map(sum).collect(); let a = v.iter().sum::<f64>() / lots as f64; println!("    |l| {r:.3}: {a:+.4} ± {:.4}", (v.iter().map(|x| (x - a).powi(2)).sum::<f64>() / lots as f64 / (lots as f64 - 1.).max(1.)).sqrt()); j = e; } }
        (0..lots).map(|l| { let mut o = [[[0.; 3]; 2]; 2]; for j in 0..sp.len() { for n in 0..2 { for c in 0..2 { o[n][c][0] += part[l * sp.len() + j][n][c][0]; for k in 1..3 { o[n][c][k] += fix[j][n][c][k]; } } } } o }).collect()
    }
    /// Graviton and ghost loops with the given legs per unit d^4q. S2 = kappa / 2, so L = 2 W2, while V3 and V4 are compared with W itself.
    pub fn all(&self, legs: &[(M4, V4)], q: &V4, w: &mut Room) -> f64 { self.at(legs, &self.fields(legs), q, w) }
    /// Leg field and the same field with vertices S[L]: independent of q.
    pub fn fields(&self, legs: &[(M4, V4)]) -> (Back<'_>, Option<Back<'_>>) { let b = Back::new(self.tape, self.f, legs); let c = self.l.map(|l| b.with(l.1)); (b, c) }
    pub fn at(&self, legs: &[(M4, V4)], f: &(Back, Option<Back>), q: &V4, w: &mut Room) -> f64 { self.grav(&f.0, f.1.as_ref(), q, w) + self.ghost(legs, &f.0, q) }
    /// L = 2 W2 of these loops at z = p^2: grid in |q| with boundaries at p and 2p, and in the angle.
    pub fn two(&self, z: f64, nr: usize, na: usize, top: f64) -> [f64; 2] {
        let p: V4 = [0., 0., 0., z.max(1e-10).sqrt()]; let ext = modes([0., 1.]); let mut e = vec![0., 0.35, 0.7, 1., 1.4, 2., 3.]; while e[e.len() - 1] * 1.7 < top { e.push(e[e.len() - 1] * 1.7); } e.push(top); for x in [p[3], 2. * p[3]] { if x < top { let j = e.iter().position(|e| *e > x).unwrap(); if x - e[j - 1] > 0.1 * x { e.insert(j, x); } } } let mut o = [0.; 2]; let mut w = Room::new(); let wv = WAVES.map(|(e, c)| { let legs = [(ext[e], p), (ext[e], neg(&p))]; let f = self.fields(&legs); ((e == 5) as usize, c, legs, f) });
        for s in e.windows(2) { for (r, wr) in gl(nr, s[0], s[1]) { for i in 1..=na { let a = PI * i as f64 / (na + 1) as f64; let wt = wr * 2. * r.powi(3) / (8. * PI * PI) * 2. / (na + 1) as f64 * a.sin().powi(2); let q = [0., 0., r * a.sin(), r * a.cos()]; for (i, c, legs, f) in &wv { o[*i] += wt * c * self.at(legs, f, &q, &mut w); } } } } o
    }
}
/// Grid in q, one for the whole ray: then the error depends smoothly on the leg scale, and the subtraction of the orders p^0, p^2, p^4 does not amplify it. The legs lie in the plane of axes 2 and 3, in the azimuth in the plane 0 and 1 a quarter is enough.
pub struct Net { pub pts: Vec<(V4, f64)> }
impl Net {
    /// ends - boundaries in |q|, (points per segment, fraction out of plane, angle in plane, azimuth). half - only half of the directions: for legs p, -p, l, -l the points q and -q are equal.
    pub fn new(ends: &[f64], (nr, nc, nh, nf): (usize, usize, usize, usize), half: bool) -> Net {
        let n = if half { nh / 2 } else { nh }; let mut pts = vec![]; for w in ends.windows(2) { for (r, wr) in gl(nr, w[0], w[1]) { let wr = wr * r.powi(3) / (8. * PI * PI); for (c, wc) in gl(nc, 0., 1.) { for i in 0..n { let (sh, ch) = (2. * PI * (i as f64 + 0.25) / nh as f64).sin_cos(); for j in 0..nf { let (sf, cf) = (0.5 * PI * (j as f64 + 0.5) / nf as f64).sin_cos(); let (a, b) = (r * c.sqrt(), r * (1. - c).sqrt()); pts.push(([a * cf, a * sf, b * ch, b * sh], wr * wc / (n * nf) as f64)); } } } } } Net { pts }
    }
}
impl Set<'_> {
    /// Spoke with one external mode e and one internal i.
    pub fn only(&self, ln: &Links, p: f64, at: (f64, f64, f64), e: usize, i: usize) -> Spoke { let mut s = self.spoke(ln, p, at, (e == 5) as usize); for a in 0..6 { for o in 0..6 { for b in 0..6 { if a != e || b != i { s.a[a][o][b] = 0.; } } } for b in 0..6 { if a != e || b != i { s.b[a][b] = 0.; } } } s }
}
/// Memory of one chain.
pub struct Room { work: Work, out: Vec<[M4; 6]>, more: Vec<[M4; 6]> }
impl Room { pub fn new() -> Room { Room { work: Work::new(), out: vec![], more: vec![] } } }
#[cfg(test)]
mod tests {
    use super::*;
    use fluct::{geom::Parts, hh};
    fn funcs(s: &State) -> Funcs { let (f, bad) = Funcs::new(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60.); assert!(bad < 1e-5); f }
    /// At each point q the loop with two legs is the same as in fluct::hh: terms with the rate on line q, for both signs of p.
    #[test]
    fn two_legs() {
        let s = State::read(&crate::state::plain()); let f = funcs(&s); let t = Tape::new(4); let set = Set { tape: &t, f: &f, s: &s, l: None }; let mut w = Room::new(); let ext = modes([0., 1.]); let p: V4 = [0., 0., 0., 0.7]; let mut o = [[0.; 2]; 2];
        for (r0, r1) in [(0., 0.7), (0.7, 1.3), (1.3, 2.)] { for (r, wr) in gl(8, r0, r1) { for i in 1..=12 { let a = PI * i as f64 / 13.; let q = [0., 0., r * a.sin(), r * a.cos()]; let wt = wr * 2. * r.powi(3) / (8. * PI * PI) * 2. / 13. * a.sin().powi(2);
            for (e, c) in [(0, 0.4), (1, 0.4), (4, 0.2), (5, 1.)] { let legs = [(ext[e], p), (ext[e], p.map(|x| -x))]; let b = Back::new(&t, &f, &legs); let m = (e == 5) as usize; o[0][m] += wt * c * set.grav(&b, None, &q, &mut w); o[1][m] += wt * c * set.ghost(&legs, &b, &q); } } } }
        // the same integral over the fluct points
        let (one, two) = (Parts::one(0.), Parts::two(0.)); let cd = |z: f64| s.cd(z); let mut need = [[0.; 2]; 2]; let (mut d1, mut d2) = (vec![], vec![]);
        for (r0, r1) in [(0., 0.7), (0.7, 1.3), (1.3, 2.)] { for (r, wr) in gl(8, r0, r1) { for i in 1..=12 { let a = PI * i as f64 / 13.; let wt = wr * 2. * r.powi(3) / (8. * PI * PI) * 2. / 13. * a.sin().powi(2); let n = fluct::geom::node(0.7, r, a, wt, &one, &two); hh::diffs(&cd, &[0.49, n.z, n.z1], &one.list, &mut d1); hh::diffs(&cd, &[0.49, n.z, 0., n.zs, n.z1], &two.list, &mut d2); let (k, y, k1) = (s.den(n.z), s.pace(n.z), s.den(n.z1)); let g = [0, 1].map(|i| y[i] / (k[i] * k[i])); let n2 = two.len();
            for e in 0..2 { for m in 0..2 { let j = 2 * e + m; need[0][e] -= wt * g[m] * hh::dn(&n.b[j * n2..(j + 1) * n2], s.link(), 0., &d2); } let r = hh::reg(s.a, n.z); need[1][e] += wt * r[2] / (r[0] * r[0]) * (n.g[e][1] - 2. * n.g[e][0] / hh::reg(s.a, n.z1)[0]); }
            for ((wv, jo, ji), a) in fluct::geom::pairs().iter().zip(n.a.chunks(one.len())) { let v = hh::dn(a, s.link(), 0., &d1); need[0][(*wv == 3) as usize] += wt * fluct::geom::WAVES[*wv].1 * 4. * g[(*ji == 5) as usize] / k1[(*jo == 5) as usize] * v * v; } } } }
        println!("{o:?}\n{need:?}"); for i in 0..2 { for m in 0..2 { assert!((o[i][m] - need[i][m]).abs() < 1e-5 * need[i][m].abs().max(1e-3), "{i} {m}"); } }
    }
    /// One leg is constant: the rate of three h (together with ghosts) is the same as in fluct::tri, where h0 is introduced by a change of coordinates and not by a vertex.
    #[test]
    fn soft_leg() {
        let s = State::read(&crate::state::plain()); let f = funcs(&s); let t = Tape::new(5); let set = Set { tape: &t, f: &f, s: &s, l: None }; let ext = modes([0., 1.]); let z = 0.1f64; let p: V4 = [0., 0., 0., z.sqrt()];
        let c = std::time::Instant::now(); let run = fluct::tri::Run::new((6, 16), &fluct::tri::TOP, 1, 2. * z, 4); let cd = |z: f64| s.cd(z); let kin = |z: f64| { let (k, r) = (s.den(z), (-z * z).exp()); [0, 1].map(|i| [k[i] - s.cut[i] * r, 0.]) };
        let need = run.raw(s.link(), &cd, &kin, s.a.with(s.cut), s.eta)[0][1]; println!("fluct {:.1} s", c.elapsed().as_secs_f64()); let mut pts = vec![]; for w in [0., 0.16, p[3], 2. * p[3], 1., 1.5, 2.1].windows(2) { for (r, wr) in gl(6, w[0], w[1]) { for i in 1..=12 { let a = PI * i as f64 / 13.; pts.push(([0., 0., r * a.sin(), r * a.cos()], wr * 2. * r.powi(3) / (8. * PI * PI) * 2. / 13. * a.sin().powi(2))); } } }
        let v = gamma2::kernel::par(pts.len(), 4, |i| { let (q, wt) = pts[i]; let mut w = Room::new(); [(4, 0.2), (1, 0.4), (3, 0.4)].map(|(e, c)| { let legs = [(ext[5], [0.; 4]), (ext[e], p), (ext[e], p.map(|x| -x))]; let b = Back::new(&t, &f, &legs); [wt * c * set.grav(&b, None, &q, &mut w), wt * c * set.ghost(&legs, &b, &q)] }) }); let o = v.iter().flatten().fold([0.; 2], |o, v| [o[0] + v[0], o[1] + v[1]]); println!("total {:.1} s", c.elapsed().as_secs_f64()); println!("gravitons {:+.6}, ghosts {:+.6}, sum {:+.6}; fluct {need:+.6}", o[0], o[1], o[0] + o[1]); assert!((o[0] + o[1] - need).abs() < 1e-4 * need.abs());
    }
    /// Ray weights: for V = c0 + c1 t^2 + c3 t^6 + c4 t^8 the rate W' = (a - d/dln t) V gives V(1) back; order t^4 - in the second part.
    #[test]
    fn rays() { for big in [0.3, 2., 12.] { let r = Ray::new(big); let a = 4.3; let w = r.weights(a); let c = [0.3, -0.2 / big, 0.1, 0.02 / big.powi(6), -0.01 / big.powi(8)]; let v = |t: f64, i: usize| c[i] * t.powi(2 * i as i32); let f = |t: f64, l: &[usize]| l.iter().map(|i| (a - 2. * *i as f64) * v(t, *i)).sum::<f64>(); let sum = |l: &[usize], k: usize| r.ts.iter().zip(&w).map(|(t, w)| w[k] * f(*t, l)).sum::<f64>(); let need = c[0] + c[1] + c[3] + c[4]; let bad = [sum(&[0, 1, 3, 4], 0) - need, sum(&[2], 1) - c[2], sum(&[0, 1, 3, 4], 1), sum(&[2], 0)]; println!("ray {big}: {bad:?}"); let size = c.iter().fold(1f64, |a, c| a.max(c.abs())); assert!(bad.iter().all(|x| x.abs() < 5e-6 * size), "of {size}"); } }
    /// Rate of the ghost kinetic term on solutions: zero for the longitudinal one (volume condition), 0.05-0.1 of itself for the transverse one at the full line rate; zero does not check the multipliers, test constant checks them.
    #[test]
    fn ghosts() {
        let text = std::fs::read_to_string("data/own72.txt").unwrap(); let ball = crate::loops::Ball::new([6, 8, 6]); for (pick, e) in [(4, [0.1, -0.11, -0.004])] { let s = State::read(text.lines().nth(pick).unwrap()); let lm = crate::ratio::of_matter(&s, &ball, [true; 3], &e, 4); let f = funcs(&State::read(&crate::state::plain())); let t = Tape::new(2); for whole in [false, true] { let set = Set { tape: &t, f: &f, s: &s, l: whole.then_some((&lm, &f)) };
            println!("solution {pick}, matter in line {whole}: {}", [0.05, 0.1, 0.3, 0.6, 1., 2.].map(|p| { let v = set.veil(p, 6, 16, 8.); assert!(v[1].abs() < 1e-9 && v[0] < 0. && (!whole || v[0] > -0.11), "{v:?}"); if p == 1. { let u = set.veil(p, 9, 28, 12.); assert!((u[0] - v[0]).abs() < 2e-4); } format!("p {p}: {:+.4}", v[0]) }).join("; ")); } }
    }
    fn mm(a: &M4, b: &M4) -> M4 { std::array::from_fn(|i| (0..4).map(|m| a[i / 4 * 4 + m] * b[4 * m + i % 4]).sum()) }
    fn axpy(o: &mut M4, x: &M4, c: f64) { for i in 0..16 { o[i] += c * x[i]; } }
    fn mv(a: &M4, v: &V4) -> V4 { std::array::from_fn(|i| (0..4).map(|j| a[4 * i + j] * v[j]).sum()) }
    fn expm(h: &M4, f: f64) -> M4 { let mut o = ID; let mut t = ID; for k in 1..25 { t = mm(&t, h).map(|x| x * f / k as f64); axpy(&mut o, &t, 1.); } o }
    /// J^-1 dexp_h(Q) J^-1, J = e^{h/2}.
    fn lin1(h: &M4, q: &M4) -> M4 { let mut o = [0.; 16]; for (s, w) in gl(8, -0.5, 0.5) { axpy(&mut o, &mm(&mm(&expm(h, s), q), &expm(h, -s)), w); } o }
    fn ev(f: &Fit, m: &[f64], z: f64) -> f64 { f.end + f.r.iter().zip(m).map(|(r, m)| r / (z + m)).sum::<f64>() }
    /// Second derivative of the action (without m) on a flat background: from kappa_T = w z + D z^2, kappa_S = -w z / 2 - 3 C z^2 / 2.
    fn s2(f: &Funcs, k: &V4, a: &M4, b: &M4) -> f64 { let z = dot4(k, k); if z < 1e-24 { return 0.; } let d = ev(&f.tensor, &f.m, z); let c = ev(&f.scalar, &f.m, z) - d / 6.; let (u, v) = (mv(a, k), mv(b, k)); let (x, y) = (dot4(&u, k) / z, dot4(&v, k) / z); let s = 4. / 3. * x * y; let t = dot(a, b) - 2. * dot4(&u, &v) / z + x * y - x * y / 3.; 0.5 * ((f.w * z + d * z * z) * t - (0.5 * f.w * z + 1.5 * c * z * z) * s) }
    fn inv<const N: usize>(m: &[[f64; N]; N]) -> [[f64; N]; N] { let mut a = *m; let mut o = [[0.; N]; N]; for i in 0..N { o[i][i] = 1.; } for c in 0..N { let p = (c..N).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs())).unwrap(); a.swap(c, p); o.swap(c, p); let d = a[c][c]; for j in 0..N { a[c][j] /= d; o[c][j] /= d; } for i in 0..N { if i != c { let f = a[i][c]; for j in 0..N { a[i][j] -= f * a[c][j]; o[i][j] -= f * o[c][j]; } } } } o }
    /// Rate of the graviton and ghost loop at constant h, exact in h: [gravitons, ghosts].
    fn exact(s: &State, f: &Funcs, l: Option<(&State, &Funcs)>, h: &M4, q: &V4) -> [f64; 2] {
        let z = dot4(q, q); let (k, y) = (s.den(z), s.pace(z)); let m = waves(q); let qt = mv(&expm(h, -0.5), q); let m1 = m.map(|m| lin1(h, &m)); let six = |i: usize| (i == 5) as usize;
        let form = |f: &Funcs, d: [f64; 2]| -> [[f64; 6]; 6] { std::array::from_fn(|i| std::array::from_fn(|j| s2(f, &qt, &m1[i], &m1[j]) - s2(f, q, &m[i], &m[j]) + if i == j { 0.5 * d[six(i)] } else { 0. })) };
        let g = inv(&form(f, k)); let mut o = (0..6).map(|i| 0.25 * y[six(i)] * g[i][i]).sum::<f64>(); if let Some((l, fl)) = l { let d = form(fl, l.bare(z)); for i in 0..6 { for j in 0..6 { o += 0.5 * d[i][j] * g[j][i]; } } }
        let [p0, _, rd] = fluct::hh::reg(s.a, z); let gg = expm(h, 1.); let ji = expm(h, -0.5); let mut t = [[0.; 4]; 4];
        for c in 0..4 { let e: V4 = std::array::from_fn(|i| (i == c) as usize as f64); let v = mv(&gg, &e); let y: M4 = std::array::from_fn(|i| q[i / 4] * v[i % 4] + q[i % 4] * v[i / 4]); let y = mm(&mm(&ji, &y), &ji); let mut x = y; for _ in 0..12 { let r = lin1(h, &x); for i in 0..16 { x[i] += y[i] - r[i]; } } let r = fix(&x, q); for i in 0..4 { t[i][c] = r[i] + if i == c { p0 - z } else { 0. }; } }
        let g = inv(&t); [o, -rd * (0..4).map(|i| g[i][i]).sum::<f64>()]
    }
    /// Mixed derivative with respect to all legs: differences with step e and extrapolation in e^2, e^4.
    fn mixed(h: &[M4], e: f64, f: &dyn Fn(&M4) -> [f64; 2]) -> [f64; 2] { let at = |e: f64| { let n = h.len(); let mut o = [0.; 2]; for s in 0..1usize << n { let mut x = [0.; 16]; let mut c = 1.; for i in 0..n { let g = if s >> i & 1 == 1 { -1. } else { 1. }; c *= g / (2. * e); axpy(&mut x, &h[i], g * e); } let v = f(&x); for k in 0..2 { o[k] += c * v[k]; } } o }; let (a, b, c) = (at(e), at(e * 2f64.sqrt()), at(2. * e)); std::array::from_fn(|k| { let (u, v) = (2. * a[k] - b[k], 2. * b[k] - c[k]); (4. * u - v) / 3. }) }
    fn rnd(u: &mut u64) -> f64 { *u ^= *u << 13; *u ^= *u >> 7; *u ^= *u << 17; (*u % 2000001) as f64 / 1e6 - 1. }
    fn flat(u: &mut u64) -> M4 { let mut h = [0.; 16]; for i in 0..4 { for j in 0..=i { let v = rnd(u); h[4 * i + j] = v; h[4 * j + i] = v; } } let t = (h[0] + h[5] + h[10] + h[15]) / 4.; for i in 0..4 { h[5 * i] -= t; } let n = dot(&h, &h).sqrt(); h.map(|x| x / n) }
    /// Constant legs, from one to four: loops against the exact function of h, with vertices S[L] and without them.
    #[test]
    fn constant() {
        let text = std::fs::read_to_string("data/own72.txt").unwrap(); let row = |i: usize| State::read(text.lines().nth(i).unwrap()); let fit = |s: &State| Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60., 6, 0.123, 2.81).0; let (s, l) = (row(4), row(7)); let (f, fl) = (fit(&s), fit(&l)); let t = Tape::new(6); let mut w = Room::new(); let mut u = 88172645463325252u64;
        for whole in [false, true] { let set = Set { tape: &t, f: &f, s: &s, l: whole.then_some((&l, &fl)) }; for n in 1..=4 { for _ in 0..3 { let hs: Vec<M4> = (0..n).map(|_| flat(&mut u)).collect(); let q: V4 = std::array::from_fn(|_| 0.7 * rnd(&mut u)); let legs: Vec<(M4, V4)> = hs.iter().map(|h| (*h, [0.; 4])).collect();
            let b = set.fields(&legs); let a = [set.grav(&b.0, b.1.as_ref(), &q, &mut w), set.ghost(&legs, &b.0, &q)]; let x = mixed(&hs, 0.01, &|h: &M4| exact(&s, &f, set.l, h, &q)); for k in 0..2 { println!("matter {whole}, {n} legs, {}: {:+.8e} {:+.8e}", ["gravitons", "ghosts"][k], a[k], x[k]); let size = if k == 0 { 1e-3 } else { 1e-5 }; assert!((a[k] - x[k]).abs() < 2e-4 * x[k].abs().max(size), "{n} {k}: {} {}", a[k], x[k]); } } } }
    }
    /// Weights A and B return L itself (½ A S3 + B S4), points aim - integrals of e^{-q^4}.
    #[test]
    fn weights() {
        let s = State::read(&crate::state::plain()); let t = Tape::new(4); let f = funcs(&s); let set = Set { tape: &t, f: &f, s: &s, l: None }; let ln = Links::new(); let p = 0.5; let (ext, mut w) = (modes([0., 1.]), Room::new()); let (mut o, mut need) = ([0.; 2], [0.; 2]); let wv = WAVES.map(|(e, c)| { let legs = [(ext[e], [0., 0., 0., p]), (ext[e], [0., 0., 0., -p])]; ((e == 5) as usize, c, set.fields(&legs)) });
        for (r, wr) in [0., 0.5, 1., 1.5, 2.2].windows(2).flat_map(|w| gl(5, w[0], w[1])) { for i in 1..=14 { let th = PI * i as f64 / 15.; let wt = wr * 2. * r.powi(3) / (8. * PI * PI) * 2. / 15. * th.sin().powi(2); for m in 0..2 { let k = set.spoke(&ln, p, (r, th, wt), m); let v = set.minus(&ln, &s, &k, p, r, th, 1.); o[m] += 0.5 * v[0] + v[1]; } let q = [0., 0., r * th.sin(), r * th.cos()]; for (m, c, b) in &wv { need[*m] += wt * c * set.grav(&b.0, None, &q, &mut w); } } } println!("from weights {o:+.6?}, loop {need:+.6?}"); for m in 0..2 { assert!((o[m] - need[m]).abs() < 2e-3 * need[m].abs().max(1e-3)); }
        for tail in [0., 0.5] { let n = 100000u64; let (mut a, mut b) = (0., [0.; 4]); for j in 0..n { let (q, w) = aim(j, &[0.1, 0.2, 0.3, 0.4, 0.5], tail, 1.); let z = dot4(&q, &q); let g = w * (-z * z).exp() / n as f64; a += g; for i in 0..4 { b[i] += g * q[i] * q[i]; } } assert!((a * 32. * PI * PI - 1.).abs() < 5e-4, "{a}"); for b in b { assert!((b * 256. * PI * PI / PI.sqrt() - 1.).abs() < 1e-3, "{b}"); } }
    }
    #[test]
    #[ignore = "5 minutes: prints the dV4 shift table; run after edits of the loops, the ray or the solutions"]
    fn strength() {
        let text = std::fs::read_to_string("data/own72.txt").unwrap(); let s0 = State::read(text.lines().nth(4).unwrap()); let fit = |s: &State, dw: f64| Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0] + dw / (3. * (1. + z)), c[1][0]] }, 60., 6, 0.123, 2.81).0; let f = fit(&s0, 0.); let t = Tape::new(6); let ln = Links::new(); let clock = std::time::Instant::now(); let lm = crate::ratio::of_matter(&s0, &crate::loops::Ball::new([6, 8, 6]), [true; 3], &[0.1, -0.11, -0.004], 4); let l = fit(&lm, lm.w[1] - lm.w[0]);
        let states: Vec<State> = [1., 2., 4., 8.].iter().map(|b| { let mut s = State::read(text.lines().nth(4).unwrap()); s.cut[1] *= b; s }).collect(); let shell: Vec<(f64, f64, usize)> = vec![(0., 0.6, 2), (0.6, 0.9, 3), (0.9, 1.15, 6), (1.15, 1.5, 6), (1.5, 2.2, 2)]; let more = [(2.2, 3.5, 3), (3.5, 6., 3)];
        let cases: Vec<(usize, bool, usize, usize, (usize, usize))> = vec![(0, false, 1, 5, (3, 12)), (0, false, 1, 5, (4, 16)), (1, false, 1, 5, (3, 12)), (2, false, 1, 5, (3, 12)), (3, false, 1, 5, (3, 12)), (0, true, 1, 5, (3, 12)), (0, true, 5, 5, (3, 12)), (0, true, 1, 0, (3, 12)), (2, true, 1, 5, (3, 12))]; let x = Spot::new(0.5, 1., 1.1);
        let mut jobs = vec![]; for (c, k) in cases.iter().enumerate() { for (a, b, n) in shell.iter().chain(if k.1 { &more[..] } else { &[] }) { for j in 0..*n { jobs.push((c, gl(*n, *a, *b)[j])); } } } let ray = Ray::new(1.); let r0 = gl(1, 0., 1.)[0].0;
        let v = par(jobs.len(), 4, |j| { let (c, (r, wr)) = jobs[j]; let (b, whole, e, i, (nc, nh)) = cases[c]; let s = &states[b]; let set = Set { tape: &t, f: &f, s, l: whole.then_some((&lm, &l)) }; let net = Net::new(&[0., 1.], (1, nc, nh, 2), true); let c0 = 0.125; let mut w = Room::new(); ray.ts.iter().map(|t| { let on = |v: &V4, c: f64| v.map(|x| c * t * x); let legs = [(x.ext[e], on(&x.p, 1.)), (x.ext[e], on(&x.p, -1.)), (x.inn[i], on(&x.l, 1.)), (x.inn[i], on(&x.l, -1.))]; let f = set.fields(&legs); net.pts.iter().map(|(q, k)| k / c0 * wr * r.powi(3) * set.at(&legs, &f, &q.map(|x| x * r / r0), &mut w)).sum::<f64>() }).collect::<Vec<f64>>() });
        let ws = ray.weights(4. - 2. * s0.eta); for (c, (b, whole, e, i, net)) in cases.iter().enumerate() { let w: Vec<f64> = (0..ray.ts.len()).map(|n| jobs.iter().zip(&v).filter(|x| x.0.0 == c).map(|x| x.1[n]).sum()).collect(); let o = [0, 1].map(|k| w.iter().zip(&ws).map(|(w, a)| w * a[k]).sum::<f64>()); let less = { let set = Set { tape: &t, f: &f, s: &states[*b], l: whole.then_some((&lm, &l)) }; let g = crate::ratio::of(&s0, "loops", &|z| set.two(z, 4, 12, if *whole { 6. } else { 2.2 }), 4); let mut k = set.only(&ln, 0.5, (1., 1.1, 1.), *e, *i); for a in 0..6 { for j in 0..6 { k.b[a][j] = (a == *e && j == *i) as usize as f64; } } ray.ts.iter().zip(&ws).map(|(n, w)| { let (v, s) = (set.minus(&ln, &g, &k, 0.5, 1., 1.1, *n)[1], set.minus(&ln, &s0, &k, 0.5, 1., 1.1, *n)[1]); (s0.eta * s - v) * (w[0] + w[1]) }).sum::<f64>() }; let unit = |a: usize, j: usize| a == *e && j == *i; let mut k = Set { tape: &t, f: &f, s: &states[*b], l: None }.only(&ln, 0.5, (1., 1.1, 1.), *e, *i); for a in 0..6 { for j in 0..6 { k.b[a][j] = if unit(a, j) { 1. } else { 0. }; } } let sk = Set { tape: &t, f: &f, s: &states[*b], l: None }.minus(&ln, &s0, &k, 0.5, 1., 1.1, 1.)[1];
            println!("c_S x{}, matter {whole}, pair {e}{i}, angles {net:?}: |K_S| from {:.3}; S4 {sk:+.4}, dV4 {:+.3}: loops {:+.3} + {:+.3} (p^4), -S[L] and eta {less:+.3}; W along the ray {:+.4?}", [1, 2, 4, 8][*b], (0..300).map(|i| states[*b].den(i as f64 * 0.01)[1].abs()).fold(9., f64::min), o[0] + o[1] + less, o[0], o[1], w); } println!("t {:.3?}; {:.0} s", ray.ts, clock.elapsed().as_secs_f64());
    }
    #[test]
    #[ignore = "10 s, print only: of which modes and momenta L is composed"]
    fn share() {
        let text = std::fs::read_to_string("data/own72.txt").unwrap(); let s = State::read(text.lines().nth(4).unwrap()); let ball = crate::loops::Ball::new([6, 8, 6]); let lm = crate::ratio::of_matter(&s, &ball, [true; 3], &[0.1, -0.11, -0.004], 4); let fit = |s: &State| Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60., 6, 0.123, 2.81).0; let (f, l) = (fit(&s), fit(&lm)); let t = Tape::new(4); let ln = Links::new();
        for whole in [false, true] { let set = Set { tape: &t, f: &f, s: &s, l: whole.then_some((&lm, &l)) }; for p in [0.2, 0.5, 1.] { for m in 0..2 { let ends = [0., 0.35, 0.7, 1., 1.4, 2., 3., 4.5, 6.]; let mut by = vec![[0.; 4]; ends.len() - 1];
            for (k, e) in ends.windows(2).enumerate() { for (r, wr) in gl(5, e[0], e[1]) { for i in 1..=14 { let th = PI * i as f64 / 15.; let wt = wr * 2. * r.powi(3) / (8. * PI * PI) * 2. / 15. * th.sin().powi(2); let sp = set.spoke(&ln, p, (r, th, wt), m); for (c, scalar) in [false, true].into_iter().enumerate() { let mut q = Spoke { x: Spot::new(p, r, th), a: sp.a, b: sp.b, ray: Ray::new(1.) }; for e in 0..6 { for o in 0..6 { for i in 0..6 { if (i == 5) != scalar { q.a[e][o][i] = 0.; } } } for i in 0..6 { if (i == 5) != scalar { q.b[e][i] = 0.; } } } let v = set.minus(&ln, &s, &q, p, r, th, 1.); by[k][c] += 0.5 * v[0]; by[k][2 + c] += v[1]; } } } }
            let sum: [f64; 4] = std::array::from_fn(|c| by.iter().map(|b| b[c]).sum()); println!("matter {whole} p {p} {}: h^3 [spin 2, scalar on line] {:+.4} {:+.4}; h^4 {:+.4} {:+.4}; total {:+.4}", ["spin 2", "scalar"][m], sum[0], sum[1], sum[2], sum[3], sum.iter().sum::<f64>()); println!("   in |l| up to {:?}: h^3 {:+.4?}, h^4 {:+.4?}", &ends[1..], by.iter().map(|b| b[0] + b[1]).collect::<Vec<_>>(), by.iter().map(|b| b[2] + b[3]).collect::<Vec<_>>()); } } }
    }
    /// W3 and W4 against S3 and S4, prints a table. With the matter rate and without it, c_S larger by factors of 2 and 4.
    #[test]
    #[ignore = "more than a minute; run after edits of tower.rs and rest.rs: cargo test --release -- rest::tests::gap --ignored --nocapture"]
    fn gap() {
        let text = std::fs::read_to_string("data/own72.txt").unwrap(); let mut s = State::read(text.lines().nth(4).unwrap()); let ball = crate::loops::Ball::new([6, 8, 6]); let lm = crate::ratio::of_matter(&s, &ball, [true; 3], &[0.1, -0.11, -0.004], 4); let fit = |s: &State| Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60., 6, 0.123, 2.81).0; let (f, l) = (fit(&s), fit(&lm)); let tape = Tape::new(6); let c0 = s.cut[1];
        for (by, whole) in [(1., false), (1., true), (2., false), (4., false)] { s.cut[1] = c0 * by; println!("c_S x{by}, matter in lines {whole}: smallest |K_S| {:.4}", (0..300).map(|i| s.den(i as f64 * 0.01)[1].abs()).fold(1e9, f64::min)); let set = Set { tape: &tape, f: &f, s: &s, l: if whole { Some((&lm, &l)) } else { None } };
            let (p, r) = (0.5, 1.); let x = Spot::new(p, r, 1.1); for (name, e, i, n) in [("spin 2, scalar", 1, 5, 3), ("spin 2, spin 2", 1, 0, 4), ("spin 2, scalar", 1, 5, 4), ("scalar, scalar", 5, 5, 4)] { let e_i = (e, i); let legs = if n == 3 { vec![(x.ext[e], x.p), (x.inn[i], x.l), (x.out[e], neg(&x.k))] } else { vec![(x.ext[e], x.p), (x.ext[e], neg(&x.p)), (x.inn[i], x.l), (x.inn[i], neg(&x.l))] };
                let b = Back::new(&tape, &f, &legs[1..]); let tree = dot(&b.slope((1 << (n - 1)) - 1), &legs[0].0); let rs: Vec<(f64, f64)> = (if whole { vec![0., 0.6, 0.9, 1.15, 1.6, 2.5, 5.] } else { vec![0., 0.6, 0.9, 1.15, 1.6, 2.1] }).windows(2).flat_map(|w| gl(3, w[0], w[1])).collect(); let (lots, m) = (4, 25); let fields = set.fields(&legs); let v = par(rs.len() * lots, 4, |j| { let (r, wr) = rs[j % rs.len()]; let lot = j / rs.len(); let mut w = Room::new(); (0..m).map(|i| { let (q, _) = aim(i + 977 * j as u64, &[0.3, 0.1 + 0.25 * lot as f64, 0.7, 0.2, 0.9], 0., 1.); let c = r / dot4(&q, &q).sqrt(); set.at(&legs, &fields, &q.map(|x| c * x), &mut w) * wr * r.powi(3) / (8. * PI * PI) / m as f64 }).sum::<f64>() }); let a: Vec<f64> = v.chunks(rs.len()).map(|v| v.iter().sum()).collect(); let y = a.iter().sum::<f64>() / lots as f64; let e = (a.iter().map(|x| (x - y).powi(2)).sum::<f64>() / 12.).sqrt(); println!("  {n} legs, {name}: S {tree:+.4}  W {y:+.4} ± {e:.4}"); if n == 4 && e_i == (1, 0) { assert!(y > 2. * tree && e < 0.2 * y, "{name}"); } } }
    }
    /// Time per point q by number of legs: cargo test --release -- rest::tests::speed --ignored --nocapture
    #[test]
    #[ignore = "timing, checks nothing; run when speeding up tower.rs"]
    fn speed() {
        let text = std::fs::read_to_string("data/own72.txt").unwrap(); let row = |i: usize| State::read(text.lines().nth(i).unwrap()); let fit = |s: &State| Funcs::of(s.link(), &|z| { let c = s.cd(z); [c[0][0], c[1][0]] }, 60., 6, 0.123, 2.81).0; let (s, l) = (row(4), row(7)); let (f, fl) = (fit(&s), fit(&l)); let t = Tape::new(6); let x = Spot::new(0.5, 1., 1.1); let q = [0.3, -0.4, 0.5, 0.6]; let all = vec![(x.ext[1], x.p), (x.ext[1], neg(&x.p)), (x.inn[0], x.l), (x.inn[0], neg(&x.l))]; let mut w = Room::new();
        let time = |f: &mut dyn FnMut()| (0..12).map(|_| { let c = std::time::Instant::now(); let mut n = 0; while c.elapsed().as_secs_f64() < 0.03 { f(); n += 1; } c.elapsed().as_secs_f64() * 1e6 / n as f64 }).fold(f64::MAX, f64::min);
        for n in 2..=4 { let legs = &all[..n]; for whole in [false, true] { let set = Set { tape: &t, f: &f, s: &s, l: whole.then_some((&l, &fl)) }; let b = set.fields(legs); println!("{n} legs, matter {whole}: leg field {:.0}, gravitons {:.0}, ghosts {:.1} us", time(&mut || { std::hint::black_box(set.fields(legs)); }), time(&mut || { std::hint::black_box(set.grav(&b.0, b.1.as_ref(), &q, &mut w)); }), time(&mut || { std::hint::black_box(set.ghost(legs, &b.0, &q)); })); } }
    }
}
