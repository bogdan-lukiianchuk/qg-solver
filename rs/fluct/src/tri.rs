//! Vertex "h0 - h - h" at a constant traceless h0: metric exp(h0 + h), regulators from the flat background, p - spin 2 momentum, order p^2.
//! At exp(h0 + h) from w R only w (p^2 - p h0 p) tr hh remains, so the condition "the vertex does not run" is on the coefficient of (p h0 p) tr hh:
//! (2 - eta) w = A, (2 - 3 eta / 2) w = B, that is, eta_h = 2 (A - B) / w. The second structure, p^2 tr(h0 h h), is absent in the action; E is its rate.
use crate::{fun::Pair, geom::*, hh::{den, diffs, dn, leg, reg, Kin, Reg as Cut}};
use gamma2::{geo::{mm, M4, ID}, kernel::par, num::gl};
use std::f64::consts::PI;
type V4 = [f64; 4];
fn dot(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
fn on(m: &M4, v: &V4) -> V4 { std::array::from_fn(|i| (0..4).map(|j| m[4 * i + j] * v[j]).sum()) }
fn lin(a: f64, x: &M4, b: f64, y: &M4) -> M4 { std::array::from_fn(|i| a * x[i] + b * y[i]) }
fn anti(a: &M4, b: &M4) -> M4 { lin(1., &mm(a, b), 1., &mm(b, a)) }
/// Derivatives of exp(-s (e h0 + h)) in h of order 0, 1, 2 to first order in e.
struct Ex { o: M4, a: M4, b: M4, ab: M4 }
fn ex(s: f64, e: f64, h0: &M4, a: &M4, b: &M4) -> Ex { let one = |a: &M4| lin(-s, a, 0.5 * s * s * e, &anti(h0, a)); let ab = anti(a, b); let six = lin(1., &anti(h0, &ab), 1., &lin(1., &mm(&mm(a, h0), b), 1., &mm(&mm(b, h0), a))); Ex { o: lin(1., &ID, -s * e, h0), a: one(a), b: one(b), ab: lin(0.5 * s * s, &ab, -s * s * s * e / 6., &six) } }
fn inv(m: &M4) -> M4 { let mut a = *m; let mut o = ID; for i in 0..4 { let d = 1. / a[5 * i]; for j in 0..4 { a[4 * i + j] *= d; o[4 * i + j] *= d; } for k in 0..4 { if k != i { let f = a[4 * k + i]; for j in 0..4 { a[4 * k + j] -= f * a[4 * i + j]; o[4 * k + j] -= f * o[4 * i + j]; } } } } o }
/// (q X p) Y - (Y p) (X q): F F / 4 with two inverse metrics, second derivative in A(q), A(p).
fn form(x: &M4, y: &M4, q: &V4, p: &V4) -> M4 { let c = dot(q, &on(x, p)); let (u, v) = (on(y, p), on(x, q)); std::array::from_fn(|i| c * y[i] - u[i / 4] * v[i % 4]) }
/// Field regulator at z: added term to the kinetic term and its rate (for Weyl - the factors at q).
pub type Reg<'a> = &'a (dyn Fn(f64) -> [f64; 2] + Sync);
/// Rate of the second derivative of the action in a and b (one field): f = 0 - scalar, 1 - Weyl, 2 - vector.
fn flow(f: usize, e: f64, h0: &M4, a: &M4, b: &M4, q: &V4, p: &V4, r: Reg) -> f64 {
    let ([rq, dq], [rp, _]) = (r(dot(q, q)), r(dot(p, p)));
    match f {
        0 => { let x = ex(1., e, h0, a, b); let (g, g1) = (1. / (dot(q, &on(&x.o, q)) + rq), 1. / (dot(p, &on(&x.o, p)) + rp)); dq * g * g * (dot(q, &on(&x.a, p)) * dot(p, &on(&x.b, q)) * g1 - 0.5 * dot(q, &on(&x.ab, q))) }
        1 => { let x = ex(0.5, e, h0, a, b); let leg = |v: &V4, r: f64| -> V4 { let u = on(&x.o, v); std::array::from_fn(|i| u[i] + r * v[i]) }; let (u, g) = (leg(q, rq), leg(p, rp)); let (uu, gg) = (dot(&u, &u), dot(&g, &g)); let us = dq * dot(&u, q); let w: V4 = std::array::from_fn(|i| (2. * us * u[i] - uu * dq * q[i]) / (uu * uu)); let k: V4 = std::array::from_fn(|i| 0.5 * (q[i] + p[i])); let (v, t) = (on(&x.a, &k), on(&x.b, &k));
            // Weyl: -Tr ln K on two components
            2. * dot(&w, &on(&x.ab, q)) - 4. * (dot(&w, &v) * dot(&g, &t) - dot(&w, &g) * dot(&v, &t) + dot(&w, &t) * dot(&g, &v)) / gg }
        _ => { let x = ex(1., e, h0, a, b); let kin = |v: &V4, r: f64| { let k = form(&x.o, &x.o, v, v); inv(&std::array::from_fn(|i| k[i] + v[i / 4] * v[i % 4] + if i % 5 == 0 { r } else { 0. })) }; let (g, g1) = (kin(q, rq), kin(p, rp)); let two = |y: &M4, q: &V4, p: &V4| lin(1., &form(y, &x.o, q, p), 1., &form(&x.o, y, q, p)); let w = mm(&g, &g); let v2 = lin(1., &two(&x.ab, q, q), 1., &lin(1., &form(&x.a, &x.b, q, q), 1., &form(&x.b, &x.a, q, q)));
            let tr = |a: &M4, b: &M4| -> f64 { (0..16).map(|i| a[i] * b[4 * (i % 4) + i / 4]).sum() }; dq * (tr(&mm(&w, &two(&x.a, q, p)), &mm(&g1, &two(&x.b, p, q))) - 0.5 * tr(&w, &v2)) }
    }
}
/// Rates at z = p^2: [tr hh without h0, p h0 p tr hh / p^2 (with an admixture of order p^0), tr(h0 h h)]; ext - direction of p along axis 3.
fn point(f: usize, z: f64, n: (usize, usize), top: &[f64], r: Reg) -> [f64; 3] {
    let m = modes([0., 1.]); let l = z.sqrt(); let mut o = [0.; 3]; let ang = gl(n.1, 0., PI); let e = 1e-4;
    // triples (h0, a, b) of spin 2 transverse to p with weight tr(h0 a b): the sum does not depend on rotation around p
    let mut tri = vec![]; let mut nn = 0.; for i in 0..5 { for j in 0..5 { for k in j..5 { let s = anti(&m[j], &m[k]); let d: f64 = 0.5 * (0..16).map(|x| m[i][x] * s[x]).sum::<f64>(); if d.abs() > 1e-12 { let c = if j == k { 1. } else { 2. }; nn += c * d * d; tri.push((i, j, k, c * d)); } } } }
    for w in top.windows(2) { for (r0, wr) in gl(n.0, w[0], w[1]) { for (t, wt) in &ang { let (c, s) = (t.cos(), t.sin()); let q = [0., 0., r0 * s, r0 * c]; let p = [0., 0., q[2], q[3] + l]; let k = 4. / (16. * PI * PI) * r0.powi(3) * wr * wt * 2. / PI * s * s;
        for i in 0..5 { o[0] += 0.2 * k * flow(f, 0., &m[5], &m[i], &m[i], &q, &p, r); o[1] += 0.2 * k * (flow(f, e, &m[5], &m[i], &m[i], &q, &p, r) - flow(f, -e, &m[5], &m[i], &m[i], &q, &p, r)) / (2. * e); }
        for &(i, a, b, d) in &tri { let s = |e: f64| 0.5 * (flow(f, e, &m[i], &m[a], &m[b], &q, &p, r) + flow(f, e, &m[i], &m[b], &m[a], &q, &p, r)); o[2] += k * d / nn * (s(e) - s(-e)) / (2. * e); } } } }
    o
}
/// Coefficients at p^2: A at tr hh, B at -(p h0 p) tr hh, E at p^2 tr(h0 h h).
pub fn split(f: usize, n: (usize, usize), top: &[f64], zm: f64, r: Reg, nt: usize) -> [f64; 3] {
    let z: Vec<f64> = (0..7).map(|i| 0.5 * zm * (1. - (PI * (i as f64 + 0.5) / 7.).cos())).collect(); let v = par(z.len(), nt, |i| point(f, z[i], n, top, r)); let c: Vec<f64> = (0..3).map(|k| crate::sys::taylor(&z, &v.iter().map(|v| v[k]).collect::<Vec<_>>())[1]).collect();
    // h0 = diag(-1, -1, -1, 3) / sqrt 12: average over spin 2 = (3 x - E) / sqrt 12, x - at p h0 p tr hh, tr(h0 h h) = -1 / sqrt 12
    let x = (12f64.sqrt() * c[1] + c[2]) / 3.; [c[0], -x, c[2]]
}
/// Regulator of matter field f at its eta: [without eta, factor at eta].
pub fn matter(a: f64, f: usize, z: f64, eta: f64) -> [f64; 2] { let [p, _, d] = reg(a, z); if f == 1 { let r = (p / z).sqrt() - 1.; [r, 0.5 * d / (z * p).sqrt() - eta * r] } else { [p - z, d - eta * (p - z)] } }
/// Gravitons and ghosts. exp(h0 + Q) = J exp(Q') J, J = exp(h0 / 2), Q' = Q - [Q, [Q, h0]] / 12 + O(Q^4) to first order in h0; J is removed by a change of coordinates. Therefore the vertices with h0 are S2, S3, S4 at momenta exp(-h0 / 2) k and S2, S3 with the leg X = -[Q, [Q, h0]] / 12.
struct Act<'a> { g: &'a [Parts; 2], w: f64, f: Pair<'a> }
/// Vertex coefficients of one point in a row, in the order of accesses: they do not depend on the state, so they are written once and afterwards only read.
struct Tape { v: std::cell::RefCell<Vec<f64>>, at: std::cell::Cell<usize>, rec: bool }
impl Tape {
    fn dot(&self, n: usize, w: f64, d: &[f64], make: impl Fn(&mut [f64])) -> f64 { let i = self.at.get(); self.at.set(i + n); let mut v = self.v.borrow_mut(); if self.rec { let mut c = vec![0.; n]; make(&mut c); v.extend(&c); } dn(&v[i..i + n], w, 0., d) }
}
fn com(a: &M4, b: &M4) -> M4 { lin(1., &mm(a, b), -1., &mm(b, a)) }
/// Second derivative of X in Q.
fn bend(h0: &M4, a: &M4, b: &M4) -> M4 { lin(-1. / 12., &com(a, &com(b, h0)), -1. / 12., &com(b, &com(a, h0))) }
fn shift(k: &V4, h0: &M4, e: f64) -> V4 { let u = on(h0, k); std::array::from_fn(|i| k[i] - 0.5 * e * u[i]) }
type M6 = [[f64; 6]; 6];
impl Act<'_> {
    /// Second derivative of the action (without m) on traceless a, b: kappa / 2 per mode.
    fn s2(&self, (k, z, ft, fs): &(V4, f64, f64, f64), a: &M4, b: &M4) -> f64 { let (u, v) = (on(a, k), on(b, k)); let (x, y) = (dot(&u, k) / z, dot(&v, k) / z); let ab: f64 = (0..16).map(|i| a[i] * b[i]).sum(); let t = ab - 2. * dot(&u, &v) / z + x * y - x * y / 3.; let s = 4. / 3. * x * y; 0.5 * (ft * t - fs * s) }
    /// (k, k^2, w z + D z^2, w z / 2 + 3 C z^2 / 2): the functions are taken once per momentum.
    fn mom(&self, k: &V4) -> (V4, f64, f64, f64) { let z = dot(k, k); let [c, d] = (self.f)(z); (*k, z, self.w * z + d[0] * z * z, 0.5 * self.w * z + 1.5 * c[0] * z * z) }
    fn tab(&self, two: bool, z: &[f64]) -> Vec<f64> { let mut o = vec![]; diffs(self.f, z, &self.g[two as usize].list, &mut o); o }
    /// Third derivative; d - table of functions at z of the legs [first, third, second].
    fn s3(&self, tp: &Tape, k: [&V4; 3], h: [&M4; 3], d: &[f64]) -> f64 { let one = &self.g[0]; tp.dot(one.len(), self.w, d, |c| one.act(&[*k[0], [0.; 4], *k[1], *k[2]], &[*h[0], [0.; 16], *h[1], *h[2]], c, 1.)) }
    /// Vertex a(p) - output(-k) - input(q) for all modes; odd - parity of the external legs under reflection of axes 0 and 1, odd vertices are zero.
    fn three(&self, tp: &Tape, p: &V4, q: &V4, k: &V4, a: &M4, odd: u8, mi: &[M4; 6], mo: &[M4; 6]) -> M6 { let d = self.tab(false, &[dot(p, p), dot(q, q), dot(k, k)]); let n = k.map(|x| -x); std::array::from_fn(|o| std::array::from_fn(|i| if odd ^ ODD[o] ^ ODD[i] != 0 { 0. } else { self.s3(tp, [p, &n, q], [a, &mo[o], &mi[i]], &d) })) }
    fn three1(&self, tp: &Tape, p: &V4, q: &V4, k: &V4, a: &M4, odd: u8, mi: &[M4; 6], mo: &[M4; 6], h0: &M4, e: f64) -> M6 {
        let s = |e: f64| self.three(tp, &shift(p, h0, e), &shift(q, h0, e), &shift(k, h0, e), a, odd, mi, mo); let (u, v) = (s(e), s(-e)); let (mp, mq, mk) = (self.mom(p), self.mom(q), self.mom(k));
        std::array::from_fn(|o| std::array::from_fn(|i| if odd ^ ODD[o] ^ ODD[i] != 0 { 0. } else { (u[o][i] - v[o][i]) / (2. * e) + self.s2(&mp, a, &bend(h0, &mo[o], &mi[i])) + self.s2(&mk, &mo[o], &bend(h0, a, &mi[i])) + self.s2(&mq, &mi[i], &bend(h0, a, &mo[o])) })) }
}
/// Rate of the second derivative in a, b [without h0, derivative in h0] at q (input) and k = q + p: [over gravitons and ghosts together].
struct Loop2<'a> { act: Act<'a>, k: Kin<'a>, a: Cut, eta: f64 }
impl Loop2<'_> {
    /// Ghost matrix: [order 0, 1 (input q, output k), 2 (input and output q)] at h0 = e.
    fn ghost(a: &M4, b: &M4, p: &V4, q: &V4, k: &V4, h0: &M4, e: f64) -> [[[f64; 4]; 4]; 5] {
        let (fq, fk) = (frame3(q), frame3(k)); let (pt, qt, kt) = (shift(p, h0, e), shift(q, h0, e), shift(k, h0, e)); let n = pt.map(|x| -x); let up = |c: &V4| shift(c, h0, -e); let id = |q: &V4, c: &V4| lie(&ID, &[0.; 4], q, c); let x = |a: &M4, b: &M4| bend(h0, a, b).map(|x| x * e); let sub = |a: M4, b: M4| lin(1., &a, -1., &b);
        let one = |a: &M4, p: &V4, q: &V4, c: &V4| sub(first(0., a, p, q, c), x(a, &id(q, c)));
        let col = |f: &dyn Fn(usize) -> [f64; 4]| -> [[f64; 4]; 4] { std::array::from_fn(f) };
        [col(&|c| cond(&id(&qt, &up(&fq[c])), q, &fq)), col(&|c| cond(&id(&kt, &up(&fk[c])), k, &fk)), col(&|c| cond(&one(a, &pt, &qt, &up(&fq[c])), k, &fk)), col(&|c| cond(&one(b, &n, &kt, &up(&fk[c])), q, &fq)),
         col(&|c| { let c = up(&fq[c]); let l = |m: &M4, x: &M4| lin(1., m, 1., x); let u = sub(sub(second(0., (a, &pt), (b, &n), &qt, &c), x(a, &first(0., b, &n, &qt, &c))), x(b, &first(0., a, &pt, &qt, &c))); cond(&l(&u, &first(0., &x(a, b), &[0.; 4], &qt, &c)), q, &fq) })]
    }
    fn at(&self, tp: &Tape, [i0, ia, ib]: [usize; 3], l: f64, r: f64, t: f64) -> [f64; 2] {
        let ext = modes([0., 1.]); let (h0, a, b) = (&ext[i0], &ext[ia], &ext[ib]); let (o0, oa, ob) = (ODD[i0], ODD[ia], ODD[ib]); let e = 1e-3; let s = &self.act; let (p, q): (V4, V4) = ([0., 0., 0., l], [0., 0., r * t.sin(), r * t.cos()]); let k: V4 = std::array::from_fn(|i| p[i] + q[i]); let (zq, zk) = (dot(&q, &q), dot(&k, &k)); let mi = modes([t.sin(), t.cos()]); let mo = modes([k[2] / zk.sqrt(), k[3] / zk.sqrt()]);
        let lq = leg(self.k, self.a, self.eta, zq); let kk = den(self.k, &self.a, zk); let six = |i: usize| (i == 5) as usize; let g: [f64; 6] = std::array::from_fn(|i| 2. / lq[six(i)][0]); let y: [f64; 6] = std::array::from_fn(|i| 0.5 * lq[six(i)][1]); let h: [f64; 6] = std::array::from_fn(|i| 2. / kk[six(i)]);
        let va = s.three(tp, &p, &q, &k, a, oa, &mi, &mo); let vb = if ia == ib { va } else { s.three(tp, &p, &q, &k, b, ob, &mi, &mo) }; let np = p.map(|x| -x); let nq = q.map(|x| -x); let m = [0., 0., q[2], q[3] - l]; let zm = dot(&m, &m);
        // fourth derivative: a(p) b(-p) i(-q) j(q)
        let t4 = |e: f64| -> (V4, V4, V4, V4, Vec<f64>) { let (p, np, nq, q) = (shift(&p, h0, e), shift(&np, h0, e), shift(&nq, h0, e), shift(&q, h0, e)); let z = |s: f64| (0..4).map(|i| (q[i] + s * p[i]).powi(2)).sum::<f64>(); let d = s.tab(true, &[dot(&p, &p), dot(&q, &q), 0., z(-1.), z(1.)]); (p, np, nq, q, d) };
        let four = |x: &(V4, V4, V4, V4, Vec<f64>), i: usize, j: usize| { let two = &s.g[1]; tp.dot(two.len(), s.w, &x.4, |c| two.act(&[x.0, x.1, x.2, x.3], &[*a, *b, mi[i], mi[j]], c, 1.)) };
        let c0 = t4(0.); let mut o = [0.; 2]; let v4: M6 = std::array::from_fn(|i| std::array::from_fn(|j| if j < i || oa ^ ob ^ ODD[i] ^ ODD[j] != 0 { 0. } else { four(&c0, i, j) })); let v4: M6 = std::array::from_fn(|i| std::array::from_fn(|j| v4[i.min(j)][i.max(j)]));
        for i in 0..6 { o[0] -= 0.5 * g[i] * g[i] * y[i] * v4[i][i]; for j in 0..6 { o[0] += g[i] * g[i] * y[i] * va[j][i] * vb[j][i] * h[j]; } }
        {
            let dk = |q: &V4, m: &[M4; 6]| -> M6 { let (u, v) = (s.mom(&shift(q, h0, e)), s.mom(&shift(q, h0, -e))); std::array::from_fn(|i| std::array::from_fn(|j| (s.s2(&u, &m[i], &m[j]) - s.s2(&v, &m[i], &m[j])) / (2. * e))) }; let (kq, kh) = (dk(&q, &mi), dk(&k, &mo));
            let dw: M6 = std::array::from_fn(|i| std::array::from_fn(|j| -g[i] * kq[i][j] * g[j] * (g[j] * y[j] + y[i] * g[i]))); let (da, db) = { let u = s.three1(tp, &p, &q, &k, a, oa ^ o0, &mi, &mo, h0, e); let v = if ia == ib { u } else { s.three1(tp, &p, &q, &k, b, ob ^ o0, &mi, &mo, h0, e) }; (u, v) };
            for i in 0..6 { let w = g[i] * g[i] * y[i]; for j in 0..6 { o[1] -= 0.5 * dw[i][j] * v4[i][j]; o[1] += w * h[j] * (da[j][i] * vb[j][i] + va[j][i] * db[j][i]); for n in 0..6 { o[1] += dw[i][n] * va[j][i] * vb[j][n] * h[j]; o[1] -= w * va[j][i] * vb[n][i] * h[j] * kh[j][n] * h[n]; } } }
            let (u, v) = (t4(e), t4(-e)); let (zp, z0) = (l * l, 0.); let tab = [s.tab(false, &[zp, z0, zp]), s.tab(false, &[zq, z0, zq]), s.tab(false, &[zp, zm, zq]), s.tab(false, &[zp, zk, zq])]; let zero = [0.; 4]; let nk = k.map(|x| -x); let nm = m.map(|x| -x);
            for i in 0..6 { let x = &mi[i]; let ax = bend(h0, a, x); let bx = bend(h0, b, x); let d = (four(&u, i, i) - four(&v, i, i)) / (2. * e)
                + s.s3(tp, [&p, &np, &zero], [a, b, &bend(h0, x, x)], &tab[0]) + s.s3(tp, [&nq, &q, &zero], [x, x, &bend(h0, a, b)], &tab[1])
                + s.s3(tp, [&np, &q, &nm], [b, x, &ax], &tab[2]) + s.s3(tp, [&p, &nq, &m], [a, x, &bx], &tab[2]) + s.s3(tp, [&np, &nq, &k], [b, x, &ax], &tab[3]) + s.s3(tp, [&p, &q, &nk], [a, x, &bx], &tab[3]);
                o[1] -= 0.5 * g[i] * g[i] * y[i] * d; } }
        // ghosts: -Tr ln M
        let [pq, _, rd] = reg(self.a, zq); let pk = reg(self.a, zk)[0]; let gh = |e: f64| { let m = Loop2::ghost(a, b, &p, &q, &k, h0, e); let fix = |m: &[[f64; 4]; 4], r: f64| -> M4 { inv(&std::array::from_fn(|i| m[i / 4][i % 4] + if i % 5 == 0 { r } else { 0. })) }; let flat = |m: &[[f64; 4]; 4]| -> M4 { std::array::from_fn(|i| m[i / 4][i % 4]) }; let tr = |a: &M4| a[0] + a[5] + a[10] + a[15]; let (g, h) = (fix(&m[0], pq - zq), fix(&m[1], pk - zk)); let w = mm(&g, &g); rd * (tr(&mm(&w, &flat(&m[4]))) - 2. * tr(&mm(&mm(&w, &flat(&m[2])), &mm(&h, &flat(&m[3]))))) };
        o[0] += gh(0.); o[1] += (gh(e) - gh(-e)) / (2. * e); o
    }
}
/// Slope at zero of a function that is zero at zero: the value of x / z at z = 0.
fn rise(z: &[f64], x: &[f64]) -> f64 { crate::sys::taylor(z, &z.iter().zip(x).map(|(z, x)| x / z).collect::<Vec<_>>())[0] }
/// Segments in |q| for graviton loops.
pub const TOP: [f64; 6] = [0., 0.35, 0.8, 1.3, 1.9, 2.6];
/// Basis of vectors at a momentum in the (2, 3) plane.
fn frame3(q: &V4) -> [V4; 4] { let r = dot(q, q).sqrt(); frame([q[2] / r, q[3] / r]) }
/// Rates from gravitons and ghosts at each z: [tr hh, axis, d-contraction], as in point.
pub struct Run { z: Vec<f64>, nt: usize, g: [Parts; 2], tri: Vec<([usize; 3], f64)>, at: Vec<(usize, f64, f64, f64)>, tape: Vec<Vec<f64>> }
/// Spin 2 waves at an axial h0 (number 5).
const AXIS: [(usize, f64); 3] = [(4, 0.2), (1, 0.4), (3, 0.4)];
impl Run {
    /// n - points per segment in |q| and angles, nz - values z = p^2 from 0 to zm.
    pub fn new(n: (usize, usize), top: &[f64], nz: usize, zm: f64, nt: usize) -> Run {
        let m = modes([0., 1.]); let z: Vec<f64> = (0..nz).map(|i| 0.5 * zm * (1. - (PI * (i as f64 + 0.5) / nz as f64).cos())).collect();
        // triples (h0, a, b) with weight tr(h0 a b): rotation in the (0, 1) plane links them within charge classes, so one from each class
        let ch = [2, 1, 1, 2, 0]; let mut cls: Vec<([usize; 3], [i32; 3], f64, f64)> = vec![]; let mut nn = 0.; for i in 0..5 { for j in 0..5 { for k in 0..5 { let s = anti(&m[j], &m[k]); let d: f64 = 0.5 * (0..16).map(|x| m[i][x] * s[x]).sum::<f64>(); if d.abs() < 1e-12 { continue; } nn += d * d; let c = [ch[i], ch[j].min(ch[k]), ch[j].max(ch[k])]; match cls.iter_mut().find(|x| x.1 == c) { Some(x) => x.3 += d * d, None => cls.push(([i, j, k], c, d, d * d)) } } } } let tri: Vec<([usize; 3], f64)> = cls.iter().map(|x| (x.0, x.3 / x.2 / nn)).collect();
        // at |q| = |p| a boundary: at q = -p the mode projectors are not smooth
        let mut at = vec![]; for i in 0..nz { let l = z[i].sqrt(); let mut e = top.to_vec(); for x in [l, 2. * l] { let j = (1..e.len()).find(|&j| e[j] > x).unwrap(); if x - e[j - 1] > 0.2 * l { e.insert(j, x); } } for t in e.windows(2) { for (r, q) in gl(n.0, t[0], t[1]) { for j in 1..=n.1 { let t = PI * j as f64 / (n.1 + 1) as f64; at.push((i, r, t, q * 2. * r.powi(3) * 2. / (n.1 + 1) as f64 * t.sin().powi(2) / (8. * PI * PI))); } } } }
        let mut o = Run { z, nt, g: [Parts::one(0.), Parts::two(0.)], tri, at, tape: vec![] }; let f = |_: f64| [[1., 0., 0., 0.]; 2]; let k = |_: f64| [[1., 0.]; 2]; let lp = o.lp(1., &f, &k, 1f64.into(), 0.); o.tape = par(o.at.len(), nt, |i| { let t = Tape { v: Default::default(), at: Default::default(), rec: true }; o.node(&lp, i, &t); let mut v = t.v.into_inner(); v.shrink_to_fit(); v }); o
    }
    fn lp<'a>(&'a self, w: f64, f: Pair<'a>, k: Kin<'a>, a: Cut, eta: f64) -> Loop2<'a> { Loop2 { act: Act { g: &self.g, w, f }, k, a, eta } }
    fn node(&self, lp: &Loop2, i: usize, tp: &Tape) -> [f64; 3] { let (j, r, t, w) = self.at[i]; let l = self.z[j].sqrt(); let mut o = [0.; 3]; for (i, c) in AXIS { let v = lp.at(tp, [5, i, i], l, r, t); o[0] += w * c * v[0]; o[1] += w * c * v[1]; } for &(i, d) in &self.tri { o[2] += w * d * lp.at(tp, i, l, r, t)[1]; } o }
    /// Rates at each z: [tr hh, axis, d-contraction].
    pub fn raw(&self, w: f64, f: Pair, k: Kin, a: Cut, eta: f64) -> Vec<[f64; 3]> {
        let lp = self.lp(w, f, k, a, eta); let v = par(self.at.len(), self.nt, |i| { let t = Tape { v: std::cell::RefCell::new(self.tape[i].clone()), at: Default::default(), rec: false }; self.node(&lp, i, &t) });
        let mut s = vec![[0.; 3]; self.z.len()]; for (v, (j, ..)) in v.iter().zip(&self.at) { for i in 0..3 { s[*j][i] += v[i]; } } s
    }
    /// Series in z: A(z) at tr hh; X(z) at (p h0 p) tr hh, divided by z; E(z) at tr(h0 h h). X/z at p = 0 is taken by fitting X/z: when X is fitted with a constant term, which is zero, the loop noise changes this number twofold. The higher coefficients are from the fit of X: in X/z the constant noise 1e-9 from the differences in h0 grows at small z.
    pub fn gravity(&self, w: f64, f: Pair, k: Kin, a: impl Into<Cut>, eta: f64) -> [Vec<f64>; 3] { let a = a.into();
        let s = self.raw(w, f, k, a, eta); let c: Vec<Vec<f64>> = (0..3).map(|i| crate::sys::taylor(&self.z, &s.iter().map(|s| s[i]).collect::<Vec<_>>())).collect();
        let mut x: Vec<f64> = c[1].iter().zip(&c[2]).skip(1).map(|(x, e)| (12f64.sqrt() * x + e) / 3.).collect(); x[0] = rise(&self.z, &s.iter().map(|s| (12f64.sqrt() * s[1] + s[2]) / 3.).collect::<Vec<_>>()); let mass = (12f64.sqrt() * c[1][0] + c[2][0]) / 3.; assert!(mass.abs() < 3e-6 * (1. + c[2][0].abs()), "at p = 0 there is no p h0 p structure: {mass}"); [c[0].clone(), x, c[2].clone()]
    }
    /// eta_h at which the three-graviton vertex does not run: 2 (A - B) / w. x - [A of matter, B of matter, A and B of gravitons].
    pub fn eta(x: [f64; 4], l: f64, w: f64) -> f64 { 2. * (x[0] + x[2] - (x[1] + x[3]) / l) / w }
}
#[cfg(test)]
mod tests { use super::*;
    /// Without h0 - the old matter loops.
    #[test]
    fn known() { for f in 0..3 { for z in [0.02, 0.6] { let a = 1.5; let top = [0., 0.3, f64::sqrt(z).max(0.31), 1.2, 1.9, 2.8]; let x = point(f, z, (12, 32), &top, &|z| matter(a, f, z, 0.))[0]; let y = crate::matter::pair(a, z, f, (14, 64))[0][0]; println!("{f} {z}: {x} {y}"); assert!((x - y).abs() < 2e-6 * (1. + y.abs()), "{f} {z} {x} {y}"); } } }
    /// Matter logarithms at p^4: S_D = 1, 3, 12 per scalar, Weyl, vector - both in A and in B (there -2 z (p h0 p) tr hh).
    #[test]
    fn logs() { let z: Vec<f64> = (0..6).map(|i| 0.1 * (1. - (PI * (i as f64 + 0.5) / 6.).cos())).collect(); for (f, sd) in [(0, 1.), (1, 3.), (2, 12.)] { let v = par(z.len(), 2, |i| point(f, z[i], (14, 28), &[0., 0.4, 0.8, 1.2, 1.7, 2.2, 2.8], &|z| matter(1., f, z, 0.))); let c: Vec<f64> = (0..3).map(|k| crate::sys::taylor(&z, &v.iter().map(|v| v[k]).collect::<Vec<_>>())[2]).collect(); let q = 960. * PI * PI; let b = -0.5 * (12f64.sqrt() * c[1] + c[2]) / 3.; println!("{f}: A {} B {}", q * c[0], q * b); assert!((q * c[0] / sd - 1.).abs() < 0.01 && (q * b / sd - 1.).abs() < 0.01); } }
    /// The scalar mass regulator does not depend on a constant h0 (det = 1), so B = A, E = 0. The divergences are removed by three subtractions.
    #[test]
    fn invariant() { let mut o = [0.; 3]; for (c, m) in [(1., 1.), (-3., 2.), (3., 3.), (-1., 4.)] { let v = split(0, (24, 24), &[0., 1., 2., 4., 8., 16., 32., 64.], 0.1, &|_| [m, 1.], 2); for (o, v) in o.iter_mut().zip(v) { *o += c * v; } } println!("{o:?}"); assert!((o[1] / o[0] - 1.).abs() < 1e-3 && (o[2] / o[0]).abs() < 1e-3, "{o:?}"); }
    /// Loops without h0 are the old ones; at constant C, D without w the exponent at p^4 must be universal: eta_h = -(S_D - 798) / (960 pi^2 D), as for vertices with matter, and must not depend on the graviton regulator (own).
    #[test]
    #[ignore = "about 200 s of CPU time: order p^4 needs a dense grid; run after changes of tri.rs, geom.rs and the loops of hh.rs"]
    fn universal() { let run = Run::new((9, 12), &TOP, 7, 0.3, 2); for (r, sd, own) in [(1., 843.926, Cut::gauss(2.)), (1., 843.926, Cut::gauss(2.).with([2., -3.]))] { let f = |_: f64| [[r, 0., 0., 0.], [1., 0., 0., 0.]]; let k = |z: f64| [[z * z, 2. * z], [-1.5 * r * z * z, -3. * r * z]]; let [a, x, e] = run.gravity(0., &f, &k, own, 0.); let q = 960. * PI * PI; let u = -(sd - 798.) / q; let g = 2. * (a[2] + 0.5 * x[1]); println!("r {r}: S_D {} against {sd}; eta_h {g:.6} against {u:.6}; A {a:?} X {x:?} E {e:?}", q * a[2]); assert!((q * a[2] - sd).abs() < 0.05 && (g - u).abs() < 1e-5); } }
    /// Slope of X at zero: exact on a polynomial, and the error of X / z at each node is amplified no more than threefold (worst signs); fitting X itself with a constant term - 14-90 times.
    #[test]
    fn slope() { for (n, zm) in [(5, 0.05), (6, 0.1), (8, 0.1), (12, 0.3)] { let z: Vec<f64> = (0..n).map(|i| 0.5 * zm * (1. - (PI * (i as f64 + 0.5) / n as f64).cos())).collect(); let x: Vec<f64> = z.iter().map(|z| z * (0.008 - 0.5 * z + 0.4 * z * z)).collect(); let mut w = [0.; 2]; for i in 0..n { let mut e = vec![0.; n]; e[i] = z[i]; w[0] += rise(&z, &e).abs(); w[1] += crate::sys::taylor(&z, &e)[1].abs(); } println!("{n} {zm}: {w:?}"); assert!((rise(&z, &x) - 0.008).abs() < 1e-9 && w[0] < 3. && w[1] > 10., "{n} {zm}: {w:?}"); } }
    /// Gravitons and ghosts without h0 against the old loops.
    #[test]
    fn older() { let f = |z: f64| [[1. / (1. + z), -1. / (1. + z).powi(2), 1. / (1. + z).powi(3), 0.], [1., 0., 0., 0.]]; let k = |z: f64| [[0.1 + 0.2 * z + z * z, 0.2 + 2. * z], [0.1 - 0.1 * z - 1.5 * z * z / (1. + z), 0.]]; let run = Run::new((5, 8), &TOP, 1, 0.4, 2); for g in [Cut::gauss(2.), Cut::gauss(2.).with([0.3, -0.4]), Cut { own: [0.4, 0.3, -0.4, 0.], ..Cut::gauss(2.) }] { let o = crate::hh::Loop::new(g, &run.z, crate::hh::Grid { nr: 12, na: 12 }, 2).run(0.2, &f, &k, 0.3, 2).unwrap(); let m = run.raw(0.2, &f, &k, g, 0.3); for (o, m) in o.iter().zip(&m) { println!("{o:?} {m:?}"); assert!((m[0] - o[0]).abs() < 1e-5 * (1. + o[0].abs())); } } }
}
