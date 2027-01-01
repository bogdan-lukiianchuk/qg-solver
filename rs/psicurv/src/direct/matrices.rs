//! Vertex with one h, fields without h and the closure against explicit 4x4 matrices and finite s: another writing of the same diagrams.
use super::{single::*, *}; use std::ops::{Add, Mul};
#[derive(Clone, Copy, Default, PartialEq)] struct C(f64, f64);
impl Add for C { type Output = C; fn add(self, o: C) -> C { C(self.0 + o.0, self.1 + o.1) } }
impl Mul for C { type Output = C; fn mul(self, o: C) -> C { C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) } }
/// Square complex matrix of any size.
type M = Vec<Vec<C>>;
fn zero(n: usize) -> M { vec![vec![C(0., 0.); n]; n] }
fn id(n: usize) -> M { let mut o = zero(n); for (i, o) in o.iter_mut().enumerate() { o[i] = C(1., 0.); } o }
fn mul(a: &M, b: &M) -> M { let n = a.len(); let mut o = zero(n); for i in 0..n { for k in 0..n { let x = a[i][k]; if x == C(0., 0.) { continue; } for j in 0..n { o[i][j] = o[i][j] + x * b[k][j]; } } } o }
fn chain(l: &[&M]) -> M { l[1..].iter().fold(l[0].clone(), |o, x| mul(&o, x)) }
/// a + x b
fn plus(a: &M, x: C, b: &M) -> M { a.iter().zip(b).map(|(a, b)| a.iter().zip(b).map(|(a, b)| *a + x * *b).collect()).collect() }
fn sc(a: &M, x: C) -> M { plus(&zero(a.len()), x, a) }
fn mat(t: &Two) -> M { let mut o = zero(4); for (b, q) in t.iter().enumerate() { let m = [[C(q[0], q[1]), C(q[2], q[3])], [C(-q[2], q[3]), C(q[0], -q[1])]]; for i in 0..2 { for j in 0..2 { o[2 * b + i][2 * (1 - b) + j] = m[i][j]; } } } o }
fn sl(v: &V4) -> M { mat(&[*v, [v[0], -v[1], -v[2], -v[3]]]) }
fn ax(i: usize, x: f64) -> V4 { std::array::from_fn(|j| if i == j { x } else { 0. }) }
fn tr(m: &M) -> C { (0..4).fold(C(0., 0.), |s, i| s + m[i][i]) * C(0.25, 0.) }
/// Component along gamma_i
fn part(m: &M, i: usize) -> C { tr(&mul(m, &sl(&ax(i, 1.)))) }
fn to(a: &V4, b: &V4, x: f64) -> V4 { std::array::from_fn(|i| a[i] + x * b[i]) }
fn bi(a: &V4, m: &M4, b: &V4) -> f64 { dot(a, &on(m, b)) }
/// Derivative in s along axis i.
fn ds(i: usize, f: &dyn Fn(&V4) -> f64) -> f64 { let e = 1e-3; (f(&ax(i, e)) - f(&ax(i, -e))) / (2. * e) }
const HS: f64 = 0.866_025_403_784_438_6;
fn scalar() -> M4 { let mut h = [0.; 16]; h[15] = HS; for i in 0..3 { h[5 * i] = -HS / 3.; } h }
fn state() -> Point { let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); let o = crate::own::Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: false, cubes: None }; let mut p = o.point(1., -0.029); p.eta = -0.1; p }
/// Integrand at one q; eps - fraction of the rate added to each graviton line and vertex, worn - corrected vertices, the same for all z.
struct S<'a> { p: &'a Point, ep: f64, h: M4, ver: Verts, eps: f64, worn: Ends }
impl S<'_> {
    fn go(&self, d: D) -> f64 { d.0 + self.eps * d.1 }
    fn gb(&self, k: &V4) -> f64 { self.go(bose(self.p.a, self.ep, dot(k, k))) }
    fn g(&self, q: &V4) -> [f64; 2] { line(self.p, dot(q, q), Rate::Full).map(|d| self.go(d)) }
    /// (i k-slash f + M)^{-1}: orders M^0 and M^1
    fn prop(&self, k: &V4) -> [M; 2] { let a = sc(&sl(k), C(0., -self.go(fermi(self.p.a, self.p.eta, dot(k, k))))); let b = sc(&mul(&a, &a), C(-1., 0.)); [a, b] }
    fn v(l: &[Leg], k: &V4) -> M { sc(&mat(&vertex(l, k)), C(0., 1.)) }
    fn modes(q: &V4) -> [M4; 6] { modes(dir(q).0) }
    /// h(pv) for a field with momentum s: (ψ, Yukawa, phi)
    fn held(&self, r: &V4, s: &V4, pv: &V4) -> (M, C, f64) {
        let out = to(s, pv, 1.); let (mut psi, mut y, mut f) = (zero(4), zero(4), 0.); let neg = |q: &V4| q.map(|x| -x); let h = (&self.h, *pv); let em = |l: &[&M4]| -> M4 { let l: Vec<Leg> = l.iter().map(|m| (*m, [0.; 4])).collect(); power(&l, (1 << l.len()) - 1, -1.) };
        let one = |n: usize, k: usize| if n == 5 { 1. + self.worn.one[k] } else { 1. }; let two = |n: usize, k: usize| 1. + self.worn.two[(n == 5) as usize][k];
        for (n, m) in Self::modes(r).iter().enumerate() { let g = self.g(r)[(n == 5) as usize]; let (a, b) = ((m, *r), (m, neg(r))); let w = [0, 1].map(|k| [one(n, k) * two(n, k), one(n, k).powi(2) * (1. + self.worn.one[k])]);
            let mut put = |vs: &[M], ks: &[V4], x: f64| { let pr: Vec<[M; 2]> = ks.iter().map(|k| self.prop(k)).collect(); for miss in 0..=ks.len() { let mut o = vs[0].clone(); for (j, pr) in pr.iter().enumerate() { o = chain(&[&o, &pr[(miss == j + 1) as usize], &vs[j + 1]]); } let t = if miss == 0 { &mut psi } else { &mut y }; *t = plus(t, C(x * g, 0.), &o); } };
            let k = to(s, r, 1.); let kp = to(&k, pv, 1.); let v = Self::v; put(&[v(&[b], &kp), v(&[a, h], s)], &[kp], -w[0][0]); put(&[v(&[b], &kp), v(&[h], &k), v(&[a], s)], &[kp, k], w[0][1]); put(&[v(&[b, h], &k), v(&[a], s)], &[k], -w[0][0]); psi = plus(&psi, C(0.5 * g, 0.), &v(&[h, a, b], s)); let (hh, gk, gp) = (&self.h, self.gb(&k), self.gb(&kp));
            f += g * (-w[1][0] * bi(&out, &em(&[m]), &kp) * gp * bi(&kp, &em(&[m, hh]), s) + w[1][1] * bi(&out, &em(&[m]), &kp) * gp * bi(&kp, &em(&[hh]), &k) * gk * bi(&k, &em(&[m]), s) - w[1][0] * bi(&out, &em(&[m, hh]), &k) * gk * bi(&k, &em(&[m]), s) + 0.5 * bi(&out, &em(&[hh, m, m]), s)); }
        // leg on the graviton: the field takes q, gives q - p
        for q in [*r, to(r, pv, 1.)] { let qa = to(&q, pv, -1.); let (ma, mb) = (Self::modes(&qa), Self::modes(&q)); let (ga, gb) = (self.g(&qa), self.g(&q)); let pairs: Vec<[&M4; 2]> = (0..36).map(|n| [&ma[n / 6], &mb[n % 6]]).collect(); let v3 = three(&self.ver, std::slice::from_ref(self.p), Rate::Full, &self.h, pv[3], &qa, &pairs); let k = to(s, &q, 1.); let pr = self.prop(&k);
            for n in 0..36 { let (a, b) = (n / 6, n % 6); let w = -0.5 * ga[(a == 5) as usize] * gb[(b == 5) as usize] * self.go(v3[n][0]); if w.abs() < 1e-14 { continue; } let (la, lb) = ((&ma[a], neg(&qa)), (&mb[b], q)); let (vo, vi) = (Self::v(&[la], &k), Self::v(&[lb], s)); let ends = [0, 1].map(|x| w * one(a, x) * one(b, x)); let tail = [0, 1].map(|x| 0.25 * w * (two(a, x) + two(b, x)));
                psi = plus(&psi, C(-ends[0], 0.), &chain(&[&vo, &pr[0], &vi])); y = plus(&y, C(-ends[0], 0.), &chain(&[&vo, &pr[1], &vi])); psi = plus(&psi, C(tail[0], 0.), &Self::v(&[la, lb], s)); f += -ends[1] * bi(&out, &em(&[&ma[a]]), &k) * self.gb(&k) * bi(&k, &em(&[&mb[b]]), s) + tail[1] * bi(&out, &em(&[&ma[a], &mb[b]]), s); } }
        (psi, tr(&y), f)
    }
    /// PARTS quantities at h(±p), average over the sign
    fn parts(&self, q: &V4, l: f64) -> [f64; PARTS] { let mut o = [0.; PARTS]; for l in [l, -l] { let pv = [0., 0., 0., l]; let run = |s: &V4| self.held(q, s, &pv); let (m, y, _) = run(&[0.; 4]); o[0] += 0.5 * y.0; o[1] += 0.5 * part(&m, 3).1 / (-0.25 * HS * l); o[2] += 0.5 * ds(3, &|s| part(&run(s).0, 3).1) / (-0.5 * HS); for i in 0..3 { o[3] += 0.5 * ds(i, &|s| part(&run(s).0, i).1) / (HS / 6.) / 3.; } o[4] += 0.5 * ds(3, &|s| run(s).2) / (-HS * l); } o }
    /// without h at field momentum l: Yukawa, ψ, phi; average over q_3 -> -q_3
    fn bare(&self, q: &V4, l: f64) -> [f64; 3] { let s = [0., 0., 0., l]; let mut o = [0.; 3]; for r in [*q, [q[0], q[1], q[2], -q[3]]] { let neg = r.map(|x| -x); let g = self.g(&r); let k = to(&s, &r, 1.); let pr = self.prop(&k); for (n, m) in Self::modes(&r).iter().enumerate() { let g = 0.5 * g[(n == 5) as usize]; let e = |n: usize| power(&vec![(m, [0.; 4]); n], (1 << n) - 1, -1.); let (a, b) = (Self::v(&[(m, neg)], &k), Self::v(&[(m, r)], &s)); o[0] -= g * tr(&chain(&[&a, &pr[1], &b])).0; o[1] += g / l * part(&plus(&sc(&Self::v(&[(m, r), (m, neg)], &s), C(0.5, 0.)), C(-1., 0.), &chain(&[&a, &pr[0], &b])), 3).1; o[2] += g / (l * l) * (0.5 * bi(&s, &e(2), &s) - bi(&s, &e(1), &k) * self.gb(&k) * bi(&k, &e(1), &s)); } } o }
}
/// All five vertex quantities and three field ones, value and rate, at one q; with corrected vertices inside the loop too.
#[test]
fn one_point() {
    let p = state(); let (ep, l, q, e) = (0.12, 0.8, [0., 0., 0.9, 0.6], 1e-3); let ps = std::slice::from_ref(&p); let v = Verts::new(); let near = |k: usize, a: D, m: f64, r: f64| for (x, y) in [(a.0, m), (a.1, r)] { assert!((x - y).abs() < 2e-5 * (0.05 + y.abs()), "{k}: {x} {y}"); };
    let worn = Ends { one: [0.2, -0.3], two: [[0.4, 0.5], [-0.25, 0.15]] }; for w in [None, Some(worn)] { let me = |eps: f64| S { p: &p, ep, h: scalar(), ver: Verts::new(), eps, worn: w.unwrap_or_default() }; let run = |eps: f64| me(eps).parts(&q, l); let (a, b, c) = (run(-e), run(0.), run(e)); let d = w.map(|w| Dress::new(1, 30., &|_, _| w)); let o = vertex_over(&v, ps, &[ep], Rate::Full, l, &[(q, 1.)], 1, d.as_ref())[0]; for k in 0..PARTS { near(k, o[k], b[k], (c[k] - a[k]) / (2. * e)); }
        if w.is_none() { let run = |eps: f64| me(eps).bare(&q, l); let (a, b, c) = (run(-e), run(0.), run(e)); let o = own_over(ps, &[ep], Rate::Full, l, &[(q, 1.)], 1)[0]; for k in 0..3 { near(k + PARTS, o[k], b[k], (c[k] - a[k]) / (2. * e)); } } }
}
const N: i32 = 2; const NN: usize = 5;
fn zeta(c: &[f64; 3], x: f64) -> f64 { 1. + x * (c[0] + x * (c[1] + x * c[2])) }
fn poly(c: &[f64; 3], x: &M) -> M { let n = x.len(); let o = plus(&sc(&id(n), C(c[1], 0.)), C(c[2], 0.), x); let o = plus(&sc(&id(n), C(c[0], 0.)), C(1., 0.), &mul(&o, x)); plus(&id(n), C(1., 0.), &mul(&o, x)) }
/// plain and the hh tadpoles: the operators D zeta(D^2), Y(D^2) and -nabla^2 zeta(-nabla^2) as matrices on momenta s + n p, h = cos.
#[test]
fn covariant() {
    let h = scalar(); let h2 = mm(&h, &h); let l = 0.8; let z = l * l; let (cz, cy, cf) = ([0.3, -0.2, 0.07], [-0.25, 0.4, 0.1], [0.15, 0.3, -0.05]); let p = |n: i32| [0., 0., 0., n as f64 * l]; let at = |n: i32| (n + N) as usize;
    let dirac = |s: &V4, e: f64| -> M { let mut o = zero(4 * NN); for n in -N..=N { let k = to(s, &p(n), 1.); let mut put = |m: i32, t: Two, x: f64| if m.abs() <= N { let t = mat(&t); for i in 0..4 { for j in 0..4 { let o = &mut o[4 * at(m) + i][4 * at(n) + j]; *o = *o + C(x, 0.) * t[i][j]; } } }; put(n, slash(&k), 1.); for a in [1, -1] { put(n + a, vertex(&[(&h, p(a))], &k), e); for b in [1, -1] { put(n + a + b, vertex(&[(&h, p(a)), (&h, p(b))], &k), 0.5 * e * e); } } } o };
    let lap = |s: &V4, e: f64| -> M { let mut o = zero(NN); for n in -N..=N { for (d, m, x) in [(0, &ID, 1.), (1, &h, -e), (-1, &h, -e), (0, &h2, e * e), (2, &h2, 0.5 * e * e), (-2, &h2, 0.5 * e * e)] { let t = n + d; if t.abs() <= N { let o = &mut o[at(t)][at(n)]; *o = *o + C(x * bi(&to(s, &p(t), 1.), m, &to(s, &p(n), 1.)), 0.); } } } o };
    let block = |m: &M, to: i32| -> M { (0..4).map(|a| (0..4).map(|b| m[4 * at(to) + a][4 * at(0) + b]).collect()).collect() }; let d1 = |f: &dyn Fn(f64) -> f64| (f(1e-3) - f(-1e-3)) / 2e-3; let d2 = |f: &dyn Fn(f64) -> f64| (f(2e-3) + f(-2e-3) - 2. * f(0.)) / 8e-6;
    let op = |s: &V4, e: f64| { let k = dirac(s, e); mul(&k, &poly(&cz, &mul(&k, &k))) }; let yu = |e: f64| { let k = dirac(&[0.; 4], e); poly(&cy, &mul(&k, &k)) }; let ff = |s: &V4, e: f64| { let x = lap(s, e); mul(&x, &poly(&cf, &x)) }; let comp = |s: &V4, e: f64, n: i32, i: usize| part(&block(&op(s, e), n), i).0;
    let f = Shape { own: [zeta(&cy, z) - 1., zeta(&cz, z) - 1., zeta(&cf, z) - 1.], bend: z * (cz[0] + 2. * cz[1] * z + 3. * cz[2] * z * z), ..Default::default() }.plain(); let near = |n: &str, x: f64, y: f64| assert!((x - y).abs() < 2e-5, "{n}: {x} {y}");
    near("c", f.v[0], d1(&|e| tr(&block(&yu(e), 1)).0)); near("a", f.v[1], d1(&|e| comp(&[0.; 4], e, 1, 3)) / (-0.25 * HS * l) - 1.); near("b along", f.v[2], ds(3, &|s| d1(&|e| comp(s, e, 1, 3))) / (-0.5 * HS) - 1.); near("b across", f.v[3], ds(0, &|s| d1(&|e| comp(s, e, 1, 0))) / (HS / 6.) - 1.); near("r", f.v[4], ds(3, &|s| d1(&|e| ff(s, e)[at(1)][at(0)].0)) / (-HS * l) - 1.);
    let t = f.tails(); near("tadpole y", t[0], 0.5 * d2(&|e| tr(&block(&yu(e), 0)).0)); near("tadpole ψ", t[1], (0..4).map(|i| ds(i, &|s| 0.5 * d2(&|e| comp(s, e, 0, i)))).sum::<f64>() / 4. - 1. / 32.); near("tadpole phi", t[2], (0..4).map(|i| 0.5 * d2(&|e| ff(&ax(i, 0.005), e)[at(0)][at(0)].0) / 2.5e-5).sum::<f64>() / 4. - 0.125);
}
/// swap in first order at arbitrary differing corrections: exchange by explicit matrices, finite s.
#[test]
fn exchange() {
    let (p, ep, e) = (state(), 0.12, 1e-3); let shape = |z: f64| { let u = z / (1. + z); Shape { v: [0.3 * u, 0.2 * u, -0.4 * u, 0.7 * u, 0.25 * u], own: [0.1 * u, -0.2 * u, 0.35 * u], bend: -0.2 * z / (1. + z).powi(2) } };
    let run = |z0: f64, t: f64, eps: f64| -> [f64; 3] { let l = z0.sqrt(); let v = shape(z0).v.map(|x| t * x); let own = |z: f64, k: usize| t * shape(z).own[k]; let g = |z: f64| { let d = fermi(p.a, p.eta, z); 1. / (1. / (d.0 + eps * d.1) + z * own(z, 1)) }; let gb = { let d = bose(p.a, ep, z0); 1. / (1. / (d.0 + eps * d.1) + z0 * own(z0, 2)) };
        let ver = |s: &V4| -> M { let x = HS / 6. * (1. + v[3]); sl(&[x * s[0], x * s[1], x * s[2], -0.5 * HS * (1. + v[2]) * s[3] - 0.25 * HS * l * (1. + v[1])]) }; let k = |s: &V4| add(s, l); let o = [0.; 4]; let (vo, kv, g0) = (ver(&o), sl(&k(&o)), g(z0));
        [(1. + own(z0, 0)) * g0 * g0 * tr(&chain(&[&vo, &kv, &kv, &vo])).0 - 2. * v[0] * g0 * tr(&mul(&kv, &vo)).0, (0..4).map(|i| ds(i, &|s| { let q = k(s); let w = ver(s); -g(dot(&q, &q)) * part(&chain(&[&w, &sl(&q), &w]), i).0 })).sum::<f64>() / 4., -(HS * l * (1. + v[4])).powi(2) / 4. * gb] };
    let mut m = [0.; 3]; for (z, w) in crate::point::line_to(8, UP) { let h = line(&p, z, Rate::Full)[1]; let lin = |eps: f64| -> [f64; 3] { let (a, b) = (run(z, e, eps), run(z, -e, eps)); std::array::from_fn(|k| (a[k] - b[k]) / (2. * e)) }; let (a, c, b) = (lin(-e), lin(0.), lin(e)); for k in 0..3 { m[k] += w * z * G * (h * D(c[k], (b[k] - a[k]) / (2. * e))).1; } }
    let o = swap(&p, ep, Rate::Full, &shape, UP, true, false); for k in 0..3 { assert!((o[k] - m[k]).abs() < 1e-4 * m[k].abs(), "{k}: {} {}", o[k], m[k]); }
}
