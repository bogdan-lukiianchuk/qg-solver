//! Exchange of two gravitons without a closed matter loop: the line of field q, which closes the loop last, scatters off an external field of the same kind through two gravitons.
//! If the running of the graviton propagator is ignored, the vertex flow is a total derivative, so the vertex itself is a box with lines at scale k, and the contribution to the field action is -1/2 int_q int_l dG(q) X g(l) g(l') X, X = V2 - V1 G V1 (both orders), l + l' = q at p = 0.
//! A graviton last and lines outside the middle of the chain are Z(p^2) of the field and the running of the h - field - field vertex; they are not here.
use crate::{ext::{dot, legendre, modes, mv, M4, V4}, Eta, Reg};
use std::f64::consts::PI;
const O: V4 = [0.; 4];
fn add(a: &V4, b: &V4) -> V4 { std::array::from_fn(|i| a[i] + b[i]) }
fn mul(a: &V4, s: f64) -> V4 { a.map(|x| x * s) }
fn mm(a: &M4, b: &M4) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum())) }
/// Weyl: gamma - quaternions, the even and odd halves alternate by conjugation.
fn qm(a: &V4, b: &V4) -> V4 { [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]] }
fn qc(a: &V4) -> V4 { [a[0], -a[1], -a[2], -a[3]] }
/// a b* c.
fn q3(a: &V4, b: &V4, c: &V4) -> V4 { qm(&qm(a, &qc(b)), c) }
/// Two graviton legs: matrices, incoming momenta, {h1, h2}, spin connection h1_sm (l2 - l1)_n h2_sr gamma^mnr / 16.
struct Legs2 { h: [M4; 2], l: [V4; 2], c: M4, w: V4 }
impl Legs2 {
    fn new(h: [M4; 2], l: [V4; 2]) -> Legs2 { let (a, b) = (mm(&h[0], &h[1]), mm(&h[1], &h[0])); let c = std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])); let d: V4 = std::array::from_fn(|i| l[1][i] - l[0][i]); let mut w = O; for s in 0..4 { let (x, y) = (q3(&h[0][s], &d, &h[1][s]), q3(&h[1][s], &d, &h[0][s])); for i in 0..4 { w[i] += (x[i] - y[i]) / 32.; } } Legs2 { h, l, c, w } }
    /// Scalar: X = p . x, p -> 0; g - propagations of lines l1, l2.
    fn scalar(&self, q: &V4, g: [f64; 2]) -> V4 { let mut x = mv(&self.c, q).map(|x| 0.5 * x); for i in 0..2 { let (a, h, k) = (&self.l[i], &self.h[i], &self.h[1 - i]); let s = g[i] * dot(a, &mv(k, q)); x = add(&x, &mul(&mv(h, a), -s)); } x }
    /// Vector: X for an external F and polarization e of line q; f1[i][e] - F of line l_i with polarization e, fq - of line q.
    fn vector(&self, fx: &M4, fq: &[M4; 4], f1: &[[M4; 4]; 2], g: [f64; 2]) -> V4 {
        let v1 = |h: &M4, a: &M4, b: &M4| -> f64 { let x = mm(h, b); -(0..4).map(|i| dot(&a[i], &x[i])).sum::<f64>() }; // F (h F') / 2 and F (F' h) / 2 are equal
        std::array::from_fn(|e| { let f = &fq[e]; let (x, y) = (mm(&self.c, f), mm(&mm(&self.h[0], f), &self.h[1])); let mut o = (0..4).map(|i| 0.5 * dot(&fx[i], &x[i]) + dot(&fx[i], &y[i])).sum::<f64>(); for i in 0..2 { for s in 0..4 { o -= g[i] * v1(&self.h[i], fx, &f1[i][s]) * v1(&self.h[1 - i], &f1[i][s], f); } } o })
    }
    /// Weyl: X(q <- p), X(p <- q) and the same with a mass insertion into the line between the vertices: V G^2 V (both orders), even number of gamma. g(y) - propagation multiplier.
    fn weyl(&self, p: &V4, q: &V4, g: &dyn Fn(f64) -> f64, mass: bool) -> [V4; 4] { let v = |h: &M4, a: &V4, b: &V4| mv(h, &add(a, b)).map(|x| -0.25 * x); let s = mv(&self.c, &add(p, q)).map(|x| x / 16.); let mut o = [add(&s, &self.w), add(&s, &mul(&self.w, -1.)), O, O];
        for i in 0..2 { let a = add(p, &self.l[i]); let y = dot(&a, &a); let f = g(y); let (u, w) = (v(&self.h[i], p, &a), v(&self.h[1 - i], &a, q)); o[0] = add(&o[0], &mul(&q3(&w, &a, &u), -f)); o[1] = add(&o[1], &mul(&q3(&u, &a, &w), -f)); if mass { o[2] = add(&o[2], &mul(&qm(&w, &qc(&u)), y * f * f)); o[3] = add(&o[3], &mul(&qm(&u, &qc(&w)), y * f * f)); } } o }
    /// Mass insertion at p = 0: trace Y dG X + X dG Y (multiplier of dG) and trace X X at d(G^2); Y = V G^2 V. The odd X(q <- p) between even ones is the conjugate X(p <- q).
    fn mass(&self, q: &V4, g: &dyn Fn(f64) -> f64) -> [f64; 2] { let [_, y, dx, dy] = self.weyl(&O, q, g, true); [qm(&qm(&dy, q), &qc(&y))[0] + qm(&qm(&y, &qc(q)), &dx)[0], dot(&y, &y)] }
}
/// F at momentum q and polarization e.
fn field(q: &V4) -> [M4; 4] { std::array::from_fn(|e| std::array::from_fn(|a| std::array::from_fn(|b| q[a] * (b == e) as u8 as f64 - q[b] * (a == e) as u8 as f64))) }
/// Point: l^2, l'^2, weight on [classes l, l': TT, TS, ST, SS][dZ of scalar, Weyl, vector, d ln m][without eta, with eta].
struct Pt { z: [f64; 2], k: [[[f64; 2]; 4]; 4] }
/// The kernel depends on the matter regulator but not on the graviton propagator: the contribution is bilinear in the latter.
pub struct Pair(Vec<Pt>);
/// Additions to the field eta and to the direct contribution of the exchange to y'/y.
#[derive(Clone, Copy, Debug)]
pub struct Two { pub eta: Eta, pub yuk: f64 }
impl Pair {
    /// Nodes in |q|, in |l| and in the angle.
    pub fn new(reg: &Reg, nq: usize, nl: usize, na: usize) -> Pair {
        let far = if reg.far() { crate::reg::FAR } else { 2.7 }; let mut o = vec![]; let g0 = |y: f64| 1. / reg.at(y)[0]; let g1 = |y: f64| 1. / (y * reg.at(y)[0]).sqrt();
        // rates: boson and Weyl, without eta and with eta
        let r0 = |y: f64| { let [p, _, rd] = reg.at(y); [-rd / (p * p), (p - y) / (p * p)] }; let r1 = |y: f64| { let [p, _, rd] = reg.at(y); let c = 1. / (y.sqrt() * p); [-0.5 * rd / p.sqrt() * c, (p.sqrt() - y.sqrt()) * c] };
        let planes: Vec<M4> = (0..4).flat_map(|a| (a + 1..4).map(move |b| (a, b))).map(|(a, b)| { let mut m = [O; 4]; m[a][b] = 1.; m[b][a] = -1.; m }).collect();
        for (x, wq) in legendre(nq) { let (rq, wq) = (0.5 * far * (1. + x), 0.5 * far * wq); let q = [rq, 0., 0., 0.]; let yq = rq * rq; let fq = field(&q); let (b, w) = (r0(yq), r1(yq));
            for (x, wl) in legendre(nl) { let t = 0.5 * (1. + x); let r = 1.3 * t / (1. - t); let wl = 0.5 * wl * 1.3 / (1. - t).powi(2); for i in 1..=na { let (s, c) = (PI * i as f64 / (na + 1) as f64).sin_cos(); let l = [r * c, r * s, 0., 0.]; let m = [rq - l[0], -l[1], 0., 0.]; let z = [dot(&l, &l), dot(&m, &m)];
                // measure d^4q d^4l / (2 pi)^8, 1/2 of identical gravitons, sign -X G X
                let k0 = -0.5 * wq * rq.powi(3) / (8. * PI * PI) * wl * r.powi(3) / (4. * PI.powi(3)) * PI / (na + 1) as f64 * s * s; let mut k = [[[0.; 2]; 4]; 4]; let unit = |v: &V4| mul(v, 1. / dot(v, v).sqrt()); let (ma, mb) = (modes(&unit(&l)), modes(&unit(&m))); let gb = z.map(g0); let f1 = [field(&l), field(&m)]; let h = 1e-3;
                for (i, a) in ma.iter().enumerate() { for (j, d) in mb.iter().enumerate() { let n = Legs2::new([*a, *d], [l, m]); let k = &mut k[2 * (i == 5) as usize + (j == 5) as usize];
                    let x = n.scalar(&q, gb); let x = dot(&x, &x) / 4.; let v = planes.iter().map(|p| { let v = n.vector(p, &fq, &f1, gb); dot(&v, &v) }).sum::<f64>() / 6.; for e in 0..2 { k[0][e] += k0 * b[e] * x; k[2][e] += k0 * b[e] * v; }
                    // Weyl: l and l' held fixed, q = p + l + l'
                    for d in 0..4 { for s in [1., -1.] { let mut p = O; p[d] = s * h; let q = add(&q, &p); let [x, y, ..] = n.weyl(&p, &q, &g1, false); let c = q3(&y, &q, &x)[d] * s / (8. * h); let r = r1(dot(&q, &q)); for e in 0..2 { k[1][e] += k0 * r[e] * c; } } }
                    let [a, b] = n.mass(&q, &g1); for e in 0..2 { k[3][e] += k0 * w[e] * (a - 2. * yq * g1(yq) * b); }
                } }
                o.push(Pt { z, k }); } } }
        Pair(o)
    }
    /// g - 1/A of the graviton (spin 2?, z), e - field eta in the regulator of line q.
    pub fn run(&self, g: &dyn Fn(bool, f64) -> f64, e: &Eta) -> Two { let mut o = [0.; 4]; let eta = [e.phi, e.psi, e.a, e.psi]; for p in &self.0 { let [a, b] = p.z.map(|z| [g(true, z), g(false, z)]); for i in 0..4 { let c = a[i / 2] * b[i % 2]; for f in 0..4 { o[f] += c * (p.k[i][f][0] + eta[f] * p.k[i][f][1]); } } } Two { eta: Eta { phi: -o[0], psi: -o[1], a: -o[2] }, yuk: o[3] } }
}
#[cfg(test)]
mod tests { use super::*;
    /// Forward scattering X(l, -l) closed by line q is the same matter loop as in dress: check of the vertex normalization against T.
    #[test]
    fn closed() { let mut n = 5; let mut v = || -> V4 { std::array::from_fn(|_| rnd(&mut n)) }; let c = |v: &V4| v.map(re); let (l, q) = (v(), v()); let reg = Reg::gauss(1.3); let (g, f) = (|y: f64| 1. / reg.at(y)[0], |y: f64| 1. / (y * reg.at(y)[0]).sqrt()); let gc = |y: C| re(g(y.0)); let k = [l, mul(&l, -1.)]; let kc = [c(&k[0]), c(&k[1])];
        for h in modes(&mul(&l, 1. / dot(&l, &l).sqrt())) { let hc: M = std::array::from_fn(|i| c(&h[i])); let hc = [hc, hc]; let p = [add(&q, &k[0]), add(&q, &k[1])]; let t = p.map(|p| crate::dress::verts(&h, &q, &p)); let want: [f64; 3] = std::array::from_fn(|i| 2. * t[0][i].0 + (0..2).map(|s| { let y = dot(&p[s], &p[s]); t[s][i].1 * if i == 1 { f(y) } else { g(y) } }).sum::<f64>());
            let x = [0.5 * scalar(&c(&q), &c(&q), &hc, &kc, &gc).0, -2. * dot(&q, &Legs2::new([h, h], k).weyl(&q, &q, &f, false)[0]), 0.5 * (0..4).map(|e| vector(&ff(&c(&q), &unit(e)), &c(&q), &c(&q), &unit(e), &hc, &kc, &gc).0).sum::<f64>()]; for i in 0..3 { assert!((x[i] - want[i]).abs() < 1e-11 * (1. + want[i].abs()), "{i}: {x:?} {want:?}"); } } }
    use std::ops::{Add, Mul, Neg, Sub};
    #[derive(Clone, Copy, Debug)] struct C(f64, f64);
    impl Add for C { type Output = C; fn add(self, o: C) -> C { C(self.0 + o.0, self.1 + o.1) } } impl Sub for C { type Output = C; fn sub(self, o: C) -> C { C(self.0 - o.0, self.1 - o.1) } } impl Neg for C { type Output = C; fn neg(self) -> C { C(-self.0, -self.1) } } impl Mul for C { type Output = C; fn mul(self, o: C) -> C { C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) } }
    impl C { fn inv(self) -> C { let n = self.0 * self.0 + self.1 * self.1; C(self.0 / n, -self.1 / n) } fn root(self) -> C { let r = self.0.hypot(self.1); let a = ((r + self.0) / 2.).max(0.).sqrt(); C(a, ((r - self.0) / 2.).max(0.).sqrt().copysign(self.1)) } }
    type V = [C; 4]; type M = [[C; 4]; 4]; const Z: C = C(0., 0.); fn re(x: f64) -> C { C(x, 0.) } fn sum(f: impl Fn(usize) -> C) -> C { (0..4).fold(Z, |s, i| s + f(i)) }
    fn d(a: &V, b: &V) -> C { sum(|i| a[i] * b[i]) } fn vv(a: &V, b: &V) -> V { std::array::from_fn(|i| a[i] + b[i]) } fn sc(a: &V, s: C) -> V { a.map(|x| x * s) }
    fn m2(a: &M, b: &M) -> M { std::array::from_fn(|i| std::array::from_fn(|j| sum(|k| a[i][k] * b[k][j]))) } fn ma(a: &M, b: &M) -> M { std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])) } fn ms(a: &M, s: C) -> M { a.map(|r| r.map(|x| x * s)) } fn at(m: &M, v: &V) -> V { std::array::from_fn(|i| d(&m[i], v)) }
    fn anti(a: &M, b: &M) -> M { ma(&m2(a, b), &m2(b, a)) } fn out(a: &V, b: &V) -> M { std::array::from_fn(|i| std::array::from_fn(|j| a[i] * b[j])) }
    /// Hermitian Dirac matrices: gamma_0 = [[0, 1], [1, 0]], gamma_j = [[0, i s_j], [-i s_j, 0]].
    fn gam(m: usize) -> M { let s: [[[C; 2]; 2]; 4] = [[[re(1.), Z], [Z, re(1.)]], [[Z, re(1.)], [re(1.), Z]], [[Z, C(0., -1.)], [C(0., 1.), Z]], [[re(1.), Z], [Z, re(-1.)]]]; let (u, l) = if m == 0 { (re(1.), re(1.)) } else { (C(0., 1.), C(0., -1.)) }; let mut o = [[Z; 4]; 4]; for i in 0..2 { for j in 0..2 { o[i][j + 2] = u * s[m][i][j]; o[i + 2][j] = l * s[m][i][j]; } } o }
    fn slash(v: &V) -> M { (0..4).fold([[Z; 4]; 4], |s, i| ma(&s, &ms(&gam(i), v[i]))) }
    /// Scalar, vector, Dirac fermion directly from the Lagrangians: X(q <- p) with propagation g(y) of the boson and f(y) of the fermion.
    fn scalar(p: &V, q: &V, h: &[M; 2], l: &[V; 2], g: &dyn Fn(C) -> C) -> C { let mut o = d(p, &at(&anti(&h[0], &h[1]), q)) * re(0.5); for i in 0..2 { let a = vv(p, &l[i]); o = o - d(p, &at(&h[i], &a)) * g(d(&a, &a)) * d(&a, &at(&h[1 - i], q)); } o }
    fn ff(q: &V, e: &V) -> M { ma(&out(q, e), &ms(&out(e, q), re(-1.))) } fn unit(i: usize) -> V { std::array::from_fn(|j| re((i == j) as u8 as f64)) }
    /// F E F' E / 2 at E = 1 - h + h h / 2.
    fn form(a: &M, x: &M, b: &M, y: &M) -> C { let t = m2(&m2(x, b), &std::array::from_fn(|i| std::array::from_fn(|j| y[j][i]))); sum(|i| d(&a[i], &t[i])) * re(0.5) } fn one() -> M { std::array::from_fn(unit) }
    fn vector(fp: &M, p: &V, q: &V, e: &V, h: &[M; 2], l: &[V; 2], g: &dyn Fn(C) -> C) -> C { let f = ff(q, e); let c = ms(&anti(&h[0], &h[1]), re(0.5)); let v1 = |h: &M, a: &M, b: &M| -(form(a, h, b, &one()) + form(a, &one(), b, h)); let mut o = form(fp, &c, &f, &one()) + form(fp, &one(), &f, &c) + form(fp, &h[0], &f, &h[1]) + form(fp, &h[1], &f, &h[0]); for i in 0..2 { let a = vv(p, &l[i]); for s in 0..4 { let k = ff(&a, &unit(s)); o = o - v1(&h[i], fp, &k) * g(d(&a, &a)) * v1(&h[1 - i], &k, &f); } } o }
    fn dirac(p: &V, q: &V, h: &[M; 2], l: &[V; 2], f: &dyn Fn(C) -> C) -> M { let v = |h: &M, a: &V, b: &V| slash(&sc(&at(h, &vv(a, b)), re(-0.25))); let mut o = slash(&sc(&at(&anti(&h[0], &h[1]), &vv(p, q)), re(1. / 16.)));
        // (1/16) (h1 h2)_mr (l2 - l1)_n gamma^[mnr]
        let (hh, k) = (m2(&h[0], &h[1]), vv(&l[1], &sc(&l[0], re(-1.)))); for m in 0..4 { for n in 0..4 { for r in 0..4 { if m == n || n == r || m == r { continue; } o = ma(&o, &ms(&m2(&m2(&gam(m), &gam(n)), &gam(r)), hh[m][r] * k[n] * re(1. / 16.))); } } }
        for i in 0..2 { let a = vv(p, &l[i]); o = ma(&o, &ms(&m2(&m2(&v(&h[1 - i], &a, q), &slash(&a)), &v(&h[i], p, &a)), -f(d(&a, &a)))); } o }
    fn rnd(n: &mut u64) -> f64 { *n = n.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (*n >> 33) as f64 / 2f64.powi(31) * 2. - 1. }
    /// Flat metric in coordinates x + xi, div xi = 0: on the mass shell (complex momenta) the second order X(h1, h2) is cancelled by V1 from the second-order h. Checks V2, the sign of the spin connection, the order of the factors.
    #[test]
    fn gauge() { let mut n = 7; let mut c = || C(rnd(&mut n), rnd(&mut n)); let null = |v: V| { let t = -(v[1] * v[1] + v[2] * v[2] + v[3] * v[3]); [t.root(), v[1], v[2], v[3]] }; let mut vec = || -> V { std::array::from_fn(|_| c()) };
        let (p, q, k) = (null(vec()), null(vec()), vec()); assert!(d(&p, &p).0.abs() < 1e-12 && d(&q, &q).1.abs() < 1e-12); let m = vv(&vv(&q, &sc(&p, re(-1.))), &sc(&k, re(-1.))); let l = [k, m];
        let perp = |v: V, to: &[V]| -> V { let mut b: Vec<V> = vec![]; for t in to { let mut t = *t; for x in &b { t = vv(&t, &sc(x, -(d(&t, x) * d(x, x).inv()))); } b.push(t); } b.iter().fold(v, |v, x| vv(&v, &sc(x, -(d(&v, x) * d(x, x).inv())))) };
        let xi = [perp(vec(), &l), perp(vec(), &l)]; let h: [M; 2] = std::array::from_fn(|i| ma(&out(&l[i], &xi[i]), &out(&xi[i], &l[i]))); let h2 = ma(&ms(&ma(&out(&k, &m), &out(&m, &k)), -d(&xi[0], &xi[1])), &ms(&anti(&h[0], &h[1]), re(0.5))); let g = |y: C| y.inv();
        let small = |a: C, b: C, n: &str| assert!((a.0 - b.0).hypot(a.1 - b.1) < 1e-10 * (1. + a.0.hypot(a.1)) && a.0.hypot(a.1) > 1e-2, "{n}: {a:?} {b:?}"); small(scalar(&p, &q, &h, &l, &g), -d(&p, &at(&h2, &q)), "scalar");
        let (e, f) = (perp(vec(), &[vv(&p, &q), p.map(|x| x)][..0]), vec()); let tr = |v: V, p: &V, w: V| vv(&v, &sc(&w, -(d(&v, p) * d(&w, p).inv()))); let (e, f) = (tr(e, &p, vec()), tr(f, &q, vec())); let fp = ff(&p, &e); small(vector(&fp, &p, &q, &f, &h, &l, &g), -(form(&fp, &h2, &ff(&q, &f), &one()) + form(&fp, &one(), &ff(&q, &f), &h2)), "vector");
        let cut = |m: &M| m2(&m2(&slash(&q), m), &slash(&p)); let (x, y) = (cut(&dirac(&p, &q, &h, &l, &g)), cut(&slash(&sc(&at(&h2, &vv(&p, &q)), re(-0.25))))); let big = x.iter().flatten().map(|a| a.0.hypot(a.1)).fold(0., f64::max); assert!(big > 1e-2); for (a, b) in x.iter().flatten().zip(y.iter().flatten()) { assert!((a.0 - b.0).hypot(a.1 - b.1) < 1e-10 * (1. + big), "Weyl: {a:?} {b:?}"); } }
    /// Fast formulas against direct ones at real momenta and lines with regulator.
    #[test]
    fn same() { let mut n = 11; let mut v = || -> V4 { std::array::from_fn(|_| rnd(&mut n)) }; let c = |v: &V4| v.map(re); let sym = |a: V4, b: V4, e: V4| -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| a[i] * b[j] + b[i] * a[j] + e[i] * e[j])) }; let reg = Reg::gauss(1.3); let (g, f) = (|y: f64| 1. / reg.at(y)[0], |y: f64| 1. / (y * reg.at(y)[0]).sqrt()); let (gc, fc) = (|y: C| re(1. / reg.at(y.0)[0]), |y: C| re(1. / (y.0 * reg.at(y.0)[0]).sqrt()));
        let h = [sym(v(), v(), v()), sym(v(), v(), v())]; let hc: [M; 2] = std::array::from_fn(|i| std::array::from_fn(|j| c(&h[i][j]))); let l = [v(), v()]; let lc = [c(&l[0]), c(&l[1])]; let n2 = Legs2::new(h, l); let q = add(&l[0], &l[1]); let gb = [g(dot(&l[0], &l[0])), g(dot(&l[1], &l[1]))];
        let x = n2.scalar(&q, gb); for i in 0..4 { let e = 1e-6; let pt: V4 = std::array::from_fn(|j| if i == j { e } else { 0. }); let y = scalar(&c(&pt), &c(&add(&q, &pt)), &hc, &lc, &gc).0 / e; assert!((x[i] - y).abs() < 1e-4 * (1. + y.abs()), "scalar {i}: {} {y}", x[i]); }
        let mut fx = [O; 4]; fx[0][2] = 1.; fx[2][0] = -1.; let y = n2.vector(&fx, &field(&q), &[field(&l[0]), field(&l[1])], gb); for e in 0..4 { let z = vector(&fx.map(|r| c(&r)), &[Z; 4], &c(&q), &unit(e), &hc, &lc, &gc).0; assert!((y[e] - z).abs() < 1e-10 * (1. + z.abs()), "vector {e}: {} {z}", y[e]); }
        // quaternion (a0, a) - block a0 - i a s: the odd one in the lower left quarter, the conjugate in the upper right
        let p = v(); let q = add(&q, &p); let o = n2.weyl(&p, &q, &f, true); let m = dirac(&c(&p), &c(&q), &hc, &lc, &fc); let up = |m: &M, r: usize, k: usize| -> [f64; 4] { [m[r][k].0, -m[r][k + 1].1, -m[r][k + 1].0, -m[r][k].1] }; for (i, (a, b)) in o[0].iter().zip(up(&m, 2, 0)).enumerate() { assert!((a - b).abs() < 1e-10 * (1. + b.abs()), "Weyl {i}: {a} {b}"); } for (i, (a, b)) in qc(&o[1]).iter().zip(up(&m, 0, 2)).enumerate() { assert!((a - b).abs() < 1e-10 * (1. + b.abs()), "Weyl from below {i}: {a} {b}"); }
        // mass: -X G X with G = -i a f + m a^2 f^2 in each line, multiplier of m
        let q = add(&l[0], &l[1]); let yq = dot(&q, &q); // the other chirality is the same formula in reflected axes; in the sum over modes it equals the first
        let fl = |v: &V4| [v[0], v[1], v[2], -v[3]]; let other = Legs2::new(h.map(|m| { let m = m.map(|r| fl(&r)); [m[0], m[1], m[2], mul(&m[3], -1.)] }), [fl(&l[0]), fl(&l[1])]); let (x, y) = (n2.mass(&q, &f), other.mass(&fl(&q), &f)); let (a, b) = (0.5 * (x[0] + y[0]), 0.5 * (x[1] + y[1])); let two = |p: &V, q: &V, h: &[M; 2], l: &[V; 2]| -> [M; 2] { let v = |h: &M, a: &V, b: &V| slash(&sc(&at(h, &vv(a, b)), re(-0.25))); let mut y = [[Z; 4]; 4]; for i in 0..2 { let a = vv(p, &l[i]); let t = fc(d(&a, &a)); y = ma(&y, &ms(&m2(&v(&h[1 - i], &a, q), &v(&h[i], p, &a)), d(&a, &a) * t * t)); } [ms(&dirac(p, q, h, l, &fc), C(0., 1.)), y] };
        let back = [sc(&lc[1], re(-1.)), sc(&lc[0], re(-1.))]; let swap = [hc[1], hc[0]]; let (x, z) = (two(&c(&O), &c(&q), &hc, &lc), two(&c(&q), &c(&O), &swap, &back)); let (g0, gm) = (ms(&slash(&c(&q)), C(0., -f(yq))), yq * f(yq) * f(yq)); let t = |a: &M, b: &M, c: &M| { let m = m2(&m2(a, b), c); sum(|i| m[i][i]) * re(-0.25) }; let id = ms(&one(), re(gm));
        let want = t(&z[1], &g0, &x[0]) + t(&z[0], &g0, &x[1]) + t(&z[0], &id, &x[0]); let got = -(a * f(yq) - gm * b); assert!((want.0 - got).abs() < 1e-10 * (1. + got.abs()) && want.1.abs() < 1e-10, "mass: {got} {want:?}"); }
}
