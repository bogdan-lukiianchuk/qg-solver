//! Functions of -nabla^2: jets (Taylor series up to z^3), basis for C(z), D(z), regulator and stable divided differences.
pub type J = [f64; 4];
pub fn var(z: f64) -> J { [z, 1., 0., 0.] }
pub fn cst(c: f64) -> J { [c, 0., 0., 0.] }
pub fn add(a: &J, k: f64, b: &J) -> J { std::array::from_fn(|i| a[i] + k * b[i]) }
pub fn sc(k: f64, a: &J) -> J { a.map(|x| k * x) }
pub fn mul(a: &J, b: &J) -> J { let mut o = [0.; 4]; for i in 0..4 { for j in 0..4 - i { o[i + j] += a[i] * b[j]; } } o }
pub fn div(a: &J, b: &J) -> J { let mut o = [0.; 4]; for i in 0..4 { let mut v = a[i]; for j in 0..i { v -= o[j] * b[i - j]; } o[i] = v / b[0]; } o }
pub fn der(a: &J) -> J { [a[1], 2. * a[2], 3. * a[3], 0.] }
pub fn exp(a: &J) -> J { let mut o = [a[0].exp(), 0., 0., 0.]; for i in 1..4 { o[i] = (1..=i).map(|k| k as f64 * a[k] * o[i - k]).sum::<f64>() / i as f64; } o }
pub fn ln(a: &J) -> J { let mut o = [a[0].ln(), 0., 0., 0.]; for i in 1..4 { o[i] = (a[i] - (1..i).map(|k| k as f64 * o[k] * a[i - k]).sum::<f64>() / i as f64) / a[0]; } o }
/// Regulator P = z + E, E = a e^{-z^2} at z < cut and 0 further. The cutoff is needed because of the pole of C(z): C(P) P^2 - C(z) z^2 gives near the pole a peak of width sqrt(E),
/// which the grid does not resolve; its contribution is of order e^{-z^2/2}, and the cutoff at cut = 5.7 changes E by less than 2e-14. Returns E and dP = dP/dln k at constant p^2.
#[derive(Clone, Copy, Debug)]
pub struct Reg { pub a: f64, pub cut: f64 }
impl Reg {
    pub fn at(&self, z: f64) -> (J, J) {
        if z > self.cut { return (cst(0.), cst(0.)); }
        let v = var(z);
        let z2 = mul(&v, &v);
        let r = sc(self.a, &exp(&sc(-1., &z2)));
        let dp = mul(&sc(2., &r), &add(&cst(1.), 2., &z2));
        (r, dp)
    }
    /// (P, dP).
    pub fn full(&self, z: f64) -> (J, J) { let (e, dp) = self.at(z); (add(&var(z), 1., &e), dp) }
}
/// Basis phi_j = T_j(2 s - 1), s = ln(1 + z/z0) / ln(1 + zm/z0); n = 1 - function-number.
#[derive(Clone, Copy, Debug)]
pub struct Basis { pub n: usize, pub z0: f64, pub zm: f64 }
impl Basis {
    /// phi_j(y) and phi_j'(y) from the jet of y; beyond zm the function is continued by a constant.
    pub fn at(&self, y: &J) -> Vec<(J, J)> {
        let top = cst(self.zm);
        let y = if y[0] > self.zm * (1. + 1e-12) { &top } else { y };
        let l = (1. + self.zm / self.z0).ln();
        let u = add(&cst(1.), 1. / self.z0, y);
        let x = add(&cst(-1.), 2. / l, &ln(&u));
        let dx = if std::ptr::eq(y, &top) { cst(0.) } else { div(&cst(2. / l / self.z0), &u) };
        let (mut t0, mut t1, mut d0, mut d1) = (cst(1.), x, cst(0.), cst(1.));
        let mut o = vec![(t0, cst(0.))];
        for _ in 1..self.n {
            o.push((t1, mul(&d1, &dx)));
            let t2 = add(&sc(2., &mul(&x, &t1)), -1., &t0);
            let d2 = add(&add(&sc(2., &t1), 2., &mul(&x, &d1)), -1., &d0);
            (t0, t1, d0, d1) = (t1, t2, d1, d2);
        }
        o
    }
    pub fn val(&self, c: &[f64], z: f64) -> f64 { self.at(&cst(z)).iter().zip(c).map(|(f, c)| c * f.0[0]).sum() }
    /// Chebyshev - Lobatto nodes in s: the first z = 0, the last zm.
    pub fn nodes(&self) -> Vec<f64> { let l = (1. + self.zm / self.z0).ln(); (0..self.n).map(|i| { let s = 0.5 * (1. - (std::f64::consts::PI * i as f64 / (self.n as f64 - 1.)).cos()); if i == 0 { 0. } else { self.z0 * ((s * l).exp() - 1.) } }).collect() }
    /// Coefficients from the function values at the nodes.
    pub fn fit(&self, f: &dyn Fn(f64) -> f64) -> Vec<f64> {
        if self.n == 1 { return vec![f(0.)]; }
        let z = self.nodes();
        let mut a: Vec<Vec<f64>> = z.iter().map(|&z| self.at(&cst(z)).iter().map(|f| f.0[0]).collect()).collect();
        let mut y: Vec<f64> = z.iter().map(|&z| f(z)).collect();
        solve(&mut a, &mut y);
        y
    }
}
/// Solution of a linear system with pivoting, the answer in y.
pub fn solve(a: &mut [Vec<f64>], y: &mut [f64]) {
    let n = y.len();
    for i in 0..n {
        let p = (i..n).max_by(|&s, &t| a[s][i].abs().total_cmp(&a[t][i].abs())).unwrap();
        a.swap(i, p);
        y.swap(i, p);
        for s in 0..n { if s != i { let f = a[s][i] / a[i][i]; if f != 0. { for j in i..n { a[s][j] -= f * a[i][j]; } y[s] -= f * y[i]; } } }
    }
    for i in 0..n { y[i] /= a[i][i]; }
}
/// Set of smooth functions from which the matrices are assembled: z, E = P - z, dP, then phi_j(z), phi_j(P) - phi_j(z), phi_j'(z), phi_j'(P) - phi_j'(z).
/// The differences are stored explicitly: near the pole of C(z) subtraction of close numbers of order C^n would eat up the small factor e^{-z^2}.
#[derive(Clone, Copy, Debug)]
pub struct Set { pub reg: Reg, pub bas: Basis, /** rate of dimensionful w: 2 - fixed point */ pub gw: f64, /** the basis stores not C but 1/C: a pole of C at z > 0 is then an ordinary zero */ pub inv: bool }
impl Set {
    pub fn at(&self, z: f64) -> Vec<J> {
        let (e, dp) = self.reg.at(z);
        let v = var(z);
        let mut o = vec![v, e, dp];
        let a = self.bas.at(&v);
        let n = a.len();
        let (mut d, mut d1) = (vec![cst(0.); n], vec![cst(0.); n]);
        if e[0].abs() > 1e-2 {
            for (j, (f, g)) in self.bas.at(&add(&v, 1., &e)).iter().zip(&a).enumerate() { d[j] = add(&f.0, -1., &g.0); d1[j] = add(&f.1, -1., &g.1); }
        } else if e[0].abs() > 1e-100 {
            // f(z + E) - f(z) = E int f'(z + t E) dt, two Gauss points; derivative with respect to the argument = (d/dz) / (dy/dz)
            let ts: &[(f64, f64)] = if e[0].abs() > 1e-8 { &[(0.211324865405187118, 0.5), (0.788675134594812882, 0.5)] } else { &[(0.5, 1.)] };
            for (t, w) in ts { for (j, f) in self.bas.at(&add(&v, *t, &e)).iter().enumerate() { let g = f.1; d[j] = add(&d[j], *w, &g); d1[j] = add(&d1[j], *w, &div(&der(&g), &der(&add(&v, *t, &e)))); } }
            for j in 0..n { d[j] = mul(&e, &d[j]); d1[j] = mul(&e, &d1[j]); }
        }
        o.extend(a.iter().map(|f| f.0));
        o.extend(d);
        o.extend(a.iter().map(|f| f.1));
        o.extend(d1);
        o
    }
}
/// A quantity at z and its small difference between P and z.
#[derive(Clone, Copy)]
pub struct Pair { pub v: D6, pub d: D6 }
impl Pair {
    pub fn p(&self) -> D6 { dl(1., &self.v, 1., &self.d) }
    pub fn mul(&self, o: &Pair) -> Pair { Pair { v: dm(&self.v, &o.v), d: dl(1., &dm(&self.d, &o.p()), 1., &dm(&self.v, &o.d)) } }
    pub fn lin(&self, k: f64, l: f64, o: &Pair) -> Pair { Pair { v: dl(k, &self.v, l, &o.v), d: dl(k, &self.d, l, &o.d) } }
    pub fn inv(&self) -> Pair { let v = di(&self.v); Pair { v, d: dl(-1., &dm(&self.d, &dm(&v, &di(&self.p()))), 0., &v) } }
}
/// Function at three points: f(a), f(b), f(c), f[a,b], f[b,c], f[a,b,c]. Product and reciprocal - by the Leibniz rule, so poles do not interfere.
pub type D6 = [f64; 6];
#[inline(always)]
pub fn dm(f: &D6, g: &D6) -> D6 { [f[0] * g[0], f[1] * g[1], f[2] * g[2], f[0] * g[3] + f[3] * g[1], f[1] * g[4] + f[4] * g[2], f[0] * g[5] + f[3] * g[4] + f[5] * g[2]] }
#[inline(always)]
pub fn dl(k: f64, f: &D6, l: f64, g: &D6) -> D6 { let mut o = [0.; 6]; for i in 0..6 { o[i] = k * f[i] + l * g[i]; } o }
pub fn di(g: &D6) -> D6 { let h = [1. / g[0], 1. / g[1], 1. / g[2]]; let bc = -g[4] * h[1] * h[2]; [h[0], h[1], h[2], -g[3] * h[0] * h[1], bc, -(g[3] * bc + g[5] * h[2]) * h[0]] }
const G5: [(f64, f64); 5] = [(0.046910077030668, 0.118463442528094545), (0.230765344947158454, 0.239314335249683234), (0.5, 0.284444444444444444), (0.769234655052841546, 0.239314335249683234), (0.953089922969332, 0.118463442528094545)];
pub const NEAR: f64 = 0.12;
/// f[a, b] for all functions of the set.
pub fn dd2(ev: &dyn Fn(f64) -> Vec<J>, a: f64, b: f64, fa: &[J], fb: &[J]) -> Vec<f64> {
    if a == b { return fa.iter().map(|x| x[1]).collect(); }
    if (a - b).abs() > NEAR { return fa.iter().zip(fb).map(|(x, y)| (x[0] - y[0]) / (a - b)).collect(); }
    let mut o = vec![0.; fa.len()];
    for (t, w) in G5 { for (o, x) in o.iter_mut().zip(ev(a + t * (b - a))) { *o += w * x[1]; } }
    o
}
/// f[a, b, c].
pub fn dd3(ev: &dyn Fn(f64) -> Vec<J>, z: [f64; 3], f: [&[J]; 3]) -> Vec<f64> {
    let mut i = [0, 1, 2];
    i.sort_by(|&a, &b| z[a].total_cmp(&z[b]));
    let (a, b, c) = (z[i[0]], z[i[1]], z[i[2]]);
    if a == c { return f[0].iter().map(|x| x[2]).collect(); }
    if c - a > NEAR { let (x, y) = (dd2(ev, a, b, f[i[0]], f[i[1]]), dd2(ev, b, c, f[i[1]], f[i[2]])); return x.iter().zip(&y).map(|(x, y)| (y - x) / (c - a)).collect(); }
    let mut o = vec![0.; f[0].len()];
    for (t, w) in G5 { for (s, v) in G5 { for (o, x) in o.iter_mut().zip(ev(a + t * (b - a) + t * s * (c - b))) { *o += w * v * t * 2. * x[2]; } } }
    o
}
/// Functions of the set on each set of classes from the list; unneeded ones (want = false) are zeros.
pub fn table(ev: &dyn Fn(f64) -> Vec<J>, z: &[f64], list: &[Vec<usize>], want: &dyn Fn(&[usize]) -> bool) -> Vec<Vec<D6>> {
    let f: Vec<Vec<J>> = z.iter().map(|&z| ev(z)).collect();
    let mut pairs: Vec<((usize, usize), Vec<f64>)> = vec![];
    let mut pair = |a: usize, b: usize| -> Vec<f64> { if let Some(p) = pairs.iter().find(|p| p.0 == (a, b)) { return p.1.clone(); } let v = dd2(ev, z[a], z[b], &f[a], &f[b]); pairs.push(((a, b), v.clone())); v };
    list.iter().map(|c| {
        if !want(c) { return vec![]; }
        let n = f[0].len();
        match c.len() {
            1 => (0..n).map(|i| { let x = f[c[0]][i][0]; [x, x, x, 0., 0., 0.] }).collect(),
            2 => { let p = pair(c[0], c[1]); (0..n).map(|i| { let (x, y) = (f[c[0]][i][0], f[c[1]][i][0]); [x, y, y, p[i], 0., 0.] }).collect() }
            _ => { let (p, q) = (pair(c[0], c[1]), pair(c[1], c[2])); let t = dd3(ev, [z[c[0]], z[c[1]], z[c[2]]], [&f[c[0]], &f[c[1]], &f[c[2]]]); (0..n).map(|i| [f[c[0]][i][0], f[c[1]][i][0], f[c[2]][i][0], p[i], q[i], t[i]]).collect() }
        }
    }).collect()
}
/// Value of the needed difference of a set of len classes.
pub fn pick(f: &D6, len: usize) -> f64 { f[[0, 3, 5][len - 1]] }
#[cfg(test)]
mod tests {
    use super::*;
    /// Jets against finite differences, differences against the direct formula at the switching boundary.
    #[test]
    fn jets() {
        let s = Set { reg: Reg { a: 2., cut: 9. }, bas: Basis { n: 6, z0: 1., zm: 60. }, gw: 2., inv: false };
        for z in [0.3, 1.7, 20.] { let h = 1e-4; let (a, b, c) = (s.at(z - h), s.at(z), s.at(z + h)); for i in 0..b.len() {
            assert!(((c[i][0] - a[i][0]) / 2. / h - b[i][1]).abs() < 1e-5 * (1. + z * z * z), "{i} {z}");
            assert!(((c[i][1] - a[i][1]) / 2. / h - 2. * b[i][2]).abs() < 1e-4 * (1. + z * z * z), "{i} {z}");
            if i < 3 + 3 * 6 { assert!(((c[i][2] - a[i][2]) / 2. / h - 3. * b[i][3]).abs() < 1e-3 * (1. + z * z * z), "{i} {z}"); } } }
        let ev = |z: f64| s.at(z);
        for (a, b, c) in [(0.4, 0.45, 0.5), (0.4, 0.4, 0.51), (1.2, 1.25, 1.23), (0.8, 0.9, 0.9)] {
            let f = [a, b, c].map(|z| s.at(z));
            let x = dd3(&ev, [a, b, c], [&f[0], &f[1], &f[2]]);
            // four-point reference: an integral over a segment of a derivative in one argument is impossible, we take a high-order Taylor series through a shift: f[a,b,c] = (f[a,b] - f[b,c]) / (a - c) in tripled precision of the differences
            let (p, q) = (dd2(&ev, a, b, &f[0], &f[1]), dd2(&ev, b, c, &f[1], &f[2]));
            for i in 0..x.len() { let y = (p[i] - q[i]) / (a - c); assert!((x[i] - y).abs() < 1e-9 * (1. + y.abs()), "{a} {b} {c} {i}: {} {y}", x[i]); }
        }
        let (a, b) = (0.7, 0.7 + 0.119);
        let (fa, fb) = (s.at(a), s.at(b));
        for (i, x) in dd2(&ev, a, b, &fa, &fb).iter().enumerate() { let y = (fa[i][0] - fb[i][0]) / (a - b); assert!((x - y).abs() < 1e-11 * (1. + y.abs()), "{i} {x} {y}"); }
    }
    /// Explicit differences phi(P) - phi(z) are continuous across the boundaries between computation methods and equal direct subtraction.
    #[test]
    fn differences() {
        let s = Set { reg: Reg { a: 2., cut: 9. }, bas: Basis { n: 8, z0: 3., zm: 60. }, gw: 2., inv: false };
        for z in [1.0, 2.25, 2.35, 3.] { let x = s.at(z); let (a, b) = (s.bas.at(&var(z)), s.bas.at(&add(&var(z), 1., &s.reg.at(z).0)));
            for j in 0..8 { for l in 0..3 { for (at, u) in [(3 + 8 + j, b[j].0[l] - a[j].0[l]), (3 + 24 + j, b[j].1[l] - a[j].1[l])] { assert!((x[at][l] - u).abs() < 1e-9, "{z} {j} {l} {:e} {u:e}", x[at][l]); } } } }
        let (x, y) = (s.at(4.2915), s.at(4.2925));
        for j in 1..8 { for at in [11, 27] { let r = x[at + j][0] / x[1][0] - y[at + j][0] / y[1][0]; assert!(r.abs() < 1e-3 * (x[at + j][0] / x[1][0]).abs() + 1e-3, "{j} {at}"); } }
    }
    /// Rules for the product and the reciprocal against direct differences.
    #[test]
    fn algebra() {
        let ev = |z: f64| { let (a, b) = ([2. + z, 1., 0., 0.], exp(&sc(-0.7, &var(z)))); vec![a, b, mul(&a, &b), div(&cst(1.), &a)] };
        let l = vec![vec![0], vec![0, 1], vec![1, 2], vec![0, 1, 2], vec![0, 0, 1], vec![2, 1, 2], vec![0, 0, 0]];
        for (t, c) in table(&ev, &[0.4, 1.9, 1.95], &l, &|_| true).iter().zip(&l) { let k = c.len(); assert!((pick(&dm(&t[0], &t[1]), k) - pick(&t[2], k)).abs() < 1e-12, "{c:?}"); assert!((pick(&di(&t[0]), k) - pick(&t[3], k)).abs() < 1e-12, "{c:?} {} {}", pick(&di(&t[0]), k), pick(&t[3], k)); }
    }
}
