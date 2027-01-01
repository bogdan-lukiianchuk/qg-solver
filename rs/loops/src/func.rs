//! Functions z = p^2 with Taylor series and divided differences: C(z), D(z) of the nodal set of the program and the quantities from them.
pub const J: usize = 10;
/// Taylor series: coefficients of t^k.
pub type Jet = [f64; J];
pub fn con(x: f64) -> Jet { let mut o = [0.; J]; o[0] = x; o }
pub fn var(x: f64) -> Jet { let mut o = con(x); o[1] = 1.; o }
pub fn add(a: &Jet, b: &Jet) -> Jet { std::array::from_fn(|i| a[i] + b[i]) }
pub fn mulk(a: &Jet, k: f64) -> Jet { a.map(|x| x * k) }
pub fn mul(a: &Jet, b: &Jet) -> Jet { let mut o = [0.; J]; for i in 0..J { for j in 0..J - i { o[i + j] += a[i] * b[j]; } } o }
pub fn div(a: &Jet, b: &Jet) -> Jet { let mut o = [0.; J]; for i in 0..J { let mut s = a[i]; for j in 0..i { s -= o[j] * b[i - j]; } o[i] = s / b[0]; } o }
pub fn sqrt(a: &Jet) -> Jet { let mut o = [0.; J]; o[0] = a[0].sqrt(); for i in 1..J { let mut s = a[i]; for j in 1..i { s -= o[j] * o[i - j]; } o[i] = s / (2. * o[0]); } o }
pub fn exp(a: &Jet) -> Jet { let mut o = [0.; J]; o[0] = a[0].exp(); for i in 1..J { o[i] = (1..=i).map(|j| j as f64 * a[j] * o[i - j]).sum::<f64>() / i as f64; } o }
pub fn ln(a: &Jet) -> Jet { let mut o = [0.; J]; o[0] = a[0].ln(); for i in 1..J { let mut s = i as f64 * a[i]; for j in 1..i { s -= j as f64 * o[j] * a[i - j]; } o[i] = s / (i as f64 * a[0]); } o }
/// Derivative; the last coefficient is lost.
pub fn der(a: &Jet) -> Jet { std::array::from_fn(|i| if i + 1 < J { (i + 1) as f64 * a[i + 1] } else { 0. }) }
/// Function: const + sum k_i sqrt(1 + ((x - t_i) / h)^2) + sum d_i / (1 + z / a_i) + b x, x = z / (z + l), and a local part (local): sum k_j sqrt(1 + ((v - v_j) / h_j)^2) + slope v, v = ln(1 + z / Z0), log = (v_j, h_j, k_j).
#[derive(Clone, Default)]
pub struct Fun { pub c: f64, pub knot: Vec<(f64, f64)>, pub pole: Vec<(f64, f64)>, pub b: f64, pub l: f64, pub h: f64, pub log: Vec<(f64, f64, f64)>, pub slope: f64, /** L of the axis v = ln((1 + z / Z0) / (1 + z / L)) of the local set; 0 - without the denominator */ pub far: f64 }
/// Scale of the local set: below it the step is in z, above in ln z.
pub(crate) const Z0: f64 = 0.002;
/// Axis of the local set.
fn axis(z: f64, far: f64) -> f64 { (z / Z0).ln_1p() - if far > 0. { (z / far).ln_1p() } else { 0. } }
impl Fun {
    pub fn constant(c: f64) -> Fun { Fun { c, l: 8., h: 0.05, ..Default::default() } }
    pub fn at(&self, z: f64) -> f64 { let x = z / (z + self.l); self.c + self.b * x + self.pole.iter().map(|(a, d)| d / (1. + z / a)).sum::<f64>() + self.knot.iter().map(|(t, k)| k * (1. + ((x - t) / self.h).powi(2)).sqrt()).sum::<f64>() + if self.log.is_empty() { 0. } else { let v = axis(z, self.far); self.slope * v + self.log.iter().map(|(t, h, k)| k * (1. + ((v - t) / h).powi(2)).sqrt()).sum::<f64>() } }
    pub fn jet(&self, z: &Jet) -> Jet {
        let x = div(z, &add(z, &con(self.l))); let mut o = add(&con(self.c), &mulk(&x, self.b)); for (a, d) in &self.pole { o = add(&o, &div(&con(*d), &add(&con(1.), &mulk(z, 1. / a)))); }
        for (t, k) in &self.knot { let y = mulk(&add(&x, &con(-t)), 1. / self.h); o = add(&o, &mulk(&sqrt(&add(&con(1.), &mul(&y, &y))), *k)); }
        if !self.log.is_empty() { let mut v = ln(&add(&con(1.), &mulk(z, 1. / Z0))); if self.far > 0. { v = add(&v, &mulk(&ln(&add(&con(1.), &mulk(z, 1. / self.far))), -1.)); } o = add(&o, &mulk(&v, self.slope)); for (t, h, k) in &self.log { let y = mulk(&add(&v, &con(-t)), 1. / h); o = add(&o, &mulk(&sqrt(&add(&con(1.), &mul(&y, &y))), *k)); } } o
    }
    /// Local set on nodes p (the first is zero): a constant, one function of width equal to the mean step in v for each inner node, and v. Unlike nodal, the value at a node hardly affects the function far from it.
    pub fn local(p: &[f64], y: &[f64]) -> Fun { Fun::wide(p, y, 2.) }
    pub fn wide(p: &[f64], y: &[f64], k: f64) -> Fun { Fun::engine(p, y, k, 0.) }
    /// Set of the descent engine with QG_NODAL=far,k,0.002: only on this axis the function between nodes is the same as in it.
    pub fn engine(p: &[f64], y: &[f64], k: f64, far: f64) -> Fun { Fun::engines(p, &[y], k, far).remove(0) }
    /// Several functions on the same nodes: one matrix, factorized once.
    pub fn engines(p: &[f64], ys: &[&[f64]], k: f64, far: f64) -> Vec<Fun> {
        let n = p.len(); assert!(ys.iter().all(|y| y.len() == n) && n > 2); let v: Vec<f64> = p.iter().map(|p| axis(p * p, far)).collect(); let h = |j: usize| 0.5 * k * (v[j + 1] - v[j - 1]); let a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| if j == 0 { 1. } else if j == n - 1 { v[i] } else { (1. + ((v[i] - v[j]) / h(j)).powi(2)).sqrt() }).collect()).collect();
        let lu = Lu::new(a.clone()); ys.iter().map(|y| { let x = refine(&a, &lu, y); Fun { c: x[0], slope: x[n - 1], log: (1..n - 1).map(|j| (v[j], h(j), x[j])).collect(), far, l: 8., h: 0.05, ..Default::default() } }).collect()
    }
    /// Nodal set of the program: p are nodes with zero in front, the first nodes after zero are taken by poles, the last by a linear function of x; v are the values at the nodes.
    pub fn nodal(p: &[f64], pole: &[f64], v: &[f64]) -> Fun {
        let (l, h, n) = (8., 0.05, p.len()); assert_eq!(v.len(), n); let t: Vec<f64> = p.iter().map(|p| p * p / (p * p + l)).collect(); let row = |i: usize, j: usize| if j == 0 { 1. } else if j <= pole.len() { 1. / (1. + p[i] * p[i] / pole[j - 1]) } else if j == n - 1 { t[i] / h } else { (1. + ((t[i] - t[j]) / h).powi(2)).sqrt() };
        let a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| row(i, j)).collect()).collect(); let x = refine(&a, &Lu::new(a.clone()), v);
        Fun { c: x[0], pole: pole.iter().zip(&x[1..]).map(|(a, x)| (*a, *x)).collect(), knot: (pole.len() + 1..n - 1).map(|j| (t[j], x[j])).collect(), b: x[n - 1] / h, l, h, ..Default::default() }
    }
    /// Distance to the nearest singular point, a rough lower bound: poles at -a and branch points x = t +- i h.
    #[cfg(test)]
    pub(crate) fn near(&self, z: f64) -> f64 { self.spots().iter().map(|(u, v)| (z - u).hypot(*v)).fold(self.open(z), f64::min) }
    /// The same without the singularities of the local set (spots).
    pub(crate) fn open(&self, z: f64) -> f64 { let a = self.pole.iter().map(|p| p.0).fold(self.l, f64::min); (z + a).min(if self.knot.is_empty() { f64::INFINITY } else { self.h * (z + self.l) * (z + self.l) / self.l * 0.8 }).min(if self.log.is_empty() { f64::INFINITY } else { z + Z0 }) }
    /// Branch points of the local set: real and imaginary parts.
    pub(crate) fn spots(&self) -> Vec<(f64, f64)> { let g = if self.far > 0. { 1. / self.far } else { 0. }; self.log.iter().map(|(t, h, _)| { let (x, y) = (t.exp() * h.cos(), t.exp() * h.sin()); let (a, b) = (1. / Z0 - g * x, -g * y); let q = a * a + b * b; (((x - 1.) * a + y * b) / q, (y * a - (x - 1.) * b) / q) }).collect() }
    /// Derivative at a point.
    pub fn slope_at(&self, z: f64) -> f64 { if !(self.knot.is_empty() && self.pole.is_empty() && self.b == 0.) { return self.jet(&var(z))[1]; } let v = axis(z, self.far); let dv = 1. / (z + Z0) - if self.far > 0. { 1. / (z + self.far) } else { 0. }; dv * (self.slope + self.log.iter().map(|(t, h, k)| { let y = (v - t) / h; k * y / h / (1. + y * y).sqrt() }).sum::<f64>()) }
}
/// Solution of a x = v with two refinements by the residual.
fn refine(a: &[Vec<f64>], lu: &Lu, v: &[f64]) -> Vec<f64> { let mut x = lu.solve(v.to_vec()); for _ in 0..2 { let r: Vec<f64> = a.iter().zip(v).map(|(a, v)| v - a.iter().zip(&x).map(|(a, x)| a * x).sum::<f64>()).collect(); for (x, d) in x.iter_mut().zip(lu.solve(r)) { *x += d; } } x }
/// Factorization with choice of the pivot element by column: rows with the factors below the diagonal and the permutations by steps.
struct Lu { a: Vec<Vec<f64>>, swap: Vec<usize> }
impl Lu {
    fn new(mut a: Vec<Vec<f64>>) -> Lu { let n = a.len(); let mut swap = vec![]; for k in 0..n { let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap(); a.swap(p, k); swap.push(p); let (u, w) = a.split_at_mut(k + 1); let u = &u[k][..]; for w in w { let f = w[k] / u[k]; w[k] = f; if f == 0. { continue; } for (w, u) in w[k + 1..].iter_mut().zip(&u[k + 1..]) { *w -= f * u; } } } Lu { a, swap } }
    fn solve(&self, mut b: Vec<f64>) -> Vec<f64> { let n = b.len(); for (k, p) in self.swap.iter().enumerate() { b.swap(*p, k); } for i in 1..n { let t: f64 = self.a[i][..i].iter().zip(&b).fold(b[i], |s, (a, b)| s - a * b); b[i] = t; } for k in (0..n).rev() { let t = self.a[k][k + 1..].iter().zip(&b[k + 1..]).fold(b[k], |s, (a, b)| s - a * b); b[k] = t / self.a[k][k]; } b }
}
pub fn solve(a: Vec<Vec<f64>>, b: Vec<f64>) -> Vec<f64> { Lu::new(a).solve(b) }
/// Divided difference of a series around m: f[x0, x1, ..] is the sum a_k h_{k - n + 1}(x - m), h are complete homogeneous symmetric polynomials.
fn series(a: &Jet, m: f64, x: &[f64]) -> f64 { let mut h = [0.; J]; h[0] = 1.; for x in x { for k in 1..J { h[k] += (x - m) * h[k - 1]; } } let n = x.len() - 1; (n..J).map(|k| a[k] * h[k - n]).sum() }
/// Regulator of one branch: K(z) = a w z + b F(z) z^2, rho = K(P) - K(z), P = z + reg e^{-z^2}, Y = 4 rho - 2 z rho'.
pub struct Reg<'a> { pub f: &'a Fun, pub w: f64, pub a: f64, pub b: f64, pub reg: f64 }
impl Reg<'_> {
    fn k(&self, z: &Jet) -> Jet { add(&mulk(z, self.a * self.w), &mulk(&mul(&self.f.jet(z), &mul(z, z)), self.b)) }
    /// Series of rho and Y around z.
    pub fn at(&self, z: f64) -> (Jet, Jet) { let t = var(z); let big = add(&t, &mulk(&exp(&mulk(&mul(&t, &t), -1.)), self.reg)); let kp = self.k(&big); let rho = add(&kp, &mulk(&self.k(&t), -1.)); let y = add(&mulk(&rho, 4.), &mulk(&mul(&t, &der(&rho)), -2.)); (rho, y) }
}
/// Series of the function at the centres of segments covering [0, top]: the value and differences at a point are taken from the nearest series. A segment has width 0.05 of the distance to the singularity (for the regulator not more than 0.05), so the series error is of order 0.05^J.
pub struct Series { pub edge: Vec<f64>, mid: Vec<(f64, f64, Jet)>, end: f64 }
impl Series {
    /// Ready series: starts of the segments, (middle, distance to the singularity, series), end.
    pub(crate) fn ready(edge: Vec<f64>, mid: Vec<(f64, f64, Jet)>, end: f64) -> Series { Series { edge, mid, end } }
    /// Value and two derivatives.
    pub fn three(&self, z: f64) -> [f64; 3] { let (m, _, a) = self.cell(z); let t = z - m; let (mut s, mut d, mut e) = (0., 0., 0.); for a in a.iter().rev() { e = e * t + 2. * d; d = d * t + s; s = s * t + a; } [s, d, e] }
    pub fn new(f: &Fun, top: f64, cap: f64, jet: impl Fn(f64) -> Jet) -> Series { let spots = f.spots(); let near = |z: f64| spots.iter().map(|(u, v)| (z - u).hypot(*v)).fold(f.open(z), f64::min); let (mut edge, mut mid, mut z) = (vec![], vec![], 0.); while z < top { let w = 0.05 * near(z).min(cap); edge.push(z); let m = z + 0.5 * w; mid.push((m, near(m).min(cap), jet(m))); z += w; } Series { edge, mid, end: z } }
    fn cell(&self, z: f64) -> &(f64, f64, Jet) { assert!(z <= self.end, "series built up to {}, needed at {z}", self.end); &self.mid[self.edge.partition_point(|e| *e <= z) - 1] }
    pub fn at(&self, z: f64) -> f64 { let (m, _, a) = self.cell(z); let t = z - m; a.iter().rev().fold(0., |s, a| s * t + a) }
    /// Value and derivative.
    pub fn two(&self, z: f64) -> (f64, f64) { let (m, _, a) = self.cell(z); let t = z - m; let (mut s, mut d) = (0., 0.); for a in a.iter().rev() { d = d * t + s; s = s * t + a; } (s, d) }
    /// f[x0, .., xn] at n <= 2; v are the values at the same points. Points closer than 0.06 of the distance to the singularity go by series, the others by the definition.
    pub fn dd(&self, x: &[f64], v: &[f64]) -> f64 {
        if x.len() == 1 { return v[0]; } let (mut i, mut k) = (0, 0); for j in 1..x.len() { if x[j] < x[i] { i = j; } if x[j] >= x[k] { k = j; } } let (m, n, a) = self.cell(0.5 * (x[i] + x[k])); if x[k] - x[i] < 0.06 * n { return series(a, *m, x); }
        if x.len() == 2 { return (v[1] - v[0]) / (x[1] - x[0]); } let cut = |j: usize| { let (a, b) = [(1, 2), (0, 2), (0, 1)][j]; self.dd(&[x[a], x[b]], &[v[a], v[b]]) }; (cut(i) - cut(k)) / (x[k] - x[i])
    }
    /// f[a, b] and f[a, b, a]; fa, fb are values and derivatives at a and b.
    pub fn pair(&self, a: f64, b: f64, fa: (f64, f64), fb: (f64, f64)) -> (f64, f64) { let (m, n, s) = self.cell(0.5 * (a + b)); if (a - b).abs() < 0.05 * n { return (series(s, *m, &[a, b]), series(s, *m, &[a, b, a])); } let d = (fb.0 - fa.0) / (b - a); (d, (d - fa.1) / (b - a)) }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn some() -> Fun { let p: Vec<f64> = [0., 0.05, 0.2, 0.5, 0.9, 1.3, 2., 3., 5., 9.].to_vec(); Fun::nodal(&p, &[0.01, 0.1], &p.iter().map(|p| 1. / (1. + p) + 0.3 * (2. * p).sin()).collect::<Vec<_>>()) }
    #[test]
    fn nodal() { let p = [0., 0.05, 0.2, 0.5, 0.9, 1.3, 2., 3., 5., 9.]; let f = some(); for p in p { assert!((f.at(p * p) - (1. / (1. + p) + 0.3 * (2. * p).sin())).abs() < 1e-11); let j = f.jet(&var(p * p)); assert!((j[0] - f.at(p * p)).abs() < 1e-11); } }
    /// Local set: a function with a logarithm at -0.007 between the nodes, the series against the function itself, the distance to the singularity is not overestimated (a series with the step of Series converges), node 0.1 is not seen at p = 3.
    #[test]
    fn local() {
        let p: Vec<f64> = std::iter::once(0.).chain((0..60).map(|i| 0.01 * 1.13f64.powi(i))).collect(); let g = |p: f64| (p * p + 0.007).ln() / (1. + p * p); let y: Vec<f64> = p.iter().map(|p| g(*p)).collect(); let f = Fun::local(&p, &y); for q in [0.013, 0.05, 0.11, 0.37, 1.02, 2.9, 7.3] { assert!((f.at(q * q) - g(q)).abs() < 2e-4, "{q}: {} {}", f.at(q * q), g(q)); }
        let t = Series::new(&f, 100., f64::INFINITY, |z| f.jet(&var(z))); for z in [1e-5, 0.003, 0.04, 0.9, 7., 60.] { let h = 1e-3 * z; assert!((t.at(z) - f.at(z)).abs() < 1e-10); assert!((t.two(z).1 / ((f.at(z + h) - f.at(z - h)) / (2. * h)) - 1.).abs() < 1e-4); }
        let mut y1 = y.clone(); let i = p.iter().position(|p| *p > 0.1).unwrap(); y1[i] += 1.; let d = Fun::local(&p, &y1); assert!((d.at(9.) - f.at(9.)).abs() < 1e-6, "{}", d.at(9.) - f.at(9.));
    }
    /// Series against finite differences; the series and the definition give the same at the closeness boundary.
    #[test]
    fn differences() {
        let f = some(); let t = Series::new(&f, 30., f64::INFINITY, |z| f.jet(&var(z))); for z in [0.3, 1.1, 4.] { let h = 1e-4; let j = f.jet(&var(z)); assert!((t.at(z) - f.at(z)).abs() < 1e-12 && (t.two(z).1 - j[1]).abs() < 1e-10); assert!((j[1] - (f.at(z + h) - f.at(z - h)) / (2. * h)).abs() < 1e-6); assert!((2. * j[2] - (f.at(z + h) + f.at(z - h) - 2. * f.at(z)) / (h * h)).abs() < 1e-5);
            for x in [vec![z, z + 0.059 * f.near(z)], vec![z, z + 0.03 * f.near(z), z + 0.059 * f.near(z)], vec![z, z + 0.058 * f.near(z), z]] { let v: Vec<f64> = x.iter().map(|z| f.at(*z)).collect(); let s = t.dd(&x, &v); let direct = if x.len() == 2 { (v[1] - v[0]) / (x[1] - x[0]) } else if x[0] == x[2] { ((v[1] - v[0]) / (x[1] - x[0]) - j[1]) / (x[1] - x[0]) } else { ((v[2] - v[1]) / (x[2] - x[1]) - (v[1] - v[0]) / (x[1] - x[0])) / (x[2] - x[0]) }; assert!((s - direct).abs() < 1e-7 * (1. + s.abs()), "{z} {s} {direct}"); } }
    }
    /// The derivative slope_at is the same as that of the series; engines are the same functions as engine one at a time.
    #[test]
    fn slope_and_pair() { let p: Vec<f64> = (0..50).map(|i| (0.15 * ((0.16 * i as f64).exp() - 1.)).sqrt()).collect(); let y: Vec<f64> = p.iter().map(|p| 1. / (1. + p) + 0.1 * (3. * p).sin()).collect(); let u: Vec<f64> = y.iter().map(|y| y * y).collect(); let f = Fun::engines(&p, &[&y, &u], 2., 8.); let g = Fun::engine(&p, &u, 2., 8.); let t = Series::new(&g, 40., f64::INFINITY, |z| g.jet(&var(z))); for z in [0., 0.01, 0.7, 9., 33.] { assert_eq!(f[1].at(z), g.at(z)); let j = g.jet(&var(z)); assert!((g.slope_at(z) - j[1]).abs() < 1e-10 * (1. + j[1].abs())); let v = t.three(z); assert!((v[0] - j[0]).abs() < 1e-11 && (v[1] - j[1]).abs() < 1e-9 * (1. + j[1].abs()) && (v[2] - 2. * j[2]).abs() < 1e-6 * (1. + j[2].abs()), "{z}: {v:?} {j:?}"); } }
    #[test]
    fn regulator() {
        let f = some(); let r = Reg { f: &f, w: 0.7, a: 0.5, b: 0.5, reg: 2. }; let k = |z: f64| 0.35 * z + 0.5 * f.at(z) * z * z; let rho = |z: f64| k(z + 2. * (-z * z).exp()) - k(z);
        for z in [0.4, 1.3, 2.2] { let (a, y) = r.at(z); let h = 1e-4; assert!((a[0] - rho(z)).abs() < 1e-12); assert!((y[0] - 4. * rho(z) + 2. * z * (rho(z + h) - rho(z - h)) / (2. * h)).abs() < 1e-6);
            let t = Series::new(&f, 6., 1., |z| r.at(z).0); let ser = |z: f64| t.two(z); let n = f.near(z).min(1.); for w in [0.02, 0.049, 0.051] { let b = z + w * n; let (p, u, v) = (t.pair(z, b, ser(z), ser(b)), r.at(z).0, r.at(b).0); let d = (v[0] - u[0]) / (b - z); assert!((p.0 - d).abs() < 1e-9 && (p.1 - (d - u[1]) / (b - z)).abs() < 1e-6, "{p:?}"); } }
    }
}
