//! Functions C(z), D(z): values at nodes, between them Chebyshev polynomials in v = ln(1 + z / z0); beyond the last node - a second-degree polynomial in 1 / z.
use gamma2::func::J;
/// Pair of jets [C, D] at z (Taylor series up to z^3).
pub type Pair<'a> = &'a (dyn Fn(f64) -> [J; 2] + Sync);
/// Chebyshev polynomials in x(v), v = ln(1 + z / z0), from 0 to z = zm; the nodes are Lobatto; beyond zm - a polynomial in 1 / z through the values at zm, 0.8 zm and 0.64 zm: at eta_h > 2 the tail -w / z cancels the linear growth of kappa, and a straight line in v is not enough, while the derivatives at the edge are noisy as n^4 and stronger. (A set of sqrt(1 + ((v - v_j) / h)^2) did not work: for the saw over the nodes the derivative at the nodes is zero, and at eta_h = 0 the equation -2 z C' does not hold it.)
#[derive(Clone)]
pub struct Basis { pub z: Vec<f64>, z0: f64, len: f64, /** clustering of nodes at z = 2 (0 - none): v = ln(1 + z / z0) + bend (th((z - 2) / 1.5) - th(-4/3)) */ pub bend: f64, /** inverse matrix of the set at the nodes */ inv: Vec<Vec<f64>>, /** continuation beyond the last node f = q0 + q1 / z + q2 / z^2: these q for each polynomial of the set */ past: Vec<[f64; 3]> }
fn invert(mut a: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    let n = a.len(); for (i, r) in a.iter_mut().enumerate() { r.extend((0..n).map(|j| (i == j) as u8 as f64)); }
    for i in 0..n { let p = (i..n).max_by(|&s, &t| a[s][i].abs().total_cmp(&a[t][i].abs())).unwrap(); a.swap(i, p); let d = a[i][i]; for x in &mut a[i] { *x /= d; } let row = a[i].clone(); for (s, r) in a.iter_mut().enumerate() { if s != i { let f = r[i]; for (x, y) in r.iter_mut().zip(&row) { *x -= f * y; } } } }
    a.into_iter().map(|r| r[n..].to_vec()).collect()
}
/// External momenta near zero at which L(0) and L'(0) are taken.
pub const LOW: usize = 6;
impl Basis {
    /// External z of the <hh> equations: LOW points up to top and the nodes above 0.7 top; the second number is how many nodes are skipped.
    pub fn outer(&self, top: f64) -> (Vec<f64>, usize) { let low = self.z.iter().filter(|z| **z < 0.7 * top).count(); ((0..LOW).map(|i| 0.5 * top * (1. - (std::f64::consts::PI * (i as f64 + 0.5) / LOW as f64).cos())).chain(self.z[low..].iter().copied()).collect(), low) }
    pub fn new(n: usize, z0: f64, zm: f64) -> Basis { Basis::bent(n, z0, zm, 0.) }
    pub fn bent(n: usize, z0: f64, zm: f64, bend: f64) -> Basis {
        let more = |z: f64| if bend == 0. { 0. } else { bend * Basis::swell(z)[0] }; let len = (zm / z0).ln_1p() + more(zm); let z: Vec<f64> = (0..n).map(|i| if i == 0 { 0. } else { let v = 0.5 * len * (1. - (std::f64::consts::PI * i as f64 / (n - 1) as f64).cos()); if bend == 0. { z0 * v.exp_m1() } else if i == n - 1 { zm } else { let (mut a, mut b) = (0., zm); for _ in 0..200 { let c = 0.5 * (a + b); if c <= a || c >= b { break; } if (c / z0).ln_1p() + more(c) < v { a = c } else { b = c } } 0.5 * (a + b) } }).collect(); let mut b = Basis { inv: vec![vec![0.; n]; n], z, z0, len, bend, past: vec![] };
        let at = [1., 0.8, 0.64].map(|f| f * zm); let t = at.map(|z| b.raw(z)); b.past = (0..n).map(|j| { let q = crate::sys::taylor(&at.map(|z| zm / z), &t.each_ref().map(|t| t[j][0])); [q[0], q[1] * zm, q[2] * zm * zm] }).collect();
        b.inv = invert(b.z.iter().map(|z| b.raw(*z).iter().map(|f| f[0]).collect()).collect()); b
    }
    /// th((z - 2) / 1.5) - th(-4/3) as a jet.
    fn swell(z: f64) -> J { let s = 1. / 1.5; let t = ((z - 2.) * s).tanh(); let c = 1. - t * t; [t + (2. * s).tanh(), c * s, -t * c * s * s, c * (3. * t * t - 1.) / 3. * s * s * s] }
    /// Node closest to momentum p.
    pub fn near(&self, p: f64) -> usize { (0..self.z.len()).min_by(|&i, &j| (self.z[i].sqrt() - p).abs().total_cmp(&(self.z[j].sqrt() - p).abs())).unwrap() }
    /// Jets of the set functions themselves and the translation of a row over them into a row over the values at the nodes.
    pub fn raw(&self, z: f64) -> Vec<J> {
        let n = self.inv.len(); let u = 1. / (z + self.z0); let k = 2. / self.len; let mut x: J = [k * (z / self.z0).ln_1p() - 1., k * u, -0.5 * k * u * u, k * u * u * u / 3.]; if self.bend != 0. { for (x, s) in x.iter_mut().zip(Basis::swell(z)) { *x += k * self.bend * s; } } if x[0] > 1. && !self.past.is_empty() { let u = 1. / z; let (a, b) = ([u, -u * u, u.powi(3), -u.powi(4)], [u * u, -2. * u.powi(3), 3. * u.powi(4), -4. * u.powi(5)]); return self.past.iter().map(|q| std::array::from_fn(|i| if i == 0 { q[0] } else { 0. } + q[1] * a[i] + q[2] * b[i])).collect(); }
        let mut o: Vec<J> = vec![[1., 0., 0., 0.], x]; for j in 2..n { let (a, b) = (o[j - 1], o[j - 2]); let mut c = [0.; 4]; for i in 0..4 { for l in 0..=i { c[i] += 2. * x[l] * a[i - l]; } c[i] -= b[i]; } o.push(c); } o
    }
    /// Values only, the same to the bit as raw: four times cheaper.
    pub fn flat(&self, z: f64) -> Vec<f64> {
        let n = self.inv.len(); let k = 2. / self.len; let mut x = k * (z / self.z0).ln_1p() - 1.; if self.bend != 0. { x += k * self.bend * Basis::swell(z)[0]; } if x > 1. && !self.past.is_empty() { let u = 1. / z; return self.past.iter().map(|q| q[0] + q[1] * u + q[2] * (u * u)).collect(); }
        let mut o = Vec::with_capacity(n + 1); o.extend([1., x]); for j in 2..n { o.push(2. * x * o[j - 1] - o[j - 2]); } o
    }
    pub fn turn(&self, r: &[f64]) -> Vec<f64> { let mut o = vec![0.; r.len()]; for (r, m) in r.iter().zip(&self.inv) { for (o, m) in o.iter_mut().zip(m) { *o += r * m; } } o }
    /// Values and first derivatives of two functions in one pass - for the denominators.
    pub fn two(&self, c: &[f64], d: &[f64], z: f64) -> [[f64; 2]; 2] {
        let k = 2. / self.len; let (mut x, mut dx) = (k * (z / self.z0).ln_1p() - 1., k / (z + self.z0)); if self.bend != 0. { let s = Basis::swell(z); x += k * self.bend * s[0]; dx += k * self.bend * s[1]; } let mut o = [[c[0], 0.], [d[0], 0.]]; if x > 1. { let u = 1. / z; let mut q = [[0.; 3]; 2]; for (p, (c, d)) in self.past.iter().zip(c.iter().zip(d)) { for i in 0..3 { q[0][i] += c * p[i]; q[1][i] += d * p[i]; } } return q.map(|q| [q[0] + u * (q[1] + u * q[2]), -u * u * (q[1] + 2. * u * q[2])]); } else {
            let (mut t0, mut t1, mut u0, mut u1) = (1., x, 0., 1.); for j in 1..c.len() { for (o, c) in o.iter_mut().zip([c[j], d[j]]) { o[0] += c * t1; o[1] += c * u1; } let (t, u) = (2. * x * t1 - t0, 2. * t1 + 2. * x * u1 - u0); t0 = t1; t1 = t; u0 = u1; u1 = u; } } for o in &mut o { o[1] *= dx; } o
    }
    /// (value, derivative) of functions equal to one at one node and zero at the others.
    pub fn card(&self, z: f64) -> Vec<[f64; 2]> { let r = self.raw(z); let [a, b] = [0, 1].map(|i| self.turn(&r.iter().map(|r| r[i]).collect::<Vec<_>>())); a.into_iter().zip(b).map(|(a, b)| [a, b]).collect() }
    pub fn coef(&self, y: &[f64]) -> Vec<f64> { self.inv.iter().map(|r| r.iter().zip(y).map(|(a, b)| a * b).sum()).collect() }
    pub fn jet(&self, c: &[f64], z: f64) -> J { let mut o = [0.; 4]; for (f, c) in self.raw(z).iter().zip(c) { for i in 0..4 { o[i] += c * f[i]; } } o }
}
/// Known point (engine .st file): w, C and D by its own set; matter eta from .st.eta.
#[derive(Clone)]
pub struct Point { /** number in the list of known points: the solution reads back by it */ pub id: usize, pub a: f64, /** fractions of the regulator shapes (higgs::reg) */ pub mix: [f64; 3], /** graviton regulator (Reg::own) */ pub own: [f64; 4], /** metric form g = (1 + s h)^(1/s) */ pub s: f64, /** 1 - the mass m comes entirely from the term u sqrt g and stands in the vertices, 0 - only in the propagator; at s = 0 there is no difference */ pub vol: f64, pub w: f64, pub c: loops::func::Fun, pub d: loops::func::Fun, pub eta: higgs::Eta, pub top: f64 }
impl Point {
    pub fn read(file: &str, nodes: &str, a: f64) -> Point {
        let num = |s: &str| -> Vec<f64> { s.replace(',', " ").split_whitespace().filter_map(|x| x.parse().ok()).collect() };
        let mut p = vec![0.]; p.extend(num(&std::fs::read_to_string(nodes).unwrap())); let n = p.len(); let t = std::fs::read_to_string(file).unwrap(); let v = num(t.lines().next().unwrap().split_whitespace().nth(1).unwrap()); assert_eq!(v.len(), 2 + 2 * n, "the nodes are not from this file");
        let f = |k: usize| { let v = &v[2 + k * n..2 + (k + 1) * n]; let c: f64 = v.iter().sum(); let y: Vec<f64> = (0..n).map(|i| if i == 0 { c } else { c + v[i] }).collect(); loops::func::Fun::engine(&p, &y, 2., 8.) };
        let e = num(&std::fs::read_to_string(format!("{file}.eta")).unwrap()); Point { id: 0, a, mix: higgs::reg::GAUSS, own: [0.; 4], s: 0., vol: 0., w: v[1], c: f(0), d: f(1), eta: higgs::Eta { phi: e[1], psi: e[2], a: e[3] }, top: p[n - 1] * p[n - 1] }
    }
    pub fn pair(&self, z: f64) -> [J; 2] { [&self.c, &self.d].map(|f| { let j = f.jet(&loops::func::var(z)); [j[0], j[1], j[2], j[3]] }) }
}
#[cfg(test)]
mod tests { use super::*;
    /// Jets against differences, values at the nodes are exact.
    #[test]
    fn jets() { let b = Basis::new(16, 0.3, 60.); let z = b.z.clone(); let y: Vec<f64> = z.iter().map(|z| 1. / (1. + z)).collect(); let c = b.coef(&y); for (z, y) in z.iter().zip(&y) { assert!((b.jet(&c, *z)[0] - y).abs() < 1e-9); }
        for z in [0.05, 0.7, 9., 90.] { let h = 1e-3 * z; let (m, o, p) = (b.jet(&c, z - h), b.jet(&c, z), b.jet(&c, z + h)); for i in 0..3 { let d = (p[i] - m[i]) / (2. * h) / (i + 1) as f64; assert!((d - o[i + 1]).abs() < 1e-3 * (o[i + 1].abs() + 1e-3), "{z} {i} {d} {}", o[i + 1]); } let q = b.two(&c, &c, z); assert!((q[1][0] - o[0]).abs() < 1e-13 && (q[0][1] - o[1]).abs() < 1e-13); assert!(b.flat(z).iter().zip(b.raw(z)).all(|(x, y)| *x == y[0]), "{z}"); } }
    /// Clustered set: jets against differences, values at the nodes, separate calculation of two functions; a dip of width 0.3 at z = 1-3 is reproduced better than 3 % with 48 functions, without clustering - worse than 3 %, at z = 3 - worse than 10 %.
    #[test]
    fn bent() { let dip = |z0: f64| move |z: f64| 1. - 0.9 * (-((z - z0) / 0.3f64).powi(2)).exp(); let off = |b: &Basis, z0: f64| { let c = b.coef(&b.z.iter().map(|z| dip(z0)(*z)).collect::<Vec<_>>()); (0..600).map(|i| 0.01 * i as f64).map(|z| (b.jet(&c, z)[0] - dip(z0)(z)).abs()).fold(0., f64::max) }; let (b, o) = (Basis::bent(48, 0.3, 324., 3.), Basis::new(48, 0.3, 324.)); for z0 in [1., 2., 3.] { let (x, y) = (off(&b, z0), off(&o, z0)); assert!(x < 0.03 && y > if z0 > 2.5 { 0.1 } else { 0.03 }, "{z0}: {x} {y}"); }
        let c = b.coef(&b.z.iter().map(|z| 1. / (1. + z)).collect::<Vec<_>>()); for z in [0.05, 0.7, 2., 3.4, 9., 90., 400.] { let h = 1e-3 * z; let (m, o, p) = (b.jet(&c, z - h), b.jet(&c, z), b.jet(&c, z + h)); for i in 0..3 { let d = (p[i] - m[i]) / (2. * h) / (i + 1) as f64; assert!((d - o[i + 1]).abs() < 1e-3 * (o[i + 1].abs() + 1e-3), "{z} {i} {d} {}", o[i + 1]); } let q = b.two(&c, &c, z); assert!((q[1][0] - o[0]).abs() < 1e-12 && (q[0][1] - o[1]).abs() < 1e-12); assert!(b.flat(z).iter().zip(b.raw(z)).all(|(x, y)| *x == y[0]), "{z}"); } }
    /// Beyond the last node (the loops need z up to 1.31 zm): 1 / (1 + z) - up to the term z^-3, z^-0.15 and z^-1.3 - to 1 %, for any number of functions; the jets are correct, the separate calculation of two functions is the same.
    #[test]
    fn past() { for n in [32, 56] { let b = Basis::new(n, 0.3, 324.); for (p, tol) in [(-1., 3e-6), (-0.15, 0.01), (-1.3, 0.01)] { let g = |z: f64| (1. + z).powf(p); let c = b.coef(&b.z.iter().map(|z| g(*z)).collect::<Vec<_>>()); for z in [330., 424.] { let o = b.jet(&c, z); assert!((o[0] / g(z) - 1.).abs() < tol, "{n} {p} {z}: {}", o[0] / g(z)); let h = 1e-3 * z; let (m, q) = (b.jet(&c, z - h), b.jet(&c, z + h)); for i in 0..3 { let d = (q[i] - m[i]) / (2. * h) / (i + 1) as f64; assert!((d / o[i + 1] - 1.).abs() < 1e-3, "{z} {i}"); } let q = b.two(&c, &c, z); assert!((q[0][0] / o[0] - 1.).abs() < 1e-9 && (q[0][1] / o[1] - 1.).abs() < 1e-9); } } } }
}
