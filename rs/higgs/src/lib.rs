//! Graviton contribution to the rates of matter couplings (lambda, Yukawa, gauge) at zero external momenta.
//! Gauge tr h = 0, metric g = 1 + h + c h^2 with c = (1 - s)/2, units k = 1, t = ln k, z = q^2.
use std::f64::consts::PI;
pub mod dress;
pub mod pair;
pub mod ext;
pub mod plan;
pub mod reg;
use reg::Reg;

/// A function from values at nodes: the engine set (sqrt(1 + ((v - v_j)/h_j)^2) on the v axis) or a cubic spline in v; the difference is the error of the function form between the nodes.
#[derive(Clone)]
pub struct Fun { v: Vec<f64>, h: Vec<f64>, k: Vec<f64>, y: Vec<f64>, spline: bool }
/// Natural cubic spline over its own axis x: value and derivative with respect to x; beyond the edges - a straight line.
pub struct Line { x: Vec<f64>, y: Vec<f64>, k: Vec<f64> }
impl Line {
    pub fn new(x: Vec<f64>, y: &[f64]) -> Line { let n = x.len(); let (mut c, mut d) = (vec![0.; n], vec![0.; n]); /* tridiagonal sweep */ for i in 1..n - 1 { let (l, r) = (x[i] - x[i - 1], x[i + 1] - x[i]); let b = (y[i + 1] - y[i]) / r - (y[i] - y[i - 1]) / l; let m = (l + r) / 3. - l / 6. * c[i - 1]; c[i] = r / 6. / m; d[i] = (b - l / 6. * d[i - 1]) / m; } let mut k = vec![0.; n]; for i in (1..n - 1).rev() { k[i] = d[i] - c[i] * k[i + 1]; } Line { x, y: y.to_vec(), k } }
    pub fn at(&self, v: f64) -> (f64, f64) { let n = self.x.len(); let t = v.clamp(self.x[0], self.x[n - 1]); let i = self.x.partition_point(|x| *x <= t).clamp(1, n - 1); let l = self.x[i] - self.x[i - 1]; let (a, b) = ((self.x[i] - t) / l, (t - self.x[i - 1]) / l); let (p, q) = (self.k[i - 1], self.k[i]); let d = (self.y[i] - self.y[i - 1]) / l + ((1. - 3. * a * a) * p + (3. * b * b - 1.) * q) * l / 6.; (a * self.y[i - 1] + b * self.y[i] + ((a * a * a - a) * p + (b * b * b - b) * q) * l * l / 6. + d * (v - t), d) }
}
/// The Fun spline as a linear function of the values at the nodes: second derivatives k = m y.
#[derive(Clone)]
pub struct Card { v: Vec<f64>, m: Vec<Vec<f64>> }
impl Card {
    pub fn new(z: &[f64]) -> Card { let n = z.len(); let col: Vec<Vec<f64>> = (0..n).map(|j| { let mut y = vec![0.; n]; y[j] = 1.; Fun::new(z, &y, true).k }).collect(); Card { v: z.iter().map(|z| axis(*z).0).collect(), m: (0..n).map(|i| col.iter().map(|c| c[i]).collect()).collect() } }
    /// Adds q f(z): row - weights of the values, cur - weights of the second derivatives; the total is row + m^T cur (finish).
    pub fn put(&self, z: f64, q: f64, row: &mut [f64], cur: &mut [f64]) { let v = axis(z).0; let i = self.v.partition_point(|x| *x <= v).clamp(1, self.v.len() - 1); let l = self.v[i] - self.v[i - 1]; let (a, b) = ((self.v[i] - v) / l, (v - self.v[i - 1]) / l); row[i - 1] += q * a; row[i] += q * b; cur[i - 1] += q * (a * a * a - a) * l * l / 6.; cur[i] += q * (b * b * b - b) * l * l / 6.; }
    pub fn finish(&self, row: &mut [f64], cur: &[f64]) { for (m, c) in self.m.iter().zip(cur) { for (r, m) in row.iter_mut().zip(m) { *r += c * m; } } }
}
const Z0: f64 = 0.002;
const FAR: f64 = 8.;
fn axis(z: f64) -> (f64, f64) { ((z / Z0).ln_1p() - (z / FAR).ln_1p(), 1. / (z + Z0) - 1. / (z + FAR)) }
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap(); a.swap(p, k); b.swap(p, k);
        for i in k + 1..n { let f = a[i][k] / a[k][k]; for j in k..n { a[i][j] -= f * a[k][j]; } b[i] -= f * b[k]; }
    }
    for k in (0..n).rev() { for j in k + 1..n { b[k] -= a[k][j] * b[j]; } b[k] /= a[k][k]; }
    b
}
impl Fun {
    pub fn new(z: &[f64], y: &[f64], spline: bool) -> Fun {
        let n = z.len(); let v: Vec<f64> = z.iter().map(|z| axis(*z).0).collect(); let mut f = Fun { h: vec![1.; n], k: vec![0.; n], y: y.to_vec(), v, spline };
        if spline { // second derivatives of the natural spline
            let mut a = vec![vec![0.; n]; n]; let mut b = vec![0.; n]; a[0][0] = 1.; a[n - 1][n - 1] = 1.;
            for i in 1..n - 1 { let (l, r) = (f.v[i] - f.v[i - 1], f.v[i + 1] - f.v[i]); a[i][i - 1] = l / 6.; a[i][i] = (l + r) / 3.; a[i][i + 1] = r / 6.; b[i] = (y[i + 1] - y[i]) / r - (y[i] - y[i - 1]) / l; }
            f.k = solve(a, b);
        } else {
            for j in 1..n - 1 { f.h[j] = f.v[j + 1] - f.v[j - 1]; }
            let a: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| f.basis(f.v[i], j).0).collect()).collect(); f.k = solve(a.clone(), y.to_vec());
            for _ in 0..2 { let r = a.iter().zip(y).map(|(a, y)| y - a.iter().zip(&f.k).map(|(a, k)| a * k).sum::<f64>()).collect(); for (k, d) in f.k.iter_mut().zip(solve(a.clone(), r)) { *k += d; } }
        }
        f
    }
    fn basis(&self, v: f64, j: usize) -> (f64, f64) { if j == 0 { (1., 0.) } else if j + 1 == self.v.len() { (v, 1.) } else { let u = (v - self.v[j]) / self.h[j]; let r = (1. + u * u).sqrt(); (r, u / r / self.h[j]) } }
    /// Value and derivative with respect to z.
    pub fn at(&self, z: f64) -> (f64, f64) {
        let (v, dv) = axis(z);
        let (f, d) = if self.spline {
            let i = self.v.partition_point(|x| *x <= v).clamp(1, self.v.len() - 1); let l = self.v[i] - self.v[i - 1]; let (a, b) = ((self.v[i] - v) / l, (v - self.v[i - 1]) / l); let (p, q) = (self.k[i - 1], self.k[i]);
            (a * self.y[i - 1] + b * self.y[i] + ((a * a * a - a) * p + (b * b * b - b) * q) * l * l / 6., (self.y[i] - self.y[i - 1]) / l + ((1. - 3. * a * a) * p + (3. * b * b - 1.) * q) * l / 6.)
        } else { (0..self.v.len()).map(|j| { let (f, d) = self.basis(v, j); (self.k[j] * f, self.k[j] * d) }).fold((0., 0.), |s, x| (s.0 + x.0, s.1 + x.1)) };
        (f, d * dv)
    }
}

/// Gravity state; c, d give the value and derivative at argument z. a - regulator multiplier P = z + a exp(-z^2).
pub struct State<'a> { pub s: f64, pub u: f64, pub w: f64, pub c: &'a (dyn Fn(f64) -> (f64, f64) + Sync), pub d: &'a (dyn Fn(f64) -> (f64, f64) + Sync), pub a: f64, /** regulator rate at constant dimensionful couplings (descent without their rates), not dimensionless ones (fixed point) */ pub frozen: bool }
/// Anomalous dimensions of matter in the matter regulators (R is proportional to Z).
#[derive(Clone, Copy, Default, Debug)]
pub struct Eta { pub phi: f64, pub psi: f64, pub a: f64 }
/// Rates in t = ln k per unit coupling and dimensions eta = - d ln Z / dt; u - right-hand side of the equation for u, gap - smallest A_T and |A_S|.
#[derive(Clone, Copy, Debug)]
pub struct Out { pub lam: f64, pub yuk: f64, pub gauge: f64, pub eta: Eta, /** share of spin 2 in lam, yuk, gauge */ pub two: [f64; 3], pub u: f64, pub gap: [f64; 2] }

/// Gauss - Legendre, 16 points per segment.
fn gauss() -> Vec<(f64, f64)> { let n = 16; (0..n).map(|i| { let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos(); let mut dp = 0.; for _ in 0..50 { let (mut p, mut q) = (1., 0.); for k in 0..n { let r = q; q = p; p = ((2 * k + 1) as f64 * x * q - k as f64 * r) / (k + 1) as f64; } dp = n as f64 * (x * p - q) / (x * x - 1.); x -= p / dp; } (x, 2. / ((1. - x * x) * dp * dp)) }).collect() }

/// Nodes of run_reg: (|q|, weight), n segments up to 2.7 or 2 n up to reg::FAR.
pub(crate) fn grid(far: bool, n: usize) -> Vec<(f64, f64)> { let (n, h) = if far { (2 * n, reg::FAR / (2 * n) as f64) } else { (n, 2.7 / n as f64) }; let gl = gauss(); (0..n).flat_map(|i| gl.iter().map(move |(x, wt)| (h * (i as f64 + 0.5 + 0.5 * x), 0.5 * h * wt))).collect() }

impl State<'_> {
    /// K(x) = b1 w x + b2 F(x) x^2 and K'.
    fn kin(&self, spin2: bool, x: f64) -> (f64, f64) { let (b1, b2) = if spin2 { (0.5, 0.5) } else { (-0.25, -0.75) }; let (v, d) = if spin2 { (self.d)(x) } else { (self.c)(x) }; (b1 * self.w * x + b2 * v * x * x, b1 * self.w + b2 * (d * x * x + 2. * v * x)) }
    /// Branch: K from kin; returns A = m/2 + K(P) and Y = 4 rho - 2 z rho', rho = K(P) - K(z).
    fn leg(&self, spin2: bool, z: f64, p: f64, dp: f64) -> (f64, f64) {
        let ((kp, dkp), (kz, dkz)) = (self.kin(spin2, p), self.kin(spin2, z)); (-self.s * self.u / 2. + kp, if self.frozen { dkp * 2. * (p - z) * (1. + 2. * z * z) } else { 4. * (kp - kz) - 2. * z * (dkp * dp - dkz) })
    }
    /// Rates at given eta in the matter regulators. n - number of segments in |q| up to 2.7 (exp(-z^2) is 1e-23 there).
    pub fn run(&self, e: Eta, n: usize) -> Out { self.run_by(&|k, z, p, dp| self.leg(k, z, p, dp), e, n) }
    /// The same with branches leg (spin 2, z, P, P') -> (A, Y).
    pub fn run_by(&self, leg: &dyn Fn(bool, f64, f64, f64) -> (f64, f64), e: Eta, n: usize) -> Out { self.run_reg(&Reg::gauss(self.a), leg, e, n) }
    /// The same with a regulator of any form (a of the state is not used); forms with a long tail have more segments of the same length.
    pub fn run_reg(&self, reg: &Reg, leg: &dyn Fn(bool, f64, f64, f64) -> (f64, f64), e: Eta, n: usize) -> Out {
        self.run_on(reg, leg, e, grid(reg.far(), n))
    }
    /// The same on given nodes: (|q|, weight). Needed when the graviton rate does not die out together with the regulator (dress::Speed::Whole, Joint).
    pub fn run_on(&self, reg: &Reg, leg: &dyn Fn(bool, f64, f64, f64) -> (f64, f64), e: Eta, nodes: impl IntoIterator<Item = (f64, f64)>) -> Out {
        let s = self.s; let mut o = [[0f64; 5]; 2]; let (mut u, mut gap) = (0., [f64::INFINITY; 2]); // rows: spin 2, scalar; columns: dZ_phi, dZ_psi, dZ_A, d v_y, d v_lambda
        for (q, w) in nodes {
            let z = q * q; let mu = w * 2. * q * z; let [p, dp, rd] = reg.at(z); let r = reg.r(z).0; // rd = d_t (k^2 r)
            let (g, gt) = (1. / p, |eta: f64| -(rd - eta * r) / (p * p)); // scalar and vector: 1/P and its rate
            // fermion: G = 1/(|q| sqrt P); f, ft - z G - z^2 G' and its rate; j, jt - z G and its rate
            let fer = |z: f64| { let [p, _, rd] = reg.at(z); -(0.5 * rd / p.sqrt() - e.psi * (p.sqrt() - z.sqrt())) / (z.sqrt() * p) };
            let gf = 1. / (z * p).sqrt(); let dgf = -0.5 * gf * (1. / z + dp / p); let f = z * gf - z * z * dgf; let gft = fer(z); let d = 1e-4 * z; let ft = z * gft - z * z * (8. * (fer(z + d) - fer(z - d)) - fer(z + 2. * d) + fer(z - 2. * d)) / (12. * d);
            u += mu * ((-4. - 68.) * rd / p - (4. * e.phi + 36. * e.a) * r / p + 192. * e.psi * (1. - (z / p).sqrt()));
            for (k, m) in [(0, 5.), (1, 1.)] {
                let (ak, y) = leg(k == 0, z, p, dp); let (gk, gkt) = (1. / ak, -y / (ak * ak)); gap[k] = gap[k].min(if k == 0 { ak } else { ak.abs() }); u += mu * m * y / ak;
                let tad = m * gkt; let mut row = [(1. - s) / 8. * tad, (1. / 32. - 3. * s / 16.) * tad, tad / 6., -s / 4. * tad, -s / 4. * tad];
                row[2] -= m / 6. * z * (gkt * g + gk * gt(e.a));
                if k == 1 { row[0] -= 3. / 16. * z * (gkt * g + gk * gt(e.phi)); row[1] += 3. / 128. * (gkt * f + gk * ft); row[3] += 3. / 64. * z * z * (gkt * gf * gf + 2. * gk * gf * gft); }
                for (o, r) in o[k].iter_mut().zip(row) { *o += mu * r / (16. * PI * PI); }
            }
        }
        let rate = |x: &[f64; 5]| [x[4] - 2. * x[0], x[3] - 0.5 * x[0] - x[1], -0.5 * x[2]]; let (two, zero) = (rate(&o[0]), rate(&o[1])); let sum = |j: usize| o[0][j] + o[1][j];
        Out { lam: two[0] + zero[0], yuk: two[1] + zero[1], gauge: two[2] + zero[2], eta: Eta { phi: -sum(0), psi: -sum(1), a: -sum(2) }, two, u: u / (128. * PI * PI), gap }
    }
    /// The same with self-consistent eta: the rates are linear in each, so one solve is enough.
    pub fn full(&self, n: usize) -> Out { self.full_by(&|k, z, p, dp| self.leg(k, z, p, dp), n) }
    /// The same when the graviton regulator is set once and for all by the state star (flow loops::flow): A = m/2 + K(z) + rho_*(z), Y = Y_*(z).
    pub fn full_pure(&self, star: &State, n: usize) -> Out { self.full_by(&|k, z, p, dp| (-self.s * self.u / 2. + self.kin(k, z).0 + star.kin(k, p).0 - star.kin(k, z).0, star.leg(k, z, p, dp).1), n) }
    /// Branches full_pure: the graviton regulator is set by the state star.
    pub fn legs_pure<'b>(&'b self, star: &'b State) -> impl Fn(bool, f64, f64, f64) -> (f64, f64) + Sync + 'b { move |k, z, p, dp| (-self.s * self.u / 2. + self.kin(k, z).0 + star.kin(k, p).0 - star.kin(k, z).0, star.leg(k, z, p, dp).1) }
    pub fn full_by(&self, leg: &dyn Fn(bool, f64, f64, f64) -> (f64, f64), n: usize) -> Out { self.full_reg(&Reg::gauss(self.a), leg, n) }
    pub fn full_reg(&self, reg: &Reg, leg: &dyn Fn(bool, f64, f64, f64) -> (f64, f64), n: usize) -> Out {
        let (x, y) = (self.run_reg(reg, leg, Eta::default(), n), self.run_reg(reg, leg, Eta { phi: 1., psi: 1., a: 1. }, n)); let f = |a: f64, b: f64| a / (1. - (b - a));
        self.run_reg(reg, leg, Eta { phi: f(x.eta.phi, y.eta.phi), psi: f(x.eta.psi, y.eta.psi), a: f(x.eta.a, y.eta.a) }, n)
    }
}
/// Matter contribution to S_D(0), that is, 120 x (coefficient of C^2), with dimensions in the regulator: scalars 4, Weyl 144, vectors 156 - 12 (ghosts and the longitudinal part do not depend on eta).
pub fn matter(e: Eta) -> f64 { 4. * (1. - e.phi / 2.) + 144. * (1. - e.psi) + 156. * (1. - e.a / 2.) - 12. }

/// File: line PS (nodes |p| without zero), then states "s u,w,C(0)-set..,D-set.."; in the engine the first number of a set is the value at zero minus the sum of the others, the others are differences from the value at zero.
pub type Row = (f64, f64, f64, Vec<f64>, Vec<f64>);
pub fn read(t: &str) -> (Vec<f64>, Vec<Row>) {
    let z: Vec<f64> = std::iter::once(0.).chain(t.lines().find(|l| l.starts_with("PS")).expect("no PS line").split_whitespace().skip(1).map(|x| x.parse::<f64>().unwrap().powi(2))).collect(); let n = z.len();
    let st = t.lines().filter(|l| !l.starts_with("PS") && !l.starts_with('#') && !l.is_empty()).map(|l| {
        let (s, v) = l.split_once(' ').unwrap(); let v: Vec<f64> = v.split(',').map(|x| x.parse().unwrap()).collect(); assert_eq!(v.len(), 2 + 2 * n);
        let f = |x: &[f64]| { let c: f64 = x.iter().sum(); std::iter::once(c).chain(x[1..].iter().map(|y| c + y)).collect::<Vec<f64>>() }; (s.parse().unwrap(), v[0], v[1], f(&v[2..2 + n]), f(&v[2 + n..]))
    }).collect();
    (z, st)
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Line: a straight line is exact beyond the edges too, a smooth function - together with its derivative; Card - the same values as Fun.
    #[test]
    fn line_and_card() { let x: Vec<f64> = (0..60).map(|i| 0.1 * i as f64 + 0.03 * (i as f64).sin()).collect(); let f = Line::new(x.clone(), &x.iter().map(|x| 2. - 3. * x).collect::<Vec<_>>()); for v in [-2., 0.3, 5., 9.] { let (a, b) = f.at(v); assert!((a - 2. + 3. * v).abs() < 1e-11 && (b + 3.).abs() < 1e-11); } let f = Line::new(x.clone(), &x.iter().map(|x| x.sin()).collect::<Vec<_>>()); for v in [1.03, 2.5, 4.] { let (a, b) = f.at(v); assert!((a - v.sin()).abs() < 1e-5 && (b - v.cos()).abs() < 2e-4, "{a} {b}"); }
        let z: Vec<f64> = (0..12).map(|i| 0.02 * (0.6 * i as f64).exp() - 0.02).collect(); let y: Vec<f64> = z.iter().map(|z| (z + 1.).ln().sin()).collect(); let (f, c) = (Fun::new(&z, &y, true), Card::new(&z)); for v in [0., 0.05, 1.7, 9.] { let (mut r, mut k) = (vec![0.; 12], vec![0.; 12]); c.put(v, 1.5, &mut r, &mut k); c.finish(&mut r, &k); let s = r.iter().zip(&y).map(|(a, b)| a * b).sum::<f64>(); assert!((s - 1.5 * f.at(v).0).abs() < 1e-12, "{v}"); } }
    const L: f64 = 16. * PI * PI;
    /// Constant C, D without w and u: the coefficients are universal. Gravity with R^2 and C^2 (1403.4226): lambda (5 f2^2 + f0^2), y 15/8 f2^2, gauge ones 0; here f2^2 = 1/D, f0^2 = 1/(3C).
    #[test]
    fn universal() {
        for a in [Reg::gauss(1.), Reg::gauss(2.), Reg::new(1.8, reg::EXP), Reg::new(3.2, reg::BOSE)] { for s in [0., 0.4, 1.] { let (c, d) = (0.7, 0.3); let (fc, fd) = (|_: f64| (c, 0.), |_: f64| (d, 0.)); let x = State { s, u: 0., w: 0., c: &fc, d: &fd, a: a.a, frozen: false }; let o = x.run_reg(&a, &|k, z, p, dp| x.leg(k, z, p, dp), Eta::default(), 24);
            for (x, y) in [(o.lam, 5. / d + 1. / (3. * c)), (o.yuk, 15. / (8. * d)), (o.gauge, 0.), (o.two[0], 5. / d)] { assert!((x * L - y).abs() < 1e-6, "{a:?} {s}: {} {y}", x * L); } } }
    }
    /// For the linear form (s = 1) only the exchange remains for the scalar: |eta| = 1/(2C), the known universal value.
    #[test]
    fn linear() { let (fc, fd) = (|_: f64| (0.7, 0.), |_: f64| (0.3, 0.)); let o = State { s: 1., u: 0., w: 0., c: &fc, d: &fd, a: 2., frozen: false }.run(Eta::default(), 24); assert!((o.eta.phi.abs() * L - 1. / 1.4).abs() < 1e-6, "{}", o.eta.phi * L); }
    /// The coupling rates do not depend on s at equal denominators (u = 0), although eta themselves do.
    #[test]
    fn split() { let (fc, fd) = (|z: f64| (0.02 / (1. + z), -0.02 / (1. + z).powi(2)), |z: f64| (0.01 + 0.001 * z, 0.001)); let f = |s| State { s, u: 0., w: 0.03, c: &fc, d: &fd, a: 2., frozen: false }.run(Eta::default(), 24); let (a, b) = (f(0.), f(1.)); assert!((a.eta.phi - b.eta.phi).abs() > 0.1); for (x, y) in [(a.lam, b.lam), (a.yuk, b.yuk), (a.gauge, b.gauge)] { assert!((x - y).abs() < 1e-10 * x.abs().max(1.), "{x} {y}"); } }
    /// Linear form on a test state (u = -0.18, w = 0.03, D = -0.02/(1 + z), C = 0.4/(1 + z)): eta(q -> 0) against a direct sum of diagrams with a different vertex code.
    #[test]
    fn older() { for (a, v) in [(1., [0.029501, 0.009527, -0.073714]), (2., [0.026637, -0.001951, -0.099818])] { let (fc, fd) = (|z: f64| (0.4 / (1. + z), -0.4 / (1. + z).powi(2)), |z: f64| (-0.02 / (1. + z), 0.02 / (1. + z).powi(2))); let e = State { s: 1., u: -0.18, w: 0.03, c: &fc, d: &fd, a, frozen: true }.run(Eta::default(), 24).eta; println!("{a} {e:?} {v:?}"); for (x, y) in [e.phi, e.psi, e.a].iter().zip(v) { assert!((x - y).abs() < 2e-5, "{a}: {x} {y}"); } } }
    /// Solution s = 0: rates against an independent direct calculation (vertices - differences of the action, finite external momentum, limit p -> 0). The sign of y'/y changes when w is shifted by -2 %.
    #[test]
    fn direct() {
        let (z, st) = read(include_str!("../data/line2.st")); let (s, u, w, c, d) = &st[0]; let (c, d) = (Fun::new(&z, c, false), Fun::new(&z, d, false)); let (fc, fd) = (|z: f64| c.at(z), |z: f64| d.at(z)); let q = |k: f64| State { s: *s, u: *u, w: w * k, c: &fc, d: &fd, a: 2., frozen: false };
        let (o, f) = (q(1.).run(Eta::default(), 24), q(1.).full(24)); for (x, y) in [(o.lam, 0.7638), (o.yuk, 0.2694), (o.gauge, -1.1915), (f.gauge, -1.867)] { assert!((x - y).abs() < 1e-3, "{x} {y}"); } assert!(q(0.98).run(Eta::default(), 24).yuk < 0.);
        let g = q(1.).run(f.eta, 24).eta; for (x, y) in [(g.phi, f.eta.phi), (g.psi, f.eta.psi), (g.a, f.eta.a)] { assert!((x - y).abs() < 1e-9, "{x} {y}"); }
    }
    /// Matter in S_D(0): 292 at eta = 0, shares -2, -144, -78 per unit eta.
    #[test]
    fn matter_parts() { let e = Eta::default(); assert_eq!(matter(e), 292.); for (x, y) in [(Eta { phi: 1., ..e }, -2.), (Eta { psi: 1., ..e }, -144.), (Eta { a: 1., ..e }, -78.)] { assert!((matter(x) - 292. - y).abs() < 1e-12); } }
    /// Solution of another program: the right-hand side of the equation for u, computed from these A and Y, gives its u; the answer does not depend on the grid and the function form between the nodes.
    #[test]
    fn solution() {
        let (z, st) = read(include_str!("../data/line2.st")); let (s, u, w, c, d) = &st[0]; let run = |sp: bool, n: usize| { let (c, d) = (Fun::new(&z, c, sp), Fun::new(&z, d, sp)); State { s: *s, u: *u, w: *w, c: &|z| c.at(z), d: &|z| d.at(z), a: 2., frozen: false }.run(Eta::default(), n) };
        let (a, b, e) = (run(false, 24), run(false, 48), run(true, 48)); assert!((a.u / u - 1.).abs() < 1e-4, "{} {u}", a.u); for (x, y, t) in [(a.lam, b.lam, 1e-6), (a.yuk, b.yuk, 1e-6), (b.lam, e.lam, 3e-2), (b.yuk, e.yuk, 3e-2)] { assert!((x / y - 1.).abs() < t, "{x} {y}"); }
    }
}
