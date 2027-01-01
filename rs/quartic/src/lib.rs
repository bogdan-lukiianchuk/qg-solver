//! Four-field matter couplings that gravitons generate themselves: the flow at zero external momenta.
//! Gauge tr h = 0, g = exp h (s = 0), units k = 1, z = q^2. The loop coefficients are exact fractions from src/derive.rs (data/our.txt), here the integrals and the solution.
use std::collections::BTreeMap;
use std::f64::consts::PI;
pub mod roots;
pub mod field;
pub mod multi;
pub mod ode;
pub mod drift;
pub mod amp;
pub mod func;
pub mod mixed;
pub mod mixed2;
pub mod near;
pub mod forward;
pub mod derive;

/// Couplings: L = g1/8 (dphi^a dphi^a)^2 + g2/4 (dphi^a dphi^b)^2 + f1/8 (F^a F^a)^2 + f2/8 (F^a F^b)^2 + f3/8 (F^a F~^b)^2 + f4/8 (F^a F~^a)^2
/// + m1/2 d_m phi d_n phi F_mr F_nr + m2/4 (dphi)^2 F^2 + (s1 d_m phi d_n phi + s2 (dphi)^2 delta_mn + t1 F_mr F_nr + t2 F^2 delta_mn) psi-bar gamma_m d_n psi.
pub const NAMES: [&str; 12] = ["g1", "g2", "f1", "f2", "f3", "f4", "m1", "m2", "s1", "s2", "t1", "t2"];
pub const N: usize = 12;
/// How many times eta_phi, eta_psi, eta_A enter the scaling dimension of a coupling.
pub const LEGS: [[f64; 3]; N] = [[2., 0., 0.], [2., 0., 0.], [0., 0., 2.], [0., 0., 2.], [0., 0., 2.], [0., 0., 2.], [1., 0., 1.], [1., 0., 1.], [1., 1., 0.], [1., 1., 0.], [0., 1., 1.], [0., 1., 1.]];

/// Term: output (0..12 - coupling, 12, 13, 14 - dZ_phi, dZ_psi, dZ_A), propagator species, couplings on the right, number = c0 + c1 N_s + c2 N_v + c3 N_w.
pub struct Term { pub out: usize, pub kinds: String, pub g: Vec<usize>, pub c: [f64; 4] }
fn frac(x: &str) -> f64 { match x.split_once('/') { Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(), None => x.parse().unwrap() } }
pub fn terms(t: &str) -> Vec<Term> {
    let id = |n: &str| NAMES.iter().position(|x| *x == n).unwrap_or_else(|| 12 + ["Zphi", "Zpsi", "ZA"].iter().position(|x| *x == n).expect("coupling name"));
    t.lines().map(|l| { let w: Vec<&str> = l.split_whitespace().collect(); assert_eq!(w.len(), 7, "{l}");
        // derive.rs prints the couplings character by character ('g*1' is g1, 'g*1*g*2' - g1 g2)
        let q: String = w[2].split('*').collect(); let g = if q == "1" { vec![] } else { q.as_bytes().chunks(2).map(|c| id(std::str::from_utf8(c).unwrap())).collect() };
        Term { out: id(w[0]), kinds: w[1].into(), g, c: [frac(w[3]), frac(w[4]), frac(w[5]), frac(w[6])] } }).collect()
}
pub fn ours() -> Vec<Term> { terms(include_str!("../data/our.txt")) }

/// Number and its regulator rates: constant part and factors of eta_phi, eta_psi, eta_A.
pub type Rate = [f64; 5];
pub fn mul(a: Rate, b: Rate) -> Rate { let mut r = [a[0] * b[0]; 5]; for i in 1..5 { r[i] = a[0] * b[i] + a[i] * b[0]; } r }
/// Propagators of one node: T, S, P = z G_phi, A = z G_A, f = z G_psi, d = z^2 G_psi'.
#[derive(Clone, Copy, Default, Debug)]
pub struct Legs { pub t: Rate, pub s: Rate, pub p: Rate, pub a: Rate, pub f: Rate, pub d: Rate }
impl Legs { pub fn kind(&self, c: char) -> Rate { match c { 'T' => self.t, 'S' | 'R' => self.s, 'P' => self.p, 'A' => self.a, 'f' => self.f, 'd' => self.d, _ => panic!("species {c}") } } }

/// Gravity state of the point s = 0.
pub struct Point { pub name: &'static str, pub a: f64, pub w: f64, pub c: higgs::Fun, pub d: higgs::Fun, /** eta_phi, eta_psi, eta_A of the point */ pub eta: [f64; 3], /** fluct solution with R = c g(z); then w, c, d are not needed */ pub own: Option<Own> }
const DATA: [(&str, f64, &str, &str, &str); 5] = [
    ("1", 1., include_str!("../data/V1_1.st"), include_str!("../data/V1_1.st.eta"), include_str!("../data/nodes58.txt")), ("1,3", 1.3, include_str!("../data/W13_0.st"), include_str!("../data/W13_0.st.eta"), include_str!("../data/nodes58.txt")),
    ("1,5", 1.5, include_str!("../data/W15_0.st"), include_str!("../data/W15_0.st.eta"), include_str!("../data/nodes58.txt")), ("2", 2., include_str!("../data/V2_1.st"), include_str!("../data/V2_1.st.eta"), include_str!("../data/nodes58.txt")),
    ("2,5", 2.5, include_str!("../data/QQ_1.st"), include_str!("../data/QQ_1.st.eta"), include_str!("../data/nodes51.txt"))];
pub fn points() -> Vec<Point> {
    DATA.iter().map(|&(name, a, st, eta, nodes)| { let e: Vec<f64> = eta.split_whitespace().skip(1).map(|x| x.parse().unwrap()).collect(); Point::read(name, a, st, nodes, [e[0], e[1], e[2]]) }).collect()
}
impl Point {
    /// Point from the .st text and a node list.
    pub fn read(name: &'static str, a: f64, st: &str, nodes: &str, eta: [f64; 3]) -> Point {
        let ps: Vec<&str> = nodes.split(|c: char| c.is_whitespace() || c == ',').filter(|x| !x.is_empty() && *x != "PS" && x.parse::<f64>() != Ok(0.)).collect(); let (z, rows) = higgs::read(&format!("PS {}\n{}", ps.join(" "), st)); let (_, _, w, c, d) = &rows[0]; Point { name, a, w: *w, c: higgs::Fun::new(&z, c, false), d: higgs::Fun::new(&z, d, false), eta, own: None }
    }
    /// K and K' of the branch: K_T = (w z + D z^2)/2, K_S = -(w z + 3 C z^2)/4.
    pub(crate) fn kin(&self, two: bool, x: f64) -> (f64, f64) { let (b, m, (v, d)) = if two { (0.5, 1., self.d.at(x)) } else { (-0.25, 3., self.c.at(x)) }; (b * (self.w * x + m * v * x * x), b * (self.w + m * (d * x * x + 2. * v * x))) }
    /// Point from a line of the fluct solutions file "number:a:gauss:c_T/c_S,l3,0,eta_h,m,w_T,w_S,C..,D.." (same place, in rs/fluct); matter eta is the start, then free computes them.
    pub fn fluct(line: &str) -> Point {
        let (id, l) = line.trim().split_once(',').unwrap(); let id: Vec<&str> = id.split(':').collect(); assert!(id.len() == 4 && id[2] == "gauss", "regulator {id:?}: a:gauss:c_T/c_S is needed"); let (cuts, span) = id[3].split_once('x').map_or((id[3], 1.), |(c, b)| (c, b.parse().unwrap())); let cut: Vec<f64> = cuts.split('/').map(|x| x.parse().unwrap()).collect(); let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect(); let n = (v.len() - 6) / 2; let flat = || higgs::Fun::new(&[0., 1.], &[0., 0.], false);
        Point { name: "fluct", a: id[1].parse().unwrap(), w: f64::NAN, c: flat(), d: flat(), eta: [0.; 3], own: Some(Own { eta: v[2], m: v[3], w: [v[4], v[5]], cut: [cut[0], cut[1]], span, c: v[6..6 + n].to_vec(), d: v[6 + n..].to_vec() }) }
    }
    /// matter eta without quartic couplings: fixed point eta = e(eta).
    pub fn free(&self, n: [f64; 3]) -> [f64; 3] { let tr = ours(); let t = table(tr.iter().map(|x| x.kinds.clone()).chain(FOUR.iter().map(|x| x.to_string())), &nodes(|z| self.legs(z), 2)); let f = Flow::new(&tr, &t, n); let mut e = [0.; 3]; for _ in 0..200 { e = f.eta(&[0.; N], e); } e }
    pub fn legs(&self, z: f64) -> Legs {
        let r = self.a * (-z * z).exp(); let (p, dp) = (z + r, 1. - 2. * z * r); let rd = 2. * r * (1. + 2. * z * z); let rdd = -4. * z * r * (1. + 2. * z * z) + 8. * z * r;
        let grav = |two: bool| { if let Some(o) = &self.own { let [k, y] = o.leg(self.a, z)[!two as usize]; return [1. / k, -y / (k * k), 0., 0., 0.]; } let ((k, dk), (k0, dk0)) = (self.kin(two, p), self.kin(two, z)); let y = 4. * (k - k0) - 2. * z * (dk * dp - dk0); [1. / k, -y / (k * k), 0., 0., 0.] };
        // G_psi = (zP)^(-1/2), its rate -u + eta v; u = rd/(2 P^(3/2) z^(1/2)), v = G - 1/P
        let g = 1. / (z * p).sqrt(); let dg = -0.5 * g * (1. / z + dp / p); let u = 0.5 * rd * g / p; let du = 0.5 * rdd * g / p - u * (1.5 * dp / p + 0.5 / z); let (v, dv) = (g - 1. / p, dg + dp / (p * p));
        let q = z * z; Legs { t: grav(true), s: grav(false), p: [z / p, -z * rd / (p * p), z * r / (p * p), 0., 0.], a: [z / p, -z * rd / (p * p), 0., 0., z * r / (p * p)], f: [z * g, -z * u, 0., z * v, 0.], d: [q * dg, -q * du, 0., q * dv, 0.] }
    }
}
/// Fluctuation propagator with regulator R = c g(z), g = e^(-z^2): kappa_T = m + w_T z + D z^2, kappa_S = m - w_S z / 2 - 1.5 C z^2; C and D - values at Chebyshev nodes in ln(1 + z / 0.3) up to z = 324, as in fluct.
#[derive(Clone)]
pub struct Own { pub eta: f64, pub m: f64, pub w: [f64; 2], pub cut: [f64; 2], /** width of the scalar regulator: c_S e^(-(z / span)^2) */ pub span: f64, pub c: Vec<f64>, pub d: Vec<f64> }
impl Own {
    /// C, D at point z: barycentric formula on Lobatto nodes.
    pub fn cd(&self, z: f64) -> [f64; 2] { let n = self.c.len(); let x = 1. - 2. * (1. + z / 0.3).ln() / (1. + 324f64 / 0.3).ln(); assert!(x >= -1. - 1e-12, "z = {z} beyond the last node"); let (mut s, mut o) = (0., [0.; 2]); for i in 0..n { let d = x - (PI * i as f64 / (n - 1) as f64).cos(); if d.abs() < 1e-14 { return [self.c[i], self.d[i]]; } let w = if i % 2 == 0 { 1. } else { -1. } * if i == 0 || i == n - 1 { 0.5 } else { 1. } / d; s += w; o[0] += w * self.c[i]; o[1] += w * self.d[i]; } o.map(|x| x / s) }
    /// Full propagator rate ((4 - eta_h)(kappa + R) - 2 z (kappa + R)') / 2 = regulator rate + right side of <hh> / 2: spin 2 and scalar. C' and D' - derivative of the barycentric formula.
    pub fn whole(&self, a: f64, z: f64) -> [f64; 2] { let n = self.c.len(); let l = (1. + 324f64 / 0.3).ln(); let mut x = 1. - 2. * (1. + z / 0.3).ln() / l; let node = |i: usize| (PI * i as f64 / (n - 1) as f64).cos(); if (0..n).any(|i| (x - node(i)).abs() < 1e-7) { x -= 2e-7 * x.signum(); } let z0 = z; let [c, d] = self.cd(0.3 * ((0.5 * (1. - x) * l).exp() - 1.)); let (mut s, mut o) = (0., [0.; 2]); for i in 0..n { let t = x - node(i); let w = if i % 2 == 0 { 1. } else { -1. } * if i == 0 || i == n - 1 { 0.5 } else { 1. } / t; s += w; o[0] += w * (c - self.c[i]) / t; o[1] += w * (d - self.d[i]) / t; } let dx = -2. / (l * (0.3 + z0)); let [dc, dd] = o.map(|x| x / s * dx); let slope = [self.w[0] + 2. * d * z + dd * z * z, -0.5 * self.w[1] - 3. * c * z - 1.5 * dc * z * z]; let k = self.leg(a, z); std::array::from_fn(|i| { let b = [1., self.span][i]; let g = a * (-(z / b).powi(2)).exp(); (4. - self.eta) * k[i][0] - z * (slope[i] - 2. * z / (b * b) * self.cut[i] * g) }) }
    /// A = (kappa + R) / 2 and the rate ((4 - eta_h) R - 2 z R') / 2 for spin 2 and scalar.
    pub fn leg(&self, a: f64, z: f64) -> [[f64; 2]; 2] { let [c, d] = self.cd(z); let k = [self.m + self.w[0] * z + d * z * z, self.m - 0.5 * self.w[1] * z - 1.5 * c * z * z]; std::array::from_fn(|i| { let u = (z / [1., self.span][i]).powi(2); let r = self.cut[i] * a * (-u).exp(); [0.5 * (k[i] + r), 0.5 * r * (4. - self.eta + 4. * u)] }) }
}
/// Nodes and weights int d^4q/(2 pi)^4 = int z dz/(16 pi^2), n segments of 16 points in |q| up to 2.7.
pub fn grid(n: usize) -> Vec<(f64, f64)> {
    let m = 16; let gl: Vec<(f64, f64)> = (0..m).map(|i| { let mut x = (PI * (i as f64 + 0.75) / (m as f64 + 0.5)).cos(); let mut dp = 0.; for _ in 0..50 { let (mut p, mut q) = (1., 0.); for k in 0..m { let r = q; q = p; p = ((2 * k + 1) as f64 * x * q - k as f64 * r) / (k + 1) as f64; } dp = m as f64 * (x * p - q) / (x * x - 1.); x -= p / dp; } (x, 2. / ((1. - x * x) * dp * dp)) }).collect();
    let h = 2.7 / n as f64; (0..n).flat_map(|i| gl.iter().map(move |g| (h * (i as f64 + 0.5 + 0.5 * g.0), 0.5 * h * g.1))).map(|(q, w)| (q * q, w * 2. * q * q * q / (16. * PI * PI))).collect()
}
/// Rate of the integral of a product of species: [constant, at eta_phi, at eta_psi, at eta_A].
pub type Table = BTreeMap<String, [f64; 4]>;
/// l4 - species for the (J J) coupling: z G_T^2, z G_psi^2 = 1/P (that is f^2/z), G_S f^2.
pub fn table(kinds: impl Iterator<Item = String>, nodes: &[(f64, f64, Legs)]) -> Table {
    kinds.map(|k| { let mut s = [0.; 4]; for (z, w, l) in nodes { let mut r = [1., 0., 0., 0., 0.]; let mut m = 1.; for c in k.chars() { match c { 'z' => m *= z, 'i' => m /= z, _ => r = mul(r, l.kind(c)) } } for i in 0..4 { s[i] += w * m * r[i + 1]; } } (k, s) }).collect()
}
pub fn nodes(f: impl Fn(f64) -> Legs, n: usize) -> Vec<(f64, f64, Legs)> { grid(n).into_iter().map(|(z, w)| (z, w, f(z))).collect() }

/// Number of fields: scalars, vectors, Weyl.
pub const SM: [f64; 3] = [4., 12., 48.];
/// beta_i = a_i + b_ij g_j + c_ijk g_j g_k + 4 g_i + (LEGS eta)_i g_i; eta_x = e_x + sum_j ez_xj g_j. Each loop number is [constant, at eta_phi, eta_psi, eta_A] in the regulators.
#[derive(Clone)]
pub struct Flow { pub a: [[f64; 4]; N], pub b: Vec<(usize, usize, [f64; 4])>, pub c: Vec<(usize, usize, usize, [f64; 4])>, pub z0: [[f64; 4]; 3], pub z1: [[[f64; 4]; N]; 3] }
impl Flow {
    pub fn new(terms: &[Term], t: &Table, n: [f64; 3]) -> Flow {
        let mut f = Flow { a: [[0.; 4]; N], b: vec![], c: vec![], z0: [[0.; 4]; 3], z1: [[[0.; 4]; N]; 3] }; let mut b = BTreeMap::new(); let mut c = BTreeMap::new();
        for x in terms { let m = x.c[0] + x.c[1] * n[0] + x.c[2] * n[1] + x.c[3] * n[2]; let v = t[&x.kinds].map(|y| y * m); let add = |s: &mut [f64; 4]| for i in 0..4 { s[i] += v[i]; };
            match (x.out < N, x.g.len()) { (true, 0) => add(&mut f.a[x.out]), (true, 1) => add(b.entry((x.out, x.g[0])).or_insert([0.; 4])), (true, 2) => add(c.entry((x.out, x.g[0], x.g[1])).or_insert([0.; 4])), (false, 0) => add(&mut f.z0[x.out - N]), (false, 1) => add(&mut f.z1[x.out - N][x.g[0]]), _ => panic!("term {} {:?}", x.kinds, x.g) } }
        f.b = b.into_iter().map(|((i, j), v)| (i, j, v)).collect(); f.c = c.into_iter().map(|((i, j, k), v)| (i, j, k, v)).collect(); f
    }
    /// eta = -dZ rate at couplings g and eta in the regulators e.
    pub fn eta(&self, g: &[f64; N], e: [f64; 3]) -> [f64; 3] { let at = |v: &[f64; 4]| v[0] + v[1] * e[0] + v[2] * e[1] + v[3] * e[2]; std::array::from_fn(|x| -at(&self.z0[x]) - (0..N).map(|j| at(&self.z1[x][j]) * g[j]).sum::<f64>()) }
    /// System of quadratic equations at regulator eta e: eta in the dimension of couplings = e + shift from the couplings themselves (back = 1) or only e (back = 0).
    pub fn quad(&self, e: [f64; 3], back: f64) -> roots::Quad {
        let at = |v: &[f64; 4]| v[0] + v[1] * e[0] + v[2] * e[1] + v[3] * e[2]; let mut q = roots::Quad::new(N);
        for i in 0..N { q.a[i] = at(&self.a[i]); q.b[i][i] += 4. + (0..3).map(|x| LEGS[i][x] * e[x]).sum::<f64>(); for x in 0..3 { for j in 0..N { q.add(i, i, j, -back * LEGS[i][x] * at(&self.z1[x][j])); } } }
        for (i, j, v) in &self.b { q.b[*i][*j] += at(v); } for (i, j, k, v) in &self.c { q.add(*i, *j, *k, at(v)); } q
    }
}
/// Coupling lambda J_m J_m, J = sum psi-bar gamma_m psi over Weyl fields: beta = (2 + 2 eta_psi) lambda + a + b lambda + c lambda^2; contribution to y'/y = y lambda.
#[derive(Clone, Copy, Debug)]
pub struct Four { pub a: f64, pub b: f64, pub c: f64, pub y: f64 }
pub const FOUR: [&str; 3] = ["TTz", "ffi", "Sff"];
impl Four {
    pub fn new(t: &Table, e: [f64; 3], nw: f64) -> Four { let at = |k: &str| { let v = t[k]; v[0] + v[1] * e[0] + v[2] * e[1] + v[3] * e[2] }; Four { a: -15. / 2048. * at("TTz"), b: 2. + 2. * e[1] + 9. / 32. * at("Sff"), c: 2. * (nw - 1.) * at("ffi"), y: -8. * at("ffi") } }
    pub fn roots(&self) -> Option<[f64; 2]> { let d = self.b * self.b - 4. * self.a * self.c; if d < 0. { return None; } let q = -0.5 * (self.b + self.b.signum() * d.sqrt()); Some([self.a / q, q / self.c]) }
}
pub fn kinds(t: &[Term]) -> impl Iterator<Item = String> + '_ { t.iter().map(|x| x.kinds.clone()).chain(FOUR.iter().map(|x| x.to_string())) }

#[cfg(test)]
mod tests;
