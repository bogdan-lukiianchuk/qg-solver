//! Flow equations and integrator. The functions C(z), D(z) are stored on the grid z = 0 and 800 nodes uniform in ln z; the step h is a multiple of the grid step, so transport along p^2 = const is an index shift, without interpolation.
use crate::{engine::*, num::*};
use std::collections::HashMap;

/// A number from an environment variable at build time.
pub const fn count(v: Option<&str>, or: usize) -> usize { match v { Some(n) => { let b = n.as_bytes(); let (mut v, mut i) = (0, 0); while i < b.len() { v = 10 * v + (b[i] - b'0') as usize; i += 1; } v } None => or } }
/// Nodes of the functions C and D: without the first NP - NB nonzero ones (QG_NB at build) or without those listed in QG_DROP="0.1,0.3". Only S is computed at them.
pub fn own(zn: &[f64]) -> Vec<f64> { if let Ok(v) = std::env::var("QG_DROP") { let d: Vec<f64> = v.split(',').map(|x| x.parse::<f64>().unwrap().powi(2)).collect(); let o: Vec<f64> = zn.iter().copied().filter(|z| !d.iter().any(|d| (d - z).abs() < 1e-9)).collect(); assert_eq!(o.len(), NB); return o; } let mut o = vec![zn[0]]; o.extend(&zn[1 + zn.len() - NB..]); o }
/// QG_NP at build - any number of nodes, otherwise by feature.
pub const NP: usize = match option_env!("QG_NP") { Some(n) => { let b = n.as_bytes(); let (mut v, mut i) = (0, 0); while i < b.len() { v = 10 * v + (b[i] - b'0') as usize; i += 1; } v } None => if cfg!(feature = "np29") { 29 } else if cfg!(feature = "np27") { 27 } else if cfg!(feature = "np24") { 24 } else if cfg!(feature = "np20") { 20 } else if cfg!(feature = "np17") { 17 } else if cfg!(feature = "np16") { 16 } else { 13 } };                                        // nodes 0 and p^2
pub const NS: usize = 2 * NP + 2;                                // S_C, S_D, M_F, M_U
pub const NZ: usize = 801;

#[derive(Clone)]
pub struct Const { pub m: HashMap<String, Vec<f64>>, pub zg: Vec<f64>, pub dl: f64, zn: Vec<f64>, pub skip: usize, pub lam: [f64; 2], /** the point on a given plane t y = c instead of the equation for u; the matter contribution to u is then an unknown */ pub fix: Option<(Vec<f64>, f64)>, /** difference step factor in the Jacobian of the point */ /** fraction of the fluct::du correction in the equation for u */ pub flu: f64, /** split g = exp h in this correction */ pub exp: bool, /** fraction of u in the Hessian: s at g = (1 + s h)^(1/s) */ pub su: f64, /** beyond the last node S ~ z^-tail */ pub tail: f64, /** nodes that enter with weight mix: 0 - grid without them, 1 - full */ pub soft: Vec<usize>, pub mix: f64, /** S between nodes is a smooth interpolation instead of a monotone one */ pub even: bool, pub fine: f64 }                // skip > 0 - an S node that ext does not use: check of the node grid
/// Nodal set: instead of a fit, the equation is required at z = 0 and on average over each interval between nodes with weight dz/2z, that is, C(z_k) - C(z_{k-1}) equals the integral of the required rate.
/// QG_CELLS=0 - at the nodes themselves (the solution then oscillates from node to node). The former fit grid is kept in FZ0 for checking.
fn nodal(m: &mut HashMap<String, Vec<f64>>, zn: &[f64]) {
    use crate::tables::{phi, phi_old, Nodal, NODAL}; assert_eq!(zn.len(), NB); NODAL.get_or_init(|| Nodal::new(zn));
    for (k, y) in m.iter_mut() { if k.starts_with("FP_") && y.len() != 2 + 2 * NB { *y = nodal_from(zn, y, phi_old(0.).len(), &|z| phi_old(z).to_vec()); } }
    let (z, l) = if std::env::var("QG_CELLS").is_ok_and(|v| v == "0") { (zn.to_vec(), (0..NB * NB).map(|x| if x / NB == x % NB { 1. } else { 0. }).collect()) } else { cells(zn) };
    let n = z.len(); let fb: Vec<f64> = z.iter().flat_map(|z| phi(*z)).collect(); let mm: Vec<Vec<f64>> = (0..NB).map(|i| (0..NB).map(|j| (0..n).map(|q| l[i * n + q] * fb[q * NB + j]).sum()).collect()).collect();
    let mut fa = vec![0.; NB * n]; for i in 0..n { let (mut a, mut v) = (mm.clone(), (0..NB).map(|k| l[k * n + i]).collect::<Vec<f64>>()); solve(&mut a, &mut v); for k in 0..NB { fa[k * n + i] = v[k]; } }
    let old = m.insert("FZ".into(), z).unwrap(); m.insert("FZ0".into(), old); m.insert("FB".into(), fb); m.insert("FA".into(), fa);
}
/// Gauss points (8 per interval, the first is zero) and rows: f(0), then integrals of (f - f(0)) dz/2z over intervals.
fn cells(zn: &[f64]) -> (Vec<f64>, Vec<f64>) {
    const X: [f64; 4] = [0.183_434_642_495_649_8, 0.525_532_409_916_329, 0.796_666_477_413_626_7, 0.960_289_856_497_536_2]; const W: [f64; 4] = [0.362_683_783_378_362, 0.313_706_645_877_887_3, 0.222_381_034_453_374_5, 0.101_228_536_290_376_3];
    points(zn, &std::env::var("QG_POINT").map_or(vec![], |v| v.split(',').filter(|x| !x.trim().is_empty()).map(|x| x.trim().parse().expect("QG_POINT - comma-separated numbers")).collect()), X, W)
}
/// QG_POINT - momenta of the nodes where the equation itself stands, f(z) - f(0) = 0; the intervals pass them by. Near zero one average over an interval leaves the shape of the functions arbitrary, and narrow intervals amplify the noise of S hundreds of thousands of times. Functions with poles near zero are needed (QG_POLES from 0.001), otherwise the amplification is 10^5.
fn points(all: &[f64], pts: &[f64], x: [f64; 4], w: [f64; 4]) -> (Vec<f64>, Vec<f64>) {
    #[allow(non_snake_case)] let (X, W) = (x, w); let is = |z: f64| pts.iter().any(|p| (p * p - z).abs() < 1e-9 * (1. + z)); let zn: Vec<f64> = all.iter().copied().filter(|z| *z == 0. || !is(*z)).collect(); let np = all.len() - zn.len(); assert_eq!(np, pts.len(), "QG_POINT: the functions have no such node");
    let n = 1 + 8 * (zn.len() - 1) + np; let mut z = vec![0.]; let mut l = vec![0.; all.len() * n]; l[0] = 1.;
    for (i, p) in all.iter().filter(|z| **z > 0. && is(**z)).enumerate() { let k = zn.len() + i; l[k * n + z.len()] = 1.; l[k * n] = -1.; z.push(*p); }
    for k in 1..zn.len() { let (c, h) = ((zn[k] + zn[k - 1]) / 2., (zn[k] - zn[k - 1]) / 2.); for i in 0..8 { let (x, w) = if i < 4 { (-X[3 - i], W[3 - i]) } else { (X[i - 4], W[i - 4]) }; let q = c + h * x; let g = h * w / (2. * q); l[k * n + z.len()] = g; l[k * n] -= g; z.push(q); } }
    (z, l)
}
/// State (u, w, C, D) from set f with n functions to the nodal set: values at the nodes are preserved.
pub fn nodal_from(zn: &[f64], y: &[f64], n: usize, f: &dyn Fn(f64) -> Vec<f64>) -> Vec<f64> { assert_eq!(y.len(), 2 + 2 * n); let mut o = y[..2].to_vec(); for at in [2, 2 + n] { let v: Vec<f64> = zn.iter().map(|z| dot(&f(*z), &y[at..at + n])).collect(); o.extend(crate::tables::Nodal::coef(&v)); } o }
impl Const {
    #[allow(dead_code)]
    pub fn blank() -> Const { Const { m: HashMap::new(), zg: vec![], dl: 1., zn: vec![], skip: 0, lam: [1.; 2], fix: None, fine: 1., flu: 0., exp: false, su: 1., tail: 1., soft: vec![], mix: 1., even: false } }
    /// Settings on which the answer depends: printed at the start of each calculation.
    pub fn settings(&self, raw: &std::path::Path) { let n = crate::tables::NODAL.get(); println!("settings: nodes {NP}, functions {NB}, edge {:?}, QG_NODAL {}, poles {:?}, QG_LOG {}, QG_SPLINE {}, even {}, QG_FINE {}, QG_WIDE {}, XS {}, kernels {}, tail from z = {}, {}", n.map(|n| n.edge), n.map_or("-".into(), |n| if n.low > 0. { format!("{},{},{}", n.l, n.h, n.low) } else { format!("{},{}", n.l, n.h) }), n.map_or(&[][..], |n| &n.pole), logs() as u8, (c2() && self.even) as u8, self.even, crate::engine::fine(), crate::engine::wide(), self.xs(), raw.display(), crate::far::skip(), ["QG_ZERO", "QG_DROP", "QG_POINT", "QG_TILT"].map(|v| format!("{v} {}", std::env::var(v).unwrap_or("-".into()))).join(", ")); }
    /// Curvature factor of the spheres with which the constants were assembled: line XS, former files do not have it - then QG_XS. A mismatch with QG_XS spoils S near p = 0.
    pub fn xs(&self) -> f64 { let e = std::env::var("QG_XS").ok().map(|v| v.parse::<f64>().unwrap()); let c = self.m.get("XS").map(|v| v[0]); if let (Some(e), Some(c)) = (e, c) { assert!(e == c, "QG_XS = {e}, but the constants were assembled with {c}"); } c.or(e).unwrap_or(1.) }
    pub fn load(f: &std::path::Path) -> Const {
        let s = std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{}: {e}", f.display()));
        let m: HashMap<_, _> = s.lines().map(|l| { let mut w = l.split(' '); (w.next().unwrap().to_string(), w.map(|x| x.parse().unwrap()).collect::<Vec<f64>>()) }).collect();
        let (a, b) = (1e-3f64.ln(), 1e8f64.ln());
        let dl = (b - a) / (NZ - 2) as f64;
        let mut zg = vec![0.];
        zg.extend((0..NZ - 1).map(|i| (a + dl * i as f64).exp()));
        let mut zn = vec![0.]; zn.extend(&m["P2"]);
        let mut m = m; if crate::quick::dens().is_some() { m.insert("B".into(), vec![crate::quick::FAR_B]); } if cfg!(feature = "nodal") { nodal(&mut m, &own(&zn)); }
        Const { m, zg, dl, zn, skip: 0, lam: [1.; 2], fix: None, fine: 1., flu: 0., exp: false, su: 1., tail: 1., soft: vec![], mix: 1., even: false }
    }
    pub fn g(&self, k: &str) -> &[f64] { self.m.get(k).unwrap_or_else(|| panic!("no {k} in const.txt")) }
    /// Into the loops goes C_l(z) = C(0) + l (C(z) - C(0)), the same for D (lam = [l_C, l_D]): 1 - functions, 0 - the numbers C(0), D(0). All phi_i(0) = 1, so on the coefficients this is a linear map.
    pub fn case(&self, x: &[f64]) -> Case { let mut q = x.to_vec(); for (at, l) in [(2, self.lam[0]), (2 + NB, self.lam[1])] { let s: f64 = x[at..at + NB].iter().sum(); for v in &mut q[at..at + NB] { *v *= l; } q[at] += (1. - l) * s; } Case::new(self.su * q[0], q[1], &q[2..2 + NB], &q[2 + NB..]) }
    /// Both functions are replaced by numbers: only spheres are needed, S(p) = S(0).
    pub fn flat(&self) -> bool { self.lam == [0.; 2] }
    /// Values on the grid that the loops see.
    pub fn eff(&self, f: &[f64], i: usize) -> Vec<f64> { f.iter().map(|x| self.lam[i] * x + (1. - self.lam[i]) * f[0]).collect() }
    /// Basis coefficients from values at the nodes FZ.
    fn coef(&self, y: &[f64]) -> [f64; NB] { let (fa, n) = (self.g("FA"), y.len()); std::array::from_fn(|i| dot(&fa[i * n..(i + 1) * n], y)) }
    /// Fit of a function on the grid ZG by the basis (z <= 150); the second number is the largest discrepancy.
    pub fn fit(&self, f: &[f64]) -> ([f64; NB], f64) {
        let p = Pchip::new(&self.zg, f);
        let y: Vec<f64> = self.g("FZ").iter().map(|z| p.at(*z)).collect();
        let c = self.coef(&y);
        let fb = self.g("FB");
        (c, y.iter().enumerate().map(|(j, v)| (dot(&fb[j * NB..(j + 1) * NB], &c) - v).abs()).fold(0., f64::max))
    }
    /// S at arbitrary z: interpolation over nodes, 1/z beyond the last node. i - which function (0 - C, 1 - D): a number coupling takes only S(0).
    pub fn ext(&self, s: &[f64], z: &[f64], i: usize) -> Vec<f64> {
        if self.lam[i] == 0. { return vec![s[0]; z.len()]; }
        let run = |keep: &dyn Fn(usize) -> bool| -> Vec<f64> { let cut = |v: &[f64]| -> Vec<f64> { v.iter().enumerate().filter(|(i, _)| keep(*i)).map(|x| *x.1).collect() }; let (mut x, y) = (cut(&self.zn), cut(s)); let x2 = x[2.min(x.len() - 1)]; let five = ln().then(|| (near5(&x, &y), x[4])); let near = if x[0] == 0. && x.len() > 3 && logs() { Some(near(&x, &y)) } else { None }; let zm = x[x.len() - 1]; let c2 = self.even && c2(); let go = |v: f64| if c2 { v / (v + 8.) } else { v }; for v in &mut x { *v = go(*v); } let p = if c2 { Pchip::spline(&x, &y) } else if self.even { Pchip::smooth(&x, &y) } else { Pchip::new(&x, &y) }; z.iter().map(|&v| if let Some((c, _)) = five.filter(|c| v > 0. && v < c.1) { c.iter().zip(logs5(v)).map(|(a, b)| a * b).sum() } else if let (Some(c), true) = (&near, v > 0. && v < x2) { y[0] + v * (c[0] + c[1] * v.ln() + c[2] * v) } else if v > zm { p.at(go(zm)) * if self.tail == 1. { zm / v } else { (zm / v).powf(self.tail) } } else { p.at(go(v)) }).collect() };
        let full = run(&|i| self.skip == 0 || i != self.skip); if self.soft.is_empty() || self.mix == 1. { return full; }
        full.iter().zip(run(&|i| !self.soft.contains(&i))).map(|(a, b)| self.mix * a + (1. - self.mix) * b).collect()
    }
    /// 2 z dF/dz on the grid: second difference in ln z, like numpy.gradient.
    pub fn grad(&self, f: &[f64]) -> Vec<f64> {
        let mut o = vec![0.; NZ];
        o[1] = 2. * (f[2] - f[1]) / self.dl; o[NZ - 1] = 2. * (f[NZ - 1] - f[NZ - 2]) / self.dl;
        for i in 2..NZ - 1 { o[i] = (f[i + 1] - f[i - 1]) / self.dl; }
        o
    }
    /// F(z e^{-n dl}): shift by n nodes; below the first node - a straight line between z = 0 and the first node.
    pub fn shift(&self, f: &[f64], n: usize) -> Vec<f64> { (0..NZ).map(|j| if j == 0 { f[0] } else if j > n { f[j - n] } else { f[0] + (f[1] - f[0]) * (-(((n + 1 - j) as f64) * self.dl)).exp() }).collect() }
}

/// QG_ZERO = n: S at p = 0 is a polynomial continuation over the first n nodes p, QG_ZERO = ln: by the form 1, z, z ln z, z^2, z^2 ln z over the first five, and not from the spheres. The spheres give it by a fit in curvature and err when C(z) changes sharply near z = 0.
fn zero() -> usize { static S: std::sync::OnceLock<usize> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_ZERO").map_or(0, |v| if v == "ln" || v.starts_with("reg") { 0 } else { v.parse().expect("QG_ZERO - a number, ln, reg or reg0") })) }
/// QG_ZERO=ln: the fit in sphere curvature does not converge when C(z), D(z) are steep near zero (S_D(0) erred by 0.4), while this form predicts S at an unused point p = 0.07 to 0.001. Nodes no farther than p = 0.3 are needed, some of them without functions (QG_DROP): functions at five nodes near zero make the set degenerate.
fn ln() -> bool { static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_ZERO").is_ok_and(|v| v == "ln")) }
/// QG_ZERO=reg: near zero (z + eps) D' = F, the singular point of the equation is z = -eps (Out::eps). At eps > 0 the condition S_D(0) = 0 holds by itself and sets nothing, at each s there is a line of solutions. The point on it is chosen by Re g(-eps) = 0, g = (z + eps) S_D/z: D has no real part at ln(z + eps).
/// Therefore in place of S_D(0) stands Re g(-eps): as eps -> 0 it is S_D(0), on a solution both are zero. S_C(0) is taken with the term 1/(z + eps): C receives from D a term with D'. The Jacobian of the point (point::slopes) accounts for the dependence of eps on the state, the others do not.
/// Only for a fixed point. At nonzero rate of D the condition is different: (z + eps) S_D = z S_F + 960 pi^2 eps dD/dt and S_F(-eps) = 960 pi^2 (dD/dt)(-eps), and eps itself depends on the coupling rates; therefore the exponents and det A are not computed in this mode (point::finish).
pub fn regular() -> bool { static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_ZERO").is_ok_and(|v| v.starts_with("reg"))) }
/// QG_ZERO=reg1: like reg0, but S_C(0) is taken by logs::Prep::near (the exact non-smooth terms and the form z C^2), not by the general fit.
/// QG_ZERO=reg0: the same for points mu = 0 at any sign of eps. At mu = 0 D is smooth at z = -eps, so S_C does not contain 1/(z + eps), and this term is not fitted: at eps smaller than the first node it is indistinguishable from the others. At eps < 0 the point z = -eps lies inside the region, and Re g = 0 there is the condition of smoothness of D, without continuation. Points with mu not equal to zero are then wrong.
pub fn plain() -> bool { static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_ZERO").is_ok_and(|v| v == "reg0" || v == "reg1" || v == "regt")) }
/// QG_ZERO=regt: a flow, not a fixed point. The rates C(0) and D(0) are the continuation of S from the nodes to zero; there is no condition Re g(-eps) = 0. The initial problem is well posed this way at eps < 0: for D the transport speed in z is 2 (z + eps), in the descent near z = 0 it is directed outward, and no data beyond the edge are needed.
pub fn moving() -> bool { static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_ZERO").is_ok_and(|v| v == "regt")) }
/// Nodes in the fit near zero: NEAR for S_D, the first BEND for S_C. With nine (up to p = 0.52) six functions do not describe S_C of solutions with a C peak near p = 0.3: it does not fit to within 4 at s = 0.0086, and in place of S_C(0) = 1.3 one gets -0.3, its own on each node set. S_D fits to within 0.4, and at large eps it needs a long segment.
pub const NEAR: usize = count(option_env!("QG_NEAR"), 9);
const BEND: usize = 7;
/// Weights of S at the first nodes giving S_C(0) and Re g(-eps): fit with weights. g = 1, z, z ln z, z^2, z^2 ln z, z^3; S_C also has 1/(z + eps) and no z^3.
/// The term z ln z is real: it is given by the ghosts (-2/a in S_D, +4/a in S_C, a - regulator factor) and the regulator slope near zero. Therefore g(-eps) is complex, and there is no function D smooth at -eps; only the real part is zeroed, this is the choice of a point on the line of solutions.
pub fn smooth(z: &[f64], e: f64) -> [[f64; NEAR]; 2] { if !moving() && narrow(z, e) { static O: std::sync::Once = std::sync::Once::new(); O.call_once(|| eprintln!("WARNING: |eps| = {:.4} beyond the last node of the fit near zero ({:.4}): Re g(-eps) is a continuation, the S_D error is amplified hundreds of times. There are now more nodes near zero - build with a larger QG_NEAR", e.abs(), z[NEAR - 1])); } if moving() { onto(z) } else if plain() { smooth0(z, e) } else { smooth1(z, e) } }
/// The fit over the first NEAR nodes does not reach z = |eps|. NEAR is a number of nodes, not a length: with nine on a set refined down to p = 0.13 the solution a = 2.5 (eps = -0.073) did not converge, and with sixteen it converged at once.
fn narrow(z: &[f64], e: f64) -> bool { e.abs() > z[NEAR - 1] }
/// Weights of continuation to zero by the functions 1, z, z ln z, z^2, z^2 ln z over all fit nodes, the same for S_C and S_D.
pub fn onto(z: &[f64]) -> [[f64; NEAR]; 2] { const M: usize = 5; let top = z[NEAR - 1]; let rows: [([f64; M], f64); NEAR] = std::array::from_fn(|i| (logs5(z[i] / top), (0.003 + 0.1 * z[i]).powi(-2))); let mut a: Vec<Vec<f64>> = (0..M).map(|i| (0..M).map(|j| rows.iter().map(|r| r.1 * r.0[i] * r.0[j]).sum()).collect()).collect(); let mut v = vec![0.; M]; v[0] = 1.; solve(&mut a, &mut v); [rows.map(|r| r.1 * r.0.iter().zip(&v).map(|(a, b)| a * b).sum::<f64>()); 2] }
fn smooth1(z: &[f64], e: f64) -> [[f64; NEAR]; 2] {
    assert!(e > 0., "QG_ZERO=reg: eps = {e} - singular point inside the region"); assert!(z[NEAR - 1] < 0.4 && z[BEND - 1] < 0.13, "QG_ZERO=reg: ninth node beyond p = 0.63 or seventh beyond 0.36"); const M: usize = 6; let top = z[NEAR - 1];
    let g = |x: f64| -> [f64; M] { let l = x.abs().ln(); [1., x, x * l, x * x, x * x * l, x * x * x] };   // at x < 0 - the real part
    [0, 1].map(|d| { let row = |z: f64| -> [f64; M] { let v = g(z / top); if d == 0 { [e / (z + e), v[0], v[1], v[2], v[3], v[4]] } else { v.map(|v| v * z / (z + e)) } };
        let at: [f64; M] = if d == 0 { [1., 1., 0., 0., 0., 0.] } else { g(-e / top) }; let a: [[f64; M]; NEAR] = std::array::from_fn(|i| row(z[i])); let q: [f64; NEAR] = std::array::from_fn(|i| if d == 0 && i >= BEND { 0. } else { (0.003 + 0.1 * z[i]).powi(-2) });
        let mut m: Vec<Vec<f64>> = (0..M).map(|i| (0..M).map(|j| (0..NEAR).map(|k| q[k] * a[k][i] * a[k][j]).sum()).collect()).collect(); let mut v = at.to_vec(); solve(&mut m, &mut v); std::array::from_fn(|k| q[k] * (0..M).map(|i| a[k][i] * v[i]).sum::<f64>()) })
}
/// smooth for QG_ZERO=reg0. S_D is sought as m z/(z + eps) + z h(z), h = (g(z) - g(-eps))/(z + eps) smooth; the second answer is m divided by y = (z_k + eps)/z_k of the node k nearest to -eps, if |y| < 1.
/// m = Re g(-eps) itself vanishes at node z_k = -eps for any S, and Newton converges to the false eps = -z_k. Divided by y there it is S_D(z_k) minus the continuation of z h from the other nodes. When k changes the quantity changes its factor by a jump, its zero is the same.
fn smooth0(z: &[f64], e: f64) -> [[f64; NEAR]; 2] {
    assert!(z[NEAR - 1] < 0.4 && z[BEND - 1] < 0.13, "QG_ZERO=reg0: ninth node beyond p = 0.63 or seventh beyond 0.36"); let top = z[NEAR - 1]; let y: Vec<f64> = z[..NEAR].iter().map(|z| (z + e) / z).collect(); let k = (0..NEAR).min_by(|i, j| y[*i].abs().total_cmp(&y[*j].abs())).unwrap(); let big = if y[k].abs() < 1. { y[k] } else { 1. };
    [0, 1].map(|d| { let rows: Vec<(Vec<f64>, f64)> = (0..if d == 0 { BEND } else { NEAR }).map(|i| { let r = if d == 0 { let (x, l) = (z[i] / top, (z[i] / top).ln()); vec![1., x, x * l, x * x, x * x * l] } else { let mut r = vec![if i == k && big != 1. { 1. } else { big / y[i] }]; r.extend(ratio(z[i] / top, -e / top).map(|v| v * z[i] / top)); r }; (r, (0.003 + 0.1 * z[i]).powi(-2)) }).collect();
        let m = rows[0].0.len(); let mut a: Vec<Vec<f64>> = (0..m).map(|i| (0..m).map(|j| rows.iter().map(|r| r.1 * r.0[i] * r.0[j]).sum()).collect()).collect(); let mut v = vec![0.; m]; v[0] = 1.; solve(&mut a, &mut v); std::array::from_fn(|k| rows.get(k).map_or(0., |r| r.1 * r.0.iter().zip(&v).map(|(a, b)| a * b).sum::<f64>())) })
}
/// (f(x) - f(y))/(x - y) for f = x, x ln|x|, x^2, x^2 ln|x|, x^3; x > 0, y of any sign, near x = y - the derivative.
pub fn ratio(x: f64, y: f64) -> [f64; 5] {
    let l = |x: f64| if x == 0. { 0. } else { x.abs().ln() }; let q = if (x - y).abs() < 1e-3 * x { let t = (y - x) / x; if t == 0. { 1. } else { t.ln_1p() / t } } else { x * (l(y) - l(x)) / (y - x) };   // x (ln y - ln x)/(y - x)
    let r = y / x * q + l(x);                                         // (y ln y - x ln x)/(y - x) = ln x + y (ln y - ln x)/(y - x)
    [1., r, x + y, y * r + x * l(x), x * x + x * y + y * y]
}
fn logs5(z: f64) -> [f64; 5] { let l = z.ln(); [1., z, z * l, z * z, z * z * l] }
/// Weights of S at the first five nodes giving S(0). S(0) remains linear in S, and the responses are computed with the same weights.
fn pull(z: &[f64]) -> [f64; 5] { let q: Vec<_> = z[..5].iter().map(|z| logs5(*z)).collect(); assert!(q[4][1] < 0.17, "QG_ZERO=ln: fifth node beyond p = 0.41"); let mut a: Vec<Vec<f64>> = (0..5).map(|k| q.iter().map(|r| r[k]).collect()).collect(); let mut v = vec![1., 0., 0., 0., 0.]; solve(&mut a, &mut v); std::array::from_fn(|i| v[i]) }
/// Coefficients of the same form by S(0) and four nodes.
fn near5(x: &[f64], y: &[f64]) -> [f64; 5] { let mut a: Vec<Vec<f64>> = (1..5).map(|i| logs5(x[i])[1..].to_vec()).collect(); let mut v: Vec<f64> = (1..5).map(|i| y[i] - y[0]).collect(); solve(&mut a, &mut v); [y[0], v[0], v[1], v[2], v[3]] }
/// Full S (metric + matter) at zero coupling derivatives and the response to them.
pub struct Lin { pub s: [f64; NS], pub b: [[f64; NY]; NS] }
pub fn linear(k: &Const, o: &Out, mat: &[f64]) -> Lin { lin(k, o, mat, regular()) }
fn lin(k: &Const, o: &Out, mat: &[f64], reg: bool) -> Lin {
    let (f2, f3, low, p2) = (k.g("FIT2"), k.g("FIT3"), k.g("LOW"), k.g("P2")); let cut = crate::far::skip(); let zero = zero(); let pull = ln().then(|| pull(p2)); let reg = reg.then(|| smooth(p2, o.eps));
    if reg.is_some() { assert!((0..18).all(|i| low[i] == (i % 7 == 0) as u8 as f64), "QG_ZERO=reg: LOW is not identity (constants are needed with --rawlow 1)"); }   // otherwise the first nodes would mix with g(-eps)
    let mut col = [[0f64; NW]; NS];
    for r in 0..NW {
        let dd = |f: &[f64], j: usize| -> f64 { let (mut s, mut e) = (0f64, 0f64); for i in 0..11 { let y = o.s[j][i][r]; let p = f[i] * y; let q = f[i].mul_add(y, -p); let t = s + p; let b = t - s; e += (s - (t - b)) + (p - b) + q + f[i] * o.sc[j][i][r]; s = t; } s + e };   // the fit amplifies the trace error 2e10 times, therefore without rounding
        let (c2, c3): ([f64; 3], [f64; 3]) = (std::array::from_fn(|i| dd(&f2[11 * i..11 * i + 11], 0)), std::array::from_fn(|i| dd(&f3[11 * i..11 * i + 11], 1)));
        let mf = 3. * c2[1] + o.x[0][r];
        col[2 * NP][r] = mf; col[2 * NP + 1][r] = 2. * c2[0] + o.x[3][r];
        for (at, wv, a, b, m0) in [(0, 1, 16., -mf / 8., 2. * c3[2] + o.x[1][r]), (NP, 0, 240., mf / 24., 90. * (c2[2] - c3[2] / 9.) + o.x[2][r])] {
            let v: Vec<f64> = p2.iter().enumerate().map(|(i, q)| if *q >= cut { 0. } else { a * (o.t[i][wv][r] + b * q) / (q * q) }).collect();   // beyond the boundary cut there are no tables, the loops are added by far::patch
            let m0 = if let Some(w) = &reg { w[at / NP].iter().zip(&v).map(|(a, b)| a * b).sum() } else if let Some(w) = &pull { w.iter().zip(&v).map(|(a, b)| a * b).sum() } else if zero > 0 { (0..zero).map(|i| v[i] * (0..zero).filter(|j| *j != i).map(|j| p2[j] / (p2[j] - p2[i])).product::<f64>()).sum() } else { m0 };
            col[at][r] = m0;
            for i in 0..NP - 1 { col[at + 1 + i][r] = if i < 3 { m0 + (0..6).map(|l| low[6 * i + l] * (v[l] - m0)).sum::<f64>() } else { v[i] }; }
        }
    }
    if let Some(n) = &o.near { for r in 0..NW { let v: [f64; 2 * NEAR + 2] = std::array::from_fn(|i| if i % (NEAR + 1) == 0 { 0. } else { col[if i > NEAR { NP + i - NEAR - 1 } else { i }][r] }); col[0][r] = n.at(&v[..NEAR + 1], &v[NEAR + 1..]) - if r == 0 { 0. } else { n.k }; } col[NP][0] -= n.e; }
    let mut l = Lin { s: [0.; NS], b: [[0.; NY]; NS] };
    for i in 0..NS { l.s[i] = col[i][0]; l.b[i].copy_from_slice(&col[i][1..]); }
    for i in 0..2 * NP { l.s[i] += mat[2 + i]; } if let Some(w) = &reg { for (d, w) in w.iter().enumerate() { if d == 0 { if let Some(n) = &o.near { l.s[0] += n.at(&mat[2..], &mat[2 + NP..]) - n.k - mat[2]; continue; } } l.s[d * NP] += w.iter().zip(&mat[3 + d * NP..]).map(|(a, b)| a * b).sum::<f64>() - mat[2 + d * NP]; } }   // the same weights for matter: separately g(-eps) is not defined
    l.s[2 * NP] += mat[1]; l.s[2 * NP + 1] += mat[0];
    for (at, q) in [(0, k.lam[0]), (NP, k.lam[1])] { if q == 0. { for i in 1..NP { l.s[at + i] = l.s[at]; l.b[at + i] = l.b[at]; } } }   // a number coupling stays a number on the whole grid
    for r in l.b.iter_mut() { for (at, q) in [(1, k.lam[0]), (1 + NB, k.lam[1])] { let b0 = r[at]; for v in &mut r[at + 1..at + NB] { *v = q * *v + (1. - q) * b0; } } }   // response to coupling derivatives: the same map
    l
}

/// QG_LOG=1: on the first two intervals S = S(0) + a z + b z ln z + c z^2 through the three nearest nodes: near zero S contains z ln z, a smooth curve does not convey it.
fn logs() -> bool { static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_LOG").map_or(cfg!(feature = "nodal"), |v| v == "1")) }
fn near(x: &[f64], y: &[f64]) -> [f64; 3] { let mut a: Vec<Vec<f64>> = (1..4).map(|i| vec![1., x[i].ln(), x[i]]).collect(); let mut v: Vec<f64> = (1..4).map(|i| (y[i] - y[0]) / x[i]).collect(); solve(&mut a, &mut v); [v[0], v[1], v[2]] }
/// QG_SPLINE=1: S between nodes is a spline with a continuous second derivative in t = z/(z + 8) instead of a cubic with slopes from three nodes (only together with even).
fn c2() -> bool { static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_SPLINE").map_or(cfg!(feature = "nodal"), |v| v == "1")) }
/// Past state in its own system z = p^2/k^2.
#[derive(Clone)]
pub struct Field { pub w: f64, pub c: Vec<f64>, pub d: Vec<f64> }
/// Trajectory: f[0] - last accepted node, f[1..] - previous ones; hist - (t, U), U = M_U/128 pi^2; mode - contribution of the growing mode to du/dln k at the start: (amplitude Re, Im, exponent Re, Im).
#[derive(Clone)]
pub struct State { pub name: String, pub t: f64, pub u: f64, pub f: Vec<Field>, pub s: Vec<Sig>, pub mode: Vec<[f64; 4]>, pub hist: Vec<(f64, f64)>, pub ex: Option<Vec<[f64; NX]>>, pub end: Option<String>, pub it: usize, pub det: f64 }
pub type Sig = [f64; NS];
pub const NX: usize = 2 + 2 * NB;                                        // u, w, coefficients C and D

const FC: f64 = 576. * PI * PI;
const FD: f64 = 960. * PI * PI;
const FW: f64 = 96. * PI * PI;
const FU: f64 = 128. * PI * PI;
/// Residual weights: S in units of coupling rates, D is one to one and a half orders smaller than C.
fn wt(i: usize) -> f64 { if i < NP { 1. / FC } else if i < 2 * NP { 30. / FD } else if i == 2 * NP { 30. / FW } else { 10. / FU } }
/// S_D(0) is the coefficient of curvature squared in the fit of the traces on the spheres. The fit amplifies the trace error 90 (sum |FIT2| + sum |FIT3|/9) times: 2e10 at b = -999, 1.4e12 at b = -1 (there the fit has a logarithm). The trace error from rounding is up to 3e-14.
pub fn noise(k: &Const) -> f64 { let s = |n: &str| k.g(n)[2 * k.g(n).len() / 3..].iter().map(|x| x.abs()).sum::<f64>(); 90. * (s("FIT2") + s("FIT3") / 9.) * 3e-14 }
/// Default Newton tolerance: not below the noise of S_D(0) in residual units, otherwise the step is not accepted because of rounding.
pub fn tol(k: &Const) -> f64 { (noise(k) * wt(NP)).max(1e-6) }
const XS: [f64; NX] = { let mut a = [0.05; NX]; a[0] = 0.05; a[1] = 0.01; let mut i = 2 + NB; while i < NX { a[i] = 0.007; i += 1; } a };
/// u - U on the slow manifold: -4u + 4U = u' (the prime is d/dln k), u = U - U'/4 + U''/16. The derivatives are taken of U, not of u: a difference in u itself gives a feedback with amplification ~ 1/4h.
/// U also depends weakly on u, so the difference nodes are spaced no less than 0.12 in t at any step: the amplification does not grow as h -> 0.
fn slow(s: &State, t: f64) -> f64 {
    let n = s.hist.len();
    let j = if n > 1 { (0.12 / (s.hist[n - 1].0 - s.hist[n - 2].0)).ceil() as usize } else { 1 };
    if n < 2 * j + 1 { return s.mode.iter().map(|[a, b, p, q]| { let (sn, cs) = (q * t).sin_cos(); -(p * t).exp() * (a * cs - b * sn) / 4. }).sum(); }
    let [(t0, a), (t1, b), (t2, c)] = [s.hist[n - 1 - 2 * j], s.hist[n - 1 - j], s.hist[n - 1]];
    let (d1, d2) = ((b - a) / (t1 - t0), (c - b) / (t2 - t1));
    let q = (d2 - d1) / (t2 - t0);
    (d2 + q * (2. * t - t1 - t2)) / 4. + q / 8.
}
/// One stage: C = c0 + g ext(S_C)/576 pi^2, D = d0 - g ext(S_D)/960 pi^2 (g = 0 - the state is given).
struct Stage { g: f64, w0: f64, us: f64, c0: Vec<f64>, d0: Vec<f64> }
impl Stage {
    fn field(&self, k: &Const, s: &Sig) -> Field {
        let (a, b) = (k.ext(&s[..NP], &k.zg, 0), k.ext(&s[NP..2 * NP], &k.zg, 1));
        Field { w: (self.w0 + self.g * s[2 * NP] / FW) / (1. - 2. * self.g), c: self.c0.iter().zip(&a).map(|(x, y)| x + self.g / FC * y).collect(), d: self.d0.iter().zip(&b).map(|(x, y)| x - self.g / FD * y).collect() }
    }
    /// Couplings (u, w, C, D), derivatives (w', C', D') in ln k at constant z in the basis and the fit error.
    fn maps(&self, k: &Const, s: &Sig) -> ([f64; NX], [f64; NY], f64) {
        let f = self.field(k, s);
        let (a, b) = (k.ext(&s[..NP], &k.zg, 0), k.ext(&s[NP..2 * NP], &k.zg, 1));
        let (gc, gd) = (k.grad(&f.c), k.grad(&f.d));
        let ((cc, e), (cd, _)) = (k.fit(&f.c), k.fit(&f.d));
        let dc = k.fit(&gc.iter().zip(&a).map(|(x, y)| x - y / FC).collect::<Vec<_>>()).0;
        let dd = k.fit(&gd.iter().zip(&b).map(|(x, y)| x + y / FD).collect::<Vec<_>>()).0;
        let (mut x, mut d) = ([0.; NX], [0.; NY]);
        x[0] = s[2 * NP + 1] / FU + self.us; x[1] = f.w; x[2..2 + NB].copy_from_slice(&cc); x[2 + NB..].copy_from_slice(&cd);
        d[0] = -2. * f.w - s[2 * NP] / FW; d[1..1 + NB].copy_from_slice(&dc); d[1 + NB..].copy_from_slice(&dd);
        (x, d, e)
    }
    /// Derivatives of maps in S (almost constant: the map is piecewise linear).
    fn jac(&self, k: &Const, s: &Sig) -> (Vec<[f64; NS]>, Vec<[f64; NS]>) {
        let (x0, d0, _) = self.maps(k, s);
        let (mut a, mut b) = (vec![[0.; NS]; NX], vec![[0.; NS]; NY]);
        for j in 0..NS { let h = 1e-4 / wt(j); let mut q = *s; q[j] += h; let (x, d, _) = self.maps(k, &q); for i in 0..NX { a[i][j] = (x[i] - x0[i]) / h; } for i in 0..NY { b[i][j] = (d[i] - d0[i]) / h; } }
        (a, b)
    }
}
fn total(l: &Lin, d: &[f64; NY]) -> Sig { std::array::from_fn(|i| l.s[i] + dot(&l.b[i], d)) }

struct Work { st: Stage, s: Sig, xs: Vec<[f64; NS]>, ds: Vec<[f64; NS]>, last: Option<([f64; NX], Lin)>, ok: bool, bad: bool, it: usize, new: usize, fit: f64, best: f64 }
/// Solution of S = Eng(x(S), dot(S)) for all trajectories at once. The Jacobian of the engine in the couplings is differences at the first call, then Broyden corrections; the response to coupling derivatives is exact.
fn newton(k: &Const, e: &Engine, mat: &[f64], tr: &mut [State], wk: &mut [Work], tol: f64) {
    for it in 0..20 {
        let act: Vec<usize> = (0..wk.len()).filter(|&i| !wk[i].ok && !wk[i].bad).collect();
        if act.is_empty() { return; }
        std::thread::scope(|sc| { for w in wk.iter_mut().filter(|w| w.xs.is_empty() && !w.bad) { sc.spawn(move || { let (a, b) = w.st.jac(k, &w.s); w.xs = a; w.ds = b; }); } });
        let mp: Vec<_> = act.iter().map(|&i| wk[i].st.maps(k, &wk[i].s)).collect();
        let mut cs: Vec<Case> = mp.iter().map(|m| k.case(&m.0)).collect();
        let fresh: Vec<usize> = (0..act.len()).filter(|&j| tr[act[j]].ex.is_none()).collect();
        for &j in &fresh { for q in 0..NX { let mut x = mp[j].0; x[q] += 0.05 * XS[q]; cs.push(k.case(&x)); } }
        let o = e.eval_part(&cs, !k.flat(), true);
        let mut at = act.len();
        for (j, &i) in act.iter().enumerate() {
            let (t, w) = (&mut tr[i], &mut wk[i]);
            let block = at; if fresh.contains(&j) { at += NX; }
            if !o[j].ok { w.bad = true; continue; }
            let (x, d, fit) = mp[j];
            let l = linear(k, &o[j], mat);
            let y = total(&l, &d);
            let g: Sig = std::array::from_fn(|q| y[q] - w.s[q]);
            let r = (0..NS).fold(0f64, |a, q| a.max((g[q] * wt(q)).abs()));
            w.it = it + 1; w.fit = fit;
            if std::env::var("TRACE").is_ok() { let q = (0..NS).max_by(|&a, &b| (g[a] * wt(a)).abs().total_cmp(&(g[b] * wt(b)).abs())).unwrap(); eprintln!("{} t {:.3} it {it}: residual {r:.2e} in {q}; Jacobian {}", t.name, t.t, if t.ex.is_none() { "new" } else { "Broyden" }); }
            if !r.is_finite() || r > 1e6 { w.bad = true; continue; }
            if t.ex.is_none() {
                let b: Vec<Sig> = (0..NX).map(|q| total(&linear(k, &o[block + q], mat), &d)).collect();
                t.ex = Some((0..NS).map(|a| std::array::from_fn(|q| (b[q][a] - y[a]) / (0.05 * XS[q]))).collect());
            } else if let Some((x0, l0)) = &w.last {
                let y0 = total(l0, &d);
                let dx: [f64; NX] = std::array::from_fn(|q| (x[q] - x0[q]) / XS[q]);
                let n2 = dot(&dx, &dx);
                if n2 > 1e-16 { for (a, row) in t.ex.as_mut().unwrap().iter_mut().enumerate() { let p: f64 = y[a] - y0[a] - (0..NX).map(|q| row[q] * (x[q] - x0[q])).sum::<f64>(); for q in 0..NX { row[q] += p * dx[q] / n2 / XS[q]; } } }
            }
            if r < tol { w.ok = true; w.s = y; w.last = Some((x, l)); continue; }
            let slow = r > 0.3 * w.best && it > 2;
            w.best = w.best.min(r);
            if slow && !fresh.contains(&j) && it - w.new >= 3 { t.ex = None; w.xs.clear(); w.new = it; w.last = None; continue; }   // converges poorly: the Jacobian anew at this same point
            let ex = t.ex.as_ref();
            if let Some(ex) = ex {                               // (I - E_x X_S - B D_S) delta = g
                let mut m: Vec<Vec<f64>> = (0..NS).map(|a| (0..NS).map(|b| (a == b) as u8 as f64 - (0..NX).map(|q| ex[a][q] * w.xs[q][b]).sum::<f64>() - (0..NY).map(|q| l.b[a][q] * w.ds[q][b]).sum::<f64>()).collect()).collect();
                for a in 0..NS { for b in 0..NS { m[a][b] *= wt(a) / wt(b); } }
                let mut v: Vec<f64> = (0..NS).map(|a| g[a] * wt(a)).collect();
                solve(&mut m, &mut v);
                let big = v.iter().fold(0f64, |a, b| a.max(b.abs()));
                let c = if big > 3. { 3. / big } else { 1. };     // Newton step limit
                for a in 0..NS { w.s[a] += c * v[a] / wt(a); }
            }
            w.last = Some((x, l));
        }
    }
}
fn work(st: Stage, s: Sig) -> Work { Work { st, s, xs: vec![], ds: vec![], last: None, ok: false, bad: false, it: 0, new: 0, fit: 0., best: f64::MAX } }
/// det(I - dF/d dot) of the equation for the coupling derivatives at a constant state: zero - degeneracy (singular line of the flow).
fn closure(k: &Const, l: &Lin, f: &Field) -> f64 {
    let st = Stage { g: 0., w0: f.w, us: 0., c0: f.c.clone(), d0: f.d.clone() };
    let (_, ds) = st.jac(k, &l.s);
    let mut m: Vec<Vec<f64>> = (0..NY).map(|a| (0..NY).map(|b| (a == b) as u8 as f64 - (0..NS).map(|q| ds[a][q] * l.b[q][b]).sum::<f64>()).collect()).collect();
    let mut d = 1.;
    for i in 0..NY { let p = (i..NY).max_by(|&a, &b| m[a][i].abs().total_cmp(&m[b][i].abs())).unwrap(); if p != i { m.swap(i, p); d = -d; } d *= m[i][i]; for a in i + 1..NY { let f = m[a][i] / m[i][i]; for b in i..NY { m[a][b] -= f * m[i][b]; } } }
    d
}
const BDF: [(&[f64], f64); 3] = [(&[1.], 1.), (&[4. / 3., -1. / 3.], 2. / 3.), (&[18. / 11., -9. / 11., 2. / 11.], 6. / 11.)];
/// BDF stage: right-hand side from past nodes transported along p^2 = const.
fn stage(k: &Const, t: &State, m: usize, ord: usize) -> Stage {
    let h = m as f64 * k.dl;
    let (a, g) = BDF[ord.min(t.f.len()) - 1];
    let mut st = Stage { g: g * h, w0: 0., us: slow(t, t.t + h), c0: vec![0.; NZ], d0: vec![0.; NZ] };
    for (i, a) in a.iter().enumerate() { let f = &t.f[i]; st.w0 += a * f.w; for (x, y) in [(&mut st.c0, &f.c), (&mut st.d0, &f.d)] { for (p, q) in x.iter_mut().zip(k.shift(y, 2 * m * (i + 1))) { *p += a * q; } } }
    st
}
/// BDF step of order ord (as far as history allows), h = m dl; m = 0 - find S and u at the initial point.
pub fn step(k: &Const, e: &Engine, mat: &[f64], tr: &mut [State], m: usize, ord: usize, tol: f64, mut on: impl FnMut(&State, f64)) {
    let h = m as f64 * k.dl;
    let mk = |t: &State, again: bool| {
        if m == 0 { let f = &t.f[0]; return work(Stage { g: 0., w0: f.w, us: slow(t, t.t), c0: f.c.clone(), d0: f.d.clone() }, t.s[0]); }
        let st = stage(k, t, m, ord);
        let s = if t.s.len() > 1 && !again { std::array::from_fn(|q| 2. * t.s[0][q] - t.s[1][q]) } else { t.s[0] };
        work(st, s)
    };
    let mut wk: Vec<Work> = tr.iter().map(|t| mk(t, false)).collect();
    newton(k, e, mat, tr, &mut wk, tol);
    if wk.iter().any(|w| !w.ok) {                                // second attempt: from the past node and with a new Jacobian
        for (t, w) in tr.iter_mut().zip(wk.iter_mut()) { if !w.ok { let it = w.it; *w = mk(t, true); w.it = it; t.ex = None; } }
        newton(k, e, mat, tr, &mut wk, tol);
    }
    for (t, w) in tr.iter_mut().zip(wk) {
        t.it = w.it;
        if !w.ok { t.end = Some(if w.bad { "singular matrix or not a number".into() } else { format!("Newton did not converge: residual {:.1e}", w.best) }); continue; }
        let f = w.st.field(k, &w.s);
        let (x, l) = w.last.unwrap();
        t.u = x[0]; t.det = closure(k, &l, &f);
        if m > 0 { t.t += h; t.f.insert(0, f); t.f.truncate(3); t.s.insert(0, w.s); t.s.truncate(2); } else { t.s[0] = w.s; }
        t.hist.push((t.t, w.s[2 * NP + 1] / FU));
        on(t, w.fit);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn five_known() {                                            // the form with z ln z and z^2 ln z is restored exactly: S(0) by the nodes and the curve between them
        let z = [0.0025f64, 0.01, 0.0225, 0.04, 0.09, 0.16]; let f = |z: f64| if z == 0. { -292.4 } else { -292.4 + z * (90. + 130. * z.ln() - 400. * z + 700. * z * z.ln()) };
        let w = pull(&z); assert!((w.iter().sum::<f64>() - 1.).abs() < 1e-10); let s: f64 = w.iter().zip(&z).map(|(a, z)| a * f(*z)).sum(); assert!((s + 292.4).abs() < 1e-9, "{s}");
        let x: Vec<f64> = std::iter::once(0.).chain(z).collect(); let y: Vec<f64> = x.iter().map(|z| f(*z)).collect(); let c = near5(&x, &y);
        for v in [0.0004, 0.005, 0.03, 0.09] { let q: f64 = c.iter().zip(logs5(v)).map(|(a, b)| a * b).sum(); assert!((q - f(v)).abs() < 1e-9, "{v}: {q}"); }
    }
    #[test]
    fn near_zero() { let x = [0., 0.04, 0.16, 0.42, 1.]; let f = |z: f64| if z == 0. { -3. } else { -3. + z * (5. - 2. * z.ln() + 0.7 * z) }; let c = near(&x, &x.map(f)); for (a, b) in c.iter().zip([5., -2., 0.7]) { assert!((a - b).abs() < 1e-11); } }
    fn cst(lam: [f64; 2]) -> Const {                             // the curvature fits are random: the identities below do not depend on them
        let mut m = HashMap::new(); let mut q = 0.37f64;
        let mut r = |n: usize| -> Vec<f64> { (0..n).map(|_| { q = (q * 97.13 + 0.217).fract(); q - 0.5 }).collect() };
        for (k, n) in [("FIT2", 33), ("FIT3", 33), ("LOW", 18)] { m.insert(k.to_string(), r(n)); }
        m.insert("P2".into(), crate::tables::sample(NP)[1..].to_vec());
        let zg: Vec<f64> = (0..NZ).map(|i| i as f64).collect(); let mut zn = vec![0.]; zn.extend(&m["P2"]);
        Const { m, zg, dl: 1., zn, skip: 0, lam, fix: None, fine: 1., flu: 0., exp: false, su: 1., tail: 1., soft: vec![], mix: 1., even: false }
    }
    fn vecs() -> (Vec<f64>, Vec<f64>) { ((0..NX).map(|i| (i as f64 * 1.7).sin()).collect(), (0..NY).map(|i| (i as f64 * 0.9 + 0.3).cos()).collect()) }
    fn out() -> Out { let mut o = Out { t: vec![[[0.; NW]; 2]; NP - 1], s: [[[0.; NW]; 11]; 2], sc: [[[0.; NW]; 11]; 2], x: [[0.; NW]; 4], eps: 0., near: None, ok: true }; let mut q = 0.1f64; let mut r = || { q = (q * 61.7 + 0.411).fract(); q - 0.5 }; for a in o.t.iter_mut().flatten().flatten() { *a = r(); } for a in o.s.iter_mut().flatten().flatten() { *a = r(); } o }
    #[test]
    fn family_ends() {                                           // l = 1 changes nothing, l = 0 - one number C(0) = sum of the coefficients, D is not affected
        let (x, _) = vecs();
        assert_eq!(cst([1.; 2]).case(&x).a, Case::new(x[0], x[1], &x[2..2 + NB], &x[2 + NB..]).a);
        let a = cst([0., 1.]).case(&x).a; let s: f64 = x[2..2 + NB].iter().sum();
        assert!((a[3] - s).abs() < 1e-14 && a[4..3 + NB].iter().all(|v| *v == 0.) && a[3 + NB..] == x[2 + NB..]);
    }
    #[test]
    fn family_values() {                                         // the value C_l(z) = l C(z) + (1 - l) C(0) at any z
        let (x, _) = vecs(); let l = 0.3; let a = cst([l, 1.]).case(&x).a;
        for z in [0., 0.7, 5., 60.] { let f = |c: &[f64]| dot(&crate::tables::phi(z), c); let c0: f64 = x[2..2 + NB].iter().sum(); assert!((f(&a[3..3 + NB]) - l * f(&x[2..2 + NB]) - (1. - l) * c0).abs() < 1e-13); }
    }
    #[test]
    fn response_same_map() {                                     // response to the rates y after the map = former response to the mapped rates
        let (_, y) = vecs(); let (o, mat, l) = (out(), vec![0.; 2 + 2 * NP], [0.3, 0.6]);
        let (a, b) = (linear(&cst(l), &o, &mat), linear(&cst([1.; 2]), &o, &mat));
        let mut x = vec![0., y[0]]; x.extend(&y[1..]); let ym = cst(l).case(&x).y;
        for i in 0..NS { let (p, q) = (dot(&a.b[i], &y), dot(&b.b[i], &ym)); assert!((p - q).abs() < 1e-9 * (1. + q.abs()), "{i}: {p} {q}"); }
    }
    #[test]
    fn number_stays_number() {                                   // number coupling: S is the same at all nodes and beyond the grid
        let k = cst([0., 1.]); let l = linear(&k, &out(), &vec![0.3; 2 + 2 * NP]);
        assert!(l.s[..NP].iter().all(|v| *v == l.s[0])); let mut p = l.s[..NP].to_vec(); for (i, v) in p.iter_mut().enumerate().skip(1) { *v += 1e-13 * i as f64; } assert!(k.ext(&p, &[0., 3., 1e6], 0).iter().all(|v| *v == p[0]));   // also when the nodes differ at round-off level
        assert!(k.ext(&l.s[NP..2 * NP], &[1e6], 1)[0].abs() < 1e-3 * l.s[2 * NP - 1].abs()); assert!(l.s[NP + 1] != l.s[NP]);
    }
}

#[cfg(test)]
#[path = "flow_checks.rs"]
mod checks;
#[cfg(all(test, feature = "nodal"))]
mod nodal_tests {
    use super::*;
    /// Points 0.1 and 0.3 are the equation itself, the rest are intervals passing them by; without points the rows are the former ones.
    #[test]
    fn point_rows() {
        let zn = [0., 0.01, 0.04, 0.09, 0.25, 1., 4.]; let x = [0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975362]; let w = [0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763]; let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let (z, l) = points(&zn, &[0.1, 0.3], x, w); let n = z.len(); assert_eq!(n, 1 + 8 * 4 + 2); let f: Vec<f64> = z.iter().map(|z| 3. + 2. * z * (1. - 2. * z)).collect();   // f - f(0) = 2 z C', C = z - z^2
        assert_eq!(dot(&l[..n], &f), 3.); for (k, p) in [(5, 0.01f64), (6, 0.09)] { assert!((dot(&l[k * n..(k + 1) * n], &f) - 2. * p * (1. - 2. * p)).abs() < 1e-14); } let c = |z: f64| z - z * z; let e = [0., 0.04, 0.25, 1., 4.]; for k in 1..5 { assert!((dot(&l[k * n..(k + 1) * n], &f) - c(e[k]) + c(e[k - 1])).abs() < 1e-12, "{k}"); }
        assert_eq!(cells(&zn), points(&zn, &[], x, w));
    }
    #[test]
    fn window() { let z: Vec<f64> = (0..NEAR).map(|i| (0.13 * (i + 1) as f64 / NEAR as f64).powi(2)).collect(); assert!(narrow(&z, 0.0733) && narrow(&z, -0.0733) && !narrow(&z, 0.0139)); }
    /// S_D = z g/(z + eps) and S_C with the term 1/(z + eps): the weights give Re g(-eps) and S_C(0) exactly if g is from the smooth set.
    #[test]
    fn smooth_weights() {
        let z = [0.0004, 0.0009, 0.0025, 0.01, 0.0225, 0.04, 0.09, 0.16, 0.2704]; for e in [0.003, 0.015, 0.08] { let g = |z: f64| { let l = z.abs().ln(); 20. - 90. * z - 50. * z * l + 400. * z * z + 70. * z * z * l - 90. * z.powi(3) }; let [c, d] = smooth(&z, e);
            let s: f64 = d.iter().zip(&z).map(|(a, z)| a * z * g(*z) / (z + e)).sum(); assert!((s - g(-e)).abs() < 1e-6, "{e}: {s} {}", g(-e)); let f = |z: f64| { let l = if z > 0. { z.ln() } else { 0. }; 0.3 / (z + e) + 2. - 50. * z - 120. * z * l + 70. * z * z - 30. * z * z * l }; let s: f64 = c.iter().zip(&z).map(|(a, z)| a * f(*z)).sum(); assert!((s - f(0.)).abs() < 1e-6 * f(0.).abs(), "{e}: {s}"); println!("eps {e}: noise {:?}", [c, d].map(|w| w.iter().zip(&z).map(|(a, z)| (a * (0.003 + 0.1 * z)).powi(2)).sum::<f64>().sqrt())); }
    }
    /// QG_ZERO=reg0 at eps of both signs, very close to zero and when -eps falls on a node: S_C(0) is correct, on a smooth D the second answer is zero, while with the subtraction of m it equals m z_k/(z_k + eps) at the nearest node k and does not vanish. Before, it was equal to m and near the node itself came out zero for any S_D.
    #[test]
    fn smooth_signs() {
        let z = [0.0004, 0.0009, 0.0025, 0.01, 0.0225, 0.04, 0.09, 0.16, 0.2704]; let g = |z: f64| { let l = if z == 0. { 0. } else { z.abs().ln() }; 20. - 90. * z - 50. * z * l + 400. * z * z + 70. * z * z * l - 90. * z.powi(3) };
        let line = |z: f64, e: f64| { let h = 1e-4 * z; if (z + e).abs() < h { (g(z + h) - g(z - h)) / (2. * h) } else { (g(z) - g(-e)) / (z + e) } };   // at the node itself - the derivative
        for e in [0.01, 0.0005, 1e-7, 0., -1e-7, -0.0003, -0.0005, -0.0025, -0.006, -0.03, -0.0004, -0.0004 * 0.98, -0.0004 * 1.02, -0.0009 * (1. + 1e-9)] {
            let [c, d] = smooth0(&z, e); let sum = |f: &dyn Fn(f64) -> f64| d.iter().zip(&z).map(|(a, z)| a * f(*z)).sum::<f64>(); let s = sum(&|z| z * line(z, e)); assert!(s.abs() < 1e-5, "{e}: {s}"); let f = |z: f64| g(z) + 90. * z.powi(3); let s: f64 = c.iter().zip(&z).map(|(a, z)| a * f(*z)).sum(); assert!((s - 20.).abs() < 1e-6, "{e}: {s}");
            let near = z.iter().copied().min_by(|a, b| ((a + e) / a).abs().total_cmp(&((b + e) / b).abs())).unwrap(); let y = (near + e) / near; if y != 0. { let m = 0.7; let want = m / if y.abs() < 1. { y } else { 1. }; let s = sum(&|z| z * line(z, e) + m * z / (z + e)); assert!((s / want - 1.).abs() < 1e-4, "{e}: {s} {want}"); }
            let one = d[z.iter().position(|z| *z == near).unwrap()]; assert!(y.abs() > 0.03 || (one - 1.).abs() < 0.1, "{e}: node weight {one}"); }   // S_D of the nearest node minus the continuation from the others
    }
    /// Differences of ratios near x = y, at y = 0 and y < 0.
    #[test]
    fn ratio_known() { let l = |x: f64| if x == 0. { 0. } else { x.abs().ln() }; for (x, y) in [(0.3, 0.7), (0.3, 0.), (0.3, -0.2), (0.3, 0.3003001), (0.3, 0.29971)] { let f = |x: f64| [x, x * l(x), x * x, x * x * l(x), x * x * x]; for (r, (a, b)) in ratio(x, y).iter().zip(f(x).iter().zip(f(y))) { assert!((r - (a - b) / (x - y)).abs() < 1e-11, "{x} {y}"); } } assert!((ratio(0.3, 0.3)[1] - 1. - 0.3f64.ln()).abs() < 1e-15); }
    /// S_C with a bend near p = 0.3, as for solutions at s < 0.01: the value at zero must not depend on which nodes stand above p = 0.2. The value itself on such a function is correct to 0.1 at eps = 0.012 and 0.15 and to 0.32 at 0.003.
    #[test]
    fn smooth_bend() {
        for e in [0.003, 0.012, 0.15] {
            let f = |z: f64| 1.3 + 0.2 * e / (z + e) + 900. * z * (1. - z / 0.065) / (1. + (z / 0.11).powi(2)); let at = |top: f64| { let z = [0.0004, 0.0009, 0.0025, 0.01, 0.0225, 0.04, top * top, 0.16, 0.27]; smooth(&z, e)[0].iter().zip(&z).map(|(a, z)| a * f(*z)).sum::<f64>() };
            let (a, b) = (at(0.28), at(0.3)); println!("eps {e}: {a} {b}"); assert!((a - 1.5).abs() < 0.4 && (a - b).abs() < 0.1, "eps {e}: {a} {b}");
        }
    }
    /// The whole path through linear: loops and matter together give S_D = z g/(z + eps) and S_C with 1/(z + eps); at zero S_C(0) and g(-eps) must stand, at the other nodes S themselves.
    #[test]
    fn regular_rows() {
        let mut k = Const::blank(); let p2: Vec<f64> = (0..NP - 1).map(|i| (0.02 + 0.055 * i as f64).powi(2)).collect(); let e = 0.02; let low = (0..18).map(|i| (i % 7 == 0) as u8 as f64).collect();
        for (n, v) in [("FIT2", vec![0.; 33]), ("FIT3", vec![0.; 33]), ("LOW", low), ("P2", p2.clone())] { k.m.insert(n.into(), v); }
        let g = |z: f64| { let l = z.abs().ln(); 20. - 90. * z - 50. * z * l + 400. * z * z + 70. * z * z * l - 90. * z.powi(3) }; let sd = |z: f64| z * g(z) / (z + e); let sc = |z: f64| { let l = if z > 0. { z.ln() } else { 0. }; 0.3 / (z + e) + 2. - 50. * z - 120. * z * l + 70. * z * z - 30. * z * z * l };
        let mut o = Out { t: vec![[[0.; NW]; 2]; NP - 1], s: [[[0.; NW]; 11]; 2], sc: [[[0.; NW]; 11]; 2], x: [[0.; NW]; 4], eps: e, near: None, ok: true }; let mut mat = vec![0.; 2 + 2 * NP]; (mat[2], mat[2 + NP]) = (1e3, -2e3);   // matter at p = 0 does not enter the answer
        for (i, z) in p2.iter().enumerate() { let (a, b) = (7. * (3. * z).cos(), 40. * (5. * z).sin() - 3.); (mat[3 + i], mat[3 + NP + i]) = (a, b); o.t[i][1][0] = (sc(*z) - a) * z * z / 16.; o.t[i][0][0] = (sd(*z) - b) * z * z / 240.; }
        let l = lin(&k, &o, &mat, true).s; assert!((l[0] - sc(0.)).abs() < 1e-6 && (l[NP] - g(-e)).abs() < 1e-5, "{} {}; {} {}", l[0], sc(0.), l[NP], g(-e));
        for (i, z) in p2.iter().enumerate() { assert!((l[1 + i] - sc(*z)).abs() < 1e-9 * (1. + sc(*z).abs()) && (l[NP + 1 + i] - sd(*z)).abs() < 1e-9 * (1. + sd(*z).abs()), "{i}"); }
    }
    /// The integral of 2zC' over an interval is the difference of C at the ends; FA FB = 1.
    #[test]
    fn cells_exact() {
        let q = crate::tables::nodes(); let zn = q.zn.clone(); let (z, l) = cells(&zn); let n = z.len(); let c = |z: f64| 1. / (1. + z / 3.); let f: Vec<f64> = z.iter().map(|z| -2. * z / 3. * c(*z) * c(*z)).collect();
        assert!(dot(&l[..n], &f).abs() < 1e-15); for k in 1..NB { assert!((dot(&l[k * n..(k + 1) * n], &f) - c(zn[k]) + c(zn[k - 1])).abs() < 1e-9, "{k}"); }
        let mut m = HashMap::new(); m.insert("FZ".to_string(), vec![0.]); nodal(&mut m, &zn); let (fa, fb) = (&m["FA"], &m["FB"]); let mut big = 0f64; for i in 0..NB { for j in 0..NB { let v: f64 = (0..n).map(|q| fa[i * n + q] * fb[q * NB + j]).sum(); assert!((v - (i == j) as u8 as f64).abs() < 1e-7, "{i} {j} {v}"); } big = big.max((0..n).map(|q| fa[i * n + q].abs()).sum()); } println!("largest row FA {big:.0}");
    }
}
