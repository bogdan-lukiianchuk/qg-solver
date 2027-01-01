//! Point s = 0 together with matter eta in one process: the descent engine is built once.
//! The unknowns - couplings (u, w, C, D at nodes) and (eta_phi, eta_ψ, eta_A); the Jacobian is common and exact, it is stored between points and updated only when convergence deteriorates. QG_POINT is not used (at zero - averages over intervals); the difference from the equations at the nodes is 1e-5 in w and 0.002 in eta_A.
use descent::{engine::{Engine, NB}, flow::*, point::*, tables::Set};
/// Engine settings with which the s = 0 points were made (58 nodes); before the first access to it. quick - density of the loop point grid.
pub fn setup(quick: &str) { for (k, v) in [("QG_QUICK", quick), ("QG_NQ", "60"), ("QG_ZERO", "reg1"), ("QG_FINE", "0.18"), ("QG_NODAL", "8,2,0.002"), ("QG_POLES", ""), ("QG_TILT", "3")] { std::env::set_var(k, v); } for k in ["QG_POINT", "QG_DROP", "QG_EDGE", "QG_FALL", "QG_HOLD", "QG_CELLS", "QG_SAT", "QG_LOG", "QG_SPLINE", "QG_WIDE"] { std::env::remove_var(k); } }
/// The residual hits the noise of the sums, and then the point is accepted by a small Newton step (both - in units of knots).
const FLOOR: f64 = 0.01;
const CLOSE: f64 = 0.002;
/// Set functions and their derivatives at point z. The integration grid for eta does not depend on the couplings, so each point is computed once.
type Pair = ([f64; NB], [f64; NB]);
fn basis(z: f64) -> std::sync::Arc<Pair> { use std::{collections::HashMap, sync::{Arc, OnceLock, RwLock}}; static S: OnceLock<RwLock<HashMap<u64, Arc<Pair>>>> = OnceLock::new(); let s = S.get_or_init(Default::default); if let Some(b) = s.read().unwrap().get(&z.to_bits()) { return b.clone(); } let b = Arc::new((descent::tables::phi(z), descent::tables::dphi(z))); s.write().unwrap().insert(z.to_bits(), b.clone()); b }
const N: usize = NX + 3;
/// x + t c.
fn along(x: &Star, c: &[f64], t: f64) -> Star { Star { y: x.y.iter().zip(c).map(|(y, c)| y + t * c).collect(), e: std::array::from_fn(|i| x.e[i] + t * c[NX + i]) } }
/// Point: couplings and eta (phi, ψ, A).
#[derive(Clone, Debug)]
pub struct Star { pub y: Vec<f64>, pub e: [f64; 3] }
pub struct Solver { k: Const, e: Engine, reg: Vec<f64>, /** matter without eta and per unit of each eta */ mat: [Vec<f64>; 4], j: Option<Vec<Vec<f64>>>, /** number of Jacobians and residuals */ pub cost: [usize; 2], /** added term to eta_phi, eta_ψ, eta_A from couplings to curvature, constant during the solution */ pub turn: [f64; 3] }
/// Number of P^2 nodes (without zero).
pub const NODES: usize = NP - 1;
impl Solver {
    /// dir - folder with const.txt.
    pub fn new(dir: &str, threads: usize) -> Solver {
        let mut k = Const::load(&std::path::Path::new(dir).join("const.txt")); assert_eq!(k.g("P2").len(), NODES, "nodes in const.txt"); k.even = true; k.su = 0.; k.fine = 0.001; let bg = k.g("B")[0]; let reg = k.g("REG").to_vec();
        let mut e = Engine::with(std::path::Path::new("gen"), k.g("PS"), &Set::new(bg, &reg), &[], threads); e.full = Some(descent::mf::Full::new(&reg, bg, 0.5)); e.near = Some(descent::logs::Prep::new(reg[0], bg, &k.g("P2")[..NEAR]));
        let at = |e: [f64; 3]| kern::consts::charged(&reg, [4., 12., 24.], k.g("P2"), e); let m0 = at([0.; 3]); let col = |i: usize| { let mut e = [0.; 3]; e[i] = 1.; at(e).iter().zip(&m0).map(|(a, b)| a - b).collect() }; let mat = [m0.clone(), col(0), col(1), col(2)]; Solver { k, e, reg, mat, j: None, cost: [0; 2], turn: [0.; 3] }
    }
    fn matter(&self, e: &[f64; 3], add: &[f64]) -> Vec<f64> { (0..add.len()).map(|i| self.mat[0][i] + add[i] + (0..3).map(|a| e[a] * self.mat[a + 1][i]).sum::<f64>()).collect() }
    /// matter eta at the point.
    pub fn eta(&self, y: &[f64]) -> [f64; 3] { let f = |at: usize| move |z: f64| { let b = basis(z); let dot = |f: &[f64; NB]| f.iter().zip(&y[at..at + NB]).map(|(a, b)| a * b).sum::<f64>(); (dot(&b.0), dot(&b.1)) }; let o = higgs::State { s: 0., u: y[0], w: y[1], c: &f(2), d: &f(2 + NB), a: self.reg[0], frozen: false }.full(24); [o.eta.phi + self.turn[0], o.eta.psi + self.turn[1], o.eta.a + self.turn[2]] }
    /// Residual: the point equations and eta(y) - e. None - the denominator changes sign.
    pub fn residual(&mut self, x: &Star, add: &[f64]) -> Option<Vec<f64>> { self.cost[1] += 1; let m = self.matter(&x.e, add); let o = self.e.eval_part(&[self.k.case(&x.y)], true, true).pop()?; if !o.ok { return None; } let mut r = rate(&self.k, &linear(&self.k, &o, &m).s, &x.y, true); let e = self.eta(&x.y); r.extend((0..3).map(|i| e[i] - x.e[i])); r.iter().all(|x| x.is_finite()).then_some(r) }
    fn jacobian(&mut self, x: &Star, add: &[f64]) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
        self.cost[0] += 1; let m = self.matter(&x.e, add); let (mut r, l, mut j) = slopes(&self.k, &self.e, &m, &x.y)?; let e = self.eta(&x.y); r.extend((0..3).map(|i| e[i] - x.e[i])); for r in &mut j { r.extend([0.; 3]); } j.extend(vec![vec![0.; N]; 3]);
        // matter enters S linearly: the shift in eta is the difference of the same map without loops
        let o = self.e.eval_part(&[self.k.case(&x.y)], true, true).pop()?; let r0 = rate(&self.k, &l.s, &x.y, true); for a in 0..3 { let m1: Vec<f64> = m.iter().zip(&self.mat[a + 1]).map(|(m, d)| m + d).collect(); let r1 = rate(&self.k, &linear(&self.k, &o, &m1).s, &x.y, true); for i in 0..NX { j[i][NX + a] = r1[i] - r0[i]; } j[NX + a][NX + a] = -1.; }
        let e0 = self.eta(&x.y); let cols = loops::quick::spread(NX, self.e.threads, |c| { let h = if c < 2 + NB { 1e-5 } else { 1e-6 }; let mut y = x.y.clone(); y[c] += h; self.eta(&y).map(|v| v / h) });
        for (c, v) in cols.iter().enumerate() { let h = if c < 2 + NB { 1e-5 } else { 1e-6 }; for i in 0..3 { j[NX + i][c] = v[i] - e0[i] / h; } } Some((r, j))
    }
    /// Time: loops with derivatives, the rest in slopes, eta columns.
    pub fn probe(&self, x: &Star, add: &[f64]) -> [f64; 3] { let m = self.matter(&x.e, add); let t = std::time::Instant::now(); let _ = self.e.grad(&self.k.case(&x.y), true, true); let a = t.elapsed().as_secs_f64(); let _ = slopes(&self.k, &self.e, &m, &x.y); let b = t.elapsed().as_secs_f64() - a; let t = std::time::Instant::now(); for _ in 0..20 { let _ = self.eta(&x.y); } [a, b, t.elapsed().as_secs_f64() * 236. / 20.] }
    pub fn size(&self, r: &[f64]) -> f64 { knots(&self.k, &r[..NX]).max(r[NX..].iter().fold(0., |m, x| m.max(x.abs()))) }
    /// Point shift -J^-1 r by the stored Jacobian.
    fn step(&self, r: &[f64]) -> Vec<f64> { let mut c: Vec<f64> = r.iter().map(|x| -x).collect(); descent::num::solve(&mut self.j.clone().unwrap(), &mut c); c }
    /// Refinement of the Jacobian along the step: the equations near zero are so nonlinear in D that the derivative in the sum of columns loses accuracy. The true derivative is taken with one residual at x + t c, the rank-1 correction is distributed over the columns with the weight of their size. Returns the new step.
    fn mend(&mut self, x: &Star, add: &[f64], r: &[f64], c: &[f64], best: f64) -> Option<Vec<f64>> {
        let t = (3e-3 / best).clamp(0.01, 0.3); // residual noise up to 1e-4: the smaller it is, the longer the trial
        let q = self.residual(&along(x, c, t), add)?; let j = self.j.as_mut().unwrap(); let part: Vec<f64> = (0..N).map(|k| c[k] * (0..N).map(|i| j[i][k] * j[i][k]).sum::<f64>()).collect(); let cc: f64 = part.iter().zip(c).map(|(a, b)| a * b).sum();
        for i in 0..N { let e = (q[i] - r[i]) / t + r[i]; for k in 0..N { j[i][k] += e * part[k] / cc; } } let c = self.step(r); c.iter().all(|x| x.is_finite()).then_some(c)
    }
    /// Newton from x; the stored Jacobian serves while the residual falls at least fourfold per step. tol - in units of knots.
    pub fn solve(&mut self, x: &Star, add: &[f64], tol: f64) -> Result<(Star, f64), String> {
        assert_eq!(add.len(), 4 + 2 * NODES); assert_eq!(x.y.len(), NX); let mut x = x.clone(); let mut fresh = false; let mut made = 0; let mut r = self.residual(&x, add).ok_or("start beyond the zero of the denominator")?; let mut best = self.size(&r); let mut seen = vec![best];
        for _ in 0..25 {
            if best < tol && self.j.is_some() { let c = self.step(&r); if self.size(&c) < CLOSE || fresh { return Ok((x, best)); } self.j = None; } if self.j.is_none() { let (q, j) = self.jacobian(&x, add).ok_or("Jacobian cannot be computed")?; r = q; self.j = Some(j); fresh = true; made += 1; }
            let mut c = self.step(&r); if c.iter().any(|x| !x.is_finite()) { return Err("degenerate Jacobian".into()); } let mut small = self.size(&c); let mut t = 1.; let mut got = None; let mut tried = vec![]; for _ in 0..if fresh { 5 } else { 1 } { let y = along(&x, &c, t); if let Some(q) = self.residual(&y, add) { let s = self.size(&q); tried.push(s); if s < best * if fresh { 1. - 0.1 * t } else { 0.25 } { got = Some((y, q, s)); break; } } else { tried.push(f64::NAN); } t *= 0.4; }
            if fresh && got.is_none() { for _ in 0..12 { let Some(n) = self.mend(&x, add, &r, &c, best) else { break }; c = n; small = self.size(&c); for s in [1., 0.3] { let y = along(&x, &c, s); if let Some(q) = self.residual(&y, add) { let z = self.size(&q); if z < best * (1. - 0.3 * s) { t = s; got = Some((y, q, z)); break; } } } if got.is_some() { break; } } }
            // Broyden correction: the Jacobian stays valid along the step taken
            if let Some((_, q, _)) = &got { let j = self.j.as_mut().unwrap(); let d: Vec<f64> = c.iter().map(|c| t * c).collect(); let dd: f64 = d.iter().map(|x| x * x).sum(); for i in 0..N { let e = q[i] - (1. - t) * r[i]; for k in 0..N { j[i][k] += e * d[k] / dd; } } }
            match got { Some((y, q, s)) => { if fresh && s > 0.25 * best { self.j = None; } x = y; r = q; best = s; seen.push(s); fresh = false; } None if !fresh && made < 12 => self.j = None, None if best < FLOOR && small < 2. * CLOSE => return Ok((x, best)), None => return Err(format!("Newton step does not reduce the residual (step {small:.0e}, trials {tried:.4?}): {}", seen.iter().map(|x| format!("{x:.0e}")).collect::<Vec<_>>().join(" "))) }
        }
        Err(format!("25 steps: {}", seen.iter().map(|x| format!("{x:.0e}")).collect::<Vec<_>>().join(" ")))
    }
}
