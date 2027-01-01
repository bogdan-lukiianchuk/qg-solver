//! QG_QUICK: S_C and S_D of gravitons at the nodes by closed formulas (loops::quick) instead of wave tables: seconds and tens of MB instead of minutes and 17 GB. The value is the density of the point grid, 1 is the ordinary one. QG_ZERO=reg1 (or regt) and M_F by formula are needed.
//! The formulas are derived at tr h = 0, that is, at b = oo, so Const::load sets B = -1e12: M_F, eps and the condition near zero are taken in the same gauge.
use crate::{engine::{Case, Out, NB, NW}, tables::{nodes, phi}};
use loops::{func::Fun, quick::Quick};
pub const FAR_B: f64 = -1e12;
pub fn dens() -> Option<f64> { static S: std::sync::OnceLock<Option<f64>> = std::sync::OnceLock::new(); *S.get_or_init(|| std::env::var("QG_QUICK").ok().filter(|v| !v.is_empty() && v != "0").map(|v| v.parse().expect("QG_QUICK - grid density"))) }
pub struct Fast { q: Quick, /** place of the momentum among the waves */ at: Vec<usize> }
impl Fast {
    /// Momenta with p^2 >= skip are computed by far.
    pub fn new(reg: f64, ps: &[f64], skip: f64, dens: f64, threads: usize) -> Fast {
        let at: Vec<usize> = (0..ps.len()).filter(|i| ps[*i] * ps[*i] < skip).collect(); let p: Vec<f64> = at.iter().map(|i| ps[*i]).collect(); let q = Quick::new(&funs(), reg, &p, dens, threads); eprintln!("loops by formulas: {}", q.stat()); Fast { q, at }
    }
    /// Waves of state c at insertion k = (1 - s) / 2 and, if needed, derivatives and the derivative in k. false - the denominator changes sign.
    pub fn fill(&self, k: f64, c: &Case, o: &mut Out, grad: Option<(&mut Out, &mut Vec<[f64; 2]>)>, threads: usize) -> bool {
        let x = &c.a[1..]; assert!(c.y[..] == c.a[2..], "QG_QUICK: the couplings in the regulator are the same as in the vertices"); let (r, ok) = self.q.run(1. - 2. * k, -x[0], x[1], &x[2..2 + NB], &x[2 + NB..], grad.is_some(), threads); if !ok { return false; }
        for (r, i) in r.iter().zip(&self.at) { for (w, r) in r.iter().enumerate() { o.t[*i][w][0] = r.t(); o.t[*i][w][1..].copy_from_slice(&r.resp); } }
        if let Some((d, l)) = grad { for (r, i) in r.iter().zip(&self.at) { for (w, r) in r.iter().enumerate() { let t: &mut [f64; NW] = &mut d.t[*i][w]; t.copy_from_slice(&r.grad); t[0] = -r.grad[0]; l[*i][w] = r.ins; } } } true
    }
}
/// The set of engine functions in the form loops::func::Fun by values at the nodes; between nodes it is checked against the set itself.
fn funs() -> Vec<Fun> {
    let n = nodes(); let p: Vec<f64> = n.zn.iter().map(|z| z.sqrt()).collect(); assert!(p.len() == NB && p[0] == 0.); let v: Vec<[f64; NB]> = n.zn.iter().map(|z| phi(*z)).collect(); if n.low > 0. { assert!(n.low == 0.002, "QG_QUICK: QG_NODAL=L,k,0.002"); }
    let f: Vec<Fun> = (0..NB).map(|j| { let y: Vec<f64> = v.iter().map(|v| v[j]).collect(); if n.low > 0. { Fun::engine(&p, &y, n.h, n.l) } else { assert!(n.l == 8. && n.h == 0.05); Fun::nodal(&p, &n.pole, &y) } }).collect();
    for z in n.zn.windows(2).map(|z| 0.3 * z[0] + 0.7 * z[1]) { for (f, y) in f.iter().zip(phi(z)) { assert!((f.at(z) - y).abs() < 1e-8, "QG_QUICK: the engine function set is different, z = {z}: {} {y}", f.at(z)); } } f
}
