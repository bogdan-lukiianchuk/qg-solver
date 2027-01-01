//! The F^4 couplings in the descent: the function l(Y) of one vector on a self-dual background (quartic::drift) runs together with gravity. Back it acts through eta_A(p^2): the contribution of l_2 does not depend on momentum and enters the linear system loops::wave.
//! Approximations: other F^4 structures are dropped; l(Y) itself takes eta_A = -V'(0) at a constant field, without the form Z(p^2). The regulator of the vector follows Z, that of the gravitons is frozen at the point, as in the rest of the descent.
use crate::flow::Y;
use quartic::drift::*;
pub struct Four { base: Base, ax: Axis, /** l/Y at the nodes of the axis */ pub f: Vec<f64>, /** G - 1 and dG / dtau of the graviton regulator now (Direct::grow) */ pub up: (f64, f64), /** eta_A of the point from l */ pub eta: f64 }
/// Step error in l/Y.
const TOL: f64 = 1e-6;
fn row(y: &Y) -> Row { Row { t: 0., w: y.w, c: y.c.clone(), d: y.d.clone(), p: y.p.clone() } }
impl Four {
    /// Solution for l at point y; None - there is none. n - nodes in ln Y.
    pub fn new(y: &Y, reg: f64, n: usize) -> Option<Four> { let r = row(y); let ax = Axis::new(1e-5, 1e3, n); let (eta, f) = fixed(&r, reg, &ax)?; let base = Base::new(&r.point(reg, eta)).follow(); let g = base.grav(&r); let f = Line::new(&base, &ax, &g).settle(&f)?; Some(Four { base, ax, f, eta, up: (0., 0.) }) }
    fn grav(&self, y: &Y, up: (f64, f64)) -> Grav { let x = y.state(); let mut g = self.base.grav_by(y.w, &|z| (x.c.at(z), x.d.at(z))); g.up = up; g }
    pub fn l2(&self) -> f64 { self.l2_of(&self.f) }
    pub fn l2_of(&self, f: &[f64]) -> f64 { let y = &self.ax.y; (f[1] - f[0]) / (y[1] - y[0]) }
    /// Run along states ys at moments ts with the regulator ups in them; between neighbouring ones gravity is linear in tau. false - the solution broke off.
    pub fn go(&mut self, ts: &[f64], ys: &[Y], ups: &[(f64, f64)]) -> bool { let g: Vec<Grav> = ys.iter().zip(ups).map(|(y, u)| self.grav(y, *u)).collect(); let (o, ok) = run_by(ts, &g, &self.base, &self.ax, self.f.clone(), TOL); if ok { self.f = o.into_iter().last().unwrap().f; self.up = ups[ups.len() - 1]; } ok }
    /// Rate of l/Y at state y.
    pub fn speed(&self, y: &Y, f: &[f64]) -> Option<Vec<f64>> { Line::new(&self.base, &self.ax, &self.grav(y, self.up)).speed(f) }
}
/// l_2 inside the next step is a polynomial in time from its start through the values and rates (tau, l_2, dl_2 / dtau) at its start and at the start of the previous one; without a previous one, a straight line.
pub fn ahead(now: (f64, f64, f64), was: Option<(f64, f64, f64)>) -> [f64; 4] { let (t, v, s) = now; let Some((t0, v0, s0)) = was else { return [v, s, 0., 0.] }; let d = t0 - t; let (p, q) = (v0 - v - s * d, s0 - s); let b = (q * d - 2. * p) / (d * d * d); [v, s, (p - b * d * d * d) / (d * d), b] }
#[cfg(test)]
mod tests {
    use super::*;
    /// A cubic polynomial through two points is restored exactly.
    #[test]
    fn cubic_ahead() { let f = |t: f64| (t, 1. - 2. * t + 3. * t * t - 0.5 * t.powi(3), -2. + 6. * t - 1.5 * t * t); let a = ahead(f(0.7), Some(f(0.4))); for h in [0., 0.1, 0.5] { let v = a.iter().rev().fold(0., |s, a| s * h + a); assert!((v - f(0.7 + h).1).abs() < 1e-12, "{h}: {v}"); } assert!(ahead(f(0.7), None) == [f(0.7).1, f(0.7).2, 0., 0.]); }
    /// With gravity standing l stands, and a shifted one returns; the rate coincides with the increment over a small step.
    #[test]
    fn stays() { let p = &quartic::points()[3]; let ps: Vec<f64> = (0..80).map(|i| (0.02 * ((0.13 * i as f64).exp() - 1.)).sqrt()).collect(); let y = Y { w: p.w, c: ps.iter().map(|q| p.c.at(q * q).0).collect(), d: ps.iter().map(|q| p.d.at(q * q).0).collect(), g: vec![], p: ps };
        let mut l = Four::new(&y, p.a, 120).unwrap(); let f0 = l.f.clone(); let l0 = l.l2(); println!("eta {}, l_2 {l0}", l.eta); assert!(l.speed(&y, &f0).unwrap().iter().all(|v| v.abs() < 2e-3)); let rest = |l: &mut Four, h: f64| l.go(&[0., h], &[y.clone(), y.clone()], &[(0., 0.); 2]); assert!(rest(&mut l, 0.5) && (l.l2() / l0 - 1.).abs() < 1e-3); for (f, a) in l.f.iter_mut().zip(&f0) { *f = 1. + 1.05 * (a - 1.); } let was = l.l2() / l0 - 1.; let v = l.speed(&y, &l.f).unwrap(); let f = l.f.clone(); let h = 1e-4; assert!(rest(&mut l, h)); for i in (0..=120).step_by(20) { let u = (l.f[i] - f[i]) / h; assert!((u - v[i]).abs() < 0.02 * (0.05 + v[i].abs()), "{i}: {u} {}", v[i]); } assert!(rest(&mut l, 2.)); let now = l.l2() / l0 - 1.; println!("{was} -> {now}"); assert!(now.abs() < 0.2 * was.abs()); }
}
