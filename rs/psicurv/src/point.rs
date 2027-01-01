//! Gravity state from a file and the loop functions at a given z.
use crate::{num::*, sphere::Fy, wave::Fs};
use loops::func::{self, Fun, Jet, Reg};
#[derive(Clone)]
pub struct Point { pub w: f64, pub a: f64, pub c: Fun, pub d: Fun, /** eta_ψ in the ψ regulator */ pub eta: f64, /** w, C and D that define the graviton regulator, if it is held fixed not at this state (calculation of deviations from a point) */ pub hold: Option<std::sync::Arc<(f64, Fun, Fun)>>, /** fluctuation propagator instead of c, d and the regulator */ pub own: Option<std::sync::Arc<crate::own::Own>>, /** constant added terms to w, C and D in vertices with three and with four h; the graviton line does not see them */ pub lift: [[f64; 3]; 2] }
/// Line "u-set": s u,w,C..,D..; in the engine the first number of a set is the value at zero minus the sum of the others.
pub fn read(line: &str, ps: &[f64], a: f64) -> Point {
    let y: Vec<f64> = line.split_whitespace().nth(1).unwrap().split(',').map(|x| x.parse().unwrap()).collect(); let n = ps.len(); assert_eq!(y.len(), 2 + 2 * n, "nodes are not from this state");
    let f = |v: &[f64]| { let c: f64 = v.iter().sum(); let o: Vec<f64> = std::iter::once(c).chain(v[1..].iter().map(|x| c + x)).collect(); Fun::engine(ps, &o, 2., 8.) }; Point { w: y[1], a, c: f(&y[2..2 + n]), d: f(&y[2 + n..]), eta: 0., hold: None, own: None, lift: [[0.; 3]; 2] }
}
/// rho - everything that enters as a function of -nabla^2, kin - w, C and D; top - the sum, denominator A. The second row F - rate.
pub struct Raw { pub rho: [F; 2], pub kin: [F; 2], pub top: [F; 2], pub psi: F, pub c: F, pub d: F }
#[cfg(test)]
thread_local! { /// Matter without regulator - only for checks::on_shell.
    pub static BARE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) }; }
/// Amplitude of the matter regulator.
pub(crate) fn matter(a: f64) -> f64 { #[cfg(test)] if BARE.get() { return 0.; } a }
impl Point {
    /// Series around z.
    pub fn raw(&self, z: f64) -> Raw {
        let v = func::var(z); let [c, d] = self.pair(z); let zz = func::mul(&v, &v); let w2 = self.weight(); let kin = [(0.5, 0.5, &d), (-0.25, -0.75, &c)].map(|(a, b, f)| F { z0: z, j: std::array::from_fn(|s| func::add(&func::mulk(&v, a * w2[s]), &func::mulk(&func::mul(&f.j[s], &zz), b))) });
        let (w, hc, hd) = self.hold.as_ref().map_or((self.w, &self.c, &self.d), |h| (h.0, &h.1, &h.2)); let rho = [(0.5, 0.5, hd), (-0.25, -0.75, hc)].map(|(a, b, f)| { let (r, y) = Reg { f, w, a, b, reg: self.a }.at(z); F { z0: z, j: [r, y] } });
        let rho = match &self.own { None => rho, Some(o) => o.rest(self.w, z).map(|(r, y)| F { z0: z, j: [r, y] }) }; let top = std::array::from_fn(|i| F { z0: z, j: std::array::from_fn(|s| func::add(&kin[i].j[s], &rho[i].j[s])) }); Raw { rho, kin, top, psi: self.psi(1., z), c, d }
    }
    /// The graviton line and its vertices carry the full rate.
    pub fn full(&self) -> bool { self.own.as_ref().is_some_and(|o| o.full) }
    /// w and its rate (2 - eta_h) w; with the rate of the regulator alone - zero.
    fn weight(&self) -> [f64; 2] { [self.w, self.own.as_ref().filter(|o| o.full).map_or(0., |o| (2. - o.eta) * self.w)] }
    /// C and D with rates -eta_h C - 2 z C'.
    fn pair(&self, z: f64) -> [F; 2] { self.cd(z).map(|j| F { z0: z, j: [j, self.own.as_ref().filter(|o| o.full).map_or([0.; func::J], |o| o.pace(z, 2, &j))] }) }
    /// Nodes in z for a loop with external momentum l: the regulator rate dies out by itself, the full one - by a power, and the top TOP is needed.
    pub fn line(&self, dens: usize, l: f64) -> Vec<(f64, f64)> { let mut o = line_to(dens, 2.5 + l); if self.full() { let g = loops::sum::gauss(dens); let mut a = 2.5 + l; while a < TOP { let b = if 1.5 * a > TOP { TOP } else { 1.25 * a }; let h = 0.5 * (b - a); o.extend(g.iter().map(|(x, w)| { let q = a + h * (x + 1.); (q * q, 2. * w * h * q) })); a = b; } } o }
    /// z G_ψ(z x) as a series around x0; tau part - the rate. f = sqrt(P / z), G_ψ = 1 / (z f), rate of f: rd / (2 sqrt(P z)) - eta (f - 1).
    pub fn psi(&self, scale: f64, x0: f64) -> F { self.psi_at(self.eta, scale, x0) }
    /// The same at eta_ψ = eta.
    pub fn psi_at(&self, eta: f64, scale: f64, x0: f64) -> F {
        let z = scale * x0; let v = func::var(z); let zz = func::mul(&v, &v); let r = func::mulk(&func::exp(&func::mulk(&zz, -1.)), matter(self.a)); let p = func::add(&v, &r); let rd = func::mul(&func::mulk(&r, 2.), &func::add(&func::con(1.), &func::mulk(&zz, 2.))); let f = func::sqrt(&func::div(&p, &v)); let fd = func::add(&func::div(&rd, &func::mulk(&func::sqrt(&func::mul(&p, &v)), 2.)), &func::mulk(&func::add(&f, &func::con(-1.)), -eta));
        let g = F { z0: z, j: [func::mul(&v, &f), func::mul(&v, &fd)] }.inv(); F { z0: x0, j: g.j.map(|j| std::array::from_fn(|i| j[i] * scale.powi(i as i32) * scale)) }
    }
    /// C and D as series around z.
    pub fn cd(&self, z: f64) -> [Jet; 2] { match &self.own { Some(o) => o.cd(z), None => { let v = func::var(z); [self.c.jet(&v), self.d.jet(&v)] } } }
    /// Values and slopes of C and D at zero.
    fn at0(&self) -> [[N; 2]; 2] { self.pair(0.).map(|f| [0, 1].map(|k| pair(f.j[0][k], f.j[1][k]))) }
    /// For the wave: argument x = k^2 / z.
    pub fn fs(&self, z: f64) -> Fs {
        let r = self.raw(z); let scale = |j: &Jet, k: f64| -> Jet { std::array::from_fn(|i| j[i] * z.powi(i as i32) * k) }; let sf = |f: &F, k: f64| F { z0: 1., j: [scale(&f.j[0], k), scale(&f.j[1], k)] }; let w = self.weight();
        let [c0, d0] = self.at0(); let zz = z * z; Fs { z, g: std::array::from_fn(|i| sf(&r.top[i], 1.).inv()), rho: [sf(&r.rho[0], 1.), sf(&r.rho[1], 1.)], psi: sf(&r.psi, z), c: sf(&r.c, zz), d: sf(&r.d, zz), c0: [c0[0].k(zz), c0[1].k(zz * z)], d0: [d0[0].k(zz), d0[1].k(zz * z)], w: pair(w[0] * z, w[1] * z) }
    }
    pub fn fy(&self, y: f64) -> Fy { let r = self.raw(y); let w = self.weight(); let [c0, d0] = self.at0(); Fy { y, dd: F { z0: y, j: r.d.j.map(|j| func::der(&j)) }, rho: r.rho, psi: r.psi, c: r.c, d: r.d, c0: c0[0], d0: d0[0], w: pair(w[0], w[1]) } }
}
/// A number and its rate.
fn pair(a: f64, b: f64) -> N { N { v: [[a, 0., 0., 0.], [b, 0., 0., 0.]] } }
/// Top of |q| at the full rate: beyond it order R decreases as 1 / q^2.
pub const TOP: f64 = 17.;
/// Quadrature in z = q^2: segments in |q|, clustered toward zero; returns (z, weight dz).
pub fn line(dens: usize) -> Vec<(f64, f64)> { line_to(dens, 2.5) }
/// The same up to q = top >= 2.5.
pub fn line_to(dens: usize, top: f64) -> Vec<(f64, f64)> { let g = loops::sum::gauss(dens); let mut c = vec![0., 0.02, 0.05, 0.1, 0.17, 0.25, 0.35, 0.45]; c.extend((0..17).map(|i| 0.55 + 0.1 * i as f64)); c.extend([2.3, 2.5]); let m = ((top - 2.5) / 0.2 - 1e-9).ceil().max(0.) as usize; c.extend((1..=m).map(|i| 2.5 + (top - 2.5) * i as f64 / m as f64)); c.windows(2).flat_map(|c| { let (a, h) = (c[0], c[1] - c[0]); g.iter().map(move |(x, w)| { let q = a + h * (x + 1.) / 2.; (q * q, w * h * q) }).collect::<Vec<_>>() }).collect() }
