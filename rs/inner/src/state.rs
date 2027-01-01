//! Graviton propagator and vertices from a line of the fluct solution file: "a:form:c_T/c_S,own,ws,eta_h,m,w_T,w_S,C..,D..", R_i = c_i e^{-z^2}; the scalar wider by a factor B - "c_T/c_SxB".
use fluct::fun::Basis;
use gamma2::func::J;
use higgs::reg::Reg;
/// Top of the fluct basis.
const END: f64 = 324.;
pub struct State { pub m: f64, pub w: [f64; 2], pub b: Basis, c: Vec<f64>, d: Vec<f64>, /** continuation of C and D beyond the edge of the basis: polynomial of the second degree in 1/z */ past: [[f64; 3]; 2], pub cut: [f64; 2], /** width of the scalar regulator: R_S = c_S e^{-(z / span)^2} */ pub span: f64, /** matter regulator */ pub a: Reg, pub eta: f64 }
/// Continuation of C and D beyond the edge of the basis.
fn past(b: &Basis, c: &[f64], d: &[f64]) -> [[f64; 3]; 2] { [c, d].map(|c| { let u = [1.1, 1.5, 3.].map(|x| 1. / (x * END)); let f = u.map(|u| b.jet(c, 1. / u)[0]); let (a, e) = ((f[1] - f[0]) / (u[1] - u[0]), (f[2] - f[1]) / (u[2] - u[1])); let q = (e - a) / (u[2] - u[0]); [f[0] - u[0] * a + u[0] * u[1] * q, a - (u[0] + u[1]) * q, q] }) }
impl State {
    pub fn read(line: &str) -> State {
        let (id, v) = line.split_once(',').unwrap(); let id: Vec<&str> = id.split(':').collect(); let id = &id[id.len().saturating_sub(3)..]; assert!(id.len() == 3 && id[1] == "gauss" && !id[2].contains('~'), "expected regulator a:gauss:c_T/c_S"); let (t, s) = id[2].split_once('/').unwrap(); let (s, span) = s.split_once('x').map_or((s, 1.), |(s, b)| (s, b.parse().unwrap())); let a = Reg::gauss(id[0].parse().unwrap());
        let v: Vec<f64> = v.split(',').map(|x| x.parse().unwrap()).collect(); assert!(v[0] == 1. && v[1] == 0., "vertices not from the solution itself or with a share of w_S"); let n = (v.len() - 6) / 2; let b = Basis::new(n, 0.3, END); let (c, d) = (b.coef(&v[6..6 + n]), b.coef(&v[6 + n..])); let past = past(&b, &c, &d); State { m: v[3], w: [v[4], v[5]], b, c, d, past, cut: [t.parse().unwrap(), s.parse().unwrap()], span, a, eta: v[2] }
    }
    /// The same regulators, other m, w and values of C, D at the basis nodes.
    pub fn made(s: &State, b: Basis, m: f64, w: [f64; 2], c: &[f64], d: &[f64]) -> State { let (c, d) = (b.coef(c), b.coef(d)); let past = past(&b, &c, &d); State { m, w, b, c, d, past, cut: s.cut, span: s.span, a: s.a, eta: s.eta } }
    /// C and D as series. At the edge of the basis the slope changes by a jump, and differences at close momenta lie, so on the last third (0.64…0.8 of the edge) there is a smooth transition to the continuation.
    pub fn cd(&self, z: f64) -> [J; 2] {
        let (lo, hi) = (0.64 * END, 0.8 * END); if z <= lo { return [&self.c, &self.d].map(|c| self.b.jet(c, z)); }
        let u = 1. / z; let past = self.past.map(|q| std::array::from_fn(|i| { let s = if i % 2 == 0 { 1. } else { -1. }; let k = u.powi(i as i32); s * k * (q[1] * u + (i + 1) as f64 * q[2] * u * u) + if i == 0 { q[0] } else { 0. } })); if z >= hi { return past; }
        let t = (z - lo) / (hi - lo); let h = 1. / (hi - lo); let w: J = [t.powi(4) * (35. - 84. * t + 70. * t * t - 20. * t.powi(3)), 140. * (t * (1. - t)).powi(3) * h, 210. * (t * (1. - t)).powi(2) * (1. - 2. * t) * h * h, 140. * t * (1. - t) * (1. - 5. * t + 5. * t * t) * h * h * h];
        std::array::from_fn(|k| { let a = self.b.jet([&self.c, &self.d][k], z); let b: J = past[k]; std::array::from_fn(|i| a[i] + (0..=i).map(|j| w[j] * (b[i - j] - a[i - j])).sum::<f64>()) })
    }
    /// Regulator forms of spin 2 and scalar: (g, -2 z g').
    fn shape(&self, z: f64) -> [[f64; 2]; 2] { [1., self.span].map(|b| { let u = z / b; let g = (-u * u).exp(); [g, 4. * u * u * g] }) }
    /// Denominators kappa + R of spin 2 and scalar.
    pub fn den(&self, z: f64) -> [f64; 2] { let (k, g) = (self.bare(z), self.shape(z)); [0, 1].map(|i| k[i] + self.cut[i] * g[i][0]) }
    /// kappa without regulator.
    pub fn bare(&self, z: f64) -> [f64; 2] { let [c, d] = self.cd(z); [self.m + self.w[0] * z + d[0] * z * z, self.m - 0.5 * self.w[1] * z - 1.5 * c[0] * z * z] }
    /// Graviton regulator rate (4 - eta_h) R - 2 z R' of spin 2 and scalar.
    pub fn pace(&self, z: f64) -> [f64; 2] { let g = self.shape(z); [0, 1].map(|i| self.cut[i] * ((4. - self.eta) * g[i][0] + g[i][1])) }
    /// Vertex coupling w: for solutions with ws = 0 it is w_T.
    pub fn link(&self) -> f64 { self.w[0] }
}
/// Line of a simple state for tests: C and D are constant.
#[cfg(test)]
pub fn plain() -> String { let v = |x: f64| vec![format!("{x}"); 8].join(","); format!("1:1.0:gauss:0.041/-0.08,1,0,-0.07,0.025,-0.028,-0.018,{},{}", v(0.2), v(1.2)) }
#[cfg(test)]
mod tests {
    use super::*;
    /// Regulators: R_S wider by a factor of span, rate (4 - eta) R - 2 z R', the form is read the same way as in fluct.
    #[test]
    fn wide() {
        let s = State::read(&plain().replace("-0.08,", "-0.08x1.8,")); let o = State::read(&plain()); assert!(s.span == 1.8 && o.span == 1. && s.cut == o.cut);
        for z in [0f64, 0.3, 1.1, 2.7] { let (k, b, y) = (s.den(z), s.bare(z), s.pace(z)); let r = |z: f64| [0.041 * (-z * z).exp(), -0.08 * (-(z / 1.8).powi(2)).exp()]; let h = 1e-5; let d = [0, 1].map(|i| (r(z + h)[i] - r(z - h)[i]) / (2. * h)); for i in 0..2 { assert!((k[i] - b[i] - r(z)[i]).abs() < 1e-15 && (y[i] - 4.07 * r(z)[i] + 2. * z * d[i]).abs() < 1e-9, "{z} {i}"); } assert!(b == o.bare(z) && k[0] == o.den(z)[0]); }
    }
    /// The series of C and D agree with the values everywhere, the slope and second derivative at the edge are continuous, beyond the edge - the fluct continuation. C and D with a real walk in z.
    #[test]
    fn edge() {
        let n = 24; let b = Basis::new(n, 0.3, END); let v = |f: &dyn Fn(f64) -> f64| b.z.iter().map(|z| f(*z).to_string()).collect::<Vec<_>>().join(","); let s = State::read(&format!("1:1.0:gauss:0.041/-0.08,1,0,-0.2,0.03,-0.02,-0.02,{},{}", v(&|z| 0.03 / (1. + z).powf(0.1)), v(&|z| 1.2 * (1. + z).powf(0.11))));
        for z in [3., 200., 207., 215., 235., 250., 259., 262., 320., 324., 330., 900.] { for k in 0..2 { let h = 0.01 * z; let f = |x: f64| s.cd(x)[k][0]; let j = s.cd(z)[k]; let d = (f(z + h) - f(z - h)) / (2. * h); let e = (f(z + h) - 2. * f(z) + f(z - h)) / (2. * h * h); println!("{z} {k}: {:.4e} {d:.4e} {:.4e} {e:.4e}", j[1], j[2]); assert!((j[1] - d).abs() < 2e-3 * j[1].abs() && (j[2] - e).abs() < 0.02 * j[2].abs() + 1e-3 * j[1].abs() / z, "{z} {k}"); if z > END { let a = b.jet([&s.c, &s.d][k], z); assert!((0..4).all(|i| (a[i] - j[i]).abs() < 1e-9 * a[i].abs()), "{a:?} {j:?}"); } } }
    }
}
