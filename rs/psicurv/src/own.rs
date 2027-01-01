//! Fluctuation propagator (rs/fluct): kappa_T = m + w_T z + D z^2, kappa_S = m - w_S z / 2 - (3/2) C z^2, regulator R_i = c_i e^{-z^2}, rate (4 - eta_h) R - 2 z R'. The loops contain A = (kappa + R) / 2.
//! What is not in the action w R + C R^2 + D Weyl^2, - m, (w_T - w) z, (w_S - w) z - enters together with the regulator, as a function of -nabla^2; w in vertices with curvature - Point::w.
use crate::point::Point;
use loops::func::{self, Fun, Jet};
/// fluct set: Chebyshev polynomials in x = 2 ln(1 + z / Z0) / LEN - 1, LEN = ln(1 + TOP / Z0).
const Z0: f64 = 0.3;
const TOP: f64 = 324.;
#[derive(Clone)]
pub struct Own { pub m: f64, pub wt: f64, pub ws: f64, /** c_T, c_S */ pub cut: [f64; 2], /** width of the scalar regulator: R_S = c_S e^(-(z / span)^2) */ pub span: f64, pub eta: f64, /** coefficients C and D */ pub c: Vec<f64>, pub d: Vec<f64>, /** the rate is carried by the whole line together with the vertices on the wave, not by the regulator alone (direct::Rate::Full) */ pub full: bool, /** curvature cubes in the h^3 and h^4 couplings */ pub cubes: Option<fluct::cubes::Cubes> }
impl Own {
    /// Line of the fluct solutions file "[cubes=...:]number:a:gauss:c_T/c_S,own,ws,eta_h,m,w_T,w_S,C..,D..". Returns a too. Only the direct loops know the cubes: they need cubed, and read stops at the prefix so that cubes are not lost silently.
    pub fn read(line: &str) -> (Own, f64) { let o = Own::cubed(line); assert!(o.0.cubes.is_none(), "this program does not compute curvature cubes: a line without the cubes= prefix is needed"); o }
    /// The same together with cubes.
    pub fn cubed(line: &str) -> (Own, f64) {
        let (cubes, line) = fluct::cubes::Cubes::split(line); let (id, l) = line.split_once(',').expect("solution line"); assert!(!id.contains('~'), "condensed set is not supported"); let r: Vec<&str> = id.split(':').collect(); assert!(r.len() == 4 && r[2] == "gauss", "the regulator a:gauss:c_T/c_S is needed, but the file has {id}"); let (cuts, span) = r[3].split_once('x').map_or((r[3], 1.), |(c, b)| (c, b.parse().unwrap())); assert!(span > 0. && span <= 2., "grids in |q| end at 2.5: at width {span} the regulator has not yet died out there"); let c: Vec<f64> = cuts.split('/').map(|x| x.parse().unwrap()).collect(); assert!(c.len() == 2, "mixture of regulators is not supported: {id}");
        let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect(); let n = (v.len() - 6) / 2; assert!(v.len() == 6 + 2 * n && n > 3); assert!(v[0] == 1. && v[1] == 0., "own functions and w_T in vertices are needed (own = 1, ws = 0), but the line has {} and {}", v[0], v[1]); let b = fluct::fun::Basis::new(n, Z0, TOP); (Own { m: v[3], wt: v[4], ws: v[5], cut: [c[0], c[1]], span, eta: v[2], c: b.coef(&v[6..6 + n]), d: b.coef(&v[6 + n..]), full: false, cubes }, r[1].parse().unwrap())
    }
    /// State for loops; w - the coupling w in vertices with curvature.
    pub fn point(self, a: f64, w: f64) -> Point { Point { w, a, c: Fun::constant(0.), d: Fun::constant(0.), eta: 0., hold: None, own: Some(std::sync::Arc::new(self)), lift: [[0.; 3]; 2] } }
    /// Rate of the function z^n f(z) in a denominator of dimension 4, divided by z^n: (4 - 2 n - eta_h) f - 2 z f'.
    pub fn pace(&self, z: f64, n: usize, f: &Jet) -> Jet { func::add(&func::mulk(f, 4. - 2. * n as f64 - self.eta), &func::mulk(&func::mul(&func::var(z), &func::der(f)), -2.)) }
    /// C and D as series around z.
    pub fn cd(&self, z: f64) -> [Jet; 2] {
        assert!(z <= TOP, "z = {z} beyond the last node"); let k = 2. / (TOP / Z0).ln_1p(); let x = func::add(&func::mulk(&func::ln(&func::add(&func::con(1.), &func::mulk(&func::var(z), 1. / Z0))), k), &func::con(-1.));
        // Chebyshev polynomials as series in the increment of x: T_{n+1} = 2 (x0 + dx) T_n - T_{n-1}; the substitution x(z) - once, in the sum
        const J: usize = std::mem::size_of::<Jet>() / 8; let x0 = x[0]; let mut o = [&self.c, &self.d].map(|c| { let mut o = [0.; J]; o[0] = c[0] + c[1] * x0; o[1] = c[1]; o }); let (mut s, mut t) = ([0.; J], [0.; J]); s[0] = 1.; t[0] = x0; t[1] = 1.;
        for (c, d) in self.c.iter().zip(&self.d).skip(2) { let mut u = [0.; J]; for k in 0..J { u[k] = 2. * x0 * t[k] - s[k]; } for k in 1..J { u[k] += 2. * t[k - 1]; } for k in 0..J { o[0][k] += c * u[k]; o[1][k] += d * u[k]; } s = t; t = u; }
        let mut step = x; step[0] = 0.; o.map(|o| { let mut r = func::con(o[J - 1]); for k in (0..J - 1).rev() { r = func::mul(&r, &step); r[0] += o[k]; } r })
    }
    /// C and D beyond the last node: the same continuation as in fluct::fun::Basis - a second-degree polynomial in 1/z from the values at 1; 0.8 and 0.64 of the edge. Five series coefficients around z.
    pub fn past(&self, z: f64) -> [[f64; 5]; 2] {
        let k = 2. / (TOP / Z0).ln_1p(); let at = [1., 0.8, 0.64]; let u = at.map(|f| 1. / (f * TOP));
        [&self.c, &self.d].map(|c| { let f = at.map(|a| { let x = k * (a * TOP / Z0).ln_1p() - 1.; let (mut s, mut t, mut o) = (1., x, c[0] + c[1] * x); for c in &c[2..] { (s, t) = (t, 2. * x * t - s); o += c * t; } o });
            let (a, e) = ((f[1] - f[0]) / (u[1] - u[0]), (f[2] - f[1]) / (u[2] - u[1])); let q = (e - a) / (u[2] - u[0]); let (c0, c1) = (f[0] - u[0] * a + u[0] * u[1] * q, a - (u[0] + u[1]) * q); let v = 1. / z;
            std::array::from_fn(|i| { let s = if i % 2 == 0 { 1. } else { -1. }; s * v.powi(i as i32) * (c1 * v + (i + 1) as f64 * q * v * v) + if i == 0 { c0 } else { 0. } }) })
    }
    /// Width of the regulator of mode i: spin 2, scalar.
    pub fn wide(&self, i: usize) -> f64 { if i == 1 { self.span } else { 1. } }
    /// Regulator of mode i, half: [R / 2, rate / 2].
    pub fn cut(&self, i: usize, z: f64) -> [f64; 2] { let z = z / self.wide(i); let r = 0.5 * self.cut[i] * (-z * z).exp(); [r, r * (4. - self.eta + 4. * z * z)] }
    /// Spin 2 and scalar: (kappa / 2 beyond w, C and D plus R / 2, rate / 2).
    pub fn rest(&self, w: f64, z: f64) -> [(Jet, Jet); 2] {
        let v = func::var(z); let g = |b: f64| func::exp(&func::mulk(&func::mul(&v, &v), -1. / (b * b))); [(self.wt - w, self.cut[0], g(1.)), (0.5 * (w - self.ws), self.cut[1], g(self.span))].map(|(k, c, g)| { let r = func::mulk(&g, 0.5 * c); let all = func::add(&r, &func::add(&func::con(0.5 * self.m), &func::mulk(&v, 0.5 * k))); let speed = self.pace(z, 0, if self.full { &all } else { &r }); (all, speed) })
    }
}
#[cfg(test)]
mod tests { use super::*;
    fn sample() -> Own { let n = 56; let b = fluct::fun::Basis::new(n, Z0, TOP); let f = |g: &dyn Fn(f64) -> f64| b.coef(&b.z.iter().map(|z| g(*z)).collect::<Vec<_>>()); Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(&|z| 0.02 + 0.05 * z / (1. + z)), d: f(&|z| 0.4 + 0.6 / (1. + z)), full: false, cubes: None } }
    /// Beyond the last node C and D are the same as in fluct, and without a jump at the edge.
    #[test]
    fn beyond() { let o = sample(); let b = fluct::fun::Basis::new(o.c.len(), Z0, TOP); for z in [324.5, 400., 1600.] { let j = o.past(z); for (j, c) in j.iter().zip([&o.c, &o.d]) { let e = b.jet(c, z); for i in 0..4 { assert!((j[i] - e[i]).abs() < 1e-9 * e[i].abs() + 1e-18, "{z} {i}: {} {}", j[i], e[i]); } let h = 1e-3 * z; let d = (o.past(z + h)[0][3] - o.past(z - h)[0][3]) / (8. * h); assert!((o.past(z)[0][4] - d).abs() < 1e-4 * d.abs()); } } let (a, b) = (o.cd(TOP), o.past(TOP)); for k in 0..2 { assert!((a[k][0] - b[k][0]).abs() < 1e-9); } }
    /// C and D as series against exact derivatives; A and the rate against kappa_T, kappa_S and R written directly; the flat denominator does not depend on w in vertices.
    #[test]
    fn denominators() {
        for span in [1., 1.7] { let o = Own { span, ..sample() }; for z in [0f64, 0.03, 0.7, 2.4, 9., 25.] { let [c, d] = o.cd(z); let u = 1. / (1. + z); for (k, (c, d)) in c.iter().zip(&d).take(4).enumerate() { let s = if k % 2 == 0 { 1. } else { -1. } * u.powi(k as i32 + 1); let e = [if k == 0 { 0.07 } else { 0. } - 0.05 * s, if k == 0 { 0.4 } else { 0. } + 0.6 * s]; assert!((c - e[0]).abs() < 1e-6 && (d - e[1]).abs() < 1e-5, "z {z} order {k}: {c} {d} vs {e:?}"); }
            for w in [o.wt, o.ws, 0.3] { let p = o.clone().point(1., w); let r = p.raw(z.max(1e-3)); let z = z.max(1e-3); let [c, d] = o.cd(z).map(|x| x[0]); for (i, (k, cut)) in [(o.m + o.wt * z + d * z * z, 0.041), (o.m - 0.5 * o.ws * z - 1.5 * c * z * z, -0.08)].into_iter().enumerate() { let u = if i == 1 { z / span } else { z }; let g = (-u * u).exp(); let (a, y) = (r.kin[i].j[0][0] + r.rho[i].j[0][0], r.rho[i].j[1][0]); let (ea, ey) = (0.5 * (k + cut * g), 0.5 * cut * g * (4. - o.eta + 4. * u * u)); let c = o.cut(i, z); assert!((c[0] - 0.5 * cut * g).abs() < 1e-15 && (c[1] - ey).abs() < 1e-15); assert!((a - ea).abs() < 1e-14 && (y - ey).abs() < 1e-14, "{a} {ea} {y} {ey}"); } } } }
    }
}
#[cfg(test)]
mod loops_once { use super::*; use crate::{swift::Table, trace::Kind};
    /// Table::poly against Table::run at couplings and eta not from the nodes.
    #[test]
    fn polynomial() {
        let n = 24; let b = fluct::fun::Basis::new(n, Z0, TOP); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); let o = Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: false, cubes: None }; let mut p = o.point(1., -0.029); p.eta = 0.37; let ls = [0.25, 1.45]; let rho = [0.31, -0.83];
        for kind in [Kind::Dirac, Kind::Scalar] { let t = Table::of(kind, 2, (4, 3, 6), (4, 3, 6), 1); let (x, c) = (t.run(&p, rho, &ls, 1), t.poly(&p, &ls, 1)); for (x, c) in x.iter().zip(&c) { for i in 0..6 { let y = crate::flow::at(&c[i], rho, 0.37); assert!((x[i] - y).abs() < 1e-9 * (1. + x[i].abs()), "{kind:?} {i}: {} {y}", x[i]); } } }
    }
}
