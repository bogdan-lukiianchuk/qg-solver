//! Scalar: couplings ½ sigma1 R (d phi)^2 and ½ sigma2 S^{ab} d_a phi d_b phi. Source sigma1 on S^4 (external mode l = 1, Delta = R/3) by the exact integral of order R and slopes of the exchange at p^4 - check of the sources on the wave (swift::Table); analysis of the wave (split) and the direct contribution to eta_phi (shift).
use crate::{flow::G, num::*, point::*, sphere};
use loops::func::{self, Jet};
/// G_phi = 1 / P and its rate at eta_phi in the regulator.
pub fn prop(a: f64, eta: f64, z: f64) -> F { let a = crate::point::matter(a); let v = func::var(z); let zz = func::mul(&v, &v); let r = func::mulk(&func::exp(&func::mulk(&zz, -1.)), a); let rd = func::add(&func::mul(&func::mulk(&r, 2.), &func::add(&func::con(1.), &func::mulk(&zz, 2.))), &func::mulk(&r, -eta)); let p: Jet = func::add(&v, &r); F { z0: z, j: [p, rd] }.inv() }
#[derive(Clone, Copy, Debug, Default)]
pub struct Out { /** order R: tadpoles of spin 2 and scalar, exchange */ pub r: [f64; 3], /** slopes at p^4: exchange with TT and with the scalar mode */ pub slope: [f64; 2] }
impl Out {
    /// Coefficient of R (d phi)^2 after subtracting (Delta phi)^2.
    pub fn source(&self) -> f64 { self.r.iter().sum::<f64>() - (self.slope[0] + self.slope[1]) / 3. }
}
pub fn run(p: &Point, eta: f64, n: usize) -> Out {
    let mut o = Out::default(); let t = N::t(1., 1); let r = t * t; let nt = 12; let pi = std::f64::consts::PI;
    for (z, w) in p.line(n, 0.) { let f = p.fy(z); let ph = prop(p.a, eta, z); let y = N::r(z); let w = w * G; let [gt, gs, _, _] = sphere::modes(&f, y, r); for (i, g) in [gt, gs].iter().enumerate() { o.r[i] += w * g.v[1][2] / 8.; }
        // pair (l, l + 1), m = l + 2, y = m^2 R / 12: graviton on one end, phi on the other; number of pairs (y - R / 12) / 2
        let s = t.k((z / 12.).sqrt()); let at = |e: f64| y + s.k(e) + r.k(1. / 48. - 3. / 16.);
        for e in [-1., 1.] { let zg = at(e); let u = t.k(1. / 3.) + N::r(2. * e * (z / 12.).sqrt()); let x = (N::r(1.) - r.k(1. / 3.) * zg.inv()) * u * u * sphere::scalar(&f, zg, r) * ph.at(at(-e)) * (y - r.k(1. / 12.)); let k = -w * 9. / 32.; o.r[2] += k * x.v[1][2]; }
        // flat background, momentum of phi t: the factor p is taken out of the vertex
        let (g, one) = (sphere::flat(&f), N::r(1.)); let q = z.sqrt(); for i in 1..=nt { let th = i as f64 * pi / (nt as f64 + 1.); let wt = w * z * 2. / (nt as f64 + 1.) * th.sin().powi(2); let c = th.cos(); let k = y + t.k(2. * q * c) + r; let v = (one.k(q) + t.k(c)).k(c) - (t + one.k(q * c)).k(0.25); let gp = ph.at(k);
            o.slope[1] -= wt * (v * v * g[1] * gp).v[1][2] * 4. / 3.; o.slope[0] -= wt * (r * g[0] * gp).v[1][2] * 2. / 3. * th.sin().powi(4); } }
    o
}
/// Scalar on the wave at momentum l: K of order om P^2 equals the order P^2 of sqrt g F(-nabla^2) plus P^2 z (6 s1 - s2 / 2) + 2 (l P)^2 s2; there are no other structures. F - the flat form, its series in t at momentum l + t.
/// at(0, k) - order t^k without the wave; at(1..3, 0) - order P^2 with l across P, along and at 45 degrees, at(.., 1) - order P^0. Answer: s1, s2, 0, F', residuals of order P^0 and the angular one.
pub fn split(l: f64, at: &dyn Fn(usize, usize) -> f64) -> [f64; 6] {
    let z = l * l; let f1 = at(0, 1) / (2. * l); let f2 = (at(0, 2) - f1) / (2. * z); let f3 = (at(0, 3) - 2. * l * f2) / (4. / 3. * z * l); let across = -(f1 + z * f2) / 2.; let along = 2. * f2 - z * f3 / 3.;
    let s2 = ((at(2, 0) - at(1, 0)) / z - along) / 2.; let s1 = ((at(1, 0) - across) / z + s2 / 2.) / 6.; [s1, s2, 0., f1, (at(1, 1) - 4. * at(0, 0) + 2. * z * f1) / z, (at(3, 0) - (at(1, 0) + at(2, 0)) / 2.) / z]
}
/// Direct contribution of coupling functions sigma1, sigma2 to dZ_phi (d-tilde) at external momentum l -> 0. far(z) - weakening of the coupling with curvature momentum. Second-order curvature takes sigma1(0); first-order R and S together with the variation of the function give (3/16) z [sigma1(z) - sigma1(0) + (sigma2(z) - sigma2(0)) / 4], the exchange - the square of 1 + z (sigma1 + sigma2 / 4) with the average of the ends.
pub fn shift(p: &Point, eta: f64, s: &[crate::form::Form; 2], far: &dyn Fn(f64) -> f64, n: usize) -> f64 { shift_by(p, eta, s, far, n, true) }
/// tails = false - without tadpoles with couplings, as in form::direct_by.
pub fn shift_by(p: &Point, eta: f64, s: &[crate::form::Form; 2], far: &dyn Fn(f64) -> f64, n: usize, tails: bool) -> f64 {
    let (a0, b0) = (s[0].at(0.), s[1].at(0.)); let mut o = 0.; for (z, w) in p.line(n, 0.) { let g = sphere::flat(&p.fy(z)); let ph = prop(p.a, eta, z).at(N::r(z)); let k = far(z); let (a, b) = (s[0].at(z), s[1].at(z)); let x = 1. + k * z * ((a0 + a) / 2. + (b0 + b) / 8.); let on = tails as u8 as f64;
        o += w * z * G * (g[0].k(0.625 - on * (1.25 * z * a0 + 0.625 * k * z * b0)) + g[1].k(0.125 + on * (0.125 * z * a0 + 0.0625 * k * z * b0 + 3. / 16. * k * z * (a - a0 + (b - b0) / 4.))) - (g[1] * ph).k(3. / 16. * z * x * x)).v[1][0]; } o
}
/// eta_phi with these couplings; d-tilde is linear in eta.
pub fn dimension(p: &Point, s: &[crate::form::Form; 2], far: &dyn Fn(f64) -> f64) -> f64 { dimension_by(p, s, far, true) }
pub fn dimension_by(p: &Point, s: &[crate::form::Form; 2], far: &dyn Fn(f64) -> f64, tails: bool) -> f64 { let (a, b) = (shift_by(p, 0., s, far, 8, tails), shift_by(p, 1., s, far, 8, tails)); -a / (1. + b - a) }
/// Direct contribution of the coupling to R into dZ_phi in the pull scheme (beyond shift with sigma2 alone): exact series in the external momentum l = t. Vertices phi(l) phi(k) h(q), k = l + q, scalar mode h = N (q q / q^2 - 1/4), N^2 = (4/3) G_S, dR = -(3/4) q^2 N:
/// minimal -y (h l k); remainder of the redefinition dR T, T = ½ (s_l + s_k) l k - ½ (s_l l^2 + s_k k^2) (¼ s phi^2 box R; nonzero at l = 0); redefinition rate ½ dR b(k^2) r(k^2). Plus two dR in one vertex: functions of -nabla^2 and second order U+ K U (trace::changed). Answer - [d-tilde at eta, contribution of the redefinition rate].
pub fn changed(p: &Point, eta: f64, b: &crate::form::Form, s: &[crate::form::Form; 2], far: &dyn Fn(f64) -> f64, n: usize) -> [f64; 2] {
    let nt = 10; let pi = std::f64::consts::PI; let l2 = N::t(1., 2); let fun = |j: Jet, z0: f64, z: N| F { z0, j: [j, [0.; func::J]] }.at(z); let (sl, ul) = (fun(s[0].jet(0.), 0., l2), fun(s[1].jet(0.), 0., l2)); let mut o = [0.; 2];
    for (z, w) in p.line(n, 0.) { let c = far(z) * z; let gs = sphere::flat(&p.fy(z))[1]; let ph = prop(p.a, eta, z); let (js, ju) = (s[0].jet(z), s[1].jet(z)); let v = func::var(z); let br = func::mul(&b.jet(z), &func::mulk(&func::exp(&func::mulk(&func::mul(&v, &v), -1.)), p.a));
        for i in 1..=nt { let th = i as f64 * pi / (nt as f64 + 1.); let wt = w * z * G * 2. / (nt as f64 + 1.) * th.sin().powi(2) * 4. / 3.; let t = N::t(z.sqrt() * th.cos(), 1); let k = N::r(z) + t.k(2.) + l2; let lk = l2 + t; let h = (t * t).k(1. / z) + t - lk.k(0.25);
            let (sk, uk) = (fun(js, z, k), fun(ju, z, k)); let extra = -(h * (ul + uk)).k(c / 8.); let min = extra - h; let half = (sl * l2 + sk * k).k(0.5); let tt = (sl + sk).k(0.5) * lk - half; let rest = tt.k(-0.75 * c); let dif = (k - l2).inv();
            let tad = (h * ((sk - sl) * lk - (sk * k - sl * l2)) * dif).k(0.75 * c) - (sk * ((sk * k + sl * l2).k(0.25) + tt)).k(9. / 16. * c * c) + (sk * extra).k(0.75 * c); let g = gs * ph.at(k);
            o[0] += wt * (gs * tad - g * (min + min + rest) * rest).v[1][2]; o[1] += wt * ((min + rest) * fun(br, z, k) * g).k(0.75 * c).v[0][2]; } } o
}
/// eta_phi in the pull scheme: b - redefinition rate (Form::pull), s - phi couplings.
pub fn dimension_pulled(p: &Point, b: &crate::form::Form, s: &[crate::form::Form; 2], far: &dyn Fn(f64) -> f64) -> f64 { let z = [crate::form::Form(vec![0.]), s[1].clone()]; let [a, b] = [0., 1.].map(|e| shift(p, e, &z, far, 8) + changed(p, e, b, s, far, 6).iter().sum::<f64>()); -a / (1. + b - a) }
/// Check of the whole second order together - checks::on_shell.
/// Yukawa in the pull scheme, what is not in form::pulled and on the sphere: [to dy / y; factor of rho_y; momentum-dependent part of rho_y from the redefinition]. phi - phi couplings, r - ψ couplings, b - redefinition rates [phi, ψ], eta - dimension of phi (ψ - in p.eta).
/// External phi with momentum zero through the remainder dR (-½ s k^2) goes over into phi(q): then the Yukawa and the ψ vertex, the ψ redefinition or the rho_y dR vertex. The redefinition gives rho_y = -½ s - rho1 at the field momentum after the vertex: in the exchange it is q^2 for external phi and ψ, while the rho_y equation takes it at zero.
pub fn yukawa_pulled(p: &Point, eta: f64, phi: &[crate::form::Form; 2], r: &[crate::form::Form; 2], b: &[crate::form::Form; 2], far: &dyn Fn(f64) -> f64, n: usize) -> [f64; 3] {
    let mut o = [0.; 3]; for (z, w) in p.line(n, 0.) { let (k, c) = (far(z), N::r(z)); let gs = sphere::flat(&p.fy(z))[1]; let (gp, gf) = (p.psi(1., z).at(c), prop(p.a, eta, z).at(c)); let s = k * phi[0].at(z); let x = 1. + 0.25 * k * z * (r[1].at(0.) + r[1].at(z)); let w = w * z * G; let z2 = z * z; let cut = [1. - z * gf.v[0][0], 1. - z * gp.v[0][0]]; let [bf, bp] = [0, 1].map(|i| k * b[i].at(z) * cut[i] * gs.v[0][0]);
        o[0] += w * z * z2 * (-3. / 16. * s * x * (gs * gp * gf).v[1][0] - 0.375 * bp * s * gf.v[0][0]);
        o[1] += w * k * z2 * (0.375 * z * s * (gs * gf).v[1][0] - 0.75 * bp - 0.375 * bf);
        // second order of the redefinition: y phi ψ-bar ψ (1 + rho R) with rho = rho_y + rho1(0) + ½ s(0) - the coupling before the redefinition, fields - U phi, U ψ; <dR^2> = ¾ z^2 G_S
        let (a, a0, q, q0) = (phi[0].at(z), phi[0].at(0.), r[0].at(z), r[0].at(0.)); let two = 0.75 * w * k * k * z2 * gs.v[1][0]; let first = 0.5 * a + q; let (da, dq) = (a - a0, q - q0); o[0] += two * (a0 * a / 8. + 0.5 * a * q + 0.25 * q * (q + q0) - (q0 + 0.5 * a0) * first); o[1] -= two * first;
        o[2] += w * k * z2 * -0.375 * x * (gs * gp).v[1][0] * -0.5 * (da + dq);
        // rho1(-D-slash^2) itself changes with the metric, d(-D-slash^2) = -(3/16) z N: almost cancels the ψ part in the exchange; -nabla^2 on a scalar has no such term
        o[2] += w * k * z * -3. / 16. * dq * gs.v[1][0];
        // rho_y vertex in pairs from o[1]: the external ψ after it carries q
        o[2] += w * k * z2 * (-dq * (0.375 * z * s * (gs * gf).v[1][0] - 0.375 * bf) + 0.375 * bp * (dq + da)); } o
}
