//! Couplings to curvature as functions of the ψ momentum: the same wave, but the external momentum l is finite, while the series is only in P. Operators: ½{R, r1(-D-slash^2) D-slash}, r2 ½{S^{ab}, gamma_a nabla_b}, r3 S^{ab} nabla_a nabla_b D-slash (dimension 8).
//! S^{ab} (- nabla_a nabla_b) D-slash - the sign at r3.
//! Order P^2 at om: V = al l + be (l P) P + ga (l P)^2 l / l^2. The factor Z(-D-slash^2) itself gives -Z[z1, z2] (z2 p1 + z1 p2), this is subtracted.
use crate::{flow::*, num::*, point::*, wave::*};
use loops::func::{self, Jet};
type P10 = [f64; 10];
/// Sources B1, B2, B3 at momentum l by monomials rho1^i rho2^j; err - violation of two identities: order P^0 against -2 l^3 Z', extra component at l at an angle of 45 degrees.
#[derive(Clone, Debug)]
pub struct Src { pub l: f64, pub b: [P10; 3], pub zp: P10, pub err: [P10; 2] }
/// External momentum, growth angle: directions of l with P along axis 0.
pub(crate) const H: f64 = std::f64::consts::FRAC_1_SQRT_2;
pub(crate) const L: [[f64; 4]; 3] = [[0., 1., 0., 0.], [1., 0., 0., 0.], [H, H, 0., 0.]];
type Acc = Vec<Vec<[[[f64; 10]; 5]; 4]>>; // point, l, set (0 - without wave), numbers
fn part(pts: &[Point], ls: &[f64], n: usize, base: &[(Base, bool)]) -> Acc {
    let mut o: Acc = vec![vec![[[[0.; 10]; 5]; 4]; ls.len()]; pts.len()]; let line = pts[0].line(n, ls.iter().fold(0., |m: f64, l| m.max(*l))); let fs: Vec<Vec<Fs>> = pts.iter().map(|p| line.iter().map(|(z, _)| p.fs(*z)).collect()).collect();
    for (b, flat) in base { for (iz, (z, w)) in line.iter().enumerate() { let s = z.sqrt(); let w = w * z * G; for (il, l) in ls.iter().enumerate() { for c in 0..if *flat { 1 } else { 3 } {
        let v: V = if *flat { let mut v = [O; 4]; v[0] = N::r(l / s) + N::t(1., 1); v } else { L[c].map(|x| N::r(x * l / s)) }; let d = b.legs(&v); let x0 = d.k0(); if x0 < 1e-12 { continue; }
        for (ip, p) in pts.iter().enumerate() { let mut e = [[[O; 4]; 10]; 2]; d.eval(b, &fs[ip][iz], &p.psi(*z, x0), &mut e); let o = &mut o[ip][il]; for m in 0..10 {
            if *flat { for k in 0..4 { o[0][k][m] += w * s.powi(1 - k as i32) * e[0][m][0].v[1][k]; } }
            else { for i in 0..2 { o[c + 1][i][m] += w / s * e[1][m][i].v[1][2]; o[c + 1][2 + i][m] += w * s * e[1][m][i].v[1][0]; } } } } } } } }
    o
}
/// From the accumulated numbers at(set, index) - B1, B2, B3, Z' and two residuals.
pub(crate) fn split(l: f64, at: &dyn Fn(usize, usize) -> f64) -> [f64; 6] {
    let z = l * l; // Z = V / l by a series in t, then in d = 2 l t + t^2
    let mut g = [0.; 4]; for k in 0..4 { g[k] = (at(0, k) - if k > 0 { g[k - 1] } else { 0. }) / l; } let z1 = g[1] / (2. * l); let z2 = (g[2] - z1) / (4. * z); let z3 = (g[3] - 4. * l * z2) / (8. * l * z);
    let al = at(1, 1) / l; let all = at(2, 0) / l; let be = (at(3, 0) - at(3, 1)) / (l * H); let ga = all - al - be;
    [(0.75 * al + 0.25 * all + z1 / 4. + z * z2 + z * z * z3 / 2.) / 6., (be - z1) / 2., (ga / z + 2. * z * z3) / 2., z1, at(1, 3) / l + 2. * z * z1, at(3, 1) / (l * H) - al - ga / 2.]
}
/// For each point - sources at all ls; nt, nf - angles, na - angles without wave.
pub fn sources(pts: &[Point], ls: &[f64], n: usize, nt: usize, nf: usize, na: usize) -> Vec<Vec<Src>> {
    let mut a: Vec<Vec<([f64; 4], f64, bool)>> = vec![vec![]; 2]; for (i, x) in angles(nt, nf).into_iter().map(|x| (x.0, x.1, false)).chain(angles(na, 1).into_iter().map(|x| (x.0, x.1, true))).enumerate() { a[i % 2].push(x); }
    let r: Vec<Acc> = std::thread::scope(|s| { let h: Vec<_> = a.iter().map(|a| s.spawn(move || { let base: Vec<_> = a.iter().map(|(q, w, f)| (Base::new(*q, *w, if *f { [0.; 4] } else { [1., 0., 0., 0.] }), *f)).collect(); part(pts, ls, n, &base) })).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() });
    (0..pts.len()).map(|ip| ls.iter().enumerate().map(|(il, &l)| { let at = |c: usize, k: usize, m: usize| r[0][ip][il][c][k][m] + r[1][ip][il][c][k][m]; let mut o = Src { l, b: [[0.; 10]; 3], zp: [0.; 10], err: [[0.; 10]; 2] };
        for m in 0..10 { let v = split(l, &|c, k| at(c, k, m)); for i in 0..3 { o.b[i][m] = v[i]; } o.zp[m] = v[3]; o.err[0][m] = v[4]; o.err[1][m] = v[5]; }
        o }).collect()).collect()
}
/// Sources on the working grid: up to l = 1.1, 8 x 6 angles are enough, beyond that 14 x 10 are taken; radial grid - up to l + 2.5.
pub fn sample(pts: &[Point], ls: &[f64]) -> Vec<Vec<Src>> { let (a, b): (Vec<f64>, Vec<f64>) = ls.iter().partition(|l| **l < 1.1); let mut o = if a.is_empty() { vec![vec![]; pts.len()] } else { sources(pts, &a, 3, 8, 6, 20) }; if !b.is_empty() { for (o, x) in o.iter_mut().zip(sources(pts, &b, 3, 14, 10, 32)) { o.extend(x); } } o }
/// Smooth function of momentum: sum c_k u^k, u = 1 / (1 + z).
#[derive(Clone, Debug)]
pub struct Form(pub Vec<f64>);
impl Form {
    pub fn jet(&self, z: f64) -> Jet { let u = func::div(&func::con(1.), &func::add(&func::var(z), &func::con(1.))); let mut o = [0.; func::J]; for c in self.0.iter().rev() { o = func::add(&func::mul(&o, &u), &func::con(*c)); } o }
    pub fn at(&self, z: f64) -> f64 { let u = 1. / (1. + z); self.0.iter().rev().fold(0., |s, c| s * u + c) }
    /// Source that creates this coupling: -(2 + eta) r - 2 z r'. In the scheme without coupling to R this is the rate of field redefinition. z d(u^k)/dz = -k (u^k - u^{k+1}).
    pub fn pull(&self, eta: f64) -> Form { let mut o = vec![0.; self.0.len() + 1]; for (k, c) in self.0.iter().enumerate() { o[k] += c * (2. * k as f64 - 2. - eta); o[k + 1] -= 2. * k as f64 * c; } Form(o) }
}
/// Solution of (d + eta) r + 2 z r' = -B: r(z) = -½ int_0^1 s^{(d + eta) / 2 - 1} B(z s) ds; B - z nodes, between them cubically in |l|, beyond the last - as 1/z^2; then a fit.
pub fn flow(d: f64, eta: f64, z: &[f64], b: &[f64]) -> Form {
    let q: Vec<f64> = z.iter().map(|z| z.sqrt()).collect(); let n = q.len(); let f = |x: f64| -> f64 { let y = x.sqrt(); if y >= q[n - 1] { return b[n - 1] * (z[n - 1] / x).powi(2); } let i = q.partition_point(|a| *a <= y).clamp(2, n - 2) - 2; (i..i + 4).map(|j| b[j] * (i..i + 4).filter(|k| *k != j).map(|k| (y - q[k]) / (q[j] - q[k])).product::<f64>()).sum() };
    let g = loops::sum::gauss(12); let k = d + eta; let r = |z: f64| -> f64 { (0..12).map(|i| { let (a, h) = (i as f64 / 12., 1. / 12.); g.iter().map(|(x, w)| { let t = a + h * (x + 1.) / 2.; w * h / 2. * t.powf(k - 1.) * -f(z * t * t) }).sum::<f64>() }).sum() }; // s = t^2
    let z: Vec<f64> = (0..70).map(|i| (i as f64 * 0.08).powi(2)).collect(); fit(&z, &z.iter().map(|z| r(*z)).collect::<Vec<_>>(), 20.)
}
/// Direct contribution of coupling functions: dZ_ψ and dy/y at R = 0 without rho_y (with d-tilde). far(z) - weakening of the coupling with curvature momentum z, far(0) = 1.
/// External momentum l -> 0, internal k^2 = z: tadpoles with second-order R take the coupling at zero; first-order R with the variation r1(-D-slash^2) D-slash gives (3/16) z (½ z r' + r - r0); in the exchange A = (3/8)(1 + 2 z r(z) + ½ z r2), r2 - average of the ends, its derivative is dropped (contribution ~1e-4). The tadpole with S consists entirely of first-order S, so it weakens together with it.
pub fn direct(p: &Point, r: &[Form; 2], far: &dyn Fn(f64) -> f64, n: usize) -> [f64; 2] { direct_by(p, r, far, n, true) }
/// tails = false - without tadpoles with couplings (two h in one vertex): they enter the hh vertices (direct), and the exchange remains.
pub fn direct_by(p: &Point, r: &[Form; 2], far: &dyn Fn(f64) -> f64, n: usize, tails: bool) -> [f64; 2] {
    let (r0, r20) = (r[0].at(0.), r[1].at(0.)); let mut o = [0.; 2];
    for (z, w) in p.line(n, 0.) { let q = p.raw(z); let c = N::r(z); let g: [N; 2] = std::array::from_fn(|i| q.top[i].inv().at(c)); let ps = q.psi.at(c); let dp = F { z0: z, j: q.psi.j.map(|j| func::der(&j)) }.at(c);
        let k = far(z); let j = r[0].jet(z); let (a, da) = (k * j[0], k * j[1]); let b0 = k * r0; let x = 1. + 2. * a * z + 0.25 * k * z * (r20 + r[1].at(z)); let a0 = 0.375 * x;
        let on = tails as u8 as f64; let tad = g[0].k(5. / 32. - on * (1.25 * z * r0 + 0.3125 * k * z * r20)) + g[1].k(1. / 32. + on * (z * r0 / 8. + k * z * r20 / 32. + 3. / 16. * z * (0.5 * z * da + a - b0)));
        let ex = (dp.k(z * z) - ps.k(z)).k(a0 * a0 / 2.) + ps.k(a0 * (1.5 * z * z * (b0 + a) + 0.75 * z * z * z * da)); let w = w * z * G; o[0] += w * (tad - (g[1] * ex).k(1. / 3.)).v[1][0]; o[1] += w * (g[1] * ps * ps).k(3. / 64. * z * z * x * x).v[1][0]; }
    o
}
/// Vertex with rho_y in the exchange: d-tilde dy/y per unit rho_y at first-order R in h. Together with the tadpoles -(5/4) z G_T + z G_S / 8 - the factor of rho_y in flow::mass.
pub fn yukawa_leg(p: &Point, r: &[Form; 2], far: &dyn Fn(f64) -> f64, n: usize) -> f64 { let r20 = r[1].at(0.); p.line(n, 0.).iter().map(|(z, w)| { let z = *z; let q = p.raw(z); let c = N::r(z); let k = far(z); let x = 1. + k * z * (2. * r[0].at(z) + 0.25 * (r20 + r[1].at(z))); w * z * G * k * (q.top[1].inv().at(c) * q.psi.at(c)).k(-0.375 * z * z * x).v[1][0] }).sum() }
/// Second order of the redefinition (trace::changed) in dZ_ψ, d-tilde: two dR in one vertex, -¼ dR^2 (rho1(k)^2 k-slash + rho1(k) rho1(l) l-slash) and the product with the rho2 vertex; average over angles at l -> 0.
pub fn replaced(p: &Point, r: &[Form; 2], far: &dyn Fn(f64) -> f64, n: usize) -> f64 { let (r0, r20) = (r[0].at(0.), r[1].at(0.)); p.line(n, 0.).iter().map(|(z, w)| { let z = *z; let k = far(z); let (a, b) = (r[0].jet(z), r[1].jet(z)); let g = crate::sphere::flat(&p.fy(z))[1].v[1][0]; -w * z * G * k * k * g * (3. / 16. * z * z * (a[0] * (a[0] + r0) + z * a[0] * a[1]) + 3. / 128. * z * z * z * (a[1] * (r20 + b[0]) + a[0] * b[1])) }).sum() }
/// Direct contribution of the field redefinition in the scheme rho1 = 0: added term to [dZ_ψ, dy/y], already a rate. b, s - redefinition rates of ψ and phi (Form::pull). Redefinition vertex - ½ b(k^2) dR R_k at the inner end of the field line, the other exchange vertex is the former one.
pub fn pulled(p: &Point, b: &Form, s: &Form, r2: &Form, far: &dyn Fn(f64) -> f64, n: usize) -> [f64; 2] {
    let r20 = r2.at(0.); let mut o = [0.; 2]; for (z, w) in p.line(n, 0.) { let q = p.raw(z); let g = 1. / q.top[1].j[0][0]; let v = func::var(z); let inv = func::div(&v, &func::add(&v, &func::mulk(&func::exp(&func::mulk(&func::mul(&v, &v), -1.)), p.a))); let f = func::add(&func::con(1.), &func::mulk(&func::sqrt(&inv), -1.)); let bf = func::mul(&b.jet(z), &f);
        let k = far(z); let x = 1. + 0.25 * k * z * (r20 + r2.at(z)); let w = w * z * G * g * k * x; o[0] -= w * 3. / 32. * z * z * bf[1]; o[1] += w * 3. / 16. * z * (1. - f[0]) * (bf[0] + s.at(z) * (1. - inv[0])); } o
}
/// The same together with self-consistent eta_ψ: [eta_ψ, y'/y] at eta_phi.
pub fn slope(p: &Point, r: &[Form; 2], phi: f64, far: &dyn Fn(f64) -> f64) -> [f64; 2] { slope_with(p, r, phi, far, [0.; 2]) }
/// more - added term to the rates dZ_ψ and dy/y (pulled).
pub fn slope_with(p: &Point, r: &[Form; 2], phi: f64, far: &dyn Fn(f64) -> f64, more: [f64; 2]) -> [f64; 2] { slope_by(p, r, phi, far, more, true) }
pub fn slope_by(p: &Point, r: &[Form; 2], phi: f64, far: &dyn Fn(f64) -> f64, more: [f64; 2], tails: bool) -> [f64; 2] { let at = |e: f64| { let d = direct_by(&Point { eta: e, ..p.clone() }, r, far, 8, tails); [d[0] + more[0], d[1] + more[1]] }; let (a, b) = (at(0.), at(1.)); let e = -a[0] / (1. + b[0] - a[0]); [e, e + phi / 2. + a[1] + e * (b[1] - a[1])] }
/// Functions r1, r2 of the point: B at ls with constant rho in the loop, at z = 0 - the former calculation. The constant is not r(0) but r(1): in the loop ψ carries z ~ 1.
pub fn forms(c: &Coef, s: &[Src], rho: [f64; 2], eta: f64) -> [Form; 2] { let z: Vec<f64> = std::iter::once(0.).chain(s.iter().map(|s| s.l * s.l)).collect(); [(&c.b1, 0), (&c.b2, 1)].map(|(b, i)| { let v: Vec<f64> = std::iter::once(at(b, rho, eta)).chain(s.iter().map(|s| poly(&s.b[i], rho))).collect(); flow(2., eta, &z, &v) }) }
/// Functions r1, r2 by rows swift::Table::run; B(0) - continuation in l^2 from the first two l.
pub fn series(ls: &[f64], v: &[[f64; 6]], eta: f64) -> [Form; 2] { let z: Vec<f64> = std::iter::once(0.).chain(ls.iter().map(|l| l * l)).collect(); [0, 1].map(|i| { let b0 = v[0][i] - (v[1][i] - v[0][i]) * z[1] / (z[2] - z[1]); let b: Vec<f64> = std::iter::once(b0).chain(v.iter().map(|v| v[i])).collect(); flow(2., eta, &z, &b) }) }
/// Fit by powers u^1..u^7 (decay 1 / z far away); w0 - weight of node z = 0.
pub fn fit(z: &[f64], y: &[f64], w0: f64) -> Form { const K: usize = 7; let (mut m, mut v) = (vec![vec![0.; K]; K], vec![0.; K]); for (z, y) in z.iter().zip(y) { let u = 1. / (1. + z); let w = if *z == 0. { w0 } else { 1. }; for a in 0..K { v[a] += w * y * u.powi(a as i32 + 1); for b in 0..K { m[a][b] += w * u.powi((a + b) as i32 + 2) + if a == b { 1e-10 } else { 0. }; } } } Form(std::iter::once(0.).chain(func::solve(m, v)).collect()) }
