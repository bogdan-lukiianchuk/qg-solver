//! ψ loop on S^4 exactly by the spectrum: the external state is a Killing spinor, D-slash e = i (2/a) e, a^2 = 12 / R. The vertex with tr h = 0 on it is ¼ (div h) gamma, so TT modes enter only through the tadpole, and the exchange with the scalar mode sigma_l is closed in the plane {sigma e, d-slash sigma e}.
//! Sums over l are integrals over y = (l + 3/2)^2 R / 12; Euler-Maclaurin corrections are of order R^2. Series are in t = sqrt R.
use crate::num::*;
/// Functions around z = y: a - denominators without regulator are assembled here, rho - regulators (tau part - the rate), psi - G_ψ(z), c, d, dd - C, D, D'.
pub struct Fy { pub y: f64, pub rho: [F; 2], pub psi: F, pub c: F, pub d: F, pub dd: F, pub c0: N, pub d0: N, pub w: N }
/// Modes at given R: (G_T with measure, G_S with measure, z_T, z_S). The measure is taken relative to dy / 16 pi^2.
pub fn modes(f: &Fy, y: N, r: N) -> [N; 4] {
    let h = |x: f64| r.k(x); let zt = y - h(17. / 48.); let zs = y - h(3. / 16.); let ph = f.w + f.c0 * r;
    let at = (ph * (zt + h(1. / 6.)) + (f.d.at(zt) * zt + (f.d0 * r).k(1. / 6.)) * (zt + h(1. / 3.))).k(0.5) + f.rho[0].at(zt);
    [at.inv() * (y - h(25. / 48.)).k(5.), scalar(f, zs, r) * (y - h(1. / 48.)), zt, zs]
}
/// Propagator of the scalar mode at eigenvalue zs of the operator -nabla^2 on scalars.
pub fn scalar(f: &Fy, zs: N, r: N) -> N { let zz = zs - r.k(2. / 3.); let a = (-(zs * (f.w + r * f.c0 + f.c.at(zs) * (zs.k(3.) - r))).k(0.5) + r * (zz * (f.d.at(zz) - f.d0)).k(1. / 12.) - r * (zz * zz * f.dd.at(zz)).k(1. / 6.)).k(0.5) + f.rho[1].at(zz); a.inv() }
/// G_T and G_S of the flat background at z = y.
pub fn flat(f: &Fy) -> [N; 2] { let y = N::r(f.y); [((y * y * f.d.at(y)).k(0.5) + (y * f.w).k(0.5) + f.rho[0].at(y)).inv(), scalar(f, y, O)] }
/// Series in t = sqrt R: [factor of D-slash; mass without rho_y; mass at rho_y], integrand with dy / 16 pi^2.
pub fn eval(f: &Fy, r1: f64, r2: f64) -> [N; 3] {
    let t = N::t(1., 1); let r = t * t; let y = N::r(f.y); let [gt, gs, zt, zs] = modes(f, y, r); let one = N::r(1.); let ru = one + r.k(r1);
    let tad = ru * (gt + gs).k(1. / 32.) + (gt * (zt + r.k(1. / 6.))).k(-r1 / 4. - r2 / 16.) + (gs * zs).k(r1 / 8. + r2 / 32.); let ty = (gt * (zt + r.k(1. / 6.))).k(-0.25) + (gs * zs).k(0.125);
    let e = exchange(f, y, t, r1, r2, zs); let tl = shift(e[0]); [tad - gs * tl.k(3f64.sqrt()), gs * e[1], ty + gs * e[2]]
}
/// Division by t.
fn shift(x: N) -> N { debug_assert!(x.v[0][0].abs() + x.v[1][0].abs() < 1e-9 * (1. + x.v[0][1].abs() + x.v[1][1].abs())); N { v: x.v.map(|r| [r[1], r[2], r[3], 0.]) } }
/// Per scalar mode: <W e| g |W e>, <W e| g^2 |W e> and the coefficient of rho_y, g(mu) = mu G(mu^2) / (1 + rho1 R mu^2 G).
fn exchange(f: &Fy, y: N, t: N, r1: f64, r2: f64, z: N) -> [N; 3] {
    let r = t * t; let l0 = t.k(1. / 3f64.sqrt()); let ia = l0.k(0.5); let x = y.sqrt(); let mu = [x + ia.k(0.5), -x + ia.k(0.5)]; let g = mu.map(|m| { let p = f.psi.at(m * m); m * p * (N::r(1.) + (r * m * m * p).k(r1)).inv() });
    let n2 = (z * (z - r.k(1. / 3.))).k(0.75).inv(); let n = n2.sqrt(); let ni = n.inv(); let a = (N::r(1.) + r.k(r1)) * n * (z - r.k(1. / 3.)).k(3. / 16.) + ni.k(r1 / 2. + r2 / 8.); let b = ni.k(r1); let lb = l0 * b;
    let w2 = lb * lb + a * a * z; let dm = l0 * lb * lb - a * a * z * ia + (lb * a * z).k(2.); let dif = (mu[0] - mu[1]).inv(); let form = |g: [N; 2]| -> (N, N, N) { let c1 = (g[0] - g[1]) * dif; let c0 = g[0] - c1 * mu[0]; (c0 * w2 + c1 * dm, c0, c1) };
    let (e1, c0, c1) = form(g); let (e2, _, _) = form(g.map(|g| g * g)); [e1, e2, r * e2 - ((c0 * lb + c1 * (l0 * lb + z * a)) * ni).k(2.)]
}
