//! Sources of order R^2 on S^4: direct sums over the spectrum at small finite R, the order is extracted by a polynomial. External states - a Killing spinor (D-slash = i mu, mu^2 = R/3), phi = const in the Yukawa and wave l = 1 (-nabla^2 = R/3) for the scalar: they have no exchange with TT.
//! Scalar mode H = traceless(nabla nabla sigma), z - its -nabla^2, norm H^2 = ¾ z (z - R/3). Vertices through eigenvalues, there is no explicit curvature in them:
//!   <nu| H^{ab} gamma_a nabla_b + ½ div H |mu> = i <nu|sigma|mu> (nu + mu) / 2 (z / 4 - (nu - mu)^2);  int H^{ab} d_a chi d_b phi = <chi|sigma|phi> (z (z + x + y) / 8 - (x - y)^2 / 4).
use crate::{flow::G, num::N, point::Point};
/// Value and d-tilde.
#[derive(Clone, Copy, Debug)]
pub struct D(pub f64, pub f64);
impl D { pub fn k(self, x: f64) -> D { D(self.0 * x, self.1 * x) } fn inv(self) -> D { D(1. / self.0, -self.1 / (self.0 * self.0)) } }
impl std::ops::Add for D { type Output = D; fn add(self, b: D) -> D { D(self.0 + b.0, self.1 + b.1) } }
impl std::ops::Mul for D { type Output = D; fn mul(self, b: D) -> D { D(self.0 * b.0, self.0 * b.1 + self.1 * b.0) } }
fn num(x: N) -> D { D(x.v[0][0], x.v[1][0]) }
/// G_ψ = 1 / sqrt(z P) and G_phi = 1 / P (same for the vector) with P = z + a e^{-z^2}, with rates.
pub fn fermi(a: f64, eta: f64, z: f64) -> D { let r = crate::point::matter(a) * (-z * z).exp(); let p = z + r; let f = (p / z).sqrt(); let fd = r * (1. + 2. * z * z) / (p * z).sqrt() - eta * (f - 1.); D(1. / (z * f), -fd / (z * f * f)) }
pub fn bose(a: f64, eta: f64, z: f64) -> D { let r = crate::point::matter(a) * (-z * z).exp(); let p = z + r; D(1. / p, -r * (2. + 4. * z * z - eta) / (p * p)) }
/// Couplings, constant: rho1, rho2, rho_y for ψ and the Yukawa, sigma1, sigma2 for phi at R; g = [ψ, Yukawa, phi] at R^2.
#[derive(Clone, Copy, Default, Debug)]
pub struct Curv { pub r1: f64, pub r2: f64, pub ry: f64, pub s1: f64, pub s2: f64, pub g: [f64; 3] }
impl Curv {
    /// 1 + coupling R + g R^2 and the derivative in R, [ψ, Yukawa, phi].
    fn at(&self, r: f64) -> [(f64, f64); 3] { let c = [self.r1, self.ry, self.s1]; std::array::from_fn(|i| (1. + c[i] * r + self.g[i] * r * r, c[i] + 2. * self.g[i] * r)) }
}
/// Top of the sums over y: regulator rates there are below 1e-15.
const TOP: f64 = 6.;
/// Propagators G_T(L), G_S(L), L >= 2, from the action - w R - ½ R C(-nabla^2) R + Ric D(-nabla^2) Ric - ⅓ R D(-nabla^2) R exactly in R. The flat part outside the action - m, (w_T - w) z, (w_S - w) z and the regulator - is taken as a function of -nabla^2 on the tensor h; reg R - shift of the regulator argument: 0 or 2/3 (Lichnerowicz operator).
fn grav(p: &Point, r: f64, zt: f64, zs: f64, reg: f64) -> [D; 2] {
    assert!(!p.full(), "sums on the sphere are computed only for the regulator rate: the top TOP is small for the full one"); let zz = zs - 2. / 3. * r; let (a, b, c) = (p.fy(zt), p.fy(zs), p.fy(zz)); let j = |f: &crate::num::F| f.j[0][0]; let num = |x: crate::num::N| x.v[0][0]; let (ph, d0) = (num(a.w) + num(a.c0) * r, num(a.d0)); let n2 = 0.75 * zs * (zs - r / 3.); let t = zt + r / 6.;
    let at = 0.5 * (ph * t + j(&a.d) * t * t + d0 * r / 6. * t); let s = -0.25 * zs * ph - n2 * j(&b.c) + zs * zs * j(&c.d) / 8. - n2 * j(&b.d) / 6. - r * d0 * zs / 24.;
    let rest = |i: usize, z: f64, f: &crate::num::F| { let v = D(f.j[0][0], f.j[1][0]); if reg == 0. { return v; } let o = p.own.as_ref().expect("regulator shift exists only for the fluct propagator"); let (a, b) = (o.cut(i, z + reg * r), o.cut(i, z)); D(v.0 + a[0] - b[0], a[1]) };
    [(rest(0, zt, &a.rho[0]) + D(at, 0.)).inv(), (rest(1, zz, &c.rho[1]) + D(s, 0.)).inv()]
}
/// G_T(z) and G_S(z) on the flat background; reg - instead of them the derivative in R from the shift of the regulator argument: - reg G^2 A'.
pub fn still(p: &Point, z: f64, reg: Option<f64>) -> [D; 2] { let g = crate::sphere::flat(&p.fy(z)).map(num); let Some(x) = reg else { return g }; let o = p.own.as_ref().expect("regulator shift exists only for the fluct propagator"); [0, 1].map(|i| { let [r, v] = o.cut(i, z); (g[i] * g[i] * D(-2. * z * r, 8. * z * r - 2. * z * v)).k(-x / o.wide(i).powi(2)) }) }
/// Graviton modes at given R: L, z_T, z_S, G_T and G_S without measure, measures dim / Vol. Computed once for all fields and eta.
pub struct Level { l: f64, zt: f64, zs: f64, g: [D; 2], n: [f64; 2] }
pub fn levels(p: &Point, r: f64, reg: f64) -> Vec<Level> { (2..).map(|l| l as f64).map(|l| (l, (l + 1.5) * (l + 1.5) * r / 12.)).take_while(|x| x.1 <= TOP * p.own.as_ref().map_or(1., |o| o.span.max(1.))).map(|(l, y)| { let (zt, zs) = (y - 17. / 48. * r, y - 3. / 16. * r); let dy = (l + 1.5) * r / 6.; Level { l, zt, zs, g: grav(p, r, zt, zs, reg), n: [5. * (y - 25. / 48. * r) * dy * G, (y - r / 48.) * dy * G] } }).collect() }
/// Corrections to D-slash on the Killing spinor, to y and to -nabla^2 on the l = 1 wave, d-tilde; eta - dimension of phi (ψ - in p.eta).
pub fn loops(p: &Point, eta: f64, r: f64, c: &Curv, levels: &[Level]) -> [f64; 3] {
    let mut o = [0.; 3]; let mu = (r / 3.).sqrt(); let psi = |nu: f64| fermi(p.a, p.eta, nu * nu); let [(one, r1), (yu, ry), (sc, s1)] = c.at(r);
    for Level { l, zt, zs, g: [gt, gs], n: [nt, ns] } in levels { let (l, zt, zs, gt, gs, nt, ns) = (*l, *zt, *zs, *gt, *gs, *nt, *ns);
        let h2 = gt.k(nt) + gs.k(ns); let r2 = gt.k(-0.25 * nt * (zt + r / 6.)) + gs.k(0.125 * ns * zs); // <h^2>, average of second-order R
        let dr2 = gs.k(ns * 0.75 * zs * (zs - r / 3.)); for (o, g) in o.iter_mut().zip(c.g) { *o += dr2.k(g).1; }
        o[0] += h2.k(one / 32.).1 + r2.k(r1 + 0.25 * c.r2).1; o[1] += r2.k(ry).1; o[2] += h2.k(sc / 8.).1 + r2.k(s1 + 0.5 * c.s2).1;
        let n2 = 0.75 * zs * (zs - r / 3.); let gs = gs.k(ns / n2);
        // sigma_L x Killing: nu = mu / 4 +- sqrt(9 mu^2 / 16 + z), weights from <nu> = mu
        let q = (9. / 16. * mu * mu + zs).sqrt(); let nu = [0.25 * mu + q, 0.25 * mu - q]; let ex = |f: &dyn Fn(f64, f64) -> D| (0..2).fold(D(0., 0.), |s, i| { let w = (mu - nu[1 - i]) / (nu[i] - nu[1 - i]); s + f(nu[i], w) });
        // vertex / i: -½ V (1 + rho1 R) + rho1 dR (nu + mu) / 2 + rho2 S^{ab} gamma_a nabla_b, first-order S^{ab} = -¼ z H (H - diffeomorphism and dilation 2 om = ¼ z sigma, S = -2 nabla nabla om); dR = n2 sigma
        let v = |nu: f64| { let w = 0.5 * (nu + mu) * (0.25 * zs - (nu - mu).powi(2)); -0.5 * one * w + r1 * n2 * 0.5 * (nu + mu) - 0.25 * c.r2 * zs * w }; let g = |nu: f64| { let f = psi(nu).inv().k(1. / (nu * nu)); (f + D(one - 1., 0.)).k(nu).inv() };
        o[0] -= (gs * ex(&|nu, w| g(nu).k(w * v(nu).powi(2)))).1 / mu; o[1] += (gs * ex(&|nu, w| (g(nu) * g(nu)).k(w * v(nu).powi(2) * yu))).1; o[1] += (gs * ex(&|nu, w| g(nu).k(-2. * w * v(nu) * ry * n2))).1;
        // sigma_L x wave l = 1: phi with l' = L +- 1, fractions (L + 3) / (2 L + 3) and L / (2 L + 3)
        let x = r / 3.; for (k, w) in [(l + 1., (l + 3.) / (2. * l + 3.)), (l - 1., l / (2. * l + 3.))] { let y = k * (k + 3.) * r / 12.; let v = -(sc + 0.25 * c.s2 * zs) * (zs * (zs + x + y) / 8. - (x - y).powi(2) / 4.) + s1 * n2 * 0.5 * (x + y - zs); let f = bose(p.a, eta, y).inv(); o[2] -= (gs * (f + D((sc - 1.) * y, 0.)).inv()).k(w * v * v).1 / x; } } o
}
/// Correction to ¼ F^2 on a Killing vector (M = -nabla^2 + Ric, M A = R/2 A) and the slope in M on the flat background: source R F^2 = order R minus slope / 2. The vector regulator is a function of M, eta - its dimension.
/// Vertices: scalar mode -½ <A'|sigma|A> (z (m + m') - m' (m' - m)), TT - <A'|h A> (m' - z_T - R/6); A' - levels n = L -+ 1 with M = (n + 1)(n + 2) R / 12; their weights are found from the moments 1, -nabla^2, nabla^4 on the transverse part of sigma A and on h A, for n = L an exact zero came out.
pub fn vector(p: &Point, eta: f64, r: f64, levels: &[Level]) -> f64 {
    let m = r / 2.; let mut o = 0.; for Level { l, zt, zs, g: [gt, gs], n: [nt, ns] } in levels { let (l, zt, zs, gt, gs, nt, ns) = (*l, *zt, *zs, *gt, *gs, *nt, *ns);
        o += (gt.k(nt) + gs.k(ns)).1 / 6.;
        for (n, ws, wt) in [(l - 1., 0.75 * (l - 1.), 0.25 * (l + 1.)), (l + 1., 0.75 * (l + 4.), 0.25 * (l + 2.))] { let k = (n + 1.) * (n + 2.) * r / 12.; let c = 1. / ((2. * l + 3.) * m); let f = bose(p.a, eta, k); let vs = -0.5 * (zs * (m + k) - k * (k - m)); let vt = k - zt - r / 6.; o -= ((gs * f).k(c * ws * vs * vs * ns / (0.75 * zs * (zs - r / 3.))) + (gt * f).k(c * wt * vt * vt * nt)).1; } } o
}
/// The same on the flat background at momentum x = l^2, transverse polarization.
pub fn vector_plane(p: &Point, eta: f64, x: f64, n: usize, nt: usize) -> f64 {
    let mut o = 0.; let l = x.sqrt(); let pi = std::f64::consts::PI; let modes = fluct::geom::modes([0., 1.]); let m4 = |h: &[f64; 16], v: &[f64; 4]| -> [f64; 4] { std::array::from_fn(|i| (0..4).map(|j| h[4 * i + j] * v[j]).sum()) }; let dot = |a: &[f64; 4], b: &[f64; 4]| (0..4).map(|i| a[i] * b[i]).sum::<f64>();
    for (z, w) in crate::point::line(n) { let q = z.sqrt(); let g = crate::sphere::flat(&p.fy(z)).map(num); let w = w * z * G; o += w * (g[0].k(5.) + g[1]).1 / 6.;
        // graviton along axis 3, external momentum in the plane (2, 3), polarizations - 0, 1 and in the plane
        for i in 1..=nt { let th = i as f64 * pi / (nt as f64 + 1.); let w = w * 2. / (nt as f64 + 1.) * th.sin().powi(2); let a = [0., 0., l * th.sin(), l * th.cos()]; let k = [0., 0., a[2], a[3] + q]; let kk = dot(&k, &k); let f = bose(p.a, eta, kk);
            for e in [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., th.cos(), -th.sin()]] { for (j, h) in modes.iter().enumerate() { // -h^{ab} F_ac F'_bc = <A', J>: J = -(h a · k) e + (h e · k) a - ... contraction F'_bc = k_b e'_c - k_c e'_b
                let (ha, he) = (m4(h, &a), m4(h, &e)); let v: [f64; 4] = std::array::from_fn(|c| -(dot(&ha, &k) * e[c] - dot(&he, &k) * a[c]) + (dot(&k, &e) * ha[c] - dot(&k, &a) * he[c])); o -= w / 3. * (if j < 5 { g[0] } else { g[1] } * f).k(dot(&v, &v)).1 / x; } } } } o
}
/// Flat background, field momentum x = l^2 (reg - as in still): corrections to l-slash, to y (phi = const) and to l^2, exchange with TT and with the scalar mode, d-tilde. Without tadpoles: at constant couplings they do not depend on l, and R^2 on the flat background enters only them.
pub fn plane(p: &Point, eta: f64, x: f64, c0: &Curv, reg: Option<f64>, n: usize, nt: usize) -> [f64; 3] {
    let mut o = [0.; 3]; let l = x.sqrt(); let pi = std::f64::consts::PI; for (z, w) in crate::point::line(n) { let q = z.sqrt(); let g = still(p, z, reg);
        for i in 1..=nt { let th = i as f64 * pi / (nt as f64 + 1.); let w = w * z * G * 2. / (nt as f64 + 1.) * th.sin().powi(2); let (c, s) = (th.cos(), th.sin()); let k = z + 2. * l * q * c + x; let kl = x + l * q * c; let t2 = x * s * s;
            let f = fermi(p.a, p.eta, k); let ph = bose(p.a, eta, k);
            // u = h (l + k) / 2: scalar mode (q^ q^ - 1/4) sqrt(4/3), TT - sum over five
            let m = l * c + 0.5 * q; let mk = 0.5 * (k + kl); let ml = 0.5 * (kl + x); let mm = z / 4. + kl; let (qk, ql) = (q + l * c, l * c); let (uk, ul, uu) = (m * qk - 0.25 * mk, m * ql - 0.25 * ml, 0.5 * m * m + mm / 16.);
            // couplings: in the scalar mode u -> u (1 + rho2 z / 2) + 3/2 rho1 z (l + k) / 2, for TT rho2 - factor 1 - rho2 z
            let (a, b, tt) = (1. + 0.5 * c0.r2 * z, 1.5 * c0.r1 * z, (1. - c0.r2 * z).powi(2)); let uu = a * a * uu + 2. * a * b * (m * m - 0.25 * mm) + b * b * mm; let (uk, ul) = (a * uk + b * mk, a * ul + b * ml);
            o[0] -= w * ((g[1] * f).k(4. / 3. * (2. * uk * ul - uu * kl)) + (g[0] * f).k(tt * (4. / 3. * t2 * t2 - 5. / 3. * t2 * kl))).1 / (4. * x);
            o[1] += w * ((g[1] * f * f).k(4. / 3. * uu * k) + (g[0] * f * f).k(tt * 5. / 3. * t2 * k)).1 / 4. - w * (g[1] * f).k(c0.ry * z * uk).1;
            let v = (1. + 0.25 * c0.s2 * z) * (qk * ql - 0.25 * kl) + 0.75 * z * c0.s1 * kl; o[2] -= w * ((g[1] * ph).k(4. / 3. * v * v) + (g[0] * ph).k((1. - 0.5 * c0.s2 * z).powi(2) * 2. / 3. * t2 * t2)).1 / x; } } o
}
/// Chebyshev nodes on [lo, hi] and polynomial coefficients through them at x^0 .. x^{n-1}.
pub fn nodes(lo: f64, hi: f64, n: usize) -> Vec<f64> { (0..n).map(|i| 0.5 * (lo + hi) - 0.5 * (hi - lo) * ((i as f64 + 0.5) * std::f64::consts::PI / n as f64).cos()).collect() }
pub fn fit<const K: usize>(x: &[f64], y: &[[f64; K]]) -> Vec<[f64; K]> { let (n, hi) = (x.len(), x[x.len() - 1]); let m: Vec<Vec<f64>> = x.iter().map(|x| (0..n).map(|k| (x / hi).powi(k as i32)).collect()).collect(); let c: Vec<Vec<f64>> = (0..K).map(|i| loops::func::solve(m.clone(), y.iter().map(|y| y[i]).collect())).collect(); (0..n).map(|k| std::array::from_fn(|i| c[i][k] / hi.powi(k as i32))).collect() }
/// Orders in R for loops and vector, [order][ψ, y, phi, vector]; the same in l^2 on the flat background.
pub fn sphere(p: &Point, eta: f64, c: &Curv, reg: f64, x: &[f64]) -> Vec<[f64; 4]> { fit(x, &x.iter().map(|r| { let m = levels(p, *r, reg); let a = loops(p, eta, *r, c, &m); [a[0], a[1], a[2], vector(p, eta, *r, &m)] }).collect::<Vec<_>>()) }
pub fn flat(p: &Point, eta: f64, c: &Curv, x: &[f64], n: usize, nt: usize) -> Vec<[f64; 4]> { fit(x, &x.iter().map(|x| { let a = plane(p, eta, *x, c, None, n, nt); [a[0], a[1], a[2], vector_plane(p, eta, *x, n, nt)] }).collect::<Vec<_>>()) }
/// Sources of order R on a curvature wave at field momentum l: rho1, rho2, rho_y, sigma1, sigma2 - [value at l = 0, slope in l^2][at eta = 0, factor of the field eta]; regulator of -nabla^2. For rho_y there are no couplings in the loop.
pub type Slopes = [[[f64; 2]; 2]; 5];
/// Tables for slopes: only the near directions of the working grid, so they are not handed out - at l > 0.7 they are wrong.
pub struct Near([crate::swift::Table; 2]);
pub fn tables(threads: usize) -> Near { use crate::{swift::Table, trace::Kind}; Near([Table::of(Kind::Dirac, 3, (8, 6, 20), (1, 1, 1), threads), Table::of(Kind::Scalar, 3, (10, 8, 24), (1, 1, 1), threads)]) }
pub fn slopes(t: &Near, p: &Point, c: &Curv, threads: usize) -> Slopes {
    let t = &t.0; let ls = [0.1, 0.2, 0.32, 0.45]; let x = ls.map(|l| l * l); let mut o = [[[0.; 2]; 2]; 5];
    for (e, eta) in [0., 1.].into_iter().enumerate() { let q = Point { eta, ..p.clone() }; let (a, b) = (t[0].run(&q, [c.r1, c.r2], &ls, threads), t[1].run(&q, [c.s1, c.s2], &ls, threads)); let y: Vec<f64> = flat(&q, eta, &Curv::default(), &nodes(0.002, 0.3, 8), 5, 12).iter().map(|f| f[1]).collect(); let y = crate::swift::mass::yukawa_wave(&t[0], &q, &ls, &y, threads);
        let f = fit(&x, &(0..4).map(|i| [a[i][0], a[i][1], y[i], b[i][0], b[i][1]]).collect::<Vec<_>>()); for i in 0..5 { for k in 0..2 { o[i][k][e] = f[k][i] - e as f64 * o[i][k][0]; } } } o
}
/// Source: [at eta = 0, factor of the field eta in the regulator]; for ψ and y - eta_ψ, for phi - eta_phi, for the vector - eta_A.
#[derive(Clone, Copy, Debug)]
pub struct Sources {
    /** d-tilde int ¾ z^2 G_S - the tadpole <dR^2> */ pub tad: f64, /** order R: ψ, y, phi (rho1, rho_y, sigma1) */ pub first: [[f64; 2]; 3], /** order R^2: ψ, y, phi */ pub square: [[f64; 2]; 3], /** R F^2 */ pub vector: [f64; 2],
    /** d-tilde (-15 G_T(0) + 6 G_S(0)) / 384 pi^2 - on the sphere there are 15 more TT modes and 6 fewer scalar ones than the local calculation gives: this is how much square lacks for ψ (fraction 1/32) and phi (1/8) up to the local coefficient. Together with them come the couplings at S^2 and C^2. */ pub modes: f64,
}
/// Interval of R and number of nodes: with them order R^2 is accurate to 1e-4.
const FIT: (f64, f64, usize) = (0.005, 0.05, 6);
impl Sources {
    /// Everything the common system needs, at a given propagator; linear in eta and exact. s - slopes: on the sphere R p^2 is indistinguishable from R^2 at p^2 = R/3; the slope shift from reg is added here.
    pub fn new(p: &Point, c: &Curv, reg: f64, s: &Slopes) -> Sources {
        let x = nodes(FIT.0, FIT.1, FIT.2); let modes: Vec<Vec<Level>> = x.iter().map(|r| levels(p, *r, reg)).collect(); let l = nodes(0.002, 0.1, 6); let own = [0, 2, 3];
        let at = |e: f64| -> ([f64; 3], [f64; 3], f64) { let q = Point { eta: e, ..p.clone() }; let o = fit(&x, &x.iter().zip(&modes).map(|(r, m)| { let a = loops(&q, e, *r, c, m); [a[0], a[1], a[2], vector(&q, e, *r, m)] }).collect::<Vec<_>>()); let f = flat(&q, e, c, &l, 5, 12);
            let turn = if reg == 0. { [0.; 3] } else { let l = nodes(0.002, 0.1, 5); fit(&l, &l.iter().map(|x| plane(&q, e, *x, c, Some(reg), 5, 12)).collect::<Vec<_>>())[1] };
            // vertex 2 g R dR: the same flat slope as from a shift of the order-R coupling by 2 g; plane is of degree no higher than two in the couplings, so the central difference is exact
            let g = c.g; let pull = if g == [0.; 3] { [0.; 3] } else { let [a, b] = [1., -1.].map(|t| flat(&q, e, &Curv { r1: c.r1 + 2. * t * g[0], ry: c.ry + 2. * t * g[1], s1: c.s1 + 2. * t * g[2], ..*c }, &l, 5, 12)[1]); std::array::from_fn(|i| 0.5 * (a[i] - b[i])) }; let turn: [f64; 3] = std::array::from_fn(|i| turn[i] + pull[i]);
            (std::array::from_fn(|i| o[1][i] - f[1][i] / 3.), std::array::from_fn(|i| o[2][i] - (s[own[i]][1][0] + e * s[own[i]][1][1] + turn[i]) / 3. - f[2][i] / 9.), o[1][3] - f[1][3] / 2.) };
        let (a, b) = (at(0.), at(1.)); let g = still(p, 1e-9, None);
        Sources { tad: crate::point::line(8).iter().map(|(z, w)| w * z * G * 0.75 * z * z * still(p, *z, None)[1].1).sum(), first: std::array::from_fn(|i| [a.0[i], b.0[i] - a.0[i]]), square: std::array::from_fn(|i| [a.1[i], b.1[i] - a.1[i]]), vector: [a.2, b.2 - a.2], modes: (6. * g[1].1 - 15. * g[0].1) / (384. * std::f64::consts::PI.powi(2)) }
    }
    /// The same sources with a correction for the number of modes: local coefficient of R^2. Only together with couplings at S^2 and C^2: the correction itself is proportional to E = C^2 - 2 S^2 + R^2 / 6 and gives nothing in y'/y.
    pub fn local(mut self) -> Sources { self.square[0][0] += self.modes / 32.; self.square[2][0] += self.modes / 8.; self }
    /// Couplings of order R from first and slopes: (2 + eta) c + B = 0, for the Yukawa 2 + eta_ψ + eta_phi / 2 - y'/y. rho2 and sigma2 are not visible on the sphere and are taken from the wave.
    pub fn curv(&self, s: &Slopes, eta: [f64; 3], yukawa: f64, g: [f64; 3]) -> Curv { let v = |b: [f64; 2], e: f64, d: f64| -(b[0] + b[1] * e) / (2. + d); let [ph, ps, _] = eta; Curv { r1: v(self.first[0], ps, ps), r2: v(s[1][0], ps, ps), ry: v(self.first[1], ps, ps + 0.5 * ph - yukawa), s1: v(self.first[2], ph, ph), s2: v(s[4][0], ph, ph), g } }
    /// Couplings [g_ψ, g_y, g_phi] at R^2 and k1 at R F^2: (4 + eta) g + B = 0, (2 + eta) k1 + B = 0; eta = [phi, ψ, A]. For the Yukawa, instead of eta - eta_ψ + eta_phi / 2 - y'/y, that is minus the vertex part of y'/y.
    pub fn couplings(&self, eta: [f64; 3], yukawa: f64) -> ([f64; 3], f64) { let s = &self.square; let g = |b: [f64; 2], e: f64, d: f64| -(b[0] + b[1] * e) / d; ([g(s[0], eta[1], 4. + eta[1]), g(s[1], eta[1], 4. + eta[1] + 0.5 * eta[0] - yukawa), g(s[2], eta[0], 4. + eta[0])], g(self.vector, eta[2], 2. + eta[2])) }
    /// Contribution of R^2 to y'/y through the tadpole.
    pub fn yukawa(&self, g: &[f64; 3]) -> f64 { self.tad * (g[1] - g[0] - 0.5 * g[2]) }
}
/// Back contribution of the R^2 coupling to <hh>, L per unit coupling and per field, [spin 2, scalar mode]: R^2 <O>, that is a shift of C. <O> is expressed through M_F of the same field: for spin 2 the tadpole of the coupling to R equals -¼ z <O> = -z M_F / 96 pi^2 (hh::metric_shift), and first-order R of the scalar mode gives ¾ z^2 <O>.
pub fn matter(kind: crate::trace::Kind, a: f64, eta: f64, z: f64) -> [f64; 2] { [0., z * z * crate::trace::mass(kind, a, eta, None) * 0.5 * G] }
#[cfg(test)]
mod tests { use super::*; use crate::{checks::toy, phi, point::line, sphere as old};
    /// Orders R^0 and R^1 against the sphere by series (sphere::eval, phi::run) with couplings; sigma1 for the scalar - without couplings.
    #[test]
    fn first_order() {
        let p = toy(); let c = Curv { r1: -0.2, r2: 0.15, ry: 0.3, ..Curv::default() }; let o = sphere(&p, 0.2, &c, 0., &nodes(0.002, 0.05, 6));
        let mut e = [[0.; 2]; 3]; for (y, w) in line(8) { let v = old::eval(&p.fy(y), c.r1, c.r2); for i in 0..3 { for k in 0..2 { e[i][k] += G * w * v[i].v[1][2 * k]; } } }
        let f = phi::run(&p, 0.2, 8); for (x, y) in [(o[0][0], e[0][0]), (o[0][1], e[1][0] + c.ry * e[2][0]), (o[1][0], e[0][1]), (o[1][1], e[1][1] + c.ry * e[2][1]), (o[1][2], f.r.iter().sum::<f64>())] { assert!((x - y).abs() < 2e-5, "{x} {y}"); }
    }
    /// With all couplings of order R and R^2: order R^0 of the exchange on the sphere is the flat exchange at l -> 0 (the tadpoles are written directly).
    #[test]
    fn couplings_flat() {
        let p = toy(); let c = Curv { r1: -0.2, r2: 0.15, ry: 0.3, s1: 0.25, s2: -0.3, g: [0.1, -0.2, 0.15] }; let o = sphere(&p, 0.2, &c, 0., &nodes(0.002, 0.05, 6)); let f = flat(&p, 0.2, &c, &nodes(0.002, 0.1, 6), 5, 12);
        let tail = |h: f64, r: f64, r2: f64, g: f64| line(8).iter().map(|(z, w)| { let [t, s] = old::flat(&p.fy(*z)).map(|g| g.v[1][0]); w * z * G * (h * (5. * t + s) + (r + 0.25 * r2) * z * (0.125 * s - 1.25 * t) + 0.75 * g * z * z * s) }).sum::<f64>();
        let e = [tail(1. / 32., c.r1, c.r2, c.g[0]), tail(0., c.ry, 0., c.g[1]), tail(0.125, c.s1, 2. * c.s2, c.g[2])]; for i in 0..3 { let y = f[0][i] + e[i]; assert!((o[0][i] - y).abs() < 1e-7, "{i}: {} {y}", o[0][i]); }
    }
    /// Hessian on S^4 against a second writing obtained independently (from Ric D Ric - R (C/2 + D/3) R): A_S = -¼ z (w + C0 R + C (3z - R)) + ⅛ z [z (D(z') - D) + R/3 (D - D0)]; at constant D the scalar mode does not depend on it.
    #[test]
    fn hessian() {
        let own = |d1: f64| { let n = 24; let b = fluct::fun::Basis::new(n, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); crate::own::Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, d1), full: false, cubes: None }.point(1., -0.029) };
        let (p, q, r) = (own(0.6), own(0.), 0.7); let (zt, zs) = (1.3, 1.9); let f = |z: f64| p.cd(z).map(|j| j[0]); let ([c0, d0], zz) = (f(0.), zs - 2. / 3. * r); let rest = |p: &Point, z: f64, i: usize| { let a = p.fy(z).rho[i]; a.j[0][0] };
        let at = 0.5 * (zt + r / 6.) * (p.w + c0 * r + f(zt)[1] * (zt + r / 6.) + d0 * r / 6.); let s = -0.25 * zs * (p.w + c0 * r + f(zs)[0] * (3. * zs - r)) + 0.125 * zs * (zs * (f(zz)[1] - f(zs)[1]) + r / 3. * (f(zs)[1] - d0)); let g = grav(&p, r, zt, zs, 0.);
        assert!((1. / g[0].0 - at - rest(&p, zt, 0)).abs() < 1e-12); assert!((1. / g[1].0 - s - rest(&p, zz, 1)).abs() < 1e-12); let s = -0.25 * zs * (q.w + c0 * r + f(zs)[0] * (3. * zs - r)); assert!((1. / grav(&q, r, zt, zs, 0.)[1].0 - s - rest(&q, zz, 1)).abs() < 1e-9);
    }
    /// Vector: order R^0 of the sphere is the correction on the flat background at l -> 0, which checks the vertices and weights.
    #[test]
    fn killing_vector() { let p = toy(); let o = sphere(&p, 0.2, &Curv::default(), 0., &nodes(0.002, 0.05, 6)); let f = flat(&p, 0.2, &Curv::default(), &nodes(0.002, 0.1, 6), 5, 12); assert!((o[0][3] - f[0][3]).abs() < 1e-8, "{} {}", o[0][3], f[0][3]); }
    /// Sources: linearity in eta, coarse grid against dense, order R against the wave (slopes), time per state; contribution of R^2 to <hh> against the direct calculation R^2 <O>.
    #[test]
    fn interface() {
        use crate::trace::Kind; let p = toy(); let c = Curv { r1: -0.2, r2: 0.15, s1: 0.25, s2: 0.1, ..Curv::default() }; let t = tables(2); let clock = std::time::Instant::now(); let sl = slopes(&t, &p, &c, 2); let now = clock.elapsed(); let s = Sources::new(&p, &c, 0., &sl); println!("{s:?}\n{sl:?}\nslopes {:.0} ms, sources {:.0} ms", now.as_secs_f64() * 1e3, (clock.elapsed() - now).as_secs_f64() * 1e3); let e = 0.3; let q = Point { eta: e, ..p.clone() }; let (o, f) = (sphere(&q, e, &c, 0., &nodes(0.002, 0.05, 7)), flat(&q, e, &c, &nodes(0.002, 0.1, 6), 8, 24)); let b = |i: usize| sl[i][1][0] + e * sl[i][1][1]; let y = [o[2][0] - b(0) / 3. - f[2][0] / 9., o[2][1] - b(2) / 3. - f[2][1] / 9., o[2][2] - b(3) / 3. - f[2][2] / 9., o[1][3] - f[1][3] / 2.];
        for (i, (x, y)) in s.square.iter().chain([&s.vector]).zip(y).enumerate() { let x = x[0] + e * x[1]; assert!((x - y).abs() < 1e-4, "{i}: {x} {y}"); }
        let free = Sources::new(&p, &Curv::default(), 0., &sl); for (i, x, y) in [(0, s.first[0], sl[0][0]), (1, free.first[1], sl[2][0]), (2, s.first[2], sl[3][0])] { for k in 0..2 { println!("order R, {i}: sphere {} wave {}", x[k], y[k]); assert!((x[k] - y[k]).abs() < 3e-5, "{i}: {x:?} {y:?}"); } }
        // wide scalar regulator: the sum over levels goes beyond TOP; with the top TOP the third digit differs here
        let (o, a) = crate::own::Own::read(include_str!("../../inner/data/wide72.txt").lines().nth(3).unwrap()); let w = o.wt; let p = o.point(a, w); let zero = Curv::default(); let sl = slopes(&t, &p, &zero, 2); let s = Sources::new(&p, &zero, 0., &sl); for (i, x, y) in [(0, s.first[0], sl[0][0]), (1, s.first[1], sl[2][0]), (2, s.first[2], sl[3][0])] { for k in 0..2 { assert!((x[k] - y[k]).abs() < 2e-3 * (0.1 + y[k].abs()), "width 2, {i}: {x:?} {y:?}"); } }
        for kind in [Kind::Scalar, Kind::Dirac] { for eta in [0., 0.4] { let z = 1.7; let x = matter(kind, 1., eta, z)[1]; let y = -3. * z * crate::hh::respond(kind, 1., eta, z, (14, 48))[1][0]; assert!((x / y - 1.).abs() < 1e-5, "{x} {y}"); } }
    }
}
