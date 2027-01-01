//! Matter dimensions at external momentum p: eta(p^2) = - d ln Z_k(p^2) / d ln k, s = 0 and any other.
//! Kinetic functions: scalar F(Delta), Weyl H(D-slash) = D-slash zeta(D-slash^2), vector F(d^+ d); F(z) = z zeta(z). Regulator R = Z(z) r(z), so G = 1 / (zeta P).
//! Vertices with the graviton are divided differences of F over eigenvalues: first F[a, b], second F[a, a, b]; a and b - squares of the momenta before and after.
use crate::*;

/// Form factor of one field at the fixed point: 2 z zeta' / zeta = eta(z) - eta(0), zeta(0) = 1.
pub struct Form { pub(crate) e: Option<(Fun, Line, f64, f64)> }
/// ln zeta axis: ln(z + SOFT). At large z ln zeta grows as ln z, that is, a straight line; on the Fun axis, which saturates there, zeta between the nodes did not agree with its derivative.
pub(crate) const SOFT: f64 = 0.01;
impl Form {
    pub fn one() -> Form { Form { e: None } }
    /// eta at the z nodes (the first is zero); beyond the last node eta is constant.
    pub fn new(z: &[f64], eta: &[f64]) -> Form {
        let f = Fun::new(z, eta, true); let g = gauss(); let (e0, top) = (eta[0], z[z.len() - 1]); let mut l = vec![0.]; // z = x^2: near zero eta - eta(0) may behave as |p|
        for i in 1..z.len() { let (a, b) = (z[i - 1].sqrt(), z[i].sqrt()); l.push(l[i - 1] + g.iter().map(|(t, w)| { let x = 0.5 * (a + b + t * (b - a)); 0.5 * w * (b - a) * (f.at(x * x).0 - e0) / x }).sum::<f64>()); }
        Form { e: Some((f, Line::new(z.iter().map(|z| (z + SOFT).ln()).collect(), &l), e0, top)) }
    }
    /// eta(z) - eta(0) and its derivative.
    pub fn run(&self, z: f64) -> (f64, f64) { match &self.e { None => (0., 0.), Some((f, _, e0, top)) => { let (v, d) = f.at(z.min(*top)); (v - e0, if z < *top { d } else { 0. }) } } }
    pub fn eta(&self, z: f64) -> f64 { self.e.as_ref().map_or(0., |e| e.0.at(z.min(e.3)).0) }
    pub fn zeta(&self, z: f64) -> f64 { match &self.e { None => 1., Some((f, l, e0, top)) => { let t = z.min(*top); (l.at((t + SOFT).ln()).0 + if z > *top { 0.5 * (f.at(*top).0 - e0) * (z / top).ln() } else { 0. }).exp() } } }
    fn f(&self, z: f64) -> f64 { z * self.zeta(z) }
    pub fn f1(&self, z: f64) -> f64 { self.zeta(z) * (1. + 0.5 * self.run(z).0) }
    fn f2(&self, z: f64) -> f64 { let (e, d) = self.run(z.max(1e-12)); self.zeta(z) * (e * (1. + 0.5 * e) / (2. * z.max(1e-12)) + 0.5 * d) }
    /// F[a, b] and F[a, a, b].
    pub fn dif(&self, a: f64, b: f64) -> (f64, f64) { if self.e.is_none() { return (1., 0.); } pair(a, b, &|z| self.f(z), &|z| self.f1(z), &|z| self.f2(z), 0.1 * (a + b)) }
    fn h(&self, l: f64) -> f64 { l * self.zeta(l * l) }
    pub fn h1(&self, l: f64) -> f64 { self.zeta(l * l) * (1. + self.run(l * l).0) }
    fn h2(&self, l: f64) -> f64 { let z = (l * l).max(1e-12); let (e, d) = self.run(z); self.zeta(z) * (e * (1. + e) / l + 2. * l * d) }
    /// The same for H over the eigenvalues l, m of the operator D-slash.
    pub fn dirac(&self, l: f64, m: f64) -> (f64, f64) { if self.e.is_none() { return (1., 0.); } pair(l, m, &|x| self.h(x), &|x| self.h1(x), &|x| self.h2(x), 0.1 * (l.abs() + m.abs())) }
}
/// Differences g[a, b], g[a, a, b]: close together - the integral of derivatives.
fn pair(a: f64, b: f64, g: &dyn Fn(f64) -> f64, g1: &dyn Fn(f64) -> f64, g2: &dyn Fn(f64) -> f64, near: f64) -> (f64, f64) {
    let d = b - a; if d.abs() > near { let x = (g(b) - g(a)) / d; return (x, (x - g1(a)) / d); }
    const N: [(f64, f64); 4] = [(0.0694318442029737, 0.1739274225687269), (0.3300094782075719, 0.3260725774312731), (0.6699905217924281, 0.3260725774312731), (0.9305681557970263, 0.1739274225687269)];
    N.iter().fold((0., 0.), |s, (t, w)| (s.0 + w * g1(a + t * d), s.1 + w * (1. - t) * g2(a + t * d)))
}
/// Mass as a function of D-slash^2: even in l; value, derivative with respect to z.
pub struct Mass { pub(crate) f: Option<Fun>, top: f64, /** running of the mass omega; needed only by a Plan with own: the rate of M there is omega Y - 2 z Y' */ pub omega: f64 }
impl Mass {
    pub fn one() -> Mass { Mass { f: None, top: 0., omega: 0. } }
    pub fn new(z: &[f64], y: &[f64]) -> Mass { Mass { f: Some(Fun::new(z, y, true)), top: z[z.len() - 1], omega: 0. } }
    pub fn at(&self, z: f64) -> (f64, f64) { self.f.as_ref().map_or((1., 0.), |f| { let (v, d) = f.at(z.min(self.top)); (v, if z < self.top { d } else { 0. }) }) }
    /// Y[l, m] and Y[l, l, m]; the second at l = m is taken at a nearby point, smoothness is not needed there: the measure of this region is small.
    pub(crate) fn dif(&self, l: f64, m: f64) -> (f64, f64) { if self.f.is_none() { return (0., 0.); } let y = |x: f64| self.at(x * x).0; let y1 = |x: f64| 2. * x * self.at(x * x).1; let d = m - l; let e = 0.02 * (l.abs() + m.abs()); if d.abs() > e { let x = (y(m) - y(l)) / d; (x, (x - y1(l)) / d) } else { (y1(0.5 * (l + m)), 0.25 * (y1(l + e) - y1(l - e)) / e) } }
}

/// Matter fields: form factors and mass. fixed - regulator Z(0) r(z), not Z(z) r(z): then G = 1 / (z zeta + r), and the rate contains eta(0) - that is what to pass to Etas.
pub struct Fields { pub phi: Form, pub psi: Form, pub a: Form, pub mass: Mass, pub fixed: bool }
impl Default for Fields { fn default() -> Fields { Fields { phi: Form::one(), psi: Form::one(), a: Form::one(), mass: Mass::one(), fixed: false } } }
/// Propagation of a field with form factor zeta at z: [G, G_t at eta = 0, derivative of G_t with respect to eta]; for Weyl (dirac) - the multiplier of q-slash / |q|. at - P, r, r_t.
#[inline]
pub fn legs2(zeta: f64, z: f64, at: [f64; 3], dirac: bool, fixed: bool) -> [f64; 3] {
    let [p, r, rd] = at; let (p, k, r, rd) = if dirac { let s = p.sqrt(); (s, z.sqrt(), s - z.sqrt(), 0.5 * rd / s) } else { (p, z, r, rd) }; // F + R, F at zeta = 1, R and its rate
    if fixed { let d = 1. / (k * zeta + r); [d, -rd * d * d, r * d * d] } else { let d = 1. / (zeta * p); [d, -rd * d / p, r * d / p] }
}
/// Dimensions in the matter regulators at momentum z.
pub type Etas<'a> = &'a dyn Fn(f64) -> [f64; 3];

pub type M4 = [[f64; 4]; 4];
pub type V4 = [f64; 4];
pub fn mv(m: &M4, v: &V4) -> V4 { std::array::from_fn(|i| (0..4).map(|j| m[i][j] * v[j]).sum()) }
pub fn dot(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
fn lin(a: f64, x: &V4, b: f64, y: &V4) -> V4 { std::array::from_fn(|i| a * x[i] + b * y[i]) }
/// Five transverse traceless modes for the direction n = (x, y, 0, 0) and the scalar sqrt(4/3) (n n - 1/4).
pub fn modes(n: &V4) -> [M4; 6] {
    let t = [[-n[1], n[0], 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]]; let (r, u) = (0.5f64.sqrt(), 1. / 6f64.sqrt());
    let m = |k: &[(usize, usize, f64)]| -> M4 { let mut o = [[0.; 4]; 4]; for (i, j, c) in k { for a in 0..4 { for b in 0..4 { o[a][b] += c * t[*i][a] * t[*j][b]; } } } o };
    let s = (4f64 / 3.).sqrt(); [m(&[(0, 1, r), (1, 0, r)]), m(&[(0, 2, r), (2, 0, r)]), m(&[(1, 2, r), (2, 1, r)]), m(&[(1, 1, r), (2, 2, -r)]), m(&[(0, 0, 2. * u), (1, 1, -u), (2, 2, -u)]), std::array::from_fn(|a| std::array::from_fn(|b| s * (n[a] * n[b] - if a == b { 0.25 } else { 0. })))]
}
/// Vector vertices for one mode h - sums independent of the form, average over the three polarizations of the external p; momentum p - along axis 0, k = p + q. K1 h e + (k part and p part of the measure) / 2 = ot + ol across and along k, n1 = - h e / 2, n2 - second-order measure:
/// [second variation at F = z, ot^2, ol^2, n1 ot, n1 ol, n2, (n1 across k)^2, n1^2].
pub type Bits = [f64; 8];
pub fn bits(h: &M4, p: f64, k: &V4, c: f64) -> Bits {
    let pv = [p, 0., 0., 0.]; let (a, b) = (p * p, dot(k, k)); let h2: M4 = std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|l| h[i][l] * h[l][j]).sum())); let tr = (0..4).map(|i| h2[i][i]).sum::<f64>(); let mut o = [0.; 8];
    for e in 1..4 { let mut ev = [0.; 4]; ev[e] = 1.; let f: M4 = std::array::from_fn(|i| std::array::from_fn(|j| pv[i] * ev[j] - pv[j] * ev[i]));
        let long = |v: &V4| -> (V4, V4) { let t = dot(k, v) / b; let l = k.map(|x| x * t); (lin(1., v, -1., &l), l) }; let k0 = |v: &V4| -> V4 { long(v).0.map(|x| x * b) };
        // K1(k, p) e: B_j -> - h_il f_ij (k_l B_j - k_j B_l)
        let hf: M4 = std::array::from_fn(|l| std::array::from_fn(|j| (0..4).map(|i| h[l][i] * f[i][j]).sum())); let k1: V4 = std::array::from_fn(|j| -(0..4).map(|l| k[l] * hf[l][j]).sum::<f64>() + (0..4).map(|m| hf[j][m] * k[m]).sum::<f64>());
        let he = mv(h, &ev); let hh = dot(&he, &he); let n1 = he.map(|x| -0.5 * x); let n2 = (3. / 8. - c / 2.) * hh + 0.25 * (c - 0.5) * tr;
        let o1 = lin(1., &k1, 0.5, &lin(1., &k0(&he), a, &he)); let (ot, ol) = long(&o1);
        let ff = f.iter().flatten().map(|x| x * x).sum::<f64>(); let mut s2 = 0.25 * (c / 2. - 0.25) * tr * ff; for i in 0..4 { for l in 0..4 { for j in 0..4 { s2 += 0.5 * (1. - c) * h2[i][l] * f[i][j] * f[l][j]; for m in 0..4 { s2 += 0.25 * h[i][l] * h[j][m] * f[i][j] * f[l][m]; } } } }
        let o2 = 2. * s2 + 2. * a * (0.25 * hh - n2) + dot(&n1, &k0(&n1)) - 2. * dot(&n1, &k1); let nt = long(&n1).0;
        for (o, v) in o.iter_mut().zip([o2, dot(&ot, &ot), dot(&ol, &ol), dot(&n1, &ot), dot(&n1, &ol), n2, dot(&nt, &nt), dot(&n1, &n1)]) { *o += v / 3.; } }
    o
}
/// (Second variation without exchange, square of the first) in terms of the sums bits and the form [F[a, b], F[a, a, b], F[0, a], F[0, a, a], F'(a), F(a), F(b)], a = p^2, b = k^2: first variation - F[a, b] ot + F[0, a] ol + F(b) n1 across k + F(a) n1.
pub fn join(o: &[f64], &[fab, faab, fa0, faa0, f1, fa, fb]: &[f64; 7]) -> (f64, f64) { (f1 * o[0] + faab * o[1] + faa0 * o[2] + 2. * (fab * o[3] + fa0 * o[4] + fa * o[5]) + fb * o[6], fab * fab * o[1] + fa0 * fa0 * o[2] + 2. * fab * (fa + fb) * o[3] + 2. * fa0 * fa * o[4] + fb * (fb + 2. * fa) * o[6] + fa * fa * o[7]) }
fn photon(h: &M4, p: f64, k: &V4, c: f64, fm: &Form) -> (f64, f64) { let (a, b) = (p * p, dot(k, k)); let ((fab, faab), f1, fa0) = (fm.dif(a, b), fm.f1(a), fm.zeta(a)); join(&bits(h, p, k, c), &[fab, faab, fa0, (f1 - fa0) / a, f1, fm.f(a), fm.f(b)]) }

/// Rates at external momentum p: eta_phi, eta_psi, eta_A and the right-hand side for the mass Y(p^2), not divided by anything (see eigen).
#[derive(Clone, Copy, Debug, Default)]
pub struct At { pub eta: [f64; 3], pub mass: f64, /** share of spin 2 in eta and mass */ pub two: [f64; 4] }
/// n - number of segments in |q| up to 2.7 with 8 points each, na - points in the angle.
pub fn at(st: &State, fd: &Fields, e: Etas, p: f64, n: usize, na: usize) -> At { at_by(st, &|k, z, p, dp| st.leg(k, z, p, dp), fd, e, p, n, na) }
/// Graviton branches: (spin 2, z, P, P') -> (A, Y).
pub type Legs<'a> = &'a (dyn Fn(bool, f64, f64, f64) -> (f64, f64) + Sync);
/// The same with branches leg (State::legs_pure - flow with frozen graviton regulator).
pub fn at_by(st: &State, leg: Legs, fd: &Fields, e: Etas, p: f64, n: usize, na: usize) -> At { let mut m = [[0.; 4]; 2]; let mut o = core(st, leg, fd, p, n, na, &mut |two, z, q| { let e = e(z); for (i, j) in [0, 1, 2, 1].into_iter().enumerate() { m[if two { 0 } else { 1 }][i] += q[i] * e[j]; } }); let sum = |j: usize| m[0][j] + m[1][j]; for j in 0..3 { o.eta[j] -= sum(j); o.two[j] -= m[0][j]; } o.mass += sum(3); o.two[3] += m[0][3]; o }
/// eta at momentum p as a linear function of the dimensions in the regulators: eta_i(p) = c_i + sum over nodes K_i[b] eta_i(z_b); above the last node top the dimension is constant.
pub fn linear(st: &State, leg: Legs, fd: &Fields, p: f64, (n, na): (usize, usize), card: &Card, nodes: usize, top: f64) -> ([f64; 3], [Vec<f64>; 3]) { let mut row = [0; 3].map(|_| vec![0.; nodes]); let mut cur = [0; 3].map(|_| vec![0.; nodes]); let o = core(st, leg, fd, p, n, na, &mut |_, z, q| for i in 0..3 { card.put(z.min(top), -q[i], &mut row[i], &mut cur[i]); }); for (r, c) in row.iter_mut().zip(&cur) { card.finish(r, c); } (o.eta, row) }
/// Everything at eta = 0 in the regulators; more(spin 2, z, q) gets the multipliers of eta(z) in the rows: scalar, Weyl, vector, mass (with Weyl eta).
#[allow(clippy::too_many_arguments)]
fn core(st: &State, branch: Legs, fd: &Fields, p: f64, n: usize, na: usize, more: &mut dyn FnMut(bool, f64, [f64; 4])) -> At {
    let (s, a) = (st.s, st.a); let c = 0.5 * (1. - s); let pp = p * p; let gl = legendre(8); let ga = legendre(na); let h = 2.7 / n as f64; let reg = |z: f64| { let r = a * (-z * z).exp(); (z + r, r, 2. * r * (1. + 2. * z * z)) };
    let leg = |two: bool, z: f64| -> (f64, f64) { let (q, r, _) = reg(z); let (x, y) = branch(two, z, q, 1. - 2. * z * r); (1. / x, -y / (x * x)) };
    let mut o = [[0f64; 4]; 2]; let v0 = [fd.phi.f(pp), fd.psi.h(p), fd.a.f(pp)]; let (y0, y1) = fd.mass.at(pp);
    for soft_h in [true, false] { for i in 0..n { for (x, wx) in &gl { let q = h * (i as f64 + 0.5 + 0.5 * x); let mu = 0.5 * h * wx * 2. * q.powi(3) / (16. * PI * PI); for (t, wt) in &ga {
        // angle th from 0 to pi, measure (2 / pi) sin^2
        let th = 0.5 * PI * (t + 1.); let w = mu * wt * th.sin().powi(2); let (sn, cs) = th.sin_cos();
        // soft momentum - of the graviton (q) or of matter (k = p + q)
        let soft = [q * cs, q * sn, 0., 0.]; let (qv, kv) = if soft_h { (soft, [p + soft[0], soft[1], 0., 0.]) } else { ([soft[0] - p, soft[1], 0., 0.], soft) }; let (zq, zk) = (dot(&qv, &qv), dot(&kv, &kv)); if zq < 1e-18 || zk < 1e-18 { continue; }
        let (kk, qq) = (zk.sqrt(), zq.sqrt()); let nq = qv.map(|x| x / qq); let (pk, r, rd) = reg(zk); let (zf, zp, za) = (fd.phi.zeta(zk), fd.psi.zeta(zk), fd.a.zeta(zk));
        let ([g0, g0t, e0], [g1, g1t, e1], [g2, g2t, e2]) = (legs2(zf, zk, [pk, r, rd], false, fd.fixed), legs2(zp, zk, [pk, r, rd], true, fd.fixed), legs2(za, zk, [pk, r, rd], false, fd.fixed)); /* derivatives of g_t with respect to eta */ let ge = [e0, e1, e2]; let mut by = [0.; 4];
        let (f1, f2) = fd.phi.dif(pp, zk); let hd = [1., -1.].map(|g| (g, fd.psi.dirac(p, g * kk), fd.mass.dif(p, g * kk))); let ymid = fd.mass.at(zk).0; let ck = kv[0] / kk; let ms = modes(&nq);
        for two in [true, false] { let (gh, ght) = leg(two, zq); let m = if two { 5. } else { 1. }; let row = &mut o[if two { 0 } else { 1 }]; let gg = if soft_h { ght } else { gh };
            let l = [p + 0.5 * qv[0], 0.5 * qv[1], 0., 0.];
            // squares of vertices: |p h k|^2 and for Weyl v = h l: v^2, (p v)(k v)
            let (mut vs, mut v2, mut pvkv) = (0., 0., 0.); for hm in if two { &ms[..5] } else { &ms[5..] } { let v = mv(hm, &l); vs += (p * mv(hm, &kv)[0]).powi(2); v2 += dot(&v, &v); pvkv += v[0] * dot(&v, &kv) / kk; }
            let tau = |g: f64| 0.25 * (v2 * (1. - g * ck) + 2. * g * pvkv);
            if soft_h {
                row[0] += w * gg * (m * ((c / 2. - 0.25) * v0[0] + fd.phi.f1(pp) * (1. - c) * pp / 4.) + (f2 - f1 * f1 * g0) * vs) / v0[0];
                row[1] += w * gg * (m * ((c / 2. - 0.25) * v0[1] + fd.psi.h1(p) * p * (3. / 8. - c / 2.) / 4.) + 0.5 * hd.iter().map(|(g, d, _)| (d.1 - d.0 * d.0 * g * g1) * tau(*g)).sum::<f64>()) / v0[1];
                row[3] += w * gg * (m * ((c / 2. - 0.25) * y0 + 2. * pp * y1 * (3. / 8. - c / 2.) / 4.) + 0.5 * hd.iter().map(|(g, d, y)| (y.1 - 2. * d.0 * y.0 * g * g1 + d.0 * d.0 * g1 * g1 * ymid) * tau(*g)).sum::<f64>());
            } else { let k0 = -w * gg * f1 * f1 * vs / v0[0]; let k1 = -w * gg * 0.5 * hd.iter().map(|(g, d, _)| d.0 * d.0 * g * tau(*g)).sum::<f64>() / v0[1]; let k3 = w * gg * 0.5 * hd.iter().map(|(g, d, y)| (-2. * d.0 * y.0 * g + 2. * d.0 * d.0 * g1 * ymid) * tau(*g)).sum::<f64>(); row[0] += k0 * g0t; row[1] += k1 * g1t; row[3] += k3 * g1t; by[0] = k0 * ge[0]; by[1] = k1 * ge[1]; by[3] = k3 * ge[1]; }
            for hm in if two { &ms[..5] } else { &ms[5..] } { let (b, u) = photon(hm, p, &kv, c, &fd.a); row[2] += w * gg * if soft_h { b - u * g2 } else { by[2] -= w * gg * u * ge[2] / v0[2]; -u * g2t } / v0[2]; }
            if !soft_h { more(two, zk, by); by = [0.; 4]; }
        } } } } }
    let sum = |j: usize| o[0][j] + o[1][j]; At { eta: [-sum(0), -sum(1), -sum(2)], mass: sum(3), two: [-o[0][0], -o[0][1], -o[0][2], o[0][3]] }
}
/// Self-consistent dimensions of a point: z - nodes (the first is zero), e - values at them, omega - eigenvalue of the mass (y'/y = omega + eta_psi(0) + eta_phi(0) / 2), mass - its form, miss - last correction to eta, far - forms of the mass and omega.
pub struct Run { pub z: Vec<f64>, pub e: Vec<[f64; 3]>, pub omega: f64, pub mass: Vec<f64>, pub miss: f64, pub far: f64, pub at: Vec<At> }
impl Run {
    pub fn form(&self, i: usize) -> Form { Form::new(&self.z, &self.e.iter().map(|e| e[i]).collect::<Vec<_>>()) }
    pub fn yuk(&self) -> f64 { self.omega + self.e[0][1] + 0.5 * self.e[0][0] }
}
/// Nodes |p| for eta: denser near 0.3-2, where it changes fastest.
pub const PS: [f64; 29] = [0.03, 0.07, 0.12, 0.18, 0.25, 0.33, 0.42, 0.52, 0.62, 0.72, 0.82, 0.92, 1.02, 1.12, 1.22, 1.33, 1.45, 1.6, 1.8, 2., 2.3, 2.7, 3.2, 4., 5., 6.5, 8.5, 11., 15.];
/// forms - whether to include form factors in the vertices; (n, na) - grid, as in at. The iterations are accelerated: the plain one with the vector form factor diverges.
pub fn solve_eta(st: &State, ps: &[f64], forms: bool, grid: (usize, usize), turns: usize, th: usize) -> Run { solve_eta_by(st, &|k, z, p, dp| st.leg(k, z, p, dp), st.full(24).eta, ps, forms, grid, turns, th) }
/// The same with graviton branches leg and initial eta o.
#[allow(clippy::too_many_arguments)]
pub fn solve_eta_by(st: &State, leg: Legs, o: Eta, ps: &[f64], forms: bool, grid: (usize, usize), turns: usize, th: usize) -> Run { solve_eta_reg(st, leg, o, None, ps, forms, false, grid, turns, th) }
/// The same with a choice of the matter regulator: fixed - Z(0) r(z) (Fields::fixed); from - a close solution on the same ps, start from it.
#[allow(clippy::too_many_arguments)]
pub fn solve_eta_reg(st: &State, leg: Legs, o: Eta, from: Option<&Run>, ps: &[f64], forms: bool, fixed: bool, (n, na): (usize, usize), turns: usize, th: usize) -> Run {
    let z: Vec<f64> = std::iter::once(0.).chain(ps.iter().map(|p| p * p)).collect();
    solve_with(z, o, from, forms, fixed, turns, &|f, en| { let next = std::sync::atomic::AtomicUsize::new(0); let mut v = vec![At::default(); ps.len()]; let done: Vec<(usize, At)> = std::thread::scope(|t| { let h: Vec<_> = (0..th.max(1)).map(|_| t.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= ps.len() { return o; } o.push((i, at_by(st, leg, f, en, ps[i], n, na))); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() }); for (i, x) in done { v[i] = x; } v })
}
/// Fields and dimensions in the regulators -> eta and mass at all external momenta.
pub type Eval<'a> = &'a dyn Fn(&Fields, &(dyn Fn(f64) -> [f64; 3] + Sync)) -> Vec<At>;
/// The iterations themselves; z - nodes (the first is zero).
pub fn solve_with(z: Vec<f64>, o: Eta, from: Option<&Run>, forms: bool, fixed: bool, turns: usize, eval: Eval) -> Run {
    let mut hist = vec![]; let mut r = Run { e: vec![[o.phi, o.psi, o.a]; z.len()], mass: vec![1.; z.len()], omega: 0., miss: 0., far: 0., at: vec![], z }; if let Some(f) = from { assert_eq!(f.z, r.z); r.e = f.e.clone(); r.mass = f.mass.clone(); r.omega = f.omega; }
    for _ in 0..turns {
        let run = [r.form(0), r.form(1), r.form(2)]; let f = if forms { Fields { phi: r.form(0), psi: r.form(1), a: r.form(2), mass: Mass { omega: r.omega, ..Mass::new(&r.z, &r.mass) }, fixed } } else { Fields::default() }; let e0 = r.e[0]; let en = |z: f64| if fixed { e0 } else { [run[0].eta(z), run[1].eta(z), run[2].eta(z)] };
        let v = eval(&f, &en);
        // at zero - from the first two momenta, error p^4
        let z = &r.z; let lim = |a: f64, b: f64| (z[2] * a - z[1] * b) / (z[2] - z[1]); let mut new = vec![std::array::from_fn(|i| lim(v[0].eta[i], v[1].eta[i]))]; new.extend(v.iter().map(|r| r.eta)); r.miss = new.iter().zip(&r.e).flat_map(|(a, b)| (0..3).map(move |i| (a[i] - b[i]).abs())).fold(0., f64::max); let om = lim(v[0].mass, v[1].mass);
        // omega Y = 2 z Y' + M(z), M = At::mass at the previous Y; near zero the integrand ~ z
        let mut far = 0f64; if forms { let g: Vec<f64> = std::iter::once(0.).chain(v.iter().zip(&r.mass[1..]).map(|(r, y)| om * y - r.mass)).collect(); let mut l = vec![1.]; for i in 1..z.len() { let add = if i == 1 { 0.5 * g[1] } else { 0.25 * (z[i] / z[i - 1]).ln() * (g[i - 1] + g[i]) }; l.push(l[i - 1] + add); } far = l.iter().zip(&r.mass).fold(0f64, |m, (a, b)| m.max((a - b).abs())).max((om - r.omega).abs()); r.mass = l; }
        r.far = far.max((om - r.omega).abs()); r.omega = om; r.at = v; if r.miss < 1e-7 && r.far < 1e-5 { r.e = new; break; } r.e = mix(&mut hist, &r.e, &new);
    }
    r
}
/// Anderson acceleration: the new point is the combination of previous ones whose residual f(x) - x is the smallest.
pub type Hist = Vec<(Vec<f64>, Vec<f64>)>;
pub fn mix(h: &mut Hist, x: &[[f64; 3]], f: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let flat = |v: &[[f64; 3]]| v.iter().flatten().copied().collect::<Vec<f64>>(); let (x, f) = (flat(x), flat(f)); h.push((x, f.clone())); if h.len() > 8 { h.remove(0); } let m = h.len() - 1; let r = |i: usize| -> Vec<f64> { h[i].1.iter().zip(&h[i].0).map(|(a, b)| a - b).collect() };
    let last = r(m); let dr: Vec<Vec<f64>> = (0..m).map(|i| r(i).iter().zip(&last).map(|(a, b)| a - b).collect()).collect(); let mut o = f.clone();
    if m > 0 { let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>(); let top = dr.iter().map(|d| dot(d, d)).fold(0., f64::max); let g = solve((0..m).map(|i| (0..m).map(|j| dot(&dr[i], &dr[j]) + if i == j { 1e-12 * top } else { 0. }).collect()).collect(), dr.iter().map(|d| -dot(d, &last)).collect()); for (g, h) in g.iter().zip(h.iter()) { for (o, (a, b)) in o.iter_mut().zip(h.1.iter().zip(&f)) { *o += g * (a - b); } } }
    o.chunks(3).map(|c| [c[0], c[1], c[2]]).collect()
}
/// Gauss - Legendre on [-1, 1].
pub fn legendre(n: usize) -> Vec<(f64, f64)> { (0..n).map(|i| { let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos(); let mut d = 0.; for _ in 0..60 { let (mut p, mut q) = (1., 0.); for k in 0..n { let r = q; q = p; p = ((2 * k + 1) as f64 * x * q - k as f64 * r) / (k + 1) as f64; } d = n as f64 * (x * p - q) / (x * x - 1.); x -= p / d; } (x, 2. / ((1. - x * x) * d * d)) }).collect() }

#[cfg(test)]
mod tests {
    use super::*;
    fn toy<'a>(c: &'a (dyn Fn(f64) -> (f64, f64) + Sync), d: &'a (dyn Fn(f64) -> (f64, f64) + Sync), s: f64) -> State<'a> { State { s, u: 0., w: 0.03, c, d, a: 2., frozen: false } }
    /// p -> 0 without form factors: eta and y'/y of the package (run), with eta in the regulators too.
    #[test]
    fn zero_momentum() { let (c, d) = (|z: f64| (0.2 / (1. + z), -0.2 / (1. + z).powi(2)), |z: f64| (0.05 / (1. + z), -0.05 / (1. + z).powi(2))); for s in [0., 0.6] { let st = toy(&c, &d, s); for e in [Eta::default(), Eta { phi: 0.3, psi: 0.1, a: -2.5 }] { let o = st.run(e, 24); let f = Fields::default(); let v = [0.06, 0.03].map(|p| at(&st, &f, &|_| [e.phi, e.psi, e.a], p, 10, 40)); let lim = |x: f64, y: f64| (4. * y - x) / 3.;
        for (i, want) in [o.eta.phi, o.eta.psi, o.eta.a].into_iter().enumerate() { let g = lim(v[0].eta[i], v[1].eta[i]); println!("{s} {i}: {g} {want}"); assert!((g - want).abs() < 2e-4 * (1. + want.abs()), "{s} {i}: {g} {want}"); }
        let y = lim(v[0].mass, v[1].mass) + o.eta.psi + 0.5 * o.eta.phi; println!("{s} y: {y} {}", o.yuk); assert!((y - o.yuk).abs() < 2e-4, "{y} {}", o.yuk); } } }
    /// Form factor zeta = 1 + l z: F = z + l z^2 is a polynomial, and the differences are known exactly: F[a, b] = 1 + l (a + b), F[a, a, b] = l; for H = x + l x^3: H[a, b] = 1 + l (a^2 + a b + b^2), H[a, a, b] = l (2 a + b).
    fn poly(l: f64) -> Form { let z: Vec<f64> = std::iter::once(0.).chain((0..90).map(|i| 0.002 * (0.115 * i as f64).exp())).collect(); let e: Vec<f64> = z.iter().map(|z| 2. * l * z / (1. + l * z)).collect(); Form::new(&z, &e) }
    #[test]
    fn differences() { let l = 0.7; let f = poly(l); for (a, b) in [(0.01, 2.), (0.5, 0.55), (1., 1.), (3., 0.2), (0.04, 0.041)] { let (x, y) = f.dif(a, b); assert!((x / (1. + l * (a + b)) - 1.).abs() < 2e-4 && (y - l).abs() < 5e-3, "{a} {b}: {x} {y}"); } for (a, b) in [(0.1, 1.4), (0.7, -0.75), (1., 1.02), (0.3, -2.)] { let (x, y) = f.dirac(a, b); assert!((x / (1. + l * (a * a + a * b + b * b)) - 1.).abs() < 3e-4 && (y - l * (2. * a + b)).abs() < 1e-2, "{a} {b}: {x} {y} {}", l * (2. * a + b)); } }
    /// Vector with F(O) = O + l O^2 against the explicit product of operators without divided differences: action 1/2 (d^+ d A)(1 + l d^+ d) - through the flux J = K A: 1/2 A K A + l/2 J G^-1 J, where G^-1 is the inverse metric with the measure, the index of J is upper.
    #[test]
    fn photon_square() { let (l, c) = (0.7, 0.35); let f = poly(l); let one = Form::one(); let (p, k) = (0.9, [0.5, 1.3, 0., 0.]); let q = [k[0] - p, k[1], 0., 0.]; let n = dot(&q, &q).sqrt(); let g = |h: &M4| -> (M4, M4) { // g = 1 + h + c h^2, tr h = 0: first and second order of g / sqrt g with lower indices
            let h2: M4 = std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|m| h[i][m] * h[m][j]).sum())); let tr: f64 = (0..4).map(|i| h2[i][i]).sum(); (*h, std::array::from_fn(|i| std::array::from_fn(|j| c * h2[i][j] - if i == j { (c / 2. - 0.25) * tr } else { 0. }))) };
        for h in modes(&q.map(|x| x / n)) { let (two, sq) = photon(&h, p, &k, c, &f); let (t0, _) = photon(&h, p, &k, c, &one); let (g1, g2) = g(&h); let a = p * p; let pv = [p, 0., 0., 0.]; let (mut w2, mut w1) = (0., 0.);
            for e in 1..4 { let mut ev = [0.; 4]; ev[e] = 1.; let fm: M4 = std::array::from_fn(|i| std::array::from_fn(|j| pv[i] * ev[j] - pv[j] * ev[i])); let hf: M4 = std::array::from_fn(|m| std::array::from_fn(|j| (0..4).map(|i| h[m][i] * fm[i][j]).sum())); let j1: V4 = std::array::from_fn(|j| -(0..4).map(|m| k[m] * hf[m][j]).sum::<f64>() + (0..4).map(|m| hf[j][m] * k[m]).sum::<f64>());
                // J0 = a e, J1(k), J2(p): e J2 = 2nd variation without l; second variation l J g J: 2 a e J2 + J1 J1 + 2 a e g1 J1 + a^2 e g2 e; vertex with mode k: K0(k)(J1 + a g1 e) + a K1(k, p) e
                let je = j1; w2 += dot(&je, &je) + 2. * a * dot(&mv(&g1, &ev), &je) + a * a * dot(&ev, &mv(&g2, &ev)); let x = lin(1., &je, a, &mv(&g1, &ev)); let b = dot(&k, &k); let s = dot(&k, &x) / b; let kx: V4 = std::array::from_fn(|i| b * (x[i] - k[i] * s)); let v = lin(1. + l * a, &j1, l, &kx); w1 += dot(&v, &v); }
            let want = t0 * (1. + 2. * l * a) + l * w2 / 3.; assert!((two - want).abs() < 2e-3 * (1. + want.abs()), "second: {two} {want}"); assert!((sq - w1 / 3.).abs() < 1e-3 * (1. + sq.abs()), "first: {sq} {}", w1 / 3.); } }
    /// Scalar and Weyl with polynomial F against explicit expressions: F(O) = O + l O^2, second variation l (O2 O + O O2 + O1 O1), for H = x + l x^3 - l (D2 D D + D D2 D + D D D2 + D1 D1 D + D1 D D1 + D D1 D1).
    #[test]
    fn cubic() { let l = 0.7; let f = poly(l); let (a, b): (f64, f64) = (0.8, 2.3); let (x, y) = f.dif(a, b); let (o1, o2) = (1.7, -0.4); let want = o2 * (1. + 2. * l * a) + l * o1 * o1; assert!((f.f1(a) * o2 + y * o1 * o1 - want).abs() < 1e-2 && (x - 1. - l * (a + b)).abs() < 1e-3);
        for (m, n) in [(0.9, 1.6), (0.9, -1.6)] { let (_, y) = f.dirac(m, n); let want = o2 * (1. + 3. * l * m * m) + l * o1 * o1 * (2. * m + n); assert!((f.h1(m) * o2 + y * o1 * o1 - want).abs() < 2e-2); } }
}
