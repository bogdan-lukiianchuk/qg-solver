//! Matter loops in the graviton propagator in the exchange (field eta and Yukawa coupling): eta = -W'[A + Delta], Delta(l) = int_q [G_0(q) - G_k(q)] T(q, l). G_0 - without regulator, T - forward scattering of the graviton l off the field q at exact q.
//! Why a single substitution: the field that closes the loop last enters at scale k' as a background G_k - G_k', and the sum over k' is a total derivative. All orders in Delta, leading order in the number of fields.
//! Metric form g = e^h (s = 0), units - A = kappa / 2 + R, as in State::leg.
use crate::{ext::{dot, legendre, modes, mv, Legs, M4, V4}, Eta, Out, Reg, State};
use std::f64::consts::PI;
/// Scalars, Weyl fermions, vectors.
pub const MIX: [f64; 3] = [4., 48., 12.];
/// A ring of one |q|: y = q^2, angle-averaged h^2 vertices [field][spin 2, scalar], and points in the angle.
struct Ring { y: f64, u: [[f64; 2]; 3], v: Vec<(f64, [[f64; 2]; 3])> }
/// Nodes of the graviton integral: (|q|, weight) in summation order, and z = q^2 in increasing order; all tables are tied to the latter.
pub struct Nodes { q: Vec<(f64, f64)>, pub z: Vec<f64> }
impl Nodes {
    fn of(q: Vec<(f64, f64)>) -> Nodes { let mut z: Vec<f64> = q.iter().map(|q| q.0 * q.0).collect(); z.sort_by(f64::total_cmp); Nodes { q, z } }
    /// Up to 2.7 - n segments of 16 points, beyond that up to top the segments grow by a factor of 1.6: for a rate that does not die out together with the regulator.
    pub fn wide(n: usize, top: f64) -> Nodes { let mut e: Vec<f64> = (0..=n).map(|i| 2.7 * i as f64 / n as f64).collect(); while e[e.len() - 1] * 1.8 < top { e.push(e[e.len() - 1] * 1.6); } e.push(top); let g = crate::gauss(); Nodes::of(e.windows(2).flat_map(|w| g.iter().map(|g| (0.5 * (w[0] + w[1]) + 0.5 * (w[1] - w[0]) * g.0, 0.5 * (w[1] - w[0]) * g.1)).collect::<Vec<_>>()).collect()) }
    /// Index of z; a foreign z is a grid error.
    fn place(&self, z: f64) -> usize { let i = self.z.partition_point(|x| *x < z * (1. - 1e-12)); assert!((self.z[i] / z - 1.).abs() < 1e-12, "node z = {z} is not in the grid"); i }
}
/// Geometry at the graviton nodes: independent of the regulator and eta.
pub struct Dress { pub n: Nodes, /** field rings up to reg::FAR, not up to 2.7 */ far: bool, t: Vec<Vec<Ring>> }
/// Vertices of one field and one mode, without propagation: (h^2 on line q, product of two h vertices between q and p) in Gamma_2 = sum u G(q) + v G(q) G(p); A = 2 Gamma_2. The statistics factor is inside.
pub(crate) fn verts(h: &M4, q: &V4, p: &V4) -> [(f64, f64); 3] {
    let hq = mv(h, q); let h2 = dot(&hq, &hq); let ph = dot(p, &hq); let k: V4 = std::array::from_fn(|i| 0.5 * (q[i] + p[i])); let v = mv(h, &k).map(|x| 0.5 * x);
    let t = 4. * (2. * dot(q, &v) * dot(p, &v) - dot(q, p) * dot(&v, &v));
    // vector: K = q_[a e_b] g^ac g^bd p_[c e_d], sum over e; with h^2 - h^2 and 1 twice and h x h
    let field = |q: &V4, e: usize| -> M4 { std::array::from_fn(|a| std::array::from_fn(|b| q[a] * (b == e) as u8 as f64 - q[b] * (a == e) as u8 as f64)) }; let mul = |a: &M4, b: &M4| -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum())) }; let con = |a: &M4, b: &M4| -> f64 { (0..4).map(|i| dot(&a[i], &b[i])).sum() };
    let (mut u, mut w) = (0., 0.); for i in 0..4 { let f = field(q, i); let hf = mul(h, &f); u += con(&hf, &hf) + con(&mul(&hf, h), &f); for j in 0..4 { w += con(&hf, &field(p, j)).powi(2); } }
    [(0.25 * h2, -0.5 * ph * ph), (-0.25 * h2, 0.5 * t), (0.25 * u, -0.5 * w)]
}
impl Dress {
    /// For the grid of State::run_reg: n segments in |l|. nr - nodes per segment in |q|, na - in the angle. On solutions with R = c g(z), 3, 6, 12 are enough: error of y'/y 3e-7 (examples/dress.rs).
    pub fn new(n: usize, far: bool, nr: usize, na: usize) -> Dress { Dress::over(Nodes::of(crate::grid(far, n)), far, nr, na) }
    /// Only the shift table for z from a list in increasing order; the exchange is not computed from it.
    pub fn at(z: Vec<f64>, far: bool, nr: usize, na: usize) -> Dress { Dress::over(Nodes { q: vec![], z }, far, nr, na) }
    pub fn over(n: Nodes, far: bool, nr: usize, na: usize) -> Dress {
        let gl = legendre(nr); let ms = modes(&[1., 0., 0., 0.]);
        let t = n.z.iter().map(|z| { let l = z.sqrt(); let mut e = vec![0., 0.5, 1.1, 1.7, 2.7]; if far { e.extend([3.8, crate::reg::FAR]); } if l < e[e.len() - 1] { e.retain(|x| *x == 0. || (x - l).abs() > 0.1); e.push(l); e.sort_by(f64::total_cmp); }
            e.windows(2).flat_map(|w| gl.iter().map(move |g| (0.5 * (w[0] + w[1]) + 0.5 * (w[1] - w[0]) * g.0, 0.5 * (w[1] - w[0]) * g.1))).map(|(r, wr)| {
                let mut o = Ring { y: r * r, u: [[0.; 2]; 3], v: Vec::with_capacity(na) }; for i in 1..=na { let (s, c) = (PI * i as f64 / (na + 1) as f64).sin_cos(); let q = [r * c, r * s, 0., 0.]; let p = [q[0] + l, q[1], 0., 0.];
                    // measure d^4q / (2 pi)^4 = 2 q^3 dq (2 / pi) sin^2 dt / (16 pi^2); A = 2 Gamma_2
                    let k = 2. * wr * 2. * r.powi(3) * 2. / (na + 1) as f64 * s * s / (16. * PI * PI); let mut v = [[0.; 2]; 3]; for (j, h) in ms.iter().enumerate() { let (m, k) = if j < 5 { (0, 0.2 * k) } else { (1, k) }; for (f, (a, b)) in verts(h, &q, &p).into_iter().enumerate() { o.u[f][m] += k * a; v[f][m] += k * b; } } o.v.push((dot(&p, &p), v)); } o }).collect() }).collect(); Dress { n, far, t }
    }
    /// Shift for field content mix; s - ratio of the graviton scale to the scale where the loop is closed (infinity - the answer for the exchange). One pass for all eta: the rate is linear in them.
    pub fn shift(&self, reg: &Reg, mix: &[f64; 3], s: f64) -> Shift {
        assert!(self.far || !reg.far(), "a regulator with tail e^(-z) needs a table with far = true");
        let prop = |y: f64| -> [f64; 2] { let p = reg.at(y)[0]; [1. / p, 1. / (y * p).sqrt()] };
        Shift(self.t.iter().map(|t| { let mut o = [[0.; 9]; 2]; for r in t { let g = prop(r.y); let far = if s.is_finite() { prop(s * s * r.y).map(|x| s * s * x) } else { [1. / r.y; 2] }; let (b, f) = (far[0] - g[0], far[1] - g[1]); let open = [mix[0] * b, mix[1] * f, mix[2] * b];
            // the same vertex with the rate of line q instead of G_0 - G - the matter contribution to the right-hand side of <hh>
            let [p, _, rd] = reg.at(r.y); let bose = [-rd * g[0] * g[0], (p - r.y) * g[0] * g[0]]; let live = [bose, [-0.5 * rd * g[0] * g[1], (p - (r.y * p).sqrt()) * g[0] * g[1]], bose];
            // the line inside T: propagation, its rate without eta and the multiplier of eta; for Weyl q-slash g(y)
            let mut x = [[[0.; 3]; 2]; 3]; for (y, v) in &r.v { let [p, _, rd] = reg.at(*y); let (g, h) = (1. / p, 1. / (y * p).sqrt()); let bose = [g, -rd * g * g, (p - y) * g * g]; let line = [bose, [h, -0.5 * rd * g * h, (p - (y * p).sqrt()) * g * h], bose]; for f in 0..3 { for m in 0..2 { for k in 0..3 { x[f][m][k] += v[f][m] * line[f][k]; } } } }
            for f in 0..3 { for m in 0..2 { o[m][0] += open[f] * (r.u[f][m] + x[f][m][0]); o[m][1] += open[f] * x[f][m][1]; o[m][2 + f] += open[f] * x[f][m][2]; let t = mix[f] * (r.u[f][m] + x[f][m][0]); o[m][5] += live[f][0] * t; o[m][6 + f] += live[f][1] * t; } } } o }).collect())
    }
    /// Exchange rates with the propagator A + Delta at given field eta; leg - branches (A, Y) without the shift.
    pub fn run(&self, st: &State, reg: &Reg, leg: Legs, e: Eta, d: &Shift) -> Out { Speed::Moved(self, d).run(st, reg, leg, e) }
    /// The same with self-consistent eta: Speed::full.
    pub fn full(&self, st: &State, reg: &Reg, leg: Legs, d: &Shift) -> Option<Out> { Speed::Moved(self, d).full(st, reg, leg) }
    /// F'(O*) of the scalar, Weyl, vector and the same correction to the Yukawa coupling: int d ln s [w(s) - w(inf)], w = -eta (for the Yukawa the direct contribution). This is a correction to the kinetic term in the background at which the exchange is taken; first order.
    pub fn rise(&self, st: &State, reg: &Reg, leg: Legs, e: Eta, mix: &[f64; 3]) -> [f64; 4] { let w = |s: f64| { let o = self.run(st, reg, leg, e, &self.shift(reg, mix, s)); [-o.eta.phi, -o.eta.psi, -o.eta.a, direct(&o)] }; let top = w(f64::INFINITY); let mut o = [0.; 4];
        // s^-4 = v^2, d ln s = dv / (2 v)
        for (x, q) in legendre(8) { let v = 0.5 * (1. + x); for ((o, a), b) in o.iter_mut().zip(w(v.powf(-0.5))).zip(top) { *o += 0.5 * q * (a - b) / (2. * v); } } o }
    /// eta and y'/y when the field kinetic term in the background is multiplied by 1 + k (rise). The multiplier is present both in the exchange contribution and in the kinetic term itself, so only the regulator a / (1 + k) remains. The shift is the same.
    pub fn bent(&self, st: &State, reg: &Reg, leg: Legs, e: Eta, d: &Shift, k: [f64; 4]) -> (Eta, f64) { let by = |f: usize| self.run(st, &Reg { a: reg.a / (1. + k[f]), ..*reg }, leg, e, d); let (x, y, z) = (by(0), by(1), by(2)); let eta = Eta { phi: x.eta.phi, psi: y.eta.psi, a: z.eta.a }; (eta, direct(&y) + 0.5 * eta.phi + eta.psi) }
}
/// Full rate of the propagator ((4 - eta_h) A - 2 z A') at the nodes: [node z][spin 2, scalar]. This is the regulator rate and the whole right-hand side of <hh>, L.
pub struct Rate { n: Nodes, y: Vec<[f64; 2]> }
impl Rate { pub fn new(n: Nodes, y: &dyn Fn(bool, f64) -> f64) -> Rate { let y = n.z.iter().map(|z| [y(true, *z), y(false, *z)]).collect(); Rate { n, y } } }
/// Rate of the graviton line. Matter loops are counted once in each form, so this is a choice of one of them, not terms of a sum. Graviton loops are in Whole and Joint, not in Moved.
pub enum Speed<'a> {
    /// A + Delta with rate Y + d~Delta; Y from the branches is the rate of a single regulator.
    Moved(&'a Dress, &'a Shift),
    /// A without shift with the full rate Y + L. The top of |q| is not less than 16: L / A does not decrease on solutions (graviton loops). In y'/y and eta_A the contribution of the scalar tail cancels, eta_phi and eta_psi separately grow as the logarithm of the top.
    Whole(&'a Rate),
    /// A + Delta with rate Y + d~Delta + (L - matter loop in L): like Moved, but with graviton loops. The shift table is on the rate nodes (Dress::over); Eta - the field dimensions at which the <hh> solution was obtained.
    Joint(&'a Dress, &'a Shift, &'a Rate, Eta),
}
impl Speed<'_> {
    fn nodes(&self) -> &Nodes { match self { Speed::Moved(t, _) => &t.n, Speed::Whole(r) | Speed::Joint(_, _, r, _) => &r.n } }
    /// Branches (A, Y) at node i over the regulator branches.
    fn line(&self, i: usize, two: bool, (a, y): (f64, f64), e: &Eta) -> (f64, f64) { let m = !two as usize; match self {
        Speed::Moved(_, d) => { let [b, v] = d.at(i, two, e); (a + b, y + v) }
        Speed::Whole(r) => (a, r.y[i][m]),
        Speed::Joint(_, d, r, old) => { let [b, v] = d.at(i, two, e); (a + b, r.y[i][m] - d.flow(i, two, old) + v) } } }
    /// Regulator branches at the nodes: computed once for all eta.
    fn legs(&self, reg: &Reg, leg: Legs) -> Vec<[(f64, f64); 2]> { if let Speed::Joint(t, _, r, _) = self { assert!(t.n.z == r.n.z, "shift and rate are on different nodes"); } assert!(!reg.far() || self.nodes().z.last().unwrap().sqrt() > 0.95 * crate::reg::FAR, "a regulator with tail e^(-z) needs nodes up to reg::FAR"); self.nodes().z.iter().map(|z| { let [p, dp, _] = reg.at(*z); [leg(true, *z, p, dp), leg(false, *z, p, dp)] }).collect() }
    fn with(&self, st: &State, reg: &Reg, l: &[[(f64, f64); 2]], e: Eta) -> Out { let n = self.nodes(); st.run_on(reg, &|two, z, _, _| { let i = n.place(z); self.line(i, two, l[i][!two as usize], &e) }, e, n.q.iter().copied()) }
    /// Exchange rates at given field eta; leg - branches (A, Y), Y - regulator rate.
    pub fn run(&self, st: &State, reg: &Reg, leg: Legs, e: Eta) -> Out { self.with(st, reg, &self.legs(reg, leg), e) }
    /// The same with self-consistent eta: in the field regulators and in the rate of the line inside T. The rates are linear in eta, so four runs and a 3 x 3 system are enough.
    /// None - the spin 2 propagator is not positive, the scalar changes sign in z or the system is degenerate: there is no exchange with such a propagator.
    pub fn full(&self, st: &State, reg: &Reg, leg: Legs) -> Option<Out> {
        let none = Eta::default(); let l = self.legs(reg, leg); let ends = |two: bool| (0..l.len()).map(|i| self.line(i, two, l[i][!two as usize], &none).0).fold([f64::INFINITY, f64::NEG_INFINITY], |m, a| [m[0].min(a), m[1].max(a)]); let ([t, _], [lo, hi]) = (ends(true), ends(false)); if !(t > 0. && lo * hi > 0.) { return None; }
        let v = |e: Eta| { let o = self.with(st, reg, &l, e).eta; [o.phi, o.psi, o.a] }; let b = v(none); let mut m = [[0.; 4]; 3]; for (j, e) in [Eta { phi: 1., ..none }, Eta { psi: 1., ..none }, Eta { a: 1., ..none }].into_iter().enumerate() { let x = v(e); for i in 0..3 { m[i][j] = (i == j) as u8 as f64 - (x[i] - b[i]); m[i][3] = b[i]; } }
        for c in 0..3 { let k = (c..3).max_by(|a, b| m[*a][c].abs().total_cmp(&m[*b][c].abs()))?; m.swap(c, k); if !(m[c][c].abs() > 1e-6) { return None; } for i in 0..3 { if i != c { let f = m[i][c] / m[c][c]; for q in c..4 { m[i][q] -= f * m[c][q]; } } } }
        Some(self.with(st, reg, &l, Eta { phi: m[0][3] / m[0][0], psi: m[1][3] / m[1][1], a: m[2][3] / m[2][2] }))
    }
}
/// Exchange contribution to y'/y without field eta.
pub fn direct(o: &Out) -> f64 { o.yuk - 0.5 * o.eta.phi - o.eta.psi }
/// [node z][spin 2, scalar][shift A; rate of the line inside T without eta and the multipliers of the scalar, Weyl, vector eta; the same for the matter contribution to the right-hand side of <hh>].
pub struct Shift(Vec<[[f64; 9]; 2]>);
impl Shift {
    /// Shift A and its rate.
    pub fn at(&self, i: usize, two: bool, e: &Eta) -> [f64; 2] { let d = &self.0[i][!two as usize]; [d[0], d[1] + d[2] * e.phi + d[3] * e.psi + d[4] * e.a] }
    /// Matter loop on the right-hand side of <hh>, in units of A.
    pub fn flow(&self, i: usize, two: bool, e: &Eta) -> f64 { let d = &self.0[i][!two as usize]; d[5] + d[6] * e.phi + d[7] * e.psi + d[8] * e.a }
}
#[cfg(test)]
mod tests { use super::*;
    /// kappa shift (twice as large) against two independent calculations: fluct and a separate one with Dirac matrices and numerical derivatives of the Lagrangians; cutoff and density.
    #[test]
    fn known() { let d = Dress::at(vec![0.2, 0.8, 7.], false, 8, 24); let b = Dress::at(vec![0.2, 0.8, 7.], false, 14, 48); let want = [[[0.00147, 0.00113], [-0.02234, -0.02486], [0.005, 0.00406]], [[0.00162, 0.00047], [-0.01943, -0.02735], [0.0032, -0.00018]], [[0.00215, -0.00116], [-0.01623, -0.03618], [0., -0.00284]]];
        for f in 0..3 { let mut mix = [0.; 3]; mix[f] = MIX[f]; let (x, y) = (d.shift(&Reg::gauss(1.), &mix, f64::INFINITY), b.shift(&Reg::gauss(1.), &mix, f64::INFINITY)); for i in 0..3 { for m in 0..2 { let (x, y) = (x.0[i][m], y.0[i][m]); assert!((2. * x[0] - want[i][f][m]).abs() < 6e-6 && (0..9).all(|k| (x[k] - y[k]).abs() < if k < 5 { 1e-7 } else { 1e-6 }), "{f} {i} {m}: {x:?} {y:?} {}", want[i][f][m]); } } } }
    /// Rate of the line inside T together with eta - against the difference over the scale: at k -> k (1 + h) the regulator r(z) -> (1 + 2 h) r(z / (1 + 2 h)), and its part proportional to Z is further multiplied by 1 - eta h.
    #[test]
    fn rates() { let (z, h) = ([0.3, 1.7], 1e-3); let e = Eta { phi: 0.3, psi: -0.2, a: 0.5 }; let reg = Reg::gauss(1.3);
        let d = Dress::at(z.to_vec(), false, 10, 32); let line = |f: usize, h: f64| -> Vec<[f64; 2]> { let mut mix = [0.; 3]; mix[f] = MIX[f]; let eta = [e.phi, e.psi, e.a][f]; d.t.iter().map(|t| { let mut o = [0.; 2]; for r in t { let p = reg.at(r.y)[0]; let open = mix[f] * if f == 1 { 1. / r.y - 1. / (r.y * p).sqrt() } else { 1. / r.y - 1. / p }; for (y, v) in &r.v { let c = 1. + 2. * h; let g = if f == 1 { let s = (1. - eta * h) * ((y * (y + c * reg.r(y / c).0)).sqrt() - y); 1. / (y + s) } else { 1. / (y + (1. - eta * h) * c * reg.r(y / c).0) }; for m in 0..2 { o[m] += open * v[f][m] * g; } } } o }).collect() };
        for f in 0..3 { let mut mix = [0.; 3]; mix[f] = MIX[f]; let s = d.shift(&reg, &mix, f64::INFINITY); let (u, v) = (line(f, h), line(f, -h)); for i in 0..2 { for m in 0..2 { let x = s.at(i, m == 0, &e)[1]; let y = (u[i][m] - v[i][m]) / (2. * h); assert!((x - y).abs() < 1e-5 * (y.abs() + 1e-3), "{f} {i} {m}: {x} {y}"); } } } }
    /// A world where kappa without regulators is D z^2 (spin 2) and -3 C z^2 / 2 (scalar): kappa_k = kappa - (matter loop without regulator minus with it). The answer must be universal for any field content: y'/y 15/(8 D), lambda 5/D + 1/(3 C), gauge ones 0, all over 16 pi^2. This is the total derivative from the derivation; without the rate of the line inside T it does not add up. full does not take a propagator with a pole.
    #[test]
    fn whole() { let reg = Reg::gauss(1.3); let zero = |_: f64| (0., 0.); let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: reg.a, frozen: false }; let (dd, cc) = (0.06, 0.02); let d = Dress::new(4, false, 8, 24); let l = 16. * PI * PI;
        for mix in [[0.; 3], MIX, [40., 0., 0.]] { let s = d.shift(&reg, &mix, f64::INFINITY);
            // loop without regulator minus with it, minus the part of Delta linear in G_0 - G: -1/2 v (G_0 - G)(G_0 - G)
            let rest: Vec<[f64; 2]> = d.t.iter().map(|t| { let mut o = [0.; 2]; for r in t { for (y, v) in &r.v { for f in 0..3 { let g = |y: f64| { let p = reg.at(y)[0]; if f == 1 { 1. / y - 1. / (y * p).sqrt() } else { 1. / y - 1. / p } }; let c = -0.5 * mix[f] * g(r.y) * g(*y); for m in 0..2 { o[m] += c * v[f][m]; } } } } o }).collect();
            let leg = |two: bool, z: f64, _: f64, _: f64| { let i = d.n.place(z); let m = !two as usize; let g = (-z * z).exp(); let (k, c) = if two { (0.5 * dd, 0.02) } else { (-0.75 * cc, -0.02) }; (k * z * z + c * g + rest[i][m] - s.0[i][m][0], c * g * (4. + 4. * z * z)) };
            let o = d.run(&st, &reg, &leg, Eta::default(), &s); for (x, y) in [(o.yuk, 15. / (8. * dd)), (o.lam, 5. / dd + 1. / (3. * cc)), (o.gauge, 0.)] { assert!((x * l - y).abs() < 1e-4 * 15. / (8. * dd), "{mix:?}: {} {y}", x * l); } }
        let s = d.shift(&reg, &MIX, f64::INFINITY); let get = |c: f64| d.full(&st, &reg, &|two, z, _, _| (if two { c + z * z } else { -0.1 - z * z }, 0.), &s); assert!(get(1e-3).is_none()); let o = get(0.05).unwrap(); let e = d.run(&st, &reg, &|two, z, _, _| (if two { 0.05 + z * z } else { -0.1 - z * z }, 0.), o.eta, &s).eta; assert!((e.phi - o.eta.phi).abs() + (e.psi - o.eta.psi).abs() + (e.a - o.eta.a).abs() < 1e-14); }
    /// Full rate at eta_h = 0: the exchange is a total derivative, and the answer depends only on C and D at infinity, whatever the mass, w, form of C, D and regulators. y'/y 15/(8 D), lambda 5/D + 1/(3 C), gauge ones 0, all over 16 pi^2.
    #[test]
    fn total() { let zero = |_: f64| (0., 0.); let (dd, cc) = (0.06, 0.02); 
        // A and A': kappa / 2 + R with nontrivial m, w, C(z), D(z)
        let a = |two: bool, z: f64| { let g = (-z * z).exp(); let (k, dk) = if two { (0.02 + dd * z * z * (1. - 0.4 / (1. + z)), dd * (2. * z * (1. - 0.4 / (1. + z)) + 0.4 * z * z / (1. + z).powi(2))) } else { (0.02 - 0.01 * z - 1.5 * cc * z * z, -0.01 - 3. * cc * z) }; let c = if two { 0.02 } else { -0.04 }; (0.5 * k + c * g, 0.5 * dk - 2. * z * c * g) }; let y = |two: bool, z: f64| { let (a, d) = a(two, z); 4. * a - 2. * z * d };
        for reg in [Reg::gauss(1.), Reg::gauss(2.5), Reg::new(0.7, crate::reg::EXP)] { let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: reg.a, frozen: false }; let o = Speed::Whole(&Rate::new(Nodes::wide(4, 60.), &y)).run(&st, &reg, &|two, z, _, _| (a(two, z).0, f64::NAN), Eta::default()); let l = 16. * PI * PI; for (x, y) in [(o.yuk, 15. / (8. * dd)), (o.lam, 5. / dd + 1. / (3. * cc)), (o.gauge, 0.)] { assert!((x * l - y).abs() < 1e-3 * 15. / (8. * dd), "{reg:?}: {} {y}", x * l); } } }
    /// Scalar tail: whether the scalar L / A reaches a constant. It does not affect y'/y and eta_A; it affects eta_phi and eta_psi through the logarithm of the top.
    #[test]
    fn tail() { let zero = |_: f64| (0., 0.); let reg = Reg::gauss(1.); let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: 1., frozen: false }; let a = |two: bool, z: f64| if two { 1. + z * z } else { -0.05 - 0.04 * z * z }; let get = |top: f64| Speed::Whole(&Rate::new(Nodes::wide(4, top), &|two, z| if two { 0. } else { -0.07 * a(two, z) })).run(&st, &reg, &|two, z, _, _| (a(two, z), 0.), Eta::default());
        let (x, y) = (get(12.), get(24.)); assert!((x.yuk - y.yuk).abs() < 1e-9 && (x.gauge - y.gauge).abs() < 1e-9, "{x:?} {y:?}"); let want = 0.07 / 0.04 / (16. * PI * PI) * 2. * 2f64.ln(); assert!((x.eta.phi - y.eta.phi - want / 16.).abs() < 1e-6 && (y.eta.psi - x.eta.psi - want * 5. / 64.).abs() < 1e-6, "{} {} {want}", x.eta.phi - y.eta.phi, y.eta.psi - x.eta.psi); }
    /// The matter loop on the right-hand side of <hh> equals the rate of kappa itself when it is the only thing running: kappa_k = loop with regulator, 4 A - 2 z A' at eta = 0. With field eta - against the difference over the scale of one line q, as in rates. And then Joint without graviton loops is Moved.
    #[test]
    fn loops() { let reg = Reg::gauss(1.3); let h = 1e-3; let none = Eta::default(); for z in [0.4, 2.] { let d = Dress::at(vec![z * (1. - h), z, z * (1. + h)], false, 20, 120); for f in 0..3 { let mut mix = [0.; 3]; mix[f] = MIX[f]; let s = d.shift(&reg, &mix, f64::INFINITY);
            // Pi_k - Pi_0 = -Delta - v (G_0 - G)(G_0 - G) / 2
            let a: Vec<[f64; 2]> = d.t.iter().zip(&s.0).map(|(t, s)| { let mut o = [-s[0][0], -s[1][0]]; for r in t { for (y, v) in &r.v { let g = |y: f64| { let p = reg.at(y)[0]; if f == 1 { 1. / y - 1. / (y * p).sqrt() } else { 1. / y - 1. / p } }; for m in 0..2 { o[m] -= 0.5 * mix[f] * v[f][m] * g(r.y) * g(*y); } } } o }).collect(); for m in 0..2 { let y = 4. * a[1][m] - (a[2][m] - a[0][m]) / h; let x = s.flow(1, m == 0, &none); assert!((x - y).abs() < 1e-4 * (y.abs() + 1e-3), "{f} {z} {m}: {x} {y}"); } } }
        let old = Eta { phi: 0.05, psi: -0.03, a: 0.01 }; let big = [0.3, -0.2, 0.5]; let d = Dress::at(vec![0.4, 2.], false, 10, 32); for f in 0..3 { let mut mix = [0.; 3]; mix[f] = MIX[f]; let s = d.shift(&reg, &mix, f64::INFINITY); let line = |h: f64| -> Vec<[f64; 2]> { d.t.iter().map(|t| { let mut o = [0.; 2]; for r in t { let y = r.y; let c = 1. + 2. * h; let k = 1. - big[f] * h; let g = if f == 1 { 1. / (y + k * ((y * (y + c * reg.r(y / c).0)).sqrt() - y)) } else { 1. / (y + k * c * reg.r(y / c).0) }; for m in 0..2 { let x: f64 = r.v.iter().map(|(y, v)| { let p = reg.at(*y)[0]; v[f][m] * if f == 1 { 1. / (y * p).sqrt() } else { 1. / p } }).sum(); o[m] += mix[f] * g * (r.u[f][m] + x); } } o }).collect() };
            let (u, v) = (line(h), line(-h)); for i in 0..2 { for m in 0..2 { let (x, y) = (s.flow(i, m == 0, &Eta { phi: big[0], psi: big[1], a: big[2] }), (u[i][m] - v[i][m]) / (2. * h)); assert!((x - y).abs() < 1e-5 * (y.abs() + 1e-2), "eta {f} {i} {m}: {x} {y}"); } } } let zero = |_: f64| (0., 0.); let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: 1., frozen: false }; let leg = |two: bool, z: f64, _: f64, _: f64| { let g = (-z * z).exp(); if two { (0.05 + z * z + 0.02 * g, 0.02 * g * (4. + 4. * z * z)) } else { (-0.1 - 0.05 * z * z, 0.) } }; let d = Dress::over(Nodes::wide(2, 5.), false, 6, 12); let s = d.shift(&reg, &MIX, f64::INFINITY);
        let r = Rate::new(Nodes::wide(2, 5.), &|two, z| leg(two, z, 0., 0.).1 + s.flow(d.n.place(z), two, &old)); let (x, y) = (Speed::Joint(&d, &s, &r, old).full(&st, &reg, &leg).unwrap(), Speed::Moved(&d, &s).full(&st, &reg, &leg).unwrap()); assert!((x.yuk - y.yuk).abs() < 1e-14 && (x.eta.psi - y.eta.psi).abs() < 1e-14 && (y.yuk - Speed::Whole(&r).full(&st, &reg, &leg).unwrap().yuk).abs() > 1e-6); }
}
