//! Derivatives of the matter eta (scalar, Weyl, vector) with respect to the state and eta_h - exactly, instead of differences.
//! eta = X / (1 - (Y - X)), X and Y (field eta 0 and 1) are linear in the propagation 2 / kappa and its rate -2 y / kappa^2 at the nodes; the weights are taken from higgs once per a and shape, they do not depend on the graviton regulator (Reg::own).
use crate::{fun::Basis, hh::{reg, Reg}};
/// Node: z, weights [mode][propagation, rate][X, Y][field], rows of kappa and of its derivative in the Chebyshev coefficients at P and z (in them z^2 phi and (z^2 phi)').
struct Node { w: [[[[f64; 3]; 2]; 2]; 2], p: [f64; 2], z: f64, dp: f64, at: [Vec<[f64; 2]>; 2] }
pub struct Resp { nodes: Vec<Node> }
impl Resp {
    /// s - the metric form, n - segments in |q|, as for etas.
    pub fn new(b: &Basis, s: f64, a: Reg, n: usize) -> Resp {
        let zero = |_: f64| (0., 0.); let s = higgs::State { s, u: 0., w: 0., c: &zero, d: &zero, a: a.a, frozen: false }; let zs = std::cell::RefCell::new(vec![]); let run = |leg: &dyn Fn(bool, f64) -> (f64, f64)| -> [[f64; 3]; 2] { [0., 1.].map(|e| { let e = s.run_reg(&a, &|two, z, _, _| leg(two, z), higgs::Eta { phi: e, psi: e, a: e }, n).eta; [e.phi, e.psi, e.a] }) };
        run(&|two, z| { let mut v = zs.borrow_mut(); if two && !v.contains(&z) { v.push(z); } (1., 0.) }); let none = (f64::INFINITY, 0.);
        let row = |z: f64| -> Vec<[f64; 2]> { b.raw(z).iter().map(|f| [z * z * f[0], 2. * z * f[0] + z * z * f[1]]).collect() };
        let nodes = zs.borrow().iter().map(|&z0| { let w = [true, false].map(|mode| { let one = |y: f64| run(&|two, z| if two == mode && z == z0 { (1., y) } else { none }); let (g, t) = (one(0.), one(-1.)); [g, [0, 1].map(|e| [0, 1, 2].map(|f| t[e][f] - g[e][f]))] }); let [p, dp, _] = reg(a, z0); Node { w, p: [p, z0], z: z0, dp, at: [row(p), row(z0)] } }).collect(); Resp { nodes }
    }
    /// x - state [m, w_T, w_S, C.., D..]; more - added term to the rate of legs; returns the field eta, derivatives with respect to each x and eta_h (last) and with respect to the state that sets the added term: more = kin(state)[0].
    pub fn grad(&self, b: &Basis, own: Reg, x: &[f64], more: crate::avatar::Add, eta: f64) -> ([f64; 3], Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let n = b.z.len(); let co = [b.coef(&x[3 + n..]), b.coef(&x[3..3 + n])]; // spin 2 - D, scalar - C
        let (cz, cc) = ([1., -0.5], [1., -1.5]); let mut v = [[0.; 3]; 2]; let mut g = vec![vec![0.; 5 + 2 * n]; 6]; let mut p = g.clone(); // rows (X, Y) x field; columns: m, w_T, w_S, eta, margin, D coefficients, C coefficients
        for q in &self.nodes { let add = own.add(q.z); let more = more(q.z); for s in 0..2 { let k: [[f64; 2]; 2] = [0, 1].map(|i| { let mut o = [x[0] + cz[s] * x[1 + s] * q.p[i], cz[s] * x[1 + s]]; for (c, r) in co[s].iter().zip(&q.at[i]) { o[0] += cc[s] * c * r[0]; o[1] += cc[s] * c * r[1]; } o });
            let (t0, u, h) = (add.0, 1. - add.0, add.1[s]); let r = u * (k[0][0] - k[1][0]) + h[0]; let (kp, y) = (u * k[0][0] + t0 * k[1][0] + h[0], (4. - eta) * r - 2. * q.z * (u * (k[0][1] * q.dp - k[1][1]) + h[1]) + more[s]); let (g0, g1) = (2. / kp, -2. * y / (kp * kp));
            // d = contribution of kappa(P), kappa'(P), kappa(z), kappa'(z)
            for e in 0..2 { for f in 0..3 { let (a, t) = (q.w[s][0][e][f], q.w[s][1][e][f]); v[e][f] += a * g0 + t * g1; let ky = -2. * t / (kp * kp); let kk = -2. * a / (kp * kp) + 4. * t * y / (kp * kp * kp); let d = [u * (kk + ky * (4. - eta)), -2. * u * ky * q.z * q.dp, t0 * kk - u * ky * (4. - eta), 2. * u * ky * q.z];
                let o = &mut g[3 * e + f]; o[0] += d[0] + d[2]; o[1 + s] += cz[s] * (d[0] * q.p[0] + d[1] + d[2] * q.p[1] + d[3]); o[3] -= ky * r; let w = &mut p[3 * e + f]; w[0] += ky; w[1 + s] += cz[s] * ky * q.z; for (w, z) in w[5 + s * n..].iter_mut().zip(&q.at[1]) { *w += cc[s] * ky * z[0]; } for (o, (p, z)) in o[5 + s * n..].iter_mut().zip(q.at[0].iter().zip(&q.at[1])) { *o += cc[s] * (d[0] * p[0] + d[1] * p[1] + d[2] * z[0] + d[3] * z[1]); } } } } }
        let [g, p] = [g, p].map(|g| -> Vec<Vec<f64>> { g.iter().map(|g| { let mut o = g[..3].to_vec(); o.extend(b.turn(&g[5 + n..])); o.extend(b.turn(&g[5..5 + n])); o.push(g[3]); o }).collect() });
        let den: [f64; 3] = [0, 1, 2].map(|f| 1. - v[1][f] + v[0][f]); let all = |g: &[Vec<f64>], m: usize| (0..m).map(|j| [0, 1, 2].map(|f| (g[f][j] + v[0][f] / den[f] * (g[3 + f][j] - g[f][j])) / den[f])).collect(); ([0, 1, 2].map(|f| v[0][f] / den[f]), all(&g, 4 + 2 * n), all(&p, 3 + 2 * n))
    }
}
