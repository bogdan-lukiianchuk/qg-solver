//! Vertices h0 - h0 - field - field at a constant traceless h0: by how many times their running differs from the running of the field kinetic term. Metric e^(h0 + h), the h gauge and all regulators are from the flat background.
//! A constant h0 is removed by a linear change of coordinates, so the graviton action in it is known exactly: the covariant part of kappa (coupling w of the vertices, C, D) of l~ = e^(-h0/2) l on h~ = sinhc((x_i - x_j) / 2) h_ij, x - eigenvalues of h0. The mass, the difference between w_S and w of the vertices, and R stay flat and break the change.
use crate::{geom::modes, hh::{leg, reg, Kin, Reg}};
use gamma2::{geo::M4, num::gl};
use std::f64::consts::PI;
type V4 = [f64; 4];
/// 4 x 4 matrix with complex elements [re, im].
type S4 = [[[f64; 2]; 4]; 4];
fn on(m: &M4, v: &V4) -> V4 { std::array::from_fn(|i| (0..4).map(|j| m[4 * i + j] * v[j]).sum()) }
fn dot(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
fn mul(a: &S4, b: &S4) -> S4 { let mut o = [[[0.; 2]; 4]; 4]; for i in 0..4 { for k in 0..4 { let x = a[i][k]; if x == [0.; 2] { continue; } for j in 0..4 { let y = b[k][j]; o[i][j][0] += x[0] * y[0] - x[1] * y[1]; o[i][j][1] += x[0] * y[1] + x[1] * y[0]; } } } o }
fn add(o: &mut S4, a: &S4, c: f64) { for (o, a) in o.iter_mut().flatten().flatten().zip(a.iter().flatten().flatten()) { *o += c * a; } }
fn tr(a: &S4) -> f64 { (0..4).map(|i| a[i][i][0]).sum::<f64>() / 4. }
/// Hermitian Dirac matrices: g^k = [[0, -i s_k], [i s_k, 0]], g^4 = [[0, 1], [1, 0]].
fn gammas() -> [S4; 4] { let o = [0., 0.]; let (r, i, n, m) = ([1., 0.], [0., 1.], [-1., 0.], [0., -1.]); [[[o, o, o, m], [o, o, m, o], [o, i, o, o], [i, o, o, o]], [[o, o, o, n], [o, o, r, o], [o, r, o, o], [n, o, o, o]], [[o, o, m, o], [o, o, o, i], [i, o, o, o], [o, m, o, o]], [[o, o, r, o], [o, o, o, r], [r, o, o, o], [o, r, o, o]]] }
/// Divided differences of e^(c x) over two and three points.
fn dd(c: f64, a: f64, b: f64) -> f64 { let h = 0.5 * c * (a - b); (0.5 * c * (a + b)).exp() * c * if h.abs() < 1e-4 { 1. + h * h / 6. } else { h.sinh() / h } }
fn dd3(c: f64, x: [f64; 3]) -> f64 { let m = (x[0] + x[1] + x[2]) / 3.; let d = x.map(|x| c * (x - m)); // series in small differences: h_n / (n + 2)!
    let e = [0., d[0] * d[1] + d[1] * d[2] + d[2] * d[0], d[0] * d[1] * d[2]]; let mut h = [1., 0., 0., 0., 0., 0., 0., 0., 0., 0.]; for n in 2..10 { h[n] = -e[1] * h[n - 2] + if n > 2 { e[2] * h[n - 3] } else { 0. }; } let mut f = 0.5; let mut s = 0.; for (n, h) in h.iter().enumerate() { s += h * f; f /= n as f64 + 3.; } (c * m).exp() * c * c * s }
/// Eigenvalues of h0 = e modes([0, 1])[5], that is, (1, 1, 1, -3) / sqrt 12.
fn roots(e: f64) -> V4 { let u = e / 12f64.sqrt(); [u, u, u, -3. * u] }
/// Part of e^(c (h0 + h)) linear in h and the quadratic one (half of the second variation, symmetric in the pair).
fn one(c: f64, x: &V4, h: &M4) -> M4 { std::array::from_fn(|k| dd(c, x[k / 4], x[k % 4]) * h[k]) }
fn two(c: f64, x: &V4, a: &M4, b: &M4) -> M4 { std::array::from_fn(|k| { let (i, j) = (k / 4, k % 4); (0..4).map(|k| 0.5 * dd3(c, [x[i], x[k], x[j]]) * (a[4 * i + k] * b[4 * k + j] + b[4 * i + k] * a[4 * k + j])).sum() }) }
/// Vertex h - psi(q) - psi(q + l) at a constant h0 in the symmetric tetrad gauge: g^a E1_a (q + l/2) + g^abc (E0 l)_a (E0 e1)_bc / 4; the second term is the spin connection, at h0 = 0 it is absent.
fn weyl(g: &[S4; 4], x: &V4, h: &M4, q: &V4, l: &V4) -> S4 {
    let mut o = [[[0.; 2]; 4]; 4]; let v = on(&one(-0.5, x, h), &std::array::from_fn(|i| q[i] + 0.5 * l[i])); for (g, v) in g.iter().zip(v) { add(&mut o, g, v); }
    let e0 = x.map(|x| (-0.5 * x).exp()); let e1 = one(0.5, x, h); let a: V4 = std::array::from_fn(|i| e0[i] * l[i]); let b: M4 = std::array::from_fn(|k| e0[k / 4] * e1[k]);
    for i in 0..4 { for j in 0..4 { for k in 0..4 { if i != j && j != k && i != k { let c = 0.25 * a[i] * b[4 * j + k]; if c != 0. { add(&mut o, &mul(&g[i], &mul(&g[j], &g[k])), c); } } } } } o
}
/// Inverse 6 x 6 matrix.
fn inverse(a: [[f64; 6]; 6]) -> [[f64; 6]; 6] { let mut o = [[0.; 6]; 6]; for k in 0..6 { let mut m: Vec<Vec<f64>> = a.iter().map(|r| r.to_vec()).collect(); let mut b: Vec<f64> = (0..6).map(|i| (i == k) as u8 as f64).collect(); gamma2::func::solve(&mut m, &mut b); for i in 0..6 { o[i][k] = b[i]; } } o }
/// Field in scattering: scalar or Weyl.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Field { Scalar, Weyl }
/// d_t c, c - coefficient of q q in the field action at h0 = e (1, 1, 1, -3) / sqrt 12: [q along the special axis, across]. k - kappa, own - its covariant part, eta, ef - dimensions of h and of the field; n - points per segment and in angle.
#[allow(clippy::too_many_arguments)]
pub fn rate(f: Field, e: f64, k: Kin, own: Kin, a: Reg, eta: f64, ef: f64, n: (usize, usize)) -> [f64; 2] {
    let x = roots(e); let g = gammas(); let e0 = x.map(|x| (-0.5 * x).exp()); let mut o = [0.; 2]; let ang = gl(n.1, 0., PI);
    for w in [0., 0.25, 0.6, 1., 1.5, 2., 2.7].windows(2) { for (r, wr) in gl(n.0, w[0], w[1]) { let z = r * r; let y = leg(k, a, eta, z); let kin = own(z); let [p, _, rd] = reg(a, z); let dr = rd - ef * (p - z);
        for (t, wt) in &ang { let (c, s) = (t.cos(), t.sin()); let l = [0., 0., r * s, r * c]; let ms = modes([s, c]); let lt: V4 = std::array::from_fn(|i| e0[i] * l[i]); let zt = dot(&lt, &lt); let rt = zt.sqrt(); let mt = modes([lt[2] / rt, lt[3] / rt]); let kt = own(zt);
            let wide: Vec<M4> = ms.iter().map(|h| std::array::from_fn(|k| { let d = 0.5 * (x[k / 4] - x[k % 4]); h[k] * if d.abs() < 1e-4 { 1. + d * d / 6. } else { d.sinh() / d } })).collect(); let over: Vec<[f64; 6]> = wide.iter().map(|h| std::array::from_fn(|b| (0..16).map(|k| h[k] * mt[b][k]).sum())).collect();
            // denominator and its rate: everything beyond own is flat
            let mut km = [[0.; 6]; 6]; for i in 0..6 { for j in 0..6 { km[i][j] = (0..6).map(|b| over[i][b] * over[j][b] * kt[(b == 5) as usize][0]).sum(); } let c = (i == 5) as usize; km[i][i] += y[c][0] - kin[c][0]; } let d = inverse(km); let dt: [[f64; 6]; 6] = std::array::from_fn(|i| std::array::from_fn(|j| -(0..6).map(|b| d[i][b] * y[(b == 5) as usize][1] * d[b][j]).sum::<f64>()));
            let wq = wr * wt * 2. * r.powi(3) * 2. / PI * s * s / (16. * PI * PI) * 2.;
            for ax in 0..4 { let mut u = 0.; let q0: V4 = std::array::from_fn(|i| (i == ax) as u8 as f64);
                if f == Field::Scalar { let den = zt + p - z; let (gf, gt) = (1. / den, -dr / (den * den)); let v: Vec<f64> = ms.iter().map(|h| dot(&q0, &on(&one(-1., &x, h), &l))).collect(); for i in 0..6 { for j in 0..6 { let t = dot(&q0, &on(&two(-1., &x, &ms[i], &ms[j]), &q0)); let b = v[i] * v[j]; u += dt[i][j] * (t - gf * b) - d[i][j] * gt * b; } } }
                else { let h = 1e-3; for sg in [1., -1.] { let q = q0.map(|x| sg * h * x); let p1: V4 = std::array::from_fn(|i| q[i] + l[i]); let y1 = dot(&p1, &p1); let [pp, _, rd] = reg(a, y1); let sq = (pp / y1).sqrt(); let (r1, r1t) = (sq - 1., 0.5 * rd / (y1 * sq) - ef * (sq - 1.)); // R = p (sqrt(P / z) - 1)
                    let av: V4 = std::array::from_fn(|i| (e0[i] + r1) * p1[i]); let a2 = dot(&av, &av); let ap = dot(&av, &p1); let gv: [V4; 2] = [av.map(|x| x / a2), std::array::from_fn(|i| r1t * (p1[i] / a2 - 2. * ap * av[i] / (a2 * a2)))]; let slash = |v: &V4| { let mut o = [[[0.; 2]; 4]; 4]; for (g, v) in g.iter().zip(v) { add(&mut o, g, *v); } o }; let qs = slash(&q);
                    let v: Vec<S4> = ms.iter().map(|h| weyl(&g, &x, h, &q, &l)).collect(); let back: Vec<S4> = ms.iter().map(|h| weyl(&g, &x, h, &p1, &l.map(|x| -x))).collect(); let half: Vec<[S4; 2]> = v.iter().map(|v| gv.map(|g| mul(&slash(&g), v))).collect(); let left: Vec<S4> = back.iter().map(|b| mul(&qs, b)).collect();
                    for i in 0..6 { for j in 0..6 { if d[i][j] == 0. && dt[i][j] == 0. { continue; } let t = dot(&q, &on(&two(-0.5, &x, &ms[i], &ms[j]), &q)); let b = [0, 1].map(|c| tr(&mul(&left[i], &half[j][c]))); u += (dt[i][j] * (t - b[0]) - d[i][j] * b[1]) / (2. * h * h); } } } }
                if ax == 3 { o[0] += wq * u; } else { o[1] += wq * u / 3.; } } } } } o
}
/// Field dimension eta, the dimension of h at which the vertex h0 - field - field does not run, and the remainder of the vertex h0 h0 - field - field: its rate divided by itself, plus eta + eh. Zero - the vertex runs exactly as the kinetic term; eh - the accepted dimension of h.
pub fn left(f: Field, k: Kin, own: Kin, a: Reg, eh: f64, ef: f64, n: (usize, usize)) -> [f64; 3] {
    let at = |e: f64| rate(f, e, k, own, a, eh, ef, n); let c = if f == Field::Scalar { 1. } else { 0.5 }; let h = 0.1; let (o, v) = (at(0.), [h, -h, 2. * h, -2. * h].map(at)); let eta = -(o[0] + 3. * o[1]) / 4.; let dif = |v: [f64; 2]| v[0] - v[1]; let avg = |v: [f64; 2]| (v[0] + 3. * v[1]) / 4.;
    let d1 = (8. * (dif(v[0]) - dif(v[1])) - (dif(v[2]) - dif(v[3]))) / (12. * h); let d2 = (16. * (avg(v[0]) + avg(v[1])) - (avg(v[2]) + avg(v[3])) - 30. * avg(o)) / (24. * h * h); // coefficients at e and e^2
    [eta, -2. * (d1 / (c * 4. / 12f64.sqrt()) + eta), d2 / (c * c / 8.) + eta + eh]
}
#[cfg(test)]
mod tests { use super::*;
    /// The vertex h - psi - psi at an h that is reduced by a change of coordinates xi(l) (l xi = 0) in the metric e^(h0) equals the response of the kinetic term to this change and to the rotation that returns the tetrad to the symmetric form. Also checks the connection term: without it the equality at h0 != 0 is violated.
    #[test]
    fn gauge() {
        let g = gammas(); let x = roots(0.9); let (q, l) = ([0.3, -0.5, 0.2, 0.7], [0.4, 0.1, -0.6, 0.35]); let xi: V4 = [0.35, 0., 0., -0.4]; assert!(dot(&xi, &l).abs() < 1e-15); let (e, u) = (x.map(|x| (0.5 * x).exp()), x.map(|x| (-0.5 * x).exp())); let p: V4 = std::array::from_fn(|i| q[i] + l[i]);
        // dg = g0 xi l + l xi g0 (common factor i); h - the inverse linear part of e^(h0 + h)
        let dg: M4 = std::array::from_fn(|k| { let (i, j) = (k / 4, k % 4); e[i] * e[i] * xi[i] * l[j] + l[i] * xi[j] * e[j] * e[j] }); let h: M4 = std::array::from_fn(|k| dg[k] / dd(1., x[k / 4], x[k % 4]));
        // rotation: de = e0 xi l + w e0 is symmetric
        let w: M4 = std::array::from_fn(|k| { let (i, j) = (k / 4, k % 4); let a = |i: usize, j: usize| e[i] * xi[i] * l[j]; (a(j, i) - a(i, j)) / (e[i] + e[j]) }); let mut rot = [[[0.; 2]; 4]; 4]; for i in 0..4 { for j in 0..4 { if i != j { add(&mut rot, &mul(&g[i], &g[j]), 0.25 * w[4 * i + j]); } } }
        let kin = |v: &V4| { let mut o = [[[0.; 2]; 4]; 4]; for i in 0..4 { add(&mut o, &g[i], u[i] * v[i]); } o }; let (kq, kp) = (kin(&q), kin(&p)); let v = weyl(&g, &x, &h, &q, &l);
        let mut best = f64::INFINITY; for (s, t) in [(1., 1.), (1., -1.), (-1., 1.), (-1., -1.)] { let mut o = v; add(&mut o, &kq, -s * dot(&xi, &p)); add(&mut o, &kp, s * dot(&xi, &q)); add(&mut o, &mul(&rot, &kq), -t); add(&mut o, &mul(&kp, &rot), t); best = best.min(o.iter().flatten().flatten().fold(0f64, |a, x| a.max(x.abs()))); }
        println!("{best:.1e}"); assert!(best < 1e-12, "{best}");
    }
    /// Divided differences against direct ones.
    #[test]
    fn splits() { let f = |x: f64| (-0.5 * x).exp(); let (a, b, c) = (0.7, -0.4, 0.1); let ab = (f(a) - f(b)) / (a - b); let bc = (f(b) - f(c)) / (b - c); assert!((dd(-0.5, a, b) - ab).abs() < 1e-14 && (dd3(-0.5, [a, b, c]) - (ab - bc) / (a - c)).abs() < 1e-13 && (dd3(-0.5, [a, a, a]) - 0.125 * f(a)).abs() < 1e-14); }
    /// Scalar: eta_h from the h0 vertex is the same as in avatar.rs by a different derivation; w_S differs from w of the vertices, the mass and R are nonzero.
    #[test]
    fn older() { let b = crate::fun::Basis::new(5, 1., 8.); let av = crate::avatar::Avatar::new(&b, 10, 12, 2); let a = Reg::gauss(1.).with([0.04, -0.08]); let (m, w, ws, c, d) = (0.025, -0.03, -0.02, 0.1, 0.8); let own = move |z: f64| [[w * z + d * z * z, w + 2. * d * z], [-0.5 * w * z - 1.5 * c * z * z, -0.5 * w - 3. * c * z]]; let k = move |z: f64| { let mut o = own(z); o[0][0] += m; o[1][0] += m - 0.5 * (ws - w) * z; o[1][1] -= 0.5 * (ws - w); o };
        let mut v = vec![w]; v.extend(vec![c; 5]); v.extend(vec![d; 5]); v.push(m); let (eh, ef) = (-0.12, 0.05); let e = crate::avatar::Avatar::eta(&av.run(&v, &k, a, eh, ef, 0.))[0]; let l = left(Field::Scalar, &k, &own, a, eh, ef, (6, 16)); println!("eta_h {e:.6} {l:.6?}"); assert!((l[1] - e).abs() < 1e-4, "{l:?} {e}"); }
}
