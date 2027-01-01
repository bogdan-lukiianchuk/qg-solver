//! Correction to the mass m ψ-bar ψ (Yukawa at phi = const) on a curvature wave, at ψ momentum l: source R phi ψ-bar ψ as a function of l^2.
//! After psi = e^{-3/2 om} chi the mass function on the wave is e^{om} m(Y), Y = -(e^{-om} D-slash)^2, and the propagator with one insertion is -f(Y) e^{-om}, f(x) = x G_ψ(x)^2. Hence the middle insertion and the flat part of the answer at P^2: m'/4 - 3/8 z m'' - z^2 m''' / 12, z = l^2; first-order R is 6 P^2 om.
use super::*;
/// Scalar part at orders t = 0, 1, 2, part at tau.
fn ends(b: &Way, s: &Sum<3>, p: &Point, z: F4, h: F4, u: [f64; 2]) -> [F4; 3] {
    let l = [h * u[0], h * u[1]]; let m = [F4::all(1.), l[0], l[1], l[0] * l[0], l[1] * l[1], l[0] * l[1]]; let vec = |side: f64| -> [S<3>; 4] { std::array::from_fn(|i| { let x = F4::all(b.q[i]) + if i < 2 { l[i] } else { F4::ZERO }; if i == 0 { S::line(x, 0.5 * side) } else { S::num(x) } }) };
    let (k, k2) = (vec(-1.), vec(1.)); let (mut z1, mut z2) = (dot(&k, &k), dot(&k2, &k2)); let (on, z0) = safe(z1.0[0]); z1.0[0] = z0; z2.0[0] = z0; let (ex, flat, va) = (value(&s.ex, &m), value(&s.flat, &m), value(&s.va, &m)); let trace = |w: &[[D<3>; 4]; 4]| w[0][0].add(w[1][1]).add(w[2][2]).add(w[3][3]);
    // f as series: x G^2
    let g = spinor(p.a, p.eta, z, z0); let g0 = D([S(std::array::from_fn(|i| g[0][i])), S(std::array::from_fn(|i| g[1][i]))]) as D<4>; let gg = g0.times(&g0).mul(&S::line(z0, 1.)); let f: J = [gg.0[0].0, gg.0[1].0]; let (f1, f2, f21) = (at(&f, &z1), at(&f, &z2), dd(&f, &z1, &z2));
    // k2-slash k-slash between the vertices: scalar part of gamma_i k2 k gamma_j
    let t = trace(&flat); let mut x = t.mul(&z1.add(dot(&k2, &k))); for i in 0..4 { for j in 0..4 { let mut c = k2[i].mul(&k[j]); c = c.sub(k[i].mul(&k2[j])); x.axpy(&flat[i][j], &c); } }
    let m1 = F4::all(-1.); let o = trace(&ex).times(&f1).plus(f2.times(&t), m1).plus(f21.times(&x), m1).add(trace(&va).times(&f2)); o.0[1].0.map(|v| v * on)
}
impl Table {
    /// [l]: orders P^0 and P^2 across l and along, d-tilde; there are no couplings in the loop. The table is for ψ, p.eta is eta_ψ.
    pub fn mass(&self, p: &Point, ls: &[f64], threads: usize) -> Vec<[[f64; 2]; 3]> {
        assert!(self.kind == Kind::Dirac); let fs = fours(p, &p.line(self.n, ls.iter().fold(0f64, |m, l| m.max(*l)))); let set = &self.near[0];
        let part = loops::quick::spread(set.len(), threads, |i| { let b = &set[i]; let mut o = vec![[[0.; 2]; 3]; ls.len()]; for f in &fs { let g = gather::<3>(p.full(), Kind::Dirac, b, f, &[F4::ZERO; 2]); let (is, w) = (f.s.inv(), f.wt * f.z * (crate::flow::G * b.wt)); let w2 = w * is * is; for (l, o) in ls.iter().zip(&mut o) { for (c, o) in o.iter_mut().enumerate() { for sign in [1., -1.] { if sign < 0. && !b.twin { continue; } let v = ends(b, &g, p, f.z, is * (l * sign), [L[c][0], L[c][1]]); o[0] += (w * v[0]).total(); o[1] += (w2 * v[2]).total(); } } } } o });
        (0..ls.len()).map(|n| std::array::from_fn(|c| std::array::from_fn(|k| part.iter().map(|x| x[n][c][k]).sum()))).collect()
    }
}
/// Source R phi ψ-bar ψ at ψ momenta ls from order P^2; flat - coefficients of the flat correction to the Yukawa in powers of l^2 (from four).
pub fn yukawa_wave(t: &Table, p: &Point, ls: &[f64], flat: &[f64], threads: usize) -> Vec<f64> {
    let y = |z: f64, d: usize| -> f64 { (d..flat.len()).map(|k| flat[k] * ((k - d + 1)..=k).map(|j| j as f64).product::<f64>() * z.powi((k - d) as i32)).sum() };
    ls.iter().zip(t.mass(p, ls, threads)).map(|(l, o)| { let z = l * l; (0.75 * o[0][1] + 0.25 * o[1][1] - 0.25 * y(z, 1) + 0.375 * z * y(z, 2) + z * z / 12. * y(z, 3)) / 6. }).collect()
}
