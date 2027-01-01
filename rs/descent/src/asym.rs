//! Flow of C(p^2) at p >> k in leading order: dC/dln k = - A C^2/Delta, Delta = D + w/z - u/z^2, z = p^2/k^2.
//! Diagram: vertex C(p) R1[phi] h_ab Box h'_ab, soft graviton h in the loop with the regulator, hard h' of spin 2. Independent of the engine and its kernels.
use crate::{engine::NB, num::PI, tables::{dphi, phi}};

/// A function of the set and its derivative.
fn fun(c: &[f64], z: f64) -> (f64, f64) { let (f, d) = (phi(z), dphi(z)); ((0..NB).map(|i| c[i] * f[i]).sum(), (0..NB).map(|i| c[i] * d[i]).sum()) }
/// Soft mode: kappa = 2K = a u + b w z + c F(z) z^2, weight in the trace is the fraction of its traceless part. Gauge: d^b h_ab = (1 + b)/4 d_a h.
/// (u, w, F, weight) for spin 2 and the scalar.
pub fn modes(b: f64) -> [[f64; 4]; 2] { let m = scalar(b); [[-1., 1., 1., 5.], [m.u, m.w, m.f, m.o]] }
struct Mode { u: f64, w: f64, f: f64, o: f64 }
fn scalar(b: f64) -> Mode {                                      // h_ab = n (nn X + (1 - nn) Y/sqrt 3), X - q (X + sqrt 3 Y) = 0
    let q = (1. + b) / 4.; let s3 = 3f64.sqrt();
    let (x, y) = (s3 * q, 1. - q);       // b -> infinity: tr h = 0; at b = -999 w and f are larger than the limiting ones by 0.6 %
    let n = x * x + y * y; let y2 = y * y / n; let tr2 = (x + s3 * y).powi(2) / n;
   
    Mode { u: tr2 / 2. - 1., w: -2. * y2, f: -6. * y2, o: 1. - tr2 / 4. }          // sqrt g: U (h^2/8 - hh/4); R1 = p^2 sqrt 3 Y
}
/// Scalar mode: coefficients of u, w z and C z^2.
pub fn scalar_mode(b: f64) -> [f64; 3] { let m = scalar(b); [m.u, m.w, m.f] }
/// Its weight in the trace.
pub fn weight(b: f64) -> f64 { scalar(b).o }
/// Contributions of spin 2 and the scalar to A. y - (w', C', D') in ln k at constant z.
pub fn parts(reg: &[f64], b: f64, u: f64, w: f64, c: &[f64], d: &[f64], y: Option<(f64, &[f64], &[f64])>) -> [f64; 2] {
    assert!(reg[1] == 2. && reg.len() == 2, "regulator z + a e^(-z^2)");
    let (a, zero) = (reg[0], vec![0.; NB]);
    let (wd, cd, dd) = y.unwrap_or((0., &zero, &zero));
    let md = [(Mode { u: -1., w: 1., f: 1., o: 5. }, d, dd), (scalar(b), c, cd)];
    let (n, top) = (4000, 7.); let h = top / n as f64;           // the whole integrand factor ~ e^(-z^2)
    let mut s = [0.; 2];
    for i in 0..=n {
        let z = h * i as f64; let q = h / 3. * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. };
        let e = a * (-z * z).exp(); let (p, pp) = (z + e, 1. - 2. * z * e);
        for (s, (m, f, fd)) in s.iter_mut().zip(&md) {
            let (fz, gz) = fun(f, z); let (fp, gp) = fun(f, p);
            let r = m.w * w * (p - z) + m.f * (fp * p * p - fz * z * z);
            let rp = m.w * w * (pp - 1.) + m.f * ((2. * fp * p + gp * p * p) * pp - 2. * fz * z - gz * z * z);
            let rd = m.w * wd * (p - z) + m.f * (fun(fd, p).0 * p * p - fun(fd, z).0 * z * z);
            let k = m.u * u + m.w * w * p + m.f * fp * p * p;
            *s += q * z * (4. * r - 2. * z * rp + rd) / (k * k) * m.o;
        }
    }
    s.map(|x| x * 20. / 9. / (16. * PI * PI))
}
/// eps: near zero the equation for D has the form (z + eps) D' = F. D stands between Ric tensors, and the Laplacian on a constant tensor T gives |omega_a T|^2 - the mean square of the connection; the scalar (C) does not have it.
/// The Casimir of a traceless tensor is 8, eps = -int z^2 dz (4 r - 2 z r')/(16 pi^2) (5/3 /kappa_T^2 + 1/12 /kappa_S^2), r = kappa(P) - kappa(z), regulator z + a e^(-z^2). Derived at tr h = 0. The sign is not fixed: on solutions kappa decreases near zero (w < 0), so r < 0 and eps > 0.
/// The second number is the derivatives in (u, w, C_j, D_j): all quantities under the integral are linear in them.
pub fn shift(a: f64, b: f64, u: f64, w: f64, c: &[f64], d: &[f64]) -> (f64, Vec<f64>) {
    assert!(b.abs() > 100., "eps is derived for the gauge tr h = 0"); let md = [(Mode { u: -1., w: 1., f: 1., o: 5. / 3. }, d, 2 + NB), (Mode { o: 1. / 12., ..scalar(b) }, c, 2)]; let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(x, y)| x * y).sum::<f64>();
    let (n, top) = (1000, 6.); let h = top / n as f64; let (mut s, mut g) = (0., vec![0.; 2 + 2 * NB]); let norm = -1. / (16. * PI * PI);
    for i in 1..=n {
        let z = h * i as f64; let q = norm * z * z * h / 3. * if i == n { 1. } else if i % 2 == 1 { 4. } else { 2. }; let e = a * (-z * z).exp(); let (p, pp) = (z + e, 1. - 2. * z * e); let (fz, gz, fp, gp) = (phi(z), dphi(z), phi(p), dphi(p));
        let k: [f64; NB] = std::array::from_fn(|j| fp[j] * p * p); let v: [f64; NB] = std::array::from_fn(|j| 4. * (k[j] - fz[j] * z * z) - 2. * z * ((2. * fp[j] * p + gp[j] * p * p) * pp - 2. * fz[j] * z - gz[j] * z * z)); let vw = 4. * (p - z) - 2. * z * (pp - 1.);   // kappa(P) and 4 r - 2 z r' of a set function and of the term with w
        for (m, f, at) in &md { let x = m.u * u + m.w * w * p + m.f * dot(&k, f); let y = m.w * w * vw + m.f * dot(&v, f); let (a, b) = (q * m.o / (x * x), -2. * q * m.o * y / (x * x * x)); s += a * y; g[0] += b * m.u; g[1] += m.w * (a * vw + b * p); for j in 0..NB { g[at + j] += m.f * (a * v[j] + b * k[j]); } }
    }
    (s, g)
}
/// A = A0 + alpha y at coupling derivatives y = (w', C', D'): A0 and alpha.
pub fn split(reg: &[f64], b: f64, u: f64, w: f64, c: &[f64], d: &[f64]) -> (f64, Vec<f64>) {
    let a = reg[0]; let md = [(Mode { u: -1., w: 1., f: 1., o: 5. }, d, 1 + NB), (scalar(b), c, 1)];
    let (n, top) = (1000, 6.); let h = top / n as f64; let (mut s, mut al) = (0., vec![0.; 1 + 2 * NB]); let g = 20. / 9. / (16. * PI * PI);
    for i in 0..=n {
        let z = h * i as f64; let q = g * h / 3. * z * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. };
        let e = a * (-z * z).exp(); let (p, pp) = (z + e, 1. - 2. * z * e); let (fz, dz, fp, dp) = (phi(z), dphi(z), phi(p), dphi(p));
        for (m, f, at) in &md {
            let v = |x: &[f64; NB]| (0..NB).map(|i| f[i] * x[i]).sum::<f64>(); let (vz, gz, vp, gp) = (v(&fz), v(&dz), v(&fp), v(&dp));
            let k = m.u * u + m.w * w * p + m.f * vp * p * p; let q = q * m.o / (k * k);
            s += q * (4. * (m.w * w * (p - z) + m.f * (vp * p * p - vz * z * z)) - 2. * z * (m.w * w * (pp - 1.) + m.f * ((2. * vp * p + gp * p * p) * pp - 2. * vz * z - gz * z * z)));
            al[0] += q * m.w * (p - z); for i in 0..NB { al[at + i] += q * m.f * (fp[i] * p * p - fz[i] * z * z); }
        }
    }
    (s, al)
}
/// Delta(p^2) - inverse spin 2 propagator divided by p^4.
pub fn delta(u: f64, w: f64, d: &[f64], z: f64) -> f64 { fun(d, z).0 + w / z - u / (z * z) }
pub fn at(c: &[f64], z: f64) -> f64 { fun(c, z).0 }

#[cfg(test)]
mod tests {
    use super::*;
    /// Large mass U: kappa = U for both modes, r = w a e^(-z^2) for spin 2 and -1/2 of the same for the scalar, the integral is taken exactly.
    #[test]
    fn shift_heavy() { let zero = vec![0.; NB]; for a in [1., 2.] { let (u, w) = (-1e6, -0.3); let e = shift(a, -1e15, u, w, &zero, &zero).0; let want = -w * a * 2.5 * PI.sqrt() / (16. * PI * PI * u * u) * (5. / 3. - 1. / 24.); assert!((e / want - 1.).abs() < 1e-5, "{e} {want}"); } }
    #[test]
    fn shift_slope() {
        let c: Vec<f64> = (0..NB).map(|i| if i == 0 { 0.2 } else { -1e-3 / i as f64 }).collect(); let d: Vec<f64> = (0..NB).map(|i| if i == 0 { 0.02 } else { 5e-4 / i as f64 }).collect(); let mut x = vec![-0.06, -0.002]; x.extend(&c); x.extend(&d); let f = |x: &[f64]| shift(1., -999., x[0], x[1], &x[2..2 + NB], &x[2 + NB..]).0; let g = shift(1., -999., x[0], x[1], &c, &d).1;
        let mut worst = 0f64; for i in 0..x.len() { let h = 1e-5; let mut v = |t: f64| { let q = x[i]; x[i] += t; let r = f(&x); x[i] = q; r }; let n = (8. * (v(h) - v(-h)) - v(2. * h) + v(-2. * h)) / (12. * h); worst = worst.max((n - g[i]).abs() / (1e-3 + g[i].abs())); } assert!(worst < 1e-6, "{worst:e}"); println!("largest discrepancy {worst:e}");
    }
    /// Gauges: tr h = 0 - mode (nn - 1/4), b = -1 - transverse mode theta. Numbers from paper.
    #[test]
    fn gauges() {
        let t = |b, e: [f64; 4]| { let m = scalar(b); for (x, y) in [m.u, m.w, m.f, m.o].iter().zip(e) { assert!((x - y).abs() < 1e-12, "{b}: {x} {y}"); } };
        t(-1e15, [-1., -0.5, -1.5, 1.]); t(-999., [1.5 / 249501. - 1., -125500.5 / 249501., -376501.5 / 249501., 1. - 0.75 / 249501.]); t(-1., [0.5, -2., -6., 0.25]);
    }
    /// The expansion in coupling derivatives agrees with the direct calculation.
    #[cfg(not(feature = "nodal"))]
    #[test]
    fn linear_in_rates() { let c = [0.3, 0.1, -0.1, 0.05, 0.02, 0.1, 0., 0.03, 0.]; let d = [0.02, 0.01, 0., -0.01, 0.005, 0., 0.01, 0., 0.]; let y = [0.1, -0.2, 0.3, 0.1, 0., 0.2, 0.1, -0.1, 0.05, 0.1, 0.03, -0.02, 0.01, 0., 0.02, 0.01, 0., 0.01, 0.];
        for b in [-999., -1.] { let (a0, al) = split(&[2., 2.], b, -0.17, 0.1, &c, &d); let p: f64 = parts(&[2., 2.], b, -0.17, 0.1, &c, &d, Some((y[0], &y[1..10], &y[10..]))).iter().sum(); let q = a0 + al.iter().zip(y).map(|(a, y)| a * y).sum::<f64>(); assert!((p - q).abs() < 1e-7 * p.abs().max(1.), "{p} {q}"); } }
    /// GR, u = 0, C = D = 0: A w does not depend on w, and the scalar differs by the factor o/(5 m.w).
    #[test]
    fn einstein() {
        let z = vec![0.; NB]; let a = |b, w| parts(&[1., 2.], b, 0., w, &z, &z, None);
        let (x, y) = (a(-1e15, 1.), a(-1e15, 7.));
        assert!((x[0] - 7. * y[0]).abs() < 1e-12); assert!((x[1] / x[0] - 1. / (5. * -0.5)).abs() < 1e-12);
        assert!((a(-1., 1.)[1] / x[0] - 0.25 / (5. * -2.)).abs() < 1e-12);
    }
}
