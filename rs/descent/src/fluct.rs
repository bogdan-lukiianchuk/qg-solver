//! Contribution of gravitons and ghosts to u of the fluctuation: the regulator depends only on the background, h is constant and traceless, the background is flat.
//! The Hessian at g = 1 + h is exact, so the vertices with three and four gravitons are its derivatives in h.
use crate::{engine::NB, flow::Const, num::{dot, PI}, tables::{dphi, phi}};
pub type M4 = [f64; 16];
pub fn mm(a: &M4, b: &M4) -> M4 { std::array::from_fn(|i| (0..4).map(|k| a[i / 4 * 4 + k] * b[4 * k + i % 4]).sum()) }
fn tr(a: &M4) -> f64 { a[0] + a[5] + a[10] + a[15] }
fn unit() -> M4 { std::array::from_fn(|i| (i % 5 == 0) as u8 as f64) }
/// Inverse matrix and determinant, Gauss - Jordan with pivoting.
pub fn inv<const N: usize>(a: &[[f64; N]; N]) -> ([[f64; N]; N], f64) {
    let (mut a, mut b, mut d) = (*a, [[0.; N]; N], 1.); for (i, r) in b.iter_mut().enumerate() { r[i] = 1.; }
    for k in 0..N { let p = (k..N).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap(); if p != k { a.swap(p, k); b.swap(p, k); d = -d; } let x = a[k][k]; d *= x; for j in 0..N { a[k][j] /= x; b[k][j] /= x; }
        for i in 0..N { if i != k { let f = a[i][k]; if f != 0. { for j in 0..N { a[i][j] -= f * a[k][j]; b[i][j] -= f * b[k][j]; } } } } }
    (b, d)
}
fn inv4(g: &M4) -> (M4, f64) { let a: [[f64; 4]; 4] = std::array::from_fn(|i| std::array::from_fn(|j| g[4 * i + j])); let (b, d) = inv(&a); (std::array::from_fn(|i| b[i / 4][i % 4]), d) }
/// Couplings in the loop: u, w and the functions C, D in the set, already with lam taken into account.
pub struct Cpl { pub u: f64, pub w: f64, pub c: [f64; NB], pub d: [f64; NB] }
impl Cpl {
    pub fn new(k: &Const, y: &[f64]) -> Cpl { let f = |at: usize, l: f64| -> [f64; NB] { let s: f64 = y[at..at + NB].iter().sum(); std::array::from_fn(|i| l * y[at + i] + if i == 0 { (1. - l) * s } else { 0. }) }; Cpl { u: y[0], w: y[1], c: f(2, k.lam[0]), d: f(2 + NB, k.lam[1]) } }
    /// Background denominators: spin 2 and scalar at tr h = 0; the second is the derivative in z.
    pub fn kap(&self, z: f64) -> ([f64; 2], [f64; 2]) { let (p, q) = (phi(z), dphi(z)); let (c, d, c1, d1) = (dot(&p, &self.c), dot(&p, &self.d), dot(&q, &self.c), dot(&q, &self.d));
        ([-self.u + self.w * z + d * z * z, -self.u - 0.5 * self.w * z - 1.5 * c * z * z], [self.w + 2. * d * z + d1 * z * z, -0.5 * self.w - 3. * c * z - 1.5 * c1 * z * z]) }
}
/// Six modes with tr h = 0, transverse to axis 0: five of spin 2 and the scalar.
pub fn modes() -> [M4; 6] {
    let mut o = [[0.; 16]; 6]; let s = 0.5f64.sqrt(); for (i, (a, b)) in [(1, 2), (1, 3), (2, 3)].iter().enumerate() { o[i][4 * a + b] = s; o[i][4 * b + a] = s; }
    o[3][5] = s; o[3][10] = -s; let r = (1f64 / 6.).sqrt(); o[4][5] = r; o[4][10] = r; o[4][15] = -2. * r; let t = 12f64.sqrt(); o[5] = [0.; 16]; o[5][0] = 3. / t; for i in 1..4 { o[5][5 * i] = -1. / t; } o
}
/// Twice the Hessian of the action u sqrt g + w-term + Ric D Ric, R C R on a flat metric g at momentum sqrt z along axis 0, between modes m. Indices are raised by the metric g.
pub fn hess(x: &Cpl, g: &M4, z: f64, m: &[M4; 6]) -> [[f64; 6]; 6] {
    let (gi, det) = inv4(g); let ze = z * gi[0]; let p = phi(ze); let (c, d) = (dot(&p, &x.c), dot(&p, &x.d)); let th: M4 = std::array::from_fn(|i| gi[i] - gi[i / 4 * 4] * gi[i % 4] / gi[0]);
    let a: [M4; 6] = std::array::from_fn(|i| mm(&gi, &m[i])); let b: [M4; 6] = std::array::from_fn(|i| mm(&th, &m[i])); let con = |a: &M4, b: &M4| (0..16).map(|i| a[i] * b[i / 4 + 4 * (i % 4)]).sum::<f64>();
    let (t2, s2, v) = (x.w * ze + d * ze * ze, -2. / 3. * x.w * ze - 2. * c * ze * ze, det.sqrt()); let mut o = [[0.; 6]; 6];
    for i in 0..6 { for j in 0..=i { let ss = tr(&b[i]) * tr(&b[j]); let k = v * (x.u * (0.5 * tr(&a[i]) * tr(&a[j]) - con(&a[i], &a[j])) + t2 * (con(&b[i], &b[j]) - ss / 3.) + s2 * ss); o[i][j] = k; o[j][i] = k; } } o
}
/// Three representatives of the nine traceless h relative to the momentum and their weights.
pub fn dirs() -> [(M4, f64); 3] { let mut o = [([0.; 16], 0.); 3]; let t = 12f64.sqrt(); o[0].0[0] = 3. / t; for i in 1..4 { o[0].0[5 * i] = -1. / t; } let s = 0.5f64.sqrt(); o[1].0[1] = s; o[1].0[4] = s; o[2].0[5] = s; o[2].0[10] = -s; o[0].1 = 1. / 9.; o[1].1 = 3. / 9.; o[2].1 = 5. / 9.; o }
/// First and second derivatives in eps at zero, fourth order.
fn der<const N: usize>(f: impl Fn(f64) -> [[f64; N]; N]) -> ([[f64; N]; N], [[f64; N]; N]) { let e = 0.01; let (a, b, c, d, o) = (f(e), f(-e), f(2. * e), f(-2. * e), f(0.)); (std::array::from_fn(|i| std::array::from_fn(|j| (8. * (a[i][j] - b[i][j]) - (c[i][j] - d[i][j])) / (12. * e))), std::array::from_fn(|i| std::array::from_fn(|j| (16. * (a[i][j] + b[i][j]) - (c[i][j] + d[i][j]) - 30. * o[i][j]) / (12. * e * e)))) }
/// Regulator P = z + a exp(-z^2): P and dP/dz.
fn reg(a: f64, z: f64) -> (f64, f64) { let e = a * (-z * z).exp(); (z + e, 1. - 2. * z * e) }
/// exp(e h) and the derivative of the exponential on the matrix x; series, e small.
fn expd(h: &M4, e: f64, x: &M4) -> (M4, M4) { let a: M4 = h.map(|v| v * e); let (mut g, mut d, mut p, mut q, mut f) = (unit(), [0.; 16], unit(), [0.; 16], 1.); for n in 1..9 { let (u, v, w) = (mm(&q, &a), mm(&p, x), mm(&p, &a)); q = std::array::from_fn(|i| u[i] + v[i]); p = w; f /= n as f64; for i in 0..16 { g[i] += f * p[i]; d[i] += f * q[i]; } } (g, d) }
/// Graviton vertices at g = exp h: Hessian in the exponent, det g = 1, so u sqrt g gives nothing.
fn hess_exp(x: &Cpl, h: &M4, e: f64, z: f64, m: &[M4; 6]) -> [[f64; 6]; 6] { let y = Cpl { u: 0., w: x.w, c: x.c, d: x.d }; let g = expd(h, e, &unit()).0; hess(&y, &g, z, &std::array::from_fn(|i| expd(h, e, &m[i]).1)) }
/// Ghost operator at g = exp h on three transverse components: q^b J^{-1}(L_c g)_ab. The longitudinal one does not depend on h (tr of the exponent = ln det g).
fn ghost_exp(h: &M4, e: f64, z: f64) -> [[f64; 3]; 3] {
    let g = expd(h, e, &unit()).0; let mut o = [[0.; 3]; 3];
    for c in 0..3 { let x: M4 = std::array::from_fn(|i| { let (a, b) = (i / 4, i % 4); z * ((a == 0) as u8 as f64 * g[4 * b + c + 1] + (b == 0) as u8 as f64 * g[4 * a + c + 1]) }); let mut y = x; for _ in 0..14 { let j = expd(h, e, &y).1; for i in 0..16 { y[i] += x[i] - j[i]; } } for a in 0..3 { o[a][c] = y[a + 1]; } } o
}
/// Contributions to S_U: gravitons (background spin 2, background scalar, fluctuation), ghosts (background, fluctuation), in units of S of the descent. Background: ghosts -8 and four longitudinal modes of the rigid gauge +4; these modes do not depend on constant h, because the gauge is written through the background.
/// ex - split g = exp h instead of 1 + h. The second is the response of the difference fluctuation - background to the coupling rates (w', C', D') in ln k.
pub fn parts(x: &Cpl, a: f64, n: usize, ex: bool) -> ([f64; 5], [f64; 1 + 2 * NB]) {
    let (m, hs, mut o, mut al) = (modes(), dirs(), [0.; 5], [0.; 1 + 2 * NB]); let top = 6.5;
    for i in 1..n { let z = top * i as f64 / n as f64; let q = top / n as f64 / 3. * z * if i % 2 == 1 { 4. } else { 2. }; let (p, pd) = reg(a, z); let ((kp, dp), (kz, dz)) = (x.kap(p), x.kap(z));
        let kd: [f64; 2] = std::array::from_fn(|j| 4. * (kp[j] - kz[j]) - 2. * z * (dp[j] * pd - dz[j])); let gd = 2. * (p - z) - 2. * z * (pd - 1.); o[0] += q * 5. * kd[0] / kp[0]; o[1] += q * kd[1] / kp[1]; o[3] -= q * 4. * gd / p;
        let mut t = [0.; 2];                                         // factors at the regulator rates of the two modes
        for (h, w) in &hs { let (v1, v2) = der(|e| if ex { hess_exp(x, h, e, z, &m) } else { hess(x, &std::array::from_fn(|i| unit()[i] + e * h[i]), z, &m) }); let k = |i: usize| kp[(i == 5) as usize];
            for i in 0..6 { t[(i == 5) as usize] -= 2. * q * w / k(i).powi(2) * (2. * (0..6).map(|j| v1[i][j] * v1[j][i] / k(j)).sum::<f64>() - v2[i][i]); }
            o[4] += if ex { let (v1, v2) = der(|e| ghost_exp(h, e, z)); 4. * q * w * gd / (p * p) * (0..3).map(|i| 2. * (0..3).map(|j| v1[i][j] * v1[j][i]).sum::<f64>() / p - v2[i][i]).sum::<f64>() } else { 8. * q * w * gd * z * z / p.powi(3) }; }
        o[2] += t[0] * kd[0] + t[1] * kd[1]; let (fp, fz) = (phi(p), phi(z)); let (r0, r2) = (t[1] - q / kp[1], t[0] - 5. * q / kp[0]);
        al[0] += (r2 - 0.5 * r0) * (p - z); for i in 0..NB { let f = fp[i] * p * p - fz[i] * z * z; al[1 + i] -= 1.5 * r0 * f; al[1 + NB + i] += r2 * f; } }
    (o, al)
}
/// Addition to u: (S_U of the fluctuation - S_U of the background)/128 pi^2, and its response to the coupling rates.
pub fn du(k: &Const, y: &[f64]) -> (f64, Vec<f64>) { let (o, mut r) = parts(&Cpl::new(k, y), k.g("REG")[0], 200, k.exp); let c = 1. / (128. * PI * PI); for (at, l) in [(1, k.lam[0]), (1 + NB, k.lam[1])] { let b0 = r[at]; for v in &mut r[at..at + NB] { *v = l * *v + (1. - l) * b0; } } ((o[2] + o[4] - o[0] - o[1] - o[3]) * c, r.iter().map(|x| x * c).collect()) }
/// Command fluct: --pts file of lines u w C D (number couplings), without it - the point FP_<--mat>.
pub fn run(k: &mut Const, a: &[String], opt: fn(&[String], &str, &str) -> String) {
    k.exp = opt(a, "--split", "1") == "e";
    let f = opt(a, "--pts", ""); let ys: Vec<Vec<f64>> = if f.is_empty() { vec![k.g(&format!("FP_{}", opt(a, "--mat", "p0"))).to_vec()] } else { std::fs::read_to_string(f).unwrap().lines().map(|l| { let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect(); let mut y = vec![0.; 2 + 2 * NB]; y[0] = v[0]; y[1] = v[1]; y[2] = v[2]; y[2 + NB] = v[3]; y }).collect() };
    println!("# u w C(0) D(0) | S_U: spin 2, scalar, fluctuation gravitons, ghosts, fluctuation ghosts | du");
    for y in &ys { let x = Cpl::new(k, y); let o = parts(&x, k.g("REG")[0], 400, k.exp).0; println!("{:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e}", y[0], y[1], x.c.iter().sum::<f64>(), x.d.iter().sum::<f64>(), o[0], o[1], o[2], o[3], o[4], du(k, y).0); }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn cpl() -> Cpl { let mut x = Cpl { u: -0.18, w: 0.3, c: [0.; NB], d: [0.; NB] }; x.c[0] = 0.4; x.c[2] = 0.1; x.d[0] = 0.05; x.d[1] = -0.02; x }
    fn metric() -> M4 { let h = [0.1, 0.05, -0.03, 0.02, 0.05, -0.08, 0.04, 0.01, -0.03, 0.04, 0.06, -0.02, 0.02, 0.01, -0.02, -0.12]; std::array::from_fn(|i| unit()[i] + h[i]) }
    /// Hessian against direct calculation: the second variation of sqrt(det g) by differences and the linearized Ricci tensor by indices, metric g arbitrary.
    #[test]
    fn hessian() {
        let (x, g, z, m) = (cpl(), metric(), 0.7f64, modes()); let (gi, det) = inv4(&g); let k = hess(&x, &g, z, &m); let q = [z.sqrt(), 0., 0., 0.]; let ze = z * gi[0]; let p = phi(ze); let (c, d) = (dot(&p, &x.c), dot(&p, &x.d));
        let ric = |h: &M4| -> M4 { let qu: [f64; 4] = std::array::from_fn(|a| (0..4).map(|b| gi[4 * a + b] * q[b]).sum()); let hq: [f64; 4] = std::array::from_fn(|a| (0..4).map(|b| h[4 * a + b] * qu[b]).sum()); let t = tr(&mm(&gi, h)); std::array::from_fn(|i| { let (a, b) = (i / 4, i % 4); 0.5 * (ze * h[i] + q[a] * q[b] * t - q[a] * hq[b] - q[b] * hq[a]) }) };
        let vol = |h: [f64; 16]| inv4(&h).1.sqrt(); let con = |a: &M4, b: &M4| tr(&mm(&mm(&gi, a), &mm(&gi, b)));
        for i in 0..6 { for j in 0..6 { let e = 1e-3; let s = |a: f64, b: f64| vol(std::array::from_fn(|l| g[l] + a * m[i][l] + b * m[j][l])); let d2 = (s(e, e) - s(e, -e) - s(-e, e) + s(-e, -e)) / (4. * e * e);
            let (a, b) = (ric(&m[i]), ric(&m[j])); let (ra, rb) = (tr(&mm(&gi, &a)), tr(&mm(&gi, &b))); let gb: M4 = std::array::from_fn(|l| b[l] - 0.5 * g[l] * rb);
            let y = 2. * x.u * d2 + det.sqrt() * (2. * x.w * con(&m[i], &gb) + 4. * d * con(&a, &b) - (2. * c + 4. * d / 3.) * ra * rb); assert!((y - k[i][j]).abs() < 1e-6, "{i} {j}: {y} {}", k[i][j]); } }
        let k = hess(&x, &unit(), z, &m); let (v, _) = x.kap(z); for i in 0..6 { for j in 0..6 { let y = if i != j { 0. } else { v[(i == 5) as usize] }; assert!((k[i][j] - y).abs() < 1e-12); } }
    }
    /// The same method for a matter scalar: S_U = -0.387403 and -0.535603 (two independent formulas).
    #[test]
    fn matter_scalar() { for (a, y) in [(1., -0.3874), (2., -0.5356)] { let n = 400; let mut s = 0.; for i in 1..n { let z = 6.5 * i as f64 / n as f64; let q = 6.5 / n as f64 / 3. * z * if i % 2 == 1 { 4. } else { 2. }; let (p, pd) = reg(a, z); let rd = 2. * (p - z) - 2. * z * (pd - 1.);
        for (h, w) in dirs() { let (v1, v2) = der(|e| { let (gi, d) = inv4(&std::array::from_fn(|i| unit()[i] + e * h[i])); [[d.sqrt() * z * gi[0]]] }); s -= 2. * q * w * rd / (p * p) * (2. * v1[0][0].powi(2) / p - v2[0][0]); } } assert!((s - y).abs() < 1e-4, "{a}: {s} {y}"); } }
    /// Derivative of the trace in finite h: the full matrix K(h) + R against the expansion, and convergence in the grid.
    #[test]
    fn trace_expansion() {
        let (x, m) = (cpl(), modes()); let (z, a) = (0.6, 2.); let (p, _) = reg(a, z); let (kp, kz) = (x.kap(p).0, x.kap(z).0);
        for (h, _) in dirs() { let l = |e: f64| { let mut k = hess(&x, &std::array::from_fn(|i| unit()[i] + e * h[i]), z, &m); for i in 0..6 { let s = (i == 5) as usize; k[i][i] += kp[s] - kz[s]; } let (b, _) = inv(&k); (0..6).map(|i| b[i][i] * (1. + i as f64)).sum::<f64>() };
            let e = 0.004; let num = (16. * (l(e) + l(-e)) - l(2. * e) - l(-2. * e) - 30. * l(0.)) / (12. * e * e); let (v1, v2) = der(|e| hess(&x, &std::array::from_fn(|i| unit()[i] + e * h[i]), z, &m)); let k = |i: usize| kp[(i == 5) as usize];
            let s: f64 = (0..6).map(|i| (1. + i as f64) / k(i).powi(2) * (2. * (0..6).map(|j| v1[i][j] * v1[j][i] / k(j)).sum::<f64>() - v2[i][i])).sum(); assert!((num - s).abs() < 1e-5 * (1. + s.abs()), "{num} {s}"); }
        for ex in [false, true] { let (u, v) = (parts(&x, a, 200, ex).0, parts(&x, a, 800, ex).0); for i in 0..5 { assert!((u[i] - v[i]).abs() < 1e-6 * (1. + v[i].abs()), "{i} {} {}", u[i], v[i]); } }
    }
    /// Scalar at g = exp h against the formula y/(16P) - y^2/(48P^2) under the derivative in the regulator; ghosts: the operator at e = 0 equals z.
    #[test]
    fn exponential() { for a in [1., 2.] { let n = 400; let (mut s, mut f) = (0., 0.); for i in 1..n { let z = 6.5 * i as f64 / n as f64; let q = 6.5 / n as f64 / 3. * z * if i % 2 == 1 { 4. } else { 2. }; let (p, pd) = reg(a, z); let rd = 2. * (p - z) - 2. * z * (pd - 1.); f -= 8. * q * rd * (-z / (16. * p * p) + z * z / (24. * p.powi(3)));
        for (h, w) in dirs() { let (v1, v2) = der(|e| { let (gi, d) = inv4(&expd(&h, e, &unit()).0); assert!((d - 1.).abs() < 1e-12); [[z * gi[0]]] }); s -= 2. * q * w * rd / (p * p) * (2. * v1[0][0].powi(2) / p - v2[0][0]); } } assert!((s - f).abs() < 1e-7, "{a}: {s} {f}"); }
        for (h, _) in dirs() { let g = ghost_exp(&h, 0., 0.7); for i in 0..3 { for j in 0..3 { assert!((g[i][j] - if i == j { 0.7 } else { 0. }).abs() < 1e-13); } } let x = metric(); let (e, t) = (0.02, 1e-4); let f = |t: f64| { let y: M4 = std::array::from_fn(|i| e * h[i] + t * x[i]); expd(&y, 1., &unit()).0 }; let (a, b) = (f(t), f(-t)); let d = expd(&h, e, &x).1; for i in 0..16 { assert!(((a[i] - b[i]) / (2. * t) - d[i]).abs() < 1e-7); } } }
    /// Response to coupling rates by a difference: S_U are linear in the regulator, and its rate in w', C', D'.
    #[test]
    fn response() { let x = cpl(); let (_, al) = parts(&x, 2., 400, false); let n = 400; let m = modes(); let mut s = [0.; 3]; for i in 1..n { let z = 6.5 * i as f64 / n as f64; let q = 6.5 / n as f64 / 3. * z * if i % 2 == 1 { 4. } else { 2. }; let p = reg(2., z).0; let kp = x.kap(p).0; let r = [[p - z, -0.5 * (p - z)], [0., -1.5 * (p * p - z * z)], [p * p - z * z, 0.]];
        for (s, r) in s.iter_mut().zip(&r) { *s -= q * (5. * r[0] / kp[0] + r[1] / kp[1]); } for (h, w) in dirs() { let e = 0.004; let l = |e: f64| { let mut k = hess(&x, &std::array::from_fn(|i| unit()[i] + e * h[i]), z, &m); let kz = x.kap(z).0; for i in 0..6 { let s = (i == 5) as usize; k[i][i] += kp[s] - kz[s]; } let b = inv(&k).0; r.map(|r| (0..6).map(|i| b[i][i] * r[(i == 5) as usize]).sum::<f64>()) }; let v = [l(e), l(-e), l(2. * e), l(-2. * e), l(0.)]; for j in 0..3 { s[j] -= 2. * q * w * (16. * (v[0][j] + v[1][j]) - v[2][j] - v[3][j] - 30. * v[4][j]) / (12. * e * e); } } }
        for (a, b) in s.iter().zip([al[0], al[1], al[1 + NB]]) { assert!((a - b).abs() < 1e-4 * (1. + a.abs()), "{a} {b}"); } }
}
