//! Source of four fields at finite external momenta: symmetric point p_i^2 = P^2, p_i p_j = -P^2/3, fields a a b b.
//! 1PI loops with two gravitons: 2 vertices hh(XX), 2 h dX + hh(XX), 4 h dX. All i from derivatives are collected into signs, the numbers are real.
use super::*;
type M4 = [[f64; 4]; 4];
type M6 = [[f64; 6]; 6];
/// Six graviton modes at momentum k: 5 of spin 2 and the scalar, <h h> = sum G b b.
fn modes(k: &[f64; 4]) -> [M4; 6] {
    let z: f64 = k.iter().map(|x| x * x).sum(); let r = z.sqrt(); let n = k.map(|x| x / r); let ax = (0..4).max_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs())).unwrap(); let mut t = [[0.; 4]; 3]; // reflection of axis ax into n: the other axes are an orthonormal triple
    let s = if n[ax] > 0. { 1. } else { -1. }; let mut v = n; v[ax] += s; let c = 1. / (1. + n[ax].abs()); for (a, i) in (0..4).filter(|i| *i != ax).enumerate() { for j in 0..4 { t[a][j] = (i == j) as i32 as f64 - c * v[i] * v[j]; } }
    let sym = |a: &[f64; 4], b: &[f64; 4], x: f64| -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| x * (a[i] * b[j] + a[j] * b[i]))) }; let add = |a: M4, b: M4| -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])) }; let r2 = 0.5f64.sqrt(); let s6 = 6f64.sqrt().recip(); let q = (4f64 / 3.).sqrt(); let mut sc = sym(&n, &n, 0.5 * q); for i in 0..4 { sc[i][i] -= 0.25 * q; }
    [sym(&t[0], &t[1], r2), sym(&t[0], &t[2], r2), sym(&t[1], &t[2], r2), add(sym(&t[0], &t[0], 0.5 * r2), sym(&t[1], &t[1], -0.5 * r2)), add(add(sym(&t[0], &t[0], 0.5 * s6), sym(&t[1], &t[1], 0.5 * s6)), sym(&t[2], &t[2], -s6)), sc]
}
fn outer(a: &[f64; 4], b: &[f64; 4]) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| a[i] * b[j])) }
fn wedge(p: &[f64; 4], e: &[f64; 4]) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| p[i] * e[j] - p[j] * e[i])) }
fn sub(a: &[f64; 4], b: &[f64; 4], s: f64) -> [f64; 4] { std::array::from_fn(|i| a[i] + s * b[i]) }
/// External fields: momenta and for photons F = p ^ e (without i); scalars - None.
#[derive(Clone)]
pub struct Ext { pub p: [[f64; 4]; 4], pub f: Option<[M4; 4]> }
pub fn symmetric(p: f64, e: Option<[[f64; 4]; 4]>) -> Ext { let s = p / 3f64.sqrt(); let q = [[s, s, s, 0.], [s, -s, -s, 0.], [-s, s, -s, 0.], [-s, -s, s, 0.]]; Ext { p: q, f: e.map(|e| std::array::from_fn(|i| wedge(&q[i], &e[i]))) } }
/// Modes b contracted with the field momentum km: b km.
fn along(b: &[M4; 6], km: &[f64; 4]) -> [[f64; 4]; 6] { std::array::from_fn(|a| std::array::from_fn(|i| b[a][i][0] * km[0] + b[a][i][1] * km[1] + b[a][i][2] * km[2] + b[a][i][3] * km[3])) }
/// a b, with t - a b^T.
fn mm(a: &M4, b: &M4) -> M4 { let mut c = [[0.; 4]; 4]; for i in 0..4 { for k in 0..4 { let x = a[i][k]; for j in 0..4 { c[i][j] += x * b[k][j]; } } } c }
fn tr(a: &M4) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| a[j][i])) }
impl Ext {
    /// h(k) -> field -> h(k + p_i + p_j): -(vertex i)(vertex j) G_m without G_m; b0, b1 - modes at the ends, k0, k1 - the same contracted with the field momentum km. [out][in]
    fn pass(&self, i: usize, j: usize, b0: &[M4; 6], b1: &[M4; 6], k0: &[[f64; 4]; 6], k1: &[[f64; 4]; 6], km: &[f64; 4]) -> M6 {
        let legs = |b: &[M4; 6], kb: &[[f64; 4]; 6], i: usize| -> [[f64; 4]; 6] { match &self.f { None => std::array::from_fn(|a| [(0..4).map(|m| kb[a][m] * self.p[i][m]).sum(), 0., 0., 0.]),
            Some(f) => { let f = &f[i]; let fk: [f64; 4] = std::array::from_fn(|m| (0..4).map(|n| f[m][n] * km[n]).sum()); std::array::from_fn(|a| { let mut o = [0.; 4]; for m in 0..4 { let (x, y) = (kb[a][m], fk[m]); for l in 0..4 { o[l] += x * f[m][l] - y * b[a][m][l]; } } o }) } } };
        let (u, v) = (legs(b0, k0, i), legs(b1, k1, j)); std::array::from_fn(|a| std::array::from_fn(|b| -(v[a][0] * u[b][0] + v[a][1] * u[b][1] + v[a][2] * u[b][2] + v[a][3] * u[b][3])))
    }
    /// The sum f_i f_j^T + f_j f_i^T (for scalars p_i p_j + p_j p_i) does not depend on the integration point.
    fn pair(&self, i: usize, j: usize) -> M4 { let a = match &self.f { None => outer(&self.p[i], &self.p[j]), Some(f) => mm(&f[i], &tr(&f[j])) }; let t = tr(&a); std::array::from_fn(|m| std::array::from_fn(|n| a[m][n] + t[m][n])) }
    /// Vertex h h with legs i, j: -b1 (b0 FF)/2 - b1 (f_i b0 f_j^T), ff - from pair, fj - f_j^T.
    fn seagull(&self, i: usize, ff: &M4, fj: &Option<M4>, b0: &[M4; 6], b1: &[M4; 6]) -> M6 {
        let w: [M4; 6] = std::array::from_fn(|b| { let mut w = mm(&b0[b], ff); if let (Some(f), Some(fj)) = (&self.f, fj) { let x = mm(&mm(&f[i], &b0[b]), fj); for m in 0..4 { for n in 0..4 { w[m][n] += 2. * x[m][n]; } } } w });
        std::array::from_fn(|a| std::array::from_fn(|b| { let mut s = [0.; 4]; for m in 0..4 { for n in 0..4 { s[n] += b1[a][m][n] * w[b][m][n]; } } -0.5 * (s[0] + s[1] + s[2] + s[3]) }))
    }
    /// Multilinear part (d phi)^4 and F^4 at unit couplings (i^4 = 1): photons - f1..f4, scalars - g1, g2, for fields a a b b.
    pub fn tree(&self) -> Vec<f64> {
        let dot = |a: &M4, b: &M4| a.iter().flatten().zip(b.iter().flatten()).map(|(x, y)| x * y).sum::<f64>(); let dual = |f: &M4| { let mut r = [[0.; 4]; 4]; for (m, n, a, b) in [(0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2), (2, 3, 0, 1), (3, 1, 0, 2), (1, 2, 0, 3)] { r[m][n] = f[a][b]; r[n][m] = -f[a][b]; } r };
        match &self.f { None => { let d = |i: usize, j: usize| (0..4).map(|m| self.p[i][m] * self.p[j][m]).sum::<f64>(); vec![d(0, 1) * d(2, 3), d(0, 2) * d(1, 3) + d(0, 3) * d(1, 2)] }
            Some(f) => { let g: [M4; 4] = std::array::from_fn(|i| dual(&f[i])); let s = |h: &[M4; 4]| (dot(&f[0], &h[1]) * dot(&f[2], &h[3]), 0.5 * (dot(&f[0], &h[2]) * dot(&f[1], &h[3]) + dot(&f[0], &h[3]) * dot(&f[1], &h[2]))); let ((a, b), (c, d)) = (s(f), s(&g)); vec![a, b, d, c] } }
    }
}
/// Points k and weights d^4k/(2 pi)^4: n segments in |k| up to 2.7, nt nodes in angles.
fn quad4(n: usize, nt: usize) -> Vec<([f64; 4], f64)> {
    let gl: Vec<(f64, f64)> = grid(1).into_iter().map(|(z, w)| (z.sqrt() / 1.35 - 1., w * 16. * PI * PI / (2. * z.powf(1.5)) / 1.35)).collect(); assert_eq!(gl.len(), 16); let mut s3 = vec![]; let m = 2 * nt;
    for a in 1..=nt { let t = PI * a as f64 / (nt + 1) as f64; for (c, w) in &gl { let s = (1. - c * c).sqrt(); for j in 0..m { let f = 2. * PI * (j as f64 + 0.25) / m as f64; s3.push(([t.sin() * s * f.cos(), t.sin() * s * f.sin(), t.sin() * c, t.cos()], t.sin().powi(2) * w)); } } } let tot: f64 = s3.iter().map(|x| x.1).sum();
    grid(n).into_iter().flat_map(|(z, w)| { let q = z.sqrt(); s3.iter().map(move |(v, u)| (v.map(|x| x * q), w * u / tot)).collect::<Vec<_>>() }).collect()
}
/// Source rate for each configuration; th threads. The propagator rate lives at |k| < 2.7, so the term with it is taken with the origin at its momentum:
/// otherwise at P > 1 the angle grid does not see the narrow region. Traversing the loop in the reverse direction swaps gravitons and fields inside a pair, three terms with factor 2 remain. All configurations use the same momenta.
pub fn source(p: &Point, ex: &[Ext], n: usize, nt: usize, th: usize) -> Vec<f64> {
    let ps = ex[0].p; let pm = ps[0].iter().map(|x| x * x).sum::<f64>().sqrt(); let pts = quad4(n, nt); let vec = ex[0].f.is_some(); let eta = p.eta; let zm = (2.7 + 3. * pm).powi(2); // table of branches in |q|, so as not to compute functions at every point
    let nn = 6000; let h = zm.sqrt() / nn as f64; let tab: Vec<[[f64; 2]; 3]> = (0..=nn + 3).map(|i| { let z = ((i as f64).max(1e-3) * h).powi(2); let l = p.legs(z); let m = if vec { l.a } else { l.p }; [[l.t[0], l.t[1]], [l.s[0], l.s[1]], [m[0] / z, (m[1] + m[2] * eta[0] + m[4] * eta[2]) / z]] }).collect();
    let at = |z: f64| -> [[f64; 2]; 3] { let x = z.sqrt() / h; let i = (x as usize).clamp(1, nn - 1) - 1; let t = x - i as f64 - 1.; let w = [-t * (t - 1.) * (t - 2.) / 6., (t * t - 1.) * (t - 2.) / 2., -t * (t + 1.) * (t - 2.) / 2., t * (t * t - 1.) / 6.]; std::array::from_fn(|a| std::array::from_fn(|b| (0..4).map(|j| w[j] * tab[i + j][a][b]).sum())) };
    let cst: Vec<_> = ex.iter().map(|x| (x.pair(0, 1), x.pair(2, 3), x.f.as_ref().map(|f| tr(&f[1])), x.f.as_ref().map(|f| tr(&f[3])))).collect();
    let one = |part: usize, k: &[f64; 4], o: &mut [f64], wt: f64| { // part: rate at graviton q, at field q + p0, at field q - p3
        let q = &match part { 0 => *k, 1 => sub(k, &ps[0], -1.), _ => sub(k, &ps[3], 1.) }; let nrm = |k: &[f64; 4]| k.iter().map(|x| x * x).sum::<f64>(); let g0 = at(nrm(q)); let b0 = modes(q);
        let kp = sub(&sub(q, &ps[0], 1.), &ps[1], 1.); let g2 = at(nrm(&kp)); let b2 = modes(&kp); let km: [[f64; 4]; 4] = [sub(q, &ps[0], 1.), sub(q, &ps[1], 1.), sub(q, &ps[2], -1.), sub(q, &ps[3], -1.)]; let gm: [[f64; 2]; 4] = std::array::from_fn(|i| at(nrm(&km[i]))[2]);
        let k0: [[[f64; 4]; 6]; 4] = std::array::from_fn(|i| along(&b0, &km[i])); let k2: [[[f64; 4]; 6]; 4] = std::array::from_fn(|i| along(&b2, &km[i])); let br = |i: usize| (i >= 5) as usize; // mode branch: 0 - spin 2, 1 - scalar
        let d: [[f64; 6]; 6] = std::array::from_fn(|i| std::array::from_fn(|j| { g2[br(i)][0] * g0[br(j)][(part == 0) as usize] }));
        // branches: h(q) -(0,1)-> h(q + p0 + p1) -(2,3)-> h(q); order of legs inside a pair - the field with momentum q + p0 or q + p1; for the second pair q - p3 or q - p2. The substitution q -> -q - .. gives the second orientation
        for ((x, c), o) in ex.iter().zip(&cst).zip(o) { let (a0, a1) = (x.pass(0, 1, &b0, &b2, &k0[0], &k2[0], &km[0]), x.pass(1, 0, &b0, &b2, &k0[1], &k2[1], &km[1])); let (c0, c1) = (x.pass(2, 3, &b2, &b0, &k2[3], &k0[3], &km[3]), x.pass(3, 2, &b2, &b0, &k2[2], &k0[2], &km[2])); let (sa, sc) = (x.seagull(0, &c.0, &c.2, &b0, &b2), x.seagull(2, &c.1, &c.3, &b2, &b0));
            // -1/4 sum(ordered pairs) = -1/2 s s; +1/2 sum = u s + s w; -1/8 .. = -1/2 u w; together -1/2 (sa - u)(sc - w)
            let mut s = 0.; for i in 0..6 { for j in 0..6 { let (u, w) = (sa[i][j] - gm[0][0] * a0[i][j] - gm[1][0] * a1[i][j], sc[j][i] - gm[3][0] * c0[j][i] - gm[2][0] * c1[j][i]); s += d[i][j] * match part { 0 => u * w, 1 => -gm[0][1] * a0[i][j] * w, _ => -gm[3][1] * c0[j][i] * u }; } } *o -= wt * s; }
    };
    let parts: Vec<Vec<f64>> = std::thread::scope(|s| { let h: Vec<_> = (0..th).map(|k| { let (pts, one) = (&pts, &one); s.spawn(move || { let mut o = vec![0.; ex.len()]; for part in 0..3 { for (q, w) in pts.iter().skip(k).step_by(th) { one(part, q, &mut o, *w); } } o }) }).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() });
    (0..ex.len()).map(|i| parts.iter().map(|p| p[i]).sum()).collect()
}
/// Sources f1..f4 (least squares over random polarizations, k of them) and the scalar combination at |p| = pp; the second number is the relative remainder of the fit (share of other structures).
pub fn photons(p: &Point, pp: f64, k: usize, n: usize, nt: usize, th: usize) -> ([f64; 4], f64) {
    let mut s = 12345u64; let mut r = || { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (s >> 33) as f64 / (1u64 << 31) as f64 * 2. - 1. }; let ex: Vec<Ext> = (0..k).map(|_| symmetric(pp, Some(std::array::from_fn(|_| std::array::from_fn(|_| r()))))).collect(); let v = source(p, &ex, n, nt, th); let t: Vec<Vec<f64>> = ex.iter().map(|e| e.tree()).collect();
    let a: Vec<Vec<f64>> = (0..4).map(|i| (0..4).map(|j| t.iter().map(|t| t[i] * t[j]).sum()).collect()).collect(); let b: Vec<f64> = (0..4).map(|i| t.iter().zip(&v).map(|(t, v)| t[i] * v).sum()).collect(); let x = roots::solve(a, &b).unwrap(); let e: f64 = t.iter().zip(&v).map(|(t, v)| (v - (0..4).map(|i| t[i] * x[i]).sum::<f64>()).powi(2)).sum(); ([x[0], x[1], x[2], x[3]], (e / v.iter().map(|x| x * x).sum::<f64>()).sqrt())
}
/// Scalars at the symmetric point: the amplitude divided by the tree one at g1 = g2 = 1; at p -> 0 this is (A_g1 + 2 A_g2)/3.
pub fn scalars(p: &Point, pp: f64, n: usize, nt: usize, th: usize) -> f64 { let e = symmetric(pp, None); let t: f64 = e.tree().iter().sum(); source(p, &[e], n, nt, th)[0] / t }
