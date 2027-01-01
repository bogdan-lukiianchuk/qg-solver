use super::*;
/// Integral with the Litim regulator at eta = 0: P = 1 at z < 1; G_T = k, G_R = r k. For d = z^2 G_psi' the rate contains delta(z - 1).
fn litim(kinds: &str, k: f64, r: f64) -> f64 {
    let mut s = 0.; let (mut one, mut del) = (1., 0.); // values at the point z = 1 and the factor at delta
    for c in kinds.chars() { one *= match c { 'T' => k, 'R' | 'S' => r * k, 'd' => { del = 1.; 1. } _ => 1. }; }
    for (q, w) in grid(1).into_iter().map(|(z, _)| z.sqrt() / 2.7).zip(grid(1).into_iter().map(|(z, w)| w * 16. * PI * PI / (2.7 * z.powf(1.5) * 2.))) { let z = q * q; let mut p: Rate = [1., 0., 0., 0., 0.]; let mut m = 1.;
        for c in kinds.chars() { let u = |v: f64, d: f64| [v, d, 0., 0., 0.]; match c { 'z' => m *= z, 'i' => m /= z, _ => p = mul(p, match c { 'T' => u(k, -2. * k), 'R' | 'S' => u(r * k, -2. * r * k), 'P' | 'A' => u(z, -2. * z), 'f' => u(q, -q), 'd' => u(-0.5 * q, 0.5 * q), _ => panic!() }) } }
        s += w * 2. * q * z * m * p[1]; }
    (s + del * one) / (16. * PI * PI)
}
fn lit(t: &[Term], k: f64, r: f64, n: [f64; 3]) -> Flow { let tb: Table = kinds(t).map(|x| { let v = litim(&x, k, r); (x, [v, 0., 0., 0.]) }).collect(); Flow::new(t, &tb, n) }
fn near(x: f64, y: f64) { assert!((x - y).abs() < 1e-7 * (1. + y.abs()), "{x} {y}"); }

/// 2107.03839 (O(N) scalars, linear form, beta = 0): formulas betas_O(N)_g1, _g2 and etas at Lambda = 0, spin 2 and trace separately; the couplings of the paper equal N g_i.
#[test]
fn scalars() {
    let t = terms(include_str!("../data/lin.txt")); let g = 0.37; let k = 32. * PI * g;
    for n in [1., 4., 7.] { let (a, b) = (lit(&t, k, 0., [n, 0., 0.]), lit(&t, k, -1. / 6., [n, 0., 0.])); let (x, y) = (a.quad([0.; 3], 0.), b.quad([0.; 3], 0.)); let g2 = g * g;
        near(x.a[0], -640. / 27. * g2); near(x.a[1], 1280. / 27. * g2); near(y.a[0] - x.a[0], 8. / 27. * g2); near(y.a[1] - x.a[1], 8. / 27. * g2);
        for (i, j, tt, tr) in [(0, 0, -20. / 9., 1. / 3.), (0, 1, -10. / 9., 1. / 6.), (1, 0, -5. / 9., 1. / 12.), (1, 1, -25. / 9., 5. / 12.)] { near(x.b[i][j], if i == j { 4. } else { 0. } + tt * g / PI); near(y.b[i][j] - x.b[i][j], tr * g / PI); }
        let u = 192. * PI * PI; for (i, j, k, v) in [(0, 0, 0, 6. * n + 7.), (0, 1, 1, n + 15.), (0, 0, 1, 3. * n + 17.), (1, 0, 0, 1.), (1, 1, 1, n + 21.), (1, 0, 1, 5.)] { near(x.c[i][j][k], v / u); }
        near(-b.z0[0][0], g / (9. * PI)); near(-b.z1[0][0][0], (2. * n + 1.) / (96. * PI * PI)); near(-b.z1[0][1][0], (n + 5.) / (96. * PI * PI)); }
}
/// 1702.07724 (one photon, beta = 1), pieces without eta_A: 8 g^2, -5 g w/(2 pi), 19 w^2/(24 pi^2); eta_A = -g/(2 pi); w = f1 + f2.
#[test]
fn photon() {
    let t = terms(include_str!("../data/lin1.txt")); let g = 0.21; let f = lit(&t, 32. * PI * g, -6., [0., 1., 0.]); let q = f.quad([0.; 3], 0.);
    near(q.a[2] + q.a[3], 8. * g * g); near(q.b[2][2] + q.b[3][2], 4. - 2.5 * g / PI); near(q.c[2][2][2] + q.c[3][2][2], 19. / (24. * PI * PI)); near(-f.z0[2][0], -g / (2. * PI)); near(-f.z1[2][2][0], 1. / (3. * PI * PI)); // the paper has -w/(3 pi^2); the plus sign follows from the positivity of the second variation of (F^2)^2 and from direct::potential, for the scalars in 2107.03839 it is also plus
}
/// 1705.02342 (scalar and Dirac, spin 2): 17/(84 pi^2) chi^2 + 80/9 g^2 - 179/(144 pi) g chi at s1 = 2 chi_1; 1104.5366: current coupling at N_w = 2 N_f.
#[test]
fn fermions() {
    let t = terms(include_str!("../data/lin.txt")); let g = 0.6; let k = 32. * PI * g; let q = lit(&t, k, 0., [1., 0., 2.]).quad([0.; 3], 0.); println!("chi1: source {} (80/9), linear {} (-179/144), quadratic {} (17/84)", q.a[8] / 2. / g / g, (q.b[8][8] - 4.) * PI / g, 2. * q.c[8][8][8] * PI * PI);
    near(q.c[8][8][8], 17. / (168. * PI * PI)); near(q.a[8], 160. / 9. * g * g); near(q.b[8][8], 4. - 179. / 144. * g / PI);
    let tb: Table = FOUR.iter().map(|x| (x.to_string(), [litim(x, k, 0.), 0., 0., 0.])).collect(); let f = Four::new(&tb, [0.; 3], 6.); near(f.a, 0.625 * g * g); near(f.c, -5. * 5. / (40. * PI * PI)); near(f.y, 8. * 5. / (80. * PI * PI));
}
/// eta from these same loops against the eta of the points (a different program).
#[test]
fn etas() { let t = ours(); for p in points() { let tb = table(kinds(&t), &nodes(|z| p.legs(z), 24)); let e = Flow::new(&t, &tb, SM).eta(&[0.; N], p.eta); for (x, y) in e.iter().zip(p.eta) { assert!((x - y).abs() < 2e-4, "{} {e:?} {:?}", p.name, p.eta); } } }
/// Matter rates: difference in k against formulas; grid.
#[test]
fn rates() {
    let ps = points(); let p = &ps[3]; for z in [0.05f64, 0.7, 1.9] { let e = [0.3, 0.2, -1.1]; let l = p.legs(z); let h = 1e-4f64;
        // dimensional regulator: P(q^2; k, Z) = q^2 + Z-ratio a k^2 exp(-q^4/k^4); G_psi^-1 = q (1 + Z (sqrt(P/z) - 1))
        let v = |k: f64, x: f64| { let q2 = x; let k2 = k * k; let pp = q2 / k2; let r = p.a * (-pp * pp).exp(); let b = |i: usize| q2 / (q2 + k.powf(-e[i]) * k2 * r); let y = ((pp + r) / pp).sqrt() - 1.; [b(0), b(2), 1. / (q2 * (1. + k.powf(-e[1]) * y))] };
        let d = |i: usize| (v(h.exp(), z)[i] - v((-h).exp(), z)[i]) / (2. * h); let tot = |r: Rate| r[1] + r[2] * e[0] + r[3] * e[1] + r[4] * e[2]; assert!((tot(l.p) - d(0)).abs() < 1e-6); assert!((tot(l.a) - d(1)).abs() < 1e-6); assert!((tot(l.f) - z * d(2)).abs() < 1e-6);
        let g = |k: f64| (v(k, z + h)[2] - v(k, z - h)[2]) / (2. * h); assert!((l.d[0] - z * z * g(1.)).abs() < 1e-5); assert!((tot(l.d) - z * z * (g(h.exp()) - g((-h).exp())) / (2. * h)).abs() < 1e-4, "{} {}", tot(l.d), z * z * (g(h.exp()) - g((-h).exp())) / (2. * h)); }
    let t = ours(); let (a, b) = (table(kinds(&t), &nodes(|z| p.legs(z), 24)), table(kinds(&t), &nodes(|z| p.legs(z), 48))); for (k, x) in &a { for i in 0..4 { assert!((x[i] - b[k][i]).abs() < 1e-8 * (1. + x[i].abs()), "{k}"); } }
}
/// Homotopy: a random system with n = 4 - all roots in place, the real ones are the same as with a different start.
#[test]
fn homotopy() {
    let mut s = 7u64; let mut r = || { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (s >> 33) as f64 / (1u64 << 31) as f64 * 2. - 1. }; let mut q = roots::Quad::new(4); let x0 = [0.3, -1.2, 0.7, 2.1];
    for i in 0..4 { for j in 0..4 { q.b[i][j] = r(); for k in 0..4 { q.add(i, j, k, r()); } } let (f, _) = q.at(&x0, 0.); q.a[i] = -f[i]; }
    let (a, b) = (q.all(1, 2), q.all(5, 2)); assert_eq!((a.finite, a.inf, a.lost), (16, 0, 0)); assert_eq!(a.real.len(), b.real.len()); assert!(a.real.iter().any(|x| x.iter().zip(x0).all(|(x, y)| (x - y).abs() < 1e-9))); for x in &a.real { assert!(q.at(x, 1.).0.iter().all(|x| x.abs() < 1e-9)); }
}

/// Direct calculation without expansions from derive.rs: Lagrangian with exp(-h) as a number, Hessian - finite differences, loop - ln det at finite background.
mod direct {
    use super::*;
    type M = [[f64; 4]; 4];
    const Z4: M = [[0.; 4]; 4];
    fn mm(a: &M, b: &M) -> M { let mut c = Z4; for i in 0..4 { for j in 0..4 { c[i][j] = (0..4).map(|k| a[i][k] * b[k][j]).sum(); } } c }
    fn exp(h: &M, s: f64) -> M { let mut r = Z4; let mut t = Z4; for i in 0..4 { r[i][i] = 1.; t[i][i] = 1.; } for n in 1..14 { t = mm(&t, h); for i in 0..4 { for j in 0..4 { t[i][j] *= s / n as f64; r[i][j] += t[i][j]; } } } r }
    fn dual(f: &M) -> M { let mut r = Z4; for (m, n, a, b) in [(0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2), (2, 3, 0, 1), (3, 1, 0, 2), (1, 2, 0, 3)] { r[m][n] = f[a][b]; r[n][m] = -f[a][b]; } r }
    pub const NS: usize = 2; pub const NV: usize = 2; pub const NN: usize = 10 + 4 * NS + 6 * NV;
    const PR: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    fn hb() -> Vec<M> { let mut o = vec![]; for i in 0..4 { for j in i..4 { let mut b = Z4; if i == j { b[i][i] = 1.; } else { b[i][j] = 0.5f64.sqrt(); b[j][i] = b[i][j]; } o.push(b); } } o }
    struct Fields { gi: M, e: M, x: [[f64; 4]; NS], f: [M; NV] }
    fn fields(y: &[f64], x0: &[[f64; 4]; NS], f0: &[M; NV]) -> Fields { let mut h = Z4; for (b, y) in hb().iter().zip(y) { for i in 0..4 { for j in 0..4 { h[i][j] += b[i][j] * y; } } } let mut x = *x0; let mut f = *f0;
        for a in 0..NS { for m in 0..4 { x[a][m] += y[10 + 4 * a + m]; } } for b in 0..NV { for (k, (m, n)) in PR.iter().enumerate() { let v = y[10 + 4 * NS + 6 * b + k]; f[b][*m][*n] += v; f[b][*n][*m] -= v; } } Fields { gi: exp(&h, -1.), e: exp(&h, -0.5), x, f } }
    fn tensors(u: &Fields) -> (M, M, [[f64; NS]; NS], [[f64; NV]; NV], [[f64; NV]; NV]) { // X X, F g^-1 F^T, scalars, F F, F F~
        let mut xx = Z4; for m in 0..4 { for n in 0..4 { xx[m][n] = (0..NS).map(|a| u.x[a][m] * u.x[a][n]).sum(); } } let mut ff = Z4; let (mut fab, mut fd) = ([[0.; NV]; NV], [[0.; NV]; NV]); let up: Vec<M> = u.f.iter().map(|f| mm(&mm(&u.gi, f), &u.gi)).collect();
        for a in 0..NV { for m in 0..4 { for n in 0..4 { for r in 0..4 { for s in 0..4 { ff[m][n] += u.f[a][m][r] * u.gi[r][s] * u.f[a][n][s]; } } } } for b in 0..NV { let d = dual(&u.f[b]); for m in 0..4 { for n in 0..4 { fab[a][b] += up[a][m][n] * u.f[b][m][n]; fd[a][b] += u.f[a][m][n] * d[m][n]; } } } }
        let mut s = [[0.; NS]; NS]; for a in 0..NS { for b in 0..NS { for m in 0..4 { for n in 0..4 { s[a][b] += u.x[a][m] * u.gi[m][n] * u.x[b][n]; } } } } (xx, ff, s, fab, fd) }
    fn lag(y: &[f64], x0: &[[f64; 4]; NS], f0: &[M; NV], g: &[f64; N]) -> f64 { let u = fields(y, x0, f0); let (xx, ff, s, fab, fd) = tensors(&u); let tr = |m: &[[f64; 2]; 2]| m[0][0] + m[1][1]; let sq = |m: &[[f64; 2]; 2]| m.iter().flatten().map(|x| x * x).sum::<f64>(); let t = mm(&mm(&u.gi, &ff), &u.gi); let m1: f64 = (0..4).map(|i| (0..4).map(|j| t[i][j] * xx[i][j]).sum::<f64>()).sum();
        0.5 * tr(&s) + 0.25 * tr(&fab) + g[0] / 8. * tr(&s).powi(2) + g[1] / 4. * sq(&s) + g[2] / 8. * tr(&fab).powi(2) + g[3] / 8. * sq(&fab) + g[4] / 8. * sq(&fd) + g[5] / 8. * tr(&fd).powi(2) + g[6] / 2. * m1 + g[7] / 4. * tr(&s) * tr(&fab) }
    fn emat(y: &[f64], x0: &[[f64; 4]; NS], f0: &[M; NV], g: &[f64; N]) -> M { let u = fields(y, x0, f0); let (xx, ff, s, fab, _) = tensors(&u); let mut k = Z4; for i in 0..4 { k[i][i] = 1. + g[9] * (s[0][0] + s[1][1]) + g[11] * (fab[0][0] + fab[1][1]); for j in 0..4 { for n in 0..4 { k[i][j] += (g[8] * xx[i][n] + g[10] * ff[i][n]) * u.gi[n][j]; } } } mm(&u.e, &k) }
    /// Second differences of fourth-order accuracy; f returns K numbers.
    fn hess<const K: usize>(f: &dyn Fn(&[f64]) -> [f64; K]) -> (Vec<[f64; K]>, Vec<Vec<[f64; K]>>) { let h = 0.01; let ev = |i: usize, a: f64, j: usize, b: f64| { let mut y = vec![0.; NN]; y[i] += a * h; y[j] += b * h; f(&y) }; let z = f(&vec![0.; NN]); let mut g = vec![[0.; K]; NN]; let mut o = vec![vec![[0.; K]; NN]; NN];
        for i in 0..NN { let v: Vec<[f64; K]> = [-2., -1., 1., 2.].iter().map(|a| ev(i, *a, i, 0.)).collect(); for k in 0..K { g[i][k] = (v[0][k] - 8. * v[1][k] + 8. * v[2][k] - v[3][k]) / (12. * h); o[i][i][k] = (-v[0][k] + 16. * v[1][k] - 30. * z[k] + 16. * v[2][k] - v[3][k]) / (12. * h * h); }
            for j in 0..i { let c = |a: f64| -> [f64; K] { let (p, q, r, s) = (ev(i, a, j, a), ev(i, -a, j, -a), ev(i, a, j, -a), ev(i, -a, j, a)); std::array::from_fn(|k| (p[k] + q[k] - r[k] - s[k]) / (4. * a * a * h * h)) }; let (c1, c2) = (c(1.), c(2.)); for k in 0..K { o[i][j][k] = (4. * c1[k] - c2[k]) / 3.; o[j][i][k] = o[i][j][k]; } } } (g, o) }
    const RR: usize = 10 + NS + 4 * NV; // h, chi, A
    fn basis(q: &[f64; 4]) -> Vec<[f64; NN]> { let mut o = vec![[0.; NN]; RR]; for i in 0..10 { o[i][i] = 1.; } for a in 0..NS { for m in 0..4 { o[10 + a][10 + 4 * a + m] = q[m]; } } for b in 0..NV { for l in 0..4 { for (k, (m, n)) in PR.iter().enumerate() { o[10 + NS + 4 * b + l][10 + 4 * NS + 6 * b + k] = q[*m] * (*n == l) as i32 as f64 - q[*n] * (*m == l) as i32 as f64; } } } o }
    fn prop(q: &[f64; 4], l: &Legs) -> Vec<Vec<f64>> { let z: f64 = q.iter().map(|x| x * x).sum(); let th = |m: usize, n: usize| (m == n) as i32 as f64 - q[m] * q[n] / z; let sv = |m: usize, n: usize| q[m] * q[n] / z - 0.25 * (m == n) as i32 as f64; let b = hb(); let mut d = vec![vec![0.; RR]; RR];
        for i in 0..10 { for j in 0..10 { for m in 0..4 { for n in 0..4 { if b[i][m][n] == 0. { continue; } for r in 0..4 { for s in 0..4 { d[i][j] += b[i][m][n] * b[j][r][s] * (l.t[0] * (0.5 * (th(m, r) * th(n, s) + th(m, s) * th(n, r)) - th(m, n) * th(r, s) / 3.) + l.s[0] * 4. / 3. * sv(m, n) * sv(r, s)); } } } } } }
        for a in 0..NS { d[10 + a][10 + a] = l.p[0] / z; } for b in 0..NV { for i in 0..4 { for j in 0..4 { d[10 + NS + 4 * b + i][10 + NS + 4 * b + j] = l.a[0] / z * th(i, j); } } } d }
    fn dirs(n: usize) -> Vec<([f64; 4], f64)> { let m = 2 * n; let gl: Vec<(f64, f64)> = grid(1).into_iter().map(|(z, w)| (z.sqrt() / 1.35 - 1., w * 16. * PI * PI / (2. * z.powf(1.5)) / 1.35)).collect(); let mut o = vec![]; for k in 1..=n { let a = PI * k as f64 / (n + 1) as f64; for (c, w) in &gl { let t = (1. - c * c).sqrt(); for j in 0..m { let f = 2. * PI * (j as f64 + 0.3) / m as f64; o.push(([a.sin() * t * f.cos(), a.sin() * t * f.sin(), a.sin() * c, a.cos()], a.sin().powi(2) * w)); } } } let s: f64 = o.iter().map(|x| x.1).sum(); o.into_iter().filter(|x| x.0[3] > -1e-9).map(|(q, w)| (q, w / s * if q[3] > 1e-9 { 2. } else { 1. })).collect() }
    fn lndet(mut a: Vec<Vec<f64>>) -> f64 { let n = a.len(); let mut s = 0.; for k in 0..n { let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap(); a.swap(p, k); s += a[k][k].abs().ln(); for i in k + 1..n { let f = a[i][k] / a[k][k]; for j in k..n { a[i][j] -= f * a[k][j]; } } } s }
    fn setup() -> ([[f64; 4]; NS], [M; NV], [f64; N]) { let x = [[1., 0.4, -0.7, 0.2], [0.3, -0.9, 0.5, 0.6]]; let f = [[0.5, -0.3, 0.8, 0.1, 0.4, -0.6], [-0.2, 0.7, 0.3, 0.9, -0.5, 0.2]].map(|v: [f64; 6]| { let mut m = Z4; for ((a, b), v) in PR.iter().zip(v) { m[*a][*b] = v; m[*b][*a] = -v; } m }); (x, f, [40., -25., 30., -50., 20., 35., -45., 28., 33., -21., 17., 26.]) }
    fn scale(x: &[[f64; 4]; NS], f: &[M; NV], e: f64) -> ([[f64; 4]; NS], [M; NV]) { (x.map(|r| r.map(|v| v * e)), f.map(|m| m.map(|r| r.map(|v| v * e)))) }
    /// Coefficients of e^2, e^4 of an even function from the values at e = h, 2h, 3h, 4h, 5h.
    fn even(h: f64, v: &[f64]) -> (f64, f64) { let a: Vec<Vec<f64>> = (1..=v.len()).map(|i| (1..=v.len()).map(|k| (i as f64).powi(2 * k as i32)).collect()).collect(); let c = roots::solve(a, v).unwrap(); (c[0] / h / h, c[1] / h.powi(4)) }
    fn value(k: &str, l: &Legs) -> f64 { k.chars().map(|c| l.kind(c)[0]).product() }
    #[test]
    fn potential() {
        let (x, f, g) = setup(); let ps = points(); let l = ps[3].legs(0.8); let r = 0.8f64.sqrt(); let h = 0.003; let ds = dirs(8); let zero = scale(&x, &f, 0.); let h0 = hess(&|y| [lag(y, &zero.0, &zero.1, &g)]).1;
        let hs: Vec<_> = (1..=5).map(|i| { let (x, f) = scale(&x, &f, h * i as f64); let mut a = hess(&|y| [lag(y, &x, &f, &g)]).1; for i in 0..NN { for j in 0..NN { a[i][j][0] -= h0[i][j][0]; } } a }).collect();
        let mut v = vec![0.; 5]; for (n, w) in &ds { let q = n.map(|x| x * r); let b = basis(&q); let d = prop(&q, &l);
            for (v, a) in v.iter_mut().zip(&hs) { let ab: Vec<Vec<f64>> = (0..RR).map(|j| (0..NN).map(|m| (0..NN).map(|k| a[m][k][0] * b[j][k]).sum()).collect()).collect(); let u: Vec<Vec<f64>> = (0..RR).map(|i| (0..RR).map(|j| (0..NN).map(|m| b[i][m] * ab[j][m]).sum()).collect()).collect();
                let m = (0..RR).map(|i| (0..RR).map(|j| (i == j) as i32 as f64 + (0..RR).map(|k| d[i][k] * u[k][j]).sum::<f64>()).collect()).collect(); *v += 0.5 * w * lndet(m); } }
        let (c2, c4) = even(h, &v); let (_, _, s, fab, fd) = tensors(&fields(&vec![0.; NN], &x, &f)); let tr = |m: &[[f64; 2]; 2]| m[0][0] + m[1][1]; let sq = |m: &[[f64; 2]; 2]| m.iter().flatten().map(|x| x * x).sum::<f64>(); let unit = |i: usize| { let mut u = [0.; N]; u[i] = 1.; lag(&vec![0.; NN], &x, &f, &u) - 0.5 * tr(&s) - 0.25 * tr(&fab) }; let _ = (sq(&s), &fd);
        let (mut p2, mut p4) = (0., 0.); for t in ours() { let m = t.c[0] + 2. * t.c[1] + 2. * t.c[2]; let y = m * value(&t.kinds, &l) * t.g.iter().map(|j| g[*j]).product::<f64>(); match t.out { 0..=7 => p4 += y * unit(t.out), 12 => p2 += y * 0.5 * tr(&s), 14 => p2 += y * 0.25 * tr(&fab), _ => () } }
        println!("order 2: {c2} {p2}; order 4: {c4} {p4}"); assert!((c2 / p2 - 1.).abs() < 1e-6); assert!((c4 / p4 - 1.).abs() < 1e-4);
    }
    // 4x4 complex as 8x8 real
    type G = Vec<Vec<f64>>;
    fn cplx(f: impl Fn(usize, usize) -> (f64, f64)) -> G { let mut m = vec![vec![0.; 8]; 8]; for i in 0..4 { for j in 0..4 { let (r, s) = f(i, j); m[i][j] = r; m[i + 4][j + 4] = r; m[i + 4][j] = s; m[i][j + 4] = -s; } } m }
    fn gammas() -> [G; 4] { let s = [[[(0., 0.), (1., 0.)], [(1., 0.), (0., 0.)]], [[(0., 0.), (0., -1.)], [(0., 1.), (0., 0.)]], [[(1., 0.), (0., 0.)], [(0., 0.), (-1., 0.)]]]; std::array::from_fn(|k| cplx(|i, j| { let (a, b, p, q) = (i / 2, j / 2, i % 2, j % 2); if a == b { return (0., 0.); } if k == 3 { return ((p == q) as i32 as f64, 0.); } let (r, m) = s[k][p][q]; if a == 0 { (m, -r) } else { (-m, r) } })) }
    fn gm(a: &G, b: &G) -> G { let mut c = vec![vec![0.; 8]; 8]; for i in 0..8 { for k in 0..8 { if a[i][k] != 0. { for j in 0..8 { c[i][j] += a[i][k] * b[k][j]; } } } } c }
    fn slash(g: &[G; 4], v: &[f64; 4], s: f64) -> G { (0..8).map(|i| (0..8).map(|j| s * (0..4).map(|m| g[m][i][j] * v[m]).sum::<f64>()).collect()).collect() } // without the factor i
    /// Weyl (Dirac) self-energy at momentum p in the background: full boson propagator and full fermion one, derivative in p numerically.
    #[test]
    fn fermion() {
        let (x, f, g) = setup(); let ps = points(); let pt = &ps[3]; let z = 0.8f64; let l = pt.legs(z); let r = z.sqrt(); let h = 0.003; let ds = dirs(8); let gam = gammas(); let dp = 2e-3; let zero = scale(&x, &f, 0.); let h0 = hess(&|y| [lag(y, &zero.0, &zero.1, &g)]).1; let flat = |m: M| -> [f64; 16] { std::array::from_fn(|k| m[k / 4][k % 4]) };
        let mut out = vec![vec![0.; 16]; 4];
        for (ie, out) in out.iter_mut().enumerate() { let (x, f) = scale(&x, &f, h * (ie + 1) as f64); let a = hess(&|y| [lag(y, &x, &f, &g)]).1; let e0 = emat(&vec![0.; NN], &x, &f, &g); let (e1, e2) = hess(&|y| flat(emat(y, &x, &f, &g)));
            for (n, w) in ds.iter() { let q = n.map(|x| x * r); let b = basis(&q); let d = prop(&q, &l); let low = |f: &dyn Fn(usize, usize) -> f64| -> Vec<Vec<f64>> { let t: Vec<Vec<f64>> = (0..RR).map(|j| (0..NN).map(|m| (0..NN).filter(|k| b[j][*k] != 0.).map(|k| f(m, k) * b[j][k]).sum()).collect()).collect(); (0..RR).map(|i| (0..RR).map(|j| (0..NN).filter(|m| b[i][*m] != 0.).map(|m| b[i][m] * t[j][m]).sum()).collect()).collect() };
                let u = low(&|m, k| a[m][k][0] - h0[m][k][0]); let m: Vec<Vec<f64>> = (0..RR).map(|i| (0..RR).map(|j| (i == j) as i32 as f64 + (0..RR).map(|k| d[i][k] * u[k][j]).sum::<f64>()).collect()).collect(); let full: Vec<Vec<f64>> = (0..RR).map(|j| roots::solve(m.clone(), &(0..RR).map(|i| d[i][j]).collect::<Vec<_>>()).unwrap()).collect(); // columns
                for k in 0..16 { let t = low(&|i, j| e2[i][j][k]); out[k] += 0.5 * w * (0..RR).map(|i| (0..RR).map(|j| full[j][i] * t[i][j]).sum::<f64>()).sum::<f64>(); }
                let v1: Vec<[f64; 16]> = (0..RR).map(|i| std::array::from_fn(|k| (0..NN).filter(|m| b[i][*m] != 0.).map(|m| b[i][m] * e1[m][k]).sum())).collect();
                for mu in 0..4 { for sg in [-1., 1.] { let mut p = [0.; 4]; p[mu] = sg * dp; let k: [f64; 4] = std::array::from_fn(|i| p[i] + q[i]); let kb: [f64; 4] = std::array::from_fn(|i| p[i] + 0.5 * q[i]); let k2: f64 = k.iter().map(|x| x * x).sum(); let u = 1. / pt.legs(k2).f[0]; // i k-slash u + i g (E - 1) k; the factor i is taken out: S = -i (..)^-1
                    let kv: [f64; 4] = std::array::from_fn(|a| u * k[a] + (0..4).map(|m| (e0[a][m] - (a == m) as i32 as f64) * k[m]).sum::<f64>()); let kn: f64 = kv.iter().map(|x| x * x).sum(); let s = slash(&gam, &kv, 1. / kn);
                    let vs: Vec<G> = v1.iter().map(|e| slash(&gam, &std::array::from_fn(|a| (0..4).map(|m| e[4 * a + m] * kb[m]).sum()), 1.)).collect(); let mut sum = vec![vec![0.; 8]; 8];
                    for i in 0..RR { let mut wi = vec![vec![0.; 8]; 8]; for j in 0..RR { let c = full[j][i]; if c != 0. { for r in 0..8 { for t in 0..8 { wi[r][t] += c * vs[j][r][t]; } } } } let t = gm(&gm(&vs[i], &s), &wi); for r in 0..8 { for c in 0..8 { sum[r][c] += t[r][c]; } } }
                    // -(i V)(-i S)(i V) = -i V S V; in units of i gamma_a S_am p_m: -1
                    for a in 0..4 { let t = gm(&gam[a], &sum); out[4 * a + mu] -= w * sg / (2. * dp) * (0..4).map(|i| t[i][i]).sum::<f64>() / 4.; } } }
            } }
        let (xx, ff, s, fab, _) = tensors(&fields(&vec![0.; NN], &x, &f)); let mut pr = [0.; 16]; let mut zp = 0.;
        for t in ours() { let y = (t.c[0] + 2. * t.c[1] + 2. * t.c[2]) * value(&t.kinds, &l) * t.g.iter().map(|j| g[*j]).product::<f64>(); if t.out == 13 { zp += y; } for a in 0..4 { for m in 0..4 { let d = (a == m) as i32 as f64; pr[4 * a + m] += y * match t.out { 8 => xx[a][m], 9 => d * (s[0][0] + s[1][1]), 10 => ff[a][m], 11 => d * (fab[0][0] + fab[1][1]), _ => 0. }; } } }
        // order 0 is separated off by four background values: v = c0 + c2 e^2 + c4 e^4 + c6 e^6
        let big = pr.iter().fold(0f64, |s, x| s.max(x.abs())); let mut err = 0f64; for k in 0..16 { let a: Vec<Vec<f64>> = (1..=4).map(|i| (0..4).map(|j| (i as f64).powi(2 * j)).collect()).collect(); let c = roots::solve(a, &out.iter().map(|o| o[k]).collect::<Vec<_>>()).unwrap(); if k % 5 == 0 { assert!((c[0] / zp - 1.).abs() < 1e-4, "{} {zp}", c[0]); } err = err.max((c[1] / h / h - pr[k]).abs() / big); } println!("largest {big:.4}, discrepancy {err:.1e}"); assert!(err < 1e-3);
    }
}
/// Field function against the expansion: orders Y and Y^2 at f1 and one type of background; for F F~ = 0 and one vector, (F^2)^2 gets f1 + f2, at b = a F F~ = F^2 f3 + f4 are added.
#[test]
fn field() {
    let t = ours(); let ps = points(); let p = &ps[3]; let tb = table(kinds(&t), &nodes(|z| p.legs(z), 24)); let fl = Flow::new(&t, &tb, SM); let at = |v: &[f64; 4]| v[0] + (0..3).map(|i| v[i + 1] * p.eta[i]).sum::<f64>(); let q = fl.quad([p.eta[0], p.eta[1], p.eta[2]], 0.);
    for kap in [0., 1.] { let f = field::Field::new(p, kap, 24, 16, 12.); let g = 0.35; let v = f.flow(&[2. * g], 2, 1e-3); let d = |i: usize| if i < 4 { 1. } else { kap }; // (F F~)^2 = kap^2 .. (F^2)^2 at kap = 0, 1
        let v1 = at(&fl.z0[2]) + at(&fl.z1[2][2]) * g; let v2: f64 = (2..6).map(|i| 2. * d(i) * (q.a[i] + (q.b[i][2] - if i == 2 { 4. + 2. * p.eta[2] } else { 0. }) * g + q.c[i][2][2] * g * g)).sum(); println!("{kap}: {v:?} {v1} {v2}"); assert!((v[0] / v1 - 1.).abs() < 1e-6 && (v[1] / v2 - 1.).abs() < 1e-5); }
}
/// Source at small external momentum - towards the values at p = 0 from the coefficient table (a different derivation of the vertices); multilinear part of L4.
#[test]
fn momentum() {
    let t = ours(); let ps = points(); let p = &ps[3]; let tb = table(kinds(&t), &nodes(|z| p.legs(z), 24)); let q = Flow::new(&t, &tb, SM).quad(p.eta, 0.); let c = std::time::Instant::now(); let (f, r) = amp::photons(p, 0.03, 8, 2, 8, 2); println!("{f:.4?} residual {r:.1e} vs {:.4?}", &q.a[2..6]); let s = amp::scalars(p, 0.03, 2, 8, 2); let s0 = (q.a[0] + 2. * q.a[1]) / 3.; println!("{s} {s0}  {:.1} s", c.elapsed().as_secs_f64());
    for (x, y) in f.iter().zip(&q.a[2..6]) { assert!((x - y).abs() < 0.02 * 71.6, "{x} {y}"); } assert!((s / s0 - 1.).abs() < 0.02 && r < 0.02);
}
/// Convergence of the source with the grid at large momenta: previously the origin stood at the momentum of one graviton, and the working grid at p = 3.5 gave the wrong sign.
#[test]
fn far() { let ps = points(); for (p, tol) in [(1., 3e-3), (2., 2e-3), (3.5, 1e-3)] { let (a, b) = (amp::scalars(&ps[3], p, 2, 8, 2), amp::scalars(&ps[3], p, 3, 12, 2)); println!("{p}: {a} {b}"); assert!((a / b - 1.).abs() < tol); } }
/// Momentum functions: at constant source and eta the solution with constant couplings must also solve the system for the functions.
#[test]
fn functions() {
    let t = ours(); let ps = points(); let p = &ps[3]; let tb = table(kinds(&t), &nodes(|z| p.legs(z), 6)); let q = Flow::new(&t, &tb, SM).quad(p.eta, 1.);
    for (ix, leg, f) in [(vec![0, 1], 0, 1.), (vec![2, 3, 4, 5], 2, 0.01)] { let s = q.sub(&ix).scaled(f); let m = func::Mesh::new(7, 3.); let g = func::system(p, &t, &ix, leg, &m, &vec![s.a.clone(); 7], &|_| 1., SM); let r = s.all(1, 2).real; assert!(!r.is_empty());
        for x in r { let y: Vec<f64> = x.iter().flat_map(|x| vec![*x; 7]).collect(); let v = g.at(&y, 1.).0; let big = 1. + x.iter().map(|x| x.abs()).sum::<f64>(); assert!(v.iter().all(|v| v.abs() < 1e-6 * big * big), "{v:?}"); if leg == 0 { let fl = Flow::new(&t, &tb, SM); let mut h = [0.; N]; h[0] = x[0]; h[1] = x[1]; let d = fl.eta(&h, p.eta)[0] - fl.eta(&[0.; N], p.eta)[0]; assert!((func::shift(p, &t, &ix, 0, &m, &y, SM) - d).abs() < 1e-6 * (1. + d.abs())); } } }
}
/// 2112.09772, the Ngaugebetas equations (O(N_V) photons, beta = 1, Lambda = 0) in full: f1 = w_A/N, f2 = w_AB/N, f3 = v_AB/N, f4 = v_A/N, eta_A inside. At the same time, the sign of eta_A from the couplings (35/24 = 19/24 + 16/24).
#[test]
fn photons() {
    let t = terms(include_str!("../data/lin1.txt")); let g = 0.31;
    for n in [1., 2., 12.] { let f = lit(&t, 32. * PI * g, -6., [0., n, 0.]); let mut q = f.quad([0.; 3], 1.); for i in 2..6 { q.b[i][i] -= 2. * f.z0[2][0]; } let mut worst = 0f64;
        for x in [[0.; 4], [1.3, -0.7, 2.1, 0.9], [-0.4, 1.9, 0.8, -2.2], [3.1, 0.2, -1.7, 0.6], [0.5, 2.5, 1.5, -0.5]] { let (a, b, vb, va) = (x[0], x[1], x[2], x[3]); let p = PI * PI; // w_A, w_AB, v_AB, v_A
            let want = [(4. - 13. * g / (6. * PI) + 5. * (n + 1.) * vb / (24. * p * n) + 5. * va / (12. * p * n) + (5. * n + 36.) * b / (24. * p * n)) * a + (21. * n + 13.) / (24. * p * n) * a * a + g / PI * (-0.75 * vb + 0.5 * va - 2. / 3. * b) + ((n + 8.) * vb * vb / 192. + vb * va / 24. + va * va / 8. + (n + 14.) * vb * b / 96. + (n + 32.) * b * b / 192.) / (p * n),
                (4. - 17. * g / (6. * PI) + (7. * n + 18.) * vb / (96. * p * n) + 5. * va / (12. * p * n) + (12. * n + 17.) * a / (24. * p * n)) * b + (23. * n + 224.) / (192. * p * n) * b * b + 8. * g * g * n + g / PI * (-0.25 * vb - 1.5 * va - 4. / 3. * a) + ((7. * n + 16.) * vb * vb / 192. + 7. * vb * va / 24. + va * va / 24. + a * a / 24.) / (p * n),
                (4. - 41. * g / (12. * PI) + va / (8. * p * n) + (6. * n + 5.) * a / (12. * p * n) + 5. * (3. * n + 14.) * b / (96. * p * n)) * vb + (5. * n + 4.) / (64. * p * n) * vb * vb - 8. * g * g * n + g / PI * (-1.5 * va - 5. / 3. * a - b / 3.) + (-va * va / 24. + va * b / 4. - a * a / 24. - a * b / 24. - (n + 4.) * b * b / 192.) / (p * n),
                (4. - 8. * g / (3. * PI) + (2. * n + 1.) * vb / (24. * p * n) + (6. * n + 5.) * a / (12. * p * n) + (n + 7.) * b / (12. * p * n)) * va + va * va / (6. * p * n) + g / PI * (-0.75 * vb + 0.5 * a - 5. / 6. * b) + (-(n + 2.) * vb * vb / 192. - (n - 4.) * vb * b / 96. - a * b / 24. - (n + 2.) * b * b / 192.) / (p * n)];
            let mut y = [0.; N]; for i in 0..4 { y[2 + i] = x[i] / n; } let f = q.at(&y, 1.).0; for i in 0..4 { let d = f[2 + i] * n - want[i]; if d.abs() > 1e-9 { println!("N = {n}, couplings {x:?}, equation {i}: {} vs {}", f[2 + i] * n, want[i]); } worst = worst.max(d.abs()); } }
        assert!(worst < 1e-9, "N = {n}: {worst}"); }
}
/// fluct solutions with R = c g: eta without quartic couplings are the same as fluct prints (gs_72_up.log); 72 and 80 functions.
#[test]
fn fluct() {
    let want = [[0.049, -0.065, -0.042], [0.042, -0.071, -0.040], [0.039, -0.075, -0.039], [0.037, -0.075, -0.037]];
    for f in [include_str!("../data/own72.txt"), include_str!("../data/own80.txt")] { for (l, w) in f.lines().zip(want) { let p = Point::fluct(l); let e = p.free(SM); println!("D(0) {:.3}: {e:.4?}", p.own.as_ref().unwrap().d[0]); for i in 0..3 { assert!((e[i] - w[i]).abs() < 1.1e-3, "{e:?} {w:?}"); } } }
}

fn own(i: usize) -> Point { let mut p = Point::fluct(include_str!("../data/own72.txt").lines().nth(i).unwrap()); p.eta = p.free(SM); p }
/// Threshold of the scalar mode: the smallest Y with zero determinant (h, A) against the formula l' Y r / (l' z + r) = 1 / B, B = -(2 / A_T + 1 / A_S) / 3 at l'' = 0.
#[test]
fn wall() {
    use crate::mixed::*;
    for i in [0, 3] { let p = own(i); let m = Mixed::new(&p, 8, SM, [1., 1.], Reg::Zero); let o = p.own.as_ref().unwrap(); for d in [1., 0.3] {
        let y = (1..20000).filter_map(|i| { let z = 3e-4 * i as f64; let [t, s] = o.leg(p.a, z); let b = -(2. / t[0] + 1. / s[0]) / 3.; let r = p.a * (-z * z).exp(); (b > 0.).then_some((d * z + r) / (d * r * b)) }).fold(f64::INFINITY, f64::min);
        let w = m.wall(d, &|_| 0., 2.).unwrap().0; println!("l' {d}: {w:.5} {y:.5}"); assert!(w >= y * (1. - 1e-6) && w < y * 1.005, "{w} {y}"); } }
}
/// Main solution on fluct: eta do not depend on the number of nodes or on the edge; the walk in ln Y gives the same as the solution on nodes; Y l' passes through a maximum where the threshold stands at Y l'' = -l'.
#[test]
fn curve() {
    use crate::mixed::{curve::*, *};
    let p = own(3); let mk = || Mixed::new(&p, 4, SM, [1., 1.], Reg::Zero); let m = mk(); let one = |n: usize, y: f64| m.trace(&Curve::new(n, y, 0.03, Edge::Free, p.eta, &|_| [1.; 3])).unwrap();
    let a = one(14, 0.08); let b = one(21, 0.08); let c = m.trace(&b.regrid(24, 0.13, Edge::Free)).unwrap(); assert_eq!(m.turn(&b).len(), 1); for k in 0..3 { assert!((a.eta[k] - b.eta[k]).abs() < 2e-4 && (c.eta[k] - b.eta[k]).abs() < 1e-4, "{:?} {:?} {:?}", a.eta, b.eta, c.eta); }
    let mut w = March::new(&p, mk(), &b, 1, 2.7); assert!(w.run(0.13f64.ln(), 1e-7, &mut |_| ())); let f = c.look(0.13); println!("{:?} {:?}", w.f, f); for k in 0..3 { assert!((w.f[k] - f[k]).abs() < 1e-4, "{:?} {f:?}", w.f); }
    let mut w = March::new(&p, mk(), &b, 1, 2.7); w.run(0f64, 1e-6, &mut |_| ()); let [y, d, gap] = w.peak.unwrap(); let t = m.wall(d, &|_| -d, 2. * y).unwrap().0 * d; println!("Y {y:.5}, l' {d:.4}, Y l' {:.4}, threshold {t:.4}, margin {gap:.1e}", y * d); assert!((y - 0.2032).abs() < 5e-4 && y * d < t && y * d > 0.99 * t && gap > 0. && gap < 5e-3);
}
/// Full propagator rate (Own::whole) against the difference of the propagator itself: between nodes C and D, right next to a node and at the table edges.
#[test]
fn speed() { let p = Point::fluct(include_str!("../data/own72.txt").lines().next().unwrap()); let o = p.own.unwrap(); let n = o.c.len(); let node = |i: usize| 0.3 * ((0.5 * (1. - (std::f64::consts::PI * i as f64 / (n - 1) as f64).cos()) * (1. + 324f64 / 0.3).ln()).exp() - 1.);
    for z in [0.01, 0.4, 1.7, 9., 80., 300., node(20), node(20) * (1. + 1e-9), node(40)] { let y = o.whole(p.a, z); let h = 1e-4 * z; let a = |z: f64| o.leg(p.a, z); let (u, v, x, w) = (a(z + h), a(z - h), a(z + 2. * h), a(z - 2. * h)); for i in 0..2 { let d = (8. * (u[i][0] - v[i][0]) - x[i][0] + w[i][0]) / (12. * h); let want = (4. - o.eta) * a(z)[i][0] - 2. * z * d; assert!((y[i] - want).abs() < 1e-5 * a(z)[i][0].abs(), "{z} {i}: {} {want}", y[i]); } } }
