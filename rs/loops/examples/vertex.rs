// Check of pole::Point::square by an independent program (rustc -O vertex.rs). Vertex "wave e(p) - TT h(k) - scalar sigma(q)" from the action by direct expansion in three plane waves; a field is the coefficients of products of waves (mask: 1 - e, 2 - h, 4 - sigma).
use std::ops::*;
#[derive(Clone, Copy, Default, Debug)] struct C(f64, f64);
impl Add for C { type Output = C; fn add(self, b: C) -> C { C(self.0 + b.0, self.1 + b.1) } }
impl Mul for C { type Output = C; fn mul(self, b: C) -> C { C(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0) } }
type S = [C; 8]; type T2 = [[S; 4]; 4]; type T3 = [T2; 4]; type K = [[f64; 4]; 8];
const Z: S = [C(0., 0.); 8];
fn mul(a: &S, b: &S) -> S { let mut o = Z; for m in 0..8 { for n in 0..8 { if m & n == 0 { o[m | n] = o[m | n] + a[m] * b[n]; } } } o }
fn acc(o: &mut S, a: &S, k: f64) { for m in 0..8 { o[m].0 += k * a[m].0; o[m].1 += k * a[m].1; } }
fn d(a: &S, k: &K, i: usize) -> S { std::array::from_fn(|m| a[m] * C(0., k[m][i])) }
fn t2(f: impl Fn(usize, usize) -> S) -> T2 { std::array::from_fn(|a| std::array::from_fn(|b| f(a, b))) }
fn mm(a: &T2, b: &T2) -> T2 { t2(|i, j| { let mut o = Z; for l in 0..4 { acc(&mut o, &mul(&a[i][l], &b[l][j]), 1.); } o }) }
fn lin(a: &T2, b: &T2, k: f64) -> T2 { t2(|i, j| { let mut o = a[i][j]; acc(&mut o, &b[i][j], k); o }) }
fn unit() -> T2 { t2(|a, b| { let mut o = Z; if a == b { o[0] = C(1., 0.); } o }) }
fn inv(g: &T2) -> T2 { let n = lin(g, &unit(), -1.); let n2 = mm(&n, &n); let n3 = mm(&n2, &n); lin(&lin(&lin(&unit(), &n, -1.), &n2, 1.), &n3, -1.) }
/// G[c][a][b] = Gamma^c_ab
fn gamma(g: &T2, gi: &T2, k: &K) -> T3 { let dg: T3 = std::array::from_fn(|c| t2(|a, b| d(&g[a][b], k, c))); std::array::from_fn(|c| t2(|a, b| { let mut o = Z; for e in 0..4 { let mut x = dg[a][e][b]; acc(&mut x, &dg[b][e][a], 1.); acc(&mut x, &dg[e][a][b], -1.); acc(&mut o, &mul(&gi[c][e], &x), 0.5); } o })) }
fn ricci(gm: &T3, k: &K) -> T2 { t2(|a, b| { let mut o = Z; for c in 0..4 { acc(&mut o, &d(&gm[c][a][b], k, c), 1.); acc(&mut o, &d(&gm[c][a][c], k, b), -1.); for e in 0..4 { acc(&mut o, &mul(&gm[c][c][e], &gm[e][a][b]), 1.); acc(&mut o, &mul(&gm[c][b][e], &gm[e][a][c]), -1.); } } o }) }
fn tr(gi: &T2, r: &T2) -> S { let mut o = Z; for a in 0..4 { for b in 0..4 { acc(&mut o, &mul(&gi[a][b], &r[a][b]), 1.); } } o }
fn dot(gi: &T2, a: &T2, b: &T2) -> S { let u = mm(&mm(gi, a), gi); let mut o = Z; for i in 0..4 { for j in 0..4 { acc(&mut o, &mul(&u[i][j], &b[i][j]), 1.); } } o }
/// - nabla^2 on a scalar
fn box0(f: &S, gi: &T2, gm: &T3, k: &K) -> S { let df: [S; 4] = std::array::from_fn(|a| d(f, k, a)); let mut o = Z; for a in 0..4 { for b in 0..4 { let mut x = d(&df[a], k, b); for c in 0..4 { acc(&mut x, &mul(&gm[c][a][b], &df[c]), -1.); } acc(&mut o, &mul(&gi[a][b], &x), -1.); } } o }
/// - nabla^2 on the tensor T_ab
fn box2(t: &T2, gi: &T2, gm: &T3, k: &K) -> T2 {
    let n: T3 = std::array::from_fn(|c| t2(|a, b| { let mut o = d(&t[a][b], k, c); for e in 0..4 { acc(&mut o, &mul(&gm[e][c][a], &t[e][b]), -1.); acc(&mut o, &mul(&gm[e][c][b], &t[a][e]), -1.); } o }));
    t2(|a, b| { let mut o = Z; for c in 0..4 { for f in 0..4 { let mut x = d(&n[c][a][b], k, f); for e in 0..4 { acc(&mut x, &mul(&gm[e][f][c], &n[e][a][b]), -1.); acc(&mut x, &mul(&gm[e][f][a], &n[c][e][b]), -1.); acc(&mut x, &mul(&gm[e][f][b], &n[c][a][e]), -1.); } acc(&mut o, &mul(&gi[c][f], &x), -1.); } } o }) }
fn wave(m: usize, v: &[[f64; 4]; 4]) -> T2 { t2(|a, b| { let mut o = Z; o[m] = C(v[a][b], 0.); o }) }
type R4 = [f64; 4]; type M4 = [[f64; 4]; 4];
fn sp(a: &R4, b: &R4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
/// random TT tensor to n
fn tt(n: &R4, r: &mut impl FnMut() -> f64) -> M4 { let z = sp(n, n); let q: M4 = std::array::from_fn(|a| std::array::from_fn(|b| (a == b) as i32 as f64 - n[a] * n[b] / z)); let x: M4 = std::array::from_fn(|_| std::array::from_fn(|_| r())); let mut o = [[0.; 4]; 4]; for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 { o[a][b] += 0.5 * q[a][c] * (x[c][d] + x[d][c]) * q[d][b]; } } } } let t: f64 = (0..4).map(|a| o[a][a]).sum::<f64>() / 3.; for a in 0..4 { for b in 0..4 { o[a][b] -= t * q[a][b]; } } o }
fn main() {
    let mut seed = 12345u64; let mut r = move || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (seed >> 33) as f64 / 2f64.powi(31) * 2. - 1. };
    for trial in 0..3 {
        let p: R4 = std::array::from_fn(|_| 1.2 * r()); let kk: R4 = std::array::from_fn(|_| 1.2 * r()); let q: R4 = std::array::from_fn(|i| -p[i] - kk[i]); let k: K = std::array::from_fn(|m| std::array::from_fn(|i| (m & 1) as f64 * p[i] + (m >> 1 & 1) as f64 * kk[i] + (m >> 2 & 1) as f64 * q[i]));
        let (e, h) = (tt(&p, &mut r), tt(&kk, &mut r)); let eh: f64 = (0..4).map(|a| sp(&e[a], &h[a])).sum(); let (p2, k2, q2) = (sp(&p, &p), sp(&kk, &kk), sp(&q, &q)); let (qp, qk) = (sp(&q, &p), sp(&q, &kk));
        let bg = lin(&unit(), &wave(1, &e), 1.); let bi = inv(&bg); let bgm = gamma(&bg, &bi, &k); let mut s = Z; s[4] = C(1., 0.); let bx = box0(&s, &bi, &bgm, &k);
        // nabla nabla sigma - g box sigma / 4 on the background of the wave; h traceless on the same background
        let sg = t2(|a, b| { let mut o = d(&d(&s, &k, a), &k, b); for c in 0..4 { acc(&mut o, &mul(&bgm[c][a][b], &d(&s, &k, c)), -1.); } acc(&mut o, &mul(&bg[a][b], &bx), 0.25); o });
        let mut one = [[0.; 4]; 4]; for a in 0..4 { one[a][a] = eh / 4.; } let hh = lin(&wave(2, &h), &wave(3, &one), 1.); let t0 = tr(&bi, &hh); let t1 = tr(&bi, &sg); assert!(t0[3].0.abs() < 1e-12 && t1[5].0.abs() < 1e-12);
        let x = lin(&sg, &hh, 1.); let xx = mm(&mm(&x, &bi), &x); let g = lin(&lin(&bg, &x, 1.), &xx, 0.5); let gi = inv(&g); let gm = gamma(&g, &gi, &k); let ric = ricci(&gm, &k); let sc = tr(&gi, &ric); let over = dot(&bi, &sg, &hh)[7].0; 
        let b: f64 = (0..4).map(|a| (0..4).map(|c| (0..4).map(|f| kk[a] * e[a][c] * h[c][f] * p[f]).sum::<f64>()).sum::<f64>()).sum(); let php: f64 = (0..4).map(|a| p[a] * sp(&h[a], &p)).sum(); let kek: f64 = (0..4).map(|a| kk[a] * sp(&e[a], &kk)).sum();
        let phi = |x: f64, y: f64| 2. * x * b + php * kek + x * (x + 0.5 * y) * eh; let show = |name: String, v: f64, her: f64, ks: f64, kt: f64| { let a = v - ks * over; println!("{name}: action {v:+.6}, with the correction of the modes {a:+.6}, formula {her:+.6}; ratios {:.6} {:.6}; without K_T(k) {:.6}", v / her, a / her, (a - kt * over) / her) };
        println!("trial {trial}: p2 {p2:.3} k2 {k2:.3} q2 {q2:.3}; overlap {over:+.5}"); show("w  ".into(), -sc[7].0, (p2 + 2. * qk * p2 / q2) * eh, -0.25 * q2, 0.5 * k2);
        let (mut rs, mut rt) = (sc, ric); for n in 0..4 { let zn = |z: f64| z.powi(n); let dv = |a: f64, b: f64| (zn(a) - zn(b)) / (a - b); let rr = mul(&sc, &rs)[7].0; show(format!("C z^{n}"), -0.5 * rr, 3. * p2 * q2 * zn(q2) * eh, -0.75 * q2 * q2 * zn(q2), 0.);
            let her = 2. * qk * p2 * p2 * zn(p2) / q2 * eh + 2. * k2 * dv(q2, k2) * phi(qp, p2) + 2. * p2 * dv(q2, p2) * phi(qk, k2) - p2 * k2 * dv(p2, k2) * (0.5 * (p2 + k2 + q2) * eh + 2. * b); show(format!("D z^{n}"), dot(&gi, &ric, &rt)[7].0 - rr / 3., her, 0., 0.5 * k2 * k2 * zn(k2));
            rs = box0(&rs, &gi, &gm, &k); rt = box2(&rt, &gi, &gm, &k); }
    }
}
