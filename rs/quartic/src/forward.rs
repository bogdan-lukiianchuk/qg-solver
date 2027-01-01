//! Sources of the couplings F^4, (dphi)^2 F^2, psi-bar psi F^2 from graviton exchange in forward scattering: two fields are constant, two carry +-q.
//! Plane wave e with momentum q in a constant background b (dphi or self-dual F): its self-energy Pi(q) in order b^2.
//! Pi = 1/2 int D L4 - 1/2 int D(l) V D(l + q) V; the rate is taken on D(l), the second term is doubled (the substitution l -> -l - q).
//! There are no imaginary units: i is taken out of the matter fields, the quadratic form is real, as in mixed.
//! D is expanded in the background: D0 is diagonal, K1 mixes h and the field, K2 is the h h insertion. V0 - the e h field vertex, V1 - e b h h.
use super::*;
#[path = "six.rs"]
pub mod six;
#[path = "own.rs"]
pub mod own;
type M4 = [[f64; 4]; 4];
const NM: usize = 10; // 5 modes of spin 2, scalar, phi, 3 photons
type M10 = [[f64; NM]; NM];
/// Matter field: dphi or F.
#[derive(Clone, Copy)]
enum Fld { X([f64; 4]), F(M4) }
fn mm(a: &M4, b: &M4) -> M4 { let mut c = [[0.; 4]; 4]; for i in 0..4 { for k in 0..4 { let x = a[i][k]; for j in 0..4 { c[i][j] += x * b[k][j]; } } } c }
fn tr(a: &M4) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| a[j][i])) }
fn dd(a: &M4, b: &M4) -> f64 { let mut s = 0.; for i in 0..4 { for j in 0..4 { s += a[i][j] * b[i][j]; } } s }
fn wedge(p: &[f64; 4], e: &[f64; 4]) -> M4 { std::array::from_fn(|i| std::array::from_fn(|j| p[i] * e[j] - p[j] * e[i])) }
/// Matrix S for which the variation of L in h and two fields equals -h S.
fn stress(a: &Fld, b: &Fld) -> Option<M4> { match (a, b) { (Fld::X(a), Fld::X(b)) => Some(std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (a[i] * b[j] + a[j] * b[i])))), (Fld::F(a), Fld::F(b)) => { let c = mm(a, &tr(b)); Some(std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (c[i][j] + c[j][i])))) } _ => None } }
/// Variation of L in h_i, h_j and two fields; the tail of rows and columns is zeros.
fn seagull(a: &Fld, b: &Fld, hi: &[M4; 6], hj: &[M4; 6]) -> M10 {
    let mut o = [[0.; NM]; NM]; let Some(s) = stress(a, b) else { return o }; let l: [M4; 6] = std::array::from_fn(|i| { let x = mm(&s, &hi[i]); let y = tr(&x); let mut o: M4 = std::array::from_fn(|m| std::array::from_fn(|n| 0.5 * (x[m][n] + y[m][n]))); // tr (h_i h_j + h_j h_i) S/2
        if let (Fld::F(a), Fld::F(b)) = (a, b) { let (u, v) = (mm(&mm(&tr(a), &hi[i]), b), mm(&mm(&tr(b), &hi[i]), a)); for m in 0..4 { for n in 0..4 { o[m][n] += 0.5 * (u[m][n] + v[m][n]); } } } o });
    for i in 0..6 { for j in 0..6 { o[i][j] = dd(&l[i], &hj[j]); } } o
}
/// Modes h and fields at momentum l.
struct Modes { h: [M4; 6], m: [Fld; 4] }
fn modes(l: &[f64; 4]) -> Modes {
    let z: f64 = l.iter().map(|x| x * x).sum(); let r = z.sqrt(); let n = l.map(|x| x / r); let ax = (0..4).max_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs())).unwrap(); let s = if n[ax] > 0. { 1. } else { -1. }; let mut v = n; v[ax] += s; let c = 1. / (1. + n[ax].abs()); let mut t = [[0.; 4]; 3]; for (a, i) in (0..4).filter(|i| *i != ax).enumerate() { for j in 0..4 { t[a][j] = (i == j) as i32 as f64 - c * v[i] * v[j]; } }
    Modes { h: field::basis(&n, &t), m: [Fld::X(*l), Fld::F(wedge(l, &t[0])), Fld::F(wedge(l, &t[1])), Fld::F(wedge(l, &t[2]))] }
}
/// Inverse propagators of gravitons and fields with regulator, their rates; G of the fermion and its rate.
struct Reg { d: [f64; NM], v: [f64; NM], g: [f64; 2] }
fn reg(p: &Point, z: f64) -> Reg { let l = p.legs(z); let tot = |r: Rate| r[1] + (0..3).map(|i| r[i + 2] * p.eta[i]).sum::<f64>(); let ty = |i: usize| if i < 5 { (l.t, 1.) } else if i < 6 { (l.s, 1.) } else if i < 7 { (l.p, z) } else { (l.a, z) }; Reg { d: std::array::from_fn(|i| ty(i).0[0] / ty(i).1), v: std::array::from_fn(|i| tot(ty(i).0) / ty(i).1), g: [l.f[0] / z, tot(l.f) / z] } }
/// D in orders b^0, b^1, b^2 and the same for the rate.
fn prop(r: &Reg, k1: &M10, k2: &M10) -> [[M10; 3]; 2] {
    let (d, v) = (&r.d, &r.v); let mut o = [[[[0.; NM]; NM]; 3]; 2]; for i in 0..NM { o[0][0][i][i] = d[i]; o[1][0][i][i] = v[i]; }
    // K1 and K2 are numbers at a given node, only D0 has a rate
    for i in 0..NM { for j in 0..NM { let (x, y) = (k1[i][j], k2[i][j]); let (mut a, mut b) = (-d[i] * y * d[j], -(v[i] * d[j] + d[i] * v[j]) * y); for k in 0..NM { let c = k1[i][k] * k1[k][j]; a += c * d[i] * d[k] * d[j]; b += c * (v[i] * d[k] * d[j] + d[i] * v[k] * d[j] + d[i] * d[k] * v[j]); } o[0][1][i][j] = -d[i] * x * d[j]; o[1][1][i][j] = -(v[i] * d[j] + d[i] * v[j]) * x; o[0][2][i][j] = a; o[1][2][i][j] = b; } } o
}
/// Vertex h field field': rows - h, columns - fields, in the symmetric writing also the reverse.
fn cubic(e: &Fld, u: &Modes, w: &Modes) -> M10 { let mut o = [[0.; NM]; NM]; for a in 0..4 { if let Some(s) = stress(e, &w.m[a]) { for i in 0..6 { o[i][6 + a] = -dd(&s, &u.h[i]); } } if let Some(s) = stress(e, &u.m[a]) { for i in 0..6 { o[6 + a][i] = -dd(&s, &w.h[i]); } } } o }
fn mul10(a: &M10, b: &M10) -> M10 { let mut c = [[0.; NM]; NM]; for i in 0..NM { for k in 0..NM { let x = a[i][k]; if x != 0. { for j in 0..NM { c[i][j] += x * b[k][j]; } } } } c }
/// Self-dual field with F^2/4 = 1.
fn sd(i: usize) -> M4 { let mut f = [[0.; 4]; 4]; let (a, b) = [(1, 2), (2, 0), (0, 1)][i]; f[a][b] = 1.; f[b][a] = -1.; f[i][3] = 1.; f[3][i] = -1.; f }
/// Sources S(q): [mu at a photon with q, mu at a scalar with q, f1 + f2, f3 + f4 at a photon with q, tau at a fermion with q, 4 f1 + 2 (f2 + f3)/3 at a photon of another index]; mu = m1 + 2 m2, tau = t1 + 4 t2.
/// n - segments in |l|, na - in the angle between l and q (16 nodes each).
pub fn sources(p: &Point, q: f64, n: usize, na: usize) -> [f64; 6] {
    let qv = [0., 0., 0., q]; let mu = modes(&qv); let gl: Vec<(f64, f64)> = grid(1).into_iter().map(|(z, w)| (z.sqrt() / 1.35 - 1., w * 16. * PI * PI / (2. * z.powf(1.5)) / 1.35)).collect();
    let ang: Vec<(f64, f64)> = (0..na).flat_map(|i| gl.iter().map(move |(x, w)| { let t = PI * (i as f64 + 0.5 + 0.5 * x) / na as f64; (t, w / na as f64 * t.sin().powi(2)) })).collect(); // measure 2/pi sin^2 t dt
    // the other directions of l: sum of v_i^4 = 3/5, then the sum over three F0 equals the average over rotation for quantities of degree 4 in F0 too
    let x = (4. - 6.4f64.sqrt()) / 12.; let v = [x.sqrt(), x.sqrt(), (1. - 2. * x).sqrt()];
    let back: Vec<Fld> = (0..4).map(|i| Fld::X(std::array::from_fn(|j| (i == j) as i32 as f64))).chain((0..3).map(|i| Fld::F(sd(i)))).collect(); let pts = grid(n);
    // waves: for the dphi background - three photons, for F0 - a scalar, a photon along F0 q and three photons
    let waves: Vec<Vec<Fld>> = back.iter().map(|b| match b { Fld::X(_) => mu.m[1..].to_vec(), Fld::F(f) => { let e: [f64; 4] = std::array::from_fn(|m| f[m][3]); vec![mu.m[0], Fld::F(wedge(&qv, &e)), mu.m[1], mu.m[2], mu.m[3]] } }).collect(); let d4 = |a: &[f64; 4], b: &[f64; 4]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    let run = |half: usize| -> [f64; 6] { let mut o = [0.; 6]; for (z, w) in pts.iter().skip(half).step_by(2) { let lr = z.sqrt(); let r0 = reg(p, *z); for (t, wt) in &ang { let l = [lr * t.sin() * v[0], lr * t.sin() * v[1], lr * t.sin() * v[2], lr * t.cos()]; let k = [l[0], l[1], l[2], l[3] + q]; let r1 = reg(p, d4(&k, &k)); let (u0, u1) = (modes(&l), modes(&k)); let c = w * wt / (q * q);
            // fermion: vertex gamma_a (-h/2)_am km_m, km - average of momenta; trace with q-slash
            let km: [f64; 4] = std::array::from_fn(|m| 0.5 * (qv[m] + k[m])); let up = |x: &[f64; 4], y: f64| -> [[f64; 4]; 6] { std::array::from_fn(|i| std::array::from_fn(|m| y * d4(&u0.h[i][m], x))) }; let (wk, wq) = (up(&km, -0.5), up(&qv, 1.)); let mut fk = [[[0.; 6]; 6]; 2]; for i in 0..6 { for j in 0..6 { fk[0][i][j] = 2. * d4(&qv, &wk[i]) * d4(&k, &wk[j]) - d4(&qv, &k) * d4(&wk[i], &wk[j]); fk[1][i][j] = 0.125 * d4(&wq[i], &wq[j]); } }
            let cub: Vec<Vec<M10>> = waves.iter().map(|w| w.iter().map(|e| cubic(e, &u0, &u1)).collect()).collect(); let tad: Vec<Vec<M10>> = waves.iter().map(|w| w.iter().map(|e| seagull(e, e, &u0.h, &u0.h)).collect()).collect();
            for (bi, b) in back.iter().enumerate() { let at = |r: &Reg, u: &Modes| prop(r, &cubic(b, u, u), &seagull(b, b, &u.h, &u.h).map(|r| r.map(|x| 0.5 * x))); let (a, g) = (at(&r0, &u0), at(&r1, &u1));
                let pi = |j: usize| -> f64 { let e = &waves[bi][j]; let v = [cub[bi][j], seagull(e, b, &u0.h, &u1.h)]; let (t, ad) = (&tad[bi][j], &a[1]); let mut s = 0.; for i in 0..6 { for j in 0..6 { s += 0.5 * ad[2][i][j] * t[i][j]; } }
                    // order b^2: sum of the orders of two D and two vertices
                    for y in 0..2 { for x in 0..3 - y { let m = mul10(&ad[x], &v[y]); for y1 in 0..(3 - y - x).min(2) { let n = mul10(&v[y1], &g[0][2 - y - x - y1]); for i in 0..NM { for j in 0..NM { s -= m[i][j] * n[i][j]; } } } } } s };
                if bi < 4 { for j in 0..3 { o[0] += c * 2. / 12. * pi(j); } } else { let c = c / 3.; o[1] += c * pi(0); let al = pi(1); let all = pi(2) + pi(3) + pi(4); let f1 = 0.125 * (all - al); o[2] += c * f1; o[3] += c * (0.25 * al - 2. * f1);
                    // another index: the photon is coupled only to h, and the background enters through the graviton D
                    for w in 2..5 { let (v, t) = (&cub[bi][w], &tad[bi][w]); let mut s = 0.; for i in 0..6 { for j in 0..6 { let x = a[1][2][i][j]; s += 0.5 * x * t[i][j]; for m in 7..NM { s -= x * v[i][m] * r1.d[m] * v[j][m] + r0.v[m] * v[m][i] * g[0][2][i][j] * v[m][j]; } } } o[5] += c * s / 3.; }
                    for i in 0..6 { for j in 0..6 { o[4] += c * (a[1][2][i][j] * (fk[1][i][j] - r1.g[0] * fk[0][i][j]) - a[0][2][i][j] * r1.g[1] * fk[0][i][j]); } } } } } } o };
    let (a, b) = std::thread::scope(|s| { let h = s.spawn(|| run(1)); (run(0), h.join().unwrap()) }); std::array::from_fn(|i| a[i] + b[i])
}
/// Sources at nodes |q| = h i; values between nodes - linear in q^2.
pub struct Shape { z: Vec<f64>, pub s: Vec<[f64; 6]> }
/// Walk from the own loops of the couplings: Flat - does not depend on q (contact tadpole), Same - as for the coupling itself.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Own { No, Flat, Same }
impl Shape {
    /// l_2 = 2 (f1 + .. + f4), mu at the photon, mu at the scalar, tau at the fermion; l' for a photon of the same index (across F q) and of another.
    pub fn new(p: &Point, k: usize, h: f64) -> Shape { let z = (0..=k).map(|i| (h * i as f64).powi(2)).collect(); Shape { z, s: (0..=k).map(|i| { let s = sources(p, (h * i as f64).max(1e-3), 2, 2); [2. * (s[2] + s[3]), s[0], s[1], s[4], 4. * s[2], s[5]] }).collect() } }
    /// From ready sums at nodes qs: l'', mu at the photon, mu at the scalar, tau.
    pub fn from(qs: &[f64], t: &[[f64; 4]]) -> Shape { Shape { z: qs.iter().enumerate().map(|(i, q)| if i == 0 { 0. } else { q * q }).collect(), s: t.iter().map(|t| [t[0], t[1], t[2], t[3], 0., 0.]).collect() } }
    fn at(&self, j: usize, z: f64) -> f64 { let i = self.z.partition_point(|x| *x <= z).clamp(1, self.z.len() - 1); let t = ((z - self.z[i - 1]) / (self.z[i] - self.z[i - 1])).min(1.); self.s[i - 1][j] * (1. - t) + self.s[i][j] * t }
    /// M(z)/M(0) at points zs (in any order) from 0 = d M + 2 z M' + S; g0 - the coupling at q = 0: the own loops give -d g0 - S(0).
    pub fn factor(&self, j: usize, d: f64, g0: f64, own: Own, zs: &[f64]) -> Vec<f64> {
        let s0 = self.s[0][j]; let (m0, r) = if own == Own::No { (-s0 / d, 0.) } else { (g0, -d * g0 - s0) }; let (d, c) = if own == Own::Same { (d + r / m0, 0.) } else { (d, r) }; let f = |z: f64| -(self.at(j, z) + c); // M z^(d/2) = int u^(d/2 - 1) f/2 du; on a segment f is linear
        assert!(d > 0.); let (mut z0, mut m) = (0f64, m0); let mut ix: Vec<usize> = (0..zs.len()).collect(); ix.sort_by(|i, j| zs[*i].total_cmp(&zs[*j])); let mut o = vec![0.; zs.len()]; for i in ix { let z1 = zs[i]; if z1 <= z0 { o[i] = m / m0; continue; } let n = ((z1 - z0) / 0.01).ceil().max(1.) as usize; let h = (z1 - z0) / n as f64; for i in 0..n { let (a, b) = (z0 + h * i as f64, z0 + h * (i + 1) as f64); let (fa, fb) = (f(a), f(b)); let sl = (fb - fa) / h; let part = |z: f64| (fa - sl * a) / d + sl * z / (d + 2.); m = part(b) + if a > 0. { (m - part(a)) * (a / b).powf(0.5 * d) } else { 0. }; } z0 = z1; o[i] = m / m0; } o
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// q -> 0 against the exact fractions of derive; the mu source at q with a photon and with a scalar is the same there.
    #[test]
    fn table() {
        for i in [0, 3] { let mut p = points().swap_remove(i); p.eta = [1.9, 0.45, -0.7]; let tr = ours(); let fl = Flow::new(&tr, &crate::table(kinds(&tr), &nodes(|z| p.legs(z), 2)), SM); let (g, _) = fl.quad(p.eta, 0.).at(&[0.; N], 1.); let mu = g[6] + 2. * g[7]; let want = [mu, mu, g[2] + g[3], g[4] + g[5], g[10] + 4. * g[11], 4. * g[2] + 2. / 3. * (g[3] + g[4])];
            let s = sources(&p, 1e-3, 2, 1); for j in 0..6 { assert!((s[j] - want[j]).abs() < 1e-4 * want[j].abs(), "{i} {j}: {} {}", s[j], want[j]); } }
    }
    /// Grid at q ~ 1.5, where signs change, and at the far end.
    #[test]
    fn dense() { let mut p = points().swap_remove(3); p.eta = [1.9, 0.45, -0.7]; for q in [1.5, 4.] { let (a, b) = (sources(&p, q, 2, 2), sources(&p, q, 4, 4)); for j in 0..6 { assert!((a[j] - b[j]).abs() < 1e-3 * b[0].abs(), "{q} {j}: {} {}", a[j], b[j]); } } }
    /// Numbers of a second, independent code at q = 1: common points with gravity at a = 1 and 2.
    #[test]
    fn finite() {
        let nodes = include_str!("../data/nodes58.txt"); for (a, st, eta, want) in [(1., include_str!("../data/J1.st"), [1.932, 0.464, -0.7836], [-142.843, -125.651, 48.819, -61.335, -44.246, -47.990]), (2., include_str!("../data/I2.st"), [1.856, 0.441, -0.6921], [-97.316, -97.390, 31.976, -44.941, -31.576, -43.019])] { let p = Point::read("", a, st, nodes, eta); let s = sources(&p, 1., 2, 2); for j in 0..6 { assert!((s[j] - want[j]).abs() < 3e-4 * want[j].abs(), "{a} {j}: {} {}", s[j], want[j]); } }
    }
    /// Form factor: source 1 + z and constant; any order of points.
    #[test]
    fn factor() {
        let z: Vec<f64> = (0..=40).map(|i| (0.1 * i as f64).powi(2)).collect(); let s = Shape { s: z.iter().map(|z| [-1. - z, -1., 0., 0., 0., 0.]).collect(), z }; let zs = [2.5, 0.3, 1., 9.]; let d = 3.1; let f = s.factor(0, d, 0., Own::No, &zs); for (z, f) in zs.iter().zip(&f) { assert!((f - 1. - z * d / (d + 2.)).abs() < 1e-9, "{z}: {f}"); }
        for (own, g) in [(Own::No, 0.), (Own::Flat, 2.), (Own::Same, 2.)] { for f in s.factor(1, d, g, own, &zs) { assert!((f - 1.).abs() < 1e-9, "{own:?}"); } }
    }
}
