//! Modes on the wave g = diag(e^{2 s_i a}), a = (eps/2) cos px, in the frame e_i = e^{-s_i a} d_i. Fields are series in eps, the order is Mat; row (block of momentum q - p, q, q + p; components), columns are modes.
use crate::cx::*;
#[derive(Clone)]
pub struct Mat { pub r: usize, pub c: usize, pub v: Vec<C4> }
pub type Sm = [Mat; 3];
impl Mat {
    pub fn new(r: usize, c: usize) -> Mat { Mat { r, c, v: vec![O; r * c] } }
    pub fn at(&self, i: usize, j: usize) -> C4 { self.v[i * self.c + j] }
    /// self += k a b
    fn mul(&mut self, a: &Mat, b: &Mat, k: f64) { for i in 0..a.r { for j in 0..a.c { let x = a.at(i, j); if x.zero() { continue; } let x = x.scale(k); let o = &mut self.v[i * b.c..(i + 1) * b.c]; for (o, y) in o.iter_mut().zip(&b.v[j * b.c..(j + 1) * b.c]) { o.acc(x, *y); } } } }
    fn dag(&self) -> Mat { let mut o = Mat::new(self.c, self.r); for i in 0..self.r { for j in 0..self.c { o.v[j * self.r + i] = self.at(i, j).conj(); } } o }
}
fn mul(a: &Sm, b: &Sm) -> Sm { std::array::from_fn(|o| { let mut m = Mat::new(a[0].r, b[0].c); for i in 0..=o { m.mul(&a[i], &b[o - i], 1.); } m }) }
fn dag(a: &Sm) -> Sm { a.each_ref().map(|m| m.dag()) }
fn sub(a: &mut Sm, b: &Sm) { for (a, b) in a.iter_mut().zip(b) { for (a, b) in a.v.iter_mut().zip(&b.v) { *a = *a - *b; } } }
/// Inverse of a series; order 0 is Hermitian positive.
fn inv(a: &Sm) -> Sm {
    let n = a[0].r; let mut m = a[0].clone(); let mut o = Mat::new(n, n); for i in 0..n { o.v[i * n + i] = C4::r(1.); }
    for k in 0..n { let p = m.at(k, k).inv(); for j in 0..n { m.v[k * n + j] = m.at(k, j) * p; o.v[k * n + j] = o.at(k, j) * p; } for i in 0..n { let f = -m.at(i, k); if i == k || f.zero() { continue; } for j in 0..n { let (x, y) = (m.at(k, j), o.at(k, j)); m.v[i * n + j].acc(f, x); o.v[i * n + j].acc(f, y); } } }
    let z = Mat::new(n, n); let prod = |x: &Mat, y: &Mat, k: f64| { let mut t = z.clone(); t.mul(x, y, k); t }; let i1 = prod(&prod(&o, &a[1], -1.), &o, 1.); let mut t = prod(&a[2], &o, 1.); t.mul(&a[1], &i1, 1.); let i2 = prod(&o, &t, -1.); [o, i1, i2]
}
pub struct Fr { sc: [f64; 4], p: f64, pub k: [[R4; 4]; 3] }
type M3 = [[C4; 3]; 3];
fn m3(a: &M3, b: &M3) -> M3 { std::array::from_fn(|i| std::array::from_fn(|j| (0..3).fold(O, |mut s, k| { s.acc(a[i][k], b[k][j]); s }))) }
fn tri(f: impl Fn(usize, usize) -> C4) -> M3 { std::array::from_fn(|i| std::array::from_fn(|j| f(i, j))) }
/// out += f t: f acts on the momentum blocks.
fn block(f: &M3, t: &Mat, out: &mut Mat) { let n = t.v.len() / 3; for i in 0..3 { for j in 0..3 { let x = f[i][j]; if x.zero() { continue; } for (o, t) in out.v[i * n..(i + 1) * n].iter_mut().zip(&t.v[j * n..(j + 1) * n]) { o.acc(x, *t); } } } }
impl Fr {
    pub fn new(q: &[R4; 4], p: f64, sc: [f64; 4]) -> Fr { Fr { sc, p, k: std::array::from_fn(|j| std::array::from_fn(|a| std::array::from_fn(|l| q[a][l] + if a == 0 { p * (j as f64 - 1.) } else { 0. }))) } }
    fn ex(s: f64) -> [M3; 3] { let x = tri(|i, j| if i.abs_diff(j) == 1 { C4::r(-s / 4.) } else { O }); let x2 = m3(&x, &x); [tri(|i, j| if i == j { C4::r(1.) } else { O }), x, x2.map(|r| r.map(|v| v.scale(0.5)))] }
    /// (nabla_a T) in the frame, T of rank r.
    pub fn nab(&self, t: &Sm, r: u32, a: usize) -> Sm {
        let (cols, comp) = (t[0].c, 4usize.pow(r)); let d: Sm = t.each_ref().map(|t| { let mut o = t.clone(); let n = o.v.len() / 3; for (j, b) in o.v.chunks_mut(n).enumerate() { for x in b { *x = x.ik(&self.k[j][a]); } } o });
        let new = || Mat::new(3 * comp, cols); let mut o: Sm = std::array::from_fn(|_| new()); let e = Fr::ex(self.sc[a]); for n in 0..3 { for i in 0..=n { block(&e[i], &d[n - i], &mut o[n]); } }
        if a == 0 || self.sc[a] == 0. { return o; }
        // nab_a e_0 = s a' e_a, nab_a e_a = -s a' e_0; a' = d_x a / e^{s_0 a}
        let w = tri(|i, j| { let x = self.sc[a] * self.p / 4.; let v = if i == j + 1 { x } else if j == i + 1 { -x } else { 0. }; C4 { re: [0.; L], im: [v; L] } }); let w2 = m3(&Fr::ex(self.sc[0])[1], &w);
        let turned: Vec<Mat> = t[..2].iter().map(|t| { let mut o = new(); for i in 0..r { let st = cols * 4usize.pow(r - 1 - i); for (o, t) in o.v.chunks_mut(4 * st).zip(t.v.chunks(4 * st)) { for e in 0..st { o[e] = o[e] - t[a * st + e]; o[a * st + e] += t[e]; } } } o }).collect();
        block(&w, &turned[0], &mut o[1]); block(&w, &turned[1], &mut o[2]); block(&w2, &turned[0], &mut o[2]); o
    }
}
/// Orthonormal columns: order 0 is already orthogonal, the norms are from the diagonal.
fn ortho(u: &Sm) -> Sm {
    let q = mul(&dag(u), u); let n = u[0].c; let d: Vec<R4> = (0..n).map(|i| q[0].at(i, i).re.map(|x| x.powf(-0.5))).collect(); let s = |m: &Mat| { let mut o = m.clone(); for i in 0..n { for j in 0..n { o.v[i * n + j] = o.at(i, j) * C4::v(std::array::from_fn(|l| d[i][l] * d[j][l])); } } o };
    let (x1, x2) = (s(&q[1]), s(&q[2])); let mut one = Mat::new(n, n); for i in 0..n { one.v[i * n + i] = C4::r(1.); } let mut a = Mat::new(n, n); for (a, x) in a.v.iter_mut().zip(&x1.v) { *a = x.scale(-0.5); } let mut b = Mat::new(n, n); b.mul(&x1, &x1, 0.375); for (b, x) in b.v.iter_mut().zip(&x2.v) { *b = *b - x.scale(0.5); }
    let mut w = [one, a, b]; for w in &mut w { for i in 0..n { for j in 0..n { w.v[i * n + j] = w.at(i, j) * C4::v(d[i]); } } } mul(u, &w)
}
/// Three unit vectors across k.
fn triad(k: &[f64; 4]) -> [[f64; 4]; 3] { let mut o: Vec<[f64; 4]> = vec![]; let n = k.iter().map(|x| x * x).sum::<f64>().sqrt(); o.push(k.map(|x| x / n)); let mut ax = [0, 1, 2, 3]; ax.sort_by(|a, b| k[*a].abs().total_cmp(&k[*b].abs())); for a in &ax[..3] { let mut v = [0.; 4]; v[*a] = 1.; for _ in 0..2 { for u in &o { let d: f64 = u.iter().zip(&v).map(|(a, b)| a * b).sum(); for (v, u) in v.iter_mut().zip(u) { *v -= d * u; } } let n = v.iter().map(|x| x * x).sum::<f64>().sqrt(); v = v.map(|x| x / n); } o.push(v); } [o[1], o[2], o[3]] }
/// Flat modes in a block: five transverse traceless (4 x 4 field) and three transverse vectors.
fn flat(k: &[R4; 4]) -> ([[C4; 16]; 5], [[C4; 4]; 3]) {
    let mut t = [[O; 16]; 5]; let mut v = [[O; 4]; 3];
    for l in 0..L { let n = triad(&std::array::from_fn(|a| k[a][l])); for i in 0..3 { for a in 0..4 { v[i][a].re[l] = n[i][a]; } } let (h, s) = (0.5f64.sqrt(), 1. / 6f64.sqrt());
        for a in 0..4 { for b in 0..4 { let x = |i: usize, j: usize| n[i][a] * n[j][b]; let e = [h * (x(0, 1) + x(1, 0)), h * (x(0, 2) + x(2, 0)), h * (x(1, 2) + x(2, 1)), h * (x(0, 0) - x(1, 1)), s * (x(0, 0) + x(1, 1) - 2. * x(2, 2))]; for i in 0..5 { t[i][4 * a + b].re[l] = e[i]; } } } }
    (t, v)
}
/// Divergence (4) and trace (1) of the field h in each block.
fn cond(f: &Fr, u: &Sm) -> Sm { let c = u[0].c; let mut t = zero(15, c); for a in 0..4 { let d = f.nab(u, 2, a); for o in 0..3 { for j in 0..3 { for e in 0..4 { for i in 0..c { t[o].v[(5 * j + e) * c + i] += d[o].at(16 * j + 4 * a + e, i); } } } } } for o in 0..3 { for j in 0..3 { for a in 0..4 { for i in 0..c { t[o].v[(5 * j + 4) * c + i] += u[o].at(16 * j + 5 * a, i); } } } } t }
fn zero(r: usize, c: usize) -> Sm { std::array::from_fn(|_| Mat::new(r, c)) }
/// Orthonormal set of symmetric fields: 10 per block.
fn symmetric() -> Sm { let mut o = zero(48, 30); for j in 0..3 { let mut n = 0; for a in 0..4 { for b in a..4 { let x = C4::r(if a == b { 1. } else { 0.5f64.sqrt() }); o[0].v[(16 * j + 4 * a + b) * 30 + 10 * j + n] = x; o[0].v[(16 * j + 4 * b + a) * 30 + 10 * j + n] = x; n += 1; } } } o }
fn unit(n: usize) -> Sm { let mut o = zero(n, n); for i in 0..n { o[0].v[i * n + i] = C4::r(1.); } o }
/// Gradient of scalars: 4 components per block.
fn grad(f: &Fr, s: &Sm) -> Sm { let c = s[0].c; let mut g = zero(12, c); for a in 0..4 { let d = f.nab(s, 0, a); for o in 0..3 { for j in 0..3 { for i in 0..c { g[o].v[(4 * j + a) * c + i] = d[o].at(j, i); } } } } g }
/// Modes with the gauge condition div h = (1 + b)/4 grad tr h: per block five transverse and one scalar (the 6th); ib = 4 / (1 + b), at ib = 0 this is tr h = 0; b is the series of the matrix -nabla^2 between them. Field - 4 x 4 per block.
pub struct Modes { pub u: Sm, pub b: Sm }
pub fn modes(f: &Fr, ib: f64) -> Modes {
    let basis = symmetric(); let t = cond(f, &basis); let td = dag(&t); let m = inv(&mul(&t, &td)); let lift = |x: &Sm| -> Sm { let y = mul(&td, &mul(&m, x)); mul(&basis, &y) };
    let gr = grad(f, &unit(3)); let mut g = zero(15, 3); for o in 0..3 { for j in 0..3 { for i in 0..3 { for a in 0..4 { g[o].v[(5 * j + a) * 3 + i] = gr[o].at(4 * j + a, i); } } } } for j in 0..3 { g[0].v[(5 * j + 4) * 3 + j] = C4::r(ib); }
    let sc = lift(&g); let mut e = zero(48, 15); for j in 0..3 { let (t, _) = flat(&f.k[j]); for i in 0..5 { for c in 0..16 { e[0].v[(16 * j + c) * 15 + 5 * j + i] = t[i][c]; } } } let cut = lift(&cond(f, &e)); sub(&mut e, &cut);
    let u = ortho(&std::array::from_fn(|o| { let mut u = Mat::new(48, 18); for r in 0..48 { for j in 0..3 { for i in 0..5 { u.v[r * 18 + 6 * j + i] = e[o].at(r, 5 * j + i); } u.v[r * 18 + 6 * j + 5] = sc[o].at(r, j); } } u })); let b = lap(f, &u, 2); Modes { u, b }
}
fn lap(f: &Fr, u: &Sm, r: u32) -> Sm { let mut b: Sm = std::array::from_fn(|_| Mat::new(u[0].c, u[0].c)); for a in 0..4 { let d = f.nab(u, r, a); let x = mul(&dag(&d), &d); for (b, x) in b.iter_mut().zip(x) { for (b, x) in b.v.iter_mut().zip(x.v) { *b += x; } } } b }
/// Ghosts: for each neighbour the sum |V1|^2 and the trace V2 of the operators, all levels of which in flat order are q^2; the signs are such that the contribution of the ghosts is minus half the trace of W. At ib = 0 this is K^+K / 2 on transverse vectors, K_ab = nab_a v_b + nab_b v_a, and -nabla^2 on scalars;
/// at finite b it is 2 (-F L) - 2 F F^+, F h = div h - (1 + b)/4 grad tr h, L v = K; in both the longitudinal part is divided by its factor at q^2.
pub fn ghosts(f: &Fr, ib: f64) -> [R4; 3] {
    let mut out = [[0.; L]; 3]; let mut put = |v: &Sm, n: usize, k: f64| { let d = v[0].c; for a in 0..n { for (s, j) in [(0, 0), (1, 2)] { for b in 0..n { let x = v[1].at(n + a, j * n + b); for l in 0..L { out[s][l] += k * (x.re[l] * x.re[l] + x.im[l] * x.im[l]); } } } let x = v[2].v[(n + a) * d + n + a]; for l in 0..L { out[2][l] += k * x.re[l]; } } };
    let g = grad(f, &unit(3)); let gd = dag(&g); let gg = mul(&gd, &g); let m = inv(&gg);
    let sym = |v: &Sm| -> Sm { let c = v[0].c; let mut s = zero(48, c); for a in 0..4 { let d = f.nab(v, 1, a); for o in 0..3 { for j in 0..3 { for b in 0..4 { for i in 0..c { let x = d[o].at(4 * j + b, i); s[o].v[(16 * j + 4 * a + b) * c + i] += x; s[o].v[(16 * j + 4 * b + a) * c + i] += x; } } } } } s };
    if ib == 0. {
        let mut e = zero(12, 9); for j in 0..3 { let (_, v) = flat(&f.k[j]); for i in 0..3 { for a in 0..4 { e[0].v[(4 * j + a) * 9 + 3 * j + i] = v[i][a]; } } } let cut = mul(&g, &mul(&m, &mul(&gd, &e))); sub(&mut e, &cut); let s = sym(&ortho(&e)); let mut k = mul(&dag(&s), &s); for k in &mut k { for x in &mut k.v { *x = x.scale(0.5); } }
        put(&k, 3, 1.); put(&gg, 1, 1.); return out;
    }
    let kap = 1. / ib; let gauge = |h: &Sm| -> Sm { let t = cond(f, h); let c = h[0].c; let mut tr = zero(3, c); let mut o = zero(12, c); for n in 0..3 { for j in 0..3 { for i in 0..c { tr[n].v[j * c + i] = t[n].at(5 * j + 4, i); for a in 0..4 { o[n].v[(4 * j + a) * c + i] = t[n].at(5 * j + a, i); } } } } let d = grad(f, &tr); for (o, d) in o.iter_mut().zip(&d) { for (o, d) in o.v.iter_mut().zip(&d.v) { *o = *o - d.scale(kap); } } o };
    let fm = gauge(&symmetric()); let long = mul(&g, &mul(&m, &gd)); let one = unit(12);
    for (v, c, k) in [(gauge(&sym(&one)), 2. - 2. * kap, 2.), (mul(&fm, &dag(&fm)), 2. * (1. - 2. * kap + 4. * kap * kap), -1.)] {
        let q = if k > 0. { -1. } else { 2. }; let y: Sm = std::array::from_fn(|o| { let mut y = one[o].clone(); for (y, p) in y.v.iter_mut().zip(&long[o].v) { *y += p.scale(1. / c.sqrt() - 1.); } y });
        let mut v = mul(&y, &mul(&v, &y)); for v in &mut v { let d = v.dag(); for (v, d) in v.v.iter_mut().zip(&d.v) { *v = (*v + *d).scale(0.5 * q); } } put(&v, 4, k);
    }
    out
}
