//! Loops of the couplings l_2, mu, tau themselves in forward scattering with momentum q: an added term to the sources forward.
//! The coupling Lagrangian is the same as for mixed: l_2 Lf^2 + mu [th_m/2 |E F^T H X|^2 + (1 - th_m) Lx Lf] + tau psi-bar gamma [th_t E F H F^T H + (1 - th_t) Lf E] d psi;
//! H = exp(-h), E = exp(-h/2), Lf = tr F H F^T H/4, Lx = X H X/2. Linear loops are one such vertex and a graviton exchange, quadratic ones are two.
//! Each vertex is multiplied by a form factor that depends on the momenta of its legs, so the kernel is stored by nodes (l^2, k^2) and vertex kinds: the forms change, the kernel does not.
use super::*;
type V4 = [f64; 4];
fn dot(a: &V4, b: &V4) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] }
fn mv(m: &M4, v: &V4) -> V4 { std::array::from_fn(|i| dot(&m[i], v)) }
fn add(a: &V4, x: f64, b: &V4) -> V4 { std::array::from_fn(|i| a[i] + x * b[i]) }
/// A number and its variations over the h modes: first and second over the same mode (coefficient of u_i w_i).
#[derive(Clone, Copy, Default)]
struct J { c: f64, g: [f64; 6], d: [f64; 6] }
impl J {
    fn mul(&self, o: &J) -> J { J { c: self.c * o.c, g: std::array::from_fn(|i| self.g[i] * o.c + self.c * o.g[i]), d: std::array::from_fn(|i| self.d[i] * o.c + self.c * o.d[i] + 2. * self.g[i] * o.g[i]) } }
    fn plus(&self, x: f64, o: &J) -> J { J { c: self.c + x * o.c, g: std::array::from_fn(|i| self.g[i] + x * o.g[i]), d: std::array::from_fn(|i| self.d[i] + x * o.d[i]) } }
}
/// The same for a vector.
#[derive(Clone, Copy, Default)]
struct W { c: V4, g: [V4; 6], d: [V4; 6] }
impl W {
    fn new(c: V4) -> W { W { c, ..W::default() } }
    /// 1 + a h + b h^2 on the left; hs is empty - variations are not needed.
    fn up(&self, hs: &[M4], a: f64, b: f64) -> W { let mut o = *self; for (i, h) in hs.iter().enumerate() { let y = mv(h, &self.c); o.g[i] = add(&self.g[i], a, &y); o.d[i] = add(&add(&self.d[i], 2. * a, &mv(h, &self.g[i])), 2. * b, &mv(h, &y)); } o }
    fn by(&self, m: &M4, n: usize) -> W { let mut o = W::new(mv(m, &self.c)); for i in 0..n { o.g[i] = mv(m, &self.g[i]); o.d[i] = mv(m, &self.d[i]); } o }
    fn dot(&self, o: &W) -> J { J { c: dot(&self.c, &o.c), g: std::array::from_fn(|i| dot(&self.g[i], &o.c) + dot(&self.c, &o.g[i])), d: std::array::from_fn(|i| dot(&self.d[i], &o.c) + dot(&self.c, &o.d[i]) + 2. * dot(&self.g[i], &o.g[i])) } }
    fn plus(&self, x: f64, o: &W) -> W { W { c: add(&self.c, x, &o.c), g: std::array::from_fn(|i| add(&self.g[i], x, &o.g[i])), d: std::array::from_fn(|i| add(&self.d[i], x, &o.d[i])) } }
    fn times(&self, j: &J) -> W { let z = [0.; 4]; W { c: self.c.map(|x| x * j.c), g: std::array::from_fn(|i| add(&add(&z, j.g[i], &self.c), j.c, &self.g[i])), d: std::array::from_fn(|i| add(&add(&add(&z, j.d[i], &self.c), j.c, &self.d[i]), 2. * j.g[i], &self.g[i])) } }
}
const UP: (f64, f64) = (-1., 0.5); // H
const HALF: (f64, f64) = (-0.5, 0.125); // E
/// Bilinear part of Lx or Lf in two fields of the same kind.
fn pair(a: &Fld, b: &Fld, hs: &[M4]) -> J {
    match (a, b) {
        (Fld::X(a), Fld::X(b)) => W::new(*a).dot(&W::new(*b).up(hs, UP.0, UP.1)),
        (Fld::F(x), Fld::F(y)) => { let mut o = J { c: 0.5 * dd(x, y), ..J::default() }; if hs.is_empty() { return o; } let s = stress(a, b).unwrap(); for (i, h) in hs.iter().enumerate() { o.g[i] = -dd(h, &s); let hh = mm(h, h); o.d[i] = dd(&hh, &s) + dd(&mm(h, x), &mm(y, h)); } o } // tr(F_a h F_b^T h) = (h F_a):(F_b h)
        _ => panic!("different fields") }
}
/// Vertex kind by fields: 0 - mu, 1 - l_2; g (four scalars) is absent.
fn kind(f: [&Fld; 4]) -> Option<usize> { match f.iter().filter(|x| matches!(x, Fld::X(_))).count() { 0 => Some(1), 2 => Some(0), _ => None } }
/// Coefficient of four different fields at coupling 1; if two of them are the same background, half is needed.
fn four(f: [&Fld; 4], hs: &[M4], th: f64) -> J {
    let n = hs.len(); if kind(f) == Some(1) { let p = |a: usize, b: usize, c: usize, d: usize| pair(f[a], f[b], hs).mul(&pair(f[c], f[d], hs)); return J::default().plus(2., &p(0, 1, 2, 3)).plus(2., &p(0, 2, 1, 3)).plus(2., &p(0, 3, 1, 2)); }
    let (mut x, mut y, mut i, mut j) = ([(f[0], [0.; 4]); 2], [(f[0], [[0.; 4]; 4]); 2], 0, 0); for a in f { match a { Fld::X(v) => { x[i] = (a, *v); i += 1; } Fld::F(m) => { y[j] = (a, tr(m)); j += 1; } } }
    let v = |f: usize, a: usize| W::new(x[a].1).up(hs, UP.0, UP.1).by(&y[f].1, n).up(hs, HALF.0, HALF.1);
    let o = pair(x[0].0, x[1].0, hs).mul(&pair(y[0].0, y[1].0, hs)); J::default().plus(1. - th, &o).plus(th, &v(0, 0).dot(&v(1, 1))).plus(th, &v(0, 1).dot(&v(1, 0)))
}
/// The same without variations in h: these vertices are the most numerous.
fn flat(a: &Fld, b: &Fld) -> f64 { match (a, b) { (Fld::X(a), Fld::X(b)) => dot(a, b), (Fld::F(a), Fld::F(b)) => 0.5 * dd(a, b), _ => panic!("different fields") } }
fn four0(f: [&Fld; 4], th: f64) -> f64 {
    if kind(f) == Some(1) { return 2. * (flat(f[0], f[1]) * flat(f[2], f[3]) + flat(f[0], f[2]) * flat(f[1], f[3]) + flat(f[0], f[3]) * flat(f[1], f[2])); }
    let (mut x, mut y, mut i, mut j) = ([&[0.; 4]; 2], [&[[0.; 4]; 4]; 2], 0, 0); for a in f { match a { Fld::X(v) => { x[i] = v; i += 1; } Fld::F(m) => { y[j] = m; j += 1; } } }
    let v = |f: usize, a: usize| mv(y[f], x[a]); // F^T X = -F X, the sign cancels in the product of two
    (1. - th) * dot(x[0], x[1]) * 0.5 * dd(y[0], y[1]) + th * (dot(&v(0, 0), &v(1, 1)) + dot(&v(0, 1), &v(1, 0)))
}
fn psi0(a: &Fld, b: &Fld, p: &V4, th: f64) -> V4 { let (Fld::F(x), Fld::F(y)) = (a, b) else { panic!("F are needed") }; let m = add(&mv(x, &mv(y, p)), 1., &mv(y, &mv(x, p))); std::array::from_fn(|i| -th * m[i] + (1. - th) * flat(a, b) * p[i]) }
/// Vector N of the vertex psi-bar gamma N psi at tau = 1 and two different F fields.
fn psi(a: &Fld, b: &Fld, p: &V4, hs: &[M4], th: f64) -> W {
    let (Fld::F(x), Fld::F(y)) = (a, b) else { panic!("F are needed") }; let n = hs.len(); let hp = W::new(*p).up(hs, UP.0, UP.1); let one = |x: &M4, y: &M4| hp.by(&tr(y), n).up(hs, UP.0, UP.1).by(x, n);
    let m = one(x, y).plus(1., &one(y, x)).up(hs, HALF.0, HALF.1); let e = W::new(*p).up(hs, HALF.0, HALF.1).times(&pair(a, b, hs)); W::default().plus(th, &m).plus(1. - th, &e)
}
/// Coupling vertex: kind (0 - mu, 1 - l_2, 2 - tau) and half-sums of the squared leg momenta by fields (scalar, photon, Weyl, h) in units of q^2, l^2, k^2.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Vert { pub kind: usize, pub z: [[f64; 3]; 4] }
fn vert(kind: usize, legs: &[(usize, usize)]) -> Vert { let mut z = [[0.; 3]; 4]; for (t, m) in legs { z[*t][*m] += 0.5; } Vert { kind, z } }
/// Term: what it gives (mu with photon, mu with scalar, l'', l', tau) and one or two vertices.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Item { pub out: usize, pub v: [Option<Vert>; 2] }
/// Kernel at one q: nodes (l^2, k^2) and the coefficients of the terms at them.
pub struct Node { pub q: f64, pub z: Vec<[f64; 2]>, pub c: Vec<f64> }
pub struct Kernel { pub items: Vec<Item>, pub nodes: Vec<Node> }
/// What to take as the vertex momentum: all legs, only matter fields, without falloff (besides the exact ones).
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Legs3 { All, Matter, Bare }
const Q: usize = 0; const L: usize = 1; const K: usize = 2; const H: usize = 3; const PSI: usize = 2;
/// The order of contributions at each node is the same, so the term number is looked up only at the first node (seq).
struct Sum<'a> { items: &'a mut Vec<Item>, row: &'a mut Vec<f64>, seq: &'a mut Vec<usize>, pos: usize }
impl Sum<'_> { fn put(&mut self, out: &[(usize, f64)], a: Vert, b: Option<Vert>, x: f64) { for (o, f) in out { let it = Item { out: *o, v: [Some(a), b] }; let i = if let Some(i) = self.seq.get(self.pos) { debug_assert!(self.items[*i] == it); *i } else { let i = match self.items.iter().position(|y| *y == it) { Some(i) => i, None => { self.items.push(it); self.items.len() - 1 } }; self.seq.push(i); i }; self.pos += 1; if self.row.len() <= i { self.row.resize(i + 1, 0.); } self.row[i] += f * x; } } }
const RANGE: [std::ops::Range<usize>; 2] = [6..7, 7..NM]; // scalar and photon among the modes
/// All loops at given q; n, na - as in sources.
fn node(p: &Point, q: f64, n: usize, na: usize, th: [f64; 2], nf: [f64; 3], items: &mut Vec<Item>) -> Node {
    let qv = [0., 0., 0., q]; let mu = modes(&qv); let gl: Vec<(f64, f64)> = grid(1).into_iter().map(|(z, w)| (z.sqrt() / 1.35 - 1., w * 16. * PI * PI / (2. * z.powf(1.5)) / 1.35)).collect();
    let ang: Vec<(f64, f64)> = (0..na).flat_map(|i| gl.iter().map(move |(x, w)| { let t = PI * (i as f64 + 0.5 + 0.5 * x) / na as f64; (t, w / na as f64 * t.sin().powi(2)) })).collect();
    let x = (4. - 6.4f64.sqrt()) / 12.; let v = [x.sqrt(), x.sqrt(), (1. - 2. * x).sqrt()]; let mut rows: Vec<Vec<f64>> = vec![]; let mut seq = vec![]; let mut o = Node { q, z: vec![], c: vec![] };
    let back: Vec<Fld> = (0..4).map(|i| Fld::X(std::array::from_fn(|j| (i == j) as i32 as f64))).chain((0..3).map(|i| Fld::F(sd(i)))).collect();
    // waves and the share of each in mu with photon, mu with scalar, l'', l'
    let waves: Vec<Vec<(Fld, Vec<(usize, f64)>)>> = back.iter().map(|b| match b { Fld::X(_) => mu.m[1..].iter().map(|e| (*e, vec![(0, 1. / 6.)])).collect(), Fld::F(f) => { let e: V4 = std::array::from_fn(|m| f[m][3]); let mut o = vec![(mu.m[0], vec![(1, 1. / 3.)]), (Fld::F(wedge(&qv, &e)), vec![(2, 0.25), (3, -1. / 6.)])]; o.extend(mu.m[1..].iter().map(|e| (*e, vec![(2, -1. / 12.), (3, 1. / 6.)]))); o } }).collect();
    let bb: Vec<bool> = back.iter().map(|b| matches!(b, Fld::F(_))).collect();
    for (z, w) in grid(n) { let lr = z.sqrt(); let r0 = reg(p, z); for (t, wt) in &ang { let l = [lr * t.sin() * v[0], lr * t.sin() * v[1], lr * t.sin() * v[2], lr * t.cos()]; let k = [l[0], l[1], l[2], l[3] + q]; let k2 = dot(&k, &k); let r1 = reg(p, k2); let (u0, u1) = (modes(&l), modes(&k)); let c = w * wt / (q * q); let mut row = vec![0.; 80]; let mut s = Sum { items: &mut *items, row: &mut row, seq: &mut seq, pos: 0 };
        let (d, vd, g) = (&r0.d, &r0.v, &r1.d); let (gf, gv) = (r0.g, r1.g);
        for (bi, b) in back.iter().enumerate() { let at = |r: &Reg, u: &Modes| prop(r, &cubic(b, u, u), &seagull(b, b, &u.h, &u.h).map(|r| r.map(|x| 0.5 * x))); let (a, ga) = (at(&r0, &u0), at(&r1, &u1)); let (a1, a2, g1) = (&a[1][1], &a[1][2], &ga[0][1]);
            // coupling insertion b b in lines: K[field kind] at l and k; for a vector of a different index only the first pair
            let ins = |u: &Modes| -> [M4; 2] { let mut o = [[[0.; 4]; 4]; 2]; for i in 0..4 { for j in 0..4 { if (i == 0) == (j == 0) && kind([b, b, &u.m[i], &u.m[j]]).is_some() { o[0][i][j] = 0.5 * four0([b, b, &u.m[i], &u.m[j]], th[0]); o[1][i][j] = if bb[bi] && i > 0 { flat(b, b) * flat(&u.m[i], &u.m[j]) } else { o[0][i][j] }; } } } o }; let (kl, kk) = (ins(&u0), ins(&u1));
            for (e, out) in &waves[bi] { let te = matches!(e, Fld::F(_)) as usize; let out: Vec<(usize, f64)> = out.iter().map(|(o, f)| (*o, f * c)).collect(); let v0 = cubic(e, &u0, &u1);
                for t in 0..2 { let r = RANGE[t].clone(); let x = &u0.m[r.start - 6];
                    if let Some(kd) = kind([b, b, x, x]) { // insertion in line l and in line k
                        let mut y = 0.; for i in r.clone() { for j in r.clone() { let mut m = 0.; for n in 0..NM { m += v0[i][n] * g[n] * v0[j][n]; } y += (vd[i] * d[j] + d[i] * vd[j]) * kl[0][i - 6][j - 6] * m; } } s.put(&out, vert(kd, &[(t, L), (t, L)]), None, y);
                        let mut y = 0.; for i in r.clone() { for j in r.clone() { let mut m = 0.; for n in 0..NM { m += v0[n][i] * vd[n] * v0[n][j]; } y += g[i] * kk[0][i - 6][j - 6] * g[j] * m; } } s.put(&out, vert(kd, &[(t, K), (t, K)]), None, y); }
                    if let Some(kd) = kind([e, e, x, x]) { let vt = vert(kd, &[(te, Q), (te, Q), (t, L), (t, L)]); let (mut y, mut y2) = (0., 0.); let ins = kind([b, b, x, x]); let mult = if t == 0 { nf[0] - 1. } else { nf[1] - 1. };
                        for i in r.clone() { for j in r.clone() { let (f, h) = (&u0.m[i - 6], &u0.m[j - 6]); let m = four0([e, e, f, h], th[0]); y += 0.5 * a2[i][j] * m; let m1 = if kd == 1 { 2. * flat(e, e) * flat(f, h) } else { m }; y2 -= 0.5 * (vd[i] * d[j] + d[i] * vd[j]) * (kl[0][i - 6][j - 6] * m + mult * kl[1][i - 6][j - 6] * m1); } }
                        s.put(&out, vt, None, y); if let Some(ki) = ins { s.put(&out, vt, Some(vert(ki, &[(t, L), (t, L)])), y2); } }
                    if let Some(kd) = kind([e, e, b, x]) { let mut y = 0.; for j in r.clone() { let m = four([e, e, b, &u0.m[j - 6]], &u0.h, th[0]); for i in 0..6 { y += a1[i][j] * m.g[i]; } } s.put(&out, vert(kd, &[(te, Q), (te, Q), (t, L), (H, L)]), None, y); }
                    if let Some(kd) = kind([e, b, b, x]) { // h on one line, a field on the other
                        let mut y = 0.; for j in r.clone() { let m = four([e, b, b, &u1.m[j - 6]], &u0.h, th[0]); for i in 0..6 { y -= vd[i] * m.g[i] * g[j] * v0[i][j]; } } s.put(&out, vert(kd, &[(te, Q), (t, K), (H, L)]), None, y);
                        let mut y = 0.; for i in r.clone() { let m = four([e, b, b, &u0.m[i - 6]], &u1.h, th[0]); for j in 0..6 { y -= vd[i] * m.g[j] * g[j] * v0[i][j]; } } s.put(&out, vert(kd, &[(te, Q), (t, L), (H, K)]), None, y); }
                    for t1 in 0..2 { if let Some(kd) = kind([e, b, x, &u1.m[RANGE[t1].start - 6]]) { let (mut y, mut y2) = (0., 0.); for i in r.clone() { for j in RANGE[t1].clone() { let (f, h) = (&u0.m[i - 6], &u1.m[j - 6]); let m = four0([e, b, f, h], th[0]); let mut z = 0.; for n in 0..NM { z += a1[i][n] * v0[n][j] * g[j] + vd[i] * v0[i][n] * g1[n][j]; } y -= 2. * m * z; let m1 = if kd == 1 { (nf[1] - 1.) * (2. * flat(e, b) * flat(f, h)).powi(2) } else if t == 0 && t1 == 0 { (nf[0] - 1.) * m * m } else { 0. }; y2 -= vd[i] * g[j] * (m * m + m1); } }
                        let vt = vert(kd, &[(te, Q), (t, L), (t1, K)]); s.put(&out, vt, None, y); s.put(&out, vt, Some(vt), y2); } } }
                if let Some(kd) = kind([e, e, b, b]) { let m = four([e, e, b, b], &u0.h, th[0]); let y = (0..6).map(|i| 0.25 * vd[i] * m.d[i]).sum(); s.put(&out, vert(kd, &[(te, Q), (te, Q), (H, L), (H, L)]), None, y); }
                if te == 1 && bb[bi] { // Weyl loop
                    let km = add(&l, 0.5, &qv); let nv = psi0(e, b, &km, th[1]); let vt = vert(2, &[(1, Q), (PSI, L), (PSI, K)]); s.put(&out, vt, Some(vt), 4. * nf[2] * gf[1] * gv[0] * (2. * dot(&l, &nv) * dot(&k, &nv) - dot(&l, &k) * dot(&nv, &nv)));
                    let nt = psi0(e, e, &l, th[1]); s.put(&out, vert(2, &[(1, Q), (1, Q), (PSI, L), (PSI, L)]), Some(vert(2, &[(PSI, L), (PSI, L)])), 4. * nf[2] * gf[0] * gf[1] * z * dot(&l, &nt)); } }
            if bb[bi] { // Weyl with momentum q
                let out = [(4, c / 3.)]; let km = add(&qv, 0.5, &l); let qk = dot(&qv, &k); let e2 = |x: &V4, y: &V4| dot(&qv, x) * dot(&k, y) + dot(&qv, y) * dot(&k, x) - qk * dot(x, y); let w0: [V4; 6] = std::array::from_fn(|i| mv(&u0.h[i], &km).map(|x| -0.5 * x)); let w1: [V4; 3] = std::array::from_fn(|j| psi0(b, &u0.m[j + 1], &km, th[1])); let w2 = psi(b, b, &km, &u0.h, th[1]).g; let rate = |i: usize, j: usize, n: usize| a[1][n][i][j] * gv[0] + a[0][n][i][j] * gv[1];
                let y = (0..6).map(|i| (vd[i] * gv[0] + 2. * d[i] * gv[1]) * gv[0] * k2 * e2(&w0[i], &w0[i])).sum(); s.put(&out, vert(2, &[(PSI, K), (PSI, K)]), None, y);
                let vt = vert(2, &[(PSI, Q), (PSI, K), (1, L)]); let mut y = 0.; for i in 0..6 { for j in 0..3 { y -= 2. * rate(i, j + 7, 1) * e2(&w0[i], &w1[j]); } } s.put(&out, vt, None, y); let y = (0..3).map(|j| -rate(j + 7, j + 7, 0) * e2(&w1[j], &w1[j])).sum(); s.put(&out, vt, Some(vt), y);
                let y = (0..6).map(|i| -rate(i, i, 0) * e2(&w0[i], &w2[i])).sum(); s.put(&out, vert(2, &[(PSI, Q), (PSI, K), (H, L)]), None, y);
                let (mut y, mut y2) = (0., 0.); for i in 0..3 { for j in 0..3 { let m = dot(&qv, &psi0(&u0.m[i + 1], &u0.m[j + 1], &qv, th[1])); let (i, j) = (i + 7, j + 7); y += 0.5 * a2[i][j] * m; y2 -= 0.5 * (vd[i] * d[j] + d[i] * vd[j]) * m * (kl[0][i - 6][j - 6] + (nf[1] - 1.) * kl[1][i - 6][j - 6]); } } let vt = vert(2, &[(PSI, Q), (PSI, Q), (1, L), (1, L)]); s.put(&out, vt, None, y); s.put(&out, vt, Some(vert(1, &[(1, L), (1, L)])), y2);
                let mut y = 0.; for j in 0..3 { let m = psi(b, &u0.m[j + 1], &qv, &u0.h, th[1]).g; for i in 0..6 { y += a1[i][j + 7] * dot(&qv, &m[i]); } } s.put(&out, vert(2, &[(PSI, Q), (PSI, Q), (1, L), (H, L)]), None, y);
                let m = psi(b, b, &qv, &u0.h, th[1]).d; s.put(&out, vert(2, &[(PSI, Q), (PSI, Q), (H, L), (H, L)]), None, (0..6).map(|i| 0.25 * vd[i] * dot(&qv, &m[i])).sum()); }
        } o.z.push([z, k2]); rows.push(row); } }
    let m = items.len(); for mut r in rows { r.resize(m, 0.); o.c.extend(r); } o
}
impl Kernel {
    /// qs - momenta, n and na - grids in |l| and angle, th - th_m, th_t.
    pub fn new(p: &Point, qs: &[f64], n: usize, na: usize, th: [f64; 2], nf: [f64; 3]) -> Kernel {
        let run = |half: usize| -> Vec<(Node, Vec<Item>)> { qs.iter().skip(half).step_by(2).map(|q| { let mut it = vec![]; let o = node(p, *q, n, na, th, nf, &mut it); (o, it) }).collect() }; let (a, b) = std::thread::scope(|s| { let h = s.spawn(|| run(1)); (run(0), h.join().unwrap()) });
        let items = a[0].1.clone(); let (mut a, mut b) = (a.into_iter(), b.into_iter()); let mut nodes = vec![]; for i in 0..qs.len() { let (o, it) = if i % 2 == 0 { a.next() } else { b.next() }.unwrap(); assert!(it == items); nodes.push(o); } Kernel { items, nodes }
    }
    /// Loops at node i: mu with photon, mu with scalar, l'', l', tau; the first number is linear, the second quadratic. g - mu, l_2, tau; form(vertex kind, field, z) - form factor.
    pub fn at(&self, i: usize, g: [f64; 3], legs: Legs3, form: &impl Fn(usize, usize, f64) -> f64) -> [[f64; 2]; 5] {
        let nd = &self.nodes[i]; let m = self.items.len(); let mut o = [[0.; 2]; 5]; let q2 = nd.q * nd.q; let mut vs: Vec<Vert> = vec![]; let ix: Vec<[Option<usize>; 2]> = self.items.iter().map(|t| t.v.map(|v| v.map(|v| vs.iter().position(|x| *x == v).unwrap_or_else(|| { vs.push(v); vs.len() - 1 })))).collect(); let mut f = vec![0.; vs.len()];
        for (z, c) in nd.z.iter().zip(nd.c.chunks(m)) { for (f, v) in f.iter_mut().zip(&vs) { let x = v.z.map(|w| w[0] * q2 + w[1] * z[0] + w[2] * z[1]); let mat = x[0] + x[1] + x[2]; let exact = v.z[H] == [0.; 3] && (0..3).any(|m| (0..3).map(|t| v.z[t][m]).sum::<f64>() == 1. && (0..3).all(|n| n == m || (0..3).all(|t| v.z[t][n] == 0.))); // two legs with the same momentum, two at rest
                let s = if legs == Legs3::All { mat + x[H] } else { mat }; *f = g[v.kind] * if legs == Legs3::Bare && !exact { 1. } else { (0..3).filter(|t| x[*t] > 0.).map(|t| x[t] / mat * form(v.kind, t, s)).sum() }; }
            for ((t, ix), c) in self.items.iter().zip(&ix).zip(c) { match ix { [Some(a), None] => o[t.out][0] += c * f[*a], [Some(a), Some(b)] => o[t.out][1] += c * f[*a] * f[*b], _ => {} } } }
        o
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// Short form without variations in h against the full one.
    #[test]
    fn short() { let u = modes(&[0.3, -0.7, 0.5, 1.1]); let w = modes(&[0.9, 0.2, -0.4, 0.6]); let (x, y, f, g, h) = (&u.m[0], &w.m[0], &u.m[1], &w.m[2], &u.m[3]); for s in [[x, y, f, g], [f, x, g, y], [f, g, h, &w.m[1]]] { let (a, b) = (four(s, &u.h, 0.3).c, four0(s, 0.3)); assert!((a - b).abs() < 1e-12, "{a} {b}"); } let p = [0.2, 0.5, -0.1, 0.8]; let (a, b) = (psi(f, g, &p, &u.h, 0.6).c, psi0(f, g, &p, 0.6)); for i in 0..4 { assert!((a[i] - b[i]).abs() < 1e-12); } }
    /// Numbers of the second, independent code at q = 1: common points with gravity, forms 1; here the confusion of the lines l and l + q is visible.
    #[test]
    fn finite() {
        let nodes = include_str!("../data/nodes58.txt"); for (a, st, eta, want) in [(1., include_str!("../data/J1.st"), [1.932, 0.464, -0.7836], [[-19.1111, -13.46680], [-18.1685, -13.48018], [1.90998, 3.73950], [7.31591, 10.24534], [2.49077, 2.97982]]), (2., include_str!("../data/I2.st"), [1.856, 0.441, -0.6921], [[-19.6640, -18.10845], [-20.7175, -18.12903], [2.47044, 5.24167], [9.68626, 13.78350], [2.79487, 4.02579]])] {
            let p = Point::read("", a, st, nodes, eta); let k = Kernel::new(&p, &[1.], 2, 2, [0.7, 0.45], SM); let s = k.at(0, [-8.3, 2.9, 1.7], Legs3::All, &|_, _, _| 1.); for j in 0..5 { for i in 0..2 { assert!((s[j][i] - want[j][i]).abs() < 1e-4 * want[j][i].abs(), "{a} {j} {i}: {} {}", s[j][i], want[j][i]); } } }
    }
    /// q -> 0 at random couplings against exact derive fractions: linear and quadratic loops separately.
    #[test]
    fn table() {
        let mut p = points().swap_remove(3); p.eta = [1.9, 0.45, -0.7]; let tr = ours(); let fl = Flow::new(&tr, &crate::table(kinds(&tr), &nodes(|z| p.legs(z), 2)), SM); let q = fl.quad(p.eta, 0.);
        for th in [[1., 1.], [0.3, 0.6]] { let k = Kernel::new(&p, &[1e-3], 2, 1, th, SM); for g in [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [2., 1.5, -0.7]] {
            let val = |x: f64| -> [f64; 5] { let [m, l, t] = g.map(|y| x * y); let mut c = [0.; N]; c[2] = 0.5 * l; c[6] = th[0] * m; c[7] = 0.5 * (1. - th[0]) * m; c[10] = th[1] * t; c[11] = 0.25 * (1. - th[1]) * t; let (o, _) = q.at(&c, 1.); let e = p.eta; let mu = o[6] + 2. * o[7] - (4. + e[0] + e[2]) * m; [mu, mu, 2. * (o[2] + o[3] + o[4] + o[5]) - (4. + 2. * e[2]) * l, 4. * (o[2] + o[3]) - (4. + 2. * e[2]) * 2. * l, o[10] + 4. * o[11] - (4. + e[1] + e[2]) * t] }; let (z, a, b) = (val(0.), val(1.), val(-1.));
            let s = k.at(0, g, Legs3::All, &|_, _, _| 1.); for j in 0..5 { let w = [0.5 * (a[j] - b[j]), 0.5 * (a[j] + b[j]) - z[j]]; println!("{th:?} {g:?} {j}: {:.6?} {w:.6?}", s[j]); for i in 0..2 { assert!((s[j][i] - w[i]).abs() < 1e-3 * (1. + w[i].abs()), "{th:?} {g:?} {j} {i}: {} {}", s[j][i], w[i]); } } } }
    }
}
