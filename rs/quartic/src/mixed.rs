//! Three functions of one self-dual vector together: l(Y), A(Y) (dphi)^2/2, B(Y) psi-bar i gamma d psi; Y = F^2/4. There is no series in the field.
//! Structures with the traceless T^F_mn = F_mr F_nr - Y delta_mn vanish on this background, but enter the loop through second variations: d_m phi d_n phi T_mn/2 with C = th_m A', psi-bar gamma_m d_n psi T_mn with C = th_t B'.
//! In order F^2: A = 1 + mu Y, mu = m1 + 2 m2, m1 = th_m mu; B = 1 + tau Y, tau = t1 + 4 t2, t1 = th_t tau. l is a function of Y alone, as in ode.
//! Equations: 0 = -4 l + (4 + eA) Y l' + V, 0 = eF A + (4 + eA) Y A' + WF, 0 = eP B + (4 + eA) Y B' + WP.
//! The full propagator D of the fields (h, A) in the background is inverted once per node (Y, z); everything that depends on A and B is contractions of D with constant tensors (24 numbers).
//! SU(2)_R rotations preserve F and permute the directions of q, so there is one q, and the average over directions of dphi and p is taken.
use super::{field::{basis, M4}, *};
#[path = "sheet.rs"]
pub mod sheet;
#[path = "curve.rs"]
pub mod curve;
/// Number with two small added terms: value, derivatives in the first and second, mixed.
#[derive(Clone, Copy, Default)]
struct H([f64; 4]);
type H4 = [[H; 4]; 4];
fn hm(a: &H4, b: &H4) -> H4 { let mut c = H4::default(); for i in 0..4 { for k in 0..4 { for j in 0..4 { let (x, y, o) = (a[i][k].0, b[k][j].0, &mut c[i][j].0); o[0] += x[0] * y[0]; o[1] += x[0] * y[1] + x[1] * y[0]; o[2] += x[0] * y[2] + x[2] * y[0]; o[3] += x[0] * y[3] + x[3] * y[0] + x[1] * y[2] + x[2] * y[1]; } } } c }
fn lin(a: &H4, x: f64, b: &H4, y: f64) -> H4 { std::array::from_fn(|i| std::array::from_fn(|j| H(std::array::from_fn(|k| x * a[i][j].0[k] + y * b[i][j].0[k])))) }
fn tr(a: &H4) -> H { H(std::array::from_fn(|k| (0..4).map(|i| a[i][i].0[k]).sum())) }
/// Direction of q; the three transverse ones are the other axes.
pub(crate) const DIR: [f64; 4] = [0., 0., 0., 1.];
pub(crate) const NM: usize = 9; // 5 modes of spin 2, scalar, 3 transverse photons
pub(crate) type M9 = [[f64; NM]; NM];
fn along(m: &M4) -> [f64; 4] { std::array::from_fn(|i| (0..4).map(|j| m[i][j] * DIR[j]).sum()) }
fn dot4(a: &[f64; 4], b: &[f64; 4]) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
/// Scalar exchange: average over dphi of (dphi x q)(dphi y q).
pub(crate) fn scalar(x: &M4, y: &M4) -> f64 { 0.25 * dot4(&along(x), &along(y)) }
/// Fermion exchange at G and at z G': vertices x and y, momentum of the external fermion in first order, average over its direction.
pub(crate) fn fermion(x: &M4, y: &M4) -> (f64, f64) { let tr = |m: &M4| (0..4).map(|i| m[i][i]).sum::<f64>(); let (wx, wy) = (along(x), along(y)); let (ax, ay, w) = (dot4(&wx, &DIR), dot4(&wy, &DIR), dot4(&wx, &wy)); (0.5 * (tr(x) * ay + tr(y) * ax - w), ax * ay - 0.5 * w) }
/// Constant tensors at |q| = 1, Y = 1. Second variations: 1/4 tr g^-1, Y, 1/4 tr T, 1/4 tr e, 1/4 tr e T; pair kernels: scalar (6 pairs from g^-1, Y, T), fermion at G and at G' (6 pairs each from e, Y, T).
pub(crate) struct Tensors { pub two: [M9; 5], pub y1: [f64; NM], /** first variations: g^-1, Y, T (upper indices) and e, Y, T */ pub g1: Vec<[M4; 3]>, pub e1: Vec<[M4; 3]>, sc: [M9; 6], pf: [M9; 6], pd: [M9; 6] }
const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
impl Tensors {
    pub fn new(f0: &M4) -> Tensors {
        let n4 = DIR; let t = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.]]; let b = basis(&n4, &t); let id: H4 = std::array::from_fn(|i| std::array::from_fn(|j| H([(i == j) as i32 as f64, 0., 0., 0.])));
        // g^-1, Y, T with upper indices, e, T with mixed ones - at added terms of modes i and j
        let vary = |i: usize, j: usize| -> (H4, H, H4, H4, H4) { let (mut h, mut f) = (H4::default(), H4::default()); for m in 0..4 { for n in 0..4 { f[m][n].0[0] = f0[m][n]; for (s, k) in [(1, i), (2, j)] { if k < 6 { h[m][n].0[s] = b[k][m][n]; } else { f[m][n].0[s] = n4[m] * t[k - 6][n] - n4[n] * t[k - 6][m]; } } } }
            let h2 = hm(&h, &h); let gi = lin(&lin(&id, 1., &h, -1.), 1., &h2, 0.5); let e = lin(&lin(&id, 1., &h, -0.5), 1., &h2, 0.125); let ft: H4 = std::array::from_fn(|m| std::array::from_fn(|n| f[n][m])); let ff = hm(&hm(&hm(&f, &gi), &ft), &gi); let y = H(tr(&ff).0.map(|x| 0.25 * x)); let yid: H4 = std::array::from_fn(|m| std::array::from_fn(|n| if m == n { y } else { H::default() })); let tm = lin(&ff, 1., &yid, -1.); (gi, y, hm(&gi, &tm), e, tm) };
        let mut o = Tensors { two: [[[0.; NM]; NM]; 5], y1: [0.; NM], sc: [[[0.; NM]; NM]; 6], pf: [[[0.; NM]; NM]; 6], pd: [[[0.; NM]; NM]; 6], g1: vec![], e1: vec![] }; let mut g1 = vec![]; let mut e1 = vec![]; let first = |a: &H4| -> M4 { a.map(|r| r.map(|x| x.0[1])) };
        for i in 0..NM { for j in 0..NM { let (gi, y, tu, e, tm) = vary(i, j); let q = [H(tr(&gi).0.map(|x| 0.25 * x)), y, H(tr(&tu).0.map(|x| 0.25 * x)), H(tr(&e).0.map(|x| 0.25 * x)), H(tr(&hm(&e, &tm)).0.map(|x| 0.25 * x))]; for (k, q) in q.iter().enumerate() { o.two[k][i][j] = q.0[3]; }
            if j == 0 { o.y1[i] = y.0[1]; let yi: M4 = std::array::from_fn(|m| std::array::from_fn(|n| if m == n { y.0[1] } else { 0. })); g1.push([first(&gi), yi, first(&tu)]); e1.push([first(&e), yi, first(&tm)]); } } }
        for i in 0..NM { for j in 0..NM { for (k, &(a, c)) in PAIRS.iter().enumerate() { let m = if a == c { 1. } else { 2. }; o.sc[k][i][j] = m * scalar(&g1[i][a], &g1[j][c]); let (f, d) = fermion(&e1[i][a], &e1[j][c]); (o.pf[k][i][j], o.pd[k][i][j]) = (m * f, m * d); } } }
        (o.g1, o.e1) = (g1, e1); o
    }
}
/// Nonzero mode pair (i <= j) from one block of D and its contribution to 24 contractions; the factor is 1, s_i s_j or s_i s_j Y by the CLASS table.
struct Pair { i: usize, j: usize, c: [f64; NK] }
const CLASS: [usize; NK] = [0, 1, 1, 1, 0, 1, 0, 1, 1, 2, 2, 2, 0, 1, 1, 2, 2, 2, 0, 1, 1, 2, 2, 2];
/// Blocks of modes that are not coupled to each other at any l', X, and the list of pairs.
struct Plan { blocks: Vec<Vec<usize>>, pairs: Vec<Pair>, h2: M9 }
impl Plan {
    fn new() -> Plan {
        let t = Tensors::new(&super::multi::sd(0)); let mut id: [usize; NM] = std::array::from_fn(|i| i); for i in 0..NM { for j in 0..NM { if t.two[1][i][j].abs() + (t.y1[i] * t.y1[j]).abs() > 1e-12 { let (a, b) = (id[i], id[j]); id.iter_mut().for_each(|x| if *x == b { *x = a }); } } }
        let blocks: Vec<Vec<usize>> = (0..NM).map(|k| (0..NM).filter(|i| id[*i] == k).collect()).filter(|v: &Vec<usize>| !v.is_empty()).collect(); let mut pairs = vec![];
        for b in &blocks { for (x, &i) in b.iter().enumerate() { for &j in &b[x..] { let one = |i: usize, j: usize| -> [f64; NK] { let g = if i < 6 && j < 6 { 1. } else { 0. }; let m = if i < 6 { 1. } else { 0. }; let k = [g, m, m, 1., 1., 1.]; std::array::from_fn(|q| match q { 0 => 0.5 * g * t.two[0][i][j], 1 => 0.5 * t.two[1][i][j], 2 => 0.5 * t.y1[i] * t.y1[j], 3 => 0.5 * t.two[2][i][j], 4 => 0.5 * g * t.two[3][i][j], 5 => 0.5 * t.two[4][i][j], _ => k[(q - 6) % 6] * [&t.sc, &t.pf, &t.pd][(q - 6) / 6][(q - 6) % 6][i][j] }) };
            let (u, v) = (one(i, j), one(j, i)); let c: [f64; NK] = std::array::from_fn(|q| if i == j { u[q] } else { u[q] + v[q] }); pairs.push(Pair { i, j, c }); } } }
        Plan { blocks, pairs, h2: t.two[1] }
    }
}
/// Node z: weight, 1/G of gravitons, regulators r and zeta = z r_psi = sqrt(zP) - z (their rate0 - eta r), their derivatives in z.
pub(crate) struct Site { pub w: f64, pub z: f64, pub g: [f64; 2], pub gt: [f64; 2], pub r: f64, pub rd: f64, pub s: f64, pub ds: f64, pub sd: f64, pub dsd: f64 }
impl Site {
    pub fn all(p: &Point, n: usize) -> Vec<Site> {
        grid(n).into_iter().map(|(z, w)| Site::one(p, z, w)).collect()
    }
    pub fn one(p: &Point, z: f64, w: f64) -> Site { let a = p.a; let l = p.legs(z); let r = a * (-z * z).exp(); let (pp, dp) = (z + r, 1. - 2. * z * r); let rd = 2. * r * (1. + 2. * z * z); let rdd = -4. * z * r * (1. + 2. * z * z) + 8. * z * r; let q = (z / pp).sqrt(); let qp = 0.5 / q * (pp - z * dp) / (pp * pp);
            Site { w, z, g: [1. / l.t[0], 1. / l.s[0]], gt: [-l.t[1] / l.t[0].powi(2), -l.s[1] / l.s[0].powi(2)], r, rd, s: (z * pp).sqrt() - z, ds: 0.5 * (pp + z * dp) / (z * pp).sqrt() - 1., sd: 0.5 * rd * q, dsd: 0.5 * (rdd * q + rd * qp) } }
    /// Weyl propagator at Z = b in the regulator and bz in the kinetic term (the variation of bz in z is omitted in G'): z G, z^2 G' and their rates; ep - eta, b1 = (4 + eA) dB/dln Y for the regulator r Z(Y).
    pub fn weyl(&self, bz: f64, b: f64, b1: f64, ep: f64, field: bool) -> Option<[f64; 4]> { let s = self; let (c, ct) = if field { (b, -ep * b - b1) } else { (1., -ep) }; let c0 = if field { b } else { 1. }; let (h, dh, ht, dht) = (s.z * bz + c * s.s, bz + c * s.ds, c0 * s.sd + ct * s.s, c0 * s.dsd + ct * s.ds); (h > 0.).then(|| [s.z / h, -s.z * s.z * dh / (h * h), -s.z * ht / (h * h), -s.z * s.z * (dht / (h * h) - 2. * ht * dh / (h * h * h))]) }
}
/// Which regulator the scalars and fermions have: r Z(0) or r Z(Y).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Reg { Zero, Field }
pub struct Mixed { sites: Vec<Site>, t: Plan, y1: [f64; NM], /** th_m, th_t */ pub th: [f64; 2], pub reg: Reg, n: [f64; 3], /** share of A, B loops and of the matter contribution to V: 0 - l alone, 1 - full system */ pub k: f64, /** vertex form factors at nodes q: l''; A and B at a photon with q; A - 1 in the scalar kinetic term; B - 1 for the fermion; l' - 1 for a vector of the same index and for the others */ pub ff: Vec<[f64; 6]>, /** form A'' minus form A at a photon with q: al Y^2 has its own form, the share of al in A' and A - 1 is multiplied by it too; empty - zero */ pub six: Vec<f64> }
/// Contractions: 6 second variations (g^-1, Y, Y1 Y1, T, e, e T), scalar and fermion pairs (G, G'); for D, its rate and the rate factor at eA.
const NK: usize = 24;
pub struct Moments { m: Vec<[[f64; NK]; 3]>, v: [f64; 2] }
/// Local data: l/Y, l', Y l''; A, Y A', Y^2 A''; B, Y B', Y^2 B''; eF, eP, eA.
pub type Loc = [f64; 12];
impl Mixed {
    /// n - segments in |q|; nf - numbers of scalars, vectors, Weyl.
    pub fn new(p: &Point, n: usize, nf: [f64; 3], th: [f64; 2], reg: Reg) -> Mixed {
        let sites = Site::all(p, n); Mixed { ff: vec![[1.; 6]; sites.len()], six: vec![], sites, t: Plan::new(), y1: Tensors::new(&super::multi::sd(0)).y1, th, reg, n: nf, k: 1. }
    }
    /// Nodes q^2 at which the form factors stand.
    pub fn nodes(&self) -> Vec<f64> { self.sites.iter().map(|s| s.z).collect() }
    /// Contractions at given Y, l', X = Y l''. None - the Hessian lost positivity (the scalar mode has a minus sign).
    pub fn moments(&self, y: f64, d: f64, x: f64) -> Option<Moments> {
        let mut o = Moments { m: Vec::with_capacity(self.sites.len()), v: [0.; 2] }; let nv = 3. * (self.n[1] - 1.);
        for (s, ff) in self.sites.iter().zip(&self.ff) { let (d, x, dn) = (1. + (d - 1.) * ff[4], x * ff[0], 1. + (d - 1.) * ff[5]); let (ds, sc) = self.dressed(s, y, d, x)?; let inv = ds[0]; let free = |i: usize| self.free(s, i); let q = dn * s.z + s.r; if !(q > 0.) { return None; }
            let mut m = [[0.; NK]; 3];
            for i in 0..NM { let (g, gt) = free(i); o.v[0] += 0.5 * s.w * gt * (inv[i][i] - 1. / g); if i > 5 { o.v[1] -= 0.5 * s.w * s.r * (inv[i][i] - 1. / g); } } let e = 1. / q - 1. / (s.z + s.r); o.v[0] += 0.5 * s.w * nv * s.rd * e; o.v[1] -= 0.5 * s.w * nv * s.r * e;
            let sp = [1. / q, -s.rd / (q * q), s.r / (q * q)];
            for (k, dd) in ds.iter().enumerate() { let o = &mut m[k]; for p in &self.t.pairs { let u = dd[p.i][p.j]; let f = u * sc[p.i] * sc[p.j]; let w = [u, f, f * y]; for q in 0..NK { o[q] += w[CLASS[q]] * p.c[q]; } }
                o[1] += 0.5 * nv * s.z * sp[k]; }
            o.m.push(m); }
        Some(o)
    }
    fn free(&self, s: &Site, i: usize) -> (f64, f64) { if i < 5 { (s.g[0], s.gt[0]) } else if i < 6 { (s.g[1], s.gt[1]) } else { (s.z + s.r, s.rd) } }
    /// Propagator (h, A) in the field at l' = d, Y l'' = x, its rates -D R' D (constant part and at eA) and mode factors.
    fn dressed(&self, s: &Site, y: f64, d: f64, x: f64) -> Option<([M9; 3], [f64; NM])> {
        let (ry, rz) = (y.sqrt(), s.z.sqrt()); let sc: [f64; NM] = std::array::from_fn(|i| if i < 6 { ry } else { rz }); let mut a: M9 = std::array::from_fn(|i| std::array::from_fn(|j| sc[i] * sc[j] * (d * self.t.h2[i][j] + x * self.y1[i] * self.y1[j]))); for i in 0..NM { a[i][i] += self.free(s, i).0 - if i > 5 { s.z } else { 0. }; }
        let inv = inverse(&a, &self.t.blocks)?; let mut ds = [inv, [[0.; NM]; NM], [[0.; NM]; NM]]; for b in &self.t.blocks { for (x, &i) in b.iter().enumerate() { for &j in &b[x..] { let (mut u, mut v) = (0., 0.); for &k in b { let c = inv[i][k] * inv[k][j]; u -= c * self.free(s, k).1; if k > 5 { v += c * s.r; } } ds[1][i][j] = u; ds[2][i][j] = v; } } }
        Some((ds, sc))
    }
    /// Margin to degeneracy of the propagator (h, A): determinant of the scalar mode block divided by the free one; 1 without field, 0 at the threshold. The smallest over z and z itself. (The element 1 / G_SS is not suitable for this: it goes to infinity and changes sign also where the determinant is intact.)
    pub fn gap(&self, y: f64, d: f64, x: f64) -> Option<(f64, f64)> { let b = self.t.blocks.iter().find(|b| b.contains(&5))?; let mut o = (f64::INFINITY, 0.); for (i, s) in self.sites.iter().enumerate() { let g: f64 = self.pivots(i, y, d, x).iter().filter(|p| b.contains(&p.0)).map(|p| p.1).product(); if !(g >= o.0) { o = (g, s.z); } } o.0.is_finite().then_some(o) }
    /// Own denominators of modes (h, A) at momentum z: the number before inverting the matrix after elimination of the previous ones in the block, divided by the free one. Negative or zero - the mode is degenerate.
    pub fn pivots(&self, z: usize, y: f64, d: f64, x: f64) -> Vec<(usize, f64)> { let s = &self.sites[z]; let (ry, rz) = (y.sqrt(), s.z.sqrt()); let sc: [f64; NM] = std::array::from_fn(|i| if i < 6 { ry } else { rz }); let a: M9 = std::array::from_fn(|i| std::array::from_fn(|j| sc[i] * sc[j] * (d * self.t.h2[i][j] + x * self.y1[i] * self.y1[j]) + if i == j { self.free(s, i).0 - if i > 5 { s.z } else { 0. } } else { 0. })); let mut o = vec![]; for b in &self.t.blocks { let m = b.len(); let mut c: Vec<Vec<f64>> = b.iter().map(|i| b.iter().map(|j| a[*i][*j]).collect()).collect(); for j in 0..m { o.push((b[j], c[j][j] / self.free(s, b[j]).0)); for i in j + 1..m { let f = c[i][j] / c[j][j]; for k in j..m { let v = c[j][k]; c[i][k] -= f * v; } } } } o }
    /// The smallest Y at which the margin vanishes, at l' = d and Y l'' = x (y); up to ym.
    pub fn wall(&self, d: f64, x: &dyn Fn(f64) -> f64, ym: f64) -> Option<(f64, f64)> { let ok = |y: f64| self.gap(y, d, x(y)).filter(|g| g.0 > 0.); let (mut a, mut b) = (0., f64::NAN); let n = 400; let mut z = 0.; for i in 1..=n { let y = ym * i as f64 / n as f64; match ok(y) { Some(g) => { a = y; z = g.1; } None => { b = y; break; } } } if b.is_nan() { return None; } for _ in 0..40 { let m = 0.5 * (a + b); match ok(m) { Some(g) => { a = m; z = g.1; } None => b = m } } Some((a, z)) }
    /// V, WF, WP at local data; None - Z with regulator are not positive.
    pub fn loops(&self, y: f64, m: &Moments, u: &Loc) -> Option<[f64; 3]> {
        let [_, _, _, a, a1, a2, b, b1, b2, ef, ep, ea] = *u; let mut o = [m.v[0] + ea * m.v[1], 0., 0.]; let k = 4. + ea; let field = self.reg == Reg::Field;
        let pair = |m: &[f64], c: &[f64; 3]| PAIRS.iter().zip(m).map(|(&(i, j), m)| m * c[i] * c[j]).sum::<f64>();
        for (i, ((s, m), ff)) in self.sites.iter().zip(&m.m).zip(&self.ff).enumerate() { let v = ff[1]; let w = self.six.get(i).map_or(0., |x| x * a2); let ay = (v * a1 + w) / y; let (av, bv) = (1. + (a - 1.) * v + 0.5 * w, 1. + (b - 1.) * v); let (ca, cb) = ([av, ay, self.th[0] * ay], [bv, v * b1 / y, self.th[1] * v * b1 / y]); let dt: [f64; NK] = std::array::from_fn(|i| m[1][i] + ea * m[2][i]); let d = &m[0];
            // regulator and its rate; for r Z(Y) the variation of Z at constant field is added
            let (r, rt) = if field { (a * s.r, a * (s.rd - ef * s.r) - k * a1 * s.r) } else { (s.r, s.rd - ef * s.r) }; let q = (1. + (a - 1.) * ff[2]) * s.z + r; if !(q > 0.) { return None; }
            let [g, dg, gt, dgt] = s.weyl(1. + (b - 1.) * ff[3], b, k * b1, ep, field)?;
            o[0] += self.k * s.w * 0.5 * self.n[0] * (rt / q - (s.rd - ef * s.r) / (s.z + s.r)); let h0 = s.z + s.s; o[0] += self.k * s.w * self.n[2] * 2. * (gt / g + (s.sd - ep * s.s) / h0);
            o[1] += self.k * s.w * (av * dt[0] + ca[1] * dt[1] + (v * a2 + w) / y * dt[2] + ca[2] * dt[3] - s.z * (pair(&dt[6..12], &ca) / q - pair(&d[6..12], &ca) * rt / (q * q)));
            o[2] += self.k * s.w * (bv * dt[4] + cb[1] * dt[1] + v * b2 / y * dt[2] + cb[2] * dt[5] - 0.25 * (g * pair(&dt[12..18], &cb) + gt * pair(&d[12..18], &cb) + dg * pair(&dt[18..24], &cb) + dgt * pair(&d[18..24], &cb))); }
        Some(o)
    }
}
/// Solution: nodes ln Y, [l/Y, A, B] at them, [eF, eP, eA].
#[derive(Clone)]
pub struct Sol { pub y: Vec<f64>, pub f: Vec<[f64; 3]>, pub eta: [f64; 3], pub err: f64, pub steps: usize }
type B3 = [[f64; 3]; 3];
/// Node residual, its derivatives in [l/Y, A, B] on the left, at the node, on the right and in eta.
struct Row { r: [f64; 3], m: [B3; 3], e: B3 }
const YE: f64 = 1e-5; // the equations at Y -> 0 are placed here
impl Sol {
    /// l_2, mu, tau.
    pub fn slopes(&self) -> [f64; 3] { self.f[0].map(|x| (x - 1.) / self.y[0]) }
    /// Start: f = (1 + c Y/g)^g with slope c and exponent g, which follows from eta.
    pub fn guess(y0: f64, ym: f64, n: usize, c: [f64; 3], eta: [f64; 3]) -> Sol { let g = powers(&eta); let h = (ym / y0).ln() / (n - 1) as f64; let y: Vec<f64> = (0..n).map(|i| y0 * (h * i as f64).exp()).collect(); let f = y.iter().map(|y| std::array::from_fn(|k| if g[k].abs() < 1e-3 || c[k] / g[k] < 0. { 1. + c[k] * y / (1. + 10. * y) } else { (1. + c[k] * y / g[k]).powf(g[k]) })).collect(); Sol { y, f, eta, err: f64::NAN, steps: 0 } }
}
/// Growth powers of l/Y, A, B, if the loops at infinity died out. For l this is so, for A and B not: part of the h modes in a self-dual field gets no mass.
pub fn powers(e: &[f64; 3]) -> [f64; 3] { let k = 4. + e[2]; [4. / k - 1., -e[0] / k, -e[1] / k] }
impl Mixed {
    /// Equation residuals (the first divided by Y).
    fn eqs(&self, y: f64, m: &Moments, u: &Loc) -> Option<[f64; 3]> { let v = self.loops(y, m, u)?; let k = 4. + u[11]; Some([4. * u[0] - k * u[1] - v[0] / y, u[9] * u[3] + k * u[4] + v[1], u[10] * u[6] + k * u[7] + v[2]]) }
    fn residual(&self, y: f64, u: &Loc) -> Option<[f64; 3]> { self.eqs(y, &self.moments(y, u[1], u[2])?, u) }
    /// Residual and derivatives in local data: contractions are recomputed only for l' and X.
    fn local(&self, y: f64, u: &Loc, m: &Moments) -> Option<([f64; 3], [[f64; 12]; 3])> {
        let r = self.eqs(y, m, u)?; let mut j = [[0.; 12]; 3];
        for k in 0..12 { let h = 1e-6 * if k == 2 { u[1].abs() } else if k > 8 { 1. } else { u[k / 3 * 3].abs() }; let mut v = *u; v[k] += h; let q = if k == 1 || k == 2 { self.eqs(y, &self.moments(y, v[1], v[2])?, &v)? } else { self.eqs(y, m, &v)? }; for i in 0..3 { j[i][k] = (q[i] - r[i]) / h; } }
        Some((r, j))
    }
    /// Local data of node i; at the edges - the series at Y -> 0 and a constant logarithmic slope at the far end: at large Y the second derivative term is small, and this cuts off the growing layer, while the growth power comes out by itself.
    fn at(s: &Sol, i: usize) -> Loc {
        let n = s.y.len(); let h = (s.y[1] / s.y[0]).ln(); let c = s.f[i]; let l: [f64; 3] = if i == 0 { c.map(|x| 1. + (x - 1.) * (-h).exp()) } else { s.f[i - 1] }; let r: [f64; 3] = if i + 1 == n { std::array::from_fn(|k| c[k] * c[k] / l[k]) } else { s.f[i + 1] };
        let d = |k: usize| ((r[k] - l[k]) / (2. * h), (r[k] - 2. * c[k] + l[k]) / (h * h)); let (f, a, b) = (d(0), d(1), d(2)); [c[0], c[0] + f.0, f.0 + f.1, c[1], a.0, a.1 - a.0, c[2], b.0, b.1 - b.0, s.eta[0], s.eta[1], s.eta[2]]
    }
    fn zero(s: &Sol) -> Loc { let c = s.slopes().map(|x| x * YE); [1. + c[0], 1. + 2. * c[0], 2. * c[0], 1. + c[1], c[1], 0., 1. + c[2], c[2], 0., s.eta[0], s.eta[1], s.eta[2]] }
    /// Largest residual and contractions: zeroth - at Y -> 0, further by nodes.
    fn norm(&self, s: &Sol) -> Option<(f64, Vec<Moments>)> {
        let n = s.y.len() + 1; let one = |i: usize| -> Option<(f64, Moments)> { let (y, u, c) = if i == 0 { (YE, Self::zero(s), [1.; 3]) } else { (s.y[i - 1], Self::at(s, i - 1), s.f[i - 1]) }; let m = self.moments(y, u[1], u[2])?; let r = self.eqs(y, &m, &u)?; Some(((0..3).map(|k| (r[k] / c[k]).abs()).fold(0., f64::max), m)) };
        let v: Option<Vec<(f64, Moments)>> = std::thread::scope(|t| { let one = &one; let h: Vec<_> = (0..2).map(|k| t.spawn(move || (k * n / 2..(k + 1) * n / 2).map(one).collect::<Option<Vec<_>>>())).collect(); let mut o = vec![]; for h in h { o.extend(h.join().unwrap()?); } Some(o) }); let v = v?; let e = v.iter().map(|x| x.0).fold(0., f64::max); e.is_finite().then(|| (e, v.into_iter().map(|x| x.1).collect()))
    }
    /// Largest residual midway between nodes (cubic interpolation) at Y > 1e-2 and the number of places where the Hessian is not positive there.
    pub fn check(&self, s: &Sol) -> (f64, usize) {
        let h = (s.y[1] / s.y[0]).ln(); let (mut e, mut bad) = (0f64, 0); for i in 1..s.y.len() - 2 { let y = (s.y[i] * s.y[i + 1]).sqrt(); if y < 1e-2 { continue; } let f = |k: usize, j: usize| s.f[i + j - 1][k]; let g = |k: usize| { let (a, b, c, d) = (f(k, 0), f(k, 1), f(k, 2), f(k, 3)); ((-a + 9. * b + 9. * c - d) / 16., (a - 27. * b + 27. * c - d) / (24. * h), (a - b - c + d) / (2. * h * h)) }; let (l, a, b) = (g(0), g(1), g(2));
            match self.residual(y, &[l.0, l.0 + l.1, l.1 + l.2, a.0, a.1, a.2 - a.1, b.0, b.1, b.2 - b.1, s.eta[0], s.eta[1], s.eta[2]]) { None => bad += 1, Some(r) => { e = e.max((r[0] / l.0).abs()).max((r[1] / a.0).abs()).max((r[2] / b.0).abs()) } } } (e, bad)
    }
    fn row(&self, s: &Sol, i: usize, m: &Moments) -> Option<Row> {
        let h = (s.y[1] / s.y[0]).ln(); let (r, j) = self.local(s.y[i], &Self::at(s, i), m)?; let mut o = Row { r, m: [[[0.; 3]; 3]; 3], e: [[0.; 3]; 3] }; let (a, b) = (0.5 / h, 1. / (h * h));
        for q in 0..3 { for k in 0..3 { let v = &j[q][3 * k..3 * k + 3]; // d in the value, first and second derivative in ln Y
            let (d0, d1, d2) = if k == 0 { (v[0] + v[1], v[1] + v[2], v[2]) } else { (v[0], v[1] - v[2], v[2]) }; o.m[0][q][k] = -a * d1 + b * d2; o.m[1][q][k] = d0 - 2. * b * d2; o.m[2][q][k] = a * d1 + b * d2; o.e[q][k] = j[q][9 + k]; } }
        if i == 0 { for q in 0..3 { for k in 0..3 { o.m[1][q][k] += o.m[0][q][k] * (-h).exp(); } } }
        if i + 1 == s.y.len() { for k in 0..3 { let u = s.f[i][k] / s.f[i - 1][k]; for q in 0..3 { let c = o.m[2][q][k]; o.m[1][q][k] += 2. * c * u; o.m[0][q][k] -= c * u * u; } } }
        Some(o)
    }
    /// Full system by a walk in the loop share k from l alone; pair - solution and the share reached.
    pub fn walk(&mut self, ym: f64, n: usize) -> Option<(Sol, f64)> {
        self.k = 0.; let mut s = self.solve(&Sol::guess(1e-4, ym, n, [3., 0., 0.], [0., 0., -0.47]))?; let (mut k, mut h) = (0., 0.25f64); while k < 1. { let q = (k + h).min(1.); self.k = q; match self.solve(&s) { Some(v) => { s = v; k = q; h *= 1.5; } None => { h *= 0.5; if h < 1e-3 { self.k = k; break; } } } } Some((s, k))
    }
    /// Newton on the whole grid: block tridiagonal matrix with three eta columns, elimination from the far end.
    pub fn solve(&self, start: &Sol) -> Option<Sol> {
        let n = start.y.len(); let mut s = start.clone(); let mut mo; (s.err, mo) = self.norm(&s)?;
        for step in 0..60 { s.steps = step; if s.err < 1e-9 { return Some(s); }
            let rows: Vec<Option<Row>> = std::thread::scope(|t| { let (s, mo) = (&s, &mo); let h: Vec<_> = (0..2).map(|k| t.spawn(move || (k * n / 2..(k + 1) * n / 2).map(|i| self.row(s, i, &mo[i + 1])).collect::<Vec<_>>())).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() }); let mut rows: Vec<Row> = rows.into_iter().collect::<Option<_>>()?;
            let mut inv: Vec<[[f64; 7]; 3]> = vec![[[0.; 7]; 3]; n]; // B^-1 [left block, eta, -residual]
            for i in (0..n).rev() { let r = &rows[i]; let rhs: [[f64; 7]; 3] = std::array::from_fn(|q| std::array::from_fn(|k| if k < 3 { r.m[0][q][k] } else if k < 6 { r.e[q][k - 3] } else { -r.r[q] })); if i == 0 { break; } let x = gauss(r.m[1], rhs)?; inv[i] = x; let p = &mut rows[i - 1]; let c = p.m[2]; for q in 0..3 { for k in 0..3 { for u in 0..3 { p.m[1][q][u] -= c[q][k] * x[k][u]; p.e[q][u] -= c[q][k] * x[k][3 + u]; } p.r[q] += c[q][k] * x[k][6]; } } }
            let (r0, j0) = self.local(YE, &Self::zero(&s), &mo[0])?; let q0 = YE / s.y[0]; let mut a = [[0.; 6]; 6]; let mut b = [[0.; 1]; 6]; // node 0 and eta
            for q in 0..3 { for k in 0..3 { a[q][k] = rows[0].m[1][q][k]; a[q][3 + k] = rows[0].e[q][k]; let v = &j0[q][3 * k..3 * k + 3]; a[3 + q][k] = q0 * if k == 0 { v[0] + 2. * v[1] + 2. * v[2] } else { v[0] + v[1] }; a[3 + q][3 + k] = j0[q][9 + k]; } b[q][0] = -rows[0].r[q]; b[3 + q][0] = -r0[q]; }
            let x = gauss(a, b)?; let mut df = vec![[x[0][0], x[1][0], x[2][0]]]; let de = [x[3][0], x[4][0], x[5][0]]; for i in 1..n { let v = &inv[i]; let p = df[i - 1]; df.push(std::array::from_fn(|q| v[q][6] - (0..3).map(|k| v[q][k] * p[k] + v[q][3 + k] * de[k]).sum::<f64>())); }
            let mut t = 1.; loop { let mut v = s.clone(); for (f, d) in v.f.iter_mut().zip(&df) { for k in 0..3 { f[k] += t * d[k]; } } for k in 0..3 { v.eta[k] += t * de[k]; } if v.f.iter().flatten().all(|x| *x > 0.) && v.eta[2] > -4. { if let Some((e, m)) = self.norm(&v) { if e < s.err * (1. - 0.1 * t) { v.err = e; s = v; mo = m; break; } } } t *= 0.5; if t < 1e-5 { return if s.err < 1e-7 { Some(s) } else { None }; } } }
        None
    }
}
/// Gauss with row selection: x = a^-1 b.
fn gauss<const N: usize, const M: usize>(mut a: [[f64; N]; N], mut b: [[f64; M]; N]) -> Option<[[f64; M]; N]> {
    for k in 0..N { let p = (k..N).max_by(|i, j| a[*i][k].abs().total_cmp(&a[*j][k].abs()))?; a.swap(k, p); b.swap(k, p); if a[k][k] == 0. || !a[k][k].is_finite() { return None; } for i in k + 1..N { let f = a[i][k] / a[k][k]; for j in k..N { a[i][j] -= f * a[k][j]; } for j in 0..M { b[i][j] -= f * b[k][j]; } } }
    for k in (0..N).rev() { for j in 0..M { let mut x = b[k][j]; for i in k + 1..N { x -= a[k][i] * b[i][j]; } b[k][j] = x / a[k][k]; } } Some(b)
}
/// Inverse of a symmetric matrix that has exactly one negative direction - the scalar h (index 5).
fn inverse(a: &M9, blocks: &[Vec<usize>]) -> Option<M9> {
    let mut o = [[0.; NM]; NM]; let mut neg = 0;
    for b in blocks { let m = b.len(); let mut l = [[0.; NM]; NM]; let mut di = [0.; NM]; let mut n = [[0.; NM]; NM]; // LDL^T; n - L^-1
        for j in 0..m { let mut w = [0.; NM]; let mut x = a[b[j]][b[j]]; for k in 0..j { w[k] = l[j][k] * di[k]; x -= l[j][k] * w[k]; } if x < 0. { neg += 1; } if x == 0. || !x.is_finite() { return None; } di[j] = x; for i in j + 1..m { let mut y = a[b[i]][b[j]]; for k in 0..j { y -= l[i][k] * w[k]; } l[i][j] = y / x; } }
        for j in 0..m { n[j][j] = 1.; for i in j + 1..m { let mut x = -l[i][j]; for k in j + 1..i { x -= l[i][k] * n[k][j]; } n[i][j] = x; } }
        for i in 0..m { for j in i..m { let x = (j..m).map(|k| n[k][i] * n[k][j] / di[k]).sum(); o[b[i]][b[j]] = x; o[b[j]][b[i]] = x; } } }
    (neg == 1).then_some(o)
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Without matter, l and eta_A are the same as in ode.
    #[test]
    fn alone() {
        let p = &points()[3]; let mut m = Mixed::new(p, 2, SM, [0., 0.], Reg::Zero); m.k = 0.; let s = m.solve(&Sol::guess(1e-4, 100., 200, [3., 0., 0.], [0., 0., -0.47])).unwrap(); assert!((s.eta[2] + 0.46453).abs() < 2e-4 && (s.slopes()[0] - 3.013).abs() < 0.01);
    }
    /// Full system: the residual between nodes is small, the step and the far edge do not affect eta, both regulators are close.
    #[test]
    fn full() {
        let p = &points()[3]; let mut e = vec![]; for (reg, ym, n) in [(Reg::Zero, 10., 150), (Reg::Zero, 3., 250), (Reg::Field, 10., 150)] { let mut m = Mixed::new(p, 2, SM, [0.4, 0.6], reg); let (s, k) = m.walk(ym, n).unwrap(); let q = m.check(&s); assert!(k == 1. && q.0 < 0.05 && q.1 == 0, "{q:?}"); e.push(s.eta); }
        for i in 0..3 { assert!((e[0][i] - e[1][i]).abs() < 3e-4, "{e:?}"); } assert!((e[0][0] - e[2][0]).abs() < 0.02 && (e[0][1] - e[2][1]).abs() < 0.01, "{e:?}");
    }
    /// Orders Y^0 and Y^1 (for l - Y^1 and Y^2) against the exact fractions of derive: couplings f1, m1, m2, t1, t2.
    #[test]
    fn table() {
        let p = &points()[3]; let tr = ours(); let fl = Flow::new(&tr, &crate::table(kinds(&tr), &nodes(|z| p.legs(z), 2)), SM); let e = [0.4, 0.2, -0.6];
        for (l2, mu, tau, th) in [(0., 0., 0., [0., 0.]), (3., 0., 0., [0., 0.]), (0., 5., 0., [0., 0.]), (0., 5., 0., [1., 0.]), (0., 0., 3., [0., 0.]), (0., 0., 3., [0., 1.]), (2., 7., 4., [0.4, 0.7])] {
            let mx = Mixed::new(p, 2, SM, th, Reg::Zero); let mut g = [0.; N]; g[2] = 0.5 * l2; g[6] = th[0] * mu; g[7] = 0.5 * (1. - th[0]) * mu; g[10] = th[1] * tau; g[11] = 0.25 * (1. - th[1]) * tau;
            let at = |y: f64| { let u: Loc = [0., 1. + 2. * l2 * y, 2. * l2 * y, 1. + mu * y, mu * y, 0., 1. + tau * y, tau * y, 0., e[0], e[1], e[2]]; let v = mx.loops(y, &mx.moments(y, u[1], u[2]).unwrap(), &u).unwrap(); [v[0] / y, v[1], v[2]] };
            let (h, a, b, c) = (1e-5, at(1e-5), at(2e-5), at(3e-5)); let z: [f64; 3] = std::array::from_fn(|i| 3. * a[i] - 3. * b[i] + c[i]); let d: [f64; 3] = std::array::from_fn(|i| (-2.5 * a[i] + 4. * b[i] - 1.5 * c[i]) / h);
            let w = fl.eta(&g, e); let (q, _) = fl.quad(e, 0.).at(&g, 1.); let free: Vec<f64> = (0..N).map(|i| q[i] - g[i] * (4. + (0..3).map(|x| LEGS[i][x] * e[x]).sum::<f64>())).collect(); // without the scale part
            let want = [2. * (free[2] + free[3] + free[4] + free[5]), free[6] + 2. * free[7], free[10] + 4. * free[11]]; let (za, zf, zp) = (z[0] + w[2], z[1] + w[0], z[2] + w[1]); assert!(za.abs() + zf.abs() + zp.abs() < 1e-8, "eta: {za} {zf} {zp}");
            for i in 0..3 { assert!((d[i] - want[i]).abs() < 2e-6 * want[i].abs() + 1e-5, "{i}: {} {} at l2 {l2} mu {mu} tau {tau}", d[i], want[i]); }
        }
    }
}
