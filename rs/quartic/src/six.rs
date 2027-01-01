//! Vertices of six fields (dphi)^2 F^4 in forward scattering: four fields are constant, two carry +-q. All loops without eight-field vertices.
//! The background is a polynomial: x X0 + f F0. Hessians and vertices of the wave e are obtained from the Lagrangian on nilpotent numbers e, e*, u (l), w (l or l + q) with coefficients that are polynomials in x, f;
//! D is expanded in x, f to the needed degree. The Lagrangian is the same as for mixed: l(Y) + A(Y) Lx + th_m A'(Y) (W - Y Lx), W = |E F^T H X|^2/2, l = Y + l_2 Y^2 + l_3 Y^3, A = 1 + mu Y + al Y^2.
//! Order x^2 f^2 - the F wave, order f^4 - the X wave. Fermions do not take part: they have no couplings with dphi (s = 0).
use super::*;
type V4 = [f64; 4];
/// Monomials x^a f^b.
pub struct Mono { list: Vec<(usize, usize)>, /** for degree i - pairs (j, i + j) */ mul: Vec<Vec<(u8, u8)>>, /** place of the degree (a, b) */ ix: [[u8; 9]; 5] }
impl Mono { fn new(a: usize, b: usize) -> Mono { let list: Vec<(usize, usize)> = (0..=a).flat_map(|i| (0..=b).map(move |j| (i, j))).collect(); let at = |p: (usize, usize)| list.iter().position(|x| *x == p); let mul = list.iter().map(|p| list.iter().enumerate().filter_map(|(j, q)| at((p.0 + q.0, p.1 + q.1)).map(|k| (j as u8, k as u8))).collect()).collect(); let mut ix = [[255; 9]; 5]; for (k, p) in list.iter().enumerate() { ix[p.0][p.1] = k as u8; } Mono { list, mul, ix } } fn at(&self, a: usize, b: usize) -> usize { self.list.iter().position(|x| *x == (a, b)).unwrap() } }
type Poly<const M: usize> = [f64; M];
fn pm<const M: usize>(t: &Mono, a: &Poly<M>, b: &Poly<M>, x: f64, o: &mut Poly<M>) { for (a, m) in a.iter().zip(&t.mul) { if *a != 0. { let y = x * a; for (j, k) in m { o[*k as usize] += y * b[*j as usize]; } } } }
/// Nilpotent number: bits e = 1, e* = 2, u = 4, w = 8; nz - nonzero parts.
#[derive(Clone, Copy)]
struct Nil<const M: usize> { c: [Poly<M>; 16], nz: u16 }
impl<const M: usize> Nil<M> {
    const O: Nil<M> = Nil { c: [[0.; M]; 16], nz: 0 };
    fn add(&mut self, m: usize, k: usize, x: f64) { self.c[m][k] += x; self.nz |= 1 << m; }
    fn plus(&mut self, x: f64, o: &Nil<M>) { for m in 0..16 { if o.nz >> m & 1 == 1 { for k in 0..M { self.c[m][k] += x * o.c[m][k]; } } } self.nz |= o.nz; }
    fn mul(&self, t: &Mono, o: &Nil<M>) -> Nil<M> { let mut r = Nil::O; for m in 0..16 { if self.nz >> m & 1 == 0 { continue; } for n in 0..16 { if m & n == 0 && o.nz >> n & 1 == 1 { pm(t, &self.c[m], &o.c[n], 1., &mut r.c[m | n]); r.nz |= 1 << (m | n); } } } r }
    /// Only the part m.
    fn part(&self, t: &Mono, o: &Nil<M>, m: usize) -> Poly<M> { let mut r = [0.; M]; for n in 0..16 { if n & !m == 0 && self.nz >> n & 1 == 1 && o.nz >> (m ^ n) & 1 == 1 { pm(t, &self.c[n], &o.c[m ^ n], 1., &mut r); } } r }
}
/// Field in the Lagrangian: bit, powers of x and f, the field itself, kind number.
#[derive(Clone, Copy)]
struct Leg { m: usize, x: usize, f: usize, v: Fld, n: u8 }
fn mv(m: &M4, v: &V4) -> V4 { std::array::from_fn(|i| m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2] + m[i][3] * v[3]) }
fn dot(a: &V4, b: &V4) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] }
/// 1 + a h + b h^2 on a vector, h = u h0 + w h1; parts 1, u, w, uw.
fn act(h: &[Option<&M4>; 2], a: f64, b: f64, y: &[V4; 4]) -> [V4; 4] { let mut o = *y; let mut add = |k: usize, x: f64, v: V4| for i in 0..4 { o[k][i] += x * v[i]; };
    let p: [Option<V4>; 2] = std::array::from_fn(|i| h[i].map(|h| mv(h, &y[0]))); for i in 0..2 { if let Some(v) = p[i] { add(1 + i, a, v); } if let Some(h) = h[i] { add(3, a, mv(h, &y[2 - i])); } } if let (Some(h0), Some(h1), Some(p0), Some(p1)) = (h[0], h[1], p[0], p[1]) { add(3, b, mv(h0, &p1)); add(3, b, mv(h1, &p0)); } o }
const HM: [usize; 4] = [0, 4, 8, 12];
/// Y, Lx and W at given fields and h modes. Fields of different indices do not mix in Y and Lx, W is summed over pairs of indices.
fn objects<const M: usize>(t: &Mono, legs: &[Leg], h: [Option<&M4>; 2]) -> [Nil<M>; 3] {
    let mut o = [Nil::O; 3]; let deg = |x: usize, f: usize| { let k = t.ix[x][f]; (k != 255).then_some(k as usize) };
    for (i, a) in legs.iter().enumerate() { for b in &legs[i..] { if a.n != b.n || a.m & b.m != 0 { continue; } let Some(k) = deg(a.x + b.x, a.f + b.f) else { continue }; let s = if std::ptr::eq(a, b) { 0.5 } else { 1. }; let m = a.m | b.m; let (q, c0) = match (&a.v, &b.v) { (Fld::X(x), Fld::X(y)) => (1, dot(x, y)), (Fld::F(x), Fld::F(y)) => (0, 0.5 * dd(x, y)), _ => continue };
        o[q].add(m, k, s * c0); if h[0].is_none() && h[1].is_none() { continue; } let st = stress(&a.v, &b.v).unwrap(); for i in 0..2 { if let Some(h) = h[i] { o[q].add(m | HM[1 + i], k, -s * dd(h, &st)); } }
        if let (Some(g), Some(h)) = (h[0], h[1]) { let mut y = dd(&mm(g, h), &st); if let (Fld::F(a), Fld::F(b)) = (&a.v, &b.v) { y += 0.5 * (dd(&mm(g, a), &mm(b, h)) + dd(&mm(g, b), &mm(a, h))); } o[q].add(m | 12, k, s * y); } } }
    // W: vector E F^T H X for each pair of indices (X, F)
    let (mut vs, mut nv) = ([(0u8, 0u8, 0usize, 0usize, [0.; 4]); 64], 0); for x in legs { let Fld::X(xv) = &x.v else { continue }; let hx = act(&h, -1., 0.5, &[*xv, [0.; 4], [0.; 4], [0.; 4]]); for f in legs { let Fld::F(fm) = &f.v else { continue }; if x.m & f.m != 0 { continue; } let Some(k) = deg(x.x + f.x, x.f + f.f) else { continue }; let ft = tr(fm); let y = act(&h, -0.5, 0.125, &hx.map(|v| mv(&ft, &v))); for (j, v) in y.iter().enumerate() { if HM[j] == 0 || (HM[j] & 4 == 0 || h[0].is_some()) && (HM[j] & 8 == 0 || h[1].is_some()) { vs[nv] = (x.n, f.n, x.m | f.m | HM[j], k, *v); nv += 1; } } } }
    let v = &vs[..nv]; for (i, a) in v.iter().enumerate() { for b in &v[i..] { if a.2 & b.2 != 0 || (a.0, a.1) != (b.0, b.1) { continue; } let (p, q) = (t.list[a.3], t.list[b.3]); if let Some(k) = deg(p.0 + q.0, p.1 + q.1) { o[2].add(a.2 | b.2, k, dot(&a.4, &b.4) * if std::ptr::eq(a, b) { 0.5 } else { 1. }); } } } o
}
/// Terms of the Lagrangian: free, mu, l_2, al, l_3.
const NT: usize = 5;
/// Parts of the Lagrangian at mask m.
fn terms<const M: usize>(t: &Mono, o: &[Nil<M>; 3], th: f64, m: usize, on: [bool; NT]) -> [Poly<M>; NT] { let [y, l, w] = o; let mut a = y.c[m]; for k in 0..M { a[k] += l.c[m][k]; } let mut r = [a, [0.; M], [0.; M], [0.; M], [0.; M]]; if on[1] && !on[3] { r[1] = y.part(t, l, m); for k in 0..M { r[1][k] = (1. - th) * r[1][k] + th * w.c[m][k]; } } if on[3] { let yl = y.mul(t, l); for k in 0..M { r[1][k] = (1. - th) * yl.c[m][k] + th * w.c[m][k]; } let mut c = Nil::O; c.plus(1. - 2. * th, &yl); c.plus(2. * th, w); r[3] = y.part(t, &c, m); } if on[4] { let yy = y.mul(t, y); r[2] = yy.c[m]; r[4] = yy.part(t, y, m); } else if on[2] { r[2] = y.part(t, y, m); } r }
/// Mode: h or a field with an index.
#[derive(Clone, Copy)]
enum Mode { H(M4), P(Fld, u8) }
/// Form factor of a term: (term number 1..4, half-sums of the squared momenta of scalars, photons and h).
pub type Form<'a> = &'a (dyn Fn(usize, [f64; 3]) -> f64 + Sync);
/// Couplings mu, l_2, al, l_3.
pub type Coup = [f64; 4];
/// Rates: [0] - along minus across (al itself), [1] - across, [2] - vector of a different index, [3] - scalar in a field of one index, [4] - scalar in fields of two different indices (average over six directions of the second field); everything in units of al, without the scale part.
pub type Six = [f64; 5];
type Mat<const M: usize> = Vec<Vec<Poly<M>>>;
fn zero<const M: usize>(n: usize, m: usize) -> Mat<M> { vec![vec![[0.; M]; m]; n] }
fn mat<const M: usize>(t: &Mono, a: &Mat<M>, b: &Mat<M>) -> Mat<M> { let mut o = zero(a.len(), b[0].len()); for (i, r) in a.iter().enumerate() { for (k, x) in r.iter().enumerate() { if x.iter().all(|x| *x == 0.) { continue; } for (j, y) in b[k].iter().enumerate() { if y.iter().any(|y| *y != 0.) { pm(t, x, y, 1., &mut o[i][j]); } } } } o }
/// Field kind: 0 - h (10 components), 1 - X (4), 2 - F (6); place of the component.
const UP: [&[(usize, usize)]; 3] = [&[(0, 0), (1, 1), (2, 2), (3, 3), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], &[(0, 0), (1, 1), (2, 2), (3, 3)], &[(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]];
/// Component number i of a field of kind k with index n.
fn unit(k: usize, i: usize, n: u8) -> Mode { let (a, b) = UP[k][i]; let mut m = [[0.; 4]; 4]; m[a][b] = 1.; match k { 0 => { m[b][a] = 1.; Mode::H(m) } 1 => Mode::P(Fld::X(std::array::from_fn(|j| (a == j) as i32 as f64)), n), _ => { m[b][a] = -1.; Mode::P(Fld::F(m), n) } } }
/// Second variation of term t with respect to components i, j at monomial k.
struct Cell { i: u8, j: u8, t: u8, k: u8, c: f64 }
/// Block of fields: kinds and indices.
type Block = Vec<(usize, u8)>;
/// Second variation between blocks: by pairs of kinds.
type Cells = Vec<Vec<Vec<Cell>>>;
/// Wave: a field at |q| = 1 and the contributions: tadpoles (block, whose D, multiplicity = constant + coefficient * N_v), pairs of vertices (blocks, multiplicity).
struct Wave { f: usize, tad: Vec<(usize, f64, f64, Cells)>, two: Vec<(usize, usize, f64, f64, Cells)> }
/// Background with waves; total degree top (monomial).
struct Cfg { t: Mono, top: usize, blocks: Vec<Block>, bg: Vec<Cells>, waves: Vec<Wave>, tree: Vec<f64> }
/// Second variation at mask m; the wave e on bits 1 (and 2 at m = 15).
fn cells<const M: usize>(t: &Mono, th: f64, back: &[Leg], a: &Block, b: &Block, e: Option<&(Fld, u8)>, m: usize) -> Cells {
    a.iter().map(|&(ka, na)| b.iter().map(|&(kb, nb)| { let mut out = vec![]; for i in 0..UP[ka].len() { for j in 0..UP[kb].len() { let mut legs = back.to_vec(); if let Some((v, n)) = e { for bit in [1, 2] { if m & bit != 0 { legs.push(Leg { m: bit, x: 0, f: 0, v: *v, n: *n }); } } } let u = [unit(ka, i, na), unit(kb, j, nb)]; let mut h = [None, None]; for (i, u) in u.iter().enumerate() { match u { Mode::H(x) => h[i] = Some(x), Mode::P(v, n) => legs.push(Leg { m: 4 << i, x: 0, f: 0, v: *v, n: *n }) } }
        let c = terms::<M>(t, &objects(t, &legs, h), th, m, [true; NT]); for (s, c) in c.iter().enumerate() { if s == 0 && m == 12 && ka > 0 && kb > 0 { continue; } for (k, c) in c.iter().enumerate() { if *c != 0. { out.push(Cell { i: i as u8, j: j as u8, t: s as u8, k: k as u8, c: *c }); } } } } } out }).collect()).collect()
}
/// Modes of a block at momentum l: (place of the kind in the block, components, row in reg).
type Line = Vec<(usize, [f64; 10], usize)>;
fn line(b: &Block, u: &Modes) -> Line { let mut o = vec![]; let put = |k: usize, m: &Mode| -> [f64; 10] { let mut c = [0.; 10]; for (c, &(i, j)) in c.iter_mut().zip(UP[k]) { *c = match m { Mode::H(m) | Mode::P(Fld::F(m), _) => m[i][j], Mode::P(Fld::X(v), _) => v[i] }; } c }; for (s, &(k, n)) in b.iter().enumerate() { match k { 0 => for (i, h) in u.h.iter().enumerate() { o.push((s, put(0, &Mode::H(*h)), i)); }, 1 => o.push((s, put(1, &Mode::P(u.m[0], n)), 6)), _ => for i in 1..4 { o.push((s, put(2, &Mode::P(u.m[i], n)), 6 + i)); } } } o }
/// Point, couplings, numbers of fields and forms.
struct Task<'a> { p: &'a Point, g: Coup, nf: [f64; 3], form: Form<'a> }
impl Task<'_> {
    /// Second variation in the modes; z - squares of the momenta of both lines, e - kind of the wave and its half-sum, x - factor (power of |q|).
    #[allow(clippy::too_many_arguments)]
    fn project<const M: usize>(&self, c: &Cells, a: &Block, b: &Block, u: &Line, w: &Line, z: [f64; 2], e: Option<(usize, f64)>, x: f64) -> Mat<M> {
        let mut o = zero::<M>(u.len(), w.len()); for (sa, c) in c.iter().enumerate() { for (sb, c) in c.iter().enumerate() { if c.is_empty() { continue; } let mut s = [0.; 3]; for (k, z) in [(a[sa].0, z[0]), (b[sb].0, z[1])] { s[match k { 0 => 2, 1 => 0, _ => 1 }] += 0.5 * z; } if let Some((t, q)) = e { s[t] += q; } let g: [f64; NT] = std::array::from_fn(|t| if t == 0 { x } else if self.g[t - 1] == 0. { 0. } else { x * self.g[t - 1] * (self.form)(t, s) });
            let col: Vec<usize> = (0..w.len()).filter(|j| w[*j].0 == sb).collect(); let mut y = [[[0.; M]; 6]; 10]; let mut hit = [false; 10]; for c in c { let v = c.c * g[c.t as usize]; if v == 0. { continue; } hit[c.i as usize] = true; for (y, j) in y[c.i as usize].iter_mut().zip(&col) { y[c.k as usize] += v * w[*j].1[c.j as usize]; } }
            for (o, u) in o.iter_mut().zip(u) { if u.0 != sa { continue; } for i in 0..10 { let v = u.1[i]; if !hit[i] || v == 0. { continue; } for (y, j) in y[i].iter().zip(&col) { for k in 0..M { o[*j][k] += v * y[k]; } } } } } } o
    }
    /// D = D0 - D0 K D by powers of the background and its rate D r D.
    fn dress<const M: usize>(&self, cf: &Cfg, b: usize, m: &Line, z: f64, r: &Reg) -> (Mat<M>, Mat<M>) {
        let t = &cf.t; let n = m.len(); let d: Vec<f64> = m.iter().map(|m| r.d[m.2]).collect(); let mut a = self.project::<M>(&cf.bg[b], &cf.blocks[b], &cf.blocks[b], m, m, [z, z], None, 1.); for i in 0..n { for x in a[i].iter_mut() { x.iter_mut().for_each(|x| *x *= -d[i]); x[0] = 0.; } }
        let mut o = zero::<M>(n, n); for i in 0..n { o[i][i][0] = d[i]; } for _ in 0..t.list.last().map(|p| p.0 + p.1).unwrap() { let mut y = mat(t, &a, &o); for i in 0..n { y[i][i][0] += d[i]; } o = y; }
        let mut y = o.clone(); for r1 in y.iter_mut() { for (j, x) in r1.iter_mut().enumerate() { let c = r.v[m[j].2] / (d[j] * d[j]); x.iter_mut().for_each(|x| *x *= c); } } (mat(t, &y, &o), o)
    }
    /// Contribution of node l of one background: for each q and each wave.
    fn node<const M: usize>(&self, cf: &Cfg, l: &V4, qs: &[f64]) -> Vec<Vec<f64>> {
        let t = &cf.t; let zl = dot(l, l); let r = reg(self.p, zl); let u = modes(l); let lines: Vec<Line> = cf.blocks.iter().map(|b| line(b, &u)).collect(); let dl: Vec<(Mat<M>, Mat<M>)> = (0..cf.bg.len()).map(|b| self.dress(cf, b, &lines[b], zl, &r)).collect(); let nv = self.nf[1];
        qs.iter().map(|&q| { let k = [l[0], l[1], l[2], l[3] + q]; let zk = dot(&k, &k); let (r, u) = (reg(self.p, zk), modes(&k)); let kl: Vec<Line> = cf.blocks.iter().map(|b| line(b, &u)).collect(); let dk: Vec<Mat<M>> = (0..cf.bg.len()).map(|b| self.dress(cf, b, &kl[b], zk, &r).1).collect();
            cf.waves.iter().map(|w| { let mut s = 0.; let mut o = [0.; M];
                for (b, m, mv, c) in &w.tad { let x = self.project::<M>(c, &cf.blocks[*b], &cf.blocks[*b], &lines[*b], &lines[*b], [zl, zl], Some((w.f, q * q)), q * q); let d = &dl[(*b).min(cf.bg.len() - 1)].0; o = [0.; M]; for (x, d) in x.iter().zip(d) { for (x, d) in x.iter().zip(d) { pm(t, x, d, 0.5, &mut o); } } s += (m + mv * nv) * o[cf.top]; } // for A of the third index D is the same as for the second
                // two vertices; the rate on line l, the second half is the substitution l -> -l - q
                for (a, b, m, mv, c) in &w.two { let v = self.project::<M>(c, &cf.blocks[*a], &cf.blocks[*b], &lines[*a], &kl[*b], [zl, zk], Some((w.f, 0.5 * q * q)), q); let y = mat(t, &mat(t, &dl[*a].0, &v), &dk[*b]); o = [0.; M]; for (y, v) in y.iter().zip(&v) { for (y, v) in y.iter().zip(v) { pm(t, y, v, 1., &mut o); } } s -= (m + mv * nv) * o[cf.top]; } let _ = o; s }).collect() }).collect()
    }
}
/// Average over the loop of a six-field vertex: photon line l, wave with momentum q; f(q^2, l^2) is the form, the average of 1 equals 1.
pub fn average(p: &Point, q2: f64, f: impl Fn(f64, f64) -> f64) -> f64 { let (mut a, mut b) = (0., 0.); for (z, w) in grid(2) { let c = w * z * reg(p, z).v[7]; a += c * f(q2, z); b += c; } a / b }
/// Weights of the photon forms (along, across, different index) in the (F^2)^2 (dphi)^2 loop of twelve vectors: sums over polarizations and average over directions. For the scalar the first two are a field of the same index.
pub const MIX: [f64; 3] = [6. / 222., 18. / 222., 198. / 222.];
/// Contribution of the eight-field vertices: constant R8, R8 [1 + (g - 1) z/(1 + z)] with g = 0 or another, or a falloff as for the coupling itself.
#[derive(Clone, Copy, PartialEq)]
pub enum Eight { Run(f64), Fade }
/// Forms phi_6(z) at the points zs: [photon with weights mix, scalar]. src - (q, rates) in increasing q from zero; al, d - the coupling and its exponent.
pub fn shapes(src: &[(f64, Six)], al: f64, d: f64, mix: [f64; 3], r8: Eight, zs: &[f64]) -> Option<[Vec<f64>; 2]> {
    let val = |j: usize, k: usize| -> f64 { let s = &src[k].1; if j == 1 { (MIX[0] + MIX[1]) * s[3] + MIX[2] * s[4] } else { (0..3).map(|m| mix[m] * s[m]).sum() } }; let fade = r8 == Eight::Fade; if fade && (0..2).any(|j| -val(j, 0) / al <= 0.) { return None; } // exponent d + R8/al = -S(0)/al
    let at = |j: usize, q: f64| -> f64 { let n = src.len(); let i = src.partition_point(|x| x.0 <= q).clamp(2, n - 2) - 2; (i..i + 4).map(|k| val(j, k) * (i..i + 4).filter(|m| *m != k).map(|m| (q - src[m].0) / (src[k].0 - src[m].0)).product::<f64>()).sum() }; // cubic polynomial through the four nearest q
    let top = src.last().unwrap().0; let qs: Vec<f64> = (0..=80).map(|i| top * i as f64 / 80.).collect(); Some(std::array::from_fn(|j| { let r = -d * al - at(j, 0.); let t: Vec<[f64; 4]> = qs.iter().map(|q| [at(j, *q) + match r8 { Eight::Run(g) => r * (1. + (g - 1.) * q * q / (1. + q * q)), Eight::Fade => 0. }, 0., 0., 0.]).collect(); Shape::from(&qs, &t).factor(0, d + if fade { r / al } else { 0. }, 0., Own::No, zs) }))
}
/// Tree: coefficient of e e* at order top from the term al = 1.
fn tree<const M: usize>(t: &Mono, top: usize, th: f64, back: &[Leg], e: &(Fld, u8)) -> f64 { let mut legs = back.to_vec(); for m in [1, 2] { legs.push(Leg { m, x: 0, f: 0, v: e.0, n: e.1 }); } terms::<M>(t, &objects(t, &legs, [None, None]), th, 3, [true; NT])[3][top] }
/// Second variations of all backgrounds and waves in a constant basis: they do not depend on momenta, couplings or the point, computed once per theta_m.
pub struct Table { /** X0 along four axes and f F0; waves: 3 of own index, 3 of another, along the field */ photon: Vec<Cfg>, /** f F0, the wave is a scalar */ one: Cfg, /** f F0 and x F' of another index along six directions, the wave is a scalar */ pair: Vec<Cfg> }
impl Table {
    pub fn new(th: f64) -> Table {
        let q = [0., 0., 0., 1.]; let mu = modes(&q); let f = Leg { m: 0, x: 0, f: 1, v: Fld::F(sd(0)), n: 1 }; let s0 = sd(0); let al: V4 = std::array::from_fn(|m| s0[m][3]); let sc = (mu.m[0], 1); let ph: Vec<(Fld, u8)> = [1, 2].iter().flat_map(|n| mu.m[1..].iter().map(move |m| (*m, *n))).chain([(Fld::F(wedge(&q, &al)), 1)]).collect();
        // scalars of other indices give no contribution at these orders
        fn make<const M: usize>(t: Mono, top: usize, th: f64, back: &[Leg], main: Block, spare: [u8; 2], es: &[(Fld, u8)]) -> Cfg {
            let blocks: Vec<Block> = vec![main, vec![(2, spare[0])], vec![(2, spare[1])]]; let c = |a: usize, b: usize, e: Option<&(Fld, u8)>, m: usize| cells::<M>(&t, th, back, &blocks[a], &blocks[b], e, m); let bg = vec![c(0, 0, None, 12), c(1, 1, None, 12)]; let used = (spare[0] - 1) as f64; // vectors in the main block
            let waves = es.iter().map(|e| { let other = e.1 == spare[0]; let te = matches!(e.0, Fld::F(_)); let tad = if other { vec![(0, 1., 0.), (1, 1., 0.), (2, -used - 1., 1.)] } else { vec![(0, 1., 0.), (1, -used, 1.)] }; let two = if other { vec![(0, 1, 1., 0.), (1, 0, 1., 0.)] } else if te { vec![(0, 0, 1., 0.), (1, 1, -used, 1.)] } else { vec![(0, 0, 1., 0.)] };
                Wave { f: te as usize, tad: tad.into_iter().map(|(b, m, n)| (b, m, n, c(b, b, Some(e), 15))).collect(), two: two.into_iter().map(|(a, b, m, n)| (a, b, m, n, c(a, b, Some(e), 13))).collect() } }).collect(); let tree = es.iter().map(|e| tree::<M>(&t, top, th, back, e)).collect(); Cfg { top, blocks, bg, waves, tree, t } }
        let m22 = || { let t = Mono::new(2, 2); let k = t.at(2, 2); (t, k) }; let photon = (0..4).map(|i| { let (t, k) = m22(); let x = Leg { m: 0, x: 1, f: 0, v: Fld::X(std::array::from_fn(|j| (i == j) as i32 as f64)), n: 1 }; make::<9>(t, k, th, &[x, f], vec![(0, 0), (1, 1), (2, 1)], [2, 3], &ph) }).collect();
        let t = Mono::new(0, 4); let k = t.at(0, 4); let one = make::<5>(t, k, th, &[f], vec![(0, 0), (1, 1), (2, 1)], [2, 3], &[sc]);
        let pair = (0..6).map(|i| { let (t, k) = m22(); let Mode::P(v, _) = unit(2, i, 2) else { unreachable!() }; make::<9>(t, k, th, &[f, Leg { m: 0, x: 1, f: 0, v, n: 2 }], vec![(0, 0), (1, 1), (2, 1), (2, 2)], [3, 4], &[sc]) }).collect(); Table { photon, one, pair }
    }
    /// Rates of al at momenta qs for five forms; n, na - nodes in |l| and in the angle between l and q.
    /// full = false - only for the MIX mixture: the wave along the field is not computed, [0] = 0, and [1] is chosen so that 6 [0] + 18 [1] is exact (the sum depends only on the sum over polarizations).
    #[allow(clippy::too_many_arguments)]
    pub fn rates(&self, p: &Point, qs: &[f64], n: usize, na: usize, g: Coup, nf: [f64; 3], form: Form, full: bool) -> Vec<Six> {
        let ts = Task { p, g, nf, form }; let gauss = |m: usize| -> Vec<(f64, f64)> { (0..m).map(|i| { let mut x = (PI * (i as f64 + 0.75) / (m as f64 + 0.5)).cos(); let mut dp = 0.; for _ in 0..50 { let (mut p, mut q) = (1., 0.); for k in 0..m { let r = q; q = p; p = ((2 * k + 1) as f64 * x * q - k as f64 * r) / (k + 1) as f64; } dp = m as f64 * (x * p - q) / (x * x - 1.); x -= p / dp; } (0.5 + 0.5 * x, 1. / ((1. - x * x) * dp * dp)) }).collect() };
        let pts: Vec<(f64, f64, f64)> = gauss(n).iter().flat_map(|(x, w)| gauss(na).into_iter().map(move |(y, v)| { let (l, t) = (2.7 * x, PI * y); (l, t, 2.7 * w * 2. * l.powi(3) / (16. * PI * PI) * 2. * v * t.sin().powi(2)) })).collect(); // measure d^4l/(2 pi)^4
        // F0 is single; the answer depends only on the angle between it and the transverse part of l: for forms quadratic in F0 one cosine is enough, for degree 4, two
        let c4 = (4. - 6.4f64.sqrt()) / 12.; let two = [(c4, 2. / 3.), (1. - 2. * c4, 1. / 3.)]; // u^2 and weight: averages u^2 = 1/3, u^4 = 1/5
        let run = |half: usize| -> Vec<Six> { let mut o = vec![[0.; 5]; qs.len()]; for (lr, t, c) in pts.iter().skip(half).step_by(2) { let dir = |u2: f64| -> V4 { [lr * t.sin() * u2.sqrt(), lr * t.sin() * (1. - u2).sqrt(), 0., lr * t.cos()] }; let l = dir(1. / 3.);
            for cf in &self.photon { let r = ts.node::<9>(cf, &l, qs); for (o, r) in o.iter_mut().zip(&r) { o[1] += c * (r[0] + r[1] + r[2]); o[2] += c * (r[3] + r[4] + r[5]); } if full { for (u, w) in two { let r = ts.node::<9>(cf, &dir(u), qs); for (o, r) in o.iter_mut().zip(&r) { o[0] += c * w * r[6]; } } } }
            for cf in &self.pair { let r = ts.node::<9>(cf, &l, qs); for (o, r) in o.iter_mut().zip(&r) { o[4] += c * r[0]; } } for (u, w) in two { let r = ts.node::<5>(&self.one, &dir(u), qs); for (o, r) in o.iter_mut().zip(&r) { o[3] += c * w * r[0]; } } } o };
        let (a, b) = std::thread::scope(|s| { let h = s.spawn(|| run(1)); (run(0), h.join().unwrap()) }); let sum = |f: &dyn Fn(&Cfg) -> f64, c: &[Cfg]| c.iter().map(f).sum::<f64>(); let ph = |i: std::ops::Range<usize>| sum(&|c| c.tree[i.clone()].iter().sum(), &self.photon);
        let cut = |a: f64, t: f64, o: f64| -> [f64; 3] { let tr = 0.5 * (t - a); [a - tr, tr, o / 3.] }; let v = cut(ph(6..7), ph(0..3), ph(3..6)); // along minus across, across, different index
        a.iter().zip(&b).zip(qs).map(|((a, b), q)| { let s: Six = std::array::from_fn(|i| (a[i] + b[i]) / (q * q)); let u = cut(if full { s[0] } else { s[1] / 3. }, s[1], s[2]); [u[0] / v[0], u[1] / v[1], u[2] / v[2], s[3] / self.one.tree[0], s[4] / sum(&|c| c.tree[0], &self.pair)] }).collect()
    }
}
/// Rates at one momentum.
#[allow(clippy::too_many_arguments)]
pub fn rates(p: &Point, q: f64, n: usize, na: usize, th: f64, g: Coup, nf: [f64; 3], form: Form) -> Six { Table::new(th).rates(p, &[q], n, na, g, nf, form, true)[0] }
#[cfg(test)]
mod tests {
    use super::*;
    use crate::mixed::{Loc, Mixed, Reg as Rg};
    /// Form: constant rate and rate linear in q^2, with a constant and with a falling remainder.
    #[test]
    fn shape() {
        let (al, d) = (-2., 8.); let zs = [0.3, 1., 4.]; let src: Vec<(f64, Six)> = [0., 0.5, 1., 1.5, 2., 3.].iter().map(|q| (*q, [5. + 3. * q * q, 7., 7., 1., 1.])).collect(); let f = shapes(&src, al, d, [1., 0., 0.], Eight::Run(1.), &zs).unwrap(); // d M + 2 z M' + 3 z - d al = 0
        for (z, x) in zs.iter().zip(&f[0]) { assert!((x - 1. + 3. * z / (al * (d + 2.))).abs() < 1e-3, "{z}: {x}"); } for x in &f[1] { assert!((x - 1.).abs() < 1e-9); }
        let f = shapes(&src, al, d, [1., 0., 0.], Eight::Fade, &zs).unwrap(); for (z, x) in zs.iter().zip(&f[0]) { assert!((x - 1. + 3. * z / (al * (2.5 + 2.))).abs() < 1e-3, "{z}: {x}"); } assert!(shapes(&src, 2., d, [1., 0., 0.], Eight::Fade, &zs).is_none());
    }
    /// MIX weights: (F^a F^a)^2 = k1 and (F F~)^2 = k2 for one index, 2 k_o (F_e F_e)(F_c F_c) for the others; sum over polarizations, average over angle.
    #[test]
    fn mix() {
        let n = 400; let (mut k1, mut k2, mut w) = (0., 0., 0.); let dual = |f: &M4| -> M4 { let g = |a: usize, b: usize, c: usize, d: usize, o: &mut M4| { o[a][b] = f[c][d]; o[b][a] = -f[c][d]; }; let mut o = [[0.; 4]; 4]; g(0, 1, 2, 3, &mut o); g(2, 3, 0, 1, &mut o); g(0, 2, 3, 1, &mut o); g(3, 1, 0, 2, &mut o); g(0, 3, 1, 2, &mut o); g(1, 2, 0, 3, &mut o); o };
        let a = modes(&[0., 0., 0., 1.]); for i in 0..n { let t = PI * (i as f64 + 0.5) / n as f64; let c = t.sin().powi(2); let b = modes(&[t.sin(), 0., 0., t.cos()]); w += c; for e in &a.m[1..] { for x in &b.m[1..] { let (Fld::F(e), Fld::F(x)) = (e, x) else { panic!() }; let y = 0.25 * dd(e, e) * dd(x, x); k1 += c * (2. * y + dd(e, x).powi(2)); k2 += c * dd(&dual(e), x).powi(2); } } }
        let (k1, k2, other) = (k1 / w, k2 / w, 11. * 18.); let s = k1 + other; for (a, b) in MIX.iter().zip([k2 / s, (k1 - k2) / s, other / s]) { assert!((a - b).abs() < 1e-4, "{a} {b}"); } // k2 = al - k1
    }
    /// Finite momentum against a second, independent code (all field indices explicit, full inversion of the Hessian) on the same grid; MIX mixture without the wave along the field; momenta in one pass.
    #[test]
    fn second() {
        let p = Point::read("a = 2", 2., include_str!("../data/I2.st"), include_str!("../data/nodes58.txt"), [1.856, 0.441, -0.6921]); let g = [3., -1.5, 8., 6.]; let nf = [2., 3., 48.]; let t = Table::new(0.7); let s = t.rates(&p, &[1., 2.], 8, 6, g, nf, &|_, _| 1., true); let w = t.rates(&p, &[1., 2.], 8, 6, g, nf, &|_, _| 1., false);
        for (s, want) in s.iter().zip([[3311.790, -5851.249, 2201.142, 4924.686], [-3825.293, -3996.600, -887.720, 2741.370]]) { println!("{s:.3?}"); for (a, b) in s.iter().zip(want) { assert!((a - b).abs() < 3e-5 * b.abs().max(1e3), "{a} {b}"); } }
        for (s, w) in s.iter().zip(&w) { let m = |s: &Six| (0..3).map(|i| MIX[i] * s[i]).sum::<f64>(); assert!((m(s) - m(w)).abs() < 1e-9 * m(s).abs()); assert!(w[0].abs() < 1e-6); }
    }
    /// Grids at finite q.
    #[test]
    #[ignore = "grid selection, 10 s; run when editing nodes"]
    fn dense() { let mut p = points().swap_remove(3); p.eta = [1.6, 0.4, -0.6]; for q in [1., 2.5] { for (n, na) in [(10, 6), (12, 8), (16, 8), (16, 12), (24, 16)] { let t = std::time::Instant::now(); println!("{q} {n} {na}: {:.3?} {:.2} s", rates(&p, q, n, na, 1., [6., 5., 10., 5.], SM, &|_, _| 1.), t.elapsed().as_secs_f64()); } } }
    /// q -> 0: forms along the field and the scalar against the second order in Y of the right-hand side of the equation for A(Y). The l nodes are the same for both (16), so the grid error (0.6 %) does not enter here.
    #[test]
    fn table() {
        let mut p = points().swap_remove(3); p.eta = [0.4, 0.2, -0.6]; let e = p.eta; let th = 0.7;
        for g in [[0.; 4], [3., -1.5, 8., 6.]] { let mx = Mixed::new(&p, 1, SM, [th, 0.], Rg::Zero); let [mu, l2, al, l3] = g; let at = |y: f64| { let u: Loc = [0., 1. + 2. * l2 * y + 3. * l3 * y * y, 2. * l2 * y + 6. * l3 * y * y, 1. + mu * y + al * y * y, mu * y + 2. * al * y * y, 2. * al * y * y, 1., 0., 0., e[0], e[1], e[2]]; mx.loops(y, &mx.moments(y, u[1], u[2]).unwrap(), &u).unwrap()[1] };
            let h = 1e-4; let f: Vec<f64> = (1..=7).map(|i| at(h * i as f64)).collect(); // polynomial through 7 points, second coefficient
            let mut c = f.clone(); for j in 1..7 { for i in (j..7).rev() { c[i] = (c[i] - c[i - 1]) / (j as f64 * h); } } let mut a = [0.; 7]; for i in (0..7).rev() { let x0 = h * (i + 1) as f64; let mut b = [0.; 7]; for k in 0..6 { b[k + 1] += a[k]; b[k] -= x0 * a[k]; } b[6] -= x0 * a[6]; b[0] += c[i]; a = b; }
            let s = rates(&p, 1e-3, 16, 12, th, g, SM, &|_, _| 1.); println!("{g:?}: {s:.5?}, {:.5?}", a[2]); for i in [0, 3] { assert!((s[i] - a[2]).abs() < 1e-5 * a[2].abs(), "{g:?} {i}: {} {}", s[i], a[2]); } }
    }
}
