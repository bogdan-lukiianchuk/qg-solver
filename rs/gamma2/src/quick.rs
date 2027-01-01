//! Fast numerators: a vertex is stored as 7 numbers at the squares of q (multiples of unity) and 4 matrices at 1, q0, q1, q2; halves of the cyclic product are computed once per set of polarizations, traces - by scalar products of long rows.
//! The reference is diag::topologies with general-form polynomials, the cross-check is the test quick_numerators.
use crate::{diag::*, geo::M4, poly::*, spin::*};
use std::sync::OnceLock;
/// Channel term: channel number, weight, polarization numbers by legs.
#[derive(Clone, Copy)]
pub struct Combo { pub ch: usize, pub w: f64, pub pol: [u8; 4] }
/// Algebra of vertex matrices: number of components N, multiplication, unity, dual row: tr(a b) = a . dual(b).
pub trait Alg<const N: usize> { const ONE: [f64; N]; fn mul(o: &mut [f64; N], a: &[f64; N], b: &[f64; N]); fn dual(b: &[f64; N]) -> [f64; N]; }
pub struct Num; pub struct Quat; pub struct Mat;
impl Alg<1> for Num { const ONE: [f64; 1] = [1.]; #[inline(always)] fn mul(o: &mut [f64; 1], a: &[f64; 1], b: &[f64; 1]) { o[0] += a[0] * b[0]; } #[inline(always)] fn dual(b: &[f64; 1]) -> [f64; 1] { *b } }
impl Alg<4> for Quat { const ONE: [f64; 4] = [1., 0., 0., 0.]; #[inline(always)] fn mul(o: &mut [f64; 4], a: &[f64; 4], b: &[f64; 4]) { let c = qmul(a, b); for i in 0..4 { o[i] += c[i]; } } #[inline(always)] fn dual(b: &[f64; 4]) -> [f64; 4] { [2. * b[0], -2. * b[1], -2. * b[2], -2. * b[3]] } }
impl Alg<16> for Mat { const ONE: M4 = crate::geo::ID; #[inline(always)] fn mul(o: &mut M4, a: &M4, b: &M4) { for i in 0..4 { for k in 0..4 { let x = a[4 * i + k]; for j in 0..4 { o[4 * i + j] += x * b[4 * k + j]; } } } } #[inline(always)] fn dual(b: &M4) -> M4 { crate::geo::tp(b) } }
const D2: usize = 11; const D4: usize = 46;
struct Vtx<const N: usize> { q: [f64; 7], l: [[f64; N]; 4] }
/// Monomial numbers: q - squares (00, 01, 02, 11, 12, 22, s), l - 1, q0, q1, q2; products; even and odd in q2; averaging over degrees 4, 6, 8.
struct Maps { q: [usize; 7], l: [usize; 4], ll: [[usize; 4]; 4], ql: [[usize; 4]; 7], qq: [[usize; 7]; 7], even: Vec<usize>, odd: Vec<usize>, wick: [(Vec<(u16, u16, f64)>, Vec<(u16, u16, f64)>, usize); 5] }
fn maps() -> &'static Maps { static M: OnceLock<Maps> = OnceLock::new(); M.get_or_init(|| {
    let qe = [[2, 0, 0, 0], [1, 1, 0, 0], [1, 0, 1, 0], [0, 2, 0, 0], [0, 1, 1, 0], [0, 0, 2, 0], [0, 0, 0, 1u8]]; let le = [[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0u8]]; let p = |a: [u8; 4], b: [u8; 4]| index(std::array::from_fn(|i| a[i] + b[i])); let t = tab(); assert!(t.upto[2] == D2 && t.upto[4] == D4);
    let par = |k: u8| (0..D4).filter(|i| t.mon[*i][2] % 2 == k).collect(); let wick = std::array::from_fn(|n| { if n < 1 { return (vec![], vec![], 0); } let (mut a, mut b, mut len) = (vec![], vec![], 0); for i in 0..t.upto[2 * n] { if t.mon[i][2] % 2 == 1 { continue; } let mut u = Poly::zero(2 * n); u.c[i] = 1.; let (x, y) = flat(&crate::poly::wick(&u), 2 * n); len = x.len(); for (j, v) in x.iter().enumerate() { if *v != 0. { a.push((i as u16, j as u16, *v)); } } for (j, v) in y.iter().enumerate() { if *v != 0. { b.push((i as u16, j as u16, *v)); } } } (a, b, len) });
    let (even, odd): (Vec<usize>, Vec<usize>) = (par(0), par(1)); assert!(even.len() <= 32 && odd.len() <= 16 && even[7] < D2 && even[8] >= D2 && odd[2] < D2 && odd[3] >= D2);
    Maps { q: qe.map(index), l: le.map(index), ll: le.map(|a| le.map(|b| p(a, b))), ql: qe.map(|a| le.map(|b| p(a, b))), qq: qe.map(|a| qe.map(|b| p(a, b))), even, odd, wick } }) }
impl<const N: usize> Vtx<N> {
    /// Vertex of subset s between lines with momenta q + a and q + b.
    #[inline] fn new<A: Alg<N>>(v: &Vt<N>, s: usize, a: R2, b: R2) -> Vtx<N> { let Some((g, k)) = &v.dens else { return Vtx::bare::<A>(v, s, a, b); };
        // g^(-1/4) K g^(-1/4): the factors on the right and left carry the momenta of their legs
        let mut o = Vtx { q: [0.; 7], l: [[0.; N]; 4] }; for c in crate::geo::subs(s) { for d in crate::geo::subs(s ^ c) { let w = g[c] * g[d]; if w == 0. { continue; } let r = Vtx::bare::<A>(v, s ^ c ^ d, [a[0] + k[c][0], a[1] + k[c][1]], [b[0] - k[d][0], b[1] - k[d][1]]); for i in 0..7 { o.q[i] += w * r.q[i]; } for i in 0..4 { for j in 0..N { o.l[i][j] += w * r.l[i][j]; } } } } o
    }
    #[inline] fn bare<A: Alg<N>>(v: &Vt<N>, s: usize, a: R2, b: R2) -> Vtx<N> {
        let m = &v.d[s]; let u = &v.up[s]; let mut l = [[0.; N]; 4]; let (x, y) = (a[0] + b[0], a[1] + b[1]);
        for i in 0..N { l[0][i] = x * u[0][i] + y * u[1][i] + v.c[s][i]; for j in 0..3 { l[1 + j][i] = 2. * u[j][i]; } }
        let k: [f64; 4] = [a[0] * (m[0] * b[0] + m[1] * b[1]) + a[1] * (m[4] * b[0] + m[5] * b[1]), m[0] * b[0] + m[1] * b[1] + a[0] * m[0] + a[1] * m[4], m[4] * b[0] + m[5] * b[1] + a[0] * m[1] + a[1] * m[5], m[8] * b[0] + m[9] * b[1] + a[0] * m[2] + a[1] * m[6]];
        for j in 0..4 { for i in 0..N { l[j][i] += k[j] * A::ONE[i]; } }
        Vtx { q: [m[0], m[1] + m[4], m[2] + m[8], m[5], m[6] + m[9], m[10], v.sg[s]], l }
    }
    fn wide<A: Alg<N>>(&self, o: &mut Half<N>) { let m = maps(); for i in 0..D2 { o[i] = [0.; N]; } for i in 0..4 { o[m.l[i]] = self.l[i]; } for i in 0..7 { for c in 0..N { o[m.q[i]][c] += self.q[i] * A::ONE[c]; } } }
    /// b a: the last vertex on the left.
    fn mul<A: Alg<N>>(b: &Vtx<N>, a: &Vtx<N>, o: &mut Half<N>) {
        let m = maps(); *o = [[0.; N]; D4];
        for i in 0..4 { for j in 0..4 { A::mul(&mut o[m.ll[i][j]], &b.l[i], &a.l[j]); } }
        for i in 0..7 { for j in 0..4 { let t = &mut o[m.ql[i][j]]; for c in 0..N { t[c] += b.q[i] * a.l[j][c] + a.q[i] * b.l[j][c]; } } for j in 0..7 { let x = b.q[i] * a.q[j]; let t = &mut o[m.qq[i][j]]; for c in 0..N { t[c] += x * A::ONE[c]; } } }
    }
}
/// Half of the product by monomials; for a single vertex the first D2 are occupied.
type Half<const N: usize> = [[f64; N]; D4];
/// Rows z = (term, component), columns - monomials of one parity in q2: 32 places for even ones (30 occupied, for degree 2 - 8), 16 for odd ones (for degree 2 - 3).
type Row = ([f64; 32], [f64; 16]);
/// g[i][j] += sum_z a[z][i] b[z][j], first J columns.
#[inline(always)] fn gram<const W: usize, const J: usize>(a: &[Row], b: &[Row], ni: usize, get: impl Fn(&Row) -> &[f64; W], g: &mut [[f64; W]; W]) {
    for i in 0..ni { let mut o = [0.; J]; let (x, y) = (a.chunks_exact(4), b.chunks_exact(4));
        for (x, y) in x.remainder().iter().zip(y.remainder()) { let (x, y) = (get(x)[i], get(y)); for j in 0..J { o[j] = x.mul_add(y[j], o[j]); } }
        for (x, y) in x.zip(y) { let c = [get(&x[0])[i], get(&x[1])[i], get(&x[2])[i], get(&x[3])[i]]; let (y0, y1, y2, y3) = (get(&y[0]), get(&y[1]), get(&y[2]), get(&y[3])); for j in 0..J { o[j] = c[3].mul_add(y3[j], c[2].mul_add(y2[j], c[1].mul_add(y1[j], c[0].mul_add(y0[j], o[j])))); } }
        g[i][..J].copy_from_slice(&o); }
}
/// Numerators of one field: for each order (as in half_orders) adds to out[order] the channel coefficients at the moments.
pub fn numerators<const N: usize, A: Alg<N>>(v: &[Vt<N>], cs: &[Combo], nch: usize, k: &[R2], ords: &[(Vec<usize>, f64)], out: &mut [Vec<(Vec<f64>, Vec<f64>)>]) {
    let m = maps(); let t = tab(); let full = (1usize << k.len()) - 1; let (mut a, mut b, mut slot) = (vec![], vec![], vec![]); let mut keys: [Vec<[u8; 4]>; 2] = [vec![], vec![]]; let mut uni: [Vec<Half<N>>; 2] = std::array::from_fn(|_| vec![[[0.; N]; D4]; cs.len()]);
    for ((o, _), out) in ords.iter().zip(out) {
        let n = o.len(); let r = lines(k, o); let h = n.div_ceil(2); let cut = o[..h].iter().fold(0, |a, b| a | b); for u in &mut keys { u.clear(); }
        let ix: Vec<[usize; 2]> = cs.iter().enumerate().map(|(i, c)| std::array::from_fn(|z| { let (mask, g) = if z == 0 { (cut, 0..h) } else { (full ^ cut, h..n) }; let key: [u8; 4] = std::array::from_fn(|l| if mask >> l & 1 == 1 { c.pol[l] } else { u8::MAX });
            keys[z].iter().position(|x| *x == key).unwrap_or_else(|| { let f = |j: usize| Vtx::new::<A>(&v[i], o[j], r[j], r[j + 1]); let u = keys[z].len(); if g.is_empty() { uni[z][u][..D2].fill([0.; N]); uni[z][u][m.l[0]] = A::ONE; } else if g.len() == 1 { f(g.start).wide::<A>(&mut uni[z][u]); } else { Vtx::mul::<A>(&f(g.start + 1), &f(g.start), &mut uni[z][u]); } keys[z].push(key); u }) })).collect();
        for ch in 0..nch { let mut p = [0.; 295];
            // terms with the same first half are added up in the second
            slot.clear(); slot.resize(keys[0].len(), usize::MAX); let mut len = 0; for i in cs.iter().zip(&ix).filter(|x| x.0.ch == ch).map(|x| x.1) { if slot[i[0]] == usize::MAX { slot[i[0]] = len; len += 1; } }
            if len > 0 { let (da, db) = (if h == 1 { D2 } else { D4 }, if n - h <= 1 { D2 } else { D4 }); a.clear(); a.resize(N * len, ([0.; 32], [0.; 16])); b.clear(); b.resize(N * len, ([0.; 32], [0.; 16]));
                let cnt = |d: usize| if d == D2 { (8, 3) } else { (m.even.len(), m.odd.len()) }; let ((ae, ao), (be, bo)) = (cnt(da), cnt(db));
                for (i, j) in slot.iter().enumerate().filter(|x| *x.1 != usize::MAX) { let h = &uni[0][i]; let r = &mut a[j * N..][..N]; for (q, i) in m.even[..ae].iter().enumerate() { for e in 0..N { r[e].0[q] = h[*i][e]; } } for (q, i) in m.odd[..ao].iter().enumerate() { for e in 0..N { r[e].1[q] = h[*i][e]; } } }
                for (c, i) in cs.iter().zip(&ix).filter(|x| x.0.ch == ch) { let h = &uni[1][i[1]]; let r = &mut b[slot[i[0]] * N..][..N]; for (q, i) in m.even[..be].iter().enumerate() { let y = A::dual(&h[*i]); for e in 0..N { r[e].0[q] += c.w * y[e]; } } for (q, i) in m.odd[..bo].iter().enumerate() { let y = A::dual(&h[*i]); for e in 0..N { r[e].1[q] += c.w * y[e]; } } }
                let (mut ge, mut go) = ([[0.; 32]; 32], [[0.; 16]; 16]); if db == D2 { gram::<32, 8>(&a, &b, ae, |r| &r.0, &mut ge); gram::<16, 4>(&a, &b, ao, |r| &r.1, &mut go); } else { gram::<32, 32>(&a, &b, ae, |r| &r.0, &mut ge); gram::<16, 16>(&a, &b, ao, |r| &r.1, &mut go); }
                for (x, i) in ge.iter().zip(&m.even[..ae]) { for (x, j) in x.iter().zip(&m.even[..be]) { p[t.prod[i << 8 | j] as usize] += x; } } for (x, i) in go.iter().zip(&m.odd[..ao]) { for (x, j) in x.iter().zip(&m.odd[..bo]) { p[t.prod[i << 8 | j] as usize] += x; } } }
            let (wa, wb, l) = &m.wick[n]; let mut f = (vec![0.; *l], vec![0.; *l]); for (i, j, x) in wa { f.0[*j as usize] += x * p[*i as usize]; } for (i, j, x) in wb { f.1[*j as usize] += x * p[*i as usize]; } out.push(f); }
    }
}
/// Numerators of all fields; the field factor coef is inside.
pub fn all(pr: &[Prep], fs: &[Field], cs: &[Combo], nch: usize, k: &[R2]) -> Vec<Topo> {
    let ords = half_orders(k.len(), if pr[0].dens.is_some() { 1 } else { 2 }); let mut out = vec![vec![]; ords.len()];
    for f in fs { let cs: Vec<Combo> = cs.iter().map(|c| Combo { w: c.w * f.coef(), ..*c }).collect(); match f {
        Field::Scalar => numerators::<1, Num>(&pr.iter().map(|p| p.scalar()).collect::<Vec<_>>(), &cs, nch, k, &ords, &mut out),
        Field::Weyl => numerators::<4, Quat>(&pr.iter().map(|p| p.weyl()).collect::<Vec<_>>(), &cs, nch, k, &ords, &mut out),
        Field::Vec1 => numerators::<16, Mat>(&pr.iter().map(|p| p.vector()).collect::<Vec<_>>(), &cs, nch, k, &ords, &mut out) } }
    ords.into_iter().zip(out).map(|((o, m), f)| Topo::ready(k, &o, m, f)).collect()
}
