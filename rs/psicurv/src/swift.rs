//! Sources form::sources at numeric rho, hundreds of times faster. Sums over graviton modes are contracted once per (direction, z), the vertices stand at the edges: -(b l_b) k (a l_a), for the scalar - a quadratic form (phi::prop: [sqrt g P(-nabla^2)]^-1 of first order in om - G[z2, z1] (-2 z1 + 2 P k1) - 4 G(z2)).
//! Vertex momenta are l plus a vector independent of l, so the contraction W[a][b] = sum (b x)_a (a y)_b is a quadratic polynomial in l, and each l needs only its value. Four z are computed at once (lane).
//! A direction q and the one rotated to it (-q0, -q1, q2, q3) give the same up to the signs of P and l: for the ψ vector V(Rq, P, l) = -V(q, -P, -l), for the scalar K(Rq, P, l) = K(q, -P, -l), a sign change of P is a sign change of the odd orders of t. So one of the two is built and contracted.
use crate::{form::*, lane::*, num::N, point::*, trace::Kind, wave::*};
use loops::four::F4;
/// Geometry matrix at 1, rho1, rho2; tad - its 2 x 2 corner: external momenta lie in the plane of axes 0 and 1.
type Me = [[[E; 4]; 4]; 3];
type Corner = [[[E; 2]; 2]; 3];
type Ms<const T: usize> = [[S<T>; 4]; 4];
/// Pair of edges of one mode: tadpole, b and a.
struct Pair { ab: Corner, b: Me, a: Me }
/// Edges of the flat background with the wave: tadpole, b, a, corrected vertices a (at k2) and b (at k1); without the wave the last two are absent.
struct Flat { ab: Corner, b: Me, a: Me, turned: Option<[Me; 2]> }
/// Loop direction: twin - whether the rotated one is also in the grid.
struct Way { wt: f64, twin: bool, q: [f64; 4], kk: E, zpp: E, near: [E; 2], pairs: [Vec<Pair>; 2], /** edges of two waves: b by j, a by i, tadpoles and action by 6 j + i */ cross: Option<Cross>, flat: Vec<Flat>, /** insertion R into the propagator */ x: Option<[Me; 1]> }
struct Cross { b: Vec<Me>, a: Vec<Me>, ab: Vec<Corner>, act: Vec<[E; 14]> }
fn num(x: &N) -> E { debug_assert!(x.v[1] == [0.; 4], "tau part in geometry"); x.v[0] }
fn whole(m: &[crate::num::M; 3]) -> Me { std::array::from_fn(|c| std::array::from_fn(|i| std::array::from_fn(|j| num(&m[c][i][j])))) }
fn corner(m: &[crate::num::M; 3]) -> Corner { std::array::from_fn(|c| std::array::from_fn(|i| std::array::from_fn(|j| num(&m[c][i][j])))) }
impl Way {
    fn new(b: &Base, twin: bool) -> Way {
        let wave = !b.cross.is_empty(); let pair = |x: &Arms| Pair { ab: corner(&x.ab), b: whole(&x.b), a: whole(&x.a) }; let inv = |x: N| num(&x.inv());
        let flat = b.flat.iter().map(|(ed, _)| Flat { ab: corner(&ed[if wave { 7 } else { 6 }]), b: whole(&ed[4]), a: whole(&ed[2]), turned: wave.then(|| [whole(&ed[3]), whole(&ed[5])]) }).collect();
        let cross = wave.then(|| Cross { b: (0..6).map(|j| whole(&b.cross[6 * j].b)).collect(), a: (0..6).map(|i| whole(&b.cross[i].a)).collect(), ab: b.cross.iter().map(|x| corner(&x.ab)).collect(), act: b.act.iter().map(|a| std::array::from_fn(|n| num(match n { 0 => &a.w, 13 => &a.b, n if n < 7 => &a.c[n - 1], n => &a.d[n - 7] }))).collect() });
        let one = N::r(1.); let near = if wave { [inv(one - b.zpp), inv(b.kk - b.zpp)] } else { [[0.; 4]; 2] };
        Way { wt: b.wt, twin, q: b.q0.map(|q| q.v[0][0]), kk: num(&b.kk), zpp: num(&b.zpp), near, pairs: [b.first.iter().map(pair).collect(), b.second.iter().map(pair).collect()], cross, flat, x: wave.then(|| { let mut m = whole(&b.flat[0].0[1]); m[0] = [[[0.; 4]; 4]; 4]; [m] }) }
    }
}
/// Functions at four z.
struct Four { z: F4, s: F4, wt: F4, g: [J; 2], rho: [J; 2], c: J, d: J, /** value and slope at zero, each with a number and a rate */ c0: [[F4; 2]; 2], d0: [[F4; 2]; 2], w: [F4; 2] }
fn fours(p: &Point, line: &[(f64, f64)]) -> Vec<Four> { line.chunks(4).map(|q| { let f: Vec<Fs> = (0..4).map(|i| p.fs(q[i.min(q.len() - 1)].0)).collect(); let set = |g: &dyn Fn(&Fs) -> f64| F4::set(std::array::from_fn(|i| g(&f[i]))); let jet = |g: &dyn Fn(&Fs) -> crate::num::F| -> J { std::array::from_fn(|s| std::array::from_fn(|k| set(&|f| g(f).j[s][k]))) }; let z = set(&|f| f.z); Four { z, s: z.root(), wt: F4::set(std::array::from_fn(|i| q.get(i).map_or(0., |q| q.1))), g: [0, 1].map(|b| jet(&|f| f.g[b])), rho: [0, 1].map(|b| jet(&|f| f.rho[b])), c: jet(&|f| f.c), d: jet(&|f| f.d), c0: [0, 1].map(|k| [0, 1].map(|s| set(&|f| f.c0[k].v[s][0]))), d0: [0, 1].map(|k| [0, 1].map(|s| set(&|f| f.d0[k].v[s][0]))), w: [0, 1].map(|s| set(&|f| f.w.v[s][0])) } }).collect() }
#[inline(always)] fn mixed<const T: usize>(m: [&E; 3], r: &[F4; 2]) -> S<T> { S(std::array::from_fn(|t| r[1].madd(F4::all(m[2][t]), r[0].madd(F4::all(m[1][t]), F4::all(m[0][t]))))) }
#[inline(always)] fn mix<const T: usize>(m: &Me, r: &[F4; 2]) -> Ms<T> { std::array::from_fn(|i| std::array::from_fn(|j| mixed([&m[0][i][j], &m[1][i][j], &m[2][i][j]], r))) }
/// o += c m
#[inline(always)] fn tail<const T: usize>(o: &mut [[D<T>; 2]; 2], c: &D<T>, m: &Corner, r: &[F4; 2]) { for i in 0..2 { for j in 0..2 { o[i][j].axpy(c, &mixed([&m[0][i][j], &m[1][i][j], &m[2][i][j]], r)); } } }
/// m x for x = q / 2 + side P / 2, then columns of m at axes 0 and 1: x + l = all three.
#[inline(always)] fn feet<const T: usize>(m: &Ms<T>, q: &[f64; 4], side: f64) -> [[S<T>; 4]; 3] { let own = std::array::from_fn(|i| { let mut o = if side == 0. { S::ZERO } else { m[i][0].up(0.5 * side) }; for n in 0..4 { o = o.plus(m[i][n], F4::all(0.5 * q[n])); } o }); [own, std::array::from_fn(|i| m[i][0]), std::array::from_fn(|i| m[i][1])] }
/// Contraction W as a polynomial in l = (x, y): 1, x, y, x^2, y^2, x y.
type W<const T: usize> = [[[D<T>; 4]; 4]; 6];
const TERMS: [(usize, usize, usize); 9] = [(0, 0, 0), (1, 0, 1), (1, 1, 0), (3, 1, 1), (2, 0, 2), (2, 2, 0), (4, 2, 2), (5, 1, 2), (5, 2, 1)];
/// o += (c b) (a): the factor with tau part - on the left (SWAP - on the right). Without the wave l is along axis 0, and the first four terms suffice.
#[inline(always)] fn outer<const T: usize, const SWAP: bool>(o: &mut W<T>, d: &[[D<T>; 4]; 3], s: &[[S<T>; 4]; 3], wave: bool) { for &(n, x, y) in &TERMS[..if wave { 9 } else { 4 }] { for i in 0..4 { for j in 0..4 { if SWAP { o[n][i][j].axpy(&d[y][j], &s[x][i]); } else { o[n][i][j].axpy(&d[x][i], &s[y][j]); } } } } }
/// Everything that does not depend on l: tadpole, exchange (vertices at k), flat background, vertex correction at k2, insertion.
struct Sum<const T: usize> { tad: [[D<T>; 2]; 2], ex: W<T>, flat: W<T>, va: W<T>, x: Ms<T> }
#[inline(always)]
fn gather<const T: usize>(full: bool, kind: Kind, b: &Way, f: &Four, r: &[F4; 2]) -> Sum<T> { if full { gather_by::<T, true>(kind, b, f, r) } else { gather_by::<T, false>(kind, b, f, r) } }
/// FULL - the vertex "wave - two gravitons" also with the rate.
fn gather_by<const T: usize, const FULL: bool>(kind: Kind, b: &Way, f: &Four, r: &[F4; 2]) -> Sum<T> {
    let zero = [[[D::ZERO; 4]; 4]; 6]; let mut o = Sum { tad: [[D::ZERO; 2]; 2], ex: zero, flat: zero, va: zero, x: [[S::ZERO; 4]; 4] }; let br = |i: usize| (i == 5) as usize; let gq = [0, 1].map(|i| D::<T>::num([f.g[i][0][0], f.g[i][1][0]])); let wave = b.cross.is_some(); let half = F4::all(0.5);
    // the ψ vertices take the middle of the external and internal momenta: l + q / 2 and the wave ends only where it has entered; for the scalar - the external momentum itself, p2 = l + P / 2 on the left and p1 = l - P / 2 on the right
    let (q, far) = if kind == Kind::Scalar { (&[0.; 4], 1.) } else { (&b.q, 0.) };
    let load = |c: &D<T>, m: &[[S<T>; 4]; 3]| -> [[D<T>; 4]; 3] { std::array::from_fn(|x| std::array::from_fn(|i| c.mul(&m[x][i]))) }; let side = if wave { 1. } else { 0. };
    for (i, m) in b.flat.iter().enumerate() { let g = &gq[br(i)]; tail(&mut o.tad, &g.by(half), &m.ab, r); let a = feet(&mix(&m.a, r), q, -side); let b4 = load(g, &feet(&mix(&m.b, r), q, side)); outer::<T, false>(&mut o.flat, &b4, &a, wave);
        if let Some([a3, b5]) = &m.turned { outer::<T, false>(&mut o.va, &b4, &feet(&mix(a3, r), q, -far), true); outer::<T, false>(&mut o.ex, &load(g, &feet(&mix(b5, r), q, far)), &a, true); } }
    let Some(cross) = &b.cross else { return o }; o.x = mix(&b.x.as_ref().unwrap()[0], r); let kk = S::<T>::of(&b.kk); let gp = [0, 1].map(|i| at(&f.g[i], &kk));
    for (pairs, g) in b.pairs.iter().zip([&gq, &gp]) { for (i, m) in pairs.iter().enumerate() { let g = &g[br(i)]; tail(&mut o.tad, &g.by(half), &m.ab, r); outer::<T, false>(&mut o.ex, &load(g, &feet(&mix(&m.b, r), q, far)), &feet(&mix(&m.a, r), q, -1.), true); } }
    // values of C and D: K_a = 1, K_b = kk, P^2 and divided differences
    let one = S::num(F4::all(1.)); let near = b.near.map(|x| S::<T>::of(&x)); let zpp = S::<T>::of(&b.zpp); let val = |j: &J, g0: &[[F4; 2]; 2]| -> [D<T>; 6] { let (y, yx) = (at(j, &kk), dd(j, &kk, &one)); let o: [[S<T>; 6]; 2] = std::array::from_fn(|s| { if s == 1 && !FULL { return [S::ZERO; 6]; } let (x, y) = (S::num(j[s][0]), y.0[s]); let p = S::num(g0[0][s]).plus(zpp, g0[1][s]); [x, y, p, yx.0[s], x.sub(p).mul(&near[0]), y.sub(p).mul(&near[1])] }); std::array::from_fn(|n| D([o[0][n], o[1][n]])) }; let (c, d) = (val(&f.c, &f.c0), val(&f.d, &f.d0)); let rho = [0, 1].map(|i| dd(&f.rho[i], &kk, &one));
    let left: Vec<[[S<T>; 4]; 3]> = cross.a.iter().map(|a| feet(&mix(a, r), q, -1.)).collect();
    for j in 0..6 { let mut sum = [[D::ZERO; 4]; 3]; for i in 0..6 { let act = &cross.act[6 * j + i]; let mut v = D([0, 1].map(|s| { if s == 1 && !FULL { return S::ZERO; } let mut v = S::<T>::of(&act[0]).by(f.w[s]); for n in 0..6 { v.axpy(&S::of(&act[1 + n]), &c[n].0[s]); v.axpy(&S::of(&act[7 + n]), &d[n].0[s]); } v })); if br(i) == br(j) { v.axpy(&rho[br(i)], &S::of(&act[13])); }
            let k = gp[br(j)].times(&v).times(&gq[br(i)]).by(F4::all(-1.)); tail(&mut o.tad, &k.by(half), &cross.ab[6 * j + i], r); for x in 0..3 { for n in 0..4 { sum[x][n].axpy(&k, &left[i][x][n]); } } }
        outer::<T, true>(&mut o.ex, &sum, &feet(&mix(&cross.b[j], r), q, far), true); }
    o
}
/// Value of the contraction polynomial at l along (u0, u1), |l| = h: factors of the terms of W.
#[inline(always)] fn value<const T: usize>(w: &W<T>, m: &[F4; 6]) -> [[D<T>; 4]; 4] { std::array::from_fn(|i| std::array::from_fn(|j| { let mut o = w[0][i][j]; for n in 1..6 { o = o.plus(w[n][i][j], m[n]); } o })) }
/// o_i += W[a][b] (e_a k e_b)_i c, vector part, with a minus sign; the first two components are needed.
#[inline(always)] fn gamma<const T: usize>(w: &[[D<T>; 4]; 4], k: &[D<T>; 4], o: &mut [D<T>; 2]) { let t = w[0][0].add(w[1][1]).add(w[2][2]).add(w[3][3]); let m = F4::all(-1.); for i in 0..2 { o[i].axpd(&k[i], &t); for j in 0..4 { o[i].axpd(&k[j], &w[i][j].add(w[j][i]).by(m)); } } }
/// a W b for the scalar.
#[inline(always)] fn line<const T: usize>(w: &[[D<T>; 4]; 4], a: &[S<T>; 4], b: &[S<T>; 4]) -> D<T> { let mut o = D::ZERO; for i in 0..4 { let mut s = D::ZERO; for j in 0..4 { s.axpy(&w[i][j], &b[j]); } o.axpy(&s, &a[i]); } o }
/// Factor 0 where the loop momentum is zero, and the square itself with which one can compute further.
#[inline(always)] fn safe(z: F4) -> (F4, F4) { let v = z.get(); (F4::set(v.map(|v| if v < 1e-12 { 0. } else { 1. })), F4::set(v.map(|v| v.max(1e-12)))) }
/// Order om^1 at external momentum h (u0, u1): parts at tau. For ψ - [component][order in t], for the scalar - one row.
#[inline(always)]
fn wave(kind: Kind, b: &Way, s: &Sum<3>, p: &Point, z: F4, h: F4, u: [f64; 2]) -> [[F4; 3]; 2] {
    let l = [h * u[0], h * u[1]]; let m = [F4::all(1.), l[0], l[1], l[0] * l[0], l[1] * l[1], l[0] * l[1]]; let vec = |side: f64, q: f64| -> [S<3>; 4] { std::array::from_fn(|i| { let x = F4::all(q * b.q[i]) + if i < 2 { l[i] } else { F4::ZERO }; if i == 0 { S::line(x, 0.5 * side) } else { S::num(x) } }) };
    let (k, k2) = (vec(-1., 1.), vec(1., 1.)); let (mut z1, mut z2) = (dot(&k, &k), dot(&k2, &k2)); let (on, z0) = safe(z1.0[0]); z1.0[0] = z0; z2.0[0] = z0; let (ex, flat, va) = (value(&s.ex, &m), value(&s.flat, &m), value(&s.va, &m)); let mid = vec(0., 1.); let xk: [S<3>; 4] = std::array::from_fn(|i| dot(&s.x[i], &mid));
    if kind == Kind::Scalar { let g = scalar(p.a, p.eta, z, z0); let (g1, g2, g21) = (at(&g, &z1), at(&g, &z2), dd(&g, &z1, &z2)); let (p1, p2) = (vec(-1., 0.), vec(1., 0.)); let mut o = D::ZERO; for i in 0..2 { for j in 0..2 { o.axpy(&s.tad[i][j], &p2[i].mul(&p1[j])); } }
        let step = k[0].up(1.).sub(z1).by(F4::all(2.)); let d = g21.mul(&step).plus(g2, F4::all(-4.)).plus(g1.times(&g2).mul(&dot(&k2, &xk)), F4::all(-1.)); let mut cut = line(&ex, &k, &k).times(&g1); cut.axpd(&line(&flat, &k2, &k), &d); cut.axpd(&line(&va, &k2, &k2), &g2); let o = o.plus(cut, F4::all(-1.)); return [o.0[1].0.map(|v| v * on), [F4::ZERO; 3]]; }
    let g = spinor(p.a, p.eta, z, z0); let (s1, s2, s21) = (at(&g, &z1), at(&g, &z2), dd(&g, &z1, &z2)); let mut o = [0, 1].map(|i| s.tad[i][0].by(l[0]).plus(s.tad[i][1], l[1])); let half = F4::all(-0.5);
    gamma(&ex, &k.map(|k| s1.mul(&k)), &mut o); gamma(&va, &k2.map(|k| s2.mul(&k)), &mut o);
    // middle of the flat background exchange: order om^1 of the propagator and insertion rho
    let (bc, ac, bb) = (dot(&xk, &k), dot(&k2, &k), dot(&k2, &xk)); let s12 = s1.times(&s2); let c1 = s21.mul(&z2).add(s1).by(F4::all(-1.)); let c2 = s21.mul(&z1.add(z2)).add(s1).add(s2).by(half);
    let mid: [D<3>; 4] = std::array::from_fn(|i| { let x = k2[i].mul(&bc).sub(xk[i].mul(&ac)).add(k[i].mul(&bb)); let mut o = c1.mul(&k[i]); o.axpy(&c2, &k2[i]); o.plus(s12.mul(&x), F4::all(-1.)) }); gamma(&flat, &mid, &mut o); o.map(|o| o.0[1].0.map(|v| v * on))
}
/// Order om^0 at external momentum h + t along axis 0: the part at tau.
#[inline(always)]
fn still(kind: Kind, b: &Way, s: &Sum<4>, p: &Point, z: F4, h: F4) -> [F4; 4] {
    let l = S::<4>::line(h, 1.); let mut k: [S<4>; 4] = std::array::from_fn(|i| S::num(F4::all(b.q[i]))); k[0] = k[0].add(l); let mut x = dot(&k, &k); let (on, x0) = safe(x.0[0]); x.0[0] = x0; let ll = l.mul(&l); let w: [[D<4>; 4]; 4] = std::array::from_fn(|i| std::array::from_fn(|j| { let mut o = s.flat[0][i][j]; o.axpy(&s.flat[1][i][j], &l); o.axpy(&s.flat[3][i][j], &ll); o }));
    let o = if kind == Kind::Scalar { let g = at(&scalar(p.a, p.eta, z, x0), &x); s.tad[0][0].mul(&ll).plus(line(&w, &k, &k).times(&g), F4::all(-1.)) } else { let g = at(&spinor(p.a, p.eta, z, x0), &x); let mut o = [s.tad[0][0].mul(&l), D::ZERO]; gamma(&w, &k.map(|k| g.mul(&k)), &mut o); o[0] }; o.0[1].0.map(|v| v * on)
}
/// Directions for all l: near ones (l < 1.1 for ψ and l < 0.7 for the scalar) and far ones. Built once per program.
pub struct Table { near: [Vec<Way>; 2], far: [Vec<Way>; 2], n: usize, kind: Kind }
impl Table {
    pub fn new(n: usize, near: (usize, usize, usize), far: (usize, usize, usize), threads: usize) -> Table { Table::of(Kind::Dirac, n, near, far, threads) }
    pub fn of(kind: Kind, n: usize, near: (usize, usize, usize), far: (usize, usize, usize), threads: usize) -> Table {
        let edge = if kind == Kind::Dirac { crate::geo::Geo::vier } else { crate::geo::Geo::kin }; let make = |g: (usize, usize, usize)| -> [Vec<Way>; 2] { let all = angles(g.0, g.1); let twin = |i: usize| all.iter().position(|(q, w)| { let (p, v) = &all[i]; (0..4).all(|n| (q[n] - if n < 2 { -p[n] } else { p[n] }).abs() < 1e-12) && (w - v).abs() < 1e-12 }).filter(|j| *j != i); let own: Vec<(usize, bool)> = (0..all.len()).filter_map(|i| match twin(i) { Some(j) if j < i => None, j => Some((i, j.is_some())) }).collect(); let one = angles(g.2, 1);
            [loops::quick::spread(own.len(), threads, |n| { let (i, twin) = own[n]; Way::new(&Base::with(all[i].0, all[i].1, [1., 0., 0., 0.], edge, true), twin) }), loops::quick::spread(one.len(), threads, |i| Way::new(&Base::with(one[i].0, one[i].1, [0.; 4], edge, false), false))] }; Table { near: make(near), far: make(far), n, kind }
    }
    pub fn work(threads: usize) -> Table { Table::grid(Kind::Dirac, false, threads) }
    /// Working and dense grids. The scalar needs more angles: sigma2 on the background of a large sigma1 on the ψ grid is noise already at l ~ 1.
    pub fn grid(kind: Kind, fine: bool, threads: usize) -> Table { let (near, far) = match (kind, fine) { (Kind::Dirac, false) => ((8, 6, 20), (14, 10, 32)), (Kind::Dirac, true) => ((12, 8, 32), (20, 14, 48)), (Kind::Scalar, false) => ((10, 8, 24), (20, 14, 40)), (Kind::Scalar, true) => ((16, 12, 32), (30, 20, 64)) }; Table::of(kind, 3, near, far, threads) }
    /// For ψ - B1, B2, B3, Z' and two residuals at numeric rho in the loop; for the scalar - sources sigma1, sigma2, 0, F' and two residuals (phi::split). p.eta - dimension of this field.
    pub fn run(&self, p: &Point, rho: [f64; 2], ls: &[f64], threads: usize) -> Vec<[f64; 6]> { self.many(p, &[rho], &[p.eta], ls, threads).remove(0) }
    /// Coefficients of the same answer by MON monomials at eta = 0 and 1: [l][number][eta]. The answer is a third-degree polynomial in the couplings (two vertices and an insertion) and linear in eta, so at fixed gravity the loops are computed once.
    pub fn poly(&self, p: &Point, ls: &[f64], threads: usize) -> Vec<[[[f64; 10]; 2]; 6]> {
        let at = [0., 0.5, -0.5, 1.]; let nodes: Vec<[f64; 2]> = MON.iter().map(|m| [at[m.0], at[m.1]]).collect(); let inv: Vec<Vec<f64>> = (0..10).map(|j| loops::func::solve(nodes.iter().map(|r| MON.iter().map(|m| r[0].powi(m.0 as i32) * r[1].powi(m.1 as i32)).collect()).collect(), (0..10).map(|i| (i == j) as u8 as f64).collect())).collect();
        let v = self.many(p, &nodes, &[0., 1.], ls, threads); (0..ls.len()).map(|l| std::array::from_fn(|c| std::array::from_fn(|e| std::array::from_fn(|k| (0..10).map(|n| inv[n][k] * v[2 * n + e][l][c]).sum())))).collect()
    }
    /// Answers at all combinations of couplings and eta: [couplings x eta][l]. The mode contraction gather does not depend on eta.
    fn many(&self, p: &Point, rho: &[[f64; 2]], eta: &[f64], ls: &[f64], threads: usize) -> Vec<Vec<[f64; 6]>> {
        let sc = self.kind == Kind::Scalar; let pe: Vec<Point> = eta.iter().map(|e| Point { eta: *e, ..p.clone() }).collect(); let ne = eta.len(); let nc = rho.len() * ne; type Out = [[f64; 5]; 4];
        let mut o = vec![vec![[0.; 6]; ls.len()]; nc]; for (set, pick) in [(&self.near, true), (&self.far, false)] { let which: Vec<usize> = (0..ls.len()).filter(|i| (ls[*i] < if sc { 0.7 } else { 1.1 }) == pick).collect(); if which.is_empty() { continue; } let l: Vec<f64> = which.iter().map(|i| ls[*i]).collect();
            let fs = fours(p, &p.line(self.n, l.iter().fold(0f64, |m, l| m.max(*l)))); let total = set[0].len() + set[1].len(); let rs: Vec<Vec<[F4; 2]>> = fs.iter().map(|f| rho.iter().map(|r| [f.z * r[0], f.z * r[1]]).collect()).collect();
            let part = loops::quick::spread(total, threads, |i| -> Vec<Out> { let mut all = vec![[[0.; 5]; 4]; l.len() * nc]; let each = |mut one: Box<dyn FnMut(&Four, &[F4; 2], usize) + '_>| for (f, r) in fs.iter().zip(&rs) { for (n, r) in r.iter().enumerate() { one(f, r, n * ne * l.len()); } };
                if i < set[0].len() { let b = &set[0][i]; each(Box::new(|f, r, from| { let g = gather::<3>(p.full(), self.kind, b, f, r); let (is, w) = (f.s.inv(), f.wt * f.z * (crate::flow::G * b.wt)); let by = if sc { [w, w * f.s, w * f.z] } else { [w * f.s, w, w * is] };
                    for (e, p) in pe.iter().enumerate() { for (l, o) in l.iter().zip(&mut all[from + e * l.len()..]) { let h = is * *l; for c in 0..3 { let u = [L[c][0], L[c][1]]; let mut add = |v: [[F4; 3]; 2], sign: f64| { if sc { let v = v[0]; let o = &mut o[c + 1]; o[0] += (by[0] * v[2]).total(); o[1] += (by[2] * v[0]).total(); o[2] += sign * (by[1] * v[1]).total(); } else { for k in 0..2 { o[c + 1][k] += sign * (by[2] * v[k][2]).total(); o[c + 1][2 + k] += sign * (by[0] * v[k][0]).total(); } } };
                        add(wave(self.kind, b, &g, p, f.z, h, u), 1.); if b.twin { add(wave(self.kind, b, &g, p, f.z, -h, u), -1.); } } } } })); }
                else { let b = &set[1][i - set[0].len()]; each(Box::new(|f, r, from| { let g = gather::<4>(p.full(), self.kind, b, f, r); let (is, w) = (f.s.inv(), f.wt * f.z * (crate::flow::G * b.wt)); for (e, p) in pe.iter().enumerate() { for (l, o) in l.iter().zip(&mut all[from + e * l.len()..]) { let v = still(self.kind, b, &g, p, f.z, is * *l); let mut w = w * f.s; if sc { w = w * f.s; } for k in 0..4 { o[0][k] += (w * v[k]).total(); w = w * is; } } } })); }
                all });
            for (n, o) in o.iter_mut().enumerate() { for (j, i) in which.iter().enumerate() { let at = |c: usize, k: usize| part.iter().map(|x| x[n * l.len() + j][c][k]).sum(); o[*i] = if sc { crate::phi::split(l[j], &at) } else { split(l[j], &at) }; } } }
        o
    }
}
/// Yukawa on the wave.
pub mod mass;
