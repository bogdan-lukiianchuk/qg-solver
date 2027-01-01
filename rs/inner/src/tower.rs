//! Second variation of the graviton action in the field of external h: vertices with any number of legs at once.
//! Action -w R - ½ R (C + D / 6) R + S_ab D S_ab, S - traceless Ricci, C and D - functions of -nabla^2; g = e^h, tr h = 0, so sqrt g = 1.
//! Each quantity is a polynomial linear in each external leg (a number for each subset of legs), plus a linear part in the incoming wave a, for all six modes at once. The second leg inside the loop is open: the derivative of the action with respect to h is taken by a reverse pass.
//! Derivatives enter as i K, the factors i are taken out: omega and c^a_mn are stored divided by i.
use gamma2::geo::{M4, V4};
/// Lanes for the incoming wave: six modes and two empty ones, to fill whole registers.
pub const LANE: usize = 8;
type Lane = [f64; LANE];
/// f(z) = end + sum r / (z + m).
#[derive(Clone, Debug)]
pub struct Fit { pub end: f64, pub r: Vec<f64> }
/// Action functions: w, C + D / 6 at R and D at S_ab, with common poles.
#[derive(Clone, Debug)]
pub struct Funcs { pub w: f64, pub m: Vec<f64>, pub scalar: Fit, pub tensor: Fit }
/// Least squares with a small addition on the diagonal, columns normalized.
fn least(rows: &[(Vec<f64>, f64)]) -> Vec<f64> {
    let n = rows[0].0.len(); let size: Vec<f64> = (0..n).map(|j| rows.iter().map(|r| r.0[j].powi(2)).sum::<f64>().sqrt()).collect(); let mut a = vec![vec![0.; n + 1]; n];
    for (x, y) in rows { for i in 0..n { for j in 0..n { a[i][j] += x[i] * x[j] / (size[i] * size[j]); } a[i][n] += x[i] * y / size[i]; } } for (i, a) in a.iter_mut().enumerate() { a[i] += 1e-13; }
    for c in 0..n { let p = (c..n).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs())).unwrap(); a.swap(c, p); for i in 0..n { if i != c { let f = a[i][c] / a[c][c]; for j in c..=n { a[i][j] -= f * a[c][j]; } } } } (0..n).map(|i| a[i][n] / a[i][i] / size[i]).collect()
}
impl Funcs {
    /// Fit of C(z), D(z) by poles; also returns the largest error of C and D for z up to top.
    pub fn new(w: f64, cd: &dyn Fn(f64) -> [f64; 2], top: f64) -> (Funcs, f64) { Funcs::of(w, cd, top, 10, 0.12, 2.45) }
    /// n poles at the points m0 q^i.
    pub fn of(w: f64, cd: &dyn Fn(f64) -> [f64; 2], top: f64, n: usize, m0: f64, q: f64) -> (Funcs, f64) { Funcs::weighted(w, cd, &|_| [1.; 2], top, n, m0, q) }
    /// The same; size - weights of the errors of C and D at given z, the returned error is with them too.
    pub fn weighted(w: f64, cd: &dyn Fn(f64) -> [f64; 2], size: &dyn Fn(f64) -> [f64; 2], top: f64, n: usize, m0: f64, q: f64) -> (Funcs, f64) {
        let m: Vec<f64> = (0..n).map(|i| m0 * q.powi(i as i32)).collect(); let zs: Vec<f64> = std::iter::once(0.).chain((0..90).map(|i| 1e-3 * (top / 1e-3).powf(i as f64 / 89.))).collect();
        let of = |k: usize| { let rows: Vec<(Vec<f64>, f64)> = zs.iter().map(|z| { let s = size(*z)[k]; (std::iter::once(s).chain(m.iter().map(|m| s / (z + m))).collect(), s * cd(*z)[k]) }).collect(); let x = least(&rows); let bad = rows.iter().map(|(r, y)| (r.iter().zip(&x).map(|(a, b)| a * b).sum::<f64>() - y).abs()).fold(0., f64::max); (Fit { end: x[0], r: x[1..].to_vec() }, bad) };
        let ((c, e), (d, f)) = (of(0), of(1)); let scalar = Fit { end: c.end + d.end / 6., r: c.r.iter().zip(&d.r).map(|(c, d)| c + d / 6.).collect() }; (Funcs { w, m, scalar, tensor: d }, e.max(f))
    }
}
#[derive(Clone, Copy)]
enum Op { /** z += c x y */ Mul(u32, u32, u32, f64), /** the same, x - h itself, z - power of h with the given index */ Leg(u32, u32, u32, f64, u8), /** z += c x */ Lin(u32, u32, f64), /** z += c K_d x */ Mom(u32, u32, u8, f64) }
/// Geometry record: from h to omega, g^mn, R and M = S_ab in self-dual parts.
pub struct Tape { ops: Vec<Op>, n: usize, h: [[u32; 4]; 4], om: [[[u32; 3]; 4]; 2], g: [[u32; 4]; 4], r: u32, s: [[u32; 3]; 3], /** quantities that have 1 without legs */ ones: Vec<u32> }
const PAIR: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
fn pair(a: usize, b: usize) -> (usize, f64) { let (i, j, s) = if a < b { (a, b, 1.) } else { (b, a, -1.) }; (PAIR.iter().position(|p| *p == (i, j)).unwrap(), s) }
const NEXT: [(usize, usize); 3] = [(1, 2), (2, 0), (0, 1)];
impl Tape {
    /// order - largest number of legs of a vertex.
    pub fn new(order: usize) -> Tape {
        let mut n = 0u32; let mut ops = vec![]; let mut var = || { n += 1; n - 1 };
        let mut h = [[0; 4]; 4]; for a in 0..4 { for b in a..4 { let v = var(); h[a][b] = v; h[b][a] = v; } } // e^{h/2} and e^{-h/2}: the series terms are common
        let mat = |var: &mut dyn FnMut() -> u32| -> [[u32; 4]; 4] { std::array::from_fn(|_| std::array::from_fn(|_| var())) }; let mut ps: Vec<[[u32; 4]; 4]> = vec![]; // a quantity is always recorded after all those it is composed of
        for k in 1..=order { let p = mat(&mut var); let c = 0.5 / k as f64; for a in 0..4 { for b in 0..4 { match ps.last() { None => ops.push(Op::Lin(p[a][b], h[a][b], c)), Some(l) => for m in 0..4 { ops.push(Op::Leg(p[a][b], h[a][m], l[m][b], c, k as u8)); } } } } ps.push(p); }
        let (up, dn) = (mat(&mut var), mat(&mut var)); for (k, p) in ps.iter().enumerate() { for a in 0..4 { for b in 0..4 { ops.push(Op::Lin(up[a][b], p[a][b], 1.)); ops.push(Op::Lin(dn[a][b], p[a][b], if k % 2 == 1 { 1. } else { -1. })); } } }
        // c^a_mn = K_m e^a_n - K_n e^a_m, then both lower legs - into the frame
        let c: [[u32; 6]; 4] = std::array::from_fn(|a| std::array::from_fn(|q| { let v = var(); let (m, k) = PAIR[q]; ops.push(Op::Mom(v, up[a][k], m as u8, 1.)); ops.push(Op::Mom(v, up[a][m], k as u8, -1.)); v }));
        let mut flat = |ops: &mut Vec<Op>, x: &[u32; 6]| -> [u32; 6] { let half: [[u32; 4]; 4] = std::array::from_fn(|b| std::array::from_fn(|k| { let v = var(); for m in 0..4 { if m != k { let (q, s) = pair(m, k); ops.push(Op::Mul(v, dn[b][m], x[q], s)); } } v })); std::array::from_fn(|q| { let (b, d) = PAIR[q]; let v = var(); for k in 0..4 { ops.push(Op::Mul(v, half[b][k], dn[d][k], 1.)); } v }) };
        let cf: Vec<[u32; 6]> = c.iter().map(|c| flat(&mut ops, c)).collect();
        // omega_{x,yz} = ½ (c_{z,xy} - c_{y,xz} - c_{x,yz}), parts ±: omega^{jk} ± omega^{i3}; the lower index is a coordinate one
        let mut var = { let n = &mut n; move || { *n += 1; *n - 1 } }; let mut om = [[[0; 3]; 4]; 2];
        for (e, sign) in [1., -1.].into_iter().enumerate() { let low: [[u32; 3]; 4] = std::array::from_fn(|x| std::array::from_fn(|i| { let v = var(); let (j, k) = NEXT[i]; for (y, z, f) in [(j, k, 0.5), (i, 3, 0.5 * sign)] { for (a, (p, q), f) in [(z, (x, y), f), (y, (x, z), -f), (x, (y, z), -f)] { if p != q { let (q, s) = pair(p, q); ops.push(Op::Lin(v, cf[a][q], f * s)); } } } v })); for m in 0..4 { for i in 0..3 { let v = var(); for a in 0..4 { ops.push(Op::Mul(v, up[m][a], low[a][i], 1.)); } om[e][m][i] = v; } } }
        // F_mn = -(K_m omega_n - K_n omega_m) + omega_m x omega_n
        let f: [[u32; 6]; 3] = std::array::from_fn(|i| std::array::from_fn(|q| { let v = var(); let (m, k) = PAIR[q]; let w = &om[0]; ops.push(Op::Mom(v, w[k][i], m as u8, -1.)); ops.push(Op::Mom(v, w[m][i], k as u8, 1.)); let (a, b) = NEXT[i]; ops.push(Op::Mul(v, w[m][a], w[k][b], 1.)); ops.push(Op::Mul(v, w[m][b], w[k][a], -1.)); v }));
        let mut flat = |ops: &mut Vec<Op>, x: &[u32; 6]| -> [u32; 6] { let half: [[u32; 4]; 4] = std::array::from_fn(|b| std::array::from_fn(|k| { let v = var(); for m in 0..4 { if m != k { let (q, s) = pair(m, k); ops.push(Op::Mul(v, dn[b][m], x[q], s)); } } v })); std::array::from_fn(|q| { let (b, d) = PAIR[q]; let v = var(); for k in 0..4 { ops.push(Op::Mul(v, half[b][k], dn[d][k], 1.)); } v }) };
        let ff: Vec<[u32; 6]> = f.iter().map(|f| flat(&mut ops, f)).collect(); let mut var = { let n = &mut n; move || { *n += 1; *n - 1 } };
        let r = var(); let s: [[u32; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| { let v = var(); let (k, l) = NEXT[j]; let ((a, sa), (b, sb)) = (pair(k, l), pair(j, 3)); ops.push(Op::Lin(v, ff[i][a], sa)); ops.push(Op::Lin(v, ff[i][b], -sb)); if i == j { ops.push(Op::Lin(r, ff[i][a], 2. * sa)); ops.push(Op::Lin(r, ff[i][b], 2. * sb)); } v }));
        let mut g = [[0; 4]; 4]; for a in 0..4 { for b in a..4 { let v = var(); for m in 0..4 { ops.push(Op::Mul(v, dn[a][m], dn[m][b], 1.)); } g[a][b] = v; g[b][a] = v; } }
        let ones = (0..4).flat_map(|a| [up[a][a], dn[a][a]]).collect(); Tape { ops, n: n as usize, h, om, g, r, s, ones }
    }
}
/// Numbers of all quantities: [quantity][subset].
#[derive(Clone)]
struct Store { ns: usize, v: Vec<f64> }
/// Leg sets and partitions of each into two: (s, beginning, end) in the list u, where both parts are recorded.
#[derive(Clone)]
struct Split { to: Vec<(usize, usize, usize)>, u: Vec<[u8; 2]>, /** how many legs in a set */ size: Vec<u32>, /** leg and the set without it, in a row; each set gets size of them from position first */ leg: Vec<[u8; 2]>, first: Vec<usize>, /** for star: how many one-leg sets there are, and both legs of each pair */ flat: Option<(usize, Vec<[usize; 2]>)> }
impl Split {
    fn with(to: Vec<(usize, usize, usize)>, u: Vec<[u8; 2]>, size: Vec<u32>) -> Split { let (mut leg, mut first) = (vec![], vec![]); for (_, a, e) in &to { first.push(leg.len()); leg.extend(u[*a..*e].iter().filter(|x| size[x[0] as usize] == 1)); } Split { to, u, size, leg, first, flat: None } }
    /// Subsets within a mask.
    fn new(mask: usize) -> Split { let (mut to, mut u) = (vec![], vec![]); for s in 0..=mask { if s & !mask != 0 { continue; } let a = u.len(); let mut r = s; loop { u.push([r as u8, (s ^ r) as u8]); if r == 0 { break; } r = (r - 1) & s; } to.push((s, a, u.len())); } Split::with(to, u, (0..=mask).map(|s| s.count_ones()).collect()) }
    /// Sets "empty; one of a first legs; one of b second; pairs (i, j) of both from the list": indices 0, 1 + i, 1 + a + j, 1 + a + b + position in the list.
    fn star(a: usize, b: usize, pairs: &[(usize, usize)]) -> Split { let (mut to, mut u) = (vec![(0, 0, 1)], vec![[0u8; 2]]); assert!(1 + a + b + pairs.len() <= 64, "more than 64 sets"); let mut put = |s: usize, l: &[[usize; 2]]| { let i = u.len(); u.extend(l.iter().map(|x| x.map(|x| x as u8))); to.push((s, i, u.len())); }; for s in 1..=a + b { put(s, &[[s, 0], [0, s]]); } for (n, (i, j)) in pairs.iter().enumerate() { let s = 1 + a + b + n; let (x, y) = (1 + i, 1 + a + j); put(s, &[[s, 0], [x, y], [y, x], [0, s]]); } let size = (0..to.len()).map(|s| (s > 0) as u32 + (s > a + b) as u32).collect(); Split { flat: Some((a + b, pairs.iter().map(|(i, j)| [1 + i, 1 + a + j]).collect())), ..Split::with(to, u, size) } }
    /// Each leg of set s and the set without it.
    #[inline(always)]
    fn each(&self, s: usize, mut f: impl FnMut(usize, usize)) { for [b, r] in &self.leg[self.first[s]..][..self.size[s] as usize] { f(*b as usize, *r as usize); } }
}
/// z_s += c x_u y_{s - u} for numbers.
#[inline(always)]
fn plain(o: &mut f64, us: &[[u8; 2]], x: &[f64], y: &[f64], c: f64) { let mut a = 0.; for [u, t] in us { a += x[*u as usize] * y[*t as usize]; } *o += c * a; }
/// The same for the part linear in a.
#[inline(always)]
fn tangent(o: &mut Lane, us: &[[u8; 2]], s: usize, (x, xt): (&[f64], &[Lane]), (y, yt): (&[f64], &[Lane]), c: f64) {
    let n = s + 1; let (x, xt, y, yt) = (&x[..n], &xt[..n], &y[..n], &yt[..n]); let (mut a, mut b) = ([0.; LANE], [0.; LANE]); // two accumulators: the additions do not wait for each other
    for [u, v] in us { let (u, v) = (*u as usize, *v as usize); gather(&mut a, [(x[u], &yt[v])]); gather(&mut b, [(y[v], &xt[u])]); }
    gather(o, [(c, &a), (c, &b)]);
}
/// The same as tangent, for all star sets of one level in a row (0 - empty, 1 - one leg, 2 - pair): o - over sets from the zeroth. Most quantities have zero without legs, such terms are skipped.
#[inline(always)]
fn level(o: &mut [Lane], (one, pairs): (usize, &[[usize; 2]]), n: usize, (x, xt): (&[f64], &[Lane]), (y, yt): (&[f64], &[Lane]), c: f64) {
    let ns = 1 + one + pairs.len(); let (o, x, xt, y, yt) = (&mut o[..ns], &x[..ns], &xt[..ns], &y[..ns], &yt[..ns]); let (x0, y0, xt0, yt0) = (c * x[0], c * y[0], xt[0], yt[0]); if n == 0 { gather(&mut o[0], [(x0, &yt0), (y0, &xt0)]); return; } let zero = x0 == 0. && y0 == 0.;
    if n == 1 { for s in 1..1 + one { let (a, b) = ((c * x[s], &yt0), (c * y[s], &xt0)); if zero { gather(&mut o[s], [a, b]); } else { gather(&mut o[s], [a, b, (x0, &yt[s]), (y0, &xt[s])]); } } return; }
    for (i, [u, v]) in pairs.iter().enumerate() { let (s, u, v) = (1 + one + i, *u, *v); let (a, b, d, e, f, g) = ((c * x[s], &yt0), (c * y[s], &xt0), (c * x[u], &yt[v]), (c * x[v], &yt[u]), (c * y[u], &xt[v]), (c * y[v], &xt[u])); if zero { gather(&mut o[s], [a, b, d, e, f, g]); } else { gather(&mut o[s], [a, b, d, e, f, g, (x0, &yt[s]), (y0, &xt[s])]); } }
}
/// Sum over partitions for all sets at once.
#[inline(always)]
fn join(o: &mut [Lane], sp: &Split, x: (&[f64], &[Lane]), y: (&[f64], &[Lane]), c: f64) { match &sp.flat { Some((one, pairs)) => for n in 0..3 { level(o, (*one, pairs), n, x, y, c); }, None => for (s, a, e) in &sp.to { tangent(&mut o[*s], &sp.u[*a..*e], *s, x, y, c); } } }
#[inline(always)]
fn axpy(o: &mut Lane, c: f64, x: &Lane) { gather(o, [(c, x)]); }
/// o += sum of c x. By explicit instructions: the compiler computed loops over LANE inside large functions one number at a time.
#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
#[inline(always)]
fn gather<const N: usize>(o: &mut Lane, t: [(f64, &Lane); N]) { use std::arch::x86_64::*; const { assert!(LANE == 8) }; unsafe { for h in [0, 4] { let to = o.as_mut_ptr().add(h); let mut a = _mm256_loadu_pd(to); for (c, x) in &t { a = _mm256_fmadd_pd(_mm256_set1_pd(*c), _mm256_loadu_pd(x.as_ptr().add(h)), a); } _mm256_storeu_pd(to, a); } } }
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma")))]
#[inline(always)]
fn gather<const N: usize>(o: &mut Lane, t: [(f64, &Lane); N]) { for (c, x) in t { for i in 0..LANE { o[i] = c.mul_add(x[i], o[i]); } } }
/// External leg field: momentum of each subset, numbers of all quantities without a, solutions of (-nabla^2 + m) X = source and derivatives of the action.
pub struct Back<'a> { tape: &'a Tape, f: &'a Funcs, k: Vec<V4>, fwd: Store, bar: Store, chains: Vec<Chain>, /** sets, if these are not all subsets */ own: Option<Split> }
/// X, P_n X = (K + omega)_n X and J^m = g^mn P_n X: [component][subset] in a row.
#[derive(Clone)]
struct Chain { x: Store, p: Store, j: Store }
fn split2(v: &mut [f64], ns: usize, z: u32) -> (&mut [f64], &[f64]) { let (a, b) = v.split_at_mut(z as usize * ns); let (z, _) = b.split_at_mut(ns); (z, a) }
impl<'a> Back<'a> {
    /// Legs (h, momentum).
    pub fn new(tape: &'a Tape, f: &'a Funcs, legs: &[(M4, V4)]) -> Back<'a> {
        let n = legs.len(); let ns = 1 << n; let k: Vec<V4> = (0..ns).map(|s| std::array::from_fn(|d| (0..n).filter(|i| s >> i & 1 == 1).map(|i| legs[i].1[d]).sum())).collect(); let at: Vec<(usize, M4)> = legs.iter().enumerate().map(|(i, l)| (1 << i, l.0)).collect(); Back::build(tape, f, k, &at, Split::new(ns - 1), false)
    }
    /// All sets "empty; h from left; h from right; pair (left, right) from the list pairs" at once (indices - Split::star): left has one momentum p, right has one momentum q.
    pub fn star(tape: &'a Tape, f: &'a Funcs, (left, p): (&[M4], &V4), (right, q): (&[M4], &V4), pairs: &[(usize, usize)]) -> Back<'a> { let (a, b) = (left.len(), right.len()); let sum: V4 = std::array::from_fn(|d| p[d] + q[d]); let k = std::iter::once([0.; 4]).chain((0..a).map(|_| *p)).chain((0..b).map(|_| *q)).chain(pairs.iter().map(|_| sum)).collect(); let at: Vec<(usize, M4)> = left.iter().chain(right).enumerate().map(|(i, h)| (1 + i, *h)).collect(); Back::build(tape, f, k, &at, Split::star(a, b, pairs), true) }
    fn build(tape: &'a Tape, f: &'a Funcs, k: Vec<V4>, legs: &[(usize, M4)], sp: Split, own: bool) -> Back<'a> {
        let ns = k.len(); let mut b = Back { tape, f, k, fwd: Store { ns, v: vec![0.; tape.n * ns] }, bar: Store { ns, v: vec![0.; tape.n * ns] }, chains: vec![], own: None };
        let v = &mut b.fwd.v; for (i, h) in legs { for a in 0..4 { for c in a..4 { v[tape.h[a][c] as usize * ns + i] = h[4 * a + c]; } } } for o in &tape.ones { v[*o as usize * ns] = 1.; }
        for op in &tape.ops { match *op {
            Op::Mul(z, x, y, c) | Op::Leg(z, x, y, c, _) => { let (z, r) = split2(v, ns, z); let (x, y) = (&r[x as usize * ns..][..ns], &r[y as usize * ns..][..ns]); for (s, a, e) in &sp.to { plain(&mut z[*s], &sp.u[*a..*e], x, y, c); } }
            Op::Lin(z, x, c) => { let (z, r) = split2(v, ns, z); for (z, x) in z.iter_mut().zip(&r[x as usize * ns..][..ns]) { *z += c * x; } }
            Op::Mom(z, x, d, c) => { let (z, r) = split2(v, ns, z); for ((z, x), k) in z.iter_mut().zip(&r[x as usize * ns..][..ns]).zip(&b.k) { *z += c * k[d as usize] * x; } } } }
        for i in 0..f.m.len() { for t in [false, true] { let c = b.chain(i, t, &sp); b.chains.push(c); } } b.reverse(&sp); if own { b.own = Some(sp); } b
    }
    fn reverse(&mut self, sp: &Split) {
        self.seed(sp); let (tape, ns) = (self.tape, self.fwd.ns); let (fv, v, k) = (&self.fwd.v, &mut self.bar.v, &self.k); let at = |x: u32| x as usize * ns;
        for op in tape.ops.iter().rev() { match *op {
            Op::Mul(z, x, y, c) | Op::Leg(z, x, y, c, _) => { let zv: Vec<f64> = v[at(z)..][..ns].to_vec(); for (to, by) in [(x, y), (y, x)] { let by = &fv[at(by)..][..ns]; for (s, a, e) in &sp.to { plain(&mut v[at(to) + s], &sp.u[*a..*e], &zv, by, c); } } }
            Op::Lin(z, x, c) => for s in 0..ns { v[at(x) + s] += c * v[at(z) + s]; },
            Op::Mom(z, x, d, c) => for s in 0..ns { v[at(x) + s] -= c * k[s][d as usize] * v[at(z) + s]; } } }
    }
    /// Omega acting on component c of tensor (i, j): list (part, omega index, other component, sign) for -omega x X.
    fn turn(c: usize) -> [(usize, usize, usize, f64); 4] { let (i, j) = (c / 3, c % 3); let ((a, b), (p, q)) = (NEXT[i], NEXT[j]); [(0, a, 3 * b + j, -1.), (0, b, 3 * a + j, 1.), (1, p, 3 * i + q, -1.), (1, q, 3 * i + p, 1.)] }
    fn size(t: bool) -> usize { if t { 9 } else { 1 } }
    fn source(&self, t: bool, c: usize, ns: usize) -> usize { ns * (if t { self.tape.s[c / 3][c % 3] } else { self.tape.r }) as usize }
    fn chain(&self, i: usize, t: bool, sp: &Split) -> Chain {
        let ns = self.fwd.ns; let nc = Self::size(t); let m = self.f.m[i]; let v = &self.fwd.v; let (mut x, mut p, mut j) = (vec![0.; nc * ns], vec![0.; 4 * nc * ns], vec![0.; 4 * nc * ns]); let om = |e: usize, d: usize, i: usize| &v[self.tape.om[e][d][i] as usize * ns..][..ns]; let g = |a: usize, b: usize| &v[self.tape.g[a][b] as usize * ns..][..ns];
        for (s, a, e) in &sp.to { let (s, us) = (*s, &sp.u[*a..*e]); let k = &self.k[s];
            if t { for d in 0..4 { for c in 0..9 { let mut o = 0.; for (e, w, b, f) in Self::turn(c) { plain(&mut o, us, om(e, d, w), &x[b * ns..][..ns], f); } p[(4 * c + d) * ns + s] = o; } } }
            for c in 0..nc { for d in 0..4 { let mut o = 0.; for b in 0..4 { plain(&mut o, us, g(d, b), &p[(4 * c + b) * ns..][..ns], 1.); } j[(4 * c + d) * ns + s] = o; } }
            let mut box0 = [0.; 9]; for c in 0..nc { for d in 0..4 { box0[c] += k[d] * j[(4 * c + d) * ns + s]; if t { for (e, w, b, f) in Self::turn(c) { plain(&mut box0[c], us, om(e, d, w), &j[(4 * b + d) * ns..][..ns], f); } } } }
            let z = k.iter().map(|k| k * k).sum::<f64>(); for c in 0..nc { let y = (v[self.source(t, c, ns) + s] - box0[c]) / (z + m); x[c * ns + s] = y; for d in 0..4 { p[(4 * c + d) * ns + s] += k[d] * y; j[(4 * c + d) * ns + s] += k[d] * y; } } }
        let of = |v: Vec<f64>| Store { ns, v }; Chain { x: of(x), p: of(p), j: of(j) }
    }
    /// Derivatives of the action with respect to R, S_ab, g^mn and omega.
    fn seed(&mut self, sp: &Split) {
        let ns = self.fwd.ns; let tp = self.tape; let v = &self.fwd.v; let o = &mut self.bar.v; let at = |x: u32| x as usize * ns; o[at(tp.r)] -= self.f.w;
        for t in [false, true] { let (end, a) = if t { (self.f.tensor.end, 2.) } else { (self.f.scalar.end, -1.) }; for c in 0..Self::size(t) { let y = at(if t { tp.s[c / 3][c % 3] } else { tp.r }); for s in 0..ns { o[y + s] += a * end * v[y + s]; } } }
        for (i, q) in self.chains.iter().enumerate() { let t = i % 2 == 1; let r = (if t { &self.f.tensor } else { &self.f.scalar }).r[i / 2]; let a = if t { 2. } else { -1. };
            for c in 0..Self::size(t) { let y = at(if t { tp.s[c / 3][c % 3] } else { tp.r }); for s in 0..ns { o[y + s] += a * r * q.x.v[c * ns + s]; }
                for m in 0..4 { for b in m..4 { let f = 0.5 * a * r * if m == b { 1. } else { 2. }; for (s, a, e) in &sp.to { plain(&mut o[at(tp.g[m][b]) + s], &sp.u[*a..*e], &q.p.v[(4 * c + m) * ns..][..ns], &q.p.v[(4 * c + b) * ns..][..ns], f); } } }
                if t { for d in 0..4 { for (e, w, b, f) in Self::turn(c) { for (s, a, l) in &sp.to { plain(&mut o[at(tp.om[e][d][w]) + s], &sp.u[*a..*l], &q.j.v[(4 * c + d) * ns..][..ns], &q.x.v[b * ns..][..ns], 2. * r * f); } } } } } }
    }
    /// Derivative of the action with respect to h_ab at leg subset s (symmetric matrix).
    pub fn slope(&self, s: usize) -> M4 { self.open(|v| self.bar.v[v as usize * self.fwd.ns + s]) }
    fn open(&self, f: impl Fn(u32) -> f64) -> M4 { std::array::from_fn(|i| { let v = f(self.tape.h[i / 4][i % 4]); if i / 4 == i % 4 { v } else { 0.5 * v } }) }
}
/// Working memory of the linear part: one per thread.
pub struct Work { f: Vec<Lane>, b: Vec<Lane>, x: Vec<Lane>, p: Vec<Lane>, j: Vec<Lane>, /** numbers of the leg field only for subsets of the mask */ v: Vec<f64>, bar: Vec<f64> }
impl Work { pub fn new() -> Work { Work { f: vec![], b: vec![], x: vec![], p: vec![], j: vec![], v: vec![], bar: vec![] } } }
fn clean(v: &mut Vec<Lane>, n: usize) { v.clear(); v.resize(n, [0.; LANE]); }
/// Only subsets from the list, in a row.
fn pick(to: &mut Vec<f64>, from: &[f64], ns: usize, subs: &[usize]) { for x in from.chunks_exact(ns) { to.extend(subs.iter().map(|s| x[*s])); } }
impl Back<'_> {
    /// The same leg field with other w, C and D with the same poles: the geometry and chains are the same.
    pub fn with<'b>(&self, f: &'b Funcs) -> Back<'b> where Self: 'b { assert!(f.m == self.f.m, "the poles differ"); let mut b = Back { tape: self.tape, f, k: self.k.clone(), fwd: self.fwd.clone(), bar: Store { ns: self.bar.ns, v: vec![0.; self.bar.v.len()] }, chains: self.chains.clone(), own: self.own.clone() }; match &self.own { Some(s) => b.reverse(s), None => b.reverse(&Split::new(self.fwd.ns - 1)) } b }
    /// Vertices "wave a - legs s - output": six waves a with momentum q, legs from the mask (for star - all sets). Returns [subset][wave] derivative of the action with respect to h; output momentum -(q + K_s).
    pub fn apply(&self, w: &mut Work, q: &V4, a: &[M4; 6], mask: usize, out: &mut Vec<[M4; 6]>) { self.apply_to(w, q, a, mask, out, None) }
    /// The same; also - the field of the same legs with other w, C and D (with): the forward pass and chains are common.
    pub fn apply_to(&self, w: &mut Work, q: &V4, a: &[M4; 6], mask: usize, out: &mut Vec<[M4; 6]>, also: Option<(&Back, &mut Vec<[M4; 6]>)>) { match also { None => self.apply_all(w, q, a, mask, out, &[], &mut []), Some((b, o)) => self.apply_all(w, q, a, mask, out, &[b], std::slice::from_mut(o)) } }
    /// The same for any number of fields of the same legs: others - fields (with), more - their vertices.
    pub fn apply_all(&self, w: &mut Work, q: &V4, a: &[M4; 6], mask: usize, out: &mut Vec<[M4; 6]>, others: &[&Back], more: &mut [Vec<[M4; 6]>]) {
        // subsets of the mask in a row: the index within the mask preserves inclusion, so the partitions are the same
        let all = self.fwd.ns; let subs: Vec<usize> = (0..all).filter(|s| self.own.is_some() || s & !mask == 0).collect(); let ns = subs.len(); let tp = self.tape; let new; let sp = match &self.own { Some(s) => s, None => { new = Split::new(ns - 1); &new } }; let k: Vec<V4> = subs.iter().map(|s| std::array::from_fn(|d| self.k[*s][d] + q[d])).collect(); let at = |x: u32| x as usize * ns; clean(&mut w.f, tp.n * ns);
        w.v.clear(); pick(&mut w.v, &self.fwd.v, all, &subs); for c in &self.chains { for s in [&c.x, &c.p, &c.j] { pick(&mut w.v, &s.v, all, &subs); } } let (v, chains) = w.v.split_at(tp.n * ns);
        for i in 0..4 { for j in i..4 { w.f[at(tp.h[i][j])] = std::array::from_fn(|l| if l < 6 { a[l][4 * i + j] } else { 0. }); } }
        for op in &tp.ops { match *op {
            Op::Mul(z, x, y, c) => { let (r, zt) = w.f.split_at_mut(at(z)); let (x, y) = ((&v[at(x)..][..ns], &r[at(x)..][..ns]), (&v[at(y)..][..ns], &r[at(y)..][..ns])); join(zt, sp, x, y, c); }
            // a power k with wave a exists only with k - 1 legs; for h the wave only without legs, one leg
            Op::Leg(z, x, y, c, k) => { let (r, zt) = w.f.split_at_mut(at(z)); let (xv, xt, yv, yt) = (&v[at(x)..][..ns], &r[at(x)], &v[at(y)..][..ns], &r[at(y)..][..ns]); for s in 0..ns { if sp.size[s] + 1 != k as u32 { continue; } axpy(&mut zt[s], c * yv[s], xt); sp.each(s, |b, r| axpy(&mut zt[s], c * xv[b], &yt[r])); } }
            Op::Lin(z, x, c) => { let (r, zt) = w.f.split_at_mut(at(z)); for (z, x) in zt[..ns].iter_mut().zip(&r[at(x)..][..ns]) { axpy(z, c, x); } }
            Op::Mom(z, x, d, c) => { let (r, zt) = w.f.split_at_mut(at(z)); for ((z, x), k) in zt[..ns].iter_mut().zip(&r[at(x)..][..ns]).zip(&k) { axpy(z, c * k[d as usize], x); } } } }
        let n = tp.n * ns; clean(&mut w.b, n * (1 + others.len())); assert!(more.len() == others.len()); for o in others { assert!(o.f.m == self.f.m && o.k == self.k, "other poles or legs"); debug_assert!(o.fwd.v == self.fwd.v); }
        let mut from = 0; for i in 0..self.chains.len() { let nc = Self::size(i % 2 == 1) * ns; let q = (&chains[from..][..nc], &chains[from + nc..][..4 * nc], &chains[from + 5 * nc..][..4 * nc]); from += 9 * nc; self.chain_to((v, &w.f), q, (&mut w.x, &mut w.p, &mut w.j), i, sp, &k, others, &mut w.b); }
        let bar = &mut w.bar; let f = &w.f; let (b, rest) = w.b.split_at_mut(n); self.finish((v, f), bar, b, sp, &k, &subs, out); for ((o, b), out) in others.iter().zip(rest.chunks_exact_mut(n)).zip(more) { o.finish((v, f), bar, b, sp, &k, &subs, out); }
    }
    /// Contribution without poles and the reverse pass to h.
    fn finish(&self, (v, f): (&[f64], &[Lane]), bar: &mut Vec<f64>, b: &mut [Lane], sp: &Split, k: &[V4], subs: &[usize], out: &mut Vec<[M4; 6]>) {
        let ns = subs.len(); let tp = self.tape; let at = |x: u32| x as usize * ns; bar.clear(); pick(bar, &self.bar.v, self.fwd.ns, subs);
        for (i, r) in [&self.f.scalar, &self.f.tensor].into_iter().enumerate() { let t = i == 1; for c in 0..Self::size(t) { let y = self.source(t, c, ns); for s in y..y + ns { axpy(&mut b[s], r.end * if t { 2. } else { -1. }, &f[s]); } } }
        for op in tp.ops.iter().rev() { match *op {
            Op::Mul(z, x, y, c) => { let (r, zt) = b.split_at_mut(at(z)); let z = (&bar[at(z)..][..ns], &zt[..ns]); for (to, by) in [(x, y), (y, x)] { let by = (&v[at(by)..][..ns], &f[at(by)..][..ns]); join(&mut r[at(to)..], sp, z, by, c); } }
            Op::Leg(z, x, y, c, k) => { let (r, zt) = b.split_at_mut(at(z)); let (zv, zt) = (&bar[at(z)..][..ns], &zt[..ns]); let k = k as u32; let (yv, yt, xv, xt) = (&v[at(y)..][..ns], &f[at(y)..][..ns], &v[at(x)..][..ns], &f[at(x)]);
                for (s, a, e) in &sp.to { let o = &mut r[at(x) + s]; for [u, r] in &sp.u[*a..*e] { let (u, r) = (*u as usize, *r as usize); let n = sp.size[u]; if n + 1 == k { axpy(o, c * yv[u], &zt[r]); } else if n + 2 == k { axpy(o, c * zv[r], &yt[u]); } } }
                for s in 0..ns { let o = &mut r[at(y) + s]; axpy(o, c * zv[s], xt); sp.each(s, |b, r| axpy(o, c * xv[b], &zt[r])); } }
            Op::Lin(z, x, c) => { let (r, zt) = b.split_at_mut(at(z)); for (x, z) in r[at(x)..][..ns].iter_mut().zip(&zt[..ns]) { axpy(x, c, z); } }
            Op::Mom(z, x, d, c) => { let (r, zt) = b.split_at_mut(at(z)); for ((x, z), k) in r[at(x)..][..ns].iter_mut().zip(&zt[..ns]).zip(k) { axpy(x, -c * k[d as usize], z); } } } }
        out.clear(); out.resize(self.fwd.ns, [[0.; 16]; 6]); for (s, g) in subs.iter().enumerate() { for l in 0..6 { out[*g][l] = self.open(|x| b[at(x) + s][l]); } }
    }
    /// Linear part of one chain and its contribution to the derivatives of the action: in bs in a row its own and those of the fields others.
    fn chain_to(&self, (fv, ft): (&[f64], &[Lane]), (qx, qp, qj): (&[f64], &[f64], &[f64]), (x, p, j): (&mut Vec<Lane>, &mut Vec<Lane>, &mut Vec<Lane>), i: usize, sp: &Split, k: &[V4], others: &[&Back], bs: &mut [Lane]) {
        let ns = k.len(); let t = i % 2 == 1; let nc = Self::size(t); let m = self.f.m[i / 2]; let tp = self.tape; let zero = [0.; LANE]; for (v, n) in [(&mut *x, nc), (&mut *p, 4 * nc), (&mut *j, 4 * nc)] { clean(v, n * ns); }
        let om = |e: usize, d: usize, i: usize| { let a = tp.om[e][d][i] as usize * ns; (&fv[a..][..ns], &ft[a..][..ns]) }; let g = |a: usize, b: usize| { let a = tp.g[a][b] as usize * ns; (&fv[a..][..ns], &ft[a..][..ns]) };
        if let Some((one, pairs)) = &sp.flat { let at = (*one, &pairs[..]); for (n, on) in [0..1, 1..1 + one, 1 + one..ns].into_iter().enumerate() {
            if t && n > 0 { for d in 0..4 { for c in 0..9 { let o = &mut p[(4 * c + d) * ns..]; for (e, y, b, f) in Self::turn(c) { level(o, at, n, om(e, d, y), (&qx[b * ns..][..ns], &x[b * ns..][..ns]), f); } } } }
            if n > 0 { for c in 0..nc { for d in 0..4 { let o = &mut j[(4 * c + d) * ns..]; for b in 0..4 { let m = (4 * c + b) * ns; level(o, at, n, g(d, b), (&qp[m..][..ns], &p[m..][..ns]), 1.); } } } }
            for c in 0..nc { let o = &mut x[c * ns..][..ns]; for d in 0..4 { for (s, j) in on.clone().zip(&j[(4 * c + d) * ns..][on.clone()]) { axpy(&mut o[s], k[s][d], j); } if t && n > 0 { for (e, y, b, f) in Self::turn(c) { let m = (4 * b + d) * ns; level(o, at, n, om(e, d, y), (&qj[m..][..ns], &j[m..][..ns]), f); } } } let src = &ft[self.source(t, c, ns)..][..ns]; for s in on.clone() { let z = k[s].iter().map(|k| k * k).sum::<f64>(); let r = 1. / (z + m); for l in 0..LANE { o[s][l] = (src[s][l] - o[s][l]) * r; } } }
            for c in 0..nc { for d in 0..4 { let m = (4 * c + d) * ns; for s in on.clone() { let y = x[c * ns + s]; axpy(&mut p[m + s], k[s][d], &y); axpy(&mut j[m + s], k[s][d], &y); } } } }
        } else {
        for (s, a, e) in &sp.to { let (s, us) = (*s, &sp.u[*a..*e]); let k = &k[s];
            // without legs omega, X, P and J of the field are zeros, so the first subset is skipped everywhere
            if t && s > 0 { for d in 0..4 { for c in 0..9 { let mut o = zero; for (e, y, b, f) in Self::turn(c) { tangent(&mut o, us, s, om(e, d, y), (&qx[b * ns..][..ns], &x[b * ns..][..ns]), f); } p[(4 * c + d) * ns + s] = o; } } }
            if s > 0 { for c in 0..nc { for d in 0..4 { let mut o = zero; for b in 0..4 { let n = (4 * c + b) * ns; tangent(&mut o, us, s, g(d, b), (&qp[n..][..ns], &p[n..][..ns]), 1.); } j[(4 * c + d) * ns + s] = o; } } }
            let z = k.iter().map(|k| k * k).sum::<f64>(); let mut ys = [zero; 9]; for c in 0..nc { let mut o = zero; for d in 0..4 { axpy(&mut o, k[d], &j[(4 * c + d) * ns + s]); if t && s > 0 { for (e, y, b, f) in Self::turn(c) { let n = (4 * b + d) * ns; tangent(&mut o, us, s, om(e, d, y), (&qj[n..][..ns], &j[n..][..ns]), f); } } } let b = &ft[self.source(t, c, ns) + s]; for l in 0..LANE { ys[c][l] = (b[l] - o[l]) / (z + m); } }
            for c in 0..nc { x[c * ns + s] = ys[c]; for d in 0..4 { let n = (4 * c + d) * ns + s; axpy(&mut p[n], k[d], &ys[c]); axpy(&mut j[n], k[d], &ys[c]); } } }
        }
        let mut acc = [zero; 64]; let acc = &mut acc[..ns];
        // without the residue coefficient: each function has its own
        let r = |f: &Funcs| (if t { &f.tensor } else { &f.scalar }).r[i / 2]; let len = bs.len() / (1 + others.len()); let to: Vec<(usize, f64)> = std::iter::once(self.f).chain(others.iter().map(|o| o.f)).enumerate().map(|(i, f)| (i * len, r(f))).filter(|x| x.1 != 0.).collect(); let mut put = |n: usize, x: &Lane| for (at, r) in &to { axpy(&mut bs[at + n], *r, x); }; let a = if t { 2. } else { -1. };
        for c in 0..nc { let y = self.source(t, c, ns); for s in 0..ns { put(y + s, &x[c * ns + s].map(|x| a * x)); } }
        for m in 0..4 { for b in m..4 { let f = 0.5 * a * if m == b { 1. } else { 2. }; let n = tp.g[m][b] as usize * ns; acc.fill(zero); for c in 0..nc { let (x, y) = ((4 * c + m) * ns, (4 * c + b) * ns); join(acc, sp, (&qp[x..][..ns], &p[x..][..ns]), (&qp[y..][..ns], &p[y..][..ns]), f); } for (s, o) in acc.iter().enumerate() { put(n + s, o); } } }
        if t { for c in 0..nc { for d in 0..4 { for (e, y, b, f) in Self::turn(c) { let n = tp.om[e][d][y] as usize * ns; let (u, v) = ((4 * c + d) * ns, b * ns); acc.fill(zero); join(acc, sp, (&qj[u..][..ns], &j[u..][..ns]), (&qx[v..][..ns], &x[v..][..ns]), 2. * f); for (s, o) in acc.iter().enumerate() { put(n + s, o); } } } } }
    }
    /// How many quantities, sets and actions.
    pub fn sizes(&self) -> [usize; 6] { let c = |f: &dyn Fn(&Op) -> bool| self.tape.ops.iter().filter(|o| f(o)).count(); [self.tape.n, self.fwd.ns, c(&|o| matches!(o, Op::Mul(..))), c(&|o| matches!(o, Op::Leg(..))), c(&|o| matches!(o, Op::Lin(..))), c(&|o| matches!(o, Op::Mom(..)))] }
    pub fn momentum(&self, s: usize) -> &V4 { &self.k[s] }
    pub fn sets(&self) -> usize { self.k.len() }
}
fn prod(a: &M4, b: &M4) -> M4 { let mut o = [0.; 16]; for i in 0..4 { for m in 0..4 { let x = a[4 * i + m]; for j in 0..4 { o[4 * i + j] += x * b[4 * m + j]; } } } o }
fn add(o: &mut M4, x: &M4, c: f64) { for i in 0..16 { o[i] += c * x[i]; } }
/// e^h and e^{-h/2} over leg subsets: for the shifts of one field they are common.
pub struct Bend { g: Vec<M4>, e: Vec<M4> }
impl Bend { pub fn new(legs: &[(M4, V4)]) -> Bend { let ns = 1usize << legs.len(); let series = |f: f64| -> Vec<M4> { let mut o = vec![[0.; 16]; ns]; for i in 0..4 { o[0][5 * i] = 1.; } let mut last = o.clone(); for k in 1..=legs.len() { let mut p = vec![[0.; 16]; ns]; for s in 0..ns { for (i, l) in legs.iter().enumerate() { if s >> i & 1 == 1 { add(&mut p[s], &prod(&l.0, &last[s ^ 1 << i]), f / k as f64); } } add(&mut o[s], &p[s], 1.); } last = p; } o }; Bend { g: series(1.), e: series(-0.5) } } }
/// Shift of h under a change of coordinates c^a with momentum q in the leg field, the factor i taken out: [subset]. X = e^{-h/2} (L_c e^h) e^{-h/2}, dh = X - [h, [h, X]] / 24 + 7 [h, [h, [h, [h, X]]]] / 5760 - exact up to four legs, unchanged up to five inclusive.
pub fn shift(legs: &[(M4, V4)], k: &[V4], c: &V4, q: &V4) -> Vec<M4> { shift_by(&Bend::new(legs), legs, k, c, q, k.len() - 1) }
/// The same for the subsets of the mask, zeros for the others.
pub fn shift_by(b: &Bend, legs: &[(M4, V4)], k: &[V4], c: &V4, q: &V4, mask: usize) -> Vec<M4> {
    let ns = k.len(); let all = |f: &mut dyn FnMut(usize) -> M4| -> Vec<M4> { (0..ns).map(|s| if s & !mask == 0 { f(s) } else { [0.; 16] }).collect() }; let times = |a: &[M4], b: &[M4]| all(&mut |s| { let mut o = [0.; 16]; let mut u = s; loop { add(&mut o, &prod(&a[u], &b[s ^ u]), 1.); if u == 0 { break; } u = (u - 1) & s; } o });
    let lie = all(&mut |s| { let g = &b.g[s]; let cd: f64 = (0..4).map(|d| c[d] * k[s][d]).sum(); let v: V4 = std::array::from_fn(|a| (0..4).map(|b| g[4 * a + b] * c[b]).sum()); std::array::from_fn(|i| cd * g[i] + q[i / 4] * v[i % 4] + q[i % 4] * v[i / 4]) });
    let mut x = times(&times(&b.e, &lie), &b.e); let mut o = x.clone(); for (n, f) in [(2, -1. / 24.), (4, 7. / 5760.)] { if mask.count_ones() < n { break; } for _ in 0..2 { x = all(&mut |s| { let mut o = [0.; 16]; for (i, l) in legs.iter().enumerate() { if s >> i & 1 == 1 { let y = &x[s ^ 1 << i]; add(&mut o, &prod(&l.0, y), 1.); add(&mut o, &prod(y, &l.0), -1.); } } o }); } for (o, x) in o.iter_mut().zip(&x) { add(o, x, f); } } o
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::loops::{triples, Links, Spot};
    use fluct::hh::{diffs, dn};
    fn rnd(u: &mut u64) -> f64 { *u ^= *u << 13; *u ^= *u >> 7; *u ^= *u << 17; (*u % 2000001) as f64 / 1e6 - 1. }
    fn flat(u: &mut u64) -> M4 { let mut h = [0.; 16]; for i in 0..4 { for j in 0..=i { let v = rnd(u); h[4 * i + j] = v; h[4 * j + i] = v; } } let t = (h[0] + h[5] + h[10] + h[15]) / 4.; for i in 0..4 { h[5 * i] -= t; } h }
    fn dot(a: &M4, b: &M4) -> f64 { a.iter().zip(b).map(|(a, b)| a * b).sum() }
    fn trial() -> (Funcs, impl Fn(f64) -> [f64; 2]) { let m: Vec<f64> = vec![0.7, 5.]; let (c, d) = (Fit { end: 0.1, r: vec![0.3, -0.4] }, Fit { end: 0.8, r: vec![-0.5, 1.1] }); let f = |f: &Fit, z: f64| f.end + f.r[0] / (z + 0.7) + f.r[1] / (z + 5.); let scalar = Fit { end: c.end + d.end / 6., r: (0..2).map(|i| c.r[i] + d.r[i] / 6.).collect() }; (Funcs { w: -0.3, m, scalar, tensor: d.clone() }, move |z| [f(&c, z), f(&d, z)]) }
    /// Vertices with three and four h against fluct::geom::Parts - both without wave a and with it.
    #[test]
    fn older() {
        let (f, cd) = trial(); let jet = |z: f64| { let g = |h: f64| cd(z + h); let h = 0.02; let v: Vec<[f64; 2]> = (-3..=3).map(|i| g(i as f64 * h)).collect(); [0, 1].map(|k| { let x = |i: i32| v[(i + 3) as usize][k]; [x(0), (45. * (x(1) - x(-1)) - 9. * (x(2) - x(-2)) + x(3) - x(-3)) / (60. * h), 0.5 * (270. * (x(1) + x(-1)) - 27. * (x(2) + x(-2)) + 2. * (x(3) + x(-3)) - 490. * x(0)) / (180. * h * h), 0.] }) };
        let ln = Links::new(); let t = Tape::new(4); let x = Spot::new(0.8, 1.1, 0.9); let neg = |v: &V4| v.map(|x| -x); let mut d = vec![]; diffs(&jet, &[0.64, x.z, x.z1], &ln.one.list, &mut d); let (mut worst, mut top) = (0f64, 0f64); let mut w = Work::new(); let mut out = vec![];
        for [e, o, i] in triples() { let mut c = vec![0.; ln.one.len()]; ln.one.act(&[x.p, [0.; 4], neg(&x.k), x.l], &[x.ext[e], [0.; 16], x.out[o], x.inn[i]], &mut c, 1.); let need = dn(&c, f.w, 0., &d); let b = Back::new(&t, &f, &[(x.ext[e], x.p), (x.inn[i], x.l)]); let a = dot(&b.slope(3), &x.out[o]); let b = Back::new(&t, &f, &[(x.ext[e], x.p)]); b.apply(&mut w, &x.l, &x.inn, 1, &mut out); let v = dot(&out[1][i], &x.out[o]); worst = worst.max((a - need).abs()).max((v - need).abs()); top = top.max(need.abs()); }
        println!("three h: {worst:.1e} of {top:.2}"); assert!(worst < 2e-7 * top); (worst, top) = (0., 0.); let zs = { let y: V4 = std::array::from_fn(|i| x.p[i] - x.l[i]); y.iter().map(|x| x * x).sum::<f64>() }; diffs(&jet, &[0.64, x.z, 0., zs, x.z1], &ln.two.list, &mut d);
        for e in 0..6 { for i in 0..6 { let mut c = vec![0.; ln.two.len()]; ln.two.act(&[x.p, neg(&x.p), neg(&x.l), x.l], &[x.ext[e], x.ext[e], x.inn[i], x.inn[i]], &mut c, 1.); let need = dn(&c, f.w, 0., &d); let b = Back::new(&t, &f, &[(x.ext[e], x.p), (x.ext[e], neg(&x.p))]); b.apply(&mut w, &x.l, &x.inn, 3, &mut out); let v = dot(&out[3][i], &x.inn[i]); worst = worst.max((v - need).abs()); top = top.max(need.abs()); } }
        println!("four h: {worst:.1e} of {top:.2}"); assert!(worst < 2e-6 * top);
    }
    /// The action does not change under a volume-preserving change of coordinates: at each number of legs the sum "derivative with respect to h times shift of h" is zero.
    #[test]
    fn invariant() { let mut u = 88172645463325252u64; for (wl, c, d) in [(1., [0.; 2], [0.; 2]), (0., [0.3, 1.], [0.; 2]), (0., [0.; 2], [1., 0.]), (0., [0.; 2], [0., 1.])] { let f = Funcs { w: wl, m: vec![0.7], scalar: Fit { end: c[0] + d[0] / 6., r: vec![c[1] + d[1] / 6.] }, tensor: Fit { end: d[0], r: vec![d[1]] } };
        for n in 2..=5 { let t = Tape::new(n + 1); let mut legs: Vec<(M4, V4)> = (0..n).map(|_| (flat(&mut u), std::array::from_fn(|_| rnd(&mut u)))).collect(); let q: V4 = std::array::from_fn(|d| -legs.iter().map(|l| l.1[d]).sum::<f64>()); let mut c: V4 = std::array::from_fn(|_| rnd(&mut u)); let (cq, qq) = (0..4).fold((0., 0.), |a, i| (a.0 + c[i] * q[i], a.1 + q[i] * q[i])); for i in 0..4 { c[i] -= q[i] * cq / qq; } for l in &mut legs { for x in &mut l.0 { *x *= 0.7; } }
            let b = Back::new(&t, &f, &legs); let x = shift(&legs, &b.k, &c, &q); let full = (1 << n) - 1; let v: Vec<f64> = (0..=full).map(|s| dot(&b.slope(full ^ s), &x[s])).collect(); let (sum, size) = v.iter().fold((0., 0.), |a, v| (a.0 + v, a.1 + v.abs())); println!("w {wl}, {} legs: {sum:+.1e} of {size:.1e}", n + 1); assert!(sum.abs() < 1e-12 * size); } } }
    /// All pairs at once is the same as each pair separately; timing of both.
    #[test]
    fn together() { let mut u = 1234567u64; let (f, _) = trial(); let t = Tape::new(4); let mut w = Work::new(); let (mut x, mut y) = (vec![], vec![]); let (left, right): (Vec<M4>, Vec<M4>) = ((0..4).map(|_| flat(&mut u)).collect(), (0..6).map(|_| flat(&mut u)).collect()); let mut r4 = || -> V4 { std::array::from_fn(|_| rnd(&mut u)) }; let (p, q, l) = (r4(), r4(), r4()); let a: [M4; 6] = std::array::from_fn(|i| right[(i + 1) % 6]);
        let clock = std::time::Instant::now(); let list: Vec<(usize, usize)> = (0..24).map(|n| (n / 6, n % 6)).collect(); let all = Back::star(&t, &f, (&left, &p), (&right, &q), &list); all.apply(&mut w, &l, &a, 0, &mut x); let one = clock.elapsed(); let mut pairs = std::time::Duration::ZERO; for i in 0..4 { for j in 0..6 { let c = std::time::Instant::now(); let b = Back::new(&t, &f, &[(left[i], p), (right[j], q)]); b.apply(&mut w, &l, &a, 3, &mut y); pairs += c.elapsed(); for (s, r) in [(1 + i, 1), (5 + j, 2), (11 + 6 * i + j, 3)] { for m in 0..6 { for k in 0..16 { assert!((x[s][m][k] - y[r][m][k]).abs() < 1e-11 * (1. + y[r][m][k].abs())); } } } } } let few = [(3, 1), (0, 5), (2, 2)]; Back::star(&t, &f, (&left, &p), (&right, &q), &few).apply(&mut w, &l, &a, 0, &mut y); for (n, (i, j)) in few.iter().enumerate() { assert!(y[11 + n] == x[11 + 6 * i + j], "part of pairs"); } println!("together {one:?}, separately {pairs:?}"); }
    /// Wave a on input is the same as a leg: a vertex with n legs and a wave equals a vertex with n + 1 legs, for each leg subset.
    #[test]
    fn waves() { let mut u = 362436069u64; let (f, _) = trial(); let t = Tape::new(6); let mut w = Work::new(); let mut out = vec![];
        for n in 1..=4 { let legs: Vec<(M4, V4)> = (0..n).map(|_| (flat(&mut u), std::array::from_fn(|_| rnd(&mut u)))).collect(); let a: [M4; 6] = std::array::from_fn(|_| flat(&mut u)); let q: V4 = std::array::from_fn(|_| rnd(&mut u)); let b = Back::new(&t, &f, &legs); b.apply(&mut w, &q, &a, (1 << n) - 1, &mut out); let mut more = legs.clone(); more.push((a[3], q)); let m = Back::new(&t, &f, &more);
            for s in 0..1usize << n { let need = m.slope(s | 1 << n); let (e, top) = need.iter().zip(&out[s][3]).fold((0f64, 0f64), |x, (a, b)| (x.0.max((a - b).abs()), x.1.max(a.abs()))); assert!(e < 1e-12 * top, "{n} {s}: {e:.1e} of {top:.1e}"); } } }
    /// A common pass of two fields with different w, C and D and a calculation over the mask only give the same numbers as separately and with all legs.
    #[test]
    fn shared() { let mut u = 521288629u64; let (f, _) = trial(); let g = Funcs { w: 0.8, m: f.m.clone(), scalar: Fit { end: -0.2, r: vec![0.5, 0.1] }, tensor: Fit { end: 0.3, r: vec![0.2, -0.6] } }; let t = Tape::new(6); let mut w = Work::new(); let legs: Vec<(M4, V4)> = (0..4).map(|_| (flat(&mut u), std::array::from_fn(|_| rnd(&mut u)))).collect(); let a: [M4; 6] = std::array::from_fn(|_| flat(&mut u)); let q: V4 = std::array::from_fn(|_| rnd(&mut u)); let (b, c) = (Back::new(&t, &f, &legs), Back::new(&t, &g, &legs)); let d = b.with(&g); let (mut x, mut y) = (vec![], vec![]); b.apply(&mut w, &q, &a, 15, &mut x); c.apply(&mut w, &q, &a, 15, &mut y); let (mut m, mut n) = (vec![], vec![]);
        for mask in 0..16 { b.apply_to(&mut w, &q, &a, mask, &mut m, Some((&d, &mut n))); for s in 0..16 { for l in 0..6 { for (got, need) in [(&m[s][l], &x[s][l]), (&n[s][l], &y[s][l])] { let top = need.iter().fold(0f64, |a, b| a.max(b.abs())); for i in 0..16 { let need = if s & !mask == 0 { need[i] } else { 0. }; assert!((got[i] - need).abs() < 1e-12 * top, "mask {mask}, legs {s}: {} {need}", got[i]); } } } } } }
}
