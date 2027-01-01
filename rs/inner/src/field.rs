//! Matter fields in the background H, g = e^H: vertices field - field - several H and forward scattering. Regulators and vector gauge - from the flat background, as in fluct::matter.
use gamma2::geo::{mm, M4, V4};
use higgs::reg::Reg;
use loops::four::F4;
/// Momentum at four points at once.
pub type K4 = [F4; 4];
const O: F4 = F4::ZERO;
pub type Leg<'a> = (&'a M4, V4);
pub const ID: M4 = [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1.];
#[inline(always)]
pub fn dot(a: &V4, b: &V4) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] }
#[inline(always)]
pub fn plus(a: &V4, b: &V4) -> V4 { [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]] }
/// Coefficient of the product of legs mask in e^{-H}: sum over permutations divided by n!, and the sign.
pub fn power(l: &[Leg], mask: usize) -> M4 {
    fn go(l: &[Leg], left: usize, p: &M4, o: &mut M4) { if left == 0 { for i in 0..16 { o[i] += p[i]; } return; } for i in 0..l.len() { if left >> i & 1 == 1 { go(l, left ^ (1 << i), &mm(p, l[i].0), o); } } }
    let mut o = [0.; 16]; go(l, mask, &ID, &mut o); let n = mask.count_ones(); let f = (-1f64).powi(n as i32) / [1., 1., 2., 6., 24.][n as usize]; o.map(|x| x * f)
}
/// Propagation and its rate: multiplier g, rate without field eta and with it. cut - by what factor the regulator is changed together with the rate (1 - as is).
#[derive(Clone, Copy)]
pub struct Line { pub g: f64, pub v: [f64; 2] }
pub trait Field: Sync {
    /// Index in the content fluct::matter::MIX.
    const F: usize; type El: Copy + Send; type Co: Clone + Send + Sync; const ONE: Self::El; const ZERO: Self::El;
    /// El at four points at once.
    type Wide: Copy; const NIL: Self::Wide;
    /// A vertex with swapped momenta is the transposed one: a chain read from the end equals the chain with reversed leg momenta.
    const MIRROR: bool;
    fn line(a: Reg, cut: f64, y: f64) -> Line;
    /// Vertex with legs l: a function of the incoming momentum k and the outgoing one.
    fn co(l: &[Leg]) -> Self::Co;
    fn vert(c: &Self::Co, k: &V4, out: &V4) -> Self::El;
    /// o += v x.
    fn acc(v: &Self::El, x: &Self::El, o: &mut Self::El);
    /// -G(k) y.
    fn pass(k: &V4, g: f64, y: &Self::El) -> Self::El;
    /// The same for four points.
    fn vert4(c: &Self::Co, k: &K4, out: &K4) -> Self::Wide;
    fn acc4(v: &Self::Wide, x: &Self::Wide, o: &mut Self::Wide);
    fn pass4(k: &K4, g: F4, y: &Self::Wide) -> Self::Wide;
    /// Trace with the line of momentum q (multiplier g separately), statistics and a half for real fields inside: contribution to 2 W.
    fn close(t: &Self::Wide, q: &K4) -> F4;
    /// close of the product v x.
    #[inline(always)]
    fn trace(v: &Self::Wide, x: &Self::Wide, q: &K4) -> F4 { let mut y = Self::NIL; Self::acc4(v, x, &mut y); Self::close(&y, q) }
    /// Trace of the product of transposed a with b; only with MIRROR.
    fn meet(a: &Self::Wide, b: &Self::Wide) -> F4;
    /// Ratio to the kinetic term at q = e along axis 3.
    fn ratio(t: &Self::El, e: f64) -> f64;
    /// The same for any direction q for the trace with q: coefficient at 1.
    fn full(l: &[Leg]) -> Vec<Self::Co> { (0..1usize << l.len()).map(|m| { let s: Vec<Leg> = (0..l.len()).filter(|i| m >> i & 1 == 1).map(|i| l[i]).collect(); Self::co(&s) }).collect() }
}
fn bose(a: Reg, cut: f64, y: f64) -> Line { let [p, _, rd] = a.at(y); let r = cut * (p - y); let p = y + r; Line { g: 1. / p, v: [-cut * rd / (p * p), r / (p * p)] } }
pub struct Scalar;
impl Field for Scalar {
    const F: usize = 0; type El = f64; type Co = M4; const ONE: f64 = 1.; const ZERO: f64 = 0.; type Wide = F4; const NIL: F4 = O; const MIRROR: bool = true;
    fn line(a: Reg, cut: f64, y: f64) -> Line { bose(a, cut, y) }
    fn co(l: &[Leg]) -> M4 { power(l, (1 << l.len()) - 1) }
    #[inline(always)]
    fn vert(c: &M4, k: &V4, out: &V4) -> f64 { let mut s = 0.; for i in 0..4 { for j in 0..4 { s += out[i] * c[4 * i + j] * k[j]; } } s }
    #[inline(always)]
    fn acc(v: &f64, x: &f64, o: &mut f64) { *o += v * x; }
    #[inline(always)]
    fn pass(_: &V4, g: f64, y: &f64) -> f64 { -g * y }
    #[inline(always)]
    fn vert4(c: &M4, k: &K4, out: &K4) -> F4 { let mut s = O; for i in 0..4 { let mut r = k[0] * c[4 * i]; for j in 1..4 { r = k[j].madd(F4::all(c[4 * i + j]), r); } s = out[i].madd(r, s); } s }
    #[inline(always)]
    fn acc4(v: &F4, x: &F4, o: &mut F4) { *o = v.madd(*x, *o); }
    #[inline(always)]
    fn pass4(_: &K4, g: F4, y: &F4) -> F4 { -(g * *y) }
    #[inline(always)]
    fn close(t: &F4, _: &K4) -> F4 { *t }
    #[inline(always)]
    fn meet(a: &F4, b: &F4) -> F4 { *a * *b }
    fn ratio(t: &f64, e: f64) -> f64 { t / (e * e) }
}
/// Quaternion: gamma v from one chirality to the other - q(v), back - the conjugate.
type Q = [f64; 4];
#[inline(always)]
fn qm(a: &Q, b: &Q) -> Q { [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]] }
#[inline(always)]
fn qm4(a: &K4, b: &K4) -> K4 { [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]] }
#[inline(always)]
fn conj(a: &Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
/// Weyl; the factors i at the vertices and propagations cancel. One block is enough: the part odd under reflection drops out in the sum over modes.
pub struct Weyl;
impl Field for Weyl {
    const F: usize = 1; type El = Q; type Co = [V4; 5]; const ONE: Q = [1., 0., 0., 0.]; const ZERO: Q = [0.; 4]; type Wide = K4; const NIL: K4 = [O; 4]; const MIRROR: bool = false;
    fn line(a: Reg, cut: f64, y: f64) -> Line { let [p, _, rd] = a.at(y); let s0 = (p / y).sqrt(); let s = 1. + cut * (s0 - 1.); Line { g: 1. / (y * s), v: [-cut * 0.5 * rd / (y * s0) / (y * s * s), (s - 1.) / (y * s * s)] } }
    /// The vertex is linear in k: value at k = 0 and at four unit ones.
    fn co(l: &[Leg]) -> [V4; 5] { if l.is_empty() { return [[0.; 4]; 5]; } let at = |k: V4| psicurv::direct::vertex(l, &k)[0]; let o = at([0.; 4]); std::array::from_fn(|i| if i == 0 { o } else { let v = at(std::array::from_fn(|j| (j == i - 1) as u8 as f64)); std::array::from_fn(|j| v[j] - o[j]) }) }
    #[inline(always)]
    fn vert(c: &[V4; 5], k: &V4, _: &V4) -> Q { std::array::from_fn(|j| c[0][j] + k[0] * c[1][j] + k[1] * c[2][j] + k[2] * c[3][j] + k[3] * c[4][j]) }
    #[inline(always)]
    fn acc(v: &Q, x: &Q, o: &mut Q) { let y = qm(v, x); for i in 0..4 { o[i] += y[i]; } }
    #[inline(always)]
    fn pass(k: &V4, g: f64, y: &Q) -> Q { qm(&conj(k), y).map(|x| -g * x) }
    #[inline(always)]
    fn vert4(c: &[V4; 5], k: &K4, _: &K4) -> K4 { std::array::from_fn(|j| { let mut s = F4::all(c[0][j]); for i in 0..4 { s = k[i].madd(F4::all(c[1 + i][j]), s); } s }) }
    #[inline(always)]
    fn acc4(v: &K4, x: &K4, o: &mut K4) { let y = qm4(v, x); for i in 0..4 { o[i] += y[i]; } }
    #[inline(always)]
    fn pass4(k: &K4, g: F4, y: &K4) -> K4 { qm4(&[k[0], -k[1], -k[2], -k[3]], y).map(|x| -(g * x)) }
    /// 2 W = -2 Tr ln, the trace of two components is twice the real part.
    #[inline(always)]
    fn close(t: &K4, q: &K4) -> F4 { (t[0] * q[0] + t[1] * q[1] + t[2] * q[2] + t[3] * q[3]) * -4. }
    fn meet(_: &K4, _: &K4) -> F4 { unreachable!() }
    fn ratio(t: &Q, e: f64) -> f64 { t[3] / e }
}
/// Vector: F F / 4 with flat gauge; ghosts do not depend on h. The momentum component along axis 1 at all points (loops::Ball, Spot) is zero, the vertex does not read it.
pub struct Vector;
impl Field for Vector {
    const F: usize = 2; type El = M4; type Co = Vec<M4>; const ONE: M4 = ID; const ZERO: M4 = [0.; 16]; type Wide = [F4; 16]; const NIL: [F4; 16] = [O; 16]; const MIRROR: bool = true;
    fn line(a: Reg, cut: f64, y: f64) -> Line { bose(a, cut, y) }
    /// [a c][rho sigma]: out_a k_c [G1_ac G2_rs - G1_rc G2_as] over partitions of the legs into two sets.
    fn co(l: &[Leg]) -> Vec<M4> {
        let all = (1usize << l.len()) - 1; let mut o = vec![[0.; 16]; 16]; if all == 0 { return o; }
        for s in 0..=all { let (x, y) = (power(l, s), power(l, all ^ s)); for a in 0..4 { for c in 0..4 { for r in 0..4 { for t in 0..4 { o[4 * a + c][4 * r + t] += x[4 * a + c] * y[4 * r + t] - x[4 * r + c] * y[4 * a + t]; } } } } } o
    }
    #[inline(always)]
    fn vert(c: &Vec<M4>, k: &V4, out: &V4) -> M4 { let mut o = [0.; 16]; for a in [0, 2, 3] { for b in [0, 2, 3] { let x = out[a] * k[b]; for (o, c) in o.iter_mut().zip(&c[4 * a + b]) { *o += x * c; } } } o }
    #[inline(always)]
    fn acc(v: &M4, x: &M4, o: &mut M4) { for i in 0..4 { for j in 0..4 { let c = v[4 * i + j]; for k in 0..4 { o[4 * i + k] += c * x[4 * j + k]; } } } }
    #[inline(always)]
    fn pass(_: &V4, g: f64, y: &M4) -> M4 { y.map(|x| -g * x) }
    #[inline(always)]
    fn vert4(c: &Vec<M4>, k: &K4, out: &K4) -> [F4; 16] { let mut o = [O; 16]; for a in [0, 2, 3] { for b in [0, 2, 3] { let x = out[a] * k[b]; let c = &c[4 * a + b]; for i in 0..16 { o[i] = x.madd(F4::all(c[i]), o[i]); } } } o }
    #[inline(always)]
    fn acc4(v: &[F4; 16], x: &[F4; 16], o: &mut [F4; 16]) { for i in 0..4 { for k in 0..4 { let mut s = o[4 * i + k]; for j in 0..4 { s = v[4 * i + j].madd(x[4 * j + k], s); } o[4 * i + k] = s; } } }
    #[inline(always)]
    fn pass4(_: &K4, g: F4, y: &[F4; 16]) -> [F4; 16] { y.map(|x| -(g * x)) }
    #[inline(always)]
    fn trace(v: &[F4; 16], x: &[F4; 16], _: &K4) -> F4 { let mut s = O; for i in 0..4 { for j in 0..4 { s = v[4 * i + j].madd(x[4 * j + i], s); } } s }
    #[inline(always)]
    fn close(t: &[F4; 16], _: &K4) -> F4 { t[0] + t[5] + t[10] + t[15] }
    #[inline(always)]
    fn meet(a: &[F4; 16], b: &[F4; 16]) -> F4 { let mut s = a[0] * b[0]; for i in 1..16 { s = a[i].madd(b[i], s); } s }
    fn ratio(t: &M4, e: f64) -> f64 { (t[0] + t[5] + t[10]) / (3. * e * e) }
}
/// Forward scattering with all legs: sum over ordered partitions with alternating signs (V - V G V + ...). k, g - momentum and propagation after absorbing each subset of legs; skip - subsets after which the line must not be cut (one-particle reducible pieces).
#[inline]
pub fn forward<T: Field>(c: &[&T::Co], k: &[V4], g: &[f64], skip: usize) -> T::El {
    let n = c.len(); let mut x = [T::ZERO; 16]; x[0] = T::ONE; let mut y = T::ZERO;
    for s in 1..n { if skip >> s & 1 == 1 { continue; } y = T::ZERO; let mut b = s; while b != 0 { let r = s ^ b; if skip >> r & 1 == 0 { let v = T::vert(c[b], &k[r], &k[s]); T::acc(&v, &x[r], &mut y); } b = (b - 1) & s; } if s + 1 < n { x[s] = T::pass(&k[s], g[s], &y); } } y
}
