//! Subset algebra: a field is a set of coefficients of products of plane waves, mask = which waves entered. Bits 1, 2 - background a = (eps/2) cos(p x), 4 and 8 - perturbations h (polarizations I and J).
//! Metric g = e^{aM} (1 + h) e^{aM}, h - in the orthonormal frame. The kernels int sqrt g Ric f(Delta) Ric and int sqrt g R f(Delta) R are computed separately over momentum chains.
//! Each derivative gives a factor i, so a field is either real or purely imaginary; the real factor is stored, the sign i*i = -1 is accounted for in the formulas.
use std::ops::{Add, AddAssign, Mul, Neg, Sub};

/// Four momentum points at once.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C, align(32))]
pub struct V(pub [f64; 4]);
pub const O: V = V([0.; 4]);
impl V { #[inline(always)] pub fn c(x: f64) -> V { V([x; 4]) } }
macro_rules! op { ($t:ident, $f:ident, $o:tt) => { impl $t for V { type Output = V; #[inline(always)] fn $f(self, b: V) -> V { V(std::array::from_fn(|i| self.0[i] $o b.0[i])) } } } }
op!(Add, add, +); op!(Sub, sub, -); op!(Mul, mul, *);
impl Mul<f64> for V { type Output = V; #[inline(always)] fn mul(self, b: f64) -> V { V(self.0.map(|x| x * b)) } }
impl Neg for V { type Output = V; #[inline(always)] fn neg(self) -> V { V(self.0.map(|x| -x)) } }
impl AddAssign for V { #[inline(always)] fn add_assign(&mut self, b: V) { for i in 0..4 { self.0[i] += b.0[i]; } } }

pub const SYM: [(usize, usize); 10] = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)];
/// Orthonormal basis of symmetric tensors.
pub fn b10(i: usize) -> [[f64; 4]; 4] { let (a, b) = SYM[i]; let mut m = [[0.; 4]; 4]; let v = if a == b { 1. } else { 0.5f64.sqrt() }; m[a][b] = v; m[b][a] = v; m }

/// Coefficient at one mask: ni x nj polarizations of N components each.
#[derive(Clone)]
pub struct T<const N: usize> { pub ni: usize, pub nj: usize, pub d: Vec<[V; N]> }
pub type F<const N: usize> = [Option<T<N>>; 16];
pub fn none<const N: usize>() -> F<N> { std::array::from_fn(|_| None) }
impl<const N: usize> T<N> {
    fn zero(ni: usize, nj: usize) -> Self { T { ni, nj, d: vec![[O; N]; ni * nj] } }
    #[inline(always)]
    pub fn at(&self, i: usize, j: usize) -> &[V; N] { &self.d[if self.ni == 1 { 0 } else { i * self.nj } + if self.nj == 1 { 0 } else { j }] }
}
/// Subset convolution: f(a, b, o) adds the pointwise product to o. need - which masks are needed in the answer.
#[inline(always)]
fn conv<const A: usize, const B: usize, const R: usize>(a: &F<A>, b: &F<B>, need: impl Fn(usize) -> bool, f: impl Fn(&[V; A], &[V; B], &mut [V; R])) -> F<R> {
    let mut o = none();
    for (ma, x) in a.iter().enumerate() { let Some(x) = x else { continue }; for (mb, y) in b.iter().enumerate() { let Some(y) = y else { continue };
        if ma & mb != 0 || !need(ma | mb) { continue; }
        let (ni, nj) = (x.ni.max(y.ni), x.nj.max(y.nj)); let z = o[ma | mb].get_or_insert_with(|| T::zero(ni, nj)); if z.ni < ni || z.nj < nj { *z = wide(z, ni, nj); }
        let (zi, zj) = (z.ni, z.nj); for i in 0..zi { for j in 0..zj { f(x.at(i, j), y.at(i, j), &mut z.d[i * zj + j]); } }
    } }
    o
}
fn wide<const N: usize>(a: &T<N>, ni: usize, nj: usize) -> T<N> { let (ni, nj) = (ni.max(a.ni), nj.max(a.nj)); T { ni, nj, d: (0..ni * nj).map(|e| *a.at(e / nj, e % nj)).collect() } }
#[inline(always)]
fn map<const A: usize, const R: usize>(a: &F<A>, f: impl Fn(usize, &[V; A], &mut [V; R])) -> F<R> { std::array::from_fn(|m| a[m].as_ref().map(|x| { let mut o = T::zero(x.ni, x.nj); for (x, y) in x.d.iter().zip(&mut o.d) { f(m, x, y); } o })) }
fn add<const N: usize>(o: &mut F<N>, c: f64, a: &F<N>) {
    for (o, a) in o.iter_mut().zip(a) { let Some(a) = a else { continue }; let z = o.get_or_insert_with(|| T::zero(a.ni, a.nj)); if z.ni < a.ni || z.nj < a.nj { *z = wide(z, a.ni, a.nj); }
        let (zi, zj) = (z.ni, z.nj); for i in 0..zi { for j in 0..zj { let (x, y) = (a.at(i, j), &mut z.d[i * zj + j]); for n in 0..N { y[n] += x[n] * c; } } } }
}
#[inline(always)]
fn mm(a: &[V; 16], b: &[V; 16], o: &mut [V; 16]) { for i in 0..4 { for l in 0..4 { for j in 0..4 { o[4 * i + j] += a[4 * i + l] * b[4 * l + j]; } } } }
fn one<const N: usize>(v: [V; N]) -> T<N> { T { ni: 1, nj: 1, d: vec![v] } }

/// Geometry: everything that does not depend on f. Imaginary fields: gam, lgd.
pub struct Geo { pub full: usize, pub k: [[V; 4]; 16], gi: F<16>, pub sg: F<1>, gam: F<64>, lgd: F<4>, pub ric: F<16>, pub r: F<1>, up: F<16>, pub sr: F<1> }
/// Standard perturbation: h_4 = B_I, h_8 = B_J.
pub fn pol(full: usize) -> F<16> {
    let mut h = none(); let b = |i: usize| -> [V; 16] { let m = b10(i); std::array::from_fn(|e| V::c(m[e / 4][e % 4])) };
    if full & 4 != 0 { h[4] = Some(T { ni: 10, nj: 1, d: (0..10).map(b).collect() }); } if full & 8 != 0 { h[8] = Some(T { ni: 1, nj: 10, d: (0..10).map(b).collect() }); } h
}
pub fn momenta(full: usize, leg: &[[V; 4]; 4]) -> [[V; 4]; 16] { std::array::from_fn(|m| std::array::from_fn(|a| (0..4).filter(|b| m & full & (1 << b) != 0).fold(O, |s, b| s + leg[b][a]))) }
impl Geo {
    /// sc - exponents M = diag(sc), sum zero; leg - momenta of the waves with bits 1, 2, 4, 8.
    pub fn new(full: usize, leg: &[[V; 4]; 4], sc: &[f64; 4], h: &F<16>) -> Geo {
        let k = momenta(full, leg); let ok = |m: usize| m & full == m;
        let ex = |c: f64| -> F<16> { let mut o = none(); for m in 0..4usize { if !ok(m) { continue; } let n = m.count_ones() as i32; o[m] = Some(one(std::array::from_fn(|e| if e % 5 == 0 { V::c((0.25 * c * sc[e / 5]).powi(n)) } else { O }))); } o };
        let id = { let mut o = none(); o[0] = Some(one(std::array::from_fn(|e| V::c(if e % 5 == 0 { 1. } else { 0. })))); o };
        let mat = |a: &F<16>, b: &F<16>| conv(a, b, ok, mm); let tr = |a: &F<16>| -> F<1> { map(a, |_, x, o| o[0] = x[0] + x[5] + x[10] + x[15]) };
        let hh = mat(h, h); let (e1, em) = (ex(1.), ex(-1.));
        let mut a = id.clone(); add(&mut a, 1., h); let g = mat(&mat(&e1, &a), &e1);
        let mut a = id; add(&mut a, -1., h); add(&mut a, 1., &hh); let gi = mat(&mat(&em, &a), &em);
        let (t, thh) = (tr(h), tr(&hh)); let ss = |a: &F<1>, b: &F<1>| conv(a, b, ok, |x: &[V; 1], y: &[V; 1], o: &mut [V; 1]| o[0] += x[0] * y[0]);
        let mut sg: F<1> = none(); sg[0] = Some(one([V::c(1.)])); add(&mut sg, 0.5, &t); add(&mut sg, 0.125, &ss(&t, &t)); add(&mut sg, -0.25, &thh);
        let mut lg: F<1> = none(); add(&mut lg, 0.5, &t); add(&mut lg, -0.25, &thh);
        // G1[m, n, s] = (d_m g_ns + d_n g_ms - d_s g_mn)/2
        let mut g1: F<64> = map(&g, |m, x, o| { let k = &k[m]; for a in 0..4 { for b in 0..4 { for s in 0..4 { o[16 * a + 4 * b + s] = (k[a] * x[4 * b + s] + k[b] * x[4 * a + s] - k[s] * x[4 * a + b]) * 0.5; } } } }); g1[0] = None;
        let gam: F<64> = conv(&g1, &gi, ok, |x: &[V; 64], y: &[V; 16], o: &mut [V; 64]| for l in 0..4 { for mn in 0..16 { for s in 0..4 { o[16 * l + mn] += x[4 * mn + s] * y[4 * s + l]; } } });      // Gam[l, m, n]
        let dl: F<4> = map(&lg, |m, x, o| for a in 0..4 { o[a] = k[m][a] * x[0]; });
        let mut ric: F<16> = map(&gam, |m, x, o| for e in 0..16 { o[e] = -(k[m][0] * x[e] + k[m][1] * x[16 + e] + k[m][2] * x[32 + e] + k[m][3] * x[48 + e]); });
        add(&mut ric, 1., &map(&lg, |m, x: &[V; 1], o: &mut [V; 16]| for e in 0..16 { o[e] = k[m][e / 4] * k[m][e % 4] * x[0]; }));
        add(&mut ric, -1., &conv(&gam, &dl, ok, |x: &[V; 64], y: &[V; 4], o: &mut [V; 16]| for l in 0..4 { for e in 0..16 { o[e] += x[16 * l + e] * y[l]; } }));
        add(&mut ric, 1., &conv(&gam, &gam, ok, |x: &[V; 64], y: &[V; 64], o: &mut [V; 16]| for m in 0..4 { for n in 0..4 { let mut s = O; for l in 0..4 { for r in 0..4 { s += x[16 * l + 4 * n + r] * y[16 * r + 4 * l + m]; } } o[4 * m + n] += s; } }));
        let ric: F<16> = map(&ric, |_, x, o| for e in 0..16 { o[e] = (x[e] + x[4 * (e % 4) + e / 4]) * 0.5; });
        let r: F<1> = conv(&gi, &ric, ok, |x: &[V; 16], y: &[V; 16], o: &mut [V; 1]| for e in 0..16 { o[0] += x[e] * y[e]; });
        let sgi: F<16> = conv(&sg, &gi, ok, |x: &[V; 1], y: &[V; 16], o: &mut [V; 16]| for e in 0..16 { o[e] += x[0] * y[e]; });
        let up = mat(&mat(&sgi, &ric), &gi); let sr = ss(&sg, &r);          // all matrices are symmetric, no transposition needed
        let lgd: F<4> = map(&gam, |_, x, o| for m in 0..4 { o[m] = x[m] + x[16 + 4 + m] + x[32 + 8 + m] + x[48 + 12 + m]; });
        Geo { full, k, gi, sg, gam, lgd, ric, r, up, sr }
    }
    /// (Delta T) on masks strictly larger than m0, for T only in mask m0.
    fn lap_t(&self, m0: usize, t: &T<16>) -> F<16> {
        let (full, k) = (self.full, &self.k); let ok = |m: usize| m & full == m && m != full; let up = |m: usize| ok(m) && m != m0;
        let mut x = none(); x[m0] = Some(t.clone());
        // N[a, m, n] = nab_a T_mn
        let mut n: F<64> = conv(&self.gam, &x, ok, |g: &[V; 64], t: &[V; 16], o: &mut [V; 64]| for a in 0..4 { for m in 0..4 { let mut s = [O; 4]; for c in 0..4 { let w = g[16 * c + 4 * a + m]; for n in 0..4 { s[n] += w * t[4 * c + n]; } } for n in 0..4 { o[16 * a + 4 * m + n] = o[16 * a + 4 * m + n] - s[n]; o[16 * a + 4 * n + m] = o[16 * a + 4 * n + m] - s[n]; } } });
        add(&mut n, 1., &map(&x, |m, x: &[V; 16], o: &mut [V; 64]| for a in 0..4 { for e in 0..16 { o[16 * a + e] = k[m][a] * x[e]; } }));
        let nu: F<64> = conv(&self.gi, &n, ok, |g: &[V; 16], x: &[V; 64], o: &mut [V; 64]| for b in 0..4 { for a in 0..4 { let w = g[4 * b + a]; for e in 0..16 { o[16 * b + e] += w * x[16 * a + e]; } } });
        let mut o: F<16> = map(&nu, |m, x, o| for b in 0..4 { for e in 0..16 { o[e] += k[m][b] * x[16 * b + e]; } }); o[m0] = None;
        add(&mut o, 1., &conv(&self.lgd, &nu, up, |l: &[V; 4], x: &[V; 64], o: &mut [V; 16]| for b in 0..4 { for e in 0..16 { o[e] += l[b] * x[16 * b + e]; } }));
        add(&mut o, -1., &conv(&self.gam, &nu, up, |g: &[V; 64], x: &[V; 64], o: &mut [V; 16]| for m in 0..4 { let mut s = [O; 4]; for c in 0..4 { for b in 0..4 { let w = g[16 * c + 4 * b + m]; for n in 0..4 { s[n] += w * x[16 * b + 4 * c + n]; } } } for n in 0..4 { o[4 * m + n] += s[n]; o[4 * n + m] += s[n]; } }));
        o
    }
    fn lap_s(&self, m0: usize, t: &T<1>) -> F<1> {
        let (full, k) = (self.full, &self.k); let ok = |m: usize| m & full == m && m != full; let up = |m: usize| ok(m) && m != m0;
        let mut x: F<4> = none(); x[m0] = Some(T { ni: t.ni, nj: t.nj, d: t.d.iter().map(|t| k[m0].map(|k| k * t[0])).collect() });
        let nu: F<4> = conv(&self.gi, &x, ok, |g: &[V; 16], x: &[V; 4], o: &mut [V; 4]| for b in 0..4 { for a in 0..4 { o[b] += g[4 * b + a] * x[a]; } });
        let mut o: F<1> = map(&nu, |m, x, o| for b in 0..4 { o[0] += k[m][b] * x[b]; }); o[m0] = None;
        add(&mut o, 1., &conv(&self.lgd, &nu, up, |l: &[V; 4], x: &[V; 4], o: &mut [V; 1]| for b in 0..4 { o[0] += l[b] * x[b]; })); o
    }
    /// All chains a < b < c: on each, sink gets the masks (0 - no link) and the matrix [J][I], which has to be multiplied by the divided difference of f over the squares of the momenta of these masks.
    pub fn chains(&self, mut sink: impl FnMut(bool, [usize; 3], &[V; 100])) {
        fn dot<const N: usize>(a: &F<N>, x: &T<N>, m: usize) -> Option<[V; 100]> { let a = a[m].as_ref()?; let mut o = [O; 100]; if a.ni == 1 && x.ni == 1 || a.nj == 1 && x.nj == 1 { return None; }
            for i in 0..10 { for j in 0..10 { let (p, q) = (a.at(i, j), x.at(i, j)); let mut s = O; for e in 0..N { s += p[e] * q[e]; } o[10 * j + i] = s; } } Some(o) }
        let f = self.full;
        for a in 1..f { if a & f != a { continue; }
            if let Some(x) = &self.ric[a] {
                if let Some(o) = dot(&self.up, x, f ^ a) { sink(true, [a, 0, 0], &o); }
                for (b, y) in self.lap_t(a, x).iter().enumerate() { let Some(y) = y else { continue }; if let Some(o) = dot(&self.up, y, f ^ b) { sink(true, [a, b, 0], &o); }
                    if (b + 1..f).any(|c| c & f == c && c & b == b) { for (c, z) in self.lap_t(b, y).iter().enumerate() { let Some(z) = z else { continue }; if let Some(o) = dot(&self.up, z, f ^ c) { sink(true, [a, b, c], &o); } } } }
            }
            if let Some(x) = &self.r[a] {
                if let Some(o) = dot(&self.sr, x, f ^ a) { sink(false, [a, 0, 0], &o); }
                for (b, y) in self.lap_s(a, x).iter().enumerate() { let Some(y) = y else { continue }; if let Some(o) = dot(&self.sr, y, f ^ b) { sink(false, [a, b, 0], &o); }
                    if (b + 1..f).any(|c| c & f == c && c & b == b) { for (c, z) in self.lap_s(b, y).iter().enumerate() { let Some(z) = z else { continue }; if let Some(o) = dot(&self.sr, z, f ^ c) { sink(false, [a, b, c], &o); } } } }
            }
        }
    }
    /// Hessians of int sqrt g and int sqrt g R (full mask), [J][I].
    pub fn vol(&self) -> [[V; 100]; 2] { [&self.sg, &self.sr].map(|a| a[self.full].as_ref().map_or([O; 100], |t| std::array::from_fn(|e| t.at(e % 10, e / 10)[0]))) }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn v4(a: [f64; 4]) -> [V; 4] { a.map(V::c) }
    fn sq(k: &[V; 4]) -> f64 { k.iter().map(|x| x.0[0] * x.0[0]).sum() }
    const SC: [[f64; 4]; 3] = [[0., 1., -1., 0.], [-3., 1., 1., 1.], [0.7, -1.9, 0.4, 0.8]];
    /// Hessian of int sqrt g Ric f Ric and int sqrt g R f R with f = 1/(z + 2): f[x, y] = -1/((x+2)(y+2)) and so on; the third is the sum of the moduli of the terms.
    fn total(g: &Geo) -> [[f64; 100]; 3] { let mut o = [[0.; 100]; 3]; g.chains(|t, c, x| { let mut f = -1.; for m in c { if m != 0 { f *= -1. / (sq(&g.k[m]) + 2.); } } for e in 0..100 { let y = f * x[e].0[0]; o[!t as usize][e] += y; o[2][e] += y.abs(); } }); o }
    /// The perturbation h_J = L_xi g (xi - plane wave on leg 8) must give zero: the action is invariant. Checks all chains at any momenta.
    #[test]
    fn diffeomorphisms() {
        for sc in SC { for full in [12usize, 13, 15] {
            let (p, r, q) = ([0.7, 0.2, -0.4, 0.1], if full == 15 { [-0.3, 0.5, 0.2, 0.6] } else { [0.; 4] }, [0.9, -0.6, 0.35, 0.8]); let e: [f64; 4] = std::array::from_fn(|a| -(q[a] + if full & 1 != 0 { p[a] } else { 0. } + r[a])); let leg = [v4(p), v4(r), v4(q), v4(e)];
            let bg = full & 7; let h4 = pol(4); let ok = |m: usize| m & full == m;
            let ex = |c: f64| -> F<16> { let mut o = none(); for m in 0..4usize { if !ok(m) { continue; } o[m] = Some(one(std::array::from_fn(|e| if e % 5 == 0 { V::c((0.25 * c * sc[e / 5]).powi(m.count_ones() as i32)) } else { O }))); } o };
            let mut a = none(); a[0] = Some(one(std::array::from_fn(|e| V::c(if e % 5 == 0 { 1. } else { 0. })))); add(&mut a, 1., &h4); let g = conv(&conv(&ex(1.), &a, ok, mm), &ex(1.), ok, mm);
            // L_xi g_mn = xi^l d_l g_mn + g_ln d_m xi^l + g_ml d_n xi^l, ten vectors xi; the common factor i is omitted
            let k = momenta(full, &leg); let mut dg: F<16> = none();
            for m in 0..8 { if m & bg != m { continue; } let Some(x) = &g[m] else { continue }; let mut t = T::zero(x.ni, 10); for i in 0..x.ni { for j in 0..10 { let c: [f64; 4] = std::array::from_fn(|a| ((3 * j + 7 * a) as f64 + 0.5).sin()); let x = x.at(i, 0); let y = &mut t.d[i * 10 + j]; for a in 0..4 { for b in 0..4 { for l in 0..4 { y[4 * a + b] += (k[m][l] * x[4 * a + b] + x[4 * l + b] * k[8][a] + x[4 * a + l] * k[8][b]) * c[l]; } } } } } dg[8 | m] = Some(t); }
            let mut h = conv(&conv(&ex(-1.), &dg, ok, mm), &ex(-1.), ok, mm); add(&mut h, 1., &h4); let g = Geo::new(full, &leg, &sc, &h);
            for v in g.vol() { assert!(v.iter().all(|x| x.0[0].abs() < 1e-13), "{full}: {:e}", v.iter().map(|x| x.0[0].abs()).fold(0., f64::max)); }
            // leg 8 carries both the metric and the vector: h with mask 8|m enters all places at once
            let [t, s, n] = total(&g); let top = n.iter().copied().fold(0., f64::max); assert!(top > 0.01 || full == 12); for e in 0..100 { assert!(t[e].abs() < 1e-13 * (1. + top) && s[e].abs() < 1e-13 * (1. + top), "{sc:?} {full}: T {:e}, S {:e} at {top:e}", t[e], s[e]); }
        } }
    }
    /// At p = 0 the background is a constant deformation, the space is flat: the Hessian is obtained from the flat one by the replacement q_a -> q_a e^{-a s_a}; kernels of order 1 and 2 are its derivatives with respect to a.
    #[test]
    fn constant_background() {
        let q = [0.9, -0.6, 0.35, 0.8]; for sc in SC {
            let flat = |a: f64| -> [[f64; 100]; 4] { let k: [f64; 4] = std::array::from_fn(|i| q[i] * (-a * sc[i]).exp()); let k2: f64 = k.iter().map(|x| x * x).sum(); let f = 1. / (k2 + 2.); let b: [[[f64; 4]; 4]; 10] = std::array::from_fn(b10);
                let tr = |h: &[[f64; 4]; 4]| (0..4).map(|i| h[i][i]).sum::<f64>(); let kh = |h: &[[f64; 4]; 4]| -> [f64; 4] { std::array::from_fn(|i| (0..4).map(|j| h[i][j] * k[j]).sum()) };
                let ric = |h: &[[f64; 4]; 4]| -> [[f64; 4]; 4] { let (y, t) = (kh(h), tr(h)); std::array::from_fn(|i| std::array::from_fn(|j| 0.5 * (k2 * h[i][j] + k[i] * k[j] * t - k[i] * y[j] - k[j] * y[i]))) }; let r1 = |h: &[[f64; 4]; 4]| { let y = kh(h); k2 * tr(h) - (0..4).map(|i| y[i] * k[i]).sum::<f64>() };
                let mut o = [[0.; 100]; 4]; for j in 0..10 { for i in 0..10 { let (x, y) = (&b[i], &b[j]); let e = 10 * j + i; let hh: f64 = (0..16).map(|e| x[e / 4][e % 4] * y[e / 4][e % 4]).sum(); let (u, v) = (kh(x), kh(y)); let uv: f64 = (0..4).map(|a| u[a] * v[a]).sum(); let (ku, kv) = ((0..4).map(|a| u[a] * k[a]).sum::<f64>(), (0..4).map(|a| v[a] * k[a]).sum::<f64>()); let (s, t) = (tr(x), tr(y)); let (p, r) = (ric(x), ric(y));
                    o[0][e] = 2. * f * (0..16).map(|e| p[e / 4][e % 4] * r[e / 4][e % 4]).sum::<f64>(); o[1][e] = 2. * f * r1(x) * r1(y); o[2][e] = 0.25 * s * t - 0.5 * hh; o[3][e] = -0.5 * k2 * hh + uv - 0.5 * (s * kv + t * ku) + 0.5 * k2 * s * t; } } o };
            let run = |full: usize| { let z = [O; 4]; let g = Geo::new(full, &[z, z, v4(q), v4(q.map(|x| -x))], &sc, &pol(full)); let [t, s, _] = total(&g); let v = g.vol(); [t, s, v[0].map(|x| x.0[0]), v[1].map(|x| x.0[0])] };
            let h = 0.01; let y: Vec<_> = (-3..=3).map(|n| flat(n as f64 * h)).collect(); let (a, b, c) = (run(12), run(13), run(15));
            for w in 0..4 { for e in 0..100 { let g = |i: usize| y[i][w][e]; let d1 = (45. * (g(4) - g(2)) - 9. * (g(5) - g(1)) + g(6) - g(0)) / (60. * h); let d2 = (270. * (g(4) + g(2)) - 27. * (g(5) + g(1)) + 2. * (g(6) + g(0)) - 490. * g(3)) / (180. * h * h);
                assert!((a[w][e] - g(3)).abs() < 1e-12, "{w}"); assert!((b[w][e] - 0.25 * d1).abs() < 1e-8, "{w}: {} against {}", b[w][e], 0.25 * d1); assert!((c[w][e] - 0.0625 * d2).abs() < 1e-7, "{w}: {} against {}", c[w][e], 0.0625 * d2); } }
        }
    }
}
