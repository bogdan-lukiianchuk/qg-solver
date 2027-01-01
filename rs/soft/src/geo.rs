//! Geometry of the metric g = 1 + e1 h1 + e2 h2 + e3 h3 + e4 h4 on plane waves, e_i^2 = 0. A field is 16 components by subsets of "legs" (bit mask S),
//! component S carries momentum k[S] = sum of the momenta of the legs. Everything is exact in e, so the coefficient of e1 e2 e3 e4 in the action is the vertex.
//! Derivatives are written in "hats": d = i k, connection Gamma = i G^, curvature is real.
pub type M4 = [f64; 16];
pub type V4 = [f64; 4];
pub const ID: M4 = [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1.];
/// Components of a symmetric tensor h_mn with lower indices.
pub const SY: [(usize, usize); 10] = [(0, 0), (1, 1), (2, 2), (3, 3), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
pub fn basis(i: usize) -> M4 {
    let (p, q) = SY[i];
    let mut m = [0.; 16];
    let v = if p == q { 1. } else { 0.5f64.sqrt() };
    m[4 * p + q] = v;
    m[4 * q + p] = v;
    m
}
#[inline(always)]
pub fn mm(a: &M4, b: &M4) -> M4 {
    let mut o = [0.; 16];
    for i in 0..4 { for k in 0..4 { let x = a[4 * i + k]; for j in 0..4 { o[4 * i + j] += x * b[4 * k + j]; } } }
    o
}
#[inline(always)]
pub fn dot<const N: usize>(a: &[f64; N], b: &[f64; N]) -> f64 { let mut s = 0.; for i in 0..N { s += a[i] * b[i]; } s }
#[inline(always)]
pub fn acc<const N: usize>(o: &mut [f64; N], k: f64, a: &[f64; N]) { for i in 0..N { o[i] += k * a[i]; } }
pub fn tp(a: &M4) -> M4 { let mut o = [0.; 16]; for i in 0..4 { for j in 0..4 { o[4 * j + i] = a[4 * i + j]; } } o }
/// All subsets A of the set s, from s to the empty one.
pub fn subs(s: usize) -> impl Iterator<Item = usize> { let mut a = Some(s); std::iter::from_fn(move || { let r = a?; a = if r == 0 { None } else { Some((r - 1) & s) }; Some(r) }) }

/// Mixed curvature for cubes: R, S^a_b and Weyl W^{ab}_{cd} on pairs a<b, c<d.
#[derive(Clone, Copy)]
pub struct Mix { pub r: f64, pub s: M4, pub w: [f64; 36] }
#[derive(Clone)]
pub struct Geo {
    pub k: [V4; 16],
    h: [M4; 4],
    gl: [[f64; 64]; 4],
    pub gi: [M4; 16],
    pub sg: [f64; 16],
    pub gam: [[f64; 64]; 16],
    pub v: [V4; 16],
    pub ric: [M4; 16],
    pub r: [f64; 16],
    mx: [M4; 16],
    mu: [M4; 16],
    pub ur: [M4; 16],
    pub sr: [f64; 16],
    pub mix: [Mix; 16],
    pub cubes: bool,
}
pub const PAIRS: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
impl Geo {
    /// Leg momenta; metric components are given by set, subset fields - fill (smaller subsets first).
    pub fn new(k: [V4; 4], cubes: bool) -> Geo {
        let ks = std::array::from_fn(|s| std::array::from_fn(|a| (0..4).filter(|i| s >> i & 1 == 1).map(|i| k[i][a]).sum()));
        let z = [0.; 16];
        let mut g = Geo { k: ks, h: [z; 4], gl: [[0.; 64]; 4], gi: [z; 16], sg: z, gam: [[0.; 64]; 16], v: [[0.; 4]; 16], ric: [z; 16], r: z, mx: [z; 16], mu: [z; 16], ur: [z; 16], sr: z, mix: [Mix { r: 0., s: z, w: [0.; 36] }; 16], cubes };
        g.gi[0] = ID;
        g.sg[0] = 1.;
        g
    }
    #[cfg(test)]
    pub fn k2(&self, s: usize) -> f64 { dot(&self.k[s], &self.k[s]) }
    /// Metric of leg i and connection of the first kind (linear in the metric, so only single subsets).
    pub fn set(&mut self, i: usize, h: &M4) {
        self.h[i] = *h;
        let k = self.k[1 << i];
        for s in 0..4 { for m in 0..4 { for n in 0..4 { self.gl[i][16 * s + 4 * m + n] = 0.5 * (k[m] * h[4 * n + s] + k[n] * h[4 * m + s] - k[s] * h[4 * m + n]); } } }
    }
    pub fn fill(&mut self, s: usize) {
        let i = usize::BITS as usize - 1 - s.leading_zeros() as usize;
        let rest = s ^ (1 << i);
        let (mut gi, mut sg) = ([0.; 16], 0.);
        for a in subs(rest) { let x = mm(&self.gi[rest ^ a], &self.h[i]); acc(&mut gi, -1., &mm(&x, &self.gi[a])); sg += 0.5 * self.sg[a] * (x[0] + x[5] + x[10] + x[15]); }
        self.gi[s] = gi;
        self.sg[s] = sg;
        let mut g = [0.; 64];
        for j in 0..4 { if s >> j & 1 == 1 { let (x, l) = (&self.gi[s ^ (1 << j)], &self.gl[j]); for a in 0..4 { for b in 0..4 { let c = x[4 * a + b]; if c != 0. { for q in 0..16 { g[16 * a + q] += c * l[16 * b + q]; } } } } } }
        self.gam[s] = g;
        let mut v = [0.; 4];
        for a in subs(s) { if a != s { for l in 0..4 { let mut t = 0.; for q in 0..16 { t += self.gi[a][q] * self.gam[s ^ a][16 * l + q]; } v[l] += t; } } }
        self.v[s] = v;
        // Ric_mn = -[k_l G^l_mn - k_n G^l_lm + G^l_ls G^s_mn - G^l_ns G^s_lm]
        let tr = |g: &[f64; 64]| -> V4 { std::array::from_fn(|m| (0..4).map(|l| g[16 * l + 4 * l + m]).sum()) };
        let (k, t) = (self.k[s], tr(&g));
        let mut ric = [0.; 16];
        for m in 0..4 { for n in 0..4 { let mut x = -k[n] * t[m]; for l in 0..4 { x += k[l] * g[16 * l + 4 * m + n]; } ric[4 * m + n] = -x; } }
        for a in subs(s) { if a != s && a != 0 {
            let (x, y) = (&self.gam[a], &self.gam[s ^ a]);
            let t = tr(x);
            for q in 0..4 { for mn in 0..16 { ric[mn] -= t[q] * y[16 * q + mn]; } }
            for m in 0..4 { for n in 0..4 { let mut z = 0.; for l in 0..4 { for q in 0..4 { z += x[16 * l + 4 * n + q] * y[16 * q + 4 * l + m]; } } ric[4 * m + n] += z; } }
        } }
        self.ric[s] = ric;
        let (mut x, mut u, mut ur, mut sr) = ([0.; 16], [0.; 16], [0.; 16], 0.);
        for a in subs(s) { if a != s { acc(&mut x, 1., &mm(&self.gi[a], &self.ric[s ^ a])); } }
        self.mx[s] = x;
        self.r[s] = x[0] + x[5] + x[10] + x[15];
        for a in subs(s) { if a != s { acc(&mut u, 1., &mm(&self.mx[s ^ a], &self.gi[a])); sr += self.sg[a] * self.r[s ^ a]; } }
        self.mu[s] = u;
        self.sr[s] = sr;
        for a in subs(s) { if a != s { acc(&mut ur, self.sg[a], &self.mu[s ^ a]); } }
        self.ur[s] = ur;
        if self.cubes && s.count_ones() <= 2 { self.curvature(s); }
    }
    /// R^{ab}_{cd} of orders 1 and 2 and its decomposition.
    fn curvature(&mut self, s: usize) {
        let up = |t: usize| -> [f64; 256] {                       // R^r_{s mn}
            let (g, k) = (&self.gam[t], &self.k[t]);
            let mut o = [0.; 256];
            for r in 0..4 { for q in 0..4 { for m in 0..4 { for n in 0..m {
                let mut x = k[m] * g[16 * r + 4 * n + q] - k[n] * g[16 * r + 4 * m + q];
                for a in subs(t) { if a != t && a != 0 { let (x1, y1) = (&self.gam[a], &self.gam[t ^ a]); for l in 0..4 { x += x1[16 * r + 4 * m + l] * y1[16 * l + 4 * n + q] - x1[16 * r + 4 * n + l] * y1[16 * l + 4 * m + q]; } } }
                o[64 * r + 16 * q + 4 * m + n] = -x;
                o[64 * r + 16 * q + 4 * n + m] = x;
            } } } }
            o
        };
        let mut rm = [0.; 256];                                   // R^{ab}_{cd} = g^{bq} R^a_{q cd}
        for a in subs(s) { if a != s { let x = up(s ^ a); let g = &self.gi[a]; for r in 0..4 { for b in 0..4 { for q in 0..4 { let c = g[4 * b + q]; if c != 0. { for z in 0..16 { rm[64 * r + 16 * b + z] += c * x[64 * r + 16 * q + z]; } } } } } } }
        let mut sh = [0.; 16];
        for a in 0..4 { for b in 0..4 { for c in 0..4 { sh[4 * a + b] += rm[64 * a + 16 * c + 4 * b + c]; } } }
        let r = sh[0] + sh[5] + sh[10] + sh[15];
        for a in 0..4 { sh[5 * a] -= r / 4.; }
        let d = |a: usize, b: usize| (a == b) as u8 as f64;
        let mut w = [0.; 36];
        for (i, &(a, b)) in PAIRS.iter().enumerate() { for (j, &(c, e)) in PAIRS.iter().enumerate() {
            w[6 * i + j] = rm[64 * a + 16 * b + 4 * c + e] - 0.5 * (d(b, e) * sh[4 * a + c] - d(b, c) * sh[4 * a + e] - d(a, e) * sh[4 * b + c] + d(a, c) * sh[4 * b + e]) - r / 12. * (d(a, c) * d(b, e) - d(a, e) * d(b, c));
        } }
        self.mix[s] = Mix { r, s: sh, w };
    }
    /// Scalar -nabla^2: element from a component with momentum kb to a component larger by s.
    pub fn lap0(&self, s: usize, kb: &V4) -> f64 { let g = &self.gi[s]; let mut x = 0.; for a in 0..4 { x -= self.v[s][a] * kb[a]; for b in 0..4 { x += g[4 * a + b] * kb[a] * kb[b]; } } x }
    /// -nabla^2 on a covector: (scalar part, matrix L[mu][lam]).
    pub fn lap1(&self, s: usize, kb: &V4) -> (f64, M4) {
        assert!(s.count_ones() <= 2);
        let mut l = [0.; 16];
        for a in subs(s) { if a != s {
            let (x, g) = (s ^ a, &self.gi[a]);
            let w: V4 = std::array::from_fn(|i| self.v[a][i] - (0..4).map(|j| g[4 * i + j] * (2. * kb[j] + self.k[x][j])).sum::<f64>());
            for lam in 0..4 { for al in 0..4 { for mu in 0..4 { l[4 * mu + lam] += w[al] * self.gam[x][16 * lam + 4 * al + mu]; } } }
        } }
        if s.count_ones() == 2 { let i = s & s.wrapping_neg(); for (y, x) in [(i, s ^ i), (s ^ i, i)] { let (y, x) = (&self.gam[y], &self.gam[x]); for al in 0..4 { for mu in 0..4 { for ka in 0..4 { let c = y[16 * ka + 4 * al + mu]; for lam in 0..4 { l[4 * mu + lam] += c * x[16 * lam + 4 * al + ka]; } } } } } }
        (self.lap0(s, kb), l)
    }
    pub fn on1(op: &(f64, M4), t: &V4) -> V4 { std::array::from_fn(|m| op.0 * t[m] + (0..4).map(|l| op.1[4 * m + l] * t[l]).sum::<f64>()) }
    /// -nabla^2 on a symmetric tensor with lower indices.
    pub fn on2(&self, s: usize, op: &(f64, M4), t: &M4) -> M4 {
        let x = mm(&op.1, t);
        let mut o = [0.; 16];
        for i in 0..4 { for j in 0..4 { o[4 * i + j] = op.0 * t[4 * i + j] + x[4 * i + j] + x[4 * j + i]; } }
        if s.count_ones() == 2 {
            let i = s & s.wrapping_neg();
            let (gi, gj) = (&self.gam[i], &self.gam[s ^ i]);
            for al in 0..4 {
                let f = |g: &[f64; 64]| -> M4 { let mut o = [0.; 16]; for ka in 0..4 { for mu in 0..4 { o[4 * mu + ka] = g[16 * ka + 4 * al + mu]; } } o };
                let y = mm(&mm(&f(gi), t), &tp(&f(gj)));
                for a in 0..4 { for b in 0..4 { o[4 * a + b] += 2. * (y[4 * a + b] + y[4 * b + a]); } }
            }
        }
        o
    }
}
impl Geo {
    pub fn metric(&self, s: usize) -> M4 { self.h[s.trailing_zeros() as usize] }
    /// Internal fields of subset s and, for a single leg, the leg itself - from another instance.
    pub fn link(&mut self, o: &Geo, s: usize) { self.mx[s] = o.mx[s]; self.mu[s] = o.mu[s]; if s.count_ones() == 1 { let i = s.trailing_zeros() as usize; self.h[i] = o.h[i]; self.gl[i] = o.gl[i]; } }
}
