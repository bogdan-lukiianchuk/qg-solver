//! l, Z_phi = A, Z_psi = B on several self-dual vectors: functions of t = rho_1 + rho_2 and E = 4 rho_1 rho_2/t^2 (rho_3 = 0), grid and coordinate w - from multi, loops A and B - as in mixed.
//! Closures: for l, as in multi, dl/dQ = 1 + th1 (l_0 - 1) + th2 (l_a - l_0); for A dA/dQ = mu + thA1 (A_0 - mu) + thA2 (A_a - A_0) and the same for B: in order F^2 this is mandatory (F F~ is odd), further - an assumption, the main one 1, 1; traceless structures with C_a = th_m A_a and th_t B_a.
//! The grid points (t, w) are held fixed, so all tensors are multiplied by their powers of rho once; in Newton there remain the inversion of D and the contractions.
use super::{mixed::{fermion, scalar, Reg, Site, Tensors}, multi::{at_w, gauss, knots, local, sd, Dir, PAIR}, field::M4, *};
const ND: usize = 15; // h: 6; three photons for each of three vectors
const NP: usize = 9; // Hessian structures: K_a (3), g_a g_c (3), pair shifts (3)
/// Contractions: 9 structures, 1/4 tr g^-1, 1/4 tr e, T_a (2), e T_a (2), 15 scalar and fermion pairs each (G, G'), vectors without field (3).
const NK: usize = 63;
type Vk = [f64; NK];
/// Mode pair of one block: number of photons in it (power of sqrt z) and contribution to the contractions.
struct Pair { i: usize, j: usize, ph: i32, c: Vk }
/// Point (t, r) with its pairs.
struct Spot { t: f64, r: Dir, pairs: Vec<Pair> }
/// Local data of function F: F (for l - l/t), dF/dln t along the direction, F_t, t F_2, t F_tt, t^2 F_t2, t^3 F_22 (2 - derivative in e2).
pub type Part = [f64; 7];
/// What enters the loops: 9 structure factors, 3 - for vectors without field, dF/drho_1,2.
struct Lam { p: [f64; NP], h: [f64; 3], a: [f64; 2] }
struct Moments { m: Vec<[Vk; 3]>, v: [f64; 2] }
pub struct Mixed2 { sites: Vec<Site>, ten: [Tensors; 3], blocks: Vec<Vec<usize>>, rest: f64, n: [f64; 3], /** th1, th2 */ pub th: [f64; 2], /** th_m, th_t */ pub ct: [f64; 2], pub reg: Reg, /** share of matter loops */ pub k: f64, /** thA1, thA2 */ pub ab: [f64; 2], /** mu and tau in the closure */ pub s0: [f64; 2] }
impl Mixed2 {
    pub fn new(p: &Point, n: usize, nf: [f64; 3], th: [f64; 2], ct: [f64; 2], reg: Reg) -> Mixed2 {
        let mut o = Mixed2 { sites: Site::all(p, n), ten: std::array::from_fn(|a| Tensors::new(&sd(a))), blocks: vec![(0..ND).collect()], rest: nf[1] - 3., n: nf, th, ct, reg, k: 1., ab: [1., 1.], s0: [0., 0.] };
        let s = o.spot(0.7, [0.55, 0.45, 0.]); let mut id: [usize; ND] = std::array::from_fn(|i| i); for p in &s.pairs { if p.c[..NP].iter().any(|x| x.abs() > 1e-12) { let (x, y) = (id[p.i], id[p.j]); id.iter_mut().for_each(|u| if *u == y { *u = x }); } }
        o.blocks = (0..ND).map(|k| (0..ND).filter(|i| id[*i] == k).collect::<Vec<_>>()).filter(|v| !v.is_empty()).collect(); o
    }
    fn spot(&self, t: f64, r: Dir) -> Spot {
        let s: [f64; 3] = std::array::from_fn(|a| r[a].sqrt()); let rt = t.sqrt(); let zero: M4 = [[0.; 4]; 4]; let up = |m: &M4, x: f64| m.map(|v| v.map(|v| v * x));
        // first variations of the five structures: metric, Y_1, Y_2, T_1, T_2; g_a on its own and on the other vector
        let one = |i: usize, g: bool| -> [M4; 5] { let pick = |a: usize, k: usize| -> M4 { let (l, x) = if i < 6 { (i, if k == 0 { 1. } else { t * r[a] }) } else if (i - 6) / 3 == a && k > 0 { ((i - 6) % 3 + 6, rt * s[a]) } else { return zero }; let q = &self.ten[a]; up(if g { &q.g1[l][k] } else { &q.e1[l][k] }, x) }; [pick(0, 0), pick(0, 1), pick(1, 1), pick(0, 2), pick(1, 2)] };
        let (g1, e1): (Vec<_>, Vec<_>) = (0..ND).map(|i| (one(i, true), one(i, false))).unzip(); let on = |a: usize, b: usize, i: usize| if i >= 6 + 3 * b && i < 9 + 3 * b { self.ten[a].y1[i - 3 * b] } else { 0. };
        let two = |a: usize, k: usize, i: usize, j: usize| -> f64 { let f = |i: usize| if i < 6 { Some((i, rt * s[a])) } else if (i - 6) / 3 == a { Some(((i - 6) % 3 + 6, 1.)) } else { None }; match (f(i), f(j)) { (Some(x), Some(y)) => self.ten[a].two[k][x.0][y.0] * x.1 * y.1, _ => 0. } }; let hh = |k: usize, i: usize, j: usize| if i < 6 && j < 6 { self.ten[0].two[k][i][j] } else { 0. };
        let mut pairs = vec![]; for b in &self.blocks { for (x, &i) in b.iter().enumerate() { for &j in &b[x..] { let m = if i == j { 1. } else { 2. }; let mut c = [0.; NK];
            for a in 0..3 { c[a] = two(a, 1, i, j); } for (q, (a, d)) in [(0, 0), (0, 1), (1, 1)].into_iter().enumerate() { let y = on(a, a, i) * on(d, d, j) + if a != d { on(d, d, i) * on(a, a, j) } else { 0. }; c[3 + q] = s[a] * s[d] * y; }
            for (q, &(a, d, _)) in PAIR.iter().enumerate() { let u = |i: usize| s[a] * on(a, d, i) + s[d] * on(d, a, i); c[6 + q] = 0.5 * u(i) * u(j); } c[9] = hh(0, i, j); c[10] = hh(3, i, j); for a in 0..2 { c[11 + a] = two(a, 2, i, j); c[13 + a] = two(a, 4, i, j); }
            let mut q = 15; for x in 0..5 { for y in x..5 { let f = |i: usize, j: usize| { let (u, v) = fermion(&e1[i][x], &e1[j][y]); [scalar(&g1[i][x], &g1[j][y]), u, v] }; let (u, v) = (f(i, j), f(j, i)); for l in 0..3 { c[q + 15 * l] = 0.5 * (u[l] + v[l]) * if x == y { 1. } else { 2. }; } q += 1; } }
            c.iter_mut().for_each(|x| *x *= m); if c.iter().any(|x| *x != 0.) { pairs.push(Pair { i, j, ph: (i > 5) as i32 + (j > 5) as i32, c }); } } } }
        Spot { t, r, pairs }
    }
    /// Structure factors; th - closure in the anti-self-dual part, c - derivative at zero field.
    fn lam(r: &Dir, x: &Part, th: &[f64; 2], c: f64) -> Lam {
        let [_, _, x0, x1, x3, x4, x6] = *x; let o = |a: usize| 1. - r[a]; let f0 = x0 + x1; let la = |a: usize| x0 + o(a) * x1; let [t1, t2] = *th; let kc = 0.5 * (1. - t1) * c;
        let l2 = |a: usize, b: usize| if a == b { 0. } else { x1 } + x3 + (o(a) + o(b)) * x4 + o(a) * o(b) * x6; let d = -x1;
        Lam { p: [kc + 0.5 * (la(0) + t1 * f0 + t2 * (la(0) - f0)), kc + 0.5 * (la(1) + t1 * f0 + t2 * (la(1) - f0)), kc + 0.5 * (la(2) + t1 * f0 + t2 * (la(2) - f0)), l2(0, 0), l2(0, 1), l2(1, 1), d, d, d], h: std::array::from_fn(|a| kc + 0.5 * (la(a) + t1 * f0)), a: [la(0), la(1)] }
    }
    fn moments(&self, s: &Spot, l: &Part) -> Option<Moments> {
        let q = Self::lam(&s.r, l, &self.th, 1.); let mut o = Moments { m: Vec::with_capacity(self.sites.len()), v: [0.; 2] }; let base: Vec<f64> = s.pairs.iter().map(|p| (0..NP).map(|k| q.p[k] * p.c[k]).sum::<f64>() * if p.i == p.j { 1. } else { 0.5 }).collect();
        for x in &self.sites { let zp = [1., x.z.sqrt(), x.z]; let mut a = [[0.; ND]; ND]; for (p, b) in s.pairs.iter().zip(&base) { a[p.j][p.i] = b * zp[p.ph as usize]; } let free = |i: usize| if i < 5 { (x.g[0], x.gt[0]) } else if i < 6 { (x.g[1], x.gt[1]) } else { (x.r, x.rd) }; for i in 0..ND { a[i][i] += free(i).0; }
            let inv = inverse(&a, &self.blocks)?; let mut m = [[0.; NK]; 3]; let g0 = [1. / x.g[0], 1. / x.g[1], 1. / (x.z + x.r)]; for i in 0..ND { let y = inv[i][i] - g0[if i < 5 { 0 } else if i < 6 { 1 } else { 2 }]; o.v[0] += 0.5 * x.w * free(i).1 * y; if i > 5 { o.v[1] -= 0.5 * x.w * x.r * y; } }
            for (p, _) in s.pairs.iter().zip(&base) { let b = self.blocks.iter().find(|b| b.contains(&p.i)).unwrap(); let (mut u, mut v) = (0., 0.); for &k in b { let c = inv[p.i][k] * inv[k][p.j]; u -= c * free(k).1; if k > 5 { v += c * x.r; } } let f = zp[p.ph as usize]; let y = [inv[p.i][p.j] * f, u * f, v * f]; for (m, y) in m.iter_mut().zip(y) { for (m, c) in m.iter_mut().zip(&p.c) { *m += y * c; } } }
            for a in 0..3 { let y = q.h[a] * x.z + x.r; if !(y > 0.) { return None; } let e = 1. / y - g0[2]; o.v[0] += 0.5 * x.w * self.rest * x.rd * e; o.v[1] -= 0.5 * x.w * self.rest * x.r * e; for (m, y) in m.iter_mut().zip([1. / y, -x.rd / (y * y), x.r / (y * y)]) { m[60 + a] = self.rest * x.z * y; } }
            o.m.push(m); }
        Some(o)
    }
    /// Residuals of the three equations; e = [eF, eP, eA].
    fn eqs(&self, s: &Spot, m: &Moments, l: &Part, a: &Part, b: &Part, e: &[f64; 3]) -> Option<[f64; 3]> {
        let k = 4. + e[2]; let field = self.reg == Reg::Field; let (la, lb) = (Self::lam(&s.r, a, &self.ab, self.s0[0]), Self::lam(&s.r, b, &self.ab, self.s0[1])); let ca = [a[0], la.a[0], la.a[1], self.ct[0] * la.a[0], self.ct[0] * la.a[1]]; let cb = [b[0], lb.a[0], lb.a[1], self.ct[1] * lb.a[0], self.ct[1] * lb.a[1]];
        let sq = |c: &[f64; 5]| -> [f64; 15] { let mut o = [0.; 15]; let mut q = 0; for x in 0..5 { for y in x..5 { o[q] = c[x] * c[y]; q += 1; } } o }; let (qa, qb) = (sq(&ca), sq(&cb)); let dot = |m: &[f64], c: &[f64]| m.iter().zip(c).map(|(x, y)| x * y).sum::<f64>();
        let line = |l: &Lam, g: f64, at: usize, c: &[f64; 5], tt: usize| -> Vk { let mut o = [0.; NK]; for i in 0..NP { o[i] = 0.5 * l.p[i]; } for i in 0..3 { o[60 + i] = 0.5 * l.h[i]; } o[at] = 0.5 * g; o[tt] = 0.5 * c[3]; o[tt + 1] = 0.5 * c[4]; o }; let (ta, tb) = (line(&la, a[0], 9, &ca, 11), line(&lb, b[0], 10, &cb, 13)); let (mut v, mut wf, mut wp) = (m.v[0] + e[2] * m.v[1], 0., 0.);
        for (x, m) in self.sites.iter().zip(&m.m) { let dt: Vk = std::array::from_fn(|i| m[1][i] + e[2] * m[2][i]); let d = &m[0]; let (r, rt) = if field { (a[0] * x.r, a[0] * (x.rd - e[0] * x.r) - k * a[1] * x.r) } else { (x.r, x.rd - e[0] * x.r) }; let q = a[0] * x.z + r; if !(q > 0.) { return None; } let [g, dg, gt, dgt] = x.weyl(b[0], b[0], k * b[1], e[1], field)?;
            v += self.k * x.w * (0.5 * self.n[0] * (rt / q - (x.rd - e[0] * x.r) / (x.z + x.r)) + 2. * self.n[2] * (gt / g + (x.sd - e[1] * x.s) / (x.z + x.s)));
            wf += x.w * (dot(&dt, &ta) - x.z * (dot(&dt[15..30], &qa) / q - dot(&d[15..30], &qa) * rt / (q * q))); wp += x.w * (dot(&dt, &tb) - 0.25 * (g * dot(&dt[30..45], &qb) + gt * dot(&d[30..45], &qb) + dg * dot(&dt[45..60], &qb) + dgt * dot(&d[45..60], &qb))); }
        Some([4. * l[0] - k * (l[0] + l[1]) - v / s.t, e[0] * a[0] + k * a[1] + self.k * wf, e[1] * b[0] + k * b[1] + self.k * wp])
    }
}
/// Inverse by blocks; exactly one negative direction - the scalar h. The lower triangle of a is filled.
fn inverse(a: &[[f64; ND]; ND], blocks: &[Vec<usize>]) -> Option<[[f64; ND]; ND]> {
    let mut o = [[0.; ND]; ND]; let mut neg = 0; for b in blocks { let m = b.len(); let mut l = [[0.; ND]; ND]; let mut di = [0.; ND]; let mut n = [[0.; ND]; ND];
        for j in 0..m { let mut w = [0.; ND]; let mut x = a[b[j]][b[j]]; for k in 0..j { w[k] = l[j][k] * di[k]; x -= l[j][k] * w[k]; } if x < 0. { neg += 1; } if x == 0. || !x.is_finite() { return None; } di[j] = x; for i in j + 1..m { let mut y = a[b[i]][b[j]]; for k in 0..j { y -= l[i][k] * w[k]; } l[i][j] = y / x; } }
        for j in 0..m { n[j][j] = 1.; for i in j + 1..m { let mut x = -l[i][j]; for k in j + 1..i { x -= l[i][k] * n[k][j]; } n[i][j] = x; } } for i in 0..m { for j in i..m { let x = (j..m).map(|k| n[k][i] * n[k][j] / di[k]).sum(); o[b[i]][b[j]] = x; o[b[j]][b[i]] = x; } } } (neg == 1).then_some(o)
}
/// How coefficient c_k w^k and its c', c'' in ln t enter Part; l = t f, so c/t is taken for A and B.
fn maps(t: f64, scale: f64, r: &Dir, k: usize) -> [[[f64; 7]; 3]; 2] {
    let (l, f) = local(scale * t, r, k); let p = |x: &[f64; 9]| [x[0], x[1], x[3], x[4], x[6]]; let x: [[f64; 5]; 3] = std::array::from_fn(|j| p(&l[j])); let g = [[f[0], f[1]], [0., f[0]], [0., 0.]]; let join = |g: [f64; 2], x: [f64; 5]| [g[0], g[1], x[0], x[1], x[2], x[3], x[4]];
    [std::array::from_fn(|j| join(g[j], x[j])), [join(g[0], std::array::from_fn(|i| (x[0][i] - x[1][i] + x[2][i]) / t)), join(g[1], std::array::from_fn(|i| (x[1][i] - 2. * x[2][i]) / t)), join(g[2], x[2].map(|x| x / t))]]
}
/// Solution: c[i][3 functions of nk coefficients].
#[derive(Clone)]
pub struct Sol2 { pub c: Vec<Vec<f64>>, pub eta: [f64; 3], pub err: f64, pub steps: usize }
pub struct Net2 { pub nk: usize, pub t: Vec<f64>, h: f64, scale: f64, spots: Vec<Vec<Spot>>, maps: Vec<Vec<Vec<[[[f64; 7]; 3]; 2]>>>, zero: (Spot, Vec<[[[f64; 7]; 3]; 2]>) }
const TE: f64 = 1e-5;
type State = Vec<(Vec<[f64; 3]>, Vec<Moments>)>;
impl Net2 {
    pub fn new(m: &Mixed2, nk: usize, t0: f64, tm: f64, n: usize, scale: f64) -> Net2 {
        let h = (tm / t0).ln() / (n - 1) as f64; let t: Vec<f64> = (0..n).map(|i| t0 * (h * i as f64).exp()).collect(); let kn = knots(nk); let dirs = |t: f64| -> Vec<Dir> { kn.iter().map(|w| at_w(scale * t, *w)).collect() }; let r0 = [1., 0., 0.];
        Net2 { nk, h, scale, spots: t.iter().map(|t| dirs(*t).into_iter().map(|r| m.spot(*t, r)).collect()).collect(), maps: t.iter().map(|t| dirs(*t).iter().map(|r| (0..nk).map(|k| maps(*t, scale, r, k)).collect()).collect()).collect(), zero: (m.spot(TE, r0), (0..nk).map(|k| maps(TE, scale, &r0, k)).collect()), t }
    }
    /// Order in t of the coefficient near zero: for l/t - k, for A and B - k + 1; for c_0 minus unity - 1.
    fn pw(q: usize, k: usize) -> f64 { if k == 0 { 1. } else if q == 0 { k as f64 } else { k as f64 + 1. } }
    fn near(&self, s: &Sol2, i: usize, u: usize) -> [f64; 3] { let (q, k) = (u / self.nk, u % self.nk); let c = s.c[i][u]; let one = (k == 0) as i32 as f64; let l = if i == 0 { one + (c - one) * (-self.h * Self::pw(q, k)).exp() } else { s.c[i - 1][u] }; let r = if i + 1 == self.t.len() { 2. * c - l } else { s.c[i + 1][u] }; [c, (r - l) / (2. * self.h), (r - 2. * c + l) / (self.h * self.h)] }
    fn parts(&self, maps: &[[[[f64; 7]; 3]; 2]], d: &[[f64; 3]]) -> [Part; 3] { let mut o = [[0.; 7]; 3]; for (u, d) in d.iter().enumerate() { let (q, k) = (u / self.nk, u % self.nk); let m = &maps[k][(q > 0) as usize]; for j in 0..3 { for x in 0..7 { o[q][x] += m[j][x] * d[j]; } } } o }
    fn zero_d(&self, s: &Sol2) -> Vec<[f64; 3]> { (0..3 * self.nk).map(|u| { let k = u % self.nk; let p = Self::pw(u / self.nk, k); let one = (k == 0) as i32 as f64; let x = (s.c[0][u] - one) * (TE / self.t[0]).powf(p); [one + x, p * x, p * p * x] }).collect() }
    /// Local data of a node: i = 0 - the condition at zero, then the nodes.
    fn at(&self, s: &Sol2, i: usize, p: usize) -> (&Spot, [Part; 3]) { if i == 0 { (&self.zero.0, self.parts(&self.zero.1, &self.zero_d(s))) } else { let d: Vec<_> = (0..3 * self.nk).map(|u| self.near(s, i - 1, u)).collect(); (&self.spots[i - 1][p], self.parts(&self.maps[i - 1][p], &d)) } }
    fn state(&self, m: &Mixed2, s: &Sol2) -> Option<(f64, State)> {
        let n = self.t.len() + 1; let one = |i: usize| -> Option<(Vec<[f64; 3]>, Vec<Moments>)> { let mut o = (vec![], vec![]); for p in 0..if i == 0 { 1 } else { self.nk } { let (sp, x) = self.at(s, i, p); let y = m.moments(sp, &x[0])?; o.0.push(m.eqs(sp, &y, &x[0], &x[1], &x[2], &s.eta)?); o.1.push(y); } Some(o) };
        let v = both(n, &one)?; let e = v.iter().flat_map(|x| x.0.iter().flatten()).map(|x| x.abs()).fold(0., f64::max); e.is_finite().then_some((e, v))
    }
    /// Derivatives of the three residuals in Part of the three functions and in eta.
    fn grad(m: &Mixed2, s: &Spot, x: &[Part; 3], e: &[f64; 3], r: &[f64; 3], y: &Moments) -> Option<([[[f64; 7]; 3]; 3], [[f64; 3]; 3])> {
        let mut g = [[[0.; 7]; 3]; 3]; let mut ge = [[0.; 3]; 3]; for q in 0..3 { for k in 0..7 { let h = 1e-6 * (x[q][0].abs() + x[q][2].abs()) / if q > 0 && k > 1 { 1. + s.t } else { 1. }; let mut v = *x; v[q][k] += h; let f = if q == 0 && k > 1 { m.eqs(s, &m.moments(s, &v[0])?, &v[0], &v[1], &v[2], e)? } else { m.eqs(s, y, &v[0], &v[1], &v[2], e)? }; for i in 0..3 { g[i][q][k] = (f[i] - r[i]) / h; } } }
        for k in 0..3 { let mut v = *e; v[k] += 1e-6; let f = m.eqs(s, y, &x[0], &x[1], &x[2], &v)?; for i in 0..3 { ge[i][k] = (f[i] - r[i]) / 1e-6; } } Some((g, ge))
    }
    pub fn solve(&self, m: &Mixed2, start: &Sol2) -> Option<Sol2> {
        let (n, nk) = (self.t.len(), self.nk); let nu = 3 * nk; let h = self.h; let mut s = start.clone(); let mut st; (s.err, st) = self.state(m, &s)?;
        for step in 0..60 { s.steps = step; if s.err < 1e-8 { return Some(s); }
            // rows: 3 nk equations of the node; columns - c_{i-1}, c_i, c_{i+1}, eta, -residual
            type R = [Vec<Vec<f64>>; 3]; let row = |i: usize| -> Option<(R, Vec<[f64; 4]>)> { let mut b: R = std::array::from_fn(|_| vec![vec![0.; nu]; nu]); let mut e = vec![]; for p in 0..nk { let (sp, x) = self.at(&s, i + 1, p); let (g, ge) = Self::grad(m, sp, &x, &s.eta, &st[i + 1].0[p], &st[i + 1].1[p])?; for q in 0..3 { let w = 3 * p + q; e.push([ge[q][0], ge[q][1], ge[q][2], -st[i + 1].0[p][q]]);
                for u in 0..nu { let (f, k) = (u / nk, u % nk); let mp = &self.maps[i][p][k][(f > 0) as usize]; let d: [f64; 3] = std::array::from_fn(|j| (0..7).map(|z| g[q][f][z] * mp[j][z]).sum()); let (lo, mid, hi) = (-d[1] / (2. * h) + d[2] / (h * h), d[0] - 2. * d[2] / (h * h), d[1] / (2. * h) + d[2] / (h * h)); b[0][w][u] = lo; b[1][w][u] = mid; b[2][w][u] = hi; if i == 0 { b[1][w][u] += lo * (-h * Self::pw(f, k)).exp(); } if i + 1 == n { b[1][w][u] += 2. * hi; b[0][w][u] -= hi; } } } } Some((b, e)) };
            let mut rows = both(n, &row)?; let mut keep: Vec<Vec<Vec<f64>>> = vec![vec![]; n];
            for i in (1..n).rev() { let (b, e) = &rows[i]; let mut a: Vec<Vec<f64>> = (0..nu).map(|w| b[1][w].iter().chain(&b[0][w]).chain(&e[w]).copied().collect()).collect(); if !gauss(&mut a, nu) { return None; } let x: Vec<Vec<f64>> = a.iter().map(|v| v[nu..].to_vec()).collect(); let (b, e) = &mut rows[i - 1]; let up = std::mem::take(&mut b[2]); for w in 0..nu { for k in 0..nu { let c = up[w][k]; if c != 0. { for u in 0..nu { b[1][w][u] -= c * x[k][u]; } for u in 0..4 { e[w][u] -= c * x[k][nu + u]; } } } } keep[i] = x; }
            let mut a: Vec<Vec<f64>> = (0..nu).map(|w| rows[0].0[1][w].iter().chain(&rows[0].1[w]).copied().collect()).collect(); let (sp, x) = self.at(&s, 0, 0); let (g, ge) = Self::grad(m, sp, &x, &s.eta, &st[0].0[0], &st[0].1[0])?; for q in 0..3 { let mut v: Vec<f64> = (0..nu).map(|u| { let (f, k) = (u / nk, u % nk); let pw = Self::pw(f, k); let c = (TE / self.t[0]).powf(pw); let mp = &self.zero.1[k][(f > 0) as usize]; (0..7).map(|z| g[q][f][z] * (mp[0][z] + pw * mp[1][z] + pw * pw * mp[2][z])).sum::<f64>() * c }).collect(); v.extend(ge[q]); v.push(-st[0].0[0][q]); a.push(v); }
            if !gauss(&mut a, nu + 3) { return None; } let de: [f64; 3] = std::array::from_fn(|k| a[nu + k][nu + 3]); let mut dc = vec![(0..nu).map(|k| a[k][nu + 3]).collect::<Vec<f64>>()]; for i in 1..n { let x = &keep[i]; let v = (0..nu).map(|w| x[w][nu + 3] - (0..nu).map(|u| x[w][u] * dc[i - 1][u]).sum::<f64>() - (0..3).map(|k| x[w][nu + k] * de[k]).sum::<f64>()).collect(); dc.push(v); }
            let mut f = 1.; loop { let mut v = s.clone(); for (c, d) in v.c.iter_mut().zip(&dc) { for (c, d) in c.iter_mut().zip(d) { *c += f * d; } } for k in 0..3 { v.eta[k] += f * de[k]; } if v.eta[2] > -3.9 { if let Some((e, y)) = self.state(m, &v) { if e < s.err * (1. - 0.1 * f) { v.err = e; s = v; st = y; break; } } } f *= 0.5; if f < 1e-3 { return if s.err < 1e-6 { Some(s) } else { None }; } } }
        None
    }
    pub fn guess(&self, l2: f64, eta: f64) -> Sol2 { let g = 4. / (4. + eta) - 1.; Sol2 { c: self.t.iter().map(|t| (0..3 * self.nk).map(|u| if u == 0 { (1. + l2 * t / g).powf(g) } else { (u % self.nk == 0) as i32 as f64 }).collect()).collect(), eta: [0., 0., eta], err: f64::NAN, steps: 0 } }
    /// Walk in the share of matter loops from l alone; at thA1 not 1 it is then repeated until mu and tau in the closure become its own.
    pub fn walk(&self, m: &mut Mixed2, log: bool) -> Option<(Sol2, f64)> { let ab = m.ab; m.ab = [1., 1.]; let (mut s, k) = self.path(m, log)?; m.ab = ab; if k < 1. || ab == [1., 1.] { return Some((s, k)); } for _ in 0..30 { let q = self.slopes(&s); m.s0 = [q[2], q[3]]; s = self.solve(m, &s)?; let v = self.slopes(&s); if (v[2] - q[2]).abs() + (v[3] - q[3]).abs() < 1e-5 { return Some((s, 1.)); } } None }
    fn path(&self, m: &mut Mixed2, log: bool) -> Option<(Sol2, f64)> { m.k = 0.; let mut s = self.solve(m, &self.guess(3.3, -0.47))?; if log { println!("    share 0: eta {:.5?}", s.eta); } let (mut k, mut h) = (0., 0.25f64); while k < 1. { let q = (k + h).min(1.); m.k = q; match self.solve(m, &s) { Some(v) => { if log { println!("    share {q:.4}: eta {:.5?}, steps {}", v.eta, v.steps); } s = v; k = q; h *= 1.5; } None => { h *= 0.5; if h < 5e-3 { m.k = k; break; } } } } Some((s, k)) }
    /// Coefficients near zero: l at t^2 and e2, mu, tau.
    pub fn slopes(&self, s: &Sol2) -> [f64; 4] { let (c, t, k) = (&s.c[0], self.t[0], self.nk); [(c[0] - 1.) / t, if k > 1 { 4. * c[1] / t } else { 0. }, (c[k] - 1.) / t, (c[2 * k] - 1.) / t] }
    /// Residual between collocation points in w (relative to l/t, A, B) and the number of places where the Hessian is not positive.
    pub fn check(&self, m: &Mixed2, s: &Sol2) -> (f64, usize) { let mut o = (0f64, 0); for i in (0..self.t.len()).step_by(5) { let d: Vec<_> = (0..3 * self.nk).map(|u| self.near(s, i, u)).collect(); for j in 1..20 { let r = at_w(self.scale * self.t[i], j as f64 / 20.); let mp: Vec<_> = (0..self.nk).map(|k| maps(self.t[i], self.scale, &r, k)).collect(); let x = self.parts(&mp, &d); let sp = m.spot(self.t[i], r); match m.moments(&sp, &x[0]).and_then(|y| m.eqs(&sp, &y, &x[0], &x[1], &x[2], &s.eta)) { Some(v) => for q in 0..3 { o.0 = o.0.max((v[q] / x[q][0]).abs()); }, None => o.1 += 1 } } } o }
    /// l/t, A, B at the edge at E = 0 and E = 1.
    pub fn edge(&self, s: &Sol2) -> [[f64; 3]; 2] { let c = s.c.last().unwrap(); [0., 1.].map(|w: f64| std::array::from_fn(|q| (0..self.nk).map(|k| c[q * self.nk + k] * w.powi(k as i32)).sum())) }
}
/// f(0..n) in two threads, the order is preserved.
pub(crate) fn both<T: Send>(n: usize, f: &(dyn Fn(usize) -> Option<T> + Sync)) -> Option<Vec<T>> { let (a, b) = std::thread::scope(|s| { let w = s.spawn(|| (0..n).skip(1).step_by(2).map(f).collect::<Option<Vec<_>>>()); ((0..n).step_by(2).map(f).collect::<Option<Vec<_>>>(), w.join().unwrap()) }); let (mut a, mut b) = (a?.into_iter(), b?.into_iter()); Some((0..n).map(|i| if i % 2 == 0 { a.next().unwrap() } else { b.next().unwrap() }).collect()) }

#[cfg(test)]
mod tests {
    use super::*; use crate::{mixed::Mixed, multi::{Multi, Net}};
    /// One monomial - the same as one vector in mixed.
    #[test]
    fn single() {
        let p = &points()[3]; let mut a = Mixed::new(p, 2, SM, [0.4, 0.6], Reg::Field); let (x, _) = a.walk(3., 120).unwrap(); let mut b = Mixed2::new(p, 2, SM, [1., 1.], [0.4, 0.6], Reg::Field); let net = Net2::new(&b, 1, 1e-4, 3., 120, 1.); let (y, k) = net.walk(&mut b, false).unwrap(); assert!(k == 1. && (0..3).all(|i| (x.eta[i] - y.eta[i]).abs() < 2e-4), "{:?} {:?}", x.eta, y.eta);
    }
    /// Order t for A, B and t^2 for l with two directions against the F^4 table with any f1..f4, m, t.
    #[test]
    fn table() {
        let p = &points()[3]; let tr = ours(); let fl = Flow::new(&tr, &crate::table(kinds(&tr), &nodes(|z| p.legs(z), 2)), SM); let e = [0.4, 0.2, -0.6];
        for (fs, fd, th, ct, mu, tau, ab) in [(1., 1.7, [1., 1.], [0.4, 0.6], 6., 2., [1., 1.]), (0.8, 2., [0.3, -0.5], [0., 1.], 5., 3., [0., 2.]), (1.2, -0.7, [2., 0.4], [1., 0.], -4., 1., [2., 0.])] {
            let mut m = Mixed2::new(p, 2, SM, th, ct, Reg::Zero); (m.ab, m.s0) = (ab, [mu, tau]); let mut g = [0.; N]; g[2] = 0.5 * (1. + th[0]) * fs; g[5] = 0.5 * (1. - th[0]) * fs; g[3] = 0.5 * (1. + th[1]) * fd; g[4] = 0.5 * (1. - th[1]) * fd; g[6] = ct[0] * mu; g[7] = 0.5 * (1. - ct[0]) * mu; g[10] = ct[1] * tau; g[11] = 0.25 * (1. - ct[1]) * tau;
            let (q, _) = fl.quad(e, 0.).at(&g, 1.); let free: Vec<f64> = (0..N).map(|i| q[i] - g[i] * (4. + (0..3).map(|x| LEGS[i][x] * e[x]).sum::<f64>())).collect(); let (a, b) = (2. * (fs + fd), -4. * fd); let (da, db) = (2. * (free[2] + free[3] + free[4] + free[5]), -4. * (free[3] + free[4]));
            for r in [[1., 0., 0.], [0.5, 0.5, 0.], [0.8, 0.2, 0.]] { let e2 = r[0] * r[1]; let at = |t: f64| { let s = m.spot(t, r); let l = [1. + t * (a + b * e2), t * (a + b * e2), 1. + 2. * a * t, b * t, 2. * a * t, 0., 0.]; let x = [1. + mu * t, mu * t, mu, 0., 0., 0., 0.]; let y = [1. + tau * t, tau * t, tau, 0., 0., 0., 0.]; let v = m.eqs(&s, &m.moments(&s, &l).unwrap(), &l, &x, &y, &e).unwrap(); let k = 4. + e[2]; [4. * l[0] - k * (l[0] + l[1]) - v[0], v[1] - e[0] * x[0] - k * x[1], v[2] - e[1] * y[0] - k * y[1]] };
                let (h, u, v, w) = (1e-5, at(1e-5), at(2e-5), at(3e-5)); let d: [f64; 3] = std::array::from_fn(|i| (-2.5 * u[i] + 4. * v[i] - 1.5 * w[i]) / h); let want = [da + db * e2, free[6] + 2. * free[7], free[10] + 4. * free[11]]; for i in 0..3 { assert!((d[i] - want[i]).abs() < 1e-5 * want[i].abs() + 1e-4, "{i} {r:?} th {th:?}: {} {}", d[i], want[i]); } }
        }
    }
    /// Without matter - the same as multi.
    #[test]
    fn pure() {
        let p = &points()[3]; for th in [[1., 1.], [0., 1.]] { let m = Multi::new(p, 2, SM[1], true, th); let net = Net::new(&m, 4, 1e-4, 3., 100, 1.); let x = net.solve(&net.guess(3.3, -0.47)).unwrap(); let mut b = Mixed2::new(p, 2, SM, th, [0.4, 0.6], Reg::Zero); b.k = 0.; let net = Net2::new(&b, 4, 1e-4, 3., 100, 1.); let y = net.solve(&b, &net.guess(3.3, -0.47)).unwrap(); assert!((x.eta - y.eta[2]).abs() < 2e-4, "{} {:?}", x.eta, y.eta); }
    }
}
