//! Curvature of the metric e^{2 om} e^H in the field of three plane waves: mask 1 - om (momentum P), 2 and 4 - two H waves. Series - coefficients of products of waves; each wave enters no more than once.
//! A derivative gives i k; the factors i are taken out: the connection is stored as G / i, so everything is real.
use crate::num::{M, N, V, R, R0};
pub type S = [R; 8];
pub const Z: S = [R0; 8];
pub type M2 = [[S; 4]; 4];
pub fn smul(a: &S, b: &S) -> S { let mut o = Z; for m in 0..8 { if a[m].zero() { continue; } for n in 0..8 { if m & n == 0 && !b[n].zero() { o[m | n].axpy(a[m], b[n]); } } } o }
fn acc(o: &mut S, a: &S, k: f64) { for (o, a) in o.iter_mut().zip(a) { *o = *o + a.k(k); } }
pub fn m2(f: impl Fn(usize, usize) -> S) -> M2 { std::array::from_fn(|i| std::array::from_fn(|j| f(i, j))) }
pub fn mul(a: &M2, b: &M2) -> M2 { m2(|i, j| { let mut o = Z; for l in 0..4 { acc(&mut o, &smul(&a[i][l], &b[l][j]), 1.); } o }) }
fn lin(a: &M2, b: &M2, k: f64) -> M2 { m2(|i, j| { let mut o = a[i][j]; acc(&mut o, &b[i][j], k); o }) }
pub fn unit() -> M2 { m2(|i, j| { let mut o = Z; if i == j { o[0] = R::r(1.); } o }) }
fn scalar(a: &M2, s: &S) -> M2 { m2(|i, j| smul(&a[i][j], s)) }
pub struct Geo { /** momentum of each mask */ pub k: [[R; 4]; 8], gi: M2, gm: [M2; 4], pub ric: M2, pub r: S, /** H with all products */ h: M2, /** om is present (1) or not (0) */ om: f64 }
/// H fields: coefficients of masks 2, 4 (the waves themselves) and 3, 5 (mode corrections of order om).
pub struct Legs<'a> { pub a: &'a M, pub b: Option<&'a M>, pub a1: Option<&'a M>, pub b1: Option<&'a M> }
impl Geo {
    pub fn new(p: &V, ka: &V, kb: &V, l: &Legs) -> Geo { Geo::with(p, ka, kb, l, 1.) }
    /// om = 0 - without the om wave: masks containing it are empty, the calculation is shorter.
    pub fn with(p: &V, ka: &V, kb: &V, l: &Legs, om: f64) -> Geo {
        let k: [[R; 4]; 8] = std::array::from_fn(|m| { let mut o = [R0; 4]; for (b, v) in [(1, p), (2, ka), (4, kb)] { if m & b != 0 { for (o, v) in o.iter_mut().zip(v) { *o = *o + R::of(*v); } } } o });
        let h = m2(|i, j| { let mut o = Z; o[2] = R::of(l.a[i][j]); if let Some(b) = l.b { o[4] = R::of(b[i][j]); } if let Some(b) = l.a1 { o[3] = R::of(b[i][j]); } if let Some(b) = l.b1 { o[5] = R::of(b[i][j]); } o });
        let mut e2 = Z; e2[0] = R::r(1.); e2[1] = R::r(2. * om); let mut em = e2; em[1] = R::r(-2. * om); let h2 = mul(&h, &h); let one = unit();
        let g = scalar(&lin(&lin(&one, &h, 1.), &h2, 0.5), &e2); let gi = scalar(&lin(&lin(&one, &h, -1.), &h2, 0.5), &em);
        let d = |a: &S, c: usize| -> S { std::array::from_fn(|m| if a[m].zero() { R0 } else { a[m] * k[m][c] }) };
        let dg: [M2; 4] = std::array::from_fn(|c| m2(|a, b| d(&g[a][b], c))); let low: [M2; 4] = std::array::from_fn(|e| m2(|a, b| { let mut x = dg[a][e][b]; acc(&mut x, &dg[b][e][a], 1.); acc(&mut x, &dg[e][a][b], -1.); x.map(|v| v.k(0.5)) }));
        let gm: [M2; 4] = std::array::from_fn(|c| m2(|a, b| { let mut o = Z; if b < a { return o; } for e in 0..4 { acc(&mut o, &smul(&gi[c][e], &low[e][a][b]), 1.); } o })); let gm: [M2; 4] = std::array::from_fn(|c| m2(|a, b| gm[c][a.min(b)][a.max(b)]));
        let t: [S; 4] = std::array::from_fn(|a| { let mut o = Z; for c in 0..4 { acc(&mut o, &gm[c][a][c], 1.); } o });
        // Ric_ab = d_c G^c_ab - d_b G^c_ac + G^c_ce G^e_ab - G^c_be G^e_ac, common factor i^2
        let ric = m2(|a, b| { let mut o = Z; if b < a { return o; } for c in 0..4 { acc(&mut o, &d(&gm[c][a][b], c), -1.); acc(&mut o, &smul(&t[c], &gm[c][a][b]), -1.); for e in 0..4 { acc(&mut o, &smul(&gm[c][b][e], &gm[e][a][c]), 1.); } } acc(&mut o, &d(&t[a], b), 1.); o }); let ric = m2(|a, b| ric[a.min(b)][a.max(b)]);
        let r = trace(&gi, &ric); Geo { k, gi, gm, ric, r, h, om }
    }
    /// - nabla^2 of a symmetric tensor T_ab.
    pub fn boxt(&self, t: &M2) -> M2 {
        let d = |a: &S, c: usize| -> S { std::array::from_fn(|m| if a[m].zero() { R0 } else { a[m] * self.k[m][c] }) };
        let n: [M2; 4] = std::array::from_fn(|c| m2(|a, b| { if b < a { return Z; } let mut o = d(&t[a][b], c); for e in 0..4 { acc(&mut o, &smul(&self.gm[e][c][a], &t[e][b]), -1.); acc(&mut o, &smul(&self.gm[e][c][b], &t[a][e]), -1.); } o })); let n: [M2; 4] = std::array::from_fn(|c| m2(|a, b| n[c][a.min(b)][a.max(b)]));
        let o = m2(|a, b| { let mut o = Z; if b < a { return o; } for c in 0..4 { for f in 0..4 { if self.gi[c][f].iter().all(|x| x.zero()) { continue; } let mut x = d(&n[c][a][b], f); for e in 0..4 { acc(&mut x, &smul(&self.gm[e][f][c], &n[e][a][b]), -1.); acc(&mut x, &smul(&self.gm[e][f][a], &n[c][e][b]), -1.); acc(&mut x, &smul(&self.gm[e][f][b], &n[c][a][e]), -1.); } acc(&mut o, &smul(&self.gi[c][f], &x), 1.); } } o }); m2(|a, b| o[a.min(b)][a.max(b)])
    }
    /// - nabla^2 of a scalar.
    pub fn boxs(&self, s: &S) -> S { let d = |a: &S, c: usize| -> S { std::array::from_fn(|m| a[m] * self.k[m][c]) }; let n: [S; 4] = std::array::from_fn(|c| d(s, c)); let mut o = Z; for c in 0..4 { for f in 0..4 { let mut x = d(&n[c], f); for e in 0..4 { acc(&mut x, &smul(&self.gm[e][f][c], &n[e]), -1.); } acc(&mut o, &smul(&self.gi[c][f], &x), 1.); } } o }
    /// sqrt g at det e^H = 1.
    fn root(&self) -> S { let mut o = Z; o[0] = R::r(1.); o[1] = R::r(4. * self.om); o }
    /// sqrt g g g X with raised indices: full contraction with Y - contract.
    pub fn raised(&self, x: &M2) -> M2 { scalar(&mul(&mul(&self.gi, x), &self.gi), &self.root()) }
    /// E^{a nu} of the operator ψ-bar gamma_a E^{a nu} d_nu ψ in variables where om drops out of the minimal term: [of the vielbeins, R of vielbeins, S^{ab} of vielbeins].
    pub fn vier(&self) -> [M2; 3] {
        let h2 = mul(&self.h, &self.h); let e = lin(&lin(&unit(), &self.h, -0.5), &h2, 0.125); let mut em = Z; em[0] = R::r(1.); em[1] = R::r(-2. * self.om);
        let f = mul(&mul(&e, &self.ric), &e); let f = scalar(&f, &em); let s = m2(|a, b| { let mut o = f[a][b]; if a == b { acc(&mut o, &self.r, -0.25); } o }); [e, scalar(&e, &self.r), mul(&s, &e)]
    }
    /// Scalar kinetic term: sqrt g [g^{ab}; R g^{ab}; S^{ab}], om explicit.
    pub fn kin(&self) -> [M2; 3] { let s = self.root(); let u = mul(&mul(&self.gi, &self.ric), &self.gi); let rg = scalar(&self.gi, &self.r); [scalar(&self.gi, &s), scalar(&rg, &s), scalar(&lin(&u, &rg, -0.25), &s)] }
}
fn trace(gi: &M2, a: &M2) -> S { let mut o = Z; for i in 0..4 { for j in 0..4 { acc(&mut o, &smul(&gi[i][j], &a[i][j]), 1.); } } o }
/// Coefficient of mask m of a series matrix.
pub fn part(a: &M2, m: usize) -> M { std::array::from_fn(|i| std::array::from_fn(|j| a[i][j][m].n())) }

/// Vertex "om - H_a - H_b" of the action -w R + Ric D(-nabla^2) Ric - R D R / 3 - R C(-nabla^2) R / 2: a number at w and six numbers each at the values of C and D.
/// Keys: F(Ka), F(Kb), F(P^2), F[Kb, Ka], F[Ka, P^2], F[Kb, P^2]; b - matrix element of -nabla^2 between h_a and h_b of order om.
#[derive(Clone, Copy, Debug)]
pub struct Act { pub w: N, pub c: [N; 6], pub d: [N; 6], pub b: N }
/// Index of F(z) for a mask: single ones and their complements have the same squared momentum.
fn val(m: usize) -> usize { match m { 2 | 5 => 0, 4 | 3 => 1, _ => 2 } }
pub fn action(p: &V, ka: &V, kb: &V, l: &Legs) -> Act { action_with(p, ka, kb, l, l.b.map_or(crate::num::O, |b| Back::new(p, ka, kb, &[l.a], &[l.a1]).b(0, b, l.b1))) }
/// The same with a ready element b (Back).
pub fn action_with(p: &V, ka: &V, kb: &V, l: &Legs, b: N) -> Act {
    let g = Geo::new(p, ka, kb, l); let sr = smul(&g.r, &g.root()); let ric = g.raised(&g.ric); let mut c = [R0; 6]; let mut d = [R0; 6];
    // A F(-nabla^2) A: Y = F A up to second order, then the contraction. F(z_m) A_m is on the right, everything else together with the metric is on the left: R C R and R D R are the same contraction, Ric D Ric has its own
    for m in [1usize, 2, 4] { let (mut x, mut y) = (Z, m2(|_, _| Z)); x[m] = g.r[m]; for a in 0..4 { for b in 0..4 { y[a][b][m] = g.ric[a][b][m]; } } let (bx, by) = (g.boxs(&x), g.boxt(&y)); let v = val(m); let t = sr[7 ^ m] * x[m]; c[v] = c[v] + t; d[v] = d[v] + contract(&ric, &y, m);
        for n in [1usize, 2, 4] { if n != m { let i = pairkey(n, m); let k = n | m; c[i] = c[i] + sr[7 ^ k] * bx[k]; d[i] = d[i] + contract(&ric, &by, k); } } }
    for m in [3usize, 5, 6] { let v = val(m); c[v] = c[v] + sr[7 ^ m] * g.r[m]; d[v] = d[v] + contract(&ric, &g.ric, m); }
    for (d, c) in d.iter_mut().zip(&c) { *d = *d + c.k(-1. / 3.); }
    Act { w: (-sr[7]).n(), c: c.map(|c| c.k(-0.5).n()), d: d.map(R::n), b }
}
/// Contraction u y at mask 7, when only mask m is taken from y.
fn contract(u: &M2, y: &M2, m: usize) -> R { let mut o = R0; for a in 0..4 { for b in 0..4 { o.axpy(u[a][b][7 ^ m], y[a][b][m]); } } o }
/// -nabla^2 on the background of om alone between waves: h_ab = e^{2 om} H. The background and the left half do not depend on the second wave and are computed once for all pairs.
pub struct Back { u: Vec<M2> }
impl Back {
    fn low(x: &M, y: Option<&M>, m: usize) -> M2 { m2(|i, j| { let mut o = Z; o[m] = R::of(x[i][j]); o[m | 1] = R::of(x[i][j]).k(2.) + y.map_or(R0, |y| R::of(y[i][j])); o }) }
    pub fn new(p: &V, ka: &V, kb: &V, a: &[&M], a1: &[Option<&M>]) -> Back { let zero = [[crate::num::O; 4]; 4]; let bg = Geo::new(p, ka, kb, &Legs { a: &zero, b: None, a1: None, b1: None }); Back { u: a.iter().zip(a1).map(|(a, a1)| bg.raised(&bg.boxt(&Back::low(a, *a1, 2)))).collect() } }
    pub fn b(&self, i: usize, b: &M, b1: Option<&M>) -> N { let y = Back::low(b, b1, 4); (contract(&self.u[i], &y, 4) + contract(&self.u[i], &y, 5)).n() }
}
/// F[z_{n|m}, z_m]: the pair of squared momenta before and after the action of wave n.
fn pairkey(n: usize, m: usize) -> usize { let (a, b) = (val(n | m), val(m)); match (a.min(b), a.max(b)) { (0, 1) => 3, (0, 2) => 4, (1, 2) => 5, _ => unreachable!() } }
