//! Exact loops with one graviton line (exact for phi, spin for ψ and Yukawa) for four sets of modes at once: the vertices and chains are the same as in exact::Field and spin::Tab.
//! The amplitude is linear in each mode, so the modes of one end are summed with the graviton line in advance: instead of 18 pairs, 6 modes of the other end, separately with the value and with the rate of the line. The momenta are common to all sets.
use super::{exact, spin, *};
const L: usize = 4;
type R = [f64; L]; type Q4 = [R; 4]; type T4 = [Q4; 2]; type H4 = [R; 16];
const Z: R = [0.; L]; const NO: T4 = [[Z; 4]; 2]; const TOP: usize = 4; const N: usize = 1 << TOP; const PAIRS: usize = 81;
#[inline(always)] fn add_to(o: &mut R, a: &R, b: &R) { for i in 0..L { o[i] = a[i].mul_add(b[i], o[i]); } }
#[inline(always)] fn sub_to(o: &mut R, a: &R, b: &R) { for i in 0..L { o[i] = (-a[i]).mul_add(b[i], o[i]); } }
#[inline(always)] fn acc1(o: &mut R, c: f64, a: &R) { for i in 0..L { o[i] = c.mul_add(a[i], o[i]); } }
#[inline(always)] fn acc(o: &mut T4, c: f64, a: &T4) { for i in 0..2 { for k in 0..4 { acc1(&mut o[i][k], c, &a[i][k]); } } }
/// o += a b, quaternions.
#[inline(always)] fn mac(o: &mut Q4, a: &Q4, b: &Q4) {
    let mut s = *o; add_to(&mut s[0], &a[0], &b[0]); sub_to(&mut s[0], &a[1], &b[1]); sub_to(&mut s[0], &a[2], &b[2]); sub_to(&mut s[0], &a[3], &b[3]); add_to(&mut s[1], &a[0], &b[1]); add_to(&mut s[1], &a[1], &b[0]); add_to(&mut s[1], &a[2], &b[3]); sub_to(&mut s[1], &a[3], &b[2]);
    add_to(&mut s[2], &a[0], &b[2]); sub_to(&mut s[2], &a[1], &b[3]); add_to(&mut s[2], &a[2], &b[0]); add_to(&mut s[2], &a[3], &b[1]); add_to(&mut s[3], &a[0], &b[3]); add_to(&mut s[3], &a[1], &b[2]); sub_to(&mut s[3], &a[2], &b[1]); add_to(&mut s[3], &a[3], &b[0]); *o = s;
}
/// Odd times odd or times even (odd and turn) and even times even.
#[inline(always)] fn cross(o: &mut T4, a: &T4, b: &T4) { mac(&mut o[0], &a[0], &b[1]); mac(&mut o[1], &a[1], &b[0]); }
#[inline(always)] fn even(o: &mut T4, a: &T4, b: &T4) { mac(&mut o[0], &a[0], &b[0]); mac(&mut o[1], &a[1], &b[1]); }
fn wide(v: &V4) -> T4 { slash(v).map(|q| q.map(|x| [x; L])) }
/// Component along the axis.
fn part(o: &T4, ax: usize) -> R { std::array::from_fn(|i| 0.5 * (o[0][ax][i] + if ax == 0 { o[1][0][i] } else { -o[1][ax][i] })) }
fn sum(a: &R) -> f64 { a.iter().sum() }
/// Subsets of b from b itself to the empty one.
#[inline(always)] fn subs(b: usize) -> impl Iterator<Item = usize> { let mut t = Some(b); std::iter::from_fn(move || { let x = t?; t = if x == 0 { None } else { Some((x - 1) & b) }; Some(x) }) }
/// Numbers of pairs of disjoint masks (state, absorbed legs): ternary numbers.
const AT: [[usize; N]; N] = { let mut o = [[usize::MAX; N]; N]; let mut a = 0; while a < N { let mut b = 0; while b < N { if a & b == 0 { let (mut s, mut p, mut i) = (0, 1, 0); while i < TOP { s += p * ((a >> i & 1) + 2 * (b >> i & 1)); p *= 3; i += 1; } o[a][b] = s; } b += 1; } a += 1; } o };
/// Exactly one end of the graviton line is absorbed, legs 0 and 1: only there is there a field line.
#[inline(always)] fn open(a: usize) -> bool { (a & 1 != 0) != (a & 2 != 0) }
/// A vertex without corrections depends on the field momentum linearly: slash(half k) + base. full is e^{-h}.
struct Ground { n: usize, k: [V4; N], half: [H4; N], full: [H4; N], base: [T4; N] }
/// Working memory of one thread: pairs of masks by AT.
struct Room { g: Ground, sym: [H4; N], grad: [[[R; 6]; 4]; N], k: [V4; N], z: [f64; N], d: [T4; PAIRS], d2: [T4; PAIRS], sz: [T4; PAIRS], sy: [T4; PAIRS], /** signs of gamma^{ijn} */ sign: [[f64; 4]; 2] }
/// Index pairs (j, n) of the antisymmetric part and the triples CYCLE through them: [(i, pair, sign); 3].
const PAIR: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
const TRIPLE: [[(usize, usize, f64); 3]; 4] = [[(1, 5, 1.), (2, 4, -1.), (3, 3, 1.)], [(0, 5, 1.), (2, 2, -1.), (3, 1, 1.)], [(0, 4, 1.), (1, 2, -1.), (3, 0, 1.)], [(0, 3, 1.), (1, 1, -1.), (2, 0, 1.)]];
/// Poles per one pass over the chains and by number for each.
const POLES: usize = 8; type Each = [f64; POLES];
/// Pass over all chains of states from a: o is (-1)^k d2 .. d2 along the chain (None means no step yet), g is the product of 1 / (z + m) over its states.
struct Steps<'a> { d2: &'a [T4; PAIRS], gr: &'a [Each; N], /** c m for Z and for Y */ c: &'a [Each; 2], mass: bool, a: usize, last: usize }
impl Steps<'_> {
    #[inline(always)]
    fn put(&self, at: usize, o: &T4, g: &Each, sz: &mut [T4; PAIRS], sy: &mut [T4; PAIRS]) { let to = AT[self.a][at ^ self.a]; let w = |c: &Each| { let mut s = [0.; 4]; for i in 0..4 { s[i] = c[i] * g[i] + c[i + 4] * g[i + 4]; } s[0] + s[1] + s[2] + s[3] }; acc(&mut sz[to], w(&self.c[0]), o); if self.mass { acc(&mut sy[to], w(&self.c[1]), o); } }
    fn walk(&self, at: usize, o: Option<&T4>, g: &Each, sz: &mut [T4; PAIRS], sy: &mut [T4; PAIRS]) {
        for t in subs(self.last ^ at) { if t == 0 { continue; } let d = &self.d2[AT[at][t]]; let b = at | t; let mut h = [0.; POLES]; for i in 0..POLES { h[i] = -g[i] * self.gr[b][i]; }
            let x; let x = match o { Some(o) => { let mut y = NO; even(&mut y, d, o); x = y; &x } None => d }; self.put(b, x, &h, sz, sy); if b != self.last { self.walk(b, Some(x), &h, sz, sy); } }
    }
}
impl Room {
    fn new() -> Box<Room> { let unit = |a: usize| -> V4 { std::array::from_fn(|i| (i == a) as u8 as f64) }; let mut sign = [[0.; 4]; 2]; for (m, c) in CYCLE.iter().enumerate() { let g = turn(&slash(&unit(c[0])), &odd(&slash(&unit(c[1])), &slash(&unit(c[2])))); for b in 0..2 { sign[b][m] = 0.25 * g[b][m]; } }
        let h = [[Z; 16]; N]; let p = [NO; PAIRS]; Box::new(Room { g: Ground { n: 1, k: [[0.; 4]; N], half: h, full: h, base: [NO; N] }, sym: h, grad: [[[Z; 6]; 4]; N], k: [[0.; 4]; N], z: [0.; N], d: p, d2: p, sz: p, sy: p, sign }) }
    /// Legs: sets of modes and momentum. spin means the ψ vertices are needed too.
    fn legs(&mut self, legs: &[(H4, V4)], spin: bool) {
        let n = 1usize << legs.len(); let g = &mut self.g; g.n = n; for b in 0..n { g.k[b] = std::array::from_fn(|i| legs.iter().enumerate().filter(|(j, _)| b >> j & 1 == 1).map(|(_, l)| l.1[i]).sum()); }
        // sum of products over permutations: the first leg is any; symmetric
        let s = &mut self.sym; s[0] = std::array::from_fn(|i| [ID[i]; L]); for b in 1..n { let mut o = [Z; 16]; for (j, (h, _)) in legs.iter().enumerate() { if b >> j & 1 == 1 { let p = &s[b ^ 1 << j]; for a in 0..4 { for c in a..4 { for m in 0..4 { add_to(&mut o[4 * a + c], &h[4 * a + m], &p[4 * m + c]); } } } } } for a in 0..4 { for c in 0..a { o[4 * a + c] = o[4 * c + a]; } } s[b] = o; }
        const FACT: [f64; 5] = [1., 1., 2., 6., 24.]; let power = |b: usize, c: f64, s: &H4| -> H4 { let m = b.count_ones() as usize; let f = c.powi(m as i32) / FACT[m]; s.map(|x| x.map(|x| f * x)) }; for b in 0..n { g.full[b] = power(b, -1., &s[b]); g.half[b] = power(b, -0.5, &s[b]); } if !spin { return; }
        // connection: ¼ E_a^m E_b^n d_m e_nc gamma^{abc}, E = e^{-h/2}, e = e^{h/2}; grad[u][m] is the antisymmetric part of the sum E d_m e over all legs u
        for b in 0..n { let t = &g.k[b]; let e = &g.half[b]; let v: Q4 = std::array::from_fn(|i| { let mut o = Z; for m in 0..4 { acc1(&mut o, 0.5 * t[m], &e[4 * i + m]); } o }); g.base[b] = [v, [v[0], v[1].map(|x| -x), v[2].map(|x| -x), v[3].map(|x| -x)]]; if b.count_ones() < 2 { continue; }
            let mut o = [[Z; 6]; 4]; let mut a = (b - 1) & b; while a != 0 { let (x, y, d) = (&g.half[b ^ a], power(a, 0.5, &s[a]), &g.k[a]); for (q, (j, l)) in PAIR.iter().enumerate() { let mut w = Z; for m in 0..4 { add_to(&mut w, &x[4 * j + m], &y[4 * m + l]); sub_to(&mut w, &x[4 * l + m], &y[4 * m + j]); } for m in 0..4 { acc1(&mut o[m][q], d[m], &w); } } a = (a - 1) & b; } self.grad[b] = o;
            let mut axial = [Z; 4]; for s in subs(b) { let u = b ^ s; if u.count_ones() < 2 { continue; } let (e, w) = (&g.half[s], &self.grad[u]); for (m, t) in TRIPLE.iter().enumerate() { for (i, q, f) in t { for l in 0..4 { let x = w[l][*q].map(|x| f * x); add_to(&mut axial[m], &e[4 * i + l], &x); } } } }
            for i in 0..2 { for m in 0..4 { acc1(&mut g.base[b][i][m], self.sign[i][m], &axial[m]); } } }
    }
    fn moved(&mut self, s: &V4) { for b in 0..self.g.n { self.k[b] = std::array::from_fn(|i| self.g.k[b][i] + s[i]); self.z[b] = dot(&self.k[b], &self.k[b]); } }
    /// Amplitude of ψ from momentum s to the end: [kinetics, Yukawa][value, rate]; all legs are absorbed. mass says whether Yukawa is needed.
    fn psi(&mut self, p: &Point, act: &spin::Act, poles: &[[f64; 3]], s: &V4, mass: bool) -> [[T4; 2]; 2] {
        self.moved(s); let Room { g, k, z, d, d2, sz, sy, .. } = self; let n = g.n; let last = n - 1; let live = |a: usize| a == 0 || open(a); let goal = |a: usize| a == last || open(a);
        for a in 0..n { d[AT[a][0]] = wide(&k[a]); for b in subs(last ^ a) { if b == 0 { continue; } let mut o = g.base[b]; let e = &g.half[b]; for i in 0..4 { let mut v = Z; for m in 0..4 { acc1(&mut v, k[a][m], &e[4 * i + m]); } for l in 0..L { o[0][i][l] += v[l]; o[1][i][l] += if i == 0 { v[l] } else { -v[l] }; } } d[AT[a][b]] = o; } }
        if !poles.is_empty() {
            for a in 0..n { for b in subs(last ^ a) { if b == 0 { continue; } let mut o = NO; for t in subs(b) { cross(&mut o, &d[AT[a | b ^ t][t]], &d[AT[a][b ^ t]]); } d2[AT[a][b]] = o; } }
            for a in (0..n).filter(|a| live(*a)) { for b in subs(last ^ a) { sz[AT[a][b]] = NO; sy[AT[a][b]] = NO; } }
            // resolvent 1 / (D^2 + m) from state a: the chains of d2 steps do not depend on the pole, only the product 1 / (z + m) along the chain does
            for poles in poles.chunks(POLES) { let m: Each = std::array::from_fn(|i| poles.get(i).map_or(1., |p| p[0])); let c: [Each; 2] = std::array::from_fn(|k| std::array::from_fn(|i| poles.get(i).map_or(0., |p| p[1 + k]))); let gr: [Each; N] = std::array::from_fn(|b| if b < n { m.map(|m| 1. / (z[b] + m)) } else { [0.; POLES] });
                for a in (0..n).filter(|a| live(*a)) { let all = Steps { d2, gr: &gr, c: &c, mass, a, last }; let mut one = NO; for q in &mut one { q[0] = [1.; L]; } all.put(a, &one, &gr[a], sz, sy); all.walk(a, None, &gr[a], sz, sy); } }
        }
        // vertex of the whole action: state a absorbs legs b
        let all = 1. + act.z.iter().map(|x| x.0).sum::<f64>(); let kin = !act.z.is_empty(); let ker = |a: usize, b: usize| -> T4 { let mut o = NO; if !kin { return d[AT[a][b]]; } for t in subs(b) { cross(&mut o, &d[AT[a | b ^ t][t]], &sz[AT[a][b ^ t]]); } let e = &d[AT[a][b]]; for i in 0..2 { for q in 0..4 { for l in 0..L { o[i][q][l] = all * e[i][q][l] - o[i][q][l]; } } } o };
        let of = |l: &[(f64, f64)], z: f64| l.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>(); let none = [NO; 2]; let (mut f0, mut f1) = ([none; N], [none; N]); let mut out = [none; 2];
        for a in 1..n { if !goal(a) { continue; } let (mut s0, mut s1) = (none, none);
            for b in subs(a) { let r = a ^ b; if b == 0 || !live(r) { continue; } let v = ker(r, b); if r == 0 { acc(&mut s0[0], 1., &v); if mass && !poles.is_empty() { acc(&mut s1[0], -1., &sy[AT[0][b]]); } continue; }
                for i in 0..2 { cross(&mut s0[i], &v, &f0[r][i]); } if mass { for i in 0..2 { cross(&mut s1[i], &v, &f1[r][i]); if !poles.is_empty() { let mut y = NO; even(&mut y, &sy[AT[r][b]], &f0[r][i]); acc(&mut s1[i], -1., &y); } } } }
            if a == last { out = [s0, s1]; break; }
            let z = z[a].max(1e-12); let f = fermi(p.a, 0., z); let x = D(1. / (f.0 * z) + of(&act.z, z), -f.1 / (f.0 * f.0 * z)); let inv = D(1. / x.0, -x.1 / (x.0 * x.0)); let g0 = inv.k(1. / z); let g1 = (inv * inv).k(-(1. + of(&act.y, z)) / z); let ks = wide(&k[a]);
            let line = |s: &[T4; 2], g: D, o: &mut [T4; 2]| { let mut c = none; for i in 0..2 { cross(&mut c[i], &ks, &s[i]); } acc(&mut o[0], -g.0, &c[0]); acc(&mut o[1], -g.1, &c[0]); acc(&mut o[1], -g.0, &c[1]); };
            line(&s0, g0, &mut f0[a]); if mass { let o = &mut f1[a]; line(&s1, g0, o); acc(&mut o[0], -g1.0, &s0[0]); acc(&mut o[1], -g1.1, &s0[0]); acc(&mut o[1], -g1.0, &s0[1]); } }
        out
    }
    /// The same for phi: [value, rate]. ends is the first-order coefficient in the momenta of the ends: these vectors stand in their place, and the field enters (and leaves, if to) with zero momentum s.
    fn phi(&mut self, p: &Point, act: &exact::Act, s: &V4, ends: Option<(V4, Option<V4>)>) -> [R; 2] {
        self.moved(s); if let Some((from, to)) = ends { self.k[0] = from; if let Some(to) = to { self.k[self.g.n - 1] = to; } } let Room { g, k, z, .. } = self; let n = g.n; let last = n - 1; let mut d = [Z; PAIRS]; let live = |a: usize| a == 0 || open(a);
        for a in 0..n { for b in subs(last ^ a) { if b == 0 { continue; } let (e, to, from) = (&g.full[b], &k[a | b], &k[a]); let mut o = Z; for i in 0..4 { let mut v = Z; for m in 0..4 { acc1(&mut v, from[m], &e[4 * i + m]); } acc1(&mut o, to[i], &v); } d[AT[a][b]] = o; } }
        let all = 1. + act.z.iter().map(|x| x.0).sum::<f64>(); let mut v = d.map(|x| x.map(|x| all * x));
        for (c, m) in &act.z { let gr: [f64; N] = std::array::from_fn(|b| if b < n { 1. / (z[b] + m) } else { 0. }); for a in (0..n).filter(|a| live(*a)) { let mut x = [Z; N]; x[0] = [gr[a]; L]; for b in 1..n { if b & a != 0 { continue; } let mut o = Z; for t in subs(b) { if t != 0 { sub_to(&mut o, &d[AT[a | b ^ t][t]], &x[b ^ t]); } } x[b] = o.map(|x| x * gr[a | b]); acc1(&mut v[AT[a][b]], c * m * m, &x[b]); } } }
        let mut y = [[Z; 2]; N]; for a in 1..n { if a != last && !open(a) { continue; } let mut s = [v[AT[0][a]], Z]; for b in subs(a) { let r = a ^ b; if b == 0 || !open(r) { continue; } for i in 0..2 { add_to(&mut s[i], &v[AT[r][b]], &y[r][i]); } } if a == last { return s; }
            // propagation: regulator without Z, as in the loops
            let z = z[a].max(1e-12); let b = bose(p.a, 0., z); let r = D(1. / b.0 - z, -b.1 / (b.0 * b.0)); let k = D(z * (1. + act.z.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>()), 0.) + r; let g = D(1. / k.0, -k.1 / (k.0 * k.0)); for l in 0..L { y[a][0][l] = -g.0 * s[0][l]; y[a][1][l] = -(g.0 * s[1][l] + g.1 * s[0][l]); } }
        unreachable!()
    }
}
/// Poles of both functions: [m, c m for Z, c m for Y].
fn poles(act: &spin::Act) -> Vec<[f64; 3]> { let mut m: Vec<f64> = act.z.iter().chain(&act.y).map(|x| x.1).collect(); m.sort_by(f64::total_cmp); m.dedup(); let c = |l: &[(f64, f64)], m: f64| l.iter().filter(|x| x.1 == m).map(|x| x.0).sum::<f64>() * m; m.into_iter().map(|m| [m, c(&act.z, m), c(&act.y, m)]).collect() }
/// Modes of the two ends of the graviton line and its weight: value and rate of the line in the set.
struct Pack { a: H4, b: H4, g: [R; 2] }
impl Pack {
    fn of(list: &[(M4, M4, D)]) -> Vec<Pack> { list.chunks(L).map(|c| { let col = |f: &dyn Fn(&(M4, M4, D)) -> f64| -> R { std::array::from_fn(|l| c.get(l).map_or(0., f)) }; Pack { a: std::array::from_fn(|i| col(&|x| x.0[i])), b: std::array::from_fn(|i| col(&|x| x.1[i])), g: [col(&|x| x.2.0), col(&|x| x.2.1)] } }).collect() }
    /// Line between modes a (output) and b: for a diagonal one by modes, otherwise the modes a are summed with it.
    fn line(mat: &Mat, a: &[M4; 6], b: &[M4; 6], diagonal: bool) -> Vec<Pack> {
        let mut o = vec![]; for j in 0..6 { if diagonal { if mat[j][j].0 != 0. || mat[j][j].1 != 0. { o.push((a[j], b[j], mat[j][j])); } continue; } let mix = |f: &dyn Fn(&D) -> f64| -> M4 { let mut m = [0.; 16]; for i in 0..6 { let c = f(&mat[i][j]); if c != 0. { for k in 0..16 { m[k] += c * a[i][k]; } } } m }; let (x, y) = (mix(&|d| d.0), mix(&|d| d.1)); if x.iter().chain(&y).any(|x| *x != 0.) { o.push((x, b[j], D(1., 0.))); o.push((y, b[j], D(0., 1.))); } } Pack::of(&o)
    }
    /// Rate of the product of the line with the amplitude.
    fn rate(&self, a: &[T4; 2]) -> T4 { let mut o = NO; for i in 0..2 { for k in 0..4 { for l in 0..L { o[i][k][l] = self.g[0][l] * a[1][i][k][l] + self.g[1][l] * a[0][i][k][l]; } } } o }
    fn rate1(&self, a: &[R; 2]) -> f64 { (0..L).map(|l| self.g[0][l] * a[1][l] + self.g[1][l] * a[0][l]).sum() }
}
fn axis(ax: usize, x: f64) -> V4 { std::array::from_fn(|i| if i == ax { x } else { 0. }) }
/// Axes of the field momentum and their weights. The point q lies in the plane of axes 2 and 3, so swapping axes 0 and 1 maps the graviton line and the external wave into themselves, except WAVES[1] (the sign of the wave enters twice): these axes give equal amounts.
fn axes(wave: usize) -> &'static [(usize, f64)] { if wave == 1 { &[(0, 1.), (1, 1.), (2, 1.), (3, 1.)] } else { &[(0, 2.), (2, 1.), (3, 1.)] } }
fn flat(m: &M4) -> H4 { m.map(|x| [x; L]) }
/// Actions whose loops are needed; None means do not compute.
pub type Acts<'a> = (Option<&'a exact::Act>, Option<&'a spin::Act>);
/// Contribution of a point: phi as exact::loops_of, ψ as spin::loops_of.
pub type Part = ([f64; 3], [f64; 8]);
const H: f64 = 0.8660254037844386;
/// Graviton line at the points q: itself and with one external leg +p or -p. It does not depend on the corrections to the fields, and takes more time than the field chains, so it is computed once for all passes.
pub struct Lines { pub l: f64, /** points and weights */ pub pts: Vec<(V4, f64)>, /** needed: one h, two h */ want: (bool, bool), /** [point][mode] */ own: Vec<[D; 6]>, /** [point]: waves, leg +p and -p, pairs of modes with a nonzero vertex in a row */ side: Vec<Vec<D>> }
/// Pairs of modes (output, input) for which the vertex with the external wave is not zero.
fn coupled(wave: usize) -> impl Iterator<Item = (usize, usize)> { (0..36).map(|n| (n / 6, n % 6)).filter(move |(a, b)| ODD[wave] ^ ODD[*a] ^ ODD[*b] == 0) }
impl Lines {
    fn waves((one, two): (bool, bool)) -> impl Iterator<Item = (usize, f64)> { WAVES.into_iter().filter(move |(w, _)| two || one && *w == 5) }
    pub fn new(p: &Point, want: (bool, bool), l: f64, pts: Vec<(V4, f64)>, threads: usize) -> Lines {
        let v = Verts::new(); let ps = std::slice::from_ref(p); let got = loops::quick::spread(pts.len(), threads, |i| { let q = &pts[i].0; let held = [three_held(&v, ps, Rate::Full, l, q), three_held(&v, ps, Rate::Full, -l, q), vec![]]; let mut own = [D(0., 0.); 6]; let mut side = vec![];
            for (wave, _) in Lines::waves(want) { let lp = Loop::by(&v, ps, &[0.], Rate::Full, &held, wave, l, q); let d = lp.line(0, 0, &[]); own = std::array::from_fn(|a| d[a][a]); for e in [1, -1] { let m = lp.line(0, -e, &[e]); side.extend(coupled(wave).map(|(a, b)| m[a][b])); } } (own, side) });
        let (own, side) = got.into_iter().unzip(); Lines { l, pts, want, own, side }
    }
    /// Grid of exact::loops_of at leg momentum l and upper up.
    pub fn mesh(p: &Point, want: (bool, bool), l: f64, up: f64, (nr, na): (usize, usize), threads: usize) -> Lines { Lines::new(p, want, l, mesh_to(l, up, nr, na), threads) }
    /// One h at p -> 0 for all upper limits at once: segment boundaries pass through each, sums are at.
    pub fn low(p: &Point, l: f64, ups: &[f64], (nr, na): (usize, usize), threads: usize) -> Lines { Lines::new(p, (true, false), l, mesh_by(l, ups.iter().copied().fold(0., f64::max), ups, nr, na), threads) }
    /// The same at p -> 0 together with the vertex with two h.
    pub fn low_both(p: &Point, l: f64, ups: &[f64], (nr, na): (usize, usize), threads: usize) -> Lines { Lines::new(p, (true, true), l, mesh_by(l, ups.iter().copied().fold(0., f64::max), ups, nr, na), threads) }
    /// Sum c * line of several states at the same points: the line enters the loops linearly, so the loops of it are the same sum of loops.
    pub fn sum(list: &[(&Lines, f64)]) -> Lines {
        let a = list[0].0; assert!(list.iter().all(|(b, _)| a.l == b.l && a.want == b.want && a.pts == b.pts), "lines at different points"); let zero = || D(0., 0.);
        let mut o = Lines { l: a.l, pts: a.pts.clone(), want: a.want, own: vec![std::array::from_fn(|_| zero()); a.own.len()], side: a.side.iter().map(|s| (0..s.len()).map(|_| zero()).collect()).collect() };
        for (b, c) in list { let add = |x: &mut D, y: &D| *x = D(x.0 + c * y.0, x.1 + c * y.1); for (x, y) in o.own.iter_mut().flatten().zip(b.own.iter().flatten()) { add(x, y); } for (x, y) in o.side.iter_mut().flatten().zip(b.side.iter().flatten()) { add(x, y); } } o
    }
    pub fn bytes(&self) -> usize { self.pts.len() * size_of::<(V4, f64, [D; 6], Vec<D>)>() + self.side.iter().map(|s| s.len() * size_of::<D>()).sum::<usize>() }
}
/// Loops at the points of the blank.
pub fn loops(p: &Point, (f, s): Acts, lines: &Lines, threads: usize) -> Vec<Part> {
    let ms = s.map_or(vec![], poles); let e = [1i32, -1]; let l = lines.l; let (one, two) = lines.want;
    loops::quick::spread(lines.pts.len(), threads, |i| { let (q, w) = &lines.pts[i]; let mut o: Part = Default::default(); let mut room = Room::new(); let m = [-1., 0., 1.].map(|n| modes(dir(&add(q, n * l)).0)); let mut side = &lines.side[i][..];
        for (wave, share) in Lines::waves(lines.want) { let h = &modes([0., 1.])[wave]; let of = coupled(wave).count(); let (now, rest) = side.split_at(2 * of); side = rest; if h.iter().all(|x| *x == 0.) { continue; }
            // leg n on the graviton line: output with momentum -(q - n p)
            let line = |n: Option<i32>| -> (Vec<Pack>, V4) { let mut mat = [[D(0., 0.); 6]; 6]; match n { None => for a in 0..6 { mat[a][a] = lines.own[i][a]; }, Some(n) => { let from = if n == 1 { 0 } else { of }; for ((a, b), x) in coupled(wave).zip(&now[from..]) { mat[a][b] = *x; } } } let start = -n.unwrap_or(0); (Pack::line(&mat, &m[(start + 1) as usize], &m[1], n.is_none()), add(q, start as f64 * l).map(|x| -x)) }; let ext = |n: i32| (flat(h), [0., 0., 0., n as f64 * l]);
            // hh: legs +p and -p on the field or on the graviton, except both on the graviton
            if two { let to = (wave == 5) as usize; for (on, off) in [(None, &e[..]), (Some(1), &e[1..]), (Some(-1), &e[..1])] { let (packs, back) = line(on); for k in &packs { let mut legs = vec![(k.a, back), (k.b, *q)]; legs.extend(off.iter().map(|n| ext(*n))); room.legs(&legs, s.is_some()); let c = w * share * 0.5;
                if let Some(s) = s { let eps = 1e-6; let [a, y] = room.psi(p, s, &ms, &[0.; 4], true); let y = k.rate(&y); o.1[4 + 2 * to] += c * 0.5 * (sum(&y[0][0]) + sum(&y[1][0])); let a = k.rate(&a); for &(ax, n) in axes(wave) { let b = k.rate(&room.psi(p, s, &ms, &axis(ax, eps), false)[0]); o.1[5 + 2 * to] += n * c * 0.25 / eps * (sum(&part(&b, ax)) - sum(&part(&a, ax))); } }
                if let Some(f) = f { for &(ax, n) in axes(wave) { let e = axis(ax, 1.); o.0[1 + to] += n * c * 0.25 * k.rate1(&room.phi(p, f, &[0.; 4], Some((e, Some(e))))); } } } } }
            // one h: the field arrives with s -> 0 and leaves with p
            if one && wave == 5 { for (on, sg) in [(None, 1), (None, -1), (Some(1), 1), (Some(-1), -1)] { let (packs, back) = line(on); for k in &packs { let mut legs = vec![(k.a, back), (k.b, *q)]; if on.is_none() { legs.push(ext(sg)); } room.legs(&legs, s.is_some()); let c = 0.25 * w;
                if let Some(s) = s { let eps = 1e-5 * l; let [a, y] = room.psi(p, s, &ms, &[0.; 4], true); let y = k.rate(&y); o.1[0] += c * 0.5 * (sum(&y[0][0]) + sum(&y[1][0])); let a = k.rate(&a); o.1[1] += c * sum(&part(&a, 3)) / (-0.25 * H * l * sg as f64);
                    for &(ax, n) in axes(wave) { let b = k.rate(&room.psi(p, s, &ms, &axis(ax, eps), false)[0]); let d = n * (sum(&part(&b, ax)) - sum(&part(&a, ax))) / eps; if ax == 3 { o.1[2] += c * d / (-0.5 * H); } else { o.1[3] += c * d / 3. / (H / 6.); } } }
                if let Some(f) = f { o.0[0] -= c * k.rate1(&room.phi(p, f, &[0.; 4], Some((axis(3, sg as f64), None)))) / (l * h[15]); } } } } }
        o })
}
/// Fields without h at momentum l at the points q: [phi, Yukawa, ψ], as exact::field_of and spin::field_of.
pub fn fields(p: &Point, (f, s): Acts, l: f64, pts: &[(V4, f64)], threads: usize) -> Vec<[f64; 3]> {
    let small = l < 1e-2; let ms = s.map_or(vec![], poles); let eps = 1e-5;
    loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let g = line(p, dot(q, q), Rate::Full); let mut o = [0.; 3]; let mut room = Room::new();
        // swapping the ends of the line is q -> -q, so the amplitude is even in q_3 and points with q_3 > 0 are enough
        let list: Vec<(M4, M4, D)> = modes(dir(q).0).iter().enumerate().map(|(a, m)| (*m, *m, g[(a == 5) as usize])).collect(); for k in &Pack::of(&list) { room.legs(&[(k.a, q.map(|x| -x)), (k.b, *q)], s.is_some());
            if let Some(s) = s { let at = if small { [0.; 4] } else { axis(3, l) }; let [a, y] = room.psi(p, s, &ms, &at, true); let y = k.rate(&y); o[1] += 0.25 * w * (sum(&y[0][0]) + sum(&y[1][0])); o[2] += 0.5 * w * if small { (0..4).map(|ax| [1., -1.].iter().map(|x| 0.125 * x / eps * sum(&part(&k.rate(&room.psi(p, s, &ms, &axis(ax, x * eps), false)[0]), ax))).sum::<f64>()).sum::<f64>() } else { sum(&part(&k.rate(&a), 3)) / l }; }
            if let Some(f) = f { o[0] += 0.5 * w * if small { (0..4).map(|ax| { let e = axis(ax, 1.); 0.25 * k.rate1(&room.phi(p, f, &[0.; 4], Some((e, Some(e))))) }).sum::<f64>() } else { k.rate1(&room.phi(p, f, &axis(3, l), None)) / (l * l) }; } }
        o })
}
/// Sum over points.
pub fn total<const M: usize>(o: impl Iterator<Item = [f64; M]>) -> [f64; M] { o.fold([0.; M], |o, x| std::array::from_fn(|i| o[i] + x[i])) }
#[cfg(test)]
mod tests { use super::*; use crate::direct::kernel::tests::own;
    fn acts() -> (exact::Act, spin::Act) { (exact::Act { z: vec![(-0.03, 0.8), (0.05, 20.)] }, spin::Act { z: vec![(0.06, 3.), (-0.02, 20.)], y: vec![(-0.05, 1.), (0.04, 20.)] }) }
    fn near(a: f64, b: f64, e: f64, s: &str) { assert!((a - b).abs() < e * (1e-3 + b.abs()), "{s}: {a} {b}"); }
    /// Fields without h are even in q_3: the grid takes only q_3 > 0.
    #[test]
    fn mirror() { let p = own(); let (f, s) = acts(); for l in [1e-3, 0.7] { let [a, b] = [0.9, -0.9].map(|q| fields(&p, (Some(&f), Some(&s)), l, &[([0., 0., 0.6, q], 1.)], 1)[0]); for i in 0..3 { near(a[i], b[i], 1e-9, "reflection"); } } }
    /// Poles with different M do not mix: the response to small Z and Y with three different M is the sum of the responses to each separately, and a pole split into two with the same M is the same pole.
    #[test]
    fn poles_apart() {
        let p = own(); let e = 1e-5; let lines = Lines::mesh(&p, (true, true), 0.7, 6., (1, 2), 4); let run = |f: &[(f64, f64)], z: &[(f64, f64)], y: &[(f64, f64)]| -> Vec<f64> { let (f, s) = (exact::Act { z: f.to_vec() }, spin::Act { z: z.to_vec(), y: y.to_vec() }); let acts = (Some(&f), Some(&s)); let o = loops(&p, acts, &lines, 4); let x = total(o.iter().map(|x| x.0)); let y = total(o.iter().map(|x| x.1)); let g = total(fields(&p, acts, 0.7, &lines.pts, 4).into_iter()); x.into_iter().chain(y).chain(g).collect() };
        let base = run(&[], &[], &[]); let (a, b, c) = ((e, 0.5), (-2. * e, 3.), (1.5 * e, 20.)); let all = run(&[a, b], &[a, b], &[c, b]); let parts = [run(&[a], &[a], &[]), run(&[b], &[b], &[]), run(&[], &[], &[c]), run(&[], &[], &[b])]; let halves = run(&[(0.5 * e, 0.5), b, (0.5 * e, 0.5)], &[b, a], &[b, (e, 20.), (0.5 * e, 20.)]);
        for i in 0..base.len() { let (x, y) = ((all[i] - base[i]) / e, parts.iter().map(|x| (x[i] - base[i]) / e).sum::<f64>()); near(x, y, 2e-3, &format!("quantity {i}")); near(halves[i], all[i], 1e-9, &format!("halves, quantity {i}")); } assert!(all.iter().zip(&base).filter(|(x, y)| (*x - *y).abs() > 1e-4 * e).count() > 10);
    }
    /// Four legs of general form: two internal modes and external +p, -p.
    fn room() -> Box<Room> { let q = [0., 0., 0.6, 0.8]; let m = modes(dir(&q).0); let h = flat(&modes([0., 1.])[4]); let k = &Pack::of(&(0..4).map(|i| (m[i], m[i], D(1., 0.5))).collect::<Vec<_>>())[0]; let mut r = Room::new(); r.legs(&[(k.a, q.map(|x| -x)), (k.b, q), (h, [0., 0., 0., 0.7]), (h, [0., 0., 0., -0.7])], true); r }
    /// A pass over the chains with all poles at once is the same as the recursion x_b = -(sum d2 x) / (z_b + m) for each pole separately. Nine poles are more than one pass takes.
    #[test]
    fn steps() {
        let list = |x: f64, n: usize| -> Vec<(f64, f64)> { (0..n).map(|i| (x * (1. - 0.3 * i as f64), 0.15 * 2.6f64.powi(i as i32))).collect() };
        for n in [1, 9] { let act = spin::Act { z: list(0.02, n), y: list(-0.03, n) }; let ps = poles(&act); let mut r = room(); r.psi(&own(), &act, &ps, &[0.1, 0.2, -0.3, 0.05], true); let last = r.g.n - 1;
            for a in 0..last { if a != 0 && !open(a) { continue; } let mut sum = [[NO; N]; 2]; for [m, cz, cy] in &ps { let mut x = [NO; N]; for b in 0..=last { if a & b != 0 { continue; } let mut o = NO; if b == 0 { for q in &mut o { q[0] = [-1.; L]; } } for t in subs(b) { if t != 0 { even(&mut o, &r.d2[AT[a | b ^ t][t]], &x[b ^ t]); } } acc(&mut x[b], -1. / (r.z[a | b] + m), &o); acc(&mut sum[0][b], *cz, &x[b]); acc(&mut sum[1][b], *cy, &x[b]); } }
                for b in 0..=last { if a & b != 0 { continue; } for (got, need) in [(&r.sz, &sum[0]), (&r.sy, &sum[1])] { let (got, need) = (got[AT[a][b]], need[b]); let top = need.iter().flatten().flatten().fold(0f64, |m, x| m.max(x.abs())); for (x, y) in got.iter().flatten().flatten().zip(need.iter().flatten().flatten()) { assert!((x - y).abs() < 1e-12 * top, "poles {n}, {a} -> {b}: {x} {y}"); } } } } }
    }
    /// Coefficients of phi at the momenta of the ends are the same as the amplitude itself at small field momentum: input and output, input only.
    #[test]
    fn phi_ends() {
        let (p, (f, _)) = (own(), acts()); let e = axis(3, 1.); let eps = 1e-4; let same = |a: [R; 2], b: [R; 2], c: f64| { let top = a.iter().flatten().fold(0f64, |m, x| m.max(x.abs())); assert!(top > 1e-3, "nothing to compare: {a:?}"); for (x, y) in a.iter().flatten().zip(b.iter().flatten()) { assert!((x - y * c).abs() < 1e-5 * top, "{x} {}", y * c); } };
        let mut r = room(); same(r.phi(&p, &f, &[0.; 4], Some((e, Some(e)))), r.phi(&p, &f, &axis(3, eps), None), 1. / (eps * eps));
        let q = [0., 0., 0.6, 0.8]; let m = flat(&modes(dir(&q).0)[1]); let h = flat(&modes([0., 1.])[5]); r.legs(&[(m, q.map(|x| -x)), (m, q), (h, [0., 0., 0., 0.7])], false); let sym = |r: &mut Room| { let [a, b] = [1., -1.].map(|s| r.phi(&p, &f, &axis(3, s * eps), None)); [0, 1].map(|i| std::array::from_fn(|l| 0.5 * (a[i][l] - b[i][l]))) }; let d = sym(&mut r); same(r.phi(&p, &f, &[0.; 4], Some((e, None))), d, 1. / eps);
    }
    /// The common limit p -> 0 (Lines::low), summed up to each upper limit, is the same as a separate grid up to it.
    #[test]
    fn low() {
        let p = own(); let (f, s) = acts(); let ups = [5., 5.6, 7.]; let net = (3, 3); let lines = Lines::low(&p, 1e-3, &ups, net, 4); let got = loops(&p, (Some(&f), Some(&s)), &lines, 4);
        for up in ups { let y = total(got.iter().zip(&lines.pts).filter(|(_, (q, _))| q[2].hypot(q[3]) < up).map(|(x, _)| x.1)); let z = total(got.iter().zip(&lines.pts).filter(|(_, (q, _))| q[2].hypot(q[3]) < up).map(|(x, _)| x.0)); let (a, b) = (spin::loops_of(&p, &s, (true, false), 1e-3, up, net, 4), exact::loops_of(&p, &f, (true, false), 1e-3, up, net, 4)); for (x, y) in y.iter().zip(&a).chain(z.iter().zip(&b)) { near(*x, *y, 3e-4, &format!("upper {up}")); } }
    }
}
