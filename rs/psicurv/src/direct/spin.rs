//! Exact loop with one graviton line for ψ and the Yukawa, when the field corrections are a covariant action: ψ-bar D-slash Z(-D-slash^2) ψ and phi ψ-bar Y(-D-slash^2) ψ. There are no couplings to curvature: inside the loop they grow as a power of the top. The same as exact for phi.
use super::{finite::Knot, *};
pub use super::exact::Poles;
/// Action: z, y - terms c x / (x + M) in Z and Y.
#[derive(Clone, Default, Debug)]
pub struct Act { pub z: Vec<(f64, f64)>, pub y: Vec<(f64, f64)> }
type Even = Two; type Odd = Two;
fn ee(a: &Even, b: &Even) -> Even { std::array::from_fn(|i| qm(&a[i], &b[i])) }
pub(super) fn acc(o: &mut Two, c: f64, a: &Two) { for i in 0..2 { for k in 0..4 { o[i][k] += c * a[i][k]; } } }
const NO: Two = [[0.; 4]; 2]; const ONE: Two = [[1., 0., 0., 0.]; 2];
/// Subsets of b together with the empty one and b itself.
fn subs(b: usize) -> impl Iterator<Item = usize> { let mut t = Some(b); std::iter::from_fn(move || { let x = t?; t = if x == 0 { None } else { Some((x - 1) & b) }; Some(x) }) }
/// Everything that does not depend on the field momentum.

pub(super) struct Ground { knots: Vec<Knot>, k: Vec<V4> }
impl Ground {
    pub(super) fn new(legs: &[Leg]) -> Ground { let n = 1usize << legs.len(); let pick = |b: usize| -> Vec<Leg> { legs.iter().enumerate().filter(|(j, _)| b >> j & 1 == 1).map(|(_, l)| *l).collect() }; let k: Vec<V4> = (0..n).map(|b| std::array::from_fn(|i| pick(b).iter().map(|l| l.1[i]).sum())).collect(); 
        Ground { knots: (0..n).map(|b| Knot::new(&pick(b))).collect(), k } }
}
/// Vertices in states: [state][absorbed legs]; ker and Yukawa (linear in mass).
pub(super) struct Tab { n: usize, z: Vec<f64>, k: Vec<V4>, ker: Vec<Odd>, yuk: Vec<Even> }
impl Tab {
    pub(super) fn new(g: &Ground, s: &V4, act: &Act, chained: bool) -> Tab {
        let n = g.k.len(); let k: Vec<V4> = g.k.iter().map(|k| std::array::from_fn(|i| k[i] + s[i])).collect(); let z: Vec<f64> = k.iter().map(|k| dot(k, k)).collect(); let at = |a: usize, b: usize| n * a + b; let ok = |a: usize, b: usize| a & b == 0;
        let mut d = vec![NO; n * n]; for a in 0..n { for b in 0..n { if ok(a, b) { d[at(a, b)] = if b == 0 { slash(&k[a]) } else { g.knots[b].dirac(&k[a]) }; } } }
        let mut ker = d.clone(); let mut yuk = vec![NO; n * n];
        // the chain starts a vertex only without legs and with one end of the graviton line
        let need = |a: usize| !chained || a == 0 || (a & 1 != 0) != (a & 2 != 0);
        if !act.z.is_empty() || !act.y.is_empty() { let mut d2 = vec![NO; n * n]; for a in 0..n { for b in 1..n { if !ok(a, b) { continue; } { let mut o = NO; for t in subs(b) { acc(&mut o, 1., &odd(&d[at(a | b ^ t, t)], &d[at(a, b ^ t)])); } d2[at(a, b)] = o; } } }
            let mut list: Vec<f64> = act.z.iter().chain(&act.y).map(|x| x.1).collect(); list.sort_by(f64::total_cmp); list.dedup(); let (mut sz, mut sy) = (vec![NO; n * n], vec![NO; n * n]);
            for m in list { let c = |l: &[(f64, f64)]| l.iter().filter(|x| x.1 == m).map(|x| x.0).sum::<f64>() * m; let (cz, cy) = (c(&act.z), c(&act.y)); let gr: Vec<f64> = z.iter().map(|z| 1. / (z + m)).collect(); let mut x = vec![NO; n]; for a in 0..n { if !need(a) { continue; } for b in 0..n { if !ok(a, b) { continue; } x[b] = if b == 0 { ONE.map(|q| q.map(|v| v * gr[a])) } else { let mut o = NO; for t in subs(b) { if t != 0 { acc(&mut o, -gr[a | b], &ee(&d2[at(a | b ^ t, t)], &x[b ^ t])); } } o }; let i = at(a, b); acc(&mut sz[i], cz, &x[b]); acc(&mut sy[i], cy, &x[b]); } } }
            let all: f64 = 1. + act.z.iter().map(|x| x.0).sum::<f64>(); let ally: f64 = 1. + act.y.iter().map(|x| x.0).sum::<f64>(); let after = |s: &[Two], a: usize, b: usize| -> Odd { let mut o = NO; for t in subs(b) { acc(&mut o, 1., &turn(&d[at(a | b ^ t, t)], &s[at(a, b ^ t)])); } o };
            for a in 0..n { if !need(a) { continue; } for b in 0..n { if !ok(a, b) { continue; } let i = at(a, b); let mut o = NO; acc(&mut o, all, &d[i]); if !act.z.is_empty() { acc(&mut o, -1., &after(&sz, a, b)); } ker[i] = o; let mut o = NO; if b == 0 { acc(&mut o, ally, &ONE); } acc(&mut o, -1., &sy[i]); yuk[i] = o; } } }
        else { for a in 0..n { yuk[at(a, 0)] = ONE; } }
        Tab { n, z, k, ker, yuk }
    }
    /// Vertex absorbing all legs at once at s: [kinetic, Yukawa].
    pub(super) fn last(&self) -> [Two; 2] { [self.ker[self.n - 1], self.yuk[self.n - 1]] }
}
/// A number with rate in blocks.
pub(super) type Pace = [Two; 2];
fn put(o: &mut Pace, c: D, a: &Two) { acc(&mut o[0], c.0, a); acc(&mut o[1], c.1, a); }
/// Amplitude from s to the end: [kinetic, Yukawa]; masks 1 and 2 - ends of the graviton line. first - as in exact::chain: [kinetic, Yukawa].
pub(super) fn chain(p: &Point, t: &Tab, act: &Act, first: Option<(usize, &[Two; 2])>) -> [Pace; 2] {
    let n = t.n; let at = |a: usize, b: usize| n * a + b; let sum = |l: &[(f64, f64)], z: f64| l.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>(); let mut f0 = vec![[NO; 2]; n]; let mut f1 = vec![[NO; 2]; n]; let last = n - 1;
    let step = |a: usize, b: usize, f0: &[Pace], f1: &[Pace], o0: &mut Pace, o1: &mut Pace| { let (v, y) = match first { Some((m, x)) if a == 0 => { if b != m { return; } (&x[0], &x[1]) } _ => (&t.ker[at(a, b)], &t.yuk[at(a, b)]) }; if a == 0 { acc(&mut o0[0], 1., v); acc(&mut o1[0], 1., y); } else { for i in 0..2 { acc(&mut o0[i], 1., &turn(v, &f0[a][i])); acc(&mut o1[i], 1., &odd(v, &f1[a][i])); acc(&mut o1[i], 1., &ee(y, &f0[a][i])); } } };
    let (mut o0, mut o1) = ([NO; 2], [NO; 2]); step(0, last, &f0, &f1, &mut o0, &mut o1);
    for a in 1..n { if (a & 1 != 0) == (a & 2 != 0) { continue; } let (mut s0, mut s1) = ([NO; 2], [NO; 2]); step(0, a, &f0, &f1, &mut s0, &mut s1); for b in subs(a) { let r = a ^ b; if b == 0 || r == 0 || (r & 1 != 0) == (r & 2 != 0) { continue; } step(r, b, &f0, &f1, &mut s0, &mut s1); }
        let z = t.z[a].max(1e-12); let f = fermi(p.a, 0., z); let x = D(1. / (f.0 * z) + sum(&act.z, z), -f.1 / (f.0 * f.0 * z)); let inv = D(1. / x.0, -x.1 / (x.0 * x.0)); let g0 = inv.k(1. / z); let g1 = (inv * inv).k(-(1. + sum(&act.y, z)) / z); let ks = slash(&t.k[a]);
        // S odd (kinetic) and even; G0 = k-slash g0, G1 - a number
        let mut a0 = [NO; 2]; let k0: Pace = std::array::from_fn(|i| odd(&ks, &s0[i])); let k1: Pace = std::array::from_fn(|i| turn(&ks, &s1[i])); let mut a1 = [NO; 2]; for (o, c) in [(&mut a0, &k0), (&mut a1, &k1)] { put(o, g0.k(-1.), &c[0]); acc(&mut o[1], -g0.0, &c[1]); } put(&mut a1, g1.k(-1.), &s0[0]); acc(&mut a1[1], -g1.0, &s0[1]); f0[a] = a0; f1[a] = a1;
        step(a, last ^ a, &f0, &f1, &mut o0, &mut o1); }
    [o0, o1]
}
/// (one, two) - which loops are needed. Rates: [Yukawa with one h; ψ at s = 0; along; across; spin 2: Yukawa hh, ψ hh; scalar: same] - in units of single_emit and emit.
pub fn loops_of(p: &Point, act: &Act, want: (bool, bool), l: f64, up: f64, (nr, na): (usize, usize), threads: usize) -> [f64; 8] { bundle::total(bundle::loops(p, (None, Some(act)), &bundle::Lines::mesh(p, want, l, up, (nr, na), threads), threads).into_iter().map(|x| x.1)) }
const AXES4: [V4; 4] = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]];
/// Corrections to vertices of the same action with a slow field: one h - scalar [Yukawa, at s = 0, along, across], spin 2 of order s; two opposite - [spin 2, scalar][Yukawa, ψ] relative to the tree 1 / 16.
pub fn slow(act: &Act, z: f64) -> ([f64; 5], [[f64; 2]; 2]) {
    let l = z.max(1e-6).sqrt(); let q = [0., 0., 0., l]; let eps = 1e-3 * l; let m = modes([0., 1.]); let bare = Act::default(); let axis = |ax: usize, x: f64| -> V4 { std::array::from_fn(|i| if i == ax { x } else { 0. }) };
    let one = |act: &Act, a: usize| -> ([f64; 4], f64) { let g = Ground::new(&[(&m[a], q)]); let run = |s: V4| Tab::new(&g, &s, act, false); let t = run([0.; 4]); let lin = |ax: usize, u: &V4| [1., -1.].iter().map(|x| x * 0.5 / eps * along(&run(axis(ax, x * eps)).ker[1], u)).sum::<f64>(); ([0.5 * (t.yuk[1][0][0] + t.yuk[1][1][0]), along(&t.ker[1], &AXES4[3]), lin(3, &AXES4[3]), (0..3).map(|i| lin(i, &AXES4[i])).sum::<f64>()], (0..4).map(|i| lin(i, &on(&m[a], &AXES4[i]))).sum()) };
    let two = |act: &Act, a: usize| -> [f64; 2] { let g = Ground::new(&[(&m[a], q), (&m[a], q.map(|x| -x))]); let run = |s: V4| Tab::new(&g, &s, act, false); let t = run([0.; 4]); [0.5 * (t.yuk[3][0][0] + t.yuk[3][1][0]), (0..4).map(|i| [1., -1.].iter().map(|x| x * 0.125 / eps * along(&run(axis(i, x * eps)).ker[3], &AXES4[i])).sum::<f64>()).sum()] };
    let ((a, _), (b, _)) = (one(act, 5), one(&bare, 5)); let (s, t) = (one(act, 0).1, one(&bare, 0).1); ([a[0], a[1] / b[1] - 1., a[2] / b[2] - 1., a[3] / b[3] - 1., s / t - 1.], [0, 5].map(|w| { let (x, y) = (two(act, w), two(&bare, w)); [x[0], x[1] / y[1] - 1.] }))
}
/// Fields without h at momentum l: [Yukawa, ψ], fractions, rate.
pub fn field_of(p: &Point, act: &Act, l: f64, up: f64, (nr, na): (usize, usize), threads: usize) -> [f64; 2] { let o = bundle::total(bundle::fields(p, (None, Some(act)), l, &mesh_to(l, up, nr, na), threads).into_iter()); [o[1], o[2]] }
/// Graviton line with constant h0 (Loop::firm) at point q, [value, rate][ψ with one h, ψ with two, Yukawa with two]: in the same units as Kernel::still.
pub(super) fn still_at(p: &Point, act: &Act, lines: &[[D; 2]; 6], h: &M4, m: &[M4; 6], q: &V4) -> [[f64; 3]; 2] {
    let eps = 1e-5; let mut o = [[0.; 3]; 2]; let mut put = |k: usize, x: D| { o[0][k] += x.0; o[1][k] += x.1; };
    for (m, [g1, g2]) in m.iter().zip(lines) { if g1.0 == 0. && g2.0 == 0. { continue; } let gr = Ground::new(&[(m, q.map(|x| -x)), (m, *q)]); let half = |e: &Pace| [0, 1].map(|n| 0.25 * (e[n][0][0] + e[n][1][0])); let y = half(&chain(p, &Tab::new(&gr, &[0.; 4], act, true), act, None)[1]); put(2, *g2 * D(y[0], y[1]));
        for ax in 0..4 { let run = |x: f64| chain(p, &Tab::new(&gr, &AXES4[ax].map(|a| a * x), act, true), act, None)[0]; let (a, b) = (run(eps), run(-eps)); let d = |u: &V4| { let x = [0, 1].map(|n| (along(&a[n], u) - along(&b[n], u)) * 0.5 / eps); D(x[0], x[1]) }; put(0, *g1 * d(&on(h, &AXES4[ax])).k(-1.)); put(1, *g2 * d(&AXES4[ax]).k(0.125)); } } o
}
#[cfg(test)]
mod tests {
    use super::*;
    fn legs3() -> ([M4; 2], [V4; 2], V4) { let sym = |a: [f64; 10]| -> M4 { let mut m = [0.; 16]; let mut n = 0; for i in 0..4 { for j in i..4 { m[4 * i + j] = a[n]; m[4 * j + i] = a[n]; n += 1; } } m }; ([sym([0.4, -0.2, 0.1, 0.3, -0.5, 0.25, 0.15, 0.2, -0.35, 0.6]), sym([-0.3, 0.12, 0.45, -0.1, 0.2, -0.4, 0.05, 0.7, 0.22, -0.15])], [[0.3, -0.7, 0.4, 0.9], [-0.6, 0.2, 0.8, -0.3]], [0.5, 0.35, -0.45, 0.6]) }
    fn full() -> Act { Act { z: vec![(0.3, 0.7), (-0.2, 5.)], y: vec![(0.25, 1.3)] } }
    const ONES: M4 = [2., 0., 0., 0., 0., 2., 0., 0., 0., 0., 2., 0., 0., 0., 0., 2.];
    /// A constant leg h = 2 sigma stretches all momenta by e^{-sigma}: it relates vertices with n and n + 1 legs, including for functions of operators.
    #[test]
    fn scaling() {
        let (h, k, s) = legs3(); let act = full(); let long = Tab::new(&Ground::new(&[(&h[0], k[0]), (&h[1], k[1]), (&ONES, [0.; 4])]), &s, &act, false); let e = 1e-4;
        let at = |x: f64| { let c = (-x).exp(); let m = |v: V4| v.map(|v| c * v); Tab::new(&Ground::new(&[(&h[0], m(k[0])), (&h[1], m(k[1]))]), &m(s), &act, false) }; let (a, b) = (at(e), at(-e));
        for legs in 1..4 { let (x, y) = (&long.ker[legs | 4], &long.yuk[legs | 4]); for i in 0..2 { for j in 0..4 { let (u, v) = ((a.ker[legs][i][j] - b.ker[legs][i][j]) / (2. * e), (a.yuk[legs][i][j] - b.yuk[legs][i][j]) / (2. * e)); assert!((x[i][j] - u).abs() < 1e-6, "ker {legs}: {} {u}", x[i][j]); assert!((y[i][j] - v).abs() < 1e-6, "yuk {legs}: {} {v}", y[i][j]); } } }
    }
    /// Constant h: D-slash = gamma e^{-h/2} k, so the vertices are derivatives of Z(k e^{-h} k) gamma e^{-h/2} k and Y(k e^{-h} k).
    #[test]
    fn constant_h() {
        let (h, _, s) = legs3(); let act = full(); let no = [0.; 4]; let t = Tab::new(&Ground::new(&[(&h[0], no), (&h[1], no)]), &s, &act, false); let e = 1e-3;
        let ex = |a: &M4, c: f64| -> M4 { let (mut o, mut t) = (ID, ID); for n in 1..14 { t = mm(&t, &a.map(|x| c * x / n as f64)); for i in 0..16 { o[i] += t[i]; } } o }; let f = |l: &[(f64, f64)], z: f64| 1. + l.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>(); let at = |x: f64, y: f64| -> (Two, f64) { let m: M4 = std::array::from_fn(|i| x * h[0][i] + y * h[1][i]); let k = on(&ex(&m, -0.5), &s); let z = dot(&k, &k); (slash(&k.map(|v| v * f(&act.z, z))), f(&act.y, z)) };
        let q = [at(e, e), at(e, -e), at(-e, e), at(-e, -e)]; let d = |g: &dyn Fn(&(Two, f64)) -> f64| (g(&q[0]) - g(&q[1]) - g(&q[2]) + g(&q[3])) / (4. * e * e); for i in 0..2 { for j in 0..4 { let u = d(&|x| x.0[i][j]); assert!((t.ker[3][i][j] - u).abs() < 1e-5, "{} {u}", t.ker[3][i][j]); } } let u = d(&|x| x.1); assert!((t.yuk[3][0][0] - u).abs() < 1e-5 && (t.yuk[3][1][0] - u).abs() < 1e-5, "{} {u}", t.yuk[3][0][0]);
    }
    /// ψ vertex with one h via divided differences F = z Z: F[a, b] W + Z[a, b] k'-slash W k-slash, W - the tree one; Yukawa - Y[a, b] (k'-slash W + W k-slash).
    #[test]
    fn divided() {
        let (h, q, s) = legs3(); let act = full(); let g = Ground::new(&[(&h[0], q[0])]); let t = Tab::new(&g, &s, &act, false); let w = Tab::new(&g, &s, &Act::default(), false).ker[1]; let e: V4 = std::array::from_fn(|i| s[i] + q[0][i]); let (a, b) = (dot(&e, &e), dot(&s, &s)); let f = |l: &[(f64, f64)], z: f64| 1. + l.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>(); let d = |f: &dyn Fn(f64) -> f64| (f(a) - f(b)) / (a - b); let (sk, sp) = (slash(&s), slash(&e));
        let (mut v, mut y) = (NO, NO); acc(&mut v, d(&|z| z * f(&act.z, z)), &w); acc(&mut v, d(&|z| f(&act.z, z)), &turn(&sp, &odd(&w, &sk))); let c = d(&|z| f(&act.y, z)); acc(&mut y, c, &odd(&sp, &w)); acc(&mut y, c, &odd(&w, &sk)); for i in 0..2 { for j in 0..4 { assert!((t.ker[1][i][j] - v[i][j]).abs() < 1e-12, "ker {} {}", t.ker[1][i][j], v[i][j]); assert!((t.yuk[1][i][j] - y[i][j]).abs() < 1e-12, "yuk {} {}", t.yuk[1][i][j], y[i][j]); } }
    }
}
