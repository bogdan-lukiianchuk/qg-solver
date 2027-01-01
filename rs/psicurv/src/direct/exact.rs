//! Reference for the transition rules (kernel::At::Limits): action ½ phi Delta Z(Delta) phi, Z(z) = 1 + sum c z / (z + M), Delta = -nabla^2 in the metric e^h. All its vertices at any momenta are chains with the resolvent 1 / (Delta + M), so the loop with one graviton line is computed without approximations.
use super::*;
/// (c, M) of the terms.
pub type Poles = [(f64, f64)];
/// Action of phi: z are the terms of Z.
#[derive(Clone, Default, Debug)]
pub struct Act { pub z: Vec<(f64, f64)> }
/// Field vertices: h legs with momenta; the mask says which legs are absorbed.
pub(super) struct Field<'a> { /** e^{-h} by masks */ e: Vec<M4>, k: Vec<V4>, z: Vec<f64>, w: &'a Poles }
impl<'a> Field<'a> {
    pub(super) fn new(legs: &[Leg], s: &V4, act: &'a Act) -> Field<'a> { let n = 1usize << legs.len(); let k: Vec<V4> = (0..n).map(|b| { let mut k = *s; for (i, l) in legs.iter().enumerate() { if b >> i & 1 == 1 { for j in 0..4 { k[j] += l.1[j]; } } } k }).collect(); Field { e: (0..n).map(|b| if b == 0 { [0.; 16] } else { power(legs, b, -1.) }).collect(), z: k.iter().map(|k| dot(k, k)).collect(), k, w: &act.z } }
    /// The same legs, another field momentum.
    pub(super) fn shift(&mut self, legs: &[Leg], s: &V4) { for (b, k) in self.k.iter_mut().enumerate() { *k = *s; for (i, l) in legs.iter().enumerate() { if b >> i & 1 == 1 { for j in 0..4 { k[j] += l.1[j]; } } } self.z[b] = dot(k, k); } }
    /// Delta: absorbs legs b in state a.
    fn delta(&self, a: usize, b: usize) -> f64 { dot(&self.k[a | b], &on(&self.e[b], &self.k[a])) }
    /// Vertex of the whole action: [state a][absorbed legs b].
    pub(super) fn table(&self) -> Vec<Vec<f64>> { let n = self.z.len(); let sum: f64 = 1. + self.w.iter().map(|w| w.0).sum::<f64>(); let d: Vec<Vec<f64>> = (0..n).map(|a| (0..n).map(|b| if b == 0 || a & b != 0 { 0. } else { self.delta(a, b) }).collect()).collect();
        let mut o: Vec<Vec<f64>> = d.iter().map(|d| d.iter().map(|x| x * sum).collect()).collect(); let mut x = vec![0.; n];
        for (c, m) in self.w { let g: Vec<f64> = self.z.iter().map(|z| 1. / (z + m)).collect(); for a in 0..n { x.fill(0.); x[0] = g[a]; for b in 1..n { if a & b != 0 { continue; } let mut s = 0.; let mut t = b; while t > 0 { s += d[a | b ^ t][t] * x[b ^ t]; t = (t - 1) & b; } x[b] = -s * g[a | b]; o[a][b] += c * m * m * x[b]; } } }
        o }

    fn kinetic(&self, z: f64) -> f64 { z * (1. + self.w.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>()) }
}
/// Sum of all arrangements of legs on the field line: ga and gb are the masks of the two ends of the graviton line; exactly one of them is absorbed between the vertices. Returns the contribution to (the vertex) with the sign of the action and its rate. first: instead of the first vertex, which legs it absorbs and its value, the other starts of the path are then discarded.
pub(super) fn chain(p: &Point, f: &Field, ga: usize, gb: usize, first: Option<(usize, f64)>) -> D {
    let v = f.table(); let n = f.z.len(); let mut y = vec![D(0., 0.); n]; let start = |a: usize| match first { None => v[0][a], Some((b, x)) => if a == b { x } else { 0. } }; let mut out = D(start(n - 1), 0.);
    for a in 1..n { if (a & ga != 0) == (a & gb != 0) { continue; } let mut s = D(start(a), 0.); let mut t = (a - 1) & a; while t > 0 { let r = a ^ t; if y[r].0 != 0. { s = s + y[r].k(v[r][t]); } t = (t - 1) & a; }
        // propagation: regulator without Z, as in the loops
        let z = f.z[a].max(1e-12); let b = bose(p.a, 0., z); let r = D(1. / b.0 - z, -b.1 / (b.0 * b.0)); let k = D(f.kinetic(z), 0.) + r; let g = D(1. / k.0, -k.1 / (k.0 * k.0)); y[a] = (g * s).k(-1.); let rest = (n - 1) ^ a; out = out + y[a].k(v[a][rest]); } out
}
/// [vertex with one h, vertex with two: spin 2, scalar] at |p| = l, fraction of the tree one; rate. The same units as in single_emit and emit.
pub fn loops_of(p: &Point, w_: &Act, want: (bool, bool), l: f64, up: f64, (nr, na): (usize, usize), threads: usize) -> [f64; 3] { bundle::total(bundle::loops(p, (Some(w_), None), &bundle::Lines::mesh(p, want, l, up, (nr, na), threads), threads).into_iter().map(|x| x.0)) }
/// Corrections to the vertices of the same action with a slow field: one h is Z(z) - 1; two opposite ones [spin 2, scalar], fraction of the tree one.
pub fn shapes(w_: &Act, z: f64) -> [f64; 3] { let q = [0., 0., 0., z.max(1e-8).sqrt()]; let two = |a: usize| { let h = modes([0., 1.])[a]; let legs: Vec<Leg> = vec![(&h, q), (&h, q.map(|x| -x))]; let at = |w_: &Act| (0..4).map(|ax| { let s: V4 = std::array::from_fn(|i| if i == ax { 1e-4 } else { 0. }); Field::new(&legs, &s, w_).table()[0][3] }).sum::<f64>(); at(w_) / at(&Act::default()) - 1. }; [w_.z.iter().map(|(c, m)| c * z / (z + m)).sum(), two(0), two(5)] }
/// Field without h with field momentum l: fraction of the kinetics, rate (the exact vertex has one Z in everything).
pub fn field_of(p: &Point, w_: &Act, l: f64, up: f64, (nr, na): (usize, usize), threads: usize) -> f64 { bundle::total(bundle::fields(p, (Some(w_), None), l, &mesh_to(l, up, nr, na), threads).into_iter())[0] }
/// Graviton line with constant h0 at the point q, [value, rate][phi with one h, with two]; the same as spin::still_at.
pub(super) fn still_at(p: &Point, act: &Act, lines: &[[D; 2]; 6], h: &M4, m: &[M4; 6], q: &V4) -> [[f64; 2]; 2] {
    let eps = 1e-4; let mut o = [[0.; 2]; 2]; for (m, [g1, g2]) in m.iter().zip(lines) { if g1.0 == 0. && g2.0 == 0. { continue; } let legs: Vec<Leg> = vec![(m, q.map(|x| -x)), (m, *q)]; let mut f = Field::new(&legs, &[0.; 4], act);
        for ax in 0..4 { f.shift(&legs, &std::array::from_fn(|i| if i == ax { eps } else { 0. })); let t = chain(p, &f, 1, 2, None).k(1. / (eps * eps)); let (a, b) = ((*g1 * t).k(-0.5 * h[5 * ax]), (*g2 * t).k(0.125)); o[0][0] += a.0; o[1][0] += a.1; o[0][1] += b.0; o[1][1] += b.1; } } o
}
#[cfg(test)]
mod tests {
    use super::*;
    /// A constant leg h = 2 sigma stretches all momenta by a factor e^{-sigma}.
    #[test]
    fn scaling() {
        let h: [M4; 2] = [[0.4, -0.2, 0.1, 0.3, -0.2, -0.5, 0.25, 0.15, 0.1, 0.25, 0.2, -0.35, 0.3, 0.15, -0.35, 0.6], [-0.3, 0.12, 0.45, -0.1, 0.12, 0.2, -0.4, 0.05, 0.45, -0.4, 0.7, 0.22, -0.1, 0.05, 0.22, -0.15]]; let k = [[0.3, -0.7, 0.4, 0.9], [-0.6, 0.2, 0.8, -0.3]]; let s = [0.5, 0.35, -0.45, 0.6]; let ones: M4 = std::array::from_fn(|i| if i % 5 == 0 { 2. } else { 0. });
        let act = Act { z: vec![(0.3, 0.7), (-0.2, 5.)] }; let long = Field::new(&[(&h[0], k[0]), (&h[1], k[1]), (&ones, [0.; 4])], &s, &act).table(); let e = 1e-4; let at = |x: f64| { let c = (-x).exp(); let m = |v: V4| v.map(|v| c * v); Field::new(&[(&h[0], m(k[0])), (&h[1], m(k[1]))], &m(s), &act).table() }; let (a, b) = (at(e), at(-e));
        for legs in 1..4 { let u = (a[0][legs] - b[0][legs]) / (2. * e); assert!((long[0][legs | 4] - u).abs() < 1e-6, "{legs}: {} {u}", long[0][legs | 4]); }
    }
    /// Vertices with one and two h through the divided differences F = z Z: derivation without resolvents.
    #[test]
    fn divided() {
        let a: M4 = [0.4, -0.2, 0.1, 0.3, -0.2, -0.5, 0.25, 0.15, 0.1, 0.25, 0.2, -0.35, 0.3, 0.15, -0.35, 0.6]; let b: M4 = [-0.3, 0.12, 0.45, -0.1, 0.12, 0.2, -0.4, 0.05, 0.45, -0.4, 0.7, 0.22, -0.1, 0.05, 0.22, -0.15]; let (p, q, k) = ([0.3, -0.7, 0.4, 0.9], [-0.6, 0.2, 0.8, -0.3], [0.5, 0.35, -0.45, 0.6]); let act = Act { z: vec![(0.3, 0.7), (-0.2, 5.)] }; let t = Field::new(&[(&a, p), (&b, q)], &k, &act).table();
        let add = |x: &V4, y: &V4| -> V4 { std::array::from_fn(|i| x[i] + y[i]) }; let (l, r) = (add(&k, &p), add(&k, &q)); let e = add(&l, &q); let z = |v: &V4| dot(v, v); let f = |z: f64| z * (1. + act.z.iter().map(|(c, m)| c * z / (z + m)).sum::<f64>()); let d1 = |a: f64, b: f64| (f(a) - f(b)) / (a - b); let d2 = |a: f64, b: f64, c: f64| (d1(a, b) - d1(b, c)) / (a - c); let w = |x: &V4, h: &M4, y: &V4| dot(x, &on(h, y));
        let one = -d1(z(&l), z(&k)) * w(&l, &a, &k); let two = d1(z(&e), z(&k)) * 0.5 * (dot(&on(&a, &e), &on(&b, &k)) + dot(&on(&b, &e), &on(&a, &k))) + d2(z(&e), z(&l), z(&k)) * w(&e, &b, &l) * w(&l, &a, &k) + d2(z(&e), z(&r), z(&k)) * w(&e, &a, &r) * w(&r, &b, &k); assert!((t[0][1] - one).abs() < 1e-12, "{} {one}", t[0][1]); assert!((t[0][3] - two).abs() < 1e-12, "{} {two}", t[0][3]);
    }
}
