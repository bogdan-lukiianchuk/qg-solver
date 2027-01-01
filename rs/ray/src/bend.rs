//! Independent check as p -> 0: a constant h0 is removed by a change of coordinates, so the phi vertex with h0 and h(q) follows from the vertex with one h(q) and the non-covariant added terms: gauge, regulators and line masses, brackets from h in the exponent. Here - without added terms; all together, point by point - ward.rs. The program is examples/bend.rs.
use crate::{dot, modes, outer, plus, spot, spread, Grav, Room, LOW, M4, RAY, V4};
use inner::tower::Back; use psicurv::direct::ray::{bare_by, props};
pub(crate) fn on(m: &M4, v: &V4) -> V4 { std::array::from_fn(|i| (0..4).map(|j| m[4 * i + j] * v[j]).sum()) }
/// Contribution of point l to the phi vertex with one h(q), for each of the h; back - the same h and q. Without the point weight.
pub(crate) fn point<const N: usize>(g: &Grav, r: &mut Room, back: &Back, h: &[M4; N], l: &V4, q: &V4) -> [V4; N] {
    let neg = l.map(|x| -x); let kq = plus(&neg, q); let (gl, gq) = (g.prop(dot(l, l)), g.prop(dot(&kq, &kq))); let m = inner::rest::waves(l); back.apply(&mut r.w, &neg, &m, 0, &mut r.out); let (la, lb) = (props(g.p, &[neg, *l, *q]), props(g.p, &[kq, *l]));
    std::array::from_fn(|b| { let mut o = [0.; 4]; for (i, m) in m.iter().enumerate() { let field = bare_by(&la, &[(m, neg), (m, *l), (&h[b], *q)]).phi; let line = bare_by(&lb, &[(&spread(&r.out[1 + b][i], &kq, gq), kq), (m, *l)]).phi; for k in 0..4 { o[k] += 0.5 * gl[(i == 5) as usize] * (field[k] - line[k]); } } o })
}
/// Correction to the phi vertex with one h at |q| = k: r1(z) h q + r2(z) (q h q) q, here r1 and z r2. The dimension is that of the one-h vertex.
pub fn single(g: &Grav, k: f64, n: usize, lot: usize) -> [f64; 2] {
    let eta = g.p.own.as_ref().unwrap().eta; let e = g.e[2] - 0.5 * eta; let mut h = [[0.; 16]; 2]; h[0][3] = 1.; h[0][12] = 1.; for i in 0..4 { h[1][5 * i] = if i == 3 { 3. } else { -1. }; } let mut r = Room::default(); let mut o = [0.; 2];
    let ray = RAY.map(|(x, w)| (x, -(e + eta) * w * x.powf(e - 1.), n / 2)); for (i, (x, c, n)) in [(1., 1., n), ray[0], ray[1]].into_iter().enumerate() { let full = [0., 0., 0., k * x]; let cs = [[0.; 4], full, [0.; 4], full];
        for (s, sg) in [(1., 1.), (LOW, -1.)] { let q = full.map(|x| x * s); let back = Back::star(&g.tapes[0], &g.f, (&h, &q), (&[], &q), &[]);
            for j in 0..n { for (l, w) in spot(j, n, 3 * lot + i, false, &g.shell, &cs) { let w = 0.5 * w * c * sg / n as f64 / (s * k * x); let [a, b] = point(g, &mut r, &back, &h, &l, &q); o[0] += w * a[0]; o[1] += w * b[3] / 3.; } } } }
    [o[0], o[1] - o[0]]
}
/// Vertex with h0 and h(q) from it: q -> q - h0 q / 2, s -> s - h0 s / 2; [wave h0][mode q]. r - r1 and z r2 at |q|.
pub fn bend(r: &dyn Fn(f64) -> [f64; 2], q: &V4) -> [[V4; 6]; 4] {
    const E: f64 = 1e-4; let f = |q: &V4, h: &M4| -> V4 { let z = dot(q, q); let [a, b] = r(z.sqrt()); let hq = on(h, q); let c = b * dot(&hq, q) / z; std::array::from_fn(|i| a * hq[i] + c * q[i]) };
    let (out, m) = (outer(), modes(q)); std::array::from_fn(|i| std::array::from_fn(|j| { let d = on(&out[i], q); let [u, v] = [E, -E].map(|e| f(&std::array::from_fn(|k| q[k] + e * d[k]), &m[j])); let x = on(&out[i], &f(q, &m[j])); std::array::from_fn(|k| -0.5 * (x[k] + (u[k] - v[k]) / (2. * E))) }))
}
#[cfg(test)]
mod tests { use super::*;
    /// Tree vertex: r1 = -1, r2 = 0, and the substitution gives the vertex of the action itself with two h at p = 0.
    #[test]
    fn plain() { let q = [0., 0., 0.7, 0.5]; let (f, s) = (Default::default(), Default::default()); let m = modes(&q); let sg = { let a = psicurv::direct::ray::tree(&f, &s, &[(&m[5], q)]).phi; let b = on(&m[5], &q); dot(&a, &b) / dot(&b, &b) }; let x = bend(&|_| [sg, 0.], &q); for (i, h) in outer().iter().enumerate() { for j in 0..6 { let need = psicurv::direct::ray::tree(&f, &s, &[(h, [0.; 4]), (&m[j], q)]).phi; for k in 0..4 { assert!((x[i][j][k] - need[k]).abs() < 1e-5, "{i} {j}: {:?} {need:?}", x[i][j]); } } } }
}
