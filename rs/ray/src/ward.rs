//! Identity for phi at p = 0 at every loop point: vertex with h0 and h(q) = change of coordinates in the vertex with one h(q) + three non-covariant added terms. Field: the phi regulator changes under the change of coordinates, and the vertices do not contain it. Graviton line: -G S3(h0) G minus transport of G; here enter its mass, regulator and gauge (the line is transverse to l, the change of coordinates does not preserve transversality). Brackets: the metric is the exponential of h, so h(q) and h of the loop are shifted by [h, [h, h0]] / 12.
use crate::{bend::{on, point}, dot, modes, outer, plus, spread, Grav, Heaps, Room, Side, Weight, M4, V4};
use inner::tower::Back; use psicurv::direct::ray::{bare_by, props, tree};
/// Nine traceless symmetric matrices.
fn basis() -> Vec<M4> {
    let c = 0.5f64.sqrt(); let mut o = vec![]; for a in 0..4 { for b in a + 1..4 { let mut m = [0.; 16]; m[4 * a + b] = c; m[4 * b + a] = c; o.push(m); } }
    for d in 1..4usize { let s = 1. / ((d * (d + 1)) as f64).sqrt(); let mut m = [0.; 16]; for i in 0..d { m[5 * i] = s; } m[5 * d] = -(d as f64) * s; o.push(m); } o
}
fn mm(a: &M4, b: &M4) -> M4 { std::array::from_fn(|i| (0..4).map(|k| a[i / 4 * 4 + k] * b[4 * k + i % 4]).sum()) }
fn lin(a: f64, x: &M4, b: f64, y: &M4) -> M4 { std::array::from_fn(|i| a * x[i] + b * y[i]) }
fn com(a: &M4, b: &M4) -> M4 { lin(1., &mm(a, b), -1., &mm(b, a)) }
/// ([x, [y, a]] + [y, [x, a]]) / 12.
fn bracket(x: &M4, y: &M4, a: &M4) -> M4 { lin(1. / 12., &com(x, &com(y, a)), 1. / 12., &com(y, &com(x, a))) }
fn inner(a: &M4, b: &M4) -> f64 { a.iter().zip(b).map(|(a, b)| a * b).sum() }
fn times(a: f64, v: &V4) -> V4 { v.map(|x| a * x) }
fn add(o: &mut V4, c: f64, v: V4) { for i in 0..4 { o[i] += c * v[i]; } }
/// h^3 vertex with leg (h, q) on matrices xs at momentum k: [numbers with h itself, matrices at the output].
fn third(g: &Grav, r: &mut Room, h: &M4, q: &V4, k: &V4, xs: &[M4]) -> (Vec<M4>, Vec<M4>) {
    let back = Back::star(&g.tapes[0], &g.f, (std::slice::from_ref(h), q), (&[], q), &[]); let (mut a, mut b) = (vec![], vec![]);
    for c in xs.chunks(6) { let m: [M4; 6] = std::array::from_fn(|i| c.get(i).copied().unwrap_or([0.; 16])); back.apply(&mut r.w, k, &m, 0, &mut r.out); a.extend_from_slice(&r.out[0][..c.len()]); b.extend_from_slice(&r.out[1][..c.len()]); } (a, b)
}
/// Parts at point l for wave a and mode b: [directly, change of coordinates, field, graviton line, brackets].
fn parts(g: &Grav, l: &V4, q: &V4, a: usize, b: usize) -> [V4; 5] {
    const E: f64 = 1e-4; let (h0, h, all, zero) = (outer()[a], modes(q)[b], basis(), [0.; 4]); let (neg, mut r) = (times(-1., l), Room::default()); let kq = plus(&neg, q); let m = inner::rest::waves(l); let gl = g.prop(dot(l, l)); let half = |i: usize| 0.5 * gl[(i == 5) as usize];
    let line = |k: &V4, j: &M4| spread(j, k, g.prop(dot(k, k))); let field = |legs: &[(&M4, V4)]| bare_by(&props(g.p, &legs.iter().map(|x| x.1).collect::<Vec<_>>()), legs).phi; let mut out = [[0.; 4]; 5];
    // directly
    { let mut o = Heaps::default(); Side::of(g, (outer(), zero), (modes(q), *q), vec![(a, b)]).at(g, (&Default::default(), &Default::default()), l, Weight { w: 1., part: 1., rest: 1. }, [true; 3], &mut r, &mut o); for o in &o[..2] { add(&mut out[0], 1., o[a][b].phi); } }
    // change of coordinates
    { let mut one = |l: &V4, q: &V4| { let back = Back::star(&g.tapes[0], &g.f, (std::slice::from_ref(&h), q), (&[], q), &[]); point(g, &mut r, &back, &[h], l, q)[0] }; let at = one(l, q); let [u, v] = [E, -E].map(|e| { let to = |v: &V4| plus(v, &times(e, &on(&h0, v))); one(&to(l), &to(q)) }); let x = on(&h0, &at); out[1] = std::array::from_fn(|i| -0.5 * (x[i] + (u[i] - v[i]) / (2. * E))); }
    let (near, turned) = third(g, &mut r, &h, q, &neg, &m);
    // field: -(G^2 + G') dz on each field line
    { let worn = |legs: &[(&M4, V4)]| -> V4 { let ks: Vec<V4> = legs.iter().map(|x| x.1).collect(); let base = props(g.p, &ks); let phi = |z: f64| props(g.p, &[[z.sqrt(), 0., 0., 0.], [1., 2., 3., 0.]])[1][2]; let [u, v] = [1e-3, -1e-3].map(|e| { let mut p = base; for s in 1..1usize << ks.len() { if p[s][2] == 0. { continue; } let k = ks.iter().enumerate().filter(|x| s >> x.0 & 1 == 1).fold(zero, |k, x| plus(&k, x.1)); let z = dot(&k, &k); let slope = (phi(z * 1.0001) - phi(z * 0.9999)) / (2e-4 * z); p[s][2] += e * (phi(z).powi(2) + slope) * dot(&k, &on(&h0, &k)); } bare_by(&p, legs).phi }); std::array::from_fn(|i| (u[i] - v[i]) / 2e-3) };
      for i in 0..6 { add(&mut out[2], half(i), worn(&[(&m[i], neg), (&m[i], *l), (&h, *q)])); add(&mut out[2], -half(i), worn(&[(&line(&kq, &turned[i]), kq), (&m[i], *l)])); } }
    // graviton line: -G S3(h0) G minus transport of G
    { let change = |r: &mut Room, k: &V4, xs: &[M4]| -> Vec<M4> { let gx: Vec<M4> = xs.iter().map(|x| line(k, x)).collect(); let s = third(g, r, &h0, &zero, k, &gx).1; let to = |e: f64| plus(k, &times(e, &on(&h0, k))); xs.iter().zip(&s).map(|(x, s)| lin(-1., &line(k, s), 0.5, &lin(0.5 / E, &line(&to(E), x), -0.5 / E, &line(&to(-E), x)))).collect() };
      let d = change(&mut r, &neg, &all); let s = third(g, &mut r, &h, q, &neg, &d).1; for (i, e) in all.iter().enumerate() { add(&mut out[3], 0.5, field(&[(&d[i], neg), (e, *l), (&h, *q)])); add(&mut out[3], -0.5, field(&[(&line(&kq, &s[i]), kq), (e, *l)])); }
      let d = change(&mut r, &kq, &turned); for i in 0..6 { add(&mut out[3], -half(i), field(&[(&d[i], kq), (&m[i], *l)])); } }
    // brackets
    { let own = third(g, &mut r, &h, q, q, &[h]).0[0]; let b: Vec<M4> = m.iter().map(|m| bracket(&h, m, &h0)).collect(); let s = third(g, &mut r, &h, q, &kq, &b).0;
      for (i, m) in m.iter().enumerate() { let c = half(i); add(&mut out[4], -c, field(&[(m, neg), (&b[i], plus(l, q))])); add(&mut out[4], -c, field(&[(m, *l), (&b[i], kq)])); add(&mut out[4], -c, tree(&Default::default(), &Default::default(), &[(&h, *q), (&bracket(m, m, &h0), zero)]).phi); add(&mut out[4], c, field(&[(&bracket(&line(&kq, &turned[i]), m, &h0), *q)]));
        let j = all.iter().fold(s[i], |j, e| lin(1., &j, inner(&near[i], &bracket(&h, e, &h0)) + inner(&own, &bracket(m, e, &h0)), e)); add(&mut out[4], c, field(&[(&line(&kq, &j), kq), (m, *l)])); } }
    out
}
/// Catches signs, weights and vertices h^3, h^4 for phi at q not equal to -p, and the loop point of bend::single.
#[test]
fn identity() {
    let st = crate::tests::state(); let g = Grav::new(&st, [0.; 2], 0.); let q = [0., 0., 0.7, 0.5]; let mut seen = [0f64; 5];
    for l in [[0.3, -0.2, 0.5, 0.4], [1.1, 0.4, -0.7, 0.9], [-0.1, 0.9, 0.2, 2.3]] { for (a, b) in [(0, 5), (3, 5), (3, 4), (1, 1), (1, 3)] { let x = parts(&g, &l, &q, a, b); for (s, x) in seen.iter_mut().zip(&x) { *s = x.iter().fold(*s, |s, x| s.max(x.abs())); } for k in 0..4 { let sum: f64 = x[1..].iter().map(|v| v[k]).sum(); assert!((x[0][k] - sum).abs() < 1e-6 * (1. + x[0][k].abs()), "{l:?} {a} {b} {k}: {:e} {sum:e}", x[0][k]); } } }
    println!("{seen:?}"); assert!(seen.iter().all(|x| *x > 1e-2));
}
