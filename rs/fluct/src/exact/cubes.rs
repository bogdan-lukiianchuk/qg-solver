use super::*; use crate::{exact::{rnd, sym}, geom::{first, lie, modes}}; use gamma2::{geo::{acc, Geo, ID}, vert};
fn vec4(r: &mut u64, k: f64) -> V4 { std::array::from_fn(|_| k * rnd(r)) }
/// Symmetric traceless matrix.
fn flat(r: &mut u64) -> M4 { let mut h = sym(r); let t = (h[0] + h[5] + h[10] + h[15]) / 4.; acc(&mut h, -t, &ID); h }
fn unit(i: usize, b: f64, n: i32) -> Cubes { let mut c = [0.; 6]; c[i] = 1.; Cubes { c, b, n } }
fn neg(k: &V4) -> V4 { k.map(|x| -x) }
fn sum(k: &[V4]) -> V4 { std::array::from_fn(|a| k.iter().map(|k| k[a]).sum()) }
/// Different code: gamma2 expands g = 1 + sum of legs, composite legs e^h are symmetrized products.
fn older(k: &[V4], h: &[M4]) -> [f64; 6] {
    fn split(f: usize) -> Vec<Vec<usize>> { if f == 0 { return vec![vec![]]; } let a = f & f.wrapping_neg(); let mut o = vec![]; let r = f ^ a; let mut s = r; loop { for mut t in split(r ^ s) { t.push(a | s); o.push(t); } if s == 0 { break; } s = (s - 1) & r; } o }
    fn word(h: &[M4], m: usize) -> M4 { fn go(h: &[M4], m: usize, p: &M4, o: &mut M4) { if m == 0 { return acc(o, 1., p); } for i in 0..h.len() { if m >> i & 1 == 1 { go(h, m ^ (1 << i), &mm(p, &h[i]), o); } } } let mut o = [0.; 16]; go(h, m, &ID, &mut o); o.map(|x| x / [1., 1., 2., 6., 24.][m.count_ones() as usize]) }
    let n = k.len(); let mut o = [0.; 6]; for b in split((1 << n) - 1) { if b.len() < 3 { continue; } let mut q = [[0.; 4]; 4]; for (i, m) in b.iter().enumerate() { for j in 0..n { if m >> j & 1 == 1 { acc(&mut q[i], 1., &k[j]); } } } let mut g = Geo::new(q, true); for (i, m) in b.iter().enumerate() { g.set(i, &word(h, *m)); } let top = (1 << b.len()) - 1; for s in 1..=top { g.fill(s); } for (o, v) in o.iter_mut().zip(vert::cubes(&g, top)) { *o += v; } } o
}
fn three(q: &Cubes, k: &[V4; 3], h: &[M4; 3]) -> [f64; 2] { let w: [Wave; 3] = std::array::from_fn(|i| q.wave(&h[i], &k[i])); q.form(&w[0].soft, &w[1].soft, &w[2].soft) }
fn four(q: &Cubes, k: &[V4; 4], h: &[M4; 4]) -> [f64; 2] { let w: [Wave; 4] = std::array::from_fn(|i| q.wave(&h[i], &k[i])); q.four([&w[0], &w[1], &w[2], &w[3]]) }
/// Each cube without smearing against the old code: random traceless h and momenta.
#[test]
fn exact_older() { let mut r = 31u64; for _ in 0..6 { let h: [M4; 4] = [0; 4].map(|_| flat(&mut r)); let k: [V4; 3] = [0; 3].map(|_| vec4(&mut r, 2.)); let k3 = [k[0], k[1], neg(&sum(&k[..2]))]; let k4 = [k[0], k[1], k[2], neg(&sum(&k))]; let (a, b) = (older(&k3, &h[..3]), older(&k4, &h));
    for i in 0..6 { let q = unit(i, 1., 0); let (x, y) = (three(&q, &k3, &[h[0], h[1], h[2]])[0], four(&q, &k4, &h)[0]); println!("{i}: {x:+.8} {:+.8}; {y:+.8} {:+.8}", a[i], b[i]); assert!((x - a[i]).abs() < 1e-11 * (1. + a[i].abs()) && (y - b[i]).abs() < 1e-11 * (1. + b[i].abs()) && a[i].abs() > 1e-4 && b[i].abs() > 1e-4, "{i}"); } } }
/// Volume-preserving change of coordinates (q c = 0): V4 with the change wave and three V3 with h shifted in first order sum to zero - for any smearing and for each cube, and the same for the derivative in b.
#[test]
fn exact_shift() { let mut r = 77u64; for (b, n) in [(1., 0), (1.3, 1), (4., 3)] { for _ in 0..3 { let h: [M4; 3] = [0; 3].map(|_| flat(&mut r)); let k: [V4; 3] = [0; 3].map(|_| vec4(&mut r, 1.5)); let q = neg(&sum(&k)); let mut c = vec4(&mut r, 1.); let p = dot(&c, &q) / dot(&q, &q); for a in 0..4 { c[a] -= p * q[a]; }
    for i in 0..6 { let u = unit(i, b, n); let a = four(&u, &[k[0], k[1], k[2], q], &[h[0], h[1], h[2], lie(&ID, &[0.; 4], &q, &c)]); let mut s = a; for j in 0..3 { let (x, y) = ((j + 1) % 3, (j + 2) % 3); let v = three(&u, &[k[x], k[y], sum(&[k[j], q])], &[h[x], h[y], first(0., &h[j], &k[j], &q, &c)]); for m in 0..2 { s[m] += v[m]; } } println!("{i} n {n}: {a:?} {s:?}"); assert!(a[0].abs() > 1e-8); for m in 0..2 { assert!(s[m].abs() < 1e-10 * a[m].abs().max(a[0].abs()), "{i} {n}: {s:?} {a:?}"); } } } } }
/// Rate of the vertex against the difference in the scale of all momenta.
#[test]
fn exact_rate() { let mut r = 5u64; let h: [M4; 4] = [0; 4].map(|_| flat(&mut r)); let k: [V4; 3] = [0; 3].map(|_| vec4(&mut r, 1.5)); let k4 = [k[0], k[1], k[2], neg(&sum(&k))]; let k3 = [k[0], k[1], neg(&sum(&k[..2]))]; let q = Cubes { c: [0.3, -0.7, 1.1, 0.4, -0.9, 0.6], b: 0.8, n: 2 }; let e = 1e-4; let g = |f: &dyn Fn(f64) -> [f64; 2]| (f(1. + e)[0] - f(1. - e)[0]) / (2. * e);
    for f in [&(|s: f64| three(&q, &k3.map(|k| k.map(|x| s * x)), &[h[0], h[1], h[2]])) as &dyn Fn(f64) -> [f64; 2], &|s: f64| four(&q, &k4.map(|k| k.map(|x| s * x)), &h)] { let v = f(1.); let (a, b) = (Cubes::rate(&v, -0.3), 4.3 * v[0] - g(f)); println!("{a} {b}"); assert!((a - b).abs() < 1e-6 * (1. + b.abs()) && v[1].abs() > 1e-3); } }
/// For a constant external h there are no vertices, for spin 2 the linear R is zero, and the entry in the line reads back.
#[test]
fn exact_still() { let q = Cubes { c: [0.3, -0.7, 1.1, 0.4, -0.9, 0.6], b: 0.8, n: 1 }; let l = [0., 0., 0.6, 0.8]; let m = modes([0.6, 0.8]); let e = modes([0., 1.]); for h in &e { for a in &m { for b in &m { assert!(three(&q, &[[0.; 4], neg(&l), l], &[*h, *a, *b])[0].abs() < 1e-13); assert!(four(&q, &[[0.; 4], [0.; 4], neg(&l), l], &[*h, *h, *a, *b])[0].abs() < 1e-13); } } }
    for (i, a) in m.iter().enumerate() { let x = q.wave(a, &l); assert!((x.raw.split(1.).r.abs() < 1e-14) == (i < 5)); } let line = "2:1:gauss:0.041/-0.08,1,0"; let (c, l) = Cubes::split(line); assert!(c.is_none() && l == line); let s = q.tag() + line; let (c, l) = Cubes::split(&s); assert!(c == Some(q) && l == line); assert!(Cubes::split(&(Cubes { c: [0.; 6], ..q }.tag() + line)).0.is_none()); }
