use super::*; use crate::exact::*;
#[test]
fn exact_volume() { let mut r = 777u64; let mut worst = 0f64; for s in [-0.2, 0.3, 0.5, 1.] { for _ in 0..4 { let h: [M4; 4] = [0; 4].map(|_| sym(&mut r)); let k = [[0.; 4]; 4];
    let f = |x: &[f64], l: &[usize]| { let mut m = [0.; 16]; for (x, i) in x.iter().zip(l) { m = add(&m, *x, &h[*i]); } vec![-kin(s, &m).1 / s] };
    let two = mixed(2, 0.01, &|x| f(x, &[0, 1]))[0]; assert!((two - 0.5 * (0..16).map(|i| h[0][i] * h[1][i]).sum::<f64>()).abs() < 1e-6);
    for (p, l) in [(Parts::one(s), vec![0, 2, 3]), (Parts::two(s), vec![0, 1, 2, 3])] { let v = mixed(l.len(), 0.02, &|x| f(x, &l))[0]; let mut o = vec![0.; p.len()]; p.act(&k, &h, &mut o, 1.); let d = (o[p.len() - 1] - v).abs() / (1. + v.abs()); worst = worst.max(d); assert!(d < 1e-5, "s {s} {l:?} {} {v}", o[p.len() - 1]); } } } println!("volume: {worst:.1e}"); }
/// Defining equality: the derivative of g(h) along delta h equals the Lie derivative of g, orders 0, 1, 1, 2 in two waves.
#[test]
fn exact_ghost() { let mut r = 99u64; let mut worst = 0f64; for s in [-0.3, 0., 0.3, 0.5, 1.] { for _ in 0..4 { let (h1, h2) = (sym(&mut r), sym(&mut r)); let v = |r: &mut u64| -> V4 { std::array::from_fn(|_| rnd(r)) }; let (p1, p2, q, c) = (v(&mut r), v(&mut r), v(&mut r), v(&mut r));
    let x0 = lie(&I, &[0.; 4], &q, &c); let (x1, x2, x12) = (first(s, &h1, &p1, &q, &c), first(s, &h2, &p2, &q, &c), second(s, (&h1, &p1), (&h2, &p2), &q, &c));
    let g12: Vec<f64> = mixed(2, 0.01, &|e| metric(s, &add(&h1.map(|x| x * e[0]), e[1], &h2)).to_vec()); let g12: M4 = std::array::from_fn(|i| g12[i]); let ps: V4 = std::array::from_fn(|i| p1[i] + p2[i]);
    let d1 = mixed(2, 0.01, &|e| { let h = add(&h1.map(|x| x * e[0]), e[1], &add(&x0, e[0], &x1)); metric(s, &h).to_vec() }); let l1 = lie(&h1, &p1, &q, &c); let d2 = mixed(3, 0.02, &|e| { let h = add(&h1.map(|x| x * e[0]), e[1], &h2); let x = add(&add(&add(&x0, e[0], &x1), e[1], &x2), e[0] * e[1], &x12); metric(s, &add(&h, e[2], &x)).to_vec() }); let l2 = lie(&g12, &ps, &q, &c);
    for i in 0..16 { let d = (d1[i] - l1[i]).abs().max((d2[i] - l2[i]).abs()); worst = worst.max(d); assert!(d < 1e-5, "s {s} {i}: {} {} {} {}", d1[i], l1[i], d2[i], l2[i]); } } } println!("ghosts: {worst:.1e}"); }
/// Powers in s: direct calculation at s = 0.3 and -0.1 against assembly from 0, 1/2, 1.
#[test]
fn exact_degree() { let at = |s: f64| node(1.3, 0.9, 1.1, 1., &Parts::one(s), &Parts::two(s)); let [x, y, z] = [0., 0.5, 1.].map(at); let mut worst = [0f64; 3]; for s in [0.3, -0.1, 0.77] { let d = at(s); let [q, l] = crate::hh::weights(s); for i in 0..d.a.len() { worst[0] = worst[0].max((d.a[i] - l[0] * x.a[i] - l[2] * z.a[i]).abs() / (1. + d.a[i].abs())); } for i in 0..d.b.len() { worst[1] = worst[1].max((d.b[i] - q[0] * x.b[i] - q[1] * y.b[i] - q[2] * z.b[i]).abs() / (1. + d.b[i].abs())); } for e in 0..2 { for k in 0..2 { worst[2] = worst[2].max((d.g[e][k] - q[0] * x.g[e][k] - q[1] * y.g[e][k] - q[2] * z.g[e][k]).abs() / (1. + d.g[e][k].abs())); } } } println!("powers: {worst:?}"); assert!(worst.iter().all(|w| *w < 1e-11)); }
