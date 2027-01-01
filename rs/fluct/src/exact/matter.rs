use super::*; use crate::exact::*;
#[test]
fn exact_verts() { let mut r = 12345u64; let mut worst = 0f64; for s in [-0.2, 0., 0.3, 0.5, 1.] { for _ in 0..5 { let h = sym(&mut r); let q: V4 = std::array::from_fn(|_| rnd(&mut r)); let p: V4 = std::array::from_fn(|_| rnd(&mut r));
    let v = mixed(2, 0.01, &|x| { let hh = h.map(|y| y * (x[0] + x[1])); let (k, rg, gi, e) = kin(s, &hh); let qq = |m: &M| (0..16).map(|i| m[i] * q[i / 4] * q[i % 4]).sum::<f64>(); let mut f = 0.; for i in 0..4 { let a: M = std::array::from_fn(|j| q[j / 4] * (j % 4 == i) as u8 as f64 - q[j % 4] * (j / 4 == i) as u8 as f64); let b = mul(&mul(&gi, &a), &gi); f += 0.25 * rg * (0..16).map(|n| b[n] * a[n]).sum::<f64>(); } vec![0.5 * qq(&k), 0.5 * qq(&e), 0.5 * 2. * f] });
    // d^2/d(x0)d(x1) f(x0+x1) = f'' ; vertex = f''/2 * 2 (action with 1/2)
    for f in 0..3 { let (u, _) = verts(f, &h, &q, &p); let w = u[0] + s * u[1]; let d = (w - v[f]).abs() / (1. + v[f].abs()); worst = worst.max(d); assert!(d < 1e-6, "s {s} field {f}: {w} {}", v[f]); } } } println!("largest discrepancy {worst:.1e}"); }
