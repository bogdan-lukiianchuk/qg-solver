//! Cross-checks with known answers.
use crate::{diag::*, geo::*, num::*, verts::*, w2::*};
use crate::geo::V4;
fn run(k: &[R2], coef: f64, ch: Vec<Vec<(f64, Vfun)>>, n: usize) -> Vec<f64> { runm(k, coef, ch, n, 0.) }
fn runm(k: &[R2], coef: f64, ch: Vec<Vec<(f64, Vfun)>>, n: usize, m2: f64) -> Vec<f64> { let t = topologies(k, coef, &ch, true); let (q, r) = (ends(n), gl(10, 0., 1.)); let mut o = vec![0.; ch.len()]; for t in &t { t.fast(&q, &r, m2, &mut o); } o }
fn one(h: Vec<M4>) -> Vec<(f64, Vfun<'static>)> { vec![(1., scalar(&h))] }
fn v4(k: R2) -> V4 { [k[0], k[1], 0., 0.] }
/// Polarizations invariant under rotations in the (2, 3) plane: otherwise one cannot set q3 = 0.
fn inv(a: f64, b: f64, c: f64, d: f64) -> M4 { let mut m = [0.; 16]; m[0] = a; m[5] = b; m[1] = c; m[4] = c; m[10] = d; m[15] = d; m }
/// Scalar two-point function: known form factors, coefficients at the logarithm and constants; direct and fast calculation.
#[test]
fn two_point() {
    for s in [1f64, 2.3] { let k = [[s, 0.], [-s, 0.]]; let w = W2::new(3);
        for h in [inv(0., 1., 0., -0.5), inv(0., 1., 0., 1.), inv(0.3, 1., -0.7, 0.4)] {
            let a = run(&k, 0.5, vec![one(vec![h, h])], 30)[0]; let p = w.parts([v4(k[0]), v4(k[1]), [0.; 4], [0.; 4]], &[h, h], 0.);
            let b: f64 = p.iter().zip(SCALAR).map(|(x, y)| x * y).sum(); println!("{a:.12} {b:.12} {p:?}"); assert!((a - b).abs() < 1e-10, "{a} {b}");
        } }
}
/// Two-point functions: W2 coefficients of all fields; for Weyl and vector with ghosts (Vec1 - 2 scalars) a1 = 1/40 and 1/10, a2 = -a1/3, as for conformal fields.
#[test]
fn two_point_spin() {
    use crate::spin::*;
    for f in ALL { let mut a = vec![]; let mut y = vec![]; for s in [1f64, 2.3, 0.6] { let k = [[s, 0.], [-s, 0.]]; let w = W2::new(3); for h in [inv(0., 1., 0., -0.5), inv(0., 1., 0., 1.), inv(0.3, 1., -0.7, 0.4)] { y.push(run(&k, f.coef(), vec![vec![(1., vertex(f, &k, &[h, h]))]], 40)[0]); a.push(w.parts([v4(k[0]), v4(k[1]), [0.; 4], [0.; 4]], &[h, h], 0.).to_vec()); } }
        let q = crate::cut::lsq(&a, &y); let e = a.iter().zip(&y).map(|(a, y)| (a.iter().zip(&q).map(|(x, y)| x * y).sum::<f64>() - y).abs()).fold(0., f64::max); println!("{f:?}: {q:.12?}, x3600: {:.7?}, residual {e:.1e}", q.iter().map(|x| x * 3600.).collect::<Vec<_>>());
        assert!(e < 1e-8); for i in 0..4 { assert!((q[i] - f.w2()[i]).abs() < 1e-8, "{f:?} {i}"); } }
    let (w, v, s) = (Field::Weyl.w2(), Field::Vec1.w2(), SCALAR); assert!((w[0] - 3. * s[0]).abs() < 1e-15 && (v[0] - 2. * s[0] - 12. * s[0]).abs() < 1e-15 && (w[2] + w[0] / 3.).abs() < 1e-15 && (v[2] - 2. * s[2] + 0.1 / 3.).abs() < 1e-15);
}
/// Divergence invariance at fixed momenta: a longitudinal leg l and a longitudinal leg p give contact terms with three legs.
#[test]
fn ward_metric() { for f in crate::spin::ALL { ward(f); } }
fn ward(f: crate::spin::Field) {
    let n = 40; let one = |k: &[R2], h: Vec<M4>| -> Vec<Vec<(f64, Vfun)>> { vec![vec![(1., crate::spin::vertex(f, k, &h))]] }; let (p, l): (R2, R2) = ([1., 0.], [0.35, 0.62]); let m = |a: R2| [-a[0], -a[1]]; let ad = |a: R2, b: R2| [a[0] + b[0], a[1] + b[1]];
    let lie = |h: &M4, k: R2, q: R2, xi: R2| -> M4 { let (k, q, xi) = (v4(k), v4(q), v4(xi)); let hx: V4 = std::array::from_fn(|n| (0..4).map(|l| h[4 * l + n] * xi[l]).sum()); let c = dot(&xi, &k); std::array::from_fn(|i| c * h[i] + q[i / 4] * hx[i % 4] + q[i % 4] * hx[i / 4]) };
    let (h, e) = (inv(0.2, 1., 0.3, -0.5), inv(0.7, -0.4, 0.5, 0.9)); let xi = [0.8, -0.45];
    for (k, pol) in [([p, m(p), l, m(l)], [h, h, e]), ([l, m(l), p, m(p)], [e, e, h])] {
        let q = k[3]; let a4 = run(&k, f.coef(), one(&k, vec![pol[0], pol[1], pol[2], lie(&ID, [0.; 2], q, xi)]), n)[0];
        let mut t = a4; let mut big = a4.abs();
        for j in 0..3 { let (a, b) = ((j + 1) % 3, (j + 2) % 3); let k3 = [k[a], k[b], ad(k[j], q)]; let x = run(&k3, f.coef(), one(&k3, vec![pol[a], pol[b], lie(&pol[j], k[j], q, xi)]), n)[0]; big = big.max(x.abs()); t += x; }
        println!("{f:?}: loop: {a4:.10}, remainder {t:.2e}, largest term {big:.3}"); assert!(t.abs() < 1e-8 * big);
    }
}
/// Direct calculation (three parameters) and fast one (two) give the same; the numerator does not depend on the shift of the loop momentum.
#[test]
fn slow_vs_fast() {
    let k = [[1., 0.], [-1., 0.], [0.35, 0.62], [-0.35, -0.62]]; let (h, e) = (inv(0., 1., 0., -0.5), inv(0.7, -0.4, 0.5, 0.9)); let ch = vec![one(vec![h, h, e, e])];
    let t = topologies(&k, 0.5, &ch, false); let (q, r) = (ends(30), gl(10, 0., 1.));
    let mut tot = [0.; 2]; for t in &t { let (mut a, mut b) = ([0.], [0.]); t.slow(24, &mut a); t.fast(&q, &r, 0., &mut b); assert!((a[0] - b[0]).abs() < 1e-6 * (1. + b[0].abs()), "{:?} {a:?} {b:?}", t.r); tot[0] += a[0]; tot[1] += b[0]; }
    println!("{tot:?}");
    // another order of legs = another origin of the loop momentum
    let k2 = [k[2], k[0], k[3], k[1]]; let c = run(&k2, 0.5, vec![one(vec![e, h, e, h])], 30)[0]; assert!((c - tot[1]).abs() < 1e-8 * c.abs(), "{c} {}", tot[1]);
}
/// Saved numbers of the first version (out/reference.txt, nf 24, nx 10): after each speed-up the kernel is the same. Tolerance 2e-9 of the full loop - the quadrature error of the first version.
#[test]
fn reference() {
    let t = std::fs::read_to_string(format!("{}/out/reference.txt", env!("CARGO_MANIFEST_DIR"))).unwrap(); let num = |l: &str| -> Vec<f64> { l.split_whitespace().filter_map(|x| x.parse().ok()).collect() }; let l: Vec<&str> = t.lines().collect(); let mut n = 0;
    for b in l.chunks(5) { let tau = num(b[0])[0]; let k = crate::kernel::kernel(tau, crate::kernel::Prec { nx: 10, nf: 24, slow: false, all: true }, &[crate::spin::Field::Scalar])[0]; let (f, w) = (num(b[1]), num(b[2])); for i in 0..5 { n += 1; let m = f[..3].iter().fold(0f64, |a, x| a.max(x.abs())); assert!((k.full[i] - f[i]).abs() < 2e-9 * m && (k.w2[i] - w[i]).abs() < 2e-9 * m, "{tau} {i}: {} {}", k.full[i], f[i]); } }
    assert_eq!(n, 35);
}
/// Fast numerators against general-form polynomials: the same channels, fields and orders.
#[test]
fn quick_numerators() {
    use crate::{quick::*, spin::*}; let k = [[1., 0.], [-1., 0.], [0.35, 0.62], [-0.35, -0.62]]; let p = [inv(0., 1., 0., -0.5), inv(0.3, 1., -0.7, 0.4), inv(0.7, -0.4, 0.5, 0.9), inv(-0.2, 0.6, 0.1, 0.3)];
    let ix: [([u8; 4], usize, f64); 5] = [([0, 0, 2, 2], 0, 0.2), ([0, 0, 3, 3], 0, 0.4), ([1, 1, 2, 2], 0, -0.3), ([1, 1, 3, 2], 1, 1.), ([0, 1, 2, 3], 1, 0.7)]; let cs: Vec<Combo> = ix.iter().map(|(pol, ch, w)| Combo { ch: *ch, w: *w, pol: *pol }).collect(); let hs: Vec<Vec<M4>> = ix.iter().map(|x| x.0.iter().map(|i| p[*i as usize]).collect()).collect();
    for nl in [4, 3] { let k = if nl == 4 { k.to_vec() } else { vec![[1., 0.], [0.35, 0.62], [-1.35, -0.62]] }; let pr: Vec<Prep> = hs.iter().map(|h| Prep::new(&k, &h[..nl])).collect(); let (q, r) = (ends(12), gl(8, 0., 1.));
        for f in ALL { let ch = (0..2).map(|c| cs.iter().zip(&hs).filter(|x| x.0.ch == c).map(|(x, h)| (x.w * f.coef(), vertex(f, &k, &h[..nl]))).collect()).collect::<Vec<_>>(); let sum = |t: Vec<Topo>| { let mut o = vec![0.; 2]; for t in t { t.fast(&q, &r, 0., &mut o); } o }; let (a, b) = (sum(topologies(&k, 1., &ch, true)), sum(all(&pr, &[f], &cs, 2, &k)));
            println!("{nl} legs, {f:?}: {a:?} {b:?}"); for i in 0..2 { assert!((a[i] - b[i]).abs() < 1e-11 * a[i].abs().max(1e-2)); } } }
}
/// The remainder W - W2 of each field is zero when both internal legs are longitudinal: therefore the answer does not depend on the gauge parameter alpha.
#[test]
fn longitudinal() { for tau in [0.4, 7.] { for (f, k) in crate::spin::ALL.iter().zip(crate::kernel::kernel(tau, crate::kernel::Prec { nx: 6, nf: 24, slow: false, all: true }, &crate::spin::ALL)) { let big = k.full[0].abs().max(k.full[1].abs()); println!("{f:?}, tau = {tau}: {:.1e} {:.1e} with loop {:.1e} {:.1e}", k.rest(3), k.rest(4), k.full[3], k.full[4]); assert!(k.rest(3).abs().max(k.rest(4).abs()) < 1e-6 * big); } } }
/// Infrared logarithms of individual diagrams: subtraction at zero mass against a small mass, for all fields.
#[test]
fn soft_lines() {
    use crate::spin::*; let k = [[1., 0.], [-1., 0.], [0.35, 0.62], [-0.35, -0.62]]; let (h, e) = (inv(0., 1., 0., -0.5), inv(0.7, -0.4, 0.5, 0.9));
    for f in ALL { let v = |m2: f64, n: usize| runm(&k, f.coef(), vec![vec![(1., vertex(f, &k, &[h, h, e, e]))]], n, m2)[0]; let (a, a2, b, c) = (v(0., 24), v(0., 32), v(1e-5, 120), v(4e-5, 120)); println!("{f:?}: {a:.10} {a2:.10}, with mass {b:.8} {c:.8}"); assert!((a - a2).abs() < 1e-7 * a.abs() && (a - b).abs() < 2e-3 * a.abs() && (a - b).abs() < 0.4 * (a - c).abs() + 1e-6); }
}
/// Photon in a loop of charged particles, external momentum 1, internal l^2 = tau; the mass m2 in the loop is small. Returns [transverse part, longitudinal part] and the one-loop slope in ln p^2.
fn photon(fermi: bool, tau: f64, m2: f64, nx: usize, n: usize) -> ([f64; 2], f64) {
    let e: Vec<V4> = (0..4).map(|i| std::array::from_fn(|j| (i == j) as u8 as f64)).collect(); let l = tau.sqrt(); let co = if fermi { -0.5 } else { 1. };
    let vf = |e: &[V4], k: &[R2]| -> Vec<(f64, Vfun<'static>)> { if fermi { (0..2).map(|c| (0.5, fermion(e, k, c))).collect() } else { vec![(1., charged(e))] } };
    let ext = |s: f64| { let k = [[s, 0.], [-s, 0.]]; let ch = (1..4).flat_map(|i| vf(&[e[i], e[i]], &k)).collect(); run(&k, co, vec![ch], n)[0] / 3. / (s * s) };
    let b = (ext(2.) - ext(1.)) / 4f64.ln(); let mut o = [0.; 2];
    for (t, w) in gl(nx, 0., 0.5 * PI) { let (c, sn) = (t.cos(), t.sin()); let k = [[1., 0.], [-1., 0.], [l * c, l * sn], [-l * c, -l * sn]]; let (mut tr, mut lo) = (vec![], vec![]);
        for i in 1..4 { for u in [[-sn, c, 0., 0.], e[2], e[3]] { tr.extend(vf(&[e[i], e[i], u, u], &k)); } let u = [c, sn, 0., 0.]; lo.extend(vf(&[e[i], e[i], u, u], &k)); }
        let r = runm(&k, co, vec![tr, lo], n, m2); for i in 0..2 { o[i] += w * 4. / PI * sn * sn * r[i] / 3.; } }
    (o, b)
}
/// One-loop slope: scalar 1/3, Dirac 4/3 (up to a common sign and factor).
#[test]
fn photon_one_loop() { let (s, f) = (photon(false, 2., 1e-3, 2, 20).1, photon(true, 2., 1e-3, 2, 20).1); println!("{s} {f}"); assert!((f / s - 4.).abs() < 1e-6); }
fn two_loop(fermi: bool, want: f64) {
    let r: Vec<([f64; 2], f64)> = [100., 200., 400.].iter().map(|&t| photon(fermi, t, 1e-5, 6, 130)).collect(); let b = r[0].1; let f: Vec<f64> = r.iter().map(|x| x.0[0]).collect();
    // f = a + c/t + (d ln t + e)/t^2: slope in 1/t between neighboring points, then extrapolation
    let (s1, s2) = ((f[0] - f[1]) / (0.01 - 0.005), (f[1] - f[2]) / (0.005 - 0.0025)); let c = -0.5 / b * (2. * s2 - s1);
    println!("fermion {fermi}: {:.4} {:.4} -> {c:.4}, expected {want}; longitudinal part {:?}; f = {f:?}, constant {:.3e}", -0.5 * s1 / b, -0.5 * s2 / b, r.iter().map(|x| x.0[1]).collect::<Vec<_>>(), f[2] - s2 * 0.0025);
    for x in &r { assert!(x.0[1].abs() < 1e-3 * (f[0] * 100.).abs().max(1.)); } assert!((c / want - 1.).abs() < 0.02);
}
/// A longitudinal internal photon gives nothing; the coefficient at 1/l^2 at large l^2 is the two-loop correction: scalar 3 alpha/pi (12), fermion 3 alpha/4 pi (3).
/// For the scalar at fixed l there is also a constant, the mass shift: in the integral over l it is scaleless, the difference of two l^2 is taken.
#[test]
fn photon_two_loop_scalar() { two_loop(false, 12.); }
#[test]
fn photon_two_loop_fermion() { two_loop(true, 3.); }
/// Fermion kernel as a whole: K = -t Pi4/2b, dK/dln t - distribution in the photon virtuality (Neubert, hep-ph/9412265), normalization int w dln t = 3, w = 8t{...}.
#[test]
fn photon_kernel() {
    let li2 = |x: f64| { let q = gl(40, 0., 1.); -q.iter().map(|(t, w)| w * (-x * t).ln_1p() / t).sum::<f64>() };
    let w = |t: f64| { let l = t.ln(); 8. * t * if t < 1. { (1.75 - l) * t + (1. + t) * (li2(-t) + l * t.ln_1p()) } else { 1. + l + (0.75 + 0.5 * l) / t + (1. + t) * (li2(-1. / t) - l * (1. / t).ln_1p()) } };
    let kk = |t: f64| { let (s, b) = photon(true, t, 1e-5, 12, 110); -0.5 * s[0] * t / b };
    for t in [0.2, 5.] { let h: f64 = 0.05; let d = (kk(t * (1. + h)) - kk(t * (1. - h))) / ((1. + h) / (1. - h)).ln(); println!("t = {t}: K = {:.6}, dK/dln t = {d:.6}, formula {:.6}, ratio {:.6}", kk(t), w(t), d / w(t)); assert!((d / w(t) - 1.).abs() < 2e-3); }
}
