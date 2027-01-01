use crate::{geo::*, num::*, point::*, sphere, wave::*};
use loops::func::Fun;
/// Smooth trial state: C and D change with z, the denominators are far from zero.
pub(crate) fn toy() -> Point { let ps: Vec<f64> = std::iter::once(0.).chain((0..40).map(|i| 0.03 * 1.18f64.powi(i))).collect(); let f = |g: &dyn Fn(f64) -> f64| Fun::engine(&ps, &ps.iter().map(|p| g(p * p)).collect::<Vec<_>>(), 2., 8.); Point { w: 0.4, a: 2., c: f(&|z| -0.5 - 0.2 / (1. + z)), d: f(&|z| 0.3 + 0.2 / (1. + 0.5 * z)), eta: 0.1, hold: None, own: None, lift: [[0.; 3]; 2] } }
/// The TT - TT vertex of the action against the formula of section 3 of docs/formulas.md (s = 0, modes normalized).
#[test]
fn vertex() {
    let p: V = [0.3, 0.1, -0.2, 0.4].map(N::r); let q: V = [0.7, -0.5, 0.6, 0.2].map(N::r); let neg = |v: &V| sc(v, -1.); let kb = neg(&add(&p, &q)); let seed = |k: &V| -> [M; 5] { tt(k) }; let (e, f) = (seed(&q), seed(&kb));
    let pr = |x: &M, t: &[M; 5]| -> M { let mut o = [[O; 4]; 4]; for m in t { let c = tr(m, x); for i in 0..4 { for j in 0..4 { o[i][j].axpy(c, m[i][j]); } } } o };
    let (pp, k, kj) = (dot(&p, &p), dot(&q, &q), dot(&kb, &kb)); for (i, j) in [(0, 0), (1, 3), (4, 2), (3, 3)] {
        let (a, b) = (&e[i], &f[j]); let a1 = { let x = pr(a, &f); mat(|m, n| (x[m][n] - a[m][n].k(2.)).k(2.)) }; let b1 = { let x = pr(b, &e); mat(|m, n| (x[m][n] - b[m][n].k(2.)).k(2.)) }; let v = action(&p, &q, &kb, &Legs { a, b: Some(b), a1: Some(&a1), b1: Some(&b1) });
        let t = tr(a, b); let ph = mv(a, &p); let bb = dot(&mv(b, &p), &ph); let h = dot(&p, &ph) * dot(&p, &mv(b, &p)); let near = |x: N, y: N, s: &str| assert!((x.v[0][0] - y.v[0][0]).abs() < 1e-12, "{s}: {} {}", x.v[0][0], y.v[0][0]);
        near(v.b, -(k + kj + pp) * t - bb.k(4.), "-nabla^2"); near(v.w, -(pp.k(0.25) + (k + kj).k(0.25)) * t.k(2.), "w"); near(v.c[2], -(pp * (pp.k(0.25) - (k + kj).k(0.25)) * t).k(6.), "C(P)"); for n in [0, 1, 3, 4, 5] { near(v.c[n], O, "C"); }
        // D: values at P, K, K' and differences F[K',K], F[K,P], F[K',P]
        let half = (k + kj + pp) * t; near(v.d[2], (pp * (k + kj) - (k - kj) * (k - kj)) * t.k(0.5), "D(P)"); near(v.d[0], -(half * k).k(0.5), "D(K)"); near(v.d[1], -(half * kj).k(0.5), "D(K')"); near(v.d[3], -(half * k * kj).k(0.5) - (k * kj * bb).k(2.), "D[K,K']"); near(v.d[5], (kj * ((kj - k - pp) * bb + h)).k(2.), "D[K',P]"); near(v.d[4], (k * ((k - kj - pp) * bb + h)).k(2.), "D[K,P]");
    }
}
fn tt(k: &V) -> [M; 5] { let m = crate::wave::modes_at(k); [m[0], m[1], m[2], m[3], m[4]] }
/// Integral of the vector: order t^k, part tau.
pub struct Sum { pub a: [[f64; 10]; 2], pub b: [f64; 10], pub c: [f64; 10], pub mass: [[f64; 10]; 2], pub low: [f64; 10], pub zero: [f64; 10], pub side: f64 }
pub fn sums(p: &Point, n: usize, nt: usize, nf: usize) -> Sum {
    let (ga, gb, gc) = (Grid::new(Conf::A, nt, 1), Grid::new(Conf::B, nt, nf), Grid::new(Conf::C, nt, 1)); let mut o = Sum { a: [[0.; 10]; 2], b: [0.; 10], c: [0.; 10], mass: [[0.; 10]; 2], low: [0.; 10], zero: [0.; 10], side: 0. };
    for (z, w) in line(n) { let f = p.fs(z); let (a, b, c) = (ga.eval(&f), gb.eval(&f), gc.eval(&f)); let m = ga.mass(&f); let g = 1. / (16. * std::f64::consts::PI.powi(2)); let w = w * g;
        for k in 0..10 { o.a[0][k] += w * a[0][k][0].v[1][3]; o.a[1][k] += w * a[1][k][0].v[1][3]; o.b[k] += w * b[1][k][1].v[1][3]; o.c[k] += w * c[1][k][0].v[1][3]; o.zero[k] += w * z * a[0][k][0].v[1][1]; o.low[k] += w * z * (a[1][k][0].v[1][1].abs() * 0. + a[1][k][0].v[1][1]); o.side += w * b[1][k][0].v[1][3]; for i in 0..2 { o.mass[i][k] += w * m[i][k].v[1][2]; } } }
    o
}
/// Wave: covariance (order t^1 at om and l^2 l-slash) and two independent sources of rho1, the wave and the sphere.
#[test]
fn covariance() {
    let p = toy(); let s = sums(&p, 8, 8, 6); println!("Z1 {:?}\nc1 {:?}\nc1+c2 {:?}\nc1+c2+c3 {:?}\nt^1 om^0 {:?}\nt^1 om^1 {:?}\ntransverse {:e}", s.a[0], s.a[1], s.b, s.c, s.zero, s.low, s.side);
    let g = 1. / (16. * std::f64::consts::PI.powi(2)); let sph = |r1: f64, r2: f64| { let mut o = [[0.; 2]; 3]; for (y, w) in line(8) { let e = sphere::eval(&p.fy(y), r1, r2); for i in 0..3 { o[i][0] += g * w * e[i].v[1][0]; o[i][1] += g * w * e[i].v[1][2]; } } o };
    let poly = |v: &[f64; 10], r1: f64, r2: f64| MON.iter().zip(v).map(|(m, v)| v * r1.powi(m.0 as i32) * r2.powi(m.1 as i32)).sum::<f64>();
    for (r1, r2) in [(0., 0.), (0.1, 0.), (0., 0.1), (-0.2, 0.15)] { let z1 = poly(&s.a[0], r1, r2); let c1 = poly(&s.a[1], r1, r2); let c2 = poly(&s.b, r1, r2) - c1; let c3 = poly(&s.c, r1, r2) - c1 - c2; let b2 = (c3 - z1) / 2.; let b1 = (c2 + z1 / 2. + b2 / 2.) / 6.; let q = sph(r1, r2);
        assert!((c1 + 2. * z1).abs() < 1e-12 && (poly(&s.zero, r1, r2) - q[0][0]).abs() < 1e-7 && (b1 - q[0][1] + z1 / 3.).abs() < 2e-7, "{} {} {}", c1 + 2. * z1, poly(&s.zero, r1, r2) - q[0][0], b1 - q[0][1] + z1 / 3.);
        println!("({r1},{r2}): c1 + 2 Z1 = {:.2e}; dZ wave {:.8} sphere {:.8}; source rho1: wave {b1:.8} sphere {:.8}; rho2 {b2:.8}; mass {:?} slopes {:.6} {:.6}", c1 + 2. * z1, poly(&s.zero, r1, r2), q[0][0], q[0][1] - z1 / 3., &q[1..], poly(&s.mass[0], r1, r2), poly(&s.mass[1], r1, r2)); }
}
/// Exchange of the scalar phi with TT modes: Z1 = -(5/12) d~ int z dz G_T G_phi / 16 pi^2 against the direct calculation at finite p, sum (p h p)^2 = (2/3) p^4 sin^4. On the sphere at l = 1 this exchange is absent, so Z1 / 3 is subtracted from the source sigma1.
#[test]
fn scalar_slope() {
    let p = toy(); let pi = std::f64::consts::PI; let phi = |z: f64| { let r = p.a * (-z * z).exp(); (1. / (z + r), -2. * r * (1. + 2. * z * z) / (z + r).powi(2)) }; let g = |z: f64| { let r = p.raw(z); let a = r.kin[0].j[0][0] + r.rho[0].j[0][0]; (1. / a, -r.rho[0].j[1][0] / (a * a)) };
    let c = 1. / (16. * pi * pi); let flat: f64 = line(8).iter().map(|(z, w)| { let (a, b) = (g(*z), phi(*z)); -5. / 12. * c * w * z * (a.1 * b.0 + a.0 * b.1) }).sum();
    let at = |k: f64| -> f64 { let n = 48; line(8).iter().map(|(z, w)| { let a = g(*z); (1..=n).map(|i| { let t = i as f64 * pi / (n as f64 + 1.); let b = phi(z + k * k + 2. * k * z.sqrt() * t.cos()); -c * w * z * 2. / (n as f64 + 1.) * t.sin().powi(6) * 2. / 3. * (a.1 * b.0 + a.0 * b.1) }).sum::<f64>() }).sum() };
    let (x, y) = (at(0.1), at(0.05)); let lim = (4. * y - x) / 3.; println!("{flat} {lim}"); assert!((lim / flat - 1.).abs() < 1e-4, "{flat} {lim}");
}
fn v2() -> Point { let nums = |s: &str| -> Vec<f64> { std::iter::once(0.).chain(s.replace(',', " ").split_whitespace().filter(|x| *x != "PS").map(|x| x.parse().unwrap())).collect() }; let mut ps = nums(include_str!("../data/ps58.txt")); if ps[1] == 0. { ps.remove(0); } read(include_str!("../data/V2_1.st").lines().next().unwrap(), &ps, 2.) }
/// Without couplings the trace on the wave is the known matter contribution (kern::consts::matter, other code), including the pole M_F; the linear response at small p holds the pole -+ from the shift of M_F.
fn against(kind: crate::trace::Kind, p: f64) {
    use crate::trace::*; let n = if kind == Kind::Scalar { [1., 0., 0.] } else { [0., 0., 1.] }; let m = kern::consts::matter(&[2., 2.], n, &[p * p, 1.]); let mf = kern::consts::matter(&[2., 2.], n, &[p * p, 1.])[1]; let z = p * p;
    for (w, k, pole) in [(1, 3, 2.), (0, 6, -10.)] { let v = response(p, w, kind, 2., 0., 1., None, None); println!("p {p} wave {w}: {v:?}; known {} + pole {}; response of M_F {}", m[k], pole * mf / z, mass(kind, 2., 0., None)); assert!((v[0] - m[k] - pole * mf / z).abs() < 2e-3 * (1. + v[0].abs()), "{} {} {}", v[0], m[k], pole * mf / z); }
}
#[test]
fn matter_scalar() { against(crate::trace::Kind::Scalar, 0.6); }
#[test]
fn matter_dirac() { against(crate::trace::Kind::Dirac, 0.6); }
/// The coupling rho1 as a function of momentum: for a constant function the trace is the previous one, and for a decreasing one the pole of S_C and S_D is held by the shift of M_F that the sphere gives.
#[test]
fn forms_in_trace() {
    use crate::{form::Form, trace::*}; let c = [Form(vec![1.]), Form(vec![1.])]; let f = [Form(vec![0., 0.3, 1.2]), Form(vec![0., 1.])]; let k = Kind::Dirac;
    let (x, y) = (response(0.6, 1, k, 2., 0.03, 1., None, None), response(0.6, 1, k, 2., 0.03, 1., Some(&c), None)); for i in 0..6 { assert!((x[i] - y[i]).abs() < 1e-8 * (1. + x[i].abs()), "{x:?} {y:?}"); }
    let m = mass(k, 2., 0.03, Some(&f[0])); for (w, pole) in [(1, 2.), (0, -10.)] { let r = [0.1, 0.2].map(|p: f64| response(p, w, k, 2., 0.03, 1., Some(&f), None)[1] * p * p / pole); let lim = (4. * r[0] - r[1]) / 3.; println!("wave {w}: {r:?} -> {lim}, sphere {m}"); assert!((lim / m - 1.).abs() < 3e-3, "{lim} {m}"); }
}
/// The direct contribution for constant functions is the previous polynomials of dZ and the mass at R^0.
#[test]
fn direct_forms() {
    use crate::{flow::*, form::*}; let p = toy(); let g = Grids::new(8, 4); let c = coef(&p, &g, 8); for r in [[0., 0.], [0.2, 0.], [0., 0.3], [-0.15, 0.1]] { let f = r.map(|x| Form(vec![x])); let v = direct(&p, &f, &|_| 1., 8); let m = mass(&p, &c, 8, r, p.eta); let z = at(&c.z, r, p.eta); println!("{r:?}: {v:?}; {z} {}", m[0][0]); assert!((v[0] - z).abs() < 1e-6 && (v[1] - m[0][0]).abs() < 1e-6, "{v:?} {z} {}", m[0][0]); }
}
/// Equation (2 + eta) r + 2 z r' = -B: B = (2 + eta) / (1 + z) - 2 z / (1 + z)^2 with a minus sign gives r = 1 / (1 + z).
#[test]
fn flow_form() { let e = 0.1; let z: Vec<f64> = (0..9).map(|i| (i as f64 * 0.25).powi(2)).collect(); let b: Vec<f64> = z.iter().map(|z| -(2. + e) / (1. + z) + 2. * z / (1. + z) / (1. + z)).collect(); let f = crate::form::flow(2., e, &z, &b); for z in [0., 0.1, 0.5, 1., 2., 3.5] { println!("{z} {} {}", f.at(z), 1. / (1. + z)); assert!((f.at(z) - 1. / (1. + z)).abs() < 3e-3); } }
/// Finite ψ momentum: order P^0 holds -2 l^3 Z', the direction at 45 degrees is a third independent check of the expansion, and toward l = 0 the sources approach the previous ones.
#[test]
fn finite_momentum() {
    use crate::{flow::*, form::*}; let p = toy(); let e = p.eta; let q = [Point { eta: e, ..toy() }]; let g = Grids::new(8, 4); let c = coef(&p, &g, 6); let s = &sources(&q, &[0.1, 0.5], 3, 8, 5, 16)[0];
    for m in 0..6 { println!("{m}: {:.5} {:.5} | {:.5} {:.5} | residuals {:.1e} {:.1e}, {:.1e} {:.1e}", mix(&c.b1, e)[m], s[0].b[0][m], mix(&c.b2, e)[m], s[0].b[1][m], s[0].err[0][m], s[0].err[1][m], s[1].err[0][m], s[1].err[1][m]); }
    for m in 0..6 { assert!((mix(&c.b1, e)[m] - s[0].b[0][m]).abs() < 5e-4 && (mix(&c.b2, e)[m] - s[0].b[1][m]).abs() < 5e-4); for s in s { assert!(s.err[0][m].abs() < 1e-5 && s.err[1][m].abs() < 1e-5, "{:?}", s.err); } }
}
/// Tail of the function: r = 1 / (1 + z) + z / (1 + z)^3 after the fit keeps 1/z up to z = 30; the response beyond the last node is continued by its own power.
#[test]
fn tails() {
    use crate::{drive::Resp, form::*}; let r = |z: f64| 1. / (1. + z) + z / (1. + z).powi(3); let z: Vec<f64> = (0..70).map(|i| (i as f64 * 0.08).powi(2)).collect(); let f = fit(&z, &z.iter().map(|z| r(*z)).collect::<Vec<_>>(), 20.); for z in [0., 0.7, 5., 20., 60.] { assert!((f.at(z) / r(z) - 1.).abs() < 2e-3, "{z} {} {}", f.at(z), r(z)); }
    let v = |z: f64| [[0., 3. / z, 1., 5., 0., 0.]; 2]; let q = Resp { z: vec![1., 2., 4.], v: [1., 2., 4.].map(v).to_vec(), mf: 0. }; for z in [5., 30.] { assert!((q.at(0, z, [1., 0.]) - 3. / z - 5.).abs() < 1e-12); } let p2 = [1., 9.]; let o = q.add(&[0.; 8], &p2, 2., 7., &|_| [1., 0.]); assert!(o[0] == 0. && o[1] == 14. && (o[4] - 2. * (3. / 9. + 5.)).abs() < 1e-12 && (o[6] - 16.).abs() < 1e-12, "{o:?}");
}
/// Large ψ momentum on the working grid: the identity of order P^0 and the independent component is a small fraction of the sources themselves.
#[test]
fn far_momentum() { for s in &crate::swift::Table::work(2).run(&toy(), [0.; 2], &[1.05, 2.05], 2) { let b = s[0].abs().max(s[1].abs()); println!("{s:?}"); assert!(s[4].abs() < 0.05 * b && s[5].abs() < 0.05 * b); } }
/// The fast sources at numerical rho agree with polynomials in rho on both the near and the far grid. The calculation on each grid is exactly the same, so coarse grids are taken.
#[test]
fn swift_sources() { let p = toy(); let ls = [0.45, 1.45]; let (t, old) = (crate::swift::Table::new(2, (4, 3, 5), (5, 4, 6), 2), [(0.45, 4, 3, 5), (1.45, 5, 4, 6)].map(|g| crate::form::sources(&[toy()], &[g.0], 2, g.1, g.2, g.3).remove(0).remove(0))); for r in [[0.02, 0.15], [-0.7, 0.4], [1.5, -0.9]] { let v = t.run(&p, r, &ls, 2); for (s, v) in old.iter().zip(&v) { let old = [&s.b[0], &s.b[1], &s.b[2], &s.zp, &s.err[0], &s.err[1]].map(|b| crate::flow::poly(b, r)); for (a, b) in old.iter().zip(v) { assert!((a - b).abs() < 1e-9 * (1. + a.abs()), "l {}: {old:?} {v:?}", s.l); } } } }
/// series: the source b0 + b1 z + b2 z^2, continued to zero in l^2, gives the solution of (2 + eta) r + 2 z r' = -b.
#[test]
fn series_flow() { let ls = [0.1, 0.25, 0.45, 0.65, 0.85, 1.05, 1.45, 2.05]; let e = 0.5; let b = |z: f64| 0.3 / (1. + z) - 0.5 / (1. + z).powi(2); let v: Vec<[f64; 6]> = ls.iter().map(|l| [b(l * l), -2. * b(l * l), 0., 0., 0., 0.]).collect(); let f = crate::form::series(&ls, &v, e); assert!((f[0].at(0.) + b(0.) / (2. + e)).abs() < 2e-3); for z in [0.3, 1., 2.5] { let h = 1e-3; let r = f[0].at(z); let d = (f[0].at(z + h) - f[0].at(z - h)) / (2. * h); assert!(((2. + e) * r + 2. * z * d + b(z)).abs() < 5e-3, "{z}: {}", (2. + e) * r + 2. * z * d + b(z)); assert!((f[1].at(z) + 2. * r).abs() < 1e-6); } }
/// Scalar sources on the wave: order P^0 and the 45 degree angle are identities, the limit l -> 0 for sigma1 is the sphere, for sigma2 it is the spin 2 exchange (5/9) dJ together with the tail.
#[test]
fn scalar_wave() {
    let mut p = v2(); p.eta = 0.; let t = crate::swift::Table::of(crate::trace::Kind::Scalar, 4, (12, 8, 24), (2, 2, 2), 2);
    let mut q = v2(); q.eta = 0.22355974;
    // finite momentum, order P^2: the numbers of an independent calculation at small finite P with own vertices
    for (p, z, e) in [(&toy(), [-0.00885, 0.02129], 1e-4), (&q, [-5.2183, 0.4895], 5e-3)] { let v = t.run(p, [0.; 2], &[0.5], 2); println!("l 0.5: {:.5?}, reference {:?}", &v[0][..2], z); for i in 0..2 { assert!((v[0][i] - z[i]).abs() < e); } }
    for r in [[0., 0.], [0.1, 0.], [0., 0.2], [-0.15, 0.3]] {
        let v = t.run(&p, r, &[0.05, 0.1, 0.2, 0.69], 2); let fit = |i: usize| { let (a, b) = ((v[1][i] - v[0][i]) / 0.0075, (v[2][i] - v[1][i]) / 0.03); let c = (b - a) / 0.0375; let g = a - 0.0125 * c; (v[0][i] - 0.0025 * g - 0.0025f64.powi(2) * c, g) }; let lim = |i: usize| fit(i).0; let z1 = fit(3).1 / 2.; let [zero, one] = ball(&p, r[0], r[1]);
        println!("{r:?}: sigma1 wave {:.5} sphere {:.5}; dZ {:.6} sphere {zero:.6}, direct contribution {:.6}; sigma2 {:.5}; residuals {:.1e} {:.1e}", lim(0), one - z1 / 3., lim(3), crate::phi::shift(&p, 0., &r.map(|x| crate::form::Form(vec![x])), &|_| 1., 8), lim(1), v[3][4], v[3][5]);
        assert!((lim(3) - zero).abs() < 1e-5 && (lim(0) - one + z1 / 3.).abs() < 5e-4 && v[3][4].abs() < 1e-3 && v[3][5].abs() < 5e-3); assert!((crate::phi::shift(&p, 0., &r.map(|x| crate::form::Form(vec![x])), &|_| 1., 8) - zero).abs() < 1e-6);
    }
    // sigma2(0) without couplings: the <hh> tail (loops/examples/hh, p -> 0) 1.126 and the spin 2 exchange -(4/3) of the slope; the remainder is the exchange of the scalar mode, of the same order as its slope
    let v = t.run(&p, [0.; 2], &[0.05, 0.1], 2); let s2 = v[0][1] - (v[1][1] - v[0][1]) / 3.; let o = crate::phi::run(&p, 0., 8); assert!((s2 - 1.126 + 4. / 3. * o.slope[0]).abs() < 0.02, "{s2}");
}
/// Scalar on the sphere with couplings in the loop: [dZ, order R] for the external mode l = 1. Scalar mode h = c (D D - g D^2 / 4) s: dR = (3/4) c z (z - R/3) s, dS = - z h / 4, vertex ~ U (1 + s1 (R + z) + s2 z / 4) - (2/3) s1 z R, U = z - lambda + R / 3.
fn ball(p: &Point, s1: f64, s2: f64) -> [f64; 2] {
    let mut o = [0.; 2]; let t = N::t(1., 1); let r = t * t; let one = N::r(1.); for (z, w) in line(8) { let f = p.fy(z); let ph = crate::phi::prop(p.a, p.eta, z); let y = N::r(z); let w = w * crate::flow::G; let [gt, gs, zt, zs] = sphere::modes(&f, y, r);
        let mut x = (one + r.k(s1)) * (gt + gs).k(0.125) + gt * (zt + r.k(1. / 6.)).k(-s1 / 4. - s2 / 8.) + gs * zs.k(s1 / 8. + s2 / 16.); let s = t.k((z / 12.).sqrt()); let at = |e: f64| y + s.k(e) + r.k(1. / 48. - 3. / 16.);
        for e in [-1., 1.] { let (zg, l) = (at(e), at(-e)); let u = t.k(1. / 3.) + N::r(2. * e * (z / 12.).sqrt()); let u = u * (one + (r + zg).k(s1) + zg.k(s2 / 4.)) - (zg * t).k(2. / 3. * s1); let g = ph.at(l); let g = g * (one + (r * l * g).k(s1)).inv(); x = x - ((one - r.k(1. / 3.) * zg.inv()) * u * u * sphere::scalar(&f, zg, r) * g * (y - r.k(1. / 12.))).k(9. / 32.); }
        o[0] += w * x.v[1][0]; o[1] += w * x.v[1][2]; } o
}
/// Response of a scalar with a function coupling: for a constant one it is the previous one, for a decreasing one the pole holds the shift of M_F of the sphere.
#[test]
fn scalar_forms() {
    use crate::{form::Form, trace::*}; let k = Kind::Scalar; let c = [Form(vec![1.]), Form(vec![1.])]; let (x, y) = (response(0.6, 1, k, 2., 0.2, 1., None, None), response(0.6, 1, k, 2., 0.2, 1., Some(&c), None)); for i in 0..6 { assert!((x[i] - y[i]).abs() < 1e-8 * (1. + x[i].abs()), "{x:?} {y:?}"); }
    let f = [Form(vec![0., 0.3, 1.2]), Form(vec![0., 1.])]; let m = mass(k, 2., 0.2, Some(&f[0])); for (w, pole) in [(1, 2.), (0, -10.)] { let r = [0.1, 0.2].map(|p: f64| response(p, w, k, 2., 0.2, 1., Some(&f), None)[1] * p * p / pole); let lim = (4. * r[0] - r[1]) / 3.; println!("wave {w}: {r:?} -> {lim}, sphere {m}"); assert!((lim / m - 1.).abs() < 5e-3, "{lim} {m}"); }
}
/// Two schemes: the coupling r1 with R in the action (A) or by a field redefinition (B). At eta = 0 the difference of the responses is the derivative in scale of one trace T with the insertion ½{R, r1 R_k}: B - A = -p dT/dp exactly, at any p. The same for the shift of M_F: by parts.
#[test]
fn schemes() {
    use crate::{form::Form, trace::*}; let f = [Form(vec![0., 0.3, 1.2, -0.7]), Form(vec![0., 1.])]; let b = f[0].pull(0.); let z = 0.7; let h = 1e-5; let want = -2. * f[0].at(z) - 2. * z * (f[0].at(z + h) - f[0].at(z - h)) / (2. * h); assert!((b.at(z) - want).abs() < 1e-8, "{} {want}", b.at(z));
    for k in [Kind::Dirac, Kind::Scalar] { let half = |f: &dyn Fn(f64) -> f64| crate::point::line(8).iter().map(|(z, w)| w * f(*z)).sum::<f64>(); let form = |z: f64| f[0].at(z); let d = |z: f64| -0.5 * (b.at(z) + 2. * form(z)) / z; let (c, e) = if k == Kind::Dirac { (48., 0.5) } else { (-6., 1.) }; let l = |z: f64| 1. - (z / (z + 1.5 * (-z * z).exp())).powf(e); let (x, y) = (half(&|z| c * z * (2. * form(z) + z * d(z)) * l(z)), half(&|z| c * z * (form(z) + z * d(z)) * l(z)));
        let (a0, b0) = (mass(k, 1.5, 0., Some(&f[0])), mass_pull(k, 1.5, &b)); println!("{k:?}: M_F {a0} {x}; without coupling {b0} {y}"); assert!((a0 / x - 1.).abs() < 1e-6 && (b0 / y - 1.).abs() < 1e-6);
        // for the scalar in scheme B there also remains the difference nabla s R nabla - ½{R, s Delta} = ¼ s phi^2 box R, on the wave S_C it is noticeable. The scale moves only ½{R, s Delta}, so t is the trace with the replacement f[0] minus the trace with this difference alone (the replacement is zero)
        for (wave, k) in [(1, k)] { let p = 0.7; let at = |p: f64, s: Option<&Form>| { let v = trace(p, wave, k, &[[1., 0.], [-1., 0.]], 1.5, 0., 0.5, Some(&f), s); 0.5 * (v[0] - v[1]) }; let h = 0.05; let t = |x: f64| at(x, Some(&f[0])) - if k == Kind::Scalar { at(x, Some(&Form(vec![0.]))) } else { 0. }; let (d1, d2) = ((t(p + h) - t(p - h)) / (2. * h), (t(p + 2. * h) - t(p - 2. * h)) / (4. * h)); let slope = -p * (4. * d1 - d2) / 3.; let (x, y) = (at(p, None), at(p, Some(&b))); println!("  wave {wave}: in the action {x}, by redefinition {y}, difference {} against {slope}", y - x); assert!((y - x - slope).abs() < 1e-3 * (1. + slope.abs()), "{} {slope}", y - x); } }
}
/// Direct contribution of the coupling with R to dZ_phi in the pull scheme: a series in l against the calculation of vertices at finite l, where two dR in one vertex are taken as matrices, U+ K U by blocks q - 1, q, q + 1. At s = 0 the first part is zero.
#[test]
fn changed_slope() {
    use crate::{flow::G, form::Form, phi::*}; let p = toy(); let s = [Form(vec![0., 0.3, 1.2, -0.7]), Form(vec![0., 0.8])]; let b = Form(vec![0.2, -0.5, 1.1]); let one = |_: f64| 1.; let eta = 0.2; let pi = std::f64::consts::PI; let f = |z: f64| s[0].at(z); let u = |z: f64| s[1].at(z);
    let at = |l: f64, s_on: f64| -> [f64; 2] { let n = 24; let mut o = [0.; 2]; for (z, w) in line(8) { let q = z.sqrt(); let gs = sphere::flat(&p.fy(z))[1]; let l2 = l * l; for i in 1..=n { let th = i as f64 * pi / (n as f64 + 1.); let t = l * q * th.cos(); let k = z + 2. * t + l2; let lk = l2 + t; let h = t * (t + z) / z - lk / 4.; let f = |z: f64| s_on * f(z); let ds = |g: &dyn Fn(f64) -> f64| (g(k) - g(l2)) / (k - l2);
        // first order in N: Delta1 = -h, dR; operators between l and k
        let r = -0.75 * z; let s2 = -h * z * (u(l2) + u(k)) / 8.; let v = 0.5 * (f(l2) + f(k)) * lk * r; let (mk, ml) = (0.5 * f(k) * r, 0.5 * f(l2) * r); /* M(k <- l) = ½ s(k) dR; M+(l <- k) = ½ dR s(k), M+(k <- l) = ½ dR s(l) */
        let one = v - mk * k - 0.5 * f(l2) * l2 * r; let m = s2 - h; // U+ K U of second order in (l, l): from K1 = Delta1 + v + s2 and K0
        let k1 = v + s2; let two = mk * k * mk + mk * ml * l2 - 2. * mk * k1; let tad = -h * r * (ds(&f) * lk - ds(&|z| z * f(z)));
        let g = gs * prop(p.a, eta, k).at(N::r(k)); let wt = w * z * G * 2. / (n as f64 + 1.) * th.sin().powi(2) * 4. / 3.; let rk = p.a * (-k * k).exp(); o[0] += wt * (gs.k(tad + two) - g.k((m + one).powi(2) - m * m)).v[1][0]; o[1] -= wt * 2. * (m + one) * 0.5 * r * b.at(k) * rk * g.v[0][0]; } } o };
    let lim = |s_on: f64| { let zero = at(1e-5, s_on); let d = |l: f64| at(l, s_on).iter().zip(zero).map(|(a, b)| (a - b) / (l * l)).collect::<Vec<_>>(); let (a, b) = (d(0.08), d(0.04)); [0, 1].map(|i| (4. * b[i] - a[i]) / 3.) };
    let (x, y) = (changed(&p, eta, &b, &s, &one, 8), lim(1.)); println!("{x:?} against {y:?}"); for i in 0..2 { assert!((x[i] - y[i]).abs() < 1e-3 * y[i].abs(), "{x:?} {y:?}"); }
    let none = [Form(vec![0.]), Form(vec![0., 0.8])]; let x = changed(&p, eta, &b, &none, &one, 8); assert!(x[0].abs() < 1e-12, "{x:?}");
    let t = changed(&p, eta, &b, &s, &one, 6); let x = changed(&p, eta, &b, &s, &one, 8); assert!((t[0] - x[0]).abs() + (t[1] - x[1]).abs() < 1e-6, "{t:?} {x:?}");
}
/// The response table against the direct calculation with the same coupling functions: both waves, both fields, both schemes, eta of different signs; Resp takes it at its own a.
#[test]
fn response_table() {
    use crate::{form::Form, trace::{table::Table, *}}; let f = [Form(vec![0., 0.3, 1., -0.5, 0.2, 0.1, -0.7, 0.4]), Form(vec![0.1, -0.2, 0.4, 0.7, -1.1, 0.3, 0.6, -0.2])]; let same = |x: [f64; 6], y: [f64; 6], s: &str| { let top = x.iter().fold(0f64, |a, x| a.max(x.abs())); for (x, y) in x.iter().zip(y) { assert!((x - y).abs() < 1e-11 * top, "{s}: {x} {y}"); } };
    for (kind, wave, p, pull) in [(Kind::Dirac, 1, 0.3, false), (Kind::Dirac, 0, 1.6, true), (Kind::Scalar, 0, 0.8, false), (Kind::Scalar, 1, 1.6, true), (Kind::Dirac, 1, 0.6, true)] { let t = Table::new(p, wave, kind, 1.5, 0.3, pull); for eta in [0.3, -2.1] { let b = pull.then(|| f[0].pull(eta)); same(response(p, wave, kind, 1.5, eta, 0.3, Some(&f), b.as_ref()), t.at(eta, &f, b.as_ref()), &format!("{kind:?} wave {wave} {pull} eta {eta}")); } }
    // stored tables are not mixed up: each time one quantity of the key changes
    for (kind, a, p, dens, pull) in [(Kind::Dirac, 1., 1., 0.3, false), (Kind::Dirac, 2., 1., 0.3, false), (Kind::Dirac, 1., 1.5, 0.3, false), (Kind::Dirac, 1., 1., 0.2, false), (Kind::Dirac, 1., 1., 0.3, true), (Kind::Scalar, 1., 1., 0.3, false), (Kind::Dirac, 1., 1., 0.3, false)] { let r = crate::drive::Resp::new(kind, 1., a, 0.2, &[p], dens, Some(&f), pull); let b = pull.then(|| f[0].pull(0.2)); for (w, pole) in [2., -10.].into_iter().enumerate() { let o = response(p, 1 - w, kind, a, 0.2, dens, Some(&f), b.as_ref()); same(std::array::from_fn(|i| r.v[0][w][i] + if i == 1 { pole * r.mf / (p * p) } else { 0. }), o, &format!("Resp {kind:?} {a} {p} {dens} {pull}")); } }
}
/// A field redefinition does not change the Yukawa coupling on shell: without the matter regulator dy/y - dZ_phi / 2 - dZ_ψ at l = 0 is the same with the couplings s, r in the action and after the redefinition (rho_y -> rho_y - rho1(0) - ½ sigma1(0)). With rho_y in the action rho1 is constant: on the sphere it is like that. It checks phi::changed, form::replaced and phi::yukawa_pulled without redefinition rates together.
#[test]
fn on_shell() {
    use crate::{flow::*, form::*, phi, point::BARE}; let p = toy(); let one = |_: f64| 1.; let zero = || Form(vec![0.]); let none = [zero(), zero()]; let c = |x: f64| Form(vec![x]); let f = || Form(vec![0., 0.3, 1.2, -0.7]);
    let gr = Grids::new(8, 6); BARE.set(true); let co = coef(&p, &gr, 8);
    for (s, r, ry) in [([f(), Form(vec![0., 0.8])], [zero(), zero()], 0.), ([zero(), zero()], [f(), c(0.4)], 0.), ([f(), zero()], [Form(vec![0., -1., 0.5]), c(0.4)], 0.), ([f(), zero()], [c(0.3), zero()], 0.5)] {
        let mass = |r1: f64| mass(&p, &co, 8, [r1, r[1].at(1.)], p.eta)[1][0]; let old = direct(&p, &r, &one, 8); let old = old[1] - old[0] - 0.5 * phi::shift(&p, 0., &s, &one, 8) + ry * mass(r[0].at(1.));
        let new = direct(&p, &[zero(), r[1].clone()], &one, 8); let t = phi::yukawa_pulled(&p, 0., &s, &r, &none, &one, 8); let ry = ry - r[0].at(0.) - 0.5 * s[0].at(0.); let dz = phi::shift(&p, 0., &[zero(), s[1].clone()], &one, 8) + phi::changed(&p, 0., &none[0], &s, &one, 8)[0];
        let new = new[1] - new[0] - replaced(&p, &r, &one, 8) - 0.5 * dz + t[0] + ry * (mass(0.) + t[1]) + t[2]; println!("{old} {new}"); assert!((old - new).abs() < 1e-12, "{old} {new}"); }
}
