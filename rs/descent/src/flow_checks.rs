//! Checks of the flow equations and the integrator against answers known without the project programs.
//! Without kernels - transport, BDF order, closure determinant. With kernels (#[ignore]) - one-loop coefficients, flat integral M_U, homogeneity and noise, descent at the threshold:
//! DESCENT_RAW=<kernels> DESCENT_CONST=<const folder>[;<folder>] cargo test --release --target-dir target/test -- --ignored --test-threads 1 --nocapture
use super::*;
use crate::tables::{phi, Set};

/// The real grid; the function fit is switched off (FA = FB = 0): the checks without the engine do not need it.
fn grid() -> Const {
    let (a, b) = (1e-3f64.ln(), 1e8f64.ln()); let dl = (b - a) / (NZ - 2) as f64;
    let mut zg = vec![0.]; zg.extend((0..NZ - 1).map(|i| (a + dl * i as f64).exp()));
    let p2 = [0.25, 0.4225, 0.64, 1., 1.5625, 2.56, 4., 6.25, 10.24, 17.64, 30.25, 56.25]; let mut zn = vec![0.]; zn.extend(p2);
    let mut m = HashMap::new(); m.insert("FZ".into(), vec![0., 1.]); m.insert("FA".into(), vec![0.; 2 * NB]); m.insert("FB".into(), vec![0.; 2 * NB]);
    Const { m, zg, dl, zn, skip: 0, lam: [1.; 2], fix: None, fine: 1., flu: 0., exp: false, su: 1., tail: 1., soft: vec![], mix: 1., even: false }
}
fn state(f: Vec<Field>) -> State { State { name: "test".into(), t: 0., u: 0., f, s: vec![[0.; NS]], mode: vec![], hist: vec![], ex: None, end: None, it: 0, det: 0. } }
/// Flows S_C = a, S_D = b at all p^2 up to the last node, M_F = c.
fn sig(a: f64, b: f64, c: f64) -> Sig { std::array::from_fn(|i| if i < NP { a } else if i < 2 * NP { b } else if i == 2 * NP { c } else { 0. }) }

#[test]
fn transport_exact() {                                           // constant S: C(z, t) = C0(z e^{-2t}) + t S_C/576 pi^2, D(z, t) = D0(z e^{-2t}) - t S_D/960 pi^2; BDF of both orders reproduces this exactly
    let k = grid(); let (c0, d0) = (|z: f64| 1. / (1. + z / 3.), |z: f64| (-z / 7.).exp());
    let at = |t: f64| Field { w: 0., c: k.zg.iter().map(|z| c0(z * (-2. * t).exp()) + t * 3.).collect(), d: k.zg.iter().map(|z| d0(z * (-2. * t).exp()) - t * 0.4).collect() };
    let s = sig(3. * 576. * PI * PI, 0.4 * 960. * PI * PI, 0.);
    for (m, ord) in [(1, 2), (2, 2), (4, 3)] {
        let h = m as f64 * k.dl; let mut t = state((0..3).map(|i| at(-(i as f64) * h)).collect());
        for n in 1..=20 { let f = stage(&k, &t, m, ord).field(&k, &s); t.t += h; t.f.insert(0, f); t.f.truncate(3);
            let e = at(n as f64 * h); for i in (0..NZ).filter(|&i| k.zg[i] > 0.1 && k.zg[i] < 56.) { assert!((t.f[0].c[i] - e.c[i]).abs() < 1e-6 && (t.f[0].d[i] - e.d[i]).abs() < 1e-6, "m {m} order {ord} z {}: {} {}", k.zg[i], t.f[0].c[i] - e.c[i], t.f[0].d[i] - e.d[i]); } }
    }
}
#[test]
fn bdf_order() {                                                 // w' = 2w + sin t, C' = cos t along p^2 = const: the exact answer is known, the error falls as h^order
    let k = grid(); let we = |t: f64| 0.3 * (2. * t).exp() - 0.4 * t.sin() - 0.2 * t.cos();
    let at = |t: f64| Field { w: we(t), c: vec![t.sin(); NZ], d: vec![0.; NZ] };
    for ord in [2, 3] {
        let e: Vec<[f64; 2]> = [8, 4, 2].iter().map(|&m| { let h = m as f64 * k.dl; let mut t = state((0..3).map(|i| at(-(i as f64) * h)).collect());
            for n in 1..=64 / m { let x = n as f64 * h; let f = stage(&k, &t, m, ord).field(&k, &sig(576. * PI * PI * x.cos(), 0., 96. * PI * PI * x.sin())); t.t = x; t.f.insert(0, f); t.f.truncate(3); }
            let i = k.zg.partition_point(|z| *z < 1.); let x = 64. * k.dl; [(t.f[0].w - we(x)).abs(), (t.f[0].c[i] - x.sin()).abs()] }).collect();
        for q in 0..2 { for j in 0..2 { let r = (e[j][q] / e[j + 1][q]).log2(); assert!((r - ord as f64).abs() < 0.35, "order {ord}, quantity {q}: slope {r}"); } }
    }
}
#[test]
fn closure_known() {                                             // M_F = b w': the equation w' = -2w - M_F/96 pi^2 gives det = 1 + b/96 pi^2, at b < -96 pi^2 it is negative
    let k = grid(); let f = Field { w: 0.1, c: vec![0.; NZ], d: vec![0.; NZ] };
    for q in [0.5, -0.5, -0.999, -1.5] { let mut l = Lin { s: [0.; NS], b: [[0.; NY]; NS] }; l.b[2 * NP][0] = q * 96. * PI * PI; let d = closure(&k, &l, &f); assert!((d - 1. - q).abs() < 1e-6, "{q}: {d}"); }
}
#[test]
fn grad_log() { let k = grid(); let f: Vec<f64> = k.zg.iter().map(|z| z.max(1e-3).ln()).collect(); assert!(k.grad(&f)[2..].iter().all(|x| (x - 2.).abs() < 1e-9)); }   // 2 z d(ln z)/dz = 2

// ---------- with kernels
fn each(go: impl Fn(&Const, &Engine)) {
    let raw = std::env::var("DESCENT_RAW").expect("DESCENT_RAW - folder of raw kernels");
    for d in std::env::var("DESCENT_CONST").expect("DESCENT_CONST - const folders separated by ;").split(';') {
        let k = Const::load(&std::path::Path::new(d).join("const.txt")); let b = k.g("B")[0]; let e = Engine::build(std::path::Path::new(&raw), &k, &Set::new(b, k.g("REG")), 12);
        println!("{d}: b = {b}, regulator {:?}", k.g("REG")); go(&k, &e);
    }
}
const NO: [f64; 2 + 2 * NP] = [0.; 2 + 2 * NP];
fn num(u: f64, w: f64, c: f64, d: f64) -> Vec<f64> { let mut x = vec![0.; NX]; x[0] = u; x[1] = w; x[2] = c; x[2 + NB] = d; x }
fn point(k: &Const) -> Vec<f64> { let y = k.g("FP_24"); let mut x = vec![0.; NX]; x[..2].copy_from_slice(&y[..2]); x[2..11].copy_from_slice(&y[2..11]); x[2 + NB..11 + NB].copy_from_slice(&y[11..20]); x }
fn flux(k: &Const, e: &Engine, x: &[Vec<f64>]) -> Vec<Lin> { e.eval(&x.iter().map(|x| k.case(x)).collect::<Vec<_>>()).iter().map(|o| { assert!(o.ok); linear(k, o, &NO) }).collect() }

#[test]
#[ignore = "kernels needed: DESCENT_RAW, DESCENT_CONST"]
fn one_loop() {                                                  // fourth order without G and Lambda: 133/10 at C^2 and 10/3 om^2 + 5 om + 5/12 at R^2 (om = 3C/2D), that is, S_D(0) = 798, S_C(0) = 180 r^2 + 180 r + 10, r = C/D
    each(|k, e| for (r, tol) in [(0.3, 3e-3), (1., 3e-3), (-0.5, 3e-3), (3., 2e-2)] {
        let l = &flux(k, e, &[num(0., 0., 0.1 * r, 0.1)])[0]; let c = 180. * r * r + 180. * r + 10.;
        println!("  C/D = {r}: S_C(0) {:.3} / {c:.3}, S_D(0) {:.3} / 798", l.s[0], l.s[NP]);
        assert!((l.s[NP] - 798.).abs() < 798. * tol && (l.s[0] - c).abs() < tol * (c.abs() + 100.));
    });
}
#[test]
#[ignore = "kernels needed: DESCENT_RAW, DESCENT_CONST"]
fn scaling_and_noise() {                                         // the flows depend only on ratios of couplings: S(l x) = S(x), response ~ 1/l. The remainder is round-off; the Newton tolerance must be above it
    each(|k, e| {
        let ls = [1., 1.1, 0.77, 1.7, 2.9, 0.31, 1.013, 5.3]; let (mut worst, mut wb, mut wd) = (0f64, 0f64, 0f64);
        for x in [point(k), num(-0.1, 0.05, 0.2, 0.05), num(-0.11, 0.3, 0.02, 0.01), num(-0.05, 0.02, 0.6, 0.1)] {
            let l = flux(k, e, &ls.iter().map(|l| x.iter().map(|v| l * v).collect()).collect::<Vec<_>>());
            for i in 0..NS { let v: Vec<f64> = l.iter().map(|q| q.s[i]).collect(); let (a, b) = v.iter().fold((f64::MAX, f64::MIN), |(a, b), x| (a.min(*x), b.max(*x))); worst = worst.max((b - a) / 2. * wt(i)); }
            let top = l[0].b.iter().flatten().fold(0f64, |a, b| a.max(b.abs())); for (q, f) in l.iter().zip(&ls) { for (i, (r, r0)) in q.b.iter().zip(&l[0].b).enumerate() { for (a, b) in r.iter().zip(r0) { let d = (f * a - b).abs(); if i >= 2 * NP || i % NP > 3 { wb = wb.max(d / top); } else { wd = wd.max(0.01 * d * wt(i)); } } } }   // S_C(0), S_D(0) and three nodes each into which they enter are taken from the curvature fit and are noisier: for them - the contribution to the residual at a coupling rate of 0.01
        }
        println!("  residual noise {worst:.1e}, tolerance {:.1e}; response {wb:.1e}, in the fit {wd:.1e}", tol(k)); assert!(worst < tol(k) && wb < 1e-8 && wd < tol(k));
    });
}
#[test]
#[ignore = "kernels needed: DESCENT_RAW, DESCENT_CONST"]
fn vacuum_integral() {                                           // M_U is an integral over plane waves: int z dz [5 R_T/K_T(P) + R_S/K_S(P)], the remainder does not depend on the couplings (ghosts and vectors); the response to coupling derivatives comes from the same integral
    each(|k, e| {
        let (reg, b) = (k.g("REG"), k.g("B")[0]); if reg.len() != 2 || reg[1] != 2. { println!("  skipped: the formula is written for z + a e^(-z^2)"); return; }
        let c = (1. + b) * 3f64.sqrt() / (3. - b); let n = 1. + c * c; let f = [((3f64.sqrt() + c).powi(2) / 4. - n / 2.) / n, -1. / n, -3. / n];
        let p = |z: f64| z + reg[0] * (-z * z).exp();
        let g = |x: &[f64], z: f64| -> [f64; 2] { let q = phi(z); [0.5 * (x[1] * z + dot(&q, &x[2 + NB..]) * z * z), f[1] * x[1] * z + f[2] * dot(&q, &x[2..2 + NB]) * z * z] };
        let int = |x: &[f64], y: &[f64]| -> f64 {
            let q = |z: f64| -> f64 { if z == 0. { return 0.; } let r = |x: &[f64], z: f64| { let (a, b) = (g(x, p(z)), g(x, z)); [a[0] - b[0], a[1] - b[1]] }; let h = 1e-5; let (a, r0, up, dn, dt) = (g(x, p(z)), r(x, z), r(x, z * (1. + h)), r(x, z * (1. - h)), r(y, z));
                let v: [f64; 2] = std::array::from_fn(|i| 4. * r0[i] - (up[i] - dn[i]) / h + dt[i]); z * (5. * v[0] / (a[0] - 0.5 * x[0]) + v[1] / (a[1] + f[0] * x[0])) };
            let (n, l) = (6000, 6.); let h = l / n as f64; (0..=n).map(|i| q(i as f64 * h) * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. }).sum::<f64>() * h / 3. };
        let xs = [point(k), num(-0.1, 0.05, 0.2, 0.05), num(-0.11, 0.3, 0.02, 0.01), num(-0.05, 0.02, 0.6, 0.1), num(-0.1, 3., 0.1, -0.002)];
        let y: Vec<f64> = (0..NX).map(|i| if i == 0 { 0. } else { 0.02 * (i as f64 * 1.3).sin() }).collect(); let mut rest = vec![];
        for (x, l) in xs.iter().zip(flux(k, e, &xs)) { let (i0, i1) = (int(x, &vec![0.; NX]), int(x, &y)); let (a, b) = (dot(&l.b[2 * NP + 1], &y[1..]), i1 - i0); println!("  M_U - integral {:+.6}; response {a:+.6} / {b:+.6}", l.s[2 * NP + 1] - i0); assert!((a - b).abs() < 1e-5 * (1. + a.abs())); rest.push(l.s[2 * NP + 1] - i0); }
        assert!(rest.iter().all(|r| (r - rest[0]).abs() < 1e-5));
    });
}
#[test]
#[ignore = "kernels and about a minute needed: DESCENT_RAW, DESCENT_CONST"]
fn threshold_run() {                                             // shape 0.1 C*, D* at b = -1: with w = 0.07 the descent reaches w > 5, with w = 0.04 it does not (another integrator gives the same)
    each(|k, e| {
        if k.g("B")[0] != -1. { println!("  skipped: the threshold is known for b = -1"); return; }
        let mat = k.g("MAT_24").to_vec();
        let top = ["s:.07:.1:0", "s:.04:.1:0"].map(|s| {
            let mut v = vec![crate::start(k, "24", s, 2)]; let (mut top, mut n) = (0f64, 0);
            while v[0].end.is_none() && v[0].t < 5. {
                step(k, e, &mat, &mut v, if n == 0 { 0 } else { 2 }, 2, tol(k), |_, _| {}); n += 1; let s = &mut v[0]; if s.end.is_some() { break; }
                top = top.max(s.f[0].w); if top > 5. || s.det <= 0. || s.f[0].c.iter().any(|c| c.abs() > 30.) { s.end = Some(format!("w = {:.3}, det = {:.2}", s.f[0].w, s.det)); }
            }
            println!("  {s}: largest w {top:.3}, t = {:.2}, {:?}", v[0].t, v[0].end); top
        });
        assert!(top[0] > 5. && top[1] < 5.);
    });
}
#[test]
#[ignore = "kernels needed: DESCENT_RAW, DESCENT_CONST"]
fn zero_match() {                                                // S(0) is taken from the spheres, S(p) from the waves. We find the limit of the waves as p -> 0 without the spheres: in T = M_F p^2/8 + S p^4/16 we fit over small p both S(0) and the correction to M_F; we print both numbers
    each(|k, e| {
        let p2 = k.g("P2");
        for (n, x) in [("point", point(k)), ("numbers a", num(-0.1654, 0.0018, 0.403, 0.0004)), ("w = 0.5", num(-0.171, 0.5, 0.35, 0.05)), ("w = 0.3", num(-0.11, 0.3, 0.02, 0.01)), ("w = 0.05", num(-0.1, 0.05, 0.2, 0.05)), ("w = 3", num(-0.1, 3., 0.1, 0.02))] {
            let o = &e.eval(&[k.case(&x)])[0]; let l = linear(k, o, &NO); let mf = l.s[2 * NP];
            for (q, wv, a, b, m0) in [("S_C", 1, 16., -mf / 8., l.s[0]), ("S_D", 0, 240., mf / 24., l.s[NP])] {
                let v: Vec<f64> = p2.iter().enumerate().map(|(i, z)| a * (o.t[i][wv][0] + b * z) / (z * z)).collect();
                let fit = |np: usize, fs: &[fn(f64) -> f64]| -> Vec<f64> {                // weighted least squares: the error of T is the same, for S it is 1/z^2 times larger
                    let m = fs.len(); let mut g = vec![vec![0.; m + 1]; m];
                    for (z, s) in p2.iter().zip(&v).take(np) { let t = z.powi(4); for i in 0..m { for j in 0..m { g[i][j] += t * fs[i](*z) * fs[j](*z); } g[i][m] += t * fs[i](*z) * s; } }
                    for i in 0..m { let p = (i..m).max_by(|&a, &b| g[a][i].abs().total_cmp(&g[b][i].abs())).unwrap(); g.swap(i, p); for r in 0..m { if r != i { let c = g[r][i] / g[i][i]; for j in i..=m { g[r][j] -= c * g[i][j]; } } } }
                    (0..m).map(|i| g[i][m] / g[i][i]).collect()
                };
                let (one, z, zz, ze, iz, l3): (fn(f64) -> f64, fn(f64) -> f64, fn(f64) -> f64, fn(f64) -> f64, fn(f64) -> f64, fn(f64) -> f64) = (|_| 1., |z| z, |z| z * z, |z| z * z.ln(), |z| 1. / z, |z| z.ln());
                println!("  {n:9} {q}: spheres {m0:+9.2}; waves {}", v[..8].iter().map(|x| format!("{x:+.2}")).collect::<Vec<_>>().join(" "));
                println!("            wave limit: 1,z,z^2 {:+.2}; +z ln z {:+.2}; with 1/z {:+.2} ({:+.3}); with ln z {:+.2} ({:+.2})", fit(6, &[one, z, zz])[0], fit(7, &[one, z, zz, ze])[0], { let f = fit(7, &[one, z, zz, iz]); f[0] }, fit(7, &[one, z, zz, iz])[3], { let f = fit(7, &[one, z, zz, l3]); f[0] }, fit(7, &[one, z, zz, l3])[3]);
                if n == "point" && q == "S_D" { assert!((fit(6, &[one, z, zz])[0] - m0).abs() < 25.); }   // S_C at the point changes too fast at small p for such an extrapolation
            }
        }
    });
}
