//! Fixed point and its exponents: Newton method in 20 (or 28) unknowns u, w, coefficients C and D, continuation in a parameter. Needed to control the descent: the family C_l(z) = C(0) + l (C(z) - C(0)) and the matter fraction.
use crate::{engine::*, flow::*, num::*, tables::C};
use std::io::Write;

/// Eigenvalues of a real matrix: reduction to Hessenberg form by elimination, then QR with shift.
pub fn eigvals(a: &[Vec<f64>]) -> Vec<C> {
    let n = a.len(); if n == 0 { return vec![]; }
    let mut h: Vec<Vec<C>> = a.iter().map(|r| r.iter().map(|x| C(*x, 0.)).collect()).collect();
    let ab = |z: C| z.0.hypot(z.1);
    for m in 1..n.saturating_sub(1) {
        let p = (m..n).max_by(|&i, &j| ab(h[i][m - 1]).total_cmp(&ab(h[j][m - 1]))).unwrap();
        if ab(h[p][m - 1]) == 0. { continue; }
        h.swap(p, m); for r in h.iter_mut() { r.swap(p, m); }
        for i in m + 1..n { let f = h[i][m - 1] * h[m][m - 1].inv(); for j in 0..n { let x = h[m][j]; h[i][j] = h[i][j] - f * x; } for r in h.iter_mut() { r[m] = r[m] + f * r[i]; } }
    }
    let conj = |z: C| C(z.0, -z.1);
    let sqrt = |z: C| { let r = ab(z); let s = ((r + z.0) / 2.).max(0.).sqrt(); C(s, ((r - z.0) / 2.).max(0.).sqrt().copysign(z.1)) };
    let (mut o, mut hi, mut it) = (vec![C(0., 0.); n], n, 0);
    while hi > 0 {
        let mut l = hi - 1;
        while l > 0 && ab(h[l][l - 1]) > 1e-15 * (ab(h[l][l]) + ab(h[l - 1][l - 1])) { l -= 1; }
        if l == hi - 1 { o[l] = h[l][l]; hi -= 1; it = 0; continue; }
        it += 1; assert!(it < 200, "QR did not converge");
        let (p, q, r, s) = (h[hi - 2][hi - 2], h[hi - 2][hi - 1], h[hi - 1][hi - 2], h[hi - 1][hi - 1]);
        let (t, d) = ((p - s).k(0.5), q * r); let e = sqrt(t * t + d);
        let mu = if it % 20 == 0 { C(s.0 + ab(r), s.1) } else { let (x, y) = ((p + s).k(0.5) + e, (p + s).k(0.5) - e); if ab(x - s) < ab(y - s) { x } else { y } };
        for i in l..hi { h[i][i] = h[i][i] - mu; }
        let mut g = vec![];
        for i in l..hi - 1 {
            let (x, y) = (h[i][i], h[i + 1][i]); let r = ab(x).hypot(ab(y)); let (c, s) = if r == 0. { (C(1., 0.), C(0., 0.)) } else { (x.k(1. / r), y.k(1. / r)) };
            for j in i..hi { let (a, b) = (h[i][j], h[i + 1][j]); h[i][j] = conj(c) * a + conj(s) * b; h[i + 1][j] = c * b - s * a; }
            g.push((c, s));
        }
        for (i, (c, s)) in g.iter().enumerate() { let i = i + l; for r in h[l..(i + 2).min(hi)].iter_mut() { let (a, b) = (r[i], r[i + 1]); r[i] = a * *c + b * *s; r[i + 1] = b * conj(*c) - a * conj(*s); } }
        for i in l..hi { h[i][i] = h[i][i] + mu; }
    }
    o
}
/// Eigenvector by inverse iteration.
pub fn eigvec(a: &[Vec<f64>], l: C) -> Vec<C> {
    let n = a.len(); let ab = |z: C| z.0.hypot(z.1);
    let mut v = vec![C(1., 0.3); n];
    for _ in 0..4 {
        let mut m: Vec<Vec<C>> = (0..n).map(|i| (0..n).map(|j| C(a[i][j], 0.) - if i == j { l + C(1e-9, 1e-9) } else { C(0., 0.) }).collect()).collect();
        for k in 0..n {
            let p = (k..n).max_by(|&i, &j| ab(m[i][k]).total_cmp(&ab(m[j][k]))).unwrap(); m.swap(k, p); v.swap(k, p);
            let q = m[k][k].inv();
            for i in k + 1..n { let f = m[i][k] * q; for j in k..n { let x = m[k][j]; m[i][j] = m[i][j] - f * x; } let x = v[k]; v[i] = v[i] - f * x; }
        }
        for k in (0..n).rev() { for j in k + 1..n { let x = v[j]; v[k] = v[k] - m[k][j] * x; } v[k] = v[k] * m[k][k].inv(); }
        let s = v.iter().map(|x| ab(*x)).fold(0., f64::max); for x in v.iter_mut() { *x = x.k(1. / s); }
    }
    v
}

/// Rates d/dln k of the state y in the function set; full = false - only the linear contribution of S (for the response to coupling derivatives).
pub fn rate(k: &Const, s: &[f64], y: &[f64], full: bool) -> Vec<f64> {
    let mut s = s.to_vec(); if full { crate::far::patch(k, &mut s, y); }
    let (fz, fa) = (k.g("FZ"), k.g("FA")); let n = fz.len();
    let mut o = vec![s[2 * NP + 1] / (32. * PI * PI), -s[2 * NP] / (96. * PI * PI)];
    if full { o[0] -= 4. * y[0]; o[1] -= 2. * y[1]; if k.flu != 0. { o[0] += 4. * k.flu * crate::fluct::du(k, y).0; } }
    if let Some((t, c)) = &k.fix { o[0] = if full { 4. * (c - dot(t, y)) } else { 0. }; }
    for (at, sg, c) in [(0, -1. / (576. * PI * PI), &y[2..2 + NB]), (NP, 1. / (960. * PI * PI), &y[2 + NB..])] {
        let mut f: Vec<f64> = k.ext(&s[at..at + NP], fz, at / NP).iter().map(|x| sg * x).collect();
        if full { for (v, z) in f.iter_mut().zip(fz) { *v += 2. * z * dot(&crate::tables::dphi(*z), c); } }
        for i in 0..NB { o.push(dot(&fa[i * n..(i + 1) * n], &f)); }
    }
    o
}
const H: [f64; 4] = [0.004, 0.0008, 0.004, 0.0006];
fn hs(j: usize) -> f64 { if j < 2 { H[j] } else if j < 2 + NB { H[2] } else { H[3] } }
/// Determinant: the sign of det A (A = 1 - response to coupling rates) distinguishes the sides of a singular line of the flow.
pub fn det(a: &[Vec<f64>]) -> f64 { let (mut a, n, mut d) = (a.to_vec(), a.len(), 1.); for k in 0..n { let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap(); if p != k { a.swap(p, k); d = -d; } let x = a[k][k]; d *= x; for i in k + 1..n { let f = a[i][k] / x; for j in k..n { let y = a[k][j]; a[i][j] -= f * y; } } } d }
/// Residual, responses and Jacobian at constant coupling rates by central differences: 2 NX + 1 states.
#[allow(clippy::type_complexity)]
pub fn diffs(k: &Const, e: &Engine, mat: &[f64], y: &[f64]) -> Option<(Vec<f64>, Lin, Vec<Vec<f64>>)> {
    let mut ys = vec![y.to_vec()];
    for j in 0..NX { for s in [1., -1.] { let mut z = y.to_vec(); z[j] += s * hs(j) * k.fine; ys.push(z); } }
    let cs: Vec<Case> = ys.iter().map(|y| k.case(y)).collect();
    let o = e.eval_part(&cs, !k.flat(), true);
    if o.iter().any(|x| !x.ok) { return None; }
    let l: Vec<Lin> = o.iter().map(|o| linear(k, o, mat)).collect();
    let r: Vec<Vec<f64>> = l.iter().zip(&ys).map(|(l, y)| rate(k, &l.s, y, true)).collect();
    let mut j0 = vec![vec![0.; NX]; NX];
    for j in 0..NX { for i in 0..NX { j0[i][j] = (r[1 + 2 * j][i] - r[2 + 2 * j][i]) / (2. * hs(j) * k.fine); } }
    Some((r[0].clone(), l.into_iter().next()?, j0))
}
/// The same by reverse accumulation: one state. Trace derivatives pass the same map linear as the responses; the rest is a cheap difference of finished numbers.
#[allow(clippy::type_complexity)]
pub fn slopes(k: &Const, e: &Engine, mat: &[f64], y: &[f64]) -> Option<(Vec<f64>, Lin, Vec<Vec<f64>>)> { slopes_ins(k, e, mat, y).map(|q| q.0) }
/// The same and the traces of the state, their derivatives in u and in the insertion factor - for the derivative in s.
#[allow(clippy::type_complexity)]
pub fn slopes_ins(k: &Const, engine: &Engine, mat: &[f64], y: &[f64]) -> Option<((Vec<f64>, Lin, Vec<Vec<f64>>), Slope)> {
    let q0 = engine.grad(&k.case(y), !k.flat(), true); let (o, d) = (&q0.o, &q0.d); if !o.ok { return None; } let l = linear(k, o, mat); let q = linear(k, d, &vec![0.; mat.len()]); let f = rate(k, &l.s, y, true); let mut j0 = vec![vec![0.; NX]; NX];
    // QG_ZERO=reg: the weights of the condition near zero depend on eps, and eps on the state
    let eps = engine.eps_grad(&k.case(y)).map(|(v, mut g)| { assert!(k.lam == [1.; 2], "QG_ZERO=reg: C and D are functions"); g[0] *= k.su; let h = if crate::flow::plain() { 1e-4 * v.abs().max(1e-3) } else { 1e-4 * v }; let [a, b] = [h, -h].map(|t| { let mut o = o.clone(); o.eps = v + t; linear(k, &o, mat).s }); (std::array::from_fn::<f64, NS, _>(|i| (a[i] - b[i]) / (2. * h)), g) });
    // QG_ZERO=reg1: the weights and the free term of the condition S_C(0) = 0 depend on the state themselves, at the same S at the nodes
    let near: Option<Vec<[f64; 2]>> = o.near.as_ref().map(|_| { let c = k.case(y); let e = &eps.as_ref().unwrap().1; (0..NX).map(|j| { let h = 3e-6; let f = |t: f64| { let mut c = c; c.a[1 + j] += t * if j == 0 { k.su } else { 1. }; engine.near(&c, o.eps + t * e[j]).unwrap() }; let [a, b] = [f(h), f(-h)]; [(a.at(&l.s, &l.s[NP..]) - b.at(&l.s, &l.s[NP..])) / (2. * h), (b.e - a.e) / (2. * h)] }).collect() });
    for j in 0..NX { let h = hs(j) * k.fine; let v = |g: f64| { let mut z = y.to_vec(); z[j] += g; let mut s: Vec<f64> = (0..NS).map(|i| l.s[i] + g * (if j == 0 { k.su * q.s[i] } else { q.b[i][j - 1] } + eps.as_ref().map_or(0., |(s, e)| s[i] * e[j]))).collect(); if let Some(n) = &near { s[0] += g * n[j][0]; s[NP] += g * n[j][1]; } rate(k, &s, &z, true) }; let (a, b) = (v(h), v(-h)); for i in 0..NX { j0[i][j] = (a[i] - b[i]) / (2. * h); } }
    Some(((f, l, j0), q0))
}
/// Residual, Jacobian at constant coupling rates in the regulator and the full Jacobian of the flow.
#[allow(clippy::type_complexity)]
pub fn fp(k: &Const, e: &Engine, mat: &[f64], y: &[f64]) -> Option<(Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>, f64)> {
    finish(k, y, if e.single() { slopes(k, e, mat, y)? } else { diffs(k, e, mat, y)? })
}
/// A = 1 - response to coupling rates: the coupling rate v solves A v = rate.
pub fn own(k: &Const, y: &[f64], l: &Lin) -> Vec<Vec<f64>> {
    let mut a = vec![vec![0.; NX]; NX]; for i in 0..NX { a[i][i] = 1.; }
    for j in 1..NX { let mut b: Vec<f64> = (0..NS).map(|i| l.b[i][j - 1]).collect(); crate::far::response(k, &mut b, y, j - 1); for (i, x) in rate(k, &b, y, false).iter().enumerate() { a[i][j] -= x; } }
    if k.flu != 0. && k.fix.is_none() { for (j, x) in crate::fluct::du(k, y).1.iter().enumerate() { a[0][j + 1] -= 4. * k.flu * x; } } a
}
/// Full Jacobian of the flow and det A from the residual, responses and Jacobian at constant rates. At QG_ZERO=reg they are absent: empty matrix and NaN.
#[allow(clippy::type_complexity)]
pub fn finish(k: &Const, y: &[f64], (r, l, j0): (Vec<f64>, Lin, Vec<Vec<f64>>)) -> Option<(Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>, f64)> {
    if crate::flow::regular() && !crate::flow::moving() { static NOTE: std::sync::Once = std::sync::Once::new(); NOTE.call_once(|| println!("QG_ZERO=reg: det A and theta are not computed, the condition near zero is written for a fixed point")); return Some((r, j0, vec![], f64::NAN)); }
    let a = own(k, y, &l);
    if std::env::var("QG_EIGA").is_ok() { let mut v = eigvals(&a); v.sort_by(|p, q| p.0.total_cmp(&q.0)); println!("  A: real < 0: {}; {}", v.iter().filter(|z| z.0 < 0. && z.1.abs() < 1e-9).count(), v.iter().filter(|z| z.0 < 0.3 || z.0 > 2.).map(|z| format!("{:.3}{:+.3}i", z.0, z.1)).collect::<Vec<_>>().join(" ")); }
    let mut j1 = vec![vec![0.; NX]; NX];
    for j in 0..NX { let (mut m, mut v) = (a.clone(), (0..NX).map(|i| j0[i][j]).collect::<Vec<_>>()); solve(&mut m, &mut v); for i in 0..NX { j1[i][j] = v[i]; } }
    if r.iter().chain(j1.iter().flatten()).any(|x| !x.is_finite()) { return None; }
    Some((r, j0, j1, det(&a)))
}
/// Negative real eigenvalues of A = J0 J1^-1, ascending: each is a crossed singular line. The sign of det A sees only the parity of their number.
pub fn negative(j0: &[Vec<f64>], j1: &[Vec<f64>]) -> Vec<f64> {
    let n = j1.len(); if n == 0 { return vec![]; } let t: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| j1[j][i]).collect()).collect();
    let a: Vec<Vec<f64>> = (0..n).map(|i| { let (mut m, mut v) = (t.clone(), j0[i][..n].to_vec()); solve(&mut m, &mut v); v }).collect();
    let mut l: Vec<f64> = eigvals(&a).into_iter().filter(|l| l.0 < 0. && l.1.abs() < 1e-6 * l.0.abs()).map(|l| l.0).collect(); l.sort_by(f64::total_cmp); l
}
/// The same, but the functions are taken at grid nodes and at zero. For the residual: between close nodes near zero the interpolation amplifies the round-off of S_D(0) tens of times, and size does not drop below 3e-4, although at the nodes the solution is already exact.
pub fn knots(k: &Const, d: &[f64]) -> f64 {
    if !cfg!(feature = "nodal") { return size(k, d); }
    if d.iter().any(|x| x.is_nan()) { return f64::NAN; } let top = |c: &[f64]| { let v0: f64 = c.iter().sum(); c[1..].iter().fold(v0.abs(), |m, x| m.max((v0 + x).abs())) };
    d[0].abs().max(30. * d[1].abs()).max(10. * top(&d[2..2 + NB])).max(100. * top(&d[2 + NB..2 + 2 * NB]))
}
/// Largest quantity in units of u: 1, w: 1/30, C: 1/10, D: 1/100, functions - over nodes FZ.
pub fn size(k: &Const, d: &[f64]) -> f64 {
    if d.iter().any(|x| x.is_nan()) { return f64::NAN; } let fb = k.g("FB"); let mut m = d[0].abs().max(30. * d[1].abs());
    for r in fb.chunks(NB) { m = m.max(10. * dot(r, &d[2..2 + NB]).abs()).max(100. * dot(r, &d[2 + NB..]).abs()); }
    m
}
/// j - full Jacobian of the flow, j0 - at constant coupling rates (for Newton steps at a neighboring point).
pub struct Fp { pub y: Vec<f64>, pub j: Vec<Vec<f64>>, pub j0: Vec<Vec<f64>>, pub res: f64, pub det: f64 }
/// Residual in one state - without the Jacobian.
fn residual(k: &Const, e: &Engine, mat: &[f64], y: &[f64]) -> Option<Vec<f64>> {
    let o = e.eval_part(&[k.case(y)], !k.flat(), true);
    if !o[0].ok { return None; }
    let r = rate(k, &linear(k, &o[0], mat).s, y, true);
    r.iter().all(|x| x.is_finite()).then_some(r)
}
/// Broyden correction: J dy = df, the change of J is the smallest in units of hs.
fn broyden(j: &mut [Vec<f64>], dy: &[f64], df: &[f64]) {
    let n2: f64 = dy.iter().enumerate().map(|(i, x)| (x / hs(i)).powi(2)).sum();
    if n2 == 0. { return; }
    for (r, f) in j.iter_mut().zip(df) { let p = f - dot(r, dy); for (i, x) in r.iter_mut().enumerate() { *x += p * dy[i] / hs(i).powi(2) / n2; } }
}
/// Newton method. The full Jacobian costs 1 + 2 NX states, so it is taken at the start (or from guess - from a neighboring point), at poor convergence and at the end, where it is needed for the exponents; between them - Broyden corrections of one state each.
pub fn newton_fp(k: &Const, e: &Engine, mat: &[f64], y0: &[f64], tol: f64, guess: Option<&[Vec<f64>]>) -> Option<Fp> {
    let mut y = y0.to_vec();
    let mut jac = guess.map(|j| j.to_vec());                     // None - a full Jacobian is needed
    let mut last: Option<(Vec<f64>, Vec<f64>, f64)> = None;      // past state, rates and the residual above which the Jacobian is considered unfit
    let (mut was, mut near) = (f64::MAX, false);                 // past residual; whether we expect a residual below tolerance
    for it in 0..30 {
        let mut full = None;
        let f = if jac.is_none() || near {                       // near: full calculation, also the last one
            let (f, a, b, d) = fp(k, e, mat, &y)?; jac = Some(a); full = Some((b, d)); f
        } else { residual(k, e, mat, &y)? };
        let r = size(k, &f);
        if std::env::var("TRACE").is_ok() { eprintln!("  it {it}: residual {r:.1e}, u {:+.5} w {:+.6}, Jacobian {}", y[0], y[1], if full.is_some() { "full" } else { "Broyden" }); }
        if r < tol {
            let (j1, det) = match full { Some(j) => j, None => { let f = fp(k, e, mat, &y)?; (f.2, f.3) } };
            return Some(Fp { y, j: j1, j0: jac.unwrap(), res: r, det });
        }
        if full.is_none() {
            if let Some((y1, f1, top)) = &last {
                if r > *top { jac = None; last = None; continue; }   // converges poorly: full Jacobian at this same point
                let d = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a - b).collect::<Vec<_>>();
                broyden(jac.as_mut().unwrap(), &d(&y, y1), &d(&f, f1));
            }
        }
        let (mut m, mut v) = (jac.clone().unwrap(), f.iter().map(|x| -x).collect::<Vec<_>>());
        solve(&mut m, &mut v);
        let z = size(k, &v); if !z.is_finite() || z > 1e4 { return None; }
        let c = (0.5 / z).min(1.);
        let y1 = y.clone(); for (a, b) in y.iter_mut().zip(&v) { *a += c * b; }
        near = c == 1. && r * (r / was).min(0.1) < tol;
        last = Some((y1, f, r * (1.3 - c)));                     // at a full step the residual must drop threefold, at a shortened one by the fraction c
        was = r;
    }
    None
}
/// Modes growing downward in k (exponent, vector with dw = 1), in descending order of the real part; of a conjugate pair one is taken.
pub fn growing(j: &[Vec<f64>]) -> Vec<(C, Vec<C>)> {
    let mut o: Vec<_> = eigvals(j).into_iter().filter(|l| l.0 < -1e-6 && l.1 < 1e-7).map(|l| { let v = eigvec(j, l); let n = v[1].inv(); (C(-l.0, if l.1.abs() < 1e-7 { 0. } else { -l.1 }), v.iter().map(|x| *x * n).collect::<Vec<_>>()) }).collect();
    o.sort_by(|a, b| b.0.0.total_cmp(&a.0.0)); o
}
/// Command point: --path "lC:lD:x,..." - a polyline in the space (fraction of function C, fraction of function D, matter fraction), the point is dragged along it; the vertices are written to --out like const.txt with labels p0, p1, ...
pub fn point(k: &mut Const, e: &Engine, a: &[String], opt: fn(&[String], &str, &str) -> String) {
    let lab = opt(a, "--mat", "24"); let mat = k.g(&format!("MAT_{lab}")).to_vec();
    let from = opt(a, "--from", ""); let mut y = if from.is_empty() { k.g(&format!("FP_{lab}")).to_vec() } else { from.split(':').map(|x| x.parse().unwrap()).collect() };
    let to = opt(a, "--to", ""); let mat2 = if to.is_empty() { mat.clone() } else { k.g(&format!("MAT_{to}")).to_vec() };   // the fifth number is the fraction of transition from MAT_<--mat> to MAT_<--to>
    let v: Vec<[f64; 6]> = opt(a, "--path", "1:1:1").split(',').map(|s| { let p: Vec<f64> = s.split(':').map(|x| x.parse().unwrap()).collect(); [p[0], p[1], p[2], p.get(3).copied().unwrap_or(1.), p.get(4).copied().unwrap_or(0.), p.get(5).copied().unwrap_or(0.)] }).collect(); k.fine = opt(a, "--fine", "1").parse().unwrap();   // the fourth number is the factor of the matter contribution to u
    k.exp = opt(a, "--split", "1") == "e"; let step: f64 = opt(a, "--step", ".1").parse().unwrap(); let tol: f64 = opt(a, "--tol", "1e-6").parse().unwrap();   // at b = -1 the noise of S_D(0) from rounding is larger: about 1e-4 is needed
    let set = |k: &mut Const, q: &[f64; 6]| -> Vec<f64> { k.lam = [q[0], q[1]]; k.flu = q[5]; mat.iter().zip(&mat2).enumerate().map(|(i, (m, n))| (m + (n - m) * q[4]) * q[2] * if i == 0 { q[3] } else { 1. }).collect() };
    let show = |k: &Const, q: &[f64; 6], f: &Fp, g: &[(C, Vec<C>)]| {
        let at = |c: &[f64]| [0., 1., 4., 10., 25., 56.].iter().map(|z| format!("{:+.4}", crate::tables::phi(*z).iter().zip(c).map(|(a, b)| a * b).sum::<f64>())).collect::<Vec<_>>().join(" ");
        let c = k.case(&f.y);
        println!("lC {:.3} lD {:.3} matter {:.3} m {:.3} transition {:.3} gravitons {:.3}: u {:+.5} w {:+.6} C(0,1,4,10,25,56) {} D {}; residual {:.0e}; det A {:+.2e}; theta {}", q[0], q[1], q[2], q[3], q[4], q[5], f.y[0], f.y[1], at(&c.a[3..3 + NB]), at(&c.a[3 + NB..3 + 2 * NB]), f.res, f.det, g.iter().map(|(t, _)| if t.1 == 0. { format!("{:.3}", t.0) } else { format!("{:.3}+-{:.3}i", t.0, t.1) }).collect::<Vec<_>>().join(", "));
        std::io::stdout().flush().unwrap();
    };
    let mut q = v[0]; let m = set(k, &q);
    let Some(f) = newton_fp(k, e, &m, &y, tol, None) else { println!("there is no point at the start of the path: {q:?}"); return; };
    y = f.y.clone(); show(k, &q, &f, &growing(&f.j));
    let out = std::path::PathBuf::from(opt(a, "--out", ".")); std::fs::create_dir_all(&out).unwrap();
    let src = std::fs::read_to_string(std::path::Path::new(&a[1]).join("const.txt")).unwrap();
    std::fs::write(out.join("const.txt"), src).unwrap();
    let save = |i: usize, q: &[f64; 6], f: &Fp, m: &[f64]| {
        let j = |v: &[f64]| v.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ");
        let mut add = format!("MAT_p{i} {}\nFP_p{i} {}\nLAM_p{i} {} {}\n", j(m), j(&f.y), q[0], q[1]);
        let g: Vec<_> = growing(&f.j).into_iter().filter(|g| g.0.0 < 3.7 || g.0.1 != 0.).collect();     // direction ~4 - Lambda tuning
        for (n, (t, w)) in g.iter().enumerate() { add += &format!("GROW_p{i}_{n} {:e} {:e} {} {}\n", t.0, t.1, j(&w.iter().map(|c| c.0).collect::<Vec<_>>()), j(&w.iter().map(|c| c.1).collect::<Vec<_>>())); }
        std::fs::OpenOptions::new().append(true).open(out.join("const.txt")).unwrap().write_all(add.as_bytes()).unwrap();
    };
    save(0, &q, &f, &m);
    let mut prev: Option<(Vec<f64>, f64)>; let mut jac = f.j0;
    for (i, b) in v.iter().enumerate().skip(1) {
        let a0 = q; let (mut s, mut h) = (0f64, step); prev = None;
        while s < 1. {
            let s1 = (s + h).min(1.);
            let p: [f64; 6] = std::array::from_fn(|n| a0[n] + s1 * (b[n] - a0[n])); let m = set(k, &p);
            let g: Vec<f64> = match &prev { Some((y0, s0)) => y.iter().zip(y0).map(|(a, b)| a + (a - b) * (s1 - s) / (s - s0)).collect(), None => y.clone() };
            match newton_fp(k, e, &m, &g, tol, Some(&jac)).filter(|f| size(k, &f.y.iter().zip(&y).map(|(a, b)| a - b).collect::<Vec<_>>()) < 1.5) {
                Some(f) => { prev = Some((y.clone(), s)); y = f.y.clone(); jac.clone_from(&f.j0); s = s1; q = p; show(k, &q, &f, &growing(&f.j)); if s >= 1. { save(i, &q, &f, &m); } h *= 1.3; }
                None => { h /= 2.; if h < 0.02 * step { println!("the point is lost past {q:?}, step {h:.0e}"); s = 2.; } }
            }
        }
        if s > 1. { break; }
    }
}

/// Smallest over P >= min P(y) denominators of the spin 2 and scalar loops: (D P + w) P - u and 1.5 C P^2 + .. + u for the scalar (at tr h = 0), which has the opposite sign.
pub fn gap(k: &Const, y: &[f64]) -> [(f64, f64); 2] { gap_to(k, y, f64::MAX) }
/// The same only at P <= pmax: beyond the last node C and D are merely continued, and the sign at infinity is decided by the last node.
pub fn gap_to(k: &Const, y: &[f64], pmax: f64) -> [(f64, f64); 2] {
    let (a, m) = (k.g("REG")[0], crate::asym::scalar_mode(k.g("B")[0])); let lo = (0..400).map(|i| i as f64 * 0.01).map(|z| z + a * (-z * z).exp()).fold(9., f64::min); let mut o = [(f64::MAX, 0.); 2]; let top = k.g("P2").last().map_or(150., |z| z.max(150.));   // further on C and D are taken from the last node
    for i in 0..=600 { let p = lo * (i as f64 * 0.02).exp(); if p > pmax { break; } let f = |c: &[f64]| dot(&crate::tables::phi(p.min(top)), c); let v = [-y[0] + y[1] * p + f(&y[2 + NB..]) * p * p, (m[0] * y[0] + m[1] * y[1] * p + m[2] * f(&y[2..2 + NB]) * p * p) * m[0].signum()];
        for (o, v) in o.iter_mut().zip(v) { if v < o.0 { *o = (v, p); } } }
    o
}
/// Fraction m of the matter contribution to u at which y is a point, and the remainder of the equations itself.
fn share(k: &mut Const, e: &Engine, mat: &[f64], y: &[f64]) -> Option<f64> { let f = k.fix.take(); let r = residual(k, e, mat, y); k.fix = f; r.map(|r| 1. - r[0] * 32. * PI * PI / mat[0]) }
/// Command ufix: point at a given u (--us from:to, --step), prints the needed fraction m of the matter contribution to u. --scan 1: grid of initial points at fraction --m.
pub fn ufix(k: &mut Const, e: &Engine, a: &[String], opt: fn(&[String], &str, &str) -> String) {
    let lab = opt(a, "--mat", "p0"); let mut mat = k.g(&format!("MAT_{lab}")).to_vec(); let f = |n: &str, d: &str| opt(a, n, d).parse::<f64>().unwrap(); let tol = f("--tol", "1e-6"); k.fine = f("--fine", "1");
    let lam: Vec<f64> = opt(a, "--lam", "1:1").split(':').map(|x| x.parse().unwrap()).collect(); k.lam = [lam[0], lam[1]]; k.flu = f("--flu", "0"); k.exp = opt(a, "--split", "1") == "e";   // 0:0 - number couplings C(0), D(0)
    let at = |c: &[f64]| [0., 1., 4., 10., 25., 56.].iter().map(|z| format!("{:+.4}", crate::tables::phi(*z).iter().zip(c).map(|(a, b)| a * b).sum::<f64>())).collect::<Vec<_>>().join(" ");
    let show = |k: &Const, y: &[f64], m: f64, res: f64| { let g = gap(k, y); println!("u {:+.4} m {m:+.4} w {:+.5} C(0,1,4,10,25,56) {} D {}; denominators: {:.4} at P = {:.1}, scalar {:.4} at {:.1}; residual {res:.0e}", y[0], y[1], at(&y[2..2 + NB]), at(&y[2 + NB..]), g[0].0, g[0].1, g[1].0, g[1].1); std::io::stdout().flush().unwrap(); };
    if opt(a, "--scan", "0") == "1" {
        mat[0] *= f("--m", "1"); let list = |n: &str, d: &str| -> Vec<f64> { opt(a, n, d).split(',').map(|x| x.parse().unwrap()).collect() }; let u0 = mat[0] / FU4; let mut found: Vec<Vec<f64>> = vec![]; let (mut n, mut bad) = (0, 0);
        let file = opt(a, "--starts", ""); let mut st: Vec<[f64; 4]> = vec![]; if file.is_empty() { for d in list("--ds", "0.03,0.06,0.1,0.2,0.5") { for c in list("--cs", "0.2,1,3") { for w in list("--ws", "-0.03,0.05,0.2") { st.push([u0, w, c, d]); } } } } else { st = std::fs::read_to_string(file).unwrap().lines().map(|l| { let v: Vec<f64> = l.split(' ').map(|x| x.parse().unwrap()).collect(); [v[0], v[1], v[2], v[3]] }).collect(); }   // --starts - file of lines u w C D
        for [u, w, c, d] in st { n += 1; let mut y = vec![0.; NX]; y[0] = u; y[1] = w; y[2] = c; y[2 + NB] = d;
            match newton_fp(k, e, &mat, &y, tol, None) { Some(p) => { if found.iter().all(|q| size(k, &q.iter().zip(&p.y).map(|(a, b)| a - b).collect::<Vec<_>>()) > 1e-3) { print!("start D {d} C {c} w {w}: "); show(k, &p.y, f("--m", "1"), p.res); found.push(p.y); } } None => bad += 1 } }
        println!("starts {n}, did not converge {bad}, distinct points {}", found.len()); return;
    }
    if opt(a, "--map", "0") != "0" {   // number couplings: S depend only on ratios of couplings; map of S at C = 1 over D, w and u between the zeros of the two denominators at P < 8 (further there is no regulator); --map n - nodes per axis
        let n: usize = opt(a, "--map", "0").parse().unwrap(); let (a0, m) = (k.g("REG")[0], crate::asym::scalar_mode(k.g("B")[0])); let lo = (0..4000).map(|i| i as f64 * 0.001).map(|z| z + a0 * (-z * z).exp()).fold(9., f64::min); let mut q = vec![]; let plus = opt(a, "--plus", "0") == "1";   // --plus 1: only 0 < u, nodes refined towards the zero of the spin 2 denominator
        if opt(a, "--unit", "0") == "1" {   // normalization u = 1: w by sinh, D and C - distance (in logarithm) to the zero of its denominator
            let up = |f: &dyn Fn(f64) -> f64| (0..400).map(|i| f(lo + (8. - lo) * i as f64 / 399.)).fold(f64::MIN, f64::max); let g = |l: usize| 1e-4 * 1e7f64.powf(l as f64 / (n - 1) as f64);
            for i in 0..n { let w = 0.02 * (8. * (2. * i as f64 / (n - 1) as f64 - 1.)).sinh() / 2.; let (d0, c0) = (up(&|p| (1. - w * p) / (p * p)), up(&|p| -(m[0] + m[1] * w * p) / (m[2] * p * p))); for j in 0..n { for l in 0..n { q.push(([i, j, l], [1., w, c0 + g(j), d0 + g(l)])); } } }
        } else {
        for i in 0..n { let t = -0.45 + 1.45 * i as f64 / (n - 1) as f64; let d = 30. * t * t.abs().powi(3); for j in 0..n { let t = -1. + 2. * j as f64 / (n - 1) as f64; let w = 10. * t * t.abs().powi(2) * if plus { 1. + d.abs() / 3. } else { 1. };
            let low = |f: &dyn Fn(f64) -> f64| (0..200).map(|i| f(lo + (8. - lo) * i as f64 / 199.)).fold(f64::MAX, f64::min); let up = low(&|p| (w + d * p) * p); let dn = low(&|p| (m[1] * w + m[2] * p) * p / m[0]); if up <= -dn || plus && up <= 0. { continue; }
            for l in 0..n { let x = (1. - (PI * (l as f64 + 0.5) / n as f64).cos()) / 2.; let u = if plus { up * (1. - 1e-4f64.powf(1. - (l as f64 + 0.5) / n as f64)) } else { -dn + (up + dn) * x }; q.push(([i, j, l], [u, w, 1., d])); } } } }
        let t = std::time::Instant::now(); let mut o = std::io::BufWriter::new(std::fs::File::create(opt(a, "--save", "map.tsv")).unwrap());
        for c in q.chunks(200) { let cs: Vec<Case> = c.iter().map(|(_, v)| { let mut y = vec![0.; NX]; y[0] = v[0]; y[1] = v[1]; y[2] = v[2]; y[2 + NB] = v[3]; k.case(&y) }).collect(); for (r, (i, v)) in e.eval_part(&cs, false, true).iter().zip(c) { let l = linear(k, r, &mat); writeln!(o, "{} {} {} {:e} {:e} {:e} {:e} {:e} {:e} {:e} {} {:e}", i[0], i[1], i[2], v[0], v[1], v[3], l.s[0], l.s[NP], l.s[2 * NP], l.s[2 * NP + 1], r.ok as u8, v[2]).unwrap(); } }
        println!("nodes {}, {:.1} s", q.len(), t.elapsed().as_secs_f64()); return;
    }
    if opt(a, "--probe", "0") == "1" {   // smoothness of S along the last segment of the --from file: S themselves at uniform steps
        let t = std::fs::read_to_string(opt(a, "--from", "")).unwrap(); let p: Vec<Vec<f64>> = t.lines().map(|l| l.split(' ').skip(2).map(|x| x.parse().unwrap()).collect()).collect(); let (y1, y0) = (&p[p.len() - 1], &p[p.len() - 2]);
        let h = f("--ph", "0.1"); let ys: Vec<Vec<f64>> = (-6..=6).map(|i| y1.iter().zip(y0).map(|(a, b)| a + (a - b) * h * i as f64).collect()).collect(); let o = e.eval_part(&ys.iter().map(|y| k.case(y)).collect::<Vec<_>>(), true, true);
        for (i, (o, y)) in o.iter().zip(&ys).enumerate() { let l = linear(k, o, &mat); let g = gap(k, y); println!("{} {} {:.4} {:.4} {}", i as i32 - 6, o.ok, g[0].0, g[1].0, l.s.iter().map(|x| format!("{x:.6e}")).collect::<Vec<_>>().join(" ")); } return;
    }
    if opt(a, "--probe", "0") == "2" { let t = std::fs::read_to_string(opt(a, "--from", "")).unwrap(); let y: Vec<f64> = t.lines().last().unwrap().split(' ').skip(2).map(|x| x.parse().unwrap()).collect(); for h in [1., 0.3, 0.1, 0.03, 0.01] { k.fine = h; let (r, j, _, _) = fp(k, e, &mat, &y).unwrap(); println!("{h} {} {}", r.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" "), j.iter().flatten().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")); } return; }
    let arc = f("--arc", "0");
    if arc > 0. {   // arc-length continuation in weights u : 1, w : 30, C : 3, D : 30; the start is the last two points of --from
        let wt = |i: usize| if i == 0 { 1. } else if i == 1 || i >= 2 + NB { 30. } else { 3f64 }; let src = opt(a, "--from", ""); let mut p: Vec<Vec<f64>> = std::fs::read_to_string(&src).unwrap().lines().rev().take(2).map(|l| l.split(' ').skip(2).map(|x| x.parse().unwrap()).collect()).collect(); p.reverse();
        let mut out = std::fs::File::create(opt(a, "--save", "arc.tsv")).unwrap(); let (mut h, top, mut jac) = (arc, f("--top", "0.5"), None::<Vec<Vec<f64>>>); let stop = f("--to", "-0.63");
        for _ in 0..500 { let n = p.len(); let d: Vec<f64> = (0..NX).map(|i| (p[n - 1][i] - p[n - 2][i]) * wt(i)).collect(); let l = dot(&d, &d).sqrt(); let t: Vec<f64> = (0..NX).map(|i| d[i] / l * wt(i)).collect(); let g: Vec<f64> = (0..NX).map(|i| p[n - 1][i] + d[i] / l / wt(i) * h).collect(); k.fix = Some((t.clone(), dot(&t, &g)));
            match newton_fp(k, e, &mat, &g, tol, jac.as_deref()).filter(|q| { let r: Vec<f64> = (0..NX).map(|i| (q.y[i] - g[i]) * wt(i)).collect(); dot(&r, &r).sqrt() < h }) {
                Some(q) => { let m = share(k, e, &mat, &q.y).unwrap_or(f64::NAN); show(k, &q.y, m, q.res); writeln!(out, "{:e} {m:e} {}", q.y[0], q.y.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")).unwrap(); jac = Some(q.j0); p.push(q.y); h = (1.4 * h).min(top); if m < stop { println!("fraction {m:.3} reached"); break; } }
                None => { h /= 2.; jac = None; if h < 1e-3 * arc { println!("the branch is lost, step {h:.0e}"); break; } } } }
        return;
    }
    let us: Vec<f64> = opt(a, "--us", "-0.18:0.1").split(':').map(|x| x.parse().unwrap()).collect(); let save = opt(a, "--save", ""); let from = opt(a, "--from", "");   // --save - file of points (u m y[..]), --from - start from the last point of such a file
    let mut y = if from.is_empty() { k.g(&format!("FP_{lab}")).to_vec() } else { std::fs::read_to_string(&from).unwrap().lines().last().unwrap().split(' ').skip(2).map(|x| x.parse().unwrap()).collect() }; let (mut u, mut h) = (y[0], f("--step", "0.02")); let mut out = (!save.is_empty()).then(|| std::fs::File::create(&save).unwrap()); let h0 = h; let dir = (us[1] - u).signum(); let mut prev: Option<(Vec<f64>, f64)> = None; let mut jac: Option<Vec<Vec<f64>>> = None; let mut first = true;
    loop {
        let u1 = if first { u } else { let x = u + dir * h; if (x - us[1]) * dir > 0. { us[1] } else { x } }; k.fix = Some(((0..NX).map(|i| (i == 0) as u8 as f64).collect(), u1)); let g: Vec<f64> = match &prev { Some((y0, s0)) => y.iter().zip(y0).map(|(a, b)| a + (a - b) * (u1 - u) / (u - s0)).collect(), None => y.clone() };
        match newton_fp(k, e, &mat, &g, tol, jac.as_deref()).filter(|f| size(k, &f.y.iter().zip(&y).map(|(a, b)| a - b).collect::<Vec<_>>()) < 1.5) {
            Some(p) => { if !first { prev = Some((y, u)); } first = false; y = p.y; u = u1; jac = Some(p.j0); let m = share(k, e, &mat, &y).unwrap_or(f64::NAN); show(k, &y, m, p.res); if let Some(o) = &mut out { writeln!(o, "{u:e} {m:e} {}", y.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" ")).unwrap(); } h = (h * 1.3).min(2. * h0); if (us[1] - u) * dir <= 1e-12 { break; } }
            None => { if first { println!("there is no point at the start"); break; } h /= 2.; if h < 1e-3 * h0 { println!("the point is lost past u = {u:+.5}"); break; } } } }
}
const FU4: f64 = 128. * PI * PI;

#[cfg(test)]
mod tests {
    use super::*;
    /// A = T diag(-3, -0.5, 0.7, block -1 +- 2i) T^-1: det A > 0, while there are two negative real ones; the complex pair does not count.
    #[test]
    fn negative_known() {
        let b = [[-3., 0., 0., 0., 0.], [0., -0.5, 0., 0., 0.], [0., 0., 0.7, 0., 0.], [0., 0., 0., -1., 2.], [0., 0., 0., -2., -1.]]; let n = 5;
        let t = |p: usize, d: f64| -> Vec<Vec<f64>> { (0..n).map(|i| (0..n).map(|j| if i == j { d } else { ((p * i + 7 * j + 1) % 5) as f64 * 0.13 }).collect()).collect() }; let mul = |a: &[Vec<f64>], b: &[Vec<f64>]| -> Vec<Vec<f64>> { (0..n).map(|i| (0..n).map(|j| (0..n).map(|k| a[i][k] * b[k][j]).sum()).collect()).collect() };
        let (q, r) = (t(3, 1.), t(2, 1.5)); let tb = mul(&q, &b.map(|r| r.to_vec()));     // J1 = T R, J0 = A J1 = T B R
        let (j0, j1) = (mul(&tb, &r), mul(&q, &r)); assert!(det(&j0) * det(&j1) > 0.); let l = negative(&j0, &j1); assert_eq!(l.len(), 2, "{l:?}"); assert!((l[0] + 3.).abs() < 1e-9 && (l[1] + 0.5).abs() < 1e-9, "{l:?}");
        assert!(negative(&j1, &j1).is_empty()); assert!(negative(&j1, &[]).is_empty() && growing(&[]).is_empty());
    }
    #[test]
    fn eig_known() {                                             // A = T diag(blocks) T^-1: exponents -4, -1.3 +- 0.8i, 2, 0.5
        let b = [[-4., 0., 0., 0., 0.], [0., -1.3, 0.8, 0., 0.], [0., -0.8, -1.3, 0., 0.], [0., 0., 0., 2., 0.], [0., 0., 0., 0., 0.5]];
        let t: Vec<Vec<f64>> = (0..5).map(|i| (0..5).map(|j| if i == j { 1. } else { ((3 * i + 7 * j + 1) % 5) as f64 * 0.13 }).collect()).collect();
        let tb: Vec<Vec<f64>> = (0..5).map(|i| (0..5).map(|j| (0..5).map(|k| t[i][k] * b[k][j]).sum()).collect()).collect();
        let mut a = vec![vec![0.; 5]; 5];                        // A T = T B -> T^T A^T = (T B)^T
        for i in 0..5 { let mut m: Vec<Vec<f64>> = (0..5).map(|r| (0..5).map(|c| t[c][r]).collect()).collect(); let mut v = tb[i].clone(); solve(&mut m, &mut v); a[i] = v; }
        let mut l = eigvals(&a); l.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.total_cmp(&y.1)));
        for (x, y) in l.iter().zip([(-4., 0.), (-1.3, -0.8), (-1.3, 0.8), (0.5, 0.), (2., 0.)]) { assert!((x.0 - y.0).hypot(x.1 - y.1) < 1e-10, "{} {}", x.0, x.1); }
        for x in &l { let v = eigvec(&a, *x); for i in 0..5 { let s = (0..5).fold(C(0., 0.), |s, j| s + v[j].k(a[i][j])) - *x * v[i]; assert!(s.0.hypot(s.1) < 1e-7); } }
    }
}
