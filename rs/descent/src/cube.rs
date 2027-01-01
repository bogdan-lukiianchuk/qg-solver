//! Coefficient c3 of the Weyl cube C_abcd C_cdef C_efab / k^2: dc3/dln k = 2 c3 - beta/2 [5 W_2'(0) + W_0s'(0) + (N - 4) W'(0)], N = bosonic minus fermionic states of matter.
//! Background with Ric = 0: only one cube remains there, and the trace of any Lichnerowicz operator over a multiplet equals the number of components times the scalar trace. The response of c3 itself in the Hessian is not taken into account.
use crate::{asym, num::PI};

type T4 = Box<dyn Fn(usize, usize, usize, usize) -> f64>;
/// Cubic invariants with the signs R_abab > 0 on the sphere: [R^3, R Ric^2, R Riem^2, Ric^3, Ric Ric Riem, Ric Riem Riem, I1, I2]; I1 = R_ijkn R_ijlp R_knlp, I2 = R_ijkn R_ilkp R_jlnp.
fn invs(r: &T4, d: usize) -> [f64; 8] {
    let n = 0..d; let mut ric = vec![vec![0.; d]; d]; for i in n.clone() { for j in n.clone() { ric[i][j] = n.clone().map(|a| r(a, i, a, j)).sum(); } } let s: f64 = n.clone().map(|i| ric[i][i]).sum();
    let mut o = [s * s * s, 0., 0., 0., 0., 0., 0., 0.];
    for i in n.clone() { for j in n.clone() { o[1] += s * ric[i][j] * ric[i][j]; for k in n.clone() { o[3] += ric[i][j] * ric[j][k] * ric[k][i]; for l in n.clone() { let x = r(i, j, k, l); o[2] += s * x * x; o[4] += ric[i][j] * ric[k][l] * r(i, k, j, l); for m in n.clone() { o[5] += ric[i][m] * x * r(m, j, k, l); }
        if x != 0. { for p in n.clone() { for q in n.clone() { o[6] += x * r(i, j, p, q) * r(k, l, p, q); o[7] += x * r(i, p, k, q) * r(j, p, l, q); } } } } } } }
    o
}
/// a_6 of the scalar Laplacian without the factor (4 pi)^{-d/2}: Gilkey 1975, Vassilevich hep-th/0306138; grad2 - integral of |D Riem|^2 after integration by parts.
fn a6(v: &[f64; 8], grad2: f64) -> f64 { (35. / 9. * v[0] - 14. / 3. * v[1] + 14. / 3. * v[2] - 208. / 9. * v[3] + 64. / 3. * v[4] - 16. / 3. * v[5] + 44. / 9. * v[6] + 80. / 9. * v[7] - 3. * grad2) / 5040. }
/// Curvature of type D with Ric = 0 (Schwarzschild, a = m/r^3): sectional 2a in the planes 01 and 23, -a in the others, plus R_0123.. = 0.
fn schw() -> T4 { Box::new(|i, j, k, l| { if i == j || k == l { return 0.; } let v = if (i < 2) == (j < 2) { 2. } else { -1. }; if (i, j) == (k, l) { v } else if (i, j) == (l, k) { -v } else { 0. } }) }
/// beta: a_6 of a scalar on a background with Ric = 0 in fractions of I1. int |D Riem|^2 = 3 int I1 (Schwarzschild: 720 a^2 f/r^2 against 96 a^3).
pub fn beta() -> f64 { let v = invs(&schw(), 4); a6(&v, 3. * v[6]) / v[6] / (16. * PI * PI) }
/// W_i'(0) of three kinds of modes: [spin 2, scalar, massless]. f(z) = D or C; rates - (w', D', C') in ln k at constant z.
pub fn slopes(a: f64, b: f64, u: f64, w: f64, d: &dyn Fn(f64) -> f64, c: &dyn Fn(f64) -> f64, y: Option<(f64, &dyn Fn(f64) -> f64, &dyn Fn(f64) -> f64)>) -> [f64; 3] {
    let p = |z: f64| z + a * (-z * z).exp(); let h = 1e-3; let dv = |f: &dyn Fn(f64) -> f64, z: f64| (f(z + h) - f(z - h)) / (2. * h);
    let mode = |m: [f64; 3], f: &dyn Fn(f64) -> f64, wd: f64, fd: Option<&dyn Fn(f64) -> f64>| { let k = |z: f64| m[0] * u + m[1] * w * z + m[2] * f(z.max(0.)) * z * z; let kd = |z: f64| m[1] * wd * z + fd.map_or(0., |g| m[2] * g(z.max(0.)) * z * z);
        let r = |z: f64| k(p(z)) - k(z); let q = |z: f64| (4. * r(z) - 2. * z * dv(&r, z) + kd(p(z)) - kd(z)) / k(p(z)); let e = 6e-3; (q(-2. * e) - 8. * q(-e) + 8. * q(e) - q(2. * e)) / (12. * e) };
    let s = asym::scalar_mode(b); let (wd, dd, cd) = match y { Some((w, d, c)) => (w, Some(d), Some(c)), None => (0., None, None) };
    [mode([-1., 1., 1.], d, wd, dd), mode(s, c, wd, cd), -2. / a]
}
/// Source S: dc3/dln k = 2 c3 + S. n - matter (scalars, vectors, Dirac).
pub fn source(s: [f64; 3], n: [f64; 3]) -> f64 { -0.5 * beta() * (5. * s[0] + s[1] + (n[0] + 2. * n[1] - 4. * n[2] - 4.) * s[2]) }
fn lin(x: &[f64], y: &[f64], v: f64) -> f64 { let i = x.partition_point(|t| *t <= v).clamp(1, x.len() - 1); let j = i.clamp(2, x.len() - 2); let mut s = 0.; for a in j - 2..j + 2 { let mut l = y[a]; for b in j - 2..j + 2 { if a != b { l *= (v - x[b]) / (x[a] - x[b]); } } s += l; } s }
/// cube <proj output> --ang 210 --a 2 --b -999 [--n 4,12,24]: c3 at the point and along the descent.
pub fn cube(ar: &[String], opt: fn(&[String], &str, &str) -> String) {
    let f = |n: &str, d: &str| opt(ar, n, d).parse::<f64>().unwrap(); let (a, b) = (f("--a", "2"), f("--b", "-999")); let n: Vec<f64> = opt(ar, "--n", "4,12,24").split(',').map(|x| x.parse().unwrap()).collect(); let n = [n[0], n[1], n[2]];
    println!("beta = {:.4e} = 1/(15120 (4 pi)^2) x {:.6}; matter + ghosts: c3 = {:.4e}", beta(), beta() * 15120. * 16. * PI * PI, 0.25 * beta() * (n[0] + 2. * n[1] - 4. * n[2] - 4.) * -2. / a);
    let txt = std::fs::read_to_string(&ar[1]).unwrap(); let mut z = vec![]; let mut rows: Vec<Vec<f64>> = vec![]; let ang = opt(ar, "--ang", "210");
    for l in txt.lines() { if let Some((_, t)) = l.split_once("z =") { z = t.split_whitespace().map(|x| x.parse::<f64>().unwrap()).collect(); } else if l.split(' ').next() == Some(&ang) { rows.push(l.split_whitespace().map(|x| x.parse().unwrap()).collect()); } }
    let m = z.len(); let mut c3 = f64::NAN; println!("  t       w         W2'(0)    Ws'(0)   source/2      c3");
    for i in 0..rows.len() {
        let (p, q, r) = (&rows[i.saturating_sub(1)], &rows[i], &rows[(i + 1).min(rows.len() - 1)]); let dt = r[1] - p[1];
        let d = |x: f64| lin(&z, &q[30 + m..], x); let c = |x: f64| lin(&z, &q[30..30 + m], x).tan(); let dd = |x: f64| -(lin(&z, &r[30 + m..], x) - lin(&z, &p[30 + m..], x)) / dt; let cd = |x: f64| -(lin(&z, &r[30..30 + m], x).tan() - lin(&z, &p[30..30 + m], x).tan()) / dt;
        let s = slopes(a, b, q[2], q[3], &d, &c, Some((-(r[3] - p[3]) / dt, &dd, &cd))); let so = source(s, n);
        if i == 0 { c3 = -so / 2.; } else { let h = q[1] - p[1]; let e = (-2. * h).exp(); c3 = c3 * e - so / 2. * (1. - e); }
        if i % 8 == 0 || i + 1 == rows.len() { println!("{:7.3} {:+.3e} {:+9.3} {:+9.3} {:+.3e} {:+.3e}", q[1], q[3], s[0], s[1], -so / 2., c3); }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// Coefficient of t^3 in (4 pi t)^{d/2} Tr e^{-t Delta}/V: from the spectrum, excluding lower orders by Richardson differences.
    fn heat(f: &dyn Fn(f64) -> f64, a: [f64; 3]) -> f64 { let g = |t: f64| (f(t) - a[0] - a[1] * t - a[2] * t * t) / (t * t * t); let t = 0.02; let (x, y, z, w) = (g(t), g(2. * t), g(3. * t), g(4. * t)); 4. * x - 6. * y + 4. * z - w }
    fn delta(i: usize, j: usize) -> f64 { (i == j) as u8 as f64 }
    fn check(r: T4, d: usize, s: f64, r2: f64, rm: f64, f: &dyn Fn(f64) -> f64) { let want = heat(f, [1., s / 6., (5. * s * s - 2. * r2 + 2. * rm) / 360.]); let v = a6(&invs(&r, d), 0.); assert!((v / want - 1.).abs() < 2e-4, "{v} {want}"); }
    /// Exact spectra: S^2, S^4, S^2 x S^2 and CP^2 (for it and S^2 x S^2 the Weyl part is not zero).
    #[test]
    fn exact_spectra() {
        let s2 = |t: f64| (0..200).map(|l| { let l = l as f64; (2. * l + 1.) * (-t * l * (l + 1.)).exp() }).sum::<f64>() * t;
        let sph = |d: usize| -> T4 { Box::new(move |i, j, k, l| { let _ = d; delta(i, k) * delta(j, l) - delta(i, l) * delta(j, k) }) };
        check(sph(2), 2, 2., 2., 4., &s2);
        let s4 = |t: f64| (0..200).map(|l| { let l = l as f64; (l + 1.) * (l + 2.) * (2. * l + 3.) / 6. * (-t * l * (l + 3.)).exp() }).sum::<f64>() * 16. * PI * PI * t * t / (8. * PI * PI / 3.); check(sph(4), 4, 12., 36., 24., &s4);
        check(Box::new(|i, j, k, l| if i / 2 == j / 2 && j / 2 == k / 2 && k / 2 == l / 2 { delta(i, k) * delta(j, l) - delta(i, l) * delta(j, k) } else { 0. }), 4, 4., 4., 8., &|t| s2(t) * s2(t));
        // CP^2, sectional 1..4: Ric = 6, R = 24, Riem^2 = 192, spectrum 4k(k + 2), multiplicity (k + 1)^3, volume pi^2/2
        let j = |a: usize, b: usize| match (a, b) { (0, 1) | (2, 3) => 1., (1, 0) | (3, 2) => -1., _ => 0. };
        check(Box::new(move |a, b, c, d| delta(a, c) * delta(b, d) - delta(a, d) * delta(b, c) + j(a, c) * j(b, d) - j(a, d) * j(b, c) + 2. * j(a, b) * j(c, d)), 4, 24., 144., 192., &|t| (0..100).map(|k| { let k = k as f64; (k + 1.).powi(3) * (-4. * t * k * (k + 2.)).exp() }).sum::<f64>() * 32. * t * t);
    }
    /// Ric = 0: I2 = I1/2, |D Riem|^2 = I1 + 4 I2 under the integral, a_6 = I1/15120.
    #[test]
    fn ricci_flat() { let v = invs(&schw(), 4); assert!((v[6] - 96.).abs() < 1e-9 && (v[7] / v[6] - 0.5).abs() < 1e-12, "{v:?}"); assert!(v[..6].iter().all(|x| x.abs() < 1e-12)); assert!((beta() * 16. * PI * PI * 15120. - 1.).abs() < 1e-12);
        let (n, m) = (200000, 1.); let (mut g, mut i) = (0., 0.); for q in 0..n { let s = (q as f64 + 0.5) / n as f64 / 2.; let r = 1. / s; let dr = r * r / n as f64 / 2.; g += 720. * m * m * (r - 2. * m) / r.powi(9) * r * r * dr; i += 96. * (m / r.powi(3)).powi(3) * r * r * dr; } assert!((g / i - 3.).abs() < 1e-6, "{}", g / i); }
    /// A mode without self-interaction (u = 0, C = D = 0) differs from a massless one only by the dimension of the coupling: W_2 = 4 r/P - .. against 2 r/P.
    #[test]
    fn free_mode() { let o = |_: f64| 0.; let s = slopes(2., -999., 0., 1., &o, &o, Some((-2., &o, &o))); assert!((s[0] - s[2]).abs() < 1e-6 && (s[1] - s[2]).abs() < 1e-6, "{s:?}"); }
}
