//! Poles of the propagators as k -> 0 in the p^2 plane with a cut along p^2 < 0. x = p^2/M^2, M^2 = 1/(8 pi G), L = ln x = ln|x| + i b, |b| < pi.
//! Spin 2: G = 1/(p^2 H2), H2 = 1 + 2 x D. Scalar beyond GR: 1/(p^2 H0), H0 = 1 + 6 x C. A zero of H is a pole.
//! Continuation in three ways: density on the cut with smoothing (cut), polynomial in a disk (disk), continued fraction (frac). The first two consider the function analytic in the plane with the cut, the third does not.
use crate::{num::PI, tables::C};
use std::io::BufRead;

const ONE: C = C(1., 0.);
fn abs(a: C) -> f64 { a.0.hypot(a.1) }
fn arg(a: C) -> f64 { a.1.atan2(a.0) }
fn exp(a: C) -> C { let e = a.0.exp(); C(e * a.1.cos(), e * a.1.sin()) }
fn div(a: C, b: C) -> C { a * b.inv() }
/// Least squares by Householder reflections; a - rows.
fn lsq(a: &mut [Vec<f64>], b: &mut [f64]) -> Vec<f64> {
    let (m, n) = (a.len(), a[0].len()); assert!(m >= n);
    for k in 0..n {
        let s = (k..m).map(|i| a[i][k] * a[i][k]).sum::<f64>().sqrt(); if s == 0. { continue; } let al = if a[k][k] > 0. { -s } else { s };
        let mut v: Vec<f64> = (k..m).map(|i| a[i][k]).collect(); v[0] -= al; let vv: f64 = v.iter().map(|x| x * x).sum(); if vv == 0. { continue; }
        for j in k..n { let d = 2. / vv * (k..m).map(|i| v[i - k] * a[i][j]).sum::<f64>(); for i in k..m { a[i][j] -= d * v[i - k]; } }
        let d = 2. / vv * (k..m).map(|i| v[i - k] * b[i]).sum::<f64>(); for i in k..m { b[i] -= d * v[i - k]; }
    }
    let mut x = vec![0.; n]; for k in (0..n).rev() { let s: f64 = (k + 1..n).map(|j| a[k][j] * x[j]).sum(); x[k] = (b[k] - s) / a[k][k]; } x
}
type Fun = Box<dyn Fn(C) -> C + Send + Sync>;
/// f = c - int dl r(l)/(1 + e^(L - l)), r - polyline with nodes every h; r(l) = Im f/pi on the cut. Penalty lam on the second difference of r.
fn cut(l: &[f64], y: &[f64], h: f64, lam: f64) -> (Fun, Vec<(f64, f64)>) {
    const M: i32 = 16; let (a, b) = (l[0] - 6., l[l.len() - 1] + 6.); let n = ((b - a) / h).ceil() as usize + 1;
    let ker = move |j: usize, z: C| { let t = a + j as f64 * h; let mut s = C(0., 0.); for q in 1 - M..M { let u = q as f64 / M as f64; s = s + (ONE + exp(z - C(t + u * h, 0.))).inv().k((1. - u.abs()) * h / M as f64); } s };
    let mut m: Vec<Vec<f64>> = l.iter().map(|&x| { let mut r = vec![1.]; r.extend((0..n).map(|j| -ker(j, C(x, 0.)).0)); r }).collect(); let mut v = y.to_vec();
    for j in 0..n { let mut r = vec![0.; n + 1]; if j == 0 || j == n - 1 { r[1 + j] = lam; } else { r[j] = -lam; r[1 + j] = 2. * lam; r[2 + j] = -lam; } m.push(r); v.push(0.); }
    let x = lsq(&mut m, &mut v); let den = (0..n).map(|j| (a + j as f64 * h, x[1 + j])).collect();
    (Box::new(move |z| (0..n).fold(C(x[0], 0.), |s, j| s - ker(j, z).k(x[1 + j]))), den)
}
/// t = (sqrt x - sqrt c)/(sqrt x + sqrt c): plane with a cut -> disk |t| < 1.
fn disk_t(z: C, c: f64) -> C { let q = exp((z - C(c.ln(), 0.)).k(0.5)); div(q - ONE, q + ONE) }
fn disk(l: &[f64], y: &[f64], c: f64, n: usize) -> Fun {
    let row = move |z: C| { let t = disk_t(z, c); let mut p = vec![ONE, t]; for j in 2..=n { let q = (t * p[j - 1]).k(2.) - p[j - 2]; p.push(q); } p };
    let mut m: Vec<Vec<f64>> = l.iter().map(|&x| row(C(x, 0.)).iter().map(|v| v.0).collect()).collect(); let x = lsq(&mut m, &mut y.to_vec());
    Box::new(move |z| row(z).iter().zip(&x).fold(C(0., 0.), |s, (p, a)| s + p.k(*a)))
}
/// Thiele continued fraction in t through n points.
fn frac(l: &[f64], y: &[f64], c: f64, n: usize) -> Fun {
    let id: Vec<usize> = (0..n).map(|i| i * (l.len() - 1) / (n - 1)).collect(); let t: Vec<f64> = id.iter().map(|&i| disk_t(C(l[i], 0.), c).0).collect();
    let mut a: Vec<f64> = id.iter().map(|&i| y[i]).collect(); for k in 1..n { for i in k..n { a[i] = (t[i] - t[k - 1]) / (a[i] - a[k - 1]); } }
    Box::new(move |z| { let s = disk_t(z, c); let mut v = C(a[n - 1], 0.); for i in (0..n - 1).rev() { v = C(a[i], 0.) + div(s - C(t[i], 0.), v); } v })
}
/// Zeros at 0 < b < bmax: Newton from a grid of initial points.
fn zeros(f: &dyn Fn(C) -> C, l: (f64, f64), bmax: f64) -> Vec<C> {
    let mut o: Vec<C> = vec![];
    for i in 0..=((l.1 - l.0) / 0.5) as usize { for j in 0..10 {
        let mut z = C(l.0 + 0.5 * i as f64, bmax * (j as f64 + 0.5) / 10.); let mut ok = false;
        for _ in 0..40 { let v = f(z); let d = (f(z + C(1e-5, 0.)) - f(z - C(1e-5, 0.))).k(5e4); let s = div(v, d); let q = abs(s); if !q.is_finite() { break; } z = z - s.k((0.5 / q).min(1.)); if q < 1e-10 { ok = true; break; } }
        if ok && z.1 > 1e-6 && z.1 < bmax && z.0 > l.0 && z.0 < l.1 && o.iter().all(|w| abs(*w - z) > 1e-5) { o.push(z); }
    } }
    o.sort_by(|a, b| a.1.total_cmp(&b.1)); o
}
/// Number of zeros minus number of poles at |b| < bm and l.0 < ln|x| < l.1: full rotation of the phase, f is real at b = 0.
fn count(f: &dyn Fn(C) -> C, l: (f64, f64), bm: f64) -> f64 {
    let n = 4000; let mut s = 0.; let mut p = f(C(l.0, 0.)); let seg = [(C(l.0, 0.), C(l.1, 0.)), (C(l.1, 0.), C(l.1, bm)), (C(l.1, bm), C(l.0, bm)), (C(l.0, bm), C(l.0, 0.))]; p = { let _ = p; f(seg[1].0) };
    for (a, b) in &seg[1..] { for i in 1..=n { let q = f(*a + (*b - *a).k(i as f64 / n as f64)); s += arg(div(q, p)); p = q; } }
    s / PI
}
/// Last line of a direction: (w, x, theta = arctg C, D) at x > 0.
fn read(f: &str, name: &str) -> Option<(f64, Vec<f64>, Vec<f64>, Vec<f64>)> {
    let (mut z, mut r) = (vec![], None);
    for l in std::io::BufReader::new(std::fs::File::open(f).unwrap()).lines() { let l = l.unwrap();
        if let Some((_, t)) = l.split_once("z =") { z = t.split_whitespace().map(|x| x.parse::<f64>().unwrap()).collect(); continue; }
        if l.split(' ').next() == Some(name) { r = Some(l.split_whitespace().map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>()); } }
    let v = r?; let (w, n) = (v[3], z.len()); let g = |a: usize| v[a + 1..a + n].to_vec();
    Some((w, z[1..].iter().map(|z| z / 2. / w).collect(), g(30), g(30 + n)))
}
fn show(z: &[C]) -> String { z.iter().map(|z| format!("{:.2} e^(±{:.2}i)", z.0.exp(), z.1)).collect::<Vec<_>>().join(", ") }
/// poles <proj output>[,...] [--ang 210,240] [--from 0.1] [--to 1e5]
pub fn poles(a: &[String], opt: fn(&[String], &str, &str) -> String) {
    let (lo, hi): (f64, f64) = (opt(a, "--from", "0.1").parse().unwrap(), opt(a, "--to", "1e5").parse().unwrap());
    for f in a[1].split(',') { for ang in opt(a, "--ang", "195,210,225,240,270,285").split(',') {
        let Some((w, x, th, d)) = read(f, ang) else { continue }; if w < 14. { continue; }
        let id: Vec<usize> = (0..x.len()).filter(|&i| x[i] > lo && x[i] < hi).collect(); let l: Vec<f64> = id.iter().map(|&i| x[i].ln()).collect(); let y: Vec<f64> = id.iter().map(|&i| d[i]).collect();
        println!("== {f} {ang}: w = {w:.2}"); let rng = (l[0], l[l.len() - 1]);
        let err = |g: &Fun, y: &[f64]| l.iter().zip(y).map(|(l, y)| (g(C(*l, 0.)).0 - y).abs()).fold(0., f64::max);
        let one = |tag: &str, g: Fun, e: f64, m: f64, p: usize| { let h = |z: C| ONE + (exp(z) * g(z)).k(m); let n: Vec<String> = [1., 2., 3., 3.1].iter().map(|b| format!("{:.2}", count(&h, rng, *b) + p as f64)).collect(); format!("  {tag:34} error {e:.1e}; zeros: {}; number of zeros at |arg| < 1, 2, 3, 3.1: {}", show(&zeros(&h, rng, 3.1)), n.join(" ")) };
        println!(" spin 2: smallest H2 at x > 0 {:.3}", id.iter().map(|&i| 1. + 2. * x[i] * d[i]).fold(9., f64::min));
        let all = |y: &[f64], c: f64, m: f64, p: usize, back: &(dyn Fn(Fun) -> Fun + Sync)| std::thread::scope(|sc| {
            let h: Vec<_> = (0..10).map(|i| { let (l, one, err) = (&l, &one, &err); sc.spawn(move || {
                let (tag, g, den) = match i { 0..=3 => { let lam = [1e-1, 1e-2, 1e-3, 1e-4][i]; let (g, d) = cut(l, y, 0.5, lam); (format!("density, penalty {lam:.0e}"), g, Some(d)) }
                    4..=6 => { let n = [8, 12, 16][i - 4]; (format!("disk, degree {n}"), disk(l, y, c, n), None) } _ => { let n = [9, 13, 17][i - 7]; (format!("continued fraction, {n} points"), frac(l, y, c, n), None) } };
                let e = err(&g, y); let mut o = one(&tag, back(g), e, m, p);
                if let (Some(den), 0) = (den, p) { let q: Vec<String> = [0.3f64, 1., 3., 10., 30., 100., 1000.].iter().map(|v| { let i = den.partition_point(|t| t.0 < v.ln()); let (a, b) = (den[i - 1], den[i]); format!("{:+.4}", a.1 + (b.1 - a.1) * (v.ln() - a.0) / (b.0 - a.0)) }).collect(); o += &format!("\n      Im/pi on the cut at |x| = 0.3, 1, 3, 10, 30, 100, 1000: {}", q.join(" ")); }
                o }) }).collect();
            for h in h { println!("{}", h.join().unwrap()); } });
        all(&y, 20., 2., 0, &|g| g);
        // Scalar: C has simple poles at x_i > 0. S = C prod (x - x_i)/(x + x_i) is smooth, and it is what we continue.
        let c: Vec<f64> = th.iter().map(|t| t.tan()).collect(); let br = |t: f64| ((t + PI / 2.) / PI).floor(); let mut xp = vec![];
        for i in 1..x.len() { if br(th[i]) != br(th[i - 1]) { let (a, b) = (1. / c[i - 1], 1. / c[i]); xp.push((x[i - 1].ln() + (x[i] / x[i - 1]).ln() * (a / (a - b)).clamp(0., 1.)).exp()); } }
        let p = xp.iter().filter(|t| t.ln() > rng.0 && t.ln() < rng.1).count(); let y: Vec<f64> = id.iter().map(|&i| c[i] * xp.iter().map(|t| (x[i] - t) / (x[i] + t)).product::<f64>()).collect();
        println!(" scalar: poles of C at x = {:?}", xp.iter().map(|x| (x * 100.).round() / 100.).collect::<Vec<_>>());
        let back = |g: Fun| -> Fun { let xp = xp.clone(); Box::new(move |z| xp.iter().fold(g(z), |s, t| { let e = exp(z); div(s * (e + C(*t, 0.)), e - C(*t, 0.)) })) };
        all(&y, 5., 6., p, &back);
    } }
}
#[cfg(test)]
mod tests {
    use super::*;
    fn grid(a: f64, b: f64) -> Vec<f64> { (0..120).map(|i| a + (b - a) * i as f64 / 119.).collect() }
    /// Quadratic gravity with a loop of massless matter: H = 1 + 2x(d + c ln x). At c > 0 and without a zero on x > 0 there are exactly two zeros, at c < 0 - none on the physical sheet.
    #[test]
    fn log_model() {
        let h = |d: f64, c: f64| move |z: C| ONE + (exp(z) * (C(d, 0.) + z.k(c))).k(2.); let r = (-12., 14.);
        assert!((count(&h(0.02, 0.0154), r, 3.14) - 2.).abs() < 0.02); assert_eq!(zeros(&h(0.02, 0.0154), r, 3.14).len(), 1);
        assert!(count(&h(0.2, -0.002), (-12., 60.), 3.14) .abs() < 1.05);                          // at c < 0 the far zero is a tachyon beyond the region
        let g = h(0.02, 0.0154); let z = zeros(&g, r, 3.14)[0]; assert!(abs(g(z)) < 1e-9);
    }
    /// Both continuations recover the zero of a known function with a cut: D = d + c [ln(x + s1) - ln(x + s2)] on data at x > 0.
    #[test]
    fn recover() {
        let ln = |a: C| C(abs(a).ln(), arg(a)); let f = |z: C| { let e = exp(z); C(0.004, 0.) + (ln(e + C(0.01, 0.)) - ln(e + C(60., 0.))).k(0.0154) };
        let l = grid(-2.3, 11.5); let y: Vec<f64> = l.iter().map(|x| f(C(*x, 0.)).0).collect(); let h = |g: &dyn Fn(C) -> C, z: C| ONE + (exp(z) * g(z)).k(2.);
        let z0 = zeros(&|z| h(&f, z), (-2.3, 11.5), 3.); assert_eq!(z0.len(), 1);
        for g in [cut(&l, &y, 0.5, 1e-3).0, disk(&l, &y, 20., 12), frac(&l, &y, 20., 13)] { let z = zeros(&|z| h(&g, z), (-2.3, 11.5), 3.); assert!(z.iter().any(|z| abs(*z - z0[0]) < 0.03), "{:?} {:?}", z, z0); }
        let den = cut(&l, &y, 0.5, 1e-3).1; let d = den.iter().find(|d| d.0 > 1.).unwrap().1; assert!((d - 0.0154).abs() < 0.002, "{d}");          // density = slope in ln x
    }
    /// An ordinary heavy scalar m^2/(x + m^2) with decay: H = 1 + 6xC, C decreases. There are no zeros on the physical sheet.
    #[test]
    fn healthy_scalar() { let h = |z: C| ONE + (exp(z) * (C(0.4, 0.) - z.k(0.01))).k(6.); assert!(count(&h, (-12., 20.), 3.14).abs() < 0.05); assert!(zeros(&h, (-12., 20.), 3.14).is_empty()); }
    #[test]
    fn exact_fits() { let mut a = vec![vec![1., 0.], vec![1., 1.], vec![1., 2.], vec![1., 3.]]; let x = lsq(&mut a, &mut [1., 3., 5., 7.]); assert!((x[0] - 1.).abs() < 1e-12 && (x[1] - 2.).abs() < 1e-12); }
}
