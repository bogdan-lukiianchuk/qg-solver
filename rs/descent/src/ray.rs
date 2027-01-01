//! Descent along the ray arg p^2 = -2 delta: t = -ln k + i delta, z = p^2/k^2 is real, so the tables are the same, only the couplings are complex. At the end H = 1 + 2 x D, x = z/2w, is obtained on the ray directly from the flow, without continuation of data.
//! The same as proj.rs, but C = n/m is a point of the complex projective line: a pole of C crossing the ray is in no way special. The phase winding of H along the ray gives the number of zeros between the ray and the axis x > 0.
use crate::{asym, engine::{cx::*, *}, flow::*, num::PI, proj::Maps, tables::{C, dphi, phi}};
use std::io::Write;

const O: C = C(0., 0.); const ONE: C = C(1., 0.);
const FC: f64 = 576. * PI * PI; const FD: f64 = 960. * PI * PI; const FW: f64 = 96. * PI * PI; const FU: f64 = 128. * PI * PI;
fn ab(z: C) -> f64 { z.0.hypot(z.1) }
fn div(a: C, b: C) -> C { a * b.inv() }
fn csin(z: C) -> (C, C) { let (s, c) = z.0.sin_cos(); let (h, g) = (z.1.sinh(), z.1.cosh()); (C(s * g, c * h), C(c * g, -s * h)) }
fn re2(f: impl Fn(&[f64]) -> Vec<f64>, v: &[C]) -> Vec<C> { let (a, b) = (f(&v.iter().map(|z| z.0).collect::<Vec<_>>()), f(&v.iter().map(|z| z.1).collect::<Vec<_>>())); a.iter().zip(b).map(|(x, y)| C(*x, y)).collect() }
fn ap(r: &[(usize, f64)], f: &[C]) -> C { r.iter().fold(O, |a, (i, w)| a + f[*i].k(*w)) }
fn solve(a: &mut [Vec<C>], b: &mut [C]) { let n = b.len(); for k in 0..n {
    let p = (k..n).max_by(|&i, &j| ab(a[i][k]).total_cmp(&ab(a[j][k]))).unwrap(); a.swap(k, p); b.swap(k, p); let d = a[k][k].inv();
    for i in k + 1..n { let f = a[i][k] * d; for j in k..n { a[i][j] = a[i][j] - f * a[k][j]; } b[i] = b[i] - f * b[k]; } }
    for k in (0..n).rev() { for j in k + 1..n { b[k] = b[k] - a[k][j] * b[j]; } b[k] = b[k] * a[k][k].inv(); } }
/// asym::split at complex couplings.
fn split(reg: &[f64], b: f64, u: C, w: C, c: &[C], d: &[C]) -> (C, Vec<C>) {
    let a = reg[0]; let m = asym::scalar_mode(b); let md = [([-1., 1., 1.], 5., d, 1 + NB), (m, asym::weight(b), c, 1)];
    let (n, top) = (1000, 6.); let h = top / n as f64; let (mut s, mut al) = (O, vec![O; 1 + 2 * NB]); let g = 20. / 9. / (16. * PI * PI);
    for i in 0..=n { let z = h * i as f64; let q = g * h / 3. * z * if i == 0 || i == n { 1. } else if i % 2 == 1 { 4. } else { 2. };
        let e = a * (-z * z).exp(); let (p, pp) = (z + e, 1. - 2. * z * e); let (fz, dz, fp, dp) = (phi(z), dphi(z), phi(p), dphi(p));
        for (m, o, f, at) in &md { let v = |x: &[f64; NB]| (0..NB).fold(O, |s, i| s + f[i].k(x[i])); let (vz, gz, vp, gp) = (v(&fz), v(&dz), v(&fp), v(&dp));
            let k = u.k(m[0]) + w.k(m[1] * p) + vp.k(m[2] * p * p); let q = (k * k).inv().k(q * o);
            let r = w.k(m[1] * (p - z)) + (vp.k(p * p) - vz.k(z * z)).k(m[2]); let rp = w.k(m[1] * (pp - 1.)) + ((vp.k(2. * p) + gp.k(p * p)).k(pp) - vz.k(2. * z) - gz.k(z * z)).k(m[2]);
            s = s + q * (r.k(4.) - rp.k(2. * z)); al[0] = al[0] + q.k(m[1] * (p - z)); for i in 0..NB { al[at + i] = al[at + i] + q.k(m[2] * (fp[i] * p * p - fz[i] * z * z)); } } }
    (s, al)
}
#[derive(Clone)]
struct St { w: C, n: Vec<C>, m: Vec<C>, d: Vec<C> }
struct Rate { w: C, l: Vec<C>, e: Vec<C>, q: Vec<C>, d: Vec<C>, u: C, uu: C, a: C }
struct Path { name: String, dl: f64, t: f64, x: St, hist: Vec<(f64, C)>, mode: Vec<[f64; 4]>, end: Option<String> }
#[derive(Clone, Copy)]
pub struct Par { m: f64, s: f64, rest: f64, gap: f64 }
fn slow(h: &[(f64, C)], mode: &[[f64; 4]], t: f64, dl: f64, gap: f64) -> C {
    if gap <= 0. { return O; }
    let n = h.len(); let j = if n > 1 { (gap / (h[n - 1].0 - h[n - 2].0) - 1e-9).ceil() as usize } else { 1 };
    if n < 2 * j + 1 { let t = C(t, dl); return mode.iter().map(|[a, b, p, q]| { let (s, c) = csin(t.k(*q)); (t.k(*p).exp() * (c.k(*a) - s.k(*b))).k(-0.25) }).fold(O, |a, b| a + b); }
    let [(t0, a), (t1, b), (t2, c)] = [h[n - 1 - 2 * j], h[n - 1 - j], h[n - 1]]; let (d1, d2) = ((b - a).k(1. / (t1 - t0)), (c - b).k(1. / (t2 - t1))); let q = (d2 - d1).k(1. / (t2 - t0));
    (d2 + q.k(2. * t - t1 - t2)).k(0.25) + q.k(0.125)
}
/// hold: C up to the first |C| = m, then a constant with the same phase.
fn caps(x: &St, m: f64) -> (Vec<C>, Vec<f64>) {
    let big = |i: usize| ab(x.n[i]) >= m * ab(x.m[i]); let i = (0..x.n.len()).find(|&i| big(i)).unwrap_or(x.n.len());
    let v = if i < x.n.len() { let q = x.n[i] * C(x.m[i].0, -x.m[i].1); q.k(m / ab(q)) } else { O }; (0..x.n.len()).map(|j| if j < i { (div(x.n[j], x.m[j]), 1.) } else { (v, 0.) }).unzip()
}
fn lift(w: C, z: f64) -> C { w.k(z / (3. * (z * z + 4.))) }
fn rates(k: &Const, en: &Engine, m: &Maps, mat: &[f64], q: Par, xs: &[St], us: &[C], u0: &[C]) -> Vec<Option<Rate>> {
    let n = xs.len(); let (reg, b) = (k.g("REG"), k.g("B")[0]); let zero = vec![0.; mat.len()];
    struct P { dc: Vec<f64>, kc: Vec<C>, kd: Vec<C>, gd: Vec<C>, cn: Vec<C>, cgc: Vec<C> }
    let pre: Vec<P> = xs.iter().map(|x| { let (ce, dc) = caps(x, q.m); let kc = re2(|v| m.coef(v), &ce); let cn = m.ph.iter().map(|p| (0..NB).fold(O, |s, i| s + kc[i].k(p[i]))).collect(); let gc = re2(|v| k.grad(v), &ce); let gdd = re2(|v| k.grad(v), &x.d);
        P { cgc: re2(|v| m.cdot(v), &gc), gd: re2(|v| m.cdot(v), &gdd), kd: re2(|v| m.coef(v), &x.d), kc, dc, cn } }).collect();
    let mut u = u0.to_vec(); let mut last = vec![None::<(C, C)>; n]; let mut out: Vec<Option<Rate>> = (0..n).map(|_| None).collect(); let mut live: Vec<usize> = (0..n).collect();
    for it in 1..=15 {
        let cs: Vec<Zc> = live.iter().map(|&i| { let mut v = vec![u[i], xs[i].w]; v.extend(&pre[i].kc); v.extend(&pre[i].kd); Zc::new(&v) }).collect(); let o = en.ceval(&cs);
        let r: Vec<Option<Rate>> = std::thread::scope(|sc| { let h: Vec<_> = o.iter().zip(&live).map(|(o, &i)| { let (p, x, u, zero) = (&pre[i], &xs[i], u[i], &zero); sc.spawn(move || {
            if !o[0].ok { return None; }
            let (lr, li) = (linear(k, &o[0], mat), linear(k, &o[1], zero)); let (a0, al) = split(reg, b, u, x.w, &p.kc, &p.kd);
            let l1: Vec<C> = k.zg.iter().zip(&x.d).map(|(&z, d)| (d.k(z * z) + x.w.k(z) - u).inv().k(z * z + q.s * z)).collect();
            let n1: Vec<C> = m.zn.iter().zip(&m.at).zip(&p.cn).map(|((&z, r), c)| { let c = *c + lift(x.w, z); (ap(r, &x.d).k(z * z) + x.w.k(z) - u).inv().k(z * z + q.s * z) * c * c }).collect();
            let e1: Vec<C> = k.zg.iter().map(|&z| lift(x.w, z)).collect(); let dm: Vec<f64> = k.zg.iter().map(|z| 1. / (1. + (z / q.rest).powi(4))).collect();
            let hard: Vec<C> = (0..NZ).map(|i| if p.dc[i] == 0. { O } else { let c = div(x.n[i], x.m[i]) + e1[i]; ap(&m.ext[i], &n1).k(dm[i]) - l1[i] * c * c }).collect();
            let mut y1 = vec![x.w.k(-2.)]; y1.extend(&p.cgc); y1.extend(&p.gd); let mut y2 = vec![O; NY]; y2[1..1 + NB].copy_from_slice(&re2(|v| m.cdot(v), &hard));
            let mut tt = vec![vec![O; NS + 1]; NY]; tt[0][2 * NP] = C(-1. / FW, 0.); for j in 0..NY { tt[j][NS] = y2[j]; }
            for j in 0..NB { for (i, r) in m.ext.iter().enumerate() { let f = m.dot[j][i]; if f != 0. { for (c, w) in r { tt[1 + j][*c].0 -= f * w * p.dc[i] * dm[i] / FC; tt[1 + NB + j][NP + *c].0 += f * w / FD; } } } }
            let row = |a: usize, j: usize| if a < NS { C(lr.b[a][j], li.b[a][j]) } else { al[j] };
            let mut g: Vec<Vec<C>> = (0..=NS).map(|a| (0..=NS).map(|c| C((a == c) as u8 as f64, 0.) - (0..NY).fold(O, |s, j| s + row(a, j) * tt[j][c])).collect()).collect();
            let mut s: Vec<C> = (0..=NS).map(|a| (0..NY).fold(if a < NS { C(lr.s[a], li.s[a]) } else { a0 }, |s, j| s + row(a, j) * y1[j])).collect(); solve(&mut g, &mut s);
            let a = s.pop().unwrap(); let qn: Vec<C> = (0..NP).map(|i| s[i].k(1. / FC) - a * n1[i]).collect();
            Some(Rate { w: x.w.k(2.) + s[2 * NP].k(1. / FW), l: l1.iter().map(|x| a * *x).collect(), e: e1, q: m.ext.iter().zip(&dm).map(|(r, d)| ap(r, &qn).k(*d)).collect(), d: m.ext.iter().map(|r| ap(r, &s[NP..2 * NP]).k(-1. / FD)).collect(), u, uu: s[2 * NP + 1].k(1. / FU), a })
        }) }).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() });
        let mut next = vec![];
        for (r, &i) in r.into_iter().zip(&live) { let Some(r) = r else { continue; }; let g = r.uu + us[i] - u[i]; if !ab(g).is_finite() || ab(g) > 1e3 { continue; }
            if ab(g) > 1e-6 * (1. + ab(u[i])) && it < 15 { let du = match last[i] { Some((u1, g1)) if ab(g - g1) > 1e-12 => div(g * (u[i] - u1), g1 - g), _ => g }; last[i] = Some((u[i], g)); u[i] = u[i] + if ab(du) < 0.3 + 0.5 * ab(u[i]) { du } else { g.k((0.1 / ab(g)).min(1.)) }; next.push(i); continue; }
            if ab(g) < 1e-3 * (1. + ab(u[i])) { out[i] = Some(r); } }
        live = next; if live.is_empty() { break; }
    }
    out
}
/// C' = L (C + e)^2 + q on segment h for (n : m): n' = L e n + (L e^2 + q) m, m' = -L n - L e m. L, e, q - parabola through three values.
fn turn(mut v: [C; 2], h: f64, l: [C; 3], e: [C; 3], q: [C; 3]) -> [C; 2] {
    let p = |v: [C; 3], s: f64| v[0].k((1. - s) * (1. - 2. * s)) + v[1].k(4. * s * (1. - s)) + v[2].k(s * (2. * s - 1.));
    let top = l.iter().chain(&q).fold(0f64, |a, b| a.max(ab(*b))); let n = ((top * h / 0.1).ceil() as usize).clamp(1, 5000); let g = 1. / n as f64;
    for i in 0..n { let s = i as f64 * g; let c: [(C, C, C); 3] = std::array::from_fn(|j| { let s = s + g / 2. * j as f64; (p(l, s), p(e, s), p(q, s)) });
        let f = |j: usize, v: [C; 2]| { let (l, e, q) = c[j]; let le = l * e; [(le * v[0] + (le * e + q) * v[1]).k(h * g), (l * v[0] + le * v[1]).k(-h * g)] }; let ad = |a: [C; 2], b: [C; 2], w: f64| [a[0] + b[0].k(w), a[1] + b[1].k(w)];
        let k1 = f(0, v); let k2 = f(1, ad(v, k1, 0.5)); let k3 = f(1, ad(v, k2, 0.5)); let k4 = f(2, ad(v, k3, 1.)); v = ad(ad(ad(ad(v, k1, 1. / 6.), k2, 1. / 3.), k3, 1. / 3.), k4, 1. / 6.); let r = 1. / ab(v[0]).hypot(ab(v[1])); v = [v[0].k(r), v[1].k(r)]; }
    v
}
fn mix(k: &Const, x: &St, n: usize, h: f64, r: [&Rate; 3], sh: [usize; 3], v: [f64; 3]) -> St {
    let f = |g: &[C], n: usize| re2(|v| k.shift(v, n), g); let mut o = St { w: x.w, n: f(&x.n, n), m: f(&x.m, n), d: f(&x.d, n) };
    for i in 0..3 { if v[i] != 0. { o.w = o.w + r[i].w.k(h * v[i]); for (a, b) in o.d.iter_mut().zip(f(&r[i].d, sh[i])) { *a = *a + b.k(h * v[i]); } } }
    let [l, e, q]: [[Vec<C>; 3]; 3] = [std::array::from_fn(|i| f(&r[i].l, sh[i])), std::array::from_fn(|i| f(&r[i].e, sh[i])), std::array::from_fn(|i| f(&r[i].q, sh[i]))];
    for j in 0..NZ { let v = turn([o.n[j], o.m[j]], h, std::array::from_fn(|i| l[i][j]), std::array::from_fn(|i| e[i][j]), std::array::from_fn(|i| q[i][j])); o.n[j] = v[0]; o.m[j] = v[1]; }
    o
}
fn mean(a: &Rate, b: &Rate) -> Rate { let v = |x: &[C], y: &[C]| x.iter().zip(y).map(|(x, y)| (*x + *y).k(0.5)).collect(); Rate { w: (a.w + b.w).k(0.5), l: v(&a.l, &b.l), e: v(&a.e, &b.e), q: v(&a.q, &b.q), d: v(&a.d, &b.d), u: a.u, uu: a.uu, a: a.a } }
fn step(k: &Const, e: &Engine, m: &Maps, mat: &[f64], q: Par, ps: &mut Vec<Path>, mut on: impl FnMut(&mut Path, &Rate)) {
    let h = 2. * k.dl;
    let go = |xs: Vec<St>, dt: f64, ps: &mut Vec<Path>| -> Vec<Option<Rate>> {
        let us: Vec<C> = ps.iter().map(|p| slow(&p.hist, &p.mode, p.t + dt, p.dl, q.gap)).collect();
        let u0: Vec<C> = ps.iter().zip(&us).map(|(p, s)| { let q = p.hist.len(); *s + match q { 0 => C(-0.18, 0.), 1 => p.hist[0].1, _ => { let (a, b) = (p.hist[q - 2], p.hist[q - 1]); b.1 + (b.1 - a.1).k((p.t + dt - b.0) / (b.0 - a.0)) } } }).collect();
        let r = rates(k, e, m, mat, q, &xs, &us, &u0); for (p, r) in ps.iter_mut().zip(&r) { if r.is_none() && p.end.is_none() { p.end = Some("rates not found".into()); } } r };
    let k1 = go(ps.iter().map(|p| p.x.clone()).collect(), 0., ps); for (p, r) in ps.iter_mut().zip(&k1) { if let Some(r) = r { p.hist.push((p.t, r.uu)); on(p, r); } }
    let f = |ps: &[Path], a: &[Option<Rate>], n0: usize, n1: usize, h: f64| -> Vec<St> { ps.iter().zip(a).map(|(p, r)| match r { Some(r) => mix(k, &p.x, n0, h, [r; 3], [n1; 3], [0., 1., 0.]), None => p.x.clone() }).collect() };
    let x = f(ps, &k1, 2, 2, h / 2.); let k2 = go(x, h / 2., ps); let x = f(ps, &k2, 2, 0, h / 2.); let k3 = go(x, h / 2., ps); let x = f(ps, &k3, 4, 2, h); let k4 = go(x, h, ps);
    for (i, p) in ps.iter_mut().enumerate() { if let (Some(a), Some(b), Some(c), Some(d)) = (&k1[i], &k2[i], &k3[i], &k4[i]) { p.x = mix(k, &p.x, 4, h, [a, &mean(b, c), d], [4, 2, 0], [1. / 6., 2. / 3., 1. / 6.]); p.t += h; } }
}
/// back - how much earlier to start the same trajectory (the deviation from the point is smaller).
fn start(k: &Const, lab: &str, ang: f64, r: f64, dl: f64, back: f64) -> Path {
    let y0 = k.g(&format!("FP_{lab}")); let g0 = k.g(&format!("GROW_{lab}_0")); let g1 = k.m.get(&format!("GROW_{lab}_1")); let (sn, cs) = ang.to_radians().sin_cos();
    let md: Vec<(&[f64], f64, f64)> = if g0[1] != 0. { vec![(g0, r * cs, r * sn)] } else { vec![(g0, r * cs, 0.), (g1.expect("second mode"), r * sn, 0.)] };
    let t = C(-back, dl); let mut y: Vec<C> = y0.iter().map(|x| C(*x, 0.)).collect(); let mut mode = vec![];
    for (g, a, b) in &md { let (s, c) = csin(t.k(g[1])); let e = t.k(g[0]).exp(); let (p, q) = (e * (c.k(*a) - s.k(*b)), e * (s.k(*a) + c.k(*b))); for i in 0..20 { y[i] = y[i] + p.k(g[2 + i]) - q.k(g[22 + i]); }
        let (x, z) = (a * g[0] - b * g[1], a * g[1] + b * g[0]); mode.push([-(x * g[2] - z * g[22]), -(x * g[22] + z * g[2]), g[0], g[1]]); }
    let f = |c: &[C], q: bool| -> Vec<C> { k.zg.iter().map(|&z| phi(z.min(150.)).iter().zip(c).fold(O, |a, (p, c)| a + c.k(*p)).k(if q && z > 150. { (150. / z).sqrt() } else { 1. })).collect() };
    Path { name: format!("{ang}:{dl}"), dl, t: -back, x: St { w: y[1], n: f(&y[2..11], true), m: vec![ONE; NZ], d: f(&y[11..20], false) }, hist: vec![], mode, end: None }
}
/// H = 1 + 2xD on the ray: |x|, phase winding from small |x|, |H|.
fn phase(k: &Const, x: &St) -> Vec<(f64, f64, f64)> { let mut p = ONE; let mut s = 0.; (1..NZ).map(|i| { let q = div(C(k.zg[i], 0.), x.w); let h = ONE + q * x.d[i]; let r = div(h, p); s += r.1.atan2(r.0); p = h; (ab(q) / 2., s, ab(h)) }).collect() }
/// Phase winding of the loop denominator D z^2 + w z - u from z = 0 to z = 8 (0 without crossing, +-2 pi after it) and its smallest value.
fn loops(k: &Const, x: &St, u: C) -> (f64, f64) { let mut p = O - u; let (mut s, mut m) = (0., ab(u)); for (i, &z) in k.zg.iter().enumerate().skip(1).filter(|v| *v.1 < 8.) { let h = x.d[i].k(z * z) + x.w.k(z) - u; let r = div(h, p); s += r.1.atan2(r.0); p = h; m = f64::min(m, ab(h)); } (s, m) }
/// Zero of H near the ray: polynomial of degree 6 in ln x through 13 grid nodes around the smallest |H|, Newton method. Answer: |x|, arg x, offset from the ray.
fn zero(k: &Const, x: &St, near: Option<f64>) -> Option<(f64, f64, f64)> {
    let ph = phase(k, x); let pick = |i: &usize| match near { Some(v) => (ph[*i].0 / v).ln().abs(), None => ph[*i].2 };
    let c = (0..ph.len()).filter(|i| ph[*i].0 > 1. && ph[*i].0 < 1e3 && k.zg[i + 1] > 1e-3).min_by(|a, b| pick(a).total_cmp(&pick(b)))? + 1; if c < 7 || c + 7 >= NZ { return None; }
    let l: Vec<f64> = (c - 6..=c + 6).map(|i| (k.zg[i] / k.zg[c]).ln()).collect(); let sc = l[12].max(-l[0]); let h: Vec<C> = (c - 6..=c + 6).map(|i| ONE + div(C(k.zg[i], 0.), x.w) * x.d[i]).collect();
    let n = 7; let mut a = vec![vec![O; n]; n]; let mut b = vec![O; n]; for (l, h) in l.iter().zip(&h) { let v: Vec<f64> = (0..n).map(|j| (l / sc).powi(j as i32)).collect(); for i in 0..n { for j in 0..n { a[i][j].0 += v[i] * v[j]; } b[i] = b[i] + h.k(v[i]); } } solve(&mut a, &mut b);
    let mut y = O; for _ in 0..40 { let (mut f, mut g) = (O, O); for j in (0..n).rev() { g = g * y + f; f = f * y + b[j]; } let d = div(f, g); y = y - d; if !(ab(y) < 3.) { return None; } if ab(d) < 1e-12 { let x0 = div(C(k.zg[c], 0.), x.w).k(0.5) * y.k(sc).exp(); return Some((ab(x0), x0.1.atan2(x0.0), y.1 * sc)); } } None
}
/// ray <const> --raw .. --mat p0 --ang 210,285 --delta 0,.3,.. [--cap 1.5] [--rest 3] [--sub 1.8] [--t 9] [--wmax 15] [--out f]
pub fn ray(k: &Const, e: &Engine, a: &[String], opt: fn(&[String], &str, &str) -> String) {
    let f = |n: &str, d: &str| opt(a, n, d).parse::<f64>().unwrap(); let lab = opt(a, "--mat", "p0"); let q = Par { m: f("--cap", "1.5"), s: f("--sub", "1.8"), rest: f("--rest", "3"), gap: f("--gap", ".12") }; let (tm, wm, back) = (f("--t", "9"), f("--wmax", "15"), f("--back", "0"));
    let (m, mat) = (Maps::new(k), k.g(&format!("MAT_{lab}")).to_vec()); let list = |n: &str, d: &str| -> Vec<f64> { opt(a, n, d).split(',').map(|x| x.parse().unwrap()).collect() };
    let mut ps: Vec<Path> = list("--ang", "210").iter().flat_map(|g| list("--delta", "0").iter().map(|d| start(k, &lab, *g, f("--r", ".003"), *d, back)).collect::<Vec<_>>()).collect();
    let mut o = std::io::BufWriter::new(std::fs::File::create(opt(a, "--out", "ray.tsv")).unwrap()); writeln!(o, "# name delta t Re/Im w, then by nodes: |x| Re/Im D Re/Im n Re/Im m").unwrap(); let mut i = 0; let ev = f("--every", "6") as usize;
    while !ps.is_empty() && ps[0].t < tm {
        step(k, e, &m, &mat, q, &mut ps, |p, r| {
            if ab(p.x.w) > wm { p.end = Some("GR".into()); }
            if i % ev == 0 || p.end.is_some() { let g = |z: C| format!("{:+.4}{:+.4}i", z.0, z.1); let wk = C(-2. * p.t, -2. * p.dl).exp() * p.x.w; let h = phase(k, &p.x); let j = h.iter().position(|v| v.0 > 1e4).unwrap_or(h.len() - 1); let lo = h[..=j].iter().fold((0., 9e9), |a, v| if v.2 < a.1 { (v.0, v.2) } else { a }); let c = (0..NZ).map(|i| ab(x_c(&p.x, i))).fold(0., f64::max); let zc = (0..NZ).max_by(|a, b| ab(x_c(&p.x, *a)).total_cmp(&ab(x_c(&p.x, *b)))).unwrap(); let lp = loops(k, &p.x, r.u); let z0 = if p.x.w.0.hypot(p.x.w.1) > 1. { zero(k, &p.x, None) } else { None }.map_or(String::new(), |z| format!(", zero of H: |x| = {:.2}, arg {:+.3} (from the ray {:+.3})", z.0, z.1, z.2));
                println!("{} t = {:.2}: u {} w {} C(0) {} D(0) {} A {}; arg wk^2 {:+.4}, max |C| {c:.1e} at z = {:.1}; min |H| {:.3} at |x| = {:.1}, phase of H at |x| = 1e4: {:+.3}; loops: phase {:+.2}, min {:.3}{z0}{}", p.name, p.t, g(r.u), g(p.x.w), g(div(p.x.n[0], p.x.m[0])), g(p.x.d[0]), g(r.a), wk.1.atan2(wk.0), k.zg[zc], lo.1, lo.0, h[j].1, lp.0, lp.1, p.end.as_ref().map_or(String::new(), |e| format!("  END {e}"))); }
            if p.end.is_some() { write!(o, "{} {} {:.5} {:e} {:e}", p.name.split(':').next().unwrap(), p.dl, p.t, p.x.w.0, p.x.w.1).unwrap(); for i in 1..NZ { let x = &p.x; write!(o, " {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e} {:.6e}", k.zg[i] / 2. / ab(x.w), x.d[i].0, x.d[i].1, x.n[i].0, x.n[i].1, x.m[i].0, x.m[i].1).unwrap(); } writeln!(o).unwrap(); }
        }); i += 1; o.flush().unwrap();
        for p in ps.iter().filter(|p| p.end.as_deref() == Some("rates not found")) { println!("{} END rates not found: t = {:.2} w {:+.4}{:+.4}i", p.name, p.t, p.x.w.0, p.x.w.1); } ps.retain(|p| p.end.is_none());
    }
}
fn x_c(x: &St, i: usize) -> C { div(x.n[i], x.m[i]) }
#[cfg(test)]
mod tests {
    use super::*;
    /// C' = L (C + e)^2 with complex L, e: exact solution, including after passing near a pole.
    #[test]
    fn complex_turn() { let (l, e, c0) = (C(2., 0.3), C(0.3, -0.1), C(0.5, 0.05)); for t in [0.3, 0.6, 2.] { let v = turn([c0, ONE], t, [l; 3], [e; 3], [O; 3]); let x = ((c0 + e).inv() - l.k(t)).inv() - e; let c = div(v[0], v[1]); assert!(ab(c - x) < 1e-5 * (1. + ab(x) * ab(x)), "{t} {c:?} {x:?}"); } }
    /// Zero of H = 1 + 2 x D off the ray: D = -(1 - x/x0) (1 - x/y0) ... chosen so that the zero is known.
    #[test]
    fn off_ray_zero() { let zg: Vec<f64> = (0..NZ).map(|i| if i == 0 { 0. } else { 1e-3 * (0.05 * i as f64).exp() }).collect(); let mut k = Const::blank(); k.zg = zg; let x0 = C(16. * 0.64f64.cos(), -16. * 0.64f64.sin()); let w = C(0.5f64.cos(), 0.5f64.sin());
        let d: Vec<C> = k.zg.iter().map(|&z| { if z == 0. { return O; } let x = div(C(z, 0.), w).k(0.5); div(O - ONE, x0).k(0.5) * div(ONE + x0.k(0.1), ONE + x.k(0.1)) }).collect(); let s = St { w, n: vec![O; NZ], m: vec![ONE; NZ], d };
        let h = |x: C| ONE + x.k(2.) * div(O - ONE, x0).k(0.5) * div(ONE + x0.k(0.1), ONE + x.k(0.1)); assert!(ab(h(x0)) < 1e-12); let z = zero(&k, &s, None).unwrap(); assert!((z.0 - 16.).abs() < 1e-3 && (z.1 + 0.64).abs() < 1e-4, "{z:?}"); }
    /// At real couplings A coincides with asym::split.
    #[cfg(not(feature = "nodal"))]
    #[test]
    fn real_split() { let c = [0.3, 0.1, -0.1, 0.05, 0.02, 0.1, 0., 0.03, 0.]; let d = [0.02, 0.01, 0., -0.01, 0.005, 0., 0.01, 0., 0.]; let z = |v: &[f64]| -> Vec<C> { v.iter().map(|x| C(*x, 0.)).collect() };
        let (a, b) = asym::split(&[2., 2.], -999., -0.17, 0.1, &c, &d); let (p, q) = split(&[2., 2.], -999., C(-0.17, 0.), C(0.1, 0.), &z(&c), &z(&d)); assert!((a - p.0).abs() < 1e-12 && p.1 == 0.); for (x, y) in b.iter().zip(q) { assert!((x - y.0).abs() < 1e-12); } }
}
