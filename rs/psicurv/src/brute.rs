//! Independent check of direct: explicit vertices and numbers, without series in the external momentum.
use crate::{flow::*, form::*, point::*, wave::*};

type C = [f64; 4];
fn d(a: &C, b: &C) -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() }
/// Vector part abc.
fn tri(a: &C, b: &C, c: &C) -> C { let (x, y, z) = (d(b, c), d(a, c), d(a, b)); std::array::from_fn(|i| a[i] * x - b[i] * y + c[i] * z) }
/// Own direct calculation of dZ at small finite l: explicit vertices from D f(-D^2), everything by numbers (without series). The r2 variation in the tail is not taken, as in direct.
fn brute(p: &Point, r1: &dyn Fn(f64) -> f64, r2: &dyn Fn(f64) -> f64, l: f64) -> f64 {
    let mut o = 0.; let nt = 16; let h = 1e-4; let ext: C = [l, 0., 0., 0.];
    for (z, w) in line(5) { let q = p.raw(z); let s = z.sqrt(); let w = w * z * G;
        for (n, ww) in angles(nt, 1) { let u: C = n; let qv: C = u.map(|x| x * s); let k: C = std::array::from_fn(|i| ext[i] + qv[i]); let kk = d(&k, &k); let psi = p.psi(1., kk);
            // modes: we take the tensors explicitly through projectors, sums over 5 TT and one scalar mode
            let modes = tens(&u); for (m, h2) in modes.iter().enumerate() { let br = (m == 5) as usize; let ga = |e: f64| 1. / (q.kin[br].j[0][0] + q.rho[br].j[0][0] + e * q.rho[br].j[1][0]); let gps = |e: f64| psi.j[0][0] + e * psi.j[1][0];
                let mv = |t: &[[f64; 4]; 4], v: &C| -> C { std::array::from_fn(|i| d(&t[i], v)) };
                let mid: C = std::array::from_fn(|i| 0.5 * (ext[i] + k[i])); let v = mv(h2, &mid).map(|x| -0.5 * x); // delta D / i
                let hq = mv(h2, &qv); let r_1 = -d(&qv, &hq); // R of first order
                // Ricci of first order on the flat background and S
                let ric: [[f64; 4]; 4] = std::array::from_fn(|a| std::array::from_fn(|b| 0.5 * (-qv[a] * hq[b] - qv[b] * hq[a] + z * h2[a][b]))); let s_1: [[f64; 4]; 4] = std::array::from_fn(|a| std::array::from_fn(|b| ric[a][b] - if a == b { r_1 / 4. } else { 0. }));
                let sv = mv(&s_1, &mid); let (ll, dz) = (l * l, kk - l * l); let (ra, rb, sa, sb) = (r1(ll), r1(kk), r2(ll), r2(kk)); let rd = (rb - ra) / dz;
                // first-order vertex (both sides are the same)
                let vx: C = std::array::from_fn(|i| v[i] + 0.5 * r_1 * (ra * ext[i] + rb * k[i]) + 0.5 * (sa + sb) * sv[i]);
                // tails: ½ E_ab for h^2/8, R of second order, S of second order
                let hh: C = mv(h2, &mv(h2, &ext)); let q2 = if br == 0 { -0.25 * z } else { 0.125 * z }; let s2 = mv(&s_1, &mv(h2, &ext)); 
                // S^{ab} e e: the vierbein S of second order is zero on average, -½ S1 h remains
                let mut tad: C = std::array::from_fn(|i| hh[i] / 8. + q2 * ra * ext[i] - 0.5 * sa * s2[i]);
                // ½{R1, delta(D r1(-D^2))}: delta N = dD r(l^2) + (k^2 dD - Xk dD Xl) r[..], (i)^2 = -1 gives + k v l
                let t3 = tri(&k, &v, &ext); for i in 0..4 { tad[i] += r_1 * (v[i] * ra + (kk * v[i] + t3[i]) * rd); }
                let ex = tri(&vx, &k, &vx); let val = |e: f64| ga(e) * tad[0] - ga(e) * gps(e) * ex[0]; o += w * ww * (val(h) - val(-h)) / (2. * h) / l; } } }
    o
}
fn tens(u: &C) -> Vec<[[f64; 4]; 4]> { let m = modes_at(&u.map(crate::num::N::r)); m.iter().map(|m| std::array::from_fn(|i| std::array::from_fn(|j| m[i][j].v[0][0]))).collect() }
#[test]
fn direct_slope() {
    let p = crate::checks::toy(); for (a, b) in [(vec![0., 1.], vec![0.]), (vec![0.1, -0.5, 0.8], vec![0.])] { let f = [Form(a), Form(b)]; let c = direct(&p, &f, &|_| 1., 8); let g = |l: f64| brute(&p, &|z| f[0].at(z), &|z| f[1].at(z), l); let lim = (4. * g(0.05) - g(0.1)) / 3.; println!("{} {lim}", c[0]); assert!((c[0] - lim).abs() < 1e-5, "{} {lim}", c[0]); }
}
