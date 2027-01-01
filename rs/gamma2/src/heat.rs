//! Matter loop with regulator: W_k = c Tr ln P(D), P(y) = y + a e^(-y^2), D - the full Laplacian of the field, units of k = 1. Instead of F_j(D) stand G_j: G_0 = -f, G_(j+1) = -G_j'.
//! Form ln: f = ln P, at y > TOP it is the old logarithm with the same discarded pole. Form rate: f = d(ln P_k)/dt at constant momentum, t = -ln k; there is no pole.
use crate::{diag::*, geo::*, kernel::*, num::*, quick::*, spin::*, tri::*, vert::{chains, Plan}};
const TOP: f64 = 6.;
const H: usize = 128;
/// Values of G_2, G_1, G_0, G_-1, G_-2, G_-3 by expansion from the nearest node.
pub struct Fk { pub a: f64, pub pole: f64, t: Vec<[f64; 12]> }
/// F_j of the logarithm at j = 2 .. -3.
fn tail(y: f64) -> [f64; 6] { let l = y.ln(); [1. / (y * y), 1. / y, -l, y * (l - 1.), 0.5 * y * y * (1.5 - l), y * y * y / 6. * (l - 11. / 6.)] }
impl Fk {
    pub fn new(a: f64, rate: bool) -> Fk { Fk::kind(a, if rate { 1 } else { 0 }) }
    /// 0 - ln P, 1 - rate, 2 - R/P (R = a e^(-y^2)): response to the anomalous dimension, R/P = 1 - y/P.
    pub fn kind(a: f64, kind: u8) -> Fk { let rate = kind > 0;
        let fact: Vec<f64> = (0..12).scan(1., |s, i| { if i > 0 { *s *= i as f64; } Some(*s) }).collect();
        let series = |y: f64| -> [f64; 9] { const N: usize = 11; let mut e = [0.; N]; e[0] = (-y * y).exp(); for n in 0..N - 1 { e[n + 1] = -2. * (y * e[n] + if n > 0 { e[n - 1] } else { 0. }) / (n + 1) as f64; }
            let mut p = e.map(|x| a * x); p[0] += y; p[1] += 1.; let mut l = [0.; N]; l[0] = p[0].ln(); for n in 1..N { let mut s = n as f64 * p[n]; for k in 1..n { s -= k as f64 * l[k] * p[n - k]; } l[n] = s / (n as f64 * p[0]); }
            if kind == 2 { let mut q = [0.; N]; for n in 0..N { let mut s = if n == 0 { y } else if n == 1 { 1. } else { 0. }; for k in 1..=n { s -= p[k] * q[n - k]; } q[n] = s / p[0]; } return std::array::from_fn(|n| ((n == 0) as u8 as f64 - q[n]) * fact[n] * if n % 2 == 0 { -1. } else { 1. }); }
            let f: [f64; 9] = std::array::from_fn(|n| if rate { let d = |n: usize| (n + 1) as f64 * l[n + 1]; 2. * (y * d(n) + if n > 0 { d(n - 1) } else { 0. }) - if n == 0 { 2. } else { 0. } } else { l[n] });
            std::array::from_fn(|n| f[n] * fact[n] * if n % 2 == 0 { -1. } else { 1. }) };
        let n = TOP as usize * H; let mut t = vec![[0.; 12]; n + 1]; let end = tail(TOP);
        // G_j is stored by increasing j from -3 to 8
        for i in (0..=n).rev() { let s = series(i as f64 / H as f64); t[i][3..].copy_from_slice(&s); if i == n { if !rate { for j in 0..3 { t[i][j] = end[5 - j]; } } } else { let h = 1. / H as f64; for j in (0..3).rev() { t[i][j] = (0..9).map(|m| h.powi(m as i32) / fact[m] * t[i + 1][j + m]).sum(); } } }
        Fk { a, pole: if rate { 0. } else { 1. }, t }
    }
    #[inline] pub fn at(&self, y: f64) -> [f64; 6] {
        if y >= TOP { return if self.pole == 0. { [0.; 6] } else { tail(y) }; }
        let i = (y * H as f64).round() as usize; let d = i as f64 / H as f64 - y; let t = &self.t[i]; std::array::from_fn(|q| { let j = 5 - q; let mut s = 0.; for m in (0..=5).rev() { s = t[j + m] + s * d / (m + 1) as f64; } s })
    }
    /// f^(n)(y), n <= 7.
    fn der(&self, y: f64) -> [f64; 8] {
        if y >= TOP { if self.pole == 0. { return [0.; 8]; } let mut o = [0.; 8]; o[0] = y.ln(); let mut x = 1. / y; for n in 1..8 { o[n] = x; x *= -(n as f64) / y; } return o; }
        let i = (y * H as f64).round() as usize; let d = i as f64 / H as f64 - y; let t = &self.t[i]; std::array::from_fn(|n| { let mut s = 0.; for m in (0..=(8 - n).min(5)).rev() { s = t[3 + n + m] + s * d / (m + 1) as f64; } if n % 2 == 0 { -s } else { s } })
    }
}
/// Form factors F1 (Ric Ric) and F2 (R R) of the fields with their derivatives and local terms: [field]([F1, F2] at nodes, u0 at sqrt g, w0 at sqrt g R). Units 1/(16 pi^2).
/// Second order of the nonlocal heat kernel: exp(-s y z) -> f, y = x (1 - x); A0 = int f(y z), A1 = -int y int f(t y z), A2 = int y^2 int (1 - t) f(t y z).
pub struct Forms { z: Vec<f64>, f: Vec<[Vec<[f64; 8]>; 2]>, pub u0: Vec<f64>, pub w0: Vec<f64> }
const Z0: f64 = 0.6; const DZ: f64 = 0.05;
impl Forms {
    pub fn new(fk: &Fk, fs: &[Field], top: f64) -> Forms {
        let n = ((top / Z0 + 1.).ln() / DZ).ceil() as usize + 1; let z: Vec<f64> = (0..=n).map(|i| Z0 * ((i as f64 * DZ).exp() - 1.)).collect(); let g = |j: usize| fk.at(0.)[j];
        let a: Vec<[[f64; 8]; 3]> = z.iter().map(|z| { let q = panels(*z, 12); let mut o = [[0.; 8]; 3]; for (x, x1, w) in &q { let y = x * x1; let d = fk.der(y * z); for n in 0..8 { o[0][n] += w * d[n] * y.powi(n as i32); } for (t, t1, v) in &q { let d = fk.der(t * y * z); let mut p = w * v * y; for n in 0..8 { o[1][n] -= p * d[n]; o[2][n] += p * y * t1 * d[n]; p *= t * y; } } } o }).collect();
        let k = |f: Field| -> ([f64; 3], [f64; 3], f64, f64) { let r = [1. / 32., 1. / 8., -1. / 8.]; match f { Field::Scalar => ([0., 0., 1.], r, 1., 1. / 6.), Field::Weyl => ([0., 0.5, 2.], [2. * r[0] - 1. / 8. + 1. / 16., 2. * r[1] - 0.25 - 1. / 8., 2. * r[2]], 2., -1. / 6.), Field::Vec1 => ([0.5, 2., 4.], [4. * r[0] - 0.25, 4. * r[1] - 1., 4. * r[2]], 4., -1. / 3.) } };
        let f = fs.iter().map(|f| { let (r, s, _, _) = k(*f); let c = f.coef(); [r, s].map(|m| a.iter().map(|a| std::array::from_fn(|n| c * (0..3).map(|i| m[i] * a[i][n]).sum::<f64>())).collect()) }).collect();
        Forms { z, f, u0: fs.iter().map(|f| -f.coef() * k(*f).2 * g(4)).collect(), w0: fs.iter().map(|f| -f.coef() * k(*f).3 * g(3)).collect() }
    }
    /// F1, F2 of field i: derivative of order n.
    #[inline] pub fn at(&self, i: usize, z: f64, n: usize) -> [f64; 2] { let k = (((z / Z0 + 1.).ln() / DZ).round() as usize).min(self.z.len() - 1); let d = z - self.z[k]; std::array::from_fn(|r| { let t = &self.f[i][r][k]; let mut s = 0.; for m in (n..8).rev() { s = t[m] + s * d / (m - n + 1) as f64; } s }) }
    /// Divided difference on 1 - 3 arguments.
    fn dd(&self, i: usize, v: &[f64], q: &[(f64, f64)]) -> [f64; 2] { let near = |a: f64, b: f64| (a - b).abs() < 0.5 * (a.min(b) + 0.3); let sub = |a: [f64; 2], b: [f64; 2], h: f64| [(a[0] - b[0]) / h, (a[1] - b[1]) / h];
        let two = |a: f64, b: f64| if near(a, b) { let mut o = [0.; 2]; for (t, w) in q { let f = self.at(i, a + (b - a) * t, 1); o[0] += w * f[0]; o[1] += w * f[1]; } o } else { sub(self.at(i, a, 0), self.at(i, b, 0), a - b) };
        match v { [a] => self.at(i, *a, 0), [a, b] => two(*a, *b), [a, b, c] => { let mut s = [*a, *b, *c]; s.sort_by(f64::total_cmp); let [a, b, c] = s;
            if near(a, c) { let mut o = [0.; 2]; for (t, w) in q { for (x, v) in q { let f = self.at(i, a + t * (b - a) + t * x * (c - b), 2); let w = w * v * t; o[0] += w * f[0]; o[1] += w * f[1]; } } o } else { sub(two(b, c), two(a, b), c - a) } } _ => unreachable!() } }
    /// Bilinear part and local terms of W_k on ready geometry: by fields; leg momenta g - in units of k.
    pub fn list(&self, g: &Geo, plan: &Plan) -> Vec<Vec<[f64; 2]>> { let q = gl(9, 0., 1.); (0..self.f.len()).map(|i| plan.list.iter().map(|c| self.dd(i, &c.iter().map(|s| dot(&g.k[*s], &g.k[*s])).collect::<Vec<_>>(), &q)).collect()).collect() }
    pub fn sub(&self, g: &Geo, plan: &Plan, dl: &[Vec<[f64; 2]>], full: usize) -> Vec<f64> { let n = plan.list.len(); let (mut rr, mut tt) = (vec![0.; n], vec![0.; n]); chains(g, plan, &mut rr, &mut tt); dl.iter().enumerate().map(|(i, d)| self.u0[i] * g.sg[full] + self.w0[i] * g.sr[full] + (0..n).map(|j| tt[j] * d[j][0] + rr[j] * d[j][1]).sum::<f64>()).collect() }
}
/// Nodes in the parameter on [0, 1] for a loop with the largest squared momentum top: the function changes at x ~ 1/top, further the segments grow threefold; m nodes per segment.
pub fn panels(top: f64, m: usize) -> Vec<(f64, f64, f64)> {
    let mut b = vec![0.]; let mut x = 2.5 / top; while x < 0.35 { b.push(x); x *= 3.; } if top > 2.5 { b.push(0.5); } let mut o = vec![]; if b.len() == 1 { for (x, w) in gl(m + 2, 0., 1.) { o.push((x, 1. - x, w)); } return o; }
    for v in b.windows(2) { for (x, w) in gl(m, v[0], v[1]) { o.push((x, 1. - x, w)); o.push((1. - x, x, w)); } } o
}
/// Everything needed for vertices with a regulator.
pub struct Heat { pub fk: Fk, pub fo: Forms, pub fs: Vec<Field>, p4: Plan, p3: Plan }
impl Heat {
    pub fn new(a: f64, rate: bool, fs: &[Field]) -> Heat { let fk = Fk::new(a, rate); let fo = Forms::new(&fk, fs, 1e5); Heat { fk, fo, fs: fs.into(), p4: Plan::full(15), p3: Plan::full(7) } }
    /// Full loop and subtracted part for channels cs: [field][channel].
    pub fn loops(&self, k: &[R2], cs: &[Combo], prep: &[Prep], nch: usize, nf: usize) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let mut full = vec![0.; nch * self.fs.len()]; let big = (0..k.len()).flat_map(|i| (0..k.len()).map(move |j| (i, j))).map(|(i, j)| { let a = if i == j { k[i] } else { [k[i][0] + k[j][0], k[i][1] + k[j][1]] }; a[0] * a[0] + a[1] * a[1] }).fold(0., f64::max); let q = panels(big, nf); let r = &rules(12).1; for t in all(prep, &self.fs, cs, nch, k) { t.reg(&q, r, &self.fk, &mut full); }
        let top = (1usize << k.len()) - 1; let own; let plan = match k.len() { 4 => &self.p4, 3 => &self.p3, _ => { own = Plan::full(top); &own } }; let dl = self.fo.list(&prep[0].g, plan); let mut w = vec![vec![0.; nch]; self.fs.len()];
        for (c, p) in cs.iter().zip(prep) { for (w, x) in w.iter_mut().zip(self.fo.sub(&p.g, plan, &dl, top)) { w[c.ch] += c.w * x; } } (full.chunks(nch).map(|c| c.to_vec()).collect(), w)
    }
    /// Kernel with four legs at p^2 = z, l^2 = z tau, reduced to units p = 1 (divided by z^2), average over angle.
    pub fn kernel(&self, z: f64, tau: f64, pr: Prec) -> Vec<Ker> { let mut o = vec![Ker::default(); self.fs.len()]; for (t, w) in gl(pr.nx, 0., 0.5 * PI) { let (k, cs, hs) = combos4(tau, t, pr.all); let k: Vec<R2> = k.iter().map(|x| x.map(|x| x * z.sqrt())).collect(); let prep: Vec<Prep> = hs.iter().map(|h| Prep::dense(&k, h)).collect();
        let (f, s) = self.loops(&k, &cs, &prep, NCH, pr.nf); let w = w * 4. / PI * t.sin().powi(2) / (z * z); for (o, (f, s)) in o.iter_mut().zip(f.iter().zip(&s)) { for i in 0..NCH { o.full[i] += w * f[i]; o.w2[i] += w * s[i]; } } } o }
    /// Remainder with three legs in the same units: [field][invariant].
    pub fn cell(&self, z: f64, tau: f64, t: f64, nf: usize) -> Vec<Vec<f64>> { let (k, cs, hs) = combos3(tau, t); let k: Vec<R2> = k.iter().map(|x| x.map(|x| x * z.sqrt())).collect(); let prep: Vec<Prep> = hs.iter().map(|h| Prep::dense(&k, h)).collect(); let (f, s) = self.loops(&k, &cs, &prep, 17, nf); f.iter().zip(&s).map(|(f, s)| f.iter().zip(s).map(|(f, s)| (f - s) / (z * z)).collect()).collect() }
}
#[cfg(test)]
mod tests { use super::*;
    /// R/P: ln P in ln a, that is, the difference of tables of form ln at close a.
    #[test]
    fn response() { let e = 1e-4; let (f, u, v) = (Fk::kind(2., 2), Fk::new(2. * (1. + e), false), Fk::new(2. * (1. - e), false)); for y in [0., 0.4, 1.3, 2.7, 4.] { let (a, b, c) = (f.at(y), u.at(y), v.at(y)); for j in 0..6 { let d = (b[j] - c[j]) / (2. * e); assert!((a[j] - d).abs() < 1e-6 * (1. + d.abs()), "{y} {j} {} {d}", a[j]); } } }
    fn inv(a: f64, b: f64, c: f64, d: f64) -> M4 { let mut m = [0.; 16]; m[0] = a; m[5] = b; m[1] = c; m[4] = c; m[10] = d; m[15] = d; m }
    /// G_j: expansion against direct values and G_(j+1) = -G_j'.
    #[test]
    fn functions() { for a in [1., 2.] { for rate in [false, true] { let t = Fk::new(a, rate); for y in [0., 0.0031, 0.4, 1.234, 3.3, 5.97, 6.5] { let p = |y: f64| y + a * (-y * y).exp(); let f = if rate { 2. * y * (1. - 2. * a * y * (-y * y).exp()) / p(y) - 2. } else { p(y).ln() }; assert!((t.at(y)[2] + f).abs() < 1e-12, "{y}");
        let h = 1e-3; if y > h { let (u, v, w) = (t.at(y + h), t.at(y - h), t.at(y)); for j in 1..6 { assert!(((v[j] - u[j]) / (2. * h) - w[j - 1]).abs() < 2e-4 * (1. + w[j - 1].abs()), "{a} {rate} {y} {j}"); } } } } } }
    /// The two-point function of the loop equals u0 sqrt g + w0 sqrt g R + Ric F1 Ric + R F2 R at all z; checks half-densities, the loop with one vertex and the form factors.
    #[test]
    fn two_point() { for rate in [false, true] { let q = Heat::new(2., rate, &ALL); for z in [0.05f64, 0.7, 4., 30.] { let s = z.sqrt(); let k = [[s, 0.], [-s, 0.]]; for h in [inv(0., 1., 0., -0.5), inv(0., 1., 0., 1.), inv(0.3, 1., -0.7, 0.4)] {
        let (f, w) = q.loops(&k, &[Combo { ch: 0, w: 1., pol: [0; 4] }], &[Prep::dense(&k, &[h, h])], 1, 14); for i in 0..3 { let e = (f[i][0] - w[i][0]).abs(); assert!(e < 1e-6 * (1. + f[i][0].abs()), "{rate} {z} {i} {} {}", f[i][0], w[i][0]); } } } } }
    /// Derivative of u0, w0, F1, F2 in k against the SM + 3 nu_R contribution in the descent (const.txt, MAT_p0: U, F, C and D at z = 0 and at the nodes P2), computed by other code.
    #[test]
    fn descent_matter() { let mix = [-20., 48., 12.]; let p2 = [0., 0.25, 0.4225, 0.64, 1., 1.5625, 2.56, 4., 6.25, 10.24, 17.64, 30.25, 56.25];
        for (a, m) in [(2., [-2.2277600736557199e2, 7.4995990110886055e0, 4e0, 3.963663631058918e0, 3.938360533315949e0, 3.90699204156492e0, 3.85859971032217e0, 3.8008742732246814e0, 3.8104018347645248e0, 4.309465544791474e0, 5.830541784949623e0, 4.818892935199908e0, 1.8466824721073725e0, 5.106371975206079e-1, 3.955082583135561e-2, 2.92e2, 2.866574276463282e2, 2.846638241634273e2, 2.839290248743016e2, 2.865509844009441e2, 2.982480804831645e2, 3.3077937133664193e2, 3.599452839275473e2, 2.7517083866687136e2, 1.0223444792804915e2, 3.38992250823692e1, 1.2424347437117962e1, 4.202718065740032e0]), (1., [-1.3844682864050526e2, 5.272232734257489e0, 4., 3.928012940807658, 3.8787418369329796, 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 292., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.])] {
            let q = Heat::new(a, true, &ALL).fo; let s = |f: &dyn Fn(usize) -> f64| (0..3).map(|i| mix[i] * f(i)).sum::<f64>(); let (u, w) = (s(&|i| q.u0[i]), s(&|i| q.w0[i])); assert!((m[0] + 2. * u).abs() < 1e-9 && (m[1] + 6. * w).abs() < 1e-9);   // u = -(du/dt)/4, action -w R
            for (j, z) in p2.iter().enumerate() { let (f1, f2) = (s(&|i| q.at(i, *z, 0)[0]), s(&|i| q.at(i, *z, 0)[1])); let e = (m[15 + j] + 60. * f1).abs().max((m[2 + j] + 72. * (f2 + f1 / 3.)).abs()); assert!(m[15 + j] == 0. || e < if *z < 20. { 1e-5 } else { 6e-3 }, "{a} {z} {e}"); } } }
    /// Both internal legs are longitudinal: the remainder with four legs is zero.
    #[test]
    fn longitudinal() { let q = Heat::new(1., false, &ALL); for (z, tau) in [(0.3, 0.7), (2., 0.4), (6., 1.9), (40., 0.1)] { let k = q.kernel(z, tau, Prec { nx: 4, nf: 10, slow: false, all: true }); for (k, f) in k.iter().zip(ALL) { println!("{z} {tau} {f:?}: {:?} {:.1e} {:.1e}", [k.full[3], k.full[4]], k.rest(3), k.rest(4)); for i in 3..5 { assert!(k.rest(i).abs() < 1e-6 * (k.full[i].abs() + k.full[1].abs()), "{f:?} {i} {} {}", k.full[i], k.w2[i]); } } } }
    /// k -> 0: vertices with three legs turn into the old ones; with four - up to a constant (F(0) instead of ln of zero momentum) at the structure zero, so the shift under a change of z is compared: ln(z2/z1) zero.
    #[test]
    fn far() { let q = Heat::new(2., false, &ALL); let (tau, t) = (0.8, 1.1); let pr = Prec { nx: 3, nf: 10, slow: false, all: false }; let old = kernel(tau, Prec { nf: 40, ..pr }, &ALL); let c = crate::tri::cell(tau, t, &[0.], 40, &plan(), &crate::w2::W2::new(7), &ALL); let mut prev: Vec<Ker> = vec![]; let mut e = [0f64; 2];
        for z in [300., 3000., 30000.] { let new = q.kernel(z, tau, pr); let d = q.cell(z, tau, t, 10); e = [0.; 2]; for i in 0..3 { if !prev.is_empty() { for j in 0..3 { e[0] = e[0].max((new[i].rest(j) - prev[i].rest(j) - 10f64.ln() * old[i].zero[j]).abs() / (old[i].zero[0].abs() + old[i].rest(1).abs())); } } let m = c.w[i].iter().fold(0f64, |a, x| a.max(x.abs())); for j in 0..17 { e[1] = e[1].max((d[i][j] - c.w[i][j]).abs() / m); } } println!("{z}: {:.2e} {:.2e}", e[0], e[1]); prev = new; } assert!(e[0] < 5e-3 && e[1] < 2e-3); }
}
