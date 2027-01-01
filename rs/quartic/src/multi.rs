//! l(P) for several self-dual vectors without a series in the field. S^a_i - self-dual part of F^a, P_ab = S^a_i S^b_i with eigenvalues rho_1..rho_3; a single rho is Y = F^2/4 of one vector.
//! The energy tensor of self-dual fields is zero, the flat background is suitable. SU(2)_R rotations preserve S and permute all directions of q, so there is no angle.
//! If all three directions are occupied, the scalar mode h changes sign at a finite field (turn), so the solution is sought at rho_3 = 0 without dependence on e3 = rho_1 rho_2 rho_3.
//! l = t f(ln t, E), t = sum rho, E = 4 e2/t^2 from 0 (one vector) to 1 (two equal); f = sum_k c_k(ln t) w^k, w = ln(1 + K t E)/ln(1 + K t): at small t this is E, at large t the rho_2 ~ 1 layer is stretched. Collocation in w. The kernel v computes the general case too.
//! Anti-self-dual part Q = A A^T: L_Q at Q = 0 does not follow from l, closure (L_Q)_aa = 1 + th1 (l_0 - 1) + th2 (l_a - l_0), l_a = dl/d rho_a, l_0 - the same for a vector without field.
//! In order F^4 th1 = (f1 - f4)/(f1 + f4), th2 = (f2 - f3)/(f2 + f3); th1 = th2 = 1 - a function of F^a F^b without F F~, as in ode.
use super::{field::{vertex, M4}, *};
/// Local data: l_t, t l_2, t^2 l_3, t l_tt, t^2 l_t2, t^3 l_t3, t^3 l_22, t^4 l_23, t^5 l_33 (2, 3 - derivatives in e2, e3).
pub type Loc = [f64; 9];
/// Point of the triangle: r_i = rho_i/t.
pub type Dir = [f64; 3];
/// Mode block (h: 5 of spin 2 and scalar; three polarizations for each of the three vectors) at a node, everything multiplied by sqrt|G_i G_j|. H = sum_a k_a (rho_a hh_a + sqrt(rho_a) ha_a + aa_a) - aa + second derivatives.
struct Block { n: usize, hh: [M6; 3], ha: [M6; 3], aa: [V6; 3], /** g_a on its own vector a */ g: [V6; 3], /** for pair (a, b): g_a on vector b */ v: [[V6; 3]; 3], sg: V6, rate: V6, re: V6 }
type V6 = [f64; 6];
type M6 = [V6; 6];
/// w/2, blocks, G z and rate of vectors without field.
struct Site { w: f64, b: Vec<Block>, gz: f64, rate: f64, re: f64 }
pub struct Multi { sites: Vec<Site>, rest: f64, pub eta0: f64, /** eta in the regulator - its own */ pub own: bool, pub th: [f64; 2] }
pub(crate) const PAIR: [(usize, usize, usize); 3] = [(0, 1, 2), (0, 2, 1), (1, 2, 0)];
/// Self-dual fields with Y = 1: e01 + e23 and cyclically.
pub(crate) fn sd(i: usize) -> M4 { let mut f = [[0.; 4]; 4]; let (a, b) = [(2, 3), (3, 1), (1, 2)][i]; for (x, y) in [(0, i + 1), (a, b)] { f[x][y] = 1.; f[y][x] = -1.; } f }
impl Multi {
    /// n - segments in |q|, nv - number of vectors.
    pub fn new(p: &Point, n: usize, nv: f64, own: bool, th: [f64; 2]) -> Multi {
        let n4 = [1., 0., 0., 0.]; let t = [[0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]]; let mut sets: Vec<Vec<usize>> = vec![];
        let sites = grid(n).into_iter().map(|(z, w)| { let l = p.legs(z); let e = p.eta; let v: [_; 3] = std::array::from_fn(|a| vertex(&sd(a), &n4, &t, z.sqrt())); assert!(v.iter().all(|v| v.2.iter().all(|x| x.abs() < 1e-12)));
            let hh = |a: usize, i: usize, j: usize| if i < 6 && j < 6 { v[a].0[i][j] } else { 0. }; let at = |i: usize, a: usize| if i >= 6 + 3 * a && i < 9 + 3 * a { Some(i - 6 - 3 * a) } else { None };
            let ha = |a: usize, i: usize, j: usize| match (i < 6, j < 6) { (true, false) => at(j, a).map_or(0., |k| v[a].1[i][k]), (false, true) => at(i, a).map_or(0., |k| v[a].1[j][k]), _ => 0. }; let ga = |a: usize, b: usize, i: usize| at(i, b).map_or(0., |k| v[a].3[k]); // g_a on vector b
            if sets.is_empty() { let mut id: [usize; 15] = std::array::from_fn(|i| i); for i in 0..15 { for j in 0..15 { if (0..3).any(|a| hh(a, i, j).abs() + ha(a, i, j).abs() > 1e-12 || (0..3).any(|b| (ga(a, a, i) * ga(b, b, j)).abs() > 1e-12 || ((ga(a, b, i) + ga(b, a, i)) * (ga(a, b, j) + ga(b, a, j))).abs() > 1e-12)) { let (x, y) = (id[i], id[j]); id.iter_mut().for_each(|u| if *u == y { *u = x }); } } } sets = (0..15).map(|k| (0..15).filter(|i| id[*i] == k).collect::<Vec<_>>()).filter(|v| !v.is_empty()).collect(); assert!(sets.iter().all(|s| s.len() <= 6), "{sets:?}"); }
            let g = [l.t[0], l.s[0], l.a[0] / z]; let gt = [l.t[1], l.s[1], (l.a[1] + l.a[2] * e[0] + l.a[3] * e[1] + l.a[4] * e[2]) / z]; let br = |i: usize| if i < 5 { 0 } else if i < 6 { 1 } else { 2 }; let ro = |i: usize| g[br(i)].abs().sqrt(); let ge = l.a[4] / z;
            let b = sets.iter().map(|s| { let n = s.len(); let m = |f: &dyn Fn(usize, usize) -> f64| -> M6 { std::array::from_fn(|i| std::array::from_fn(|j| if i < n && j < n { ro(s[i]) * ro(s[j]) * f(s[i], s[j]) } else { 0. })) }; let u = |f: &dyn Fn(usize) -> f64| -> V6 { std::array::from_fn(|i| if i < n { f(s[i]) } else { 0. }) };
                Block { n, hh: std::array::from_fn(|a| m(&|i, j| hh(a, i, j))), ha: std::array::from_fn(|a| m(&|i, j| ha(a, i, j))), aa: std::array::from_fn(|a| u(&|i| if at(i, a).is_some() { g[2] * z } else { 0. })), g: std::array::from_fn(|a| u(&|i| ro(i) * ga(a, a, i))), v: std::array::from_fn(|a| std::array::from_fn(|b| u(&|i| ro(i) * ga(a, b, i)))), sg: u(&|i| g[br(i)].signum()), rate: u(&|i| gt[br(i)] / g[br(i)]), re: u(&|i| if i > 5 { ge / g[2] } else { 0. }) } }).collect();
            Site { w: 0.5 * w, b, gz: g[2] * z, rate: gt[2] / g[2], re: ge / g[2] } }).collect();
        Multi { sites, rest: nv - 3., eta0: p.eta[2], own, th }
    }
    /// V/t at t rho/t = t r and its derivatives in local data (if grad) and in eta. None - the Hessian is not positive.
    pub fn v(&self, t: f64, r: &Dir, x: &Loc, eta: f64, grad: bool) -> Option<(f64, Loc, f64)> {
        let de = if self.own { eta - self.eta0 } else { 0. }; let e2 = r[0] * r[1] + r[0] * r[2] + r[1] * r[2]; let o = |a: usize| 1. - r[a]; let c = |a: usize| r[(a + 1) % 3] * r[(a + 2) % 3]; let [t1, t2] = self.th;
        // l_0, l_a, k_a, h_i (shift for vectors without field) - linear in the first three data; coefficients: constant and at x[0..3]
        let l0 = [1., 1., e2]; let la = |a: usize| [1., o(a), c(a)]; let ka = |a: usize| -> [f64; 3] { std::array::from_fn(|k| 0.5 * (la(a)[k] + t1 * l0[k] + t2 * (la(a)[k] - l0[k]))) }; let kc = 0.5 * (1. - t1); let dot = |u: &[f64; 3]| (0..3).map(|k| u[k] * x[k]).sum::<f64>();
        let hi = |a: usize| -> [f64; 3] { std::array::from_fn(|k| 0.5 * (la(a)[k] + t1 * l0[k])) }; let k: [f64; 3] = std::array::from_fn(|a| kc + dot(&ka(a))); let h: [f64; 3] = std::array::from_fn(|a| kc + dot(&hi(a)) - 1.);
        // t l_ab and D_ab t = t (l_a - l_b)/(rho_a - rho_b)
        let lab = |a: usize, b: usize| -> Loc { let d = if a == b { 0. } else { 1. }; [0., d, d * r[(3 - a - b) % 3], 1., o(a) + o(b), c(a) + c(b), o(a) * o(b), o(a) * c(b) + o(b) * c(a), c(a) * c(b)] }; let full = |u: &Loc| (0..9).map(|k| u[k] * x[k]).sum::<f64>(); let l2: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| full(&lab(a, b)))); let dd: [f64; 3] = std::array::from_fn(|q| -x[1] - r[PAIR[q].2] * x[2]);
        let s: [f64; 3] = std::array::from_fn(|a| r[a].sqrt()); let rt = t.sqrt(); let (mut v, mut ve) = (0., 0.); let mut gk = [0.; 3]; let mut gh = [0.; 3]; let mut gl = [[0.; 3]; 3]; let mut gd = [0.; 3];
        for q in &self.sites {
            for b in &q.b { let n = b.n; let mut m = [[0.; 6]; 6]; let ka: [M6; 3] = std::array::from_fn(|a| { let mut y = [[0.; 6]; 6]; for i in 0..n { for j in 0..n { y[i][j] = t * r[a] * b.hh[a][i][j] + rt * s[a] * b.ha[a][i][j]; } y[i][i] += b.aa[a][i]; } y });
                for i in 0..n { for j in 0..n { let mut y = 0.; for a in 0..3 { y += k[a] * ka[a][i][j]; for c in 0..3 { y += l2[a][c] * s[a] * s[c] * b.g[a][i] * b.g[c][j]; } } for (d, &(a, c, _)) in dd.iter().zip(&PAIR) { let u = |i: usize| s[a] * b.v[a][c][i] + s[c] * b.v[c][a][i]; y += 0.5 * d * u(i) * u(j); } m[i][j] = y; } m[i][i] += b.sg[i] - (0..3).map(|a| b.aa[a][i]).sum::<f64>(); }
                let y = inverse(&m, n, b.sg[..n].iter().filter(|x| **x < 0.).count())?; for i in 0..n { let u = 1. - b.sg[i] * y[i][i]; v += q.w * (b.rate[i] + de * b.re[i]) * u; ve += q.w * b.re[i] * u; }
                if grad { let mut w = [[0.; 6]; 6]; for i in 0..n { for j in 0..n { for (k, y1) in y[..n].iter().enumerate() { w[i][j] += y1[i] * y1[j] * b.sg[k] * (b.rate[k] + de * b.re[k]) * q.w; } } }
                    for i in 0..n { for j in 0..n { let w = w[i][j]; if w == 0. { continue; } for a in 0..3 { gk[a] += w * ka[a][i][j]; for c in 0..3 { gl[a][c] += w * s[a] * s[c] * b.g[a][i] * b.g[c][j]; } } for (g, &(a, c, _)) in gd.iter_mut().zip(&PAIR) { let u = |i: usize| s[a] * b.v[a][c][i] + s[c] * b.v[c][a][i]; *g += 0.5 * w * u(i) * u(j); } } } } }
            for a in 0..3 { let u = 1. + h[a] * q.gz; if !(u > 0.) { return None; } let f = self.rest * q.w; let y = h[a] * q.gz / u; let rate = q.rate + de * q.re; v += f * rate * y; ve += f * q.re * y; gh[a] += f * rate * q.gz / (u * u); }
        }
        let mut g = [0.; 9]; if grad { for a in 0..3 { let (u, w) = (ka(a), hi(a)); for k in 0..3 { g[k] += gk[a] * u[k] + gh[a] * w[k]; } for c in 0..3 { for (g, y) in g.iter_mut().zip(lab(a, c)) { *g += gl[a][c] * y; } } } for (d, &(_, _, c)) in gd.iter().zip(&PAIR) { g[1] -= d; g[2] -= d * r[c]; } g.iter_mut().for_each(|x| *x /= t); }
        Some((v / t, g, if self.own { ve / t } else { 0. }))
    }
}
impl Multi {
    /// Field at which the scalar mode h changes sign, if three directions r are occupied: l' = d, second derivatives t l_ab = x (identical).
    /// This happens first at q -> 0, where photons decouple from h: -1/|G_S(0)| + sum rho_a l_a |h|^2 = 0 (at th not 1, 1 instead of l_a - k_a), for three equal fields t l' = 3/|G_S(0)|; does not depend on l''. With one or two directions there remains h along the free axis with 2/3 /G_T + 1/3 /G_S < 0 - this is a property of the points, not a symmetry.
    pub fn turn(&self, r: &Dir, d: f64, x: f64) -> f64 { let ok = |t: f64| self.v(t, r, &[d, 0., 0., x, 0., 0., 0., 0., 0.], self.eta0, false).is_some(); let mut t = 1e-3; while ok(t) { t *= 1.2; if t > 1e8 { return f64::INFINITY; } } let (mut a, mut b) = (t / 1.2, t); for _ in 0..40 { let m = (a * b).sqrt(); if ok(m) { a = m } else { b = m } } a }
}
/// Inverse of a symmetric matrix through L D L^T; None if the number of negative directions is not neg.
fn inverse(m: &M6, n: usize, neg: usize) -> Option<M6> {
    let mut l = [[0.; 6]; 6]; let mut d = [0.; 6]; let mut k0 = 0; for i in 0..n { for j in 0..i { let mut x = m[i][j]; for k in 0..j { x -= l[i][k] * l[j][k] * d[k]; } l[i][j] = x / d[j]; } let mut x = m[i][i]; for k in 0..i { x -= l[i][k] * l[i][k] * d[k]; } if x == 0. { return None; } k0 += (x < 0.) as usize; d[i] = x; } if k0 != neg { return None; }
    let mut u = [[0.; 6]; 6]; for j in 0..n { u[j][j] = 1.; for i in j + 1..n { let mut x = 0.; for k in j..i { x -= l[i][k] * u[k][j]; } u[i][j] = x; } } // u = L^-1
    let mut o = [[0.; 6]; 6]; for i in 0..n { for j in 0..=i { let mut x = 0.; for k in i..n { x += u[k][i] * u[k][j] / d[k]; } o[i][j] = x; o[j][i] = x; } } Some(o)
}
/// Chebyshev-Lobatto nodes on (0, 1); one node - w = 0, one vector.
pub(crate) fn knots(n: usize) -> Vec<f64> { (0..n).map(|k| if n == 1 { 0. } else { 0.5 * (1. - (std::f64::consts::PI * k as f64 / (n - 1) as f64).cos()) }).collect() }
/// Direction with given E = 4 r1 r2.
pub fn dir(e: f64) -> Dir { let d = (1. - e).max(0.).sqrt(); [0.5 * (1. + d), 0.5 * e / (1. + d), 0.] }
/// Direction with given w at kt = K t.
pub(crate) fn at_w(kt: f64, w: f64) -> Dir { dir(((w * kt.ln_1p()).exp_m1() / kt).min(1.)) }
/// Contribution of c_k w^k to the local data at c, c', c'' (in ln t); w^k and its derivative in ln t along the direction.
pub(crate) fn local(kt: f64, r: &Dir, k: usize) -> ([Loc; 3], [f64; 2]) {
    let e = r[0] * r[1]; let s = 4. * kt * e; let (a, b) = (s.ln_1p(), kt.ln_1p()); let (u, q, g) = (s / (1. + s), 4. * kt / (1. + s), kt / (1. + kt)); let w = a / b; // derivatives of w in t and e2, multiplied by t, t^2, t^2, t^3, t^4
    let wt = (-u - w * g) / b; let wtt = (u * (2. - u) - 2. * wt * g + w * g * g) / b; let we = q / b; let wte = (-q / (1. + s) - we * g) / b; let wee = -q * q / b;
    let d = |m: usize| if k < m { 0. } else { (0..m).map(|i| (k - i) as f64).product::<f64>() * w.powi((k - m) as i32) }; let (p0, p1, p2) = (d(0), d(1), d(2)); let (pt, ptt, pe, pte, pee) = (p1 * wt, p2 * wt * wt + p1 * wtt, p1 * we, p2 * wt * we + p1 * wte, p2 * we * we + p1 * wee);
    ([[p0 + pt, pe, 0., 2. * pt + ptt, pe + pte, 0., pee, 0., 0.], [p0, 0., 0., p0 + 2. * pt, pe, 0., 0., 0., 0.], [0., 0., 0., p0, 0., 0., 0., 0., 0.]], [p0, pt + 2. * e * pe])
}
/// Solution: eta, coefficients c[i][k] at nodes t[i], residual.
#[derive(Clone)]
pub struct Sol { pub eta: f64, pub t: Vec<f64>, pub c: Vec<Vec<f64>>, pub err: f64 }
/// Discrete problem: nodes in ln t from t0 to tm; at each node - collocation directions, monomial contributions, their values and derivatives; far - transfer of c beyond the last node at constant f along the directions.
pub struct Net<'a> { pub m: &'a Multi, pub nk: usize, /** K */ scale: f64, r: Vec<Vec<Dir>>, l: Vec<Vec<Vec<[Loc; 3]>>>, f: Vec<Vec<Vec<[f64; 2]>>>, far: Vec<Vec<f64>>, pub t: Vec<f64>, h: f64 }
/// Residual of a node at a point, its derivatives in c, c', c'' of each monomial and in eta.
type Row = (f64, Vec<[f64; 3]>, f64);
impl Net<'_> {
    pub fn new(m: &Multi, nk: usize, t0: f64, tm: f64, n: usize, scale: f64) -> Net<'_> {
        let h = (tm / t0).ln() / n as f64; let t: Vec<f64> = (0..=n).map(|i| t0 * (h * i as f64).exp()).collect(); let kn = knots(nk); let r: Vec<Vec<Dir>> = t.iter().map(|t| kn.iter().map(|w| at_w(scale * t, *w)).collect()).collect(); let all: Vec<Vec<Vec<_>>> = t.iter().zip(&r).map(|(t, r)| r.iter().map(|r| (0..nk).map(|k| local(scale * t, r, k)).collect()).collect()).collect();
        let l = all.iter().map(|x| x.iter().map(|x| x.iter().map(|x| x.0).collect()).collect()).collect(); let f: Vec<Vec<Vec<[f64; 2]>>> = all.iter().map(|x| x.iter().map(|x| x.iter().map(|x| x.1).collect()).collect()).collect(); let mut g: Vec<Vec<f64>> = r[n].iter().zip(&f[n]).map(|(r, f)| (0..nk).map(|k| local(scale * t[n] * h.exp(), r, k).1[0]).chain(f.iter().map(|x| x[0])).collect()).collect(); assert!(gauss(&mut g, nk)); let far = g.iter().map(|v| v[nk..].to_vec()).collect(); Net { m, nk, scale, r, l, f, far, t, h }
    }
    /// c_k at node i - 1, i, i + 1. Near zero c_0 = 1 + O(t), c_k ~ t^k; at the far end all ~ t^(4/(4 + eta) - 1).
    fn near(&self, c: &[Vec<f64>], eta: f64, i: usize, k: usize) -> [f64; 3] { let n = self.t.len() - 1; let lo = if i > 1 { c[i - 1][k] } else if k == 0 { 1. + (c[1][0] - 1.) * (-self.h).exp() } else { c[1][k] * (-self.h * k as f64).exp() }; let hi = if i < n { c[i + 1][k] } else { (0..self.nk).map(|j| self.far[k][j] * c[n][j]).sum::<f64>() * (self.h * (4. / (4. + eta) - 1.)).exp() }; [lo, c[i][k], hi] }
    fn rows(&self, c: &[Vec<f64>], eta: f64, grad: bool) -> Option<Vec<Vec<Row>>> {
        let (h, n, nk) = (self.h, self.t.len() - 1, self.nk); let node = |i: usize| -> Option<Vec<Row>> { let d: Vec<[f64; 3]> = (0..nk).map(|k| { let [a, b, c] = self.near(c, eta, i, k); [b, (c - a) / (2. * h), (c - 2. * b + a) / (h * h)] }).collect();
            (0..nk).map(|p| { let mut x = [0.; 9]; let (mut f, mut g) = (0., 0.); for k in 0..nk { for j in 0..3 { for (x, l) in x.iter_mut().zip(&self.l[i][p][k][j]) { *x += l * d[k][j]; } } let u = self.f[i][p][k]; f += u[0] * d[k][0]; g += u[0] * d[k][1] + u[1] * d[k][0]; } let (v, gv, ge) = self.m.v(self.t[i], &self.r[i][p], &x, eta, grad)?;
                let q = if grad { (0..nk).map(|k| std::array::from_fn(|j| { let u: f64 = gv.iter().zip(&self.l[i][p][k][j]).map(|(a, b)| a * b).sum(); let y = self.f[i][p][k]; [-eta * y[0] - (4. + eta) * y[1], -(4. + eta) * y[0], 0.][j] - u })).collect() } else { vec![] }; Some((4. * f - (4. + eta) * (f + g) - v, q, -(f + g) - ge)) }).collect() };
        let (a, b) = std::thread::scope(|s| { let w = s.spawn(|| (1..=n).skip(1).step_by(2).map(node).collect::<Option<Vec<_>>>()); ((1..=n).step_by(2).map(node).collect::<Option<Vec<_>>>(), w.join().unwrap()) }); let (mut a, mut b) = (a?.into_iter(), b?.into_iter()); Some((0..n).map(|i| if i % 2 == 0 { a.next().unwrap() } else { b.next().unwrap() }).collect())
    }
    /// eta from order t at c_1 = 1 + a t, c_2 = b t: V/t is linear in a, b.
    fn first(&self) -> [f64; 6] { let t = 1e-7; let r = [1., 0., 0.]; let q = 4.; let at = |a: f64, b: f64, e: f64| self.m.v(t, &r, &[1. + 2. * a * t, q * b * t, 0., 2. * a * t, 0., 0., 0., 0., 0.], e, false).unwrap().0; let o: Vec<f64> = [0., 1.].iter().flat_map(|e| { let z = at(0., 0., *e); [z, at(1., 0., *e) - z, at(0., 1., *e) - z] }).collect(); [o[0], o[1], o[2], o[3] - o[0], o[4] - o[1], o[5] - o[2]] }
    /// Residual of the condition on eta and its derivatives in a, b, eta.
    fn cond(&self, z: &[f64; 6], a: f64, b: f64, eta: f64) -> [f64; 4] { [eta + z[0] + z[1] * a + z[2] * b + eta * (z[3] + z[4] * a + z[5] * b), z[1] + eta * z[4], z[2] + eta * z[5], 1. + z[3] + z[4] * a + z[5] * b] }
    /// Newton from a given start; if a step does not go through, the residual of the start is removed in parts.
    pub fn solve(&self, start: &Sol) -> Option<Sol> {
        let (n, nk, h) = (self.t.len() - 1, self.nk, self.h); let z = self.first(); let mut c = start.c.clone(); let mut eta = start.eta; let mut now = Some(self.rows(&c, eta, true)?); let base: Vec<Vec<f64>> = now.as_ref()?.iter().map(|r| r.iter().map(|x| x.0).collect()).collect(); let ab = |c: &[Vec<f64>]| ((c[1][0] - 1.) / self.t[1], if nk > 1 { c[1][1] / self.t[1] } else { 0. }); let c0 = { let (a, b) = ab(&c); self.cond(&z, a, b, eta)[0] };
        let norm = |r: &[Vec<Row>], c: &[Vec<f64>], eta: f64, s: f64| { let (a, b) = ab(c); r.iter().zip(&base).flat_map(|(r, b)| r.iter().zip(b).map(|(r, b)| (r.0 - (1. - s) * b).abs())).fold((self.cond(&z, a, b, eta)[0] - (1. - s) * c0).abs(), f64::max) };
        let (mut s, mut ds) = (0f64, 1f64); let mut done = (c.clone(), eta); let mut at0 = now.clone(); while s < 1. { let to = (s + ds).min(1.); let mut ok = false;
            for _ in 0..12 { let r = match now.take() { Some(r) => r, None => break }; let e = norm(&r, &c, eta, to); if e < 1e-9 { now = Some(r); ok = true; break; }
                let g = (h * (4. / (4. + eta) - 1.)).exp(); let dg = -4. / (4. + eta).powi(2) * h * g; // blocks: at c_{i-1}, c_i, c_{i+1}; right side and eta column
                let mut hi: Vec<Vec<f64>> = vec![]; let mut dn: Vec<(Vec<Vec<f64>>, Vec<[f64; 2]>)> = vec![(vec![], vec![]); n + 1]; for i in (1..=n).rev() { let mut a = vec![vec![0.; nk]; nk]; let mut lo = a.clone(); let mut b = vec![[0.; 2]; nk]; let mut up = a.clone();
                    for p in 0..nk { let (v, q, de) = &r[i - 1][p]; b[p] = [-(v - (1. - to) * base[i - 1][p]), -de]; for k in 0..nk { let [q0, q1, q2] = q[k]; let (m, u) = (-q1 / (2. * h) + q2 / (h * h), q1 / (2. * h) + q2 / (h * h)); a[p][k] += q0 - 2. * q2 / (h * h); lo[p][k] = m; up[p][k] = u; if i == n { for j in 0..nk { a[p][j] += u * g * self.far[k][j]; b[p][1] -= u * self.far[k][j] * c[n][j] * dg; } } if i == 1 { a[p][k] += m * (-h * k.max(1) as f64).exp(); } } }
                    if i < n { let (l1, y1) = (&hi, &dn[i + 1].1); for p in 0..nk { for k in 0..nk { let u = up[p][k]; for j in 0..nk { a[p][j] -= u * l1[k][j]; } b[p][0] -= u * y1[k][0]; b[p][1] -= u * y1[k][1]; } } } // c_{i+1} = y - l c_i
                    let mut m: Vec<Vec<f64>> = (0..nk).map(|p| { let mut v = a[p].clone(); if i > 1 { v.extend(&lo[p]); } else { v.extend(vec![0.; nk]); } v.extend(b[p]); v }).collect(); if !gauss(&mut m, nk) { return None; } hi = m.iter().map(|v| v[nk..2 * nk].to_vec()).collect(); dn[i] = (hi.clone(), m.iter().map(|v| [v[2 * nk], v[2 * nk + 1]]).collect()); }
                let (a, b) = ab(&c); let w = self.cond(&z, a, b, eta); let t1 = self.t[1]; let y = &dn[1].1; let two = |j: usize| (w[1] * y[0][j] + if nk > 1 { w[2] * y[1][j] } else { 0. }) / t1; let deta = (-(w[0] - (1. - to) * c0) - two(0)) / (w[3] + two(1)); let mut dc = vec![vec![0.; nk]; n + 1]; for i in 1..=n { for k in 0..nk { dc[i][k] = dn[i].1[k][0] + dn[i].1[k][1] * deta - if i > 1 { (0..nk).map(|j| dn[i].0[k][j] * dc[i - 1][j]).sum::<f64>() } else { 0. }; } }
                let mut f = 1.; let next = loop { let v: Vec<Vec<f64>> = c.iter().zip(&dc).map(|(c, d)| c.iter().zip(d).map(|(c, d)| c + f * d).collect()).collect(); let e1 = eta + f * deta; if e1 > -3.9 { if let Some(r) = self.rows(&v, e1, true) { let y = norm(&r, &v, e1, to); if y < e * (1. - 0.2 * f) || y < 1e-8 { break Some((v, e1, r)); } } } f *= 0.5; if f < 0.02 { break None; } }; match next { Some((v, e, r)) => { c = v; eta = e; now = Some(r); } None => break } }
            if ok { s = to; ds *= 2.; done = (c.clone(), eta); at0 = now.clone(); } else { (c, eta) = done.clone(); now = at0.clone(); ds *= 0.4; if ds < 0.004 { return None; } } }
        let r = now?; Some(Sol { err: norm(&r, &c, eta, 1.), eta, t: self.t.clone(), c })
    }
    /// Coefficients of l at t^2 and e2.
    pub fn quartic(&self, s: &Sol) -> (f64, f64) { ((s.c[1][0] - 1.) / s.t[1], if self.nk > 1 { 4. * s.c[1][1] / s.t[1] } else { 0. }) }
    /// Local data, f and df/dln t of the solution at node i along direction r.
    pub fn at(&self, s: &Sol, i: usize, r: &Dir) -> (Loc, f64, f64) { let mut x = [0.; 9]; let (mut f, mut g) = (0., 0.); for k in 0..self.nk { let [a, b, c] = self.near(&s.c, s.eta, i, k); let d = [b, (c - a) / (2. * self.h), (c - 2. * b + a) / (self.h * self.h)]; let (l, y) = local(self.scale * self.t[i], r, k); for j in 0..3 { for (x, l) in x.iter_mut().zip(&l[j]) { *x += l * d[j]; } } f += y[0] * d[0]; g += y[0] * d[1] + y[1] * d[0]; } (x, f, g) }
    /// Largest residual between collocation points and the number of places where the Hessian is not positive there. The rho_2 ~ 1 layer at t > 10 is not visible on this lattice.
    pub fn check(&self, s: &Sol) -> (f64, usize) { let mut o = (0f64, 0); for i in (1..self.t.len()).step_by(3) { for j in 0..=60 { let r = at_w(self.scale * self.t[i], j as f64 / 60.); let (x, f, g) = self.at(s, i, &r); match self.m.v(self.t[i], &r, &x, s.eta, false) { Some(v) => { let e = (4. * f - (4. + s.eta) * (f + g) - v.0).abs(); o.0 = o.0.max(e) } None => { o.1 += 1 } } } } o }
    /// Start without shooting: f = (1 + l2 t/g)^g with the needed growth g = 4/(4 + eta) - 1; eta and l2 are rough.
    pub fn guess(&self, l2: f64, eta: f64) -> Sol { let g = 4. / (4. + eta) - 1.; Sol { eta, t: self.t.clone(), c: self.t.iter().map(|t| (0..self.nk).map(|k| if k == 0 { (1. + l2 * t / g).powf(g) } else { 0. }).collect()).collect(), err: f64::NAN } }
    /// Start from a solution for one vector or with another set of monomials / nodes (linear in ln t).
    pub fn from(&self, eta: f64, t: &[f64], c: impl Fn(usize, usize) -> f64) -> Sol { let mut j = 0; let v = self.t.iter().map(|&x| { while j + 2 < t.len() && t[j + 1] < x { j += 1; } let w = (x / t[j]).ln() / (t[j + 1] / t[j]).ln(); (0..self.nk).map(|k| (1. - w) * c(j, k) + w * c(j + 1, k)).collect() }).collect(); Sol { eta, t: self.t.clone(), c: v, err: f64::NAN } }
}
/// Reduction of [A | B] to [1 | A^-1 B].
pub(crate) fn gauss(m: &mut [Vec<f64>], n: usize) -> bool { for k in 0..n { let p = (k..n).max_by(|&i, &j| m[i][k].abs().total_cmp(&m[j][k].abs())).unwrap(); m.swap(k, p); let d = m[k][k]; if d == 0. || !d.is_finite() { return false; } m[k].iter_mut().for_each(|x| *x /= d); let r = m[k].clone(); for (i, v) in m.iter_mut().enumerate() { if i != k { let f = v[k]; if f != 0. { v.iter_mut().zip(&r).for_each(|(x, y)| *x -= f * y); } } } } true }
#[cfg(test)]
mod tests {
    use super::*;
    fn point() -> &'static Point { static P: std::sync::OnceLock<Vec<Point>> = std::sync::OnceLock::new(); &P.get_or_init(points)[3] }
    const DIRS: [Dir; 4] = [[1., 0., 0.], [0.5, 0.5, 0.], [1. / 3., 1. / 3., 1. / 3.], [0.6, 0.3, 0.1]];
    #[test]
    fn table() { // orders t and t^2 against the F^4 table (another derivation) at f1..f4 with any th
        let p = point(); let t = ours(); let tb = super::super::table(kinds(&t), &nodes(|z| p.legs(z), 2)); let fl = Flow::new(&t, &tb, SM); let at = |v: &[f64; 4]| v[0] + (0..3).map(|i| v[i + 1] * p.eta[i]).sum::<f64>(); let q = fl.quad(p.eta, 0.);
        for (th, fs, fd) in [([1., 1.], 0.4, 0.), ([1., 1.], 0.3, -0.5), ([0.2, -0.7], 0.6, 1.1)] { let m = Multi::new(p, 2, SM[1], false, th); let f = [0.5 * (1. + th[0]) * fs, 0.5 * (1. + th[1]) * fd, 0.5 * (1. - th[1]) * fd, 0.5 * (1. - th[0]) * fs]; let (a, b) = (2. * (fs + fd), -4. * fd);
            let one = at(&fl.z0[2]) + (0..4).map(|i| at(&fl.z1[2][2 + i]) * f[i]).sum::<f64>(); let two: Vec<f64> = (2..6).map(|i| 2. * (q.a[i] + (2..6).map(|j| (q.b[i][j] - if i == j { 4. + 2. * p.eta[2] } else { 0. }) * f[j - 2] + (2..6).map(|k| q.c[i][j][k] * f[j - 2] * f[k - 2]).sum::<f64>()).sum::<f64>())).collect();
            for r in &DIRS { let e2 = r[0] * r[1] + r[0] * r[2] + r[1] * r[2]; let v = |t: f64| m.v(t, r, &[1. + 2. * a * t, b * t, 0., 2. * a * t, 0., 0., 0., 0., 0.], 0., false).unwrap().0; let h = 2e-5; let y = [1., 2., 3.].map(|k| v(k * h)); let (v0, v1) = (3. * y[0] - 3. * y[1] + y[2], (-2.5 * y[0] + 4. * y[1] - 1.5 * y[2]) / h); let w = two[0] + two[3] + (two[1] + two[2]) * (1. - 2. * e2); println!("{r:?}: {v0} {one}, {v1} {w}"); assert!((v0 / one - 1.).abs() < 1e-5 && (v1 / w - 1.).abs() < 1e-3); } }
    }
    #[test]
    fn gradient() { // derivatives against differences, without small numbers in the field and couplings
        let m = Multi::new(point(), 1, SM[1], true, [0.6, 0.3]); let x: Loc = [1.4, -0.12, 0.05, 0.11, 0.02, -0.01, 0.03, 0.01, 0.02]; for r in &DIRS { let (_, g, ge) = m.v(0.3, r, &x, -0.5, true).unwrap(); for k in 0..9 { let f = |h: f64| { let mut y = x; y[k] += h; m.v(0.3, r, &y, -0.5, false).unwrap().0 }; let d = (f(1e-5) - f(-1e-5)) / 2e-5; assert!((d - g[k]).abs() < 1e-5 * (1. + d.abs()), "{r:?} {k}: {d} {}", g[k]); } let d = m.v(0.3, r, &x, 0.5, false).unwrap().0 - m.v(0.3, r, &x, -0.5, false).unwrap().0; assert!((d - ge).abs() < 1e-9 * (1. + d.abs())); }
    }
    #[test]
    fn single() { // one vector: as ode; two equal fields at l(t) - positive Hessian, three - sign change
        let p = point(); let f = field::Field::new(p, 1., 1, 16, SM[1]); let o = ode::Ode::new(&f, p.eta[2], true, true); let (l2, q) = o.border(0., 10., 1e-5, 1e-5).unwrap(); let g = o.global(l2, &q, 1e-5, 1e4, 200).unwrap(); let m = Multi::new(p, 1, SM[1], true, [1., 1.]); let net = Net::new(&m, 1, 1e-4, 1e3, 150, 1.); let t: Vec<f64> = g.p.iter().map(|u| u[0]).collect(); let start = net.from(g.eta, &t, |i, _| g.p[i][1] / g.p[i][0]); let s = net.solve(&start).unwrap(); assert!((s.eta - g.eta).abs() < 1e-4 && (net.quartic(&s).0 - g.l2).abs() < 5e-3, "{} {} {} {}", s.eta, g.eta, net.quartic(&s).0, g.l2);
        assert!(m.turn(&[1., 0., 0.], 1.3, 0.1).is_infinite() && m.turn(&[0.5, 0.5, 0.], 1.3, 0.1).is_infinite() && m.turn(&[1. / 3.; 3], 1.3, 0.1) < 10.);
    }
    #[test]
    fn pieces() { // local data against differences of l = t c(ln t) w^k at a small and a large field
        for (a, b) in [(0.02, 0.01), (30., 0.4)] { let l = |a: f64, b: f64, k: usize| { let t = a + b; t * (0.3 * t.ln()).exp() * ((8. * a * b / t).ln_1p() / (2. * t).ln_1p()).powi(k as i32) }; for k in 0..4 { let t: f64 = a + b; let c = (0.3 * t.ln()).exp(); let r = [a / t, b / t, 0.]; let (q, y) = local(2. * t, &r, k); let x: Loc = std::array::from_fn(|i| q[0][i] * c + q[1][i] * 0.3 * c + q[2][i] * 0.09 * c); let h = 2e-3 * b; let f = |a: f64, b: f64| l(a, b, k);
            let la = (f(a + h, b) - f(a - h, b)) / (2. * h); let lb = (f(a, b + h) - f(a, b - h)) / (2. * h); let lab = (f(a + h, b + h) - f(a + h, b - h) - f(a - h, b + h) + f(a - h, b - h)) / (4. * h * h) * t; let lbb = (f(a, b + h) - 2. * f(a, b) + f(a, b - h)) / (h * h) * t; let (o0, o1) = (1. - r[0], 1. - r[1]); let dil = (f(a * 1.0001, b * 1.0001) - f(a * 0.9999, b * 0.9999)) / 2e-4 / t;
            for (u, v) in [(x[0] + x[1] * o0, la), (x[0] + x[1] * o1, lb), (x[1] + x[3] + x[4] * (o0 + o1) + x[6] * o0 * o1, lab), (x[3] + 2. * x[4] * o1 + x[6] * o1 * o1, lbb), (c * (1.3 * y[0] + y[1]), dil)] { assert!((u - v).abs() < 1e-4 * (1. + v.abs()), "{a} {k}: {u} {v}"); } } }
    }
    #[test]
    fn pair() { // two directions: the solution does not depend on the number of monomials, grid, t_max and scale K; the Hessian is positive between points too
        let p = point(); let m = Multi::new(p, 1, SM[1], true, [1., 1.]);
        let e: Vec<f64> = [(4, 80, 3., 1.), (6, 80, 3., 1.), (6, 120, 3., 1.), (4, 80, 10., 0.3)].map(|(nk, n, tm, k)| { let a = Net::new(&m, nk, 1e-4, tm, n, k); let s = a.solve(&a.guess(3., -0.4)).unwrap(); let c = a.check(&s); println!("{nk} {n} {tm}: {} {c:?}", s.eta); assert!(c.0 < 4e-3 && c.1 == 0); s.eta }).to_vec(); assert!(e.iter().all(|x| (x - e[1]).abs() < 2e-4), "{e:?}");
    }
}
