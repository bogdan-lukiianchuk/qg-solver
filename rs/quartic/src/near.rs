//! Closure in the anti-self-dual part from the equations themselves: one vector, F = sqrt(p) S + s A, q = s^2 small, F^2/4 = p + q, F F~/4 = p - q.
//! L = l(p, q) + (A g^mn + C T^mn) d_m phi d_n phi/2 + psi-bar i gamma (B + D T) d psi, T - traceless part of F F, of order s.
//! Order s^0 gives the l, A, B equations; s^1 - C and D; s^2 - l_q, A_q, B_q. Outside the system remain l_qq, A_qq, B_qq, C_q, D_q: parity fixes them at p = 0, beyond that - Tail.
//! A flat metric at s != 0 does not solve the Einstein equations; as for the F^4 couplings separately, this is the usual calculation of one-particle irreducible loops off shell.
//! The average over directions of q at given S and A is the same as the average over directions of A at one q: SU(2)_R rotations preserve S.
use super::{field::{basis, M4}, mixed::{Site, DIR}, mixed2::both, multi::sd, *};
use std::ops::{Add, Mul, Neg, Sub};
/// Number a + b s + c s^2 and its regulator rate (the first three - value, the second three - rate).
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct J(pub [f64; 6]);
impl Add for J { type Output = J; #[inline(always)] fn add(self, o: J) -> J { let mut r = self; for i in 0..6 { r.0[i] += o.0[i]; } r } }
impl Sub for J { type Output = J; #[inline(always)] fn sub(self, o: J) -> J { let mut r = self; for i in 0..6 { r.0[i] -= o.0[i]; } r } }
impl Neg for J { type Output = J; #[inline(always)] fn neg(self) -> J { J(self.0.map(|x| -x)) } }
impl Mul for J { type Output = J; #[inline(always)] fn mul(self, o: J) -> J { let (a, b) = (self.0, o.0); J([a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0], a[0] * b[3] + a[3] * b[0], a[0] * b[4] + a[1] * b[3] + a[3] * b[1] + a[4] * b[0], a[0] * b[5] + a[1] * b[4] + a[2] * b[3] + a[3] * b[2] + a[4] * b[1] + a[5] * b[0]]) } }
impl Mul<f64> for J { type Output = J; #[inline(always)] fn mul(self, o: f64) -> J { J(self.0.map(|x| x * o)) } }
impl J { fn n(x: f64) -> J { J([x, 0., 0., 0., 0., 0.]) } fn q(x: f64, y: f64) -> J { J([x, 0., y, 0., 0., 0.]) }
    fn inv(self) -> J { let y = J::n(1. / self.0[0]); let t = J::n(2.); let y = y * (t - self * y); let y = y * (t - self * y); y * (t - self * y) } } // the order of smallness doubles: 1, 2, 4
type V4 = [J; 4];
type G4 = [[J; 4]; 4];
const N9: usize = 9;
fn mv(m: &G4, v: &V4) -> V4 { std::array::from_fn(|i| m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2] + m[i][3] * v[3]) }
fn tv(m: &G4, v: &V4) -> V4 { std::array::from_fn(|i| m[0][i] * v[0] + m[1][i] * v[1] + m[2][i] * v[2] + m[3][i] * v[3]) }
fn dot(a: &V4, b: &V4) -> J { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3] }
fn pr(p: &M4, m: &G4) -> J { let mut o = J::default(); for i in 0..4 { for j in 0..4 { if p[i][j] != 0. { o = o + m[i][j] * p[i][j]; } } } o }
/// Two small added terms of fields (mode i and mode j) at given F.
type H = [f64; 4];
type H4 = [[H; 4]; 4];
fn hm(a: &H4, b: &H4) -> H4 { let mut c = H4::default(); for i in 0..4 { for k in 0..4 { for j in 0..4 { let (x, y, o) = (a[i][k], b[k][j], &mut c[i][j]); o[0] += x[0] * y[0]; o[1] += x[0] * y[1] + x[1] * y[0]; o[2] += x[0] * y[2] + x[2] * y[0]; o[3] += x[0] * y[3] + x[3] * y[0] + x[1] * y[2] + x[2] * y[1]; } } } c }
fn lin(a: &H4, x: f64, b: &H4, y: f64) -> H4 { std::array::from_fn(|i| std::array::from_fn(|j| std::array::from_fn(|k| x * a[i][j][k] + y * b[i][j][k]))) }
/// p, q; g^-1; T with upper indices; e (B + ..) by parts: e and e T.
struct Vary { p: H, q: H, g: H4, t: H4, e: H4, et: H4 }
/// c - metric parametrization: g^-1 = exp(-h) + c (h^2 - tr h^2/4); the determinant is the former one. Physics does not depend on c, but a flat background with T != 0 does.
fn vary(b: &[M4; 6], f0: &M4, i: usize, j: usize, c: f64) -> Vary {
    let (mut h, mut f) = (H4::default(), H4::default()); let id: H4 = std::array::from_fn(|i| std::array::from_fn(|j| [(i == j) as i32 as f64, 0., 0., 0.]));
    for m in 0..4 { for n in 0..4 { f[m][n][0] = f0[m][n]; for (s, k) in [(1, i), (2, j)] { if k < 6 { h[m][n][s] = b[k][m][n]; } else { let t = k - 6; f[m][n][s] = DIR[m] * (t == n) as i32 as f64 - DIR[n] * (t == m) as i32 as f64; } } } }
    let h2 = hm(&h, &h); let tr: H = std::array::from_fn(|k| 0.25 * (0..4).map(|i| h2[i][i][k]).sum::<f64>()); let ex: H4 = std::array::from_fn(|m| std::array::from_fn(|n| if m == n { std::array::from_fn(|k| h2[m][n][k] - tr[k]) } else { h2[m][n] })); let g = lin(&lin(&lin(&id, 1., &h, -1.), 1., &h2, 0.5), 1., &ex, c); let e = lin(&lin(&lin(&id, 1., &h, -0.5), 1., &h2, 0.125), 1., &ex, 0.5 * c); let ft: H4 = std::array::from_fn(|m| std::array::from_fn(|n| f[n][m])); let ff = hm(&hm(&hm(&f, &g), &ft), &g); let y: H = std::array::from_fn(|k| 0.25 * (0..4).map(|i| ff[i][i][k]).sum::<f64>());
    let mut du = H4::default(); for (m, n, a, b) in [(0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2), (2, 3, 0, 1), (3, 1, 0, 2), (1, 2, 0, 3)] { du[m][n] = f[a][b]; du[n][m] = f[b][a]; } let d: H = { let x = hm(&f, &du); std::array::from_fn(|k| -0.25 * (0..4).map(|i| x[i][i][k]).sum::<f64>()) }; // F F~/4: the metric does not enter
    let yid: H4 = std::array::from_fn(|m| std::array::from_fn(|n| if m == n { y } else { [0.; 4] })); let tm = lin(&ff, 1., &yid, -1.); Vary { p: std::array::from_fn(|k| 0.5 * (y[k] + d[k])), q: std::array::from_fn(|k| 0.5 * (y[k] - d[k])), t: hm(&g, &tm), et: hm(&e, &tm), g, e }
}
/// Anti-self-dual field with F^2/4 = 1.
fn asd(i: usize) -> M4 { let mut f = sd(i); f[0][i + 1] = -1.; f[i + 1][0] = 1.; f }
/// Direction A: weight, first variations (dp, dq, dg, dT, de, d(eT)) and second ones: p, q, and for g, T, e, eT - projections onto delta/4 and onto T.
struct Side { w: f64, pi: [M4; 2], one: Vec<One>, two: Vec<[J; 10]>, t: G4 }
struct One { p: J, q: J, g: G4, t: G4, e: G4, et: G4 }
/// Local data: l_p, l_pp; l_q, l_pq, l_ppq; l_qq | A, A_p, A_pp; A_q, A_pq, A_ppq; A_qq; C, C_p, C_pp; C_q | the same for B, D.
#[derive(Clone, Copy, Debug, Default)]
pub struct Loc { pub l: [f64; 6], pub a: [f64; 11], pub b: [f64; 11] }
/// Field function: value, derivatives p, q, pp, pq, qq up to s^2.
struct Fun { v: J, p: J, q: J, pp: J, pq: J, qq: J }
impl Fun { /** x = F, F_p, F_pp, F_q, F_pq, F_ppq, F_qq */ fn new(x: &[f64]) -> Fun { Fun { v: J::q(x[0], x[3]), p: J::q(x[1], x[4]), q: J::q(x[3], x[6]), pp: J::q(x[2], x[5]), pq: J::n(x[4]), qq: J::n(x[6]) } }
    /** C and D enter with T of order s, their walk in q is needed only to first order */ fn thin(x: &[f64]) -> Fun { Fun { v: J::q(x[0], x[3]), p: J::n(x[1]), q: J::n(x[3]), pp: J::n(x[2]), pq: J::default(), qq: J::default() } }
    fn one(&self, o: &One) -> J { self.p * o.p + self.q * o.q }
    fn two(&self, t: &[J; 10], a: &One, b: &One) -> J { self.p * t[0] + self.q * t[1] + self.pp * a.p * b.p + self.pq * (a.p * b.q + a.q * b.p) + self.qq * a.q * b.q } }
pub struct Near { sites: Vec<Site>, b: [M4; 6], n: [f64; 3], /** share of matter loops */ pub k: f64, /** metric notation, see vary; before spot() */ pub c: f64 }
/// Tensors at given p.
pub struct Spot { p: f64, side: Vec<Side> }
/// Propagator in the background for each node and direction, V.
pub struct Prop { d: Vec<Vec<[[J; N9]; N9]>>, rest: Vec<J>, v: J }
impl Near {
    pub fn new(p: &Point, n: usize, nf: [f64; 3]) -> Near { Near { sites: Site::all(p, n), b: basis(&DIR, &[[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.]]), n: nf, k: 1., c: 0. } }
    pub fn spot(&self, p: f64) -> Spot {
        let rp = p.sqrt(); let s0 = sd(2); let side = [(2, 1. / 3.), (0, 2. / 3.)].into_iter().map(|(j, w)| { let a = asd(j); let at = |s: f64| -> M4 { std::array::from_fn(|m| std::array::from_fn(|n| rp * s0[m][n] + s * a[m][n])) }; let fs = [at(0.), at(1.), at(-1.)]; // all quantities are quadratic polynomials in s
            let fit = |x: [f64; 3]| J([x[0], 0.5 * (x[1] - x[2]), 0.5 * (x[1] + x[2]) - x[0], 0., 0., 0.]); let tau: M4 = std::array::from_fn(|m| std::array::from_fn(|n| (0..4).map(|k| s0[m][k] * a[n][k] + a[m][k] * s0[n][k]).sum())); let nt: f64 = tau.iter().flatten().map(|x| x * x).sum(); let quarter: M4 = std::array::from_fn(|m| std::array::from_fn(|n| if m == n { 0.25 } else { 0. })); let pi = [quarter, tau.map(|r| r.map(|x| x / nt))];
            let (mut one, mut two) = (vec![], vec![]); for i in 0..N9 { for j in 0..N9 { let v = [0, 1, 2].map(|k| vary(&self.b, &fs[k], i, j, self.c)); let h = |f: &dyn Fn(&Vary) -> H, c: usize| fit([f(&v[0])[c], f(&v[1])[c], f(&v[2])[c]]); let g4 = |f: &dyn Fn(&Vary) -> &H4| -> G4 { std::array::from_fn(|m| std::array::from_fn(|n| h(&|v| f(v)[m][n], 1))) }; let p2 = |f: &dyn Fn(&Vary) -> &H4, k: usize| h(&|v| { let x = f(v); let mut o = [0.; 4]; for m in 0..4 { for n in 0..4 { for c in 0..4 { o[c] += pi[k][m][n] * x[m][n][c]; } } } o }, 3);
                if j == 0 { one.push(One { p: h(&|v| v.p, 1), q: h(&|v| v.q, 1), g: g4(&|v| &v.g), t: g4(&|v| &v.t), e: g4(&|v| &v.e), et: g4(&|v| &v.et) }); } two.push([h(&|v| v.p, 3), h(&|v| v.q, 3), p2(&|v| &v.g, 0), p2(&|v| &v.g, 1), p2(&|v| &v.t, 0), p2(&|v| &v.t, 1), p2(&|v| &v.e, 0), p2(&|v| &v.e, 1), p2(&|v| &v.et, 0), p2(&|v| &v.et, 1)]); } }
            let t: G4 = std::array::from_fn(|m| std::array::from_fn(|n| J([0., rp * tau[m][n], 0., 0., 0., 0.]))); Side { w, pi, one, two, t } }).collect(); Spot { p, side }
    }
    /// Regulator rates: gravitons (2), photon.
    pub fn prop(&self, sp: &Spot, l: &[f64; 6], ea: f64) -> Option<Prop> {
        let f = Fun::new(&[0., l[0], l[1], l[2], l[3], l[4], l[5]]); let mut o = Prop { d: vec![], rest: vec![], v: J::default() }; let rest = self.n[1] - 1.;
        for x in &self.sites { let rz = x.z.sqrt(); let ph = |i: usize| if i > 5 { rz } else { 1. }; let rate = |i: usize| if i < 5 { x.gt[0] } else if i < 6 { x.gt[1] } else { x.rd - ea * x.r }; let mut row = vec![];
            for s in &sp.side { let mut m = [[J::default(); N9]; N9]; for i in 0..N9 { for j in 0..N9 { m[i][j] = f.two(&s.two[N9 * i + j], &s.one[i], &s.one[j]) * (ph(i) * ph(j)); } m[i][i].0[0] += if i < 5 { x.g[0] } else if i < 6 { x.g[1] } else { x.r }; m[i][i].0[3] += rate(i); }
                let d = inverse(&m)?; for i in 0..N9 { let g = if i < 5 { x.g[0] } else if i < 6 { x.g[1] } else { x.z + x.r }; let v = J([d[i][i].0[0] - 1. / g, d[i][i].0[1], d[i][i].0[2], 0., 0., 0.]); o.v = o.v + v * (0.5 * x.w * s.w * rate(i)); }
                row.push(std::array::from_fn(|i| std::array::from_fn(|j| d[i][j] * (ph(i) * ph(j))))); }
            let k = (f.p + f.q) * (0.5 * x.z) + J([x.r, 0., 0., x.rd - ea * x.r, 0., 0.]); if !(k.0[0] > 0.) { return None; } let u = k.inv(); o.v = o.v + J([u.0[0] - 1. / (x.z + x.r), u.0[1], u.0[2], 0., 0., 0.]) * (1.5 * rest * x.w * (x.rd - ea * x.r)); o.rest.push(u * (1.5 * rest * x.z)); o.d.push(row); }
        Some(o)
    }
    /// Contribution of scalars and Weyl fermions to V.
    fn matter(&self, sp: &Spot, u: &Loc, e: &[f64; 3]) -> Option<J> {
        let (a, c, b, d) = (Fun::new(&u.a[..7]).v, Fun::thin(&u.a[7..]).v, Fun::new(&u.b[..7]).v, Fun::thin(&u.b[7..]).v); let mut o = J::default();
        for x in &self.sites { for s in &sp.side { let y = quad(&s.t); let k = (a + c * y) * x.z + J([x.r, 0., 0., x.rd - e[0] * x.r, 0., 0.]); if !(k.0[0] > 0.) { return None; } let r = log_rate(k, x.z + x.r, x.rd - e[0] * x.r); o = o + r * (0.5 * self.n[0] * x.w * s.w); let (h, _) = self.weyl(x, b, d, &s.t, e[1])?; o = o - log_rate(h.1, (x.z + x.s).powi(2) / x.z, 2. * (x.z + x.s) * (x.sd - e[1] * x.s) / x.z) * (self.n[2] * x.w * s.w); } }
        Some(o)
    }
    /// h = l'/l'^2, l'^2, dh_a/dl_m at l = sqrt(z) e, l' = (B + r_psi) l + D T l.
    #[allow(clippy::type_complexity)]
    fn weyl(&self, x: &Site, b: J, d: J, t: &G4, ep: f64) -> Option<((V4, J), G4)> {
        let rz = x.z.sqrt(); let r = J([x.s / x.z, 0., 0., (x.sd - ep * x.s) / x.z, 0., 0.]); let dr = J([(x.ds - x.s / x.z) / x.z, 0., 0., (x.dsd - ep * x.ds - (x.sd - ep * x.s) / x.z) / x.z, 0., 0.]); let rho = b + r; if !(rho.0[0] > 0.) { return None; } let m: G4 = std::array::from_fn(|i| std::array::from_fn(|k| d * t[i][k] + if i == k { rho } else { J::default() })); let l: V4 = std::array::from_fn(|i| J::n(rz * DIR[i])); let y = mv(&m, &l); let n = dot(&y, &y); let ni = n.inv();
        let g: G4 = std::array::from_fn(|i| std::array::from_fn(|k| m[i][k] + dr * (2. * x.z * DIR[i] * DIR[k]))); let yg = tv(&g, &y); Some(((y.map(|v| v * ni), n), std::array::from_fn(|i| std::array::from_fn(|k| g[i][k] * ni - y[i] * yg[k] * ni * ni * 2.))))
    }
    /// W of the scalar: projection on delta/4 (s^0 and s^2) and on T (s^1/sqrt p).
    fn scalar(&self, sp: &Spot, d: &Prop, u: &[f64; 11], ef: f64) -> Option<[f64; 3]> {
        let (a, c) = (Fun::new(&u[..7]), Fun::thin(&u[7..])); let mut o = [J::default(); 2];
        for (si, s) in sp.side.iter().enumerate() { let y = quad(&s.t); let tp = [J::default(), pr(&s.pi[1], &s.t)]; let (da, dc): (Vec<J>, Vec<J>) = s.one.iter().map(|x| (a.one(x), c.one(x))).unzip(); let e: V4 = DIR.map(J::n); let te = mv(&s.t, &e);
            // second variation (A g + C T), projections; vertex with one dphi
            let two: Vec<[J; 2]> = (0..N9 * N9).map(|q| { let (i, j) = (q / N9, q % N9); let t = &s.two[q]; let (x, z) = (&s.one[i], &s.one[j]); let (a2, c2) = (a.two(t, x, z), c.two(t, x, z)); [0, 1].map(|k| { let g = |o: &G4| pr(&s.pi[k], o); a.v * t[2 + k] + c.v * t[4 + k] + if k == 0 { a2 } else { c2 * tp[1] } + da[i] * g(&z.g) + da[j] * g(&x.g) + dc[i] * g(&z.t) + dc[j] * g(&x.t) }) }).collect();
            let ver: Vec<V4> = s.one.iter().enumerate().map(|(i, x)| { let (g, t) = (mv(&x.g, &e), mv(&x.t, &e)); std::array::from_fn(|m| a.v * g[m] + da[i] * DIR[m] + c.v * t[m] + dc[i] * te[m]) }).collect(); let pv: Vec<[V4; 2]> = ver.iter().map(|v| [0, 1].map(|k| std::array::from_fn(|m| { let mut o = J::default(); for n in 0..4 { if s.pi[k][m][n] != 0. { o = o + v[n] * s.pi[k][m][n]; } } o }))).collect();
            let ex: Vec<[J; 2]> = (0..N9 * N9).map(|q| [0, 1].map(|k| dot(&ver[q / N9], &pv[q % N9][k]))).collect(); let half = [(a.p + a.q) * 0.5, (c.p + c.q) * tp[1] * 0.5];
            for (x, (dd, rest)) in self.sites.iter().zip(d.d.iter().zip(&d.rest)) { let k = (a.v + c.v * y) * x.z + J([x.r, 0., 0., x.rd - ef * x.r, 0., 0.]); if !(k.0[0] > 0.) { return None; } let ki = k.inv() * x.z; for p in 0..2 { let (mut t, mut v) = (J::default(), J::default()); for i in 0..N9 { for j in 0..N9 { let q = N9 * i + j; t = t + dd[si][i][j] * two[q][p]; v = v + dd[si][i][j] * ex[q][p]; } } o[p] = o[p] + (t * 0.5 + *rest * half[p] - v * ki) * (x.w * s.w); } } }
        Some([o[0].0[3], o[0].0[5], o[1].0[4] / sp.p.sqrt()])
    }
    /// The same for Weyl.
    fn spinor(&self, sp: &Spot, d: &Prop, u: &[f64; 11], ep: f64) -> Option<[f64; 3]> {
        let (b, c) = (Fun::new(&u[..7]), Fun::thin(&u[7..])); let mut o = [J::default(); 2];
        for (si, s) in sp.side.iter().enumerate() { let tp = [J::default(), pr(&s.pi[1], &s.t)]; let (db, dc): (Vec<J>, Vec<J>) = s.one.iter().map(|x| (b.one(x), c.one(x))).unzip(); let e: V4 = DIR.map(J::n);
            let two: Vec<[J; 2]> = (0..N9 * N9).map(|q| { let (i, j) = (q / N9, q % N9); let t = &s.two[q]; let (x, z) = (&s.one[i], &s.one[j]); let (b2, c2) = (b.two(t, x, z), c.two(t, x, z)); [0, 1].map(|k| { let g = |o: &G4| pr(&s.pi[k], o); b.v * t[6 + k] + c.v * t[8 + k] + if k == 0 { b2 } else { c2 * tp[1] } + db[i] * g(&z.e) + db[j] * g(&x.e) + dc[i] * g(&z.et) + dc[j] * g(&x.et) }) }).collect();
            let ev: Vec<G4> = s.one.iter().enumerate().map(|(i, x)| std::array::from_fn(|m| std::array::from_fn(|n| b.v * x.e[m][n] + c.v * x.et[m][n] + dc[i] * s.t[m][n] + if m == n { db[i] } else { J::default() }))).collect(); let uv: Vec<V4> = ev.iter().map(|m| mv(m, &e)).collect(); let half = [(b.p + b.q) * 0.5, (c.p + c.q) * tp[1] * 0.5]; let pe: Vec<[J; 2]> = ev.iter().map(|m| [0, 1].map(|k| pr(&s.pi[k], m))).collect();
            for (x, (dd, rest)) in self.sites.iter().zip(d.d.iter().zip(&d.rest)) { let ((h, _), hj) = self.weyl(x, b.v, c.v, &s.t, ep)?; let rz = x.z.sqrt();
                // u_i = sqrt(z)/2 E_i e; sums over j with D_ij
                let mut t = [J::default(); 2]; let mut v = [J::default(); 2]; let pj: [J; 2] = [0, 1].map(|k| pr(&s.pi[k], &hj)); let hu: Vec<J> = uv.iter().map(|u| dot(&h, u)).collect(); let hju: Vec<V4> = uv.iter().map(|u| tv(&hj, u)).collect(); let eh: Vec<V4> = ev.iter().map(|m| tv(m, &h)).collect();
                for i in 0..N9 { let (mut su, mut sh, mut se, mut sg) = ([J::default(); 4], J::default(), [J::default(); 4], [J::default(); 4]); for j in 0..N9 { let q = dd[si][i][j]; if q == J::default() { continue; } for k in 0..2 { t[k] = t[k] + q * two[N9 * i + j][k]; } sh = sh + q * hu[j]; for m in 0..4 { su[m] = su[m] + q * uv[j][m]; se[m] = se[m] + q * eh[j][m]; sg[m] = sg[m] + q * hju[j][m]; } } let etu = tv(&ev[i], &su);
                    for k in 0..2 { let p = &s.pi[k]; let bi = |a: &V4, b: &V4| { let mut o = J::default(); for m in 0..4 { for n in 0..4 { if p[m][n] != 0. { o = o + a[m] * b[n] * p[m][n]; } } } o }; v[k] = v[k] + pe[i][k] * sh * rz + bi(&uv[i], &sg) * (0.5 * x.z) + bi(&uv[i], &se) * rz - pj[k] * dot(&uv[i], &su) * (0.25 * x.z) - bi(&h, &etu) * rz; } }
                for k in 0..2 { o[k] = o[k] + (t[k] * 0.5 + *rest * half[k] - v[k]) * (x.w * s.w); } } }
        Some([o[0].0[3], o[0].0[5], o[1].0[4] / sp.p.sqrt()])
    }
    /// Loops: V, V_q; W and W_q, W_T of the scalar; the same for Weyl. e = [eF, eP, eA].
    pub fn loops(&self, sp: &Spot, d: &Prop, u: &Loc, e: &[f64; 3]) -> Option<[f64; 8]> { let m = self.matter(sp, u, e)?; let (a, b) = (self.scalar(sp, d, &u.a, e[0])?, self.spinor(sp, d, &u.b, e[1])?); let k = self.k; Some([d.v.0[0] + k * m.0[0], d.v.0[2] + k * m.0[2], k * a[0], k * a[1], k * a[2], k * b[0], k * b[1], k * b[2]]) }
}
/// Closure of the next order, exact at p = 0: Local - F_qq = F_pp, C_q = C_p at the same point; Zero - their values at p = 0; Slope - F_qq = F_pp(0) + F_pq(p) - F_pq(0), C_q = C_p(0).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Tail { Local, Zero, Slope }
pub const NF: usize = 8;
/// Functions at the nodes p (the first is zero): l/p, l_q, A, A_q, C, B, B_q, D; eta = [eF, eP, eA].
#[derive(Clone)]
pub struct Sol { pub p: Vec<f64>, pub f: Vec<[f64; NF]>, pub eta: [f64; 3], pub err: f64 }
pub struct Net { spots: Vec<Spot>, /** nodes and weights of the first and second derivative */ w: Vec<([usize; 3], [f64; 3], [f64; 3])>, pub p: Vec<f64>, pub tail: Tail, /** share of the flow equations in l_q; A_q, B_q; C, D - the rest is the former closure l_q = l_p, A_q = A_p, C = ct A_p */ pub lam: [f64; 3], pub ct: [f64; 2], /** sign at closure */ pub sg: f64 }
const PZ: f64 = 1e-6; // instead of p = 0
impl Net {
    pub fn new(n: &Near, p1: f64, pm: f64, m: usize, tail: Tail) -> Net {
        let h = (pm / p1).ln() / (m - 1) as f64; let mut p = vec![0.]; p.extend((0..m).map(|i| p1 * (h * i as f64).exp())); let k = p.len();
        // three points: exact for quadratic polynomials in p; beyond the far end the function is linear in ln p
        let w = (0..k).map(|i| { let three = |a: f64, b: f64, c: f64, x: f64| { let l = |u: f64, v: f64, w: f64| ((2. * x - v - w) / ((u - v) * (u - w)), 2. / ((u - v) * (u - w))); [l(a, b, c), l(b, a, c), l(c, a, b)] }; let j = i.clamp(1, k - 2); if i + 1 < k { let t = three(p[j - 1], p[j], p[j + 1], p[i]); ([j - 1, j, j + 1], t.map(|x| x.0), t.map(|x| x.1)) } else { let t = three(p[i - 1], p[i], p[i] * h.exp(), p[i]); ([i - 2, i - 1, i], [0., t[0].0 - t[2].0, t[1].0 + 2. * t[2].0], [0., t[0].1 - t[2].1, t[1].1 + 2. * t[2].1]) } }).collect();
        Net { spots: p.iter().map(|x| n.spot(x.max(PZ))).collect(), w, p, tail, lam: [1.; 3], ct: [0.4, 0.6], sg: 1. }
    }
    /// Functions and derivatives at a node: [F, F_p, F_pp].
    fn der(&self, s: &Sol, i: usize) -> [[f64; 3]; NF] { let (j, a, b) = &self.w[i]; std::array::from_fn(|k| [s.f[i][k], (0..3).map(|q| a[q] * s.f[j[q]][k]).sum(), (0..3).map(|q| b[q] * s.f[j[q]][k]).sum()]) }
    fn loc(&self, p: f64, d: &[[f64; 3]; NF], z: &[[f64; 3]; NF]) -> Loc {
        let pp = |d: &[f64; 3]| 2. * d[1] + p * d[2]; let t = self.tail; let tail = |f: f64, f0: f64, s: f64, s0: f64| match t { Tail::Local => f, Tail::Zero => f0, Tail::Slope => f0 + s - s0 }; let c = |d: &[f64; 3], z: &[f64; 3]| if t == Tail::Local { d[1] } else { z[1] };
        let g = |k: usize| [d[k][0], d[k][1], d[k][2], d[k + 1][0], d[k + 1][1], d[k + 1][2], tail(d[k][2], z[k][2], d[k + 1][1], z[k + 1][1]), d[k + 2][0], d[k + 2][1], d[k + 2][2], c(&d[k + 2], &z[k + 2])];
        Loc { l: [d[0][0] + p * d[0][1], pp(&d[0]), d[1][0], d[1][1], d[1][2], tail(pp(&d[0]), 2. * z[0][1], d[1][1], z[1][1])], a: g(2), b: g(5) }
    }
    /// Eight equations of a node at given loops.
    fn eqs(&self, p: f64, d: &[[f64; 3]; NF], e: &[f64; 3], v: &[f64; 8]) -> [f64; NF] { let k = 4. + e[2]; let q = p.max(PZ); let row = |i: usize, dim: f64, w: f64| dim * d[i][0] + k * p * d[i][1] + w; let old = self.closure(p, d); let mix = |j: usize, i: usize, x: f64| self.lam[j] * x + (1. - self.lam[j]) * self.sg * old[i]; [k * (d[0][0] + p * d[0][1]) - 4. * d[0][0] + v[0] / q, mix(0, 0, row(1, e[2], v[1])), row(2, e[0], v[2]), mix(1, 1, row(3, e[0] + k, v[3])), mix(2, 2, row(4, e[0] + k, v[4])), row(5, e[1], v[5]), mix(1, 3, row(6, e[1] + k, v[6])), mix(2, 4, row(7, e[1] + k, v[7]))] }
    /// Former closure: l_q - l_p, A_q - A_p, C - ct A_p, B_q - B_p, D - ct B_p.
    fn closure(&self, p: f64, d: &[[f64; 3]; NF]) -> [f64; 5] { [d[1][0] - d[0][0] - p * d[0][1], d[3][0] - d[2][1], d[4][0] - self.ct[0] * d[2][1], d[6][0] - d[5][1], d[7][0] - self.ct[1] * d[5][1]] }
    /// At zero, smoothness instead of equations: the value at p = 0 is the quadratic continuation of nodes 1..3; otherwise a false layer gets through.
    fn ext(&self) -> [f64; 3] { let q = &self.p; [(1, 2, 3), (2, 1, 3), (3, 1, 2)].map(|(a, b, c)| q[b] * q[c] / ((q[a] - q[b]) * (q[a] - q[c]))) }
    fn node(&self, n: &Near, s: &Sol, i: usize) -> Option<[f64; NF]> { if i == 0 { let e = self.ext(); return Some(std::array::from_fn(|k| s.f[0][k] - (0..3).map(|j| e[j] * s.f[j + 1][k]).sum::<f64>())); } let (d, z) = (self.der(s, i), self.der(s, 0)); let u = self.loc(self.p[i], &d, &z); let sp = &self.spots[i]; Some(self.eqs(self.p[i], &d, &s.eta, &n.loops(sp, &n.prop(sp, &u.l, s.eta[2])?, &u, &s.eta)?)) }
    fn residual(&self, n: &Near, s: &Sol) -> Option<Vec<f64>> { let v = both(self.p.len(), &|i| self.node(n, s, i))?; let mut o: Vec<f64> = v.into_iter().flatten().collect(); o.extend([0, 2, 5].map(|k| s.f[0][k] - 1.)); o.iter().all(|x| x.is_finite()).then_some(o) }
    /// Scale of the residual rows: the terms of A_q can be of order 10^4, and the residual does not drop below their rounding.
    fn scale(&self, s: &Sol) -> Vec<f64> { let k = 4. + s.eta[2]; let mut o = vec![]; for i in 0..self.p.len() { let d = self.der(s, i); o.extend((0..NF).map(|j| if i == 0 { 1. + d[j][0].abs() } else { 1. + k * (d[j][0].abs() + self.p[i] * d[j][1].abs()) })); } o.extend([1.; 3]); o }
    /// Matrix of derivatives of the residual, by rows.
    fn jacobian(&self, n: &Near, s: &Sol) -> Option<Vec<f64>> {
        let m = self.p.len(); let nu = NF * m + 3; let z = self.der(s, 0); let rows = both(m, &|i| -> Option<Vec<f64>> {
            let mut o = vec![0.; NF * nu]; if i == 0 { let e = self.ext(); for r in 0..NF { o[r * nu + r] = 1.; for j in 0..3 { o[r * nu + NF * (j + 1) + r] = -e[j]; } } return Some(o); } let p = self.p[i]; let d = self.der(s, i); let u = self.loc(p, &d, &z); let sp = &self.spots[i]; let pr = n.prop(sp, &u.l, s.eta[2])?; let v0 = n.loops(sp, &pr, &u, &s.eta)?; let k = n.k; let q = p.max(PZ);
            // loops from local data: l - everything anew, A and B - only their own
            let st = |x: f64| 1e-6 * (x.abs() + 1. / (1. + p)); let mut gl = [[0.; 6]; 8]; for c in 0..6 { let mut w = u; let h = st(u.l[c]); w.l[c] += h; let v = n.loops(sp, &n.prop(sp, &w.l, s.eta[2])?, &w, &s.eta)?; for r in 0..8 { gl[r][c] = (v[r] - v0[r]) / h; } }
            let mut ga = [[0.; 11]; 8]; let mut gb = ga; let m0 = n.matter(sp, &u, &s.eta)?; for c in 0..11 { for (side, g) in [(0, &mut ga), (1, &mut gb)] { let mut w = u; let x = if side == 0 { &mut w.a } else { &mut w.b }; let h = st(x[c]); x[c] += h; if matches!(c, 0 | 3 | 7) { let v = n.matter(sp, &w, &s.eta)?; g[0][c] = k * (v.0[0] - m0.0[0]) / h; g[1][c] = k * (v.0[2] - m0.0[2]) / h; } let (y, at) = if side == 0 { (n.scalar(sp, &pr, &w.a, s.eta[0])?, 2) } else { (n.spinor(sp, &pr, &w.b, s.eta[1])?, 5) }; for r in 0..3 { g[at + r][c] = (k * y[r] - v0[at + r]) / h; } } }
            let r0 = self.eqs(p, &d, &s.eta, &v0); for c in 0..3 { let mut e = s.eta; e[c] += 1e-6; let v = n.loops(sp, &n.prop(sp, &u.l, e[2])?, &u, &e)?; let r = self.eqs(p, &d, &e, &v); for w in 0..NF { o[w * nu + NF * m + c] = (r[w] - r0[w]) / 1e-6; } }
            // chain: functions and their derivatives at this node (at = i) and at zero (closure)
            let base = self.loc(p, &d, &z); for f in 0..NF { for c in 0..3 { for far in [false, true] { if far && self.tail == Tail::Local { continue; } let (mut d1, mut z1) = (d, z); if far { z1[f][c] += 1. } else { d1[f][c] += 1. } let w = self.loc(p, &d1, &z1); let mut g = [0.; 8]; for r in 0..8 { for x in 0..6 { g[r] += gl[r][x] * (w.l[x] - base.l[x]); } for x in 0..11 { g[r] += ga[r][x] * (w.a[x] - base.a[x]) + gb[r][x] * (w.b[x] - base.b[x]); } }
                g[0] /= q; for (w, j) in [(1, 0), (3, 1), (4, 2), (6, 1), (7, 2)] { g[w] *= self.lam[j]; } let mut own = [0.; NF]; if !far { let kk = 4. + s.eta[2]; let e = &s.eta; own[f] = match (c, f) { (0, 0) => kk - 4., (0, 1) => e[2], (0, 2) => e[0], (0, 3 | 4) => e[0] + kk, (0, 5) => e[1], (0, _) => e[1] + kk, (1, _) => kk * p, _ => 0. }; for (w, j) in [(1, 0), (3, 1), (4, 2), (6, 1), (7, 2)] { own[w] *= self.lam[j]; } let (x, y) = (self.closure(p, &d1), self.closure(p, &d)); for (i, (w, j)) in [(1, 0), (3, 1), (4, 2), (6, 1), (7, 2)].into_iter().enumerate() { own[w] += (1. - self.lam[j]) * self.sg * (x[i] - y[i]); } }
                let (j, a, b) = &self.w[if far { 0 } else { i }]; for r in 0..NF { let y = g[r] + own[r]; if y == 0. { continue; } if c == 0 { o[r * nu + NF * if far { 0 } else { i } + f] += y; } else { for t in 0..3 { o[r * nu + NF * j[t] + f] += y * if c == 1 { a[t] } else { b[t] }; } } } } } }
            Some(o) })?;
        let mut a: Vec<f64> = rows.into_iter().flatten().collect(); for k in [0, 2, 5] { let mut r = vec![0.; nu]; r[k] = 1.; a.extend(r); } Some(a)
    }
    /// Newton; if a step fails, the residual of the start is removed in parts. The matrix is recomputed only when with the previous one the residual falls by less than a factor of 4.
    pub fn solve(&self, n: &Near, start: &Sol, log: bool) -> Option<Sol> {
        let nu = NF * self.p.len() + 3; let mut s = start.clone(); let r0 = self.residual(n, &s)?; let norm = |r: &[f64], t: f64, sc: &[f64]| r.iter().zip(&r0).zip(sc).map(|((x, y), c)| (x - (1. - t) * y).abs() / c).fold(0., f64::max); let mut r = r0.clone(); let (mut t, mut dt) = (0f64, 1f64); let mut done = (s.clone(), r.clone());
        while t < 1. { let to = (t + dt).min(1.); let mut ok = false; let mut lu: Option<Lu> = None; let mut fresh = false; for _ in 0..40 { let sc = self.scale(&s); let e = norm(&r, to, &sc); if e < 1e-8 { ok = true; break; } if lu.is_none() { lu = Lu::new(self.jacobian(n, &s)?, nu); fresh = true; } let l = match &lu { Some(l) => l, None => break }; let b: Vec<f64> = r.iter().zip(&r0).map(|(x, y)| (1. - to) * y - x).collect(); let dx = l.solve(&b);
                let mut f = 1.; let mut hit = None; while f > 0.03 { let mut v = s.clone(); for (i, x) in v.f.iter_mut().flatten().chain(v.eta.iter_mut()).enumerate() { *x += f * dx[i]; } if v.eta[2] > -3.9 { if let Some(q) = self.residual(n, &v) { let y = norm(&q, to, &sc); if y < e * (1. - 0.3 * f) { hit = Some((v, q, y)); break; } } } if !fresh { break; } f *= 0.5; }
                match hit { Some((v, q, y)) => { if y > 0.25 * e { lu = None; } s = v; r = q; fresh = false; } None => { if fresh { break; } lu = None; } } }
            if ok { t = to; dt *= 2.; done = (s.clone(), r.clone()); if log && t < 1. { println!("      residual fraction {t:.3}: eta {:.4?}", s.eta); } } else { (s, r) = done.clone(); dt *= 0.4; if dt < 0.01 { if log { println!("      stop at fraction {t:.3}, eta {:.4?}", s.eta); } return None; } } }
        s.err = norm(&r, 1., &self.scale(&s)); Some(s)
    }
    pub fn guess(&self, l2: f64, ea: f64) -> Sol { let g = 4. / (4. + ea) - 1.; Sol { p: self.p.clone(), f: self.p.iter().map(|p| { let f = (1. + l2 * p / g).powf(g); let d = f + p * l2 * (1. + l2 * p / g).powf(g - 1.); [f, d, 1., 0., 0., 1., 0., 0.] }).collect(), eta: [0., 0., ea], err: f64::NAN } }
    /// Fractions that used to set the closure, at a node: th1 = (l_q - 1)/(l_p - 1); C/A_p; (A_q - mu)/(A_p - mu) and A_q/A_p; the same for B.
    pub fn theta(&self, s: &Sol, i: usize) -> [f64; 7] { let (d, z) = (self.der(s, i), self.der(s, 0)); let lp = d[0][0] + self.p[i] * d[0][1]; let g = |k: usize| [d[k + 2][0] / d[k][1], (d[k + 1][0] - z[k][1]) / (d[k][1] - z[k][1]), d[k + 1][0] / d[k][1]]; let (a, b) = (g(2), g(5)); [(d[1][0] - 1.) / (lp - 1.), a[0], a[1], a[2], b[0], b[1], b[2]] }
    /// Slopes at zero: l_pp, l_pq, mu, A_q(0), C(0), tau, B_q(0), D(0), l_q(0).
    pub fn slopes(&self, s: &Sol) -> [f64; 9] { let z = self.der(s, 0); [2. * z[0][1], z[1][1], z[2][1], z[3][0], z[4][0], z[5][1], z[6][0], z[7][0], z[1][0]] }
}
/// L U decomposition with row pivoting.
struct Lu { a: Vec<f64>, p: Vec<usize>, n: usize }
impl Lu {
    fn new(mut a: Vec<f64>, n: usize) -> Option<Lu> { let mut p: Vec<usize> = (0..n).collect(); for k in 0..n { let q = (k..n).max_by(|x, y| a[x * n + k].abs().total_cmp(&a[y * n + k].abs()))?; if a[q * n + k] == 0. || !a[q * n + k].is_finite() { return None; } if q != k { p.swap(q, k); for j in 0..n { a.swap(q * n + j, k * n + j); } } let (top, low) = a.split_at_mut((k + 1) * n); let row = &top[k * n..]; for v in low.chunks_mut(n) { if v[k] == 0. { continue; } let f = v[k] / row[k]; v[k] = f; for (x, y) in v[k + 1..].iter_mut().zip(&row[k + 1..]) { *x -= f * y; } } } Some(Lu { a, p, n }) }
    fn solve(&self, b: &[f64]) -> Vec<f64> { let n = self.n; let mut x: Vec<f64> = self.p.iter().map(|i| b[*i]).collect(); for i in 0..n { x[i] -= (0..i).map(|j| self.a[i * n + j] * x[j]).sum::<f64>(); } for i in (0..n).rev() { x[i] = (x[i] - (i + 1..n).map(|j| self.a[i * n + j] * x[j]).sum::<f64>()) / self.a[i * n + i]; } x }
}
/// e T e.
fn quad(t: &G4) -> J { let mut o = J::default(); for m in 0..4 { for n in 0..4 { o = o + t[m][n] * (DIR[m] * DIR[n]); } } o }
/// Rate ln k minus the same for the free one: k0'/k0. The answer is in the first three numbers.
fn log_rate(k: J, k0: f64, r0: f64) -> J { let l = J([k.0[3], k.0[4], k.0[5], 0., 0., 0.]) * J([k.0[0], k.0[1], k.0[2], 0., 0., 0.]).inv(); l - J::n(r0 / k0) }
/// Inverse: first at s = 0 and without the rate, then a series. Exactly one negative direction - the scalar h.
fn inverse(m: &[[J; N9]; N9]) -> Option<[[J; N9]; N9]> {
    let mut l = [[0.; N9]; N9]; let mut di = [0.; N9]; let mut neg = 0; for j in 0..N9 { let mut x = m[j][j].0[0]; for k in 0..j { x -= l[j][k] * l[j][k] * di[k]; } if x < 0. { neg += 1; } if x == 0. || !x.is_finite() { return None; } di[j] = x; l[j][j] = 1.; for i in j + 1..N9 { let mut y = m[i][j].0[0]; for k in 0..j { y -= l[i][k] * l[j][k] * di[k]; } l[i][j] = y / x; } } if neg != 1 { return None; }
    let mut n = [[0.; N9]; N9]; for j in 0..N9 { n[j][j] = 1.; for i in j + 1..N9 { n[i][j] = -(j..i).map(|k| l[i][k] * n[k][j]).sum::<f64>(); } } let d0: [[f64; N9]; N9] = std::array::from_fn(|i| std::array::from_fn(|j| (i.max(j)..N9).map(|k| n[k][i] * n[k][j] / di[k]).sum()));
    // D = D0 - D0 R D, R is the remainder; three steps give all orders up to s^2 and the rate
    let mut a = [[J::default(); N9]; N9]; for i in 0..N9 { for j in 0..N9 { let mut x = J::default(); for k in 0..N9 { let mut r = m[k][j]; r.0[0] = 0.; x = x - r * d0[i][k]; } a[i][j] = x; } }
    let base: [[J; N9]; N9] = std::array::from_fn(|i| std::array::from_fn(|j| J::n(d0[i][j]))); let mut d = base; for _ in 0..3 { let mut y = base; for i in 0..N9 { for k in 0..N9 { if a[i][k] == J::default() { continue; } for j in 0..N9 { y[i][j] = y[i][j] + a[i][k] * d[k][j]; } } } d = y; } Some(d)
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Order F^2 of C, D, A_q, B_q and F^4 of l, l_q against exact fractions: f1..f4, m1, m2, t1, t2 separately.
    #[test]
    fn table() {
        let p = &points()[3]; let tr = ours(); let fl = Flow::new(&tr, &crate::table(kinds(&tr), &nodes(|z| p.legs(z), 2)), SM); let e = [0.4, 0.2, -0.6]; let n = Near::new(p, 2, SM);
        for (f1, f4, m1, m2, t1, t2) in [(0., 0., 0., 0., 0., 0.), (1.5, 0., 0., 0., 0., 0.), (0., 1.2, 0., 0., 0., 0.), (0., 0., 3., 0., 0., 0.), (0., 0., 0., 2., 0., 0.), (0., 0., 0., 0., 2., 0.), (0., 0., 0., 0., 0., 1.), (1.3, -0.4, 2., 1.5, 1., 0.5)] {
            let mut g = [0.; N]; (g[2], g[5], g[6], g[7], g[10], g[11]) = (f1, f4, m1, m2, t1, t2); let (q, _) = fl.quad(e, 0.).at(&g, 1.); let free: Vec<f64> = (0..N).map(|i| q[i] - g[i] * (4. + (0..3).map(|x| LEGS[i][x] * e[x]).sum::<f64>())).collect(); let eta = fl.eta(&g, e);
            // l = p + q + 2 f1 (p + q)^2 + 2 f4 (p - q)^2
            let (mu, tau) = (m1 + 2. * m2, t1 + 4. * t2); let at = |y: f64| { let u = Loc { l: [1. + 4. * (f1 + f4) * y, 4. * (f1 + f4), 1. + 4. * (f1 - f4) * y, 4. * (f1 - f4), 0., 4. * (f1 + f4)], a: [1. + mu * y, mu, 0., mu, 0., 0., 0., m1, 0., 0., 0.], b: [1. + tau * y, tau, 0., tau, 0., 0., 0., t1, 0., 0., 0.] }; let s = n.spot(y); n.loops(&s, &n.prop(&s, &u.l, e[2]).unwrap(), &u, &e).unwrap() };
            let (h, a, b, c) = (1e-5, at(1e-5), at(2e-5), at(3e-5)); let z = |i: usize| 3. * a[i] - 3. * b[i] + c[i]; let d = |i: usize| (-2.5 * a[i] + 4. * b[i] - 1.5 * c[i]) / h; let v2 = { let f = |v: &[f64; 8], y: f64| v[0] / y; (-2.5 * f(&a, h) + 4. * f(&b, 2. * h) - 1.5 * f(&c, 3. * h)) / h };
            // loop contributions to p^2 and 2 p q: 2 (F1 + F4) and 4 (F1 - F4), F1 = f1 + f2, F4 = f3 + f4
            let (s, r) = (free[2] + free[3], free[4] + free[5]); let got = [z(1), v2, d(1), z(2), z(3), z(4), z(5), z(6), z(7), d(2), d(5)]; let am = free[6] + 2. * free[7]; let at4 = free[10] + 4. * free[11]; let want = [-eta[2], 2. * (s + r), 4. * (s - r), -eta[0], am, free[6], -eta[1], at4, free[10], am, at4];
            for i in 0..11 { assert!((got[i] - want[i]).abs() < 1e-5 * want[i].abs() + 1e-4, "{i}: {} {} for f {f1} {f4} m {m1} {m2} t {t1} {t2}", got[i], want[i]); }
        }
    }
    /// Another notation of the same metric: order s^0 does not depend on it (T = 0), orders s and s^2 do.
    #[test]
    fn split() {
        let p = &points()[3]; let e = [0.4, 0.2, -0.6]; let u = Loc { l: [1.3, 0.9, 1.2, 0.8, 0.1, 0.7], a: [1.1, 0.5, 0.2, 0.4, 0.1, 0.1, 0.2, 0.3, 0.1, 0., 0.1], b: [1.05, 0.3, 0.1, 0.2, 0.1, 0., 0.1, 0.2, 0.1, 0., 0.1] };
        let [a, b] = [0., 0.5].map(|c| { let mut n = Near::new(p, 1, SM); n.c = c; let s = n.spot(0.4); n.loops(&s, &n.prop(&s, &u.l, e[2]).unwrap(), &u, &e).unwrap() });
        for i in [0, 2, 5] { assert!((a[i] - b[i]).abs() < 1e-9 * a[i].abs().max(1.), "{i}: {} {}", a[i], b[i]); } for i in [1, 3, 4, 6, 7] { assert!((a[i] - b[i]).abs() > 1e-3 * a[i].abs(), "{i}: {} {}", a[i], b[i]); }
    }
    /// Order s^0 at finite p and c != 0 - the same numbers as for mixed.
    #[test]
    fn base() {
        let p = &points()[3]; let e = [0.4, 0.2, -0.6]; let (l1, l2, a, a1, a2, b, b1, b2) = (1.4, 0.3, 1.6, 0.5, -0.2, 1.2, 0.2, -0.05); let mut n = Near::new(p, 2, SM); n.c = 0.4; let m = crate::mixed::Mixed::new(p, 2, SM, [0.3, 0.7], crate::mixed::Reg::Zero);
        for y in [0.05, 0.7, 3.] { let u = Loc { l: [l1, l2, l1, l2, 0., l2], a: [a, a1, a2, a1, a2, 0., a2, 0.3 * a1, 0., 0., 0.], b: [b, b1, b2, b1, b2, 0., b2, 0.7 * b1, 0., 0., 0.] }; let s = n.spot(y); let x = n.loops(&s, &n.prop(&s, &u.l, e[2]).unwrap(), &u, &e).unwrap(); let w = m.loops(y, &m.moments(y, l1, y * l2).unwrap(), &[0., l1, y * l2, a, y * a1, y * y * a2, b, y * b1, y * y * b2, e[0], e[1], e[2]]).unwrap(); for (i, j) in [(0, 0), (2, 1), (5, 2)] { assert!((x[i] - w[j]).abs() < 1e-8 * w[j].abs().max(1.), "{y} {i}: {} {}", x[i], w[j]); } }
    }
}
