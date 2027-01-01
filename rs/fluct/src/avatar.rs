//! Dimension of h from the vertex "h - two matter fields" at a constant traceless h0 and external field momentum q -> 0. Metric (1 + s H)^(1/s), H = h0 + h, regulators from the flat background.
//! Correction to the quadratic action of the field: A q^2 - B q h0 q (for a vector A F^2/4 - B F F h0 / 2). The vertex does not run: eta_h = 2 (d~A - d~B); for a splitting without violations A = B and eta_h = 0.
use crate::{fun::Basis, geom::*, hh::*};
use gamma2::{func, geo::{mm, M4}, kernel::par, num::gl};
use std::f64::consts::PI;
/// Loop point: z, angle to the h0 axis, weight, vertex rows (h0, mode i, mode j) by [w, C.., D.., m].
struct Pt { z: f64, t: f64, w: f64, v: Vec<(usize, usize, Vec<f64>)> }
/// Contraction of the point geometry. The contribution is bilinear: propagation of h (modes by class: spin 2, scalar) to unity, to the field propagation or to its square.
/// a - over one h leg [class][1, field, field^2][output], e - over two legs [pair of classes][1, field][output] as a row by [w, C.., D.., m].
#[derive(Clone)]
struct Pack { z: f64, a: [[[f64; 4]; 3]; 2], e: Vec<[[Vec<f64>; 4]; 2]>, /** d~B of the vector by classes of h legs per unit shift of the index metric in the form factor (wave::Waves::outer) */ x: [f64; 2] }
#[derive(Clone)]
pub struct Avatar { #[cfg(test)] p: std::sync::Arc<Vec<Pt>>, #[cfg(test)] s: f64, q: Vec<Pack>, m: usize }
/// Derivative conditions on eta_h: with respect to the vertex couplings [w, C.., D.., m], the denominator [m, w_T, w_S, C.., D..] at the set nodes, eta_h, the scalar and vector eta, the state p, which sets the added term to the rate (add = kin(p)[0]), the rate of the vertex couplings (zeros if there is none).
pub struct Slope { pub v: Vec<f64>, pub x: Vec<f64>, pub eta: f64, pub e: [f64; 2], pub p: Vec<f64>, pub vt: Vec<f64> }
/// Added term to the rate of the h legs (spin 2, scalar) at a given z.
pub type Add<'a> = &'a dyn Fn(f64) -> [f64; 2];
/// d~A and d~B of scalar and vector: [field][A, B].
pub type Out = [[f64; 2]; 2];
type V4 = [f64; 4];
fn tr(a: &M4, b: &M4) -> f64 { (0..16).map(|i| a[i] * b[i]).sum() }
/// F_ab for six planes.
const PL: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
fn plane(i: usize) -> M4 { let (a, b) = PL[i]; let mut m = [0.; 16]; m[4 * a + b] = 1.; m[4 * b + a] = -1.; m }
fn tp(a: &M4) -> M4 { std::array::from_fn(|i| a[4 * (i % 4) + i / 4]) }
impl Avatar {
    #[cfg(test)]
    pub fn new(b: &Basis, nr: usize, na: usize, nt: usize) -> Avatar { Avatar::to(b, 0., nr, na, false, nt) }
    /// s - the metric form; far - grid for regulator shapes with an e^(-z) tail.
    pub fn to(b: &Basis, s0: f64, nr: usize, na: usize, far: bool, nt: usize) -> Avatar {
        let one = Parts::one(s0); let mut at = vec![]; for w in [0., 0.5, 1., 1.6, 2.6, 3.8, higgs::reg::FAR][..if far { 7 } else { 5 }].windows(2) { for (r, q) in gl(nr, w[0], w[1]) { for i in 1..=na { let t = PI * i as f64 / (na + 1) as f64; at.push((r, t, q * 2. * r.powi(3) * 2. / (na + 1) as f64 * t.sin().powi(2))); } } } let n = b.z.len();
        let p = par(at.len(), nt, |i| { let (r, t, w) = at[i]; let n0 = [t.sin(), t.cos()]; let (k, m, h0) = ([0., 0., r * n0[0], r * n0[1]], modes(n0), modes([0., 1.])[5]); let z = r * r; let f: Vec<Vec<f64>> = func::table(&|z| b.raw(z), &[0., z, z], &one.list, &|_| true).iter().zip(&one.list).map(|(t, c)| b.turn(&t.iter().map(|d| func::pick(d, c.len())).collect::<Vec<_>>())).collect(); let mut v = vec![];
            for i in 0..6 { for j in 0..6 { let mut c = vec![0.; one.len()]; one.act(&[[0.; 4], [0.; 4], k.map(|x| -x), k], &[h0, [0.; 16], m[i], m[j]], &mut c, 1.); if c.iter().all(|x| x.abs() < 1e-12) { continue; } let mut o = vec![0.; 2 + 2 * n]; o[0] = c[0]; o[1 + 2 * n] = c[c.len() - 1]; for (l, f) in f.iter().enumerate() { for s in 0..2 { for (o, f) in o[1 + s * n..].iter_mut().zip(f) { *o += c[1 + 2 * l + s] * f; } } } v.push((i, j, o)); } } Pt { z, t, w, v } }); let m = 2 + 2 * n; let mut q: Vec<Pack> = vec![];
        // the propagations depend only on z, so points with the same z are added together: there are na angles
        for x in par(p.len(), nt, |i| Avatar::pack(s0, &p[i], m)) { match q.last_mut() { Some(l) if l.z == x.z => { for (l, x) in l.x.iter_mut().zip(x.x) { *l += x; } for (l, x) in l.a.iter_mut().flatten().flatten().zip(x.a.iter().flatten().flatten()) { *l += x; } for (l, x) in l.e.iter_mut().flatten().flatten().flatten().zip(x.e.iter().flatten().flatten().flatten()) { *l += x; } } _ => q.push(x) } } Avatar { #[cfg(test)] p: p.into(), #[cfg(test)] s: s0, q, m }
    }
    /// The contribution of a point is a polynomial in s of degree at most two: E = sqrt g g^-1 gives (1 + s)(1 + 2 s), the three-h vertex is linear and stands next to a linear factor. t - values at s = 0, 1/2, 1, w - their weights.
    pub fn mix(t: [&Avatar; 3], w: [f64; 3]) -> Avatar {
        let mut o = t[0].clone(); for (i, o) in o.q.iter_mut().enumerate() { let q = t.map(|t| &t.q[i]); for (c, o) in o.a.iter_mut().enumerate() { for (l, o) in o.iter_mut().enumerate() { for (k, o) in o.iter_mut().enumerate() { *o = (0..3).map(|j| w[j] * q[j].a[c][l][k]).sum(); } } }
            for (c, o) in o.e.iter_mut().enumerate() { for (l, o) in o.iter_mut().enumerate() { for (k, o) in o.iter_mut().enumerate() { for (x, o) in o.iter_mut().enumerate() { *o = (0..3).map(|j| w[j] * q[j].e[c][l][k][x]).sum(); } } } } } o
    }
    /// Contribution of a point with its weight: g - propagation of the h modes [value, rate], d - correction to it from h0, gp and ga - propagation of scalar and vector. Output: A and B of the scalar, A and B of the vector.
    /// s - the metric form: g^-1 = 1 - H + al H^2 - be H^3, sqrt g = 1 - s tr H^2 / 4 + .. (the order h0 h h of sqrt g is a number, it does not project onto the h0 form).
    fn node(s: f64, p: &Pt, g: &dyn Fn(usize) -> [f64; 2], d: &[[[f64; 2]; 6]; 6], gp: [f64; 2], ga: [f64; 2]) -> [f64; 4] {
        let h0 = modes([0., 1.])[5]; let (al, be) = (0.5 * (1. + s), (1. + s) * (1. + 2. * s) / 6.); let mut o = [[0.; 2]; 2]; let anti = |a: &M4, b: &M4| -> M4 { let (x, y) = (mm(a, b), mm(b, a)); std::array::from_fn(|i| x[i] + y[i]) };
        // quadratic form F E1 f E0 over the external plane; weights for B - the form F F h0
        let wt: Vec<Vec<f64>> = (0..6).map(|i| (0..6).map(|j| tr(&mm(&h0, &plane(i)), &plane(j))).collect()).collect(); let ww: f64 = wt.iter().flatten().map(|x| x * x).sum();
        let m = modes([p.t.sin(), p.t.cos()]); let r = p.z.sqrt(); let q = [0., 0., r * p.t.sin(), r * p.t.cos()]; 
            let hq: Vec<[f64; 4]> = m.iter().map(|m| std::array::from_fn(|a| (0..4).map(|b| m[4 * a + b] * q[b]).sum())).collect(); let mul = |m: &M4, v: &[f64; 4]| -> [f64; 4] { std::array::from_fn(|a| (0..4).map(|b| m[4 * a + b] * v[b]).sum()) }; let out = |a: &[f64; 4], b: &[f64; 4]| -> M4 { std::array::from_fn(|i| a[i / 4] * b[i % 4]) }; let q0: f64 = { let x = mul(&h0, &q); (0..4).map(|i| x[i] * q[i]).sum() };
            // scalar: matrix next to q q of order 0 (trace / 4) and 1 (contraction with h0)
            let (mut s0, mut s1) = (0., 0.); let rate = |a: [f64; 2], b: [f64; 2]| a[1] * b[0] + a[0] * b[1];
            for i in 0..6 { let hh = mm(&m[i], &m[i]); let gi = g(i); let (th, t0) = (hh[0] + hh[5] + hh[10] + hh[15], tr(&h0, &m[i])); s0 += (al - s) * gi[1] * th; let c: M4 = { let (x, y, z) = (mm(&h0, &hh), mm(&mm(&m[i], &h0), &m[i]), mm(&hh, &h0)); std::array::from_fn(|i| x[i] + y[i] + z[i]) }; s1 -= gi[1] * be * tr(&c, &h0); s1 += gi[1] * s * (0.25 * th * tr(&h0, &h0) + 0.5 * t0 * t0); // sqrt g: for h h onto -h0 and for h0 h onto -h
                let u = hq[i]; let y: [f64; 4] = { let y = mul(&anti(&h0, &m[i]), &q); std::array::from_fn(|k| 2. * al * y[k] - s * t0 * q[k]) }; s0 -= rate(gi, gp) * u.iter().map(|x| x * x).sum::<f64>(); s1 += rate(gi, gp) * 0.5 * (tr(&out(&u, &y), &h0) + tr(&out(&y, &u), &h0)); // -(h - al {h0, h} + s tr(h0 h) / 2)(..)
                let g2 = [gp[0] * gp[0], 2. * gp[0] * gp[1]]; s1 -= rate(gi, g2) * q0 * tr(&out(&u, &u), &h0);
                for j in 0..6 { let dij = d[i][j]; if dij[1] == 0. && dij[0] == 0. { continue; } s1 += al * dij[1] * tr(&mm(&m[i], &m[j]), &h0); s1 -= rate(dij, gp) * tr(&out(&hq[i], &hq[j]), &h0); } }
            o[0][0] += p.w * s0 / 4.; o[0][1] -= p.w * s1;
            // vector: E = 1 - h0 - h + al ({h0, h} + h h) - be (h0 h h + ..); action sqrt g E_ac E_bd F_ab F_cd / 4, Feynman gauge from the background
            let fs: Vec<M4> = (0..4).map(|e| std::array::from_fn(|i| q[i / 4] * (i % 4 == e) as u8 as f64 - q[i % 4] * (i / 4 == e) as u8 as f64)).collect(); let form = |x: &M4, y: &M4, f: &M4, g: &M4| tr(&mm(&mm(x, f), &tp(y)), g); // x_ac f_cd y_bd g_ab
            let id: M4 = gamma2::geo::ID; let mut q0f = [[0.; 6]; 6]; let mut q1f = [[0.; 6]; 6]; let pl: Vec<M4> = (0..6).map(plane).collect();
            // correction to the photon propagation: dG = -G dK G, dK_ef = -(h0 f f) twice by 1/4 x 2
            let dk: Vec<Vec<f64>> = (0..4).map(|e| (0..4).map(|f| -form(&h0, &id, &fs[e], &fs[f])).collect()).collect();
            let w0: Vec<Vec<[f64; 4]>> = (0..6).map(|i| pl.iter().map(|f| std::array::from_fn(|e| -form(&m[i], &id, &fs[e], f))).collect()).collect();
            let w1: Vec<Vec<[f64; 4]>> = (0..6).map(|i| { let y = anti(&h0, &m[i]).map(|x| al * x); let v = -0.25 * s * tr(&h0, &m[i]); pl.iter().map(|f| std::array::from_fn(|e| form(&y, &id, &fs[e], f) + form(&m[i], &h0, &fs[e], f) + v * form(&id, &id, &fs[e], f))).collect() }).collect();
            for i in 0..6 { let gi = g(i); let hh = mm(&m[i], &m[i]); let c: M4 = { let (x, y, z) = (mm(&h0, &hh), mm(&mm(&m[i], &h0), &m[i]), mm(&hh, &h0)); std::array::from_fn(|i| -(x[i] + y[i] + z[i]) * be) }; let (vh, v0) = (-0.25 * s * tr(&m[i], &m[i]), -0.5 * s * tr(&h0, &m[i])); let half = hh.map(|x| al * x); let ah = anti(&h0, &m[i]).map(|x| al * x);
                for a in 0..6 { for b in 0..6 { let (f, h) = (&pl[a], &pl[b]); q0f[a][b] += gi[1] * 0.25 * (2. * form(&half, &id, f, h) + form(&m[i], &m[i], f, h) + vh * form(&id, &id, f, h)); q1f[a][b] += gi[1] * 0.25 * (2. * form(&c, &id, f, h) - 2. * form(&half, &h0, f, h) - 2. * form(&m[i], &ah, f, h) - 2. * vh * form(&h0, &id, f, h) - 2. * v0 * form(&m[i], &id, f, h));
                    let s = |x: &[f64; 4], y: &[f64; 4]| (0..4).map(|e| x[e] * y[e]).sum::<f64>(); let c = 0.5 * rate(gi, ga); q0f[a][b] -= c * s(&w0[i][a], &w0[i][b]); q1f[a][b] -= c * (s(&w0[i][a], &w1[i][b]) + s(&w1[i][a], &w0[i][b]));
                    let g2 = [ga[0] * ga[0], 2. * ga[0] * ga[1]]; let mut t = 0.; for e in 0..4 { for f in 0..4 { t += w0[i][a][e] * dk[e][f] * w0[i][b][f]; } } q1f[a][b] += 0.5 * rate(gi, g2) * t;
                    for j in 0..6 { let dij = d[i][j]; if dij[0] == 0. && dij[1] == 0. { continue; } q1f[a][b] += 0.25 * dij[1] * (2. * al * form(&mm(&m[i], &m[j]), &id, f, h) + form(&m[i], &m[j], f, h)) - 0.5 * rate(dij, ga) * s(&w0[i][a], &w0[j][b]); } } } }
            // F^2/4 on the plane = 1/2; B: projection onto the form -F F h0 / 2
            o[1][0] += p.w * (0..6).map(|a| q0f[a][a]).sum::<f64>() / 6. * 2.; o[1][1] += p.w * -2. * (0..6).flat_map(|a| (0..6).map(move |b| (a, b))).map(|(a, b)| q1f[a][b] * wt[a][b]).sum::<f64>() / ww;
        [o[0][0], o[0][1], o[1][0], o[1][1]]
    }
    /// w w exchange of the vector, with h0 in the field index between the vertices: 1/2 w h0 w with F F h0. The vertices are first order in h, so it does not depend on the metric form.
    fn tilt(p: &Pt) -> [f64; 2] {
        let h0 = modes([0., 1.])[5]; let r = p.z.sqrt(); let q = [0., 0., r * p.t.sin(), r * p.t.cos()]; let pl: Vec<M4> = (0..6).map(plane).collect(); let wt = |a: usize, b: usize| tr(&mm(&h0, &pl[a]), &pl[b]); let ww: f64 = (0..36).map(|i| wt(i / 6, i % 6).powi(2)).sum(); let mut o = [0.; 2];
        let fs: Vec<M4> = (0..4).map(|e| std::array::from_fn(|i| q[i / 4] * (i % 4 == e) as u8 as f64 - q[i % 4] * (i / 4 == e) as u8 as f64)).collect();
        for (i, m) in modes([p.t.sin(), p.t.cos()]).iter().enumerate() { let w: Vec<V4> = pl.iter().map(|f| std::array::from_fn(|e| -tr(&mm(m, &fs[e]), f))).collect(); for a in 0..6 { let y: V4 = std::array::from_fn(|e| (0..4).map(|f| h0[4 * e + f] * w[a][f]).sum()); for b in 0..6 { o[(i == 5) as usize] -= p.w / ww * wt(a, b) * (0..4).map(|e| y[e] * w[b][e]).sum::<f64>(); } } } o
    }
    /// The same as run, for fields with form factors: leg(z) - [scalar, vector] x [g, -dg/dX, zeta' R^2 / (F + R)^2] x [value, rate] (wave::Waves::outer). Without form factors these are 1 / P, 1 / P^2, 0.
    pub fn waves(&self, v: &[f64], k: Kin, a: impl Into<Reg>, eta: f64, leg: &dyn Fn(f64) -> [[[f64; 2]; 3]; 2]) -> Out {
        let a = a.into(); assert_eq!(v.len(), self.m); let mut o = [0.; 4]; let rate = |a: [f64; 2], b: [f64; 2]| a[1] * b[0] + a[0] * b[1];
        for q in &self.q { let g = Avatar::legs(q.z, k, &|_| [0.; 2], a, eta, 0., 0.).0; let x = leg(q.z);
            for c in 0..2 { for (i, o) in o.iter_mut().enumerate() { let x = &x[i / 2]; *o += q.a[c][0][i] * g[c][1] + q.a[c][1][i] * rate(g[c], x[0]) + q.a[c][2][i] * rate(g[c], x[1]); } o[3] += q.x[c] * rate(g[c], x[1][2]); }
            for (c, e) in q.e.iter().enumerate() { let (a, b) = (g[c / 2], g[(c + 1) / 2]); let r = [-a[0] * b[0], -rate(a, b)]; for (i, o) in o.iter_mut().enumerate() { *o += sum(&e[0][i], v) * r[1] + sum(&e[1][i], v) * rate(r, x[i / 2][0]); } } }
        let o = o.map(|x| x / (16. * PI * PI)); [[o[0], o[1]], [o[2], o[3]]]
    }
    fn pack(s: f64, p: &Pt, m: usize) -> Pack {
        let zero = [[[0.; 2]; 6]; 6]; let mut a = [[[0.; 4]; 3]; 2]; for c in 0..2 { let f = |x: f64| Avatar::node(s, p, &|i| [0., ((i == 5) as usize == c) as u8 as f64], &zero, [x, 0.], [x, 0.]); let (z, u, v) = (f(0.), f(1.), f(-1.)); for k in 0..4 { a[c][0][k] = z[k]; a[c][1][k] = 0.5 * (u[k] - v[k]); a[c][2][k] = 0.5 * (u[k] + v[k]) - z[k]; } }
        let mut e: Vec<[[Vec<f64>; 4]; 2]> = (0..3).map(|_| [0, 1].map(|_| [0; 4].map(|_| vec![0.; m]))).collect(); for (i, j, row) in &p.v { let mut d = zero; d[*i][*j] = [0., 1.]; let f = |x: f64| Avatar::node(s, p, &|_| [0.; 2], &d, [x, 0.], [x, 0.]); let (z, u) = (f(0.), f(1.)); let o = &mut e[(*i == 5) as usize + (*j == 5) as usize]; for k in 0..4 { for (t, r) in row.iter().enumerate() { o[0][k][t] += z[k] * r; o[1][k][t] += (u[k] - z[k]) * r; } } } Pack { z: p.z, a, e, x: Avatar::tilt(p) }
    }
    /// v - vertex couplings [w, C.., D.., m], k and eta - h propagator; ephi, ea - field eta in their regulators.
    #[cfg(test)]
    pub fn run(&self, v: &[f64], k: Kin, a: impl Into<Reg>, eta: f64, ephi: f64, ea: f64) -> Out { self.run_by(v, None, k, &|_| [0.; 2], a, eta, ephi, ea) }
    /// The same with the added term add to the rate of the h legs and with the rate vt of the vertex couplings.
    #[allow(clippy::too_many_arguments)]
    pub fn run_by(&self, v: &[f64], vt: Option<&[f64]>, k: Kin, add: Add, a: impl Into<Reg>, eta: f64, ephi: f64, ea: f64) -> Out {
        let a = a.into(); debug_assert_eq!(v.len(), self.m); let mut o = [0.; 4]; for q in &self.q { let (g, gp, ga) = Avatar::legs(q.z, k, add, a, eta, ephi, ea); let x: [[[f64; 2]; 2]; 2] = [gp, ga].map(|m| [m, [m[0] * m[0], 2. * m[0] * m[1]]]); let rate = |a: [f64; 2], b: [f64; 2]| a[1] * b[0] + a[0] * b[1];
            for c in 0..2 { for (i, o) in o.iter_mut().enumerate() { let x = &x[i / 2]; *o += q.a[c][0][i] * g[c][1] + q.a[c][1][i] * rate(g[c], x[0]) + q.a[c][2][i] * rate(g[c], x[1]); } }
            for (c, e) in q.e.iter().enumerate() { let (a, b) = (g[c / 2], g[(c + 1) / 2]); let r = [-a[0] * b[0], -rate(a, b)]; for (i, o) in o.iter_mut().enumerate() { *o += crate::hh::sum(&e[0][i], v) * r[1] + crate::hh::sum(&e[1][i], v) * rate(r, x[i / 2][0]); if let Some(v) = vt { *o += r[0] * (crate::hh::sum(&e[0][i], v) + crate::hh::sum(&e[1][i], v) * x[i / 2][0][0]); } } } }
        let o = o.map(|x| x / (16. * PI * PI)); [[o[0], o[1]], [o[2], o[3]]]
    }
    /// Derivatives of w[0] eta_h(scalar) + w[1] eta_h(vector) with respect to all arguments of run in one reverse pass; k - the denominator on set b.
    pub fn slope(&self, b: &Basis, v: &[f64], vt: Option<&[f64]>, k: Kin, add: Add, a: impl Into<Reg>, eta: f64, ephi: f64, ea: f64, w: [f64; 2]) -> Slope {
        let a = a.into(); let n = b.z.len(); debug_assert_eq!(v.len(), self.m); let w: [f64; 4] = std::array::from_fn(|i| w[i / 2] * if i % 2 == 0 { 2. } else { -2. } / (16. * PI * PI)); let rate = |a: [f64; 2], b: [f64; 2]| a[1] * b[0] + a[0] * b[1];
        let mut o = Slope { v: vec![0.; self.m], x: vec![0.; 3 + 2 * n], eta: 0., e: [0.; 2], p: vec![0.; 3 + 2 * n], vt: vec![0.; self.m] }; let (mut rc, mut rd) = (vec![0.; n], vec![0.; n]); let mut rp = [rd.clone(), rc.clone()];
        for q in &self.q { let (g, gp, ga) = Avatar::legs(q.z, k, add, a, eta, ephi, ea); let z = q.z; let more = add(z); let [pp, dp, _] = reg(a, z); let m = [gp, ga]; let x = m.map(|m| [m, [m[0] * m[0], 2. * m[0] * m[1]]]);
            // with respect to value and rate: dg - of the h legs, dm - of the field rates
            let (mut dg, mut dm) = ([[0.; 2]; 2], [0.; 2]);
            for c in 0..2 { for (i, w) in w.iter().enumerate() { let f = i / 2; let [_, a1, a2] = [0, 1, 2].map(|l| w * q.a[c][l][i]); dg[c][1] += w * q.a[c][0][i] + a1 * x[f][0][0] + a2 * x[f][1][0]; dg[c][0] += a1 * x[f][0][1] + a2 * x[f][1][1]; dm[f] += g[c][0] * (a1 + 2. * a2 * m[f][0]); } }
            for (c, e) in q.e.iter().enumerate() { let (i0, i1) = (c / 2, (c + 1) / 2); let (p, q) = (g[i0], g[i1]); let r = [-p[0] * q[0], -rate(p, q)]; let (mut r0, mut r1) = (0., 0.);
                for (i, w) in w.iter().enumerate() { let f = i / 2; let (s, t) = (w * r[1], w * rate(r, m[f])); for (o, (e0, e1)) in o.v.iter_mut().zip(e[0][i].iter().zip(&e[1][i])) { *o += s * e0 + t * e1; } let (y0, y1) = (w * sum(&e[0][i], v), w * sum(&e[1][i], v)); r1 += y0 + y1 * m[f][0]; r0 += y1 * m[f][1]; dm[f] += y1 * r[0]; if let Some(v) = vt { r0 += w * (sum(&e[0][i], v) + sum(&e[1][i], v) * m[f][0]); let (s, t) = (w * r[0], w * r[0] * m[f][0]); for (o, (e0, e1)) in o.vt.iter_mut().zip(e[0][i].iter().zip(&e[1][i])) { *o += s * e0 + t * e1; } } }
                for (i, s) in [(i0, q), (i1, p)] { dg[i][0] -= r0 * s[0] + r1 * s[1]; dg[i][1] -= r1 * s[0]; } }
            for i in 0..2 { o.e[i] += dm[i] * (pp - z) / (pp * pp); }
            let l = leg(k, a, eta, z); let y = k(z); let t = a.own[0]; let (fz, fp) = (b.raw(z), b.raw(pp));
            for c in 0..2 { let [d, s] = [l[c][0], l[c][1] + more[c]]; let (by, bk) = (-2. * dg[c][1] / (d * d), -2. * dg[c][0] / (d * d) + 4. * s * dg[c][1] / (d * d * d)); o.eta -= by * (d - y[c][0]); let (lin, sq) = if c == 0 { (1., 1.) } else { (-0.5, -1.5) }; o.p[0] += by; o.p[1 + c] += lin * by * z; for (r, f) in rp[c].iter_mut().zip(&fz) { *r += sq * by * z * z * f[0]; }
                // kappa and kappa' at P and at z: the factors next to them in K and y
                let u = (1. - t) * by; for (z, f, h, h1) in [(pp, &fp, (1. - t) * bk + (4. - eta) * u, -2. * z * dp * u), (z, &fz, t * bk - (4. - eta) * u, 2. * z * u)] { o.x[0] += h; let (lin, sq, r) = if c == 0 { (1., 1., &mut rd) } else { (-0.5, -1.5, &mut rc) }; o.x[1 + c] += lin * (h * z + h1); let (f0, f1) = (sq * (h * z * z + 2. * h1 * z), sq * h1 * z * z); for (r, f) in r.iter_mut().zip(f) { *r += f0 * f[0] + f1 * f[1]; } } } }
        o.x[3..3 + n].copy_from_slice(&b.turn(&rc)); o.x[3 + n..].copy_from_slice(&b.turn(&rd)); o.p[3..3 + n].copy_from_slice(&b.turn(&rp[1])); o.p[3 + n..].copy_from_slice(&b.turn(&rp[0])); o
    }
    /// Propagation [value, rate]: h by class, scalar, vector.
    fn legs(z: f64, k: Kin, add: Add, a: Reg, eta: f64, ephi: f64, ea: f64) -> ([[f64; 2]; 2], [f64; 2], [f64; 2]) { let more = add(z); let mut l = leg(k, a, eta, z); for c in 0..2 { l[c][1] += more[c]; } let [pp, _, rd] = reg(a, z); let gm = |e: f64| [1. / pp, -(rd - e * (pp - z)) / (pp * pp)]; (l.map(|l| [2. / l[0], -2. * l[1] / (l[0] * l[0])]), gm(ephi), gm(ea)) }
    /// The same without contraction, by direct summation over modes.
    #[cfg(test)]
    fn plain(&self, v: &[f64], k: Kin, a: impl Into<Reg>, eta: f64, ephi: f64, ea: f64) -> Out {
        let a = a.into(); let mut o = [0.; 4]; for p in self.p.iter() { let (g, gp, ga) = Avatar::legs(p.z, k, &|_| [0.; 2], a, eta, ephi, ea); let g = |i: usize| g[(i == 5) as usize]; let mut d = [[[0.; 2]; 6]; 6]; for (i, j, row) in &p.v { let x: f64 = row.iter().zip(v).map(|(a, b)| a * b).sum(); let (a, b) = (g(*i), g(*j)); d[*i][*j] = [-x * a[0] * b[0], -x * (a[1] * b[0] + a[0] * b[1])]; }
            for (o, x) in o.iter_mut().zip(Avatar::node(self.s, p, &g, &d, gp, ga)) { *o += x / (16. * PI * PI); } } [[o[0], o[1]], [o[2], o[3]]]
    }
    /// eta_h from the scalar and from the vector.
    pub fn eta(o: &Out) -> [f64; 2] { [0, 1].map(|i| 2. * (o[i][0] - o[i][1])) }
}
#[cfg(test)]
#[path = "exact/avatar.rs"]
mod exact;
#[cfg(test)]
mod tests { use super::*;
    /// d~A = -field eta - against higgs; for constant C, D without w eta_h equals the universal one from the logarithms <hh>: -(S_D - 798) / (960 pi^2 D), S_D from hh::tests::universal. At R = c g it is the same.
    #[test]
    fn universal() { let b = Basis::new(5, 1., 8.); let av = [Avatar::new(&b, 10, 12, 4), Avatar::to(&b, 0., 10, 12, true, 4)]; for a in [Reg::gauss(2.), Reg::new(1.8, higgs::reg::EXP), Reg::new(3.2, higgs::reg::BOSE), Reg::gauss(2.).with([0.7, -0.9])] { let av = &av[a.far() as usize]; for (r, sd) in [(0.3, 899.243), (1., 843.926), (3., 828.116)] { let k = |z: f64| [[z * z, 2. * z], [-1.5 * r * z * z, -3. * r * z]]; let mut v = vec![0.]; v.extend(vec![r; 5]); v.extend(vec![1.; 5]); v.push(0.); let o = av.run(&v, &k, a, 0., 0., 0.); let zero = |_: f64| (0., 0.); let s = higgs::State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: a.a, frozen: false }; let q = s.run_reg(&a, &|two, z, _, _| { let l = leg(&k, a, 0., z)[!two as usize]; (0.5 * l[0], 0.5 * l[1]) }, Default::default(), 24);
        let e = Avatar::eta(&o); println!("r {r}: A {:?} against {:.6} {:.6}; eta_h {e:.6?} against {:.6}", [o[0][0], o[1][0]], -q.eta.phi, -q.eta.a, -(sd - 798.) / (960. * PI * PI)); let u = -(sd - 798.) / (960. * PI * PI); for e in e { assert!((e - u).abs() < 3e-6, "{e} {u}"); } assert!((o[0][0] + q.eta.phi).abs() < 1e-6 && (o[1][0] + q.eta.a).abs() < 1e-6); } } }
    /// Vertices with the form factor zeta = 1 + l z on the background of a constant h0 against a direct calculation: the action 1/2 A K A + l/2 (K A) g (K A) is expanded in the h mode exactly, the order in h0 by difference, the external momentum is small. Checks both g(X) and the shift of the index metric.
    #[test]
    fn dressed() { use crate::wave::tests::{exp, kin, mul, add, on, solve, waves}; let (a, l, z, t) = (1.3, 0.4, 0.8f64, 0.7f64); let h0 = modes([0., 1.])[5]; let k = [0., 0., z.sqrt() * t.sin(), z.sqrt() * t.cos()]; let q = Avatar::pack(0., &Pt { z, t, w: 1., v: vec![] }, 2); let ms = modes([t.sin(), t.cos()]); let dot = |a: &V4, b: &V4| (0..4).map(|i| a[i] * b[i]).sum::<f64>(); let zeta = 1. + l * z;
        for fixed in [false, true] { let w = waves(a, l, [0.; 3], fixed); let r = a * (-z * z).exp() * if fixed { 1. } else { zeta }; let x = [w.outer(0, z), w.outer(2, z)]; for c in 0..2 { let got: [f64; 4] = std::array::from_fn(|i| { let x = &x[i / 2]; q.a[c][0][i] + q.a[c][1][i] * x[0][0] + q.a[c][2][i] * x[1][0] + if i == 3 { q.x[c] * x[2][0] } else { 0. } });
            // contribution of a mode to the quadratic action of the external field on the background ep h0: scalar (momentum along axis i) and vector (plane F)
            let act = |ep: f64, m: &M4| -> ([f64; 4], [f64; 6]) { let e = |t: f64| exp(&std::array::from_fn(|i| -ep * h0[i] - t * m[i])); let d = 1e-3; let (e0, p1, m1, p2, m2) = (e(0.), e(d), e(-d), e(2. * d), e(-2. * d)); let e1: M4 = std::array::from_fn(|i| (8. * (p1[i] - m1[i]) - p2[i] + m2[i]) / (12. * d)); let e2: M4 = std::array::from_fn(|i| 0.5 * (16. * (p1[i] + m1[i]) - p2[i] - m2[i] - 30. * e0[i]) / (12. * d * d)); let up = exp(&std::array::from_fn(|i| ep * h0[i]));
                let kk = dot(&k, &on(&e0, &k)); let s = std::array::from_fn(|i| { let mut u = [0.; 4]; u[i] = 1.; let v = dot(&k, &on(&e1, &u)); 0.5 * (dot(&u, &on(&e2, &u)) + l * v * v - (v * (1. + l * kk)).powi(2) / (kk + l * kk * kk + r)) });
                let k0 = kin(&k, &k, &e0, &e0); let mut g = add(&k0, l, &mul(&mul(&k0, &up), &k0)); for i in 0..4 { for j in 0..4 { g[4 * i + j] += k[i] * k[j] * zeta; } g[5 * i] += r; }
                (s, std::array::from_fn(|i| { let (u, v) = PL[i]; let (mut p, mut e) = ([0.; 4], [0.; 4]); p[u] = 1.; e[v] = 1.; let k1 = add(&kin(&k, &p, &e1, &e0), 1., &kin(&k, &p, &e0, &e1)); let k2 = add(&add(&kin(&p, &p, &e2, &e0), 1., &kin(&p, &p, &e0, &e2)), 1., &kin(&p, &p, &e1, &e1)); let j = on(&k1, &e); let y = on(&up, &j); let kj = on(&k0, &y); let b: V4 = std::array::from_fn(|i| j[i] + l * kj[i]); 0.5 * (dot(&e, &on(&k2, &e)) + l * dot(&j, &y) - dot(&b, &solve(&g, &b))) })) };
            let mut want = [0.; 4]; let wt: [f64; 6] = std::array::from_fn(|i| tr(&mm(&h0, &plane(i)), &plane(i))); let ww: f64 = wt.iter().map(|x| x * x).sum(); let hh: f64 = h0.iter().map(|x| x * x).sum();
            for (i, m) in ms.iter().enumerate() { if (i == 5) as usize != c { continue; } let d = 1e-3; let (o, p, n) = (act(0., m), act(d, m), act(-d, m)); want[0] += o.0.iter().sum::<f64>() / 4. * 2.; want[1] -= (0..4).map(|i| (p.0[i] - n.0[i]) / (2. * d) * h0[5 * i]).sum::<f64>() * 2. / hh; want[2] += o.1.iter().sum::<f64>() / 6. * 2.; want[3] -= 2. * (0..6).map(|i| (p.1[i] - n.1[i]) / (2. * d) * wt[i]).sum::<f64>() / ww; }
            println!("fixed {fixed}, class {c}: {got:.6?} {want:.6?}; without the shift of the index metric {:.6}", got[3] - q.x[c] * x[1][2][0]); for i in 0..4 { assert!((got[i] - want[i]).abs() < 1e-3 * (0.1 + want[i].abs()), "{i}: {got:?} {want:?}"); } } } }
    /// Rate of the vertices: a value linear in the couplings changes under a shift of the denominators in the same way as the rate of the denominators at the new couplings.
    #[test]
    fn rates() { let b = Basis::new(5, 1., 8.); let av = Avatar::new(&b, 6, 6, 2); let a = Reg::gauss(1.).with([0.04, -0.08]); let v: Vec<f64> = (0..12).map(|i| ((i * 7 % 5) as f64 - 1.7) * 0.1).collect(); let u: Vec<f64> = (0..12).map(|i| ((i * 3 % 7) as f64 - 2.) * 0.1).collect(); let zero = vec![0.; 12]; let add = |z: f64| [0.02 + 0.03 * z, -0.03 - 0.1 * z * z]; let kin = |h: f64| move |z: f64| [[0.03 + 0.02 * z + 0.6 * z * z + h * (0.02 + 0.03 * z), 0.02 + 1.2 * z + h * 0.03], [0.03 - 0.01 * z - 0.4 * z * z + h * (-0.03 - 0.1 * z * z), -0.01 - 0.8 * z - 0.2 * h * z]]; let h = 1e-4;
        let run = |k: Kin, v: &[f64], vt: Option<&[f64]>, add: Add| av.run_by(v, vt, k, add, a, -0.2, 0.05, -0.05); let no = |_: f64| [0.; 2]; let (p, m) = (kin(h), kin(-h)); let k = kin(0.); let val = |k: Kin| { let (x, y) = (run(k, &v, Some(&u), &no), run(k, &v, None, &no)); [0, 1].map(|i| [0, 1].map(|j| x[i][j] - y[i][j])) }; let (vp, vm) = (val(&p), val(&m)); let one = |v: &[f64]| { let (x, y) = (run(&k, v, None, &add), run(&k, v, None, &no)); [0, 1].map(|i| [0, 1].map(|j| x[i][j] - y[i][j])) }; let (x, y) = (one(&u), one(&zero));
        for i in 0..2 { for j in 0..2 { let (l, r) = ((vp[i][j] - vm[i][j]) / (2. * h), x[i][j] - y[i][j]); println!("{l} {r}"); assert!((l - r).abs() < 1e-5 * (r.abs() + 0.01), "{l} {r}"); } } assert!((x[0][0] - y[0][0]).abs() > 1e-4 || (x[0][1] - y[0][1]).abs() > 1e-4); }
    /// Contracted geometry against the direct sum for random couplings and eta not equal to zero.
    #[test]
    fn packed() { let b = Basis::new(6, 0.3, 30.); for s in [0., 0.6] { let av = Avatar::to(&b, s, 4, 5, false, 4); let v: Vec<f64> = (0..14).map(|i| ((i * 7 % 5) as f64 - 1.7) * 0.1).collect(); let k = |z: f64| [[0.03 - 0.02 * z + 0.1 * z * z, -0.02 + 0.2 * z], [0.03 + 0.01 * z + 0.2 * z * z, 0.01 + 0.4 * z]]; let (x, y) = (av.run(&v, &k, 1.7, 0.4, -0.3, -2.1), av.plain(&v, &k, 1.7, 0.4, -0.3, -2.1)); println!("{x:?} {y:?}"); for i in 0..2 { for j in 0..2 { assert!((x[i][j] - y[i][j]).abs() < 1e-11 * (1. + y[i][j].abs())); } } } }
}
