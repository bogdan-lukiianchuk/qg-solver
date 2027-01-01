//! A(Y, z), z = q^2: kinetic term of a scalar with momentum q in a constant self-dual field, together with l(Y) and B(Y). There is no series in the number of fields.
//! 0 = eta A + (4 + eA) Y A_Y + 2 z A_z + W(Y, z); W is the forward scattering of the wave e(q): tadpole and exchange (h, photon with the full D in the field) x (scalar, k = q + l).
//! SU(2)_R preserves F and permutes directions: D depends only on |l|, so l sits on the axis, and the direction of q at a given angle c = cos(l, q) is averaged. Contractions of D with vertices are polynomials in c.
//! Exchange vertex: q M (q + l), M_i = A g^-1_i + A' Y_i + th A' T_i. The functions A, A', A'' are taken at momentum Z by the rule Rule.
use super::*;
/// Z in the tadpole and in the exchange: All - q^2 + l^2 and (q^2 + k^2 + l^2)/2; Scal - q^2 and (q^2 + k^2)/2; Ext - q^2; Zero - 0 (vertices without momentum); Mix(t) - transition from Ext (0) to Scal (1); Still - like All, but A'' in the tadpole at q^2.
/// For All, the matrix multiplying Y^2 A'' at 20 or more z nodes gets eigenvalues of the opposite sign: the problem is ill-posed, refining the grid does not converge; Still, Scal and Ext do not have this.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Rule { All, Scal, Ext, Zero, Mix(f64), Still }
impl Rule {
    fn tad(self, q: f64, l: f64) -> f64 { match self { Rule::All | Rule::Still => q + l, Rule::Scal | Rule::Ext | Rule::Mix(_) => q, Rule::Zero => 0. } }
    fn swap(self, q: f64, k: f64, l: f64) -> f64 { match self { Rule::All | Rule::Still => 0.5 * (q + k + l), Rule::Scal => 0.5 * (q + k), Rule::Ext => q, Rule::Mix(t) => q + 0.5 * t * (k - q), Rule::Zero => 0. } }
}
/// Without field: Full - A(0, z) from the equation; Norm - the field is normalized, A(0, z) = 1, and eta depends on z.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Vac { Full, Norm }
const NP: usize = 6; // points of the local polynomial on a long grid in l
const MZ: usize = 32; // limit on the number of z nodes
/// Chebyshev nodes in x = ln(1 + z/z0) and one polynomial for the whole axis; above the edge, a power with the exponent of the row. Differences on a uniform grid in x give a checkerboard mode for 2 z d/dz.
struct Axis { z0: f64, x: Vec<f64> }
#[derive(Clone, Copy)]
struct At { w: [f64; MZ], /** ln(Z/z_n) above the edge */ up: f64 }
fn lagrange(t: f64) -> [f64; NP] { std::array::from_fn(|k| (0..NP).filter(|m| *m != k).map(|m| (t - m as f64) / (k as f64 - m as f64)).product()) }
impl Axis {
    fn new(z0: f64, zm: f64, n: usize) -> Axis { assert!(n <= MZ); let xm = (1. + zm / z0).ln(); Axis { z0, x: (0..n).map(|i| 0.5 * xm * (1. - (PI * i as f64 / (n - 1) as f64).cos())).collect() } }
    fn z(&self, i: usize) -> f64 { self.z0 * (self.x[i].exp() - 1.) }
    fn at(&self, z: f64) -> At { let n = self.x.len(); let zn = self.z(n - 1); let mut w = [0.; MZ]; if z > zn * (1. + 1e-12) { return At { w, up: (z / zn).ln() }; } let x = (1. + z / self.z0).ln(); for k in 0..n { w[k] = (0..n).filter(|m| *m != k).map(|m| (x - self.x[m]) / (self.x[k] - self.x[m])).product(); } At { w, up: 0. } }
    /// 2 z d/dz at node j.
    fn slope(&self, j: usize) -> Vec<f64> { let (n, x) = (self.x.len(), &self.x); let z = self.z(j); let c = 2. * z / (self.z0 + z); let mut o: Vec<f64> = (0..n).map(|k| if k == j { 0. } else { c / (x[k] - x[j]) * (0..n).filter(|m| *m != k && *m != j).map(|m| (x[j] - x[m]) / (x[k] - x[m])).product::<f64>() }).collect(); o[j] = -o.iter().sum::<f64>(); o }
}
impl At {
    fn of(&self, v: &[f64], s: f64) -> f64 { if self.up > 0. { v[v.len() - 1] * (s * self.up).exp() } else { self.w.iter().zip(v).map(|(a, b)| a * b).sum() } }
    /// Add c dv(Z)/dv_i.
    fn put(&self, o: &mut [f64], c: f64, s: f64) { if self.up > 0. { let n = o.len(); o[n - 1] += c * (s * self.up).exp(); } else { for (o, w) in o.iter_mut().zip(&self.w) { *o += c * w; } } }
}
const NC: usize = 15; // q^2 c^0..4, q l c^0..4, l^2 c^0..4
type Conv = [[f64; NC]; 6];
/// Mode pairs -> 6 pairs of classes (g^-1, Y, T) and coefficients of q^2 c^n, q l c^n, l^2 c^n: the average over directions of q at given c of (q M_i (q + l)) (q M_j (q + l)) at |q| = 1.
fn angular(t: &Plan, g1: &[[M4; 3]]) -> Vec<Conv> {
    let ph = 0.5 * (1. + 5f64.sqrt()); let nn = (1. + ph * ph).sqrt(); let mut ico = vec![]; for (a, b) in [(1., ph), (1., -ph), (-1., ph), (-1., -ph)] { let (a, b) = (a / nn, b / nn); ico.extend([[0., a, b], [a, b, 0.], [b, 0., a]]); } // 12 vertices of the icosahedron: exact up to degree 5
    let cs: [f64; 5] = [-0.9, -0.5, 0., 0.5, 0.9]; let form = |m: &M4, a: &[f64; 4], b: &[f64; 4]| -> f64 { (0..4).map(|i| a[i] * dot4(&m[i], b)).sum() };
    t.pairs.iter().map(|p| { let mut y = [[[0.; 3]; 6]; 5]; for (y, c) in y.iter_mut().zip(cs) { for m in &ico { let s = (1. - c * c).sqrt(); let q = [s * m[0], s * m[1], s * m[2], c]; let v = |i: usize| -> [[f64; 2]; 3] { std::array::from_fn(|k| [form(&g1[i][k], &q, &q), form(&g1[i][k], &q, &DIR)]) }; let (a, b) = (v(p.i), v(p.j));
        for (k, &(x, z)) in PAIRS.iter().enumerate() { let mut one = |a: &[f64; 2], b: &[f64; 2]| { let w = if x == z { 1. } else { 2. } / 12.; y[k][0] += w * a[0] * b[0]; y[k][1] += w * (a[0] * b[1] + a[1] * b[0]); y[k][2] += w * a[1] * b[1]; }; one(&a[x], &b[z]); if p.i != p.j { one(&b[x], &a[z]); } } } }
        let m: [[f64; 5]; 5] = std::array::from_fn(|i| std::array::from_fn(|n| cs[i].powi(n as i32))); let r: [[f64; 18]; 5] = std::array::from_fn(|i| std::array::from_fn(|k| y[i][k / 3][k % 3])); let x = gauss(m, r).unwrap(); std::array::from_fn(|k| std::array::from_fn(|n| x[n % 5][3 * k + n / 5])) }).collect()
}
fn powers15(q: f64, l: f64, c: f64) -> [f64; NC] { let p = [1., c, c * c, c * c * c, c * c * c * c]; std::array::from_fn(|n| [q * q, q * l, l * l][n / 5] * p[n % 5]) }
fn eval(k: &Conv, g: &[f64; NC]) -> [f64; 6] { std::array::from_fn(|i| k[i].iter().zip(g).map(|(a, b)| a * b).sum()) }
/// Exchange point: weight, place of l (node number or place on the long grid), factors, k^2, r(k), node number k of the second half, place of the Z of the vertices and k^2.
struct Pt { w: f64, l: usize, lw: [f64; NP], g: [f64; NC], kk: f64, r: f64, s: Option<usize>, z: At, k: At, /** at k^2 = q^2 the divided difference is taken nearby: shifted k^2 - q^2 and the place of k^2 */ near: Option<Box<(f64, At)>> }
/// Grids and everything that does not depend on the unknowns.
pub struct Func { pub m: Mixed, pa: f64, ax: Axis, dz: Vec<Vec<f64>>, pub vac: Vac, conv: Vec<Conv>, long: Vec<Site>, /** for each q: Z of the tadpole over the l nodes; points with the rate on line l; points with the rate on line k */ tad: Vec<Vec<At>>, still: bool, /** share of the covariant vertex g^-1 in the free part of the Full form: the operator F(D) = D A(0, D) changes with the metric together with D = -g^-1 dd, so the vertex is the divided difference of F, not A(0, Z); only at momentum share 1 */ pub cov: f64, one: Vec<Vec<Pt>>, two: Vec<Vec<Pt>>, sites: Vec<At>, nt: usize, pub zs: Vec<f64> }
/// Solution on Chebyshev nodes in t = ln(1 + Y/Y_c): y[0] = 0 (YE), g[i] - rows (f - f(0))/Y at the nodes y[i + 1] for [l/Y, B, A(z_j)], b - the boundary [eA, eP, eta or A(0, z_j)].
/// The polynomial for g excludes the non-analytic layer at Y = 0, which differences on a grid in ln Y let through.
#[derive(Clone)]
pub struct Sheet { pub y: Vec<f64>, pub g: Vec<Vec<f64>>, pub b: Vec<f64>, pub err: f64, pub steps: usize, sl: f64, /** f - f(0), Y f', Y^2 f'' at node i through g */ d: std::sync::Arc<Vec<[Vec<f64>; 3]>> }
/// Nodes and matrices: n polynomials, edge ym, scale yc.
pub(super) fn cheb(n: usize, ym: f64, yc: f64) -> (Vec<f64>, Vec<[Vec<f64>; 3]>) {
    let tm = (1. + ym / yc).ln(); let t: Vec<f64> = (0..=n).map(|i| 0.5 * tm * (1. - (PI * i as f64 / n as f64).cos())).collect(); let y: Vec<f64> = t.iter().map(|t| (yc * (t.exp() - 1.)).max(YE)).collect(); let k = &t[1..]; let w: Vec<f64> = (0..n).map(|i| (0..n).filter(|j| *j != i).map(|j| 0.25 * tm / (k[i] - k[j])).product()).collect(); // barycentric weights
    // first and second derivatives of the basis polynomials at node x: at the nodes, the Berrut - Trefethen formulas, at zero, through the product
    let d = (0..=n).map(|i| { let mut a = [vec![0.; n], vec![0.; n], vec![0.; n]]; if i > 0 { let i = i - 1; a[0][i] = 1.; let s: f64 = (0..n).filter(|j| *j != i).map(|j| 1. / (k[i] - k[j])).sum(); for j in 0..n { if j != i { let v = w[j] / w[i] / (k[i] - k[j]); a[1][j] = v; a[2][j] = 2. * v * (s - 1. / (k[i] - k[j])); } } a[1][i] = -(0..n).filter(|j| *j != i).map(|j| a[1][j]).sum::<f64>(); a[2][i] = -(0..n).filter(|j| *j != i).map(|j| a[2][j]).sum::<f64>(); } else { for j in 0..n { a[0][j] = (0..n).filter(|m| *m != j).map(|m| -k[m] / (k[j] - k[m])).product(); let s: f64 = (0..n).filter(|m| *m != j).map(|m| -1. / k[m]).sum(); let q: f64 = (0..n).filter(|m| *m != j).map(|m| 1. / (k[m] * k[m])).sum(); a[1][j] = a[0][j] * s; a[2][j] = a[0][j] * (s * s - q); } }
        let (y, c) = (y[i], y[i] + yc); let [g, g1, g2] = &a; [g.iter().map(|g| y * g).collect(), (0..n).map(|j| y * (g[j] + y / c * g1[j])).collect(), (0..n).map(|j| y * y * (2. * g1[j] / c + y * (g2[j] - g1[j]) / (c * c))).collect()] }).collect(); (y, d)
}
impl Sheet {
    /// Value of function j at node i (0 - Y = 0).
    pub fn value(&self, v0: f64, i: usize, j: usize) -> f64 { v0 + self.d[i][0].iter().zip(&self.g).map(|(d, g)| d * g[j]).sum::<f64>() }
    /// Slope at Y = 0.
    pub fn slope(&self, j: usize) -> f64 { self.d[0][0].iter().zip(&self.g).map(|(d, g)| d * g[j]).sum::<f64>() / self.y[0] }
}
/// Local data at one Y: l', Y l''; B, Y B', Y^2 B''; A, Y A', Y^2 A'' over the z nodes; v - A(0, z); eA, eP; eta over the z nodes; exponent above the edge.
#[derive(Clone)]
pub struct Row1 { pub y: f64, pub l: [f64; 3], pub b: [f64; 3], pub a: [Vec<f64>; 3], pub v: Vec<f64>, pub ea: f64, pub ep: f64, pub eta: Vec<f64>, pub sl: f64 }
/// Contractions at one Y: ordinary and angular.
struct Pack { mo: Moments, at: Vec<Conv>, far: Vec<Conv> }
/// Derivatives of W_j: with respect to A, Y A', Y^2 A'', eta and A(0, z) at the z nodes.
struct Jac { a: [Vec<Vec<f64>>; 3], e: Vec<Vec<f64>>, v: Vec<Vec<f64>> }
impl Func {
    /// nz z nodes up to zm; nt - angles; nl - nodes of the long grid in |l|.
    #[allow(clippy::too_many_arguments)]
    pub fn new(p: &Point, m: Mixed, vac: Vac, rule: Rule, (z0, zm, nz): (f64, f64, usize), nt: usize, nl: usize) -> Func {
        let ax = Axis::new(z0, zm, nz); let zs: Vec<f64> = (0..nz).map(|i| ax.z(i)).collect(); let t = Tensors::new(&super::super::multi::sd(0)); let conv = angular(&m.t, &t.g1);
        let hl = (zm.sqrt() + 2.7) / (nl - 1) as f64; let long = (0..nl).map(|i| Site::one(p, (hl * i as f64).max(1e-6).powi(2), 0.)).collect(); let sites = m.sites.iter().map(|s| ax.at(s.z)).collect(); let dz = (0..nz).map(|j| ax.slope(j)).collect(); let mut f = Func { m, pa: p.a, ax, dz, vac, conv, long, tad: vec![], one: vec![], two: vec![], still: false, cov: 0., sites, nt, zs }; f.set(rule, 1.); f
    }
    /// Exchange points under rule rule; share s: the functions are taken at momenta multiplied by s (0 - vertices and propagator without momentum).
    pub fn set(&mut self, rule: Rule, s: f64) {
        let ang: Vec<(f64, f64)> = (1..=self.nt).map(|i| { let t = PI * i as f64 / (self.nt + 1) as f64; (t.cos(), 2. / (self.nt + 1) as f64 * t.sin().powi(2)) }).collect(); // Gauss - Chebyshev with weight 2/pi sin^2
        self.sites = self.m.sites.iter().map(|x| self.ax.at(s * x.z)).collect(); let nl = self.long.len(); let hl = (self.zs[self.zs.len() - 1].sqrt() + 2.7) / (nl - 1) as f64; let ax = &self.ax; self.still = rule == Rule::Still; self.tad = self.zs.iter().map(|q| self.m.sites.iter().map(|l| ax.at(s * rule.tad(*q, l.z))).collect()).collect(); let (mut one, mut two) = (vec![], vec![]); let near = |q: f64, kk: f64| { let e = 1e-3 * (1. + q); ((kk - q).abs() < e).then(|| Box::new((e, ax.at(q + e)))) };
        for z in &self.zs { let q = z.sqrt(); let (mut a, mut b) = (vec![], vec![]); for (i, x) in self.m.sites.iter().enumerate() { let l = x.z.sqrt(); for (c, wc) in &ang { let kk = z + x.z + 2. * q * l * c; a.push(Pt { w: x.w * wc, l: i, lw: [0.; NP], g: powers15(q, l, *c), kk, r: self.pa * (-kk * kk).exp(), s: None, z: ax.at(s * rule.swap(*z, kk, x.z)), k: ax.at(s * kk), near: near(*z, kk) });
            // k = x, l = k - q
            let ll = (z + x.z - 2. * q * l * c).max(1e-12); let r = ll.sqrt(); let cl = ((l * c - q) / r).clamp(-1., 1.); let u = r / hl; let j = (u as usize).clamp(2, nl - NP + 2) - 2; b.push(Pt { w: x.w * wc, l: j, lw: lagrange(u - j as f64), g: powers15(q, r, cl), kk: x.z, r: x.r, s: Some(i), z: ax.at(s * rule.swap(*z, x.z, ll)), k: self.sites[i], near: near(*z, x.z) }); } } one.push(a); two.push(b); }
        (self.one, self.two) = (one, two);
    }
    fn conv(&self, d: &M9, sc: &[f64; NM], y: f64) -> Conv { let mut o = [[0.; NC]; 6]; for (p, c) in self.m.t.pairs.iter().zip(&self.conv) { let u = d[p.i][p.j]; let f = u * sc[p.i] * sc[p.j]; let w = [u, f, f * y]; for k in 0..6 { let x = w[CLASS[6 + k]]; for n in 0..NC { o[k][n] += x * c[k][n]; } } } o }
    fn pack(&self, r: &Row1) -> Option<Pack> {
        let mo = self.m.moments(r.y, r.l[1], r.l[2])?; let mut at = vec![]; for s in &self.m.sites { let (d, sc) = self.m.dressed(s, r.y, r.l[1], r.l[2])?; let v: M9 = std::array::from_fn(|i| std::array::from_fn(|j| d[1][i][j] + r.ea * d[2][i][j])); at.push(self.conv(&v, &sc, r.y)); }
        let mut far = vec![]; for s in &self.long { let (d, sc) = self.m.dressed(s, r.y, r.l[1], r.l[2])?; far.push(self.conv(&d[0], &sc, r.y)); } Some(Pack { mo, at, far })
    }
    /// W(Y, z_j) for j from js; jac - derivatives.
    fn wave(&self, r: &Row1, p: &Pack, js: std::ops::Range<usize>, mut jac: Option<&mut Jac>) -> Option<Vec<f64>> {
        let y = r.y; let [a, a1, a2] = &r.a; let sl = r.sl; let field = self.m.reg == super::Reg::Field; let th = self.m.th[0]; let k0 = 4. + r.ea; let nz = a.len(); let mut out = vec![];
        // scalar line at the nodes: Q, regulator rate
        let rs: Vec<(f64, f64, f64)> = self.m.sites.iter().zip(&self.sites).map(|(s, at)| { let e = at.of(&r.eta, 0.); if field { (at.of(a, sl) * s.z + a[0] * s.r, a[0] * (s.rd - e * s.r) - k0 * a1[0] * s.r, a[0] * s.r) } else { (at.of(a, sl) * s.z + s.r, s.rd - e * s.r, s.r) } }).collect(); if rs.iter().any(|x| x.0 <= 0. || x.0.is_nan()) { return None; }
        let swap = |g: &[f64; 6], v: &[f64; 3]| PAIRS.iter().zip(g).map(|(&(i, j), m)| m * v[i] * v[j]).sum::<f64>(); let ds = |g: &[f64; 6], v: &[f64; 3]| -> [f64; 3] { let mut o = [0.; 3]; for (&(i, j), m) in PAIRS.iter().zip(g) { o[i] += m * v[j]; o[j] += m * v[i]; } o };
        for j in js { let mut w = 0.; let mut ja = [vec![0.; nz], vec![0.; nz], vec![0.; nz]]; let mut je = vec![0.; nz]; let mut jv = vec![0.; nz]; let cov = if self.vac == Vac::Full { self.cov } else { 0. }; let q2 = self.zs[j]; let f1 = r.v[j] + 0.5 * self.dz[j].iter().zip(&r.v).map(|(c, v)| c * v).sum::<f64>();
            // df(c): add c dF'(q^2)/dA(0, z)
            let df = |jv: &mut Vec<f64>, c: f64| { jv[j] += c; for (o, x) in jv.iter_mut().zip(&self.dz[j]) { *o += 0.5 * c * x; } }; let on = jac.is_some();
            for ((s, m), at) in self.m.sites.iter().zip(&p.mo.m).zip(&self.tad[j]) { let t: [f64; 4] = std::array::from_fn(|i| s.w * (m[1][i] + r.ea * m[2][i])); let c = [t[0], (t[1] + th * t[3]) / y, t[2] / y]; w += c[0] * at.of(a, sl) + c[1] * at.of(a1, sl) + c[2] * if self.still { a2[j] } else { at.of(a2, sl) }; if on { for i in 0..3 { if i == 2 && self.still { ja[2][j] += c[2]; } else { at.put(&mut ja[i], c[i], sl); } } }
                if cov > 0. { w += cov * c[0] * (f1 - at.of(&r.v, sl)); if on { df(&mut jv, cov * c[0]); at.put(&mut jv, -cov * c[0], sl); } } }
            for p1 in self.one[j].iter().chain(&self.two[j]) {
                let e = if p1.s.is_some() { let mut e = [0.; 6]; for k in 0..NP { let x = eval(&p.far[p1.l + k], &p1.g); for i in 0..6 { e[i] += p1.lw[k] * x[i]; } } e } else { eval(&p.at[p1.l], &p1.g) }; let v1 = p1.z.of(a1, sl) / y; let mut v = [p1.z.of(a, sl), v1, th * v1];
                // F[q^2, k^2] in the vertex and F[q^2, k^2, q^2] (g^-1)_1 (g^-1)_1 in the tadpole
                let (dd, kv) = p1.near.as_ref().map_or((p1.kk - q2, &p1.k), |x| (x.0, &x.1)); let d1 = if cov > 0. { (kv.of(&r.v, sl) * (q2 + dd) - q2 * r.v[j]) / dd } else { 0. }; if cov > 0. { v[0] += cov * (d1 - p1.z.of(&r.v, sl)); } let put1 = |jv: &mut Vec<f64>, c: f64| { kv.put(jv, c * (q2 + dd) / dd, sl); jv[j] -= c * q2 / dd; };
                if cov > 0. && p1.s.is_none() { let c = cov * p1.w * e[0] / dd; w += c * (d1 - f1); if on { put1(&mut jv, c); df(&mut jv, -c); } } let x = p1.w * swap(&e, &v);
                // factor of line k: -1/Q or +dr/Q^2
                let (f, fq) = if let Some(i) = p1.s { let (q, rt, _) = rs[i]; (rt / (q * q), -2. * rt / (q * q * q)) } else { let (kk, rr) = (p1.kk, p1.r); let q = p1.k.of(a, sl) * kk + if field { a[0] } else { 1. } * rr; if !(q > 0.) { return None; } if on { let c = x / (q * q); p1.k.put(&mut ja[0], c * kk, sl); if field { ja[0][0] += c * rr; } } (-1. / q, 0.) };
                w += x * f; if on { let d = ds(&e, &v); p1.z.put(&mut ja[0], p1.w * f * d[0], sl); if cov > 0. { let c = cov * p1.w * f * d[0]; put1(&mut jv, c); p1.z.put(&mut jv, -c, sl); } p1.z.put(&mut ja[1], p1.w * f * (d[1] + th * d[2]) / y, sl);
                    if let Some(i) = p1.s { let (s, q) = (&self.m.sites[i], rs[i].0); p1.k.put(&mut ja[0], x * fq * s.z, sl); let g = x / (q * q); p1.k.put(&mut je, -g * rs[i].2, 0.); if field { let e = p1.k.of(&r.eta, 0.); ja[0][0] += x * fq * s.r + g * (s.rd - e * s.r); ja[1][0] -= g * k0 * s.r; } } } }
            out.push(w); if let Some(o) = &mut jac { let [x, y, z] = ja; o.a[0].push(x); o.a[1].push(y); o.a[2].push(z); o.e.push(je); o.v.push(jv); } }
        Some(out)
    }
    /// Loops l and B; the second is the derivative of the first with respect to A, Y A', eta and A(0, z) at the z nodes. The loop without field, with A(0, z), is subtracted.
    fn rest(&self, r: &Row1, mo: &Moments) -> Option<([f64; 2], [Vec<f64>; 4])> {
        let o = self.m.loops(r.y, mo, &[0., 0., 0., 1., 0., 0., r.b[0], r.b[1], r.b[2], 0., r.ep, r.ea])?; let [a, a1, _] = &r.a; let field = self.m.reg == super::Reg::Field; let k0 = 4. + r.ea; let mut v = o[0]; let nz = a.len(); let mut d: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.; nz]);
        for (s, at) in self.m.sites.iter().zip(&self.sites) { let e = at.of(&r.eta, 0.); let c = 0.5 * self.m.n[0] * s.w; let (q, rt, rr) = if field { (at.of(a, r.sl) * s.z + a[0] * s.r, a[0] * (s.rd - e * s.r) - k0 * a1[0] * s.r, a[0] * s.r) } else { (at.of(a, r.sl) * s.z + s.r, s.rd - e * s.r, s.r) }; if !(q > 0.) { return None; }
            let q0 = at.of(&r.v, r.sl) * s.z + s.r; if !(q0 > 0.) { return None; } v += c * (rt / q - (s.rd - e * s.r) / q0); at.put(&mut d[0], -c * rt / (q * q) * s.z, r.sl); at.put(&mut d[2], c * (s.r / q0 - rr / q), 0.); at.put(&mut d[3], c * (s.rd - e * s.r) / (q0 * q0) * s.z, r.sl); if field { d[0][0] += c * ((s.rd - e * s.r) / q - rt / (q * q) * s.r); d[1][0] -= c * k0 * s.r / q; } }
        Some(([v, o[2]], d))
    }
    /// Residuals of a row: l, B, A(z_j).
    fn eqs(&self, r: &Row1, v: &[f64; 2], w: &[f64]) -> Vec<f64> { let k = 4. + r.ea; let mut o = vec![4. * r.l[0] - k * r.l[1] - v[0] / r.y, r.ep * r.b[0] + k * r.b[1] + v[1]]; for (j, w) in w.iter().enumerate() { o.push(r.eta[j] * r.a[0][j] + k * r.a[1][j] + self.dz[j].iter().zip(&r.a[0]).map(|(c, a)| c * a).sum::<f64>() + w); } o }
    pub fn residual(&self, r: &Row1) -> Option<Vec<f64>> { let p = self.pack(r)?; let (v, _) = self.rest(r, &p.mo)?; Some(self.eqs(r, &v, &self.wave(r, &p, 0..self.zs.len(), None)?)) }
    /// W(Y, z_j) at given functions - for cross-checks.
    pub fn scatter(&self, r: &Row1) -> Option<Vec<f64>> { self.wave(r, &self.pack(r)?, 0..self.zs.len(), None) }
    /// Local data of row i. At the far edge the second derivative comes from a constant logarithmic slope: it cuts off the growing layer.
    fn at(&self, s: &Sheet, i: usize) -> Row1 {
        let nz = self.zs.len(); let full = self.vac == Vac::Full; let last = i + 1 == s.y.len(); let raw = |j: usize| -> [f64; 3] { let mut o: [f64; 3] = std::array::from_fn(|k| s.d[i][k].iter().zip(&s.g).map(|(d, g)| d * g[j]).sum()); o[0] += self.vac0(s, j); if last { o[2] = far(o[0], o[1]).0; } o };
        let l = raw(0); let a: Vec<[f64; 3]> = (0..nz).map(|j| raw(j + 2)).collect(); Row1 { y: s.y[i], l: [l[0], l[0] + l[1], 2. * l[1] + l[2]], b: raw(1), a: std::array::from_fn(|k| a.iter().map(|x| x[k]).collect()), v: (0..nz).map(|j| self.vac0(s, j + 2)).collect(), ea: s.b[0], ep: s.b[1], eta: (0..nz).map(|j| s.b[if full { 2 } else { 2 + j }]).collect(), sl: s.sl }
    }
    /// Polynomial in z, given by the values v at the nodes, at the point z (not above the edge).
    pub fn look(&self, z: f64, v: &[f64]) -> f64 { self.ax.at(z).of(v, 0.) }
    /// Value at Y = 0.
    pub fn vac0(&self, s: &Sheet, j: usize) -> f64 { if j > 2 && self.vac == Vac::Full { s.b[j] } else { 1. } }
    /// The power above the z edge is the same for all Y: for the normalized field A -> 1 and the power is 0, otherwise as for A(0, z) at the edge.
    fn tails(&self, s: &mut Sheet) { let n = self.zs.len(); let sl = if self.vac == Vac::Norm { 0. } else { let (a, b) = (self.vac0(s, n), self.vac0(s, n + 1)); if a * b > 0. { ((b / a).ln() / (self.zs[n - 1] / self.zs[n - 2]).ln()).clamp(-3., 3.) } else { 0. } }; s.sl = sl; }
    /// Start: mixed functions without dependence on z; n polynomials, edge and scale in Y.
    pub fn start(&self, s: &Sol, n: usize, yc: f64) -> Sheet { let nz = self.zs.len(); let (y, d) = cheb(n, s.y[s.y.len() - 1], yc); let g = y[1..].iter().map(|y| { let i = s.y.partition_point(|x| x < y).clamp(1, s.y.len() - 1); let t = ((y / s.y[i - 1]).ln() / (s.y[i] / s.y[i - 1]).ln()).max(0.); let v: [f64; 3] = std::array::from_fn(|k| (s.f[i - 1][k] - 1.) / s.y[i - 1] * (1. - t) + (s.f[i][k] - 1.) / s.y[i] * t); let mut o = vec![v[0], v[2]]; o.resize(nz + 2, v[1]); o }).collect(); let mut b = vec![s.eta[2], s.eta[1], s.eta[0]]; b.resize(nz + 2, if self.vac == Vac::Full { 1. } else { s.eta[0] }); Sheet { y, g, b, err: f64::NAN, steps: 0, sl: 0., d: std::sync::Arc::new(d) } }
    /// Start for the Full form from the Norm solution: A = a0(z) A_n, eta a0 + 2 z a0' = eta(z) a0. Exact if the regulator were redefined together with the field.
    pub fn unfold(&self, s: &Sheet) -> Sheet { let nz = self.zs.len(); let mut a0 = vec![1.; nz]; let e = &s.b[2..]; for j in 1..nz { let (z0, z1) = (self.zs[j - 1], self.zs[j]); let (d0, d1) = (e[j - 1] - e[0], e[j] - e[0]); let c = (d1 - d0) / (z1 - z0); let part = 0.5 * (c * (z1 - z0) + if z0 > 0. { (d0 - c * z0) * (z1 / z0).ln() } else { 0. }); a0[j] = a0[j - 1] * part.exp(); } let mut o = s.clone(); for g in o.g.iter_mut() { for j in 0..nz { g[2 + j] *= a0[j]; } } o.b[3..].copy_from_slice(&a0[1..]); o }
    fn norm(&self, s: &Sheet) -> Option<f64> {
        let n = s.y.len(); let one = |i: usize| -> Option<f64> { let r = self.at(s, i); let e = self.residual(&r)?; Some(e.iter().enumerate().map(|(k, x)| x.abs() / match k { 0 => r.l[0], 1 => r.b[0], _ => r.a[0][k - 2].abs() + 0.1 }).fold(0., |a, b| if b.is_nan() { f64::INFINITY } else { f64::max(a, b) })) };
        let v: Option<Vec<f64>> = std::thread::scope(|t| { let one = &one; let h: Vec<_> = (0..2).map(|k| t.spawn(move || (0..n).skip(k).step_by(2).map(one).collect::<Option<Vec<_>>>())).collect(); let mut o = vec![]; for h in h { o.extend(h.join().unwrap()?); } Some(o) }); let e = v?.into_iter().fold(0., f64::max); e.is_finite().then_some(e)
    }
    /// Residual of a row and derivatives: with respect to triples of local data (m x m) and to the boundary [eA, eP, eta..] at constant triples.
    fn row(&self, s: &Sheet, i: usize) -> Option<Line> {
        let nz = self.zs.len(); let m = nz + 2; let r = self.at(s, i); let p = self.pack(&r)?; let (v, dv) = self.rest(&r, &p.mo)?; let mut jc = Jac { a: [vec![], vec![], vec![]], e: vec![], v: vec![] }; let w = self.wave(&r, &p, 0..nz, Some(&mut jc))?; let res = self.eqs(&r, &v, &w); let k = 4. + r.ea; let mut j: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.; m * m]); let mut e = vec![0.; m * m];
        for q in 0..nz { let c = &self.dz[q]; let row = (q + 2) * m; for n in 0..nz { for t in 0..3 { j[t][row + 2 + n] = jc.a[t][q][n]; } } for n in 0..nz { j[0][row + 2 + n] += c[n]; } j[0][row + 2 + q] += r.eta[q]; j[1][row + 2 + q] += k; let full = self.vac == Vac::Full; for n in 0..nz { e[row + if full { 2 } else { 2 + n }] += jc.e[q][n]; } e[row + if full { 2 } else { 2 + q }] += r.a[0][q]; if full { for n in 1..nz { e[row + 2 + n] += jc.v[q][n]; } } }
        for n in 0..nz { j[0][2 + n] -= dv[0][n] / r.y; j[1][2 + n] -= dv[1][n] / r.y; e[if self.vac == Vac::Full { 2 } else { 2 + n }] -= dv[2][n] / r.y; if self.vac == Vac::Full && n > 0 { e[2 + n] -= dv[3][n] / r.y; } }
        // l', Y l'', eA - by the difference of the full row; B and eP - only loops l and B
        let num = |t: &mut Row1, h: f64, o: &mut dyn FnMut(usize, f64)| -> Option<()> { let x = self.residual(t)?; for q in 0..m { o(q, (x[q] - res[q]) / h); } Some(()) }; j[0][0] = 4.; for t in 1..3 { let h = 1e-6 * r.l[1].abs(); let mut x = r.clone(); x.l[t] += h; num(&mut x, h, &mut |q, d| j[t][q * m] = d)?; } let mut x = r.clone(); x.ea += 1e-6; num(&mut x, 1e-6, &mut |q, d| e[q * m] = d)?;
        if self.vac == Vac::Full && r.sl.abs() < 3. { let g = 1. / (self.zs[nz - 1] / self.zs[nz - 2]).ln(); let mut x = r.clone(); x.sl += 1e-6; num(&mut x, 1e-6, &mut |q, d| { e[q * m + nz + 1] += d * g / r.v[nz - 1]; e[q * m + nz] -= d * g / r.v[nz - 2]; })?; }
        for t in 0..4 { let h = 1e-6 * if t < 3 { r.b[0].abs() } else { 1. }; let mut x = r.clone(); if t < 3 { x.b[t] += h } else { x.ep += h } let (u, _) = self.rest(&x, &p.mo)?; let d = [-(u[0] - v[0]) / r.y / h, (u[1] - v[1]) / h + match t { 0 => r.ep, 1 => k, 2 => 0., _ => r.b[0] }]; for q in 0..2 { if t < 3 { j[t][q * m + 1] = d[q]; } else { e[q * m + 1] = d[q]; } } }
        Some(Line { r: res, j, e })
    }
    /// Newton; the matrix is full: (n + 1) rows of [l, B, A(z_j)], unknowns - g at n nodes and the boundary.
    pub fn solve(&mut self, start: &Sheet) -> Option<Sheet> {
        let (n, m) = (start.g.len(), self.zs.len() + 2); let big = (n + 1) * m; let mut s = start.clone();
        for step in 0..40 { self.tails(&mut s); s.err = self.norm(&s)?; s.steps = step; if s.err < 1e-9 { return Some(s); } let sr = &s; let me = &*self;
            let rows: Vec<Vec<(usize, Option<Line>)>> = std::thread::scope(|t| { let h: Vec<_> = (0..2).map(|k| t.spawn(move || (0..n + 1).skip(k).step_by(2).map(|i| (i, me.row(sr, i))).collect::<Vec<_>>())).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() });
            let mut a = vec![0.; big * big]; let mut rhs = vec![0.; big]; for (i, l) in rows.into_iter().flatten() { let l = l?; let r = self.at(&s, i); let d = &s.d[i]; for q in 0..m { let row = i * m + q; rhs[row] = -l.r[q]; let a = &mut a[row * big..(row + 1) * big];
                for k in 0..m { let t = q * m + k; let (x, y, z) = (l.j[0][t], l.j[1][t], l.j[2][t]); let (mut x, mut y, mut z) = if k == 0 { (x + y, y + 2. * z, z) } else { (x, y, z) }; if i == n { let (f, f1) = match k { 0 => (r.l[0], r.l[1] - r.l[0]), 1 => (r.b[0], r.b[1]), _ => (r.a[0][k - 2], r.a[1][k - 2]) }; let (_, c0, c1) = far(f, f1); x += z * c0; y += z * c1; z = 0.; }
                    if x != 0. || y != 0. || z != 0. { for g in 0..n { a[g * m + k] += x * d[0][g] + y * d[1][g] + z * d[2][g]; } } a[n * m + k] += l.e[t]; if k > 2 && self.vac == Vac::Full { a[n * m + k] += x; } } } }
            dense(big, &mut a, 1, &mut rhs)?; let mut t = 1.; loop { let mut c = s.clone(); for (g, d) in c.g.iter_mut().zip(rhs.chunks(m)) { for (g, d) in g.iter_mut().zip(d) { *g += t * d; } } for (b, d) in c.b.iter_mut().zip(&rhs[n * m..]) { *b += t * d; } if c.b[0] > -4. { self.tails(&mut c); if let Some(e) = self.norm(&c) { if e < s.err * (1. - 0.1 * t) { s = c; break; } } } t *= 0.5; if t < 1e-3 { return (s.err < 1e-7).then_some(s); } } }
        None
    }
}
/// Residual of a row, derivatives with respect to the triples and to the boundary.
struct Line { r: Vec<f64>, j: [Vec<f64>; 3], e: Vec<f64> }
/// Y^2 f'' at a constant logarithmic slope, derivatives with respect to f and Y f'; for a function near zero, at a linear walk in ln Y.
pub(super) fn far(f: f64, f1: f64) -> (f64, f64, f64) { if f > 0.1 { (f1 * f1 / f - f1, -f1 * f1 / (f * f), 2. * f1 / f - 1.) } else { (-f1, 0., -1.) } }
/// a x = b for k columns, the answer in place of b.
pub(super) fn dense(n: usize, a: &mut [f64], k: usize, b: &mut [f64]) -> Option<()> {
    for i in 0..n { let p = (i..n).max_by(|x, y| a[x * n + i].abs().total_cmp(&a[y * n + i].abs()))?; let d = a[p * n + i]; if d == 0. || !d.is_finite() { return None; } if p != i { for j in 0..n { a.swap(i * n + j, p * n + j); } for j in 0..k { b.swap(i * k + j, p * k + j); } }
        let (au, ad) = a.split_at_mut((i + 1) * n); let ar = &au[i * n..]; let (bu, bd) = b.split_at_mut((i + 1) * k); let br = &bu[i * k..]; for (r, br2) in ad.chunks_mut(n).zip(bd.chunks_mut(k)) { let f = r[i] / d; if f == 0. { continue; } for (x, y) in r[i..].iter_mut().zip(&ar[i..n]) { *x -= f * y; } for (x, y) in br2.iter_mut().zip(br) { *x -= f * y; } } }
    for i in (0..n).rev() { let (bu, bd) = b.split_at_mut((i + 1) * k); let br = &mut bu[i * k..]; for (t, r) in bd.chunks(k).enumerate() { let f = a[i * n + i + 1 + t]; if f != 0. { for (x, y) in br.iter_mut().zip(r) { *x -= f * y; } } } let d = a[i * n + i]; br.iter_mut().for_each(|x| *x /= d); } Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::forward::{self, own::{Kernel, Legs3}, six::Table};
    fn point() -> Point { Point::read("a = 2", 2., include_str!("../data/I2.st"), include_str!("../data/nodes58.txt"), [1.856, 0.441, -0.6921]) }
    fn func(n: usize, vac: Vac, rule: Rule, reg: super::super::Reg, z: (f64, f64, usize), nt: usize, nl: usize) -> Func { let p = point(); let m = Mixed::new(&p, n, SM, [0.7, 0.6], reg); Func::new(&p, m, vac, rule, z, nt, nl) }
    /// l and A are polynomials in Y without dependence on z: order Y against the source forward and the loops own, order Y^2 against six; at q != 0.
    #[test]
    fn series() {
        let p = point(); let f = func(2, Vac::Norm, Rule::Zero, super::super::Reg::Zero, (0.5, 9., 8), 14, 48); let nz = f.zs.len(); let [mu, l2, al, l3] = [3., -1.5, 8., 6.]; let e = p.eta;
        let at = |y: f64| -> Vec<f64> { f.scatter(&Row1 { y, l: [1. + l2 * y + l3 * y * y, 1. + 2. * l2 * y + 3. * l3 * y * y, 2. * l2 * y + 6. * l3 * y * y], b: [1., 0., 0.], a: [vec![1. + mu * y + al * y * y; nz], vec![mu * y + 2. * al * y * y; nz], vec![2. * al * y * y; nz]], v: vec![1.; nz], ea: e[2], ep: e[1], eta: vec![e[0]; nz], sl: 0. }).unwrap() };
        let h = 5e-5; // radius of the series in Y of order 1e-3
        let v: Vec<Vec<f64>> = (1..=6).map(|i| at(h * i as f64)).collect(); let js = [1, 2]; let qs: Vec<f64> = js.iter().map(|j| f.zs[*j].sqrt()).collect(); let ker = Kernel::new(&p, &qs, 2, 1, [0.7, 0.6], SM); let six = Table::new(0.7).rates(&p, &qs, 40, 14, [mu, l2, al, l3], SM, &|_, _| 1., true);
        for (n, &j) in js.iter().enumerate() { let mut c: Vec<f64> = v.iter().map(|v| v[j]).collect(); for k in 1..6 { for i in (k..6).rev() { c[i] = (c[i] - c[i - 1]) / (k as f64 * h); } } let mut a = [0.; 6]; for i in (0..6).rev() { let x0 = h * (i + 1) as f64; let mut b = [0.; 6]; for k in 0..5 { b[k + 1] += a[k]; } for k in 0..6 { b[k] -= x0 * a[k]; } b[0] += c[i]; a = b; }
            let q = qs[n]; let own = ker.at(n, [mu, l2, 0.], Legs3::Bare, &|_, _, _| 1.)[1]; let want = forward::sources(&p, q, 2, 2)[1] + own[0] + own[1]; let tad: f64 = { let m = f.m.moments(1e-9, 1., 0.).unwrap(); f.m.sites.iter().zip(&m.m).map(|(s, m)| s.w * (0..4).map(|i| [0., 2. * al, 2. * al, 0.7 * 2. * al][i] * (m[1][i] + e[2] * m[2][i])).sum::<f64>()).sum() }; // al twice in A' and twice in A'': for A'' and T there is a contribution at Y -> 0 from photons
            println!("q {q:.3}: order 1 {:.6} vs {:.6}; order 2 {:.4} vs {:.4}", a[1], want + tad, a[2], six[n][3]); assert!((a[1] - want - tad).abs() < 2e-5 * (want.abs() + tad.abs())); assert!((a[2] - six[n][3]).abs() < 2e-4 * six[n][3].abs()); }
    }
    /// Without momentum in the functions (share 0) - the former mixed system.
    #[test]
    fn contact() { // mixed functions on a grid of 300 nodes
        for vac in [Vac::Norm, Vac::Full] { let mut f = func(1, vac, Rule::All, super::super::Reg::Zero, (0.5, 20., 10), 12, 128); let (s, k) = f.m.walk(0.3, 600).unwrap(); assert!(k == 1.); f.set(Rule::All, 0.); let o = f.solve(&f.start(&s, 16, 0.03)).unwrap(); println!("{vac:?}: {:?} vs {:?}, steps {}", &o.b[..3], s.eta, o.steps);
            for (a, b) in [(o.b[0], s.eta[2]), (o.b[1], s.eta[1]), (o.b[2], s.eta[0])] { assert!((a - b).abs() < 2e-5, "{a} {b}"); } }
    }
    /// Solution with momentum: both forms; finer in Y, z, l and a different z edge.
    #[test]
    fn solved() {
        let run = |vac: Vac, rule: Rule, z: (f64, f64, usize), nt: usize, nl: usize, ny: usize| -> f64 { let mut f = func(1, vac, rule, super::super::Reg::Zero, z, nt, nl); let (s, _) = f.m.walk(0.3, 100).unwrap(); let s = f.start(&s, ny, 0.03); f.set(rule, 0.); let s = f.solve(&s).unwrap(); f.set(rule, 1.); f.solve(&s).unwrap().b[2] };
        for (vac, rule, tol) in [(Vac::Norm, Rule::All, 3e-3), (Vac::Norm, Rule::Scal, 3e-4)] { let (a, b) = (run(vac, rule, (0.5, 15., 12), 12, 48, 10), run(vac, rule, (0.5, 25., 16), 16, 64, 12)); println!("{vac:?} {rule:?}: {a:.4} {b:.4}"); assert!((a - b).abs() < tol); }
    }
    /// With the covariant free vertex the Norm and Full forms under rule Scal almost coincide: without it, for Ext in the Full form the solution is lost.
    #[test]
    fn free() {
        let grid = (0.5, 15., 12); let zero = super::super::Reg::Zero; let mut n = func(1, Vac::Norm, Rule::Ext, zero, grid, 12, 48); let (s, _) = n.m.walk(0.3, 100).unwrap(); let s = n.start(&s, 10, 0.03); let n = n.solve(&s).unwrap(); let mut f = func(1, Vac::Full, Rule::Ext, zero, grid, 12, 48); f.cov = 1.; let x = f.solve(&f.unfold(&n)).unwrap(); println!("n {:.4}, f {:.4}, steps {}", n.b[2], x.b[2], x.steps); assert!((n.b[2] - x.b[2]).abs() < 0.06 && x.steps < 8);
    }
    /// Derivatives of a row against differences, both regulators and both forms.
    #[test]
    fn slopes() {
        for (vac, reg, rule) in [(Vac::Norm, super::super::Reg::Field, Rule::All), (Vac::Full, super::super::Reg::Zero, Rule::Still)] { let mut f = func(1, vac, rule, reg, (0.5, 12., 8), 8, 24); let nz = f.zs.len(); let (s, _) = f.m.walk(0.3, 60).unwrap(); let mut s = f.start(&s, 8, 0.03); for (i, u) in s.g.iter_mut().enumerate() { for j in 0..nz { u[2 + j] *= 1. - 0.02 * j as f64 + 0.01 * (i * j % 3) as f64; } } for j in 1..nz { s.b[2 + j] *= 1. - 0.03 * j as f64; } f.tails(&mut s); f.set(rule, 1.); f.cov = 0.7;
            let i = 5; let l = f.row(&s, i).unwrap(); let m = nz + 2; let r = f.at(&s, i); let p = |x: &Row1| f.residual(x).unwrap(); let base = p(&r);
            for (t, n) in [(0, 0), (0, 3), (1, 0), (1, 5), (2, 2), (0, nz - 1)] { let mut x = r.clone(); let h = 1e-6; x.a[t][n] += h; let v = p(&x); for q in 0..m { let d = (v[q] - base[q]) / h; let a = l.j[t][q * m + 2 + n]; assert!((d - a).abs() < 1e-4 * (1. + a.abs()), "{vac:?} {t} {n} {q}: {d} {a}"); } }
            if vac == Vac::Full { for n in 1..nz { let mut x = r.clone(); x.v[n] += 1e-6; x.sl += (x.v[nz - 1] / x.v[nz - 2] * r.v[nz - 2] / r.v[nz - 1]).ln() / (f.zs[nz - 1] / f.zs[nz - 2]).ln(); let v = p(&x); for q in 0..m { let d = (v[q] - base[q]) / 1e-6; let a = l.e[q * m + 2 + n]; assert!((d - a).abs() < 1e-4 * (1. + a.abs()), "A0 {n} {q}: {d} {a}"); } } }
            for n in 0..if vac == Vac::Norm { nz } else { 1 } { let mut x = r.clone(); let h = 1e-6; if vac == Vac::Norm { x.eta[n] += h } else { x.eta.iter_mut().for_each(|x| *x += h) } let v = p(&x); for q in 0..m { let d = (v[q] - base[q]) / h; let a = l.e[q * m + 2 + n]; assert!((d - a).abs() < 1e-4 * (1. + a.abs()), "{vac:?} eta {n} {q}: {d} {a}"); } } }
    }
}
