//! l, A, B without momentum on Chebyshev nodes in t = ln(1 + Y/Y_c): (f - 1)/Y is a polynomial, so there is no layer at Y = 0. Two conditions at the far edge, continuation in Y_max and the margin to the scalar mode threshold.
use super::{sheet::{cheb, dense, far}, *};
/// Edge: Free - no condition, the equation itself stands at the edge: this is needed when the edge lies beyond the point where the coefficient of the second derivatives changes sign (Mixed::heat): then the solution is selected by infinite smoothness at that very point, which the polynomial gives. Up to it all layers die out, so on a shorter interval the Free edge picks one polynomial from a continuous family, not a separate solution. Otherwise l/Y has a constant logarithmic slope or Y l' = const (l ~ ln Y); for A and B always the first.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Edge { Power, Log, Free}
/// y[0] = YE, then n nodes; g[i] - (l/Y - 1, A - 1, B - 1)/Y at node y[i + 1]; eta - phi, psi, A; pin - held fixed instead of one of the equations (None - the ordinary system).
#[derive(Clone)]
pub struct Curve { pub y: Vec<f64>, pub g: Vec<[f64; 3]>, pub eta: [f64; 3], pub err: f64, pub steps: usize, pub yc: f64, pub edge: Edge, d: std::sync::Arc<Vec<[Vec<f64>; 3]>> }
impl Curve {
    /// Start from the function Y -> (l/Y, A, B).
    pub fn new(n: usize, ym: f64, yc: f64, edge: Edge, eta: [f64; 3], f: &dyn Fn(f64) -> [f64; 3]) -> Curve { let (y, d) = cheb(n, ym, yc); let g = y[1..].iter().map(|y| f(*y).map(|x| (x - 1.) / y)).collect(); Curve { y, g, eta, err: f64::NAN, steps: 0, yc, edge, d: std::sync::Arc::new(d) } }
    fn raw(&self, i: usize) -> [[f64; 3]; 3] { std::array::from_fn(|k| { let mut o: [f64; 3] = std::array::from_fn(|q| self.d[i][q].iter().zip(&self.g).map(|(d, g)| d * g[k]).sum()); o[0] += 1.; o }) }
    /// Second derivative at the edge and its derivatives in f and Y f'.
    fn end(&self, k: usize, f: f64, f1: f64) -> (f64, f64, f64) { if k == 0 && self.edge == Edge::Log { (-f - 3. * f1, -1., -3.) } else { far(f, f1) } }
    /// Local data of node i: l/Y, l', Y l''; A, Y A', Y^2 A''; B likewise; eta.
    pub fn at(&self, i: usize) -> Loc { let mut r = self.raw(i); if i + 1 == self.y.len() { for k in (0..3).filter(|_| self.edge != Edge::Free) { r[k][2] = self.end(k, r[k][0], r[k][1]).0; } } let [l, a, b] = r; [l[0], l[0] + l[1], 2. * l[1] + l[2], a[0], a[1], a[2], b[0], b[1], b[2], self.eta[0], self.eta[1], self.eta[2]] }
    /// l_2, mu, tau.
    pub fn slopes(&self) -> [f64; 3] { let r = self.raw(0); r.map(|r| (r[0] - 1.) / self.y[0]) }
    /// Functions at any Y; beyond the edge - by the condition at the edge.
    pub fn look(&self, y: f64) -> [f64; 3] { if y > *self.y.last().unwrap() * (1. + 1e-12) { self.tail(y) } else { self.poly(y) } }
    fn tail(&self, y: f64) -> [f64; 3] { let n = self.g.len(); let ym = self.y[n]; let r = self.raw(n); let x = (y / ym).ln(); std::array::from_fn(|k| if k == 0 && self.edge == Edge::Log { (r[0][0] + (r[0][0] + r[0][1]) * x) * ym / y } else if k == 0 && self.edge == Edge::Free { (r[0][0] + (r[0][0] + r[0][1]) * x + 0.5 * (r[0][0] + 3. * r[0][1] + r[0][2]) * x * x) * ym / y } else if r[k][0] > 0.1 { r[k][0] * (x * r[k][1] / r[k][0]).exp() } else { r[k][0] + r[k][1] * x }) }
    /// The polynomial itself, slightly beyond the edge too.
    fn poly(&self, y: f64) -> [f64; 3] { let n = self.g.len(); let ym = self.y[n];
        let t = |y: f64| (1. + y / self.yc).ln(); let ts: Vec<f64> = (1..=n).map(|i| { let tm = t(ym); 0.5 * tm * (1. - (PI * i as f64 / n as f64).cos()) }).collect(); let x = t(y); std::array::from_fn(|k| 1. + y * (0..n).map(|i| self.g[i][k] * (0..n).filter(|j| *j != i).map(|j| (x - ts[j]) / (ts[i] - ts[j])).product::<f64>()).sum::<f64>())
    }
    /// The same functions on another grid.
    pub fn regrid(&self, n: usize, ym: f64, edge: Edge) -> Curve { let mut c = Curve::new(n, ym, self.yc, edge, self.eta, &|y| self.look(y)); c.eta = self.eta; c }
    /// Smallest l' + Y l'' over the nodes and its Y: at zero the photon along the field degenerates at large momenta.
    pub fn bend(&self) -> (f64, f64) { (0..self.y.len()).map(|i| { let u = self.at(i); (u[1] + u[2], self.y[i]) }).fold((f64::INFINITY, 0.), |a, b| if b.0 < a.0 { b } else { a }) }
    /// Line for printing.
    pub fn line(&self, m: &Mixed) -> String { let n = self.g.len(); let (u, y, g, s) = (self.at(n), self.y[n], self.gap(m), self.bend()); format!("{:?} Y {y:.4} ({n} nodes): eta {:.4?}, eta_phi/2 + eta_psi {:.4}; edge l/Y {:.4}, Y l' {:.4}, l' + Y l'' {:.1e}, A {:.3}, B {:.3}; margin {:.1e} at Y {:.3}, z {:.2}; smallest l' + Y l'' {:.1e} at Y {:.3}; sign change {:.4?}", self.edge, self.eta, 0.5 * self.eta[0] + self.eta[1], u[0], u[1] * y, u[1] + u[2], u[3], u[6], g.0, g.1, g.2, s.0, s.1, m.turn(self)) }
    /// A slightly farther edge: by the same polynomial, not by the condition at the edge.
    pub fn stretch(&self, n: usize, ym: f64) -> Curve { Curve::new(n, ym, self.yc, Edge::Free, self.eta, &|y| self.poly(y)) }
    /// Margin to the threshold (Mixed::gap): the smallest over the nodes, Y and z of that place.
    pub fn gap(&self, m: &Mixed) -> (f64, f64, f64) { let mut o = (f64::INFINITY, 0., 0.); for i in 0..self.y.len() { let u = self.at(i); let g = m.gap(self.y[i], u[1], u[2]).unwrap_or((f64::NAN, 0.)); if !(g.0 >= o.0) { o = (g.0, self.y[i], g.1); } } o }
}
impl Mixed {
    /// Y where the coefficient of the second derivatives changes sign along the solution (linear between nodes).
    pub fn turn(&self, c: &Curve) -> Vec<f64> { let v: Vec<f64> = (0..c.y.len()).map(|i| self.heat(c.y[i], &c.at(i)).map_or(f64::NAN, |h| h[1])).collect(); (1..v.len()).filter(|i| v[i - 1] * v[*i] < 0.).map(|i| c.y[i - 1] + (c.y[i] - c.y[i - 1]) * v[i - 1] / (v[i - 1] - v[i])).collect() }
    fn miss(&self, c: &Curve) -> Option<Vec<[f64; 3]>> { let n = c.y.len(); std::thread::scope(|t| { let h: Vec<_> = (0..2).map(|k| t.spawn(move || (0..n).skip(k).step_by(2).map(|i| self.residual(c.y[i], &c.at(i)).map(|r| (i, r))).collect::<Option<Vec<_>>>())).collect(); let mut o = vec![[0.; 3]; n]; for h in h { for (i, r) in h.join().unwrap()? { o[i] = r; } } Some(o) }) }
    fn size(c: &Curve, r: &[[f64; 3]]) -> f64 { let mut e = 0f64; for (i, r) in r.iter().enumerate() { let u = c.at(i); for (k, r) in r.iter().enumerate() { let x = r.abs() / (u[3 * k].abs() + 0.1); e = if x.is_nan() { f64::INFINITY } else { e.max(x) }; } } e }
    /// System matrix: rows - equations at nodes (the first is Y -> 0), columns - g and eta.
    fn matrix(&self, c: &Curve) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = c.g.len(); let big = 3 * n + 3; let rows = std::thread::scope(|t| { let h: Vec<_> = (0..2).map(|k| t.spawn(move || (0..=n).skip(k).step_by(2).map(|i| { let u = c.at(i); let m = self.moments(c.y[i], u[1], u[2])?; self.local(c.y[i], &u, &m).map(|x| (i, x)) }).collect::<Option<Vec<_>>>())).collect(); let mut o = vec![]; for h in h { o.extend(h.join().unwrap()?); } Some(o) })?;
        let mut a = vec![0.; big * big]; let mut b = vec![0.; big]; for (i, (r, j)) in rows { let raw = c.raw(i); for q in 0..3 { let row = 3 * i + q; b[row] = -r[q]; let a = &mut a[row * big..(row + 1) * big]; for k in 0..3 { let v = &j[q][3 * k..3 * k + 3]; let (mut x, mut y, mut z) = if k == 0 { (v[0] + v[1], v[1] + 2. * v[2], v[2]) } else { (v[0], v[1], v[2]) }; if i == n && c.edge != Edge::Free { let (_, p, s) = c.end(k, raw[k][0], raw[k][1]); x += z * p; y += z * s; z = 0.; } for g in 0..n { a[3 * g + k] += x * c.d[i][0][g] + y * c.d[i][1][g] + z * c.d[i][2][g]; } a[3 * n + k] = j[q][9 + k]; } } } Some((a, b))
    }
    /// Coefficients of the equations at a node: of l', Y l'' (the first, multiplied by Y), of Y^2 A'' and Y^2 B''. The former selection at the far edge is valid while the sign of the second derivatives is negative.
    pub fn heat(&self, y: f64, u: &Loc) -> Option<[f64; 4]> { let m = self.moments(y, u[1], u[2])?; let (_, j) = self.local(y, u, &m)?; Some([j[0][1] * y, j[0][2] * y, j[1][5], j[2][8]]) }
    /// Leads the solution with a free edge up to end by steps in Y (no more than 10 %): the start is the same polynomial slightly beyond the edge, on the full grid; the check is on a grid denser by 8 nodes and on the former eta (they do not depend on the edge). If small steps do not go - a jump of 1.2-3 times with continuation in ln Y: before the sign change point the system is almost degenerate, beyond it - not.
    pub fn follow(&self, x: &Curve, end: f64, show: &mut dyn FnMut(&Curve)) -> Curve {
        let same = |a: &Curve, e: f64| (0..3).all(|k| (a.eta[k] - x.eta[k]).abs() < e); let both = |a: Curve, n: usize, y: f64, e: f64| self.trace(&a).filter(|a| same(a, 0.01)).and_then(|a| self.trace(&a.regrid(n + 8, y, Edge::Free))).filter(|d| same(d, e));
        let mut c = x.clone(); let (mut q, mut n) = (1.05f64, x.g.len()); while *c.y.last().unwrap() < end { let y0 = *c.y.last().unwrap(); let y = (y0 * q).min(end);
            match both(c.stretch(n, y), n, y, 1e-4) { Some(d) => { c = d; q = (q * q).min(1.1); show(&c); } None => { q = q.sqrt(); if q < 1.003 { if n < 60 { n += 8; q = 1.05; continue; }
                match [1.2, 1.4, 1.7, 2., 2.5, 3.].iter().flat_map(|f| [28, 36, 44].map(|n| (*f, n))).find_map(|(f, n)| both(c.regrid(n, y0 * f, Edge::Free), n, y0 * f, 1e-3)) { Some(d) => { c = d; n = c.g.len(); q = 1.05; show(&c); } None => break } } } } }
        c
    }
    /// Newton with step subdivision.
    pub fn trace(&self, start: &Curve) -> Option<Curve> {
        let mut c = start.clone(); let n = c.g.len(); c.err = Self::size(&c, &self.miss(&c)?);
        for step in 0..60 { c.steps = step; if c.err < 1e-10 { return Some(c); } let (mut a, mut b) = self.matrix(&c)?; dense(3 * n + 3, &mut a, 1, &mut b)?; let mut t = 1.;
            loop { let mut v = c.clone(); for (g, d) in v.g.iter_mut().zip(b.chunks(3)) { for k in 0..3 { g[k] += t * d[k]; } } for k in 0..3 { v.eta[k] += t * b[3 * n + k]; } if v.eta[2] > -4. { if let Some(r) = self.miss(&v) { v.err = Self::size(&v, &r); if v.err < c.err * (1. - 0.1 * t) { c = v; break; } } } t *= 0.5; if t < 1e-4 { return (c.err < 1e-8).then_some(c); } } }
        None
    }
}
/// Walk in x = ln Y beyond the sign change point at the found eta. Only for the Reg::Zero regulator: its fast layers die out there, Reg::Field has growing ones, and the answer would depend on the start. The start should not be taken right at the point: just beyond it there is a narrow band of growth. Radau IIA of order 5 for (f, f_x), f = l/Y, A, B; the grid in |q| is refined at the place of the smallest margin.
pub struct March<'a> { p: &'a Point, m: Mixed, eta: [f64; 3], /** points per segment at the margin place, 1 or 2 */ fine: usize, /** edge in |q| */ top: f64, /** Y where l' + Y l'' changes sign from plus to minus: maximum of Y l'; there also l' and the margin */ pub peak: Option<[f64; 3]>, pub x: f64, pub f: [f64; 3], pub v: [f64; 3], w: [f64; 3], /** l' + Y l'' after the last step */ pub s: f64, pub gap: (f64, f64), /** accepted steps */ pub evals: usize }
const S6: f64 = 2.449489742783178;
const RA: [[f64; 3]; 3] = [[(88. - 7. * S6) / 360., (296. - 169. * S6) / 1800., (-2. + 3. * S6) / 225.], [(296. + 169. * S6) / 1800., (88. + 7. * S6) / 360., (-2. - 3. * S6) / 225.], [(16. - S6) / 36., (16. + S6) / 36., 1. / 9.]];
const RC: [f64; 3] = [(4. - S6) / 10., (4. + S6) / 10., 1.];
type State = ([f64; 3], [f64; 3]);
impl<'a> March<'a> {
    pub fn new(p: &'a Point, m: Mixed, c: &Curve, fine: usize, top: f64) -> March<'a> { let n = c.y.len() - 1; let r = c.raw(n); let mut o = March { p, m, eta: c.eta, fine, top, peak: None, x: c.y[n].ln(), f: r.map(|r| r[0]), v: r.map(|r| r[1]), w: [0.; 3], s: 0., gap: (1., 0.5), evals: 0 }; let u = Self::loc(&o.f, &o.v, &[0.; 3], &o.eta); o.gap = o.m.gap(c.y[n], u[1], u[2]).unwrap_or((0.1, 0.5)); o.mesh(); o }
    /// f, f_x, f_xx -> local data.
    fn loc(f: &[f64; 3], v: &[f64; 3], w: &[f64; 3], e: &[f64; 3]) -> Loc { [f[0], f[0] + v[0], v[0] + w[0], f[1], v[1], w[1] - v[1], f[2], v[2], w[2] - v[2], e[0], e[1], e[2]] }
    /// Segments in |q|: the width at the margin place is of order sqrt(margin), further each is twice as wide.
    fn mesh(&mut self) {
        let top = self.top; let q0 = self.gap.1.sqrt().clamp(0.05, top - 0.2); let w = (0.5 * self.gap.0.max(1e-9).sqrt()).min(0.3) / self.fine as f64; let mut e = vec![0., q0, top]; let mut d = w; while d < top { if q0 - d > 0.5 * d { e.push(q0 - d); } if q0 + d < top - 0.5 * d { e.push(q0 + d); } d *= 2.; } e.sort_by(f64::total_cmp); for _ in 1..self.fine { let mut m: Vec<f64> = e.windows(2).map(|x| 0.5 * (x[0] + x[1])).collect(); e.append(&mut m); e.sort_by(f64::total_cmp); }
        // large segments are cut down to 0.45: the regulator changes on a scale of unity
        let mut s = vec![0.]; for x in e.windows(2) { let k = ((x[1] - x[0]) / 0.45).ceil() as usize; for i in 1..=k { s.push(x[0] + (x[1] - x[0]) * i as f64 / k as f64); } } let gl = gauss_nodes(8);
        self.m.sites = s.windows(2).flat_map(|x| gl.iter().map(move |g| (0.5 * (x[0] + x[1]) + 0.5 * (x[1] - x[0]) * g.0, 0.5 * (x[1] - x[0]) * g.1))).map(|(q, w)| Site::one(self.p, q * q, w * 2. * q * q * q / (16. * PI * PI))).collect(); self.m.ff = vec![[1.; 6]; self.m.sites.len()];
    }
    /// One step h: Newton in the second derivatives at three points.
    fn step(&self, x: f64, s: &State, h: f64, k0: &[[f64; 3]; 3]) -> Option<(State, [[f64; 3]; 3])> {
        let (f, v) = s; let m = &self.m; let mut k = *k0; let all = |k: &[[f64; 3]; 3]| -> [State; 3] { let vs: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|q| v[q] + h * (0..3).map(|j| RA[i][j] * k[j][q]).sum::<f64>())); std::array::from_fn(|i| (std::array::from_fn(|q| f[q] + h * (0..3).map(|j| RA[i][j] * vs[j][q]).sum::<f64>()), vs[i])) };
        let ys: [f64; 3] = RC.map(|c| (x + c * h).exp()); let locs = |k: &[[f64; 3]; 3]| -> [Loc; 3] { let a = all(k); std::array::from_fn(|i| Self::loc(&a[i].0, &a[i].1, &k[i], &self.eta)) }; let a2: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|l| RA[i][l] * RA[l][j]).sum()));
        let miss = |k: &[[f64; 3]; 3]| -> Option<f64> { let u = locs(k); let mut e = 0f64; for i in 0..3 { if !(m.gap(ys[i], u[i][1], u[i][2])?.0 > 0.) { return None; } let r = m.residual(ys[i], &u[i])?; e = r.iter().fold(e, |a, b| if b.is_nan() { f64::INFINITY } else { a.max(b.abs()) }); } Some(e) };
        let mut e = miss(&k)?; for _ in 0..25 { if e < 1e-11 { break; } let u = locs(&k); let (mut a, mut b) = (vec![0.; 81], vec![0.; 9]); let mo: Option<Vec<_>> = std::thread::scope(|t| { let u = &u; let ys = &ys; let hs: Vec<_> = (0..2).map(|c| t.spawn(move || (0..3).skip(c).step_by(2).map(|i| m.local(ys[i], &u[i], &m.moments(ys[i], u[i][1], u[i][2])?).map(|x| (i, x))).collect::<Option<Vec<_>>>())).collect(); let mut o = vec![]; for h in hs { o.extend(h.join().unwrap()?); } Some(o) });
            for (i, (r, j)) in mo? { for q in 0..3 { b[3 * i + q] = -r[q]; for l in 0..3 { for w in 0..3 { let d = &j[q][3 * w..3 * w + 3]; let (df, dv, dw) = if w == 0 { (d[0] + d[1], d[1] + d[2], d[2]) } else { (d[0], d[1] - d[2], d[2]) }; a[(3 * i + q) * 9 + 3 * l + w] = df * h * h * a2[i][l] + dv * h * RA[i][l] + if i == l { dw } else { 0. }; } } } }
            dense(9, &mut a, 1, &mut b)?; let mut t = 1.; loop { let mut n = k; for i in 0..3 { for q in 0..3 { n[i][q] += t * b[3 * i + q]; } } if let Some(z) = miss(&n) { if z < e * (1. - 0.1 * t) { k = n; e = z; break; } } t *= 0.5; if t < 1e-3 { if e < 1e-8 { return Some((all(&k)[2], k)); } return None; } } }
        (e < 1e-8).then(|| (all(&k)[2], k))
    }
    /// l', Y l'' at the last point and the smallest determinant (h, A) relative to the free one at z > 2, where there is no scalar mode threshold, with its z.
    pub fn end(&self) -> [f64; 4] { let u = Self::loc(&self.f, &self.v, &self.w, &self.eta); let y = self.x.exp(); let (mut o, mut at) = (f64::INFINITY, 0.); for i in 0..self.m.sites.len() { let z = self.m.sites[i].z; if z > 2. { let g = self.m.pivots(i, y, u[1], u[2]).iter().map(|p| p.1).product::<f64>(); if g < o { o = g; at = z; } } } [u[1], u[2], o, at] }
    /// Up to x = end with step error tol (two half-steps against a whole one); show - after each accepted step. False if the step became less than 1e-7.
    pub fn run(&mut self, end: f64, tol: f64, show: &mut dyn FnMut(&March)) -> bool {
        let mut h = 0.02f64; let mut k = [[0.; 3]; 3]; while self.x < end - 1e-12 { let t = h.min(end - self.x); let s = (self.f, self.v); let two = (|| { let (a, ka) = self.step(self.x, &s, t, &k)?; let (b, kb) = self.step(self.x, &s, 0.5 * t, &ka)?; let (c, kc) = self.step(self.x + 0.5 * t, &b, 0.5 * t, &[ka[2]; 3])?; let _ = kb; let e = (0..3).map(|q| (a.0[q] - c.0[q]).abs().max(0.1 * (a.1[q] - c.1[q]).abs())).fold(0., f64::max); Some((c, kc, e)) })();
            match two { Some((c, kc, e)) if e < tol => { self.x += t; (self.f, self.v) = c; k = [kc[2]; 3]; self.w = kc[2]; let u = Self::loc(&c.0, &c.1, &kc[2], &self.eta); let s1 = u[1] + u[2]; if self.peak.is_none() && self.s > 0. && s1 <= 0. { self.peak = Some([(self.x - t * s1 / (s1 - self.s)).exp(), u[1] - u[2] * t * s1 / (self.s - s1), self.gap.0]); } self.s = s1; if let Some(g) = self.m.gap(self.x.exp(), u[1], u[2]) { self.gap = g; } self.mesh(); self.evals += 1; show(self); h = t * (0.8 * (tol / e.max(1e-300)).powf(1. / 6.)).clamp(0.3, 2.); } Some((_, _, e)) => h = t * (0.8 * (tol / e).powf(1. / 6.)).clamp(0.1, 0.7), None => h = 0.3 * t } if h < 1e-7 && end - self.x > 1e-7 { return false; } } true
    }
}
/// Gauss-Legendre nodes and weights on [-1, 1].
fn gauss_nodes(m: usize) -> Vec<(f64, f64)> { (0..m).map(|i| { let mut x = (PI * (i as f64 + 0.75) / (m as f64 + 0.5)).cos(); let mut dp = 1.; for _ in 0..60 { let (mut p, mut q) = (1., 0.); for k in 0..m { let r = q; q = p; p = ((2 * k + 1) as f64 * x * q - k as f64 * r) / (k + 1) as f64; } dp = m as f64 * (x * p - q) / (x * x - 1.); x -= p / dp; } (x, 2. / ((1. - x * x) * dp * dp)) }).collect() }
