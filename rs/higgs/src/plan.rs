//! ext::linear with stored geometry: the integration grid, the vertices and the positions of the form factors in the splines do not depend on the couplings, so they are computed once (s = 0). Plan::run - eta as a linear function of the dimensions in the regulators, mass without form; Plan::all - eta and mass at given dimensions, the mass form and both matter regulators.
//! Where matter has the soft momentum, k = |q| does not depend on the angle or on p, and the forms are taken once per |q|; where the graviton has it, the branches are taken once per |q|.
use crate::{ext::*, *};
/// Where the point z lies in the Form splines: segment and fraction in the eta spline over axis, d axis / dz, segment and fraction in the ln zeta spline, addition 0.5 ln(z / top) beyond the last node.
#[derive(Clone, Copy)]
struct Spot { i: u32, j: u32, a: f64, dv: f64, b: f64, tail: f64 }
/// Spline axes common to the three fields.
struct Axes { v: Vec<f64>, u: Vec<f64>, top: f64 }
impl Axes {
    fn new(z: &[f64]) -> Axes { Axes { v: z.iter().map(|z| axis(*z).0).collect(), u: z.iter().map(|z| (z + SOFT).ln()).collect(), top: z[z.len() - 1] } }
    fn spot(&self, z: f64) -> Spot { let t = z.min(self.top); let (v, dv) = axis(t); let u = (t + SOFT).ln(); let find = |x: &[f64], v: f64| { let i = x.partition_point(|x| *x <= v).clamp(1, x.len() - 1); (i as u32, (v - x[i - 1]) / (x[i] - x[i - 1])) }; let ((i, a), (j, b)) = (find(&self.v, v), find(&self.u, u)); Spot { i, j, a, dv: if z < self.top { dv } else { 0. }, b, tail: if z > self.top { 0.5 * (z / self.top).ln() } else { 0. } } }
}
/// Field form for fast computation: polynomials (Horner) on the segments of the splines eta - eta(0) and ln zeta in the fraction of the segment.
struct Fast { eta: Vec<[f64; 5]>, log: Vec<[f64; 4]>, end: f64 }
/// zeta, eta - eta(0) and its derivative with respect to z.
type Val = (f64, f64, f64);
impl Fast {
    fn new(f: &Form, ax: &Axes) -> Fast {
        let n = ax.v.len();        let Some((e, l, e0, top)) = &f.e else { return Fast { eta: vec![[0.; 5]; n], log: vec![[0.; 4]; n], end: 0. } };
        assert!(e.v == ax.v && l.x == ax.u, "form on other nodes");
        // y = (1 - t) y0 + t y1 + h^2 / 6 ((s^3 - s) k0 + (t^3 - t) k1), s = 1 - t
        let cut = |x: &[f64], y: &[f64], k: &[f64], i: usize| { let h = x[i] - x[i - 1]; let q = h * h / 6.; ([y[i - 1], y[i] - y[i - 1] - q * (2. * k[i - 1] + k[i]), 3. * q * k[i - 1], q * (k[i] - k[i - 1])], h) };
        let mut o = Fast { eta: vec![[0.; 5]; n], log: vec![[0.; 4]; n], end: e.at(*top).0 - e0 }; for i in 1..n { let (c, h) = cut(&e.v, &e.y, &e.k, i); o.eta[i] = [c[0] - e0, c[1], c[2], c[3], 1. / h]; o.log[i] = cut(&l.x, &l.y, &l.k, i).0; } o
    }
    #[inline]
    fn zeta(&self, s: &Spot) -> f64 { let c = &self.log[s.j as usize]; let t = s.b; (c[0] + t * (c[1] + t * (c[2] + t * c[3])) + s.tail * self.end).exp() }
    #[inline]
    fn at(&self, s: &Spot) -> Val { let c = &self.eta[s.i as usize]; let t = s.a; (self.zeta(s), c[0] + t * (c[1] + t * (c[2] + t * c[3])), (c[1] + t * (2. * c[2] + 3. * t * c[3])) * c[4] * s.dv) }
}
/// Spline over axis as polynomials on segments.
fn poly(f: &Fun) -> Vec<[f64; 4]> { let mut o = vec![[0.; 4]; f.v.len()]; for i in 1..o.len() { let q = (f.v[i] - f.v[i - 1]).powi(2) / 6.; o[i] = [f.y[i - 1], f.y[i] - f.y[i - 1] - q * (2. * f.k[i - 1] + f.k[i]), 3. * q * f.k[i - 1], q * (f.k[i] - f.k[i - 1])]; } o }
/// Segment fractions and weights for the differences at close points, as in ext::pair.
const NEAR: [(f64, f64); 4] = [(0.0694318442029737, 0.1739274225687269), (0.3300094782075719, 0.3260725774312731), (0.6699905217924281, 0.3260725774312731), (0.9305681557970263, 0.1739274225687269)];
/// Matter momentum k paired with the external p: its square, its position in the splines and, if it is close to p, the positions of intermediate points for differences in the squares and in the momenta themselves.
struct Pair { zk: f64, kk: f64, s: Spot, sq: Option<Box<[(f64, Spot); 4]>>, li: Option<Box<[(f64, Spot); 4]>> }
impl Pair {
    fn new(ax: &Axes, p: f64, zk: f64) -> Pair { let kk = zk.sqrt(); let pp = p * p; let near = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| ((b - a).abs() <= 0.1 * (a + b)).then(|| Box::new(NEAR.map(|(t, _)| { let x = a + t * (b - a); (x, ax.spot(f(x))) }))); Pair { zk, kk, s: ax.spot(zk), sq: near(pp, zk, &|x| x), li: near(p, kk, &|x| x * x) } }
}
/// Field form at p itself: F, F' and H, H' in D-slash.
struct Own { f: f64, f1: f64, h: f64, h1: f64, zeta: f64 }
impl Own { fn new(f: &Fast, s: &Spot, p: f64) -> Own { let (z, e, _) = f.at(s); Own { f: p * p * z, f1: z * (1. + 0.5 * e), h: p * z, h1: z * (1. + e), zeta: z } } }
/// F[p^2, k^2] and F[p^2, p^2, k^2]; zeta - form at k.
#[inline]
fn square(f: &Fast, o: &Own, p: f64, k: &Pair, zeta: f64) -> (f64, f64) {
    if let Some(n) = &k.sq { return n.iter().zip(&NEAR).fold((0., 0.), |s, ((x, at), (t, w))| { let (z, e, d) = f.at(at); (s.0 + w * z * (1. + 0.5 * e), s.1 + w * (1. - t) * z * (e * (1. + 0.5 * e) / (2. * x) + 0.5 * d)) }); }
    let d = k.zk - p * p; let x = (k.zk * zeta - o.f) / d; (x, (x - o.f1) / d)
}
/// H[p, g k] and H[p, p, g k] at g = 1, -1.
#[inline]
fn dirac(f: &Fast, o: &Own, p: f64, k: &Pair, zeta: f64) -> [(f64, f64); 2] {
    let far = |m: f64| { let d = m - p; let x = (m * zeta - o.h) / d; (x, (x - o.h1) / d) };
    let up = if let Some(n) = &k.li { n.iter().zip(&NEAR).fold((0., 0.), |s, ((x, at), (t, w))| { let (z, e, d) = f.at(at); (s.0 + w * z * (1. + e), s.1 + w * (1. - t) * z * (e * (1. + e) / x + 2. * x * d)) }) } else { far(k.kk) }; [up, far(-k.kk)]
}
/// Vertices at the point, for spin 2 and scalar: (p h k)^2; tau at g = 1, -1; eight photon sums (ext::Bits).
type Node = [[f64; 11]; 2];
/// Point where the graviton has the soft momentum: weight, vertices, matter momentum and the regulator there (1 / P, 1 / sqrt P).
struct Soft { w: f64, node: Node, k: Pair, g: [f64; 2] }
/// Point where matter has the soft momentum: weight, vertices, square of the graviton momentum.
struct Hard { w: f64, node: Node, zq: f64 }
/// Regulator and matter momentum at k = q: P, r, r_t.
struct Line1 { z: f64, soft: Vec<Soft>, hard: Vec<Hard>, k: Pair, g: [f64; 3] }
struct Side { p: f64, s: Spot, line: Vec<Line1> }
pub struct Plan { /** regulator a exp(-z^2) */ pub a: f64, z: Vec<f64>, ax: Axes, side: Vec<Side>, card: Card, c: f64, /** points |q| up to 2.7: they are common to all p */ low: usize, own: bool }
/// Branches of both gravitons: z -> [(A, Y) of spin 2, (A, Y) of the scalar].
pub type Both<'a> = &'a (dyn Fn(f64) -> [(f64, f64); 2] + Sync);
impl Plan {
    /// z - eta nodes (the first is zero), the others are squares of external momenta; a - regulator a exp(-z^2); (n, na) - grid, as in ext::at.
    pub fn new(z: &[f64], a: f64, grid: (usize, usize), th: usize) -> Plan { Plan::to(z, a, grid, 2.7, false, th) }
    /// top - top of |q| for the graviton rate: 2.7 is enough for the regulator rate, the full propagator rate needs more. own - the rate of the field itself is full too: -eta(z) F(z) is added to the regulator rate, that is, (2 - eta(0)) F - 2 z F', and for the Weyl mass omega Y - 2 z Y' (Mass::omega); only with fixed = false; acts in all and solve, not in run. Above 2.7 the segment length grows, and there is a boundary at the external momentum: the angle average has a kink there.
    pub fn to(z: &[f64], a: f64, (n, na): (usize, usize), top: f64, own: bool, th: usize) -> Plan {
        let ax = Axes::new(z); let c = 0.5; let (gl, ga) = (legendre(8), legendre(na)); let h = 2.7 / n as f64; let reg = |z: f64| { let r = a * (-z * z).exp(); (z + r, r, 2. * r * (1. + 2. * z * z)) };
        let node = |p: f64, qv: V4, kv: V4| -> Node { let (qq, kk) = (dot(&qv, &qv).sqrt(), dot(&kv, &kv).sqrt()); let (ck, l) = (kv[0] / kk, [p + 0.5 * qv[0], 0.5 * qv[1], 0., 0.]); let mut o = [[0.; 11]; 2];
            for (j, h) in modes(&qv.map(|x| x / qq)).iter().enumerate() { let o = &mut o[j / 5]; let v = mv(h, &l); let (v2, pk) = (dot(&v, &v), v[0] * dot(&v, &kv) / kk); o[0] += (p * mv(h, &kv)[0]).powi(2); for (i, g) in [1., -1.].into_iter().enumerate() { o[1 + i] += 0.25 * (v2 * (1. - g * ck) + 2. * g * pk); } for (o, b) in o[3..].iter_mut().zip(bits(h, p, &kv, c)) { *o += b; } } o };
        let make = |p: f64| -> Side { let mut line = vec![]; let mut cut: Vec<(f64, f64)> = (0..n).map(|i| (h * i as f64, h)).collect(); if top > 2.7 { let m = ((top / 2.7).ln() / 0.35).ceil() as usize; let mut e: Vec<f64> = (0..=m).map(|i| 2.7 * (top / 2.7).powf(i as f64 / m as f64)).collect(); if p > 2.7 && p < top { e.push(p); e.sort_by(f64::total_cmp); } cut.extend(e.windows(2).filter(|e| e[1] - e[0] > 1e-9).map(|e| (e[0], e[1] - e[0]))); }
            for (i, (from, h)) in cut.into_iter().enumerate() { for (x, wx) in &gl { let q = from + h * (0.5 + 0.5 * x); let mu = 0.5 * h * wx * 2. * q.powi(3) / (16. * PI * PI); let (mut soft, mut hard) = (vec![], vec![]);
            for (t, wt) in &ga { let th = 0.5 * PI * (t + 1.); let w = mu * wt * th.sin().powi(2); let (sn, cs) = th.sin_cos(); let s = [q * cs, q * sn, 0., 0.];
                let kv = [p + s[0], s[1], 0., 0.]; let zk = dot(&kv, &kv); if zk >= 1e-18 { let g = reg(zk); soft.push(Soft { w, node: node(p, s, kv), k: Pair::new(&ax, p, zk), g: [1. / g.0, 1. / g.0.sqrt()] }); }
                let qv = [s[0] - p, s[1], 0., 0.]; let zq = dot(&qv, &qv); if zq >= 1e-18 && (own || i < n) { hard.push(Hard { w, node: node(p, qv, s), zq }); } }
            let g = reg(q * q); line.push(Line1 { z: q * q, soft, hard, k: Pair::new(&ax, p, q * q), g: [g.0, g.1, g.2] }); } } Side { p, s: ax.spot(p * p), line } };
        let p: Vec<f64> = z[1..].iter().map(|z| z.sqrt()).collect(); let side = spread(p.len(), th, |i| make(p[i])); Plan { a, z: z.to_vec(), side, card: Card::new(z), ax, c, low: 8 * n, own }
    }
    /// The same as ext::at_by at each external momentum (without spin 2 shares); e - dimensions in the regulators.
    pub fn all(&self, fd: &Fields, e: &(dyn Fn(f64) -> [f64; 3] + Sync), leg: Both, th: usize) -> Vec<At> { self.all_by(fd, e, leg, false, th) }
    /// split - hh vertices for phi, ψ and the Yukawa without forms (second differences of F, H, Y are zero): for when their momentum dependence is computed by diagrams separately (rs/joint). For the vector they remain.
    pub fn all_by(&self, fd: &Fields, e: &(dyn Fn(f64) -> [f64; 3] + Sync), leg: Both, split: bool, th: usize) -> Vec<At> {
        let f = [&fd.phi, &fd.psi, &fd.a].map(|f| Fast::new(f, &self.ax)); let (c, fixed) = (self.c, fd.fixed); assert!(!(self.own && fixed), "own with the regulator Z(0) r: the rate of F would require eta(z), but eta(0) arrives here"); let ms = fd.mass.f.as_ref().map(|m| { assert!(m.v == self.ax.v, "mass on other nodes"); poly(m) }); let mass = |s: &Spot| -> f64 { ms.as_ref().map_or(1., |m| { let (c, t) = (&m[s.i as usize], s.a); c[0] + t * (c[1] + t * (c[2] + t * c[3])) }) };
        // branches and dimensions on the |q| grid common to all p
        let rate = e; let same: Vec<([f64; 2], [f64; 3])> = self.side[0].line.iter().take(self.low).map(|l| (leg(l.z).map(|(a, y)| -y / (a * a)), e(l.z))).collect();
        spread(self.side.len(), th, |i| { let sd = &self.side[i]; let (p, pp) = (sd.p, sd.p * sd.p); let o = [0, 1, 2].map(|i| Own::new(&f[i], &sd.s, p)); let faa0 = (o[2].f1 - o[2].zeta) / pp; let (y0, y1) = fd.mass.at(pp); let mut e = [0f64; 4];
            let still = [((c / 2. - 0.25) * o[0].f + o[0].f1 * (1. - c) * pp / 4.) / o[0].f, ((c / 2. - 0.25) * o[1].h + o[1].h1 * p * (3. / 8. - c / 2.) / 4.) / o[1].h, 0., (c / 2. - 0.25) * y0 + 2. * pp * y1 * (3. / 8. - c / 2.) / 4.];
            // Y[p, g k] and Y[p, p, g k]; y - Y at k
            let part = |k: f64, y: f64| -> [(f64, f64); 2] { [k, -k].map(|m| { if ms.is_none() { return (0., 0.); } let d = m - p; if d.abs() <= 0.02 * (p + k) { return fd.mass.dif(p, m); } let x = (y - y0) / d; (x, (x - 2. * p * y1) / d) }) };
            for (j, l) in sd.line.iter().enumerate() { let (g, eta) = if j < self.low { same[j] } else { (leg(l.z).map(|(a, y)| -y / (a * a)), if self.own { rate(l.z) } else { [0.; 3] }) }; let all = 5. * g[0] + g[1];
                for s in &l.soft { let v: [f64; 11] = std::array::from_fn(|i| g[0] * s.node[0][i] + g[1] * s.node[1][i]); let zeta = [0, 1, 2].map(|i| f[i].zeta(&s.k.s)); let zk = s.k.zk; let own = |i: usize| if fixed { let (p, k) = if i == 1 { (1. / s.g[1], s.k.kk) } else { (1. / s.g[0], zk) }; 1. / (k * zeta[i] + p - k) } else { s.g[(i == 1) as usize] / zeta[i] }; let (g0, g1, g2) = (own(0), own(1), own(2));
                    let (f1, mut f2) = square(&f[0], &o[0], p, &s.k, zeta[0]); let mut d = dirac(&f[1], &o[1], p, &s.k, zeta[1]); let y = mass(&s.k.s); let mut m = part(s.k.kk, y); if split { f2 = 0.; for i in 0..2 { d[i].1 = 0.; m[i].1 = 0.; } }
                    e[0] += s.w * (all * still[0] + (f2 - f1 * f1 * g0) * v[0] / o[0].f); e[1] += s.w * (all * still[1] + 0.5 * ((d[0].1 - d[0].0 * d[0].0 * g1) * v[1] + (d[1].1 + d[1].0 * d[1].0 * g1) * v[2]) / o[1].h);
                    e[3] -= s.w * (all * still[3] + 0.5 * ((m[0].1 - 2. * d[0].0 * m[0].0 * g1 + d[0].0 * d[0].0 * g1 * g1 * y) * v[1] + (m[1].1 + 2. * d[1].0 * m[1].0 * g1 + d[1].0 * d[1].0 * g1 * g1 * y) * v[2]));
                    let (fab, faab) = square(&f[2], &o[2], p, &s.k, zeta[2]); let (two, one) = join(&v[3..], &[fab, faab, o[2].zeta, faa0, o[2].f1, o[2].f, zk * zeta[2]]); e[2] += s.w * (two - one * g2) / o[2].f; }
                if j >= self.low && !self.own { continue; } let mut v = [0f64; 11]; for s in &l.hard { let [(a, _), (b, _)] = leg(s.zq); let (a, b) = (s.w / a, s.w / b); for i in 0..11 { v[i] += a * s.node[0][i] + b * s.node[1][i]; } }
                let zeta = [0, 1, 2].map(|i| f[i].zeta(&l.k.s)); let g = [0, 1, 2].map(|i| { let g = legs2(zeta[i], l.z, l.g, i == 1, fixed); let f = if self.own { zeta[i] * if i == 1 { l.k.kk } else { l.z } * g[0] * g[0] } else { 0. }; (g[0], g[1] + (g[2] + f) * eta[i]) }); let (f1, _) = square(&f[0], &o[0], p, &l.k, zeta[0]); let d = dirac(&f[1], &o[1], p, &l.k, zeta[1]); let (fab, faab) = square(&f[2], &o[2], p, &l.k, zeta[2]); let y = mass(&l.k.s); let m = part(l.k.kk, y);
                e[0] -= f1 * f1 * v[0] / o[0].f * g[0].1; e[1] -= 0.5 * (d[0].0 * d[0].0 * v[1] - d[1].0 * d[1].0 * v[2]) / o[1].h * g[1].1; e[2] -= join(&v[3..], &[fab, faab, o[2].zeta, faa0, o[2].f1, o[2].f, l.z * zeta[2]]).1 / o[2].f * g[2].1;
                e[3] -= 0.5 * ((2. * d[0].0 * d[0].0 * g[1].0 * y - 2. * d[0].0 * m[0].0) * v[1] + (2. * d[1].0 * d[1].0 * g[1].0 * y + 2. * d[1].0 * m[1].0) * v[2]) * g[1].1;
                if self.own { let (y, slope) = fd.mass.at(l.z); e[3] -= 0.5 * (d[0].0 * d[0].0 * v[1] + d[1].0 * d[1].0 * v[2]) * g[1].0 * g[1].0 * (fd.mass.omega * y - 2. * l.z * slope); }
            } At { eta: [-e[0], -e[1], -e[2]], mass: -e[3], two: [0.; 4] } })
    }
    /// Self-consistent eta, form factors and mass (as ext::solve_eta_reg).
    pub fn solve(&self, leg: Both, o: Eta, from: Option<&Run>, fixed: bool, turns: usize, th: usize) -> Run { solve_with(self.z.clone(), o, from, true, fixed, turns, &|f, e| self.all(f, e, leg, th)) }
    /// At each external momentum - the same as ext::linear.
    pub fn run(&self, [phi, psi, a]: [&Form; 3], leg: Both, th: usize) -> Vec<([f64; 3], [Vec<f64>; 3])> {
        assert!(!self.own, "own - only in all and solve"); let n = self.ax.v.len(); let f = [phi, psi, a].map(|f| Fast::new(f, &self.ax)); let c = self.c;
        spread(self.side.len(), th, |i| { let sd = &self.side[i]; let (p, pp) = (sd.p, sd.p * sd.p); let o = [0, 1, 2].map(|i| Own::new(&f[i], &sd.s, p)); let faa0 = (o[2].f1 - o[2].zeta) / pp; let mut row = [0; 3].map(|_| vec![0.; n]); let mut cur = row.clone(); let mut e = [0f64; 3];
            // second variations without exchange, except the photon one: per mode
            let still = [((c / 2. - 0.25) * o[0].f + o[0].f1 * (1. - c) * pp / 4.) / o[0].f, ((c / 2. - 0.25) * o[1].h + o[1].h1 * p * (3. / 8. - c / 2.) / 4.) / o[1].h];
            for l in &sd.line {
                let g = leg(l.z).map(|(a, y)| -y / (a * a)); let all = 5. * g[0] + g[1];
                for s in &l.soft { let v: [f64; 11] = std::array::from_fn(|i| g[0] * s.node[0][i] + g[1] * s.node[1][i]); let zeta = [0, 1, 2].map(|i| f[i].zeta(&s.k.s)); let (f1, f2) = square(&f[0], &o[0], p, &s.k, zeta[0]); let d = dirac(&f[1], &o[1], p, &s.k, zeta[1]); let (g0, g1) = (s.g[0] / zeta[0], s.g[1] / zeta[1]);
                    e[0] += s.w * (all * still[0] + (f2 - f1 * f1 * g0) * v[0] / o[0].f); e[1] += s.w * (all * still[1] + 0.5 * ((d[0].1 - d[0].0 * d[0].0 * g1) * v[1] + (d[1].1 + d[1].0 * d[1].0 * g1) * v[2]) / o[1].h);
                    let (fab, faab) = square(&f[2], &o[2], p, &s.k, zeta[2]); let (two, one) = join(&v[3..], &[fab, faab, o[2].zeta, faa0, o[2].f1, o[2].f, s.k.zk * zeta[2]]); e[2] += s.w * (two - one * s.g[0] / zeta[2]) / o[2].f; }
                let mut v = [0f64; 11]; for s in &l.hard { let [(a, _), (b, _)] = leg(s.zq); let (a, b) = (s.w / a, s.w / b); for i in 0..11 { v[i] += a * s.node[0][i] + b * s.node[1][i]; } }
                let zeta = [0, 1, 2].map(|i| f[i].zeta(&l.k.s)); let [pk, r, rd] = l.g; let sq = pk.sqrt(); let (f1, _) = square(&f[0], &o[0], p, &l.k, zeta[0]); let d = dirac(&f[1], &o[1], p, &l.k, zeta[1]); let (fab, faab) = square(&f[2], &o[2], p, &l.k, zeta[2]);
                let k = [f1 * f1 * v[0] / o[0].f / (zeta[0] * pk * pk), 0.5 * (d[0].0 * d[0].0 * v[1] - d[1].0 * d[1].0 * v[2]) / o[1].h / (zeta[1] * pk), join(&v[3..], &[fab, faab, o[2].zeta, faa0, o[2].f1, o[2].f, l.k.zk * zeta[2]]).1 / o[2].f / (zeta[2] * pk * pk)];
                // derivative with respect to eta: r, for Weyl sqrt P - |k|; without eta - r_t, for Weyl r_t / (2 sqrt P)
                let (still, by) = ([rd, 0.5 * rd / sq, rd], [r, sq - l.k.kk, r]); for i in 0..3 { e[i] += k[i] * still[i]; self.card.put(l.z.min(self.ax.top), k[i] * by[i], &mut row[i], &mut cur[i]); }
            }
            for (r, c) in row.iter_mut().zip(&cur) { self.card.finish(r, c); } (e.map(|e| -e), row) })
    }
}
/// f(0), .., f(n - 1) in th threads.
fn spread<T: Send>(n: usize, th: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> { let next = std::sync::atomic::AtomicUsize::new(0); let mut o: Vec<(usize, T)> = std::thread::scope(|t| { let h: Vec<_> = (0..th.max(1)).map(|_| t.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= n { return o; } o.push((i, f(i))); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() }); o.sort_by_key(|v| v.0); o.into_iter().map(|v| v.1).collect() }
#[cfg(test)]
mod tests {
    use super::*;
    /// The stored geometry gives the same as ext::linear, with forms far from unity and without them.
    #[test]
    fn same_as_linear() {
        let (c, d) = (|z: f64| (0.2 / (1. + z), -0.2 / (1. + z).powi(2)), |z: f64| (0.05 / (1. + z), -0.05 / (1. + z).powi(2))); let st = State { s: 0., u: 0., w: 0.03, c: &c, d: &d, a: 2., frozen: false }; for (st, count, grid) in [(&st, PS.len(), (6, 16)), (&State { a: 1.3, ..st }, 18, (4, 21))] { let z: Vec<f64> = std::iter::once(0.).chain(PS[..count].iter().map(|p| p * p)).collect(); let card = Card::new(&z); let top = z[z.len() - 1]; /* with 18 nodes the last momentum 1.6 is below the regulator edge */
        let form = |a: f64, b: f64| Form::new(&z, &z.iter().map(|z| 0.3 + a * z / (1. + z) + b * z * (-z).exp()).collect::<Vec<_>>()); let leg = |two: bool, z: f64, _: f64, _: f64| { let r = st.a * (-z * z).exp(); st.leg(two, z, z + r, 1. - 2. * z * r) }; let plan = Plan::new(&z, st.a, grid, 4);
        for fd in [Fields { phi: form(-1., 0.5), psi: form(0.4, -0.3), a: form(2., 1.), mass: Mass::one(), fixed: false }, Fields::default()] { let got = plan.run([&fd.phi, &fd.psi, &fd.a], &|z| [leg(true, z, 0., 0.), leg(false, z, 0., 0.)], 4);
            for (p, (e, row)) in PS.iter().zip(&got) { let (want, by) = linear(st, &leg, &fd, *p, grid, &card, z.len(), top); for i in 0..3 { assert!((e[i] - want[i]).abs() < 1e-9 * (1. + want[i].abs()), "p {p} field {i}: {} {}", e[i], want[i]); for (a, b) in row[i].iter().zip(&by[i]) { assert!((a - b).abs() < 1e-9, "p {p} field {i}, response: {a} {b}"); } } } } }
    }
    /// Plan::all gives the same as ext::at_by, with field and mass forms and both matter regulators; the solutions agree.
    #[test]
    fn same_as_direct() { let z: Vec<f64> = std::iter::once(0.).chain(PS.iter().map(|p| p * p)).collect(); let a = 1.3; let zero = |_: f64| (0., 0.); let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a, frozen: false }; let grid = (2, 10); let plan = Plan::new(&z, a, grid, 4);
        let both = |z: f64| { let g = (-z * z).exp(); [(0.01 + 0.5 * z * z + 0.02 * g, 0.03 * g * (1. + z)), (-0.01 - 0.2 * z * z - 0.04 * g, -0.05 * g * (1. + z * z))] }; let leg = |two: bool, z: f64, _: f64, _: f64| both(z)[!two as usize]; let form = |a: f64, b: f64| Form::new(&z, &z.iter().map(|z| 0.3 + a * z / (1. + z) + b * z * (-z).exp()).collect::<Vec<_>>());
        for fixed in [false, true] { let fd = Fields { phi: form(-1., 0.5), psi: form(0.4, -0.3), a: form(2., 1.), mass: Mass::new(&z, &z.iter().map(|z| 1. - 0.3 * z / (2. + z)).collect::<Vec<_>>()), fixed }; let e = |z: f64| [0.3 - 0.1 * z / (1. + z), 0.1, -0.7 + 0.2 * (-z).exp()]; let got = plan.all(&fd, &e, &both, 4); let mut top = 0f64;
            for (p, g) in PS.iter().zip(&got) { let w = at_by(&st, &leg, &fd, &e, *p, grid.0, grid.1); for (g, w) in g.eta.iter().chain([&g.mass]).zip(w.eta.iter().chain([&w.mass])) { top = top.max((g - w).abs() / (1. + w.abs())); } } println!("fixed {fixed}: {top:.1e}"); assert!(top < 1e-9, "{top}");
            let o = Eta::default(); let (x, y) = (plan.solve(&both, o, None, fixed, 60, 4), solve_eta_reg(&st, &leg, o, None, &PS, true, fixed, grid, 60, 4)); assert!((x.yuk() - y.yuk()).abs() < 1e-9 && x.miss < 1e-7, "{} {} {}", x.yuk(), y.yuk(), x.miss); } }
    /// Full field rate: the own addition to the scalar eta at zeta = 1 is a separate integral of eta F G^2 with the exchange; there also the grid top above 2.7.
    #[test]
    fn own() { let z: Vec<f64> = std::iter::once(0.).chain(PS.iter().map(|p| p * p)).collect(); let a = 1.3; let both = |z: f64| { let g = (-z * z).exp(); [(0.03 + 0.5 * z * z + 0.02 * g, 0.), (-0.03 - 0.2 * z * z - 0.04 * g, 0.)] }; let e = [0.3, 0.1, -0.7]; let f = Fields::default(); let top = 9.; let [x, y] = [false, true].map(|own| Plan::to(&z, a, (4, 32), top, own, 4).all(&f, &|_| e, &both, 4));
        for i in [6, 14, 18] { let p = PS[i]; let mut o = 0.; let mut c = vec![0., 0.5, 1., 1.6, 2.2, 2.9, 3.8, 5., 6.6, top]; c.push(p); c.sort_by(f64::total_cmp); for c in c.windows(2) { for (t, w) in legendre(12) { let q = c[0] + (c[1] - c[0]) * 0.5 * (t + 1.); let w = 0.5 * w * (c[1] - c[0]) * 2. * q.powi(3) / (16. * PI * PI); for j in 1..=80 { let t = PI * j as f64 / 81.; let w = w * 2. / 81. * t.sin().powi(2); let k = [q * t.cos(), q * t.sin(), 0., 0.]; let g = [k[0] - p, k[1], 0., 0.]; let zq = dot(&g, &g); let n = zq.sqrt(); let [(t2, _), (s0, _)] = both(zq); for (m, h) in modes(&g.map(|x| x / n)).iter().enumerate() { let v = p * mv(h, &k)[0]; let kk = q * q; let d = kk + a * (-kk * kk).exp(); o += w * v * v / if m < 5 { t2 } else { s0 } * e[0] * kk / (d * d); } } } } let d = y[i].eta[0] - x[i].eta[0]; println!("p {p}: {d:.7} {:.7}", o / (p * p)); assert!((d - o / (p * p)).abs() < 1e-4 * d.abs()); } }
    /// Rate of the mass insertion omega Y in own at Y = 1: d^2 G^2 with exchange 1 / A is the same as the graviton rate -A gives for the insertion without own. A grows as z^4: at z^2 the integral is logarithmic, and the tops of the two calculations are shifted by p.
    #[test]
    fn heavy() { let z: Vec<f64> = [0f64, 0.03, 0.42, 1.22, 1.8, 6.5].iter().map(|p| p * p).collect(); let both = |k: f64| move |z: f64| { let g = (-z * z).exp(); [0.03 + 0.5 * z * z + 0.1 * z.powi(4) + 0.02 * g, -0.03 - 0.2 * z * z - 0.1 * z.powi(4) - 0.04 * g].map(|a| (a, -k * a)) }; let run = |own: bool, omega: f64, k: f64| { let mut mass = Mass::new(&z, &vec![1.; z.len()]); mass.omega = omega; Plan::to(&z, 1.3, (8, 48), 9., own, 4).all(&Fields { mass, ..Default::default() }, &|_| [0.; 3], &both(k), 4) };
        let (a, b, c, d) = (run(true, 1., 0.), run(true, 0., 0.), run(false, 0., 1.), run(false, 0., 0.)); for i in 0..5 { let (x, y) = (a[i].mass - b[i].mass, c[i].mass - d[i].mass); println!("p {}: {x:.8} {y:.8}", z[i + 1].sqrt()); assert!((x - y).abs() < 1e-4 * y.abs()); } }
    /// Fast is the same form as Form: near zero, at the nodes, between them and beyond the last one.
    #[test]
    fn same_form() { let z: Vec<f64> = std::iter::once(0.).chain(PS.iter().map(|p| p * p)).collect(); let f = Form::new(&z, &z.iter().map(|z| 0.3 - z / (1. + z) + 0.5 * z * (-z).exp()).collect::<Vec<_>>()); let ax = Axes::new(&z); let q = Fast::new(&f, &ax);
        for x in z.iter().flat_map(|z| [*z, z * 1.0001 + 1e-9, z * 1.1 + 3e-4]).chain([1e-19, 226., 500.]) { let (a, e, d) = q.at(&ax.spot(x)); let (v, w) = f.run(x); assert!((a / f.zeta(x) - 1.).abs() < 1e-13 && (e - v).abs() < 1e-13 && (d - w).abs() < 1e-12 * (1. + w.abs()), "{x}: {a} {e} {d}, {} {v} {w}", f.zeta(x)); } }
}
