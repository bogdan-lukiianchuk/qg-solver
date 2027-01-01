//! Fluctuation equations: kappa_T = m + w_T z + D z^2, kappa_S = m - w_S z / 2 - (3/2) C z^2, (4 - eta) kappa - 2 z kappa' = L (gravitons, ghosts, matter).
//! By orders: (4 - eta) m = L(0), (2 - eta) w = L'(0), and -eta D - 2 z D' and -eta C - 2 z C' equal the remainder of L divided by z^2.
//! Path from a known point: F(X) = (1 - tau) F(X0); at tau = 0 the solution is the common propagator X0, at tau = 1 - the <hh> equations.
use crate::{fun::*, hh::*, matter, sys::taylor};
use gamma2::func::J;
use std::f64::consts::PI;
/// Chebyshev nodes in z on [0, top]: the first coefficients of L are taken from them.
use crate::fun::LOW;
/// Segments in |q| (16 points each) for the matter eta: error below 1e-11.
const ETAS: usize = 3;
/// State as one list: m, w_T, w_S, C at the nodes, D at the nodes.
pub type X = Vec<f64>;
/// What stands in the vertices: own - fraction of the functions of the fluctuation itself (the rest - functions of the known point), ws - fraction of w_S in their common w.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vert { pub own: f64, pub ws: f64 }
/// Value that is computed at first access.
pub type Later<'a, T> = std::sync::LazyLock<T, Box<dyn FnOnce() -> T + Send + 'a>>;
/// Common for all a and closures.
pub struct Geom { pub b: Basis, /** grids for regulator shapes with an e^(-z) tail; e^(-z^2) is also correct on them */ pub far: bool, /** <hh> loop tables: the longest and largest part, needed only by the <hh> equations */ pub rows: Later<'static, Rows>, mat: matter::Table, /** [node][external z]: remainder of L after the first two orders, divided by z^2 */ rest: Vec<Vec<f64>>, /** coefficients of L(0) and L'(0) */ head: [Vec<f64>; 2], pub nt: usize, pub av: crate::avatar::Avatar, /** the same at s = 1/2 and 1 */ avs: std::sync::OnceLock<[crate::avatar::Avatar; 2]>, /** response of the matter eta: (regulator, s, eta_h, state, [unknown][field]) */ resp: std::sync::Mutex<Option<(Reg, f64, f64, X, Vec<[f64; 3]>)>>, /** denominators of the last regulator: on a path where it does not change, the model takes them ready */ prop: std::sync::Mutex<Option<(Reg, std::sync::Arc<Prop>)>>, /** matter loops and resp.rs weights of the last (a, shape, s): they do not depend on the graviton regulator, so on a path in it they are not recomputed */ same: std::sync::Mutex<Option<Same>> }
#[derive(Clone)]
struct Same { a: f64, mix: [f64; 3], s: f64, mat: std::sync::Arc<Vec<[[f64; 2]; 4]>>, slope: std::sync::Arc<std::sync::OnceLock<crate::resp::Resp>> }
impl Geom {
    /// n - nodes for C and D (they are also the external momenta), from 0 to p = 18.
    #[cfg(test)]
    pub fn new(n: usize, g: Grid, top: f64, nt: usize, dir: &str) -> Geom { Geom::bent(n, g, top, nt, dir, 0.) }
    /// The same with nodes clustered at z = 2.
    #[cfg(test)]
    pub fn bent(n: usize, g: Grid, top: f64, nt: usize, dir: &str, bend: f64) -> Geom { Geom::to(n, g, top, nt, dir, bend, false) }
    /// far - grids for regulator shapes with an e^(-z) tail.
    pub fn to(n: usize, g: Grid, top: f64, nt: usize, dir: &str, bend: f64, far: bool) -> Geom {
        let b = Basis::bent(n, 0.3, 324., bend); let zs = b.z.clone(); let (z, low) = b.outer(top);
        let rows: Later<Rows> = { let (b, z, dir) = (b.clone(), z.clone(), dir.to_string()); Later::new(Box::new(move || Rows::to(&b, &z, g, far, nt, &dir))) }; let mat = matter::Table::to(&z, &matter::MIX, far, nt); let m = z.len(); let t: Vec<Vec<f64>> = (0..LOW).map(|i| taylor(&z[..LOW], &(0..LOW).map(|j| (i == j) as u8 as f64).collect::<Vec<_>>())).collect(); let col = |k: usize| -> Vec<f64> { (0..m).map(|i| if i < LOW { t[i][k] } else { 0. }).collect() };
        let head = [col(0), col(1)]; let rest = zs.iter().enumerate().map(|(k, q)| if k < low { (0..m).map(|i| if i < LOW { (2..LOW).map(|j| t[i][j] * q.powi(j as i32 - 2)).sum() } else { 0. }).collect() } else { (0..m).map(|i| ((i == LOW + k - low) as u8 as f64 - head[0][i] - head[1][i] * q) / (q * q)).collect() }).collect(); let av = crate::avatar::Avatar::to(&b, 0., 10, 10, far, nt); Geom { b, far, rows, mat, rest, head, nt, av, avs: Default::default(), resp: Default::default(), same: Default::default(), prop: Default::default() }
    }
    /// Condition on eta_h in the metric form s; None - s = 0, stored in av.
    fn avatar(&self, s: f64) -> Option<crate::avatar::Avatar> { if s == 0. { return None; } let [a, b] = self.avs.get_or_init(|| [0.5, 1.].map(|s| crate::avatar::Avatar::to(&self.b, s, 10, 10, self.far, self.nt))); Some(crate::avatar::Avatar::mix([&self.av, a, b], weights(s)[0])) }
    fn prop(&self, reg: Reg) -> Later<'_, std::sync::Arc<Prop>> { Later::new(Box::new(move || { let mut k = self.prop.lock().unwrap(); if !k.as_ref().is_some_and(|k| k.0 == reg) { *k = Some((reg, self.rows.prop(&self.b, reg, self.nt).into())); } k.as_ref().unwrap().1.clone() })) }
    fn flat(&self, s: f64) -> Later<'_, Mix> { Later::new(Box::new(move || self.rows.mix(s))) }
    pub fn n(&self) -> usize { self.b.z.len() }
    pub fn mat(&self) -> &matter::Table { &self.mat }
    pub fn rest(&self) -> &[Vec<f64>] { &self.rest }
    /// A function of spin 2 and scalar given at the external z, as a state [m, w_T, w_S, C.., D..]: the inverse of Fields::kin.
    pub fn state(&self, v: &[[f64; 2]]) -> X { let f = |r: &[f64], s: usize| r.iter().zip(v).map(|(a, v)| a * v[s]).sum::<f64>(); let mut o = vec![0.5 * (f(&self.head[0], 0) + f(&self.head[0], 1)), f(&self.head[1], 0), -2. * f(&self.head[1], 1)]; o.extend(self.rest.iter().map(|r| f(r, 1) / -1.5)); o.extend(self.rest.iter().map(|r| f(r, 0))); o }
    pub fn fields<'b>(&'b self, x: &'b [f64]) -> Fields<'b> { let n = self.n(); Fields { b: &self.b, x: x.into(), c: self.b.coef(&x[3..3 + n]), d: self.b.coef(&x[3 + n..3 + 2 * n]) } }
    /// Where L in the <hh> equations comes from: equation k gets -c sum r L[mode s].
    fn parts(&self) -> impl Iterator<Item = (usize, &Vec<f64>, usize, f64)> { let n = self.n(); [(0, &self.head[0], 0, 0.5), (0, &self.head[0], 1, 0.5), (1, &self.head[1], 0, 1.), (2, &self.head[1], 1, -2.)].into_iter().chain((0..n).flat_map(move |i| [(3 + i, &self.rest[i], 1, -1. / 1.5), (3 + n + i, &self.rest[i], 0, 1.)])) }
}
pub struct Model<'a> { pub q: &'a Geom, pub a: f64, pub reg: Reg, /** fraction of graviton loops and matter eta: 1 - the equations, 0 - only matter without eta */ pub load: std::cell::Cell<f64>, /** three-graviton coupling l3 in units of the coupling of h to matter: S_grav = S[l3 h] / l3^2, ghosts likewise; 1 - the usual equations */ pub tri: std::cell::Cell<f64>, /** own coupling w in the graviton vertices: w3 / w of the propagator; C and D are as before */ pub w3: std::cell::Cell<f64>, prop: Later<'a, std::sync::Arc<Prop>>, flat: Later<'a, Mix>, av: Option<crate::avatar::Avatar>, slope: std::sync::Arc<std::sync::OnceLock<crate::resp::Resp>>, pub mat: std::sync::Arc<Vec<[[f64; 2]; 4]>>, pub start: Point, pub vert: Vert, /** matter loops inside graviton loops */ pub dress: Option<Shift>, /** matter L in the rate of the <hh> legs */ pub feed: Option<Feed> }
/// Matter L on the loop rings (without field eta and at three eta) and its fraction t in the rate of the h legs. The rest from the same cut - the vertices - comes through --extra from rs/inner.
#[derive(Clone)]
pub struct Feed { pub t: f64, pub parts: std::sync::Arc<[Vec<Vec<[f64; 2]>>; 4]> }
/// L at the external z: [z][mode] (L, dL/deta, dL/dx).
pub type Flow = Vec<[(f64, f64, Vec<f64>); 2]>;
/// Shift of the graviton propagator, its fraction t and whether it enters the vertex couplings. hh - whether it is also in the <hh> loops. There it replaces the momentum functions at the matter vertices (Table::mix_by), and they cannot be taken together: it is one contribution. With the vertex rate such loops depend on the cutoff in |q|, so hh is only for checks.
#[derive(Clone)]
pub struct Shift { pub d: std::sync::Arc<crate::dress::Dress>, pub t: f64, pub verts: bool, pub hh: bool, /** fraction of the rate of kappa itself (Model::pace) in the exchange and the condition on eta_h, for the line and for the vertices: a second form of what Delta gives, so they are not set together, the fractions sum to 1 */ pub own: f64 }
/// State functions ready for calculation.
pub struct Fields<'a> { b: &'a Basis, x: std::borrow::Cow<'a, [f64]>, c: Vec<f64>, d: Vec<f64> }
impl Fields<'_> {
    pub fn cd(&self, z: f64) -> [J; 2] { [self.b.jet(&self.c, z), self.b.jet(&self.d, z)] }
    pub fn kin(&self, z: f64) -> [[f64; 2]; 2] { let ([c, d], x) = (self.b.two(&self.c, &self.d, z), &self.x); [[x[0] + x[1] * z + d[0] * z * z, x[1] + 2. * d[0] * z + d[1] * z * z], [x[0] - 0.5 * x[2] * z - 1.5 * c[0] * z * z, -0.5 * x[2] - 3. * c[0] * z - 1.5 * c[1] * z * z]] }
}
impl<'a> Model<'a> {
    pub fn new(q: &'a Geom, start: Point, vert: Vert) -> Model<'a> { let reg = Reg { a: start.a, mix: start.mix, own: start.own }; assert!(q.far || !reg.far(), "the grid is short for this regulator shape"); let same = { let mut s = q.same.lock().unwrap(); if !s.as_ref().is_some_and(|s| s.a == reg.a && s.mix == reg.mix && s.s == start.s) { *s = Some(Same { a: reg.a, mix: reg.mix, s: start.s, mat: q.mat.mix(reg, start.s).into(), slope: Default::default() }); } s.clone().unwrap() }; Model { q, a: start.a, reg, load: std::cell::Cell::new(1.), tri: std::cell::Cell::new(1.), w3: std::cell::Cell::new(1.), prop: q.prop(reg), flat: q.flat(start.s), av: q.avatar(start.s), slope: same.slope, mat: same.mat, start, vert, dress: None, feed: None } }
    /// The same model in another metric form: the denominators do not depend on it.
    pub fn other(&self, s: f64, vol: f64) -> Model<'a> { let q = self.q; Model { q, a: self.a, reg: self.reg, load: self.load.clone(), tri: self.tri.clone(), w3: self.w3.clone(), prop: q.prop(self.reg), flat: q.flat(s), av: q.avatar(s), slope: Default::default(), mat: q.mat.mix(self.reg, s).into(), start: Point { s, vol, ..self.start.clone() }, vert: self.vert, dress: self.dress.clone(), feed: self.feed.clone() } }
    pub fn fields<'b>(&'b self, x: &'b [f64]) -> Fields<'b> { self.q.fields(x) }
    /// State shifted by matter loops at u = 1: the exchange and the condition on eta_h are computed with it.
    pub fn moved<'b>(&self, x: &'b [f64]) -> std::borrow::Cow<'b, [f64]> { self.dress.as_ref().map_or(x.into(), |s| { assert!(self.start.s == 0. && self.tri.get() == 1. && self.w3.get() == 1., "the shift is only at g = e^h and without own l3 and w3"); plus(x, &s.d.x, s.t).into() }) }
    /// Added term to the rate of the h legs there: from Delta and the rate own (Model::own).
    fn more<'b>(&'b self, own: &[f64]) -> Box<dyn Fn(f64) -> [f64; 2] + Sync + 'b> { let Some(s) = &self.dress else { return Box::new(|_| [0.; 2]) }; let f = self.q.fields(&s.d.y); let n = self.q.n(); let own = (!own.is_empty()).then(|| Fields { b: &self.q.b, x: own.to_vec().into(), c: self.q.b.coef(&own[3..3 + n]), d: self.q.b.coef(&own[3 + n..3 + 2 * n]) }); Box::new(move |z| { let mut o = f.kin(z).map(|k| s.t * k[0]); if let Some(f) = &own { for (o, k) in o.iter_mut().zip(f.kin(z)) { *o += k[0]; } } o }) }
    /// Rate of kappa at constant p, (4 - eta) kappa - 2 z kappa', in the same unknowns: at a solution it is the whole right-hand side of <hh>. Linear in x.
    pub fn pace(&self, x: &[f64], eta: f64) -> Vec<f64> { let n = self.q.n(); let f = self.q.fields(x); let mut o = vec![(4. - eta) * x[0], (2. - eta) * x[1], (2. - eta) * x[2]]; for c in [&f.c, &f.d] { o.extend(self.q.b.z.iter().map(|z| { let j = self.q.b.jet(c, *z); -eta * j[0] - 2. * z * j[1] })); } assert!(o.len() == 3 + 2 * n); o }
    /// The same with its fraction; empty if there is no fraction.
    fn own(&self, x: &[f64], eta: f64) -> Vec<f64> { match &self.dress { Some(s) if s.own != 0. => self.pace(x, eta).iter().map(|v| s.own * v).collect(), _ => vec![] } }
    /// Derivatives with respect to x and eta_h (last) through the rate own, if the derivatives with respect to it are g; empty if there is no fraction.
    fn through<const N: usize>(&self, x: &[f64], eta: f64, g: &[[f64; N]]) -> Vec<[f64; N]> {
        let Some(w) = self.dress.as_ref().map(|s| s.own).filter(|w| *w != 0.) else { return vec![] }; let n = self.q.n(); let mut o = vec![[0.; N]; x.len() + 1]; let mut add = |k: usize, c: f64, g: &[f64; N]| { for (o, g) in o[k].iter_mut().zip(g) { *o += w * c * g; } };
        for (k, c) in [(0, 4. - eta), (1, 2. - eta), (2, 2. - eta)] { add(k, c, &g[k]); } for (i, z) in self.q.b.z.iter().enumerate() { let f = self.q.b.card(*z); for at in [3, 3 + n] { add(at + i, -eta, &g[at + i]); for (m, f) in f.iter().enumerate() { add(at + m, -2. * z * f[1], &g[at + i]); } } } for (x, g) in x.iter().zip(g) { add(3 + 2 * n, -x, g); } o
    }
    /// Vertex couplings at the shift of node u (the limiting one if None).
    fn vert_at(&self, x: &[f64], u: Option<&crate::dress::Node>) -> Vec<f64> { match &self.dress { Some(s) if s.verts => { assert!(self.vert.own == 1. && self.start.vol == 0., "the shift in vertices is only at own = 1"); self.vert(&plus(x, u.map_or(&s.d.x, |u| &u.x), s.t)) } _ => self.vert(x) } }
    /// Rate of the vertex couplings there: without it the sum of loops is not a total derivative.
fn vert_rate(&self, u: Option<&crate::dress::Node>, own: &[f64]) -> Option<Vec<f64>> { self.dress.as_ref().filter(|s| s.verts).map(|s| { let mut o: Vec<f64> = self.vert(u.map_or(&s.d.y, |u| &u.y)).iter().map(|v| s.t * v).collect(); if !own.is_empty() { for (o, v) in o.iter_mut().zip(self.vert(own)) { *o += v; } } o }) }
    /// Known point at the nodes of this set: m = 0, w_T = w_S.
    pub fn first(&self) -> X { let v: Vec<[J; 2]> = self.q.b.z.iter().map(|z| self.start.pair(*z)).collect(); let mut o = vec![0., self.start.w, self.start.w]; o.extend(v.iter().map(|x| x[0][0])); o.extend(v.iter().map(|x| x[1][0])); o }
    /// Matter rates (y'/y and others) and its eta on the fluctuation propagator. higgs works in A = kappa / 2, Y = y / 2.
    pub fn rates(&self, x: &[f64], eta: f64, n: usize) -> higgs::Out { self.rates_by(x, eta, n, &self.own(x, eta)) }
    /// At a given rate own.
    fn rates_by(&self, x: &[f64], eta: f64, n: usize, own: &[f64]) -> higgs::Out {
        let y = self.moved(x); let (f, more) = (self.q.fields(&y), self.more(own)); let zero = |_: f64| (0., 0.); let s = higgs::State { s: self.start.s, u: 0., w: 0., c: &zero, d: &zero, a: self.a, frozen: false }; let k = |z: f64| f.kin(z);
        s.full_reg(&self.reg, &|two, z, _, _| { let i = !two as usize; let l = leg(&k, self.reg, eta, z)[i]; (0.5 * l[0], 0.5 * (l[1] + more(z)[i])) }, n)
    }
    /// Vertices of the constant h0 with scalar and Weyl: (field eta, eta_h from the h0 vertex, remainder of the h0 h0 vertex), see still.rs.
    pub fn still(&self, x: &[f64], eta: f64, n: (usize, usize)) -> [[f64; 3]; 2] { let w = self.vert(x)[0]; let f = self.fields(x); let mut c = x.to_vec(); (c[0], c[1], c[2]) = (0., w, w); let c = self.fields(&c); let e = self.etas(x, eta); use crate::still::{left, Field::*}; [(Scalar, e[0]), (Weyl, e[1])].map(|(k, e)| left(k, &|z| f.kin(z), &|z| c.kin(z), self.reg, eta, e, n)) }
    /// Exchange in the second form of the same order: kappa without shift, the matter flow (without field eta) added to the rate of legs.
    pub fn swift(&self, x: &[f64], eta: f64, n: usize) -> higgs::Out {
        let y = self.q.state(&self.mat.iter().map(|m| m[0]).collect::<Vec<_>>()); let (f, l) = (self.q.fields(x), self.q.fields(&y)); let zero = |_: f64| (0., 0.); let s = higgs::State { s: self.start.s, u: 0., w: 0., c: &zero, d: &zero, a: self.a, frozen: false };
        s.full_reg(&self.reg, &|two, z, _, _| { let i = !two as usize; let k = leg(&|z| f.kin(z), self.reg, eta, z)[i]; (0.5 * k[0], 0.5 * (k[1] + l.kin(z)[i][0])) }, n)
    }
    fn etas(&self, x: &[f64], eta: f64) -> [f64; 3] { let e = self.rates(x, eta, ETAS).eta; [e.phi, e.psi, e.a] }
    /// Vertex couplings [w, C.., D.., m] at this state; m - only if the mass stands in the term u sqrt g (Point::vol).
    pub fn vert(&self, x: &[f64]) -> Vec<f64> { let u = self.vert; let mut p = vec![self.start.w]; p.extend(&self.first()[3..]); let mut v: Vec<f64> = p.iter().map(|p| (1. - u.own) * p).collect(); v[0] += u.own * ((1. - u.ws) * x[1] + u.ws * x[2]); for (v, x) in v[1..].iter_mut().zip(&x[3..]) { *v += u.own * x; } v[0] *= self.w3.get(); v.push(u.own * self.start.vol * x[0]); v }
    /// eta_h at which the h vertices with the scalar and with the vector do not run.
    pub fn need(&self, x: &[f64], eta: f64) -> [f64; 2] { self.need_at(x, eta, self.etas(x, eta)) }
    fn need_at(&self, x: &[f64], eta: f64, e: [f64; 3]) -> [f64; 2] { self.need_by(x, eta, e, &self.own(x, eta)) }
    fn need_by(&self, x: &[f64], eta: f64, e: [f64; 3], own: &[f64]) -> [f64; 2] { let y = self.moved(x); let f = self.q.fields(&y); let l = self.tri.get(); let v: Vec<f64> = self.vert_at(x, None).iter().map(|v| l * v).collect(); crate::avatar::Avatar::eta(&self.av.as_ref().unwrap_or(&self.q.av).run_by(&v, self.vert_rate(None, own).as_deref(), &|z| f.kin(z), &*self.more(own), self.reg, eta, e[0], e[2])) }
    /// Derivatives w[0] need[0] + w[1] need[1] with respect to the state and eta_h (last), the response of the matter eta included.
    fn need_slope(&self, x: &[f64], eta: f64, w: [f64; 2]) -> Vec<f64> {
        let y = self.moved(x); let pace = self.own(x, eta); let (f, e, u) = (self.q.fields(&y), self.etas(x, eta), self.vert); let l = self.tri.get(); let v: Vec<f64> = self.vert_at(x, None).iter().map(|v| l * v).collect(); let s = self.av.as_ref().unwrap_or(&self.q.av).slope(&self.q.b, &v, self.vert_rate(None, &pace).as_deref(), &|z| f.kin(z), &*self.more(&pace), self.reg, eta, e[0], e[2], w);
        // chain through vert: w of the vertices - from w_T and w_S, m - only at Point::vol
        let (mut o, mut p) = (s.x, s.p); let (r, n) = (self.w3.get(), o.len() - 3); for (o, v, own) in [(&mut o, &s.v, l * u.own), (&mut p, &s.vt, u.own)] { o[0] += own * self.start.vol * v[1 + n]; o[1] += own * r * (1. - u.ws) * v[0]; o[2] += own * r * u.ws * v[0]; for (o, v) in o[3..].iter_mut().zip(&v[1..]) { *o += own * v; } } o.push(s.eta); for (o, r) in o.iter_mut().zip(self.response(x, eta)) { *o += s.e[0] * r[0] + s.e[1] * r[2]; } let p: Vec<[f64; 1]> = p.iter().map(|p| [*p]).collect(); for (o, d) in o.iter_mut().zip(self.through(x, eta, &p)) { *o += d[0]; } o
    }
    /// Vertex h0 - h - h at p^2: [A, B of matter, A, B of gravitons], see tri.rs. The graviton A and B are taken with l3^2 and l3^3; the condition is (2 - 3 eta / 2) l3 w3 = B, where w3 is the coupling w in the vertices.
    pub fn three(&self, r: &crate::tri::Run, x: &[f64], eta: f64, nt: usize) -> [f64; 4] {
        assert!(self.reg.mix == higgs::reg::GAUSS && self.start.s == 0., "tri.rs is written only for e^(-z^2) and g = e^h"); let e = self.etas(x, eta); let a = self.a; let mut o = [0.; 4]; for f in 0..3 { let v = crate::tri::split(f, (14, 32), &[0., 0.4, 0.8, 1.2, 1.7, 2.2, 2.8], 0.08, &|z| crate::tri::matter(a, f, z, e[f]), nt); for i in 0..2 { o[i] += crate::matter::MIX[f] * v[i]; } }
        let v = self.vert(x); let n = self.q.n(); let (c, d) = (self.q.b.coef(&v[1..1 + n]), self.q.b.coef(&v[1 + n..1 + 2 * n])); let f = self.fields(x); let bas = &self.q.b; let [a, b, _] = r.gravity(v[0], &|z| [bas.jet(&c, z), bas.jet(&d, z)], &|z| f.kin(z), self.reg, eta); let l = self.tri.get(); o[2] = l * l * a[1]; o[3] = -l.powi(3) * b[0]; o
    }
    /// Derivatives of the matter eta with respect to the state and eta_h (last); the same row is needed both by <hh> and by the condition.
    fn response(&self, x: &[f64], eta: f64) -> Vec<[f64; 3]> { let y = self.moved(x); let mut key = y.to_vec(); if let Some(s) = &self.dress { key.extend([s.t, std::sync::Arc::as_ptr(&s.d) as usize as f64, s.own]); if s.own != 0. { key.extend(x); } } let mut keep = self.q.resp.lock().unwrap(); if let Some((a, s, e, y, r)) = keep.as_ref() { if *a == self.reg && *s == self.start.s && *e == eta && *y == key { return r.clone(); } }
        let (_, mut r, p) = self.slope.get_or_init(|| crate::resp::Resp::new(&self.q.b, self.start.s, self.reg, ETAS)).grad(&self.q.b, self.reg, &y, &*self.more(&self.own(x, eta)), eta); for (r, d) in r.iter_mut().zip(self.through(x, eta, &p)) { for (r, d) in r.iter_mut().zip(d) { *r += d; } } *keep = Some((self.reg, self.start.s, eta, key, r.clone())); r }
    /// Fractions of the matter L of this model for the rate of legs; take them while nothing has been added to mat.
    pub fn food(&self) -> std::sync::Arc<[Vec<Vec<[f64; 2]>>; 4]> { std::sync::Arc::new(std::array::from_fn(|i| { let y = self.q.state(&self.mat.iter().map(|m| m[i]).collect::<Vec<_>>()); let f = self.q.fields(&y); self.q.rows.along(&|z| f.kin(z).map(|k| k[0])) })) }
    /// Added term to the rate of legs at field eta e. The response of the e themselves does not enter the Jacobian: it is of order 0.01 of the added term.
    fn fed(&self, e: &[f64; 3]) -> Option<(Vec<Vec<[f64; 2]>>, f64)> { let f = self.feed.as_ref()?; let [a, b, c, d] = &*f.parts; Some((a.iter().zip(b).zip(c).zip(d).map(|(((a, b), c), d)| a.iter().zip(b).zip(c).zip(d).map(|(((a, b), c), d)| [0, 1].map(|m| a[m] + e[0] * b[m] + e[1] * c[m] + e[2] * d[m])).collect()).collect(), f.t)) }
    /// L at all external z with the gradient in x and eta: [z][mode] (L, dL/deta, dL/dx).
    pub fn flow(&self, x: &[f64], eta: f64, grad: bool) -> Option<Flow> {
        self.flows(x, eta, grad, &[None])?.pop()
    }
    /// How much L of the graviton loops changes if the matter L is added to the rate of the h legs (a contribution that in the exact flow enters through Z, v1, v2 of matter): [z][spin 2, scalar]. verts - together with the vertex rate from the same L in the ordinary closure.
    pub fn lift(&self, x: &[f64], eta: f64, verts: bool) -> Option<Vec<[f64; 2]>> {
        assert!(self.vert.own == 1. && self.start.s == 0. && self.start.vol == 0. && self.tri.get() == 1. && self.w3.get() == 1., "only vertices of the solution and g = e^h, without own l3 and w3"); let e = self.etas(x, eta); let y = self.q.state(&self.mat.iter().map(|m| [0, 1].map(|s| m[0][s] + (0..3).map(|i| e[i] * m[1 + i][s]).sum::<f64>())).collect::<Vec<_>>()); let f = self.q.fields(&y); let add = self.q.rows.along(&|z| f.kin(z).map(|k| k[0])); let (v, vt) = (self.vert(x), self.vert(&y));
        let r = self.q.rows.eval_all(&self.flat, &self.prop, &[Set { x, v: &v, add: None, vt: None }, Set { x, v: &v, add: Some((&add, 1.)), vt: verts.then_some(&vt[..]) }], eta, false, self.q.nt)?; Some(r[0].iter().zip(&r[1]).map(|(a, b)| [0, 1].map(|s| b[s].v - a[s].v)).collect())
    }
    /// The same at node shifts at (None - without shift), all in one pass over the tables: [node][z][mode].
    fn flows(&self, x: &[f64], eta: f64, grad: bool, at: &[Option<&crate::dress::Node>]) -> Option<Vec<Flow>> {
        let e = self.etas(x, eta); let de = if grad { self.response(x, eta) } else { vec![] }; let own: Vec<(Vec<f64>, Vec<f64>, Option<Vec<f64>>)> = at.iter().map(|a| match (a, &self.dress) { (Some(n), Some(s)) => (plus(x, &n.x, s.t), self.vert_at(x, *a), self.vert_rate(*a, &[])), _ => (x.to_vec(), self.vert(x), None) }).collect(); let fed = self.fed(&e); assert!(fed.is_none() || at.iter().all(|a| a.is_none()), "--feed and --loops 1 are one and the same contribution");
        let sets: Vec<Set> = own.iter().zip(at).map(|((x, v, vt), a)| Set { x, v, add: a.and_then(|a| Some((&a.vel[..], self.dress.as_ref()?.t))).or(fed.as_ref().map(|f| (&f.0[..], f.1))), vt: vt.as_deref() }).collect(); let g = self.q.rows.eval_all(&self.flat, &self.prop, &sets, eta, grad, self.q.nt)?; Some(g.into_iter().map(|g| self.gather(g, grad, &e, &de)).collect())
    }
    /// Graviton loops g together with matter; e and de - matter eta and their response.
    fn gather(&self, mut g: Vec<[Val; 2]>, grad: bool, e: &[f64; 3], de: &[[f64; 3]]) -> Flow {
        let n = self.q.n(); let u = self.vert; let l = self.tri.get().powi(2); if l != 1. { for g in g.iter_mut().flatten() { g.v *= l; g.e *= l; for d in g.g.iter_mut().chain(&mut g.gv) { *d *= l; } } }
        g.into_iter().zip(self.mat.iter()).map(|(g, m)| { let mut s = 0; g.map(|g| { let t = |e: &[f64; 3]| (0..3).map(|i| e[i] * m[1 + i][s]).sum::<f64>(); let mut d = g.g; let mut de0 = g.e; if grad { d[0] += u.own * self.start.vol * g.gv[1 + 2 * n]; let r = self.w3.get(); d[1] += r * u.own * (1. - u.ws) * g.gv[0]; d[2] += r * u.own * u.ws * g.gv[0]; for (d, y) in d[3..].iter_mut().zip(&g.gv[1..]) { *d += u.own * y; } for (d, e) in d.iter_mut().zip(de) { *d += t(e); } de0 += t(&de[3 + 2 * n]); } let o = (g.v + m[0][s] + t(e), de0, d); s += 1; o }) }).collect()
    }
    /// Coefficients of L at 1, z and the remainder divided by z^2, at the nodes: [spin 2, scalar].
    pub fn orders(&self, l: &[[f64; 2]]) -> [([f64; 2], Vec<f64>); 2] { let q = self.q; [0, 1].map(|s| { let f = |r: &Vec<f64>| r.iter().zip(l).map(|(a, l)| a * l[s]).sum::<f64>(); ([f(&q.head[0]), f(&q.head[1])], q.rest.iter().map(f).collect()) }) }
    /// How much larger the miss residual of model o is than that of this one, if they differ only in the added term to the matter loops; otherwise None. The added term enters linearly and does not enter the condition on eta_h, so the graviton loops need not be computed.
    pub fn differs(&self, o: &Model) -> Option<Vec<f64>> { if self.dress.is_some() || o.dress.is_some() || self.feed.is_some() || o.feed.is_some() || !std::ptr::eq(self.q, o.q) || self.reg != o.reg || [self.start.id as f64, self.start.s, self.start.vol, self.start.w] != [o.start.id as f64, o.start.s, o.start.vol, o.start.w] || self.vert != o.vert || self.vert.own != 1. /* then C and D of the initial point enter the vertices */ || self.load != o.load || self.tri != o.tri || self.w3 != o.w3 || self.mat.iter().zip(o.mat.iter()).any(|(a, b)| a[1..] != b[1..]) { return None; } let mut v = vec![0.; 3 + 2 * self.q.n()]; for (k, r, s, c) in self.q.parts() { v[k] -= c * r.iter().zip(self.mat.iter().zip(o.mat.iter())).map(|(r, (a, b))| r * (b[0][s] - a[0][s])).sum::<f64>(); } Some(v) }
    /// Residual of the <hh> equations and its Jacobian; the last column is the derivative in eta.
    pub fn miss(&self, x: &[f64], eta: f64, grad: bool) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
        if self.dress.as_ref().is_some_and(|s| s.hh) { return self.miss_dressed(x, eta, grad); } let g = self.load.get(); let mut l = if g == 0. { self.mat.iter().map(|m| [0, 1].map(|s| (m[0][s], 0., vec![0.; x.len()]))).collect() } else { self.flow(x, eta, grad)? }; if g != 0. && g != 1. { for (l, m) in l.iter_mut().zip(self.mat.iter()) { for s in 0..2 { l[s].0 = g * l[s].0 + (1. - g) * m[0][s]; l[s].1 *= g; for d in &mut l[s].2 { *d *= g; } } } } let q = self.q; let n = q.n(); let nx = 3 + 2 * n; let mut o = vec![0.; nx]; let mut j = vec![vec![0.; if grad { nx + 1 } else { 0 }]; nx];
        let add = |(k, r, s, c): (usize, &Vec<f64>, usize, f64)| { for (a, l) in r.iter().zip(&l) { if *a != 0. { o[k] -= c * a * l[s].0; if grad { j[k][nx] -= c * a * l[s].1; for (j, g) in j[k].iter_mut().zip(&l[s].2) { *j -= c * a * g; } } } } };
        q.parts().for_each(add);
        self.left(x, eta, grad, &mut o, &mut j); Some((o, j))
    }
    /// Equations with a shift of the graviton propagator: L is summed over the nodes u, each order has its own weights.
    fn miss_dressed(&self, x: &[f64], eta: f64, grad: bool) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
        assert!(self.start.s == 0. && self.load.get() == 1. && self.tri.get() == 1. && self.w3.get() == 1., "with shift - only g = e^h and full equations without own l3 and w3"); let q = self.q; let n = q.n(); let nx = 3 + 2 * n; let mut o = vec![0.; nx]; let mut j = vec![vec![0.; if grad { nx + 1 } else { 0 }]; nx]; 
        let at = &self.dress.as_ref()?.d.at; for (a, l) in at.iter().zip(self.flows(x, eta, grad, &at.iter().map(Some).collect::<Vec<_>>())?) { let mut add = |k: usize, r: &[f64], s: usize, c: f64| { for (a, l) in r.iter().zip(&l) { if *a != 0. { let c = c * a; o[k] -= c * l[s].0; if grad { j[k][nx] -= c * l[s].1; for (j, g) in j[k].iter_mut().zip(&l[s].2) { *j -= c * g; } } } } };
            add(0, &q.head[0], 0, 0.5 * a.m); add(0, &q.head[0], 1, 0.5 * a.m); add(1, &q.head[1], 0, a.w); add(2, &q.head[1], 1, -2. * a.w); for (i, r) in a.rest.iter().enumerate() { add(3 + i, r, 1, -1. / 1.5); add(3 + n + i, r, 0, 1.); } }
        self.left(x, eta, grad, &mut o, &mut j); Some((o, j))
    }
    /// Left-hand side of the equations: (4 - eta) kappa - 2 z kappa' by orders.
    fn left(&self, x: &[f64], eta: f64, grad: bool, o: &mut [f64], j: &mut [Vec<f64>]) {
        let q = self.q; let n = q.n(); let nx = 3 + 2 * n;
        for (k, c) in [(0, 4. - eta), (1, 2. - eta), (2, 2. - eta)] { o[k] += c * x[k]; if grad { j[k][k] += c; j[k][nx] -= x[k]; } }
        for i in 0..n { let z = q.b.z[i]; let f = q.b.card(z); for s in 0..2 { let at = 3 + s * n; o[at + i] -= eta * x[at + i]; if grad { j[at + i][at + i] -= eta; j[at + i][nx] -= x[at + i]; } for (m, f) in f.iter().enumerate() { let c = -2. * z * f[1]; o[at + i] += c * x[at + m]; if grad { j[at + i][at + m] += c; } } } }
    }
    /// Smallest |denominators| kappa + R: K_T and |K_S|; for the old regulator this is kappa(P).
    pub fn gap(&self, x: &[f64]) -> [f64; 2] { let f = self.fields(x); (0..1200).map(|i| 0.01 * i as f64).chain((0..200).map(|i| 12. * 1.02f64.powi(i))).fold([f64::INFINITY; 2], |o, z| { let k = den(&|z| f.kin(z), &self.reg, z); [o[0].min(k[0]), o[1].min(k[1].abs())] }) }
    /// Limits of the denominators kappa + R of spin 2 and scalar over all momenta (for the old regulator - kappa(P)): [mode][smallest, largest].
    pub fn span(&self, x: &[f64]) -> [[f64; 2]; 2] { let f = self.fields(x); (0..1200).map(|i| 0.01 * i as f64).chain((0..200).map(|i| 12. * 1.02f64.powi(i))).fold([[f64::INFINITY, f64::NEG_INFINITY]; 2], |o, z| { let k = den(&|z| f.kin(z), &self.reg, z); [0, 1].map(|i| [o[i][0].min(k[i]), o[i][1].max(k[i])]) }) }
    /// Whether the denominators have a pole: K_T > 0, K_S of one sign. Unlike miss, the loop tables are not needed.
    pub fn clear(&self, x: &[f64]) -> bool { let [t, s] = self.span(x); t[0] > 0. && s[0] * s[1] > 0. }
    /// Limits of the graviton regulator R at z from 0 to 4: [spin 2, scalar][smallest, largest]. For spin 2 one needs R > 0, otherwise slow modes are enhanced rather than suppressed; for the scalar kappa_S < 0 and the sign is opposite.
    pub fn cut(&self, x: &[f64]) -> [[f64; 2]; 2] { let f = self.fields(x); (0..400).map(|i| 0.01 * i as f64).fold([[f64::INFINITY, f64::NEG_INFINITY]; 2], |o, z| { let (p, k) = (den(&|z| f.kin(z), &self.reg, z), f.kin(z)); [0, 1].map(|i| { let r = p[i] - k[i][0]; [o[i][0].min(r), o[i][1].max(r)] }) }) }
    /// y'/y without matter eta by parts: [9/8 V_T, 9/8 V_S, scalar remainder], V = V_T + V_S is the rate from spread at rho = 0. Spin 2 enters y'/y only through V. The integration interval (p < 4) is taken for e^(-z^2).
    pub fn link(&self, x: &[f64], eta: f64) -> [f64; 3] { let f = self.fields(x); link(&|z| f.kin(z), self.reg, eta) }
    /// Growth rate of <h_nn^2> of the slow metric in ln(1/k): 1/(8 pi^2) int z dz (5/12 y_T/kappa_T^2 + 1/12 y_S/kappa_S^2). A momentum p >> k in such a metric is shifted, p^2 -> p^2 (1 - h_nn + ..), so C and D are smoothed in ln p: d/d ln(1/k) = (V / 8) d^2/d(ln p)^2 + ... At V < 0 the diffusion is backward, and the descent as an initial value problem is ill-posed. At l3 != 1 matter is smoothed with this same V, but C and D - through two h-h-h vertices, that is, with l3^2 V; the sign is the same.
    /// rho = m k / p, m - wave number of a ripple in ln p: ripple growth -m^2 V(rho) / 8, V(0) - the limit of a long ripple. One needs V(rho) > 0 at all rho.
    pub fn spread(&self, x: &[f64], eta: f64, rho: f64) -> [f64; 2] {
        let y = self.moved(x); let (f, more) = (self.q.fields(&y), self.more(&self.own(x, eta))); let k = |z: f64| f.kin(z); let mut o = [0.; 2]; let na = 24 + 3 * rho as usize; // average over directions in R^4: Gauss - Chebyshev nodes of the second kind
        let ang: Vec<(f64, [f64; 2])> = (1..=na).map(|j| { let t = PI * j as f64 / (na + 1) as f64; let (c, s2) = (t.cos(), t.sin().powi(2)); let w = 2. / (na + 1) as f64 * s2; (rho * c, [w * 2. / 3. * s2 * s2, w * 4. / 3. * (c * c - 0.25).powi(2)]) }).collect();
        for w in [0., 0.5, 1., 1.5, 2., 2.5, 3., 4., higgs::reg::FAR][..if self.reg.far() { 9 } else { 8 }].windows(2) { for (r, wr) in gamma2::num::gl(24, w[0], w[1]) { let z = r * r; let mut l = leg(&k, self.reg, eta, z); let add = more(z); for i in 0..2 { l[i][1] += add[i]; } let mut g = [0.; 2]; for (u, w) in &ang { let h = 0.5 * u * r; let q = if h.abs() < 1e-4 { 1. } else { (h.sin() / h).powi(2) }; for i in 0..2 { g[i] += w[i] * q; } } for i in 0..2 { o[i] += wr * 2. * r * z * g[i] * l[i][1] / (l[i][0] * l[i][0]) / (8. * PI * PI); } } } o
    }
    /// Smallest V(rho) over rho from 0 to 30 and where it is.
    pub fn worst(&self, x: &[f64], eta: f64) -> (f64, f64) { [0., 0.5, 1., 1.5, 2., 3., 4., 5., 7., 10., 15., 20., 30.].iter().map(|&r| (self.spread(x, eta, r).iter().sum(), r)).min_by(|a: &(f64, f64), b| a.0.total_cmp(&b.0)).unwrap() }
    /// Background equations on the fluctuation propagator: w from M_F, S_C(0), S_D(0), eps. The formulas know one w; one is the fraction of w_S in it. They are written only for e^(-z^2) and R = kappa(P) - kappa(z), for other regulators - NaN.
    pub fn back(&self, x: &[f64], eta: f64, one: f64) -> [f64; 4] {
        if self.reg != Reg::gauss(self.a) { return [f64::NAN; 4]; } let f = self.fields(x); let p: Vec<f64> = (0..=80).map(|i| if i == 0 { 0. } else { 0.02 * (16f64 / 0.02).powf((i - 1) as f64 / 79.) }).collect(); let fun = |i: usize| loops::func::Fun::wide(&p, &p.iter().map(|p| f.cd(p * p)[i][0]).collect::<Vec<_>>(), 2.);
        let s = loops::sum::State { s: self.start.s, m: x[0], w: (1. - one) * x[1] + one * x[2], c: fun(0), d: fun(1), reg: self.a }; let r = s.with(&s, [1., -eta], -4e-9, 60.); let e = self.etas(x, eta); let m = kern::consts::charged(&[self.a, 2.], [4., 12., 24.], &[], e); let o = loops::zero::full(&r, &s);
        [-(r.mf() + m[1]) / (192. * PI * PI), o[0] - 4. + m[2], o[1] - 292. + m[3], r.eps()]
    }
}
fn plus(x: &[f64], y: &[f64], t: f64) -> Vec<f64> { x.iter().zip(y).map(|(x, y)| x + t * y).collect() }
/// See Model::link. f - weight of the scalar in y'/y against its weight in V, m - term without the rate of kappa (from the matter regulators).
fn link(k: Kin, a: Reg, eta: f64) -> [f64; 3] {
    let mut o = [0.; 3]; let g = |z: f64| { let [p, _, rd] = reg(a, z); let g = 1. / (z * p).sqrt(); (g, -0.5 * rd * z * g.powi(3)) }; // G and dG
    for w in [0., 0.25, 0.5, 0.75, 1., 1.5, 2., 2.5, 3., 4.].windows(2) { for (r, wr) in gamma2::num::gl(24, w[0], w[1]) { let z = r * r; let q = wr * 2. * r * z / (16. * PI * PI); let l = leg(k, a, eta, z); let [p, dp, rd] = reg(a, z); let x = z / p; let (g0, d) = g(z); let h = 1e-4 * z; let dd = (g(z + h).1 - g(z - h).1) / (2. * h);
        let y = [0, 1].map(|i| l[i][1] / (l[i][0] * l[i][0])); let f = 1. - 1.5 * x + 0.375 * x.sqrt() + x.powf(1.5) * dp / 8.; let m = -3. / 32. * z * rd / (p * p) - 3. / 128. * (z * d - z * z * dd) + 3. / 32. * z * z * g0 * d;
        o[0] += q * 1.125 * 5. / 6. * y[0]; o[1] += q * 1.125 / 6. * y[1]; o[2] += q * (1.125 / 6. * (f - 1.) * y[1] + 2. / l[1][0] * m); } } o
}
/// Solution of the linear system.
pub fn lin(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> { gamma2::func::solve(&mut a, &mut b); b }
pub fn norm(v: &[f64]) -> f64 { v.iter().fold(0., |a, x| a.max(x.abs())) }
/// Equation with Jacobian: n functions of n + 1 unknowns; None - outside the domain. The second argument - whether the Jacobian is needed.
pub type Eq<'a> = &'a dyn Fn(&[f64], bool) -> Option<(Vec<f64>, Vec<Vec<f64>>)>;
/// How and where to go by arc: direction of the last unknown, target, units of the unknowns, first and largest step, number of steps.
pub struct Way<'a> { pub dir: f64, pub goal: f64, pub unit: &'a [f64], pub ds: f64, pub max: f64, pub steps: usize }
/// Walk by arc length; the step grows by 1.5 times, and where the tangent prediction missed by less than 2 % of the step, by 4; folds in the last unknown are passed. show(point, residual, step) - at every point, false stops. Returns the last point and whether the path reached the target.
pub fn arc(f: Eq, x0: &[f64], w: &Way, show: &mut dyn FnMut(&[f64], f64, f64) -> bool) -> (Vec<f64>, bool) {
    let n = x0.len(); let up = |x: &[f64]| -> Vec<f64> { x.iter().zip(w.unit).map(|(x, s)| x * s).collect() }; let g = |y: &[f64], j: bool| f(&up(y), j).map(|(v, mut a)| { for r in &mut a { for (a, s) in r.iter_mut().zip(w.unit) { *a *= s; } } (v, a) });
    let mut x: Vec<f64> = x0.iter().zip(w.unit).map(|(x, s)| x / s).collect(); let mut old = vec![0.; n]; old[n - 1] = w.dir; let Some((_, mut a)) = g(&x, true) else { return (up(&x), false) }; let mut ds = w.ds; let log = std::env::var("LOG").is_ok();
    for _ in 0..w.steps {
        let tan = { let mut m = a.clone(); m.push(old.clone()); let mut b = vec![0.; n]; b[n - 1] = 1.; let t = lin(m, b); let s = t.iter().map(|x| x * x).sum::<f64>().sqrt(); t.iter().map(|x| x / s).collect::<Vec<_>>() }; let mut done = None; let (mut bent, mut again) = (1., false);
        while ds > 1e-7 { let left = w.goal / w.unit[n - 1] - x[n - 1]; let end = left * tan[n - 1] > 0. && (left / tan[n - 1]).abs() <= ds; let step = if end { left / tan[n - 1] } else { ds }; let y0: Vec<f64> = x.iter().zip(&tan).map(|(x, t)| x + step * t).collect(); let mut y = y0.clone(); let fix: Vec<f64> = if end { (0..n).map(|j| (j == n - 1) as u8 as f64).collect() } else { tan.clone() }; let mut last = f64::INFINITY;
            for it in 0..8 { let Some((v, j)) = g(&y, true) else { if log { println!("    step {step:.1e}, iteration {it}: denominator"); } break }; let q = norm(&v); if log { println!("    step {step:.1e}, iteration {it}: residual {q:.2e}"); } if q < 1e-9 || (it > 1 && q < 3e-8) { done = Some((q, j, end)); break; } if it > 2 && q > last { break; } last = q; let mut m = j; let mut r: Vec<f64> = v.iter().map(|x| -x).collect(); r.push(-fix.iter().zip(&y).zip(&y0).map(|((t, a), b)| t * (a - b)).sum::<f64>()); m.push(fix.clone()); let d = lin(m, r); if !d.iter().all(|x| x.is_finite()) { break; } for (y, d) in y.iter_mut().zip(d) { *y += d; } }
            if done.is_some() { /* the correction overshot the target - the step again, once exactly up to it, then by division */ if !end && left * tan[n - 1] > 0. && left * (w.goal / w.unit[n - 1] - y[n - 1]) < 0. { done = None; ds = if again { 0.5 * ds } else { (left / tan[n - 1]).abs() * (1. + 1e-12) }; again = true; continue; } let far = y.iter().zip(&y0).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt(); if far < 0.4 * step.abs() + 1e-9 { bent = far / step.abs(); x = y; break; } done = None; } ds *= 0.5; }
        let Some((q, j, end)) = done else { return (up(&x), false) }; a = j; old = tan; if !show(&up(&x), q, ds) { return (up(&x), false); } if end { return (up(&x), true); } ds = (if bent < 0.02 { 4. } else { 1.5 } * ds).min(w.max);
    }
    (up(&x), false)
}
/// Units of residuals and unknowns: m, w - 0.01, C - 0.1, D - 0.01.
pub fn size(n: usize) -> Vec<f64> { let mut o = vec![0.01; 3]; o.extend(vec![0.1; n]); o.extend(vec![0.01; n]); o }
/// Newton with step division until the residual falls (in size units) or the next correction with the same Jacobian (it does not depend on the scale of the equations and does not cut the step for an almost degenerate system); returns the point and the largest residual in these units.
pub fn newton(f: Eq, x0: &[f64], unit: &[f64], steps: usize) -> (Vec<f64>, f64) {
    let len = |v: &[f64]| -> f64 { v.iter().zip(unit).map(|(v, u)| (v / u).powi(2)).sum::<f64>().sqrt() }; let mut x = x0.to_vec(); let Some((mut v, mut a)) = f(&x, true) else { return (x, f64::INFINITY) }; let mut slow = 0;
    for _ in 0..steps { let q = len(&v); if q < 1e-10 { break; } let m: Vec<Vec<f64>> = a.iter().zip(unit).map(|(r, u)| r.iter().zip(unit).map(|(x, s)| x * s / u).collect()).collect(); let m0 = m.clone(); let d = lin(m, v.iter().zip(unit).map(|(v, u)| -v / u).collect()); let sq = |d: &[f64]| d.iter().map(|x| x * x).sum::<f64>().sqrt(); let next0 = sq(&d); let next = |w: &[f64]| { let d = lin(m0.clone(), w.iter().zip(unit).map(|(v, u)| -v / u).collect()); let s = sq(&d); if s.is_finite() { s } else { f64::INFINITY } }; if !d.iter().all(|x| x.is_finite()) { break; } let big = d.iter().fold(0f64, |a, x| a.max(x.abs())); if q < 1e-6 && big < 1e-6 { break; } let mut l = (20. / big).min(1.); let mut ok = false;
        for _ in 0..12 { let y: Vec<f64> = x.iter().zip(&d).zip(unit).map(|((x, d), u)| x + l * d * u).collect(); if let Some((w, _)) = f(&y, false) { if len(&w) < (1. - 0.1 * l) * q || next(&w) < (1. - 0.5 * l) * next0 { x = y; ok = true; break; } } l *= 0.4; } if std::env::var("LOG").is_ok() { println!("    newton: residual {q:.2e}, step {l:.1e}, correction {big:.1e}, accepted {ok}"); } if !ok { break; } slow = if l < 0.02 { slow + 1 } else { 0 }; if slow > 4 { break; } let Some(n) = f(&x, true) else { break }; (v, a) = n; }
    let q = len(&v); (x, q)
}
/// Soft directions of the Jacobian in units of unit: (singular number, shift, residual), from the smallest; inverse iterations.
pub fn soft(j: &[Vec<f64>], unit: &[f64], count: usize) -> Vec<(f64, Vec<f64>, Vec<f64>)> {
    let n = unit.len(); let a: Vec<Vec<f64>> = j[..n].iter().zip(unit).map(|(r, u)| (0..n).map(|k| r[k] * unit[k] / u).collect()).collect(); let at: Vec<Vec<f64>> = (0..n).map(|r| (0..n).map(|c| a[c][r]).collect()).collect(); let len = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt(); let mut o: Vec<(f64, Vec<f64>, Vec<f64>)> = vec![];
    for k in 0..count { let mut v: Vec<f64> = (0..n).map(|i| ((i * (7 + 2 * k) + 3) as f64).sin()).collect(); let (mut l, mut s) = (vec![], 0.); for _ in 0..12 { for f in &o { let c: f64 = f.1.iter().zip(&v).map(|(a, b)| a * b).sum(); for (v, f) in v.iter_mut().zip(&f.1) { *v -= c * f; } } let r = len(&v); for v in &mut v { *v /= r; } let y = lin(at.clone(), v.clone()); let t = len(&y); s = 1. / t; l = y.iter().map(|y| y / t).collect(); v = lin(a.clone(), l.clone()); } let r = len(&v); for v in &mut v { *v /= r; } o.push((s, v, l)); } o
}
/// Condition on eta_h: given, by the vertex with the scalar, by the vertex with the vector, by their average, vector and scalar with fractions 1 - t and t; Toward(e, t, w) - between the given e (t = 0) and the condition with scalar or vector (t = 1; w = 1 or 0).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Dim { Fixed, Scalar, Vector, Mean, Part(f64), /** instead of the condition w_T is given: walk along the branch where eta_h almost does not change */ Wide(f64), /** (eta0, t, w): from eta_h = eta0 at t = 0 to the condition at t = 1, w - fraction of the scalar in it */ Toward(f64, f64, f64) }
impl Dim { pub fn pick(self, e: [f64; 2], eta: f64) -> f64 { match self { Dim::Fixed => eta, Dim::Scalar => e[0], Dim::Vector => e[1], Dim::Mean => 0.5 * (e[0] + e[1]), Dim::Part(t) => t * e[0] + (1. - t) * e[1], Dim::Wide(_) => eta, Dim::Toward(e0, t, w) => (1. - t) * e0 + t * (w * e[0] + (1. - w) * e[1]) } } }
impl Model<'_> {
    /// <hh> equations together with the condition on eta_h; unknowns - state and eta_h.
    pub fn whole(&self, y: &[f64], dim: Dim, grad: bool) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
        let n = y.len() - 1; let (mut v, mut a) = self.miss(&y[..n], y[n], grad)?; if let Dim::Wide(w) = dim { v.push(y[1] - w); if grad { a.push((0..=n).map(|j| (j == 1) as u8 as f64).collect()); } return Some((v, a)); } let c = |y: &[f64]| y[n] - dim.pick(self.need(&y[..n], y[n]), y[n]); v.push(c(y));
        if grad { a.push(if dim == Dim::Fixed { v[n] = 0.; (0..=n).map(|j| (j == n) as u8 as f64).collect() } else {
            // pick is linear in the pair of conditions
            let p = |e: [f64; 2]| dim.pick(e, y[n]); let w = [p([1., 0.]) - p([0.; 2]), p([0., 1.]) - p([0.; 2])]; self.need_slope(&y[..n], y[n], w).into_iter().enumerate().map(|(j, s)| (j == n) as u8 as f64 - s).collect() }); } Some((v, a))
    }
    /// Matrix of the linear descent at a solution: d(state) / d ln(1/k), eta_h eliminated by the condition.
    /// The regulator here is taken with kappa fixed; outside the point r[dkappa/dln k] is added to its rate, that is, the exact exponents are those of (1 - N)^-1 J. l3 and w3 / w are regarded here as constant, their own running is not taken into account. The correction N sits at p < 4 and does not change the growth at large p, but slow exponents must not be taken from here.
    pub fn drift(&self, y: &[f64], dim: Dim) -> Option<Vec<Vec<f64>>> { let n = y.len() - 1; let (_, a) = self.whole(y, dim, true)?; let c = &a[n]; Some(a[..n].iter().map(|r| (0..n).map(|j| r[j] - r[n] * c[j] / c[n]).collect()).collect()) }
    /// Refinement by Newton: (state and eta_h, residual).
    pub fn settle(&self, y: &[f64], dim: Dim) -> (Vec<f64>, f64) { let mut u = size(self.q.n()); u.push(0.1); newton(&|y, j| self.whole(y, dim, j).map(|(mut v, a)| { if dim == Dim::Fixed { v[y.len() - 1] = 0.; } (v, a) }), y, &u, 25) }
}
#[cfg(test)]
mod tests { use super::*;
    /// Exact derivatives of the matter eta against differences, together with the eta themselves.
    #[test]
    fn response_exact() { let q = Geom::to(14, Grid { nr: 2, na: 2 }, 0.02, 2, "", 1., true); for (mix, s, own) in [(higgs::reg::GAUSS, 0., [0.; 4]), (higgs::reg::EXP, 0., [0.; 4]), (higgs::reg::GAUSS, 0., [0.4, 0.04, -0.3, 1.]), (higgs::reg::EXP, 0., [1., 0.04, -0.3, 1.])] { let o = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, v, v], 2., 8.); let m = Model::new(&q, Point { id: 0, a: 1.5, mix, own, s, vol: 0., w: 0.03, c: o(0.1), d: o(0.02), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. }, Vert { own: 1., ws: 0. }); let mut x = vec![0.03, 0.02, 0.05]; x.extend(q.b.z.iter().map(|z| 0.1 / (1. + z))); x.extend(q.b.z.iter().map(|z| 0.03 / (1. + 0.3 * z)));
        let (e, g, _) = crate::resp::Resp::new(&q.b, s, m.reg, ETAS).grad(&q.b, m.reg, &x, &|_| [0.; 2], 0.4); let f = m.etas(&x, 0.4); let top = g.iter().flatten().fold(0f64, |a, x| a.max(x.abs())); for i in 0..3 { assert!((e[i] - f[i]).abs() < 1e-12, "{} {}", e[i], f[i]); } for j in 0..=x.len() { let h = 1e-5; let at = |s: f64| { let (mut y, mut t) = (x.clone(), 0.4); if j < x.len() { y[j] += s; } else { t += s; } m.etas(&y, t) }; let (a, b) = (at(h), at(-h)); for i in 0..3 { assert!(((a[i] - b[i]) / (2. * h) - g[j][i]).abs() < 1e-6 * top, "{j} {i} {} {}", (a[i] - b[i]) / (2. * h), g[j][i]); } } } }
    /// kappa_T = w z, kappa_S = -w z / 2, eta_h = 0: by parts V = 1/(8 pi^2) (5/12 - 2/12) (2/w) int (1 - z^2/P^2) dz, positive at w > 0.
    #[test]
    fn spread_free() { let q = Geom::to(14, Grid { nr: 2, na: 2 }, 0.02, 2, "", 0., true); for mix in [higgs::reg::GAUSS, higgs::reg::EXP, higgs::reg::BOSE] { let o = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, v, v], 2., 8.); let m = Model::new(&q, Point { id: 0, a: 2., mix, own: [0.; 4], s: 0., vol: 0., w: 0.03, c: o(0.), d: o(0.), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. }, Vert { own: 1., ws: 0. }); let mut x = vec![0.; 31]; x[1] = 0.03; x[2] = 0.03; let v = m.spread(&x, 0., 0.); let h = 3e-4; let i: f64 = (0..100_000).map(|k| { let z = (k as f64 + 0.5) * h; let p = reg(m.reg, z)[0]; 1. - z * z / p / p }).sum::<f64>() * h; let e = 2. / 0.03 * i / (8. * PI * PI); assert!((v[0] / (5. / 12. * e) - 1.).abs() < 1e-6 && (v[1] / (-e / 6.) - 1.).abs() < 1e-6, "{v:?} {e}"); } }
    /// Parts of y'/y against higgs without matter eta: kappa_S of both signs, a and eta_h different.
    #[test]
    fn linked() { for (a, eta, m, wt, ws, c) in [(1., 0.4, 0.027, -0.019, -0.018, -0.005), (2., 0., 0.03, 0.03, 0.03, 0.2), (2., -0.3, 0.03, -0.034, -0.045, 0.1), (4., 0.3, 0.04, -0.03, 0.05, 0.16), (1.5, 2.4, 0.1, 0.33, 0.45, -0.115)] { let k = |z: f64| { let g = 1. / (1. + 0.3 * z); [[m + wt * z + 0.02 * z * z, wt + 0.04 * z], [m - 0.5 * ws * z - 1.5 * c * z * z * g, -0.5 * ws - 1.5 * c * (2. * z * g - 0.3 * z * z * g * g)]] }; let t = link(&k, a.into(), eta); let zero = |_: f64| (0., 0.); let s = higgs::State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a, frozen: false };
        let y = s.run_by(&|two, z, _, _| { let l = leg(&k, a, eta, z)[!two as usize]; (0.5 * l[0], 0.5 * l[1]) }, Default::default(), 48).yuk; let u: f64 = t.iter().sum(); println!("a {a}: {t:?} sum {u} higgs {y}"); assert!((u - y).abs() < 1e-5 * (1. + y.abs()), "{u} {y}"); } }
    /// The walk stops at the target also where the prediction did not reach it and the correction overshot it.
    #[test]
    fn goal() { let f = |y: &[f64], j: bool| Some((vec![y[0] - 1. + (-5. * y[1]).exp()], if j { vec![vec![1., -5. * (-5. * y[1]).exp()]] } else { vec![] })); for ds in [0.1, 0.3, 0.6, 0.9, 1.5, 3., 6.] { let (x, ok) = arc(&f, &[0., 0.], &Way { dir: 1., goal: 1., unit: &[1., 1.], ds, max: 4., steps: 50 }, &mut |_, _, _| true); println!("{ds}: {x:?} {ok}"); assert!(ok && (x[1] - 1.).abs() < 1e-12, "{ds}: {x:?}"); } }
    /// Three-graviton coupling: the graviton loops in L come with l3^2, in the condition on matter with l3, matter without a factor; the Jacobian together with the condition on eta_h agrees with differences.
    #[test]
    fn triple() { let q = Geom::new(8, Grid { nr: 4, na: 4 }, 0.02, 2, ""); let f = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, 0.9 * v, 0.7 * v], 2., 8.); let m = Model::new(&q, Point { id: 0, a: 2., mix: higgs::reg::GAUSS, own: [0.; 4], s: 0., vol: 0., w: 0.03, c: f(0.1), d: f(0.05), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. }, Vert { own: 1., ws: 0. }); let mut y = m.first(); y[0] = 0.03; let n = y.len(); y.push(0.2);
        let l = |t: f64| { m.tri.set(t); m.flow(&y[..n], 0.2, false).unwrap() }; let (a, b, c) = (l(1.), l(1.3), l(0.)); let mut big = 0f64; for ((a, b), c) in a.iter().zip(&b).zip(&c) { for s in 0..2 { let g = a[s].0 - c[s].0; big = big.max(g.abs()); assert!((b[s].0 - c[s].0 - 1.69 * g).abs() < 1e-12 * (1. + a[s].0.abs())); } } assert!(big > 1e-3);
        let h = |t: f64| { m.tri.set(t); m.need(&y[..n], 0.2) }; let (a, b, c) = (h(1.), h(1.3), h(0.)); for i in 0..2 { let g = a[i] - c[i]; assert!(g.abs() > 1e-6 && (b[i] - c[i] - 1.3 * g).abs() < 1e-10, "the exchange through the h-h-h vertex comes with l3: {a:?} {b:?} {c:?}"); }
        m.tri.set(1.3); m.w3.set(0.7); let j = m.whole(&y, Dim::Scalar, true).unwrap().1; for i in [0, 1, 2, 5, n - 3, n] { let h = 1e-5; let (mut u, mut v) = (y.clone(), y.clone()); u[i] += h; v[i] -= h; let (u, v) = (m.whole(&u, Dim::Scalar, false).unwrap().0, m.whole(&v, Dim::Scalar, false).unwrap().0); for r in 0..=n { let d = (u[r] - v[r]) / (2. * h); assert!((d - j[r][i]).abs() < 1e-5 * (1. + d.abs()), "line {r}, column {i}: {d} {}", j[r][i]); } } }
    /// Feed: the added term to <hh> is linear in the fraction and equals lift; the Jacobian with it is correct up to the response of the field eta in the added term itself.
    #[test]
    fn fed() { let q = Geom::to(8, Grid { nr: 2, na: 2 }, 0.02, 2, "", 1., true); let f = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, 0.9 * v, 0.7 * v], 2., 8.); let mut m = Model::new(&q, Point { id: 0, a: 1., mix: higgs::reg::GAUSS, own: [0.; 4], s: 0., vol: 0., w: 0.03, c: f(0.1), d: f(0.05), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. }, Vert { own: 1., ws: 0. }); let mut y = m.first(); y[0] = 0.03; let n = y.len(); y.push(0.2); let parts = m.food();
        let lift = m.lift(&y[..n], 0.2, false).unwrap(); let at = |m: &Model| -> Vec<[f64; 2]> { m.flow(&y[..n], 0.2, false).unwrap().iter().map(|l| [l[0].0, l[1].0]).collect() }; let base = at(&m); let mut big = 0f64; for t in [0., 0.4, 1.] { m.feed = Some(Feed { t, parts: parts.clone() }); for ((a, b), l) in at(&m).iter().zip(&base).zip(&lift) { for s in 0..2 { big = big.max(l[s].abs()); assert!((a[s] - b[s] - t * l[s]).abs() < 1e-9 * (1. + b[s].abs()), "{t}: {} {}", a[s] - b[s], l[s]); } } } assert!(big > 1e-3);
        // Jacobian columns with and without the added term: the discrepancy with differences is only the response of the field eta (in eta_h there is nothing else besides it, the column is not compared)
        let j = m.whole(&y, Dim::Scalar, true).unwrap().1; m.feed = None; let j0 = m.whole(&y, Dim::Scalar, true).unwrap().1; for i in [0, 1, 2, 4] { let mut d = |t: bool| { m.feed = t.then(|| Feed { t: 1., parts: parts.clone() }); let h = 1e-5; let (mut u, mut v) = (y.clone(), y.clone()); u[i] += h; v[i] -= h; let (u, v) = (m.whole(&u, Dim::Scalar, false).unwrap().0, m.whole(&v, Dim::Scalar, false).unwrap().0); (0..n).map(|r| (u[r] - v[r]) / (2. * h)).collect::<Vec<_>>() }; let (a, b) = (d(true), d(false)); let add = (0..n).map(|r| (a[r] - b[r]).abs()).fold(0., f64::max); for r in 0..n { assert!((j[r][i] - j0[r][i] - a[r] + b[r]).abs() < 0.05 * add + 1e-6, "line {r}, column {i}: {} {}", j[r][i] - j0[r][i], a[r] - b[r]); } } }
    /// The rate of kappa itself in the exchange and the condition on eta_h: pace is linear and gives (4 - eta) kappa - 2 z kappa' of the function, the Jacobian is correct together with the response of the rate to the state.
    #[test]
    fn own_speed() { let q = Geom::to(8, Grid { nr: 2, na: 2 }, 0.02, 2, "", 1., true); let f = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, 0.9 * v, 0.7 * v], 2., 8.); let reg = Reg { a: 1., mix: higgs::reg::GAUSS, own: [1., 0.041, -0.08, 0.] }; let mut m = Model::new(&q, Point { id: 0, a: 1., mix: reg.mix, own: reg.own, s: 0., vol: 0., w: 0.03, c: f(0.1), d: f(0.05), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. }, Vert { own: 1., ws: 0. }); let mut y = m.first(); y[0] = 0.03; let n = y.len(); y.push(-0.2);
        let (p, x) = (m.pace(&y[..n], -0.2), y[..n].to_vec()); let (a, b) = (q.fields(&p), q.fields(&x)); for z in q.b.z.iter().copied().filter(|z| *z < 20.) { for i in 0..2 { let (u, v) = (a.kin(z)[i][0], b.kin(z)[i]); assert!((u - 4.2 * v[0] + 2. * z * v[1]).abs() < 1e-9 * (1. + z * z), "{z}: {u} {}", 4.2 * v[0] - 2. * z * v[1]); } }
        let d = std::sync::Arc::new(crate::dress::Dress::new(&q, reg, &crate::dress::Mode { us: vec![0., 0.3, 0.7, 0.95], mu: 0., plain: false })); for (t, own) in [(0., 1.), (0.6, 0.4)] { m.dress = Some(Shift { d: d.clone(), t, verts: true, hh: false, own }); let j = m.whole(&y, Dim::Scalar, true).unwrap().1; for i in [0, 1, 2, 4, n - 2, n] { let h = 1e-5; let (mut u, mut v) = (y.clone(), y.clone()); u[i] += h; v[i] -= h; let (u, v) = (m.whole(&u, Dim::Scalar, false).unwrap().0, m.whole(&v, Dim::Scalar, false).unwrap().0); for r in 0..=n { let d = (u[r] - v[r]) / (2. * h); assert!((d - j[r][i]).abs() < 1e-5 * (1. + d.abs()), "fractions {t} {own}, line {r}, column {i}: {d} {}", j[r][i]); } } } }
    /// Exact row of the condition on eta_h against differences with a fourth-order correction: all columns, both fields, regulator shapes, metric form, fractions of the couplings in the vertices, l3 and w3.
    #[test]
    fn condition() { let q = Geom::to(10, Grid { nr: 2, na: 2 }, 0.02, 2, "", 1., true); let o = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, 0.9 * v, 0.7 * v], 2., 8.); for (mix, own, s, vert) in [(higgs::reg::GAUSS, [0.; 4], 0., Vert { own: 1., ws: 0. }), (higgs::reg::EXP, [0.; 4], 0.4, Vert { own: 0.7, ws: 0.3 }), (higgs::reg::GAUSS, [0.4, 0.04, -0.3, 0.8], 0.4, Vert { own: 0.7, ws: 0.3 }), (higgs::reg::BOSE, [1., 0.04, 0.3, 0.], 0., Vert { own: 1., ws: 1. })] {
        let m = Model::new(&q, Point { id: 0, a: 1.5, mix, own, s, vol: 1., w: 0.03, c: o(0.1), d: o(0.02), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. }, vert); m.tri.set(1.3); m.w3.set(0.7); let mut x = vec![0.03, 0.02, -0.05]; x.extend(q.b.z.iter().map(|z| -0.1 / (1. + z))); x.extend(q.b.z.iter().map(|z| 0.03 / (1. + 0.3 * z))); let n = x.len();
        for w in [[1., 0.], [0., 1.], [0.3, 0.7]] { let g = m.need_slope(&x, 0.4, w); let top = g.iter().fold(0f64, |a, x| a.max(x.abs())); assert!(g.len() == n + 1 && top > 1e-2); for j in 0..=n { let h = 1e-3 * if j < n { x[j].abs() + 1e-3 } else { 1. }; let at = |t: f64| { let (mut y, mut e) = (x.clone(), 0.4); if j < n { y[j] += t; } else { e += t; } let u = m.need(&y, e); w[0] * u[0] + w[1] * u[1] }; let d = |h: f64| (at(h) - at(-h)) / (2. * h); let d = (4. * d(h) - d(2. * h)) / 3.; assert!((d - g[j]).abs() < 1e-8 * top, "{mix:?} {own:?} {w:?} column {j}: {d} {}", g[j]); } }
        // weights of the conditions in whole: the last row y[n] - pick(need)
        let mut y = x.clone(); y.push(0.4); for dim in [Dim::Scalar, Dim::Vector, Dim::Mean, Dim::Part(0.3), Dim::Toward(-1., 0.4, 0.), Dim::Toward(-1., 0.4, 0.8)] { let row = m.whole(&y, dim, true).unwrap().1.pop().unwrap(); for j in [1, 4, n] { let h = 1e-3 * (y[j].abs() + 1e-3); let at = |t: f64| { let mut y = y.clone(); y[j] += t; y[n] - dim.pick(m.need(&y[..n], y[n]), y[n]) }; let d = |h: f64| (at(h) - at(-h)) / (2. * h); let d = (4. * d(h) - d(2. * h)) / 3.; assert!((d - row[j]).abs() < 1e-7 * (1. + d.abs()), "{dim:?} column {j}: {d} {}", row[j]); } } } }
    /// Matter alone: the descent exponents are exactly 4 (mass), 2, 2 (w_T, w_S), 0, 0 (C, D at z = 0), the others decrease.
    #[test]
    fn canonical() { let q = Geom::new(14, Grid { nr: 2, na: 2 }, 0.02, 2, ""); let f = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, v, v], 2., 8.); let m = Model::new(&q, Point { id: 0, a: 2., mix: higgs::reg::GAUSS, own: [0.; 4], s: 0., vol: 0., w: 0.03, c: f(0.1), d: f(0.05), eta: higgs::Eta { phi: 0., psi: 0., a: 0. }, top: 9. }, Vert { own: 1., ws: 0. }); m.load.set(0.); let mut y = m.first(); y.push(0.); let mut v = descent::point::eigvals(&m.drift(&y, Dim::Fixed).unwrap()); v.sort_by(|a, b| b.0.total_cmp(&a.0)); for (v, e) in v.iter().zip([4., 2., 2., 0., 0.]) { assert!((v.0 - e).abs() < 1e-6 && v.1.abs() < 1e-6, "{} {}", v.0, v.1); } assert!(v[5].0 < -0.5); }
    /// Soft directions of a matrix with a known decomposition: numbers 5, 1e-3, 1e-6 and rotations on the right and left.
    #[test]
    fn soft_known() { let turn = |t: f64, i: usize, j: usize| -> Vec<Vec<f64>> { (0..3).map(|r| (0..3).map(|c| if r == c { if r == i || r == j { t.cos() } else { 1. } } else if (r, c) == (i, j) { -t.sin() } else if (r, c) == (j, i) { t.sin() } else { 0. }).collect()).collect() }; let mul = |a: &[Vec<f64>], b: &[Vec<f64>]| -> Vec<Vec<f64>> { a.iter().map(|r| (0..3).map(|c| (0..3).map(|k| r[k] * b[k][c]).sum()).collect()).collect() };
        let (u, v) = (mul(&turn(0.4, 0, 1), &turn(1.1, 1, 2)), mul(&turn(0.9, 0, 2), &turn(0.3, 0, 1))); let d = [5., 1e-3, 1e-6]; let m: Vec<Vec<f64>> = (0..3).map(|r| (0..3).map(|c| (0..3).map(|k| u[r][k] * d[k] * v[c][k]).sum()).collect()).collect(); let o = soft(&m, &[1.; 3], 2);
        for (k, i) in [(0, 2), (1, 1)] { let (s, r, l) = &o[k]; assert!((s / d[i] - 1.).abs() < 1e-6, "{s}"); let c = |x: &[f64], w: &[Vec<f64>]| (0..3).map(|j| x[j] * w[j][i]).sum::<f64>().abs(); assert!((c(r, &v) - 1.).abs() < 1e-6 && (c(l, &u) - 1.).abs() < 1e-6); } }
}
