//! Vertices 'slow field and two h' at any momenta p and q by direct calculation.
//! The rate of a loop with simple vertices is a total derivative in scale: B = eta_h L - dL / dln(x), x is a common factor of the momenta. So the equation along a ray dv / dln(x) + e v = -(B - B(0)) is solved through the loop itself: v = g(1) - (e + eta_h) * integral g(x) x^(e - 1) dx from 0 to 1, g = L - L(0, 0), e is the dimension of the vertex.
use fluct::geom::WAVES;
use inner::tower::{Back, Funcs, Tape, Work};
use psicurv::{direct::{exact, ray::{once, props, Amp, Props}, spin, wide::{bare_wide, pack, Mat4, W}}, point::Point};
pub mod bend; #[cfg(test)] mod ward;
pub mod gap;
pub mod zero;
use std::f64::consts::PI;
pub type M4 = [f64; 16]; pub type V4 = [f64; 4];
pub fn dot(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
pub fn plus(a: &V4, b: &V4) -> V4 { std::array::from_fn(|i| a[i] + b[i]) }
/// External h with momentum p along axis 3: four waves WAVES.
pub fn outer() -> [M4; 4] { let m = fluct::geom::modes([0., 1.]); std::array::from_fn(|i| m[WAVES[i].0]) }
/// Modes of the second h with momentum q in the plane of axes 2 and 3, as in the outer loop.
pub fn modes(q: &V4) -> [M4; 6] { let r = q[2].hypot(q[3]); fluct::geom::modes([q[2] / r, q[3] / r]) }
/// How many times larger the error of C and D is on the graviton line: scalar, spin 2.
pub fn weight(p: &Point, z: f64) -> [f64; 2] { let o = p.own.as_ref().expect("propagator fluct"); let c = p.cd(z); [1.5 * (0.1 + z * z) / (o.m - 0.5 * o.ws * z - 1.5 * c[0][0] * z * z + 2. * o.cut(1, z)[0]).abs(), (0.1 + z * z) / (o.m + o.wt * z + c[1][0] * z * z + 2. * o.cut(0, z)[0]).abs()] }
/// Number of poles of C and D, the first, ratio of neighbouring ones (examples/poles.rs): the graviton line is right to 1-3 %. A fit with equal weights erred for the scalar by up to 9 % exactly where its line is largest.
const POLES: (usize, f64, f64) = (6, 0.32, 2.62);
/// Unit shifts of the graviton vertices: constant w, C and D.
pub const UNITS: usize = 3;
/// State: propagator and graviton vertices.
pub struct Grav<'a> { pub p: &'a Point, /** for vertices with three and with four h */ tapes: [Tape; 2], f: Funcs, /** own action functions for the vertices with three and with four h; none - the same as for the propagator */ acts: Option<[Funcs; 2]>, /** unit shifts of the vertices with three and four h */ marks: Option<[Funcs; UNITS]>, /** how the loop points are arranged */ shell: Shell, /** subtracted L(0, 0) */ pub zero: Option<zero::Zero>, /** error of the fit of C and D */ pub bad: f64, /** dimensions of the two-h vertex: Yukawa, ψ, phi */ e: [f64; 3] }
impl<'a> Grav<'a> {
    /// eta - phi, ψ; yuk - y'/y.
    pub fn new(p: &'a Point, eta: [f64; 2], yuk: f64) -> Grav<'a> { let o = p.own.as_ref().expect("propagator fluct"); assert!(o.cubes.is_none(), "there are no vertices from cubes of curvature here"); let h = o.eta; let e = [eta[1] + 0.5 * eta[0] - yuk + h, eta[1] + h, eta[0] + h]; let (f, bad) = Funcs::weighted(p.w, &|z| { let c = p.cd(z); [c[0][0], c[1][0]] }, &|z| weight(p, z), 300., POLES.0, POLES.1, POLES.2); let mut g = Grav { p, tapes: [Tape::new(3), Tape::new(4)], f, acts: None, marks: None, bad, e, shell: Shell { r4: vec![], cdf: vec![], rho: vec![] }, zero: None }; g.shell = Shell::new(&|z| g.prop(z)[1], 0.5); g }
    /// The action functions of the vertices with three and with four h are their own: w, C and D with the same poles as funcs.
    pub fn vertices(mut self, acts: [Funcs; 2]) -> Self { assert!(self.zero.is_none(), "the table is already built with the former vertices"); assert!(acts.iter().all(|a| a.m == self.f.m), "the poles differ"); self.acts = Some(acts); self }
    /// Also compute the response to unit shifts of the vertices with three and four h, the term with the h^4 vertex separately and its shares (Heaps). The answer does not need this.
    pub fn probe(mut self) -> Self { assert!(self.zero.is_none(), "the table is already built without these vertices"); self.marks = Some(inner::own::units(&self.f.m, &[]).try_into().ok().unwrap()); self }
    /// Take the subtracted L(0, 0) from the table (zero.rs) instead of computing it at every point: half the work. Call after vertices and probe.
    pub fn tabled(mut self, act: (&exact::Act, &spin::Act), nt: usize) -> Self { self.zero = Some(zero::Zero::new(&self, act, Shell::TOP + 40., nt)); self }
    /// Whether the response to vertex shifts is computed.
    pub fn probed(&self) -> bool { self.marks.is_some() }
    /// Fit poles and the fit itself.
    pub fn funcs(&self) -> &Funcs { &self.f }
    /// C and D from the fit.
    pub fn fitted(&self, z: f64) -> [f64; 2] { let at = |f: &inner::tower::Fit| f.end + f.r.iter().zip(&self.f.m).map(|(r, m)| r / (z + m)).sum::<f64>(); let (s, d) = (at(&self.f.scalar), at(&self.f.tensor)); [s - d / 6., d] }
    /// Line values: spin 2, scalar. C and D are the same as in the vertices, otherwise at large momenta the cancellation is lost.
    pub fn prop(&self, z: f64) -> [f64; 2] { let o = self.p.own.as_ref().expect("propagator fluct"); let [c, d] = self.fitted(z); [2. / (o.m + o.wt * z + d * z * z + 2. * o.cut(0, z)[0]), 2. / (o.m - 0.5 * o.ws * z - 1.5 * c * z * z + 2. * o.cut(1, z)[0])] }
}
/// g[0] (spin 2) + g[1] (scalar) from symmetric x at momentum k.
fn spread(x: &M4, k: &V4, g: [f64; 2]) -> M4 {
    let z = dot(k, k).max(1e-300); let u: V4 = std::array::from_fn(|a| (0..4).map(|b| x[4 * a + b] * k[b]).sum()); let uu = dot(&u, k) / z; let tr = x[0] + x[5] + x[10] + x[15]; let t = (tr - uu) / 3.; let c = (4f64 / 3.).sqrt(); let s = c * (uu - 0.25 * tr);
    std::array::from_fn(|i| { let (a, b) = (i / 4, i % 4); let n = k[a] * k[b] / z; let d = if a == b { 1. } else { 0. }; let y = x[i] - (k[a] * u[b] + u[a] * k[b]) / z + n * uu; g[0] * (y - t * (d - n)) + g[1] * s * c * (n - 0.25 * d) })
}
/// Pairs (wave p, mode q) that are computed, and how many times each enters the answer. Rotation of axes 0 and 1, transverse to p and q, changes nothing, and under it the modes behave as quantities with projection 2 (0 and 3), 1 (1 and 2) and 0 (4 and 5). The field carries away no more than one, so pairs with a projection difference of 2 give nothing. Modes q 1 and 2 go into each other, and for waves 4, 3 and 5 their contributions after the integral are equal: one is computed, twice.
pub const PAIRS: [(usize, usize, f64); 15] = [(0, 1, 2.), (0, 4, 1.), (0, 5, 1.), (1, 0, 1.), (1, 1, 1.), (1, 2, 1.), (1, 3, 1.), (1, 4, 1.), (1, 5, 1.), (2, 0, 1.), (2, 1, 2.), (2, 3, 1.), (3, 1, 2.), (3, 4, 1.), (3, 5, 1.)];
/// Vertices at all mode pairs: [wave p][mode q].
pub type Pairs = [[Amp; 6]; 4];
/// What is added up separately: 0 - without 'both h on the graviton'; 1 - that one alone. Further - only with Grav::probe: 2 - in it the term with the h^4 vertex; 3 - its share from |l| > 1; 4 - the share where the h^4 vertex has a scalar mode of the internal line; from 5 - the same at unit h^4 shifts; from 8 and from 11 - parts 0 and 1 in first order in unit h^3 shifts; from 14 - part 1 in second, over pairs TWINS. There is nothing above second order in the h^3 shifts in the vertex.
pub const PARTS: usize = 5 + 3 * UNITS + TWINS.len(); /// Pairs of shifts of the h^3 vertex: coefficient of the product s_i s_j.
pub const TWINS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]; pub const AT33: usize = 5 + 3 * UNITS; pub const FAR4: usize = 3; pub const AT4: usize = 5; pub const AT3: [usize; 2] = [AT4 + UNITS, AT4 + 2 * UNITS]; pub type Heaps = Box<[Pairs; PARTS]>;
/// Point weight: common w; part - an extra factor for the parts with the h^4 vertex, zero - do not compute; rest - factor for all parts of quiet pairs, zero - these pairs are absent at the point.
#[derive(Clone, Copy)]
pub struct Weight { pub w: f64, pub part: f64, pub rest: f64 }
impl Weight {
    /// Almost all the noise comes from pairs with the scalar mode q. The other twelve are usually 10-1000 times quieter; at q near -p they are not quieter, but there the numbers themselves are small.
    pub fn loud(b: usize) -> bool { b == 5 }
    /// Point j of n: when there are at least 64 per centre, quiet pairs are computed at every fourth one, the response of noisy pairs to the h^4 vertex at every second one. With 16 points per centre one cannot thin out, the lattice degenerates.
    fn at(j: usize, n: usize) -> Weight { if n < 64 * 4 { return Weight { w: 1., part: 1., rest: 1. }; } let j = j / 4; Weight { w: 1., part: if j % 2 == 0 { 2. } else { 0. }, rest: if j % 4 == 0 { 4. } else { 0. } } }
    /// Weight of a pair with mode q number b; four - the part with the h^4 vertex.
    fn of(&self, b: usize, four: bool) -> f64 { self.w * if !Self::loud(b) { self.rest } else if four { self.part } else { 1. } }
}
/// Legs p and q at one scale.
struct Side<'a> { p: V4, q: V4, out: [M4; 4], m: [M4; 6], /** h^3 vertices with one wave p and with one mode q */ one: Back<'a>, two: Back<'a>, /** which mode pairs are computed */ list: Vec<(usize, usize)>, /** waves p and modes q that are in them: only they are built */ used: [Vec<usize>; 2], /** all waves, modes and pairs at once */ all: Back<'a>, /** the same for the vertices with three h, if they have their own functions */ cubic: Option<Back<'a>>, /** the same at unit shifts */ marks: Option<[Marks<'a>; UNITS]> }
/// Vertices with a unit shift: all legs at once and h^3 with wave p and with mode q.
struct Marks<'a> { all: Back<'a>, one: Back<'a>, two: Back<'a> }
impl<'a> Side<'a> {
    fn new(g: &'a Grav, p: f64, q: &V4) -> Side<'a> { Side::of(g, (outer(), [0., 0., 0., p]), (modes(q), *q), PAIRS.iter().map(|x| (x.0, x.1)).collect()) }
    fn of(g: &'a Grav, (out, p): ([M4; 4], V4), (m, q): ([M4; 6], V4), list: Vec<(usize, usize)>) -> Side<'a> { let (f3, f4) = g.acts.as_ref().map_or((&g.f, &g.f), |[a, b]| (a, b)); let back = |h: &[M4], k: &V4| Back::star(&g.tapes[0], f3, (h, k), (&[], k), &[]); let used = [(0..4).filter(|a| list.iter().any(|x| x.0 == *a)).collect::<Vec<_>>(), (0..6).filter(|b| list.iter().any(|x| x.1 == *b)).collect()]; let (uo, um): (Vec<M4>, Vec<M4>) = (used[0].iter().map(|a| out[*a]).collect(), used[1].iter().map(|b| m[*b]).collect()); let place = |u: &[usize], a: usize| u.iter().position(|x| *x == a).unwrap(); let near: Vec<(usize, usize)> = list.iter().map(|x| (place(&used[0], x.0), place(&used[1], x.1))).collect(); let all = Back::star(&g.tapes[1], f4, (&uo, &p), (&um, &q), &near); let cubic = g.acts.as_ref().map(|_| all.with(f3)); let (one, two) = (back(&uo, &p), back(&um, &q)); let marks = g.marks.as_ref().map(|f| std::array::from_fn(|k| { Marks { all: all.with(&f[k]), one: one.with(&f[k]), two: two.with(&f[k]) } })); Side { p, q, out, m, one, two, all, cubic, marks, list, used } }
    /// Integrand at momentum l of the graviton line, added with weight Weight; on - which arrangements: both h on the field, one on the graviton, both. They are added up by Heaps parts.
    fn at(&self, g: &Grav, (f, s): (&exact::Act, &spin::Act), l: &V4, w: Weight, on: [bool; 3], r: &mut Room, o: &mut Heaps) {
        let neg = l.map(|x| -x); let (kp, kq) = (plus(&neg, &self.p), plus(&neg, &self.q)); let kk = plus(&kp, &self.q); let gl = g.prop(dot(l, l)); let (gp, gq, gk) = (g.prop(dot(&kp, &kp)), g.prop(dot(&kq, &kq)), g.prop(dot(&kk, &kk))); let m = inner::rest::waves(l); let gi = |i: usize| gl[(i == 5) as usize];
        let plain = f.z.is_empty() && s.z.is_empty() && s.y.is_empty(); let (pp, qq) = (self.p, self.q); let line = [&[neg, *l, pp, qq][..], &[kp, *l, qq], &[kq, *l, pp], &[kk, *l]].map(|k| props(g.p, k)); let mut runs = [Batch::default(); 4]; // the response to shifts is not needed at every point
        let marks: &[Marks] = if on[2] && (w.part != 0. || w.rest != 0.) { self.marks.as_ref().map_or(&[], |m| m) } else { &[] };
        // field chain with arrangement number n: added to part h of mode pair (a, b) with weight c; the simple ones are computed four at a time
        let ks: [&[V4]; 4] = [&[neg, *l, pp, qq], &[kp, *l, qq], &[kq, *l, pp], &[kk, *l]]; let mut run = |o: &mut Heaps, n: usize, at: (usize, usize, usize), c: f64, l: &[&M4]| if plain { runs[n].push(&line[n], ks[n], l, (at, c), o); } else { let legs: Vec<(&M4, V4)> = l.iter().copied().zip(ks[n].iter().copied()).collect(); o[at.0][at.1][at.2].put(c, &once(g.p, f, s, &legs)); };
        let on_line = |x: &[M4; 6], k: &V4, g: [f64; 2]| -> [M4; 6] { std::array::from_fn(|i| spread(&x[i], k, g)) };
        let [ua, ub] = &self.used; let pairs = 1 + ua.len() + ub.len(); let (mut tp, mut tq) = ([[[0.; 16]; 6]; 4], [[[0.; 16]; 6]; 6]); if on[1] || on[2] { let others: Vec<&Back> = self.cubic.iter().chain(marks.iter().map(|x| &x.all)).collect(); r.more.resize_with(others.len(), Vec::new); self.all.apply_all(&mut r.w, &neg, &m, 0, &mut r.all, &others, &mut r.more); let three = if self.cubic.is_some() { &r.more[0] } else { &r.all }; let (na, nb) = (ua.len(), ub.len()); for (a, x) in ua.iter().zip(&three[1..]) { tp[*a] = on_line(x, &kp, gp); } for (b, x) in ub.iter().zip(&three[1 + na..][..nb]) { tq[*b] = on_line(x, &kq, gq); } }
        // both h on the graviton: h^3 vertices are matrices between the modes of neighbouring links, the same for all pairs
        let inner = |x: &M4, y: &M4| -> f64 { let mut s = 0.; for i in 0..16 { s += x[i] * y[i]; } s }; let (wp, wq, wk) = (inner::rest::waves(&kp), inner::rest::waves(&kq), inner::rest::waves(&kk)); let grid = |x: &[M4; 6], to: &[M4; 6], g: [f64; 2]| -> [[f64; 6]; 6] { std::array::from_fn(|i| std::array::from_fn(|j| inner(&x[i], &to[j]) * g[(j == 5) as usize])) };
        let (mut fp, mut fq, mut sp, mut sq) = ([[[0.; 6]; 6]; 6], [[[0.; 6]; 6]; 4], [[[0.; 6]; 6]; 4], [[[0.; 6]; 6]; 6]); let mut soft: Vec<Soft> = marks.iter().map(|_| Soft::default()).collect(); r.legs.resize_with(marks.len(), Vec::new);
        if on[2] { self.two.apply_all(&mut r.w, &kp, &wp, 0, &mut r.out, &marks.iter().map(|x| &x.two).collect::<Vec<_>>(), &mut r.legs); for (n, b) in ub.iter().enumerate() { fp[*b] = grid(&r.out[1 + n], &wk, [1.; 2]); for (s, x) in soft.iter_mut().zip(&r.legs) { s.fp[*b] = grid(&x[1 + n], &wk, [1.; 2]); } }
            self.one.apply_all(&mut r.w, &kq, &wq, 0, &mut r.out, &marks.iter().map(|x| &x.one).collect::<Vec<_>>(), &mut r.legs); for (n, a) in ua.iter().enumerate() { fq[*a] = grid(&r.out[1 + n], &wk, [1.; 2]); for (s, x) in soft.iter_mut().zip(&r.legs) { s.fq[*a] = grid(&x[1 + n], &wk, [1.; 2]); } }
            for a in ua { sp[*a] = grid(&tp[*a], &wp, [1.; 2]); } for b in ub { sq[*b] = grid(&tq[*b], &wq, [1.; 2]); } }
        // first order in the h^3 shift: [shift] - vertices with one leg on a line and their matrices between modes
        let moved = &r.more[r.more.len() - marks.len()..]; for (s, all) in soft.iter_mut().zip(moved) { for (a, x) in ua.iter().zip(&all[1..]) { s.tp[*a] = on_line(x, &kp, gp); s.sp[*a] = grid(&s.tp[*a], &wp, [1.; 2]); } for (b, x) in ub.iter().zip(&all[1 + ua.len()..]) { s.tq[*b] = on_line(x, &kq, gq); s.sq[*b] = grid(&s.tq[*b], &wq, [1.; 2]); } }
        let far = dot(l, l) > 1.;
        let close = |v: &[[f64; 6]; 6]| -> [M4; 6] { let mut t = [[0.; 16]; 6]; for i in 0..6 { for j in 0..6 { let x = v[i][j] * gk[(j == 5) as usize]; for (t, w) in t[i].iter_mut().zip(&wk[j]) { *t += x * w; } } } t };
        for (n, (a, b)) in self.list.iter().enumerate() { let (a, b) = (*a, *b); let (ha, hb) = (&self.out[a], &self.m[b]); let (w, four) = (w.of(b, false), w.of(b, true)); if w == 0. { continue; }
            let mut tt = [[0.; 16]; 6]; if on[2] { let v4 = grid(&r.all[pairs + n], &wk, [1.; 2]); for i in 0..6 { for j in 0..6 { let mut x = -v4[i][j]; for m in 0..6 { x += sp[a][i][m] * fp[b][m][j] + sq[b][i][m] * fq[a][m][j]; } let x = x * gk[(j == 5) as usize]; for (t, w) in tt[i].iter_mut().zip(&wk[j]) { *t += x * w; } } } }
            if !marks.is_empty() && four != 0. { let mut put = |o: &mut Heaps, k: usize, v: &[[f64; 6]; 6]| { let t = close(v); for i in 0..6 { run(o, 3, (k, a, b), 0.5 * four * gi(i), &[&t[i], &m[i]]); } };
                let v = grid(&r.all[pairs + n], &wk, [-1.; 2]); put(o, 2, &v); if far { put(o, 3, &v); } let mut s = v; for i in 0..5 { for j in 0..5 { s[i][j] = 0.; } } put(o, 4, &s);
                for (k, s) in soft.iter().enumerate() { put(o, AT4 + k, &grid(&moved[k][pairs + n], &wk, [-1.; 2])); let mut v = [[0.; 6]; 6]; for i in 0..6 { for j in 0..6 { for m in 0..6 { v[i][j] += s.sp[a][i][m] * fp[b][m][j] + sp[a][i][m] * s.fp[b][m][j] + s.sq[b][i][m] * fq[a][m][j] + sq[b][i][m] * s.fq[a][m][j]; } } } put(o, AT3[1] + k, &v); }
                for (n, (i, j)) in TWINS.into_iter().enumerate() { let mut v = [[0.; 6]; 6]; for (x, y) in [(&soft[i], &soft[j]), (&soft[j], &soft[i])].into_iter().take(1 + (i != j) as usize) { for i in 0..6 { for j in 0..6 { for m in 0..6 { v[i][j] += x.sp[a][i][m] * y.fp[b][m][j] + x.sq[b][i][m] * y.fq[a][m][j]; } } } } put(o, AT33 + n, &v); }
                for (k, s) in soft.iter().enumerate() { for i in 0..6 { let c = -0.5 * four * gi(i); run(o, 1, (AT3[0] + k, a, b), c, &[&s.tp[a][i], &m[i], hb]); run(o, 2, (AT3[0] + k, a, b), c, &[&s.tq[b][i], &m[i], ha]); } } }
            for i in 0..6 { let c = 0.5 * w * gi(i); let end = &m[i]; if on[0] { run(o, 0, (0, a, b), c, &[end, end, ha, hb]); } if on[1] { run(o, 1, (0, a, b), -c, &[&tp[a][i], end, hb]); run(o, 2, (0, a, b), -c, &[&tq[b][i], end, ha]); } if on[2] { run(o, 3, (1, a, b), c, &[&tt[i], end]); } } }
        for (n, r) in runs.iter_mut().enumerate() { r.flush(&line[n], ks[n], o); }
    }
}
/// h^3 vertices with a unit shift at one loop point: on the field line and between modes.
#[derive(Default)]
struct Soft { tp: [[M4; 6]; 4], tq: [[M4; 6]; 6], sp: [[[f64; 6]; 6]; 4], sq: [[[f64; 6]; 6]; 6], fp: [[[f64; 6]; 6]; 6], fq: [[[f64; 6]; 6]; 4] }
/// Field chains with the same momenta: collected by four, then computed together.
#[derive(Clone, Copy)]
struct Batch { n: usize, legs: [[M4; 4]; 4], to: [((usize, usize, usize), f64); 4] }
impl Default for Batch { fn default() -> Batch { Batch { n: 0, legs: [[[0.; 16]; 4]; 4], to: [((0, 0, 0), 0.); 4] } } }
impl Batch {
    fn push(&mut self, line: &Props, ks: &[V4], l: &[&M4], to: ((usize, usize, usize), f64), o: &mut Heaps) { for (x, l) in self.legs[self.n].iter_mut().zip(l) { *x = **l; } self.to[self.n] = to; self.n += 1; if self.n == 4 { self.flush(line, ks, o); } }
    fn flush(&mut self, line: &Props, ks: &[V4], o: &mut Heaps) { if self.n == 0 { return; } let m: [Mat4; 4] = std::array::from_fn(|i| if i < ks.len() { pack(std::array::from_fn(|c| &self.legs[c.min(self.n - 1)][i])) } else { [W::all(0.); 16] }); let m = [&m[0], &m[1], &m[2], &m[3]]; let x = bare_wide(line, ks, &m[..ks.len()]).map(|x| x.get()); for (c, ((h, a, b), w)) in self.to[..self.n].iter().enumerate() { o[*h][*a][*b].put(*w, &Amp::from(&std::array::from_fn::<f64, { Amp::N }, _>(|i| x[i][c]))); } self.n = 0; }
}
/// Working memory of a thread.
pub struct Room { w: Work, out: Vec<[M4; 6]>, all: Vec<[M4; 6]>, /** the same for vertices with other functions: all legs and one */ more: Vec<Vec<[M4; 6]>>, legs: Vec<Vec<[M4; 6]>> }
impl Default for Room { fn default() -> Self { Room { w: Work::new(), out: vec![], all: vec![], more: vec![], legs: vec![] } } }
/// Pseudorandom number from 0 to 1 by index: the lattice shifts of the nodes and series are independent.
fn noise(i: usize) -> f64 { let mut x = (i as u64).wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15); x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9); x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB); ((x ^ (x >> 31)) >> 11) as f64 / (1u64 << 53) as f64 }
/// Lattice multiplier: its powers by axes. With 64 and 128 points per centre the noise with 21 is 1.1-3 times smaller than with 19, for other numbers they are equal. The number of points is a power of two: modulo 12, 24, 40 the axes coincide.
fn step(m: usize) -> [usize; 4] { let a = if m == 64 || m == 128 { 21 } else { 19 }; [1, a, a * a, a * a * a] }
/// Distance of a loop point to its centre: density in d^4 - a mixture of (1 + r^2)^-3 and a layer where the scalar line is large. Table of the inverse distribution function, between nodes linear in r^4.
pub struct Shell { r4: Vec<f64>, cdf: Vec<f64>, rho: Vec<f64> }
impl Shell {
    const TOP: f64 = 4e3;
    /// f - how large the line is at z = r^2; share - share of the layer.
    pub fn new(f: &dyn Fn(f64) -> f64, share: f64) -> Shell {
        // nodes: fine up to r = 3, geometric further
        let mut r: Vec<f64> = (0..=600).map(|i| 0.005 * i as f64).collect(); while *r.last().unwrap() < Self::TOP { let x = r.last().unwrap() * 1.01; r.push(x); } let vol = 0.5 * PI * PI; let r4: Vec<f64> = r.iter().map(|r| r.powi(4)).collect(); let n = r.len() - 1;
        let part = |f: &dyn Fn(f64) -> f64| -> Vec<f64> { let w: Vec<f64> = (0..n).map(|i| f(0.5 * (r[i] + r[i + 1])) * vol * (r4[i + 1] - r4[i])).collect(); let s: f64 = w.iter().sum(); w.iter().map(|w| w / s).collect() };
        let (a, b) = (part(&|r| (1. + r * r).powi(-3)), part(&|r| f(r * r).abs() * (1. + r * r).powi(-3))); let p: Vec<f64> = a.iter().zip(&b).map(|(a, b)| (1. - share) * a + share * b).collect(); let mut cdf = vec![0.]; for p in &p { cdf.push(cdf.last().unwrap() + p); } let rho = (0..n).map(|i| p[i] / (vol * (r4[i + 1] - r4[i]))).collect(); Shell { r4, cdf, rho }
    }
    fn radius(&self, u: f64) -> f64 { let u = u * self.cdf.last().unwrap(); let i = self.cdf.partition_point(|c| *c <= u).clamp(1, self.rho.len()) - 1; (self.r4[i] + (u - self.cdf[i]) / (self.cdf[i + 1] - self.cdf[i]) * (self.r4[i + 1] - self.r4[i])).sqrt().sqrt() }
    fn density(&self, z: f64) -> f64 { let x = z * z; let i = self.r4.partition_point(|r| *r <= x); if i == 0 || i > self.rho.len() { 0. } else { self.rho[i - 1] } }
}
/// Lattice point near one of the centres cs and weight d^4 l / (2 pi)^4 with density - the average over all centres. The second point is the reflection of the first in the centre; flip - both are reflected across axis 3: q nodes with reversed q_3 need such points, then as p -> 0 the noise of ψ at s = 0, which is divided by p, cancels.
fn spot(j: usize, n: usize, lot: usize, flip: bool, sh: &Shell, cs: &[V4]) -> [(V4, f64); 2] {
    let frac = |x: f64| x - x.floor(); let m = n.div_ceil(cs.len()); assert!(m.is_power_of_two() && m >= 16, "lattice: points per centre must be a power of two, at least 16"); let step = step(m); let (c, j) = (j % cs.len(), j / cs.len()); let u: V4 = std::array::from_fn(|d| frac((j * step[d] % m) as f64 / m as f64 + noise(4 * (lot * cs.len() + c) + d)));
    let tent = |x: f64| 1. - (2. * x - 1.).abs(); let (a, b) = (tent(u[0]).clamp(1e-9, 1. - 1e-7), tent(u[1])); let r = sh.radius(a); let (x, y) = (b.sqrt(), (1. - b).sqrt()); let (f, h) = (2. * PI * u[2], 2. * PI * u[3]); let v = [r * x * f.cos(), r * x * f.sin(), r * y * h.cos(), r * y * h.sin() * if flip { -1. } else { 1. }];
    [1., -1.].map(|s| { let l: V4 = std::array::from_fn(|i| cs[c][i] + s * v[i]); let rho = cs.iter().map(|c| { let d: V4 = std::array::from_fn(|i| l[i] - c[i]); sh.density(dot(&d, &d)) }).sum::<f64>() / cs.len() as f64; (l, 1. / (16. * PI.powi(4) * rho)) })
}
/// Fraction to which the momenta of the subtracted L(0, 0) are compressed.
const LOW: f64 = 1e-3;
/// Nodes x and weights of the integral along the ray: Gauss on (0, 1) for g(x) / x.
const RAY: [(f64, f64); 2] = [(0.211_324_865_405_187_13, 0.5), (0.788_675_134_594_812_9, 0.5)];
/// Correction v(p, q) by series with numbers lots, parts Heaps; flip - loop points reflected (spot); phi and ψ at s = 0 are linear in momenta, the linear part is subtracted from them. At ray nodes there are four times fewer points, but not fewer than 256: their contribution is a share e + eta_h, and thinning starts at 256. loud - compute only noisy pairs.
pub fn pairs(g: &Grav, act: (&exact::Act, &spin::Act), p: f64, q: &V4, (n, lots): (usize, std::ops::Range<usize>), flip: bool, on: [bool; 3], loud: bool, nt: usize) -> Vec<Heaps> {
    let eta = g.p.own.as_ref().unwrap().eta; lots.map(|lot| { let mut o = Heaps::default(); for (i, (x, c, n)) in std::iter::once((1., [1.; 3], n)).chain(RAY.iter().map(|(x, w)| (*x, g.e.map(|e| -(e + eta) * w * x.powf(e - 1.)), n.div_ceil(4).max(256).min(n)))).enumerate() { let d = gap_at(g, act, p, q, x, (n, 3 * lot + i), flip, on, loud, nt); for (o, d) in o.iter_mut().zip(&d) { for (o, d) in o.iter_mut().flatten().zip(d.iter().flatten()) { o.put(1., &d.scaled(c)); } } } o }).collect()
}
/// g(x) = L(x p, x q) - L(0, 0), one series; phi and ψ at s = 0 are divided by x. Which mode pairs at which point - Weight::at.
#[allow(clippy::too_many_arguments)]
fn gap_at(g: &Grav, act: (&exact::Act, &spin::Act), p: f64, q: &V4, x: f64, (n, lot): (usize, usize), flip: bool, on: [bool; 3], only: bool, nt: usize) -> Heaps {
    let cs = { let (p, q) = ([0., 0., 0., x * p], q.map(|q| x * q)); [[0.; 4], p, q, plus(&p, &q)] }; gap_over(g, act, p, q, x, n, &|j| spot(j, n, lot, flip, &g.shell, &cs), on, only, nt)
}
/// The same for the given n pairs of loop points with weights.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn gap_over(g: &Grav, act: (&exact::Act, &spin::Act), p: f64, q: &V4, x: f64, n: usize, spots: &(dyn Fn(usize) -> [(V4, f64); 2] + Sync), on: [bool; 3], only: bool, nt: usize) -> Heaps {
    let (every, mut loud): (Vec<_>, Vec<_>) = (PAIRS.iter().map(|x| (x.0, x.1)).collect(), PAIRS.iter().map(|x| (x.0, x.1)).filter(|x| Weight::loud(x.1)).collect()); let side = |x: f64, list: &Vec<(usize, usize)>| { let q = q.map(|q| x * q); Side::of(g, (outer(), [0., 0., 0., x * p]), (modes(&q), q), list.clone()) }; if n < 64 * 4 && !only { loud.clear(); } let pick = |x: f64| [side(x, &every), side(x, &loud)]; let full = pick(x); let table = g.zero.as_ref().filter(|_| on == [true; 3]); let low = if table.is_none() { Some(pick(LOW * x)) } else { None }; const PART: usize = 16;
    let parts = loops::quick::spread(n.div_ceil(PART), nt, |i| { let (mut a, mut b) = (Heaps::default(), Heaps::default()); let mut r = Room::default(); for j in PART * i..(PART * (i + 1)).min(n) { let c = if only { Weight { w: 1., part: 0., rest: 0. } } else { Weight::at(j, n) }; let few = (c.rest == 0.) as usize; for (l, w) in spots(j) { let w = Weight { w: 0.5 * w / n as f64, ..c }; let full = &full[few]; full.at(g, act, &l, w, on, &mut r, &mut a); match (table, &low) { (Some(t), _) => t.add(&zero::Slow { out: &full.out, m: &full.m, p: [0., 0., 0., p], q: *q, list: &full.list }, &l, w, &mut b), (_, Some(low)) => low[few].at(g, act, &l, w, on, &mut r, &mut b), _ => unreachable!() } } } (a, b) });
        let mut o = Heaps::default(); for (a, b) in &parts { for ((a, b), o) in a.iter().zip(b).zip(&mut o) { for i in 0..4 { for j in 0..6 { for (s, a, k) in [(1., &a[i][j], x), (-1., &b[i][j], if table.is_some() { 1. } else { LOW * x })] { let mut a = *a; a.phi = a.phi.map(|v| v / k); a.psi = a.psi.map(|q| q.map(|v| v / k)); o[i][j].put(s, &a); } } } } } o
}
#[cfg(test)]
mod tests;
