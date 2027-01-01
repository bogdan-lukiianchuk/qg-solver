//! Vertices h(p) h(-p) with phi ψ-bar ψ, ψ-bar d-slash ψ and (d phi)^2 from gravitons on a flat background in the scheme of rs/fluct: g = e^h, tr h = 0, the regulators do not depend on h. Forward scattering: field momentum s -> 0, order s^0, s and s^2, average over its direction.
//! In the field of external h: δM = M int G_ij V_i S^2 V_j, δZ = ½ int G_ij V_ij - int G_ij V_i S V_j; the legs stand in the field vertices, on its line and on the graviton line. The graviton vertices are fluct::geom::Parts with C and D.
pub mod bundle;
pub mod exact;
pub mod finite;
pub mod kernel;
pub mod ray;
pub mod wide;
pub mod single;
pub mod spin;
pub mod whole;
pub mod zero;
use crate::{flow::G, point::Point, square::{bose, fermi, still, D}};
use fluct::{cubes::{Cubes, Soft}, geom::{modes, Parts, ODD, WAVES}, hh::{diffs, dn}};
use std::f64::consts::PI;
type V4 = [f64; 4]; type M4 = [f64; 16];
/// Quaternions: gamma v between chiralities is q(v) and its conjugate.
type Q = [f64; 4];
fn qm(a: &Q, b: &Q) -> Q { [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]] }
fn conj(a: &Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
/// Odd and even products of gamma matrices: two blocks.
type Two = [Q; 2];
fn slash(v: &V4) -> Two { [*v, conj(v)] }
fn odd(a: &Two, b: &Two) -> Two { [qm(&a[0], &b[1]), qm(&a[1], &b[0])] }
const NIL: Two = [[0.; 4]; 2];
fn more(o: &mut Two, x: &Two, c: f64) { for b in 0..2 { for i in 0..4 { o[b][i] += c * x[b][i]; } } }
/// The quantities of a pair of modes are linear in the vertex v of each of them, so everything else is contracted into a vector once: inner(v, such a vector).
#[inline(always)] fn inner(a: &Two, b: &Two) -> f64 { let s: Q = std::array::from_fn(|i| a[0][i] * b[0][i] + a[1][i] * b[1][i]); (s[0] + s[1]) + (s[2] + s[3]) }
/// along(turn(v, e), w) = inner(v, against(e, w)).
fn against(e: &Two, w: &V4) -> Two { [qm(w, &conj(&e[1])), qm(&conj(w), &conj(&e[0]))].map(|q| q.map(|x| 0.5 * x)) }
/// Half-sum of the real parts of v[0] e[1] and v[1] e[0] = inner(v, facing(e)); at v = slash(h n) and w = n the sum along(turn(v, e), w) over the axes n is the same with the real part of e multiplied by the trace of h.
fn facing(e: &Two) -> Two { [conj(&e[1]), conj(&e[0])].map(|q| q.map(|x| 0.5 * x)) }
/// Sum m_ab e_a conj(e_b) and the same with conj(e_a) e_b; e_a are the quaternion units.
fn weave(m: &M4) -> Two { let t = trace(m); let (u, v): (V4, V4) = ([0., m[4] - m[1], m[8] - m[2], m[12] - m[3]], [0., m[11] - m[14], m[13] - m[7], m[6] - m[9]]); [std::array::from_fn(|i| if i == 0 { t } else { u[i] - v[i] }), std::array::from_fn(|i| if i == 0 { t } else { -u[i] - v[i] })] }
/// Odd times even.
fn turn(a: &Two, e: &Two) -> Two { [qm(&a[0], &e[1]), qm(&a[1], &e[0])] }
use gamma2::geo::mm;
const ID: M4 = [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1.];
pub type Leg<'a> = (&'a M4, V4);
/// Sums of products of legs over permutations for all subsets: powers e^{c h} at any c differ by a factor.
struct Powers { p: [M4; 16] }
impl Powers {
    fn new(l: &[Leg]) -> Powers { let mut p = [ID; 16]; for m in 1usize..1 << l.len() { let i = m.trailing_zeros() as usize; if m == 1 << i { p[m] = *l[i].0; continue; } let mut o = [0.; 16]; for (i, l) in l.iter().enumerate() { if m >> i & 1 == 1 { let x = mm(&p[m ^ 1 << i], l.0); for k in 0..16 { o[k] += x[k]; } } } p[m] = o; } Powers { p } }
    /// Coefficient of the product of legs mask in e^{c h}: sum over permutations / n!.
    fn at(&self, mask: usize, c: f64) -> M4 { let f = Powers::factor(mask.count_ones() as usize, c); self.p[mask].map(|x| x * f) }
    fn factor(n: usize, c: f64) -> f64 { c.powi(n as i32) / [1., 1., 2., 6., 24.][n] }
}
fn power(l: &[Leg], mask: usize, c: f64) -> M4 { Powers::new(l).at(mask, c) }
/// Triple of indices without m; gamma^{ijn} is proportional to gamma_m gamma_5, that is, only the component m is nonzero.
const CYCLE: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];
/// Vertex ψ(k) -> ψ(k + momenta of the legs) without the factor i: ½ E^{ab} gamma_a (k + k')_b + ¼ E_a^m E_b^n d_m e_{nc} gamma^{abc}, E = e^{-h/2}, e = e^{h/2}.
pub fn vertex(l: &[Leg], k: &V4) -> Two { vertex_by(&Powers::new(l), l, k) }
/// gamma^{ijn} at the triples CYCLE is the unit m with these signs in the two blocks: for the slash of the same vector the signs in the blocks are opposite, so it does not enter along.
const AXIAL: [[f64; 4]; 2] = [[1., -1., 1., -1.], [-1., -1., 1., -1.]];
/// The legs are symmetric.
fn vertex_by(p: &Powers, l: &[Leg], k: &V4) -> Two {
    let n = l.len(); let all = (1usize << n) - 1; let mut sum = [[0.; 4]; 16]; for m in 1..=all { let j = m.trailing_zeros() as usize; let (x, y) = (sum[m & (m - 1)], &l[j].1); sum[m] = std::array::from_fn(|i| x[i] + y[i]); } let t = &sum[all]; let (e, f) = (&p.p[all], Powers::factor(n, -0.5)); let mut o = slash(&std::array::from_fn(|a| f * (0..4).map(|b| e[4 * a + b] * (k[b] + 0.5 * t[b])).sum::<f64>()));
    if n < 2 { return o; } let mut axial = [0.; 4]; let mut put = |v: &V4, x: &M4, y: &M4, f: f64| { let w = mm(x, y); for (m, c) in CYCLE.iter().enumerate() { let [i, j, n] = *c; axial[m] += f * (v[i] * (w[4 * j + n] - w[4 * n + j]) + v[j] * (w[4 * n + i] - w[4 * i + n]) + v[n] * (w[4 * i + j] - w[4 * j + i])); } };
    // with two legs the terms (1, 2) and (2, 1) are transposes
    if n == 2 { put(&std::array::from_fn(|i| sum[1][i] - sum[2][i]), &p.p[2], &p.p[1], -0.25); } else {
        // e^{-h/2} e^{h/2} without legs in the first factor is symmetric and gives nothing
        for a in 1..all { let (d, rest) = (&sum[a], all ^ a); let c = Powers::factor(a.count_ones() as usize, 0.5); let mut s = rest; while s != 0 { s = (s - 1) & rest; let (x, y) = (&p.p[s], rest ^ s); let c = c * Powers::factor(s.count_ones() as usize, -0.5) * Powers::factor(y.count_ones() as usize, -0.5); put(&if s == 0 { *d } else { on(x, d) }, &p.p[y], &p.p[a], c); } } }
    for b in 0..2 { for m in 0..4 { o[b][m] += 0.25 * axial[m] * AXIAL[b][m]; } } o
}
/// Momentum in the plane of axes 2 and 3.
fn dir(q: &V4) -> ([f64; 2], f64) { let z = q[2] * q[2] + q[3] * q[3]; let s = z.sqrt().max(1e-300); ([q[2] / s, q[3] / s], z) }
fn add(a: &V4, b: f64) -> V4 { [a[0], a[1], a[2], a[3] + b] }
/// Rate of the graviton line: Cut is the regulator only, (4 - eta_h) R - 2 z R'; Full is the whole line in the field of external h, (4 - eta_h)(kappa + R) - |q| d(kappa + R)/d|q| together with the vertices h^3 and h^4 (docs/formulas.md).
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Rate { Cut, Full }
/// Which arrangements of legs to take: All is all; Once is without those where both legs are on the graviton line; Line is only those. For a contribution: All with Cut, Once with Full (Legs::of). Closed by a tadpole, they give the graviton self-energy inside the exchange, and with Full it is already in the line rate.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Legs { All, Once, Line }
impl Legs { pub fn of(rate: Rate) -> Legs { if rate == Rate::Full { Legs::Once } else { Legs::All } } }
/// The last node of C and D for fluct solutions; for engine points further on they are constant. For solutions the continuation is Own::past, and on the section EDGE there is a smooth transition to it, as in rs/inner: at the very edge the slope breaks, and the differences in V_3 would give a false contribution from the layer |q| about 18 at any p.
const LAST: f64 = 323.9;
const EDGE: [f64; 2] = [0.64 * 324., 0.8 * 324.];
fn jets(p: &Point, z: f64) -> [[f64; 5]; 2] {
    let near = || p.cd(z.min(LAST)).map(|j| if z > LAST { [j[0], 0., 0., 0., 0.] } else { [j[0], j[1], j[2], j[3], j[4]] }); let Some(o) = &p.own else { return near() }; if z <= EDGE[0] { return near(); } let far = o.past(z); if z >= EDGE[1] { return far; }
    // the weight 35 t^4 - 84 t^5 + 70 t^6 - 20 t^7 as a Taylor series
    let h = EDGE[1] - EDGE[0]; let t = (z - EDGE[0]) / h; let w: [f64; 5] = std::array::from_fn(|k| [(4, 35.), (5, -84.), (6, 70.), (7, -20.)].iter().map(|(n, c)| c * (0..k).map(|i| (n - i) as f64 / (i + 1) as f64).product::<f64>() * t.powi((n - k) as i32)).sum::<f64>() / h.powi(k as i32));
    let near = near(); std::array::from_fn(|m| std::array::from_fn(|i| near[m][i] + (0..=i).map(|j| w[j] * (far[m][i - j] - near[m][i - j])).sum::<f64>()))
}
/// Differences of C and D for the vertices and for their rate k d_k at the same momenta: (4 - eta_h) V - (sum q d_q) V. The vertex is linear in w, C and D, so the rate is the vertex itself at (2 - eta_h) w, -eta_h C - 2 z C' and likewise D. With Cut there is no rate.
#[derive(Clone)]
struct Held { w: [f64; 2], d: [Vec<f64>; 2], /** curvature cubes and eta_h */ cubes: Option<(Cubes, f64)> }
impl Held {
    fn new(p: &Point, rate: Rate, z: &[f64], list: &[Vec<usize>]) -> Held {
        let cubes = p.own.as_ref().and_then(|o| Some((o.cubes?, o.eta))); let mut v = vec![]; if rate == Rate::Cut { diffs(&|z: f64| jets(p, z).map(|j| [j[0], j[1], j[2], j[3]]), z, list, &mut v); return Held { w: [p.w, 0.], d: [v, vec![]], cubes }; }
        // for close momenta the difference takes the functions at 5 or 25 more points, so the vertex and its rate are computed together: [C, D, their rates]
        let e = p.own.as_ref().map_or(0., |o| o.eta); diffs(&|z: f64| { let [c, d] = jets(p, z); let now = |j: &[f64; 5]| [j[0], j[1], j[2], j[3]]; let pace = |j: &[f64; 5]| std::array::from_fn(|k| -e * j[k] - 2. * (k as f64 * j[k] + z * (k + 1) as f64 * j[k + 1])); [now(&c), now(&d), pace(&c), pace(&d)] }, z, list, &mut v);
        let pick = |i: usize| v.chunks(4).flat_map(|v| [v[i], v[i + 1]]).collect(); Held { w: [p.w, (2. - e) * p.w], d: [pick(0), pick(2)], cubes }
    }
    /// For all states; n = 0 is the vertex with three h, 1 with four. States that differ only in the additions lift take the same differences: a constant added to C and D changes only the values of the functions, in the differences it cancels.
    fn list(ps: &[Point], rate: Rate, z: &[f64], list: &[Vec<usize>], n: usize) -> Vec<Held> {
        let mut own: Vec<Option<Held>> = vec![]; ps.iter().enumerate().map(|(i, p)| { let twin = (0..i).find(|j| own[*j].is_some() && ps[*j].w == p.w && matches!((&ps[*j].own, &p.own), (Some(a), Some(b)) if std::sync::Arc::ptr_eq(a, b))); own.push(None); let lifted = ps.iter().any(|p| p.lift[n] != [0.; 3]); let mut h = match twin { Some(j) => own[j].clone().unwrap(), None => { let h = Held::new(p, rate, z, list); if lifted { own[i] = Some(h.clone()); } h } };
            let [w, c, d] = p.lift[n]; if [w, c, d] != [0.; 3] { let e = p.own.as_ref().map_or(0., |o| o.eta); h.w[0] += w; if rate == Rate::Full { h.w[1] += (2. - e) * w; } for (v, k) in h.d.iter_mut().zip([1., -e]) { for (x, l) in v.chunks_mut(2).zip(list) { if l.len() == 1 { x[0] += k * c; x[1] += k * d; } } } } h }).collect()
    }
    fn at(&self, a: &[f64]) -> D { D(dn(a, self.w[0], 0., &self.d[0]), if self.d[1].is_empty() { 0. } else { dn(a, self.w[1], 0., &self.d[1]) }) }
    /// Add the vertices of the cubes: v are they themselves and their derivative in the smearing width for each set of modes.
    fn put(&self, v: &[[f64; 2]], o: &mut [D]) { let Some((_, eta)) = self.cubes else { return }; for (o, v) in o.iter_mut().zip(v) { *o = *o + D(v[0], if self.d[1].is_empty() { 0. } else { Cubes::rate(v, eta) }); } }
}
/// Addition of the cubes for the states where they are present; vertices with the same cubes are computed once. o is [set of modes][state].
fn cubed(d: &[Held], o: &mut [Vec<D>], f: &dyn Fn(&Cubes) -> Vec<[f64; 2]>) { let mut last: Option<(Cubes, Vec<[f64; 2]>)> = None; for (s, d) in d.iter().enumerate() { let Some((q, _)) = d.cubes else { continue }; if last.as_ref().map_or(true, |l| l.0 != q) { last = Some((q, f(&q))); } let mut row: Vec<D> = o.iter().map(|o| o[s]).collect(); d.put(&last.as_ref().unwrap().1, &mut row); for (o, x) in o.iter_mut().zip(row) { o[s] = x; } } }
/// G_T and G_S with rate. With Full, d-tilde G = -(4 - eta_h) G - 2 z G'.
pub fn line(p: &Point, z: f64, rate: Rate) -> [D; 2] {
    if rate == Rate::Cut && z < EDGE[0] { return still(p, z, None); } let o = p.own.as_ref().expect("full rate only for the fluct propagator"); let [c, d] = jets(p, z);
    [(o.wt, 1., d, o.cut[0], 1.), (-0.5 * o.ws, -1.5, c, o.cut[1], o.span)].map(|(w, k, f, cut, b)| { let u = z / b; let r = (-u * u).exp(); let a = 0.5 * (o.m + w * z + k * f[0] * z * z + cut * r); let a1 = 0.5 * (w + k * (2. * z * f[0] + z * z * f[1]) - 2. * u / b * cut * r); let v = match rate { Rate::Cut => 0.5 * cut * r * (4. - o.eta + 4. * u * u), Rate::Full => (4. - o.eta) * a - 2. * z * a1 }; D(1. / a, -v / (a * a)) })
}
/// Coefficients of the graviton vertices, common to all states.
pub struct Verts { one: Parts, two: Parts }
impl Verts { pub fn new() -> Verts { Verts { one: Parts::one(0.), two: Parts::two(0.) } } }
impl Default for Verts { fn default() -> Self { Self::new() } }
/// d^3 Gamma / dh^3 for all states: external leg (h, e), input q with mode i, output q + e with mode o, pairs [i, o].
pub fn three(v: &Verts, ps: &[Point], rate: Rate, h: &M4, e: f64, q: &V4, pairs: &[[&M4; 2]]) -> Vec<Vec<D>> { three_by(v, &three_held(v, ps, rate, e, q), h, e, q, pairs) }
fn three_held(v: &Verts, ps: &[Point], rate: Rate, e: f64, q: &V4) -> Vec<Held> { Held::list(ps, rate, &[e * e, dir(q).1, dir(&add(q, e)).1], &v.one.list, 0) }
fn three_by(v: &Verts, d: &[Held], h: &M4, e: f64, q: &V4, pairs: &[[&M4; 2]]) -> Vec<Vec<D>> { let out = add(q, e); let n = v.one.len(); let mut a = vec![0.; n * pairs.len()]; v.one.many(&[[0., 0., 0., e], [0.; 4], out.map(|x| -x), *q], &pairs.iter().map(|[i, o]| [h, &[0.; 16], *o, *i]).collect::<Vec<_>>(), &mut a, 1.); let mut o: Vec<Vec<D>> = a.chunks(n).map(|a| d.iter().map(|d| d.at(a)).collect()).collect();
    cubed(d, &mut o, &|c| { let ext = c.wave(h, &[0., 0., 0., e]).soft; let mut seen: Vec<(*const M4, bool, Soft)> = vec![]; let mut leg = |m: &M4, to: bool| { let at = m as *const M4; if let Some(x) = seen.iter().find(|x| x.0 == at && x.1 == to) { return x.2; } let w = c.wave(m, if to { &out } else { q }).soft; seen.push((at, to, w)); w }; pairs.iter().map(|[i, o]| c.form(&ext, &leg(o, true), &leg(i, false))).collect() }); o }
/// d^4 Gamma / dh^4 with external (h, e), (h, -e) and internal mode m with q at both ends.
pub fn four(v: &Verts, ps: &[Point], rate: Rate, h: &M4, e: f64, q: &V4, m: &[M4]) -> Vec<Vec<D>> { four_by(v, &four_held(v, ps, rate, e, q), h, e, q, m) }
fn four_held(v: &Verts, ps: &[Point], rate: Rate, e: f64, q: &V4) -> Vec<Held> { Held::list(ps, rate, &[e * e, dir(q).1, 0., dir(&add(q, -e)).1, dir(&add(q, e)).1], &v.two.list, 1) }
fn four_by(v: &Verts, d: &[Held], h: &M4, e: f64, q: &V4, m: &[M4]) -> Vec<Vec<D>> { let p = [0., 0., 0., e]; let n = v.two.len(); let mut a = vec![0.; n * m.len()]; v.two.many(&[p, p.map(|x| -x), q.map(|x| -x), *q], &m.iter().map(|m| [h, h, m, m]).collect::<Vec<_>>(), &mut a, 1.); let mut o: Vec<Vec<D>> = a.chunks(n).map(|a| d.iter().map(|d| d.at(a)).collect()).collect();
    cubed(d, &mut o, &|c| { let (x, y) = (c.wave(h, &p), c.wave(h, &p.map(|x| -x))); let two = c.pair(&x, &y); m.iter().map(|m| { let (i, j) = (c.wave(m, q), c.wave(m, &q.map(|x| -x))); c.twice(&x, &i, &j, &two) }).collect() }); o }
/// Corrected vertices inside loops are a rough estimate of whether their influence on the sources themselves is large; valid at z up to 1, beyond that the factor for spin 2 changes sign. Omitted: for spin 2 and the scalar with one h, order s (b instead of a), vertices c, Y and zeta inside loops, for Yukawa hh, vertices with three h. one is the relative correction of the vertex with one h(q), scalar mode, field with zero momentum: [ψ, phi]; two are the vertices with two h, relative to the tree one: [spin 2, scalar][ψ, phi].
#[derive(Clone, Copy, Debug, Default)]
pub struct Ends { pub one: [f64; 2], pub two: [[f64; 2]; 2] }
/// Table Ends in u = z / (z + Z0) for each state, between nodes along a straight line.
pub struct Dress(Vec<Vec<Ends>>);
impl Dress {
    const N: usize = 400;
    /// For how many states: distinct gravity states in order, the eta sets of one state share one.
    pub fn states(&self) -> usize { self.0.len() }
    /// f is the values at the given z, top is the upper z (beyond it, the value at it).
    pub fn new(states: usize, top: f64, f: &dyn Fn(usize, f64) -> Ends) -> Dress { Dress((0..states).map(|s| (0..=Self::N).map(|i| { let u = i as f64 / Self::N as f64 * top / (top + Z0); f(s, Z0 * u / (1. - u)) }).chain([f(s, top), Ends { one: [top; 2], two: [[0.; 2]; 2] }]).collect()).collect()) }
    fn at(&self, s: usize, z: f64) -> Ends { let t = &self.0[s]; let top = t[Self::N + 2].one[0]; let x = (z / (z + Z0) * (top + Z0) / top * Self::N as f64).min(Self::N as f64); let i = (x as usize).min(Self::N - 1); let x = x - i as f64; let mix = |a: f64, b: f64| a + x * (b - a); let (a, b) = (&t[i], &t[i + 1]); Ends { one: std::array::from_fn(|k| mix(a.one[k], b.one[k])), two: std::array::from_fn(|i| std::array::from_fn(|k| mix(a.two[i][k], b.two[i][k]))) } }
}
/// Kind of the field vertex at the end of the graviton line. Without an external leg: T0, S0 are spin 2 and scalar; order s for the field with s -> 0 separately: Along, Across are the scalar along q and across, Shear is spin 2; Mass is the Yukawa coupling with one h (it is absent in the tree). T1, S1 have one more external leg, T2, S2 have two.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum End { T0, S0, Along, Across, Shear, Mass, T1, S1, T2, S2, /** Yukawa with two h, an internal one (spin 2 or scalar) and an external one, in place of the field vertex */ MassT, MassS }
/// Whole is the diagram as it is. Tail is both modes in one vertex with the external leg, Pair in the vertex without it. On the field line with momentum q + n p in first order: Zeta is the factor zeta - 1, Bend is z zeta', Yuk is Y - 1. LineMass: instead of a vertex on the field line, a Yukawa with an external leg.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Form { Whole, Tail, Pair, Zeta(i8), Bend(i8), Yuk(i8), LineMass, /** both modes in the Yukawa with two h, external legs on the graviton */ PairMass }
/// From which vertices a part of the loop is assembled: the ends of the graviton line (n of the momentum q + n p, kind) are the output and input of the field, field is n of the field momentum next to them, vertices on the field line (0 is none, 1 and 2 with one leg, 3 both legs in one), how many external legs on the graviton.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Key { pub i: (i8, End), pub j: (i8, End), pub field: [i8; 3], pub line: u8, pub grav: u8, pub form: Form }
impl Key {
    /// Different numbers for different keys: all momentum numbers from -8 to 7.
    fn code(&self) -> u64 { let (f, n) = match self.form { Form::Whole => (0, 0), Form::Tail => (1, 0), Form::Pair => (2, 0), Form::Zeta(n) => (3, n), Form::Bend(n) => (4, n), Form::Yuk(n) => (5, n), Form::LineMass => (6, 0), Form::PairMass => (7, 0) }; let m = |n: i8| { assert!((-8..8).contains(&n), "momentum number {n}"); (n + 8) as u64 }; [m(self.i.0), self.i.1 as u64, m(self.j.0), self.j.1 as u64, m(self.field[0]), m(self.field[1]), m(self.field[2]), self.line as u64, self.grav as u64, f, m(n)].iter().fold(0, |o, x| o << 4 | x) }
}
fn end_of(legs: usize, scalar: bool) -> End { match (legs, scalar) { (0, false) => End::T0, (0, true) => End::S0, (1, false) => End::T1, (1, true) => End::S1, (_, false) => End::T2, _ => End::S2 } }
/// How to split into parts: no, by vertex kinds, the same with order s, Mass and the field line corrections.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Split { No, Ends, Fine }
/// Change of the product of propagations from a correction on link n: line ψ [G, z G'] -> [dG, dG', dG' from Bend].
fn worn_line(z: f64, g: &[D; 2]) -> [D; 3] { let s = g[0] * g[0]; [s.k(-z), s.k(-1.) + (g[0] * g[1]).k(-2. * z), s.k(-1.)] }
/// Products of propagations along the field line (up to three links) for one set: they do not depend on the ends of the graviton line. Factors at: the common part ψ; the slope of each link; the Yukawa of each link; phi.
struct Runs { all: D, slope: [D; 3], mass: [D; 3], phi: D, /** correction on a link: Zeta is the same thing, Bend is at the slope of this link */ worn: [Worn3; 3] }
#[derive(Clone, Copy)]
struct Worn3 { all: D, slope: [D; 3], mass: [D; 3], phi: D, bend: D }
impl Runs {
    /// l are the lines at q - p, q, q + p (Loop::lines), at says which of them are on the links, zs are their z, c is the common factor.
    fn new(l: &[[D; 3]; 3], at: &[i32], zs: &[f64], c: f64, fine: bool) -> Runs {
        let n = at.len(); let no = D(0., 0.); let f: [[D; 3]; 3] = std::array::from_fn(|i| if i < n { l[(at[i] + 1) as usize] } else { [no; 3] }); let prod = |x: &dyn Fn(usize) -> D| (0..n).fold(D(c, 0.), |o, i| o * x(i)); let each = |x: &dyn Fn(usize) -> D| -> [D; 3] { std::array::from_fn(|i| if i < n { x(i) } else { no }) };
        let all = prod(&|i| f[i][0]); let worn = |k: usize| { let z = zs[k].max(1e-12); let [g, d, b] = worn_line(z, &[f[k][0], f[k][1]]); let own = prod(&|i| if i == k { g } else { f[i][0] });
            Worn3 { all: own, slope: each(&|m| prod(&|i| if i == k { if m == k { d } else { g } } else { f[i][(i == m) as usize] })), mass: each(&|m| (own * f[m][0]).k(if m == k { 2. } else { 1. })), phi: prod(&|i| if i == k { (f[i][2] * f[i][2]).k(-zs[k]) } else { f[i][2] }), bend: prod(&|i| if i == k { b } else { f[i][0] }) } };
        Runs { all, slope: each(&|m| prod(&|i| f[i][(i == m) as usize])), mass: each(&|m| all * f[m][0]), phi: prod(&|i| f[i][2]), worn: std::array::from_fn(|k| if fine && k < n { worn(k) } else { Worn3 { all: no, slope: [no; 3], mass: [no; 3], phi: no, bend: no } }) }
    }
}
/// Sum of products.
fn folded(a: &[D], b: &[D]) -> D { a.iter().zip(b).fold(D(0., 0.), |o, (a, b)| o + *a * *b) }
/// Factors of one state: graviton momenta q + n p and the external one.
struct Worn { at: [Ends; 3], ext: Ends }
impl Worn {
    /// End of the graviton line (spin 0 is two, 1 is scalar) at n with legs external legs in the same vertex; with three h it is not corrected, for spin 2 with one h the correction is omitted.
    fn end(&self, n: i32, legs: usize, spin: usize, k: usize) -> f64 { let e = &self.at[(n + 1) as usize]; match legs { 0 if spin == 1 => 1. + e.one[k], 1 => 1. + e.two[spin][k], _ => 1. } }
    /// Factor of the part, k = 0 is ψ and Yukawa, 1 is phi.
    fn key(&self, key: &Key, wave: usize, k: usize) -> f64 {
        let end = |(n, e): (i8, End)| match e { End::S0 | End::Along | End::Across => self.end(n as i32, 0, 1, k), End::T1 => self.end(n as i32, 1, 0, k), End::S1 => self.end(n as i32, 1, 1, k), End::Mass => 0., _ => 1. };
        match key.form { Form::Tail => 1., Form::Pair => 0.5 * (end(key.i) + end(key.j)), Form::Whole => end(key.i) * end(key.j) * self.line(&[&[][..], &[1], &[1, 1], &[2]][key.line as usize], wave, k), _ => 0. }
    }
    /// External legs on the field line: the number of vertices and how many legs in each.
    fn line(&self, legs: &[usize], spin: usize, k: usize) -> f64 { legs.iter().map(|n| if *n == 2 { 1. + self.ext.two[spin][k] } else if spin == 1 { 1. + self.ext.one[k] } else { 1. }).product() }
}
type Mat = [[D; 6]; 6]; type Vert = Vec<[[D; 6]; 6]>;
fn trace(m: &M4) -> f64 { m[0] + m[5] + m[10] + m[15] }
fn on(m: &M4, v: &V4) -> V4 { std::array::from_fn(|a| (0..4).map(|b| m[4 * a + b] * v[b]).sum()) }
fn dot(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
/// Component of the odd product along k.
fn along(o: &Two, k: &V4) -> f64 { 0.5 * (dot(&o[0], k) + dot(&conj(&o[1]), k)) }
/// One loop direction: graviton momenta q + n p, n = -1, 0, 1.
struct Loop<'a> { ps: &'a [Point], /** eta_phi, only sum is needed */ #[cfg_attr(not(test), allow(dead_code))] ep: &'a [f64], ext: M4, l: f64, q: V4, m: [[M4; 6]; 3], g: Vec<[[D; 2]; 3]>, /** V_3 from n = 0 to +1 and -1, [state][input][output] */ v3: [Vert; 2], /** V_4 at n = 0 on the diagonal */ v4: Vec<[D; 6]>, /** corrected field vertices, by states */ worn: Option<Vec<Worn>> }
impl<'a> Loop<'a> {
    fn new(v: &Verts, ps: &'a [Point], ep: &'a [f64], rate: Rate, wave: usize, l: f64, q: &V4) -> Loop<'a> { Loop::by(v, ps, ep, rate, &Loop::held(v, ps, rate, l, q), wave, l, q) }
    /// Differences of C and D at given momenta: one for all waves of the external leg; [to +p, to -p, V_4], empty parts are not computed.
    fn held(v: &Verts, ps: &[Point], rate: Rate, l: f64, q: &V4) -> [Vec<Held>; 3] { if l == 0. { return Default::default(); } [three_held(v, ps, rate, l, q), three_held(v, ps, rate, -l, q), four_held(v, ps, rate, l, q)] }
    #[allow(clippy::too_many_arguments)]
    fn by(v: &Verts, ps: &'a [Point], ep: &'a [f64], rate: Rate, held: &[Vec<Held>; 3], wave: usize, l: f64, q: &V4) -> Loop<'a> {
        let ext = &modes([0., 1.])[wave];
        let ks = [-1., 0., 1.].map(|n| add(q, n * l)); let m = ks.map(|k| modes(dir(&k).0)); let z = ks.map(|k| dir(&k).1); let g = ps.iter().map(|p| z.map(|z| line(p, z, rate))).collect(); let zero = || -> Vert { vec![[[D(0., 0.); 6]; 6]; ps.len()] }; let mut o = Loop { ps, ep, ext: *ext, l, q: *q, m, g, v3: [zero(), zero()], v4: vec![[D(0., 0.); 6]; ps.len()], worn: None }; if l == 0. { return o; }
        for (t, e) in [l, -l].into_iter().enumerate() { if held[t].is_empty() { continue; } let at: Vec<[usize; 2]> = (0..36).map(|n| [n / 6, n % 6]).filter(|[a, b]| ODD[wave] ^ ODD[*a] ^ ODD[*b] == 0).collect(); let m: Vec<[&M4; 2]> = at.iter().map(|[a, b]| [&o.m[1][*a], &o.m[2 - 2 * t][*b]]).collect(); for (x, [a, b]) in three_by(v, &held[t], ext, e, q, &m).into_iter().zip(at) { for (s, x) in x.into_iter().enumerate() { o.v3[t][s][a][b] = x; } } }
        if held[2].is_empty() { return o; } for (a, x) in four_by(v, &held[2], ext, l, q, &o.m[1]).into_iter().enumerate() { for (s, x) in x.into_iter().enumerate() { o.v4[s][a] = x; } } o
    }
    fn dress(mut self, d: Option<&Dress>) -> Loop<'a> { self.worn = d.map(|d| (0..self.ps.len()).map(|s| Worn { at: [-1., 0., 1.].map(|n| d.at(s, dir(&add(&self.q, n * self.l)).1)), ext: d.at(s, self.l * self.l) }).collect()); self }
    /// Instead of the vertices h^3 and h^4, the first and second derivatives of what is not covariant in the graviton line (R, m, difference of w) in a constant h0 after a change of coordinates where everything else does not depend on h0: q -> q + ½ h0 q in their argument, the modes remain in the previous gauge.
    fn firm(self) -> Loop<'a> { self.firm_by(&zero::ALL) }
    fn firm_by(mut self, c: &zero::Share) -> Loop<'a> { for s in 0..self.ps.len() { for (a, [one, two]) in stiff(&self.ps[s], &self.ext, &self.q, &self.m[1], c).into_iter().enumerate() { for t in 0..2 { self.v3[t][s][a] = [D(0., 0.); 6]; self.v3[t][s][a][a] = one; } self.v4[s][a] = two; } } self }
    fn prop(&self, s: usize, n: i32, a: usize) -> D { self.g[s][(n + 1) as usize][(a == 5) as usize] }
    fn cubic(&self, s: usize, from: i32, to: i32, a: usize, b: usize) -> D { if from == 0 { self.v3[(to < 0) as usize][s][a][b] } else { self.v3[(from < 0) as usize][s][b][a] } }
    /// Graviton line from mode a at n = from to mode b at n = 0 with external steps steps. With two steps (in this order) only the diagonal is needed: the rest of the loop does not depend on the external momentum. V_4 enters with a half in each of the two orders.
    fn line(&self, s: usize, from: i32, steps: &[i32]) -> Mat {
        let mut o = [[D(0., 0.); 6]; 6]; for a in 0..6 { for b in 0..6 { let ends = || self.prop(s, from, a) * self.prop(s, 0, b); o[a][b] = match steps { [] => if a == b { self.prop(s, 0, a) } else { continue }, [_] => ends() * self.cubic(s, from, 0, a, b).k(-1.), [e, _] => { if a != b { continue; } let mut t = self.v4[s][a].k(-0.5); for n in 0..6 { t = t + self.prop(s, *e, n) * self.cubic(s, 0, *e, a, n) * self.cubic(s, *e, 0, n, b); } ends() * t }, _ => unreachable!() }; } } o
    }
    /// Integrand and its d-tilde: [state][y, ψ, phi]; bare is without external legs.
    #[cfg(test)]
    fn sum(&self, bare: bool, legs_: Legs) -> Vec<[D; 3]> { let own: Vec<(usize, f64, f64)> = self.ps.iter().zip(self.ep).enumerate().map(|(i, (p, e))| (i, p.eta, *e)).collect(); self.sum_for(bare, legs_, &own) }
    /// The same for sets (state number, eta_ψ, eta_phi): field dimensions enter only the rate of their line, so the vertices and graviton propagators of the sets of one state are common. Returns both the value itself and d-tilde.
    fn sum_for(&self, bare: bool, legs_: Legs, sets: &[(usize, f64, f64)]) -> Vec<[D; 3]> {
        let mut out = vec![[D(0., 0.); 3]; sets.len()]; let wave = (self.ext[15].abs() > 0.8) as usize;
        self.emit(bare, legs_, sets, if self.worn.is_some() { Split::Ends } else { Split::No }, &mut |key, x| for ((o, x), set) in out.iter_mut().zip(x).zip(sets) { let w = self.worn.as_ref().map_or([1.; 2], |w| [0, 1].map(|k| w[set.0].key(&key, wave, k))); for k in 0..3 { o[k] = o[k] + x[k].k(w[k / 2]); } }); out
    }
    /// Field lines at momenta q - p, q, q + p for each set: [ψ, its slope G', phi].
    fn lines(&self, sets: &[(usize, f64, f64)]) -> Vec<[[D; 3]; 3]> { let z = [-1., 0., 1.].map(|n| { let k = add(&self.q, n * self.l); dot(&k, &k) }); sets.iter().map(|&(s, es, ef)| { let p = &self.ps[s]; z.map(|z| [fermi(p.a, es, z.max(1e-12)), slopes(p, es, z.max(1e-12)), bose(p.a, ef, z)]) }).collect() }
    /// Parts of the loop separately: f(what it is assembled from, [y, ψ, phi] for each set).
    fn emit(&self, bare: bool, legs_: Legs, sets: &[(usize, f64, f64)], split: Split, f_: &mut dyn FnMut(Key, &[[D; 3]])) {
        let ns = self.ps.len(); let zero = D(0., 0.); let mut out = vec![[zero; 3]; sets.len()]; let fine = split == Split::Fine; let unit = |ax: usize| -> V4 { std::array::from_fn(|i| (i == ax) as u8 as f64) };
 let e = [1i32, -1]; let legs = |l: &[usize]| -> Vec<Leg> { l.iter().map(|i| (&self.ext, [0., 0., 0., e[*i] as f64 * self.l])).collect() }; let at = |n: i32| (n + 1) as usize; let mom = |n: i32| add(&self.q, n as f64 * self.l);
        // places: 0 is the vertex at the input, 1 the field line, 2 the vertex at the output, 3 the graviton
        let lines = self.lines(sets);
        // ends of the line by (legs in the vertex, momentum number): different arrangements take the same ones
        type Ends = Vec<(Two, [M4; 2])>; let mut heads: [Option<std::rc::Rc<Ends>>; 4] = Default::default(); let mut tails: Vec<((usize, i32), std::rc::Rc<Ends>)> = vec![];
        for x in 0..if bare { 1 } else { 16 } { let place = [x / 4, x % 4]; if !bare && legs_ != Legs::All && (legs_ == Legs::Once) == (place == [3, 3]) { continue; } let two = !bare && place[0] == place[1] && place[0] % 2 == 1; for (ord, joint) in &[([0usize, 1], false), ([1, 0], false), ([0, 1], true)][..if two { 2 + (place[0] == 1) as usize } else { 1 }] { let on_ = |s: usize| -> Vec<usize> { if bare { return vec![]; } ord.iter().copied().filter(|i| place[*i] == s).collect() }; let (vj, line, vi, grav) = (on_(0), on_(1), on_(2), on_(3)); /* vertices on the field line: separately or both legs in one */ let line: Vec<Vec<usize>> = if *joint { vec![line] } else { line.into_iter().map(|i| vec![i]).collect() };
            let mut ns_ = vec![vj.iter().map(|i| e[*i]).sum::<i32>()]; for l in &line { ns_.push(ns_.last().unwrap() + l.iter().map(|i| e[*i]).sum::<i32>()); } let last = *ns_.last().unwrap(); let from = last + vi.iter().map(|i| e[*i]).sum::<i32>(); let ks: Vec<V4> = ns_.iter().map(|n| mom(*n)).collect(); let qi = mom(from); let steps: Vec<i32> = grav.iter().map(|i| e[*i]).collect(); let sign = if line.len() == 1 { -1. } else { 1. };
            let end = |ext: &[usize], m: &M4, k: &V4, start: &V4| -> (Two, [M4; 2]) { let mut l = legs(ext); l.push((m, *k)); let all = (1 << l.len()) - 1; let p = Powers::new(&l); (vertex_by(&p, &l, start), [p.at(all, -0.5), p.at(all, -1.)]) }; let bits = |l: &[usize]| l.iter().map(|i| 1usize << i).sum::<usize>();
            let xj = heads[bits(&vj)].get_or_insert_with(|| self.m[at(0)].iter().map(|m| end(&vj, m, &self.q, &[0.; 4])).collect::<Ends>().into()).clone();
            let to = (bits(&vi), from); let xi = match tails.iter().find(|t| t.0 == to) { Some(t) => t.1.clone(), None => { let x: std::rc::Rc<Ends> = self.m[at(from)].iter().map(|m| end(&vi, m, &qi.map(|x| -x), ks.last().unwrap())).collect::<Ends>().into(); tails.push((to, x.clone())); x } };
            let ins: Vec<(Two, [M4; 2])> = line.iter().zip(&ks).map(|(i, k)| { let l = legs(i); let all = (1 << l.len()) - 1; let p = Powers::new(&l); (vertex_by(&p, &l, k), [p.at(all, -0.5), p.at(all, -1.)]) }).collect(); let zs: Vec<f64> = ks.iter().map(|k| dot(k, k)).collect();
            // links of the line ψ from right to left: k-slash and insertions
            let links: Vec<Two> = ks.iter().enumerate().flat_map(|(j, k)| std::iter::once(slash(k)).chain(ins.get(j).map(|x| x.0))).collect(); let chain = |l: &[Two]| -> Two { l[1..].iter().enumerate().fold(l[0], |o, (n, x)| if n % 2 == 0 { odd(x, &o) } else { turn(x, &o) }) };
            let whole = chain(&links); let mass: Vec<Two> = (0..ks.len()).map(|n| { let mut l = links.clone(); l.remove(2 * n); let k = zs[n]; if l.is_empty() { return [[k, 0., 0., 0.]; 2]; } let e = chain(&l); e.map(|q| q.map(|x| x * k)) }).collect();
            let bend: Vec<Two> = (0..4).map(|ax| { let unit: V4 = std::array::from_fn(|i| (i == ax) as u8 as f64); let mut o = [[0.; 4]; 2]; for n in 0..links.len() { let mut l = links.clone(); l[n] = if n % 2 == 0 { slash(&unit) } else { slash(&on(&ins[n / 2].1[0], &unit)) }; let c = chain(&l); for b in 0..2 { for q in 0..4 { o[b][q] += c[b][q]; } } } o }).collect();
            let flow: f64 = (0..ins.len()).map(|j| dot(&ks[j + 1], &on(&ins[j].1[1], &ks[j]))).product();
            let mats: Vec<Mat> = (0..ns).map(|s| self.line(s, from, &steps)).collect(); let empty = |x: &(Two, [M4; 2])| x.0.iter().all(|q| q.iter().all(|v| v.abs() < 1e-14)) && x.1[0].iter().all(|v| v.abs() < 1e-14);
            let group = |a: usize, b: usize| if split == Split::No { 0 } else { 2 * (a == 5) as usize + (b == 5) as usize }; let many = if *joint { 3 } else { line.len() as u8 }; let key = |g: usize, form: Form| Key { i: (from as i8, end_of(vi.len(), g > 1)), j: (0, end_of(vj.len(), g % 2 == 1)), field: [last as i8, ns_[0] as i8, ns_[ns_.len() / 2] as i8], line: many, grav: grav.len() as u8, form };
            // by end kinds: ψ common and in G' of each link, phi the last one; Yukawa by links. Fine: order s along q for ends without external legs [output, input][spin of the other] (across with the other sign, together zero) and the Yukawa with one h in the same place
            let mut acc = vec![[[zero; 5]; 4]; ns]; let mut acc_y = vec![[[zero; 3]; 4]; ns]; let free = [fine && vi.is_empty(), fine && vj.is_empty()]; let mut slow = vec![[[zero; 2]; 2]; ns]; let mut bare_y = vec![[[zero; 2]; 2]; ns]; let both = [fine && vi.len() == 1, fine && vj.len() == 1]; let mut both_y = vec![[[[zero; 2]; 2]; 2]; ns]; let mut line_y = vec![[zero; 4]; ns];
            let cut: Option<Two> = (fine && !line.is_empty()).then(|| { let mut o = NIL; for j in 0..line.len() { let mut l = links.clone(); l.remove(2 * j + 1); more(&mut o, &chain(&l), 1.); } o });
            // vertex at the input with the line ψ: vectors onto which the vertex at the output is contracted, Yukawa by links, order s, slopes by links, LineMass; the chain itself; phi; trace with the line
            struct Right { y: [Two; 3], kin: Two, k: [Two; 3], cut: Two, f: Two, phi: V4, bare: f64 }
            let nk = ks.len(); let mid = facing(&whole);
            let right: [Option<Right>; 6] = std::array::from_fn(|b| { let xb = &xj[b]; if empty(xb) || (0..6).all(|a| mats.iter().all(|m| m[a][b].0 == 0.)) { return None; } let f = odd(&whole, &xb.0); let even = |c: &Two| facing(&[qm(&c[0], &xb.0[0]), qm(&c[1], &xb.0[1])]);
                let mut kin = NIL; for (ax, d) in bend.iter().enumerate() { more(&mut kin, &against(&odd(d, &xb.0), &unit(ax)), 0.25); } if !free[1] { more(&mut kin, &mid, 0.25 * trace(&xb.1[0])); }
                Some(Right { y: std::array::from_fn(|n| mass.get(n).map_or(NIL, even)), kin, k: std::array::from_fn(|n| ks.get(n).map_or(NIL, |k| against(&f, &k.map(|x| 0.5 * x)))), cut: cut.as_ref().map_or(NIL, |c| even(c).map(|q| q.map(|x| -x))), f, phi: on(&xb.1[1], &ks[0]), bare: -inner(&xb.0, &mid) }) });
            for a in 0..6 { let xa = &xi[a]; if empty(xa) { continue; } let phi = on(&xa.1[1], ks.last().unwrap()).map(|x| 0.25 * flow * x); let left = if free[0] { 0. } else { 0.125 * trace(&xa.1[0]) }; let out_bare = -inner(&xa.0, &mid);
                for b in 0..6 { let Some(r) = &right[b] else { continue }; if mats.iter().all(|m| m[a][b].0 == 0.) { continue; } let g = group(a, b); let real = r.f[0][0] + r.f[1][0];
                // the even middle between two vertices is Yukawa; the odd one is kinetics
                let y: [f64; 3] = std::array::from_fn(|n| if n < nk { inner(&xa.0, &r.y[n]) } else { 0. }); let z0 = inner(&xa.0, &r.kin) + left * real; let k: [f64; 3] = std::array::from_fn(|n| if n < nk { inner(&xa.0, &r.k[n]) } else { 0. }); let f = dot(&phi, &r.phi);
                for s in 0..ns { let m = mats[s][a][b]; let (cy, c) = (&mut acc_y[s][g], &mut acc[s][g]); for n in 0..nk { cy[n] = cy[n] + m.k(y[n]); c[1 + n] = c[1 + n] + m.k(k[n]); } c[0] = c[0] + m.k(z0); c[4] = c[4] + m.k(f); }
                if !fine { continue; } let pick = |e: usize| if e == 0 { (from, a, (b == 5) as usize, r.bare) } else { (0, b, (a == 5) as usize, out_bare) };
                for e in 0..2 { let (n, own, other, v) = pick(e);
                    // order s, average over direction: only the trace of the vertex is needed. The modes (modes) are traceless, so for spin 2 it is zero, and for the scalar the parts along and across q are opposite
                    if free[e] && own == 5 { let x = -0.125 * 0.75f64.sqrt() * if e == 0 { 0.5 * real } else { -out_bare }; for s in 0..ns { slow[s][e][other] = slow[s][e][other] + mats[s][a][b].k(x); bare_y[s][e][other] = bare_y[s][e][other] + mats[s][a][b].k(v); } }
                    if both[e] { let v = trace(&mm(&self.ext, &self.m[at(n)][own])) * v; for s in 0..ns { let o = &mut both_y[s][e][(own == 5) as usize][other]; *o = *o + mats[s][a][b].k(v); } } }
                if cut.is_some() { let v = inner(&xa.0, &r.cut); for s in 0..ns { line_y[s][g] = line_y[s][g] + mats[s][a][b].k(v); } } } }
            let runs: Vec<Runs> = lines.iter().map(|l| Runs::new(l, &ns_, &zs, 1., fine)).collect(); let live = |o: &[[D; 3]]| o.iter().any(|o| o.iter().any(|x| x.0 != 0. || x.1 != 0.));
            for g in 0..if split == Split::No { 1 } else { 4 } {
                for ((out, set), r) in out.iter_mut().zip(sets).zip(&runs) { let (c, cy) = (&acc[set.0][g], &acc_y[set.0][g]); *out = [folded(&cy[..nk], &r.mass).k(sign), (c[0] * r.all + folded(&c[1..1 + nk], &r.slope)).k(-sign), (c[4] * r.phi).k(-sign)]; }
                if live(&out) { f_(key(g, Form::Whole), &out); } if !fine { continue; }
                if cut.is_some() { for ((out, set), r) in out.iter_mut().zip(sets).zip(&runs) { *out = [(line_y[set.0][g] * r.all).k(sign), zero, zero]; } if live(&out) { f_(key(g, Form::LineMass), &out); } }
                for n in 0..nk { let at_ = ns_[n] as i8;
                    for ((out, set), r) in out.iter_mut().zip(sets).zip(&runs) { let (c, cy, r) = (&acc[set.0][g], &acc_y[set.0][g], &r.worn[n]); *out = [folded(&cy[..nk], &r.mass).k(sign), (c[0] * r.all + folded(&c[1..1 + nk], &r.slope)).k(-sign), (c[4] * r.phi).k(-sign)]; } if live(&out) { f_(key(g, Form::Zeta(at_)), &out); }
                    for ((out, set), r) in out.iter_mut().zip(sets).zip(&runs) { *out = [zero, (acc[set.0][g][1 + n] * r.worn[n].bend).k(-sign), zero]; } if live(&out) { f_(key(g, Form::Bend(at_)), &out); }
                    for ((out, set), r) in out.iter_mut().zip(sets).zip(&runs) { *out = [(acc_y[set.0][g][n] * r.mass[n]).k(sign), zero, zero]; } if live(&out) { f_(key(g, Form::Yuk(at_)), &out); } } }
            if fine { for e in 0..2 { for other in 0..2 { let base = key(if e == 0 { other } else { 2 * other }, Form::Whole); let put = |x: End| if e == 0 { Key { i: (base.i.0, x), ..base } } else { Key { j: (0, x), ..base } };
                for (x, c) in [(End::Along, -sign), (End::Across, sign)] { for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { *o = [zero, (slow[set.0][e][other] * r.all).k(c), zero]; } if live(&out) { f_(put(x), &out); } }
                for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { *o = [(bare_y[set.0][e][other] * r.all).k(sign), zero, zero]; } if live(&out) { f_(put(End::Mass), &out); }
                for (spin, x) in [End::MassT, End::MassS].into_iter().enumerate() { for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { *o = [(both_y[set.0][e][spin][other] * r.all).k(sign), zero, zero]; } if live(&out) { f_(put(x), &out); } } } } }
            // tail: both modes in one vertex; the legs are in it or on the graviton
            if place.iter().any(|p| *p == 1 || *p == 2) && !bare { continue; } let mut t = vec![[[zero; 3]; 4]; ns]; let alone = fine && vj.is_empty(); let n = vj.len() + 2; let inner: Vec<M4> = self.m[at(0)].iter().map(|m| { let mut l = legs(&vj); l.push((m, self.q)); Powers::new(&l).p[(1 << l.len()) - 1] }).collect();
            for a in 0..6 { for b in 0..6 { if mats.iter().all(|m| m[a][b].0 == 0.) { continue; } /* the trace of the sum over all permutations of n legs is n traces with the last leg a */ let tr = n as f64 * trace(&mm(&inner[b], &self.m[at(from)][a])); let c = [-0.5, -1.].map(|c| tr * Powers::factor(n, c)); let g = group(a, b); for s in 0..ns { for i in 0..2 { t[s][g][i] = t[s][g][i] + mats[s][a][b].k(0.125 * c[i]); } if alone { t[s][g][2] = t[s][g][2] + mats[s][a][b].k(0.5 * trace(&mm(&self.m[at(0)][b], &self.m[at(from)][a]))); } } } }
            for g in 0..4 { for (o, set) in out.iter_mut().zip(sets) { let t = &t[set.0][g]; *o = [zero, t[0], t[1]]; } if live(&out) { f_(key(g, Form::Tail), &out); } if alone { for (o, set) in out.iter_mut().zip(sets) { *o = [t[set.0][g][2], zero, zero]; } if live(&out) { f_(key(g, Form::PairMass), &out); } } } }
        }
    }
}
/// First and second derivatives in the constant h0 = h of the non-covariant part of the graviton line (R, m, difference of w) for each mode, with rates; Loop::firm.
fn stiff(p: &Point, h: &M4, q: &V4, m: &[M4; 6], c: &zero::Share) -> [[D; 2]; 6] {
    let z = dot(q, q); let u = q.map(|x| x / z.sqrt()); let hu = on(h, &u); let (nu, mu) = (dot(&u, &hu), dot(&hu, &hu)); let o = p.own.as_ref().expect("regulator is from fluct solutions"); let e = 4. - o.eta;
    std::array::from_fn(|a| { // geometry of modes: |P(q + ½ h0 q)(mode + its gauge part)|^2 and the double commutator from the exponential form of the metric
        let (hm, mh) = (mm(h, &m[a]), mm(&m[a], h)); let twist: f64 = (0..16).map(|i| (hm[i] - mh[i]).powi(2)).sum(); let g = (if a == 5 { 4. / 3. * (mu - nu * nu) } else { let v = on(&m[a], &hu); dot(&v, &v) }) - twist / 6.;
        let u = z / o.wide((a == 5) as usize); let r = 0.5 * c.cut[(a == 5) as usize] * o.cut[(a == 5) as usize] * (-u * u).exp(); /* regulator derivatives in units of u, the rest in units of z */ let w = if a == 5 { 0.25 * c.ws * (p.w - o.ws) } else { 0.5 * c.wt * (o.wt - p.w) } * z; let m = 0.5 * c.m * o.m; let x = -2. * u * u * nu * r; let c = -2. * u * u * mu + (4. * u.powi(4) - 2. * u * u) * nu * nu + g;
        [D(x + nu * w, (e - 4. + 4. * u * u) * x + (e - 2.) * nu * w), D(r * c + m * g + w * (mu + g), r * ((e + 4. * u * u) * c + 8. * u * u * mu - (32. * u.powi(4) - 8. * u * u) * nu * nu) + e * m * g + (e - 2.) * w * (mu + g))] })
}
/// Points q in the plane of axes 2 and 3 with weights: nr nodes per segment of |q|, na per segment of angle.
fn mesh(l: f64, rate: Rate, nr: usize, na: usize) -> Vec<(V4, f64)> { mesh_to(l, if rate == Rate::Full { UP + l } else { 0. }, nr, na) }
/// The same with upper |q| = up; if it is less than 2.6 + l, then up to 2.6 + l.
fn mesh_to(l: f64, up: f64, nr: usize, na: usize) -> Vec<(V4, f64)> { mesh_by(l, up, &[], nr, na) }
/// The same, extra are additional segment boundaries in |q|.
fn mesh_by(l: f64, up: f64, extra: &[f64], nr: usize, na: usize) -> Vec<(V4, f64)> {
    // at full rate the segments are denser near |q| = 1...1.3: there e^(-z^2) dies out, and for the scalar kappa + R is small
    // the EDGE bounds: the transition to the continuation of C and D (jets) is short, inside a long segment the nodes sometimes catch it and sometimes do not
    // narrow region near q = -+p: bounds |q| = p + d and angles of width 1 / p; the integrand is even in q, so the angle is up to pi / 2
    let mut cut = if up > 0. { vec![0., 0.4, 0.8, 1.05, 1.3, 1.6, 2., 2.6 + l] } else { vec![0., 0.3, 0.7, 1.1, 1.5, 2., 2.6 + l] }; if l > 0. { cut.extend([l, 0.5 * l, 2. * l]); } if l > 1.2 { cut.extend([-2.4, -1.4, -0.7, 0.7, 1.4, 2.4].iter().map(|d| l + d).filter(|r| *r > 0.05)); } { let mut r = 2.6 + l; while r < up { r = (1.35 * r).min(up); cut.push(r); } cut.extend(EDGE.iter().map(|z| z.sqrt()).filter(|r| *r < up)); } cut.extend(extra); cut.sort_by(f64::total_cmp); cut.dedup_by(|a, b| (*a - *b).abs() < 1e-3); let (rad, ang) = (loops::sum::gauss(nr), loops::sum::gauss(na));
    cut.windows(2).flat_map(|w| rad.iter().map(move |(x, wr)| (w[0] + 0.5 * (w[1] - w[0]) * (x + 1.), 0.5 * (w[1] - w[0]) * wr))).flat_map(|(r, wr)| { let mut c = vec![0.]; if l > 1.2 && r > 0.3 { c.extend([0.7, 1.4, 2.4, 5., 11.].iter().map(|x| x / l.min(r)).filter(|t| *t < 1.3)); } c.push(0.5 * PI); let ang = &ang; c.windows(2).flat_map(|w| { let (a, h) = (w[0], 0.5 * (w[1] - w[0])); ang.iter().map(move |(t, wt)| { let t = a + h * (t + 1.); ([0., 0., r * t.sin(), r * t.cos()], 4. * r.powi(3) * wr * G * 2. / PI * t.sin().powi(2) * h * wt) }) }).collect::<Vec<_>>() }).collect()
}
/// Distinct gravity states among ps and sets (number among them, eta_ψ, eta_phi) for all ps in order. A common propagator is recognized by the pointer own.
fn twins(ps: &[Point], ep: &[f64]) -> (Vec<Point>, Vec<f64>, Vec<(usize, f64, f64)>) {
    let mut us: Vec<Point> = vec![]; let mut ue = vec![]; let same = |a: &Point, b: &Point| a.w == b.w && a.a == b.a && a.lift == b.lift && a.own.as_ref().zip(b.own.as_ref()).is_some_and(|(a, b)| std::sync::Arc::ptr_eq(a, b));
    let sets = ps.iter().zip(ep).map(|(p, e)| { let i = us.iter().position(|u| same(u, p)).unwrap_or_else(|| { us.push(p.clone()); ue.push(*e); us.len() - 1 }); (i, p.eta, *e) }).collect(); (us, ue, sets)
}
/// Derivative z G_ψ in z and its rate at eta_ψ = e.
fn slopes(p: &Point, e: f64, z: f64) -> D { let j = p.psi_at(e, 1., z); D(j.j[0][1], j.j[1][1]) }
/// [state][spin 2, scalar][y, ψ, phi]: second derivative of the relative correction in h(p) and h(-p) at p = l, d-tilde; eta_ψ is in Point, ep is eta_phi. At l < 0, the same without external legs (in the scalar row).
pub fn pairs(v: &Verts, ps: &[Point], ep: &[f64], kind: (Rate, Legs), l: f64, nr: usize, na: usize, threads: usize) -> Vec<[[f64; 3]; 2]> { pairs_both(v, ps, ep, kind, l, nr, na, threads, None).into_iter().map(|o| o.map(|o| o.map(|x| x.1))).collect() }
/// The same together with the loops themselves; dress is the corrected vertices inside them.
#[allow(clippy::too_many_arguments)]
pub fn pairs_both(v: &Verts, ps: &[Point], ep: &[f64], (rate, legs): (Rate, Legs), l: f64, nr: usize, na: usize, threads: usize, dress: Option<&Dress>) -> Vec<[[D; 3]; 2]> {
    both(v, ps, ep, (rate, legs), l, if rate == Rate::Full { UP + l.max(0.) } else { 0. }, nr, na, threads, dress)
}
/// The same with upper |q| = up (0 means by the regulator); returns (the correction itself, d-tilde).
#[allow(clippy::too_many_arguments)]
fn both(v: &Verts, ps: &[Point], ep: &[f64], (rate, legs): (Rate, Legs), l: f64, up: f64, nr: usize, na: usize, threads: usize, dress: Option<&Dress>) -> Vec<[[D; 3]; 2]> {
    let bare = l < 0.; let l = l.max(0.); let pts = mesh_to(l, up, nr, na); let (us, ue, sets) = twins(ps, ep); if let Some(d) = dress { assert!(d.states() == us.len(), "Dress: one per gravity state"); } let zero = || vec![[[D(0., 0.); 3]; 2]; ps.len()];
    let part = loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let mut o = zero(); let held = Loop::held(v, &us, rate, l, q); for (n, (m, wave)) in WAVES.iter().enumerate() { if bare && n != 3 { continue; } let c = Loop::by(v, &us, &ue, rate, &held, *m, l, q).dress(dress).sum_for(bare, legs, &sets); for (o, c) in o.iter_mut().zip(c) { let o = &mut o[(n == 3) as usize]; for k in 0..3 { o[k] = o[k] + c[k].k(w * wave); } } } o });
    let mut o = zero(); for p in part { for (o, p) in o.iter_mut().zip(p) { for a in 0..2 { for b in 0..3 { o[a][b] = o[a][b] + p[a][b]; } } } } o
}
/// Constant at tr h^2 from the arrangements where both slow legs stand on the graviton line, at scale k: [state][y, ψ, phi], units of f(z), upper |q| = up. Closed, it sits in the full rate of the graviton line and grows there as ln up; a field redefinition removes the whole constant of the vertex, so this part must be subtracted by closing it with the rate of the lines in the graviton loops.
pub fn soft(v: &Verts, ps: &[Point], ep: &[f64], up: f64, (nr, na): (usize, usize), threads: usize) -> Vec<[f64; 3]> { both(v, ps, ep, (Rate::Full, Legs::Line), 1e-3, up, nr, na, threads, None).iter().map(|o| o[1].map(|x| x.0)).collect() }
/// eta_ψ, eta_phi and y'/y without couplings with curvature at the given rate; with Cut the same as form::slope and phi::dimension. d-tilde is linear in eta.
pub fn dimensions(v: &Verts, ps: &[Point], rate: Rate, (nr, na): (usize, usize), threads: usize) -> Vec<[f64; 3]> { let [a, b] = [0., 1.].map(|e| { let q: Vec<Point> = ps.iter().map(|p| Point { eta: e, ..p.clone() }).collect(); pairs(v, &q, &vec![e; ps.len()], (rate, Legs::All), -1., nr, na, threads) }); a.iter().zip(&b).map(|(a, b)| { let (a, b) = (a[1], b[1]); let [e, f] = [1, 2].map(|k| -a[k] / (1. + b[k] - a[k])); [e, f, e + 0.5 * f + a[0] + e * (b[0] - a[0])] }).collect() }
/// Upper |q| at full rate (it decreases as a power).
pub const UP: f64 = 17.;
/// Nodes in z for the source: Chebyshev in u = z / (z + Z0) from zero to top (TOP with Cut, UP^2 with Full); the zeroth node is zero itself.
const Z0: f64 = 0.6;
pub const TOP: f64 = 3.2;
pub fn grid(n: usize, top: f64) -> Vec<f64> { let u = top / (top + Z0); std::iter::once(1e-6).chain((0..n).map(|i| { let x = 0.5 * u * (1. - ((i as f64 + 0.5) * PI / n as f64).cos()); Z0 * x / (1. - x) })).collect() }
/// Function v with v(0) = 0 from 2 z v' + e v = -(B(z) - B(0)); B is a polynomial in u = z / (z + Z0) through the values at the nodes grid. c are the coefficients of (B - B(0)) / u in Chebyshev polynomials of x = s u - 1: in powers of u the rounding grows as 5.8^n.
pub struct Curve { c: Vec<f64>, s: f64 }
impl Curve {
    /// The nodes z[1..] are Chebyshev ones, so the coefficients are sums over the nodes.
    pub fn new(z: &[f64], b: &[f64]) -> Curve {
        let n = z.len() - 1; let u = |i: usize| z[1 + i] / (z[1 + i] + Z0); let s = 2. / (u(0) + u(n - 1)); let mut c = vec![0.; n];
        for i in 0..n { let (x, y) = (s * u(i) - 1., 2. / n as f64 * (b[1 + i] - b[0]) / u(i)); assert!((x + ((i as f64 + 0.5) * PI / n as f64).cos()).abs() < 1e-9, "nodes are not from grid"); let (mut t, mut next) = (1., x); for c in &mut c { *c += y * t; (t, next) = (next, 2. * x * next - t); } }
        c[0] *= 0.5; Curve { c, s }
    }
    /// B - B(0) at given u, Clenshaw sum.
    fn sum<const N: usize>(&self, u: &[f64; N]) -> [f64; N] { let x = u.map(|u| self.s * u - 1.); let (mut a, mut b) = ([0.; N], [0.; N]); for c in self.c[1..].iter().rev() { for i in 0..N { let t = 2. * x[i] * a[i] - b[i] + c; b[i] = a[i]; a[i] = t; } } std::array::from_fn(|i| u[i] * (x[i] * a[i] - b[i] + self.c[0])) }
    /// B(z) - B(0)
    fn source(&self, z: f64) -> f64 { self.sum(&[z / (z + Z0)])[0] }
    /// -½ int_0^1 t^{e/2 - 1} (B - B0)(z t) dt.
    fn at(&self, u: &[f64; NODES], f: &Fall) -> f64 { let s = self.sum(u); -0.5 * (0..NODES).map(|i| f.w[i] * s[i]).sum::<f64>() }
    /// u T_k(x) at given u are the same for all curves on the same nodes grid.
    fn basis(&self, u: &[f64; NODES]) -> Vec<[f64; NODES]> { let x = u.map(|u| self.s * u - 1.); let (mut t, mut next) = (*u, std::array::from_fn(|i| u[i] * x[i])); self.c.iter().map(|_| { let o = t; t = next; next = std::array::from_fn(|i| 2. * x[i] * t[i] - o[i]); o }).collect() }
    /// The same as at, by ready basis.
    fn on(&self, b: &[[f64; NODES]], f: &Fall) -> f64 { let mut s = [0.; NODES]; for (c, b) in self.c.iter().zip(b) { for i in 0..NODES { s[i] += c * b[i]; } } -0.5 * (0..NODES).map(|i| f.w[i] * s[i]).sum::<f64>() }
}
const NODES: usize = 16;
/// Nodes t = s^4 and weights t^{e/2 - 1} dt: the power does not depend on z, so it is computed once per dimension e, and the nodes u at a given z once for all curves.
struct Fall { t: [f64; NODES], w: [f64; NODES] }
impl Fall {
    fn all<const N: usize>(e: [f64; N]) -> [Fall; N] { let g = loops::sum::gauss(NODES); e.map(|e| { let t = std::array::from_fn(|i| (0.5 * (g[i].0 + 1.)).powi(4)); Fall { t, w: std::array::from_fn(|i| { let s = 0.5 * (g[i].0 + 1.); 0.5 * g[i].1 * 4. * s.powi(3) * t[i].powf(0.5 * e - 1.) }) } }) }
    fn at(&self, z: f64) -> [f64; NODES] { self.t.map(|t| z * t / (z * t + Z0)) }
}
/// Sources B(z) of one state at the nodes grid: [node][spin 2, scalar][y, ψ, phi].
#[derive(Clone)]
pub struct Source { pub z: Vec<f64>, pub b: Vec<[[f64; 3]; 2]> }
impl Source {
    /// For all states at once.
    pub fn new(ps: &[Point], ep: &[f64], rate: Rate, n: usize, (nr, na): (usize, usize), threads: usize, dress: Option<&Dress>) -> Vec<Source> { let v = Verts::new(); let z = grid(n, if rate == Rate::Cut { TOP } else { UP * UP }); let t: Vec<_> = z.iter().map(|z| pairs_both(&v, ps, ep, (rate, Legs::of(rate)), z.sqrt(), nr, na, threads, dress)).collect(); (0..ps.len()).map(|s| Source { z: z.clone(), b: t.iter().map(|t| t[s].map(|o| o.map(|x| x.1))).collect() }).collect() }
    /// f(z) - f(0) from 2 z f' + e f = -B: [spin 2, scalar][y, ψ, phi]; e is the sum of the dimensions of the vertex fields (for Yukawa minus y'/y).
    pub fn solved(&self, e: [f64; 3]) -> Solved { Solved { c: std::array::from_fn(|i| std::array::from_fn(|k| Curve::new(&self.z, &self.b.iter().map(|b| b[i][k]).collect::<Vec<_>>()))), e: Fall::all(e) } }
}
/// f(z) - f(0) of one state.
pub struct Solved { c: [[Curve; 3]; 2], e: [Fall; 3] }
impl Solved { pub fn at(&self, z: f64) -> [[f64; 3]; 2] { let b = self.c[0][0].basis(&self.e[0].at(z)); std::array::from_fn(|i| std::array::from_fn(|k| self.c[i][k].on(&b, &self.e[k]))) } }
/// Contribution of the hh vertices to [y, Z_ψ, Z_phi]: ½ d-tilde int (5 G_T f_T + G_S f_S).
pub fn close(p: &Point, rate: Rate, f: &dyn Fn(f64) -> [[f64; 3]; 2]) -> [f64; 3] { let mut o = [0.; 3]; for (z, w) in crate::point::line_to(8, if rate == Rate::Cut { 3. } else { UP }) { let g = line(p, z, rate); let f = f(z); for (k, o) in o.iter_mut().enumerate() { *o += 0.5 * w * z * G * (5. * g[0].1 * f[0][k] + g[1].1 * f[1][k]); } } o }
/// Closure of the constant vertex by the matter rate Rdot + L: it is carried by the graviton lines in the <hh> loops of fluct solutions with the matter contribution. L is the matter loop with vertices from e^h; eta of the vector is not taken into account.
pub struct Fed { line: Vec<(f64, f64)>, t: fluct::matter::Table }
impl Fed {
    pub fn new(threads: usize) -> Fed { let line = crate::point::line_to(8, UP); let z: Vec<f64> = line.iter().map(|x| x.0).collect(); Fed { t: fluct::matter::Table::to(&z, &fluct::matter::MIX, false, threads), line } }
    /// ½ d-tilde int (5 G_T + G_S), eta is [phi, ψ].
    pub fn close(&self, p: &Point, eta: [f64; 2]) -> f64 { self.line.iter().zip(self.t.mix(p.a, 0.)).map(|((z, w), t)| { let g = line(p, *z, Rate::Cut); let d: [f64; 2] = std::array::from_fn(|i| g[i].1 - 0.5 * (t[0][i] + eta[0] * t[1][i] + eta[1] * t[2][i]) * g[i].0 * g[i].0); 0.5 * w * z * G * (5. * d[0] + d[1]) }).sum() }
}
#[cfg(test)]
mod matrices;
#[cfg(test)]
mod tests { use super::*; use crate::checks::toy;
    /// Eta sets of one state, computed together and separately, are bit for bit; next to another state, too.
    #[test]
    fn shared() {
        let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); let own = |m: f64| crate::own::Own { m, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: false, cubes: None }.point(1., -0.029);
        let v = Verts::new(); let (p, q) = (own(0.024), own(0.05)); let with = |p: &Point, e: f64| Point { eta: e, ..p.clone() }; let ps = [with(&p, 0.1), with(&q, 0.3), with(&p, -0.4), with(&p, 0.1)]; let ep = [0.2, 0.2, -0.1, 0.5]; assert_eq!(twins(&ps, &ep).0.len(), 2);
        for (rate, legs, l) in [(Rate::Full, Legs::Once, 0.8), (Rate::Cut, Legs::All, -1.)] { let all = pairs(&v, &ps, &ep, (rate, legs), l, 2, 3, 2); for i in 0..4 { assert_eq!(pairs(&v, &ps[i..=i], &ep[i..=i], (rate, legs), l, 2, 3, 2)[0], all[i], "{i}"); } assert!(all[0] != all[1] && all[0] != all[2] && all[0] != all[3]); }
    }
    /// Numbers without order in (-1, 1) and a symmetric matrix from them.
    pub(super) fn some(n: &mut u64) -> f64 { *n = n.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (*n >> 11) as f64 / (1u64 << 52) as f64 - 1. }
    pub(super) fn even_matrix(n: &mut u64) -> M4 { let m: M4 = std::array::from_fn(|_| some(n)); std::array::from_fn(|i| m[i] + m[i % 4 * 4 + i / 4]) }
    /// vertex_by skips the terms that the antisymmetry of gamma^{abc} kills, and takes the signs of this matrix ready-made; here is the whole sum by definition.
    #[test]
    fn vertex_sum() {
        let r = &mut 5; for n in 1..=4usize { let h: Vec<M4> = (0..n).map(|_| even_matrix(r)).collect(); let l: Vec<Leg> = h.iter().map(|h| (h, std::array::from_fn(|_| some(r)))).collect(); let k: V4 = std::array::from_fn(|_| some(r)); let all = (1usize << n) - 1; let p = Powers::new(&l);
            let sum = |m: usize| -> V4 { std::array::from_fn(|i| (0..n).filter(|j| m >> j & 1 == 1).map(|j| l[j].1[i]).sum()) }; let t = sum(all); let mut o = slash(&on(&p.at(all, -0.5), &std::array::from_fn(|i| k[i] + 0.5 * t[i]))); let g = |a: usize| slash(&std::array::from_fn(|i| (i == a) as u8 as f64));
            for a in 1..=all { for s in 0..=all { if s & a != 0 { continue; } let v = on(&p.at(s, -0.5), &sum(a)); let w = mm(&p.at(all ^ a ^ s, -0.5), &p.at(a, 0.5)); for i in 0..4 { for j in 0..4 { for m in 0..4 { if i != j && j != m && i != m { more(&mut o, &turn(&g(i), &odd(&g(j), &g(m))), 0.25 * v[i] * w[4 * j + m]); } } } } } }
            for (a, b) in vertex(&l, &k).iter().flatten().zip(o.iter().flatten()) { assert!((a - b).abs() < 1e-12, "{n}: {a} {b}"); } }
    }
    /// Yukawa with two h at the end of the graviton line (MassT, MassS) and with an external leg on the field line (LineMass), directly by definition: instead of the ψ vertex there is a number, -tr(h h') and -1, the rest of the chain is the same.
    #[test]
    fn mass_parts() {
        let p = kernel::tests::own(); let ps = std::slice::from_ref(&p); let v = Verts::new(); let (l, q) = (0.9, [0., 0., 0.7, 1.1]); let held = Loop::held(&v, ps, Rate::Full, l, &q);
        for wave in [4, 1, 5] { let lp = Loop::by(&v, ps, &[0.], Rate::Full, &held, wave, l, &q); let mut got = std::collections::HashMap::new(); lp.emit(false, Legs::Once, &[(0, 0.1, 0.2)], Split::Fine, &mut |key, x| { let o = got.entry(key).or_insert([D(0., 0.); 2]); for i in 0..2 { o[i] = o[i] + x[0][i]; } }); let g = |k: &V4| fermi(p.a, 0.1, dot(k, k)); let mut seen = 0;
            for e in [1i8, -1] { let (near, far) = (add(&q, e as f64 * l), q); let leg = (&lp.ext, [0., 0., 0., e as f64 * l]); let no = D(0., 0.); let (mut end, mut line) = ([no; 2], [no; 2]);
                for a in 0..6 { let m = &lp.m[1][a]; let grav = lp.prop(0, 0, a); let s = (a == 5) as usize; let x = vertex(&[leg, (m, q)], &[0.; 4]); end[s] = end[s] + (grav * g(&near)).k(-trace(&mm(&lp.ext, m)) * along(&x, &near));
                    // output: the input is ψ with momentum near, on the line the momentum becomes far
                    let y = turn(&vertex(&[(m, q.map(|x| -x))], &far), &odd(&slash(&far), &slash(&near))); line[s] = line[s] + (grav * g(&near) * g(&far)).k(0.5 * (qm(&y[0], &x[1])[0] + qm(&y[1], &x[0])[0])); }
                for s in 0..2 { let base = Key { i: (0, [End::MassT, End::MassS][s]), j: (0, end_of(1, s == 1)), field: [e, e, e], line: 0, grav: 0, form: Form::Whole }; for (key, want) in [(base, end[s]), (Key { i: (0, end_of(0, s == 1)), field: [0, e, 0], line: 1, form: Form::LineMass, ..base }, line[s])] {
                    let x = got.get(&key).map_or(no, |x| x[0]); seen += (want.0.abs() > 1e-4) as usize; assert!((x.0 - want.0).abs() + (x.1 - want.1).abs() < 1e-12, "{wave} {key:?}: {x:?} {want:?}"); } } } assert!(seen >= 2, "{wave}: nothing to compare"); }
    }
    /// The parts with two legs, at the ends of the line and in its middle, are the same chain by definition: order s (Whole, Zeta and Bend of each link) by the numerical derivative in the field momentum s, average over axes, Yuk is the mass on the given link. For Bend, instead of the link G there stands -G^2 (k^2 - k0^2), k0 is its momentum at s = 0.
    #[test]
    fn links() {
        let p = kernel::tests::own(); let ps = std::slice::from_ref(&p); let v = Verts::new(); let (l, q) = (0.9, [0., 0., 0.7, 1.1]); let held = Loop::held(&v, ps, Rate::Full, l, &q); let no = D(0., 0.); let g = |k: &V4| fermi(p.a, 0.1, dot(k, k)); let plus = |a: &V4, b: &V4| -> V4 { std::array::from_fn(|i| a[i] + b[i]) };
        for wave in [4, 1, 5] { let lp = Loop::by(&v, ps, &[0.], Rate::Full, &held, wave, l, &q); let mut got = std::collections::HashMap::new(); lp.emit(false, Legs::Once, &[(0, 0.1, 0.2)], Split::Fine, &mut |key, x| { let o = got.entry(key).or_insert([no; 2]); for i in 0..2 { o[i] = o[i] + x[0][i]; } }); let mut seen = 0;
            for e in [1i8, -1] { for inside in [false, true] { let ns: Vec<i8> = if inside { vec![e, 0] } else { vec![e] }; let ks: Vec<V4> = ns.iter().map(|n| add(&q, *n as f64 * l)).collect(); let sign = if inside { -1. } else { 1. }; let (leg, other) = ((&lp.ext, [0., 0., 0., e as f64 * l]), (&lp.ext, [0., 0., 0., -e as f64 * l])); let back = q.map(|x| -x);
                // [Whole, Zeta by links, Bend by links][spin], Yukawa on a link [link][spin]
                let mut kin = [[no; 2]; 5]; let mut yuk = [[no; 2]; 2];
                for a in 0..6 { let m = &lp.m[1][a]; let grav = lp.prop(0, 0, a); let s_ = (a == 5) as usize; let exit = |k: &V4| if inside { vertex(&[(m, back)], k) } else { vertex(&[other, (m, back)], k) }; let enter = |s: &V4| vertex(&[leg, (m, q)], s); let on_line = |k: &V4| vertex(&[other], k);
                    for n in 0..5 { if n > 0 && (n - 1) % 2 >= ns.len() { continue; } let at = if n == 0 { 9 } else { (n - 1) % 2 }; let bend = n > 2;
                        for ax in 0..4 { let h = 1e-4; let unit: V4 = std::array::from_fn(|i| (i == ax) as u8 as f64); let amp = |h: f64| -> D { let s = unit.map(|x| x * h); let mut o = enter(&s); let mut f = D(1., 0.); let mut c = NIL; for (i, k0) in ks.iter().enumerate() { let k = plus(k0, &s); c = odd(&slash(&k), &o); if i + 1 < ks.len() { o = turn(&on_line(&k), &c); } let x = if i == at && bend { let x = g(k0); (x * x).k(dot(k0, k0) - dot(&k, &k)) } else { let x = g(&k); if i == at { (x * x).k(-dot(&k, &k)) } else { x } }; f = f * x; } f.k(along(&turn(&exit(&plus(ks.last().unwrap(), &s)), &c), &unit)) }; kin[n][s_] = kin[n][s_] + (grav * (amp(h) + amp(-h).k(-1.))).k(-sign * 0.25 / (2. * h)); } }
                    for n in 0..ns.len() { let mut f = g(&ks[n]).k(dot(&ks[n], &ks[n])); for k in &ks { f = f * g(k); } let x = enter(&[0.; 4]); let y = exit(ks.last().unwrap()); let c = if !inside { x } else { let e = if n == 0 { odd(&slash(&ks[1]), &on_line(&ks[0])) } else { odd(&on_line(&ks[0]), &slash(&ks[0])) }; [qm(&e[0], &x[0]), qm(&e[1], &x[1])] }; yuk[n][s_] = yuk[n][s_] + (grav * f).k(0.5 * sign * (qm(&y[0], &c[1])[0] + qm(&y[1], &c[0])[0])); } }
                for s in 0..2 { let base = Key { i: (0, end_of(!inside as usize, s == 1)), j: (0, end_of(1, s == 1)), field: if inside { [0, e, 0] } else { [e; 3] }, line: inside as u8, grav: 0, form: Form::Whole }; let mut check = |form: Form, i: usize, want: D| { let x = got.get(&Key { form, ..base }).map_or(no, |x| x[i]); seen += (want.0.abs() > 1e-4) as usize; assert!((x.0 - want.0).abs() + (x.1 - want.1).abs() < 1e-6 * (1e-2 + want.0.abs() + want.1.abs()), "{wave} {base:?} {form:?}: {x:?} {want:?}"); };
                    check(Form::Whole, 1, kin[0][s]); for (n, at) in ns.iter().enumerate() { check(Form::Zeta(*at), 1, kin[1 + n][s]); check(Form::Bend(*at), 1, kin[3 + n][s]); check(Form::Yuk(*at), 0, yuk[n][s]); } } } } assert!(seen >= 10, "{wave}: nothing to compare, {seen}"); }
    }
    /// The correction on a link (Runs::worn) is the derivative of the products along the line of this link along worn_line; for Bend only the slope changes.
    #[test]
    fn runs() {
        let r = &mut 11; let l: [[D; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| D(some(r), some(r)))); let zs = [0.4, 1.3, 2.2]; let at = [-1, 0, 1]; let flat = |x: &Runs, c: f64| -> Vec<D> { [x.all, x.phi].into_iter().chain(x.slope).chain(x.mass).map(|x| x.k(c)).collect() };
        for n in 1..=3 { let run = |l: &[[D; 3]; 3]| Runs::new(l, &at[..n], &zs[..n], 0.7, true); let base = run(&l); for k in 0..n { let [g, d, b] = worn_line(zs[k], &[l[k][0], l[k][1]]); let w = &base.worn[k];
            let moved = |e: f64| { let mut x = l; x[k] = [x[k][0] + g.k(e), x[k][1] + d.k(e), x[k][2] + (l[k][2] * l[k][2]).k(-zs[k] * e)]; flat(&run(&x), 0.5 / e) }; let want: Vec<D> = [w.all, w.phi].into_iter().chain(w.slope).chain(w.mass).collect(); for ((a, b), w) in moved(0.1).iter().zip(moved(-0.1)).zip(want) { assert!((a.0 + b.0 - w.0).abs() + (a.1 + b.1 - w.1).abs() < 1e-12, "{n} {k}: {a:?} {b:?} {w:?}"); }
            let mut x = l; x[k][1] = b; let y = run(&x).slope[k]; assert!((y.0 - w.bend.0).abs() + (y.1 - w.bend.1).abs() < 1e-13); } }
    }
    /// The contractions inner, against, facing and weave are the same as along of the chain; the sum over axes is the same as weave and trace.
    #[test]
    fn contracted() {
        let r = &mut 7; let mut two = || -> Two { std::array::from_fn(|_| std::array::from_fn(|_| some(r))) }; let (v, e) = (two(), two()); let w = two()[0]; let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-13, "{a} {b}"); near(along(&turn(&v, &e), &w), inner(&v, &against(&e, &w))); near(0.5 * (qm(&v[0], &e[1])[0] + qm(&v[1], &e[0])[0]), inner(&v, &facing(&e)));
        let (p, h) = (even_matrix(r), even_matrix(r)); let unit = |i: usize| -> V4 { std::array::from_fn(|k| (k == i) as u8 as f64) }; let over = |m: &M4, f: &dyn Fn(&Two) -> Two| -> f64 { (0..4).map(|i| along(&f(&slash(&on(&h, &unit(i)))), &on(m, &unit(i)))).sum() };
        // vertex slash(h n) to the left of the even chain and to the right of it
        let q = weave(&mm(&h, &p)); near(over(&p, &|x| turn(x, &e)), 0.5 * inner(&q, &e)); let q = weave(&mm(&p, &h)); near(over(&p, &|x| turn(&v, &odd(&e, x))), inner(&v, &[qm(&q[0], &conj(&e[1])), qm(&q[1], &conj(&e[0]))].map(|q| q.map(|x| 0.5 * x))));
        near(over(&ID, &|x| turn(x, &e)), 0.5 * trace(&h) * (e[0][0] + e[1][0])); near(over(&ID, &|x| turn(&v, &odd(&e, x))), trace(&h) * inner(&v, &facing(&e)));
    }
    /// The transition to the continuation of C and D beyond the edge (EDGE) lies inside the grid in |q|: the sources on the ordinary and on a twice denser radial grid are the same. C and D at the edge are steeper than their continuation, as in the solutions; without segment bounds at EDGE the nodes sometimes catch the transition and sometimes do not, and the error is 7e-3.
    #[test]
    fn edge_resolved() {
        let p = { let p = kernel::tests::own(); let mut o = p.own.as_deref().unwrap().clone(); let b = fluct::fun::Basis::new(o.c.len(), 0.3, 324.); let f = |a: f64, c: f64, e: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z) + e * (z / 324.).powi(6)).collect::<Vec<_>>()); o.c = f(0.07, -0.05, 0.1); o.d = f(0.4, 0.6, 0.5); let w = o.wt; o.point(1., w) };
        let ps = std::slice::from_ref(&p); let v = Verts::new(); for l in [0.6, 3.] { let run = |nr: usize| -> Vec<f64> { let a = pairs(&v, ps, &[0.], (Rate::Full, Legs::Once), l, nr, 2, 4)[0]; let b = single::vertex_at(&v, ps, &[0.], Rate::Full, l, UP + l, (nr, 2), 4, None)[0]; a.into_iter().flatten().chain(b.map(|x| x.1)).collect() };
            let (a, b) = (run(5), run(10)); let worst = a.iter().zip(&b).map(|(a, b)| { assert!(a.is_finite() && b.is_finite()); (a - b).abs() }).fold(0., f64::max); println!("{l}: {worst:.1e} of {:.1e}", b.iter().fold(0f64, |m, x| m.max(x.abs()))); assert!(worst < 3e-4, "{l}: {worst:.1e}"); }
    }
    /// Polynomial of the source: at 6 nodes it is the same as in powers of u; at 24 and 48 nodes and a non-smooth function (a kink is like quadrature noise) it passes through the nodes, and the integral at is the same as by direct sum. In powers of u the rounding grew: here 4e-7 at 18 nodes, 3e-5 at 20, 0.2 at 24, and woven had no solution.
    #[test]
    fn curve() {
        let at = |z: f64| z / (z + Z0); let f = |z: f64| 0.3 + at(z) * (1. + (at(z) - 0.4).abs()); let fall = &Fall::all([0.3])[0]; let of = |n: usize| { let z = grid(n, UP * UP); let b: Vec<f64> = z.iter().map(|z| f(*z)).collect(); (Curve::new(&z, &b), z, b) };
        let (c, z, b) = of(6); let p = loops::func::solve(z[1..].iter().map(|z| (0..6).map(|k| at(*z).powi(k + 1)).collect()).collect(), b[1..].iter().map(|x| x - b[0]).collect());
        for z in [1e-3, 0.2, 1.7, 40., 400.] { let want: f64 = p.iter().enumerate().map(|(k, p)| p * at(z).powi(k as i32 + 1)).sum(); assert!((c.source(z) - want).abs() < 1e-12, "{z}: {} {want}", c.source(z)); }
        for n in [14, 24, 48] { let (c, z, b) = of(n); for (z, x) in z[1..].iter().zip(&b[1..]) { let (got, want) = (c.source(*z), x - b[0]); assert!((got - want).abs() < 1e-12, "{n} nodes, {z}: {got} {want}"); let sum: f64 = (0..NODES).map(|i| -0.5 * fall.w[i] * c.source(z * fall.t[i])).sum(); let got = c.at(&fall.at(*z), fall); let on = c.on(&c.basis(&fall.at(*z)), fall); assert!((got - sum).abs() < 1e-12 && (on - sum).abs() < 1e-12, "{n} nodes, {z}, integral: {got} {on} {sum}"); } }
    }
    /// The key code depends on every field: keys that differ in one field, and these differences themselves, do not coincide. Merging them would change the sources by 4-18 %.
    #[test]
    fn codes() {
        let base = Key { i: (0, End::T0), j: (0, End::T0), field: [0; 3], line: 0, grav: 0, form: Form::Whole }; let mut all = std::collections::HashSet::from([base]); let ends = [End::T0, End::S0, End::Along, End::Across, End::Shear, End::Mass, End::T1, End::S1, End::T2, End::S2, End::MassT, End::MassS];
        for n in -2..=2 { all.extend([Key { i: (n, End::T0), ..base }, Key { j: (n, End::T0), ..base }]); for k in 0..3 { let mut field = [0; 3]; field[k] = n; all.insert(Key { field, ..base }); } for form in [Form::Zeta(n), Form::Bend(n), Form::Yuk(n)] { all.insert(Key { form, ..base }); } }
        for e in ends { all.extend([Key { i: (0, e), ..base }, Key { j: (0, e), ..base }]); } for n in 0..4 { all.extend([Key { line: n, ..base }, Key { grav: n, ..base }]); } for form in [Form::Tail, Form::Pair, Form::LineMass, Form::PairMass] { all.insert(Key { form, ..base }); }
        assert_eq!(all.iter().map(Key::code).collect::<std::collections::HashSet<_>>().len(), all.len());
    }
    /// Width of the scalar regulator: the line and its derivatives in the constant h0 at width b and momentum q b^1/2 are the same as at width 1 and momentum q; the width does not concern spin 2.
    #[test]
    fn width() {
        let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |x: f64| b.coef(&vec![x; b.z.len()]); let own = |span: f64, c: f64| crate::own::Own { m: 0.03, wt: 0., ws: 0., cut: [0.041, -0.16], span, eta: -0.3, c: f(c), d: f(0.6), full: false, cubes: None }.point(1., 0.); let k = 1.7f64; let q = [0., 0., 0.54, 0.72]; let far = q.map(|x| x * k.sqrt()); let z = dot(&q, &q);
        // C q^4 at stretched momentum is the same if C is b^2 times smaller
        for rate in [Rate::Cut, Rate::Full] { let (x, y) = (line(&own(k, 0.05 / (k * k)), k * z, rate), line(&own(1., 0.05), z, rate)); assert!((x[1].0 - y[1].0).abs() < 1e-9 * y[1].0.abs() && (x[1].1 - y[1].1).abs() < 1e-9 * y[1].1.abs(), "{x:?} {y:?}"); }
        // shift of the regulator argument: contribution -x G^2 (R, rate)'
        let p = own(k, 0.05); let o = p.own.as_ref().unwrap(); for z in [0.3, 1.4] { let (g, s) = (still(&p, z, None), still(&p, z, Some(0.7))); for i in 0..2 { let e = 1e-5; let (a, b) = (o.cut(i, z + e), o.cut(i, z - e)); let w = (g[i] * g[i] * D((a[0] - b[0]) / (2. * e), (a[1] - b[1]) / (2. * e))).k(-0.7); assert!((s[i].0 - w.0).abs() < 1e-8 * (1. + w.0.abs()) && (s[i].1 - w.1).abs() < 1e-7 * (1. + w.1.abs()), "{z} {i}: {:?} {w:?}", s[i]); } }
        let share = zero::Share { m: 0., wt: 0., ws: 0., ..zero::ALL }; let mut h = [0.; 16]; h[0] = 0.3; h[5] = 0.5; h[10] = -1.; h[15] = 0.2; h[1] = 0.4; h[4] = 0.4; let w = modes([0.6, 0.8]); let m = |_: &V4| w; let (a, b) = (stiff(&own(k, 0.05), &h, &far, &m(&far), &share), stiff(&own(1., 0.05), &h, &q, &m(&q), &share)); let c = stiff(&own(k, 0.05), &h, &q, &m(&q), &share);
        for i in 0..2 { assert!((a[5][i].0 - b[5][i].0).abs() < 1e-12 && (a[5][i].1 - b[5][i].1).abs() < 1e-12 && b[5][i].0.abs() > 1e-4, "{:?} {:?}", a[5][i], b[5][i]); assert!(c[0][i].0 == b[0][i].0 && c[5][i].0 != b[5][i].0); }
    }
    /// Normalization of the graviton vertices: for a constant h0 commuting with the mode, only q^2 -> q e^{-h0} q changes.
    #[test]
    fn constant_field() {
        let v = Verts::new(); let p = toy(); let q = [0., 0., 0., 0.9]; let z = 0.81; let m = modes([0., 1.])[4]; let mut h = [0.; 16]; h[0] = 0.3; h[5] = 0.5; h[10] = -1.; h[15] = 0.2; let kin = |z: f64| { let [_, d] = p.cd(z); 0.5 * (p.w * z + d[0] * z * z) }; let e = 1e-3; let (d1, d2) = ((kin(z + e) - kin(z - e)) / (2. * e), (kin(z + e) - 2. * kin(z) + kin(z - e)) / (e * e)); let x = three(&v, std::slice::from_ref(&p), Rate::Cut, &h, 1e-6, &q, &[[&m, &m]])[0][0].0; let y = four(&v, std::slice::from_ref(&p), Rate::Cut, &h, 1e-6, &q, &[m])[0][0].0; println!("{x} {} ; {y} {}", -0.2 * z * d1, 0.04 * (z * d1 + z * z * d2)); assert!((x + 0.2 * z * d1).abs() < 1e-5); assert!((y - 0.04 * (z * d1 + z * z * d2)).abs() < 1e-4);
    }
    /// Change of coordinates xi (div xi = 0) together with the rotation that keeps the vierbein symmetric: X_2[h, d0 h] + X_1[d1 h] = [T_0, X_1] + [T_1, X_0], T = xi d - ¼ Lambda gamma gamma.
    #[test]
    fn coordinates() {
        use fluct::geom::{first, lie}; let k = [0.3, -0.7, 0.4, 1.1]; let p = [0.5, 0.2, -0.6, 0.3]; let q = [-0.4, 0.9, 0.1, 0.7]; let mut c = [0.8, 0.3, -0.5, 0.]; c[3] = -(c[0] * q[0] + c[1] * q[1] + c[2] * q[2]) / q[3];
        let mut h = [0.3, 0.7, -0.2, 0.5, 0.7, -0.6, 0.4, 0.1, -0.2, 0.4, 0.8, -0.3, 0.5, 0.1, -0.3, 0.]; h[15] = -(h[0] + h[5] + h[10]); let d0 = lie(&ID, &[0.; 4], &q, &c); let d1 = first(0., &h, &p, &q, &c); let sum = |a: &V4, b: &V4| -> V4 { std::array::from_fn(|i| a[i] + b[i]) }; let pq = sum(&p, &q);
        let l0: M4 = std::array::from_fn(|i| 0.5 * (q[i % 4] * c[i / 4] - q[i / 4] * c[i % 4])); let (a, b, r) = (mm(&d0, &h), mm(&h, &d0), mm(&h, &l0)); let hc = on(&h, &c); let l1: M4 = std::array::from_fn(|i| 0.5 * d1[i] + 0.125 * (a[i] + b[i]) - 0.5 * dot(&c, &p) * h[i] - 0.5 * q[i / 4] * hc[i % 4] - 0.5 * r[i]); for i in 0..4 { for j in 0..4 { assert!((l1[4 * i + j] + l1[4 * j + i]).abs() < 1e-12); } }
        let unit = |a: usize| slash(&std::array::from_fn(|i| (i == a) as u8 as f64)); let turned = |l: &M4, x: f64| -> Two { let mut o = [[x, 0., 0., 0.]; 2]; for i in 0..4 { for j in 0..4 { let g = odd(&unit(i), &unit(j)); for b in 0..2 { for n in 0..4 { o[b][n] -= 0.25 * l[4 * i + j] * g[b][n]; } } } } o };
        // even by odd: the blocks of the even one go in the order (top, bottom)
        let left = |e: &Two, o: &Two| -> Two { [qm(&e[0], &o[0]), qm(&e[1], &o[1])] }; let x1 = |h: &M4, p: V4, k: &V4| vertex(&[(h, p)], k);
        let lhs = { let (a, b) = (vertex(&[(&h, p), (&d0, q)], &k), x1(&d1, pq, &k)); [0, 1].map(|s| -> Q { std::array::from_fn(|i| a[s][i] + b[s][i]) }) }; let t = [left(&turned(&l0, dot(&c, &sum(&k, &p))), &x1(&h, p, &k)), turn(&x1(&h, p, &sum(&k, &q)), &turned(&l0, dot(&c, &k))), left(&turned(&l1, 0.), &slash(&k)), turn(&slash(&sum(&k, &pq)), &turned(&l1, 0.))];
        for s in 0..2 { for i in 0..4 { let r = t[0][s][i] - t[1][s][i] + t[2][s][i] - t[3][s][i]; assert!((lhs[s][i] - r).abs() < 1e-12, "{s} {i}: {} {r}", lhs[s][i]); } }
    }
    /// Additions lift: the vertices h^3 and h^4 are the same as at w, C and D with these additions, with rate and without; the addition of one vertex does not change another, neighboring states neither.
    #[test]
    fn lifted_vertices() {
        let b = fluct::fun::Basis::new(24, 0.3, 324.); let own = |s: [f64; 3]| { let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); crate::own::Own { m: 0.03, wt: -0.02, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.3, c: f(s[1], 0.1), d: f(0.2 + s[2], 0.8), full: true, cubes: None }.point(1., -0.02 + s[0]) };
        let (base, x, y) = (own([0.; 3]), [0.1, -0.3, 0.7], [-0.2, 0.4, 0.5]); let lift = |a, b| Point { lift: [a, b], ..base.clone() }; let none = [0.; 3]; let ps = [lift(x, none), base.clone(), own(x), lift(none, y), own(y), lift(x, y)]; let v = Verts::new();
        let (e, q) = (0.6, [0., 0., 0.7, 0.4]); let h = &modes([0., 1.])[1]; let (mi, mo) = (modes(dir(&q).0), modes(dir(&add(&q, e)).0)); let pairs: Vec<[&M4; 2]> = (0..36).map(|n| [&mi[n / 6], &mo[n % 6]]).collect();
        for rate in [Rate::Cut, Rate::Full] { let mut top = 0f64; let mut same = |x: D, y: D, far: D| { let d = |x: D, y: D| (x.0 - y.0).abs().max((x.1 - y.1).abs()); top = top.max(d(x, far)); assert!(d(x, y) < 1e-9, "{x:?} {y:?}"); };
            for s in three(&v, &ps, rate, h, e, &q, &pairs) { same(s[0], s[2], s[1]); same(s[5], s[2], s[1]); assert!(s[3].0 == s[1].0 && s[3].1 == s[1].1); } for s in four(&v, &ps, rate, h, e, &q, &mi) { same(s[3], s[4], s[1]); same(s[5], s[4], s[1]); assert!(s[0].0 == s[1].0 && s[0].1 == s[1].1); } assert!(top > 1e-2, "{top}"); }
    }
    /// Cubes in the vertices h^3 and h^4: the addition is the vertices of fluct::cubes at the same momenta, the rate with Full is (4 - eta_h) V minus the derivative in the momentum scale, with Cut it is absent; without cubes and in the neighboring state nothing changes.
    #[test]
    fn cubes_in_vertices() {
        let q = fluct::cubes::Cubes { c: [0.3, -0.7, 1.1, 0.4, -0.9, 0.6], b: 1.5, n: 2 }; let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64| b.coef(&b.z.iter().map(|z| a / (1. + z)).collect::<Vec<_>>()); let own = |cubes| crate::own::Own { m: 0.03, wt: -0.02, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.3, c: f(0.1), d: f(0.8), full: true, cubes }.point(1., -0.02); let q2 = fluct::cubes::Cubes { c: [-0.5, 0.2, 0.3, 0.8, 0.1, -0.4], b: 0.8, n: 1 }; let ps = [own(None), own(Some(q)), own(None), own(Some(q2))]; let v = Verts::new();
        let (e, l) = (0.6, [0., 0., 0.7, 0.4]); let h = &modes([0., 1.])[1]; let out = add(&l, e); let (mi, mo) = (modes(dir(&l).0), modes(dir(&out).0)); let pairs: Vec<[&M4; 2]> = (0..36).map(|n| [&mi[n / 6], &mo[n % 6]]).collect();
        let third = |q: &fluct::cubes::Cubes, s: f64, i: &M4, o: &M4| { let k = |k: &V4| k.map(|x| s * x); q.form(&q.wave(h, &k(&[0., 0., 0., e])).soft, &q.wave(o, &k(&out)).soft, &q.wave(i, &k(&l)).soft)[0] }; let fourth = |q: &fluct::cubes::Cubes, s: f64, m: &M4| { let k = |k: V4| k.map(|x| s * x); let w = [q.wave(h, &k([0., 0., 0., e])), q.wave(h, &k([0., 0., 0., -e])), q.wave(m, &k(l.map(|x| -x))), q.wave(m, &k(l))]; q.four([&w[0], &w[1], &w[2], &w[3]])[0] };
        for rate in [Rate::Cut, Rate::Full] { let mut top = 0f64; let mut same = |x: &[D], v: &dyn Fn(&fluct::cubes::Cubes, f64) -> f64| { assert!(x[0].0 == x[2].0 && x[0].1 == x[2].1); for (n, q) in [(1, &q), (3, &q2)] { let v = |s: f64| v(q, s); let (a, s) = (x[n].0 - x[0].0, x[n].1 - x[0].1); let t = 1e-4; let need = if rate == Rate::Cut { 0. } else { 4.3 * v(1.) - (v(1. + t) - v(1. - t)) / (2. * t) }; assert!((a - v(1.)).abs() < 1e-11 && (s - need).abs() < 1e-6, "{a} {} {s} {need}", v(1.)); top = top.max(a.abs()); } }; for (x, [i, o]) in three(&v, &ps, rate, h, e, &l, &pairs).iter().zip(&pairs) { same(x, &|q, s| third(q, s, i, o)); } for (x, m) in four(&v, &ps, rate, h, e, &l, &mi).iter().zip(&mi) { same(x, &|q, s| fourth(q, s, m)); } assert!(top > 1e-2); }
    }
    /// Constant external h: the answer does not depend on the direction of h, that is, it is one and the same for spin 2 and the scalar. It keeps the vertices up to fourth order in h.
    #[test]
    fn isotropy() { let p = toy(); let o = pairs(&Verts::new(), std::slice::from_ref(&p), &[0.2], (Rate::Cut, Legs::All), 0.003, 4, 4, 2)[0]; for k in 0..3 { assert!((o[0][k] - o[1][k]).abs() < 2e-5, "{o:?}"); } }
    /// Solution of 2 z f' + e f = -B and closure: B = B0 + z / (z + Z0) is exact.
    #[test]
    fn equation() { let z = grid(6, TOP); let s = Source { b: z.iter().map(|z| { let z = if *z < 1e-5 { 0. } else { *z }; [[0.3 + z / (z + Z0); 3]; 2] }).collect(), z }; let e = [-0.2, 0.1, 0.3]; let s = s.solved(e); for z in [0.1, 1.3] { let h = 1e-4; let (x, f, y) = (s.at(z - h), s.at(z), s.at(z + h)); for w in 0..2 { for k in 0..3 { let r = z * (y[w][k] - x[w][k]) / h + e[k] * f[w][k] + z / (z + Z0); assert!(r.abs() < 1e-6, "{z} {w} {k}: {r}"); } } } }
    /// Rates: Cut is as in the psicurv loops; Full is against k d_k of the full denominator by difference; beyond the last node C and D are continuous.
    #[test]
    fn rates() {
        let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); let p = crate::own::Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: false, cubes: None }.point(1., -0.029);
        for z in [0.02, 0.9, 3.1] { let (a, b, c) = (still(&p, z, None), line(&p, z, Rate::Full), line(&p, z, Rate::Cut)); for i in 0..2 { assert!((a[i].0 / b[i].0 - 1.).abs() < 1e-10 && a[i].1 == c[i].1); let g = |z: f64| still(&p, z, None)[i].0; let h = 1e-4 * z; let e = -4.13 * g(z) - z * (g(z + h) - g(z - h)) / h; assert!((b[i].1 - e).abs() < 1e-5 * e.abs(), "{z} {i}: {} {e}", b[i].1); } }
        let v = Verts::new(); let s = std::slice::from_ref(&p); let (h, m) = (modes([0., 1.])[5], modes(dir(&[0., 0., 0.5, 0.8]).0)); let at = |x: f64| { let q = [0., 0., 0.5 * x, 0.8 * x]; let o = modes(dir(&add(&q, 0.6 * x)).0); [three(&v, s, Rate::Full, &h, 0.6 * x, &q, &[[&m[4], &o[5]]])[0][0], four(&v, s, Rate::Full, &h, 0.6 * x, &q, &m[5..])[0][0]] }; let (o, a, b) = (at(1.), at(1.001), at(0.999)); for i in 0..2 { let e = 4.13 * o[i].0 - (a[i].0 - b[i].0) / 0.002; assert!(o[i].0.abs() > 1e-4 && (o[i].1 - e).abs() < 1e-5 * (1. + e.abs()), "vertex {i}: {:?} {e}", o[i]); }
        let (a, b) = (line(&p, 323.8, Rate::Full), line(&p, 324.1, Rate::Full)); for i in 0..2 { assert!((a[i].0 / b[i].0 - 1.).abs() < 3e-3); }
    }
    /// Near the edge of the basis C and D are smooth, and the Taylor series everywhere is of the same function.
    #[test]
    fn beyond() {
        let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z).sqrt()).collect::<Vec<_>>()); let p = crate::own::Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: false, cubes: None }.point(1., -0.029);
        for z in [150., 215., 230., 250., 300., 500.] { let h = 0.02; let [a, o, b] = [z - h, z, z + h].map(|z| jets(&p, z)); for i in 0..2 { for k in 0..4 { let e = (b[i][k] - a[i][k]) / (2. * h) / (k + 1) as f64; let x = o[i][k + 1]; assert!((x - e).abs() < 1e-3 * x.abs() + 1e-6 * z.powi(-(k as i32 + 1)), "{z} {i} {k}: {x} {e}"); } } }
        for z in [EDGE[0], EDGE[1], LAST, 324.] { let (a, b) = (jets(&p, z - 1e-7), jets(&p, z + 1e-7)); for i in 0..2 { for k in 0..4 { assert!((a[i][k] - b[i][k]).abs() < 1e-5 * (a[i][k].abs() + 1e-2 * z.powi(-(k as i32))), "{z} {i} {k}: {} {}", a[i][k], b[i][k]); } } }
    }
    /// Set of diagrams without legs on the graviton at p = 0: second derivative in the constant h0 of exact expressions: exchange and tail of phi, Yukawa exchange. Without the vertex with two legs on the field line it does not agree.
    #[test]
    fn complete() {
        let p = toy(); let (q, ep) = ([0., 0., 0.5, 0.8], 0.2); let z = dot(&q, &q); let modes_q = modes(dir(&q).0); let g = line(&p, z, Rate::Cut); let (b, f) = (bose(p.a, ep, z), fermi(p.a, p.eta, z));
        let exp = |a: &M4, c: f64| -> M4 { let (mut s, mut t) = (ID, ID); for n in 1..14 { t = mm(&t, &a.map(|x| c * x / n as f64)); for i in 0..16 { s[i] += t[i]; } } s }; let sum = |a: &M4, x: f64, b: &M4, y: f64| -> M4 { std::array::from_fn(|i| x * a[i] + y * b[i]) };
        for wave in [0, 3, 5] { let h = modes([0., 1.])[wave]; let run = |t: f64| -> [f64; 2] { let mut o = [D(0., 0.); 2]; for (a, m) in modes_q.iter().enumerate() { let g = g[(a == 5) as usize]; let e = 1e-2; let [l, c, r] = [-e, 0., e].map(|e| exp(&sum(&h, t, m, e), -1.)); let d1 = on(&std::array::from_fn(|i| (r[i] - l[i]) / (2. * e)), &q); let d2 = (trace(&r) + trace(&l) - 2. * trace(&c)) / (e * e);
                // line phi: 1 / (q e^{-h0} q + R)
                let (reg, rate) = (1. / b.0 - z, -b.1 / (b.0 * b.0)); let inv = 1. / (dot(&q, &on(&c, &q)) + reg); o[0] = o[0] + g.k(0.125 * d2) + (g * D(inv, -rate * inv * inv)).k(-0.25 * dot(&d1, &d1));
                // Yukawa: V_i S^2 V_j, S^-1 = slash((e^{-h0/2} + r) q)
                let x = |s: f64, k: &V4| -> Two { let (m, h) = ((m, q.map(|x| s * x)), (&h, [0.; 4])); let v = [vertex(&[m], k), vertex(&[m, h], k), vertex(&[m, h, h], k)]; std::array::from_fn(|b| std::array::from_fn(|n| v[0][b][n] + t * v[1][b][n] + 0.5 * t * t * v[2][b][n])) }; let (i, j) = (x(-1., &q), x(1., &[0.; 4])); let (r, rd) = (1. / (z * f.0) - 1., -f.1 / (z * f.0 * f.0)); let v = on(&sum(&exp(&h, -0.5 * t), 1., &ID, r), &q); let i2 = 1. / dot(&v, &v); o[1] = o[1] + (g * D(i2, -2. * i2 * i2 * rd * dot(&v, &q))).k(0.5 * (0..2).map(|s| qm(&i[s], &j[1 - s])[0]).sum::<f64>()); } [o[0].1, o[1].1] };
            let e = 0.02; let (l, c, r) = (run(-e), run(0.), run(e)); let s = Loop::new(&Verts::new(), std::slice::from_ref(&p), &[ep], Rate::Cut, wave, 0., &q).sum(false, Legs::All)[0].map(|x| x.1); for (k, s) in [s[2], s[0]].into_iter().enumerate() { let d = (l[k] + r[k] - 2. * c[k]) / (e * e); assert!((s - d).abs() < 2e-3 * (1. + d.abs()), "wave {wave}, {k}: {s} {d}"); } }
    }
    /// Without external legs: exchange at zero momentum.
    #[test]
    fn no_legs() { let p = toy(); let o = pairs(&Verts::new(), std::slice::from_ref(&p), &[0.2], (Rate::Cut, Legs::All), -1., 8, 8, 2)[0][1]; let none = [crate::form::Form(vec![0.]), crate::form::Form(vec![0.])]; let e = crate::form::direct(&p, &none, &|_| 1., 8); let f = crate::phi::shift(&p, 0.2, &none, &|_| 1., 8); println!("{o:?} {e:?} {f}"); let d = dimensions(&Verts::new(), std::slice::from_ref(&p), Rate::Cut, (8, 8), 2)[0]; let ep = crate::phi::dimension(&p, &none, &|_| 1.); let g = crate::form::slope(&p, &none, ep, &|_| 1.); for (x, y) in d.iter().zip([g[0], ep, g[1]]) { assert!((x - y).abs() < 1e-6, "{d:?} {g:?} {ep}"); } for (x, y) in o.iter().zip([e[1], e[0], f]) { assert!((x - y).abs() < 1e-7, "{o:?} {e:?} {f}"); } }
}
