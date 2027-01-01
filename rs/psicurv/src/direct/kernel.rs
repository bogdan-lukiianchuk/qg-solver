//! Vertex sources with corrected vertices and field lines inside loops. The corrections enter a loop as factors, so the vertices and graviton lines are computed once (Kernel), and each set of corrections is a weighted sum of ready parts (Key).
use super::{single::*, *};
/// Corrections at a given z: vertex with one h - A (ψ at s = 0), R (phi), Along and Across (ψ in order s, scalar), Shear (same, spin 2), Mass (Yukawa with one h); with two h relative to the tree one - TWO + 2 (scalar) + (phi); fields - Z_ψ - 1, Z_phi - 1, Y - 1, z zeta_ψ'; Yukawa with two h - PAIR + (scalar); z Z_phi' and z^2 Z_phi'' - SLOPE, computed by Table.
pub const A: usize = 0; pub const R: usize = 1; pub const ALONG: usize = 2; pub const ACROSS: usize = 3; pub const SHEAR: usize = 4; pub const MASS: usize = 5; pub const TWO: usize = 6; pub const ZP: usize = 10; pub const ZF: usize = 11; pub const YUK: usize = 12; pub const BEND: usize = 13;
pub const PAIR: usize = 14; pub const SLOPE: usize = 16; pub const WORN: usize = 18;
pub type Shapes = [f64; WORN];
/// Correction of a vertex with two h whose leg momenta differ (the exact function depends on three numbers). Simple closures - f at the z of the graviton inside the loop, of the external leg, the larger one, the geometric mean. Limits(n) respects the exact limits: opposite momenta - f(z); one leg slow - a constant h is removed by a change of coordinates, leaving a vertex with one fast h (without the term with its derivative in z). Between them - in the field momentum and fractions z^n; the same for vertices with three and four h.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum At { Inner, Outer, Max, Mean, Limits(i32) }
/// What is corrected inside loops. Exact as s -> 0: ends (order s at the ends without external legs, Mass and Shear) and field (Z and Y on the field line, in first order). Closures: two - vertices with two h of different momenta, line - vertices with an external leg on the field line.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Rule { pub one: bool, pub two: Option<At>, pub line: bool, pub ends: bool, pub field: bool, /** corrections also in the loops of fields without h, and in the constant f33(0) */ pub own: bool, /** Yukawa with two h */ pub pair: bool, /** the remainder of the vertex with one h on the field line does not depend on the field momentum */ pub flat: bool, /** added term to each h^3 vertex on the graviton line, fraction */ pub cubic: f64, /** trial: above this z the corrections are constant */ pub hold: f64, /** trial: corrections inside loops multiplied by a number */ pub scale: f64 }
/// The former Dress approximation.
pub const ROUGH: Rule = Rule { one: true, two: Some(At::Inner), line: true, ends: false, field: false, own: false, pair: false, flat: false, cubic: 0., hold: f64::INFINITY, scale: 1. };
pub const FULL: Rule = Rule { ends: true, field: true, two: Some(At::Limits(2)), own: true, pair: true, ..ROUGH };
impl Rule { /** corrections at z including the trials hold and scale */ pub fn held(&self, z: f64, f: &dyn Fn(f64) -> Shapes) -> Shapes { let mut o = f(z.min(self.hold)).map(|x| x * self.scale); if z > self.hold { o[BEND] = 0.; } o } }
/// Table of corrections in u = z / (z + Z0), linear between nodes; above the top - the value at it.
pub struct Table { t: Vec<Shapes>, top: f64 }
impl Table {
    const N: usize = 400;
    pub fn new(top: f64, f: &dyn Fn(f64) -> Shapes) -> Table {
        let h = top / (top + Z0) / Self::N as f64; let mut t: Vec<Shapes> = (0..=Self::N).map(|i| { let u = i as f64 * h; f(Z0 * u / (1. - u)) }).collect();
        // z d/dz = u (1 - u) d/du
        let slope = |x: Vec<f64>| -> Vec<f64> { (0..=Self::N).map(|i| { let (a, b) = (i.saturating_sub(1), (i + 1).min(Self::N)); let u = i as f64 * h; u * (1. - u) * (x[b] - x[a]) / ((b - a) as f64 * h) }).collect() }; let one = slope(t.iter().map(|t| t[ZF]).collect()); let two = slope(one.clone()); for (t, (a, b)) in t.iter_mut().zip(one.iter().zip(two)) { t[SLOPE] = *a; t[SLOPE + 1] = b - a; } Table { t, top }
    }

    pub fn at(&self, z: f64) -> Shapes { let x = (z / (z + Z0) * (self.top + Z0) / self.top * Self::N as f64).min(Self::N as f64); let i = (x as usize).min(Self::N - 1); let x = x - i as f64; let (a, b) = (&self.t[i], &self.t[i + 1]); std::array::from_fn(|k| a[k] + x * (b[k] - a[k])) }
}
/// Fraction of the fast leg: z = a against b.
pub fn share(a: f64, b: f64, n: i32) -> f64 { let of = |x: f64| match n { 1 => x, 2 => x * x, 4 => (x * x) * (x * x), _ => x.powi(n) }; let (a, b) = (of(a), of(b)); a / (a + b).max(1e-300) }
/// Closeness of the momenta of two legs to opposite.
fn apart(a: f64, b: f64, out: f64) -> f64 { (1. - out / a.max(b)).clamp(0., 1.) }
/// Two legs with z = a, b and corrections x, y, f at opposite ones; the field carries z = out.
fn pair((a, b, out): (f64, f64, f64), f: f64, x: f64, y: f64, n: i32) -> f64 { let t = apart(a, b, out); let w = share(a, b, n); t * f + (1. - t) * (w * x + (1. - w) * y) }
/// Correction of the vertex with one fast h when the second is constant: scalar - A or R; for spin 2, after the change of coordinates only a transverse added term to the momentum remains, that is a change of coordinates, and its factor is the field Z.
fn one(s: &Shapes, scalar: bool, k: usize) -> f64 { if scalar { s[[A, R][k]] } else { s[ZP + k] } }
fn scalar(e: End) -> bool { matches!(e, End::S0 | End::S1 | End::S2 | End::Along | End::Across | End::Mass) }
/// Addition to the field index at the loop exit of the vertex with one h: there the field leaves with momentum p, not slow.
const OUT: i8 = 8;
/// Corrections at one point: at momenta q + n p, at p and at the z of the vertex with two h.
#[derive(Clone)]
struct Spot { at: [Shapes; 3], ext: Shapes, two: [Shapes; 3], z: [f64; 3], p: f64, kind: Kind }
impl Spot {
    fn new(t: &Table, r: &Rule, q: &[f64; 2], l: f64, kind: Kind) -> Spot { let z = [-1., 0., 1.].map(|n| q[0] * q[0] + (q[1] + n * l).powi(2)); let (at, ext) = (z.map(|z| t.at(z)), t.at(l * l)); let p = l * l; let two = match r.two { _ if kind == Kind::Own => at, Some(At::Outer) => [ext; 3], Some(At::Max) => z.map(|z| t.at(z.max(p))), Some(At::Mean | At::Limits(_)) => z.map(|z| t.at((z * p).sqrt())), _ => at }; Spot { at, ext, two, z, p, kind } }
    /// The same point (mirror - with reversed q) for the loop of fields without h.
    fn own(&self, mirror: bool) -> Spot { let (mut at, mut z) = (self.at, self.z); if mirror { at.reverse(); z.reverse(); } Spot { at, ext: self.ext, two: at, z, p: self.p, kind: Kind::Own } }
    /// Vertex with one h (z = h, correction x at a slow field) on the field line between momenta with z = a, b: the part set by Z alone, - [F(b) - F(a)] / (b - a), F = z Z, is exact for slow h; the remainder x - Z(h) is exact for a slow field, and further decays with the smaller of a and b (or is constant, Rule::flat). Ball-Chiu construction.
    fn along_line(r: &Rule, m: i32, k: usize, (a, b): ((f64, &Shapes), (f64, &Shapes)), (h, s): (f64, &Shapes), x: f64) -> f64 {
        if !r.field { return x * share(h, a.0.min(b.0), m); } let i = ZP + k; let (za, zb) = (a.1[i], b.1[i]); let d = b.0 - a.0; let own = if d.abs() < 1e-6 * (a.0 + b.0) { 0.5 * (za + zb) } else { (b.0 * zb - a.0 * za) / d }; own + (x - s[i]) * if r.flat { 1. } else { share(h, a.0.min(b.0), m) }
    }
    /// Field without h with momentum p, a vertex with one h whose correction at a slow field is x.
    fn field(&self, r: &Rule, k: usize, x: f64) -> f64 { let Some(At::Limits(m)) = r.two else { return x }; Self::along_line(r, m, k, ((self.p, &self.ext), (self.z[2], &self.at[2])), (self.z[1], &self.at[1]), x) }
    /// The same for the vertex with two opposite h. Slow ones: F(s e^{-h} s) in second order in h, F = z Z; for phi F' + (z F'' / 3), where 1/3 is the average of (s h s)^2 / (z s h h s) over directions; for ψ the derivative of Z is small, Z is used.
    fn field_two(&self, r: &Rule, k: usize, x: f64) -> f64 { let Some(At::Limits(m)) = r.two else { return x }; let w = share(self.z[1], self.p, m); w * x + if r.field { (1. - w) * (self.ext[ZP + k] + if k == 1 { let (a, b) = (self.ext[SLOPE], self.ext[SLOPE + 1]); a + (2. * a + b) / 3. } else { 0. }) } else { 0. } }
    /// For the Yukawa with h: a slow graviton does not couple to it.
    fn fast(&self, r: &Rule) -> f64 { match r.two { Some(At::Limits(m)) if self.kind == Kind::Own => share(self.z[1], self.p, m), _ => 1. } }
    fn limits(&self, r: &Rule) -> Option<i32> { if let (Some(At::Limits(n)), false) = (r.two, self.kind == Kind::Own) { Some(n) } else { None } }
    /// Factor of a graviton line end; field - index n of the field momentum next to it, wave - external mode (0 - spin 2), k = 0 - ψ and Yukawa, 1 - phi.
    fn end(&self, (n, e): (i8, End), field: i8, r: &Rule, wave: usize, k: usize) -> f64 {
        let on = |b: bool, x: f64| if b { 1. + x } else { 1. }; let limits = self.limits(r); let ext = wave == 1; let one = |s: &Shapes, scalar: bool| one(s, scalar, k); let two = |s: &Shapes, scalar: bool| s[TWO + 2 * scalar as usize + k];
         let n = (n + 1) as usize; let s = &self.at[n]; let (field, out) = if field > OUT - 2 { (field - OUT, true) } else { (field, false) }; match (e, limits) {
            (End::T0 | End::S0, Some(m)) if out => { let f = (field + 1) as usize; let x = if e == End::T0 { if r.ends && k == 0 { s[SHEAR] } else { 0. } } else if r.one { s[A + k] } else { 0. }; 1. + Self::along_line(r, m, k, ((self.z[f], &self.at[f]), (self.p, &self.ext)), (self.z[n], s), x) }
            (End::T1 | End::S1, Some(m)) => { let i = scalar(e); 1. + pair((self.z[n], self.p, self.z[(field + 1) as usize]), 0.5 * (two(&self.two[n], i) + two(&self.two[n], ext)), one(s, i), one(&self.ext, ext), m) }
            (End::T2 | End::S2, Some(m)) => { let w = share(self.z[n], self.p, m); 1. + w * one(s, scalar(e)) + (1. - w) * two(&self.ext, ext) }
            (End::T1 | End::S1, None) => on(r.two.is_some(), two(&self.two[n], scalar(e))), (End::T2 | End::S2, None) => 1.,
            (End::T0 | End::S0, _) if self.kind == Kind::Own => 1. + self.field(r, k, if e == End::T0 { if r.ends && k == 0 { s[SHEAR] } else { 0. } } else if r.one { s[A + k] } else { 0. }),
            (End::T0, _) => on(r.ends && k == 0, s[SHEAR]), (End::S0, _) => on(r.one, s[A + k]), (End::Along, _) => if r.ends { 1. + s[ALONG] } else { on(r.one, s[A]) }, (End::Across, _) => if r.ends { 1. + s[ACROSS] } else { on(r.one, s[A]) }, (End::Shear, _) => on(r.ends, s[SHEAR]), (End::Mass, _) => if r.ends { s[MASS] * self.fast(r) } else { 0. },
            // a constant h does not couple to the Yukawa, so the fraction is only that of closeness to opposite momenta
            (End::MassT | End::MassS, _) => if r.pair { let w = limits.map_or(1., |_| apart(self.z[n], self.p, self.z[(field + 1) as usize])); w * 0.5 * (self.two[n][PAIR + (e == End::MassS) as usize] + self.two[n][PAIR + ext as usize]) } else { 0. } }
    }
    /// The middle part of the diagram, shared by many parts: the factor of the vertices on the field line and the same for the LineMass parts - the Yukawa in one of them.
    fn middle(&self, (line, [last, first, mid]): (u8, [i8; 3]), r: &Rule, wave: usize, k: usize) -> [f64; 2] {
        let on = |b: bool, x: f64| if b { 1. + x } else { 1. }; let limits = self.limits(r); let ext = wave == 1; let two = self.ext[TWO + 2 * ext as usize + k]; let old = if ext { on(r.line && r.one, self.ext[A + k]) } else { on(r.line && r.ends && k == 0, self.ext[SHEAR]) };
        // vertex on the field line between links a and b: a slow leg - Z(k^2) of the field, a fast one - the vertex with a slow field; slow - fraction of the latter
        let slow = |a: i8, b: i8| limits.map_or(1., |m| { let k = self.z[(a + 1) as usize].max(self.z[(b + 1) as usize]); 1. - share(k, self.p, m) }); let link = |a: i8, b: i8, v: f64| { let w = slow(a, b); w * v + if r.field { (1. - w) * 0.5 * (self.at[(a + 1) as usize][ZP + k] + self.at[(b + 1) as usize][ZP + k]) } else { 0. } }; let one_line = |a: i8, b: i8, m: i32| { let at = |n: i8| (self.z[(n + 1) as usize], &self.at[(n + 1) as usize]); Self::along_line(r, m, k, (at(a), at(b)), (self.p, &self.ext), old - 1.) };
        let whole = match (line, limits) { (0, _) => 1., (1, None) => old, (2, None) => old * old, (1, Some(m)) => 1. + one_line(first, last, m), (2, Some(m)) => (1. + one_line(first, mid, m)) * (1. + one_line(mid, last, m)), (_, None) => on(r.two.is_some() && r.line, two), _ => 1. + link(first, last, if r.line { two } else { 0. }) };
        let mass = if line == 3 { if r.pair { self.ext[PAIR + ext as usize] * slow(first, last) } else { 0. } } else if r.ends && r.line && ext { self.ext[MASS] * match line { 1 => slow(first, last), 2 => old * 0.5 * (slow(first, mid) + slow(mid, last)), _ => 0. } } else { 0. };
        [whole, mass]
    }
    /// Factor of a part; ei, ej - of its ends, line, mass - of the middle.
    fn weight(&self, key: &Key, [ei, ej]: [f64; 2], [line, mass]: [f64; 2], r: &Rule, wave: usize, k: usize) -> f64 {
        let grav = 1. + r.cubic * key.grav as f64; let whole = ei * ej * line * grav; let part = |n: i8, i: usize| if r.field { self.at[(n + 1) as usize][i] * whole } else { 0. };
        match key.form { Form::Whole => return whole, Form::LineMass => return ei * ej * grav * mass, Form::Zeta(n) => return part(n, ZP + k), Form::Bend(n) => return part(n, BEND), Form::Yuk(n) => return part(n, YUK), Form::Tail | Form::Pair | Form::PairMass => {} }
        let limits = self.limits(r); let ext = wave == 1; let one = |s: &Shapes, scalar: bool| one(s, scalar, k); let two = |s: &Shapes, scalar: bool| s[TWO + 2 * scalar as usize + k]; let (a, b) = ((key.i.0 + 1) as usize, (key.j.0 + 1) as usize); let (x, y) = (scalar(key.i.1), scalar(key.j.1));
        match (key.form, limits) { (Form::Tail, None) if self.kind == Kind::Own => 1. + self.field_two(r, k, if r.two.is_some() { two(&self.two[a], x) } else { 0. }), (Form::Tail, None) => grav, (Form::Pair, None) if self.kind == Kind::Own => 1. + self.field_two(r, k, ei - 1.), (Form::Pair, None) => 0.5 * (ei + ej) * grav,
            // the inner legs are almost opposite (f at their momentum, not at the average with the external one); if the fast one is external, the vertex with one h keeps it, and the hh vertices keep both external ones
            (Form::Tail, Some(m)) => { let w = share((self.z[a] * self.z[b]).sqrt(), self.p, m); let fast = if self.kind == Kind::One { one(&self.ext, ext) } else { two(&self.ext, ext) }; grav * (1. + w * 0.5 * (two(&self.at[a], x) + two(&self.at[b], y)) + (1. - w) * fast) }
            (Form::Pair, Some(m)) => grav * (1. + pair((self.z[a], self.z[b], self.p),  0.5 * (two(&self.at[a], x) + two(&self.at[b], y)), one(&self.at[a], x), one(&self.at[b], y), m)),
            _ => if r.pair { let i = |e: End| PAIR + scalar(e) as usize; grav * self.fast(r) * limits.map_or(1., |_| apart(self.z[a], self.z[b], self.p)) * { let of = |n: usize| if limits.is_some() { &self.at[n] } else { &self.two[n] }; 0.5 * (of(a)[i(key.i.1)] + of(b)[i(key.j.1)]) } } else { 0. } }
    }
}
/// Corrections of the vertex "slow field, external h(p), internal h(q)": [Yukawa at tr(h h'), ψ, phi].
pub(super) fn pair_end(t: &Table, r: &Rule, q: &[f64; 2], l: f64, scalar_p: bool, scalar_q: bool) -> [f64; 3] { let s = Spot::new(t, r, q, l, Kind::Two); let (e, m) = if scalar_q { (End::S1, End::MassS) } else { (End::T1, End::MassT) }; let w = scalar_p as usize; [s.end((0, m), 1, r, w, 0), s.end((0, e), 1, r, w, 0) - 1., s.end((0, e), 1, r, w, 1) - 1.] }
/// What a node computes: vertex with two h, with one, fields without h.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind { Two, One, Own }
/// Loop parts at one leg momentum: points q (across p, along p), d-tilde at field eta 0 and the factor of eta (ψ - for the Yukawa and ψ, phi - for phi): N quantities. At a point, quantity by quantity: the values of the parts where the quantity is not zero, and the factors of the same parts.
#[derive(Clone)]
struct Node<const N: usize> { l: f64, wave: usize, kind: Kind, q: Vec<[f64; 2]>, keys: Vec<Key>, /** distinct ends and middles, and the end and middle indices of each key */ ends: Vec<((i8, End), i8)>, middles: Vec<(u8, [i8; 3])>, of: Vec<[usize; 3]>, /** indices of the keys where the quantity is not zero */ cols: [Vec<u16>; N], v: Vec<f64> }
/// Sets of eta from which the value and the factors are taken: (eta_ψ, eta_phi).
const SETS: [(f64, f64); 3] = [(0., 0.), (1., 0.), (0., 1.)];
/// Indices of distinct keys in order of appearance: an open-addressing table over Key::code, holding index + 1.
#[derive(Default)]
struct Codes { list: Vec<u64>, slots: Vec<u16> }
impl Codes {
    fn slot(&self, c: u64) -> usize { let mask = self.slots.len() - 1; let mut i = (c.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40) as usize & mask; while self.slots[i] != 0 && self.list[self.slots[i] as usize - 1] != c { i = (i + 1) & mask; } i }
    /// Index of the key; a new one gets list.len() as it was before the call.
    fn place(&mut self, c: u64) -> usize {
        if 2 * self.list.len() >= self.slots.len() { let n = (2 * self.slots.len()).max(256); assert!(n <= 1 << 16); self.slots = vec![0; n]; for k in 0..self.list.len() { let i = self.slot(self.list[k]); self.slots[i] = k as u16 + 1; } }
        let i = self.slot(c); if self.slots[i] == 0 { self.list.push(c); self.slots[i] = self.list.len() as u16; } self.slots[i] as usize - 1
    }
}
/// Collects the parts of one point: identical keys are added. The accumulated values per part and the indices of their keys.
#[derive(Default)]
struct Pile<const N: usize>(Vec<(Key, [[f64; N]; 2])>, Codes);
impl<const N: usize> Pile<N> {
    /// x - the quantities at three sets, phi - which of them belong to phi.
    fn put(&mut self, key: Key, x: &[[f64; N]; 3], w: f64, phi: &dyn Fn(usize) -> bool) { let i = self.1.place(key.code()); if i == self.0.len() { self.0.push((key, [[0.; N]; 2])); } let o = &mut self.0[i].1; for k in 0..N { o[0][k] += w * x[0][k]; o[1][k] += w * (x[1 + phi(k) as usize][k] - x[0][k]); } }
}
impl<const N: usize> Node<N> {
    fn gather(l: f64, wave: usize, kind: Kind, pts: &[(V4, f64)], piles: Vec<Pile<N>>) -> Node<N> { let mut o = Node { l, wave, kind, q: pts.iter().map(|p| [p.0[2], p.0[3]]).collect(), keys: vec![], ends: vec![], middles: vec![], of: vec![], cols: std::array::from_fn(|_| vec![]), v: vec![] };
        let mut all = Codes::default(); let mut live: Vec<[bool; N]> = vec![]; let mut at: Vec<u16> = vec![]; for p in &piles { for ((key, v), c) in p.0.iter().zip(&p.1.list) { let k = all.place(*c); if k == o.keys.len() { o.keys.push(*key); live.push([false; N]); } at.push(k as u16); for n in 0..N { live[k][n] |= v[0][n] != 0. || v[1][n] != 0.; } } }
        // place of quantity n of part k in the point row
        let mut place = vec![[usize::MAX; N]; o.keys.len()]; let mut width = 0; for n in 0..N { o.cols[n] = (0..o.keys.len()).filter(|k| live[*k][n]).map(|k| k as u16).collect(); for (i, k) in o.cols[n].iter().enumerate() { place[*k as usize][n] = width + i; } width += 2 * o.cols[n].len(); }
        o.v = vec![0.; width * pts.len()]; let mut at = at.iter(); for (row, p) in o.v.chunks_mut(width.max(1)).zip(&piles) { for ((_, v), k) in p.0.iter().zip(&mut at) { for (n, i) in place[*k as usize].iter().enumerate() { if *i != usize::MAX { row[*i] = v[0][n]; row[*i + o.cols[n].len()] = v[1][n]; } } } }
         for key in &o.keys { let mut put = |e: ((i8, End), i8)| o.ends.iter().position(|x| *x == e).unwrap_or_else(|| { o.ends.push(e); o.ends.len() - 1 }); let of = [put((key.i, key.field[0] + if kind == Kind::One { OUT } else { 0 })), put((key.j, key.field[1]))]; let mid = (key.line, key.field); let mid = o.middles.iter().position(|x| *x == mid).unwrap_or_else(|| { o.middles.push(mid); o.middles.len() - 1 }); o.of.push([of[0], of[1], mid]); } o }
    /// These parts plus the sum c (b - these) over the list. The keys are the same for all; a quantity that is exactly zero in any of them is skipped in its columns, so the columns are common to all.
    fn plus(&self, more: Vec<(&Node<N>, f64)>) -> Node<N> {
        let own = 1. - more.iter().map(|x| x.1).sum::<f64>(); let all: Vec<(&Node<N>, f64)> = std::iter::once((self, own)).chain(more).collect(); assert!(all.iter().all(|(b, _)| b.keys == self.keys && b.q == self.q), "kernel parts differ"); let m = self.keys.len(); let mut o = self.clone(); let mut place = vec![[0; N]; m]; let mut width = 0;
        for n in 0..N { let mut on = vec![false; m]; for (b, _) in &all { for c in &b.cols[n] { on[*c as usize] = true; } } o.cols[n] = (0..m).filter(|k| on[*k]).map(|k| k as u16).collect(); for (i, k) in o.cols[n].iter().enumerate() { place[*k as usize][n] = width + i; } width += 2 * o.cols[n].len(); }
        o.v = vec![0.; width * self.q.len()]; for (b, c) in &all { let mut to = vec![]; for n in 0..N { for e in 0..2 { to.extend(b.cols[n].iter().map(|k| place[*k as usize][n] + e * o.cols[n].len())); } } for (o, b) in o.v.chunks_mut(width.max(1)).zip(b.v.chunks(to.len().max(1))) { for (i, b) in to.iter().zip(b) { o[*i] += c * b; } } } o
    }
    /// [at eta = 0, factor][quantity]; phi - which of the quantities belong to phi.
    fn sum(&self, t: Option<(&Table, &Rule)>, phi: &dyn Fn(usize) -> bool) -> [[f64; N]; 2] { total(&self.points(t, phi)) }
    /// The same over the points q.
    fn points(&self, t: Option<(&Table, &Rule)>, phi: &dyn Fn(usize) -> bool) -> Vec<[[f64; N]; 2]> { let s = self.spots(t); self.at(t.map(|t| (&s[..], t.1)), phi) }
    /// Corrections at all points q: they depend only on the points, l and kind, so nodes with the same points need them once.
    fn spots(&self, t: Option<(&Table, &Rule)>) -> Vec<Spot> { t.map_or(vec![], |(t, r)| self.q.iter().map(|q| Spot::new(t, r, q, self.l, self.kind)).collect()) }
    /// points from ready spots.
    fn at(&self, t: Option<(&[Spot], &Rule)>, phi: &dyn Fn(usize) -> bool) -> Vec<[[f64; N]; 2]> {
        let mut o = vec![[[0.; N]; 2]; self.q.len()]; let mut w: Vec<[f64; 2]> = self.keys.iter().map(|k| [bare(k); 2]).collect(); let width = self.v.len() / self.q.len().max(1); let mut line = vec![0.; self.keys.len()]; let need: [Vec<usize>; 2] = [false, true].map(|f| (0..self.keys.len()).filter(|k| (0..N).any(|n| phi(n) == f && self.cols[n].contains(&(*k as u16)))).collect()); // for most parts the factor is a product of the ends, the middle, the h^3 vertices and the correction on the link: factor indices in small tables; the rest is weight
        let (stems, plain, other): (Vec<[usize; 4]>, Vec<[usize; 3]>, Vec<(usize, usize)>) = { let (mut a, mut b, mut stems, mut seen) = (vec![], vec![], vec![], std::collections::HashMap::new()); if t.is_some() { for (k, need) in need.iter().enumerate() { for &n in need { let [i, j, m] = self.of[n]; let (slot, mass) = match self.keys[n].form { Form::Whole => (0, 0), Form::LineMass => (0, 1), Form::Zeta(x) => (1 + (x + 1) as usize, 0), Form::Bend(x) => (4 + (x + 1) as usize, 0), Form::Yuk(x) => (7 + (x + 1) as usize, 0), Form::Tail | Form::Pair | Form::PairMass => { b.push((n, k)); continue; } }; let stem = [2 * i + k, 2 * j + k, 4 * m + 2 * k + mass, self.keys[n].grav as usize]; let at = *seen.entry(stem).or_insert_with(|| { stems.push(stem); stems.len() - 1 }); a.push([2 * n + k, at, 10 * k + slot]); } } } (stems, a, b) };
        // ψ and the Yukawa coupling on one side and phi on the other do not need all ends and middles
        let mut used = (vec![[false; 2]; self.ends.len()], vec![[false; 2]; self.middles.len()]); for &(n, k) in need.iter().enumerate().flat_map(|(k, n)| n.iter().map(move |n| (*n, k))).collect::<Vec<_>>().iter() { let [i, j, m] = self.of[n]; used.0[i][k] = true; used.0[j][k] = true; used.1[m][k] = true; } let mut stem = vec![0.; stems.len()];
        let mut ends = vec![[0.; 2]; self.ends.len()]; let mut middles = vec![[[0.; 2]; 2]; self.middles.len()];
        for (i, o) in o.iter_mut().enumerate() { if let Some((s, r)) = t { let s = &s[i]; for k in 0..2 { for ((x, (e, field)), on) in ends.iter_mut().zip(&self.ends).zip(&used.0) { if on[k] { x[k] = s.end(*e, *field, r, self.wave, k); } } for ((x, m), on) in middles.iter_mut().zip(&self.middles).zip(&used.1) { if on[k] { x[k] = s.middle(*m, r, self.wave, k); } } } let mut slot = [0.; 20]; for k in 0..2 { slot[10 * k] = 1.; if r.field { for n in 0..3 { slot[10 * k + 1 + n] = s.at[n][ZP + k]; slot[10 * k + 4 + n] = s.at[n][BEND]; slot[10 * k + 7 + n] = s.at[n][YUK]; } } }
                let (out, e, m) = (w.as_flattened_mut(), ends.as_flattened(), middles.as_flattened().as_flattened()); for (o, &[i, j, x, g]) in stem.iter_mut().zip(&stems) { *o = e[i] * e[j] * m[x] * (1. + r.cubic * g as f64); } for &[n, x, f] in &plain { out[n] = stem[x] * slot[f]; }
                for &(n, k) in &other { let [i, j, m] = self.of[n]; w[n][k] = s.weight(&self.keys[n], [ends[i][k], ends[j][k]], middles[m][k], r, self.wave, k); } }
            let mut v = &self.v[i * width..(i + 1) * width]; for (n, cols) in self.cols.iter().enumerate() { let m = cols.len(); let k = phi(n) as usize; for (x, c) in line.iter_mut().zip(cols) { *x = w[*c as usize][k]; } for o in o.iter_mut() { o[n] = weighted(&line[..m], &v[..m]); v = &v[m..]; } } } o
    }
}
fn total<const N: usize>(p: &[[[f64; N]; 2]]) -> [[f64; N]; 2] { let mut o = [[0.; N]; 2]; for x in p { for e in 0..2 { for n in 0..N { o[e][n] += x[e][n]; } } } o }
/// Sum of products.
fn weighted(a: &[f64], b: &[f64]) -> f64 { let mut s = [0.; 8]; let (x, y) = (a.chunks_exact(8), b.chunks_exact(8)); let rest = x.remainder().iter().zip(y.remainder()).map(|(a, b)| a * b).sum::<f64>(); for (a, b) in x.zip(y) { for i in 0..8 { s[i] += a[i] * b[i]; } } rest + s.iter().sum::<f64>() }
/// Factor without corrections.
fn bare(key: &Key) -> f64 { if [key.i.1, key.j.1].iter().any(|e| matches!(e, End::Mass | End::MassT | End::MassS)) || !matches!(key.form, Form::Whole | Form::Tail | Form::Pair) { 0. } else { 1. } }
/// Exact limit p -> 0 over the points q: vertex with one h = field + loop with first (Loop::firm) on the graviton line; with two - (field + 2 first) / 16 or / 4 + second without the arrangement line, where both legs are on the graviton and the h^3 and h^4 vertices are the real ones. The common added term from the exponential parametrization of the metric contains no corrections and cancels in the difference with the sum without corrections.
#[derive(Clone)]
struct Still { /** point weights */ w: Vec<f64>, first: Node<PARTS>, second: Node<3>, line: Node<3>, /** field at p = 0 */ field: Node<3>, state: Point, /** sum of the parts of the vertex with two h: spin 2, scalar */ two: [Node<3>; 2], /** first and second are the loops themselves, not rates: constants at p = 0 */ held: (Node<PARTS>, Node<3>), /** exact minus the sum of parts without corrections */ bare: Vec<Lack> }
/// Even and odd products of gamma with rates: [value, rate]; blocks - top, bottom.
type Pair = [Two; 2];
fn by(f: &dyn Fn(&Two, &Two) -> Two, a: &Pair, b: &Pair) -> Pair { let (x, y) = (f(&a[1], &b[0]), f(&a[0], &b[1])); [f(&a[0], &b[0]), std::array::from_fn(|i| std::array::from_fn(|k| x[i][k] + y[i][k]))] }
fn plus(a: &Pair, b: &Pair, c: f64) -> Pair { std::array::from_fn(|n| std::array::from_fn(|i| std::array::from_fn(|k| a[n][i][k] + c * b[n][i][k]))) }
fn upper(e: &Two, o: &Two) -> Two { [qm(&e[0], &o[0]), qm(&e[1], &o[1])] }
fn even(a: &Two, b: &Two) -> Two { upper(a, b) }
/// The regulator of matter lines after a change of coordinates depends on a constant h0 = h by itself: R(k + ½ h0 k); the gauge part v = q xi + xi q of the modes and the rotation of ψ from the symmetric tetrad attach to it too. The vertex with v + rotation equals -[Gamma(k) T - T' Gamma(s)], T = xi s + ¼ W_ab gamma_a gamma_b (Ward identity), so they are exact as well. Returns how much this adds at point q: [at eta 0, factor][with one h relative to the tree one: ψ, phi; second derivative in h0: ψ, phi, Yukawa]. Terms without vertex corrections are omitted: they cancel in the difference.
fn inner(p: &Point, h: &M4, q: &V4, c: &Shapes, r: &Rule) -> [[f64; 5]; 2] { let mut o = inner_by(p, h, q, c, r, &zero::ALL, [([0.; 2], true), ([1.; 2], true)]); for i in 0..5 { o[1][i] -= o[0][i]; } o }
/// The same without vertex corrections: [the loop itself, rate] at field eta (ψ, phi).
pub(super) fn inner_value(p: &Point, h: &M4, q: &V4, share: &zero::Share, e: [f64; 2]) -> [[f64; 5]; 2] { inner_by(p, h, q, &[0.; WORN], &ROUGH, share, [(e, false), (e, true)]) }
/// rows - field eta (ψ, phi) and what is needed: the rate or the loop itself. share.matter - share of the field regulator and of what attaches to it.
#[allow(clippy::too_many_arguments)]
fn inner_by<const N: usize>(p: &Point, h: &M4, q: &V4, c: &Shapes, r: &Rule, share: &zero::Share, rows: [([f64; 2], bool); N]) -> [[f64; 5]; N] {
    let z = dot(q, q); if z > 6. { return [[0.; 5]; N]; } // R is below 1e-15
    let on_ = |b: bool, x: f64| if b { x } else { 0. }; let (av, rv, sh, zp, zf, bend) = (on_(r.one, c[A]), on_(r.one, c[R]), on_(r.ends, c[SHEAR]), on_(r.field, c[ZP]), on_(r.field, c[ZF]), on_(r.field, c[BEND])); let (mass, yk) = (on_(r.ends, c[MASS]), on_(r.field, c[YUK])); let (al, ac) = if r.ends { (c[ALONG], c[ACROSS]) } else { (av, av) };
    let len = z.sqrt(); let u = q.map(|x| x / len); let hu = on(h, &u); let nu = dot(&u, &hu); let c0 = (4f64 / 3.).sqrt(); let sigma = 0.75 * c0; let m = modes(dir(q).0); let stiff = stiff(p, h, q, &m, share); let g = line(p, z, Rate::Full); let a = crate::point::matter(p.a); let mut out = [[0.; 5]; N]; let (tau, l) = (2e-3, 1e-3 * len.min(1.)); let gam: [Two; 4] = std::array::from_fn(|i| slash(&AXES4[i]));
    for (n, ([eta, eta_f], rate)) in rows.into_iter().enumerate() { let pick = |x: D| if rate { x.1 } else { x.0 }; for (i, m) in m.iter().enumerate() { let scalar = i == 5;
        let xi: V4 = if scalar { std::array::from_fn(|k| 0.5 * c0 * (hu[k] - nu * u[k]) / len) } else { on(m, &hu).map(|x| -0.5 * x / len) }; let (hm, mh) = (mm(h, m), mm(m, h)); let mut rot = [[0.; 4]; 2]; for a in 0..4 { for b in a + 1..4 { let w = 0.5 * (0.5 * (q[a] * xi[b] - xi[a] * q[b]) + 0.125 * (hm[4 * a + b] - mh[4 * a + b])); let e = odd(&gam[a], &gam[b]); for i in 0..2 { for k in 0..4 { rot[i][k] += w * e[i][k]; } } } }
        // value at h0 -> t h0; flat - the matter regulator does not depend on h0, no gauge part (it is already in first and second)
        let grav = |t: f64| { let k = D(1. / g[scalar as usize].0, -g[scalar as usize].1 / g[scalar as usize].0.powi(2)) + stiff[i][0].k(t) + stiff[i][1].k(0.5 * t * t); D(1. / k.0, -k.1 / (k.0 * k.0)) };
        let psi = |t1: f64, s: &V4| -> ([D; 4], D) { let k: V4 = std::array::from_fn(|i| q[i] + s[i]); let hk = on(h, &k); let hhk = on(h, &hk); let ko: V4 = std::array::from_fn(|i| k[i] + 0.5 * t1 * hk[i] + 0.125 * t1 * t1 * hhk[i]); let zo = dot(&ko, &ko); let gr = a * (-zo * zo).exp() / zo; let f = (1. + gr).sqrt(); let f1 = gr / (f + 1.); let pace = -eta * f1 + gr * (1. + 2. * zo * zo) / f;
            let reg: Pair = [slash(&ko.map(|x| x * f1)), slash(&ko.map(|x| x * pace))]; let zk = 1. + zp + bend * (dot(&k, &k) / z - 1.); let n0: V4 = std::array::from_fn(|i| zk * k[i] + f1 * ko[i]); let n1 = ko.map(|x| x * pace); let n2 = dot(&n0, &n0); let x = dot(&n0, &n1); let prop: Pair = [slash(&n0.map(|x| x / n2)), slash(&std::array::from_fn(|i| n1[i] / n2 - 2. * x * n0[i] / (n2 * n2)))];
            let us = dot(&u, s); let ms = on(m, s); let v: V4 = std::array::from_fn(|i| if scalar { -0.25 * sigma * (1. + av) * q[i] - 0.5 * sigma * (u[i] * us * (1. + al) - (s[i] - u[i] * us) / 3. * (1. + ac)) } else { -0.5 * (1. + sh) * ms[i] }); let v: Pair = [slash(&v), [[0.; 4]; 2]]; let no = [[0.; 4]; 2];
            let xs = t1 * dot(&xi, s); let turn_by = |x: f64| -> Pair { let mut e: Two = rot.map(|b| b.map(|y| t1 * y)); e[0][0] += x; e[1][0] += x; [e, no] }; let (plus_, minus) = (turn_by(xs), turn_by(-xs)); let sl: Pair = [slash(s), no];
            let vin = plus(&plus(&v, &by(&turn, &reg, &plus_), 1.), &by(&upper, &plus_, &sl), 1.); let vout = plus(&plus(&v, &by(&upper, &minus, &reg), -1.), &by(&turn, &sl, &minus), -1.);
            let o = plus(&by(&turn, &vout, &by(&odd, &prop, &vin)), &by(&turn, &by(&upper, &minus, &reg), &plus_), 1.);
            // Yukawa - the term linear in mass m: Gamma(k) + m Y, Gamma(s) + m, vertex + m MASS
            let half = |e: &Two| 0.5 * (e[0][0] + e[1][0]); let end = |x: f64| -> Pair { let mut e = turn_by(0.); for b in &mut e[0] { for k in b.iter_mut() { *k *= x; } } if scalar { e[0][0][0] += mass; e[0][1][0] += mass; } e }; let (go, ig) = (by(&odd, &prop, &vin), by(&odd, &vout, &prop)); let m = plus(&plus(&by(&even, &end(-1.), &go), &by(&even, &ig, &end(1.)), 1.), &by(&even, &ig, &go), -(1. + yk));
            (std::array::from_fn(|i| D(along(&o[0], &AXES4[i]), along(&o[1], &AXES4[i]))), D(half(&m[0]), half(&m[1]))) };
        // difference from flat; with flat only the graviton line depends on t, and at t = 0 there is no difference
        let g = [tau, -tau].map(grav); let gap = |i: usize, x: &D, y: &D| -pick(g[i] * (*x + y.k(-1.)));
        let phi = |t: f64, ax: usize, flat: bool| -> f64 { let t1 = if flat { 0. } else { t }; let hq = on(h, q); let hhq = on(h, &hq); let ko: V4 = std::array::from_fn(|i| q[i] + 0.5 * t1 * hq[i] + 0.125 * t1 * t1 * hhq[i]); let zo = dot(&ko, &ko); let r = a * (-zo * zo).exp(); let reg = D(r, r * (2. + 4. * zo * zo - eta_f)); let k = D((1. + zf) * z, 0.) + reg; let prop = D(1. / k.0, -k.1 / (k.0 * k.0)); let x = t1 * xi[ax]; let v = D(if scalar { -sigma * q[ax] * (1. + rv) } else { 0. }, 0.) + reg.k(x); -pick(grav(t) * (v * v * prop + reg.k(-x * x))) };
        let y = psi(0., &[0.; 4]).1; out[n][4] += (gap(0, &psi(tau, &[0.; 4]).1, &y) + gap(1, &psi(-tau, &[0.; 4]).1, &y)) / (tau * tau);
        for ax in 0..4 { let hs = on(h, &AXES4[ax]); let (mut up, mut dn) = ([0.; 4], [0.; 4]); for (s, w) in [(l, 0.5 / l), (-l, -0.5 / l)] { let s = AXES4[ax].map(|x| x * s); let y = psi(0., &s).0; for (k, (o, t)) in [(&mut up, tau), (&mut dn, -tau)].into_iter().enumerate() { let x = psi(t, &s).0; for i in 0..4 { o[i] += w * gap(k, &x[i], &y[i]); } } } let (pu, pd) = (phi(tau, ax, false) - phi(tau, ax, true), phi(-tau, ax, false) - phi(-tau, ax, true));
            for i in 0..4 { out[n][0] -= 2. * hs[i] * (up[i] - dn[i]) / (2. * tau); } out[n][2] += 0.25 * (up[ax] + dn[ax]) / (tau * tau); out[n][1] -= h[5 * ax] * (pu - pd) / (2. * tau); out[n][3] += 0.25 * (pu + pd) / (tau * tau); } } }
    out.map(|o| o.map(|x| x * share.matter))
}
const AXES4: [V4; 4] = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]];
/// What the sum of parts lacks at a point: [at eta 0, factor][PARTS, order s of spin 2, three fields], [..][spin 2, scalar][Yukawa, ψ, phi].
type Lack = ([[f64; PARTS + 4]; 2], [[[f64; 3]; 2]; 2]);
/// All source parts of one state; nodes in z - grid(n, UP^2).
pub struct Kernel { pub z: Vec<f64>, /** vertices with two h: [node][spin 2, scalar] */ two: Vec<[Node<3>; 2]>, /** vertex with one h: scalar; order s for spin 2; fields without h. The last z.len() are at p -> 0, in layers between the tops of |q|, with the exact limit */ one: Vec<(Node<PARTS>, Node<1>, Node<3>, Option<Still>)>, /** f33(0): both slow legs on the graviton line, the loop itself, not the rate (soft) */ soft: Node<3> }
/// Sources at three sets of eta: two - like Source::b, one - B(z) - B(0) [PARTS of the vertex and three fields], zero - B(0) at the smallest top; shear - B(z) - B(0) for spin 2.
pub struct Sources { pub two: [Vec<[[f64; 3]; 2]>; 3], pub one: [Vec<[f64; PARTS + 3]>; 3], pub zero: [[f64; PARTS + 3]; 3], pub shear: [Vec<f64>; 3], /** f33(0), as for soft */ pub soft: [f64; 3], /** constants at p = 0 from the direct loop via the non-covariant parts */ pub start: super::zero::Start }
impl Kernel {
    /// For all states in one pass: the differences C and D and the graviton vertices are shared. two, one - (nodes per segment of |q|, of angle). The graviton line rate is the full one.
    pub fn new(ps: &[Point], n: usize, two: (usize, usize), one: (usize, usize), threads: usize) -> Vec<Kernel> {
        let v = Verts::new(); let ns = ps.len(); let sets: Vec<(usize, f64, f64)> = (0..ns).flat_map(|s| SETS.map(|(a, b)| (s, a, b))).collect(); let z = grid(n, UP * UP); let ep = vec![0.; ns]; let rate = Rate::Full;
        let split = |piles: Vec<Vec<Pile<3>>>, l: f64, wave: usize, pts: &[(V4, f64)]| -> Vec<Node<3>> { across(piles, ns).into_iter().map(|p| Node::gather(l, wave, Kind::Two, pts, p)).collect() };
        #[allow(clippy::type_complexity)] let mut out: Vec<(Vec<f64>, Vec<[Node<3>; 2]>, Vec<(Node<PARTS>, Node<1>, Node<3>, Option<Still>)>)> = (0..ns).map(|_| (z.clone(), vec![], vec![])).collect();
        let firm = { let l = 1e-3; let pts = mesh_to(l, UP, one.0, one.1); let got = loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let held = Loop::held(&v, ps, rate, l, q); let mut o: Vec<Pile<3>> = (0..ns).map(|_| Pile::default()).collect(); let one: Vec<(usize, f64, f64)> = (0..ns).map(|s| (s, 0., 0.)).collect(); Loop::by(&v, ps, &ep, rate, &held, 5, l, q).emit(false, Legs::Line, &one, Split::Fine, &mut |key, x| for (o, x) in o.iter_mut().zip(x) { o.put(key, &[x.map(|x| x.0); 3], *w, &|_| false); }); o }); split(got, l, 1, &pts) };

        for z_ in &z { let l = z_.sqrt(); let pts = mesh(l, rate, two.0, two.1);
            let got = loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let held = Loop::held(&v, ps, rate, l, q); let mut o = [0, 1].map(|_| (0..ns).map(|_| Pile::default()).collect::<Vec<_>>());
                for (m, wave) in WAVES { let o = &mut o[(m == 5) as usize]; Loop::by(&v, ps, &ep, rate, &held, m, l, q).emit(false, Legs::Once, &sets, Split::Fine, &mut |key, x| for (s, o) in o.iter_mut().enumerate() { o.put(key, &std::array::from_fn(|e| x[3 * s + e].map(|x| x.1)), w * wave, &|k| k == 2); }); } o });
            let (mut a, mut b) = (vec![], vec![]); for [x, y] in got { a.push(x); b.push(y); } for (o, (a, b)) in out.iter_mut().zip(split(a, l, 0, &pts).into_iter().zip(split(b, l, 1, &pts))) { o.1.push([a, b]); } }
        let e = 1e-3; let tops: Vec<f64> = z.iter().map(|z| UP + z.sqrt()).collect(); let mut layers = vec![vec![]; z.len()]; for p in mesh_by(e, tops[z.len() - 1], &tops, one.0, one.1) { let q = dot(&p.0, &p.0).sqrt(); layers[tops.iter().position(|t| q <= *t).unwrap()].push(p); }
        let list = (1..z.len()).map(|i| (z[i].sqrt(), mesh_to(z[i].sqrt(), tops[i], one.0, one.1))).chain(layers.into_iter().map(|p| (e, p)));
        for (l, pts) in list {
            let got = loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let held = [three_held(&v, ps, rate, l, q), three_held(&v, ps, rate, -l, q), vec![]]; let mut a: Vec<Pile<PARTS>> = (0..ns).map(|_| Pile::default()).collect(); let mut b: Vec<Pile<1>> = (0..ns).map(|_| Pile::default()).collect(); let none = |_: usize| (0..ns).map(|_| Pile::default()).collect::<Vec<Pile<3>>>(); let mut d: (Vec<Pile<PARTS>>, [Vec<Pile<3>>; 6], Vec<Pile<PARTS>>) = ((0..ns).map(|_| Pile::default()).collect(), std::array::from_fn(none), (0..ns).map(|_| Pile::default()).collect());
                if l == e { let held = Loop::held(&v, ps, rate, l, q); let firm = Loop::by(&v, ps, &ep, rate, &Default::default(), 5, l, q).firm(); firm.single_emit(&sets, Split::Fine, 3..5, &mut |key, x| for s in 0..ns { d.0[s].put(key, &std::array::from_fn(|e| x[3 * s + e].map(|x| x.1)), *w, &|k| k == 4); d.2[s].put(key, &[x[3 * s].map(|x| x.0); 3], *w, &|_| false); });
                    let put = |d: &mut [Vec<Pile<3>>; 6], i: usize, w: f64, key: Key, x: &[[D; 3]]| for s in 0..ns { d[i][s].put(key, &std::array::from_fn(|e| x[3 * s + e].map(|x| x.1)), w, &|k| k == 2); };
                    firm.emit(false, Legs::Line, &sets, Split::Fine, &mut |key, x| { put(&mut d.1, 0, *w, key, x); for s in 0..ns { d.1[5][s].put(key, &[x[3 * s].map(|x| x.0); 3], *w, &|_| false); } }); Loop::by(&v, ps, &ep, rate, &Default::default(), 5, 0., q).emit(true, Legs::All, &sets, Split::Fine, &mut |key, x| put(&mut d.1, 4, *w, key, x)); for (m, wave) in WAVES { let lp = Loop::by(&v, ps, &ep, rate, &held, m, l, q); if m == 5 { lp.emit(false, Legs::Line, &sets, Split::Fine, &mut |key, x| put(&mut d.1, 1, *w, key, x)); } lp.emit(false, Legs::Once, &sets, Split::Fine, &mut |key, x| put(&mut d.1, 2 + (m == 5) as usize, w * wave, key, x)); } }
                for (m, wave) in WAVES { Loop::by(&v, ps, &ep, rate, &held, m, l, q).single_emit(&sets, Split::Fine, 0..5, &mut |key, x| for s in 0..ns { if m == 5 { a[s].put(key, &std::array::from_fn(|e| x[3 * s + e].map(|x| x.1)), *w, &|k| k == 4); } else { b[s].put(key, &std::array::from_fn(|e| [x[3 * s + e][2].1]), w * wave, &|_| false); } }); }
                (a, b, plain(ps, l, q, *w), d) });
            // fields without h need both halves in q_3, hence twice as many points
            let both: Vec<(V4, f64)> = pts.iter().flat_map(|(q, w)| [(*q, *w), ([0., 0., q[2], -q[3]], *w)]).collect(); let (mut a, mut b, mut c, mut d, mut f, mut g) = (vec![], vec![], vec![], vec![], [(); 6].map(|_| vec![]), vec![]); for (x, y, z, u) in got { a.push(x); b.push(y); c.extend(z); d.push(u.0); g.push(u.2); for (f, u) in f.iter_mut().zip(u.1) { f.push(u); } }
            let mut f = f.map(|f| across(f, ns).into_iter()); let mut held = across(g, ns).into_iter(); let three = |p: Vec<Pile<3>>, wave: usize| Node::gather(l, wave, Kind::Two, &pts, p);
            for (at, (o, (((a, b), c), d))) in out.iter_mut().zip(across(a, ns).into_iter().zip(across(b, ns)).zip(across(c, ns)).zip(across(d, ns))).enumerate() { let [g, h, i, j, field, g0] = std::array::from_fn(|k| f[k].next().unwrap()); let first = held.next().unwrap(); let still = (l == e).then(|| Still { w: pts.iter().map(|p| p.1).collect(), first: Node::gather(l, 1, Kind::Own, &pts, d), second: three(g, 1), line: three(h, 1), state: ps[at].clone(), field: Node::gather(l, 1, Kind::Own, &pts, field), two: [three(i, 0), three(j, 1)], held: (Node::gather(l, 1, Kind::Own, &pts, first), three(g0, 1)), bare: vec![] });
                let mut x = (Node::gather(l, 1, Kind::One, &pts, a), Node::gather(l, 0, Kind::One, &pts, b), Node::gather(l, 1, Kind::Own, &both, c), still); if x.3.is_some() { let lack = lack(&x, None); x.3.as_mut().unwrap().bare = lack; } o.2.push(x); } }
        out.into_iter().zip(firm).map(|(o, soft)| Kernel { z: o.0, two: o.1, one: o.2, soft }).collect()
    }
    /// Nodes of the vertex with one h: sums over the points, and for the layers p -> 0 also the points themselves if the short limit needs them - it is computed without the probe cubic.
    #[allow(clippy::type_complexity)] fn nodes(&self, t: Option<(&Table, &Rule)>, threads: usize) -> (Vec<[[f64; PARTS + 4]; 2]>, Vec<Option<Ends3>>) {
        let n = self.z.len(); let keep = t.is_some_and(|(_, r)| matches!(r.two, Some(At::Limits(_))) && r.cubic == 0.); 
        loops::quick::spread(self.one.len(), threads, |i| { let x = ends_of(&self.one[i], t); let (a, b, c) = (total(&x.0), total(&x.1), total(&x.2)); ([0, 1].map(|e| -> [f64; PARTS + 4] { std::array::from_fn(|k| if k < PARTS { a[e][k] } else if k < PARTS + 3 { c[e][k - PARTS] } else { b[e][0] }) }), (keep && i + 1 >= n).then_some(x)) }).into_iter().unzip()
    }
    /// Shortfall of the sum of the parts to the exact limit for the layers p -> 0: z of the point and the corrections. kept - points from nodes at the same rule.
    fn short(&self, t: (&Table, &Rule), kept: &[Option<Ends3>], threads: usize) -> Vec<Vec<(f64, Lack)>> {
        let n = self.z.len(); let at = |i: usize| self.one[n - 1 + i].3.as_ref().unwrap(); // almost the whole cost of inner is in the lowest layer, so it is split by points
        let pts: Vec<(usize, usize)> = (0..n).flat_map(|i| (0..at(i).w.len()).map(move |j| (i, j))).collect(); let all = loops::quick::spread(pts.len(), threads, |k| at(pts[k].0).inner(pts[k].1, Some(t))); let mut from = vec![0; n]; for i in 1..n { from[i] = from[i - 1] + at(i - 1).w.len(); }
        loops::quick::spread(n, threads, |i| { let x = &self.one[n - 1 + i]; let s = at(i); let m = &all[from[i]..from[i] + s.w.len()]; let got = match &kept[n - 1 + i] { Some(p) => lack_of(x, p, m, Some(t)), None => lack_of(x, &ends_of(x, Some(t)), m, Some(t)) };
            got.iter().zip(&s.bare).zip(&x.0.q).map(|((a, b), q)| (q[0] * q[0] + q[1] * q[1], (std::array::from_fn(|e| std::array::from_fn(|k| a.0[e][k] - b.0[e][k])), std::array::from_fn(|e| std::array::from_fn(|w| std::array::from_fn(|k| a.1[e][w][k] - b.1[e][w][k])))))).collect() })
    }
    /// Kernel with shifted vertices (Point::lift) with the former propagator, base - the same without the shift, computed together. At p -> 0 only the sum of parts is shifted. The exact limit follows from the propagator, and the arrangement "both h on the graviton line" is already included in it, so they, and f33(0), come from base.
    pub fn fixed(mut self, base: &Kernel) -> Kernel { assert!(self.z == base.z); self.soft = base.soft.clone(); for (a, b) in self.one.iter_mut().zip(&base.one) { if let (Some(a), Some(b)) = (&mut a.3, &b.3) { a.line = b.line.clone(); a.bare = b.bare.clone(); } } self }
    /// Kernel at shift s of the h^3 vertex: the sources are linear in it. units - kernels with unit shifts (after fixed), computed together with this one.
    pub fn moved(&self, units: &[Kernel], s: &[f64]) -> Kernel {
        assert!(units.len() == s.len()); let with = || units.iter().zip(s.iter().copied());
        let two = self.two.iter().enumerate().map(|(i, x)| [0, 1].map(|w| x[w].plus(with().map(|(u, c)| (&u.two[i][w], c)).collect()))).collect();
        let one = self.one.iter().enumerate().map(|(i, x)| { let still = x.3.as_ref().map(|x| Still { two: [0, 1].map(|w| x.two[w].plus(with().map(|(u, c)| (&u.one[i].3.as_ref().unwrap().two[w], c)).collect())), ..x.clone() }); (x.0.plus(with().map(|(u, c)| (&u.one[i].0, c)).collect()), x.1.plus(with().map(|(u, c)| (&u.one[i].1, c)).collect()), x.2.clone(), still) }).collect();
        Kernel { z: self.z.clone(), two, one, soft: self.soft.clone() }
    }
    /// Graviton line with constant h0 by the rule, the loops themselves: [ψ and phi with one h; with two - Yukawa, ψ, phi]. Without corrections - zero.
    fn still(&self, t: Option<(&Table, &Rule)>, threads: usize) -> [f64; 5] { let n = self.z.len(); loops::quick::spread(n, threads, |i| { let s = self.one[n - 1 + i].3.as_ref().unwrap(); let (a, b) = (s.held.0.sum(t, &|k| k == 4)[0], s.held.1.sum(t, &|k| k == 2)[0]); [trace_of(&a), a[4], b[0], b[1], b[2]] }).into_iter().fold([0.; 5], |o, x| std::array::from_fn(|i| o[i] + x[i])) }
    /// The same exactly, when the corrections are a covariant action, minus by the rule with its t vertices: an added term to the constants (Sources::start).
    pub fn still_gap(&self, t: (&Table, &Rule), f: &super::exact::Act, s: &super::spin::Act, threads: usize) -> super::zero::Start {
        let n = self.z.len(); let h = modes([0., 1.])[5]; let (f0, s0) = (Default::default(), Default::default()); let points: Vec<(&Point, V4, f64)> = self.one[n - 1..].iter().flat_map(|x| { let s = x.3.as_ref().unwrap(); s.held.0.q.iter().zip(&s.w).map(|(q, w)| (&s.state, [0., 0., q[0], q[1]], *w)) }).collect();
        let got = loops::quick::spread(points.len(), threads, |i| { let (p, q, w) = &points[i]; let (m, lines) = lines(p, &h, q); let run = |f: &super::exact::Act, s: &super::spin::Act| { let (a, b) = (super::spin::still_at(p, s, &lines, &h, &m, q)[0], super::exact::still_at(p, f, &lines, &h, &m, q)[0]); [a[0], b[0], a[2], a[1], b[1]] }; let (x, y) = (run(f, s), run(&f0, &s0)); std::array::from_fn::<f64, 5, _>(|k| w * (x[k] - y[k])) });
        let (a, b) = (self.still(Some(t), threads), self.still(None, threads)); start_of(got.iter().fold(std::array::from_fn(|k| b[k] - a[k]), |o, x| std::array::from_fn(|k| o[k] + x[k])))
    }
    /// Sources with t corrections inside loops by the rule; None - without corrections.
    pub fn sources(&self, t: Option<(&Table, &Rule)>, threads: usize) -> Sources {
        let own = t.filter(|(_, r)| r.own); let n = self.z.len(); let two: Vec<[[f64; 3]; 2]> = loops::quick::spread(n, threads, |i| { let s = self.two[i][0].spots(t); [0, 1].map(|w| total(&self.two[i][w].at(t.map(|t| (&s[..], t.1)), &|k| k == 2))) }).into_iter().flatten().collect(); // the node points at p -> 0 are needed once more - for the exact limit
        let (one, kept) = self.nodes(t, threads);
        let soft = self.soft.sum(own, &|k| k == 2)[0]; let phi = |k: usize| k == 4 || k == PARTS + 2; let mix = |x: &[[f64; PARTS + 4]; 2], e: usize| -> [f64; PARTS + 4] { std::array::from_fn(|k| x[0][k] + if phi(k) { SETS[e].1 } else { SETS[e].0 } * x[1][k]) };
        // up to the exact limit at p -> 0 (Limits): shortfall at point q with the weight of the fast leg, fraction z^n; the cubic trial does not enter it
        let fix = match t { Some((t, r)) if matches!(r.two, Some(At::Limits(_))) => self.short((t, &Rule { cubic: 0., ..*r }), &kept, threads), _ => vec![] }; let power = match t.and_then(|t| t.1.two) { Some(At::Limits(m)) => m, _ => 1 };
        let near = |i: usize| -> Lack { let mut o: Lack = Default::default(); for (z, x) in fix.iter().take(i + 1).flatten() { let w = share(*z, self.z[i], power); for e in 0..2 { for k in 0..PARTS + 4 { o.0[e][k] += (w - 1.) * x.0[e][k]; } for v in 0..2 { for k in 0..3 { o.1[e][v][k] += w * x.1[e][v][k]; } } } } o }; let near: Vec<Lack> = loops::quick::spread(n, threads, near);
        let mut zero = vec![[[0.; PARTS + 4]; 3]; n]; for e in 0..3 { let mut s = [0.; PARTS + 4]; for (i, x) in one[n - 1..].iter().enumerate() { let x = mix(x, e); for k in 0..PARTS + 4 { s[k] += x[k]; } zero[i][e] = s; } }
        let row = |e: usize, i: usize| -> [f64; PARTS + 4] { if i == 0 { [0.; PARTS + 4] } else { let x = mix(&one[i - 1], e); let y = mix(&near[i].0.map(|y| std::array::from_fn(|k| if k < PARTS { y[k] } else if k == PARTS + 3 { y[PARTS] } else { y[k + 1] })), e); std::array::from_fn(|k| x[k] - zero[i][e][k] + y[k]) } };
        let part = loops::quick::spread(n, threads, |i| { let s = self.one[n - 1 + i].3.as_ref().unwrap(); let h0 = modes([0., 1.])[5]; let mut o = [0.; 5]; for (i, q) in s.held.0.q.iter().enumerate() { let (shape, rule) = t.map_or(([0.; WORN], ROUGH), |(t, r)| (t.at(q[0] * q[0] + q[1] * q[1]), *r)); let m = inner_by(&s.state, &h0, &[0., 0., q[0], q[1]], &shape, &rule, &super::zero::ALL, [([0.; 2], false)])[0]; for (o, k) in o.iter_mut().zip([0, 1, 4, 2, 3]) { *o += m[k] * s.w[i]; } } o });
        let start = start_of(part.iter().fold(self.still(t, threads), |o, x| std::array::from_fn(|i| o[i] + x[i])));
        Sources { start, two: std::array::from_fn(|e| (0..n).map(|i| [0, 1].map(|w| { let mut x = two[2 * i + w]; for e in 0..2 { for k in 0..3 { x[e][k] += near[i].1[e][w][k]; } } std::array::from_fn(|k| x[0][k] + if k == 2 { SETS[e].1 } else { SETS[e].0 } * x[1][k]) })).collect()), one: std::array::from_fn(|e| (0..n).map(|i| { let r = row(e, i); std::array::from_fn(|k| r[k]) }).collect()), zero: std::array::from_fn(|e| std::array::from_fn(|k| zero[0][e][k])), shear: std::array::from_fn(|e| (0..n).map(|i| row(e, i)[PARTS + 3]).collect()), soft }
    }
    /// Exact minus the sum of parts at p -> 0 up to top |q| = top, field eta 0: [ψ at 0, along, across, phi, spin 2], [ψ, phi, Yukawa] for vertices with two h, relative to the tree ones ψ and phi [spin 2, scalar].
    pub fn ward(&self, t: Option<(&Table, &Rule)>, top: f64) -> ([f64; 5], [[f64; 3]; 2]) { let mut o = ([0.; 5], [[0.; 3]; 2]); for x in &self.one[self.z.len() - 1..] { for (d, q) in lack(x, t).iter().zip(&x.0.q) { if q[0].hypot(q[1]) <= top { for k in 0..5 { o.0[k] += d.0[0][1 + k]; } for w in 0..2 { o.1[w][0] += 16. * d.1[0][w][1]; o.1[w][1] += 4. * d.1[0][w][2]; o.1[w][2] += 16. * d.1[0][w][0]; } } } } o }
    /// Common added term to the vertex with one h up to top, the same for all fields, containing no corrections: the shift of a constant h from the exponential parametrization of the metric (double commutator, -1/12) and from the gauge part of the modes.
    pub fn shift(&self, p: &Point, top: f64) -> [f64; 2] { let h = &modes([0., 1.])[5]; let mut o = [0.; 2]; for x in &self.one[self.z.len() - 1..] { for (q, w) in x.0.q.iter().zip(&x.3.as_ref().unwrap().w) { if q[0].hypot(q[1]) > top { continue; } let v = [0., 0., q[0], q[1]]; let (d, z) = dir(&v); let g = line(p, z, Rate::Full); let u = v.map(|x| x / z.sqrt()); let hu = on(h, &u); let nu = dot(&u, &hu);
        for (a, m) in modes(d).iter().enumerate() { let (x, y) = (mm(h, m), mm(m, h)); let twist = (0..16).map(|i| (x[i] - y[i]).powi(2)).sum::<f64>(); let r = on(m, &hu); let gauge = if a == 5 { 2. / 3. * (dot(&hu, &hu) - nu * nu) } else { 0.5 * dot(&r, &r) }; let c0 = (4f64 / 3.).sqrt(); let xi: V4 = if a == 5 { std::array::from_fn(|k| 0.5 * c0 * (hu[k] - nu * u[k])) } else { r.map(|x| -0.5 * x) }; let turn: f64 = (0..16).map(|i| (0.5 * (u[i / 4] * xi[i % 4] - xi[i / 4] * u[i % 4]) + 0.125 * (x[i] - y[i])).powi(2)).sum(); let g = w * g[(a == 5) as usize].1; o[0] += g * (gauge - twist / 12.); o[1] += g * turn; } } } o }
    pub fn bytes(&self) -> usize { fn s<const N: usize>(n: &Node<N>) -> usize { 8 * n.v.len() } s(&self.soft) + self.two.iter().map(|[a, b]| s(a) + s(b)).sum::<usize>() + self.one.iter().map(|(a, b, c, d)| s(a) + s(b) + s(c) + d.as_ref().map_or(0, |d| s(&d.first) + s(&d.second) + s(&d.line) + s(&d.field) + 8 * d.w.len() + s(&d.two[0]) + s(&d.two[1]))).sum::<usize>() }
}
/// Modes at q and the first and second derivatives of their propagations with respect to a constant h0 = h (the same non-covariant part as in Loop::firm).
#[allow(clippy::type_complexity)] fn lines(p: &Point, h: &M4, q: &V4) -> ([M4; 6], [[D; 2]; 6]) { let (u, z) = dir(q); let m = modes(u); let g = line(p, z, Rate::Full); let x = stiff(p, h, q, &m, &super::zero::ALL); (m, std::array::from_fn(|a| { let g = g[(a == 5) as usize]; let [x, y] = x[a]; [(g * g * x).k(-1.), g * g * (y.k(-1.) + (g * x * x).k(2.))] })) }
/// Contribution of a constant h0 to the ψ vertex with one h of order s: the projection onto h0 from the projections along and across.
fn trace_of(a: &[f64; PARTS]) -> f64 { 0.75 * a[2] + 0.25 * a[3] }
/// Constants from the sums [ψ and phi with one h; with two - Yukawa, ψ, phi].
fn start_of(s: [f64; 5]) -> super::zero::Start { super::zero::Start { one: [s[0], s[1]], two: [s[2], s[3] + s[0] / 8., s[4] + 0.5 * s[1]] } }
/// Exact value at p -> 0 minus the sum of parts, over the points q.
#[allow(clippy::type_complexity)] fn lack(x: &(Node<PARTS>, Node<1>, Node<3>, Option<Still>), t: Option<(&Table, &Rule)>) -> Vec<Lack> { let s = x.3.as_ref().unwrap(); let m: Vec<_> = (0..s.w.len()).map(|i| s.inner(i, t)).collect(); lack_of(x, &ends_of(x, t), &m, t) }
type Three = Vec<[[f64; 3]; 2]>;
impl Still {
    /// Sums of the parts over the points: first, field, second, line, two. The corrections at the points are the same for first and field, and for the other three.
    fn parts(&self, t: Option<(&Table, &Rule)>) -> (Vec<[[f64; PARTS]; 2]>, Three, Three, Three, [Three; 2]) { let phi = |k: usize| k == 2; let (x, y) = (self.first.spots(t), self.second.spots(t)); let (x, y) = (t.map(|t| (&x[..], t.1)), t.map(|t| (&y[..], t.1))); (self.first.at(x, &|k| k == 4), self.field.at(x, &phi), self.second.at(y, &phi), self.line.at(y, &phi), [0, 1].map(|w| self.two[w].at(y, &phi))) }
    /// Part with the true vertices h^3 and h^4 at point i, with its weight.
    fn inner(&self, i: usize, t: Option<(&Table, &Rule)>) -> [[f64; 5]; 2] { let q = &self.first.q[i]; let (shape, rule) = t.map_or(([0.; WORN], ROUGH), |(t, r)| (t.at(q[0] * q[0] + q[1] * q[1]), *r)); inner(&self.state, &modes([0., 1.])[5], &[0., 0., q[0], q[1]], &shape, &rule).map(|x| x.map(|x| x * self.w[i])) }
}
/// Node of the vertex with one h over the points: scalar, order s for spin 2, fields without h.
type Ends3 = (Vec<[[f64; PARTS]; 2]>, Vec<[[f64; 1]; 2]>, Vec<[[f64; 3]; 2]>);
fn ends_of((a, b, c, _): &(Node<PARTS>, Node<1>, Node<3>, Option<Still>), t: Option<(&Table, &Rule)>) -> Ends3 {
    let s = a.spots(t); let at = t.map(|t| (&s[..], t.1)); let own = t.filter(|(_, r)| r.own); // the points of the fields are the same q and the mirrored ones
    let f: Vec<Spot> = own.map_or(vec![], |(t, r)| c.q.iter().enumerate().map(|(i, q)| match a.q.get(i / 2) { Some(x) if c.l == a.l && x[0] == q[0] && x[1].abs() == q[1].abs() => s[i / 2].own(x[1] != q[1]), _ => Spot::new(t, r, q, c.l, c.kind) }).collect()); (a.at(at, &|k| k == 4), b.at(at, &|_| false), c.at(own.map(|t| (&f[..], t.1)), &|k| k == 2))
}
/// lack over the ready points of a node.
#[allow(clippy::type_complexity)] fn lack_of((_, _, _, s): &(Node<PARTS>, Node<1>, Node<3>, Option<Still>), (a, b, c): &Ends3, m: &[[[f64; 5]; 2]], t: Option<(&Table, &Rule)>) -> Vec<Lack> {
    let (first, field, second, line, two) = s.as_ref().unwrap().parts(t);
    (0..a.len()).map(|i| { let m = &m[i]; let f = |e: usize| [trace_of(&first[i][e]) + m[e][0], first[i][e][4] + m[e][1]]; let own = |e: usize, k: usize| field[i][e][k] - c[2 * i][e][k] - c[2 * i + 1][e][k];
        ([0, 1].map(|e| { let (x, y) = (field[i][e][1] + f(e)[0], field[i][e][2] + f(e)[1]); std::array::from_fn(|k| match k { 0 => 0., 4 => y - a[i][e][4], PARTS => x - b[i][e][0], _ if k > PARTS => own(e, k - PARTS - 1), _ => x - a[i][e][k] }) }), [0, 1].map(|e| { let more = [m[e][4], (field[i][e][1] + 2. * f(e)[0]) / 16. + m[e][2], (field[i][e][2] + 2. * f(e)[1]) / 4. + m[e][3]]; [0, 1].map(|w| std::array::from_fn(|k| more[k] + second[i][e][k] - line[i][e][k] - two[w][i][e][k])) })) }).collect()
}
/// Found corrections of one state as functions of z: solutions of the equations 2 z v' + e v = -(B - B(0)).
pub struct Found { pub one: Single, pub two: Solved, /** values of the vertices with two h at z = 0, [y, ψ, phi] */ pub start: [f64; 3], shear: Curve, e: [Fall; 1] }
impl Found {
    /// shear - B(z) - B(0) of order s for spin 2 at the z nodes, e - its dimension, eta_ψ + ½ eta_h.
    pub fn new(one: Single, two: Solved, z: &[f64], shear: &[f64], e: f64) -> Found { Found { one, two, start: [0.; 3], shear: Curve::new(z, shear), e: Fall::all([e]) } }
    pub fn at(&self, z: f64) -> Shapes { let (a, f) = (self.one.at(z, Grow::Own), self.two.at(z).map(|f| std::array::from_fn::<f64, 3, _>(|k| f[k] + self.start[k]))); let mut o = [0.; WORN]; o[MASS] = a.v[0]; o[A] = a.v[1]; o[ALONG] = a.v[2]; o[ACROSS] = a.v[3]; o[R] = a.v[4]; o[SHEAR] = self.one.start[2] + self.shear.at(&self.e[0].at(z), &self.e[0]); for w in 0..2 { o[PAIR + w] = f[w][0]; o[TWO + 2 * w] = 16. * f[w][1]; o[TWO + 2 * w + 1] = 4. * f[w][2]; } o[YUK] = a.own[0]; o[ZP] = a.own[1]; o[ZF] = a.own[2]; o[BEND] = a.bend; o }
}
fn across<T>(v: Vec<Vec<T>>, ns: usize) -> Vec<Vec<T>> { let mut o: Vec<Vec<T>> = (0..ns).map(|_| Vec::with_capacity(v.len())).collect(); for r in v { for (o, x) in o.iter_mut().zip(r) { o.push(x); } } o }
/// Fields without h at momentum l (own_over over parts): two points, q and q with inverted q_3; [point][state]. Ends - vertices with one h, the tadpole - with two at opposite momenta.
fn plain(ps: &[Point], l: f64, q: &V4, w: f64) -> Vec<Vec<Pile<3>>> {
    let s = [0., 0., 0., l]; [*q, [0., 0., q[2], -q[3]]].iter().map(|q| { let m = modes(dir(q).0); let k = add(q, l); let z = dot(&k, &k).max(1e-12); let back = q.map(|x| -x); let sk = slash(&k); let mut g = [[0.; 7]; 2]; // [spin][Yukawa, ψ, phi, tadpoles ψ and phi, Yukawa with one h at the end, Yukawa tadpole with two]
        for (a, m) in m.iter().enumerate() { let g = &mut g[(a == 5) as usize]; let (x, y) = (vertex(&[(m, *q)], &s), vertex(&[(m, back)], &k)); let f = odd(&sk, &x); let t = |a: &Two, b: &Two| 0.5 * (0..2).map(|i| qm(&a[i], &b[1 - i])[0]).sum::<f64>(); g[0] += z * t(&y, &x); g[1] -= along(&turn(&y, &f), &s) / (l * l); g[2] -= (dot(&k, &on(m, &s)) / l).powi(2); g[3] += 0.5 * along(&vertex(&[(m, *q), (m, back)], &s), &s) / (l * l); let e = on(m, &s); g[4] += 0.5 * dot(&e, &e) / (l * l); g[6] += 0.5; if a == 5 { g[5] -= t(&y, &sk) + t(&sk, &x); } }
        ps.iter().map(|p| { let mut o = Pile::default(); let h = line(p, dir(q).1, Rate::Full); let no = D(0., 0.);
            for (i, g) in g.iter().enumerate() { let h = h[i]; let at = |form: Form, e: End| Key { i: (0, if matches!(form, Form::Pair | Form::PairMass) { end_of(1, i == 1) } else { end_of(0, i == 1) }), j: (0, e), field: [1; 3], line: 0, grav: 0, form }; let mut put = |form: Form, e: End, f: &dyn Fn(D, D) -> [D; 3]| { let x = SETS.map(|(s, e)| f(fermi(p.a, s, z), bose(p.a, e, z)).map(|x| (h * x).1)); if x.iter().any(|x| *x != [0.; 3]) { o.put(at(form, e), &x, 0.5 * w, &|k| k == 2); } }; let e = end_of(0, i == 1);
                put(Form::Whole, e, &|f, b| [(f * f).k(g[0]), f.k(g[1]), b.k(g[2])]); put(Form::Pair, end_of(1, i == 1), &|_, _| [no, D(g[3], 0.), D(g[4], 0.)]); put(Form::PairMass, end_of(1, i == 1), &|_, _| [D(g[6], 0.), no, no]); put(Form::Zeta(1), e, &|f, b| [(f * f * f).k(-2. * z * g[0]), (f * f).k(-z * g[1]), (b * b).k(-z * g[2])]); put(Form::Yuk(1), e, &|f, _| [(f * f).k(g[0]), no, no]); if i == 1 { put(Form::Whole, End::Mass, &|f, _| [f.k(g[5]), no, no]); } }
            o }).collect() }).collect()
}
#[cfg(test)]
pub(super) mod tests { use super::*;
    impl Spot { fn whole(&self, key: &Key, r: &Rule, wave: usize, k: usize) -> f64 { self.weight(key, [self.end(key.i, key.field[0], r, wave, k), self.end(key.j, key.field[1], r, wave, k)], self.middle((key.line, key.field), r, wave, k), r, wave, k) } }
    pub(in crate::direct) fn own() -> Point { let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); let o = crate::own::Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: true, cubes: None }; let w = o.wt; o.point(1., w) }
    impl Kernel { fn clone_of(&self) -> Kernel { self.moved(&[], &[]) } }
    /// Shifted vertices with the former propagator: the sources are linear in the shift of the h^3 vertex, do not depend on h^4, and at p -> 0 the shift vanishes with the Limits rule (without the rule the kernel does not subtract the shortfall, which is how only the start of the solution goes).
    #[test]
    fn lifted() {
        let p = own(); let x = [0.1, -0.2, 0.5]; let lift = |a: [f64; 3], b: [f64; 3]| Point { lift: [a, b], ..p.clone() }; let none = [0.; 3]; let mut k = Kernel::new(&[p.clone(), lift(x, none), lift(x.map(|x| -2. * x), none), lift(none, x)], 2, (1, 2), (1, 2), 4).into_iter(); let base = k.next().unwrap(); let [a, b, c] = [(); 3].map(|_| k.next().unwrap().fixed(&base));
        let t = Table::new(400., &|z| std::array::from_fn(|i| 0.1 * (1. + 0.1 * i as f64) / (1. + z))); let r = Rule { two: Some(At::Limits(2)), ..FULL };
        for t in [None, Some((&t, &r))] { let flat = |k: &Kernel| -> Vec<f64> { let s = k.sources(t, 4); let mut o = vec![]; for e in 0..3 { for i in 0..k.z.len() { o.extend(s.two[e][i].iter().flatten()); o.extend(s.one[e][i]); o.push(s.shear[e][i]); } } o.extend(s.soft); o.extend(s.start.one); o.extend(s.start.two); o }; let half = flat(&base.moved(&[a.clone_of(), b.clone_of()], &[0.5, 0.25])); let [o, a, b, c] = [&base, &a, &b, &c].map(flat); assert!(half.iter().zip(&o).all(|(x, y)| (x - y).abs() < 1e-9 * (1. + y.abs())), "moved: half of the shift and a quarter of minus two cancel"); let n = (o.len() - 8) / (3 * base.z.len());
            assert!(o.iter().zip(&c).all(|(x, y)| (x - y).abs() < 1e-12), "h^4"); let mut top = vec![0f64; base.z.len()]; for (i, ((o, a), b)) in o.iter().zip(&a).zip(&b).enumerate() { assert!((b - o + 2. * (a - o)).abs() < 1e-9 * (1. + o.abs()), "{i}: {o} {a} {b}"); if i < 3 * n * base.z.len() { let z = i / n % base.z.len(); top[z] = top[z].max((a - o).abs()); } else { assert!((a - o).abs() < 1e-12); } } println!("{top:?}"); assert!(top[2] > 1e-2 && (t.is_none() || top[0] < 1e-3 * top[2]), "{top:?}"); }
    }
    /// Sums of parts with factors from tables (Node::at) are the same as with the factor of each part taken directly from weight; nodes of all kinds, rules with and without exact limits.
    #[test]
    fn weighed() {
        fn check<const N: usize>(name: &str, n: &Node<N>, t: &Table, r: &Rule, phi: usize) -> usize {
            let got = n.at(Some((&n.spots(Some((t, r))), r)), &|k| k == phi); let width = n.v.len() / n.q.len(); let (mut seen, mut top) = (0, 0f64); let mut bad = 0f64;
            for (i, q) in n.q.iter().enumerate() { let s = Spot::new(t, r, q, n.l, n.kind); let mut v = &n.v[i * width..(i + 1) * width]; for (c, cols) in n.cols.iter().enumerate() { let k = (c == phi) as usize; for e in 0..2 { let want: f64 = cols.iter().zip(v).map(|(x, v)| { let key = &n.keys[*x as usize]; let m = s.middle((key.line, key.field), r, n.wave, k); let end = |x: (i8, End), f: i8| s.end(x, f, r, n.wave, k); let [a, b, _] = n.of[*x as usize]; seen += (key.form != Form::Whole) as usize; v * s.weight(key, [end(n.ends[a].0, n.ends[a].1), end(n.ends[b].0, n.ends[b].1)], m, r, n.wave, k) }).sum(); v = &v[cols.len()..]; top = top.max(want.abs()); bad = bad.max((got[i][e][c] - want).abs()); } } }
            assert!(bad < 1e-13 * top, "{name}: {bad:.1e} out of {top:.1e}"); seen
        }
        let k = &Kernel::new(&[own()], 1, (1, 2), (1, 2), 4)[0]; let t = Table::new(UP * UP, &|z| { let u = z / (1. + z); std::array::from_fn(|i| u * (0.1 * i as f64 - 0.6)) }); let s = k.one.last().unwrap().3.as_ref().unwrap();
        for r in [FULL, ROUGH, Rule { cubic: 0.1, two: Some(At::Limits(1)), ..FULL }, Rule { two: None, ..FULL }] { let mut seen = 0; for w in 0..2 { seen += check("two h", &k.two[1][w], &t, &r, 2); seen += check("two h at zero", &s.two[w], &t, &r, 2); } let x = &k.one[0]; seen += check("one h", &x.0, &t, &r, 4) + check("order s", &x.1, &t, &r, 9) + check("fields", &x.2, &t, &r, 2) + check("firm", &s.first, &t, &r, 4) + check("firm, two h", &s.second, &t, &r, 2); assert!(seen > 1000, "{seen}"); }
    }
    /// Corrections taken from another node with the same points are the same as those computed for its own; the shortfall to the exact limit does not depend on the probe cubic and, with points taken ready, is the same as from scratch. The fractions of the legs are powers.
    #[test]
    fn shared() {
        for n in [1, 2, 4, 3] { for (a, b) in [(0.3, 1.7), (40., 2.), (0., 1.)] { let want = f64::powi(a, n) / (f64::powi(a, n) + f64::powi(b, n)); assert!((share(a, b, n) - want).abs() < 1e-15, "{n}"); } }
        let k = &Kernel::new(&[own()], 1, (1, 2), (1, 2), 4)[0]; let t = Table::new(UP * UP, &|z| { let u = z / (1. + z); std::array::from_fn(|i| u * (0.1 * i as f64 - 0.6)) }); let n = k.z.len();
        for r in [FULL, Rule { own: false, ..FULL }, Rule { cubic: 0.1, two: Some(At::Limits(1)), ..FULL }] {
            let on = Some((&t, &r)); let phi = |k: usize| k == 2; for x in &k.one { let (a, b, c) = ends_of(x, on); assert!(a == x.0.points(on, &|k| k == 4) && b == x.1.points(on, &|_| false) && c == x.2.points(on.filter(|_| r.own), &phi)); if let Some(s) = &x.3 { let (first, field, second, line, two) = s.parts(on); assert!(first == s.first.points(on, &|k| k == 4) && field == s.field.points(on, &phi) && second == s.second.points(on, &phi) && line == s.line.points(on, &phi) && two == [0, 1].map(|w| s.two[w].points(on, &phi))); } }
            let plain = Rule { cubic: 0., ..r }; let (_, kept) = k.nodes(on, 2); let got = k.short((&t, &plain), &kept, 3); let none: Vec<Option<Ends3>> = k.one.iter().map(|_| None).collect(); assert!(got == k.short((&t, &plain), &none, 1)); let mut top = 0f64; for (i, got) in got.iter().enumerate() { let x = &k.one[n - 1 + i]; for ((g, w), b) in got.iter().zip(lack(x, Some((&t, &plain)))).zip(&x.3.as_ref().unwrap().bare) { for e in 0..2 { for m in 0..PARTS { top = top.max(g.1.0[e][m].abs()); assert!(g.1.0[e][m] == w.0[e][m] - b.0[e][m]); } } } } assert!(top > 0.);
        }
    }
    /// Key indices are in order of appearance, and they stay the same when the table grows.
    #[test]
    fn codes_in_order() { let mut c = Codes::default(); let n = &mut 3; let list: Vec<u64> = (0..2000).map(|i| (crate::direct::tests::some(n) * 1e12) as i64 as u64 & !0xfff | i % 7).collect(); for round in 0..2 { for (i, x) in list.iter().enumerate() { let first = list.iter().position(|y| y == x).unwrap(); assert_eq!(c.place(*x), first, "{round} {i}"); } } assert_eq!(c.list, list); }
    fn near(a: f64, b: f64, e: f64, s: &str) { assert!((a - b).abs() < e * (1e-4 + b.abs()), "{s}: {a} {b}"); }
    /// Without corrections and with the former approximation - the same as Source and Single::tables.
    #[test]
    fn older() {
        let ps = [own()]; let (n, net) = (2, (2, 3)); let k = &Kernel::new(&ps, n, net, net, 4)[0]; let t = |z: f64| -> Shapes { let u = z / (1. + z); std::array::from_fn(|i| u * (0.1 * i as f64 - 0.4)) }; let table = Table::new(UP * UP, &t); let d = Dress::new(1, UP * UP, &|_, z| { let t = t(z); Ends { one: [t[A], t[R]], two: [[t[TWO], t[TWO + 1]], [t[TWO + 2], t[TWO + 3]]] } });
        let old = soft(&Verts::new(), &ps, &[0.], UP, net, 4)[0]; let new = k.sources(None, 4).soft; for i in 0..3 { near(new[i], old[i], 1e-9, "f33"); }
        for (mine, dress) in [(None, None), (Some((&table, &ROUGH)), Some(&d))] { let x = k.sources(mine, 4); let (q, f) = (SETS.map(|s| Point { eta: s.0, ..ps[0].clone() }), SETS.map(|s| s.1)); let (all, ones) = (Source::new(&q, &f, Rate::Full, n, net, 4, dress), Single::tables(&q, &f, Rate::Full, n, UP, net, 4, dress).1); for (e, (two, one)) in all.iter().zip(&ones).enumerate() { for (a, b) in x.two[e].iter().zip(&two.b) { for w in 0..2 { for i in 0..3 { near(a[w][i], b[w][i], 1e-9, "hh"); } } }
            for i in 0..PARTS + if dress.is_some() { 0 } else { 3 } { near(x.zero[e][i], one.1[i], 1e-9, "B(0)"); for (a, b) in x.one[e].iter().zip(&one.0) { near(a[i], b[i], 1e-8, "B(z)"); } } } }
    }
    /// Field vertex with two internal h at slow external ones: its legs are opposite, so the correction is taken at their momentum.
    #[test]
    fn opposite() {
        let table = Table::new(UP * UP, &|z| std::array::from_fn(|i| (i + 1) as f64 * z / (1. + z))); let at = table.at(4.); let s = Spot::new(&table, &FULL, &[0., 2.], 1e-4, Kind::Two); for (w, e) in [(0, End::T1), (1, End::S1)] { let key = |form| Key { i: (0, e), j: (0, e), field: [0; 3], line: 0, grav: 0, form }; for k in 0..2 { let (x, y) = (s.whole(&key(Form::Pair), &FULL, 1, k), 1. + at[TWO + 2 * w + k]); assert!((x - y).abs() < 1e-3 * y, "{w} {k}: {x} {y}"); } let (x, y) = (s.whole(&key(Form::PairMass), &FULL, 1, 0), at[PAIR + w]); assert!((x - y).abs() < 1e-3 * y, "{w}: {x} {y}"); }
    }
    /// Limits: opposite momenta - the correction with two h; a slow external or internal leg - the correction with one fast h.
    #[test]
    fn limits() {
        let t = |z: f64| -> Shapes { std::array::from_fn(|i| if i < TWO { (i + 1) as f64 * z / (1. + z) } else { -(i as f64) * z / (2. + z) }) }; let table = Table::new(UP * UP, &t); let key = |i: End, form: Form| Key { i: (0, i), j: (0, End::T2), field: [-1, 0, 0], line: 0, grav: 0, form }; let free = |q: f64, l: f64, i: End, j: End| { let s = Spot::new(&table, &FULL, &[0., q], l, Kind::Two); let mut k = key(i, Form::Whole); k.j = (0, j); k.field = [-1, 0, 0]; s.whole(&k, &FULL, 1, 0) }; let base = |q: f64, l: f64| free(q, l, End::Mass, End::Mass) / Spot::new(&table, &FULL, &[0., q], l, Kind::Two).at[1][MASS];
        let got = |q: f64, l: f64, i: End| free(q, l, i, End::Mass) / base(q, l); let one = |z: f64, k: usize| 1. + table.at(z)[k];
        near(got(1.3, 1.3, End::S1), one(1.69, TWO + 2), 1e-9, "opposite"); near(got(1.3, 1e-3, End::S1), one(1.69, A), 1e-2, "slow external"); near(got(1e-3, 1.3, End::T1), one(1.69, A), 1e-2, "slow internal"); near(got(1.3, 1e-3, End::T1), one(1.69, ZP), 1e-2, "spin 2"); near(got(1.3, 1e-3, End::S2), one(1.69, A), 1e-2, "three h"); near(got(1e-3, 1.3, End::S2), one(1.69, TWO + 2), 1e-2, "three h, slow internal");
    }
    /// Vertices on the field line in the Limits rule. If the correction of the vertex with one h coincides with the field Z, the whole of it is [F(b) - F(a)] / (b - a), F = z Z, between its links, and two vertices give the product. With a fast external leg, the vertices with two h and with the Yukawa keep their own correction; with a slow one - the field Z and zero: a constant h does not couple to the Yukawa.
    #[test]
    fn middles() {
        let u = |z: f64, c: f64| c * z / (1. + z); let t = |z: f64| -> Shapes { let mut o = [0.; WORN]; (o[A], o[ZP], o[R], o[ZF]) = (u(z, 0.3), u(z, 0.3), u(z, -0.2), u(z, -0.2)); o[MASS] = u(z, 0.7); for w in 0..2 { o[PAIR + w] = u(z, 0.5 + w as f64); for k in 0..2 { o[TWO + 2 * w + k] = u(z, 1. + (2 * w + k) as f64); } } o }; let table = Table::new(UP * UP, &t);
        let (q, l) = ([0.6, 0.5], 1.1); let s = Spot::new(&table, &FULL, &q, l, Kind::Two); for k in 0..2 { let c = [0.3, -0.2][k]; let f = |n: i8| { let z = q[0] * q[0] + (q[1] + n as f64 * l).powi(2); (z, z * u(z, c)) }; let line = |a: i8, b: i8| { let (a, b) = (f(a), f(b)); 1. + (b.1 - a.1) / (b.0 - a.0) };
            near(s.middle((1, [1, 0, 0]), &FULL, 1, k)[0], line(0, 1), 1e-4, "one vertex"); near(s.middle((2, [1, -1, 0]), &FULL, 1, k)[0], line(-1, 0) * line(0, 1), 1e-4, "two vertices"); }
        let (fast, slow) = (Spot::new(&table, &FULL, &[0.01, 0.01], 1.3, Kind::Two), Spot::new(&table, &FULL, &[0.9, 0.9], 1e-3, Kind::Two)); let (p, z) = (1.69, 1.62);
        for wave in 0..2 { for k in 0..2 { let m = |s: &Spot, line: u8| s.middle((line, [0; 3]), &FULL, wave, k); near(m(&fast, 3)[0], 1. + u(p, 1. + (2 * wave + k) as f64), 1e-3, "fast, two h"); near(m(&slow, 3)[0], 1. + u(z, [0.3, -0.2][k]), 1e-3, "slow, two h"); near(m(&fast, 3)[1], u(p, 0.5 + wave as f64), 1e-3, "fast, Yukawa with two h"); assert!(m(&slow, 3)[1].abs() < 1e-3 * slow.ext[PAIR + wave] && slow.ext[PAIR + wave] > 0.);
            if wave == 1 { near(m(&fast, 1)[1], u(p, 0.7), 1e-3, "fast, Yukawa with one h"); near(m(&fast, 2)[1], u(p, 0.7) * (1. + u(p, [0.3, -0.2][k])), 1e-3, "fast, Yukawa and vertex"); assert!(m(&slow, 1)[1].abs() < 1e-3 * slow.ext[MASS]);
                // LineMass takes the same part with the Yukawa instead of a vertex on the line
                let key = |form: Form| Key { i: (0, End::T2), j: (0, End::T2), field: [1, 0, 0], line: 1, grav: 0, form }; let [x, y] = [Form::LineMass, Form::Whole].map(|f| s.whole(&key(f), &FULL, 1, k)); let [a, b] = s.middle((1, [1, 0, 0]), &FULL, 1, k); assert!(y.abs() > 1e-2 && b.abs() > 1e-2); near(x * a, y * b, 1e-12, "LineMass"); } } }
    }
    /// Vertex with one h on the field line: slow h - the derivative of z Z(z), slow field - the correction x, the ends are on equal footing.
    #[test]
    fn line_vertex() {
        let zed = |z: f64| 0.3 * z / (1. + z); let at = |z: f64| { let mut s = [0.; WORN]; s[ZF] = zed(z); s[ZP] = -zed(z); s }; let x = 0.7;
        for k in 0..2 { let sign = [-1., 1.][k]; let v = |a: f64, b: f64, h: f64| Spot::along_line(&FULL, 2, k, ((a, &at(a)), (b, &at(b))), (h, &at(h)), x);
            let d = |z: f64| sign * 0.3 * (z * (2. + z) / (1. + z).powi(2)); for z in [0.4, 3.] { assert!((v(z, z * (1. + 1e-4), 1e-5) - d(z)).abs() < 1e-4, "{} {}", v(z, z * (1. + 1e-4), 1e-5), d(z)); assert!((v(1e-6, z, z) - x).abs() < 1e-4); assert!((v(z, 1.3 * z, 0.5 * z) - v(1.3 * z, z, 0.5 * z)).abs() < 1e-12); }
        }
    }
    /// Exact limit p -> 0 without corrections: the sum of parts lacks only the common added term from the exponential parametrization of the metric - one for ψ (all three projections and spin 2) and phi, doubled with two h; for ψ and the Yukawa with two h also the square of the ψ rotation, the same for both. With two h the remainder of about 3 % is the boundary term of the top: the ball |q| < top after a change of coordinates is an ellipsoid. At eta_h = 0 and constant C, D it is absent, and everything agrees to 1e-4 (test exact_flat).
    #[test]
    fn exact() {
        let p = own(); let k = &Kernel::new(std::slice::from_ref(&p), 1, (1, 1), (5, 5), 4)[0]; let (one, two) = k.ward(None, 40.); let u = k.shift(&p, 40.)[0]; println!("{one:?} {two:?} {u}"); assert!(u.abs() > 0.02);
        for x in one { assert!((x + u).abs() < 0.03 * u.abs(), "one h: {x} {u}"); } for t in two { assert!((t[1] + 2. * u).abs() < 0.04 * (2. * u).abs(), "phi with two h: {} {u}", t[1]); let (a, b) = (t[0] + 2. * u, t[2]); assert!(b.abs() > 0.1 * u.abs() && (a - b).abs() < 0.2 * b.abs(), "ψ rotation: {a} {b}"); }
    }
    /// The same without the boundary term and without the non-covariant m, w_T - w, w_S - w: the equalities are exact, and the ψ rotation and the Yukawa with two h are -4 shift[1].
    #[test]
    fn exact_flat() {
        let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64| b.coef(&vec![a; b.z.len()]); let p = crate::own::Own { m: 0., wt: 0., ws: 0., cut: [0.041, -0.08], span: 1., eta: 0., c: f(0.05), d: f(0.6), full: true, cubes: None }.point(1., 0.); let k = &Kernel::new(std::slice::from_ref(&p), 1, (1, 1), (5, 5), 4)[0]; let (one, two) = k.ward(None, 40.); let [u, r] = k.shift(&p, 40.); println!("{one:?} {two:?} {u} {r}"); assert!(u.abs() > 0.02 && r.abs() > 5e-4);
        for x in one { assert!((x + u).abs() < 1e-5, "one h: {x} {u}"); } for t in two { for (x, y) in [(t[0], -2. * u - 4. * r), (t[1], -2. * u), (t[2], -4. * r)] { assert!((x - y).abs() < 2e-5, "two h: {t:?}, {x} {y}"); } }
    }
    /// Limit p -> 0 with corrections Z ψ, Z phi and Y of any size: field + graviton line with h0 (still_at) + field regulator (inner) is the exact loop; responses to a unit correction. With two h, "both legs on the graviton" is subtracted; it is taken by the rule and therefore only for a small correction.
    #[test]
    fn still() {
        let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64| b.coef(&vec![a; b.z.len()]); let p = crate::own::Own { m: 0.024, cubes: None, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: 0., c: f(0.05), d: f(0.6), full: true }.point(1., -0.029); let net = (4, 5); let k = &Kernel::new(std::slice::from_ref(&p), 1, (1, 1), net, 4)[0]; let x = &k.one[k.z.len() - 1]; let s = x.3.as_ref().unwrap(); let h = modes([0., 1.])[5];
        let parts = |f: &exact::Act, s_: &spin::Act, t: Option<(&Table, &Rule)>| -> [f64; 5] { let mut o = [0.; 5]; let both = s.line.sum(t, &|k| k == 2)[0]; for (i, q) in s.first.q.iter().enumerate() { let q: V4 = [0., 0., q[0], q[1]]; let z = dot(&q, &q); let (m, lines) = lines(&p, &h, &q); let (a, b) = (spin::still_at(&p, s_, &lines, &h, &m, &q)[1], exact::still_at(&p, f, &lines, &h, &m, &q)[1]); let (shape, rule) = t.map_or(([0.; WORN], ROUGH), |(t, r)| (t.at(z), *r)); let m = inner(&p, &h, &q, &shape, &rule)[0]; for (o, x) in o.iter_mut().zip([a[0] + m[0], b[0] + m[1], a[2] + m[4], a[1] + m[2], b[1] + m[3]]) { *o += s.w[i] * x; } } for k in 0..3 { o[2 + k] -= both[k]; } let (u, v) = (spin::field_of(&p, s_, 1e-3, UP, net, 4)[1], exact::field_of(&p, f, 1e-3, UP, net, 4)); o[3] += (u + 2. * o[0]) / 16.; o[4] += (v + 2. * o[1]) / 4.; o[0] += u; o[1] += v; o };
        let run = |f: &exact::Act, s: &spin::Act, two: bool| { let (a, b) = (exact::loops_of(&p, f, (true, two), 1e-3, UP, net, 4), spin::loops_of(&p, s, (true, two), 1e-3, UP, net, 4)); [b[2], a[0], b[6], b[7], a[2]] }; let (f0, s0) = Default::default(); let (a0, c0) = (parts(&f0, &s0, None), run(&f0, &s0, true));
        // the loops themselves: by the rule together with still_gap - the sum still_at
        let sum = |f: &exact::Act, s_: &spin::Act| -> [f64; 5] { let mut o = [0.; 5]; for (q, w) in s.held.0.q.iter().zip(&s.w) { let q: V4 = [0., 0., q[0], q[1]]; let (m, lines) = lines(&p, &h, &q); let (a, b) = (spin::still_at(&p, s_, &lines, &h, &m, &q)[0], exact::still_at(&p, f, &lines, &h, &m, &q)[0]); for (o, x) in o.iter_mut().zip([a[0], b[0], a[2], a[1], b[1]]) { *o += w * x; } } o };
        let m = 2.5; for e in [1e-3, 0.3] { for which in 0..3 { let l = vec![(e, m)]; let fa = exact::Act { z: if which == 1 { l.clone() } else { vec![] } }; let sa = spin::Act { z: if which == 0 { l.clone() } else { vec![] }, y: if which == 2 { l } else { vec![] } };
            let t = Table::new(UP * UP * 4., &|z| { let (a, (b, two)) = (exact::shapes(&fa, z), spin::slow(&sa, z)); let u = e * z / (z + m); let mut o = [0.; WORN]; o[[ZP, ZF, YUK][which]] = u; if which == 0 { o[BEND] = u * m / (z + m); } o[R] = a[0]; [o[MASS], o[A], o[ALONG], o[ACROSS], o[SHEAR]] = b; for w in 0..2 { o[PAIR + w] = two[w][0]; o[TWO + 2 * w] = two[w][1]; o[TWO + 2 * w + 1] = a[1 + w]; } o });
            let list = |s: zero::Start| [s.one[0], s.one[1], s.two[0], s.two[1], s.two[2]]; let (x, y, gap) = (list(start_of(k.still(Some((&t, &FULL)), 4))), list(start_of(sum(&fa, &sa))), list(k.still_gap((&t, &FULL), &fa, &sa, 4))); for i in 0..5 { assert!((x[i] + gap[i] - y[i]).abs() < 1e-6, "{e} {which} {i}: {} {} {}", x[i], gap[i], y[i]); }
            let (a, c) = (parts(&fa, &sa, Some((&t, &FULL))), run(&fa, &sa, e < 0.1));
            for i in 0..if e < 0.1 { 5 } else { 2 } { let (x, y) = ((a[i] - a0[i]) / e, (c[i] - c0[i]) / e); assert!((x - y).abs() < 5e-6, "{e} {which} {i}: {x} {y}"); assert!(y.abs() > 1e-5 || [[1, 4], [0, 3], [0, 3]][which].contains(&i) || (which == 1 && i == 2) || (which == 2 && [1, 4].contains(&i)), "{which} {i}: {y}"); } } }
    }
    /// Corrections exact as s -> 0 (order s, Yukawa with one h, Z and Y on the line) in the loop without external legs - change of the exchange swap, first order.
    #[test]
    fn against_swap() {
        let mut p = own(); p.eta = 0.1; let ep = 0.2; let v = Verts::new(); let u = |z: f64| z / (1. + z); let c = |k: usize| 0.3 - 0.1 * k as f64;
        let shape = |i: usize| move |z: f64| -> Shape { let mut o = Shape::default(); let x = c(i) * u(z); if i < PARTS { o.v[i] = x; } else { o.own[i - PARTS] = x; if i == PARTS + 1 { o.bend = c(i) * z / (1. + z).powi(2); } } o }; let e = 1e-5;
        let mesh = mesh_to(0., UP, 10, 10); let got = |t: &dyn Fn(f64) -> Shapes| -> [f64; 3] { let mut o = [0.; 3]; let rule = Rule { two: None, line: false, ..FULL }; for (q, w) in &mesh { let s = Spot { at: [t(dot(q, q)); 3], ext: [0.; WORN], two: [[0.; WORN]; 3], z: [1.; 3], p: 1., kind: Kind::Two }; let ps = [p.clone()]; Loop::new(&v, &ps, &[ep], Rate::Full, 5, 0., q).emit(true, Legs::All, &[(0, p.eta, ep)], Split::Fine, &mut |key, x| for k in 0..3 { o[k] += w * x[0][k].1 * s.whole(&key, &rule, 1, k / 2); }); } o }; let base = got(&|_| [0.; WORN]);
        for i in 0..PARTS + 3 { let f = shape(i); let t = |z: f64| -> Shapes { let f = f(z); let mut o = [0.; WORN]; o[MASS] = f.v[0]; o[A] = f.v[1]; o[ALONG] = f.v[2]; o[ACROSS] = f.v[3]; o[R] = f.v[4]; o[YUK] = f.own[0]; o[ZP] = f.own[1]; o[ZF] = f.own[2]; o[BEND] = f.bend; o.map(|x| x * e) }; let (a, b) = (got(&t), swap(&p, ep, Rate::Full, &f, UP, true, false)); for k in 0..3 { let x = (a[k] - base[k]) / e; assert!((x - b[k]).abs() < 2e-3 * (1e-3 + b[k].abs()), "{i} {k}: {x} {}", b[k]); } }
    }
}
