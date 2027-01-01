//! Second variation of the action on the wave. The metric is a series in nilpotent legs: 1 and 2 - the wave with momentum p and -p, 4 and 8 - the left and right mode. A mask is a set of legs, the coefficient at the full mask is the matrix element.
//! A function of the Laplacian on such a metric is chains of masks: f(Delta) = f[z0] + f[z0, z1] V + f[z0, z1, z2] V V, square brackets are divided differences.
use crate::cx::*;
pub type Ser = [Option<Vec<C4>>; 16];
pub fn ser() -> Ser { std::array::from_fn(|_| None) }
fn put(s: &mut Ser, m: usize, n: usize) -> &mut Vec<C4> { s[m].get_or_insert_with(|| vec![O; n]) }
/// Convolution over disjoint masks.
fn conv(a: &Ser, b: &Ser, n: usize, f: impl Fn(&[C4], &[C4], &mut [C4])) -> Ser { let mut o = ser(); for (i, x) in a.iter().enumerate() { let Some(x) = x else { continue }; for (j, y) in b.iter().enumerate() { if i & j != 0 { continue; } let Some(y) = y else { continue }; f(x, y, put(&mut o, i | j, n)); } } o }
fn mm(a: &[C4], b: &[C4], o: &mut [C4]) { for i in 0..4 { for k in 0..4 { let x = a[4 * i + k]; if x.zero() { continue; } for j in 0..4 { o[4 * i + j].acc(x, b[4 * k + j]); } } } }
pub fn matmul(a: &Ser, b: &Ser) -> Ser { conv(a, b, 16, mm) }
/// Keys of divided differences: order 1 (legs wave, 4, 8) - momenta p, i = q, o = q_j; order 2 - also 0, + and -.
pub const K1: [&str; 6] = ["p", "ip", "op", "i", "io", "o"];
pub const K2: [&str; 21] = ["p", "0p", "0pq", "+p", "+pp", "+pq", "pq", "-p", "-pq", "-pp", "pp", "0", "0q", "q", "+q", "+qq", "-q", "-qq", "qq", "+", "-"];
/// Contribution of the action: coefficients of w and of C, D with each key. S = -w sqrt g R - R C R / 2 + Ric D Ric - R D R / 3.
pub struct Act { pub w: R4, pub c: Vec<R4>, pub d: Vec<R4>, /** cubes R^3, R S^2, R C^2, S^3, C S S, C^3 with sqrt g; empty without --features cubes */ pub u: Vec<R4> }
/// Key numbers for chains of masks m0 < m1 < m2 (nested): instead of assembling and looking up a string for each term. NO - no key.
pub struct Keys { pub n: usize, one: [u8; 16], two: [[u8; 16]; 16], three: [[[u8; 16]; 16]; 16] }
const NO: u8 = 255;
impl Keys {
    /// name - sign of the momentum of the mask (as in K1, K2), keys - list of keys.
    pub fn new(name: &dyn Fn(usize) -> char, keys: &[&str]) -> Keys { let at = |c: &[usize]| -> u8 { let mut s: Vec<char> = c.iter().map(|m| name(*m)).collect(); s.sort(); let s: String = s.into_iter().collect(); keys.iter().position(|k| *k == s).map_or(NO, |i| i as u8) }; Keys { n: keys.len(), one: std::array::from_fn(|a| at(&[a])), two: std::array::from_fn(|a| std::array::from_fn(|b| at(&[a, b]))), three: std::array::from_fn(|a| std::array::from_fn(|b| std::array::from_fn(|c| at(&[a, b, c])))) } }
}
/// A series whose parts are shared by several actions.
type Sh = [Option<std::rc::Rc<Vec<C4>>>; 16];
fn keep(v: Option<Vec<C4>>) -> Option<std::rc::Rc<Vec<C4>>> { v.map(std::rc::Rc::new) }
/// Momenta of the masks.
pub struct Mom([[R4; 4]; 16]);
impl Mom { pub fn new(k: &[[R4; 4]; 4]) -> Mom { Mom(std::array::from_fn(|m| std::array::from_fn(|a| std::array::from_fn(|l| (0..4).filter(|b| m >> b & 1 == 1).map(|b| k[b][a][l]).sum())))) } }
/// Everything the action is made of, by masks: inverse metric, sqrt g, connection, Ricci and their contractions. A mask depends only on its legs, so for a pair of modes only the masks that have both are computed anew.
#[derive(Clone)]
pub struct Parts { gi: Sh, sg: [C4; 16], s1: Sh, gam: Sh, trg: Sh, ric: Sh, r: [C4; 16], rg: Sh, up: Sh, lt: Sh, gu: Sh, hh: Sh, /** Laplacian of Ricci and R of mask m0 on mask m1 */ v: [Sh; 16], v0: [[C4; 16]; 16], done: u16 }
/// Part m of the product of series a b: sum over i | j = m, i & j = 0.
fn at(a: &Sh, b: &Sh, m: usize, n: usize, f: impl Fn(&[C4], &[C4], &mut [C4])) -> Option<Vec<C4>> { let mut o: Option<Vec<C4>> = None; for i in 0..=m { if i & !m != 0 { continue; } if let (Some(x), Some(y)) = (&a[i], &b[m ^ i]) { f(x, y, o.get_or_insert_with(|| vec![O; n])); } } o }
#[inline(always)]
fn tr(a: &[C4], b: &[C4]) -> C4 { let mut o = O; for i in 0..4 { for j in 0..4 { o.acc(a[4 * i + j], b[4 * j + i]); } } o }
fn dot(a: &[C4], b: &[C4]) -> C4 { let mut o = O; for (a, b) in a.iter().zip(b) { o.acc(*a, *b); } o }
impl Default for Parts { fn default() -> Parts { let e = || -> Sh { std::array::from_fn(|_| None) }; let mut gi = e(); gi[0] = keep(Some((0..16).map(|i| if i % 5 == 0 { C4::r(1.) } else { O }).collect())); let mut sg = [O; 16]; sg[0] = C4::r(1.); Parts { lt: e(), up: e(), rg: e(), gi, sg, s1: e(), gam: e(), trg: e(), ric: e(), r: [O; 16], gu: e(), hh: e(), v: std::array::from_fn(|_| e()), v0: [[O; 16]; 16], done: 1 } } }
impl Parts {
    /// Parts of two series with a common wave: masks that do not have both modes at once.
    pub fn join(&self, b: &Parts) -> Parts { let mut o = self.clone(); let put = |o: &mut Sh, b: &Sh, m: usize| if o[m].is_none() { o[m] = b[m].clone(); }; for m in 1..16 { if b.done >> m & 1 == 0 || o.done >> m & 1 == 1 { continue; } for (o, b) in [(&mut o.gi, &b.gi), (&mut o.s1, &b.s1), (&mut o.gam, &b.gam), (&mut o.trg, &b.trg), (&mut o.ric, &b.ric), (&mut o.rg, &b.rg), (&mut o.up, &b.up), (&mut o.lt, &b.lt), (&mut o.gu, &b.gu), (&mut o.hh, &b.hh)] { put(o, b, m); } o.sg[m] = b.sg[m]; o.r[m] = b.r[m]; for m0 in 1..m { if m0 & !m == 0 { put(&mut o.v[m0], &b.v[m0], m); o.v0[m0][m] = b.v0[m0][m]; } } } o.done |= b.done; o }
    /// Extend by the masks from x (g - 1) that are not there yet. full is the full mask of the action: contractions needed only by the Laplacian are not taken on it.
    pub fn grow(&mut self, km: &Mom, x: &Ser, within: usize, full: usize) {
        let km = &km.0; let new: Vec<usize> = (1..=within).filter(|m| m & !within == 0 && self.done >> m & 1 == 0).collect();
        for &m in &new {
            let mut o = vec![O; 16]; for a in 1..=m { if a & !m != 0 { continue; } if let (Some(x), Some(g)) = (&x[a], &self.gi[m ^ a]) { mm(x, g, &mut o); } } for v in &mut o { *v = -*v; } self.gi[m] = keep(Some(o)); // (1 + X) gi = 1
            // d ln sqrt g = tr(gi dX) / 2 over the lowest leg of the mask
            let b = m & m.wrapping_neg(); let n = m ^ b; for t in 0..=n { if t & !n != 0 { continue; } let mut h = O; for a in 0..=t { if a & !t != 0 { continue; } if let (Some(g), Some(x)) = (&self.gi[t ^ a], &x[a | b]) { h += tr(g, x); } } let v = self.sg[n ^ t]; self.sg[m].acc(v, h.scale(0.5)); }
            self.s1[m] = keep(x[m].as_ref().map(|x| { let t: [C4; 64] = std::array::from_fn(|i| x[i % 16].ik(&km[m][i / 16])); (0..64).map(|i| { let (c, a, b) = (i / 16, i / 4 % 4, i % 4); (t[16 * a + 4 * b + c] + t[16 * b + 4 * a + c] - t[16 * c + 4 * a + b]).scale(0.5) }).collect() }));
            self.gam[m] = keep(at(&self.gi, &self.s1, m, 64, |g, s, o| for i in 0..4 { for c in 0..4 { let x = g[4 * i + c]; if x.zero() { continue; } for j in 0..16 { o[16 * i + j].acc(x, s[16 * c + j]); } } })); // Gamma^d_ab
            self.trg[m] = keep(self.gam[m].as_ref().map(|t| (0..4).map(|a| (0..4).fold(O, |s, c| s + t[16 * c + 4 * c + a])).collect()));
            let mut ric = at(&self.trg, &self.gam, m, 16, |t, g, o| for e in 0..4 { for j in 0..16 { o[j].acc(t[e], g[16 * e + j]); } });
            let v = at(&self.gam, &self.gam, m, 16, |g, h, o| for c in 0..4 { for b in 0..4 { for e in 0..4 { let x = g[16 * c + 4 * b + e]; for a in 0..4 { o[4 * a + b].acc(x, h[16 * e + 4 * a + c]); } } } }); if let (Some(o), Some(v)) = (&mut ric, v) { for (o, v) in o.iter_mut().zip(v) { *o = *o - v; } }
            if let (Some(g), Some(t)) = (&self.gam[m], &self.trg[m]) { let o = ric.get_or_insert_with(|| vec![O; 16]); for j in 0..16 { for c in 0..4 { o[j] += g[16 * c + j].ik(&km[m][c]); } o[j] = o[j] - t[j % 4].ik(&km[m][j / 4]); } }
            if let Some(o) = &mut ric { for a in 0..4 { for b in 0..a { let v = (o[4 * a + b] + o[4 * b + a]).scale(0.5); o[4 * a + b] = v; o[4 * b + a] = v; } } } self.ric[m] = keep(ric);
            for a in 1..=m { if a & !m == 0 { if let (Some(t), Some(g)) = (&self.ric[a], &self.gi[m ^ a]) { self.r[m] += tr(g, t); } } }
            self.done |= 1 << m; if m == full { continue; }
            self.rg[m] = keep(at(&self.ric, &self.gi, m, 16, mm)); self.up[m] = keep(at(&self.gi, &self.rg, m, 16, mm)); self.lt[m] = keep({ let mut o: Option<Vec<C4>> = None; for i in 0..=m { if i & !m != 0 { continue; } if let Some(t) = &self.up[m ^ i] { let o = o.get_or_insert_with(|| vec![O; 16]); for j in 0..16 { o[j].acc(self.sg[i], t[j]); } } } o });
            // contractions of the connection with the metric: Gamma^f = g^ec Gamma^f_ec, H^cf_a = g^ec Gamma^f_ea
            self.gu[m] = keep(at(&self.gi, &self.gam, m, 4, |g, h, o| for f in 0..4 { for j in 0..16 { o[f].acc(g[j], h[16 * f + j]); } }));
            self.hh[m] = keep(at(&self.gi, &self.gam, m, 64, |g, h, o| for e in 0..4 { for c in 0..4 { let x = g[4 * e + c]; if x.zero() { continue; } for f in 0..4 { for a in 0..4 { o[16 * c + 4 * f + a].acc(x, h[16 * f + 4 * e + a]); } } } }));
        }
        for m0 in 1..within { if m0 & !within != 0 || m0 == full { continue; } let want = new.iter().filter(|m| **m != full && **m != m0 && *m & m0 == m0).fold(0u16, |s, m| s | 1 << m); if want == 0 { continue; } if let Some(t) = self.ric[m0].clone() { for (o, v) in self.lap2(km, m0, &t, want).into_iter().enumerate() { if want >> o & 1 == 1 { self.v[m0][o] = keep(v); } } } let v = self.lap0(km, m0, self.r[m0], want); for m in 0..16 { if want >> m & 1 == 1 { self.v0[m0][m] = v[m]; } } }
    }
    /// Laplacian of the tensor t with mask m0 on the masks want.
    fn lap2(&self, km: &[[R4; 4]; 16], m0: usize, t: &[C4], want: u16) -> Ser {
        let need = |b: usize| (0..16).any(|m| want >> m & 1 == 1 && b & !m == 0); let mut n = ser(); n[m0] = Some((0..64).map(|i| t[i % 16].ik(&km[m0][i / 16])).collect());
        for (a, g) in self.gam.iter().enumerate() { let Some(g) = g else { continue }; if a & m0 != 0 || !need(a | m0) { continue; } let o = put(&mut n, a | m0, 64); for e in 0..4 { for c in 0..4 { for i in 0..4 { let x = g[16 * e + 4 * c + i]; if x.zero() { continue; } for j in 0..4 { let v = -(x * t[4 * e + j]); o[16 * c + 4 * i + j] += v; o[16 * c + 4 * j + i] += v; } } } } }
        let mut out = ser();
        for (b, n) in n.iter().enumerate() { let Some(n) = n else { continue }; for m in b..16 { if want >> m & 1 == 0 || b & !m != 0 { continue; } let a = m ^ b;
            let o = put(&mut out, m, 16); if let Some(g) = &self.gi[a] { for c in 0..4 { let mut x = O; for e in 0..4 { x += g[4 * e + c].ik(&km[b][e]); } if x.zero() { continue; } for j in 0..16 { o[j].acc(-x, n[16 * c + j]); } } }
            if let Some(g) = &self.gu[a] { for f in 0..4 { for j in 0..16 { o[j].acc(g[f], n[16 * f + j]); } } }
            if let Some(h) = &self.hh[a] { for c in 0..4 { for f in 0..4 { for i in 0..4 { let x = h[16 * c + 4 * f + i]; if x.zero() { continue; } for j in 0..4 { let v = x * n[16 * c + 4 * f + j]; o[4 * i + j] += v; o[4 * j + i] += v; } } } } }
        } }
        out
    }
    fn lap0(&self, km: &[[R4; 4]; 16], m0: usize, t: C4, want: u16) -> [C4; 16] { let mut o = [O; 16]; let n: [C4; 4] = std::array::from_fn(|c| t.ik(&km[m0][c])); for m in m0 + 1..16 { if want >> m & 1 == 0 || m0 & !m != 0 { continue; } let a = m ^ m0; if let Some(g) = &self.gi[a] { for e in 0..4 { for c in 0..4 { o[m].acc(-g[4 * e + c].ik(&km[m0][e]), n[c]); } } } if let Some(g) = &self.gu[a] { for f in 0..4 { o[m].acc(g[f], n[f]); } } } o }
    /// Action on the full mask.
    pub fn act(&self, km: &Mom, full: usize, keys: &Keys) -> Act {
        let km = &km.0; let (gi, gam, sg, r, ric) = (&self.gi, &self.gam, &self.sg, &self.r, &self.ric);
        let low = |m: usize| -> C4 { (1..=m).filter(|a| a & !m == 0).fold(O, |mut s, a| { s.acc(r[a], sg[m ^ a]); s }) }; let lr: [C4; 16] = std::array::from_fn(|m| if m & !full == 0 { low(m) } else { O });
        let u: Vec<R4> = if cfg!(feature = "cubes") { // curvature R^ab_cd of each mask of one or two legs, then Weyl
            let one = |m: usize| -> Option<(C4, Vec<C4>, Vec<C4>)> { let dl = |a: usize, b: usize| if a == b { 1. } else { 0. }; let mut rm = vec![O; 256]; for s in 1..=m { if s & !m != 0 { continue; } let Some(g) = &gi[m ^ s] else { continue }; let mut r = vec![O; 256]; // R^a_bcd
                    if let Some(h) = &gam[s] { for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 { r[64 * a + 16 * b + 4 * c + d] += h[16 * a + 4 * d + b].ik(&km[s][c]) - h[16 * a + 4 * c + b].ik(&km[s][d]); } } } } }
                    for t in 1..s { if t & !s != 0 { continue; } if let (Some(x), Some(y)) = (&gam[t], &gam[s ^ t]) { for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 { let o = &mut r[64 * a + 16 * b + 4 * c + d]; for e in 0..4 { o.acc(x[16 * a + 4 * c + e], y[16 * e + 4 * d + b]); o.acc(-x[16 * a + 4 * d + e], y[16 * e + 4 * c + b]); } } } } } } }
                    for a in 0..4 { for e in 0..4 { for b in 0..4 { let x = g[4 * b + e]; if x.zero() { continue; } for j in 0..16 { rm[64 * a + 16 * b + j].acc(x, r[64 * a + 16 * e + j]); } } } } }
                if rm.iter().all(|x| x.zero()) { return None; } let ri: Vec<C4> = (0..16).map(|i| (0..4).fold(O, |s, c| s + rm[64 * (i / 4) + 16 * c + 4 * (i % 4) + c])).collect(); let r = (0..4).fold(O, |s, a| s + ri[5 * a]);
                for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 { let v = ri[4 * b + d].scale(dl(a, c)) - ri[4 * b + c].scale(dl(a, d)) - ri[4 * a + d].scale(dl(b, c)) + ri[4 * a + c].scale(dl(b, d)); let o = &mut rm[64 * a + 16 * b + 4 * c + d]; *o = *o - v.scale(0.5) + r.scale((dl(a, c) * dl(b, d) - dl(a, d) * dl(b, c)) / 6.); } } } }
                let st = (0..16).map(|i| if i % 5 == 0 { ri[i] - r.scale(0.25) } else { ri[i] }).collect(); Some((r, st, rm)) };
            let all: Vec<Option<(C4, Vec<C4>, Vec<C4>)>> = (0..16).map(|m: usize| if m != 0 && m & !full == 0 && m.count_ones() <= 2 { one(m) } else { None }).collect(); let mut o = [[0.; L]; 6]; let full_dot = |x: &[C4], y: &[C4]| { let mut o = O; for i in 0..16 { for j in 0..16 { o.acc(x[16 * i + j], y[16 * j + i]); } } o };
            for x in 1..16usize { let Some(a) = &all[x] else { continue }; for y in 1..16usize { if x & y != 0 { continue; } let Some(b) = &all[y] else { continue }; for z in 1..16usize { if (x | y) & z != 0 { continue; } let Some(c) = &all[z] else { continue }; let g = sg[full ^ x ^ y ^ z]; if g.zero() { continue; } let mut v = [O; 6];
                v[0] = a.0 * b.0 * c.0; v[1] = a.0 * tr(&b.1, &c.1); v[2] = a.0 * full_dot(&b.2, &c.2); let mut t = vec![O; 16]; mm(&b.1, &c.1, &mut t); v[3] = tr(&a.1, &t);
                for p in 0..4 { for q in 0..4 { for m in 0..4 { for n in 0..4 { let w = a.2[64 * p + 16 * q + 4 * m + n]; if !w.zero() { v[4].acc(w, b.1[4 * m + p] * c.1[4 * n + q]); } } } } }
                let mut t = vec![O; 256]; for i in 0..16 { for k in 0..16 { let w = b.2[16 * i + k]; if w.zero() { continue; } for j in 0..16 { t[16 * i + j].acc(w, c.2[16 * k + j]); } } } v[5] = full_dot(&a.2, &t);
                for i in 0..6 { let w = v[i] * g; for l in 0..L { o[i][l] += w.re[l]; } } } } } o.to_vec() } else { vec![] };
        let mut out = Act { u, w: lr[full].re.map(|x| -x), c: vec![[0.; L]; keys.n], d: vec![[0.; L]; keys.n] };
        let mut add = |i: u8, v: C4, ricci: bool| { assert!(i != NO, "no key"); let i = i as usize; for l in 0..L { if ricci { out.d[i][l] += v.re[l]; } else { out.c[i][l] -= 0.5 * v.re[l]; out.d[i][l] -= v.re[l] / 3.; } } };
        let above = |m: usize| (m + 1..full).filter(move |n| n & !full == 0 && n & m == m); let set = |m: usize| above(m).fold(0u16, |s, n| s | 1 << n);
        for m0 in above(0) {
            add(keys.one[m0], lr[full ^ m0] * r[m0], false);
            for m1 in above(m0) { let v = self.v0[m0][m1]; add(keys.two[m0][m1], lr[full ^ m1] * v, false); let w = set(m1); if w == 0 { continue; } let u = self.lap0(km, m1, v, w); for m2 in above(m1) { add(keys.three[m0][m1][m2], lr[full ^ m2] * u[m2], false); } }
            let Some(t) = &ric[m0] else { continue }; let l = |m: usize| self.lt[full ^ m].as_ref(); if let Some(l) = l(m0) { add(keys.one[m0], dot(l, t), true); }
            for m1 in above(m0) { let Some(t) = &self.v[m0][m1] else { continue }; if let Some(l) = l(m1) { add(keys.two[m0][m1], dot(l, t), true); }
                let w = set(m1); if w == 0 { continue; } let u = self.lap2(km, m1, t, w); for m2 in above(m1) { if let (Some(l), Some(t)) = (l(m2), &u[m2]) { add(keys.three[m0][m1][m2], dot(l, t), true); } } }
        }
        out
    }
}
/// k - momenta of the legs, x - g - 1, full - full mask, keys - key numbers.
pub fn action(k: &[[R4; 4]; 4], x: &Ser, full: usize, keys: &Keys) -> Act { let km = Mom::new(k); let mut p = Parts::default(); p.grow(&km, x, full, full); p.act(&km, full, keys) }
/// g - 1 for g = e^{aM}(1 + h + c h^2)e^{aM}, a = (eps/4)(leg 1 + leg 2); h is a series with the legs of the modes. The second is the derivative with respect to c, where both modes are merged into one leg 4.
pub fn dress(sc: &[f64; 4], legs: usize, h: &Ser) -> (Ser, Ser) { let d = Dress::new(sc, legs); (d.first(h), d.second(h)) }
/// Factors of the wave e^{aM} over the masks of its legs, together with the dressed unity.
pub struct Dress { e: Ser, base: Ser }
impl Dress {
    pub fn new(sc: &[f64; 4], legs: usize) -> Dress {
        let mut e = ser(); let diag = |f: &dyn Fn(f64) -> f64| -> Vec<C4> { (0..16).map(|i| if i % 5 == 0 { C4::r(f(sc[i / 5])) } else { O }).collect() }; e[0] = Some(diag(&|_| 1.)); for b in [1, 2] { if legs & b != 0 { e[b] = Some(diag(&|s| s / 4.)); } } if legs & 3 == 3 { e[3] = Some(diag(&|s| s * s / 16.)); }
        let base = { let mut o = ser(); o[0] = Some(diag(&|_| 1.)); matmul(&matmul(&e, &o), &e) }; Dress { e, base }
    }
    fn wrap(&self, y: &Ser) -> Ser { matmul(&matmul(&self.e, y), &self.e) }
    /// g - 1 without c h^2.
    pub fn first(&self, h: &Ser) -> Ser { let mut y = h.clone(); y[0] = self.e[0].clone(); let mut g = self.wrap(&y); g[0] = None; g }
    /// Derivative with respect to c.
    pub fn second(&self, h: &Ser) -> Ser { let q = self.wrap(&{ let s = matmul(h, h); let mut o = ser(); for (m, t) in s.into_iter().enumerate() { if m & 12 == 12 { o[m] = t; } } o }); let mut o = ser(); for (m, t) in q.into_iter().enumerate() { if m & 12 == 12 { o[(m & 3) | 4] = t; } } for m in 1..4 { o[m] = self.base[m].clone(); } o }
}
