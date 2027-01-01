//! Sums of the quick loops without derivatives: the same formulas, but four points at a time and in contracted form. The loop needs only v Q v, (Q v)_b and Q_bb for each neighbour and two second-order sums, while rows by places are needed only by the reverse pass.
//! Most of the coefficients of the forms (from half to nine tenths) are zeros, here there are none; terms with different degrees of c = (1 - s) / 2 are added in advance.
use crate::{four::F4, quick::*};
const O: F4 = F4::ZERO;
/// Keys by tracks C, D, rho_T, rho_S, Y_T, Y_S; place W is taken by the number w, ONE by unity.
type Keys = [F4; LN * NK];
const W: usize = 6; const ONE: usize = 7;
fn spot(key: usize, lane: usize) -> usize { LN * key + lane }
/// Second-order place (w, C and D in K2) in Keys.
fn second(s: usize) -> usize { if s == 0 { W } else if s <= NK { spot(s - 1, 0) } else { spot(s - 1 - NK, 1) } }
/// First-order place (w, C and D by keys at, rho[q, q']) for neighbour o.
fn first(i: usize, at: &[usize; 6], o: usize, rho: usize) -> usize { match i { 0 => W, 1..=6 => spot(at[i - 1], 0), 7..=12 => spot(at[i - 7], 1), _ => spot(NQ[o], rho) } }
/// Polynomials of one form: outputs by groups, an output has two Keys places for each neighbour (the second may be ONE), the number of a group is the sum output x place x place.
struct Lean { mono: Vec<(i32, i32)>, /** start of the terms even in X, of the odd ones and the end */ out: Vec<[u32; 3]>, /** degree of P of an output */ deg: Vec<i32>, at: Vec<u8>, k: Vec<f64>, /** ends of the groups */ end: Vec<usize>, place: [Vec<[u16; 2]>; 2] }
/// Output of the original form: group, places for both neighbours, factor.
type Use = (usize, [[usize; 2]; 2], f64);
impl Lean {
    fn new(p: &Poly, groups: usize, uses: &[Use]) -> Lean {
        let mut all: Vec<(usize, [[usize; 2]; 2], i32, Vec<f64>)> = vec![]; for (o, (g, at, f)) in uses.iter().enumerate() { let at = at.map(|a| [a[0].min(a[1]), a[0].max(a[1])]); match all.iter_mut().find(|a| (a.0, a.1) == (*g, at)) { Some(a) => { assert_eq!(a.2, p.deg[o]); for (a, r) in a.3.iter_mut().zip(p.row(o)) { *a += f * r; } } None => all.push((*g, at, p.deg[o], p.row(o).map(|r| f * r).collect())) } } all.sort_by_key(|a| a.0);
        // each group and each half of the output is padded with zeros up to a multiple of four: loops without a remainder are twice faster
        let mut full = vec![]; for g in 0..groups { let mut n = 0; full.extend(all.iter().filter(|a| a.0 == g).cloned().inspect(|_| n += 1)); let d = full.last().map_or(0, |a| a.2); while n % 4 != 0 { full.push((g, [[ONE; 2]; 2], d, vec![0.; p.mono.len()])); n += 1; } } let all = full;
        let mut q = Lean { mono: p.mono.clone(), out: vec![], deg: vec![], at: vec![], k: vec![], end: (0..groups).map(|g| all.partition_point(|a| a.0 <= g)).collect(), place: [0, 1].map(|o| all.iter().map(|a| a.1[o].map(|i| i as u16)).collect()) }; assert!(q.mono.len() <= 64 && all.len() <= MOST);
        for (_, _, d, r) in &all { let big = r.iter().fold(0f64, |m, v| m.max(v.abs())); let start = q.at.len() as u32; let mut half = |a: usize, b: usize| { for i in a..b { if r[i].abs() > 1e-14 * big { q.at.push(i as u8); q.k.push(r[i]); } } while q.at.len() % 4 != 0 { q.at.push(0); q.k.push(0.); } q.at.len() as u32 }; let (odd, end) = (half(0, p.even), half(p.even, p.mono.len())); q.out.push([start, odd, end]); q.deg.push(*d); } q
    }
    /// Coefficients at the given p: the factor P^deg is included.
    fn at(&self, up: &[f64; 12]) -> Vec<f64> { let mut v = self.k.clone(); for ([a, _, b], d) in self.out.iter().zip(&self.deg) { for v in &mut v[*a as usize..*b as usize] { *v *= up[*d as usize]; } } v }
    /// Outputs at -X (if requested) and X; m is from at.
    #[inline(always)]
    fn eval(&self, m: &[f64], k: &[F4; 16], x: &[F4; 16], low: bool, o: &mut [[F4; MOST]; 2]) {
        let mut c = [O; 64]; for (c, (a, b)) in c.iter_mut().zip(&self.mono) { *c = k[(a + LOW) as usize] * x[*b as usize]; }
        let part = |a: u32, b: u32| { let (at, m) = (&self.at[a as usize..b as usize], &m[a as usize..b as usize]); let mut s = [O; 4]; for (i, m) in at.chunks_exact(4).zip(m.chunks_exact(4)) { for l in 0..4 { s[l] = c[(i[l] & 63) as usize].madd(F4::all(m[l]), s[l]); } } (s[0] + s[1]) + (s[2] + s[3]) };
        let [lo, hi] = o; for ((r, lo), hi) in self.out.iter().zip(lo).zip(hi) { let (u, v) = (part(r[0], r[1]), part(r[1], r[2])); if low { *lo = u - v; } *hi = u + v; }
    }
    /// Numbers of the groups for neighbour o from outputs e.
    #[inline(always)]
    fn dot<const G: usize>(&self, e: &[F4; MOST], o: usize, k: &Keys) -> [F4; G] { let mut a = 0; let at = &self.place[o][..]; std::array::from_fn(|g| { let b = self.end[g]; let mut s = [O; 4]; let (e, at) = (&e[a..b], &at[a..b]); a = b; let f = |i: &[u16; 2]| { const M: usize = LN * NK - 1; k[(i[0] as usize).min(M)] * k[(i[1] as usize).min(M)] }; for (e, i) in e.chunks_exact(4).zip(at.chunks_exact(4)) { for l in 0..4 { s[l] = e[l].madd(f(&i[l]), s[l]); } } (s[0] + s[1]) + (s[2] + s[3]) }) }
}
/// Largest number of outputs of a form.
const MOST: usize = 76;
/// Forms of the tensor wave of one branch: one - groups "v Q v without b", "Q_ib v_i", "Q_bb" for each of three powers of 1 / q'^2; side - second order and -nabla^2 for the same; mid - the same without the neighbour. Then the forms of the scalar wave (tt.rs).
struct Slim { tens: [[Lean; 3]; 2], raw: [Lean; 5] }
impl Slim {
    fn new(f: &Forms, c: f64) -> Slim {
        let w = |n: usize| c.powi(n as i32);
        let tens = [0, 1].map(|b| { let t = &f.tens[b]; let at: [[usize; 6]; 2] = [0, 1].map(|o| [KP, KPQ, NP[o], KQ, NQ[o], NB[o]]); const B: usize = N1 - 1; let place = |i: usize| [0, 1].map(|o| first(i, &at[o], o, 2 + b));
            // in quick the off-diagonal term (and the diagonal one of first degree in c) enters v Q v twice
            let one: Vec<Use> = t.oat.iter().map(|(i, j, n, g)| { assert!(*i != B || (*j == B && *n != 1)); let (g, u, v) = (3 * *g as usize, place(*i), place(*j)); if *i == B { (g + 2, [[ONE; 2]; 2], w(*n)) } else if *j == B { (g + 1, [0, 1].map(|o| [u[o], ONE]), w(*n)) } else { (g, [0, 1].map(|o| [u[o], v[o]]), w(*n) * if i != j || *n == 1 { 2. } else { 1. }) } }).collect();
            let two = |s: usize| if s == BB { (1, ONE) } else { (0, second(s)) }; let side: Vec<Use> = t.sat.iter().map(|(s, n, g)| { let (a, b) = (two(s[0]), two(s[1])); assert_eq!(a.0, b.0); (2 * *g as usize + a.0, [[a.1, ONE], [b.1, ONE]], w(*n)) }).collect(); let mid: Vec<Use> = t.mat.iter().map(|(s, n)| { let a = two(*s); (a.0, [[a.1, ONE]; 2], w(*n)) }).collect(); [Lean::new(&t.one, 9, &one), Lean::new(&t.side, 6, &side), Lean::new(&t.mid, 2, &mid)] });
        // first order by the places of the neighbour - forms 0 and 2, second by K2 - 1, 3 and 4; the groups are the structures T, B, H
        let at: [[usize; 6]; 2] = [0, 1].map(|o| [KP, NP[o], KPQ, NB[o], NQ[o], KQ]); let raw = [0, 1, 2, 3, 4].map(|r| { let t = &f.raw[r]; let u: Vec<Use> = t.at.iter().map(|(i, s, n)| (*s, [0, 1].map(|o| [if r % 2 == 0 && r < 4 { assert!(*i < N1 - 1); first(*i, &at[o], o, 0) } else { second(*i) }, ONE]), w(*n))).collect(); Lean::new(&t.p, 3, &u) }); Slim { tens, raw }
    }
    /// One copy per value of c: there are only a few of them per program.
    fn of(c: f64) -> &'static Slim { static ALL: std::sync::Mutex<Vec<(u64, &'static Slim)>> = std::sync::Mutex::new(vec![]); let mut all = ALL.lock().unwrap(); if let Some(s) = all.iter().find(|s| s.0 == c.to_bits()) { return s.1; } let s: &'static Slim = Box::leak(Box::new(Slim::new(forms(), c))); all.push((c.to_bits(), s)); s }
    fn all(&self) -> impl Iterator<Item = &Lean> { self.tens.iter().flatten().chain(&self.raw) }
}
/// Outputs of the forms at four points, common to all states: in order Slim::all, for neighbours q - p and q + p.
type Shape = [[[F4; MOST]; 2]; 11];
/// Four points: external P = p^2, X = p q_x, |q_perp|^2, weight, squares of q - p, q, q + p and shares of the neighbours.
struct Spot { pp: f64, xx: F4, r: F4, wt: F4, z: [F4; 3], f: [f64; 2] }
/// Loop of one branch: v Q v, (Q v)_b and Q_bb of the neighbours, second order a2 and -nabla^2 in it b2, volume vol (quick::merge).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn merge(k: &Keys, g: &[[F4; 3]; 2], f: [f64; 2], b: usize, q: &[[F4; 3]; 2], a2: F4, b2: F4, vol: f64) -> F4 {
    let (r, y) = (2 + b, 4 + b); let (y0, g0) = (k[spot(KQ, y)], g[b][1]); let yg = y0 * g0 * g0; let (mut a2, mut y2, mut t) = (k[spot(KQQ, r)].madd(b2, a2), k[spot(KQQ, y)] * b2, O);
    for o in 0..2 { if f[o] == 0. { continue; } let [aa, ba, bb] = q[o]; let bb = bb * f[o]; a2 = k[spot(NQQ[o], r)].madd(bb, a2); y2 = k[spot(NQQ[o], y)].madd(bb, y2); t = (g[b][2 * o] * f[o]).madd(yg * aa - k[spot(NQ[o], y)] * g0 * ba, t); } t + (y2 + y0 * vol) * g0 - yg * a2
}
/// quick::tens: loop of branch b in S_D.
#[inline(always)]
fn tens(t: &[Lean; 3], sh: &[[[F4; MOST]; 2]], b: usize, k: &Keys, g: &[[F4; 3]; 2], at: &Spot, gi: &[F4; 2]) -> F4 {
    let [mut a2, mut b2]: [F4; 2] = t[2].dot(&sh[2][1], 1, k); let mut q = [[O; 3]; 2];
    for o in 0..2 { let up = |a: F4, b: F4, c: F4| c.madd(gi[o], b).madd(gi[o], a); let s: [F4; 6] = t[1].dot(&sh[1][o], o, k); a2 += up(s[0], s[2], s[4]); b2 += up(s[1], s[3], s[5]); if at.f[o] == 0. { continue; }
        let s: [F4; 9] = t[0].dot(&sh[0][o], o, k); let [aa, ba, bb] = [0, 1, 2].map(|i| up(s[i], s[3 + i], s[6 + i])); let v = k[spot(NQ[o], 2 + b)]; q[o] = [(ba * 2. + bb * v).madd(v, aa), bb.madd(v, ba), bb]; }
    merge(k, g, at.f, b, &q, a2, b2, 0.)
}
/// quick::curved: TT and scalar loops in S_C.
#[inline(always)]
fn curved(t: &[Lean; 5], sh: &[[[F4; MOST]; 2]], k: &Keys, g: &[[F4; 3]; 2], at: &Spot) -> F4 {
    let (pp, px) = (at.pp, at.xx); let z = at.z[1]; let zz = z * z; let zi = z.inv(); let sk = at.r * zi; let w = k[W]; let (cq, dq) = (k[spot(KQ, 0)], k[spot(KQ, 1)]);
    // TT: helicities 2, 1, 0 with multiplicity 2, 2, 1
    let (mut a2, mut b2) = (O, O); let mut q = [[O; 3]; 2];
    for o in 0..2 { let xx = [-px, px][o]; let kj = at.z[2 * o]; let ki = kj.inv(); let m: [F4; 3] = t[0].dot(&sh[0][o], o, k); let co = (z + xx) * (zi * ki).root(); let pi = (sk * at.r * ki).root() * pp; let own = [(z * 3. + kj) * w * 0.125 + (zz * dq * 3. + kj * kj * k[spot(NB[o], 1)]) * 0.125, (z + kj) * w + zz * dq + kj * kj * k[spot(NB[o], 1)]]; let vb = k[spot(NQ[o], 2)]; let mean = z * 0.75 + kj * 0.25; let bw = z * 6. + xx * 6. + 4. * pp; let sum = z + kj + pp;
        for (n, s0, s1, e) in [(2., F4::all(1.), O, m[0]), (2., co, pi * 0.5, m[0] * co + m[1] * pi * 0.5), { let (a, b, c) = ((co * co * 2. + 1.) * (1. / 3.), pi * co * (2. / 3.), pi * pi * (2. / 3.)); (1., a, b, m[0] * a + m[1] * b + m[2] * c) }] {
            let nn = s0 * s0 * 16.; let s4 = s1 * 4.; b2 += (nn * mean - s0 * (bw * s0 + s4) * 4.) * n; a2 += (s0 * e * 4. + nn * own[0]) * n; let lb = -(sum * s0 + s4); let x = lb.madd(vb, s0.madd(own[1], e)); let xn = x * n; q[o][0] = xn.madd(x, q[o][0]); q[o][1] = xn.madd(lb, q[o][1]); q[o][2] = (lb * n).madd(lb, q[o][2]); } }
    let u: [F4; 3] = t[1].dot(&sh[1][1], 1, k); let s1 = sk * (5. / 3. * pp); a2 += u[0] * 5. + u[1] * s1 + u[2] * sk * sk * (2. / 3. * pp * pp) - (z * w + zz * dq) * 40.; b2 += (z * 20. + 36. * pp) * 5. + s1 * 16.; let one = merge(k, g, at.f, 0, &q, a2, b2, -80.);
    // scalar
    let i0 = zi * zi * (4. / 3.); let xq = px * px; let own = z * w * 0.25 + zz * cq * 0.75; let [u]: [F4; 1] = t[3].dot(&sh[3][1], 1, k); let n2 = (z * (4. * pp) + xq * 2.) * i0; let mut a2 = u * i0 + n2 * own; let mut b2 = (z * (4. * pp * pp) + zz * (30. * pp) + xq * (2. * pp) + zz * z * 3. + z * xq * 6.) * i0 - n2 * z; let mut q = [[O; 3]; 2];
    for o in 0..2 { let xx = [-px, px][o]; let kj = at.z[2 * o]; let ki = kj.inv(); let nn = zi * ki * (4. / 3.); let [e]: [F4; 1] = t[2].dot(&sh[2][o], o, k); let e = e * nn; let n1 = (xq - z * (2.5 * pp) - xx * (1.5 * pp)) * nn; let bw = -((z + xx) * (1.5 * pp * pp) + zz * (7.5 * pp) + z * xx * (13.5 * pp) + xq * (6. * pp) + zz * z * 1.5 + zz * xx * 4.5 + z * xq * 3.) * nn; let cj = kj * kj * k[spot(NB[o], 0)];
        b2 += n1 * (n1 * (z * 0.75 + kj * 0.25) - bw); a2 -= n1 * (e + n1 * ((z * 3. + kj) * w + zz * cq * 9. + cj * 3.) * 0.0625); let lb = bw - n1 * (z + kj) * 0.5; let x = e + n1 * ((z + kj) * w + (zz * cq + cj) * 3.) * 0.125 + lb * k[spot(NQ[o], 3)]; q[o] = [x * x, x * lb, lb * lb];
        let f = (xx * 2. - pp) * (z * pp - xq) * ki * ki * i0; let h = f * (xx * 4. - z * 4. + 2. * pp); let [u]: [F4; 1] = t[4].dot(&sh[4][o], o, k); b2 += f * (z * (14. * pp) + xx * (16. * pp) - zz * 4. - z * xx * 4. + 2. * pp * pp) - h * z; a2 += f * u + h * own; }
    one + merge(k, g, at.f, 1, &q, a2, b2, -16.)
}
/// quick::swap and quick::trade: scalar - TT exchange in S_C and S_D; b = 0: mode q is TT, the neighbour scalar, b = 1 - the other way round. The answer is [S_D, S_C].
#[inline(always)]
fn trade(k: &Keys, g: &[[F4; 3]; 2], at: &Spot, c: f64) -> [F4; 2] {
    let pp = at.pp; let w = k[W]; let s0 = 1. - 2. * c; let (cp, dp) = (k[spot(KP, 0)], k[spot(KP, 1)]); let mut sum = [O; 2];
    for o in (0..2).filter(|o| at.f[*o] != 0.) { let dq = k[spot(NQ[o], 1)]; for b in 0..2 { let (kk, z) = if b == 0 { (at.z[1], at.z[2 * o]) } else { (at.z[2 * o], at.z[1]) }; let (sc, scp, ttp) = if b == 0 { (NB[o], NP[o], KPQ) } else { (KQ, KPQ, NP[o]) }; let (csc, cscp, dscp, dttp) = (k[spot(sc, 0)], k[spot(scp, 0)], k[spot(scp, 1)], k[spot(ttp, 1)]); let zi = z.inv(); let y = k[spot(KQ, 4 + b)] * g[b][1] * g[b][1] * g[1 - b][2 * o] * at.f[o];
        { let v = kk * 3. - z * 3. + pp + (z - kk * 2. - 2. * pp) * (2. * c); let vq = v * zi; let u = z * csc + z * cscp * (3. * pp) - vq * cp * pp + kk * (dttp * (kk * 2. - z * 3.) + dq * (kk * 2. - 3. * pp) + dscp * (kk * 3. - z * 2. - 2. * pp)) * (1. / 6.) - (vq + 2.) * w * (1. / 3.); let ru = at.r * u * kk.inv(); sum[1] = (ru * ru).madd(y, sum[1]); }
        // rows a, b, g in w, C(z), D(p), D[z, kk], D[z, p], D[p, kk]
        let (pk, qk, qp) = ((z - kk - pp) * 0.5, -(z + kk - pp) * 0.5, (kk - z - pp) * 0.5); let base = (w + dp * pp) * pp; let (oa, ob) = (qk * zi * 2. - s0, zi * (4. * s0)); let (kd, pd) = (kk * dq * 2., dscp * (2. * pp)); let tail = kk * dttp * pp; let va = oa * base + w * pp + z * csc * (3. * pp) + kd * qp * (qp + 0.5 * pp) + pd * qk * (qk + kk * 0.5) - tail * (kk + z + pp) * 0.5; let vb = ob * base + (kd * qp + pd * qk - tail) * 2.; let vg = kd + pd;
        let m = kk * pp; let c = (pk * pk * m.inv()).cap(1.); let s = -c + 1.; let ss = s * s; let c4 = c * (4. / 45.); let aa = c * (c4 + 22. / 45.) + 19. / 45.; let ab = pk * s * (s * (4. / 45.) - 1. / 3.); let mss = m * ss; let bb = mss * (c4 + 0.1); let ah = mss * (c * 2. + 1.) * (2. / 45.); let bh = mss * pk * s * (-4. / 45.); let hh = mss * mss * (4. / 45.);
        sum[0] = (va * (aa * va + (ab * vb + ah * vg) * 2.) + vb * (bb * vb + bh * vg * 2.) + hh * vg * vg).madd(y, sum[0]); } } sum
}
/// Powers of x from -low to 15 - low.
#[inline(always)]
fn powers(x: F4, low: i32) -> [F4; 16] { let mut o = [F4::all(1.); 16]; let l = low as usize; if l > 0 { let y = x.inv(); for i in (0..l).rev() { o[i] = o[i + 1] * y; } } for i in l + 1..16 { o[i] = o[i - 1] * x; } o }
/// The same at complex couplings C, D and w, momenta and regulator real: re and im are couplings with one set of segments, im has zeros instead of rho and Y. The answer is the real and imaginary parts of [S_D, S_C].
/// The integrand is a polynomial of degree not higher than five in the couplings and the propagators 1 / A together. So the propagators are taken complex exactly, and the expression is computed by the previous formulas at six real points re + t im and transferred to t = i without error.
pub(crate) fn turned(re: &Links, im: &Links, p: f64, at: &[(f64, f64, f64)], fw: [f64; 2]) -> [[f64; 2]; 2] { turned_by::<6>(re, im, p, at, fw) }
fn turned_by<const T: usize>(re: &Links, im: &Links, p: f64, at: &[(f64, f64, f64)], fw: [f64; 2]) -> [[f64; 2]; 2] {
    let t: [f64; T] = std::array::from_fn(|j| (std::f64::consts::PI * (2 * j + 1) as f64 / (2 * T) as f64).cos()); let mix: [[f64; 2]; T] = std::array::from_fn(|j| (0..T).filter(|k| *k != j).fold([1., 0.], |[a, b], k| { let d = t[j] - t[k]; [(-a * t[k] - b) / d, (a - b * t[k]) / d] }));
    assert!(re.2.0 == 0. && re.2.1 == 0. && im.2.0 == 0. && im.2.1 == 0. && re.0.mid == im.0.mid, "couplings at s = m = 0 on the same segments"); let pp = p * p; let c = 0.5; let fm = Slim::of(c); let up: [f64; 12] = std::array::from_fn(|i| pp.powi(i as i32)); let num: Vec<Vec<f64>> = fm.all().map(|l| l.at(&up)).collect(); let mut sh: Shape = [[[O; MOST]; 2]; 11]; let mut x = [[0., pp, 0., 0., 0.]; 4];
    let mut ks = [re, im].map(|(g, f, (_, _, w))| { let mut k = [[0.; LN]; NK]; g.fixed(f, &x[0], &mut k); let mut q = [O; LN * NK]; q[W] = F4::all(*w); ([k; 4], q) }); ks[0].1[ONE] = F4::all(1.); let mut sum = [[O; 2]; T];
    for four in at.chunks(4) { let four: [(f64, f64, f64); 4] = std::array::from_fn(|i| { let q = four[i.min(four.len() - 1)]; if i < four.len() { q } else { (q.0, q.1, 0.) } });
        for ((qx, y, _), x) in four.iter().zip(&mut x) { let r = y * y; x[2] = qx * qx + r; x[3] = (qx - p).powi(2) + r; x[4] = (qx + p).powi(2) + r; } let col = |i: usize| F4::set(x.map(|x| x[i])); let y = F4::set(four.map(|q| q.1)); let spot = Spot { pp, xx: F4::set(four.map(|q| q.0)) * p, r: y * y, wt: F4::set(four.map(|q| q.2)), z: [col(3), col(2), col(4)], f: fw };
        let (kp, px) = (powers(spot.z[1] * (1. / pp), LOW), powers(spot.xx * (1. / pp), 0)); for (i, ((l, m), o)) in fm.all().zip(&num).zip(&mut sh).enumerate() { l.eval(m, &kp, &px, !matches!(i, 2 | 5 | 7 | 9), o); } let gi = [spot.z[0].inv(), spot.z[2].inv()];
        for ((g, f, _), (lane, k)) in [re, im].iter().zip(&mut ks) { for (k, x) in lane.iter_mut().zip(&x) { g.keys(f, x, k); } for i in 0..NK { for l in 0..6 { k[LN * i + l] = F4::set(std::array::from_fn(|j| lane[j][i][l])); } } }
        // denominators of both branches and their inverses, [part][branch][neighbour]
        let den = [0, 1].map(|n| { let k = &ks[n].1; let v = |i: usize, l: usize| k[LN * [NB[0], KQ, NB[1]][i] + l]; let w = k[W]; [std::array::from_fn::<F4, 3, _>(|i| { let z = spot.z[i]; (v(i, 1) * z + w) * z * 0.5 + v(i, 2) }), std::array::from_fn(|i| { let z = spot.z[i]; v(i, 3) - (v(i, 0) * z * 3. + w) * z * 0.25 })] });
        let mut g = den; for b in 0..2 { for i in 0..3 { let (a, d) = (den[0][b][i], den[1][b][i]); let n = (a * a + d * d).inv(); g[0][b][i] = a * n; g[1][b][i] = -d * n; } }
        for (t, sum) in t.iter().zip(&mut sum) { let k: Keys = std::array::from_fn(|i| ks[0].1[i] + ks[1].1[i] * *t); let g = [0, 1].map(|b| [0, 1, 2].map(|i| g[0][b][i] + g[1][b][i] * *t));
            let u = trade(&k, &g, &spot, c); let loops = tens(&fm.tens[0], &sh[..3], 0, &k, &g, &spot, &gi) + tens(&fm.tens[1], &sh[3..6], 1, &k, &g, &spot, &gi); sum[0] = spot.wt.madd(loops * 0.5 + u[0] * (45. / 36. / 240.), sum[0]); sum[1] = spot.wt.madd(curved(&fm.raw, &sh[6..], &k, &g, &spot) * (1. / 32.) + u[1] * (pp * pp / 16.), sum[1]); }
    }
    [0, 1].map(|n| [0, 1].map(|s| sum.iter().zip(&mix).map(|(v, m)| v[s].total() * m[n]).sum()))
}
/// Both waves of momentum p on the points at (weight as in halves) for each of the states; the answer is [S_D, S_C] without ghosts and without the factors 240 / p^4 and 16 / p^4. fw - shares of the neighbours q - p and q + p.
pub(crate) fn sums(ls: &[Links], p: f64, at: &[(f64, f64, f64)], fw: [f64; 2]) -> Vec<[f64; 2]> {
    let pp = p * p; let s = ls[0].2.0; assert!(ls.iter().all(|l| l.2.0 == s), "the states have different s"); let c = 0.5 * (1. - s); let fm = Slim::of(c); let up: [f64; 12] = std::array::from_fn(|i| pp.powi(i as i32)); let num: Vec<Vec<f64>> = fm.all().map(|l| l.at(&up)).collect(); let mut sh: Shape = [[[O; MOST]; 2]; 11]; let mut x = [[0., pp, 0., 0., 0.]; 4];
    // keys without q are the same at all points
    let mut ks: Vec<([[V8; NK]; 4], Keys, [F4; 2])> = ls.iter().map(|(g, f, (_, _, w))| { let mut k = [[0.; LN]; NK]; g.fixed(f, &x[0], &mut k); let mut q = [O; LN * NK]; q[W] = F4::all(*w); q[ONE] = F4::all(1.); ([k; 4], q, [O; 2]) }).collect();
    let mut last; for four in at.chunks(4) { let four: &[(f64, f64, f64); 4] = match four.try_into() { Ok(f) => f, Err(_) => { /* the remainder is padded with the last point with zero weight */ last = std::array::from_fn(|i| { let q = four[i.min(four.len() - 1)]; if i < four.len() { q } else { (q.0, q.1, 0.) } }); &last } };
        for ((qx, y, _), x) in four.iter().zip(&mut x) { let r = y * y; x[2] = qx * qx + r; x[3] = (qx - p).powi(2) + r; x[4] = (qx + p).powi(2) + r; } let col = |i: usize| F4::set(x.map(|x| x[i])); let y = F4::set(four.map(|q| q.1)); let spot = Spot { pp, xx: F4::set(four.map(|q| q.0)) * p, r: y * y, wt: F4::set(four.map(|q| q.2)), z: [col(3), col(2), col(4)], f: fw };
        let (kp, px) = (powers(spot.z[1] * (1. / pp), LOW), powers(spot.xx * (1. / pp), 0)); for (i, ((l, m), o)) in fm.all().zip(&num).zip(&mut sh).enumerate() { /* mid and the second-order forms are taken only at X */ l.eval(m, &kp, &px, !matches!(i, 2 | 5 | 7 | 9), o); } let gi = [spot.z[0].inv(), spot.z[2].inv()];
        for ((g, f, (_, m, w)), (lane, k, sum)) in ls.iter().zip(&mut ks) {
            for (k, x) in lane.iter_mut().zip(&x) { g.keys(f, x, k); } for i in 0..NK { let half = |a: usize| F4::turn(std::array::from_fn(|l| F4::set(std::array::from_fn(|j| lane[l][i][a + j])))); let (a, b) = (half(0), half(4)); k[LN * i..LN * i + 4].copy_from_slice(&a); k[LN * i + 4..LN * i + 6].copy_from_slice(&b[..2]); }
            let v = |i: usize, l: usize| k[LN * [NB[0], KQ, NB[1]][i] + l]; let g = [std::array::from_fn(|i| { let z = spot.z[i]; ((v(i, 1) * z + *w) * z * 0.5 + v(i, 2) + 0.5 * m).inv() }), std::array::from_fn(|i| { let z = spot.z[i]; (v(i, 3) - (v(i, 0) * z * 3. + *w) * z * 0.25 + 0.5 * m).inv() })];
            let t = trade(k, &g, &spot, c); let loops = tens(&fm.tens[0], &sh[..3], 0, k, &g, &spot, &gi) + tens(&fm.tens[1], &sh[3..6], 1, k, &g, &spot, &gi); sum[0] = spot.wt.madd(loops * 0.5 + t[0] * (45. / 36. / 240.), sum[0]); sum[1] = spot.wt.madd(curved(&fm.raw, &sh[6..], k, &g, &spot) * (1. / 32.) + t[1] * (pp * pp / 16.), sum[1]); }
    }
    ks.into_iter().map(|k| k.2.map(|s| s.total())).collect()
}
#[cfg(test)]
mod tests {
    use crate::{flow::Y, quick::Field};
    /// Complex couplings: with zero imaginary part - the previous sums; S(x + i v) is the continuation of S(x + t v) from real t (polynomial over 11 points, singularities are far).
    #[test]
    fn turned_continues() { let ps: Vec<f64> = (0..60).map(|i| (0.02 * ((0.17 * i as f64).exp() - 1.)).sqrt()).collect(); let y = |e: f64| Y { w: 0.3 + 0.03 * e, c: ps.iter().map(|p| 0.3 / (1. + 0.2 * p * p) + 0.02 * e * (-0.3 * p * p).exp()).collect(), d: ps.iter().map(|p| -0.03 / (1. + 0.3 * p * p) + e * 0.004 / (1. + p * p)).collect(), g: vec![], p: ps.clone() }.state();
        let by = y(0.); let mut v = y(1.); let zero = y(0.); { let (a, b) = (|p: &f64| v.c.at(p * p) - zero.c.at(p * p), |p: &f64| v.d.at(p * p) - zero.d.at(p * p)); let (c, e) = (ps.iter().map(a).collect(), ps.iter().map(b).collect()); v = Y { w: 0.03, c, d: e, g: vec![], p: ps.clone() }.state(); }
        let last = 8.; let re = Field::new(&y(0.), &by, last, 2); let im = Field::side(&v, &by, last, 2); let none = { let z = vec![0.; ps.len()]; Field::side(&Y { w: 0., c: z.clone(), d: z, g: vec![], p: ps.clone() }.state(), &by, last, 2) }; let n = 11; let t: Vec<f64> = (0..n).map(|j| (std::f64::consts::PI * (2 * j + 1) as f64 / (2 * n) as f64).cos()).collect(); let all: Vec<Field> = t.iter().map(|t| Field::new(&y(*t), &by, last, 2)).collect();
        for p in [0.5, 1.7, 4.] { let (at, fw) = crate::direct::points(p, (0., 1.), 0.8); let s = re.sum(p, &at, fw); let o = re.turned(&none, p, &at, fw); let g = re.turned(&im, p, &at, fw); let (a, b) = (re.links(), im.links()); let more = super::turned_by::<8>(&a, &b, p, &at, fw); /* a sixth degree would give here about 1e-6 */ assert!((0..2).all(|n| (0..2).all(|k| (g[n][k] - more[n][k]).abs() < 1e-11 * (1. + g[0][k].hypot(g[1][k])))), "{p}: {g:?} {more:?}"); let r: Vec<[f64; 2]> = all.iter().map(|f| f.sum(p, &at, fw)).collect();
            for k in 0..2 { assert!((o[0][k] / s[k] - 1.).abs() < 1e-12 && o[1][k].abs() < 1e-12 * (1. + s[k].abs()), "{p}: {o:?} {s:?}"); let mut want = [0.; 2]; for j in 0..n { let w = (0..n).filter(|k| *k != j).fold([1., 0.], |[a, b], k| { let d = t[j] - t[k]; [(-a * t[k] - b) / d, (a - b * t[k]) / d] }); want[0] += w[0] * r[j][k]; want[1] += w[1] * r[j][k]; } println!("{p} {k}: {:e} {:e}, continuation {:e} {:e}", g[0][k], g[1][k], want[0], want[1]); let size = want[0].hypot(want[1]); assert!((g[0][k] - want[0]).abs() < 1e-6 * size && (g[1][k] - want[1]).abs() < 1e-6 * size && want[1].abs() > 1e-3 * size); } } }
}
