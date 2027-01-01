//! Vertices: coefficient of the product of legs in the action. Legs 0, 1 (bits 1, 2) - background waves, legs 2, 3 (bits 4, 8) - perturbations b and c.
//! f(Delta) is expanded over chains of subsets B0 < B1 < ..: divided difference f[k^2(B0), k^2(B1), ..] times the product of elements of Delta. The functions enter only through these differences, so the vertices do not depend on the couplings.
use crate::geo::*;
pub type Mat = [f64; 100];
/// Numbering of divided differences: class of a subset (equal momenta - one class) and the list of occurring sets of classes.
#[derive(Clone)]
pub struct Plan { pub f: usize, id: Vec<usize>, pub list: Vec<Vec<usize>> }
impl Plan {
    pub fn new(f: usize, cls: [usize; 16]) -> Plan {
        let mut p = Plan { f, id: vec![usize::MAX; 17 * 17 * 17], list: vec![] };
        for t in subs(f) { if t != f && t != 0 { for b1 in subs(t) { if b1 != 0 { for b0 in subs(b1) { if b0 != 0 && (b1 == t || b0 != b1) {
            // chains (t), (b0, t), (b0, b1, t)
            let ch: Vec<usize> = if b0 == t { vec![t] } else if b1 == t { vec![b0, t] } else { vec![b0, b1, t] };
            let mut c: Vec<usize> = ch.iter().map(|x| cls[*x]).collect();
            c.sort();
            let i = p.list.iter().position(|x| *x == c).unwrap_or_else(|| { p.list.push(c); p.list.len() - 1 });
            let at = Plan::at(&ch);
            p.id[at] = i;
        } } } } } }
        p
    }
    fn at(c: &[usize]) -> usize { c.iter().fold(0, |a, b| 17 * a + b) }
    pub fn i1(&self, a: usize) -> usize { self.id[a] }
    pub fn i2(&self, a: usize, b: usize) -> usize { self.id[17 * a + b] }
    pub fn i3(&self, a: usize, b: usize, c: usize) -> usize { self.id[289 * a + 17 * b + c] }
    /// Second order: momentum p, -p, output -q, input q. Classes: 0 - p^2, 1 - q^2, 2 - zero, 3 - (q-p)^2, 4 - (q+p)^2.
    pub fn two() -> Plan { Plan::new(15, [9, 0, 0, 2, 1, 3, 4, 1, 1, 4, 3, 1, 2, 0, 0, 9]) }
    /// First order: leg 0 with momentum p, input q. Classes: 0 - p^2, 1 - q^2, 2 - (q+p)^2.
    pub fn one() -> Plan { Plan::new(13, [9, 0, 9, 9, 2, 1, 9, 9, 1, 2, 9, 9, 0, 9, 9, 9]) }
    /// Zeroth order: class 0 - q^2.
    pub fn zero() -> Plan { Plan::new(12, [9, 9, 9, 9, 0, 9, 9, 9, 0, 9, 9, 9, 9, 9, 9, 9]) }
    /// All momenta are different (for the gauge identity): the class is the smaller of S and the complement.
    pub fn full(f: usize) -> Plan { Plan::new(f, std::array::from_fn(|s| if s & f == s { s.min(f ^ s) } else { 99 })) }
}
#[derive(Clone, Copy)]
pub struct Gauge { pub b: f64, pub y0: f64, pub y1: f64 }
#[derive(Clone)]
pub struct Vert { pub u: Mat, pub w: Mat, pub gf: Mat, pub rr: Vec<Mat>, pub tt: Vec<Mat>, pub r9: Vec<Mat>, pub r1: Vec<Mat>, pub cub: Vec<Mat> }
/// Contractions int R f(D) R and int Ric f(D) Ric over differences of f.
pub fn chains(g: &Geo, p: &Plan, rr: &mut [f64], tt: &mut [f64]) {
    let f = p.f;
    for b0 in subs(f) { if b0 != 0 && b0 != f {
        let i = p.i1(b0);
        rr[i] += g.sr[f ^ b0] * g.r[b0];
        tt[i] += dot(&g.ur[f ^ b0], &g.ric[b0]);
        for s1 in subs(f ^ b0) { if s1 != 0 && b0 | s1 != f {
            let b1 = b0 | s1;
            let op = g.lap1(s1, &g.k[b0]);
            let (x, y) = (op.0 * g.r[b0], g.on2(s1, &op, &g.ric[b0]));
            let i = p.i2(b0, b1);
            rr[i] += g.sr[f ^ b1] * x;
            tt[i] += dot(&g.ur[f ^ b1], &y);
            for s2 in subs(f ^ b1) { if s2 != 0 && b1 | s2 != f {
                let b2 = b1 | s2;
                let op = g.lap1(s2, &g.k[b1]);
                let i = p.i3(b0, b1, b2);
                rr[i] += g.sr[f ^ b2] * op.0 * x;
                tt[i] += dot(&g.ur[f ^ b2], &g.on2(s2, &op, &y));
            } }
        } }
    } }
}
/// Cubes R^3, R S^2, R C^2, S^3, C S S, C^3 with factor sqrt g.
pub fn cubes(g: &Geo, f: usize) -> [f64; 6] {
    let mut o = [0.; 6];
    for x in subs(f) { if x != 0 && x.count_ones() <= 2 { for y in subs(f ^ x) { if y != 0 && y.count_ones() <= 2 { for z in subs(f ^ x ^ y) { if z != 0 && z.count_ones() <= 2 {
        let sg = g.sg[f ^ x ^ y ^ z];
        if sg == 0. { continue; }
        let (a, b, c) = (&g.mix[x], &g.mix[y], &g.mix[z]);
        let tr = |p: &M4, q: &M4| { let mut s = 0.; for i in 0..4 { for j in 0..4 { s += p[4 * i + j] * q[4 * j + i]; } } s };
        let (mut ww, mut www, mut css) = (0., 0., 0.);
        for i in 0..6 { for j in 0..6 { ww += b.w[6 * i + j] * c.w[6 * j + i]; let mut t = 0.; for l in 0..6 { t += a.w[6 * i + l] * b.w[6 * l + j]; } www += t * c.w[6 * j + i]; } }
        for (i, &(p, q)) in PAIRS.iter().enumerate() { for (j, &(m, n)) in PAIRS.iter().enumerate() { css += a.w[6 * i + j] * (b.s[4 * m + p] * c.s[4 * n + q] - b.s[4 * m + q] * c.s[4 * n + p] - b.s[4 * n + p] * c.s[4 * m + q] + b.s[4 * n + q] * c.s[4 * m + p]); } }
        for (o, v) in o.iter_mut().zip([a.r * b.r * c.r, a.r * tr(&b.s, &c.s), 4. * a.r * ww, tr(&mm(&a.s, &b.s), &c.s), css, 8. * www]) { *o += sg * v; }
    } } } } } }
    o
}
/// chi^ = div h - beta grad tr h for a composite field h (components leg | X), X - subsets of the background bgm.
fn chi(g: &Geo, bgm: usize, leg: usize, h: &[M4; 16], beta: f64) -> [V4; 16] {
    let mut o = [[0.; 4]; 16];
    for s in subs(bgm) {
        let mut r = [0.; 4];
        let mut t = 0.;
        for a in subs(s) {
            let hh = &h[leg | (s ^ a)];
            let kh = &g.k[leg | (s ^ a)];
            t += dot(&g.gi[a], hh);
            for m in 0..4 { let c: f64 = (0..4).map(|l| g.gi[a][4 * m + l] * kh[l]).sum::<f64>() - g.v[a][m]; for n in 0..4 { r[n] += c * hh[4 * m + n]; } }
            for x in subs(a) { if x != 0 {                          // -g^{ml} G^s_{mn} h_ls
                let y = mm(&g.gi[a ^ x], hh);
                for m in 0..4 { for q in 0..4 { let c = y[4 * m + q]; for n in 0..4 { r[n] -= c * g.gam[x][16 * q + 4 * m + n]; } } }
            } }
        }
        for n in 0..4 { r[n] -= beta * g.k[leg | s][n] * t; }
        o[leg | s] = r;
    }
    o
}
fn copy(to: &mut Geo, from: &Geo, s: usize) { to.gi[s] = from.gi[s]; to.sg[s] = from.sg[s]; to.gam[s] = from.gam[s]; to.v[s] = from.v[s]; to.ric[s] = from.ric[s]; to.r[s] = from.r[s]; to.ur[s] = from.ur[s]; to.sr[s] = from.sr[s]; if to.cubes { to.mix[s] = from.mix[s]; } to.link(from, s); }
/// Matrices b x c of the metric vertex. keep(b, c) - which elements are nonzero by parity; sym - the matrix is symmetric, half is computed.
pub fn vertex(g: &mut Geo, p: &Plan, ga: &Gauge, sym: bool, keep: &dyn Fn(usize, usize) -> bool) -> Vert { build(g, p, ga, sym, keep, true) }
/// Regulator only: matrices r9 and r1.
pub fn regulator(g: &mut Geo, p: &Plan, ga: &Gauge, keep: &dyn Fn(usize, usize) -> bool) -> Vert { build(g, p, ga, false, keep, false) }
fn build(g: &mut Geo, p: &Plan, ga: &Gauge, sym: bool, keep: &dyn Fn(usize, usize) -> bool, all: bool) -> Vert {
    let (f, nd) = (p.f, p.list.len());
    let bgm = f & 3;
    let z = [0.; 100];
    let mut o = Vert { u: z, w: z, gf: z, rr: vec![z; nd], tt: vec![z; nd], r9: vec![z; nd], r1: vec![z; nd], cub: if g.cubes && all { vec![z; 6] } else { vec![] } };
    let mut bs: Vec<usize> = subs(bgm).collect();
    bs.reverse();
    for &s in &bs[1..] { g.fill(s); }
    let beta = (1. + ga.b) / 4.;
    let one = |g: &mut Geo, leg: usize, i: usize| -> Geo { g.set(leg.trailing_zeros() as usize, &basis(i)); for &x in &bs { g.fill(leg | x); } g.clone() };
    let tr = |g: &Geo, h: &M4, s: usize| dot(&g.gi[s], h);          // trace on the background subset s
    // input c: chains of functions of Delta on the traceless part and trace, Y chi
    struct In { g: Geo, t9: Vec<(usize, usize, M4)>, t1: Vec<(usize, usize, f64)>, yc: [V4; 16] }
    let ins: Vec<In> = (0..10).map(|c| {
        let h = basis(c);
        let gc = one(g, 8, c);
        let mut hh = [[0.; 16]; 16];
        for &x in &bs { let mut m = if x == 0 { h } else { [0.; 16] }; for a in subs(x) { let k = -0.25 * tr(&gc, &h, x ^ a); if a == 0 { acc(&mut m, k, &ID); } else if a.count_ones() == 1 { acc(&mut m, k, &gc.metric(a)); } } hh[8 | x] = m; }
        let (mut t9, mut t1) = (vec![], vec![]);
        for &b0 in &bs {
            let (x0, y0) = (tr(&gc, &h, b0), hh[8 | b0]);
            t1.push((p.i1(8 | b0), 8 | b0, x0));
            t9.push((p.i1(8 | b0), 8 | b0, y0));
            for s1 in subs(bgm ^ b0) { if s1 != 0 {
                let b1 = 8 | b0 | s1;
                let op = gc.lap1(s1, &gc.k[8 | b0]);
                let (x1, y1) = (op.0 * x0, gc.on2(s1, &op, &y0));
                t1.push((p.i2(8 | b0, b1), b1, x1));
                t9.push((p.i2(8 | b0, b1), b1, y1));
                for s2 in subs(bgm ^ b0 ^ s1) { if s2 != 0 {
                    let op = gc.lap1(s2, &gc.k[b1]);
                    t1.push((p.i3(8 | b0, b1, b1 | s2), b1 | s2, op.0 * x1));
                    t9.push((p.i3(8 | b0, b1, b1 | s2), b1 | s2, gc.on2(s2, &op, &y1)));
                } }
            } }
        }
        let mut h0 = [[0.; 16]; 16];
        h0[8] = h;
        let ch = chi(&gc, bgm, 8, &h0, beta);
        let mut yc = [[0.; 4]; 16];
        for &t in &bs { for a in subs(t) { let k = &gc.k[8 | (t ^ a)]; let v = &ch[8 | (t ^ a)]; let r = if a == 0 { let q = dot(k, k); std::array::from_fn(|m| (ga.y0 + ga.y1 * q) * v[m]) } else { let r = Geo::on1(&gc.lap1(a, k), v); r.map(|x| ga.y1 * x) }; acc(&mut yc[8 | t], 1., &r); } }
        In { g: gc, t9, t1, yc }
    }).collect();
    // output b: indices raised, multiplied by sqrt g
    struct Out { g: Geo, h: [M4; 16], t: [f64; 16], c: [V4; 16] }
    let outs: Vec<Out> = (0..10).map(|b| {
        let h = basis(b);
        let gb = one(g, 4, b);
        let (mut p1, mut hu, mut t, mut c) = ([[0.; 16]; 16], [[0.; 16]; 16], [0.; 16], [[0.; 4]; 16]);
        for &x in &bs { for a in subs(x) { acc(&mut p1[4 | x], 1., &mm(&mm(&gb.gi[a], &h), &gb.gi[x ^ a])); } }
        let mut h0 = [[0.; 16]; 16];
        h0[4] = h;
        let ch = chi(&gb, bgm, 4, &h0, beta);
        let mut cu = [[0.; 4]; 16];
        for &x in &bs { for a in subs(x) { let v = &ch[4 | (x ^ a)]; for m in 0..4 { for n in 0..4 { cu[4 | x][m] += gb.gi[a][4 * m + n] * v[n]; } } } }
        for &x in &bs { for a in subs(x) { acc(&mut hu[4 | x], gb.sg[a], &p1[4 | (x ^ a)]); t[4 | x] += gb.sg[a] * tr(&gb, &h, x ^ a); acc(&mut c[4 | x], gb.sg[a], &cu[4 | (x ^ a)]); } }
        Out { g: gb, h: hu, t, c }
    }).collect();
    let (mut rr, mut tt) = (vec![0.; nd], vec![0.; nd]);
    for b in 0..10 { if all { for &x in &bs { copy(g, &outs[b].g, 4 | x); } } for c in if sym { b } else { 0 }..10 { if keep(b, c) {
        let e = [10 * b + c, 10 * c + b];
        let e = if sym && b != c { &e[..] } else { &e[..1] };
        for &e in e {                                             // matrices of individual differences are not symmetric (sqrt g on the left), so both elements are computed
            let (b, c) = (e / 10, e % 10);
            for (i, t, m) in &ins[c].t9 { o.r9[*i][e] += dot(&outs[b].h[f ^ t], m); }
            for (i, t, m) in &ins[c].t1 { o.r1[*i][e] += 0.25 * outs[b].t[f ^ t] * m; }
        }
        if !all { continue; }
        for &x in &bs { copy(g, &ins[c].g, 8 | x); }
        for &x in &bs { g.fill(12 | x); }
        rr.fill(0.);
        tt.fill(0.);
        chains(g, p, &mut rr, &mut tt);
        let mut gf = 0.;
        for &x in &bs { gf -= dot(&outs[b].c[4 | x], &ins[c].yc[8 | (bgm ^ x)]); }
        let q = if g.cubes { cubes(g, f) } else { [0.; 6] };
        for &e in e {
            o.u[e] = g.sg[f];
            o.w[e] = -g.sr[f];
            o.gf[e] = gf;
            for i in 0..nd { o.rr[i][e] = rr[i]; o.tt[i][e] = tt[i]; }
            if g.cubes { for i in 0..6 { o.cub[i][e] = q[i]; } }
        }
    } } }
    o
}
/// Ghosts: K = -M + e(-nabla^2) on covectors; returns matrices 4 x 4 (lower indices) - the operator and the coefficients of the differences of e.
pub fn ghost(g: &mut Geo, p: &Plan, ga: &Gauge) -> (M4, Vec<M4>) {
    let bgm = p.f & 3;
    let mut bs: Vec<usize> = subs(bgm).collect();
    bs.reverse();
    for &s in &bs[1..] { g.fill(s); }
    let (mut o, mut r) = ([0.; 16], vec![[0.; 16]; p.list.len()]);
    // raised index and sqrt g: U^{mu nu}[X]
    let mut up = [[0.; 16]; 16];
    for &x in &bs { for a in subs(x) { acc(&mut up[x], g.sg[a], &g.gi[x ^ a]); } }
    for c in 0..4 {
        let mut xi = [0.; 4];
        xi[c] = 1.;
        let mut h = [[0.; 16]; 16];
        for &x in &bs { for m in 0..4 { for n in 0..4 { h[8 | x][4 * m + n] = if x == 0 { g.k[8][m] * xi[n] + g.k[8][n] * xi[m] } else { -2. * g.gam[x][16 * c + 4 * m + n] }; } } }
        let ch = chi(g, bgm, 8, &h, (1. + ga.b) / 4.);
        for &x in &bs { for b in 0..4 { o[4 * b + c] += (0..4).map(|n| up[bgm ^ x][4 * b + n] * ch[8 | x][n]).sum::<f64>(); } }
        let mut add = |i: usize, t: usize, v: &V4| for b in 0..4 { r[i][4 * b + c] += (0..4).map(|n| up[p.f ^ 4 ^ t][4 * b + n] * v[n]).sum::<f64>(); };
        add(p.i1(8), 8, &xi);
        for s1 in subs(bgm) { if s1 != 0 {
            let b1 = 8 | s1;
            let y = Geo::on1(&g.lap1(s1, &g.k[8]), &xi);
            add(p.i2(8, b1), b1, &y);
            for s2 in subs(bgm ^ s1) { if s2 != 0 { let y = Geo::on1(&g.lap1(s2, &g.k[b1]), &y); add(p.i3(8, b1, b1 | s2), b1 | s2, &y); } }
        } }
    }
    (o, r)
}
#[cfg(test)]
mod tests {
    use super::*;
    fn rnd(s: &mut u64) -> f64 { *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (*s >> 11) as f64 / (1u64 << 53) as f64 - 0.5 }
    /// Coefficients at all legs f: [sqrt g, -sqrt g R, R f(D) R, Ric f(D) Ric, six cubics].
    fn action(k: [V4; 4], h: [M4; 4], f: usize, fun: &dyn Fn(f64) -> crate::func::J) -> [f64; 10] {
        let mut g = Geo::new(k, true);
        for i in 0..4 { if f >> i & 1 == 1 { g.set(i, &h[i]); } }
        for s in 1..=f { if s & f == s { g.fill(s); } }
        let p = Plan::full(f);
        let (mut rr, mut tt) = (vec![0.; p.list.len()], vec![0.; p.list.len()]);
        chains(&g, &p, &mut rr, &mut tt);
        // classes are subset numbers: we collect z over them
        let z: Vec<f64> = (0..16).map(|s| g.k2(s)).collect();
        let d = crate::func::table(&|z| vec![fun(z)], &z, &p.list, &|_| true);
        let c = cubes(&g, f);
        let s = |v: &[f64]| v.iter().zip(&d).zip(&p.list).map(|((a, b), c)| a * crate::func::pick(&b[0], c.len())).sum::<f64>();
        [g.sg[f], -g.sr[f], s(&rr), s(&tt), c[0], c[1], c[2], c[3], c[4], c[5]]
    }
    /// Invariance under a change of coordinates: each term of the action, four legs, arbitrary momenta and polarizations, function f(z) = 1/(2 + z).
    #[test]
    fn diffeo() {
        let mut s = 5u64;
        let fun = |z: f64| { let u = [2. + z, 1., 0., 0.]; crate::func::div(&crate::func::cst(1.), &u) };
        for _ in 0..3 {
            let mut k = [[0.; 4]; 4];
            for i in 0..3 { for a in 0..4 { k[i][a] = 2. * rnd(&mut s); } }
            let q = std::array::from_fn(|a| -k[0][a] - k[1][a] - k[2][a]);
            let mut h = [[0.; 16]; 4];
            for i in 0..3 { for (a, b) in SY { let v = rnd(&mut s); h[i][4 * a + b] = v; h[i][4 * b + a] = v; } }
            let xi: V4 = std::array::from_fn(|_| rnd(&mut s));
            // Lie derivative: h with momentum k -> k + q
            let lie = |h: &M4, k: &V4| -> M4 { let hx: V4 = std::array::from_fn(|n| (0..4).map(|l| h[4 * l + n] * xi[l]).sum()); let c = dot(&xi, k); std::array::from_fn(|i| c * h[i] + q[i / 4] * hx[i % 4] + q[i % 4] * hx[i / 4]) };
            let a4 = action([k[0], k[1], k[2], q], [h[0], h[1], h[2], lie(&ID, &[0.; 4])], 15, &fun);
            let mut t = a4;
            for j in 0..3 {
                let (a, b) = ((j + 1) % 3, (j + 2) % 3);
                let kj = std::array::from_fn(|i| k[j][i] + q[i]);
                let a3 = action([k[a], k[b], kj, [0.; 4]], [h[a], h[b], lie(&h[j], &k[j]), [0.; 16]], 7, &fun);
                for i in 0..10 { t[i] += a3[i]; }
            }
            println!("{a4:.4?}\n{:?}", t.map(|x| x.abs() < 1e-11));
            for i in 0..10 { assert!(t[i].abs() < 1e-11 * (1. + a4[i].abs()), "{i}: {} at {}", t[i], a4[i]); }
        }
    }
    /// Flat limit: (-u + w z + D z^2)/2 on TT and -u/2 - w z/4 - 3 C z^2/4 on the traceless scalar, gauge y z/2 on the vector.
    #[test]
    fn flat() {
        let z: f64 = 1.7;
        let q = [0., 0., 0., z.sqrt()];
        let mut g = Geo::new([[0.; 4], [0.; 4], q.map(|x| -x), q], false);
        let p = Plan::zero();
        let v = vertex(&mut g, &p, &Gauge { b: 0.3, y0: 0.7, y1: 0.2 }, true, &|_, _| true);
        assert!(p.list.len() == 1);
        let y = z * (0.7 + 0.2 * z);
        for (m, tt, s) in [(&v.u, -0.5, -0.5), (&v.w, 0.5 * z, -0.25 * z), (&v.tt[0], 0.5 * z * z, 0.5 * z * z), (&v.rr[0], 0., 1.5 * z * z), (&v.gf, 0., 0.75 * y)] {
            let n = [0.5, 0.5, 0.5, -1.5].map(|x| x / 3f64.sqrt());
            let q: f64 = (0..4).map(|i| (0..4).map(|j| n[i] * n[j] * m[10 * i + j]).sum::<f64>()).sum();
            println!("{} {} / {} {}", m[44], q, tt, s);
            assert!((m[44] - tt).abs() < 1e-12);
            assert!((q - s).abs() < 1e-12);
        }
        assert!((v.gf[66] - 0.5 * y).abs() < 1e-12);
        let r: f64 = (0..10).map(|i| (v.r9[0][11 * i] + v.r1[0][11 * i] - 1.).abs()).sum();
        assert!(r < 1e-12);
    }
    /// The background vertices are symmetric: output and input can be swapped (self-adjointness), the second wave is the reversal of the first.
    #[test]
    fn hermitian() {
        let (p, q) = ([0., 0., 0., 0.9], [0., 0., 0.7, 0.4]);
        let a = [0.3, 0.1, 0.2, 0., 0.1, -0.5, 0.4, 0., 0.2, 0.4, 0.2, 0., 0., 0., 0., 0.];
        let ga = Gauge { b: 0.3, y0: 0.7, y1: 0.2 };
        let neg = |x: [f64; 4]| x.map(|v| -v);
        let sum: V4 = std::array::from_fn(|i| p[i] + q[i]);
        let mut g = Geo::new([p, [0.; 4], neg(sum), q], true);
        g.set(0, &a);
        let x = vertex(&mut g, &Plan::one(), &ga, false, &|_, _| true);
        let mut g = Geo::new([neg(p), [0.; 4], neg(q), sum], true);
        g.set(0, &a);
        let y = vertex(&mut g, &Plan::one(), &ga, false, &|_, _| true);
        let mut g = Geo::new([p, neg(p), neg(q), q], true);
        g.set(0, &a);
        g.set(1, &a);
        let v = vertex(&mut g, &Plan::two(), &ga, false, &|_, _| true);
        // self-adjointness holds after contraction with a function: sqrt g stands on the left
        let fun = |z: f64| vec![crate::func::div(&crate::func::cst(1.), &[2. + z, 1., 0., 0.])];
        let (zp, zq, zs) = (dot(&p, &p), dot(&q, &q), dot(&sum, &sum));
        let df: V4 = std::array::from_fn(|i| q[i] - p[i]);
        let con = |v: &[Mat], pl: &Plan, z: &[f64]| -> Mat { let t = crate::func::table(&fun, z, &pl.list, &|_| true); let mut o = [0.; 100]; for ((m, d), c) in v.iter().zip(&t).zip(&pl.list) { acc(&mut o, crate::func::pick(&d[0], c.len()), m); } o };
        let (p1, p2) = (Plan::one(), Plan::two());
        let zz = [zp, zq, 0., dot(&df, &df), zs];
        let c: Vec<[Mat; 3]> = [(&x.rr, &y.rr, &v.rr), (&x.tt, &y.tt, &v.tt), (&x.r9, &y.r9, &v.r9), (&x.r1, &y.r1, &v.r1)].iter().map(|(a, b, c)| [con(a, &p1, &[zp, zq, zs]), con(b, &p1, &[zp, zs, zq]), con(c, &p2, &zz)]).collect();
        for i in 0..10 { for j in 0..10 {
            let (a, b) = (10 * i + j, 10 * j + i);
            let mut e = [(x.u[a] - y.u[b]), x.w[a] - y.w[b], x.gf[a] - y.gf[b], v.u[a] - v.u[b], v.w[a] - v.w[b], v.gf[a] - v.gf[b]].iter().fold(0f64, |a, b| a.max(b.abs()));
            for m in &c { e = e.max((m[0][a] - m[1][b]).abs()).max((m[2][a] - m[2][b]).abs()); }
            for k in 0..6 { e = e.max((x.cub[k][a] - y.cub[k][b]).abs()).max((v.cub[k][a] - v.cub[k][b]).abs()); }
            assert!(e < 1e-13, "{i} {j} {e}");
        } }
    }
}
