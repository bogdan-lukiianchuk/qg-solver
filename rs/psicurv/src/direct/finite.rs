//! The same vertices h(p) h(-p) forward at finite field momentum s, averaged over its direction: phi, ψ and vector. Needed where the field line is closed, in the matter loops of <hh>.
//! B(p, s) is the d-tilde of the second derivative in h of the ratio "correction to kinetics / kinetics"; for the vector, the trace over transverse polarizations.
use super::*;
/// Vertex with the given legs for all three fields: it depends linearly on the field momentum k, the rest is computed once. ψ: slash(half k) + base; phi: k' e k; vector A_e(k) -> A_e'(k'): F g^-1 g^-1 F, the legs are divided between the two inverse metrics (split).
pub struct Knot { pub(super) half: M4, pub(super) base: Two, pub(super) e: M4, pub(super) split: Vec<[M4; 2]> }
impl Knot {
    pub(super) fn new(l: &[Leg]) -> Knot { let all = (1usize << l.len()) - 1; let t = Powers::new(l); let p: Vec<M4> = (0..=all).map(|m| t.at(m, -1.)).collect(); Knot { half: t.at(all, -0.5), base: vertex_by(&t, l, &[0.; 4]), e: p[all], split: (0..=all).map(|m| [p[m], p[all ^ m]]).collect() } }
    pub(super) fn dirac(&self, k: &V4) -> Two { let a = slash(&on(&self.half, k)); std::array::from_fn(|b| std::array::from_fn(|n| a[b][n] + self.base[b][n])) }
    /// Matrix [e'][e] times the matrix m on the right: V m.
    pub(super) fn vector(&self, k: &V4, out: &V4) -> M4 { let mut o = [0.; 16]; for [e, f] in &self.split { let ek = on(e, k); let (c, eo, fk) = (dot(out, &ek), on(e, out), on(f, k)); for i in 0..4 { for j in 0..4 { o[4 * i + j] += c * f[4 * i + j] - fk[i] * eo[j]; } } } o }
}
/// Arrangement of the external legs: the numbers n of momenta q + n p on the field line, the legs of the vertices, the graviton line for each state.
struct Case { ns: Vec<i32>, mats: Vec<Mat>, /** which pairs of modes are not zero */ on: Vec<[usize; 2]>, xj: Vec<Knot>, xi: Vec<Knot>, ins: Vec<Knot>, /** tail for pairs on */ tail: Vec<Knot> }
const E: [i32; 2] = [1, -1];
fn cases(lp: &Loop, bare: bool, legs: Legs) -> Vec<Case> {
    let ext = |l: &[usize]| -> Vec<Leg> { l.iter().map(|i| (&lp.ext, [0., 0., 0., E[*i] as f64 * lp.l])).collect() }; let sum = |l: &[usize]| l.iter().map(|i| E[*i]).sum::<i32>(); let mut o = vec![];
    let mut put = |vj: Vec<usize>, line: Vec<Vec<usize>>, vi: Vec<usize>, g: Vec<usize>| {
        let mut ns = vec![sum(&vj)]; for l in &line { ns.push(ns[ns.len() - 1] + sum(l)); } let from = ns[ns.len() - 1] + sum(&vi); let steps: Vec<i32> = g.iter().map(|i| E[*i]).collect(); let mats: Vec<Mat> = (0..lp.ps.len()).map(|s| lp.line(s, from, &steps)).collect(); let on: Vec<[usize; 2]> = (0..36).map(|n| [n / 6, n % 6]).filter(|[a, b]| mats.iter().any(|m| m[*a][*b].0 != 0.)).collect();
        let back = add(&lp.q, from as f64 * lp.l).map(|x| -x); let ends = |v: &[usize], n: i32, q: V4| -> Vec<Knot> { lp.m[(n + 1) as usize].iter().map(|m| { let mut l = ext(v); l.push((m, q)); Knot::new(&l) }).collect() };
        let tail = if line.is_empty() && vi.is_empty() { on.iter().map(|[a, b]| { let mut l = ext(&vj); l.push((&lp.m[1][*b], lp.q)); l.push((&lp.m[(from + 1) as usize][*a], back)); Knot::new(&l) }).collect() } else { vec![] };
        o.push(Case { xj: ends(&vj, 0, lp.q), xi: ends(&vi, from, back), ins: line.iter().map(|l| Knot::new(&ext(l))).collect(), ns, mats, on, tail });
    };
    if bare { put(vec![], vec![], vec![], vec![]); return o; }
    for x in 0..16 { let place = [x / 4, x % 4]; if legs != Legs::All && (legs == Legs::Once) == (place == [3, 3]) { continue; } let two = place[0] == place[1] && place[0] % 2 == 1; for (ord, joint) in &[([0usize, 1], false), ([1, 0], false), ([0, 1], true)][..if two { 2 + (place[0] == 1) as usize } else { 1 }] {
        let at = |s: usize| -> Vec<usize> { ord.iter().copied().filter(|i| place[*i] == s).collect() }; let l = at(1); put(at(0), if *joint { vec![l] } else { l.into_iter().map(|i| vec![i]).collect() }, at(2), at(3)); } } o
}
/// d-tilde of the integrand at given q and s: adds w x [phi, ψ, vector] to out[state]; eta are field dimensions.
fn at(lp: &Loop, cs: &[Case], eta: &[[f64; 3]], s: &V4, w: f64, out: &mut [[f64; 3]]) {
    let s2 = dot(s, s); let mom: [V4; 3] = std::array::from_fn(|n| { let m = add(&lp.q, (n as f64 - 1.) * lp.l); std::array::from_fn(|i| s[i] + m[i]) }); let ns = lp.ps.len();
    // field propagations depend only on n
    let fields = mom.map(|k| -> Vec<[D; 3]> { let z = dot(&k, &k).max(1e-12); lp.ps.iter().zip(eta).map(|(p, e)| [bose(p.a, e[0], z), fermi(p.a, e[1], z), bose(p.a, e[2], z)]).collect() });
    for c in cs { let k = |j: usize| &mom[(c.ns[j] + 1) as usize]; let last = c.ns.len() - 1; let sign = if c.ins.len() == 1 { -1. } else { 1. }; let flow: f64 = c.ins.iter().enumerate().map(|(j, i)| dot(k(j + 1), &on(&i.e, k(j)))).product();
        // right part of the chain with mode b and left one with mode a: ψ, phi, vector
        let mid: Vec<(Two, M4)> = c.ins.iter().enumerate().map(|(j, i)| (i.dirac(k(j)), i.vector(k(j), k(j + 1)))).collect();
        let right: Vec<(Two, f64, M4)> = c.xj.iter().map(|x| { let mut f = odd(&slash(k(0)), &x.dirac(s)); let mut a = x.vector(s, k(0)); for (j, (i, v)) in mid.iter().enumerate() { f = odd(&slash(k(j + 1)), &turn(i, &f)); a = mm(v, &a); } (f, dot(k(0), &on(&x.e, s)), a) }).collect();
        let left: Vec<(Two, f64, M4)> = c.xi.iter().map(|x| (x.dirac(k(last)), dot(s, &on(&x.e, k(last))), x.vector(k(last), s))).collect();
        let mut acc = [[D(0., 0.); 3]; 8]; let mut tail = [[0.; 3]; 8]; assert!(ns <= 8);
        for (n, [a, b]) in c.on.iter().enumerate() { let ((fa, pa, va), (f, p, v)) = (&left[*a], &right[*b]); let x = [pa * flow * p, along(&turn(fa, f), s), (0..4).map(|i| (0..4).map(|j| va[4 * i + j] * v[4 * j + i]).sum::<f64>()).sum::<f64>() / 3.]; for (o, m) in acc.iter_mut().zip(&c.mats) { for k in 0..3 { o[k] = o[k] + m[*a][*b].k(x[k]); } }
            if let Some(t) = c.tail.get(n) { let x = [dot(s, &on(&t.e, s)), along(&t.dirac(s), s), trace(&t.vector(s, s)) / 3.]; for (o, m) in tail.iter_mut().zip(&c.mats) { for k in 0..3 { o[k] += 0.5 * x[k] * m[*a][*b].1; } } } }
        for n in 0..ns { for k in 0..3 { let line = c.ns.iter().fold(acc[n][k], |o, i| o * fields[(i + 1) as usize][n][k]); out[n][k] += w / s2 * (tail[n][k] - sign * line.1); } } }
}
/// Points of the direction s: (fraction outside the p, q plane; angle in the plane); on the sphere S^3 the fraction is distributed uniformly.
pub(super) fn turns(nu: usize, nb: usize) -> Vec<(V4, f64)> { loops::sum::gauss(nu).iter().flat_map(|(x, w)| { let u = 0.5 * (x + 1.); let w = 0.5 * w / nb as f64; (0..nb).map(move |j| { let b = 2. * PI * (j as f64 + 0.5) / nb as f64; ([0., u.sqrt(), (1. - u).sqrt() * b.sin(), (1. - u).sqrt() * b.cos()], w) }) }).collect() }
/// Grid: nr and na nodes per segment of |q| and of angle, nu x nb directions s.
#[derive(Clone, Copy)]
pub struct Net { pub nr: usize, pub na: usize, pub nu: usize, pub nb: usize }
/// B at |p| = l and field momenta ss: [state][s][spin 2, scalar][phi, ψ, vector]; l < 0 means without external legs (in the scalar row). eta are the dimensions of phi, ψ, vector.
pub fn forward(v: &Verts, ps: &[Point], eta: &[[f64; 3]], (rate, legs): (Rate, Legs), l: f64, ss: &[f64], n: Net, threads: usize) -> Vec<Vec<[[f64; 3]; 2]>> {
    let bare = l < 0.; let l = l.max(0.); let zero = || vec![vec![[[0.; 3]; 2]; ss.len()]; ps.len()]; let pts = mesh(l, rate, n.nr, n.na); let dirs = turns(n.nu, n.nb); let ep = vec![0.; ps.len()];
    // all six modes: at one direction s out of the plane only the sums over them are equal
    let part = loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let mut o = zero(); for wave in 0..6 { if bare && wave != 5 { continue; } let lp = Loop::new(v, ps, &ep, rate, wave, l, q); let cs = cases(&lp, bare, legs); let share = if wave < 5 { 0.2 } else { 1. };
        for (is, s) in ss.iter().enumerate() { let mut t = vec![[0.; 3]; ps.len()]; for (d, x) in &dirs { at(&lp, &cs, eta, &d.map(|x| x * s), w * share * x, &mut t); } for (o, t) in o.iter_mut().zip(t) { for k in 0..3 { o[is][(wave == 5) as usize][k] += t[k]; } } } } o });
    let mut o = zero(); for p in part { for (o, p) in o.iter_mut().zip(p) { for (o, p) in o.iter_mut().zip(p) { for a in 0..2 { for k in 0..3 { o[a][k] += p[a][k]; } } } } } o
}
/// Dimensions of phi, ψ and vector without couplings with curvature; d-tilde is linear in eta.
pub fn sizes(v: &Verts, ps: &[Point], rate: Rate, n: Net, threads: usize) -> Vec<[f64; 3]> { let [a, b] = [0., 1.].map(|e| forward(v, ps, &vec![[e; 3]; ps.len()], (rate, Legs::All), -1., &[0.02], n, threads)); a.iter().zip(&b).map(|(a, b)| std::array::from_fn(|k| { let (a, b) = (a[0][1][k], b[0][1][k]); -a / (1. + b - a) })).collect() }
/// Content: scalars, Weyls, vectors.
pub const MIX: [f64; 3] = [4., 48., 12.];
/// Upper s^2 in the field loop: the rate dies out as e^(-s^4).
pub(super) const SOFT: f64 = 7.9;
/// Weight of the field momentum s on closure: rate of the line of phi, ψ, vector with measure and statistics.
pub(super) fn weight(a: f64, eta: [f64; 3], s: f64) -> [f64; 3] { let y = s * s; [2. * bose(a, eta[0], y).1, -8. * fermi(a, eta[1], y).1, 6. * bose(a, eta[2], y).1].map(|v| 2. * s * y * y / (32. * PI * PI) * v) }
/// Added term to the right-hand side of <hh> (spin 2, scalar) from one field of each kind: the field line closes the vertex f(s^2); eta are field dimensions. With tree forward scattering instead of f these are the matter loops of rs/fluct themselves.
pub fn shut(a: f64, eta: [f64; 3], f: &dyn Fn(f64) -> [[f64; 3]; 2]) -> [[f64; 3]; 2] {
    let g = loops::sum::gauss(10); let e = [0., 0.4, 0.8, 1.2, 1.7, 2.2, SOFT.sqrt()]; let mut o = [[0.; 3]; 2];
    for w in e.windows(2) { for (x, wt) in &g { let h = 0.5 * (w[1] - w[0]); let s = w[0] + h * (x + 1.); let (v, f) = (weight(a, eta, s), f(s * s)); for i in 0..2 { for k in 0..3 { o[i][k] += h * wt * v[k] * f[i][k]; } } } } o
}
/// Node s instead of zero.
pub(super) const TINY: f64 = 0.02;
#[cfg(test)]
mod tests { use super::*; use crate::checks::toy;
    /// Tree forward scattering, closed through shut, is the matter loops of rs/fluct with eta: normalization, statistics, vector vertices.
    #[test]
    fn matter() { let eta = [0.3, -0.2, 0.1]; let zs = [0.5, 2.]; let l = |z: f64| -> [[f64; 3]; 2] { let p = z.sqrt(); let h = modes([0., 1.]); shut(1., eta, &|y| { let s = y.sqrt(); let mut o = [[0.; 3]; 2]; for (x, w) in loops::sum::gauss(24) { let c = (0.5 * PI * (x + 1.)).cos(); let r = (1. - c * c).sqrt(); let s = [0., 0., s * r, s * c]; let w = w * r * r;
            for (m, h) in h.iter().enumerate() { for d in [p, -p] { let q = [0., 0., 0., d]; let k = add(&s, d); let zk = dot(&k, &k); let g = [bose(1., 0., zk).0, fermi(1., 0., zk).0, bose(1., 0., zk).0]; let (two, a, b) = (Knot::new(&[(h, q), (h, q.map(|x| -x))]), Knot::new(&[(h, q)]), Knot::new(&[(h, q.map(|x| -x))])); let f = turn(&b.dirac(&k), &odd(&slash(&k), &a.dirac(&s)));
                let x = [0.5 * dot(&s, &on(&two.e, &s)) - g[0] * dot(&s, &on(&b.e, &k)) * dot(&k, &on(&a.e, &s)), 0.5 * along(&two.dirac(&s), &s) - g[1] * along(&f, &s), (0.5 * trace(&two.vector(&s, &s)) - g[2] * trace(&mm(&b.vector(&k, &s), &a.vector(&s, &k)))) / 3.]; for k in 0..3 { o[(m == 5) as usize][k] += w * x[k] / y * if m < 5 { 0.2 } else { 1. }; } } } } o }) };
        for f in 0..3 { let mut mix = [0.; 3]; mix[f] = 1.; let t = fluct::matter::Table::to(&zs, &mix, false, 1).mix(fluct::hh::Reg::gauss(1.), 0.); for (z, t) in zs.iter().zip(&t) { let o = l(*z); for i in 0..2 { let e = t[0][i] + (0..3).map(|k| eta[k] * t[1 + k][i]).sum::<f64>(); assert!((o[i][f] - e).abs() < 1e-5 * (1. + e.abs()), "field {f}, z {z}, mode {i}: {} against {e}", o[i][f]); } } } }
    /// At s -> 0 it is the same as the expansion in the field momentum (pairs), for phi and ψ.
    #[test]
    fn soft() { let p = toy(); let v = Verts::new(); let ps = std::slice::from_ref(&p); let n = Net { nr: 4, na: 4, nu: 2, nb: 8 }; for l in [-1., 0.7] { let a = pairs(&v, ps, &[0.2], (Rate::Cut, Legs::All), l, 4, 4, 2)[0]; let b = &forward(&v, ps, &[[0.2, p.eta, 0.]], (Rate::Cut, Legs::All), l, &[0.02], n, 2)[0][0]; println!("{l}: {a:?} {b:?}"); for i in 0..2 { if l < 0. && i == 0 { continue; } assert!((a[i][2] - b[i][0]).abs() < 1e-4 && (a[i][1] - b[i][1]).abs() < 1e-4, "{l}: {a:?} {b:?}"); } } }
}
