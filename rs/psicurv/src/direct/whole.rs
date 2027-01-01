//! Matter loop in <hh> with one graviton line inside as a whole: corrections to the field line (Z), to vertices with one h (v1) and with two (v2). The field line s is cut and integrated last. Separately the parts have no meaning: at constant h a change of coordinates relates them.
//! Forward scattering h(p) h(-p) on the field s in first order in the graviton: the legs also sit on the external field line, before and after the loop. The loops themselves are taken (not d-tilde), the common factor zeta = Z(0) is subtracted from all three parts.
use super::{finite::{Knot, Net}, *};
/// Parts: v2 without two legs on the graviton, v2 with two legs on the graviton, v1, Z on the internal line.
pub const PARTS: usize = 4;
pub type Part = [[f64; 3]; PARTS];
const E: [i32; 2] = [1, -1];
/// Right half of the chain: external vertex before the loop, vertex at the input, insertions on the field line; ns - indices n of momenta q + n p inside the loop. step - extension of a shorter half (it stands earlier) by one more insertion; then xj is empty.
struct Right { pre: Option<(Sum, i32)>, xj: Vec<Sum>, step: Option<(usize, Sum)>, ns: Vec<i32>, sign: f64 }
/// Vertex at given momenta.
type Ready = (Two, M4, M4);
/// Left half: vertex at the output at the last line last and the external vertex after.
struct Left { xi: Vec<Sum>, post: Option<(Sum, i32)>, last: i32 }
/// All arrangements with one left half, one graviton line and one part: right halves are added before the contraction.
struct Group { part: usize, left: usize, right: Vec<usize>, on: Vec<[usize; 2]>, mats: Vec<[[f64; 6]; 6]> }
/// Vertex with two graviton modes, already contracted with its line and summed over arrangements: linear in the vertex matrices. vec: V[i][j] = out_c k_d vec[c d][i j].
#[derive(Clone)]
struct Sum { half: M4, base: Two, e: M4, vec: Box<[M4; 16]> }
struct Tail { part: usize, pre: Option<(Sum, i32)>, post: Option<(Sum, i32)>, v: Vec<Sum> }
struct Cases { right: Vec<Right>, left: Vec<Left>, group: Vec<Group>, tail: Vec<Tail> }
impl Sum {
    fn zero() -> Sum { Sum { half: [0.; 16], base: [[0.; 4]; 2], e: [0.; 16], vec: Box::new([[0.; 16]; 16]) } }
    fn new(l: &[Leg]) -> Sum { let mut o = Sum::zero(); o.put(&Knot::new(l), 1.); o }
    fn put(&mut self, k: &Knot, w: f64) { for i in 0..16 { self.half[i] += w * k.half[i]; self.e[i] += w * k.e[i]; } for b in 0..2 { for i in 0..4 { self.base[b][i] += w * k.base[b][i]; } } for [e, f] in &k.split { for c in 0..4 { for d in 0..4 { let o = &mut self.vec[4 * c + d]; let x = w * e[4 * c + d]; for i in 0..4 { let y = w * f[4 * i + d]; for j in 0..4 { o[4 * i + j] += x * f[4 * i + j] - y * e[4 * j + c]; } } } } } }
    fn dirac(&self, k: &V4) -> Two { let a = slash(&on(&self.half, k)); std::array::from_fn(|b| std::array::from_fn(|n| a[b][n] + self.base[b][n])) }
    fn vector(&self, k: &V4, out: &V4) -> M4 { let mut o = [0.; 16]; for c in 0..4 { for d in 0..4 { let x = out[c] * k[d]; let v = &self.vec[4 * c + d]; for i in 0..16 { o[i] += x * v[i]; } } } o }
}
fn cases(lp: &Loop, bare: bool) -> Cases {
    let ext = |l: &[usize]| -> Vec<Leg> { l.iter().map(|i| (&lp.ext, [0., 0., 0., E[*i] as f64 * lp.l])).collect() }; let sum = |l: &[usize]| l.iter().map(|i| E[*i]).sum::<i32>(); let one = |l: &[usize]| Sum::new(&ext(l)); let ns = lp.ps.len();
    let ends = |v: &[usize], ms: &[M4; 6], q: V4| -> Vec<Sum> { ms.iter().map(|m| { let mut l = ext(v); l.push((m, q)); Sum::new(&l) }).collect() };
    let mut o = Cases { right: vec![], left: vec![], group: vec![], tail: vec![] }; let (mut rk, mut lk, mut gk, mut tk): (Vec<(Vec<usize>, Vec<usize>, Vec<Vec<usize>>)>, Vec<(Vec<usize>, Vec<usize>, i32)>, Vec<(usize, usize, Vec<usize>)>, Vec<(usize, Vec<usize>, Vec<usize>)>) = (vec![], vec![], vec![], vec![]);
    let mut grav: Vec<(Vec<usize>, Vec<[[f64; 6]; 6]>, Vec<[usize; 2]>)> = vec![];
    // places: 0 - vertex at the input, 1 - field line, 2 - vertex at the output, 3 - graviton, 4 - before the loop, 5 - after
    let mut put = |part: usize, at: &dyn Fn(usize) -> Vec<usize>, joint: bool, tail: bool| {
        let (vj, l, vi, g, pre, post) = (at(0), at(1), at(2), at(3), at(4), at(5)); let line: Vec<Vec<usize>> = if l.is_empty() { vec![] } else if joint { vec![l] } else { l.into_iter().map(|i| vec![i]).collect() }; let n0 = sum(&pre);
        // graviton momentum: field line inside - s + q + n p, for the graviton at the input q, at the output q + from p
        let from = -sum(&g); let ig = grav.iter().position(|x| x.0 == g).unwrap_or_else(|| { let steps: Vec<i32> = g.iter().map(|i| E[*i]).collect(); let mats: Vec<[[f64; 6]; 6]> = (0..ns).map(|s| lp.line(s, from, &steps).map(|r| r.map(|x| x.0))).collect(); let on: Vec<[usize; 2]> = (0..36).map(|n| [n / 6, n % 6]).filter(|[a, b]| mats.iter().any(|m| m[*a][*b] != 0.)).collect(); grav.push((g.clone(), mats, on)); grav.len() - 1 }); let (_, mats, on) = &grav[ig];
        let back = add(&lp.q, from as f64 * lp.l).map(|x| -x); let m1 = &lp.m[(from + 1) as usize]; let out = -sum(&post); let after = |p: &[usize]| (!p.is_empty()).then(|| (one(p), out));
        if tail { let key = (part, pre.clone(), post.clone()); let i = tk.iter().position(|x| *x == key).unwrap_or_else(|| { tk.push(key); o.tail.push(Tail { part, pre: (!pre.is_empty()).then(|| (one(&pre), n0)), post: after(&post), v: vec![Sum::zero(); ns] }); tk.len() - 1 });
            for [a, b] in on { let mut l = ext(&vj); l.push((&lp.m[1][*b], lp.q)); l.push((&m1[*a], back)); let k = Knot::new(&l); for (v, m) in o.tail[i].v.iter_mut().zip(mats) { if m[*a][*b] != 0. { v.put(&k, 0.5 * m[*a][*b]); } } } return; }
        let mut r = 0; for k in 0..=line.len() { let key = (pre.clone(), vj.clone(), line[..k].to_vec()); r = rk.iter().position(|x| *x == key).unwrap_or_else(|| { rk.push(key); let mut n = vec![n0 + sum(&vj)]; for l in &line[..k] { n.push(n[n.len() - 1] + sum(l)); }
            o.right.push(Right { pre: (!pre.is_empty()).then(|| (one(&pre), n0)), xj: if k == 0 { ends(&vj, &lp.m[1], lp.q) } else { vec![] }, step: (k > 0).then(|| (r, one(&line[k - 1]))), sign: if (n.len() + pre.len()) % 2 == 0 { 1. } else { -1. }, ns: n }); rk.len() - 1 }); }
        let key = (vi.clone(), post.clone(), from); let last = *o.right[r].ns.last().unwrap(); let l = lk.iter().position(|x| *x == key).unwrap_or_else(|| { lk.push(key); o.left.push(Left { xi: ends(&vi, m1, back), post: after(&post), last }); lk.len() - 1 }); assert!(o.left[l].last == last && last + sum(&vi) == out + from, "momentum is not conserved");
        let key = (part, l, g); match gk.iter().position(|x| *x == key) { Some(i) => o.group[i].right.push(r), None => { gk.push(key); o.group.push(Group { part, left: l, right: vec![r], on: on.clone(), mats: mats.clone() }); } }
    };
    if bare { let none = |_: usize| vec![]; put(0, &none, false, false); put(0, &none, false, true); return o; }
    for x in 0..36 { let place = [x / 6, x % 6]; if place == [4, 4] || place == [5, 5] { continue; } let outer = place.iter().filter(|p| **p > 3).count(); let part = match outer { 0 => (place == [3, 3]) as usize, 1 => 2, _ => 3 }; let two = place[0] == place[1] && place[0] % 2 == 1;
        for (ord, joint) in &[([0usize, 1], false), ([1, 0], false), ([0, 1], true)][..if two { 2 + (place[0] == 1) as usize } else { 1 }] { let at = |s: usize| -> Vec<usize> { ord.iter().copied().filter(|i| place[*i] == s).collect() }; put(part, &at, *joint, false); if !place.contains(&1) && !place.contains(&2) { put(part, &at, *joint, true); } } } o
}
/// Values at given q and s: adds w x amplitude / s^2 to out[state].
fn at(lp: &Loop, cs: &Cases, s: &V4, w: f64, out: &mut [Part]) {
    // triple (ψ, phi, vector): phi - vector e k on the right, because the phi vertex is k' e k
    type Run = (Two, V4, M4); let w = w / dot(s, s); let inner: [V4; 5] = std::array::from_fn(|n| { let m = add(&lp.q, (n as f64 - 2.) * lp.l); std::array::from_fn(|i| s[i] + m[i]) }); let outer: [V4; 3] = std::array::from_fn(|n| add(s, (n as f64 - 1.) * lp.l)); let start = |x: &Option<(Sum, i32)>| x.as_ref().map_or(s, |x| &outer[(x.1 + 1) as usize]);
    let first = |x: &Sum, k: &V4, to: &V4| -> Run { (x.dirac(k), on(&x.e, k), x.vector(k, to)) }; let ready = |x: &Sum, k: &V4, to: &V4| -> Ready { (x.dirac(k), x.e, x.vector(k, to)) }; let next = |x: &Ready, k: &V4, r: &Run| -> Run { let f = turn(&x.0, &odd(&slash(k), &r.0)); let p = dot(k, &r.1); (f, on(&x.1, k).map(|x| x * p), mm(&x.2, &r.2)) };
    let mut runs: Vec<[Run; 6]> = Vec::with_capacity(cs.right.len()); for c in &cs.right { let last = &inner[(c.ns[c.ns.len() - 1] + 2) as usize];
        let r = match &c.step { Some((from, x)) => { let k = &inner[(c.ns[c.ns.len() - 2] + 2) as usize]; let x = ready(x, k, last); std::array::from_fn(|b| next(&x, k, &runs[*from][b])) } None => { let kj = start(&c.pre); match &c.pre { Some((x, _)) => { let pre = first(x, s, kj); std::array::from_fn(|b| next(&ready(&c.xj[b], kj, last), kj, &pre)) } None => std::array::from_fn(|b| first(&c.xj[b], s, last)) } } }; runs.push(r); }
    let right: Vec<[(Two, f64, M4); 6]> = cs.right.iter().zip(&runs).map(|(c, r)| { let k = &inner[(c.ns[c.ns.len() - 1] + 2) as usize]; let sk = slash(k); std::array::from_fn(|b| (odd(&sk, &r[b].0), dot(k, &r[b].1), r[b].2)) }).collect();
    let left: Vec<[Run; 6]> = cs.left.iter().map(|c| { let (k, ki) = (&inner[(c.last + 2) as usize], start(&c.post)); let y = c.post.as_ref().map(|(y, _)| ready(y, ki, s)); std::array::from_fn(|a| { let r = first(&c.xi[a], k, ki); match &y { Some(y) => next(y, ki, &r), None => r } }) }).collect();
    // field propagations depend on the state only through a
    let mut done = [false; 8]; let ns = lp.ps.len(); assert!(ns <= 8); for s0 in 0..ns { if done[s0] { continue; } let a = lp.ps[s0].a; let same: Vec<usize> = (s0..ns).filter(|n| lp.ps[*n].a == a).collect(); for n in &same { done[*n] = true; }
        let prop = |k: &V4| -> [f64; 3] { let z = dot(k, k).max(1e-12); let b = bose(a, 0., z).0; [b, fermi(a, 0., z).0, b] }; let (gi, go) = (inner.each_ref().map(prop), outer.each_ref().map(prop)); let end = |x: &Option<(Sum, i32)>| x.as_ref().map_or([1.; 3], |x| go[(x.1 + 1) as usize].map(|x| -x));
        let gr: Vec<[f64; 3]> = cs.right.iter().map(|c| { let e = c.pre.as_ref().map_or([1.; 3], |x| go[(x.1 + 1) as usize]); std::array::from_fn(|f| c.ns.iter().fold(c.sign * e[f], |g, i| g * gi[(i + 2) as usize][f])) }).collect();
        for g in &cs.group { let mut sum = [([[0.; 4]; 2], 0., [0.; 16]); 6]; for r in &g.right { let c = &gr[*r]; for (o, x) in sum.iter_mut().zip(&right[*r]) { for b in 0..2 { for i in 0..4 { o.0[b][i] += c[1] * x.0[b][i]; } } o.1 += c[0] * x.1; for i in 0..16 { o.2[i] += c[2] * x.2[i]; } } }
            let l = &left[g.left]; let e = end(&cs.left[g.left].post); let pl: [f64; 6] = std::array::from_fn(|a| dot(s, &l[a].1)); let mut acc = [[0.; 3]; 8]; for [a, b] in &g.on { let (l, r) = (&l[*a], &sum[*b]); let mut t = 0.; for i in 0..4 { for j in 0..4 { t += l.2[4 * i + j] * r.2[4 * j + i]; } } let x = [pl[*a] * r.1, along(&turn(&l.0, &r.0), s), t / 3.]; for n in &same { let m = g.mats[*n][*a][*b]; for k in 0..3 { acc[*n][k] += m * x[k]; } } }
            for n in &same { for k in 0..3 { out[*n][g.part][k] += w * e[k] * acc[*n][k]; } } }
        for t in &cs.tail { let (kj, ki) = (start(&t.pre), start(&t.post)); let (a, b) = (end(&t.pre), end(&t.post)); let pre = t.pre.as_ref().map(|(x, _)| first(x, s, kj)); let post = t.post.as_ref().map(|(x, _)| ready(x, ki, s)); for n in &same { let v = &t.v[*n]; let (d, e, m) = (v.dirac(kj), on(&v.e, kj), v.vector(kj, ki)); let r: Run = match &pre { Some(r) => { let p = dot(kj, &r.1); (turn(&d, &odd(&slash(kj), &r.0)), e.map(|x| x * p), mm(&m, &r.2)) } None => (d, e, m) }; let r = match &post { Some(x) => next(x, ki, &r), None => r }; let x = [dot(s, &r.1), along(&r.0, s), trace(&r.2) / 3.]; for k in 0..3 { out[*n][t.part][k] += w * a[k] * b[k] * x[k]; } } }
    }
}
/// Amplitudes at |p| = l: [state][s][spin 2, scalar][part][phi, ψ, vector]; l < 0 - field self-energy divided by s^2 (part 0 of the scalar row).
pub fn forward(v: &Verts, ps: &[Point], l: f64, ss: &[f64], up: f64, n: Net, threads: usize) -> Vec<Vec<[Part; 2]>> {
    let bare = l < 0.; let l = l.max(0.); let zero = || vec![vec![[[[0.; 3]; PARTS]; 2]; ss.len()]; ps.len()]; let pts = mesh_to(l, up, n.nr, n.na); let dirs = finite::turns(n.nu, n.nb); let ep = vec![0.; ps.len()];
    let part = loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let mut o = zero(); let held = Loop::held(v, ps, Rate::Cut, l, q); for wave in 0..6 { if bare && wave != 5 { continue; } let lp = Loop::by(v, ps, &ep, Rate::Cut, &held, wave, l, q); let cs = cases(&lp, bare); let share = if wave < 5 { 0.2 } else { 1. };
        for (is, s) in ss.iter().enumerate() { let mut t = vec![[[0.; 3]; PARTS]; ps.len()]; for (d, x) in &dirs { at(&lp, &cs, &d.map(|x| x * s), w * share * x, &mut t); } for (o, t) in o.iter_mut().zip(t) { for g in 0..PARTS { for k in 0..3 { o[is][(wave == 5) as usize][g][k] += t[g][k]; } } } } } o });
    let mut o = zero(); for p in part { for (o, p) in o.iter_mut().zip(p) { for (o, p) in o.iter_mut().zip(p) { for i in 0..2 { for g in 0..PARTS { for k in 0..3 { o[i][g][k] += p[i][g][k]; } } } } } } o
}
/// Tree scattering at the same p and s: [spin 2, scalar][h^2 vertex; exchange; exchange x G k^2 on the internal line][field].
pub fn tree(a: f64, l: f64, s: f64) -> [[[f64; 3]; 3]; 2] {
    let h = modes([0., 1.]); let mut o = [[[0.; 3]; 3]; 2]; for (x, w) in loops::sum::gauss(24) { let c = (0.5 * PI * (x + 1.)).cos(); let r = (1. - c * c).sqrt(); let sv = [0., 0., s * r, s * c]; let w = w * r * r / (s * s);
        for (m, h) in h.iter().enumerate() { let w = if m < 5 { 0.2 * w } else { w }; for d in [l, -l] { let q = [0., 0., 0., d]; let b = q.map(|x| -x); let k = add(&sv, d); let zk = dot(&k, &k); let g = [bose(a, 0., zk).0, fermi(a, 0., zk).0, bose(a, 0., zk).0]; let (two, x, y) = (Knot::new(&[(h, q), (h, b)]), Knot::new(&[(h, q)]), Knot::new(&[(h, b)]));
            let t = [0.5 * dot(&sv, &on(&two.e, &sv)), 0.5 * along(&two.dirac(&sv), &sv), 0.5 * trace(&two.vector(&sv, &sv)) / 3.]; let e = [dot(&sv, &on(&y.e, &k)) * dot(&k, &on(&x.e, &sv)), along(&turn(&y.dirac(&k), &odd(&slash(&k), &x.dirac(&sv))), &sv), trace(&mm(&y.vector(&k, &sv), &x.vector(&sv, &k))) / 3.]; for f in 0..3 { let i = (m == 5) as usize; o[i][0][f] += w * t[f]; o[i][1][f] += w * e[f] * g[f]; o[i][2][f] += w * e[f] * g[f] * g[f] * zk; } } } } o
}
/// At p = 0 beyond zeta: [state][correction d to the vertex with one h; coefficient b of tr h^2 x field kinetic term][spin 2, scalar][phi, ψ, vector]. The h is normalized on d of phi (condition for eta_h): 2 d x matter loop is subtracted from the answer. b - what remains in the vertex with two h beyond 2 d of its own field.
pub fn vertex(v: &Verts, ps: &[Point], up: f64, n: Net, threads: usize) -> Vec<[[[f64; 3]; 2]; 2]> {
    let (l, s) = (1e-4, finite::TINY); let own = forward(v, ps, -1., &[s], up, n, threads); let t = forward(v, ps, l, &[s], up, n, threads);
    ps.iter().enumerate().map(|(st, p)| { let tr = tree(p.a, l, s); let z = own[st][0][1][0]; let d: [[f64; 3]; 2] = std::array::from_fn(|i| std::array::from_fn(|k| -t[st][0][i][2][k] / (2. * tr[i][1][k]) - z[k])); [d, std::array::from_fn(|i| std::array::from_fn(|k| (t[st][0][i][0][k] + t[st][0][i][1][k]) / tr[i][0][k] - z[k] - 2. * d[i][k]))] }).collect()
}
/// Matter loops themselves at the same p: [state][p][all; only the vertex with two h][spin 2, scalar][phi, ψ, vector].
pub fn bare(ps: &[Point], eta: &[[f64; 3]], ls: &[f64]) -> Vec<Vec<[[[f64; 3]; 2]; 2]>> { ps.iter().zip(eta).map(|(p, e)| ls.iter().map(|l| [1., 0.].map(|x| finite::shut(p.a, *e, &|y| tree(p.a, *l, y.sqrt()).map(|t| std::array::from_fn(|k| t[0][k] - x * t[1][k]))))).collect()).collect() }
/// Top of |q| at external momentum l: it must not shift with p, otherwise the logarithm of the top gives a false term ~ |p|; at l > up / 6 it is 6 l, and then Z(0) and the h normalization are computed at it too.
pub fn top(l: f64, up: f64) -> f64 { up.max(6. * l) }
/// Field momenta and weights ds: n Gauss nodes per segment. One polynomial over all s converges slowly: the regulator changes in a narrow band around s = 1.3.
fn radii(n: usize) -> (Vec<f64>, Vec<f64>) { [0., 0.7, 1.3, 1.9, finite::SOFT.sqrt()].windows(2).flat_map(|w| loops::sum::gauss(n).iter().map(|(x, g)| (w[0] + 0.5 * (w[1] - w[0]) * (x + 1.), 0.5 * (w[1] - w[0]) * g)).collect::<Vec<_>>()).unzip() }
/// Added term to the right side of <hh> from one field of each kind at external |p|: [state][p][spin 2, scalar][v2 without two legs on the graviton; v2 with them; v1; Z][phi, ψ, vector]. For Z the internal line and the cut one are added. eta - field dimensions in the regulator, ny - Gauss nodes in s on each of the four segments, up - top of |q| in the graviton loop, see top.
pub fn close(v: &Verts, ps: &[Point], eta: &[[f64; 3]], ls: &[f64], ny: usize, up: f64, n: Net, threads: usize) -> Vec<Vec<[Part; 2]>> {
    let (rad, wt) = radii(ny); let ss: Vec<f64> = std::iter::once(finite::TINY).chain(rad).collect(); let mut own = vec![]; let mut zeta: Vec<[f64; 3]> = vec![]; let mut now = 0.; let mut out = vec![vec![]; ps.len()];
    for l in ls { let up = top(*l, up); if up != now { now = up; own = forward(v, ps, -1., &ss, up, n, threads); zeta = own.iter().map(|o| o[0][1][0]).collect(); } let t = forward(v, ps, *l, &ss, up, n, threads); let zero = [[0.; 3]; PARTS];
        for (st, p) in ps.iter().enumerate() { let mut o = [zero; 2]; let ze = zeta[st];
            // [s][mode][part][field] after subtracting zeta
            let f: Vec<[Part; 2]> = ss.iter().enumerate().map(|(j, s)| { let tr = tree(p.a, *l, *s); let y = s * s; let g = [bose(p.a, 0., y).0, fermi(p.a, 0., y).0, bose(p.a, 0., y).0]; std::array::from_fn(|i| { let mut o = t[st][j][i]; for k in 0..3 { let ([two, one, sq], z) = (tr[i].map(|x| x[k]), ze[k]); o[0][k] -= z * two; o[2][k] += 2. * z * one; o[3][k] -= z * sq + 2. * g[k] * y * (own[st][j][1][0][k] - z) * (two - one); } o }) }).collect();
            for (j, w) in wt.iter().enumerate() { let c = finite::weight(p.a, eta[st], ss[j + 1]); for i in 0..2 { for part in 0..PARTS { for k in 0..3 { o[i][part][k] += w * c[k] * f[j + 1][i][part][k]; } } } }
            out[st].push(o); } } out
}
#[cfg(test)]
mod tests { use super::*; use crate::checks::toy;
    /// Constant h (p = 0, without graviton vertices): the sum of all parts is the second derivative G_h Sigma_h G_h / G^2 without the pieces where both legs are on one side of the loop. phi, any direction s.
    #[test]
    fn constant() {
        let p = toy(); let (q, s) = ([0., 0., 0.5, 0.8], [0., 0.3, -0.4, 0.7]); let k: V4 = std::array::from_fn(|i| s[i] + q[i]); let m = modes(dir(&q).0); let g = line(&p, dot(&q, &q), Rate::Cut);
        let exp = |a: &M4| -> M4 { let (mut o, mut t) = (ID, ID); for n in 1..14 { t = mm(&t, &a.map(|x| -x / n as f64)); for i in 0..16 { o[i] += t[i]; } } o }; let sum = |a: &M4, x: f64, b: &M4, y: f64| -> M4 { std::array::from_fn(|i| x * a[i] + y * b[i]) };
        let reg = |k: &V4| { let z = dot(k, k); 1. / bose(p.a, 0., z).0 - z }; let (rs, rk) = (reg(&s), reg(&k)); let inv = |h: &M4, k: &V4, r: f64| 1. / (dot(k, &on(h, k)) + r);
        for wave in [0, 3, 5] { let h = modes([0., 1.])[wave]; let run = |t: f64| -> [f64; 2] { let c = exp(&h.map(|x| t * x)); let e = 1e-2; let mut o = 0.; for (a, m) in m.iter().enumerate() { let [l, r] = [-e, e].map(|e| exp(&sum(&h, t, m, e))); let d1: M4 = std::array::from_fn(|i| (r[i] - l[i]) / (2. * e)); let d2: M4 = std::array::from_fn(|i| (r[i] + l[i] - 2. * c[i]) / (e * e)); o += g[(a == 5) as usize].0 * (0.5 * dot(&s, &on(&d2, &s)) - dot(&s, &on(&d1, &k)).powi(2) * inv(&c, &k, rk)); } [o, inv(&c, &s, rs)] };
            let e = 0.02; let (l, c, r) = (run(-e), run(0.), run(e)); let two = |f: &dyn Fn([f64; 2]) -> f64| (f(l) + f(r) - 2. * f(c)) / (e * e); let need = (two(&|x| x[0] * x[1] * x[1]) / (c[1] * c[1]) - 2. * c[0] * two(&|x| x[1]) / c[1]) / dot(&s, &s);
            let lp = Loop::new(&Verts::new(), std::slice::from_ref(&p), &[0.], Rate::Cut, wave, 0., &q); let mut o = [[[0.; 3]; PARTS]]; at(&lp, &cases(&lp, false), &s, 1., &mut o); let have: f64 = o[0].iter().map(|x| x[0]).sum(); assert!((have - need).abs() < 2e-3 * (1. + need.abs()), "wave {wave}: {have} {need} {:?}", o[0]); }
    }
    fn own(a: f64) -> Point { let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); let o = crate::own::Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full: false, cubes: None }; let w = o.wt; o.point(a, w) }
    /// At p != 0 all four parts for phi, ψ and vector - against an independent sum of diagrams (explicit metric, 4 x 4 Dirac matrices, F^2).
    #[test]
    fn reference() {
        let need = [(0, [[1.250172722, 0.799359669, 0.907606443], [1.997722687, 0.982054376, 0.583826044], [-0.573779732, -0.266204403, 2.058885591], [-0.011488268, 0.003870989, -0.995729290]]), (3, [[1.797090656, 1.078121514, 0.961509628], [2.700154102, 1.350344256, 1.052113654], [-0.163208457, -0.175146964, 2.277550209], [-0.003267774, 0.057740984, -1.024336509]]), (5, [[-0.538340826, 0.103459708, 1.399715781], [-0.248920863, -0.183817882, -0.105124369], [1.626868105, -0.006306812, -0.228448495], [-0.009677725, 0.072214807, 0.142664192]])];
        let p = own(1.); let v = Verts::new(); for (wave, need) in need { let lp = Loop::new(&v, std::slice::from_ref(&p), &[0.], Rate::Cut, wave, 0.8, &[0., 0., 0.55, 0.42]); let mut o = [[[0.; 3]; PARTS]]; at(&lp, &cases(&lp, false), &[0.3, 0.5, -0.4, 0.6], 1., &mut o); for part in 0..PARTS { for k in 0..3 { let (a, b): (f64, f64) = (o[0][part][k], need[part][k]); assert!((a - b).abs() < 2e-8, "mode {wave}, part {part}, field {k}: {a} vs {b}"); } } }
    }
    /// After normalizing ψ and h the dependence of the answer at p -> 0 on the top of |q| drops 6-15 times: the logarithms of v2, v1, Z and two legs on the graviton almost cancel. The remainder of 6-17 % is not analyzed, possibly it is the logarithm of tr h^2 ψ d ψ. Weyl; spin 2 and scalar at p -> 0 are equal.
    #[test]
    fn cutoff() {
        let v = Verts::new(); let ps = [own(1.)]; let n = Net { nr: 2, na: 3, nu: 2, nb: 6 }; let eta = [[0.; 3]]; let ls = [1e-4]; let m = bare(&ps, &eta, &ls)[0][0][0];
        let run = |up: f64| -> [[f64; 2]; 2] { let one = vertex(&v, &ps, up, n, 2)[0][0]; let o = close(&v, &ps, &eta, &ls, 2, up, n, 2)[0][0]; std::array::from_fn(|i| { let x: f64 = o[i].iter().map(|p| p[1]).sum(); [x, x - 2. * one[i][1] * m[i][1]] }) };
        let (a, b) = (run(8.), run(20.)); println!("{a:?} {b:?} Weyl {:?}", m); for i in 0..2 { let (raw, all) = (b[i][0] - a[i][0], b[i][1] - a[i][1]); assert!(all.abs() < 0.2 * raw.abs(), "mode {i}: without normalization {raw}, with it {all}"); } // the test grid is coarse, on the working 4,4,2,8 the spins differ by 0.3 %
        assert!((a[0][1] - a[1][1]).abs() < 0.2 * a[0][0].abs());
    }
    /// At p != 0: the derivative of v2 in the size of the field regulator (the graviton has its own, independent of a) - the coefficient of the field eta in d-tilde finite::forward. phi and vector; for ψ the regulator depends on a nonlinearly. At p = 0.4 the |q| grids of both are the same.
    #[test]
    fn regulator() {
        let v = Verts::new(); let n = Net { nr: 3, na: 3, nu: 2, nb: 6 }; let ss = [0.8]; let e = 1e-3;
        let ps: Vec<Point> = [1. - e, 1., 1. + e].map(own).to_vec(); let l = 0.4; let up = 0.; let w = forward(&v, &ps, l, &ss, up, n, 2); let run = |eta: f64| finite::forward(&v, &ps[1..2], &[[eta; 3]], (Rate::Cut, Legs::All), l, &ss, n, 2)[0][0]; let (one, no) = (run(1.), run(0.));
        for i in 0..2 { for k in [0, 2] { let x = |s: usize| w[s][0][i][0][k] + w[s][0][i][1][k]; let have = -(x(2) - x(0)) / (2. * e); let need = one[i][k] - no[i][k]; println!("{i} {k}: {have} {need}"); assert!((have - need).abs() < 1e-5 * (1. + need.abs()), "mode {i}, field {k}: {have} vs {need}"); } }
    }
}
