//! Vertex "a slow field absorbs two h of any momenta": one loop with a graviton line and the response of the outer loop to such a vertex. The graviton line with the absorbed h is supplied by the caller (rs/ray).
use super::{exact, spin, *};
/// Amplitude field (momentum s) -> field (s + leg momenta): phi - in s in first order; ψ - at s = 0 and derivatives in s; Yukawa at s = 0.
#[derive(Clone, Copy, Default, Debug)]
pub struct Amp { pub phi: V4, pub psi: Two, pub slope: [Two; 4], pub yuk: Two }
impl Amp {
    pub const N: usize = 52;
    pub fn put(&mut self, c: f64, a: &Amp) { for i in 0..4 { self.phi[i] += c * a.phi[i]; spin::acc(&mut self.slope[i], c, &a.slope[i]); } spin::acc(&mut self.psi, c, &a.psi); spin::acc(&mut self.yuk, c, &a.yuk); }
    /// All the numbers in a row.
    pub fn flat(&self) -> [f64; Amp::N] { let mut o = [0.; Amp::N]; let mut i = 0; let mut put = |v: &[f64]| { o[i..i + v.len()].copy_from_slice(v); i += v.len(); }; put(&self.phi); for t in [&self.psi, &self.yuk].into_iter().chain(&self.slope) { put(&t[0]); put(&t[1]); } o }
    pub fn from(v: &[f64]) -> Amp { let two = |i: usize| -> Two { std::array::from_fn(|a| std::array::from_fn(|k| v[i + 4 * a + k])) }; Amp { phi: std::array::from_fn(|i| v[i]), psi: two(4), yuk: two(12), slope: std::array::from_fn(|a| two(20 + 8 * a)) } }
    /// Separate factors for phi, for ψ and for the Yukawa.
    pub fn scaled(&self, [y, s, f]: [f64; 3]) -> Amp { let t = |a: &Two, c: f64| a.map(|q| q.map(|x| x * c)); Amp { phi: self.phi.map(|x| x * f), psi: t(&self.psi, s), slope: self.slope.map(|a| t(&a, s)), yuk: t(&self.yuk, y) } }
}
/// Step in s for the differences.
const EPS: f64 = 1e-6;
fn axis(ax: usize, x: f64) -> V4 { std::array::from_fn(|i| if i == ax { x } else { 0. }) }
/// Vertex of the action itself with all legs at once.
pub fn tree(f: &exact::Act, s: &spin::Act, legs: &[Leg]) -> Amp { gather(legs, f, s, None) }
/// Loop: legs 0 and 1 - ends of the graviton line, the others external; value only.
pub fn once(p: &Point, f: &exact::Act, s: &spin::Act, legs: &[Leg]) -> Amp { gather(legs, f, s, Some(p)) }
fn gather(legs: &[Leg], f: &exact::Act, s: &spin::Act, p: Option<&Point>) -> Amp {
    let g = spin::Ground::new(legs); let run = |k: V4| -> [Two; 2] { let t = spin::Tab::new(&g, &k, s, p.is_some()); match p { Some(p) => spin::chain(p, &t, s, None).map(|x| x[0]), None => t.last() } }; let at = run([0.; 4]); let mut o = Amp { psi: at[0], yuk: at[1], ..Default::default() };
    for ax in 0..4 { let a = run(axis(ax, EPS))[0]; o.slope[ax] = std::array::from_fn(|i| std::array::from_fn(|k| (a[i][k] - at[0][i][k]) / EPS)); }
    let mut t = exact::Field::new(legs, &[0.; 4], f); for ax in 0..4 { t.shift(legs, &axis(ax, TINY)); o.phi[ax] = match p { Some(p) => exact::chain(p, &t, 1, 2, None).0, None => t.table()[0][(1 << legs.len()) - 1] } / TINY; } o
}
/// Step in s for phi: the amplitude is exactly s (A + B s).
pub const TINY: f64 = 1e-6;
/// Coefficients of the response of the outer loop: [wave WAVES x 6 + mode q][Yukawa, ψ, phi][number Amp::flat].
pub type Gain = Vec<[[f64; Amp::N]; 3]>;
/// Response of the outer loop to an added term to the vertex "a slow field absorbs an external h(p) and an internal h(q)" in units of B of the vertex with two h; w - weight of the half-plane point q (axis 2 up). The response is linear, so the coefficients are the same for all added terms; separately for h(-p) on the field line and on the graviton line. Eight identical places: in and out, two ends of the graviton line, p and -p; one is computed.
pub fn gain(v: &Verts, p: &Point, acts: (&exact::Act, &spin::Act), l: f64, q: &V4, w: f64) -> [Gain; 2] { gain_all(v, std::slice::from_ref(p), acts, l, q, w).pop().unwrap() }
/// The same for states with one matter field: only the number by which the chain is multiplied depends on the graviton.
pub fn gain_all(v: &Verts, ps: &[Point], (f, s): (&exact::Act, &spin::Act), l: f64, q: &V4, w: f64) -> Vec<[Gain; 2]> {
    let p = &ps[0]; assert!(ps.iter().all(|x| x.a == p.a && x.eta == p.eta)); let (held, ep) = (Loop::held(v, ps, Rate::Full, l, q), vec![0.; ps.len()]); let mut all: Vec<[Gain; 2]> = ps.iter().map(|_| [(); 2].map(|_| vec![[[0.; Amp::N]; 3]; 24])).collect(); const ONE: Two = [[1., 0., 0., 0.]; 2]; const SPOT: usize = 6;
    // left multiplication by quaternion a: (a b)[j] = sum m[j][i] b[i]
    let left = |a: &Q| -> [[f64; 4]; 4] { let c: [Q; 4] = std::array::from_fn(|i| qm(a, &axis(i, 1.))); std::array::from_fn(|j| std::array::from_fn(|i| c[i][j])) };
    for (n, (wave, share)) in WAVES.into_iter().enumerate() { let lp = Loop::by(v, ps, &ep, Rate::Full, &held, wave, l, q); let h = &lp.ext; let c = 8. * 0.5 * w * share;
        for line in [false, true] { let steps: &[i32] = if line { &[-1] } else { &[] }; let start = line as i32; let mats: Vec<Mat> = (0..ps.len()).map(|s| lp.line(s, start, steps)).collect(); let back = add(&lp.q, start as f64 * l).map(|x| -x);
            for a in 0..6 { for b in 0..6 { if mats.iter().all(|m| m[a][b].0 == 0. && m[a][b].1 == 0.) { continue; } let mut legs: Vec<Leg> = vec![(&lp.m[(start + 1) as usize][a], back), (&lp.m[1][b], lp.q), (h, [0., 0., 0., l])]; if !line { legs.push((h, [0., 0., 0., -l])); }
                // past the first vertex the chain is left multiplication: on blocks k for ψ and the Yukawa, on m when the Yukawa is in the chain itself
                let gr = spin::Ground::new(&legs); let run = |k: V4| spin::chain(p, &spin::Tab::new(&gr, &k, s, true), s, Some((SPOT, &[ONE, [[0.; 4]; 2]]))); let (at, near) = (run([0.; 4]), [0, 1, 2, 3].map(|ax| run(axis(ax, EPS)))); let mut t = exact::Field::new(&legs, &[0.; 4], f); let e = 1e-4; let turn = [0, 1, 2, 3].map(|ax| { t.shift(&legs, &axis(ax, e)); exact::chain(p, &t, 1, 2, Some((SPOT, 1.))) });
                for (o, mat) in all.iter_mut().zip(&mats) { let g = mat[a][b]; let [y, x, z] = &mut o[line as usize][6 * n + b]; let mix = |r: &[[Two; 2]; 2]| r.map(|r| -> Two { std::array::from_fn(|i| std::array::from_fn(|k| g.0 * r[1][i][k] + g.1 * r[0][i][k])) }); let [k, m] = mix(&at);
                for i in 0..4 { let e = if i == 0 { 1. } else { -1. }; for t in 0..2 { y[4 + 4 * (1 - t) + i] += 0.5 * c * e * m[t][i]; y[12 + 4 * t + i] += 0.5 * c * e * k[t][i]; } }
                let lk = k.map(|k| left(&k)); for ax in 0..4 { let d = mix(&near[ax])[0]; for t in 0..2 { let e = if t == 1 && ax > 0 { -0.5 } else { 0.5 } * 0.25 * c; let ld = left(&std::array::from_fn(|i| (d[t][i] - k[t][i]) / EPS)); for i in 0..4 { x[4 + 4 * t + i] += e * ld[ax][i]; x[20 + 8 * ax + 4 * t + i] += e * lk[t][ax][i]; } } }
                for ax in 0..4 { z[ax] += c * 0.25 / e * (g * turn[ax]).1; } } } } } }
    all
}
/// Response of the vertex with one h (scalar, momentum p) to the same added term at the input, where the field is slow: [mode q][Yukawa; ψ at s = 0; along p; across; phi][number Amp::flat] in units of spin::loops_of and exact::loops_of. Four identical places: two ends of the graviton line, p and -p. At the output the field leaves with momentum p, the added term does not fit there.
pub fn gain_one(p: &Point, (f, s): (&exact::Act, &spin::Act), l: f64, q: &V4, w: f64) -> Vec<[[f64; Amp::N]; 5]> {
    let h = modes([0., 1.])[5]; let (u, z) = dir(q); let m = modes(u); let g = line(p, z, Rate::Full); let back = q.map(|x| -x); let mut o = vec![[[0.; Amp::N]; 5]; 6]; const SPOT: usize = 6; const ONE: Two = [[1., 0., 0., 0.]; 2]; let c = 4. * 0.25 * w; let eps = 1e-5 * l; let side = 0.5 * 3f64.sqrt();
    let left = |a: &Q| -> [[f64; 4]; 4] { let c: [Q; 4] = std::array::from_fn(|i| qm(a, &axis(i, 1.))); std::array::from_fn(|j| std::array::from_fn(|i| c[i][j])) };
    // component along axis ax of the product of blocks k and the first vertex: weight c, shift at in Amp::flat
    let put = |o: &mut [f64; Amp::N], k: &Two, ax: usize, c: f64, at: usize| for t in 0..2 { let m = left(&k[t]); let e = if t == 1 && ax > 0 { -0.5 } else { 0.5 }; for i in 0..4 { o[at + 4 * t + i] += e * c * m[ax][i]; } };
    for b in 0..6 { let g = g[(b == 5) as usize]; let legs: Vec<Leg> = vec![(&m[b], back), (&m[b], *q), (&h, [0., 0., 0., l])]; let gr = spin::Ground::new(&legs); let run = |k: V4| { let r = spin::chain(p, &spin::Tab::new(&gr, &k, s, true), s, Some((SPOT, &[ONE, [[0.; 4]; 2]]))); r.map(|r| -> Two { std::array::from_fn(|i| std::array::from_fn(|k| g.0 * r[1][i][k] + g.1 * r[0][i][k])) }) }; let [k, y] = run([0.; 4]); let o = &mut o[b];
        for i in 0..4 { let e = if i == 0 { 1. } else { -1. }; for t in 0..2 { o[0][4 + 4 * (1 - t) + i] += 0.5 * c * e * y[t][i]; o[0][12 + 4 * t + i] += 0.5 * c * e * k[t][i]; } } put(&mut o[1], &k, 3, c / (-0.25 * side * l), 4);
        for ax in 0..4 { let d = run(axis(ax, eps))[0]; let d: Two = std::array::from_fn(|t| std::array::from_fn(|i| (d[t][i] - k[t][i]) / eps)); let (n, c) = if ax == 3 { (2, c / (-0.5 * side)) } else { (3, 2. * c / side) }; put(&mut o[n], &d, ax, c, 4); put(&mut o[n], &k, ax, c, 20 + 8 * ax); }
        let t = exact::Field::new(&legs, &axis(3, 1e-6 * l), f); o[4][3] += -c * (g * exact::chain(p, &t, 1, 2, Some((SPOT, 1.)))).1 / (l * h[15]); }
    o
}
/// Points of the outer loop on a half-plane: angle from 0 to pi.
pub fn plane(l: f64, up: f64, nr: usize, na: usize) -> Vec<(V4, f64)> { mesh_to(l, up, nr, na).into_iter().flat_map(|(q, w)| [(q, 0.5 * w), ([0., 0., q[2], -q[3]], 0.5 * w)]).collect() }
/// Added term to the same vertex by the transfer rule: factors of ψ and phi relative to the tree one and Yukawa at tr(h h'): [Yukawa, ψ, phi].
pub fn guess(t: &kernel::Table, r: &kernel::Rule, l: f64, q: &V4, scalar_p: bool, scalar_q: bool) -> [f64; 3] { kernel::pair_end(t, r, &[q[2], q[3]], l, scalar_p, scalar_q) }
/// Leg sets of the fast chain - up to four legs.
pub(super) const SETS: usize = 16;
/// Signs of the triple product of gamma matrices: [block][component m].
pub(super) fn triple() -> &'static Two { static T: std::sync::OnceLock<Two> = std::sync::OnceLock::new(); T.get_or_init(|| { let mut o = [[0.; 4]; 2]; let u = |a: usize| slash(&axis(a, 1.)); for (m, c) in CYCLE.iter().enumerate() { let g = turn(&u(c[0]), &odd(&u(c[1]), &u(c[2]))); for b in 0..2 { o[b][m] = g[b][m]; } } o }) }
#[inline(always)] fn fma(o: &mut [f64; 4], c: f64, x: &[f64; 4]) { for i in 0..4 { o[i] += c * x[i]; } }
#[inline(always)] fn mul(a: &M4, b: &M4) -> M4 { let mut o = [0.; 16]; for i in 0..4 { let mut r = [0.; 4]; for k in 0..4 { let c = a[4 * i + k]; for j in 0..4 { r[j] += c * b[4 * k + j]; } } o[4 * i..4 * i + 4].copy_from_slice(&r); } o }
/// Loop with the simple action (Z = Y = 1): the same as once, but the vertices are built from common products of h, and the derivative in the field momentum is taken exactly. Legs traceless, no more than four.
pub fn bare(p: &Point, legs: &[Leg]) -> Amp { bare_by(&props(p, &std::array::from_fn::<V4, 4, _>(|i| legs.get(i).map_or([0.; 4], |l| l.1))[..legs.len()]), legs) }
/// Field propagations over sets of absorbed legs: [ψ, derivative in z, phi]; they do not depend on the h themselves, so they are computed once per loop point.
pub type Props = [[f64; 3]; SETS];
pub fn props(p: &Point, ks: &[V4]) -> Props { let n = 1usize << ks.len(); let mut k = [[0.; 4]; SETS]; let mut o = [[0.; 3]; SETS]; for b in 1..n { k[b] = k[b & (b - 1)]; fma(&mut k[b], 1., &ks[b.trailing_zeros() as usize]); if b + 1 < n && (b & 1 != 0) != (b & 2 != 0) { let z = dot(&k[b], &k[b]).max(1e-12); let (g, d) = prop(p.a, z); o[b] = [g, d, bose(p.a, 0., z).0]; } } o }
/// The same with ready propagations.
pub fn bare_by(line: &Props, legs: &[Leg]) -> Amp {
    let nl = legs.len(); let n = 1usize << nl; let full = n - 1; let mut k = [[0.; 4]; SETS]; for b in 1..n { let i = b.trailing_zeros() as usize; k[b] = k[b & (b - 1)]; fma(&mut k[b], 1., &legs[i].1); }
    // symmetric products: sum over permutations; then e^{h/2}, e^{-h/2}, e^{-h}
    let mut s = [[0.; 16]; SETS]; s[0] = ID; for b in 1..n { let mut o = [0.; 16]; if b & (b - 1) == 0 { o = *legs[b.trailing_zeros() as usize].0; } else { for (i, l) in legs.iter().enumerate() { if b >> i & 1 == 1 { let x = mul(l.0, &s[b ^ 1 << i]); for j in 0..16 { o[j] += x[j]; } } } } s[b] = o; }
    const FACT: [f64; 5] = [1., 1., 2., 6., 24.]; let up: [f64; 5] = std::array::from_fn(|m| 0.5f64.powi(m as i32) / FACT[m]); let sign = |b: usize| if b.count_ones() % 2 == 1 { -1. } else { 1. };
    // e^{h/2} d e^{h/2}: antisymmetric part, then one more e^{h/2} (det e^{h/2} = 1)
    let mut t = [[0.; 4]; SETS]; for m in 1..n { if m & (m - 1) == 0 { continue; } let low = m & m.wrapping_neg(); let mut a = (m - 1) & m; while a > 0 { if a & low != 0 { let r = m ^ a; let b = mul(&s[a], &s[r]); let c = up[a.count_ones() as usize] * up[r.count_ones() as usize]; for (j, y) in CYCLE.iter().enumerate() { let [x, y, z] = *y; let d = |i: usize| k[a][i] - k[r][i]; let g = if j % 2 == 1 { -c } else { c }; t[m][j] += g * (d(x) * (b[4 * y + z] - b[4 * z + y]) + d(y) * (b[4 * z + x] - b[4 * x + z]) + d(z) * (b[4 * x + y] - b[4 * y + x])); } } a = (a - 1) & m; } }
    let tri = triple(); let mut half = [[0.; 16]; SETS]; let mut base = [[[0.; 4]; 2]; SETS]; let mut e = [[0.; 16]; SETS];
    for b in 1..n { let c = b.count_ones() as usize; let (h, f) = (up[c] * sign(b), sign(b) / FACT[c]); for j in 0..16 { half[b][j] = h * s[b][j]; e[b][j] = f * s[b][j]; } let mut a = [0.; 4]; let mut r = b; while r > 0 { if r & (r - 1) != 0 { let x = b ^ r; let v = on(&s[x], &t[r]); fma(&mut a, up[x.count_ones() as usize], &v); } r = (r - 1) & b; } let v = on(&half[b], &k[b]); for i in 0..4 { let g = 0.25 * a[i] * if i % 2 == 1 { -1. } else { 1. }; let sg = if i == 0 { 1. } else { -1. }; base[b][0][i] = 0.5 * v[i] + g * tri[0][i]; base[b][1][i] = 0.5 * v[i] * sg + g * tri[1][i]; } }
    // vertex from state a: slash(half k) + base; its derivative in k_i - slash(column of half)
    let dirac = |a: usize, b: usize| -> Two { let mut o = base[b]; let v = on(&half[b], &k[a]); for i in 0..4 { o[0][i] += v[i]; o[1][i] += if i == 0 { v[i] } else { -v[i] }; } o }; let col = |b: usize, i: usize| -> Two { slash(&[half[b][i], half[b][4 + i], half[b][8 + i], half[b][12 + i]]) };
    let mut o = Amp { phi: on(&e[full], &k[full]), psi: base[full], slope: std::array::from_fn(|i| col(full, i)), yuk: [[0.; 4]; 2] };
    // states: ψ line f, its derivatives in s and the line with the Yukawa
    let none = [[0.; 4]; 2]; let mut f = [none; SETS]; let mut df = [[none; 4]; SETS]; let mut fy = [none; SETS]; let mut ph = [[0.; 4]; SETS];
    for a in 1..full { if (a & 1 != 0) == (a & 2 != 0) { continue; } let (mut v, mut d, mut y) = (base[a], std::array::from_fn::<Two, 4, _>(|i| col(a, i)), none); let mut w = on(&e[a], &k[a]);
        let mut b = (a - 1) & a; while b > 0 { let r = a ^ b; if (r & 1 != 0) != (r & 2 != 0) { let x = dirac(r, b); spin::acc(&mut v, 1., &turn(&x, &f[r])); spin::acc(&mut y, 1., &odd(&x, &fy[r])); for i in 0..4 { spin::acc(&mut d[i], 1., &turn(&x, &df[r][i])); spin::acc(&mut d[i], 1., &turn(&col(b, i), &f[r])); } let c = dot(&k[a], &on(&e[b], &k[r])); fma(&mut w, c, &ph[r]); } b = (b - 1) & a; }
        let z = dot(&k[a], &k[a]).max(1e-12); let [g, dg, gb] = line[a]; let ks = slash(&k[a]); let kv = odd(&ks, &v); let ky = turn(&ks, &y); for c in 0..2 { for j in 0..4 { f[a][c][j] = -g * kv[c][j]; fy[a][c][j] = -g * ky[c][j] + g * g * z * v[c][j]; } }
        for i in 0..4 { let (x, u) = (odd(&ks, &d[i]), odd(&slash(&axis(i, 1.)), &v)); let c2 = 2. * k[a][i] * dg; for c in 0..2 { for j in 0..4 { df[a][i][c][j] = -g * (x[c][j] + u[c][j]) - c2 * kv[c][j]; } } } ph[a] = w.map(|x| -gb * x);
        let b = full ^ a; let x = dirac(a, b); spin::acc(&mut o.psi, 1., &turn(&x, &f[a])); spin::acc(&mut o.yuk, 1., &odd(&x, &fy[a])); for i in 0..4 { spin::acc(&mut o.slope[i], 1., &turn(&x, &df[a][i])); spin::acc(&mut o.slope[i], 1., &turn(&col(b, i), &f[a])); } fma(&mut o.phi, dot(&k[full], &on(&e[b], &k[a])), &ph[a]); }
    o
}
/// ψ propagation without k-slash and its derivative in z.
fn prop(a: f64, z: f64) -> (f64, f64) { let g = fermi(a, 0., z).0; let h = 1e-4 * (z + 0.01); (g, (8. * (fermi(a, 0., z + h).0 - fermi(a, 0., z - h).0) - fermi(a, 0., z + 2. * h).0 + fermi(a, 0., z - 2. * h).0) / (12. * h)) }
// gain is checked against the kernel by the rs/ray test: gap::tests::rule.
#[cfg(test)]
mod tests { use super::*;
    /// The fast loop with the simple action is the same as the general one, for three and four legs; time of both.
    #[test]
    fn quick() { let p = kernel::tests::own(); let (f, s) = (exact::Act::default(), spin::Act::default()); let mut u = 88172645463325252u64; let mut rnd = || { u ^= u << 13; u ^= u >> 7; u ^= u << 17; (u % 2000001) as f64 / 1e6 - 1. };
        for n in 2..=4 { let h: Vec<M4> = (0..n).map(|_| { let mut h = [0.; 16]; for i in 0..4 { for j in 0..=i { let v = rnd(); h[4 * i + j] = v; h[4 * j + i] = v; } } let t = trace(&h) / 4.; for i in 0..4 { h[5 * i] -= t; } h }).collect(); let legs: Vec<Leg> = h.iter().map(|h| (h, std::array::from_fn(|_| rnd()))).collect(); let (a, b) = (once(&p, &f, &s, &legs).flat(), bare(&p, &legs).flat()); let top = a.iter().fold(0f64, |m, x| m.max(x.abs()));
            let bad = a.iter().zip(&b).map(|(a, b)| (a - b).abs()).fold(0., f64::max); let time = |f: &dyn Fn() -> Amp, n: usize| { let t = std::time::Instant::now(); for _ in 0..n { std::hint::black_box(f()); } t.elapsed().as_secs_f64() / n as f64 * 1e6 }; println!("{n} legs: {bad:.1e} out of {top:.1}; {:.1} and {:.1} us", time(&|| once(&p, &f, &s, &legs), 50), time(&|| bare(&p, &legs), 500)); assert!(bad < 2e-5 * top, "{n}: {a:?} {b:?}");
            // the same with four sets at once: each has its own modes, momenta are common
            let sets: Vec<Vec<M4>> = (0..4).map(|c| (0..n).map(|i| h[(i + c) % n].map(|x| x * (1. + c as f64))).collect()).collect(); let ks: Vec<V4> = legs.iter().map(|l| l.1).collect(); let line = props(&p, &ks); let m: Vec<wide::Mat4> = (0..n).map(|i| wide::pack(std::array::from_fn(|c| &sets[c][i]))).collect(); let m: Vec<&wide::Mat4> = m.iter().collect(); let got = wide::bare_wide(&line, &ks, &m).map(|x| x.get()); for c in 0..4 { let l: Vec<Leg> = sets[c].iter().zip(&ks).map(|(h, k)| (h, *k)).collect(); let need = bare_by(&line, &l).flat(); let top = need.iter().fold(0f64, |m, x| m.max(x.abs())); for i in 0..Amp::N { assert!((got[i][c] - need[i]).abs() < 1e-13 * top, "{n} {c} {i}: {} {}", got[i][c], need[i]); } } let t = std::time::Instant::now(); for _ in 0..2000 { std::hint::black_box(wide::bare_wide(&line, &ks, &m)); } println!("  four at once {:.2} us", t.elapsed().as_secs_f64() / 2000. * 1e6); } }
    /// gain_one: one place out of four against enumeration of all places by the same chains; the added term is random but covariant - the tree vertex of the action with a pole itself.
    #[test]
    fn lone() { let p = kernel::tests::own(); let (f, s) = (exact::Act::default(), spin::Act::default()); let (fz, sz) = (exact::Act { z: vec![(0.3, 0.7)] }, spin::Act { z: vec![(0.2, 0.9)], y: vec![(-0.4, 0.5)] }); let l = 0.9; let h = modes([0., 1.])[5]; let side = 0.5 * 3f64.sqrt(); let eps = 1e-5 * l; let mut got = [0.; 5]; let mut need = [0.; 5]; let mut all = [0.; 5];
        for (q, w) in plane(l, UP + l, 2, 3) { let (u, z) = dir(&q); let m = modes(u); let g = line(&p, z, Rate::Full); let back = q.map(|x| -x); for (b, o) in gain_one(&p, (&f, &s), l, &q, w).iter().enumerate() { let a = tree(&fz, &sz, &[(&h, [0., 0., 0., l]), (&m[b], q)]).flat(); for j in 0..5 { got[j] += o[j].iter().zip(&a).map(|(x, y)| x * y).sum::<f64>(); } }
            for b in 0..6 { let g = g[(b == 5) as usize]; for sg in [1., -1.] { let e = [0., 0., 0., sg * l]; let legs: Vec<Leg> = vec![(&m[b], back), (&m[b], q), (&h, e)]; let gr = spin::Ground::new(&legs); { let c = 0.25 * w; let run = |k: V4| spin::chain(&p, &spin::Tab::new(&gr, &k, &s, true), &s, None).map(|r| -> Two { std::array::from_fn(|i| std::array::from_fn(|k| g.0 * r[1][i][k] + g.1 * r[0][i][k])) }); let r = run([0.; 4]); all[0] += c * 0.5 * (r[1][0][0] + r[1][1][0]); all[1] += c * along(&r[0], &axis(3, 1.)) / (-0.25 * side * l * sg); for ax in 0..4 { let d = (along(&run(axis(ax, eps))[0], &axis(ax, 1.)) - along(&r[0], &axis(ax, 1.))) / eps; if ax == 3 { all[2] += c * d / (-0.5 * side); } else { all[3] += 2. * c * d / side; } } let s3 = axis(3, 1e-6 * l * sg); all[4] += -c * (g * exact::chain(&p, &exact::Field::new(&legs, &s3, &f), 1, 2, None)).1 / (1e-6 * l * l * h[15]); } for (spot, k) in [(5, back), (6, q)] { let pair = [(&h, e), (&m[b], k)]; let c = 0.25 * w; let gz = spin::Ground::new(&pair); let run = |k: V4| { let first = spin::Tab::new(&gz, &k, &sz, false).last(); spin::chain(&p, &spin::Tab::new(&gr, &k, &s, true), &s, Some((spot, &first))).map(|r| -> Two { std::array::from_fn(|i| std::array::from_fn(|k| g.0 * r[1][i][k] + g.1 * r[0][i][k])) }) }; let r = run([0.; 4]); need[0] += c * 0.5 * (r[1][0][0] + r[1][1][0]); let k0 = along(&r[0], &axis(3, 1.)); need[1] += c * k0 / (-0.25 * side * l * sg);
                for ax in 0..4 { let d = (along(&run(axis(ax, eps))[0], &axis(ax, 1.)) - along(&r[0], &axis(ax, 1.))) / eps; if ax == 3 { need[2] += c * d / (-0.5 * side); } else { need[3] += 2. * c * d / side; } }
                let s3 = axis(3, 1e-6 * l * sg); let first = exact::Field::new(&pair, &s3, &fz).table()[0][3]; need[4] += -c * (g * exact::chain(&p, &exact::Field::new(&legs, &s3, &f), 1, 2, Some((spot, first)))).1 / (1e-6 * l * l * h[15]); } } } }
        // normalization: h on the field from loops_of - everything except h on the graviton
        let (mut line_s, mut line_f) = (0., [0.; 4]); let v = Verts::new(); for (q, w) in plane(l, UP + l, 2, 3) { let lp = Loop::new(&v, std::slice::from_ref(&p), &[0.], Rate::Full, 5, l, &q); for sg in [1i32, -1] { let mat = lp.line(0, -sg, &[sg]); let back = add(&lp.q, -sg as f64 * l).map(|x| -x); for a in 0..6 { for b in 0..6 { let g = mat[a][b]; if g.0 == 0. && g.1 == 0. { continue; } let legs: Vec<Leg> = vec![(&lp.m[(1 - sg) as usize][a], back), (&lp.m[1][b], lp.q)]; let c = 0.25 * w; let gr = spin::Ground::new(&legs); let run = |k: V4| spin::chain(&p, &spin::Tab::new(&gr, &k, &s, true), &s, None).map(|r| -> Two { std::array::from_fn(|i| std::array::from_fn(|k| g.0 * r[1][i][k] + g.1 * r[0][i][k])) }); let r = run([0.; 4]); line_f[0] += c * 0.5 * (r[1][0][0] + r[1][1][0]); line_f[1] += c * along(&r[0], &axis(3, 1.)) / (-0.25 * side * l * sg as f64); for ax in 0..4 { let d = (along(&run(axis(ax, eps))[0], &axis(ax, 1.)) - along(&r[0], &axis(ax, 1.))) / eps; if ax == 3 { line_f[2] += c * d / (-0.5 * side); } else { line_f[3] += 2. * c * d / side; } } let s3 = axis(3, 1e-6 * l * sg as f64); line_s += -c * (g * exact::chain(&p, &exact::Field::new(&legs, &s3, &f), 1, 2, None)).1 / (1e-6 * l * l * h[15]); } } } }
        let (x, y) = (spin::loops_of(&p, &s, (true, false), l, UP + l, (2, 3), 4), exact::loops_of(&p, &f, (true, false), l, UP + l, (2, 3), 4)); for (j, old) in [x[0], x[1], x[2], x[3], y[0]].into_iter().enumerate() { let new = all[j] + if j < 4 { line_f[j] } else { line_s }; println!("all places, {j}: {new:+.6} {old:+.6}"); assert!((new - old).abs() < 1e-4 * (1e-2 + old.abs()), "normalization {j}"); }
        for j in 0..5 { println!("one h, {j}: {:+.6} {:+.6}", got[j], need[j]); assert!((got[j] - need[j]).abs() < 1e-3 * (1e-3 + need[j].abs()), "{j}"); } }
}
