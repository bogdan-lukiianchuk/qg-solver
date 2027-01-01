//! Vertices: scalar in the metric 1 + sum e_i h_i, charged scalar and fermion (second order, -D-slash^2) in a photon field.
use crate::{diag::*, geo::{mm, acc, subs, M4, ID}, poly::*};
pub type V4 = [f64; 4];
pub fn outer(a: &V4, b: &V4) -> M4 { std::array::from_fn(|i| a[i / 4] * b[i % 4]) }
pub fn sym(a: &V4, b: &V4) -> M4 { std::array::from_fn(|i| 0.5 * (a[i / 4] * b[i % 4] + b[i / 4] * a[i % 4])) }
pub fn sum(t: &[(f64, M4)]) -> M4 { let mut o = [0.; 16]; for (k, m) in t { acc(&mut o, *k, m); } o }
/// sqrt g g^{ab} and sqrt g over subsets of legs (linear in each leg).
pub fn density(h: &[M4]) -> ([M4; 16], [f64; 16]) {
    let (mut gi, mut sg) = ([[0.; 16]; 16], [0.; 16]); gi[0] = ID; sg[0] = 1.;
    for s in 1..1usize << h.len() { let i = (usize::BITS - 1 - s.leading_zeros()) as usize; let rest = s ^ (1 << i);
        for a in subs(rest) { let x = mm(&gi[rest ^ a], &h[i]); let y = mm(&x, &gi[a]); acc(&mut gi[s], -1., &y); sg[s] += 0.5 * sg[a] * (x[0] + x[5] + x[10] + x[15]); } }
    let d = std::array::from_fn(|s| { let mut m = [0.; 16]; if s < 1 << h.len() { for a in subs(s) { acc(&mut m, sg[a], &gi[s ^ a]); } } m });
    (d, sg)
}
/// Scalar: K = -d_a sqrt g g^{ab} d_b (the density does not matter: delta(0) = 0 in dimensional regularization). W = 1/2 Tr ln K.
pub fn scalar(h: &[M4]) -> Vfun<'static> { let (d, sg) = density(h); Box::new(move |s, a, b| Some(Mp::one(Poly::bilinear(a, &d[s], b, sg[s])))) }
fn d4(a: &V4, b: &V4) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
/// Charged scalar: K = -(d + iA)^2, vertices (2q + a + b).e and 2 e.e'. W = Tr ln K.
pub fn charged(e: &[V4]) -> Vfun<'static> { let e = e.to_vec(); Box::new(move |s, a, b| photon(&e, s, a, b).map(Mp::one)) }
fn photon(e: &[V4], s: usize, a: R2, b: R2) -> Option<Poly> { let l: Vec<&V4> = (0..e.len()).filter(|i| s >> i & 1 == 1).map(|i| &e[i]).collect(); match l.len() { 1 => Some(Poly::linear(l[0].map(|x| 2. * x), l[0][0] * (a[0] + b[0]) + l[0][1] * (a[1] + b[1]))), 2 => Some(Poly::cst(2. * d4(l[0], l[1]))), _ => None } }
/// Left multiplications by the quaternions 1, i, j, k.
fn quat() -> [M4; 4] { let t = |r: [[i32; 4]; 4]| -> M4 { std::array::from_fn(|i| r[i / 4][i % 4] as f64) }; [ID, t([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]), t([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]]), t([[0, 0, 0, -1], [0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, 0]])] }
/// gamma_a gamma_b on one chirality: s_a s_b^* (chi = 0) or s_a^* s_b (chi = 1); the matrices are real 4 x 4, the trace is twice the spinor one.
pub fn gamma2(chi: usize) -> [[M4; 4]; 4] { let q = quat(); let conj = |i: usize| -> M4 { if i == 0 { q[0] } else { q[i].map(|x| -x) } }; std::array::from_fn(|a| std::array::from_fn(|b| if chi == 0 { mm(&q[a], &conj(b)) } else { mm(&conj(a), &q[b]) })) }
/// Fermion: -D-slash^2 = -D^2 + 1/2 [k-slash, e-slash] per leg. W = -1/2 Tr ln; the trace of the real matrices is divided by 2 in the coefficient.
pub fn fermion(e: &[V4], k: &[R2], chi: usize) -> Vfun<'static> { let (e, k, g) = (e.to_vec(), k.to_vec(), gamma2(chi)); Box::new(move |s, a, b| {
    let p = photon(&e, s, a, b)?; let mut m = [0.; 16];
    if s.count_ones() == 1 { let i = s.trailing_zeros() as usize; for x in 0..2 { for y in 0..4 { acc(&mut m, 0.5 * k[i][x] * e[i][y], &g[x][y]); acc(&mut m, -0.5 * k[i][x] * e[i][y], &g[y][x]); } } }
    Some(Mp { dim: 4, e: (0..16).map(|i| { let mut q = Poly::cst(m[i]); if i % 5 == 0 { q.add(1., &p); } q }).collect() })
}) }
