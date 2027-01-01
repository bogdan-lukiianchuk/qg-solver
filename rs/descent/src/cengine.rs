//! Traces at complex couplings: the same tables and formulas as in engine.rs, complex arithmetic. Needed to carry the flow along t + i delta around poles.
use super::*;
use crate::tables::C;

/// Four complex numbers: lane - state.
#[derive(Clone, Copy)]
struct Z(V, V);
#[inline(always)] unsafe fn z0() -> Z { Z(_mm256_setzero_pd(), _mm256_setzero_pd()) }
#[inline(always)] unsafe fn mul(a: Z, b: Z) -> Z { Z(_mm256_fmsub_pd(a.0, b.0, _mm256_mul_pd(a.1, b.1)), _mm256_fmadd_pd(a.0, b.1, _mm256_mul_pd(a.1, b.0))) }
#[inline(always)] unsafe fn fma(a: Z, b: Z, c: Z) -> Z { Z(_mm256_fnmadd_pd(a.1, b.1, _mm256_fmadd_pd(a.0, b.0, c.0)), _mm256_fmadd_pd(a.1, b.0, _mm256_fmadd_pd(a.0, b.1, c.1))) }
#[inline(always)] unsafe fn neg(a: Z) -> Z { let s = _mm256_set1_pd(-0.); Z(_mm256_xor_pd(a.0, s), _mm256_xor_pd(a.1, s)) }
#[inline(always)] unsafe fn n2(a: Z) -> V { _mm256_fmadd_pd(a.0, a.0, _mm256_mul_pd(a.1, a.1)) }
fn el(v: V) -> [f64; 4] { unsafe { std::mem::transmute(v) } }
type Mz<const M: usize> = [[Z; M]; M];

/// Inversion of a general complex matrix without permutations; lanes with a small pivot - again with permutations.
#[inline(always)]
unsafe fn inv<const M: usize>(m: &Mz<M>, ok: &mut [bool; 4]) -> Mz<M> {
    let mut a = *m;
    let mut top = _mm256_setzero_pd();
    for i in 0..M { top = _mm256_max_pd(top, n2(a[i][i])); }
    let lim = _mm256_mul_pd(top, _mm256_set1_pd(PIV * PIV));
    let mut good = _mm256_cmp_pd::<_CMP_GT_OQ>(top, _mm256_setzero_pd());
    for k in 0..M {
        let q = n2(a[k][k]);
        good = _mm256_and_pd(good, _mm256_cmp_pd::<_CMP_GT_OQ>(q, lim));
        let r = _mm256_div_pd(_mm256_set1_pd(1.), q); let d = Z(_mm256_mul_pd(a[k][k].0, r), _mm256_xor_pd(_mm256_mul_pd(a[k][k].1, r), _mm256_set1_pd(-0.)));
        a[k][k] = Z(_mm256_set1_pd(1.), _mm256_setzero_pd());
        for j in 0..M { a[k][j] = mul(a[k][j], d); }
        let rk = a[k];
        for i in 0..M { if i != k { let f = neg(a[i][k]); a[i][k] = z0(); for j in 0..M { a[i][j] = fma(f, rk[j], a[i][j]); } } }
    }
    let g = _mm256_movemask_pd(good);
    if g != 15 { for n in 0..4 { if g >> n & 1 == 0 {
        let q: Vec<Vec<C>> = m.iter().map(|r| r.iter().map(|z| C(el(z.0)[n], el(z.1)[n])).collect()).collect();
        match cinv(q) { None => ok[n] = false, Some(x) => for i in 0..M { for j in 0..M { let (mut p, mut q) = (el(a[i][j].0), el(a[i][j].1)); p[n] = x[i][j].0; q[n] = x[i][j].1; a[i][j] = Z(_mm256_loadu_pd(p.as_ptr()), _mm256_loadu_pd(q.as_ptr())); } } }
    } } }
    a
}
/// Inversion with pivoting.
pub fn cinv(mut a: Vec<Vec<C>>) -> Option<Vec<Vec<C>>> {
    let n = a.len(); let ab = |z: C| z.0 * z.0 + z.1 * z.1; let mut perm = vec![0; n];
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| ab(a[i][k]).total_cmp(&ab(a[j][k]))).unwrap();
        if !(ab(a[p][k]) > 0.) || !ab(a[p][k]).is_finite() { return None; }
        perm[k] = p; a.swap(k, p); let d = a[k][k].inv(); a[k][k] = C(1., 0.); for x in &mut a[k] { *x = *x * d; } let rk = a[k].clone();
        for i in 0..n { if i != k { let f = a[i][k]; a[i][k] = C(0., 0.); for j in 0..n { a[i][j] = a[i][j] - f * rk[j]; } } }
    }
    for k in (0..n).rev() { if perm[k] != k { for r in a.iter_mut() { r.swap(k, perm[k]); } } }
    Some(a)
}
#[inline(always)]
unsafe fn mm(a: &Mz<10>, b: &Mz<10>) -> Mz<10> { let mut c = [[z0(); 10]; 10]; for i in 0..10 { for k in 0..10 { let x = a[i][k]; for j in 0..10 { c[i][j] = fma(x, b[k][j], c[i][j]); } } } c }
#[inline(always)]
unsafe fn sy(p: &[Z]) -> Mz<10> { let mut m = [[z0(); 10]; 10]; let mut u = 0; for i in 0..10 { for j in i..10 { m[i][j] = p[u]; m[j][i] = p[u]; u += 1; } } m }

#[derive(Clone, Copy)]
pub struct Zc { pub re: Case, pub im: Case }
impl Zc { pub fn new(x: &[C]) -> Zc { let f = |g: fn(&C) -> f64| { let v: Vec<f64> = x.iter().map(g).collect(); Case::new(v[0], v[1], &v[2..2 + NB], &v[2 + NB..]) }; let (re, mut im) = (f(|z| z.0), f(|z| z.1)); im.a[0] = 0.; Zc { re, im } } }
type R4 = [[C; NW]; 4];

/// A wave point for four states.
fn cpoint(x: &[f64; TP], h: f64, cr: &[Case; 4], ci: &[Case; 4], r: &mut R4) -> [bool; 4] { unsafe {
    let (mut a, mut b) = ([[0f64; LA]; 4], [[0f64; LA]; 4]);
    contract::<4>(x.as_ptr(), cr, &mut a); contract::<4>(x.as_ptr(), ci, &mut b);
    let v: [Z; LA] = std::array::from_fn(|i| Z(_mm256_setr_pd(a[0][i], a[1][i], a[2][i], a[3][i]), _mm256_setr_pd(b[0][i], b[1][i], b[2][i], b[3][i])));
    let mut ok = [true; 4];
    let xm = inv(&sy(&v[..55]), &mut ok); let xs = [inv(&sy(&v[55..110]), &mut ok), inv(&sy(&v[110..165]), &mut ok)];
    let mut o = [z0(); PY]; let mut z = sy(&v[365..420]); for e in z.iter_mut().flatten() { *e = neg(*e); }
    for s in 0..2 {
        let p = &v[165 + 100 * s..265 + 100 * s]; let a1: Mz<10> = std::array::from_fn(|i| std::array::from_fn(|j| p[10 * i + j]));
        let b = mm(&a1, &xs[s]); let k = mm(&xm, &b);
        for i in 0..10 { for j in 0..10 { o[55 + 100 * s + 10 * i + j] = neg(k[i][j]); for l in 0..10 { z[i][j] = fma(b[i][l], a1[j][l], z[i][j]); } } }
    }
    let t = mm(&mm(&xm, &z), &xm);
    let mut u = 0;
    for i in 0..10 { for j in i..10 { let f = |x: Z| if i == j { x } else { Z(_mm256_add_pd(x.0, x.0), _mm256_add_pd(x.1, x.1)) }; o[u] = f(t[i][j]); o[255 + u] = f(xm[i][j]); u += 1; } }
    let (mut gr, mut gi) = ([[0f64; PY]; 4], [[0f64; PY]; 4]);
    for i in 0..PY { let (p, q) = (el(o[i].0), el(o[i].1)); for n in 0..4 { gr[n][i] = p[n]; gi[n][i] = q[n]; } }
    let (mut tr, mut ti) = ([[0f64; 2 * NY]; 4], [[0f64; 2 * NY]; 4]);
    dots::<4>(x.as_ptr().add(TA), &gr, &mut tr); dots::<4>(x.as_ptr().add(TA), &gi, &mut ti);
    for n in 0..4 { let mut b = C(0., 0.); for j in 0..NY { b = b + C(cr[n].y[j], ci[n].y[j]) * C(tr[n][j], ti[n][j]); r[n][1 + j] = C(h * tr[n][NY + j], h * ti[n][NY + j]); } r[n][0] = b.k(h); }
    ok
} }
/// Spheres: matrix sum c_i H_i, H_i hermitian, c_i complex; the diagonal of the inverse is needed.
unsafe fn csph<const M: usize>(d: &[f64], cr: &[Case; 4], ci: &[Case; 4], r: &mut R4) -> [bool; 4] {
    assert!(!LR, "compressed tables: real calculation only"); let cv: [Z; NG] = std::array::from_fn(|i| { let f = |c: &[Case; 4]| _mm256_setr_pd(c[0].a[1 + i], c[1].a[1 + i], c[2].a[1 + i], c[3].a[1 + i]); Z(f(cr), f(ci)) });
    let mut ok = [true; 4]; let mut s = [z0(); 2 * NY];
    for x in d.chunks_exact(sst(M)) {
        let mut p = [z0(); 100];
        for i in 0..NG { for (e, t) in p[..M * M].iter_mut().zip(&x[1 + i * M * M..]) { let t = _mm256_broadcast_sd(t); *e = Z(_mm256_fmadd_pd(cv[i].0, t, e.0), _mm256_fmadd_pd(cv[i].1, t, e.1)); } }
        let mut a = [[z0(); M]; M]; let mut u = 0;
        for i in 0..M { a[i][i] = p[i]; for j in i + 1..M {     // a_ij = p + i q, a_ji = p - i q
            let (p, q) = (p[M + u], p[M + M * (M - 1) / 2 + u]); a[i][j] = Z(_mm256_sub_pd(p.0, q.1), _mm256_add_pd(p.1, q.0)); a[j][i] = Z(_mm256_add_pd(p.0, q.1), _mm256_sub_pd(p.1, q.0)); u += 1; } }
        let g = inv(&a, &mut ok); let h = _mm256_set1_pd(0.5 * x[0]);
        for i in 0..M { let f = Z(_mm256_mul_pd(h, g[i][i].0), _mm256_mul_pd(h, g[i][i].1)); for (e, y) in s.iter_mut().zip(&x[1 + NG * M * M + i * 2 * NY..]) { let y = _mm256_broadcast_sd(y); *e = Z(_mm256_fmadd_pd(f.0, y, e.0), _mm256_fmadd_pd(f.1, y, e.1)); } }
    }
    for n in 0..4 { let e = |j: usize| C(el(s[j].0)[n], el(s[j].1)[n]); let mut b = C(0., 0.); for j in 0..NY { b = b + C(cr[n].y[j], ci[n].y[j]) * e(j); r[n][1 + j] = e(NY + j); } r[n][0] = b; }
    ok
}
impl Engine {
    /// Real and imaginary parts of the traces; in linear transformations (linear) they go separately.
    pub fn cpass(&self, cs: &[Zc]) -> Vec<[Out; 2]> { assert!(self.fast.is_none(), "QG_QUICK: there are no complex states");
        let next = AtomicUsize::new(0); let ns = cs.len();
        let zero = || vec![std::array::from_fn::<Out, 2, _>(|_| Out { t: vec![[[0.; NW]; 2]; self.waves.len()], s: [[[0.; NW]; 11]; 2], sc: [[[0.; NW]; 11]; 2], x: [[0.; NW]; 4], eps: 0., near: None, ok: true }); ns];
        let gr: Vec<([Case; 4], [Case; 4])> = cs.chunks(4).map(|c| (std::array::from_fn(|n| c[n.min(c.len() - 1)].re), std::array::from_fn(|n| c[n.min(c.len() - 1)].im))).collect();
        let parts: Vec<Vec<[Out; 2]>> = std::thread::scope(|sc| {
            let h: Vec<_> = (0..self.threads).map(|_| sc.spawn(|| {
                let mut o = zero(); let mut r = [[C(0., 0.); NW]; 4];
                loop {
                    let j = next.fetch_add(1, Ordering::Relaxed); if j >= self.jobs.len() { return o; }
                    match self.jobs[j] {
                        Job::W(p, k, a, b) => { let w = &self.waves[p]; let at = if k == 1 { w.n[0] } else { 0 };
                            for i in at + a..at + b { for (q, (cr, ci)) in gr.iter().enumerate() { let ok = cpoint(w.at(i), 0.5 * w.wt[i], cr, ci, &mut r); for n in 0..4.min(ns - 4 * q) { let o = &mut o[4 * q + n]; o[0].ok &= ok[n]; for l in 0..NW { o[0].t[p][k][l] += r[n][l].0; o[1].t[p][k][l] += r[n][l].1; } } } } }
                        Job::S(q, g, a, b) => { let s = &self.sph[q]; let g = &s.g[g]; let l = sst(g.m); let d = &self.sd[g.at + a * l..g.at + b * l];
                            for (q, (cr, ci)) in gr.iter().enumerate() {
                                macro_rules! sel { ($($m:literal)*) => { match g.m { $($m => unsafe { csph::<$m>(d, cr, ci, &mut r) },)* _ => panic!() } } }
                                let ok = sel!(1 2 3 4 5 6 7 8 9 10);
                                for n in 0..4.min(ns - 4 * q) { let o = &mut o[4 * q + n]; o[0].ok &= ok[n]; for l in 0..NW { o[0].s[s.k][s.i][l] += r[n][l].0; o[1].s[s.k][s.i][l] += r[n][l].1; } } } }
                    }
                }
            })).collect();
            h.into_iter().map(|x| x.join().unwrap()).collect()
        });
        let mut o = zero();
        for part in &parts { for (a, b) in o.iter_mut().flatten().zip(part.iter().flatten()) {
            a.ok &= b.ok;
            for (x, y) in a.t.iter_mut().flatten().flatten().zip(b.t.iter().flatten().flatten()) { *x += y; }
            for (x, y) in a.s.iter_mut().flatten().flatten().zip(b.s.iter().flatten().flatten()) { *x += y; }
        } }
        for a in o.iter_mut() { for (x, w) in a[0].t.iter_mut().zip(&self.waves) { for j in 0..2 { x[j][0] += w.v[j]; } } for s in &self.sph { a[0].s[s.k][s.i][0] += s.v; } }
        o
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    /// Inversion: random complex matrices, a lane with a zero diagonal requires permutations.
    #[test]
    fn complex_inverse() { unsafe {
        let mut s = 5u64; let mut rnd = || { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5 };
        for _ in 0..50 {
            let m: [[[[f64; 4]; 2]; 6]; 6] = std::array::from_fn(|i| std::array::from_fn(|j| std::array::from_fn(|_| std::array::from_fn(|n| if i == j && n == 2 { 0. } else { rnd() + if i == j { 2. } else { 0. } }))));
            let a: Mz<6> = m.map(|r| r.map(|z| Z(_mm256_loadu_pd(z[0].as_ptr()), _mm256_loadu_pd(z[1].as_ptr()))));
            let mut ok = [true; 4]; let x = inv(&a, &mut ok); assert_eq!(ok, [true; 4]);
            for i in 0..6 { for j in 0..6 { let mut e = z0(); for k in 0..6 { e = fma(a[i][k], x[k][j], e); } for n in 0..4 { assert!((el(e.0)[n] - (i == j) as u8 as f64).abs() < 1e-10 && el(e.1)[n].abs() < 1e-10); } } }
        }
    } }
}
