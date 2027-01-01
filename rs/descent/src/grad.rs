//! One state, compressed tables (lr): four integration points per pass and, on demand, derivatives of the traces in all couplings by reverse accumulation.
//! The basic quantity per point: b = <y, Y0> with factors from A. Its derivative in the matrices A is computed once per point and contracted with the A tables of all couplings, so the full Jacobian costs several residuals, not two states per coupling.
use super::*;

/// Contraction of A for one state; returns the start of the Y blocks.
#[inline(always)]
fn ctr(x: &[f64], rk: &[u8; RK], iv: Option<f64>, c: &Case, a: &mut [f64; LA]) -> usize {
    a.fill(0.); for i in 0..3 { axpy(c.a[i], &x[i * LA..(i + 1) * LA], a); } let mut at = 3 * LA + 2 * LY; let kk = rank(rk); let gc = coef(&x[at..at + kk * NB], [&c.a[3..3 + NB], &c.a[3 + NB..3 + 2 * NB]]); at += kk * NB;
    let mut put = |b: usize, g: usize, o: usize, m: usize, at: &mut usize, s: f64| { let q = rk[b]; let l = size_of(q, 1, m, kk); let v = &x[*at..*at + l]; *at += l; let cf = &c.a[3 + g * NB..3 + (g + 1) * NB]; let o = &mut a[o..o + m];
        if q == RAW { for (k, v) in cf.iter().zip(v.chunks_exact(m)) { axpy(s * k, v, o); } } else { let (e, t) = v.split_at(q as usize * m); for (e, t) in e.chunks_exact(m).zip(t.chunks_exact(kk.max(1))) { axpy(s * dot8(t, &gc[g][..kk]), e, o); } } };
    for g in 0..2 { for (b, (o, m)) in BA.into_iter().enumerate() { put(g * 6 + b, g, o, m, &mut at, 1.); } }
    if let Some(s) = iv { let mut p = at + ylen(rk) + LA - 165; for g in 0..2 { for (b, (o, m)) in BI.into_iter().enumerate() { put(20 + g * 3 + b, g, o, m, &mut p, s); } } let p = at + ylen(rk); axpy(s * c.a[2], &x[p..p + LA - 165], &mut a[165..]); }
    at
}
/// Inverse to ctr: g[m] += <A_m, b>, m = u, w, C, D; dr - derivative in the insertion factor.
#[inline(always)]
fn ctr_t(x: &[f64], rk: &[u8; RK], iv: Option<f64>, b: &[f64; LA], g: &mut [f64; NW], dr: Option<(&Case, &mut f64)>) {
    for i in 0..2 { g[i] += dot8(&x[(i + 1) * LA..(i + 2) * LA], b); } let mut at = 3 * LA + 2 * LY; let kk = rank(rk); let gm = &x[at..at + kk * NB]; at += kk * NB; let mut gk = [[0f64; NB]; 2];
    let put = |g: &mut [f64; NW], gk: &mut [[f64; NB]; 2], k: usize, h: usize, o: usize, m: usize, at: &mut usize, s: f64| { let q = rk[k]; let l = size_of(q, 1, m, kk); let v = &x[*at..*at + l]; *at += l; let w = &b[o..o + m]; let o = &mut g[2 + h * NB..2 + (h + 1) * NB];
        if q == RAW { for (o, v) in o.iter_mut().zip(v.chunks_exact(m)) { *o += s * dot8(v, w); } } else { let (e, t) = v.split_at(q as usize * m); for (e, t) in e.chunks_exact(m).zip(t.chunks_exact(kk.max(1))) { axpy(s * dot8(e, w), t, &mut gk[h]); } } };
    for h in 0..2 { for (k, (o, m)) in BA.into_iter().enumerate() { put(g, &mut gk, h * 6 + k, h, o, m, &mut at, 1.); } }
    let flush = |g: &mut [f64; NW], gk: &mut [[f64; NB]; 2]| for h in 0..2 { back(gm, &gk[h][..kk], &mut g[2 + h * NB..2 + (h + 1) * NB]); gk[h] = [0.; NB]; }; flush(g, &mut gk);
    if let Some(s) = iv { let was = *g; let p = at + ylen(rk); let mut at = p + LA - 165; for h in 0..2 { for (k, (o, m)) in BI.into_iter().enumerate() { put(g, &mut gk, 20 + h * 3 + k, h, o, m, &mut at, s); } } flush(g, &mut gk); g[1] += s * dot8(&x[p..p + LA - 165], &b[165..]); if let Some((c, d)) = dr { *d += (0..NW).map(|i| c.a[1 + i] * (g[i] - was[i])).sum::<f64>() / s; } }
}
/// t[k][j] = <Y_kj, q>.
#[inline(always)]
fn dts(x: &[f64], rk: &[u8; RK], ya: usize, q: &[f64; PY], t: &mut [[f64; NY]; 2]) {
    let yw = &x[3 * LA..3 * LA + 2 * LY]; *t = [[0.; NY]; 2]; for k in 0..2 { t[k][0] = dot8(&yw[k * LY..(k + 1) * LY], &q[..LY]); } let kk = rank(rk); let gm = &x[3 * LA + 2 * LY..3 * LA + 2 * LY + kk * NB]; let mut at = ya; let mut z = [[0f64; 2 * NB]; 2];
    for g in 0..2 { for (b, (o, m)) in BY.into_iter().enumerate() { let e = rk[12 + g * 4 + b]; let l = size_of(e, 2, m, kk); let v = &x[at..at + l]; at += l; let w = &q[o..o + m]; let mut u = [0f64; 2 * NB];
        if e == RAW { for (u, v) in u.iter_mut().zip(v.chunks_exact(m)) { *u = dot8(v, w); } } else { let (e, f) = v.split_at(e as usize * m); for (e, f) in e.chunks_exact(m).zip(f.chunks_exact(2 * kk.max(1))) { axpy(dot8(e, w), f, &mut z[g]); } continue; }
        for k in 0..2 { for j in 0..NB { t[k][1 + g * NB + j] += u[k * NB + j]; } } } for h in 0..2 { back(gm, &z[g][h * kk..(h + 1) * kk], &mut t[h][1 + g * NB..1 + (g + 1) * NB]); } }
}
/// o = sum y_j Y_0j.
#[inline(always)]
fn ctr_y(x: &[f64], rk: &[u8; RK], mut at: usize, y: &[f64; NY], o: &mut [f64; PY]) {
    o.fill(0.); axpy(y[0], &x[3 * LA..3 * LA + LY], &mut o[..LY]); let kk = rank(rk); let gc = coef(&x[3 * LA + 2 * LY..3 * LA + 2 * LY + kk * NB], [&y[1..1 + NB], &y[1 + NB..1 + 2 * NB]]);
    for g in 0..2 { let cf = &y[1 + g * NB..1 + (g + 1) * NB]; for (b, (i, m)) in BY.into_iter().enumerate() { let e = rk[12 + g * 4 + b]; let l = size_of(e, 2, m, kk); let v = &x[at..at + l]; at += l; let o = &mut o[i..i + m];
        if e == RAW { for (k, v) in cf.iter().zip(v.chunks_exact(m)) { axpy(*k, v, o); } } else { let (e, f) = v.split_at(e as usize * m); for (e, f) in e.chunks_exact(m).zip(f.chunks_exact(2 * kk.max(1))) { axpy(dot8(&f[..kk], &gc[g][..kk]), e, o); } } } }
}
#[inline(always)]
unsafe fn tr4(r: [V; 4]) -> [V; 4] { let (a, b, c, d) = (_mm256_unpacklo_pd(r[0], r[1]), _mm256_unpackhi_pd(r[0], r[1]), _mm256_unpacklo_pd(r[2], r[3]), _mm256_unpackhi_pd(r[2], r[3])); [_mm256_permute2f128_pd::<0x20>(a, c), _mm256_permute2f128_pd::<0x20>(b, d), _mm256_permute2f128_pd::<0x31>(a, c), _mm256_permute2f128_pd::<0x31>(b, d)] }
#[inline(always)]
unsafe fn sub(a: &S10, b: &S10) -> S10 { std::array::from_fn(|i| std::array::from_fn(|j| _mm256_sub_pd(a[i][j], b[i][j]))) }
/// Derivative of b = <yb, g(A)> in A; g - the same factors as in weights. Notation: X, Xs - inverses, B = A1s Xs, K = X B, H = X P0 X, V = (X P1s) Xs:
/// dA1s: 2 H B - V; dAs: -(H B - V)^T B; dA2: -H; dA0: -(X Z H + (X P2 X - K (X P1s)^T) / 2 + the same transposed).
unsafe fn adjoint(a: &[[f64; LA]; 4], yb: &[[f64; PY]; 4], g: &[[f64; PY]; 4], ab: &mut [[f64; LA]; 4]) {
    let load = |a: &[f64], b: &[f64], c: &[f64], d: &[f64], n: usize, v: &mut [V]| for i in (0..n).step_by(4) { let r = tr4([_mm256_loadu_pd(a.as_ptr().add(i)), _mm256_loadu_pd(b.as_ptr().add(i)), _mm256_loadu_pd(c.as_ptr().add(i)), _mm256_loadu_pd(d.as_ptr().add(i))]); v[i..i + 4].copy_from_slice(&r); };
    let z0 = _mm256_setzero_pd(); let (mut v, mut y, mut q) = ([z0; LA], [z0; PY], [z0; PY]); load(&a[0], &a[1], &a[2], &a[3], LA, &mut v); load(&yb[0], &yb[1], &yb[2], &yb[3], PY, &mut y); load(&g[0], &g[1], &g[2], &g[3], PY, &mut q);
    let half = _mm256_set1_pd(0.5); let two = _mm256_set1_pd(2.); let sg = _mm256_set1_pd(-0.);
    let full = |p: &[V]| -> S10 { std::array::from_fn(|i| std::array::from_fn(|j| p[10 * i + j])) };
    let mut xm = vsym(&q[255..310]); for i in 0..10 { for j in 0..10 { if i != j { xm[i][j] = _mm256_mul_pd(xm[i][j], half); } } }   // X is already among the factors: g at Y2, off-diagonal ones doubled
    let mut dummy = [true; 4]; let xs = [vinv(&v[55..110], &mut dummy), vinv(&v[110..165], &mut dummy)];
    let mut z = vsym(&v[365..420]); for r in z.iter_mut() { for e in r.iter_mut() { *e = _mm256_xor_pd(*e, sg); } }
    let h = { let t = vmul(&xm, &vsym(&y[..55])); vmul(&t, &xm) }; let mut s0 = { let t = vmul(&xm, &vsym(&y[255..310])); let mut r = vmul(&t, &xm); for r in r.iter_mut() { for e in r.iter_mut() { *e = _mm256_mul_pd(*e, half); } } r };
    let mut o = [z0; LA]; let sym = |m: &S10, o: &mut [V], neg: bool| { let mut u = 0; for i in 0..10 { for j in i..10 { let x = if i == j { m[i][i] } else { _mm256_add_pd(m[i][j], m[j][i]) }; o[u] = if neg { _mm256_xor_pd(x, sg) } else { x }; u += 1; } } };
    for s in 0..2 {
        let a1 = full(&v[165 + 100 * s..265 + 100 * s]); let b = vmul(&a1, &xs[s]); vupper(&b, &vt(&a1), &mut z); let k = vmul(&xm, &b); let xp = vmul(&xm, &full(&y[55 + 100 * s..155 + 100 * s])); let vv = vmul(&xp, &xs[s]); let hb = vmul(&h, &b);
        for i in 0..10 { for j in 0..10 { o[165 + 100 * s + 10 * i + j] = _mm256_fmsub_pd(two, hb[i][j], vv[i][j]); } }
        sym(&vmul(&vt(&sub(&hb, &vv)), &b), &mut o[55 + 55 * s..110 + 55 * s], true); let mut e = vmul(&k, &vt(&xp)); for r in e.iter_mut() { for v in r.iter_mut() { *v = _mm256_mul_pd(*v, half); } } s0 = sub(&s0, &e);
    }
    for i in 0..10 { for j in 0..i { z[i][j] = z[j][i]; } } let t = vmul(&vmul(&xm, &z), &h); for i in 0..10 { for j in 0..10 { s0[i][j] = _mm256_add_pd(s0[i][j], t[i][j]); } }
    let mut u = 0; for i in 0..10 { for j in i..10 { let x = _mm256_add_pd(s0[i][j], s0[j][i]); o[u] = _mm256_xor_pd(if i == j { x } else { _mm256_add_pd(x, x) }, sg); u += 1; } }
    sym(&h, &mut o[365..420], true);
    for i in (0..LA).step_by(4) { let r = tr4([o[i], o[i + 1], o[i + 2], o[i + 3]]); for n in 0..4 { _mm256_storeu_pd(ab[n].as_mut_ptr().add(i), r[n]); } }
}
/// Up to four wave points: r - base and responses, d - derivatives of the base in u, w, C, D.
fn waves4<const G: bool>(w: &Wave, at: usize, n: usize, c: &Case, r: &mut [f64; NW], d: &mut [f64; NW], dr: &mut f64) -> bool {
    thread_local! { static BUF: std::cell::RefCell<[Vec<f64>; 4]> = const { std::cell::RefCell::new([const { vec![] }; 4]) }; } BUF.with(|bf| { let bf = &mut *bf.borrow_mut(); let ks: [&[u8; RK]; 4] = std::array::from_fn(|i| w.lr(at + i.min(n - 1), &mut bf[i])); let bf = &*bf;
    let iv = (w.r != 0.).then_some(w.r); let mut a = [[0f64; LA]; 4]; let mut st = [0usize; 4]; for i in 0..n { let (x, k) = (&bf[i][..], ks[i]); st[i] = ctr(x, k, iv, c, &mut a[i]); } for i in n..4 { a[i] = a[0]; }
    let mut q = [[0f64; PY]; 4]; let ok = unsafe { weights(std::array::from_fn(|n| &a[n]), &mut q) }; let mut t = [[0f64; NY]; 2]; let mut yb = [[0f64; PY]; 4]; let mut ab = [[0f64; LA]; 4];
    for i in 0..n { let (x, k) = (&bf[i][..], ks[i]); let h = 0.5 * w.wt[at + i]; dts(x, k, st[i], &q[i], &mut t); r[0] += h * dot8(&t[0], &c.y); axpy(h, &t[1], &mut r[1..]); if G { axpy(h, &t[0], &mut d[1..]); ctr_y(x, k, st[i], &c.y, &mut yb[i]); for v in &mut yb[i] { *v *= h; } } }
    if G { unsafe { adjoint(&a, &yb, &q, &mut ab); } for i in 0..n { let (x, k) = (&bf[i][..], ks[i]); ctr_t(x, k, iv, &ab[i], d, Some((c, dr))); } }
    ok[..n].iter().all(|x| *x) })
}
/// Inverse of a hermitian matrix with pivoting (packing as in the sphere tables).
fn herm_inv(m: usize, p: &[f64]) -> Option<([[f64; 10]; 10], [[f64; 10]; 10])> {
    let nt = m * (m - 1) / 2; let mut a = [[(0f64, 0f64); 20]; 10]; let mut u = 0; for i in 0..m { a[i][i].0 = p[i]; a[i][m + i].0 = 1.; for j in i + 1..m { a[i][j] = (p[m + u], p[m + nt + u]); a[j][i] = (p[m + u], -p[m + nt + u]); u += 1; } }
    for k in 0..m { let nm = |x: (f64, f64)| x.0 * x.0 + x.1 * x.1; let q = (k..m).max_by(|&i, &j| nm(a[i][k]).total_cmp(&nm(a[j][k]))).unwrap(); let s = nm(a[q][k]); if !(s > 0.) || !s.is_finite() { return None; } a.swap(k, q); let d = (a[k][k].0 / s, -a[k][k].1 / s); for v in a[k][..2 * m].iter_mut() { *v = (v.0 * d.0 - v.1 * d.1, v.0 * d.1 + v.1 * d.0); } let row = a[k];
        for i in 0..m { if i != k { let f = a[i][k]; for (v, r) in a[i][..2 * m].iter_mut().zip(&row) { v.0 -= f.0 * r.0 - f.1 * r.1; v.1 -= f.0 * r.1 + f.1 * r.0; } } } }
    Some((std::array::from_fn(|i| std::array::from_fn(|j| if i < m && j < m { a[i][m + j].0 } else { 0. })), std::array::from_fn(|i| std::array::from_fn(|j| if i < m && j < m { a[i][m + j].1 } else { 0. }))))
}
type Acc = ([f64; NW], [f64; NW]);
/// State o; d - in the same form, but in place of the base and responses stand the derivatives of the base in u and in w, C, D; r - derivatives of the base of the waves in the insertion factor.
pub struct Slope { pub o: Out, pub d: Out, pub r: Vec<[f64; 2]> }
fn sphere1<const G: bool>(m: usize, d: &[f64], pl: Pool, c: &Case, r: &mut Acc, g: &mut Acc) -> bool {
    macro_rules! sel { ($($m:literal)*) => { match m { $($m => unsafe { sph1::<$m, G>(d, pl, c, r, g) },)* _ => panic!("block {m}") } } } sel!(1 2 3 4 5 6 7 8 9 10)
}
/// Spheres: four blocks per pass, compensated sums. Derivative of the trace h y Y_ii (A^-1)_ii: -<A_m, A^-1 diag(h y Y) A^-1>.
unsafe fn sph1<const M: usize, const G: bool>(d: &[f64], pl: Pool, c: &Case, r: &mut Acc, gr: &mut Acc) -> bool {
    let l = sst(M); let mut good = true; let z0 = _mm256_setzero_pd(); let sg = _mm256_set1_pd(-0.); let nt = M * (M - 1) / 2; let mm = M * M;
    let add = |a: &mut Acc, v: &[f64; NW]| for i in 0..NW { add2(&mut a.0[i], &mut a.1[i], v[i], 0.); };
    for x in d.chunks(4 * l) {
        let n = x.len() / l; let mut pt = [[0f64; 100]; 4]; for (x, p) in x.chunks_exact(l).zip(&mut pt) { pl.mat(x, M, &c.a, &mut p[..mm]); } for i in n..4 { pt[i] = pt[0]; }
        let p: [V; 100] = std::array::from_fn(|i| if i < mm { _mm256_setr_pd(pt[0][i], pt[1][i], pt[2][i], pt[3][i]) } else { z0 });
        let (mut re, mut im) = ([[z0; M]; M], [[z0; M]; M]); let g = gj::<M>(&p, &mut re, &mut im);
        for i in 0..M { for j in i..M { re[i][j] = _mm256_xor_pd(re[i][j], sg); im[i][j] = _mm256_xor_pd(im[i][j], sg); } }
        if g != 15 { for q in 0..n { if g >> q & 1 == 0 { match herm_inv(M, &pt[q][..mm]) { None => good = false, Some((a, b)) => for i in 0..M { for j in i..M { for (s, v) in [(&mut re[i][j], a[i][j]), (&mut im[i][j], b[i][j])] { let mut e: [f64; 4] = std::mem::transmute(*s); e[q] = v; *s = _mm256_loadu_pd(e.as_ptr()); } } } } } } }
        let gd: [[f64; 4]; M] = std::array::from_fn(|i| std::mem::transmute(re[i][i])); let mut f = [[0f64; 4]; M];
        for (q, x) in x.chunks_exact(l).enumerate() { let h = 0.5 * x[0]; let (mut t, mut e) = ([0f64; NW], [0f64; NW]);
            for i in 0..M { let (sh, a, b) = pl.reg(x, M, i); let k = h * gd[i][q]; f[i][q] = h * (a[0] * c.y[0] + dot8(&a[1..], &c.y[1 + sh..1 + sh + NB])); t[0] += f[i][q] * gd[i][q]; t[1] += k * b[0]; axpy(k, &b[1..], &mut t[2 + sh..2 + sh + NB]); if G { e[1] += k * a[0]; axpy(k, &a[1..], &mut e[2 + sh..2 + sh + NB]); } } add(r, &t); if G { add(gr, &e); } }
        if G {
            let f: [V; M] = std::array::from_fn(|i| _mm256_loadu_pd(f[i].as_ptr())); let mut w = [z0; 100]; for i in 0..M { for j in 0..i { re[i][j] = re[j][i]; im[i][j] = _mm256_xor_pd(im[j][i], sg); } }
            let mut u = 0; for i in 0..M { for j in i..M { let (mut a, mut b) = (z0, z0); for k in 0..M { let (x, y) = (_mm256_mul_pd(f[k], re[i][k]), _mm256_mul_pd(f[k], im[i][k])); a = _mm256_fmadd_pd(x, re[k][j], _mm256_fnmadd_pd(y, im[k][j], a)); b = _mm256_fmadd_pd(x, im[k][j], _mm256_fmadd_pd(y, re[k][j], b)); }
                if i == j { w[i] = _mm256_xor_pd(a, sg); } else { let t = _mm256_set1_pd(-2.); w[M + u] = _mm256_mul_pd(t, a); w[M + nt + u] = _mm256_mul_pd(t, b); u += 1; } } }
            for (q, x) in x.chunks_exact(l).enumerate() { let v: [f64; 100] = std::array::from_fn(|i| std::mem::transmute::<V, [f64; 4]>(w[i])[q]); let mut e = [0f64; NW]; pl.mat_t(x, M, &v[..mm], &mut e); add(gr, &e); }
        }
    }
    good
}
impl Par {
    /// Derivatives of the addition to M_F in u, w, C, D.
    fn dmf(&self, c: &Case) -> [f64; NW] {
        let mut o = [0.; NW]; let k = 3. * self.c * c.a[2];
        for (_, w, kp, kd, _) in &self.nd { for (n, cw, cf, at) in [(5., 1., 1., 2 + NB), (1., self.sc[0], self.sc[1], 2)] {
            let f = |v: &[f64; 1 + NB]| cw * c.a[2] * v[0] + cf * (0..NB).map(|j| c.a[at + 1 + j] * v[1 + j]).sum::<f64>(); let (h, e) = (f(kp) - c.a[1], f(kd)); let g = w * n / (h * h);
            o[0] += 2. * k * g * e / h; o[1] += 3. * self.c * g * e; let s = |v: &[f64; 1 + NB], i: usize| g * k * (kd[i] - 2. * e / h * v[i]); o[1] += cw * s(kp, 0); for j in 0..NB { o[at + j] += cf * s(kp, 1 + j); }
        } } o
    }
}
impl Engine {
    /// Insertion factor in the wave tables.
    pub fn ins(&self) -> f64 { if self.fast.is_some() { return self.inset(); } self.waves.first().map_or(0., |w| w.r) }
    /// Whether there is reverse accumulation (compressed tables only).
    pub fn single(&self) -> bool { LR }
    /// One state with derivatives; with a collector - in a common pass with requests of other threads.
    pub fn grad(&self, c: &Case, wv: bool, sp: bool) -> Slope {
        let Some(h) = &self.hub else { return self.several::<true>(std::slice::from_ref(c), wv, sp).pop().unwrap(); };
        match h.submit(Ask::Grad(*c, wv, sp), |q| self.passes(q)) { Ans::Grad(o) => *o, _ => unreachable!() }
    }
    /// States in turn on each small portion of the tables: the portion is read from memory once, the others take it from the core cache.
    pub fn several<const G: bool>(&self, cs: &[Case], wv: bool, sp: bool) -> Vec<Slope> {
        assert!(LR); let next = AtomicUsize::new(0); let out = || Out { t: vec![[[0.; NW]; 2]; self.waves.len()], s: [[[0.; NW]; 11]; 2], sc: [[[0.; NW]; 11]; 2], x: [[0.; NW]; 4], eps: 0., near: None, ok: true }; let zero = || -> Vec<Slope> { cs.iter().map(|_| Slope { o: out(), d: out(), r: vec![[0.; 2]; self.waves.len()] }).collect() };
        let parts: Vec<Vec<Slope>> = std::thread::scope(|sc| { let h: Vec<_> = (0..self.threads).map(|_| sc.spawn(|| { let mut o = zero(); loop {
            let j = next.fetch_add(1, Ordering::Relaxed); if j >= self.jobs.len() { return o; }
            match self.jobs[j] {
                Job::W(p, k, a, b) => if wv { let w = &self.waves[p]; let at = if k == 1 { w.n[0] } else { 0 }; for i in (a..b).step_by(4) { for (c, q) in cs.iter().zip(&mut o) { q.o.ok &= waves4::<G>(w, at + i, (b - i).min(4), c, &mut q.o.t[p][k], &mut q.d.t[p][k], &mut q.r[p][k]); } } },
                Job::S(q, g, a, b) => if sp { let s = &self.sph[q]; let g = &s.g[g]; let l = sst(g.m); let mut v = vec![[([0.; NW], [0.; NW]); 2]; cs.len()]; for i in (a..b).step_by(8) { let d = &self.sd[g.at + i * l..g.at + (i + 8).min(b) * l]; for ((c, o), [x, y]) in cs.iter().zip(&mut o).zip(&mut v) { o.o.ok &= sphere1::<G>(g.m, d, self.pool(q), c, x, y); } }
                    for (q, [x, y]) in o.iter_mut().zip(&v) { for (o, x) in [(&mut q.o, x), (&mut q.d, y)] { for l in 0..NW { add2(&mut o.s[s.k][s.i][l], &mut o.sc[s.k][s.i][l], x.0[l], x.1[l]); } } } },
            } } })).collect(); h.into_iter().map(|x| x.join().unwrap()).collect() });
        let mut o = zero(); if let Some(f) = self.fast.as_ref().filter(|_| wv) { for (q, c) in o.iter_mut().zip(cs) { let Slope { o, d, r } = q; let ok = f.fill(self.inset(), c, o, G.then_some((d, r)), self.threads); o.ok &= ok; } } for part in &parts { for (a, b) in o.iter_mut().zip(part) { for (a, b) in a.r.iter_mut().zip(&b.r) { for i in 0..2 { a[i] += b[i]; } } for (a, b) in [(&mut a.o, &b.o), (&mut a.d, &b.d)] { a.ok &= b.ok; for (x, y) in a.t.iter_mut().zip(&b.t) { for j in 0..2 { axpy(1., &y[j], &mut x[j]); } } for j in 0..2 { for k in 0..11 { for l in 0..NW { add2(&mut a.s[j][k][l], &mut a.sc[j][k][l], b.s[j][k][l], b.sc[j][k][l]); } } } } } }
        for (q, c) in o.iter_mut().zip(cs) { let a = &mut q.o; for (x, w) in a.t.iter_mut().zip(&self.waves) { for j in 0..2 { x[j][0] += w.v[j]; } } for s in &self.sph { add2(&mut a.s[s.k][s.i][0], &mut a.sc[s.k][s.i][0], s.v, 0.); }
            if let Some(p) = &self.par { a.x[0] = p.mf(c); a.x[1][0] = p.m0[0]; a.x[2][0] = p.m0[1]; if G { q.d.x[0] = p.dmf(c); } } if let Some(f) = self.full.as_ref().filter(|_| sp) { let (v, g, ok) = f.eval(&c.a[1..]); q.o.x[0] = v[0]; q.o.x[3] = v[1]; q.o.ok &= ok; if G { q.d.x[0] = g[0]; q.d.x[3] = g[1]; } } let v = self.eps(c); q.o.eps = v; q.d.eps = v; q.o.near = self.near(c, v); q.d.near = q.o.near.map(|n| crate::logs::Near { k: 0., ..n }); q.o.ok &= self.inside(v); } o
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn together_same() {                                         // spheres: three states per pass, one by one and through a collector from three threads give the same
        if !LR { return; } let mut r = rng(17); let mut sd = vec![]; let u = |x: usize| f64::from_bits(x as u64); for (k, i, m, n) in [(0, 3, 10, 37), (1, 5, 3, 130)] { let (f, y, d) = balls(&mut r, m, n); sd.extend([u(k), u(i), u(1), 0.25, u(5), u(6)]); sd.extend(f); sd.extend(y); sd.extend([u(m), u(n)]); sd.extend(d); }
        let mut e = Engine::new(vec![], sd, 3); let cs: Vec<Case> = (0..3).map(|_| { let mut c = Case { a: std::array::from_fn(|_| 0.1 * r()), y: [0.; NY] }; c.a[0] = 1.; c.a[1] = 1.; c.y.copy_from_slice(&c.a[2..]); c }).collect();
        let v = |q: &Slope| -> Vec<f64> { [&q.o, &q.d].iter().flat_map(|o| (0..2).flat_map(move |j| (0..11).flat_map(move |k| (0..NW).map(move |l| o.s[j][k][l] + o.sc[j][k][l])))).collect() }; let near = |a: &[f64], b: &[f64]| { let m = a.iter().fold(0f64, |m, x| m.max(x.abs())); assert!(m > 0. && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-13 * m)); };
        let all: Vec<Vec<f64>> = e.several::<true>(&cs, true, true).iter().map(v).collect(); for (c, a) in cs.iter().zip(&all) { near(a, &v(&e.grad(c, true, true))); } assert!(all[0] != all[1]);
        e.hub = Some(crate::many::Hub::new(std::time::Duration::from_secs(5))); let h = e.hub.as_ref().unwrap(); let mem: Vec<_> = cs.iter().map(|_| h.join()).collect(); std::thread::scope(|s| for ((c, a), m) in cs.iter().zip(&all).zip(mem) { let e = &e; s.spawn(move || { let _m = m; near(a, &v(&e.grad(c, true, true))); }); }); assert_eq!(h.runs(), 1);
    }
    /// Random common rows (5 functions, 6 regulators) and n blocks m x m with them; the diagonal at u is large, in part of the rows negative.
    fn balls(r: &mut dyn FnMut() -> f64, m: usize, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>) { let u = |x: usize| f64::from_bits(x as u64); let f = (0..5 * NB).map(|_| r()).collect(); let y = (0..6 * YL).map(|_| r()).collect(); let mut d = vec![]; for q in 0..n { let at = d.len(); d.extend((0..1 + 16 * m * m).map(|_| r())); for i in 0..m { d[at + 1 + i] += if (i + q) % 3 == 0 { -8. } else { 8. }; } d.extend((0..11).map(|i| u((q + i) % 5))); d.extend((0..m).map(|i| u((q + 5 * i) % 12))); } assert_eq!(d.len(), n * sst(m)); (f, y, d) }
    #[test]
    #[should_panic(expected = "organized differently")]
    fn other_rows_refused() { let u = |x: usize| f64::from_bits(x as u64); Var::of(&[1., u(3), 2.], &[1., u(4), 2.]); }
    #[test]
    fn rescale_returns() {                                       // after a walk in r and the return the table is the same up to round-off, in the middle - a linear mixture
        if !LR { return; } let mut r = rng(23); let (f, y, d) = balls(&mut r, 4, 40); let u = |x: usize| f64::from_bits(x as u64); let head = [&[u(0), u(2), u(1), 0.1, u(5), u(6)][..], &f, &y, &[u(4), u(40)]].concat(); let l = sst(4); let mut e = d.clone(); for x in e.chunks_mut(l) { for v in &mut x[1..1 + 4 * 16] { *v += 0.3 * r(); } }
        let base = Engine::new(vec![], [head.clone(), d].concat(), 3); let mut g = Engine::new(vec![], [head, e].concat(), 3); let was = g.sd.clone(); let near = |a: &[f64], b: &[f64], tol: f64| assert!(a.iter().zip(b).all(|(a, b)| a.to_bits() == b.to_bits() || (a - b).abs() < tol));
        g.rescale(&base, 0.5); let mid: Vec<f64> = was.iter().zip(&base.sd).map(|(a, b)| if a.to_bits() == b.to_bits() { *a } else { 0.5 * (a + b) }).collect(); near(&g.sd, &mid, 1e-13); for k in 0..100 { g.rescale(&base, if k % 2 == 0 { 1.9 } else { 1. / 1.9 }); } g.rescale(&base, 2.); near(&g.sd, &was, 1e-12); assert!(was != base.sd);
    }
    fn rng(s: u64) -> impl FnMut() -> f64 { let mut s = s; move || { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5 } }
    fn pdiag(r: &mut dyn FnMut() -> f64, a: &mut [f64]) { let mut u = 0; for i in 0..10 { for j in i..10 { a[u] = r() + if i == j { if i % 4 == 0 { -7. } else { 7. } } else { 0. }; u += 1; } } }
    #[test]
    fn adjoint_is_derivative() {                                 // db = <Ab, dA> against the central difference of the factors; the matrices are indefinite, in one lane a small pivot
        let mut r = rng(5); let mut a = [[0f64; LA]; 4]; let mut yb = [[0f64; PY]; 4]; let mut da = [[0f64; LA]; 4]; for n in 0..4 { for i in 0..3 { pdiag(&mut r, &mut a[n][55 * i..55 * i + 55]); } for v in &mut a[n][165..] { *v = r(); } for v in &mut yb[n][..LY] { *v = r(); } for v in &mut da[n] { *v = r(); } } a[2][0] = 1e-6; a[2][1] = 5.;
        let f = |e: f64| -> [f64; 4] { let b: [[f64; LA]; 4] = std::array::from_fn(|n| std::array::from_fn(|i| a[n][i] + e * da[n][i])); let mut g = [[0f64; PY]; 4]; assert_eq!(unsafe { weights(std::array::from_fn(|n| &b[n]), &mut g) }, [true; 4]); std::array::from_fn(|n| dot(&g[n], &yb[n])) };
        let mut g = [[0f64; PY]; 4]; unsafe { weights(std::array::from_fn(|n| &a[n]), &mut g) }; let mut ab = [[0f64; LA]; 4]; unsafe { adjoint(&a, &yb, &g, &mut ab) }; let (p, m) = (f(1e-5), f(-1e-5));
        for n in 0..4 { let (x, y) = (dot(&ab[n], &da[n]), (p[n] - m[n]) / 2e-5); assert!((x - y).abs() < 1e-7 * (1. + y.abs()), "{n}: {x} {y}"); }
    }
    #[test]
    fn sphere_same_and_derivative() {                            // the same traces as the former kernel on four states, and derivatives against differences; part of the blocks with a small pivot
        if !LR { return; } let mut r = rng(11); for m in [1usize, 2, 5, 10] { let (f, y, mut d) = balls(&mut r, m, 7); let pl = Pool { f: &f, y: &y }; if m > 1 { let l = sst(m); for q in 0..16 { d[3 * l + 1 + q * m * m] = 0.; } }
            let mut c = Case { a: std::array::from_fn(|_| 0.1 * r()), y: [0.; NY] }; c.a[0] = 1.; c.a[1] = 1.; let fix = |c: &mut Case| c.y.copy_from_slice(&c.a[2..]); fix(&mut c);
            let old = |c: Case| { let (mut a, mut b) = ([[0f64; NW]; GR], [[0f64; NW]; GR]); assert!(sphere(m, &d, pl, &[c; 4], &mut a, &mut b)[0]); std::array::from_fn::<f64, NW, _>(|i| a[0][i] + b[0][i]) };
            let (mut a, mut g) = (([0.; NW], [0.; NW]), ([0.; NW], [0.; NW])); assert!(sphere1::<true>(m, &d, pl, &c, &mut a, &mut g)); let o = old(c); let top = o.iter().fold(1f64, |a, b| a.max(b.abs())); for i in 0..NW { assert!((a.0[i] + a.1[i] - o[i]).abs() < 1e-11 * top, "{m} {i}"); }
            for i in 0..NW { let f = |e: f64| { let mut c = c; c.a[1 + i] += e; fix(&mut c); old(c)[0] }; let y = (f(1e-5) - f(-1e-5)) / 2e-5; assert!((g.0[i] + g.1[i] - y).abs() < 1e-5 * (top + y.abs()), "{m} {i}: {} {y}", g.0[i]); } }
    }
    #[test]
    fn tables_transposed() {                                     // <ctr(c), b> = <c, ctr_t(b)>, dts and ctr_y likewise; block ranks are different, there is an insertion
        let mut r = rng(3); let mut x = vec![0f64; 1 + NC * LA + 2 * NY * LY]; for v in &mut x { *v = r(); } for j in 1..NB { for q in 0..55 { x[1 + (3 + j) * LA + q] = x[1 + 3 * LA + q] * j as f64; } } let mut v = vec![0f64; (1 + 2 * NB) * LA]; for q in v.chunks_mut(LA) { for e in &mut q[165..] { *e = r(); } }
        let (t, rk, _) = pack_lr(&x, Some(&v)); assert_eq!(rk[0], 1); let c = Case { a: std::array::from_fn(|i| if i == 0 { 0. } else { r() }), y: std::array::from_fn(|_| r()) }; let b: [f64; LA] = std::array::from_fn(|_| r()); let q: [f64; PY] = std::array::from_fn(|i| if i < LY { r() } else { 0. });
        let mut a = [0f64; LA]; let at = ctr(&t, &rk, Some(0.7), &c, &mut a); let mut g = [0f64; NW]; let mut dr = 0.; ctr_t(&t, &rk, Some(0.7), &b, &mut g, Some((&c, &mut dr))); let (p, s) = (dot(&a, &b), dot(&g, &c.a[1..])); assert!((p - s).abs() < 1e-9, "{p} {s}"); let mut a1 = [0f64; LA]; ctr(&t, &rk, Some(1.7), &c, &mut a1); assert!((dot(&a1, &b) - p - dr).abs() < 1e-9);
        let e: f64 = (0..LA).map(|i| b[i] * ((1..NC).map(|m| c.a[m] * x[1 + m * LA + i]).sum::<f64>() + 0.7 * (0..1 + 2 * NB).map(|m| c.a[2 + m] * v[m * LA + i]).sum::<f64>())).sum(); assert!((p - e).abs() < 1e-9, "{p} {e}");
        let mut z = [[0f64; NY]; 2]; dts(&t, &rk, at, &q, &mut z); let mut o = [0f64; PY]; ctr_y(&t, &rk, at, &c.y, &mut o); assert!((dot(&z[0], &c.y) - dot(&o, &q)).abs() < 1e-9); for k in 0..2 { for j in 0..NY { let e = dot(&x[1 + NC * LA + (k * NY + j) * LY..1 + NC * LA + (k * NY + j + 1) * LY], &q[..LY]); assert!((z[k][j] - e).abs() < 1e-9); } }
    }
}
