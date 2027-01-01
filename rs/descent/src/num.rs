//! Dense algebra of small matrices and interpolation. The contractions are written through mul_add and lanes of 4 numbers: without this the compiler may not vectorize the sums.
pub const PI: f64 = std::f64::consts::PI;

/// 10 x 10, rows padded to 12 numbers (three AVX registers).
#[repr(C, align(32))]
#[derive(Clone, Copy)]
pub struct M10(pub [[f64; 12]; 10]);
impl M10 {
    pub const ZERO: M10 = M10([[0.; 12]; 10]);
    /// Inversion by the Gauss - Jordan method with pivoting (the matrix is symmetric but indefinite). None if singular.
    #[inline(always)]
    pub fn inv(&self) -> Option<M10> {
        let mut a = *self;
        let mut perm = [0usize; 10];
        for k in 0..10 {
            let (mut p, mut m) = (k, a.0[k][k].abs());
            for i in k + 1..10 { let x = a.0[i][k].abs(); if x > m { p = i; m = x; } }
            if !(m > 0.) || !m.is_finite() { return None; }
            perm[k] = p;
            a.0.swap(k, p);
            let d = 1. / a.0[k][k];
            a.0[k][k] = 1.;
            let mut rk = a.0[k];
            for j in 0..12 { rk[j] *= d; }
            a.0[k] = rk;
            for i in 0..10 {
                if i == k { continue; }
                let f = -a.0[i][k];
                a.0[i][k] = 0.;
                let ri = &mut a.0[i];
                for j in 0..12 { ri[j] = f.mul_add(rk[j], ri[j]); }
            }
        }
        for k in (0..10).rev() { let p = perm[k]; if p != k { for r in a.0.iter_mut() { r.swap(k, p); } } }
        Some(a)
    }
}

#[inline(always)]
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len();
    assert!(b.len() >= n);
    let mut s = [[0f64; 4]; 3];
    let mut i = 0;
    while i + 12 <= n {
        for l in 0..3 { for j in 0..4 { s[l][j] = a[i + 4 * l + j].mul_add(b[i + 4 * l + j], s[l][j]); } }
        i += 12;
    }
    let mut r = 0.;
    while i < n { r = a[i].mul_add(b[i], r); i += 1; }
    for j in 0..4 { r += s[0][j] + s[1][j] + s[2][j]; }
    r
}

/// Complex hermitian m x m, packed: diagonal, Re of the upper triangle, Im of the upper triangle. Returns Re of the diagonal of the inverse.
#[inline(always)]
pub fn herm_inv_diag<const M: usize>(p: &[f64], out: &mut [f64; 10]) -> bool {
    let mut re = [[0f64; M]; M];
    let mut im = [[0f64; M]; M];
    let nt = M * (M - 1) / 2;
    let mut u = 0;
    for i in 0..M {
        re[i][i] = p[i];
        for j in i + 1..M { let (x, y) = (p[M + u], p[M + nt + u]); re[i][j] = x; re[j][i] = x; im[i][j] = y; im[j][i] = -y; u += 1; }
    }
    let mut perm = [0usize; M];
    for k in 0..M {
        let (mut q, mut m) = (k, 0.);
        for i in k..M { let x = re[i][k] * re[i][k] + im[i][k] * im[i][k]; if x > m { q = i; m = x; } }
        if !(m > 0.) || !m.is_finite() { return false; }
        perm[k] = q; re.swap(k, q); im.swap(k, q);
        let (dr, di) = (re[k][k] / m, -im[k][k] / m);
        re[k][k] = 1.; im[k][k] = 0.;
        for j in 0..M { let (x, y) = (re[k][j], im[k][j]); re[k][j] = x * dr - y * di; im[k][j] = x * di + y * dr; }
        let (rr, ri) = (re[k], im[k]);
        for i in 0..M {
            if i == k { continue; }
            let (fr, fi) = (re[i][k], im[i][k]);
            re[i][k] = 0.; im[i][k] = 0.;
            for j in 0..M { re[i][j] -= fr * rr[j] - fi * ri[j]; im[i][j] -= fr * ri[j] + fi * rr[j]; }
        }
    }
    for k in (0..M).rev() { let q = perm[k]; if q != k { for i in 0..M { re[i].swap(k, q); } } }
    for i in 0..M { out[i] = re[i][i]; }
    true
}

/// Monotone cubic interpolation, the same algorithm as scipy.interpolate.PchipInterpolator (with continuation of the edge cubics).
pub struct Pchip<'a> { x: &'a [f64], y: &'a [f64], d: Vec<f64> }
impl<'a> Pchip<'a> {
    pub fn new(x: &'a [f64], y: &'a [f64]) -> Self {
        let n = x.len();
        let h = |i: usize| x[i + 1] - x[i];
        let m = |i: usize| (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
        let sg = |v: f64| if v > 0. { 1 } else if v < 0. { -1 } else { 0 };
        let edge = |h0: f64, h1: f64, m0: f64, m1: f64| {
            let d = ((2. * h0 + h1) * m0 - h0 * m1) / (h0 + h1);
            if sg(d) != sg(m0) { 0. } else if sg(m0) != sg(m1) && d.abs() > 3. * m0.abs() { 3. * m0 } else { d }
        };
        let mut d = vec![0.; n];
        for k in 1..n - 1 {
            let (m0, m1) = (m(k - 1), m(k));
            if sg(m0) != sg(m1) || m0 == 0. || m1 == 0. { continue; }
            let (w1, w2) = (2. * h(k) + h(k - 1), h(k) + 2. * h(k - 1));
            d[k] = (w1 + w2) / (w1 / m0 + w2 / m1);
        }
        d[0] = edge(h(0), h(1), m(0), m(1));
        d[n - 1] = edge(h(n - 2), h(n - 3), m(n - 2), m(n - 3));
        Pchip { x, y, d }
    }
    /// The same cubic interpolation with slopes of parabolas through three nodes: linear in y, without a limiter and therefore without kinks.
    pub fn smooth(x: &'a [f64], y: &'a [f64]) -> Self {
        let n = x.len(); let h = |i: usize| x[i + 1] - x[i]; let m = |i: usize| (y[i + 1] - y[i]) / h(i);
        let d = (0..n).map(|k| if k == 0 { ((2. * h(0) + h(1)) * m(0) - h(0) * m(1)) / (h(0) + h(1)) } else if k == n - 1 { ((2. * h(n - 2) + h(n - 3)) * m(n - 2) - h(n - 2) * m(n - 3)) / (h(n - 2) + h(n - 3)) } else { (h(k) * m(k - 1) + h(k - 1) * m(k)) / (h(k) + h(k - 1)) }).collect();
        Pchip { x, y, d }
    }
    /// Cubic spline with a continuous second derivative, not-a-knot at the edges: exact on cubics, error ~ h^4.
    pub fn spline(x: &'a [f64], y: &'a [f64]) -> Self {
        let n = x.len(); let h = |i: usize| x[i + 1] - x[i]; let m = |i: usize| (y[i + 1] - y[i]) / h(i); let end = |h0: f64, h1: f64, m0: f64, m1: f64| ((h0 + 2. * (h0 + h1)) * h1 * m0 + h0 * h0 * m1) / (h0 + h1);
        let row = |k: usize| if k == 0 { [0., h(1), h(0) + h(1), end(h(0), h(1), m(0), m(1))] } else if k == n - 1 { [h(n - 2) + h(n - 3), h(n - 3), 0., end(h(n - 2), h(n - 3), m(n - 2), m(n - 3))] } else { [h(k), 2. * (h(k - 1) + h(k)), h(k - 1), 3. * (h(k) * m(k - 1) + h(k - 1) * m(k))] };
        let (mut c, mut d) = (vec![0.; n], vec![0.; n]); for k in 0..n { let r = row(k); let (c0, d0) = if k > 0 { (c[k - 1], d[k - 1]) } else { (0., 0.) }; let q = r[1] - r[0] * c0; c[k] = r[2] / q; d[k] = (r[3] - r[0] * d0) / q; }
        for k in (0..n - 1).rev() { d[k] -= c[k] * d[k + 1]; } Pchip { x, y, d }
    }
    pub fn at(&self, z: f64) -> f64 {
        let n = self.x.len();
        let i = self.x.partition_point(|v| *v <= z).clamp(1, n - 1) - 1;
        let h = self.x[i + 1] - self.x[i];
        let s = z - self.x[i];
        let m = (self.y[i + 1] - self.y[i]) / h;
        let t = (self.d[i] + self.d[i + 1] - 2. * m) / h;
        self.y[i] + s * (self.d[i] + s * ((m - self.d[i]) / h - t + s * t / h))
    }
}

/// Solution of a dense system n x n (by rows) with pivoting.
pub fn solve(a: &mut [Vec<f64>], b: &mut [f64]) {
    let n = b.len();
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap();
        a.swap(k, p); b.swap(k, p);
        for i in k + 1..n { let f = a[i][k] / a[k][k]; if f != 0. { for j in k..n { a[i][j] -= f * a[k][j]; } b[i] -= f * b[k]; } }
    }
    for k in (0..n).rev() { for j in k + 1..n { b[k] -= a[k][j] * b[j]; } b[k] /= a[k][k]; }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rnd(s: &mut u64) -> f64 { *s ^= *s << 13; *s ^= *s >> 7; *s ^= *s << 17; (*s >> 11) as f64 / (1u64 << 53) as f64 * 2. - 1. }
    #[test]
    fn inverse_indefinite() {
        let mut s = 88172645463325252;
        for _ in 0..200 {
            let mut a = M10::ZERO;
            for i in 0..10 { for j in 0..=i { let x = rnd(&mut s); a.0[i][j] = x; a.0[j][i] = x; } a.0[i][i] *= 0.; }   // zero diagonal: cannot be inverted without pivoting
            let x = a.inv().unwrap();
            for i in 0..10 { for j in 0..10 { let e: f64 = (0..10).map(|k| a.0[i][k] * x.0[k][j]).sum(); assert!((e - (i == j) as u8 as f64).abs() < 1e-8); } }
        }
    }
    #[test]
    fn hermitian_diag() {                                        // [[2, i], [-i, 3]]: inverse diag = 3/5, 2/5
        let mut o = [0.; 10];
        assert!(herm_inv_diag::<2>(&[2., 3., 0., 1.], &mut o));
        assert!((o[0] - 0.6).abs() < 1e-15 && (o[1] - 0.4).abs() < 1e-15);
    }
    #[test]
    fn spline_exact() {                                          // a cubic exactly; on a smooth function the error drops 16 times at half the step
        let x = [0., 0.3, 1., 1.4, 3., 3.7]; let f = |z: f64| 2. - 3. * z + 0.7 * z * z - 0.4 * z * z * z; let y = x.map(f); let p = Pchip::spline(&x, &y); for z in [0., 0.1, 0.6, 1.2, 2.2, 3., 3.6] { assert!((p.at(z) - f(z)).abs() < 1e-12, "{z}"); }
        let e = |n: usize| { let x: Vec<f64> = (0..=n).map(|i| i as f64 * 3. / n as f64).collect(); let y: Vec<f64> = x.iter().map(|z| z.sin()).collect(); let p = Pchip::spline(&x, &y); (0..300).map(|i| i as f64 * 0.01).map(|z| (p.at(z) - z.sin()).abs()).fold(0., f64::max) }; let r = e(20) / e(40); assert!(r > 13. && r < 40., "{r}");
    }
    #[test]
    fn smooth_exact() {                                          // a parabola is reproduced exactly, a straight line too; the sum of the data gives the sum of the curves
        let x = [0., 0.3, 1., 1.4, 3.]; let f = |z: f64| 2. - 3. * z + 0.7 * z * z; let y = x.map(f); let y2 = [1., -2., 5., 0., 3.]; let s: Vec<f64> = y.iter().zip(&y2).map(|(a, b)| a + b).collect(); let (p, q, r) = (Pchip::smooth(&x, &y), Pchip::smooth(&x, &y2), Pchip::smooth(&x, &s));
        for z in [0., 0.1, 0.6, 1.2, 2.2, 3.] { assert!((p.at(z) - f(z)).abs() < 1e-12); assert!((p.at(z) + q.at(z) - r.at(z)).abs() < 1e-12); }
    }
    #[test]
    fn pchip_scipy() {                                           // reference: PchipInterpolator([0,1,3,4,7],[0,2,3,3,-1])([-.5,.5,2,3.5,5,8])
        let (x, y) = ([0., 1., 3., 4., 7.], [0., 2., 3., 3., -1.]);
        let p = Pchip::new(&x, &y);
        let r = REF;
        for (z, e) in [-0.5, 0.5, 2., 3.5, 5., 8.].iter().zip(r) { assert!((p.at(*z) - e).abs() < 1e-12, "{} {}", p.at(*z), e); }
    }
    const REF: [f64; 6] = include!("pchip_ref.in");
}
