//! System of quadratic equations a_i + b_ij x_j + c_ijk x_j x_k = 0: the root continued from zero source, and the fold of the branch.
/// c is stored symmetric in j, k.
#[derive(Clone)]
pub struct Quad { pub n: usize, pub a: Vec<f64>, pub b: Vec<Vec<f64>>, pub c: Vec<Vec<Vec<f64>>> }
impl Quad {
    pub fn new(n: usize) -> Quad { Quad { n, a: vec![0.; n], b: vec![vec![0.; n]; n], c: vec![vec![vec![0.; n]; n]; n] } }
    pub fn add(&mut self, i: usize, j: usize, k: usize, v: f64) { self.c[i][j][k] += 0.5 * v; self.c[i][k][j] += 0.5 * v; }
    /// Part of the system on the couplings ix, the others are zero.
    pub fn sub(&self, ix: &[usize]) -> Quad { let mut q = Quad::new(ix.len()); for (i, &x) in ix.iter().enumerate() { q.a[i] = self.a[x]; for (j, &y) in ix.iter().enumerate() { q.b[i][j] = self.b[x][y]; for (k, &z) in ix.iter().enumerate() { q.c[i][j][k] = self.c[x][y][z]; } } } q }
    /// Part on the couplings ix, the others are held fixed at the values x.
    pub fn fixed(&self, ix: &[usize], x: &[f64]) -> Quad { let y: Vec<f64> = (0..self.n).map(|i| if ix.contains(&i) { 0. } else { x[i] }).collect(); let (f, m) = self.at(&y, 1.); let mut q = self.sub(ix); for (i, &u) in ix.iter().enumerate() { q.a[i] = f[u]; for (j, &v) in ix.iter().enumerate() { q.b[i][j] = m[u][v]; } } q }
    /// Value at source t a and the matrix of derivatives.
    pub fn at(&self, x: &[f64], t: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
        let n = self.n; let mut f = vec![0.; n]; let mut m = self.b.clone();
        for i in 0..n { f[i] = t * self.a[i]; for j in 0..n { let s: f64 = (0..n).map(|k| self.c[i][j][k] * x[k]).sum(); f[i] += (self.b[i][j] + s) * x[j]; m[i][j] += 2. * s; } } (f, m)
    }
    /// Branch from x = 0, t = 0 with arc-length steps; returns (t, x) at t = 1, if reached, and the largest t before the first fold.
    pub fn branch(&self) -> (Option<Vec<f64>>, f64, Vec<f64>) {
        let n = self.n; let sc: Vec<f64> = { let (_, m) = self.at(&vec![0.; n], 0.); let v = solve(m, &self.a).expect("singular linear part"); v.iter().map(|x| x.abs().max(1e-6)).collect() }; // the scale is the linear response
        let mut x = vec![0.; n + 1]; let mut dir = vec![0.; n + 1]; dir[n] = 1.; let mut h = 0.02; let full = |x: &[f64]| -> (Vec<f64>, Vec<Vec<f64>>) { let y: Vec<f64> = (0..n).map(|i| x[i] * sc[i]).collect(); let (f, mut m) = self.at(&y, x[n]); for i in 0..n { for j in 0..n { m[i][j] *= sc[j]; } m[i].push(self.a[i]); } (f, m) };
        for _ in 0..200000 {
            let (_, mut m) = full(&x); m.push(dir.clone()); let mut e = vec![0.; n + 1]; e[n] = 1.; let Some(t) = solve(m, &e) else { h *= 0.5; continue }; let l = t.iter().map(|x| x * x).sum::<f64>().sqrt(); let t: Vec<f64> = t.iter().map(|x| x / l).collect();
            if t[n] <= 0. { return (None, x[n], (0..n).map(|i| x[i] * sc[i]).collect()); } // fold passed
            let step = |h: f64| -> Option<Vec<f64>> { let mut y: Vec<f64> = x.iter().zip(&t).map(|(x, t)| x + h * t).collect(); let mut last = f64::INFINITY; for _ in 0..8 { let (f, mut m) = full(&y); m.push(t.clone()); let mut r = f; r.push(y.iter().zip(&x).zip(&t).map(|((y, x), t)| (y - x) * t).sum::<f64>() - h); let d = solve(m, &r)?; for (y, d) in y.iter_mut().zip(&d) { *y -= d; } last = d.iter().map(|x| x * x).sum::<f64>().sqrt(); if last < 1e-11 * (1. + y.iter().map(|x| x.abs()).sum::<f64>()) { return Some(y); } if last > 10. * h { return None; } } if last < 1e-8 { Some(y) } else { None } };
            match step(h) { None => { h *= 0.4; if h < 1e-10 { return (None, x[n], (0..n).map(|i| x[i] * sc[i]).collect()); } }
                Some(y) => { if y[n] >= 1. { let mut v: Vec<f64> = (0..n).map(|i| (x[i] + (y[i] - x[i]) * (1. - x[n]) / (y[n] - x[n])) * sc[i]).collect(); for _ in 0..50 { let (f, m) = self.at(&v, 1.); let d = solve(m, &f).unwrap(); for (v, d) in v.iter_mut().zip(d) { *v -= d; } } return (Some(v), 1., vec![]); }
                    if y[n] < x[n] && h > 1e-7 { h *= 0.3; continue; } x = y; dir = t; h = (h * 1.3).min(0.05); } }
        }
        (None, x[n], (0..n).map(|i| x[i] * sc[i]).collect())
    }
}
/// Solution with pivoting and row scaling.
pub fn solve(mut a: Vec<Vec<f64>>, b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len(); let mut b = b.to_vec();
    for (r, b) in a.iter_mut().zip(b.iter_mut()) { let s = r.iter().fold(0f64, |s, x| s.max(x.abs())); if s == 0. { return None; } r.iter_mut().for_each(|x| *x /= s); *b /= s; }
    for k in 0..n { let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?; if a[p][k].abs() < 1e-300 { return None; } a.swap(p, k); b.swap(p, k); for i in k + 1..n { let f = a[i][k] / a[k][k]; if f != 0. { for j in k..n { a[i][j] -= f * a[k][j]; } b[i] -= f * b[k]; } } }
    for k in (0..n).rev() { for j in k + 1..n { b[k] -= a[k][j] * b[j]; } b[k] /= a[k][k]; } if b.iter().all(|x| x.is_finite()) { Some(b) } else { None }
}

pub(crate) type C = (f64, f64);
pub(crate) fn cm(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
pub(crate) fn ca(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
pub(crate) fn cs(a: C, b: C) -> C { (a.0 - b.0, a.1 - b.1) }
pub(crate) fn cd(a: C, b: C) -> C { let d = b.0 * b.0 + b.1 * b.1; ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d) }
fn n2(a: C) -> f64 { a.0 * a.0 + a.1 * a.1 }
/// Complex linear system n x (n + 1), the right-hand side is the last column; a row: w real parts, then w imaginary ones. The answer is in the last column.
fn csolve(a: &mut [f64], n: usize, w: usize) -> bool {
    let l = 2 * w;
    for k in 0..n {
        let mut p = k; let mut best = -1.; for i in k..n { let v = a[i * l + k].powi(2) + a[i * l + w + k].powi(2); if v > best { best = v; p = i; } } if !(best >= 1e-280) { return false; }
        if p != k { let (x, y) = a.split_at_mut(p * l); x[k * l..(k + 1) * l].swap_with_slice(&mut y[..l]); }
        let (x, y) = a.split_at_mut((k + 1) * l); let (pr, pi) = x[k * l..].split_at(w); let (dr, di) = (pr[k] / best, -pi[k] / best); // 1/pivot; the row starts at a multiple of four, to the left are only numbers no longer needed
        let j0 = k & !3;
        for row in y[..(n - k - 1) * l].chunks_exact_mut(l) { let (rr, ri) = row.split_at_mut(w); let (fr, fi) = (rr[k] * dr - ri[k] * di, rr[k] * di + ri[k] * dr);
            for (((r, i), p), q) in rr[j0..].iter_mut().zip(&mut ri[j0..]).zip(&pr[j0..]).zip(&pi[j0..]) { *r -= fr * p - fi * q; *i -= fr * q + fi * p; } }
    }
    for k in (0..n).rev() { let (mut x, mut y) = (a[k * l + n], a[k * l + w + n]); for j in k + 1..n { let (c, d, u, v) = (a[k * l + j], a[k * l + w + j], a[j * l + n], a[j * l + w + n]); x -= c * u - d * v; y -= c * v + d * u; }
        let (c, d) = (a[k * l + k], a[k * l + w + k]); let e = c * c + d * d; a[k * l + n] = (x * c + y * d) / e; a[k * l + w + n] = (y * c - x * d) / e; } true
}
/// All finite roots: number of roots, of which real ones; lost - paths that did not reach the end, inf - those that went to infinity.
#[derive(Clone, Debug, Default)]
pub struct All { pub finite: usize, pub real: Vec<Vec<f64>>, pub inf: usize, pub lost: usize, /** paths that arrived at an already found root */ pub merged: usize }
impl Quad {
    /// Homotopy from u_j^2 = u_0^2 in homogeneous coordinates with a random chart: 2^n paths, th threads.
    pub fn all(&self, seed: u64, th: usize) -> All {
        let n = self.n; let m = n + 1; let w = (m + 4) & !3; let l = 2 * w; let mut s = seed.wrapping_mul(0x9E3779B97F4A7C15) | 1; let mut rnd = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 * 2. * std::f64::consts::PI };
        // scales: variable ~ linear part/quadratic, row - to unity
        let sc: Vec<f64> = (0..n).map(|i| { let q = self.c[i].iter().flatten().fold(0f64, |s, x| s.max(x.abs())); if q > 0. { 4. / q } else { 1. } }).collect();
        let mut f = vec![0.; n * m * m]; // symmetric forms in (u_0, u): f[i][j][k]
        for i in 0..n { let r = &mut f[i * m * m..(i + 1) * m * m]; r[0] = self.a[i]; for j in 0..n { let b = 0.5 * self.b[i][j] * sc[j]; r[j + 1] = b; r[(j + 1) * m] = b; for k in 0..n { r[(j + 1) * m + k + 1] = self.c[i][j][k] * sc[j] * sc[k]; } } let w = r.iter().fold(0f64, |s, x| s.max(x.abs())); r.iter_mut().for_each(|x| *x /= w); }
        let gam: Vec<C> = (0..n).map(|_| { let x: f64 = rnd(); (x.cos(), x.sin()) }).collect(); let card: Vec<C> = (0..m).map(|_| { let x: f64 = rnd(); (x.cos(), x.sin()) }).collect();
        let f = &{ let mut g = vec![0.; n * m * w]; for i in 0..n * m { g[i * w..i * w + m].copy_from_slice(&f[i * m..(i + 1) * m]); } g }; // rows are padded to a multiple of four
        // matrix of derivatives with right-hand side: rhs = true - derivative in t with a minus sign, otherwise the value. u: w real parts, then w imaginary ones
        let sys = |u: &[f64], t: f64, a: &mut [f64], rhs: bool| { let (ur, ui) = u.split_at(w); let o = 1. - t; let u0 = (ur[0], ui[0]);
            for (i, row) in a[..n * l].chunks_exact_mut(l).enumerate() { row.fill(0.); let (xr, xi) = row.split_at_mut(w);
                for (k, c) in f[i * m * w..(i + 1) * m * w].chunks_exact(w).enumerate() { let (p, q) = (ur[k], ui[k]); for ((x, y), c) in xr.iter_mut().zip(xi.iter_mut()).zip(c) { *x += c * p; *y += c * q; } } // the form is symmetric
                let mut v: C = (0., 0.); for j in 0..m { v.0 += xr[j] * ur[j] - xi[j] * ui[j]; v.1 += xr[j] * ui[j] + xi[j] * ur[j]; } for (x, y) in xr.iter_mut().zip(xi.iter_mut()) { *x *= 2. * t; *y *= 2. * t; }
                let y = (ur[i + 1], ui[i + 1]); let g = cm(gam[i], cs(cm(y, y), cm(u0, u0))); let (p, q) = (cm(gam[i], y), cm(gam[i], u0)); xr[i + 1] += 2. * o * p.0; xi[i + 1] += 2. * o * p.1; xr[0] -= 2. * o * q.0; xi[0] -= 2. * o * q.1;
                let r = if rhs { cs(g, v) } else { (t * v.0 + o * g.0, t * v.1 + o * g.1) }; xr[m] = r.0; xi[m] = r.1; }
            let row = &mut a[n * l..m * l]; row.fill(0.); let mut r: C = (-1., 0.); for j in 0..m { row[j] = card[j].0; row[w + j] = card[j].1; r = ca(r, cm(card[j], (ur[j], ui[j]))); } if !rhs { row[m] = r.0; row[w + m] = r.1; } };
        let size = |u: &[f64]| u.iter().map(|x| x * x).sum::<f64>().sqrt();
        let track = |ix: usize| -> Option<Vec<C>> {
            let mut u = vec![0.; l]; { let v: Vec<f64> = (0..m).map(|j| if j > 0 && ix >> (j - 1) & 1 == 1 { -1. } else { 1. }).collect(); let k = card.iter().zip(&v).fold((0., 0.), |s, (c, v)| ca(s, (c.0 * v, c.1 * v))); for j in 0..m { let x = cd((v[j], 0.), k); u[j] = x.0; u[w + j] = x.1; } }
            let mut a = vec![0.; m * l]; let (mut y, mut sum, mut x) = (vec![0.; l], vec![0.; l], vec![0.; l]); let (mut t, mut h) = (0f64, 0.02f64);
            for _ in 0..20000 {
                if t >= 1. { return Some((0..m).map(|j| (u[j], u[w + j])).collect()); } h = h.min(1. - t);
                let mut e0 = 1.; let ok = (|| { sum.fill(0.); x.copy_from_slice(&u); // Runge - Kutta, then Newton
                    for (c, d, e) in [(0., 1., 0.5), (0.5, 2., 0.5), (0.5, 2., 1.), (1., 1., 0.)] { sys(&x, t + c * h, &mut a, true); if !csolve(&mut a, m, w) { return false; } for j in 0..m { for (j, k) in [(j, a[j * l + m]), (w + j, a[j * l + w + m])] { sum[j] += d * k; x[j] = u[j] + e * h * k; } } }
                    for j in 0..l { y[j] = u[j] + h / 6. * sum[j]; } let sz = size(&y); let mut e = f64::INFINITY;
                    for it in 0..3 { sys(&y, t + h, &mut a, false); if !csolve(&mut a, m, w) { return false; } let mut d = 0.; for j in 0..m { let (p, q) = (a[j * l + m], a[j * l + w + m]); d += p * p + q * q; y[j] -= p; y[w + j] -= q; } e = d.sqrt() / sz; if it == 0 { e0 = e; if !(e <= 1e-4) { return false; } } if e < 1e-7 { break; } } // convergence is quadratic: after a correction of 1e-7 the error is at rounding level
                    e < 1e-7 })();
                if ok { std::mem::swap(&mut u, &mut y); t = if 1. - t - h < 1e-15 { 1. } else { t + h }; h = (h * (0.8 * (1e-4 / e0.max(1e-9)).powf(0.2)).min(2.5)).min(0.1); } else { h *= if e0.is_finite() { (0.8 * (1e-4 / e0).powf(0.2)).clamp(0.2, 0.7) } else { 0.2 }; /* step error ~ h^5 */ if h < 1e-13 { return if 1. - t < 1e-6 { Some((0..m).map(|j| (u[j], u[w + j])).collect()) } else { None }; } }
            } None
        };
        let parts: Vec<Vec<Option<Vec<C>>>> = std::thread::scope(|sp| { let hs: Vec<_> = (0..th).map(|k| { let track = &track; sp.spawn(move || (0..1usize << n).skip(k).step_by(th).map(track).collect::<Vec<_>>()) }).collect(); hs.into_iter().map(|h| h.join().unwrap()).collect() });
        let mut o = All::default(); let mut fin: Vec<Vec<C>> = vec![];
        for r in parts.into_iter().flatten() { match r { None => o.lost += 1, Some(u) => { let sz = u.iter().map(|x| n2(*x)).sum::<f64>().sqrt(); if n2(u[0]).sqrt() < 1e-7 * sz { o.inf += 1; continue; } let x: Vec<C> = (1..m).map(|i| cd(u[i], u[0])).collect(); if !fin.iter().any(|y| y.iter().zip(&x).map(|(a, b)| n2(cs(*a, *b))).sum::<f64>().sqrt() < 1e-7 * (1. + x.iter().map(|x| n2(*x)).sum::<f64>().sqrt())) { fin.push(x); } } } }
        o.finite = fin.len(); o.merged = (1usize << n) - o.finite - o.inf - o.lost; let big = |x: &[C]| 1. + x.iter().map(|x| n2(*x)).sum::<f64>().sqrt();
        for x in fin { if x.iter().map(|x| x.1.abs()).fold(0., f64::max) < 1e-6 * big(&x) { let mut v: Vec<f64> = (0..n).map(|i| x[i].0 * sc[i]).collect(); for _ in 0..20 { let (f, j) = self.at(&v, 1.); if let Some(d) = solve(j, &f) { for (v, d) in v.iter_mut().zip(d) { *v -= d; } } } if v.iter().all(|x| x.is_finite()) { o.real.push(v); } } }
        o
    }
    pub fn scaled(&self, t: f64) -> Quad { let mut q = self.clone(); q.a.iter_mut().for_each(|x| *x *= t); q }
}
