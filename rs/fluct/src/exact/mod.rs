//! Numerical exact metric form for checking vertices: series (1 + s H)^(1/s), inverse, square root, determinant, mixed derivatives. Does not depend on Geo or on the formulas of geom, matter, avatar.
pub type M = [f64; 16];
pub const I: M = [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1.];
pub fn mul(a: &M, b: &M) -> M { std::array::from_fn(|n| (0..4).map(|k| a[4 * (n / 4) + k] * b[4 * k + n % 4]).sum()) }
pub fn add(a: &M, k: f64, b: &M) -> M { std::array::from_fn(|n| a[n] + k * b[n]) }
pub fn tr(a: &M) -> f64 { a[0] + a[5] + a[10] + a[15] }
pub fn metric(s: f64, h: &M) -> M { let mut o = I; let mut p = I; let mut c = 1.; for k in 1..14 { p = mul(&p, h); c *= (1. - (k - 1) as f64 * s) / k as f64; o = add(&o, c, &p); } o }
/// (inverse, determinant)
pub fn inv(a: &M) -> (M, f64) { let mut m: Vec<Vec<f64>> = (0..4).map(|i| (0..8).map(|j| if j < 4 { a[4 * i + j] } else { (j - 4 == i) as u8 as f64 }).collect()).collect(); let mut d = 1.; for i in 0..4 { let p = (i..4).max_by(|&x, &y| m[x][i].abs().total_cmp(&m[y][i].abs())).unwrap(); if p != i { m.swap(p, i); d = -d; } let v = m[i][i]; d *= v; for x in &mut m[i] { *x /= v; } let r = m[i].clone(); for j in 0..4 { if j != i { let f = m[j][i]; for (x, y) in m[j].iter_mut().zip(&r) { *x -= f * y; } } } } (std::array::from_fn(|n| m[n / 4][4 + n % 4]), d) }
/// square root (Denman - Beavers)
pub fn root(a: &M) -> M { let (mut y, mut z) = (*a, I); for _ in 0..12 { let (yi, zi) = (inv(&y).0, inv(&z).0); let (y2, z2) = (add(&y, 1., &zi).map(|x| 0.5 * x), add(&z, 1., &yi).map(|x| 0.5 * x)); y = y2; z = z2; } y }
/// sqrt g g^-1, sqrt g, g^-1, sqrt g e^-1
pub fn kin(s: f64, h: &M) -> (M, f64, M, M) { let g = metric(s, h); let (i, d) = inv(&g); let r = d.sqrt(); (i.map(|x| x * r), r, i, root(&i).map(|x| x * r)) }
pub fn rnd(seed: &mut u64) -> f64 { *seed ^= *seed << 13; *seed ^= *seed >> 7; *seed ^= *seed << 17; (*seed >> 11) as f64 / (1u64 << 53) as f64 * 2. - 1. }
pub fn sym(seed: &mut u64) -> M { let mut m = [0.; 16]; for i in 0..4 { for j in 0..=i { let x = rnd(seed); m[4 * i + j] = x; m[4 * j + i] = x; } } let t = tr(&m) / 4.; for i in 0..4 { m[5 * i] -= t; } m }
/// Mixed derivative of first order in each of n parameters at zero, vector function; Richardson.
pub fn mixed(n: usize, h: f64, f: &dyn Fn(&[f64]) -> Vec<f64>) -> Vec<f64> { let one = |h: f64| -> Vec<f64> { let mut o: Vec<f64> = vec![]; for b in 0..1usize << n { let x: Vec<f64> = (0..n).map(|i| if b >> i & 1 == 1 { h } else { -h }).collect(); let sg = if (n - b.count_ones() as usize) % 2 == 0 { 1. } else { -1. }; let v = f(&x); if o.is_empty() { o = vec![0.; v.len()]; } for (o, v) in o.iter_mut().zip(v) { *o += sg * v / (2. * h).powi(n as i32); } } o }; let (a, b, c) = (one(h), one(2. * h), one(4. * h)); (0..a.len()).map(|i| { let (p, q) = ((4. * a[i] - b[i]) / 3., (4. * b[i] - c[i]) / 3.); (16. * p - q) / 15. }).collect() }
