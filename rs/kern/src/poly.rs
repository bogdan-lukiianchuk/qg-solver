//! Raw wave kernels without files. Each number of a wave::rows row is a homogeneous polynomial in (q_x, |q_perp|, p) of degree 0...8 (vertices of a local action), so instead of tables of 1 GB per momentum, coefficients are enough, one set for all p.
//! The coefficients are taken by a fit to wave::rows on the faces of the cube max(|x|, |y|, |p|) = 1: the accuracy is the same at any ratio of q and p. For x = p the expansion is in x - p, otherwise small momenta are lost at large p.
use crate::{sub::V, wave::{self, GL, WAVES}};

/// Number of numbers in a row without the weight and the three momentum squares: these are computed directly.
pub const NC: usize = GL - 4;
const DEG: usize = 8;
const NM: usize = (DEG + 1) * (DEG + 2) / 2;
fn monos() -> [(usize, usize); NM] { let mut o = [(0, 0); NM]; let mut i = 0; for a in 0..=DEG { for b in 0..=DEG - a { o[i] = (a, b); i += 1; } } o }
/// Directions |q_perp| of the wave (unit).
pub fn dirs(wave: usize) -> Vec<[f64; 3]> { let f = (1. + 5f64.sqrt()) / 2.; let s = (1. + f * f).sqrt(); if wave == 0 { vec![[0., 1. / s, f / s], [f / s, 0., 1. / s], [1. / s, f / s, 0.]] } else { vec![[1., 0., 0.]] } }
/// One set: wave, direction, origin of x (0 or p). c[monomial][column], deg - column degrees.
struct Dir { c: Vec<[f64; NC]>, deg: Vec<u8> }
pub struct Kern { d: Vec<[Dir; 2]> }
/// Pseudoinverse of the design matrix (rows - monomials): orthogonalization with repetition.
fn pinv(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let (m, n) = (a.len(), a[0].len()); let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>(); let mut q: Vec<Vec<f64>> = vec![]; let mut r = vec![vec![0.; n]; n];
    for j in 0..n { let mut v: Vec<f64> = (0..m).map(|i| a[i][j]).collect(); for _ in 0..2 { for (k, q) in q.iter().enumerate() { let t = dot(q, &v); r[k][j] += t; for (v, q) in v.iter_mut().zip(q) { *v -= t * q; } } } let l = dot(&v, &v).sqrt(); assert!(l > 1e-9); r[j][j] = l; q.push(v.into_iter().map(|x| x / l).collect()); }
    let mut o = q; for i in (0..n).rev() { for k in i + 1..n { let (x, y) = o.split_at_mut(k); for (x, y) in x[i].iter_mut().zip(&y[0]) { *x -= r[i][k] * y; } } let l = r[i][i]; for x in &mut o[i] { *x /= l; } } o
}
impl Kern {
    pub fn new(threads: usize) -> Kern {
        let ch: Vec<f64> = (0..DEG + 1).map(|i| (std::f64::consts::PI * (i as f64 + 0.5) / (DEG + 1) as f64).cos()).collect(); let mut at: Vec<[f64; 3]> = vec![];      // (x, y, p): 81 points on each of three faces; the sign of the common multiplier for the powers is even or accounted for by the degree
        for a in &ch { for b in &ch { at.extend([[*a, *b, 1.], [1., *a, *b], [*a, 1., *b]]); } } at.push(at[0]); let mo = monos();
        // monomials of degree d at each point: there are thousands of columns, the powers are computed once
        let pw: Vec<Vec<[f64; NM]>> = (0..=DEG).map(|d| at.iter().map(|[x, y, p]| std::array::from_fn(|m| { let (a, b) = mo[m]; if a + b <= d { x.powi(a as i32) * y.powi(b as i32) * p.powi((d - a - b) as i32) } else { 0. } })).collect()).collect();
        let inv: Vec<Vec<Vec<f64>>> = (0..=DEG).map(|d| { let use_: Vec<usize> = (0..NM).filter(|m| mo[*m].0 + mo[*m].1 <= d).collect(); let a: Vec<Vec<f64>> = pw[d].iter().map(|r| use_.iter().map(|m| r[*m]).collect()).collect(); let q = pinv(&a); let mut o = vec![vec![]; NM]; for (m, v) in use_.into_iter().zip(q) { o[m] = v; } o }).collect();
        let jobs: Vec<(usize, [f64; 3], f64)> = (0..2).flat_map(|w| dirs(w).into_iter().flat_map(move |d| [0., 1.].map(|s| (w, d, s)))).collect(); let next = std::sync::atomic::AtomicUsize::new(0); let cut: Vec<&[[f64; 3]]> = at.chunks(4).collect(); let nc = cut.len();
        let mut val: Vec<(usize, Vec<V>)> = std::thread::scope(|sc| { let h: Vec<_> = (0..threads).map(|_| sc.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= jobs.len() * nc { return o; } let (w, d, s) = jobs[i / nc]; let c = cut[i % nc];
            o.push((i, wave::rows_at(&std::array::from_fn(|a| V(std::array::from_fn(|l| { let [x, y, p] = c[l]; if a == 0 { x + s * p } else { y * d[a - 1] } }))), V(std::array::from_fn(|l| c[l][2])), WAVES[w]))); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() }); val.sort_by_key(|x| x.0);
        let one = |j: usize| -> Dir { let v = &val[j * nc..(j + 1) * nc]; let (mut c, mut deg) = (vec![[0.; NC]; NM], vec![0u8; NC]);
            for e in 0..NC { let y: Vec<f64> = (0..at.len()).map(|i| v[i / 4].1[3 + e].0[i % 4]).collect(); let top = y.iter().fold(0f64, |a, b| a.max(b.abs())); if top < 1e-13 { continue; }
                let (d, k) = [0, 1, 2, 4, 6, 8].into_iter().map(|d| (d, inv[d].iter().map(|r| r.iter().zip(&y).map(|(a, b)| a * b).sum()).collect::<Vec<f64>>())).find(|(d, k)| pw[*d].iter().zip(&y).all(|(r, y)| (r.iter().zip(k).map(|(a, k)| a * k).sum::<f64>() - y).abs() < 1e-11 * top)).unwrap_or_else(|| panic!("column {e}: not a homogeneous polynomial"));
                deg[e] = d as u8; let big = k.iter().fold(0f64, |a, b| a.max(b.abs())); for (c, k) in c.iter_mut().zip(&k) { c[e] = if k.abs() < 1e-12 * big { 0. } else { *k }; } }
            Dir { c, deg } };
        let mut o: Vec<Option<Dir>> = std::thread::scope(|sc| { let n = jobs.len(); let h: Vec<_> = (0..threads.clamp(1, n)).map(|t| { let one = &one; sc.spawn(move || (t..n).step_by(threads.clamp(1, n)).map(|j| (j, one(j))).collect::<Vec<_>>()) }).collect(); let mut o: Vec<Option<Dir>> = (0..n).map(|_| None).collect(); for (j, d) in h.into_iter().flat_map(|h| h.join().unwrap()) { o[j] = Some(d); } o });
        Kern { d: (0..jobs.len() / 2).map(|i| [o[2 * i].take().unwrap(), o[2 * i + 1].take().unwrap()]).collect() }
    }
    /// One per program: from a file (QG_KERN, otherwise kern.bin in the temporary folder), and if it is absent or does not agree with the direct calculation - computed and written.
    pub fn get(threads: usize) -> &'static Kern { static K: std::sync::OnceLock<Kern> = std::sync::OnceLock::new(); K.get_or_init(|| { let f = std::env::var("QG_KERN").map_or(std::env::temp_dir().join("qg_kern.bin"), std::path::PathBuf::from); Kern::load(&f).unwrap_or_else(|| { let k = Kern::new(threads); if let Err(e) = k.save(&f) { eprintln!("{}: {e}, coefficients not saved", f.display()); } k }) }) }
    /// Dense record: per column - the degree (byte), the set of nonzero monomials (45 bits in six bytes) and the numbers themselves.
    fn bytes(&self) -> Vec<u8> {
        let mut o: Vec<u8> = vec![]; for d in self.d.iter().flatten() { for e in 0..NC { let m = (0..NM).filter(|m| d.c[*m][e] != 0.).fold(0u64, |a, m| a | 1 << m); o.push(d.deg[e]); o.extend(&m.to_le_bytes()[..6]); for i in 0..NM { if m >> i & 1 == 1 { o.extend(d.c[i][e].to_le_bytes()); } } } } o
    }
    /// Fingerprint of the coefficients: checksum of the file and part of the key of ready tables.
    pub fn mark(&self) -> u64 { self.bytes().iter().fold(0xcbf29ce484222325, |h, b| (h ^ *b as u64).wrapping_mul(0x100000001b3)) }
    pub fn save(&self, f: &std::path::Path) -> std::io::Result<()> { let t = f.with_extension(format!("{}.tmp", std::process::id())); let mut o = b"qgkern2\0".to_vec(); o.extend(self.mark().to_le_bytes()); o.extend([self.d.len(), NC, NM].map(|x| x as u32).iter().flat_map(|x| x.to_le_bytes())); o.extend(self.bytes()); std::fs::write(&t, o)?; std::fs::rename(&t, f) }
    /// None - there is no file, it is of another kind or its numbers are not those the current wave::rows gives.
    pub fn load(f: &std::path::Path) -> Option<Kern> {
        let b = std::fs::read(f).ok()?; let mut at = 0; let mut take = |n: usize| { let r = b.get(at..at + n); at += n; r }; if take(8)? != b"qgkern2\0" { return None; } let sum = u64::from_le_bytes(take(8)?.try_into().unwrap()); let nd = u32::from_le_bytes(take(4)?.try_into().unwrap()) as usize; if nd != 4 || take(4)? != (NC as u32).to_le_bytes() || take(4)? != (NM as u32).to_le_bytes() { return None; }
        let mut d = vec![]; for _ in 0..nd { let mut p = vec![]; for _ in 0..2 { let mut q = Dir { c: vec![[0.; NC]; NM], deg: vec![0; NC] }; for e in 0..NC { q.deg[e] = take(1)?[0]; if q.deg[e] as usize > DEG { return None; } let mut m = [0u8; 8]; m[..6].copy_from_slice(take(6)?); let m = u64::from_le_bytes(m); if m >> NM != 0 { return None; } for i in 0..NM { if m >> i & 1 == 1 { q.c[i][e] = f64::from_le_bytes(take(8)?.try_into().unwrap()); } } } p.push(q); } d.push(p.try_into().ok()?); }
        let k = Kern { d }; if at != b.len() || k.mark() != sum || !k.fits() { eprintln!("{}: coefficients are not from these kernels, computing again", f.display()); return None; } Some(k)
    }
    /// Check against the direct calculation in all directions and origins; momenta of order unity, where the direct calculation is accurate.
    fn fits(&self) -> bool {
        let mut l = Line::default(); let mut o = vec![0.; GL]; let p = 0.83; (0..4).all(|d| [0.29, 0.71].iter().all(|x| { let (w, u) = if d < 3 { (0, dirs(0)[d]) } else { (1, dirs(1)[0]) }; let y = 0.57; self.line(d, *x, p, &mut l); l.at(y, 1., &mut o); let r = wave::rows(&[*x, y * u[0], y * u[1], y * u[2]].map(V::c), p, WAVES[w]); o[1..].iter().zip(&r).all(|(a, b)| (a - b.0[0]).abs() < 1e-11 * (1. + b.0[0].abs())) }))
    }
    /// Line of constant x: convolution over powers of x and p. dir - direction index: 0...2 for wave A, 3 for wave B.
    pub fn line(&self, dir: usize, x: f64, p: f64, o: &mut Line) {
        let far = x > 0.5 * p; let q = &self.d[dir][far as usize]; let t = if far { x - p } else { x }; o.x = x; o.p = p; for c in o.c.iter_mut() { c.fill(0.); }
        let pw: [f64; DEG + 1] = std::array::from_fn(|i| p.powi(i as i32)); let mut pd = [0f64; NC];
        for (m, (a, b)) in monos().into_iter().enumerate() { let tab: [f64; DEG + 1] = std::array::from_fn(|d| if a + b <= d { pw[d - a - b] * t.powi(a as i32) } else { 0. }); for (v, d) in pd.iter_mut().zip(&q.deg) { *v = tab[*d as usize]; } for ((o, k), c) in o.c[b].iter_mut().zip(&pd).zip(&q.c[m]) { *o = k.mul_add(*c, *o); } }
    }
}
/// Convolved line: polynomial in |q_perp|.
pub struct Line { c: Vec<[f64; NC]>, x: f64, p: f64 }
impl Default for Line { fn default() -> Line { Line { c: vec![[0.; NC]; DEG + 1], x: 0., p: 0. } } }
impl Line {
    /// Squares of momenta q - p, q, q + p.
    pub fn head(&self, y: f64) -> [f64; 3] { std::array::from_fn(|j| { let k = self.x + self.p * (j as f64 - 1.); k * k + y * y }) }
    /// Row of the geom file for a point with weight w: GL numbers.
    pub fn at(&self, y: f64, w: f64, o: &mut [f64]) {
        o[0] = w; o[1..4].copy_from_slice(&self.head(y));
        let o: &mut [f64; NC] = (&mut o[4..]).try_into().unwrap(); *o = self.c[DEG]; for c in self.c[..DEG].iter().rev() { for (o, c) in o.iter_mut().zip(c) { *o = o.mul_add(y, *c); } }
    }
}
/// Point grid as in wave::grid, but by lines: (direction index, x, weight of x) and a common list (|q_perp|, weight).
pub struct Mesh { pub x: Vec<(usize, f64, f64)>, pub y: Vec<(f64, f64)> }
pub fn mesh(p: f64, wave: usize, dens: f64) -> Mesh { let (x, y) = wave::axes(p, dens); let n = dirs(wave).len(); Mesh { x: (0..n).flat_map(|d| x.iter().map(move |(x, w)| (3 * wave + d, *x, w * 2. / n as f64 * 4. / std::f64::consts::PI))).collect(), y: y.into_iter().map(|(y, w)| (y, w * y * y)).collect() } }

#[cfg(test)]
mod tests {
    use super::*;
    /// One table for all tests: computing it costs more than the checks themselves.
    fn kern() -> &'static Kern { static K: std::sync::OnceLock<Kern> = std::sync::OnceLock::new(); K.get_or_init(|| { let t = std::time::Instant::now(); let k = Kern::new(4); println!("coefficients: {:.2?}, {:.0} MB, fingerprint {:x}", t.elapsed(), (k.d.len() * 2 * NM * NC * 8) as f64 / 1e6, k.mark()); k }) }
    /// Direct calculation at points q with momenta p: rows_at takes four points at a time, the lanes are independent.
    fn direct(q: &[([f64; 4], f64)], w: usize) -> Vec<Vec<f64>> { q.chunks(4).flat_map(|c| { let l = |i: usize| c[i.min(c.len() - 1)]; let r = wave::rows_at(&std::array::from_fn(|a| V(std::array::from_fn(|i| l(i).0[a]))), V(std::array::from_fn(|i| l(i).1)), WAVES[w]); (0..c.len()).map(move |i| r.iter().map(|v| v.0[i]).collect()).collect::<Vec<_>>() }).collect() }
    /// Rows by polynomials against the direct calculation on real grids; large p are in noise: there the direct calculation itself loses digits. There are 45 monomials per column, and two origins of x: near zero (x < p/2) all nodes in x are taken, there are few of them there, further on - every eleventh.
    #[test]
    fn same_as_rows() {
        let k = kern(); let big: Vec<Vec<f64>> = k.d.iter().map(|q| (0..NC).map(|e| q[0].c.iter().fold(1., |a: f64, c| a.max(c[e].abs()))).collect()).collect(); let mut l = Line::default(); let mut o = vec![0.; GL];
        for p in [0.05, 0.2, 0.8] { let (mut worst, mut n) = (0f64, 0);
            for w in 0..2 { let g = wave::grid(p, w, 0.); let m = mesh(p, w, 0.); assert_eq!(g.len(), m.x.len() * m.y.len()); for (i, (d_, x, wx)) in m.x.iter().enumerate() { if i % 11 != 0 && *x > 0.5 * p { continue; } k.line(*d_, *x, p, &mut l);
                let at: Vec<usize> = (0..m.y.len()).step_by(13).collect(); let r = direct(&at.iter().map(|j| (g[i * m.y.len() + j].0, p)).collect::<Vec<_>>(), w);
                for (j, r) in at.into_iter().zip(&r) { let (y, wy) = m.y[j]; let (q, wt) = g[i * m.y.len() + j]; l.at(y, wx * wy, &mut o); assert!((wt / o[0] - 1.).abs() < 1e-14 && (q[0] - x).abs() < 1e-15);
                    let s = o[1..4].iter().fold(p * p, |a, b| a.max(*b)); for (e, (a, b)) in o[1..].iter().zip(r).enumerate() { let d = if e < 3 { 2 } else { k.d[*d_][0].deg[e - 3] as i32 }; let er = (a - b).abs() / s.powf(0.5 * d as f64) / if e < 3 { 1. } else { big[*d_][e - 3] }; if er > worst { worst = er; } } n += 1; } } }
            println!("p = {p}: {n} points, error in fractions of |q|^d {worst:.3e}"); assert!(worst < 3e-14); }
    }
    /// Whose error is larger: of the polynomial or of the direct calculation. The noise reference is rows with all momenta multiplied by 3, divided by 3^d: exactly the same number, but with different roundings.
    #[test]
    fn noise() {
        let k = kern(); let mut l = Line::default(); let mut o = vec![0.; GL];
        for p in [2., 5.1, 17.] { let (mut a1, mut a2) = ((0f64, 0, 0, 0., 0., 0., 0.), 0f64);
            for w in 0..2 { let m = mesh(p, w, 0.); for (d, x, _) in m.x.iter().step_by(17) { k.line(*d, *x, p, &mut l); let u = if w == 0 { dirs(0)[*d] } else { dirs(1)[0] }; let ys: Vec<f64> = m.y.iter().step_by(13).map(|y| y.0).collect(); let q: Vec<([f64; 4], f64)> = ys.iter().map(|y| ([*x, y * u[0], y * u[1], y * u[2]], p)).collect(); let q3: Vec<([f64; 4], f64)> = q.iter().map(|(q, p)| (q.map(|x| 3. * x), 3. * p)).collect();
            for (y, (r, r3)) in ys.iter().zip(direct(&q, w).iter().zip(&direct(&q3, w))) { l.at(*y, 1., &mut o);
                 let s = o[1..4].iter().fold(p * p, |a, b| a.max(*b));
                for e in 0..NC { let dg = k.d[*d][0].deg[e] as i32; let big = k.d[*d][0].c.iter().fold(1f64, |a, c| a.max(c[e].abs())) * s.powf(0.5 * dg as f64); let v = r[3 + e]; let e1 = (o[4 + e] - v).abs() / big; let e2 = (r3[3 + e] / 3f64.powi(dg) - v).abs() / big; if e1 > a1.0 { a1 = (e1, e, dg, *x, *y, v, o[4 + e]); } a2 = a2.max(e2); } } } }
            println!("p = {p}: polynomial {:.3e} (column {}, degree {}, x {:.3}, y {:.3}: {:.6e} against {:.6e}), noise of direct calculation {a2:.3e}", a1.0, a1.1, a1.2, a1.3, a1.4, a1.5, a1.6); assert!(a1.0 < 0.1 * a2); }
    }
    /// The file is read bit for bit, a corrupted one is rejected.
    #[test]
    fn stored() {
        let k = kern(); let f = std::env::temp_dir().join(format!("qg_kern_test_{}.bin", std::process::id())); k.save(&f).unwrap(); let t = std::time::Instant::now(); let q = Kern::load(&f).unwrap(); let t1 = t.elapsed(); let t = std::time::Instant::now(); assert!(q.fits()); println!("loading {t1:.2?} (of it checking {:.2?}), file {:.2} MB", t.elapsed(), std::fs::metadata(&f).unwrap().len() as f64 / 1e6);
        for (a, b) in k.d.iter().flatten().zip(q.d.iter().flatten()) { assert!(a.deg == b.deg && a.c.iter().flatten().zip(b.c.iter().flatten()).all(|(x, y)| x == y)); }
        let mut c = 0; let (mut same, mut all) = (std::collections::HashSet::new(), 0); for d in k.d.iter().flatten() { for e in 0..NC { let v: Vec<u64> = d.c.iter().map(|c| c[e].to_bits()).collect(); if v.iter().any(|x| *x << 1 != 0) { all += 1; same.insert(v); } else { c += 1; } } } println!("nonzero columns {all}, distinct {}, zero {c}", same.len());
        let mut b = std::fs::read(&f).unwrap(); std::fs::write(&f, &b[..b.len() - 8]).unwrap(); assert!(Kern::load(&f).is_none()); let v = q.d[0][0].c.iter().flatten().find(|x| **x != 0. && x.to_bits() as u8 != 0).unwrap().to_le_bytes(); let n = b.windows(8).position(|w| *w == v).unwrap(); b[n] ^= 1; std::fs::write(&f, &b).unwrap(); assert!(Kern::load(&f).is_none(), "the lowest bit of a number is seen only by the checksum"); let mut k2 = Kern { d: q.d }; k2.d[1][0].c.iter_mut().for_each(|c| c[5000..6000].iter_mut().for_each(|x| *x *= 1.001)); k2.save(&f).unwrap(); assert!(Kern::load(&f).is_none()); b.clear(); std::fs::remove_file(&f).unwrap();
    }
}
