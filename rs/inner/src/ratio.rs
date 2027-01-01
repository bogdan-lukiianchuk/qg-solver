//! How much the matter triangle W3' differs from what S3 with C(z), D(z) already contains from the matter loop with two h: S3[L] is the three-h vertex whose C and D are taken from L = loop with two h. Compared with the same weight 4 S3 / (K K1) as in the loop.
use super::{loops::*, state::State};
use fluct::fun::Basis;
use gamma2::kernel::par;
/// Coefficients of the polynomial through points (x, y): divided differences.
pub fn through(x: &[f64], y: &[f64]) -> Vec<f64> { let n = x.len(); let mut d = y.to_vec(); for k in 1..n { for i in (k..n).rev() { d[i] = (d[i] - d[i - 1]) / (x[i] - x[i - k]); } } let mut o = vec![0.; n]; for i in (0..n).rev() { for k in (1..n).rev() { o[k] = o[k - 1] - x[i] * o[k]; } o[0] = d[i] - x[i] * o[0]; } o }
/// State whose kappa is the matter loop with two h: m, w - value and slope at z = 0, C and D - the remainder.
pub fn of_matter(s: &State, ball: &Ball, on: [bool; 3], e: &[f64; 3], nt: usize) -> State { of(s, "matter", &|z| two(s, ball, on, e, z.max(1e-8).sqrt()), nt) }
/// The same for any L(z).
pub fn of(s: &State, name: &str, at: &(dyn Fn(f64) -> [f64; 2] + Sync), nt: usize) -> State {
    let b = Basis::new(24, 0.3, 324.); let low: Vec<f64> = (1..=6).map(|i| 0.05 * i as f64).collect(); let v = par(b.z.len() + low.len() + 1, nt, |i| at(if i < b.z.len() { b.z[i] } else if i < b.z.len() + low.len() { low[i - b.z.len()] } else { 0. })); let l0 = v[v.len() - 1];
    // near zero - a polynomial: L = L(0) + z (a0 + a1 z + ...) through six points
    let near = |m: usize| -> Vec<f64> { let y: Vec<f64> = low.iter().enumerate().map(|(i, z)| (v[b.z.len() + i][m] - l0[m]) / z).collect(); through(&low, &y) }; let poly = [near(0), near(1)]; let rest = |i: usize, m: usize| { let z = b.z[i]; if z < 0.15 { poly[m][1..].iter().rev().fold(0., |o, a| o * z + a) } else { (v[i][m] - l0[m] - poly[m][0] * z) / (z * z) } };
    let d: Vec<f64> = (0..b.z.len()).map(|i| rest(i, 0)).collect(); let c: Vec<f64> = (0..b.z.len()).map(|i| -rest(i, 1) / 1.5).collect(); println!("L {name}: L(0) {:+.5?}, w {:+.5} and {:+.5}, C(0) {:+.5}, D(0) {:+.5}", l0, poly[0][0], -2. * poly[1][0], -poly[1][1] / 1.5, poly[0][1]); State::made(s, b, l0[0], [poly[0][0], -2. * poly[1][0]], &c, &d)
}
/// At each p: 4 S3 S3 y / (K^2 K1) and the same with the delta V3 in place of the second S3, by orders of momentum; share - delta (without p^4) to S3.
pub fn run(ln: &Links, s: &State, on: [bool; 3], e: &[f64; 3], ball: &Ball, grid: Grid, ps: &[f64], eta: f64, nt: usize) {
    let l = of_matter(s, ball, on, e, nt); for p in ps { let t = std::time::Instant::now(); let v = triangles(ln, s, &l, *p, grid, ball, on, e, 4. - 1.5 * eta, nt); for (n, v) in ["spin 2", "scalar"].iter().zip(&v) { println!("p {p} {n}: S3 {:+.5}; delta: 1 {:+.5}, p^2 {:+.5}, further {:+.5}, share {:+.4}; rate at p^4 {:+.5} ({:+.4}); {:.1} s", v[0], v[1], v[2], v[3], (v[1] + v[2] + v[3]) / v[0], v[4], v[4] / v[0], t.elapsed().as_secs_f64()); } }
}
