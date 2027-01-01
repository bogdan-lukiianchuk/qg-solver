// Second variation of the action on transverse modes h = e^{-2 w} h0 on the background g = e^{2 w} delta, w = leg 1 (p) + leg 2 (-p); g(1 + X + c X^2). Printing of the coefficients by keys of divided differences: conf order(1|2) of lines
use loops::{alg::*, cx::*};
type R = [f64; 4]; type M = [[f64; 4]; 4];
fn sp(a: &R, b: &R) -> f64 { (0..4).map(|i| a[i] * b[i]).sum() }
fn tt(n: &R, r: &mut impl FnMut() -> f64) -> M { let z = sp(n, n); let q: M = std::array::from_fn(|a| std::array::from_fn(|b| (a == b) as i32 as f64 - n[a] * n[b] / z)); let x: M = std::array::from_fn(|_| std::array::from_fn(|_| r())); let mut o = [[0.; 4]; 4]; for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 { o[a][b] += 0.5 * q[a][c] * (x[c][d] + x[d][c]) * q[d][b]; } } } } let t: f64 = (0..4).map(|a| o[a][a]).sum::<f64>() / 3.; for a in 0..4 { for b in 0..4 { o[a][b] -= t * q[a][b]; } } o }
fn main() {
    let a: Vec<String> = std::env::args().collect(); let two = a[1] == "2"; let mut seed = 99u64; let mut r = move || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (seed >> 33) as f64 / 2f64.powi(31) * 2. - 1. };
    let name1 = |m: usize| match m { 1 | 2 | 12 | 13 => 'p', 4 => 'i', 8 => 'o', 5 | 6 => 'o', _ => 'i' }; let name2 = |m: usize| match m { 3 | 12 => '0', 1 | 2 | 13 | 14 => 'p', 4 | 8 | 7 | 11 => 'q', 6 | 9 => '+', _ => '-' };
    let keys: &[&str] = if two { &K2 } else { &K1 }; let nums = Keys::new(if two { &name2 } else { &name1 }, keys); println!("# {}", keys.join(" "));
    for _ in 0..a[2].parse::<usize>().unwrap() {
        let p: R = std::array::from_fn(|_| r()); let k: R = std::array::from_fn(|_| r()); let k1: R = if two { k } else { std::array::from_fn(|i| k[i] + p[i]) }; let (h, g) = (tt(&k, &mut r), tt(&k1, &mut r)); let g = if two { h } else { g };
        let legs = [p, p.map(|x| -x), k1.map(|x| -x), k].map(|k| k.map(|x| [x; 4])); let full = if two { 15 } else { 13 };
        // e^{n w} over the legs of the wave
        let e = |n: f64, m: usize| -> f64 { match m { 0 => 1., 3 => n * n, _ => n } }; let mat = |f: &dyn Fn(usize, usize) -> f64| -> Vec<C4> { (0..16).map(|i| C4::r(f(i / 4, i % 4))).collect() };
        let run = |c: f64| -> Act { let mut x = ser(); for w in 0..4 { if w & !full != 0 { continue; } if w > 0 { x[w] = Some(mat(&|a, b| if a == b { e(2., w) } else { 0. })); } x[w | 4] = Some(mat(&|a, b| e(-2., w) * g[a][b])); x[w | 8] = Some(mat(&|a, b| e(-2., w) * h[a][b])); if c != 0. { x[w | 12] = Some(mat(&|a, b| c * e(-6., w) * (0..4).map(|d| g[a][d] * h[d][b] + h[a][d] * g[d][b]).sum::<f64>())); } } action(&legs, &x, full, &nums) };
        let (u, v) = (run(0.), run(1.)); let ph = |h: &M| -> R { std::array::from_fn(|a| sp(&h[a], &p)) }; let (x, y) = (ph(&g), ph(&h)); let st = [(0..4).map(|a| sp(&g[a], &h[a])).sum::<f64>(), sp(&x, &y), sp(&x, &p) * sp(&y, &p)];
        let row = |a: &Act| -> Vec<f64> { std::iter::once(a.w[0]).chain(a.c.iter().map(|x| x[0])).chain(a.d.iter().map(|x| x[0])).collect() }; let (u, v) = (row(&u), row(&v));
        println!("{} {} {} {} {} {} {} {}", sp(&p, &p), sp(&k, &k), sp(&k, &p), st[0], st[1], st[2], u.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(" "), v.iter().zip(&u).map(|(v, u)| format!("{:e}", v - u)).collect::<Vec<_>>().join(" "));
    }
}
