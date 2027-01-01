//! Time of the tables of the one-h vertex: three eta sets in one pass and separately (as it was before the common work with the graviton). cargo run --release --example single
use joint::{cases, Net, TOP}; use psicurv::{direct::{single::Single, Rate}, point::Point}; use std::time::Instant;
fn main() {
    let c = cases(include_str!("../data/test.txt"), Net { n: 3, nr: 2, na: 2 }, 4); let q: Vec<Point> = [0., 1., 0.].iter().map(|e| Point { eta: *e, ..c[0].p.clone() }).collect(); let e = [0., 0., 1.]; let run = |a: usize, b: usize| Single::tables(&q[a..b], &e[a..b], Rate::Full, 8, TOP, (6, 8), 4, None).1;
    let t = Instant::now(); let one = run(0, 3); let a = t.elapsed().as_secs_f64(); let t = Instant::now(); let each: Vec<_> = (0..3).flat_map(|i| run(i, i + 1)).collect(); let b = t.elapsed().as_secs_f64();
    let miss = one.iter().zip(&each).flat_map(|(a, b)| a.0.iter().flatten().zip(b.0.iter().flatten()).map(|(a, b)| (a - b).abs())).fold(0f64, |o, x| if x.is_nan() { f64::NAN } else { o.max(x) }); println!("together {a:.2} s, separately {b:.2} s, discrepancy {miss:.1e}");
}
