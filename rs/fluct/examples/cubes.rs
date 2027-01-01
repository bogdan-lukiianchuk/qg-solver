//! cargo run --release --example cubes : time of the parts of vertices with cubes of curvature (cubes.rs), nanoseconds per call.
use fluct::{cubes::Cubes, geom::modes};
use std::hint::black_box;
fn time(name: &str, n: usize, mut f: impl FnMut(usize)) { for i in 0..n / 10 { f(i); } let t = std::time::Instant::now(); for i in 0..n { f(i); } println!("{name:28} {:8.0} ns", t.elapsed().as_secs_f64() * 1e9 / n as f64); }
fn main() {
    let (x, y) = (modes([0.6, 0.8]), modes([0., 1.])); let (k, l) = ([0., 0., 0.6, 0.8], [0., 0., 0., 0.7]);
    for (name, c) in [("all six", [0.3, -0.7, 1.1, 0.4, -0.9, 0.6]), ("R^3 only", [0.3, 0., 0., 0., 0., 0.])] { let q = Cubes { c, b: 1., n: 1 }; println!("{name}"); let (a, b): (Vec<_>, Vec<_>) = (x.iter().map(|h| q.wave(h, &k)).collect(), y.iter().map(|h| q.wave(h, &l)).collect()); let neg: Vec<_> = x.iter().map(|h| q.wave(h, &k.map(|x| -x))).collect(); let two = q.pair(&b[1], &b[1]);
        time("  wave", 1_000_000, |i| { black_box(q.wave(&x[i % 6], &k)); }); time("  pair", 1_000_000, |i| { black_box(q.pair(&a[i % 6], &b[i / 6 % 6])); }); time("  three curvatures", 1_000_000, |i| { black_box(q.value(&a[i % 6].soft, &b[i / 6 % 6].soft, &a[(i + 1) % 6].soft)); }); time("  same with derivative", 1_000_000, |i| { black_box(q.form(&a[i % 6].soft, &b[i / 6 % 6].soft, &a[(i + 1) % 6].soft)); }); time("  four h", 300_000, |i| { black_box(q.twice(&b[1], &a[i % 6], &neg[i % 6], &two)); }); }
}
