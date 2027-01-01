//! Contractions of the elements of the tensor wave at random points at p = 1: tensor <file> <points>. Line: K X (K' = K + 1 + 2 X), then sum::forms.
use loops::sum::forms;
fn main() {
    let a: Vec<String> = std::env::args().collect(); let n: usize = a[2].parse().unwrap(); let r = |i: usize, f: f64| (0.5 + f * (i + 1) as f64).fract();
    let rows: Vec<String> = std::thread::scope(|s| { let h: Vec<_> = (0..6).map(|t| s.spawn(move || (t..n).step_by(6).map(|i| { let k = 0.25 * 12f64.powf(r(i, 0.7548776662466927)); let x = k.sqrt() * (2. * r(i, 0.5698402909980532) - 1.) * 0.98; let v = forms(1., (x, (k - x * x).sqrt())); format!("{k:e} {x:e} {}", v.iter().map(|v| format!("{v:.17e}")).collect::<Vec<_>>().join(" ")) }).collect::<Vec<_>>())).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() });
    std::fs::write(&a[1], rows.join("\n")).unwrap();
}
