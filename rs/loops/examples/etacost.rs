// etacost state nodes regulator threads: what the time of one calculation of eta(p^2) in the descent is made of
use loops::{flow::*, wave::Wave};
fn num(s: &str) -> Vec<f64> { s.trim().split(',').map(|x| x.trim().parse().unwrap()).collect() }
fn main() {
    let a: Vec<String> = std::env::args().collect(); let mut ps = vec![0.]; ps.extend(num(&a[2])); let m = ps.len(); let l = std::fs::read_to_string(&a[1]).unwrap(); let v = num(l.lines().next().unwrap().split_whitespace().nth(1).unwrap()); let f = |k: usize| { let v = &v[2 + k * m..2 + (k + 1) * m]; let c: f64 = v.iter().sum(); (0..m).map(|i| if i == 0 { c } else { c + v[i] }).collect::<Vec<_>>() }; std::env::set_var("REG", &a[3]); let th: usize = a[4].parse().unwrap();
    let y = Y { w: v[1], c: f(0), d: f(1), g: vec![vec![0.; m]; 3], p: ps }; let x = y.state(); let t = std::time::Instant::now(); let w = Wave::new(&x, 80., (10, 32), th); println!("Wave::new {:.2} s", t.elapsed().as_secs_f64());
    let time = |s: &str, f: &dyn Fn()| { f(); let t = std::time::Instant::now(); let mut n = 0; while n < 3 || t.elapsed().as_secs_f64() < 1. { f(); n += 1; } println!("{s}: {:.1} ms", 1e3 * t.elapsed().as_secs_f64() / n as f64); };
    time("series of the branches", &|| { std::hint::black_box(x.with(&x, [1., 0.], 0., 316.8)); }); time("eta", &|| { std::hint::black_box(w.eta(&x, &y.p, &y.g)); }); time("more as a whole", &|| { std::hint::black_box(w.more(&x, &y.p, &y.g)); });
}
