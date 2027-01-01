// etastar state nodes regulator [segments]: eta(p^2) of the point solved with them, and the matter in it - for cross-checking with etap
use loops::{flow::*, wave::Wave};
fn num(s: &str) -> Vec<f64> { s.trim().split(',').map(|x| x.trim().parse().unwrap()).collect() }
fn main() {
    let a: Vec<String> = std::env::args().collect(); let mut ps = vec![0.]; ps.extend(num(&a[2])); let m = ps.len(); let l = std::fs::read_to_string(&a[1]).unwrap(); let v = num(l.lines().next().unwrap().split_whitespace().nth(1).unwrap()); assert_eq!(v.len(), 2 + 2 * m);
    let f = |k: usize| { let v = &v[2 + k * m..2 + (k + 1) * m]; let c: f64 = v.iter().sum(); (0..m).map(|i| if i == 0 { c } else { c + v[i] }).collect::<Vec<_>>() }; unsafe { std::env::set_var("REG", &a[3]) };
    let y = Y { p: ps.clone(), w: v[1], c: f(0), d: f(1), g: vec![] }; let q: usize = a.get(4).map_or(10, |s| s.parse().unwrap()); let w = Wave::new(&y.state(), 80., (q, 3 * q + 2), 4); let e = w.eta(&y.state(), &[], &[]);
    println!("w {} C0 {} D0 {} reg {}", y.w, y.c[0], y.d[0], y.state().reg); for (j, z) in w.points().iter().enumerate() { println!("p {:.2}: {:+.4} {:+.4} {:+.4}", z.sqrt(), e[0][j], e[1][j], e[2][j]); } let p2 = [1., 16., 100.]; println!("with eta(p^2) {:?}", w.matter(&p2)); println!("constant {:?}", kern::consts::charged(&[y.state().reg, 2.], [4., 12., 24.], &p2, [e[0][0], e[1][0], e[2][0]])); println!("without eta {:?}", kern::consts::charged(&[y.state().reg, 2.], [4., 12., 24.], &p2, [0.; 3]));
}
