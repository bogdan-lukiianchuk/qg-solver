// modes jacobian grid prefix [smallest exponent (-0.5)]: exponents of the point from the spusk Jacobian (EIG; a row is the derivatives of the rates in one variable) and direction files prefix<number>.st.
// After the full grids there may be l/Y nodes (spusk with FOUR), fewer than grid nodes.
// A direction is [w, C, D, ln Z, l/Y] on the grid, the largest addition to C is 1. For a pair the file has Re and Im: a phase shift by phi - Re cos phi - Im sin phi, over tau it grows as exp(Re l tau) and rotates by Im l tau.
use descent::{point::{eigvals, eigvec}, tables::C};
fn main() {
    let a: Vec<String> = std::env::args().collect(); let num = |s: &str, by: char| -> Vec<f64> { s.trim().split(by).map(|x| x.parse().unwrap()).collect() }; let j: Vec<Vec<f64>> = std::fs::read_to_string(&a[1]).unwrap().lines().map(|l| num(l, ' ')).collect(); let p = num(&std::fs::read_to_string(&a[2]).unwrap(), ','); let (n, m) = (j.len(), p.len()); assert!(j.iter().all(|r| r.len() == n) && (n - 1) / m > 1); let low: f64 = a.get(4).map_or(-0.5, |v| v.parse().unwrap());
    // balancing: the variables are of different size (D is much less than C), a similarity by powers of two does not change the spectrum
    let mut t: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|k| j[k][i]).collect()).collect(); let mut s = vec![1f64; n]; for _ in 0..20 { for i in 0..n { let (r, c) = (0..n).filter(|k| *k != i).fold((0., 0.), |o, k| (o.0 + t[i][k].abs(), o.1 + t[k][i].abs())); if r == 0. || c == 0. { continue; } let f = 2f64.powi((0.5 * f64::log2(r / c)).round() as i32); for v in t[i].iter_mut() { *v /= f; } for r in t.iter_mut() { r[i] *= f; } s[i] *= f; } }
    let mut l = eigvals(&t); l.retain(|l| l.0 > low && l.1 > -1e-9); l.sort_by(|a, b| b.0.total_cmp(&a.0)); let ab = |z: C| z.0.hypot(z.1);
    for (i, l) in l.iter().enumerate() {
        let mut v: Vec<C> = eigvec(&t, *l).iter().zip(&s).map(|(v, s)| v.k(*s)).collect(); let miss = (0..n).map(|i| { let q = (0..n).fold(C(0., 0.), |o, k| o + v[k].k(j[k][i])); ab(q - *l * v[i]) }).fold(0., f64::max) / v.iter().map(|v| ab(*v)).fold(0., f64::max);
        let big = (1..=m).max_by(|a, b| ab(v[*a]).total_cmp(&ab(v[*b]))).unwrap(); let q = v[big].inv(); for v in v.iter_mut() { *v = *v * q; } let size = |k: usize| v[1 + k * m..1 + (k + 1) * m].iter().map(|v| ab(*v)).fold(0., f64::max); let mut sizes: Vec<String> = (0..(n - 1) / m).map(|k| format!("{:.3}", size(k))).collect(); let tail = &v[1 + (n - 1) / m * m..]; if !tail.is_empty() { sizes.push(format!("{:.3}", tail.iter().map(|v| ab(*v)).fold(0., f64::max))); }
        println!("{i}: {:+.4} {:+.4} i, residual {miss:.1e}; w {:+.4} {:+.4} i, C largest at p {:.2}, C(0) {:+.3} {:+.3} i, D(0) {:+.4} {:+.4} i; largest C, D, ln Z, l/Y: {}", l.0, l.1, v[0].0, v[0].1, p[big - 1], v[1].0, v[1].1, v[1 + m].0, v[1 + m].1, sizes.join(" "));
        let row = |f: &dyn Fn(&C) -> f64| v.iter().map(|v| format!("{:e}", f(v))).collect::<Vec<_>>().join(","); std::fs::write(format!("{}{i}.st", a[3]), row(&|v| v.0) + "\n").unwrap(); if l.1 > 1e-9 { std::fs::write(format!("{}{i}i.st", a[3]), row(&|v| v.1) + "\n").unwrap(); }
    }
}
