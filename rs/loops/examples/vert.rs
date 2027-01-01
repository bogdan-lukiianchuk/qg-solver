// Scalar - TT exchange in S_D on a solution: full vertex and without differences of D; w from M_F. vert state nodes p1,p2,.. (regulator strength - REG)
use loops::{closed::trade, flow::strength, func::*, sum::*};
fn main() {
    let a: Vec<String> = std::env::args().collect(); let num = |s: &str| -> Vec<f64> { s.trim().split(',').map(|x| x.trim().parse().unwrap()).collect() }; let mut ps = vec![0.]; ps.extend(num(&a[2])); let n = ps.len(); let l = std::fs::read_to_string(&a[1]).unwrap(); let mut q = l.lines().next().unwrap().split_whitespace(); let s: f64 = q.next().unwrap().parse().unwrap(); let v = num(q.next().unwrap()); assert_eq!(v.len(), 2 + 2 * n, "wrong nodes");
    let f = |k: usize| { let v = &v[2 + k * n..2 + (k + 1) * n]; let c: f64 = v.iter().sum(); Fun::engine(&ps, &(0..n).map(|i| if i == 0 { c } else { c + v[i] }).collect::<Vec<_>>(), 2., 8.) }; let x = State { s, m: s * v[0].abs(), w: v[1], c: f(0), d: f(1), reg: strength() }; let r = x.ready(4. / -998., 60.); let mf = r.mf(); println!("s {s} a {} w {:.6}: M_F of gravitons and ghosts {mf:.4}, of matter from w {:.4}, clean {}", x.reg, x.w, -192. * std::f64::consts::PI.powi(2) * x.w - mf, r.clean);
    for p in num(&a[3]) { let (u, o) = (trade(p, &x, 1., true), trade(p, &x, 1., false)); println!("  p {p}: full {u:.2}, without differences of D {o:.2}, difference {:+.2}", o - u); }
}
