// Substitution of the s = 0 point into the direct sums. point state nodes p,.. and threads: p, S_C and S_D of gravitons without matter, z C', z D'; at the end M_F of gravitons. The state is a line "s u,w,C..,D..", the nodes are without zero.
use loops::{func::*, sum::*};
fn main() {
    let a: Vec<String> = std::env::args().collect(); let num = |s: &str| -> Vec<f64> { s.trim().split(',').map(|x| x.trim().parse().unwrap()).collect() }; let mut ps = vec![0.]; ps.extend(num(&a[2])); let n = ps.len(); let ib = 4. / -998.;
    let l = std::fs::read_to_string(&a[1]).unwrap(); let v = num(l.lines().next().unwrap().split_whitespace().nth(1).unwrap()); let f = |k: usize| { let v = &v[2 + k * n..2 + (k + 1) * n]; let c: f64 = v.iter().sum(); (0..n).map(|i| if i == 0 { c } else { c + v[i] }).collect::<Vec<_>>() }; let fun = |y: &[f64]| Fun::engine(&ps, y, 2., 8.);
    let x = State { s: 0., m: 0., w: v[1], c: fun(&f(0)), d: fun(&f(1)), reg: a[4].parse().unwrap() }; let nt: usize = a[5].parse().unwrap();
    for p in num(&a[3]) { let r = x.ready(ib, top(p)); assert!(r.clean); let s = [1, 0].map(|w| Table::new(p, w, ib, 1., nt).parts(&r, nt).iter().sum::<f64>()); let z = p * p; println!("{p} {} {} {} {}", s[0], s[1], z * x.c.jet(&var(z))[1], z * x.d.jet(&var(z))[1]); }
    println!("MF {} w {}", x.ready(ib, 60.).mf(), x.w);
}
