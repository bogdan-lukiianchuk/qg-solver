//! Where the equation for D is singular on the shipped solutions (docs/formulas.md, 2.4): eps, the root z* of z + eps(z), at which the coefficient of D' vanishes, against -eps, and the smallest 1 + z D / w up to the last node.
//! cargo run --release --example root -- ../higgs/data/line2.st 2 [every n-th line]
use loops::{func::*, sum::*};
fn main() {
    let a: Vec<String> = std::env::args().collect(); let num = |s: &str| -> Vec<f64> { s.split([',', ' ']).filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect() }; let reg: f64 = a[2].parse().unwrap(); let step: usize = a.get(3).map_or(1, |x| x.parse().unwrap());
    let text = std::fs::read_to_string(&a[1]).unwrap(); let mut ps = vec![0.]; ps.extend(num(text.lines().next().unwrap().strip_prefix("PS ").expect("first line PS nodes"))); let m = ps.len();
    for l in text.lines().skip(1).filter(|l| !l.starts_with('#') && !l.is_empty()).step_by(step) {
        let (s, v) = l.split_once(' ').unwrap(); let (s, v) = (s.parse::<f64>().unwrap(), num(v.split(' ').next().unwrap())); let f = |k: usize| { let v = &v[2 + k * m..2 + (k + 1) * m]; let c: f64 = v.iter().sum(); Fun::engine(&ps, &(0..m).map(|i| if i == 0 { c } else { c + v[i] }).collect::<Vec<_>>(), 2., 8.) };
        let x = State { s, m: -s * v[0], w: v[1], c: f(0), d: f(1), reg }; let r = x.ready(0., 60.); assert!(r.clean); let b = r.bend(); let e = b.at(0.); let z = b.turn(0.);
        let last = ps[m - 1]; let low = (1..6000).map(|i| (last * i as f64 / 6000.).powi(2)).map(|z| (1. + z * x.d.at(z) / x.w, z.sqrt())).fold((f64::INFINITY, 0.), |a, b| if b.0 < a.0 { b } else { a });
        println!("s {s:.4}: w {:+.5}, C(0) {:+.4}, D(0) {:+.5}, eps {e:+.4}, root {}, 10J {:+.2}{}", x.w, x.c.at(0.), x.d.at(0.), z.map_or("none".into(), |z| format!("{z:+.4} = {:.3} of -eps", -z / e)), r.tilt(), if x.w > 0. && s == 0. { format!(", smallest 1 + z D / w {:.4} at p {:.2}", low.0, low.1) } else { String::new() });
    }
}
