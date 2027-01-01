// Time of the closed formulas against the tables at one momentum. closed_speed state nodes p,.. : the state is a line "s u,w,C..,D.."
use loops::{closed, func::*, sum::*, tt};
fn main() {
    let a: Vec<String> = std::env::args().collect(); let num = |s: &str| -> Vec<f64> { s.trim().split(',').map(|x| x.trim().parse().unwrap()).collect() }; let mut ps = vec![0.]; ps.extend(num(&a[2])); let n = ps.len();
    let l = std::fs::read_to_string(&a[1]).unwrap(); let v = num(l.lines().next().unwrap().split_whitespace().nth(1).unwrap()); let f = |k: usize| { let v = &v[2 + k * n..2 + (k + 1) * n]; let c: f64 = v.iter().sum(); (0..n).map(|i| if i == 0 { c } else { c + v[i] }).collect::<Vec<_>>() }; let fun = |y: &[f64]| Fun::engine(&ps, y, 2., 8.);
    let x = State { s: 0., m: 0., w: v[1], c: fun(&f(0)), d: fun(&f(1)), reg: 2. };
    for p in num(&a[3]) { let r = x.ready(0., top(p)); let time = |g: &dyn Fn() -> f64| { let t = std::time::Instant::now(); let v = g(); (v, t.elapsed().as_secs_f64() * 1e3) };
        for d in [1., 1.6] { let q = [time(&|| tt::loop_c(p, &r, d)), time(&|| tt::loop_s(p, &r, d)), time(&|| closed::exchange_full(p, &x, d)), time(&|| closed::trade(p, &x, d, true))]; println!("p {p} density {d}: {}", q.iter().map(|q| format!("{:.4} ({:.1} ms)", q.0, q.1)).collect::<Vec<_>>().join("  ")); }
        let (t, ms) = { let t = std::time::Instant::now(); let v = [1, 0].map(|w| Table::new(p, w, 0., 1., 1)); (v, t.elapsed().as_secs_f64() * 1e3) }; println!("   tables {ms:.0} ms, {:.0} MB: {:.4?} {:.4?}", t.iter().map(|t| t.bytes()).sum::<usize>() as f64 / 1e6, t[0].parts(&r, 1), t[1].parts(&r, 1)); }
}
