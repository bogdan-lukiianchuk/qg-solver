//! sens [file a]: sensitivity of y'/y at a point (without arguments - the solution s = 0 without eta): shift of w and D(0) with the rest of the solution unchanged, and contribution by regions of |q|.
use higgs::*;
fn main() {
    let v: Vec<String> = std::env::args().collect(); let (text, a) = if v.len() > 2 { (std::fs::read_to_string(&v[1]).unwrap(), v[2].parse().unwrap()) } else { (include_str!("../data/line2.st").to_string(), 2.) };
    let (z, st) = read(&text); let (s, u, w, c, d) = &st[0]; let (c, d) = (Fun::new(&z, c, false), Fun::new(&z, d, false));
    let at = |dw: f64, dd: f64| State { s: *s, u: *u, w: w * (1. + dw), c: &|z| c.at(z), d: &|z| { let (v, g) = d.at(z); let e = dd * (-z).exp(); (v + e, g - e) }, a, frozen: false }.full(24);
    println!("shift of w; shift of D by x e^(-z): lambda, y, g; min A_T");
    for (dw, dd) in [(0., 0.), (0.002, 0.), (-0.002, 0.), (0.01, 0.), (-0.01, 0.), (0.02, 0.), (-0.02, 0.), (0.05, 0.), (-0.05, 0.), (-0.1, 0.), (0., 0.001), (0., -0.001), (0., 0.002), (0., -0.002), (0., -0.005)] { let o = at(dw, dd); println!("{:+.1} % {dd:+.3}: {:+.3} {:+.3} {:+.3}; {:.5}", 100. * dw, o.lam, o.yuk, o.gauge, o.gap[0]); }
}
