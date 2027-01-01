//! Background equations on fluct solutions (psicurv::bgeq): S_C(0) = S_D(0) = 0 are needed.
//! bgeq file [eta_phi,eta_ψ,eta_A]: without dimensions, zeros and those given by the loop itself (y'/y without corrections).
use psicurv::{bgeq::*, direct::{dimensions, Rate, Verts}, own::Own, point::Point, set};
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let text = set::text(&v[0]); let given: Option<[f64; 3]> = v.get(1).map(|e| e.split(',').map(|x| x.parse().unwrap()).collect::<Vec<f64>>().try_into().expect("eta_phi,eta_ψ,eta_A"));
    let rows: Vec<(Own, f64)> = text.lines().filter(|l| !l.trim().is_empty()).map(Own::read).collect(); let ps: Vec<Point> = rows.iter().map(|(o, a)| o.clone().point(*a, o.wt)).collect(); let eta: Vec<[f64; 3]> = match given { Some(e) => vec![e; ps.len()], None => dimensions(&Verts::new(), &ps, Rate::Full, (8, 8), 3).iter().map(|d| [d[1], d[0], 0.]).collect() };
    println!("a c_T c_S D(0) C(0) eta_h m w_T w_S | gravitons S_C S_D at w_T; at w_S | matter S_C S_D | sum S_C S_D");
    for ((o, a), e) in rows.iter().zip(&eta) { let [c, d] = o.cd(0.); let (x, y) = (back(o, o.wt, *a, *e), graviton(o, o.ws)); let s = x.sum(); println!("{a} {:.3} {:+.3} {:.3} {:+.4} {:+.4} {:+.4} {:+.4} {:+.4} | {:+.1} {:+.1}; {:+.1} {:+.1} | {:+.2} {:+.1} | {:+.1} {:+.1}", o.cut[0], o.cut[1], d[0], c[0], o.eta, o.m, o.wt, o.ws, x.grav[0], x.grav[1], y[0], y[1], x.matter[0], x.matter[1], s[0], s[1]); }
    // response to 10 % of each coupling and the smallest denominator of the scalar mode: how much the numbers rest on the truncation
    println!("a D(0) | shift of S_C, S_D of gravitons at +10 % in: C; D; m; w_T and w_S; c_T; c_S | smallest |kappa_S + R_S| and where");
    for (o, a) in &rows { let base = graviton(o, o.wt); let by = |f: &dyn Fn(&mut Own)| { let mut p = o.clone(); f(&mut p); let g = graviton(&p, p.wt); format!("{:+.0} {:+.0}", g[0] - base[0], g[1] - base[1]) }; let up = |v: &mut Vec<f64>| v.iter_mut().for_each(|x| *x *= 1.1);
        let low = (0..=80).map(|i| 0.05 * i as f64).map(|z| { let [c, _] = o.cd(z); ((o.m - 0.5 * o.ws * z - 1.5 * c[0] * z * z + 2. * o.cut(1, z)[0]).abs(), z) }).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
        println!("{a} {:.3} | {}; {}; {}; {}; {}; {} | {:.4} {:.2}", o.cd(0.)[1][0], by(&|o| up(&mut o.c)), by(&|o| up(&mut o.d)), by(&|o| o.m *= 1.1), by(&|o| { o.wt *= 1.1; o.ws *= 1.1; }), by(&|o| o.cut[0] *= 1.1), by(&|o| o.cut[1] *= 1.1), low.0, low.1); }
}
