//! forms folder n nt nf na [l..]: B1, B2, B3 at the ψ momentum at five points (rho in the loop zero and by monomials).
use psicurv::{flow, form::*, point::*, set};
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let k: Vec<usize> = v[1..5].iter().map(|x| x.parse().unwrap()).collect(); let ls: Vec<f64> = if v.len() > 5 { v[5..].iter().map(|x| x.parse().unwrap()).collect() } else { vec![0.25, 0.45, 0.65, 0.85, 1.05, 1.35, 1.65, 2.05] };
    let s = set::five(&v[0]); let pts: Vec<Point> = s.into_iter().map(|(_, mut p, e)| { p.eta = e[1]; p }).collect(); let t = std::time::Instant::now(); let r = sources(&pts, &ls, k[0], k[1], k[2], k[3]); eprintln!("{:?}", t.elapsed());
    let g = flow::Grids::new(8, 8); for (p, r) in pts.iter().zip(&r) { let c = flow::coef(p, &g, 8); let e = p.eta; println!("== a {}\n l 0.00 B1 {:.4?} B2 {:.4?} Z' {:.4}", p.a, flow::mix(&c.b1, e), flow::mix(&c.b2, e), flow::at(&c.z1, [0.; 2], e)); for x in r { println!(" l {:.2} B1 {:.4?} B2 {:.4?} B3 {:.4?} Z' {:.4} residuals {:.1e} {:.1e}", x.l, &x.b[0][..6], &x.b[1][..6], &x.b[2][..3], x.zp[0], x.err[0][0], x.err[1][0]); } }
}
