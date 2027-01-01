//! higgs file a [--spline] [--frozen]: rates of lambda, Yukawa and gauge couplings from gravitons on the solutions from the file.
use higgs::*;
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let (z, st) = read(&std::fs::read_to_string(&v[0]).unwrap()); let a: f64 = v[1].parse().unwrap(); let sp = v.iter().any(|x| x == "--spline");
    println!("s w | u, u from equation | min A_T, min |A_S| | b_lambda, b_y, b_g at eta = 0 (share of spin 2) | same with eta | eta phi, psi, A (eta = 0; with eta) | matter in S_D(0): 292 -> ");
    for (s, u, w, c, d) in &st {
        let (c, d) = (Fun::new(&z, c, sp), Fun::new(&z, d, sp)); let q = State { s: *s, u: *u, w: *w, c: &|z| c.at(z), d: &|z| d.at(z), a, frozen: v.iter().any(|x| x == "--frozen") }; let (o, f) = (q.run(Eta::default(), 24), q.full(24));
        println!("{s:.5} {w:+.5} | {u:+.5} {:+.5} | {:.5} {:.4} | {:+.4} {:+.4} {:+.4} ({:+.4} {:+.4} {:+.4}) | {:+.4} {:+.4} {:+.4} | {:+.3} {:+.3} {:+.3}; {:+.3} {:+.3} {:+.3} | {:+.0}", f.u, o.gap[0], o.gap[1], o.lam, o.yuk, o.gauge, o.two[0], o.two[1], o.two[2], f.lam, f.yuk, f.gauge, o.eta.phi, o.eta.psi, o.eta.a, f.eta.phi, f.eta.psi, f.eta.a, matter(f.eta));
    }
}
