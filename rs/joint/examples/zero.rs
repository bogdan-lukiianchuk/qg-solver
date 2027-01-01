//! Vertex constants at zero momentum of h: direct loop through non-covariant parts, the same with h^3 and h^4 vertices, breakdown by sources. cargo run --release --example zero -- solution file line_number
use psicurv::{direct::zero::*, own::Own};
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let text = std::fs::read_to_string(&v[0]).unwrap(); let (o, a) = Own::cubed(text.lines().nth(v[1].parse().unwrap()).unwrap().trim()); let (w, eh, d0) = (o.wt, o.eta, o.cd(0.)[1][0]); let (m, wt, ws) = (o.m, o.wt, o.ws); let p = o.point(a, w); let e = joint::fluct_eta(&p); let e = [e[1], e[0]]; let up = joint::TOP;
    println!("== D(0) {d0:.3}, eta_h {eh:+.4}, m {m:+.4}, w_T {wt:+.4}, w_S {ws:+.4}, eta ψ {:+.4} phi {:+.4}", e[0], e[1]);
    let show = |n: &str, z: &Zero| { let l = z.left(); println!("{n:24} loop: ψ {:+.5} phi {:+.5} | y {:+.5} ψ {:+.5} phi {:+.5} | combination {:+.5}   rate: ψ {:+.5} phi {:+.5} | {:+.5} {:+.5} {:+.5} | {:+.5}", z.one[0][0], z.one[1][0], z.two[0][0], z.two[1][0], z.two[2][0], l[0], z.one[0][1], z.one[1][1], z.two[0][1], z.two[1][1], z.two[2][1], l[1]); };
    let net = (6, 8); let f = |n: &str, s: Share| show(n, &firm(&p, s, e, up, net, 1)); f("all", ALL); show("dense grid", &firm(&p, ALL, e, up, (9, 12), 1)); show("top 34", &firm(&p, ALL, e, 2. * up, net, 1)); show("h^3, h^4 vertices", &plain(&p, e, up, net, 1)); show("  top 34", &plain(&p, e, 2. * up, net, 1));
    let no = Share { cut: [0.; 2], m: 0., wt: 0., ws: 0., matter: 0. }; f("  R spin 2", Share { cut: [1., 0.], ..no }); f("  R scalar", Share { cut: [0., 1.], ..no }); f("  m", Share { m: 1., ..no }); f("  w_T - w", Share { wt: 1., ..no }); f("  w_S - w", Share { ws: 1., ..no }); f("  field regulators", Share { matter: 1., ..no });
}
