//! Couplings of order R in the exchange (a vertex with one h) on fluct solutions: contribution to y'/y without the tails, that is, without two h in one vertex: those enter f(z) (bin/direct).
//! single cut|full file lines w [z of the coupling in the loop] [fine or -]; the whole vertex is bin/vertex. cut: the rate of the graviton line is from the regulator only, full: the whole line together with the vertices on the wave; w is t or s, as in curv.
use psicurv::{flow::*, form::*, own::Own, phi, point::*, set, settle::*, swift::*, trace::Kind};
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let full = match v[0].as_str() { "cut" => false, "full" => true, x => panic!("rate cut or full, not {x}") }; let text = set::text(&v[1]); let lines: Vec<&str> = text.lines().collect(); let at: f64 = v.get(4).map_or(1., |x| x.parse().unwrap()); let fine = v.get(5).is_some_and(|x| x == "fine");
    let ((ts, tp), g) = std::thread::scope(|s| { let g = s.spawn(|| Grids::new(8, 6)); ((Table::grid(Kind::Scalar, fine, 2), Table::grid(Kind::Dirac, fine, 2)), g.join().unwrap()) });
    let none: Pair = [Form(vec![0.]), Form(vec![0.])]; let far = |k: usize| move |z: f64| if k == 0 { 1. } else { 1. / (1. + z) };
    for i in v[2].split(',') { let (mut o, a) = Own::read(lines[i.parse::<usize>().unwrap()]); o.full = full; let (d0, w, eh) = (o.cd(0.)[1][0], if v[3] == "s" { o.ws } else { o.wt }, o.eta); let p = o.point(a, w);
        let own = |kind: Kind, q: &Pair, k: usize| if kind == Kind::Scalar { phi::dimension_by(&p, q, &far(k), false) } else { slope_by(&p, q, 0., &far(k), [0.; 2], false)[0] };
        let (sp, rp, c) = std::thread::scope(|x| { let c = x.spawn(|| coef(&p, &g, 8)); let s = ts.poly(&p, &LS, 2); (s, tp.poly(&p, &LS, 2), c.join().unwrap()) });
        let [s, r] = [(Kind::Scalar, &sp), (Kind::Dirac, &rp)].map(|(kind, c)| settle(own(kind, &none, 0), c, at, false, &|q, _| own(kind, q, 0)));
        let q = Point { eta: r.eta, ..p.clone() }; let ry = yukawa(&mass(&q, &c, 8, [r.q[0].at(at), r.q[1].at(at)], r.eta));
        let all = |s: &Pair, r: &Pair, k: usize| -> [f64; 3] { let e = own(Kind::Scalar, s, k); let q = slope_by(&p, r, e, &far(k), [0.; 2], false); [e, q[0], q[1]] }; let base = all(&none, &none, 0);
        println!("D(0) {d0:.2}, eta_h {eh:.4}: without couplings eta_phi {:+.4} eta_ψ {:+.4} y'/y {:+.4}; shares {:.2} {:.2}", base[0], base[1], base[2], s.share, r.share); let z = [0., 0.2, 0.5, 1., 2., 4.];
        for (n, f) in [("sigma", &s), ("rho", &r)] { println!("  {n} at z = 0; 0.2; 0.5; 1; 2; 4: {:.3?} {:.3?}; residuals {:.0e} {:.0e}", z.map(|z| f.q[0].at(z)), z.map(|z| f.q[1].at(z)), f.worst[0], f.worst[1]); }
        for k in [0, 1] { let d = |x: [f64; 3]| x[2] - base[2]; let y = Point { eta: r.eta, ..p.clone() }; let leg = [0, 1].map(|m| ry * yukawa_leg(&y, &r.q, &|z| far(k)(z) / if m == 1 { 1. } else { far(k)(z) }, 8)); let (es, er, both) = (d(all(&s.q, &none, k)), d(all(&none, &r.q, k)), d(all(&s.q, &r.q, k)));
            println!("  {}: sigma {es:+.4}, rho {er:+.4}, both {both:+.4}; rho_y {ry:+.3} gives {:+.4}; together {:+.4}", ["without fall-off", "with fall-off"][k], leg[1], both + leg[1]); let _ = leg[0]; } }
}
