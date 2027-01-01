// S_C(0) and S_D(0) of gravitons and ghosts at C = D = 0 at the far end of the descent (without matter 4 and 292). 1) the regulator W0 a e^{-z^2} is frozen, w -> inf: limit -30 and 648; 2) the regulator goes together with w: Y = 4 rho - 2 z rho' (w does not run) and Y = 2 rho - 2 z rho' (w k^2 is constant).
use loops::{func::*, sum::*, zero::full};
fn main() { let flat = |w: f64, reg: f64| State { s: 0., m: 0., w, c: Fun::constant(0.), d: Fun::constant(0.), reg };
    let show = |s: String, x: &State, by: &State, g: f64| { let r = x.with(by, [1., g], 0., 60.); let [c, d] = full(&r, x); println!("{s}: S_C {:.3}, S_D {:.3}", c - 4., d - 292.); };
    for a in [1., 1.7, 2., 2.5] { for w in [3., 30., 100., 300., 1000.] { show(format!("a {a}, frozen, w {w}"), &flat(w, a), &flat(0.02, a), 0.); } for (g, s) in [(0., "4 rho"), (-2., "2 rho")] { show(format!("a {a}, own, Y = {s} - 2 z rho'"), &flat(1., a), &flat(1., a), g); } } }
