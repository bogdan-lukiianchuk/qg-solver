//! Pure Einstein action (C = D = 0): sources rho1, rho2 at l = 0 per unit of 1/w.
use psicurv::{flow::*, point::*}; use loops::func::Fun;
fn main() { let g = Grids::new(8, 6); for a in [0.5, 1., 2.] { for w in [0.1, 1., 10.] { let p = Point { w, a, c: Fun::constant(0.), d: Fun::constant(0.), eta: 0., hold: None, own: None, lift: [[0.; 3]; 2] }; let c = coef(&p, &g, 8); println!("a {a} w {w}: w B1 {:.5} w B2 {:.5} w Z' {:.5} w dZ {:.5}", w * c.b1[0][0], w * c.b2[0][0], w * c.z1[0][0], w * c.z[0][0]); } } }
