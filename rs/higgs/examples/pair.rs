//! Timing and accuracy of higgs::pair over grids: cargo run --release --example pair (from rs/higgs). The state is a smooth example with constant C and D at large z and a bottleneck in the scalar.
use higgs::{pair::*, reg::Reg, Eta};
use std::time::Instant;
fn main() {
    let g = |z: f64| (-z * z).exp(); let leg = |two: bool, z: f64| 1. / if two { 0.5 * (0.025 + 0.02 * z + 0.8 * z * z + 0.4 * z * z / (1. + z)) + 0.0205 * g(z) } else { 0.5 * (0.025 - 0.01 * z - 0.03 * z * z) - 0.04 * g(z) };
    for (nq, nl, na) in [(16, 32, 24), (12, 16, 12), (12, 12, 10), (10, 12, 8)] { let t = Instant::now(); let p = Pair::new(&Reg::gauss(1.), nq, nl, na); let a = t.elapsed(); let t = Instant::now(); let o = p.run(&leg, &Eta::default()); println!("{nq} {nl} {na}: eta {:+.7} {:+.7} {:+.7}, direct contribution {:+.7}; kernel {:.0} ms, state {:.2} ms", o.eta.phi, o.eta.psi, o.eta.a, o.yuk, a.as_secs_f64() * 1e3, t.elapsed().as_secs_f64() * 1e3); }
}
