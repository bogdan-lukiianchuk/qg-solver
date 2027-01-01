//! Timing and accuracy of higgs::dress over grids: cargo run --release --example dress (from rs/higgs). The state is a smooth example with a bottleneck in the scalar, as for solutions with R = c g(z).
use higgs::{dress::*, reg::Reg, State};
use std::time::Instant;
fn main() {
    let zero = |_: f64| (0., 0.); let st = State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: 1., frozen: false }; let g = |z: f64| (-z * z).exp();
    let leg = |two: bool, z: f64, _: f64, _: f64| if two { (0.5 * (0.025 + 0.02 * z + 1.2 * z * z / (1. + 0.05 * z)) + 0.0205 * g(z), 0.0205 * g(z) * (4. + 4. * z * z)) } else { (0.5 * (0.025 - 0.01 * z - 0.03 * z * z) - 0.04 * g(z), -0.04 * g(z) * (4. + 4. * z * z)) };
    let reg = Reg::gauss(1.); let mut best = None; for (n, nr, na) in [(8, 14, 48), (4, 8, 24), (4, 8, 16), (4, 6, 16), (4, 6, 12), (4, 5, 12), (4, 6, 10), (3, 6, 12), (2, 6, 12)] {
        let t = Instant::now(); let d = Dress::new(n, false, nr, na); let a = t.elapsed(); let t = Instant::now(); let s = d.shift(&reg, &MIX, f64::INFINITY); let b = t.elapsed(); let t = Instant::now(); let o = d.full(&st, &reg, &leg, &s).unwrap(); let c = t.elapsed(); let r = *best.get_or_insert(o.yuk);
        println!("{n} {nr} {na}: y'/y {:+.8}, error {:+.1e}; geometry {:.1} ms, shift {:.2} ms, eta {:.2} ms", o.yuk, o.yuk - r, a.as_secs_f64() * 1e3, b.as_secs_f64() * 1e3, c.as_secs_f64() * 1e3);
    }
}
