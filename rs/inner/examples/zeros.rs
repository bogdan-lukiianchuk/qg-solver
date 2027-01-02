//! Zeros of the fluctuation propagator without the regulator at Euclidean momenta on the shipped solutions (docs/next_steps.md, 6): kappa_T = m + w_T z + D z^2 and kappa_S = m - w_S z / 2 - (3/2) C z^2, z = p^2 / k^2.
//! cargo run --release --example zeros -- data/own80.txt [--top 80]
//! Only sign changes on the half-axis z >= 0, nothing is continued. Zeros at complex and timelike z cannot be taken from the Taylor series of C and D at z = 0: orders 1, 2 and 3 place the spin 2 pair of D(0) = 1 at Im z = 0.19, 0.16 and 0.09.
use inner::state::State;
fn main() {
    let a: Vec<String> = std::env::args().collect(); let top: f64 = a.iter().position(|x| x == "--top").map_or(80., |i| a[i + 1].parse().unwrap()); let n = 8000; let at = |j: usize| top * (j as f64 / n as f64).powi(3);
    for l in std::fs::read_to_string(&a[1]).unwrap().lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        let s = State::read(l); print!("D(0) {:.3}, m {:+.4}, eta_h {:+.3}", s.cd(0.)[1][0], s.m, s.eta);
        for (i, name) in ["spin 2", "scalar"].iter().enumerate() {
            let f = |z: f64| s.bare(z)[i]; let mut real = vec![]; for j in (0..n).filter(|j| f(at(*j)) * f(at(j + 1)) < 0.) { let (mut a, mut b) = (at(j), at(j + 1)); let fa = f(a); for _ in 0..60 { let m = 0.5 * (a + b); if f(m) * fa > 0. { a = m } else { b = m } } real.push(format!("p = {:.4}k", a.sqrt())); }
            print!(" | {name}: {}", if real.is_empty() { "no zero".into() } else { real.join(", ") });
        }
        println!();
    }
}
