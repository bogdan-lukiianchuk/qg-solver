//! Time of the coupling loops: pace state nodes a are the direction grids and Table::run of psi and phi, in thread-seconds, and the answers themselves (for cross-checking versions).
use psicurv::{drive::etas, set, swift::Table, trace::Kind};
fn main() {
    let v: Vec<String> = std::env::args().collect(); let ls = [0.1, 0.25, 0.45, 0.65, 0.85, 1.05, 1.45, 2.05]; let e = etas(&v[1]);
    for (kind, id) in [(Kind::Dirac, 1), (Kind::Scalar, 0)] {
        let t = std::time::Instant::now(); let g = Table::grid(kind, false, 2); let made = t.elapsed().as_secs_f64(); let mut p = set::load(&v[1], &set::nodes(&set::text(&v[2])), v[3].parse().unwrap()); p.eta = e[id];
        let t = std::time::Instant::now(); let o = g.run(&p, [0.7, -1.3], &ls, 2); println!("{} grids {:.2} s, run {:.2} s (two threads)", if id == 1 { "psi" } else { "phi" }, made, t.elapsed().as_secs_f64()); for (l, o) in ls.iter().zip(o) { println!("{l} {}", o.map(|x| format!("{x:.15e}")).join(" ")); }
    }
}
