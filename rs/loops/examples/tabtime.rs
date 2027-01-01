//! Time to build the sum::Table tables in one thread and cross-check with the old code: tabtime DIR write - with the old code, then tabtime DIR check - with the new one. The largest difference as a fraction of the number of the row is printed.
//! No table in the directory, or its check line differs from the new code by more than 1e-9 - an error and return code 1; the directory is not changed during the check. The same with --features cubes, but into its own directory.
use loops::sum::*;
fn main() {
    let a: Vec<String> = std::env::args().collect(); let write = match a.get(2).map(String::as_str) { Some("write") => true, Some("check") => false, _ => panic!("tabtime DIR write|check") }; let mut bad = false;
    for (p, wave, ib, dens) in [(0.4, 1, 0., 0.5), (0.4, 0, 4. / -998., 0.35), (2., 1, 4. / -998., 0.4), (2.6, 1, -0.2, 0.3), (2., 0, -0.2, 0.25)] {
        let t0 = std::time::Instant::now(); let t = Table::new(p, wave, ib, dens, 1); let s = t0.elapsed().as_secs_f64(); let n = t.at.len() * t.nd;
        let far = if write { Table::cached(&a[1], p, wave, ib, dens, 1); match Table::stored(&a[1], p, wave, ib, dens) { Some(o) if t.differ(&o) == 0. => "written".to_string(), _ => { bad = true; "NOT WRITTEN: the directory is unavailable or holds a table of other code".to_string() } } } else { match Table::stored(&a[1], p, wave, ib, dens) { Some(o) => { let d = t.differ(&o); bad |= !(d < 1e-9); format!("difference {d:.1e}") } None => { bad = true; "REFERENCE NOT ACCEPTED".to_string() } } };
        println!("p {p} wave {wave} ib {ib:.4}: points {n}, {s:.2} s, {:.2} ms per point; {far}", 1e3 * s / n as f64);
    }
    if bad { std::process::exit(1); }
}
