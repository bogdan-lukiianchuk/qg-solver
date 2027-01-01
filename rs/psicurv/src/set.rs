//! Five s = 0 points from the folder: states *.st, dimensions *.st.eta, nodes ps58.txt and const25.txt.
use crate::{drive, point::*};
pub fn nodes(t: &str) -> Vec<f64> { let v = drive::numbers(t.lines().find(|l| l.starts_with("PS")).unwrap_or(t)); if v[0] == 0. { v } else { std::iter::once(0.).chain(v).collect() } }
pub fn text(f: &str) -> String { std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{f}: {e}")) }
pub fn load(f: &str, ps: &[f64], a: f64) -> Point { read(text(f).lines().next().unwrap(), ps, a) }
/// Name, state (eta in the ψ regulator is zero), dimensions of phi, ψ, A.
pub fn five(dir: &str) -> Vec<(&'static str, Point, [f64; 3])> {
    let (p58, p51) = (nodes(&text(&format!("{dir}/ps58.txt"))), nodes(&text(&format!("{dir}/const25.txt"))));
    [("V1_1", 1.), ("W13_0", 1.3), ("W15_0", 1.5), ("V2_1", 2.), ("QQ_1", 2.5)].into_iter().map(|(f, a)| { let n = format!("{dir}/{f}.st"); (f, load(&n, if a == 2.5 { &p51 } else { &p58 }, a), drive::etas(&n)) }).collect()
}
