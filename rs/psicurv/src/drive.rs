//! Reading of points and nodes from files and the matter added term to u, M_F, S_C, S_D: [u, M_F, S_C(0), S_C(p..), S_D(0), S_D(p..)] without pole, nodes p - line P2 of the constants file. The point with an added term is solved by solver.rs.
pub fn numbers(s: &str) -> Vec<f64> { s.split(|c: char| c == ',' || c.is_whitespace()).filter(|x| !x.is_empty() && *x != "PS" && *x != "P2").map(|x| x.parse().unwrap_or_else(|_| panic!("not a number: {x}"))).collect() }
pub fn state(path: &str) -> Vec<f64> { let t = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}")); numbers(t.lines().next().unwrap().split_whitespace().nth(1).unwrap()) }
/// Dimensions of phi, ψ, A next to the state.
pub fn etas(path: &str) -> [f64; 3] { let t = std::fs::read_to_string(format!("{path}.eta")).unwrap_or_else(|e| panic!("{path}.eta: {e}")); numbers(t.lines().next().unwrap())[1..4].try_into().unwrap() }
/// Nodes p^2 without zero - line P2 of const.txt in the folder dir.
pub fn nodes(dir: &str) -> Vec<f64> { let f = format!("{dir}/const.txt"); let t = std::fs::read_to_string(&f).unwrap_or_else(|e| panic!("{f}: {e}")); numbers(t.lines().find(|l| l.starts_with("P2 ")).expect("no line P2")) }
/// Label of the pull scheme in the point file; change it when its equations change: t and couplings of the previous version are not usable.
pub const PULL: &str = "pull2";
pub fn scheme(text: &str) -> &str { text.lines().find_map(|r| r.strip_prefix("scheme ")).map_or("-", |r| r.trim()) }
/// Response tables at all ps: [momentum][S_C, S_D]. They do not depend on the state, eta or the couplings themselves, so each is built once per process; building costs about two direct responses.
type Tables = std::sync::Arc<Vec<[crate::trace::table::Table; 2]>>;
fn tables(kind: crate::trace::Kind, a: f64, ps: &[f64], dens: f64, pull: bool) -> Tables {
    use std::sync::Mutex; type Key = (crate::trace::Kind, u64, u64, bool, Vec<u64>); static KEPT: Mutex<Vec<(Key, Tables)>> = Mutex::new(vec![]);
    let key: Key = (kind, a.to_bits(), dens.to_bits(), pull, ps.iter().map(|p| p.to_bits()).collect()); if let Some((_, t)) = KEPT.lock().unwrap().iter().find(|x| x.0 == key) { return t.clone(); }
    let t: Tables = loops::quick::spread(ps.len(), 2, |i| [1, 0].map(|w| crate::trace::table::Table::new(ps[i], w, kind, a, dens, pull))).into(); KEPT.lock().unwrap().push((key, t.clone())); t
}
/// Response of matter to couplings: values [S_C, S_D] at z nodes without pole, between them - linear in ln(z + 0.05); beyond the last node - by the power with which it decayed between the last two.
pub struct Resp { pub z: Vec<f64>, pub v: Vec<[[f64; 6]; 2]>, pub mf: f64 }
impl Resp {
    pub fn new(kind: crate::trace::Kind, count: f64, a: f64, eta: f64, ps: &[f64], dens: f64, forms: Option<&[crate::form::Form; 2]>, pull: bool) -> Resp { use crate::trace::*; let tabs = forms.map(|_| tables(kind, a, ps, dens, pull)); let pull = if pull { forms.map(|f| f[0].pull(eta)) } else { None }; let mf = count * pull.as_ref().map_or_else(|| mass(kind, a, eta, forms.map(|f| &f[0])), |b| mass_pull(kind, a, b)); Resp { mf, z: ps.iter().map(|p| p * p).collect(), v: loops::quick::spread(ps.len(), 2, |i| { let p = &ps[i]; let one = |w: usize| match (&tabs, forms) { (Some(t), Some(f)) => t[i][1 - w].at(eta, f, pull.as_ref()), _ => response(*p, w, kind, a, eta, dens, forms, pull.as_ref()) }; let mut o = [one(1), one(0)]; for (o, pole) in o.iter_mut().zip([2., -10.]) { for x in o.iter_mut() { *x *= count; } o[1] -= pole * mf / (p * p); } o }) } }
    /// Added term to S_C (w = 0) or S_D (w = 1) at couplings c.
    pub fn at(&self, w: usize, z: f64, c: [f64; 2]) -> f64 { let ax = |z: f64| (z + 0.05).ln(); let n = self.z.len(); let m = [0., c[0], c[1], c[0] * c[0], c[0] * c[1], c[1] * c[1]]; let val = |i: usize| -> f64 { (0..6).map(|k| m[k] * self.v[i][w][k]).sum() }; if z <= self.z[0] { return val(0); } if z >= self.z[n - 1] { return (0..6).map(|k| { let (a, b) = (self.v[n - 2][w][k], self.v[n - 1][w][k]); let q = if a * b > 0. { ((a / b).ln() / (self.z[n - 1] / self.z[n - 2]).ln()).clamp(0., 3.) } else { 1. }; m[k] * b * (self.z[n - 1] / z).powf(q) }).sum(); } let i = self.z.partition_point(|x| *x <= z) - 1; let t = (ax(z) - ax(self.z[i])) / (ax(self.z[i + 1]) - ax(self.z[i])); val(i) * (1. - t) + val(i + 1) * t }
    /// base + k x response; c(z) - couplings at curvature momentum z.
    pub fn add(&self, base: &[f64], p2: &[f64], k: f64, mf: f64, c: &dyn Fn(f64) -> [f64; 2]) -> Vec<f64> { let n = p2.len(); assert_eq!(base.len(), 4 + 2 * n, "added term is not from these nodes"); let mut o = base.to_vec(); o[1] += k * mf; o[2] += k * self.at(0, 0., c(0.)); o[3 + n] += k * self.at(1, 0., c(0.)); for (i, z) in p2.iter().enumerate() { o[3 + i] += k * self.at(0, *z, c(*z)); o[4 + n + i] += k * self.at(1, *z, c(*z)); } o }
}
