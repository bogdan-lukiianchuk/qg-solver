// Comparison of descent paths at equal w: paths w,w,... reference.path path.path ... Prints for the reference the TT margin (flow::Y::margin), C and D at p / k = 0; 1; 3 and w k^2, for the others the difference from it, the margin as a ratio.
// Between the records everything is taken as a polynomial of degree 3 in ln w, from the record with the smallest w: before it w does not grow.
use loops::flow::*;
const NAMES: [&str; 8] = ["margin", "C(0)", "D(0)", "w k^2", "C(1)", "D(1)", "C(3)", "D(3)"];
/// ln w and the quantities; the margin as a logarithm.
fn load(f: &str) -> Vec<(f64, [f64; 8])> {
    let num = |s: &str| -> Vec<f64> { s.trim().split(',').map(|x| x.parse().unwrap()).collect() };
    let v: Vec<(f64, [f64; 8])> = std::fs::read_to_string(f).unwrap().lines().map(|l| { let q: Vec<&str> = l.split(' ').collect(); let t: f64 = q[0].parse().unwrap(); let y = Y { p: num(q[4]), w: q[1].parse().unwrap(), c: num(q[2]), d: num(q[3]), g: vec![] }; let x = y.state(); (y.w.ln(), [y.margin().0.ln(), y.c[0], y.d[0], y.w * (-2. * t).exp(), x.c.at(1.), x.d.at(1.), x.c.at(9.), x.d.at(9.)]) }).collect();
    let low = (0..v.len()).min_by(|a, b| v[*a].0.total_cmp(&v[*b].0)).unwrap(); v[low..].to_vec()
}
fn at(v: &[(f64, [f64; 8])], x: f64) -> Option<[f64; 8]> {
    let j = v.iter().position(|v| v.0 > x)?; if j == 0 || v.len() < 4 { return None; } let j = j.clamp(2, v.len() - 2); let near = &v[j - 2..j + 2];
    let k: Vec<f64> = (0..4).map(|i| (0..4).filter(|n| *n != i).map(|n| (x - near[n].0) / (near[i].0 - near[n].0)).product()).collect(); Some(std::array::from_fn(|m| near.iter().zip(&k).map(|(v, k)| k * v.1[m]).sum()))
}
fn main() {
    let a: Vec<String> = std::env::args().collect(); let star = load(&a[2]); let all: Vec<_> = a[3..].iter().map(|f| (f, load(f))).collect(); for (f, v) in std::iter::once((&a[2], &star)).chain(all.iter().map(|(f, v)| (*f, v))) { println!("{f}: last w {:.3}", v[v.len() - 1].0.exp()); }
    for w in a[1].split(',') { let x = w.parse::<f64>().unwrap().ln(); let Some(s) = at(&star, x) else { println!("w {w}: the reference does not reach it"); continue; }; println!("w {w}: {}", (0..8).map(|i| format!("{} {:.6e}", NAMES[i], if i == 0 { s[0].exp() } else { s[i] })).collect::<Vec<_>>().join("; "));
        for (f, v) in &all { match at(v, x) { None => println!("  {f}: does not reach"), Some(o) => println!("  {f}: {}", (0..8).map(|i| if i == 0 { format!("margin x{:.4}", (o[0] - s[0]).exp()) } else { format!("{} {:+.1e}", NAMES[i], o[i] - s[i]) }).collect::<Vec<_>>().join("; ")) } } }
}
