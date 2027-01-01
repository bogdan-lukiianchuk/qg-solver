//! Convergence of the sources B(z): nodes file n threads nr,na nr,na ... - at each node z the combination y - ψ - phi/2 (with the vertex weight) for spin 2 and scalar; on top the contribution of the hh vertices at the same dimensions (near the solution with D(0) = 1).
use psicurv::{direct::*, own::Own};
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let nt: usize = v[2].parse().unwrap(); let text = std::fs::read_to_string(&v[0]).unwrap(); let (o, a) = Own::cubed(text.lines().next().unwrap().trim()); let w = o.wt; let p = o.point(a, w);
    for z in [0.05, 0.2, 0.5, 0.8, 1., 1.2, 1.5, 2., 3., 5., 10., 40.] { let g = line(&p, z, Rate::Full); println!("z {z}: 1/K {:+.3} {:+.3}, d {:+.3} {:+.3}", g[0].0, g[1].0, g[0].1, g[1].1); }
    let t: Vec<Source> = v[3..].iter().map(|s| { let k: Vec<usize> = s.split(',').map(|x| x.parse().unwrap()).collect(); Source::new(&[p.clone()], &[0.1], Rate::Full, v[1].parse().unwrap(), (k[0], k[1]), nt, None).remove(0) }).collect();
    let eh = p.own.as_ref().unwrap().eta; let e = [0.176, -0.217]; let dims = [e[1] + 0.5 * e[0] + 0.0025 + eh, e[1] + eh, e[0] + eh]; for (s, k) in t.iter().zip(&v[3..]) { let f = s.solved(dims); let x = close(&p, Rate::Full, &|z| f.at(z)); println!("{k}: hh vertices {:+.6}; y {:+.6}, ψ {:+.6}, phi {:+.6}", x[0] - x[1] - 0.5 * x[2], x[0], -x[1], -x[2]); }
    println!("{:>9} {}", "z", v[3..].iter().map(|s| format!("{s:>23}")).collect::<String>());
    for n in 0..t[0].z.len() { print!("{:9.4}", t[0].z[n]); for s in &t { let m = |i: usize| { let b = s.b[n][i]; b[0] - b[1] - 0.5 * b[2] }; print!("  {:+.6} {:+.6}", m(0), m(1)); } println!(); }
}
