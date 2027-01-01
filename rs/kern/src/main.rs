//! Tables for rs/descent without Python: wave kernels (geom_<p>.bin), sphere kernels (sph_<b>.bin), table of constants (const.txt).
use kern::{consts, sphere, wave};
use std::path::PathBuf;

fn main() {
    let a: Vec<String> = std::env::args().collect(); let g = |k: &str, d: &str| a.iter().position(|x| x == k).map_or(d.to_string(), |i| a[i + 1].clone());
    let nt: usize = g("--threads", "6").parse().unwrap(); let out = PathBuf::from(g("--out", ".")); let t = std::time::Instant::now();
    match a.get(1).map(|s| s.as_str()) {
        Some("geom") => { std::fs::create_dir_all(&out).unwrap(); let dens: f64 = g("--dens", "1").parse().unwrap(); for s in g("--ps", "").split(',') { let p: f64 = s.parse().unwrap(); let f = out.join(format!("geom_{p:?}.bin")); if g("--force", "0") != "1" { if let Some(n) = wave::ready(&f, p, dens) { if n { println!("{} already exists; to redo - with --force 1", f.display()); continue; } panic!("{} exists, but with a different grid: another folder or --force 1", f.display()); } } let n = wave::geom(&f, p, dens, nt); println!("p = {p:?}: {n} points, {:.1} s", t.elapsed().as_secs_f64()); } }
        Some("sph") => { let (b, c, nq): (f64, f64, usize) = (g("--b", "-999").parse().unwrap(), g("--c", "0").parse().unwrap(), g("--nq", &sphere::NQ.to_string()).parse().unwrap()); let f = PathBuf::from(g("--file", "")); let f = if f.as_os_str().is_empty() { std::fs::create_dir_all(&out).unwrap(); out.join(if c == 0. { format!("sph_{b:.0}.bin") } else { format!("sph_{b:.0}_c{c}.bin") }) } else { f }; let n = sphere::sph(&f, b, c, nq, nt); println!("{}: {n} points, {:.1} s", f.display(), t.elapsed().as_secs_f64()); }
        Some("const") => {
            let list = |s: String| -> Vec<f64> { s.split(',').map(|x| x.parse().unwrap()).collect() }; let ps = g("--ps", ""); let ps = if ps.is_empty() { consts::PS12.to_vec() } else { list(ps) }; assert!(ps.windows(2).all(|w| w[0] < w[1]), "nodes in increasing order");
            let mats: Vec<_> = g("--mat", "24=4,12,24;22.5=4,12,22.5;p0=4,12,24").split(';').map(|x| { let (k, v) = x.split_once('=').unwrap(); (k.to_string(), <[f64; 3]>::try_from(list(v.to_string())).unwrap()) }).collect();
            let from = g("--from", ""); let from = if from.is_empty() { String::new() } else { std::fs::read_to_string(from).unwrap() }; std::fs::create_dir_all(&out).unwrap();
            let text = consts::table(&ps, g("--b", "-999").parse().unwrap(), &list(g("--reg", "1,2")), g("--nb", "9").parse().unwrap(), &mats, &from, g("--rawlow", "1") == "1"); let t = out.join(format!("const.{}.tmp", std::process::id())); std::fs::write(&t, text).unwrap(); std::fs::rename(t, out.join("const.txt")).unwrap();
        }
        _ => println!("kern geom --out folder --ps 0.5,0.65 [--dens 1] [--force 1] [--threads 6]\nkern sph --out folder [--b -999] [--c 0] [--nq 54] [--file name]\nkern const --out folder [--ps ...] [--b -999] [--reg 1,2] [--nb 9] [--mat name=scalars,vectors,Diracs;...] [--from const.txt] [--rawlow 1]"),
    }
}
