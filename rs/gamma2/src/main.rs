#[allow(dead_code)]
mod data;
#[allow(dead_code)]
mod diag;
#[allow(dead_code)]
mod cut;
#[allow(dead_code)]
#[path = "../../soft/src/func.rs"]
mod func;
#[allow(dead_code)]
#[path = "../../soft/src/geo.rs"]
mod geo;
#[allow(dead_code)]
mod heat;
mod kernel;
mod num;
#[allow(dead_code)]
mod poly;
#[allow(dead_code)]
#[path = "../../soft/src/vert.rs"]
mod vert;
mod quick;
mod spin;
#[allow(dead_code)]
mod total;
#[allow(dead_code)]
mod tri;
#[allow(dead_code)]
mod verts;
#[allow(dead_code)]
mod w2;
#[cfg(test)]
mod checks;

fn opt(a: &[String], k: &str, d: &str) -> String { a.iter().position(|x| x == k).and_then(|i| a.get(i + 1)).cloned().unwrap_or(d.into()) }
fn main() {
    let a: Vec<String> = std::env::args().collect(); let g = |k: &str, d: &str| opt(&a, k, d); let pr = kernel::Prec { nx: g("--nx", "12").parse().unwrap(), nf: g("--nf", "24").parse().unwrap(), slow: g("--slow", "0") == "1", all: g("--all", "0") == "1" }; let nt: usize = g("--threads", "2").parse().unwrap();
    let fs: Vec<spin::Field> = g("--fields", "s").chars().map(|c| match c { 's' => spin::Field::Scalar, 'w' => spin::Field::Weyl, _ => spin::Field::Vec1 }).collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("ker") => { let t: Vec<f64> = g("--tau", "0.01,0.1,0.5,2,10,100").split(',').map(|x| x.parse().unwrap()).collect(); let t0 = std::time::Instant::now(); let k: Vec<_> = kernel::table(&t, pr, nt, &fs).into_iter().map(|k| k[0]).collect(); let f = |x: &[f64]| x.iter().map(|x| format!("{x:+.9e}")).collect::<Vec<_>>().join(" ");
            for (t, k) in t.iter().zip(&k) { println!("tau = {t}\n  loop   {}\n  W2      {}\n  remainder {}\n  ln p^2  {}", f(&k.full), f(&k.w2), f(&std::array::from_fn::<f64, 5, _>(|i| k.rest(i))), f(&k.log)); } eprintln!("{:.2} s", t0.elapsed().as_secs_f64()); }
        Some("large") => { // k = sum tau^j (a_j ln tau + b_j), j = 2 .. -3, over 12 points
            let t: Vec<f64> = (0..12).map(|i| 20. * 1.35f64.powi(i)).collect(); let k: Vec<_> = kernel::table(&t, pr, nt, &fs).into_iter().map(|k| k[0]).collect();
            for (name, f) in [("loop", 0), ("W2", 1), ("remainder", 2)] { for ch in 0..3 {
                let mut m: Vec<Vec<f64>> = t.iter().map(|t| (0..12).map(|j| t.powi(2 - j / 2 - 2) * if j % 2 == 0 { t.ln() } else { 1. }).collect()).collect(); let mut y: Vec<f64> = k.iter().zip(&t).map(|(k, t)| [k.full[ch], k.w2[ch], k.rest(ch)][f] / t / t).collect(); func::solve(&mut m, &mut y);
                let mut m2: Vec<Vec<f64>> = t[..3].iter().map(|t| (0..3).map(|j| t.powi(2 - j)).collect()).collect(); let mut z: Vec<f64> = k[..3].iter().map(|k| if f < 2 { k.log[ch] } else { 0. }).collect(); func::solve(&mut m2, &mut z);
                println!("{name:8} channel {ch}: at ln tau {:+.8} {:+.8} {:+.8}; constants {:+.8} {:+.8} {:+.8}; of them at ln p^2 local {:+.8} {:+.8} {:+.8}; zero momentum {:+.8}", y[0], y[2], y[4], y[1], y[3], y[5], z[0], z[1], z[2], k[0].zero[ch] / t[0]); } } }
        Some("circle") => circle(&g("--set", "qd_210"), g("--deg", "12").parse().unwrap(), pr, nt, &a),
        Some("bench") => { // where the time goes: one point (tau, angle), one thread
            let t = |n: usize, f: &mut dyn FnMut()| { let t0 = std::time::Instant::now(); for _ in 0..n { f(); } t0.elapsed().as_secs_f64() / n as f64 * 1e3 }; use std::hint::black_box as bb;
            for (name, slow) in [("direct calculation, 3 parameters", true), ("fast calculation", false)] { if slow && g("--fields", "s") != "s" { continue; } let p = kernel::Prec { slow, ..pr }; println!("four legs, {name}: {:.2} ms per point", t(if slow { 2 } else { 10 }, &mut || { bb(kernel::point(1.7, 0.8, p, &fs)); })); }
            println!("of which: {}", kernel::profile(1.7, 0.8, pr, &fs)); let (pl, w2) = (tri::plan(), w2::W2::new(7)); println!("three legs: {:.2} ms per point", t(20, &mut || { bb(tri::cell(1.7, 0.8, &[-3., 0.], pr.nf, &pl, &w2, &fs)); }));
            let c = tri::cell(1.7, 0.8, &[-3., 0.], pr.nf, &pl, &w2, &fs); let d = data::Data::read("qd_210", 12); println!("triangle assembly: {:.4} ms per point and p^2", t(500, &mut || { bb(tri::sum3(&c, &d, num::c(10., 5.), 0, &pl)); }));
            println!("whole circle geometry (per 6, na 14), {nt} threads: {:.1} s", t(1, &mut || { bb(total::Grid::build(&total::nodes(1e-3, 3e4, 6), &[-3., 0.], pr, 14, nt, &fs)); }) / 1e3); }
        Some("prof") => { use std::hint::black_box as bb; let t = |n: usize, f: &mut dyn FnMut()| { let t0 = std::time::Instant::now(); for _ in 0..n { f(); } t0.elapsed().as_secs_f64() / n as f64 * 1e6 };
            let k = [[1., 0.], [-1., 0.], [0.35, 0.62], [-0.35, -0.62]]; let h = |a: f64, b: f64, c: f64, d: f64| -> geo::M4 { let mut m = [0.; 16]; m[0] = a; m[5] = b; m[1] = c; m[4] = c; m[10] = d; m[15] = d; m }; let hs = [h(0., 1., 0., -0.5), h(0., 1., 0., -0.5), h(0.7, -0.4, 0.5, 0.9), h(0.7, -0.4, 0.5, 0.9)];
            let p: Vec<spin::Prep> = (0..40).map(|_| spin::Prep::new(&k, &hs)).collect(); let cs: Vec<quick::Combo> = (0..40).map(|i| quick::Combo { ch: [0, 0, 0, 0, 0, 1, 2, 2][i % 8], w: 0.2, pol: [(i / 8) as u8, (i / 8) as u8, 10 + (i % 8) as u8, 10 + (i % 8) as u8] }).collect();
            println!("per 40 combinations: geometry {:.0}, Weyl {:.0}, vector {:.0} µs", t(50, &mut || { for _ in 0..40 { bb(spin::Prep::new(&k, &hs)); } }), t(50, &mut || { for p in &p { bb(p.weyl()); } }), t(50, &mut || { for p in &p { bb(p.vector()); } }));
            for f in spin::ALL { println!("{f:?}: vertices and products {:.0} µs", t(50, &mut || { bb(quick::all(&p, &[f], &cs, 5, &k)); })); }
            let w = w2::W2::new(15); println!("W2: {:.1} µs", t(2000, &mut || { bb(w.parts2(k.map(|x| [x[0], x[1], 0., 0.]), &hs, 0.3)); })); println!("monomials up to degree 4: {:?}", poly::tab().upto); }
        Some("axis") => { use tri::Fun; let gr = total::Grid::build(&total::nodes(1e-3, 3e4, g("--per", "6").parse().unwrap()), &[-3., 0.], pr, 14, nt, &fs); let d = data::Data::read(&g("--set", "qd_210"), 12);
            struct S(f64, f64, f64, f64); impl Fun for S { fn d(&self, x: num::C) -> num::C { num::C::from(self.0) + num::C::from(self.1) / (num::ONE + x * 0.1) } fn c(&self, x: num::C) -> num::C { num::C::from(self.2) + num::C::from(self.3) / (num::ONE + x * 0.2) } }
            struct Mix<'a>(&'a dyn Fun, &'a dyn Fun); impl Fun for Mix<'_> { fn d(&self, x: num::C) -> num::C { self.0.d(x) } fn c(&self, x: num::C) -> num::C { self.1.c(x) } }
            let k = tri::Const(0.02, 0.3); let s1 = S(0.02, 0.05, 0.3, 0.); let s2 = S(0.02, 0., 0.3, 0.5); let m1 = Mix(&d, &k); let m2 = Mix(&k, &d); let xs = [0.3, 1., 2., 4., 7., 12., 20., 30., 45.];
            for (n, f) in [("D, C const", &k as &dyn Fun), ("D(p2), C const", &s1), ("D const, C(p2)", &s2), ("D of descent, C const", &m1), ("D const, C of descent", &m2), ("descent", &d)] { println!("{n}"); for (l, m, q) in [(300., 2, 2), (1000., 2, 2), (1000., 2, 3), (3000., 1, 4)] { let c = total::Cut { f, l, m, n: q };
                let v: Vec<(f64, f64)> = xs.iter().map(|x| { let (a, b) = gr.dh(&c, (*x).into(), 0)[0]; (a.re, b.re) }).collect(); let h = |pick: &dyn Fn(&(f64, f64)) -> f64| -> String { let y: Vec<f64> = v.iter().map(pick).collect(); { let a: Vec<Vec<f64>> = [1, 5, 7].iter().map(|&i| vec![1., xs[i], xs[i] * f.d(xs[i].into()).re]).collect(); let q = if n.contains("D const") || n.contains("D, C") { let b = (y[7] - y[1]) / 29.; vec![y[1] - b, b, 0.] } else { cut::lsq(&a, &[y[1], y[5], y[7]]) }; xs.iter().zip(&y).map(|(x, z)| format!("{:+.3e}", z - q[0] - q[1] * x - q[2] * x * f.d((*x).into()).re)).collect::<Vec<_>>().join(" ") + &format!(" | a, b, c = {:.3} {:.2e} {:.3}", q[0], q[1], q[2] / 2.) } }; println!("  L = {l}: sum {} | loop {}", h(&|v| v.0 + v.1), h(&|v| v.0)); } } }
        _ => eprintln!("commands: axis, ker, large, circle"),
    }
}
/// Part of dH that cannot be removed by real a + b x + c H (Planck mass, coefficient at C^2, field normalization): least squares over the points and their conjugates.
fn rest(x: &[num::C], h: &[num::C], y: &[num::C]) -> (Vec<f64>, Vec<num::C>) {
    let mut a = vec![]; let mut b = vec![]; for ((x, h), y) in x.iter().zip(h).zip(y) { a.push(vec![1., x.re, h.re]); b.push(y.re); a.push(vec![0., x.im, h.im]); b.push(y.im); }
    let q = cut::lsq(&a, &b); let r = x.iter().zip(h).zip(y).map(|((x, h), y)| *y - q[0].into() - *x * q[1] - *h * q[2]).collect(); (q, r)
}
/// Circle |x - x0| = 0.5 |x0| around the pair of poles (that part of it which does not go beyond the ray of the pair): three fields and their sum, both gauges, several cutoffs.
/// Line: scalar, Weyl, vector with ghosts, sum SM + 3 nu_R = 4 scalars + 48 Weyls + 12 vectors.
fn circle(sets: &str, deg: usize, pr: kernel::Prec, nt: usize, a: &[String]) {
    use num::*; let t0 = std::time::Instant::now(); let (per, na): (usize, usize) = (opt(a, "--per", "6").parse().unwrap(), opt(a, "--na", "14").parse().unwrap()); let gap: f64 = opt(a, "--gap", "0.1").parse().unwrap(); let (lo, hi): (f64, f64) = (opt(a, "--lo", "1e-3").parse().unwrap(), opt(a, "--hi", "3e4").parse().unwrap());
    let dir = opt(a, "--cache", concat!(env!("CARGO_MANIFEST_DIR"), "/cache")); let (gr, disk) = total::Grid::cached(&dir, lo, hi, per, &[-3., 0.], pr, na, nt, &spin::ALL); eprintln!("geometry {:.2} s{}", t0.elapsed().as_secs_f64(), if disk { " (from disk)" } else { "" });
    println!("M = 1; remainder - max |dH - a - b x - c H| over the circle points up to the ray of the pair; columns: scalar, Weyl, vector, sum SM + 3 nu_R");
    let mix = |v: &[C]| -> [C; 4] { let u = v[2] - v[0] * 2.; [v[0], v[1], u, v[0] * 4. + v[1] * 48. + u * 12.] }; let mx = |v: &[C]| v.iter().map(|y| y.abs()).fold(0., f64::max);
    for set in sets.split(',') { let d = data::Data::read(set, deg); let x0 = d.pair().unwrap(); let gmin = (0..720).map(|i| d.h(x0 + x0 * polar(0.5, PI * i as f64 / 360.)).abs()).fold(9., f64::min);
        let pts: Vec<C> = (0..36).map(|i| x0 + x0 * polar(0.5, PI * (i as f64 + 0.5) / 18.)).filter(|x| x.arg() < x0.arg() - gap && x.arg() > -0.3).collect(); let hs: Vec<C> = pts.iter().map(|x| d.h(*x)).collect();
        println!("== {set}: x0 = {:.2} e^({:.3}i), min|H| on the circle {gmin:.3}, on the {} points taken {:.3}", x0.abs(), x0.arg(), pts.len(), hs.iter().map(|h| h.abs()).fold(9., f64::min));
        for (l, m, n) in [(1000., 2, 2), (1000., 2, 3), (3000., 1, 4)] { let f = total::Cut { f: &d, l, m, n };
            let v = kernel::par(pts.len(), nt, |i| gr.dh_all(&f, pts[i], &[4. - 24., 48., 12.])); let two: Vec<C> = v.iter().map(|v| v.1).collect();
            let y: Vec<_> = (0..2 * pts.len()).map(|i| { let y = &v[i / 2].0[i % 2]; (mix(&y.iter().map(|y| y.0 + y.1).collect::<Vec<_>>()), mix(&y.iter().map(|y| y.0).collect::<Vec<_>>())) }).collect();
            let col = |ir: usize, k: usize, one: bool| -> (Vec<f64>, Vec<C>) { rest(&pts, &hs, &(0..pts.len()).map(|i| { let y = &y[2 * i + ir]; if one { y.1[k] } else { y.0[k] } }).collect::<Vec<_>>()) }; let s4 = |v: [f64; 4]| v.iter().map(|x| format!("{x:9.4}")).collect::<Vec<_>>().join(" ");
            let r: Vec<[(Vec<f64>, Vec<C>); 4]> = (0..2).map(|ir| std::array::from_fn(|k| col(ir, k, false))).collect();
            let tr = rest(&pts, &hs, &two); let tot = rest(&pts, &hs, &two.iter().enumerate().map(|(i, t)| *t + y[2 * i].0[3]).collect::<Vec<_>>());
            println!("   L = {l}, m = {m}, n = {n}: tr h = 0: {}; b = -1: {}; difference {}; one loop {}; c {}; sum divided by |1 + c|: {:.3}; two triangles: {:.3}, together {:.3}, c {:.2}, together, divided by |1 + c|: {:.3}", s4(std::array::from_fn(|k| mx(&r[0][k].1))), s4(std::array::from_fn(|k| mx(&r[1][k].1))), s4(std::array::from_fn(|k| mx(&r[0][k].1.iter().zip(&r[1][k].1).map(|(a, b)| *a - *b).collect::<Vec<_>>()))), s4(std::array::from_fn(|k| mx(&col(0, k, true).1))), s4(std::array::from_fn(|k| r[0][k].0[2])), mx(&r[0][3].1) / (1. + r[0][3].0[2]).abs(), mx(&tr.1), mx(&tot.1), tot.0[2], mx(&tot.1) / (1. + tot.0[2]).abs()); }
    }
    eprintln!("total {:.2} s", t0.elapsed().as_secs_f64());
}
