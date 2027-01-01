//! psicurv folder [n nt nf]: coefficients, rho and y'/y at points with matter eta.
use psicurv::{flow::*, point::*};
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let k: Vec<usize> = v[1..].iter().map(|x| x.parse().unwrap()).collect(); let (n, nt, nf) = if k.len() == 3 { (k[0], k[1], k[2]) } else { (8, 8, 6) }; let dir = &v[0]; let txt = |f: &str| std::fs::read_to_string(format!("{dir}/{f}")).unwrap_or_else(|e| panic!("{f}: {e}"));
    let nums = |s: &str| -> Vec<f64> { let v: Vec<f64> = s.replace(',', " ").split_whitespace().filter(|x| *x != "PS").map(|x| x.parse().unwrap()).collect(); if v[0] == 0. { v } else { std::iter::once(0.).chain(v).collect() } };
    let (p58, p51) = (nums(&txt("ps58.txt")), nums(txt("const25.txt").lines().find(|l| l.starts_with("PS ")).unwrap())); let t = std::time::Instant::now(); let g = Grids::new(nt, nf); eprintln!("geometry {:?}", t.elapsed());
    let list = [("V1_1", 1.), ("W13_0", 1.3), ("W15_0", 1.5), ("V2_1", 2.), ("QQ_1", 2.5)];
    let out: Vec<String> = std::thread::scope(|s| { let (g, txt, p58, p51) = (&g, &txt, &p58, &p51); let one = move |i: usize| -> String { let (f, a) = list[i]; let l = txt(&format!("{f}.st")); let ps = if a == 2.5 { p51 } else { p58 }; let p = read(l.lines().next().unwrap(), ps, a); let e: Vec<f64> = txt(&format!("{f}.st.eta")).split_whitespace().skip(1).map(|x| x.parse().unwrap()).collect(); report(&p, g, n, a, e[0], e[1]) };
        let h = s.spawn(move || [0, 2, 4].map(one)); let x = [1, 3].map(one); let y = h.join().unwrap(); let [y0, y1, y2] = y; let [x0, x1] = x; vec![y0, x0, y1, x1, y2] });
    for o in out { println!("{o}"); }
}
fn report(p: &Point, g: &Grids, n: usize, a: f64, phi: f64, psi: f64) -> String {
    let c = coef(p, g, n); let e0 = eta(&c, [0.; 2]); let mut o = format!("== a {a} w {:.5}: eta_ψ {e0:.5} (in file {psi:.5})\n", p.w); let yuk = |r: [f64; 2], e: f64, ry: Option<f64>| { let m = mass(p, &c, n, r, e); let ry = ry.unwrap_or_else(|| yukawa(&m)); (e + phi / 2. + m[0][0] + ry * m[1][0], ry, m) };
    let (y0, _, m) = yuk([0.; 2], e0, Some(0.)); let pt = |v: &[[f64; 10]; 2]| -> Vec<f64> { (0..10).map(|k| ((v[0][k] + e0 * (v[1][k] - v[0][k])) * 1e4).round() / 1e4).collect() };
    o += &format!("y'/y without couplings {y0:.5}\n dZ  {:?}\n B1  {:?}\n B2  {:?}\n Z1  {:?}\n mass [R^0, R^1] {m:.5?}\n", pt(&c.z), pt(&c.b1), pt(&c.b2), pt(&c.z1));
    let s = [at(&c.b1, [0.; 2], e0), at(&c.b2, [0.; 2], e0)]; let naive = [-s[0] / (2. + e0), -s[1] / (2. + e0)]; let h = 1e-4; let d = |i: usize| { let mut u = [0.; 2]; u[i] = h; let mut w = [0.; 2]; w[i] = -h; (yuk(u, eta(&c, u), Some(0.)).0 - yuk(w, eta(&c, w), Some(0.)).0) / (2. * h) }; let ds = [d(0), d(1), m[1][0]];
    o += &format!("sources {s:.4?}; rho without loops {naive:.4?}; d(y'/y)/d rho1, rho2, rho_y at zero {ds:.4?}\n");
    let show = |r: [f64; 2], name: &str| { let e = eta(&c, r); let (y, ry, _) = yuk(r, e, None); let y1 = yuk(r, e, Some(0.)).0; format!("{name}: rho1 {:.4} rho2 {:.4} rho_y {ry:.4} | eta_ψ {e:.4} | y'/y {y1:.4} without rho_y, {y:.4} with it\n", r[0], r[1]) };
    o += &show([0.; 2], "only rho_y"); o += &show(naive, "without loops"); o += &match solve(&c) { Ok(r) => show(r, "full"), Err((k, r)) => format!("full: the branch ends at loop share {k:.3}, rho {r:.3?}\n") };
    for (i, name) in ["rho1", "rho2"].iter().enumerate() { let f = |x: f64| { let mut r = [0.; 2]; r[i] = x; yuk(r, eta(&c, r), Some(0.)).0 }; let mut z = vec![]; for sg in [-1., 1.] { let mut x = 0.; let mut y = f(0.); while x < 20. { let nx = x + 0.02 + 0.04 * x; let ny = f(sg * nx); if ny.signum() != y.signum() { let (mut a, mut b) = (x, nx); for _ in 0..30 { let m = 0.5 * (a + b); if f(sg * m).signum() == y.signum() { a = m } else { b = m } } z.push(sg * a); break; } x = nx; y = ny; } } o += &format!("the sign would change at {name} = {z:.3?}\n"); }
    o += &format!("the sign would change at rho_y = {:.3}\n", -y0 / m[1][0]); o
}
