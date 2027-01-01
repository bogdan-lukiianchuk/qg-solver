//! Descent from the UV point (u, w, C(z), D(z)) to ordinary gravity. Commands: check, bench, run.
/// Output of tasks from a many list goes each into its own file.
macro_rules! println { ($($t:tt)*) => { $crate::many::say(format_args!($($t)*)) }; }
mod asym;
mod mf;
mod logs;
mod far;
mod many;
mod ray;
mod cube;
mod poles;
mod proj;
mod quick;
mod dw;
mod engine;
mod flow;
mod fluct;
mod num;
mod point;
mod pool;
mod tables;
use engine::*;
use flow::*;
use tables::*;
use std::{io::Write, path::PathBuf, time::Instant};

fn opt(a: &[String], k: &str, d: &str) -> String { a.iter().position(|x| x == k).map(|i| a[i + 1].clone()).unwrap_or(d.into()) }
fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() < 2 { eprintln!("descent check|bench|flux|run|point|proj|ray <table folder> [parameters]\ndescent many <list of commands> --raw <kernels>"); std::process::exit(2); }
    if a[0] == "cube" { return cube::cube(&a, opt); }
    if a[0] == "poles" { return poles::poles(&a, opt); }        // tables are not needed
    if a[0] == "many" { if !many::many(&a, opt, task) { std::process::exit(1); } return; }
    let dir = PathBuf::from(&a[1]);
    let mut k = Const::load(&dir.join("const.txt"));
    k.skip = opt(&a, "--skip", "0").parse().unwrap();
    let nt: usize = opt(&a, "--threads", "12").parse().unwrap();
    let t = Instant::now();
    let raw = opt(&a, "--raw", "");                              // raw kernels: the tables are built here; without the flag the finished ones are read
    if a[0] == "tables" { return tables(&k, &dir, &PathBuf::from(raw), nt); }
    let mut e = if raw.is_empty() { Engine::load(&dir, k.g("PS"), nt) } else { Engine::build(&PathBuf::from(raw), &k, &Set::new(k.g("B")[0], k.g("REG")), nt) };
    eprintln!("tables: {:.1} GB in {:.1} s; threads {nt}", e.bytes() as f64 / 1e9, t.elapsed().as_secs_f64());
    match a[0].as_str() {
        "check" => check(&k, &e, &opt(&a, "--ref", "ref.txt")),
        "bench" => bench(&k, &mut e),
        _ => task(&mut k, &e, &a),
    }
}
/// Commands that need the engine only for reading: they are also allowed in a many list.
fn task(k: &mut Const, e: &Engine, a: &[String]) {
    match a[0].as_str() {
        "flux" => flux(k, e, &opt(a, "--cases", "cases.txt"), &opt(a, "--out", "flux.txt")),
        "run" => run(k, e, a),
        "asym" => asym_cmd(k, e, &opt(a, "--cases", "cases.txt")),
        "proj" => proj::proj(k, e, a, opt),
        "ray" => ray::ray(k, e, a, opt),
        "point" => point::point(k, e, a, opt),
        "fluct" => fluct::run(k, a, opt),
        "ufix" => point::ufix(k, e, a, opt),
        c => panic!("unknown command {c}"),
    }
}
/// Row-by-row check of the tables against those computed by Python (wave_*.bin, sphere.bin in the table folder) and time per point. A - largest discrepancy in fractions of the largest element of the row; Y - discrepancy multiplied by the point weight and 240/p^4, that is, in units of S.
fn tables(k: &Const, dir: &std::path::Path, raw: &std::path::Path, nt: usize) {
    let (b, s) = (k.g("B")[0], Set::new(k.g("B")[0], k.g("REG")));
    let int = |x: f64| x.to_bits() as usize;
    for p in k.g("PS") {
        let (g, w) = (read(&raw.join(format!("geom_{}.bin", pname(*p)))), read(&dir.join(format!("wave_{}.bin", pname(*p)))));
        let n = [int(g[0]), int(g[1])]; assert_eq!(n, [int(w[0]), int(w[1])]);
        let (tot, st) = (n[0] + n[1], 7);                        // every seventh point; the ghost contribution - over all
        let r: Vec<([f64; 4], [f64; 2], f64)> = std::thread::scope(|sc| { let h: Vec<_> = (0..nt).map(|t| { let (g, w, s) = (&g, &w, &s); sc.spawn(move || {
            let (mut v, mut bad, mut tm, mut x) = ([0.; 4], [0f64; 2], 0., vec![0f64; ST]);
            for i in (t..tot).step_by(nt) {
                let t0 = Instant::now(); let e = row(s, &g[2 + i * GL..2 + (i + 1) * GL], p * p, &mut x); tm += t0.elapsed().as_secs_f64();
                let j = if i < n[0] { 0 } else { 2 }; v[j] += e[0]; v[j + 1] += e[1];
                if i % st == 0 { let y = &w[6 + i * ST..6 + (i + 1) * ST]; let m = 1 + NC * LA; for (q, r) in [(0, 1..m), (1, m..ST)] { let top = y[r.clone()].iter().fold(0f64, |a, b| a.max(b.abs())); let d = x[r.clone()].iter().zip(&y[r]).fold(0f64, |a, (x, y)| a.max((x - y).abs())); bad[q] = bad[q].max(if q == 0 { d / top } else { 120. * x[0].abs() * d / p.powi(4) }); } }
            }
            (v, bad, tm)
        }) }).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() });
        let v: Vec<f64> = (0..4).map(|j| r.iter().map(|x| x.0[j]).sum::<f64>() - w[2 + j]).collect();
        let f = |q: usize| r.iter().map(|x| x.1[q]).fold(0., f64::max);
        println!("p = {p}: A {:.1e}, Y {:.1e}, ghosts {:.1e} at {:.1e}; {:.2} ms per point in one thread", f(0), f(1), v.iter().fold(0f64, |a, b| a.max(b.abs())), w[2..6].iter().fold(0f64, |a, b| a.max(b.abs())), r.iter().map(|x| x.2).sum::<f64>() / tot as f64 * 1e3);
    }
    let t = Instant::now(); let a = spheres(&s, &read(&raw.join(format!("sph_{b:.0}.bin"))), 8); let tm = t.elapsed().as_secs_f64(); let c = read(&dir.join("sphere.bin")); assert_eq!(a.len(), c.len());
    println!("spheres: largest discrepancy {:.1e} at {:.1e}; {tm:.2} s", a.iter().zip(&c).fold(0f64, |m, (x, y)| m.max((x - y).abs())), c.iter().fold(0f64, |m, x| m.max(x.abs())));
}
/// Check against the Python reference: lines "u w C[n] D[n] w' C'[n] D'[n] | S_C[13] S_D[13] M_F M_U" (metric without matter).
fn check(k: &Const, e: &Engine, f: &str) {
    let (zero, noise) = (vec![0.; 2 + 2 * NP], noise(k));
    println!("tolerance for fit noise in S: {noise:.0e}");
    let mut bad = false;
    for (n, l) in std::fs::read_to_string(f).unwrap().lines().enumerate() {
        let (x, y) = l.split_once('|').unwrap();
        let v = |s: &str| -> Vec<f64> { s.split_whitespace().map(|x| x.parse().unwrap()).collect() };
        let (x, y) = (v(x), v(y));
        let n9 = (x.len() - 3) / 4;                              // reference in a smaller set: the missing coefficients are zeros
        let mut dt = vec![0.; NY]; dt[0] = x[2 + 2 * n9]; dt[1..1 + n9].copy_from_slice(&x[3 + 2 * n9..3 + 3 * n9]); dt[1 + NB..1 + NB + n9].copy_from_slice(&x[3 + 3 * n9..]);
        let o = e.eval(&[Case::new(x[0], x[1], &x[2..2 + n9], &x[2 + n9..2 + 2 * n9])]);
        let l = linear(k, &o[0], &zero);
        let s: Vec<f64> = (0..NS).map(|i| l.s[i] + num::dot(&l.b[i], &dt)).collect();
        let df = |r: std::ops::Range<usize>| r.clone().map(|i| (s[i] - y[i]).abs()).fold(0., f64::max);
        let mx = |r: std::ops::Range<usize>| r.clone().map(|i| y[i].abs()).fold(0., f64::max);
        let r = [("S_C", 0..NP), ("S_D", NP..2 * NP), ("M_F", 26..27), ("M_U", 27..28)].map(|(q, r)| { let (d, m) = (df(r.clone()), mx(r)); if !(d <= 1e-6 * (1. + m) + if q.starts_with('S') { noise } else { 0. }) { bad = true; } format!("{q} {d:.1e} at {m:.3e}") });
        println!("case {n}: discrepancy {}", r.join("; "));
        println!("  S_D by p^2 nodes: {}", (NP..2 * NP).map(|i| format!("{:+.0e}", s[i] - y[i])).collect::<Vec<_>>().join(" "));
    }
    println!("{}", if bad { "MISMATCH" } else { "match" });
    if bad { std::process::exit(1); }
}
/// Metric flows for a list of states (line: u w C D - coefficients): S (NS numbers) and the response to coupling derivatives (NS x NY).
/// --cases - : batches from standard input (number of lines, then the lines), answer to standard output; the tables are loaded once.
fn flux(k: &Const, e: &Engine, cases: &str, out: &str) {
    let zero = vec![0.; 2 + 2 * NP];
    let read = |l: &str| { let x: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect(); assert_eq!(x.len(), 2 + 2 * NB); k.case(&x) };
    let put = |f: &mut dyn Write, c: &[Case]| { for o in e.eval(c) { let l = linear(k, &o, &zero); writeln!(f, "{}", l.s.iter().chain(l.b.iter().flatten()).map(|x| if o.ok { format!("{x:e}") } else { "nan".into() }).collect::<Vec<_>>().join(" ")).unwrap(); } f.flush().unwrap(); };
    if cases == "-" {
        let mut l = std::io::stdin().lines().map(|x| x.unwrap()); let mut f = std::io::BufWriter::new(std::io::stdout());
        while let Some(n) = l.next() { let c: Vec<Case> = (0..n.trim().parse::<usize>().unwrap()).map(|_| read(&l.next().unwrap())).collect(); put(&mut f, &c); }
        return;
    }
    let c: Vec<Case> = std::fs::read_to_string(cases).unwrap().lines().map(read).collect();
    put(&mut std::io::BufWriter::new(std::fs::File::create(out).unwrap()), &c);
}
fn bench(k: &Const, e: &mut Engine) {
    let fp = k.g("FP_24");
    let c = Case::new(fp[0], fp[1], &fp[2..11], &fp[11..20]);
    micro(e, c);
    for th in [1, 6, 12, 24] { e.threads = th; for n in [1usize, 8, 24] {
        if th == 1 && n > 8 { continue; }
        let cs = vec![c; n];
        let mut r = [f64::MAX; 2];
        for (j, r) in r.iter_mut().enumerate() { for _ in 0..if th == 1 { 1 } else { 4 } { let t = Instant::now(); std::hint::black_box(e.eval_part(&cs, j == 0, j == 1)); *r = r.min(t.elapsed().as_secs_f64()); } }
        println!("threads {th:2}, states {n:2}: waves {:7.1} ms, spheres {:6.1} ms; per state {:6.1} ms", r[0] * 1e3, r[1] * 1e3, (r[0] + r[1]) * 1e3 / n as f64);
    } }
}
fn start(k: &Const, lab: &str, s: &str, m: usize) -> State {     // "e:angle:r" - along the growing pair; "w:shift", "c:factor-1" - from the point itself; "s:w:factor C:shift D" - its functions at a given w
    let p: Vec<&str> = s.split(':').collect();
    let f = |i: usize| -> f64 { p[i].parse().unwrap() };
    let y0 = k.g(&format!("FP_{lab}")).to_vec();
    let fb = |c: &[f64], z: f64| -> f64 { let q = z.min(150.); c[0] + [3., 9., 27., 80.].iter().zip(&c[1..5]).map(|(m, c)| c / (1. + q / m)).sum::<f64>() + [2.5, 4.5, 7., 10.].iter().zip(&c[5..9]).map(|(a, c)| c * (-(q / a) * (q / a)).exp()).sum::<f64>() };
    let mk = |y: &[f64], q: f64| Field { w: y[1], c: k.zg.iter().map(|&z| q * fb(&y[2..11], z) * if z > 150. { (150. / z).sqrt() } else { 1. }).collect(), d: k.zg.iter().map(|&z| fb(&y[11..20], z)).collect() };
    let mut st = State { name: s.into(), t: 0., u: y0[0], f: vec![], s: vec![[0.; NS]], mode: vec![], hist: vec![], ex: None, end: None, it: 0, det: 0. };
    match p[0] {
        "g" => {                                                 // g:angle:r - in the plane of the two growing modes of a point from the point command; the pair is complex (then the same as e) or two real
            let g0 = k.g(&format!("GROW_{lab}_0")); let g1 = k.m.get(&format!("GROW_{lab}_1"));
            let (sn, cs) = f(1).to_radians().sin_cos(); let r = f(2);
            let md: Vec<(&[f64], f64, f64)> = if g0[1] != 0. { vec![(g0, r * cs, r * sn)] } else { vec![(g0, r * cs, 0.), (g1.expect("second growing mode"), r * sn, 0.)] };   // mode amplitude A = a + ib, deviation Re(A v e^{(p + iq) t})
            let at = |t: f64| -> Vec<f64> { (0..20).map(|i| y0[i] + md.iter().map(|(g, a, b)| { let (s, c) = (g[1] * t).sin_cos(); let e = (g[0] * t).exp(); let (x, y) = (e * (a * c - b * s), e * (a * s + b * c)); x * g[2 + i] - y * g[22 + i] }).sum::<f64>()).collect() };
            for i in 0..3 { let t = -(i as f64) * m as f64 * k.dl; let y = at(t); if i == 0 { st.u = y[0]; } st.f.push(mk(&y, 1.)); }
            for (g, a, b) in &md { let (x, y) = (a * g[0] - b * g[1], a * g[1] + b * g[0]); st.mode.push([-(x * g[2] - y * g[22]), -(x * g[22] + y * g[2]), g[0], g[1]]); }
        }
        "e" => {                                                 // past nodes - by the linear mode: the deviation grows as exp((p + iq) t)
            let g = k.g(&format!("EIG_{lab}"));
            let at = |t: f64| -> Vec<f64> { let (sn, cs) = (f(1).to_radians() + g[61] * t).sin_cos(); let r = f(2) * (g[60] * t).exp(); (0..20).map(|i| g[i] + r * (cs * g[20 + i] - sn * g[40 + i])).collect() };
            for i in 0..3 { let t = -(i as f64) * m as f64 * k.dl; let y = at(t); if i == 0 { st.u = y[0]; } st.f.push(mk(&y, 1.)); }
            let (sn, cs) = f(1).to_radians().sin_cos(); let r = f(2); let (a, b) = (cs * g[60] - sn * g[61], sn * g[60] + cs * g[61]);
            st.mode = vec![[-r * (a * g[20] - b * g[40]), -r * (a * g[40] + b * g[20]), g[60], g[61]]];
        }
        "w" => { let mut y = y0.clone(); y[1] += f(1); st.f.push(mk(&y, 1.)); }
        "c" => st.f.push(mk(&y0, 1. + f(1))),
        "s" => { let mut y = y0.clone(); y[1] = f(1); let mut g = mk(&y, f(2)); for d in g.d.iter_mut() { *d += f(3); } st.f.push(g); }   // w, factor of C, shift of D
        x => panic!("start {x}: e, w, c or s needed"),
    }
    st.s[0][2 * NP + 1] = 128. * num::PI * num::PI * st.u;
    st
}
fn run(k: &mut Const, e: &Engine, a: &[String]) {
    let (lab, m, tm, wmax, out) = (opt(a, "--mat", "24"), opt(a, "--m", "2").parse::<usize>().unwrap(), opt(a, "--t", "8").parse::<f64>().unwrap(), opt(a, "--wmax", "15").parse::<f64>().unwrap(), opt(a, "--out", "descent.tsv"));
    let (ord, tol) = (opt(a, "--order", "2").parse::<usize>().unwrap(), opt(a, "--tol", &tol(k).to_string()).parse::<f64>().unwrap());
    let cross = opt(a, "--cross", "0") == "1";                   // 1 - step over the singular line (the solution beyond it does not continue the original one)
    let mat = k.g(&format!("MAT_{lab}")).to_vec();
    if let Some(l) = k.m.get(&format!("LAM_{lab}")) { k.lam = [l[0], l[1]]; }   // a point from the point command remembers what was fed into the loops
    let k = &*k;
    let mut x: Vec<State> = opt(a, "--start", "e:0:.003").split(',').map(|s| start(k, &lab, s, m)).collect();
    let mut f = std::io::BufWriter::new(std::fs::File::create(&out).unwrap());
    let pick: Vec<usize> = (0..NZ).step_by(4).collect();
    writeln!(f, "# name t u w M_F S_C(13) S_D(13) C({0}) D({0}); z = {1}", pick.len(), pick.iter().map(|i| format!("{:.6e}", k.zg[*i])).collect::<Vec<_>>().join(" ")).unwrap();
    let t0 = Instant::now();
    let every = ((0.1 / (m as f64 * k.dl)).round() as usize).max(1);
    let (mut n, mut ev) = (0, 0);
    while !x.is_empty() && x[0].t < tm - 1e-9 {
        let show = n % every == 0;
        step(k, e, &mat, &mut x, if n == 0 { 0 } else { m }, ord, tol, |s, fit| {
            let j = |v: &[f64]| v.iter().map(|x| format!("{x:.8e}")).collect::<Vec<_>>().join(" ");
            let (q, r) = (&s.f[0], &s.s[0]);
            writeln!(f, "{} {:.6} {:.10e} {:.10e} {:.8e} {} {} {} {}", s.name, s.t, s.u, q.w, r[2 * NP], j(&r[..NP]), j(&r[NP..2 * NP]), j(&pick.iter().map(|i| q.c[*i]).collect::<Vec<_>>()), j(&pick.iter().map(|i| q.d[*i]).collect::<Vec<_>>())).unwrap();
            if show { println!("{}", line(k, s, fit)); }
        });
        n += 1;
        ev += x.iter().map(|s| s.it).max().unwrap();
        for s in x.iter_mut() {
            let q = &s.f[0];
            let cm = k.eff(&q.c, 0).iter().fold(0f64, |a, b| a.max(b.abs()));   // what the loops see: at small l_C a large C(z) itself does no harm
            if s.end.is_none() { s.end = if q.w > wmax { Some(format!("GR: w > {wmax}")) } else if q.w < -0.3 { Some("w < -0.3".into()) } else if cm > 30. { Some("|C| > 30".into()) } else if s.det <= 0. && !cross { Some("singular line: det changed sign".into()) } else { None }; }
            if let Some(e) = &s.end { println!("{} END at t = {:.2}: {e}; w = {:+.4}, C(0) = {:.4}, max |C| = {cm:.3}, D(0) = {:.4}, det = {:.2}", s.name, s.t, q.w, q.c[0], q.d[0], s.det); }
        }
        x.retain(|s| s.end.is_none());
        f.flush().unwrap();
    }
    println!("steps {n}, engine calls {ev}, {:.1} s", t0.elapsed().as_secs_f64());
}
fn line(k: &Const, s: &State, fit: f64) -> String {
    let (q, r) = (&s.f[0], &s.s[0]);
    let at = |f: &[f64]| [0., 1., 4., 16., 100.].iter().map(|z| format!("{:.4}", f[k.zg.partition_point(|v| v <= z) - 1])).collect::<Vec<_>>().join(" ");
    let (mut mt, mut zt, mut ms, mut mk) = (f64::MAX, 0., f64::MAX, f64::MAX);
    let q = &Field { w: q.w, c: k.eff(&q.c, 0), d: k.eff(&q.d, 1) };
    for i in 1..NZ { let z = k.zg[i]; let a = q.w + q.d[i] * z; if a < mt { mt = a; zt = z; } ms = f64::min(ms, q.w + 3. * q.c[i] * z); mk = f64::min(mk, 1. - (q.w * z + q.d[i] * z * z) / s.u); }
    let w = q.w.abs();
    format!("{} t = {:.2}: u = {:+.4} w = {:+.5} C = [{}] D = [{}]; min (w + D z)/|w| = {:+.3} at z = {zt:.2}; min (w + 3Cz)/|w| = {:+.3}; min K_T/K_T(0) = {mk:+.3}; fit {fit:.0e}; S_C(4) = {:+.0} S_D(0) = {:+.0} M_F = {:+.1}; det = {:.3}, iterations {}", s.name, s.t, s.u, q.w, at(&q.c), at(&q.d), mt / w, ms / w, r[7], r[13], r[26], s.det, s.it)
}
/// Check of the S_C asymptotics at p >> k against the engine: A = S_C/576 pi^2 Delta/C^2 at the four largest p^2 against the formula.
fn asym_cmd(k: &Const, e: &Engine, f: &str) {
    let zero = vec![0.; 2 + 2 * NP];
    for l in std::fs::read_to_string(f).unwrap().lines() {
        let x: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect(); let (u, w, c, d) = (x[0], x[1], &x[2..2 + NB], &x[2 + NB..]);
        let l = linear(k, &e.eval(&[Case::new(u, w, c, d)])[0], &zero); let (s, p2) = (l.s, k.g("P2"));
        let v: Vec<String> = (NP - 5..NP - 1).map(|i| format!("{:+.3}", s[1 + i] / (576. * num::PI.powi(2)) * asym::delta(u, w, d, p2[i]) / (asym::at(c, p2[i]) + w / (3. * p2[i])).powi(2))).collect();
        let a = asym::parts(k.g("REG"), k.g("B")[0], u, w, c, d, None);
        println!("u {u:+.3} w {w:+.3} C {:.2}/{:.2} D {:+.3}/{:+.3}: engine [{}] formula {:+.3} (spin 2 {:+.3}, scalar {:+.3})", asym::at(c, 1.), asym::at(c, 56.), asym::at(d, 1.), asym::at(d, 56.), v.join(" "), a[0] + a[1], a[0], a[1]);
        let (_, al) = asym::split(k.g("REG"), k.g("B")[0], u, w, c, d);             // response to (w', C', D'): b0 - engine at the four largest p^2
        let q = |i: usize, j: usize| l.b[1 + i][j] / (576. * num::PI.powi(2)) * asym::delta(u, w, d, p2[i]) / (asym::at(c, p2[i]) + w / (3. * p2[i])).powi(2);
        for (n, r) in [("w'", 0..1), ("C'", 1..1 + NB), ("D'", 1 + NB..1 + 2 * NB)] {
            let m = al[r.clone()].iter().map(|x| x * x).sum::<f64>().sqrt();
            let v: Vec<String> = (NP - 5..NP - 1).map(|i| format!("{:.3}", r.clone().map(|j| (q(i, j) - al[j]).powi(2)).sum::<f64>().sqrt() / m)).collect();
            println!("  response {n}: engine {:+.4} formula {:+.4} (first function, p^2 = {:.0}); |difference|/|formula| [{}]", q(NP - 2, r.start), al[r.start], p2[NP - 2], v.join(" "));
        }
    }
}
