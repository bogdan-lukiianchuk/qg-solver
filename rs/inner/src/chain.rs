//! Solutions of <hh> with the contribution of the matter line: dL(z) is computed from the state, fluct form solves the equations with it, and so on until convergence. The shift Delta in the exchange and in the condition on eta_h goes in the same share as the contribution (--both 1): only this way is the tail of C and D consistent with the condition. The main part, the matter L in the leg rate, form takes itself and with the Jacobian (--feed); the iterations bring in the matter vertices, the subtraction and the legs beyond the top of the form grid; the constant at tr h^2 is removed (--flat 1 - keep it); --zero x1,x2,.. - the value of the remainder at zero is held fixed in turn (the computed one is printed, the solution is where they are equal; at a sign change of the difference it is refined): the gain for the constant is about unity, and by itself it does not converge; --own 1 - in the exchange and in the condition on eta_h the rate of kappa itself is used instead of Delta (form --mine): without this they diverge, because C(0) is divided by the small eta_h.
use crate::{loops::{*, cubes::Row}, state::State};
use fluct::cubes::Cubes;
use fluct::fun::Basis;
use higgs::reg::Reg;
use std::f64::consts::PI;
/// Points z at which the contribution is computed: Chebyshev nodes in ln(1 + z / 0.08).
pub struct Smooth { v: Vec<f64> }
/// Clustering near zero: K of spin 2 has a minimum at z about 0.1-0.2, and the contribution changes on the same scale. Up to the top of the fluct basis.
const Z0: f64 = 0.08;
const END: f64 = 324.;
impl Smooth {
    /// n Chebyshev nodes of the first kind on [0, zm].
    pub fn new(n: usize, zm: f64) -> Smooth { let top = (zm / Z0).ln_1p(); Smooth { v: (0..n).map(|i| 0.5 * top * (1. - (PI * (i as f64 + 0.5) / n as f64).cos())).collect() } }
    pub fn points(&self) -> Vec<f64> { self.v.iter().map(|v| Z0 * v.exp_m1()).collect() }
}
/// Value at z from the six nearest of the points (z, f): polynomial in ln(z + Z0) for f / (1 + z)^1.5.
fn near(t: &[f64], f: &dyn Fn(usize) -> [f64; 2], z: f64) -> [f64; 2] { let u = |z: f64| (z + Z0).ln(); let j = t.partition_point(|t| *t < z).saturating_sub(3).min(t.len() - 6); let mut o = [0.; 2]; for a in j..j + 6 { let w: f64 = (j..j + 6).filter(|b| *b != a).map(|b| (u(z) - u(t[b])) / (u(t[a]) - u(t[b]))).product(); let g = f(a); for m in 0..2 { o[m] += w * g[m] * ((1. + z) / (1. + t[a])).powf(1.5); } } o }
/// Contribution as a function of z. A polynomial of the sixth degree in z / (z + 1) is drawn through the points up to z = 1; up to z = 0.4 the contribution is this polynomial, after z = 1 - interpolation over the points, with a smooth transition between them.
struct Fit { z: Vec<f64>, f: Vec<[f64; 2]>, b: [Vec<f64>; 2] }
/// Least squares: polynomial of the sixth degree in z / (z + s) over the points up to z = s; coefficients for each mode.
fn poly(z: &[f64], f: &[[f64; 2]], s: f64) -> [Vec<f64>; 2] {
    const N: usize = 7; let t = |z: f64| z / (z + s); let k = z.iter().filter(|z| **z <= s).count(); assert!(k > N + 2, "too few points near zero");
    [0, 1].map(|m| { let mut a = vec![vec![0.; N]; N]; let mut b = vec![0.; N]; for (z, f) in z[..k].iter().zip(f) { for i in 0..N { b[i] += t(*z).powi(i as i32) * f[m]; for j in 0..N { a[i][j] += t(*z).powi((i + j) as i32); } } } gamma2::func::solve(&mut a, &mut b); b })
}
impl Fit {
    fn new(z: Vec<f64>, f: Vec<[f64; 2]>) -> Fit { let b = poly(&z, &f, 1.); Fit { z, f, b } }
    fn low(&self, z: f64) -> [f64; 2] { let t = z / (z + 1.); [0, 1].map(|m| self.b[m].iter().rev().fold(0., |s, b| s * t + b)) }
    fn at(&self, z: f64) -> [f64; 2] { let u = ((z - 0.4) / 0.6).clamp(0., 1.); let u = u * u * (3. - 2. * u); if u == 0. { return self.low(z); } let (a, b) = (self.low(z), near(&self.z, &|i| self.f[i], z)); [0, 1].map(|m| (1. - u) * a[m] + u * b[m]) }
    /// Coefficients of z^2 [spin 2, scalar] from points up to z = 1 and up to z = 2: their difference is the error.
    fn two(&self) -> [[f64; 2]; 2] { let c = |b: &[Vec<f64>; 2], s: f64| [0, 1].map(|m| (b[m][2] - b[m][1]) / (s * s)); [c(&self.b, 1.), c(&poly(&self.z, &self.f, 2.), 2.)] }
}
/// Grid of the constant: at least 6 points are needed in azimuth (with 4 even the sign changes).
const NET: psicurv::direct::finite::Net = psicurv::direct::finite::Net { nr: 8, na: 10, nu: 2, nb: 7 };
/// Constant at tr h^2 x (field kinetic term): removed by a field redefinition.
/// Returns [its contribution to dL, the same at all p and for both modes; what remains of the redefinition - the term with the regulator tr h^2 B phi R phi / 2], b - from psicurv::direct::whole, speed - rates of B of the scalar and Weyl at the full rate of kappa (form --mine).
pub fn flat(v: &psicurv::direct::Verts, line: &str, top: f64, eta: &[f64; 3], speed: &[f64; 2], nt: usize) -> [f64; 2] {
    use psicurv::{direct::{finite::MIX, whole}, own::Own}; let (o, a) = Own::read(line); let w = o.wt; let ps = [o.point(a, w)]; let b = whole::vertex(v, &ps, top, NET, nt)[0][1][1]; let t = whole::bare(&ps, &[*eta], &[1e-3])[0][0][1][1];
    // int z dz / (16 pi^2) of R / P and of 1 - sqrt(z / P)
    let i = gamma2::num::gl(60, 0., 5.).iter().fold([0.; 2], |o, (r, w)| { let z = r * r; let p = z + a * (-z * z).exp(); let w = w * 2. * r * z / (16. * PI * PI); [o[0] + w * (1. - z / p), o[1] + w * (1. - (z / p).sqrt())] }); [(0..3).map(|k| MIX[k] * b[k] * t[k]).sum(), MIX[0] * 2. * speed[0] * i[0] - MIX[1] * 8. * speed[1] * i[1]]
}
/// Process fluct form --do serve: the tables are built once for the whole run of iterations.
struct Form { run: std::process::Child, out: std::io::BufReader<std::process::ChildStdout> }
impl Form {
    fn start(exe: &str, args: &str, work: &str) -> Form { let err = std::fs::File::create(format!("{work}/err.log")).unwrap(); let mut run = std::process::Command::new(exe).args(["form", "--do", "serve"]).args(args.split_whitespace()).stdin(std::process::Stdio::piped()).stdout(std::process::Stdio::piped()).stderr(err).spawn().expect("--form"); let out = std::io::BufReader::new(run.stdout.take().unwrap()); Form { run, out } }
    /// Answer to one line of options; if the process has ended, - what it managed to print.
    fn ask(&mut self, keys: &str) -> String { use std::io::{BufRead, Write}; let mut o = String::new(); if writeln!(self.run.stdin.as_mut().unwrap(), "{keys}").is_err() { return o; } loop { let mut l = String::new(); if self.out.read_line(&mut l).unwrap_or(0) == 0 || l.starts_with("DONE") { return o; } o += &l; } }
}
impl Drop for Form { fn drop(&mut self) { drop(self.run.stdin.take()); let _ = self.run.wait(); } }
/// Solution line and field eta (scalar, Weyl, vector) from the output of form.
fn parse(log: &str) -> Option<([f64; 3], [f64; 2], String)> {
    let l = log.lines().find(|l| l.starts_with("REACHED t = 1.0000"))?; let e = log.lines().rev().find(|l| l.contains("exchange y'/y")).and_then(|e| Some(&e[e.find("Delta")?..])).unwrap_or(""); let v: Vec<f64> = log.lines().rev().find_map(|l| l.strip_prefix("field eta: "))?.split_whitespace().map(|x| x.parse().ok()).collect::<Option<_>>()?; let from = l.rfind("eta_h ").unwrap_or(0); let slack = l.find("grid part").map_or("", |i| &l[i..]); let row = |k: &str| log.lines().rev().find_map(|l| l.strip_prefix(k)); let two = row("rate at tr h^2: ").map_or([0.; 2], |l| { let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect(); [v[0], v[1]] }); Some((v.try_into().ok()?, two, format!("{}| {} | {}", &l[from..l.find("| K_T").unwrap_or(l.len())], slack.split(" |").next().unwrap(), e.trim()) + &row("eta_h from vertices at p = 0 and full rate: ").map_or(String::new(), |l| format!(" | from vertices {l}"))))
}
pub fn run(g: &dyn Fn(&str, &str) -> String, ln: &Links, a: Reg, grid: Grid, ball: &Ball, nt: usize) {
    let num = |k: &str, d: &str| -> f64 { g(k, d).parse().unwrap() }; let work = g("--work", "."); let n = g("--n", "72"); let sm = Smooth::new(num("--points", "30") as usize, END); let t = std::time::Instant::now(); let sl: Vec<Slice> = sm.points().iter().map(|z| Slice::new(ln, a, z.sqrt(), grid, ball, ALL, nt, &g("--dir", ""))).collect(); println!("tables: {} momenta, {:.0} s", sl.len(), t.elapsed().as_secs_f64());
    let outer = Basis::new(n.parse().unwrap(), 0.3, 324.).outer(0.02).0; let text = std::fs::read_to_string(g("--from", "")).unwrap(); let etas: Vec<[f64; 3]> = g("--etas", "").split(';').map(|e| { let v: Vec<f64> = e.split(',').map(|x| x.parse().unwrap()).collect(); v.try_into().unwrap() }).collect(); let give: Vec<f64> = g("--share", "1").split(',').map(|x| x.parse().unwrap()).collect(); let (most, tol) = (num("--steps", "20") as usize, num("--tol", "1e-5"));
    // --more: field dimensions that form does not know (rs/joint) - shifts to its eta. All parts of the contribution are computed with them; form takes the legs and the loop with two h at its own eta, so the difference is added here
    let more: Option<[f64; 3]> = { let m = g("--more", ""); (!m.is_empty()).then(|| m.split(',').map(|x| x.parse().unwrap()).collect::<Vec<f64>>().try_into().expect("--more phi,psi,A")) }; let lift = |e: [f64; 3]| more.map_or(e, |d| [0, 1, 2].map(|f| e[f] + d[f]));
    let write = |f: &str, v: &[[f64; 2]]| std::fs::write(format!("{work}/{f}"), outer.iter().zip(v).map(|(z, v)| format!("{z:e} {:e} {:e}\n", v[0], v[1])).collect::<String>()).unwrap(); let depth = num("--depth", "5") as usize;
    // only form --mine gives the rates at tr h^2: without it the constant cannot be removed, and the first step without it is not yet an answer
    let keep = g("--flat", "0") == "1"; assert!(keep || g("--own", "0") == "1", "without --own 1 the constant at tr h^2 is not removed: add --flat 1"); let mut form: Option<Form> = None;
    for i in g("--pick", "0").split(',').map(|i| i.parse::<usize>().unwrap()) {
        let (own, cur) = Cubes::split(text.lines().nth(i).unwrap()); let mut cur = cur.to_string(); let cube = match g("--cubes", "").as_str() { "" => own, c => Cubes::split(&format!("cubes={c}:")).0 }; let cubes: Vec<Vec<Row>> = cube.map_or(vec![], |q| sl.iter().map(|s| s.rows(&q, nt)).collect()); let tag = cube.map_or(String::new(), |q| q.tag()); if let Some(q) = &cube { assert!(q.n > 0, "without smearing (n = 0) the integral over |l| grows as the logarithm of the top"); println!("== cubes {q:?}"); } let mut eta = lift(etas[i]); let mut speed: Option<[f64; 2]> = None; let mut last = num("--last", "0"); let mut used = if g("--rest", "").is_empty() { vec![[0.; 2]; outer.len()] } else { rest(&g("--rest", "").replace('#', &i.to_string()), &outer) }; println!("== line {i}"); let verts = psicurv::direct::Verts::new();
        // --last and --rest (file "z dL_T dL_S" at any points, # is the line number) - the share and remainder with which the line itself was solved.
        // --share: contribution shares in turn, each from the solution of the previous one; used - the remainder with which the equations were solved, hist - pairs (used, computed from the solution)
        let aims: Vec<Option<f64>> = { let a = g("--zero", ""); if a.is_empty() { vec![None] } else { a.split(',').map(|x| Some(x.parse().unwrap())).collect() } };
        let mut todo: std::collections::VecDeque<(f64, Option<f64>)> = give.iter().flat_map(|s| aims.iter().map(move |a| (*s, *a))).collect(); let mut root = Root::default(); let mut now = (f64::NAN, None); let mut hist: Vec<(Vec<[f64; 2]>, Vec<[f64; 2]>)> = vec![];
        let keys = |s: &State, still: &str| format!("--hold {} --to gauss:{}:{}/{}{} --every 100 --time 900 --near 1 --side end --threads {nt} --from {work}/cur.txt --pick 0 --still {still}", g("--hold", "1"), a.a, s.cut[0], s.cut[1], if s.span == 1. { String::new() } else { format!("x{}", s.span) });
        'all: while let Some((share, aim)) = todo.pop_front() { if share != now.0 { root = Root::default(); }
            // a different --zero changes the computed remainder exactly by the shift, so the previous pairs are valid; the last one will now be computed again
            match (now, aim) { ((s, Some(a)), Some(b)) if s == share => { hist.pop(); for v in hist.iter_mut().flat_map(|h| &mut h.1).flatten() { *v += b - a; } } _ => hist.clear() } now = (share, aim);
            let mut full = vec![]; let mut note = String::new(); for step in 0..=most {
            let s = State::read(&cur); let nm = Norms::new(ln, &s, &sl.iter().collect::<Vec<_>>(), ALL, nt); let all = gamma2::kernel::par(sl.len(), nt, |j| { let sums = |e: &[f64; 3]| { let v = sl[j].at(ln, &s, e, ALL, &nm); [0, 1].map(|m| [0, 1, 2, 3, 4].map(|k| v.iter().map(|v| v[k][m]).sum::<f64>())) }; let v = sums(&eta); let d = more.map(|d| (sl[j].matter(&d), sums(&[0, 1, 2].map(|f| eta[f] - d[f])))); /* cubes: regulator rate and matter are both in this remainder, form knows nothing about cubes */ let q = cubes.get(j).map_or([[0.; 2]; 2], |r| sl[j].cubes(ln, r, &s, &eta)); [0, 1].map(|m| { let mut o = [v[m][1], v[m][2], v[m][3], v[m][4], q[1][m], q[0][m]]; if let Some((a, old)) = &d { o[0] += a[m] + v[m][0] - old[m][0]; } o }) });
            // with --zero the constant cancels: it is needed once, for the ready solution
            let mut cut = if keep || aim.is_some() { [0.; 2] } else { flat(&verts, &cur, grid.top, &eta, &speed.unwrap_or_default(), nt) }; let raw: Vec<[f64; 2]> = all.iter().map(|v| [0, 1].map(|m| whole(&v[m], share, cut))).collect(); let fit = Fit::new(sm.points(), raw.clone()); full = raw; let [two, wide] = fit.two(); let say = |cut: [f64; 2]| format!("  removed the constant at tr h^2 {:+.5}, its redefinition leaves {:+.5}\n  contribution at z^2: spin 2 {:+.4}, scalar {:+.4} (on a segment twice as long {:+.4}, {:+.4})", cut[0], cut[1], two[0], two[1], wide[0], wide[1]); note = say(cut); if full.iter().flatten().any(|x| !x.is_finite()) { println!("  contribution not computed"); break 'all; }
            let mut next: Vec<[f64; 2]> = outer.iter().map(|z| fit.at(*z)).collect(); let mut low = { let v = fit.low(0.); 0.5 * (v[0] + v[1]) }; if let Some(x) = &aim { for n in &mut next { for m in 0..2 { n[m] += x - low; } } } let mut gap = f64::NAN;
            if step > 0 || last == share { gap = used.iter().zip(&next).zip(&outer).flat_map(|((a, b), z)| [0, 1].map(|m| (a[m] - b[m]).abs() / (1. + z).powi(2))).fold(0., f64::max); hist.push((used.clone(), next.clone())); if hist.len() > depth { hist.remove(0); } next = mixed(&hist, &outer, num("--blend", "0.5"));
                // limit on the step
                let far = used.iter().zip(&next).zip(&outer).flat_map(|((a, b), z)| [0, 1].map(|m| (a[m] - b[m]).abs() / (1. + z).powi(2))).fold(0., f64::max); let c = (num("--jump", "0.006") / far).min(1.); for (n, u) in next.iter_mut().zip(&used) { for m in 0..2 { n[m] = u[m] + c * (n[m] - u[m]); } } } if hist.len() > 0 { println!("  share {share} step {step}: difference {gap:.1e}"); if gap < tol && (speed.is_some() || keep || aim.is_some()) { if let Some(x) = aim {
                    if !keep { std::fs::write(format!("{work}/cur.txt"), format!("{cur}\n")).unwrap(); let log = form.get_or_insert_with(|| Form::start(&g("--form", ""), &format!("--n {n} --nr {} --na 8 --dir {} --geom {} --threads {nt} --from {work}/cur.txt", g("--nr", "24"), g("--start", "."), g("--geom", "")), &work)).ask(&(keys(&s, "only") + " --dress 0,0 --mine 1,1")); let Some((_, b, row)) = parse(&log) else { println!("  rates at tr h^2 not computed"); break 'all; }; println!("  {row}"); cut = flat(&verts, &cur, grid.top, &eta, &b, nt); let c = share * (cut[1] - cut[0]); low += c; for v in full.iter_mut().flatten() { *v += c; } note = say(cut); }
                    println!("  ZERO {x:.5} -> {low:.5}"); if (low - x).abs() < 5. * tol { println!("  CONSISTENT"); } if let Some(x) = root.next(x, low - x, 5. * tol) { todo.push_front((share, Some(x))); } } break; } if step == most { println!("  did not converge"); break 'all; } }
            write("e0.txt", &used); write("e1.txt", &next); let _ = std::fs::remove_file(format!("{work}/new.txt")); std::fs::write(format!("{work}/cur.txt"), format!("{cur}\n")).unwrap();
            // the equations are solved an order of magnitude more accurately than the current difference: the remainder is not known more accurately anyway
            let arg = keys(&s, if aim.is_some() { "0" } else { "1" }) + &format!(" --eps {:e} --dress {} --feed {last},{share} --extra {work}/e0.txt,{work}/e1.txt --save {work}/new.txt", if gap.is_finite() { (0.1 * gap).clamp(1e-7, 1e-3) } else { 1e-7 }, if g("--own", "0") == "1" { "0,0 --mine 1,1".into() } else if g("--both", "1") == "1" { format!("{last},{share}") } else { "1,1".into() }); let log = form.get_or_insert_with(|| Form::start(&g("--form", ""), &format!("--n {n} --nr {} --na 8 --dir {} --geom {} --threads {nt} --from {work}/cur.txt", g("--nr", "24"), g("--start", "."), g("--geom", "")), &work)).ask(&arg); std::fs::write(format!("{work}/last.log"), &log).unwrap(); let line = std::fs::read_to_string(format!("{work}/new.txt")).ok().and_then(|t| t.lines().last().map(String::from));
            let Some((line, (e, b, say))) = line.zip(parse(&log)) else { println!("  share {share} step {step}: no solution; {}", log.lines().rev().take(3).collect::<Vec<_>>().join(" / ")); break 'all; }; println!("  {say}"); cur = line; eta = lift(e); speed = Some(b); last = share; used = next; } 
            println!("{note}\nSOLUTION {share} {tag}{cur}"); let row = |m: usize| sm.points().iter().zip(&full).filter(|(z, _)| **z < 60.).map(|(z, v)| format!("{z:.2}: {:+.4}", v[m])).collect::<Vec<_>>().join(", "); println!("  dL of spin 2 at z: {}\n  dL of scalar: {}", row(0), row(1)); write(&format!("rest_{i}_{share}.txt"), &used); if let Some(x) = aim { write(&format!("rest_{x}.txt"), &used); } }
    }
}
/// Root of the gap between neighbouring values of --zero: at a sign change - a secant inside the segment, while the gap is not below the tolerance.
#[derive(Default)]
struct Root { old: Option<(f64, f64)>, pair: Option<[(f64, f64); 2]>, n: usize }
impl Root {
    /// Point x with gap g; answer - where to compute next, None - go to the next given value. A segment shorter than tol or more than 15 steps is abandoned: this is a jump of the gap or a very steep slope.
    fn next(&mut self, x: f64, g: f64, tol: f64) -> Option<f64> {
        let [a, b] = match self.pair { Some([a, b]) => if g.abs() < tol { self.pair = None; return None } else if g * a.1 < 0. { [a, (x, g)] } else { [(x, g), b] }, None => { let old = self.old.replace((x, g)); match old { Some(a) if a.1 * g < 0. && a.1.abs() >= tol && g.abs() >= tol => [a, (x, g)], _ => return None } } };
        self.n = if self.pair.is_some() { self.n + 1 } else { 1 }; if self.n > 15 || (b.0 - a.0).abs() < tol { println!("  root not found: gap {:+.1e} at {:.5} and {:+.1e} at {:.5}", a.1, a.0, b.1, b.0); self.pair = None; return None; }
        self.pair = Some([a, b]); Some(a.0 - a.1 * (b.0 - a.0) / (b.1 - a.1))
    }
}
/// Remainder at one momentum: the share share applies to the matter contribution v[..5] without the constant cut, while the graviton loop with cubes v[5] enters in full.
fn whole(v: &[f64; 6], share: f64, cut: [f64; 2]) -> f64 { share * (v[..5].iter().sum::<f64>() - cut[0] + cut[1]) + v[5] }
/// Remainder from a file at points z; a file from a different number of functions also works.
fn rest(f: &str, z: &[f64]) -> Vec<[f64; 2]> { let t: Vec<[f64; 3]> = std::fs::read_to_string(f).expect("--rest").lines().map(|l| { let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect(); v.try_into().unwrap() }).collect(); let x: Vec<f64> = t.iter().map(|t| t[0]).collect(); z.iter().map(|z| near(&x, &|i| [t[i][1], t[i][2]], *z)).collect() }
/// Next remainder by the Anderson method: the mixture of the last pairs whose difference (computed - used) is the smallest; b - the step along it.
fn mixed(h: &[(Vec<[f64; 2]>, Vec<[f64; 2]>)], z: &[f64], b: f64) -> Vec<[f64; 2]> {
    let k = h.len() - 1; let w = |j: usize| 1. / (1. + z[j]).powi(2); let dif = |i: usize, j: usize, m: usize| h[i].1[j][m] - h[i].0[j][m]; let mut c = vec![0.; k + 1]; c[k] = 1.;
    if k > 0 { let dot = |f: &dyn Fn(usize, usize) -> f64, g: &dyn Fn(usize, usize) -> f64| -> f64 { (0..z.len()).map(|j| (0..2).map(|m| w(j) * w(j) * f(j, m) * g(j, m)).sum::<f64>()).sum() }; let step = |i: usize| move |j: usize, m: usize| dif(i + 1, j, m) - dif(i, j, m); let top = |j: usize, m: usize| dif(k, j, m); let mut a: Vec<Vec<f64>> = (0..k).map(|i| (0..k).map(|l| dot(&step(i), &step(l))).collect()).collect(); let tr = (0..k).map(|i| a[i][i]).fold(0., f64::max); for (i, a) in a.iter_mut().enumerate() { a[i] += 1e-10 * tr; } let mut r: Vec<f64> = (0..k).map(|i| dot(&step(i), &top)).collect(); gamma2::func::solve(&mut a, &mut r); for i in 0..k { c[i + 1] -= r[i]; c[i] += r[i]; } }
    (0..z.len()).map(|j| [0, 1].map(|m| (0..=k).map(|i| c[i] * (h[i].0[j][m] + b * dif(i, j, m))).sum())).collect()
}
#[cfg(test)]
mod tests { use super::*;
    /// The share does not touch the cubes in the graviton loop: form does not know about them and will not add its share.
    #[test]
    fn share_of_matter() { let v = [1., 2., 4., 8., 16., 100.]; assert!(whole(&v, 0., [0.5, 0.25]) == 100. && whole(&v, 0.5, [0.5, 0.25]) == 115.375 && whole(&v, 1., [0.; 2]) == 131.); }
    /// A smooth function with growth z^1.4 is recovered from the nodes, and an error at a point with large z does not change the values at small ones.
    #[test]
    fn between() { let z = Smooth::new(30, END).points(); let f = |z: f64| [0.01 - 0.02 * z / (1. + z) - 0.003 * z.powi(2) / (2. + z).powf(0.6), 0.01 + 0.004 * z * z / (2. + z)]; let mut v: Vec<[f64; 2]> = z.iter().map(|z| f(*z)).collect(); let a = Fit::new(z.clone(), v.clone()); for z in [0., 1e-3, 0.05, 0.3, 0.7, 1., 2.7, 8., 19., 70., 300.] { let (a, b) = (a.at(z), f(z)); for m in 0..2 { assert!((a[m] - b[m]).abs() < 2e-6 * (1. + z).powi(2), "{z}: {} {}", a[m], b[m]); } } for i in 0..30 { if z[i] > 40. { v[i][0] *= 1.2; } } let b = Fit::new(z, v); for z in [1e-3, 0.3, 0.9, 5.] { assert!(a.at(z) == b.at(z)); } }
    /// Noise of 1e-6 near zero does not spoil the coefficient of z^2: it comes out with an error below 0.006.
    #[test]
    fn quiet() { let z = Smooth::new(30, END).points(); let f = |z: f64| [0.02 + 0.003 * z + 0.05 * z * z / (1. + z).powi(3), 0.02 - 0.004 * z / (1. + z)]; let v: Vec<[f64; 2]> = z.iter().enumerate().map(|(i, z)| f(*z).map(|f| f + 1e-6 * ((7919 * i) as f64).sin())).collect(); let a = Fit::new(z.clone(), v); let t = a.two(); println!("{t:?}"); for two in t { assert!((two[0] - 0.05).abs() < 6e-3 && (two[1] - 0.004).abs() < 6e-3); } for z in z.iter().filter(|z| **z < 0.6) { for m in 0..2 { assert!((a.at(*z)[m] - f(*z)[m]).abs() < 3e-5); } } }
    /// Both roots of the parabola are found by a pass over the given values; a jump through zero does not trap the search in a loop.
    #[test]
    fn roots() { let f = |x: f64| (x - 0.31) * (x - 0.77); let mut todo: std::collections::VecDeque<f64> = (0..=10).map(|i| 0.1 * i as f64).collect(); let mut r = Root::default(); let mut found = vec![]; let mut n = 0; while let Some(x) = todo.pop_front() { n += 1; assert!(n < 40); if f(x).abs() < 1e-6 { found.push(x); } if let Some(x) = r.next(x, f(x), 1e-6) { todo.push_front(x); } } let mut r = Root::default(); let jump = |x: f64| if x < 0.42 { 1. } else { -1.5 }; let mut todo: std::collections::VecDeque<f64> = [0.3, 0.5, 0.6].into(); let mut n = 0; while let Some(x) = todo.pop_front() { n += 1; assert!(n < 25); if let Some(x) = r.next(x, jump(x), 1e-6) { todo.push_front(x); } } assert!(found.len() == 2 && (found[0] - 0.31).abs() < 1e-5 && (found[1] - 0.77).abs() < 1e-5, "{found:?}"); }
    /// A remainder written at the points of one grid is read on another.
    #[test]
    fn reread() { let f = |z: f64| [0.003 / (1. + z), 0.003 - 0.001 * z / (1. + z)]; let name = std::env::temp_dir().join(format!("inner_rest_{}", std::process::id())); let (a, b) = (Basis::new(72, 0.3, 324.).outer(0.02).0, Basis::new(80, 0.3, 324.).outer(0.02).0); std::fs::write(&name, a.iter().map(|z| { let v = f(*z); format!("{z:e} {:e} {:e}\n", v[0], v[1]) }).collect::<String>()).unwrap(); let o = rest(name.to_str().unwrap(), &b); std::fs::remove_file(&name).unwrap(); for (z, o) in b.iter().zip(&o) { let w = f(*z); for m in 0..2 { assert!((o[m] - w[m]).abs() < 1e-6 * (1. + z), "{z}: {} {}", o[m], w[m]); } } }
    /// Linear map x -> A x + b with eigenvalues -3 and 0.9: simple iterations diverge, the acceleration reaches the fixed point.
    #[test]
    fn speeds() { let z = [0., 1.]; let map = |x: &[[f64; 2]]| vec![[1. - 3. * x[0][0], 0.2 + 0.9 * x[0][1]], [0.5 * x[1][0] + 0.1 * x[0][0], 2.]]; let mut h = vec![]; let mut x = vec![[0.; 2]; 2]; for _ in 0..12 { let y = map(&x); h.push((x, y)); if h.len() > 5 { h.remove(0); } x = mixed(&h, &z, 0.5); } let y = map(&x); for (a, b) in x.iter().flatten().zip(y.iter().flatten()) { assert!((a - b).abs() < 1e-6, "{x:?} {y:?}"); } assert!((x[0][0] - 0.25).abs() < 1e-6 && (x[0][1] - 2.).abs() < 1e-5); }
}
