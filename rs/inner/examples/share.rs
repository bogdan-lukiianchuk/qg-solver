//! First measurement of docs/next_steps.md, "Suggested order", 1: how much of <hh> and of y'/y comes from the scalar mode and from graviton legs above k. Simple vertices, no corrections to h^3 and h^4.
//! cargo run --release --example share -- data/own80.txt [--p 0.3,0.6,1,1.5,2] [--threads 4] [--cut 1]
//! The vertices stay those of the solution; a mode or a range of momenta is switched off in the lines only (kappa -> 1e30), so the split is exact: TT + mixed + scalar + ghosts = the whole loop.
use fluct::hh::{Grid, Loop};
use higgs::{reg::Reg, Eta};
use inner::state::State;
const OFF: f64 = 1e30;
/// Lines of the solution without the modes off (spin 2, scalar) and without momenta above cut (low) or below it (high).
fn lines<'a>(s: &'a State, off: [bool; 2], keep: [bool; 2], cut: f64) -> impl Fn(f64) -> [[f64; 2]; 2] + Sync + 'a { move |z| { let [c, d] = s.cd(z); let k = s.bare(z); let d1 = [s.w[0] + 2. * d[0] * z + d[1] * z * z, -0.5 * s.w[1] - 3. * c[0] * z - 1.5 * c[1] * z * z]; let here = if z <= cut * cut { keep[0] } else { keep[1] }; [0, 1].map(|i| if off[i] || !here { [if i == 0 { OFF } else { -OFF }, 0.] } else { [k[i], d1[i]] }) } }
fn main() {
    let a: Vec<String> = std::env::args().collect(); let g = |k: &str, d: &str| a.iter().position(|x| x == k).map_or(d.to_string(), |i| a[i + 1].clone()); let ps: Vec<f64> = g("--p", "0.3,0.6,1,1.5,2").split(',').map(|x| x.parse().unwrap()).collect(); let nt: usize = g("--threads", "4").parse().unwrap(); let cut: f64 = g("--cut", "1").parse().unwrap();
    let text = std::fs::read_to_string(&a[1]).unwrap(); let zs: Vec<f64> = ps.iter().map(|p| p * p).collect(); let mat = fluct::matter::Table::to(&zs, &fluct::matter::MIX, false, nt).mix(Reg::gauss(1.), 0.); let mut net: Option<(Reg, Loop)> = None;
    for l in text.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')) {
        let s = State::read(l); assert!(s.span == 1. && s.a.a == 1., "only the matter regulator a = 1 and not the wide scalar one"); let reg = s.a.with(s.cut); if net.as_ref().is_none_or(|n| n.0 != reg) { net = Some((reg, Loop::at(reg, 0., &zs, Grid { nr: 8, na: 12 }, nt))); } let net = &net.as_ref().unwrap().1;
        println!("D(0) {:.3}, C(0) {:.3}, w {:+.5} {:+.5}, eta_h {:+.4}", s.cd(0.)[1][0], s.cd(0.)[0][0], s.w[0], s.w[1], s.eta);
        // <hh>: pairs of modes in the loop and ghosts
        let run = |off: [bool; 2], keep: [bool; 2]| net.run(s.w[0], &|z| s.cd(z), &lines(&s, off, keep, cut), s.eta, nt).expect("denominators"); let all = [true; 2];
        let (sum, gh, tt, ss, low, high) = (run([false; 2], all), run([true; 2], all), run([false, true], all), run([true, false], all), run([false; 2], [true, false]), run([false; 2], [false, true]));
        for (m, name) in ["spin 2", "scalar"].iter().enumerate() { for (i, p) in ps.iter().enumerate() {
            let z = zs[i]; let k = s.bare(z)[m]; let d = { let f = lines(&s, [false; 2], all, cut); f(z)[m][1] }; let need = (4. - s.eta) * k - 2. * z * d; let v = |x: &[[f64; 2]]| x[i][m] - gh[i][m]; let (t, c) = (v(&tt), v(&ss)); let mix = v(&sum) - t - c; let (lo, hi) = (v(&low), v(&high));
            println!("  <hh> {name}, p {p:4}: left side {need:+.5} | gravitons {:+.5} = spin 2 {t:+.5}, mixed {mix:+.5}, scalar pair {c:+.5} | all legs below {cut}k {lo:+.5}, all above {hi:+.5}, one of each {:+.5} | ghosts {:+.5}", v(&sum), v(&sum) - lo - hi, gh[i][m]); } }
        // y'/y and eta of matter: single graviton line, so the split by mode and momentum is a sum. Two rates of the line: full (formulas.md, 13; the one in joint) and of the regulator alone, as the flow equation has it at fixed vertices
        for full in [true, false] {
            let leg = |two: bool, z: f64, _: f64, _: f64| { let i = !two as usize; let d = s.den(z)[i]; let y = s.pace(z)[i] + if full { let k = lines(&s, [false; 2], all, cut)(z)[i]; (4. - s.eta) * k[0] - 2. * z * k[1] } else { 0. }; (0.5 * d, 0.5 * y) }; let zero = |_: f64| (0., 0.); let h = higgs::State { s: 0., u: 0., w: 0., c: &zero, d: &zero, a: s.a.a, frozen: false };
            let nodes: Vec<(f64, f64)> = psicurv::point::line_to(8, psicurv::point::TOP).into_iter().map(|(z, w)| (z.sqrt(), w / (2. * z.sqrt()))).collect(); let part = |e: Eta, lo: f64, hi: f64| h.run_on(&s.a, &leg, e, nodes.iter().copied().filter(|n| n.0 > lo && n.0 <= hi));
            let run = |e: Eta| part(e, 0., 1e9); let (x, y) = (run(Eta::default()).eta, run(Eta { phi: 1., psi: 1., a: 1. }).eta); let f = |a: f64, b: f64| a / (1. - (b - a)); let e = Eta { phi: f(x.phi, y.phi), psi: f(x.psi, y.psi), a: f(x.a, y.a) }; let all = run(e);
            // the parts are taken at the eta of the whole: in it they add up exactly
            let [b, t] = [(0., cut), (cut, 1e9)].map(|(lo, hi)| { let o = part(e, lo, hi); [o.two[1], o.yuk - o.two[1]] }); let sum = b[0] + b[1] + t[0] + t[1]; assert!((sum - all.yuk).abs() < 1e-9 && all.gap.iter().all(|g| *g > 0.));
            println!("  y'/y {:+.5}, {} | below {cut}k: spin 2 {:+.5}, scalar {:+.5} | above: spin 2 {:+.5}, scalar {:+.5} | eta {:+.4} {:+.4} {:+.4}", all.yuk, if full { "full rate     " } else { "regulator rate" }, b[0], b[1], t[0], t[1], e.phi, e.psi, e.a);
            if full { let e = [e.phi, e.psi, e.a]; for (m, name) in ["spin 2", "scalar"].iter().enumerate() { println!("  <hh> {name}, matter on simple vertices at the same p: {}", mat.iter().map(|t| format!("{:+.4}", t[0][m] + (0..3).map(|i| e[i] * t[1 + i][m]).sum::<f64>())).collect::<Vec<_>>().join(" ")); } }
        }
    }
}
