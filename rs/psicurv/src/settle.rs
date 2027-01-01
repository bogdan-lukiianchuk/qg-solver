//! Two field couplings of order R together with its dimension at fixed gravity.
use crate::form::*;
pub type Pair = [Form; 2];
/// Field momenta at which the sources are taken.
pub const LS: [f64; 8] = [0.1, 0.25, 0.45, 0.65, 0.85, 1.05, 1.45, 2.05];
/// Coefficients of the sources at one momentum (swift::Table::poly).
pub type Loops = [[[f64; 10]; 2]; 6];
fn scaled(q: &Pair, s: f64) -> Pair { q.each_ref().map(|f| Form(f.0.iter().map(|x| s * x).collect())) }
pub struct Found { pub share: f64, pub q: Pair, pub eta: f64, /** largest residuals of two identities */ pub worst: [f64; 2], pub runs: usize }
/// Field couplings together with its eta: the loop contains share x the resulting coupling at z = at. The share grows from 0 to 1; three unknowns - by the Newton method with Broyden updates, the Jacobian by differences - at the start of each share.
/// own(couplings, eta) - the dimension at these couplings; eta in the second argument - the one in the regulator.
pub fn settle(start: f64, c: &[Loops], at: f64, pull: bool, own: &dyn Fn(&Pair, f64) -> f64) -> Found {
    let mut runs = 0; let mut out = |s: f64, x: &[f64; 3]| -> ([f64; 3], Pair, [f64; 2]) { runs += 1; let o: Vec<[f64; 6]> = c.iter().map(|c| std::array::from_fn(|i| crate::flow::at(&c[i], [if pull { 0. } else { x[0] }, x[1]], x[2]))).collect(); let q = series(&LS, &o, x[2]); let e = own(&scaled(&q, s), x[2]); let w = o.iter().fold([0f64; 2], |m, v| { let big = 0.1 + v[0].abs() + v[1].abs(); [m[0].max(v[4].abs() / big), m[1].max(v[5].abs() / big)] }); ([x[0] - s * q[0].at(at), x[1] - s * q[1].at(at), x[2] - e], q, w) };
    let solve = |m: &[[f64; 3]; 3], g: &[f64; 3]| -> [f64; 3] { loops::func::solve(m.iter().map(|r| r.to_vec()).collect(), g.to_vec()).try_into().unwrap() };
    let mut x = [0., 0., start]; let (mut share, mut step) = (0f64, 0.34f64); let mut keep = ([Form(vec![0.]), Form(vec![0.])], [0f64; 2]); let mut back: Option<(f64, [f64; 3])> = None;
    loop { let s = (share + step).min(1.); let from = if share == 0. && back.is_none() { let g = out(s, &x).0; [x[0] - g[0], x[1] - g[1], x[2] - g[2]] } else { back.map_or(x, |(s0, y)| std::array::from_fn(|i| x[i] + (s - share) / (share - s0) * (x[i] - y[i]))) };
        let mut y = from; let (mut g, mut q, mut w) = out(s, &y); let mut m = [[0.; 3]; 3]; for j in 0..3 { let h = 1e-3 * (1. + y[j].abs()); let mut u = y; u[j] += h; let k = out(s, &u).0; for i in 0..3 { m[i][j] = (k[i] - g[i]) / h; } }
        let mut good = false; for _ in 0..14 { let size = g.iter().fold(0f64, |a, b| a.max(b.abs())); if size < 1e-5 * (1. + y[0].abs() + y[1].abs()) { good = true; break; } if !(size < 1e4) { break; } let d = solve(&m, &g).map(|x| -x); for i in 0..3 { y[i] += d[i]; } let o = out(s, &y); let dd: f64 = d.iter().map(|x| x * x).sum(); for i in 0..3 { for j in 0..3 { m[i][j] += o.0[i] * d[j] / dd; } } (g, q, w) = o; }
        if good { back = Some((share, x)); x = y; share = s; keep = (q, w); step *= 1.6; if share >= 1. { break; } } else { step *= 0.4; if step < 0.01 { break; } } }
    Found { share, q: keep.0, eta: x[2], worst: keep.1, runs }
}
