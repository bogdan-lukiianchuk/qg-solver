//! Two-particle cut: an independent prediction of the kernel at tau > 1.
//! At p^2 = -s and propagator 1/(l^2 + lam^2) the imaginary part of the two-loop Gamma2 is the kernel itself at tau = lam^2/s. At tau > 1 a graviton of mass lam cannot be produced,
//! the cut over two scalars remains: one loop x 2 Re V. Im V - the J = 2 partial wave of graviton exchange in the t channel, as lam -> 0 it equals G s/2 (ln(s/lam^2) - 3).
use crate::num::*;
/// Least squares by Gram - Schmidt orthogonalization with repetition; the columns are pre-normalized.
pub fn lsq(a: &[Vec<f64>], y: &[f64]) -> Vec<f64> {
    let (m, n) = (a.len(), a[0].len()); let mut q: Vec<Vec<f64>> = (0..n).map(|j| (0..m).map(|i| a[i][j]).collect()).collect(); let mut r = vec![vec![0.; n]; n]; let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    for j in 0..n { for _ in 0..3 { for i in 0..j { let d = dot(&q[i], &q[j]); r[i][j] += d; let qi = q[i].clone(); for (x, y) in q[j].iter_mut().zip(&qi) { *x -= d * y; } } } let l = dot(&q[j], &q[j]).sqrt(); r[j][j] = l; for x in &mut q[j] { *x /= l; } }
    let mut res = y.to_vec(); let mut b = vec![0.; n]; for _ in 0..3 { for j in 0..n { let d = dot(&q[j], &res); b[j] += d; for (x, y) in res.iter_mut().zip(&q[j]) { *x -= d * y; } } }
    for j in (0..n).rev() { for k in j + 1..n { b[j] -= r[j][k] * b[k]; } b[j] /= r[j][j]; } b
}
/// Im V/(G lam^2), sg = s/lam^2: (sg/4) int P2(x) (1 + x)/(1 - x + 2/sg) dx = (sg/2)(1 + a) Q2(a), a = 1 + 2/sg.
pub fn im_v(sg: f64) -> f64 { let (e, a) = (2. / sg, 1. + 2. / sg); if a < 3. { 0.5 * sg * (1. + a) * (0.25 * (3. * a * a - 1.) * ((2. + e) / e).ln() - 1.5 * a) } else { gl(24, -1., 1.).iter().map(|(x, w)| w * 0.5 * (3. * x * x - 1.) * ((1. + x) / (a - x) - (1. + x) / a)).sum::<f64>() * sg / 4. } }
/// Re V/(G lam^2) with two subtractions at zero: sg^2/pi P int Im V/(sg'^2 (sg' - sg)).
pub fn re_v(sg: f64) -> f64 { let f = |x: f64| im_v(x) / (x * x); (0..30).flat_map(|i| gl(12, i as f64, i as f64 + 1.)).map(|(z, w)| w * (f(sg * z.exp()) / -(-z).exp_m1() - f(sg * (-z).exp()) / z.exp_m1())).sum::<f64>() * sg * sg / PI }
#[cfg(test)]
mod tests { use super::*;
    /// The limit lam -> 0 is the number without the s-channel exchange (3 instead of 3 + 1/60).
    #[test]
    fn soft_limit() { let s = 1e8; assert!((2. * im_v(s) / s - (s.ln() - 3.)).abs() < 1e-5); }
    /// A dispersion integral cannot be checked on a known function, therefore - on a difference: V(sg) with a third subtraction at another point.
    #[test]
    fn dispersion() { // for large sg: V = sg [-(L^2 - pi^2)/(4 pi) + 3 L/(2 pi)] + a sg + b ln + ..., L = ln sg
        let g = |s: f64| { let l = s.ln(); re_v(s) / s + (l * l - PI * PI) / (4. * PI) - 1.5 * l / PI }; let (a, b) = (g(1e5), g(1e6)); println!("{a} {b}"); assert!((a - b).abs() < 1e-3); }
    /// Kernel at tau > 1 against the cut: k - ln tau k_log = c Re V + sum_j a_j sg^j + (b0 + b1 sg) ln sg, c = -pi/120. The polynomial - local terms: j = -2..1 and UV logarithms of the vertex,
    /// j = 2, 3 - contact terms with l l/lam^2, l l l l/lam^4 from the spin 2 projector.
    #[test]
    fn two_particle_cut() {
        let sg: Vec<f64> = gl(16, 0.05, 0.8).iter().map(|x| x.0).collect(); let k = crate::kernel::table(&sg.iter().map(|x| 1. / x).collect::<Vec<_>>(), crate::kernel::Prec { nx: 32, nf: 40, slow: false, all: true }, 2, &[crate::spin::Field::Scalar]);
        let y: Vec<f64> = k.iter().zip(&sg).map(|(k, s)| (k[0], s)).map(|(k, s)| (k.full[0] - k.full[1] / 6.) + s.ln() * (k.log[0] - k.log[1] / 6.)).collect();
        let fit = |with: bool| { let a: Vec<Vec<f64>> = sg.iter().map(|&s| { let mut r: Vec<f64> = (-2..4).map(|j| s.powi(j)).collect(); r.extend([s.ln(), s * s.ln()]); if with { r.push(re_v(s)); } r }).collect(); let c = lsq(&a, &y); let e = a.iter().zip(&y).map(|(r, y)| (r.iter().zip(&c).map(|(a, b)| a * b).sum::<f64>() - y).abs()).fold(0., f64::max); println!("cut {with}: deviation {e:.2e}, coefficients {c:.7?}; pi/120 = {:.7}", PI / 120.); (e, c) };
        let (e, c) = fit(true); assert!(e < 1e-12 && (c[8] * 120. / PI + 1.).abs() < 1e-4); assert!(fit(false).0 > 1e4 * e);
    }
    /// ln mu^2 cancels with the radiation: the vertex itself contains ln^2 tau, while the full kernel at tau -> 0 is finite.
    #[test]
    fn soft_logs_cancel() { let k = |t: f64| { let k = crate::kernel::kernel(t, crate::kernel::Prec { nx: 12, nf: 40, slow: false, all: true }, &[crate::spin::Field::Scalar])[0]; k.full[0] - k.full[1] / 6. }; let (a, b, c) = (k(1e-3), k(1e-5), k(1e-6)); println!("k(0) = {a:.8} {b:.8} {c:.8}"); assert!((b - c).abs() < 1e-5 && (a - c).abs() < 1e-3); let v = re_v(1e6) / 1e6; assert!(v < -2.); }
}
