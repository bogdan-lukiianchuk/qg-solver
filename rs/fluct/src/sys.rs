//! System of fluctuation equations.
/// Coefficients of the polynomial through points (divided differences).
pub fn taylor(x: &[f64], y: &[f64]) -> Vec<f64> { let n = x.len(); let mut d = y.to_vec(); for k in 1..n { for i in (k..n).rev() { d[i] = (d[i] - d[i - 1]) / (x[i] - x[i - k]); } } let mut c = vec![0.; n]; for k in (0..n).rev() { for i in (1..n).rev() { c[i] = c[i - 1] - x[k] * c[i]; } c[0] = d[k] - x[k] * c[0]; } c }
