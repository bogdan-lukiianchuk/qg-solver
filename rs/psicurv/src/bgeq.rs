//! Background equations on fluct solutions: a fixed point requires S_C(0) = S_D(0) = 0, otherwise the background couplings of R^2 and C^2 run as ln k. The Hessian on a curved background is the second variation of w R + C R^2 + D Weyl^2 with the fluctuation couplings, while the mass, the difference of w_T and w_S and the regulator c e^{-z^2} are functions of -nabla^2 (Own::rest). The rate is of the regulator alone: this is how it stands in the exact flow equation of the background.
use crate::own::Own;
use loops::{func::Jet, zero::{general, Lines}};
/// Contribution of gravitons with ghosts and of matter (4 scalars, 12 vectors, 24 Dirac fields) to S_C(0) and S_D(0); w is the coupling in the vertices with curvature, eta are the dimensions of phi, ψ, A.
#[derive(Clone, Copy, Debug)]
pub struct Back { pub grav: [f64; 2], pub matter: [f64; 2] }
impl Back { pub fn sum(&self) -> [f64; 2] { [0, 1].map(|k| self.grav[k] + self.matter[k]) } }
pub fn back(o: &Own, w: f64, a: f64, eta: [f64; 3]) -> Back { let m = kern::consts::charged(&[a, 2.], [4., 12., 24.], &[], eta); Back { grav: graviton(o, w), matter: [m[2], m[3]] } }
/// A_T, A_S, Y_T, Y_S at z.
fn four(o: &Own, w: f64, z: f64) -> [f64; 4] { let [c, d] = o.cd(z); let [t, s] = o.rest(w, z); [0.5 * z * (w + z * d[0]) + t.0[0], -0.25 * z * (w + 3. * z * c[0]) + s.0[0], t.1[0], s.1[0]] }
pub fn graviton(o: &Own, w: f64) -> [f64; 2] { assert!(!o.full, "rate is of the regulator alone"); let three = |j: &Jet| [j[0], j[1], 2. * j[2]]; let [c, d] = o.cd(0.); general(&Lines { w, at0: [c[0], d[0], d[1]], three: &|z| o.cd(z).each_ref().map(three), four: &|z| four(o, w, z) }) }
#[cfg(test)]
mod tests {
    use super::*;
    /// The denominators are halves of kappa + R at any w in the vertices, the rate is (4 - eta_h) R - 2 z R'; the numbers are on the solution D(0) = 1 (gauss 0.041/-0.08), and they cannot be confused with Own::read with its double line.
    #[test]
    fn lines() {
        let (o, a) = Own::read(include_str!("../../joint/data/s80.txt").lines().next().unwrap()); for w in [o.wt, o.ws, 0.3] { for z in [0f64, 0.4, 1.7, 6.] { let g = (-z * z).exp(); let [c, d] = o.cd(z).map(|j| j[0]); let v = 4. - o.eta + 4. * z * z; let want = [o.m + o.wt * z + d * z * z + o.cut[0] * g, o.m - 0.5 * o.ws * z - 1.5 * c * z * z + o.cut[1] * g, v * o.cut[0] * g, v * o.cut[1] * g]; for (x, y) in four(&o, w, z).iter().zip(want) { assert!((x - 0.5 * y).abs() < 1e-14, "{w} {z}: {x} {y}"); } } }
        let b = back(&o, o.wt, a, [0.; 3]); println!("{b:?}"); assert!((b.matter[0] - 4.).abs() < 1e-9 && (b.matter[1] - 292.).abs() < 1e-9); assert!((b.grav[0] - 740.2).abs() < 1. && (b.grav[1] - 124.5).abs() < 1.);
    }
}
