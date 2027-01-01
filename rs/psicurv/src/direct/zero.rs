//! Constants of vertices at zero momentum of h from the direct loop, not from the equation e v = -B: at a small dimension e it amplifies the inaccuracy of the solution. After a change of coordinates a constant h0 remains only in what is not covariant: in the regulators, m, w_T - w, w_S - w.
use super::{kernel::inner_value, single::*, *};
/// Shares of the non-covariant parts from which the derivatives in h0 are taken; the lines themselves are always whole.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Share { /** graviton regulator, spin 2 and scalar */ pub cut: [f64; 2], pub m: f64, pub wt: f64, pub ws: f64, /** field regulators */ pub matter: f64 }
pub const ALL: Share = Share { cut: [1.; 2], m: 1., wt: 1., ws: 1., matter: 1. };
/// Constants that enter the system: vertex with one h - ψ, phi; with two - all [y, ψ, phi] in units of f(z).
#[derive(Clone, Copy, Debug, Default)]
pub struct Start { pub one: [f64; 2], pub two: [f64; 3] }
impl Start {
    pub fn new(p: &Point, up: f64, net: (usize, usize), threads: usize) -> Start { let a = firm(p, ALL, [0.; 2], up, net, threads); let v = a.one.map(|x| x[0]); Start { one: v, two: [a.two[0][0], a.two[1][0] + v[0] / 8., a.two[2][0] + 0.5 * v[1]] } }
    /// What is not removed by redefinitions of phi and ψ.
    pub fn left(&self) -> f64 { self.two[0] - self.two[1] - 0.5 * self.two[2] }
}
/// [the loop itself, d-tilde]. one - vertex with one h, fraction of the tree one: ψ (average at s = 0, along, across), phi; two - second derivative beyond (field + 2 one) x tree: y, ψ, phi.
#[derive(Clone, Copy, Debug, Default)]
pub struct Zero { pub one: [[f64; 2]; 2], pub two: [[f64; 2]; 3] }
impl Zero {
    /// Combination that is not removed by redefinitions of phi and ψ, beyond the square of the one-h constants.
    pub fn left(&self) -> [f64; 2] { [0, 1].map(|i| self.two[0][i] - self.two[1][i] - 0.5 * self.two[2][i]) }
}
fn pairs_of(x: &[D]) -> Vec<[f64; 2]> { x.iter().map(|x| [x.0, x.1]).collect() }
/// Through derivatives of what is not covariant; field eta in the regulators - e (ψ, phi).
pub fn firm(p: &Point, share: Share, e: [f64; 2], up: f64, (nr, na): (usize, usize), threads: usize) -> Zero {
    let l = 1e-3; let pts = mesh_to(l, up, nr, na); let ps = std::slice::from_ref(p); let ep = [e[1]]; let v = Verts::new(); let sets = [(0, e[0], e[1])]; let h = modes([0., 1.])[5];
    let part = loops::quick::spread(pts.len(), threads, |i| { let (q, w) = &pts[i]; let lp = Loop::by(&v, ps, &ep, Rate::Full, &Default::default(), 5, l, q).firm_by(&share); let mut a = [D(0., 0.); PARTS]; let mut b = [D(0., 0.); 3];
        lp.single_emit(&sets, Split::No, 3..5, &mut |_, x| for k in 0..PARTS { a[k] = a[k] + x[0][k].k(*w); }); lp.emit(false, Legs::Line, &sets, Split::No, &mut |_, x| for k in 0..3 { b[k] = b[k] + x[0][k].k(*w); });
        let m = inner_value(p, &h, q, &share, e); (a, b, m.map(|x| x.map(|x| x * w))) });
    let mut o = Zero::default(); for (a, b, m) in part { let (a, b) = (pairs_of(&a), pairs_of(&b)); for i in 0..2 { o.one[0][i] += (a[1][i] + a[2][i] + a[3][i]) / 3. + m[i][0]; o.one[1][i] += a[4][i] + m[i][1]; for (k, n) in [(0, 4), (1, 2), (2, 3)] { o.two[k][i] += b[k][i] + m[i][n]; } } } o
}
/// The same directly from the loops with the real h^3 and h^4 vertices up to |q| = up, for comparison. one also contains the added term from the metric parametrization common to all fields. The loops are logarithmic, and after a change of coordinates the top is no longer a ball, hence a surface added term of order up^eta_h: it dies out slowly, firm does not have it.
pub fn plain(p: &Point, e: [f64; 2], up: f64, net: (usize, usize), threads: usize) -> Zero {
    let l = 1e-3; let p = Point { eta: e[0], ..p.clone() }; let ps = std::slice::from_ref(&p); let v = Verts::new(); let two = pairs_of(&both(&v, ps, &[e[1]], (Rate::Full, Legs::All), l, up, net.0, net.1, threads, None)[0][1]); let one = pairs_of(&vertex_at(&v, ps, &[e[1]], Rate::Full, l, up, net, threads, None)[0]); let own = pairs_of(&own_at(ps, &[e[1]], Rate::Full, l, up, net, threads)[0]);
    let mut o = Zero::default(); for i in 0..2 { o.one = [[0, 1].map(|i| (one[1][i] + one[2][i] + one[3][i]) / 3. - own[1][i]), [0, 1].map(|i| one[4][i] - own[2][i])]; o.two[0][i] = two[0][i]; o.two[1][i] = two[1][i] - (2. * o.one[0][i] + own[1][i]) / 16.; o.two[2][i] = two[2][i] - (2. * o.one[1][i] + own[2][i]) / 4.; } o
}
#[cfg(test)]
mod tests { use super::*; use super::kernel::Kernel;
    /// Two ways to get the combination of constants: via the non-covariant parts and with the real h^3 and h^4 vertices - on a state where the graviton line decays faster and there is almost no surface term; and the kernel constants without corrections are the same as here.
    #[test]
    fn constants() {
        let mut p = kernel::tests::own(); { let mut o = (**p.own.as_ref().unwrap()).clone(); let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64| b.coef(&b.z.iter().map(|z| a * (1. + z).sqrt()).collect::<Vec<_>>()); (o.c, o.d) = (f(0.02), f(0.3)); o.m = 0.05; o.cut = [0.05, -0.1]; p.own = Some(std::sync::Arc::new(o)); } let (a, b) = loops::quick::spread(2, 2, |i| if i == 0 { firm(&p, ALL, [0.; 2], UP, (5, 5), 1) } else { plain(&p, [0.; 2], UP, (5, 5), 1) }).into_iter().fold((Zero::default(), Zero::default()), |(_, b), x| (b, x));
        let big = a.left()[0].abs(); println!("{a:?}\n{b:?}\n{:?} {:?}", a.left(), b.left()); assert!(big > 1e-3, "{big}"); for i in 0..2 { let (x, y) = (a.left()[i], b.left()[i]); assert!((x - y).abs() < 0.1 * big, "{i}: {x} {y}"); assert!(((a.one[0][i] - a.one[1][i]) - (b.one[0][i] - b.one[1][i])).abs() < 0.15 * a.one[0][i].abs().max(a.one[1][i].abs()), "{a:?} {b:?}"); }
        let k = &Kernel::new(std::slice::from_ref(&p), 1, (1, 1), (5, 5), 4)[0]; let s = k.sources(None, 4).start; let v = [a.one[0][0], a.one[1][0]]; let two = [a.two[0][0], a.two[1][0] + v[0] / 8., a.two[2][0] + 0.5 * v[1]]; for i in 0..2 { assert!((s.one[i] - v[i]).abs() < 1e-4, "{s:?} {v:?}"); } for i in 0..3 { assert!((s.two[i] - two[i]).abs() < 1e-4, "{s:?} {two:?}"); }
    }
}
