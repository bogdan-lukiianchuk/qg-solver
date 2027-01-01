//! Traces of matter with couplings to curvature on the wave g = diag(e^{2 s_i a}), a = (eps/2) cos px, sqrt g = 1: exact order eps^2 in three momentum blocks q - p, q, q + p. Contribution to S_D (wave 0) and S_C (wave 1) of one field.
//! Scalar: ½ (d phi)(1 + s1 R + s2 S)(d phi), ½ Tr Rdot G. Dirac: D-slash f(-D-slash^2) + r1 ½{R, D-slash} + r2 ½{S^{ab}, gamma_a nabla_b}, - Tr Rdot G. Spinors - Clifford algebra numbers with real coefficients: D-slash / i and the insertions are real.
use loops::func::{self, Jet};
use loops::sum::{dirs, grid, AMP, WAVES};
use crate::form::Form;
pub mod table;
/// Element of Cl(4): coefficients of products of gamma, the index is a bit set.
type Cl = [f64; 16];
const fn table() -> [[f64; 16]; 16] { let mut t = [[0.; 16]; 16]; let mut a = 0; while a < 16 { let mut b = 0; while b < 16 { let mut n = 0; let mut x: usize = a >> 1; while x > 0 { n += (x & b).count_ones(); x >>= 1; } t[a][b] = if n % 2 == 0 { 1. } else { -1. }; b += 1; } a += 1; } t }
static SIGN: [[f64; 16]; 16] = table();
/// SIGN[i][i ^ k]: sign of the term a_i b_{i ^ k} in component k.
static TURN: [[f64; 16]; 16] = { let s = table(); let mut o = [[0.; 16]; 16]; let mut i = 0; while i < 16 { let mut k = 0; while k < 16 { o[i][k] = s[i][i ^ k]; k += 1; } i += 1; } o };
/// Component i of factor a: in fours, inside a four the permutation c -> c ^ R is known at build time, and the loop is vectorized.
#[inline(always)]
fn crow<const R: usize>(i: usize, x: f64, b: &Cl, o: &mut Cl) { let s = &TURN[i]; for q in [0, 4, 8, 12] { let p = q ^ (i & 12); let t = [b[p + R], b[p + (1 ^ R)], b[p + (2 ^ R)], b[p + (3 ^ R)]]; for c in 0..4 { o[q + c] += x * s[q + c] * t[c]; } } }
fn cmul(a: &Cl, b: &Cl, k: f64, o: &mut Cl) { for i in 0..16 { if a[i] == 0. { continue; } let x = k * a[i]; match i & 3 { 0 => crow::<0>(i, x, b, o), 1 => crow::<1>(i, x, b, o), 2 => crow::<2>(i, x, b, o), _ => crow::<3>(i, x, b, o) } } }
fn none(a: &Cl) -> bool { a.iter().all(|x| *x == 0.) }
/// Matrix of 3 x 3 blocks, the order eps is the outer index; only what element (q, q) needs is stored: order 0 is diagonal.
type Bl = [[Cl; 3]; 3];
type Se = [Bl; 3];
const NIL: Bl = [[[0.; 16]; 3]; 3];
const NIL3: Se = [NIL; 3];
fn mul(a: &Se, b: &Se) -> Se { let mut o = [NIL; 3]; for n in 0..3 { for m in 0..=n { for i in 0..3 { for l in 0..3 { if none(&a[m][i][l]) { continue; } for j in 0..3 { if none(&b[n - m][l][j]) { continue; } cmul(&a[m][i][l], &b[n - m][l][j], 1., &mut o[n][i][j]); } } } } } o }
fn add(a: &Se, b: &Se, k: f64) -> Se { let mut o = *a; for n in 0..3 { for i in 0..3 { for j in 0..3 { for c in 0..16 { o[n][i][j][c] += k * b[n][i][j][c]; } } } } o }
/// Function of matrix l with diagonal scalar order 0; f - Taylor series around a given point.
fn func(l: &Se, f: &dyn Fn(f64) -> Jet) -> Se {
    let z: [f64; 3] = std::array::from_fn(|i| l[0][i][i][0]); let mut o = [NIL; 3]; let v = z.map(|z| f(z)[0]); for i in 0..3 { o[0][i][i][0] = v[i]; }
    let dd = |x: &[usize]| divided(&x.iter().map(|i| z[*i]).collect::<Vec<_>>(), f);
    for i in 0..3 { for j in 0..3 { let k = dd(&[i, j]); for c in 0..16 { o[1][i][j][c] = k * l[1][i][j][c]; o[2][i][j][c] = k * l[2][i][j][c]; } for m in 0..3 { if l[1][i][m].iter().any(|x| *x != 0.) { let k = dd(&[i, m, j]); cmul(&l[1][i][m], &l[1][m][j], k, &mut o[2][i][j]); } } } } o
}
/// f[x0, .., xn]: points bunched together - by a series around the middle, otherwise by definition.
fn divided(x: &[f64], f: &dyn Fn(f64) -> Jet) -> f64 {
    let (a, b) = x.iter().fold((f64::INFINITY, 0f64), |s, x| (s.0.min(*x), s.1.max(*x))); if x.len() == 1 { return f(x[0])[0]; } let m = 0.5 * (a + b); if b - a < 0.12 * m.min(1.) { let j = f(m); let mut h = [0.; func::J]; h[0] = 1.; for x in x { for k in 1..func::J { h[k] += (x - m) * h[k - 1]; } } let n = x.len() - 1; return (n..func::J).map(|k| j[k] * h[k - n]).sum(); }
    let mut s = x.to_vec(); s.sort_by(f64::total_cmp); (divided(&s[1..], f) - divided(&s[..s.len() - 1], f)) / (s[s.len() - 1] - s[0])
}
fn inv(a: &Se) -> Se { // order 0 is diagonal, its blocks are a vector (Dirac) or a number: the inverse is the block itself divided by the square
    let mut g = [NIL; 3]; for i in 0..3 { let x = a[0][i][i]; let n: f64 = x.iter().map(|v| v * v).sum(); g[0][i][i] = x.map(|v| v / n); } let mut z = [NIL; 3]; z[0] = g[0]; let mut h = *a; h[0] = NIL; let t = mul(&z, &mul(&h, &z)); let u = mul(&t, &mul(&h, &z)); add(&add(&z, &t, -1.), &u, 1.)
}
/// Wave curvature: the coefficient of eps cos px and the constant at eps^2 for R and four S^{aa}.
fn curv(s: &[f64; 4], p: f64) -> ([f64; 2], [[f64; 2]; 4]) {
    let pp = p * p; let mut r = [[[0.; 2]; 4]; 4]; for i in 1..4 { let x = [s[i] * pp / 2., -(s[0] * s[i] + s[i] * s[i]) * pp / 8.]; r[0][i] = x; r[i][0] = x; for j in 1..4 { if i != j { r[i][j] = [0., -s[i] * s[j] * pp / 8.]; } } }
    let ric: [[f64; 2]; 4] = std::array::from_fn(|i| std::array::from_fn(|n| (0..4).map(|j| r[i][j][n]).sum())); let t: [f64; 2] = std::array::from_fn(|n| (0..4).map(|i| ric[i][n]).sum()); (t, std::array::from_fn(|i| std::array::from_fn(|n| ric[i][n] - t[n] / 4.)))
}
/// Function of the coordinate e^{-k s a} (v0 + v1 eps cos + v2 eps^2): elements between blocks by orders [order][|i - j|]. On the diagonal of order 2 - the average; the pairs q - p, q + p do not enter (q, q).
fn wavef(ks: f64, v: [f64; 3]) -> [[f64; 2]; 3] { [[v[0], 0.], [0., 0.5 * (v[1] - 0.5 * ks * v[0])], [v[0] * ks * ks / 16. - 0.25 * ks * v[1] + v[2], 0.]] }
fn place(o: &mut Se, w: [[f64; 2]; 3], x: impl Fn(usize, usize) -> Cl) { for i in 0..3usize { for j in 0..3usize { let d = i.abs_diff(j); if d > 1 { continue; } let c = x(i, j); for n in 0..3 { if w[n][d] != 0. { for k in 0..16 { o[n][i][j][k] += w[n][d] * c[k]; } } } } } }
/// U+ (lead + c0 v0 + c1 v1) U - lead - c1 v1 at U = 1 - c0 m + ½ c0^2 m^2, mt = m+: factors of c0, c0^2 and c0 c1.
fn changed(lead: &Se, v: &[Se; 2], m: &Se, mt: &Se) -> [Se; 3] { let (lm, ml) = (mul(lead, m), mul(mt, lead)); let one = add(&add(&v[0], &lm, -1.), &ml, -1.); let two = add(&add(&add(&add(&mul(mt, &lm), &mul(mt, &ml), 0.5), &mul(&lm, m), 0.5), &mul(mt, &v[0]), -1.), &mul(&v[0], m), -1.); let mix = add(&add(&NIL3, &mul(mt, &v[1]), -1.), &mul(&v[1], m), -1.); [one, two, mix] }
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Kind { Scalar, Dirac }
/// Contribution of one field to S at couplings c = (at R, at S); eta - dimension of the field in the regulator. The pole from M_F is not subtracted.
/// pull - the scheme where the coupling to R is held at zero by a field redefinition (ψ -> (1 + ½ gamma R) ψ at every step): there are no insertions with R in the operator, and the regulator rate R_k receives c[0] ½{R, b(..) R_k}, b = pull (Form::pull).
/// The operator is then U+ K U, U = exp(-M), M = ½ r1(..) R: the coupling to R in first order goes away, but what the redefinition does not remove remains, - for the scalar ¼ s phi^2 box R in first order, for both fields the R^2 terms (changed). Without second order a constant phi would stop being a zero mode.
/// forms - couplings as functions of the field momentum; for the scalar ½{s(-nabla^2), insertion}, for Dirac ½{R, r1(-D-slash^2) D-slash} (the same operator as in the sources) and ½{r2(-D-slash^2), V_S}; then c are the factors of them.
pub fn trace(p: f64, wave: usize, kind: Kind, cs: &[[f64; 2]], a: f64, eta: f64, dens: f64, forms: Option<&[Form; 2]>, pull: Option<&Form>) -> Vec<f64> {
    let s = WAVES[wave]; let ds = dirs(wave); let (r, sm) = curv(&s, p); let mut out = vec![0.; cs.len()];
    let reg = |z: f64| -> (Jet, Jet, Jet) { let v = func::var(z); let zz = func::mul(&v, &v); let r = func::mulk(&func::exp(&func::mulk(&zz, -1.)), a); let rd = func::mul(&func::mulk(&r, 2.), &func::add(&func::con(1.), &func::mulk(&zz, 2.))); (v, r, rd) };
    let full = |z: f64| -> Jet { let (v, r, _) = reg(z); let p = func::add(&v, &r); if kind == Kind::Scalar { p } else { func::sqrt(&func::div(&p, &v)) } };
    let vel = |z: f64| -> Jet { let (v, r, rd) = reg(z); if kind == Kind::Scalar { func::add(&rd, &func::mulk(&r, -eta)) } else { let p = func::add(&v, &r); let f = func::sqrt(&func::div(&p, &v)); func::add(&func::div(&rd, &func::mulk(&func::sqrt(&func::mul(&p, &v)), 2.)), &func::mulk(&func::add(&f, &func::con(-1.)), -eta)) } };
    for (qx, qy, wt) in grid(p, dens) { for d in &ds { let k: [[f64; 4]; 3] = std::array::from_fn(|j| [qx + p * (j as f64 - 1.), qy * d[0], qy * d[1], qy * d[2]]); if k.iter().any(|k| k.iter().map(|x| x * x).sum::<f64>() < 1e-16) { continue; }
        let (mut lead, mut v) = ([NIL; 3], [[NIL; 3]; 2]);
        for i in 0..4 { let sc = |a: usize, b: usize| -> Cl { let mut c = [0.; 16]; if kind == Kind::Scalar { c[0] = k[a][i] * k[b][i]; } else { c[1 << i] = 0.5 * (k[a][i] + k[b][i]); } c }; let e = if kind == Kind::Scalar { 2. * s[i] } else { s[i] }; place(&mut lead, wavef(e, [1., 0., 0.]), sc); place(&mut v[0], wavef(e, [0., r[0], r[1]]), sc); place(&mut v[1], wavef(e, [0., sm[i][0], sm[i][1]]), sc); }
        let (top, dot) = if kind == Kind::Scalar { if let Some(f) = forms { for (v, f) in v.iter_mut().zip(f) { let g = func(&lead, &|z| f.jet(z)); *v = add(&NIL3, &add(&mul(&g, v), &mul(v, &g), 1.), 0.5); } } (func(&lead, &full), func(&lead, &vel)) } else { let l = mul(&lead, &lead); if let Some(f) = forms { let n = mul(&lead, &func(&l, &|z| f[0].jet(z))); let mut x = NIL3; place(&mut x, wavef(0., [0., r[0], r[1]]), |_, _| { let mut c = [0.; 16]; c[0] = 1.; c }); v[0] = add(&NIL3, &add(&mul(&x, &n), &mul(&n, &x), 1.), 0.5); let g = func(&l, &|z| f[1].jet(z)); v[1] = add(&NIL3, &add(&mul(&g, &v[1]), &mul(&v[1], &g), 1.), 0.5); } (mul(&lead, &func(&l, &full)), mul(&lead, &func(&l, &vel))) }; let mult = if kind == Kind::Scalar { 0.5 } else { -4. };
        let mut x = NIL3; if pull.is_some() { place(&mut x, wavef(0., [0., r[0], r[1]]), |_, _| { let mut c = [0.; 16]; c[0] = 1.; c }); } let both = |n: &Se| add(&NIL3, &add(&mul(&x, n), &mul(n, &x), 1.), 0.5);
        let rest = pull.map(|_| { let f = &forms.expect("the pull scheme needs coupling functions")[0]; let l = if kind == Kind::Scalar { lead } else { mul(&lead, &lead) }; let g = func(&l, &|z| f.jet(z)); changed(&lead, &v, &add(&NIL3, &mul(&g, &x), 0.5), &add(&NIL3, &mul(&x, &g), 0.5)) });
        let own = pull.map(|b| { let l = if kind == Kind::Scalar { lead } else { mul(&lead, &lead) }; let n = func(&l, &|z| { let (v, r, _) = reg(z); let r = if kind == Kind::Scalar { r } else { func::add(&func::sqrt(&func::div(&func::add(&v, &r), &v)), &func::con(-1.)) }; func::mul(&b.jet(z), &r) }); let n = if kind == Kind::Scalar { n } else { mul(&lead, &n) }; both(&n) });
        for (o, c) in out.iter_mut().zip(cs) { let (m, d) = match &own { Some(w) => { let [a, b, d] = rest.as_ref().unwrap(); (add(&add(&add(&top, a, c[0]), b, c[0] * c[0]), d, c[0] * c[1]), add(&dot, w, c[0])) }, None => (add(&top, &v[0], c[0]), dot) }; *o += mult * wt / ds.len() as f64 * mul(&d, &inv(&add(&m, &v[1], c[1])))[2][1][1][0]; } } }
    out.iter().map(|x| x * AMP[wave] / p.powi(4)).collect()
}
/// Second-degree polynomial in the couplings: [1, c0, c1, c0^2, c0 c1, c1^2] - exact, because eps^2 does not allow more than two insertions.
pub fn response(p: f64, wave: usize, kind: Kind, a: f64, eta: f64, dens: f64, forms: Option<&[Form; 2]>, pull: Option<&Form>) -> [f64; 6] { let v = trace(p, wave, kind, &[[0., 0.], [1., 0.], [-1., 0.], [0., 1.], [0., -1.], [1., 1.]], a, eta, dens, forms, pull); let (a0, a1, b1) = (v[0], 0.5 * (v[1] - v[2]), 0.5 * (v[3] - v[4])); let (a2, b2) = (0.5 * (v[1] + v[2]) - a0, 0.5 * (v[3] + v[4]) - a0); [a0, a1, b1, a2, v[5] - a0 - a1 - b1 - a2 - b2, b2] }
/// Shift of M_F per unit coupling to R for one field (or from a momentum function): 6 x order R of the trace on S^4.
pub fn mass(kind: Kind, a: f64, eta: f64, form: Option<&Form>) -> f64 { crate::point::line(8).iter().map(|(z, w)| { let r = a * (-z * z).exp(); let p = z + r; let rd = 2. * r * (1. + 2. * z * z); w * form.map_or(1., |f| f.at(*z)) * if kind == Kind::Scalar { -3. * z * z * (rd - eta * r) / (p * p) } else { let f = (p / z).sqrt(); 24. * z * (0.5 * rd / (p * z).sqrt() - eta * (f - 1.)) / (f * f) } }).sum() }
/// The same in the scheme where the coupling to R is held at zero: b = pull. At eta = 0 and b = -2 (r + z r') this is 48 int z (r + z r') (1 - sqrt(z / P)) dz for Dirac against 48 int z (2 r + z r') (..) dz in mass.
pub fn mass_pull(kind: Kind, a: f64, b: &Form) -> f64 { crate::point::line(8).iter().map(|(z, w)| { let p = z + a * (-z * z).exp(); w * z * b.at(*z) * if kind == Kind::Scalar { 3. * (1. - z / p) } else { -24. * (1. - (z / p).sqrt()) } }).sum() }
#[cfg(test)]
mod tests {
    use super::*;
    /// changed against the direct product U+ K U, blocks are arbitrary, order 0 is diagonal.
    #[test]
    fn replaced() {
        let mut n = 1u64; let mut rnd = || { n = n.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (n >> 40) as f64 / 2f64.powi(24) - 0.5 }; let mut any = |zero: bool| -> Se { let mut o = NIL3; for k in 0..3usize { for i in 0..3usize { for j in 0..3usize { if (k == 0 && (i != j || zero)) || i.abs_diff(j) != k % 2 { continue; } for c in 0..16 { o[k][i][j][c] = rnd(); } } } } o };
        let (lead, v, m, mt) = (any(false), [any(true), any(true)], any(true), any(true)); let [a, b, d] = changed(&lead, &v, &m, &mt); let c = [0.7, -0.4]; let mut one = NIL3; for i in 0..3 { one[0][i][i][0] = 1.; } let u = |m: &Se| add(&add(&one, m, -c[0]), &mul(m, m), 0.5 * c[0] * c[0]);
        let k = add(&add(&lead, &v[0], c[0]), &v[1], c[1]); let x = mul(&mul(&u(&mt), &k), &u(&m)); let y = add(&add(&add(&add(&lead, &v[1], c[1]), &a, c[0]), &b, c[0] * c[0]), &d, c[0] * c[1]); for k in 0..3 { for i in 0..3 { for j in 0..3 { for q in 0..16 { assert!((x[k][i][j][q] - y[k][i][j][q]).abs() < 1e-12); } } } }
    }
}
