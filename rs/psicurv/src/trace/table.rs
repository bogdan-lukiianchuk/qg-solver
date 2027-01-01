//! Matter response as a polynomial in the coefficients of the coupling functions. trace depends on them exactly quadratically (eps^2 does not allow more than two insertions), on eta linearly, on the point state not at all. So the q grid is traversed once for each (p, wave, field, a, density, scheme), after that the response is a contraction.
use super::*;
/// Terms of Form: u^k, k = 0..K. Form::pull has one more of them than the coupling itself.
pub const K: usize = 9;
const N: usize = 2 * K;
/// The first index - regulator rate (without eta and at eta). one, two - insertions into the operator: u^k at R, then at S; two[i][j] for i <= j. own, mix - insertion of the pull scheme into the rate, alone and together with the insertions. In the pull scheme the insertion at R is what the redefinition does not remove (for Dirac - nothing), and two also holds the second order of the redefinition (trace::changed).
#[derive(Clone)]
pub struct Table { pub pull: bool, base: [f64; 2], one: [[f64; N]; 2], two: [[[f64; N]; N]; 2], own: [f64; K], mix: [[f64; N]; K] }
/// Element (1, 1) of the product a b in order 2, coefficient of 1. sq - signs of gamma^2.
fn corner(a: &Se, b: &Se) -> f64 { let mut o = 0.; for m in 0..3 { for l in 0..3 { let (x, y) = (&a[m][1][l], &b[2 - m][l][1]); o += scal(x, y); } } o }
/// The same for orders 1 and 1.
fn cross(a: &Se, b: &Se) -> f64 { let mut o = 0.; for l in 0..3 { o += scal(&a[1][1][l], &b[1][l][1]); } o }
/// Coefficient of 1 in a b, with four accumulators.
#[inline(always)]
fn scal(a: &Cl, b: &Cl) -> f64 { let mut s = [0.; 4]; for q in [0, 4, 8, 12] { for c in 0..4 { s[c] += a[q + c] * b[q + c] * TURN[q + c][0]; } } (s[0] + s[1]) + (s[2] + s[3]) }
/// Part of the insertion common to R and S: ½ {x, n}.
fn both(x: &Se, n: &Se) -> Se { add(&NIL3, &add(&mul(x, n), &mul(n, x), 1.), 0.5) }
impl Table {
    pub fn new(p: f64, wave: usize, kind: Kind, a: f64, dens: f64, pull: bool) -> Table {
        let s = WAVES[wave]; let ds = dirs(wave); let (r, sm) = curv(&s, p); let mut o = Table { pull, base: [0.; 2], one: [[0.; N]; 2], two: [[[0.; N]; N]; 2], own: [0.; K], mix: [[0.; N]; K] };
        let reg = |z: f64| -> (Jet, Jet, Jet) { let v = func::var(z); let zz = func::mul(&v, &v); let r = func::mulk(&func::exp(&func::mulk(&zz, -1.)), a); let rd = func::mul(&func::mulk(&r, 2.), &func::add(&func::con(1.), &func::mulk(&zz, 2.))); (v, r, rd) };
        let gain = |z: f64| -> Jet { let (v, r, _) = reg(z); func::sqrt(&func::div(&func::add(&v, &r), &v)) }; // sqrt(P / z)
        let full = |z: f64| -> Jet { let (v, r, _) = reg(z); if kind == Kind::Scalar { func::add(&v, &r) } else { gain(z) } };
        let vel = [&|z: f64| -> Jet { let (v, r, rd) = reg(z); if kind == Kind::Scalar { rd } else { func::div(&rd, &func::mulk(&func::sqrt(&func::mul(&func::add(&v, &r), &v)), 2.)) } } as &dyn Fn(f64) -> Jet, &|z: f64| -> Jet { if kind == Kind::Scalar { func::mulk(&reg(z).1, -1.) } else { func::add(&func::con(1.), &func::mulk(&gain(z), -1.)) } }];
        let amp = AMP[wave] / p.powi(4) * if kind == Kind::Scalar { 0.5 } else { -4. } / ds.len() as f64;
        for (qx, qy, wt) in grid(p, dens) { for d in &ds { let k: [[f64; 4]; 3] = std::array::from_fn(|j| [qx + p * (j as f64 - 1.), qy * d[0], qy * d[1], qy * d[2]]); if k.iter().any(|k| k.iter().map(|x| x * x).sum::<f64>() < 1e-16) { continue; } let wt = wt * amp;
            let (mut lead, mut v) = (NIL3, [NIL3; 2]); for i in 0..4 { let sc = |a: usize, b: usize| -> Cl { let mut c = [0.; 16]; if kind == Kind::Scalar { c[0] = k[a][i] * k[b][i]; } else { c[1 << i] = 0.5 * (k[a][i] + k[b][i]); } c }; let e = if kind == Kind::Scalar { 2. * s[i] } else { s[i] }; place(&mut lead, wavef(e, [1., 0., 0.]), sc); place(&mut v[0], wavef(e, [0., r[0], r[1]]), sc); place(&mut v[1], wavef(e, [0., sm[i][0], sm[i][1]]), sc); }
            let mut x = NIL3; place(&mut x, wavef(0., [0., r[0], r[1]]), |_, _| { let mut c = [0.; 16]; c[0] = 1.; c }); let l = if kind == Kind::Scalar { lead } else { mul(&lead, &lead) }; let odd = |n: Se| if kind == Kind::Scalar { n } else { mul(&lead, &n) };
            // powers of u - by products: functions of one matrix multiply as matrices
            let u = func(&l, &|z| func::div(&func::con(1.), &func::add(&func::var(z), &func::con(1.)))); let mut g = vec![NIL3]; for b in &mut g[0][0].iter_mut().enumerate() { b.1[b.0][0] = 1.; } for i in 1..K { let n = mul(&g[i - 1], &u); g.push(n); }
            let top = odd(func(&l, &full)); let back = inv(&top); let dot = vel.map(|f| mul(&odd(func(&l, f)), &back)); for i in 0..2 { o.base[i] += wt * at(&dot[i]); }
            let from = if pull && kind == Kind::Dirac { K } else { 0 }; let ins: Vec<Se> = (from..N).map(|i| { let g = &g[i % K]; if i >= K { both(g, &v[1]) } else if kind == Kind::Scalar { let r = both(g, &v[0]); if pull { add(&r, &both(&x, &mul(&lead, g)), -1.) } else { r } } else { both(&x, &mul(&lead, g)) } }).collect();
            // D G V G and D G V G V' G: order zero of the insertions is empty
            let ig: Vec<Se> = ins.iter().map(|v| mul(v, &back)).collect(); let dg: Vec<[Se; 2]> = ig.iter().map(|v| [0, 1].map(|i| low(&dot[i], v))).collect();
            for (i, y) in ig.iter().enumerate() { for e in 0..2 { o.one[e][from + i] -= wt * corner(&dot[e], y); for (j, z) in ig.iter().enumerate() { let t = wt * cross(&dg[i][e], z); let (i, j) = (from + i.min(j), from + i.max(j)); o.two[e][i][j] += t; } } }
            if pull { let c = if kind == Kind::Scalar { NIL3 } else { let mut c = NIL3; for b in c[0].iter_mut().enumerate() { b.1[b.0][0] = -1.; } c }; let base = odd(add(&c, &func(&l, &|z| if kind == Kind::Scalar { reg(z).1 } else { gain(z) }), 1.)); for i in 0..K { let w = mul(&both(&x, &mul(&base, &g[i])), &back); o.own[i] += wt * at(&w); for (j, y) in ig.iter().enumerate() { o.mix[i][from + j] -= wt * cross(&w, y); } }
                // second order of the redefinition in (1, 1): m = ½ u^i R, m+ = ½ R u^i through blocks l = 0, 2; the scalar is cyclic, so D G and G are collected on the left
                let cl = |a: &Cl, b: &Cl| -> Cl { let mut o = [0.; 16]; cmul(a, b, 1., &mut o); o }; let sum = |a: &Cl, p: f64, b: &Cl, q: f64| -> Cl { std::array::from_fn(|c| p * a[c] + q * b[c]) }; let left = [0, 1].map(|e| cl(&back[0][1][1], &dot[e][0][1][1]));
                let v0: Vec<Se> = (0..K).map(|i| if kind == Kind::Scalar { both(&g[i], &v[0]) } else { both(&x, &mul(&lead, &g[i])) }).collect(); let l0 = |i: usize| &lead[0][i][i]; let half = |i: usize, at: usize, f: usize, t: usize| x[1][f][t].map(|c| 0.5 * g[i][0][at][at][0] * c);
                for l in [0, 2] { let out: Vec<Cl> = (0..K).map(|i| half(i, l, 1, l)).collect(); // m+ (1 <- l)
                    let to: Vec<Cl> = (0..K).map(|j| half(j, l, l, 1)).collect(); // m (l <- 1)
                    let rest: Vec<Cl> = (0..K).map(|j| { let a = sum(&cl(l0(l), &to[j]), 1., &cl(&half(j, 1, l, 1), l0(1)), 0.5); sum(&a, 1., &v0[j][1][l][1], -1.) }).collect(); let tail: Vec<Cl> = (0..K).map(|i| sum(&cl(l0(1), &half(i, 1, 1, l)), 0.5, &v0[i][1][1][l], -1.)).collect();
                    for e in 0..2 { for i in 0..K { let (a, b) = (cl(&left[e], &out[i]), cl(&left[e], &tail[i])); for j in 0..K { o.two[e][i][j] -= wt * (scal(&a, &rest[j]) + scal(&b, &to[j])); o.two[e][i][K + j] += wt * (scal(&a, &ins[ins.len() - K + j][1][l][1]) + scal(&cl(&left[e], &ins[ins.len() - K + j][1][1][l]), &to[i])); } } } } }
        } } o
    }
    /// The same as response: [1, c0, c1, c0^2, c0 c1, c1^2]; b - Form::pull in the pull scheme.
    pub fn at(&self, eta: f64, forms: &[Form; 2], b: Option<&Form>) -> [f64; 6] {
        assert!(b.is_some() == self.pull, "table of another scheme"); let row = |f: &Form| -> [f64; K] { assert!(f.0.len() <= K, "the coupling has more than {K} terms"); std::array::from_fn(|i| f.0.get(i).copied().unwrap_or(0.)) }; let f = [row(&forms[0]), row(&forms[1])]; let e = |x: [f64; 2]| x[0] + eta * x[1];
        let one = |s: usize| (0..K).map(|i| f[s][i] * e([0, 1].map(|n| self.one[n][s * K + i]))).sum::<f64>(); let two = |s: usize, t: usize| (0..K).map(|i| (0..K).map(|j| f[s][i] * f[t][j] * e([0, 1].map(|n| self.two[n][s * K + i][t * K + j]))).sum::<f64>()).sum::<f64>();
        let base = e(self.base); if let Some(b) = b { let b = row(b); let mix = |s: usize| (0..K).map(|i| (0..K).map(|j| b[i] * f[s][j] * self.mix[i][s * K + j]).sum::<f64>()).sum::<f64>(); return [base, one(0) + (0..K).map(|i| b[i] * self.own[i]).sum::<f64>(), one(1), two(0, 0) + mix(0), two(0, 1) + mix(1), two(1, 1)]; } [base, one(0), one(1), two(0, 0), two(0, 1), two(1, 1)]
    }
}
/// Element (1, 1) of order 2 at 1.
fn at(a: &Se) -> f64 { a[2][1][1][0] }
/// Order 1 of the product of a diagonal order 0 by the insertion: only row 1.
fn low(d: &Se, v: &Se) -> Se { let mut o = NIL3; for j in 0..3 { cmul(&d[0][1][1], &v[1][1][j], 1., &mut o[1][1][j]); } o }
