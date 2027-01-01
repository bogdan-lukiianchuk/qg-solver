//! ψ loop on the conformal wave g = e^{2 om} delta to first order in om and up to third order in external momenta. Gauge tr h = 0, the longitudinal part is a gradient; s = 0, g = e^{2 om} e^H.
//! The loop momentum is taken as unity: the geometry does not depend on z, z enters only through the functions. The answer is the coefficient of i in the operator, vector V: order t^3 is integrated with dz, order t^1 - with z dz (and 1/16 pi^2).
use crate::{geo::*, num::*};
/// Monomials rho1^i rho2^j.
pub const MON: [(usize, usize); 10] = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)];
const EX: [(usize, usize); 3] = [(0, 0), (1, 0), (0, 1)];
fn mon(xs: &[usize]) -> usize { let e = xs.iter().fold((0, 0), |s, x| (s.0 + EX[*x].0, s.1 + EX[*x].1)); MON.iter().position(|m| *m == e).unwrap() }
/// Functions at a given z, argument x = k^2 / z around 1. a - denominators A with regulator, rho - the regulators themselves, tau parts - rates Y; psi - z G_ψ(z x); c, d - z^2 C(z x), z^2 D(z x); c0, d0 - values and slopes at zero in the same units; w - w z.
pub struct Fs { pub z: f64, pub g: [F; 2], pub rho: [F; 2], pub psi: F, pub c: F, pub d: F, pub c0: [N; 2], pub d0: [N; 2], pub w: N }
fn triad(k: &V, seed: &[[f64; 4]; 3]) -> [V; 3] { let mut o: Vec<V> = vec![unitv(k)]; for s in seed { let mut v: V = s.map(N::r); for u in &o { let d = dot(u, &v); v = lin(N::r(1.), &v, -d, u); } o.push(unitv(&v)); } [o[1], o[2], o[3]] }
fn unitv(k: &V) -> V { let n = dot(k, k).sqrt().inv(); k.map(|x| x * n) }
/// Five TT modes and the scalar sqrt(4/3) (n n - 1/4).
pub fn modes_at(k: &V) -> [M; 6] { modes(k, &[[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.]]) }
fn modes(k: &V, seed: &[[f64; 4]; 3]) -> [M; 6] {
    let n = triad(k, seed); let u = unitv(k); let (h, s) = (0.5f64.sqrt(), 1. / 6f64.sqrt()); let x = |a: usize, b: usize| move |i: usize, j: usize| n[a][i] * n[b][j]; let c = (4f64 / 3.).sqrt();
    [mat(|i, j| (x(0, 1)(i, j) + x(1, 0)(i, j)).k(h)), mat(|i, j| (x(0, 2)(i, j) + x(2, 0)(i, j)).k(h)), mat(|i, j| (x(1, 2)(i, j) + x(2, 1)(i, j)).k(h)), mat(|i, j| (x(0, 0)(i, j) - x(1, 1)(i, j)).k(h)), mat(|i, j| (x(0, 0)(i, j) + x(1, 1)(i, j) - x(2, 2)(i, j).k(2.)).k(s)), mat(|i, j| (u[i] * u[j] - if i == j { N::r(0.25) } else { O }).k(c))]
}
/// H field of a mode of momentum a (its column e) at momentum b = a + P: rotation of the normalized modes plus -2 e from H = e^{-2 om} H~. TT: remain TT; scalar: orthogonal to them, the divergence is a gradient.
fn turned(e: &M, scalar: bool, a: &V, b: &V, tt: &[M]) -> M {
    let mut pr = [[O; 4]; 4]; for m in tt { let c = tr(m, e); for i in 0..4 { for j in 0..4 { pr[i][j].axpy(c, m[i][j]); } } }
    if !scalar { return mat(|i, j| (pr[i][j] - e[i][j].k(2.)).k(2.)); }
    let bb = dot(b, b).inv(); let x = lin(N::r(2.), &mv(e, b), N::r(-2. * 3f64.sqrt()), a); let l = dot(&x, b) * bb; let t = lin(-bb, &x, l * bb, b); // |b| t = -P (..), n t + t n = (b t + t b) / b^2
    mat(|i, j| pr[i][j].k(2.) + b[i] * t[j] + t[i] * b[j] - e[i][j].k(2.))
}
/// Contribution of a pair of fields: tadpole ½ E_ab l, parts 1, rho1, rho2; exchange -(v_b k v_a), 3 x 3 parts, multiplied by G_ψ(k^2).
struct Pair { tad: [V; 3], ex: [[V; 3]; 3] }
/// Edge matrices of the pair: masks 6 (both waves), 4 (the second), 2 (the first).
pub(crate) struct Arms { pub ab: [M; 3], pub b: [M; 3], pub a: [M; 3] }
/// Part of the loop that does not depend on the external ψ momentum: graviton momentum q, wave P.
pub struct Base { pub(crate) wt: f64, pub(crate) q0: V, pub(crate) p: V, pub(crate) kk: N, pub(crate) zpp: N, pub(crate) first: Vec<Arms>, pub(crate) second: Vec<Arms>, pub(crate) cross: Vec<Arms>, pub(crate) act: Vec<Act>, /** edges of the flat background by modes: all masks and numbers at R */ pub(crate) flat: Vec<([[M; 3]; 8], [N; 8])> }
pub struct Dir { k: N, first: Vec<Pair>, second: Vec<Pair>, cross: Vec<Pair>, /** order om^1 at the flat background propagator, by modes */ flat: Vec<Flat> }
struct Flat { tad0: [V; 3], ex0: [[V; 3]; 3], /** mass: at G^2, at rho_y G and the rho_y tadpole */ ms: ([[N; 3]; 3], [N; 3], N), tad: [V; 3], /** at G_ψ[k2, k1], G(k1), G(k2) */ dd: [[V; 3]; 3], g1: [[V; 3]; 3], g2: [[V; 3]; 3], /** insertion rho into the propagator, at G(k1) G(k2) */ ins: [[[V; 3]; 3]; 2], /** correction of vertex a (at k2) and b (at k1) */ va: [[V; 3]; 3], vb: [[V; 3]; 3], k1: N, k2: N }
pub struct Grid { dirs: Vec<(Base, Dir)> }
pub(crate) fn mid(a: &V, b: &V) -> V { std::array::from_fn(|i| (a[i] + b[i]).k(0.5)) }
fn tri(b: &[V; 3], k: &V, a: &[V; 3]) -> [[V; 3]; 3] { std::array::from_fn(|i| std::array::from_fn(|j| sc(&gam(&b[i], k, &a[j]), -1.))) }
fn on(m: &[M; 3], l: &V) -> [V; 3] { std::array::from_fn(|i| mv(&m[i], l)) }
impl Base {
    pub fn new(q: [f64; 4], wt: f64, pv: [f64; 4]) -> Base { Base::with(q, wt, pv, Geo::vier, true) }
    /// edge - matrices of field edges: Geo::vier for ψ, Geo::kin for the scalar. pairs - whether to build mode pairs with the wave: without the wave only the flat background edges are needed.
    pub fn with(q: [f64; 4], wt: f64, pv: [f64; 4], edge: fn(&Geo) -> [M2; 3], pairs: bool) -> Base {
        let p = pv.map(|x| N::t(x, 1)); let q0 = q.map(N::r); let q2 = lin(N::r(1.), &q0, N::r(-1.), &p); // q'' = q - P
        let mut ax = [0usize, 1, 2, 3]; ax.sort_by(|a, b| q[*a].abs().total_cmp(&q[*b].abs())); let seed: [[f64; 4]; 3] = std::array::from_fn(|i| { let mut v = [0.; 4]; v[ax[i]] = 1.; v });
        let (e, f) = (modes(&q0, &seed), modes(&q2, &seed)); let neg = |v: &V| sc(v, -1.); let (mq, m2q) = (neg(&q0), neg(&q2)); // column a: -q -> -q''; column b: q'' -> q
        let a1: Vec<M> = (0..6).map(|i| turned(&e[i], i == 5, &mq, &m2q, &f[..5])).collect(); let b1: Vec<M> = (0..6).map(|i| turned(&f[i], i == 5, &q2, &q0, &e[..5])).collect();
        let pair = |b: &M, a: &M| -> Arms { let e = edge(&Geo::with(&p, &q0, &m2q, &Legs { a, b: Some(b), a1: None, b1: None }, 0.)); let at = |m: usize| std::array::from_fn(|i| part(&e[i], m)); Arms { ab: at(6), b: at(4), a: at(2) } };
        let n = if pairs { 6 } else { 0 }; let first = (0..n).map(|i| pair(&a1[i], &e[i])).collect(); let second = (0..n).map(|j| pair(&f[j], &b1[j])).collect(); let mut cross = vec![]; let mut act = vec![];
        let back = pairs.then(|| Back::new(&p, &mq, &q2, &e.each_ref(), &a1.iter().map(Some).collect::<Vec<_>>()));
        for j in 0..n { for i in 0..6 { cross.push(pair(&f[j], &e[i])); act.push(action_with(&p, &mq, &q2, &Legs { a: &e[i], b: Some(&f[j]), a1: Some(&a1[i]), b1: Some(&b1[j]) }, back.as_ref().unwrap().b(i, &f[j], Some(&b1[j])))); } }
        let flat = (0..6).map(|i| { let g = Geo::new(&p, &q0, &mq, &Legs { a: &e[i], b: Some(&e[i]), a1: None, b1: None }); let ed = edge(&g); (std::array::from_fn(|m| std::array::from_fn(|i| part(&ed[i], m))), g.r.map(R::n)) }).collect();
        Base { wt, kk: dot(&q2, &q2), zpp: dot(&p, &p), q0, p, first, second, cross, act, flat }
    }
    /// ψ legs: external momentum l in the middle, l - P/2 at the input and l + P/2 at the output, in units of q.
    pub fn legs(&self, l: &V) -> Dir {
        let p = &self.p; let h = sc(p, 0.5); let p1 = lin(N::r(1.), l, N::r(-1.), &h); let p2 = add(l, &h); let k = add(&p1, &self.q0); let (la, lb) = (mid(&p1, &k), mid(&k, &p2));
        let pair = |x: &Arms| -> Pair { Pair { tad: on(&x.ab, l).map(|v| sc(&v, 0.5)), ex: tri(&on(&x.b, &lb), &k, &on(&x.a, &la)) } }; let all = |x: &[Arms]| x.iter().map(pair).collect();
        let k2 = add(&k, p); let (z1, z2) = (dot(&k, &k), dot(&k2, &k2));
        let flat = self.flat.iter().map(|(ed, r)| { let at = |m: usize, l: &V| on(&ed[m], l);
            // without the wave: p1 -> k -> p1, external momentum l at P = 0
            let kl = add(l, &self.q0); let ll = mid(l, &kl); let (v2, v4) = (at(2, &ll), at(4, &ll)); let tad0 = at(6, l).map(|v| sc(&v, 0.5)); let ex0 = tri(&v4, &kl, &v2); let zl = dot(&kl, &kl);
            let ms = (std::array::from_fn(|i| std::array::from_fn(|j| dot(&v4[i], &v2[j]) * zl)), std::array::from_fn(|i| -(dot(&v4[i], &kl) * r[2] + r[4] * dot(&kl, &v2[i]))), r[6].k(0.5));
            let (va, vb) = (at(2, &la), at(4, &mid(&k2, &p2))); // k1 = k, k2 = k + P
            // phi1 = -½ [(k1 + k2) G1 + G[2,1] (2 z2 k1 + (z1 + z2) k2)] - ½ (k1 G1 + k2 G2)
            let dv = lin(-z2, &k, -(z1 + z2).k(0.5), &k2); let g1v = lin(N::r(-1.), &k, N::r(-0.5), &k2); let g2v = sc(&k2, -0.5);
            let x = at(1, &mid(&k, &k2)); let ins = [1, 2].map(|i| tri(&vb, &sc(&gam(&k2, &x[i], &k), -1.), &va)); // the 3-form k2 ^ X ^ k1 is zero: X is a combination of k1 + k2 and P = k2 - k1
            Flat { tad0, ex0, ms, tad: at(7, l).map(|v| sc(&v, 0.5)), dd: tri(&vb, &dv, &va), g1: tri(&vb, &g1v, &va), g2: tri(&vb, &g2v, &va), ins, va: tri(&vb, &k2, &at(3, &mid(&p1, &k2))), vb: tri(&at(5, &mid(&k, &p2)), &k, &va), k1: z1, k2: z2 } }).collect();
        Dir { k: z1, first: all(&self.first), second: all(&self.second), cross: all(&self.cross), flat }
    }
}
/// Directions of q on S^3 relative to axis 0; at nf > 1 also in the angle to axis 1. The weights give the average.
pub fn angles(nt: usize, nf: usize) -> Vec<([f64; 4], f64)> {
    let pi = std::f64::consts::PI; let gl = if nf > 1 { loops::sum::gauss(nf) } else { vec![(0.3, 2.)] }; let mut o = vec![];
    for i in 1..=nt { let t = i as f64 * pi / (nt as f64 + 1.); let w = 2. / (nt as f64 + 1.) * t.sin().powi(2); for (y, u) in &gl { let c = (1. - y * y).sqrt(); o.push(([t.cos(), t.sin() * y, t.sin() * c * 0.6, t.sin() * c * 0.8], w * u / 2.)); } } o
}
#[derive(Clone, Copy, PartialEq)]
pub enum Conf { /** P = 0 */ A, /** P across l */ B, /** P along l */ C }
impl Dir {
    pub fn k0(&self) -> f64 { self.k.v[0][0] }
    /// The integrand vectors at all monomials are added to [order om^0, order om^1]; ps - series of z G_ψ(z x) around x = k^2.
    pub fn eval(&self, b: &Base, f: &Fs, ps: &F, o: &mut [[V; 10]; 2]) {
        let mut put = |n: usize, m: usize, v: &V, k: N| { let k = k.k(f.z.powi((MON[m].0 + MON[m].1) as i32)); for i in 0..4 { o[n][m][i].axpy(k, v[i]); } };
        let d = self; let wt = b.wt; let one = N::r(1.); let gq = [f.g[0].at(one), f.g[1].at(one)]; let gp = [f.g[0].at(b.kk), f.g[1].at(b.kk)]; let pk = ps.at(d.k); let br = |i: usize| (i == 5) as usize;
        let mut add = |x: &Pair, c: N| { let c = c.k(wt); for i in 0..3 { put(1, mon(&[i]), &x.tad[i], c); for j in 0..3 { put(1, mon(&[i, j]), &x.ex[i][j], c * pk); } } };
        for i in 0..6 { add(&d.first[i], gq[br(i)]); add(&d.second[i], gp[br(i)]); }
        // values of C and D: K_a = 1, K_b = kk, P^2
        let val = |g: &F, g0: &[N; 2]| -> [N; 6] { let (x, y) = (g.at(one), g.at(b.kk)); let p = g0[0] + b.zpp * g0[1]; [x, y, p, g.dd(b.kk, one), (x - p) * (one - b.zpp).inv(), (y - p) * (b.kk - b.zpp).inv()] }; let (c, dd) = (val(&f.c, &f.c0), val(&f.d, &f.d0)); let rho = [f.rho[0].dd(b.kk, one), f.rho[1].dd(b.kk, one)];
        for j in 0..6 { for i in 0..6 { let a = &b.act[6 * j + i]; let mut v = a.w * f.w; for n in 0..6 { v.axpy(a.c[n], c[n]); v.axpy(a.d[n], dd[n]); } if br(i) == br(j) { v.axpy(rho[br(i)], a.b); } add(&d.cross[6 * j + i], -(gp[br(j)] * v * gq[br(i)])); } }
        for (i, x) in d.flat.iter().enumerate() { let g = gq[br(i)].k(wt); let (s1, s2) = (ps.at(x.k1), ps.at(x.k2)); let s21 = ps.dd(x.k1, x.k2);
            for a in 0..3 { put(0, mon(&[a]), &x.tad0[a], g); put(1, mon(&[a]), &x.tad[a], g); for b in 0..3 { let m = mon(&[a, b]); put(0, m, &x.ex0[a][b], g * pk); // om^0: in set A k = l + q; at P != 0 this order is not used
                put(1, m, &x.dd[a][b], g * s21); put(1, m, &x.g1[a][b], g * s1); put(1, m, &x.g2[a][b], g * s2); put(1, m, &x.va[a][b], g * s2); put(1, m, &x.vb[a][b], g * s1); for c in 0..2 { put(1, mon(&[a, b, c + 1]), &x.ins[c][a][b], g * s1 * s2); } } } }
    }
}
impl Grid {
    pub fn new(c: Conf, nt: usize, nf: usize) -> Grid {
        let (p, l) = match c { Conf::A => ([0.; 4], [1., 0., 0., 0.]), Conf::B => ([1., 0., 0., 0.], [0., 1., 0., 0.]), Conf::C => ([1., 0., 0., 0.], [1., 0., 0., 0.]) };
        Grid { dirs: angles(nt, if c == Conf::B { nf } else { 1 }).into_iter().map(|(q, w)| { let b = Base::new(q, w, p); let d = b.legs(&l.map(|x| N::t(x, 1))); (b, d) }).collect() }
    }
    /// Integrand vectors at all monomials: [order om^0, order om^1].
    pub fn eval(&self, f: &Fs) -> [[V; 10]; 2] { let mut o = [[[O; 4]; 10]; 2]; for (b, d) in &self.dirs { d.eval(b, f, &f.psi, &mut o); } o }
    /// Correction to the mass m ψ-bar ψ (1 + rho_y R) on a flat background at momentum l (set A only), per unit m: [without rho_y, factor of rho_y]; order t^2 is integrated with dz, t^0 - with z dz.
    pub fn mass(&self, f: &Fs) -> [[N; 10]; 2] {
        let mut o = [[O; 10]; 2]; for (b, d) in &self.dirs { let s = f.psi.at(d.k); for (i, x) in d.flat.iter().enumerate() { let g = f.g[(i == 5) as usize].at(N::r(1.)).k(b.wt); o[1][0].axpy(g.k(f.z), x.ms.2);
            for a in 0..3 { let m = mon(&[a]); o[1][m].axpy(g * s, x.ms.1[a].k(f.z.powi((a > 0) as i32 + 1))); for b in 0..3 { let m = mon(&[a, b]); o[0][m].axpy(g * s * s, x.ms.0[a][b].k(f.z.powi((MON[m].0 + MON[m].1) as i32))); } } } }
        o
    }
}
