//! Spheres S^2 x R^2 (k = 0) and S^3 x R (k = 1), x = 1/radius^2: Hessians of int sqrt g {1, R, R^2, Ric^2} as matrices on the components of h in the helicity basis (m, mbar, 3, 4), exact in x.
//! Each component corresponds to one spherical function, so the covariant derivative is a finite matrix. Point labels: S^2 - (l, q), S^3 - (j, M, q).
//! sph_<b>.bin, one record per (k, i): k, i, number of groups, number of ghost rows (i64); rows (weight, M, FF); groups m, n (i64) and n rows: weight, lam[m], number TT, ev[10], L0, sixteen m x m matrices (diagonal, re and im of the upper triangle).
//! Matrices: U, F, C, D, N^+N, dR^+dR, ten y_e^+ y_e; basis - TT (eigenbasis for -nabla^2) and S, transverse to the gauge div h = (1+b)/4 d tr h.
use crate::{num::*, sub::{b10, SYM}};

pub const X2: [f64; 11] = [0.0008, 0.0011, 0.0015, 0.002, 0.0027, 0.0036, 0.0048, 0.0063, 0.0082, 0.0106, 0.0137];
/// Sphere curvatures: X2 multiplied by QG_XS (1 by default). When C(z) or D(z) change steeply near z = 0, the fit in x on the ordinary X2 does not converge, smaller x are needed.
pub fn scale() -> f64 { std::env::var("QG_XS").map_or(1., |v| v.parse().unwrap()) }
pub fn x2(k: f64) -> [f64; 11] { X2.map(|x| x * k) }
/// Points with larger z are not taken. From 5.4 (exp(-z^2) = 2e-13) the sharp edge spoiled M_F by 2e-7, differently in different states: in S_D(0.02) this is 0.005, for the regulator 2 exp(-z^2) - 0.009.
pub const ZMAX: f64 = 6.;
const W1: [f64; 4] = [1., -1., 0., 0.];
/// Raising an index: the metric of the helicity basis swaps m and mbar.
const E: [usize; 4] = [1, 0, 2, 3];
#[derive(Clone, Copy, Debug)]
pub struct Pt { pub s3: bool, pub x: f64, pub j: f64, pub m: f64, pub q: f64, pub w: f64 }
fn wt(e: usize, r: usize) -> f64 { (0..r).map(|i| W1[e >> (2 * i) & 3]).sum() }

/// Generators S_a in the helicity basis over all indices.
fn sh() -> &'static [[[C; 3]; 3]; 3] {
    static S: std::sync::OnceLock<[[[C; 3]; 3]; 3]> = std::sync::OnceLock::new();
    S.get_or_init(|| { let h = 0.5f64.sqrt(); let u = [[C(h, 0.), C(0., h), Z], [C(h, 0.), C(0., -h), Z], [Z, Z, C(1., 0.)]];
        std::array::from_fn(|a| std::array::from_fn(|b| std::array::from_fn(|c| { let mut s = Z; for i in 0..3 { for j in 0..3 { for k in 0..3 { let e = (j as f64 - i as f64) * (k as f64 - j as f64) * (k as f64 - i as f64) / 2.; s += u[a][i] * u[b][j] * u[c][k].cj() * C(0., -e); } } } s }))) })
}
/// Tensor of rank r: 4^r components of cols columns.
#[derive(Clone)]
pub struct Tn { r: usize, n: usize, d: Vec<C> }
impl Tn {
    fn zero(r: usize, n: usize) -> Tn { Tn { r, n, d: vec![Z; n << (2 * r)] } }
    fn row(&self, e: usize) -> &[C] { &self.d[e * self.n..(e + 1) * self.n] }
    fn add(&mut self, e: usize, c: f64, x: &[C]) { let n = self.n; for (y, x) in self.d[e * n..(e + 1) * n].iter_mut().zip(x) { *y += *x * c; } }
}
/// T_{b...} -> nabla_a T_{b...}
pub fn nab(p: &Pt, t: &Tn) -> Tn {
    let (r, n, k) = (t.r, t.n, 1usize << (2 * t.r)); let mut o = Tn::zero(r + 1, n); let rx = p.x.sqrt(); let h = 0.5f64.sqrt(); let up = |v: f64| v.max(0.).sqrt();
    for e in 0..k { let x = t.row(e); if x.iter().all(|x| *x == Z) { continue; } let w = wt(e, r); let mut put = |a: usize, c: C| if c != Z { for (y, x) in o.d[(a * k + e) * n..(a * k + e + 1) * n].iter_mut().zip(x) { *y += c * *x; } };
        if !p.s3 { let l = p.j; put(0, C(rx * h * up((l - w) * (l + w + 1.)), 0.)); put(1, C(-rx * h * up((l + w) * (l - w + 1.)), 0.)); put(2, C(0., p.q)); }
        else { let (j, m) = (p.j, p.m + w); let jj = j * (j + 1.); put(0, C(0., -rx * 2. * h * up(jj - m * (m + 1.)))); put(1, C(0., -rx * 2. * h * up(jj - m * (m - 1.)))); put(2, C(0., -rx * 2. * m)); put(3, C(0., p.q));
            let s = sh(); for i in 0..r { let c = e >> (2 * i) & 3; if c == 3 { continue; } for a in 0..3 { for b in 0..3 { let v = s[a][b][c]; if v == Z { continue; } let v = v * C(0., -rx); let f = a * k + (e & !(3 << (2 * i)) | b << (2 * i)); for (y, x) in o.d[f * n..(f + 1) * n].iter_mut().zip(x) { *y += v * *x; } } } } }
    } o
}
/// Matrices of one point: Hessians U, F, C, D (10 x 10), -nabla^2, div (4 x 10), dtr, tr, L (10 x 4), grad (4 x 1), N = delta(nabla Ric), Y = -div N, dR.
pub struct Ops { pub h: [M; 4], pub lap: M, pub div: M, pub dtr: M, pub tr: M, pub l: M, pub grad: M, pub n: M, pub y: M, pub dr: M }
pub fn ops(p: &Pt) -> Ops {
    let x = p.x; let d = if p.s3 { 3. } else { 2. }; let on = |a: usize| a < 2 || a == 2 && p.s3; let g = |a: usize, b: usize| if on(a) && E[a] == b { 1. } else { 0. }; let eta = |a: usize, b: usize| if E[a] == b { 1. } else { 0. };   // g - sphere metric
    let (rc, r) = ((d - 1.) * x, d * (d - 1.) * x);              // Ric_ab = rc g_ab
    let bs: [[[f64; 4]; 4]; 10] = std::array::from_fn(b10); let mut h = Tn::zero(2, 10); for e in 0..16 { for i in 0..10 { h.d[e * 10 + i] = C(bs[i][e / 4][e % 4], 0.); } }
    let dh = nab(p, &h); let mut gam = Tn::zero(3, 10);          // Gam[l, m, v]
    for l in 0..4 { for m in 0..4 { for v in 0..4 { let e = 16 * l + 4 * m + v; gam.add(e, 0.5, dh.row(16 * m + 4 * v + l)); gam.add(e, 0.5, dh.row(16 * v + 4 * m + l)); gam.add(e, -0.5, dh.row(e)); } } }
    let dg = nab(p, &gam); let mut tr = Tn::zero(0, 10); let mut dtr = Tn::zero(1, 10); let mut div = Tn::zero(1, 10);
    for a in 0..4 { tr.add(0, 1., h.row(4 * a + E[a])); for c in 0..4 { dtr.add(c, 1., dh.row(16 * c + 4 * a + E[a])); div.add(c, 1., dh.row(16 * a + 4 * E[a] + c)); } }
    let ddtr = nab(p, &dtr); let mut t = Tn::zero(2, 10); for e in 0..16 { for a in 0..4 { t.add(e, 1., dg.row(64 * a + 16 * E[a] + e)); } t.add(e, -0.5, ddtr.row(e)); }
    let sw = |e: usize| 4 * (e % 4) + e / 4; let mut ric = Tn::zero(2, 10); for e in 0..16 { ric.add(e, 0.5, t.row(e)); ric.add(e, 0.5, t.row(sw(e))); }
    let mut hs = Tn::zero(0, 10); let mut rs = Tn::zero(0, 10); let mut dr = Tn::zero(0, 10);        // g^ab h_ab, g^ab dRic_ab
    for a in 0..4 { let e = 4 * a + E[a]; if on(a) { hs.add(0, 1., h.row(e)); rs.add(0, 1., ric.row(e)); } dr.add(0, 1., ric.row(e)); } dr.add(0, -rc, hs.row(0));
    let ddr = nab(p, &nab(p, &dr)); let mut br = Tn::zero(0, 10); for a in 0..4 { br.add(0, 1., ddr.row(4 * a + E[a])); }
    // N[b, m, v] = nab_b dRic_mv - Gam^l_bm Ric_lv - Gam^l_bv Ric_lm
    let mut n3 = nab(p, &ric); for b in 0..4 { for m in 0..4 { for v in 0..4 { let e = 16 * b + 4 * m + v; if on(v) { n3.add(e, -rc, gam.row(16 * v + 4 * b + m)); } if on(m) { n3.add(e, -rc, gam.row(16 * m + 4 * b + v)); } } } }
    let dn = nab(p, &n3); let mut bric = Tn::zero(2, 10); for e in 0..16 { for a in 0..4 { bric.add(e, 1., dn.row(64 * a + 16 * E[a] + e)); } }
    // delta(Riem_{ambn} Ric^ab): Riem = x (g g - g g)
    let mut rr = Tn::zero(2, 10); let riem = |a: usize, m: usize, b: usize, v: usize| x * (g(a, b) * g(m, v) - g(a, v) * g(m, b));
    for m in 0..4 { for v in 0..4 { let e = 4 * m + v; for r in 0..4 { if on(r) { let b = E[r]; rr.add(e, rc, dg.row(64 * b + 16 * r + 4 * v + m)); rr.add(e, -rc, dg.row(64 * v + 16 * r + 4 * b + m)); } for b in 0..4 { let c = riem(r, m, b, v); if c != 0. { rr.add(e, c, ric.row(4 * E[r] + E[b])); if on(r) { rr.add(e, -c * rc, h.row(4 * E[r] + E[b])); } } } } } }
    let rr0 = x * rc * (d - 1.); let (r2, ric2) = (r * r, rc * rc * d);
    // background equations of motion e0 = A eta + B g and their linearization
    let e0 = [(0.5, 0.), (0.5 * r, -rc), (0.5 * r2, -2. * r * rc), (0.5 * ric2, -2. * rr0)];
    let mut hm = vec![];
    for (k, (a, b)) in e0.into_iter().enumerate() {
        let mut t = Tn::zero(2, 10); for e in 0..16 { let (m, v) = (e / 4, e % 4); let et = eta(m, v);
            match k {
                0 => t.add(e, 0.5, h.row(e)),
                1 => { t.add(e, -1., ric.row(e)); t.add(e, 0.5 * r, h.row(e)); t.add(e, 0.5 * et, dr.row(0)); }
                2 => { t.add(e, 0.5 * r2, h.row(e)); t.add(e, r * et - 2. * rc * g(m, v), dr.row(0)); t.add(e, -2. * r, ric.row(e)); t.add(e, 2., ddr.row(e)); t.add(e, -2. * et, br.row(0)); }
                _ => { t.add(e, 0.5 * ric2, h.row(e)); t.add(e, et * rc, rs.row(0)); t.add(e, -et * rc * rc, hs.row(0)); t.add(e, -2., rr.row(e)); t.add(e, 1., ddr.row(e)); t.add(e, -1., bric.row(e)); t.add(e, -0.5 * et, br.row(0)); }
            }
            t.add(e, 0.5 * (a * et + b * g(m, v)), tr.row(0)); t.add(e, -2. * a - b * (on(m) as u8 as f64 + on(v) as u8 as f64), h.row(e)); }
        hm.push(low(&bs, &t));
    }
    let [u, r1, r2, s2]: [M; 4] = hm.try_into().unwrap(); let ddh = nab(p, &dh); let mut lap = Tn::zero(2, 10); for e in 0..16 { for a in 0..4 { lap.add(e, -1., ddh.row(64 * a + 16 * E[a] + e)); } }
    let mut v = Tn::zero(1, 4); for a in 0..4 { v.d[5 * a] = C(1., 0.); } let dv = nab(p, &v); let mut l = Tn::zero(2, 4); for e in 0..16 { l.add(e, 1., dv.row(e)); l.add(e, 1., dv.row(sw(e))); }
    let gr = nab(p, &Tn { r: 0, n: 1, d: vec![C(1., 0.)] }); let mat = |t: &Tn| M { r: 1 << (2 * t.r), c: t.n, d: t.d.clone() };
    let mut y = low(&bs, &bric); for v in &mut y.d { *v = -*v; }
    Ops { h: [u, r1.lin(-1., &r1, 0.), r2.lin(-0.5, &r2, 0.), s2.lin(1., &r2, -1. / 3.)], lap: low(&bs, &lap), div: mat(&div), dtr: mat(&dtr), tr: mat(&tr), l: low(&bs, &l), grad: mat(&gr), n: mat(&n3), y, dr: mat(&dr) }
}
fn low(b: &[[[f64; 4]; 4]; 10], t: &Tn) -> M { let mut m = M::zero(10, t.n); for i in 0..10 { for e in 0..16 { let x = b[i][e / 4][e % 4]; if x != 0. { for (y, v) in m.d[i * t.n..(i + 1) * t.n].iter_mut().zip(t.row(e)) { *y += *v * x; } } } } m }

/// Exact insertion c E_ab (h^2)_ab (g = 1 + h + c h^2): addition c (E_a + E_b) on h_ab to the Hessians F, C, D.
fn insertion(p: &Pt, c: f64, o: &mut Ops) {
    let d = if p.s3 { 3. } else { 2. }; let (rc, r) = ((d - 1.) * p.x, d * (d - 1.) * p.x); let e = |k: usize, a: usize| { let ric = if a < 2 || a == 2 && p.s3 { rc } else { 0. }; let e2 = 0.5 * r * r - 2. * r * ric; match k { 0 => 0., 1 => ric - 0.5 * r, 2 => -0.5 * e2, _ => 0.5 * d * rc * rc - 2. * rc * ric - e2 / 3. } };
    for k in 1..4 { for (i, (a, b)) in SYM.into_iter().enumerate() { o.h[k].d[11 * i] += C(c * (e(k, a) + e(k, b)), 0.); } }
}
/// Number of points in q on the spheres. With 36, M_F erred by 3e-4 and shifted S_D by 10 dM_F/z (0.3 at z = 0.01), and S_D(0) by 0.16; with 57 points M_F is held to 1e-7, S_D(0) to 0.03, but on solutions with 2 exp(-z^2) at s = 0.13 to 2.5e-7 (0.006 in S_D(0.02)): they need QG_NQ=60. From 63 points rows panics: at q = 3e-7 null() loses rank.
pub const NQ: usize = 57;
/// Points of one background with weights (labels and grid in q).
pub fn points(s3: bool, x: f64, nq: usize) -> Vec<Pt> {
    let qm = ZMAX.sqrt(); let g: Vec<(f64, f64)> = gauss(nq, 0., 1.).into_iter().map(|(t, w)| (qm * t * t, qm * 2. * w * t)).collect(); let mut o = vec![]; let top = (ZMAX / x).sqrt() as usize;
    let mut put = |j: f64, m: f64, w: f64| for (q, wq) in &g { let z = q * q + x * if s3 { ((2. * j - 1.).powi(2) - 6.).max(0.) } else { (j * (j + 1.) - 4.).max(0.) }; if z < ZMAX { o.push(Pt { s3, x, j, m, q: *q, w: w * wq * if s3 { 1. } else { 2. * q } }); } };
    if !s3 { for l in 0..top + 3 { put(l as f64, 0., x * (2 * l + 1) as f64); } }
    else { for n in 0..top + 4 { let j = n as f64 / 2.; let k0 = (j - 2.).max(j % 1.); let mut m = k0; while m < j + 2.1 { let w = (2. * m + 1.) - if m - 1. >= k0 - 1e-9 { 2. * m - 1. } else { 0. }; put(j, m, (2. * j + 1.) * w * x.powf(1.5) * 8. / std::f64::consts::PI); m += 1.; } } }
    o
}
#[derive(Clone)]
pub struct Row { pub m: usize, pub d: Vec<f64>, pub ghost: Vec<f64> }
/// Row of a point; None - not a single component.
pub fn row(p: &Pt, b: f64, c: f64) -> Option<Row> { rows(p, b, &[c])?.pop() }
/// The same with several c at once: the insertion changes only the matrices U, F, C, D, the rest is computed once.
pub fn rows(p: &Pt, b: f64, cs: &[f64]) -> Option<Vec<Row>> {
    let c = cs[0];
    let ok = |w: f64| if p.s3 { (p.m + w).abs() <= p.j + 1e-9 } else { w.abs() <= p.j + 1e-9 };
    let a: Vec<usize> = (0..10).filter(|i| ok(W1[SYM[*i].0] + W1[SYM[*i].1])).collect(); if a.is_empty() { return None; } let v: Vec<usize> = (0..4).filter(|i| ok(W1[*i])).collect(); let sc = ok(0.);
    let mut o = ops(p); if c != 0. { insertion(p, c, &mut o); }
    let lap = o.lap.pick(&a, &a).herm(); let (div, dtr, tr) = (o.div.pick(&v, &a), o.dtr.pick(&v, &a), o.tr.pick(&[0], &a)); let beta = (1. + b) / 4.;
    let bt = null(&div.stack(&tr), 1e-9); let bt = if bt.c > 0 { bt.mul(&eigh(&bt.dag().mul(&lap).mul(&bt)).1) } else { bt }; let nt = bt.c;
    let f = div.lin(1., &dtr, -beta); let k = 1. / beta.abs().max(1.); let bs = null(&f.lin(k, &f, 0.).stack(&bt.dag()), 1e-9); assert!(bs.c <= 1, "{p:?}: {} scalars", bs.c);
    let m = nt + bs.c; let mut e = M::zero(a.len(), m); for i in 0..a.len() { for j in 0..m { e.d[i * m + j] = if j < nt { bt.at(i, j) } else { bs.at(i, j - nt) }; } }
    let flat = |d: &mut Vec<f64>, m: usize, h: &M| { for j in 0..m { d.push(h.at(j, j).0); } for im in 0..2 { for i in 0..m { for j in i + 1..m { let x = h.at(i, j); d.push(if im == 0 { x.0 } else { x.1 }); } } } }; let mut more: Vec<(usize, Vec<f64>)> = vec![];
    let ed = e.dag(); let all: Vec<usize> = (0..10).collect(); let mut d = vec![p.w];
    if m > 0 {
        let el = lap.mul(&e); for j in 0..m { d.push((0..a.len()).fold(Z, |s, i| s + e.at(i, j).cj() * el.at(i, j)).0); }
        let mut lh = M::zero(10, 10); for (i, x) in a.iter().enumerate() { for (j, y) in a.iter().enumerate() { lh.d[x * 10 + y] = lap.at(i, j); } } let (ev, vv) = eigh(&lh);
        d.push(nt as f64); d.extend(&ev); d.push(p.q * p.q + if p.s3 { 4. } else { 1. } * p.x * p.j * (p.j + 1.));
        for h in &o.h { flat(&mut d, m, &ed.mul(&h.pick(&a, &a).herm()).mul(&e)); }
        let hs = d.len() - 4 * m * m; let mut was = c; for c in &cs[1..] { insertion(p, c - was, &mut o); was = *c; let mut d = vec![]; for h in &o.h { flat(&mut d, m, &ed.mul(&h.pick(&a, &a).herm()).mul(&e)); } more.push((hs, d)); }
        let sq = |x: &M| x.dag().mul(x); let rows64: Vec<usize> = (0..64).collect(); flat(&mut d, m, &sq(&o.n.pick(&rows64, &a).mul(&e))); flat(&mut d, m, &if sc { sq(&o.dr.pick(&[0], &a).mul(&e)) } else { M::zero(m, m) });
        let y = vv.dag().mul(&o.y.pick(&all, &a)).mul(&e); for q in 0..10 { flat(&mut d, m, &sq(&y.pick(&[q], &(0..m).collect::<Vec<_>>()))); }
    }
    let mut ghost = vec![];
    if !v.is_empty() {                                           // ghost operators normalized to z in the flat limit
        let nv = v.len(); let lv = o.l.pick(&a, &v); let mut pr = M::zero(nv, nv); if sc { let g = o.grad.pick(&v, &[0]); let n = g.d.iter().map(|x| x.n2()).sum::<f64>(); pr = g.mul(&g.dag()); for x in &mut pr.d { *x = *x * (1. / n); } }
        // Y = 1 - P + P/sqrt c, P - projector onto the gradient. d tr is entirely longitudinal, so Y F = (1 - P) div + (P div - beta d tr)/sqrt c: without subtracting numbers of order beta, otherwise digits are lost in the fit in x
        let pd = pr.mul(&div); let yf = |c: f64| div.lin(1., &pd, 1. / c.sqrt() - 1.).lin(1., &dtr, -beta / c.sqrt()); let (cm, cf) = ((3. - b) / 2., 2. * (1. - (1. + b) / 2. + (1. + b).powi(2) / 4.));
        let x = { let m = yf(cm).mul(&lv).mul(&M::one(nv).lin(1., &pr, 1. / cm.sqrt() - 1.)); eigh(&m.lin(-1., &m, 0.)).0 }; let z = { let f = yf(cf); let m = f.mul(&f.dag()); eigh(&m.lin(2., &m, 0.)).0 };
        for (x, z) in x.iter().zip(&z) { ghost.extend([p.w, *x, *z]); }
    }
    let first = Row { m, d, ghost }; let mut o = vec![first.clone()]; for i in 1..cs.len() { let mut r = first.clone(); if let Some((at, h)) = more.get(i - 1) { r.d[*at..at + h.len()].copy_from_slice(h); } o.push(r); } Some(o)
}
/// Writes the sphere file; c - insertion coefficient. Returns the number of points.
pub fn sph(path: &std::path::Path, b: f64, c: f64, nq: usize, threads: usize) -> usize { let (mut d, n) = data(b, &[c], scale(), nq, threads); let d = d.remove(0); let tmp = path.with_extension("tmp"); std::fs::write(&tmp, d.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap(); std::fs::rename(tmp, path).unwrap(); n }
/// Contents of the sphere files (integers are the same 8 bytes) at the X2 curvatures xs for each c, and the number of points.
pub fn data(b: f64, cs: &[f64], xs: f64, nq: usize, threads: usize) -> (Vec<Vec<f64>>, usize) { data_of(b, cs, xs, nq, threads, true) }
/// The same without the S^3 x R spheres at s3 = false: from them only S_C(0) and S_D(0) are found, while M_F and M_U are found from S^2 x R^2.
pub fn data_of(b: f64, cs: &[f64], xs: f64, nq: usize, threads: usize, s3: bool) -> (Vec<Vec<f64>>, usize) {
    let nq = std::env::var("QG_NQ").map_or(nq, |v| v.parse().expect("QG_NQ - number of points on the spheres"));   // check of a ready solution: on smooth states the lack of points is not visible, on real ones it is
    let x2 = x2(xs);
    let bg: Vec<(usize, usize)> = (0..if s3 { 22 } else { 11 }).map(|n| (n / 11, n % 11)).collect(); let pts: Vec<(usize, Pt)> = bg.iter().enumerate().flat_map(|(n, (k, i))| points(*k == 1, if *k == 1 { x2[*i] / 2. } else { x2[*i] }, nq).into_iter().map(move |p| (n, p))).collect();
    let cut: Vec<_> = pts.chunks(200).collect(); let next = std::sync::atomic::AtomicUsize::new(0);
    let mut done: Vec<(usize, Vec<(usize, Vec<Row>)>)> = std::thread::scope(|s| { let h: Vec<_> = (0..threads).map(|_| s.spawn(|| { let mut o = vec![]; loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); let Some(q) = cut.get(i) else { return o }; o.push((i, q.iter().filter_map(|(n, p)| rows(p, b, cs).map(|r| (*n, r))).collect())); } })).collect(); h.into_iter().flat_map(|h| h.join().unwrap()).collect() });
    done.sort_by_key(|x| x.0); let mut each: Vec<Vec<Vec<Row>>> = (0..cs.len()).map(|_| (0..bg.len()).map(|_| vec![]).collect()).collect(); for (_, v) in done { for (n, r) in v { for (e, r) in each.iter_mut().zip(r) { e[n].push(r); } } }
    let out = each.into_iter().map(|by| {
    let mut o: Vec<f64> = vec![]; let int = |o: &mut Vec<f64>, x: usize| o.push(f64::from_bits(x as u64)); let put = |o: &mut Vec<f64>, x: &[f64]| o.extend(x);
    for ((k, i), r) in bg.iter().zip(&by) {
        let mut ms: Vec<usize> = r.iter().map(|r| r.m).collect(); ms.sort(); ms.dedup(); ms.retain(|m| *m > 0); int(&mut o, *k); int(&mut o, *i); int(&mut o, ms.len()); int(&mut o, r.iter().map(|r| r.ghost.len() / 3).sum()); for r in r { put(&mut o, &r.ghost); }
        for m in ms { int(&mut o, m); int(&mut o, r.iter().filter(|r| r.m == m).count()); for r in r.iter().filter(|r| r.m == m) { put(&mut o, &r.d); } }
    }
    o }).collect(); (out, pts.len())
}
#[cfg(test)]
mod tests {
    use super::*;
    fn sample() -> Vec<Pt> { let mut o = vec![]; for l in 0..5 { o.push(Pt { s3: false, x: 0.3, j: l as f64, m: 0., q: 0.8, w: 1. }); } for n in 0..7 { let j = n as f64 / 2.; let mut m = (j - 2.).max(j % 1.) - 1.; while m < j + 2.1 { o.push(Pt { s3: true, x: 0.2, j, m, q: 0.7, w: 1. }); m += 1.; } } o }
    fn masks(p: &Pt) -> (Vec<usize>, Vec<usize>) { let ok = |w: f64| if p.s3 { (p.m + w).abs() <= p.j + 1e-9 } else { w.abs() <= p.j + 1e-9 }; ((0..10).filter(|i| ok(W1[SYM[*i].0] + W1[SYM[*i].1])).collect(), (0..4).filter(|i| ok(W1[*i])).collect()) }
    fn big(m: &M) -> f64 { m.d.iter().map(|x| x.n2().sqrt()).fold(0., f64::max) }
    /// h = G'', G = z^4 exp(-z^2): the sum over scalar modes equals int z h dz = 0 with accuracy x^4, so only the grid edge is visible. At ZMAX = 5.4 it is 1e-8.
    #[test]
    fn far_edge() { for x in [0.0002, 0.0034] { let a: f64 = points(false, x, NQ).iter().map(|p| { let z = p.q * p.q + x * p.j * (p.j + 1.); p.w * z * z * (12. - 18. * z * z + 4. * z.powi(4)) * (-z * z).exp() }).sum(); println!("{x}: {a:.1e}"); assert!(a.abs() < 1e-9, "{x}: {a:e}"); } }
    /// On a solution of the equations of motion the Hessian annihilates the gauge directions. There are two equations (sphere and flat part) and four couplings: C and D are any, U and F come from the equations.
    #[test]
    fn gauge_on_shell() {
        for p in sample() { let (a, v) = masks(&p); if a.is_empty() || v.is_empty() { continue; } let o = ops(&p); let d = if p.s3 { 3. } else { 2. }; let (rc, r) = ((d - 1.) * p.x, d * (d - 1.) * p.x);
            for (c, dd) in [(1., 0.), (0., 1.), (0.7, -0.4)] {   // e_a: u/2 + f (ric - R/2) - C e2/2 + D (e_ric2 - e2/3)
                let e = |ric: f64| { let e2 = 0.5 * r * r - 2. * r * ric; -0.5 * c * e2 + dd * (0.5 * d * rc * rc - 2. * rc * ric - e2 / 3.) }; let f = -(e(rc) - e(0.)) / rc; let u = -2. * (e(0.) - 0.5 * r * f);
                let mut h = M::zero(10, 10); for (k, m) in [u, f, c, dd].into_iter().zip(&o.h) { h = h.lin(1., m, k); } let h = h.pick(&a, &a); let g = h.mul(&o.l.pick(&a, &v)); assert!(big(&g) < 1e-11, "{p:?}: {:e}", big(&g)); assert!(big(&h.lin(1., &h.dag(), -1.)) < 1e-11); }
            // nabla Ric = 0 and R = const on the background: their variations do not feel the gauge; L = -2 div^+
            let l = o.l.pick(&a, &v); for m in [&o.n, &o.y, &o.dr] { let r: Vec<usize> = (0..m.r).collect(); assert!(big(&m.pick(&r, &a).mul(&l)) < 1e-11); } assert!(big(&l.lin(1., &o.div.pick(&v, &a).dag(), 2.)) < 1e-12); }
    }
    /// The insertion is c E_ab (h^2)_ab: on the surface of the equations of motion it vanishes, and off it it equals the change of the Hessian under h -> h + c h^2. U: sqrt g at diag h = (h1, h2, h3, h4).
    #[test]
    fn inserted() { for s3 in [false, true] { let p = Pt { s3, x: 0.2, j: 3., m: 1., q: 0.4, w: 1. }; let (mut a, b) = (ops(&p), ops(&p)); insertion(&p, 0.3, &mut a); assert_eq!(a.h[0].d, b.h[0].d); let d = if s3 { 3. } else { 2. }; let r = d * (d - 1.) * p.x; assert!((a.h[1].at(9, 9) - b.h[1].at(9, 9) - C(-0.3 * r, 0.)).n2().sqrt() < 1e-14); assert!((a.h[1].at(0, 0) - b.h[1].at(0, 0) - C(0.6 * ((d - 1.) * p.x - 0.5 * r), 0.)).n2().sqrt() < 1e-14); } }
    #[test]
    fn plane_limit() {                                           // large sphere: the sum over points with the scalar component is the flat integral d^4q/pi^2 = z dz; for e^{-3z} this is 1/9
        for s3 in [false, true] { let p = points(s3, 0.0008, 60); let f: f64 = p.iter().filter(|p| p.m.abs() <= p.j).map(|p| { let z = p.q * p.q + p.x * p.j * (p.j + 1.) * if s3 { 4. } else { 1. }; p.w * (-3. * z).exp() }).sum(); assert!((f * 9. - 1.).abs() < 5e-3, "{s3}: {f}"); }
    }
    /// On transverse vectors 2 F F^+ = -F L at any b, so all eigenvalues of M, except one longitudinal, are among the values of FF.
    #[test]
    fn ghosts() { for b in [-999., -1., 0.] { for p in sample() { let Some(r) = row(&p, b, 0.) else { continue }; let n = r.ghost.len() / 3; let k = (0..n).filter(|i| (0..n).any(|j| (r.ghost[3 * i + 1] - r.ghost[3 * j + 2]).abs() < 3e-14 * (1. + r.ghost[3 * i + 1]))).count(); assert!(k + 1 >= n, "{b} {p:?}: {:?}", r.ghost); } } }
    #[test]
    fn rows_ok() { let mut n = 0; for p in sample() { if let Some(r) = row(&p, -999., 0.) { n += 1; if r.m > 0 { assert_eq!(r.d.len(), 13 + r.m + 16 * r.m * r.m); } assert!(r.ghost.chunks(3).all(|g| g[2] > -1e-12)); } } assert!(n > 10); }
    /// Several c in one pass give bit for bit the same as one at a time.
    #[test]
    fn many_c() { for p in sample() { let Some(v) = rows(&p, -999., &[0., 0.4]) else { continue }; for (r, c) in v.iter().zip([0., 0.4]) { let q = row(&p, -999., c).unwrap(); assert!(r.m == q.m && r.ghost == q.ghost && r.d == q.d, "{p:?} {c}"); } } }
}
