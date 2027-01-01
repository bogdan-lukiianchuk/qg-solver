//! Assembly: dH(x) = 4 dK/x, dK = 1/2 int G W4 - int G S3 G W3 (Wn - the n-th variation of the remainder W - W2, S3 - the third variation of the action), x = p^2/M^2, for each field separately. The internal momentum goes along the same ray, l^2 = x tau, so the geometry is real and is computed once.
//! The UV cutoff is covariant: the functions D and C of the action are multiplied by (1 + (z/L)^m)^n, and the vertex S3 is built from the same ones. Then L can enter only the local terms a + b x.
use crate::{kernel::*, num::*, spin::*, tri::*, w2::W2};
pub struct Node { pub tau: f64, pub w: f64, pub k: Vec<Ker>, pub cells: Vec<(f64, Cell)> }
pub struct Grid { pub nodes: Vec<Node>, pub rhos: Vec<f64>, pub plan: crate::vert::Plan }
/// Nodes in ln tau: panels of width about one with a boundary at tau = 1.
pub fn nodes(lo: f64, hi: f64, per: usize) -> Vec<(f64, f64)> { let mut o = vec![]; for (a, b) in [(lo.ln(), 0.), (0., hi.ln())] { let n = ((b - a) as f64).ceil().max(1.); for i in 0..n as usize { for (x, w) in gl(per, a + (b - a) * i as f64 / n, a + (b - a) * (i + 1) as f64 / n) { o.push((x.exp(), w * x.exp())); } } } o }
/// Nodes per parameter at a given tau: nf - the number at 0.1 < tau < 10, further the convergence is worse, and a half is added for each decade.
pub fn need(nf: usize, tau: f64) -> usize { ((nf as f64 * (1. + 0.5 * (tau.log10().abs() - 1.).max(0.))).ceil() as usize).min(64) }
impl Grid {
    pub fn build(taus: &[(f64, f64)], rhos: &[f64], pr: Prec, na: usize, nt: usize, fs: &[Field]) -> Grid {
        let ang = gl(na, 0., PI); let (pl, w2) = (plan(), W2::new(7));
        let nodes = par(taus.len(), nt, |i| { let (tau, w) = taus[i]; Node { tau, w, k: kernel(tau, Prec { nf: need(pr.nf, tau), ..pr }, fs), cells: ang.iter().map(|(t, v)| (v * 2. / PI * t.sin().powi(2), cell(tau, *t, rhos, need(pr.nf, tau), &pl, &w2, fs))).collect() } });
        Grid { nodes, rhos: rhos.into(), plan: pl }
    }
    /// Geometry from disk; if there is no file or the sources or parameters are different - calculation and writing. It does not depend on D and C.
    pub fn cached(dir: &str, lo: f64, hi: f64, per: usize, rhos: &[f64], pr: Prec, na: usize, nt: usize, fs: &[Field]) -> (Grid, bool) {
        let mut h = 0xcbf2_9ce4_8422_2325u64; let mut eat = |b: &[u8]| for x in b { h = (h ^ *x as u64).wrapping_mul(0x100_0000_01b3); };
        for s in [include_str!("quick.rs"), include_str!("spin.rs"), include_str!("diag.rs"), include_str!("poly.rs"), include_str!("kernel.rs"), include_str!("tri.rs"), include_str!("w2.rs"), include_str!("num.rs"), include_str!("verts.rs"), include_str!("total.rs"), include_str!("../../soft/src/geo.rs"), include_str!("../../soft/src/vert.rs")] { eat(s.as_bytes()); }
        eat(format!("{lo} {hi} {per} {rhos:?} {} {} {} {} {na} {fs:?}", pr.nx, pr.nf, pr.slow, pr.all).as_bytes()); let path = format!("{dir}/{h:016x}.bin"); let taus = nodes(lo, hi, per); let (nr, nf) = (rhos.len(), fs.len());
        let np = plan().list.len(); let size = taus.len() * (2 + 4 * NCH * nf + na * (3 + 17 * nf + 17 * nr * (1 + 2 * np)));
        if let Ok(b) = std::fs::read(&path) { if b.len() == 8 * size { let mut it = b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())); let mut n = || it.next().unwrap();
            let nodes = (0..taus.len()).map(|_| { let (tau, w) = (n(), n()); let k = (0..nf).map(|_| { let mut a = || std::array::from_fn(|_| n()); Ker { full: a(), w2: a(), log: a(), zero: a() } }).collect();
                let cells = (0..na).map(|_| { let (v, t, t2) = (n(), n(), n()); let mut l = |k: usize| -> Vec<f64> { (0..k).map(|_| n()).collect() }; let w = (0..nf).map(|_| l(17)).collect(); let s = (0..nr).map(|_| (0..17).map(|_| Geo3 { sr: l(1)[0], tt: l(np), rr: l(np) }).collect()).collect(); (v, Cell { tau: t, tau2: t2, w, s }) }).collect(); Node { tau, w, k, cells } }).collect();
            return (Grid { nodes, rhos: rhos.into(), plan: plan() }, true); } }
        let g = Grid::build(&taus, rhos, pr, na, nt, fs); let mut b: Vec<u8> = Vec::with_capacity(8 * size); let mut p = |v: &[f64]| for x in v { b.extend(x.to_le_bytes()); };
        for n in &g.nodes { p(&[n.tau, n.w]); for k in &n.k { p(&k.full); p(&k.w2); p(&k.log); p(&k.zero); } for (v, c) in &n.cells { p(&[*v, c.tau, c.tau2]); for w in &c.w { p(w); } for s in c.s.iter().flatten() { p(&[s.sr]); p(&s.tt); p(&s.rr); } } }
        assert_eq!(b.len(), 8 * size); let tmp = format!("{path}.{}", std::process::id()); if std::fs::create_dir_all(dir).and_then(|_| std::fs::write(&tmp, &b)).and_then(|_| std::fs::rename(&tmp, &path)).is_err() { eprintln!("geometry not written: {path}"); } (g, false)
    }
    /// dh for all gauges and dh2 in one pass: [gauge][field] and two triangles for the content mix.
    pub fn dh_all(&self, f: &dyn Fun, x: C, mix: &[f64]) -> (Vec<Vec<(C, C)>>, C) {
        let (nf, nr) = (mix.len(), self.rhos.len()); let mut lo = vec![ZERO; nf * nr]; let mut tr = vec![ZERO; nf * nr]; let mut two = ZERO; let p0 = Pt::new(f, x, 1.);
        for n in &self.nodes { let p1 = Pt::new(f, x, n.tau); let w = n.w * n.tau; for (ir, rho) in self.rhos.iter().enumerate() { for (j, v) in n.k.iter().enumerate() { lo[ir * nf + j] += (p1.inv[1] * v.rest(0) + p1.inv[0] * (v.rest(1) + rho * v.rest(2))) * (0.5 * w); } }
            for (v, c) in &n.cells { two += both(c, f, x, [p0, p1, Pt::new(f, x, c.tau2)], &self.plan, mix, w * v, &mut tr); } }
        let k = x * x * x * (4. / (16. * PI * PI).powi(2)); ((0..nr).map(|r| (0..nf).map(|j| (lo[r * nf + j] * k, tr[r * nf + j] * k * -1.)).collect()).collect(), two * k * x * x * (-0.5 / (16. * PI * PI)))
    }
    /// dH(x) of each field: (loop, triangle) for gauge number ir.
    pub fn dh(&self, f: &dyn Fun, x: C, ir: usize) -> Vec<(C, C)> {
        let rho = self.rhos[ir]; let nf = self.nodes[0].k.len(); let mut o = vec![(ZERO, ZERO); nf]; let k = x * x * x * (4. / (16. * PI * PI).powi(2));
        for n in &self.nodes { let y = x * n.tau; let (gt, gs) = (ONE / kt(f, y), ONE / ks(f, y));
            for (o, v) in o.iter_mut().zip(&n.k) { o.0 += (gt * v.rest(0) + gs * (v.rest(1) + rho * v.rest(2))) * (0.5 * n.w * n.tau); }
            for (w, c) in &n.cells { for (o, t) in o.iter_mut().zip(sum3(c, f, x, ir, &self.plan)) { o.1 += t * (-n.w * n.tau * w); } } }
        o.into_iter().map(|(a, b)| (a * k, b * k)).collect()
    }
    /// A diagram of the same order in 1/N: two matter triangles and two internal gravitons, -1/2 int G W3 G W3. It does not depend on the gauge: W3 is transverse.
    pub fn dh2(&self, f: &dyn Fun, x: C, mix: &[f64]) -> C {
        let mut o = ZERO; for n in &self.nodes { for (w, c) in &n.cells { o += pair3(c, f, x, mix) * (-0.5 * n.w * n.tau * w); } } o * x * x * x * x * x * (4. / (16. * PI * PI).powi(3))
    }
}
/// Covariant cutoff of the action functions.
pub struct Cut<'a> { pub f: &'a dyn Fun, pub l: f64, pub m: i32, pub n: i32 }
impl Fun for Cut<'_> { fn d(&self, x: C) -> C { self.g(x) * self.f.d(x) } fn c(&self, x: C) -> C { self.g(x) * self.f.c(x) } fn dc(&self, x: C) -> (C, C) { let (g, (d, c)) = (self.g(x), self.f.dc(x)); (g * d, g * c) } }
impl Cut<'_> { fn g(&self, x: C) -> C { let y = x * (1. / self.l); let q = ONE + (0..self.m).fold(ONE, |a, _| a * y); (0..self.n).fold(ONE, |a, _| a * q) } }
#[cfg(test)]
mod tests { use super::*;
    /// One-pass assembly against the direct one (each gauge and two triangles separately); the geometry from disk is the same as the computed one.
    #[test]
    fn assembly() {
        let d = crate::data::Data::read("qa_240", 12); let f = Cut { f: &d, l: 1000., m: 2, n: 3 }; let mix = [-20., 48., 12.]; let dir = std::env::temp_dir().join(format!("gamma2-test-{}", std::process::id())); let ds = dir.to_str().unwrap(); let pr = Prec { nx: 4, nf: 12, slow: false, all: false };
        let get = || Grid::cached(ds, 1e-2, 1e3, 3, &[-3., 0.], pr, 6, 2, &ALL); let (g, a) = get(); let (h, b) = get(); std::fs::remove_dir_all(&dir).unwrap(); assert!(!a && b);
        for x in [polar(12., 0.3), polar(25., 0.9), c(7., 0.)] { let (o, t) = g.dh_all(&f, x, &mix); let (o2, t2) = h.dh_all(&f, x, &mix); assert!(t == t2); let e = g.dh2(&f, x, &mix); assert!((t - e).abs() < 1e-11 * e.abs(), "{t:?} {e:?}");
            for ir in 0..2 { for (j, r) in g.dh(&f, x, ir).iter().enumerate() { let v = o[ir][j]; assert!(v == o2[ir][j]); let m = r.0.abs() + r.1.abs(); assert!((v.0 - r.0).abs() < 1e-11 * m && (v.1 - r.1).abs() < 1e-11 * m, "{ir} {j} {v:?} {r:?}"); } } }
    }
    /// Lambda and the cutoff form enter only through a + b x + c H(x) (Planck mass, coefficient of C^2, field normalization) for any D(p^2), C(p^2) and in any gauge.
    /// Each diagram separately contains a nonlocal term p^2 ln p^2 L and does not satisfy this.
    #[test]
    fn cutoff_is_local() {
        struct S; impl Fun for S { fn d(&self, x: C) -> C { C::from(0.02) + C::from(0.05) / (ONE + x * 0.1) } fn c(&self, x: C) -> C { C::from(0.3) + C::from(0.5) / (ONE + x * 0.2) } }
        let g = Grid::build(&nodes(1e-2, 3e4, 4), &[-3., 0.], Prec { nx: 8, nf: 16, slow: false, all: false }, 12, 2, &ALL); let xs = [1., 2., 5., 12., 20., 30.];
        let rest = |f: &dyn Fun, y: &[f64]| -> Vec<f64> { let a: Vec<Vec<f64>> = xs.iter().map(|x| vec![1., *x, x * f.d((*x).into()).re]).collect(); let q = crate::cut::lsq(&a, y); a.iter().zip(y).map(|(r, y)| y - r.iter().zip(&q).map(|(a, b)| a * b).sum::<f64>()).collect() }; let mx = |v: &[f64]| v.iter().fold(0f64, |a, x| a.max(x.abs()));
        let d = crate::data::Data::read("qd_210", 12);
        for (f, lim, name) in [(&S as &dyn Fun, 0.03, "model"), (&d, 0.25, "descent 210")] { for ir in 0..2 { for (j, fl) in ALL.iter().enumerate() { let mut r = vec![]; for (l, m, n) in [(300., 2, 2), (1000., 2, 3)] { let c = Cut { f, l, m, n }; let v: Vec<(C, C)> = xs.iter().map(|x| g.dh(&c, (*x).into(), ir)[j]).collect(); r.push([rest(f, &v.iter().map(|v| v.0.re + v.1.re).collect::<Vec<_>>()), rest(f, &v.iter().map(|v| v.0.re).collect::<Vec<_>>())]); }
            let (s, one) = (mx(&r[0][0].iter().zip(&r[1][0]).map(|(a, b)| a - b).collect::<Vec<_>>()), mx(&r[0][1].iter().zip(&r[1][1]).map(|(a, b)| a - b).collect::<Vec<_>>())); println!("{name}, {fl:?}, rho {}: shift of the remainder when L changes: sum {s:.2e}, one loop {one:.2e}", g.rhos[ir]); assert!(s < lim * one, "{s} {one}"); } } }
    }
}
