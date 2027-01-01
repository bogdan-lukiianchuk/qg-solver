//! Kernel: the vertex with two external spin 2 gravitons (p, -p; p^2 = 1) and two internal ones (l, -l), averaged over directions of l, contracted with the propagator structures.
//! Units 1/(16 pi^2); the external polarization is normalized h_ab h_ab = 1, averaged over five. tau = l^2/p^2.
//! Channels: 0 - spin 2 projector (sum of five), 1 - theta theta, 2 - theta omega + omega theta, 3 - omega omega, 4 - vector (sum of three (l v + v l)/sqrt 2).
//! theta = delta - ll/l^2, omega = ll/l^2. Channels 3 and 4 are longitudinal on both legs.
use crate::{diag::*, geo::M4, num::*, quick::*, spin::*, verts::*, w2::*};
pub const NCH: usize = 5;
/// Full loop (pole discarded, ln p^2 = 0), vertex W2 with the same constants, factor at ln p^2 in them, factor at the logarithm of zero momentum in W2.
#[derive(Clone, Copy, Debug, Default)]
pub struct Ker { pub full: [f64; NCH], pub w2: [f64; NCH], pub log: [f64; NCH], pub zero: [f64; NCH] }
impl Ker {
    pub fn rest(&self, i: usize) -> f64 { self.full[i] - self.w2[i] }
    fn acc(&mut self, w: f64, o: &Ker) { for i in 0..NCH { self.full[i] += w * o.full[i]; self.w2[i] += w * o.w2[i]; self.log[i] += w * o.log[i]; self.zero[i] += w * o.zero[i]; } }
}
#[derive(Clone, Copy)]
pub struct Prec { /** nodes in the angle between l and p on a quarter circle */ pub nx: usize, /** nodes per Feynman parameter */ pub nf: usize, /** direct calculation instead of the fast one */ pub slow: bool, /** also compute the longitudinal channels 3, 4, which are zero in the remainder */ pub all: bool }
fn spin2(a: &V4, b: &V4, c: &V4) -> [M4; 5] { let r = 0.5f64.sqrt(); let s = 6f64.sqrt().recip(); [sum(&[(2f64.sqrt(), sym(a, b))]), sum(&[(2f64.sqrt(), sym(a, c))]), sum(&[(2f64.sqrt(), sym(b, c))]), sum(&[(r, sym(b, b)), (-r, sym(c, c))]), sum(&[(2. * s, sym(a, a)), (-s, sym(b, b)), (-s, sym(c, c))])] }
/// Angle t between l and p, l^2 = tau.
pub fn point(tau: f64, t: f64, pr: Prec, fs: &[Field]) -> Vec<Ker> { parts(tau, t, pr, fs).0 }
/// Leg momenta, channel terms and polarizations; all - together with the longitudinal channels 3, 4.
pub fn combos4(tau: f64, t: f64, all: bool) -> ([R2; 4], Vec<Combo>, Vec<[M4; 4]>) {
    let (c, s, l) = (t.cos(), t.sin(), tau.sqrt()); let (e2, e3) = ([0., 0., 1., 0.], [0., 0., 0., 1.]); let (u, n): (V4, V4) = ([c, s, 0., 0.], [-s, c, 0., 0.]);
    let ext = spin2(&[0., 1., 0., 0.], &e2, &e3); let tt = spin2(&n, &e2, &e3); let th = sum(&[(1., sym(&n, &n)), (1., sym(&e2, &e2)), (1., sym(&e3, &e3))]); let om = sym(&u, &u); let ve = [n, e2, e3].map(|v| sum(&[(2f64.sqrt(), sym(&u, &v))]));
    let mut pairs: [Vec<(M4, M4)>; NCH] = Default::default(); pairs[0] = tt.iter().map(|x| (*x, *x)).collect(); pairs[1] = vec![(th, th)]; pairs[2] = vec![(th, om), (om, th)]; pairs[3] = vec![(om, om)]; pairs[4] = ve.iter().map(|x| (*x, *x)).collect();
    if !all { pairs[3].clear(); pairs[4].clear(); }
    let k: [R2; 4] = [[1., 0.], [-1., 0.], [l * c, l * s], [-l * c, -l * s]]; 
    let mut cs = vec![]; let mut hs = vec![];
    // polarization numbers: identical leg matrices - identical numbers
    let mut lib: Vec<M4> = vec![]; let mut id = |m: &M4| -> u8 { lib.iter().position(|x| x == m).unwrap_or_else(|| { lib.push(*m); lib.len() - 1 }) as u8 };
    for (i, p) in pairs.iter().enumerate() { for (a, b) in p { for h in &ext { cs.push(Combo { ch: i, w: 0.2, pol: [id(h), id(h), id(a), id(b)] }); hs.push([*h, *h, *a, *b]); } } }
    (k, cs, hs)
}
fn parts(tau: f64, t: f64, pr: Prec, fs: &[Field]) -> (Vec<Ker>, [f64; 3]) {
    let t0 = std::time::Instant::now();
    let (k, cs, hs) = combos4(tau, t, pr.all); let mut o = vec![Ker::default(); fs.len()]; let mut full = vec![0.; NCH * fs.len()];
    let prep: Vec<Prep> = hs.iter().map(|h| Prep::new(&k, h)).collect(); let t1;
    if pr.slow { let ch: Vec<Vec<(f64, Vfun)>> = fs.iter().flat_map(|f| { let (k, cs, hs) = (&k, &cs, &hs); (0..NCH).map(move |i| cs.iter().zip(hs).filter(|c| c.0.ch == i).map(|(c, h)| (c.w * f.coef(), vertex(*f, k, h))).collect()) }).collect(); let top = topologies(&k, 1., &ch, false); t1 = t0.elapsed().as_secs_f64(); for t in top { t.slow(pr.nf, &mut full); } }
    else { let top = all(&prep, fs, &cs, NCH, &k); t1 = t0.elapsed().as_secs_f64(); let (q, r) = rules(pr.nf); for t in top { t.fast(q, r, 0., &mut full); } }
    for (i, x) in full.iter().enumerate() { o[i / NCH].full[i % NCH] = *x; }
    let t2 = t0.elapsed().as_secs_f64(); let w = W2::new(15);
    // the logarithm of zero momentum is set equal to ln l^2: it multiplies p^2 l^2 and goes into the renormalization of the Planck mass
    for (c, p) in cs.iter().zip(&prep) { let (x, y) = w.geo(&p.g, tau.ln()); let i = c.ch; for (o, f) in o.iter_mut().zip(fs) { let s = f.w2(); for j in 0..4 { o.w2[i] += c.w * s[j] * x[j]; } o.log[i] += c.w * (s[0] * x[1] + s[2] * x[3]); o.zero[i] += c.w * (s[0] * y[0] + s[2] * y[2]); } }
    (o, [t1, t2 - t1, t0.elapsed().as_secs_f64() - t2])
}
/// Parts of the time of point: numerators, integral over Feynman parameters, vertex W2.
pub fn profile(tau: f64, t: f64, pr: Prec, fs: &[Field]) -> String { let n = 10; let mut s = [0.; 3]; for _ in 0..n { let r = parts(tau, t, pr, fs).1; for i in 0..3 { s[i] += r[i]; } } let s = s.map(|x| x / n as f64 * 1e3); format!("numerators {:.2}, integrals {:.2}, W2 {:.2} ms", s[0], s[1], s[2]) }
/// Average over directions in 4D; l -> -l is a symmetry, so a quarter is enough.
pub fn kernel(tau: f64, pr: Prec, fs: &[Field]) -> Vec<Ker> { let mut o = vec![Ker::default(); fs.len()]; for (t, w) in gl(pr.nx, 0., 0.5 * PI) { for (o, k) in o.iter_mut().zip(point(tau, t, pr, fs)) { o.acc(w * 4. / PI * t.sin().powi(2), &k); } } o }
/// Nodes on [0, 1] clustered towards the ends and a short quadrature of a segment; computed once.
pub fn rules(nf: usize) -> &'static (Vec<(f64, f64, f64)>, Vec<(f64, f64)>) { static R: [std::sync::OnceLock<(Vec<(f64, f64, f64)>, Vec<(f64, f64)>)>; 65] = [const { std::sync::OnceLock::new() }; 65]; R[nf].get_or_init(|| (ends(nf), gl(8, 0., 1.))) }
/// Many values of tau on nt threads.
pub fn table(taus: &[f64], pr: Prec, nt: usize, fs: &[Field]) -> Vec<Vec<Ker>> { par(taus.len(), nt, |i| kernel(taus[i], pr, fs)) }
/// f(0), .., f(n - 1) on nt threads.
pub fn par<T: Send>(n: usize, nt: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = std::sync::atomic::AtomicUsize::new(0); let out = std::sync::Mutex::new(vec![]);
    std::thread::scope(|s| { for _ in 0..nt { s.spawn(|| loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= n { break; } let k = f(i); out.lock().unwrap().push((i, k)); }); } });
    let mut v = out.into_inner().unwrap(); v.sort_by_key(|x| x.0); v.into_iter().map(|x| x.1).collect()
}
