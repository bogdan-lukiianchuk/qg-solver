//! Curvature cubes in the equation for <hh>: S3 -> S3 + V3, S4 -> S4 + V4, the propagator as before. Addition to the right-hand side
//! dL = int_l { Y / K^2 [-V4 + 4 (2 S3 V3 + V3^2) / K1] - 4 V3 W3' / (K K1) }, Y = (4 - eta_h) R - 2 z R' + matter L - the whole line rate. At p = 0 it is zero, so the normalizations (Norms) and the condition on eta_h do not change.
use super::*;
use fluct::cubes::{Cubes, Wave};
/// Cube vertices at a point of the loop: three h by the list triples, four h [external: spin 2, scalar][internal], averaged over external modes, as in Node::b. Independent of the state.
pub struct Row { pub three: Vec<f64>, pub four: [f64; 4] }
/// Waves and all needed vertices of one point.
pub fn row(q: &Cubes, x: &Spot, list: &[[usize; 3]]) -> Row {
    let on = |h: &[M4; 6], k: &V4| -> [Wave; 6] { std::array::from_fn(|i| q.wave(&h[i], k)) }; let (ext, inn, out) = (on(&x.ext, &x.p), on(&x.inn, &x.l), on(&x.out, &neg(&x.k))); let three = list.iter().map(|[w, a, b]| q.value(&ext[*w].soft, &out[*a].soft, &inn[*b].soft)).collect();
    // the pairs (external, external) and (internal, internal) are the same for all combinations; at -p and -l the curvature is the same, so there are two distinct mixed pairs, and each occurs twice
    let (back, turn) = (on(&x.ext, &neg(&x.p)), on(&x.inn, &neg(&x.l))); let e: [_; 6] = std::array::from_fn(|w| q.pair(&ext[w], &back[w])); let i: [_; 6] = std::array::from_fn(|i| q.pair(&turn[i], &inn[i])); let mut four = [0.; 4];
    for w in 0..6 { let c = if w < 5 { 0.2 } else { 1. }; for n in 0..6 { let (a, b) = (&ext[w].soft, &inn[n].soft); let mix = q.value(&q.pair(&ext[w], &inn[n]), a, b) + q.value(&q.pair(&ext[w], &turn[n]), a, b); four[2 * (w == 5) as usize + (n == 5) as usize] += c * (q.value(&e[w], b, b) + q.value(&i[n], a, a) + 2. * mix); } } Row { three, four }
}
impl Slice {
    /// Cube vertices at all points.
    pub fn rows(&self, q: &Cubes, nt: usize) -> Vec<Row> { let list = triples(); par(self.t.len(), nt, |j| { let [z, z1, _] = self.t[j].z; let r = z.sqrt(); let c = ((z1 - z - self.p * self.p) / (2. * r * self.p)).clamp(-1., 1.); row(q, &Spot::new(self.p, r, c.acos()), &list) }) }
    /// Addition from the cubes [regulator rate, matter][spin 2, scalar] at state s and field eta e.
    pub fn cubes(&self, ln: &Links, rows: &[Row], s: &State, e: &[f64; 3]) -> [[f64; 2]; 2] {
        let list = triples(); let n1 = ln.one.len(); let zp = self.p * self.p; let mut o = [[0.; 2]; 2]; let cd = |z: f64| s.cd(z); let mut d = vec![];
        for ((n, l), v) in self.t.iter().zip(&self.legs).zip(rows) {
            let (k, k1) = (s.den(n.z[0]), s.den(n.z[1])); let y = [s.pace(n.z[0]), [blend(&l[0], e), blend(&l[1], e)]].map(|y| [0, 1].map(|i| n.w * y[i] / (k[i] * k[i]))); for u in 0..2 { for m in 0..2 { for i in 0..2 { o[u][m] -= y[u][i] * v.four[2 * m + i]; } } }
            diffs(&cd, &[zp, n.z[0], n.z[1]], &ln.one.list, &mut d); for (h, ([w, a, b], c)) in list.iter().zip(n.a.chunks(n1)).enumerate() { let v3 = v.three[h]; let s3 = dn(c, s.link(), 0., &d); let (m, c) = if *w < 5 { (0, 0.8) } else { (1, 4.) }; let (i, g) = ((*b == 5) as usize, c / k1[(*a == 5) as usize]); let x = g * v3 * (2. * s3 + v3); for u in 0..2 { o[u][m] += x * y[u][i]; } o[1][m] -= n.w * g * v3 * blend(&n.three[h], e) / k[i]; }
        } o
    }
}
/// Addition per unit of each cube at state s: [R^3, R S^2, R C^2, S^3, C S S, C^3][order c, order c^2][spin 2, scalar]; smearing - from q.
pub fn units(q: &Cubes, sl: &Slice, ln: &Links, s: &State, e: &[f64; 3], nt: usize) -> [[[f64; 2]; 2]; 6] { std::array::from_fn(|i| { let mut c = [0.; 6]; c[i] = 1.; let mut r = sl.rows(&Cubes { c, ..*q }, nt); let sum = |r: &[Row]| { let v = sl.cubes(ln, r, s, e); [0, 1].map(|m| v[0][m] + v[1][m]) }; let a = sum(&r); for r in &mut r { for v in r.three.iter_mut().chain(&mut r.four) { *v = -*v; } } let b = sum(&r); [[0, 1].map(|m| 0.5 * (a[m] - b[m])), [0, 1].map(|m| 0.5 * (a[m] + b[m]))] }) }
#[cfg(test)]
mod tests { use super::*;
    fn slice(p: f64, on: [bool; 3], g: Grid) -> (Links, Slice) { let ln = Links::new(); let s = Slice::new(&ln, Reg::gauss(1.), p, g, &Ball::new([3, 6, 4]), on, 2, ""); (ln, s) }
    const Q: Cubes = Cubes { c: [0.3, -0.7, 1.1, 0.4, -0.9, 0.6], b: 1.5, n: 1 };
    /// Vertices row - the same as in Cubes::four and form at the actual momenta with their signs.
    #[test]
    fn same_vertices() { let x = Spot::new(0.7, 1.1, 0.8); let list = triples(); let v = row(&Q, &x, &list); let w = |h: &M4, k: &V4| Q.wave(h, k); let mut four = [0.; 4]; for a in 0..6 { for b in 0..6 { let c = if a < 5 { 0.2 } else { 1. }; let (h, i) = (&x.ext[a], &x.inn[b]); four[2 * (a == 5) as usize + (b == 5) as usize] += c * Q.four([&w(h, &x.p), &w(h, &neg(&x.p)), &w(i, &neg(&x.l)), &w(i, &x.l)])[0]; } } println!("{four:?} {:?}", v.four); for i in 0..4 { assert!((four[i] - v.four[i]).abs() < 1e-12 && four[i].abs() > 1e-3); }
        for ([a, o, i], v) in list.iter().zip(&v.three) { let e = Q.form(&w(&x.ext[*a], &x.p).soft, &w(&x.out[*o], &neg(&x.k)).soft, &w(&x.inn[*i], &x.l).soft)[0]; assert!((v - e).abs() < 1e-13); } }
    /// Vertices opposite to S3 and S4: the matter rate must give minus the legs and minus the three h from Slice::at.
    #[test]
    fn against_line() { let (ln, sl) = slice(0.6, [true, true, false], Grid { nr: 1, na: 4, top: 10. }); let s = State::read(&crate::state::plain()); let e = [0.05, -0.03, -0.01]; let list = triples(); let (n1, n2) = (ln.one.len(), ln.two.len()); let mut d = vec![];
        let rows: Vec<Row> = sl.t.iter().map(|n| { let z = 0.36; diffs(&|z| s.cd(z), &[z, n.z[0], n.z[1]], &ln.one.list, &mut d); let three = n.a.chunks(n1).map(|c| -dn(c, s.link(), 0., &d)).collect(); diffs(&|z| s.cd(z), &[z, n.z[0], 0., n.z[2], n.z[1]], &ln.two.list, &mut d); Row { three, four: std::array::from_fn(|j| -dn(&n.b[j * n2..(j + 1) * n2], s.link(), 0., &d)) } }).collect(); assert!(rows[0].three.len() == list.len());
        let on = [true, true, false]; let v = sl.at(&ln, &s, &e, on, &Norms::new(&ln, &s, &[&sl], on, 2)); let o = sl.cubes(&ln, &rows, &s, &e)[1]; for m in 0..2 { let b: f64 = v.iter().map(|v| v[0][m] + v[1][m] + v[3][m]).sum(); println!("{} {b}", o[m]); assert!((o[m] + b).abs() < 1e-12 * (1. + b.abs()) && b.abs() > 1e-3); } }
    /// Regulator rate against the graviton loop fluct::hh: instead of cubes - a shift of C and D in the same vertices, the propagators as before.
    #[test]
    fn against_fluct() { use fluct::hh; for p in [0.5, 0.9] { let ln = Links::new(); let g = Grid { nr: 4, na: 14, top: 2.5 }; let at: Vec<_> = g.radii().iter().enumerate().filter(|(_, r)| r.0 < 2.5).flat_map(|(i, (r, wr))| g.angles().into_iter().map(move |(t, wt)| (i, *r, t, wr * wt * 2. * r.powi(3) / (8. * PI * PI)))).collect(); /* matter loops are not needed here */ let sl = Slice { p, own: Default::default(), ans: Default::default(), rings: g.radii(), legs: vec![[[0.; 4]; 2]; at.len()], t: nodes(&ln, p, &at, &triples(), 2), tail: vec![], last: vec![] }; let s = State::read(&crate::state::plain()); let (n1, n2) = (ln.one.len(), ln.two.len()); let mut d = vec![]; let bump = |z: f64| { let u = 1. / (1. + z); [0.3, -0.2].map(|c| [c * u, -c * u * u, c * u.powi(3), -c * u.powi(4)]) };
        let rows: Vec<Row> = sl.t.iter().map(|n| { diffs(&bump, &[p * p, n.z[0], n.z[1]], &ln.one.list, &mut d); let three = n.a.chunks(n1).map(|c| dn(c, 0., 0., &d)).collect(); diffs(&bump, &[p * p, n.z[0], 0., n.z[2], n.z[1]], &ln.two.list, &mut d); Row { three, four: std::array::from_fn(|j| dn(&n.b[j * n2..(j + 1) * n2], 0., 0., &d)) } }).collect(); let o = sl.cubes(&ln, &rows, &s, &[0.; 3]);
        let lp = hh::Loop::at(s.a.with(s.cut), 0., &[p * p], hh::Grid { nr: 12, na: 14 }, 2); let k = |z: f64| { let r = |z: f64| { let k = s.den(z); let g = (-z * z).exp(); [k[0] - s.cut[0] * g, k[1] - s.cut[1] * g] }; let h = 1e-4; let (a, b) = (r(z + h), r((z - h).max(0.))); let v = r(z); [0, 1].map(|i| [v[i], (a[i] - b[i]) / (z + h - (z - h).max(0.))]) }; let run = |x: f64| lp.run(s.link(), &|z| { let (a, b) = (s.cd(z), bump(z)); std::array::from_fn(|m| std::array::from_fn(|i| a[m][i] + x * b[m][i])) }, &k, s.eta, 2).unwrap()[0]; let (a, b) = (run(1.), run(0.));
        for m in 0..2 { let e = a[m] - b[m]; println!("p {p} mode {m}: {} and {e}", o[0][m]); assert!((o[0][m] - e).abs() < 2e-3 * e.abs() && e.abs() > 1e-4 && o[1][m] == 0.); } } }
    const PS: [f64; 2] = [0.4, 1.3]; const ETA: [f64; 3] = [0.5, -0.5, 0.4]; const TOP: f64 = 8.;
    /// Matter addition [p][field][mode] by psicurv::direct::whole: with cubes Q minus without them; recomputation - test whole_values.
    const WHOLE: [[[f64; 2]; 3]; 2] = [[[-0.0000275, 0.0000174], [0.0016712, -0.0019039], [0.0001387, -0.0002883]], [[-0.0003217, 0.0001788], [0.0145822, -0.0431092], [0.0011406, -0.0066141]]];
    /// Reference numbers WHOLE; two minutes on 4 threads. Run when editing WHOLE, fluct::cubes or the cube vertices in psicurv::direct.
    #[test]
    #[ignore]
    fn whole_values() { use psicurv::{direct::{finite::{Net, MIX}, whole, Verts}, own::Own}; let line = crate::state::plain(); let v = Verts::new(); let n = Net { nr: 4, na: 12, nu: 3, nb: 8 }; let run = |l: &str| { let (o, a) = Own::cubed(l); let w = o.wt; let ps = [o.point(a, w)]; whole::close(&v, &ps, &[ETA], &PS, 4, TOP, n, 4) }; let (a, b) = (run(&(Q.tag() + &line)), run(&line));
        let got: [[[f64; 2]; 3]; 2] = std::array::from_fn(|at| std::array::from_fn(|f| std::array::from_fn(|m| MIX[f] * (0..4).map(|k| a[0][at][m][k][f] - b[0][at][m][k][f]).sum::<f64>()))); println!("{got:.7?}"); for (a, b) in got.iter().flatten().flatten().zip(WHOLE.iter().flatten().flatten()) { assert!((a - b).abs() < 1e-6, "{a} {b}"); } }
    /// Matter contribution against psicurv::direct::whole: a different order of integration (the field line last), graviton vertices are assembled by different code.
    #[test]
    fn other_code() { let st = State::read(&crate::state::plain()); for (p, need, f) in [(PS[0], &WHOLE[0], 1), (PS[1], &WHOLE[1], 0), (PS[0], &WHOLE[0], 2)] { let on = [0, 1, 2].map(|i| i == f); let (ln, sl) = slice(p, on, Grid { nr: 2, na: 8, top: TOP }); let v = sl.cubes(&ln, &sl.rows(&Q, 2), &st, &ETA)[1]; for m in 0..2 { println!("p {p}, field {f}, mode {m}: {:+.6} and {:+.6}", v[m], need[f][m]); assert!((v[m] - need[f][m]).abs() < 2e-6 + 0.01 * need[f][m].abs()); } } }
    /// An external scalar is a change of coordinates and a dilation, so C^3 does not see it at any order, and spin 2 has no linear R.
    #[test]
    fn hidden_modes() { let (ln, sl) = slice(0.8, [true, false, false], Grid { nr: 1, na: 4, top: 10. }); let u = units(&Q, &sl, &ln, &State::read(&crate::state::plain()), &[0.05, 0., 0.], 2); println!("{u:?}"); assert!(u[5][0][1].abs() < 1e-14 && u[5][1][1].abs() < 1e-14 && u[0][1][0].abs() < 1e-14); assert!(u[5][0][0].abs() > 1e-6 && u[0][1][1].abs() > 1e-6); }
    /// At p -> 0 the addition dies out as p^2, and units - expansion in powers of c.
    #[test]
    fn small_momentum() { let g = Grid { nr: 1, na: 4, top: 10. }; let on = [true, false, false]; let st = State::read(&crate::state::plain()); let e = [0.05, 0., 0.]; let v = [0.01, 0.02].map(|p| { let (ln, sl) = slice(p, on, g); let o = sl.cubes(&ln, &sl.rows(&Q, 2), &st, &e); [0, 1].map(|m| o[0][m] + o[1][m]) }); println!("{v:?}"); for m in 0..2 { assert!((v[1][m] / v[0][m] - 4.).abs() < 0.05); }
        let (ln, sl) = slice(0.8, on, g); let u = units(&Q, &sl, &ln, &st, &e, 2); let c = [0., 0.4, 0., 0., 0., 0.]; let o = sl.cubes(&ln, &sl.rows(&Cubes { c, ..Q }, 2), &st, &e); for m in 0..2 { let (a, b) = (o[0][m] + o[1][m], 0.4 * u[1][0][m] + 0.16 * u[1][1][m]); assert!((a - b).abs() < 1e-10 * (1. + a.abs()) && a.abs() > 1e-6, "{a} {b}"); } }
}
