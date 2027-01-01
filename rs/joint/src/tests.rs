use super::*;
use psicurv::direct::{close, dimensions};
use std::sync::OnceLock;
/// Solutions at D(0) = 1 (Y in the loop, without the constant at tr h^2) and 0.7 (an older one); coarse grid.
const TEXT: &str = include_str!("../data/test.txt");
const SMALL: Net = Net { n: 3, nr: 2, na: 2 };
/// eta (phi, ψ, A) in the regulators and contribution [phi, ψ, A, direct].
const PAIR: ([f64; 3], [f64; 4]) = ([0.0724955, -0.0792886, -0.0110042], [-0.00137, -0.00026, -0.00311, -0.00019]);
fn table() -> &'static (Vec<Case>, Kit) { static T: OnceLock<(Vec<Case>, Kit)> = OnceLock::new(); T.get_or_init(|| (cases(TEXT, SMALL, 4), Kit::new(1., TOP, 4))) }
fn near(a: f64, b: f64, e: f64, s: &str) { assert!((a - b).abs() < e, "{s}: {a} {b}"); }
/// Sources at any eta are a combination of three sets.
#[test]
fn linear() {
    let (c, _) = table(); let e = [0.3, -0.45, 0.]; let p = Point { eta: e[1], ..c[0].p.clone() }; let a = Source::new(&[p], &[e[0]], Rate::Full, SMALL.n, (SMALL.nr, SMALL.na), 4, None).remove(0); let b = c[0].source(&e);
    let top = a.b.iter().flatten().flatten().fold(0f64, |o, x| o.max(x.abs())); assert!(top > 1e-3 && a.z == b.z); for (x, y) in a.b.iter().flatten().flatten().zip(b.b.iter().flatten().flatten()) { near(*x, *y, 1e-12 * (1. + top), "source"); }
}
/// Without corrections - the same dimensions as for the direct loop.
#[test]
fn base() {
    let (c, k) = table(); let ps: Vec<Point> = c.iter().map(|c| c.p.clone()).collect(); let d = dimensions(&Verts::new(), &ps, Rate::Full, (10, 8), 4);
    for (c, d) in c.iter().zip(d) { let a = solve(k, c, NONE, None).unwrap(); println!("{:?} {:+.6}; {d:?}", a.eta, a.yuk); near(a.eta[1], d[0], 2e-5, "eta_ψ"); near(a.eta[0], d[1], 2e-5, "eta_phi"); near(a.yuk, d[2], 2e-5, "y'/y"); }
}
/// Vertex contribution is the same as psicurv::direct::close with the solution at each point separately.
#[test]
fn closed() {
    let (c, _) = table(); let e = [0.1, -0.2, 0.]; let y = 0.004; let c = &c[0]; let s = c.source(&e); let dims = [e[1] + 0.5 * e[0] - y + c.eh, e[1] + c.eh, e[0] + c.eh];
    let o = close(&c.p, Rate::Full, &|z| s.solved(dims).at(z)); let v = c.vertices(&e, y); for (a, b) in [(v[0], -o[2]), (v[1], -o[1]), (v[3], o[0])] { assert!(a.abs() > 1e-5); near(a, b, 1e-13, "vertices"); } assert!(v[2] == 0.);
}
/// Constant within the full rate: at D(0) = 0.7 an independent calculation gives -0.008; -0.014; +0.007, at D(0) = 1 the numbers below come from a loop in constant h0, without psicurv vertices; the same loop gives the subtraction with the rate R + matter L.
#[test]
fn constant() {
    let (c, _) = table(); for (a, b) in c[1].soft.iter().zip([-0.008, -0.014, 0.007]) { near(*a, b, 6e-4, "f33(0)"); } for (a, b) in c[0].soft.iter().zip([-0.05053, -0.08486, 0.05875]) { near(*a, b, 2e-4, "f33(0)"); }
    near(total(&c[0].constant()), -0.0026, 1e-4, "subtraction"); let v = c[0].constant(); let one = v[3] / c[0].soft[0]; near(-one, 0.533, 3e-3, "vertex constant"); near(v[1], one * -c[0].soft[1], 1e-12, "ψ"); near(v[0], one * -c[0].soft[2], 1e-12, "phi");
    // independent of the field eta; together with the other arrangements - the whole loop
    let c = &c[0]; let p = Point { eta: 0.4, ..c.p.clone() }; let g = soft(&Verts::new(), &[p], &[-0.3], TOP, (SMALL.nr + 1, SMALL.na + 2), 4)[0]; for (a, b) in g.iter().zip(&c.soft) { near(*a, *b, 1e-12, "eta"); }
}
/// The dimensions without corrections at top 2.7 are those that the fluct solver itself prints for this line; they set the matter L and --more.
#[test]
fn own_eta() { let (c, _) = table(); for (a, b) in fluct_eta(&c[0].p).iter().zip([0.11986072, -0.13029168, -0.00485170]) { near(*a, b, 2e-5, "eta fluct"); } }
/// Exchange of two gravitons - numbers of the quartic program (fluct file pair), which has its own form of the graviton line.
#[test]
fn two() { let (c, k) = table(); let x = c[0].exchange(k, &PAIR.0); println!("{x:?}"); for (a, b) in x.iter().zip(PAIR.1) { near(*a, b, 6e-6, "exchange of two"); } }
/// With numbers instead of forms eta and y'/y are the simple loop at the same dimensions in the regulators (different code, psicurv) plus the shifts, each once.
#[test]
fn added() {
    let (c, k) = table(); let c = &c[0]; let a = solve(k, c, Parts { vertices: true, pair: true, four: true, ..NONE }, None).unwrap(); let b = pairs(&Verts::new(), &[Point { eta: a.eta[1], ..c.p.clone() }], &[a.eta[0]], (Rate::Full, Legs::All), -1., 10, 8, 4)[0][1];
    let x = a.add.iter().fold([0.; 4], |o, x| plus(&o, x)); assert!(x[..2].iter().chain(&x[3..]).all(|x| x.abs() > 1e-3)); near(a.eta[1], x[1] - b[1], 2e-5, "eta_ψ"); near(a.eta[0], x[0] - b[2], 2e-5, "eta_phi"); near(a.yuk, a.eta[1] + 0.5 * a.eta[0] + b[0] + x[3], 2e-5, "y'/y");
}
/// Together with f(z) the forms do not enter the hh vertices: the answer with forms does not depend on split, and without f(z) the difference is the known one (+0.0054 at D(0) = 1).
#[test]
fn once() {
    let (c, k) = table(); let c = &c[0]; let y = |w: Parts| solve(k, c, w, None).unwrap().yuk; let all = Parts { forms: true, vertices: true, pair: true, ..NONE }; assert!(y(all) == y(Parts { split: true, ..all })); let f = Parts { forms: true, ..NONE }; near(y(f) - y(Parts { split: true, ..f }), 0.0054, 2e-4, "forms in the hh vertex");
}
/// Remainders of the equations at h0 are from the direct loop at the same dimensions; on a dense grid the combination is as in an independent calculation.
#[test]
fn rest() {
    let (c, _) = table(); let c = &c[0]; let e = [0.17377, -0.21659, 0.]; let y = -0.00449; let loop_ = |n: (usize, usize)| pairs(&Verts::new(), &[Point { eta: e[1], ..c.p.clone() }], &[e[0]], (Rate::Full, Legs::All), 1e-3, n.0, n.1, 4)[0][1]; let whole = |b: [f64; 3]| [b[0], b[1] + (e[1] + c.eh) / 16., b[2] + (e[0] + c.eh) / 4.]; let (r, q, x) = c.left(&e, y);
    println!("{r:?} {q} {x}"); for (a, b) in r.iter().zip(whole(loop_((SMALL.nr + 1, SMALL.na + 2)))) { near(*a, b, 1e-12, "remainder"); } near(q, r[0] - r[1] - 0.5 * r[2], 1e-14, "combination"); let g = whole(loop_((6, 8))); near(g[0] - g[1] - 0.5 * g[2], -0.0045, 2e-4, "reference"); let om = y - e[1] - 0.5 * e[0]; let one = close(&c.p, Rate::Full, &|_| [[1., 0., 0.]; 2])[0]; near(x, -q / (c.eh - om) * one, 1e-12, "measure of inaccuracy");
}
/// The found point satisfies its equations: the shifts are computed at its own eta, and with numbers instead of forms the answer is the answer without corrections plus the shifts.
#[test]
fn joint() {
    let (c, k) = table(); let c = &c[0]; let all = Parts { forms: true, vertices: true, pair: true, ..NONE }; let a = solve(k, c, all, None).unwrap();
    for (x, y) in [(c.vertices(&a.eta, a.yuk), a.add[0]), (c.constant(), a.add[1]), (c.exchange(k, &a.eta), a.add[2])] { for i in 0..4 { near(x[i], y[i], 1e-6, "shift"); } } assert!(a.add[3] == [0.; 4]);
    // from a different start - to the same place
    let b = solve(k, c, all, Some(&solve(k, c, Parts { pair: true, ..NONE }, None).unwrap().run)).unwrap(); for i in 0..3 { near(a.eta[i], b.eta[i], 1e-6, "eta"); } near(a.yuk, b.yuk, 1e-6, "y'/y");
    // infinitely slow decay is the same as without it
    let f = solve(k, c, Parts { fade: 1e9, ..all }, None).unwrap(); near(a.yuk, f.yuk, 1e-7, "decay");
}
/// Four-field couplings, the part without a closed loop; the previous solution has a point too.
#[test]
fn four() { let (c, _) = table(); println!("{:?}", c[0].four); near(total(&c[0].four), -0.00049, 1e-5, "four fields"); assert!(c[0].four.iter().all(|x| x.is_finite())); }
const ONE: Parts = Parts { vertices: true, pair: true, one: One::Whole, ..NONE };
/// Corrections to the one-h vertex at any eta are a combination of three sets; the same as Single::new with these eta.
#[test]
fn single() {
    let (c, _) = table(); let e = [0.3, -0.45, 0.]; let y = 0.01; for c in c { let p = Point { eta: e[1], ..c.p.clone() }; let a = Single::new(&[p.clone()], &[[e[0], e[1], c.eh, y]], Rate::Full, SMALL.n, TOP, (SMALL.nr + 1, SMALL.na + 2), 4, None).remove(0); let b = c.single(&e, y);
        for z in [0.1, 1., 5.] { let (a, b) = (a.at(z, Grow::Own), b.at(z, Grow::Own)); assert!(a.v.iter().all(|x| x.abs() > 1e-6)); for (x, y) in a.v.iter().chain(&a.own).chain([&a.bend]).zip(b.v.iter().chain(&b.own).chain([&b.bend])) { near(*x, *y, 1e-10 * (1. + x.abs()), "one-h vertex"); } }
        for i in 0..3 { near(a.gap[i], b.gap[i], 1e-11, "constant"); }
        // places and signs in the system: [phi, ψ, A, direct] = [-Z_phi, -Z_ψ, 0, y]
        for whole in [false, true] { let o = swap(&p, e[0], Rate::Full, &|z| a.at(z, Grow::Own), TOP, !whole, false); let x = c.swapped(&e, y, whole); for (a, b) in x.iter().zip([-o[2], -o[1], 0., o[0]]) { near(*a, b, 1e-10, "exchange"); } assert!(x[2] == 0. && [0, 1, 3].iter().all(|i| x[*i].abs() > 1e-5), "{x:?}"); } }
}
/// One-h vertex in the common system: the shift is computed at the found eta themselves and enters once.
#[test]
fn inside() {
    let (c, k) = table(); let c = &c[0]; for one in [One::First, One::Whole] { let a = solve(k, c, Parts { one, ..ONE }, None).unwrap(); let x = c.swapped(&a.eta, a.yuk, one == One::Whole); for i in 0..4 { near(x[i], a.add[4][i], 1e-6, "shift"); }
        let b = pairs(&Verts::new(), &[Point { eta: a.eta[1], ..c.p.clone() }], &[a.eta[0]], (Rate::Full, Legs::All), -1., 10, 8, 4)[0][1]; let x = a.add.iter().fold([0.; 4], |o, x| plus(&o, x)); near(a.eta[1], x[1] - b[1], 2e-5, "eta_ψ"); near(a.eta[0], x[0] - b[2], 2e-5, "eta_phi"); near(a.yuk, a.eta[1] + 0.5 * a.eta[0] + b[0] + x[3], 2e-5, "y'/y"); }
}
#[test]
#[should_panic(expected = "already contains forms")]
fn twice() { let (c, k) = table(); let _ = solve(k, &c[0], Parts { forms: true, ..ONE }, None); }
/// Shares of previous steps: on a linear map with eigenvalues larger than 1 in modulus simple steps diverge, while the combination reaches the fixed point.
#[test]
fn mixing() {
    let g = |x: &[f64]| vec![1. - 1.7 * x[0] + 0.4 * x[1], -0.5 + 0.3 * x[0] - 1.2 * x[1], 0.2 + 0.5 * x[2]]; let (mut gs, mut rs): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (vec![], vec![]); let mut x = vec![0.; 3];
    for _ in 0..6 { let n = g(&x); rs.push(n.iter().zip(&x).map(|(a, b)| a - b).collect()); gs.push(n); let m = blend(&rs); near(m.iter().sum(), 1., 1e-12, "sum of shares"); x = (0..3).map(|i| gs.iter().zip(&m).map(|(g, m)| g[i] * m).sum()).collect(); } for (a, b) in x.iter().zip(g(&x)) { near(*a, b, 1e-6, "fixed point"); }
}
/// The fast system (woven) without corrections inside loops is the solve answer.
#[test]
fn light() {
    use crate::woven::*; let (c, kit) = table(); let a = solve(kit, &c[0], ONE, None).unwrap(); let b = Light::new(kit, &c[0], ONE).solve(&c[0], None).unwrap(); for i in 0..3 { near(a.eta[i], b.eta[i], 1e-6, "eta"); } near(a.yuk, b.yuk, 1e-6, "y'/y");
}
/// A start from the corrections of a previous solution gives the same answer as from zero, and in fewer steps.
#[test]
fn warm() {
    use crate::woven::*; use psicurv::direct::kernel::FULL; let (c, kit) = table(); let c = &c[0]; let k = &kernels(std::slice::from_ref(c), Net { n: 3, nr: 2, na: 2 }, 4)[0]; let light = Light::new(kit, c, Parts { vertices: true, pair: true, one: One::Whole, ..NONE });
    let mut e = crate::woven::Added { at: vec![Extra::default(); k.z.len()], start: Default::default() }; let a = solve_from(&light, c, k, &FULL, 20, 1e-7, 4, Some(&e), None); for (x, z) in e.at.iter_mut().zip(&k.z) { x.two[1][0] += 1e-2 * z / (1. + z); }
    let (cold, warm) = (solve_from(&light, c, k, &FULL, 20, 1e-7, 4, Some(&e), None), solve_from(&light, c, k, &FULL, 20, 1e-7, 4, Some(&e), a.shapes.as_ref())); let y = |w: &Woven| *w.yuk.last().unwrap(); println!("{} {} {}: {} {}", y(&a), y(&cold), y(&warm), cold.yuk.len(), warm.yuk.len());
    near(y(&warm), y(&cold), 1e-6, "warm start"); assert!((y(&cold) - y(&a)).abs() > 1e-3 && cold.done && warm.done && !solve_from(&light, c, k, &FULL, 1, 1e-7, 4, Some(&e), None).done); assert!(warm.yuk.len() < cold.yuk.len(), "{} {}", warm.yuk.len(), cold.yuk.len());
}
/// Stop: a small shift of the answer, a small residual and at least one step are all needed.
#[test]
fn stops() { assert!(settled(&[0.1, 0.100001], 1e-4, 1e-5)); assert!(!settled(&[0.1, 0.100001], 0.5, 1e-5)); assert!(!settled(&[0.1, 0.2], 1e-4, 1e-5)); assert!(!settled(&[0.1], 0., 1e-5)); }
/// Width of the scalar regulator: the graviton line of quartic and its rates, of one regulator and full, are the same as in psicurv, which is checked separately.
#[test]
fn span() {
    let line = include_str!("../../inner/data/wide72.txt").lines().next().unwrap(); let (o, a) = psicurv::own::Own::cubed(line); assert!(o.span == 1.8); let w = o.wt; let p = o.point(a, w); let q = quartic::Point::fluct(line); let own = q.own.as_ref().unwrap();
    for z in [0.05, 0.4, 1., 1.7, 3., 6.] { let (k, s) = (own.leg(a, z), own.whole(a, z)); let [g, c] = [psicurv::direct::Rate::Full, psicurv::direct::Rate::Cut].map(|r| psicurv::direct::line(&p, z, r)); for i in 0..2 { let y = k[i][0]; for (x, y) in [(1. / y, g[i].0), (-k[i][1] / (y * y), c[i].1), (-s[i] / (y * y), g[i].1)] { assert!((x - y).abs() < 1e-6 * (1. + y.abs()), "z {z} {i}: {x} {y}"); } } }
}
