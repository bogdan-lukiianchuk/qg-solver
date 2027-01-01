use super::*; use psicurv::{direct::{pairs_both, Legs, Rate, Verts}, own::Own};
/// fluct solution at D(0) = 1.5.
pub(crate) fn state() -> Point { let (own, a) = Own::cubed(include_str!("../../inner/data/own80.txt").lines().nth(5).unwrap()); let w = own.wt; own.point(a, w) }
const ONE: Weight = Weight { w: 1., part: 1., rest: 1. };
/// Point weights: integral d^4 l / (2 pi)^4 of a Gaussian function centred away from the four centres, as many points as at ray nodes and at the node itself.
#[test]
fn points() { let cs = [[0.; 4], [0., 0., 0., 1.2], [0., 0., 0.9, 0.5], [0., 0., 0.9, 1.7]]; let c = [0.2, -0.3, 0.4, 0.5]; let sh = Shell::new(&|z| 1. / (0.02 + (z - 1.).powi(2)), 0.5); for (n, lots, e) in [(64, 256, 0.01), (256, 64, 0.01), (16384, 1, 0.005)] { let s = (0..lots).map(|lot| (0..n).flat_map(|j| spot(j, n, lot, lot == 1, &sh, &cs)).map(|(l, w)| { let d: V4 = std::array::from_fn(|i| l[i] - c[i]); w * (-dot(&d, &d)).exp() }).sum::<f64>() / (2 * n) as f64).sum::<f64>() / lots as f64; let r = s * 16. * PI * PI; println!("{n} x {lots}: {r:.4}"); assert!((r - 1.).abs() < e, "{n}: {r}"); } }
/// Legs p and q are on equal footing: the integrand with swapped legs is the same, in every arrangement and at any point l.
#[test]
fn swap() {
    let st = state(); let g = Grav::new(&st, [0.; 2], 0.); let (f, s) = (exact::Act::default(), spin::Act::default()); let (p, q): (V4, V4) = ([0., 0., 0., 0.8], [0., 0., 1.16, 0.59]); let (a, b) = (fluct::geom::modes([0., 1.]), modes(&q)); let four = |m: &[M4; 6]| -> [M4; 4] { std::array::from_fn(|i| m[i]) }; let all: Vec<(usize, usize)> = (0..24).map(|n| (n / 6, n % 6)).collect(); let (x, y) = (Side::of(&g, (four(&a), p), (b, q), all.clone()), Side::of(&g, (four(&b), q), (a, p), all)); let mut r = Room::default();
    for on in [[true, false, false], [false, true, false], [false, false, true]] { for l in [[0.3, -0.2, 0.5, 0.4], [1.1, 0.4, -0.7, 1.9]] { let (mut u, mut v) = (Heaps::default(), Heaps::default()); x.at(&g, (&f, &s), &l, ONE, on, &mut r, &mut u); y.at(&g, (&f, &s), &l, ONE, on, &mut r, &mut v); let (mut bad, mut top) = (0f64, 0f64); for k in 0..2 { for i in 0..4 { for j in 0..4 { for (a, b) in u[k][i][j].flat().iter().zip(v[k][j][i].flat()) { bad = bad.max((a - b).abs()); top = top.max(a.abs()); } } } } println!("{on:?}: {bad:.1e} of {top:.2e}"); assert!(top > 1e-6 && bad < 1e-8 * top, "{on:?}"); } }
}
/// At q = -p the loop over points is the same as the former one on a grid: separately without 'both h on the graviton' and that one alone; [Yukawa, ψ]. Tolerance - the noise of 1024 points (larger for the second) and of the 2 x 4 grid; at 4096 points and grid 4 x 6 they differ by 0-2 % for large numbers and by up to 0.0006 for the rest. The third number, phi, is absent at q = -p: trace of a field without momentum.
#[test]
fn against_mesh() {
    let st = state(); let g = Grav::new(&st, [0.; 2], 0.); let (f, s) = (exact::Act::default(), spin::Act::default()); let x = 1.; let q = [0., 1e-9, 1e-9, -x]; let m = modes(&q); let vs = Verts::new(); let waves = [4usize, 1, 3, 5];
    let inv = |a: &Amp| [0.5 * (a.yuk[0][0] + a.yuk[1][0]), 0.25 * (0..4).map(|i| 0.5 * (a.slope[i][0][i] + a.slope[i][1][i] * if i == 0 { 1. } else { -1. })).sum::<f64>()];
    let o: Vec<Heaps> = (0..4).map(|lot| gap_at(&g, (&f, &s), x, &q, 1., (256, lot), false, [true; 3], false, 3)).collect();
    for (k, legs) in [Legs::Once, Legs::Line].into_iter().enumerate() { let old = [x, 1e-3].map(|x| pairs_both(&vs, std::slice::from_ref(&st), &[0.], (Rate::Full, legs), x, 2, 4, 3, None)[0]);
        for w in 0..2 { let get = |o: &Heaps| -> [f64; 2] { let u = |i: usize| { let sg = outer()[i].iter().zip(&m[waves[i]]).map(|(a, b)| a * b).sum::<f64>(); inv(&o[k][i][waves[i]]).map(|x| x * sg) }; if w == 1 { u(3) } else { let (a, b, c) = (u(0), u(1), u(2)); [0, 1].map(|i| 0.2 * a[i] + 0.4 * b[i] + 0.4 * c[i]) } };
            for j in 0..2 { let a = o.iter().map(|o| get(o)[j]).sum::<f64>() / 4.; let need = old[0][w][j].0 - old[1][w][j].0; println!("{legs:?} {w} {j}: {a:+.5} {need:+.5}"); assert!((a - need).abs() < [0.07, 0.2][k] * need.abs() + 1e-3, "{legs:?} {w} {j}"); } } }
}
/// Own functions for the vertices with three and with four h: the same functions change nothing; with action h^3 twice as large, the term with two such vertices is four times larger, the term with h^4 is the former one. The separately computed h^4 term and its unit shifts are the same as through own functions.
#[test]
fn own_vertices() {
    let st = state(); let (f, s) = (exact::Act::default(), spin::Act::default()); let q = [0., 0., 1.16, 0.59]; let l = [0.3, -0.2, 0.5, 0.4]; let grav = || Grav::new(&st, [0.; 2], 0.);
    let run = |c: Option<[f64; 2]>| -> Heaps { let g = grav(); let by = |c: f64| { let mut f = g.funcs().clone(); f.w *= c; for x in [&mut f.scalar, &mut f.tensor] { x.end *= c; for r in &mut x.r { *r *= c; } } f }; let acts = c.map(|c| c.map(by)); let g = match acts { Some(a) => grav().vertices(a), None => g }; let mut o = Heaps::default(); Side::new(&g, 0.8, &q).at(&g, (&f, &s), &l, ONE, [true; 3], &mut Room::default(), &mut o); o };
    let whole = { let g = grav().probe(); let mut o = Heaps::default(); Side::new(&g, 0.8, &q).at(&g, (&f, &s), &l, ONE, [true; 3], &mut Room::default(), &mut o); o }; let shift = { let g = grav(); let mut f4 = g.funcs().clone(); f4.w += 0.1; let d = [0.3, -0.7]; f4.scalar.end += d[0] + d[1] / 6.; f4.tensor.end += d[1]; let f3 = g.funcs().clone(); let g = grav().vertices([f3, f4]); let mut o = Heaps::default(); Side::new(&g, 0.8, &q).at(&g, (&f, &s), &l, ONE, [true; 3], &mut Room::default(), &mut o); o }; let cubes = [1., -1.].map(|e| { let g = grav(); let mut f3 = g.funcs().clone(); f3.w += 0.1 * e; let d = [0.3 * e, -0.7 * e]; f3.scalar.end += d[0] + d[1] / 6.; f3.tensor.end += d[1]; let f4 = g.funcs().clone(); let g = grav().vertices([f3, f4]); let mut o = Heaps::default(); Side::new(&g, 0.8, &q).at(&g, (&f, &s), &l, ONE, [true; 3], &mut Room::default(), &mut o); o });
    let (a, same, no3, two, no4) = (run(None), run(Some([1., 1.])), run(Some([0., 1.])), run(Some([2., 1.])), run(Some([1., 0.]))); let mut top = 0f64;
    for i in 0..4 { for j in 0..6 { let at = |x: &Heaps, k: usize| x[k][i][j].flat(); for n in 0..Amp::N { let [a1, b1, c1, d1, e1] = [&a, &same, &no3, &two, &no4].map(|x| at(x, 1)[n]); top = top.max(a1.abs()); assert!((a1 - b1).abs() < 1e-9 && (c1 + e1 - a1).abs() < 1e-9 && (d1 - (c1 + 4. * e1)).abs() < 1e-9, "{i} {j} {n}"); assert!((at(&whole, 1)[n] - a1).abs() < 1e-9 && (at(&whole, 2)[n] - c1).abs() < 1e-9, "h^4 term"); let more = 0.1 * at(&whole, AT4)[n] + 0.3 * at(&whole, AT4 + 1)[n] - 0.7 * at(&whole, AT4 + 2)[n]; assert!((at(&shift, 1)[n] - a1 - more).abs() < 1e-9, "h^4 shifts"); for k in 0..2 { let (a, b) = (at(&cubes[0], k)[n], at(&cubes[1], k)[n]); let more = 0.1 * at(&whole, AT3[k])[n] + 0.3 * at(&whole, AT3[k] + 1)[n] - 0.7 * at(&whole, AT3[k] + 2)[n]; assert!((0.5 * (a - b) - more).abs() < 1e-9, "h^3 shifts, part {k}"); } assert!((at(&whole, 3)[n] - if dot(&l, &l) > 1. { at(&whole, 2)[n] } else { 0. }).abs() < 1e-12);  let [a0, c0, d0] = [&a, &no3, &two].map(|x| at(x, 0)[n]); assert!((d0 - c0 - 2. * (a0 - c0)).abs() < 1e-9, "one h on the line"); } } } assert!(top > 1.);
}
/// PAIRS pairs: for the skipped ones the response is zero to the difference error, or their contribution equals the contribution of the pair with the same wave and mode 1. The contribution - with the covariant vertex of the action itself with poles, all quantities of two h and one h.
#[test]
fn half() {
    let st = state(); let vs = Verts::new(); let (f, s) = (exact::Act::default(), spin::Act::default()); let (fz, sz) = (exact::Act { z: vec![(0.3, 0.7)] }, spin::Act { z: vec![(0.2, 0.9)], y: vec![(-0.4, 0.5)] });
    for q in [[0., 0., 0.7, 0.5], [0., 0., 1.3, -0.4], [0., 0., 0.2, 2.1]] { let (out, m) = (outer(), modes(&q)); let [g, h] = psicurv::direct::ray::gain(&vs, &st, (&f, &s), 0.8, &q, 1.); let one = psicurv::direct::ray::gain_one(&st, (&f, &s), 0.8, &q, 1.);
        let part = |a: usize, b: usize| -> ([f64; 11], f64) { let amp = psicurv::direct::ray::tree(&fz, &sz, &[(&out[a], [0., 0., 0., 0.8]), (&m[b], q)]).flat(); let rows: Vec<&[f64; Amp::N]> = g[6 * a + b].iter().chain(&h[6 * a + b]).chain(one[b].iter().filter(|_| a == 3)).collect(); let top = rows.iter().flat_map(|r| r.iter()).fold(0f64, |t, x| t.max(x.abs())); let mut o = [0.; 11]; for (o, r) in o.iter_mut().zip(rows) { *o = r.iter().zip(&amp).map(|(r, a)| r * a).sum(); } (o, top) };
        let most = (0..24).map(|n| part(n / 6, n % 6).1).fold(0., f64::max);
        for a in 0..4 { for b in 0..6 { let w = PAIRS.iter().find(|x| (x.0, x.1) == (a, b)).map_or(0., |x| x.2); let (x, top) = part(a, b); let top = top / most; if w == 2. { let y = part(a, 2).0; for (x, y) in x.iter().zip(&y) { assert!((x - y).abs() < 1e-5 * (1. + x.abs()), "{a}: {x} {y}"); } } if w == 0. && !(b == 2 && a != 1) { assert!(top < 1.5e-5, "{a} {b}: {top}"); } if w > 0. { assert!(top > 1.5e-5, "{a} {b}: {top}"); } } } }
}
/// Integral along the ray: at small momenta the correction to L grows quadratically, g(x) = x^2 g(1), so v = g(1) (1 - (e + eta) / (e + 2)). Division of phi and ψ by x is checked exactly: g(1/2) = g(1) / 4 on the same points. The sign of the integral - with a tolerance for the noise of 192 points: with the reversed sign it would give 1.27.
#[test]
fn along_ray() {
    let st = state(); let eta = st.own.as_ref().unwrap().eta; let (f, s) = (exact::Act::default(), spin::Act::default()); let q = [0., 0., 0.05, 0.04]; let run = |e: f64| { let mut g = Grav::new(&st, [0.; 2], 0.); g.e = [e; 3]; pairs(&g, (&f, &s), 0.06, &q, (64, 0..3), false, [true, true, false], false, 3) }; let g = Grav::new(&st, [0.; 2], 0.); let [half, full] = [0.5, 1.].map(|x| gap_at(&g, (&f, &s), 0.06, &q, x, (64, 0), false, [true, true, false], false, 3)); let (one, two) = (run(-eta), run(1.)); let need = 1. - (1. + eta) / 3.;
    for (name, at) in [("phi", 0..4), ("ψ", 4..12), ("Yukawa", 12..20)] { let (mut a, mut b) = (0., 0.); for i in 0..4 { for j in 0..6 { let sum = |o: &[Heaps]| -> Vec<f64> { at.clone().map(|n| o.iter().map(|o| o[0][i][j].flat()[n]).sum()).collect() }; for (x, y) in sum(&one).iter().zip(sum(&two)) { a += x * x; b += x * y; } } } let (mut c, mut d) = (0., 0.); for i in 0..4 { for j in 0..6 { for n in at.clone() { let y = full[0][i][j].flat()[n]; c += half[0][i][j].flat()[n] * y; d += y * y; } } } println!("{name}: {:.3}, need {need:.3}; g(1/2) / g(1) {:.4}", b / a, c / d); assert!((b / a - need).abs() < 0.22 && (c / d - 0.25).abs() < 0.01, "{name}"); }
}
/// Order of the parts in gain: h(-p) on the field line, then on the graviton line. The numbers were recorded when the order was checked: a swap would return to the answer a term growing as p^6.
#[test]
fn places() {
    let st = state(); let vs = Verts::new(); let (f, s) = (exact::Act::default(), spin::Act::default()); let g = psicurv::direct::ray::gain(&vs, &st, (&f, &s), 0.8, &[0., 0., 0.7, 0.5], 1.);
    let size = |g: &psicurv::direct::ray::Gain| -> [f64; 3] { std::array::from_fn(|k| g.iter().flat_map(|x| x[k]).map(|x| x * x).sum::<f64>().sqrt()) }; let got = [size(&g[0]), size(&g[1])]; println!("{got:?}");
    for (a, b) in got.iter().flatten().zip([59.738545, 64.280305, 35.640970, 185.963900, 131.403610, 148.069708]) { assert!((a / b - 1.).abs() < 1e-3, "{got:?}"); }
}
/// Which mode pairs are computed at a point: on average the weight of each is one, for the parts with the h^4 vertex too.
#[test]
fn thinned() { for n in [64, 128, 256, 1024] { for b in 0..6 { for four in [false, true] { let s: f64 = (0..n).map(|j| Weight::at(j, n).of(b, four)).sum(); assert!((s / n as f64 - 1.).abs() < 1e-12, "{n} {b} {four}: {s}"); } } } }
/// Noisy pairs alone - the same numbers as they have among all; the weights of quiet pairs and of the h^4 parts are factors.
#[test]
fn loud() {
    let st = state(); let g = Grav::new(&st, [0.; 2], 0.).probe(); let (f, s) = (exact::Act::default(), spin::Act::default()); let q = [0., 0., 1.16, 0.59]; let l = [0.3, -0.2, 0.5, 0.4]; let all: Vec<(usize, usize)> = PAIRS.iter().map(|x| (x.0, x.1)).collect(); let few: Vec<_> = all.iter().copied().filter(|x| Weight::loud(x.1)).collect(); assert_eq!(few.len(), 3);
    let run = |list: &Vec<(usize, usize)>, w: Weight| { let mut o = Heaps::default(); Side::of(&g, (outer(), [0., 0., 0., 0.8]), (modes(&q), q), list.clone()).at(&g, (&f, &s), &l, w, [true; 3], &mut Room::default(), &mut o); o }; let (a, b, c) = (run(&all, ONE), run(&few, Weight { w: 1., part: 2., rest: 0. }), run(&all, Weight { w: 1., part: 0., rest: 4. }));
    for k in 0..PARTS { for (i, j) in &all { let m = if !Weight::loud(*j) { [0., 4.] } else if k < 2 { [1., 1.] } else { [2., 0.] }; let [a, b, c] = [&a, &b, &c].map(|x| x[k][*i][*j].flat()); for n in 0..Amp::N { assert!((b[n] - m[0] * a[n]).abs() < 1e-9 * (1. + a[n].abs()) && (c[n] - m[1] * a[n]).abs() < 1e-9 * (1. + a[n].abs()), "{k} {i} {j} {n}"); } } }
}
/// Loop over points against the direct sum of field chains over the same points: both h on the field, together with subtraction of L(0, 0) and division by x. Catches the sign of phi.
#[test]
fn chains() {
    let st = state(); let g = Grav::new(&st, [0.; 2], 0.); let (f, s) = (exact::Act::default(), spin::Act::default()); let (p, q, x, n) = (0.8, [0., 0., 1.16, 0.59], 0.5, 64); let got = gap_at(&g, (&f, &s), p, &q, x, (n, 3), false, [true, false, false], false, 1); let (a, b) = (3, 5); let mut need = [0.; Amp::N];
    let cs = { let (p, q) = ([0., 0., 0., x * p], q.map(|q| x * q)); [[0.; 4], p, q, plus(&p, &q)] }; for (k, sg) in [(x, 1.), (x * LOW, -1.)] { let pp = [0., 0., 0., k * p]; let qq = q.map(|q| k * q); for j in 0..n { for (l, w) in spot(j, n, 3, false, &g.shell, &cs) { let line = g.prop(dot(&l, &l)); let neg = l.map(|x| -x); for (i, m) in inner::rest::waves(&l).iter().enumerate() { let v = psicurv::direct::ray::bare(&st, &[(m, neg), (m, l), (&outer()[a], pp), (&modes(&q)[b], qq)]).flat(); for (t, (o, v)) in need.iter_mut().zip(v).enumerate() { *o += sg * 0.25 * w / n as f64 * line[(i == 5) as usize] * v / if t < 12 { k } else { 1. }; } } } } }
    let got = got[0][a][b].flat(); let top = need.iter().fold(0f64, |t, x| t.max(x.abs())); println!("{:?}\n{:?}", &got[..4], &need[..4]); assert!(need[..4].iter().any(|x| x.abs() > 1e-3 * top)); for (x, y) in got.iter().zip(&need) { assert!((x - y).abs() < 1e-7 * top, "{x} {y}"); }
}
/// q nodes with reversed q_3 take reflected points: then for ψ at s = 0 the noise, which is divided by p, cancels in the sum of the two nodes.
#[test]
fn flipped() {
    let st = state(); let g = Grav::new(&st, [0.; 2], 0.); let (f, s) = (exact::Act::default(), spin::Act::default()); let p = 0.02; let run = |flip: bool| -> f64 { (0..2).map(|lot| { let mut o = 0.; for sg in [1., -1.] { let q = [0., 0., 0.9, sg * 0.5]; let h = gap_at(&g, (&f, &s), p, &q, 1., (64, lot), flip && sg < 0., [true; 3], false, 3); let one = psicurv::direct::ray::gain_one(&st, (&f, &s), p, &q, 1.); for (i, j, w) in PAIRS { if i == 3 { o += w * one[j][1].iter().zip(h[1][i][j].flat()).map(|(g, a)| g * a).sum::<f64>(); } } } o * o }).sum::<f64>().sqrt() };
    let (a, b) = (run(true), run(false)); println!("reflected {a:.3}, same {b:.3}"); assert!(a < 0.3 * b);
}
/// The loop with the subtracted term from the table is the same as with the subtraction at every point, on the same points: at a node and on the ray (x < 1). Noisy pairs alone - the same numbers, the rest are zero.
#[test]
fn tabled() {
    let st = state(); let (f, s) = (exact::Act::default(), spin::Act::default()); let g = Grav::new(&st, [0.; 2], 0.); let ls: [V4; 3] = [[0.3, -0.2, 0.5, 0.4], [0.1, 0.9, -0.3, 0.2], [3., -9., 4., 7.]]; let rs = ls.map(|l| dot(&l, &l).sqrt()); let table = zero::Zero::around(&g, (&f, &s), &rs); let g = [Grav::new(&st, [0.; 2], 0.), Grav { zero: Some(table), ..g }]; let spots = |j: usize| [(ls[j], 0.3), (ls[j].map(|x| -x), 0.3)]; let (p, q) = (0.8, [0., 0., 1.16, 0.59]);
    for x in [1., RAY[0].0] { let [a, b] = [0, 1].map(|i| gap_over(&g[i], (&f, &s), p, &q, x, 3, &spots, [true; 3], false, 3)); let c = gap_over(&g[1], (&f, &s), p, &q, x, 3, &spots, [true; 3], true, 3);
        for k in 0..2 { for r in [0..4, 4..12, 12..20, 20..52] { let (mut bad, mut top) = (0f64, 0f64); for (i, j, _) in PAIRS { let [a, b, c] = [&a, &b, &c].map(|x| x[k][i][j].flat()); for n in r.clone() { bad = bad.max((a[n] - b[n]).abs()); top = top.max(a[n].abs()); assert!((c[n] - if Weight::loud(j) { b[n] } else { 0. }).abs() < 1e-12 * (1. + b[n].abs())); } } println!("x {x:.2} part {k} {r:?}: {bad:.1e} of {top:.1e}"); assert!(bad < 1e-3 * top); } } }
}
/// Unit shifts w, C, D of the h^3 vertex here and in the outer loop kernel are the same functions: vertex with one external wave between all modes.
#[test]
fn same_shifts() {
    let st = state(); let g = Grav::new(&st, [0.; 2], 0.); let u = inner::own::units(&g.funcs().m, &[]); let (e, q) = (0.8, [0., 0., 0.5, 0.7]); let to = [0., 0., 0.5, 1.5]; let (mi, mo) = (modes(&q), modes(&to)); let pairs: Vec<[&M4; 2]> = (0..36).map(|n| [&mi[n / 6], &mo[n % 6]]).collect(); let v = psicurv::direct::Verts::new(); let mut r = Room::default();
    let states: Vec<Point> = std::iter::once([0.; 3]).chain((0..3).map(|k| std::array::from_fn(|i| (i == k) as u8 as f64))).map(|x| Point { lift: [x, [0.; 3]], ..st.clone() }).collect();
    for h in outer() { let need = psicurv::direct::three(&v, &states, psicurv::direct::Rate::Cut, &h, e, &q, &pairs); for (k, f) in u.iter().enumerate() { let back = inner::tower::Back::star(&g.tapes[0], f, (std::slice::from_ref(&h), &[0., 0., 0., e]), (&[], &q), &[]); back.apply(&mut r.w, &q, &mi, 0, &mut r.out); let mut top = 0f64; for n in 0..36 { let got: f64 = r.out[1][n / 6].iter().zip(&mo[n % 6]).map(|(a, b)| a * b).sum(); let need = need[n][1 + k].0 - need[n][0].0; top = top.max(need.abs()); assert!((got - need).abs() < 1e-9 * (1. + need.abs()), "{k} {n}: {got} {need}"); } assert!(top > 1e-3); } }
}
/// Response through pairs, with point weights and subtraction of L(0, 0): the two-h vertices at shifted functions h^3 and h^4 are exactly a polynomial of the response parts, the points are the same. The response at shifted vertices is the derivative of the same polynomial.
#[test]
fn answers_shifts() {
    let st = state(); let (f, s) = (exact::Act::default(), spin::Act::default()); let q = [0., 0., 1.16, 0.59]; let run = |g: &Grav| pairs(g, (&f, &s), 0.8, &q, (64, 0..1), false, [true; 3], false, 3).remove(0); let d = [[0.1, 0.3, -0.7], [-0.2, 0.4, 0.5]];
    let base = run(&Grav::new(&st, [0.; 2], 0.).probe()); let g = Grav::new(&st, [0.; 2], 0.).probe(); let acts = d.map(|d| { let mut f = g.funcs().clone(); f.w += d[0]; f.scalar.end += d[1] + d[2] / 6.; f.tensor.end += d[2]; f }); let moved = run(&g.vertices(acts)); let mut top = [0f64; 3];
    for a in 0..4 { for b in 0..6 { let at = |h: &Heaps, k: usize, n: usize| h[k][a][b].flat()[n]; for n in 0..Amp::N {
        let one = |k: usize| (0..3).map(|i| d[0][i] * at(&base, AT3[k] + i, n)).sum::<f64>(); let two = TWINS.iter().enumerate().map(|(m, (i, j))| d[0][*i] * d[0][*j] * at(&base, AT33 + m, n)).sum::<f64>(); let four = (0..3).map(|i| d[1][i] * at(&base, AT4 + i, n)).sum::<f64>(); let size = [one(0), two, four]; for i in 0..3 { top[i] = top[i].max(size[i].abs()); }
        let mut same = |x: f64, y: f64, s: &str| assert!((x - y).abs() < 1e-7 * (1. + x.abs()), "{s} {a} {b} {n}: {x} {y}"); same(at(&moved, 0, n), at(&base, 0, n) + one(0), "part 0"); same(at(&moved, 1, n), at(&base, 1, n) + one(1) + two + four, "part 1"); same(at(&moved, 2, n), at(&base, 2, n) + four, "h^4");
        for k in 0..3 { let slope = TWINS.iter().enumerate().map(|(m, (i, j))| at(&base, AT33 + m, n) * ((*i == k) as u8 as f64 * d[0][*j] + (*j == k) as u8 as f64 * d[0][*i])).sum::<f64>(); same(at(&moved, AT3[1] + k, n), at(&base, AT3[1] + k, n) + slope, "response at shifted"); same(at(&moved, AT33 + k, n), at(&base, AT33 + k, n), "second"); same(at(&moved, AT4 + k, n), at(&base, AT4 + k, n), "response h^4"); }
    } } }
    assert!(top.iter().all(|x| *x > 1e-3), "{top:?}");
}
