//! Search for solutions at 2 < eta_h < 4: there (2 - eta_h) < 0, and w can be greater than zero. Starts - the limit of matter alone and random points with w > 0 or < 0 and m of any sign; for each solution the signs of kappa are checked on a dense grid.
use crate::{fun::Basis, hh::den, solve::*};
/// Denominators kappa + R on the propagators (for the old regulator - kappa(P)): smallest and largest at P(z), z from 0 to 424 - that many are taken by loops at external p = 18 and loop momentum up to 2.6; for regulator shapes with a long tail up to 5.2, that is, up to 538.
pub fn range(m: &Model, x: &[f64]) -> [[f64; 2]; 2] {
    let f = m.fields(x); let mut o = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for z in (0..1500).map(|i| 0.004 * i as f64).chain((0..=400).map(|i| 6. * (if m.reg.far() { 538.3 } else { 424.4f64 } / 6.).powf(i as f64 / 400.))) { let k = den(&|z| f.kin(z), &m.reg, z); for (o, k) in o.iter_mut().zip(k) { o[0] = o[0].min(k); o[1] = o[1].max(k); } } o
}
/// Propagators without poles: kappa_T > 0, kappa_S has one sign.
pub fn clean(r: &[[f64; 2]; 2]) -> bool { r[0][0] > 0. && r[1][0] * r[1][1] > 0. }
/// Zero of the function A + K z^s from its values at za and zb, if it is to the right of zb; returns p.
fn zero(z: [f64; 2], v: [f64; 2], s: f64) -> Option<f64> { let k = (v[1] - v[0]) / (z[1].powf(s) - z[0].powf(s)); let q = z[1].powf(s) - v[1] / k; (q > z[1].powf(s)).then(|| q.powf(0.5 / s)) }
/// Momentum where kappa_S turns to zero beyond the edge of the nodes: at large z kappa = A + K z^((4 - eta) / 2), A and K - from p = 9 and 17. None - the sign does not change.
pub fn beyond(m: &Model, x: &[f64], eta: f64) -> Option<f64> { let f = m.fields(x); let z = [81f64, 289.]; zero(z, z.map(|z| f.kin(z)[1][0]), 0.5 * (4. - eta)) }
/// State with given m, w_T, w_S: linear growth is damped beyond z ~ b, as the tail kappa ~ z^((4 - eta) / 2) requires, on top of it - small c and d with the same falloff.
pub fn shape(b: &Basis, eta: f64, m: f64, w: [f64; 2], at: f64, c: f64, d: f64) -> X {
    let mut x = vec![m, w[0], w[1]]; let e = |z: f64| (1. + z).powf(-eta / 2.); x.extend(b.z.iter().map(|z| -w[1] / 3. / (z + at) + c * e(*z))); x.extend(b.z.iter().map(|z| -w[0] / (z + at) + d * e(*z))); x
}
/// Solution of the linear system of matter alone and walk to the full equations; None - the path did not arrive.
pub fn many(m: &Model, eta: f64, limit: f64) -> Option<X> {
    let n = 3 + 2 * m.q.n(); m.load.set(0.); let (v, j) = m.miss(&vec![0.; n], eta, true)?; let mut y = lin(j.into_iter().map(|r| r[..n].to_vec()).collect(), v.iter().map(|v| -v).collect()); y.push(0.);
    let f = |y: &[f64], j: bool| { m.load.set(0.); let (v0, _) = m.miss(&y[..n], eta, false)?; let t = y[n]; if !j { m.load.set(1.); let (v1, _) = m.miss(&y[..n], eta, false)?; return Some((v0.iter().zip(&v1).map(|(a, b)| (1. - t) * a + t * b).collect(), vec![])); } m.load.set(t); let (v, mut a) = m.miss(&y[..n], eta, true)?; let v1: Vec<f64> = if t.abs() > 0.1 { v0.iter().zip(&v).map(|(a, b)| a + (b - a) / t).collect() } else { m.load.set(1.); m.miss(&y[..n], eta, false)?.0 }; for (a, (x, y)) in a.iter_mut().zip(v0.iter().zip(&v1)) { a[n] = y - x; } Some((v, a)) };
    let mut unit = size(m.q.n()); unit.push(0.1); let t = std::time::Instant::now(); let (mut y, ok) = arc(&f, &y, &Way { dir: 1., goal: 1., unit: &unit, ds: 0.05, max: 3., steps: 200 }, &mut |_, _, _| t.elapsed().as_secs_f64() < limit); m.load.set(1.); y.pop(); ok.then_some(y)
}
/// One solution: state with eta_h last, where it came from.
pub struct Found { pub y: Vec<f64>, pub by: String }
/// Start counts: total, of which with a pole already at the start, did not converge, converged to a pole, outside 2 < eta_h < 4; paths from matter: arrived, did not arrive. A pole on the way is seen by Newton as a failure, that is also lost.
#[derive(Default, Debug)]
pub struct Tally { pub ways: [usize; 2], pub all: usize, pub dead: usize, pub lost: usize, pub pole: usize, pub out: usize }
/// Search at a given eta_h (Some) or at condition dim with a start eta_h from (2, 4). starts - random starts, limit - seconds for random starts. They are taken in the growth of solutions at the edges: m ~ 1 / (4 - eta), w ~ 1 / (eta - 2).
pub fn search(m: &Model, eta: Option<f64>, dim: Dim, starts: usize, limit: f64, seed: u64) -> (Vec<Found>, Tally) {
    let mut s = seed.max(1); let mut rnd = move || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 }; let mut got: Vec<Found> = vec![]; let mut n = Tally::default(); let unit = { let mut u = size(m.q.n()); u.push(0.1); u };
    let take = |x: X, e: f64, by: &str, got: &mut Vec<Found>, n: &mut Tally| { n.all += 1; if m.miss(&x, e, false).is_none() { n.dead += 1; return; } let mut y = x; y.push(e); let (y, r) = m.settle(&y, dim); if !(r < 1e-6) { n.lost += 1; return; } let e = y[y.len() - 1]; if !clean(&range(m, &y[..y.len() - 1])) { n.pole += 1; return; } if e <= 2. || e >= 4. { n.out += 1; return; } if got.iter().all(|g| g.y.iter().zip(&y).zip(&unit).any(|((a, b), u)| ((a - b) / u).abs() > 1e-3)) { got.push(Found { y, by: by.into() }); } };
    for e in match eta { Some(e) => vec![e], None => vec![2.2, 2.5, 3.5, 3.8] } { match many(m, e, 20.) { Some(x) => { n.ways[0] += 1; take(x, e, "matter", &mut got, &mut n); } None => n.ways[1] += 1 } }
    let t = std::time::Instant::now(); // paths from matter go beyond limit
    let mut k = 0; let mut tried = 0; while k < starts && t.elapsed().as_secs_f64() < limit { tried += 1; if tried > 200 * starts { break; } let e = eta.unwrap_or(2.05 + 1.9 * rnd()); let sg = |x: f64, p: f64| if x < p { -1. } else { 1. }; let mu = sg(rnd(), 0.2) * 0.12 / (4. - e) * (0.2 + 2. * rnd()); let w0 = sg(rnd(), 0.15) * 0.06 / (e - 2.) * (0.2 + 6.5 * rnd()); let ws = w0 * (0.4 + 1.2 * rnd()); let x = shape(&m.q.b, e, mu, [w0, ws], 0.5 * (4. * rnd()).exp(), 0.2 * (rnd() - 0.5), 0.2 * (rnd() - 0.5)); if !clean(&range(m, &x)) { continue; } k += 1; take(x, e, "random", &mut got, &mut n); }
    (got, n)
}
#[cfg(test)]
mod tests { use super::*; use crate::{fun::Point, hh::Grid};
    fn point() -> Point { let d = "../quartic/data"; Point::read(&format!("{d}/V1_1.st"), &format!("{d}/nodes58.txt"), 1.) }
    /// Limit of matter alone against direct substitution: m and w from linear equations; signs; the full solution at eta_h = 3.8 with zero residual and from another start - the same.
    #[test]
    fn matter_branch() {
        let q = Geom::new(12, Grid { nr: 6, na: 4 }, 0.1, 2, ""); let m = Model::new(&q, point(), Vert { own: 1., ws: 0. }); let e = 3.8; let l: Vec<[f64; 2]> = m.mat.iter().map(|m| m[0]).collect(); let o = m.orders(&l);
        m.load.set(0.); let n = 3 + 2 * q.n(); let (v, j) = m.miss(&vec![0.; n], e, true).unwrap(); let x = lin(j.into_iter().map(|r| r[..n].to_vec()).collect(), v.iter().map(|v| -v).collect()); m.load.set(1.);
        assert!((x[0] - 0.5 * (o[0].0[0] + o[1].0[0]) / (4. - e)).abs() < 1e-9 && (x[1] - o[0].0[1] / (2. - e)).abs() < 1e-9 && x[1] > 0.);
        let y = many(&m, e, 60.).unwrap(); assert!(norm(&m.miss(&y, e, false).unwrap().0) < 1e-7 && clean(&range(&m, &y)));
        let mut s = shape(&q.b, e, 0.45, [0.04, 0.03], 5., 0., 0.); s.push(e); let (s, r) = m.settle(&s, Dim::Fixed); assert!(r < 1e-6 && s.iter().zip(&y).all(|(a, b)| (a - b).abs() < 1e-5), "{r}");
        let mut p = y.clone(); p[0] = -0.45; assert!(!clean(&range(&m, &p)));
    }
    /// 0.3 - 0.1 z^0.1 turns to zero at z = 3^10, while 0.3 + 0.1 z^0.1 nowhere.
    #[test]
    fn tail_zero() { let z = [81f64, 289.]; let p = zero(z, z.map(|z| 0.3 - 0.1 * z.powf(0.1)), 0.1).unwrap(); assert!((p / 243. - 1.).abs() < 1e-9, "{p}"); assert!(zero(z, z.map(|z| 0.3 + 0.1 * z.powf(0.1)), 0.1).is_none()); }
}
