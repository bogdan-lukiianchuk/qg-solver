use super::*; use crate::{hh::*, solve::*};
#[test]
fn model() { let q = Geom::new(8, Grid { nr: 2, na: 2 }, 0.1, 2, ""); let f = |v: f64| loops::func::Fun::engine(&[0., 1., 3.], &[v, v, v], 2., 8.); let p = |s: f64, vol: f64| Point { id: 0, a: 2., mix: higgs::reg::GAUSS, own: [0.; 4], s, vol, w: 0.03, c: f(0.1), d: f(0.05), eta: Default::default(), top: 9. }; let v = Vert { own: 1., ws: 0. }; let n = q.n(); let mut x = vec![0.05, 0.02, 0.05]; x.extend(q.b.z.iter().map(|z| 0.1 + 0.1 / (1. + z))); x.extend(q.b.z.iter().map(|z| 0.03 + 0.02 / (1. + z))); let mut y = x.clone(); y.push(0.3);
    let m0 = Model::new(&q, p(0., 0.), v); for (s, vol) in [(0.3, 1.), (1., 1.), (1., 0.), (-0.001, 1.)] { let m = m0.other(s, vol); let k = Model::new(&q, p(s, vol), v); assert_eq!(m.miss(&x, 0.3, false).unwrap().0, k.miss(&x, 0.3, false).unwrap().0);
        // condition: against avatar built directly at this s
        let av = crate::avatar::Avatar::to(&q.b, s, 10, 10, false, 2); let e = m.rates(&x, 0.3, 6).eta; let fl = m.fields(&x); let mut c = x[1..2].to_vec(); c.extend(&x[3..]); c.push(vol * x[0]); let w = crate::avatar::Avatar::eta(&av.run(&c, &|z| fl.kin(z), 2., 0.3, e.phi, e.a)); let g = m.need(&x, 0.3); println!("s {s} vol {vol}: condition {g:?} {w:?}"); assert!((0..2).all(|i| (g[i] - w[i]).abs() < 1e-10));
        // matter against direct calculation
        for (i, z) in q.rows.z.iter().enumerate() { for f in 0..3 { let d = crate::matter::pair_at(2., s, *z, f, (14, 64)); for k in 0..2 { assert!((m.mat[i][1 + f][k] - crate::matter::MIX[f] * d[1][k]).abs() < 1e-11 * (1. + d[1][k].abs())); } } }
        // Jacobian of the whole system against differences (and the response of eta after changing s)
        if vol == 0. || s < 0. { continue; } let (_, a) = m.whole(&y, Dim::Scalar, true).unwrap(); let mut worst = 0f64; for j in 0..y.len() { let h = 1e-5; let at = |t: f64| { let mut y = y.clone(); y[j] += t; m.whole(&y, Dim::Scalar, false).unwrap().0 }; let (u, w) = (at(h), at(-h)); for i in 0..u.len() { let d = (u[i] - w[i]) / (2. * h); worst = worst.max((a[i][j] - d).abs() / (1. + d.abs())); } } println!("  Jacobian {worst:.1e}, n {n}"); assert!(worst < 1e-4); }
}
