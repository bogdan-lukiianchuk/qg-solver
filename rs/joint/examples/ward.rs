//! A constant graviton is removed by a change of coordinates: at p -> 0 the correction to the vertex with one h (along, across, phi) equals the correction to the field without h, and with corrected vertices in the loop too.
use joint::{woven::*, *}; use psicurv::direct::kernel::{Rule, FULL, ROUGH};
fn main() {
    let net = Net { n: 4, nr: 6, na: 8 }; let w = Parts { vertices: true, pair: true, one: One::Whole, ..NONE };
    let c = &cases_by(include_str!("../data/s80.txt").lines().nth(2).unwrap(), net, Net { n: 2, nr: 1, na: 1 }, 4)[0]; let kit = Kit::new(c.p.a, TOP, 4); let k = &kernels(std::slice::from_ref(c), net, 4)[0]; let light = Light::new(&kit, c, w);
    let t = solve_woven(&light, c, k, &FULL, 1, 1e-6, 4).shapes.unwrap();
    println!("what the sum of parts lacks at p -> 0: ψ at 0, along, across, phi, spin 2 | hh, spin 2: ψ, phi | scalar: ψ, phi");
    for (n, r) in [("without corrections", None), ("ROUGH", Some(ROUGH)), ("FULL", Some(FULL)), ("only Z, Y", Some(Rule { one: false, two: None, line: false, ends: false, field: true, ..FULL }))] {
        for top in [1., 2., 17., 40.] { let (a, b) = k.ward(r.as_ref().map(|r| (&t, r)), top); let u = k.shift(&c.p, top); println!("{n:14} {top:4} {} | {:+.4?}; addition {u:+.4?}", a.map(|x| format!("{x:+.4}")).join(" "), b); } }
}
