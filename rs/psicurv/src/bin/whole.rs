//! Matter loop in <hh> with one graviton line inside, cut over the field: v2, v1 and Z together (psicurv::direct::whole).
//! whole cut|full|zero file lines nr,na,nu,nb s_nodes z1,z2,... upper_q [z_file prefix] prints the parts; the rate is needed only for eta of the fields, zero is without them.
//! At least 8 nodes per angle segment (na) are needed: with 4 the added term jumps by 1e-3 at |p| = 1.2, where the grid changes. The s nodes are per segment, there are four segments, the upper z is not farther than 230.
//! With the file of external fluct nodes (first column) it writes the added term for fluct --extra: prefix_line.txt is without the constant at tr h^2 x field kinetic term (it is removed by the rewriting of the field), prefix_c_line.txt is with it. h is normalized to the vertex with phi at p = 0, as for eta_h: Scalar.
//! Between the z there is a spline, above the last one a constant; the part 'both legs on the graviton' grows as z^2, for it the ratio to (1 + z)^2 behaves this way.
use psicurv::{direct::{finite::{sizes, Net, MIX}, whole, Rate, Verts}, own::Own, point::Point, set};
/// Node weights of the natural cubic spline in ln(z + 0.5); outside the nodes, the value of the end one. A polynomial through the same nodes oscillates.
fn spline(n: &[f64], z: f64) -> Vec<f64> {
    let x: Vec<f64> = n.iter().map(|z| (z + 0.5).ln()).collect(); let m = n.len(); let t = (z + 0.5).ln().clamp(x[0], x[m - 1]); let i = (1..m - 1).take_while(|i| x[*i] <= t).count(); let h = |i: usize| x[i + 1] - x[i];
    (0..m).map(|k| { let f = |i: usize| (i == k) as u8 as f64; let (mut c, mut d) = (vec![0.; m], vec![0.; m]); for i in 1..m - 1 { let b = 2. * (h(i - 1) + h(i)) - h(i - 1) * c[i - 1]; c[i] = h(i) / b; d[i] = (6. * ((f(i + 1) - f(i)) / h(i) - (f(i) - f(i - 1)) / h(i - 1)) - h(i - 1) * d[i - 1]) / b; } for i in (1..m - 1).rev() { d[i] -= c[i] * d[i + 1]; }
        let (a, b) = ((x[i + 1] - t) / h(i), (t - x[i]) / h(i)); a * f(i) + b * f(i + 1) + ((a * a * a - a) * d[i] + (b * b * b - b) * d[i + 1]) * h(i) * h(i) / 6. }).collect()
}
fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect(); let rate = match v[0].as_str() { "cut" | "zero" => Rate::Cut, "full" => Rate::Full, x => panic!("rate cut, full or zero, not {x}") }; let text = set::text(&v[1]); let lines: Vec<&str> = text.lines().collect(); let ids: Vec<usize> = v[2].split(',').map(|i| i.parse().unwrap()).collect(); let (ps, d): (Vec<Point>, Vec<f64>) = ids.iter().map(|i| { let (o, a) = Own::cubed(lines[*i]); let (w, d) = (o.wt, o.cd(0.)[1][0]); (o.point(a, w), d) }).unzip();
    let n: Vec<usize> = v[3].split(',').map(|x| x.parse().unwrap()).collect(); let net = Net { nr: n[0], na: n[1], nu: n[2], nb: n[3] }; let vs = Verts::new(); let c = std::time::Instant::now(); let nt = 3; let eta = if v[0] == "zero" { vec![[0.; 3]; ps.len()] } else { sizes(&vs, &ps, rate, net, nt) }; let zs: Vec<f64> = v[5].split(',').map(|x| x.parse().unwrap()).collect(); let ls: Vec<f64> = zs.iter().map(|z| z.sqrt()).collect();
    let up: f64 = v[6].parse().unwrap(); let tree = whole::bare(&ps, &eta, &ls); let mut one: Vec<(f64, Vec<[[[f64; 3]; 2]; 2]>)> = vec![]; for l in std::iter::once(&0.).chain(&ls) { let u = whole::top(*l, up); if one.iter().all(|x| x.0 != u) { one.push((u, whole::vertex(&vs, &ps, u, net, nt))); } } let at = |n: usize, l: f64| -> [[[f64; 3]; 2]; 2] { let u = whole::top(l, up); one.iter().find(|x| x.0 == u).unwrap().1[n] }; let parts = whole::close(&vs, &ps, &eta, &ls, v[4].parse().unwrap(), up, net, nt); let of = |k: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| MIX[i] * k[i]) };
    for (n, o) in parts.iter().enumerate() { let [d1, b] = at(n, 0.); println!("D(0) {:.2}: eta {:+.4?}; at p = 0 (phi, ψ, vector): vertex with one h {:+.6?}, at tr h^2 {:+.6?}", d[n], eta[n], d1[1], b[1]);
        // [z][spin 2, scalar][with two legs on the graviton; the rest with the normalization of h, without tr h^2; contribution of tr h^2][field]
        let t: Vec<[[[f64; 3]; 3]; 2]> = o.iter().zip(&tree[n]).zip(&ls).map(|((o, m), l)| { let [d1, b] = at(n, *l); std::array::from_fn(|i| { let cons: [f64; 3] = std::array::from_fn(|k| b[1][k] * m[1][i][k]); [of(o[i][1]), of(std::array::from_fn(|k| o[i][0][k] + o[i][2][k] + o[i][3][k] - 2. * d1[1][0] * m[0][i][k] - cons[k])), of(cons)] }) }).collect();
        for ((z, t), m) in zs.iter().zip(&t).zip(&tree[n]) { for i in 0..2 { let s = t[i].map(|x| x.iter().sum::<f64>()); println!("  z {z} {}: matter loops {:+.6?}; legs on the graviton {:+.6?}, rest {:+.6?}, tr h^2 {:+.6?}; sums {:+.6?}, without tr h^2 {:+.6}, all {:+.6}", ["spin 2", "scalar"][i], of(m[0][i]), t[i][0], t[i][1], t[i][2], s, s[0] + s[1], s[0] + s[1] + s[2]); } }
        if v.len() > 8 { for (name, k) in [("", 0.), ("_c", 1.)] { let o: String = set::text(&v[7]).lines().map(|l| { let z = l.split_whitespace().next().unwrap(); let x: f64 = z.parse().unwrap(); let w = spline(&zs, x); let s = |i: usize| -> f64 { let f = |x: &[f64; 3]| x.iter().sum::<f64>(); t.iter().zip(&w).zip(&zs).map(|((t, w), z)| w * (f(&t[i][1]) + k * f(&t[i][2]) + f(&t[i][0]) * ((1. + x) / (1. + z)).powi(2))).sum() }; format!("{z} {} {}\n", s(0), s(1)) }).collect(); std::fs::write(format!("{}{name}_{}.txt", v[8], ids[n]), o).unwrap(); } } }
    println!("{:.0} s", c.elapsed().as_secs_f64());
}
#[cfg(test)]
mod tests { use super::*;
    /// The spline passes through the nodes, is exact on a straight line in ln(z + 0.5) and is close to a smooth curve of the same shape as the added term.
    #[test]
    fn smooth() { let n = [1e-4, 0.1, 0.4, 1., 2.2, 5., 12., 30., 100.]; let run = |f: &dyn Fn(f64) -> f64, z: f64| -> f64 { n.iter().zip(spline(&n, z)).map(|(n, w)| w * f(*n)).sum() };
        for z in [1e-4, 0.03, 0.4, 0.7, 3., 20., 100.] { let l = |z: f64| 2. - 3. * (z + 0.5).ln(); assert!((run(&l, z) - l(z)).abs() < 1e-12, "{z}"); let g = |z: f64| -0.003 + 0.02 * z / (1. + z * z); assert!((run(&g, z) - g(z)).abs() < 1e-3, "{z}: {} {}", run(&g, z), g(z)); } }
}
