//! Vertex with one h(p) on a flat background in the same scheme as the hh vertices: the momentum of one field end s -> 0, at the other p, for phi in the Yukawa - zero. Needed in the exchange at zero external momentum; there h is the scalar mode.
//! Tree: phi -(s h p); ψ -½ gamma h s - ¼ gamma h p; it is absent in the Yukawa.
use super::*;
/// Relative corrections (in the Yukawa - the vertex itself at y = 1): Yukawa; ψ at s = 0; ψ in order s along p and across; phi.
pub const PARTS: usize = 5;
/// Scalar mode: h_33 at p along axis 3, h_00 = -h_33 / 3.
const H: f64 = 0.866_025_403_784_438_6;
/// Vertex with given legs: ψ - slash(half k) + base, phi - k' e k.
#[derive(Clone, Copy)]
struct Tip { half: M4, base: Two, e: M4 }
impl Tip {
    fn new(l: &[Leg]) -> Tip { let all = (1usize << l.len()) - 1; let p = Powers::new(l); Tip { half: p.at(all, -0.5), base: vertex_by(&p, l, &[0.; 4]), e: p.at(all, -1.) } }
    fn dirac(&self, k: &V4) -> Two { let a = slash(&on(&self.half, k)); std::array::from_fn(|b| std::array::from_fn(|n| a[b][n] + self.base[b][n])) }
}
/// Ends without an external leg: modes at q - p, q, q + p, incoming. For outgoing ones the sign of the momentum is different, that is base.
fn plain_ends(lp: &Loop) -> [[Tip; 6]; 3] { std::array::from_fn(|n| { let q = add(&lp.q, (n as f64 - 1.) * lp.l); std::array::from_fn(|a| Tip::new(&[(&lp.m[n][a], q)])) }) }
struct Case { ns: Vec<i32>, mats: Vec<Mat>, xj: [Tip; 6], xi: [Tip; 6], ins: Vec<Tip>, /** tadpoles contracted with the line, by end types [state][out, in - scalar][projection]: p : sum of products of legs over permutations */ tail: Option<Vec<[[D; 2]; 4]>>, /** graviton n at the input and at the output */ start: i32, from: i32 }
/// Leg places: 0 - vertex at the input, 1 - field line, 2 - vertex at the output, 3 and 4 - graviton, when the momentum q at its end is at the input or at the output. The top of |q| is common, and one such arrangement keeps a surface term: at p -> 0, ψ at s = 0 and in order s would differ. So the half-sum is taken.
/// e - direction of the leg: momentum e p.
fn case(lp: &Loop, bare: &[[Tip; 6]; 3], proj: &[M4], leg: usize, e: i32) -> Case {
    let ext = |on: bool| -> Vec<Leg> { if on { vec![(&lp.ext, [0., 0., 0., e as f64 * lp.l])] } else { vec![] } }; let (start, from) = (e * (leg == 4) as i32, -e * (leg == 3) as i32); let q_in = add(&lp.q, start as f64 * lp.l); let back = add(&lp.q, from as f64 * lp.l).map(|x| -x);
    let mats: Vec<Mat> = (0..lp.ps.len()).map(|s| match leg { 3 => lp.line(s, -e, &[e]), 4 => { let m = lp.line(s, e, &[-e]); std::array::from_fn(|a| std::array::from_fn(|b| m[b][a])) } _ => lp.line(s, 0, &[]) }).collect(); let ends = |on: bool, n: i32, q: V4| -> [Tip; 6] { let n = (n + 1) as usize; std::array::from_fn(|a| { if on { return Tip::new(&[(&lp.ext, [0., 0., 0., e as f64 * lp.l]), (&lp.m[n][a], q)]); } let mut t = bare[n][a]; if q != add(&lp.q, (n as f64 - 1.) * lp.l) { t.base = t.base.map(|b| b.map(|x| -x)); } t }) }; let n0 = e * (leg == 0 || leg == 4) as i32;
    // p : (sum of products of legs over permutations) with symmetric legs and p: 2 tr p B A for two legs, 2 tr [(p X + X p) B A + p B X A] for three; X - external
    let tail = (leg == 0 || leg > 2).then(|| { let mut o = vec![[[D(0., 0.); 2]; 4]; mats.len()]; let (out, inn) = (&lp.m[(from + 1) as usize], &lp.m[(start + 1) as usize]); let dual = |x: &M4, y: &M4| -> f64 { (0..16).map(|i| x[i] * y[i]).sum() }; let turned: Vec<M4> = if leg == 0 { proj.iter().map(|p| { let (x, y) = (mm(p, &lp.ext), mm(&lp.ext, p)); std::array::from_fn(|i| x[i] + y[i]) }).collect() } else { vec![] };
        for b in 0..6 { if (0..6).all(|a| mats.iter().all(|m| m[a][b].0 == 0.)) { continue; } let left: [M4; 2] = std::array::from_fn(|i| proj.get(i).map_or([0.; 16], |p| { let x = mm(p, &inn[b]); if leg > 2 { return x; } let (x, y) = (mm(&x, &lp.ext), mm(&turned[i], &inn[b])); std::array::from_fn(|k| x[k] + y[k]) }));
            for a in 0..6 { if mats.iter().all(|m| m[a][b].0 == 0.) { continue; } let x = left.each_ref().map(|l| dual(l, &out[a])); for (o, m) in o.iter_mut().zip(&mats) { let o = &mut o[2 * (a == 5) as usize + (b == 5) as usize]; for i in 0..2 { o[i] = o[i] + m[a][b].k(x[i]); } } } } o });
    Case { ns: if leg == 1 { vec![0, e] } else { vec![n0] }, xj: ends(leg == 0, start, q_in), xi: ends(leg == 2, from, back), ins: if leg == 1 { vec![Tip::new(&ext(true))] } else { vec![] }, mats, tail, start, from }
}
const AXES: [V4; 4] = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]];
impl Loop<'_> {
    /// Corrections to the vertex from one direction of q, average over two leg directions: there is no parity in q with one h, and reflection of the p axis changes the sign of p and q_3 together, so points with q_3 < 0 are not needed. [set][PARTS] with rates; sets (state index, eta_ψ, eta_phi) - as in Loop::sum_for.
    pub(super) fn single(&self, sets: &[(usize, f64, f64)]) -> Vec<[D; PARTS]> {
        let mut out = vec![[D(0., 0.); PARTS]; sets.len()]; let split = if self.worn.is_some() { Split::Ends } else { Split::No };
        self.single_emit(sets, split, 0..5, &mut |key, x| for ((o, x), set) in out.iter_mut().zip(x).zip(sets) { let w = self.worn.as_ref().map_or([1.; 2], |w| [0, 1].map(|k| w[set.0].key(&key, 1, k))); for k in 0..PARTS { o[k] = o[k] + x[k].k(w[k / 4]); } }); out
    }
    /// The same by parts (Key). For an external spin 2 mode (waves WAVES) only the order s of ψ is nonzero; it sits in the "along" slot and is taken relative to the tree -½ gamma h s.
    pub(super) fn single_emit(&self, sets: &[(usize, f64, f64)], split: Split, places: std::ops::Range<usize>, f_: &mut dyn FnMut(Key, &[[D; PARTS]])) {
        let lines = self.lines(sets); let ns_ = self.ps.len(); let zero = D(0., 0.); let mut out = vec![[zero; PARTS]; sets.len()]; let fine = split == Split::Fine; let scalar = self.ext[15].abs() > 0.8;
        // order s projections: field momentum s along the axis, vertex vector - along P s
        let proj: Vec<M4> = if scalar { vec![std::array::from_fn(|i| (i == 15) as u8 as f64), std::array::from_fn(|i| if i % 5 == 0 && i < 15 { 1. / 3. } else { 0. })] } else { vec![self.ext] };
        let bare_ends = plain_ends(self);
        for (leg, e) in (2 * places.start..2 * places.end).map(|n| (n / 2, [1, -1][n % 2])) { let l = e as f64 * self.l; let c = case(self, &bare_ends, &proj, leg, e); let sign = if leg == 1 { -1. } else { 1. }; let share = if leg > 2 { 0.25 } else { 0.5 }; let ks: Vec<V4> = c.ns.iter().map(|n| add(&self.q, *n as f64 * self.l)).collect(); let zs: Vec<f64> = ks.iter().map(|k| dot(k, k).max(1e-12)).collect(); let last = ks.len() - 1; let nk = ks.len();
            let tree = if scalar { [-0.25 * H * l, -0.5 * H, H / 6., -H * l] } else { [f64::INFINITY, -0.5, f64::INFINITY, f64::INFINITY] }; let group = |a: usize, b: usize| if split == Split::No { 0 } else { 2 * (a == 5) as usize + (b == 5) as usize };
            let key = |g: usize, form: Form| Key { i: (c.from as i8, end_of((leg == 2) as usize + (leg > 2 && form == Form::Pair) as usize, g > 1)), j: (c.start as i8, end_of((leg == 0) as usize + (leg > 2 && form == Form::Pair) as usize, g % 2 == 1)), field: [if leg == 2 { -e } else { c.ns[last] } as i8, c.ns[0] as i8, c.ns[last] as i8], line: (leg == 1) as u8, grav: (leg > 2) as u8, form };
            // ψ line between vertices: itself, without one k-slash (Yukawa) and its derivative in s along the axes
            let ins: Vec<Two> = c.ins.iter().zip(&ks).map(|(i, k)| i.dirac(k)).collect(); let sl: Vec<Two> = ks.iter().map(slash).collect(); let mid = if last == 0 { sl[0] } else { odd3(&sl[1], &ins[0], &sl[0]) };
            let mass: Vec<Two> = (0..nk).map(|n| { let k = zs[n]; if nk == 1 { [[k, 0., 0., 0.]; 2] } else if n == 0 { odd(&sl[1], &ins[0]).map(|q| q.map(|x| x * k)) } else { odd(&ins[0], &sl[0]).map(|q| q.map(|x| x * k)) } }).collect(); let cut = (fine && nk == 2).then(|| odd(&sl[1], &sl[0]));
            let bend: [Two; 4] = std::array::from_fn(|ax| { let u = slash(&AXES[ax]); if nk == 1 { return u; } let d = slash(&on(&c.ins[0].half, &AXES[ax])); let t = [odd3(&u, &ins[0], &sl[0]), odd3(&sl[1], &d, &sl[0]), odd3(&sl[1], &ins[0], &u)]; std::array::from_fn(|b| std::array::from_fn(|i| t.iter().map(|t| t[b][i]).sum())) });
            let flow = if nk == 2 { dot(&ks[1], &on(&c.ins[0].e, &ks[0])) } else { 1. };
            let mut acc = vec![[[[zero; 3]; 6]; 4]; ns_]; // [Yukawa; ψ at 0; along; across; phi; LineMass][propagation factors: common, G' of each link]
            // order s of the vertex at the input (there the field has s -> 0) separately: [Along, Across, Shear][out spin][projection]; Yukawa with one h at the ends [out, in][spin of the other]
            // constants at p = 0 (firm): at the output the field is slow too; the order s of its vertex by symmetry equals the order s at the input, so the latter is taken twice and its own one drops out
            let free = fine && leg != 0; let firm = fine && places.start == 3; let mut slow = vec![[[[zero; 2]; 2]; 3]; ns_]; let mut bare = vec![[[zero; 2]; 2]; ns_]; let mut both = vec![[[zero; 2]; 2]; ns_]; let end = if leg == 0 { 1 } else { 0 };
            // vertex at the input with the ψ line: vectors onto which the vertex at the output is contracted (inner): Yukawa by links; ψ at s = 0; order s by projections and its slopes by links; LineMass; order s of the input vertex separately [Along, Across, Shear]. f - the chain itself
            struct Right { y: [Two; 2], nought: Two, first: [Two; 2], slope: [[Two; 2]; 2], cut: Two, slow: [[Two; 2]; 3], f: Two, phi: f64, bare: f64 }
            let np = proj.len(); let middle = facing(&mid); let axes: [[V4; 4]; 2] = std::array::from_fn(|i| std::array::from_fn(|ax| proj.get(i).map_or([0.; 4], |p| on(p, &AXES[ax]))));
            // order s of the vertex slash(half s) at the input: sum over axes s, projection p
            let sew = |p: &M4, half: &M4, c: f64| -> Two { let w = weave(&mm(p, half)); [qm(&w[0], &conj(&mid[1])), qm(&w[1], &conj(&mid[0]))].map(|q| q.map(|x| 0.5 * c * x)) };
            let right: [Option<Right>; 6] = std::array::from_fn(|b| { if (0..6).all(|a| c.mats.iter().all(|m| m[a][b].0 == 0.)) { return None; } let x = &c.xj[b]; let v = &x.base; let f = odd(&mid, v); let even = |m: &Two| facing(&turn2(m, v)); let mut r = Right { y: std::array::from_fn(|n| mass.get(n).map_or(NIL, even)), nought: against(&f, &AXES[3]), first: [NIL; 2], slope: [[NIL; 2]; 2], cut: cut.as_ref().map_or(NIL, |c| even(c).map(|q| q.map(|x| -x))), slow: [[NIL; 2]; 3], f, phi: (0..4).map(|i| ks[0][i] * x.e[4 * i + 3]).sum(), bare: -inner(v, &middle) };
                let d: [Two; 4] = std::array::from_fn(|ax| odd(&bend[ax], v));
                for (i, p) in proj.iter().enumerate() { for ax in 0..4 { let w = &axes[i][ax]; if *w != [0.; 4] { more(&mut r.first[i], &against(&d[ax], w), 1.); } } for (n, k) in ks.iter().enumerate() { r.slope[n][i] = against(&f, &on(p, k).map(|x| 2. * x)); }
                    if !free { more(&mut r.first[i], &sew(p, &x.half, 1.), 1.); continue; } let c_ = if firm { 2. } else { 1. }; if b < 5 { r.slow[2][i] = sew(p, &x.half, c_); continue; }
                    let q = add(&self.q, c.start as f64 * self.l); let z = dot(&q, &q).max(1e-300); let l: M4 = std::array::from_fn(|i| -0.5 * H * q[i / 4] * q[i % 4] / z); r.slow[0][i] = sew(p, &l, c_); r.slow[1][i] = sew(p, &std::array::from_fn(|i| x.half[i] - l[i]), c_); }
                Some(r) });
            for a in 0..6 { let xi = &c.xi[a]; let vi = xi.dirac(&ks[last]); let out_phi = (0..4).map(|j| xi.e[12 + j] * ks[last][j]).sum::<f64>() * l * flow; let out_bare = -inner(&vi, &middle);
                // order s of the vertex at the output
                let own: [Two; 2] = std::array::from_fn(|i| if firm || i >= np { NIL } else { weave(&mm(&xi.half, &proj[i])).map(|q| q.map(|x| 0.5 * x)) });
                for b in 0..6 { let Some(r) = &right[b] else { continue }; if c.mats.iter().all(|m| m[a][b].0 == 0.) { continue; } let g = group(a, b);
                    let y: [f64; 2] = std::array::from_fn(|n| inner(&vi, &r.y[n])); let nought = inner(&vi, &r.nought); let first: [f64; 2] = std::array::from_fn(|i| inner(&vi, &r.first[i]) + inner(&own[i], &r.f)); let slope: [[f64; 2]; 2] = std::array::from_fn(|n| std::array::from_fn(|i| if n < nk { inner(&vi, &r.slope[n][i]) } else { 0. })); let skip = if cut.is_some() { inner(&vi, &r.cut) } else { 0. };
                    for (o, m) in acc.iter_mut().zip(&c.mats) { let (o, m) = (&mut o[g], m[a][b]); for n in 0..nk { o[0][n] = o[0][n] + m.k(y[n]); } o[1][0] = o[1][0] + m.k(nought); for i in 0..np { o[2 + i][0] = o[2 + i][0] + m.k(first[i]); for n in 0..nk { o[2 + i][1 + n] = o[2 + i][1 + n] + m.k(slope[n][i]); } } o[4][0] = o[4][0] + m.k(out_phi * r.phi); o[5][0] = o[5][0] + m.k(skip); }
                    if free { for form in if b < 5 { 2..3 } else { 0..2 } { for i in 0..np { let v = inner(&vi, &r.slow[form][i]); for (o, m) in slow.iter_mut().zip(&c.mats) { let o = &mut o[form][(a == 5) as usize][i]; *o = *o + m[a][b].k(v); } } } }
                    if fine && scalar && (leg == 0 || leg == 2) { let (own, other, n) = if end == 0 { (a, b, c.from) } else { (b, a, c.start) }; let v = trace(&mm(&self.ext, &self.m[(n + 1) as usize][own])) * if end == 0 { r.bare } else { out_bare }; for (o, m) in both.iter_mut().zip(&c.mats) { let o = &mut o[(own == 5) as usize][(other == 5) as usize]; *o = *o + m[a][b].k(v); } }
                    if fine && scalar { for e in 0..2 { if [a, b][e] != 5 || [2, 0][e] == leg { continue; } let v = [r.bare, out_bare][e]; for (o, m) in bare.iter_mut().zip(&c.mats) { let o = &mut o[e][([b, a][e] == 5) as usize]; *o = *o + m[a][b].k(v); } } } } }
            let runs: Vec<Runs> = lines.iter().map(|l| Runs::new(l, &c.ns, &zs, share, fine)).collect(); let live = |o: &[[D; PARTS]]| o.iter().any(|o| o.iter().any(|x| x.0 != 0. || x.1 != 0.));
            for g in 0..if split == Split::No { 1 } else { 4 } {
                for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { let a = &acc[set.0][g]; let s = |i: usize| a[2 + i][0] * r.all + folded(&a[2 + i][1..1 + nk], &r.slope); *o = [folded(&a[0][..nk], &r.mass).k(sign), (a[1][0] * r.all).k(-sign / tree[0]), s(0).k(-sign / tree[1]), s(1).k(-sign / tree[2]), (a[4][0] * r.phi).k(-sign / tree[3])]; }
                if live(&out) { f_(key(g, Form::Whole), &out); } if !fine { continue; }
                if cut.is_some() { for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { *o = [zero; PARTS]; o[0] = (acc[set.0][g][5][0] * r.all).k(sign); } if live(&out) { f_(key(g, Form::LineMass), &out); } }
                for n in 0..nk { let at = c.ns[n] as i8;
                    for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { let (a, l, r) = (&acc[set.0][g], &slow[set.0], &r.worn[n]); let own = |i: usize| if g % 2 == 1 { l[0][g / 2][i] + l[1][g / 2][i] } else { l[2][g / 2][i] }; let s = |i: usize| (a[2 + i][0] + own(i)) * r.all + folded(&a[2 + i][1..1 + nk], &r.slope);
                        *o = [folded(&a[0][..nk], &r.mass).k(sign), (a[1][0] * r.all).k(-sign / tree[0]), s(0).k(-sign / tree[1]), s(1).k(-sign / tree[2]), (a[4][0] * r.phi).k(-sign / tree[3])]; } if live(&out) { f_(key(g, Form::Zeta(at)), &out); }
                    for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { let k = |i: usize| (acc[set.0][g][2 + i][1 + n] * r.worn[n].bend).k(-sign / tree[1 + i]); *o = [zero, zero, k(0), k(1), zero]; } if live(&out) { f_(key(g, Form::Bend(at)), &out); }
                    for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { *o = [zero; PARTS]; o[0] = (acc[set.0][g][0][n] * r.mass[n]).k(sign); } if live(&out) { f_(key(g, Form::Yuk(at)), &out); } } }
            if fine { for other in 0..2 { let base = key(2 * other, Form::Whole);
                for (form, x) in [End::Along, End::Across, End::Shear].into_iter().enumerate() { for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { let l = &slow[set.0][form][other]; let all = r.all; *o = [zero, zero, (l[0] * all).k(-sign / tree[1]), (l[1] * all).k(-sign / tree[2]), zero]; } if live(&out) { f_(Key { j: (base.j.0, x), ..base }, &out); } }
                for e in 0..2 { for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { *o = [zero; PARTS]; o[0] = (bare[set.0][e][other] * r.all).k(sign); } if live(&out) { let base = key(if e == 0 { other } else { 2 * other }, Form::Whole); f_(if e == 0 { Key { i: (base.i.0, End::Mass), ..base } } else { Key { j: (base.j.0, End::Mass), ..base } }, &out); } }
                if leg == 0 || leg == 2 { for (spin, x) in [End::MassT, End::MassS].into_iter().enumerate() { for ((o, set), r) in out.iter_mut().zip(sets).zip(&runs) { *o = [zero; PARTS]; o[0] = (both[set.0][spin][other] * r.all).k(sign); } if live(&out) { let base = key(if end == 0 { other } else { 2 * other }, Form::Whole); f_(if end == 0 { Key { i: (base.i.0, x), ..base } } else { Key { j: (base.j.0, x), ..base } }, &out); } } } } }
            if let Some(t) = &c.tail { for g in 0..4 { for (o, set) in out.iter_mut().zip(sets) { let n = if leg == 0 { 3 } else { 2 }; let [half, whole] = [-0.5, -1.].map(|c| share * Powers::factor(n, c)); let t = t[set.0][g]; /* projection 0 for the scalar - component 33; sum of leg momenta - p */ *o = [zero, t[0].k(0.5 * l * half / tree[0]), t[0].k(half / tree[1]), t[1].k(half / tree[2]), t[0].k(l * whole / tree[3])]; }
                if live(&out) { f_(key(g, if leg == 0 { Form::Tail } else { Form::Pair }), &out); } }
                if fine && scalar && leg > 2 { let mut sum = vec![[zero; 4]; ns_]; for a in 0..6 { for b in 0..6 { let tr = 0.5 * trace(&mm(&self.m[(c.start + 1) as usize][b], &self.m[(c.from + 1) as usize][a])); for (o, m) in sum.iter_mut().zip(&c.mats) { let o = &mut o[2 * (a == 5) as usize + (b == 5) as usize]; *o = *o + m[a][b].k(tr * share); } } } for g in 0..4 { for (o, set) in out.iter_mut().zip(sets) { *o = [zero; PARTS]; o[0] = sum[set.0][g]; } if live(&out) { f_(key(g, Form::PairMass), &out); } } } } }
    }
}
/// Odd * even and odd * odd * odd; even * odd (blocks in the order top, bottom).
fn odd3(a: &Two, b: &Two, c: &Two) -> Two { turn(a, &odd(b, c)) }
fn turn2(e: &Two, o: &Two) -> Two { [qm(&e[0], &o[0]), qm(&e[1], &o[1])] }
fn total<const N: usize>(ns: usize, pts: &[(V4, f64)], threads: usize, f: &(dyn Fn(&V4) -> Vec<[D; N]> + Sync)) -> Vec<[D; N]> { let part = loops::quick::spread(pts.len().div_ceil(8), threads, |i| { let mut o = vec![[D(0., 0.); N]; ns]; for (q, w) in pts.iter().skip(8 * i).take(8) { for (o, x) in o.iter_mut().zip(f(q)) { for k in 0..N { o[k] = o[k] + x[k].k(*w); } } } o }); part.into_iter().reduce(|mut a, b| { for (a, b) in a.iter_mut().zip(b) { for k in 0..N { a[k] = a[k] + b[k]; } } a }).unwrap() }
pub(super) fn vertex_over(v: &Verts, ps: &[Point], ep: &[f64], rate: Rate, l: f64, pts: &[(V4, f64)], threads: usize, dress: Option<&Dress>) -> Vec<[D; PARTS]> { let (us, ue, sets) = twins(ps, ep); if let Some(d) = dress { assert!(d.states() == us.len(), "Dress: one per gravity state"); } total(ps.len(), pts, threads, &|q| Loop::by(v, &us, &ue, rate, &[three_held(v, &us, rate, l, q), three_held(v, &us, rate, -l, q), vec![]], 5, l, q).dress(dress).single(&sets)) }
/// Corrections to the vertex with h(p) at |p| = l: [state][Yukawa; ψ at s = 0; ψ along p; across; phi], the loop itself and its rate; ep - eta_phi, up - top of |q|.
pub fn vertex_at(v: &Verts, ps: &[Point], ep: &[f64], rate: Rate, l: f64, up: f64, (nr, na): (usize, usize), threads: usize, dress: Option<&Dress>) -> Vec<[D; PARTS]> { vertex_over(v, ps, ep, rate, l, &mesh_to(l, up, nr, na), threads, dress) }
/// Corrections without h at field momentum s = l: [state][Yukawa (phi with zero momentum); ψ; phi], relative.
pub fn own_at(ps: &[Point], ep: &[f64], rate: Rate, l: f64, up: f64, (nr, na): (usize, usize), threads: usize) -> Vec<[D; 3]> { own_over(ps, ep, rate, l, &mesh_to(l, up, nr, na), threads) }
pub(super) fn own_over(ps: &[Point], ep: &[f64], rate: Rate, l: f64, pts: &[(V4, f64)], threads: usize) -> Vec<[D; 3]> {
    let s = [0., 0., 0., l]; let pts: Vec<(V4, f64)> = pts.iter().copied().flat_map(|(q, w)| [(q, 0.5 * w), ([0., 0., q[2], -q[3]], 0.5 * w)]).collect(); total(ps.len(), &pts, threads, &|q| { let m = modes(dir(q).0); let k = add(q, l); let z = dot(&k, &k).max(1e-12); let back = q.map(|x| -x); let mut g = [[0.; 5]; 2]; // [spin][Yukawa, ψ, phi, tadpoles ψ and phi]
        for (a, m) in m.iter().enumerate() { let g = &mut g[(a == 5) as usize]; let (x, y) = (vertex(&[(m, *q)], &s), vertex(&[(m, back)], &k)); let f = odd(&slash(&k), &x); let r = x.map(|b| b.map(|v| v * z)); g[0] += 0.5 * (0..2).map(|b| qm(&y[b], &r[1 - b])[0]).sum::<f64>(); g[1] -= along(&turn(&y, &f), &s) / (l * l); g[2] -= (dot(&k, &on(m, &s)) / l).powi(2); g[3] += 0.5 * along(&vertex(&[(m, *q), (m, back)], &s), &s) / (l * l); let e = on(m, &s); g[4] += 0.5 * dot(&e, &e) / (l * l); }
        ps.iter().zip(ep).map(|(p, e)| { let h = line(p, dir(q).1, rate); let (f, b) = (fermi(p.a, p.eta, z), bose(p.a, *e, z)); let at = |n: usize| h[0].k(g[0][n]) + h[1].k(g[1][n]); [at(0) * f * f, at(1) * f + at(3), at(2) * b + at(4)] }).collect() })
}
/// Corrections to the exchange as functions of z, v(0) = 0: vertex (PARTS) and fields without h - Yukawa Y - 1, zeta_ψ - 1, zeta_phi - 1. e - dimensions: [phi, ψ, h, y'/y].
pub struct Single { vertex: [Curve; PARTS], own: [Curve; 3], /** dimension of zeta_ψ */ es: f64, /** vertices of the Yukawa, ψ and phi, fields of the Yukawa, ψ and phi; the last one - without dimensions */ fall: [Fall; 7], /** B(0) + vertex dimension: Yukawa, ψ, phi; zero if eta_h is taken from this vertex */ pub gap: [f64; 3], /** vertex values at z = 0; without them zero (direct::zero) */ pub start: [f64; PARTS] }
/// Values at a given z: vertex, fields and z d/dz of zeta_ψ.
#[derive(Clone, Copy, Debug, Default)]
pub struct Shape { pub v: [f64; PARTS], pub own: [f64; 3], pub bend: f64 }
/// How 2 z v' + e v = -(B - B(0)) is solved. Own - as written, and the correction v in the own loops is not taken into account; Bare - e = 0, strictly first order; Log - ln(1 + v) from Bare: at large z the vertices in the loops are multiplied by the same 1 + v, and this cancels the term e v.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Grow { Own, Bare, Log }
impl Single {
    /// For all states at once; dims - their [eta_phi, eta_ψ, eta_h, y'/y], n - nodes in z. The top of |q| for B(z) and B(0) is the same, up + |p|.
    pub fn new(ps: &[Point], dims: &[[f64; 4]], rate: Rate, n: usize, up: f64, net: (usize, usize), threads: usize, dress: Option<&Dress>) -> Vec<Single> {
        let ep: Vec<f64> = dims.iter().map(|d| d[0]).collect(); let (z, t) = Single::tables(ps, &ep, rate, n, up, net, threads, dress);
        t.iter().zip(dims).map(|((b, o), d)| Single::by(&z, b, d, [o[0], o[1] + d[1] + 0.5 * d[2], o[4] + d[0] + 0.5 * d[2]])).collect()
    }
    /// Nodes z and for each of ps: B(z) - B(0) in them and B(0) at the smallest top. They depend on eta_ψ (in Point) and eta_phi (ep) linearly.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    pub fn tables(ps: &[Point], ep: &[f64], rate: Rate, n: usize, up: f64, net: (usize, usize), threads: usize, dress: Option<&Dress>) -> (Vec<f64>, Vec<(Vec<[f64; PARTS + 3]>, [f64; PARTS + 3])>) {
        let v = Verts::new(); let z = grid(n, if rate == Rate::Cut { TOP } else { UP * UP }); let e = 1e-3; let row = |l: f64, pts: &[(V4, f64)]| -> Vec<[f64; PARTS + 3]> { let (a, b) = (vertex_over(&v, ps, ep, rate, l, pts, threads, dress), own_over(ps, ep, rate, l, pts, threads)); a.iter().zip(&b).map(|(a, b)| std::array::from_fn(|k| if k < PARTS { a[k].1 } else { b[k - PARTS].1 })).collect() };
        // B(0) at all tops - one pass: the layers of |q| between neighboring tops are added up
        let tops: Vec<f64> = z.iter().map(|z| if rate == Rate::Cut { 0. } else { up + z.sqrt() }).collect(); let zero: Vec<_> = if rate == Rate::Cut { vec![row(e, &mesh_to(e, 0., net.0, net.1)); z.len()] } else {
            let mut layers = vec![vec![]; tops.len()]; for p in mesh_by(e, *tops.last().unwrap(), &tops, net.0, net.1) { let q = dot(&p.0, &p.0).sqrt(); layers[tops.iter().position(|t| q <= *t).unwrap()].push(p); } let mut sum = vec![[0.; PARTS + 3]; ps.len()]; layers.iter().map(|p| { if !p.is_empty() { for (s, x) in sum.iter_mut().zip(row(e, p)) { for k in 0..PARTS + 3 { s[k] += x[k]; } } } sum.clone() }).collect() };
        let mut all = vec![vec![[0.; PARTS + 3]]; ps.len()]; for i in 1..z.len() { let l = z[i].sqrt(); for (s, x) in row(l, &mesh_to(l, tops[i], net.0, net.1)).iter().enumerate() { all[s].push(std::array::from_fn(|k| x[k] - zero[i][s][k])); } }
        let low = zero[0].clone(); (z, all.into_iter().zip(low).collect())
    }
    /// From the values of B(z) - B(0) at the grid nodes.
    pub fn by(z: &[f64], b: &[[f64; PARTS + 3]], &[f, s, h, y]: &[f64; 4], gap: [f64; 3]) -> Single { let c = |k: usize| Curve::new(z, &b.iter().map(|b| b[k]).collect::<Vec<_>>()); let ys = s + 0.5 * f - y; Single { vertex: std::array::from_fn(c), own: std::array::from_fn(|k| c(PARTS + k)), es: s, fall: Fall::all([ys + 0.5 * h, s + 0.5 * h, f + 0.5 * h, ys, s, f, 0.]), gap, start: [0.; PARTS] }
    }
    pub fn at(&self, z: f64, grow: Grow) -> Shape {
        let b = self.vertex[0].basis(&self.fall[0].at(z)); let fall = |i: usize| &self.fall[if grow == Grow::Own { i } else { 6 }]; let up = |x: f64| if grow == Grow::Log { x.exp_m1() } else { x }; let v: [f64; PARTS] = std::array::from_fn(|k| { let x = self.vertex[k].on(&b, fall([0, 1, 1, 1, 2][k])); self.start[k] + if k == 0 { x } else { up(x) } }); let own: [f64; 3] = std::array::from_fn(|k| up(self.own[k].on(&b, fall(3 + k))));
        let slope = -0.5 * self.own[1].source(z); Shape { v, own, bend: match grow { Grow::Own => slope - 0.5 * self.es * own[1], Grow::Bare => slope, Grow::Log => slope * (1. + own[1]) } }
    }
}
impl Shape {
    /// The same fields, but the vertex is from the covariant operators z zeta(z) and Y(z): what contains no couplings to curvature. ψ: H = D zeta(D^2), dH = zeta(k^2) W + k W s (zeta(k^2) - 1) / k^2.
    pub fn plain(&self) -> Shape { let [y, s, f] = self.own; Shape { v: [-0.25 * H * y, s, 1.5 * s + self.bend, -0.5 * s, f], ..*self } }
    /// Their vertices with two h beyond the tree ones, at G_S: [y, ψ, phi].
    pub fn tails(&self) -> [f64; 3] { let [y, s, f] = self.own; [3. / 64. * y, 3. / 64. * (s + 0.5 * self.bend), 3. / 16. * f] }
}
/// Change of the exchange at zero external momentum from corrections f: d-tilde [y, Z_ψ, Z_phi], as in close; tails - also the vertices with two h from the same operators (Shape::plain), with which the correction is covariant. linear - first order in corrections, otherwise the vertices are as they are, while zeta on the line is in first order anyway. With Cut the top is z = 9, top is not needed.
pub fn swap(p: &Point, ep: f64, rate: Rate, f: &dyn Fn(f64) -> Shape, top: f64, linear: bool, tails: bool) -> [f64; 3] {
    let mut o = [0.; 3]; for (z, w) in crate::point::line_to(8, if rate == Rate::Cut { 3. } else { top }) { let f = f(z); let h = line(p, z, rate)[1]; let j = p.psi(1., z).j; let (g, dg, b) = (D(j[0][0], j[1][0]), D(j[0][1], j[1][1]).k(z), bose(p.a, ep, z));
        // exchange with corrections t f: field propagation - in first order in zeta
        let run = |t: f64| -> [D; 3] { let v = f.v.map(|v| t * v); let [y, x, xf] = f.own.map(|v| t * v); let (gg, a) = (g * g, 1. + v[1]); let u = g + gg.k(-x * z); let du = dg + gg.k(-z * (t * f.bend + x)) + (g * dg).k(-2. * x * z); let q = 3. / 64. * z;
            [(u * u).k(q * z * a * a * (1. + y)) + u.k(0.5 * H * z * v[0] * a), (du + u.k(-1.)).k(-0.5 * q * a * a) + u.k(-q * a * (v[2] - v[3])), (b + (b * b).k(-xf * z)).k(-3. / 16. * z * (1. + v[4]).powi(2))] };
        let d: [D; 3] = if linear { let t = 1e-4; let (a, b) = (run(t), run(-t)); std::array::from_fn(|k| (a[k] + b[k].k(-1.)).k(0.5 / t)) } else { let (a, b) = (run(1.), run(0.)); std::array::from_fn(|k: usize| a[k] + b[k].k(-1.)) };
        let two = if tails { f.tails() } else { [0.; 3] };
        for k in 0..3 { o[k] += w * z * G * (h * (d[k] + D(two[k], 0.))).1; } } o
}
#[cfg(test)]
mod tests { use super::*;
    fn own(full: bool) -> Point { let b = fluct::fun::Basis::new(24, 0.3, 324.); let f = |a: f64, c: f64| b.coef(&b.z.iter().map(|z| a + c / (1. + z)).collect::<Vec<_>>()); let o = crate::own::Own { m: 0.024, wt: -0.029, ws: -0.02, cut: [0.041, -0.08], span: 1., eta: -0.13, c: f(0.07, -0.05), d: f(0.4, 0.6), full, cubes: None }; let w = o.wt; o.point(1., w) }
    /// One corrected vertex and one tree vertex joined by a field line - part v1 of the loop with two h (whole), other code with finite s.
    #[test]
    fn against_whole() {
        let p = own(false); let v = Verts::new(); let ps = std::slice::from_ref(&p); for l in [1.7] { let z = l * l; let up = 5.; let w = whole::forward(&v, ps, l, &[0.05, 0.1], up, finite::Net { nr: 4, na: 6, nu: 1, nb: 6 }, 2); let w: [f64; 2] = std::array::from_fn(|i| (4. * w[0][0][1][2][i] - w[0][1][1][2][i]) / 3.); let m = vertex_at(&v, ps, &[0.], Rate::Cut, l, up, (4, 6), 2, None)[0].map(|x| x.0); let j = p.psi(1., z).j[0];
            let e = [-0.75 * z * bose(1., 0., z).0 * m[4], -3. / 32. * z * (m[1] * (z * j[1] - j[0]) + j[0] * (m[2] - m[3]))]; for i in 0..2 { assert!((w[i] - e[i]).abs() < 1e-3 * (1e-3 + e[i].abs()), "{l} {i}: {} {}", w[i], e[i]); } }
    }
    /// Tadpoles contracted with the line are the same as vertices with all legs at once: for phi, for ψ in order s and at s = 0, where half of the leg momentum remains.
    #[test]
    fn tails() {
        let p = own(true); let v = Verts::new(); let ps = std::slice::from_ref(&p); let (l, q) = (0.9, [0., 0., 0.7, 1.1]); let held = [three_held(&v, ps, Rate::Full, l, &q), three_held(&v, ps, Rate::Full, -l, &q), vec![]];
        for wave in [5, 1] { let lp = Loop::by(&v, ps, &[0.], Rate::Full, &held, wave, l, &q); let proj = if wave == 5 { vec![std::array::from_fn(|i| (i == 15) as u8 as f64), std::array::from_fn(|i| if i % 5 == 0 && i < 15 { 1. / 3. } else { 0. })] } else { vec![lp.ext] }; let bare = plain_ends(&lp);
            for (leg, e) in [(0, 1), (0, -1), (3, 1), (3, -1), (4, 1), (4, -1)] { let c = case(&lp, &bare, &proj, leg, e); let (start, from) = (add(&q, c.start as f64 * l), add(&q, c.from as f64 * l).map(|x| -x)); let n = if leg == 0 { 3 } else { 2 }; let mut all = [[[D(0., 0.); 2]; 4]; 2]; let top = [0., 0., 0., e as f64 * l];
                for a in 0..6 { for b in 0..6 { let mut legs: Vec<Leg> = if leg == 0 { vec![(&lp.ext, top)] } else { vec![] }; legs.push((&lp.m[(c.start + 1) as usize][b], start)); legs.push((&lp.m[(c.from + 1) as usize][a], from)); let t = Tip::new(&legs); let g = 2 * (a == 5) as usize + (b == 5) as usize; let m = c.mats[0][a][b].k(0.5); for (i, p) in proj.iter().enumerate() { all[0][g][i] = all[0][g][i] + m.k((0..16).map(|k| p[k] * t.half[k]).sum::<f64>() / Powers::factor(n, -0.5)); }
                    if wave == 5 { all[1][g][0] = all[1][g][0] + m.k(along(&t.base, &AXES[3]) / (0.5 * top[3] * Powers::factor(n, -0.5))); all[1][g][1] = all[1][g][1] + m.k(t.e[15] / Powers::factor(n, -1.)); } } }
                let t = &c.tail.as_ref().unwrap()[0]; let size = t.iter().flatten().fold(0f64, |m, x| m.max(x.0.abs())); assert!(size > 1e-3); for g in 0..4 { for i in 0..2 { let near = |x: D, y: D| assert!((x.0 - y.0).abs() + (x.1 - y.1).abs() < 1e-12 * size, "{wave} {leg} {e} {g} {i}: {x:?} {y:?}"); near(t[g][i], all[0][g][i]); if wave == 5 { near(t[g][0], all[1][g][i]); } } } } }
    }
    /// Sums of parts are the same as the chain by definition: order s (Whole with the parts of the input vertex and Zeta of each link) - by the numerical derivative in the field momentum s, which runs through both the vertices and the line; Yukawa - by a number in place of the ψ vertex: -1 for the scalar mode, -tr(h h') together with the leg and -1 on the field line; Bend - the link has -G^2 (k^2 - k0^2) in place of G, k0 - its momentum at s = 0; Yuk - mass on this link.
    #[test]
    fn chain() {
        let p = own(true); let v = Verts::new(); let ps = std::slice::from_ref(&p); let (l, q) = (0.9, [0., 0., 0.7, 1.1]); let held = [three_held(&v, ps, Rate::Full, l, &q), three_held(&v, ps, Rate::Full, -l, &q), vec![]]; let line = |k: &V4| fermi(p.a, 0.1, dot(k, k)); let no = D(0., 0.);
        // part type: 0 - Whole, 1 + n - Zeta of the link with momentum q + (n - 1) p, 4 and 5 - Yukawa at the output and at the input, 6 - LineMass, 7 + n - Yuk, 10 + n - Bend
        for wave in [5, 1, 4] { let lp = Loop::by(&v, ps, &[0.], Rate::Full, &held, wave, l, &q); let scalar = wave == 5; let proj: Vec<M4> = if scalar { vec![std::array::from_fn(|i| (i == 15) as u8 as f64), std::array::from_fn(|i| if i % 5 == 0 && i < 15 { 1. / 3. } else { 0. })] } else { vec![lp.ext] }; let tree = if scalar { [-0.5 * H, H / 6.] } else { [-0.5, f64::INFINITY] }; let bare = plain_ends(&lp);
            for leg in [0usize, 1, 2, 4] { let mut got = [[no; 3]; 13]; lp.single_emit(&[(0, 0.1, 0.2)], Split::Fine, leg..leg + 1, &mut |key, x| { let x = &x[0]; let mass = |e: End| matches!(e, End::Mass | End::MassT | End::MassS); let n = match key.form { Form::Whole if mass(key.i.1) => 4, Form::Whole if mass(key.j.1) => 5, Form::Whole => 0, Form::Zeta(n) => (2 + n) as usize, Form::Yuk(n) => (8 + n) as usize, Form::Bend(n) => (11 + n) as usize, Form::LineMass => 6, _ => return }; for (o, x) in got[n].iter_mut().zip([x[0], x[2], x[3]]) { *o = *o + x; } });
                let mut want = [[no; 3]; 13]; for e in [1, -1] { let c = case(&lp, &bare, &proj, leg, e); let ks: Vec<V4> = c.ns.iter().map(|n| add(&q, *n as f64 * l)).collect(); let sign = if leg == 1 { -1. } else { 1. }; let share = if leg > 2 { 0.25 } else { 0.5 }; let moved = |k: &V4, s: &V4| -> V4 { std::array::from_fn(|i| k[i] + s[i]) };
                    // ψ line with vertices on it; worn - link with correction -z G^2, at bend - -G^2 from the shift of z
                    let chain = |s: &V4, worn: usize, bend: bool| -> (Two, D) { let mut o = slash(&moved(&ks[0], s)); let mut g = D(1., 0.); for (n, k0) in ks.iter().enumerate() { let k = moved(k0, s); if n > 0 { o = odd3(&slash(&k), &c.ins[n - 1].dirac(&moved(&ks[n - 1], s)), &o); } let f = line(&k); g = g * if n == worn && bend { let f = line(k0); (f * f).k(dot(k0, k0) - dot(&k, &k)) } else if n == worn { (f * f).k(-dot(&k, &k)) } else { f }; } (o, g) };
                    for a in 0..6 { for b in 0..6 { let m = c.mats[0][a][b]; if m.0 == 0. { continue; } let (xi, xj) = (&c.xi[a], &c.xj[b]); let last = &ks[ks.len() - 1];
                        let amp = |s: &V4, worn: usize, bend: bool| -> (Two, D) { let (o, g) = chain(s, worn, bend); (turn(&xi.dirac(&moved(last, s)), &odd(&o, &xj.dirac(s))), g) };
                        for (n, bend) in (0..=ks.len()).map(|n| (n, false)).chain((1..=ks.len()).map(|n| (n, true))) { let at = if n == 0 { 0 } else { (2 + c.ns[n - 1]) as usize + 9 * bend as usize }; for (i, p) in proj.iter().enumerate() { for ax in &AXES { let w = on(p, ax); let h = 1e-4; let [x, y] = [h, -h].map(|h| { let (o, g) = amp(&ax.map(|x| x * h), n.wrapping_sub(1), bend); g.k(along(&o, &w)) }); want[at][1 + i] = want[at][1 + i] + (m * (x + y.k(-1.))).k(-sign * share / tree[i] / (2. * h)); } } }
                        let (o, g) = chain(&[0.; 4], 9, false); let (vi, vj) = (xi.dirac(last), xj.base); let half = |a: &Two, b: &Two| 0.5 * (qm(&a[0], &b[1])[0] + qm(&a[1], &b[0])[0]); let tr = |n: i32, i: usize| trace(&mm(&lp.ext, &lp.m[(n + 1) as usize][i])); let mut put = |n: usize, x: D| want[n][0] = want[n][0] + (m * g * x).k(sign * share);
                        for (n, k) in ks.iter().enumerate() { let e = if ks.len() == 1 { [[1., 0., 0., 0.]; 2] } else if n == 0 { odd(&slash(&ks[1]), &c.ins[0].dirac(&ks[0])) } else { odd(&c.ins[0].dirac(&ks[0]), &slash(&ks[0])) }; put((8 + c.ns[n]) as usize, line(k).k(dot(k, k) * half(&vi, &turn2(&e, &vj)))); }
                        if !scalar { continue; }
                        if leg == 2 { put(4, D(-tr(c.from, a) * half(&o, &vj), 0.)); } else if a == 5 { put(4, D(-half(&o, &vj), 0.)); } if leg == 0 { put(5, D(-tr(c.start, b) * half(&vi, &o), 0.)); } else if b == 5 { put(5, D(-half(&vi, &o), 0.)); } }
                    } if leg == 1 { for a in 0..6 { let m = c.mats[0][a][a]; let (x, y) = (c.xi[a].dirac(&ks[1]), c.xj[a].base); let z = turn(&x, &odd(&slash(&ks[1]), &slash(&ks[0]))); want[6][0] = want[6][0] + (m * line(&ks[0]) * line(&ks[1])).k(-share * -0.5 * (qm(&z[0], &y[1])[0] + qm(&z[1], &y[0])[0])); } } }
                let mut seen = 0; for n in 0..13 { for i in 0..3 { if i == 0 && (n < 4 || n > 9 || !scalar && n < 6) || i > 0 && (7..10).contains(&n) || i == 2 && !scalar { continue; } let (x, y) = (got[n][i], want[n][i]); seen += (y.0.abs() > 1e-4) as usize; assert!((x.0 - y.0).abs() + (x.1 - y.1).abs() < 1e-6 * (1e-2 + y.0.abs() + y.1.abs()), "wave {wave}, leg {leg}, part {n}, {i}: {x:?} {y:?}"); } } assert!(seen >= 2, "{wave} {leg}: nothing to compare"); } }
    }
    /// The eta sets of one state share the graviton work, and with corrected vertices inside too: the same as each one separately.
    #[test]
    fn shared() {
        let p = own(true); let sets = [(0.1, 0.2), (-0.3, 0.2), (0.1, -0.4)]; let ps: Vec<Point> = sets.iter().map(|s| Point { eta: s.0, ..p.clone() }).collect(); let ep: Vec<f64> = sets.iter().map(|s| s.1).collect(); let v = Verts::new(); let d = Dress::new(1, UP * UP, &|_, z| Ends { one: [0.1 * z, -0.05], two: [[0.02, 0.03 * z], [-0.1, 0.2]] });
        for dress in [None, Some(&d)] { let all = vertex_at(&v, &ps, &ep, Rate::Full, 1.1, 4., (2, 3), 2, dress); for (i, a) in all.iter().enumerate() { let b = &vertex_at(&v, &ps[i..i + 1], &ep[i..i + 1], Rate::Full, 1.1, 4., (2, 3), 2, dress)[0]; for (a, b) in a.iter().zip(b) { assert!(a.1 != 0. && (a.0 - b.0).abs() + (a.1 - b.1).abs() < 1e-12 * (1. + a.1.abs()), "{a:?} {b:?}"); } } assert!((all[0][1].1 - all[1][1].1).abs() > 1e-6); }
    }
    /// Full rate at field eta 0: all scales at once. d-tilde M = eta_h M - (l d_l + up d_up) M exactly, one extra graviton propagator in the loop.
    #[test]
    fn scaling() {
        let mut p = own(true); p.eta = 0.; let v = Verts::new(); let ps = std::slice::from_ref(&p); let (l, up, e) = (0.6, 6., 1e-3); let run = |x: f64| -> Vec<D> { vertex_at(&v, ps, &[0.], Rate::Full, l * x, up * x, (6, 8), 2, None)[0].into_iter().chain(own_at(ps, &[0.], Rate::Full, l * x, up * x, (6, 8), 2)[0]).collect() };
        let (a, c, b) = (run(1. - e), run(1.), run(1. + e)); for i in 0..PARTS + 3 { let r = -0.13 * c[i].0 - (b[i].0 - a[i].0) / (2. * e); assert!((c[i].1 - r).abs() < 2e-3 * (1e-2 + r.abs()), "{i}: {:?} {r}", c[i]); }
    }
    /// The same constant correction of all vertices is the exchange multiplied by 2 c; the exchange itself is the loop without legs (sum) minus the tadpole. The same with corrected vertices inside the loop: (1 + c)^2.
    #[test]
    fn closing() {
        let mut p = own(true); p.eta = 0.1; let ps = std::slice::from_ref(&p); let ep = 0.2; let run = |d: Option<&Dress>| pairs_both(&Verts::new(), ps, &[ep], (Rate::Full, Legs::All), -1., 8, 8, 2, d)[0][1].map(|x| x.1); let tail = close(&p, Rate::Full, &|_| [[0., 1. / 16., 0.25]; 2]); let all = run(None); let c = 0.03; let o = swap(&p, ep, Rate::Full, &|_| Shape { v: [0., c, c, c, c], ..Default::default() }, UP, true, false);
        let d = Dress::new(1, UP * UP, &|_, _| Ends { one: [c, 2. * c], two: [[0.; 2]; 2] }); let w = run(Some(&d)); for k in 0..3 { let ex = all[k] - tail[k]; assert!((o[k] - 2. * c * ex).abs() < 1e-4 * ex.abs(), "{k}: {} {}", o[k], 2. * c * ex); let c = if k == 2 { 2. * c } else { c }; assert!((w[k] - tail[k] - (1. + c).powi(2) * ex).abs() < 1e-9, "{k}: {} {}", w[k], ex); }
    }
    /// Single: 2 z v' + e v = -(B - B(0)) with its own dimension for each quantity, bend = z zeta'.
    #[test]
    fn equation() {
        let z = grid(5, TOP); let u = |z: f64| z / (z + Z0); let b: Vec<[f64; PARTS + 3]> = z.iter().enumerate().map(|(i, z)| std::array::from_fn(|k| if i == 0 { 0. } else { (k + 1) as f64 * u(*z) })).collect(); let (f, s, h, y) = (0.12, -0.14, -0.28, 0.01); let o = Single::by(&z, &b, &[f, s, h, y], [0.; 3]); let ys = s + 0.5 * f - y; let e = [ys + 0.5 * h, s + 0.5 * h, s + 0.5 * h, s + 0.5 * h, f + 0.5 * h, ys, s, f];
        let all = |z: f64, g: Grow| { let x = o.at(z, g); std::array::from_fn::<f64, 8, _>(|k| if k < PARTS { x.v[k] } else { x.own[k - PARTS] }) }; let (z, d) = (1.3, 1e-4); for g in [Grow::Own, Grow::Bare] { let (a, c, b) = (all(z - d, g), all(z, g), all(z + d, g)); for k in 0..PARTS + 3 { let on = if g == Grow::Own { e[k] } else { 0. }; let r = z * (b[k] - a[k]) / d + on * c[k] + (k + 1) as f64 * u(z); assert!(r.abs() < 1e-5, "{g:?} {k}: {r}"); } }
        for g in [Grow::Own, Grow::Bare, Grow::Log] { let r = z * (all(z + d, g)[6] - all(z - d, g)[6]) / (2. * d) - o.at(z, g).bend; assert!(r.abs() < 1e-5, "{g:?}: {r}"); }
    }
}
