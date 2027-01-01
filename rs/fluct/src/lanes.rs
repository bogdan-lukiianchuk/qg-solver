//! Vertices R, int R f(D) R and int Ric f(D) Ric of the metric g = e^h on a flat background for four sets of legs at once at the same momenta.
//! A field is components over subsets of legs, as in gamma2::geo::Geo, but composite legs stand in the metric at once: the component of a subset is the sum of products over permutations / n!, for the inverse metric the same with the sign (-1)^n. Therefore there is no need to partition legs into composite ones. The legs are traceless, and sqrt g = 1.
//! Symmetric tensors are stored as ten numbers. The sum of the momenta of all legs is zero, so from the full set only the curvature assembled from smaller ones is needed.
use gamma2::{geo::{subs, M4, V4}, vert::Plan};
use loops::four::F4;
const O: F4 = F4::ZERO;
/// The place of the pair (m, n) among the ten and the pairs themselves.
const AT: [[usize; 4]; 4] = [[0, 4, 5, 6], [4, 1, 7, 8], [5, 7, 2, 9], [6, 8, 9, 3]];
const PAIR: [(usize, usize); 10] = [(0, 0), (1, 1), (2, 2), (3, 3), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
type Sym = [F4; 10];
type Full = [[F4; 4]; 4];
type Vec4 = [F4; 4];
/// Connection G^l_mn.
type Con = [Sym; 4];
/// -nabla^2 on a covector: the scalar part and the matrix L[mu][lam].
#[derive(Clone, Copy)]
struct Op(F4, Full);
#[inline(always)] fn dot(a: &Sym, b: &Sym) -> F4 { let mut d = a[0] * b[0]; let mut o = a[4] * b[4]; for i in 1..4 { d = a[i].madd(b[i], d); } for i in 5..10 { o = a[i].madd(b[i], o); } d + o + o }
#[inline(always)] fn trace(a: &Sym) -> F4 { a[0] + a[1] + a[2] + a[3] }
/// a b for symmetric a and b.
#[inline(always)] fn mul(a: &Sym, b: &Sym) -> Full { std::array::from_fn(|i| std::array::from_fn(|j| { let mut s = a[AT[i][0]] * b[AT[0][j]]; for k in 1..4 { s = a[AT[i][k]].madd(b[AT[k][j]], s); } s })) }
#[inline(always)] fn left(a: &Full, b: &Sym) -> Full { std::array::from_fn(|i| std::array::from_fn(|j| { let mut s = a[i][0] * b[AT[0][j]]; for k in 1..4 { s = a[i][k].madd(b[AT[k][j]], s); } s })) }
#[inline(always)] fn add(o: &mut Sym, a: &Sym) { for i in 0..10 { o[i] += a[i]; } }
/// Subset fields and operators; one memory for all calls.
pub struct Fields { k: [V4; 16], /** sums of products of legs over permutations */ prod: [Full; 16], gl: [Con; 16], gi: [Sym; 16], gam: [Con; 16], v: [Vec4; 16], ric: [Sym; 16], r: [F4; 16], mx: [Full; 16], /** curvature with upper indices */ up: [Sym; 16], ops: Vec<Op>, /** operator number (step, from what) */ at: [[u8; 16]; 16] }
impl Fields {
    fn new() -> Box<Fields> { let s = [O; 10]; let f = [[O; 4]; 4]; Box::new(Fields { k: [[0.; 4]; 16], prod: [f; 16], gl: [[s; 4]; 16], gi: [s; 16], gam: [[s; 4]; 16], v: [[O; 4]; 16], ric: [s; 16], r: [O; 16], mx: [f; 16], up: [s; 16], ops: Vec::with_capacity(64), at: [[0; 16]; 16] }) }
    /// With the memory of this thread: allocating and zeroing it on every call takes longer than the calculation itself.
    pub fn with<T>(f: impl FnOnce(&mut Fields) -> T) -> T { thread_local!(static OWN: std::cell::RefCell<Box<Fields>> = std::cell::RefCell::new(Fields::new())); OWN.with(|g| f(&mut g.borrow_mut())) }
    /// Fields of all subsets of the set full: h - leg metric (leg, set) -> matrix.
    pub fn set(&mut self, full: usize, k: &[V4; 4], h: &[[&M4; 4]]) {
        self.ops.clear(); self.at = [[255; 16]; 16]; let n = h.len() - 1; for h in h { for (i, h) in h.iter().enumerate() { assert!(full >> i & 1 == 0 || (h[0] + h[5] + h[10] + h[15]).abs() < 1e-9 * (1. + h.iter().fold(0f64, |m, x| m.max(x.abs()))), "leg with a trace"); } }
        for s in (1..full).filter(|s| s & full == *s) {
            self.k[s] = std::array::from_fn(|a| (0..4).filter(|i| s >> i & 1 == 1).map(|i| k[i][a]).sum()); let few = s.count_ones() as usize;
            if few == 1 { let i = s.trailing_zeros() as usize; self.prod[s] = std::array::from_fn(|m| std::array::from_fn(|q| F4::set(std::array::from_fn(|l| h[l.min(n)][i][4 * m + q])))); }
            else { let mut o = [[O; 4]; 4]; for i in 0..4 { if s >> i & 1 == 0 { continue; } let (x, y) = (&self.prod[1 << i], &self.prod[s ^ (1 << i)]); for m in 0..4 { for q in 0..4 { let c = x[m][q]; for n in 0..4 { o[m][n] = c.madd(y[q][n], o[m][n]); } } } } self.prod[s] = o; }
            let c = [1., 1., 0.5, 1. / 6.][few]; let h: Sym = std::array::from_fn(|i| { let (m, n) = PAIR[i]; self.prod[s][m][n] * c }); self.gi[s] = if few % 2 == 1 { h.map(|x| -x) } else { h };
            let k = self.k[s].map(|k| 0.5 * k); self.gl[s] = std::array::from_fn(|l| std::array::from_fn(|i| { let (m, n) = PAIR[i]; h[AT[n][l]] * k[m] + h[AT[m][l]] * k[n] - h[i] * k[l] })); self.fill(s);
        }
        // full set: curvature only
        let mut o = [O; 10]; self.pairs(full, &mut o); let mut r = trace(&o); for a in subs(full) { if a != full && a != 0 { r += dot(&self.gi[a], &self.ric[full ^ a]); } } self.r[full] = r;
    }
    fn fill(&mut self, s: usize) {
        let mut g = self.gl[s]; for o in subs(s) { if o == 0 || o == s { continue; } let (x, l) = (&self.gi[o], &self.gl[s ^ o]); for a in 0..4 { for b in 0..4 { let c = x[AT[a][b]]; for q in 0..10 { g[a][q] = c.madd(l[b][q], g[a][q]); } } } }
        self.gam[s] = g;
        let mut v: Vec4 = std::array::from_fn(|l| trace(&g[l])); for a in subs(s) { if a != s && a != 0 { let g = &self.gam[s ^ a]; for l in 0..4 { v[l] += dot(&self.gi[a], &g[l]); } } } self.v[s] = v; self.ric(s);
        let y = &self.ric[s]; let mut x: Full = std::array::from_fn(|m| std::array::from_fn(|n| y[AT[m][n]])); for a in subs(s) { if a != s && a != 0 { let y = mul(&self.gi[a], &self.ric[s ^ a]); for m in 0..4 { for n in 0..4 { x[m][n] += y[m][n]; } } } }
        self.mx[s] = x; self.r[s] = x[0][0] + x[1][1] + x[2][2] + x[3][3]; let mut u: Sym = std::array::from_fn(|c| { let (m, n) = PAIR[c]; x[m][n] });
        for a in subs(s) { if a != s && a != 0 { let (y, g) = (&self.mx[s ^ a], &self.gi[a]); for c in 0..10 { let (m, n) = PAIR[c]; for q in 0..4 { u[c] = y[m][q].madd(g[AT[q][n]], u[c]); } } } } self.up[s] = u;
    }
    /// Ric_mn = -[k_l G^l_mn - G^l_ns G^s_lm]: the trace G^l_lm is the derivative of ln sqrt g, that is, zero.
    fn ric(&mut self, s: usize) {
        let (k, g) = (&self.k[s], &self.gam[s]); let mut o: Sym = std::array::from_fn(|c| { let mut x = O; for l in 0..4 { x -= g[l][c] * k[l]; } x }); self.pairs(s, &mut o); self.ric[s] = o;
    }
    fn pairs(&self, s: usize, o: &mut Sym) {
        // the pairs (a, rest) and (rest, a) give transposed matrices, so one is taken
        for a in subs(s) { let b = s ^ a; if a <= b || b == 0 { continue; } let (x, y) = (&self.gam[a], &self.gam[b]);
            for c in 0..10 { let (m, n) = PAIR[c]; let mut z = O; for l in 0..4 { for q in 0..4 { z += x[l][AT[n][q]] * y[q][AT[l][m]] + x[l][AT[m][q]] * y[q][AT[l][n]]; } } o[c] += z; } }
    }
    /// -nabla^2 of subset s on component b.
    fn op(&mut self, s: usize, b: usize) -> Op {
        if self.at[s][b] != 255 { return self.ops[self.at[s][b] as usize]; } let kb = &self.k[b]; let mut l = [[O; 4]; 4]; let g = &self.gi[s]; let mut z = O; for c in 0..10 { let (m, n) = PAIR[c]; z += g[c] * (kb[m] * kb[n] * if m == n { 1. } else { 2. }); } for m in 0..4 { z -= self.v[s][m] * kb[m]; }
        for a in subs(s) { if a == s { continue; } let x = s ^ a; let (kx, y) = (&self.k[x], &self.gam[x]); let w: Vec4 = if a == 0 { std::array::from_fn(|i| F4::all(-2. * kb[i] - kx[i])) } else { std::array::from_fn(|i| { let mut o = self.v[a][i]; for j in 0..4 { o -= self.gi[a][AT[i][j]] * (2. * kb[j] + kx[j]); } o }) };
            for mu in 0..4 { for lam in 0..4 { for al in 0..4 { l[mu][lam] = w[al].madd(y[lam][AT[al][mu]], l[mu][lam]); } } } }
        if s.count_ones() == 2 { let i = s & s.wrapping_neg(); for (y, x) in [(i, s ^ i), (s ^ i, i)] { let (y, x) = (&self.gam[y], &self.gam[x]); for al in 0..4 { for ka in 0..4 { for mu in 0..4 { let c = y[ka][AT[al][mu]]; for lam in 0..4 { l[mu][lam] = c.madd(x[lam][AT[al][ka]], l[mu][lam]); } } } } } }
        self.at[s][b] = self.ops.len() as u8; self.ops.push(Op(z, l)); Op(z, l)
    }
    /// -nabla^2 on a symmetric tensor with lower indices.
    fn on(&self, s: usize, op: &Op, t: &Sym) -> Sym {
        let x = left(&op.1, t); let mut o: Sym = std::array::from_fn(|c| { let (m, n) = PAIR[c]; op.0.madd(t[c], x[m][n] + x[n][m]) });
        if s.count_ones() == 2 { let i = s & s.wrapping_neg(); let (x, y) = (&self.gam[i], &self.gam[s ^ i]); for al in 0..4 {
            let u: Full = std::array::from_fn(|m| std::array::from_fn(|q| { let mut o = O; for k in 0..4 { o = x[k][AT[al][m]].madd(t[AT[k][q]], o); } o })); for c in 0..10 { let (m, n) = PAIR[c]; let mut z = O; for q in 0..4 { z += u[m][q] * y[q][AT[al][n]] + u[n][q] * y[q][AT[al][m]]; } o[c] += z + z; } } } o
    }
    pub fn scalar(&self, s: usize) -> F4 { self.r[s] }
    /// Sums over chains of subsets at each difference of the plan: [R R, Ric Ric].
    pub fn chains(&mut self, p: &Plan, o: &mut [[F4; 2]]) {
        let f = p.f; for b0 in subs(f) { if b0 == 0 || b0 == f { continue; } let i = p.i1(b0); o[i][0] += self.r[f ^ b0] * self.r[b0]; o[i][1] += dot(&self.up[f ^ b0], &self.ric[b0]);
            for s1 in subs(f ^ b0) { let b1 = b0 | s1; if s1 == 0 || b1 == f { continue; } let op = self.op(s1, b0); let (x, y) = (op.0 * self.r[b0], self.on(s1, &op, &self.ric[b0])); let i = p.i2(b0, b1); o[i][0] += self.r[f ^ b1] * x; o[i][1] += dot(&self.up[f ^ b1], &y);
                for s2 in subs(f ^ b1) { let b2 = b1 | s2; if s2 == 0 || b2 == f { continue; } let op = self.op(s2, b1); let i = p.i3(b0, b1, b2); o[i][0] += self.r[f ^ b2] * op.0 * x; o[i][1] += dot(&self.up[f ^ b2], &self.on(s2, &op, &y)); } } }
    }
}
