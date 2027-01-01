//! l(Y) without series expansion: 0 = -4 l + (4 + eta) Y l' + V(Y, l', X), X = Y l''; Y = F^2/4, background and nodes are from field.
//! Hessian H = H0(Y, l', X0) + (X - X0) u u^T, so V = V0 + 1/2 sum w D ds/(1 + D s), D = X - X0, s = u (G^-1 + H0)^-1 u, and X is found from one set s, ds.
//! The reference point X0 is the value of X from the previous step: there the full Hessian is positive, although without the term with l'' it could be degenerate.
//! Solutions with l'(0) = 1 regular at Y = 0 form a family with parameter l_2 = l''(0)/2; eta = -(dV/dY)(0). Other solutions near zero quickly stick to the regular one.
use super::field::Field;
/// Set of nodes after eliminating H0: weight, s, ds; x0 is the reference point of X.
pub(crate) struct Slice { x0: f64, v1: f64, s: Vec<(f64, f64, f64)>, top: f64, bot: f64 }
impl Slice { /** Region of X where 1 + D s > 0 at all nodes. */ fn range(&self) -> (f64, f64) { (self.x0 - 1. / self.top.max(1e-300), if self.bot < 0. { self.x0 - 1. / self.bot } else { f64::INFINITY }) } }
/// Block of coupled modes at a node: H = l' Y hh + l' sqrt(Y) ha + (l' - 1) aa + X u u^T, u = sqrt(Y) p + q; everything is multiplied by sqrt|G_i G_j|, sg is the sign of G_i (minus for the scalar mode), rate = G'/G and its part at eta_A.
struct Block { n: usize, hh: [f64; 36], ha: [f64; 36], aa: [f64; 6], p: [f64; 6], q: [f64; 6], rate: [f64; 6], re: [f64; 6], sg: [f64; 6] }
/// w/2, blocks, G z and the rate for the remaining vectors.
struct Site { w: f64, b: Vec<Block>, gz: f64, rate: f64, re: f64 }
pub struct Ode { sites: Vec<Site>, spect: f64, /** eta_A of the point with which the rates were computed */ eta0: f64, /** eta in the regulator is its own, not that of the point */ own: bool }
/// How the outward motion ended.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum End { /** reached Y_max */ Far, /** X at the upper boundary of the positivity region */ Up, /** X at the lower boundary, closer than EDGE */ Down, /** Hessian degenerate at the reference point */ Wall, /** dV/dX = 0: l'' is no longer determined by the equation */ Turn, /** step too small or too many steps */ Step }
/// Below this relative distance the solution is considered pressed to the boundary: V is held by a single mode that has almost lost its stiffness.
const EDGE: f64 = 1e-2;
/// For the boundary search: on it X/l' is of order 0.1, so going beyond these limits already decides to which side the path deviated (if not, the end of the path decides).
const EARLY: (f64, f64) = (0.3, 1.);
#[derive(Clone, Debug)]
pub struct Path { pub y: f64, pub l: f64, pub d: f64, pub x: f64, pub end: End, pub eta: f64, /** Y, l, l', X along the path */ pub p: Vec<[f64; 4]> }
impl Ode {
    /// Blocks are found from the zeros of the matrices. iso is the self-dual background: the group U(2) preserving F permutes all directions of q, one angle is enough.
    pub fn new(f: &Field, eta0: f64, own: bool, iso: bool) -> Ode {
        let hh = |n: &super::field::Node, i: usize, j: usize| if i < 6 && j < 6 { n.hh[i][j] } else { 0. }; let ha = |n: &super::field::Node, i: usize, j: usize| match (i < 6, j < 6) { (true, false) => n.ha[i][j - 6], (false, true) => n.ha[j][i - 6], _ => 0. };
        let gu = |n: &super::field::Node, i: usize| if i < 6 { (n.gh[i], 0.) } else { (0., n.ga[i - 6]) }; let mut own_block: [usize; 9] = std::array::from_fn(|i| i); // block number
        for n in &f.nodes { for i in 0..9 { for j in 0..9 { let u = |i| { let u = gu(n, i); u.0.abs() + u.1.abs() }; if hh(n, i, j).abs() + ha(n, i, j).abs() + u(i) * u(j) > 1e-12 { let (a, b) = (own_block[i], own_block[j]); own_block.iter_mut().for_each(|x| if *x == b { *x = a }); } } } }
        let sets: Vec<Vec<usize>> = (0..9).map(|k| (0..9).filter(|i| own_block[*i] == k).collect::<Vec<_>>()).filter(|v| !v.is_empty()).collect(); assert!(sets.iter().all(|v| v.len() <= 6));
        let mut sites: Vec<Site> = vec![]; let mut last = f64::NAN;
        for n in &f.nodes { if iso && n.z == last { sites.last_mut().unwrap().w += 0.5 * n.w; continue; } last = n.z; let br = |i: usize| if i < 5 { 0 } else if i < 6 { 1 } else { 2 }; assert!(n.g[0] > 0. && n.g[2] > 0.); let ro = |i: usize| n.g[br(i)].abs().sqrt();
            let b = sets.iter().map(|v| { let mut b = Block { n: v.len(), hh: [0.; 36], ha: [0.; 36], aa: [0.; 6], p: [0.; 6], q: [0.; 6], rate: [0.; 6], re: [0.; 6], sg: [0.; 6] }; for (a, &i) in v.iter().enumerate() { for (c, &j) in v.iter().enumerate() { let k = ro(i) * ro(j); b.hh[6 * a + c] = k * hh(n, i, j); b.ha[6 * a + c] = k * ha(n, i, j); } let u = gu(n, i); (b.p[a], b.q[a]) = (ro(i) * u.0, ro(i) * u.1); if i > 5 { b.aa[a] = n.g[2] * n.z; b.re[a] = n.ge / n.g[2]; } b.sg[a] = n.g[br(i)].signum(); b.rate[a] = n.gt[br(i)] / n.g[br(i)]; } b }).collect();
            sites.push(Site { w: 0.5 * n.w, b, gz: n.g[2] * n.z, rate: n.gt[2] / n.g[2], re: n.ge / n.g[2] }); }
        Ode { sites, spect: f.spect, eta0, own }
    }
    /// V0, s and ds at the reference point x0. With M = sg + sqrt|G| H sqrt|G|: V0 = 1/2 sum rate_i (1 - sg_i (M^-1)_ii), s = v M^-1 v, ds = sum sg_i rate_i (M^-1 v)_i^2, v = sqrt|G| u; M = L D L^T.
    /// None - the number of negative directions became different from that of the free Hessian: on the way from Y = 0 the determinant passed through zero.
    pub(crate) fn slice(&self, y: f64, d: f64, x0: f64, eta: f64) -> Option<Slice> {
        let r = y.sqrt(); let de = if self.own { eta - self.eta0 } else { 0. }; let (a, c, e) = (d * y, d * r, d - 1.); let mut o = Slice { x0, v1: 0., s: Vec::with_capacity(self.sites.len()), top: 0., bot: 0. };
        for t in &self.sites { let (mut v0, mut s, mut ds) = (0., 0., 0.);
            for b in &t.b { let n = b.n; let mut u = [0.; 6]; let mut sign = 0; for i in 0..n { u[i] = r * b.p[i] + b.q[i]; sign += (b.sg[i] < 0.) as i32; } let mut l = [0.; 36]; let mut di = [0.; 6]; // l is unit lower triangular, di = 1/D
                for i in 0..n { for j in 0..=i { let mut m = a * b.hh[6 * i + j] + c * b.ha[6 * i + j] + x0 * u[i] * u[j]; if i == j { m += b.sg[i] + e * b.aa[i]; for k in 0..j { m -= l[6 * i + k] * l[6 * i + k] * di[k]; } sign -= (m < 0.) as i32; if m == 0. { return None; } di[i] = 1. / m; } else { for k in 0..j { m -= l[6 * i + k] * l[6 * j + k] * di[k]; } l[6 * i + j] = m; } } } // before division: l = L D
                if sign != 0 { return None; }
                let mut w = [0.; 6]; for i in 0..n { let mut x = u[i]; for k in 0..i { x -= l[6 * i + k] * di[k] * w[k]; } w[i] = x; s += x * x * di[i]; } for i in (0..n).rev() { let mut x = w[i]; for k in i + 1..n { x -= l[6 * k + i] * w[k]; } w[i] = x * di[i]; }
                let mut q = [0.; 6]; for j in 0..n { let mut z = [0.; 6]; z[j] = 1.; q[j] += di[j]; for i in j + 1..n { let mut x = 0.; for k in j..i { x -= l[6 * i + k] * di[k] * z[k]; } z[i] = x; q[j] += x * x * di[i]; } }
                for i in 0..n { let g = b.rate[i] + de * b.re[i]; v0 += g * (1. - b.sg[i] * q[i]); ds += b.sg[i] * g * w[i] * w[i]; } }
            let q = e * t.gz; if !(1. + q > 0.) { return None; } o.v1 += t.w * (v0 + self.spect * (t.rate + de * t.re) * q / (1. + q)); o.top = f64::max(o.top, s); o.bot = f64::min(o.bot, s); o.s.push((t.w, s, ds)); }
        Some(o)
    }
    /// V and dV/dX.
    pub(crate) fn v(s: &Slice, x: f64) -> (f64, f64) { let x = x - s.x0; let (mut v, mut d) = (0., 0.); for (w, s, ds) in &s.s { let e = 1. / (1. + x * s); v += w * x * ds * e; d += w * ds * e * e; } (s.v1 + v, d) }
    /// How many directions (the largest over the nodes) lose stability at Y l' = c without the terms with second derivatives of l. A function of m invariants lifts no more than m of them.
    pub fn lost(&self, d: f64, c: f64) -> i32 {
        let r = (c / d).sqrt(); self.sites.iter().map(|t| t.b.iter().map(|b| { let n = b.n; let mut a = [[0.; 6]; 6]; let mut k0 = 0; for i in 0..n { for j in 0..n { a[i][j] = c * b.hh[6 * i + j] + d * r * b.ha[6 * i + j] + if i == j { b.sg[i] + (d - 1.) * b.aa[i] } else { 0. }; } k0 -= (b.sg[i] < 0.) as i32; }
            for k in 0..n { k0 += (a[k][k] < 0.) as i32; for i in k + 1..n { let f = a[i][k] / a[k][k]; for j in k + 1..n { a[i][j] -= f * a[k][j]; } } } k0 }).sum()).max().unwrap()
    }
    /// X from V = want by Newton from guess inside the positivity region; the branch closest to guess (V need not be monotonic).
    fn solve(s: &Slice, want: f64, guess: f64) -> Result<f64, End> {
        let (lo, hi) = s.range(); let mut x = guess; for _ in 0..100 { let (v, d) = Self::v(s, x); let mut y = x - (v - want) / d; if !y.is_finite() { return Err(End::Turn); } if y <= lo { y = 0.5 * (x + lo); } if y >= hi { y = 0.5 * (x + hi); } if (y - x).abs() <= 1e-12 * (1. / s.top + y.abs()) { return Ok(y); } x = y; } Err(End::Turn)
    }
    /// X at given Y, l, l'.
    pub fn x(&self, y: f64, l: f64, d: f64, eta: f64, guess: f64) -> Result<f64, End> { let s = self.slice(y, d, guess, eta).ok_or(End::Wall)?; Self::solve(&s, 4. * l - (4. + eta) * y * d, guess) }
    /// Order Y: V = -eta Y, V/Y = c0 + c1 l_2 + eta (c2 + c3 l_2); returns c.
    fn first(&self) -> [f64; 4] { let y = 1e-7; let at = |l2: f64, e: f64| { let x = 2. * l2 * y; Self::v(&self.slice(y, 1. + x, 0., e).unwrap(), x).0 / y }; let (a, b, c, d) = (at(0., 0.), at(1., 0.), at(0., 1.), at(1., 1.)); [a, b - a, c - a, d - b - c + a] }
    /// eta at given l_2.
    pub fn eta(&self, l2: f64) -> f64 { let c = self.first(); -(c[0] + c[1] * l2) / (1. + c[2] + c[3] * l2) }
    /// Stage of the implicit scheme: X at which V(Y, l', X) = 4 l - (4 + eta) Y l', where l' = d0 + c X, l = l0 + c Y l'. Newton with an approximate derivative, then secants.
    /// Returns X, l', l and the relative distance of X to the lower boundary.
    fn stage(&self, y: f64, l0: f64, d0: f64, c: f64, eta: f64, guess: f64) -> Result<(f64, f64, f64, f64), End> {
        let mut x = guess; let mut old: Option<(f64, f64)> = None; let mut base = guess;
        for _ in 0..25 { let d = d0 + c * x; let l = l0 + c * y * d; let s = self.slice(y, d, base, eta).ok_or(End::Wall)?; let (lo, hi) = s.range(); if x <= lo { return Err(End::Down); } if x >= hi { return Err(End::Up); }
            let (v, dv) = Self::v(&s, x); let e = v - 4. * l + (4. + eta) * y * d; let g = match old { Some((x1, e1)) if x != x1 && e != e1 => (e - e1) / (x - x1), _ => dv + c * y * (4. + eta - 4. * c) }; let mut n = x - e / g; if !n.is_finite() { return Err(End::Turn); }
            if n <= lo { n = 0.5 * (x + lo); } if n >= hi { n = 0.5 * (x + hi); } if (n - x).abs() <= 1e-10 * (1. / s.top + n.abs()) { let d = d0 + c * n; return Ok((n, d, l0 + c * y * d, (n - lo) / (n.abs() + lo.abs()))); } old = Some((x, e)); base = x; x = n; }
        Err(End::Turn)
    }
    /// The largest Y l' at given l' up to which the Hessian can be kept positive by at least some X. Infinity means no obstruction up to Y l' = 1e6.
    /// X -> +oo lifts only the direction u, so the Hessian on u^perp is needed: the matrix bordered by the vector u has one more negative direction than that Hessian.
    pub fn cap(&self, d: f64) -> f64 {
        let ok = |c: f64| self.sites.iter().all(|t| 1. + (d - 1.) * t.gz > 0. && t.b.iter().all(|b| { let r = (c / d).sqrt(); let n = b.n; let mut u = [0.; 7]; for i in 0..n { u[i] = r * b.p[i] + b.q[i]; } let m = if u.iter().any(|x| x.abs() > 1e-9) { n + 1 } else { n }; let mut sign = (m > n) as i32; for g in &b.sg[..n] { sign += (*g < 0.) as i32; } let mut a = [[0.; 7]; 7];
            for i in 0..m { for j in 0..m { a[i][j] = if i < n && j < n { c * b.hh[6 * i + j] + d * r * b.ha[6 * i + j] + if i == j { b.sg[i] + (d - 1.) * b.aa[i] } else { 0. } } else if i == j { 0. } else { u[i.min(j)] }; } }
            for k in 0..m { sign -= (a[k][k] < 0.) as i32; for i in k + 1..m { let f = a[i][k] / a[k][k]; for j in k + 1..m { a[i][j] -= f * a[k][j]; } } } sign >= 0 }));
        let mut c = 1e-6; while ok(c) { c *= 1.1; if c > 1e6 { return f64::INFINITY; } } let (mut a, mut b) = (c / 1.1, c); for _ in 0..40 { let m = (a * b).sqrt(); if ok(m) { a = m } else { b = m } } a
    }
    /// Motion from y0 to ym in ln Y: L-stable diagonally implicit scheme of order 3 (Alexander) with an error estimate of order 2, tolerance tol.
    pub fn run(&self, l2: f64, y0: f64, ym: f64, tol: f64) -> Path { self.go(self.eta(l2), y0, [y0 + l2 * y0 * y0, 1. + 2. * l2 * y0], 2. * l2 * y0, ym, tol, (EDGE, f64::INFINITY)) }
    /// The same from the point y0 with data l, l' and a starting guess for X; stop - at what distance to the lower boundary and above what X/l' to stop.
    fn go(&self, eta: f64, y0: f64, mut u: [f64; 2], x0: f64, ym: f64, tol: f64, stop: (f64, f64)) -> Path {
        let mut t = y0.ln(); let mut h: f64 = 0.05; let mut last = End::Step; let mut p = vec![];
        const G: f64 = 0.435866521508459; let c2 = 0.5 * (1. + G); let b = [-(6. * G * G - 16. * G + 1.) / 4., (6. * G * G - 20. * G + 5.) / 4., G]; let e2 = (0.5 - G) / (c2 - G); let bh = [1. - e2, e2];
        let mut x = match self.x(y0, u[0], u[1], eta, x0) { Ok(x) => x, Err(end) => return Path { y: y0, l: u[0], d: u[1], x: 0., end, eta, p } }; p.push([y0, u[0], u[1], x]);
        while p.len() < 6000 { if t >= ym.ln() - 1e-12 { last = End::Far; break; } h = h.min(ym.ln() - t);
            let step = || -> Result<([f64; 2], f64, f64, f64), End> {
                let ys = [G, c2, 1.].map(|c| (t + c * h).exp()); let c = G * h; let a = self.stage(ys[0], u[0], u[1], c, eta, x)?; let k1 = [ys[0] * a.1, a.0];
                let w = c2 - G; let m = self.stage(ys[1], u[0] + h * w * k1[0], u[1] + h * w * k1[1], c, eta, a.0)?; let k2 = [ys[1] * m.1, m.0];
                let n = self.stage(ys[2], u[0] + h * (b[0] * k1[0] + b[1] * k2[0]), u[1] + h * (b[0] * k1[1] + b[1] * k2[1]), c, eta, m.0)?;
                let sc = [ys[2] * (1. + n.1.abs()) + n.2.abs(), 1. + n.1.abs()]; let v = [n.2, n.1]; let e = (0..2).map(|i| ((v[i] - u[i] - h * (bh[0] * k1[i] + bh[1] * k2[i])) / sc[i]).abs()).fold(0., f64::max); Ok((v, n.0, e, n.3)) };
            match step() { Ok((v, g, e, soft)) if e <= tol => { t += h; u = v; x = g; p.push([t.exp(), u[0], u[1], x]); h = (h * (0.9 * (tol / e.max(1e-300)).powf(1. / 3.)).min(2.)).min(0.3); if soft < stop.0 { last = End::Down; break; } if x > stop.1 * u[1] { last = End::Up; break; } } Ok((_, _, e, _)) => h *= (0.9 * (tol / e).powf(1. / 3.)).clamp(0.1, 0.8), Err(e) => { last = e; h *= 0.3; } }
            if h < 1e-8 { break; } }
        Path { y: t.exp(), l: u[0], d: u[1], x, end: last, eta, p }
    }
    /// Boundary of two types of breakdown between l2 = a and b by bisection: l2 and the path, until the neighbouring paths diverged.
    pub fn border(&self, a: f64, b: f64, y0: f64, tol: f64) -> Option<(f64, Vec<[f64; 4]>)> { self.halve(a, b, y0, tol, EARLY).or_else(|| self.halve(a, b, y0, tol, (EDGE, f64::INFINITY))) }
    fn halve(&self, a: f64, b: f64, y0: f64, tol: f64, stop: (f64, f64)) -> Option<(f64, Vec<[f64; 4]>)> {
        let run = |x: f64| self.go(self.eta(x), y0, [y0 + x * y0 * y0, 1. + 2. * x * y0], 2. * x * y0, 1e4, tol, stop); let up = |p: &Path| p.end == End::Turn || p.end == End::Up; let (mut a, mut b) = (a, b); let (mut pa, pb) = (run(a), run(b)); if up(&pa) == up(&pb) { return None; } let mut yb = pb.y; let mut wide = None; // Y of the end at width 1e-4: at a real boundary the paths diverge further and further as it narrows, at a false one (only the kind of breakdown changes) they do not
        for _ in 0..45 { let m = 0.5 * (a + b); let p = run(m); if up(&p) == up(&pa) { a = m; pa = p; } else { b = m; yb = p.y; } if (b - a).abs() < 1e-4 && wide.is_none() { wide = Some(pa.y.min(yb)); } } if pa.y.min(yb) < 1.5 * wide? { return None; } let end = 0.3 * pa.y.min(yb); Some((0.5 * (a + b), pa.p.into_iter().take_while(|u| u[0] < end).collect()))
    }
    /// Solution on the whole line at once: f = l/Y at n + 1 nodes in ln Y from y0 to ym, second differences, Newton. At zero f = 1 + l_2 Y, eta = eta(l_2); at the far end f ~ Y^(4/(4 + eta) - 1), that is, V is small compared with l.
    /// The start is l2 and the path (at least up to Y of order 0.1), beyond that it is continued by a power law.
    pub fn global(&self, l2: f64, path: &[[f64; 4]], y0: f64, ym: f64, n: usize) -> Option<Global> {
        let h = (ym / y0).ln() / n as f64; let ys: Vec<f64> = (0..=n).map(|i| y0 * (h * i as f64).exp()).collect(); let c1 = self.first(); let et = |l: f64| -(c1[0] + c1[1] * l) / (1. + c1[2] + c1[3] * l); let pw = |l: f64| 4. / (4. + et(l)) - 1.; let last = path.last()?; let mut j = 0;
        let mut u: Vec<f64> = ys.iter().map(|&y| if y >= last[0] { last[1] / last[0] * (y / last[0]).powf(pw(l2)) } else if y <= path[0][0] { 1. + l2 * y } else { while path[j + 1][0] < y { j += 1; } let (a, b) = (path[j], path[j + 1]); let t = (y / a[0]).ln() / (b[0] / a[0]).ln(); (1. - t) * a[1] / a[0] + t * b[1] / b[0] }).collect(); u[0] = l2; // u[0] is l_2, u[1] is not an unknown: it equals 1 + l_2 Y_1
        // at node i: f, l', X, residual (4 f - (4 + eta) l' - V/Y) and its derivatives with respect to l', X, eta
        let eval = |u: &[f64], der: bool| -> Option<(Vec<[f64; 3]>, Vec<[f64; 4]>)> { let l2 = u[0]; let eta = et(l2); let f = |i: usize| if i < 2 { 1. + l2 * ys[i] } else if i > n { u[n] * (h * pw(l2)).exp() } else { u[i] }; let (mut a, mut b) = (vec![[0.; 3]; n + 1], vec![[0.; 4]; n + 1]);
            for i in 1..=n { let (m, c, p) = (f(i - 1), f(i), f(i + 1)); let ft = (p - m) / (2. * h); let (d, x) = (c + ft, ft + (p - 2. * c + m) / (h * h)); let y = ys[i]; let s = self.slice(y, d, x, eta)?; let r = |v: f64, d: f64, eta: f64| 4. * c - (4. + eta) * d - v / y; let (v, vx) = Self::v(&s, x); a[i] = [c, d, x]; b[i][0] = r(v, d, eta);
                if der { let q = 1e-6 * d; let v1 = Self::v(&self.slice(y, d + q, x, eta)?, x).0; let v2 = if self.own { Self::v(&self.slice(y, d, x, eta + 1.)?, x).0 } else { v }; b[i][1] = (r(v1, d + q, eta) - b[i][0]) / q; b[i][2] = -vx / y; b[i][3] = r(v2, d, eta + 1.) - b[i][0]; } } Some((a, b)) };
        let norm = |b: &[[f64; 4]]| b.iter().map(|x| x[0].abs()).fold(0., f64::max); let mut now = eval(&u, true)?; let mut left = 40;
        while norm(&now.1) > 3e-9 { left -= 1; if left == 0 { return None; }
            // rows 1..n, columns: l_2 and f_2..f_n; tridiagonal matrix with the l_2 column - elimination from the far end
            let l2 = u[0]; let e1 = -(c1[1] + c1[3] * et(l2)) / (1. + c1[2] + c1[3] * l2); let g = (h * pw(l2)).exp(); let dg = -4. / (4. + et(l2)).powi(2) * e1 * h * g; let mut c: Vec<[f64; 5]> = vec![[0.; 5]; n + 1]; // at f_{i-1}, f_i, f_{i+1}, l_2, -residual
            for i in 1..=n { let [r, rd, rx, re] = now.1[i]; let (p, m) = (rd / (2. * h) + rx * (0.5 / h + 1. / (h * h)), -rd / (2. * h) + rx * (-0.5 / h + 1. / (h * h))); c[i] = [m, 4. + rd - 2. * rx / (h * h), p, re * e1, -r]; if i == n { let q = c[i][2]; c[i][1] += q * g; c[i][3] += q * u[n] * dg; c[i][2] = 0.; } if i == 2 { c[i][3] += c[i][0] * ys[1]; c[i][0] = 0.; } if i == 1 { c[i][3] += c[i][0] * ys[0] + c[i][1] * ys[1]; c[i][0] = 0.; c[i][1] = 0.; } }
            for i in (2..=n).rev() { let q = c[i - 1][2] / c[i][1]; let w = c[i]; c[i - 1][1] -= q * w[0]; c[i - 1][3] -= q * w[3]; c[i - 1][4] -= q * w[4]; } let mut du = vec![0.; n + 1]; du[0] = c[1][4] / c[1][3]; for i in 2..=n { du[i] = (c[i][4] - c[i][3] * du[0] - if i > 2 { c[i][0] * du[i - 1] } else { 0. }) / c[i][1]; }
            let mut t = 1.; loop { let v: Vec<f64> = u.iter().zip(&du).map(|(a, b)| a + t * b).collect(); if let Some(e) = eval(&v, false) { if norm(&e.1) < norm(&now.1) * (1. - 0.2 * t) || (t == 1. && norm(&e.1) < 1e-8) { u = v; break; } } t *= 0.5; if t < 1e-6 { return None; } } now = eval(&u, true)?; }
        Some(Global { l2: u[0], eta: et(u[0]), p: (1..=n).map(|i| { let [f, d, x] = now.0[i]; [ys[i], f * ys[i], d, x] }).collect(), err: norm(&now.1) })
    }
}
/// Solution from zero to infinity: l_2, eta, path [Y, l, l', X], remainder of the residual.
pub struct Global { pub l2: f64, pub eta: f64, pub p: Vec<[f64; 4]>, pub err: f64 }

#[cfg(test)]
mod tests {
    use super::*; use crate::field::trsolve; use crate::*;
    fn point() -> &'static Point { static P: std::sync::OnceLock<Vec<Point>> = std::sync::OnceLock::new(); &P.get_or_init(points)[3] }
    /// V from the dense 9 x 9 matrix without splitting into blocks and without a reference point.
    fn dense(f: &Field, y: f64, d: f64, x: f64) -> f64 {
        let r = y.sqrt(); f.nodes.iter().map(|n| { let br = |i: usize| if i < 5 { 0 } else if i < 6 { 1 } else { 2 }; let mut a = [(0., 0.); 81]; let mut b = a;
            for i in 0..9 { for j in 0..9 { let u = |i: usize| if i < 6 { r * n.gh[i] } else { n.ga[i - 6] }; let h = x * u(i) * u(j) + match (i < 6, j < 6) { (true, true) => d * y * n.hh[i][j], (false, false) => (i == j) as i32 as f64 * (d - 1.) * n.z, (true, false) => d * r * n.ha[i][j - 6], _ => d * r * n.ha[j][i - 6] }; a[9 * i + j] = ((i == j) as i32 as f64 + n.g[br(i)] * h, 0.); b[9 * i + j] = (n.gt[br(i)] * h, 0.); } }
            let q = (d - 1.) * n.z; 0.5 * n.w * (trsolve(&mut a, &mut b).0 + f.spect * n.gt[2] * q / (1. + n.g[2] * q)) }).sum()
    }
    #[test]
    fn kernel() { // blocks against the dense matrix, different reference points and backgrounds
        let p = point(); for (kap, y, d, x) in [(0., 3e-3, 1.1, 0.2), (0.5, 8e-3, 0.9, -0.05), (1., 2., 1.6, 0.1), (1., 50., 2.4, 0.3)] { let f = Field::new(p, kap, 1, 16, SM[1]); let o = Ode::new(&f, p.eta[2], false, kap == 1.); let w = dense(&f, y, d, x); for x0 in [x, x + 0.03] { let v = Ode::v(&o.slice(y, d, x0, 0.).unwrap(), x).0; assert!((v / w - 1.).abs() < 1e-8, "{kap} {y} {x0}: {v} {w}"); } }
    }
    #[test]
    fn series() { // against the series from field: eta and the solution at small Y
        let p = point(); for kap in [0., 1.] { let f = Field::new(p, kap, 1, 16, SM[1]); let o = Ode::new(&f, p.eta[2], false, kap == 1.); let rho = 1e-3; let b = f.base(5, rho); let (l, eta) = f.chain(2., 5, rho, 1., &b); assert!((o.eta(2.) - eta).abs() < 1e-5 * eta.abs(), "{} {eta}", o.eta(2.));
            let r = o.run(2., 1e-6, 4e-4, 1e-8); let y = r.y; let (mut v, mut d) = (y, 1.); for (i, c) in l.iter().enumerate() { let e = i as i32 + 2; v += c * y.powi(e); d += e as f64 * c * y.powi(e - 1); } assert!(r.end == End::Far && (r.l - v).abs() < 1e-7 * y && (r.d - d).abs() < 1e-6, "{kap}: {} {v}, {} {d}, l3 {}", r.l, r.d, l[1]); }
    }
    #[test]
    fn everywhere() { // solution on the whole line: shooting and Newton agree, the grid converged, power-law growth
        let p = point(); let f = Field::new(p, 1., 1, 16, SM[1]); let o = Ode::new(&f, p.eta[2], true, true); let (l2, q) = o.border(0., 10., 1e-5, 1e-5).unwrap(); let g = [100, 200].map(|n| o.global(l2, &q, 1e-5, 1e4, n).unwrap()); assert!((g[0].l2 - g[1].l2).abs() < 1e-3 && (g[1].l2 - l2).abs() < 1e-3, "{l2} {} {}", g[0].l2, g[1].l2);
        let e = g[1].p.last().unwrap(); assert!((e[3] / e[2] - 4. / (4. + g[1].eta) + 1.).abs() < 5e-3); for u in g[1].p.iter().step_by(20) { let w = 4. * u[1] - (4. + g[1].eta) * u[0] * u[2]; let v = Ode::v(&o.slice(u[0], u[2], u[3], g[1].eta).unwrap(), u[3]).0; assert!((v - w).abs() < 1e-8 * u[0]); }
    }
    #[test]
    fn bound() { // field limit: just beyond it no X helps, before it one does; on the self-dual background there is no limit
        let p = point(); let o = |kap: f64| Ode::new(&Field::new(p, kap, 1, 16, SM[1]), p.eta[2], false, kap == 1.); let m = o(0.); let c = m.cap(1.); let any = |c: f64| (-400..400).any(|k: i32| m.slice(c, 1., k.signum() as f64 * 1.05f64.powi(k.abs()) * 1e-3, 0.).is_some()); assert!(any(0.98 * c) && !any(1.02 * c) && !any(10. * c), "{c}"); assert!(o(1.).cap(1.).is_infinite() && o(1.).lost(1., 1e3) == 0 && m.lost(1., 1e-4) == 0 && m.lost(1., 1.) > 1);
    }
}
