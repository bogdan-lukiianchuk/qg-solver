//! Several tasks in one run: the tables are built once, tasks go simultaneously, their engine calls are collected into common passes.
//! A pass reads 5 GB of tables regardless of the number of states, so 40 states cost less than two single ones.
use crate::{engine::*, flow::Const, tables::Set};
use std::{cell::RefCell, collections::HashMap, io::Write, path::PathBuf, sync::{Condvar, Mutex}, time::{Duration, Instant}};

/// Collector: each participant waits in submit, a pass starts when all live participants are waiting or the wait time has expired.
pub struct Hub<Q, A> { m: Mutex<Shared<Q, A>>, cv: Condvar, wait: Duration }
struct Shared<Q, A> { live: usize, id: usize, q: Vec<(usize, Q)>, done: HashMap<usize, Option<A>>, busy: bool, since: Instant, runs: usize }
impl<Q, A> Hub<Q, A> {
    pub fn new(wait: Duration) -> Hub<Q, A> { Hub { m: Mutex::new(Shared { live: 0, id: 0, q: vec![], done: HashMap::new(), busy: false, since: Instant::now(), runs: 0 }), cv: Condvar::new(), wait } }
    pub fn runs(&self) -> usize { self.m.lock().unwrap().runs }
    /// Total requests: their ratio to runs is the average filling of a pass.
    pub fn asked(&self) -> usize { self.m.lock().unwrap().id }
    /// A new participant; drops out when the returned value is destroyed (including on a task panic).
    pub fn join(&self) -> Member<'_, Q, A> { self.m.lock().unwrap().live += 1; Member(self) }
    /// Answer to request q; run computes all collected requests at once, the answers are in the same order.
    pub fn submit(&self, q: Q, run: impl Fn(Vec<Q>) -> Vec<A>) -> A {
        let mut s = self.m.lock().unwrap();
        let id = s.id; s.id += 1;
        if s.q.is_empty() { s.since = Instant::now(); }
        s.q.push((id, q));
        self.cv.notify_all();
        loop {
            if let Some(a) = s.done.remove(&id) { drop(s); return a.expect("common engine pass failed"); }   // the lock is released before the panic
            if s.busy || s.q.is_empty() { s = self.cv.wait(s).unwrap(); continue; }
            let left = self.wait.saturating_sub(s.since.elapsed());
            if s.q.len() < s.live && !left.is_zero() { s = self.cv.wait_timeout(s, left).unwrap().0; continue; }
            let (ids, qs): (Vec<usize>, Vec<Q>) = s.q.drain(..).unzip();
            s.busy = true;
            drop(s);
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run(qs)));   // otherwise the others would wait forever
            s = self.m.lock().unwrap();
            s.busy = false; s.runs += 1; s.since = Instant::now();
            match r { Ok(a) => { assert_eq!(a.len(), ids.len()); s.done.extend(ids.into_iter().zip(a.into_iter().map(Some))); } Err(_) => s.done.extend(ids.into_iter().map(|i| (i, None))) }
            self.cv.notify_all();
        }
    }
}
pub struct Member<'a, Q, A>(&'a Hub<Q, A>);
impl<Q, A> Drop for Member<'_, Q, A> { fn drop(&mut self) { if let Ok(mut s) = self.0.m.lock() { s.live -= 1; } self.0.cv.notify_all(); } }

thread_local! { static OUT: RefCell<Option<Box<dyn Write>>> = const { RefCell::new(None) }; }
/// println! of the whole program leads here: into the file of the current task or into ordinary output.
pub fn say(a: std::fmt::Arguments) { OUT.with_borrow_mut(|o| match o { Some(f) => { writeln!(f, "{a}").unwrap(); f.flush().unwrap(); } None => std::println!("{a}") }) }

/// Task step: a command with parameters and an output file.
#[derive(Debug, PartialEq)]
pub struct Step { a: Vec<String>, out: Option<String> }
/// List: a line is a task, steps within a line separated by && go one after another, "> file" - where to write the step output, # - comment.
pub fn parse(s: &str) -> Result<Vec<Vec<Step>>, String> {
    let mut o = vec![]; let mut files: Vec<(String, usize)> = vec![];
    for (n, l) in s.lines().enumerate() {
        let l = l.split('#').next().unwrap().trim();
        if l.is_empty() { continue; }
        let mut v = vec![];
        for p in l.split("&&") {
            let err = |m: &str| format!("line {}: {m}: {}", n + 1, p.trim());
            let mut a: Vec<String> = p.split_whitespace().map(|x| x.to_string()).collect();
            let out = match a.iter().position(|x| x.starts_with('>')) { None => None, Some(i) => { let t: Vec<String> = a.drain(i..).collect(); let f = t.concat()[1..].to_string(); if t.len() > 2 || f.is_empty() || f.starts_with('>') { return Err(err("after > one file at the end of the step is needed")); } Some(f) } };
            if a.len() < 2 { return Err(err("a command and a table folder are needed")); }
            if !["point", "run", "proj", "ray", "flux", "asym"].contains(&a[0].as_str()) { return Err(err("such a command cannot be in the list")); }
            if a.windows(2).any(|w| w[0] == "--cases" && w[1] == "-") { return Err(err("--cases - reads the common input")); }
            // two simultaneous steps must not write to one file, including the default file
            let to = match a.iter().position(|x| x == "--out") { Some(i) => a.get(i + 1).cloned().unwrap_or_default(), None => format!("default --out of {}", a[0]) };
            for f in out.iter().cloned().chain((a[0] != "asym").then_some(to)) { if files.iter().any(|x| x.0 == f && x.1 != n) { return Err(err(&format!("{f} is already used by another task"))); } files.push((f, n)); }
            v.push(Step { a, out });
        }
        o.push(v);
    }
    Ok(o)
}
/// Everything on which the tables depend.
fn key(k: &Const) -> Vec<u64> { ["PS", "B", "REG"].iter().flat_map(|n| k.g(n).iter().map(|x| x.to_bits()).chain([u64::MAX])).chain([k.xs().to_bits()]).collect() }
fn load(a: &[String], opt: Opt) -> Const { let mut k = Const::load(&PathBuf::from(&a[1]).join("const.txt")); k.skip = opt(a, "--skip", "0").parse().unwrap(); k }
type Opt = fn(&[String], &str, &str) -> String;
/// many <list or -> --raw <kernels> [--threads 12]. Tasks with different regulator or gauge go in groups: each group has its own tables. Returns whether all tasks reached the end.
pub fn many(a: &[String], opt: Opt, step: fn(&mut Const, &Engine, &[String])) -> bool {
    let (raw, nt) = (opt(a, "--raw", ""), opt(a, "--threads", "12").parse::<usize>().unwrap());
    assert!(!raw.is_empty(), "many: --raw is needed");
    let list = if a[1] == "-" { std::io::read_to_string(std::io::stdin()).unwrap() } else { std::fs::read_to_string(&a[1]).unwrap_or_else(|e| panic!("{}: {e}", a[1])) };
    let tasks = parse(&list).unwrap_or_else(|e| panic!("{e}"));
    let mut groups: Vec<(Vec<u64>, Vec<usize>)> = vec![];
    for (i, t) in tasks.iter().enumerate() { let q = key(&load(&t[0].a, opt)); match groups.iter_mut().find(|g| g.0 == q) { Some(g) => g.1.push(i), None => groups.push((q, vec![i])) } }
    let all = Instant::now(); let mut good = 0;
    for (q, g) in &groups {
        let k = load(&tasks[g[0]][0].a, opt); let t = Instant::now(); let b = k.g("B")[0];
        let mut e = Engine::build(&PathBuf::from(&raw), &k, &Set::new(b, k.g("REG")), nt);
        e.hub = Some(Hub::new(Duration::from_millis(50)));
        eprintln!("tables: {:.1} GB in {:.1} s; threads {nt}, tasks {}", e.bytes() as f64 / 1e9, t.elapsed().as_secs_f64(), g.len());
        let e = &e; let hub = e.hub.as_ref().unwrap();
        let mem: Vec<_> = g.iter().map(|_| hub.join()).collect();   // before the launch: the first pass waits for all
        good += std::thread::scope(|sc| {
            let h: Vec<_> = g.iter().zip(mem).map(|(&i, m)| { let t = &tasks[i]; sc.spawn(move || {
                let _m = m; let t0 = Instant::now();
                for (n, s) in t.iter().enumerate() {
                    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        if let Some(f) = &s.out { let f = std::fs::File::create(f).unwrap_or_else(|e| panic!("{f}: {e}")); OUT.set(Some(Box::new(std::io::BufWriter::new(f)))); }
                        let mut k = load(&s.a, opt);
                        assert!(key(&k) == *q, "the step has a different regulator or gauge than the start of the line");
                        step(&mut k, e, &s.a);
                    }));
                    OUT.set(None);
                    if r.is_err() { eprintln!("task {} ({} {}), step {}: error, see above", i + 1, s.a[0], s.a[1], n + 1); return false; }
                }
                eprintln!("task {} ready in {:.1} s", i + 1, t0.elapsed().as_secs_f64()); true
            }) }).collect();
            h.into_iter().map(|h| h.join().unwrap_or(false) as usize).sum::<usize>()
        });
        eprintln!("common passes {}", hub.runs());
    }
    eprintln!("tasks done {good} of {}, {:.1} s", tasks.len(), all.elapsed().as_secs_f64());
    good == tasks.len()
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Participants make different numbers of requests: the answers are correct, there are as many passes as requests of the longest one, a dropped one holds nobody.
    #[test]
    fn hub_batches() {
        let h: Hub<u64, u64> = Hub::new(Duration::from_secs(20)); let t = Instant::now();
        let mem: Vec<_> = (0..5).map(|_| h.join()).collect();
        std::thread::scope(|s| for (i, m) in mem.into_iter().enumerate() { let h = &h; s.spawn(move || { let _m = m; for n in 0..3 + 2 * i as u64 { let x = 100 * i as u64 + n; assert_eq!(h.submit(x, |q| q.iter().map(|x| x * x + 1).collect()), x * x + 1); } }); });
        assert_eq!(h.runs(), 11); assert!(t.elapsed().as_secs() < 10);
    }
    /// One computing for long between requests holds the others no longer than wait; a failed task and a failed pass likewise.
    #[test]
    fn hub_never_hangs() {
        let h: Hub<u64, u64> = Hub::new(Duration::from_millis(20)); let id = |q: Vec<u64>| q;
        let mem: Vec<_> = (0..3).map(|_| h.join()).collect(); let mut mem = mem.into_iter(); let (a, b, c) = (mem.next().unwrap(), mem.next().unwrap(), mem.next().unwrap());
        let quiet = std::panic::take_hook(); std::panic::set_hook(Box::new(|_| {}));
        let (quick, died) = std::thread::scope(|s| {
            let slow = s.spawn(|| { let _m = a; std::thread::sleep(Duration::from_millis(1500)); h.submit(1, id) });
            let dead = s.spawn(|| { let _m = b; if h.submit(2, id) == 2 { panic!("task"); } });
            let fast = s.spawn(|| { let _m = c; let t = Instant::now(); for i in 0..5 { assert_eq!(h.submit(i, id), i); } t.elapsed() });
            let r = (fast.join().unwrap(), dead.join().is_err()); assert_eq!(slow.join().unwrap(), 1); r
        });
        assert!(died && quick < Duration::from_millis(1200), "{quick:?}");
        let _m = h.join(); assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| h.submit(1, |_| panic!("pass")))).is_err());
        std::panic::set_hook(quiet); assert_eq!(h.submit(7, id), 7);
    }
    #[test]
    fn list() {
        let t = parse("# header\n point K --out A > a.txt && run A --mat p0 >b.txt # tail\n\nproj K --ang 210\n").unwrap();
        let s = |a: &str, o: Option<&str>| Step { a: a.split(' ').map(|x| x.into()).collect(), out: o.map(|x| x.into()) };
        assert_eq!(t, vec![vec![s("point K --out A", Some("a.txt")), s("run A --mat p0", Some("b.txt"))], vec![s("proj K --ang 210", None)]]);
        for bad in ["bench K", "run", "run K > a b", "run K >", "run K >> a", "run K && ", "flux K --cases -", "run K\nrun M", "run K --out a > x\nrun K --out b > x", "proj K --out a\nray K --out a"] { assert!(parse(bad).is_err(), "{bad}"); }
    }
}
