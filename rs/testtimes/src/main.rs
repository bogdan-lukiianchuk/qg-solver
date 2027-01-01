//! Test times: timing and comparison with the table rs/test-times.tsv. Run from the repository root:
//!   cargo run -q --release --manifest-path rs/testtimes/Cargo.toml -- [crates] [options]
//! Options:
//!   --features nodal,lr   another build (QG_NP, QG_NB, QG_DROP from the environment are also part of its name)
//!   --filter hh::         only tests with hh:: in their name
//!   --skip ward           without tests that have ward in their name
//!   --jobs 4              4 tests at once (usually 4, with --each 1); inside a test there are up to 4 threads
//!   --each                time each test separately
//!   --write               record new tests and the new time of changed ones
//! Without crates - all crates in rs/; nested ones are named by path: folder/crate.
//!
//! Usually a crate is run once as a whole, and the time of a test is from its start to finish by wall time. It is approximate: it depends on the load and on who builds the common table.
//! A test that grew against the same recorded time, and a new test, are timed in a separate process. This timing decides: CPU time does not depend on the number of threads and depends weakly on outside load.
//! A common table is included in the CPU time of each of its tests, so the sum is larger than for cargo test. With --filter, --skip and --each all tests are timed separately.
//! On Windows and Linux everything runs on 4 logical cores so that times are compared under the same conditions; comparisons started together take different cores. macOS does not allow this, there all cores are used.
//! The table was recorded on one computer. On another one record it anew first: --write.
//! Tests marked ignore are not timed. Tests longer than 10 s of wall time are listed but not counted as an error.
//! Exit code 1 - there are slow or failed tests, or a crate did not build.
use std::{collections::BTreeMap, path::{Path, PathBuf}, process::{Command, Stdio}, sync::{atomic::{AtomicUsize, Ordering}, mpsc}, time::Instant};

const HEAD: &str = "crate\tbuild\ttest\tCPU, s\tin the run, s";
/// A new test must explain this many seconds of CPU time (about 10 s on 4 threads).
const LONG: f64 = 40.;
/// A test may run this many seconds of wall time without questions.
const WALL: f64 = 10.;
/// The comparison runs on this many logical cores, and this many tests at once in the common run when recording.
const CORES: usize = 4;
/// (crate, build, target/test) -> (CPU time in a separate process, start-to-finish time in the common run)
type Table = BTreeMap<[String; 3], (f64, f64)>;

/// Twice as long as recorded and noticeable against the noise of short tests.
fn slow(old: f64, new: f64) -> bool { new > (2. * old).max(old + 0.3) }

fn parse(s: &str) -> Table {
    s.lines().skip(1).filter(|l| !l.is_empty()).map(|l| {
        let v: Vec<&str> = l.split('\t').collect();
        assert!(v.len() == 5, "table line does not have five columns: {l}");
        let num = |i: usize| v[i].parse().unwrap_or_else(|_| panic!("not a number in the table: {l}"));
        ([v[0], v[1], v[2]].map(String::from), (num(3), num(4)))
    }).collect()
}
fn print(t: &Table) -> String { t.iter().fold(format!("{HEAD}\n"), |s, (k, (c, w))| s + &format!("{}\t{c:.2}\t{w:.2}\n", k.join("\t"))) }

#[derive(Default)]
struct Args { crates: Vec<String>, features: String, filter: String, skip: String, jobs: usize, each: bool, write: bool }
impl Args {
    fn parse(a: impl Iterator<Item = String>) -> Result<Args, String> {
        let mut o = Args::default(); let mut a = a;
        while let Some(k) = a.next() {
            let mut val = || a.next().ok_or(format!("{k}: no value"));
            match k.as_str() {
                "--features" => o.features = val()?,
                "--filter" => o.filter = val()?,
                "--skip" => o.skip = val()?,
                "--jobs" => o.jobs = val()?.parse().ok().filter(|n| *n > 0).ok_or("--jobs: an integer greater than zero is needed")?,
                "--each" => o.each = true,
                "--write" => o.write = true,
                _ if k.starts_with('-') => return Err(format!("unknown option {k}")),
                _ => o.crates.push(k.replace('\\', "/").trim_end_matches('/').to_string()),
            }
        }
        o.each |= !o.filter.is_empty() || !o.skip.is_empty();      // in a partial run the common tables are built by other tests
        if o.jobs == 0 { o.jobs = if o.each { 1 } else { 4 }; }
        if o.write && !o.each && o.jobs != CORES { return Err(format!("--write: the time in the common run is recorded with --jobs {CORES}")); }
        Ok(o)
    }
    fn want(&self, test: &str) -> bool { test.contains(&self.filter) && (self.skip.is_empty() || !test.contains(&self.skip)) }
}

/// Wait for a process: whether it succeeded and its CPU time, s.
#[cfg(windows)]
fn finish(p: &mut std::process::Child) -> (bool, f64) {
    use std::os::windows::io::AsRawHandle;
    #[link(name = "kernel32")]
    extern "system" { fn GetProcessTimes(h: *mut std::ffi::c_void, made: *mut u64, exit: *mut u64, kernel: *mut u64, user: *mut u64) -> i32; }
    let st = p.wait().unwrap(); let mut t = [[0u32; 2]; 4];      // FILETIME: low and high halves, unit 100 ns
    let [a, b, c, d] = &mut t;
    // SAFETY: the handle is alive while Child is alive; FILETIME is two u32 in a row, like [u32; 2]
    let ok = unsafe { GetProcessTimes(p.as_raw_handle(), a.as_mut_ptr().cast(), b.as_mut_ptr().cast(), c.as_mut_ptr().cast(), d.as_mut_ptr().cast()) };
    assert!(ok != 0, "GetProcessTimes: {}", std::io::Error::last_os_error());
    (st.success(), t[2..].iter().map(|x| ((x[1] as u64) << 32 | x[0] as u64) as f64 / 1e7).sum())
}
/// The same on Linux and macOS. wait4 gives the time of exactly this process and of its own finished children; Child must not be waited for anywhere else.
#[cfg(all(unix, target_pointer_width = "64", target_endian = "little"))]
fn finish(p: &mut std::process::Child) -> (bool, f64) {
    use std::os::unix::process::ExitStatusExt;
    extern "C" { fn wait4(pid: i32, status: *mut i32, options: i32, usage: *mut i64) -> i32; }
    let pid = p.id() as i32; let mut st = 0; let mut u = [0i64; 32];      // rusage is 18 words: user and system time (seconds, microseconds), then 14 counters
    // SAFETY: the process is our child and has not been waited for, the buffer is larger than rusage
    while unsafe { wait4(pid, &mut st, 0, u.as_mut_ptr()) } != pid { let e = std::io::Error::last_os_error(); assert!(e.kind() == std::io::ErrorKind::Interrupted, "wait4: {e}"); }
    let time = |i: usize| u[i] as f64 + u[i + 1] as i32 as f64 / 1e6;     // on macOS microseconds are 32 bits with padding
    (std::process::ExitStatus::from_raw(st).success(), time(0) + time(2))
}

/// Pin ourselves and future child processes to CORES cores not used by another comparison. Occupancy is a lock on a file, released when the process ends; if all are busy, the cores are shared with the last one. Where cores cannot be pinned (macOS), the run goes on all cores and the times depend more on the load.
fn pin() -> Option<std::fs::File> {
    let free = cores(); let n = std::thread::available_parallelism().unwrap().get().min(free.len()); if n <= CORES { return None; } let last = n / CORES - 1;
    let (i, lock) = (0..=last).find_map(|i| { let f = std::fs::File::create(std::env::temp_dir().join(format!("qg-test-cores-{i}.lock"))).unwrap(); f.try_lock().is_ok().then_some((i, Some(f))) }).unwrap_or((last, None));
    hold(&free[i * CORES..(i + 1) * CORES]); lock
}
/// Numbers of the cores that can be chosen; empty - no pinning here.
#[cfg(windows)]
fn cores() -> Vec<usize> { (0..usize::BITS as usize).collect() }
#[cfg(windows)]
fn hold(c: &[usize]) {
    #[link(name = "kernel32")]
    extern "system" { fn GetCurrentProcess() -> *mut std::ffi::c_void; fn SetProcessAffinityMask(h: *mut std::ffi::c_void, mask: usize) -> i32; }
    // SAFETY: the pseudo-handle of our own process is always valid
    assert!(unsafe { SetProcessAffinityMask(GetCurrentProcess(), c.iter().map(|i| 1 << i).sum()) } != 0, "SetProcessAffinityMask: {}", std::io::Error::last_os_error());
}
/// Set of cores of the kernel: one bit per core, 1024 as in glibc.
#[cfg(target_os = "linux")]
type Mask = [u64; 16];
#[cfg(target_os = "linux")]
extern "C" { fn sched_getaffinity(pid: i32, size: usize, mask: *mut Mask) -> i32; fn sched_setaffinity(pid: i32, size: usize, mask: *const Mask) -> i32; }
#[cfg(target_os = "linux")]
fn cores() -> Vec<usize> {
    let mut m: Mask = [0; 16];
    // SAFETY: the kernel writes no more than the size given; 0 - this thread. An error (more than 1024 cores) means no pinning
    if unsafe { sched_getaffinity(0, size_of::<Mask>(), &mut m) } != 0 { return vec![]; } (0..1024).filter(|i| m[i / 64] >> (i % 64) & 1 == 1).collect()
}
/// Called before any thread is started: threads and child processes inherit the set.
#[cfg(target_os = "linux")]
fn hold(c: &[usize]) {
    let mut m: Mask = [0; 16]; for i in c { m[i / 64] |= 1 << (i % 64); }
    // SAFETY: the kernel only reads the mask, of exactly this size
    assert!(unsafe { sched_setaffinity(0, size_of::<Mask>(), &m) } == 0, "sched_setaffinity: {}", std::io::Error::last_os_error());
}
#[cfg(not(any(windows, target_os = "linux")))]
fn cores() -> Vec<usize> { vec![] }
#[cfg(not(any(windows, target_os = "linux")))]
fn hold(_: &[usize]) {}

struct Run { ok: bool, cpu: f64, wall: f64, out: String }
fn run(exe: &Path, test: &str, dir: &Path) -> Run {
    let t = Instant::now();
    let mut p = Command::new(exe).args([test, "--exact", "--test-threads", "1"]).current_dir(dir).stdin(Stdio::null()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap_or_else(|e| panic!("{}: {e}", exe.display()));
    let (mut so, mut se) = (p.stdout.take().unwrap(), p.stderr.take().unwrap());
    let read = |r: &mut dyn std::io::Read| { let mut b = vec![]; r.read_to_end(&mut b).unwrap(); String::from_utf8_lossy(&b).into_owned() };
    // both streams are read at once: a full buffer of one would stop the test
    let (e, o) = std::thread::scope(|s| { let h = s.spawn(move || read(&mut se)); let o = read(&mut so); (h.join().unwrap(), o) });
    let (ok, cpu) = finish(&mut p);
    Run { ok: ok && o.contains("1 passed"), cpu, wall: t.elapsed().as_secs_f64(), out: o + &e }
}
/// A second timing filters out a random disturbance; worse means the test was slower than recorded by the first one.
fn measure(exe: &Path, test: &str, dir: &Path, worse: &dyn Fn(&Run) -> bool) -> Run {
    let a = run(exe, test, dir);
    if !a.ok || !worse(&a) { return a; }
    let b = run(exe, test, dir);
    Run { cpu: a.cpu.min(b.cpu), wall: a.wall.min(b.wall), ..b }
}

/// A test finished in the common run: name, whether it passed (ignore counts as passed), seconds from the start of the run.
type End = (String, bool, f64);
fn end(line: &str) -> Option<(String, bool)> {
    let (name, how) = line.trim_end().strip_prefix("test ")?.rsplit_once(" ... ")?;
    let ok = match how { "ok" => true, "FAILED" => false, h if h.starts_with("ignored") => true, _ => return None };
    Some((name.strip_suffix(" - should panic").unwrap_or(name).to_string(), ok))
}
/// Time of tests from start to finish. libtest writes only the finish, but takes tests in list order: the first jobs start at once, then the k-th one at finish number k - jobs.
fn spans(order: &[String], ends: &[End], jobs: usize) -> BTreeMap<String, f64> {
    let at: BTreeMap<&str, f64> = ends.iter().map(|e| (e.0.as_str(), e.2)).collect();
    order.iter().enumerate().filter_map(|(k, t)| { let from = if k < jobs { 0. } else { ends.get(k - jobs)?.2 }; Some((t.clone(), at.get(t.as_str())? - from)) }).collect()
}
struct Whole { ok: bool, cpu: f64, wall: f64, ends: Vec<End>, out: String, err: String }
/// What a test that failed in the common run printed.
fn words<'a>(out: &'a str, test: &str) -> &'a str { let Some((_, s)) = out.split_once(&format!("---- {test} stdout ----")) else { return "" }; let n = ["\n---- ", "\nfailures:"].iter().filter_map(|e| s.find(e)).min().unwrap_or(s.len()); s[..n].trim() }
/// Tests that were running when the run broke off.
fn hung<'a>(order: &'a [String], ends: &[End], jobs: usize) -> Vec<&'a str> { order.iter().take(ends.len() + jobs).filter(|t| !ends.iter().any(|e| e.0 == **t)).map(|t| t.as_str()).collect() }
/// Common run of a program: jobs tests at once.
fn whole(exe: &Path, dir: &Path, jobs: usize, more: &[&str]) -> Whole {
    use std::io::{BufRead, Read};
    let t = Instant::now();
    let mut p = Command::new(exe).args(["--test-threads", &jobs.to_string(), "--color", "never"]).args(more).current_dir(dir).stdin(Stdio::null()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap_or_else(|e| panic!("{}: {e}", exe.display()));
    let (so, mut se) = (p.stdout.take().unwrap(), p.stderr.take().unwrap());
    let ((ends, out), err) = std::thread::scope(|s| {
        let h = s.spawn(move || { let mut b = vec![]; se.read_to_end(&mut b).unwrap(); String::from_utf8_lossy(&b).into_owned() });
        let (mut o, mut all) = (vec![], String::new()); for l in std::io::BufReader::new(so).split(b'\n') { let l = l.unwrap(); let l = String::from_utf8_lossy(&l); if let Some((n, ok)) = end(&l) { o.push((n, ok, t.elapsed().as_secs_f64())); } all += l.trim_end_matches('\r'); all.push('\n'); }
        ((o, all), h.join().unwrap())
    });
    let (ok, cpu) = finish(&mut p);
    Whole { ok, cpu, wall: t.elapsed().as_secs_f64(), ends, out, err }
}

/// Paths of the test programs from the cargo output: lines "Executable unittests src\lib.rs (path)".
fn programs(out: &str) -> Vec<&str> { out.lines().filter(|l| l.trim_start().starts_with("Executable")).filter_map(|l| Some(l.split_once(" (")?.1.trim_end().strip_suffix(')')?)).collect() }
/// Target name: program name without the hash.
fn target(exe: &Path) -> String { let s = exe.file_stem().unwrap().to_string_lossy(); s.rsplit_once('-').map_or(&*s, |x| x.0).to_string() }
fn build(name: &str, dir: &Path, features: &str) -> Result<Vec<PathBuf>, String> {
    let mut c = Command::new("cargo"); c.args(["test", "--release", "--no-run", "--color", "never"]).current_dir(dir);
    if !features.is_empty() { c.args(["--features", features]); }
    let r = c.output().map_err(|e| format!("{name}: cargo did not start: {e}"))?; let e = String::from_utf8_lossy(&r.stderr);
    if !r.status.success() { return Err(format!("{name}: did not build\n{}", tail(&e, 3000))); }
    let p: Vec<PathBuf> = programs(&e).into_iter().map(|p| dir.join(p)).collect();
    if p.is_empty() { return Err(format!("{name}: cargo did not name any test program (CARGO_TERM_QUIET?)")); } Ok(p)
}
fn tail(s: &str, n: usize) -> &str { let i = s.len().saturating_sub(n); &s[(i..=s.len()).find(|i| s.is_char_boundary(*i)).unwrap()..] }
/// All tests of the program in order and those of them marked ignore.
fn tests(exe: &Path, dir: &Path) -> (Vec<String>, Vec<String>) {
    let list = |a: &[&str]| -> Vec<String> { let r = Command::new(exe).arg("--list").args(a).current_dir(dir).output().unwrap(); assert!(r.status.success(), "{}: --list", exe.display()); String::from_utf8_lossy(&r.stdout).lines().filter_map(|l| l.strip_suffix(": test").map(String::from)).collect() };
    (list(&[]), list(&["--ignored"]))
}

/// What to say about a test and whether to update the table line.
#[derive(Debug, PartialEq)]
enum Say { Fine, New, Long, Slower }
/// old is the table line, all is whether the test grew in the common run. Then what is drowned in building the common table is also visible: the CPU time increase against its own time in the run, and waiting without work.
fn judge(old: Option<(f64, f64)>, new: f64, wall: f64, all: bool) -> (Say, bool) {
    match old.map(|o| o.0) {
        Some(o) if slow(o, new) => (Say::Slower, true),
        Some(o) if all && { let own = old.unwrap().1; new - o > own.max(0.3).max(0.1 * o) || slow(own, wall - new) } => (Say::Slower, true),
        Some(o) => (Say::Fine, slow(new, o)),
        None if new > LONG => (Say::Long, true),
        None => (Say::New, true),
    }
}

fn main() {
    let fail = |e: String| -> ! { eprintln!("{e}"); std::process::exit(2) };
    let a = Args::parse(std::env::args().skip(1)).unwrap_or_else(|e| fail(e));
    let rs = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap(); let file = rs.join("test-times.tsv");
    let read = || if file.exists() { parse(&std::fs::read_to_string(&file).unwrap()) } else { Table::new() };
    // the table is reread under a lock: two timings at once do not lose each other's lines
    let update = |f: &dyn Fn(&mut Table)| { let lock = std::fs::File::create(std::env::temp_dir().join("qg-test-times.lock")).unwrap(); lock.lock().unwrap(); let mut t = read(); f(&mut t); let tmp = file.with_extension("tmp"); std::fs::write(&tmp, print(&t)).unwrap(); std::fs::rename(&tmp, &file).unwrap(); };
    let table = read();
    let mut tag = if a.features.is_empty() { "default".to_string() } else { a.features.clone() };
    for k in ["QG_NP", "QG_NB", "QG_DROP"] { if let Ok(v) = std::env::var(k) { tag += &format!(" {k}={v}"); } }
    let _cores = pin();
    let mut crates = a.crates.clone();
    if crates.is_empty() { crates = std::fs::read_dir(rs).unwrap().map(|d| d.unwrap()).filter(|d| d.path().join("Cargo.toml").exists()).map(|d| d.file_name().into_string().unwrap()).collect(); crates.sort(); }
    let (mut bad, mut long) = (vec![], vec![]);
    for name in &crates {
        let dir = rs.join(name); if !dir.join("Cargo.toml").exists() { fail(format!("no crate {}", dir.display())); }
        let exes = match build(name, &dir, &a.features) { Ok(v) => v, Err(e) => { bad.push(format!("NOT BUILT  {e}")); continue; } };      // the rest, including what has already been found, is not lost
        let (mut todo, mut keys) = (vec![], vec![]); let mut total = 0.;      // todo: (program, test, key, time in the common run, what it wrote if it failed there)
        for exe in &exes {
            let (all, skip) = tests(exe, &dir); let mine: Vec<&String> = all.iter().filter(|t| !skip.contains(t) && a.want(t)).collect(); if mine.is_empty() { continue; }
            let key = |t: &str| [name.clone(), tag.clone(), format!("{}/{t}", target(exe))]; keys.extend(mine.iter().map(|t| key(t)));
            if a.each { todo.extend(mine.iter().map(|t| (exe.clone(), t.to_string(), key(t), None, None))); continue; }
            let r = whole(exe, &dir, a.jobs, &[]); let took = spans(&all, &r.ends, a.jobs); let fell: Vec<&str> = r.ends.iter().filter(|e| !e.1).map(|e| e.0.as_str()).collect(); total += r.cpu;
            println!("{name} [{tag}] {}: common run {:.0} s of wall time, {:.0} s of CPU time", target(exe), r.wall, r.cpu);
            let stop = r.ends.len() < all.len(); if stop || (!r.ok && fell.is_empty()) { bad.push(format!("BROKEN OFF {name} [{tag}] {}; running: {}\n{}", target(exe), hung(&all, &r.ends, a.jobs).join(", "), tail(&r.err, 1500))); }
            for t in mine {
                let (key, now, fell) = (key(t), took.get(t).copied(), fell.contains(&t.as_str()).then(|| tail(words(&r.out, t), 1500).to_string())); let old = table.get(&key);
                if let Some(w) = now.filter(|w| *w > WALL) { long.push(format!("longer than {WALL:.0} s of wall time: {name} [{tag}] {}: {w:.0} s", key[2])); }
                match (old, now) {
                    (Some(o), Some(w)) if fell.is_none() && !slow(o.1, w) && !(a.write && slow(w, o.1)) => {}      // when recording, a test that got faster also goes to a separate timing
                    _ => todo.push((exe.clone(), t.clone(), key, now, fell)),
                }
            }
        }
        let was: Vec<Option<(f64, f64)>> = todo.iter().map(|t| table.get(&t.2).copied()).collect(); let up: Vec<bool> = todo.iter().zip(&was).map(|(t, o)| t.3.is_some_and(|w| o.is_some_and(|o: (f64, f64)| slow(o.1, w)))).collect(); let jobs = if a.each { a.jobs } else { 1 };
        let next = AtomicUsize::new(0); let (tx, rx) = mpsc::channel();
        std::thread::scope(|s| {
            for _ in 0..jobs { let (tx, next, todo, was, up, dir) = (tx.clone(), &next, &todo, &was, &up, &dir); s.spawn(move || loop {
                let i = next.fetch_add(1, Ordering::Relaxed); let Some((exe, t, ..)) = todo.get(i) else { return };
                tx.send((i, measure(exe, t, dir, &|r| judge(was[i], r.cpu, r.wall, up[i]).0 == Say::Slower))).unwrap();
            }); }
            drop(tx);
            for (i, r) in rx { let (_, _, key, now, fell) = &todo[i]; let who = format!("{name} [{tag}] {}", key[2]); total += r.cpu;
                if !r.ok { bad.push(format!("FAILED     {who}\n{}", tail(&r.out, 1500))); continue; }
                if let Some(s) = fell { bad.push(format!("FAILED     {who}: in the common run; passes separately\n{s}")); continue; }
                if a.each && r.wall > WALL { long.push(format!("longer than {WALL:.0} s of wall time: {who}: {:.0} s", r.wall)); }
                let (say, put) = judge(was[i], r.cpu, r.wall, up[i]); let (o, n) = (was[i].unwrap_or_default(), now.unwrap_or(r.wall));
                match say {
                    Say::Slower => bad.push(format!("SLOWER     {who}: {:.1} s of CPU time, was {:.1}; from start to finish {n:.1} s, was {:.1}", r.cpu, o.0, o.1)),
                    Say::Long => bad.push(format!("LONG       {who}: {:.1} s of CPU time, not in the table", r.cpu)),
                    Say::New if !a.write => println!("not in the table: {} ({:.2} s)", key[2], r.cpu),
                    Say::Fine if up[i] => println!("in the run {n:.1} s, was {:.1}; the separate timing showed no slowdown ({:.1} s of CPU time, was {:.1}): {}", o.1, r.cpu, o.0, key[2]),
                    _ => {}
                }
                // after each test: an interrupted timing is not lost. The time in the run grows only together with a confirmed slowdown, otherwise recording under load would raise the threshold; 0 - not measured yet
                if a.write { update(&|t| { let v = t.entry(key.clone()).or_insert((r.cpu, 0.)); if put { v.0 = r.cpu; } if let Some(w) = now { if put || *w < v.1 || v.1 == 0. { v.1 = *w; } } }); }
            }
        });
        let gone: Vec<[String; 3]> = table.keys().filter(|k| k[0] == *name && k[1] == tag && a.want(k[2].split_once('/').map_or("", |x| x.1)) && !keys.contains(*k)).cloned().collect();
        if a.write { update(&|t| for k in &gone { t.remove(k); }); } else { for k in &gone { println!("in the table, but there is no test: {}", k[2]); } }
        println!("{name} [{tag}]: tests {}, timed separately {}, {total:.0} s of CPU time", keys.len(), todo.len());
    }
    for b in long.iter().chain(&bad) { println!("{b}"); }
    std::process::exit(!bad.is_empty() as i32);
}

#[cfg(test)]
mod tests {
    use super::*;
    /// The real table is read and written without changes.
    #[test]
    fn table_same() { let s = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../test-times.tsv")).unwrap().replace("\r\n", "\n"); assert!(parse(&s).len() > 100); assert_eq!(print(&parse(&s)), s); }
    /// Threshold: twice as long, but not less than by 0.3 s; a twofold speed-up updates the line without a remark.
    #[test]
    fn verdicts() {
        for (old, new, want) in [(Some(10.), 19.9, (Say::Fine, false)), (Some(10.), 20.1, (Say::Slower, true)), (Some(0.1), 0.39, (Say::Fine, false)), (Some(0.2), 0.9, (Say::Slower, true)), (Some(0.1), 0.41, (Say::Slower, true)), (Some(10.), 4.9, (Say::Fine, true)), (Some(0.2), 0.05, (Say::Fine, false)), (None, 1., (Say::New, true)), (None, 41., (Say::Long, true))] { assert_eq!(judge(old.map(|o| (o, 1.)), new, new, false), want, "{old:?} {new}"); }
        // common table 10 s of CPU time, own time in the run 0.1 s: both 1.2 s of own work and 3 s of waiting are visible, and the scatter is not
        for (new, wall, all, slower) in [(11.2, 4., true, true), (11.2, 4., false, false), (10.9, 4., true, false), (0.1, 3.1, true, true), (10., 10.2, true, false)] { assert_eq!(judge(Some((10., 0.1)), new, wall, all).0 == Say::Slower, slower, "{new} {wall}"); }
    }
    #[test]
    fn cargo_output() {
        let s = "    Finished `release` profile [optimized] target(s) in 0.05s\n  Executable unittests src\\lib.rs (target\\release\\build\\kern/ea\\out\\kern-eade4c.exe)\n  Executable unittests src\\main.rs (C:\\a (b)\\my-bin-09b3.exe)\nwarning: x (y)\n";
        let p = programs(s); assert_eq!(p[0], "target\\release\\build\\kern/ea\\out\\kern-eade4c.exe"); assert_eq!(p[1..], ["C:\\a (b)\\my-bin-09b3.exe"]); assert_eq!(target(Path::new(&p[0].replace('\\', "/"))), "kern"); assert_eq!(target(Path::new("C:/a/my-bin-09b3.exe")), "my-bin");
    }
    #[test]
    fn arguments() {
        let p = |s: &str| Args::parse(s.split_whitespace().map(String::from)); let a = p("kern soft/ --features nodal,lr --filter hh:: --skip ward --jobs 4 --write").unwrap();
        assert!(a.crates == ["kern", "soft"] && a.features == "nodal,lr" && a.jobs == 4 && a.write && a.want("hh::x") && !a.want("hh::ward") && !a.want("y")); assert!(a.each && p("").unwrap().want("all")); for (s, each, jobs) in [("", false, 4), ("--each", true, 1), ("--skip x", true, 1), ("--jobs 2", false, 2)] { let a = p(s).unwrap(); assert!(a.each == each && a.jobs == jobs, "{s}"); }
        for s in ["--jobs 0", "--write --jobs 2", "--jobs", "--wirte", "--features"] { assert!(p(s).is_err(), "{s}"); }
    }
    #[test]
    fn finish_lines() {
        for (l, want) in [("test a::b ... ok\r", Some(("a::b", true))), ("test a ... FAILED", Some(("a", false))), ("test a - should panic ... ok", Some(("a", true))), ("test a ... ignored, slow", Some(("a", true))), ("test result: ok. 5 passed", None), ("test a has been running for over 60 seconds", None), ("", None)] { assert_eq!(end(l), want.map(|(n, o)| (n.to_string(), o)), "{l}"); }
    }
    /// Without the last test (the run broke off) the others have the same time.
    #[test]
    fn starts() {
        let order = ["a", "b", "c", "d"].map(String::from); let ends: Vec<End> = [("b", 1.), ("c", 3.), ("a", 4.), ("d", 5.)].map(|(n, t)| (n.to_string(), true, t)).to_vec();
        let v = spans(&order, &ends, 2); assert_eq!(order.each_ref().map(|t| v[t]), [4., 1., 2., 2.]); let v = spans(&order, &ends[..3], 2); assert!(v.len() == 3 && v["c"] == 2.);
    }
    #[test]
    fn broken_run() {
        let order = ["a", "b", "c", "d"].map(String::from); let ends: Vec<End> = vec![("b".into(), true, 1.)]; assert_eq!(hung(&order, &ends, 2), ["a", "c"]);
        let s = "test a ... FAILED\n\nfailures:\n\n---- a stdout ----\npanic 1\n\n---- b stdout ----\npanic 2\n\nfailures:\n    a\n"; assert_eq!((words(s, "a"), words(s, "b"), words(s, "c")), ("panic 1", "panic 2", ""));
    }
    /// The same on libtest itself: the order of starting tests is taken from it. Without the variable the sleep tests are empty.
    #[test]
    fn real_run() {
        let exe = std::env::current_exe().unwrap(); let dir = Path::new("."); let all: Vec<String> = tests(&exe, dir).0.into_iter().filter(|t| t.contains("sleep::")).collect();
        std::env::set_var("TESTTIMES_SLEEP", "1"); let r = whole(&exe, dir, 2, &["sleep::"]); let v = spans(&all, &r.ends, 2);
        assert!(r.ok && v.len() == 4); for (t, want) in all.iter().zip([0.1, 0.5, 0.3, 0.2]) { assert!((v[t] - want).abs() < 0.09, "{t}: {} {want}", v[t]); }
    }
    mod sleep {
        fn nap(ms: u64) { if std::env::var("TESTTIMES_SLEEP").is_ok() { std::thread::sleep(std::time::Duration::from_millis(ms)); } }
        #[test] fn a() { nap(100) }
        #[test] fn b() { nap(500) }
        #[test] fn c() { nap(300) }
        #[test] fn d() { nap(200) }
    }
    /// CPU time of another process: this test itself, started again, burns about 0.3 s.
    #[test]
    fn cpu_time() {
        if std::env::var("TESTTIMES_BURN").is_ok() { let t = Instant::now(); while t.elapsed().as_secs_f64() < 0.3 { std::hint::spin_loop(); } return; }
        let mut p = Command::new(std::env::current_exe().unwrap()).args(["tests::cpu_time", "--exact"]).env("TESTTIMES_BURN", "1").stdout(Stdio::null()).spawn().unwrap();
        let (ok, c) = finish(&mut p); assert!(ok && c > 0.05 && c < 0.6, "{c}");
        let mut p = Command::new(std::env::current_exe().unwrap()).arg("--no-such-option").stdout(Stdio::null()).stderr(Stdio::null()).spawn().unwrap(); assert!(!finish(&mut p).0);
    }
}
