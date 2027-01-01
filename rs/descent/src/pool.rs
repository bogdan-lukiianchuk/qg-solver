//! Memory allocator for the threads preparing tables. The Windows heap hands out blocks larger than 16 KB under a common lock, and a point needs tens of them: from 5 to 12 threads the node build slowed from 3 to 5.5 s.
//! While Keep is alive, the thread puts freed blocks (1 KB - 4 MB, powers of two) aside and takes them from there. Outside Keep everything goes to the system heap.
use std::{alloc::{GlobalAlloc, Layout, System}, cell::UnsafeCell, ptr::null_mut};

const LO: u32 = 10;
const HI: u32 = 22;
const N: usize = (HI - LO + 1) as usize;
const DEPTH: usize = 48;
struct Store { on: bool, n: [usize; N], v: [[*mut u8; DEPTH]; N] }
thread_local! { static S: UnsafeCell<Store> = const { UnsafeCell::new(Store { on: false, n: [0; N], v: [[null_mut(); DEPTH]; N] }) }; }
pub struct Pool;
#[global_allocator]
static POOL: Pool = Pool;
/// Size number; None - small, very large and specially aligned ones: System handles them. The size is always rounded, even outside Keep, so a block can be freed in any thread.
#[inline]
fn class(l: &Layout) -> Option<usize> { let s = l.size(); if s <= 1 << (LO - 1) || s > 1 << HI || l.align() > 16 { return None; } Some((usize::BITS - (s - 1).leading_zeros()).max(LO) as usize - LO as usize) }
fn full(c: usize) -> Layout { unsafe { Layout::from_size_align_unchecked(1 << (c + LO as usize), 16) } }
unsafe impl GlobalAlloc for Pool {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let Some(c) = class(&l) else { return System.alloc(l) };
        let p = S.try_with(|s| { let s = &mut *s.get(); if s.on && s.n[c] > 0 { s.n[c] -= 1; s.v[c][s.n[c]] } else { null_mut() } }).unwrap_or(null_mut()); if p.is_null() { System.alloc(full(c)) } else { p }
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        let Some(c) = class(&l) else { return System.dealloc(p, l) };
        let kept = S.try_with(|s| { let s = &mut *s.get(); let k = s.on && s.n[c] < DEPTH; if k { s.v[c][s.n[c]] = p; s.n[c] += 1; } k }).unwrap_or(false); if !kept { System.dealloc(p, full(c)); }
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 { if class(&l).is_none() { return System.alloc_zeroed(l); } let p = self.alloc(l); if !p.is_null() { p.write_bytes(0, l.size()); } p }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        let m = Layout::from_size_align_unchecked(n, l.align()); let (a, b) = (class(&l), class(&m)); if a.is_none() && b.is_none() { return System.realloc(p, l, n); } if a == b { return p; }
        let q = self.alloc(m); if !q.is_null() { std::ptr::copy_nonoverlapping(p, q, l.size().min(n)); self.dealloc(p, l); } q
    }
}
/// Turns on the reserve in this thread; on exit returns it to the heap.
pub struct Keep(());
impl Keep { #[allow(clippy::new_without_default)] pub fn new() -> Keep { S.with(|s| unsafe { (*s.get()).on = true }); Keep(()) } }
impl Drop for Keep { fn drop(&mut self) { S.with(|s| unsafe { let s = &mut *s.get(); s.on = false; for c in 0..N { while s.n[c] > 0 { s.n[c] -= 1; System.dealloc(s.v[c][s.n[c]], full(c)); } } }) } }
#[cfg(test)]
mod tests {
    use super::*;
    /// Blocks of different sizes, growth, zeroing and passing between threads with and without the reserve.
    #[test]
    fn blocks() {
        let mut held: Vec<Vec<u8>> = vec![];
        for on in [true, false, true] { let k = on.then(Keep::new); for i in 0..4000usize { let n = (i * 7919) % 300_000 + 1; let mut v = vec![0u8; n]; assert!(v.iter().all(|x| *x == 0)); v.fill((i % 251) as u8 + 1); v.extend(std::iter::repeat_n(7, n / 3)); assert!(v[..n].iter().all(|x| *x == (i % 251) as u8 + 1) && v[n..].iter().all(|x| *x == 7)); v.shrink_to(n / 2); if i % 97 == 0 { held.push(v); } }
            held = std::thread::spawn(move || { let _k = Keep::new(); for v in &held { assert!(v.iter().all(|x| *x == v[0] || *x == 7)); } held.truncate(20); held }).join().unwrap(); drop(k); }
    }
}
