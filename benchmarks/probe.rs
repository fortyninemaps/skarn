// Built only for a separate single-threaded, untimed run.
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

struct Allocator;

#[global_allocator]
static ALLOCATOR: Allocator = Allocator;
static CALLS: AtomicU64 = AtomicU64::new(0);
static BYTES: AtomicU64 = AtomicU64::new(0);

fn count(bytes: usize) {
    CALLS.fetch_add(1, Relaxed);
    BYTES.fetch_add(bytes as u64, Relaxed);
}

// SAFETY: all requests, including the original pointer and layout on
// deallocation, are forwarded unchanged to the same system allocator.
// The counters do not allocate.
unsafe impl GlobalAlloc for Allocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        count(layout.size());
        unsafe { System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        count(layout.size());
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        count(size);
        unsafe { System.realloc(ptr, layout, size) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
}

pub fn take() -> [u64; 9] {
    #[cfg(legacy)]
    let tiers = [0; 5];
    #[cfg(not(legacy))]
    let tiers = skarn::bench_counters::take();
    let [solves, double, wide, extended, retried] = tiers;
    #[cfg(local_counter)]
    let local = skarn::bench_counters::take_local();
    #[cfg(not(local_counter))]
    let local = 0;
    #[cfg(vector_counter)]
    let vector = skarn::bench_counters::take_vector();
    #[cfg(not(vector_counter))]
    let vector = 0;
    [
        CALLS.swap(0, Relaxed),
        BYTES.swap(0, Relaxed),
        solves,
        double,
        wide,
        extended,
        retried,
        local,
        vector,
    ]
}
