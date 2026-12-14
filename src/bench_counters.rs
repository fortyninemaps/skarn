// Per-thread adaptive solve counts for the untimed benchmark pass.
use std::cell::Cell;

thread_local! {
    static COUNTS: Cell<[u64; 5]> = const { Cell::new([0; 5]) };
}

pub(crate) fn attempt<T: crate::numeric::Endpoint>(first_retry: bool) {
    let i = match T::BITS {
        53 => 0,
        100 => 1,
        128 => 2,
        256 => 3,
        _ => unreachable!(),
    };
    let mut counts = COUNTS.get();
    counts[i] += 1;
    counts[4] += u64::from(first_retry);
    COUNTS.set(counts);
}

/// Attempts at binary64, double-double, 128 and 256 bits, then solves
/// that needed at least one retry. Spherical direct skips double-double.
pub fn take() -> [u64; 5] {
    COUNTS.replace([0; 5])
}
