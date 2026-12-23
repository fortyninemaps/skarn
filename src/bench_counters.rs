// Per-thread adaptive solve counts for the untimed benchmark pass.
use std::cell::Cell;

thread_local! {
    static POLYNOMIAL: Cell<[u64; 2]> = const { Cell::new([0; 2]) };
    static CHORD: Cell<u64> = const { Cell::new(0) };
    static VECTOR: Cell<u64> = const { Cell::new(0) };
    static LOCAL: Cell<u64> = const { Cell::new(0) };
    static COUNTS: Cell<[u64; 5]> = const { Cell::new([0; 5]) };
}

pub(crate) fn start() {
    let mut counts = COUNTS.get();
    counts[0] += 1;
    COUNTS.set(counts);
}

pub(crate) fn retry<T: crate::numeric::Endpoint>() {
    let mut counts = COUNTS.get();
    // The first retry always uses the other floating-point precision.
    match T::BITS {
        53 => counts[4] += 1,
        100 => {
            counts[1] += 1;
            counts[4] += 1;
        }
        128 => counts[2] += 1,
        256 => counts[3] += 1,
        _ => unreachable!(),
    }
    COUNTS.set(counts);
}

/// Total solves, retries at double-double, 128 and 256 bits, then solves
/// that needed at least one retry. A double-double first pass counts
/// as one solve. Its binary64 fallback counts only in the final column.
pub fn take() -> [u64; 5] {
    COUNTS.replace([0; 5])
}

pub(crate) fn local() {
    LOCAL.set(LOCAL.get() + 1);
}

/// Short-arc solves that passed the accuracy checks.
pub fn take_local() -> u64 {
    LOCAL.replace(0)
}

pub(crate) fn polynomial(trials: u64) {
    let [count, total] = POLYNOMIAL.get();
    POLYNOMIAL.set([count + 1, total + trials]);
}

/// Accepted polynomial solves and the number of integral evaluations
/// in those solves. A walk uses one evaluation.
pub fn take_polynomial() -> [u64; 2] {
    POLYNOMIAL.replace([0; 2])
}

pub(crate) fn point_chord() {
    local();
    chord();
}

pub(crate) fn chord() {
    CHORD.set(CHORD.get() + 1);
}

/// Point queries and individual edges resolved by Cartesian chords.
pub fn take_chord() -> u64 {
    CHORD.replace(0)
}

pub(crate) fn vector() {
    VECTOR.set(VECTOR.get() + 1);
}

/// Individual edges accepted by the vector solver.
pub fn take_vector() -> u64 {
    VECTOR.replace(0)
}
