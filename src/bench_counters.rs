// Per-thread adaptive solve counts for the untimed benchmark pass.
use std::cell::Cell;

thread_local! {
    static POLYNOMIAL: Cell<[u64; 2]> = const { Cell::new([0; 2]) };
    static CHORD: Cell<u64> = const { Cell::new(0) };
    static VECTOR: Cell<u64> = const { Cell::new(0) };
    static LOCAL: Cell<u64> = const { Cell::new(0) };
    static COUNTS: Cell<[u64; 4]> = const { Cell::new([0; 4]) };
}

pub(crate) fn attempt<T: crate::numeric::Endpoint>() {
    let i = match T::BITS {
        53 => 0,
        100 => 1,
        128 => 2,
        256 => 3,
        _ => unreachable!(),
    };
    let mut counts = COUNTS.get();
    counts[i] += 1;
    COUNTS.set(counts);
}

/// Total solves, retries at double-double, 128 and 256 bits, then solves
/// that needed at least one retry. The first pass includes local solves
/// with a binary64 or compensated centre and binary64 radius.
pub fn take() -> [u64; 5] {
    // Every retry sequence starts with exactly one double-double attempt.
    let [solves, double, wide, extended] = COUNTS.replace([0; 4]);
    [solves, double, wide, extended, double]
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
