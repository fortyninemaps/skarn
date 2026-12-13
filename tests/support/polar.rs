use skarn::{Point, Ring};

// Decode the actual binary64 vertices without invoking the direct solver.
pub fn caps() -> [Ring; 6] {
    let mut words = include_str!("../fixtures/polar.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .flat_map(str::split_whitespace);
    let rings = std::array::from_fn(|_| {
        let latitude = f64::from_bits(u64::from_str_radix(words.next().unwrap(), 16).unwrap());
        let points: Vec<_> = (0..256)
            .map(|i| {
                let offset = words.next().unwrap().parse::<i64>().unwrap();
                let base = -180.0 + f64::from(i) * 360.0 / 256.0;
                let longitude = f64::from_bits(base.to_bits().checked_add_signed(offset).unwrap());
                Point::new(longitude, latitude).unwrap()
            })
            .collect();
        Ring::new(points).unwrap()
    });
    assert!(words.next().is_none());
    rings
}
