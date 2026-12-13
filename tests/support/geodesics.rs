/// Reference azimuths at both ends point in the direction of travel.
/// The last three columns give the reduced length and both geodesic scales.
pub fn cases() -> impl Iterator<Item = (f64, [f64; 11])> {
    let wgs84 = include_str!("../fixtures/geodesics.txt");
    let limits = include_str!("../fixtures/limits.txt");
    [(wgs84, Some(1.0 / 298.257_223_563)), (limits, None)]
        .into_iter()
        .flat_map(|(table, model)| {
            table
                .lines()
                .filter(|s| !s.starts_with('#'))
                .map(move |row| {
                    let mut fields = row.split_whitespace().map(|n| n.parse::<f64>().unwrap());
                    let f = model.unwrap_or_else(|| fields.next().unwrap());
                    let values = std::array::from_fn(|_| fields.next().unwrap());
                    assert!(fields.next().is_none());
                    (f, values)
                })
        })
}
