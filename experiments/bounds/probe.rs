// Appended to the temporary filter module by run.py.
#[test]
fn record_trials() {
    use std::io::Write;
    let Ok(file) = std::env::var("BOUNDS_INPUT") else {
        return;
    };
    let data = std::fs::read_to_string(file).unwrap();
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(std::env::var("BOUNDS_RESULT").unwrap()).unwrap(),
    );
    let scale = Scale::new(6_378_137.);
    for line in data.lines() {
        let [f, x, y, az, d]: [f64; 5] = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let s = Spheroid::new(6_378_137., f).unwrap();
        let start = Point::new(x, y).unwrap();
        let original = s.control_walk(start, az, d);
        let fast = s.loose_walk(start, az, d);
        let tight = s.local_walk(start, az, d);
        let end = original.unwrap_or_else(|| s.walk(start, az, d).unwrap());
        let path = Shortest { start, end };
        let quick = trial::<false>(&path, f);
        let shared = trial::<true>(&path, f);
        let mut values = vec![
            end.longitude(),
            end.latitude(),
            f64::from(original.is_some()),
            fast.map_or(f64::NAN, |p| p.longitude()),
            fast.map_or(f64::NAN, |p| p.latitude()),
            tight.map_or(f64::NAN, |p| p.longitude()),
            tight.map_or(f64::NAN, |p| p.latitude()),
        ];
        for tr in [
            quick.as_ref().map(|v| (v.trace, v.distance(scale))),
            shared.as_ref().map(|v| (v.trace, v.distance(scale))),
        ] {
            let (trace, value) = tr.unwrap_or(([f64::NAN; 4], None));
            values.extend(trace);
            values.push(value.unwrap_or(f64::NAN));
        }
        values.push(shared.and_then(|t| t.bearing()).unwrap_or(f64::NAN));
        let original_inverse = path.local(f);
        values.push(
            original_inverse
                .as_ref()
                .and_then(|t| t.length(scale))
                .unwrap_or(f64::NAN),
        );
        values.push(
            original_inverse
                .and_then(|t| t.bearing())
                .unwrap_or(f64::NAN),
        );
        for value in values {
            write!(out, "{value:?} ").unwrap();
        }
        writeln!(out).unwrap();
    }
}
