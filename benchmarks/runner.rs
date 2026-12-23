// The same worker is linked against each revision's unmodified public APIs.
// Input decoding, fixture setup and result summaries are outside the clock.
use skarn::{Error, LineString, Point, Region, Ring, Spheroid};
use std::hint::black_box;
use std::io::{self, BufRead, Write};

#[cfg(probe)]
mod probe;

fn error(e: Error) -> String {
    match e {
        #[cfg(not(legacy))]
        Error::InsufficientPrecision { .. } => "precision".into(),
        #[cfg(not(legacy))]
        Error::AmbiguousGeodesic => "ambiguous".into(),
        _ => format!("error:{e}"),
    }
}

struct Settings {
    samples: usize,
    target_ns: u128,
}

#[cfg(not(probe))]
fn batches<T>(settings: &Settings, run: impl Fn() -> T) -> (usize, String) {
    let elapsed = |loops| {
        let start = std::time::Instant::now();
        for _ in 0..loops {
            drop(black_box(black_box(&run)()));
        }
        start.elapsed().as_nanos()
    };
    if settings.samples == 0 {
        return (0, String::new());
    }
    let mut loops = 1;
    while elapsed(loops) < settings.target_ns && loops < 1 << 22 {
        loops *= 2;
    }
    let samples = (0..settings.samples)
        .map(|_| elapsed(loops).to_string())
        .collect::<Vec<_>>();
    (loops, samples.join(" "))
}

fn measure<T>(
    settings: &Settings,
    run: impl Fn() -> Result<T, Error>,
    describe: impl FnOnce(T) -> String,
) {
    #[cfg(not(probe))]
    let result = run();
    #[cfg(not(probe))]
    let (loops, data) = batches(settings, run);

    #[cfg(probe)]
    let (result, loops, data) = {
        let _ = (settings.samples, settings.target_ns);
        drop(black_box(run()));
        probe::take();
        let result = black_box(black_box(&run)());
        let counts = probe::take();
        (result, 0, counts.map(|v| v.to_string()).join(" "))
    };

    let signature = result.map(describe).unwrap_or_else(error);
    println!("{signature}\t{loops}\t{data}");
}

fn pair((x, y): (f64, f64)) -> String {
    format!("{x},{y}")
}

fn point(p: Point) -> String {
    pair((p.longitude(), p.latitude()))
}

fn area(value: Result<f64, Error>) -> String {
    value.map(|v| v.to_string()).unwrap_or_else(error)
}

fn region(s: &Spheroid, r: Region) -> String {
    if r.is_full() {
        return "full".into();
    }
    if r.is_empty() {
        return "empty".into();
    }
    let vertices: usize = r.rings().iter().map(|ring| ring.len()).sum();
    format!("{},{},{}", r.rings().len(), vertices, area(s.area(&r)))
}

fn numbers(input: &str) -> Vec<f64> {
    input
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}

fn points(input: &str) -> Vec<Point> {
    numbers(input)
        .chunks(2)
        .map(|p| Point::new(p[0], p[1]).unwrap())
        .collect()
}

fn benchmark(settings: &Settings, line: &str) {
    let [op, shape, left, right, params]: [&str; 5] =
        line.split('\t').collect::<Vec<_>>().try_into().unwrap();
    let shape = numbers(shape);
    #[cfg(linear_limits)]
    let limit = skarn::LinearUnits::new(shape[2]).unwrap();
    #[cfg(linear_limits)]
    let construct = || Spheroid::new(shape[0], shape[1], limit, skarn::AreaError::default());
    #[cfg(not(linear_limits))]
    let construct = || Spheroid::new(shape[0], shape[1]);
    let s = construct().unwrap();
    let (a, b, p) = (points(left), points(right), numbers(params));

    macro_rules! time {
        ($call:expr, $describe:expr) => {
            measure(settings, || $call, $describe)
        };
        ($call:expr) => {
            time!($call, |v| v.to_string())
        };
    }

    match op {
        "spheroid" => time!(construct(), |v| pair((
            v.equatorial_radius(),
            v.flattening()
        ))),
        "point" => {
            let xy = numbers(left);
            time!(Point::new(xy[0], xy[1]), point)
        }
        "line_string" => time!(LineString::new(a.as_slice()), |v| v.len().to_string()),
        "ring" => time!(Ring::new(a.as_slice()), |v| v.len().to_string()),
        "surface_area" => time!(s.surface_area()),
        #[cfg(legacy)]
        "distance" => time!(Ok(s.distance(a[0], a[1]))),
        #[cfg(legacy)]
        "bearing" => time!(Ok(s.bearing(a[0], a[1])), |v| v
            .unwrap_or(f64::NAN)
            .to_string()),
        #[cfg(legacy)]
        "inverse" => time!(Ok(s.inverse(a[0], a[1])), |(d, b)| pair((
            d,
            b.unwrap_or(f64::NAN)
        ))),
        #[cfg(not(legacy))]
        "distance" => time!(s.distance(a[0], a[1])),
        #[cfg(not(legacy))]
        "bearing" => time!(s.bearing(a[0], a[1])),
        #[cfg(not(legacy))]
        "inverse" => time!(s.inverse(a[0], a[1]), pair),
        "walk" => time!(s.walk(a[0], p[0], p[1]), point),
        "point_on_segment" => time!(s.point_on_segment(a[0], a[1], a[2])),
        "segments_intersect" => time!(s.segments_intersect(a[0], a[1], a[2], a[3])),
        "length" => {
            let l = LineString::new(a).unwrap();
            time!(s.length(&l))
        }
        "overlap" | "overlaps" => {
            let (l, r) = (LineString::new(a).unwrap(), LineString::new(b).unwrap());
            if op == "overlaps" {
                time!(s.overlaps(&l, &r))
            } else {
                time!(s.overlap(&l, &r), |lines| {
                    // The untimed geometry summary needs comparable lengths
                    // even for overlaps far shorter than a millimetre.
                    let length: Result<f64, Error> = lines
                        .iter()
                        .map(|line| {
                            let d = s.length(line)?;
                            #[cfg(linear_limits)]
                            let d = s
                                .measurements()
                                .with_linear_error(skarn::LinearUnits::new(12. * f64::EPSILON * d)?)
                                .length(line)?;
                            Ok(d)
                        })
                        .sum();
                    format!("{},{}", lines.len(), area(length))
                })
            }
        }
        "buffer_point" => time!(s.buffer_point(a[0], p[0], p[1] as usize), |r| {
            format!("1,{},{}", r.len(), area(s.area(&r)))
        }),
        "buffer_line" => {
            let l = LineString::new(a).unwrap();
            time!(s.buffer_line(&l, p[0], p[1] as usize), |r| region(&s, r))
        }
        _ => {
            let r = Ring::new(a).unwrap();
            match op {
                "reversed" => time!(Ok(r.reversed()), |v| v.len().to_string()),
                "validate" => time!(s.validate(&r), |()| "valid".into()),
                "orientation" => time!(s.orientation(&r), |v| format!("{v:?}").to_lowercase()),
                "signed_area" => time!(s.signed_area(&r)),
                "area" if b.is_empty() => time!(s.area(&r)),
                "perimeter" => time!(s.perimeter(&r)),
                "contains" => time!(s.contains(&r, b[0])),
                "covers" => time!(s.covers(&r, b[0])),
                _ => {
                    let other = Ring::new(b).unwrap();
                    match op {
                        "area" => match s.difference(&r, &other) {
                            Ok(band) => time!(s.area(&band)),
                            Err(e) => println!("setup:{}\t0\t", error(e)),
                        },
                        "union" => time!(s.union(&r, &other), |v| region(&s, v)),
                        "intersection" => time!(s.intersection(&r, &other), |v| region(&s, v)),
                        "difference" => time!(s.difference(&r, &other), |v| region(&s, v)),
                        "symmetric_difference" => {
                            time!(s.symmetric_difference(&r, &other), |v| region(&s, v))
                        }
                        _ => panic!("unknown operation {op}"),
                    }
                }
            }
        }
    }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let settings = Settings {
        samples: args[1].parse().unwrap(),
        target_ns: args[2].parse().unwrap(),
    };
    for line in io::stdin().lock().lines() {
        benchmark(&settings, &line.unwrap());
        io::stdout().flush().unwrap();
    }
}
