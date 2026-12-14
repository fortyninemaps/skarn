// Untimed diagnostic worker. Raw compensated centre and enclosure radius.
use skarn::{Point, inspect_edge};
use std::io::{self, BufRead};

fn main() {
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let values: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let a = Point::new(values[1], values[2]).unwrap();
        let b = Point::new(values[3], values[4]).unwrap();
        if let Some((hi, lo, error)) = inspect_edge(values[0], a, b) {
            println!("{hi:e} {lo:e} {error:e}");
        } else {
            println!("skip");
        }
    }
}
