//! 2D polygon operations used by the boolean arrangement.
//!
//! Splitting a face's trimmed parameter region along an intersection curve is
//! the core of the arrangement step: the curve enters and leaves the region,
//! and the region is cut into the pieces on either side. All orientation
//! decisions use the exact `orient2d` predicate.

use plumb_math::{Sign, Vec2, orient2d};

/// Split `polygon` along `curve`, a polyline that starts and ends on the
/// polygon's boundary and crosses it nowhere else in between.
///
/// Returns the two sub-polygons; the second is the one on the left of the
/// curve's direction. `None` when the curve does not cross the boundary twice
/// or the pieces would be degenerate.
#[must_use]
pub fn split_polygon(polygon: &[Vec2], curve: &[Vec2]) -> Option<(Vec<Vec2>, Vec<Vec2>)> {
    let n = polygon.len();
    if n < 3 || curve.len() < 2 {
        return None;
    }
    let mut hits: Vec<(usize, usize, f64, f64, Vec2)> = Vec::new();
    for (segment, pair) in curve.windows(2).enumerate() {
        for edge in 0..n {
            let (a, b) = (polygon[edge], polygon[(edge + 1) % n]);
            if let Some((s, t, point)) = segment_intersection(pair[0], pair[1], a, b) {
                hits.push((segment, edge, s, t, point));
            }
        }
    }
    if hits.len() < 2 {
        return None;
    }
    hits.sort_by(|a, b| (a.0 as f64 + a.2).total_cmp(&(b.0 as f64 + b.2)));
    let (entry_segment, entry_edge, entry_s, _, entry) = hits[0];
    let (exit_segment, exit_edge, exit_s, _, exit) = *hits.last()?;
    if entry_segment == exit_segment && entry_s > exit_s {
        return None;
    }

    // Interior points of the curve between the entry and the exit.
    let mut interior: Vec<Vec2> = Vec::new();
    for (index, &point) in curve.iter().enumerate().skip(entry_segment + 1) {
        if index <= exit_segment {
            interior.push(point);
        }
    }

    // Piece on the polygon's forward side: entry → polygon walk → exit → back.
    let mut first = vec![entry];
    let mut index = entry_edge;
    while index != exit_edge {
        index = (index + 1) % n;
        first.push(polygon[index]);
    }
    first.push(exit);
    for &point in interior.iter().rev() {
        first.push(point);
    }

    // Piece on the other side: exit → polygon walk → entry → forward curve.
    let mut second = vec![exit];
    let mut index = exit_edge;
    while index != entry_edge {
        index = (index + 1) % n;
        second.push(polygon[index]);
    }
    second.push(entry);
    for &point in &interior {
        second.push(point);
    }

    if first.len() < 3 || second.len() < 3 {
        return None;
    }
    Some((first, second))
}

/// Segment–segment intersection: parameters along each and the point.
fn segment_intersection(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> Option<(f64, f64, Vec2)> {
    let o1 = orient2d(a, b, c);
    let o2 = orient2d(a, b, d);
    let o3 = orient2d(c, d, a);
    let o4 = orient2d(c, d, b);
    let crosses = |p: Sign, q: Sign| {
        (p == Sign::Positive && q == Sign::Negative) || (p == Sign::Negative && q == Sign::Positive)
    };
    if !crosses(o1, o2) || !crosses(o3, o4) {
        return None;
    }
    let r = b - a;
    let s = d - c;
    let denominator = r.cross(s);
    if denominator == 0.0 {
        return None;
    }
    let t = (c - a).cross(s) / denominator;
    let u = (c - a).cross(r) / denominator;
    Some((t, u, a + r * t))
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec2;

    fn square() -> Vec<Vec2> {
        vec![
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ]
    }

    fn area(polygon: &[Vec2]) -> f64 {
        let n = polygon.len();
        (0..n)
            .map(|i| polygon[i].cross(polygon[(i + 1) % n]))
            .sum::<f64>()
            / 2.0
    }

    #[test]
    fn vertical_chord_splits_a_square_in_two() {
        let (left, right) =
            split_polygon(&square(), &[Vec2::new(0.5, -1.0), Vec2::new(0.5, 2.0)]).expect("split");
        assert!((area(&left).abs() - 0.5).abs() < 1e-15);
        assert!((area(&right).abs() - 0.5).abs() < 1e-15);
    }

    #[test]
    fn diagonal_chord_preserves_the_area() {
        let (a, b) =
            split_polygon(&square(), &[Vec2::new(-1.0, -0.5), Vec2::new(2.0, 1.5)]).expect("split");
        assert!(area(&a).abs() > 0.1 && area(&b).abs() > 0.1);
        assert!((area(&a).abs() + area(&b).abs() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn bent_chord_keeps_interior_points_in_order() {
        let curve = [
            Vec2::new(0.5, -1.0),
            Vec2::new(0.35, 0.5),
            Vec2::new(0.6, 0.5),
            Vec2::new(0.5, 2.0),
        ];
        let (a, b) = split_polygon(&square(), &curve).expect("split");
        for polygon in [&a, &b] {
            assert!(area(polygon).abs() > 0.1);
        }
        assert!((area(&a).abs() + area(&b).abs() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn non_crossing_curve_is_rejected() {
        assert!(split_polygon(&square(), &[Vec2::new(2.0, 2.0), Vec2::new(3.0, 3.0)]).is_none());
    }
}
