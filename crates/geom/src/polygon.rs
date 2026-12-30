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
    // Bbox prefilter: most curve/edge pairs are disjoint.
    let mut edge_min: Vec<Vec2> = Vec::with_capacity(n);
    let mut edge_max: Vec<Vec2> = Vec::with_capacity(n);
    for edge in 0..n {
        let (a, b) = (polygon[edge], polygon[(edge + 1) % n]);
        edge_min.push(a.min(b));
        edge_max.push(a.max(b));
    }
    for (segment, pair) in curve.windows(2).enumerate() {
        let (lo, hi) = (pair[0].min(pair[1]), pair[0].max(pair[1]));
        for edge in 0..n {
            if edge_max[edge].x < lo.x
                || edge_min[edge].x > hi.x
                || edge_max[edge].y < lo.y
                || edge_min[edge].y > hi.y
            {
                continue;
            }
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
    // Endpoint-touch hits duplicate at shared vertices; keep one per point.
    hits.dedup_by(|next, current| next.4 == current.4);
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
    // When entry and exit lie on the same polygon edge (a curve that leaves
    // and re-enters through one edge, enclosing a sliver against it), the
    // first piece is that sliver and this piece must walk the long way
    // around the whole polygon back to the entry edge.
    let mut second = vec![exit];
    let mut index = exit_edge;
    loop {
        index = (index + 1) % n;
        second.push(polygon[index]);
        if index == entry_edge && second.len() > 1 {
            break;
        }
    }
    second.push(entry);
    for &point in &interior {
        second.push(point);
    }

    if first.len() < 3 || second.len() < 3 {
        return None;
    }
    // Both pieces must keep the input polygon's orientation. The
    // same-edge sliver piece above is traversed entry→exit along the
    // edge and back along the curve, which is clockwise when the curve
    // runs against the polygon's edge direction; downstream, a flipped
    // piece reverses every shared edge's sense at stitch.
    let signed_area = |piece: &[Vec2]| -> f64 {
        piece
            .iter()
            .enumerate()
            .map(|(i, p)| p.cross(piece[(i + 1) % piece.len()]))
            .sum()
    };
    let sign = signed_area(polygon);
    if sign != 0.0 {
        if signed_area(&first) * sign < 0.0 {
            first.reverse();
        }
        if signed_area(&second) * sign < 0.0 {
            second.reverse();
        }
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
        // Endpoint touches: a vertex lying exactly on the other segment is a
        // crossing for splitting purposes (a chain point on a slanted seam
        // edge, for instance). Collinear overlaps stay rejected.
        let on_segment = |p: Vec2, from: Vec2, to: Vec2| (p - from).dot(p - to) <= 0.0;
        let param = |p: Vec2, from: Vec2, to: Vec2| {
            let direction = to - from;
            let length2 = direction.length_squared();
            if length2 == 0.0 {
                0.0
            } else {
                ((p - from).dot(direction) / length2).clamp(0.0, 1.0)
            }
        };
        if o1 == Sign::Zero && on_segment(c, a, b) {
            return Some((param(c, a, b), 0.0, c));
        }
        if o2 == Sign::Zero && on_segment(d, a, b) {
            return Some((param(d, a, b), 1.0, d));
        }
        if o3 == Sign::Zero && on_segment(a, c, d) {
            return Some((0.0, param(a, c, d), a));
        }
        if o4 == Sign::Zero && on_segment(b, c, d) {
            return Some((1.0, param(b, c, d), b));
        }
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

/// Keep the parts of `polyline` inside `polygon`, as contiguous runs.
///
/// Crossing points are computed on the boundary, and inside/outside is
/// decided by `locate_point_2d` with the exact `orient2d` predicate. A run
/// starts and ends exactly on the boundary, so the result can seed a region
/// split.
#[must_use]
pub fn trim_polyline(polyline: &[Vec2], polygon: &[Vec2]) -> Vec<Vec<Vec2>> {
    let mut runs = Vec::new();
    let mut current: Vec<Vec2> = Vec::new();
    for pair in polyline.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if a.distance(b) == 0.0 {
            continue;
        }
        // Split the segment at every boundary crossing.
        let mut cuts: Vec<(f64, Vec2)> = vec![(0.0, a), (1.0, b)];
        for edge in 0..polygon.len() {
            let (c, d) = (polygon[edge], polygon[(edge + 1) % polygon.len()]);
            if let Some((t, _, point)) = segment_intersection(a, b, c, d)
                && t > 0.0
                && t < 1.0
            {
                cuts.push((t, point));
            }
        }
        cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
        for window in cuts.windows(2) {
            let middle = window[0].1.lerp(window[1].1, 0.5);
            if locate_point_2d(middle, polygon) == Some(true) {
                if current.is_empty() {
                    current.push(window[0].1);
                }
                current.push(window[1].1);
            } else if !current.is_empty() {
                runs.push(std::mem::take(&mut current));
            }
        }
    }
    if current.len() > 1 {
        runs.push(current);
    }
    runs
}

/// Strictly inside (boundary returns `None`), by crossing parity.
fn locate_point_2d(point: Vec2, polygon: &[Vec2]) -> Option<bool> {
    let mut inside = false;
    let n = polygon.len();
    for index in 0..n {
        let a = polygon[index];
        let b = polygon[(index + 1) % n];
        let side = orient2d(a, b, point);
        let crosses = (a.y > point.y) != (b.y > point.y);
        if crosses {
            match side {
                Sign::Zero => return None,
                Sign::Positive if b.y > a.y => inside = !inside,
                Sign::Negative if b.y < a.y => inside = !inside,
                _ => {}
            }
        } else if side == Sign::Zero {
            let (low, high) = if a.x <= b.x { (a, b) } else { (b, a) };
            let within = point.x >= low.x && point.x <= high.x;
            if within && (a.y - point.y).abs() < f64::EPSILON * 4.0 {
                // numeric-const: collinear-on-segment test
                return None;
            }
        }
    }
    Some(inside)
}

#[cfg(test)]
mod trim_tests {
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

    #[test]
    fn a_line_through_the_square_is_clipped_to_it() {
        let runs = trim_polyline(&[Vec2::new(-1.0, 0.5), Vec2::new(2.0, 0.5)], &square());
        assert_eq!(runs.len(), 1);
        assert!((runs[0][0] - Vec2::new(0.0, 0.5)).length() < 1e-15);
        assert!((runs[0][1] - Vec2::new(1.0, 0.5)).length() < 1e-15);
    }

    #[test]
    fn two_inside_runs_are_separated() {
        let polyline = [
            Vec2::new(-1.0, 0.5),
            Vec2::new(0.5, 0.5),
            Vec2::new(2.0, 0.5),
            Vec2::new(2.0, 0.25),
            Vec2::new(0.5, 0.25),
            Vec2::new(-0.5, 0.25),
        ];
        let runs = trim_polyline(&polyline, &square());
        assert_eq!(runs.len(), 2, "{runs:?}");
        assert!((runs[0][0] - Vec2::new(0.0, 0.5)).length() < 1e-15);
        assert!((runs[0][runs[0].len() - 1] - Vec2::new(1.0, 0.5)).length() < 1e-15);
        assert!((runs[1][0] - Vec2::new(1.0, 0.25)).length() < 1e-15);
        assert!((runs[1][runs[1].len() - 1] - Vec2::new(0.0, 0.25)).length() < 1e-15);
    }

    #[test]
    fn fully_inside_and_fully_outside() {
        let inside = trim_polyline(&[Vec2::new(0.25, 0.25), Vec2::new(0.75, 0.75)], &square());
        assert_eq!(inside.len(), 1);
        let outside = trim_polyline(&[Vec2::new(2.0, 2.0), Vec2::new(3.0, 3.0)], &square());
        assert!(outside.is_empty());
    }
}

/// Split `polygon` by every curve in sequence, returning all resulting
/// pieces.
///
/// Each curve is expected to enter and leave a piece at most once (the
/// face-face intersection case). A curve that does not cross a piece leaves it
/// unchanged.
#[must_use]
pub fn split_by_curves(polygon: &[Vec2], curves: &[Vec<Vec2>]) -> Vec<Vec<Vec2>> {
    let mut pieces = vec![polygon.to_vec()];
    for curve in curves {
        let mut next = Vec::with_capacity(pieces.len() + 1);
        for piece in pieces {
            match split_polygon(&piece, curve) {
                Some((first, second)) => {
                    next.push(first);
                    next.push(second);
                }
                None => next.push(piece),
            }
        }
        pieces = next;
    }
    pieces
}

#[cfg(test)]
mod split_by_curves_tests {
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
    fn one_chord_gives_two_pieces() {
        let pieces = split_by_curves(
            &square(),
            &[vec![Vec2::new(0.5, -1.0), Vec2::new(0.5, 2.0)]],
        );
        assert_eq!(pieces.len(), 2);
        assert!((area(&pieces[0]).abs() + area(&pieces[1]).abs() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn two_crossing_chords_give_four_pieces() {
        let pieces = split_by_curves(
            &square(),
            &[
                vec![Vec2::new(0.5, -1.0), Vec2::new(0.5, 2.0)],
                vec![Vec2::new(-1.0, 0.5), Vec2::new(2.0, 0.5)],
            ],
        );
        assert_eq!(pieces.len(), 4, "{pieces:?}");
        let total: f64 = pieces.iter().map(|piece| area(piece).abs()).sum();
        assert!((total - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_non_crossing_curve_changes_nothing() {
        let pieces = split_by_curves(&square(), &[vec![Vec2::new(2.0, 2.0), Vec2::new(3.0, 3.0)]]);
        assert_eq!(pieces.len(), 1);
    }
}
