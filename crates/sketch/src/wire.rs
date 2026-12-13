//! Closed-wire extraction from sketch entities.
//!
//! [`extract_wire`] turns the `Line`/`Arc` entities of a [`Sketch`] into a
//! single closed profile ([`Wire`]): either a lone [`Entity::Circle`] becomes
//! [`Wire::Circle`], or the line/arc endpoints are clustered and walked as a
//! graph cycle whose edges are discretised into a [`Wire::Polygon`].
//! [`extract_wires`] returns *every* closed wire as a [`WireSet`], classifying
//! each wire by containment depth (see below) into outers and holes.
//!
//! # Choices and limits (this slice)
//!
//! * [`extract_wire`] succeeds iff the sketch contains exactly one wire in
//!   total (an outer with no holes); any other count is
//!   [`WireError::MultipleWires`], as before. [`extract_wires`] has no such
//!   limit.
//! * [`Entity::Circle`] entities are standalone wires and may be mixed with
//!   line/arc cycles in [`extract_wires`] (a circle inside a polygon is its
//!   hole, a disjoint circle is another outer, and so on). For
//!   [`extract_wire`] a mixed sketch now simply contains more than one wire
//!   and reports [`WireError::MultipleWires`] (previously
//!   [`WireError::UnsupportedEntity`]).
//! * Containment depth of a wire is the number of *other* wires strictly
//!   containing a sample point of the wire (its centre for a circle, its
//!   first vertex for a polygon), tested by even-odd point-in-polygon
//!   against polygons and centre-distance against circles. Even depth is an
//!   outer, odd depth is a hole; a hole belongs to the tightest (smallest
//!   area) outer containing it, so an island inside a hole is its own outer
//!   and carries its own holes. Outers are ordered by descending area and
//!   each outer's holes likewise. A sample point exactly on another wire's
//!   boundary counts as not contained; likewise wires that cross each
//!   other (rather than nest or stay disjoint) have no well-defined depth
//!   and their classification is unspecified.
//! * Shared edges: before the degree checks below, every segment is split
//!   at any vertex lying on it (so partial overlaps are cut at their ends)
//!   and atomic subsegments used twice -- in either direction -- cancel by
//!   parity. The remaining graph is then re-walked, so two rectangles
//!   drawn sharing a full (or partial) edge segment, with that segment
//!   present once per rectangle, merge into the symmetric-difference
//!   outline: adjacent rectangles become their union, and an outer plus a
//!   bore sharing an edge become the single outline of outer minus bore
//!   (a C-shaped / notched profile: one outer, no hole). A shared edge
//!   drawn only once is not used twice, so it stays a chord of the planar
//!   graph and still reports [`WireError::BranchingWire`] (it is
//!   indistinguishable from a T-junction stem). A vertex that merely
//!   touches another boundary at a single point (no overlapped subsegment
//!   to cancel) likewise becomes a degree-4 node after splitting and
//!   reports [`WireError::BranchingWire`]. Two coincident copies of a
//!   whole wire cancel entirely and report
//!   [`WireError::DegenerateWire`].
//! * A `Point` entity that coincides (within `tol`) with a line/arc endpoint
//!   cluster is ignored. A `Point` entity that is not an endpoint of any
//!   line/arc is [`WireError::UnsupportedEntity`] (rather than being silently
//!   dropped), because it cannot contribute to a boundary.
//! * `tol` (millimetres) serves two roles: endpoints closer than `tol` are
//!   clustered into the same graph node, and arcs are discretised so their
//!   chord sagitta does not exceed `tol`. Features smaller than `tol`
//!   therefore merge or collapse.
//! * Clustering is greedy `O(n^2)` against running cluster means (sketches
//!   are small); a chain of points each within `tol` of a drifting mean can
//!   in principle merge endpoints farther than `tol` apart.
//! * Degree errors (after shared-edge cancellation, above) take
//!   precedence in this order: branching (degree > 2) before open
//!   (degree 1). So a T-junction whose stem is a stub reports
//!   [`WireError::BranchingWire`], not `OpenWire`.
//! * [`extract_wire`] reports [`WireError::MultipleWires`] before any cycle
//!   is checked for self-intersection; [`extract_wires`] checks each wire
//!   and reports the first [`WireError::SelfIntersecting`] it finds.
//! * Self-intersection is only a *proper* crossing test (exact
//!   `plumb_math::orient2d`): collinear overlaps are resolved by the
//!   shared-edge cancellation above, and a vertex lying exactly on a
//!   non-adjacent edge is split there, so a pinched single wire reports
//!   [`WireError::BranchingWire`] instead of `SelfIntersecting`.
//! * Polygon orientation is normalised to counter-clockwise (positive signed
//!   area); a clockwise walk is reversed.
//! * Arc sweep is taken as stored (`end_angle - start_angle`, directed); it
//!   is not normalised into `[0, 2*pi)`. A zero-sweep arc, a zero-length
//!   line, and a segment whose endpoints cluster together are degenerate.

use std::fmt;

use plumb_math::{Sign, Vec2, orient2d};

use crate::constraints::{PointRef, point_position};
use crate::{Entity, Sketch};

/// Minimum number of chords used to discretise a non-degenerate arc.
const MIN_ARC_SEGMENTS: usize = 1;
/// Maximum number of chords used to discretise one arc.
const MAX_ARC_SEGMENTS: usize = 4096; // numeric-const: cap on discretised arc segments per entity
/// Strict-interior bounds (as a chord parameter) for a touch point that
/// splits a chord: endpoints themselves are already graph nodes.
const SPLIT_PARAM_MIN: f64 = 1e-12; // numeric-const: strict-interior lower bound for split parameters
const SPLIT_PARAM_MAX: f64 = 1.0 - 1e-12; // numeric-const: strict-interior upper bound for split parameters

/// A closed profile extracted from a sketch.
///
/// `Polygon` points are ordered boundary points with no duplicate closing
/// point, wound counter-clockwise. Arcs appear as their discretised chords.
#[derive(Clone, Debug, PartialEq)]
pub enum Wire {
    /// Ordered boundary points (no duplicate closing point), CCW.
    Polygon(Vec<Vec2>),
    /// A full circle.
    Circle {
        /// Centre in sketch coordinates (millimetres).
        center: Vec2,
        /// Radius in millimetres.
        radius: f64,
    },
}

/// All closed wires of a sketch, classified by containment depth.
///
/// `holes.len() == outers.len()` always, and `holes[i]` holds the hole wires
/// belonging to `outers[i]`: the tightest (smallest-area) outer strictly
/// containing the hole's sample point (see the module docs for the depth
/// convention). An island inside a hole is its own outer (even depth) and
/// appears in `outers` alongside the outermost loop, carrying its own holes.
///
/// Ordering is deterministic: outers are sorted by descending area and each
/// `holes[i]` list is likewise sorted by descending area, so the result does
/// not depend on sketch entity order. Every wire is counter-clockwise (see
/// [`Wire`]).
#[derive(Clone, Debug, PartialEq)]
pub struct WireSet {
    /// Even-containment-depth wires (outermost loops and islands).
    pub outers: Vec<Wire>,
    /// `holes[i]` are the odd-depth hole wires of `outers[i]`.
    pub holes: Vec<Vec<Wire>>,
}

impl WireSet {
    /// Total number of wires (outers plus all holes).
    #[must_use]
    pub fn wire_count(&self) -> usize {
        self.outers.len() + self.holes.iter().map(Vec::len).sum::<usize>()
    }
}

/// Why [`extract_wire`] / [`extract_wires`] could not produce a wire.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WireError {
    /// The sketch contains no entities (or no line/arc segments at all).
    Empty,
    /// A zero-length line, zero radius, non-finite parameter, invalid `tol`,
    /// or a cycle whose signed area is exactly zero.
    DegenerateWire,
    /// An endpoint cluster has degree 1: the contour is not closed.
    OpenWire,
    /// An endpoint cluster has degree > 2: edges branch at a node.
    BranchingWire,
    /// The entities form more than one disjoint closed cycle.
    MultipleWires,
    /// Non-adjacent discretised segments properly cross.
    SelfIntersecting,
    /// An entity kind cannot form part of the requested wire in this slice
    /// (a circle mixed with other entities, or an orphan `Point` entity).
    UnsupportedEntity,
}

impl fmt::Display for WireError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Self::Empty => "sketch contains no entities to extract a wire from",
            Self::DegenerateWire => "sketch does not form a non-degenerate closed wire",
            Self::OpenWire => "sketch contour is open (an endpoint has degree 1)",
            Self::BranchingWire => "sketch contour branches (an endpoint has degree > 2)",
            Self::MultipleWires => "sketch contains more than one disjoint closed wire",
            Self::SelfIntersecting => "wire boundary segments properly cross each other",
            Self::UnsupportedEntity => {
                "sketch contains an entity that cannot be part of a wire in this slice"
            }
        };
        f.write_str(message)
    }
}

impl std::error::Error for WireError {}

/// Signed area of `wire`.
///
/// Polygons use the shoelace formula, so a counter-clockwise polygon (as
/// produced by [`extract_wire`]) has positive area and a manually built
/// clockwise polygon has negative area. A circle returns `pi * r^2`
/// (positive for any non-zero radius).
#[must_use]
pub fn wire_area(wire: &Wire) -> f64 {
    match wire {
        Wire::Polygon(points) => {
            let mut twice_area = 0.0;
            for (a, b) in edges(points) {
                twice_area += a.cross(b);
            }
            twice_area * 0.5
        }
        Wire::Circle { radius, .. } => std::f64::consts::PI * radius * radius,
    }
}

/// Extract the single closed wire of `sketch`.
///
/// `tol` is in millimetres and bounds both endpoint clustering and arc
/// chord sagitta (see the module docs). A single valid `Circle` entity
/// (and no other line/arc entities) yields [`Wire::Circle`]; otherwise the
/// `Line`/`Arc` entities must form exactly one closed cycle, returned as
/// a counter-clockwise [`Wire::Polygon`] with no duplicate closing point.
///
/// This succeeds iff the sketch contains exactly one wire in total (see
/// [`extract_wires`]); zero wires is [`WireError::Empty`] and more than one
/// is [`WireError::MultipleWires`]. Preserved from the single-wire version:
/// `MultipleWires` is reported before any wire is checked for
/// self-intersection.
pub fn extract_wire(sketch: &Sketch, tol: f64) -> Result<Wire, WireError> {
    let raw = collect_raw_wires(sketch, tol)?;
    match raw.len() {
        0 => Err(WireError::Empty),
        1 => finalize_wire(raw.into_iter().next().expect("one raw wire")),
        _ => Err(WireError::MultipleWires),
    }
}

/// Extract every closed wire of `sketch` as a classified [`WireSet`].
///
/// `tol` has the same meaning as for [`extract_wire`]. `Circle` entities
/// are standalone wires and may be mixed with line/arc cycles: every
/// `Line`/`Arc` connected component must be a single closed cycle, and
/// each cycle and circle becomes one wire, classified by containment
/// depth into outers and holes (module docs). Open, branching, degenerate
/// or self-intersecting components fail as in [`extract_wire`].
pub fn extract_wires(sketch: &Sketch, tol: f64) -> Result<WireSet, WireError> {
    let raw = collect_raw_wires(sketch, tol)?;
    let mut wires = Vec::with_capacity(raw.len());
    for wire in raw {
        wires.push(finalize_wire(wire)?);
    }
    Ok(classify_wires(wires))
}

/// Classify `wires` (already finalised) into outers and their holes by
/// containment depth; see the module docs for the convention.
fn classify_wires(wires: Vec<Wire>) -> WireSet {
    // Depth of each wire: how many other wires strictly contain its
    // sample point. Even depth -> outer, odd depth -> hole.
    let mut is_outer: Vec<bool> = Vec::with_capacity(wires.len());
    for (index, wire) in wires.iter().enumerate() {
        let sample = sample_point(wire);
        let depth = wires
            .iter()
            .enumerate()
            .filter(|&(other, container)| {
                other != index && wire_strictly_contains(container, sample)
            })
            .count();
        is_outer.push(depth % 2 == 0);
    }

    // Outers first, descending area, each with its (initially empty) holes.
    let mut outer_order: Vec<usize> = (0..wires.len()).filter(|&i| is_outer[i]).collect();
    outer_order.sort_by(|&a, &b| {
        wire_area(&wires[b])
            .total_cmp(&wire_area(&wires[a]))
            .then(a.cmp(&b))
    });
    let mut outers: Vec<Wire> = Vec::with_capacity(outer_order.len());
    let mut holes: Vec<Vec<Wire>> = Vec::with_capacity(outer_order.len());
    for &index in &outer_order {
        outers.push(wires[index].clone());
        holes.push(Vec::new());
    }

    // Holes, descending area so each list is deterministic: assign each to
    // the tightest outer strictly containing its sample point.
    let mut hole_order: Vec<usize> = (0..wires.len()).filter(|&i| !is_outer[i]).collect();
    hole_order.sort_by(|&a, &b| {
        wire_area(&wires[b])
            .total_cmp(&wire_area(&wires[a]))
            .then(a.cmp(&b))
    });
    for index in hole_order {
        let hole = wires[index].clone();
        let sample = sample_point(&hole);
        let parent = outers
            .iter()
            .enumerate()
            .filter(|(_, outer)| wire_strictly_contains(outer, sample))
            .min_by(|(ia, a), (ib, b)| wire_area(a).total_cmp(&wire_area(b)).then(ia.cmp(ib)))
            .map(|(position, _)| position);
        match parent {
            Some(position) => holes[position].push(hole),
            // No containing outer (only possible for crossing wires, whose
            // classification is unspecified): promote to its own outer.
            None => {
                outers.push(hole);
                holes.push(Vec::new());
            }
        }
    }
    WireSet { outers, holes }
}

/// The point representing `wire` for containment tests: a circle's centre
/// (strictly interior), a polygon's first vertex.
fn sample_point(wire: &Wire) -> Vec2 {
    match wire {
        Wire::Polygon(points) => points.first().copied().unwrap_or(Vec2::ZERO),
        Wire::Circle { center, .. } => *center,
    }
}

/// Whether `point` lies strictly inside `wire`. A point on the boundary
/// (on a polygon edge, or at exactly a circle's radius) is not contained.
fn wire_strictly_contains(wire: &Wire, point: Vec2) -> bool {
    match wire {
        Wire::Circle { center, radius } => (point - *center).length_squared() < radius * radius,
        Wire::Polygon(points) => {
            if points.len() < 3 {
                return false;
            }
            if edges(points).any(|(a, b)| point_on_segment(point, a, b)) {
                return false;
            }
            // Even-odd ray casting along +x; boundary points excluded above.
            let mut inside = false;
            for (a, b) in edges(points) {
                if (a.y > point.y) != (b.y > point.y) {
                    let x_crossing = a.x + (point.y - a.y) * (b.x - a.x) / (b.y - a.y);
                    if point.x < x_crossing {
                        inside = !inside;
                    }
                }
            }
            inside
        }
    }
}

/// Whether `point` lies exactly on segment `a`--`b` (exact `orient2d`).
fn point_on_segment(point: Vec2, a: Vec2, b: Vec2) -> bool {
    orient2d(a, b, point) == Sign::Zero
        && point.x >= a.min(b).x
        && point.x <= a.max(b).x
        && point.y >= a.min(b).y
        && point.y <= a.max(b).y
}

/// Check one raw wire (self-intersection, then non-zero area) and normalise
/// polygon orientation to counter-clockwise.
fn finalize_wire(wire: Wire) -> Result<Wire, WireError> {
    match wire {
        Wire::Circle { .. } => Ok(wire),
        Wire::Polygon(mut polygon) => {
            if polygon.iter().any(|p| !p.is_finite()) {
                return Err(WireError::DegenerateWire);
            }
            // Crossing is checked before the zero-area test so that a bowtie
            // (whose signed lobes cancel to zero area) reports
            // SelfIntersecting.
            if has_self_intersection(&polygon) {
                return Err(WireError::SelfIntersecting);
            }
            let area = wire_area(&Wire::Polygon(polygon.clone()));
            if !area.is_finite() || area == 0.0 || polygon.len() < 3 {
                return Err(WireError::DegenerateWire);
            }
            if area < 0.0 {
                polygon.reverse();
            }
            Ok(Wire::Polygon(polygon))
        }
    }
}

/// Collect every raw closed wire (polygons not yet intersection/area
/// checked or re-oriented; circles as-is), in walk order then circle
/// entity order. Error precedence: degree errors (branching, then open)
/// during collection, as documented at the top of this module.
fn collect_raw_wires(sketch: &Sketch, tol: f64) -> Result<Vec<Wire>, WireError> {
    if sketch.entities.is_empty() {
        return Err(WireError::Empty);
    }
    if !tol.is_finite() || tol <= 0.0 {
        return Err(WireError::DegenerateWire);
    }
    if sketch.entities.iter().any(|entity| !entity.is_valid()) {
        return Err(WireError::DegenerateWire);
    }

    // Every circle entity is a standalone wire (its classification into
    // outer/hole happens later); collect them up front.
    let circles: Vec<Wire> = sketch
        .entities
        .iter()
        .filter_map(|entity| match *entity {
            Entity::Circle { center, radius } => Some(Wire::Circle { center, radius }),
            _ => None,
        })
        .collect();

    // Collect segments and stray points. Endpoints come from
    // `constraints::point_position`, so arcs use the same derived-endpoint
    // definition as the constraint system.
    let mut clusters: Vec<Cluster> = Vec::new();
    let mut segments: Vec<Segment> = Vec::new();
    let mut points: Vec<Vec2> = Vec::new();
    for entity in &sketch.entities {
        match *entity {
            Entity::Point(p) => points.push(p),
            Entity::Line { start, end } => {
                if (start - end).length_squared() == 0.0 {
                    return Err(WireError::DegenerateWire);
                }
                let a = cluster_for(&mut clusters, start, tol);
                let b = cluster_for(&mut clusters, end, tol);
                segments.push(Segment {
                    start_cluster: a,
                    end_cluster: b,
                    points: vec![start, end],
                });
            }
            Entity::Arc {
                center,
                radius,
                start_angle,
                end_angle,
            } => {
                let sweep = end_angle - start_angle;
                if sweep == 0.0 {
                    return Err(WireError::DegenerateWire);
                }
                let (Some(start), Some(end)) = (
                    point_position(entity, PointRef::Start),
                    point_position(entity, PointRef::End),
                ) else {
                    return Err(WireError::UnsupportedEntity);
                };
                let a = cluster_for(&mut clusters, start, tol);
                let b = cluster_for(&mut clusters, end, tol);
                let arc_points = discretise_arc(center, radius, start_angle, end_angle, sweep, tol);
                segments.push(Segment {
                    start_cluster: a,
                    end_cluster: b,
                    points: arc_points,
                });
            }
            // Collected up front as standalone wires.
            Entity::Circle { .. } => {}
        }
    }

    // Documented choice: a point coinciding with an endpoint cluster is
    // ignored; any other point cannot lie on the boundary.
    for point in &points {
        let coincides = clusters
            .iter()
            .any(|cluster| cluster.representative().distance(*point) <= tol);
        if !coincides {
            return Err(WireError::UnsupportedEntity);
        }
    }
    if segments.is_empty() {
        // Only circle wires (any stray point already failed above).
        return if circles.is_empty() {
            Err(WireError::Empty)
        } else {
            Ok(circles)
        };
    }

    // Replace segment endpoints by final cluster representatives so the
    // walked polygon has no near-duplicate vertices at shared nodes.
    for segment in &mut segments {
        let last_index = segment.points.len().saturating_sub(1);
        segment.points[0] = clusters[segment.start_cluster].representative();
        if last_index > 0 {
            segment.points[last_index] = clusters[segment.end_cluster].representative();
        }
    }

    if segments
        .iter()
        .any(|segment| segment.start_cluster == segment.end_cluster)
    {
        return Err(WireError::DegenerateWire);
    }

    // Shared-edge resolution (module docs): split at touch points, cancel
    // atomic subsegments used twice (either direction), and rebuild the
    // graph nodes from what remains. This must precede the degree checks:
    // a duplicated shared edge would otherwise read as branching.
    let (shared_clusters, shared_segments) = split_and_cancel_shared_segments(&segments, tol)?;
    clusters = shared_clusters;
    segments = shared_segments;

    let mut degrees = vec![0usize; clusters.len()];
    for segment in &segments {
        degrees[segment.start_cluster] += 1;
        degrees[segment.end_cluster] += 1;
    }
    // Branching takes precedence over openness (module docs).
    if degrees.iter().any(|&degree| degree > 2) {
        return Err(WireError::BranchingWire);
    }
    if degrees.contains(&1) {
        return Err(WireError::OpenWire);
    }

    // Walk every cycle. Every cluster has degree 2, so at each node the
    // next segment is the incident one that is not the previous segment
    // (this also handles a two-segment digon between the same pair of
    // nodes). Components are walked in segment order.
    let mut adjacency: Vec<Vec<(usize, usize)>> = vec![Vec::new(); clusters.len()];
    for (index, segment) in segments.iter().enumerate() {
        adjacency[segment.start_cluster].push((index, segment.end_cluster));
        adjacency[segment.end_cluster].push((index, segment.start_cluster));
    }
    let mut visited = vec![false; segments.len()];
    let mut raw_wires: Vec<Wire> = Vec::new();
    for first in 0..segments.len() {
        if visited[first] {
            continue;
        }
        let start_cluster = segments[first].start_cluster;
        let mut ordered: Vec<(usize, bool)> = Vec::new();
        let mut current = start_cluster;
        let mut previous: Option<usize> = None;
        while !(current == start_cluster && previous.is_some()) {
            let Some(&(next, other)) = adjacency[current]
                .iter()
                .find(|&&(index, _)| Some(index) != previous)
            else {
                return Err(WireError::OpenWire);
            };
            if visited[next] {
                return Err(WireError::DegenerateWire);
            }
            visited[next] = true;
            ordered.push((next, segments[next].start_cluster == current));
            previous = Some(next);
            current = other;
        }

        // Concatenate discretised segments along the walk, dropping each
        // segment's final point (it is the next segment's first point, and
        // the last segment's final point would duplicate the closing point).
        let mut polygon: Vec<Vec2> = Vec::new();
        for &(index, forward) in &ordered {
            let pts = &segments[index].points;
            if forward {
                polygon.extend_from_slice(&pts[..pts.len().saturating_sub(1)]);
            } else {
                polygon.extend(pts.iter().rev().take(pts.len().saturating_sub(1)).copied());
            }
        }
        raw_wires.push(Wire::Polygon(polygon));
    }
    raw_wires.extend(circles);
    Ok(raw_wires)
}

/// Split every segment at vertices lying on it and cancel subsegments
/// used twice (see the module docs), returning rebuilt endpoint clusters
/// and atomic segments over them.
///
/// Each discretised chord is cut at every vertex of every segment that
/// lies strictly inside it (within `tol`), which turns partial overlaps
/// into atomic subsegments whose endpoints coincide. Atomic subsegments
/// are then grouped by unordered endpoint pair (endpoints matching
/// within `tol`, either orientation): groups with an even use count
/// cancel entirely, groups with an odd count keep their first use.
/// Proper crossings are deliberately not split points, so a bowtie still
/// walks as one cycle and reports [`WireError::SelfIntersecting`].
fn split_and_cancel_shared_segments(
    segments: &[Segment],
    tol: f64,
) -> Result<(Vec<Cluster>, Vec<Segment>), WireError> {
    let tol_squared = tol * tol;

    // Touch candidates: every discretised vertex of every segment.
    let mut candidates: Vec<Vec2> = Vec::new();
    for segment in segments {
        candidates.extend(segment.points.iter().copied());
    }

    // Atomic subsegments after splitting each chord at interior touches.
    let mut atomic: Vec<(Vec2, Vec2)> = Vec::new();
    for segment in segments {
        for chord in segment.points.windows(2) {
            let (a, b) = (chord[0], chord[1]);
            let direction = b - a;
            let length_squared = direction.length_squared();
            if length_squared == 0.0 {
                continue;
            }
            let lo = a.min(b);
            let hi = a.max(b);
            let mut splits: Vec<(f64, Vec2)> = Vec::new();
            for &point in &candidates {
                // Cheap bounding-box reject (expanded by `tol`) first.
                if point.x < lo.x - tol
                    || point.x > hi.x + tol
                    || point.y < lo.y - tol
                    || point.y > hi.y + tol
                {
                    continue;
                }
                if (point - a).length_squared() <= tol_squared
                    || (point - b).length_squared() <= tol_squared
                {
                    continue;
                }
                let parameter = (point - a).dot(direction) / length_squared;
                if parameter <= SPLIT_PARAM_MIN || parameter >= SPLIT_PARAM_MAX {
                    continue;
                }
                let closest = a + direction * parameter;
                if (point - closest).length_squared() > tol_squared {
                    continue;
                }
                splits.push((parameter, point));
            }
            splits.sort_by(|left, right| left.0.total_cmp(&right.0));
            let mut chain: Vec<Vec2> = vec![a];
            for &(_, point) in &splits {
                let duplicate = chain
                    .last()
                    .is_some_and(|last| (point - *last).length_squared() <= tol_squared);
                if !duplicate {
                    chain.push(point);
                }
            }
            if chain
                .last()
                .is_some_and(|last| (b - *last).length_squared() > 0.0)
            {
                chain.push(b);
            }
            for piece in chain.windows(2) {
                if (piece[1] - piece[0]).length_squared() > 0.0 {
                    atomic.push((piece[0], piece[1]));
                }
            }
        }
    }

    // Parity cancellation across both orientations: group by unordered
    // endpoint pair (within `tol`), drop even-count groups entirely and
    // keep the first use of odd-count groups.
    struct UsageGroup {
        a: Vec2,
        b: Vec2,
        count: usize,
        first: usize,
    }
    let mut groups: Vec<UsageGroup> = Vec::new();
    for (index, &(a, b)) in atomic.iter().enumerate() {
        let found = groups.iter().position(|group| {
            ((group.a - a).length_squared() <= tol_squared
                && (group.b - b).length_squared() <= tol_squared)
                || ((group.a - b).length_squared() <= tol_squared
                    && (group.b - a).length_squared() <= tol_squared)
        });
        match found {
            Some(position) => groups[position].count += 1,
            None => groups.push(UsageGroup {
                a,
                b,
                count: 1,
                first: index,
            }),
        }
    }
    let retained: Vec<(Vec2, Vec2)> = groups
        .iter()
        .filter(|group| group.count % 2 == 1)
        .map(|group| atomic[group.first])
        .collect();
    if retained.is_empty() {
        // Every boundary cancelled (e.g. two coincident copies of one
        // closed wire): nothing remains to walk.
        return Err(WireError::DegenerateWire);
    }

    // Rebuild endpoint clusters over the retained atomics and rebase
    // their endpoints on the final representatives, exactly as the
    // entity-level segments were rebased before this step.
    let mut clusters: Vec<Cluster> = Vec::new();
    let mut rebuilt: Vec<Segment> = Vec::with_capacity(retained.len());
    for (a, b) in retained {
        let start_cluster = cluster_for(&mut clusters, a, tol);
        let end_cluster = cluster_for(&mut clusters, b, tol);
        if start_cluster == end_cluster {
            continue;
        }
        rebuilt.push(Segment {
            start_cluster,
            end_cluster,
            points: vec![a, b],
        });
    }
    if rebuilt.is_empty() {
        return Err(WireError::DegenerateWire);
    }
    for segment in &mut rebuilt {
        segment.points[0] = clusters[segment.start_cluster].representative();
        segment.points[1] = clusters[segment.end_cluster].representative();
    }
    Ok((clusters, rebuilt))
}

/// One endpoint cluster: the running mean of its member points.
#[derive(Clone, Copy, Debug)]
struct Cluster {
    sum: Vec2,
    count: usize,
}

impl Cluster {
    fn new(point: Vec2) -> Self {
        Self {
            sum: point,
            count: 1,
        }
    }

    fn representative(&self) -> Vec2 {
        self.sum / self.count as f64
    }
}

/// Greedy `O(n)` scan over existing clusters (so `O(n^2)` overall): return
/// the index of the first cluster whose representative is within `tol` of
/// `point`, updating its mean, or create a new cluster.
fn cluster_for(clusters: &mut Vec<Cluster>, point: Vec2, tol: f64) -> usize {
    let found = clusters
        .iter()
        .position(|cluster| cluster.representative().distance(point) <= tol);
    match found {
        Some(index) => {
            clusters[index].sum += point;
            clusters[index].count += 1;
            index
        }
        None => {
            clusters.push(Cluster::new(point));
            clusters.len() - 1
        }
    }
}

/// A line or arc segment between two endpoint clusters. `points` are the
/// discretised points from the entity's start to its end, inclusive.
#[derive(Clone, Debug)]
struct Segment {
    start_cluster: usize,
    end_cluster: usize,
    points: Vec<Vec2>,
}

/// Number of chords for an arc: `ceil(|sweep| / (2*acos(1 - tol/r)))`,
/// clamped to [`MIN_ARC_SEGMENTS`]..=[`MAX_ARC_SEGMENTS`].
fn arc_segment_count(sweep_abs: f64, radius: f64, tol: f64) -> usize {
    let step = 2.0 * (1.0 - tol / radius).clamp(-1.0, 1.0).acos();
    if (step.partial_cmp(&(0.0)) != Some(std::cmp::Ordering::Greater)) || !step.is_finite() {
        // `tol` is below f64 resolution at this radius: use the cap.
        return MAX_ARC_SEGMENTS;
    }
    let raw = (sweep_abs / step).ceil();
    if !raw.is_finite() || raw >= MAX_ARC_SEGMENTS as f64 {
        MAX_ARC_SEGMENTS
    } else if raw <= MIN_ARC_SEGMENTS as f64 {
        MIN_ARC_SEGMENTS
    } else {
        // Safe: raw is finite and strictly between the two bounds.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let count = raw as usize;
        count.clamp(MIN_ARC_SEGMENTS, MAX_ARC_SEGMENTS)
    }
}

/// Discretise an arc into `n + 1` points, endpoints included exactly
/// (parameterised at `start_angle`/`end_angle` themselves).
fn discretise_arc(
    center: Vec2,
    radius: f64,
    start_angle: f64,
    end_angle: f64,
    sweep: f64,
    tol: f64,
) -> Vec<Vec2> {
    let count = arc_segment_count(sweep.abs(), radius, tol);
    let mut points = Vec::with_capacity(count + 1);
    for i in 0..=count {
        let angle = if i == 0 {
            start_angle
        } else if i == count {
            end_angle
        } else {
            start_angle + sweep * (i as f64 / count as f64)
        };
        points.push(Vec2::new(
            center.x + radius * angle.cos(),
            center.y + radius * angle.sin(),
        ));
    }
    points
}

/// Cyclic consecutive point pairs of a polygon.
fn edges(points: &[Vec2]) -> impl Iterator<Item = (Vec2, Vec2)> + '_ {
    let count = points.len();
    (0..count).map(move |i| (points[i], points[(i + 1) % count]))
}

/// Whether two segments properly cross: each segment's endpoints lie on
/// strictly opposite sides of the other segment (exact `orient2d`).
fn segments_properly_cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> bool {
    fn opposite(p: Sign, q: Sign) -> bool {
        (p == Sign::Positive && q == Sign::Negative) || (p == Sign::Negative && q == Sign::Positive)
    }
    opposite(orient2d(a, b, c), orient2d(a, b, d)) && opposite(orient2d(c, d, a), orient2d(c, d, b))
}

/// `O(m^2)` proper-crossing scan over polygon edges, skipping adjacent
/// edge pairs (which share an endpoint by construction).
fn has_self_intersection(polygon: &[Vec2]) -> bool {
    let count = polygon.len();
    if count < 4 {
        return false;
    }
    // Cheap bounding-box reject before the exact predicates.
    let boxes: Vec<(Vec2, Vec2)> = edges(polygon).map(|(a, b)| (a.min(b), b.max(a))).collect();
    for i in 0..count {
        for j in (i + 1)..count {
            let adjacent = j == i + 1 || (i == 0 && j == count - 1);
            if adjacent {
                continue;
            }
            let (lo_i, hi_i) = boxes[i];
            let (lo_j, hi_j) = boxes[j];
            if hi_i.x < lo_j.x || hi_j.x < lo_i.x || hi_i.y < lo_j.y || hi_j.y < lo_i.y {
                continue;
            }
            let a = polygon[i];
            let b = polygon[(i + 1) % count];
            let c = polygon[j];
            let d = polygon[(j + 1) % count];
            if segments_properly_cross(a, b, c, d) {
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOL: f64 = 1e-6;

    fn line(x1: f64, y1: f64, x2: f64, y2: f64) -> Entity {
        Entity::Line {
            start: Vec2::new(x1, y1),
            end: Vec2::new(x2, y2),
        }
    }

    fn sketch_of(entities: Vec<Entity>) -> Sketch {
        let mut sketch = Sketch::new();
        for entity in entities {
            sketch.push(entity);
        }
        sketch
    }

    fn polygon_of(wire: &Wire) -> &Vec<Vec2> {
        match wire {
            Wire::Polygon(points) => points,
            Wire::Circle { .. } => panic!("expected a polygon wire"),
        }
    }

    /// Axis-aligned rectangle lines with corners `(x0, y0)`--`(x1, y1)`.
    fn rect_entities(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Entity> {
        vec![
            line(x0, y0, x1, y0),
            line(x1, y0, x1, y1),
            line(x1, y1, x0, y1),
            line(x0, y1, x0, y0),
        ]
    }

    /// 20x10 rectangle lines, optionally translated / in a custom order by
    /// the caller via `entities`.
    fn rectangle_entities(x0: f64, y0: f64) -> Vec<Entity> {
        vec![
            line(x0, y0, x0 + 20.0, y0),
            line(x0 + 20.0, y0, x0 + 20.0, y0 + 10.0),
            line(x0 + 20.0, y0 + 10.0, x0, y0 + 10.0),
            line(x0, y0 + 10.0, x0, y0),
        ]
    }

    #[test]
    fn rectangle_from_shuffled_reversed_lines_is_ccw_polygon() {
        // Shuffled order, two lines reversed relative to a CCW walk.
        let sketch = sketch_of(vec![
            line(20.0, 10.0, 0.0, 10.0),
            line(20.0, 0.0, 20.0, 10.0),
            line(0.0, 0.0, 20.0, 0.0),
            line(0.0, 10.0, 0.0, 0.0),
        ]);
        let wire = extract_wire(&sketch, TOL).expect("rectangle extracts");
        let points = polygon_of(&wire);
        assert_eq!(points.len(), 4);
        let mut sorted: Vec<(f64, f64)> = points.iter().map(|p| (p.x, p.y)).collect();
        sorted.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        assert_eq!(
            sorted,
            vec![(0.0, 0.0), (0.0, 10.0), (20.0, 0.0), (20.0, 10.0)]
        );
        let area = wire_area(&wire);
        assert!((area - 200.0).abs() < 1e-9, "area {area} != +200 (CCW)");
    }

    #[test]
    fn rounded_top_area_matches_analytic_to_discretisation() {
        // 20x10 rectangle topped by a semicircle of radius 10.
        let sketch = sketch_of(vec![
            line(0.0, 0.0, 20.0, 0.0),
            line(20.0, 0.0, 20.0, 10.0),
            Entity::Arc {
                center: Vec2::new(10.0, 10.0),
                radius: 10.0,
                start_angle: 0.0,
                end_angle: std::f64::consts::PI,
            },
            line(0.0, 10.0, 0.0, 0.0),
        ]);
        let wire = extract_wire(&sketch, TOL).expect("rounded top extracts");
        assert!(polygon_of(&wire).len() > 100);
        let expected = 200.0 + std::f64::consts::PI * 100.0 / 2.0;
        let err = (wire_area(&wire) - expected).abs();
        assert!(err < 5e-4, "area error {err} too large");
    }

    #[test]
    fn open_chain_is_open_wire() {
        // Rectangle missing its left side.
        let sketch = sketch_of(vec![
            line(0.0, 0.0, 20.0, 0.0),
            line(20.0, 0.0, 20.0, 10.0),
            line(20.0, 10.0, 0.0, 10.0),
        ]);
        assert_eq!(extract_wire(&sketch, TOL), Err(WireError::OpenWire));
    }

    #[test]
    fn t_junction_is_branching_wire() {
        // Rectangle with its bottom/top edges split at their midpoints and a
        // vertical stem between those midpoints: degree 3 at both midpoints.
        let sketch = sketch_of(vec![
            line(0.0, 0.0, 10.0, 0.0),
            line(10.0, 0.0, 20.0, 0.0),
            line(20.0, 0.0, 20.0, 10.0),
            line(20.0, 10.0, 10.0, 10.0),
            line(10.0, 10.0, 0.0, 10.0),
            line(0.0, 10.0, 0.0, 0.0),
            line(10.0, 0.0, 10.0, 10.0),
        ]);
        assert_eq!(extract_wire(&sketch, TOL), Err(WireError::BranchingWire));
    }

    #[test]
    fn single_circle_entity_is_circle_wire() {
        let sketch = sketch_of(vec![Entity::Circle {
            center: Vec2::new(5.0, 5.0),
            radius: 3.0,
        }]);
        let wire = extract_wire(&sketch, TOL).expect("circle extracts");
        assert_eq!(
            wire,
            Wire::Circle {
                center: Vec2::new(5.0, 5.0),
                radius: 3.0,
            }
        );
        let expected = std::f64::consts::PI * 9.0;
        assert!((wire_area(&wire) - expected).abs() < 1e-12);
    }

    #[test]
    fn bowtie_is_self_intersecting() {
        let sketch = sketch_of(vec![
            line(0.0, 0.0, 10.0, 10.0),
            line(10.0, 10.0, 10.0, 0.0),
            line(10.0, 0.0, 0.0, 10.0),
            line(0.0, 10.0, 0.0, 0.0),
        ]);
        assert_eq!(extract_wire(&sketch, TOL), Err(WireError::SelfIntersecting));
    }

    #[test]
    fn two_disjoint_rectangles_are_multiple_wires() {
        let mut entities = rectangle_entities(0.0, 0.0);
        entities.extend(rectangle_entities(30.0, 0.0));
        let sketch = sketch_of(entities);
        assert_eq!(extract_wire(&sketch, TOL), Err(WireError::MultipleWires));
    }

    #[test]
    fn empty_and_degenerate_inputs_are_errors() {
        assert_eq!(extract_wire(&Sketch::new(), TOL), Err(WireError::Empty));
        let zero_line = sketch_of(vec![line(1.0, 1.0, 1.0, 1.0)]);
        assert_eq!(
            extract_wire(&zero_line, TOL),
            Err(WireError::DegenerateWire)
        );
        let bad_radius = sketch_of(vec![Entity::Circle {
            center: Vec2::ZERO,
            radius: 0.0,
        }]);
        assert_eq!(
            extract_wire(&bad_radius, TOL),
            Err(WireError::DegenerateWire)
        );
    }

    #[test]
    fn orphan_point_and_mixed_circle_are_unsupported_but_coincident_point_is_ignored() {
        let mut orphan = rectangle_entities(0.0, 0.0);
        orphan.push(Entity::Point(Vec2::new(100.0, 100.0)));
        assert_eq!(
            extract_wire(&sketch_of(orphan), TOL),
            Err(WireError::UnsupportedEntity)
        );

        // A circle mixed with a rectangle is now two wires: the single-wire
        // API reports MultipleWires, while extract_wires classifies the
        // circle as the rectangle's hole (covered by the multi-loop tests).
        let mut mixed = rectangle_entities(0.0, 0.0);
        mixed.push(Entity::Circle {
            center: Vec2::new(10.0, 5.0),
            radius: 2.0,
        });
        assert_eq!(
            extract_wire(&sketch_of(mixed), TOL),
            Err(WireError::MultipleWires)
        );

        let mut coincident = rectangle_entities(0.0, 0.0);
        coincident.push(Entity::Point(Vec2::ZERO));
        let wire = extract_wire(&sketch_of(coincident), TOL).expect("coincident point ignored");
        assert_eq!(polygon_of(&wire).len(), 4);
    }

    #[test]
    fn plate_with_circle_hole_classifies_circle_as_hole() {
        let mut entities = rect_entities(0.0, 0.0, 40.0, 25.0);
        entities.push(Entity::Circle {
            center: Vec2::new(20.0, 12.5),
            radius: 3.0,
        });
        let sketch = sketch_of(entities);
        // Single-wire API keeps its old contract.
        assert_eq!(extract_wire(&sketch, TOL), Err(WireError::MultipleWires));

        let set = extract_wires(&sketch, TOL).expect("two wires extract");
        assert_eq!(set.wire_count(), 2);
        assert_eq!(set.outers.len(), 1);
        assert!((wire_area(&set.outers[0]) - 1000.0).abs() < 1e-9);
        assert_eq!(set.holes[0].len(), 1);
        assert_eq!(
            set.holes[0][0],
            Wire::Circle {
                center: Vec2::new(20.0, 12.5),
                radius: 3.0,
            }
        );
    }

    #[test]
    fn plate_with_rectangular_hole_classifies_polygon_as_hole() {
        let mut entities = rect_entities(0.0, 0.0, 40.0, 25.0);
        entities.extend(rect_entities(10.0, 5.0, 20.0, 15.0));
        let set = extract_wires(&sketch_of(entities), TOL).expect("plate with hole");
        assert_eq!(set.outers.len(), 1);
        assert_eq!(set.holes.len(), 1);
        assert_eq!(set.holes[0].len(), 1);
        // 10 x 10 hole, CCW-normalised like every polygon wire.
        assert!((wire_area(&set.holes[0][0]) - 100.0).abs() < 1e-9);
        assert!(wire_area(&set.holes[0][0]) > 0.0);
    }

    #[test]
    fn two_disjoint_squares_are_two_outers() {
        let mut entities = rect_entities(0.0, 0.0, 10.0, 10.0);
        entities.extend(rect_entities(20.0, 0.0, 30.0, 10.0));
        let set = extract_wires(&sketch_of(entities), TOL).expect("two squares");
        assert_eq!(set.outers.len(), 2);
        assert!(set.holes.iter().all(Vec::is_empty));
        assert_eq!(set.wire_count(), 2);
    }

    #[test]
    fn nested_island_is_its_own_outer_with_its_own_hole() {
        // Depths 0,1,2,3: outer 40x40, hole 30x30, island 20x20, hole 10x10.
        let mut entities = rect_entities(0.0, 0.0, 40.0, 40.0);
        entities.extend(rect_entities(5.0, 5.0, 35.0, 35.0));
        entities.extend(rect_entities(10.0, 10.0, 30.0, 30.0));
        entities.extend(rect_entities(15.0, 15.0, 25.0, 25.0));
        let set = extract_wires(&sketch_of(entities), TOL).expect("nested wires");
        assert_eq!(set.outers.len(), 2);
        // Descending area: the 40x40 loop first, then the 20x20 island.
        assert!((wire_area(&set.outers[0]) - 1600.0).abs() < 1e-9);
        assert!((wire_area(&set.outers[1]) - 400.0).abs() < 1e-9);
        assert_eq!(set.holes[0].len(), 1);
        assert!((wire_area(&set.holes[0][0]) - 900.0).abs() < 1e-9);
        assert_eq!(set.holes[1].len(), 1);
        assert!((wire_area(&set.holes[1][0]) - 100.0).abs() < 1e-9);
    }

    #[test]
    fn circle_outer_with_polygon_hole_and_disjoint_circles() {
        // Circle outer (r=20) with a 10x10 polygon hole inside it.
        let mut entities = vec![Entity::Circle {
            center: Vec2::ZERO,
            radius: 20.0,
        }];
        entities.extend(rect_entities(-5.0, -5.0, 5.0, 5.0));
        let set = extract_wires(&sketch_of(entities), TOL).expect("circle with hole");
        assert_eq!(set.outers.len(), 1);
        assert!(matches!(set.outers[0], Wire::Circle { .. }));
        assert_eq!(set.holes[0].len(), 1);
        assert!((wire_area(&set.holes[0][0]) - 100.0).abs() < 1e-9);

        // Two disjoint circles: two outers, no holes.
        let sketch = sketch_of(vec![
            Entity::Circle {
                center: Vec2::new(10.0, 0.0),
                radius: 3.0,
            },
            Entity::Circle {
                center: Vec2::new(-10.0, 0.0),
                radius: 3.0,
            },
        ]);
        let set = extract_wires(&sketch, TOL).expect("two circles");
        assert_eq!(set.outers.len(), 2);
        assert!(set.holes.iter().all(Vec::is_empty));
        assert_eq!(extract_wire(&sketch, TOL), Err(WireError::MultipleWires));
    }

    #[test]
    fn single_wires_still_extract_via_extract_wire() {
        // Lone circle: one outer, no holes, single-wire API unchanged.
        let sketch = sketch_of(vec![Entity::Circle {
            center: Vec2::new(5.0, 5.0),
            radius: 3.0,
        }]);
        let set = extract_wires(&sketch, TOL).expect("lone circle");
        assert_eq!(set.outers.len(), 1);
        assert!(set.holes[0].is_empty());
        assert!(extract_wire(&sketch, TOL).is_ok());

        // Lone polygon: one outer, no holes.
        let sketch = sketch_of(rect_entities(0.0, 0.0, 4.0, 3.0));
        let set = extract_wires(&sketch, TOL).expect("lone polygon");
        assert_eq!(set.outers.len(), 1);
        assert!(set.holes[0].is_empty());
        assert!(extract_wire(&sketch, TOL).is_ok());
    }

    /// Sorted `(x, y)` corners of a polygon wire, for order-free checks.
    fn sorted_corners(wire: &Wire) -> Vec<(f64, f64)> {
        let mut corners: Vec<(f64, f64)> = polygon_of(wire).iter().map(|p| (p.x, p.y)).collect();
        corners.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        corners.dedup();
        corners
    }

    #[test]
    fn adjacent_rectangles_sharing_full_edge_merge_into_single_outer() {
        // Two 10x10 squares sharing the full vertical edge x=10, drawn
        // once per square. The shared edge is traversed upward by the
        // left square and downward by the right square, so it cancels
        // and the union outline is the single 20x10 outer rectangle.
        let mut entities = rect_entities(0.0, 0.0, 10.0, 10.0);
        entities.extend(rect_entities(10.0, 0.0, 20.0, 10.0));
        let sketch = sketch_of(entities);
        let set = extract_wires(&sketch, TOL).expect("adjacent squares merge");
        assert_eq!(set.wire_count(), 1);
        assert_eq!(set.outers.len(), 1);
        assert!(set.holes[0].is_empty());
        assert!((wire_area(&set.outers[0]) - 200.0).abs() < 1e-9);
        // Merged to exactly one wire, so the single-wire API accepts it.
        let wire = extract_wire(&sketch, TOL).expect("merged single wire");
        assert!((wire_area(&wire) - 200.0).abs() < 1e-9);

        // Same-direction sharing also cancels: draw the right square so
        // its left edge runs upward too (same direction as the left
        // square's right edge).
        let mut entities = rect_entities(0.0, 0.0, 10.0, 10.0);
        entities.extend(vec![
            line(10.0, 0.0, 10.0, 10.0),
            line(10.0, 10.0, 20.0, 10.0),
            line(20.0, 10.0, 20.0, 0.0),
            line(20.0, 0.0, 10.0, 0.0),
        ]);
        let set = extract_wires(&sketch_of(entities), TOL).expect("same-direction merge");
        assert_eq!(set.wire_count(), 1);
        assert_eq!(set.outers.len(), 1);
        assert!((wire_area(&set.outers[0]) - 200.0).abs() < 1e-9);
    }

    #[test]
    fn bore_sharing_full_top_edge_merges_to_single_outer() {
        // Outer 20x10 (area 200) with a 20x5 bore sharing the full top
        // edge (area 100): the shared top and the overlapping upper
        // side pieces cancel, leaving the single outline of the
        // remaining 20x5 strip -- outer minus bore, no hole wire.
        let mut entities = rect_entities(0.0, 0.0, 20.0, 10.0);
        entities.extend(rect_entities(0.0, 5.0, 20.0, 10.0));
        let sketch = sketch_of(entities);
        let set = extract_wires(&sketch, TOL).expect("bore sharing top merges");
        assert_eq!(set.wire_count(), 1);
        assert_eq!(set.outers.len(), 1);
        assert!(set.holes[0].is_empty());
        assert!((wire_area(&set.outers[0]) - 100.0).abs() < 1e-9);
        assert_eq!(
            sorted_corners(&set.outers[0]),
            vec![(0.0, 0.0), (0.0, 5.0), (20.0, 0.0), (20.0, 5.0)]
        );
        let wire = extract_wire(&sketch, TOL).expect("merged single wire");
        assert!((wire_area(&wire) - 100.0).abs() < 1e-9);
    }

    #[test]
    fn bore_sharing_partial_top_edge_merges_to_notched_outer() {
        // Partial overlap (T-touch along a subsegment): a 10x7 bore
        // opening through the top edge of a 20x10 plate (area 200).
        // The overlapped top subsegment x in [5, 15] cancels after
        // splitting the plate top at the bore corners, leaving one
        // notched outer of area 200 - 70 = 130 and no hole wire.
        let mut entities = rect_entities(0.0, 0.0, 20.0, 10.0);
        entities.extend(rect_entities(5.0, 3.0, 15.0, 10.0));
        let set = extract_wires(&sketch_of(entities), TOL).expect("partial bore merges");
        assert_eq!(set.wire_count(), 1);
        assert_eq!(set.outers.len(), 1);
        assert!(set.holes[0].is_empty());
        assert!((wire_area(&set.outers[0]) - 130.0).abs() < 1e-9);
        assert_eq!(
            sorted_corners(&set.outers[0]),
            vec![
                (0.0, 0.0),
                (0.0, 10.0),
                (5.0, 3.0),
                (5.0, 10.0),
                (15.0, 3.0),
                (15.0, 10.0),
                (20.0, 0.0),
                (20.0, 10.0),
            ]
        );
    }

    #[test]
    fn tube_profile_bore_open_at_cap_merges_to_single_outer() {
        // Tube-style revolve profile (radius x height): a 10x20
        // profile (area 200) with a 4x11 bore opening through its
        // bottom cap (area 44), sharing the bottom subsegment
        // x in [5, 9]. Wire-level sanity for the revolved C/notched
        // profile: one outer of area 200 - 44 = 156, no hole wire,
        // so a revolve of this single wire yields the tube wall
        // instead of a solid profile minus a separately classified
        // hole tool.
        let mut entities = rect_entities(2.0, 0.0, 12.0, 20.0);
        entities.extend(rect_entities(5.0, 0.0, 9.0, 11.0));
        let set = extract_wires(&sketch_of(entities), TOL).expect("tube profile merges");
        assert_eq!(set.wire_count(), 1);
        assert_eq!(set.outers.len(), 1);
        assert!(set.holes[0].is_empty());
        assert!((wire_area(&set.outers[0]) - 156.0).abs() < 1e-9);
    }

    #[test]
    fn point_only_touch_is_branching_wire() {
        // Documented choice: a triangular bore whose apex touches the
        // plate's top edge at a single point (no overlapped subsegment
        // to cancel) is a degree-4 node after splitting, hence
        // BranchingWire rather than a merged wire or a hole.
        let mut entities = rect_entities(0.0, 0.0, 20.0, 10.0);
        entities.extend(vec![
            line(10.0, 10.0, 5.0, 3.0),
            line(5.0, 3.0, 15.0, 3.0),
            line(15.0, 3.0, 10.0, 10.0),
        ]);
        assert_eq!(
            extract_wires(&sketch_of(entities), TOL),
            Err(WireError::BranchingWire)
        );
    }
}
