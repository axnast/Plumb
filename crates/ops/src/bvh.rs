//! A deterministic AABB tree used for broad-phase candidate search.
//!
//! Phase 5 will use this over face patches; the viewer also uses it for
//! picking. The build is deterministic: ties are broken by item index.

use plumb_math::Aabb;

#[derive(Clone, Debug)]
struct Node {
    bounds: Aabb,
    first: u32,
    count: u32,
    left: u32,
    right: u32,
}

/// A static bounding-volume hierarchy over a list of AABBs.
#[derive(Clone, Debug, Default)]
pub struct Bvh {
    nodes: Vec<Node>,
    order: Vec<u32>,
    item_bounds: Vec<Aabb>,
}

const LEAF_SIZE: usize = 4;

impl Bvh {
    /// Build a tree over `item_bounds`. Item indices are stable.
    #[must_use]
    pub fn build(item_bounds: Vec<Aabb>) -> Self {
        let n = item_bounds.len();
        let mut order: Vec<u32> = (0..n as u32).collect();
        let mut nodes = Vec::new();
        if n == 0 {
            return Self {
                nodes,
                order,
                item_bounds,
            };
        }
        build_node(&item_bounds, &mut order, 0, n, &mut nodes);
        Self {
            nodes,
            order,
            item_bounds,
        }
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.item_bounds.is_empty()
    }

    #[must_use]
    pub fn len(&self) -> usize {
        self.item_bounds.len()
    }

    #[must_use]
    pub fn root_bounds(&self) -> Option<Aabb> {
        self.nodes.first().map(|n| n.bounds)
    }

    /// Append the indices of all items whose bounds intersect `query`.
    pub fn query(&self, query: Aabb, out: &mut Vec<u32>) {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack = vec![0u32];
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index as usize];
            if !node.bounds.intersects(query) {
                continue;
            }
            if node.count > 0 {
                let start = node.first as usize;
                let end = start + node.count as usize;
                for &item in &self.order[start..end] {
                    if self.item_bounds[item as usize].intersects(query) {
                        out.push(item);
                    }
                }
            } else {
                stack.push(node.left);
                stack.push(node.right);
            }
        }
    }

    /// Convenience wrapper around [`Bvh::query`].
    #[must_use]
    pub fn query_vec(&self, query: Aabb) -> Vec<u32> {
        let mut out = Vec::new();
        self.query(query, &mut out);
        out.sort_unstable();
        out
    }
}

fn union_bounds(bounds: &[Aabb], order: &[u32], first: usize, end: usize) -> Aabb {
    let mut out = Aabb::EMPTY;
    for &item in &order[first..end] {
        out = out.union(bounds[item as usize]);
    }
    out
}

fn build_node(
    bounds: &[Aabb],
    order: &mut [u32],
    first: usize,
    end: usize,
    nodes: &mut Vec<Node>,
) -> u32 {
    let node_index = nodes.len() as u32;
    let node_bounds = if first < end {
        union_bounds(bounds, order, first, end)
    } else {
        Aabb::EMPTY
    };
    let count = end - first;

    if count <= LEAF_SIZE {
        nodes.push(Node {
            bounds: node_bounds,
            first: first as u32,
            count: count as u32,
            left: u32::MAX,
            right: u32::MAX,
        });
        return node_index;
    }

    // Split at the median along the axis with the largest centroid spread.
    let centroids: Vec<_> = order[first..end]
        .iter()
        .map(|&i| bounds[i as usize].center())
        .collect();
    let min = centroids
        .iter()
        .fold(plumb_math::Vec3::splat(f64::INFINITY), |a, &b| a.min(b));
    let max = centroids
        .iter()
        .fold(plumb_math::Vec3::splat(f64::NEG_INFINITY), |a, &b| a.max(b));
    let spread = max - min;
    let axis = if spread.x >= spread.y && spread.x >= spread.z {
        0
    } else if spread.y >= spread.z {
        1
    } else {
        2
    };

    let mid = first + count / 2;
    order[first..end].sort_by(|&a, &b| {
        bounds[a as usize].center()[axis]
            .total_cmp(&bounds[b as usize].center()[axis])
            .then_with(|| a.cmp(&b))
    });

    nodes.push(Node {
        bounds: node_bounds,
        first: 0,
        count: 0,
        left: u32::MAX,
        right: u32::MAX,
    });
    let left = build_node(bounds, order, first, mid, nodes);
    let right = build_node(bounds, order, mid, end, nodes);
    nodes[node_index as usize].left = left;
    nodes[node_index as usize].right = right;
    node_index
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec3;

    struct Lcg(u64);

    impl Lcg {
        fn next_f64(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
        }

        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.next_f64()
        }
    }

    fn random_boxes(n: usize) -> Vec<Aabb> {
        let mut rng = Lcg(0x5eed);
        (0..n)
            .map(|_| {
                let center = Vec3::new(
                    rng.range(-50.0, 50.0),
                    rng.range(-50.0, 50.0),
                    rng.range(-50.0, 50.0),
                );
                let half = Vec3::splat(rng.range(0.1, 3.0));
                Aabb::new(center - half, center + half)
            })
            .collect()
    }

    #[test]
    fn query_matches_brute_force() {
        let boxes = random_boxes(300);
        let bvh = Bvh::build(boxes.clone());
        let mut rng = Lcg(42);
        for _ in 0..100 {
            let center = Vec3::new(
                rng.range(-50.0, 50.0),
                rng.range(-50.0, 50.0),
                rng.range(-50.0, 50.0),
            );
            let half = Vec3::splat(rng.range(0.5, 8.0));
            let query = Aabb::new(center - half, center + half);
            let mut expected: Vec<u32> = boxes
                .iter()
                .enumerate()
                .filter(|(_, b)| b.intersects(query))
                .map(|(i, _)| i as u32)
                .collect();
            expected.sort_unstable();
            assert_eq!(bvh.query_vec(query), expected);
        }
    }

    #[test]
    fn empty_tree_is_empty() {
        let bvh = Bvh::build(Vec::new());
        assert!(bvh.is_empty());
        assert!(bvh.query_vec(Aabb::from_point(Vec3::ZERO)).is_empty());
    }
}
