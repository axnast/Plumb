"""Ground-truth volume of a boolean of two primitives, independent of both kernels.

Boundary integral V = (1/3) * closed_integral p . n dA over the kept pieces of
each solid's boundary. For each parameter patch, the kept region along one
parameter is an interval set whose endpoints are bisected on the exact inside
test; each interval is integrated with composite 8-point Gauss. The remaining
parameter is integrated with composite Gauss, so the result converges
spectrally away from seam tangencies.

Usage: python ground_truth.py <case-id> [--volume-only]
"""

import json
import math
import sys

import numpy as np

GAUSS = [
    (0.0198550717512319, 0.0506142681451881),
    (0.1016667612931866, 0.1111905172266872),
    (0.2372337950418355, 0.1568533229389436),
    (0.4082826787521751, 0.1813418916891809),
    (0.5917173212478249, 0.1813418916891809),
    (0.7627662049581645, 0.1568533229389436),
    (0.8983332387068134, 0.1111905172266872),
    (0.9801449282487681, 0.0506142681451881),
]

U_PANELS = 64


def rotation(axis, angle):
    axis = np.array(axis, dtype=float)
    axis /= np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + math.sin(angle) * K + (1 - math.cos(angle)) * (K @ K)


class Solid:
    def __init__(self, spec):
        self.type = spec["type"]
        self.loc = np.array(spec["transform"]["translation"], dtype=float)
        self.ax = rotation(spec["transform"]["axis"], spec["transform"]["angle"]) @ np.array([0.0, 0.0, 1.0])
        helper = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(helper, self.ax)) > 0.9:
            helper = np.array([0.0, 1.0, 0.0])
        self.e1 = np.cross(self.ax, helper)
        self.e1 /= np.linalg.norm(self.e1)
        self.e2 = np.cross(self.ax, self.e1)
        p = spec["params"]
        self.r = p.get("r")
        self.h = p.get("h")
        self.R = p.get("R")
        self.r1 = p.get("r1")
        self.r2 = p.get("r2")

    def inside(self, P):
        """P: (..., 3) -> bool array."""
        w = P - self.loc
        axial = w @ self.ax
        radial = np.linalg.norm(w - axial[..., None] * self.ax, axis=-1)
        if self.type == "cylinder":
            return (radial <= self.r) & (np.abs(axial) <= self.h / 2)
        if self.type == "sphere":
            return np.linalg.norm(w, axis=-1) <= self.r
        if self.type == "torus":
            return (radial - self.R) ** 2 + axial**2 <= self.r**2
        if self.type == "cone":
            # frustum: radius grows linearly from r1 at -h/2 to r2 at +h/2
            limit = self.r1 + (self.r2 - self.r1) * (axial + self.h / 2) / self.h
            return (radial <= limit) & (np.abs(axial) <= self.h / 2)
        raise ValueError(self.type)

    def patches(self):
        """Each patch: (name, u_range, v_range, eval(u, v) -> (points, normals, jac))."""
        out = []
        if self.type == "cylinder":
            out.append(("lateral", (0, 2 * math.pi), (-self.h / 2, self.h / 2), self._cyl_lateral))
            for sign in (-1.0, 1.0):
                out.append((f"cap{sign:+.0f}", (0, 2 * math.pi), (0, self.r),
                            lambda u, v, sign=sign: self._disk(u, v, sign)))
        elif self.type == "sphere":
            out.append(("sphere", (0, 2 * math.pi), (-math.pi / 2, math.pi / 2), self._sphere))
        elif self.type == "torus":
            out.append(("torus", (0, 2 * math.pi), (0, 2 * math.pi), self._torus))
        elif self.type == "cone":
            out.append(("lateral", (0, 2 * math.pi), (-self.h / 2, self.h / 2), self._cone_lateral))
            for sign in (-1.0, 1.0):
                radius = self.r2 if sign > 0 else self.r1
                out.append((f"cap{sign:+.0f}", (0, 2 * math.pi), (0, radius),
                            lambda u, v, sign=sign, radius=radius: self._disk(u, v, sign, radius)))
        return out

    def _cyl_lateral(self, u, v):
        radial = np.cos(u)[..., None] * self.e1 + np.sin(u)[..., None] * self.e2
        points = self.loc + self.r * radial + v[..., None] * self.ax
        normals = np.broadcast_to(radial, points.shape)
        return points, normals, self.r

    def _cone_lateral(self, u, v):
        radius = self.r1 + (self.r2 - self.r1) * (v + self.h / 2) / self.h
        radial = np.cos(u)[..., None] * self.e1 + np.sin(u)[..., None] * self.e2
        points = self.loc + radius[..., None] * radial + v[..., None] * self.ax
        slope = (self.r2 - self.r1) / self.h
        normals = radial - slope * self.ax
        normals /= np.linalg.norm(normals, axis=-1, keepdims=True)
        jac = radius * np.sqrt(1 + slope**2)
        return points, normals, jac

    def _disk(self, u, v, sign, radius=None):
        radius = self.r if radius is None else radius
        radial = np.cos(u)[..., None] * self.e1 + np.sin(u)[..., None] * self.e2
        points = self.loc + v[..., None] * radial + sign * self.h / 2 * self.ax
        normals = np.broadcast_to(sign * self.ax, points.shape)
        return points, normals, v

    def _sphere(self, u, v):
        radial = np.cos(v)[..., None] * (np.cos(u)[..., None] * self.e1 + np.sin(u)[..., None] * self.e2)
        direction = radial + np.sin(v)[..., None] * self.ax
        points = self.loc + self.r * direction
        return points, direction, self.r**2 * np.cos(v)

    def _torus(self, u, v):
        ring = np.cos(u)[..., None] * self.e1 + np.sin(u)[..., None] * self.e2
        radial = np.cos(v)[..., None] * ring + np.sin(v)[..., None] * self.ax
        points = self.loc + (self.R + self.r * np.cos(v))[..., None] * ring + (self.r * np.sin(v))[..., None] * self.ax
        return points, radial, self.r * (self.R + self.r * np.cos(v))


def interval_mass(keep, g, v_lo, v_hi, samples=512):
    """Integrate g(v) over {v: keep(v)} on [v_lo, v_hi] with bisected endpoints.

    `keep` and `g` take arrays of v and return arrays. Panel signs come from a
    dense sampling; the crossing panels' endpoints are bisected simultaneously
    (vectorised) to machine precision, and every inside piece is integrated
    with composite 8-point Gauss.
    """
    if v_hi <= v_lo:
        return 0.0
    vs = np.linspace(v_lo, v_hi, samples + 1)
    flags = np.asarray(keep(vs), dtype=bool)
    crossing = np.nonzero(flags[1:] != flags[:-1])[0]
    lo = vs[crossing].copy()
    hi = vs[crossing + 1].copy()
    flo = flags[crossing].copy()
    for _ in range(60):
        if not len(lo):
            break
        mid = 0.5 * (lo + hi)
        fmid = np.asarray(keep(mid), dtype=bool)
        same = fmid == flo
        lo[same] = mid[same]
        hi[~same] = mid[~same]
    intervals = []
    crossing_set = set(crossing.tolist())
    for j, panel in enumerate(crossing):
        if flo[j]:
            intervals.append((vs[panel], lo[j]))
        else:
            intervals.append((hi[j], vs[panel + 1]))
    for panel in range(samples):
        if panel not in crossing_set and flags[panel]:
            intervals.append((vs[panel], vs[panel + 1]))
    nodes = np.array([node for node, _ in GAUSS])
    weights = np.array([weight for _, weight in GAUSS])
    total = 0.0
    for a, b in intervals:
        if b <= a:
            continue
        span = b - a
        panels = max(1, int(math.ceil(span / (math.pi / 4))))
        step = span / panels
        for j in range(panels):
            start = a + j * step
            values = g(start + step * nodes)
            total += float(np.dot(values, weights)) * step
    return total


def boundary_integral(solid, keep, sign):
    """Integral of sign * p . n * jac over the kept region of solid's boundary."""
    total = 0.0
    for name, (u_lo, u_hi), (v_lo, v_hi), evaluate in solid.patches():
        def row(u):
            def keep_v(v):
                points, _, _ = evaluate(np.full_like(v, u), v)
                return keep(points)

            def g_v(v):
                points, normals, jac = evaluate(np.full_like(v, u), v)
                return np.sum(points * normals, axis=-1) * jac

            return interval_mass(keep_v, g_v, v_lo, v_hi)

        # composite Gauss in u, averaged over shifted panel grids to cancel
        # the leading error harmonic at the seam cusps
        panels = U_PANELS
        step = (u_hi - u_lo) / panels
        shifts = (0.0, 1.0 / 3.0, 2.0 / 3.0)
        for shift in shifts:
            for k in range(panels):
                start = u_lo + (k + shift) * step
                for node, weight in GAUSS:
                    total += row(start + step * node) * weight * step / len(shifts)
    return sign * total


def primitive_volume(solid):
    if solid.type == "cylinder":
        return math.pi * solid.r**2 * solid.h
    if solid.type == "sphere":
        return 4.0 / 3.0 * math.pi * solid.r**3
    if solid.type == "torus":
        return 2 * math.pi**2 * solid.R * solid.r**2
    if solid.type == "cone":
        return math.pi * solid.h / 3.0 * (solid.r1**2 + solid.r1 * solid.r2 + solid.r2**2)
    raise ValueError(solid.type)


def intersection_volume(case):
    """Volume of a AND b, by the boundary integral over the overlap patches.

    Each kept patch is a small part of its surface, so there is no large
    cancellation here; union and difference are recovered exactly from
    V_a + V_b - V_int and V_a - V_int.
    """
    a, b = Solid(case["a"]), Solid(case["b"])
    integral = boundary_integral(a, b.inside, 1.0) + boundary_integral(b, a.inside, 1.0)
    return integral / 3.0


def ground_truth(case):
    a, b = Solid(case["a"]), Solid(case["b"])
    common = intersection_volume(case)
    op = case["boolean"]
    if op == "intersect":
        return common
    if op == "subtract":
        return primitive_volume(a) - common
    return primitive_volume(a) + primitive_volume(b) - common


if __name__ == "__main__":
    cid = sys.argv[1]
    if len(sys.argv) > 2:
        U_PANELS = int(sys.argv[2])
    cases = {c["id"]: c for c in (json.loads(l) for l in open("eval/corpus/C1.jsonl", encoding="utf-8"))}
    print(f"{cid}: ground-truth volume {ground_truth(cases[cid]):.9f}")
