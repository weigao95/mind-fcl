"""Exact penetration depth, independent of any collision library.

Every shape is the hull of some points, inflated by a radius. The Minkowski
difference is then the hull of all point differences, inflated by r1 + r2:
origin inside the hull: smallest face offset + r; outside: r - distance.
"""
import csv

import numpy as np
from scipy.spatial import ConvexHull


def uv_sphere(radius, n):
    phi = np.pi * np.arange(1, n) / n
    theta = 2 * np.pi * np.arange(n) / n
    ring = [[np.sin(p) * np.cos(t), np.sin(p) * np.sin(t), np.cos(p)]
            for p in phi for t in theta]
    return radius * np.array([[0, 0, 1.0]] + ring + [[0, 0, -1.0]])


def oriented_faces(points):
    hull = ConvexHull(points)
    faces = []
    for tri, eq in zip(hull.simplices, hull.equations):
        a, b, c = points[tri]
        if np.dot(np.cross(b - a, c - a), eq[:3]) < 0:
            tri = tri[::-1]
        faces.append(tri)
    return np.array(faces)


def make_shapes(path, seed):
    """Write consecutive pairs of shapes; return {name: (points, radius)}."""
    rng = np.random.default_rng(seed)

    def polytope(n):
        p = rng.normal(size=(n, 3))
        p /= np.linalg.norm(p, axis=1, keepdims=True)
        return p * rng.uniform(0.3, 0.6, 3)

    def box(half):
        s = np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1)
                      for z in (-1, 1)], float)
        return s * half

    none = np.zeros((1, 3))
    seg = np.array([[0, 0, 0.5], [0, 0, -0.5]])
    # name, kind, radius, lz, points
    spec = [
        ("boxA", 3, 0, 0, box([0.5, 0.35, 0.25])),
        ("boxB", 3, 0, 0, box([0.3, 0.3, 0.3])),
        ("sphere", 0, 0.5, 0, none),
        ("boxC", 3, 0, 0, box([0.5, 0.35, 0.25])),
        ("uv10", 4, 0, 0, uv_sphere(0.5, 10)),
        ("capsuleA", 1, 0.5, 1.0, seg),
        ("uv10a", 4, 0, 0, uv_sphere(0.5, 10)),
        ("uv10b", 4, 0, 0, uv_sphere(0.5, 10)),
        ("poly30a", 4, 0, 0, polytope(30)),
        ("poly30b", 4, 0, 0, polytope(30)),
        ("poly30c", 4, 0, 0, polytope(30)),
        ("boxD", 3, 0, 0, box([0.5, 0.35, 0.25])),
        ("poly12a", 4, 0, 0, polytope(12)),
        ("capsuleB", 1, 0.25, 0.5, seg * 0.5),
    ]
    with open(path, "w", encoding="ascii") as f:
        f.write(f"{len(spec)}\n")
        for name, kind, radius, lz, pts in spec:
            faces = oriented_faces(pts) if kind == 4 else []
            f.write(f"{name} {kind} {radius} {lz} {len(pts)} {len(faces)}\n")
            for p in pts:
                f.write(" ".join(repr(float(x)) for x in p) + "\n")
            for tri in faces:
                f.write(" ".join(str(int(i)) for i in tri) + "\n")
    return {s[0]: (s[4], s[2]) for s in spec}


def triangle_distance(p, a, b, c):
    """Distances of point p to many triangles (arrays a, b, c)."""
    def segment(u, v):
        d = v - u
        t = np.einsum("ij,ij->i", p - u, d) / np.einsum("ij,ij->i", d, d)
        return np.linalg.norm(u + np.clip(t, 0, 1)[:, None] * d - p, axis=1)

    dist = np.minimum(np.minimum(segment(a, b), segment(b, c)), segment(c, a))
    n = np.cross(b - a, c - a)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    h = np.einsum("ij,ij->i", p - a, n)
    q = p - h[:, None] * n
    inside = np.ones(len(a), bool)
    for u, v in ((a, b), (b, c), (c, a)):
        inside &= np.einsum("ij,ij->i", np.cross(v - u, q - u), n) >= 0
    return np.where(inside, np.abs(h), dist)


class Difference:
    def __init__(self, shape1, shape2, pose):
        (p1, r1), (p2, r2) = shape1, shape2
        moved = p2 @ pose[:, :3].T + pose[:, 3]
        pts = (p1[:, None, :] - moved[None, :, :]).reshape(-1, 3)
        self.radius = r1 + r2
        self.hull = ConvexHull(pts)
        self.tri = pts[self.hull.simplices]

    def signed_distance(self, p):
        """Negative inside the (not inflated) hull."""
        eq = self.hull.equations
        inner = np.max(eq[:, :3] @ p + eq[:, 3])
        if inner <= 0:
            return inner
        t = self.tri
        return triangle_distance(p, t[:, 0], t[:, 1], t[:, 2]).min()

    def depth(self):
        return self.radius - self.signed_distance(np.zeros(3))


def evaluate(shapes, cases_path, original_path):
    """Per pair: depth errors of every method against the exact depth."""
    with open(cases_path, encoding="ascii") as f:
        rows = list(csv.DictReader(f))
    with open(original_path, encoding="ascii") as f:
        original = [line.strip().split(",") for line in f]
    if len(rows) != len(original):
        raise RuntimeError("case files do not match")
    methods = ["ours5", "ours45", "ours_centroid", "ours_random", "libccd",
               "fclepa", "newepa", "retiredepa", "fcl07collide",
               "fcl07distance"]
    table = {}
    for row, fcl in zip(rows, original):
        pose = np.array([float(row[k]) for k in (
            "r00", "r01", "r02", "tx", "r10", "r11", "r12", "ty", "r20",
            "r21", "r22", "tz")]).reshape(3, 4)
        diff = Difference(shapes[row["a"]], shapes[row["b"]], pose)
        exact = diff.depth()
        row["fcl07collide"], row["fcl07distance"] = fcl
        entry = table.setdefault((row["a"], row["b"]),
                                 {m: [] for m in methods + ["residual"]})
        for m in methods:
            value = float(row[m])
            entry[m].append(np.nan if value < 0 else value - exact)
        # moving shape 2 by depth * direction must separate the shapes
        d = np.array([float(row[k]) for k in ("dx", "dy", "dz")])
        moved = diff.signed_distance(d * float(row["ours45"]))
        entry["residual"].append(diff.radius - moved)
    return methods, table
