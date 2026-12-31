# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Meshes of a part whose triangles cross each other.

A thin wall tessellated with a deflection close to its thickness can come out with its two faces crossing: the
triangles of the inner face poke through those of the outer face. The mesh is then still closed and consistently
oriented, but it intersects itself. The mesh solids decide containment of such a mesh by its winding number, which
costs time, and the crossing itself is a sign that the tessellation is too coarse for the part. This module finds the
crossing triangle pairs with the same test as the mesh solids (`hepcad/core/MeshCrossings.h`), measures how thin the
wall is where they cross, and counts the unpaired edges by which a re-meshed part is accepted.
"""

import numpy as np

# Triangles per leaf of the broad phase's tree, and node or triangle pairs handled at once.
_LEAF = 8
_PAIRS_PER_CHUNK = 4_000_000


def as_written(tris):
    """The triangles (N x 9) as the facets file stores them, in float32, back in double."""
    return np.asarray(tris, dtype=np.float64).reshape(-1, 9).astype(np.float32).astype(np.float64)


def _weld(tris):
    """Corner ids (N x 3) that are equal where the corner positions are equal."""
    corners = tris.reshape(-1, 3)
    _, inverse = np.unique(corners, axis=0, return_inverse=True)
    return inverse.reshape(-1, 3)


def _tree(lo, hi):
    """A bounding-box tree over the boxes, split at the median centroid along the widest centroid axis, with leaves
    of at most _LEAF boxes. Returns the node boxes, the children (-1 at a leaf), the box counts and each node's boxes,
    padded with -1; node 0 is the root and children come after their parent."""
    n = len(lo)
    centre = (lo + hi) / 2
    order = np.arange(n)
    starts, sizes, node_of = np.array([0]), np.array([n]), np.array([0])  # the partition and its nodes
    left, right, count, levels = [np.array([-1])], [np.array([-1])], [np.array([n])], [np.array([0])]
    nodes = 1
    while True:
        active = sizes > _LEAF
        if not active.any():
            break
        seg = np.repeat(np.arange(len(starts)), sizes)
        c = centre[order]
        spread = np.fmax.reduceat(c, starts) - np.fmin.reduceat(c, starts)
        axis = np.argmax(spread, axis=1)
        key = np.where(active[seg], c[np.arange(n), axis[seg]], 0.0)
        order = order[np.lexsort((key, seg))]
        parents = node_of[active]
        children = nodes + np.arange(2 * len(parents))
        half = sizes[active] // 2
        left, right = [np.concatenate(left)], [np.concatenate(right)]
        left[0][parents], right[0][parents] = children[0::2], children[1::2]
        left.append(np.full(len(children), -1))
        right.append(np.full(len(children), -1))
        child_sizes = np.stack([half, sizes[active] - half], axis=1).ravel()
        count.append(child_sizes)
        levels.append(np.full(len(children), len(levels)))
        nodes += len(children)
        # the new partition: an inactive segment stays, an active one becomes its two children
        reps = np.where(active, 2, 1)
        new_sizes = np.repeat(sizes, reps)
        new_nodes = np.repeat(node_of, reps)
        is_child = np.repeat(active, reps)
        new_sizes[is_child] = child_sizes
        new_nodes[is_child] = children
        starts, sizes, node_of = np.cumsum(new_sizes) - new_sizes, new_sizes, new_nodes
    left, right = np.concatenate(left), np.concatenate(right)
    count, level = np.concatenate(count), np.concatenate(levels)
    node_lo, node_hi = np.empty((nodes, 3)), np.empty((nodes, 3))
    # fmin and fmax skip a NaN coordinate, so that one bad triangle does not empty its ancestors' boxes
    node_lo[node_of] = np.fmin.reduceat(lo[order], starts)
    node_hi[node_of] = np.fmax.reduceat(hi[order], starts)
    for depth in range(level.max() - 1, -1, -1):
        inner = np.flatnonzero((level == depth) & (left >= 0))
        node_lo[inner] = np.fmin(node_lo[left[inner]], node_lo[right[inner]])
        node_hi[inner] = np.fmax(node_hi[left[inner]], node_hi[right[inner]])
    slots = np.full((nodes, _LEAF), -1, dtype=np.int64)
    rank = np.arange(n) - np.repeat(starts, sizes)
    slots[np.repeat(node_of, sizes), rank] = order
    return node_lo, node_hi, left, right, count, slots


def _overlap(lo, hi, i, j):
    return np.all((lo[i] <= hi[j]) & (lo[j] <= hi[i]), axis=1)


def _candidates(lo, hi):
    """Pairs (i < j) of triangles whose boxes overlap, sorted, from a traversal of a bounding-box tree against
    itself, so that the cost typically follows the overlapping pairs whatever the mix of triangle sizes."""
    n = len(lo)
    if n < 2:
        return np.zeros((0, 2), dtype=np.int64)
    node_lo, node_hi, left, right, count, slots = _tree(lo, hi)
    leaf = left < 0
    found = []
    work = [(np.array([0]), np.array([0]))]
    while work:
        a, b = work.pop()
        if len(a) > _PAIRS_PER_CHUNK:
            work += [(a[k:k + _PAIRS_PER_CHUNK], b[k:k + _PAIRS_PER_CHUNK]) for k in range(0, len(a), _PAIRS_PER_CHUNK)]
            continue
        keep = _overlap(node_lo, node_hi, a, b)
        a, b = a[keep], b[keep]
        done = leaf[a] & leaf[b]
        if done.any():
            found += _leaf_pairs(lo, hi, slots, a[done], b[done], n)
        a, b = a[~done], b[~done]
        same = a == b
        sa = a[same]
        # a node against itself: its two children against themselves and each other
        next_a = [left[sa], left[sa], right[sa]]
        next_b = [left[sa], right[sa], right[sa]]
        a, b = a[~same], b[~same]
        split_a = ~leaf[a] & (leaf[b] | (count[a] >= count[b]))
        for child in (left, right):
            next_a += [child[a[split_a]], a[~split_a]]
            next_b += [b[split_a], child[b[~split_a]]]
        a, b = np.concatenate(next_a), np.concatenate(next_b)
        if len(a):
            work.append((a, b))
    if not found:
        return np.zeros((0, 2), dtype=np.int64)
    both = np.sort(np.concatenate(found))  # the traversal makes each pair once
    return np.stack([both // n, both % n], axis=1)


def _leaf_pairs(lo, hi, slots, a, b, n):
    """The triangle pairs of leaf pairs (a, b) whose boxes overlap, as i * n + j with i < j, in chunks; the traversal makes each pair once."""
    out = []
    per = _PAIRS_PER_CHUNK // (_LEAF * _LEAF) + 1
    upper = np.triu(np.ones((_LEAF, _LEAF), dtype=bool), 1)
    for k in range(0, len(a), per):
        ca, cb = a[k:k + per], b[k:k + per]
        i = np.broadcast_to(slots[ca][:, :, None], (len(ca), _LEAF, _LEAF))
        j = np.broadcast_to(slots[cb][:, None, :], (len(ca), _LEAF, _LEAF))
        # a leaf against itself pairs each box with the later ones only
        valid = (i >= 0) & (j >= 0) & ((ca != cb)[:, None, None] | upper[None])
        i, j = i[valid], j[valid]
        i, j = np.minimum(i, j), np.maximum(i, j)
        keep = _overlap(lo, hi, i, j)
        out.append(i[keep] * n + j[keep])
    return out


def _orient(a, b, c, d):
    """Sign of the volume of (a, b, c, d), per row, in the operation order of MeshCrossings.h."""
    u, v, w = b - a, c - a, d - a
    n = np.stack([u[:, 1] * v[:, 2] - u[:, 2] * v[:, 1], u[:, 2] * v[:, 0] - u[:, 0] * v[:, 2],
                  u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]], axis=1)
    volume = n[:, 0] * w[:, 0] + n[:, 1] * w[:, 1] + n[:, 2] * w[:, 2]
    return np.sign(volume).astype(np.int8)


def _segment_triangle(p, q, a, b, c):
    """Whether segment pq meets triangle abc, which is not coplanar with it; touching included."""
    sp, sq = _orient(a, b, c, p), _orient(a, b, c, q)
    meets_plane = ~((sp * sq > 0) | ((sp == 0) & (sq == 0)))
    s1, s2, s3 = _orient(p, q, a, b), _orient(p, q, b, c), _orient(p, q, c, a)
    within = ((s1 >= 0) & (s2 >= 0) & (s3 >= 0)) | ((s1 <= 0) & (s2 <= 0) & (s3 <= 0))
    return meets_plane & within


def _orient2(a, b, c):
    """Sign of the area of (a, b, c), per row of 2D points."""
    area = (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    return (area > 0).astype(np.int8) - (area < 0).astype(np.int8)


def _coplanar_overlap(A, B):
    """Whether the coplanar triangles of each row of A and B (M x 3 x 3) overlap, as coplanarOverlap of
    MeshCrossings.h."""
    n = np.cross(A[:, 1] - A[:, 0], A[:, 2] - A[:, 0])
    drop = np.argmax(np.abs(n), axis=1)
    rows = np.arange(len(A))[:, None]
    uv = np.stack([(drop + 1) % 3, (drop + 2) % 3], axis=1)
    p = [A[:, k][rows, uv] for k in range(3)]
    r = [B[:, k][rows, uv] for k in range(3)]

    def on_segment(s, t, x):
        return np.all((np.minimum(s, t) <= x) & (x <= np.maximum(s, t)), axis=1)

    def segments(s, t, x, y):
        k1, k2, k3, k4 = _orient2(s, t, x), _orient2(s, t, y), _orient2(x, y, s), _orient2(x, y, t)
        return (((k1 * k2 < 0) & (k3 * k4 < 0)) | ((k1 == 0) & on_segment(s, t, x)) |
                ((k2 == 0) & on_segment(s, t, y)) | ((k3 == 0) & on_segment(x, y, s)) |
                ((k4 == 0) & on_segment(x, y, t)))

    def inside(x, s, t, w):
        s1, s2, s3 = _orient2(s, t, x), _orient2(t, w, x), _orient2(w, s, x)
        return ((s1 >= 0) & (s2 >= 0) & (s3 >= 0)) | ((s1 <= 0) & (s2 <= 0) & (s3 <= 0))

    result = inside(p[0], *r) | inside(r[0], *p)
    for i in range(3):
        for j in range(3):
            result |= segments(p[i], p[(i + 1) % 3], r[j], r[(j + 1) % 3])
    return result


def _intersect(A, B):
    """Whether the triangles of each row of A and B (M x 3 x 3) intersect, touching included."""
    s = np.stack([_orient(A[:, 0], A[:, 1], A[:, 2], B[:, k]) for k in range(3)], axis=1)
    above, below = (s > 0).sum(axis=1), (s < 0).sum(axis=1)
    result = np.zeros(len(A), dtype=bool)
    coplanar = (above == 0) & (below == 0)
    rest = ~((above == 3) | (below == 3)) & ~coplanar
    a, b = A[rest], B[rest]
    hit = np.zeros(len(a), dtype=bool)
    for k in range(3):
        hit |= _segment_triangle(a[:, k], a[:, (k + 1) % 3], b[:, 0], b[:, 1], b[:, 2])
        hit |= _segment_triangle(b[:, k], b[:, (k + 1) % 3], a[:, 0], a[:, 1], a[:, 2])
    result[rest] = hit
    if coplanar.any():
        result[coplanar] = _coplanar_overlap(A[coplanar], B[coplanar])
    return result


def crossing_pairs(tris, chunk=1_000_000):
    """The pairs (i < j) of triangles (N x 9, as written to the facets file) that intersect, skipping pairs that
    share a corner position and triangles with two equal corners, which the mesh solids drop when they load the
    file: the count they find."""
    t = as_written(tris).reshape(-1, 3, 3)
    if len(t) < 2:
        return np.zeros((0, 2), dtype=np.int64)
    ids = _weld(t)
    pairs = _candidates(t.min(axis=1), t.max(axis=1))
    proper = (ids[:, 0] != ids[:, 1]) & (ids[:, 1] != ids[:, 2]) & (ids[:, 0] != ids[:, 2])
    pairs = pairs[proper[pairs[:, 0]] & proper[pairs[:, 1]]]
    shared = np.zeros(len(pairs), dtype=bool)
    for i in range(3):
        for j in range(3):
            shared |= ids[pairs[:, 0], i] == ids[pairs[:, 1], j]
    pairs = pairs[~shared]
    found = []
    for start in range(0, len(pairs), chunk):
        part = pairs[start:start + chunk]
        found.append(part[_intersect(t[part[:, 0]], t[part[:, 1]])])
    return np.concatenate(found) if found else np.zeros((0, 2), dtype=np.int64)


def edge_counts(tris):
    """Edges between welded corners (as written), skipping triangles with two equal corners: (those without exactly
    two triangles, those of an odd number). Both are 0 on a closed mesh; an edge of four triangles is closed."""
    t = as_written(tris).reshape(-1, 3, 3)
    if len(t) == 0:
        return 0, 0
    ids = _weld(t)
    ids = ids[(ids[:, 0] != ids[:, 1]) & (ids[:, 1] != ids[:, 2]) & (ids[:, 0] != ids[:, 2])]
    edges = np.sort(np.concatenate([ids[:, [0, 1]], ids[:, [1, 2]], ids[:, [2, 0]]]), axis=1)
    _, count = np.unique(edges, axis=0, return_counts=True)
    return int((count != 2).sum()), int((count % 2 == 1).sum())


def unpaired_edges(tris):
    """Edges without exactly two triangles (edge_counts)."""
    return edge_counts(tris)[0]


def open_edges(tris):
    """Edges of an odd number of triangles, the border of a hole (edge_counts)."""
    return edge_counts(tris)[1]


def crossing_point(a, b):
    """A point where triangles a and b (3 x 3) cross: the mean of the points where the edges of one pierce the
    other."""
    points = []
    for p, q in ((a, b), (b, a)):
        n = np.cross(q[1] - q[0], q[2] - q[0])
        for k in range(3):
            s, e = p[k], p[(k + 1) % 3]
            ds, de = n @ (s - q[0]), n @ (e - q[0])
            if ds * de > 0 or ds == de:
                continue
            x = s + (e - s) * (ds / (ds - de))
            w = [np.cross(q[(m + 1) % 3] - q[m], x - q[m]) @ n for m in range(3)]
            if min(w) >= 0 or max(w) <= 0:
                points.append(x)
    return np.mean(points, axis=0) if points else (a.mean(axis=0) + b.mean(axis=0)) / 2


def wall_thickness(shape, tris, pairs, scale_to_cm, deflection_cm, samples=32):
    """Where the exact `shape` is a thin wall at up to `samples` crossing pairs: along the normal of the first triangle
    of each pair through the point where the pair crosses, the gap between the two surface hits nearest to that point
    when both lie within twice the deflection of it. Returns the thinnest such wall in cm (None if no sample is at a
    thin wall), the count of samples at a thin wall and the count sampled; a crossing elsewhere is at faces meeting at
    an edge, or touching."""
    from OCC.Core.IntCurvesFace import IntCurvesFace_ShapeIntersector
    from OCC.Core.gp import gp_Dir, gp_Lin, gp_Pnt

    t = as_written(tris).reshape(-1, 3, 3)
    intersector = IntCurvesFace_ShapeIntersector()
    intersector.Load(shape, 1e-7)
    chosen = pairs[np.unique(np.linspace(0, len(pairs) - 1, min(samples, len(pairs))).astype(int))]
    window = 2 * deflection_cm + 1e-4
    thinnest, at_wall = None, 0
    for i, j in chosen:
        a, b = t[i], t[j]
        n = np.cross(a[1] - a[0], a[2] - a[0])
        if not np.any(n):
            continue
        q = crossing_point(a, b) / scale_to_cm
        intersector.Perform(gp_Lin(gp_Pnt(*q), gp_Dir(*n)), -1e9, 1e9)
        if not intersector.IsDone():
            continue
        near = sorted(w * scale_to_cm for w in (intersector.WParameter(k) for k in range(1, intersector.NbPnt() + 1))
                      if abs(w) * scale_to_cm <= window)
        if len(near) < 2:
            continue
        gap = min(y - x for x, y in zip(near, near[1:]))
        at_wall += 1
        thinnest = gap if thinnest is None else min(thinnest, gap)
    return thinnest, at_wall, len(chosen)


def check_part(name, tris, deflection_cm, shape=None, scale_to_cm=1.0):
    """The crossing record of one part's mesh: triangle, crossing pair and open edge counts, and with the exact shape
    the thinnest wall where it crosses."""
    pairs = crossing_pairs(tris)
    unpaired, holes = edge_counts(tris)
    record = {"name": name, "triangles": int(len(np.asarray(tris).reshape(-1, 9))), "crossingPairs": int(len(pairs)),
              "openEdges": holes, "unpairedEdges": unpaired, "deflection_cm": deflection_cm}
    if len(pairs) and shape is not None:
        wall, at_wall, sampled = wall_thickness(shape, tris, pairs, scale_to_cm, deflection_cm)
        record.update({"minWallThickness_cm": wall, "samplesAtThinWall": at_wall, "samples": sampled})
    return record


def print_summary(records, n_checked, status=None):
    """One line for the check, and one per part whose mesh crossed itself or was open, with its repair."""
    status = status or {}
    _print_crossing({lid: r for lid, r in records.items() if r["crossingPairs"]}, n_checked, status)
    opened = {lid: r for lid, r in records.items() if r.get("openEdges")}
    if not opened:
        return
    closed = sum(1 for lid in opened if status.get(lid, {}).get("status") == "repaired")
    print(f"Open meshes: {len(opened)} of {n_checked} part mesh(es) had holes, {closed} closed by meshing again; the mesh "
          f"variants build the rest in their own form where they have one:")
    for lid, r in sorted(opened.items()):
        s = status.get(lid, {})
        line = f"  {r['name']} [{lid}]: {r['openEdges']} open edge(s) of {r['triangles']} triangles"
        line += (f"; closed at {s['deflection_cm'] * 10:.4g} mm: {s['triangles']} triangles"
                 if s.get("status") == "repaired"
                 else "; the shape itself is open" if s.get("shapeOpen")
                 else f"; still open, {s.get('openEdges', r['openEdges'])} open edge(s)")
        print(line)


def _print_crossing(crossing, n_checked, status):
    if not crossing:
        print(f"Mesh self-intersection: none of the {n_checked} part mesh(es) crosses itself")
        return
    repaired = sum(1 for lid in crossing if status.get(lid, {}).get("status") == "repaired")
    print(f"Mesh self-intersection: {len(crossing)} of {n_checked} part mesh(es) crossed themselves, {repaired} "
          f"repaired by a finer mesh; the mesh solids decide the containment of the rest by winding number (slower):")
    for lid, r in sorted(crossing.items(), key=lambda kv: -kv[1]["crossingPairs"]):
        line = f"  {r['name']} [{lid}]: {r['crossingPairs']} crossing triangle pair(s) of {r['triangles']} triangles"
        wall = r.get("minWallThickness_cm")
        if wall is not None:
            line += (f", thinnest wall {wall * 10:.3f} mm at {r['samplesAtThinWall']} of {r['samples']} sampled "
                     f"crossings, deflection {r['deflection_cm'] * 10:.3f} mm")
        elif "samples" in r:
            line += (f", none of {r['samples']} sampled crossings at a thin wall (faces meeting at an edge, or "
                     f"touching), deflection {r['deflection_cm'] * 10:.3f} mm")
        s = status.get(lid, {})
        if s.get("status") == "repaired":
            how = f", faces of revolution split at {s['split_deg']:g} deg" if s.get("split_deg") else ""
            line += (f"; repaired at {s['deflection_cm'] * 10:.4g} mm{how}: {s['triangles']} triangles "
                     f"in {s['seconds']:.1f} s")
        elif "steps" in s:
            counted = [x for x in s["steps"] if x["crossingPairs"] is not None]
            best = min(counted, key=lambda x: x["crossingPairs"]) if counted else None
            line += "; still crossing after " + (f"{len(s['steps'])} repair step(s), fewest pairs {best['crossingPairs']} "
                                                 f"at {best['deflection_cm'] * 10:.4g} mm" if best else "no repair step")
            line += "; the mesh is kept"
        print(line)
