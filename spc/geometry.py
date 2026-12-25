"""2D polygon geometry: section properties, fillets, intersection and clearance tests.

Polygons are ``(n, 2)`` float arrays. A *closed* polygon repeats its first point at the
end; functions say which form they take. Length tolerances are absolute; callers
derive them from the section size.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

_CHUNK = 256          # rows per block in the O(n^2) pairwise tests


# ---------------------------------------------------------------------------
# basic helpers
# ---------------------------------------------------------------------------
def close(p) -> np.ndarray:
    """Return ``p`` with its first point appended unless it is already closed."""
    p = np.asarray(p, dtype=float)
    if len(p) and (p[0] != p[-1]).any():
        p = np.vstack([p, p[:1]])
    return p


def open_(p) -> np.ndarray:
    """Return ``p`` without a repeated closing point."""
    p = np.asarray(p, dtype=float)
    return p[:-1] if len(p) > 1 and (p[0] == p[-1]).all() else p


def signed_area(p) -> float:
    """Signed area (counter-clockwise positive) of an open or closed polygon."""
    p = open_(p)
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def orient(p, ccw: bool = True) -> np.ndarray:
    """Return ``p`` traversed counter-clockwise (``ccw=True``) or clockwise."""
    p = np.asarray(p, dtype=float)
    return p if (signed_area(p) > 0) == ccw else p[::-1].copy()


def clean_closed(p, tol: float) -> np.ndarray:
    """Merge consecutive points closer than ``tol`` and close the polygon exactly.

    Two fillets that meet on an edge produce coincident points (equal up to round-off);
    left in place they would form a zero-length segment.
    """
    p = np.asarray(p, dtype=float)

    def same(a, b):
        return abs(a[0] - b[0]) <= tol and abs(a[1] - b[1]) <= tol

    kept = [p[0]]
    for q in p[1:]:
        if not same(q, kept[-1]):
            kept.append(q)
    while len(kept) > 1 and same(kept[-1], kept[0]):
        kept.pop()
    return np.vstack(kept + [kept[0]])


# ---------------------------------------------------------------------------
# section properties
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class PolygonProperties:
    area: float     # always positive
    cx: float       # centroid
    cy: float
    ixx: float      # second moments about the coordinate axes (not the centroid)
    iyy: float
    ixy: float


def polygon_properties(p) -> PolygonProperties:
    """Area, centroid and second moments of a simple polygon (shoelace formulas).

    Moments are about the coordinate axes and positive for either traversal direction.
    """
    p = open_(p)
    x0, y0 = p[:, 0], p[:, 1]
    x1, y1 = np.roll(x0, -1), np.roll(y0, -1)
    c = x0 * y1 - x1 * y0
    a = 0.5 * c.sum()
    if a == 0.0:
        return PolygonProperties(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    cx = ((x0 + x1) * c).sum() / (6.0 * a)
    cy = ((y0 + y1) * c).sum() / (6.0 * a)
    ixx = ((y0 * y0 + y0 * y1 + y1 * y1) * c).sum() / 12.0
    iyy = ((x0 * x0 + x0 * x1 + x1 * x1) * c).sum() / 12.0
    ixy = ((x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0) * c).sum() / 24.0
    s = 1.0 if a > 0 else -1.0
    return PolygonProperties(abs(a), float(cx), float(cy), s * float(ixx), s * float(iyy),
                             s * float(ixy))


# ---------------------------------------------------------------------------
# fillets and circles
# ---------------------------------------------------------------------------
def vertex_angles(pts) -> np.ndarray:
    """Angle in radians (0..pi) between the two edges at every vertex of an open polygon."""
    p = np.asarray(pts, dtype=float)
    u = np.roll(p, 1, axis=0) - p
    v = np.roll(p, -1, axis=0) - p
    cos = (u * v).sum(axis=1) / (np.hypot(*u.T) * np.hypot(*v.T))
    return np.arccos(np.clip(cos, -1.0, 1.0))


def tangent_lengths(pts, radii) -> np.ndarray:
    """Distance from each corner to where its fillet touches the edges: R / tan(angle/2)."""
    theta = vertex_angles(pts)
    r = np.asarray(radii, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((r > 0) & (theta > 0), r / np.tan(theta / 2), 0.0)


def _arc(corner, prev, nxt, r, arc_deg):
    """Points replacing ``corner`` by a tangent arc of radius ``r``: first tangent point,
    arc points, second tangent point. Steps are at most ``arc_deg`` degrees."""
    u = (prev - corner) / np.linalg.norm(prev - corner)
    v = (nxt - corner) / np.linalg.norm(nxt - corner)
    half = 0.5 * math.acos(float(np.clip(u @ v, -1.0, 1.0)))
    t1 = corner + u * (r / math.tan(half))
    t2 = corner + v * (r / math.tan(half))
    bis = (u + v) / np.linalg.norm(u + v)
    centre = corner + bis * (r / math.sin(half))
    a1 = math.atan2(*(t1 - centre)[::-1])
    a2 = math.atan2(*(t2 - centre)[::-1])
    sweep = (a2 - a1 + math.pi) % (2 * math.pi) - math.pi        # in (-pi, pi]
    n = max(1, math.ceil(abs(math.degrees(sweep)) / arc_deg - 1e-9))
    ang = a1 + sweep * np.arange(1, n) / n
    mid = centre + r * np.column_stack([np.cos(ang), np.sin(ang)])
    return np.vstack([t1, mid, t2])


def fillet_polygon(pts, radii=None, arc_deg: float = 2.0) -> np.ndarray:
    """Replace every corner with radius > 0 by a tangent arc.

    pts   : open polygon (closing point not repeated)
    radii : radius per vertex (None or 0 = sharp corner)
    Returns the closed polygon. Raises ValueError if a fillet does not fit on its edges;
    fillets that exactly meet are allowed (the shared point is kept once).
    """
    p = open_(pts)
    n = len(p)
    r = np.zeros(n) if radii is None else np.asarray(radii, dtype=float)
    tl = tangent_lengths(p, r)
    edge = np.hypot(*(np.roll(p, -1, axis=0) - p).T)
    tol = 1e-9 * float(np.hypot(*np.ptp(p, axis=0)))
    for i in np.flatnonzero(tl[:] + np.roll(tl, -1) > edge + tol):
        raise ValueError(f"fillets do not fit on edge {i + 1}-{(i + 1) % n + 1}: "
                         f"need {tl[i] + tl[(i + 1) % n]:.6g}, edge is {edge[i]:.6g}")
    out = []
    for k in range(n):
        if r[k] > 0:
            out.append(_arc(p[k], p[k - 1], p[(k + 1) % n], r[k], arc_deg))
        else:
            out.append(p[k:k + 1])
    return clean_closed(np.vstack(out), tol)


def circle_points(cx: float, cy: float, d: float, arc_deg: float = 2.0) -> np.ndarray:
    """Closed polygon inscribed in a circle, one point every ``arc_deg`` degrees or finer."""
    n = max(12, math.ceil(360.0 / arc_deg - 1e-9))
    a = np.linspace(0.0, 2 * math.pi, n + 1)
    g = np.column_stack([cx + 0.5 * d * np.cos(a), cy + 0.5 * d * np.sin(a)])
    g[-1] = g[0]
    return g


# ---------------------------------------------------------------------------
# intersection, containment, clearance
# ---------------------------------------------------------------------------
def _sign(d, eps):
    return np.where(np.abs(d) <= eps, 0.0, np.sign(d))


def crossings(P, Q=None, tol: float = 1e-9, limit: int = 20) -> list[tuple[int, int]]:
    """Pairs ``(i, j)`` of segments that intersect or touch (segment i is P[i]..P[i+1]).

    P, Q : closed polygons. With Q None, P is tested against itself and segments that
    share a vertex are skipped. Contact closer than ``tol`` counts as touching.
    Returns at most ``limit`` pairs, sorted.
    """
    P = np.asarray(P, dtype=float)
    self_test = Q is None
    Q = P if self_test else np.asarray(Q, dtype=float)
    a1, a2, b1, b2 = P[:-1], P[1:], Q[:-1], Q[1:]
    n, m = len(a1), len(b1)
    eps = tol * max(float(np.ptp(np.vstack([P, Q]), axis=0).max()), tol)   # on cross products
    blo, bhi = np.minimum(b1, b2), np.maximum(b1, b2)
    bd = b2 - b1
    out = []
    for s in range(0, n, _CHUNK):
        A1, A2 = a1[s:s + _CHUNK, None, :], a2[s:s + _CHUNK, None, :]
        alo, ahi = np.minimum(A1, A2), np.maximum(A1, A2)
        hit = ((alo <= bhi + tol) & (blo <= ahi + tol)).all(axis=-1)
        if self_test:
            i = np.arange(s, s + hit.shape[0])[:, None]
            j = np.arange(m)[None, :]
            hit &= (j > i + 1) & ~((i == 0) & (j == n - 1))
        if not hit.any():
            continue
        ad = A2 - A1
        d1 = bd[:, 0] * (A1[..., 1] - b1[:, 1]) - bd[:, 1] * (A1[..., 0] - b1[:, 0])
        d2 = bd[:, 0] * (A2[..., 1] - b1[:, 1]) - bd[:, 1] * (A2[..., 0] - b1[:, 0])
        d3 = ad[..., 0] * (b1[:, 1] - A1[..., 1]) - ad[..., 1] * (b1[:, 0] - A1[..., 0])
        d4 = ad[..., 0] * (b2[:, 1] - A1[..., 1]) - ad[..., 1] * (b2[:, 0] - A1[..., 0])
        hit &= (_sign(d1, eps) * _sign(d2, eps) <= 0) & (_sign(d3, eps) * _sign(d4, eps) <= 0)
        for ii, jj in np.argwhere(hit):
            out.append((int(ii + s), int(jj)))
            if len(out) >= limit:
                return sorted(out)
    return sorted(out)


def point_in_polygon(pt, P) -> bool:
    """True if ``pt`` lies strictly inside the closed polygon ``P`` (ray casting)."""
    P = np.asarray(P, dtype=float)
    x, y = float(pt[0]), float(pt[1])
    x1, y1, x2, y2 = P[:-1, 0], P[:-1, 1], P[1:, 0], P[1:, 1]
    crosses = (y1 > y) != (y2 > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
    return bool(np.count_nonzero(crosses & (x < xi)) % 2)


def _point_segment_distance(px, py, ax, ay, bx, by):
    dx, dy = bx - ax, by - ay
    L2 = dx * dx + dy * dy
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(L2 > 0, ((px - ax) * dx + (py - ay) * dy) / L2, 0.0)
    t = np.clip(t, 0.0, 1.0)
    return np.hypot(px - ax - t * dx, py - ay - t * dy)


def min_feature_size(polys, cos_limit: float = -0.95):
    """Thinnest wall or narrowest gap: the smallest distance between two boundary
    segments that face each other (directions more than ~162 deg apart).

    polys : closed polygons, outer counter-clockwise and holes clockwise, so that the
            two faces of a wall run in opposite directions.
    The angle limit keeps chords of curved boundaries out: a circle of diameter d reads
    0.86 d at 120 deg but >= 0.98 d at 162 deg.
    Returns ``(distance, (poly, segment), (poly, segment))`` or ``(inf, None, None)``.
    """
    segs, owner = [], []
    for k, P in enumerate(polys):
        P = np.asarray(P, dtype=float)
        segs.append(np.hstack([P[:-1], P[1:]]))
        owner.extend((k, i) for i in range(len(P) - 1))
    S = np.vstack(segs)
    pid = np.array([o[0] for o in owner])
    sid = np.array([o[1] for o in owner])
    nseg = np.array([len(polys[o[0]]) - 1 for o in owner])
    d = S[:, 2:] - S[:, :2]
    length = np.hypot(*d.T)
    u = np.zeros_like(d)
    u[length > 0] = d[length > 0] / length[length > 0, None]
    lo, hi = np.minimum(S[:, :2], S[:, 2:]), np.maximum(S[:, :2], S[:, 2:])
    best, where = math.inf, (None, None)
    for s in range(0, len(S), _CHUNK):
        # only segments that can be closer than the best so far: first against the box of
        # the whole chunk, then pair by pair
        clo, chi = lo[s:s + _CHUNK].min(axis=0), hi[s:s + _CHUNK].max(axis=0)
        near = np.flatnonzero(((lo <= chi + best) & (hi >= clo - best)).all(axis=1))
        cand = np.argwhere(u[s:s + _CHUNK] @ u[near].T < cos_limit)
        i, j = cand[:, 0] + s, near[cand[:, 1]]
        close_ = ((lo[j] <= hi[i] + best) & (lo[i] <= hi[j] + best)).all(axis=1)
        i, j = i[close_], j[close_]
        if not len(i):
            continue
        gap = np.abs(sid[i] - sid[j])
        adjacent = (pid[i] == pid[j]) & ((gap == 1) | (gap == nseg[i] - 1))
        i, j = i[~adjacent], j[~adjacent]
        if not len(i):
            continue
        a, b = S[i], S[j]
        dist = np.minimum.reduce([
            _point_segment_distance(a[:, 0], a[:, 1], *b.T),
            _point_segment_distance(a[:, 2], a[:, 3], *b.T),
            _point_segment_distance(b[:, 0], b[:, 1], *a.T),
            _point_segment_distance(b[:, 2], b[:, 3], *a.T),
        ])
        k = int(np.argmin(dist))
        if dist[k] < best:
            best, where = float(dist[k]), (owner[i[k]], owner[j[k]])
    return best, where[0], where[1]
