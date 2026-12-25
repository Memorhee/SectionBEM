"""Torsion constant J of a solid or multiply connected section by the boundary element method.

Prandtl stress function, unit shear modulus and twist rate:

    lap(Phi) = -2 in the section,  Phi = 0 on the outer boundary,  Phi = C_k on hole k

split as Phi = Phi0 + sum_k C_k Phi_k with

    Phi0 : lap = -2,  Phi0 = 0 on every boundary
    Phi_k: lap = 0,   Phi_k = 1 on hole k, 0 on the others

The hole constants follow from  closed_integral_(hole k) dPhi/dn ds = 2 A_k  and

    J = -1/2 closed_integral r^2 dPhi/dn ds - (Ixx + Iyy)        (about the centroid)

Discretisation: straight constant elements, collocation at element midpoints, influence
coefficients integrated analytically.

Accuracy measures built in:
  * the boundary orientation is normalised (outer CCW, holes CW), so input direction
    does not matter;
  * coordinates are divided by the bounding-box diagonal before solving. The ln(r)
    kernel is singular at one "degenerate scale" (e.g. a square of side ~1.694 or a
    circle of radius 1); scaling keeps the problem away from it;
  * elements are graded towards re-entrant corners, where dPhi/dn is singular;
  * J is computed on three nested meshes and Richardson-extrapolated, which matters for
    thin open sections where J << Ixx + Iyy amplifies the discretisation error.

The influence matrices are built in parallel with numba.
"""
from __future__ import annotations

import math
import os
import warnings
from dataclasses import dataclass, field

import numba
import numpy as np

from .geometry import orient, polygon_properties, signed_area

N_WORKERS = max(1, (os.cpu_count() or 1) - 2)             # leave two cores free
numba.set_num_threads(min(N_WORKERS, numba.config.NUMBA_NUM_THREADS))

__all__ = ["SectionResult", "calculate", "reentrant_corners"]


@dataclass
class SectionResult:
    area: float
    ixx: float              # about the centroidal x axis
    iyy: float              # about the centroidal y axis
    j: float                # torsion constant
    cx_pos: float           # xmax - xc
    cx_neg: float           # xc - xmin
    cy_pos: float           # ymax - yc
    cy_neg: float           # yc - ymin
    xc: float               # centroid in input coordinates
    yc: float
    n_elements: int         # elements of the finest mesh
    outer: np.ndarray = field(repr=False)          # closed, CCW, centroid at the origin
    holes: list = field(repr=False)                # closed, CW, centroid at the origin
    hole_areas: list = field(repr=False)
    hole_constants: np.ndarray = field(repr=False)  # C_k in scaled units
    j_levels: list = field(default_factory=list, repr=False)   # J per mesh, coarse -> fine
    j_order: float | None = None        # observed convergence order (None: no extrapolation)
    j_correction: float | None = None   # |J_extrapolated - J_finest|, a rough error bound


# ---------------------------------------------------------------------------
# influence coefficients
# ---------------------------------------------------------------------------
@numba.njit(parallel=True, cache=True)
def _influence(px, py, x1, y1, x2, y2, G, dG, dom_sum, want_dg):
    """Influence of every element on every collocation point (rows run in parallel).

    px, py : (m,) collocation points;  x1, y1, x2, y2 : (n,) element end points.
    Fills, with the kernel g = -ln(r) / (2 pi):
      G       : (m, n) integrals of g over the elements
      dG      : (m, n) integrals of dg/dn over the elements (only if want_dg)
      dom_sum : (m,) domain integral of g for lap(Phi) = -2, turned into a boundary
                integral through psi = r^2 / 4
    """
    for i in numba.prange(px.shape[0]):
        xi, yi = px[i], py[i]
        acc = 0.0
        for j in range(x1.shape[0]):
            ax, ay, bx, by = x1[j], y1[j], x2[j], y2[j]
            length = math.sqrt((bx - ax) ** 2 + (by - ay) ** 2)
            nx, ny = (by - ay) / length, (ax - bx) / length
            # |p(t) - P|^2 = A t^2 + B t + E for t in [0, 1] along the element
            A = length * length
            B = 2.0 * length * (-ny * (ax - xi) + nx * (ay - yi))
            E = (ax - xi) ** 2 + (ay - yi) ** 2
            D = math.sqrt(abs(4.0 * A * E - B * B))
            ba, ea = B / A, E / A
            # h = 2 x triangle area
            h = bx * ay - ax * by + xi * (by - ay) + yi * (ax - bx)
            # D / (A + E) ~ distance from the element line / element size: scale-free
            if D <= 1.0e-10 * (A + E):
                h1, h2 = 1.0 + 0.5 * ba, 0.5 * ba
                l1 = math.log(abs(h1)) if h1 != 0.0 else -math.inf
                l2 = math.log(abs(h2)) if h2 != 0.0 else -math.inf
                log_c = math.log(length) + h1 * l1 - h2 * l2
                G[i, j] = -0.5 / math.pi * length * (log_c - 1.0)
                if want_dg:
                    dG[i, j] = 0.0
                acc += h / (4.0 * math.pi) * (log_c - 1.5)
            else:
                at = math.atan((2.0 * A + B) / D) - math.atan(B / D)
                s = (2.0 * (math.log(length) - 1.0) - 0.5 * ba * math.log(abs(ea))
                     + (1.0 + 0.5 * ba) * math.log(abs(1.0 + ba + ea)) + (D / A) * at)
                G[i, j] = -0.25 / math.pi * length * s
                if want_dg:
                    dG[i, j] = -length / math.pi * (nx * (ax - xi) + ny * (ay - yi)) / D * at
                acc += h / (8.0 * math.pi) * (s - 1.0)
        dom_sum[i] = acc


def _r2_integral(x1, y1, x2, y2):
    """Integral of r^2 / 4 along each element (r = distance from the origin)."""
    length = np.hypot(x2 - x1, y2 - y1)
    a = 0.25 * length ** 2
    b = 0.5 * (x1 * x2 - x1 * x1 + y1 * y2 - y1 * y1)
    c = 0.25 * (x1 * x1 + y1 * y1)
    return (a / 3.0 + b / 2.0 + c) * length


# ---------------------------------------------------------------------------
# mesh
# ---------------------------------------------------------------------------
def reentrant_corners(boundary, material_left=True, min_angle_deg=10.0):
    """Flag the re-entrant vertices (material angle > 180 deg) of a closed boundary.

    material_left : True if the material lies left of the traversal (outer CCW, hole CW).
    A vertex counts only if the boundary turns away from the material by more than
    ``min_angle_deg``, so the small turns between fillet arc points are ignored.
    Returns one flag per vertex (closing point excluded).
    """
    p = np.asarray(boundary, float)[:-1]
    vin = p - np.roll(p, 1, axis=0)
    vout = np.roll(p, -1, axis=0) - p
    turn = np.degrees(np.arctan2(vin[:, 0] * vout[:, 1] - vin[:, 1] * vout[:, 0],
                                 (vin * vout).sum(axis=1)))       # + = left turn
    if not material_left:
        turn = -turn
    return turn < -min_angle_deg


def _break_points(length, h, graded_start, graded_end, h_min, ratio):
    """Element break points (fractions 0..1) along one straight segment.

    Uniform elements of about ``h``; from a graded end the elements start at ``h_min``
    and grow by ``ratio`` until they reach ``h``.
    """
    def uniform(L):
        n = 1 if L <= h else int(math.floor(L / h + 0.5))
        return [L * k / n for k in range(n + 1)]

    def graded(L):                                # measured from the graded end
        s, step, pts = 0.0, h_min, [0.0]
        while step < h and s + step < L - 0.5 * step:
            s += step
            pts.append(s)
            step *= ratio
        return pts + [s + v for v in uniform(L - s)[1:]]

    if graded_start and graded_end:
        g = graded(0.5 * length)
        pts = g + [length - v for v in reversed(g[:-1])]
    elif graded_start:
        pts = graded(length)
    elif graded_end:
        pts = [length - v for v in reversed(graded(length))]
    else:
        pts = uniform(length)
    return [v / length for v in pts]


@dataclass
class Mesh:
    x1: np.ndarray
    y1: np.ndarray
    x2: np.ndarray
    y2: np.ndarray
    boundary: np.ndarray        # 0 = outer, k = hole k

    def __len__(self):
        return len(self.x1)

    def subdivide(self, m: int) -> "Mesh":
        """Split every element into ``m`` equal elements."""
        if m == 1:
            return self
        t0, t1 = np.arange(m) / m, (np.arange(m) + 1) / m
        dx, dy = (self.x2 - self.x1)[:, None], (self.y2 - self.y1)[:, None]
        return Mesh((self.x1[:, None] + dx * t0).ravel(), (self.y1[:, None] + dy * t0).ravel(),
                    (self.x1[:, None] + dx * t1).ravel(), (self.y1[:, None] + dy * t1).ravel(),
                    np.repeat(self.boundary, m))


def build_mesh(boundaries, h, corner_flags=None, h_min=0.01, ratio=1.2) -> Mesh:
    """Split every boundary segment into elements of length about ``h``.

    corner_flags : per boundary, flags of vertices to grade towards (None = uniform)
    h_min        : first element length at a graded vertex, as a fraction of ``h``
    """
    parts = []
    for k, b in enumerate(boundaries):
        nv = len(b) - 1
        flags = corner_flags[k] if corner_flags is not None else np.zeros(nv, bool)
        for i in range(nv):
            p, q = b[i], b[i + 1]
            length = float(np.hypot(*(q - p)))
            if length == 0.0:
                continue
            t = np.array(_break_points(length, h, bool(flags[i]), bool(flags[(i + 1) % nv]),
                                       h_min * h, ratio))
            pts = p + np.outer(t, q - p)
            parts.append(np.column_stack([pts[:-1], pts[1:], np.full(len(t) - 1, k)]))
    a = np.vstack(parts)
    return Mesh(a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4].astype(int))


# ---------------------------------------------------------------------------
# solver
# ---------------------------------------------------------------------------
def _solve(mesh: Mesh, n_holes, hole_areas, polar_moment):
    """Solve one mesh (scaled units). Returns (J, hole constants)."""
    n = len(mesh)
    px, py = 0.5 * (mesh.x1 + mesh.x2), 0.5 * (mesh.y1 + mesh.y2)
    length = np.hypot(mesh.x2 - mesh.x1, mesh.y2 - mesh.y1)

    G = np.empty((n, n))
    dG = np.empty((n, n)) if n_holes else np.empty((0, 0))
    dom_sum = np.empty(n)
    _influence(px, py, mesh.x1, mesh.y1, mesh.x2, mesh.y2, G, dG, dom_sum, n_holes > 0)

    # one factorisation for Phi_1..Phi_nh and Phi0
    rhs = np.empty((n, n_holes + 1))
    for k in range(n_holes):
        on_hole = (mesh.boundary == k + 1).astype(float)
        rhs[:, k] = 0.5 * on_hole + dG @ on_hole
    rhs[:, n_holes] = -2.0 * dom_sum
    del dG
    sol = np.linalg.solve(G, rhs)
    dphi_k, dphi_0 = sol[:, :n_holes], sol[:, n_holes]

    # hole constants from the circulation condition around each hole
    c = np.zeros(n_holes)
    if n_holes:
        a = np.empty((n_holes, n_holes))
        b = np.empty(n_holes)
        for i in range(n_holes):
            on = mesh.boundary == i + 1
            a[i] = length[on] @ dphi_k[on]
            b[i] = 2.0 * hole_areas[i] - length[on] @ dphi_0[on]
        c = np.linalg.solve(a, b)

    dphi = dphi_0 + dphi_k @ c
    j = -2.0 * float(_r2_integral(mesh.x1, mesh.y1, mesh.x2, mesh.y2) @ dphi) - polar_moment
    return j, c


def _richardson(js):
    """Extrapolate J from three meshes with element size h, h/2, h/4.

    Returns (J, order, correction); order is None if the values do not converge regularly.
    """
    j1, j2, j3 = js
    if j2 != j3 and (j1 - j2) * (j2 - j3) > 0.0:
        ratio = (j1 - j2) / (j2 - j3)
        if 2.0 <= ratio <= 16.0:                  # observed order between 1 and 4
            j = j3 + (j3 - j2) / (ratio - 1.0)
            return j, math.log2(ratio), abs(j - j3)
    return j3, None, None


def calculate(outer, holes=(), *, n_elements=4000, extrapolate=True, refine_corners=True,
              refine_hmin=0.01, refine_ratio=1.2, refine_min_angle=10.0,
              max_elements=20000) -> SectionResult:
    """Section properties and torsion constant of a section.

    outer : (n, 2) closed outer boundary;  holes : closed inner boundaries.
            Either traversal direction is fine.
    n_elements : target element count of the finest mesh (element length =
                 perimeter / n_elements; corner grading adds elements).
                 4000: about 4 s, J within 0.05 % even for thin open sections.
                 Memory ~ 8 N^2 bytes, time ~ N^2 (matrix build) + N^3 (solve).
    extrapolate : Richardson extrapolation over meshes with n/4, n/2 and n elements
                  (30-50 % extra time). Warns if the correction exceeds 1 % of J.
    refine_corners : grade elements towards re-entrant corners.
    refine_hmin, refine_ratio : first element length there (fraction of the uniform
                  length) and the growth ratio away from the corner.
    refine_min_angle : minimum turn (deg) for a vertex to count as a corner.
    max_elements : refuse meshes finer than this (None = no limit).
    """
    outer = orient(np.array(outer, dtype=float), ccw=True)
    holes = [orient(np.array(h, dtype=float), ccw=False) for h in holes]

    # area, centroid, second moments (outer minus holes)
    po = polygon_properties(outer)
    ph = [polygon_properties(h) for h in holes]
    area = po.area - sum(p.area for p in ph)
    xc = (po.area * po.cx - sum(p.area * p.cx for p in ph)) / area
    yc = (po.area * po.cy - sum(p.area * p.cy for p in ph)) / area
    ixx = po.ixx - sum(p.ixx for p in ph) - area * yc ** 2
    iyy = po.iyy - sum(p.iyy for p in ph) - area * xc ** 2
    (xmin, ymin), (xmax, ymax) = outer.min(axis=0), outer.max(axis=0)

    # centroid to the origin, then scale to unit size (degenerate-scale guard)
    shift = np.array([xc, yc])
    outer_c, holes_c = outer - shift, [h - shift for h in holes]
    L = math.hypot(xmax - xmin, ymax - ymin)
    bnds = [outer_c / L] + [h / L for h in holes_c]
    hole_areas = [p.area / L ** 2 for p in ph]
    polar = (ixx + iyy) / L ** 4

    perimeter = sum(float(np.hypot(*np.diff(b, axis=0).T).sum()) for b in bnds)
    h = perimeter / float(n_elements)
    flags = None
    if refine_corners:
        flags = [reentrant_corners(b, material_left=True, min_angle_deg=refine_min_angle)
                 for b in bnds]

    # nested meshes: the base mesh is 4x coarser and is split into 2 and 4,
    # so the finest level is the requested mesh and h halves exactly
    levels = (1, 2, 4) if extrapolate else (1,)
    base = build_mesh(bnds, h * levels[-1], flags, h_min=refine_hmin, ratio=refine_ratio)
    n_fine = len(base) * levels[-1]
    if max_elements is not None and n_fine > max_elements:
        raise ValueError(f"mesh too fine: {n_fine} elements (limit {max_elements})")

    js, c = [], None
    for m in levels:
        j_s, c = _solve(base.subdivide(m), len(holes), hole_areas, polar)
        js.append(j_s * L ** 4)

    j, order, correction = js[-1], None, None
    if extrapolate:
        j, order, correction = _richardson(js)
        if order is None:
            warnings.warn("J did not converge regularly on the three meshes; returning the "
                          "finest-mesh value. Increase n_elements.", RuntimeWarning, stacklevel=2)
        elif correction > 0.01 * abs(j):
            warnings.warn(f"Richardson correction is {correction / abs(j):.1%} of J: mesh too "
                          f"coarse for this section (thin walls?). Increase n_elements.",
                          RuntimeWarning, stacklevel=2)

    return SectionResult(
        area=area, ixx=ixx, iyy=iyy, j=j,
        cx_pos=xmax - xc, cx_neg=xc - xmin, cy_pos=ymax - yc, cy_neg=yc - ymin,
        xc=xc, yc=yc, n_elements=n_fine,
        outer=outer_c, holes=holes_c, hole_areas=[p.area for p in ph], hole_constants=c,
        j_levels=js, j_order=order, j_correction=correction,
    )
