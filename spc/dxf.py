"""Read cross-sections from a DXF drawing and write them as spc TOML input.

    from spc.dxf import read_dxf, read_dxf_all, to_toml
    shape = read_dxf("bracket.dxf")              # exactly one section, else DxfError
    text = to_toml(shape, name="bracket")
    shapes = read_dxf_all("sheet.dxf")           # list, one DxfShape per section

Command line: ``python -m spc import bracket.dxf`` writes run/bracket/bracket.toml and
checks it; a drawing with several sections gives bracket-1, bracket-2, ...

How the drawing is read
-----------------------
1. Model space only. LWPOLYLINE / POLYLINE and block references (INSERT, also arrays)
   are exploded into LINE and ARC; ELLIPSE and SPLINE are flattened into short lines;
   CIRCLE is a closed boundary by itself. Text, dimensions, hatches etc. are ignored
   (and counted). Invisible entities, entities on layers that are off or frozen, and
   non-continuous linetypes (centre lines, hidden lines) are skipped. Layer "0" inside
   a block means the layer of the block reference, as in CAD.
2. The pieces are chained into closed loops with ``ezdxf.edgeminer``. Two open ends that
   face each other across a gap below 0.05 % of the loop size (rounded coordinates) are
   joined and reported; with an explicit ``gap_tol`` only that distance counts. Any other
   open end, or a point where three or more pieces meet, is an error with its
   coordinates (a line ending on the middle of another line is reported as such: trim
   it in CAD).
3. Loops are sorted by nesting: every loop not inside any other is the outer boundary
   of its own section, and the loops directly inside it are its holes. Sections are
   numbered like text: top row first, left to right. A shape inside a hole, and
   outlines that touch or cross, are errors.
4. Each loop becomes a TOML point list. An arc between two straight lines and tangent
   to both is a fillet: it is written as the corner point with its radius ``[x, y, R]``,
   so the TOML reads like the drawing's dimensions. Any other arc is written as points
   every ``arc_deg`` degrees. A loop that is a single CIRCLE becomes
   ``circle = {center, d}`` for a hole, or a square with R = d/2 corners for the outer.

Coordinates are copied as drawn (no unit conversion), except that a section further than
1000 x its size from (0, 0) is moved to the origin to keep its digits; the unit label comes from the
drawing header ($INSUNITS) or must be given.
"""
from __future__ import annotations

import json
import math
from collections import Counter
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from . import geometry as G

INSUNITS = {1: "in", 2: "ft", 4: "mm", 5: "cm", 6: "m"}
CONTINUOUS = {"", "CONTINUOUS", "BYBLOCK"}
TOL_REL = 1e-7            # points closer than this fraction of the drawing are the same
AUTO_GAP_REL = 5e-4       # open ends joined automatically, fraction of the loop size
FIT_REL = 1e-5            # an arc this close to a true fillet is one, fraction of loop size
FLATTEN_REL = 1e-4        # chord deviation for ELLIPSE / SPLINE, fraction of its own size
FAR = 1000                # origin "auto": distance from (0, 0) in section sizes
ARC_DEG_MAX = 30.0
USED = {"LINE", "ARC", "CIRCLE", "LWPOLYLINE", "POLYLINE", "INSERT", "ELLIPSE", "SPLINE"}


class DxfError(Exception):
    """The drawing cannot be read as closed sections."""

    def __init__(self, path, problems):
        self.problems = list(problems)
        super().__init__(f"{path}: " + "; ".join(self.problems))


@dataclass(frozen=True)
class Seg:
    """A straight line or a circular arc, oriented from p0 to p1."""
    p0: tuple
    p1: tuple
    source: str                   # "LINE #1A on layer SECTION"
    center: tuple = None          # arcs only
    r: float = 0.0
    sweep: float = 0.0            # signed angle p0 -> p1 about center, CCW positive
    layer: str = ""

    @property
    def is_arc(self):
        return self.center is not None

    def reversed(self):
        return replace(self, p0=self.p1, p1=self.p0, sweep=-self.sweep)

    def direction(self, at_end):
        """Unit tangent at p0 (at_end False) or p1, in the direction of travel."""
        if not self.is_arc:
            d = np.subtract(self.p1, self.p0)
            return d / np.hypot(*d)
        p = self.p1 if at_end else self.p0
        rx, ry = p[0] - self.center[0], p[1] - self.center[1]
        s = math.copysign(1.0, self.sweep)
        return np.array([-ry * s, rx * s]) / math.hypot(rx, ry)

    def points(self, arc_deg):
        """p0 and the interior points (p1 excluded), arcs split every arc_deg or finer."""
        if not self.is_arc:
            return [self.p0]
        n = max(1, math.ceil(abs(math.degrees(self.sweep)) / arc_deg - 1e-9))
        a0 = math.atan2(self.p0[1] - self.center[1], self.p0[0] - self.center[0])
        cx, cy = self.center
        return [self.p0] + [(cx + self.r * math.cos(a0 + self.sweep * k / n),
                             cy + self.r * math.sin(a0 + self.sweep * k / n))
                            for k in range(1, n)]

    def distance(self, p):
        """Distance from point p to this segment."""
        if not self.is_arc:
            return G._point_segment_distance(p[0], p[1], *self.p0, *self.p1)
        a0 = math.atan2(self.p0[1] - self.center[1], self.p0[0] - self.center[0])
        a = math.atan2(p[1] - self.center[1], p[0] - self.center[0])
        t = ((a - a0) * math.copysign(1, self.sweep)) % (2 * math.pi)
        if t <= abs(self.sweep):
            return abs(math.hypot(p[0] - self.center[0], p[1] - self.center[1]) - self.r)
        return min(math.dist(p, self.p0), math.dist(p, self.p1))


@dataclass
class Loop:
    segs: list = None             # oriented, chained
    circle: tuple = None          # (cx, cy, d) for a lone CIRCLE
    gap: float = 0.0              # widest gap joined in it
    layer: str = ""
    polygon: np.ndarray = None    # closed, discretised (for nesting and areas)

    @property
    def size(self):
        return float(np.hypot(*np.ptp(self.polygon, axis=0)))


@dataclass
class DxfShape:
    path: str
    units: str | None             # from $INSUNITS, None if unitless
    outer: dict                   # {"points": rows} with rows [x, y] or [x, y, R]
    holes: list                   # {"points": rows} or {"circle": (cx, cy, d)}
    arc_deg: float
    warnings: list = field(default_factory=list)
    stats: dict = field(default_factory=dict)


# ---------------------------------------------------------------------------
# entities -> segments
# ---------------------------------------------------------------------------
def _xy(v):
    return (float(v[0]), float(v[1]))


def _label(e):
    return f"{e.dxftype()} #{e.dxf.handle or '?'} on layer {e.dxf.layer}"


def _planar(e):
    ext = e.dxf.get("extrusion", (0.0, 0.0, 1.0))
    return abs(ext[0]) < 1e-9 and abs(ext[1]) < 1e-9


def _arc_seg(e, source):
    """ARC entity -> Seg in world coordinates (OCS extrusion +Z or -Z)."""
    flip = e.dxf.get("extrusion", (0, 0, 1))[2] < 0      # mirrored: CCW in OCS is CW
    sweep = math.radians((e.dxf.end_angle - e.dxf.start_angle) % 360.0) or 2 * math.pi
    c = _xy(e.ocs().to_wcs(e.dxf.center))
    return Seg(_xy(e.start_point), _xy(e.end_point), source, c, float(e.dxf.radius),
               -sweep if flip else sweep)


class _Collector:
    """Turns visible entities into segs and circles; everything else is counted."""

    def __init__(self, doc, layers):
        self.doc = doc
        self.layers = {s.upper() for s in layers} if layers else None
        self.segs, self.circles = [], []
        self.ignored, self.skipped, self.used = Counter(), Counter(), Counter()
        self.notes, self.problems = [], []

    def _layer(self, name):
        return self.doc.layers.get(name) if self.doc.layers.has_entry(name) else None

    def add(self, e, parent=None, block=None):
        """parent: layer of the enclosing block reference, block: name of the block."""
        kind = e.dxftype()
        name = parent if parent is not None and e.dxf.layer == "0" else e.dxf.layer
        layer = self._layer(name)
        if kind not in USED:
            self.ignored[kind] += 1
        elif e.dxf.get("invisible", 0):
            self.skipped["invisible"] += 1
        elif layer is not None and layer.is_frozen():
            self.skipped["layer off/frozen"] += 1
        elif kind == "INSERT":
            self._insert(e, name)
        elif layer is not None and layer.is_off():
            self.skipped["layer off/frozen"] += 1
        elif self.layers is not None and name.upper() not in self.layers:
            self.skipped["other layer"] += 1
        else:
            lt = e.dxf.get("linetype", "BYLAYER").upper()
            if lt == "BYLAYER":
                lt = layer.dxf.get("linetype", "CONTINUOUS").upper() if layer else ""
            if lt not in CONTINUOUS:
                self.skipped[f"linetype {lt}"] += 1
                return
            self.used[kind] += 1
            source = _label(e) + (f" in block {block}" if block else "")
            ns, nc = len(self.segs), len(self.circles)
            try:
                self._convert(e, kind, source)
                self.segs[ns:] = [replace(s, layer=name) for s in self.segs[ns:]]
                self.circles[nc:] = [(*c, name) for c in self.circles[nc:]]
            except (ArithmeticError, ValueError) as err:
                self.problems.append(f"{source}: cannot be converted ({err})")

    def _insert(self, e, layer):
        name = e.dxf.name
        if name not in self.doc.blocks:
            self.notes.append(f"block {name} has no definition in this file, skipped")
            return
        if self.doc.blocks.get(name).block.is_xref:
            self.notes.append(f"block {name} is an external reference, skipped; "
                              f"bind it in CAD to use it")
            return
        self.used["INSERT"] += 1
        for ref in (e.multi_insert() if e.mcount > 1 else [e]):
            for v in ref.virtual_entities():
                self.add(v, parent=layer, block=name)

    def _convert(self, e, kind, source):
        if kind in ("LWPOLYLINE", "POLYLINE"):
            if kind == "POLYLINE" and not (e.is_2d_polyline or e.is_3d_polyline):
                self.problems.append(f"{source}: a mesh is not supported")
                return
            for v in e.virtual_entities():
                self._convert(v, v.dxftype(), source)
            return
        if kind == "LINE":
            pts = [e.dxf.start, e.dxf.end]
        elif kind == "SPLINE":
            ctrl = np.array([tuple(q) for q in (*e.control_points, *e.fit_points)])
            pts = list(e.flattening(FLATTEN_REL * float(np.ptp(ctrl, axis=0).max()) or 1.0))
        elif not _planar(e):
            self.problems.append(f"{source}: not drawn in the XY plane")
            return
        elif kind == "ELLIPSE":
            pts = list(e.flattening(FLATTEN_REL * 2 * e.dxf.major_axis.magnitude or 1.0))
        else:                                             # ARC, CIRCLE
            r = float(e.dxf.radius)
            c = _xy(e.ocs().to_wcs(e.dxf.center))
            if not all(map(math.isfinite, (*c, r))):
                raise ValueError("invalid coordinate")
            if r <= 0:
                self.skipped["zero radius"] += 1
                return
            s = _arc_seg(e, source) if kind == "ARC" else None
            if s is not None and abs(s.sweep) < 2 * math.pi:
                self.segs.append(s)
            else:                                         # a 360 degree arc is a circle
                self.circles.append((*c, 2 * r))
            return
        a = np.array([tuple(q) for q in pts], dtype=float)
        if not np.isfinite(a).all():
            raise ValueError("invalid coordinate")
        if np.ptp(a[:, 2]) > 1e-6 * np.ptp(a, axis=0).max():
            self.problems.append(f"{source}: not flat, z goes from {a[:, 2].min():.6g} "
                                 f"to {a[:, 2].max():.6g}")
            return
        self.segs += [Seg(_xy(u), _xy(v), source) for u, v in zip(a, a[1:])]


def _extent(segs, circles):
    """(size, largest coordinate) of the collected pieces."""
    pts = [p for s in segs for p in (s.p0, s.p1)]
    round_ = [(cx, cy, d / 2) for cx, cy, d, _ in circles]
    round_ += [(*s.center, s.r) for s in segs if s.is_arc and abs(s.sweep) > math.pi]
    pts += [(cx + k * r, cy + k * r) for cx, cy, r in round_ for k in (-1, 1)]
    if not pts:
        return 0.0, 0.0
    a = np.array(pts)
    return float(np.hypot(*np.ptp(a, axis=0))), float(np.abs(a).max())


def _dedupe(segs, circles, tol):
    """Drop pieces shorter than tol and pieces drawn twice (either direction)."""
    def key(p):
        return (round(p[0] / tol), round(p[1] / tol))

    seen, out, rings, dup, short = set(), [], [], 0, 0
    for s in segs:
        if math.dist(s.p0, s.p1) <= tol:
            short += s.p0 != s.p1
            continue
        # the midpoint tells the two halves of a circle apart
        mid = s.points(math.degrees(abs(s.sweep)) / 2)[1] if s.is_arc else None
        k = (*sorted((key(s.p0), key(s.p1))), mid and key(mid))
        if k in seen:
            dup += 1
            continue
        seen.add(k)
        out.append(s)
    for c in circles:
        k = (key(c[:2]), round(c[2] / tol))
        if k in seen:
            dup += 1
            continue
        seen.add(k)
        rings.append(c)
    return out, rings, dup, short


# ---------------------------------------------------------------------------
# segments -> loops
# ---------------------------------------------------------------------------
def _fmt_pt(p):
    return f"({p[0]:.6g}, {p[1]:.6g})"


def _deposit(segs, tol):
    from ezdxf import edgeminer as em
    return em.Deposit([em.make_edge((*s.p0, 0.0), (*s.p1, 0.0), payload=i)
                       for i, s in enumerate(segs)], gap_tol=tol)


def _open_ends(dep, segs):
    """[(segment index, "p0" | "p1", point)] of ends nothing is connected to."""
    return [(e.payload, end, getattr(segs[e.payload], end))
            for e in dep.find_leafs() for end in ("p0", "p1")
            if dep.degree((*getattr(segs[e.payload], end), 0.0)) == 1]


def _nearest_end(ends):
    """For every open end: (distance, index) of the nearest end of another piece."""
    xy = np.array([p for _, _, p in ends])
    owner = np.array([i for i, _, _ in ends])
    out = []
    for k, p in enumerate(xy):
        d = np.hypot(*(xy - p).T)
        d[owner == owner[k]] = np.inf
        j = int(np.argmin(d))
        out.append((float(d[j]), j))
    return out


def _join_gaps(segs, dep, limit):
    """Snap open ends that are each other's nearest and closer than limit.

    Returns (segments, {joined point: gap width}); widths are checked against the size
    of the finished loop by the caller.
    """
    ends = _open_ends(dep, segs)
    segs, gaps = list(segs), {}
    if not ends:
        return segs, gaps
    near = _nearest_end(ends)
    for k, (d, j) in enumerate(near):
        if d <= limit and near[j][1] == k and k < j:
            p = ends[k][2]
            i, end, _ = ends[j]
            segs[i] = replace(segs[i], **{end: p})
            gaps[p] = d
    return segs, gaps


def _chain(segs, dep, tol):
    """Chain segments into closed loops; returns (loops, problems)."""
    from ezdxf import edgeminer as em

    problems = []
    ends = _open_ends(dep, segs)
    for (i, _, p), (d, _) in zip(ends, _nearest_end(ends) if ends else []):
        s = segs[i]
        on = [o for o in segs if o is not s and o.distance(p) <= tol]
        hint = (f"; it ends on the middle of {on[0].source} - split or trim there" if on
                else f"; the nearest other open end is {d:.4g} away" if d < math.inf else "")
        problems.append(f"open end at {_fmt_pt(p)} ({s.source}){hint}")
    branch = {}
    for s in segs:
        for p in (s.p0, s.p1):
            d = dep.degree((*p, 0.0))
            if d > 2:
                branch.setdefault((round(p[0] / tol), round(p[1] / tol)), (p, d))
    problems += [f"{d} pieces meet at {_fmt_pt(p)}; a boundary point joins exactly two"
                 for p, d in branch.values()]
    if problems:
        return None, problems

    loops = []
    for chain in em.find_all_loops(dep, timeout=30.0):
        oriented = []
        for e in chain:
            s = segs[e.payload]
            start = (e.start[0], e.start[1])
            oriented.append(s if math.dist(s.p0, start) <= math.dist(s.p1, start)
                            else s.reversed())
        loops.append(oriented)
    if sum(map(len, loops)) != len(segs):
        return None, ["could not split the drawing into separate closed loops"]
    return loops, []


def _merge_collinear(segs):
    """Join consecutive straight pieces that continue in the same direction."""
    out = list(segs)
    i = 0
    while len(out) > 2 and i < len(out):
        a, b = out[i], out[(i + 1) % len(out)]
        if not a.is_arc and not b.is_arc:
            da, db = a.direction(True), b.direction(False)
            if abs(da[0] * db[1] - da[1] * db[0]) < 1e-9 and da @ db > 0:
                out[i] = replace(a, p1=b.p1)
                del out[(i + 1) % len(out)]
                if i >= len(out):
                    i = 0
                continue
        i += 1
    return out


def _line_intersection(p, d, q, e):
    den = d[0] * e[1] - d[1] * e[0]
    t = ((q[0] - p[0]) * e[1] - (q[1] - p[1]) * e[0]) / den
    return (p[0] + t * d[0], p[1] + t * d[1])


def _is_fillet(a, s, b, fit):
    """True if arc s is, within distance fit, the fillet between the lines a and b."""
    if not s.is_arc or a.is_arc or b.is_arc or abs(s.sweep) > math.pi - 1e-3:
        return False
    if min(math.dist(a.p0, a.p1), math.dist(b.p0, b.p1)) <= 4 * fit:
        return False
    da, db = a.direction(True), b.direction(False)
    turn = math.atan2(da[0] * db[1] - da[1] * db[0], da @ db)
    if abs(turn - s.sweep) > 0.02 or abs(turn) < 1e-6:
        return False
    c = np.array(_line_intersection(a.p1, da, b.p0, db))
    t = s.r * math.tan(abs(turn) / 2)
    return (math.dist(c - t * da, s.p0) <= fit and math.dist(c + t * db, s.p1) <= fit)


def _rows(segs, arc_deg, fit):
    """Oriented loop -> TOML point rows; returns (rows, n_fillets, n_arcs)."""
    n = len(segs)
    fillet = [_is_fillet(segs[i - 1], s, segs[(i + 1) % n], fit) for i, s in enumerate(segs)]
    rows, arcs = [], 0
    for i, s in enumerate(segs):
        if fillet[i]:
            a, b = segs[i - 1], segs[(i + 1) % n]
            c = _line_intersection(a.p1, a.direction(True), b.p0, b.direction(False))
            rows.append([c[0], c[1], s.r])
        elif s.is_arc:
            rows += [list(p) for p in s.points(arc_deg)]
            arcs += 1
        elif not fillet[i - 1]:
            rows.append(list(s.p0))
    return rows, sum(fillet), arcs


def _polygon(loop, arc_deg):
    if loop.circle:
        return G.circle_points(*loop.circle[:3], arc_deg)
    pts = [p for s in loop.segs for p in s.points(arc_deg)]
    return G.close(np.array(pts))


# ---------------------------------------------------------------------------
# public
# ---------------------------------------------------------------------------
def read_dxf(path, **options) -> DxfShape:
    """Read a drawing that holds exactly one section (options: see read_dxf_all)."""
    shapes = read_dxf_all(path, **options)
    if len(shapes) > 1:
        raise DxfError(path, [f"{len(shapes)} separate sections; use read_dxf_all"])
    return shapes[0]


def _reading_order(loops):
    """Sort outlines top row first, left to right within a row."""
    box = {id(lp): (lp.polygon.min(axis=0), lp.polygon.max(axis=0)) for lp in loops}
    left = sorted(loops, key=lambda lp: -box[id(lp)][1][1])
    out = []
    while left:
        lo, hi = box[id(left[0])]                 # the row = centres level with this one
        row = [lp for lp in left if lo[1] <= sum(b[1] for b in box[id(lp)]) / 2 <= hi[1]]
        out += sorted(row, key=lambda lp: box[id(lp)][0][0])
        left = [lp for lp in left if not any(lp is r for r in row)]
    return out


def _contacts(loops, tol):
    """Problems for outlines (outer or hole) that touch or cross each other."""
    lo = np.array([lp.polygon.min(axis=0) for lp in loops])
    hi = np.array([lp.polygon.max(axis=0) for lp in loops])
    problems = []
    for i, a in enumerate(loops):
        meet = ((lo[i] <= hi + tol) & (lo <= hi[i] + tol)).all(axis=1)
        for j in np.flatnonzero(meet):
            hit = G.crossings(a.polygon, loops[j].polygon, tol=tol, limit=1) if j > i else []
            if hit:
                k = hit[0][0]
                problems.append(f"two outlines touch or cross near "
                                f"{_fmt_pt(a.polygon[k:k + 2].mean(axis=0))}; join them into "
                                f"one outline or move them apart")
    return problems


def _depths(loops):
    """Number of other loops around each loop."""
    lo = np.array([lp.polygon.min(axis=0) for lp in loops])
    hi = np.array([lp.polygon.max(axis=0) for lp in loops])
    out = []
    for i, lp in enumerate(loops):
        p = lp.polygon[0]
        around = np.flatnonzero(((lo <= p) & (p <= hi)).all(axis=1))
        out.append(sum(G.point_in_polygon(p, loops[j].polygon) for j in around if j != i))
    return out


def read_dxf_all(path, *, layers=None, gap_tol=None, arc_deg=2.0, origin="auto") -> list:
    """Read every closed section (outer boundary + holes) of a DXF file.

    layers  : only use entities on these layers (default: all visible layers)
    gap_tol : join endpoints closer than this (default: facing open ends closer than
              0.05 % of the loop size, see the module docstring)
    arc_deg : angle step for arcs that are not fillets (fillets keep their radius)
    origin  : "keep" the drawing coordinates, "center" = move the bounding-box centre of
              each section to (0, 0), "auto" = center only sections far from (0, 0)
    """
    import ezdxf

    path = Path(path)
    if not 0 < arc_deg <= ARC_DEG_MAX:
        raise DxfError(path, [f"arc_deg must be in (0, {ARC_DEG_MAX:g}], got {arc_deg:g}"])
    if gap_tol is not None and not 0 < gap_tol < math.inf:
        raise DxfError(path, [f"gap_tol must be a positive distance, got {gap_tol:g}"])
    try:
        doc = ezdxf.readfile(path)
    except IOError as e:
        raise DxfError(path, [f"cannot read the file: {e}"]) from None
    except ezdxf.DXFStructureError as e:
        raise DxfError(path, [f"not a valid DXF file: {e}"]) from None

    col = _Collector(doc, layers)
    for e in doc.modelspace():
        col.add(e)
    if col.problems:
        raise DxfError(path, col.problems)
    size, far = _extent(col.segs, col.circles)
    if size == 0.0:
        found = sorted({e.dxf.layer for e in doc.modelspace() if e.dxftype() in USED})
        hint = f"; layers in this file: {', '.join(found)}" if layers and found else ""
        raise DxfError(path, ["no lines, arcs, circles or polylines to read in model space"
                              + hint, *col.notes])
    tol = gap_tol or max(TOL_REL * size, 8 * np.finfo(float).eps * far)
    segs, circles, dup, short = _dedupe(col.segs, col.circles, tol)
    warns = list(dict.fromkeys(col.notes))
    if dup:
        warns.append(f"{dup} piece(s) drawn twice were used once")
    if short:
        warns.append(f"{short} piece(s) shorter than {tol:.3g} were dropped")
    if col.ignored:
        warns.append("ignored: " + ", ".join(f"{n} {k}" for k, n in sorted(col.ignored.items())))
    if col.skipped:
        warns.append("skipped: " + ", ".join(f"{n} ({k})" for k, n in sorted(col.skipped.items())))

    chains, problems, gaps = [], [], {}
    if segs:
        dep = _deposit(segs, tol)
        if gap_tol is None:
            segs, gaps = _join_gaps(segs, dep, AUTO_GAP_REL * size)
            dep = _deposit(segs, tol) if gaps else dep
        chains, problems = _chain(segs, dep, tol)
    if problems:
        raise DxfError(path, problems)
    loops = [Loop(segs=_merge_collinear(c), layer=c[0].layer, gap=max(gaps.get(s.p0, 0.0) for s in c))
             for c in chains]
    loops += [Loop(circle=c[:3], layer=c[3]) for c in circles]
    if not loops:
        raise DxfError(path, ["no closed boundary found"])
    for lp in loops:
        lp.polygon = _polygon(lp, arc_deg)
    wide = [lp for lp in loops if lp.gap > AUTO_GAP_REL * lp.size]
    if wide:
        raise DxfError(path, [f"open end: a gap of {lp.gap:.4g} in the outline near "
                              f"{_fmt_pt(lp.polygon[0])}; fix it or allow it with --gap-tol"
                              for lp in wide])
    if gaps:
        warns.append(f"{len(gaps)} gap(s) between open ends joined, widest "
                     f"{max(gaps.values()):.3g}")

    problems = _contacts(loops, tol)
    if problems:
        raise DxfError(path, problems)
    depth = _depths(loops)                        # nesting depth: 0 = outer, 1 = hole
    tops = [lp for lp, d in zip(loops, depth) if d == 0]
    problems = [f"a shape inside a hole near {_fmt_pt(lp.polygon[0])} (nesting depth {d}); "
                f"if the outermost loop is a drawing frame, leave it out with --layer"
                for lp, d in zip(loops, depth) if d >= 2]
    if problems:
        raise DxfError(path, problems)

    inner = [lp for lp, d in zip(loops, depth) if d == 1]
    units = INSUNITS.get(doc.header.get("$INSUNITS", 0))
    shapes = []
    for outer in _reading_order(tops):
        holes = [lp for lp in inner if G.point_in_polygon(lp.polygon[0], outer.polygon)]
        shape = _shape(path, units, outer, holes, arc_deg, origin, warns)
        shape.stats |= {"entities": dict(col.used), "pieces": len(segs), "gap_tol": tol}
        shapes.append(shape)
    return shapes


def _is_convex(polygon):
    p = G.open_(G.orient(polygon))
    d = np.roll(p, -1, axis=0) - p
    d = d / np.hypot(*d.T)[:, None]
    e = np.roll(d, -1, axis=0)
    return bool((d[:, 0] * e[:, 1] - d[:, 1] * e[:, 0] > -1e-3).all())


def _looks_like_frame(outer, holes):
    """A sharp rectangle around shapes that are more likely sections than openings.

    Real openings are nearly always convex (round, slot, rectangle), and drawn on the
    layer of the outline. Plain round holes on a layer of their own are common, too.
    """
    s = outer.segs or []
    if not holes or len(s) != 4 or any(q.is_arc for q in s):
        return False
    if any(abs(s[i - 1].direction(True) @ s[i].direction(False)) > 1e-3 for i in range(4)):
        return False
    if not all(_is_convex(h.polygon) for h in holes):
        return True
    return (all(h.layer.upper() != outer.layer.upper() for h in holes)
            and not all(h.circle for h in holes))


def _shape(path, units, outer, holes, arc_deg, origin, warns) -> DxfShape:
    """One outer loop and its holes -> DxfShape."""
    warns = list(warns)
    if _looks_like_frame(outer, holes):
        warns.insert(0, f"CHECK: the outline (layer {outer.layer}) may be a drawing frame and "
                     f"its {len(holes)} hole(s) the real section(s) (layer "
                     f"{', '.join(sorted({h.layer for h in holes}))}); if so, read only the "
                     f"section with --layer. Look at the preview")
    lo, hi = outer.polygon.min(axis=0), outer.polygon.max(axis=0)
    mid, width = (lo + hi) / 2, (hi - lo).max()
    away = np.abs(mid).max() > FAR * width        # squares of the distance eat the digits
    shift = mid if origin == "center" or (origin == "auto" and away) else np.zeros(2)
    if away and origin == "auto":
        warns.append(f"a section far from (0, 0) was moved to the origin, by "
                     f"{_fmt_pt(-mid)}; --origin keep leaves it in place")
    elif away and origin == "keep":
        warns.append("a section lies far from (0, 0); the results lose digits")

    n_fil = n_arc = 0

    def emit(lp, is_outer):
        nonlocal n_fil, n_arc
        if lp.circle:
            cx, cy, d = lp.circle
            cx, cy = cx - shift[0], cy - shift[1]
            if not is_outer:
                return {"circle": (cx, cy, d)}
            r = d / 2
            n_fil += 4
            return {"points": [[cx - r, cy - r, r], [cx + r, cy - r, r],
                               [cx + r, cy + r, r], [cx - r, cy + r, r]]}
        rows, f, a = _rows(lp.segs, arc_deg, FIT_REL * lp.size + 2 * lp.gap)
        n_fil += f
        n_arc += a
        return {"points": [[x - shift[0], y - shift[1], *rest] for x, y, *rest in rows]}

    shape = DxfShape(str(path), units, emit(outer, True), [emit(h, False) for h in holes],
                     arc_deg, warns)
    shape.stats = {"loops": 1 + len(holes), "holes": len(holes), "fillets": n_fil,
                   "arcs_as_points": n_arc, "shift": [float(shift[0]), float(shift[1])],
                   "box": [*map(float, lo), *map(float, hi)]}
    return shape


def _num(v, decimals):
    s = repr(round(float(v), decimals) + 0.0)     # + 0.0 turns -0.0 into 0.0
    return s[:-2] if s.endswith(".0") else s


def _point_lines(rows, dec, per_line=4):
    cells = ["[" + ", ".join(_num(v, dec) for v in r) + "]" for r in rows]
    lines = [", ".join(cells[i:i + per_line]) for i in range(0, len(cells), per_line)]
    return "points = [\n" + ",\n".join("  " + ln for ln in lines) + ",\n]\n"


def to_toml(shape: DxfShape, *, name=None, units=None) -> str:
    """TOML input text for spc (see spc.loader for the schema)."""
    units = units or shape.units
    if not units:
        raise ValueError("the drawing has no units ($INSUNITS); give units, e.g. 'mm'")
    src = Path(shape.path).name
    st = shape.stats
    x0, y0, x1, y1 = st["box"]                    # 12 digits relative to the section size
    dec = 12 - math.floor(math.log10(max(x1 - x0, y1 - y0)))
    out = [f"# imported from {src} by `python -m spc import`",
           f"# {st['loops']} loop(s), {st['fillets']} fillet(s) kept as radii, "
           f"{st['arcs_as_points']} other arc(s) as points"]
    if any(st["shift"]):
        out.append(f"# moved by ({_num(-st['shift'][0], dec)}, {_num(-st['shift'][1], dec)}) "
                   f"from the drawing coordinates")
    out += ["", "[meta]", f'units = "{units}"',
            f"name  = {json.dumps(name or Path(shape.path).stem, ensure_ascii=False)}",
            f"description = {json.dumps('DXF import: ' + src, ensure_ascii=False)}", ""]
    if shape.arc_deg != 2.0:
        out += ["[analysis]", f"arc_deg = {shape.arc_deg:g}", ""]
    out += ["[outer]", _point_lines(shape.outer["points"], dec)]
    for h in shape.holes:
        out.append("[[hole]]")
        if "circle" in h:
            cx, cy, d = h["circle"]
            out.append(f"circle = {{ center = [{_num(cx, dec)}, {_num(cy, dec)}], d = {_num(d, dec)} }}\n")
        else:
            out.append(_point_lines(h["points"], dec))
    return "\n".join(out)
