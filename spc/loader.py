"""Load a section from a TOML file, validate it, and compute its properties.

One section per file.

Input schema
------------
    [meta]
    units = "mm"                 # required: mm | cm | m | in | ft (label only, no conversion)
    name  = "bracket-A"          # optional, default: file name without extension
    description = "..."          # optional

    [analysis]                   # optional, defaults shown
    n_elements     = 4000        # 100 .. 20000, element count of the finest mesh
    extrapolate    = true        # Richardson extrapolation of J over 3 meshes
    arc_deg        = 2.0         # 0 < arc_deg <= 30, angle step for fillet arcs / circles
    refine_corners = true        # graded mesh at re-entrant corners

    [outer]                      # required
    points = [[x, y], [x, y, R], ...]   # R = fillet radius at that corner (default 0)

    [[hole]]                     # optional, any number
    points = [[x, y], ...]       # polygon hole, same format as outer
    [[hole]]
    circle = { center = [x, y], d = 40 }

Point order and direction (CW/CCW) are free; a closing point equal to the first is optional.
Each hole is its own boundary.  Every problem is reported with its place
("outer, point 3", "hole 2, point 5", "[analysis] arc_deg"); point numbers count from 1
in the order written in the file.
"""
from __future__ import annotations

import difflib
import math
import tomllib
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import geometry as G
from .bem import calculate

UNITS = {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "in": 0.0254, "ft": 0.3048}
ANALYSIS_DEFAULTS = {"n_elements": 4000, "extrapolate": True, "arc_deg": 2.0,
                     "refine_corners": True}
N_ELEMENTS_RANGE = (100, 20000)
ARC_DEG_MAX = 30.0
REL_TOL = 1e-9            # points closer than REL_TOL * section size are "the same"


# ----------------------------------------------------------------------------
# data
# ----------------------------------------------------------------------------
@dataclass
class Issue:
    level: str                    # "error" | "warning"
    code: str                     # stable identifier, e.g. "self_intersection"
    message: str
    where: str = ""               # "outer, point 3", "hole 2", "[meta] units", ...
    boundary: object = None       # "outer" | hole index (0-based) | None
    points: tuple = ()            # 0-based input point indices on that boundary

    def __str__(self):
        loc = f" {self.where}:" if self.where else ""
        return f"{self.level.upper()} [{self.code}]{loc} {self.message}"

    def as_dict(self):
        return {"level": self.level, "code": self.code, "where": self.where,
                "message": self.message}


@dataclass
class Boundary:
    key: object                   # "outer" or hole index (0-based)
    pts: np.ndarray = None        # (n,2) input points, not closed (polygon only)
    r: np.ndarray = None          # (n,) fillet radii
    circle: tuple = None          # (cx, cy, d) for a circle hole
    geom: np.ndarray = None       # closed boundary after fillets / discretisation

    @property
    def label(self):
        return "outer" if self.key == "outer" else f"hole {self.key + 1}"

    def at(self, i=None):
        """Location text for input point i (0-based)."""
        return self.label if i is None else f"{self.label}, point {i + 1}"


@dataclass
class Section:
    path: Path = None
    name: str = "section"
    units: str = None
    description: str = ""
    analysis: dict = field(default_factory=lambda: dict(ANALYSIS_DEFAULTS))
    outer: Boundary = None
    holes: list = field(default_factory=list)
    issues: list = field(default_factory=list)
    info: dict = field(default_factory=dict)

    @property
    def errors(self):
        return [i for i in self.issues if i.level == "error"]

    @property
    def warnings(self):
        return [i for i in self.issues if i.level == "warning"]

    @property
    def ok(self):
        return not self.errors

    def boundaries(self):
        return ([self.outer] if self.outer is not None else []) + list(self.holes)

    def _add(self, level, code, message, where="", boundary=None, points=()):
        self.issues.append(Issue(level, code, message, where, boundary, tuple(points)))

    def error(self, *a, **k):
        self._add("error", *a, **k)

    def warn(self, *a, **k):
        self._add("warning", *a, **k)


class InputError(Exception):
    def __init__(self, section):
        self.section = section
        lines = [str(i) for i in section.errors]
        super().__init__(f"{section.name}: {len(lines)} input error(s)\n  " + "\n  ".join(lines))


# ----------------------------------------------------------------------------
# parsing
# ----------------------------------------------------------------------------
def _is_num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _unknown_keys(sec, table, allowed, where):
    for k in table:
        if k not in allowed:
            hint = difflib.get_close_matches(k, allowed, n=1)
            more = f" (did you mean '{hint[0]}'?)" if hint else f" (allowed: {', '.join(allowed)})"
            sec.error("unknown_key", f"unknown key '{k}'{more}", where)


def _parse_points(sec, raw, b):
    """Fill b.pts / b.r from a TOML points list.  Returns True if usable."""
    where = f"{b.label}, points"
    if not isinstance(raw, list):
        sec.error("bad_points", "points must be a list of [x, y] or [x, y, R]", where, b.key)
        return False
    pts, rs, good = [], [], True
    for i, p in enumerate(raw):
        if (not isinstance(p, list) or len(p) not in (2, 3)
                or not all(_is_num(v) for v in p)):
            sec.error("bad_point", f"expected [x, y] or [x, y, R] with numbers, got {p!r}",
                      b.at(i), b.key, [i])
            good = False
            continue
        r = float(p[2]) if len(p) == 3 else 0.0
        if r < 0:
            sec.error("negative_radius", f"fillet radius R={r:g} must be >= 0", b.at(i), b.key, [i])
            good = False
        pts.append((float(p[0]), float(p[1])))
        rs.append(r)
    if not good:
        return False
    if len(pts) >= 2 and pts[-1] == pts[0]:          # optional closing point
        if rs[-1] not in (0.0, rs[0]):
            sec.error("closing_radius", f"closing point repeats point 1 but has R={rs[-1]:g} "
                      f"(point 1 has R={rs[0]:g}); put the radius on point 1",
                      b.at(len(pts) - 1), b.key, [len(pts) - 1])
            return False
        if rs[0] == 0.0:
            rs[0] = rs[-1]
        pts.pop()
        rs.pop()
    if len(pts) < 3:
        sec.error("too_few_points", f"a boundary needs at least 3 distinct points, got {len(pts)}",
                  b.label, b.key)
        return False
    b.pts = np.array(pts, dtype=float)
    b.r = np.array(rs, dtype=float)
    return True


def _parse_circle(sec, raw, b):
    if not isinstance(raw, dict):
        sec.error("bad_circle", "circle must be a table: { center = [x, y], d = ... }", b.label, b.key)
        return False
    _unknown_keys(sec, raw, ["center", "d"], f"{b.label}, circle")
    c, d = raw.get("center"), raw.get("d")
    ok = True
    if not (isinstance(c, list) and len(c) == 2 and all(_is_num(v) for v in c)):
        sec.error("bad_circle", f"center must be [x, y], got {c!r}", f"{b.label}, circle", b.key)
        ok = False
    if not (_is_num(d) and d > 0):
        sec.error("bad_circle", f"diameter d must be a number > 0, got {d!r}",
                  f"{b.label}, circle", b.key)
        ok = False
    if ok:
        b.circle = (float(c[0]), float(c[1]), float(d))
    return ok


def parse(doc, name="section", path=None):
    """TOML document (dict) -> Section with parse issues filled in (no geometry yet)."""
    sec = Section(path=path, name=name)
    _unknown_keys(sec, doc, ["meta", "analysis", "outer", "hole"], "top level")

    meta = doc.get("meta")
    if not isinstance(meta, dict):
        sec.error("missing_units", "[meta] table with units = \"mm\" (or cm, m, in, ft) is required",
                  "[meta]")
    else:
        _unknown_keys(sec, meta, ["units", "name", "description"], "[meta]")
        u = meta.get("units")
        if u is None:
            sec.error("missing_units", "units is required: one of " + ", ".join(UNITS), "[meta] units")
        elif not isinstance(u, str) or u.strip().lower() not in UNITS:
            sec.error("bad_units", f"unknown units {u!r}; use one of " + ", ".join(UNITS),
                      "[meta] units")
        else:
            sec.units = u.strip().lower()
        nm = meta.get("name")
        if nm is not None:
            if isinstance(nm, str) and nm.strip():
                sec.name = nm.strip()
            else:
                sec.error("bad_name", "name must be a non-empty string", "[meta] name")
        if isinstance(meta.get("description"), str):
            sec.description = meta["description"]

    an = doc.get("analysis", {})
    if not isinstance(an, dict):
        sec.error("bad_analysis", "[analysis] must be a table", "[analysis]")
    else:
        _unknown_keys(sec, an, list(ANALYSIS_DEFAULTS), "[analysis]")
        for k, v in an.items():
            w = f"[analysis] {k}"
            if k == "n_elements":
                lo, hi = N_ELEMENTS_RANGE
                if not (isinstance(v, int) and not isinstance(v, bool) and lo <= v <= hi):
                    sec.error("bad_analysis", f"must be an integer in {lo}..{hi}, got {v!r}", w)
                    continue
            elif k in ("extrapolate", "refine_corners"):
                if not isinstance(v, bool):
                    sec.error("bad_analysis", f"must be true or false, got {v!r}", w)
                    continue
            elif k == "arc_deg":
                if not (_is_num(v) and 0 < v <= ARC_DEG_MAX):
                    sec.error("bad_analysis", f"must be a number in (0, {ARC_DEG_MAX:g}], got {v!r}", w)
                    continue
                v = float(v)
            else:
                continue
            sec.analysis[k] = v

    outer = doc.get("outer")
    if outer is None:
        sec.error("missing_outer", "[outer] with points = [[x, y], ...] is required", "[outer]")
    elif not isinstance(outer, dict):
        sec.error("bad_outer", "write the outer boundary as a table:  [outer]  points = [...]",
                  "[outer]")
    else:
        _unknown_keys(sec, outer, ["points"], "[outer]")
        b = Boundary("outer")
        if "points" not in outer:
            sec.error("missing_outer", "[outer] needs points = [[x, y], ...]", "[outer]")
        elif _parse_points(sec, outer["points"], b):
            sec.outer = b

    holes = doc.get("hole", [])
    if isinstance(holes, dict):
        sec.error("bad_hole", "write holes as [[hole]] (double brackets, one per hole), not [hole]",
                  "[hole]")
        holes = []
    for k, h in enumerate(holes):
        b = Boundary(k)
        if not isinstance(h, dict):
            sec.error("bad_hole", "each [[hole]] must be a table", b.label, k)
            continue
        _unknown_keys(sec, h, ["points", "circle"], b.label)
        if ("points" in h) == ("circle" in h):
            sec.error("bad_hole", "give exactly one of points = [...] or circle = {...}", b.label, k)
            continue
        if "points" in h:
            if _parse_points(sec, h["points"], b):
                sec.holes.append(b)
        elif _parse_circle(sec, h["circle"], b):
            sec.holes.append(b)
    return sec


# ----------------------------------------------------------------------------
# geometry + validation
# ----------------------------------------------------------------------------
def _edge(b, i):
    n = len(b.pts)
    return f"edge {i + 1}-{(i + 1) % n + 1}"


def _nearest_point(b, seg):
    """Input point of b closest to segment `seg` of b.geom (None for a circle)."""
    if b.pts is None:
        return None
    m = 0.5 * (b.geom[seg] + b.geom[seg + 1])
    return int(np.argmin(np.hypot(*(b.pts - m).T)))


def _near(b, seg):
    i = _nearest_point(b, seg)
    return (b.label + " (circle)") if i is None else f"{b.label} near point {i + 1}"


def _check_polygon(sec, b, tol, arc_deg):
    """Point-level checks of one polygon boundary, then build b.geom.  True if valid."""
    p, r, n = b.pts, b.r, len(b.pts)
    nerr = len(sec.errors)

    # duplicate points
    d = np.hypot(p[:, None, 0] - p[None, :, 0], p[:, None, 1] - p[None, :, 1])
    for i, j in np.argwhere(np.triu(d <= tol, 1)):
        sec.error("duplicate_point", f"repeats point {i + 1} ({p[i, 0]:g}, {p[i, 1]:g})",
                  b.at(j), b.key, [i, j])
    if len(sec.errors) > nerr:
        return False

    theta = G.vertex_angles(p)
    for i in range(n):
        if theta[i] < 1e-7:
            sec.error("spike", "the boundary folds back on itself here (zero angle)",
                      b.at(i), b.key, [i])
        elif r[i] > 0 and theta[i] > math.pi - 1e-7:
            sec.error("fillet_on_straight",
                      f"R={r[i]:g} on a point where the boundary is straight (180 deg)",
                      b.at(i), b.key, [i])

    # fillet fit: tangent length R / tan(theta/2) on both edges of each corner
    tl = G.tangent_lengths(p, r)
    for i in range(n):
        j = (i + 1) % n
        L = float(np.hypot(*(p[j] - p[i])))
        need = tl[i] + tl[j]
        if need > L + tol:
            parts = [f"R={r[k]:g} at point {k + 1} needs {tl[k]:.4g}" for k in (i, j) if r[k] > 0]
            sec.error("fillet_too_large",
                      f"{' and '.join(parts)} along this edge, but it is only {L:.4g} long "
                      f"(tangent length = R / tan(angle/2))",
                      f"{b.label}, {_edge(b, i)}", b.key, [k for k in (i, j) if r[k] > 0])

    # self-intersection of the input polygon (exact edge numbers)
    raw = G.close(p)
    for i, j in G.crossings(raw, tol=tol):
        sec.error("self_intersection", f"{_edge(b, i)} crosses or touches {_edge(b, j)}",
                  b.label, b.key, [i, (i + 1) % n, j, (j + 1) % n])
    if len(sec.errors) > nerr:
        return False

    b.geom = G.fillet_polygon(p, r, arc_deg)

    # after fillets (arcs bulging into a neighbouring edge)
    for i, j in G.crossings(b.geom, tol=tol):
        a, c = _nearest_point(b, i), _nearest_point(b, j)
        sec.error("self_intersection", f"after fillets the boundary near point {a + 1} "
                  f"crosses or touches itself near point {c + 1}", b.label, b.key, [a, c])
    if len(sec.errors) > nerr:
        b.geom = None
        return False
    if abs(G.signed_area(b.geom)) <= tol * np.ptp(b.geom, axis=0).max():
        sec.error("zero_area", "the boundary encloses no area", b.label, b.key)
        b.geom = None
        return False
    return True


def _size(sec):
    pts = []
    for b in sec.boundaries():
        if b.pts is not None:
            pts.append(b.pts)
        elif b.circle is not None:
            cx, cy, d = b.circle
            pts.append(np.array([[cx - d / 2, cy - d / 2], [cx + d / 2, cy + d / 2]]))
    if not pts:
        return 1.0
    p = np.vstack(pts)
    return float(np.hypot(*np.ptp(p, axis=0))) or 1.0


def validate(sec):
    """Geometric checks; fills b.geom of every valid boundary and sec.info.  Returns sec."""
    span = _size(sec)
    tol = REL_TOL * span
    sec.info["size"] = span
    arc = sec.analysis["arc_deg"]
    for b in sec.boundaries():
        if b.circle is not None:
            b.geom = G.circle_points(*b.circle, arc)
        else:
            _check_polygon(sec, b, tol, arc)

    o = sec.outer
    good = [h for h in sec.holes if h.geom is not None]
    if o is not None and o.geom is not None:
        for h in good:
            c = G.crossings(h.geom, o.geom, tol=tol, limit=1)
            if c:
                i, j = c[0]
                sec.error("hole_crosses_outer",
                          f"touches or crosses the outer boundary ({_near(h, i)}, {_near(o, j)})",
                          h.label, h.key, [p for p in (_nearest_point(h, i),) if p is not None])
            elif not G.point_in_polygon(h.geom[0], o.geom):
                sec.error("hole_outside", "lies outside the outer boundary", h.label, h.key,
                          range(len(h.pts)) if h.pts is not None else ())
    lo = np.array([h.geom.min(axis=0) for h in good]).reshape(-1, 2)
    hi = np.array([h.geom.max(axis=0) for h in good]).reshape(-1, 2)
    for a_, ha in enumerate(good):
        # holes whose bounding boxes are apart cannot touch or contain each other
        meet = ((lo <= hi[a_] + tol) & (hi >= lo[a_] - tol)).all(axis=1)
        for b_ in np.flatnonzero(meet[a_ + 1:]) + a_ + 1:
            hb = good[b_]
            c = G.crossings(ha.geom, hb.geom, tol=tol, limit=1)
            if c:
                i, j = c[0]
                sec.error("holes_overlap", f"touches or crosses {hb.label} "
                          f"({_near(ha, i)}, {_near(hb, j)})", ha.label, ha.key)
            elif G.point_in_polygon(ha.geom[0], hb.geom):
                sec.error("holes_overlap", f"lies inside {hb.label}", ha.label, ha.key)
            elif G.point_in_polygon(hb.geom[0], ha.geom):
                sec.error("holes_overlap", f"lies inside {ha.label}", hb.label, hb.key)

    if sec.units in UNITS:
        size_m = span * UNITS[sec.units]
        if size_m > 20 or size_m < 1e-3:
            sec.warn("units_suspicious", f"the section is {span:.4g} {sec.units} across "
                     f"({size_m:.4g} m); check units", "[meta] units")

    if sec.ok:
        geoms = [b.geom for b in sec.boundaries()]
        props = _geom_props(geoms, span)
        perim = sum(float(np.hypot(*np.diff(g, axis=0).T).sum()) for g in geoms)
        n_el = sec.analysis["n_elements"]
        h = perim / n_el
        # facing walls are antiparallel only with outer CCW and holes CW
        oriented = [g if (G.signed_area(g) > 0) == (k == 0) else g[::-1]
                    for k, g in enumerate(geoms)]
        t, where_a, _ = G.min_feature_size(oriented)
        sec.info.update(props)
        sec.info.update(perimeter=perim, element_length=h,
                        min_feature=t, n_boundary_points=sum(len(g) - 1 for g in geoms))
        if math.isfinite(t) and h > 0.5 * t:
            need = math.ceil(2 * perim / t)
            b = sec.boundaries()[where_a[0]]
            more = (f"; set [analysis] n_elements >= {need}" if need <= N_ELEMENTS_RANGE[1]
                    else f"; would need {need} elements (max {N_ELEMENTS_RANGE[1]})")
            sec.warn("thin_wall", f"thinnest wall or narrowest gap is {t:.4g} {sec.units or ''} "
                     f"({_near(b, where_a[1])}) but elements are {h:.4g} long{more}",
                     b.label, b.key)
    return sec


def _zero(v, size):
    """Round-off noise (relative to the section size) -> exactly 0."""
    return 0.0 if abs(v) <= 1e-12 * size else v


def _geom_props(geoms, size):
    """Area, centroid, centroidal Ixx / Iyy and extreme-fibre distances (no BEM)."""
    po = G.polygon_properties(geoms[0])
    ph = [G.polygon_properties(g) for g in geoms[1:]]
    A = po.area - sum(p.area for p in ph)
    xc = (po.area * po.cx - sum(p.area * p.cx for p in ph)) / A
    yc = (po.area * po.cy - sum(p.area * p.cy for p in ph)) / A
    o = geoms[0]
    return {"area": A,
            "ixx": po.ixx - sum(p.ixx for p in ph) - A * yc ** 2,
            "iyy": po.iyy - sum(p.iyy for p in ph) - A * xc ** 2,
            "xc": _zero(xc, size), "yc": _zero(yc, size),
            "cx_pos": float(o[:, 0].max() - xc), "cx_neg": float(xc - o[:, 0].min()),
            "cy_pos": float(o[:, 1].max() - yc), "cy_neg": float(yc - o[:, 1].min())}


# ----------------------------------------------------------------------------
# public API
# ----------------------------------------------------------------------------
def loads(text, name="section", path=None):
    """Parse and validate TOML text.  Never raises for bad input: see Section.issues."""
    try:
        doc = tomllib.loads(text)
    except tomllib.TOMLDecodeError as e:
        sec = Section(path=path, name=name)
        sec.error("toml_syntax", str(e), "file")
        return sec
    sec = parse(doc, name, path)
    if sec.outer is not None:
        validate(sec)
    return sec


def load(path):
    """Read, parse and validate a TOML file -> Section."""
    path = Path(path)
    try:
        text = path.read_bytes().decode("utf-8")
    except (OSError, UnicodeDecodeError) as e:
        sec = Section(path=path, name=path.stem)
        sec.error("file", str(e), str(path))
        return sec
    return loads(text, name=path.stem, path=path)


def run(sec):
    """Compute section properties.  Raises InputError if the section has errors.
    Returns a plain dict (JSON-ready); see result keys in the module docstring."""
    if not sec.ok:
        raise InputError(sec)
    a = sec.analysis
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = calculate(sec.outer.geom, [h.geom for h in sec.holes],
                        n_elements=a["n_elements"], extrapolate=a["extrapolate"],
                        refine_corners=a["refine_corners"])
    msgs = [str(i) for i in sec.warnings] + [f"WARNING [solver] {w.message}" for w in caught]
    f = sig
    size = sec.info["size"]
    return {
        "file": str(sec.path) if sec.path else None,
        "name": sec.name, "units": sec.units,
        "area": f(res.area), "ixx": f(res.ixx), "iyy": f(res.iyy), "j": f(res.j),
        "cx_pos": f(res.cx_pos), "cx_neg": f(res.cx_neg),
        "cy_pos": f(res.cy_pos), "cy_neg": f(res.cy_neg),
        "xc": f(_zero(res.xc, size)), "yc": f(_zero(res.yc, size)),
        "n_elements": int(res.n_elements),
        "j_order": None if res.j_order is None else f(res.j_order),
        "j_correction": None if res.j_correction is None else f(res.j_correction),
        "analysis": dict(a),
        "warnings": msgs,
    }


JSON_DIGITS = 8     # significant digits kept in run() results / JSON output


def sig(v, n=JSON_DIGITS):
    """Round to n significant digits (a float: 420685.12 -> 420685.12, 2.3705012e8)."""
    v = float(v)
    return 0.0 if v == 0 else float(f"{v:.{n - 1}e}")


