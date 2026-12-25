"""PNG picture of a section: shape on the left half, properties on the right (Pillow).

Draws the boundaries after fillets (material shaded, holes white), numbered input points
(hole points as h<k>:<i>, fillet radius shown as R..), the centroid, axis ticks in input
units, and every error / warning; points named in an error are circled in red.
"""
from __future__ import annotations

import math

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from . import geometry as G
from .output import PROPS, fmt

SS = 2                                   # supersampling factor
C_FILL, C_LINE, C_HOLE = (214, 230, 245), (31, 78, 121), (255, 255, 255)
C_RAW, C_TEXT, C_GRID = (150, 150, 150), (20, 20, 20), (225, 225, 225)
C_ERR, C_WARN, C_OK, C_CEN = (200, 30, 30), (200, 120, 0), (20, 140, 60), (200, 30, 30)


def _font(size):
    """A TrueType font with Hangul if available (names may contain Korean)."""
    for name in ("malgun.ttf", "arial.ttf", "DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            pass
    return ImageFont.load_default(size=size)


def _nice_ticks(lo, hi, n=7):
    span = hi - lo
    if span <= 0:
        return [lo]
    raw = span / n
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    t0 = math.ceil(lo / step) * step
    return [t0 + k * step for k in range(int((hi - t0) / step + 1e-9) + 1)]


def _fmt(v):
    return f"{v:.6g}" if abs(v) >= 1e-9 else "0"


def _shape(b, arc_deg):
    """Closed polygon to draw for boundary b (fillets if available)."""
    if b.geom is not None:
        return b.geom
    if b.circle is not None:
        cx, cy, d = b.circle
        a = np.linspace(0, 2 * math.pi, 181)
        return np.column_stack([cx + d / 2 * np.cos(a), cy + d / 2 * np.sin(a)])
    return G.close(b.pts)


def render(sec, out, width=1400, result=None):
    """Write a PNG preview of `sec` to `out`.  Returns the path.

    result : dict from spc.run() - then the panel shows J as well; without it the
             panel shows the geometric properties from validation and J as "(run)".
    """
    bnds = sec.boundaries()
    shapes = [_shape(b, sec.analysis["arc_deg"]) for b in bnds]
    allp = np.vstack(shapes)
    xmin, ymin = allp.min(axis=0)
    xmax, ymax = allp.max(axis=0)
    pad = 0.06 * max(xmax - xmin, ymax - ymin, 1e-12)
    xmin, xmax, ymin, ymax = xmin - pad, xmax + pad, ymin - pad, ymax + pad

    # one row, two columns: shape on the left half, values on the right half
    W = width * SS
    half = W // 2
    left, top, bottom = 80 * SS, 80 * SS, 50 * SS
    plot_w = half - left - 20 * SS
    s = plot_w / (xmax - xmin)
    plot_h = (ymax - ymin) * s
    if plot_h > 1.5 * half:                    # very tall section: shrink
        s = 1.5 * half / (ymax - ymin)
        plot_h = 1.5 * half
        plot_w = (xmax - xmin) * s
    pw = W - half - 60 * SS                    # panel width
    fs = max(14 * SS, int(pw / 19))            # panel font size
    row = int(fs * 1.65)
    panel_h = int(fs * 1.6) + 8 * row + int(fs * 2.6)
    issues = sec.issues
    n_foot = min(len(issues), 12) + (1 if len(issues) > 12 else 0)
    foot = (n_foot * 20 + 20) * SS if issues else 10 * SS
    # centre the shape and the panel on each other vertically
    content = max(plot_h, panel_h)
    plot_top = top + (content - plot_h) / 2
    panel_top = top + (content - panel_h) / 2
    H = int(top + content + bottom + foot)

    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)
    f_small, f_mid, f_big = _font(12 * SS), _font(14 * SS), _font(20 * SS)
    f_val, f_note = _font(fs), _font(int(fs * 0.7))

    def X(x):
        return left + (x - xmin) * s

    def Y(y):
        return plot_top + (ymax - y) * s

    def poly(p):
        return [(X(x), Y(y)) for x, y in p]

    # frame with tick marks (no grid)
    x0, y0, x1, y1 = left, plot_top, left + plot_w, plot_top + plot_h
    tk = 5 * SS
    for t in _nice_ticks(xmin, xmax):
        d.line([(X(t), y1), (X(t), y1 - tk)], fill=C_RAW, width=SS)
        d.text((X(t), y1 + 6 * SS), _fmt(t), fill=C_TEXT, font=f_small, anchor="mt")
    for t in _nice_ticks(ymin, ymax):
        d.line([(x0, Y(t)), (x0 + tk, Y(t))], fill=C_RAW, width=SS)
        d.text((x0 - 6 * SS, Y(t)), _fmt(t), fill=C_TEXT, font=f_small, anchor="rm")
    d.rectangle([x0, y0, x1, y1], outline=C_RAW, width=SS)
    d.text((x1, y1 + 26 * SS), f"x [{sec.units or '?'}]", fill=C_TEXT, font=f_small, anchor="rt")
    d.text((x0 - 6 * SS, y0 - 8 * SS), f"y [{sec.units or '?'}]", fill=C_TEXT, font=f_small,
           anchor="rb")

    # material, holes
    d.polygon(poly(shapes[0]), fill=C_FILL)
    for p in shapes[1:]:
        d.polygon(poly(p), fill=C_HOLE)
    for b, p in zip(bnds, shapes):
        if b.pts is not None and np.any(b.r > 0):       # input polygon behind fillets
            d.line(poly(G.close(b.pts)), fill=C_RAW, width=SS)
        d.line(poly(p), fill=C_LINE, width=2 * SS, joint="curve")

    # points named in issues
    bad = {}
    for i in issues:
        if i.boundary is not None:
            bad.setdefault(i.boundary, set()).update(i.points)

    # numbered input points
    span = float(np.hypot(*np.ptp(allp, axis=0))) or 1.0

    def in_material(q):
        return (G.point_in_polygon(q, shapes[0])
                and not any(G.point_in_polygon(q, p) for p in shapes[1:]))

    labels = []
    for b in bnds:
        if b.pts is None:
            cx, cy, dd = b.circle
            d.text((X(cx), Y(cy)), f"h{b.key + 1}", fill=C_LINE, font=f_mid, anchor="mm")
            continue
        n = len(b.pts)
        # points of an arc given as many points: no dot, no number
        e = np.roll(b.pts, -1, axis=0) - b.pts
        a = np.roll(e, 1, axis=0)
        turn = np.abs(np.arctan2(a[:, 0] * e[:, 1] - a[:, 1] * e[:, 0], (a * e).sum(axis=1)))
        smooth = (turn < math.radians(12)) & (b.r == 0) if n > 12 else np.zeros(n, bool)
        shown = np.flatnonzero(~smooth)
        numbered = set(shown[::max(1, math.ceil(len(shown) / 40))].tolist())
        if b.key != "outer" and not len(shown):
            cx, cy = (b.pts.min(axis=0) + b.pts.max(axis=0)) / 2
            d.text((X(cx), Y(cy)), f"h{b.key + 1}", fill=C_LINE, font=f_mid, anchor="mm")
        prefix = "" if b.key == "outer" else f"h{b.key + 1}:"
        for k, (px, py) in enumerate(b.pts):
            if smooth[k] and k not in bad.get(b.key, ()):
                continue
            u = b.pts[k - 1] - b.pts[k]
            v = b.pts[(k + 1) % n] - b.pts[k]
            bis = u / (np.hypot(*u) or 1) + v / (np.hypot(*v) or 1)
            if np.hypot(*bis) < 1e-6:
                bis = np.array([-v[1], v[0]])
            bis = bis / np.hypot(*bis)
            # point the label into the air: away from the corner at a convex corner,
            # into the open wedge at a re-entrant one
            probe = b.pts[k] - bis * 1e-4 * span
            if in_material(probe):
                bis = -bis
            ox, oy = X(px), Y(py)
            rr = 3 * SS
            if b.r[k] > 0:
                d.ellipse([ox - rr, oy - rr, ox + rr, oy + rr], outline=C_LINE, width=SS)
            else:
                d.ellipse([ox - rr, oy - rr, ox + rr, oy + rr], fill=C_LINE)
            if k in bad.get(b.key, ()):
                R = 9 * SS
                d.ellipse([ox - R, oy - R, ox + R, oy + R], outline=C_ERR, width=2 * SS)
            if k in numbered or k in bad.get(b.key, ()):
                lab = f"{prefix}{k + 1}" + (f" R{b.r[k]:g}" if b.r[k] > 0 else "")
                labels.append((ox, oy, -bis[0], bis[1], lab))

    # labels: the label's near edge sits next to its point, on the side away from the
    # corner; if that spot is taken, try other directions / distances (leader line)
    placed = []

    def anchor(ang):
        c, sn = math.cos(ang), math.sin(ang)
        return ("l" if c > 0.38 else "r" if c < -0.38 else "m") +                ("t" if sn > 0.38 else "b" if sn < -0.38 else "m")

    for ox, oy, dx, dy, lab in labels:
        base = math.atan2(dy, dx)
        tries = [(dist, base + da) for dist in (7, 20, 34)
                 for da in (0, 0.8, -0.8, 1.6, -1.6, 2.4, -2.4, math.pi)]
        for dist, ang in tries:
            lx, ly = ox + math.cos(ang) * dist * SS, oy + math.sin(ang) * dist * SS
            bb = d.textbbox((lx, ly), lab, font=f_small, anchor=anchor(ang))
            if not any(bb[0] < q[2] and q[0] < bb[2] and bb[1] < q[3] and q[1] < bb[3]
                       for q in placed):
                break
        placed.append(bb)
        if dist > 7:                              # moved away: leader line to its point
            ex = min(max(ox, bb[0]), bb[2])
            ey = min(max(oy, bb[1]), bb[3])
            d.line([(ox, oy), (ex, ey)], fill=C_LINE, width=SS)
        d.text((lx, ly), lab, fill=C_TEXT, font=f_small, anchor=anchor(ang),
               stroke_width=2 * SS, stroke_fill="white")

    # centroid
    if "xc" in sec.info:
        cx, cy = X(sec.info["xc"]), Y(sec.info["yc"])
        d.line([(cx, y0), (cx, y1)], fill=C_CEN, width=SS)
        d.line([(x0, cy), (x1, cy)], fill=C_CEN, width=SS)
        R = 6 * SS
        d.ellipse([cx - R, cy - R, cx + R, cy + R], outline=C_CEN, width=2 * SS)
        d.text((cx + 10 * SS, cy - 10 * SS),
               "C",
               fill=C_CEN, font=f_mid, anchor="ls", stroke_width=2 * SS, stroke_fill="white")

    # header
    head = f"{sec.name}    units: {sec.units or '?'}"
    d.text((left, 14 * SS), head, fill=C_TEXT, font=f_big)

    # properties panel (right half)
    vals = result if result is not None else sec.info
    px, py = half + 30 * SS, panel_top
    d.text((px, py), "Section properties", fill=C_TEXT, font=f_val)
    d.line([(px, py + int(fs * 1.3)), (px + pw, py + int(fs * 1.3))], fill=C_RAW, width=SS)
    py += int(fs * 1.6)
    u = sec.units or "?"
    sup = {1: "", 2: "²", 4: "⁴"}
    c_eq, c_val, c_unit = px + 0.22 * pw, px + 0.74 * pw, px + 0.77 * pw
    for lab, key, p in PROPS:
        if key in vals:
            txt, col = fmt(vals[key]), C_TEXT
        else:
            txt, col = ("(run)" if sec.ok else "-"), C_RAW
        d.text((px, py), lab, fill=C_TEXT, font=f_val)
        d.text((c_eq, py), "=", fill=C_TEXT, font=f_val)
        d.text((c_val, py), txt, fill=col, font=f_val, anchor="ra")
        d.text((c_unit, py), u + sup[p], fill=C_TEXT, font=f_val)
        py += row
    py += int(fs * 0.5)
    if "xc" in vals:
        d.text((px, py), f"centroid C ({fmt(vals['xc'])}, {fmt(vals['yc'])})",
               fill=C_CEN, font=f_note)
        py += int(fs * 1.0)
    if "min_feature" in sec.info:
        d.text((px, py), f"thinnest wall/gap {fmt(sec.info['min_feature'])} {u}",
               fill=C_TEXT, font=f_note)
    ne, nw = len(sec.errors), len(sec.warnings)
    status, col = (("CHECK OK", C_OK) if not ne and not nw else
                   (f"{ne} error(s), {nw} warning(s)", C_ERR if ne else C_WARN))
    d.text((left, 42 * SS), status, fill=col, font=f_mid)

    # issue list
    yy = top + content + bottom
    for i in issues[:12]:
        d.text((left - 60 * SS, yy), str(i)[:150], fill=C_ERR if i.level == "error" else C_WARN,
               font=f_small)
        yy += 20 * SS
    if len(issues) > 12:
        d.text((left - 60 * SS, yy), f"... {len(issues) - 12} more", fill=C_TEXT, font=f_small)

    img = img.resize((W // SS, H // SS), Image.LANCZOS)
    img.save(out)
    return out
