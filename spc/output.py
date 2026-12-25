"""Reports: check summary, result block, summary table, number format, CSV for spreadsheets."""
from __future__ import annotations

import csv
import math

import numpy as np


def report(sec):
    """Human-readable check summary."""
    u = sec.units or "?"
    lines = [f"{sec.path or sec.name}: section \"{sec.name}\", units {u}"]
    if sec.outer is not None and sec.outer.pts is not None:
        nf = int(np.count_nonzero(sec.outer.r))
        lines.append(f"  outer: {len(sec.outer.pts)} points ({nf} with fillet)")
    if sec.holes:
        nc = sum(1 for h in sec.holes if h.circle is not None)
        lines.append(f"  holes: {len(sec.holes)} ({len(sec.holes) - nc} polygon, {nc} circle)")
    i = sec.info
    if "area" in i:
        lines.append(f"  A {fmt(i['area'])} {u}^2, Ixx {fmt(i['ixx'])} {u}^4, "
                     f"Iyy {fmt(i['iyy'])} {u}^4, centroid ({fmt(i['xc'])}, {fmt(i['yc'])})")
        lines.append(f"  {i['n_boundary_points']} boundary points after fillets; "
                     f"thinnest wall/gap {fmt(i['min_feature'])} {u}; "
                     f"element length ~{fmt(i['element_length'])} {u} "
                     f"(target n_elements {sec.analysis['n_elements']}; corner grading adds more)")
    ne, nw = len(sec.errors), len(sec.warnings)
    lines.append("  OK" if ne == 0 and nw == 0 else f"  {ne} error(s), {nw} warning(s)")
    lines += [f"  {x}" for x in sec.issues]
    return "\n".join(lines)


DIGITS = 4          # significant digits in human-readable output (JSON and CSV keep more)

# (label, result key, unit power)
PROPS = [("A", "area", 2), ("Ixx", "ixx", 4), ("Iyy", "iyy", 4), ("J", "j", 4),
         ("Cx(+)", "cx_pos", 1), ("Cx(-)", "cx_neg", 1), ("Cy(+)", "cy_pos", 1),
         ("Cy(-)", "cy_neg", 1)]


def fmt(v):
    """DIGITS significant digits: plain below 1e6 (8412, 48730, 28.22, 100),
    exponent with a fixed mantissa above (2.370e+08)."""
    if v == 0:
        return "0"
    a = abs(float(f"{v:.{DIGITS - 1}e}"))          # value after rounding
    if not (1e-3 <= a < 1e6):
        return f"{v:.{DIGITS - 1}e}"
    d = DIGITS - 1 - math.floor(math.log10(a))
    v = round(v, d)
    s = f"{v:.{max(d, 0)}f}"
    return s.rstrip("0").rstrip(".") if "." in s else s


def _unit(u, p):
    return u if p == 1 else f"{u}^{p}"


def format_result(r):
    u = r["units"]
    out = [f"{r['name']}  [{u}]"]
    out += [f"  {lab:<6}= {fmt(r[key]):<10} {_unit(u, p)}" for lab, key, p in PROPS]
    out += [f"  {w}" for w in r["warnings"]]
    return "\n".join(out)


def summary_table(results):
    w = 10
    head = f"{'name':<20} {'units':<5}" + "".join(f" {lab:>{w}}" for lab, _, _ in PROPS)
    lines = [head, "-" * len(head)]
    for r in results:
        lines.append(f"{r['name'][:20]:<20} {r['units']:<5}"
                     + "".join(f" {fmt(r[key]):>{w}}" for _, key, _ in PROPS))
    return "\n".join(lines)


def write_csv(path, results):
    """One row per section, for a spreadsheet (the byte order mark makes Excel read UTF-8)."""
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["name", "units"] + [lab for lab, _, _ in PROPS])
        for r in results:
            w.writerow([r["name"], r["units"]] + [repr(r[key]).removesuffix(".0") for _, key, _ in PROPS])
