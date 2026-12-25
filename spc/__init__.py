"""Section properties and torsion constant J of arbitrary cross-sections.

    from spc import load, run
    sec = load("examples/plate_with_holes.toml")     # parse + validate
    if sec.ok:
        result = run(sec)                          # dict: area, ixx, iyy, j, cx_pos, ...

    from spc import calculate, fillet_polygon
    outer = fillet_polygon([[0, 0], [100, 0, 10], [100, 50], [0, 50]])
    r = calculate(outer, holes=[...])              # SectionResult

Command line: ``python -m spc check | preview | run FILE.toml ...``
              ``python -m spc import FILE.dxf`` (needs ezdxf)

The commands write to run/<file>/ in the current folder.
"""
from .bem import SectionResult, calculate
from .geometry import circle_points, fillet_polygon, polygon_properties
from .loader import InputError, Section, load, loads, run

__all__ = ["SectionResult", "calculate", "circle_points", "fillet_polygon",
           "polygon_properties", "InputError", "Section", "load", "loads", "run"]
