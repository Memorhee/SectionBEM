"""spc (BEM) vs sectionproperties (FEM): values and run time on identical boundaries.

    pip install sectionproperties
    python -m verification.compare

Both solvers get the same polygon (fillets already divided into points), so the
differences come from the solvers only.  sectionproperties runs
calculate_frame_properties(), its fastest way to J.  Times are the median of three
calls (one call if it takes over 10 s) after a warm-up, without start-up and imports.
"""
import statistics
import time
import warnings
from pathlib import Path

from sectionproperties.analysis import Section
from sectionproperties.pre.geometry import Geometry
from shapely.geometry import Polygon

from spc import calculate, load

ROOT = Path(__file__).resolve().parent.parent
KEYS = ("A", "Ixx", "Iyy", "J", "xc", "yc")


def spc_bem(sec, n):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = calculate(sec.outer.geom, [h.geom for h in sec.holes], n_elements=n)
    return r.n_elements, (r.area, r.ixx, r.iyy, r.j, r.xc, r.yc)


def fem(sec, n_tri):
    poly = Polygon(sec.outer.geom[:-1], [h.geom[:-1] for h in sec.holes])
    geom = Geometry(poly)
    geom.create_mesh(mesh_sizes=[poly.area / n_tri])
    s = Section(geom)
    a, ixx, iyy, _, j, _ = s.calculate_frame_properties()
    return len(geom.mesh["triangles"]), (a, ixx, iyy, j, *s.get_c())


def timed(f, *args):
    times = []
    while len(times) < 3:
        t = time.perf_counter()
        n, v = f(*args)
        times.append(time.perf_counter() - t)
        if times[0] > 10:
            break
    return n, v, statistics.median(times)


def main():
    secs = [load(ROOT / "examples" / f"{n}.toml") for n in ("foundation",)]
    spc_bem(secs[0], 400)                                # warm-up (numba, scipy)
    fem(secs[0], 200)
    for sec in secs:
        print(f"\n{sec.name} [{sec.units}]\n{'solver':<8}{'elements':>9}{'time s':>8}"
              + "".join(f"{k:>14}" for k in KEYS), flush=True)
        for label, f, sizes in (("spc", spc_bem, (1000, 2000, 4000, 8000)),
                                ("FEM", fem, (1000, 4000, 16000))):
            for size in sizes:
                n, v, t = timed(f, sec, size)
                print(f"{label:<8}{n:>9}{t:>8.2f}" + "".join(f"{x:>14.8g}" for x in v), flush=True)


if __name__ == "__main__":
    main()
