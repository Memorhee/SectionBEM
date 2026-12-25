"""Command line:  python -m spc run  FILE.toml | FILE.dxf ...
               python -m spc check | preview  FILE.toml ...
               python -m spc import  FILE.dxf        (DXF to TOML only)

Everything written goes to one folder per section below ./run (see --run-dir):

    run/<file>/<file>.toml            the input that was computed
    run/<file>/<file>.png .csv .json  results
    run/<file>/<file>_preview.png     picture from "preview"
    run/results.csv                   all sections of the last run with several

The same input reuses its folder; a changed input of the same name gets <file>-2, ...
"""
from __future__ import annotations

import argparse
import glob
import itertools
import json
import shutil
import sys
from pathlib import Path

from .loader import JSON_DIGITS, load, run
from .output import format_result, report, summary_table, write_csv


def result_dir(toml, root) -> Path:
    """Folder for the output of an input file; an input inside root keeps its own folder."""
    toml, root = Path(toml), Path(root)
    if toml.resolve().parent.parent == root.resolve():
        return toml.parent
    return _free_dir(toml.stem, toml.read_text(encoding="utf-8", errors="replace"), root)


def _free_dir(stem, text, root) -> Path:
    """root/<stem>, or <stem>-2, ... if that folder holds a different input."""
    for k in itertools.count(1):
        folder = Path(root) / (stem if k == 1 else f"{stem}-{k}")
        kept = folder / f"{stem}.toml"
        if not kept.exists() or kept.read_text(encoding="utf-8", errors="replace") == text:
            return folder


def main(argv=None):
    try:
        sys.stdout.reconfigure(errors="replace")
    except AttributeError:
        pass
    ap = argparse.ArgumentParser(prog="python -m spc",
                                 description="Torsion constant J of arbitrary sections (TOML or DXF input).")
    where = argparse.ArgumentParser(add_help=False)
    where.add_argument("--run-dir", default="run", metavar="DIR",
                       help="write to DIR/<file>/ (default run)")
    reading = argparse.ArgumentParser(add_help=False)
    dxf = reading.add_argument_group("options for DXF drawings")
    dxf.add_argument("--units", help="unit label when the drawing has none (mm, cm, m, in, ft)")
    dxf.add_argument("--layer", action="append",
                     help="use only this layer (repeat for more; default: all visible layers)")
    dxf.add_argument("--gap-tol", type=float,
                     help="join endpoints closer than this (default: facing open ends within 0.05%% of the outline size)")
    dxf.add_argument("--arc-deg", type=float,
                     help="angle step for arcs that are not fillets (default 2)")
    dxf.add_argument("--origin", choices=("auto", "keep", "center"),
                     help="keep drawing coordinates, or move the bounding-box centre to (0, 0) "
                          "(auto: only if the section is very far away)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("check", help="validate input files")
    p.add_argument("files", nargs="+")
    p = sub.add_parser("preview", parents=[where], help="validate and draw a PNG of each file")
    p.add_argument("files", nargs="+")
    p.add_argument("-o", "--output", help="PNG path (only with a single file; default run/<file>/<file>_preview.png)")
    p.add_argument("--size", type=int, default=1400, help="image width in pixels (default 1400)")
    p = sub.add_parser("run", parents=[where, reading],
                       help="validate and compute section properties of TOML or DXF files, write run/<file>/")
    p.add_argument("files", nargs="+")
    p.add_argument("--json", action="store_true",
                   help="print the results to stdout as a JSON list instead of the table")
    p.add_argument("--out", help="also write all results as one JSON list to this file")
    p.add_argument("--no-image", action="store_true",
                   help="do not write the PNG with the shape and the results")
    p.add_argument("--no-json-file", action="store_true",
                   help=f"do not write the JSON file ({JSON_DIGITS} significant digits)")
    p.add_argument("--size", type=int, default=1400, help="image width in pixels (default 1400)")
    p = sub.add_parser("import", parents=[where, reading],
                       help="read a DXF drawing, write run/<file>/<file>.toml (<file>-1, -2, ... for "
                            "several sections) and check it")
    p.add_argument("file")
    p.add_argument("-o", "--output", help="TOML path (default run/<file>/<file>.toml)")
    p.add_argument("--name", help="section name (default: file name)")
    p.add_argument("--force", action="store_true", help="overwrite an existing TOML file")
    args = ap.parse_args(argv)

    if args.cmd == "import":
        return _import(args, ap)

    args.files = [f for pat in args.files for f in
                  (sorted(glob.glob(pat)) if glob.has_magic(pat) else [pat]) or [pat]]
    drawings = [f for f in args.files if _is_dxf(f)]
    if args.cmd != "run" and drawings:
        ap.error(f"{args.cmd} takes TOML files; use run or import for {drawings[0]}")
    status = 0
    if args.cmd == "check":
        for f in args.files:
            sec = load(f)
            print(report(sec))
            status |= not sec.ok
        return int(status)

    if args.cmd == "preview":
        if args.output and len(args.files) > 1:
            ap.error("-o/--output works with a single file only")
        from .preview import render
        for f in args.files:
            sec = load(f)
            print(report(sec))
            if sec.outer is None or sec.outer.pts is None:
                print("  no outer boundary to draw")
                status = 1
                continue
            out = (Path(args.output) if args.output else
                   result_dir(f, args.run_dir) / f"{Path(f).stem}_preview.png")
            try:
                out.parent.mkdir(parents=True, exist_ok=True)
                render(sec, out, width=args.size)
                print(f"  preview written: {out}")
            except OSError as e:
                print(f"  could not write {out}: {e}")
                status = 1
            status |= not sec.ok
        return int(status)

    if not drawings and any(v is not None for v in
                            (args.units, args.layer, args.gap_tol, args.arc_deg, args.origin)):
        ap.error("--units, --layer, --gap-tol, --arc-deg and --origin are for DXF files only")
    files = []
    for f in args.files:
        if not _is_dxf(f):
            files.append(f)
            continue
        log = sys.stderr if args.json else sys.stdout
        parts = _read_drawing(f, args, ap, Path(f).stem, log, sys.stderr)
        if parts is None:
            status = 1
            continue
        for sh, tail, text in parts:              # same drawing: same folder, changed: <file>-2
            stem = Path(f).stem + tail
            out = _free_dir(stem, text, args.run_dir) / f"{stem}.toml"
            _write(sh, text, out, log)
            files.append(out)

    results = []
    for f in files:
        sec = load(f)
        if not sec.ok:
            print(report(sec), file=sys.stderr)
            status = 1
            continue
        r = run(sec)
        folder, stem = result_dir(f, args.run_dir), Path(f).stem
        folder.mkdir(parents=True, exist_ok=True)
        kept = folder / Path(f).name
        if kept.resolve() != Path(f).resolve():
            shutil.copyfile(f, kept)
        if not args.no_image:
            from .preview import render
            png = folder / f"{stem}.png"
            try:
                r["image"] = str(render(sec, png, width=args.size, result=r))
            except OSError as e:          # e.g. the PNG is open/locked in a viewer
                print(f"WARNING: could not write {png}: {e}", file=sys.stderr)
        if _csv(folder / f"{stem}.csv", [r]):
            r["csv"] = str(folder / f"{stem}.csv")
        if not args.no_json_file:
            jf = folder / f"{stem}.json"
            try:
                jf.write_text(json.dumps(r, indent=2, ensure_ascii=False), encoding="utf-8")
                r["json"] = str(jf)
            except OSError as e:
                print(f"WARNING: could not write {jf}: {e}", file=sys.stderr)
        results.append(r)
        if not args.json:
            print(format_result(r))
            for k, what in (("image", "image"), ("csv", "CSV"), ("json", "JSON")):
                if k in r:
                    print(f"  {what} written: {r[k]}")
            print()
    table = Path(args.run_dir) / "results.csv"
    several = len(results) > 1 and _csv(table, results)
    if args.json:
        print(json.dumps(results, indent=2))
    elif len(results) > 1:
        print(summary_table(results))
        if several:
            print(f"all sections in one CSV: {table}")
    if args.out:
        Path(args.out).write_text(json.dumps(results, indent=2), encoding="utf-8")
        if not args.json:
            print(f"JSON written: {args.out}")
    return int(status)


def _csv(path, results):
    try:
        write_csv(path, results)
        return True
    except OSError as e:                          # Excel locks an open file
        print(f"WARNING: could not write {path} (open in Excel?): {e}", file=sys.stderr)
        return False


def _is_dxf(f):
    return Path(f).suffix.lower() == ".dxf"


def _read_drawing(file, args, ap, name, log, err):
    """[(shape, name tail, TOML text)] of the sections in a drawing, or None after printing errors."""
    from .dxf import DxfError, read_dxf_all, to_toml
    from .loader import UNITS

    if args.units and args.units not in UNITS:
        ap.error(f"--units must be one of {', '.join(UNITS)}")
    try:
        shapes = read_dxf_all(file, layers=args.layer, gap_tol=args.gap_tol,
                              arc_deg=2.0 if args.arc_deg is None else args.arc_deg,
                              origin=args.origin or "auto")
    except DxfError as e:
        print(f"{file}: cannot build closed sections", file=err)
        for msg in e.problems[:20]:
            print(f"  ERROR {msg}", file=err)
        if len(e.problems) > 20:
            print(f"  ... and {len(e.problems) - 20} more", file=err)
        return None
    tails = [f"-{k}" if len(shapes) > 1 else "" for k in range(1, len(shapes) + 1)]
    try:                                          # sheet-1, sheet-2, ... if several
        parts = [(sh, t, to_toml(sh, name=name + t, units=args.units)) for sh, t in zip(shapes, tails)]
    except ValueError as e:
        print(f"{file}:\n  ERROR {e}", file=err)
        return None
    if len(parts) > 1:
        print(f"{file}: {len(parts)} sections (top row first, left to right)", file=log)
    for w in dict.fromkeys(w for sh in shapes for w in sh.warnings):
        print(f"  note: {w}", file=log)
    return parts


def _write(sh, text, out, log):
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    st = sh.stats
    x0, y0, x1, y1 = st["box"]
    print(f"{out} written: {x1 - x0:.6g} x {y1 - y0:.6g} at ({x0:.6g}, {y0:.6g}), "
          f"{len(sh.holes)} hole(s), {st['fillets']} fillet(s) kept as radii, "
          f"{st['arcs_as_points']} other arc(s) as points", file=log)


def _import(args, ap):
    parts = _read_drawing(args.file, args, ap, args.name or Path(args.file).stem, sys.stdout, sys.stdout)
    if parts is None:
        return 1
    jobs = []
    for sh, tail, text in parts:
        if args.output:
            base = Path(args.output)
            out = base.with_name(f"{base.stem}{tail}{base.suffix}")
        else:
            stem = Path(args.file).stem + tail
            out = Path(args.run_dir) / stem / f"{stem}.toml"
        jobs.append((sh, text, out))
    exist = [str(out) for _, _, out in jobs if out.exists()]
    if exist and not args.force:                  # all or nothing
        print(f"{', '.join(exist)} exists; use --force to overwrite or -o for another name")
        return 1
    status = 0
    for sh, text, out in jobs:
        _write(sh, text, out, sys.stdout)
        sec = load(out)
        print(report(sec))
        status |= not sec.ok
    return int(status)
