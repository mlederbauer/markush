"""Command line: ``markushlite candidates.smi [-o out.json] [--svg out.svg]``."""

from __future__ import annotations

import argparse

from .result import markush


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="markushlite", description="Group molecules into exact Markush structures.")
    p.add_argument("input", help=".smi / .sdf file ('-' for stdin SMILES lines)")
    p.add_argument("-o", "--json", help="write structures as JSON")
    p.add_argument("--svg", help="write one SVG per structure (adds _<n> to the name)")
    p.add_argument("--strip-salts", action="store_true", help="keep only the largest fragment of each input")
    p.add_argument("--min-core-fraction", type=float, default=0.5)
    a = p.parse_args(argv)
    res = markush(a.input, strip_salts=a.strip_salts, min_core_fraction=a.min_core_fraction)
    print(res.report())
    if a.json:
        open(a.json, "w").write(res.to_json(indent=1))
    if a.svg:
        res.to_svg(a.svg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
