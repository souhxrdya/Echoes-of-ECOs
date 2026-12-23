"""Compare two result folders number by number: python -m eco_boundary.compare <reference folder> [<other folder>]."""
import json
from pathlib import Path
import sys

from . import RESULTS


def leaves(value, path=""):
    if isinstance(value, dict):
        for key, item in value.items():
            yield from leaves(item, f"{path}/{key}")
    elif isinstance(value, list):
        for i, item in enumerate(value):
            yield from leaves(item, f"{path}/{i}")
    else:
        yield path, value


def main(reference, other=RESULTS):
    names = [{p.name for p in Path(folder).glob("*.json")} for folder in (reference, other)]
    print("only in one folder:", sorted(names[0] ^ names[1]) or "none")
    for name in sorted(names[0] & names[1]):
        a, b = (dict(leaves(json.loads((Path(folder)/name).read_text(encoding="utf-8")))) for folder in (reference, other))
        number = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
        shared = [k for k in a if k in b]
        text = [k for k in shared if not (number(a[k]) and number(b[k])) and a[k] != b[k]]
        moved = [k for k in shared if number(a[k]) and number(b[k]) and a[k] != b[k]]
        worst = max(moved, key=lambda k: abs(a[k] - b[k]), default=None)
        note = f"largest change {abs(a[worst] - b[worst]):.1e} at {worst} ({a[worst]:.6g})" if worst else "identical"
        print(f"{name:22s} {len(a):6d} entries, {len(moved):5d} numbers moved, {len(text)} texts differ, {len(set(a) ^ set(b))} missing; {note}")


if __name__ == "__main__":
    main(*sys.argv[1:])
