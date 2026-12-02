#!/usr/bin/env python3
"""A random audit of option A's repair, for review by hand (question 2; read-only).

The rules that cut composite families were developed on a handful of families (534, 413, 7084, 549, 581), so how often
a cut is right elsewhere is not known. This draws --n families (default 30) at random (seed --seed) from the repaired
version's repair_table.tsv (families repaired or dropped) and writes, for every stretch cut from them, the segment map's
evidence for it: the Repbase entries with their identity, the guest families with their own label and length, and the
transposon proteins. Empty columns are left for the reviewer: verdict (right, wrong or unsure) and notes.

Usage (from the repository root):
  python scripts/repair_audit.py --version RI_v22 --segments RI_v20_r2               # dry run
  python scripts/repair_audit.py --version RI_v22 --segments RI_v20_r2 --go
Writes, never overwriting, <scratch>/comparisons/repair_audit/<version>_audit.tsv (one row per cut stretch).
"""
import argparse
import csv
import json
import random
import sys
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="the repaired version, e.g. RI_v22")
    parser.add_argument("--segments", required=True, help="the segment map the repair used, e.g. RI_v20_r2")
    parser.add_argument("--n", type=int, default=30)
    parser.add_argument("--seed", type=int, default=1)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def draw(families: List[str], n: int, seed: int) -> List[str]:
    """A reproducible random draw, in the table's order."""
    chosen = set(random.Random(seed).sample(families, min(n, len(families))))
    return [f for f in families if f in chosen]


def describe(evidence: str, guests: Dict[str, Tuple[str, int]]) -> str:
    """The segment map's evidence -> the same, with each guest family's own label and length."""
    parts = []
    for part in evidence.split(";"):
        if not part:
            continue
        kind, _, what = part.partition(":")
        if kind.startswith("self") and what in guests:
            label, length = guests[what]
            parts.append(f"{kind}:{what} ({label}, {length:,} bp)")
        else:
            parts.append(part)
    return "; ".join(parts)


def main(argv=None) -> None:
    args = parse_args(argv)
    lib = c.version_folder(args.version) / "library"
    table, record = lib / "repair_table.tsv", lib / "repair_record.json"
    seg = args.scratch / "comparisons" / "segment_map" / f"{args.segments}_segments.tsv"
    for f in (table, record, seg):
        if not f.exists():
            c.stop(f"{f} not found")
    target = args.scratch / "comparisons" / "repair_audit" / f"{args.version}_audit.tsv"
    if target.exists():
        c.stop(f"{target} exists; results are never overwritten")
    print(f"{args.version}: {args.n} repaired or dropped families drawn at random (seed {args.seed}), with the evidence "
          f"for each cut from {args.segments}")
    if not args.go:
        print("dry run: nothing was read or written. Add --go to draw.")
        return

    rows = [r for r in csv.DictReader(open(table), delimiter="\t") if r["action"] in ("repaired", "dropped")]
    chosen = set(draw([r["family"] for r in rows], args.n, args.seed))
    base = Path(json.loads(record.read_text())["base_library"])
    guests = {f.family: (f.label, f.length) for f in c.read_families(base)}
    stretches: Dict[str, list] = {}
    for r in csv.DictReader(open(seg), delimiter="\t"):
        if r["family"] in chosen and r["kind"] == "classified":
            stretches.setdefault(r["family"], []).append(r)
    out = []
    for r in rows:
        if r["family"] not in chosen:
            continue
        for s in stretches.get(r["family"], []):
            out.append([r["family"], r["label"], r["length"], r["action"], r["new_length"], f"{s['start']}-{s['end']}",
                        int(s["end"]) - int(s["start"]) + 1, s["class"], s["position"], describe(s["evidence"], guests), "", ""])
    target.parent.mkdir(parents=True, exist_ok=True)
    c.write_tsv(target, ["family", "label", "length", "action", "new_length", "cut", "cut_bp", "cut_class", "position",
                         "evidence", "verdict", "notes"], out)
    print(f"{len(chosen)} families, {len(out)} cut stretches to review; verdict: right, wrong or unsure")
    print(f"table: {target}")


if __name__ == "__main__":
    main()
