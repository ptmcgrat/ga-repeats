#!/usr/bin/env python3
"""Option A: repair composite families with the segment map, relabelling nothing (question 2).

Composite families carry another element at an end or inside, and RepeatMasker gives copies of that element the host's
class (findings B22-B24). The segment map (segment_map.py) marks, in every family, the stretches of consensus that
belong to another element. For every family with classified foreign stretches (kind 'classified' only;
stretches marked 'label suspect', 'unclassified' or 'conflict' are never cut):
  - each such stretch is cut out: one at an end is trimmed off; one inside is excised and the two sides are joined, as
    EDTA does when it cleans one class out of another's library (it masks the foreign sequence and removes it with
    cleanup_tandem.pl -cleanN 1);
  - a family left with less than --min-length bp (default 80) or having lost at least --max-cut of its length (default
    0.9) is dropped: its sequence is covered by the families and entries that identified the stretches (EDTA's
    cleanup_tandem.pl -minlen 80 -nr 0.9 values);
  - a cut stretch identified only by transposon proteins, with no family or Repbase entry matching it, is kept as a
    family of its own, <family>_cut<start>-<end>, labelled Unknown, so that its copies stay masked; every other cut
    stretch is covered by the families or Repbase entries that identified it.
Nothing is relabelled: every family keeps its own label, Unknown families are untouched, and unclassified or
conflicting stretches stay in place. The masked bases may change a little on re-masking; the benchmark measures it.

Usage (from the repository root):
  python scripts/repair_library.py --version RI_v20 --segments RI_v20_r2 --new RI_v22          # dry run
  python scripts/repair_library.py --version RI_v20 --segments RI_v20_r2 --new RI_v22 --go
Writes <version folder of --new>/library/<new>-families.prefixed.fa, repair_table.tsv (one row per family changed or
dropped, and per piece kept) and repair_record.json. The new version folder must not exist yet. Then add the Repbase
subset with add_to_library.py, as for the version repaired.
"""
import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="the library to repair, e.g. RI_v20")
    parser.add_argument("--segments", required=True, help="the segment map's name, e.g. RI_v20_r2")
    parser.add_argument("--new", required=True, help="the repaired version, e.g. RI_v22")
    parser.add_argument("--min-length", type=int, default=80)
    parser.add_argument("--max-cut", type=float, default=0.9)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def read_cuts(path: Path) -> Dict[str, List[Tuple[int, int, str, str]]]:
    """The segment map -> family -> classified stretches (start, end, class, evidence), 1-based inclusive."""
    cuts: Dict[str, list] = defaultdict(list)
    with open(path) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["kind"] == "classified" and r["class"]:
                cuts[r["family"]].append((int(r["start"]), int(r["end"]), r["class"], r["evidence"]))
    return cuts


def protein_only(evidence: str) -> bool:
    return all(part.split(":", 1)[0] == "protein" for part in evidence.split(";") if part)


def repair(seq: str, cuts: List[Tuple[int, int, str, str]], min_length: int, max_cut: float):
    """A consensus and its classified stretches -> (repaired sequence or None if dropped, cut intervals, kept pieces)."""
    merged: List[List[int]] = []
    for s, e, _k, _ev in sorted(cuts):
        s, e = max(1, s), min(len(seq), e)
        if merged and s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    kept_pieces = [(s, e) for s, e, _k, ev in cuts if protein_only(ev)]
    out, pos = [], 1
    for s, e in merged:
        out.append(seq[pos - 1:s - 1])
        pos = e + 1
    out.append(seq[pos - 1:])
    repaired = "".join(out)
    cut_bp = sum(e - s + 1 for s, e in merged)
    if len(repaired) < min_length or cut_bp >= max_cut * len(seq):
        return None, merged, kept_pieces
    return repaired, merged, kept_pieces


def main(argv=None) -> None:
    args = parse_args(argv)
    _, _, library = c.library_files(args.version)
    seg_file = args.scratch / "comparisons" / "segment_map" / f"{args.segments}_segments.tsv"
    if not seg_file.exists():
        c.stop(f"{seg_file} not found: run segment_map.py --name {args.segments}")
    target = c.version_folder(args.new)
    if target.exists():
        c.stop(f"{target} already exists; a version is never changed")
    work = args.scratch / args.new / "repair"
    if work.exists():
        c.stop(f"{work} exists from an earlier attempt; clear it with: rm -r {work}")
    print(f"{args.new}: {args.version}'s library ({library.name}) repaired with the segment map {args.segments}: classified "
          f"foreign stretches cut out; families left under {args.min_length} bp or cut by {100 * args.max_cut:.0f}% or more "
          f"dropped; protein-only stretches kept as Unknown families; nothing relabelled")
    if not args.go:
        print("dry run: nothing was read or written. Add --go to repair.")
        return

    cuts = read_cuts(seg_file)
    seqs: Dict[str, List[str]] = {}
    order: List[str] = []
    name = None
    with open(library) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                order.append(name)
                seqs[name] = []
            elif name:
                seqs[name].append(line.strip())
    work.mkdir(parents=True)
    out_fa = work / f"{args.new}-families.prefixed.fa"
    table, counts = [], Counter()
    bp_in = bp_out = 0
    with open(out_fa, "x") as out:
        for full in order:
            family, label = c.split_name(full)
            seq = "".join(seqs[full])
            bp_in += len(seq)
            if family not in cuts:
                out.write(f">{full}\n{seq}\n")
                bp_out += len(seq)
                continue
            repaired, merged, pieces = repair(seq, cuts[family], args.min_length, args.max_cut)
            where = ";".join(f"{s}-{e}" for s, e in merged)
            if repaired is None:
                counts["dropped"] += 1
                table.append([family, label, len(seq), "dropped", where, 0, ""])
            else:
                counts["repaired"] += 1
                out.write(f">{full}\n{repaired}\n")
                bp_out += len(repaired)
                table.append([family, label, len(seq), "repaired", where, len(repaired), ""])
            for s, e in pieces:
                piece = f"{family}_cut{s}-{e}"
                out.write(f">{piece}#Unknown\n{seq[s - 1:e]}\n")
                bp_out += e - s + 1
                counts["pieces kept"] += 1
                table.append([piece, "Unknown", e - s + 1, "piece kept (protein evidence only)", f"{s}-{e}", e - s + 1, family])
    fams = c.read_families(out_fa)
    c.write_tsv(work / "repair_table.tsv", ["family", "label", "length", "action", "cut", "new_length", "from_family"], table)
    record = {"version": args.new, "kind": "repaired library (composite families cut; nothing relabelled)",
              "base_version": args.version, "base_library": str(library), "base_sha256": c.sha256(library),
              "segment_map": str(seg_file), "segment_map_sha256": c.sha256(seg_file),
              "rules": {"cut": "classified foreign stretches", "min_length": args.min_length, "max_cut": args.max_cut,
                        "pieces_kept": "protein-only stretches, labelled Unknown", "relabelled": "none"},
              "counts": {"families_in": len(order), "families_out": len(fams), "repaired": counts["repaired"],
                         "dropped": counts["dropped"], "pieces_kept": counts["pieces kept"], "bp_in": bp_in, "bp_out": bp_out},
              "written": f"{datetime.now():%Y-%m-%d %H:%M:%S}",
              "ga_repeats_version": (Path(__file__).resolve().parent.parent / "VERSION").read_text().strip()}
    with open(work / "repair_record.json", "x") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    for f in (out_fa.name, "repair_table.tsv", "repair_record.json"):
        c.copy_new(work / f, target / "library" / f)
    print(f"\n{len(order):,} families in, {len(fams):,} out: {counts['repaired']:,} repaired, {counts['dropped']:,} dropped, "
          f"{counts['pieces kept']:,} protein-only pieces kept as Unknown families; {bp_in / 1e6:.2f} -> {bp_out / 1e6:.2f} Mb "
          f"of consensus")
    print(f"library: {target / 'library'}/\nnext: python scripts/add_to_library.py --version {args.new} --add <repbase_lineage.fa> "
          f"--new <the next version> --go")


if __name__ == "__main__":
    main()
