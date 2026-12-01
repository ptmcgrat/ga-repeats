#!/usr/bin/env python3
"""Option B: relabel RepeatMasker matches by the segment map, without masking again (question 2; read-only).

Each match in a RepeatMasker .out is a stretch of sequence aligned to a stretch of a family's consensus (the .out's
consensus begin and end). With the segment map of the family's library (segment_map.py):
  - a match is cut where its consensus stretch crosses the edge of a classified foreign stretch of its family, and each
    piece takes the class of the part of the consensus it aligned to: a match to family 534's hAT-8 tail becomes DNA,
    and a full-length copy of 534 keeps LTR/Pao on its Pao part and takes DNA on its hAT-8 part. Positions within a
    match are mapped linearly between its consensus and sequence ends, so an indel inside the match shifts a cut by at
    most its own length; pieces shorter than --min-piece bp (default 30) keep the match's label;
  - a match to a family labelled Unknown whose relabelling evidence covers at least --min-relabel-share of it (default
    0.8) takes that class: family 581, the hAT-8 itself, becomes DNA;
  - every other match keeps its family's label.
The masked bases do not change, only labels. The bases whose class group changes are counted on one label per base,
as the other comparisons count them.

Usage (from the repository root):
  python scripts/relabel_hits.py --segments RI_v20 --out-file <RepeatMasker .out> --name RI_v21_AC_fAstCal1_2   # dry run
  ... --go
--segments names the version the segment map was made for; --name names the outputs. Writes, never overwriting, in
<scratch>/comparisons/relabel/: <name>.bed (every match with its label, as mask_genomes.py's BED), <name>_changes.tsv
(bases relabelled, from class to class) and <name>_families.tsv (bases relabelled per family). For a .out of at most 50
sequences (the insertion sites), every relabelled match is also printed.
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterator, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--segments", required=True, help="the version the segment map was made for, e.g. RI_v20")
    parser.add_argument("--out-file", type=Path, required=True, help="a RepeatMasker .out (or .out.gz)")
    parser.add_argument("--name", required=True, help="a name for the outputs, e.g. RI_v21_AC_fAstCal1_2")
    parser.add_argument("--min-piece", type=int, default=30)
    parser.add_argument("--min-relabel-share", type=float, default=0.8)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def parse_out_consensus(lines) -> Iterator[Tuple[c.Hit, int, int]]:
    """RepeatMasker .out lines -> (hit, consensus start, consensus end); C-strand matches list (left), end, begin."""
    for line in lines:
        f = line.split()
        if len(f) < 15 or not f[0].isdigit():
            continue
        hit = c.Hit(int(f[0]), float(f[1]), float(f[2]), float(f[3]), f[4], int(f[5]), int(f[6]),
                    int(f[7].strip("()")), f[8], f[9], f[10], f[14])
        a, b = (f[11], f[12]) if f[8] == "+" else (f[12], f[13])
        a, b = int(a.strip("()")), int(b.strip("()"))
        yield hit, min(a, b), max(a, b)


def read_map(segments: Path, families: Path) -> Tuple[Dict[str, list], Dict[str, Tuple[str, float]]]:
    stretches: Dict[str, list] = defaultdict(list)
    with open(segments) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["kind"] == "classified" and r["class"]:
                stretches[r["family"]].append((int(r["start"]), int(r["end"]), r["class"]))
    relabel: Dict[str, Tuple[str, float]] = {}
    with open(families) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["relabel_class"]:
                relabel[r["family"]] = (r["relabel_class"], float(r["relabel_share"]))
    return stretches, relabel


def pieces(hit: c.Hit, cs: int, ce: int, stretches: Dict[str, list], relabel: Dict[str, Tuple[str, float]],
           min_piece: int, min_relabel: float) -> List[Tuple[int, int, str]]:
    """A match -> its pieces (sequence begin, end, both 1-based inclusive, label), by the segment map."""
    own = hit.label
    if la.group(own) == "Unknown" and hit.repeat in relabel and relabel[hit.repeat][1] >= min_relabel:
        own = relabel[hit.repeat][0]
    cuts = [(max(s, cs), min(e, ce), k) for s, e, k in stretches.get(hit.repeat, []) if s <= ce and e >= cs]
    if not cuts:
        return [(hit.begin, hit.end, own)]
    span_c, span_q = ce - cs, hit.end - hit.begin

    def to_seq(p: float) -> int:                # a consensus position -> a sequence position along the match
        frac = (p - cs) / span_c if span_c else 0.0
        return round(hit.begin + frac * span_q) if hit.strand == "+" else round(hit.end - frac * span_q)
    parts, pos = [], cs                         # consensus intervals with labels, in consensus order
    for s, e, k in sorted(cuts):
        if s > pos:
            parts.append((pos, s - 1, own))
        parts.append((s, e, k))
        pos = e + 1
    if pos <= ce:
        parts.append((pos, ce, own))
    out = []
    for s, e, k in parts:
        a, b = sorted((to_seq(s), to_seq(e)))
        out.append([a, b, k])
    out.sort()
    for i in range(1, len(out)):                # adjacent pieces share no base and leave no gap
        out[i][0] = out[i - 1][1] + 1
    out = [p for p in out if p[1] >= p[0]]
    merged: List[List] = []
    for a, b, k in out:                         # a piece too short keeps the match's label
        k = k if b - a + 1 >= min_piece else own
        if merged and merged[-1][2] == k:
            merged[-1][1] = b
        else:
            merged.append([a, b, k])
    merged[0][0], merged[-1][1] = hit.begin, hit.end
    return [tuple(m) for m in merged]


def compare(old_rows, new_rows) -> Tuple[Counter, Counter]:
    """Two one-label-per-base annotations of the same bases -> bp per (old group, new group) and per family, changed only."""
    pairs: Counter = Counter()
    fams: Counter = Counter()
    by_old, by_new = defaultdict(list), defaultdict(list)
    for r in old_rows:
        by_old[r[0]].append(r)
    for r in new_rows:
        by_new[r[0]].append(r)
    for seq, olds in by_old.items():
        news = by_new.get(seq, [])
        j = 0
        for _s, a, b, fam, lab in olds:
            while j < len(news) and news[j][2] <= a:
                j += 1
            k = j
            while k < len(news) and news[k][1] < b:
                _s2, a2, b2, _f2, lab2 = news[k]
                ov = min(b, b2) - max(a, a2)
                g1, g2 = la.group(lab), la.group(lab2)
                if ov > 0 and g1 != g2:
                    pairs[(g1, g2)] += ov
                    fams[(fam, lab, lab2)] += ov
                k += 1
    return pairs, fams


def main(argv=None) -> None:
    args = parse_args(argv)
    seg_dir = args.scratch / "comparisons" / "segment_map"
    seg_file, fam_file = seg_dir / f"{args.segments}_segments.tsv", seg_dir / f"{args.segments}_families.tsv"
    for f in (seg_file, fam_file, args.out_file):
        if not f.exists():
            c.stop(f"{f} not found" + (" (run segment_map.py first)" if f != args.out_file else ""))
    out_dir = args.scratch / "comparisons" / "relabel"
    targets = [out_dir / f"{args.name}.bed", out_dir / f"{args.name}_changes.tsv", out_dir / f"{args.name}_families.tsv"]
    for t in targets:
        if t.exists():
            c.stop(f"{t} exists; results are never overwritten")
    print(f"relabelling {args.out_file} by the segment map of {args.segments} (matches cut at the edges of classified "
          f"stretches, pieces >= {args.min_piece} bp; Unknown families relabelled when evidence covers >= "
          f"{100 * args.min_relabel_share:.0f}%)")
    if not args.go:
        print("dry run: nothing was read or written. Add --go to relabel.")
        return

    stretches, relabel = read_map(seg_file, fam_file)
    old, new, beds, changed = [], [], [], []
    with c.open_text(args.out_file) as handle:
        for hit, cs, ce in parse_out_consensus(handle):
            parts = pieces(hit, cs, ce, stretches, relabel, args.min_piece, args.min_relabel_share)
            old.append((hit.query, hit.begin - 1, hit.end, hit.repeat, hit.label, hit.score))
            for a, b, lab in parts:
                new.append((hit.query, a - 1, b, hit.repeat, lab, hit.score))
                beds.append(c.hit_to_bed(hit._replace(begin=a, end=b, label=lab)))
            if any(lab != hit.label for _a, _b, lab in parts):
                changed.append((hit, cs, ce, parts))
    pairs, per_family = compare(la.one_label_per_base(old), la.one_label_per_base(new))
    out_dir.mkdir(parents=True, exist_ok=True)
    c.write_tsv(targets[0], ["#chrom", "start", "end", "family", "score", "strand", "class_family", "divergence",
                             "sw_score", "rm_id"], beds)
    c.write_tsv(targets[1], ["from_class", "to_class", "bp"], [[a, b, n] for (a, b), n in pairs.most_common()])
    c.write_tsv(targets[2], ["family", "from_label", "to_label", "bp"], [[f, a, b, n] for (f, a, b), n in per_family.most_common()])
    split = sum(1 for _h, _cs, _ce, parts in changed if len(parts) > 1)
    total = sum(pairs.values())
    print(f"\n{len(old):,} matches; {len(changed):,} relabelled ({split:,} of them cut into pieces); {total:,} bases change "
          f"class group")
    for (a, b), n in pairs.most_common(12):
        print(f"  {a:>8s} -> {b:<8s} {n:>12,} bp")
    print("families whose matches change most:")
    for (f, a, b), n in per_family.most_common(10):
        print(f"  {f:44s} {a:>18s} -> {b:<10s} {n:>10,} bp")
    if len({h.query for h, *_ in changed}) <= 50 and len({r[0] for r in old}) <= 50:
        print("relabelled matches:")
        for hit, cs, ce, parts in changed:
            print(f"  {hit.query} {hit.begin}-{hit.end} {hit.repeat} {hit.label} (consensus {cs:,}-{ce:,}): "
                  + ", ".join(f"{a}-{b} {lab}" for a, b, lab in parts))
    print("tables: " + "\n        ".join(str(t) for t in targets))


if __name__ == "__main__":
    main()
