#!/usr/bin/env python3
"""Apply a reviewed curation table to a library: the manual changes, recorded (question 2).

The table (curation_draft.py's draft, reviewed; docs/curation/README.md) has one row per family: action (relabel, cut,
drop, leave), new_label, cut ('start-end;start-end', 1-based and inclusive, in --version's coordinates), decision
(accept or reject), decided_by and date. Checked before anything is written:
  - every row has a decision, accept or reject; an accepted row has decided_by and date;
  - an accepted row is not left at 'review'; a relabel has a new label (Class or Class/Subclass);
  - a cut lies inside the family and leaves at least --min-length bp (default 80; otherwise choose 'drop');
  - every family is in --version, and appears once.
Accepted rows are applied: a relabel changes the label after '#'; a cut removes the stretches and joins the sides, and
relabels the family too when the row gives a new label (what is left after the cut is another class); a drop removes
the family; leave changes nothing. Rejected rows change nothing. Every other family is copied unchanged.

Usage (from the repository root):
  python scripts/apply_curation.py --version RI_v26 --table <reviewed table> --new RI_v28          # dry run: the checks
  python scripts/apply_curation.py --version RI_v26 --table <reviewed table> --new RI_v28 --go
Writes <version folder of --new>/library/<new>-families.prefixed.fa, curation_table.tsv (the table as applied) and
manual_record.json (the base version, the table's checksum, the counts, who decided and when). Then add the Repbase
subset with add_to_library.py, as before.
"""
import argparse
import csv
import json
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import curation_draft as cd  # noqa: E402

APPLIED = ("relabel", "cut", "drop", "leave")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="the library the table was drafted on, e.g. RI_v26")
    parser.add_argument("--table", type=Path, required=True, help="the reviewed table")
    parser.add_argument("--new", required=True, help="the curated version, e.g. RI_v28")
    parser.add_argument("--min-length", type=int, default=80)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def check(rows: List[dict], lengths: Dict[str, int], min_length: int) -> List[str]:
    """The reviewed rows -> the problems that stop the curation (an empty list if none)."""
    problems, seen = [], Counter(r["family"] for r in rows)
    for fam, n in seen.items():
        if n > 1:
            problems.append(f"{fam}: {n} rows")
    for r in rows:
        fam, decision, action = r["family"], r["decision"], r["action"]
        if fam not in lengths:
            problems.append(f"{fam}: not a family of this version")
            continue
        if decision not in ("accept", "reject"):
            problems.append(f"{fam}: decision is {decision!r}; write accept or reject")
            continue
        if decision == "reject":
            continue
        if not r["decided_by"] or not r["date"]:
            problems.append(f"{fam}: accepted without decided_by and date")
        if action not in APPLIED:
            problems.append(f"{fam}: action {action!r} cannot be accepted; change it to one of {', '.join(APPLIED)}")
        if action == "relabel" and not r["new_label"]:
            problems.append(f"{fam}: relabel needs a new label like LTR/Gypsy")
        if r["new_label"] and (" " in r["new_label"] or r["new_label"].count("/") > 1):
            problems.append(f"{fam}: cannot read the new label {r['new_label']!r}; write it like LTR/Gypsy")
        if action == "cut":
            try:
                ivs = cd.parse_intervals(r["cut"])
            except ValueError:
                problems.append(f"{fam}: cannot read cut {r['cut']!r}")
                continue
            if not ivs:
                problems.append(f"{fam}: cut has no stretch")
            elif any(a < 1 or b > lengths[fam] or a > b for a, b in ivs):
                problems.append(f"{fam}: cut {r['cut']} lies outside its {lengths[fam]:,} bp")
            elif lengths[fam] - sum(b - a + 1 for a, b in cd.merge(ivs)) < min_length:
                problems.append(f"{fam}: cut {r['cut']} leaves under {min_length} bp; use drop")
    return problems


def cut_sequence(seq: str, ivs: List[Tuple[int, int]]) -> str:
    out, pos = [], 1
    for a, b in cd.merge(ivs):
        out.append(seq[pos - 1:a - 1])
        pos = b + 1
    out.append(seq[pos - 1:])
    return "".join(out)


def main(argv=None) -> None:
    args = parse_args(argv)
    if not args.table.exists():
        c.stop(f"{args.table} not found")
    _, _, library = c.library_files(args.version)
    target = c.version_folder(args.new)
    if target.exists():
        c.stop(f"{target} already exists; a version is never changed")
    work = args.scratch / args.new / "curation"
    if work.exists():
        c.stop(f"{work} exists from an earlier attempt; clear it with: rm -r {work}")
    with open(args.table, newline="") as handle:
        rows = [{k: (v or "").strip() for k, v in r.items()} for r in csv.DictReader(handle, delimiter="\t")]
    for r in rows:
        r["decision"] = r.get("decision", "").lower()
    fams = c.read_families(library)
    lengths = {f.family: f.length for f in fams}
    problems = check(rows, lengths, args.min_length)
    accepted = [r for r in rows if r["decision"] == "accept"]
    counts = Counter(r["action"] for r in accepted)
    print(f"{args.new}: {args.table.name} on {args.version}: {len(rows)} rows, {len(accepted)} accepted ("
          + ", ".join(f"{k} {v}" for k, v in counts.most_common()) + f"), {len(rows) - len(accepted)} rejected")
    if problems:
        c.stop("the table is not ready:\n  " + "\n  ".join(problems))
    if not args.go:
        print("dry run: the table passes the checks; nothing was written. Add --go to apply.")
        return

    plan = {r["family"]: r for r in accepted}
    seqs: Dict[str, List[str]] = {}
    order, name = [], None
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
    done = Counter()
    with open(out_fa, "x") as out:
        for full in order:
            family, label = c.split_name(full)
            seq = "".join(seqs[full])
            r = plan.get(family)
            if r is None or r["action"] == "leave":
                out.write(f">{full}\n{seq}\n")
                continue
            if r["action"] == "drop":
                done["dropped"] += 1
                continue
            if r["action"] == "relabel":
                out.write(f">{family}#{r['new_label']}\n{seq}\n")
                done["relabelled"] += 1
            elif r["action"] == "cut":
                name = f"{family}#{r['new_label']}" if r["new_label"] else full
                out.write(f">{name}\n{cut_sequence(seq, cd.parse_intervals(r['cut']))}\n")
                done["cut and relabelled" if r["new_label"] else "cut"] += 1
    c.write_tsv(work / "curation_table.tsv", list(rows[0].keys()), [list(r.values()) for r in rows])
    record = {"version": args.new, "kind": "library curated by hand (an accepted curation table)",
              "base_version": args.version, "base_library": str(library), "base_sha256": c.sha256(library),
              "table": str(args.table), "table_sha256": c.sha256(args.table),
              "applied": dict(done), "accepted": len(accepted), "rejected": len(rows) - len(accepted),
              "decided_by": sorted({r["decided_by"] for r in accepted}), "dates": sorted({r["date"] for r in accepted}),
              "written": f"{datetime.now():%Y-%m-%d %H:%M:%S}",
              "ga_repeats_version": (Path(__file__).resolve().parent.parent / "VERSION").read_text().strip()}
    with open(work / "manual_record.json", "x") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    for f in (out_fa.name, "curation_table.tsv", "manual_record.json"):
        c.copy_new(work / f, target / "library" / f)
    print(f"applied: " + ", ".join(f"{k} {v}" for k, v in done.most_common()) + f"; library: {target / 'library'}/")
    print(f"next: python scripts/add_to_library.py --version {args.new} --add <repbase_lineage.fa> --new <the next version> --go")


if __name__ == "__main__":
    main()
