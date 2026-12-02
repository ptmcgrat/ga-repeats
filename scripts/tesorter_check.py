#!/usr/bin/env python3
"""An independent check of class labels: TEsorter's classification by protein domains (question 2; read-only).

TEsorter classifies a sequence by the transposon protein domains it encodes, searched with the HMMs of its own database
(REXdb), and calls a sequence carrying domains of more than one order a mixture. Its database and method are not those
behind our labels (RepeatClassifier) or our repair (RepeatPeps in segment_map.py), so it is a largely independent opinion,
but only on families that still encode proteins: SINEs, MITEs, solo LTRs and fragments carry no domains.
The command TEsorter in its conda environment (repeat_family_merging_tetrimmer; docs/tool_environments.md) is TEsorter2
2.0.0, as its help says. By default TEsorter2 searches every bundled database, Dfam among them (the source behind
RepeatClassifier's labels, which would make the check circular), and runs a pass 2 that classifies sequences without
domains by their similarity to classified ones. So it is run as TEsorter: --legacy (TEsorter's own pipeline: one
database, HMMER, TEsorter's filters and files) and -dp2 (no pass 2: domain calls only).

  --inspect   print TEsorter's help, to confirm the options used here (--legacy, -dp2, -db, -p, -pre)
  --go        TEsorter on each version's families (given short names, mapped back), with --legacy -dp2 -db --db
              -p --threads -pre families; the options are first checked against TEsorter's own help text

For each version it reports: families classified; agreement of TEsorter's order with our class group (TIR, Maverick and
Crypton as DNA; Penelope as LINE; DIRS and pararetroviruses as LTR; Helitron as Other, as la.group() counts RC);
our Unknown families it classifies; mixture families (domains of more than one order); and the LTR-pipeline families
labelled LINE or DNA, with its calls. Given two versions, the families the second's repair changed (its repair_table.tsv)
are compared before and after.

Usage (from the repository root):
  python scripts/tesorter_check.py --versions RI_v20 RI_v22 --inspect
  python scripts/tesorter_check.py --versions RI_v20 RI_v22             # dry run
  python scripts/tesorter_check.py --versions RI_v20 RI_v22 --go
Writes, never overwriting, <scratch>/comparisons/tesorter/<version>_families.tsv. Work in <scratch>/<version>/tesorter/
(an earlier run's classification there is reused).
"""
import argparse
import csv
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402

ORDER_GROUP = {"LTR": "LTR", "DIRS": "LTR", "pararetrovirus": "LTR", "LINE": "LINE", "Penelope": "LINE",
               "SINE": "SINE", "TIR": "DNA", "Maverick": "DNA", "Crypton": "DNA", "Helitron": "Other",
               "mixture": "mixture"}


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--versions", nargs="+", required=True, help="one version, or two (before and after a repair)")
    parser.add_argument("--db", default="rexdb-metazoa", help="TEsorter's database (default rexdb-metazoa)")
    parser.add_argument("--env", default="repeat_family_merging_tetrimmer")
    parser.add_argument("--inspect", action="store_true")
    c.add_common_args(parser)
    return parser.parse_args(argv)


def tesorter(env: str, *args: str) -> List[str]:
    return ["conda", "run", "-n", env, "TEsorter", *args]


def missing_options(help_text: str, db: str) -> List[str]:
    return [tok for tok in ("--legacy", "-dp2", "-db", db, "-p", "-pre") if tok not in help_text]


def run_args(db: str, threads: int) -> List[str]:
    """TEsorter's own pipeline on REXdb, domain calls only (no pass 2)."""
    return ["families.fa", "--legacy", "-dp2", "-db", db, "-p", str(threads), "-pre", "families"]


def read_cls(path: Path) -> Dict[str, dict]:
    """TEsorter's .cls.tsv -> sequence id -> its row; the header (first line, starting '#') names the columns."""
    with open(path) as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        if "Order" not in header:
            c.stop(f"{path}: no Order column in its header: {header}")
        out = {}
        for line in handle:
            f = line.rstrip("\n").split("\t")
            row = dict(zip(header, f))
            out[f[0]] = row
    return out


def ts_group(order: str) -> str:
    return ORDER_GROUP.get(order, "Other")


def summarise(fams, cls: Dict[str, dict], short: Dict[str, str]) -> Tuple[list, dict]:
    """Our families and TEsorter's calls -> table rows and counts."""
    rows, n = [], Counter()
    confusion: Counter = Counter()
    unknown_calls: Counter = Counter()
    mixture_by: Counter = Counter()
    ltrp_calls: Counter = Counter()
    orders = Counter()
    for f in fams:
        call = cls.get(short[f.name])
        ours = la.group(f.label)
        origin = c.origin(f.name)
        if call is None:
            rows.append([f.family, f.label, ours, origin, f.length, "", "", "", "", "", "", ""])
            continue
        order = call.get("Order", "")
        orders[order] += 1
        g = ts_group(order)
        n["classified"] += 1
        agree = ""
        if g == "mixture":
            n["mixture"] += 1
            mixture_by[(ours, origin)] += 1
        elif ours == "Unknown":
            unknown_calls[g] += 1
        else:
            agree = "yes" if g == ours else "no"
            n["compared"] += 1
            n["agree"] += agree == "yes"
            confusion[(ours, g)] += 1
        if origin == "LTR pipeline" and ours in ("LINE", "DNA"):
            ltrp_calls[(ours, g)] += 1
        rows.append([f.family, f.label, ours, origin, f.length, order, call.get("Superfamily", ""), call.get("Clade", ""),
                     call.get("Complete", ""), call.get("Domains", ""), g, agree])
    return rows, {"n": n, "confusion": confusion, "unknown": unknown_calls, "mixture": mixture_by, "ltrp": ltrp_calls,
                  "orders": orders}


def main(argv=None) -> None:
    args = parse_args(argv)
    if len(args.versions) > 2:
        c.stop("give one version, or two (before and after a repair)")
    if args.inspect:
        c.run(tesorter(args.env, "-h"), True)
        return
    out_dir = args.scratch / "comparisons" / "tesorter"
    targets = {v: out_dir / f"{v}_families.tsv" for v in args.versions}
    for t in targets.values():
        if t.exists():
            c.stop(f"{t} exists; results are never overwritten")
    print(f"TEsorter ({args.db}, in {args.env}) on {', '.join(args.versions)}")
    for v in args.versions:
        work = args.scratch / v / "tesorter"
        c.run(tesorter(args.env, *run_args(args.db, args.threads)), False, work / "tesorter.log")
    if not args.go:
        print("dry run: nothing was run or written. Run --inspect first, then add --go.")
        return

    help_text = subprocess.run(tesorter(args.env, "-h"), capture_output=True, text=True)
    missing = missing_options(help_text.stdout + help_text.stderr, args.db)
    if missing:
        c.stop("TEsorter's help does not show " + ", ".join(missing) + "; run --inspect and adjust")
    results = {}
    home = os.getcwd()
    for v in args.versions:
        _, _, library = c.library_files(v)
        fams = c.read_families(library)
        short = {f.name: f"f{i:06d}" for i, f in enumerate(fams, start=1)}
        work = args.scratch / v / "tesorter"
        work.mkdir(parents=True, exist_ok=True)
        cls_file = work / "families.cls.tsv"
        if not cls_file.exists():
            seqs, name = {}, None
            with open(library) as handle:
                for line in handle:
                    if line.startswith(">"):
                        name = line[1:].split()[0]
                        seqs[name] = []
                    elif name:
                        seqs[name].append(line.strip())
            with open(work / "families.fa", "w") as out:
                for f in fams:
                    out.write(f">{short[f.name]}\n{''.join(seqs[f.name])}\n")
            os.chdir(work)
            c.run(tesorter(args.env, *run_args(args.db, args.threads)), True, work / "tesorter.log")
            os.chdir(home)
            if not cls_file.exists():
                c.stop(f"{cls_file} was not written; files in {work}: {', '.join(sorted(p.name for p in work.iterdir()))}")
        else:
            print(f"{v}: reusing {cls_file}")
        rows, s = summarise(fams, read_cls(cls_file), short)
        out_dir.mkdir(parents=True, exist_ok=True)
        c.write_tsv(targets[v], ["family", "label", "group", "origin", "length", "ts_order", "ts_superfamily", "ts_clade",
                                 "ts_complete", "ts_domains", "ts_group", "agrees"], rows)
        results[v] = (rows, s)
        n = s["n"]
        print(f"\n{v}: {len(fams):,} families; TEsorter classifies {n['classified']:,} ({100 * n['classified'] / len(fams):.1f}%)")
        print(f"  its order agrees with our class for {n['agree']:,} of {n['compared']:,} ({100 * n['agree'] / max(1, n['compared']):.1f}%; "
              f"our Unknown and its mixtures left out)")
        print("  disagreements, ours -> TEsorter's: " + ", ".join(f"{a}->{b} {k}" for (a, b), k in s["confusion"].most_common()
                                                              if a != b)[:400])
        print(f"  mixtures (domains of more than one order): {n['mixture']:,}; by our class and origin: "
              + ", ".join(f"{a} {o} {k}" for (a, o), k in s["mixture"].most_common(6)))
        print("  our Unknown families it classifies: " + (", ".join(f"{g} {k}" for g, k in s["unknown"].most_common()) or "none"))
        print("  LTR-pipeline families labelled LINE or DNA, its calls: "
              + (", ".join(f"{a}->{b} {k}" for (a, b), k in s["ltrp"].most_common()) or "none"))
        odd = [o for o in s["orders"] if o not in ORDER_GROUP]
        if odd:
            print("  orders counted as Other: " + ", ".join(f"{o} {s['orders'][o]}" for o in odd))
    if len(args.versions) == 2:
        before, after = args.versions
        table = c.version_folder(after) / "library" / "repair_table.tsv"
        if table.exists():
            changed = {r["family"] for r in csv.DictReader(open(table), delimiter="\t") if r["action"] == "repaired"}
            b_rows = {r[0]: r for r in results[before][0]}
            a_rows = {r[0]: r for r in results[after][0]}
            both = [f for f in changed if f in b_rows and f in a_rows]
            mix_b = sum(1 for f in both if b_rows[f][10] == "mixture")
            mix_a = sum(1 for f in both if a_rows[f][10] == "mixture")
            agr_b = sum(1 for f in both if b_rows[f][11] == "yes")
            agr_a = sum(1 for f in both if a_rows[f][11] == "yes")
            dis_b = sum(1 for f in both if b_rows[f][11] == "no")
            dis_a = sum(1 for f in both if a_rows[f][11] == "no")
            print(f"\nthe {len(both):,} families {after}'s repair changed: mixtures {mix_b} before, {mix_a} after; "
                  f"agreeing with TEsorter {agr_b} before, {agr_a} after; disagreeing {dis_b} before, {dis_a} after")
    print("tables: " + "\n        ".join(str(t) for t in targets.values()))


if __name__ == "__main__":
    main()
