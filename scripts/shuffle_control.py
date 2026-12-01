#!/usr/bin/env python3
"""The shuffled-chromosome control: how much a library masks where there are no repeats (question 2).

The specification's principle allows controls whose truth is known by construction (section 5). One chromosome of
--assembly (default: its longest sequence) is turned into two controls, and both are masked with the version's library
and exactly the settings of mask_genomes.py (RepeatMasker -engine rmblast -no_is, in the container):
  shuffled  its bases rearranged at random (seed --seed) keeping every dinucleotide count, so GC content, CpG depletion
            and short runs stay as in the real chromosome but no transposable element survives (the Altschul-Erickson
            shuffle; N bases are left out)
  reversed  the chromosome read backwards, not complemented: simple repeats stay simple repeats ((CA)n backwards is
            (AC)n), but a reversed element matches no element on either strand
Any TE annotation on them is a false positive. Beside the real chromosome's masking (from the version's masking of the
assembly) it reports, per class in RepeatMasker's summary classes, the share of non-N bases masked, and the families
that mask most of each control: if a few families account for most false positives, those families are the problem.

Usage (from the repository root):
  python scripts/shuffle_control.py --version RI_v21 --assembly AC_fAstCal1_2          # dry run
  python scripts/shuffle_control.py --version RI_v21 --assembly AC_fAstCal1_2 --go

Writes, never overwriting, <scratch>/comparisons/shuffle_control/<version>_<assembly>_<sequence>_classes.tsv and
_families.tsv. Work in <scratch>/<version>/shuffle_control/<assembly>_<sequence>/.
"""
import argparse
import json
import random
import sys
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402
import te_composition as tc  # noqa: E402

CLASSES = ["TEs"] + tc.TE_CLASSES + tc.OTHER_CLASSES


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--assembly", default="AC_fAstCal1_2")
    parser.add_argument("--sequence", help="the chromosome to use (default: the assembly's longest sequence)")
    parser.add_argument("--seed", type=int, default=1)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def dinucleotide_shuffle(seq: str, rng: random.Random) -> str:
    """A random sequence with exactly the dinucleotide counts of seq, starting and ending as seq does
    (Altschul and Erickson 1985: a random Eulerian walk through the graph of letter-to-letter edges)."""
    if len(seq) < 3:
        return seq
    edges: Dict[str, List[str]] = defaultdict(list)
    for x, y in zip(seq, seq[1:]):
        edges[x].append(y)
    last = seq[-1]
    vertices = [v for v in edges if v != last]
    while True:                              # the last edge out of each vertex must form a tree rooted at the last letter
        pick = {v: rng.randrange(len(edges[v])) for v in vertices}
        last_edge = {v: edges[v][pick[v]] for v in vertices}
        ok = True
        for v in vertices:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in last_edge:
                    ok = False
                    break
                seen.add(u)
                u = last_edge[u]
            if not ok:
                break
        if ok:
            break
    order: Dict[str, List[str]] = {}
    for v, out in edges.items():
        out = list(out)
        tail = out.pop(pick[v]) if v in pick else None
        rng.shuffle(out)
        if tail is not None:
            out.append(tail)
        order[v] = out
    pos = {v: 0 for v in order}
    walk, u = [seq[0]], seq[0]
    for _ in range(len(seq) - 1):
        nxt = order[u][pos[u]]
        pos[u] += 1
        walk.append(nxt)
        u = nxt
    return "".join(walk)


def read_sequence(path: Path, wanted: Optional[str]) -> Tuple[str, str]:
    """The named sequence (or the longest one), upper-cased; the file is streamed, one sequence kept at a time."""
    best = ["", ""]
    name, parts = None, []

    def finish():
        if name is None or (wanted is not None and name != wanted):
            return
        seq = "".join(parts).upper()
        if wanted is not None or len(seq) > len(best[1]):
            best[0], best[1] = name, seq
    with c.open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                finish()
                if wanted is not None and best[0]:
                    break
                name, parts = line[1:].split()[0], []
            elif name is not None and (wanted is None or name == wanted):
                parts.append(line.strip())
        else:
            finish()
    if not best[0]:
        c.stop(f"{wanted or 'no sequence'} not found in {path}")
    return best[0], best[1]


def shares(rows, non_n: int) -> Counter:
    """One-label-per-base rows -> % of non-N bases per class (te_composition's classes)."""
    counts = tc.composition(rows)
    return Counter({k: 100.0 * counts.get(k, 0) / non_n for k in CLASSES})


def top_families(rows, n: int = 15) -> List[Tuple[str, str, int]]:
    bp: Counter = Counter()
    label = {}
    for _s, a, b, fam, lab in rows:
        bp[fam] += b - a
        label[fam] = lab
    return [(f, label[f], v) for f, v in bp.most_common(n)]


def main(argv=None) -> None:
    args = parse_args(argv)
    genome = c.genome_path(args.assembly, c.panel_accession(args.assembly))
    _, _, library = c.library_files(args.version)
    bed = c.version_folder(args.version) / "masked" / args.assembly / f"{args.assembly}.bed"
    for f in (genome, bed):
        if not f.exists():
            c.stop(f"{f} not found" + (f": run mask_genomes.py --version {args.version} --assemblies {args.assembly}"
                                       if f == bed else ""))
    lengths = c.fasta_lengths(genome)
    sequence = args.sequence or max(lengths, key=lengths.get)
    if sequence not in lengths:
        c.stop(f"{sequence} is not a sequence of {args.assembly}")
    stem = f"{args.version}_{args.assembly}_{sequence}"
    work = args.scratch / args.version / "shuffle_control" / f"{args.assembly}_{sequence}"
    out_dir = args.scratch / "comparisons" / "shuffle_control"
    targets = [out_dir / f"{stem}_classes.tsv", out_dir / f"{stem}_families.tsv"]
    for t in targets:
        if t.exists():
            c.stop(f"{t} exists; results are never overwritten")
    if work.exists():
        c.stop(f"{work} exists from an earlier attempt; clear it with: rm -r {work}")
    pa = max(1, args.threads // c.RMBLAST_CORES_PER_JOB)
    commands = {k: c.container(args.sif, "RepeatMasker", "-lib", str(library), "-engine", "rmblast", "-pa", str(pa),
                               "-no_is", "-dir", str(work), str(work / f"{k}.fa")) for k in ("shuffled", "reversed")}
    print(f"{args.version} on controls of {args.assembly} {sequence} ({lengths[sequence]:,} bp): dinucleotide-shuffled "
          f"(seed {args.seed}) and reversed, beside the real chromosome's masking")
    for k, cmd in commands.items():
        c.run(cmd, False, work / f"{k}.log")
    if not args.go:
        print("dry run: nothing was run or written. Add --go to run (two RepeatMasker runs on one chromosome).")
        return

    work.mkdir(parents=True)
    started = datetime.now()
    name, seq = read_sequence(genome, sequence)
    acgt = seq.replace("N", "")
    shuffled = dinucleotide_shuffle(acgt, random.Random(args.seed))
    for k, s in (("shuffled", shuffled), ("reversed", seq[::-1])):
        with open(work / f"{k}.fa", "x") as out:
            out.write(f">{k}\n")
            for i in range(0, len(s), 80):
                out.write(s[i:i + 80] + "\n")
    non_n = len(acgt)
    result: Dict[str, Counter] = {}
    tops: Dict[str, list] = {}
    for k, cmd in commands.items():
        print(f"masking the {k} control ...", flush=True)
        c.run(cmd, True, work / f"{k}.log")
        out_file = work / f"{k}.fa.out"
        hits = [(h.query, h.begin - 1, h.end, h.repeat, h.label, h.score) for h in c.parse_out(out_file)] \
            if out_file.exists() else []
        rows = la.one_label_per_base(hits)
        result[k], tops[k] = shares(rows, non_n), top_families(rows)
    real_rows = [r for r in la.one_label_per_base(la.read_labelled_bed(bed)) if r[0] == name]
    result["real"], tops["real"] = shares(real_rows, non_n), top_families(real_rows)
    out_dir.mkdir(parents=True, exist_ok=True)
    c.write_tsv(targets[0], ["class", "real_pct", "shuffled_pct", "reversed_pct"],
                [[k, f"{result['real'][k]:.3f}", f"{result['shuffled'][k]:.3f}", f"{result['reversed'][k]:.3f}"]
                 for k in CLASSES])
    c.write_tsv(targets[1], ["control", "rank", "family", "label", "origin", "bp"],
                [[k, i + 1, f, lab, c.origin(f), bp] for k in ("shuffled", "reversed") for i, (f, lab, bp) in enumerate(tops[k])])
    with open(work / "record.json", "x") as handle:
        json.dump({"version": args.version, "assembly": args.assembly, "sequence": name, "length": len(seq),
                   "non_N": non_n, "seed": args.seed, "commands": {k: c.shell_text(v) for k, v in commands.items()},
                   "started": f"{started:%Y-%m-%d %H:%M:%S}", "finished": f"{datetime.now():%Y-%m-%d %H:%M:%S}"},
                  handle, indent=2)
        handle.write("\n")
    print(f"\n{args.assembly} {name}: {len(seq):,} bp, {non_n:,} non-N; shares of non-N bases masked")
    print(f"{'class':20s} {'real':>8s} {'shuffled':>9s} {'reversed':>9s}")
    for k in CLASSES:
        if k == "Satellite":
            print("  -- not TEs --")
        print(f"{k:20s} {result['real'][k]:>7.2f}% {result['shuffled'][k]:>8.3f}% {result['reversed'][k]:>8.3f}%")
    for k in ("shuffled", "reversed"):
        te_bp = sum(bp for f, lab, bp in tops[k] if tc.category(lab) in tc.TE_CLASSES)
        print(f"families masking most of the {k} control (TE classes among these top 15: {te_bp:,} bp):")
        for f, lab, bp in tops[k][:8]:
            print(f"  {f:40s} {lab:20s} {bp:>9,} bp")
    print("tables: " + "\n        ".join(str(t) for t in targets))


if __name__ == "__main__":
    main()
