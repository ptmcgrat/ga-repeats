#!/usr/bin/env python3
"""A held-out test of class labels: the AFC-SINE insertion upstream of fhl2b (Santos et al. 2014) (question 2; read-only).

Santos et al. 2014 sequenced the region upstream of fhl2b in 18 cichlid species and deposited the sequences in GenBank
(KM263999-KM264016). Each record's isolate name says whether it carries the AFC-SINE insertion (ending AFC-SINE+ or
AFC-SINE-): 9 do and 9 do not. None of these sequences was used to build, merge or repair any library, so the test is
held out. For each carrier the insertion is the longest internal stretch (aligned sequence on both sides) of at least
--min-insertion bp (default 200) that no alignment to any non-carrier covers (blastn of the carriers against the non-carriers, in the container). Each version's
library is then run on all 18 sequences (RepeatMasker -engine rmblast -no_is -nolow, in the container; one label per
base), and the test reports, per version:
  carriers      the share of the insertion masked, the share labelled SINE, and the family masking most of it
  non-carriers  the bases labelled SINE anywhere in the sequence
Expected of a correct library: the insertion labelled SINE in all 9 carriers, and no SINE in the 9 non-carriers.

Usage (from the repository root):
  python scripts/fhl2b_test.py --versions RI_v20 RI_v22 RI_v21 RI_v23          # dry run
  python scripts/fhl2b_test.py --versions RI_v20 RI_v22 RI_v21 RI_v23 --go
--fasta defaults to references/santos2014_fhl2b.fa (the 18 GenBank records; source in its .provenance.txt). Writes,
never overwriting, in <scratch>/comparisons/fhl2b/: fhl2b_insertions.tsv (the insertion found in each carrier) and
fhl2b_<version>.tsv per version. Work in <scratch>/fhl2b/.
"""
import argparse
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402

REPO = Path(__file__).resolve().parent.parent
STATUS = re.compile(r"AFC-SINE([+-])")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--versions", nargs="+", required=True)
    parser.add_argument("--fasta", type=Path, default=REPO / "references" / "santos2014_fhl2b.fa")
    parser.add_argument("--min-insertion", type=int, default=200)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def read_records(path: Path) -> Dict[str, dict]:
    """GenBank FASTA -> accession -> species, status ('+' or '-'), sequence."""
    recs, name = {}, None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                fields = line[1:].split()
                m = STATUS.search(line)
                if not m:
                    c.stop(f"no AFC-SINE status in: {line.strip()}")
                name = fields[0]
                recs[name] = {"species": " ".join(fields[1:3]), "status": m.group(1), "seq": []}
            elif name:
                recs[name]["seq"].append(line.strip())
    for r in recs.values():
        r["seq"] = "".join(r["seq"])
    return recs


def insertion(length: int, covered: List[Tuple[int, int]], min_len: int) -> Optional[Tuple[int, int]]:
    """A carrier's length and the 1-based stretches aligned to non-carriers -> the longest internal uncovered stretch
    (1-based, inclusive) of at least min_len, or None. Internal: aligned sequence on both sides, so that an end the
    non-carriers do not reach is never taken for the insertion."""
    merged: List[List[int]] = []
    for a, b in sorted((min(a, b), max(a, b)) for a, b in covered):
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    gaps, pos = [], 1
    for a, b in merged:
        if a > pos:
            gaps.append((pos, a - 1))
        pos = max(pos, b + 1)
    gaps = [g for g in gaps if g[0] > 1 and g[1] - g[0] + 1 >= min_len]          # a gap before the first alignment is an end
    return max(gaps, key=lambda g: g[1] - g[0]) if gaps else None


def score(rows, ins: Optional[Tuple[int, int]]) -> Tuple[int, int, str, str]:
    """One-label-per-base rows of one sequence -> (bases masked, bases SINE, top family, its label) within ins
    (1-based inclusive), or across the whole sequence when ins is None."""
    masked = sine = 0
    fam_bp: Counter = Counter()
    labels = {}
    for _s, a, b, fam, lab in rows:
        lo, hi = (a, b) if ins is None else (max(a, ins[0] - 1), min(b, ins[1]))
        if hi <= lo:
            continue
        masked += hi - lo
        if c.top_class(lab) == "SINE":
            sine += hi - lo
        fam_bp[fam] += hi - lo
        labels[fam] = lab
    top = fam_bp.most_common(1)[0][0] if fam_bp else ""
    return masked, sine, top, labels.get(top, "")


def main(argv=None) -> None:
    args = parse_args(argv)
    if not args.fasta.exists():
        c.stop(f"{args.fasta} not found")
    libs = {v: c.library_files(v)[2] for v in args.versions}
    out_dir = args.scratch / "comparisons" / "fhl2b"
    targets = [out_dir / "fhl2b_insertions.tsv"] + [out_dir / f"fhl2b_{v}.tsv" for v in args.versions]
    existing = [t for t in targets if t.exists() and t.name != "fhl2b_insertions.tsv"]
    if existing:
        c.stop(f"{existing[0]} exists; results are never overwritten")
    work = args.scratch / "fhl2b"
    recs = read_records(args.fasta)
    plus = [n for n, r in recs.items() if r["status"] == "+"]
    minus = [n for n, r in recs.items() if r["status"] == "-"]
    print(f"fhl2b (Santos et al. 2014): {len(recs)} sequences, {len(plus)} carriers of the AFC-SINE, {len(minus)} not; "
          f"libraries: {', '.join(args.versions)}")
    bl = c.container(args.sif, "blastn", "-query", str(work / "carriers.fa"), "-subject", str(work / "noncarriers.fa"),
                     "-evalue", "1e-10", "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send",
                     "-out", str(work / "carriers_vs_noncarriers.tsv"))
    c.run(bl, False, work / "blastn.log")
    for v in args.versions:
        c.run(c.container(args.sif, "RepeatMasker", "-lib", str(libs[v]), "-engine", "rmblast", "-pa", "2", "-no_is",
                          "-nolow", "-dir", str(work / v), str(work / v / "fhl2b.fa")), False, work / v / "repeatmasker.log")
    if not args.go:
        print("dry run: nothing was run or written. Add --go to test.")
        return

    work.mkdir(parents=True, exist_ok=True)
    for fname, names in (("carriers.fa", plus), ("noncarriers.fa", minus), ("all.fa", list(recs))):
        if not (work / fname).exists():
            with open(work / fname, "x") as out:
                for n in names:
                    out.write(f">{n}\n{recs[n]['seq']}\n")
    if not (work / "carriers_vs_noncarriers.tsv").exists():
        c.run(bl, True, work / "blastn.log")
    covered = defaultdict(list)
    for line in open(work / "carriers_vs_noncarriers.tsv"):
        f = line.split("\t")
        covered[f[0]].append((int(f[4]), int(f[5])))
    ins = {n: insertion(len(recs[n]["seq"]), covered.get(n, []), args.min_insertion) for n in plus}
    out_dir.mkdir(parents=True, exist_ok=True)
    if not targets[0].exists():
        c.write_tsv(targets[0], ["accession", "species", "length", "insertion_start", "insertion_end", "insertion_length"],
                    [[n, recs[n]["species"], len(recs[n]["seq"]), *(ins[n] if ins[n] else ("", "")),
                      (ins[n][1] - ins[n][0] + 1) if ins[n] else ""] for n in plus])
    print("insertions found: " + ", ".join(f"{n} {ins[n][0]}-{ins[n][1]} ({ins[n][1] - ins[n][0] + 1} bp)" if ins[n]
                                           else f"{n} none" for n in plus))
    for v, target in zip(args.versions, targets[1:]):
        vdir = work / v
        vdir.mkdir(exist_ok=True)
        fa = vdir / "fhl2b.fa"
        if not fa.exists():
            c.copy_new(work / "all.fa", fa)
        c.run(c.container(args.sif, "RepeatMasker", "-lib", str(libs[v]), "-engine", "rmblast", "-pa", "2", "-no_is",
                          "-nolow", "-dir", str(vdir), str(fa)), True, vdir / "repeatmasker.log")
        out = vdir / "fhl2b.fa.out"
        hits = [(h.query, h.begin - 1, h.end, h.repeat, h.label, h.score) for h in c.parse_out(out)] if out.exists() else []
        by_seq = defaultdict(list)
        for r in la.one_label_per_base(hits):
            by_seq[r[0]].append(r)
        rows, good, sine_minus = [], 0, 0
        for n, r in recs.items():
            if r["status"] == "+":
                i = ins[n]
                m, s, top, lab = score(by_seq.get(n, []), i)
                length = (i[1] - i[0] + 1) if i else 0
                ok = bool(i) and s >= 0.8 * length
                good += ok
                rows.append([n, r["species"], "+", f"{i[0]}-{i[1]}" if i else "", length, m, s, top, lab, "yes" if ok else "no"])
            else:
                m, s, top, lab = score(by_seq.get(n, []), None)
                sine_minus += s > 0
                rows.append([n, r["species"], "-", "", "", m, s, top, lab, "yes" if s == 0 else "no"])
        c.write_tsv(target, ["accession", "species", "status", "insertion", "insertion_bp", "masked_bp", "sine_bp",
                             "top_family", "top_label", "as_expected"], rows)
        tops = Counter(f"{r[7]} ({r[8]})" for r in rows if r[2] == "+" and r[7])
        print(f"\n{v}: carriers with the insertion at least 80% SINE: {good} of {len(plus)}; non-carriers with any SINE: "
              f"{sine_minus} of {len(minus)}")
        for fam, k in tops.most_common(3):
            print(f"  in {k} carriers the insertion is mostly {fam}")
    print("tables: " + "\n        ".join(str(t) for t in targets))


if __name__ == "__main__":
    main()
