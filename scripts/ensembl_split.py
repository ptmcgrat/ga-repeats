#!/usr/bin/env python3
"""Where a version's masking and Ensembl's disagree: at the edges of the same repeats, or as whole stretches (question 2).

Our masking and Ensembl's soft-masking of fAstCal1.2 agree on about 91% of each other's masked bases (findings B15, B21).
Each base masked by one pipeline only belongs to a stretch, and each stretch is
  edge    touching the other pipeline's masking: the same repeat, ending a few bases elsewhere
  near    not touching it, but within --near bp of it (default 10): most likely the same repeat
  whole   farther than that: a repeat one pipeline masks and the other does not touch
counted in both directions (Ensembl only, ours only) and by length. For the whole stretches:
  ours only      the classes and families that made them (one label per base, as the other comparisons count)
  Ensembl only   their GC content and the DUST triplet score (Morgulis et al. 2006: over each 64 bp window, the sum
                 over triplets of c(c-1)/2 divided by the number of triplets minus one; the highest window counts),
                 beside the same measures for two references from the same genome: our simple-repeat and
                 low-complexity matches, and random unmasked stretches of the same lengths. No threshold is applied:
                 the three distributions are shown side by side.

Usage (from the repository root):
  python scripts/ensembl_split.py --version RI_v23                  # dry run
  python scripts/ensembl_split.py --version RI_v23 --go
Writes, never overwriting, in <scratch>/comparisons/ensembl/: <version>_<assembly>_split.tsv (direction, kind, length
class: stretches and bases), _whole_ours.tsv (families of our whole stretches) and _whole_ensembl.tsv (Ensembl's whole
stretches with GC and score).
"""
import argparse
import bisect
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import ensembl_masking as em  # noqa: E402
import fetch_ensembl as fe  # noqa: E402
import label_agreement as la  # noqa: E402

LENGTHS = [(1, 10), (11, 50), (51, 200), (201, 1000), (1001, 10 ** 12)]
Interval = Tuple[int, int]                     # 0-based, half-open


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--assembly", default="AC_fAstCal1_2")
    parser.add_argument("--near", type=int, default=10)
    parser.add_argument("--references", type=int, default=2000, help="stretches drawn for each reference (default 2000)")
    parser.add_argument("--seed", type=int, default=1)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def merge(intervals) -> List[Interval]:
    out: List[List[int]] = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def subtract(a: List[Interval], b: List[Interval]) -> List[Interval]:
    """Merged intervals a minus merged intervals b."""
    out, j = [], 0
    for s, e in a:
        while j < len(b) and b[j][1] <= s:
            j += 1
        pos, k = s, j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > pos:
                out.append((pos, b[k][0]))
            pos = max(pos, b[k][1])
            k += 1
        if pos < e:
            out.append((pos, e))
    return out


def distance(iv: Interval, other: List[Interval], starts: List[int]) -> int:
    """Bases between iv and the nearest interval of other (0 if they touch)."""
    i = bisect.bisect_left(starts, iv[0])
    best = 10 ** 12
    for k in (i - 1, i):
        if 0 <= k < len(other):
            s, e = other[k]
            if e <= iv[0]:
                best = min(best, iv[0] - e)
            elif s >= iv[1]:
                best = min(best, s - iv[1])
            else:
                best = 0
    return best


def kinds(only: List[Interval], other: List[Interval], near: int) -> List[Tuple[int, int, str]]:
    """Stretches masked by one pipeline only -> (start, end, edge/near/whole) against the other's masking."""
    starts = [s for s, _ in other]
    out = []
    for iv in only:
        d = distance(iv, other, starts)
        out.append((iv[0], iv[1], "edge" if d == 0 else ("near" if d <= near else "whole")))
    return out


def length_class(n: int) -> str:
    for lo, hi in LENGTHS:
        if lo <= n <= hi:
            return f"{lo}-{hi}" if hi < 10 ** 12 else f">{lo - 1}"
    return "?"


def dust(seq: str, window: int = 64) -> float:
    """The highest DUST triplet score over windows of the sequence (Morgulis et al. 2006)."""
    seq = seq.upper()
    best = 0.0
    step = 16 if len(seq) > window else window
    for i in range(0, max(1, len(seq) - window + 1), step):
        w = seq[i:i + window]
        trip = Counter(w[k:k + 3] for k in range(len(w) - 2) if "N" not in w[k:k + 3])
        n = sum(trip.values())
        if n > 1:
            best = max(best, sum(v * (v - 1) / 2 for v in trip.values()) / (n - 1))
    return best


def gc(seq: str) -> float:
    acgt = sum(seq.upper().count(x) for x in "ACGT")
    return (seq.upper().count("G") + seq.upper().count("C")) / acgt if acgt else 0.0


def quantiles(values: List[float]) -> str:
    if not values:
        return "none"
    v = sorted(values)
    q = lambda p: v[min(len(v) - 1, int(p * (len(v) - 1)))]  # noqa: E731
    return f"10% {q(0.1):.2f}, median {q(0.5):.2f}, 90% {q(0.9):.2f} (n={len(v):,})"


def read_genome(path: Path) -> Dict[str, str]:
    seqs, name, parts = {}, None, []
    with c.open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def main(argv=None) -> None:
    args = parse_args(argv)
    if not c.is_reference(args.assembly):
        c.stop(f"{args.assembly} is not a reference genome: Ensembl's masking is fetched for references only")
    folder = c.reference_folder(args.assembly)
    soft, report = folder / fe.LOCAL, folder / "assembly_report.txt"
    bed = c.version_folder(args.version) / "masked" / args.assembly / f"{args.assembly}.bed"
    for f in (soft, report, bed):
        if not f.exists():
            c.stop(f"{f} not found")
    out_dir = args.scratch / "comparisons" / "ensembl"
    stem = f"{args.version}_{args.assembly}"
    targets = [out_dir / f"{stem}_split.tsv", out_dir / f"{stem}_whole_ours.tsv", out_dir / f"{stem}_whole_ensembl.tsv"]
    for t in targets:
        if t.exists():
            c.stop(f"{t} exists; results are never overwritten")
    print(f"{args.version} on {args.assembly}: disagreement with Ensembl's soft-masking split into edge, near (within "
          f"{args.near} bp) and whole stretches")
    if not args.go:
        print("dry run: nothing was read or written. Add --go to split.")
        return

    print("reading Ensembl's soft-masked genome and our masking ...", flush=True)
    ens, ens_len = {}, {}
    with c.open_text(soft) as handle:
        for name, length, runs in em.softmasked_intervals(handle):
            ens[name], ens_len[name] = runs, length
    genome = c.genome_path(args.assembly, c.panel_accession(args.assembly))
    ncbi_len = c.fasta_lengths(genome)
    with c.open_text(report) as handle:
        aliases = em.report_aliases(handle)
    mapping, _unmapped = em.map_names(ens_len, aliases, ncbi_len)
    E = {mapping[n]: merge(runs) for n, runs in ens.items() if n in mapping}
    rows = la.read_labelled_bed(bed)
    O: Dict[str, List[Interval]] = defaultdict(list)
    for r in rows:
        O[r[0]].append((r[1], r[2]))
    O = {k: merge(v) for k, v in O.items()}
    labelled = defaultdict(list)
    for seq, a, b, fam, lab in la.one_label_per_base(rows):
        labelled[seq].append((a, b, fam, lab))

    tally: Counter = Counter()
    whole_ours, whole_ens = [], []
    for seq in E:
        e, o = E[seq], O.get(seq, [])
        for direction, only, other in (("Ensembl only", subtract(e, o), o), ("ours only", subtract(o, e), e)):
            for a, b, kind in kinds(only, other, args.near):
                tally[(direction, kind, length_class(b - a))] += 1
                tally[(direction, kind, "bp " + length_class(b - a))] += b - a
                if kind == "whole":
                    (whole_ens if direction == "Ensembl only" else whole_ours).append((seq, a, b))
    fam_bp: Counter = Counter()
    cls_bp: Counter = Counter()
    by_seq = defaultdict(list)
    for seq, a, b in whole_ours:
        by_seq[seq].append((a, b))
    for seq, ivs in by_seq.items():
        lab_rows = labelled.get(seq, [])
        starts = [r[0] for r in lab_rows]
        for a, b in ivs:
            i = max(0, bisect.bisect_right(starts, a) - 1)
            while i < len(lab_rows) and lab_rows[i][0] < b:
                s, e, fam, lab = lab_rows[i]
                ov = min(b, e) - max(a, s)
                if ov > 0:
                    fam_bp[(fam, lab)] += ov
                    cls_bp[la.group(lab)] += ov
                i += 1

    print("reading the genome for the sequence measures ...", flush=True)
    seqs = read_genome(genome)
    ens_rows = []
    for seq, a, b in whole_ens:
        s = seqs[seq][a:b]
        ens_rows.append([seq, a, b, b - a, f"{gc(s):.3f}", f"{dust(s):.2f}"])
    rng = random.Random(args.seed)
    simple = [(seq, a, b) for seq, items in labelled.items() for a, b, _f, lab in items
              if c.top_class(lab) in ("Simple_repeat", "Low_complexity")]
    simple = rng.sample(simple, min(args.references, len(simple)))
    lengths = [r[3] for r in ens_rows] or [100]
    names = [n for n in E if n in seqs]
    weights = [len(seqs[n]) for n in names]
    e_starts = {n: [a for a, _ in E[n]] for n in names}
    o_starts = {n: [a for a, _ in O.get(n, [])] for n in names}
    random_ref, tries = [], 0
    while len(random_ref) < args.references and tries < 50 * args.references and names:
        tries += 1
        n = rng.choices(names, weights)[0]
        L = rng.choice(lengths)
        if len(seqs[n]) <= L:
            continue
        a = rng.randrange(0, len(seqs[n]) - L)
        if "N" in seqs[n][a:a + L].upper():
            continue
        iv = (a, a + L)
        if distance(iv, E[n], e_starts[n]) == 0 or distance(iv, O.get(n, []), o_starts[n]) == 0:
            continue
        random_ref.append(seqs[n][a:a + L])

    out_dir.mkdir(parents=True, exist_ok=True)
    classes = [length_class(lo) for lo, _ in LENGTHS]
    split_rows = []
    for direction in ("Ensembl only", "ours only"):
        for kind in ("edge", "near", "whole"):
            for lc in classes:
                split_rows.append([direction, kind, lc, tally[(direction, kind, lc)], tally[(direction, kind, "bp " + lc)]])
    c.write_tsv(targets[0], ["direction", "kind", "length", "stretches", "bp"], split_rows)
    c.write_tsv(targets[1], ["family", "label", "bp"], [[f, lab, n] for (f, lab), n in fam_bp.most_common()])
    c.write_tsv(targets[2], ["chrom", "start", "end", "length", "gc", "dust"], ens_rows)

    print(f"\n{args.version} against Ensembl on {args.assembly} ({len(E):,} sequences)")
    for direction in ("Ensembl only", "ours only"):
        total = sum(tally[(direction, k, "bp " + lc)] for k in ("edge", "near", "whole") for lc in classes)
        print(f"{direction}: {total / 1e6:.2f} Mb")
        for kind in ("edge", "near", "whole"):
            bp = sum(tally[(direction, kind, "bp " + lc)] for lc in classes)
            n = sum(tally[(direction, kind, lc)] for lc in classes)
            by_len = ", ".join(f"{lc} {tally[(direction, kind, 'bp ' + lc)] / 1e6:.2f}" for lc in classes)
            print(f"  {kind:5s} {bp / 1e6:7.2f} Mb ({100 * bp / total if total else 0:4.1f}%) in {n:,} stretches; Mb by length: {by_len}")
    print("our whole stretches by class: " + ", ".join(f"{k} {v / 1e6:.2f} Mb" for k, v in cls_bp.most_common()))
    print("  families making most of them:")
    for (f, lab), n in fam_bp.most_common(8):
        print(f"    {f:42s} {lab:20s} {n / 1e3:8.1f} kb")
    print("Ensembl's whole stretches beside two references (GC; highest DUST window score):")
    print(f"  Ensembl only, whole   GC {quantiles([float(r[4]) for r in ens_rows])}")
    print(f"                        DUST {quantiles([float(r[5]) for r in ens_rows])}")
    print(f"  our simple repeats    DUST {quantiles([dust(seqs[s][a:b]) for s, a, b in simple])}")
    print(f"  random unmasked       DUST {quantiles([dust(x) for x in random_ref])}")
    print("tables: " + "\n        ".join(str(t) for t in targets))


if __name__ == "__main__":
    main()
