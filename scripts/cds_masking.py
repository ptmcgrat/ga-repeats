#!/usr/bin/env python3
"""How much coding sequence does the library mask, against production masking of the same genes? (question 2; read-only)

The specification asks how much coding sequence the final library may mask before it is accepted (section 7); no
published threshold exists. This compares, on a reference genome (default fAstCal1.2, whose RefSeq annotation and
Ensembl soft-masking fetch_reference.py and fetch_ensembl.py keep in its scratch folder), the coding sequence masked
by:
  - the library: --bed-version's masking of the assembly, its families split into tagged gene-derived families (the
    tags of --version: names ending _hostgene-<CATEGORY>, gene_filter.py), simple repeats and low complexity, and
    untagged families by class group;
  - Ensembl's soft-masking (lower-case bases; names mapped to RefSeq's as ensembl_masking.py maps them);
  - NCBI's own RepeatMasker run (ncbi_rm.out.gz), where NCBI provides it (it provides none for fAstCal1.2).
Genes are the annotation's CDS, merged across each gene's transcripts; genes whose product names a transposon protein
are left out (gene_overlap.py's TE_PRODUCT), and the rest are split into named genes and uncharacterized gene models
(mostly built from transposons). Each masked base of the library keeps one label (its highest-scoring annotation).
Production masking is not free of gene masking either (Ensembl's repeat library may itself hold gene-derived
families): it is a like-for-like reference point, not the truth.

Usage (from the repository root):
  python scripts/cds_masking.py --version RI_v34 --bed-version RI_v33          # dry run
  python scripts/cds_masking.py --version RI_v34 --bed-version RI_v33 --go
Writes, never overwriting, <scratch>/comparisons/cds/<version>_<assembly>.tsv (source, gene kind, category, masked bp,
CDS bp, percent) and prints the comparison.
"""
import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Callable, Dict, List, Optional, Set, Tuple

sys.dont_write_bytecode = True  # keep __pycache__ out of the repository
sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import ensembl_masking as em  # noqa: E402
import fetch_ensembl as fe  # noqa: E402
import gene_overlap as go  # noqa: E402
import label_agreement as la  # noqa: E402
import label_evidence as lev  # noqa: E402

KINDS = ("named", "uncharacterized")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="the library whose gene tags are used, e.g. RI_v34")
    parser.add_argument("--bed-version", help="the version whose masking of --assembly is read (default: --version)")
    parser.add_argument("--assembly", default="AC_fAstCal1_2", help="a reference genome")
    c.add_common_args(parser)
    return parser.parse_args(argv)


def gene_kind(v: dict) -> str:
    return "named" if v["product"] and not go.UNCHARACTERIZED.search(v["product"]) else "uncharacterized"


def cds_bp(v: dict) -> int:
    return sum(e - s for spans in v["spans"].values() for s, e in spans)


def category_of(tagged: Set[str]) -> Callable[[str, str], str]:
    """A family name and label -> its category: tagged, simple / low complexity, or untagged <class group>."""
    def category(fam: str, lab: str) -> str:
        if lev.bare(fam)[0] in tagged:
            return "tagged (gene-derived)"
        if c.top_class(lab) in ("Simple_repeat", "Low_complexity"):
            return "simple / low complexity"
        return "untagged " + la.group(lab)
    return category


def measure(genes: Dict[str, dict], rows: List[tuple], split: Optional[Callable[[str, str], str]] = None):
    """CDS bases masked by kind of gene (and by split(family, label) if given), and genes half or more masked."""
    index = go.index_rows(rows)
    bp: Dict[str, Counter] = defaultdict(Counter)
    half: Counter = Counter()
    for v in genes.values():
        k, n, m = gene_kind(v), cds_bp(v), 0
        for _s, _a, _b, fam, lab, x in go.overlaps(v["spans"], index):
            m += x
            bp[k][split(fam, lab) if split else "masked"] += x
        if n and 2 * m >= n:
            half[k] += 1
    return bp, half


def main(argv=None) -> None:
    args = parse_args(argv)
    bed_version = args.bed_version or args.version
    if not c.is_reference(args.assembly):
        c.stop(f"{args.assembly} is not a reference genome (references/reference_genomes.tsv)")
    folder = c.reference_folder(args.assembly)
    annotation, report, soft = folder / "annotation.gff.gz", folder / "assembly_report.txt", folder / fe.LOCAL
    bed = c.version_folder(bed_version) / "masked" / args.assembly / f"{args.assembly}.bed"
    for f in (annotation, report, soft, bed):
        if not f.exists():
            c.stop(f"{f} not found")
    _, _, library = c.library_files(args.version)
    rm = folder / "ncbi_rm.out.gz"
    target = args.scratch / "comparisons" / "cds" / f"{args.version}_{args.assembly}.tsv"
    if target.exists():
        c.stop(f"{target} exists; results are never overwritten")
    print(f"{args.assembly}: coding sequence masked by {bed_version} (tags of {args.version}), Ensembl's soft-masking"
          + (" and NCBI's RepeatMasker run" if rm.exists() else " (no NCBI RepeatMasker run in the folder)"))
    if not args.go:
        print("dry run: nothing was read or written. Add --go to compare.")
        return

    tagged = {lev.bare(f.family)[0] for f in c.read_families(library) if lev.bare(f.family)[1]}
    with c.open_text(annotation) as handle:
        genes = {g: v for g, v in go.read_cds(handle).items() if not v["te_like"]}
    size, count = Counter(), Counter()
    for v in genes.values():
        size[gene_kind(v)] += cds_bp(v)
        count[gene_kind(v)] += 1
    if not all(size[k] for k in KINDS):
        c.stop(f"the annotation has no {' or '.join(k for k in KINDS if not size[k])} genes with CDS: {annotation}")
    print(f"{len(genes):,} genes without transposon products: named {count['named']:,} ({size['named'] / 1e6:.1f} Mb of CDS), "
          f"uncharacterized {count['uncharacterized']:,} ({size['uncharacterized'] / 1e6:.1f} Mb); {len(tagged):,} tagged families",
          flush=True)

    sources = {}
    print(f"reading {bed_version}'s masking ...", flush=True)
    sources[f"{bed_version} (ours)"] = measure(genes, la.one_label_per_base(la.read_labelled_bed(bed)), category_of(tagged))
    print("reading Ensembl's soft-masked genome ...", flush=True)
    ncbi_len = c.fasta_lengths(c.genome_path(args.assembly, c.panel_accession(args.assembly)))
    ens: Dict[str, List[Tuple[int, int]]] = {}
    ens_len: Dict[str, int] = {}
    with c.open_text(soft) as handle:
        for name, length, runs in em.softmasked_intervals(handle):
            ens[name], ens_len[name] = runs, length
    with c.open_text(report) as handle:
        mapping, unmapped = em.map_names(ens_len, em.report_aliases(handle), ncbi_len)
    if unmapped:
        print(f"  Ensembl sequences not mapped: {len(unmapped)} ({', '.join(unmapped[:5])})")
    sources["Ensembl soft-masking"] = measure(genes, [(mapping[n], a, b, "Ensembl", "masked")
                                                      for n, runs in ens.items() if n in mapping for a, b in runs])
    del ens
    if rm.exists():
        merged = c.merge_by_sequence((h.query, h.begin - 1, h.end) for h in c.parse_out(rm))
        sources["NCBI RepeatMasker"] = measure(genes, [(s, a, b, "NCBI", "masked") for s, spans in merged.items() for a, b in spans])

    out = []
    print(f"\n{'masked by':26s} {'all CDS':>8s} {'named':>8s} {'uncharact.':>10s}   genes half or more masked: named, uncharacterized")
    for src, (bp, half) in sources.items():
        t = {k: sum(bp[k].values()) for k in KINDS}
        print(f"{src:26s} {100 * sum(t.values()) / sum(size.values()):7.2f}% {100 * t['named'] / size['named']:7.2f}% "
              f"{100 * t['uncharacterized'] / size['uncharacterized']:9.2f}%   {half['named']:,}, {half['uncharacterized']:,}")
        for k in KINDS:
            out.append([src, k, "all", t[k], size[k], f"{100 * t[k] / size[k]:.2f}", half[k]])
            for cat, n in sorted(bp[k].items()):
                if cat != "masked":
                    out.append([src, k, cat, n, size[k], f"{100 * n / size[k]:.2f}", ""])
    bp, _ = sources[f"{bed_version} (ours)"]
    print(f"\n{bed_version}, by kind of family (% of the CDS of each kind of gene):")
    for cat in sorted(set(bp["named"]) | set(bp["uncharacterized"]), key=lambda k: -bp["named"][k]):
        print(f"  {cat:26s} named {100 * bp['named'][cat] / size['named']:5.2f}%   uncharacterized "
              f"{100 * bp['uncharacterized'][cat] / size['uncharacterized']:5.2f}%")
    target.parent.mkdir(parents=True, exist_ok=True)
    c.write_tsv(target, ["source", "gene_kind", "category", "masked_bp", "cds_bp", "percent", "genes_half_masked"], out)
    print(f"table: {target}")


if __name__ == "__main__":
    main()
