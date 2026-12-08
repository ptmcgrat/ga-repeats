#!/usr/bin/env python3
"""The evidence behind each family's label: protein domains, curated homology, manual curation (question 2; read-only).

For every family of --version, three kinds of evidence for its class (compared as label_agreement.group() groups them):
  protein   TEsorter's classification by protein domains (tesorter_check.py): agrees, disagrees, a mixture (domains of
            two orders), or none (no domain found: SINEs, MITEs, solo LTRs, fragments)
  curated   its best match in the full Repbase (repbase_match.py), counted by the 80-80-80 rule (Wicker et al. 2007):
            at least --min-identity % identity (100 minus RepeatMasker's divergence; default 80) over at least
            --min-coverage of the family (default 0.80): agrees or disagrees; a weaker match is 'partial', not counted
  manual    a row of a curation table applied to the version or to an ancestor of it (apply_curation.py; a later
            decision on a family replaces an earlier one)
and a verdict:
  manual           changed by hand (relabelled, cut or dropped)
  manual, kept     reviewed by hand and left as it was (a 'leave' accepted, or a proposal rejected)
  supported        protein or curated evidence agrees, and none disagrees
  conflicting      one kind agrees and another disagrees
  contradicted     evidence disagrees and none agrees
  no evidence      neither protein nor curated evidence says anything
  Unknown          the family is labelled Unknown (the evidence's class, if any, is shown)
A family tagged as gene-derived (gene_filter.py: <family>_hostgene-<CATEGORY>) is the same family: its evidence is
looked up under its untagged name, and the tag is given in the gene_tag column. --evidence-version takes the TEsorter
and Repbase tables from another version holding the same families (the untagged library the tagged one was made
from), so a tagged library need not be searched again. --into-library also stores the table in the version's own
library folder, as <version>-label_evidence.tsv (once; it goes into the manifest with its checksum).
Repbase entries in a version (Repbase_...) are curated by definition, also when they are in --bed-version's library but
not in --version's (RI_v27 is RI_v26 plus the Repbase subset). With --bed-version (a masking by a version holding these
families, e.g. RI_v27's of fAstCal1.2), every count is also given in masked bases, one label per base; the families
without protein domains are summarised on their own, their partial Repbase matches split by whether the match names
the same class as the family's (a weaker signal than the 80-80-80 rule).

Usage (from the repository root):
  python scripts/label_evidence.py --version RI_v26 --bed-version RI_v27 --assembly AC_fAstCal1_2          # dry run
  ... --go
  python scripts/label_evidence.py --version RI_v34 --evidence-version RI_v32 --bed-version RI_v33 --into-library --go
Inputs: <scratch>/comparisons/tesorter/<version>_families.tsv and <scratch>/comparisons/repbase/<version>_best_match.tsv.
Writes, never overwriting, <scratch>/comparisons/label_evidence/<version>_label_evidence.tsv (one row per family).
"""
import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, Optional, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--min-identity", type=float, default=80.0)
    parser.add_argument("--min-coverage", type=float, default=0.80)
    parser.add_argument("--bed-version", help="weight by this version's masking of --assembly")
    parser.add_argument("--assembly", default="AC_fAstCal1_2")
    parser.add_argument("--evidence-version", help="take the TEsorter and Repbase tables from this version (same families)")
    parser.add_argument("--into-library", action="store_true", help="also store the table in the version's library folder")
    c.add_common_args(parser)
    return parser.parse_args(argv)


TAG = re.compile(r"_hostgene-([A-Z]+)$")


def bare(name: str) -> Tuple[str, str]:
    """A family name -> (its untagged name, its gene tag or '')."""
    m = TAG.search(name)
    return (name[:m.start()], m.group(1)) if m else (name, "")


def protein_evidence(row: Optional[dict]) -> Tuple[str, str]:
    """A tesorter_check.py row -> (kind, TEsorter's group)."""
    if not row or not row.get("ts_order"):
        return "none", ""
    g = row["ts_group"]
    if g == "mixture":
        return "mixture", g
    if row["group"] == "Unknown":
        return "classifies Unknown", g
    return ("agrees" if row["agrees"] == "yes" else "disagrees"), g


def curated_evidence(row: Optional[dict], own: str, min_identity: float, min_coverage: float) -> Tuple[str, str]:
    """A repbase_match.py row -> (kind, the Repbase entry's group)."""
    if not row or not row.get("repbase_entry"):
        return "none", ""
    g = la.group(row["repbase_label"])
    if 100 - float(row["divergence"]) < min_identity or float(row["coverage_of_family"]) < min_coverage:
        return "partial", g
    if own == "Unknown":
        return "classifies Unknown", g
    return ("agrees" if g == own else "disagrees"), g


def domainless_kind(curated: str, own: str, curated_group: str) -> str:
    """The curated evidence of a family without protein domains, a partial match split by the class it names."""
    if curated != "partial":
        return curated
    if own == "Unknown":
        return "partial (Unknown family)"
    return "partial, same class" if curated_group == own else "partial, another class"


def verdict(own: str, protein: str, curated: str, manual: str) -> str:
    """manual: '' (not reviewed), 'kept' (reviewed, unchanged) or the action taken."""
    if manual == "kept":
        return "manual, kept"
    if manual:
        return "manual"
    if own == "Unknown":
        return "Unknown"
    kinds = {protein, curated}
    if "agrees" in kinds and "disagrees" in kinds:
        return "conflicting"
    if "disagrees" in kinds:
        return "contradicted"
    if "agrees" in kinds:
        return "supported"
    return "no evidence"


def main(argv=None) -> None:
    args = parse_args(argv)
    _, _, library = c.library_files(args.version)
    ev = args.evidence_version or args.version
    tes = args.scratch / "comparisons" / "tesorter" / f"{ev}_families.tsv"
    rep = args.scratch / "comparisons" / "repbase" / f"{ev}_best_match.tsv"
    for f in (tes, rep):
        if not f.exists():
            c.stop(f"{f} not found (run {'tesorter_check.py' if f == tes else 'repbase_match.py'} --version {ev})")
    stored = c.version_folder(args.version) / "library" / f"{args.version}-label_evidence.tsv"
    if args.into_library and stored.exists():
        c.stop(f"{stored} exists; a version folder's files are never replaced")
    bed = None
    if args.bed_version:
        bed = c.version_folder(args.bed_version) / "masked" / args.assembly / f"{args.assembly}.bed"
        if not bed.exists():
            c.stop(f"{bed} not found")
    target = args.scratch / "comparisons" / "label_evidence" / f"{args.version}_label_evidence.tsv"
    if target.exists():
        c.stop(f"{target} exists; results are never overwritten")
    print(f"{args.version}: the evidence for each label" + (f" (TEsorter and Repbase tables of {ev})" if ev != args.version else "")
          + f" (protein: TEsorter; curated: the full Repbase at >= "
          f"{args.min_identity:g}% over >= {100 * args.min_coverage:.0f}% of the family; manual: a curation table)"
          + (f"; weighted by {args.bed_version}'s masking of {args.assembly}" if bed else ""))
    if not args.go:
        print("dry run: nothing was read or written. Add --go to gather.")
        return

    tes_rows = {r["family"]: r for r in csv.DictReader(open(tes), delimiter="\t")}
    rep_rows = {r["family"].split("#")[0]: r for r in csv.DictReader(open(rep), delimiter="\t")}
    manual: Dict[str, str] = {}
    for fam, r in c.curation_decisions(args.version).items():
        decision = r.get("decision", "").strip().lower()
        if decision == "accept" and r["action"] in ("relabel", "cut", "drop"):
            manual[fam] = r["action"]
        elif decision in ("accept", "reject"):
            manual[fam] = "kept"
    rows, verdicts = [], {}
    for f in c.read_families(library):
        own = la.group(f.label)
        base, tag = bare(f.family)
        if base.startswith("Repbase_"):
            p, pg, q, qg, v = "-", "", "curated entry", own, "supported"
        else:
            p, pg = protein_evidence(tes_rows.get(base))
            q, qg = curated_evidence(rep_rows.get(base), own, args.min_identity, args.min_coverage)
            v = verdict(own, p, q, manual.get(base, ""))
        r = rep_rows.get(base, {})
        verdicts[base] = (v, p)
        rows.append([f.family, f.label, own, c.origin(f.name), f.length, p, pg, q, qg, r.get("repbase_entry", ""),
                     r.get("repbase_species", ""), r.get("divergence", ""), r.get("coverage_of_family", ""),
                     manual.get(base, ""), v, tag])
    target.parent.mkdir(parents=True, exist_ok=True)
    c.write_tsv(target, ["family", "label", "group", "origin", "length", "protein", "protein_group", "curated",
                         "curated_group", "repbase_entry", "repbase_species", "divergence", "coverage_of_family",
                         "manual", "verdict", "gene_tag"], rows)
    by_v = Counter(r[14] for r in rows)
    print(f"\n{len(rows):,} families, by verdict: " + ", ".join(f"{k} {n:,}" for k, n in by_v.most_common()))
    nod = [r for r in rows if r[5] == "none"]
    print(f"families without protein domains: {len(nod):,}; their curated evidence: "
          + ", ".join(f"{k} {n:,}" for k, n in Counter(r[7] for r in nod).most_common()))
    if bed:
        bp_v, bp_nod = Counter(), Counter()
        cur = {bare(r[0])[0]: domainless_kind(r[7], r[2], r[8]) for r in rows}
        for _s, a, b, fam, lab in la.one_label_per_base(la.read_labelled_bed(bed)):
            fam = bare(fam)[0]
            if fam in verdicts:
                v, p = verdicts[fam]
                bp_v[v] += b - a
                if p == "none":
                    bp_nod[cur[fam]] += b - a
            elif fam.startswith("Repbase_"):
                bp_v["supported (Repbase entry)"] += b - a
            else:
                bp_v["simple repeat or other"] += b - a
        total = sum(bp_v.values())
        print(f"masked bases ({args.bed_version} on {args.assembly}, {total / 1e6:.1f} Mb), by verdict:")
        for k, n in bp_v.most_common():
            print(f"  {k:24s} {n / 1e6:8.2f} Mb  {100 * n / total:5.1f}%")
        nod_total = sum(bp_nod.values())
        print(f"  of which in families without protein domains ({nod_total / 1e6:.1f} Mb), by curated evidence:")
        for k, n in bp_nod.most_common():
            print(f"    {k:22s} {n / 1e6:8.2f} Mb  {100 * n / nod_total if nod_total else 0:5.1f}%")
    tagged = sum(1 for r in rows if r[15])
    if tagged:
        print(f"gene-derived (tagged) families: {tagged:,}")
    if args.into_library:
        c.copy_new(target, stored)
        print(f"stored with the library: {stored}")
    print(f"table: {target}")


if __name__ == "__main__":
    main()
