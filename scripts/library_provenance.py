#!/usr/bin/env python3
"""Where the library's families were found: the discovery table (question 1; read-only).

The merged library (merge_libraries.py) clustered the seven ecogroup builds' families; its cluster_table.tsv records,
for every source family, its cluster and the cluster's representative. Each family of --version descends from one
merged family, found along the version's lineage (repaired, curated, tagged: the name stays; a piece the repair kept,
<family>_cut<s>-<e>, descends from <family>; a gene tag, _hostgene-<CATEGORY>, is set aside), and so from the builds
that contributed a member to it. Entries added from outside the builds (the Repbase subset, Repbase_SINE_AFC) are
counted by the file they were added from (the combine records along the lineage).

Tables:
  by build    for each build (its assembly and ecogroup): its families in the merge (RepeatModeler's, as members),
              the families of --version holding one of them, how many of those only this build found (by class,
              --version's labels), the families named after this build (representatives) and how many are tagged
  by sharing  the families of --version by the number of builds that found them (1 to 7), by class
  families    one row per family of --version: class, the builds that found it, how many, its own build, its tag
"Found only in one build" describes RepeatModeler's discovery: each build samples its genome at random, so a low-copy
family present in all seven genomes can be found in one build only, and assemblies differ. It is not evidence that a
family is specific to an ecogroup: that needs every panel genome masked (the distribution table, proposed for later).
With --bed-version, the masked bases of --assembly (one genome: the benchmark's) by the same groups.

Usage (from the repository root):
  python scripts/library_provenance.py --version RI_v33                                          # dry run
  python scripts/library_provenance.py --version RI_v33 --bed-version RI_v33 --assembly AC_fAstCal1_2 --go
Writes, never overwriting, <scratch>/comparisons/provenance/<version>_by_build.tsv, _by_sharing.tsv, _families.tsv.
"""
import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402

# The seven build assemblies, one per ecogroup (specification section 6, 2026-11-25).
BUILD_ECOGROUP = {"MZ_NMK2024a": "mbuna", "AC_SAMEA123396441": "generalist", "CV_CV1m": "utaka",
                  "DT_SAMEA123396444": "diplotaxodon", "MC_MC3m": "shallow benthic", "RC_005m": "rhamphochromis",
                  "YH_YH1m": "deep benthic"}
TAG = re.compile(r"_hostgene-([A-Z]+)$")
PIECE = re.compile(r"_cut\d+-\d+$")
CLASSES = ("DNA", "LINE", "LTR", "SINE", "Other", "Unknown")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="the library to describe, e.g. RI_v33")
    parser.add_argument("--bed-version", help="weight by this version's masking of --assembly")
    parser.add_argument("--assembly", default="AC_fAstCal1_2")
    c.add_common_args(parser)
    return parser.parse_args(argv)


def build_of(name: str) -> Optional[str]:
    """A family name -> the build assembly it is named after (the longest matching prefix), or None."""
    hits = [b for b in BUILD_ECOGROUP if name.startswith(b + "_")]
    return max(hits, key=len) if hits else None


def parent_of(name: str) -> Tuple[str, str]:
    """A family name -> (the merged family it descends from, its gene tag or '')."""
    m = TAG.search(name)
    tag = m.group(1) if m else ""
    base = name[:m.start()] if m else name
    return PIECE.sub("", base), tag


def read_clusters(table: Path) -> Tuple[Dict[str, Set[str]], Counter]:
    """cluster_table.tsv -> (representative's family name -> the builds of its cluster's members, members per build)."""
    members: Dict[str, List[str]] = defaultdict(list)
    rep_of: Dict[str, str] = {}
    per_build: Counter = Counter()
    with open(table, newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            fam = r["family"].split("#")[0]
            members[r["cluster"]].append(fam)
            per_build[build_of(fam) or "?"] += 1
            if r["representative"] == "yes":
                rep_of[r["cluster"]] = fam
    builds = {rep_of[k]: {build_of(m) or "?" for m in ms} for k, ms in members.items() if k in rep_of}
    return builds, per_build


def added_sources(version: str) -> Dict[str, str]:
    """Family name -> the file it was added from, for every combine record along the lineage."""
    out: Dict[str, str] = {}
    for v in c.lineage(version):
        rec_file = c.version_folder(v) / "library" / "combine_record.json"
        if not rec_file.exists():
            continue
        rec = json.loads(rec_file.read_text())
        files = [a["library"] for a in rec.get("added", [])] or ([rec["added_library"]] if rec.get("added_library") else [])
        for f in files:
            p = Path(f)
            if p.exists():
                for line in open(p):
                    if line.startswith(">"):
                        out.setdefault(line[1:].split()[0].split("#")[0], p.stem)
    return out


def summarise(families: List[Tuple[str, str]], cluster_builds: Dict[str, Set[str]], added: Dict[str, str]):
    """(name, label) of every family -> per-family rows and the counts the tables need."""
    rows = []
    for name, label in families:
        parent, tag = parent_of(name)
        group = la.group(label)
        if parent in cluster_builds:
            builds = sorted(b for b in cluster_builds[parent] if b != "?")
            rows.append({"family": name, "class": group, "builds": builds, "n_builds": len(builds),
                         "own_build": build_of(parent) or "", "tag": tag, "source": "builds"})
        else:
            rows.append({"family": name, "class": group, "builds": [], "n_builds": 0, "own_build": "",
                         "tag": tag, "source": added.get(parent, "added (source not found)" if parent.startswith("Repbase_")
                                                         else "not traced")})
    return rows


def by_build(rows: List[dict], per_build: Counter) -> List[list]:
    out = []
    for b, eco in BUILD_ECOGROUP.items():
        holding = [r for r in rows if b in r["builds"]]
        only = [r for r in holding if r["n_builds"] == 1]
        own = [r for r in rows if r["own_build"] == b]
        cls = Counter(r["class"] for r in only)
        out.append([b, eco, per_build.get(b, 0), len(holding), len(only)] + [cls.get(k, 0) for k in CLASSES]
                   + [len(own), sum(1 for r in own if r["tag"])])
    return out


def by_sharing(rows: List[dict]) -> List[list]:
    out = []
    for n in range(1, len(BUILD_ECOGROUP) + 1):
        cls = Counter(r["class"] for r in rows if r["source"] == "builds" and r["n_builds"] == n)
        out.append([n, sum(cls.values())] + [cls.get(k, 0) for k in CLASSES])
    return out


def main(argv=None) -> None:
    args = parse_args(argv)
    _, _, library = c.library_files(args.version)
    chain = c.lineage(args.version)
    merged = next((v for v in chain if (c.version_folder(v) / "library" / "cluster_table.tsv").exists()), None)
    if merged is None:
        c.stop(f"no merged version with a cluster_table.tsv along {args.version}'s lineage ({' <- '.join(chain)})")
    bed = None
    if args.bed_version:
        bed = c.version_folder(args.bed_version) / "masked" / args.assembly / f"{args.assembly}.bed"
        if not bed.exists():
            c.stop(f"{bed} not found")
    out_dir = args.scratch / "comparisons" / "provenance"
    targets = [out_dir / f"{args.version}_{t}.tsv" for t in ("by_build", "by_sharing", "families")]
    for t in targets:
        if t.exists():
            c.stop(f"{t} exists; results are never overwritten")
    print(f"{args.version}: where its families were found (the merge {merged}'s cluster table; lineage "
          f"{' <- '.join(chain)})" + (f"; weighted by {args.bed_version}'s masking of {args.assembly}" if bed else ""))
    if not args.go:
        print("dry run: nothing was read or written. Add --go to count.")
        return

    cluster_builds, per_build = read_clusters(c.version_folder(merged) / "library" / "cluster_table.tsv")
    fams = [(f.family, f.label) for f in c.read_families(library)]
    added = added_sources(args.version)
    rows = summarise(fams, cluster_builds, added)
    t_build, t_share = by_build(rows, per_build), by_sharing(rows)
    out_dir.mkdir(parents=True, exist_ok=True)
    c.write_tsv(targets[0], ["build", "ecogroup", "families_in_merge", "families_holding_one", "found_only_here"]
                + [f"only_here_{k}" for k in CLASSES] + ["named_after_build", "named_after_build_tagged"], t_build)
    c.write_tsv(targets[1], ["builds_that_found_it", "families"] + list(CLASSES), t_share)
    c.write_tsv(targets[2], ["family", "class", "builds", "n_builds", "own_build", "gene_tag", "source"],
                [[r["family"], r["class"], ",".join(r["builds"]), r["n_builds"], r["own_build"], r["tag"], r["source"]]
                 for r in rows])

    n_b = sum(1 for r in rows if r["source"] == "builds")
    print(f"\n{len(rows):,} families: {n_b:,} from the builds, " + ", ".join(
        f"{k} {n:,}" for k, n in Counter(r["source"] for r in rows if r["source"] != "builds").most_common()))
    print(f"\n{'build':20s} {'ecogroup':16s} {'in merge':>8s} {'holding':>8s} {'only here':>9s}  "
          + " ".join(f"{k:>7s}" for k in CLASSES) + f" {'named':>6s} {'tagged':>6s}")
    for r in t_build:
        print(f"{r[0]:20s} {r[1]:16s} {r[2]:>8,} {r[3]:>8,} {r[4]:>9,}  " + " ".join(f"{x:>7,}" for x in r[5:11])
              + f" {r[11]:>6,} {r[12]:>6,}")
    print(f"\nfound by how many builds (families from the builds):")
    for r in t_share:
        print(f"  {r[0]} build{'s' if r[0] > 1 else ' '}: {r[1]:>6,}  " + "  ".join(f"{k} {x:,}" for k, x in zip(CLASSES, r[2:])))
    if bed:
        groups = {r["family"]: (f"found by {r['n_builds']} build{'s' if r['n_builds'] != 1 else ''}" if r["source"] == "builds"
                                else r["source"]) for r in rows}
        bp: Counter = Counter()
        for _s, a, b, fam, lab in la.one_label_per_base(la.read_labelled_bed(bed)):
            bp[groups.get(fam, "simple repeat or other")] += b - a
        total = sum(bp.values())
        print(f"\nmasked bases of {args.assembly} ({args.bed_version}, {total / 1e6:.1f} Mb), by group "
              f"(one genome only: {args.assembly}'s species weighs its own build):")
        for k, n in sorted(bp.items(), key=lambda kv: kv[0]):
            print(f"  {k:30s} {n / 1e6:8.2f} Mb  {100 * n / total:5.1f}%")
    print("\n'found only here' is RepeatModeler's discovery, not ecogroup specificity (see this script's description).")
    print("tables: " + "\n        ".join(str(t) for t in targets))


if __name__ == "__main__":
    main()
