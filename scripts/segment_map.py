#!/usr/bin/env python3
"""The segment map: which stretch of each family's consensus belongs to which element (question 2; read-only).

A composite family carries another element inside it or at one end (findings B22, B24), and its whole consensus has one
label, so RepeatMasker gives copies of that other element the host's class. This maps, for every family of a version,
the stretches of its consensus that belong to another element, from three kinds of evidence:
  self     the library searched against itself (blastn, megablast, in the container). A stretch of a host matching
           another family at --min-identity % or more over aligned bases (gap columns are left out of the identity:
           the hAT-8 tail of family 534 is 94.8% by BLAST's count but about 98% over aligned bases), either most of that
           family (--min-guest-coverage, default 0.8: a whole guest) or at least --min-fragment bp of it (default 300:
           a fragment), on at most --max-host-share of the host (default 0.8: otherwise they are versions of one family)
  repbase  the consensus annotated by RepeatMasker with the Repbase entries of the lineage (repbase_lineage.py):
           matches of at least --min-repbase-bp (default 300) at --min-repbase-identity % or more (default 80)
  protein  blastx against RepeatModeler's transposon proteins (RepeatPeps of its Dfam 4.0 cache), evalue
           --protein-evalue or lower (default 1e-10); --no-protein skips it
A stretch is foreign when its evidence names a class group other than the family's own. Its class comes from Repbase
first, then proteins, then a classified guest family. A stretch seen only through an Unknown family, or a fragment no
Repbase or protein evidence confirms, is listed without a class. Stretches whose evidence names different classes are
marked as conflicts, without a class. For a family labelled Unknown, evidence naming a class is recorded instead as
relabelling evidence, with the share of the family it covers. Each stretch is attached (within --end-margin bp or
--end-fraction of the family's length of an end, whichever is larger) or nested.

Usage (from the repository root):
  python scripts/segment_map.py --version RI_v20 --lineage <repbase_lineage.fa>          # dry run
  python scripts/segment_map.py --version RI_v20 --lineage <repbase_lineage.fa> --go
  ... --reuse --name RI_v20_r2 --go     # the map again from the searches already in the work folder, under a new name

Stretches merge only with stretches of the same class; a fragment is confirmed when at least half of it lies on curated
(Repbase or protein) evidence of its class; unconfirmed fragments and stretches seen only through Unknown families stay
separate, unclassified; a stretch lying mostly on curated evidence of the family's own class is a conflict.

Writes, never overwriting, in <scratch>/comparisons/segment_map/: <name>_segments.tsv (name: --name, default the version) (family, stretch, class or
none, kind, position, evidence) and <name>_families.tsv (one row per family with a foreign stretch or relabelling
evidence). Work in <scratch>/<version>/segment_map/.
"""
import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import gene_filter as gf  # noqa: E402
import label_agreement as la  # noqa: E402

WATCH = ["CV_CV1m_ltr-1_family-534", "MZ_NMK2024a_ltr-1_family-413", "MZ_NMK2024a_rnd-5_family-7084",
         "RC_005m_ltr-1_family-549", "MC_MC3m_rnd-1_family-581"]
SELF_FIELDS = "qseqid sseqid pident length mismatch gaps qstart qend sstart send qlen slen bitscore nident"
Stretch = Tuple[int, int, str, str, str]          # start, end, class group or "", source, detail


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--lineage", type=Path, required=True, help="repbase_lineage.py's repbase_lineage.fa")
    parser.add_argument("--min-identity", type=float, default=95.0)
    parser.add_argument("--min-guest-coverage", type=float, default=0.80)
    parser.add_argument("--min-fragment", type=int, default=300)
    parser.add_argument("--max-host-share", type=float, default=0.80)
    parser.add_argument("--min-repbase-bp", type=int, default=300)
    parser.add_argument("--min-repbase-identity", type=float, default=80.0)
    parser.add_argument("--protein-evalue", type=float, default=1e-10)
    parser.add_argument("--no-protein", action="store_true")
    parser.add_argument("--proteins", type=Path, default=gf.DEFAULT_TE_PROTEINS)
    parser.add_argument("--end-margin", type=int, default=200)
    parser.add_argument("--end-fraction", type=float, default=0.05)
    parser.add_argument("--watch", nargs="*", default=WATCH)
    parser.add_argument("--name", help="name of the outputs (default: the version)")
    parser.add_argument("--reuse", action="store_true", help="read the searches already in the work folder")
    c.add_common_args(parser)
    return parser.parse_args(argv)


def span(intervals) -> int:
    return c.merged_length(c.merge_by_sequence(("x", min(a, b) - 1, max(a, b)) for a, b in intervals))


def self_stretches(lines, min_identity: float, min_cov: float, min_fragment: int, max_share: float) -> Dict[str, list]:
    """Self-search rows (SELF_FIELDS) -> host -> [(start, end, guest, kind)], kind 'whole' or 'fragment'."""
    hsps: Dict[Tuple[str, str], list] = defaultdict(list)
    lens: Dict[str, int] = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 14 or f[0] == f[1]:
            continue
        length, gaps, nident = int(f[3]), int(f[5]), int(f[13])
        qs, qe, ss, se, ql, sl = (int(x) for x in f[6:12])
        lens[f[0]], lens[f[1]] = ql, sl
        aligned = length - gaps
        if aligned <= 0 or 100.0 * nident / aligned < min_identity:
            continue
        hsps[(f[0], f[1])].append((qs, qe, ss, se))
    out: Dict[str, list] = defaultdict(list)
    for (host, guest), hs in hsps.items():
        hl, gl = lens[host], lens[guest]
        in_host = span((h[0], h[1]) for h in hs)
        if in_host > max_share * hl:
            continue
        gcov = span((h[2], h[3]) for h in hs) / gl
        if gcov >= min_cov and gl < hl:
            kind = "whole"
        elif in_host >= min_fragment:
            kind = "fragment"
        else:
            continue
        out[host].append((min(h[0] for h in hs), max(h[1] for h in hs), guest, kind))
    return out


def repbase_stretches(lines, min_bp: int, min_identity: float) -> Dict[str, list]:
    """RepeatMasker .out of the consensus sequences against Repbase -> query -> [(start, end, entry, label, identity)]."""
    out: Dict[str, list] = defaultdict(list)
    for line in lines:
        f = line.split()
        if len(f) < 15 or not f[0].isdigit():
            continue
        start, end, ident = int(f[5]), int(f[6]), 100.0 - float(f[1])
        if end - start + 1 >= min_bp and ident >= min_identity:
            out[f[4]].append((start, end, f[9], f[10], ident))
    return out


def protein_stretches(lines, max_evalue: float) -> Dict[str, list]:
    """blastx rows (qseqid sseqid evalue bitscore qstart qend) -> query -> [(start, end, protein, label)]."""
    out: Dict[str, list] = defaultdict(list)
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or float(f[2]) > max_evalue:
            continue
        name, _, label = f[1].partition("#")
        a, b = int(f[4]), int(f[5])
        out[f[0]].append((min(a, b), max(a, b), name, label or "Unknown"))
    return out


def classify(own_label: str, length: int, selfs, repbase, proteins, labels: Dict[str, str],
             margin: int = 200, fraction: float = 0.05) -> Tuple[List[dict], Optional[Tuple[str, float]]]:
    """One family's evidence -> foreign stretches, and (for an Unknown family) relabelling evidence (class, share)."""
    own = la.group(own_label)
    evidence: List[Stretch] = []
    for s, e, entry, label, ident in repbase:
        evidence.append((s, e, la.group(label), "repbase", f"{entry} {ident:.0f}%"))
    for s, e, prot, label in proteins:
        evidence.append((s, e, la.group(label), "protein", prot))
    for s, e, guest, kind in selfs:
        g = la.group(labels.get(guest, "Unknown"))
        evidence.append((s, e, "" if g == "Unknown" else g, "self-" + kind, guest.split("#")[0]))
    if own == "Unknown":
        classed = [ev for ev in evidence if ev[2] and ev[3] in ("repbase", "protein")]
        if not classed:
            return [], None
        by = Counter()
        for s, e, g, _src, _d in classed:
            by[g] += e - s + 1
        best = by.most_common(1)[0][0]
        share = span((s, e) for s, e, g, _a, _b in classed if g == best) / length
        return [], (best, round(share, 3))
    curated = [ev for ev in evidence if ev[3] in ("repbase", "protein") and ev[2]]
    strong = [ev for ev in curated if ev[2] != own]
    native = [(ev[0], ev[1]) for ev in curated if ev[2] == own]

    def covered(iv, ivs) -> int:                 # bases of iv covered by the union of ivs
        return span((max(iv[0], a), min(iv[1], b)) for a, b in ivs if a <= iv[1] and b >= iv[0])

    def size(iv) -> int:
        return iv[1] - iv[0] + 1
    classified, unclassified = [], []
    for s, e, g, src, d in strong:
        classified.append((s, e, g, f"{src}:{d}"))
    for s, e, g, src, d in evidence:
        if not src.startswith("self") or g == own:
            continue
        if covered((s, e), native) >= 0.5 * size((s, e)):
            continue                                    # curated evidence calls this stretch the family's own
        same = [(x[0], x[1]) for x in strong if x[2] == g]
        if g and (src == "self-whole" or covered((s, e), same) >= 0.5 * size((s, e))):
            classified.append((s, e, g, f"{src}:{d}"))
        else:
            unclassified.append((s, e, f"{src}:{d}"))
    merged: List[dict] = []                             # only stretches of the same class merge
    for s, e, g, ev in sorted(classified, key=lambda x: (x[2], x[0])):
        if merged and merged[-1]["class"] == g and s <= merged[-1]["end"]:
            merged[-1]["end"] = max(merged[-1]["end"], e)
            merged[-1]["evidence"].append(ev)
        else:
            merged.append({"start": s, "end": e, "class": g, "kind": "classified", "evidence": [ev]})
    resolved: List[dict] = []                           # overlapping stretches of different classes: one conflict
    for m in sorted(merged, key=lambda m: m["start"]):
        if resolved and m["start"] <= resolved[-1]["end"]:
            r = resolved[-1]
            r["end"] = max(r["end"], m["end"])
            r["evidence"] += m["evidence"]
            r["kind"], r["class"] = "conflict", ""
        else:
            resolved.append(dict(m))
    for r in resolved:                                  # mostly on curated evidence of the family's own class: a conflict
        if r["kind"] == "classified" and covered((r["start"], r["end"]), native) >= 0.5 * size((r["start"], r["end"])):
            r["kind"], r["class"] = "conflict", ""
            r["evidence"].append(f"native:{own}")
    loose: List[dict] = []                              # unclassified stretches merge among themselves only
    for s, e, ev in sorted(unclassified):
        if loose and s <= loose[-1]["end"]:
            loose[-1]["end"] = max(loose[-1]["end"], e)
            loose[-1]["evidence"].append(ev)
        else:
            loose.append({"start": s, "end": e, "class": "", "kind": "unclassified", "evidence": [ev]})
    taken = [(r["start"], r["end"]) for r in resolved]
    loose = [u for u in loose if covered((u["start"], u["end"]), taken) < 0.5 * size((u["start"], u["end"]))]
    edge = max(margin, fraction * length)
    out = []
    for m in sorted(resolved + loose, key=lambda m: m["start"]):
        position = "attached" if m["start"] <= edge or m["end"] >= length - edge else "nested"
        out.append({"start": m["start"], "end": m["end"], "class": m["class"], "kind": m["kind"], "position": position,
                    "evidence": ";".join(m["evidence"])})
    return out, None


def main(argv=None) -> None:
    args = parse_args(argv)
    if not args.lineage.exists():
        c.stop(f"{args.lineage} not found: run repbase_lineage.py")
    if not args.no_protein and not args.proteins.exists():
        c.stop(f"{args.proteins} not found (or run with --no-protein)")
    _, _, library = c.library_files(args.version)
    work = args.scratch / args.version / "segment_map"
    out_dir = args.scratch / "comparisons" / "segment_map"
    name_out = args.name or args.version
    targets = [out_dir / f"{name_out}_segments.tsv", out_dir / f"{name_out}_families.tsv"]
    for t in targets:
        if t.exists():
            c.stop(f"{t} exists; results are never overwritten")
    query = work / "families.fa"
    needed = [query, work / "self.tsv", work / "families.fa.out"] + ([] if args.no_protein else [work / "blastx.tsv"])
    if args.reuse:
        missing = [str(f) for f in needed if not f.exists()]
        if missing:
            c.stop("--reuse needs the earlier searches; missing: " + ", ".join(missing))
    elif work.exists():
        c.stop(f"{work} exists from an earlier attempt: add --reuse --name <new name> to map again from its searches, "
               f"or clear it with: rm -r {work}")
    pa = max(1, args.threads // c.RMBLAST_CORES_PER_JOB)
    cmds = [("makeblastdb", c.container(args.sif, "makeblastdb", "-in", str(query), "-dbtype", "nucl", "-out", str(work / "self"))),
            ("blastn", c.container(args.sif, "blastn", "-task", "megablast", "-query", str(query), "-db", str(work / "self"),
                                   "-perc_identity", "85", "-evalue", "1e-20", "-max_target_seqs", "1000",
                                   "-num_threads", str(args.threads), "-outfmt", f"6 {SELF_FIELDS}", "-out", str(work / "self.tsv"))),
            ("repeatmasker", c.container(args.sif, "RepeatMasker", "-lib", str(args.lineage), "-engine", "rmblast",
                                         "-pa", str(pa), "-nolow", "-no_is", "-dir", str(work), str(query)))]
    if not args.no_protein:
        cmds += [("makeblastdb_proteins", c.container(args.sif, "makeblastdb", "-in", str(args.proteins), "-dbtype", "prot",
                                                      "-out", str(work / "proteins"))),
                 ("blastx", c.container(args.sif, "blastx", "-query", str(query), "-db", str(work / "proteins"),
                                        "-evalue", str(args.protein_evalue), "-outfmt", "6 qseqid sseqid evalue bitscore qstart qend",
                                        "-max_target_seqs", "50", "-num_threads", str(args.threads),
                                        "-out", str(work / "blastx.tsv")))]
    print(f"{args.version}: the segment map from the library against itself (aligned-base identity >= {args.min_identity:g}%; "
          f"whole guests >= {100 * args.min_guest_coverage:.0f}%, fragments >= {args.min_fragment} bp), Repbase of the lineage "
          f"({args.lineage.name}; >= {args.min_repbase_bp} bp at >= {args.min_repbase_identity:g}%)"
          + ("" if args.no_protein else f" and transposon proteins (evalue <= {args.protein_evalue:g})"))
    if args.reuse:
        print(f"reusing the searches in {work}; outputs named {name_out}")
    else:
        for name, cmd in cmds:
            c.run(cmd, False, work / f"{name}.log")
    if not args.go:
        print("dry run: nothing was run or written. Add --go to map.")
        return

    fams = c.read_families(library)
    short = {f.name: f"f{i:06d}" for i, f in enumerate(fams, start=1)}
    back = {v: k for k, v in short.items()}
    if args.reuse:
        with open(query) as handle:
            names = [line[1:].strip() for line in handle if line.startswith(">")]
        if names != [short[f.name] for f in fams]:
            c.stop(f"{query} does not hold this library's families in order; map from new searches instead")
    else:
        work.mkdir(parents=True)
    seqs, name = {}, None
    with open(library) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line.strip())
    if not args.reuse:
        with open(query, "x") as out:
            for f in fams:
                out.write(f">{short[f.name]}\n{''.join(seqs[f.name])}\n")
        for name, cmd in cmds:
            print(f"{name} ...", flush=True)
            c.run(cmd, True, work / f"{name}.log")
    labels = {short[f.name]: f.label for f in fams}
    with open(work / "self.tsv") as handle:
        selfs = self_stretches(handle, args.min_identity, args.min_guest_coverage, args.min_fragment, args.max_host_share)
    out_file = work / "families.fa.out"
    repbase = repbase_stretches(open(out_file), args.min_repbase_bp, args.min_repbase_identity) if out_file.exists() else {}
    proteins = {} if args.no_protein else protein_stretches(open(work / "blastx.tsv"), args.protein_evalue)
    seg_rows, fam_rows = [], []
    by_kind: Counter = Counter()
    hosts: Counter = Counter()
    watched: Dict[str, list] = {}
    for f in fams:
        q = short[f.name]
        stretches, relabel = classify(f.label, f.length, selfs.get(q, []), repbase.get(q, []), proteins.get(q, []), labels,
                                      args.end_margin, args.end_fraction)
        for st in stretches:
            seg_rows.append([f.family, f.label, c.origin(f.name), f.length, st["start"], st["end"], st["class"], st["kind"],
                             st["position"], st["evidence"]])
            by_kind[(st["kind"], st["position"])] += 1
        classified = [st for st in stretches if st["kind"] == "classified"]
        if stretches or relabel:
            fam_rows.append([f.family, f.label, c.origin(f.name), f.length, len(classified),
                             sum(st["end"] - st["start"] + 1 for st in classified),
                             ",".join(sorted({st["class"] for st in classified})),
                             sum(1 for st in stretches if st["kind"] != "classified"),
                             relabel[0] if relabel else "", relabel[1] if relabel else ""])
        if classified:
            hosts[(la.group(f.label), c.origin(f.name))] += 1
        if f.family in args.watch:
            watched[f.family] = (f, stretches, relabel)
    for row in seg_rows:                       # guest names back from the short names
        row[9] = ";".join(part if ":" not in part else part.split(":", 1)[0] + ":" +
                          (back.get(part.split(":", 1)[1], part.split(":", 1)[1]).split("#")[0])
                          for part in row[9].split(";"))
    out_dir.mkdir(parents=True, exist_ok=True)
    c.write_tsv(targets[0], ["family", "label", "origin", "length", "start", "end", "class", "kind", "position", "evidence"],
                seg_rows)
    c.write_tsv(targets[1], ["family", "label", "origin", "length", "classified_stretches", "classified_bp",
                             "classes", "other_stretches", "relabel_class", "relabel_share"], fam_rows)
    n_comp = sum(1 for r in fam_rows if r[4])
    n_rel = sum(1 for r in fam_rows if r[8])
    print(f"\n{len(fams):,} families: {n_comp:,} with a classified foreign stretch ({sum(r[5] for r in fam_rows) / 1e3:,.0f} kb "
          f"of consensus); {n_rel:,} Unknown families with relabelling evidence")
    for (k, pos), n in sorted(by_kind.items()):
        print(f"  {k:12s} {pos:9s} {n:>6,} stretches")
    print("hosts with a classified foreign stretch, by class and origin: "
          + ", ".join(f"{g} {o} {n}" for (g, o), n in hosts.most_common(8)))
    print("watched families:")
    for w in args.watch:
        if w not in watched:
            print(f"  {w}: not in this library")
            continue
        f, stretches, relabel = watched[w]
        desc = "; ".join(f"{st['start']:,}-{st['end']:,} {st['class'] or st['kind']} ({st['position']})" for st in stretches)
        print(f"  {w} ({f.label}, {f.length:,} bp): " + (desc or (f"relabel to {relabel[0]} ({100 * relabel[1]:.0f}% covered)"
                                                                   if relabel else "nothing found")))
    print("tables: " + "\n        ".join(str(t) for t in targets))


if __name__ == "__main__":
    main()
