#!/usr/bin/env python3
"""Composite families, found by searching a library against itself (question 2; read-only).

A composite family's consensus contains another element of the library: attached at one end (CV_CV1m family 534, a
6.4 kb LTR/Pao element with a 1.1 kb hAT-8 at its 3' end, which took the hAT-8 insertion at tbx2a) or nested inside
(MZ_NMK2024a family 413, with a Rex1 inside, which took the Rex1 at mitfa). RepeatMasker gives each stretch of genome
to the single best-scoring family, so copies of the guest take the host's class. This finds such pairs without
Repbase: every family is searched against every other (blastn, megablast, in the container), and a host contains a
guest when
  - the guest is covered over at least --min-guest-coverage of its length (default 0.80), by alignments of at least
    --min-identity % (default 95), within the host;
  - that stretch is at most --max-host-share of the host (default 0.80): otherwise the two are versions of one family;
  - the host is the longer of the two.
Each pair is reported as attached (the stretch lies within --end-margin bp of the host's start or end, default 200,
or within --end-fraction of the host's length, default 0.05, whichever is larger: family 534's hAT-8 ends 77 bp before
its end) or nested, and by the guest's class: another class (composites that mislabel), Unknown (the class cannot be judged:
the tbx2a guest, family 581, is hAT-8 but labelled Unknown), or the same class (often legitimate: an LTR family
contains its own LTR at both ends).

For a merged version, the merge's clusters whose representative is more than 10% longer than any member covers are
classified: explained by an attached guest of another class or Unknown whose length matches the unsupported part
(within 30%), which a representative the members agree on, or a trim, would remove; or not explained, possibly the
element's own end, to keep.

Usage (from the repository root):
  python scripts/composite_scan.py --version RI_v20          # dry run
  python scripts/composite_scan.py --version RI_v20 --go

Writes, never overwriting, in <scratch>/comparisons/composite_scan/: <version>_pairs.tsv (host, guest, classes,
stretch, position, identity, coverage), <version>_hosts.tsv (one row per host) and, for a merged version,
<version>_clusters.tsv. Work in <scratch>/<version>/composite_scan/.
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402

WATCH = ["CV_CV1m_ltr-1_family-534", "MZ_NMK2024a_ltr-1_family-413", "MZ_NMK2024a_rnd-5_family-7084",
         "RC_005m_ltr-1_family-549"]
FIELDS = "qseqid sseqid pident length qstart qend sstart send qlen slen bitscore"


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--min-identity", type=float, default=95.0)
    parser.add_argument("--min-guest-coverage", type=float, default=0.80)
    parser.add_argument("--max-host-share", type=float, default=0.80)
    parser.add_argument("--end-margin", type=int, default=200)
    parser.add_argument("--end-fraction", type=float, default=0.05)
    parser.add_argument("--watch", nargs="*", default=WATCH, help="families to show in full")
    c.add_common_args(parser)
    return parser.parse_args(argv)


def span(intervals: Iterable[Tuple[int, int]]) -> int:
    """Bases covered by 1-based inclusive intervals (in either orientation)."""
    return c.merged_length(c.merge_by_sequence(("x", min(a, b) - 1, max(a, b)) for a, b in intervals))


def pairs_from_hits(lines, min_identity: float, min_cov: float, max_share: float, margin: int,
                    fraction: float = 0.05) -> List[dict]:
    """blastn rows (the FIELDS above) -> host/guest pairs that pass the thresholds."""
    hsps: Dict[Tuple[str, str], list] = defaultdict(list)
    lens: Dict[str, int] = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 11 or f[0] == f[1]:
            continue
        q, s, ident = f[0], f[1], float(f[2])
        qs, qe, ss, se, ql, sl = (int(x) for x in f[4:10])
        lens[q], lens[s] = ql, sl
        if ident < min_identity or ql <= sl:
            continue                     # the host is the longer sequence; each pair is seen from the host's side
        hsps[(q, s)].append((ident, qs, qe, ss, se))
    out = []
    for (host, guest), hs in hsps.items():
        hl, gl = lens[host], lens[guest]
        gcov = span((h[3], h[4]) for h in hs) / gl
        hcov = span((h[1], h[2]) for h in hs) / hl
        if gcov < min_cov or hcov > max_share:
            continue
        start, end = min(h[1] for h in hs), max(h[2] for h in hs)
        bases = sum(h[2] - h[1] + 1 for h in hs)
        ident = sum(h[0] * (h[2] - h[1] + 1) for h in hs) / bases
        edge = max(margin, fraction * hl)
        position = "attached" if start <= edge or end >= hl - edge else "nested"
        out.append({"host": host, "guest": guest, "host_length": hl, "guest_length": gl, "start": start, "end": end,
                    "identity": ident, "guest_coverage": gcov, "host_share": hcov, "position": position})
    return out


def guest_kind(host_label: str, guest_label: str) -> str:
    h, g = la.group(host_label), la.group(guest_label)
    if g == "Unknown":
        return "Unknown guest"
    return "same class" if g == h else "another class"


def unsupported_clusters(lines) -> List[dict]:
    """The merge's cluster table -> clusters whose representative is more than 10% longer than any member covers."""
    by = defaultdict(list)
    for r in csv.DictReader(lines, delimiter="\t"):
        by[r["cluster"]].append(r)
    out = []
    for cid, rs in by.items():
        rep = [r for r in rs if r["representative"] == "yes"]
        mem = [r for r in rs if r["representative"] == "no" and r["coverage_of_representative"]]
        if not rep or not mem:
            continue
        best = max(float(r["coverage_of_representative"]) for r in mem)
        if best < 90:
            length = int(rep[0]["length"])
            out.append({"cluster": cid, "representative": rep[0]["family"].split("#")[0], "length": length,
                        "best_member_coverage": best, "unsupported_bp": round(length * (100 - best) / 100),
                        "members": len(mem), "libraries": len({r["source"] for r in mem})})
    return out


def main(argv=None) -> None:
    args = parse_args(argv)
    _, _, library = c.library_files(args.version)
    work = args.scratch / args.version / "composite_scan"
    out_dir = args.scratch / "comparisons" / "composite_scan"
    targets = [out_dir / f"{args.version}_{n}.tsv" for n in ("pairs", "hosts", "clusters")]
    for t in targets:
        if t.exists():
            c.stop(f"{t} exists; results are never overwritten")
    if work.exists():
        c.stop(f"{work} exists from an earlier attempt; clear it with: rm -r {work}")
    table = c.version_folder(args.version) / "library" / "cluster_table.tsv"
    db = work / "library"
    mk = c.container(args.sif, "makeblastdb", "-in", str(library), "-dbtype", "nucl", "-out", str(db))
    bl = c.container(args.sif, "blastn", "-task", "megablast", "-query", str(library), "-db", str(db),
                     "-perc_identity", str(int(args.min_identity) - 5), "-evalue", "1e-20", "-max_target_seqs", "1000",
                     "-num_threads", str(args.threads), "-outfmt", f"6 {FIELDS}", "-out", str(work / "self.tsv"))
    print(f"{args.version}: every family searched against every other ({library.name}); a guest is covered over "
          f">= {100 * args.min_guest_coverage:.0f}% at >= {args.min_identity:g}% within a host, on <= "
          f"{100 * args.max_host_share:.0f}% of the host" + ("; the merge's clusters classified" if table.exists() else ""))
    c.run(mk, False, work / "makeblastdb.log")
    c.run(bl, False, work / "blastn.log")
    if not args.go:
        print("dry run: nothing was run or written. Add --go to scan.")
        return

    work.mkdir(parents=True)
    c.run(mk, True, work / "makeblastdb.log")
    c.run(bl, True, work / "blastn.log")
    fams = {f.name.split()[0]: f for f in c.read_families(library)}
    with open(work / "self.tsv") as handle:
        pairs = pairs_from_hits(handle, args.min_identity, args.min_guest_coverage, args.max_host_share, args.end_margin,
                                args.end_fraction)
    for p in pairs:
        p["host_label"], p["guest_label"] = fams[p["host"]].label, fams[p["guest"]].label
        p["kind"] = guest_kind(p["host_label"], p["guest_label"])
    rows = [[p["host"].split("#")[0], p["host_label"], c.origin(p["host"]), p["host_length"], p["guest"].split("#")[0],
             p["guest_label"], p["guest_length"], p["kind"], p["position"], p["start"], p["end"], f"{p['identity']:.1f}",
             f"{p['guest_coverage']:.3f}", f"{p['host_share']:.3f}"] for p in sorted(pairs, key=lambda p: (p["host"], p["start"]))]
    hosts: Dict[str, dict] = {}
    for p in pairs:
        h = hosts.setdefault(p["host"], {"label": p["host_label"], "length": p["host_length"], "kinds": Counter(),
                                         "positions": Counter(), "guests": []})
        h["kinds"][p["kind"]] += 1
        h["positions"][p["position"]] += 1
        h["guests"].append(p)
    host_rows = []
    for name, h in sorted(hosts.items(), key=lambda kv: -kv[1]["length"]):
        flagged = h["kinds"]["another class"] + h["kinds"]["Unknown guest"]
        host_rows.append([name.split("#")[0], h["label"], c.origin(name), h["length"], flagged,
                          h["kinds"]["another class"], h["kinds"]["Unknown guest"], h["kinds"]["same class"],
                          h["positions"]["attached"], h["positions"]["nested"]])
    out_dir.mkdir(parents=True, exist_ok=True)
    c.write_tsv(targets[0], ["host", "host_label", "host_origin", "host_length", "guest", "guest_label", "guest_length",
                             "kind", "position", "start_in_host", "end_in_host", "identity", "guest_coverage",
                             "host_share"], rows)
    c.write_tsv(targets[1], ["host", "label", "origin", "length", "guests_other_or_unknown", "guests_other_class",
                             "guests_unknown", "guests_same_class", "attached", "nested"], host_rows)

    composite = {n for n, h in hosts.items() if h["kinds"]["another class"]}
    unknown_only = {n for n, h in hosts.items() if h["kinds"]["Unknown guest"] and n not in composite}
    print(f"\n{len(fams):,} families; hosts with a guest of another class: {len(composite):,}; with only Unknown guests: "
          f"{len(unknown_only):,}; with only same-class guests: {len(hosts) - len(composite) - len(unknown_only):,}")
    kinds = Counter((p["kind"], p["position"]) for p in pairs)
    for (k, pos), n in sorted(kinds.items()):
        print(f"  {k:14s} {pos:9s} {n:>6,} pairs")
    by_origin = Counter(c.origin(n) for n in composite)
    print("hosts with a guest of another class, by origin: " + ", ".join(f"{k} {v}" for k, v in by_origin.most_common())
          + "; by class: " + ", ".join(f"{k} {v}" for k, v in Counter(la.group(fams[n].label) for n in composite).most_common()))
    print("watched families:")
    for w in args.watch:
        name = next((n for n in fams if n.split("#")[0] == w), None)
        if name is None:
            print(f"  {w}: not in this library")
            continue
        gs = hosts.get(name, {}).get("guests", [])
        print(f"  {name} ({fams[name].length:,} bp): " + ("; ".join(
            f"{g['guest'].split('#')[0]} ({g['guest_label']}, {g['guest_length']:,} bp) {g['position']} at "
            f"{g['start']:,}-{g['end']:,}, {g['identity']:.1f}%" for g in sorted(gs, key=lambda g: g["start"])) or "no guest"))
    if table.exists():
        with open(table) as handle:
            clusters = unsupported_clusters(handle)
        by_host = defaultdict(list)
        for p in pairs:
            by_host[p["host"].split("#")[0]].append(p)
        crow = []
        for cl in clusters:
            match = [p for p in by_host.get(cl["representative"], []) if p["position"] == "attached"
                     and p["kind"] != "same class" and abs(p["guest_length"] - cl["unsupported_bp"]) <= 0.3 * cl["unsupported_bp"]]
            best = max(match, key=lambda p: p["guest_length"]) if match else None
            crow.append([cl["cluster"], cl["representative"], cl["length"], f"{cl['best_member_coverage']:.1f}",
                         cl["unsupported_bp"], cl["members"], cl["libraries"], "attached element" if best else "not explained",
                         best["guest"].split("#")[0] if best else "", best["guest_label"] if best else ""])
        c.write_tsv(targets[2], ["cluster", "representative", "length", "best_member_coverage", "unsupported_bp",
                                 "members", "libraries", "explanation", "guest", "guest_label"], crow)
        expl = [r for r in crow if r[7] == "attached element"]
        print(f"merge: {len(crow):,} representatives over 10% longer than any member covers; explained by an attached "
              f"element of another class or Unknown: {len(expl):,} ({sum(r[4] for r in expl) / 1e3:,.0f} kb of "
              f"{sum(r[4] for r in crow) / 1e3:,.0f} kb unsupported)")
    print("tables: " + "\n        ".join(str(t) for t in targets if t.exists()))


if __name__ == "__main__":
    main()
