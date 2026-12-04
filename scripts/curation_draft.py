#!/usr/bin/env python3
"""The draft table for manual curation: proposed actions with their evidence, for the reviewer (question 2; read-only).

A proposals file (docs/curation/proposals_<date>.tsv: family, action, new_label, cut_in_base, note, and optionally cut)
names families and an action for each: relabel, cut, review or leave; a cut can also carry a new label. For each family this gathers, on --version (the library to curate):
  - TEsorter's protein domains with their positions (its families.dom.gff3, from tesorter_check.py on --version; the
    short names it used are mapped back by library order, checked by sequence length);
  - the segment map's stretches (--segments, made on --base), translated to --version's coordinates past every cut
    made between them, version by version along the lineage (a repair's repair_table.tsv, a curation's accepted cuts);
  - for a cut with no coordinates given: each domain whose class differs from the family's, extended to the segment
    map's stretch around it where there is one (otherwise the domain alone, which is marked as such); coordinates in
    the cut_in_base column are in --base's coordinates and are translated too; coordinates in the cut column are
    already in --version's and are used as they are.
The draft leaves decision, decided_by and date empty for the reviewer (docs/curation/README.md); apply_curation.py
applies the accepted rows.

Usage (from the repository root):
  python scripts/curation_draft.py --version RI_v26 --base RI_v20 --segments RI_v20_r3 \\
      --proposals docs/curation/proposals_2026-12-03.tsv            # dry run
  ... --go
Writes, never overwriting, <scratch>/comparisons/curation/<version>_draft_<proposals stem>.tsv.
"""
import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402
import label_agreement as la  # noqa: E402
import tesorter_check as tsc  # noqa: E402

ACTIONS = ("relabel", "cut", "drop", "review", "leave")
Interval = Tuple[int, int]                            # 1-based, inclusive


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="the library to curate, e.g. RI_v26")
    parser.add_argument("--base", required=True, help="the version the segment map was made on, e.g. RI_v20")
    parser.add_argument("--segments", required=True, help="the segment map's name, e.g. RI_v20_r3")
    parser.add_argument("--proposals", type=Path, required=True)
    c.add_common_args(parser)
    return parser.parse_args(argv)


def parse_intervals(text: str) -> List[Interval]:
    """'3860-4189;5000-5100' -> [(3860, 4189), (5000, 5100)]."""
    out = []
    for part in (text or "").replace(",", ";").split(";"):
        part = part.strip()
        if part:
            a, b = part.split("-")
            out.append((int(a), int(b)))
    return out


def translate(iv: Interval, cuts: List[Interval]) -> Optional[Interval]:
    """An interval in the base's coordinates -> the same in the repaired family's, past its cuts (None if it was cut)."""
    cuts = sorted(cuts)
    s, e = iv
    for a, b in cuts:                                   # move each end out of any cut it falls in
        if a <= s <= b:
            s = b + 1
        if a <= e <= b:
            e = a - 1
    if s > e:
        return None

    def shift(p: int) -> int:
        return p - sum(b - a + 1 for a, b in cuts if b < p)
    return shift(s), shift(e)


def step_cuts(version: str) -> Dict[str, List[Interval]]:
    """The cuts one version made to its base, by family: its repair's and its accepted curation cuts."""
    out: Dict[str, List[Interval]] = {}
    lib = c.version_folder(version) / "library"
    if (lib / "repair_table.tsv").exists():
        for r in csv.DictReader(open(lib / "repair_table.tsv"), delimiter="\t"):
            if r["action"] == "repaired":
                out[r["family"]] = parse_intervals(r["cut"])
    if (lib / "curation_table.tsv").exists():
        for r in csv.DictReader(open(lib / "curation_table.tsv"), delimiter="\t"):
            if r.get("decision", "").strip().lower() == "accept" and r["action"] == "cut":
                out[r["family"]] = parse_intervals(r["cut"])
    return out


def translate_through(iv: Interval, steps: List[Dict[str, List[Interval]]], family: str) -> Optional[Interval]:
    """An interval in the base's coordinates -> the same after every step's cuts, oldest step first."""
    t: Optional[Interval] = iv
    for cuts in steps:
        if t and family in cuts:
            t = translate(t, cuts[family])
    return t


def domain_group(attributes: str) -> Tuple[str, str, str]:
    """A families.dom.gff3 attribute field -> (class group, order, domain), e.g. ('LINE', 'LINE', 'RT')."""
    attrs = dict(kv.split("=", 1) for kv in attributes.split(";") if "=" in kv)
    path = attrs.get("ID", "").split("|", 1)[-1].split(":")[0]
    order = next((t for t in path.split("/") if t in tsc.ORDER_GROUP), path.split("/")[-1] if path else "")
    return tsc.ts_group(order), order, f"{attrs.get('gene', '')}|{attrs.get('clade', '')}"


def read_domains(lines) -> Dict[str, list]:
    """families.dom.gff3 lines -> short name -> [(start, end, group, order, domain)]."""
    out: Dict[str, list] = defaultdict(list)
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or line.startswith("#"):
            continue
        g, order, dom = domain_group(f[8])
        out[f[0]].append((int(f[3]), int(f[4]), g, order, dom))
    return out


def merge(ivs: List[Interval]) -> List[Interval]:
    out: List[List[int]] = []
    for a, b in sorted(ivs):
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def propose_cut(own_group: str, domains: list, stretches: List[Tuple[int, int, str, str]]) -> Tuple[List[Interval], str]:
    """Domains of another class, each extended to the segment map's stretch around it -> cut intervals and how found."""
    foreign = [(s, e) for s, e, g, _o, _d in domains if g not in (own_group, "mixture")]
    if not foreign:
        return [], "no domain of another class"
    out, how = [], []
    for s, e in foreign:
        around = [(a, b) for a, b, _k, _c in stretches if a <= e and b >= s]
        if around:
            out.append((min([s] + [a for a, _ in around]), max([e] + [b for _, b in around])))
            how.append("domain and the segment map's stretch around it")
        else:
            out.append((s, e))
            how.append("the domain alone (no segment-map stretch around it)")
    return merge(out), "; ".join(sorted(set(how)))


def main(argv=None) -> None:
    args = parse_args(argv)
    if not args.proposals.exists():
        c.stop(f"{args.proposals} not found")
    _, _, library = c.library_files(args.version)
    tes_dir = args.scratch / args.version / "tesorter"
    gff, tes_fa = tes_dir / "families.dom.gff3", tes_dir / "families.fa"
    seg = args.scratch / "comparisons" / "segment_map" / f"{args.segments}_segments.tsv"
    chain = c.lineage(args.version)
    if args.base not in chain:
        c.stop(f"{args.base} is not an ancestor of {args.version} (its lineage: {' <- '.join(chain)})")
    steps = [step_cuts(v) for v in reversed(chain[:chain.index(args.base)])]
    for f in (gff, tes_fa, seg):
        if not f.exists():
            c.stop(f"{f} not found" + (" (run tesorter_check.py on this version)" if f != seg else ""))
    target = args.scratch / "comparisons" / "curation" / f"{args.version}_draft_{args.proposals.stem}.tsv"
    if target.exists():
        c.stop(f"{target} exists; results are never overwritten")
    print(f"draft curation table for {args.version} from {args.proposals.name}: TEsorter's domains, the segment map "
          f"{args.segments} (made on {args.base}, translated past the cuts of {' and '.join(reversed(chain[:chain.index(args.base)])) or 'no version'})")
    if not args.go:
        print("dry run: nothing was read or written. Add --go to draft.")
        return

    fams = c.read_families(library)
    short_len = {}
    name = None
    for line in open(tes_fa):
        if line.startswith(">"):
            name = line[1:].split()[0]
            short_len[name] = 0
        elif name:
            short_len[name] += len(line.strip())
    shorts = {f"f{i:06d}": f for i, f in enumerate(fams, start=1)}
    if len(shorts) != len(short_len) or any(short_len.get(k) != f.length for k, f in shorts.items()):
        c.stop(f"{tes_fa} does not hold {args.version}'s families in library order; rerun tesorter_check.py")
    by_family = {f.family: (k, f) for k, f in shorts.items()}
    domains = read_domains(open(gff))
    stretches: Dict[str, list] = defaultdict(list)
    for r in csv.DictReader(open(seg), delimiter="\t"):
        stretches[r["family"]].append((int(r["start"]), int(r["end"]), r["kind"], r["class"]))
    rows = []
    for p in csv.DictReader(open(args.proposals), delimiter="\t"):
        fam_name, action = p["family"].strip(), p["action"].strip()
        if action not in ACTIONS:
            c.stop(f"{fam_name}: unknown action {action!r} (one of {', '.join(ACTIONS)})")
        if fam_name not in by_family:
            c.stop(f"{fam_name} is not a family of {args.version}")
        short, f = by_family[fam_name]
        here = []
        for s, e, kind, cls in stretches.get(fam_name, []):
            t = translate_through((s, e), steps, fam_name)
            if t:
                here.append((t[0], t[1], kind, cls))
        doms = sorted(domains.get(short, []))
        cut_text, how = "", ""
        if action == "cut":
            given = parse_intervals(p.get("cut_in_base", ""))
            as_is = parse_intervals(p.get("cut", "") or "")
            if as_is:
                if any(a < 1 or b > f.length or a > b for a, b in as_is):
                    c.stop(f"{fam_name}: cut {p['cut']} lies outside its {f.length:,} bp")
                cut_text = ";".join(f"{a}-{b}" for a, b in merge(as_is))
                how = f"given in {args.version}'s coordinates"
            elif given:
                moved = [translate_through(iv, steps, fam_name) for iv in given]
                cut_text = ";".join(f"{a}-{b}" for a, b in merge([m for m in moved if m]))
                how = f"given in {args.base}'s coordinates, translated"
            else:
                ivs, how = propose_cut(la.group(f.label), doms, here)
                cut_text = ";".join(f"{a}-{b}" for a, b in ivs)
        evidence = "; ".join(f"{d} {o} {s}-{e}" for s, e, _g, o, d in doms) or "no TEsorter domain"
        evidence += " | map: " + ("; ".join(f"{a}-{b} {k} {cl or '-'}" for a, b, k, cl in here) or "nothing")
        earlier = [f"{v}: " + ";".join(f"{a}-{b}" for a, b in st[fam_name])
                   for v, st in zip(reversed(chain[:chain.index(args.base)]), steps) if fam_name in st]
        if earlier:
            evidence += " | earlier cuts (each in its base's coordinates): " + "; ".join(earlier)
        if how:
            evidence += f" | proposed cut: {how}"
        rows.append([fam_name, f.label, c.origin(f.name), f.length, action, p.get("new_label", "").strip(), cut_text,
                     f"{p.get('note', '').strip()} || {evidence}", "assistant", "", "", "", ""])
    target.parent.mkdir(parents=True, exist_ok=True)
    c.write_tsv(target, ["family", "label", "origin", "length", "action", "new_label", "cut", "evidence", "proposed_by",
                         "decision", "decided_by", "date", "notes"], rows)
    for r in rows:
        what = {"relabel": f"-> {r[5]}", "cut": f"cut {r[6] or '(nothing found)'}" + (f", -> {r[5]}" if r[5] else "")}.get(r[4], "")
        print(f"  {r[0]:40s} {r[1]:18s} {r[3]:>6,} bp  {r[4]:8s} {what}")
    print(f"draft: {target}\nfill in decision (accept or reject), decided_by and date on every row, then apply_curation.py")


if __name__ == "__main__":
    main()
