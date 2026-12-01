#!/usr/bin/env python3
"""EDTA's nested-insertion cleanup on a library, for comparison with our composite repair (question 2).

EDTA (Ou et al. 2019, Genome Biology 20:275) cleans its TIR and Helitron candidates with cleanup_nested.pl (in util/
in older releases, bin/ in recent ones). EDTA_processK.pl calls it as
    perl cleanup_nested.pl -in <library> -threads <n> -minlen 80 -cov 0.95 -blastplus <blast+ folder>/
and it writes <library>.cln. This runs the script with exactly those options on a version's library, inside EDTA's
BioContainer, and makes the cleaned library a new version. What the script does is read from its own code first
(--inspect), not assumed: the maize TE consortium's curation (MTEC) uses it in a step it calls removing redundant
sequences, so it may remove contained entries rather than cut guests out of hosts.

Usage (from the repository root):
  apptainer pull ~/containers/edta-2.2.0.sif docker://quay.io/biocontainers/edta:2.2.0--hdfd78af_1     # once
  python scripts/edta_nested.py --version RI_v20 --new RI_v24 --inspect      # where the script is, and its first lines
  python scripts/edta_nested.py --version RI_v20 --new RI_v24                # dry run
  python scripts/edta_nested.py --version RI_v20 --new RI_v24 --go
--go copies the library to <scratch>/<new>/edta_nested/, runs the script there and writes, in <version folder of
--new>/library/: <new>-families.prefixed.fa (the cleaned library), edta_changes.tsv (every family unchanged, shortened,
removed or new, by name and length) and edta_record.json. A name the script changed is restored when its family part
(before '#') still matches an input family; otherwise it is reported as new. The new version folder must not exist yet.
"""
import argparse
import json
import os
import subprocess
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Tuple

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _common as c  # noqa: E402

EDTA_OPTIONS = ["-minlen", "80", "-cov", "0.95"]          # EDTA_processK.pl's own call


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True, help="the library to clean, e.g. RI_v20")
    parser.add_argument("--new", required=True, help="the cleaned version, e.g. RI_v24")
    parser.add_argument("--edta-sif", type=Path, default=Path.home() / "containers" / "edta-2.2.0.sif")
    parser.add_argument("--inspect", action="store_true", help="locate the script and print its first 80 lines, then stop")
    c.add_common_args(parser)
    return parser.parse_args(argv)


def in_container(sif: Path, script: str) -> str:
    """A shell line run in the container -> its standard output (stripped)."""
    result = subprocess.run(["apptainer", "exec", "--cleanenv", str(sif), "sh", "-c", script], capture_output=True, text=True)
    return result.stdout.strip()


def blast_folder(text: str) -> str:
    """The folder holding blastn, ending in '/': cleanup_nested.pl checks -X "${blastplus}blastn", joining the two
    without a slash (with /usr/local/bin it looks for /usr/local/binblastn)."""
    return text.strip().rstrip("/") + "/"


def locate(sif: Path) -> Tuple[str, str]:
    found = in_container(sif, "find /usr/local /opt -name cleanup_nested.pl 2>/dev/null").splitlines()   # not the bound home
    blast = in_container(sif, 'dirname "$(command -v blastn)"')
    if not found:
        c.stop(f"cleanup_nested.pl not found in {sif}")
    if not blast or blast == ".":
        c.stop(f"blastn not found in {sif}")
    return sorted(found)[0], blast_folder(blast)


def compare(before: dict, after: dict) -> Tuple[list, Counter, dict]:
    """Families before and after (name -> length) -> table rows, counts, and the names restored."""
    by_family = {n.split("#")[0]: n for n in before}
    restored, rows, counts = {}, [], Counter()
    for name in after:
        if name not in before and name.split("#")[0] in by_family:
            restored[name] = by_family[name.split("#")[0]]
    seen = {restored.get(n, n): length for n, length in after.items()}
    for name, length in before.items():
        if name not in seen:
            rows.append([name, length, 0, "removed"])
            counts["removed"] += 1
        elif seen[name] < length:
            rows.append([name, length, seen[name], "shortened"])
            counts["shortened"] += 1
        elif seen[name] > length:
            rows.append([name, length, seen[name], "lengthened"])
            counts["lengthened"] += 1
        else:
            counts["unchanged"] += 1
    for name, length in seen.items():
        if name not in before:
            rows.append([name, 0, length, "new"])
            counts["new"] += 1
    return rows, counts, restored


def main(argv=None) -> None:
    args = parse_args(argv)
    if not args.edta_sif.exists():
        c.stop(f"{args.edta_sif} not found; pull it once with: apptainer pull {args.edta_sif} "
               "docker://quay.io/biocontainers/edta:2.2.0--hdfd78af_1")
    _, _, library = c.library_files(args.version)
    if args.inspect:
        script, blast = locate(args.edta_sif)
        print(f"cleanup_nested.pl in the container: {script}\nblastn in the container: {blast}\n")
        c.run(c.container(args.edta_sif, "sed", "-n", "1,80p", script, nice=False), True)
        return
    target = c.version_folder(args.new)
    if target.exists():
        c.stop(f"{target} already exists; a version is never changed")
    work = args.scratch / args.new / "edta_nested"
    if work.exists():
        c.stop(f"{work} exists from an earlier attempt; clear it with: rm -r {work}")
    print(f"{args.new}: EDTA's cleanup_nested.pl ({' '.join(EDTA_OPTIONS)}, EDTA's own options) on {args.version}'s "
          f"library ({library.name}), in {args.edta_sif.name}")
    if not args.go:
        print("dry run: nothing was run or written. Run --inspect first, then add --go.")
        return

    script, blast = locate(args.edta_sif)
    work.mkdir(parents=True)
    c.copy_new(library, work / "library.fa")
    cmd = c.container(args.edta_sif, "perl", script, "-in", "library.fa", "-threads", str(args.threads), *EDTA_OPTIONS,
                      "-blastplus", blast)
    started = datetime.now()
    os.chdir(work)
    c.run(cmd, True, work / "cleanup_nested.log")
    cleaned = work / "library.fa.cln"
    if not cleaned.exists():
        c.stop(f"{cleaned} was not written; see {work / 'cleanup_nested.log'}")
    before = {f.name: f.length for f in c.read_families(work / "library.fa")}
    after = {f.name: f.length for f in c.read_families(cleaned)}
    rows, counts, restored = compare(before, after)
    out_fa = work / f"{args.new}-families.prefixed.fa"
    with open(cleaned) as src, open(out_fa, "x") as dst:
        for line in src:
            if line.startswith(">"):
                name = line[1:].split()[0]
                line = f">{restored.get(name, name)}\n"
            dst.write(line)
    c.write_tsv(work / "edta_changes.tsv", ["family", "length_before", "length_after", "change"], rows)
    record = {"version": args.new, "kind": "library cleaned by EDTA's cleanup_nested.pl", "base_version": args.version,
              "base_library": str(library), "base_sha256": c.sha256(library), "container": str(args.edta_sif),
              "script": script, "command": c.shell_text(cmd), "options_from": "EDTA_processK.pl (EDTA's own call)",
              "counts": {"families_in": len(before), "families_out": len(after), **counts,
                         "names_restored": len(restored), "bp_in": sum(before.values()), "bp_out": sum(after.values())},
              "started": f"{started:%Y-%m-%d %H:%M:%S}", "finished": f"{datetime.now():%Y-%m-%d %H:%M:%S}",
              "ga_repeats_version": (Path(__file__).resolve().parent.parent / "VERSION").read_text().strip()}
    with open(work / "edta_record.json", "x") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    for f in (out_fa.name, "edta_changes.tsv", "edta_record.json"):
        c.copy_new(work / f, target / "library" / f)
    print(f"\n{len(before):,} families in, {len(after):,} out: " + ", ".join(f"{k} {v:,}" for k, v in counts.most_common())
          + f"; names restored {len(restored):,}; {sum(before.values()) / 1e6:.2f} -> {sum(after.values()) / 1e6:.2f} Mb")
    print(f"library: {target / 'library'}/")


if __name__ == "__main__":
    main()
