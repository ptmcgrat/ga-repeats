"""Tests for the pilot scripts (repeats_009). Run from the repository root:

    python -m unittest discover -s tests

They need no container, no genome and no ga_common: they test the parsing and the
arithmetic on small fixtures. tests/data/RI_v1-rmod.log and builddatabase.log are the
real RI_v1 logs; example.out is the example in RepeatMasker 4.2.6's own help; cdhit_481_local.clstr holds
two real CD-HIT 4.8.1 member lines.
"""
import sys
import tempfile
import unittest
from collections import Counter
from datetime import datetime
from pathlib import Path

sys.dont_write_bytecode = True  # keep __pycache__ out of the repository
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))

import _common as c  # noqa: E402
import compare_libraries as cl  # noqa: E402
import summarize_masking as sm  # noqa: E402
import write_manifest as wm  # noqa: E402
import compare_masking as cm  # noqa: E402
import plot_pilot as pp  # noqa: E402
import masking_gain as mg  # noqa: E402
import label_agreement as la  # noqa: E402
import merge_libraries as ml  # noqa: E402
import evaluate_merge as em  # noqa: E402
import gene_overlap as go  # noqa: E402
import repbase_match as rbm  # noqa: E402
import gene_filter as gf  # noqa: E402
import compare_concatenation as cc  # noqa: E402
import known_insertions as ki  # noqa: E402
import own_genome_loss as ogl  # noqa: E402
import chromosome_masking as chm  # noqa: E402
import divergence_landscape as dl  # noqa: E402
import family_recovery as fr  # noqa: E402
import insertion_sites as ins  # noqa: E402
import family_profile as fp  # noqa: E402
import composite_families as cf  # noqa: E402
import curated_annotation as ca  # noqa: E402
import site_annotation as sa  # noqa: E402
import curate_library as cur  # noqa: E402
import import_curated as imc  # noqa: E402
import compare_variants as cv  # noqa: E402
import fetch_reference as fref  # noqa: E402
import te_composition as tc  # noqa: E402
import curation_report as crep  # noqa: E402
import repbase_lineage as rbl  # noqa: E402
import add_to_library as atl  # noqa: E402
import fetch_ensembl as fens  # noqa: E402
import ensembl_masking as emask  # noqa: E402
import build_library as bl  # noqa: E402
import composite_scan as cscan  # noqa: E402
import shuffle_control as shc  # noqa: E402
import segment_map as smap  # noqa: E402
import relabel_hits as rh  # noqa: E402
import repair_library as rl  # noqa: E402
import edta_nested as en  # noqa: E402
import ensembl_split as esp  # noqa: E402
import fhl2b_test as fht  # noqa: E402
import tesorter_check as tsc  # noqa: E402
import repair_audit as rau  # noqa: E402
import curation_draft as cdr  # noqa: E402
import apply_curation as apc  # noqa: E402
import label_evidence as lev  # noqa: E402
import library_provenance as lpv  # noqa: E402
import cds_masking as cdm  # noqa: E402

DATA = HERE / "data"


class NamesAndClasses(unittest.TestCase):
    def test_split_name(self):
        self.assertEqual(c.split_name("MZ_MZ4f_rnd-1_family-23#LTR/Gypsy"),
                         ("MZ_MZ4f_rnd-1_family-23", "LTR/Gypsy"))
        self.assertEqual(c.split_name("plain"), ("plain", "Unknown"))
        self.assertEqual(c.top_class("LTR/Gypsy"), "LTR")
        self.assertEqual(c.top_class("Unknown"), "Unknown")
        self.assertEqual(c.top_class("PLE/Chlamys"), "PLE")

    def test_source_of_longest_prefix_wins(self):
        self.assertEqual(c.source_of("MZ_NMetZ_rnd-1_family-1#DNA", ["MZ_MZ4f", "MZ_NMetZ"]), "MZ_NMetZ")
        self.assertEqual(c.source_of("MZ_MZ4f_x#DNA", ["MZ", "MZ_MZ4f"]), "MZ_MZ4f")
        with self.assertRaises(ValueError):
            c.source_of("YH_YH2f_x#DNA", ["MZ_MZ4f"])

    def test_word_size(self):
        self.assertEqual([c.word_size(t) for t in (0.80, 0.85, 0.90, 0.95)], [5, 6, 8, 10])
        with self.assertRaises(ValueError):
            c.word_size(0.70)


class Fasta(unittest.TestCase):
    def test_lengths_and_families(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "lib.fa"
            path.write_text(">A_rnd-1_family-1#LTR/Gypsy [ Type=LTR ]\nACGT\nAC\n>A_rnd-1_family-2\nTTTT\n")
            self.assertEqual(c.fasta_lengths(path), {"A_rnd-1_family-1#LTR/Gypsy": 6, "A_rnd-1_family-2": 4})
            fams = c.read_families(path)
            self.assertEqual(fams[0].top_class, "LTR")
            self.assertEqual(fams[1].label, "Unknown")


class Clusters(unittest.TestCase):
    def test_parse_clstr(self):
        members = c.parse_clstr(DATA / "example.clstr")
        self.assertEqual(len(members), 7)
        self.assertTrue(members[0].representative)
        self.assertIsNone(members[0].identity)
        self.assertAlmostEqual(members[1].identity, 96.50)
        self.assertAlmostEqual(members[4].identity, 88.10)
        self.assertAlmostEqual(members[5].identity, 81.00)
        self.assertEqual(members[2].cluster, 1)

    def test_parse_clstr_local_alignment_lines(self):
        # The two member lines are real CD-HIT 4.8.1 output (-G 0) from the RI_v1 comparisons;
        # the representative lines around them are made up for the test.
        members = c.parse_clstr(DATA / "cdhit_481_local.clstr")
        self.assertEqual(len(members), 4)
        self.assertEqual(members[0].name, "MZ_MZ4f_rnd-1_family-373#DNA/CMC-EnSpm")
        self.assertEqual((members[0].length, members[0].representative), (167, False))
        self.assertAlmostEqual(members[0].identity, 96.27)
        self.assertTrue(members[1].representative)
        self.assertEqual(members[2].name, "YH_YH2f_rnd-2_family-534#DNA")
        self.assertAlmostEqual(members[2].identity, 87.14)

    def test_shared_unique(self):
        members = c.parse_clstr(DATA / "example.clstr")
        families = {}
        for m in members:
            fam, label = c.split_name(m.name)
            families[m.name] = c.Family(m.name, fam, label, c.top_class(label), m.length)
        rows, columns = cl.shared_unique(members, families, "MZ_MZ4f", "MZ_NMetZ")
        table = {r[0]: dict(zip(columns, r[1:])) for r in rows}
        # clusters 0 and 2 shared; cluster 1 only A; cluster 3 only B
        self.assertEqual(table["ALL"]["clusters_shared"], 2)
        self.assertEqual(table["ALL"]["clusters_only_a"], 1)
        self.assertEqual(table["ALL"]["clusters_only_b"], 1)
        self.assertEqual(table["ALL"]["families_a_shared"], 2)
        self.assertEqual(table["ALL"]["families_b_shared"], 3)
        self.assertEqual(table["ALL"]["families_a_only"], 1)
        self.assertEqual(table["ALL"]["families_b_only"], 1)
        # cluster 2 mixes DNA and LINE (Unknown ignored): one conflicting cluster
        self.assertEqual(table["ALL"]["clusters_with_conflicting_classes"], 1)
        # the class of a cluster is its representative's
        self.assertEqual(table["DNA"]["clusters_shared"], 1)
        self.assertEqual(table["DNA"]["clusters_only_b"], 1)


class RepeatMaskerOut(unittest.TestCase):
    def test_parse_out(self):
        hits = list(c.parse_out(DATA / "example.out"))
        self.assertEqual(len(hits), 7)
        first = hits[0]
        self.assertEqual((first.score, first.divergence, first.query, first.begin, first.end),
                         (207, 18.4, "Human", 75437, 75485))
        self.assertEqual((first.query_left, first.strand, first.repeat, first.label, first.repeat_id),
                         (924515, "C", "L2c", "LINE/L2", "101"))

    def test_bed_and_check(self):
        hits = list(c.parse_out(DATA / "example.out"))
        bed = [c.hit_to_bed(h) for h in hits]
        self.assertEqual(bed[0], ["Human", "75436", "75485", "L2c", "0", "-", "LINE/L2", "18.4", "207", "101"])
        self.assertEqual(bed[1][5], "+")
        self.assertEqual(c.check_bed(bed, {"Human": 1_000_000}), [])
        self.assertTrue(c.check_bed(bed, {"Human": 76000}))       # intervals past the end
        self.assertTrue(c.check_bed(bed, {"Chimp": 1_000_000}))   # unknown sequence name

    def test_best_matches(self):
        families = {"B_f1#LINE/L2": c.Family("B_f1#LINE/L2", "B_f1", "LINE/L2", "LINE", 100),
                    "B_f2#DNA": c.Family("B_f2#DNA", "B_f2", "DNA", "DNA", 50)}
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "query.fa.out"
            out.write_text(
                "  SW  perc\nscore div.\n\n"
                "  500 10.0 0.0 0.0  q000001  1  90 (10) + A_x  LINE/L2  1 90 (0) 1\n"
                "  300 20.0 0.0 0.0  q000001  1  50 (50) + A_y  LINE/L2  1 50 (0) 2\n")
            rows = cl.best_matches(out, {"q000001": "B_f1#LINE/L2", "q000002": "B_f2#DNA"}, families, 0.8)
        self.assertEqual(rows[0][4], "A_x")          # highest score wins
        self.assertEqual(rows[0][8], "0.900")        # 90 of 100 bases
        self.assertEqual(rows[0][9], "yes")
        self.assertEqual(rows[1][4], "")             # no match
        summary = {r[1]: r for r in cl.similarity_by_class(rows, "B_in_A")}
        self.assertEqual(summary["ALL"][2:], [2, 1, 1, "10.0"])


class Intervals(unittest.TestCase):
    def test_union_length(self):
        self.assertEqual(c.union_length([("a", 0, 10), ("a", 5, 15), ("a", 20, 30), ("b", 0, 5)]), 30)
        self.assertEqual(c.union_length([("a", 0, 10), ("a", 10, 20)]), 20)
        self.assertEqual(c.union_length([("a", 0, 100), ("a", 10, 20)]), 100)

    def test_masking_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "clusters.tsv"
            table.write_text("cluster\tfamily\tsource\n"
                             "0\tA_f1#LTR\tA\n0\tB_f1#LTR\tB\n1\tA_f2#DNA\tA\n2\tB_f2#DNA\tB\n")
            unique = sm.only_in_one(table)
        self.assertEqual(unique["A"], {"A_f2"})
        self.assertEqual(unique["B"], {"B_f2"})
        bed = [("chr1", 0, 100, "A_f1", "LTR"), ("chr1", 50, 120, "A_f2", "DNA"),
               ("chr1", 500, 600, "A_f2", "DNA")]
        stats = sm.summarize(bed, unique["A"])
        self.assertEqual(stats["ALL"], (220, 170))
        self.assertEqual(stats["LTR"], (100, 0))
        self.assertEqual(stats["DNA"], (170, 170))


class Logs(unittest.TestCase):
    def test_builddatabase(self):
        text = (DATA / "builddatabase.log").read_text()
        self.assertEqual(wm.parse_builddatabase(text), (61, 972958384))

    def test_rmod_log(self):
        info = wm.parse_rmod_log((DATA / "RI_v1-rmod.log").read_text())
        self.assertEqual(info["repeatmodeler"], "2.0.9")
        self.assertEqual(info["threads"], "16")
        self.assertEqual(info["random_seed"], "1793333684")
        self.assertEqual((info["database_sequences"], info["database_bases"]), ("61", "972958384"))
        self.assertEqual(info["rounds"], 5)
        self.assertEqual(info["final_coverage"], "408053349 of 972958384 bp (41.94%)")
        self.assertEqual(info["round1_sample_bp"], "40808826")
        self.assertEqual((info["repeatscout_recon_families"], info["ltr_pipeline_families"],
                          info["ltr_redundant_removed"]), ("1787", "848", "239"))
        self.assertEqual(info["program_time"], "36:14:33")
        self.assertEqual(info["dfam"], "4.0")
        self.assertEqual(info["dfam_reference_sizes"], ["18011", "30659"])
        self.assertTrue(str(info["ltr_structural_analysis"]).startswith("Enabled ( GenomeTools 1.6.4"))
        self.assertIn("RepeatMasker 4.2.6", str(info["dependencies"]))

    def test_run_dates(self):
        info = wm.parse_rmod_log((DATA / "RI_v1-rmod.log").read_text())
        start = wm.run_start(info["rm_directory"])
        self.assertEqual(start, datetime(2026, 10, 30, 0, 14, 44))
        self.assertEqual(wm.add_duration(start, "36:14:33"), datetime(2026, 10, 31, 12, 29, 17))

    def test_yaml(self):
        text = "\n".join(wm.to_yaml({"version": "RI_v1", "n": 3, "ok": True, "none": None,
                                     "list": [{"a": "x", "b": ["p", "q"]}], "s": 'say "hi"'}))
        self.assertIn('version: "RI_v1"', text)
        self.assertIn("  - a: \"x\"", text)
        try:
            import yaml  # optional: only checks the text is valid YAML when PyYAML is present
        except ImportError:
            return
        self.assertEqual(yaml.safe_load(text)["list"][0]["b"], ["p", "q"])
        self.assertEqual(yaml.safe_load(text)["s"], 'say "hi"')


class MaskingOverlap(unittest.TestCase):
    """A masks s:0-10 (LTR) and s:20-30 (DNA); B masks s:5-25 (DNA); the genome is 100 bp."""

    def setUp(self):
        a = [("s", 0, 10, "A_f1", "LTR"), ("s", 20, 30, "A_f2", "DNA")]
        b = [("s", 5, 25, "B_f1", "DNA")]
        self.rows = cm.pair_rows("G", "A", "B", {"A": cm.masked_sets(a), "B": cm.masked_sets(b)}, 100)

    def test_subtract_length(self):
        m = c.merge_by_sequence
        self.assertEqual(c.subtract_length(m([("s", 0, 10)]), m([("s", 2, 4), ("s", 6, 8)])), 6)
        self.assertEqual(c.subtract_length(m([("s", 0, 10), ("s", 20, 30)]), m([("s", 5, 25)])), 10)
        self.assertEqual(c.subtract_length(m([("s", 0, 10)]), {}), 10)
        self.assertEqual(c.subtract_length(m([("s", 0, 10)]), m([("s", 0, 3), ("s", 2, 6), ("s", 9, 40)])), 3)

    def test_pair_rows(self):
        table = {(r[2], r[3]): (r[4], r[5]) for r in self.rows}
        self.assertEqual(table[("A", "ALL")], (20, 10))   # A masks 20; 10 of them B does not
        self.assertEqual(table[("B", "ALL")], (20, 10))
        self.assertEqual(table[("A", "LTR")], (10, 5))
        self.assertEqual(table[("A", "DNA")], (10, 5))
        self.assertEqual(table[("B", "DNA")], (20, 10))

    def test_overlap_bars(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "G.tsv"
            c.write_tsv(table, ["assembly", "pair", "library", "class", "masked_bp", "masked_bp_not_masked_by_other",
                                "genome_bp", "percent_masked", "percent_not_masked_by_other"], self.rows)
            bars = pp.overlap_bars(Path(tmp))
        both, only_a, only_b, a, b = bars["G: A vs B"]
        self.assertEqual((round(both, 3), round(only_a, 3), round(only_b, 3), a, b), (10.0, 10.0, 10.0, "A", "B"))


class Plots(unittest.TestCase):
    def test_class_composition_counts_each_masking_once(self):
        rows = [{"library_version": "RI_v1", "library_built_from": "X", "assembly": "G", "class": cls,
                 "percent_masked": pct} for cls, pct in (("DNA", "10.0"), ("Satellite", "1.0"), ("ALL", "12.0"))]
        comp = {"masking": rows}
        out = pp.class_composition([comp, comp])
        group = out["RI_v1 (X) on G"]
        self.assertEqual((group["DNA"], group["Other"], group["_all"]), (10.0, 1.0, 12.0))

    def test_figures_are_drawn(self):
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            self.skipTest("matplotlib not installed here")
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "RI_v1_vs_RI_v2"
            folder.mkdir()
            (folder / "meta.json").write_text('{"a": "RI_v1", "b": "RI_v2", "id_a": "X", "id_b": "Y"}')
            c.write_tsv(folder / "shared_unique_by_class.tsv",
                        ["threshold", "class", "clusters_shared", "clusters_only_a", "clusters_only_b"],
                        [["0.80", cls, 5, 3, 2] for cls in ("LTR", "DNA", "LINE", "SINE", "Unknown", "ALL")])
            c.write_tsv(folder / "similarity_by_class.tsv",
                        ["direction", "class", "families", "with_a_match", "match_covers_0.80",
                         "median_divergence_of_matches"],
                        [["RI_v2_in_RI_v1", "ALL", 10, 9, 6, "2.0"], ["RI_v1_in_RI_v2", "ALL", 10, 8, 5, "2.5"]])
            overlap = Path(tmp) / "overlap"
            overlap.mkdir()
            c.write_tsv(overlap / "G.tsv", ["assembly", "pair", "library", "class", "masked_bp",
                                            "masked_bp_not_masked_by_other", "genome_bp", "percent_masked",
                                            "percent_not_masked_by_other"], MaskingOverlapRows)
            out = Path(tmp) / "plots"
            pp.main(["--comparisons", str(folder), "--overlap-dir", str(overlap), "--out", str(out), "--go"])
            made = sorted(p.name for p in out.iterdir())
        self.assertIn("fig1_shared_clusters_by_threshold.png", made)
        self.assertIn("fig5_masking_overlap.pdf", made)
        self.assertNotIn("fig4_class_composition.png", made)   # no masking summary in this folder


class LabelAgreement(unittest.TestCase):
    """A: s 0-10 LTR (f1), s 20-30 DNA (f2). B: s 5-15 DNA (g1), s 20-30 DNA (g2), s 40-50 Unknown (g3)."""

    def setUp(self):
        self.a = [("s", 0, 10, "f1", "LTR/Gypsy"), ("s", 20, 30, "f2", "DNA/hAT")]
        self.b = [("s", 5, 15, "g1", "DNA/TcMar"), ("s", 20, 30, "g2", "DNA/hAT"), ("s", 40, 50, "g3", "Unknown")]
        self.m = la.class_matrix(self.a, self.b)

    def test_class_matrix_cells(self):
        self.assertEqual(self.m[("LTR", "DNA")], 5)        # 5-10
        self.assertEqual(self.m[("LTR", "unmasked")], 5)   # 0-5
        self.assertEqual(self.m[("DNA", "DNA")], 10)       # 20-30
        self.assertEqual(self.m[("DNA", "unmasked")], 0)
        self.assertEqual(self.m[("unmasked", "DNA")], 5)   # 10-15
        self.assertEqual(self.m[("unmasked", "Unknown")], 10)

    def test_agreement_counts_only_bases_masked_by_both(self):
        self.assertEqual(la.agreement(self.m), (15, 10))

    def test_discordant_family_pairs(self):
        pairs = la.discordant_families(self.a, self.b)
        self.assertEqual(dict(pairs), {("f1", "LTR/Gypsy", "g1", "DNA/TcMar"): 5})

    def test_small_classes_are_grouped_as_other(self):
        self.assertEqual([la.group(x) for x in ("Simple_repeat", "SINE?", "RC/Helitron", "LINE/L2", "Unknown", "PLE")],
                         ["Other", "SINE", "Other", "LINE", "Unknown", "LINE"])     # 2026-12-02: PLE with LINE, SINE? with SINE


def _m(name, label, length, source):
    family = name
    return ml.Member(f"{family}#{label}", family, label, label.split("/")[0], length, source)


class MergeLabelRule(unittest.TestCase):
    def test_a_no_classified_member_stays_unknown(self):
        rep = _m("A1", "Unknown", 900, "RI_v1")
        self.assertEqual(ml.cluster_label([rep, _m("B1", "Unknown", 500, "RI_v3")], rep), ("Unknown", "a"))

    def test_b_unknown_members_inherit_the_agreed_class(self):
        rep = _m("A1", "Unknown", 900, "RI_v1")
        group = [rep, _m("B1", "DNA/hAT-Ac", 500, "RI_v2"), _m("C1", "DNA/hAT-Ac", 400, "RI_v3"), _m("C2", "DNA/TcMar", 300, "RI_v3")]
        self.assertEqual(ml.cluster_label(group, rep), ("DNA/hAT-Ac", "b"))

    def test_b_keeps_the_representatives_full_label_when_its_class_is_chosen(self):
        rep = _m("A1", "LTR/Pao", 900, "RI_v1")
        group = [rep, _m("B1", "LTR/Gypsy", 500, "RI_v2"), _m("C1", "LTR/Gypsy", 400, "RI_v3")]
        self.assertEqual(ml.cluster_label(group, rep), ("LTR/Pao", "b"))

    def test_c_the_class_given_by_most_libraries_wins(self):
        rep = _m("A1", "DNA/hAT-Ac", 900, "RI_v1")
        group = [rep, _m("B1", "LTR/Gypsy", 500, "RI_v2"), _m("C1", "LTR/Gypsy", 400, "RI_v3")]
        self.assertEqual(ml.cluster_label(group, rep), ("LTR/Gypsy", "c"))

    def test_libraries_are_counted_not_families(self):
        rep = _m("A1", "DNA/hAT-Ac", 900, "RI_v1")
        group = [rep, _m("C1", "LTR/Gypsy", 500, "RI_v3"), _m("C2", "LTR/Gypsy", 400, "RI_v3")]
        self.assertEqual(ml.cluster_label(group, rep), ("DNA/hAT-Ac", "d"))   # one library each: a tie

    def test_d_tie_without_the_representative_goes_to_the_longest_member(self):
        rep = _m("A1", "Unknown", 900, "RI_v1")
        group = [rep, _m("B1", "LTR/Gypsy", 500, "RI_v2"), _m("C1", "DNA/hAT-Ac", 800, "RI_v3")]
        self.assertEqual(ml.cluster_label(group, rep), ("DNA/hAT-Ac", "d"))


class MergeOutputs(unittest.TestCase):
    def test_headers_table_and_coverage(self):
        members = {m.name: m for m in (_m("A1", "Unknown", 900, "RI_v1"), _m("B1", "LTR/Gypsy", 450, "RI_v2"),
                                       _m("C1", "DNA/hAT-Ac", 300, "RI_v3"))}
        clusters = {0: [c.ClusterMember(0, "A1#Unknown", 900, True, None), c.ClusterMember(0, "B1#LTR/Gypsy", 450, False, 91.5)],
                    1: [c.ClusterMember(1, "C1#DNA/hAT-Ac", 300, True, None)]}
        alignments = {"B1#LTR/Gypsy": (450, 1, 10, 459, "-")}
        headers, table, rules = ml.build_outputs(clusters, members, alignments)
        self.assertEqual(headers, [("A1#LTR/Gypsy", "A1#Unknown"), ("C1#DNA/hAT-Ac", "C1#DNA/hAT-Ac")])
        self.assertEqual(rules, {"b": 2})
        b1 = next(r for r in table if r[1] == "B1#LTR/Gypsy")
        self.assertEqual(b1[5:], ["91.50", "100.0", "50.0", "LTR/Gypsy", "LTR/Gypsy", "b", "no"])   # 450 of 900 bp of A1


class MergeCommand(unittest.TestCase):
    def _command(self, *extra):
        import io, contextlib, tempfile
        captured = {}
        saved = (c.run, c.library_files, c.read_families, c.version_folder)
        tmp = Path(tempfile.mkdtemp())
        def fake_run(command, go, log=None):
            captured["command"] = list(command)
            raise SystemExit(0)
        c.run = fake_run
        c.library_files = lambda v: (v, tmp / f"{v}.fa", tmp / f"{v}.fa")
        c.read_families = lambda path: [c.Family(f"{path.stem}_f1#DNA", f"{path.stem}_f1", "DNA", "DNA", 100)]
        c.version_folder = lambda v: tmp / "versions" / v
        for v in ("RI_v1", "RI_v2"):
            (tmp / f"{v}.fa").write_text(f">{v}_f1#DNA\nACGT\n")
        try:
            with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(SystemExit):
                ml.main(["--version", "RI_v9", "--sources", "RI_v1", "RI_v2", "--scratch", str(tmp / "scratch"), "--go", *extra])
        finally:
            c.run, c.library_files, c.read_families, c.version_folder = saved
        return captured["command"]

    def test_coverage_of_the_longer_sequence_is_passed_as_aL(self):
        command = self._command("--coverage-longer", "0.8")
        self.assertIn("-aL", command)
        self.assertEqual(command[command.index("-aL") + 1], "0.80")

    def test_without_the_option_no_aL_is_passed(self):
        self.assertNotIn("-aL", self._command())


class CopyNumberFilter(unittest.TestCase):
    """Consensus fam1 is 1,000 bp. RepeatMasker .out lines: + strand 'begin end (left)', C strand '(left) end begin'."""
    OUT = [
        "   SW   perc perc perc  query      position in query           matching  repeat     position in repeat",
        "  900  5.0  0.0  0.0  s1  1001  1900  (100)  +  fam1  LTR/Gypsy  1  900  (100)  1",        # 90% of it: full length
        "  500 10.0  0.0  0.0  s1  5001  5500  (100)  C  fam1  LTR/Gypsy  (0)  1000  501  2",      # fragments of one copy ...
        "  400 10.0  0.0  0.0  s1  5601  5950  (100)  C  fam1  LTR/Gypsy  (500)  500  151  2",     # ... 501-1000 + 151-500 = 85%
        "  300 25.0  0.0  0.0  s1  9001  9900  (100)  +  fam1  LTR/Gypsy  1  900  (100)  3",        # 75% identity: not full length
        "  100  2.0  0.0  0.0  s1  12001 12500 (100)  +  fam1  LTR/Gypsy  1  500  (500)  4",        # covers 50%: not full length
        "  100  2.0  0.0  0.0  s1  13001 13060 (100)  +  fam2  DNA        1  60   (0)    5",        # fam2 is 60 bp: under 80 bp
    ]

    def test_parsing_both_strands(self):
        hits = list(ml.consensus_hits(self.OUT))
        self.assertEqual(hits[0], ("fam1", "1", 900, 5.0, 1, 900))
        self.assertEqual(hits[1], ("fam1", "2", 500, 10.0, 501, 1000))

    def test_full_length_copies_join_fragments_and_apply_80_80_80(self):
        counts = ml.full_length_copies(ml.consensus_hits(self.OUT), {"fam1": 1000, "fam2": 60})
        self.assertEqual(counts["fam1"], 2)   # copies 1 and 2
        self.assertEqual(counts["fam2"], 0)


class ConcatenationTest(unittest.TestCase):
    def _tmp(self):
        import tempfile
        return Path(tempfile.mkdtemp())

    def test_fragmentation_counts_interspersed_annotations_and_elements(self):
        bed = self._tmp() / "g.bed"
        bed.write_text("#chrom\tstart\tend\tfamily\tscore\tstrand\tclass_family\tdivergence\tsw_score\trm_id\n"
                       "chr1\t0\t100\tfamA\t0\t+\tLTR/Gypsy\t5\t300\t1\n"
                       "chr1\t150\t250\tfamA\t0\t+\tLTR/Gypsy\t5\t280\t1\n"      # second fragment of element 1
                       "chr1\t300\t330\t(CA)n\t0\t+\tSimple_repeat\t2\t40\t2\n"  # left out
                       "chr2\t0\t50\tfamB\t0\t+\tDNA/hAT\t9\t200\t1\n")         # element 1 of another sequence
        self.assertEqual(cc.fragmentation(bed), {"annotations": 3, "elements": 2, "median_length": 100})

    def test_cluster_members_keeps_clusters_of_two_or_more(self):
        table = self._tmp() / "cluster_table.tsv"
        table.write_text("cluster\tfamily\tsource\n0\tA_rnd-1_family-1#LTR/Gypsy\tRI_v1\n"
                         "0\tB_rnd-1_family-7#LTR/Gypsy\tRI_v2\n1\tC_rnd-2_family-4#DNA\tRI_v3\n")
        self.assertEqual(cc.cluster_members(table), {"A_rnd-1_family-1": "0", "B_rnd-1_family-7": "0"})

    def test_family_split(self):
        member_of = {"f1": "0", "f2": "0", "f3": "1", "f4": "1", "f5": "1"}
        rows = [("s", 0, 90, "f1", "LTR"), ("s", 100, 110, "f2", "LTR"), ("s", 200, 240, "f3", "DNA"),
                ("s", 300, 335, "f4", "DNA"), ("s", 400, 425, "f5", "DNA"), ("s", 500, 600, "other", "LINE")]
        split = cc.family_split(rows, member_of)
        self.assertEqual(dict(split["0"]), {"f1": 90, "f2": 10})
        s = cc.split_summary(split)
        self.assertEqual((s["clusters"], s["bp"], s["clusters_no_member_half"], s["bp_no_member_half"], s["clusters_two_members_10pct"]),
                         (2, 200, 1, 100, 2))
        self.assertAlmostEqual(s["top_member_share"], (90 + 40) / 200)

    def test_run_minutes_from_the_run_record(self):
        scratch = self._tmp()
        folder = scratch / "RI_v8" / "masking" / "DT_004f"
        folder.mkdir(parents=True)
        (folder / "run_record.json").write_text('{"started": "2026-11-17 10:05", "finished": "2026-11-17 14:35"}')
        self.assertEqual(cc.run_minutes(scratch, "RI_v8", "DT_004f"), 270)
        self.assertIsNone(cc.run_minutes(scratch, "RI_v5", "DT_004f"))


class KnownInsertionsTest(unittest.TestCase):
    GFF = [
        "##gff-version 3",
        "chr1\tRefSeq\tgene\t101\t600\t.\t+\t.\tID=gene-rx1;Name=rx1;gene=rx1",
        "chr1\tRefSeq\tmRNA\t101\t600\t.\t+\t.\tID=rna-1;Parent=gene-rx1",
        "chr1\tRefSeq\texon\t101\t200\t.\t+\t.\tParent=rna-1",
        "chr1\tRefSeq\texon\t301\t400\t.\t+\t.\tParent=rna-1",
        "chr1\tRefSeq\tCDS\t151\t200\t.\t+\t0\tParent=rna-1",
        "chr1\tRefSeq\tCDS\t301\t350\t.\t+\t1\tParent=rna-1",
        "chr2\tRefSeq\tgene\t500\t1100\t.\t-\t.\tID=gene-mitfa;Name=mitfa;gene=mitfa",
        "chr2\tRefSeq\tmRNA\t500\t1100\t.\t-\t.\tID=rna-2;Parent=gene-mitfa",
        "chr2\tRefSeq\texon\t1000\t1100\t.\t-\t.\tParent=rna-2",
        "chr2\tRefSeq\texon\t800\t900\t.\t-\t.\tParent=rna-2",
        "chr2\tRefSeq\texon\t500\t600\t.\t-\t.\tParent=rna-2",
        "chr2\tRefSeq\tCDS\t800\t1050\t.\t-\t0\tParent=rna-2",
        "chr2\tRefSeq\tgene\t5\t50\t.\t+\t.\tID=gene-other;Name=other",
    ]

    def test_gene_models_and_regions(self):
        genes = {g["name"]: g for g in ki.read_gene_models(self.GFF, ki.GENES)}
        self.assertEqual(set(genes), {"rx1", "mitfa"})
        self.assertEqual(ki.intron1(genes["rx1"]["transcripts"]["rna-1"]["exons"], "+"), (200, 300))
        self.assertEqual(ki.intron1(genes["mitfa"]["transcripts"]["rna-2"]["exons"], "-"), (900, 999))   # between the two highest exons
        self.assertEqual(ki.regions(genes["rx1"], 100), [(50, 150)])                                   # 100 bp 5' of the CDS start (151)
        self.assertEqual(ki.upstream(genes["mitfa"]["transcripts"]["rna-2"]["cds"], "-", 100), (1050, 1150))
        self.assertEqual(ki.regions(genes["mitfa"], 100), [(900, 999)])

    def test_annotations_are_clipped_to_the_region(self):
        rows = [("chr2", 850, 950, "fA", "LINE/Rex-Babar"), ("chr2", 980, 1200, "fB", "DNA/hAT"), ("chr1", 900, 990, "fC", "LTR")]
        self.assertEqual(ki.annotations_in(rows, "chr2", 900, 999),
                         [(900, 950, "fA", "LINE/Rex-Babar"), (980, 999, "fB", "DNA/hAT")])


class OwnGenomeLossTest(unittest.TestCase):
    def test_lost_bases_per_family(self):
        own = [("s", 0, 100, "fA", "LTR/Gypsy"), ("s", 200, 300, "fB", "DNA/hAT"), ("t", 0, 10, "fC", "Unknown")]
        merged = [("s", 50, 250, "x", "LTR/Gypsy")]
        lost = ogl.lost_by_family(own, merged)
        self.assertEqual(dict(lost), {("fA", "LTR/Gypsy"): 50, ("fB", "DNA/hAT"): 50, ("fC", "Unknown"): 10})

    def test_cluster_info(self):
        import tempfile
        table = Path(tempfile.mkdtemp()) / "cluster_table.tsv"
        table.write_text("cluster\tfamily\trepresentative\tcluster_label\n"
                         "0\tA_f1#LTR/Gypsy\tyes\tLTR/Gypsy\n0\tB_f7#LTR/Gypsy\tno\tLTR/Gypsy\n1\tC_f4#DNA\tyes\tDNA\n")
        info = ogl.cluster_info(table)
        self.assertEqual(info["B_f7"], {"cluster": "0", "role": "member", "size": 2, "representative": "A_f1", "cluster_label": "LTR/Gypsy"})
        self.assertEqual(info["C_f4"]["role"], "representative")


class ChromosomeMaskingTest(unittest.TestCase):
    REPORT = [
        '{"chrName": "3", "role": "assembled-molecule", "genbankAccession": "CM3.1", "refseqAccession": "NC_3.1", "length": 1000}',
        '{"chrName": "13", "role": "assembled-molecule", "genbankAccession": "CM13.1", "refseqAccession": "NC_13.1", "length": 500}',
        '{"chrName": "Un", "role": "unplaced-scaffold", "genbankAccession": "JA1.1", "length": 100}',
    ]

    def test_names_and_lg3(self):
        genbank, refseq = chm.chromosome_names(self.REPORT)
        self.assertEqual(genbank, {"CM3.1": ("3", 1000), "CM13.1": ("13", 500), "JA1.1": ("unplaced", 100)})
        self.assertEqual(refseq, {"NC_3.1": ("3", 1000), "NC_13.1": ("13", 500)})
        self.assertTrue(all(chm.LG3.match(x) for x in ("3", "LG3", "chr03")))
        self.assertFalse(any(chm.LG3.match(x) for x in ("13", "LG13", "23")))

    def test_per_chromosome(self):
        genbank, _ = chm.chromosome_names(self.REPORT)
        raw = [("CM3.1", 0, 100, "f", "LTR/Gypsy", 300), ("CM3.1", 50, 150, "g", "DNA/hAT", 200), ("JA1.1", 0, 10, "h", "Unknown", 50)]
        stats = chm.per_chromosome(genbank, raw, [("CM3.1", 0, 100, "f", "LTR/Gypsy"), ("CM3.1", 100, 150, "g", "DNA/hAT"),
                                                 ("JA1.1", 0, 10, "h", "Unknown")])
        self.assertEqual((stats["3"]["length"], stats["3"]["masked"], stats["3"]["LTR"], stats["3"]["DNA"]), (1000, 150, 100, 50))
        self.assertEqual((stats["unplaced"]["length"], stats["unplaced"]["masked"]), (100, 10))
        self.assertEqual(stats["13"]["masked"], 0)


class DivergenceLandscapeTest(unittest.TestCase):
    def test_bins_and_median(self):
        lines = ["#chrom\tstart\tend\tfamily\tscore\tstrand\tclass_family\tdivergence\tsw_score\trm_id",
                 "s\t0\t100\tf\t0\t+\tLTR/Gypsy\t2.5\t300\t1",
                 "s\t100\t130\tg\t0\t+\tLTR/Gypsy\t12.0\t200\t2",
                 "s\t200\t210\t(CA)n\t0\t+\tSimple_repeat\t1.0\t20\t3",
                 "s\t300\t400\th\t0\t+\tDNA/hAT\t70.0\t100\t4"]
        land = dl.landscape(lines, 1.0, 50.0)
        self.assertEqual(dict(land["LTR"]), {2.0: 100, 12.0: 30})
        self.assertEqual(dict(land["DNA"]), {50.0: 100})     # everything from 50% on goes to the last bin
        self.assertNotIn("Other", land)                       # simple repeats left out
        self.assertEqual(dl.weighted_median(land["LTR"]), 2.0)


class FamilyRecoveryTest(unittest.TestCase):
    def test_parsing_both_strands(self):
        lines = ["  500  2.0  0.0  0.0  q000001  1  980  (0)  +  CICH1  DNA/hAT  1  980  (20)  1",
                 "  400  3.0  0.0  0.0  q000002  1  500  (0)  C  CICH1  DNA/hAT  (500)  500  1  2"]
        self.assertEqual(fr.parse_hits(lines), [("q000001", "CICH1", 98.0, 1, 980), ("q000002", "CICH1", 97.0, 1, 500)])

    def test_flynn_categories(self):
        perfect = [("q1", "F", 98.0, 1, 980)]
        good = [("q1", "F", 99.0, 1, 500), ("q2", "F", 99.0, 480, 1000)]
        present = [("q1", "F", 85.0, 1, 900)]
        absent = [("q1", "F", 99.0, 1, 600)]
        self.assertEqual(fr.classify(perfect, 1000)["category"], "perfect")
        self.assertEqual(fr.classify(good, 1000)["category"], "good")
        self.assertEqual(fr.classify(present, 1000)["category"], "present")
        self.assertEqual(fr.classify(absent, 1000)["category"], "not found")
        self.assertEqual(fr.classify([], 1000)["category"], "not found")
        best = fr.classify(good, 1000)
        self.assertEqual((best["sequences_80"], round(best["coverage_95"], 3)), (2, 1.0))


class InsertionSitesTest(unittest.TestCase):
    H = ins.Hit

    def test_probes_are_plain_sequence(self):
        for s in (ins.MITFA_LEFT, ins.MITFA_RIGHT, ins.RX1_LEFT, ins.RX1_RIGHT, ins.TBX2A_REGION):
            self.assertTrue(set(s) <= set("ACGT"))
        self.assertEqual((len(ins.MITFA_LEFT), len(ins.MITFA_RIGHT), len(ins.RX1_LEFT), len(ins.RX1_RIGHT), len(ins.TBX2A_REGION)),
                         (294, 215, 100, 104, 1332))

    def test_site_between_flanks_on_both_strands(self):
        # + strand: left flank ends at 1,000 (its last 4 bases unaligned), right flank starts at 2,409 (its first 2 unaligned)
        left = self.H("mitfa_left", "chr5", 99.0, 1, 290, 711, 1000, 500.0, 294)
        right = self.H("mitfa_right", "chr5", 99.0, 3, 215, 2409, 2621, 400.0, 215)
        self.assertEqual(ins.site_between(left, right), (1004, 2406))      # 1,402 bases between the flanks
        # - strand: the right flank lies at lower coordinates
        left_m = self.H("mitfa_left", "chr5", 99.0, 1, 294, 3000, 2707, 500.0, 294)
        right_m = self.H("mitfa_right", "chr5", 99.0, 1, 215, 2706, 2492, 400.0, 215)
        self.assertEqual(ins.site_between(left_m, right_m), (2706, 2706))  # adjacent: nothing between
        self.assertIsNone(ins.site_between(left, right_m))                  # different strands
        far = self.H("mitfa_right", "chr5", 99.0, 1, 215, 50000, 50214, 400.0, 215)
        self.assertIsNone(ins.site_between(left, far))                      # too far apart

    def test_best_site_and_state(self):
        hits = [self.H("rx1_left", "c", 98.0, 1, 100, 101, 200, 180.0, 100), self.H("rx1_right", "c", 98.0, 1, 104, 615, 718, 190.0, 104),
                self.H("rx1_left", "c", 91.0, 1, 100, 9001, 9100, 120.0, 100)]          # a weaker copy elsewhere
        _s, left, right, (start, end) = ins.best_site(hits, "rx1_left", "rx1_right")
        self.assertEqual((left.sstart, end - start), (101, 414))
        states = ins.FLANKED["rx1"][3]
        self.assertEqual([ins.state_of(n, states) for n in (0, 414, 780, 2000)],
                         ["deletion (as M. zebra)", "ancestral (413 bp)", "insertion (413 + 268-421 bp)", "other (2,000 bp)"])
        self.assertEqual(ins.state_of(1410, ins.FLANKED["mitfa"][3]), "insertion (1,408 bp published)")

    def test_tbx2a_locus_is_where_the_unique_part_aligns(self):
        hits = [self.H("tbx2a_region", "c10", 99.0, 1, 1332, 50001, 51332, 2000.0, 1332),   # the locus: the whole probe
                self.H("tbx2a_region", "c10", 95.0, 300, 1332, 90001, 91033, 1500.0, 1332),  # another copy of the repeat part
                self.H("tbx2a_region", "c10", 94.0, 300, 1332, 120001, 121033, 1400.0, 1332)]
        seq, start, end, aligned, unique, repeated = ins.tbx2a_locus(hits)
        self.assertEqual((seq, start, end, aligned, unique, repeated), ("c10", 50000, 51332, 1332, 299, 1033))

    def test_chromosomes_are_written_out_of_the_genome(self):
        import gzip
        import tempfile
        d = Path(tempfile.mkdtemp())
        with gzip.open(d / "g.fna.gz", "wt") as f:
            f.write(">CM5.1 chromosome 5\nACGT\nAC\n>CM9.1\nGGGG\n>CM10.1\nTTTT\n")
        (d / "r.jsonl").write_text('{"chrName": "LG5", "role": "assembled-molecule", "genbankAccession": "CM5.1"}\n'
                                   '{"chrName": "9", "role": "assembled-molecule", "genbankAccession": "CM9.1"}\n'
                                   '{"chrName": "10", "role": "assembled-molecule", "genbankAccession": "CM10.1"}\n')
        found = ins.chromosome_sequences(d / "g.fna.gz", d / "r.jsonl", {"5": d / "c5.fa", "10": d / "c10.fa", "23": d / "c23.fa"})
        self.assertEqual(found, {"5": "CM5.1", "10": "CM10.1"})
        self.assertEqual((d / "c5.fa").read_text(), ">CM5.1\nACGT\nAC\n")


class ChromosomeGapsTest(unittest.TestCase):
    def test_gaps_and_non_gap_shares(self):
        gaps = chm.gap_counts([">s1 x", "ACGTNNNN", "nnAC", ">s2", "ACGT"])
        self.assertEqual(dict(gaps), {"s1": 6, "s2": 0})
        names = {"s1": ("3", 12), "s2": ("4", 4)}
        stats = chm.per_chromosome(names, [("s1", 0, 3, "f", "LTR", 100)], [("s1", 0, 3, "f", "LTR")], gaps)
        self.assertEqual((stats["3"]["length"], stats["3"]["gaps"], stats["3"]["masked"]), (12, 6, 3))


class FamilyProfileTest(unittest.TestCase):
    def test_annotations_and_arrays(self):
        lines = ["#chrom\tstart\tend\tfamily\tscore\tstrand\tclass_family\tdivergence\tsw_score\trm_id",
                 "s\t0\t5000\tF\t0\t+\tUnknown\t3.5\t9\t1", "s\t5500\t30000\tF\t0\t+\tUnknown\t3.2\t9\t2",
                 "s\t40000\t41000\tF\t0\t+\tUnknown\t8.0\t9\t3", "s\t100\t200\tG\t0\t+\tDNA\t1.0\t9\t4"]
        anns = fp.family_annotations(lines, "F")
        self.assertEqual(len(anns), 3)
        self.assertEqual(fp.arrays(anns, 1000), [("s", 0, 30000, 2, 29500), ("s", 40000, 41000, 1, 1000)])

    def test_period_from_self_matches(self):
        # a 3,000 bp consensus made of a 1,000 bp unit three times: off-diagonal matches at offsets 1,000 and 2,000
        hits = [(1, 3000, 1, 3000), (1, 2000, 1001, 3000), (1001, 3000, 1, 2000), (1, 1000, 2001, 3000), (2001, 3000, 1, 1000)]
        self.assertEqual(fp.period(hits, 3000), (1000, 3000))
        self.assertEqual(fp.period([(1, 3000, 1, 3000)], 3000), (0, 0))


class CompositeFamiliesTest(unittest.TestCase):
    ARGS = __import__("argparse").Namespace(min_identity=90.0, min_length=300, min_entry=0.8, min_family=0.8)

    def test_parsing_and_joining_fragments(self):
        lines = ["  900  2.0  0.0  0.0  q000001  101  500  (3500)  +  hAT-8_AFC  DNA/hAT-Ac  1  400  (728)  1",
                 "  900  4.0  0.0  0.0  q000001  601  1300  (2700)  C  hAT-8_AFC  DNA/hAT-Ac  (0)  1128  429  1"]
        hits = cf.parse_hits(lines)
        self.assertEqual(hits[1], ("q000001", "hAT-8_AFC", "DNA/hAT-Ac", 96.0, 601, 1300, 429, 1128))
        m = cf.join_matches(hits, {"hAT-8_AFC": 1128})[("q000001", "hAT-8_AFC")]
        self.assertEqual(m["query_bp"], 1100)
        self.assertAlmostEqual(m["entry_share"], 1100 / 1128)   # entry bases 1-400 and 429-1128
        self.assertAlmostEqual(m["identity"], (98.0 * 400 + 96.0 * 700) / 1100)

    def test_classes_of_match(self):
        m = lambda label, ident, qbp, share: {"label": label, "identity": ident, "query_bp": qbp, "entry_share": share}
        A = self.ARGS
        self.assertEqual(cf.classify("LTR/Gypsy", 6000, m("DNA/hAT-Ac", 97.6, 1100, 0.97), A), "composite")
        self.assertEqual(cf.classify("LINE/L2", 1200, m("DNA/hAT-Ac", 97.0, 1100, 0.97), A), "relabel")   # 92% of the family
        self.assertEqual(cf.classify("Unknown", 1200, m("DNA/hAT-Ac", 97.0, 1100, 0.97), A), "unknown")
        self.assertEqual(cf.classify("LTR/Gypsy", 6000, m("DNA/hAT-Ac", 97.0, 400, 0.35), A), "partial")
        self.assertEqual(cf.classify("DNA/hAT-Charlie", 6000, m("DNA/hAT-Ac", 97.0, 1100, 0.97), A), "")  # same class group
        self.assertEqual(cf.classify("LTR/Gypsy", 6000, m("DNA/hAT-Ac", 85.0, 1100, 0.97), A), "")        # identity too low
        self.assertEqual(cf.classify("LTR/Gypsy", 6000, m("DNA/hAT-Ac", 97.0, 250, 0.97), A), "")         # too short


class CuratedAnnotationTest(unittest.TestCase):
    def test_curated_entries_written_once(self):
        import tempfile
        d = Path(tempfile.mkdtemp())
        (d / "rb.fa").write_text(">A#DNA/hAT\nACGT\nAC\n>B#LINE/L2\nGGG\n>A#DNA/hAT\nTTTTTTTT\n>C#LTR\nCC\n")
        lengths, dups = ca.write_curated(d / "rb.fa", {"A", "C"}, d / "out.fa")
        self.assertEqual((lengths, dups), ({"A": 6, "C": 2}, ["A"]))
        self.assertEqual((d / "out.fa").read_text(), ">A#DNA/hAT\nACGT\nAC\n>C#LTR\nCC\n")

    def test_overlaps(self):
        a = [("s", 0, 100, "cur1", "DNA/hAT"), ("s", 200, 300, "cur2", "LINE/L2"), ("t", 0, 50, "cur3", "DNA")]
        b = [("s", 50, 120, "f1", "LTR/Gypsy"), ("s", 120, 250, "f2", "DNA"), ("s", 290, 400, "f3", "LINE")]
        got = [(ra[3], rb[3], n) for ra, rb, n in ca.overlaps(a, b)]
        self.assertEqual(got, [("cur1", "f1", 50), ("cur2", "f2", 50), ("cur2", "f3", 10)])


class SiteAnnotationTest(unittest.TestCase):
    def test_sites_and_cutting(self):
        import gzip
        import io
        import tempfile
        tsv = io.StringIO("assembly\tlocus\tseq\tstart\tend\tlength\n"
                          "MC\tmitfa\tchr5\t4\t10\t6\nMZ\trx1\tchr23\t7\t7\t0\nRC\ttbx2a\t\t\t\t\n")
        sites = sa.read_sites(tsv)
        self.assertEqual(sites, [("MC", "mitfa", "chr5", 4, 10)])
        d = Path(tempfile.mkdtemp())
        with gzip.open(d / "g.fna.gz", "wt") as f:
            f.write(">chr1\nAAAA\n>chr5 x\nACGTAC\nGTACGT\n")
        self.assertEqual(sa.cut_sites(d / "g.fna.gz", sites), {sites[0]: "ACGTAC"})
        hits = sa.parse_hits(["  300  4.0  0.0  0.0  site1  3  500  (0)  +  REX1-2_AFC  LINE/Rex-Babar  1  498  (10)  1"])
        self.assertEqual(hits, [("site1", 3, 500, "REX1-2_AFC", "LINE/Rex-Babar", 96.0)])


class MergedVersionLookup(unittest.TestCase):
    def test_a_merged_version_uses_its_own_library(self):
        import tempfile
        root = Path(tempfile.mkdtemp())
        lib = root / "RI_v4" / "library"
        lib.mkdir(parents=True)
        (lib / "RI_v4-families.prefixed.fa").write_text(">A1#LTR/Gypsy\nACGT\n")
        (lib / "merge_record.json").write_text("{}")
        saved = c.version_folder
        c.version_folder = lambda version: root / version
        try:
            build_id, original, prefixed = c.library_files("RI_v4")
        finally:
            c.version_folder = saved
        self.assertEqual((build_id, original, prefixed), ("RI_v4", lib / "RI_v4-families.prefixed.fa", lib / "RI_v4-families.prefixed.fa"))


class CuratedVersionLookup(unittest.TestCase):
    def test_an_imported_curated_version_uses_its_own_library(self):
        import tempfile
        root = Path(tempfile.mkdtemp())
        lib = root / "RI_v10" / "library"
        lib.mkdir(parents=True)
        (lib / "RI_v10-families.prefixed.fa").write_text(">A1#LTR/Gypsy\nACGT\n")
        (lib / "curation_record.json").write_text("{}")
        saved = c.version_folder
        c.version_folder = lambda version: root / version
        try:
            self.assertEqual(c.library_files("RI_v10"), ("RI_v10", lib / "RI_v10-families.prefixed.fa",
                                                         lib / "RI_v10-families.prefixed.fa"))
        finally:
            c.version_folder = saved

    def test_origin_reads_both_spellings(self):
        self.assertEqual(c.origin("MZ_MZ4f_ltr-1_family-769"), "LTR pipeline")
        self.assertEqual(c.origin("MZ_MZ4f_ltr_1_family_769_01"), "LTR pipeline")     # TEtrimmer's renaming
        self.assertEqual(c.origin("MZ_MZ4f_rnd-5_family-9801"), "RepeatScout/RECON")


class CurateLibraryTest(unittest.TestCase):
    def fams(self):
        out = []
        for cls, n in (("DNA/hAT", 50), ("LINE/L2", 30), ("Unknown", 20)):
            for i in range(n):
                name = f"X_rnd-1_family-{cls[:3]}{i}"
                out.append(c.Family(f"{name}#{cls}", name, cls, c.top_class(cls), 100))
        return out

    def test_stratified_sample_with_included_families(self):
        from collections import Counter
        fams = self.fams()
        got = cur.stratified_sample(fams, 10, ["X_rnd-1_family-DNA7", "absent_family"], seed=1)
        self.assertEqual(len(got), 10)
        self.assertEqual(got[0].family, "X_rnd-1_family-DNA7")              # included families come first
        rest = Counter(la.group(f.label) for f in got[1:])                   # 9 of 99: 4.5 / 2.7 / 1.8 -> 4 / 3 / 2
        self.assertEqual((rest["DNA"], rest["LINE"], rest["Unknown"]), (4, 3, 2))
        self.assertEqual([f.name for f in got], [f.name for f in cur.stratified_sample(fams, 10, ["X_rnd-1_family-DNA7"], 1)])
        self.assertEqual(len({f.name for f in got}), 10)

    def test_commands_use_the_tools_own_options(self):
        import argparse
        args = argparse.Namespace(tool="mchelper", conda="conda", env="repeat_family_merging_mchelper", threads=16,
                                  mchelper_dir=Path("/t/MCHelper"), busco=Path("/t/b.hmm"), pfam_dir=Path("/t/pfam"))
        cmd = cur.tool_command(args, Path("/w/input.fa"), Path("/w/g.fna"), Path("/w/out"), Path("/w"))
        self.assertEqual(cmd[:8], ["nice", "-n", "10", "conda", "run", "-n", "repeat_family_merging_mchelper", "--no-capture-output"])
        for pair in (["-r", "A"], ["-a", "F"], ["--te_aid", "N"], ["-t", "16"], ["--input_type", "fasta"], ["-b", "/t/b.hmm"]):
            self.assertIn(pair, [cmd[i:i + 2] for i in range(len(cmd) - 1)])
        args.tool, args.env = "tetrimmer", "repeat_family_merging_tetrimmer"
        cmd = cur.tool_command(args, Path("/w/input.fa"), Path("/w/g.fna"), Path("/w/out"), Path("/w"))
        self.assertIn("TEtrimmer", cmd)
        self.assertIn("--classify_all", cmd)
        for pair in (["-pd", "/t/pfam"], ["-t", "16"], ["-l", "/w/tetrimmer.log"], ["-o", "/w/out"]):
            self.assertIn(pair, [cmd[i:i + 2] for i in range(len(cmd) - 1)])


class ImportCuratedTest(unittest.TestCase):
    def test_mchelper_labels_in_repeatmasker_form(self):
        cases = {"CLASSI/LTR/GYPSY": "LTR/Gypsy", "CLASSI/LINE": "LINE", "CLASSI/LINE/JOCKEY": "LINE/I-Jockey",
                 "CLASSII/TIR": "DNA", "CLASSII/TIR/P": "DNA/P", "CLASSII/TIR/TC1-MARINER": "DNA/TcMar",
                 "CLASSII/HELITRON": "RC/Helitron", "CLASSI": "Unknown", "CLASSII": "Unknown",
                 "CLASSI/XYZ/ABC": "Unknown", "Unclassified": "Unknown", "LTR/Gypsy": "LTR/Gypsy", "": "Unknown"}
        for wicker, expected in cases.items():
            self.assertEqual(imc.mchelper_label(wicker), expected, wicker)

    def test_tetrimmer_headers_and_names(self):
        lines = [">rnd_1_family_188#LTR/Gypsy\tTEtrimmer\tPerfect\n", "ACGT\n", "AC\n",
                 ">rnd_1_family_188#DNA/hAT\tTEtrimmer\tGood\n", "GG\n", ">odd:name|x#Unknown\n", "T\n"]
        records, rows = imc.convert(lines, "tetrimmer")
        self.assertEqual(records, [("rnd_1_family_188", "LTR/Gypsy", "ACGTAC"), ("rnd_1_family_188_dup2", "DNA/hAT", "GG"),
                                   ("odd_name_x", "Unknown", "T")])
        self.assertEqual(rows[0], ["rnd_1_family_188", "LTR/Gypsy", "rnd_1_family_188", "LTR/Gypsy", "TEtrimmer Perfect", 6])

    def test_mchelper_records(self):
        records, rows = imc.convert([">MZ_rnd-1_family-56_inc#CLASSI/LINE\n", "AAA\n"], "mchelper")
        self.assertEqual(records, [("MZ_rnd-1_family-56_inc", "LINE", "AAA")])
        self.assertEqual(rows[0][2:5], ["MZ_rnd-1_family-56_inc", "CLASSI/LINE", "incomplete"])


class CompareVariantsTest(unittest.TestCase):
    def test_formatting(self):
        self.assertEqual((cv.fmt(None), cv.fmt(12.3456), cv.fmt(7), cv.fmt("4/1/2/0")), ("-", "12.35", "7", "4/1/2/0"))
        self.assertIsNone(cv.pct(3, 0))
        self.assertAlmostEqual(cv.pct(1, 4), 25.0)


class ReferenceGenomesTest(unittest.TestCase):
    def test_registry_fallbacks_and_refusal(self):
        import os
        import tempfile
        d = Path(tempfile.mkdtemp())
        (d / "config").mkdir()
        (d / "config" / "genome_panel_P1.tsv").write_text("panel_version\tid\taccession_genbank\nP1\tAC_fAstCal68\tGCA_964374335.1\n")
        (d / "reference_genomes.tsv").write_text("id\tspecies\taccession\tassembly_name\tsource\tpurpose\tadded\n"
                                                 "AC_fAstCal1_2\tA. calliptera\tGCF_900246225.1\tfAstCal1.2\tNCBI\tcomparison\t2026-11-23\n")
        saved = (c.REFERENCES_FILE, os.environ.get("GA_CONFIG_DIR"), os.environ.get("GA_REPEATS_SCRATCH"))
        c.REFERENCES_FILE = d / "reference_genomes.tsv"
        os.environ["GA_CONFIG_DIR"], os.environ["GA_REPEATS_SCRATCH"] = str(d / "config"), str(d / "scratch")
        try:
            self.assertTrue(c.is_reference("AC_fAstCal1_2"))
            self.assertFalse(c.is_reference("AC_fAstCal68"))
            self.assertEqual(c.panel_accession("AC_fAstCal68"), "GCA_964374335.1")        # the panel first
            self.assertEqual(c.panel_accession("AC_fAstCal1_2"), "GCF_900246225.1")       # then the references
            self.assertEqual(c.genome_path("AC_fAstCal1_2", "GCF_900246225.1"),
                             d / "scratch" / "references" / "AC_fAstCal1_2" / "genome.fna.gz")
            with self.assertRaises(SystemExit):
                c.panel_accession("XX_none")
        finally:
            c.REFERENCES_FILE = saved[0]
            for key, value in (("GA_CONFIG_DIR", saved[1]), ("GA_REPEATS_SCRATCH", saved[2])):
                if value is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = value

    def test_ncbi_folder_and_checksums(self):
        self.assertEqual(fref.folder_url("https://ftp.ncbi.nlm.nih.gov/genomes/all/", "GCF_900246225.1", "fAstCal1.2"),
                         "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/900/246/225/GCF_900246225.1_fAstCal1.2/")
        with self.assertRaises(ValueError):
            fref.folder_url("x", "PRJEB80761", "y")
        md5 = fref.parse_md5("abc123  ./GCF_1_x_genomic.fna.gz\ndef456  ./md5checksums.txt\n")
        self.assertEqual(md5["GCF_1_x_genomic.fna.gz"], "abc123")


class TeCompositionTest(unittest.TestCase):
    def test_classes_as_repeatmasker_summarises_them(self):
        cases = {"DNA/hAT-Ac": "DNA", "DNA?/hAT?": "DNA", "PLE/Penelope": "LINE", "LINE/L2": "LINE", "RC/Helitron": "RC",
                 "Retroposon/L1-dep": "Retroposon", "Unknown": "Unknown", "Satellite": "Satellite",
                 "Simple_repeat": "Simple_repeat", "Low_complexity": "Low_complexity", "tRNA": "small RNA",
                 "rRNA": "small RNA", "ARTEFACT": "other"}
        for label, expected in cases.items():
            self.assertEqual(tc.category(label), expected, label)

    def test_composition_counts_each_base_once(self):
        rows = [("s", 0, 100, "f1", "DNA/hAT"), ("s", 100, 150, "f2_hostgene-NLR", "LTR/Gypsy"),
                ("s", 150, 170, "(CA)n", "Simple_repeat"), ("s", 200, 260, "f3", "Unknown")]
        got = tc.composition(rows)
        self.assertEqual((got["TEs"], got["DNA"], got["LTR"], got["Unknown"], got["Simple_repeat"], got["gene-derived (tagged)"]),
                         (210, 100, 50, 60, 20, 50))


class CurationReportTest(unittest.TestCase):
    def test_tracing_outputs_to_inputs(self):
        inputs = {cur.normalize(n): n for n in ("MZ_MZ4f_ltr-1_family-20", "MZ_MZ4f_ltr-1_family-120",
                                                "MZ_MZ4f_ltr-1_family-168", "MZ_MZ4f_rnd-5_family-9801")}
        cases = {"MZ_MZ4f_ltr_1_family_20": "MZ_MZ4f_ltr-1_family-20",          # a family numbered 20, not a suffix
                 "MZ_MZ4f_ltr_1_family_120_01": "MZ_MZ4f_ltr-1_family-120",     # TEtrimmer's subfamily
                 "MZ_MZ4f_ltr-1_family-168_s_1_s_2": "MZ_MZ4f_ltr-1_family-168",  # MCHelper's split, twice
                 "MZ_MZ4f_ltr-1_family-120_inc": "MZ_MZ4f_ltr-1_family-120",    # MCHelper's incomplete
                 "MZ_MZ4f_rnd_5_family_9801": "MZ_MZ4f_rnd-5_family-9801", "MZ_MZ4f_ltr_1_family_99": None}
        for out, expected in cases.items():
            self.assertEqual(cur.source_family(out, inputs), expected, out)
        self.assertEqual((cur.rm_class("mchelper", "CLASSII/HELITRON"), cur.rm_class("tetrimmer", "LTR/Gypsy")), ("RC", "LTR"))

    def test_fates(self):
        inputs = [("X_rnd-1_family-1", "LTR/Gypsy", "", "ACGT"), ("X_rnd-1_family-2", "Unknown", "", "AAAA"),
                  ("X_rnd-1_family-3", "DNA/hAT", "", "CCCC"), ("X_rnd-1_family-4", "LINE/L2", "", "GGGG")]
        outputs = [("X_rnd_1_family_1", "LTR/Gypsy", "TEtrimmer Perfect", "ACGT"),
                   ("X_rnd_1_family_2", "DNA/hAT", "TEtrimmer Good", "AAAAAA"),
                   ("X_rnd_1_family_3", "DNA/hAT", "TEtrimmer Good", "CC"), ("X_rnd_1_family_3_01", "LTR", "", "CCC")]
        result, orphans = crep.fates("tetrimmer", inputs, outputs)
        self.assertEqual([result[n]["fate"] for n in ("X_rnd-1_family-1", "X_rnd-1_family-2", "X_rnd-1_family-3", "X_rnd-1_family-4")],
                         ["unchanged", "changed", "split", "absent"])
        self.assertEqual(result["X_rnd-1_family-3"]["labels_after"], ["DNA/hAT", "LTR"])
        self.assertEqual(orphans, [])
        result, _ = crep.fates("mchelper", [("Y_ltr-1_family-9", "Unknown", "", "AC")], [("Y_ltr-1_family-9#x", "CLASSII/HELITRON", "", "AC")])
        self.assertEqual(result["Y_ltr-1_family-9"]["labels_after"], ["RC/Helitron"])

    def test_headers_with_and_without_evaluation(self):
        import tempfile
        p = Path(tempfile.mkdtemp()) / "lib.fa"
        p.write_text(">A_1#LTR/Gypsy\tTEtrimmer\tGood\nacgt\nAC\n>B_2#Unknown\nTT\n")
        self.assertEqual(crep.read_records(p), [("A_1", "LTR/Gypsy", "TEtrimmer Good", "ACGTAC"), ("B_2", "Unknown", "", "TT")])


LINEAGE_PRINTOUT = """

RepeatMasker Taxonomy Database Utility
======================================
Species = Astatotilapia calliptera
Lineage = Astatotilapia calliptera
          Astatotilapia
          Haplochromini
          Pseudocrenilabrinae
          African cichlids
          Cichlidae
          Cichliformes
          Teleostei
          Actinopterygii
          Euteleostomi
          Gnathostomata vertebrate
          Vertebrata Metazoa
          Craniata chordata
          Chordata
          Metazoa
          Eukaryota
          cellular organisms
"""


class RepbaseLineageTest(unittest.TestCase):
    def test_lineage_and_selection(self):
        species, lineage = rbl.parse_lineage(LINEAGE_PRINTOUT)
        self.assertEqual((species, lineage[0], lineage[-1], len(lineage)),
                         ("Astatotilapia calliptera", "Astatotilapia calliptera", "cellular organisms", 17))
        terms = rbl.lineage_terms(lineage)
        for name in ("Cichlidae", "Teleostei", "Vertebrata", "Gnathostomata", "Craniata", "Eukaryota", "Astatotilapia_calliptera"):
            self.assertTrue(rbl.in_lineage(name, terms), name)
        for name in ("Oreochromis_niloticus", "Danio_rerio", "Oryza_sativa", "Salmo_salar", "Eutheria"):
            self.assertFalse(rbl.in_lineage(name, terms), name)
        with self.assertRaises(ValueError):
            rbl.parse_lineage("nothing here")
        self.assertEqual(rbl.clean("Gypsy-1_DR-I:x"), "Gypsy-1_DR-I_x")


class CombinedVersionTest(unittest.TestCase):
    def test_a_combined_version_uses_its_own_library(self):
        import tempfile
        root = Path(tempfile.mkdtemp())
        lib = root / "RI_v9" / "library"
        lib.mkdir(parents=True)
        (lib / "RI_v9-families.prefixed.fa").write_text(">A#LTR\nAC\n>Repbase_hAT-8_AFC#DNA/hAT-Ac\nGG\n")
        (lib / "combine_record.json").write_text("{}")
        saved = c.version_folder
        c.version_folder = lambda version: root / version
        try:
            self.assertEqual(c.library_files("RI_v9")[0], "RI_v9")
            self.assertEqual(atl.names_of(lib / "RI_v9-families.prefixed.fa"), ["A", "Repbase_hAT-8_AFC"])
        finally:
            c.version_folder = saved


class EnsemblTest(unittest.TestCase):
    def test_bsd_checksum_matches_sum(self):
        import shutil
        import subprocess
        import tempfile
        p = Path(tempfile.mkdtemp()) / "x.bin"
        p.write_bytes(bytes(range(256)) * 5000 + b"tail")
        mine = fens.bsd_sum_python(p)
        if shutil.which("sum"):
            a, b = subprocess.run(["sum", "-r", str(p)], capture_output=True, text=True).stdout.split()[:2]
            self.assertEqual(mine, (int(a), int(b)))
        self.assertEqual(mine[1], (256 * 5000 + 4 + 1023) // 1024)
        self.assertEqual(fens.parse_checksums("12345 678 a.fa.gz\nbad line\n9 1 CHECKSUMS\n"), {"a.fa.gz": (12345, 678), "CHECKSUMS": (9, 1)})

    def test_names_runs_and_overlap(self):
        report = ["# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\t"
                  "Relationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n",
                  "LG1\tassembled-molecule\t1\tChromosome\tLS420019.2\t=\tNC_039302.1\tPrimary\t30\tna\n",
                  "scf7\tunlocalized-scaffold\t1\tChromosome\tOOHO01000007.1\t=\tNW_020000007.1\tPrimary\t12\tna\n"]
        aliases = emask.report_aliases(report)
        self.assertEqual(aliases["1"], "NC_039302.1")                 # the chromosome, not the scaffold placed on it
        self.assertEqual(aliases["OOHO01000007.1"], "NW_020000007.1")
        fasta = [">1 dna_sm:primary_assembly\n", "ACgtta\n", "acGGNN\n", ">OOHO01000007.1 dna_sm:scaffold\n", "aaaaCC\n", ">x9\n", "TTTT\n"]
        recs = list(emask.softmasked_intervals(fasta))
        self.assertEqual(recs[0], ("1", 12, [(2, 8)]))                 # a run continued across the line break
        mapping, unmapped = emask.map_names({"1": 30, "OOHO01000007.1": 12, "x9": 99},
                                            aliases, {"NC_039302.1": 30, "NW_020000007.1": 12})
        self.assertEqual((mapping, unmapped), ({"1": "NC_039302.1", "OOHO01000007.1": "NW_020000007.1"}, ["x9"]))
        mapping, _ = emask.map_names({"1": 31}, aliases, {"NC_039302.1": 30})   # a length that disagrees is refused
        self.assertEqual(mapping, {})
        rows = [("s", 0, 10, "f", "DNA"), ("s", 20, 30, "g", "LTR")]
        got = [(r[3], n) for r, n in emask.overlap([(5, 25)], rows)]
        self.assertEqual(got, [("f", 5), ("g", 5)])


class BuildLibraryTest(unittest.TestCase):
    def test_prefixing_and_seed(self):
        lines = [">rnd-1_family-1#LTR/Gypsy ( RepeatScout Family Size = 12 )\n", "ACGT\n", ">ltr-1_family-7#LTR/Pao\n", "GG\n"]
        self.assertEqual(list(bl.prefix_names(lines, "MZ_NMK2024a")),
                         [">MZ_NMK2024a_rnd-1_family-1#LTR/Gypsy ( RepeatScout Family Size = 12 )\n", "ACGT\n",
                          ">MZ_NMK2024a_ltr-1_family-7#LTR/Pao\n", "GG\n"])
        self.assertEqual(bl.seed_of("RepeatModeler Version 2.0.9\nRandom Number Seed: 1793333684\n"), "1793333684")
        self.assertIsNone(bl.seed_of("no seed here"))


class ShuffleControlTest(unittest.TestCase):
    def test_dinucleotide_shuffle(self):
        import random
        from collections import Counter
        rng = random.Random(7)
        seq = "".join(rng.choice("AACGTTTG") for _ in range(5000)) + "CGCGCG" + "A" * 30
        out = shc.dinucleotide_shuffle(seq, random.Random(1))
        self.assertEqual(len(out), len(seq))
        self.assertEqual((out[0], out[-1]), (seq[0], seq[-1]))
        self.assertEqual(Counter(zip(out, out[1:])), Counter(zip(seq, seq[1:])))      # every dinucleotide count kept
        self.assertEqual(out, shc.dinucleotide_shuffle(seq, random.Random(1)))        # deterministic for a seed
        self.assertNotEqual(out, seq)
        self.assertEqual(shc.dinucleotide_shuffle("AC", random.Random(1)), "AC")

    def test_reading_one_sequence(self):
        import gzip
        import tempfile
        p = Path(tempfile.mkdtemp()) / "g.fa.gz"
        with gzip.open(p, "wt") as f:
            f.write(">s1 x\nacgt\nAC\n>s2\nGGGGGGGGGG\n>s3\nTT\n")
        self.assertEqual(shc.read_sequence(p, "s1"), ("s1", "ACGTAC"))
        self.assertEqual(shc.read_sequence(p, None), ("s2", "GGGGGGGGGG"))


class CompositeScanTest(unittest.TestCase):
    def rows(self, *hits):
        return ["\t".join(str(x) for x in h) + "\n" for h in hits]

    def test_attached_nested_and_excluded(self):
        lines = self.rows(
            # host 534 (7,505 bp) with the 1,109 bp hAT-8 guest 581 at its 3' end, 98%: attached
            ("H534#LTR/Pao", "G581#Unknown", 98.2, 1092, 6337, 7428, 1092, 1, 7505, 1109, 1900),
            # host 413 (10,121 bp) with the 1,823 bp Rex1 185 inside, 99.6% over 1,500 of it: nested
            ("H413#LTR/Pao", "G185#LINE/Rex-Babar", 99.6, 1500, 7000, 8499, 300, 1799, 10121, 1823, 2700),
            # two versions of one family (the guest spans 95% of the host): not a composite
            ("V1#DNA", "V2#DNA", 99.0, 950, 1, 950, 1, 950, 1000, 990, 1700),
            # a guest covered at only 85% identity: ignored
            ("H9#LTR", "G9#DNA", 85.0, 900, 100, 999, 1, 900, 9000, 900, 900),
            # the same pair seen from the guest's side: ignored
            ("G581#Unknown", "H534#LTR/Pao", 98.2, 1092, 1, 1092, 7428, 6337, 1109, 7505, 1900))
        pairs = {p["host"]: p for p in cscan.pairs_from_hits(lines, 95.0, 0.80, 0.80, 200, 0.05)}
        self.assertEqual(set(pairs), {"H534#LTR/Pao", "H413#LTR/Pao"})
        self.assertEqual(pairs["H534#LTR/Pao"]["position"], "attached")
        self.assertEqual(pairs["H413#LTR/Pao"]["position"], "nested")
        self.assertAlmostEqual(pairs["H534#LTR/Pao"]["guest_coverage"], 1092 / 1109)
        strict = {p["host"]: p["position"] for p in cscan.pairs_from_hits(lines, 95.0, 0.80, 0.80, 50, 0.0)}
        self.assertEqual(strict["H534#LTR/Pao"], "nested")          # a fixed 50 bp margin misses the real case

    def test_kinds_and_clusters(self):
        self.assertEqual(cscan.guest_kind("LTR/Pao", "LINE/Rex-Babar"), "another class")
        self.assertEqual(cscan.guest_kind("LTR/Pao", "Unknown"), "Unknown guest")
        self.assertEqual(cscan.guest_kind("LTR/Gypsy", "LTR/Pao"), "same class")
        import io
        table = io.StringIO(
            "cluster\tfamily\tsource\tlength\trepresentative\tidentity_to_representative\tcoverage_of_family\t"
            "coverage_of_representative\tfamily_label\tcluster_label\trule\tconflict\n"
            "552\tMZ_NMK2024a_ltr-1_family-74#LTR/Pao\tRI_v11\t6407\tno\t99.54\t99.2\t84.7\tLTR/Pao\tLTR/Pao\tb\tno\n"
            "552\tCV_CV1m_ltr-1_family-534#LTR/Pao\tRI_v13\t7505\tyes\t\t\t\tLTR/Pao\tLTR/Pao\tb\tno\n"
            "7\tA#DNA\tRI_v11\t1000\tyes\t\t\t\tDNA\tDNA\tb\tno\n"
            "7\tB#DNA\tRI_v12\t990\tno\t99\t100\t99\tDNA\tDNA\tb\tno\n")
        got = cscan.unsupported_clusters(table)
        self.assertEqual([(g["cluster"], g["representative"], g["unsupported_bp"]) for g in got],
                         [("552", "CV_CV1m_ltr-1_family-534", round(7505 * 15.3 / 100))])


class SegmentMapTest(unittest.TestCase):
    def rows(self, *hits):
        return ["\t".join(str(x) for x in h) + "\n" for h in hits]

    def test_self_search_aligned_identity_and_fragments(self):
        lines = self.rows(
            # the real 534-581 row: BLAST 94.8% over 1,116 bp, but 1,058 identities on 1,084 aligned bases (97.6%)
            ("h534", "g581", 94.803, 1116, 26, 32, 6340, 7428, 1109, 1, 7505, 1109, 1711, 1058),
            # a 420 bp Rex1-5 piece of a 2,478 bp LINE family inside the 6,249 bp family 549: a fragment
            ("h549", "g381", 99.0, 420, 4, 0, 715, 1134, 500, 919, 6249, 2478, 780, 416),
            # 88.8% on aligned bases: ignored
            ("h9", "g9", 88.0, 900, 100, 8, 100, 999, 1, 900, 9000, 900, 900, 792),
            # two versions of one family: ignored
            ("v1", "v2", 99.0, 950, 9, 0, 1, 950, 1, 950, 1000, 990, 1700, 941))
        got = smap.self_stretches(lines, 95.0, 0.80, 300, 0.80)
        self.assertEqual(got["h534"], [(6340, 7428, "g581", "whole")])
        self.assertEqual(got["h549"], [(715, 1134, "g381", "fragment")])
        self.assertNotIn("h9", got)
        self.assertNotIn("v1", got)

    def test_repbase_and_protein_parsing(self):
        out = ["  9415  1.8  1.8  0.2  f001  6337  7428  (77)  +  hAT-8_AFC  DNA/hAT-Ac  1  1092  (36)  1\n",
               # 151 bp covering a whole 150 bp entry: a short element (F4) counts
               "   300 10.0  0.0  0.0  f001   100   250  (9)  +  Short  LINE/L1  1  150  (0)  2\n",
               # 151 bp of a 2,000 bp entry: a fragment of a long element does not
               "   300 10.0  0.0  0.0  f001   400   550  (9)  +  Long  LINE/L1  1  150  (1850)  3\n",
               # the AFC-SINE: 300 bp of a 320 bp entry on the reverse strand ((left) end begin)
               "  2500  3.0  0.0  0.0  f002  3860  4159  (94)  C  SINE2AFC  SINE  (20)  300  1  4\n"]
        got = smap.repbase_stretches(out, 300, 80.0)
        self.assertEqual(got["f001"], [(6337, 7428, "hAT-8_AFC", "DNA/hAT-Ac", 98.2), (100, 250, "Short", "LINE/L1", 90.0)])
        self.assertEqual(got["f002"], [(3860, 4159, "SINE2AFC", "SINE", 97.0)])
        self.assertNotIn("f001", smap.repbase_stretches(out[2:3], 300, 80.0))
        prot = ["f001\tHAT1_TP#DNA/hAT\t1e-40\t300\t7400\t6400\n", "f001\tweak#LINE\t1e-3\t30\t1\t90\n"]
        self.assertEqual(smap.protein_stretches(prot, 1e-10)["f001"], [(6400, 7400, "HAT1_TP", "DNA/hAT")])

    def test_classify_known_cases(self):
        labels = {"g581": "Unknown", "g185": "LINE/Rex-Babar", "g246": "DNA/hAT-Ac", "g381": "LINE/Rex-Babar",
                  "g10": "DNA/hAT", "g11": "LINE/L1"}
        # 534: an Unknown whole guest at its 3' end, which Repbase calls hAT-8 (DNA): one classified, attached stretch
        st, rel = smap.classify("LTR/Pao", 7505, [(6340, 7428, "g581", "whole")],
                                [(6337, 7428, "hAT-8_AFC", "DNA/hAT-Ac", 97.0)], [], labels)
        self.assertEqual([(s["start"], s["end"], s["class"], s["kind"], s["position"]) for s in st],
                         [(6337, 7428, "DNA", "classified", "attached")])
        self.assertIsNone(rel)
        # 413: a hAT and a Rex1 nested, both whole guests
        st, _ = smap.classify("LTR/Pao", 10121, [(734, 2110, "g246", "whole"), (6392, 8213, "g185", "whole")], [], [], labels)
        self.assertEqual([(s["class"], s["position"]) for s in st], [("DNA", "nested"), ("LINE", "nested")])
        # 549: a LINE fragment confirmed by Repbase is classified; an unconfirmed one is not
        st, _ = smap.classify("DNA/PiggyBac", 6249, [(715, 1134, "g381", "fragment"), (5000, 5400, "g11", "fragment")],
                              [(715, 1133, "Rex1-5_AFC", "LINE/Rex-Babar", 96.0)], [], labels)
        self.assertEqual([(s["start"], s["class"], s["kind"]) for s in st], [(715, "LINE", "classified"), (5000, "", "unclassified")])
        # a guest labelled DNA where Repbase calls the stretch the family's own class: not a composite
        st, _ = smap.classify("LTR/Gypsy", 9000, [(100, 900, "g10", "whole")], [(100, 900, "Gypsy-1", "LTR/Gypsy", 90.0)], [], labels)
        self.assertEqual(st, [])
        # Repbase and a protein disagree on one stretch: a conflict, no class
        st, _ = smap.classify("LTR/Gypsy", 9000, [], [(3000, 3600, "X", "DNA/hAT", 90.0)], [(3300, 3900, "P", "LINE/L1")], labels)
        self.assertEqual([(s["kind"], s["class"]) for s in st], [("conflict", "")])
        # the real 549: one Repbase LINE hit, LINE fragments on it, and LTR-labelled fragments spreading over 1-4,722 that
        # nothing curated confirms: one short LINE stretch and a separate unclassified one, never one long LINE stretch
        labels.update({"g149": "LTR/Gypsy", "g80": "LTR/Gypsy", "g497": "LINE/Rex-Babar"})
        st, _ = smap.classify("DNA/PiggyBac", 6249,
                              [(700, 1150, "g497", "fragment"), (1, 2000, "g149", "fragment"), (1500, 4722, "g80", "fragment")],
                              [(715, 1133, "Rex1-5_AFC", "LINE/Rex-Babar", 99.0)], [], labels)
        self.assertEqual([(s["start"], s["end"], s["class"], s["kind"]) for s in st],
                         [(1, 4722, "", "unclassified"), (700, 1150, "LINE", "classified")])
        # LINE evidence lying on the family's own PiggyBac transposase: a conflict, not a relabel
        st, _ = smap.classify("DNA/PiggyBac", 6249, [], [(1300, 2000, "R", "LINE/L1", 85.0)],
                              [(1253, 4247, "PiggyBac_TP", "DNA/PiggyBac")], labels)
        self.assertEqual([(s["start"], s["end"], s["kind"]) for s in st], [(1300, 2000, "conflict")])
        # 581, labelled Unknown, is the hAT-8 itself: relabelling evidence, no stretches
        st, rel = smap.classify("Unknown", 1109, [], [(1, 1092, "hAT-8_AFC", "DNA/hAT-Ac", 97.0)], [], labels)
        self.assertEqual((st, rel), ([], ("DNA", round(1092 / 1109, 3))))


class SegmentRulesFixTest(unittest.TestCase):
    """The rule fixes of 2026-12-02 (F1-F4), on the random audit's real cases."""
    def rows(self, *hits):
        return ["\t".join(str(x) for x in h) + "\n" for h in hits]

    def test_f1_a_repeated_guest_gives_one_stretch_per_copy(self):
        # family 12661 (3,366 bp) holds the 365 bp SINE guest twice: two stretches, not 571-3,366
        lines = self.rows(("h12661", "g1238", 99.0, 365, 3, 0, 571, 935, 1, 365, 3366, 365, 650, 361),
                          ("h12661", "g1238", 99.0, 365, 3, 0, 3002, 3366, 1, 365, 3366, 365, 650, 361))
        self.assertEqual(smap.self_stretches(lines, 95.0, 0.80, 300, 0.80)["h12661"],
                         [(571, 935, "g1238", "whole"), (3002, 3366, "g1238", "whole")])
        self.assertEqual(smap.blocks([(1, 100), (105, 200), (400, 500)]), [(1, 200), (400, 500)])

    def test_f3a_ltr_evidence_is_native_in_ltr_pipeline_families(self):
        # family 359: built by the LTR pipeline, labelled LINE/Rex-Babar, Repbase calls stretches ERV1 (LTR)
        repbase = [(1159, 2363, "ERV1-5_AFC-I", "LTR/ERV1", 91.0), (3487, 4168, "ERV1-5_AFC-I", "LTR/ERV1", 91.0)]
        st, _ = smap.classify("LINE/Rex-Babar", 11015, [], repbase, [], {}, ltr_structure=True)
        self.assertEqual(st, [])                                           # nothing to cut
        st, _ = smap.classify("LINE/Rex-Babar", 11015, [], repbase, [], {}, ltr_structure=False)
        self.assertEqual({s["class"] for s in st}, {"LTR"})                # outside the LTR pipeline: foreign

    def test_f3c_ltrs_at_both_ends_mean_ltr_structure(self):
        # family 7727 (RepeatScout/RECON, LINE/Rex-Babar, 5,682 bp): LTR evidence at both ends, 24% of it
        repbase = [(11, 329, "ERV1-2_AFC-LTR", "LTR/ERV1", 84.0), (4611, 5653, "ERV1-2_AFC-LTR", "LTR/ERV1", 90.0)]
        st, _ = smap.classify("LINE/Rex-Babar", 5682, [], repbase, [], {})
        self.assertEqual(st, [])                                           # an LTR element: nothing cut
        st, _ = smap.classify("LINE/Rex-Babar", 5682, [], repbase[1:], [], {})
        self.assertEqual([s["class"] for s in st], ["LTR"])                # LTR at one end only: still foreign

    def test_f3b_a_class_over_most_of_the_family_is_flagged_not_cut(self):
        repbase = [(1, 2500, "X", "DNA/hAT-Ac", 90.0), (3000, 5200, "Y", "DNA/hAT-Ac", 90.0)]      # 4,701 of 6,000 bp
        st, _ = smap.classify("LINE/L2", 6000, [], repbase, [], {})
        self.assertEqual({(s["class"], s["kind"]) for s in st}, {("DNA", "label suspect")})
        st, _ = smap.classify("LINE/L2", 6000, [], repbase[:1], [], {})  # 2,500 of 6,000: a composite, cut
        self.assertEqual([(s["class"], s["kind"]) for s in st], [("DNA", "classified")])

    def test_f2_penelope_evidence_is_native_in_ple_families(self):
        st, _ = smap.classify("PLE", 224, [], [], [(2, 220, "Penelope-5_XT_pol", "LINE/Penelope")], {})
        self.assertEqual(st, [])


class RelabelHitsTest(unittest.TestCase):
    def test_consensus_positions(self):
        lines = ["  9415  1.8  1.8  0.2  site4  112  1186  (146) +  CV_CV1m_ltr-1_family-534 LTR/Pao  6337  7428  (77)  1\n",
                 "  9172  2.3  3.5  0.0  site4  115  1186  (146) C  MC_MC3m_rnd-1_family-581 Unknown  (0)  1109  1  2\n"]
        got = list(rh.parse_out_consensus(lines))
        self.assertEqual([(h.repeat, cs, ce) for h, cs, ce in got],
                         [("CV_CV1m_ltr-1_family-534", 6337, 7428), ("MC_MC3m_rnd-1_family-581", 1, 1109)])

    def hit(self, begin, end, strand, repeat="CV_CV1m_ltr-1_family-534", label="LTR/Pao"):
        import _common as c
        return c.Hit(5000, 2.0, 0.0, 0.0, "chr1", begin, end, 0, strand, repeat, label, "1")

    def test_pieces(self):
        stretches = {"CV_CV1m_ltr-1_family-534": [(6337, 7428, "DNA")]}
        # the tbx2a match lies inside the hAT-8 stretch: all of it becomes DNA
        self.assertEqual(rh.pieces(self.hit(112, 1186, "+"), 6337, 7428, stretches, {}, 30, 0.8), [(112, 1186, "DNA")])
        # a copy of 534 from consensus 6,000 to its end: Pao, then hAT-8, then Pao again, on either strand
        self.assertEqual(rh.pieces(self.hit(1000, 2505, "+"), 6000, 7505, stretches, {}, 30, 0.8),
                         [(1000, 1336, "LTR/Pao"), (1337, 2428, "DNA"), (2429, 2505, "LTR/Pao")])
        self.assertEqual(rh.pieces(self.hit(1000, 2505, "C"), 6000, 7505, stretches, {}, 30, 0.8),
                         [(1000, 1076, "LTR/Pao"), (1077, 2168, "DNA"), (2169, 2505, "LTR/Pao")])
        # the Pao part alone keeps its label; a 20 bp sliver of hAT-8 is too short to cut
        self.assertEqual(rh.pieces(self.hit(1, 1101, "+"), 100, 1200, stretches, {}, 30, 0.8), [(1, 1101, "LTR/Pao")])
        self.assertEqual(rh.pieces(self.hit(1, 1001, "+"), 5357, 6356, stretches, {}, 30, 0.8), [(1, 1001, "LTR/Pao")])
        # family 581, labelled Unknown, takes its relabelling class when the evidence covers enough of it
        h581 = self.hit(115, 1186, "C", "MC_MC3m_rnd-1_family-581", "Unknown")
        self.assertEqual(rh.pieces(h581, 1, 1109, {}, {"MC_MC3m_rnd-1_family-581": ("DNA", 0.985)}, 30, 0.8), [(115, 1186, "DNA")])
        self.assertEqual(rh.pieces(h581, 1, 1109, {}, {"MC_MC3m_rnd-1_family-581": ("DNA", 0.5)}, 30, 0.8), [(115, 1186, "Unknown")])

    def test_compare(self):
        old = [("chr1", 0, 100, "f534", "LTR/Pao"), ("chr1", 100, 150, "f9", "DNA")]
        new = [("chr1", 0, 40, "f534", "LTR/Pao"), ("chr1", 40, 100, "f534", "DNA"), ("chr1", 100, 150, "f9", "DNA")]
        pairs, fams = rh.compare(old, new)
        self.assertEqual(dict(pairs), {("LTR", "DNA"): 60})
        self.assertEqual(dict(fams), {("f534", "LTR/Pao", "DNA"): 60})

class RepairLibraryTest(unittest.TestCase):
    def test_trim_excise_and_drop(self):
        seq = "A" * 100 + "C" * 50 + "G" * 100 + "T" * 50          # 300 bp: a 50 bp guest inside, another at the end
        nested = [(101, 150, "DNA", "repbase:X 95%")]
        self.assertEqual(rl.repair(seq, nested, 80, 0.9)[0], "A" * 100 + "G" * 100 + "T" * 50)   # excised, flanks joined
        attached = [(251, 300, "LINE", "self-whole:g1")]
        self.assertEqual(rl.repair(seq, attached, 80, 0.9)[0], "A" * 100 + "C" * 50 + "G" * 100)  # trimmed
        both = [(101, 150, "DNA", "repbase:X 95%"), (140, 160, "DNA", "self-fragment:g2"), (251, 300, "LINE", "self-whole:g1")]
        repaired, merged, _ = rl.repair(seq, both, 80, 0.9)
        self.assertEqual(merged, [[101, 160], [251, 300]])                                       # overlapping cuts merged
        self.assertEqual(repaired, "A" * 100 + "G" * 90)
        self.assertIsNone(rl.repair(seq, [(1, 280, "DNA", "repbase:X")], 80, 0.9)[0])            # 93% cut: dropped
        self.assertIsNone(rl.repair(seq, [(1, 230, "DNA", "repbase:X")], 80, 0.9)[0])            # 70 bp left: dropped

    def test_pieces_and_cut_table(self):
        seq = "A" * 300
        cuts = [(10, 60, "DNA", "protein:HAT_TP"), (100, 150, "LINE", "protein:RT;repbase:L1 90%")]
        self.assertEqual(rl.repair(seq, cuts, 80, 0.9)[2], [(10, 60)])        # only the protein-only stretch is kept
        import tempfile
        p = Path(tempfile.mkdtemp()) / "seg.tsv"
        p.write_text("family\tlabel\torigin\tlength\tstart\tend\tclass\tkind\tposition\tevidence\n"
                     "f534\tLTR/Pao\tLTR pipeline\t7505\t6339\t7428\tDNA\tclassified\tattached\trepbase:hAT-8_AFC 97%\n"
                     "f549\tDNA/PiggyBac\tLTR pipeline\t6249\t1\t4722\t\tunclassified\tattached\tself-fragment:g80\n"
                     "f9\tLTR/Gypsy\tLTR pipeline\t9000\t3000\t3900\t\tconflict\tnested\trepbase:X\n")
        self.assertEqual(dict(rl.read_cuts(p)), {"f534": [(6339, 7428, "DNA", "repbase:hAT-8_AFC 97%")]})


class EdtaNestedTest(unittest.TestCase):
    def test_compare(self):
        before = {"a#LTR/Gypsy": 1000, "b#DNA": 800, "c#LINE": 500, "d#Unknown": 300}
        after = {"a#LTR/Gypsy": 1000, "b#DNA": 650, "c": 500, "x_1#DNA": 200}        # b shortened, c renamed, d gone
        rows, counts, restored = en.compare(before, after)
        self.assertEqual(restored, {"c": "c#LINE"})
        self.assertEqual(dict(counts), {"unchanged": 2, "shortened": 1, "removed": 1, "new": 1})
        self.assertIn(["d#Unknown", 300, 0, "removed"], rows)
        self.assertIn(["x_1#DNA", 0, 200, "new"], rows)

    def test_blast_folder_ends_in_a_slash(self):
        # cleanup_nested.pl checks -X "${blastplus}blastn": the folder must end in '/'
        self.assertEqual(en.blast_folder("/usr/local/bin\n"), "/usr/local/bin/")
        self.assertEqual(en.blast_folder("/usr/local/bin/"), "/usr/local/bin/")


class EnsemblSplitTest(unittest.TestCase):
    def test_intervals_and_kinds(self):
        self.assertEqual(esp.merge([(5, 10), (0, 3), (8, 12)]), [(0, 3), (5, 12)])
        self.assertEqual(esp.subtract([(0, 100)], [(10, 20), (50, 60)]), [(0, 10), (20, 50), (60, 100)])
        ours, ens = [(100, 200), (500, 600)], [(95, 210), (1000, 1300), (605, 700)]
        only_ens = esp.subtract(esp.merge(ens), ours)   # inputs merged and sorted, as main() gives them
        got = esp.kinds(only_ens, ours, 10)
        self.assertEqual(got, [(95, 100, "edge"), (200, 210, "edge"), (605, 700, "near"), (1000, 1300, "whole")])
        self.assertEqual(esp.length_class(5), "1-10")
        self.assertEqual(esp.length_class(5000), ">1000")

    def test_sequence_measures(self):
        import random
        rng = random.Random(3)
        noisy = "".join(rng.choice("ACGT") for _ in range(64))
        self.assertGreater(esp.dust("CA" * 32), 10 * esp.dust(noisy))      # a dinucleotide run scores far higher
        self.assertAlmostEqual(esp.gc("GGCCAT"), 4 / 6)


class Fhl2bTest(unittest.TestCase):
    def test_records_and_insertion(self):
        import tempfile
        p = Path(tempfile.mkdtemp()) / "f.fa"
        p.write_text(">KM1.1 Cynotilapia pulpican isolate Cynpul_fhl2b_AFC-SINE+ fhl2b gene upstream region\nACGT\nAC\n"
                     ">KM2.1 Pseudocrenilabrus philander isolate Pse_phi_fhl2b_AFC-SINE- fhl2b gene upstream region\nGGG\n")
        recs = fht.read_records(p)
        self.assertEqual({k: (v["species"], v["status"], v["seq"]) for k, v in recs.items()},
                         {"KM1.1": ("Cynotilapia pulpican", "+", "ACGTAC"), "KM2.1": ("Pseudocrenilabrus philander", "-", "GGG")})
        # aligned 1-390 and 712-1057: the insertion is 391-711; uncovered ends never count
        self.assertEqual(fht.insertion(1057, [(1, 390), (712, 1000)], 200), (391, 711))
        self.assertIsNone(fht.insertion(1057, [(300, 1057)], 200))                 # only an uncovered start: an end
        self.assertIsNone(fht.insertion(1057, [(1, 600)], 200))                    # only an uncovered tail: an end

    def test_score(self):
        rows = [("s", 380, 700, "AFC-SINE-like", "SINE/tRNA"), ("s", 0, 100, "x", "LINE/L2")]
        self.assertEqual(fht.score(rows, (391, 711)), (310, 310, "AFC-SINE-like", "SINE/tRNA"))
        self.assertEqual(fht.score(rows, None)[:2], (420, 320))


class TesorterCheckTest(unittest.TestCase):
    def test_groups_and_cls(self):
        self.assertEqual(tsc.run_args("rexdb-metazoa", 16)[:3], ["families.fa", "--legacy", "-dp2"])
        help2 = "usage: TEsorter2 [-db DB] [-pre PREFIX] [-p PROCESSORS] [-dp2] [--legacy] rexdb-metazoa"
        self.assertEqual(tsc.missing_options(help2, "rexdb-metazoa"), [])
        self.assertEqual(tsc.missing_options("usage: TEsorter [-db DB] [-p N] [-pre P] rexdb-metazoa", "rexdb-metazoa"),
                         ["--legacy", "-dp2"])
        self.assertEqual([tsc.ts_group(o) for o in ("LTR", "TIR", "Helitron", "Penelope", "mixture", "weird")],
                         ["LTR", "DNA", "Other", "LINE", "mixture", "Other"])
        import tempfile
        p = Path(tempfile.mkdtemp()) / "x.cls.tsv"
        p.write_text("#TE\tOrder\tSuperfamily\tClade\tComplete\tStrand\tDomains\n"
                     "f000001\tLTR\tGypsy\tTat\tyes\t+\tGAG|RT|INT\nf000002\tmixture\tmixture\tmixture\tunknown\t?\tRT|TPase\n")
        cls = tsc.read_cls(p)
        self.assertEqual(cls["f000001"]["Superfamily"], "Gypsy")
        import _common as c
        fams = [c.Family("A_ltr-1_family-1#LTR/Gypsy", "A_ltr-1_family-1", "LTR/Gypsy", "LTR", 6000),
                c.Family("A_ltr-1_family-2#LINE/L2", "A_ltr-1_family-2", "LINE/L2", "LINE", 5000),
                c.Family("A_rnd-1_family-3#Unknown", "A_rnd-1_family-3", "Unknown", "Unknown", 900)]
        short = {f.name: f"f{i:06d}" for i, f in enumerate(fams, start=1)}
        cls["f000003"] = {"Order": "TIR"}
        rows, s = tsc.summarise(fams, cls, short)
        self.assertEqual((s["n"]["classified"], s["n"]["agree"], s["n"]["compared"], s["n"]["mixture"]), (3, 1, 1, 1))
        self.assertEqual(dict(s["unknown"]), {"DNA": 1})
        self.assertEqual(dict(s["ltrp"]), {("LINE", "mixture"): 1})


class RepairAuditTest(unittest.TestCase):
    def test_draw_and_describe(self):
        fams = [f"f{i}" for i in range(100)]
        self.assertEqual(rau.draw(fams, 5, 1), rau.draw(fams, 5, 1))              # reproducible
        self.assertEqual(len(rau.draw(fams, 5, 1)), 5)
        guests = {"MC_MC3m_rnd-1_family-581": ("Unknown", 1109)}
        self.assertEqual(rau.describe("repbase:Repbase_hAT-8_AFC 97%;self-whole:MC_MC3m_rnd-1_family-581", guests),
                         "repbase:Repbase_hAT-8_AFC 97%; self-whole:MC_MC3m_rnd-1_family-581 (Unknown, 1,109 bp)")


class CurationDraftTest(unittest.TestCase):
    def test_intervals_and_translation(self):
        self.assertEqual(cdr.parse_intervals("3860-4189; 5000-5100"), [(3860, 4189), (5000, 5100)])
        self.assertEqual(cdr.parse_intervals(""), [])
        cuts = [(1, 375)]                                     # family 146: the repair cut 1-375
        self.assertEqual(cdr.translate((1000, 2000), cuts), (625, 1625))
        self.assertEqual(cdr.translate((300, 500), cuts), (1, 125))       # the part already cut falls away
        self.assertIsNone(cdr.translate((10, 200), cuts))                  # wholly cut
        self.assertEqual(cdr.translate((5000, 6000), [(5309, 5511)]), (5000, 5797))   # a cut inside: joined across it
        self.assertEqual(cdr.translate((3860, 4189), []), (3860, 4189))

    def test_domains_and_proposed_cut(self):
        gff = ["f000002\tTEsorter\tCDS\t4893\t5135\t0.32\t+\t2\tID=f000002|Class_I/Penelope:Penelope-ENDO;Name=Penelope-ENDO;"
               "gene=ENDO;clade=Penelope;coverage=53.8;evalue=1.7e-08;probability=0.83\n",
               "f000003\tTEsorter\tCDS\t2466\t3179\t0.76\t+\t2\tID=f000003|Class_I/LINE:LINE-RT;Name=LINE-RT;gene=RT;"
               "clade=LINE;coverage=71.9;evalue=4.7e-68;probability=0.96\n"]
        doms = cdr.read_domains(gff)
        self.assertEqual(doms["f000002"], [(4893, 5135, "LINE", "Penelope", "ENDO|Penelope")])
        self.assertEqual(doms["f000003"][0][2:4], ("LINE", "LINE"))
        # an LTR family with a TIR transposase: extended to the segment map's stretch around it
        d = [(3000, 3800, "DNA", "TIR", "TPase|Tc1_Mariner"), (100, 900, "LTR", "LTR", "INT|Ty3_gypsy")]
        ivs, how = cdr.propose_cut("LTR", d, [(2600, 4100, "unclassified", "")])
        self.assertEqual(ivs, [(2600, 4100)])
        self.assertIn("stretch around it", how)
        ivs, how = cdr.propose_cut("LTR", d, [])
        self.assertEqual(ivs, [(3000, 3800)])
        self.assertIn("domain alone", how)
        self.assertEqual(cdr.propose_cut("LTR", d[1:], [])[0], [])


class ApplyCurationTest(unittest.TestCase):
    def row(self, **kw):
        r = {"family": "f1", "action": "relabel", "new_label": "LTR/Gypsy", "cut": "", "decision": "accept",
             "decided_by": "JJ", "date": "2026-12-03"}
        r.update(kw)
        return r

    def test_checks(self):
        L = {"f1": 1000, "f2": 500}
        self.assertEqual(apc.check([self.row()], L, 80), [])
        self.assertEqual(apc.check([self.row(decision="reject", decided_by="", action="review")], L, 80), [])
        problems = {
            "decision": apc.check([self.row(decision="")], L, 80),
            "who": apc.check([self.row(decided_by="")], L, 80),
            "review": apc.check([self.row(action="review")], L, 80),
            "label": apc.check([self.row(new_label="")], L, 80),
            "outside": apc.check([self.row(action="cut", cut="900-1200")], L, 80),
            "too short": apc.check([self.row(action="cut", cut="1-950")], L, 80),
            "unknown": apc.check([self.row(family="f9")], L, 80),
            "twice": apc.check([self.row(), self.row()], L, 80)}
        for k, p in problems.items():
            self.assertTrue(p, k)

    def test_cut_sequence(self):
        self.assertEqual(apc.cut_sequence("AAAACCCCGGGGTTTT", [(5, 8), (13, 16)]), "AAAAGGGG")

    def test_cut_with_relabel(self):
        L = {"f1": 1000}
        self.assertEqual(apc.check([self.row(action="cut", cut="100-300", new_label="Unknown")], L, 80), [])
        self.assertTrue(apc.check([self.row(action="cut", cut="100-300", new_label="SINE / AFC")], L, 80))


class LineageTest(unittest.TestCase):
    """A chain like ours: RI_v20 merged; RI_v26 repaired; RI_v28 and RI_v30 curated by hand."""

    def test_lineage_cuts_and_decisions(self):
        import json
        tmp = Path(tempfile.mkdtemp())
        saved = c.version_folder
        c.version_folder = lambda v: tmp / v
        try:
            def lib(v):
                (tmp / v / "library").mkdir(parents=True, exist_ok=True)
                return tmp / v / "library"
            (lib("RI_v20") / "merge_record.json").write_text(json.dumps({"version": "RI_v20", "sources": ["a", "b"]}))
            (lib("RI_v26") / "repair_record.json").write_text(json.dumps({"version": "RI_v26", "base_version": "RI_v20"}))
            (lib("RI_v26") / "repair_table.tsv").write_text("family\tlabel\tlength\taction\tcut\n"
                                                            "fam146\tLTR/Unknown\t12975\trepaired\t1-375\n")
            head = "family\taction\tnew_label\tcut\tdecision\tdecided_by\tdate\n"
            (lib("RI_v28") / "manual_record.json").write_text(json.dumps({"version": "RI_v28", "base_version": "RI_v26"}))
            (lib("RI_v28") / "curation_table.tsv").write_text(head + "fam76\tcut\t\t3860-4189\taccept\tJJ\t2026-12-03\n"
                                                              "fam146\tcut\t\t130-11648\treject\tJJ\t2026-12-03\n"
                                                              "fam361\trelabel\tLTR/Gypsy\t\taccept\tJJ\t2026-12-03\n")
            (lib("RI_v30") / "manual_record.json").write_text(json.dumps({"version": "RI_v30", "base_version": "RI_v28"}))
            (lib("RI_v30") / "curation_table.tsv").write_text(head + "fam361\tleave\t\t\taccept\tJJ\t2026-12-04\n")
            self.assertEqual(c.lineage("RI_v30"), ["RI_v30", "RI_v28", "RI_v26", "RI_v20"])
            d = c.curation_decisions("RI_v30")
            self.assertEqual((d["fam361"]["action"], d["fam361"]["applied_in"]), ("leave", "RI_v30"))   # the later decision
            self.assertEqual(d["fam76"]["applied_in"], "RI_v28")
            steps = [cdr.step_cuts(v) for v in ("RI_v26", "RI_v28", "RI_v30")]
            self.assertEqual(steps[0], {"fam146": [(1, 375)]})
            self.assertEqual(steps[1], {"fam76": [(3860, 4189)]})                  # the rejected cut is not a cut
            self.assertEqual(cdr.translate_through((5000, 6000), steps, "fam76"), (4670, 5670))
            self.assertEqual(cdr.translate_through((1000, 2000), steps, "fam146"), (625, 1625))
            self.assertEqual(cdr.translate_through((100, 200), steps, "fam1"), (100, 200))
        finally:
            c.version_folder = saved


class LabelEvidenceTest(unittest.TestCase):
    def test_evidence_and_verdicts(self):
        self.assertEqual(lev.protein_evidence(None), ("none", ""))
        self.assertEqual(lev.protein_evidence({"ts_order": "LTR", "ts_group": "LTR", "group": "LTR", "agrees": "yes"}),
                         ("agrees", "LTR"))
        self.assertEqual(lev.protein_evidence({"ts_order": "mixture", "ts_group": "mixture", "group": "LINE", "agrees": ""}),
                         ("mixture", "mixture"))
        rep = {"repbase_entry": "hAT-N6_AFC", "repbase_label": "DNA/hAT-Ac", "divergence": "8.0", "coverage_of_family": "0.95"}
        self.assertEqual(lev.curated_evidence(rep, "DNA", 80, 0.8), ("agrees", "DNA"))
        self.assertEqual(lev.curated_evidence(rep, "LTR", 80, 0.8), ("disagrees", "DNA"))
        self.assertEqual(lev.curated_evidence(dict(rep, coverage_of_family="0.5"), "DNA", 80, 0.8), ("partial", "DNA"))
        self.assertEqual(lev.curated_evidence(dict(rep, divergence="25"), "DNA", 80, 0.8), ("partial", "DNA"))
        self.assertEqual(lev.verdict("DNA", "none", "agrees", ""), "supported")
        self.assertEqual(lev.verdict("DNA", "agrees", "disagrees", ""), "conflicting")
        self.assertEqual(lev.verdict("DNA", "none", "disagrees", ""), "contradicted")
        self.assertEqual(lev.verdict("DNA", "none", "partial", ""), "no evidence")
        self.assertEqual(lev.verdict("Unknown", "classifies Unknown", "none", ""), "Unknown")
        self.assertEqual(lev.verdict("DNA", "disagrees", "none", "relabel"), "manual")
        self.assertEqual(lev.verdict("LTR", "disagrees", "none", "kept"), "manual, kept")
        self.assertEqual(lev.domainless_kind("partial", "DNA", "DNA"), "partial, same class")
        self.assertEqual(lev.domainless_kind("partial", "DNA", "LINE"), "partial, another class")
        self.assertEqual(lev.domainless_kind("partial", "Unknown", "DNA"), "partial (Unknown family)")
        self.assertEqual(lev.domainless_kind("agrees", "DNA", "DNA"), "agrees")


class ProvenanceTest(unittest.TestCase):
    def test_names(self):
        self.assertEqual(lpv.build_of("MC_MC3m_rnd-1_family-1"), "MC_MC3m")
        self.assertEqual(lpv.build_of("MZ_NMK2024a_ltr-1_family-1"), "MZ_NMK2024a")
        self.assertIsNone(lpv.build_of("Repbase_SINE_AFC"))
        self.assertEqual(lpv.parent_of("CV_CV1m_rnd-5_family-10902_cut100-300_hostgene-NLR"),
                         ("CV_CV1m_rnd-5_family-10902", "NLR"))
        self.assertEqual(lpv.parent_of("YH_YH1m_ltr-1_family-699"), ("YH_YH1m_ltr-1_family-699", ""))
        self.assertEqual(lev.bare("MZ_NMK2024a_rnd-1_family-9_hostgene-ZNF"), ("MZ_NMK2024a_rnd-1_family-9", "ZNF"))
        self.assertEqual(lev.bare("RC_005m_rnd-1_family-420"), ("RC_005m_rnd-1_family-420", ""))

    def test_tables(self):
        clusters = {"MZ_NMK2024a_rnd-1_family-1": {"MZ_NMK2024a"},                      # found by one build
                    "CV_CV1m_rnd-1_family-2": {"CV_CV1m", "YH_YH1m", "MZ_NMK2024a"},     # by three
                    "DT_SAMEA123396444_rnd-1_family-3": {"DT_SAMEA123396444"}}
        fams = [("MZ_NMK2024a_rnd-1_family-1#DNA/hAT-Ac", "DNA/hAT-Ac"),
                ("CV_CV1m_rnd-1_family-2_hostgene-NLR", "LINE/L2"),
                ("DT_SAMEA123396444_rnd-1_family-3_cut10-200", "Unknown"),
                ("Repbase_SINE_AFC", "SINE/MIR"), ("Repbase_hAT-8_AFC", "DNA/hAT-Ac")]
        fams = [(n.split("#")[0], l) for n, l in fams]
        rows = lpv.summarise(fams, clusters, {"Repbase_SINE_AFC": "Repbase_SINE_AFC", "Repbase_hAT-8_AFC": "repbase_lineage"})
        self.assertEqual([r["n_builds"] for r in rows], [1, 3, 1, 0, 0])
        self.assertEqual(rows[1]["tag"], "NLR")
        self.assertEqual(rows[2]["own_build"], "DT_SAMEA123396444")
        self.assertEqual([r["source"] for r in rows[3:]], ["Repbase_SINE_AFC", "repbase_lineage"])
        tb = {r[0]: r for r in lpv.by_build(rows, Counter({"MZ_NMK2024a": 10, "CV_CV1m": 7}))}
        mz = tb["MZ_NMK2024a"]                       # build, ecogroup, in merge, holding, only here, 6 classes, named, tagged
        self.assertEqual(mz[1:5], ["mbuna", 10, 2, 1])
        self.assertEqual(mz[5], 1)                   # the family found only by MZ is DNA
        self.assertEqual(tb["CV_CV1m"][11:13], [1, 1])  # one family named after CV, tagged
        share = {r[0]: r[1] for r in lpv.by_sharing(rows)}
        self.assertEqual((share[1], share[3], share[7]), (2, 1, 0))


class DerivedManifestTest(unittest.TestCase):
    def test_lineage_and_summaries(self):
        import json
        tmp = Path(tempfile.mkdtemp())
        saved = c.version_folder
        c.version_folder = lambda v: tmp / v
        try:
            def lib(v):
                (tmp / v / "library").mkdir(parents=True, exist_ok=True)
                return tmp / v / "library"
            (lib("RI_v20") / "merge_record.json").write_text(json.dumps({"version": "RI_v20", "kind": "merged library",
                                                                        "sources": [{"version": "RI_v11"}, {"version": "RI_v12"}]}))
            (lib("RI_v11") / "MANIFEST.yaml").parent.mkdir(parents=True, exist_ok=True)
            (tmp / "RI_v11" / "MANIFEST.yaml").write_text("version: RI_v11\n")
            (lib("RI_v33") / "combine_record.json").write_text(json.dumps({"version": "RI_v33", "kind": "combined library, no clustering",
                                                                          "base_version": "RI_v20", "added": []}))
            (lib("RI_v34") / "filter_record.json").write_text(json.dumps({"version": "RI_v34", "kind": "tagged library",
                                                                         "source_version": "RI_v33"}))
            self.assertEqual(c.lineage("RI_v34"), ["RI_v34", "RI_v33", "RI_v20"])
            steps, builds = wm.derivation("RI_v34")
            self.assertEqual([s["version"] for s in steps], ["RI_v34", "RI_v33", "RI_v20"])
            self.assertEqual(steps[0]["source_version"], "RI_v33")
            self.assertEqual([b["version"] for b in builds], ["RI_v11", "RI_v12"])
            self.assertNotEqual(builds[0]["manifest"], "not written")
            self.assertEqual(builds[1]["manifest"], "not written")
            (lib("RI_v34") / "RI_v34-label_evidence.tsv").write_text("family\tverdict\nf1\tsupported\nf2\tmanual\nf3\tsupported\n")
            (lib("RI_v34") / "tag_table.tsv").write_text("family\tcategory\nf1\tNLR\nf2\tZNF\nf3\tNLR\n")
            ev = wm.evidence_summary(lib("RI_v34"), "RI_v34")
            self.assertEqual(ev["label_evidence"]["by_verdict"], {"supported": 2, "manual": 1})
            self.assertEqual(ev["gene_tags"]["by_category"], {"NLR": 2, "ZNF": 1})
        finally:
            c.version_folder = saved


class CdsMaskingTest(unittest.TestCase):
    def test_kinds_and_categories(self):
        self.assertEqual(cdm.gene_kind({"product": "zinc finger protein 1"}), "named")
        self.assertEqual(cdm.gene_kind({"product": "uncharacterized protein LOC9"}), "uncharacterized")
        self.assertEqual(cdm.gene_kind({"product": ""}), "uncharacterized")
        cat = cdm.category_of({"MZ_NMK2024a_rnd-1_family-9"})
        self.assertEqual(cat("MZ_NMK2024a_rnd-1_family-9", "Unknown"), "tagged (gene-derived)")
        self.assertEqual(cat("MZ_NMK2024a_rnd-1_family-9_hostgene-NLR", "Unknown"), "tagged (gene-derived)")
        self.assertEqual(cat("(CA)n", "Simple_repeat"), "simple / low complexity")
        self.assertEqual(cat("A-rich", "Low_complexity"), "simple / low complexity")
        self.assertEqual(cat("YH_YH1m_rnd-1_family-8", "DNA/hAT-Ac"), "untagged DNA")

    def test_measure(self):
        genes = {"gA": {"product": "myosin", "spans": {"c1": [(1000, 2000)]}},
                 "gB": {"product": "zinc finger protein 1", "spans": {"c1": [(3000, 3500), (3600, 4100)]}},
                 "gC": {"product": "uncharacterized protein LOC9", "spans": {"c2": [(100, 1100)]}}}
        rows = [("c1", 1000, 1300, "fam9", "Unknown"), ("c1", 3000, 3200, "(CA)n", "Simple_repeat"),
                ("c1", 3600, 4100, "fam8", "DNA/hAT-Ac"), ("c2", 100, 900, "fam8", "DNA/hAT-Ac")]
        bp, half = cdm.measure(genes, rows, cdm.category_of({"fam9"}))
        self.assertEqual(sum(bp["named"].values()), 1000)
        self.assertEqual(bp["named"]["tagged (gene-derived)"], 300)
        self.assertEqual(bp["named"]["simple / low complexity"], 200)
        self.assertEqual(bp["uncharacterized"]["untagged DNA"], 800)
        self.assertEqual((half["named"], half["uncharacterized"]), (1, 1))     # gB 700 of 1,000; gC 800 of 1,000
        bp, half = cdm.measure(genes, [("c1", 1000, 1500, "E", "masked"), ("c2", 100, 600, "E", "masked")])
        self.assertEqual((bp["named"]["masked"], bp["uncharacterized"]["masked"]), (500, 500))
        self.assertEqual((half["named"], half["uncharacterized"]), (1, 1))     # gA half masked exactly counts


class MergeEffect(unittest.TestCase):
    def test_lost_and_gained_against_the_union_of_sources(self):
        merged = [("s", 0, 40, "m1", "LTR/Gypsy", 500), ("s", 90, 100, "m2", "DNA/hAT", 100)]
        sources = [[("s", 0, 50, "a1", "LTR/Gypsy", 400)], [("s", 30, 60, "b1", "DNA/hAT", 300)]]
        e = em.merge_effect(merged, sources)
        self.assertEqual((e["merged"], e["union"], e["both"], e["lost"], e["gained"]), (50, 60, 40, 20, 10))
        self.assertEqual(e["lost_by_class"].get("LTR"), 10)    # 40-50 is LTR in the sources (score 400 beats 300)
        self.assertEqual(e["lost_by_class"].get("DNA"), 10)    # 50-60
        self.assertEqual(e["gained_by_class"].get("DNA"), 10)  # 90-100


GFF = [
    "##gff-version 3\n",
    "s1\tRefSeq\tgene\t1\t500\t.\t+\t.\tID=gene-g1;gene=g1\n",
    "s1\tGnomon\tCDS\t11\t100\t.\t+\t0\tID=cds-1;Parent=rna-1;gene=g1;product=myosin%2C heavy chain\n",
    "s1\tGnomon\tCDS\t51\t150\t.\t+\t0\tID=cds-2;Parent=rna-2;gene=g1;product=myosin%2C heavy chain\n",
    "s1\tGnomon\tCDS\t301\t400\t.\t+\t0\tID=cds-3;Parent=rna-3;gene=t1;product=transposase-like protein\n",
    "s1\tGnomon\texon\t1\t500\t.\t+\t.\tID=exon-1;Parent=rna-1;gene=g1\n",
]


class GeneOverlap(unittest.TestCase):
    def setUp(self):
        self.genes = go.read_cds(GFF)

    def test_cds_merged_across_transcripts_and_products_decoded(self):
        self.assertEqual(self.genes["g1"]["spans"], {"s1": [(10, 150)]})
        self.assertEqual(self.genes["g1"]["product"], "myosin, heavy chain")
        self.assertFalse(self.genes["g1"]["te_like"])
        self.assertTrue(self.genes["t1"]["te_like"])

    def test_masked_cds_by_class_family_and_gene(self):
        rows = [("s1", 0, 40, "fA", "Unknown"), ("s1", 140, 160, "fB", "Simple_repeat"), ("s1", 300, 400, "fC", "DNA/hAT")]
        classes, families, per_gene = go.summarise(self.genes, rows)
        total, by_class = classes["genes without TE products"]
        self.assertEqual((total, by_class), (140, {"Unknown": 30, "Other": 10}))
        self.assertEqual(classes["genes with TE products"], (100, {"DNA": 100}))
        self.assertEqual(families[("fA", "Unknown")], {"bp": 30, "genes": ["g1"], "named": ["g1"], "te_genes": 0})
        self.assertEqual(families[("fC", "DNA/hAT")]["te_genes"], 1)
        self.assertEqual(per_gene["g1"], ("myosin, heavy chain", False, 140, 40, ("fA", "Unknown")))

    def test_te_product_words(self):
        for product, expected in (("reverse transcriptase", True), ("Pol polyprotein", True), ("piggyBac transposable element-derived protein 4", True),
                                  ("hatching enzyme", False), ("polymerase delta", False), ("integrin beta-1", False)):
            self.assertEqual(bool(go.TE_PRODUCT.search(product)), expected, product)


SEQS_EMBL = """CC   header
XX
ID   ACROBAT1     repeatmasker; DNA;  ???;  12 BP.
CC   consensus
XX
SQ   Sequence 12 BP;
     gggcccggtt tt                                                       12
//
ID   ALIEN1_CA     repeatmasker; DNA;  ???;  8 BP.
SQ   Sequence 8 BP;
     acgtacgt                                                            8
//
""".splitlines(True)
META_EMBL = """ID   ACROBAT1     repeatmasker; DNA;  ???;  12 BP.
KW   DNA/PIF.
CC   RepeatMasker Annotations:
CC        Type: DNA
CC        SubType: PIF
CC        Species: Danio
CC        SearchStages: 
//
ID   ALIEN1_CA     repeatmasker; DNA;  ???;  8 BP.
CC   RepeatMasker Annotations:
CC        Type: Satellite
CC        SubType: 
CC        Species: 
//
""".splitlines(True)


class RepbaseLibrary(unittest.TestCase):
    def test_the_two_halves_are_joined_by_name(self):
        entries = rbm.build_repbase(SEQS_EMBL, META_EMBL)
        self.assertEqual(entries, [("ACROBAT1", "DNA", "PIF", "Danio", "GGGCCCGGTTTT"), ("ALIEN1_CA", "Satellite", "", "", "ACGTACGT")])
        self.assertEqual([rbm.label_of(e[1], e[2]) for e in entries], ["DNA/PIF", "Satellite"])

    def test_a_sequence_without_metadata_stops(self):
        with self.assertRaises(SystemExit):
            rbm.build_repbase(SEQS_EMBL, META_EMBL[:8])

    def test_support_needs_a_transposon_class(self):
        self.assertIn("DNA", rbm.TE_CLASSES)
        self.assertNotIn("Satellite", rbm.TE_CLASSES)


class GeneFilter(unittest.TestCase):
    GENOME = {"s": "AAATGGCTTTGCCCAAAAGGGTAGTTT"}   # ATG GCT TTG | CCC (intron AAAA) GGG TAG

    def test_plus_strand_two_exons(self):
        t = {"sequence": "s", "strand": "+", "segments": [(2, 14, 0), (18, 24, 0)]}
        self.assertEqual(gf.protein_of(t, self.GENOME), "MALPG")

    def test_minus_strand_and_phase(self):
        fwd = "ATGGCTTAA"                      # M A *
        genome = {"s": "CC" + gf.revcomp(fwd) + "GG"}
        t = {"sequence": "s", "strand": "-", "segments": [(2, 11, 0)]}
        self.assertEqual(gf.protein_of(t, genome), "MA")
        t2 = {"sequence": "s", "strand": "-", "segments": [(2, 11, 1)]}   # skip one base: TGG CTT AA
        self.assertEqual(gf.protein_of(t2, genome), "WL")

    def test_transposon_products_and_short_proteins_are_left_out(self):
        genome = {"s": "ATG" + "GCT" * 40 + "TAA"}
        tx = {"t1": {"sequence": "s", "strand": "+", "gene": "g1", "product": "myosin", "segments": [(0, 126, 0)]},
              "t2": {"sequence": "s", "strand": "+", "gene": "g2", "product": "transposase", "segments": [(0, 126, 0)]},
              "t3": {"sequence": "s", "strand": "+", "gene": "g3", "product": "tiny", "segments": [(0, 30, 0)]},
              "t4": {"sequence": "s", "strand": "+", "gene": "LOC1", "product": "uncharacterized protein LOC1", "segments": [(0, 126, 0)]}}
        proteins, skipped = gf.host_proteins(tx, genome)
        self.assertEqual(list(proteins), ["g1"])
        self.assertEqual(skipped, {"transposon product": 1, "internal stop or under 30 aa": 1, "uncharacterized or unnamed": 1})

    def test_evidence_a_needs_every_genome(self):
        genes = {"G1": [{"te_product": "no", "percent_masked": "80", "top_family": "f1", "product": "NACHT, LRR and PYD domains-containing protein 3"}] * 5,
                 "G2": [{"te_product": "no", "percent_masked": "80", "top_family": "f1", "product": "NLR family CARD domain-containing protein 3"}] * 5}
        fams = {"G1": [{"family": "f2", "other_genes_hit": "40", "named_genes_hit": "25"}, {"family": "f3", "other_genes_hit": "60", "named_genes_hit": "21"}],
                "G2": [{"family": "f2", "other_genes_hit": "40", "named_genes_hit": "19"}, {"family": "f3", "other_genes_hit": "60", "named_genes_hit": "22"}]}
        a = gf.evidence_a(genes, fams, 5, 20)
        self.assertTrue(a["f1"]["flag"])
        self.assertEqual(a["f1"]["by"], "gene families")
        self.assertFalse(a["f2"]["flag"])          # 19 named genes on G2; uncharacterized models do not count
        self.assertEqual(a["f2"]["genes_hit"], [25, 19])
        self.assertEqual((a["f3"]["flag"], a["f3"]["by"]), (True, "named genes"))

    def test_evidence_a_needs_the_named_gene_count(self):
        with self.assertRaises(SystemExit):
            gf.evidence_a({"G1": []}, {"G1": [{"family": "f2", "other_genes_hit": "25"}]}, 5, 20)

    def test_strong_and_weak_evidence_b(self):
        self.assertEqual(gf.b_strength(("h", 1e-30, 300.0, 0.45), "early endosome antigen 1", 0.30), "strong")
        # coverage only (decided 2026-11-17): a small match to a gene-family protein is weak
        self.assertEqual(gf.b_strength(("h", 1e-30, 300.0, 0.10), "protein NLRC3", 0.30), "weak")
        self.assertEqual(gf.b_strength(("h", 1e-30, 300.0, 0.10), "early endosome antigen 1", 0.30), "weak")
        # the earlier rule, behind --b-family-exception
        self.assertEqual(gf.b_strength(("h", 1e-30, 300.0, 0.10), "protein NLRC3", 0.30, True), "strong")
        self.assertEqual(gf.b_strength(("h", 1e-30, 300.0, 0.10), "trace amine-associated receptor 13c", 0.30, True), "strong")
        self.assertEqual(gf.b_strength(("h", 1e-30, 300.0, 0.10), "early endosome antigen 1", 0.30, True), "weak")

    def test_a_report_from_an_earlier_rule_is_stale(self):
        import tempfile
        d = Path(tempfile.mkdtemp())
        (d / "old.tsv").write_text("family\tevidence_A\tevidence_B\n")
        (d / "rule.tsv").write_text("family\tevidence_A\tevidence_B\tevidence_B_strength\ttag_category\tb_rule\n")
        (d / "new.tsv").write_text("family\tevidence_A\tevidence_B\tevidence_B_strength\ttag_category\tb_rule\tcurated\n")
        self.assertTrue(gf.report_is_stale(d / "old.tsv"))
        self.assertTrue(gf.report_is_stale(d / "rule.tsv"))       # before curated entries were exempted (2026-12-09)
        self.assertFalse(gf.report_is_stale(d / "new.tsv"))
        self.assertFalse(gf.report_is_stale(d / "absent.tsv"))

    def test_evidence_b_compares_with_transposon_proteins(self):
        host = gf.best_hits(["q1 h1 1e-30 300", "q1 h2 1e-20 200", "q2 h1 1e-30 300", "q3 h3 1e-8 120"])
        te = gf.best_hits(["q2 T1 1e-40 200"])
        self.assertEqual(host["q1"], ("h1", 1e-30, 300.0, None))
        self.assertEqual(gf.evidence_b(host, te, 1e-10, 2.0), {"q1"})   # q2: 300 < 2 x 200; q3: evalue too weak

    def test_host_match_coverage_on_both_strands(self):
        hits = gf.best_hits(["q1 h1 1e-30 300 101 400 1000", "q2 h2 1e-20 200 500 201 1000"])
        self.assertAlmostEqual(hits["q1"][3], 0.30)
        self.assertAlmostEqual(hits["q2"][3], 0.30)

    def test_files_of_the_first_method_are_found(self):
        import tempfile
        work = Path(tempfile.mkdtemp())
        for name in ("host_proteins.fa", "blastx_host.tsv", "host_db.pdb", "host_named.fa", "filter_report.tsv", "blastx_te.tsv"):
            (work / name).write_text("")
        self.assertEqual(sorted(p.name for p in gf.stale_files(work)), ["blastx_host.tsv", "host_db.pdb", "host_proteins.fa"])

    def test_decision_rule(self):
        self.assertEqual(gf.decide(True, "strong", True), ("tag", "A and B"))
        self.assertEqual(gf.decide(True, "", True), ("keep", "A only; Repbase transposon support"))
        self.assertEqual(gf.decide(True, "weak", False), ("tag", "A only; no Repbase support"))
        self.assertEqual(gf.decide(False, "strong", False), ("tag", "B only; no Repbase support"))
        self.assertEqual(gf.decide(False, "weak", False), ("keep", "weak B only (small host match, not a gene family): not tagged"))
        self.assertEqual(gf.decide(False, "", False), ("keep", ""))
        # curated entries are never tagged, whatever their evidence (2026-12-09)
        for a, b in ((True, "strong"), (True, ""), (False, "strong"), (False, "weak")):
            self.assertEqual(gf.decide(a, b, False, curated=True), ("keep", "curated entry: never tagged"))
        self.assertEqual(gf.decide(False, "", False, curated=True), ("keep", ""))

    def test_tag_categories(self):
        cases = {"protein NLRC3": "NLR", "tripartite motif-containing protein 16": "TRIM", "olfactory receptor 10Z1": "OR",
                 "trace amine-associated receptor 13c": "TAAR", "protocadherin alpha-2": "PCDH", "zinc finger protein 668": "ZNF",
                 "histone H1.0": "HIST", "histone-lysine N-methyltransferase SETD2": "OTHER", "tubulin alpha-1A chain": "TUB",
                 "tubulin-specific chaperone A": "OTHER", "homeodomain-interacting protein kinase 1": "OTHER"}
        for product, expected in cases.items():
            self.assertEqual(gf.category_of(product), expected, product)
        self.assertFalse(gf.HOST_FAMILIES.search("histone-lysine N-methyltransferase SETD2"))

    def test_tag_category_prefers_a_known_family(self):
        self.assertEqual(gf.tag_category("protein NLRC3", "strong", {"flag": True, "category": "TRIM"}), "NLR")
        self.assertEqual(gf.tag_category("myosin-7", "strong", {"flag": True, "category": "TRIM"}), "TRIM")
        self.assertEqual(gf.tag_category("myosin-7", "strong", {"flag": False}), "OTHER")
        self.assertEqual(gf.tag_category("", "", {"flag": True, "category": "MULTI"}), "MULTI")
        self.assertEqual(gf.tagged_name("MZ_MZ4f_rnd-1_family-163", "NLR", "LTR/Gypsy"), "MZ_MZ4f_rnd-1_family-163_hostgene-NLR#LTR/Gypsy")

    def test_a_filtered_version_uses_its_own_library(self):
        import tempfile
        root = Path(tempfile.mkdtemp())
        lib = root / "RI_v6" / "library"
        lib.mkdir(parents=True)
        (lib / "RI_v6-families.prefixed.fa").write_text(">A1#LTR/Gypsy\nACGT\n")
        (lib / "filter_record.json").write_text("{}")
        saved = c.version_folder
        c.version_folder = lambda version: root / version
        try:
            self.assertEqual(c.library_files("RI_v6")[0], "RI_v6")
        finally:
            c.version_folder = saved


class OneLabelPerBase(unittest.TestCase):
    def test_simple_repeat_inside_a_transposon_keeps_the_transposon_label(self):
        rows = [("s", 0, 100, "f1", "LTR/Gypsy", 500), ("s", 40, 60, "(CA)n", "Simple_repeat", 30)]
        self.assertEqual(la.one_label_per_base(rows), [("s", 0, 100, "f1", "LTR/Gypsy")])

    def test_overlapping_hits_split_at_the_higher_score(self):
        rows = [("s", 0, 60, "fa", "DNA/hAT", 300), ("s", 50, 100, "fb", "LTR/Gypsy", 400)]
        self.assertEqual(la.one_label_per_base(rows), [("s", 0, 50, "fa", "DNA/hAT"), ("s", 50, 100, "fb", "LTR/Gypsy")])

    def test_equal_scores_go_to_the_longer_annotation_and_gaps_stay_unmasked(self):
        rows = [("s", 0, 30, "short", "DNA", 200), ("s", 10, 80, "long", "LINE/L2", 200), ("s", 90, 95, "g", "Unknown", 50)]
        self.assertEqual(la.one_label_per_base(rows),
                         [("s", 0, 10, "short", "DNA"), ("s", 10, 80, "long", "LINE/L2"), ("s", 90, 95, "g", "Unknown")])

    def test_no_base_is_counted_twice_in_the_matrix(self):
        a = la.one_label_per_base([("s", 0, 100, "f1", "LTR/Gypsy", 500), ("s", 40, 60, "(CA)n", "Simple_repeat", 30)])
        b = la.one_label_per_base([("s", 0, 100, "g1", "DNA/hAT", 400)])
        m = la.class_matrix(a, b)
        self.assertEqual(la.agreement(m), (100, 0))
        self.assertNotIn(("Other", "DNA"), m)


class MaskingGain(unittest.TestCase):
    """On a 100-bp genome: v1 masks 0-30 (DNA), v2 20-50 (LTR), v3 40-60 (Unknown); together 0-60."""

    def setUp(self):
        sets = {"v1": cm.masked_sets([("s", 0, 30, "f1", "DNA")]),
                "v2": cm.masked_sets([("s", 20, 50, "f2", "LTR")]),
                "v3": cm.masked_sets([("s", 40, 60, "f3", "Unknown")])}
        self.rows = mg.gain_rows("G", sets, 100)

    def steps(self, order):
        return [(r[5], r[6]) for r in self.rows if r[1] == order and r[4] == "ALL"]

    def test_each_step_adds_only_new_bases(self):
        self.assertEqual(self.steps("v1 > v2 > v3"), [(30, 30), (20, 50), (10, 60)])
        self.assertEqual(self.steps("v3 > v2 > v1"), [(20, 20), (20, 40), (20, 60)])

    def test_every_order_ends_at_the_same_total(self):
        finals = {r[6] for r in self.rows if r[4] == "ALL" and r[2] == 3}
        self.assertEqual(finals, {60})
        self.assertEqual(len({r[1] for r in self.rows}), 6)

    def test_step_means_add_up_to_the_total(self):
        means = mg.step_means(self.rows)
        self.assertAlmostEqual(means[1], 80 / 3, places=2)   # first library: 30, 30 or 20 bp
        self.assertAlmostEqual(sum(means.values()), 60.0, places=2)

    def test_added_bases_carry_the_added_librarys_class(self):
        row = next(r for r in self.rows if r[1] == "v1 > v2 > v3" and r[2] == 2 and r[4] == "LTR")
        self.assertEqual(row[5], 20)


MaskingOverlapRows = [["G", "A vs B", "A", "ALL", 20, 10, 100, "20.000", "10.000"],
                      ["G", "A vs B", "B", "ALL", 20, 10, 100, "20.000", "10.000"]]


if __name__ == "__main__":
    unittest.main()
