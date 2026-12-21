"""
Tests for scripts/aquatic_split.py, on the synthetic data root in dat/fixtures/python/split. Each
test copies the root and writes its MANIFEST.sha256 over the copy, because a checkout may change
the fixtures' line endings and with them their digests.

Run: python -m unittest discover -s test/python
"""
import contextlib
import csv
import hashlib
import io
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import aquatic_split as sp  # noqa: E402

FX = os.path.join(REPO, "dat", "fixtures", "python", "split")


def read_bytes(path):
    with open(path, "rb") as f:
        return f.read()


class SplitRun(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.root = os.path.join(self.tmp, "root")
        shutil.copytree(FX, self.root)
        self.out = os.path.join(self.tmp, "out")
        self.write_manifest()

    def path(self, *parts):
        return os.path.join(self.root, *parts)

    def write_manifest(self):
        rels = ["habitat/obt_path_cache.csv", "habitat/habitat_taxon_calls.csv"]
        rel_dir = self.path("habitat", "omnicrobe_cache", "relations")
        rels += [f"habitat/omnicrobe_cache/relations/{f}" for f in sorted(os.listdir(rel_dir))]
        with open(self.path("MANIFEST.sha256"), "w", encoding="utf-8", newline="\n") as f:
            for rel in rels:
                d = hashlib.sha256(read_bytes(self.path(*rel.split("/")))).hexdigest()
                f.write(f"{d}  {rel}\n")

    def edit(self, rel, old, new):
        p = self.path(*rel.split("/"))
        text = read_bytes(p).decode("utf-8")
        self.assertIn(old, text)
        with open(p, "w", encoding="utf-8", newline="\n") as f:
            f.write(text.replace(old, new))

    def run_main(self):
        log = io.StringIO()
        with mock.patch.dict(os.environ, {"LNFINDER_DATA": self.root}), contextlib.redirect_stdout(log):
            sp.main(["--out", self.out])
        return log.getvalue()

    def table(self, name):
        with open(os.path.join(self.out, name), encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f))

    def assert_nothing_written(self):
        self.assertFalse(os.path.exists(os.path.join(self.out, "taxon_split.csv")))

    # ---- the outputs ----
    def test_taxon_split(self):
        self.run_main()
        self.assertEqual(read_bytes(os.path.join(self.out, "taxon_split.csv")), (
            b"taxid,m,f,other,subtype,m_terms,f_terms,other_terms,n_truncated,chem,carrier,ca\n"
            b"101,2,1,0,Marine,OBT:003105;OBT:000338,OBT:002455,,0,Hypersaline,1,0\n"
            b"103,1,1,1,Aquatic-unresolved,OBT:000338,OBT:002455,OBT:000468,0,Thermal,1,0\n"
            b"102,0,2,1,Freshwater,,OBT:000326;OBT:002455,OBT:009002,0,Hypersaline,0,1\n"
            b"104,0,0,2,Aquatic-unresolved,,,OBT:000468;OBT:009001,0,Hypersaline,0,0\n"))

    def test_term_classes(self):
        self.run_main()
        rows = self.table("term_classes.csv")
        self.assertEqual([(r["obtid"], r["class"], r["n_taxa"]) for r in rows], [
            ("OBT:000338", "marine", "2"), ("OBT:003105", "marine", "1"),
            ("OBT:002455", "freshwater", "3"), ("OBT:000326", "freshwater", "1"),
            ("OBT:000468", "other", "2"), ("OBT:009001", "other", "1"), ("OBT:009002", "other", "1")])
        by = {r["obtid"]: r for r in rows}
        self.assertEqual((by["OBT:003105"]["marine_nodes"], by["OBT:003105"]["seawater"]),
                         ("OBT:000338;OBT:003105", "1"))
        # freshwater nodes, but a saline ancestor or a Hypersaline keyword in the name: other
        self.assertEqual((by["OBT:009001"]["freshwater_nodes"], by["OBT:009001"]["saline_brackish_nodes"]),
                         ("OBT:000326", "OBT:002592"))
        self.assertEqual(by["OBT:009002"]["hypersaline_keywords_in_name"], "saltern;solar salt")

    def test_hypersaline_flag_terms(self):
        self.run_main()
        rows = self.table("hypersaline_flag_terms.csv")
        self.assertEqual([(r["obtid"], r["n_flagged_taxa"], r["kinds"], r["text_fallback_matches"]) for r in rows], [
            ("OBT:000326", "1", "text_only", "salin:1"),          # from a surface form, not the name
            ("OBT:003105", "1", "seawater", ""),
            ("OBT:009001", "1", "other_saline_water", ""),
            ("OBT:009002", "1", "text_only", "saltern:1;solar salt:1"),
            ("OBT:009021", "1", "text_only", "\\bsalts?\\b:1")])   # an isolation term counts too

    def test_split_rows(self):
        self.run_main()
        rows = self.table("split_rows.csv")
        with open(os.path.join(self.out, "split_rows.csv"), encoding="utf-8", newline="") as f:
            self.assertEqual(next(csv.reader(f)), sp.ROW_COLUMNS)
        v = {r["id"]: r["value"] for r in rows}
        self.assertEqual(len(v), len(rows))
        expected = {"S1.Freshwater.taxa": "1", "S1.Marine.taxa": "1", "S1.Aquatic-unresolved.taxa": "2",
                    "S1.Aquatic-unresolved.tie": "1", "S1.Aquatic-unresolved.no_marine_or_freshwater_term": "1",
                    "S1.terms.marine": "2", "S1.terms.freshwater": "2", "S1.terms.other": "3",
                    "S1.Aquatic-unresolved.flag.Thermal": "1", "S1.Marine.flag.Hypersaline": "1",
                    "S1.Hypersaline.taxa": "4", "S1.Hypersaline.by_group.Terrestrial": "1",
                    "S1.Hypersaline.port_anchor": "7", "S1.Hypersaline.seawater_terms_only": "1",
                    "S1.Hypersaline.seawater_and_other_terms": "0", "S1.Hypersaline.no_seawater_term": "3",
                    "S1.Hypersaline.source.seawater": "1", "S1.Hypersaline.source.other_saline_water": "1",
                    "S1.Hypersaline.source.text_only": "2", "S1.Hypersaline.source.saltern": "0",
                    "S1.check.regex_changes_taxa": "0", "S1.check.forms_changes_taxa": "0",
                    "S1.check.truncated_taxa": "0", "S1.check.uncapped_changes_taxa": "0"}
        self.assertEqual({k: v[k] for k in expected}, expected)
        self.assertTrue(all(r["excl1_status"] == "n/a" and r["lo"] == "" for r in rows))

    def test_report(self):
        log = self.run_main()
        self.assertIn("usable taxa 7; primary carriers 3; calcium-type family carriers 1", log)
        self.assertIn("equals the deposit's chemistry_flag_counts for 7 of 7 usable taxa", log)
        self.assertIn("keyword test on surface forms -> 1 taxon-term pairs, 0 taxa change", log)

    def test_default_output_directory(self):
        # scripts/results_tables.py reads split/taxon_split.csv under the data root
        with mock.patch.dict(os.environ, {"LNFINDER_DATA": self.root}), \
                contextlib.redirect_stdout(io.StringIO()):
            sp.main([])
        for name in ("taxon_split.csv", "term_classes.csv", "hypersaline_flag_terms.csv", "split_rows.csv"):
            self.assertTrue(os.path.exists(self.path("split", name)), name)

    # ---- the checks ----
    def test_a_relations_file_unlike_the_manifest_stops_the_run(self):
        self.edit("habitat/omnicrobe_cache/relations/101.json", "sea water", "seawater")
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("relations/101.json", str(cm.exception.code))
        self.assert_nothing_written()

    def test_a_port_that_disagrees_with_the_deposit_stops_the_run(self):
        self.edit("habitat/habitat_taxon_calls.csv", "primary,105,false,true,Bacillota,Host-animal",
                  "primary,105,false,true,Bacillota,Terrestrial")
        self.write_manifest()
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("taxon 105", str(cm.exception.code))
        self.assert_nothing_written()

    def test_a_hypersaline_count_unlike_the_deposit_stops_the_run(self):
        self.edit("habitat/habitat_taxon_calls.csv", "Hypersaline,Hypersaline:2", "Hypersaline,Hypersaline:1")
        self.write_manifest()
        with self.assertRaises(SystemExit):
            self.run_main()
        self.assert_nothing_written()

    def test_carriers_unlike_the_scan_hits_stop_the_run(self):
        self.edit("scan/uniform_scan_taxa.csv", "106,0,1", "106,0,0")
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("family carriers", str(cm.exception.code))
        self.assert_nothing_written()

    def test_missing_inputs_are_named(self):
        os.remove(self.path("habitat", "omnicrobe_cache", "relations", "104.json"))
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("no stored relations file", str(cm.exception.code))
        os.remove(self.path("scan", "uniform_scan_hits.csv"))
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("scripts/uniform_scan.py", str(cm.exception.code))
        os.remove(self.path("MANIFEST.sha256"))
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("<data root>/MANIFEST.sha256", str(cm.exception.code))
        self.assert_nothing_written()


class Rules(unittest.TestCase):
    PATHS = {"A1": "/OBT:000001/OBT:000047/A1", "A2": "/OBT:000001/OBT:000047/A2",
             "T1": "/OBT:000001/OBT:000158/T1", "L1": "/OBT:000001/OBT:000007/L1",
             "G1": "/OBT:000001/OBT:000010", "F1": "/OBT:000001/OBT:000008/F1",
             "OBT:000061": "/OBT:000001/OBT:000061"}

    def test_the_lists_are_read_from_the_julia_source(self):
        with open(sp.ENV_TOOLS, encoding="utf-8") as f:
            kw, rx, obt = sp.hypersaline_lists(f.read())
        self.assertEqual((kw, rx, obt), (sp.HS_KW_DEFINED, sp.HS_RE_DEFINED, sp.HS_OBT_DEFINED))
        sp.check_lists(kw, rx, obt)
        with self.assertRaises(SystemExit):
            sp.check_lists(kw[:-1], rx, obt)

    def test_type_axis_ties(self):
        self.assertEqual(sp.aggregate_type(["A1", "A2", "T1"], self.PATHS)["habitat_type"], "Aquatic")
        r = sp.aggregate_type(["A1", "T1", "T1"], self.PATHS)              # one term each; mentions decide
        self.assertEqual((r["habitat_type"], r["resolved_by"]), ("Terrestrial", "mentions"))
        r = sp.aggregate_type(["A1", "T1"], self.PATHS)
        self.assertEqual((r["habitat_type"], r["resolved_by"]), ("Aquatic|Terrestrial", "fractional"))

    def test_generic_lab_medium_and_isolation_terms(self):
        r = sp.aggregate_type(["G1", "OBT:000061", "L1", "F1", "T1"], self.PATHS)
        self.assertEqual((r["type_terms"], r["habitat_type"]), (["T1"], "Terrestrial"))
        rules = sp.Rules(self.PATHS, sp.HS_KW_DEFINED, sp.HS_RE_DEFINED, sp.HS_OBT_DEFINED)
        kept, tt, n_ex, _ = rules.kept_terms(["G1", "OBT:000061", "L1", "F1", "T1"])
        self.assertEqual((kept, tt, n_ex), (["F1", "T1"], ["T1"], 5))      # the isolation term is kept

    def test_the_cap_of_fifty_distinct_terms(self):
        paths = {f"A{i:02d}": f"/OBT:000047/A{i:02d}" for i in range(52)}
        paths["OBT:000061"] = "/OBT:000061"
        rules = sp.Rules(paths, sp.HS_KW_DEFINED, sp.HS_RE_DEFINED, sp.HS_OBT_DEFINED)
        obtids = ["OBT:000061"] * 3 + list(paths)          # the generic term ranks first and is skipped
        kept, tt, n_ex, mentions = rules.kept_terms(obtids)
        self.assertEqual((len(kept), n_ex, len(mentions) - n_ex), (50, 51, 2))

    def test_classify(self):
        paths = {"M": "/OBT:000047/OBT:000338/OBT:002455/M",                  # marine and freshwater nodes
                 "F": "/OBT:000047/OBT:000326/F", "S": "/OBT:000047/OBT:000326/OBT:002371/S",
                 "K": "/OBT:000047/OBT:000326/K"}
        rules = sp.Rules(paths, sp.HS_KW_DEFINED, sp.HS_RE_DEFINED, sp.HS_OBT_DEFINED)
        self.assertEqual(rules.classify("M", "m"), "marine")
        self.assertEqual(rules.classify("F", "pond"), "freshwater")
        self.assertEqual(rules.classify("S", "estuary"), "other")             # brackish water ancestor
        self.assertEqual(rules.classify("K", "brine pool"), "other")          # a Hypersaline keyword
        self.assertEqual(rules.classify("K", "salt pond"), "freshwater")      # a pattern, not a keyword
        self.assertEqual(rules.classify("K", "salt pond", regex=True), "other")

    def test_a_path_that_does_not_end_in_its_term_stops_the_run(self):
        rules = sp.Rules({"X": "/OBT:000047/Y"}, sp.HS_KW_DEFINED, sp.HS_RE_DEFINED, sp.HS_OBT_DEFINED)
        with self.assertRaises(SystemExit):
            rules.ancestors("X")

    def test_parse_items_and_assign(self):
        items = [{"obtid": "A", "obt_object": {"name": "a"}}, {"obtid": "", "obt_object": {"name": "b"}},
                 {"obt_object": {"name": "c"}}, {"obtid": "D"}, {"obtid": "E", "obt_objects": [{"name": "e"}]},
                 {"obtid": "F", "obt_forms": ["", "f"]}, "not a relation"]
        self.assertEqual([it["obtid"] for it in sp.parse_items(items)], ["A", "E", "F"])
        self.assertEqual([sp.assign(2, 1), sp.assign(1, 2), sp.assign(1, 1), sp.assign(0, 0)],
                         ["Marine", "Freshwater", "Aquatic-unresolved", "Aquatic-unresolved"])
        self.assertEqual(sp.parse_counts("Thermal:3;Alkaline:1"), {"Thermal": 3, "Alkaline": 1})


if __name__ == "__main__":
    unittest.main()
