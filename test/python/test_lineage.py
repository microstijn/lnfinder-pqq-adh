"""
Tests for scripts/lineage.py, on the synthetic taxonomy dump in dat/fixtures/python/lineage.
The dump's digests are computed here and handed over in a manifest of the test's own, because
a checkout may change the fixtures' line endings and with them their digests.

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
import lineage  # noqa: E402

FX = os.path.join(REPO, "dat", "fixtures", "python", "lineage")
DUMP = os.path.join(FX, "taxdump")


def read_bytes(path):
    with open(path, "rb") as f:
        return f.read()


def digest(path):
    return hashlib.sha256(read_bytes(path)).hexdigest()


class Lineage(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.root = os.path.join(self.tmp, "root")
        os.makedirs(os.path.join(self.root, "habitat"))
        shutil.copy(os.path.join(FX, "habitat", "prokaryote_taxa.csv"), os.path.join(self.root, "habitat"))
        self.manifest = os.path.join(self.tmp, "manifest.sha256")
        self.write_manifest()
        self.out = os.path.join(self.tmp, "pool_lineage.csv")
        self.env = {"LNFINDER_DATA": self.root, "LNFINDER_TAXDUMP": DUMP}

    def write_manifest(self, wrong=None):
        with open(self.manifest, "w", encoding="utf-8", newline="\n") as f:
            f.write("# --- optional: checked only if present ---\n")
            for name in lineage.DUMP_FILES:
                d = "0" * 64 if name == wrong else digest(os.path.join(DUMP, name))
                f.write(f"{d}  derived/taxdump/{name}\n")

    def run_main(self, *extra):
        log = io.StringIO()
        with mock.patch.dict(os.environ, self.env), contextlib.redirect_stdout(log):
            lineage.main(["--manifest", self.manifest, "--out", self.out, *extra])
        return log.getvalue()

    def rows(self):
        with open(self.out, encoding="utf-8", newline="") as f:
            return {r["taxid"]: r for r in csv.DictReader(f)}

    def test_complete_lineages_with_nested_placeholders(self):
        self.run_main()
        r = self.rows()
        self.assertEqual(list(r), ["408", "5004", "6001", "999", "888", "7001"])     # the pool's order
        ranks = ("phylum", "class", "order", "family", "genus")
        self.assertEqual([r["408"][k] for k in ranks], ["Pseudomonadota", "Alphaproteobacteria", "Hyphomicrobiales",
                                                         "Methylobacteriaceae", "Methylobacterium"])
        # a rank the dump does not assign is nested under the nearest assigned rank above it
        self.assertEqual(r["5004"]["class"], "Chloroflexota [no class]")
        self.assertEqual(r["5004"]["order"], "Fixtureales")
        self.assertEqual([r["6001"][k] for k in ("family", "genus")],
                         ["Methanobacteriales [no family]", "Methanobacteriales [no genus]"])
        self.assertEqual(r["7001"]["phylum"], "Bacteria [no phylum]")
        # a merged TaxID is followed; the deposit's phylum is kept beside the dump's
        self.assertEqual((r["999"]["dump_taxid"], r["999"]["genus"], r["999"]["deposit_phylum"]),
                         ("408", "Methylobacterium", "Pseudomonadota"))
        # a TaxID the dump does not hold gets the placeholder chain under "Archaea"
        self.assertEqual([r["888"][k] for k in ranks], [f"Archaea [no {k}]" for k in ranks])
        self.assertEqual(r["888"]["deposit_phylum"], "Bacteroidota")

    def test_report_and_counts(self):
        log = self.run_main()
        self.assertIn("taxdump: all four files match the recorded digests", log)
        self.assertIn("merged ids followed 1; deleted ids 1; unresolved [888]", log)
        parent, rank, merged, _ = lineage.load_dump(DUMP)
        with open(os.path.join(self.root, "habitat", "prokaryote_taxa.csv"), encoding="utf-8", newline="") as f:
            taxa = list(csv.DictReader(f))
        _, placeholders, unresolved = lineage.lineage_rows(taxa, DUMP, parent, rank, merged)
        self.assertEqual(dict(placeholders), {"phylum": 2, "class": 3, "order": 2, "family": 3, "genus": 3})
        self.assertEqual(unresolved, [888])

    def test_rows_end_in_crlf(self):
        self.run_main()
        raw = read_bytes(self.out)
        self.assertTrue(raw.startswith(b"taxid,dump_taxid,phylum,class,order,family,genus,deposit_phylum\r\n"))
        self.assertEqual(raw.count(b"\r\n"), 7)

    def test_a_dump_with_other_digests_stops_unless_allowed(self):
        self.write_manifest(wrong="names.dmp")
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("names.dmp", str(cm.exception.code))
        self.assertFalse(os.path.exists(self.out))
        log = self.run_main("--allow-other-dump")
        self.assertIn("names.dmp differ from the recorded digests", log)
        self.assertTrue(os.path.exists(self.out))

    def test_missing_inputs_are_named(self):
        self.env["LNFINDER_TAXDUMP"] = os.path.join(self.tmp, "empty")
        os.makedirs(self.env["LNFINDER_TAXDUMP"])
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("$LNFINDER_TAXDUMP", str(cm.exception.code))
        self.env["LNFINDER_TAXDUMP"] = DUMP
        os.remove(os.path.join(self.root, "habitat", "prokaryote_taxa.csv"))
        with self.assertRaises(SystemExit) as cm:
            self.run_main()
        self.assertIn("<data root>/habitat/prokaryote_taxa.csv", str(cm.exception.code))

    def test_default_output_path(self):
        # scripts/lineage_glmm.jl reads lineage/pool_lineage.csv under the data root
        with mock.patch.dict(os.environ, self.env), contextlib.redirect_stdout(io.StringIO()):
            lineage.main(["--manifest", self.manifest])
        self.assertTrue(os.path.exists(os.path.join(self.root, "lineage", "pool_lineage.csv")))

    def test_dump_location(self):
        with mock.patch.dict(os.environ, {"LNFINDER_TAXDUMP": ""}):
            self.assertEqual(lineage.taxdump_dir(self.root), os.path.join(self.root, "derived", "taxdump"))
        with mock.patch.dict(os.environ, {"LNFINDER_TAXDUMP": DUMP}):
            self.assertEqual(lineage.taxdump_dir(self.root), os.path.abspath(DUMP))

    def test_the_repository_manifest_holds_the_dump_the_analysis_used(self):
        self.assertEqual(lineage.recorded_digests(lineage.DATA_MANIFEST), {
            "delnodes.dmp": "d01aa7db20a5e85dd550f54b0872427f4ce11deaa89555422a36ec90ef62da9c",
            "merged.dmp": "dcc3f3f2259f010c19cfebecc2a969cc005ce04fe790cb298659e7964bf94750",
            "names.dmp": "ac1f70a27251aca5271fb990319c6c7f32672b799c278266430bba0710e643a0",
            "nodes.dmp": "6192869080fb9fbb55628a8960ec9398a1d48cc7fbbb2493ec34988ae1c1cff5",
        })


if __name__ == "__main__":
    unittest.main()
