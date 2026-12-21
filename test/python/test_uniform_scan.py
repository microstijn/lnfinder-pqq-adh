"""
Tests for scripts/uniform_scan.py: everything except the HMMER runs and the network, on the
synthetic fixtures in dat/fixtures/python/scan. The fetches are replaced by stand-ins, so the
digest checks are tested without a connection.

Run: python -m unittest discover -s test/python
"""
import contextlib
import csv
import gzip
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
import uniform_scan as us  # noqa: E402

FX = os.path.join(REPO, "dat", "fixtures", "python", "scan")
DOWNLOADS = os.path.join(FX, "downloads")
POOL = {11, 12, 13, 14, 16}


def read_bytes(path):
    with open(path, "rb") as f:
        return f.read()


def quiet(f, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*args, **kwargs)


class TempDir(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def copy(self, src, name):
        dst = os.path.join(self.tmp, name)
        shutil.copytree(src, dst)
        return dst


class Candidates(TempDir):
    def test_union_by_accession_under_exact_pool_taxids(self):
        cand, seqs = us.collect_candidates(DOWNLOADS, POOL)
        self.assertEqual(set(cand), {"FX0001", "FX0002", "FX0004", "FX0005", "FX0007"})
        self.assertNotIn("FX0003", cand)          # TaxID 99 is not a pool taxon
        self.assertNotIn("FX0006", cand)          # TaxID 15 is outside the pool
        self.assertEqual(cand["FX0007"], {"taxid": 13, "length": 620, "interpro": "IPR017512;"})
        # an entry in both downloads takes the family page's row, which is read second
        self.assertEqual(cand["FX0001"]["interpro"], "IPR018391;IPR017512;IPR011047;")
        self.assertEqual(seqs["FX0001"], "MKKDYDKKKKAAAA")   # wrapped lines joined

    def test_a_candidate_without_a_sequence_stops_the_run(self):
        dl = self.copy(DOWNLOADS, "dl")
        with open(os.path.join(dl, "ipr017512_fasta", "page_0001.fasta"), "w", encoding="utf-8") as f:
            f.write(">tr|FX0001|FX0001_FIXT Fixture protein 1 OX=11\nMKKDYDKKKKAAAA\n")
        with self.assertRaises(SystemExit):
            us.collect_candidates(dl, POOL)

    def test_written_files_are_sorted_lf_and_read_back_unchanged(self):
        cand, seqs = us.collect_candidates(DOWNLOADS, POOL)
        us.write_candidates(cand, seqs, self.tmp)
        fa = os.path.join(self.tmp, "pool_candidates.fasta")
        tsv = os.path.join(self.tmp, "pool_candidates.tsv")
        raw = read_bytes(fa)
        self.assertNotIn(b"\r", raw)
        self.assertTrue(raw.startswith(b">FX0001\nMKKDYDKKKKAAAA\n>FX0002\n"))
        lines = read_bytes(tsv).split(b"\n")
        self.assertEqual(lines[0], b"accession\ttaxid\tlength\tinterpro")
        self.assertEqual([ln.split(b"\t")[0] for ln in lines[1:-1]],
                         [b"FX0001", b"FX0002", b"FX0004", b"FX0005", b"FX0007"])
        self.assertEqual(us.read_candidates(fa, tsv, POOL), (cand, seqs))

    def test_reading_refuses_files_that_do_not_belong_together(self):
        cand, seqs = us.collect_candidates(DOWNLOADS, POOL)
        us.write_candidates(cand, seqs, self.tmp)
        fa = os.path.join(self.tmp, "pool_candidates.fasta")
        tsv = os.path.join(self.tmp, "pool_candidates.tsv")
        with self.assertRaises(SystemExit):          # a pool without taxon 13
            us.read_candidates(fa, tsv, POOL - {13})
        with open(tsv, "a", encoding="utf-8", newline="\n") as f:
            f.write("FX0002\t12\t300\tIPR011047;\n")     # listed twice
        with self.assertRaises(SystemExit):
            us.read_candidates(fa, tsv, POOL)
        us.write_candidates(cand, seqs, self.tmp)
        with open(fa, "a", encoding="utf-8", newline="\n") as f:
            f.write(">FX9999\nMKK\n")                    # a sequence the table does not list
        with self.assertRaises(SystemExit):
            us.read_candidates(fa, tsv, POOL)


class Extract(TempDir):
    def setUp(self):
        super().setUp()
        self.root = self.copy(os.path.join(FX, "root"), "root")
        self.out = os.path.join(self.tmp, "out")

    def test_writes_the_two_files_after_anchor_a1(self):
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            us.extract(self.root, DOWNLOADS, DOWNLOADS, self.out)
        self.assertIn("A1 candidates: frame 3 vs the scan's 3", log.getvalue())
        for f in ("pool_candidates.fasta", "pool_candidates.tsv"):
            self.assertTrue(os.path.exists(os.path.join(self.out, f)))

    def test_a1_failure_writes_nothing(self):
        dl = self.copy(DOWNLOADS, "dl")
        with open(os.path.join(dl, "candidates.fasta"), "a", encoding="utf-8") as f:
            f.write(">tr|FX0004|FX0004_FIXT Fixture protein 4 OX=13\nMKKYDKKKK\n")
        with self.assertRaises(SystemExit):
            quiet(us.extract, self.root, dl, dl, self.out)
        self.assertFalse(os.path.exists(os.path.join(self.out, "pool_candidates.fasta")))

    def test_downloads_of_another_release_are_refused(self):
        dl = self.copy(DOWNLOADS, "dl")
        with open(os.path.join(dl, "uniprot_release.txt"), "w", encoding="utf-8") as f:
            f.write("X-UniProt-Release\tOTHER\n")
        with self.assertRaises(SystemExit) as cm:
            quiet(us.extract, self.root, dl, dl, self.out)
        self.assertIn("uniprot_release.txt", str(cm.exception.code))

    def test_a_release_check_that_cannot_run_says_so(self):
        dl = self.copy(DOWNLOADS, "dl")
        os.remove(os.path.join(dl, "uniprot_release_IPR017512.txt"))
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            us.extract(self.root, dl, dl, self.out)
        self.assertIn("release check of uniprot_release_IPR017512.txt not run: the file is not in the "
                      "download directory", log.getvalue())
        self.assertNotIn("release check of uniprot_release.txt not run", log.getvalue())

    def test_a_typed_directory_is_reported_as_typed(self):
        with self.assertRaises(SystemExit) as cm:
            us.extract(self.root, os.path.join(self.tmp, "absent"), "my/downloads", self.out)
        self.assertIn("my/downloads", str(cm.exception.code))

    def test_a_missing_deposit_input_names_its_place_in_the_layout(self):
        os.remove(os.path.join(self.root, "habitat", "habitat_taxon_calls.csv"))
        with self.assertRaises(SystemExit) as cm:
            us.extract(self.root, DOWNLOADS, DOWNLOADS, self.out)
        msg = str(cm.exception.code)
        self.assertIn("<data root>/habitat/habitat_taxon_calls.csv", msg)
        self.assertIn("$LNFINDER_DATA", msg)


class DepositTables(unittest.TestCase):
    def test_pool_is_the_primary_rows_in_the_pool(self):
        pool, in_census, dep = us.read_pool(os.path.join(FX, "root", "habitat", "habitat_taxon_calls.csv"))
        self.assertEqual(pool, POOL)
        self.assertEqual(in_census, {13, 14, 16})
        self.assertEqual(dep[11]["n_ln_seqs"], "0")           # the primary row, not the legacy one

    def test_frame_check(self):
        self.assertEqual(us.check_frame({1, 2, 3}, {3}, {1, 2, 3}), [3])
        self.assertEqual(us.check_frame({1, 2, 3}, {3}, {1, 2}), [])
        with self.assertRaises(SystemExit):
            us.check_frame({1, 2, 3}, {3}, {1})                # misses a taxon outside the census
        with self.assertRaises(SystemExit):
            us.check_frame({1, 2, 3}, {3}, {1, 2, 4})          # holds a taxon outside the pool

    def test_threshold_record(self):
        rec = us.read_record(os.path.join(FX, "root", "habitat", "background_scan", "threshold.txt"))
        self.assertEqual(float(rec["threshold_bits"]), 28.1)
        self.assertEqual(int(rec["active_site_column"]), 4)

    def test_the_repository_manifest_records_the_reference_pair(self):
        self.assertEqual(us.manifest_digest(us.REFS_MANIFEST_KEY),
                         "4d40d4d77016f8682bcdc7035f9f9927c89b7d35621f68d74379b0db9830548f")
        with self.assertRaises(SystemExit):
            us.manifest_digest("no/such/file")


class HmmerOutputs(unittest.TestCase):
    def test_tblout_full_sequence_scores(self):
        bits = us.read_tblout(os.path.join(FX, "census.tblout"), name=lambda t: t.split("|")[1])
        self.assertEqual(bits, {"FX0001": 350.5, "FX0002": 28.1, "FX0004": 28.0})
        self.assertEqual({a for a, b in bits.items() if b >= 28.1}, {"FX0001", "FX0002"})

    def test_model_cutoffs(self):
        model = os.path.join(FX, "model_header.hmm")
        self.assertEqual(us.hmm_cut(model, "TC"), 480.05)
        self.assertEqual(us.hmm_cut(model, "NC"), 249.8)
        with self.assertRaises(SystemExit):
            us.hmm_cut(model, "XX")

    def test_a2m_match_states_only(self):
        match = us.parse_a2m(os.path.join(FX, "hits_with_refs.a2m"))
        self.assertEqual("".join(match["C5B120"]), "MKKDWDKKKK")
        self.assertEqual("".join(match["P16027"]), "MKKDWAKKKK")
        self.assertEqual("".join(match["FX0001"]), "MKKDYDKKKK")    # two lines joined
        self.assertEqual("".join(match["FX0007"]), "MKKDYTKKKK")    # trailing insert dropped

    def test_calibration_and_metal_calls(self):
        match = us.parse_a2m(os.path.join(FX, "hits_with_refs.a2m"))
        self.assertEqual(us.calibrate(match), [3])                   # model column 4
        calls = {a: us.metal(match[a], 3) for a in ("FX0001", "FX0002", "FX0004", "FX0005", "FX0007")}
        self.assertEqual(calls, {"FX0001": "Lanthanide", "FX0002": "Calcium", "FX0004": "Gap",
                                 "FX0005": "Unknown", "FX0007": "Calcium"})
        self.assertEqual(us.metal(list("MKKDY"), 3), "Gap")         # alignment ends inside the motif

    def test_a4_compares_per_taxon_classes(self):
        scan_pub = us.read_scan_table(os.path.join(FX, "root", "habitat", "background_pqq_scan.csv"))
        cand = {"FX0001": {"taxid": 11}, "FX0002": {"taxid": 12}, "FX0005": {"taxid": 14}}
        cls = {"FX0001": "Lanthanide", "FX0002": "Calcium", "FX0005": "Unknown"}
        quiet(us.check_a4, set(scan_pub), scan_pub, set(cand), cand, cls)
        cls["FX0005"] = "Gap"
        with self.assertRaises(SystemExit):
            quiet(us.check_a4, set(scan_pub), scan_pub, set(cand), cand, cls)


class FamilyBand(unittest.TestCase):
    CUT = {"TIGR03075": {"TC": 480.05, "NC": 249.8}, "TIGR03074": {"TC": 832.65, "NC": 552.25}}

    def band(self, **scores):
        return us.family_band(scores, self.CUT)

    def test_bands(self):
        self.assertEqual(self.band(TIGR03075=480.05), "family_TC")             # at the trusted cutoff
        self.assertEqual(self.band(TIGR03075=600.0, TIGR03074=900.0), "family_TC")
        self.assertEqual(self.band(TIGR03075=480.04, TIGR03074=900.0), "glucoseDH_like")
        self.assertEqual(self.band(TIGR03075=300.0, TIGR03074=300.0), "family_NC")
        self.assertEqual(self.band(TIGR03075=249.8), "family_NC")             # at the noise cutoff
        self.assertEqual(self.band(TIGR03074=10.0), "glucoseDH_like")         # no TIGR03075 score is 0
        self.assertEqual(self.band(TIGR03075=100.0, TIGR03074=50.0), "weak")
        self.assertEqual(self.band(), "weak")


class Rows(TempDir):
    def test_one_row_per_pool_taxon(self):
        pool, in_census, dep = us.read_pool(os.path.join(FX, "root", "habitat", "habitat_taxon_calls.csv"))
        scan_pub = us.read_scan_table(os.path.join(FX, "root", "habitat", "background_pqq_scan.csv"))
        cand, _ = us.collect_candidates(DOWNLOADS, POOL)
        hits = {"FX0001", "FX0002", "FX0005", "FX0007"}
        cls = {"FX0001": "Lanthanide", "FX0002": "Calcium", "FX0005": "Unknown", "FX0007": "Calcium"}
        band = {"FX0001": "family_TC", "FX0002": "family_TC", "FX0005": "weak", "FX0007": "family_NC"}
        rows = {r["taxid"]: r for r in us.taxon_rows(pool, in_census, dep, scan_pub, cand, hits, cls, band)}
        self.assertEqual(sorted(rows), [11, 12, 13, 14, 16])
        self.assertEqual((rows[11]["n_ln"], rows[11]["n_ln_family_TC"], rows[11]["carrier_uniform_family_TC"],
                          rows[11]["carrier_published"]), (1, 1, 1, 1))
        self.assertEqual((rows[12]["n_ca"], rows[12]["carrier_uniform_any"], rows[12]["carrier_published"]),
                         (1, 0, 0))
        # in the census: the deposit's call is the census's (n_ln_seqs), not the scan's
        self.assertEqual((rows[13]["n_candidates"], rows[13]["n_hits"], rows[13]["carrier_published"]), (2, 1, 1))
        self.assertEqual((rows[14]["in_census"], rows[14]["carrier_published"]), (1, 0))
        self.assertEqual(rows[16]["n_candidates"], 0)
        self.assertEqual(list(rows[11]), [
            "taxid", "in_census", "n_candidates", "n_hits", "n_ln", "n_ca", "n_ln_family_TC", "n_ln_family_NC",
            "n_ln_glucoseDH_like", "n_ln_weak", "carrier_published", "carrier_uniform_any",
            "carrier_uniform_family_TC", "carrier_uniform_family_NC"])

    def test_hit_table_bytes(self):
        cand = {"FX0001": {"taxid": 11, "length": 600, "interpro": "IPR011047;IPR017512;"},
                "FX0002": {"taxid": 12, "length": 300, "interpro": "IPR011047;"}}
        rows = us.hit_rows({"FX0002", "FX0001"}, cand, {"FX0001": 350.5, "FX0002": 28.1},
                           {"FX0001": "DYD", "FX0002": "DYS"}, {"FX0001": "Lanthanide", "FX0002": "Calcium"},
                           {"FX0001": {"TIGR03075": 612.3}, "FX0002": {}},
                           {"FX0001": "family_TC", "FX0002": "weak"})
        path = os.path.join(self.tmp, "hits.csv")
        us.write_atomic(path, rows, us.write_hits_csv)
        self.assertEqual(read_bytes(path), (
            b"accession,taxid,length,census_bits,site_319_321,metal_call,TIGR03075_bits,TIGR03074_bits,"
            b"family_band,ipr017512\r\n"
            b"FX0001,11,600,350.5,DYD,Lanthanide,612.3,0.0,family_TC,1\r\n"
            b"FX0002,12,300,28.1,DYS,Calcium,0.0,0.0,weak,0\r\n"))
        self.assertFalse(os.path.exists(path + ".part"))


class Fetched(TempDir):
    def test_a_model_with_the_recorded_digest_is_kept(self):
        body = b"HMMER3/f fixture\n"
        with mock.patch.dict(us.FAMILY_MODELS, {"TIGR03075": hashlib.sha256(body).hexdigest()}), \
                mock.patch.object(us, "fetch", return_value=gzip.compress(body)):
            path = us.family_model("TIGR03075", self.tmp)
        self.assertEqual(read_bytes(path), body)

    def test_a_model_with_another_digest_stops_the_run(self):
        with mock.patch.dict(us.FAMILY_MODELS, {"TIGR03075": "0" * 64}), \
                mock.patch.object(us, "fetch", return_value=b"HMMER3/f something else\n"):
            with self.assertRaises(SystemExit) as cm:
                us.family_model("TIGR03075", self.tmp)
        self.assertIn("0" * 64, str(cm.exception.code))
        self.assertFalse(os.path.exists(os.path.join(self.tmp, "TIGR03075.hmm")))

    def test_a_placed_copy_is_used_without_the_network(self):
        body = b"HMMER3/f placed\n"
        with open(os.path.join(self.tmp, "TIGR03074.hmm"), "wb") as f:
            f.write(body)
        with mock.patch.dict(us.FAMILY_MODELS, {"TIGR03074": hashlib.sha256(body).hexdigest()}), \
                mock.patch.object(us, "fetch", side_effect=AssertionError("no fetch expected")):
            self.assertEqual(us.family_model("TIGR03074", self.tmp), os.path.join(self.tmp, "TIGR03074.hmm"))

    def test_reference_pair(self):
        pair = b">sp|C5B120|X\nMKK\n>sp|P16027|Y\nMKK\n"
        digest = hashlib.sha256(pair).hexdigest()
        work, dl = os.path.join(self.tmp, "work"), os.path.join(self.tmp, "dl")
        os.makedirs(work)
        os.makedirs(dl)
        with mock.patch.object(us, "manifest_digest", return_value=digest):
            # fetched when no copy is present, in the order Ln then Ca
            with mock.patch.object(us, "fetch", side_effect=[b">sp|C5B120|X\nMKK\n", b">sp|P16027|Y\nMKK\n"]):
                self.assertEqual(us.reference_pair(dl, work), (os.path.join(work, "refs.fasta"), "UniProt"))
            # the scan's own copy comes first
            with open(os.path.join(dl, "refs.fasta"), "wb") as f:
                f.write(pair)
            self.assertEqual(us.reference_pair(dl, work), (os.path.join(dl, "refs.fasta"), "file"))
            with open(os.path.join(dl, "refs.fasta"), "wb") as f:
                f.write(pair + b"X\n")
            with self.assertRaises(SystemExit):
                us.reference_pair(dl, work)
        with mock.patch.object(us, "manifest_digest", return_value="0" * 64), \
                mock.patch.object(us, "fetch", return_value=b">other\n"):
            with self.assertRaises(SystemExit):
                us.reference_pair(os.path.join(self.tmp, "none"), os.path.join(self.tmp, "none"))


class ScanWithoutHmmer(TempDir):
    """The whole scan() flow, with HMMER replaced by a stand-in that writes the tables HMMER
    would: the anchors, the metal calls, the bands and both output tables run as they do on
    real data."""
    CENSUS = {"FX0001": 350.5, "FX0002": 28.1, "FX0004": 28.0, "FX0005": 30.2, "FX0007": 45.0}
    FAMILY = {"TIGR03075": {"FX0001": 612.3, "FX0002": 300.0, "FX0005": 100.0, "FX0007": 490.0},
              "TIGR03074": {"FX0001": 100.0, "FX0005": 900.0}}

    def setUp(self):
        super().setUp()
        self.root = self.copy(os.path.join(FX, "root"), "root")
        with open(os.path.join(self.root, "habitat", "background_scan", "threshold.txt"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write(f"threshold_bits\t28.1000\nactive_site_column\t4\nhmm_sha256\t{us.sha256(us.CENSUS_HMM)}\n")
        quiet(us.extract, self.root, DOWNLOADS, DOWNLOADS, os.path.join(self.root, "scan"))
        self.work, self.out = os.path.join(self.tmp, "work"), os.path.join(self.tmp, "out")
        self.refs = os.path.join(self.tmp, "refs.fasta")
        with open(self.refs, "w", encoding="utf-8", newline="\n") as f:
            f.write(">sp|C5B120|LNREF_FIXT\nMKKDWDKKKK\n>sp|P16027|CAREF_FIXT\nMKKDWAKKKK\n")

    def fake_hmmer(self, args):
        args = [str(a) for a in args]
        if args[0] == "hmmalign":
            shutil.copy(os.path.join(FX, "hits_with_refs.a2m"), args[args.index("-o") + 1])
            return ""
        model = os.path.basename(args[-2])
        scores = self.CENSUS if args[-2] == us.CENSUS_HMM else self.FAMILY[model.split(".")[0]]
        with open(args[args.index("--tblout") + 1], "w", encoding="utf-8", newline="\n") as f:
            f.write("# fixture\n")
            for a, b in scores.items():
                f.write(f"{a} - {model} - 1e-10 {b} 0.0 1e-10 {b} 0.0 1.0 1 0 0 1 1 1 1 -\n")
        return ""

    def fake_model(self, acc, work):
        dest = os.path.join(work, f"{acc}.hmm")
        shutil.copy(os.path.join(FX, "model_header.hmm"), dest)
        return dest

    def run_scan(self):
        log = io.StringIO()
        with mock.patch.object(us, "USE_WSL", False), \
                mock.patch.object(us, "check_hmmer", return_value="HMMER 3.x (stand-in)"), \
                mock.patch.object(us, "run_hmmer", side_effect=self.fake_hmmer), \
                mock.patch.object(us, "family_model", side_effect=self.fake_model), \
                mock.patch.object(us, "reference_pair", return_value=(self.refs, "file")), \
                contextlib.redirect_stdout(log):
            us.scan(self.root, DOWNLOADS, self.work, self.out)
        return log.getvalue()

    def test_tables_and_record(self):
        log = self.run_scan()
        self.assertIn("A2 hits: frame 3 vs the scan's 3", log)
        self.assertEqual(read_bytes(os.path.join(self.out, "uniform_scan_hits.csv")), (
            b"accession,taxid,length,census_bits,site_319_321,metal_call,TIGR03075_bits,TIGR03074_bits,"
            b"family_band,ipr017512\r\n"
            b"FX0001,11,600,350.5,DYD,Lanthanide,612.3,100.0,family_TC,1\r\n"
            b"FX0002,12,300,28.1,DYS,Calcium,300.0,0.0,family_NC,0\r\n"
            b"FX0005,14,580,30.2,EYD,Unknown,100.0,900.0,glucoseDH_like,0\r\n"
            b"FX0007,13,620,45.0,DYT,Calcium,490.0,0.0,family_TC,1\r\n"))
        with open(os.path.join(self.out, "uniform_scan_taxa.csv"), encoding="utf-8", newline="") as f:
            taxa = {r["taxid"]: r for r in csv.DictReader(f)}
        self.assertEqual(sorted(taxa), ["11", "12", "13", "14", "16"])
        self.assertEqual((taxa["11"]["carrier_uniform_family_TC"], taxa["11"]["carrier_published"]), ("1", "1"))
        self.assertEqual((taxa["13"]["n_candidates"], taxa["13"]["n_ca"], taxa["13"]["carrier_uniform_any"]),
                         ("2", "1", "0"))
        record = dict(line.split("\t", 1) for line in
                      read_bytes(os.path.join(self.out, "uniform_scan_record.txt")).decode().splitlines())
        self.assertEqual(record["anchors"], "A1 A2 A3 A4 passed")
        self.assertEqual((record["threshold_bits"], record["active_site_column"]), ("28.1", "4"))
        self.assertEqual(record["hmmer_version"], "HMMER 3.x (stand-in)")   # what check_hmmer read

    def test_a_frame_class_unlike_the_scan_table_writes_nothing(self):
        with open(os.path.join(self.root, "habitat", "background_pqq_scan.csv"), "w", encoding="utf-8",
                  newline="\n") as f:
            f.write("taxid,n_candidates,n_hits,hit_classes\n11,1,1,Lanthanide\n12,1,1,Calcium\n14,1,1,Gap\n")
        with self.assertRaises(SystemExit):
            self.run_scan()
        self.assertFalse(os.path.exists(os.path.join(self.out, "uniform_scan_hits.csv")))

    def test_another_calibrated_column_stops_the_run(self):
        with open(os.path.join(self.root, "habitat", "background_scan", "threshold.txt"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write(f"threshold_bits\t28.1\nactive_site_column\t319\nhmm_sha256\t{us.sha256(us.CENSUS_HMM)}\n")
        with self.assertRaises(SystemExit) as cm:
            self.run_scan()
        self.assertIn("A3", str(cm.exception.code))


class Environment(TempDir):
    def test_wsl_paths(self):
        self.assertEqual(us.to_wsl("C:\\Data\\a b & c\\x.fa"), "/mnt/c/Data/a b & c/x.fa")
        self.assertEqual(us.to_wsl("d:/runs/y.tblout"), "/mnt/d/runs/y.tblout")
        self.assertEqual(us.to_wsl("/home/u/z.fa"), "/home/u/z.fa")

    def test_no_hmmer_refuses_before_any_work(self):
        with mock.patch.object(us.subprocess, "run", side_effect=OSError("not found")):
            with self.assertRaises(SystemExit) as cm:
                us.check_hmmer()
        self.assertIn("missing tool: hmmsearch", str(cm.exception.code))

    def test_the_hmmer_version_is_read_from_the_help_header(self):
        header = ("# hmmsearch :: search profile(s) against a sequence database\n"
                  "# HMMER 3.4 (Aug 2023); http://hmmer.org/\n"
                  "# Copyright (C) 2023 Howard Hughes Medical Institute.\n")
        self.assertEqual(us.hmmer_version(header), "HMMER 3.4 (Aug 2023)")
        self.assertEqual(us.hmmer_version("Usage: hmmsearch [options] <hmmfile> <seqdb>\n"), "not reported")
        ran = mock.Mock(returncode=0, stdout=header)
        with mock.patch.object(us, "USE_WSL", False), mock.patch.object(us.subprocess, "run", return_value=ran):
            self.assertEqual(us.check_hmmer(), "HMMER 3.4 (Aug 2023)")

    def test_scan_refuses_without_the_candidate_files(self):
        root = self.copy(os.path.join(FX, "root"), "root")
        with self.assertRaises(SystemExit) as cm:
            us.scan(root, DOWNLOADS, os.path.join(self.tmp, "work"), os.path.join(self.tmp, "out"))
        self.assertIn("<data root>/scan/pool_candidates.fasta", str(cm.exception.code))
        self.assertFalse(os.path.exists(os.path.join(self.tmp, "out")))

    def test_default_output_directory(self):
        # the scan reads scan/pool_candidates.* and writes scan/uniform_scan_*.csv under the data root
        root = self.copy(os.path.join(FX, "root"), "root2")
        with mock.patch.dict(os.environ, {"LNFINDER_DATA": root}), contextlib.redirect_stdout(io.StringIO()):
            us.main(["--from-downloads", DOWNLOADS])
        self.assertTrue(os.path.exists(os.path.join(root, "scan", "pool_candidates.tsv")))

    def test_data_root(self):
        with mock.patch.dict(os.environ, {"LNFINDER_DATA": self.tmp}):
            self.assertEqual(us.data_root(), os.path.abspath(self.tmp))
        with mock.patch.dict(os.environ, {"LNFINDER_DATA": ""}):
            self.assertEqual(us.data_root(), os.path.join(REPO, "dat"))


if __name__ == "__main__":
    unittest.main()
