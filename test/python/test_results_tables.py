"""
Offline self-test for scripts/results_tables.py: its estimators, the family-cluster bootstrap,
the decision, the figure table and one whole build.

THE FIXTURE IS ABSTRACT. A data root is assembled in a temporary directory from two parts:
dat/fixtures/glmm/ (the taxa, their carrier calls and lineage, and the model/ tables that
scripts/lineage_glmm.jl wrote from them in its pinned environment; see test/test_lineage_glmm.jl)
and dat/fixtures/python/results/root/ (the scan's hits, the pool's phyla and domains, the Aquatic
split, and the rows of fixed_effects.csv the decision reads). Phyla are phy-a to phy-e and arc-a;
nothing in it is a quantity measured on the data the script analyses. Its GLMM rows and its
fixed-effect rows are numbers chosen so that each branch of the decision is taken: Host-animal
holds, Terrestrial passes the GLMM test and fails the second, and every other setting fails the
first. The whole build runs with 200 bootstrap replicates instead of 20,000, which changes no code
path.

THE FAILURES THIS SUITE EXISTS TO PREVENT.
  1. An estimator that drifts from the definitions the table states (Woolf with its continuity
     correction, Mantel-Haenszel with the Robins-Breslow-Greenland variance).
  2. A bootstrap whose seeds, draw order or bookkeeping change, so that a published interval
     can no longer be regenerated.
  3. An excl1_status that ignores Monte Carlo error.
  4. A figure table whose values are not the results table's, whose marks do not follow from
     the crude status and the decision, or whose layout is not the panel's.
  5. A build that runs on an input another step did not write, or on a ladder that disagrees
     with lineage_glmm.jl's, or on split counts that disagree with the split itself.
  6. A check written as an assert, which python -O removes, so the run would go on.
  7. A setting tested in either direction whose alternative estimators count as agreeing with
     a GLMM term that lies on the other side of 1.

Run:  python -m unittest discover -s test/python
"""
import hashlib
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import results_tables as RT  # noqa: E402

FIX_GLMM = os.path.join(REPO, "dat", "fixtures", "glmm")
FIX_ROOT = os.path.join(REPO, "dat", "fixtures", "python", "results", "root")
NBOOT = 200


def assemble_root(dest):
    """The fixture data root: the GLMM fixture with this suite's overlay on top."""
    shutil.copytree(FIX_GLMM, dest, dirs_exist_ok=True)
    shutil.copytree(FIX_ROOT, dest, dirs_exist_ok=True)
    return dest


def quiet(fn, *a, **k):
    """Run fn with its progress lines discarded."""
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def frame_from_cells(a, b, c, d, by=None):
    """A frame with x and y holding the 2x2 cells a, b, c, d, in that order."""
    y = [1] * a + [0] * b + [1] * c + [0] * d
    x = [1] * (a + b) + [0] * (c + d)
    f = pd.DataFrame({"x": x, "y": y})
    if by is not None:
        f["s"] = by
    return f


class TestEstimators(unittest.TestCase):

    def test_woolf_adds_a_half_only_when_a_cell_is_zero(self):
        o, lo, hi = RT.woolf(10, 20, 30, 40)
        se = np.sqrt(1 / 10 + 1 / 20 + 1 / 30 + 1 / 40)
        self.assertAlmostEqual(o, 10 * 40 / (20 * 30))
        self.assertAlmostEqual(lo, o * np.exp(-RT.Z * se))
        self.assertAlmostEqual(hi, o * np.exp(RT.Z * se))
        o, lo, hi = RT.woolf(0, 5, 5, 5)
        self.assertAlmostEqual(o, 0.5 * 5.5 / (5.5 * 5.5))

    def test_mantel_haenszel_rbg_and_uninformative_strata(self):
        t = pd.DataFrame({"a": [2, 3, 1], "b": [1, 2, 0], "c": [1, 1, 0], "d": [2, 4, 0]}, index=["s1", "s2", "s3"])
        o, lo, hi, ns, nt = RT.mh_rbg(t)
        cells = [(2, 1, 1, 2), (3, 2, 1, 4)]
        n = [sum(c) for c in cells]
        R = np.array([a * d / m for (a, b, c, d), m in zip(cells, n)])
        S = np.array([b * c / m for (a, b, c, d), m in zip(cells, n)])
        P = np.array([(a + d) / m for (a, b, c, d), m in zip(cells, n)])
        Q = np.array([(b + c) / m for (a, b, c, d), m in zip(cells, n)])
        v = (P * R).sum() / (2 * R.sum() ** 2) + (P * S + Q * R).sum() / (2 * R.sum() * S.sum()) + \
            (Q * S).sum() / (2 * S.sum() ** 2)
        self.assertEqual((ns, nt), (2, 16))
        self.assertAlmostEqual(o, R.sum() / S.sum())
        self.assertAlmostEqual(lo, o * np.exp(-RT.Z * np.sqrt(v)))
        self.assertAlmostEqual(hi, o * np.exp(RT.Z * np.sqrt(v)))
        o, lo, hi, ns, nt = RT.mh_rbg(pd.DataFrame({"a": [2], "b": [0], "c": [0], "d": [2]}))
        self.assertTrue(np.isnan(o))
        self.assertEqual((ns, nt), (1, 4))

    def test_point_estimates_through_cells(self):
        f = frame_from_cells(4, 6, 3, 7)
        f["P"] = "phy"
        o, lo, hi, ns, nt = RT.point_and_rbg(f, "crude")
        self.assertEqual((ns, nt), (1, 20))
        self.assertAlmostEqual(o, 4 * 7 / (6 * 3))
        o2 = RT.point_and_rbg(f, "phylum")[0]          # one stratum: MH = the crude odds ratio
        self.assertAlmostEqual(o2, o)

    def test_excl1_status_reads_the_monte_carlo_interval_of_the_bound_nearer_1(self):
        self.assertEqual(RT.excl1_status((1.1, 1.2, 3.0, 3.5)), "excludes 1")
        self.assertEqual(RT.excl1_status((0.1, 0.2, 0.8, 0.95)), "excludes 1")
        self.assertEqual(RT.excl1_status((0.98, 1.03, 2.0, 2.5)), "at 1 within MC error")
        self.assertEqual(RT.excl1_status((0.2, 0.3, 0.97, 1.01)), "at 1 within MC error")
        self.assertEqual(RT.excl1_status((0.5, 0.6, 1.5, 1.6)), "includes 1")
        self.assertEqual(RT.excl1_status((np.nan, 0.6, 1.5, 1.6)), "n/a")

    def test_monte_carlo_ranks(self):
        self.assertEqual(RT.mc_ranks(20000, 0.025), (456, 544))
        self.assertEqual(RT.mc_ranks(20000, 0.975), (19456, 19544))
        self.assertEqual(RT.mc_ranks(10, 0.025), (1, 2))     # 0.25 -/+ 0.97, kept within 1..n
        self.assertEqual(RT.mc_ranks(10, 0.975), (8, 10))    # 9.75 -/+ 0.97, rounded outward

    def test_percentiles_keep_zero_and_inf_and_drop_only_undefined(self):
        reps = np.array([0.0] * 10 + list(np.linspace(0.5, 2.0, 180)) + [np.inf] * 8 + [np.nan] * 2)
        lo, hi, bk = RT.pct(reps)
        self.assertEqual((bk["kept"], bk["zero"], bk["inf"], bk["undefined"]), (198, 10, 8, 2))
        kept = np.where(np.isinf(reps[~np.isnan(reps)]), 1e300, reps[~np.isnan(reps)])
        self.assertAlmostEqual(lo, float(np.percentile(kept, 2.5)))
        self.assertTrue(np.isinf(hi))                         # the 97.5th percentile is an Inf replicate
        self.assertTrue(bk["mc"][0] <= lo <= bk["mc"][1])
        self.assertIn("8 gave OR = Inf", RT.bootnote(bk, 200))

    def test_call_seeds_are_the_published_ones(self):
        # The seed of a call is a pure function of its key: these two are in the published seed table.
        self.assertEqual(RT.call_seed("E1|Aquatic|exposed taxa"), 1404935459256044125)
        self.assertEqual(RT.call_seed("E1|Freshwater|exposed taxa", RT.SPLIT_SEED_PREFIX), 17377566117336742356)
        key = "B1|Host-animal|all taxa of the setting frame"
        want = int.from_bytes(hashlib.sha256(("20261204|" + key).encode()).digest()[:8], "big")
        self.assertEqual(RT.call_seed(key), want)


class TestFamilyBoot(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        d = pd.read_csv(os.path.join(FIX_GLMM, "model", "uniform_family_TC", "analysis_rows.csv"),
                        keep_default_na=False)
        cls.f = RT.frame(d, "Host-animal")

    def test_families_are_resampled_within_phylum(self):
        seeds = []
        fb = RT.FamilyBoot(self.f, "test|call", nboot=50, seeds=seeds)
        fam_phylum = self.f.groupby("F")["P"].first().reindex(fb.fam).to_numpy()
        self.assertEqual(fb.W.shape, (50, len(fb.fam)))
        for p in np.unique(fam_phylum):
            cols = fam_phylum == p
            self.assertTrue((fb.W[:, cols].sum(axis=1) == cols.sum()).all())
        self.assertEqual(len(seeds), 1)
        self.assertEqual(seeds[0]["seed"], RT.call_seed("test|call"))
        self.assertEqual(seeds[0]["n_families"], len(fb.fam))

    def test_a_key_fixes_the_replicates(self):
        a = RT.FamilyBoot(self.f, "test|call", nboot=30)
        b = RT.FamilyBoot(self.f, "test|call", nboot=30)
        c = RT.FamilyBoot(self.f, "test|other call", nboot=30)
        self.assertTrue((a.W == b.W).all())
        self.assertFalse((a.W == c.W).all())

    def test_unit_weights_give_the_point_estimates(self):
        fb = RT.FamilyBoot(self.f, "test|call", nboot=3)
        fb.W = np.ones_like(fb.W)
        for lev in RT.LEVELS:
            point = RT.point_and_rbg(self.f, lev)[0]
            self.assertTrue(np.allclose(fb.ors(lev), point, rtol=1e-12), lev)
        self.assertTrue(np.allclose(fb.share("y"), self.f.y.mean()))


class TestRule3Direction(unittest.TestCase):

    def test_a_setting_with_a_direction_keeps_it(self):
        self.assertEqual(RT.rule3_direction("-", [{"l": 1.2, "h": 3.0}]), "-")
        self.assertEqual(RT.rule3_direction("+", []), "+")

    def test_either_takes_the_side_of_the_terms_that_met_rule_2(self):
        self.assertEqual(RT.rule3_direction("either", [{"l": 1.2, "h": 3.0}]), "+")
        self.assertEqual(RT.rule3_direction("either", [{"l": 0.2, "h": 0.6}, {"l": 0.5, "h": 0.9}]), "-")
        self.assertIsNone(RT.rule3_direction("either", [{"l": 1.2, "h": 3.0}, {"l": 0.2, "h": 0.6}]))
        self.assertEqual(RT.rule3_direction("either", []), "either")

    def test_an_alternative_on_the_other_side_does_not_agree(self):
        d3 = RT.rule3_direction("either", [{"l": 0.2, "h": 0.6}])     # a depletion met rule 2
        self.assertFalse(RT.excl(1.3, 2.0, d3))                         # an enrichment is no support
        self.assertTrue(RT.excl(0.3, 0.8, d3))
        self.assertFalse(RT.excl_mc((1.1, 1.2, 3.0, 3.1), d3))
        self.assertTrue(RT.excl_mc((0.1, 0.2, 0.6, 0.7), d3))


class TestFrames(unittest.TestCase):

    def test_setting_frames(self):
        d = pd.DataFrame({"ht": ["Host-plant", "Terrestrial", "Host-plant|Terrestrial", "Aquatic|Host-animal"],
                          "chem": ["Hypersaline", "", "Hypersaline+Thermal", "Thermal"], "carrier": [1, 0, 1, 0]})
        f = RT.frame(d, "Host-plant")
        self.assertEqual(f.ht.tolist(), ["Host-plant", "Terrestrial", "Aquatic|Host-animal"])
        self.assertEqual(f.x.tolist(), [1, 0, 0])
        f = RT.frame(d, "Thermal")
        self.assertEqual(len(f), 4)
        self.assertEqual(f.x.tolist(), [0, 0, 1, 1])

    def test_split_frame_keeps_the_other_aquatic_taxa_as_reference(self):
        d = pd.DataFrame({"ht": ["Aquatic", "Aquatic", "Aquatic", "Terrestrial", "Aquatic|Terrestrial"],
                          "subtype": ["Marine", "Freshwater", "Aquatic-unresolved", "", ""],
                          "carrier": [1, 1, 0, 0, 1]})
        f = RT.frame_split(d, "Marine")
        self.assertEqual(len(f), 4)                         # the Aquatic tie is dropped
        self.assertEqual(f.x.tolist(), [1, 0, 0, 0])


def figure_rows_table(decision_host_animal=1, crude_status="excludes 1"):
    """A Table holding just the rows the figure table reads, with made-up values."""
    T = RT.Table(nboot=10)
    for k, (_, _, s) in enumerate(RT.FIGURE_ROWS):
        for code in ("TC", "CA"):
            T.add(f"E1.{code}.{s}.n", "taxa", 100 + k)
            T.add(f"E1.{code}.{s}.k", "carriers", 10 + k)
            T.add(f"E1.{code}.{s}.share.fboot", "share", 100 * (10 + k) / (100 + k), 5.0, 20.0 + k,
                  method=T.fboot, mc=(4.9, 5.1, 19.9, 20.1 + k), kind="share")
        if s != "all usable taxa":
            status_mc = {"excludes 1": (1.1, 1.2, 3.0, 3.1), "includes 1": (0.5, 0.6, 2.0, 2.1)}
            mc = status_mc["excludes 1" if s in ("Host-plant", "Marine") else "includes 1"]
            if s == "Host-animal":
                mc = (0.1, 0.11, 0.5, 0.6) if crude_status == "excludes 1" else (0.1, 0.11, 0.98, 1.02)
            T.add(f"B1.TC.{s}.crude.fboot", "crude", 1.5, mc[0] + 0.05, mc[3] - 0.05, method=T.fboot, mc=mc, kind="or")
        if s in RT.SETTINGS:
            T.add(f"F1.{s}.decision", "decision", decision_host_animal if s == "Host-animal" else 0)
    return T


class TestFigureTable(unittest.TestCase):

    def test_layout_values_marks_and_ids(self):
        T = figure_rows_table()
        rows = RT.figure_table(T)
        self.assertEqual([(r["section"], r["row_label"], r["setting_key"]) for r in rows], RT.FIGURE_ROWS)
        self.assertEqual([r["order"] for r in rows], list(range(1, 13)))
        by = {r["setting_key"]: r for r in rows}
        self.assertEqual(by["Host-animal"]["mark"], "**")
        self.assertEqual(by["Host-plant"]["mark"], "*")      # excludes 1, does not hold
        self.assertEqual(by["Marine"]["mark"], "*")          # a split row: at most "*"
        self.assertEqual(by["Terrestrial"]["mark"], "")
        self.assertIsNone(by["Freshwater"]["decision"])      # the split has no decision of its own
        self.assertEqual(by["Terrestrial"]["decision"], 0)
        allrow = by["all usable taxa"]
        self.assertTrue(allrow["crude_or"] is None and allrow["decision"] is None and allrow["mark"] == "")
        ids = T.by_id()
        for r in rows:
            for i in r["source_ids"].split(";"):
                self.assertIn(i, ids)
            s = r["setting_key"]
            self.assertEqual(r["ln_share"], ids[f"E1.TC.{s}.share.fboot"]["value"])
            self.assertEqual(r["ca_hi"], ids[f"E1.CA.{s}.share.fboot"]["hi"])
        self.assertEqual(by["Host-animal"]["source_ids"].split(";")[-1], "F1.Host-animal.decision")

    def test_a_decision_without_an_excluding_crude_interval_is_refused(self):
        # "**" claims the "*" criterion too, and scripts/share_figure.jl refuses a table where it is
        # not met, so this step refuses to write one.
        with self.assertRaises(SystemExit) as cm:
            RT.figure_table(figure_rows_table(crude_status="at 1"))
        self.assertIn("Animal-associated", str(cm.exception))
        self.assertIn("at 1 within MC error", str(cm.exception))

    def test_full_precision_cells(self):
        self.assertEqual(RT.ffull(18.424962852897472), "18.424962852897472")
        self.assertEqual(RT.ffull(673), "673")
        self.assertEqual(RT.ffull(np.int64(1)), "1")
        self.assertEqual(RT.ffull(None), "")
        self.assertEqual(RT.fnum(18.424962852897472), "18.425")
        self.assertEqual(RT.fnum(2.0), "2")


class TestDataRoot(unittest.TestCase):

    def test_data_root(self):
        self.assertEqual(RT.data_root({"LNFINDER_DATA": "  "}), os.path.join(RT._REPO, "dat"))
        self.assertTrue(os.path.isabs(RT.data_root({"LNFINDER_DATA": "relative/root"})))


class TestBuild(unittest.TestCase):
    """One build of the fixture root, shared by the checks below."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="results_tables_")
        cls.root = assemble_root(os.path.join(cls.tmp, "root"))
        cls.fig_path = os.path.join(cls.tmp, "share_by_setting.csv")
        cls.T, cls.fig = quiet(RT.build, cls.root, nboot=NBOOT)
        quiet(RT.write_outputs, cls.root, cls.T, cls.fig, cls.fig_path)
        cls.table = pd.read_csv(os.path.join(cls.root, "results", "results_table.csv"), dtype=str,
                                keep_default_na=False)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_the_table_layout(self):
        self.assertEqual(list(self.table.columns), RT.COLUMNS)
        self.assertTrue(self.table.id.is_unique)
        groups = set(self.table.id.str.split(".").str[0])
        self.assertEqual(groups, {"A1", "A2", "B1", "C1", "E1", "F1", "F2", "F3", "S1"})
        fb = self.table.interval_method == RT.fboot_method(NBOOT)
        self.assertTrue((self.table.loc[fb, RT.MC_COLS] != "").all().all())
        self.assertTrue((self.table.loc[~fb, RT.MC_COLS] == "").all().all())
        self.assertTrue(self.table.excl1_status.isin(RT.EXCL1_LEVELS).all())

    def test_the_decision(self):
        dec = self.table[self.table.id.str.startswith("F1.")].set_index("setting").value
        self.assertEqual(dec["Host-animal"], "1")
        self.assertTrue((dec.drop("Host-animal") == "0").all())
        t = self.table.set_index("id")
        self.assertIn("rule 3 removes it", t.loc["F1.Terrestrial.decision", "definition"])
        self.assertEqual(t.loc["F2.Terrestrial.bf.rule2", "value"], "1")
        self.assertEqual(len([i for i in t.index if i.startswith("F3.")]), 6)

    def test_the_figure_table_copies_the_results_table(self):
        fig = pd.read_csv(self.fig_path, dtype=str, keep_default_na=False)
        self.assertEqual(list(fig.columns), RT.FIGURE_COLUMNS)
        self.assertEqual(list(zip(fig.section, fig.row_label, fig.setting_key)), RT.FIGURE_ROWS)
        t = self.table.set_index("id")
        for r in fig.itertuples():
            s = r.setting_key
            for col, (i, c) in {"n": (f"E1.TC.{s}.n", "value"), "ln_k": (f"E1.TC.{s}.k", "value"),
                                "ln_share": (f"E1.TC.{s}.share.fboot", "value"),
                                "ln_lo": (f"E1.TC.{s}.share.fboot", "lo"), "ca_hi": (f"E1.CA.{s}.share.fboot", "hi")
                                }.items():
                self.assertEqual(RT.fnum(float(getattr(r, col))), t.loc[i, c], (s, col))
            self.assertAlmostEqual(float(r.ln_share), 100 * int(r.ln_k) / int(r.n))
            if r.section != "ALL":
                self.assertEqual(r.crude_status, t.loc[f"B1.TC.{s}.crude.fboot", "excl1_status"])
        marks = dict(zip(fig.setting_key, fig.mark))
        self.assertEqual(marks["Host-animal"], "**")
        self.assertEqual(marks["all usable taxa"], "")

    def test_the_split_rows(self):
        t = self.table.set_index("id")
        sr = pd.read_csv(os.path.join(FIX_ROOT, "split", "split_rows.csv"), dtype=str, keep_default_na=False)
        for i, v in zip(sr.id, sr.value):                   # every row of the split, copied
            self.assertEqual(t.loc[i, "value"], v)
        for code in ("TC", "CA"):
            n = sum(int(t.loc[f"E1.{code}.{g}.n", "value"]) for g in RT.GROUPS)
            self.assertEqual(n, int(t.loc[f"E1.{code}.Aquatic.n", "value"]))
        self.assertNotIn("B1.TC.Aquatic-unresolved.phylum.fboot", t.index)   # crude only for the unresolved

    def test_seeds_and_digests(self):
        seeds = pd.read_csv(os.path.join(self.root, "results", "bootstrap_seeds.csv"), dtype=str)
        self.assertTrue(seeds.key.is_unique and seeds.seed.is_unique)
        split = seeds.key.str.contains("Freshwater|Marine|Aquatic-unresolved")
        self.assertTrue(seeds.loc[split, "seed_sha256_input"].str.startswith(RT.SPLIT_SEED_PREFIX).all())
        self.assertTrue(seeds.loc[~split, "seed_sha256_input"].str.startswith(RT.SEED_PREFIX).all())
        with open(os.path.join(self.root, "results", "inputs_sha256.txt"), encoding="utf-8") as fh:
            lines = fh.read().splitlines()
        self.assertEqual(sorted(l.split("  ", 1)[1] for l in lines), sorted(RT.INPUT_FILES))
        self.assertFalse(any(":" in l.split("  ", 1)[1] or l.split("  ", 1)[1].startswith("/") for l in lines))


class TestRefusals(unittest.TestCase):
    """A build that cannot trust an input stops before it writes anything."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="results_tables_")
        self.root = assemble_root(os.path.join(self.tmp, "root"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_a_missing_input_is_named(self):
        os.remove(os.path.join(self.root, "model", "fixed_effects.csv"))
        with self.assertRaises(SystemExit) as cm:
            quiet(RT.build, self.root, nboot=NBOOT)
        self.assertIn("model/fixed_effects.csv", str(cm.exception))

    def test_a_ladder_that_disagrees_with_lineage_glmm(self):
        p = os.path.join(self.root, "model", "uniform_family_TC", "ladder.csv")
        lad = pd.read_csv(p)
        lad.loc[(lad.setting == "Cold") & (lad.level == "order"), "or"] *= 1.001
        lad.to_csv(p, index=False)
        with self.assertRaises(SystemExit) as cm:
            quiet(RT.build, self.root, nboot=NBOOT)
        self.assertIn("Cold order", str(cm.exception))

    def test_split_rows_that_disagree_with_the_split(self):
        p = os.path.join(self.root, "split", "split_rows.csv")
        sr = pd.read_csv(p, dtype=str, keep_default_na=False)
        sr.loc[sr.id == "S1.Marine.taxa", "value"] = "999"
        sr.to_csv(p, index=False)
        with self.assertRaises(SystemExit) as cm:
            quiet(RT.build, self.root, nboot=NBOOT)
        self.assertIn("S1.Marine.taxa", str(cm.exception))

    def test_primary_carriers_must_be_the_trusted_band_hits(self):
        p = os.path.join(self.root, "scan", "uniform_scan_hits.csv")
        hits = pd.read_csv(p, dtype=str, keep_default_na=False)
        first_tc = hits.index[(hits.metal_call == "Lanthanide") & (hits.family_band == "family_TC")][0]
        hits = hits.drop(index=first_tc)
        hits.to_csv(p, index=False)
        with self.assertRaises(SystemExit) as cm:
            quiet(RT.build, self.root, nboot=NBOOT)
        self.assertIn("trusted cutoff", str(cm.exception))

    def test_no_check_is_an_assert(self):
        # python -O removes assert statements, and a refusal that a flag can switch off is not one.
        import ast
        with open(os.path.join(REPO, "scripts", "results_tables.py"), encoding="utf-8") as fh:
            tree = ast.parse(fh.read())
        self.assertEqual([n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)], [])


if __name__ == "__main__":
    unittest.main()
