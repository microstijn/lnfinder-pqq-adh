"""
Offline self-test for scripts/fixed_effects.py: the fixed-effect logit with family-clustered
standard errors, the frames it is fitted on, and the table it writes.

THE FIXTURE IS ABSTRACT. The analysis rows are the primary rule's in dat/fixtures/glmm/ (see
test/test_lineage_glmm.jl); dat/fixtures/python/results/fixed_effects_expected.csv is what this
script wrote from them. The logit is also checked where it has a closed form: one binary
covariate and an intercept is a saturated model, whose coefficient is the log odds ratio of the
2x2 table and whose model-based variance is Woolf's.

THE FAILURES THIS SUITE EXISTS TO PREVENT.
  1. A coefficient or a standard error that is not the logit's, or a cluster-robust variance
     without its small-sample factor.
  2. A perfectly predicted fixed-effect group left in the fit, where it has no finite estimate.
  3. Components that do not add up to the exposure, or a joint model whose settings' terms
     are mixed up.
  4. A table whose layout or numbers change without anybody deciding they should.

Run:  python -m unittest discover -s test/python
"""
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
import fixed_effects as FE  # noqa: E402

ROWS = os.path.join(REPO, "dat", "fixtures", "glmm", "model", "uniform_family_TC", "analysis_rows.csv")
EXPECTED = os.path.join(REPO, "dat", "fixtures", "python", "results", "fixed_effects_expected.csv")


def two_by_two(a, b, c, d):
    """y and x holding the cells a, b, c, d, in that order."""
    y = np.array([1] * a + [0] * b + [1] * c + [0] * d, dtype=float)
    x = np.array([1] * (a + b) + [0] * (c + d), dtype=float)
    return y, x


class TestLogit(unittest.TestCase):

    def test_saturated_model_is_the_odds_ratio_of_the_table(self):
        a, b, c, d = 12, 18, 25, 45
        y, x = two_by_two(a, b, c, d)
        n = len(y)
        beta, se, se_model, groups, n_used, clusters = FE.logit_fe(
            y, pd.DataFrame({"x": x}), np.zeros(n), np.arange(n))
        self.assertAlmostEqual(beta[0], np.log(a * d / (b * c)), places=9)
        self.assertAlmostEqual(se_model[0], np.sqrt(1 / a + 1 / b + 1 / c + 1 / d), places=9)
        # every taxon its own cluster: the sandwich is the model variance times G / (G - 1)
        self.assertAlmostEqual(se[0], se_model[0] * np.sqrt(n / (n - 1)), places=9)
        self.assertEqual((groups, n_used, clusters), (1, n, n))

    def test_a_perfectly_predicted_group_is_dropped(self):
        y, x = two_by_two(12, 18, 25, 45)
        y = np.concatenate([y, np.zeros(7)])
        x = np.concatenate([x, np.ones(7)])
        g = np.array(["g1"] * 100 + ["g2"] * 7)              # g2 holds no carrier
        beta, se, _, groups, n_used, _ = FE.logit_fe(y, pd.DataFrame({"x": x}), g, np.arange(len(y)))
        self.assertEqual((groups, n_used), (1, 100))
        self.assertAlmostEqual(beta[0], np.log(12 * 45 / (18 * 25)), places=9)

    def test_clusters_pool_their_scores(self):
        y, x = two_by_two(12, 18, 25, 45)
        cl = np.repeat(np.arange(20), 5)                     # 20 clusters of 5
        _, se, se_model, _, _, clusters = FE.logit_fe(y, pd.DataFrame({"x": x}), np.zeros(100), cl)
        self.assertEqual(clusters, 20)
        self.assertNotAlmostEqual(se[0], se_model[0] * np.sqrt(100 / 99), places=6)


class TestFrames(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.d = FE.load(ROWS)

    def test_components_add_up_to_the_exposure(self):
        for s in ("Host-animal", "Thermal"):
            f = FE.frame(self.d, s)
            self.assertTrue(np.allclose(f.w + f.bg + f.bf, f.x))
            self.assertTrue(np.allclose(f.bf, f.groupby("F").x.transform("mean")))
            self.assertTrue(np.allclose(f.xo, f.groupby("O").x.transform("mean")))
            self.assertTrue(np.allclose(f.xp, f.groupby("P").x.transform("mean")))

    def test_ties_that_name_the_setting_are_dropped(self):
        f = FE.frame(self.d, "Host-plant")
        self.assertFalse(f.ht.map(lambda h: "|" in h and "Host-plant" in h.split("|")).any())
        self.assertEqual(len(f) + int(self.d.ht.map(lambda h: "|" in h and "Host-plant" in h.split("|")).sum()),
                         len(self.d))

    def test_informative_orders_hold_both_outcomes(self):
        f = FE.informative_orders(FE.frame(self.d, "Host-animal"))
        per = f.groupby("O").y.agg(["min", "max"])
        self.assertTrue(((per["min"] == 0) & (per["max"] == 1)).all())


class TestTable(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.out = FE.compute(FE.load(ROWS))

    def test_layout(self):
        self.assertEqual(list(self.out.columns), FE.COLUMNS)
        single = self.out[self.out.analysis == "setting frame"]
        self.assertEqual(sorted(single.settings.unique()), sorted(FE.SETTINGS))
        for s in FE.SETTINGS:
            fe = single[single.settings == s].groupby(["taxa", "fixed_effects", "terms"]).size()
            self.assertEqual(len(fe), 5)
        joint = self.out[(self.out.analysis == "no habitat ties") & (self.out.settings == "Terrestrial+Host-animal")]
        self.assertEqual(sorted(joint.term.unique()),
                         sorted(f"{c}:{s}" for s in ("Terrestrial", "Host-animal") for c in ("w", "bg", "bf")))
        self.assertTrue(np.allclose(self.out["or"], np.exp(self.out.beta)))
        self.assertTrue(np.allclose(self.out.lo, np.exp(self.out.beta - FE.Z_FE * self.out.se)))

    def test_the_rows_the_decision_reads(self):
        o = self.out
        for s in ("Host-animal", "Terrestrial", "Host-plant"):
            sel = o[(o.analysis == "setting frame") & (o.settings == s) & (o.taxa == "informative orders") &
                    (o.fixed_effects == "order") & (o.terms == "w+bg+bf") & (o.term == "bf")]
            self.assertEqual(len(sel), 1)
        for pair, s in (("Terrestrial+Host-animal", "Host-animal"), ("Terrestrial+Host-animal", "Terrestrial"),
                        ("Host-plant+Host-animal", "Host-plant")):
            sel = o[(o.analysis == "no habitat ties") & (o.settings == pair) & (o.taxa == "all") &
                    (o.fixed_effects == "phylum") & (o.term == f"bf:{s}")]
            self.assertEqual(len(sel), 1)

    def test_the_numbers_have_not_moved(self):
        want = pd.read_csv(EXPECTED, keep_default_na=False)
        got = self.out.reset_index(drop=True)
        self.assertEqual(list(want.columns), list(got.columns))
        text = ["analysis", "settings", "taxa", "fixed_effects", "terms", "term"]
        self.assertTrue((want[text].astype(str).values == got[text].astype(str).values).all())
        self.assertTrue((want[["n", "fe_groups", "family_clusters"]].values ==
                         got[["n", "fe_groups", "family_clusters"]].values).all())
        num = ["beta", "se", "se_model", "or", "lo", "hi"]
        self.assertTrue(np.allclose(want[num].values.astype(float), got[num].values.astype(float),
                                    rtol=1e-7, atol=1e-12))


class TestMain(unittest.TestCase):

    def test_writes_under_the_data_root_and_refuses_without_its_input(self):
        tmp = tempfile.mkdtemp(prefix="fixed_effects_")
        old = os.environ.get("LNFINDER_DATA")
        try:
            os.environ["LNFINDER_DATA"] = tmp
            with self.assertRaises(SystemExit) as cm:
                FE.main([])
            self.assertIn("analysis_rows.csv", str(cm.exception))
            os.makedirs(os.path.join(tmp, "model", "uniform_family_TC"))
            shutil.copy(ROWS, os.path.join(tmp, "model", "uniform_family_TC", "analysis_rows.csv"))
            import contextlib
            import io
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(FE.main([]), 0)
            out = pd.read_csv(os.path.join(tmp, "model", "fixed_effects.csv"))
            self.assertEqual(list(out.columns), FE.COLUMNS)
            self.assertFalse(os.path.exists(os.path.join(tmp, "model", "fixed_effects.csv.part")))
        finally:
            if old is None:
                os.environ.pop("LNFINDER_DATA", None)
            else:
                os.environ["LNFINDER_DATA"] = old
            shutil.rmtree(tmp, ignore_errors=True)

    def test_an_argument_never_runs_the_fit(self):
        # --help, or an option the step does not take, prints the docstring and writes nothing:
        # the fit would otherwise overwrite the table under the data root.
        tmp = tempfile.mkdtemp(prefix="fixed_effects_")
        old = os.environ.get("LNFINDER_DATA")
        try:
            os.environ["LNFINDER_DATA"] = tmp
            os.makedirs(os.path.join(tmp, "model", "uniform_family_TC"))
            shutil.copy(ROWS, os.path.join(tmp, "model", "uniform_family_TC", "analysis_rows.csv"))
            import contextlib
            import io
            for args, status in ((["--help"], 0), (["-h"], 0), (["--out", "x"], 2)):
                log = io.StringIO()
                with contextlib.redirect_stdout(log):
                    self.assertEqual(FE.main(args), status, args)
                self.assertIn("fixed_effects.py", log.getvalue())
            self.assertFalse(os.path.exists(os.path.join(tmp, "model", "fixed_effects.csv")))
        finally:
            if old is None:
                os.environ.pop("LNFINDER_DATA", None)
            else:
                os.environ["LNFINDER_DATA"] = old
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
