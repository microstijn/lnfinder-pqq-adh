"""
results_tables.py -- every number of the environment analysis in one table, and the table
the one-panel environment figure is drawn from.

THE RESULTS TABLE. <data root>/results/results_table.csv holds one number per row, keyed by
a stable id, with its interval and the interval's method, the carrier rule and setting it
belongs to, the input files it comes from and a definition. The row groups:

  A1  carriers among the sampled reference proteomes (the pool) and among the usable taxa,
      under every carrier rule and the calcium-type comparator; the scan's hits by metal
      type and family band
  A2  the same for the four largest phyla
  B1  per setting, the crude odds ratio and the Mantel-Haenszel ladder within phylum,
      class, order, family and genus, each with an interval that assumes independent taxa
      and with a family-cluster bootstrap interval
  C1  the decomposed GLMM's terms per standard deviation and per 10 percentage points, with
      p and Benjamini-Hochberg q, read from scripts/lineage_glmm.jl's glmm.csv
  E1  the share of taxa that carry, per setting, with Wilson and bootstrap intervals
  F1  per setting, whether it holds after adjusting for taxonomy; F2 the GLMM test per
      term; F3 the fixed-effect estimators the second test reads
  and, for the Aquatic setting split into Freshwater, Marine and Aquatic-unresolved, the E1
  and B1 rows of each group. The S1 rows that count the split itself are scripts/
  aquatic_split.py's split_rows.csv, copied in after the counts this script can recompute
  from taxon_split.csv have been checked against them. In an id, TC is the lanthanide-type
  outcome of the primary rule and CA the calcium-type comparator. Gaps in the numbering are
  groups this script does not compute.

CARRIER RULES. A carrier is a pool taxon with a hit of the census profile (28.1 bits or
more) that reads Asp-x-Asp at the calibrated model column 319 and scores at least 480.05
bits on NCBIfam TIGR03075, the methanol/ethanol family's trusted cutoff: uniform_family_TC,
the primary rule. Three other rules are reported beside it, never instead of it (RULE_DEF).
The calcium-type comparator is the primary rule with Asp-x-[ATS] at the same column.

A SETTING is one of five habitat types or one of five chemistry flags, as in
scripts/lineage_glmm.jl: a habitat setting drops the habitat ties that name it; a
chemistry flag is non-exclusive.

THE BOOTSTRAP. Families are resampled with replacement within phylum, B = 20,000 times per
call, and an interval is the 2.5th and 97.5th percentile of the replicates. Every call
starts a fresh numpy default_rng, seeded with the first 8 bytes (unsigned, big-endian) of
SHA-256 over a prefix and the call's key, so a call's replicates do not depend on which
other calls ran. The prefix is "20261204|" for every row except the Aquatic split's,
whose calls were added later under "20261207|". Each bound carries the Monte Carlo 95%
interval of its order statistic: the replicates at ranks B*q -/+ 1.96*sqrt(B*q*(1-q)).
excl1_status of a bootstrap odds ratio is "excludes 1" only when the Monte Carlo interval
of the bound nearer 1 lies wholly beyond 1, "at 1 within MC error" when the Monte Carlo
interval of a bound contains 1, and "includes 1" otherwise; every other row is "n/a".

THE DECISION. A setting holds after adjusting for taxonomy when, under the primary rule:
  rule 1  every test looks in one direction: + for Host-plant and Terrestrial, - for
          Host-animal and Thermal, the directions an earlier, superseded version of this
          analysis reported, tested here as hypotheses; either direction for the other
          settings;
  rule 2  a GLMM term's 95% interval excludes 1 in that direction and its
          Benjamini-Hochberg q within the term over the ten settings is below 0.05;
  rule 3  every alternative estimator of the contrast excludes 1 as well, on the side of 1
          the terms that met rule 2 lie on: Mantel-Haenszel within phylum and within order
          with the family bootstrap, beyond Monte Carlo error, and, where fixed_effects.py
          fits them, the order fixed-effects and joint habitat logits;
  rule 4  a post hoc analysis (the calcium-type comparator, the Aquatic split, another
          carrier rule) can qualify or remove a result but never create one.
Only Host-animal holds. The run stops if any other setting does: the rule was fixed before
the bootstrap was re-run at B = 20,000, and that re-run could remove a result, not add one.
The reason written for a setting that holds is worded for a depletion carried by bf alone,
in the same direction under the other rules; the run stops rather than write it where that
is not so.

THE FIGURE TABLE. dat/figure/share_by_setting.csv in the clone has one row per drawn row, in
drawing order: the share of taxa that carry under each outcome with its bootstrap
interval, the crude bootstrap odds ratio of the lanthanide-type outcome with its
excl1_status, the decision, and the row's mark: "**" when the decision holds, "*" when the
crude odds ratio excludes 1, empty otherwise. A decision that holds where the crude interval
does not exclude 1 stops the run, as it stops scripts/share_figure.jl. The values are the
results table's estimates at full float precision (the results table rounds them to six
significant digits); source_ids names the rows they come from. It is tracked, so that
scripts/share_figure.jl draws from a bare clone, and it is written there whatever the data
root is: a run that reproduces the analysis leaves it unchanged. --figure-table writes it
somewhere else instead.

Every check stops the run before anything is written, with a message; none is an assert,
which python -O would remove.

INPUTS, under the data root ($LNFINDER_DATA, else dat/ in the clone):
  model/<rule>/analysis_rows.csv      scripts/lineage_glmm.jl cheap, for the four rules
  model/uniform_family_TC/ladder.csv  scripts/lineage_glmm.jl cheap; the ladder computed
                                      here must reproduce it
  model/<rule>/glmm.csv               scripts/lineage_glmm.jl merge
  model/fixed_effects.csv             scripts/fixed_effects.py
  scan/uniform_scan_taxa.csv          scripts/uniform_scan.py
  scan/uniform_scan_hits.csv          scripts/uniform_scan.py
  split/taxon_split.csv               scripts/aquatic_split.py
  split/split_rows.csv                scripts/aquatic_split.py
  habitat/prokaryote_taxa.csv         the deposit
OUTPUTS: results/results_table.csv, results/bootstrap_seeds.csv and results/inputs_sha256.txt
(the input digests, by path under the data root) under the data root, and the figure table.

Run:  python scripts/results_tables.py [--figure-table <path>]
"""
import datetime
import hashlib
import os
import platform
import sys

import numpy as np
import pandas as pd
import scipy
from scipy import stats

NBOOT = 20000
SEED_PREFIX = "20261204|"
SPLIT_SEED_PREFIX = "20261207|"
Z_MC = 1.96
Z = float(stats.norm.ppf(0.975))
EXCL1_LEVELS = ["excludes 1", "at 1 within MC error", "includes 1", "n/a"]
MC_COLS = ["lo_mc_lo", "lo_mc_hi", "hi_mc_lo", "hi_mc_hi"]
COLUMNS = (["id", "quantity", "value", "lo", "hi", "unit_or_scale", "interval_method", "rule", "setting",
            "source_file", "definition"] + MC_COLS + ["excl1_status"])

HAB = ["Host-plant", "Terrestrial", "Aquatic", "Anthropogenic", "Host-animal"]
CHEM = ["Hypersaline", "Anoxic", "Thermal", "Cold", "Alkaline"]
SETTINGS = HAB + CHEM
RULES = ["uniform_family_TC", "uniform_family_NC", "uniform_any", "published"]
PRIMARY = "uniform_family_TC"
ROLE = {"uniform_family_TC": "PRIMARY", "uniform_family_NC": "sensitivity", "uniform_any": "sensitivity",
        "published": "reference"}
RULE_DEF = {
    "uniform_family_TC": "uniform scan; >=1 hit with D-x-D at model column 319 that also scores >= 480.05 bits "
                         "(TIGR03075 full-sequence trusted cutoff)",
    "uniform_family_NC": "uniform scan; >=1 D-x-D hit with TIGR03075 >= 249.8 bits (noise cutoff) and TIGR03075 "
                         "above TIGR03074",
    "uniform_any": "uniform scan; >=1 D-x-D hit, no family test (the published motif rule applied to every pool taxon)",
    "published": "the deposit's own calls (census centroids for census taxa, scan for the rest)",
}
CA_RULE = "comparator_calcium_family_TC"
CA_DEF = ("comparator outcome: the taxon carries >=1 uniform-scan hit with metal_call Calcium (D-x-[ATS]) AND "
          "family_band family_TC (TIGR03075 >= 480.05)")
LEVELS = ["crude", "phylum", "class", "order", "family", "genus"]
LEVCOL = {"phylum": "P", "class": "C", "order": "O", "family": "F", "genus": "G"}
DIRECTION = {"Host-plant": "+", "Terrestrial": "+", "Host-animal": "-", "Thermal": "-"}
TERM_LABEL = {"w": "within genus (w = x - genus mean)",
              "bg": "between genera within a family (bg = genus mean - family mean)",
              "bf": "between lineages, family level and above (bf = family mean)"}
GLMM_METHOD = "fast Laplace, Wald, approximate (MixedModels.jl fast = true; 95% Wald interval)"
RBG = "Robins-Breslow-Greenland 95%, assuming independent taxa"
WOOLF = "Woolf 95% (= RBG with one stratum = Wald of the one-covariate logistic model), assuming independent taxa"
WILSON = "Wilson score 95%, assuming independent taxa"
FE_METHOD = "Wald 95% (1.96 SE) with family-clustered SEs"

# The Aquatic split
SPLIT = ["Freshwater", "Marine"]
UNRES = "Aquatic-unresolved"
GROUPS = SPLIT + [UNRES]
SPLIT_NOTE = "Post hoc and descriptive: the split can qualify a statement, never make a setting hold."
UNRES_NOTE = "Computed for the figure legend; descriptive."

# Sources, by path under the data root
SCRIPT = "scripts/results_tables.py"
S_TAXA = "scan/uniform_scan_taxa.csv"
S_HITS = "scan/uniform_scan_hits.csv"
S_POOL = "habitat/prokaryote_taxa.csv"
S_SPLIT = "split/taxon_split.csv"
S_SPLIT_ROWS = "split/split_rows.csv"
S_FE = "model/fixed_effects.csv"
S_LADDER = f"model/{PRIMARY}/ladder.csv"


def rows_src(rule):
    return f"model/{rule}/analysis_rows.csv"


def glmm_src(rule):
    return f"model/{rule}/glmm.csv"


S_ROWS = rows_src(PRIMARY)

# The figure's rows, in drawing order: (section, row label, setting key).
FIGURE_ROWS = [("HABITAT", "Plant-associated", "Host-plant"),
               ("HABITAT", "Terrestrial", "Terrestrial"),
               ("HABITAT", "Freshwater", "Freshwater"),
               ("HABITAT", "Marine", "Marine"),
               ("HABITAT", "Anthropogenic", "Anthropogenic"),
               ("HABITAT", "Animal-associated", "Host-animal"),
               ("CHEMISTRY", "Saline", "Hypersaline"),
               ("CHEMISTRY", "Anoxic", "Anoxic"),
               ("CHEMISTRY", "Thermal", "Thermal"),
               ("CHEMISTRY", "Cold", "Cold"),
               ("CHEMISTRY", "Alkaline", "Alkaline"),
               ("ALL", "All usable taxa", "all usable taxa")]
FIGURE_COLUMNS = ["order", "section", "row_label", "setting_key", "n", "ln_k", "ln_share", "ln_lo", "ln_hi",
                  "ca_k", "ca_share", "ca_lo", "ca_hi", "crude_or", "crude_lo", "crude_hi", "crude_status",
                  "decision", "mark", "source_ids"]

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
FIGURE_TABLE = os.path.join(_REPO, "dat", "figure", "share_by_setting.csv")
np.seterr(divide="ignore", invalid="ignore")


def data_root(env=None):
    """$LNFINDER_DATA when it is set to something, else dat/ in the clone; always absolute."""
    v = (os.environ if env is None else env).get("LNFINDER_DATA", "").strip()
    return os.path.abspath(v) if v else os.path.join(_REPO, "dat")


def check(ok, message):
    """Stop the run when a check fails. Every check runs before anything is written, and none is
    an assert, because python -O removes asserts and the run would then go on."""
    if not ok:
        raise SystemExit("check failed: " + message + "\nnothing was written.")


def fboot_method(nboot):
    return (f"family-cluster bootstrap 95%: families resampled with replacement within phylum, B = {nboot}, "
            "percentile; independent seed per call (bootstrap_seeds.csv); Monte Carlo 95% interval of each bound "
            "in lo_mc_lo-lo_mc_hi and hi_mc_lo-hi_mc_hi")


# =============================================================================================
# formatting
# =============================================================================================
def fnum(v):
    """A table cell: integers as integers, other numbers to six significant digits."""
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return str(int(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    v = float(v)
    if np.isnan(v):
        return "NaN"
    if np.isinf(v):
        return "Inf" if v > 0 else "-Inf"
    if v == int(v) and abs(v) < 1e15:
        return str(int(v))
    return f"{v:.6g}"


def ffull(v):
    """A figure-table cell: integers as integers, other numbers at full float precision."""
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_, int, np.integer)):
        return str(int(v))
    return repr(float(v))


def r2(v):
    """Two decimals for the definitions; three significant digits below 0.1."""
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "NaN"
    if np.isinf(v):
        return "Inf"
    if f"{v:.2f}" == "1.00" and v != 1:
        return f"{v:.3f}"      # a bound such as 0.998 must not print as 1.00
    return f"{v:.2f}" if abs(v) >= 0.1 or v == 0 else f"{v:.3g}"


def qf(x):
    return f"{x:.2g}" if x < 0.1 else f"{x:.2f}"


# =============================================================================================
# estimators
# =============================================================================================
def excl1_status(mc):
    """Where a bootstrap odds-ratio interval stands against 1, from the Monte Carlo intervals
    (lo_mc_lo, lo_mc_hi, hi_mc_lo, hi_mc_hi) of its two bounds."""
    lo_lo, lo_hi, hi_lo, hi_hi = (float(v) for v in mc)
    if any(np.isnan(v) for v in (lo_lo, lo_hi, hi_lo, hi_hi)):
        return "n/a"
    if lo_lo > 1 or hi_hi < 1:          # the bound nearer 1 is wholly beyond 1, Monte Carlo error included
        return "excludes 1"
    if lo_lo <= 1 <= lo_hi or hi_lo <= 1 <= hi_hi:
        return "at 1 within MC error"
    return "includes 1"


def frame(d, setting):
    """The setting's frame: habitat ties that name the setting dropped; chemistry flags are non-exclusive."""
    if setting in HAB:
        tie = d.ht.str.contains("|", regex=False) & d.ht.map(lambda h: setting in h.split("|"))
        f = d[~tie].copy()
        f["x"] = (f.ht == setting).astype(int)
    else:
        f = d.copy()
        f["x"] = f.chem.map(lambda c: setting in c.split("+")).astype(int)
    f["y"] = f.carrier.astype(int)
    return f


def frame_split(d, group):
    """The Aquatic frame (habitat ties that involve Aquatic dropped) with the Aquatic taxa of one split
    group exposed. The reference is every other taxon of the frame, the other Aquatic taxa included."""
    tie = d.ht.str.contains("|", regex=False) & d.ht.map(lambda h: "Aquatic" in h.split("|"))
    f = d[~tie].copy()
    f["x"] = ((f.ht == "Aquatic") & (f.subtype == group)).astype(int)
    f["y"] = f.carrier.astype(int)
    return f


def cells(f, by, y="y"):
    """The 2x2 cells a (exposed carrier), b, c, d per value of column `by`."""
    x = f.x.to_numpy(); yy = f[y].to_numpy()
    t = pd.DataFrame({"a": ((x == 1) & (yy == 1)).astype(int), "b": ((x == 1) & (yy == 0)).astype(int),
                      "c": ((x == 0) & (yy == 1)).astype(int), "d": ((x == 0) & (yy == 0)).astype(int)})
    return t.groupby(f[by].to_numpy()).sum()


def woolf(a, b, c, d):
    """Crude odds ratio with a Woolf interval; 0.5 is added to every cell only when one is zero
    (as lineage_glmm.jl's crude())."""
    if min(a, b, c, d) == 0:
        a, b, c, d = a + .5, b + .5, c + .5, d + .5
    lor = np.log(a * d / (b * c)); se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return float(np.exp(lor)), float(np.exp(lor - Z * se)), float(np.exp(lor + Z * se))


def mh_rbg(t):
    """Mantel-Haenszel odds ratio with the Robins-Breslow-Greenland interval over the strata of `t`;
    strata with ad + bc = 0 carry no information and are not counted."""
    t = t[(t.a * t.d + t.b * t.c) > 0]
    n = t.sum(axis=1).astype(float)
    R = t.a * t.d / n; S = t.b * t.c / n
    P = (t.a + t.d) / n; Q = (t.b + t.c) / n
    Rs, Ss = R.sum(), S.sum()
    if Rs == 0 or Ss == 0:
        return np.nan, np.nan, np.nan, len(t), int(n.sum())
    v = (P * R).sum() / (2 * Rs ** 2) + (P * S + Q * R).sum() / (2 * Rs * Ss) + (Q * S).sum() / (2 * Ss ** 2)
    o = Rs / Ss
    return float(o), float(o * np.exp(-Z * np.sqrt(v))), float(o * np.exp(Z * np.sqrt(v))), len(t), int(n.sum())


def point_and_rbg(f, level, y="y"):
    """(odds ratio, lo, hi, informative strata, taxa in them) at one level of the ladder."""
    if level == "crude":
        t = cells(f.assign(_one=1), "_one", y).iloc[0]
        o, l, h = woolf(*(float(t[k]) for k in "abcd"))
        return o, l, h, 1, len(f)
    return mh_rbg(cells(f, LEVCOL[level], y))


def call_seed(key, prefix=SEED_PREFIX):
    """The first 8 bytes of SHA-256 over prefix + key, as an unsigned big-endian integer."""
    return int.from_bytes(hashlib.sha256((prefix + key).encode("utf-8")).digest()[:8], "big", signed=False)


class FamilyBoot:
    """Families resampled with replacement within phylum, `nboot` times, from a fresh
    default_rng(call_seed(key, prefix)). The draws are replicate-major, the phyla in order of
    first appearance among the sorted family labels; that order is part of what the seed
    reproduces. The weight matrix W (replicates x families) is shared by every estimator
    computed from one call, so a call's estimators are paired."""

    def __init__(self, f, key, prefix=SEED_PREFIX, nboot=NBOOT, seeds=None):
        g = f.groupby("F")
        self.fam = g.size().index.to_numpy()
        P = g["P"].first().reindex(self.fam).to_numpy()
        members = [np.flatnonzero(P == p) for p in pd.unique(P)]
        seed = call_seed(key, prefix)
        rng = np.random.default_rng(seed)
        W = np.empty((nboot, len(self.fam)))
        for r in range(nboot):
            sel = np.concatenate([m[rng.integers(0, len(m), len(m))] for m in members])
            W[r] = np.bincount(sel, minlength=len(self.fam))
        self.W, self.f, self.key, self.n_phyla, self.nboot = W, f, key, len(members), nboot
        if seeds is not None:
            seeds.append(dict(key=key, generator="numpy.random.default_rng (PCG64)", seed=seed,
                              seed_sha256_input=prefix + key, B=nboot,
                              resampling_unit="family (full path label)", strata="phylum", n_taxa=len(f),
                              n_families=len(self.fam), n_phyla=len(members)))

    def fam_cells(self, y):
        t = cells(self.f, "F", y).reindex(self.fam)
        return [t[k].to_numpy(float) for k in "abcd"]

    def ors(self, level, y="y"):
        """The replicates' odds ratios at one level of the ladder: 0 and Inf where a replicate
        has an empty numerator or denominator, NaN where it has both."""
        a, b, c, d = self.fam_cells(y)
        W = self.W
        if level == "crude":
            A, Bc, C, D = W @ a, W @ b, W @ c, W @ d
            R, S = A * D, Bc * C
        elif level in ("phylum", "class", "order"):
            lab = self.f.groupby("F")[LEVCOL[level]].first().reindex(self.fam).to_numpy()
            code = pd.factorize(lab)[0]
            M = np.zeros((len(self.fam), code.max() + 1)); M[np.arange(len(self.fam)), code] = 1.0
            A, Bc, C, D = ((W * v) @ M for v in (a, b, c, d))
            n = A + Bc + C + D
            R = np.where(n > 0, A * D / np.where(n > 0, n, 1.0), 0.0).sum(axis=1)
            S = np.where(n > 0, Bc * C / np.where(n > 0, n, 1.0), 0.0).sum(axis=1)
        elif level == "family":
            n = a + b + c + d
            R, S = W @ (a * d / n), W @ (b * c / n)
        elif level == "genus":
            tg = cells(self.f, "G", y)
            n = tg.sum(axis=1).to_numpy(float)
            rg = tg.a.to_numpy() * tg.d.to_numpy() / n
            sg = tg.b.to_numpy() * tg.c.to_numpy() / n
            gfam = self.f.groupby("G")["F"].first().reindex(tg.index).to_numpy()
            rf = pd.Series(rg).groupby(gfam).sum().reindex(self.fam, fill_value=0.0).to_numpy()
            sf = pd.Series(sg).groupby(gfam).sum().reindex(self.fam, fill_value=0.0).to_numpy()
            R, S = W @ rf, W @ sf
        else:
            raise ValueError(level)
        return np.where(S > 0, R / np.where(S > 0, S, 1.0), np.where(R > 0, np.inf, np.nan))

    def share(self, y):
        """The replicates' share of taxa that carry: summed carriers over summed taxa."""
        t = self.f.groupby("F")[y].agg(["sum", "size"]).reindex(self.fam)
        return (self.W @ t["sum"].to_numpy(float)) / (self.W @ t["size"].to_numpy(float))


def mc_ranks(n, q):
    """1-based ranks of the 95% order-statistic interval of the q-quantile of n sorted replicates:
    n*q -/+ 1.96*sqrt(n*q*(1-q)), rounded outward and kept within 1..n."""
    c, h = n * q, Z_MC * np.sqrt(n * q * (1 - q))
    return max(1, int(np.floor(c - h))), min(n, int(np.ceil(c + h)))


def pct(reps):
    """Percentile interval of the replicates (numpy's linear percentiles) and the Monte Carlo
    interval of each bound. Replicates of 0 and Inf are kept; only undefined (0/0) ones are dropped."""
    und = int(np.isnan(reps).sum()); zero = int((reps == 0).sum()); inf = int(np.isinf(reps).sum())
    r = reps[~np.isnan(reps)]
    capped = np.where(np.isinf(r), 1e300, r)
    lo, hi = (float(v) for v in np.percentile(capped, [2.5, 97.5]))
    lo = np.inf if lo > 1e299 else lo
    hi = np.inf if hi > 1e299 else hi
    srt = np.sort(capped)
    mc = []
    for q in (0.025, 0.975):
        r_lo, r_hi = mc_ranks(len(srt), q)
        mc += [float(srt[r_lo - 1]), float(srt[r_hi - 1])]
    mc = tuple(np.inf if v > 1e299 else v for v in mc)
    check(mc[0] <= lo <= mc[1] and mc[2] <= hi <= mc[3],
          f"a percentile bound outside the Monte Carlo interval of its order statistic: {(lo, hi, mc)}")
    return lo, hi, dict(kept=len(r), zero=zero, inf=inf, undefined=und, mc=mc)


def bootnote(bk, nboot):
    if bk["zero"] or bk["inf"] or bk["undefined"]:
        return (f" Bootstrap bookkeeping: {bk['kept']} of {nboot} replicates kept; {bk['zero']} gave OR = 0, "
                f"{bk['inf']} gave OR = Inf (kept), {bk['undefined']} were 0/0 (dropped).")
    return ""


def components(f):
    """The GLMM's three components of the exposure, as lineage_glmm.jl builds them."""
    gm = f.groupby("G").x.transform("mean"); fm = f.groupby("F").x.transform("mean")
    return {"w": f.x - gm, "bg": gm - fm, "bf": fm}


def excl(l, h, direction):
    if direction == "+":
        return l > 1
    if direction == "-":
        return h < 1
    return l > 1 or h < 1


def excl_mc(mc, direction):
    """Whether a bootstrap interval excludes 1 in the tested direction: the Monte Carlo interval of
    its bound nearer 1 must lie wholly beyond 1."""
    lo_lo, lo_hi, hi_lo, hi_hi = mc
    if direction == "+":
        return lo_lo > 1
    if direction == "-":
        return hi_hi < 1
    return lo_lo > 1 or hi_hi < 1


def rule3_direction(direction, terms):
    """The side of 1 rule 3 holds the alternative estimators to, given the GLMM rows (dicts with the
    interval `l`, `h`) of the terms that met rule 2. A setting with a direction of its own keeps it.
    One tested in either direction takes the side its rule-2 terms lie on, so that an alternative
    excluding 1 on the other side does not count as agreeing with them; None when those terms lie on
    both sides, and "either" when there is none."""
    if direction != "either" or not terms:
        return direction
    sides = {"+" if v["l"] > 1 else "-" for v in terms}
    return sides.pop() if len(sides) == 1 else None


def mc_note(bk, direction):
    lo_lo, lo_hi, hi_lo, hi_hi = bk["mc"]
    if direction == "-":
        return f"Monte Carlo interval of the upper bound [{r2(hi_lo)}, {r2(hi_hi)}]"
    if direction == "+":
        return f"Monte Carlo interval of the lower bound [{r2(lo_lo)}, {r2(lo_hi)}]"
    return f"Monte Carlo intervals of the bounds [{r2(lo_lo)}, {r2(lo_hi)}] and [{r2(hi_lo)}, {r2(hi_hi)}]"


# =============================================================================================
# the table
# =============================================================================================
class Table:
    """The rows, the bootstrap calls and the input digests of one build."""

    def __init__(self, nboot=NBOOT):
        self.rows, self.seeds, self.inputs, self.nboot = [], [], {}, nboot
        self.fboot = fboot_method(nboot)

    def add(self, id_, quantity, value, lo=None, hi=None, unit="", method="", rule="", setting="", src="",
            definition="", mc=None, kind=None):
        """`mc`: the Monte Carlo intervals of a bootstrap row's bounds; a row of kind "or" (odds ratio) gets
        an excl1_status from them, a share and every row without `mc` get "n/a"."""
        mcv = (None,) * 4 if mc is None else tuple(mc)
        self.rows.append(dict(id=id_, quantity=quantity, value=value, lo=lo, hi=hi, unit_or_scale=unit,
                              interval_method=method, rule=rule, setting=setting, source_file=src,
                              definition=definition, **dict(zip(MC_COLS, mcv)),
                              excl1_status=excl1_status(mcv) if (mc is not None and kind == "or") else "n/a"))

    def boot(self, f, key, prefix=SEED_PREFIX):
        return FamilyBoot(f, key, prefix=prefix, nboot=self.nboot, seeds=self.seeds)

    def by_id(self):
        return {r["id"]: r for r in self.rows}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


INPUT_FILES = ([rows_src(r) for r in RULES] + [S_LADDER] + [glmm_src(r) for r in RULES] +
               [S_FE, S_TAXA, S_HITS, S_SPLIT, S_SPLIT_ROWS, S_POOL])


def load_inputs(root, T):
    """Every input, read once and digested; refuses by name before any work when one is missing."""
    def path(rel):
        return os.path.join(root, *rel.split("/"))
    missing = [rel for rel in INPUT_FILES if not os.path.isfile(path(rel))]
    if missing:
        raise SystemExit("\n".join(["missing input(s) under the data root " + root + ":"] +
                                   ["  " + m for m in missing] +
                                   ["set $LNFINDER_DATA to the data root that holds them; "
                                    "scripts/results_tables.py names the step that writes each."]))
    for rel in INPUT_FILES:
        T.inputs[rel] = sha256_file(path(rel))
    D = dict(
        rows={r: pd.read_csv(path(rows_src(r)), keep_default_na=False, dtype={"taxid": "int64", "carrier": "int64"})
              for r in RULES},
        taxa=pd.read_csv(path(S_TAXA)),
        pool=pd.read_csv(path(S_POOL), keep_default_na=False, dtype={"taxid": "int64"}),
        hits=pd.read_csv(path(S_HITS), keep_default_na=False, dtype={"taxid": "int64"}),
        glmm={r: pd.read_csv(path(glmm_src(r))) for r in RULES},
        ladder=pd.read_csv(path(S_LADDER)),
        fe=pd.read_csv(path(S_FE), keep_default_na=False),
        split=pd.read_csv(path(S_SPLIT), keep_default_na=False, dtype={"taxid": "int64"}),
        split_rows=pd.read_csv(path(S_SPLIT_ROWS), keep_default_na=False, dtype=str),
    )
    base = D["rows"][PRIMARY]
    for r in RULES[1:]:
        other = D["rows"][r]
        check(len(other) == len(base) and (other.taxid.values == base.taxid.values).all(),
              f"{rows_src(r)}: the taxa differ from the primary rule's")
        for c in ["P", "C", "O", "F", "G", "ht", "chem"]:
            check((other[c].values == base[c].values).all(),
                  f"{rows_src(r)}: column {c} differs from the primary rule's")
    hits = D["hits"]
    ca_taxa = set(hits.loc[(hits.metal_call == "Calcium") & (hits.family_band == "family_TC"), "taxid"])
    ln_tc_taxa = set(hits.loc[(hits.metal_call == "Lanthanide") & (hits.family_band == "family_TC"), "taxid"])
    check((base.taxid.isin(ln_tc_taxa).astype(int) == base.carrier).all(),
          "primary-rule carriers are not the taxa with a lanthanide-type hit above the trusted cutoff")
    for r in RULES:
        D["rows"][r]["ca"] = D["rows"][r].taxid.isin(ca_taxa).astype(int)
    D["ca_taxa"] = ca_taxa
    print(f"usable taxa {len(base)}; taxa, lineage and habitat columns identical under the {len(RULES)} rules")
    return D


# =============================================================================================
# A. carriers
# =============================================================================================
def carriers(T, D):
    print("\n=== A. carriers")
    rows, base, taxa, hits = D["rows"], D["rows"][PRIMARY], D["taxa"], D["hits"]
    check(D["pool"].taxid.is_unique and taxa.taxid.is_unique, f"{S_POOL} or {S_TAXA} lists a taxid twice")
    check(set(taxa.taxid) == set(D["pool"].taxid), "the scan table and the pool list different taxa")
    pool_tax = taxa.merge(D["pool"][["taxid", "phylum", "domain"]], on="taxid", how="left")
    check(len(pool_tax) == len(taxa) and pool_tax.domain.notna().all(), f"a pool taxon has no domain in {S_POOL}")
    pool_tax["usable"] = pool_tax.taxid.isin(set(base.taxid))
    pool_tax["ca"] = pool_tax.taxid.isin(D["ca_taxa"]).astype(int)
    dep_ph = dict(zip(pool_tax.taxid, pool_tax.phylum))
    mism = int((base.P.values != base.taxid.map(dep_ph).values).sum())
    check(mism == 0, f"the pool's phylum differs from the analysis P column for {mism} usable taxa")

    T.add("A1.pool_taxa", "sampled reference proteomes (the pool)", len(pool_tax), unit="taxa", src=S_TAXA,
          definition=f"Rows of uniform_scan_taxa.csv: the {len(pool_tax):,} sampled reference proteomes.")
    T.add("A1.usable_taxa", "usable taxa (published usability definition)", len(base), unit="taxa", src=S_ROWS,
          definition="config primary, in pool, non-empty phylum, habitat type non-empty and not Food/substance or "
                     "Lab-medium.")
    A1 = {}
    for r in RULES:
        npool = int(taxa[f"carrier_{r}"].sum()); nuse = int(rows[r].carrier.sum())
        A1[r] = (npool, nuse)
        T.add(f"A1.{r}.pool", "carriers in the pool", npool, unit="taxa", rule=r, src=S_TAXA,
              definition=f"{ROLE[r]} rule: {RULE_DEF[r]}.")
        T.add(f"A1.{r}.usable", "carriers among usable taxa", nuse, unit="taxa", rule=r, src=rows_src(r),
              definition=f"{ROLE[r]} rule: {RULE_DEF[r]}.")
        print(f"  {r:20s} pool {npool:5d}  usable {nuse:5d}")
    A1[CA_RULE] = (int(pool_tax.ca.sum()), int(base.ca.sum()))
    T.add(f"A1.{CA_RULE}.pool", "calcium-type family carriers in the pool", A1[CA_RULE][0], unit="taxa",
          rule=CA_RULE, src=S_HITS, definition=CA_DEF + ".")
    T.add(f"A1.{CA_RULE}.usable", "calcium-type family carriers among usable taxa", A1[CA_RULE][1], unit="taxa",
          rule=CA_RULE, src=f"{S_HITS}; {S_ROWS}", definition=CA_DEF + ".")
    both = int((base.ca.eq(1) & base.carrier.eq(1)).sum())
    T.add(f"A1.{CA_RULE}.usable_also_primary",
          "usable taxa carrying both a calcium-type and a lanthanide-type family hit", both, unit="taxa",
          rule=CA_RULE, src=f"{S_HITS}; {S_ROWS}",
          definition="Overlap of the comparator outcome with the primary carrier set among usable taxa.")
    T.add(f"A1.{CA_RULE}.usable_calcium_only",
          "usable taxa carrying a calcium-type but no lanthanide-type family hit", A1[CA_RULE][1] - both,
          unit="taxa", rule=CA_RULE, src=f"{S_HITS}; {S_ROWS}",
          definition="The calcium-only outcome (not the comparator of the B1 and E1 rows, which counts any "
                     "calcium-type family carrier).")
    print(f"  comparator: pool {A1[CA_RULE][0]}  usable {A1[CA_RULE][1]} (also primary {both}; "
          f"calcium-only {A1[CA_RULE][1] - both})")

    for mc in ["Lanthanide", "Calcium"]:
        hm = hits[hits.metal_call == mc]
        T.add(f"A1.pool_hits.{mc}.total", f"uniform-scan census-profile hits called {mc}-type", len(hm), unit="hits",
              src=S_HITS, definition=f"Hits >= 28.1 bits on the census profile in the pool taxa, metal_call {mc}.")
        for band, n in hm.family_band.value_counts().items():
            T.add(f"A1.pool_hits.{mc}.{band}", f"{mc}-type hits in family band {band}", int(n), unit="hits",
                  src=S_HITS,
                  definition=f"family_band {band}: family_TC TIGR03075 >= 480.05; glucoseDH_like TIGR03074 > "
                             f"TIGR03075 (below TC); family_NC 249.8 <= TIGR03075 < 480.05; weak otherwise.")
            T.add(f"A1.pool_hits.{mc}.{band}.share", f"share of {mc}-type hits in band {band}", 100 * n / len(hm),
                  unit="percent", src=S_HITS, definition=f"{int(n)} of {len(hm)}.")

    # A2. the four largest phyla among usable taxa
    top4 = base.P.value_counts().head(4).index.tolist()
    print("  four largest phyla among usable taxa:", top4)
    for ph in top4:
        npool = int((pool_tax.phylum == ph).sum()); nuse = int((base.P == ph).sum())
        T.add(f"A2.{ph}.pool_taxa", f"{ph} taxa in the pool", npool, unit="taxa", src=S_POOL,
              definition="Deposit phylum label (prokaryote_taxa.csv), the label the analysis uses.")
        T.add(f"A2.{ph}.usable_taxa", f"{ph} usable taxa", nuse, unit="taxa", src=S_ROWS,
              definition="Deposit phylum label.")
        for r in RULES + [CA_RULE]:
            col = f"carrier_{r}" if r != CA_RULE else "ca"
            kp = int(pool_tax.loc[pool_tax.phylum == ph, col].sum())
            ku = int(rows[PRIMARY].loc[base.P == ph, "ca"].sum()) if r == CA_RULE else \
                int(rows[r].loc[rows[r].P == ph, "carrier"].sum())
            dfn = CA_DEF if r == CA_RULE else f"{ROLE[r]} rule: {RULE_DEF[r]}"
            T.add(f"A2.{ph}.{r}.pool", f"{ph} carriers in the pool", kp, unit="taxa", rule=r,
                  src=f"{S_TAXA}; {S_POOL}" if r != CA_RULE else f"{S_HITS}; {S_POOL}",
                  definition=dfn + f". Share {100 * kp / npool:.1f}% of {npool}.")
            T.add(f"A2.{ph}.{r}.usable", f"{ph} carriers among usable taxa", ku, unit="taxa", rule=r,
                  src=rows_src(r if r != CA_RULE else PRIMARY),
                  definition=dfn + f". Share {100 * ku / nuse:.1f}% of {nuse}.")
    oth_pool = ~pool_tax.phylum.isin(top4) & (pool_tax.domain == "Bacteria")
    oth_use = ~base.P.isin(top4) & base.taxid.map(dict(zip(pool_tax.taxid, pool_tax.domain))).eq("Bacteria")
    T.add("A2.other_bacterial_phyla.pool_taxa", "bacterial taxa outside the four largest phyla, pool",
          int(oth_pool.sum()), unit="taxa", src=S_POOL, definition="domain Bacteria, phylum not one of the four.")
    T.add("A2.other_bacterial_phyla.usable_taxa", "bacterial taxa outside the four largest phyla, usable",
          int(oth_use.sum()), unit="taxa", src=f"{S_ROWS}; {S_POOL}",
          definition="domain Bacteria, phylum not one of the four.")
    for r in RULES:
        T.add(f"A2.other_bacterial_phyla.{r}.pool", "carriers in other bacterial phyla, pool",
              int(pool_tax.loc[oth_pool, f"carrier_{r}"].sum()), unit="taxa", rule=r, src=f"{S_TAXA}; {S_POOL}",
              definition=f"{ROLE[r]} rule.")
        T.add(f"A2.other_bacterial_phyla.{r}.usable", "carriers in other bacterial phyla, usable",
              int(rows[r].loc[oth_use.values, "carrier"].sum()), unit="taxa", rule=r,
              src=f"{rows_src(r)}; {S_POOL}", definition=f"{ROLE[r]} rule.")


# =============================================================================================
# B1. the ladder: primary rule and calcium-type comparator
# =============================================================================================
def ladder(T, D):
    print("\n=== B1. ladder")
    base = D["rows"][PRIMARY]
    LAD = {}
    for s in SETTINGS:
        f = frame(base, s)
        fb = T.boot(f, key=f"B1|{s}|all taxa of the setting frame")
        for code, yv, rule, rdef in (("TC", "y", PRIMARY, "primary rule: " + RULE_DEF[PRIMARY]),
                                     ("CA", "ca", CA_RULE, CA_DEF)):
            n, nx, ny = len(f), int(f.x.sum()), int(f[yv].sum())
            a = int(((f.x == 1) & (f[yv] == 1)).sum())
            src = S_ROWS if code == "TC" else f"{S_ROWS}; {S_HITS}"
            T.add(f"B1.{code}.{s}.n", "taxa in the setting frame", n, unit="taxa", rule=rule, setting=s, src=S_ROWS,
                  definition="Usable taxa minus habitat ties that name the setting.")
            T.add(f"B1.{code}.{s}.exposed", "exposed taxa", nx, unit="taxa", rule=rule, setting=s, src=S_ROWS,
                  definition="habitat_type equal to the setting (habitat settings) or the flag among chemistry_flags.")
            T.add(f"B1.{code}.{s}.carriers", "carriers in the frame", ny, unit="taxa", rule=rule, setting=s,
                  src=src, definition=rdef + ".")
            T.add(f"B1.{code}.{s}.exposed_carriers", "exposed carriers", a, unit="taxa", rule=rule, setting=s,
                  src=src, definition="Cell a of the pooled 2x2 table.")
            for lev in LEVELS:
                o, l, h, ns, nt = point_and_rbg(f, lev, yv)
                bl, bh, bk = pct(fb.ors(lev, yv))
                LAD[(code, s, lev)] = dict(o=o, l=l, h=h, bl=bl, bh=bh, ns=ns, nt=nt, bk=bk)
                what = ("crude odds ratio (pooled 2x2 table)" if lev == "crude"
                        else f"Mantel-Haenszel odds ratio stratified by {lev}")
                T.add(f"B1.{code}.{s}.{lev}.rbg", what, o, l, h, unit="odds ratio (exposed vs rest of frame)",
                      method=WOOLF if lev == "crude" else RBG, rule=rule, setting=s, src=src,
                      definition=f"{rdef}." + ("" if lev == "crude" else
                                               f" {ns} informative strata (ad + bc > 0) holding {nt} taxa."))
                T.add(f"B1.{code}.{s}.{lev}.fboot", what, o, bl, bh, unit="odds ratio (exposed vs rest of frame)",
                      method=T.fboot, rule=rule, setting=s, src=f"{src}; {SCRIPT}",
                      definition=f"{rdef}. Same point estimate as the .rbg row; interval from {T.nboot} "
                                 f"family-cluster replicates (paired across levels and with the other outcome of "
                                 f"this setting).{bootnote(bk, T.nboot)}",
                      mc=bk["mc"], kind="or")
                if lev != "crude":
                    T.add(f"B1.{code}.{s}.{lev}.strata", "informative strata", ns, unit="strata", rule=rule,
                          setting=s, src=src, definition="Strata with ad + bc > 0.")
                    T.add(f"B1.{code}.{s}.{lev}.taxa_in_strata", "taxa in informative strata", nt, unit="taxa",
                          rule=rule, setting=s, src=src,
                          definition="Taxa that contribute to the Mantel-Haenszel estimate.")
        del fb
        # the primary-rule ladder must reproduce lineage_glmm.jl's, an independent implementation
        ref_all = D["ladder"]
        for lev in LEVELS:
            ref = ref_all[(ref_all.setting == s) & (ref_all.level == lev)].iloc[0]
            got = LAD[("TC", s, lev)]
            check(np.isclose(got["o"], ref["or"], rtol=1e-9) and np.isclose(got["l"], ref["lo"], rtol=1e-9)
                  and np.isclose(got["h"], ref["hi"], rtol=1e-9),
                  f"{S_LADDER}, {s} {lev}: the odds ratio and interval computed here, {got['o']} "
                  f"[{got['l']}, {got['h']}], are not lineage_glmm.jl's, {ref['or']} [{ref['lo']}, {ref['hi']}]")
            check(got["ns"] == ref.strata and got["nt"] == ref.taxa_in_strata,
                  f"{S_LADDER}, {s} {lev}: the informative strata or the taxa in them are not lineage_glmm.jl's")
        print(f"  {s:13s} TC " + "  ".join(
            f"{lev[:5]} {r2(LAD[('TC', s, lev)]['o'])} [{r2(LAD[('TC', s, lev)]['bl'])},{r2(LAD[('TC', s, lev)]['bh'])}]"
            f" {excl1_status(LAD[('TC', s, lev)]['bk']['mc'])}" for lev in ["crude", "phylum", "order"]))
    print(f"  the primary-rule ladder reproduces {S_LADDER} (odds ratio, interval, strata, taxa)")
    return LAD


# =============================================================================================
# C1. GLMM per SD, per 10 percentage points, p and q
# =============================================================================================
def glmm_rows(T, D):
    print("\n=== C1. GLMM")
    GL = {}
    for r in RULES:
        g = D["glmm"][r]
        check((g.status == "ok").all(), f"{glmm_src(r)}: a fit did not finish")
        for s in g.setting.unique():
            f = frame(D["rows"][r], s)
            comp = components(f)
            sub = g[g.setting == s]
            check(int(sub.n.iloc[0]) == len(f) and int(sub.carriers.iloc[0]) == int(f.y.sum())
                  and int(sub.exposed.iloc[0]) == int(f.x.sum()),
                  f"{glmm_src(r)}, {s}: n, carriers or exposed differ from the setting's frame in {rows_src(r)}")
            src = glmm_src(r)
            qn = int(sub.q_over.iloc[0])
            for term in ["w", "bg", "bf"]:
                row = sub[sub.term == term].iloc[0]
                sd = float(comp[term].std(ddof=0))
                o, l, h = float(row["or"]), float(row.lo), float(row.hi)
                osd, lsd, hsd = o ** sd, l ** sd, h ** sd
                GL[(r, s, term)] = dict(sd=sd, osd=osd, lsd=lsd, hsd=hsd, o=o, l=l, h=h, p=float(row.p),
                                        q=float(row.q), qn=qn)
                base_def = (f"{TERM_LABEL[term]}. Decomposed GLMM carrier ~ 1 + w + bg + bf + (1|phylum) + "
                            f"(1|class) + (1|order) + (1|family) + (1|genus), {ROLE[r]} rule; n = {len(f)}, "
                            f"carriers {int(f.y.sum())}, exposed {int(f.x.sum())}.")
                T.add(f"C1.{r}.{s}.{term}.per_sd", "GLMM conditional odds ratio per SD of the component", osd, lsd,
                      hsd, unit=f"OR per 1 SD of {term} (SD = {sd:.4f})", method=GLMM_METHOD, rule=r, setting=s,
                      src=f"{src}; {rows_src(r)}; {SCRIPT}",
                      definition=base_def + " The per-unit Wald interval raised to the power SD (log-scale interval "
                                            "times SD). A conditional (subject-specific) OR: never put it in a "
                                            "column with Mantel-Haenszel ORs.")
                T.add(f"C1.{r}.{s}.{term}.sd", "standard deviation of the component in this setting's analysis rows",
                      sd, unit="SD (population, ddof = 0)", rule=r, setting=s, src=f"{rows_src(r)}; {SCRIPT}",
                      definition=f"{TERM_LABEL[term]}; computed over the {len(f)} analysis rows of the setting, as "
                                 f"lineage_glmm.jl builds them.")
                if term in ("bg", "bf"):
                    T.add(f"C1.{r}.{s}.{term}.per_10pp",
                          "GLMM conditional odds ratio per 10 percentage points of the component",
                          o ** 0.1, l ** 0.1, h ** 0.1, unit=f"OR per 0.1 of {term} (10 percentage points)",
                          method=GLMM_METHOD, rule=r, setting=s, src=f"{src}; {SCRIPT}",
                          definition=base_def + " The per-unit Wald interval raised to the power 0.1.")
                T.add(f"C1.{r}.{s}.{term}.p", "Wald p-value of the term", float(row.p), unit="p (two-sided)",
                      method=GLMM_METHOD, rule=r, setting=s, src=src, definition="Copied from glmm.csv.")
                T.add(f"C1.{r}.{s}.{term}.q", "Benjamini-Hochberg q of the term", float(row.q),
                      unit=f"BH q within term over {qn} settings fitted under this rule", rule=r, setting=s, src=src,
                      definition="Copied from glmm.csv. " + (
                          "The ten settings of the primary rule; rule 2 of the decision uses this q." if qn == 10 else
                          "Sensitivity rule: over the settings fitted under it (Host-plant, Terrestrial, "
                          "Host-animal), and labelled as such."))
        print(f"  {r:18s} " + "  ".join(
            f"{s} bf {r2(GL[(r, s, 'bf')]['osd'])} [{r2(GL[(r, s, 'bf')]['lsd'])},{r2(GL[(r, s, 'bf')]['hsd'])}] "
            f"q {GL[(r, s, 'bf')]['q']:.2g}" for s in g.setting.unique() if s in ("Host-plant", "Terrestrial", "Host-animal")))
    return GL


# =============================================================================================
# E1. shares of taxa that carry
# =============================================================================================
def share_rows(T, sub, key, s, label, prefix=SEED_PREFIX, extra="", fam_note=False):
    """The E1 rows of one group of taxa, under both outcomes, from one bootstrap call."""
    fb = T.boot(sub, key=key, prefix=prefix)
    out = {}
    for code, yv, rule, rdef in (("TC", "carrier", PRIMARY, "primary rule"), ("CA", "ca", CA_RULE, CA_DEF)):
        k, n = int(sub[yv].sum()), len(sub)
        ci = stats.binomtest(k, n).proportion_ci(0.95, method="wilson")
        bl, bh, bk = pct(fb.share(yv))
        out[code] = dict(k=k, n=n, p=k / n, wl=ci.low, wh=ci.high, bl=bl, bh=bh, mc=bk["mc"])
        split = prefix == SPLIT_SEED_PREFIX
        src = (S_ROWS if code == "TC" else f"{S_ROWS}; {S_HITS}") + (f"; {S_SPLIT}" if split else "")
        tail = f" {extra}" if extra else ""
        T.add(f"E1.{code}.{s}.share.wilson", "carrier prevalence", 100 * k / n, 100 * ci.low, 100 * ci.high,
              unit="percent of taxa", method=WILSON, rule=rule, setting=s, src=src,
              definition=f"{label}: {k} of {n} taxa. {rdef}.{tail}")
        fams = f" ({fb.n_phyla} phyla, {len(fb.fam)} families)" if fam_note else ""
        T.add(f"E1.{code}.{s}.share.fboot", "carrier prevalence", 100 * k / n, 100 * bl, 100 * bh,
              unit="percent of taxa", method=T.fboot, rule=rule, setting=s, src=f"{src}; {SCRIPT}",
              definition=f"{label}: families of these taxa resampled within phylum{fams}; ratio of summed carriers "
                         f"to summed taxa.{tail}",
              mc=[100 * v for v in bk["mc"]], kind="share")
        T.add(f"E1.{code}.{s}.k", "carriers", k, unit="taxa", rule=rule, setting=s, src=src,
              definition=label + "." + tail)
        T.add(f"E1.{code}.{s}.n", "taxa", n, unit="taxa", rule=rule, setting=s,
              src=S_ROWS + (f"; {S_SPLIT}" if split else ""), definition=label + "." + tail)
    del fb
    return out


def shares(T, D):
    print("\n=== E1. shares (usable taxa of the single habitat type, or with the flag)")
    base = D["rows"][PRIMARY]
    PREV = {}
    for s in SETTINGS:
        if s in HAB:
            sub = base[base.ht == s].copy(); label = f"usable taxa whose single habitat type is {s} (ties excluded)"
        else:
            sub = base[base.chem.map(lambda c: s in c.split("+"))].copy(); label = f"usable taxa with the {s} flag"
        PREV[s] = share_rows(T, sub, f"E1|{s}|exposed taxa", s, label)
    PREV["all usable taxa"] = share_rows(T, base.copy(), "E1|all usable taxa", "all usable taxa", "all usable taxa")
    for s, v in PREV.items():
        a, c = v["TC"], v["CA"]
        print(f"  {s:15s} TC {a['k']:4d}/{a['n']:4d} {100 * a['p']:5.1f}% [{100 * a['bl']:.1f},{100 * a['bh']:.1f}] | "
              f"CA {c['k']:4d} {100 * c['p']:5.1f}% [{100 * c['bl']:.1f},{100 * c['bh']:.1f}]")
    return PREV


# =============================================================================================
# F. the decision
# =============================================================================================
ALT_DEF = {"order_FE_bf": "fixed-effect logistic regression, informative orders only, order fixed effects, bf = "
                          "family share minus order share, family-clustered sandwich SEs; per unit of the family share",
           "joint_bf_with_Terrestrial_share": "fixed-effect logistic regression with phylum fixed effects and the "
                                              "Terrestrial and Host-animal family shares entered together (ties "
                                              "dropped); Host-animal term; per unit of the family share",
           "joint_bf_with_Host-animal_share": "fixed-effect logistic regression with phylum fixed effects and this "
                                              "setting's and the Host-animal family shares entered together (ties "
                                              "dropped); this setting's term; per unit of the family share"}
ALT_LABEL = {"order_FE_bf": "order fixed effects (family share minus order share)",
             "joint_bf_with_Terrestrial_share": "joint model with the Terrestrial share",
             "joint_bf_with_Host-animal_share": "joint model with the Host-animal share",
             "MH_phylum_fboot": "MH within phylum, family bootstrap",
             "MH_order_fboot": "MH within order, family bootstrap"}


def fe_value(fe, analysis, settings, taxa, fixed_effects, terms, term):
    sub = fe[(fe.analysis == analysis) & (fe.settings == settings) & (fe.taxa == taxa) &
             (fe.fixed_effects == fixed_effects) & (fe.terms == terms) & (fe.term == term)]
    check(len(sub) == 1, f"{S_FE}: {len(sub)} rows for {analysis} / {settings} / {taxa} / {fixed_effects} / {term}")
    r = sub.iloc[0]
    return dict(n=int(r.n), o=float(r["or"]), l=float(r.lo), h=float(r.hi))


def alternatives(fe):
    """The fixed-effect estimators rule 3 reads, per setting (fixed_effects.py)."""
    def order_fe(s):
        return fe_value(fe, "setting frame", s, "informative orders", "order", "w+bg+bf", "bf")

    def joint(pair, s):
        a, b = pair.split("+")
        terms = "+".join(f"{c}:{x}" for x in (a, b) for c in ("w", "bg", "bf"))
        return fe_value(fe, "no habitat ties", pair, "all", "phylum", terms, f"bf:{s}")

    return {"Host-animal": {"order_FE_bf": order_fe("Host-animal"),
                            "joint_bf_with_Terrestrial_share": joint("Terrestrial+Host-animal", "Host-animal")},
            "Terrestrial": {"order_FE_bf": order_fe("Terrestrial"),
                            "joint_bf_with_Host-animal_share": joint("Terrestrial+Host-animal", "Terrestrial")},
            "Host-plant": {"order_FE_bf": order_fe("Host-plant"),
                           "joint_bf_with_Host-animal_share": joint("Host-plant+Host-animal", "Host-plant")}}


def decisions(T, D, LAD, GL):
    print("\n=== F. the decision")
    ALT = alternatives(D["fe"])
    for s, d in ALT.items():
        for k, v in d.items():
            T.add(f"F3.{s}.{k}", "rule-3 alternative estimator of the between-lineage contrast", v["o"], v["l"], v["h"],
                  unit="odds ratio per unit of the family share (fixed-effect scale; not an effect size to quote)",
                  method=FE_METHOD, rule=PRIMARY, setting=s, src=S_FE,
                  definition=ALT_DEF[k] + f"; n = {v['n']}. Used only to decide whether the interval excludes 1.")
    DEC = {}
    for s in SETTINGS:
        d = DIRECTION.get(s, "either")
        passing = []
        for term in ["w", "bg", "bf"]:
            v = GL[(PRIMARY, s, term)]
            ex = excl(v["l"], v["h"], d); ok2 = ex and v["q"] < 0.05
            if ok2:
                passing.append(term)
            T.add(f"F2.{s}.{term}.rule2",
                  "rule 2 met (the GLMM term's interval excludes 1 in the tested direction AND BH q < 0.05)",
                  int(ok2), unit="1 = met", method=GLMM_METHOD, rule=PRIMARY, setting=s, src=glmm_src(PRIMARY),
                  definition=f"Direction tested: {d} ("
                             f"{'the direction an earlier, superseded version of this analysis reported, tested here as a hypothesis' if s in DIRECTION else 'no direction was reported; either direction tested'}). "
                             f"{term} per SD {r2(v['osd'])} [{r2(v['lsd'])}, {r2(v['hsd'])}] (SD {v['sd']:.3f}); "
                             f"excludes 1 in that direction: {'yes' if ex else 'no'}; q {qf(v['q'])} over 10 settings.")
        w, bg, bf = (GL[(PRIMARY, s, t)] for t in ["w", "bg", "bf"])

        def per_sd(rule, t, s=s):
            v = GL[(rule, s, t)]
            return f"{r2(v['osd'])} [{r2(v['lsd'])}, {r2(v['hsd'])}]"

        d3 = rule3_direction(d, [GL[(PRIMARY, s, t)] for t in passing])
        if not passing:
            dec = 0
            qmin_t = min(["w", "bg", "bf"], key=lambda t: GL[(PRIMARY, s, t)]["q"])
            side = [t for t in ["w", "bg", "bf"] if excl(GL[(PRIMARY, s, t)]["l"], GL[(PRIMARY, s, t)]["h"], "either")]
            reason = (f"Does not hold. No term meets rule 2: the smallest within-term q is "
                      f"{qf(GL[(PRIMARY, s, qmin_t)]['q'])} ({qmin_t}).")
            if side:
                reason += " Interval excludes 1 without q < 0.05 for: " + ", ".join(
                    f"{t} {per_sd(PRIMARY, t)} per SD, q {qf(GL[(PRIMARY, s, t)]['q'])}" for t in side) + "."
            if s == "Host-plant":
                reason += (f" Under the published calls bg and bf pass the interval test (per SD bg "
                           f"{per_sd('published', 'bg')}, bf {per_sd('published', 'bf')}), as without the family "
                           f"test (uniform_any bf {per_sd('uniform_any', 'bf')}); under the trusted or noise cutoff "
                           f"no term excludes 1. A reference rule cannot make a setting hold (rule 4).")
        elif d3 is None:
            dec = 0
            reason = ("Does not hold. Rule 2 is met by terms on both sides of 1, so the alternative estimators "
                      "have no one direction to agree in: " + ", ".join(
                          f"{t} per SD {per_sd(PRIMARY, t)}, q {qf(GL[(PRIMARY, s, t)]['q'])}" for t in passing) + ".")
        else:
            alts = ALT.get(s, {})
            bt_p, bt_o = LAD[("TC", s, "phylum")], LAD[("TC", s, "order")]
            alt_ex = {k: excl(v["l"], v["h"], d3) for k, v in alts.items()}
            alt_ex["MH_phylum_fboot"] = excl_mc(bt_p["bk"]["mc"], d3)
            alt_ex["MH_order_fboot"] = excl_mc(bt_o["bk"]["mc"], d3)
            alt_txt = "; ".join(
                [f"{ALT_LABEL[k]} {v['o']:.2f} [{v['l']:.2f}, {v['h']:.2f}] per unit of the family share "
                 f"(fixed-effect scale)" for k, v in alts.items()] +
                [f"{ALT_LABEL['MH_phylum_fboot']} {r2(bt_p['o'])} [{r2(bt_p['bl'])}, {r2(bt_p['bh'])}] "
                 f"({mc_note(bt_p['bk'], d3)})",
                 f"{ALT_LABEL['MH_order_fboot']} {r2(bt_o['o'])} [{r2(bt_o['bl'])}, {r2(bt_o['bh'])}] "
                 f"({mc_note(bt_o['bk'], d3)})"])
            disagree = [ALT_LABEL[k] for k, v in alt_ex.items() if not v]
            if disagree:
                dec = 0
                pass_txt = ", ".join(f"{t} per SD {per_sd(PRIMARY, t)}, q {qf(GL[(PRIMARY, s, t)]['q'])}"
                                     for t in passing)
                reason = (f"Does not hold. Rule 2 is met by {pass_txt}, but rule 3 removes it: the interval does not "
                          f"exclude 1 under {'; '.join(disagree)}. All estimators: {alt_txt}.")
            else:
                dec = 1
                # The reason below is written for a depletion carried by bf alone and seen under every rule;
                # the run stops rather than write it for a setting where any of that is not so.
                check(passing == ["bf"] and d3 == "-",
                      f"{s} holds with rule 2 met by {passing} in direction {d3}, and the reason written for a "
                      f"setting that holds describes a depletion carried by bf alone")
                other_bf = {rr: GL[(rr, s, "bf")]["o"] for rr in RULES[1:] if (rr, s, "bf") in GL}
                check(all(o < 1 for o in other_bf.values()),
                      f"{s} holds, but bf is not below 1 under every other rule that fitted it: {other_bf}")
                ca_c, ca_p = LAD[("CA", s, "crude")], LAD[("CA", s, "phylum")]
                tc_c, tc_p = LAD[("TC", s, "crude")], LAD[("TC", s, "phylum")]
                ca_st = [excl1_status(ca_c["bk"]["mc"]), excl1_status(ca_p["bk"]["mc"])]
                ca_both = all(excl_mc(v["bk"]["mc"], d3) for v in (ca_c, ca_p))
                reason = (f"Holds: depletion between lineages (family level and above). Rule 2: bf per SD "
                          f"{per_sd(PRIMARY, 'bf')} (SD {bf['sd']:.3f}), q {qf(bf['q'])}. Rule 3: every alternative "
                          f"estimator excludes 1, the bootstrap ones beyond Monte Carlo error ({alt_txt}). Not "
                          f"detectable within genera: w per SD {per_sd(PRIMARY, 'w')}, q {qf(w['q'])}. The bg term "
                          f"does not hold: bg per SD {per_sd(PRIMARY, 'bg')} fails rule 2 (q {qf(bg['q'])}). " +
                          (f"Qualified under rule 4 by the calcium-type comparator: calcium-type family carriers are "
                           f"also less frequent (crude {r2(ca_c['o'])} [{r2(ca_c['bl'])}, {r2(ca_c['bh'])}], "
                           f"{ca_st[0]}; within phylum {r2(ca_p['o'])} [{r2(ca_p['bl'])}, {r2(ca_p['bh'])}], "
                           f"{ca_st[1]}; family bootstrap; lanthanide-type: {r2(tc_c['o'])} and {r2(tc_p['o'])}), so "
                           f"it is stated as a property of methanol/ethanol-family carriers, not of lanthanide use. "
                           if ca_both else
                           f"The calcium-type comparator does not show the same depletion beyond Monte Carlo error "
                           f"(crude {r2(ca_c['o'])} [{r2(ca_c['bl'])}, {r2(ca_c['bh'])}], {ca_st[0]}; within phylum "
                           f"{r2(ca_p['o'])} [{r2(ca_p['bl'])}, {r2(ca_p['bh'])}], {ca_st[1]}). ") +
                          "Same direction under the other rules: bf per SD " + ", ".join(
                              f"{rr} {per_sd(rr, 'bf')}" for rr in RULES[1:] if (rr, s, "bf") in GL) + ".")
        DEC[s] = (dec, reason)
        T.add(f"F1.{s}.decision", "decision: the setting holds after adjusting for taxonomy", dec,
              unit="1 = holds, 0 = does not hold", rule=PRIMARY, setting=s,
              src=f"{glmm_src(PRIMARY)}; {S_FE}; this table's B1, C1 and F3 rows", definition=reason)
        print(f"  {s:13s} {'HOLDS' if dec else 'does not hold'} | {reason[:200]}")
    holds = [s for s, v in DEC.items() if v[0] == 1]
    # The rule was fixed before the bootstrap was re-run at B = 20,000, and that re-run could remove the
    # Host-animal result but not add one; a setting that holds here and did not then is a different analysis.
    check(set(holds) <= {"Host-animal"}, f"settings hold that the fixed decision rule did not let hold: {holds}")
    print("  Host-animal is the only setting that holds" if holds == ["Host-animal"] else
          "  NO SETTING HOLDS: Host-animal no longer meets rule 3")
    return DEC


# =============================================================================================
# the Aquatic split: E1, B1 and S1 rows
# =============================================================================================
def split_rows(T, D):
    print("\n=== the Aquatic split")
    base = D["rows"][PRIMARY][["taxid", "P", "C", "O", "F", "G", "ht", "chem", "carrier", "ca"]].copy()
    tx = D["split"]
    aq = base[base.ht == "Aquatic"]
    check(tx.taxid.is_unique and set(tx.taxid) == set(aq.taxid),
          f"{S_SPLIT} does not hold exactly the usable taxa whose single habitat type is Aquatic")
    chk = aq.merge(tx[["taxid", "chem", "carrier", "ca"]], on="taxid", suffixes=("", "_split"))
    for c in ("chem", "carrier", "ca"):
        check((chk[c].astype(str) == chk[c + "_split"].astype(str)).all(), f"{S_SPLIT}: column {c} disagrees")
    check(set(tx.subtype) <= set(GROUPS), f"{S_SPLIT}: subtypes other than {GROUPS}: {set(tx.subtype)}")
    base = base.merge(tx[["taxid", "subtype"]], on="taxid", how="left")
    base["subtype"] = base.subtype.fillna("")
    by = T.by_id()

    def table_value(i):
        """A value of the table's own Aquatic and Hypersaline rows, which the split must add up to."""
        return by[i]["value"]

    # S1: the split's own counts are aquatic_split.py's split_rows.csv. The ones that taxon_split.csv
    # and the analysis rows determine are recomputed here and must agree before any is copied in.
    CNT = tx.subtype.value_counts().to_dict()
    want = {f"S1.{g}.taxa": CNT.get(g, 0) for g in GROUPS}
    want[f"S1.{UNRES}.tie"] = int(((tx.subtype == UNRES) & (tx.m > 0)).sum())
    want[f"S1.{UNRES}.no_marine_or_freshwater_term"] = int(((tx.subtype == UNRES) & (tx.m == 0)).sum())
    term_sets = {c: {t for v in tx[col] for t in str(v).split(";") if t}
                 for c, col in (("marine", "m_terms"), ("freshwater", "f_terms"), ("other", "other_terms"))}
    check(not (term_sets["marine"] & term_sets["freshwater"] or term_sets["marine"] & term_sets["other"]
               or term_sets["freshwater"] & term_sets["other"]), f"{S_SPLIT}: a term is in two classes")
    want.update({f"S1.terms.{c}": len(v) for c, v in term_sets.items()})
    base["group"] = np.where(base.ht == "Aquatic", base.subtype,
                             np.where(base.ht.str.contains("|", regex=False), "habitat tie", base.ht))
    for g in GROUPS:
        sub = base[base.group == g]
        for fl in CHEM:
            want[f"S1.{g}.flag.{fl}"] = int(sub.chem.map(lambda c, fl=fl: fl in c.split("+")).sum())
    hsmask = base.chem.map(lambda c: "Hypersaline" in c.split("+"))
    want["S1.Hypersaline.taxa"] = int(hsmask.sum())
    check(want["S1.Hypersaline.taxa"] == int(table_value("E1.TC.Hypersaline.n")),
          "the usable taxa with the Hypersaline flag are not the taxa of the Hypersaline share")
    for g, k in base[hsmask].group.value_counts().items():
        want[f"S1.Hypersaline.by_group.{g}"] = int(k)
    sr = D["split_rows"]
    check(list(sr.columns) == COLUMNS, f"{S_SPLIT_ROWS}: the columns are not the results table's")
    check(sr.id.is_unique and sr.id.str.startswith("S1.").all(), f"{S_SPLIT_ROWS}: ids must be unique S1 ids")
    got = dict(zip(sr.id, sr.value))
    differ = {i: (v, got.get(i)) for i, v in want.items() if got.get(i) != str(v)}
    check(not differ, f"{S_SPLIT_ROWS} disagrees with {S_SPLIT} and the analysis rows: {differ}")
    hs_by = [i for i in got if i.startswith("S1.Hypersaline.by_group.")]
    check(set(hs_by) == {i for i in want if i.startswith("S1.Hypersaline.by_group.")},
          f"{S_SPLIT_ROWS}: the Hypersaline groups differ")

    def cell(s):
        return None if s == "" else (int(s) if s.lstrip("-").isdigit() else float(s))

    for r in sr.itertuples(index=False):
        check(all(getattr(r, c) == "" for c in ["lo", "hi"] + MC_COLS) and r.excl1_status == "n/a",
              f"{S_SPLIT_ROWS}: {r.id} carries an interval, but the split's rows are counts")
        T.add(r.id, r.quantity, cell(r.value), unit=r.unit_or_scale, method=r.interval_method, rule=r.rule,
              setting=r.setting, src=r.source_file, definition=r.definition)
    print(f"  taxa: {CNT}; {len(sr)} S1 rows from {S_SPLIT_ROWS}, the {len(want)} that {S_SPLIT} and the "
          f"analysis rows determine recomputed and equal")

    # E1 per group
    PREV = {}
    for g in GROUPS:
        sub = base[(base.ht == "Aquatic") & (base.subtype == g)].copy()
        label = (f"usable taxa whose single habitat type is Aquatic and whose split group is {g} (ties excluded)"
                 + (" ('aquatic, unresolved': m = f, including m = f = 0)" if g == UNRES else ""))
        extra = SPLIT_NOTE + (" " + UNRES_NOTE if g == UNRES else "")
        PREV[g] = share_rows(T, sub, f"E1|{g}|exposed taxa", g, label, prefix=SPLIT_SEED_PREFIX, extra=extra,
                             fam_note=True)
    for code in ("TC", "CA"):
        check(sum(PREV[g][code]["n"] for g in GROUPS) == int(table_value(f"E1.{code}.Aquatic.n"))
              and sum(PREV[g][code]["k"] for g in GROUPS) == int(table_value(f"E1.{code}.Aquatic.k")),
              f"{code}: the taxa or carriers of the three split groups do not add up to the Aquatic share's")

    # B1 per group: crude against every other taxon of the Aquatic frame; MH within phylum and order for context
    LAD = {}
    for g in GROUPS:
        f = frame_split(base, g)
        check(len(f) == int(table_value("B1.TC.Aquatic.n")), f"{g}: the split's frame is not the Aquatic frame")
        fb = T.boot(f, key=f"B1|{g}|all taxa of the setting frame", prefix=SPLIT_SEED_PREFIX)
        levels = ["crude", "phylum", "order"] if g in SPLIT else ["crude"]
        extra = SPLIT_NOTE + (" " + UNRES_NOTE if g == UNRES else "")
        for code, yv, rule, rdef in (("TC", "y", PRIMARY, "primary rule: " + RULE_DEF[PRIMARY]),
                                     ("CA", "ca", CA_RULE, CA_DEF)):
            n, nx, ny = len(f), int(f.x.sum()), int(f[yv].sum())
            a = int(((f.x == 1) & (f[yv] == 1)).sum())
            src = f"{S_ROWS}; {S_SPLIT}" if code == "TC" else f"{S_ROWS}; {S_HITS}; {S_SPLIT}"
            T.add(f"B1.{code}.{g}.n", "taxa in the setting frame", n, unit="taxa", rule=rule, setting=g,
                  src=f"{S_ROWS}; {S_SPLIT}",
                  definition="Usable taxa minus habitat ties that involve Aquatic; the same frame as the Aquatic row. "
                             + extra)
            T.add(f"B1.{code}.{g}.exposed", "exposed taxa", nx, unit="taxa", rule=rule, setting=g,
                  src=f"{S_ROWS}; {S_SPLIT}",
                  definition=f"Usable taxa whose single habitat type is Aquatic and whose split group is {g}. The "
                             f"reference is every other taxon of the frame, the other Aquatic taxa included. " + extra)
            T.add(f"B1.{code}.{g}.carriers", "carriers in the frame", ny, unit="taxa", rule=rule, setting=g, src=src,
                  definition=rdef + ".")
            T.add(f"B1.{code}.{g}.exposed_carriers", "exposed carriers", a, unit="taxa", rule=rule, setting=g,
                  src=src, definition="Cell a of the pooled 2x2 table.")
            for lev in levels:
                o, l, h, ns, nt = point_and_rbg(f, lev, yv)
                bl, bh, bk = pct(fb.ors(lev, yv))
                LAD[(code, g, lev)] = dict(o=o, bl=bl, bh=bh, nx=nx, ny=ny, a=a, st=excl1_status(bk["mc"]))
                what = ("crude odds ratio (pooled 2x2 table)" if lev == "crude"
                        else f"Mantel-Haenszel odds ratio stratified by {lev}")
                ctx = "" if lev == "crude" else " Context only."
                T.add(f"B1.{code}.{g}.{lev}.rbg", what, o, l, h, unit="odds ratio (exposed vs rest of frame)",
                      method=WOOLF if lev == "crude" else RBG, rule=rule, setting=g, src=src,
                      definition=f"{rdef}." + ("" if lev == "crude" else
                                               f" {ns} informative strata (ad + bc > 0) holding {nt} taxa.")
                                 + ctx + " " + extra)
                T.add(f"B1.{code}.{g}.{lev}.fboot", what, o, bl, bh, unit="odds ratio (exposed vs rest of frame)",
                      method=T.fboot, rule=rule, setting=g, src=f"{src}; {SCRIPT}",
                      definition=f"{rdef}. Same point estimate as the .rbg row; interval from {T.nboot} "
                                 f"family-cluster replicates (paired across levels and with the other outcome of "
                                 f"this group).{bootnote(bk, T.nboot)}{ctx} {extra}",
                      mc=bk["mc"], kind="or")
                if lev != "crude":
                    T.add(f"B1.{code}.{g}.{lev}.strata", "informative strata", ns, unit="strata", rule=rule,
                          setting=g, src=src, definition="Strata with ad + bc > 0.")
                    T.add(f"B1.{code}.{g}.{lev}.taxa_in_strata", "taxa in informative strata", nt, unit="taxa",
                          rule=rule, setting=g, src=src,
                          definition="Taxa that contribute to the Mantel-Haenszel estimate.")
        del fb
    for code in ("TC", "CA"):
        check(sum(LAD[(code, g, "crude")]["nx"] for g in GROUPS) == int(table_value(f"B1.{code}.Aquatic.exposed"))
              and sum(LAD[(code, g, "crude")]["a"] for g in GROUPS)
              == int(table_value(f"B1.{code}.Aquatic.exposed_carriers"))
              and all(LAD[(code, g, "crude")]["ny"] == int(table_value(f"B1.{code}.Aquatic.carriers")) for g in GROUPS),
              f"{code}: the exposed taxa, exposed carriers or carriers of the split groups do not match the "
              f"Aquatic row's")
    for g in GROUPS:
        print(f"  {g:19s} share TC {100 * PREV[g]['TC']['p']:.1f}% CA {100 * PREV[g]['CA']['p']:.1f}%  crude TC "
              f"{r2(LAD[('TC', g, 'crude')]['o'])} [{r2(LAD[('TC', g, 'crude')]['bl'])},{r2(LAD[('TC', g, 'crude')]['bh'])}]"
              f" {LAD[('TC', g, 'crude')]['st']}")
    print("  taxa, exposed taxa and exposed carriers of the three groups add up to the Aquatic row")


# =============================================================================================
# the figure table
# =============================================================================================
def figure_table(T):
    """The figure's rows, from the table's rows by id; see FIGURE_COLUMNS and the module docstring."""
    by = T.by_id()
    out = []
    for order, (section, label, s) in enumerate(FIGURE_ROWS, start=1):
        ids = dict(n=f"E1.TC.{s}.n", ln_k=f"E1.TC.{s}.k", ln=f"E1.TC.{s}.share.fboot",
                   ca_k=f"E1.CA.{s}.k", ca=f"E1.CA.{s}.share.fboot")
        if section != "ALL":
            ids["crude"] = f"B1.TC.{s}.crude.fboot"
        if s in SETTINGS:
            ids["decision"] = f"F1.{s}.decision"
        missing = [i for i in ids.values() if i not in by]
        check(not missing, f"the figure row {label} needs rows the table does not have: {missing}")
        crude = by.get(ids.get("crude", ""))
        decision = by[ids["decision"]]["value"] if "decision" in ids else None
        status = crude["excl1_status"] if crude else ""
        # A difference that holds after adjusting for taxonomy is a difference before it too: "**" claims
        # the "*" criterion as well, and scripts/share_figure.jl refuses a table where it is not met.
        check(decision != 1 or status == "excludes 1",
              f"the figure row {label}: the decision holds, but the crude interval's status is '{status}', "
              f"not 'excludes 1'")
        mark = "**" if decision == 1 else ("*" if status == "excludes 1" else "")
        out.append(dict(order=order, section=section, row_label=label, setting_key=s,
                        n=by[ids["n"]]["value"], ln_k=by[ids["ln_k"]]["value"],
                        ln_share=by[ids["ln"]]["value"], ln_lo=by[ids["ln"]]["lo"], ln_hi=by[ids["ln"]]["hi"],
                        ca_k=by[ids["ca_k"]]["value"],
                        ca_share=by[ids["ca"]]["value"], ca_lo=by[ids["ca"]]["lo"], ca_hi=by[ids["ca"]]["hi"],
                        crude_or=crude["value"] if crude else None, crude_lo=crude["lo"] if crude else None,
                        crude_hi=crude["hi"] if crude else None, crude_status=status,
                        decision=decision, mark=mark, source_ids=";".join(ids.values())))
    return out


# =============================================================================================
# build and write
# =============================================================================================
def build(root, nboot=NBOOT):
    """Every row, in id-group order, and the figure table; nothing is written."""
    T = Table(nboot)
    D = load_inputs(root, T)
    carriers(T, D)
    LAD = ladder(T, D)
    GL = glmm_rows(T, D)
    shares(T, D)
    decisions(T, D, LAD, GL)
    split_rows(T, D)
    return T, figure_table(T)


def check_table(T):
    """The table's own invariants; returns the formatted table."""
    ids = [r["id"] for r in T.rows]
    dup = {i for i in ids if ids.count(i) > 1}
    check(not dup, f"ids used twice: {sorted(dup)}")
    pack = pd.DataFrame([{**r, "value": fnum(r["value"]), "lo": fnum(r["lo"]), "hi": fnum(r["hi"]),
                          **{k: fnum(r[k]) for k in MC_COLS}} for r in T.rows])[COLUMNS]
    check(((pack.lo == "") == (pack.hi == "")).all(), "a row has only one interval bound")
    check(((pack.lo == "") | (pack.interval_method != "")).all(), "an interval without an interval_method")
    is_fb = pack.interval_method == T.fboot
    check(all(((pack[c] != "") == is_fb).all() for c in MC_COLS), "Monte Carlo columns do not match the bootstrap rows")
    check(pack.excl1_status.isin(EXCL1_LEVELS).all() and ((pack.excl1_status == "n/a") | is_fb).all(),
          "an excl1_status that is not one of the four, or one on a row that is not a bootstrap row")
    check(len({d["seed"] for d in T.seeds}) == len({d["key"] for d in T.seeds}) == len(T.seeds),
          "bootstrap seeds or keys are not distinct")
    print(f"\n{len(pack)} rows; Monte Carlo columns on all {int(is_fb.sum())} bootstrap rows; excl1_status "
          f"{pack.loc[is_fb, 'excl1_status'].value_counts().to_dict()}; {len(T.seeds)} bootstrap calls, distinct seeds")
    return pack


def write_csv(df, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    df.to_csv(dest + ".part", index=False, encoding="utf-8", lineterminator="\n")
    os.replace(dest + ".part", dest)


NUMERIC_FIGURE_COLUMNS = ("n", "ln_k", "ln_share", "ln_lo", "ln_hi", "ca_k", "ca_share", "ca_lo", "ca_hi",
                          "crude_or", "crude_lo", "crude_hi", "decision")


def write_outputs(root, T, fig, figure_table=FIGURE_TABLE):
    """The results table, the seeds and the input digests under <root>/results/, and the figure
    table at `figure_table`."""
    pack = check_table(T)
    res = os.path.join(root, "results")
    write_csv(pack, os.path.join(res, "results_table.csv"))
    write_csv(pd.DataFrame(T.seeds), os.path.join(res, "bootstrap_seeds.csv"))
    with open(os.path.join(res, "inputs_sha256.txt.part"), "w", encoding="utf-8", newline="\n") as fh:
        for k in sorted(T.inputs):
            fh.write(f"{T.inputs[k]}  {k}\n")
    os.replace(os.path.join(res, "inputs_sha256.txt.part"), os.path.join(res, "inputs_sha256.txt"))
    figt = pd.DataFrame([{k: (ffull(v) if k in NUMERIC_FIGURE_COLUMNS else v) for k, v in r.items()}
                         for r in fig])[FIGURE_COLUMNS]
    write_csv(figt, figure_table)
    print("wrote results/results_table.csv, results/bootstrap_seeds.csv and results/inputs_sha256.txt under the "
          "data root, and the figure table")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    figure_table = FIGURE_TABLE
    if argv[:1] == ["--figure-table"] and len(argv) == 2:
        figure_table = os.path.abspath(argv[1])
    elif argv:
        print(__doc__)
        return 0 if argv[0] in ("-h", "--help") else 2
    root = data_root()
    print(f"results_tables.py {datetime.datetime.now().astimezone().isoformat(timespec='seconds')}; python "
          f"{platform.python_version()}, numpy {np.__version__}, scipy {scipy.__version__}, pandas {pd.__version__}")
    T, fig = build(root)
    write_outputs(root, T, fig, figure_table)
    return 0


if __name__ == "__main__":
    sys.exit(main())
