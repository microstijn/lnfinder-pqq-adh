"""
fixed_effects.py -- fixed-effect logistic checks of the GLMM's between-lineage term.

WHAT THEY CHECK. The decomposed GLMM (scripts/lineage_glmm.jl) splits a setting's exposure
x into a within-genus part (w = x - genus mean), a between-genera part (bg = genus mean -
family mean) and a family-level part (bf = family mean, the share of the family's taxa in
the setting). bf carries every difference between lineages from the family upwards. Before
a setting is said to hold after adjusting for taxonomy, that contrast is estimated here in
two other ways, each by logistic regression with fixed effects and standard errors
clustered on family:

  order fixed effects   the orders that hold both carriers and non-carriers, a dummy per
                        order: bf then compares families within their own order;
  joint habitat model   phylum fixed effects, with the three components (w, bg, bf) of two
                        habitat settings entered together and every habitat tie dropped, and
                        each setting's bf read from it, so that one setting's term is not the
                        mirror image of another's depletion.

The other specifications written beside them (no fixed effects; phylum fixed effects; the
family share split into family-minus-order, order-minus-class and class-minus-phylum parts)
show what bf mixes. None of these models is the GLMM, and none gives an effect size to
quote: scripts/results_tables.py reads only whether an interval excludes 1. A fixed-effect
group whose taxa are all carriers or all non-carriers is perfectly predicted and is
dropped from its model before fitting, so `n` is the number of taxa a model actually used.

Input   <data root>/model/uniform_family_TC/analysis_rows.csv   (lineage_glmm.jl cheap)
Output  <data root>/model/fixed_effects.csv, one row per model term

The data root is $LNFINDER_DATA, else dat/ in the clone.

The estimates are written at full float precision. They come from Newton-Raphson and matrix
products through the BLAS library numpy runs on, so their last digits can differ between BLAS
builds; scripts/results_tables.py reads only whether an interval excludes 1.

Run:    python scripts/fixed_effects.py     (takes no options; -h or --help prints this text)
"""
import os
import sys

import numpy as np
import pandas as pd

RULE = "uniform_family_TC"
HAB = ["Host-plant", "Terrestrial", "Aquatic", "Anthropogenic", "Host-animal"]
# Intervals are exp(beta -/+ 1.96 SE); the decision rule reads them at this multiplier.
Z_FE = 1.96
# The settings the single-setting specifications are fitted for, in output order.
SETTINGS = ["Terrestrial", "Host-plant", "Host-animal", "Aquatic"]
# The joint models: (label, the settings whose components enter, in design order).
JOINT = [("Terrestrial alone", ["Terrestrial"]),
         ("Host-animal alone", ["Host-animal"]),
         ("Terrestrial + Host-animal together", ["Terrestrial", "Host-animal"]),
         ("Host-plant + Host-animal together", ["Host-plant", "Host-animal"])]
COLUMNS = ["analysis", "settings", "taxa", "fixed_effects", "terms", "n", "fe_groups",
           "family_clusters", "term", "beta", "se", "se_model", "or", "lo", "hi"]
_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)


def data_root(env=None):
    """$LNFINDER_DATA when it is set to something, else dat/ in the clone; always absolute."""
    v = (os.environ if env is None else env).get("LNFINDER_DATA", "").strip()
    return os.path.abspath(v) if v else os.path.join(_REPO, "dat")


def load(path):
    return pd.read_csv(path, keep_default_na=False, dtype={"ht": str, "chem": str})


def frame(d, setting):
    """The setting's frame with the exposure and its components.

    Habitat ties that name the setting are dropped; a chemistry flag keeps every taxon. x is
    the exposure, y the carrier call; w, bg and bf are the GLMM's three components, and xo,
    xc and xp the order, class and phylum means of x."""
    if setting in HAB:
        tie = d.ht.apply(lambda h: ("|" in h) and (setting in h.split("|")))
        df = d[~tie].copy()
        df["x"] = (df.ht == setting).astype(float)
    else:
        df = d.copy()
        df["x"] = df.chem.apply(lambda c: float(setting in c.split("+")))
    df["y"] = df.carrier.astype(float)
    gm = df.groupby("G").x.transform("mean"); fm = df.groupby("F").x.transform("mean")
    df["xg"] = gm; df["xf"] = fm
    df["w"] = df.x - gm; df["bg"] = gm - fm; df["bf"] = fm
    for lv in ["O", "C", "P"]:
        df["x" + lv.lower()] = df.groupby(lv).x.transform("mean")
    return df


def logit_fe(y, X, groups, cluster, maxit=100):
    """Logistic regression with a dummy per fixed-effect group, by Newton-Raphson.

    Only groups with both outcomes are kept: the others are perfectly predicted and have no
    finite estimate. Standard errors are cluster-robust by `cluster` (CR0 with the G/(G-1)
    small-sample factor), and the model-based ones are returned beside them.

    Returns (beta, se_robust, se_model, groups_kept, n, clusters) for the columns of X."""
    df = pd.DataFrame(X.copy()); df["y"] = y; df["g"] = groups; df["cl"] = cluster
    gm = df.groupby("g").y.agg(["min", "max"])
    keepg = gm.index[(gm["min"] == 0) & (gm["max"] == 1)]
    df = df[df.g.isin(keepg)].reset_index(drop=True)
    D = pd.get_dummies(df.g, drop_first=False).astype(float).values
    Xc = df[list(X.columns)].values
    Z = np.hstack([Xc, D])
    yv = df.y.values
    beta = np.zeros(Z.shape[1])
    for _ in range(maxit):
        eta = Z @ beta; prob = 1 / (1 + np.exp(-eta)); W = prob * (1 - prob)
        H = Z.T @ (Z * W[:, None]); gr = Z.T @ (yv - prob)
        step = np.linalg.solve(H + 1e-10 * np.eye(len(beta)), gr)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    eta = Z @ beta; prob = 1 / (1 + np.exp(-eta)); W = prob * (1 - prob)
    H = Z.T @ (Z * W[:, None]); Hinv = np.linalg.inv(H)
    sc = Z * (yv - prob)[:, None]
    S = pd.DataFrame(sc).groupby(df.cl.values).sum().values
    G = S.shape[0]; n = len(yv)
    meat = S.T @ S * (G / (G - 1))
    V = Hinv @ meat @ Hinv
    k0 = Xc.shape[1]
    se_rob = np.sqrt(np.diag(V)[:k0]); se_mod = np.sqrt(np.diag(Hinv)[:k0])
    return beta[:k0], se_rob, se_mod, len(keepg), n, G


def informative_orders(df):
    """The taxa of the orders that hold both carriers and non-carriers."""
    om = df.groupby("O").y.agg(["min", "max"])
    keep = om.index[(om["min"] == 0) & (om["max"] == 1)]
    return df[df.O.isin(keep)]


def term_rows(meta, cols, fit):
    b, se, sem, ng, n, G = fit
    return [dict(meta, terms="+".join(cols), n=n, fe_groups=ng, family_clusters=G, term=c,
                 beta=float(bi), se=float(si), se_model=float(mi), **{"or": float(np.exp(bi))},
                 lo=float(np.exp(bi - Z_FE * si)), hi=float(np.exp(bi + Z_FE * si)))
            for c, bi, si, mi in zip(cols, b, se, sem)]


def setting_rows(d, setting):
    """The five single-setting specifications, on the setting's frame."""
    df = frame(d, setting)
    df["fo"] = df.xf - df.xo; df["oc"] = df.xo - df.xc; df["cp"] = df.xc - df.xp
    out = []
    for cols, fe in ((["w", "bg", "bf"], None), (["w", "bg", "bf"], "P"), (["w", "bg", "fo", "oc", "cp"], "P")):
        X = df[cols].reset_index(drop=True)
        grp = df[fe].values if fe else np.zeros(len(df))
        meta = dict(analysis="setting frame", settings=setting, taxa="all",
                    fixed_effects={None: "none", "P": "phylum"}[fe])
        out += term_rows(meta, cols, logit_fe(df.y.values, X, grp, df.F.values))
    sub = informative_orders(df).reset_index(drop=True)
    for fe in ("P", "O"):
        cols = ["w", "bg", "bf"]
        meta = dict(analysis="setting frame", settings=setting, taxa="informative orders",
                    fixed_effects={"P": "phylum", "O": "order"}[fe])
        out += term_rows(meta, cols, logit_fe(sub.y.values, sub[cols], sub[fe].values, sub.F.values))
    return out


def joint_rows(d):
    """Single and joint habitat models on the taxa with no habitat tie.

    Each setting's components are named <component>:<setting>, for instance bf:Host-animal,
    and are computed over the tie-free taxa before any subset is taken."""
    d = d[~d.ht.str.contains("|", regex=False)].copy()
    for s in ("Terrestrial", "Host-animal", "Host-plant"):
        d["x:" + s] = (d.ht == s).astype(float)
        gm = d.groupby("G")["x:" + s].transform("mean"); fm = d.groupby("F")["x:" + s].transform("mean")
        d["w:" + s] = d["x:" + s] - gm; d["bg:" + s] = gm - fm; d["bf:" + s] = fm
    d["y"] = d.carrier.astype(float)
    out = []
    for _, settings in JOINT:
        cols = [f"{c}:{s}" for s in settings for c in ("w", "bg", "bf")]
        for fe in ("P", "O"):
            sub = d if fe == "P" else informative_orders(d)
            meta = dict(analysis="no habitat ties", settings="+".join(settings),
                        taxa="all" if fe == "P" else "informative orders",
                        fixed_effects={"P": "phylum", "O": "order"}[fe])
            out += term_rows(meta, cols, logit_fe(sub.y.values, sub[cols].reset_index(drop=True),
                                                  sub[fe].values, sub.F.values))
    return out


def compute(d):
    rows = []
    for s in SETTINGS:
        rows += setting_rows(d, s)
    rows += joint_rows(d)
    return pd.DataFrame(rows)[COLUMNS]


def main(argv=None):
    # The step takes no options, so any argument is either a request for help or a mistake; neither
    # may run the fit and overwrite the table.
    argv = sys.argv[1:] if argv is None else argv
    if argv:
        print(__doc__)
        return 0 if argv[0] in ("-h", "--help") else 2
    root = data_root()
    src = os.path.join(root, "model", RULE, "analysis_rows.csv")
    if not os.path.isfile(src):
        raise SystemExit("\n".join([
            "missing input: analysis_rows.csv of the primary rule",
            "  looked in : " + src,
            "  scripts/lineage_glmm.jl cheap writes it under <data root>/model/" + RULE + "/",
            "  set $LNFINDER_DATA to the data root that holds it."]))
    out = compute(load(src))
    dest = os.path.join(root, "model", "fixed_effects.csv")
    out.to_csv(dest + ".part", index=False, encoding="utf-8", lineterminator="\n")
    os.replace(dest + ".part", dest)
    print(f"wrote {len(out)} model terms to <data root>/model/fixed_effects.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
