"""
aquatic_split.py -- the Aquatic habitat type split into Freshwater, Marine and unresolved.

A descriptive split, by OBT subtrees, of the usable taxa whose single habitat type is Aquatic.

For each such taxon, every OBT term of its aquatic evidence is classed from the ancestors on all
of the term's paths in obt_path_cache.csv. "Ancestor" includes the term itself (each path ends
in the term), as in the pipeline's own path matching:
  marine      an ancestor is OBT:000338 (marine environment), OBT:003105 (marine water),
              OBT:002127 (marine sediment) or OBT:001631 (marine mud);
  freshwater  otherwise, an ancestor is OBT:002455 (freshwater), OBT:002046 (freshwater
              sediment), OBT:001563 (freshwater mud) or OBT:000326 (inland water body), no
              ancestor is OBT:002592 (saline water) or OBT:002371 (brackish water), and the
              term's name, lower-cased as the pipeline matches it, holds none of the
              Hypersaline entries of CHEM_KEYWORDS;
  other       otherwise.
The aquatic evidence is the pipeline's own: the type-axis terms of the primary configuration
(distinct weighting, at most 50 distinct terms kept, generic and isolation terms removed),
restricted to the terms typed Aquatic. m and f count distinct marine and freshwater terms: the
taxon is Marine if m > f, Freshwater if f > m, and Aquatic-unresolved otherwise (ties, m = f = 0
included).

THE TYPE AXIS is a Python port of src/ModuleEnvironmentTools.jl: OBT_TYPE, GENERIC_TERMS,
parse_relations, and the type axis of aggregate_habitats under the primary configuration
(weighting :distinct, max_distinct 50, isolation :term, drop_generic true, tie rule
:mentions_fractional). Chemistry is not ported beyond the Hypersaline flag. The port is checked
on every run against the deposit's own calls. The Hypersaline lists (CHEM_KEYWORDS, CHEM_REGEX,
OBT_CHEMISTRY) are read from that file rather than typed here, and must still be the lists this
split was defined with: a change there stops the run instead of silently changing the split.

USABLE TAXA: primary configuration, in the pool, with a phylum and a habitat type that is not
an isolation source (Food/substance, Lab-medium).

CHECKS, each of which stops the run before anything is written:
  - every relations file read, and the call table and the path cache, have the digests the data
    root's MANIFEST.sha256 records;
  - the ported habitat type equals habitat_type in habitat_taxon_calls.csv for every usable taxon;
  - the ported Hypersaline flag (OBT nodes, keywords and word-boundary patterns, over the kept
    terms) gives the deposit's chemistry_flag_counts and chemistry_flags for every usable taxon;
  - the uniform scan's family carriers are exactly the taxa with a lanthanide-type hit in the
    TIGR03075 trusted band.

READING CHECKS, reported and not used: how many taxa would change subtype if the word-boundary
patterns were applied as well, if the keyword test read the term's surface forms instead of its
name, and if the terms beyond the 50-term cap were counted.

OUTPUTS, in <data root>/split unless --out says otherwise:
  taxon_split.csv             one row per usable Aquatic taxon, in the pool table's order:
                              taxid; m, f, other; subtype; m_terms, f_terms, other_terms (the
                              term ids behind the three counts); n_truncated (distinct terms the
                              cap left unexamined); chem (the taxon's chemistry flags); carrier
                              (the uniform scan's lanthanide-type family carrier call); ca (the
                              calcium-type comparator: a Calcium hit in the TIGR03075 trusted band)
  term_classes.csv            every aquatic term: its class, the classifying nodes on its paths,
                              the Hypersaline keywords and patterns in its name, and its path
  hypersaline_flag_terms.csv  every term that carries the Hypersaline flag for some usable taxon:
                              how many taxa, through which kind of node or text, and its path
  split_rows.csv              the split's own counts (group sizes, term classes, chemistry flags
                              by group, where the Hypersaline flag comes from, the reading
                              checks) as rows in the layout of the results table; only this
                              pass over the relations can produce several of them

Usage: python scripts/aquatic_split.py [--out <dir>]
  reads habitat/habitat_taxon_calls.csv, habitat/prokaryote_taxa.csv, habitat/obt_path_cache.csv,
  habitat/omnicrobe_cache/relations/<taxid>.json and MANIFEST.sha256 under the data root
  ($LNFINDER_DATA or dat/ in the clone, docs/DATA.md), and scan/uniform_scan_taxa.csv and
  scan/uniform_scan_hits.csv, which scripts/uniform_scan.py writes there.
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import re

import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
_NL = chr(10)

ENV_TOOLS = os.path.join(_REPO, "src", "ModuleEnvironmentTools.jl")
ISO = {"Food/substance", "Lab-medium"}
SPLIT = ["Freshwater", "Marine"]
UNRES = "Aquatic-unresolved"
GROUPS = SPLIT + [UNRES]
FLAGS = ["Hypersaline", "Anoxic", "Thermal", "Cold", "Alkaline"]
MARINE_NODES = {"OBT:000338": "marine environment", "OBT:003105": "marine water", "OBT:002127": "marine sediment",
                "OBT:001631": "marine mud"}
FRESH_NODES = {"OBT:002455": "freshwater", "OBT:002046": "freshwater sediment", "OBT:001563": "freshwater mud",
               "OBT:000326": "inland water body"}
SALINE_NODES = {"OBT:002592": "saline water", "OBT:002371": "brackish water"}
SEAWATER = "OBT:003105"
# The Hypersaline lists the split was defined with. They are read from
# src/ModuleEnvironmentTools.jl on every run and must equal these.
HS_KW_DEFINED = ["hypersalin", "salin", "saltern", "brine", "halite", "salt lake", "salt mine", "salt soil",
                 "salt marsh", "salt pan", "solar salt", "salt-fermented", "salt contaminated"]
HS_RE_DEFINED = [r"\bsalts?\b", r"\bhalite\b", r"\bbrine\b"]
HS_OBT_DEFINED = ["OBT:002592", "OBT:003115", "OBT:001751", "OBT:003164"]

# ---------------------------------------------------------------------------------------------
# the type axis of src/ModuleEnvironmentTools.jl, ported
# ---------------------------------------------------------------------------------------------
OBT_TYPE = [
    ("Aquatic", ["OBT:000047", "OBT:000468", "OBT:001430", "OBT:000050"]),
    ("Terrestrial", ["OBT:000158", "OBT:000428"]),
    ("Geological", ["OBT:000350"]),
    ("Atmospheric", ["OBT:000052"]),
    ("Host-plant", ["OBT:000140", "OBT:000393"]),
    ("Host-animal", ["OBT:000039", "OBT:000193"]),
    ("Host-other", ["OBT:000010", "OBT:000014"]),
    ("Agricultural", ["OBT:000004"]),
    ("Lab-medium", ["OBT:000007"]),
    ("Anthropogenic", ["OBT:000006", "OBT:000011"]),
    ("Food/substance", ["OBT:000008"]),
]
GENERIC = {"OBT:000010", "OBT:000061"}
ISOLATION = {"Food/substance", "Lab-medium"}


def habitat_type(path):
    for cat, ids in OBT_TYPE:
        if any(i in path for i in ids):
            return cat
    return "Other"


def is_generic(oid, path):
    if oid in GENERIC:
        return True
    for lineage in path.split():
        if lineage.rsplit("/", 1)[-1] in GENERIC:
            return True
    return False


def load_paths(csv_path):
    out = {}
    with open(csv_path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            out[r["obtid"]] = r["path"] or ""
    return out


def _s(x):
    if x is None:
        return ""
    return x if isinstance(x, str) else str(x)


def _term_name(v):
    if v is None:
        return ""
    if isinstance(v, str):
        return v
    if isinstance(v, dict):
        return _s(v.get("name"))
    if isinstance(v, list):
        return _term_name(v[0]) if v else ""
    return ""


def parse_items(items):
    """parse_relations: keep the items with a non-empty obtid and a usable name. Returns the raw
    items kept, so the caller can read their names and surface forms."""
    out = []
    for it in items:
        if not isinstance(it, dict) or "obtid" not in it:
            continue
        oid = _s(it.get("obtid"))
        if not oid:
            continue
        forms = [_s(f) for f in (it.get("obt_forms") or []) if _s(f)] if isinstance(it.get("obt_forms"), list) else []
        nm = _term_name(it.get("obt_object"))
        if not nm:
            nm = _term_name(it.get("obt_objects"))
        if not nm and forms:
            nm = forms[0]
        if not nm:
            continue
        out.append(it)
    return out


def aggregate_type(obtids, paths, max_distinct=50):
    """The type axis of aggregate_habitats. obtids holds one entry per relation, so mentions are
    its multiplicities. Returns habitat_type ('|'-joined when tied), the type-axis terms and the
    fine type of every term examined, among others."""
    mentions = collections.Counter(obtids)
    ranked = sorted(mentions, key=lambda o: (-mentions[o], o))
    kept, type_terms, ftype, missing = [], [], {}, 0
    for oid in ranked:
        if len(kept) >= max_distinct:
            break
        if oid not in paths:
            missing += 1
        p = paths.get(oid, "")
        ft = habitat_type(p)
        ftype[oid] = ft
        if is_generic(oid, p):
            continue
        if ft == "Lab-medium":
            continue
        kept.append(oid)
        if ft not in ISOLATION:
            type_terms.append(oid)
    prim, ment = collections.Counter(), collections.Counter()
    for oid in type_terms:
        prim[ftype[oid]] += 1
        ment[ftype[oid]] += mentions[oid]
    res = dict(n_relations=len(obtids), n_distinct=len(mentions), type_counts=dict(prim),
               type_mentions=dict(ment), missing_paths=missing, type_terms=type_terms, ftype=ftype)
    if not prim:
        res.update(habitat_type="", n_tied=0, resolved_by="none")
        return res
    top = max(prim.values())
    tied = sorted(k for k, v in prim.items() if v == top)
    by = "none"
    if len(tied) > 1:
        m = max(ment.get(k, 0) for k in tied)
        narrowed = [k for k in tied if ment.get(k, 0) == m]
        if len(narrowed) < len(tied):
            by = "mentions"
        tied = narrowed
    if len(tied) > 1:
        by = "fractional"
    res.update(habitat_type="|".join(tied), n_tied=len(tied), resolved_by=by)
    return res


# ---------------------------------------------------------------------------------------------
# the Hypersaline lists, read from the Julia source
# ---------------------------------------------------------------------------------------------
def jl_const(src, name):
    m = re.search(r"^const " + name + r" = \[\n(.*?)^\]", src, re.S | re.M)
    if m is None:
        raise SystemExit(f"src/ModuleEnvironmentTools.jl: no 'const {name} = [' block")
    return _NL.join(line.split("#", 1)[0] for line in m.group(1).splitlines())   # comments stripped


def jl_entry(block, flag):
    m = re.search(r'\("' + flag + r'",\s*\[(.*?)\]\)', block, re.S)
    if m is None:
        raise SystemExit(f"src/ModuleEnvironmentTools.jl: no {flag} entry")
    return m.group(1)


def hypersaline_lists(src):
    """(keywords, patterns, OBT nodes) of the Hypersaline flag, as the Julia source declares them."""
    kw = re.findall(r'(?<![A-Za-z])"([^"]*)"', jl_entry(jl_const(src, "CHEM_KEYWORDS"), "Hypersaline"))
    rx = re.findall(r'r"([^"]*)"', jl_entry(jl_const(src, "CHEM_REGEX"), "Hypersaline"))
    obt = re.findall(r'"(OBT:\d{6})"', jl_entry(jl_const(src, "OBT_CHEMISTRY"), "Hypersaline"))
    return kw, rx, obt


def check_lists(kw, rx, obt):
    for got, want, name in ((kw, HS_KW_DEFINED, "CHEM_KEYWORDS"), (rx, HS_RE_DEFINED, "CHEM_REGEX"),
                            (obt, HS_OBT_DEFINED, "OBT_CHEMISTRY")):
        if got != want:
            raise SystemExit(_NL.join([
                f"src/ModuleEnvironmentTools.jl: the Hypersaline entry of {name} is not the list this "
                "split was defined with",
                f"  read    : {got}",
                f"  defined : {want}"]))


# ---------------------------------------------------------------------------------------------
# the term-level rules of the split
# ---------------------------------------------------------------------------------------------
# Where a Hypersaline-bearing term gets its flag (non-exclusive; "at or below" = the node is on
# one of the term's paths).
HS_SOURCES = {
    "seawater": lambda A: SEAWATER in A,
    "other_saline_water": lambda A: "OBT:002592" in A and SEAWATER not in A,
    "saltern": lambda A: "OBT:003164" in A,
    "saline_soil": lambda A: "OBT:003115" in A,
    "saline_sediment": lambda A: "OBT:001751" in A,
    "text_only": lambda A: not (A & set(HS_OBT_DEFINED)),
}


class Rules:
    """The path cache and the Hypersaline lists, with the tests the split applies to a term."""

    def __init__(self, paths, hs_kw, hs_re, hs_obt):
        self.paths, self.hs_kw, self.hs_re, self.hs_obt = paths, hs_kw, hs_re, hs_obt
        self._anc = {}

    def kept_terms(self, obtids, max_distinct=50):
        """The walk of aggregate_type: rank distinct terms by (-mentions, id), skip generic terms
        and Lab-medium, keep until max_distinct are held. Returns the terms of both axes (kept),
        the type-axis terms, the number of terms examined and the mention counts."""
        mentions = collections.Counter(obtids)
        ranked = sorted(mentions, key=lambda o: (-mentions[o], o))
        kept, type_terms, n_examined = [], [], 0
        for oid in ranked:
            if len(kept) >= max_distinct:
                break
            n_examined += 1
            p = self.paths.get(oid, "")
            ft = habitat_type(p)
            if is_generic(oid, p):
                continue
            if ft == "Lab-medium":
                continue
            kept.append(oid)
            if ft not in ISOLATION:
                type_terms.append(oid)
        return kept, type_terms, n_examined, mentions

    def ancestors(self, oid):
        """Every id on every lineage of the term's path; each lineage must end in the term."""
        if oid not in self._anc:
            lins = self.paths[oid].split()
            if not (lins and all(lin.rsplit("/", 1)[-1] == oid for lin in lins)):
                raise SystemExit(f"obt_path_cache.csv: a path of {oid} does not end in {oid}")
            self._anc[oid] = {x for lin in lins for x in lin.split("/") if x}
        return self._anc[oid]

    def kw_hits(self, text, regex=False):
        n = text.lower()
        hit = [k for k in self.hs_kw if k in n]
        if regex:
            hit += [p for p in self.hs_re if re.search(p, n)]
        return hit

    def classify(self, oid, text, regex=False):
        A = self.ancestors(oid)
        if A & MARINE_NODES.keys():
            return "marine"
        if (A & FRESH_NODES.keys()) and not (A & SALINE_NODES.keys()) and not self.kw_hits(text, regex):
            return "freshwater"
        return "other"

    def hypersaline_term(self, oid, text):
        """The Hypersaline part of the pipeline's habitat_chemistry(path, name): OBT nodes on the
        path, then the keyword list, then the word-boundary patterns, on the lower-cased text."""
        p = self.paths.get(oid, "")
        if any(i in p for i in self.hs_obt):
            return True
        n = text.lower()
        return any(k in n for k in self.hs_kw) or any(re.search(r, n) for r in self.hs_re)


def assign(m, f):
    return "Marine" if m > f else ("Freshwater" if f > m else UNRES)


def subtype_of(classes):
    """The subtype that a taxon's term classes give."""
    classes = list(classes)
    return assign(sum(v == "marine" for v in classes), sum(v == "freshwater" for v in classes))


def parse_counts(s):
    out = {}
    for part in s.split(";"):
        if part:
            k, v = part.rsplit(":", 1)
            out[k] = int(v)
    return out


# ---------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------
def data_root():
    return os.path.abspath(os.environ.get("LNFINDER_DATA") or os.path.join(_REPO, "dat"))


def require(path, name, layout, moved_by="set $LNFINDER_DATA to the directory holding the archived data set."):
    if not os.path.exists(path):
        raise SystemExit(_NL.join([
            "missing input: " + name,
            "  looked in : " + path,
            "  the layout puts it at <data root>/" + layout,
            "  " + moved_by]))


def check(ok, message):
    if not ok:
        raise SystemExit("check failed: " + message + _NL + "nothing was written.")


def lines(path):
    """The lines of a UTF-8 text file; the file is closed when they run out."""
    with open(path, encoding="utf-8") as f:
        yield from f


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_manifest(path):
    man = {}
    for line in lines(path):
        if not line.strip():
            continue
        h, rel = line.rstrip("\r\n").split("  ", 1)
        man[rel] = h
    return man


def usable_taxa(calls_path, pool_path, scan_taxa_path, scan_hits_path):
    """The usable taxa in the pool table's order, with ht, chem, carrier and ca; and the call
    table's primary rows, indexed by taxid, for the chemistry anchor."""
    calls = pd.read_csv(calls_path, dtype=str, keep_default_na=False,
                        usecols=["config", "taxid", "in_pool", "phylum", "habitat_type", "chemistry_flags",
                                 "chemistry_flag_counts"])
    calls = calls[calls.config == "primary"].set_index("taxid")
    check(calls.index.is_unique, "habitat_taxon_calls.csv has two primary rows for one taxid")
    pool_order = pd.read_csv(pool_path, dtype=str, keep_default_na=False, usecols=["taxid"]).taxid
    d = calls[calls.in_pool.str.strip().str.lower() == "true"]
    ph, ht = d.phylum.str.strip(), d.habitat_type.str.strip()
    usable = d[(ph != "") & (ht != "") & ~ht.isin(ISO)]
    ids = [t for t in pool_order if t in usable.index]
    check(len(ids) == len(usable), "a usable taxon of the call table is not in prokaryote_taxa.csv")
    base = pd.DataFrame({"taxid": [int(t) for t in ids],
                         "ht": [usable.at[t, "habitat_type"].strip() for t in ids],
                         "chem": [usable.at[t, "chemistry_flags"].strip() for t in ids]})

    taxa = pd.read_csv(scan_taxa_path, dtype={"taxid": "int64"}, keep_default_na=False)
    car = dict(zip(taxa.taxid, taxa.carrier_uniform_family_TC.astype(int)))
    missing = [t for t in base.taxid if t not in car]
    check(not missing, f"{len(missing)} usable taxa are not in uniform_scan_taxa.csv, e.g. {missing[:3]}")
    base["carrier"] = [car[t] for t in base.taxid]
    hits = pd.read_csv(scan_hits_path, keep_default_na=False, dtype={"taxid": "int64"})
    ca_taxa = set(hits.loc[(hits.metal_call == "Calcium") & (hits.family_band == "family_TC"), "taxid"])
    ln_tc_taxa = set(hits.loc[(hits.metal_call == "Lanthanide") & (hits.family_band == "family_TC"), "taxid"])
    check((base.taxid.isin(ln_tc_taxa).astype(int) == base.carrier).all(),
          "the scan's family carriers are not the taxa with a lanthanide-type family_TC hit")
    base["ca"] = base.taxid.isin(ca_taxa).astype(int)
    return base, calls


# ---------------------------------------------------------------------------------------------
# the split
# ---------------------------------------------------------------------------------------------
def run_split(base, calls, rel_dir, man, rules):
    """One pass over the usable taxa: the anchors on the port, the Hypersaline port, and the
    classification of every Aquatic taxon. Returns the per-taxon and per-term tallies."""
    S = dict(NAMES=collections.defaultdict(set), TERM_TAXA=collections.Counter(), TAXON={}, CHEMX={},
             HS_TERM_TAXA=collections.Counter(), HS_TERM_KINDS=collections.defaultdict(set),
             HS_TERM_KW=collections.defaultdict(collections.Counter), KW_TAXA=collections.Counter(),
             n_port_ok=0, n_flag_ok=0)
    paths = rules.paths
    for r in base.itertuples(index=False):
        with open(os.path.join(rel_dir, f"{r.taxid}.json"), "rb") as fh:
            data = fh.read()
        key = f"habitat/omnicrobe_cache/relations/{r.taxid}.json"
        check(sha256_bytes(data) == man.get(key), f"{key} differs from MANIFEST.sha256")
        items = parse_items(json.loads(data.decode("utf-8")))
        obtids = [it["obtid"] for it in items]
        check(all(isinstance(o, str) for o in obtids), f"{key}: an obtid that is not a string")
        a = aggregate_type(obtids, paths)
        check(a["habitat_type"] == r.ht, f"taxon {r.taxid}: the port calls {a['habitat_type']!r}, "
              f"the deposit {r.ht!r}")
        kept, tt, n_ex, mentions = rules.kept_terms(obtids)
        check(tt == a["type_terms"], f"taxon {r.taxid}: the two walks over the terms disagree")
        label, forms = {}, collections.defaultdict(list)
        for it in items:
            oid = it["obtid"]
            fs = [_s(x) for x in (it.get("obt_forms") or []) if _s(x)] if isinstance(it.get("obt_forms"), list) else []
            nm = _term_name(it.get("obt_object")) or _term_name(it.get("obt_objects")) or (fs[0] if fs else "")
            label.setdefault(oid, nm)
            S["NAMES"][oid].add(nm)
            for x in fs:
                if x not in forms[oid]:
                    forms[oid].append(x)

        def chem_text(oid):
            return " | ".join(sorted(forms[oid])) if forms[oid] else label[oid]

        # the pipeline's Hypersaline flag, ported, against the deposit's own chemistry_flag_counts
        hs = [o for o in kept if rules.hypersaline_term(o, chem_text(o))]
        dep_n = parse_counts(calls.loc[str(r.taxid), "chemistry_flag_counts"]).get("Hypersaline", 0)
        flagged = "Hypersaline" in r.chem.split("+")
        S["n_port_ok"] += int(len(hs) == dep_n)
        S["n_flag_ok"] += int((len(hs) > 0) == flagged)
        hs_anc = [rules.ancestors(o) if paths.get(o) else set() for o in hs]
        S["CHEMX"][r.taxid] = dict(n_hs=len(hs), n_hs_sea=sum(1 for A in hs_anc if SEAWATER in A), flagged=flagged,
                                   **{k: int(any(test(A) for A in hs_anc)) for k, test in HS_SOURCES.items()})
        taxon_kw = set()
        for o, A in zip(hs, hs_anc):
            S["HS_TERM_TAXA"][o] += 1
            S["HS_TERM_KINDS"][o].update(k for k, test in HS_SOURCES.items() if test(A))
            if HS_SOURCES["text_only"](A):
                n_ = chem_text(o).lower()
                kws = [k for k in rules.hs_kw if k in n_] + [p for p in rules.hs_re if re.search(p, n_)]
                S["HS_TERM_KW"][o].update(kws)
                taxon_kw.update(kws)
        S["KW_TAXA"].update(taxon_kw)

        if r.ht != "Aquatic":
            continue
        aq = [o for o in tt if a["ftype"][o] == "Aquatic"]
        check(len(set(aq)) == len(aq) and aq, f"taxon {r.taxid}: Aquatic with no distinct aquatic term")
        cls = {o: rules.classify(o, label[o]) for o in aq}
        m_t = [o for o in aq if cls[o] == "marine"]
        f_t = [o for o in aq if cls[o] == "freshwater"]
        o_t = [o for o in aq if cls[o] == "other"]
        for o in aq:
            S["TERM_TAXA"][o] += 1
        # reading checks: patterns added; keyword test on the surface forms; no 50-term cap
        cls_re = {o: rules.classify(o, label[o], regex=True) for o in aq}
        cls_fo = {o: rules.classify(o, chem_text(o)) for o in aq}
        ranked = sorted(mentions, key=lambda o: (-mentions[o], o))
        beyond = ranked[n_ex:]                              # terms the cap left unexamined
        beyond_nopath = [o for o in beyond if o not in paths]
        aq_all = aq + [o for o in beyond if o in paths and not is_generic(o, paths[o])
                       and habitat_type(paths[o]) == "Aquatic"]
        cls_all = {o: rules.classify(o, label[o]) for o in aq_all}
        S["TAXON"][r.taxid] = dict(
            taxid=r.taxid, m=len(m_t), f=len(f_t), other=len(o_t), subtype=assign(len(m_t), len(f_t)),
            m_terms=";".join(m_t), f_terms=";".join(f_t), other_terms=";".join(o_t), n_truncated=len(mentions) - n_ex,
            chem=r.chem, carrier=int(r.carrier), ca=int(r.ca),
            _sub_re=subtype_of(cls_re.values()), _sub_fo=subtype_of(cls_fo.values()),
            _sub_all=subtype_of(cls_all.values()),
            _fo_changed=[o for o in aq if cls_fo[o] != cls[o]], _re_changed=[o for o in aq if cls_re[o] != cls[o]],
            _extra_aq=len(aq_all) - len(aq), _beyond=len(beyond), _beyond_nopath=len(beyond_nopath))
    return S


def term_table(S, rules):
    """Every aquatic term with its class, sorted marine, freshwater, other, then by taxa."""
    paths = rules.paths
    TERMS = []
    for o in sorted(S["TERM_TAXA"]):
        check(len(S["NAMES"][o]) == 1, f"{o} has more than one name, so its class would not be a property "
              "of the term")
        check(o in paths, f"{o} has no cached path")
        A = rules.ancestors(o)
        nm = next(iter(S["NAMES"][o]))
        TERMS.append(dict(obtid=o, name=nm, cls=rules.classify(o, nm), n_taxa=S["TERM_TAXA"][o],
                          marine_nodes=";".join(sorted(A & MARINE_NODES.keys())),
                          freshwater_nodes=";".join(sorted(A & FRESH_NODES.keys())),
                          saline_brackish_nodes=";".join(sorted(A & SALINE_NODES.keys())),
                          hypersaline_keywords_in_name=";".join(rules.kw_hits(nm)),
                          hypersaline_patterns_in_name=";".join(p for p in rules.hs_re if re.search(p, nm.lower())),
                          seawater=int(SEAWATER in A), path=paths[o]))
    terms = pd.DataFrame(TERMS)
    terms["cls_order"] = terms.cls.map({"marine": 0, "freshwater": 1, "other": 2})
    return terms.sort_values(["cls_order", "n_taxa", "obtid"], ascending=[True, False, True]).drop(columns="cls_order")


def taxon_table(S):
    return pd.DataFrame([{k: v for k, v in d.items() if not k.startswith("_")} for d in S["TAXON"].values()])


def hypersaline_term_table(S, rules):
    hft = pd.DataFrame([dict(obtid=o, names=";".join(sorted(S["NAMES"][o])), n_flagged_taxa=n,
                             kinds=";".join(k for k in HS_SOURCES if k in S["HS_TERM_KINDS"][o]),
                             text_fallback_matches=";".join(f"{k}:{c}" for k, c in S["HS_TERM_KW"][o].most_common()),
                             path=rules.paths.get(o, "")) for o, n in S["HS_TERM_TAXA"].items()],
                       columns=["obtid", "names", "n_flagged_taxa", "kinds", "text_fallback_matches", "path"])
    return hft.sort_values(["n_flagged_taxa", "obtid"], ascending=[False, True])


def write_csv(df, path):
    df.to_csv(path + ".part", index=False, encoding="utf-8", lineterminator="\n")
    os.replace(path + ".part", path)


def summarise(base, S, tx, terms, rules):
    """Every count the run reports and split_rows.csv carries, computed once."""
    T = list(S["TAXON"].values())
    aq_terms = sorted(S["TERM_TAXA"])
    fw_cand = terms[(terms.freshwater_nodes != "") & (terms.marine_nodes == "")]
    b = base.merge(tx[["taxid", "subtype"]], on="taxid", how="left")
    b["subtype"] = b.subtype.fillna("")
    b["group"] = np.where(b.ht == "Aquatic", b.subtype,
                          np.where(b.ht.str.contains("|", regex=False), "habitat tie", b.ht))
    hsmask = b.chem.map(lambda c: "Hypersaline" in c.split("+"))
    cx = pd.DataFrame([dict(taxid=t, **v) for t, v in S["CHEMX"].items()]).merge(b[["taxid", "group"]], on="taxid")
    fl = cx[cx.flagged]
    check(len(fl) == int(hsmask.sum()) and (fl.n_hs > 0).all(), "the ported flag and chemistry_flags disagree")
    flagtab = {}
    for g in GROUPS:
        sub = b[b.group == g]
        for flg in FLAGS:
            flagtab[(g, flg)] = (int(sub.chem.map(lambda c: flg in c.split("+")).sum()), len(sub))
    return dict(
        n_usable=len(base), n_aquatic=len(tx), n_terms=len(terms), cnt=tx.subtype.value_counts().to_dict(),
        tc_n=terms.cls.value_counts().to_dict(),
        unres_tie=int(((tx.subtype == UNRES) & (tx.m > 0)).sum()),
        unres_none=int(((tx.subtype == UNRES) & (tx.m == 0)).sum()),
        fw_cand=len(fw_cand), moved_sal=list(fw_cand[fw_cand.saline_brackish_nodes != ""]["name"]),
        moved_kw=list(fw_cand[(fw_cand.saline_brackish_nodes == "")
                              & (fw_cand.hypersaline_keywords_in_name != "")]["name"]),
        regex_terms=[o for o in aq_terms if rules.classify(o, next(iter(S["NAMES"][o])), regex=True)
                     != rules.classify(o, next(iter(S["NAMES"][o])))],
        regex_taxa=sum(d["_sub_re"] != d["subtype"] for d in T),
        forms_pairs=sum(len(d["_fo_changed"]) for d in T),
        forms_taxa=sum(d["_sub_fo"] != d["subtype"] for d in T),
        forms_moves=dict(collections.Counter((d["subtype"], d["_sub_fo"]) for d in T if d["_sub_fo"] != d["subtype"])),
        trunc_taxa=sum(d["n_truncated"] > 0 for d in T), beyond_terms=sum(d["_beyond"] for d in T),
        beyond_nopath=sum(d["_beyond_nopath"] for d in T), extra_aq_taxa=sum(d["_extra_aq"] > 0 for d in T),
        uncapped_taxa=sum(d["_sub_all"] != d["subtype"] for d in T),
        node_use={nid: (nm, int(sum(nid in rules.ancestors(o) for o in aq_terms)), S["TERM_TAXA"].get(nid, 0),
                        habitat_type(rules.paths[nid]) if nid in rules.paths else "not in obt_path_cache")
                  for nid, nm in {**MARINE_NODES, **FRESH_NODES, **SALINE_NODES}.items()},
        flagtab=flagtab, n_hs=int(hsmask.sum()), hs_by=b[hsmask].group.value_counts().to_dict(),
        sea_only=int((fl.n_hs_sea == fl.n_hs).sum()),
        sea_some=int(((fl.n_hs_sea > 0) & (fl.n_hs_sea < fl.n_hs)).sum()),
        sea_none=int((fl.n_hs_sea == 0).sum()),
        sea_only_by=fl[fl.n_hs_sea == fl.n_hs].group.value_counts().to_dict(),
        hs_src={k: int(fl[k].sum()) for k in HS_SOURCES}, n_port_ok=S["n_port_ok"], n_flag_ok=S["n_flag_ok"],
        hs_obt=rules.hs_obt)


def report(Z):
    print(f"port of the Hypersaline flag: per-taxon count of Hypersaline-bearing terms equals the deposit's "
          f"chemistry_flag_counts for {Z['n_port_ok']} of {Z['n_usable']} usable taxa; flag equals chemistry_flags "
          f"for {Z['n_flag_ok']}")
    print(f"relations files: {Z['n_usable']} read, each equal to MANIFEST.sha256")
    print(f"distinct aquatic terms {Z['n_terms']}: {Z['tc_n']}")
    print(f"freshwater-node terms with no marine node: {Z['fw_cand']}; to other by a saline/brackish ancestor: "
          f"{len(Z['moved_sal'])} ({', '.join(Z['moved_sal'])}); by a keyword in the name: {len(Z['moved_kw'])} "
          f"({', '.join(Z['moved_kw'])})")
    print(f"taxa: {Z['cnt']}; unresolved = ties m = f > 0: {Z['unres_tie']}, m = f = 0: {Z['unres_none']}")
    print(f"reading checks: patterns added -> {len(Z['regex_terms'])} terms, {Z['regex_taxa']} taxa change; keyword "
          f"test on surface forms -> {Z['forms_pairs']} taxon-term pairs, {Z['forms_taxa']} taxa change "
          f"{Z['forms_moves']}; cap: {Z['trunc_taxa']} taxa truncated ({Z['beyond_terms']} terms beyond it, "
          f"{Z['beyond_nopath']} of them with no cached path), {Z['extra_aq_taxa']} with aquatic terms beyond it, "
          f"{Z['uncapped_taxa']} change without the cap")
    for nid, (nm, n_terms, self_taxa, typed) in Z["node_use"].items():
        print(f"  node {nid} {nm:20s} terms below or at it {n_terms:3d}; itself a term in {self_taxa:4d} taxa; "
              f"typed {typed}")
    print(_NL + "chemistry flags by group")
    for g in GROUPS:
        print(f"  {g:19s} n {Z['cnt'].get(g, 0):4d}  " +
              "  ".join(f"{flg} {Z['flagtab'][(g, flg)][0]}" for flg in FLAGS))
    print(f"Hypersaline-flagged usable taxa {Z['n_hs']}: by group {Z['hs_by']}")
    print(f"  flag only from terms under {SEAWATER} (marine water): {Z['sea_only']} {Z['sea_only_by']}; from such "
          f"terms and others: {Z['sea_some']}; from no such term: {Z['sea_none']}")
    print(f"  flagged taxa with >= 1 Hypersaline-bearing term of each source (non-exclusive): {Z['hs_src']}")


ROW_COLUMNS = ["id", "quantity", "value", "lo", "hi", "unit_or_scale", "interval_method", "rule", "setting",
               "source_file", "definition", "lo_mc_lo", "lo_mc_hi", "hi_mc_lo", "hi_mc_hi", "excl1_status"]
HS_SOURCE_DEF = {
    "seawater": "at or below OBT:003105 (marine water)",
    "other_saline_water": "at or below OBT:002592 (saline water) but not below OBT:003105 (saline lakes, "
                          "hypersaline water)",
    "saltern": "at or below OBT:003164 (saltern)",
    "saline_soil": "at or below OBT:003115 (salt contaminated soil)",
    "saline_sediment": "at or below OBT:001751 (saline sediment)",
    "text_only": "with none of the four Hypersaline nodes on its path (flag from the keyword or pattern "
                 "fallback on the surface forms)",
}


def split_rows(Z):
    """The split's own counts as rows in the layout of the results table, so they can be read
    beside its other rows, under ids of their own group, S1. Every value is a count of taxa or
    terms; no interval applies."""
    rows = []
    src_calls, src_rel = "habitat/habitat_taxon_calls.csv", "habitat/omnicrobe_cache/relations/<taxid>.json"
    src_dep = f"{src_rel}; habitat/obt_path_cache.csv"
    src_pub, src_split = "src/ModuleEnvironmentTools.jl", "split/taxon_split.csv"

    def add(id_, quantity, value, setting="", src="", definition="", unit="taxa"):
        rows.append(dict(id=id_, quantity=quantity, value=str(int(value)), lo="", hi="", unit_or_scale=unit,
                         interval_method="", rule="", setting=setting, source_file=src, definition=definition,
                         lo_mc_lo="", lo_mc_hi="", hi_mc_lo="", hi_mc_hi="", excl1_status="n/a"))

    def share(k, n):
        return f"{k} of {n} ({100 * k / n:.1f}%)"

    for g in GROUPS:
        dfn = {"Freshwater": "f > m", "Marine": "m > f", UNRES: "m = f, including m = f = 0"}[g]
        add(f"S1.{g}.taxa", f"usable Aquatic taxa assigned {g}", Z["cnt"].get(g, 0), setting=g,
            src=f"{src_calls}; {src_dep}; {src_pub}; {src_split}",
            definition=f"Usable taxa whose single habitat type is Aquatic ({Z['n_aquatic']:,}), assigned {g} by "
                       f"the split ({dfn}; m and f count distinct marine and freshwater terms in the pipeline's "
                       f"own aquatic evidence). Descriptive.")
    add(f"S1.{UNRES}.tie", "Aquatic-unresolved taxa with a tie m = f > 0", Z["unres_tie"], setting=UNRES,
        src=src_split, definition=f"Part of S1.{UNRES}.taxa.")
    add(f"S1.{UNRES}.no_marine_or_freshwater_term", "Aquatic-unresolved taxa with m = f = 0", Z["unres_none"],
        setting=UNRES, src=src_split, definition=f"Part of S1.{UNRES}.taxa: only 'other aquatic' terms.")
    for c in ["marine", "freshwater", "other"]:
        add(f"S1.terms.{c}", f"distinct aquatic OBT terms classified {c}", Z["tc_n"].get(c, 0), unit="OBT terms",
            src=f"{src_dep}; {src_pub}; split/term_classes.csv",
            definition=f"Over the aquatic evidence of the {Z['n_aquatic']:,} usable Aquatic taxa ({Z['n_terms']} "
                       f"distinct terms in all).")
    for g in GROUPS:
        for flg in FLAGS:
            k, n = Z["flagtab"][(g, flg)]
            add(f"S1.{g}.flag.{flg}", f"{g} taxa carrying the {flg} chemistry flag", k, setting=g,
                src=f"{src_calls}; {src_split}",
                definition=f"{share(k, n)}. Flag as in chemistry_flags. The pipeline sets the Hypersaline flag "
                           f"from four OBT nodes, among them OBT:002592 (saline water), under which OBT:003105 "
                           f"(marine water) sits, and from a keyword and pattern fallback on the term's text, so "
                           f"it includes seawater.")
    n_hs = Z["n_hs"]
    add("S1.Hypersaline.taxa", "usable taxa carrying the Hypersaline flag", n_hs, setting="Hypersaline",
        src=src_calls, definition="The usable taxa of the Hypersaline setting.")
    for g, k in sorted(Z["hs_by"].items(), key=lambda kv: (-kv[1], kv[0])):
        add(f"S1.Hypersaline.by_group.{g}", f"Hypersaline-flagged taxa in habitat group {g}", int(k),
            setting="Hypersaline", src=f"{src_calls}; {src_split}",
            definition=f"{share(int(k), n_hs)}. Group: the split's subtype for Aquatic taxa, the single habitat "
                       f"type otherwise, 'habitat tie' for ties.")
    add("S1.Hypersaline.port_anchor", "usable taxa whose ported Hypersaline term count equals the deposit's",
        Z["n_port_ok"], setting="Hypersaline", src=f"{src_dep}; {src_calls}; {src_pub}",
        definition=f"Of {Z['n_usable']}. Port of habitat_chemistry's Hypersaline rule (OBT nodes "
                   f"{', '.join(Z['hs_obt'])}; keywords and word-boundary patterns on the lower-cased surface forms, "
                   f"the primary configuration's chem_text) over the kept terms; compared with chemistry_flag_counts "
                   f"(config primary).")
    by = "; ".join(f"{g} {k}" for g, k in sorted(Z["sea_only_by"].items(), key=lambda kv: (-kv[1], kv[0])))
    for key, val, what in (
            ("seawater_terms_only", Z["sea_only"],
             "whose every Hypersaline-bearing term lies at or below OBT:003105 (marine water)"),
            ("seawater_and_other_terms", Z["sea_some"],
             "with Hypersaline-bearing terms both at or below OBT:003105 and elsewhere"),
            ("no_seawater_term", Z["sea_none"], "with no Hypersaline-bearing term at or below OBT:003105")):
        add(f"S1.Hypersaline.{key}", f"Hypersaline-flagged taxa {what}", val, setting="Hypersaline",
            src=f"{src_dep}; {src_pub}; {src_calls}",
            definition=f"{share(val, n_hs)}, from the ported flag (S1.Hypersaline.port_anchor)."
                       + (f" By group: {by}." if key == "seawater_terms_only" else ""))
    for key, val in Z["hs_src"].items():
        add(f"S1.Hypersaline.source.{key}",
            f"Hypersaline-flagged taxa with >= 1 flag-bearing term {HS_SOURCE_DEF[key]}",
            val, setting="Hypersaline", src=f"{src_dep}; {src_pub}; {src_calls}",
            definition=f"{share(val, n_hs)}. Non-exclusive: a taxon with terms of several kinds counts under each. "
                       f"From the ported flag (S1.Hypersaline.port_anchor).")
    for key, val, what in (
            ("regex_changes_taxa", Z["regex_taxa"], "taxa whose subtype changes if the pipeline's word-boundary "
             "Hypersaline patterns (CHEM_REGEX) are applied as well as the keyword list"),
            ("forms_changes_taxa", Z["forms_taxa"], "taxa whose subtype changes if the keyword test reads the term's "
             "surface forms (the pipeline's chemistry text) instead of its name"),
            ("truncated_taxa", Z["trunc_taxa"], "Aquatic taxa whose evidence the 50-term cap truncates"),
            ("uncapped_changes_taxa", Z["uncapped_taxa"], "taxa whose subtype changes if aquatic terms beyond the "
             "50-term cap are counted")):
        add(f"S1.check.{key}", what, val, src=f"{src_dep}; {src_pub}",
            definition="Reading check of the split's rule; no statistic is computed on the alternative.")
    return pd.DataFrame(rows, columns=ROW_COLUMNS)


def main(argv=None):
    ap = argparse.ArgumentParser(description="the Aquatic habitat type split into Freshwater, Marine and unresolved")
    ap.add_argument("--out", metavar="DIR", help="where the tables go; default <data root>/split")
    a = ap.parse_args(argv)
    root = data_root()
    calls_path = os.path.join(root, "habitat", "habitat_taxon_calls.csv")
    pool_path = os.path.join(root, "habitat", "prokaryote_taxa.csv")
    opc = os.path.join(root, "habitat", "obt_path_cache.csv")
    rel_dir = os.path.join(root, "habitat", "omnicrobe_cache", "relations")
    man_path = os.path.join(root, "MANIFEST.sha256")
    scan_taxa = os.path.join(root, "scan", "uniform_scan_taxa.csv")
    scan_hits = os.path.join(root, "scan", "uniform_scan_hits.csv")
    for path, name, layout in ((calls_path, "habitat_taxon_calls.csv", "habitat/habitat_taxon_calls.csv"),
                               (pool_path, "prokaryote_taxa.csv", "habitat/prokaryote_taxa.csv"),
                               (opc, "obt_path_cache.csv", "habitat/obt_path_cache.csv"),
                               (rel_dir, "the stored relations", "habitat/omnicrobe_cache/relations"),
                               (man_path, "MANIFEST.sha256", "MANIFEST.sha256")):
        require(path, name, layout)
    for path, name in ((scan_taxa, "uniform_scan_taxa.csv"), (scan_hits, "uniform_scan_hits.csv")):
        require(path, name, "scan/" + name, "scripts/uniform_scan.py writes it there.")
    out = os.path.abspath(a.out) if a.out else os.path.join(root, "split")

    kw, rx, obt = hypersaline_lists("".join(lines(ENV_TOOLS)))
    check_lists(kw, rx, obt)
    print(f"Hypersaline keywords (CHEM_KEYWORDS) {kw}")
    print(f"  Hypersaline OBT nodes (OBT_CHEMISTRY) {obt}; Hypersaline patterns (CHEM_REGEX) {rx}")

    man = read_manifest(man_path)
    for path, key in ((opc, "habitat/obt_path_cache.csv"), (calls_path, "habitat/habitat_taxon_calls.csv")):
        check(sha256_file(path) == man.get(key), f"{key} differs from MANIFEST.sha256")
    base, calls = usable_taxa(calls_path, pool_path, scan_taxa, scan_hits)
    absent = [t for t in base.taxid if not os.path.exists(os.path.join(rel_dir, f"{t}.json"))]
    check(not absent, f"{len(absent)} usable taxa have no stored relations file, e.g. {absent[:3]}")
    print(f"usable taxa {len(base)}; primary carriers {int(base.carrier.sum())}; "
          f"calcium-type family carriers {int(base.ca.sum())}")

    rules = Rules(load_paths(opc), kw, rx, obt)
    S = run_split(base, calls, rel_dir, man, rules)
    check(S["n_port_ok"] == len(base) and S["n_flag_ok"] == len(base),
          f"the ported Hypersaline flag matches the deposit for {S['n_port_ok']} (counts) and {S['n_flag_ok']} "
          f"(flags) of {len(base)} usable taxa")
    tx, terms = taxon_table(S), term_table(S, rules)
    hft = hypersaline_term_table(S, rules)
    Z = summarise(base, S, tx, terms, rules)
    report(Z)
    rows = split_rows(Z)

    os.makedirs(out, exist_ok=True)
    write_csv(tx, os.path.join(out, "taxon_split.csv"))
    write_csv(terms.rename(columns={"cls": "class"}), os.path.join(out, "term_classes.csv"))
    write_csv(hft, os.path.join(out, "hypersaline_flag_terms.csv"))
    write_csv(rows, os.path.join(out, "split_rows.csv"))
    print(_NL + f"wrote taxon_split.csv ({len(tx)} taxa), term_classes.csv ({len(terms)} terms), "
          f"hypersaline_flag_terms.csv ({len(hft)} terms), split_rows.csv ({len(rows)} rows) in {out}")


if __name__ == "__main__":
    main()
