"""
lineage.py -- phylum, class, order, family and genus for every pool taxon, from the NCBI
taxonomy dump the census was resolved against.

The dump is the data set's `taxdump` input: $LNFINDER_TAXDUMP, else
<data root>/derived/taxdump (docs/DATA.md, section 5, says how to fetch it). Its four files
must match the digests docs/data_manifest.sha256 records under derived/taxdump/, and the run
stops on any difference, because the lineage the analysis used is the lineage in that dump. A
re-fetched monthly snapshot will not match (docs/DATA.md says why); --allow-other-dump runs on
it anyway and names the files that differ, and the table it writes is then a lineage from that
snapshot, not the one the analysis used.

A rank the dump does not assign is filled with a placeholder NESTED under the nearest assigned
rank above it ("<parent> [no class]"), so that every taxon sits in a complete
phylum > class > order > family > genus hierarchy and an unassigned rank never pools unrelated
taxa. The number of placeholders per rank is reported. A TaxID the dump has merged into
another is followed to the one it was merged into (dump_taxid). A taxon the dump does not hold
at all has an empty chain: every rank gets a placeholder under "Archaea", the default for a
chain with no Bacteria node, and the run lists those taxa as unresolved. The deposit's own
phylum is kept beside the dump's (deposit_phylum), and the run reports where they differ.

Usage:
  python scripts/lineage.py [--out <file>] [--manifest <file>] [--allow-other-dump]

  reads   habitat/prokaryote_taxa.csv under the data root, and the taxonomy dump
  writes  <data root>/lineage/pool_lineage.csv unless --out says otherwise:
          taxid, dump_taxid, phylum, class, order, family, genus, deposit_phylum
  --manifest  the checksum file the dump's digests are read from; default
              docs/data_manifest.sha256

Inputs resolve under the data root, $LNFINDER_DATA or dat/ in the clone (docs/DATA.md).
"""
import argparse
import collections
import csv
import hashlib
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
_NL = chr(10)

DATA_MANIFEST = os.path.join(_REPO, "docs", "data_manifest.sha256")
RANKS = ["phylum", "class", "order", "family", "genus"]
DUMP_FILES = ("delnodes.dmp", "merged.dmp", "names.dmp", "nodes.dmp")


def data_root():
    return os.path.abspath(os.environ.get("LNFINDER_DATA") or os.path.join(_REPO, "dat"))


def taxdump_dir(root):
    """$LNFINDER_TAXDUMP when it is set, else derived/taxdump under the data root."""
    return os.path.abspath(os.environ.get("LNFINDER_TAXDUMP") or os.path.join(root, "derived", "taxdump"))


def lines(path):
    """The lines of a UTF-8 text file; the file is closed when they run out."""
    with open(path, encoding="utf-8") as f:
        yield from f


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def recorded_digests(manifest):
    """The digests of the four dump files, from a sha256sum-format manifest."""
    want = {}
    for line in lines(manifest):
        if line.startswith("#") or not line.strip():
            continue
        digest, _, rel = line.rstrip("\r\n").partition("  ")
        if rel.startswith("derived/taxdump/"):
            want[rel.rsplit("/", 1)[1]] = digest
    missing = [f for f in DUMP_FILES if f not in want]
    if missing:
        raise SystemExit(f"{manifest}: no digest recorded for derived/taxdump/{', '.join(missing)}")
    return want


def differing_files(dump, want):
    return [f for f in DUMP_FILES if sha256(os.path.join(dump, f)) != want[f]]


def load_dump(dump):
    parent, rank = {}, {}
    for line in lines(os.path.join(dump, "nodes.dmp")):
        p = line.split("\t|\t")
        t = int(p[0])
        parent[t] = int(p[1])
        rank[t] = p[2]
    merged = {}
    for line in lines(os.path.join(dump, "merged.dmp")):
        p = line.split("\t|\t")
        merged[int(p[0])] = int(p[1].split("\t")[0])
    deleted = {int(line.split("\t")[0]) for line in lines(os.path.join(dump, "delnodes.dmp"))}
    return parent, rank, merged, deleted


def lineage_rows(taxa, dump, parent, rank, merged):
    """One row per pool taxon, in the pool table's order, with the placeholder counts and the
    taxa the dump does not hold."""
    need, path = set(), {}
    for r in taxa:
        t = int(r["taxid"])
        t = merged.get(t, t)
        chain = []
        while t in parent and t != 1:
            chain.append(t)
            t = parent[t]
        path[int(r["taxid"])] = chain
        need.update(chain)
    name = {}
    for line in lines(os.path.join(dump, "names.dmp")):
        p = line.split("\t|\t")
        t = int(p[0])
        if t in need and p[3].startswith("scientific name"):
            name[t] = p[1]

    rows, placeholders, unresolved = [], collections.Counter(), []
    for r in taxa:
        t = int(r["taxid"])
        chain = path[t]
        if not chain:
            unresolved.append(t)
        got = {rank[x]: name[x] for x in chain if rank[x] in RANKS}
        out = {"taxid": t, "dump_taxid": merged.get(t, t)}
        prev = "Bacteria" if any(name.get(x) == "Bacteria" for x in chain) else "Archaea"
        for k in RANKS:
            if k in got:
                out[k] = got[k]
                prev = got[k]
            else:
                out[k] = f"{prev} [no {k}]"
                placeholders[k] += 1
        out["deposit_phylum"] = r["phylum"]
        rows.append(out)
    return rows, placeholders, unresolved


def write_rows(path, rows):
    """csv module defaults, so rows end in CRLF on every system."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path + ".part", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def main(argv=None):
    ap = argparse.ArgumentParser(description="lineage of every pool taxon from the NCBI taxonomy dump")
    ap.add_argument("--out", metavar="FILE", help="default <data root>/lineage/pool_lineage.csv")
    ap.add_argument("--manifest", metavar="FILE", default=DATA_MANIFEST,
                    help="checksum file holding the dump's digests; default docs/data_manifest.sha256")
    ap.add_argument("--allow-other-dump", action="store_true",
                    help="run on a dump whose files differ from the recorded digests")
    a = ap.parse_args(argv)
    root = data_root()
    taxa_path = os.path.join(root, "habitat", "prokaryote_taxa.csv")
    if not os.path.exists(taxa_path):
        raise SystemExit(_NL.join([
            "missing input: prokaryote_taxa.csv",
            "  looked in : " + taxa_path,
            "  the layout puts it at <data root>/habitat/prokaryote_taxa.csv",
            "  set $LNFINDER_DATA to the directory holding the archived data set."]))
    dump = taxdump_dir(root)
    for f in DUMP_FILES:
        if not os.path.exists(os.path.join(dump, f)):
            raise SystemExit(_NL.join([
                "missing input: taxdump (" + f + ")",
                "  looked in : " + dump,
                "  the layout puts it at <data root>/derived/taxdump; $LNFINDER_TAXDUMP moves it.",
                "  docs/DATA.md, section 5, says how to fetch it."]))
    if not os.path.exists(a.manifest):
        raise SystemExit("missing input: the checksum manifest" + _NL + "  looked in : " + a.manifest)
    out = os.path.abspath(a.out) if a.out else os.path.join(root, "lineage", "pool_lineage.csv")

    differ = differing_files(dump, recorded_digests(a.manifest))
    if differ and not a.allow_other_dump:
        raise SystemExit(_NL.join([
            "taxdump: " + ", ".join(differ) + " differ from the recorded digests, so this is not the",
            "  dump the analysis used. --allow-other-dump runs on it anyway, and the table it writes",
            "  is then a lineage from this snapshot."]))
    if differ:
        print("taxdump: " + ", ".join(differ) + " differ from the recorded digests; running on this "
              "snapshot because --allow-other-dump was given")
    else:
        print("taxdump: all four files match the recorded digests")

    parent, rank, merged, deleted = load_dump(dump)
    with open(taxa_path, encoding="utf-8", newline="") as fh:
        taxa = list(csv.DictReader(fh))
    rows, placeholders, unresolved = lineage_rows(taxa, dump, parent, rank, merged)
    write_rows(out, rows)

    agree = sum(1 for x in rows if x["phylum"] == x["deposit_phylum"])
    print(f"pool taxa {len(rows)}; merged ids followed {sum(1 for x in rows if x['taxid'] != x['dump_taxid'])}; "
          f"deleted ids {sum(1 for x in rows if x['taxid'] in deleted)}; unresolved {unresolved}")
    print(f"phylum agrees with the deposit for {agree} of {len(rows)}")
    for x in [x for x in rows if x["phylum"] != x["deposit_phylum"]][:10]:
        print("   differs:", x["taxid"], x["phylum"], "| deposit:", x["deposit_phylum"])
    print("placeholders per rank:", dict(placeholders))
    print("distinct:", {k: len({x[k] for x in rows}) for k in RANKS})
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
