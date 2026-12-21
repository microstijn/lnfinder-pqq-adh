"""
uniform_scan.py -- one carrier measurement for every sampled genome, with a family check.

WHY. In the deposited tables a pool taxon's carrier call comes from one of two measurements.
A taxon the census registered is called from the census's 90%-identity centroids; any other
pool taxon is called by the targeted scan of scripts/background_pqq_scan.jl. A pool taxon
that is in the census through some other centroid, but whose own lanthanide-type enzyme sits
inside a congener's cluster, was never scanned, and counted as a non-carrier. This step runs
the scan's route over all 6,000 pool taxa instead, so every taxon is measured the same way:

  candidates  UniProtKB entries in IPR011047 or IPR017512 under the taxon's exact TaxID, from
              the scan's release-2026_03 downloads (scan/pool_candidates.fasta and .tsv)
  hits        the census profile, full-sequence score at or above the scan's calibrated
              threshold (habitat/background_scan/threshold.txt)
  metal call  Asp-x-Asp (lanthanide type) or Asp-x-[ATS] (calcium type) at the calibrated
              model column, read exactly as the scan reads it
  family      NCBIfam TIGR03075 (the methanol/ethanol family, the model behind IPR017512) and
              TIGR03074 (membrane glucose/quinate/shikimate dehydrogenase), with the trusted
              and noise cutoffs read from the model files

An Asp-x-Asp hit is not yet a carrier: the census profile also scores members of neighbouring
PQQ-dependent families above the threshold, glucose dehydrogenases among them. So every hit
gets a family band, and a taxon is a carrier under the primary rule (carrier_uniform_family_TC)
when one of its Asp-x-Asp hits scores at or above the TIGR03075 trusted cutoff:

  family_TC       TIGR03075 score at or above its trusted cutoff
  glucoseDH_like  otherwise, TIGR03074 scores higher than TIGR03075
  family_NC       otherwise, TIGR03075 at or above its noise cutoff
  weak            the rest

ANCHORS, checked before any output is written; the run stops if one fails:
  A1  candidates of the scan's frame taxa = the scan's own candidates.fasta, exactly
  A2  hits of the frame taxa = the scan's hits, same accessions, bit scores within 0.05
  A3  calibrated active-site column = the column in the scan's threshold.txt
  A4  per-taxon metal classes of the frame taxa = hit_classes in background_pqq_scan.csv
A1 and A2 need two of the scan's working files that the archive does not carry
(candidates.fasta and candidates.tblout); each runs when its file is present and is reported
as not run otherwise. A3 and A4 always run.

THE FAMILY MODELS are fetched from the InterPro API at run time rather than shipped here,
because their redistribution terms are not settled. Each is checked against the SHA-256 of
the copy the analysis used (TIGR03075.1 and TIGR03074.1, HMMER3/f files dated November 2018),
and the run stops on any difference. The scan's Ln/Ca reference pair is read from the scan's
directory, where the archived data set carries it as refs.fasta, otherwise fetched from
UniProt, and checked against the digest docs/data_manifest.sha256 records for refs.fasta.

HMMER runs through WSL on Windows and directly elsewhere, as in background_pqq_scan.jl. The run
record names the version hmmsearch reports; the archived tables were made, and reproduced byte
for byte, with HMMER 3.4 (Aug 2023).

Usage:
  python scripts/uniform_scan.py --from-downloads <dir> [--out <dir>]
      builds scan/pool_candidates.fasta and scan/pool_candidates.tsv from the scan's bulk
      downloads (<dir> holds family_tsv/, family_fasta/, ipr017512_tsv/, ipr017512_fasta/)
  python scripts/uniform_scan.py [--downloads <dir>] [--work <dir>] [--out <dir>]
      the scan; writes uniform_scan_hits.csv, uniform_scan_taxa.csv, uniform_scan_record.txt

  --out        where the outputs go; default <data root>/scan
  --downloads  the scan's own directory, for refs.fasta and the A1/A2 files;
               default <data root>/habitat/background_scan
  --work       HMMER working files and the fetched models; default <out>/uniform_scan_work

Inputs resolve under the data root, $LNFINDER_DATA or dat/ in the clone (docs/DATA.md).
"""
import argparse
import collections
import csv
import glob
import gzip
import hashlib
import os
import re
import subprocess
import sys
import urllib.error
import urllib.request

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.dirname(_HERE)
_NL = chr(10)

CENSUS_HMM = os.path.join(_REPO, "dat", "models", "methanol_dehydrogenase_pqq_xoxF_mxaF.hmm")
DATA_MANIFEST = os.path.join(_REPO, "docs", "data_manifest.sha256")
LN_REF, CA_REF = "C5B120", "P16027"          # the scan's calibration pair, in this order
REFS_MANIFEST_KEY = "habitat/background_scan/refs.fasta"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
MODEL_URL = "https://www.ebi.ac.uk/interpro/api/entry/ncbifam/{acc}/?annotation=hmm"
# SHA-256 of each model file (decompressed) as the analysis used it: TIGR03075.1 and TIGR03074.1,
# HMMER3/f [3.1b2] files whose DATE lines read 2 November 2018.
FAMILY_MODELS = {
    "TIGR03075": "d03cfe1ba6adc64fd8b79d762e499da3013f8d1816593dcb7eae8b336ee17960",
    "TIGR03074": "8f9b771d996fb7e8ad9e95e6d376dcf336e8699112d09776b126c1d81ba233e6",
}
# Reporting floor of the census search. Only scores at or above the calibrated threshold
# make a hit; the floor only has to sit below it.
SEARCH_FLOOR = 27
HMM_CPU = 8
# The scan keeps the superfamily (IPR011047) pages under the directory names it first gave them,
# family_tsv/ and family_fasta/; the family (IPR017512) pages are in ipr017512_tsv/ and _fasta/.
DOWNLOAD_SUBDIRS = (("family_tsv", "family_fasta"), ("ipr017512_tsv", "ipr017512_fasta"))
HIT_COLUMNS = ["accession", "taxid", "length", "census_bits", "site_319_321", "metal_call",
               "TIGR03075_bits", "TIGR03074_bits", "family_band", "ipr017512"]


# ---------------------------------------------------------------------------------------------
# Paths follow the repository's data contract (docs/DATA.md): every input resolves under the
# data root, and the step refuses before doing any work if one is missing.
# ---------------------------------------------------------------------------------------------
def data_root():
    return os.path.abspath(os.environ.get("LNFINDER_DATA") or os.path.join(_REPO, "dat"))


def require(path, name, layout):
    if not os.path.exists(path):
        raise SystemExit(_NL.join([
            "missing input: " + name,
            "  looked in : " + path,
            "  the layout puts it at <data root>/" + layout,
            "  set $LNFINDER_DATA to the directory holding the archived data set."]))


def require_typed(path, name, typed):
    """A path given on the command line is reported as it was typed."""
    if not os.path.exists(path):
        raise SystemExit(_NL.join([
            "missing input: " + name,
            "  looked in : " + typed,
            "  it is the directory given on the command line."]))


def anchor(ok, message):
    if not ok:
        raise SystemExit("anchor failed: " + message + _NL + "no output was written.")


def lines(path):
    """The lines of a UTF-8 text file; the file is closed when they run out."""
    with open(path, encoding="utf-8") as f:
        yield from f


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def write_atomic(path, text_or_rows, writer=None):
    """Write to <path>.part and rename, so a killed run leaves no file that looks finished."""
    tmp = path + ".part"
    if writer is None:
        with open(tmp, "w", encoding="utf-8", newline="") as f:
            f.write(text_or_rows)
    else:
        with open(tmp, "w", encoding="utf-8", newline="") as f:
            writer(f, text_or_rows)
    os.replace(tmp, path)


def manifest_digest(key, manifest=DATA_MANIFEST):
    for line in lines(manifest):
        if line.startswith("#") or not line.strip():
            continue
        digest, _, rel = line.rstrip("\r\n").partition("  ")
        if rel == key:
            return digest
    raise SystemExit(f"{manifest}: no digest recorded for {key}")


# ---------------------------------------------------------------------------------------------
# The deposit's own tables: the pool, the census split, the scan table and its record
# ---------------------------------------------------------------------------------------------
def read_pool(calls_path):
    """Primary-configuration rows of the pool: the pool, its in-census taxa, and the rows."""
    with open(calls_path, encoding="utf-8", newline="") as fh:
        calls = [r for r in csv.DictReader(fh)
                 if r["config"] == "primary" and r["in_pool"].lower() == "true"]
    pool = {int(r["taxid"]) for r in calls}
    in_census = {int(r["taxid"]) for r in calls if r["in_census"].lower() == "true"}
    return pool, in_census, {int(r["taxid"]): r for r in calls}


def read_scan_table(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return {int(r["taxid"]): r for r in csv.DictReader(fh)}


def check_frame(pool, in_census, frame):
    """The scan defined its frame against the census before the census's TaxIDs were rebuilt,
    so taxa the rebuild later registered are in both. The anchors compare against the scan's
    own frame, so they are measured on exactly what the scan searched."""
    anchor((pool - in_census) <= frame <= pool, "the scan's frame is not the pool minus the census "
           "plus taxa the census registered later")
    return sorted(frame & in_census)


def read_record(path):
    out = {}
    for line in lines(path):
        k, _, v = line.rstrip("\r\n").partition("\t")
        out[k] = v
    return out


# ---------------------------------------------------------------------------------------------
# 1. candidates
# ---------------------------------------------------------------------------------------------
def collect_candidates(downloads, pool):
    """Union by accession of the scan's two stored downloads, kept when the entry's own TaxID is
    a pool taxon. The superfamily pages are read first and the IPR017512 pages second, so an
    entry in both takes the IPR017512 page's row; the two come from one release, so the rows
    agree."""
    cand = {}
    for tsv_dir, _ in DOWNLOAD_SUBDIRS:
        for f in sorted(glob.glob(os.path.join(downloads, tsv_dir, "*.tsv"))):
            with open(f, encoding="utf-8", newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    t = int(r["Organism (ID)"])
                    if t in pool:
                        cand[r["Entry"]] = {"taxid": t, "length": int(r["Length"]),
                                            "interpro": r["InterPro"]}
    seqs = {}
    for _, fasta_dir in DOWNLOAD_SUBDIRS:
        for f in sorted(glob.glob(os.path.join(downloads, fasta_dir, "*.fasta"))):
            acc, buf = None, []
            for line in lines(f):
                if line.startswith(">"):
                    if acc in cand:
                        seqs[acc] = "".join(buf)
                    acc, buf = line.split("|")[1], []
                else:
                    buf.append(line.strip())
            if acc in cand:
                seqs[acc] = "".join(buf)
    missing = set(cand) - set(seqs)
    anchor(not missing, f"{len(missing)} candidates without a stored sequence")
    return cand, seqs


def write_candidates(cand, seqs, out_dir):
    """scan/pool_candidates.fasta (one '>accession' header per entry) and
    scan/pool_candidates.tsv (accession, taxid, length, interpro), both sorted by accession and
    written with LF line endings, so the files and their digests are the same on every system."""
    os.makedirs(out_dir, exist_ok=True)
    order = sorted(cand)
    write_atomic(os.path.join(out_dir, "pool_candidates.fasta"),
                 "".join(f">{a}\n{seqs[a]}\n" for a in order))

    def tsv(f, rows):
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "taxid", "length", "interpro"])
        for a in rows:
            w.writerow([a, cand[a]["taxid"], cand[a]["length"], cand[a]["interpro"]])
    write_atomic(os.path.join(out_dir, "pool_candidates.tsv"), order, tsv)


def read_candidates(fasta, tsv, pool):
    cand = {}
    with open(tsv, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a = r["accession"]
            anchor(a not in cand, f"{a} is listed twice in pool_candidates.tsv")
            cand[a] = {"taxid": int(r["taxid"]), "length": int(r["length"]), "interpro": r["interpro"]}
    seqs, acc, buf = {}, None, []
    for line in lines(fasta):
        if line.startswith(">"):
            if acc is not None:
                seqs[acc] = "".join(buf)
            acc, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if acc is not None:
        seqs[acc] = "".join(buf)
    anchor(set(seqs) == set(cand), "pool_candidates.fasta and pool_candidates.tsv hold different "
           "accessions")
    outside = {c["taxid"] for c in cand.values()} - pool
    anchor(not outside, f"{len(outside)} candidate TaxIDs are not pool taxa: the candidate files "
           "were built for another pool")
    return cand, seqs


def published_candidates(path):
    return {line.split("|")[1] for line in lines(path) if line.startswith(">")}


def check_a1(cand, frame, pub_cand):
    mine = {a for a, c in cand.items() if c["taxid"] in frame}
    print(f"A1 candidates: frame {len(mine)} vs the scan's {len(pub_cand)}; "
          f"only here {len(mine - pub_cand)}, only in the scan {len(pub_cand - mine)}")
    anchor(mine == pub_cand, "A1, the frame's candidates differ from the scan's candidates.fasta")


# ---------------------------------------------------------------------------------------------
# HMMER: through WSL on Windows, directly elsewhere, with no shell in between
# ---------------------------------------------------------------------------------------------
USE_WSL = os.name == "nt"


def to_wsl(path):
    """C:\\x\\y as WSL sees it, /mnt/c/x/y; a path with no drive letter only gets forward slashes."""
    q = path.replace("\\", "/")
    m = re.match(r"^([A-Za-z]):/(.*)$", q)
    return "/mnt/" + m.group(1).lower() + "/" + m.group(2) if m else q


def hmmer_path(path):
    p = os.path.abspath(path)
    return to_wsl(p) if USE_WSL else p


def run_hmmer(args):
    argv = (["wsl", "-e"] if USE_WSL else []) + [str(a) for a in args]
    try:
        r = subprocess.run(argv, capture_output=True, text=True)
    except OSError as e:
        raise SystemExit(f"cannot start {argv[0]}: {e}")
    if r.returncode != 0:
        raise SystemExit("HMMER command failed:" + _NL + "  " + " ".join(argv) + _NL + r.stderr[-2000:])
    return r.stdout


def check_hmmer():
    """Refuse before any work when hmmsearch or hmmalign cannot be run. Returns the version
    hmmsearch names in its help header, which the run record keeps: scores can move between
    HMMER versions, and with them a hit at the threshold or a family band at a cutoff."""
    version = "not reported"
    for prog in ("hmmsearch", "hmmalign"):
        argv = (["wsl", "-e"] if USE_WSL else []) + [prog, "-h"]
        try:
            r = subprocess.run(argv, capture_output=True, text=True)
            ok = r.returncode == 0
        except OSError:
            ok = False
        if not ok:
            raise SystemExit(f"missing tool: {prog} (HMMER 3)" + _NL +
                             ("  it is run through WSL on Windows; install HMMER inside WSL."
                              if USE_WSL else "  put HMMER's binaries on PATH."))
        if prog == "hmmsearch":
            version = hmmer_version(r.stdout)
    return version


def hmmer_version(help_text):
    """'HMMER 3.4 (Aug 2023)' from a header line such as '# HMMER 3.4 (Aug 2023); http://hmmer.org/',
    or 'not reported' when the text has none."""
    for line in help_text.splitlines():
        m = re.match(r"^#\s*(HMMER\s+\S+(?:\s+\([^)]*\))?)", line)
        if m:
            return m.group(1)
    return "not reported"


def read_tblout(path, name=lambda target: target):
    """Full-sequence bit score per target of a hmmsearch --tblout table."""
    bits = {}
    for line in lines(path):
        if not line.startswith("#"):
            p = line.split()
            bits[name(p[0])] = float(p[5])
    return bits


def hmm_cut(path, tag):
    for line in lines(path):
        if line.startswith(tag + " "):
            return float(line.split()[1])
    raise SystemExit(f"{path}: no {tag} line")


# ---------------------------------------------------------------------------------------------
# 3. metal call at the calibrated column
# ---------------------------------------------------------------------------------------------
def parse_a2m(path):
    """Match-state residues of each aligned sequence: upper case and '-' in A2M; inserts are
    lower case and '.', and are dropped, so the column index is the model's own."""
    aln, name = {}, None
    for line in lines(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            name = name.split("|")[1] if "|" in name else name
            aln[name] = []
        else:
            aln[name].append(line)
    return {k: [c for c in "".join(v) if c.isupper() or c == "-"] for k, v in aln.items()}


def calibrate(match):
    """Every column where the Ln reference reads D-x-D and the Ca reference D-x-[ATS]."""
    ln, ca = match[LN_REF], match[CA_REF]
    return [i for i in range(len(ln) - 2)
            if ln[i] == "D" and ln[i + 2] == "D" and ca[i] == "D" and ca[i + 2] in "ATS"]


def metal(residues, col):
    t = residues[col:col + 3]
    if len(t) < 3 or "-" in t:
        return "Gap"
    if t[0] == "D" and t[2] == "D":
        return "Lanthanide"
    if t[0] == "D" and t[2] in "ATS":
        return "Calcium"
    return "Unknown"


def check_a4(frame, scan_pub, hits, cand, cls):
    by_taxon = collections.defaultdict(set)
    for a in hits:
        by_taxon[cand[a]["taxid"]].add(cls[a])
    bad = []
    for t in frame:
        mine = ";".join(sorted(by_taxon.get(t, set())))
        if mine != scan_pub[t]["hit_classes"]:
            bad.append((t, scan_pub[t]["hit_classes"], mine))
    print(f"A4 frame hit_classes mismatches: {len(bad)} {bad[:3]}")
    anchor(not bad, "A4, per-taxon metal classes differ from the scan table's hit_classes")


# ---------------------------------------------------------------------------------------------
# 4. family membership
# ---------------------------------------------------------------------------------------------
def family_band(scores, cut):
    m, g = scores.get("TIGR03075", 0.0), scores.get("TIGR03074", 0.0)
    if m >= cut["TIGR03075"]["TC"]:
        return "family_TC"
    if g > m:
        return "glucoseDH_like"
    if m >= cut["TIGR03075"]["NC"]:
        return "family_NC"
    return "weak"


def fetch(url):
    try:
        with urllib.request.urlopen(url, timeout=120) as r:
            return r.read()
    except (urllib.error.URLError, OSError) as e:
        raise SystemExit(f"cannot fetch {url}: {e}")


def family_model(acc, work):
    """The NCBIfam model, fetched once into the work directory and checked against the copy
    the analysis used. A copy placed there by hand with the right digest is used as it is,
    which is how to run without the network."""
    dest = os.path.join(work, f"{acc}.hmm")
    want = FAMILY_MODELS[acc]
    if os.path.exists(dest) and sha256(dest) == want:
        return dest
    data = fetch(MODEL_URL.format(acc=acc))
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    got = hashlib.sha256(data).hexdigest()
    if got != want:
        raise SystemExit(_NL.join([
            f"{acc}: the model served by {MODEL_URL.format(acc=acc)} is not the copy the analysis used",
            f"  sha256 served   : {got}",
            f"  sha256 expected : {want}",
            f"  a copy with the expected digest placed at {dest} is used as it is. Without one, this",
            "  step cannot be run as the analysis ran it; the archived scan tables, which the later",
            "  steps read, stand as its record."]))
    with open(dest + ".part", "wb") as f:
        f.write(data)
    os.replace(dest + ".part", dest)
    return dest


def reference_pair(downloads, work):
    """The scan's Ln/Ca reference pair: the scan's refs.fasta when present, else a copy in the
    work directory, else both records fetched from UniProt. Whichever it is must have the digest
    docs/data_manifest.sha256 records for refs.fasta."""
    want = manifest_digest(REFS_MANIFEST_KEY)
    for path in (os.path.join(downloads, "refs.fasta"), os.path.join(work, "refs.fasta")):
        if os.path.exists(path):
            got = sha256(path)
            if got != want:
                raise SystemExit(f"{path}: sha256 {got}, but docs/data_manifest.sha256 records {want}")
            return path, "file"
    data = b"".join(fetch(UNIPROT_FASTA.format(acc=a)) for a in (LN_REF, CA_REF))
    got = hashlib.sha256(data).hexdigest()
    dest = os.path.join(work, "refs.fasta")
    if got != want:
        raise SystemExit(_NL.join([
            f"the reference pair {LN_REF}, {CA_REF} as UniProt serves it is not the recorded refs.fasta",
            f"  sha256 served   : {got}",
            f"  sha256 expected : {want}",
            f"  the archived data set carries the recorded file as {REFS_MANIFEST_KEY}; place it at",
            f"  {dest}, or give --downloads the directory that holds it."]))
    with open(dest + ".part", "wb") as f:
        f.write(data)
    os.replace(dest + ".part", dest)
    return dest, "UniProt"


# ---------------------------------------------------------------------------------------------
# 5. one row per pool taxon
# ---------------------------------------------------------------------------------------------
def taxon_rows(pool, in_census, dep, scan_pub, cand, hits, cls, band):
    per = collections.defaultdict(collections.Counter)
    for a in cand:
        per[cand[a]["taxid"]]["n_candidates"] += 1
    for a in hits:
        c = per[cand[a]["taxid"]]
        c["n_hits"] += 1
        if cls[a] == "Lanthanide":
            c["n_ln"] += 1
            c["n_ln_" + band[a]] += 1
        if cls[a] == "Calcium":
            c["n_ca"] += 1
    rows = []
    for t in sorted(pool):
        c = per[t]
        d = dep[t]
        # the deposit's own call: the census's for a census taxon, the scan's otherwise
        published = ((int(d["n_ln_seqs"] or 0) > 0) if t in in_census
                     else ("Lanthanide" in scan_pub[t]["hit_classes"]))
        rows.append({
            "taxid": t, "in_census": int(t in in_census),
            "n_candidates": c["n_candidates"], "n_hits": c["n_hits"], "n_ln": c["n_ln"], "n_ca": c["n_ca"],
            "n_ln_family_TC": c["n_ln_family_TC"], "n_ln_family_NC": c["n_ln_family_NC"],
            "n_ln_glucoseDH_like": c["n_ln_glucoseDH_like"], "n_ln_weak": c["n_ln_weak"],
            "carrier_published": int(published),
            "carrier_uniform_any": int(c["n_ln"] > 0),
            "carrier_uniform_family_TC": int(c["n_ln_family_TC"] > 0),
            "carrier_uniform_family_NC": int(c["n_ln_family_TC"] + c["n_ln_family_NC"] > 0),
        })
    return rows


def hit_rows(hits, cand, bits, site, cls, fam, band):
    # A family score hmmsearch did not report, the hit scoring below the 0-bit reporting threshold
    # of the family search (-T 0), is written as 0.0; family_band reads it the same way.
    return [[a, cand[a]["taxid"], cand[a]["length"], bits[a], site[a], cls[a],
             fam[a].get("TIGR03075", 0.0), fam[a].get("TIGR03074", 0.0), band[a],
             int("IPR017512" in cand[a]["interpro"])] for a in sorted(hits)]


# Both tables use the csv module's default CRLF row terminator, on every system.
def write_hits_csv(f, rows):
    w = csv.writer(f)
    w.writerow(HIT_COLUMNS)
    w.writerows(rows)


def write_taxa_csv(f, rows):
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)


# ---------------------------------------------------------------------------------------------
# the two modes
# ---------------------------------------------------------------------------------------------
def deposit_inputs(root):
    calls = os.path.join(root, "habitat", "habitat_taxon_calls.csv")
    scan_table = os.path.join(root, "habitat", "background_pqq_scan.csv")
    require(calls, "habitat_taxon_calls.csv", "habitat/habitat_taxon_calls.csv")
    require(scan_table, "background_pqq_scan.csv", "habitat/background_pqq_scan.csv")
    return calls, scan_table


def extract(root, downloads, typed, out):
    calls_path, scan_path = deposit_inputs(root)
    require_typed(downloads, "the scan's download directory", typed)
    for tsv_dir, fasta_dir in DOWNLOAD_SUBDIRS:
        for sub in (tsv_dir, fasta_dir):
            require_typed(os.path.join(downloads, sub), sub + "/", os.path.join(typed, sub))
    # The downloads must be the release the deposit records: same release files, same bytes.
    for rel in ("uniprot_release.txt", "uniprot_release_IPR017512.txt"):
        mine, dep = os.path.join(downloads, rel), os.path.join(root, "habitat", "background_scan", rel)
        if os.path.exists(mine) and os.path.exists(dep):
            anchor(sha256(mine) == sha256(dep), f"{rel} in the download directory differs from the "
                   "deposit's: these downloads are not the scan's release")
        else:
            print(f"release check of {rel} not run: the file is not in "
                  f"{'the download directory' if not os.path.exists(mine) else 'the deposit'}")
    pool, in_census, _ = read_pool(calls_path)
    frame = set(read_scan_table(scan_path))
    check_frame(pool, in_census, frame)
    cand, seqs = collect_candidates(downloads, pool)
    pub = os.path.join(downloads, "candidates.fasta")
    if os.path.exists(pub):
        check_a1(cand, frame, published_candidates(pub))
    else:
        print("A1 not run: the scan's candidates.fasta is not in the download directory")
    write_candidates(cand, seqs, out)
    print(f"pool candidates {len(cand)} in {len({c['taxid'] for c in cand.values()})} taxa")
    for f in ("pool_candidates.fasta", "pool_candidates.tsv"):
        p = os.path.join(out, f)
        print(f"wrote {p}  sha256 {sha256(p)}")


def scan(root, downloads, work, out):
    calls_path, scan_path = deposit_inputs(root)
    thr_path = os.path.join(root, "habitat", "background_scan", "threshold.txt")
    require(thr_path, "threshold.txt", "habitat/background_scan/threshold.txt")
    cand_fa = os.path.join(root, "scan", "pool_candidates.fasta")
    cand_tsv = os.path.join(root, "scan", "pool_candidates.tsv")
    require(cand_fa, "pool_candidates.fasta", "scan/pool_candidates.fasta")
    require(cand_tsv, "pool_candidates.tsv", "scan/pool_candidates.tsv")
    if not os.path.exists(CENSUS_HMM):
        raise SystemExit("missing input: the census profile, which ships with the code" + _NL +
                         "  looked in : " + CENSUS_HMM)
    hmmer = check_hmmer()
    print(f"hmmsearch reports {hmmer}")
    os.makedirs(work, exist_ok=True)
    os.makedirs(out, exist_ok=True)

    # The threshold and the active-site column are the scan's own, and they belong to one model.
    rec = read_record(thr_path)
    threshold, column = float(rec["threshold_bits"]), int(rec["active_site_column"])
    census_sha = sha256(CENSUS_HMM)
    anchor(census_sha == rec["hmm_sha256"], "the census profile is not the model the scan's "
           "threshold was calibrated on")

    # ---- 0. the pool, the census split, the scan table ----
    pool, in_census, dep = read_pool(calls_path)
    scan_pub = read_scan_table(scan_path)
    frame = set(scan_pub)
    both = check_frame(pool, in_census, frame)
    print(f"pool {len(pool)}  in census {len(in_census)}  scan frame {len(frame)}  measured both ways {both}")

    # ---- 1. candidates ----
    cand, seqs = read_candidates(cand_fa, cand_tsv, pool)
    anchors = []
    pub_fa = os.path.join(downloads, "candidates.fasta")
    if os.path.exists(pub_fa):
        check_a1(cand, frame, published_candidates(pub_fa))
        anchors.append("A1")
    else:
        print(f"A1 not run: no candidates.fasta in {downloads}")
    print(f"   all pool candidates {len(cand)} in {len({c['taxid'] for c in cand.values()})} taxa")

    # ---- 2. census profile, the scan's cutoff ----
    tbl = os.path.join(work, "pool_candidates.census.tblout")
    run_hmmer(["hmmsearch", "--cpu", HMM_CPU, "-T", SEARCH_FLOOR, "--noali", "--tblout", hmmer_path(tbl),
               "-o", "/dev/null", hmmer_path(CENSUS_HMM), hmmer_path(cand_fa)])
    bits = read_tblout(tbl)
    hits = {a for a, b in bits.items() if b >= threshold}
    pub_tbl = os.path.join(downloads, "candidates.tblout")
    if os.path.exists(pub_tbl):
        pub_bits = read_tblout(pub_tbl, name=lambda target: target.split("|")[1])
        pub_hits = {a for a, b in pub_bits.items() if b >= threshold}
        frame_hits = {a for a in hits if cand[a]["taxid"] in frame}
        dbits = [abs(bits[a] - pub_bits[a]) for a in frame_hits & pub_hits]
        print(f"A2 hits: frame {len(frame_hits)} vs the scan's {len(pub_hits)}; "
              f"max |bit diff| {max(dbits, default=0.0):.3f}")
        anchor(frame_hits == pub_hits and max(dbits, default=0.0) < 0.05,
               "A2, the frame's hits differ from the scan's candidates.tblout")
        anchors.append("A2")
    else:
        print(f"A2 not run: no candidates.tblout in {downloads}")

    # ---- 3. metal call at the calibrated column ----
    refs, refs_from = reference_pair(downloads, work)
    hit_fa = os.path.join(work, "pool_hits_with_refs.fasta")
    with open(hit_fa, "w", encoding="utf-8", newline="\n") as o:
        o.write("".join(lines(refs)))                          # the Ln/Ca reference pair, first
        for a in sorted(hits):
            o.write(f">{a}\n{seqs[a]}\n")
    a2m = os.path.join(work, "pool_hits_with_refs.a2m")
    run_hmmer(["hmmalign", "--outformat", "A2M", "-o", hmmer_path(a2m), hmmer_path(CENSUS_HMM),
               hmmer_path(hit_fa)])
    match = parse_a2m(a2m)
    cols = calibrate(match)
    print(f"A3 calibrated column(s): {[c + 1 for c in cols]}")
    anchor(cols == [column - 1], f"A3, the calibrated column is not the scan's column {column}")
    anchors.append("A3")
    col = cols[0]
    cls = {a: metal(match[a], col) for a in hits}
    site = {a: "".join(match[a][col:col + 3]) for a in hits}
    check_a4(frame, scan_pub, hits, cand, cls)
    anchors.append("A4")

    # ---- 4. family membership ----
    models = {acc: family_model(acc, work) for acc in FAMILY_MODELS}
    cut = {m: {"TC": hmm_cut(p, "TC"), "NC": hmm_cut(p, "NC")} for m, p in models.items()}
    hits_fa = os.path.join(work, "pool_hits.fasta")
    with open(hits_fa, "w", encoding="utf-8", newline="\n") as o:
        for a in sorted(hits):
            o.write(f">{a}\n{seqs[a]}\n")
    fam = collections.defaultdict(dict)
    for m, p in models.items():
        t_out = os.path.join(work, f"pool_hits.{m}.tblout")
        run_hmmer(["hmmsearch", "--cpu", HMM_CPU, "-T", 0, "--noali", "--tblout", hmmer_path(t_out),
                   "-o", "/dev/null", hmmer_path(p), hmmer_path(hits_fa)])
        for a, b in read_tblout(t_out).items():
            fam[a][m] = b
    band = {a: family_band(fam[a], cut) for a in hits}

    write_atomic(os.path.join(out, "uniform_scan_hits.csv"),
                 hit_rows(hits, cand, bits, site, cls, fam, band), write_hits_csv)

    # ---- 5. one row per pool taxon ----
    rows = taxon_rows(pool, in_census, dep, scan_pub, cand, hits, cls, band)
    write_atomic(os.path.join(out, "uniform_scan_taxa.csv"), rows, write_taxa_csv)

    # ---- 6. report ----
    print(_NL + "carriers among the pool taxa")
    for k in ("carrier_published", "carrier_uniform_any", "carrier_uniform_family_NC",
              "carrier_uniform_family_TC"):
        print(f"  {k:28s} {sum(r[k] for r in rows)}")
    cen = [r for r in rows if r["in_census"]]
    tab = collections.Counter((r["carrier_published"], r["carrier_uniform_any"]) for r in cen)
    print(_NL + f"in-census pool taxa ({len(cen)}): census call (rows) vs uniform scan, same "
          "Asp-x-Asp rule (cols)")
    print(f"  census carrier  & scan carrier   {tab[(1, 1)]}")
    print(f"  census carrier  & scan none      {tab[(1, 0)]}")
    print(f"  census none     & scan carrier   {tab[(0, 1)]}")
    print(f"  census none     & scan none      {tab[(0, 0)]}")
    print(f"  in-census pool taxa with no stored candidate at all: "
          f"{sum(1 for r in cen if r['n_candidates'] == 0)}")
    skipped = [a for a in ("A1", "A2") if a not in anchors]
    record = [f"threshold_bits\t{threshold}", f"active_site_column\t{col + 1}"]
    for m in models:
        record += [f"{m}_TC\t{cut[m]['TC']}", f"{m}_NC\t{cut[m]['NC']}", f"{m}_sha256\t{sha256(models[m])}"]
    record += [f"census_hmm_sha256\t{census_sha}",
              f"hmmer_version\t{hmmer}",
              "anchors\t" + " ".join(anchors) + " passed" +
              (("; " + " ".join(skipped) + " not run (the scan's working files are absent)") if skipped else ""),
              f"reference_pair_sha256\t{sha256(refs)}", f"reference_pair_source\t{refs_from}",
              f"pool_candidates_fasta_sha256\t{sha256(cand_fa)}",
              f"pool_candidates_tsv_sha256\t{sha256(cand_tsv)}"]
    write_atomic(os.path.join(out, "uniform_scan_record.txt"), _NL.join(record) + _NL)
    print(_NL + f"wrote uniform_scan_hits.csv, uniform_scan_taxa.csv, uniform_scan_record.txt in {out}")


def main(argv=None):
    ap = argparse.ArgumentParser(description="one carrier measurement for every pool taxon")
    ap.add_argument("--from-downloads", metavar="DIR",
                    help="build scan/pool_candidates.fasta and .tsv from the scan's bulk downloads")
    ap.add_argument("--downloads", metavar="DIR",
                    help="the scan's own directory (refs.fasta, candidates.fasta, candidates.tblout)")
    ap.add_argument("--work", metavar="DIR", help="HMMER working files and the fetched models")
    ap.add_argument("--out", metavar="DIR", help="where the outputs go; default <data root>/scan")
    a = ap.parse_args(argv)
    root = data_root()
    out = os.path.abspath(a.out) if a.out else os.path.join(root, "scan")
    if a.from_downloads:
        extract(root, os.path.abspath(a.from_downloads), a.from_downloads, out)
        return
    if a.downloads:
        require_typed(os.path.abspath(a.downloads), "the scan's directory", a.downloads)
    downloads = (os.path.abspath(a.downloads) if a.downloads
                 else os.path.join(root, "habitat", "background_scan"))
    work = os.path.abspath(a.work) if a.work else os.path.join(out, "uniform_scan_work")
    scan(root, downloads, work, out)


if __name__ == "__main__":
    main()
