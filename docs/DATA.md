# The data this repository does not carry

LnFinder's code is here; the files it reads are not. They are large, mostly derived, and
several are results of the analysis the software was written for. They are archived as one
data set, and this document is the contract between it and this code: one data root, one
layout underneath it, one name per input. [`README.md`](../README.md) says which stages can
be run at all; this file says what each stage reads and where it looks.

---

## 1. The contract

Everything the analysis code reads that this repository does not ship lives under one
directory, the data root, in a fixed layout.

| | |
|---|---|
| The root | the directory named by `$LNFINDER_DATA`. Unset, it is `dat/` in the clone, where the shipped inputs live and which `.gitignore` covers for the rest. |
| The layout | declared in one place in the code for the Julia steps, [`src/ModuleDataInputs.jl`](../src/ModuleDataInputs.jl); the Python steps and `scripts/lineage_glmm.jl` resolve their paths under the same root by the same layout. The tree is §3. |
| Per-input overrides | `$LNFINDER_AFA` and `$LNFINDER_TAXDUMP`, for the two files you make or fetch and may want outside a project tree. Everything else resolves under the root. |
| When something is missing | the step stops before doing any work and names the input, where the layout puts it and which variable moves it. No stack trace, and no path off anybody's machine. A path you typed yourself is reported as you typed it. |

Unpack the data set at one place, point one variable at it, and every path it carries is
satisfied at once. Step 1's gate targets are the exception, passed on the command line for
the reason §4 gives; §5 covers what the data set leaves out.

```
# everything under one root, anywhere you like
export LNFINDER_DATA=/scratch/lnfinder-data   # PowerShell: $env:LNFINDER_DATA = "C:\lnfinder-data"
julia scripts/verify_data.jl                  # check it before running anything
```

A relative value is made absolute when it is read.

Two variables name where a run writes: `$LNFINDER_CENSUS_OUT` (a census run's table and
manifest) and `$LNFINDER_FIGDIR` (the directory step 9 draws the panel into).
`$LNFINDER_RELATION_SEED` primes step 1's relation cache from directories of already-fetched
response bodies. That is six `LNFINDER_*` variables; the census driver reads two more without
the prefix, `RUN_HABITAT` (`false` turns off its habitat layer, its only per-taxon network
route besides accession resolution) and `EXPECTED_CENTROIDS` (a whole number it checks its
centroid count against, so a clustering that silently changed size stops the run). All eight
are declared in `src/ModuleDataInputs.jl`, and two tests fail the build if a Julia script reads
a ninth: one scans for the `LNFINDER_` prefix, the other for every `ENV["…"]`,
`get(ENV, "…", …)` and `haskey(ENV, "…")` in `src/` and `scripts/`. The Python steps read
`$LNFINDER_DATA` and, in step 4, `$LNFINDER_TAXDUMP`, and no other variable; a third test
fails the build if a Python script under `scripts/` reads any other by name.

---

## 2. How to obtain it

Part of the data set is published: the habitat route's inputs and the environment analysis
built on them, the `habitat/`, `scan/`, `lineage/`, `split/`, `model/`, `results/` and
`figure/` trees of §3.

> Data set DOI: [`10.5281/zenodo.23667326`](https://doi.org/10.5281/zenodo.23667326), under
> CC BY 4.0. That is the concept DOI, so it resolves to whichever version is current. This
> code reads the version [`10.5281/zenodo.25497010`](https://doi.org/10.5281/zenodo.25497010),
> the file `lnfinder-environment-data-v3.zip`.

That zip unpacks to a single folder, `zenodo/`, and that folder is the data root: point
`$LNFINDER_DATA` at it and every required entry of
[`docs/data_manifest.sha256`](data_manifest.sha256) is satisfied. The earlier version,
[`10.5281/zenodo.23667327`](https://doi.org/10.5281/zenodo.23667327), held only the `habitat/`
tree and three summary tables that no step of this release reads; this code needs the version
that carries the other trees too.

The `census/`, `determinant/` and `structures/` trees are not in it, nor are two of step 2's
records that no step reads, `calibration_scores.csv` and `recall_proteomes.fasta.manifest`.
Several are results of the analysis this software was written for (§6), so they are released
with the accompanying publication, and `src/ModuleDataInputs.jl` marks the trees
`:unreleased`: a step that needs one names it and says why it is absent, and `verify_data.jl`
does not require it. [`docs/REPRODUCING.md`](REPRODUCING.md) says which steps the published
archive is enough for.

### Verifying what you got

[`docs/data_manifest.sha256`](data_manifest.sha256) carries the sha256 digest of the archived
files as assembled, in plain `sha256sum` format, so a data root can be checked two ways:

```
julia scripts/verify_data.jl                       # also checks the contract itself
julia scripts/verify_data.jl --root <path> --manifest <path>

cd <data root> && sha256sum -c .../docs/data_manifest.sha256    # shasum -a 256 -c on macOS
```

Without the optional files, `sha256sum -c` reports each of them as FAILED;
`--ignore-missing` skips them, and with them any missing required file, which
`verify_data.jl` does not. `verify_data.jl` needs nothing but Julia, not even an instantiated
environment: it hashes every file the manifest lists, names what is missing and what differs,
reports any declared input the root does not satisfy, and **exits non-zero** if anything is
wrong.

The archive carries its own `MANIFEST.sha256`, the complete record, which `verify_data.jl`
prefers at the root; the repository's copy is still consulted for the paths it covers, since
that record alone shows only that the archive agrees with itself. A file the repository's copy
requires that the root lacks fails the check even when the archive's own record does not list
it, which is what a root unpacked from the archive's first version shows. The repository's copy
omits the relation cache's thirteen thousand stored response bodies, digesting the cache's
`manifest.csv` and the ontology path cache instead; two kinds of run record, whose bytes depend
on the run rather than the result: `scan/uniform_scan_record.txt`, which names the anchors that
ran, the HMMER version and where the reference pair came from, and the GLMM's per-setting
parts, which carry each fit's run time; `results/inputs_sha256.txt`, step 8's list of the
digests of its inputs, every one of which has a line of its own here; and
`structures/structure_accessions.txt`, one identifier per member of the census, which the
published archive omits too. The twelve experimental structures further down do have digests,
and files the archive does not carry yet keep theirs in the `optional` section.

A step re-run on the data root rewrites its own tables there. Steps 5 to 8 rewrite theirs with
the same bytes (§7), so the root still verifies afterwards. That was checked on one Windows
machine: step 7 writes `model/fixed_effects.csv` at full float precision from matrix arithmetic
that goes through the BLAS library numpy runs on, so on another build its last digits can
differ, and the check then reports it as differing; compare its values instead, which step 8
reads only for whether an interval excludes 1. A GLMM fit run again does not verify, because
it records its run time. Nor, as a rule, does step 3's run record, which the archive's own
`MANIFEST.sha256` lists: it names the anchors that ran, the HMMER version and where the
reference pair came from in that run, so a re-run on another set-up rewrites it with other
bytes while its two tables stay the same.

---

## 3. The layout

```
<data root>/                          $LNFINDER_DATA, else dat/ in the clone
  MANIFEST.sha256                     the archive's own checksums
  habitat/                            the habitat route, steps 0 to 2
    census_habitat_rerun_v2.csv
    prokaryote_taxa.csv
    prokaryote_background.csv
    obt_path_cache.csv                written by steps 0 and 1; see §5
    habitat_taxon_calls.csv
    background_pqq_scan.csv
    background_scan/
      recall.txt  threshold.txt  acceptance.tsv
      uniprot_release.txt  uniprot_release_IPR017512.txt
      refs.fasta  recall_proteomes.fasta.manifest  calibration_scores.csv
    omnicrobe_cache/                  see §5
      manifest.csv
      relations/<taxid>.json
  scan/                               the uniform scan, step 3
    pool_candidates.fasta  pool_candidates.tsv
    uniform_scan_hits.csv  uniform_scan_taxa.csv  uniform_scan_record.txt
    uniform_scan_work/                HMMER working files and the fetched models; not archived
  lineage/                            step 4
    pool_lineage.csv
  split/                              the Aquatic split, step 5
    taxon_split.csv  term_classes.csv  hypersaline_flag_terms.csv  split_rows.csv
  model/                              the taxonomy models, steps 6 and 7
    <rule>/                           uniform_family_TC, uniform_family_NC, uniform_any, published
      analysis_rows.csv  ladder.csv  per_phylum.csv  heterogeneity.csv
      glmm.csv
      parts/<setting>__decomposed.csv
    fixed_effects.csv
  results/                            step 8
    results_table.csv  bootstrap_seeds.csv  inputs_sha256.txt
  figure/
    share_by_setting.csv              the figure table, as tracked at dat/figure/
  census/
    firstTry.fa
    clusters.uc
    clusters_50.uc
    final_deduplicated_data.csv
  determinant/
    pocket_labels_real.csv
  structures/
    structure_accessions.txt          identifiers; the structures are NOT archived here
  derived/                            NOT in the archive — you make or fetch these
    aligned_to_model.afa              $LNFINDER_AFA moves it
    taxdump/                          $LNFINDER_TAXDUMP moves it
      nodes.dmp  names.dmp  merged.dmp  delnodes.dmp
    structures/
      crystals/<pdbid>.pdb            lower-case four-character identifier
```

With the root at `dat/` in the clone, `figure/share_by_setting.csv` is the tracked table
itself. The archive's copy holds the same bytes, so unpacking the archive in place changes no
tracked file.

The archive carries `habitat/omnicrobe_cache/manifest.csv`, the stored bodies under
`relations/` and `obt_path_cache.csv` beside the cache (§5). It is about 230 MB unpacked, of
which `habitat/habitat_taxon_calls.csv`, the thirteen thousand bodies under
`habitat/omnicrobe_cache/relations/` and `scan/pool_candidates.fasta` are the bulk. The
largest file not in it yet is `census/firstTry.fa`; §4 lists the rest.

---

## 4. Every file: what it is, who reads it

The `name` column is the name the Julia code uses; the layout is in
`src/ModuleDataInputs.jl`, and every refusal quotes both. The trees the Python steps and
`scripts/lineage_glmm.jl` read are listed by path, since those steps resolve the paths
themselves.

### Shipped with the code

| name | path | size | what it is |
|---|---|---|---|
| `profile_hmm` | `dat/models/methanol_dehydrogenase_pqq_xoxF_mxaF.hmm` | 0.26 MB | the profile the cofactor call is calibrated against. Third-party, unlicensed upstream; see `dat/models/PROVENANCE.md`. Read by the census driver, habitat steps 2 and 3 and control-set validation |
| `control_set` | `dat/control_set/known_cofactor_mdhs.tsv` | 0.01 MB | enzymes whose cofactor is known from the literature, one row per published enzyme with its citation. Read by control-set validation |
| — | `dat/figure/share_by_setting.csv` | 0.005 MB | the figure table: one row per drawn row of the panel, in drawing order, each value the estimate of the results-table row its id names, at full float precision; the results table rounds the same estimates to six significant digits. Derived: step 8 writes it from the data set, byte for byte. Read by step 9, and tracked so the figure renders from a bare clone |

These travel with the code and do not move when the data root moves. The figure table is
stored byte for byte, marked `-text` in `.gitattributes`: its digest is in
`docs/data_manifest.sha256` and in the note step 9 writes, and a checkout that rewrote its line
endings would set it against both on a file nobody edited.

One more shipped file is a result: `dat/control_set/control_validation_predictions.csv`
(small), the `control_predictions.csv` control-set validation writes, with the classifier's
call on each control in the columns `original_header,accession,classification,active_site`.
No code reads it; it is tracked as the record of that validation (§6).

`dat/fixtures/` holds the small data roots and tables the test suites read. No step of the
analysis reads them, and the suites and the READMEs beside them say how each was made.

### `habitat/` — the habitat route

| name | path | size | what it is, and which stage reads it |
|---|---|---|---|
| `census_habitat` | `habitat/census_habitat_rerun_v2.csv` | 8.5 MB | the census table with the habitat layer, one row per sequence; steps 1 and 2 read it, nothing here writes it. Its identifier, cofactor-call, active-site, `pos2_aa` and taxonomy columns (`TaxID` to `species`) are those of `census/final_deduplicated_data.csv`, row for row; its seventeen habitat-layer columns (`report_group`, `isolation`, `chemistry_share` and the `habitat_*`, `published_*` and `pillar_*` families) are joined on `id` outside this release and read only by step 1's replication report. Habitat names: §8 |
| `pool_taxa` | `habitat/prokaryote_taxa.csv` | 0.34 MB | the reference-proteome taxon pool the comparison runs over. Steps 1, 2, 4, 5 and 8; step 0 writes it, from a live query whose answer moves |
| `pool_background` | `habitat/prokaryote_background.csv` | 0.62 MB | the habitat annotation of that pool. Step 1; step 0 writes it |
| `obt_path_cache` | `habitat/obt_path_cache.csv` | — | the habitat-ontology climb, cached. Steps 0 and 1 read and rewrite it, and step 5 reads it. In the archive (§5): a verbatim third-party extract keyed by ontology term id, no taxon and no census value (§8) |
| `relation_cache` | `habitat/omnicrobe_cache` | — | the relation cache: the directory the stored bodies and their manifest live in. Step 1. In the archive (§5) |
| `relation_bodies` | `habitat/omnicrobe_cache/relations` | — | the stored bodies, one `<taxid>.json` per taxon. In the archive (§5), unmodified. Step 1 requires them by name, not just their directory, unless given seed directories; step 5 reads those of every usable taxon |
| `relation_manifest` | `habitat/omnicrobe_cache/manifest.csv` | 0.69 MB | what the cache holds: one row per taxon with a relation count, a source, a fetch stamp and the service and ontology releases the run records, and none of the responses. Step 1, which rewrites it in place, wherever `--out` sends the call table |
| `habitat_calls` | `habitat/habitat_taxon_calls.csv` | 24.4 MB | one call per taxon per rule variant, and the archive's entry point to steps 3, 5 and 6, which read its `primary` rows. Step 1 writes it, replaying the archived relation bodies (§5). Habitat names: §8 |
| `background_scan_dir` | `habitat/background_scan` | 0.01 MB | the scan's own records, listed in §3. Step 3 reads `threshold.txt` and `refs.fasta` from it, and `candidates.fasta` and `candidates.tblout` when they are there (§5); the rest record the sequences and release behind the threshold |
| `background_scan_table` | `habitat/background_pqq_scan.csv` | 0.26 MB | which taxa of the scan's frame carry the enzyme at the calibrated threshold, with the metal class of each hit. Step 3 reads it, and its anchors require the same classes over the frame; step 2 writes it, at the cost of a network crawl, HMMER and several hundred megabytes of downloads. Its frame is the pool less the census members the scan's run saw |
| `scan_recall` | `habitat/background_scan/recall.txt` | small | the scan prefilter's measured recall, with the counts behind it. Step 2's record; no later step reads it |
| `scan_threshold` | `habitat/background_scan/threshold.txt` | small | the calibrated score threshold, the active-site column and the profile's digest, and how they were set. Step 3 |
| `scan_acceptance` | `habitat/background_scan/acceptance.tsv` | small | the scan's acceptance rows, one per check. Step 2's record; no later step reads it |
| `uniprot_release` | `habitat/background_scan/uniprot_release.txt` | small | the sequence-database release the scan's downloads came from. Step 3's extraction mode checks the downloads against it and against `uniprot_release_IPR017512.txt` beside it |
| — | `habitat/background_scan/refs.fasta` | small | the Ln/Ca reference pair, C5B120 then P16027, as UniProt served them: the two records step 2 and step 3 calibrate their alignments on. Step 3 reads it, and stops unless it has the digest `docs/data_manifest.sha256` records |

#### Step 1's gate targets

Step 1's `--gate-targets` names a file of expected values for its measured replication gates.
None is carried for this census, the expected values on record being measurements of another
one, so the call table here is built with `--no-gates` and step 1's report states gate by gate
that those gates were not checked (§7). Its four reproduction gates, which compare a run with
the call table and the habitat columns of the census they were written for, need a
`--gate-targets` file declaring that census by its sha256; otherwise each is reported as not
applicable with its reason.

### `scan/` — the uniform scan (step 3)

| path | size | what it is, and which step reads it |
|---|---|---|
| `scan/pool_candidates.fasta` | 16.3 MB | every UniProtKB entry in IPR011047 or IPR017512 under a pool TaxID, from step 2's release-2026_03 downloads. Step 3's extraction mode (`--from-downloads`) writes it; step 3 reads it |
| `scan/pool_candidates.tsv` | 1.7 MB | the same entries: accession, TaxID, length and InterPro entries |
| `scan/uniform_scan_hits.csv` | 0.41 MB | one row per hit: the census-profile score, the residues at the calibrated column and the metal call, both family scores and the family band. A family score of 0 means `hmmsearch` reported none for that hit: it scored below the family search's reporting threshold of 0 bits. Steps 5 and 8 |
| `scan/uniform_scan_taxa.csv` | 0.20 MB | one row per pool taxon: candidate, hit and band counts, and a `carrier_<rule>` column per carrier rule. Steps 5, 6 and 8 |
| `scan/uniform_scan_record.txt` | small | the threshold, the column, both family models' cutoffs and digests, the profile's digest, the HMMER version `hmmsearch` reports, which anchors ran, where the reference pair came from and the digests of the two candidate files |

### `lineage/` (step 4)

| path | size | what it is, and which step reads it |
|---|---|---|
| `lineage/pool_lineage.csv` | 0.61 MB | phylum to genus for every pool taxon, from the NCBI taxonomy dump the census was resolved against: `taxid`, `dump_taxid`, `phylum`, `class`, `order`, `family`, `genus`, `deposit_phylum`. Step 6 |

### `split/` — the Aquatic split (step 5)

| path | size | what it is, and which step reads it |
|---|---|---|
| `split/taxon_split.csv` | 0.08 MB | one row per usable Aquatic taxon: its marine, freshwater and other term counts and term ids, its group, its chemistry flags, and its lanthanide-type and calcium-type family carrier calls. Step 8 |
| `split/term_classes.csv` | 0.02 MB | every Aquatic-typed term with its class, the ontology nodes that decided it and its path |
| `split/hypersaline_flag_terms.csv` | 0.01 MB | every term that sets the Hypersaline flag for some usable taxon, and through what |
| `split/split_rows.csv` | 0.02 MB | the split's own counts as rows in the layout of the results table, under the id group `S1`. Step 8 checks the counts it can recompute and copies the rows in |

### `model/` — the taxonomy models (steps 6 and 7)

One directory per carrier rule: `uniform_family_TC`, `uniform_family_NC`, `uniform_any` and
`published`.

| path | size | what it is, and which step reads it |
|---|---|---|
| `model/<rule>/analysis_rows.csv` | 1.3 MB | the usable taxa with their nested lineage labels, habitat type, chemistry flags and carrier call. Step 6's `cheap` mode writes it; steps 7 and 8 read it |
| `model/<rule>/ladder.csv` | small | per setting, the crude odds ratio and the Mantel–Haenszel odds ratios, phylum to genus. Step 8 |
| `model/<rule>/per_phylum.csv`, `model/<rule>/heterogeneity.csv` | small | per-phylum odds ratios, and their DerSimonian–Laird pool |
| `model/<rule>/parts/<setting>__decomposed.csv` | small | one decomposed GLMM fit, with its run time. Step 6's `glmm` mode writes one per job |
| `model/<rule>/glmm.csv` | small | the parts merged, with the Benjamini–Hochberg q of each term. Step 6's `merge` mode writes it; step 8 reads it |
| `model/fixed_effects.csv` | 0.02 MB | one row per model term of the fixed-effect checks. Step 7 writes it; step 8 reads it |

The GLMM was fitted for all ten settings under `uniform_family_TC`, and for `Host-plant`,
`Terrestrial` and `Host-animal` under the other three rules.

### `results/` (step 8)

| path | size | what it is |
|---|---|---|
| `results/results_table.csv` | 0.46 MB | the analysis's counts, estimates and decisions, one row each, keyed by a stable id: value, interval, the interval's method, the rule and setting, the inputs it comes from and a definition, with the Monte Carlo intervals of the bounds and `excl1_status` on the bootstrap rows |
| `results/bootstrap_seeds.csv` | small | one row per bootstrap call: its key, its seed, B and what it resampled |
| `results/inputs_sha256.txt` | small | the digest of every input the run read, by path under the data root |
| `figure/share_by_setting.csv` | 0.005 MB | the figure table, as tracked (above). Step 8 writes the tracked copy, whatever the data root, and never this one: the archive carries it so that a root verifies, and its bytes are the tracked table's |

### `census/` — the census route

| name | path | size | what it is |
|---|---|---|---|
| `hits_fasta` | `census/firstTry.fa` | 33.0 MB | the unaligned sequences the census was built from, as retrieved. Read by `src/scriptLn.jl`; archived, so the census is rebuilt from these exact sequences |
| `uc_clusters` | `census/clusters.uc` | 4.1 MB | the clustering of those sequences that defines the census centroids. Read by `src/scriptLn.jl`. Archived because regenerating it needs USEARCH 11, a proprietary binary that cannot be redistributed; the command is in `src/scriptLn.jl` (`USEARCH_CMD`) |
| `uc_clusters_50` | `census/clusters_50.uc` | 4.3 MB | the coarser clustering used as the sub-family unit of the phylogenetic control. No stage in this release reads it; archived because it too needs that binary |
| `census_table` | `census/final_deduplicated_data.csv` | 7.6 MB | the census as `src/scriptLn.jl` writes it: one row per centroid with its cofactor call, active-site residues, TaxID and lineage, and the route, entry status and sequence-database release each TaxID was resolved through. Written with `RUN_HABITAT=false`, so its `report_group` reads `_Not Mapped_` on every row. No stage reads it; it is here so the habitat input, which carries its identifiers, calls and taxonomy row for row, can be checked against its source |

### `determinant/` and `structures/`

| name | path | size | what it is |
|---|---|---|---|
| `pocket_labels` | `determinant/pocket_labels_real.csv` | 2.8 MB | the per-accession metal label set of the whole census, as the structure route produced it. No driver in this release reads it, the determinant and pocket modules shipping as a library with unit tests; it is archived because rebuilding it would mean every predicted structure plus a full pocket export |
| `structure_accessions` | `structures/structure_accessions.txt` | not stated (see below) | one identifier per structure the analysis read, in sections by archive. The structures themselves are not archived here; see §5 |

A dash in the size column marks an entry whose bytes the archive does not carry.
`structures/structure_accessions.txt` is carried without a figure, for the reason §2 gives
for its digest: one identifier per line is nearly its own line count. Sizes here are for
planning a download, which §3's total covers, in MB of 2^20 bytes, the unit `verify_data.jl`
reports in; verification is by digest, and `verify_data.jl` and `sha256sum -c` compare hashes,
never sizes.

---

## 5. What the archive leaves out

Five things the analysis read are not in the archive: the model alignment, the taxonomy dump,
the structures, step 2's bulk downloads and the two NCBIfam family models step 3 reads. The
first three have digests in `docs/data_manifest.sha256` under *optional*, so what you make or
fetch can be compared against what the analysis read. Step 2's bulk download cache has no
digest, being hundreds of megabytes of third-party response bodies; the records step 2 keeps
of it are archived in their own right, and so is the candidate set step 3 took from it. Two
further records of step 2, `calibration_scores.csv` and `recall_proteomes.fasta.manifest`, are
not archived yet either; no step reads them, and their digests are under *optional* too. The
family models' digests are in the code. The habitat relation cache and the ontology climb
beside it are a sixth case: in the archive, with no digest here.

### `model_alignment` — `derived/aligned_to_model.afa` (348 MB): regenerate it

One HMMER run over a file that is archived, against the profile that ships here:

```
mkdir -p "$LNFINDER_DATA/derived"
hmmalign --trim --outformat afa \
    dat/models/methanol_dehydrogenase_pqq_xoxF_mxaF.hmm \
    "$LNFINDER_DATA/census/firstTry.fa" > "$LNFINDER_DATA/derived/aligned_to_model.afa"
```

`$LNFINDER_AFA` points at it if you would rather keep it elsewhere. Compare your result
against the recorded digest before using it: HMMER versions differ.

### `taxdump` — `derived/taxdump/` (449 MB unpacked): re-fetch it

NCBI Taxonomy, from the dated archive at
<https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump_archive/>. Unpack it so that `nodes.dmp`,
`names.dmp`, `merged.dmp` and `delnodes.dmp` sit directly under `derived/taxdump/`; the loader
opens those four and ignores the rest. `$LNFINDER_TAXDUMP` points at it elsewhere. It will not
match its recorded digest: the archive holds snapshots at month boundaries, and the dump the
analysis used was taken between two of them. Take the nearest snapshot at or before
**2025-02-05**, and treat the digest as a record of how far your copy has drifted.

The census driver and step 4 read the dump. Step 4 refuses a dump without the recorded
digests unless given `--allow-other-dump`, and then writes the lineage of that snapshot, not
the one the analysis used; the archive carries the table it wrote from the recorded dump,
`lineage/pool_lineage.csv`, so you need a dump only to derive that table again.

### `structures` — `derived/structures/`: re-fetch by identifier

Each is a public record with a stable identifier, and `structures/structure_accessions.txt`
carries every identifier the analysis used, in sections:

| section | archive | URL pattern |
|---|---|---|
| `afdb` | predicted structures | `https://alphafold.ebi.ac.uk/files/AF-<ACCESSION>-F1-model_v4.pdb` |
| `afdb_subsample` | a subset of the same set, listed separately because the selection is recorded nowhere else | as above |
| `rcsb` | experimental structures | `https://files.rcsb.org/download/<ID>.pdb` |

The predicted set is version **v4** of that archive (`ALPHAFOLD MONOMER V2.0`, headers dated
`01-JUN-22`). Later releases change the files, so a re-fetch today may not be byte-identical
and some identifiers may no longer resolve; the digests of the twelve experimental structures
are recorded. Save them as `derived/structures/crystals/<lower-case id>.pdb` if you want
`verify_data.jl` to check them.

### `habitat/background_scan/` bulk downloads (about 640 MB)

Step 2's download cache and its HMMER working files are not archived. The records step 2
keeps of them are (§4), and so is the candidate set step 3's extraction mode
(`--from-downloads`) builds from that cache, `scan/pool_candidates.fasta` and `.tsv`.
`uniprot_release.txt` records the sequence-database release the caches came from, but the
service step 2 fetched from serves its current release, so a fetch made today is another
download; the extraction mode refuses downloads whose release records differ from the archived
ones. Two of step 2's working files, `candidates.fasta` and `candidates.tblout`, let step 3
check its candidates and hits against step 2's when they sit in its `--downloads` directory;
without them those two checks are reported as not run.

### The two family models: fetched by step 3

Step 3 reads NCBIfam TIGR03075 and TIGR03074, which are not redistributed, here or in the
archive. It downloads each from
`https://www.ebi.ac.uk/interpro/api/entry/ncbifam/<accession>/?annotation=hmm` and stops unless
the decompressed file has the SHA-256 the analysis used, which the script holds
(`FAMILY_MODELS`):

```
d03cfe1ba6adc64fd8b79d762e499da3013f8d1816593dcb7eae8b336ee17960  TIGR03075
8f9b771d996fb7e8ad9e95e6d376dcf336e8699112d09776b126c1d81ba233e6  TIGR03074
```

Those are the files whose headers read `ACC TIGR03075.1` (`NAME PQQ_enz_alc_DH`) and
`ACC TIGR03074.1` (`NAME PQQ_membr_DH`), both `HMMER3/f [3.1b2 | February 2015]` with `DATE`
lines of 2 November 2018. If InterPro serves other bytes, step 3 stops: a copy with the
recorded digest placed in its working directory is used as it is, and without one the step
cannot be run as the analysis ran it. The archived scan tables stand as its record, and steps
4 to 9 read them, not the models.

It reads the Ln/Ca reference pair from `habitat/background_scan/refs.fasta`, which the archive
carries, and fetches the two records from UniProt only when that file is absent; either way
the pair must have the digest `docs/data_manifest.sha256` records for `refs.fasta`.

### `relation_cache`, `relation_bodies` and `obt_path_cache`: in the archive

`habitat/omnicrobe_cache/relations/<taxid>.json` is one stored response body per taxon from
the microbe–habitat service the code queries; `habitat/obt_path_cache.csv` is the climb over
the habitat ontology those responses are read against, an `obtid,path` table keyed by ontology
term id with no taxon and no census value. Both are third-party content as retrieved, both are
in the published archive unmodified, under the service's own CC BY terms (§8), and beside them
it carries `habitat/habitat_taxon_calls.csv` and `habitat/omnicrobe_cache/manifest.csv`, which
records which taxon was fetched, from where and when, with the service and ontology releases.

Step 1 reads the stored bodies for every taxon the cache covers, which `manifest.csv` names,
so the archived call table can be recomputed from the bytes it was computed from. The service
is text-mined, unversioned and periodically re-mined: a query made today returns a different
data set, so a step-1 run that fetches is a fresh measurement, and neither cache has a digest
here.

Without the caches, step 1 refuses before doing any work, naming the input, where the layout
puts it, which variable moves it, and that without it the step fetches. The one alternative it
names: prime the cache from directories of already-fetched `<taxid>.json` bodies, as bare
arguments or a semicolon-separated list in `$LNFINDER_RELATION_SEED`. Seeding is not a replay:
an uncovered taxon is fetched live, as is any ontology term the OBT cache does not hold. Cite
the service and the ontology in their own right (§8).

---

## 6. Which of these are results

These files are outputs of the analysis rather than data it was given:

| file | what it discloses |
|---|---|
| `census/final_deduplicated_data.csv` | the census: one row per centroid with its cofactor call, active-site residues and resolved taxonomy |
| `habitat/census_habitat_rerun_v2.csv` | the census table carrying the habitat layer as published |
| `habitat/habitat_taxon_calls.csv` | per-taxon habitat calls, with the census's carrier counts |
| `habitat/background_pqq_scan.csv` | which background taxa carry the enzyme at the calibrated threshold |
| `habitat/background_scan/` records | the calibrated threshold and its measured recall: small files, but fitted quantities |
| `scan/uniform_scan_hits.csv`, `scan/uniform_scan_taxa.csv` | every pool taxon's carrier call under each rule, and the calcium-type comparator's |
| `split/` | the Aquatic split of the usable taxa |
| `model/`, `results/` | the estimates, and the decision for every setting |
| `figure/share_by_setting.csv` | the values the figure draws |
| `determinant/pocket_labels_real.csv` | the per-accession metal label set of the whole census |

The `census/` and `determinant/` files are released with the accompanying publication; the
rest are in the published archive.

This repository carries result values too: `dat/figure/share_by_setting.csv`, the figure
table, and `dat/control_set/control_validation_predictions.csv`, the classifier's call on every
control of the shipped control set.

The rest are not results: `habitat/prokaryote_taxa.csv` is a public taxon list,
`habitat/omnicrobe_cache/manifest.csv` is bookkeeping, `census/firstTry.fa` and
`scan/pool_candidates.*` are public sequence and annotation as retrieved,
`lineage/pool_lineage.csv` is public taxonomy, `census/clusters.uc` and `census/clusters_50.uc`
are clusterings that carry no cofactor claim, and the third-party caches
`habitat/omnicrobe_cache/relations` and `habitat/obt_path_cache.csv` are content as retrieved
(§5).

---

## 7. Which stage needs which file

| stage | reads | writes |
|---|---|---|
| census — `src/scriptLn.jl` | `model_alignment`, `hits_fasta`, `taxdump`, `uc_clusters`, `profile_hmm`; and a sequence database over the network, always | `$LNFINDER_CENSUS_OUT/census_rebuild_<date>/` |
| habitat step 0 — `scripts/prokaryote_background.jl` | the network; on a rerun, its own three outputs (it is resumable) | `pool_taxa`, `pool_background`, `obt_path_cache`, all three in the archive |
| habitat step 1 — `scripts/habitat_reaggregate.jl` | `census_habitat` (or the file `--census` names), `pool_taxa`, `pool_background`, `relation_bodies`, `relation_manifest`, `obt_path_cache` (the three cache inputs are in the archive, §5), and `--no-gates` (§4); a reader's own `--gate-targets` file makes the four reproduction gates only if it carries one `census,,<sha256>,,<note>` row matching the digest of the census read | `habitat_calls` (or `--out`), and `relation_manifest` and `obt_path_cache`, always in place under the data root |
| habitat step 2 — `scripts/background_pqq_scan.jl` | `profile_hmm`, `census_habitat`, `pool_taxa`; plus HMMER and the network | `background_scan_table`, `background_scan_dir` |
| habitat step 3 — `scripts/uniform_scan.py` | `habitat_calls`, `background_scan_table`, `scan_threshold`, `refs.fasta`, `profile_hmm`, `scan/pool_candidates.*`; HMMER `hmmsearch` and `hmmalign`, through WSL on Windows; the network for the two family models, and for the reference pair when `refs.fasta` is absent. With `--from-downloads <dir>`: `habitat_calls`, `background_scan_table`, step 2's bulk downloads, and the two release records, `uniprot_release` and the IPR017512 one beside it, which the downloads' own must equal; a release check that cannot run, for want of either copy, is reported as not run | `scan/uniform_scan_hits.csv`, `uniform_scan_taxa.csv`, `uniform_scan_record.txt` (or `--out`); the extraction mode writes `scan/pool_candidates.*` |
| habitat step 4 — `scripts/lineage.py` | `pool_taxa`, `taxdump`, and the dump's digests in `docs/data_manifest.sha256` | `lineage/pool_lineage.csv` (or `--out`) |
| habitat step 5 — `scripts/aquatic_split.py` | `habitat_calls`, `pool_taxa`, `obt_path_cache`, `relation_bodies`, the archive's `MANIFEST.sha256`, `scan/uniform_scan_taxa.csv` and `uniform_scan_hits.csv`, and the Hypersaline lists in `src/ModuleEnvironmentTools.jl` | `split/` (or `--out`) |
| habitat step 6 — `scripts/lineage_glmm.jl`, in `scripts/lineage_glmm/` | `habitat_calls`, `scan/uniform_scan_taxa.csv`, `lineage/pool_lineage.csv` for the `cheap` and `glmm` modes; the fitted parts, `model/<rule>/parts/`, for `merge`, which refuses a rule that has none | `model/<rule>/` |
| habitat step 7 — `scripts/fixed_effects.py` | `model/uniform_family_TC/analysis_rows.csv` | `model/fixed_effects.csv` |
| habitat step 8 — `scripts/results_tables.py` | `model/<rule>/analysis_rows.csv` and `glmm.csv` for the four rules, `model/uniform_family_TC/ladder.csv`, `model/fixed_effects.csv`, `scan/uniform_scan_taxa.csv` and `uniform_scan_hits.csv`, `split/taxon_split.csv` and `split_rows.csv`, `pool_taxa` | `results/`, and `dat/figure/share_by_setting.csv` in the clone (or `--figure-table`) |
| habitat step 9 — `scripts/share_figure.jl` | `dat/figure/share_by_setting.csv` (or `--table`) | the panel and two files beside it, in `$LNFINDER_FIGDIR` |
| control-set validation | `control_set`, `profile_hmm`; plus HMMER `hmmalign` and the network | its own outputs, where you tell it |

**Step 1 writes into the data root, so give it `--out`.** Its call table goes to
`habitat/habitat_taxon_calls.csv` under the root unless `--out <path>` says otherwise, and that
file is in the archive, its digest is in `docs/data_manifest.sha256`, and it is where steps 3,
5 and 6 start. A run with no `--out` replaces it with a fresh fetch's output, a different data
set (§5), which no re-run brings back.

```
julia --project=. scripts/habitat_reaggregate.jl \
    --no-gates \
    --out <a directory of your own>/habitat_taxon_calls.csv
```

`--out` moves the call table and nothing else: the relation cache's `manifest.csv` is
rewritten in place under the data root either way, and so is the OBT cache, on every run. Both
are in the archive, so run step 1 against a copy of the root or keep your own copy of those
two files. `--census <path>` runs step 1 on a census other than the deposited one; there the
four reproduction gates are declined as not applicable, and the run says so, unless a
`--gate-targets` file declares that census by its sha256 (§4).

Steps 3 to 8 also write under the data root by default. Steps 5 to 8, run on the archived
data, rewrite their tables with the same bytes, the GLMM fits excepted; so do steps 3 and 4
given their binaries, network and dump, step 3 with HMMER 3.4. Those re-runs were made on one
Windows machine, and step 7's `model/fixed_effects.csv` can differ in its last digits on
another BLAS build (§2). Run them against a copy of the root when you want to compare a run
with the archive file by file.

### Which steps need a network

- With the archive in place, steps 5 to 9 run with no network and no external binary; nothing
  in them reaches a service.
- Step 3 needs HMMER and the network: it downloads the two family models unless a checked copy
  is in its working directory, and the reference pair when `refs.fasta` is absent. Step 4
  needs the taxonomy dump (§5). The archive carries both steps' outputs.
- Step 1's two network paths, the relation fetch and the ontology climb, are both answered by
  the archive (§5), bounded by what the cache covers: `manifest.csv` says which taxa those
  are, and a taxon outside it is fetched, which makes that run a fresh measurement.
- Steps 0 and 2 are not offline, and need not be: their outputs are archived. Step 2 also
  needs HMMER, and on Windows WSL.
- The census route is not offline even with the archive: `src/scriptLn.jl` resolves accessions
  against a live service before any other switch applies, so a re-run will not reproduce the
  census byte for byte.
- Nothing here makes the upstream data collection re-runnable: the database search behind
  `census/firstTry.fa`, the proteome pull behind step 0 and the pull behind step 2 all went to
  live services whose contents have moved since.

---

## 8. Third-party content

| item | origin | terms |
|---|---|---|
| `habitat/habitat_taxon_calls.csv`, the habitat-layer columns of `habitat/census_habitat_rerun_v2.csv` and of `habitat/prokaryote_background.csv`, and `habitat/omnicrobe_cache/manifest.csv` | this project's own tables, computed from relations the microbe–habitat service returns, over the habitat ontology those responses are climbed against; the habitat names in them are that ontology's term labels. The manifest is the cache's fetch record, with a relation count per taxon and none of the retrieved content | the tables are the authors'. The service's own stored responses and the ontology extract beside them are redistributed, in the archive and unmodified, under the service's and the ontology's own terms; cite each in its own right |
| `habitat/omnicrobe_cache/relations`, `habitat/obt_path_cache.csv` | response bodies from that service, as retrieved, and the climb over that ontology. Not redistributed in this repository (§5) | the service's own terms and the ontology's own licence; cite each in its own right |
| `census/firstTry.fa`, `habitat/background_scan/refs.fasta`, `scan/pool_candidates.fasta`, `scan/pool_candidates.tsv` | public sequence records and their InterPro annotation, the second being the two calibration reference records as retrieved | the sequence database's own licence (CC BY 4.0 at the time of writing); cite the release |
| `lineage/pool_lineage.csv` | ranks and names from the NCBI taxonomy dump | NCBI Taxonomy is in the public domain; cite it in its own right |
| NCBIfam TIGR03075, TIGR03074 | profile HMMs step 3 downloads from InterPro when it runs (§5); not redistributed here or in the archive | NCBIfam's own terms |
| `census/clusters.uc`, `census/clusters_50.uc` | output of USEARCH 11 | the output is the authors'. The binary is not, and is not redistributed |
| `determinant/pocket_labels_real.csv` | derived from a public structure-prediction archive | that archive's licence (CC BY 4.0 at the time of writing) |
| `structures/structure_accessions.txt` | identifiers only, in sections by archive: the predicted-structure archive and the experimental-structure archive (§5 says which is which) | each archive's own terms; the list itself is the authors' |
| `dat/models/…hmm` | third party, redistributed here unmodified | no licence upstream; see `dat/models/PROVENANCE.md` and `LICENSE` |

Citing LnFinder does not cite any of these. If you use the data, cite each in its own right.
