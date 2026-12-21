# Reproducibility

The long form, moved out of [`README.md`](../README.md), which keeps the summary table.
Read [`docs/DATA.md`](DATA.md) first if you are building a data root.

---

## What is and is not reproducible here

No analysis here runs end to end from a clone alone. Every entry point but the figure needs at
least one of: a large derived input or an earlier stage's output, neither shipped; an external
binary; a live web service; and step 1 a gate-targets file or an explicit refusal of one.

The missing half is the archived data set: one directory under one environment variable,
documented file by file in [`docs/DATA.md`](DATA.md). Part of it is published and part is not
(see [Where the inputs come from](#where-the-inputs-come-from)), so tiers 2 and 3 are partly
available today.

### Tier 1: runs from a clone, offline, with nothing else

| what | command |
|---|---|
| the test suites | `julia --project=. test/runtests.jl` and, with the pinned requirements installed, `python -m unittest discover -s test/python` |
| checking a data root against its recorded checksums | `julia scripts/verify_data.jl` |
| the environment figure — `julia --project=. scripts/share_figure.jl` | no data set: its one input is the table tracked at `dat/figure/share_by_setting.csv`. `$LNFINDER_FIGDIR` must name an existing directory outside `dat/`; the step refuses otherwise, and writes nowhere else |

`verify_data.jl` needs only Julia, with no instantiated environment. With no data root it lists
every file that is missing and exits non-zero.

### Tier 2: clone plus the data set, offline, no external binary

| what | needs |
|---|---|
| step 5, the Aquatic split — `python scripts/aquatic_split.py` | the data set, for the habitat calls, the pool, the ontology path cache, the stored relation bodies, the archive's `MANIFEST.sha256` and the two uniform-scan tables. Seconds |
| step 6, the taxonomy models — `julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl <mode> <jobs>` | its own environment, instantiated once; for `cheap` and `glmm`, the habitat calls, `scan/uniform_scan_taxa.csv` and `lineage/pool_lineage.csv`; for `merge`, the fitted parts under `model/<rule>/parts/`, which the data set carries and without which `merge` refuses. `cheap` and `merge` take seconds; `glmm` fits one GLMM per job, ten minutes to an hour each |
| step 7, the fixed-effect checks — `python scripts/fixed_effects.py` | `model/uniform_family_TC/analysis_rows.csv` |
| step 8, the results table — `python scripts/results_tables.py` | `model/`, the two uniform-scan tables, `split/taxon_split.csv` and `split/split_rows.csv`, and the pool. About two minutes. It also rewrites `dat/figure/share_by_setting.csv` in the clone, whatever the data root; `--figure-table <path>` writes it elsewhere |

In order, from the root of the clone, with the data set unpacked at `$LNFINDER_DATA` and the
Python requirements installed:

```
python scripts/aquatic_split.py
julia --project=scripts/lineage_glmm -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl cheap uniform_family_TC,uniform_family_NC,uniform_any,published
julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl merge uniform_family_TC,uniform_family_NC,uniform_any,published
python scripts/fixed_effects.py
python scripts/results_tables.py
LNFINDER_FIGDIR=<figure directory> julia --project=. scripts/share_figure.jl
```

Each step writes its tables under the data root, over the archived copies. On a copy of the
archive, this sequence rewrote `split/`, the `cheap` tables and `glmm.csv` of every rule under
`model/`, `model/fixed_effects.csv`, `results/results_table.csv` and
`results/bootstrap_seeds.csv` byte for byte, and left the tracked figure table unchanged. That
was on one Windows machine: `model/fixed_effects.csv` holds full-precision estimates from
matrix arithmetic that goes through the BLAS library numpy runs on, so on another build its
last digits can differ ([`docs/DATA.md`](DATA.md) §2). The `merge` above combines the archived
fits; nothing in this sequence fits a GLMM.

To fit the GLMM again rather than merge the archived fits, run the `glmm` mode on a data root
without the rule's `parts/`, giving it the jobs to fit, then merge. The `glmm` mode reads only
`habitat/habitat_taxon_calls.csv`, `scan/uniform_scan_taxa.csv` and
`lineage/pool_lineage.csv`:

```
julia --project=scripts/lineage_glmm scripts/lineage_glmm.jl glmm uniform_family_TC:Host-animal,uniform_family_TC:Cold
```

A job whose part exists is skipped, so several processes can share one job list. The archived
fits cover all ten settings under `uniform_family_TC`, and `Host-plant`, `Terrestrial` and
`Host-animal` under the other three rules. `merge` takes each term's Benjamini–Hochberg q over
the parts present, so a merge of fewer settings than the archived table holds gives other q
values: to compare a refit with the archived `glmm.csv`, put the new parts beside the archived
parts of the other settings in a scratch root before merging. A fit records its run time, so a
fit run again cannot match its archived part byte for byte; refitted this way, the primary
rule's `Cold` part matched its archived part in every other column, and the merge matched the
archived `glmm.csv` in every column but the run times.

### Tier 3: clone plus the data set, plus a network or a binary

| what | needs | note |
|---|---|---|
| control-set validation — `ValidateClassifier.validate(; control_tsv, hmm, ln_ref_acc, ca_ref_acc, …)` | HMMER `hmmalign` on `PATH`, and network (UniProt, plus NCBI for one row) | the only entry point whose data inputs both ship here, the control set and the profile. No command-line driver: load the file in Julia and call the function. Pass one lanthanide-binding and one calcium-binding row from those whose `role` is `reference` (the recorded run used I0JWN7 and P16027); the harness reports whether the column they calibrate is unique. Outputs go where `work_dir` says, and the recorded run's call for every row ships as `dat/control_set/control_validation_predictions.csv` |
| step 0, the background pool — `julia --project=. scripts/prokaryote_background.jl` | network (UniProt reference proteomes, then the habitat service per taxon) | slow and resumable. It writes three files step 1 reads, the taxon pool, the background table and the ontology path cache, all three in the data set. No options; `--help` prints what it reads and writes, and any other argument is refused |
| step 1, the habitat calls — `scripts/habitat_reaggregate.jl` | the data set, which carries the stored OmniCrobe relation responses and the OntoBiotope path cache. Also `--no-gates`, as no gate-targets file is in it, and `--out <path>` pointed **outside the data set**, or the call table overwrites the archived copy | it replays from the stored bodies, so for the taxa the cache covers it needs no network and recomputes the deposited call table from the bytes that table came from; `habitat/omnicrobe_cache/manifest.csv` lists those taxa. Anything outside the cache, a taxon or an ontology term, is fetched live from a re-mined, unversioned service, so those rows are a new measurement. Under `--no-gates` it still makes the gates the method itself fixes (no unresolved ontology path, no failed relation fetch), marks as not checked the gates whose expected values are measurements of the data, declines as not applicable the four gates that re-derive calls the archived census and background tables already carry, and closes by listing what it skipped. [`docs/DATA.md`](DATA.md) §7 has the command and the two files `--out` does not move |
| step 2, the targeted scan — `scripts/background_pqq_scan.jl` | the data set, HMMER `hmmsearch` and `hmmalign`, and network — on Windows also WSL, since HMMER has no native Windows build | several hundred megabytes of downloads, and its outputs are in the data set, so you need not run it |
| step 3, the uniform scan — `python scripts/uniform_scan.py` | the data set, HMMER `hmmsearch` and `hmmalign` (on Windows through WSL), and the network for the two NCBIfam models, and for the reference pair when `habitat/background_scan/refs.fasta`, which the data set carries, is absent | its two tables are in the data set. They were made with HMMER 3.4 (Aug 2023), and run with that version on a copy of the archive alone it rewrote both byte for byte; its run record names the version `hmmsearch` reports. Two of its four anchors need step 2's working files and are reported as not run without them. `--from-downloads <dir>` rebuilds `scan/pool_candidates.*` from step 2's bulk downloads, which are not archived |
| step 4, the lineage — `python scripts/lineage.py` | the data set, and an NCBI taxonomy dump ([`docs/DATA.md`](DATA.md) §5) | its table is in the data set. Run on the recorded dump it rewrote the table byte for byte; it refuses another snapshot unless given `--allow-other-dump`, and then writes that snapshot's lineage |
| the census — `julia --project=. src/scriptLn.jl` | the data set, plus an alignment you regenerate with HMMER and a taxonomy dump you re-fetch (both in [`docs/DATA.md`](DATA.md) §5), plus network, and `$LNFINDER_CENSUS_OUT` naming a directory outside the clone | not offline even with the data set: it resolves accessions against a live service before any other switch applies, so a re-run will not reproduce the census byte for byte. `EXPECTED_CENTROIDS=33428` stops it if the clustering yields another centroid count |

### Tier 4: not reproducible from this repository, with or without the data set

| stage | entry point | what is missing |
|---|---|---|
| determinants and structures | not in this repository | the sequence-and-structure route for what distinguishes the two classes beyond the active-site residue: neither its modules nor a driver for them is in this release, and its label table is not in the published archive either |
| phylogeny | not in this repository | no script here builds a tree, and the Newick utilities that pruned and rooted the trees built elsewhere are not in this release either |

### Where the inputs come from

Every input the analysis reads and this repository does not carry lives under one data root:
`$LNFINDER_DATA`, or `dat/` in the clone when that is unset. The archived data set unpacks to a
single folder, `zenodo/`; point the root at that folder and every path it carries is satisfied.
Step 1's gate targets alone are passed on the command line (below). [`docs/DATA.md`](DATA.md)
§5 has what the data set lacks and what each step does without it.

| variable | what it names |
|---|---|
| `LNFINDER_DATA` | the data root. One variable moves every input |
| `LNFINDER_AFA` | the alignment of the search sequences to the profile, if kept outside the root. The one input you regenerate yourself, with one HMMER command |
| `LNFINDER_TAXDUMP` | an unpacked NCBI taxonomy dump, if kept outside the root, read by the census driver and step 4; dumps are commonly shared between projects, hence a variable of its own |
| `LNFINDER_CENSUS_OUT` | where a census run writes. Not an input. Pick a directory **outside** the clone, so a census table and its manifest cannot land among tracked files |
| `LNFINDER_FIGDIR` | the directory step 9 draws the panel into. Not an input; it has no default, and step 9 neither creates it nor accepts one under `dat/` |
| `LNFINDER_RELATION_SEED` | semicolon-separated directories of already-fetched habitat response bodies, priming step 1's relation cache so those taxa are read from disk. Bare arguments to step 1 do the same |

Those six are the whole `LNFINDER_*` set. The census driver reads two more without the prefix:
`RUN_HABITAT` (`false` turns off its habitat layer, its only per-taxon network route besides
accession resolution) and `EXPECTED_CENTROIDS` (checked against its centroid count). Eight in
all, declared in `src/ModuleDataInputs.jl`; two tests fail the build on a ninth in a Julia
script, one scanning for the `LNFINDER_` prefix and one for every environment-variable read by
name. The Python steps read `LNFINDER_DATA` and, in step 4, `LNFINDER_TAXDUMP`, and a third
test fails the build if one reads any other.

A step that cannot find an input it resolved from the root refuses before doing any work, naming
the input, where in the layout it looked and the variable that moves it (a path you typed is
reported as you typed it). A Julia step says it in these words; [`docs/DATA.md`](DATA.md) has
what every file is, which stage reads it, how to rebuild what the archive does not carry, and
which of them are results.

```
LnFinder: the required input "census_habitat" is not there.
  what it is:  the census table carrying the habitat layer, one row per sequence
  read by:     habitat steps 1 and 2
  looked for:  habitat/census_habitat_rerun_v2.csv, under the data root
  data root:   $LNFINDER_DATA when that is set; dat/ in the clone when it is not
  This repository does not carry that file;
  docs/DATA.md says which stage reads it and how to obtain or rebuild it.
```

Step 1's gate targets are passed on the command line deliberately. `--gate-targets` names a
file whose expected values are measurements of the data, so the code holds no constant for
them; given neither the file nor an explicit refusal (`--no-gates`), step 1 refuses to run
instead of skipping the check. The data set carries no gate-targets file: step 1 runs on the
archived census with `--no-gates` (Tier 3 above).

### The archived data set

Part of it is published. The habitat route's inputs and the environment analysis built on them
are deposited and open at [doi:10.5281/zenodo.23667326](https://doi.org/10.5281/zenodo.23667326),
under CC BY 4.0, and this code reads the version
[doi:10.5281/zenodo.25497010](https://doi.org/10.5281/zenodo.25497010). The `census/`,
`determinant/` and `structures/` trees are not: several of those files are results of the
analysis this software was written for, so they are released with the accompanying publication
and not before. Their layout is fixed and the code reads it, and
[`docs/data_manifest.sha256`](data_manifest.sha256) already carries a digest for every archived
file except the named exceptions, whose reasons are in [`docs/DATA.md`](DATA.md) §2.

The stored relation responses, one per taxon, carry no digest in the repository's record: the
archive's own manifest records every one, and the repository's record digests the cache's
`manifest.csv` instead, which says which taxa were fetched, by which route and when.

The shipped record is a second, independent one, so a data root can be checked against this
repository and not only against itself. With both present, `verify_data.jl` checks the
archive's, then cross-checks this one, and fails if they disagree or if the root lacks a file
this one requires:

```
julia scripts/verify_data.jl --root <path>
```

Not everything the analysis read can be rebuilt from public databases. `census/firstTry.fa` is
the sequence set an `hmmsearch` returned from a database that has changed since; the
clusterings need a proprietary binary that is not redistributed; the habitat relation cache is
a frozen snapshot of a re-mined service, so a fresh fetch returns different data; and the
uniform scan's candidates came from bulk downloads of one release of the sequence database.
That is why the snapshot is deposited alongside the call table step 1 computed from it
(Tier 3 above), and the candidate set alongside the scan that reads it.

---
