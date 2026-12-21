# TOOLING: what the code does

Method documentation for LnFinder: the algorithms, the order they run in, the parameters, and
the external tools and services. No count, effect size, accuracy or fitted threshold from a
run appears below; where a default is calibrated from data, this document says how it is
calibrated and where the calibrated value is recorded.

For what can and cannot be re-run from this repository, see `README.md`.

---

## 0. Software environment

| | |
|---|---|
| Language | Julia, floor declared in `Project.toml` as `[compat] julia = "1.12"`; Python 3.12 for steps 3, 4, 5, 7 and 8 |
| Dependencies | declared in `Project.toml`, resolved exactly in `Manifest.toml`; numpy, pandas and scipy pinned in `requirements.txt`; the GLMM's own environment in `scripts/lineage_glmm/` |
| Install | `julia --project=. -e 'using Pkg; Pkg.instantiate()'`; `python -m pip install -r requirements.txt`; for the GLMM, `julia --project=scripts/lineage_glmm -e 'using Pkg; Pkg.instantiate()'` |
| Tests | `julia --project=. test/runtests.jl` and `python -m unittest discover -s test/python` — offline, no external binary |

`Manifest.toml` ships on purpose: it pins the exact package closure. It was resolved on Julia
1.12, and on an older minor version `instantiate` fails on the standard-library set, not on
anything here. To use a different Julia, delete `Manifest.toml` and re-resolve; the package
versions then float.

The GLMM of step 6 runs in an environment of its own, `scripts/lineage_glmm/`, whose
`Project.toml` and `Manifest.toml` are the ones the archived fits were made with.
MixedModels.jl and Distributions.jl are dependencies of no other step, so they stay out of the
package's environment (§7.3). That environment also keeps two direct dependencies the script
does not use, CategoricalArrays and GLM, because it was copied unchanged rather than resolved
again.

The Python steps use the standard library and the three pinned packages. numpy does not
promise the same random draws across versions, and the bootstrap intervals of step 8 come from
those draws, so another numpy may give other intervals from the same seeds.

Every invocation is written `julia --project=<environment> …`, and the test suite fails the
build if a version-manager-only invocation appears in a Julia file under `src/`, `scripts/` or
`test/`, in `README.md`, in any of the four documents under `docs/`, in
`dat/models/PROVENANCE.md` or in the CI workflow.

---

## 1. The cofactor call

### 1.1 The equivalence being applied

PQQ-dependent alcohol dehydrogenases of the methanol/ethanol family hold either a lanthanide
or a calcium ion, and the difference is legible in sequence:

| active-site residues at the calibrated column | call |
|---|---|
| `D-x-D` (Asp, any, Asp) | lanthanide |
| `D-x-[ATS]` (Asp, any, Ala/Thr/Ser) | calcium |
| a gap at any of the three positions | gap — no call |
| anything else | unknown — no call |

A sequence whose model string ends before the column is truncated, also no call.
`src/ModuleHmmer.jl` applies the rule residue by residue: `calibrate_active_site` finds the
column (§1.3), `parse_hmmalign_results` reads every aligned sequence there. The same two
patterns, in PROSITE notation, are matched with `BioSequences.jl` in
`src/ModuleMotifSearch.jl` (`classify_pqq_adh`), which searches a whole sequence and answers a
different question: whether the motif occurs anywhere.

The rule is the published lanthanide-switch equivalence (Voutsinos et al. 2025,
doi:10.1093/ismejo/wraf057). Its structural basis, the additional aspartate two positions
downstream of a conserved one where calcium enzymes carry Ala, Ser or Thr, is cited in
`src/ModuleHmmer.jl` to Good et al. 2020 (doi:10.1074/jbc.RA120.013227). This repository adds
reading the rule at a calibrated model column instead of a sequence position, a harness
measuring whether it recovers the cofactor on enzymes whose cofactor is known, and the tooling
around the call.

### 1.2 Model coordinates

A residue's position differs between sequences, so the call is read at a profile-HMM column.
`hmmalign` writes `afa`, where upper-case characters and `-` are match-state columns and
lower-case characters are insertions; `src/ModuleHmmer.jl` strips the insertions, making the
remaining index the model coordinate, identical across every aligned sequence.

The profile is `dat/models/methanol_dehydrogenase_pqq_xoxF_mxaF.hmm`, third-party and
documented in `dat/models/PROVENANCE.md`. It carries no GA/TC/NC cutoff, so it sets no
inclusion threshold; a threshold belongs to the search command, and the background search
calibrates and records its own (§4.2).

### 1.3 Calibrating the active-site column

`calibrate_active_site` takes the first two sequences of the alignment, one enzyme known to
bind a lanthanide and one known to bind calcium, and returns the first model column where the
first reads `D-x-D` and the second `D-x-[ATS]`. Which two records those are is the caller's
decision, never read from a data file: the census driver (`src/scriptLn.jl`) calls
`calibrate_active_site(paths.afa)` on a FASTA that carries the pair first, while `validate`
and `validate_from_afa` (`src/validate_classifier.jl`) are told accessions, as `ln_ref_acc`
and `ca_ref_acc`, and `reorder_references!` moves those records to the top first, so record
order cannot decide what a run calibrated on. The background scan takes that route with the
pair fixed in its own source (`LN_REF`, `CA_REF`, §9). Either way a run states what it
calibrated on.

The column is a property of the profile and those two sequences, computed at the start of
every run, written into its output, hard-coded nowhere. If more than one column satisfies both
patterns, the first is not necessarily the catalytic one and every downstream call inherits
the choice; `diagnose_calibration` counts those collision columns.

### 1.4 Control-set validation

The call is validated against `dat/control_set/known_cofactor_mdhs.tsv`, whose every row is a
factual claim about a published enzyme: accession, gene, organism, domain, the metal, a
one-line statement of the evidence, the citation, any PDB entries holding that metal, and the
row's provenance. Its header documents the schema in full.

Rows marked `reference` are calibration references, passed by accession (`ln_ref_acc`,
`ca_ref_acc`); none enters a held-out stratum, so none can flatter the held-out result, and
they are reported in a `reference` stratum of their own and in the evaluation over all rows.
Only rows marked `test` enter a held-out accuracy. Evidence tiers, strongest first:

| tier | meaning |
|---|---|
| `ref` | a reference row; belongs to no held-out stratum |
| `A` | direct determination for this protein: the metal resolved in a crystal structure of the enzyme itself, or measured in or required by the purified enzyme |
| `B` | indirect but gene specific: expression, deletion mutant or growth evidence ties this gene to a Ca- or Ln-dependent activity, but no metal was measured in, reconstituted into or shown to be required by the purified enzyme |
| `C` | homology only: the cofactor is inherited from close relatives and was never measured for this protein |
| `X` | contested; reported with its call and excluded from every accuracy |

`ValidateClassifier.validate` loads the table, fetches each sequence from its database of
record (UniProtKB by default; a row's `source` column can route it elsewhere, and a deleted
entry is fetched from UniParc under the UniParc id the row's evidence cell also names), aligns
with `hmmalign`, refuses rather than scores an alignment whose match-column count differs from
the profile's `LENG`, moves the two reference rows to the top, runs the calibration
diagnostic, calibrates, then reads and scores the call at that column for every row.
`validate_from_afa` is the same tail from an alignment made elsewhere, which takes HMMER off
the critical path.

Reported: sensitivity, specificity and accuracy over all scorable rows and over the held-out
rows alone, a per-stratum summary, and exact (binomial) confidence intervals. A gap, unknown
or truncated call counts as a misclassification of the row's known cofactor; a contested row
is listed with its call and never scored. Each run writes a fetch manifest beside the
predictions: which accession resolved to what, from which database, with the release header
the service reported. Close relatives are not independent, so held-out sequences are clustered
by single linkage on pairwise identity over the match columns, 0.9 in both entry points
(`identity_clusters` takes another as `threshold`), and the cluster count is reported beside
the row count.

This measures whether the residue rule recovers the cofactor experiment reports on labelled
proteins. It establishes the cofactor of no uncharacterised sequence; that needs structure and
measurement.

---

## 2. The census pipeline

`src/scriptLn.jl` is the top-level driver: one linear pass from an alignment of search hits to
a census table with taxonomy and habitat attached. It reads every large input by name from the
data root (`$LNFINDER_DATA`, see [DATA.md](DATA.md)), where `LNFINDER_AFA` and
`LNFINDER_TAXDUMP` can move two of them; a missing input stops the run, naming the input,
where the layout expects it and which variable moves it. It writes under
`LNFINDER_CENSUS_OUT`, which has no default.

The census begins from the sequences in `census/firstTry.fa` (`hits_fasta`), the hits of an
`hmmsearch` with the shipped profile run outside this repository, and from their alignment to
the profile (`model_alignment`, which `hmmalign` regenerates from them; [DATA.md](DATA.md) §5).
Its per-residue and per-sequence tables come from `src/ModuleSequenceTools.jl`:
`count_residues_per_position` tabulates residue counts by model column across an aligned set,
`export_tree_fasta` writes the per-class FASTA a tree is built from elsewhere. That module has
no suite of its own; the census driver is its only caller.

1. Calibrate the active-site column on the alignment (§1.3).
2. Classify every aligned hit at that column (§1.1).
3. Dereplicate to cluster centroids. Clustering runs outside this repository with USEARCH
   `-cluster_fast` at 90 % identity; the census reads the `-uc` file. The identity is
   `DEDUP_ID` (0.90), beside `USEARCH_CMD`, which documents the clustering command. That
   command is never run from here, so the two are kept in step by hand and the manifest
   records both. `EXPECTED_CENTROIDS` optionally aborts a rebuild unless the clustering yields
   exactly the recorded centroid count.
4. Resolve taxonomy: each centroid's accession to a TaxID over UniProt, its lineage from an
   unpacked NCBI taxonomy dump (§3.1).
5. Attach habitat (§3.2). `RUN_HABITAT=false` skips it, for runs that need only the census
   table.
6. Write the census and its manifest, then compute statistics.

Two ordering rules are load-bearing. The full census and its TOML manifest are written before
anything is filtered, since rows without a TaxID, a kingdom or a habitat belong to the census
and dropping them before the write makes exclusions unauditable. And nothing mutates the table
after that write, every analysis subset being built with `filter`.

The manifest records each input's path and SHA-256, or an explicit marker when a file was
absent, so a missing input records itself instead of aborting a run whose census is already
written. It also records the run date, the calibrated column (§1.3), the dereplication
settings, the UniProt release the TaxIDs were resolved against, the taxonomy dump's own
provenance (`taxdump_provenance` reads the dump's release files and digests) and the versions
of the direct dependencies. A census is never overwritten: the driver refuses to start if the
output file exists.

---

## 3. Annotation layers

### 3.1 Taxonomy (`src/ModuleTaxonomyTools.jl`)

The NCBI taxonomy dump is loaded into parent/rank/name maps plus the merged and deleted id
lists. Two dump facts are handled explicitly, because both silently corrupt a kingdom column.
NCBI reorganised the top of the taxonomy in March 2025: `superkingdom` became `domain`, a real
`kingdom` rank was inserted below it, and viruses moved under an acellular root. Both vintages
are handled, and NCBI's own `kingdom` rank is deliberately not used. And a merged TaxID is
followed to its successor, a deleted one reported as deleted rather than dropped.
`append_taxonomy!` refuses to return a census whose kingdom column is mostly empty, so a
dump-vintage mismatch stops the run.

The TaxIDs come from UniProt, over three stateless requests (`src/ModuleAccessionMapper.jl`,
`resolve_taxids`), issued one at a time and paced: a UniProtKB search, 100 accessions per
request (`SEARCH_BLOCK`, the service's own cap on one query), which gives live entries their
organism and hands back a UniParc id for every deleted one; UniParc, for a deleted entry whose
record names a single organism and where the accession reappears on that record; and, for a
record shared between organisms, the accession's own cross-reference on it. UniParc's
`commonTaxonId` is never a fallback, and the route uses neither UniProt's id-mapping jobs nor
its stream endpoints, both named in robots.txt.

Every search block is checked against the accessions asked for; a short block is asked once
more, and one still short, or naming an accession nobody asked for, stops the run. A ledger
accounts for every accession against the output table, and the run stops when UniParc resolves
fewer than 98% of the deleted entries (`min_rescue_frac`). Each row records the UniProt
release the service reported. `accession_taxid_cache.csv`, in the run's output directory,
holds only established resolutions and is written after every check has passed; the third
request is checkpointed per UniParc record and accession in `uniparc_xref_cache.csv` beside
it, keeping only answers shown to be complete; and accessions still unresolved go to
`unresolved_accessions.csv` before the 98% floor is checked. Status decides the retry policy
(§9): a 5xx is retried; a 429 is waited out at most three times per request, a fourth stopping
the run; any other status, a redirect included, stops the run at once.

Two steps use a stream route. Step 0 (`scripts/prokaryote_background.jl`) asks
`https://rest.uniprot.org/proteomes/stream?query=` for a domain's reference-proteome taxa, and
step 2 (`scripts/background_pqq_scan.jl`) asks it for a sampled taxon's reference proteome and
`https://rest.uniprot.org/uniprotkb/stream?query=` for that proteome's sequences, one taxon at
a time, writing each answer to a file it reuses. Read on 2026-09-23,
`https://rest.uniprot.org/robots.txt` disallows `/docs/`, `/idmapping/`, and a
`/<dataset>/stream/` path per dataset, `/proteomes/stream/` and `/uniprotkb/stream/` among
them; those patterns end in a slash and these two routes carry a query string in its place, so
the requests fall outside the literal prefixes while asking of the same endpoints. No route
here submits an id-mapping job.

### 3.2 Habitat (`src/ModuleEnvironmentTools.jl`)

Habitat comes from OmniCrobe, which text-mines habitat relations from published work and
expresses each habitat as an OntoBiotope (OBT) term. Two consequences shape the method. A raw
habitat tally measures research effort, so every quantity downstream is a comparison against a
denominator computed from the same source (§4). And a term is a node in an ontology: it is
climbed to its OBT root path, and the path decides the category. A run writes the climb to
`habitat/obt_path_cache.csv` under the data root (see [DATA.md](DATA.md)) and every later run
on that root reads it. The data set carries that cache, unmodified; on a root without it the
climb goes back to the network term by term.

Mapping rules:

| step | rule |
|---|---|
| habitat type | the term's OBT path is tested against a table of branch ids, in order, first match wins. The specific branches (aquatic, terrestrial, geological, host-associated, anthropogenic, …) are tested first |
| habitat chemistry | a second, non-exclusive set of condition ids (e.g. thermal, saline). A taxon may carry several, or none; these are flags and do not partition the taxa |
| isolation sources | terms recording where a strain was *obtained* instead of where it lives. They are commoner in a background drawn from culture collections, so leaving them in manufactures a fake depletion. The primary rule drops them term by term, keeping a taxon that also has genuine habitat terms; the legacy rule drops the whole taxon |
| generic terms | terms too general to carry information are excluded from the winner decision |
| distinct-term cap | at most `MAX_DISTINCT` (50) distinct terms per taxon enter the tally |
| ties | on a tied deciding tally the taxon is split between the categories with weight 1/k |

The branch table is built from the OBT paths actually returned for the terms in the data, and
each entry carries the ontology's own label for the id it names, so a mapping can be checked
against the source without a network call. Several entries carry a comment saying why a branch
is split by child instead of labelled at the parent; those comments are part of the method.

### 3.3 The habitat call table (`scripts/habitat_reaggregate.jl`, pipeline step 1)

A habitat number from a live re-fetch depends on what the service answers that afternoon, on
whether the fetch succeeds at all (a failed fetch enters the analysis as the ecological
statement "this organism has no known habitat"), and on dictionary iteration order where two
categories tie. The remedy is to freeze the inputs: a run stores the raw response bodies per
taxon under `habitat/omnicrobe_cache/relations/` in the data root and the ontology climb in
the OBT cache, then computes every rule variant from those same bytes in one pass, so for
whoever holds that cache a re-run with the network unplugged reproduces the table exactly.

The bodies and the OBT cache are third-party response content. The data set carries them
unmodified, under the service's and the ontology's own terms, beside this step's output, the
call table the later steps read, and the cache's manifest, so a run on the archive replays the
bytes the call table was computed from, for every taxon the manifest names; step 5 reads the
bodies too. A run that starts without the cache fetches, and what it fetches is a new
measurement. The manifest stamps each body with where it came from and when, and with the
service and ontology releases, which are constants in the script (`OMNICROBE_RELEASE`,
`OBT_RELEASE`), not values read from the responses. A taxon missing from the cache is fetched
live, one at a time, under the retry rule in §9; a failed fetch is recorded as a failed fetch,
never as a taxon with no habitat.

The output is one row per (configuration, taxon): the winning category, the raw distinct-term
and mention tallies per type, the 1/k tie weights, the non-exclusive chemistry flags and the
isolation/generic bookkeeping, so no downstream rule variant costs a refetch. `primary` is the
rule this release computes with. `legacy` reproduces the rule the census and background-pool
tables carry their calls under, so those calls can be re-derived and diffed field by field.
The rest each move exactly one axis off `primary`; they stay in the archived table, and no
step of this release reads them.

Three kinds of gate stand between a run and its outputs. Method gates, whose expected value is
a requirement of the method, are checked on every run: no ontology path missing after the
fill, no failed relation fetch. Measured gates, whose expected value is a *measurement of the
dataset*, are coverage and isolation-term recovery under `primary`; such a value is never
typed into the code but arrives in a `--gate-targets` file, one row per gate with a note
saying where its number came from, and a run given no such file is refused unless `--no-gates`
says so, under which each measured gate that is not also a reproduction gate prints NOT
CHECKED.

The four reproduction gates have the `legacy` configuration re-derive the calls the census and
the background pool carry in their own habitat columns, habitat type and chemistry, on the
census's lanthanide arm and on the background, and compare them taxon by taxon. That is a
question about the census those calls were made on; asked of another census it is a different
test, one an honest run could fail and whose pass would read as evidence that two censuses
agree. So the four are evaluated only when the `--gate-targets` file declares, by SHA-256
digest, the census they were written for (one row `census,,<sha256>,,<note>`: no gate named,
no tolerance, a note required; the run prints the digest it read as `Census sha256:`) and the
census read has that digest. Otherwise each is declined, printing NOT APPLICABLE with the
reason, and still counts as reached for the check that every declared gate was evaluated, so
declining one cannot hide a deleted one.

A run's closing line says which gates it did not make. Step 1 on the deposited census runs
with `--no-gates` ([DATA.md](DATA.md) §4), so only the method gates are made.
`--census <path>` runs the step on another census and the report names the file read. Taxa with no
phylum are counted per analysed arm in the report and not gated here; the later steps count a
taxon as usable only when it has a phylum (§7.1). Outputs go to a `_staging` directory beside
their destinations and move into place only if every gate passed.

---

## 4. The pool and the targeted scan

### 4.1 The denominator (`scripts/prokaryote_background.jl`, step 0)

"Where do the carriers live?" needs a set of comparable organisms, every one put through the
identical pipeline. The pool is UniProt reference proteomes for Bacteria and Archaea, which
UniProt deduplicates to roughly one per species group, the sampling-frequency correction
wanted. Every comparison of the analysis is between pool taxa (§7.1), so both sides share the
pool's strongest bias, that only cultured, sequenced, named organisms are represented. Each
taxon's lineage is fetched alongside its identifier; for a taxon outside the census, its phylum
is the top rank of the taxonomy models (§7.1). Above a pool-size cap the taxa are subsampled
with a recorded seed; cap, subsample size and seed are named constants (`MAX_TAXA`,
`SUBSAMPLE`, `SEED`). The run is resumable: taxa already in the output are skipped.

### 4.2 Carriers hiding in the frame (`scripts/background_pqq_scan.jl`, step 2)

The background is the sampling frame minus the census: reference-proteome prokaryotes that do
not carry the enzyme family. Subtracting by taxonomy alone leaves a known contaminant, since a
taxon can be outside the census for having no such enzyme or because the census search did not
see the one it has (a proteome released later, an entry whose TaxID moved, a sequence below
the census threshold). Those carriers sit in the comparator arm and bias every contrast toward
the null, and nothing else in the pipeline asks whether a background taxon has the gene. This
step asks, with the census profile itself.

Fetching every background proteome is several gigabytes for a question about one domain
family, so the search space is narrowed first, to the UniProtKB entries InterPro places in
either of two entries:

| InterPro entry | what it is |
|---|---|
| IPR011047 | quinoprotein alcohol dehydrogenase-like superfamily (homologous superfamily) |
| IPR017512 | PQQ-dependent dehydrogenase, methanol/ethanol family (family) |

The union is taken by accession, locally. The superfamily alone is not enough: InterPro
annotates some family members without the superfamily entry, and under a superfamily-only
prefilter such a taxon never reaches the search and comes out with zero hits however
permissive the cutoff. Whether the union's entries reach the cutoff is measured. Each download
keeps its own release record, and the run stops if the two halves came from different
UniProtKB releases.

The search is `hmmsearch` with the shipped profile at a bit-score cutoff, writing a `--tblout`
table the script parses. On Windows the invocation goes through WSL with the paths translated,
HMMER having no native Windows build; on Linux and macOS `hmmsearch` is called directly, with
the same option line. See the platform note in `README.md`. The cutoff is calibrated at run
time, a hand-picked bit score being unreproducible: it is set from the distribution of the
census accessions' own scores against the same profile by a named rule
(`calibration_threshold(scores; rule = :p1)`, the first percentile), written to a record file
beside the scan output and reported by the run. It is no constant of this repository.
`--threshold` sets another, and the run records that it did.

The prefilter is an assumption, so it is measured. A sample of frame taxa has its full
reference proteome downloaded and searched at the same cutoff; of the taxa the full search
flags, the share the prefilter also flags is the measured recall. The sample is the first *n*
draws of one seeded permutation of the frame, so a larger sample keeps every taxon a smaller
one drew, and the run checks that against the sample column of an earlier scan table. A sample
in which the full search flags nothing is recorded as a miss: it measured no recall at all.
The run records the observed rate and a Clopper–Pearson lower bound on it, because "does the
prefilter find what the full search finds" and "does the remaining background hold no missed
carrier" are different questions. The bars it is held to (`MIN_RECOVERY`, `MIN_RECALL`) and
the confidence level of the bound (`RECALL_ALPHA`) are constants fixed before a run, as plan
parameters rather than measurements. A run that misses promotes nothing.

Acceptance also requires five named frame taxa to come out flagged, one row each against a bar
of one (`POSITIVE_CONTROLS`). They were not drawn from the literature, and this release claims
no published cofactor measurement for any of them. Each was selected from public UniProt
annotation: a frame taxon, in the reference-proteome pool and absent from the census, with a
UniProtKB entry of at least `MIN_FAMILY_LEN` residues annotated to InterPro IPR017512, the
methanol/ethanol family, under that exact TaxID. The five entries are `A0ABM9ICZ5` (TaxID
591154), `A0ABX7PVQ1` (511746), `A0ABU0I1Z8` (418708), `A0ABU0LS59` (217069) and `A0ABQ2ZAD6`
(980347), named in the script beside the taxa they select.

Two things decide how a PASS reads. The list was fixed before this search was first run, so it
cannot have been read off the scan's own output, and these five neither top nor order its hit
counts or bit scores. And because the criterion is annotation, the check asks whether this
prefilter and this profile recover what public annotation already claims: a wiring check on
the search, and **not evidence about these organisms' cofactors**, those five annotations being
themselves inferred from homology. One of the five species is the subject of a published
lanthanide-in-the-active-site determination, but for a different strain, and a different
TaxID, than the one used here; see the note above the constant, and
`dat/control_set/known_cofactor_mdhs.tsv`, which carries that evidence against the strain's
own accession. That note also states, taxon by taxon and with DOIs, what the literature does
and does not establish for each of the five, including, for one, published evidence against
growth on methanol from an assay that could not have detected a lanthanide-dependent enzyme.
The acceptance row of a control present in the frame says what its hit count measures:
sequence presence only, not that the organism is methylotrophic.

This step searches the frame only. Step 3 (§6.1) runs the same route over the whole pool and,
over this step's frame, checks itself against this step's table.

---

## 5. Where the numbers come from

Two conventions run through every analysis script.

No data literal in what a script reports. Counts, shares, coverages, releases and test
statistics are computed or read at run time, written to a table, and read back out of it for
the closing report. Where a script types a count or an outcome in, it is a guard that stops
the run when the data set is not the one the analysis ran on (`EXPECTED_USABLE`, §7.1; the
decision guard, §7.5), never a value it reports. Step 8 has two exceptions, both in the words
of its definitions rather than in its values. The definitions of the carrier rules name the
threshold, the column and the family cutoffs as text, where step 3's record and the model files
hold them. And the reason it writes for `Host-plant` says, in words fixed in the script, what
the reference rules show; that sentence was checked against the archived GLMM rows and is not
re-checked on other data. The reason it writes for a setting that holds is checked on every
run, and the run stops where it would not be true.

Estimators, rules and parsers live in one place: the taxonomy models in
`scripts/lineage_glmm.jl`, the fixed-effect checks in `scripts/fixed_effects.py`, the
bootstrap, the decision and every row of the results table in `scripts/results_tables.py`, and
each persisted record format read by its own producer's reader.

---

## 6. The carriers and their lineage (steps 3 and 4)

### 6.1 One scan for every pool taxon (`scripts/uniform_scan.py`, step 3)

The habitat tables call a pool taxon from one of two measurements: a taxon the census
registered from the census's 90 %-identity centroids, and any other taxon from step 2's
targeted scan (§4.2). A pool taxon that is in the census through some other centroid, but
whose own lanthanide-type enzyme sits inside a congener's cluster, was never scanned, and
counts as a non-carrier. This step runs step 2's route over every pool taxon instead, so that
every taxon is measured the same way.

The candidates are the UniProtKB entries in either InterPro entry of §4.2 under the taxon's
exact TaxID, from step 2's downloads. `--from-downloads <dir>` extracts them once into
`scan/pool_candidates.fasta` and `scan/pool_candidates.tsv` (accession, TaxID, length,
InterPro entries), after checking that the downloads' release records, where present, are
the bytes of the archived ones. A normal run reads those two files under the data root, so it needs none of the
bulk downloads.

A hit is a candidate whose full-sequence score against the shipped profile reaches the
threshold step 2 calibrated. The threshold and the active-site column are read from step 2's
record, `habitat/background_scan/threshold.txt`, and never typed in, and the run stops unless
the profile's SHA-256 is the one that record names, since a threshold belongs to one model.
The hits are aligned to the profile behind step 2's reference pair, the lanthanide-type
reference first (§1.3); the calibrated column has to be the recorded one, and the call is
read there as step 2 reads it (§1.1).

HMMER runs through WSL on Windows, with the paths translated, and directly elsewhere, as in
step 2, without a shell in between; a missing HMMER is refused before any work. Every output
is written to `<name>.part` and renamed, so a killed run leaves no file that looks finished.
Under the data root the step writes `scan/uniform_scan_hits.csv` (one row per hit),
`scan/uniform_scan_taxa.csv` (one row per pool taxon, with a `carrier_<rule>` column per
carrier rule) and `scan/uniform_scan_record.txt`; its HMMER working files and the models it
fetched go to `scan/uniform_scan_work/` (`--work` moves them).

### 6.2 The family test

The census profile also scores members of neighbouring PQQ-dependent families above the
threshold, glucose dehydrogenases among them, so an Asp-x-Asp hit is not yet a member of the
methanol/ethanol family. Every hit is scored with `hmmsearch` against two NCBIfam models,
TIGR03075 (the methanol/ethanol family, the model behind IPR017512) and TIGR03074 (membrane
glucose/quinate/shikimate dehydrogenase), and given the first band that applies. The cutoffs
are the models' own, read from the TC and NC lines of the model files.

| band | rule |
|---|---|
| `family_TC` | the TIGR03075 full-sequence score is at or above its trusted cutoff |
| `glucoseDH_like` | TIGR03074 scores higher than TIGR03075 |
| `family_NC` | the TIGR03075 score is at or above its noise cutoff |
| `weak` | the rest |

The carrier rules read the bands. `uniform_family_TC`, the primary rule, needs an Asp-x-Asp
hit in `family_TC`; `uniform_family_NC` one in `family_TC` or `family_NC`; `uniform_any` any
Asp-x-Asp hit; and `published` is the deposited call, the census's for a census taxon and step
2's otherwise. The other three are reported beside the primary rule, never instead of it. The
calcium-type comparator is the primary rule with Asp-x-[ATS] in place of Asp-x-Asp.

Neither model is redistributed, here or in the archive. The step downloads each from the
InterPro API, `https://www.ebi.ac.uk/interpro/api/entry/ncbifam/<accession>/?annotation=hmm`,
which serves it gzipped, checks the decompressed file against the SHA-256 the analysis used
(`FAMILY_MODELS`), stops on any difference, and keeps the checked copy in its working
directory for the next run. The copies the analysis used are TIGR03075.1 and TIGR03074.1,
`HMMER3/f [3.1b2]` files whose `DATE` lines read 2 November 2018. If InterPro comes to serve
other bytes, a copy with the recorded digest placed in the working directory is used as it
is; without one the step cannot be run as the analysis ran it, and the archived scan tables,
which every later step reads, stand as its record. The reference pair is read from
`refs.fasta` in step 2's directory, which the archive carries, else from a checked copy in the
working directory, else fetched from UniProt, and whichever it is must have the digest
`docs/data_manifest.sha256` records for `refs.fasta`.

### 6.3 Anchors

Before anything is written, the step checks itself against step 2 over step 2's frame, the
taxa step 2 searched, and stops on the first check that fails:

- A1: the frame's candidates are step 2's `candidates.fasta`, exactly;
- A2: the frame's hits are step 2's, the same accessions with bit scores within 0.05;
- A3: the calibrated column is the column of step 2's `threshold.txt`;
- A4: every frame taxon's metal classes are its `hit_classes` in
  `habitat/background_pqq_scan.csv`.

A1 and A2 read two of step 2's working files that the archive does not carry
(`candidates.fasta`, `candidates.tblout`), so each runs when its file is in `--downloads`
and is reported as not run otherwise. A3 and A4 always run. The run record names the anchors
that ran, with the threshold, the column, both models' cutoffs and digests, the profile's
digest, the HMMER version `hmmsearch` reports, where the reference pair came from and the
digests of the two candidate files.

### 6.4 Lineage (`scripts/lineage.py`, step 4)

Phylum, class, order, family and genus for every pool taxon, from an unpacked NCBI taxonomy
dump (`$LNFINDER_TAXDUMP`, else `derived/taxdump/` under the data root). The dump's four files
must have the digests `docs/data_manifest.sha256` records, because the lineage the analysis
used is the lineage in that dump. `--allow-other-dump` runs on another snapshot and names the
files that differ; the table it writes is then that snapshot's lineage.

A merged TaxID is followed to the one it was merged into (`dump_taxid`). A rank the dump does
not assign is filled with a placeholder nested under the nearest assigned rank above it
(`<parent> [no class]`), so every taxon sits in a complete phylum > class > order > family >
genus hierarchy and an unassigned rank never pools unrelated taxa; the run reports the
placeholders per rank. A TaxID the dump does not hold gets a placeholder at every rank and is
listed as unresolved. Its chain is empty, so it holds no Bacteria node, and its placeholders
read `Archaea [no <rank>]` whatever its domain: the unresolved taxa of one deposited phylum
therefore share one placeholder path below it, the one case in which unrelated taxa can share
a stratum. [ANALYSIS.md](ANALYSIS.md) says how many there are and whether any is usable. The
deposited phylum is kept beside the dump's (`deposit_phylum`), and the run reports where they
differ. The step writes `lineage/pool_lineage.csv` under the data root, or where `--out` says.

---

## 7. Settings, estimates and the decision (steps 5 to 8)

### 7.1 Settings and usable taxa

A usable taxon is a pool taxon in the `primary` rows of the call table with a phylum and a
habitat type other than `Food/substance` and `Lab-medium`. Step 6 stops unless it finds the
number of usable taxa the deposit holds (`EXPECTED_USABLE`), so a run on another data set
says so instead of passing silently; its functions take `expect = nothing` for a table that is
not the deposit's.

A setting is one of five habitat types (`Host-plant`, `Terrestrial`, `Aquatic`,
`Anthropogenic`, `Host-animal`) or one of five chemistry flags (`Hypersaline`, `Anoxic`,
`Thermal`, `Cold`, `Alkaline`). A habitat setting compares the usable taxa whose single type it
is with every other usable taxon, and drops a taxon whose call is a tie naming the setting,
which is neither clearly exposed nor clearly not. A chemistry flag is not exclusive, and drops
nobody.

Every taxon carries a label at five ranks: the deposited phylum, which every other table of
the analysis uses, then the dump's class, order, family and genus beneath it (§6.4). Each label
is the full path from the phylum down, so two genera with one name in different families never
share a stratum.

### 7.2 The Aquatic split (`scripts/aquatic_split.py`, step 5)

A descriptive split of the usable taxa whose single habitat type is `Aquatic` into Freshwater,
Marine and unresolved. Every term of a taxon's aquatic evidence is classed from the ancestors on
all of its paths in `habitat/obt_path_cache.csv`, the term itself included:

| class | rule |
|---|---|
| marine | an ancestor is marine environment (OBT:000338), marine water (OBT:003105), marine sediment (OBT:002127) or marine mud (OBT:001631) |
| freshwater | otherwise, an ancestor is freshwater (OBT:002455), freshwater sediment (OBT:002046), freshwater mud (OBT:001563) or inland water body (OBT:000326); no ancestor is saline water (OBT:002592) or brackish water (OBT:002371); and the term's name holds no Hypersaline keyword |
| other | the rest |

The aquatic evidence is the pipeline's own: the type-axis terms of the primary configuration,
restricted to those typed `Aquatic`. That axis is ported from `src/ModuleEnvironmentTools.jl`
(the type table, the generic terms, the relation parser, and the type axis of
`aggregate_habitats` under the primary configuration), and the Hypersaline lists are read from
that file on every run and must still equal the lists the split was defined with. A taxon is
Marine when it has more distinct marine than freshwater terms, Freshwater in the opposite case,
and unresolved on a tie, none against none included.

The step stops before writing anything unless every relation body it read, the call table and
the path cache have the digests the archive's `MANIFEST.sha256` records; the ported habitat
type equals the deposited one for every usable taxon; the ported Hypersaline flag gives the
deposited flags and counts; and the uniform scan's family carriers are exactly the taxa with a
lanthanide-type hit in the TIGR03075 trusted band. Three readings that would change the rule
are counted and reported, not applied. It writes `split/taxon_split.csv` (one row per usable
Aquatic taxon), `term_classes.csv`, `hypersaline_flag_terms.csv` and `split_rows.csv`, the
split's own counts in the layout of the results table.

### 7.3 The taxonomy models (`scripts/lineage_glmm.jl`, step 6)

Three modes, each over the carrier rules it is given.

- `cheap <rule>[,<rule>...]`: for every setting, the crude odds ratio with a Woolf interval
  (0.5 added to every cell only when one is zero) and the Mantel–Haenszel odds ratio within
  phylum, class, order, family and genus with the Robins–Breslow–Greenland interval, a stratum
  with ad + bc = 0 carrying no information and not counted; and a Woolf odds ratio for every
  phylum with at least 20 taxa at each exposure level and 5 carriers, pooled by
  DerSimonian–Laird with a Hartung–Knapp interval. Seconds.
- `glmm <rule>:<setting>[,...]`: one decomposed GLMM per job, written as one part. A job whose
  part exists is skipped, so several processes can share one job list, and a failed fit is
  written as a row that says so rather than leaving the setting missing.
- `merge <rule>[,<rule>...]`: a rule's parts as one table, with Benjamini–Hochberg q within
  each term over the settings present.

The decomposed GLMM splits a setting's exposure x into w = x − genus mean (within genus),
bg = genus mean − family mean (between the genera of one family) and bf = family mean
(between lineages, family level and above), and fits

    carrier ~ 1 + w + bg + bf + (1|phylum) + (1|class) + (1|order) + (1|family) + (1|genus)

as a Bernoulli GLMM with MixedModels.jl, `fast = true`. Intervals are Wald intervals on that
fit, per unit of each component; step 8 converts them to per standard deviation.

The script runs in its own environment, `scripts/lineage_glmm/` (§0). Including it runs
nothing and loads neither MixedModels nor Distributions: what needs them sits behind the
`PROGRAM_FILE` guards, and every function above those guards takes its quantiles as
arguments, which is how the offline suite drives them in the package environment.

### 7.4 The fixed-effect checks (`scripts/fixed_effects.py`, step 7)

Before a setting is said to hold after adjusting for taxonomy, its bf contrast is estimated in
two other ways, each a logistic regression with fixed effects and standard errors clustered on
family (CR0, scaled by G/(G − 1) for G families):

- order fixed effects, over the orders that hold both carriers and non-carriers, a dummy per
  order, so that bf compares families within their own order;
- a joint habitat model, with phylum fixed effects and the components of two habitat settings
  entered together, every habitat tie dropped, so that one setting's term is not the mirror
  image of another's depletion.

The specifications written beside them (no fixed effects; phylum fixed effects; the family
share split into family-minus-order, order-minus-class and class-minus-phylum parts) show what
bf mixes. A fixed-effect group whose taxa are all carriers or all non-carriers is perfectly
predicted, and is dropped before fitting. None of these models is the GLMM, none gives an
effect size to quote, and step 8 reads only whether an interval excludes 1. The step reads
`model/uniform_family_TC/analysis_rows.csv` and writes `model/fixed_effects.csv`, one row per
model term.

### 7.5 The results table and the decision (`scripts/results_tables.py`, step 8)

`results/results_table.csv` holds one number per row, keyed by a stable id, with its interval,
the interval's method, the carrier rule and setting, the inputs it comes from and a definition.
The row groups: carriers among the pool and the usable taxa, overall and for the four largest
phyla; per setting, the crude odds ratio and the Mantel–Haenszel ladder, each with an interval
that assumes independent taxa and a family-cluster bootstrap interval; the GLMM's terms per
standard deviation and per 10 percentage points, read from step 6's `glmm.csv`; the shares,
with Wilson and bootstrap intervals; and the decision rows. For the Aquatic split it adds the
shares and odds ratios of each group, and copies in `split/split_rows.csv` once the counts it
can recompute from `split/taxon_split.csv` agree with it. The ladder step 6 wrote must
reproduce the one computed here.

The bootstrap resamples families with replacement within phylum, `NBOOT` times per call, and
an interval is the 2.5th and 97.5th percentile of the replicates. Every call starts a fresh
numpy `default_rng`, seeded with the first 8 bytes (unsigned, big-endian) of SHA-256 over a
prefix and the call's key, so a call's replicates do not depend on which other calls ran; the
split's calls have a prefix of their own (`SEED_PREFIX`, `SPLIT_SEED_PREFIX`), and
`results/bootstrap_seeds.csv` records every call. Each bound carries the Monte Carlo 95 %
interval of its order statistic, the replicates at ranks B·q ∓ 1.96·√(B·q·(1 − q)). A bootstrap
odds ratio's `excl1_status` is `excludes 1` only when the Monte Carlo interval of the bound
nearer 1 lies wholly beyond 1, `at 1 within MC error` when the Monte Carlo interval of a bound
contains 1, and `includes 1` otherwise.

The decision: a setting holds after adjusting for taxonomy when, under the primary rule,

1. every test looks in one direction: + for `Host-plant` and `Terrestrial` and − for
   `Host-animal` and `Thermal`, the directions an earlier, superseded version of this
   analysis reported, tested as hypotheses, and either direction for the other settings
   (`DIRECTION`);
2. a GLMM term's 95 % interval excludes 1 in that direction and its Benjamini–Hochberg q
   within the term over the ten settings is below 0.05;
3. every alternative estimator of the contrast excludes 1 as well, on the side of 1 the terms
   that met rule 2 lie on (for a setting tested in either direction, the side those terms
   chose; terms on both sides leave the setting not holding): Mantel–Haenszel within phylum
   and within order with the family bootstrap, beyond Monte Carlo error, and, where step 7
   fits them, the order fixed-effects and joint habitat logits;
4. a post hoc analysis (the calcium-type comparator, the Aquatic split, another carrier rule)
   can qualify or remove a result, never create one.

Each setting's decision row carries its reason in words. The rule was fixed before the
bootstrap was re-run at its present size, a re-run that could remove a result but not add
one, so the run stops if a setting holds that did not hold then. Every check of step 8 stops
the run before anything is written; none is an `assert`, which `python -O` would remove.

The figure table, `dat/figure/share_by_setting.csv` in the clone, has one row per drawn row, in
drawing order: the share of taxa that carry under each outcome with its bootstrap interval, the
crude bootstrap odds ratio of the lanthanide-type outcome with its `excl1_status`, the
decision, the row's mark, and the ids of the rows every value comes from. The mark is `**`
when the decision holds, `*` when the crude odds ratio excludes 1, and empty otherwise; a
decision that holds where the crude interval does not exclude 1 stops the run, as it stops
step 9. Its values are the estimates of the rows its ids name, at full float precision; the
results table rounds the same estimates to six significant digits. It is written into the
clone whatever the data root is, so that a run that reproduces the analysis leaves the
tracked copy unchanged; `--figure-table` writes it elsewhere. The step also writes
`results/inputs_sha256.txt`, the digest of every input it read, by path under the data root.

The split's own counts enter the table under the id group `S1`, from `split/split_rows.csv`.

---

## 8. The panel (`scripts/share_figure.jl`, step 9)

The panel is a drawing procedure; what it draws is the table it reads. One row per setting,
top to bottom in the table's order: the five habitat types in six rows, `Aquatic` drawn as
Freshwater and Marine; the five chemistry flags; and, below a rule, all usable taxa. Each row
carries two shares, each a point on its family-bootstrap interval: a lanthanide-type site
(filled, black) and the calcium-type comparator (open, grey). The number of taxa stands
between the row titles and the plot, and two vertical lines mark the two shares among all
usable taxa. A mark beside a row, `*` or `**`, is the one the table gives it, and a `**` row is
shaded; `*` is an unadjusted contrast, and only `**` says that a difference survives
adjustment for taxonomy. The `Hypersaline` row is titled Saline. The flag is set for a term
on a path through one of four ontology nodes, "saline water", "salt contaminated soil",
"saline sediment" and "saltern", and otherwise for a term whose text holds one of the flag's
keywords or word-boundary patterns (`OBT_CHEMISTRY`, `CHEM_KEYWORDS` and `CHEM_REGEX` in
`src/ModuleEnvironmentTools.jl`); "marine water" sits under "saline water", so seawater
carries it. `split/hypersaline_flag_terms.csv` lists every term that sets it, and how.

Rules the drawing obeys:

- One input, and nothing estimated here. The step reads `dat/figure/share_by_setting.csv`
  (`--table <path>` draws another copy of the same table) and draws its values as they are.
- Nothing is drawn unless the table is this panel's table and agrees with itself: its columns,
  sections, rows, titles and settings, in order; each share equal to 100 k / n and inside its
  interval and the axis; each crude status agreeing with its interval; each mark the one its
  crude status and decision give; and every value naming the results-table row it was copied
  from. Every problem is reported, and any one stops the run before anything is drawn.
- It writes only where `$LNFINDER_FIGDIR` points. The variable must be set and name an
  existing directory outside `dat/`, checked after links and `..` are resolved; the step never
  creates one.
- The panel is rendered into a temporary directory and copied over only when the staged set is
  exactly the declared outputs, so a failed run leaves the figure directory as it was.

| file | what it is |
|---|---|
| `share_figure.pdf`, `.svg`, `.300dpi.png`, `.600dpi.png` | the panel, the same drawing in each format; the PNGs are tagged with their resolution |
| `share_figure_values.csv` | every drawn number as the table's own text, with its results-table id |
| `share_figure_note.txt` | the font, the size, and the SHA-256 of the input and of every output, by file name |

The panel is 100 mm wide, drawn at final size, its height set by a fixed row pitch. It is set
in Arial when `C:/Windows/Fonts` holds the three faces, and in TeX Gyre Heros otherwise, with
slightly different glyph widths; the note records which. CairoMakie is loaded only when
drawing, so `--help` and the test suite do without it.

---

## 9. Parameters

Only parameters that shape the method are listed, and anything calibrated is named with its
calibration procedure and the file its run records it in, never with a value. A library
default is the chemistry or the convention, never a value measured from the data. The
active-site model column has no default anywhere: every entry point that reads a column takes
it as a required argument, so no call can silently inherit one profile's calibration.

| parameter | where | meaning | how it is set |
|---|---|---|---|
| active-site model column | `calibrate_active_site` | the column the cofactor call is read at | calibrated per run from two reference sequences; written to the run's output |
| collision-column count | `diagnose_calibration` | columns satisfying both reference patterns | measured per run; above one, the calibration is not unique |
| control-set tiers admitted | `include_tiers`, `DEFAULT_LABEL_TIERS` | which tiers may be scored, and which may become scan labels | fixed rule: homology-only and contested tiers never become labels |
| identity threshold for held-out clustering | `validate`, `identity_clusters` | when two held-out controls count as one | 0.9 pairwise identity over the match columns in the validation entry points; `identity_clusters` takes another as `threshold`. Reported with the result |
| `DEDUP_ID` (0.90) | `src/scriptLn.jl` | the identity the census clustering was run at | fixed to match the recorded external clustering command |
| `EXPECTED_CENTROIDS` | environment | abort unless the clustering yields exactly this many centroids | supplied only when rebuilding a recorded run |
| `SEARCH_BLOCK`, `UPIS_BLOCK` | `src/ModuleAccessionMapper.jl` | accessions per UniProtKB search, UniParc ids per UniParc request | fixed: 100, the service's own cap on one query; 500 |
| `PACE_S`, `PASS3_PACE_S`, `HTTP_TRIES_5XX`, `BACKOFF_429_S` | `src/ModuleAccessionMapper.jl` | request spacing, and what a 5xx or a 429 costs | this client's own restraint, not a limit the service advertises: 1 s between requests (0.3 s in the third), 5 attempts on a 5xx, waits of 60, 120 and 300 s on a 429 (or the server's `Retry-After`, never below `PACE_S`), three per request, a fourth stopping the run (§3.1) |
| rescue floor (`min_rescue_frac`) | `resolve_taxids` | share of deleted entries UniParc must resolve | 0.98, a keyword default; below it the run stops (§3.1) |
| `MAX_DISTINCT` (50) | habitat aggregation | cap on distinct habitat terms per taxon | fixed rule, held at the library default so `legacy` reproduces |
| tie weight | habitat aggregation | 1/k split across k tied categories | fixed rule |
| configuration name | step 1 | which rule set the call table row belongs to | one primary, one legacy, and four that each move one axis off the primary (`generic_none`, `iso_taxon`, `text_first`, `text_object`); the later steps read `primary` only |
| relation-fetch retries, wait, backoff, pause | step 1 | how a transient OmniCrobe failure is handled | fixed in the script: up to 3 further attempts on status 429, 500, 502, 503 or 504 or a dropped connection, waiting 2 s and doubling, 0.2 s after each fetch that succeeds. Any other status is not retried. The library's own default is one request and no retry |
| census the reproduction gates apply to | step 1 | which census the four gates were written for | declared by SHA-256 digest in `--gate-targets`, never defaulted; without a matching declaration the four are declined as not applicable (§3.3) |
| pool cap, subsample size, seed | step 0 | the pool and its reproducible subsample | fixed constants (`MAX_TAXA`, `SUBSAMPLE`, `SEED`) (§4.1) |
| search cutoff (bits) | step 2 | inclusion cutoff of the background search | calibrated at run time from the census accessions' own score distribution by a named percentile rule; written to a record file beside the output. `--threshold` overrides and the run records that it did |
| recall sample size, permutation seed | step 2 | the measured-recall sample | size defaults to `RECALL_N_DEFAULT`, `--recall-n` overrides; the seed (`RECALL_SEED`) is fixed. The sample is the first *n* draws of one seeded permutation, and an extension is checked against the earlier sample |
| `MIN_RECOVERY`, `MIN_RECALL`, `RECALL_ALPHA` | step 2 | acceptance bars, and the confidence level of the recall bound | fixed *before* the run as plan parameters; rules, not measurements |
| `LN_REF`, `CA_REF` | step 2 | the reference pair the step's own alignment is calibrated on (§1.3) | fixed to the pair the census calibrated on, so the step reads its hits at the same column; record order is load-bearing and the script says so |
| `POSITIVE_CONTROLS` | step 2 | five named taxa that must come out flagged, or the run publishes nothing | selected from public UniProt annotation and fixed before the search they check, so a PASS is a wiring check and **not evidence about any of these organisms' cofactors**. Each is reported with its own hit count against a bar of one. §4.2 |
| `MIN_FAMILY_LEN` | step 2 | below which a family member is a fragment | fixed rule; the column names carry the floor, so a table states its own convention |
| hit threshold, active-site column | step 3 | which candidates are hits, and where their call is read | read from step 2's record (`threshold.txt`), never typed in; the run stops unless the profile's digest is the one that record names (§6.1) |
| `SEARCH_FLOOR` | step 3 | the reporting floor of the census-profile search | fixed; it only has to sit below the threshold, since only scores at or above the threshold make a hit |
| family cutoffs | step 3 | the trusted and noise cutoffs of TIGR03075 and TIGR03074 | read from the TC and NC lines of the two model files, whose SHA-256 the code fixes (`FAMILY_MODELS`) (§6.2) |
| carrier rule | steps 3, 6 and 8 | which hits make a carrier | `uniform_family_TC` is the primary rule; `uniform_family_NC`, `uniform_any` and `published` are reported beside it, never instead of it (§6.2) |
| `EXPECTED_USABLE` | step 6 | the number of usable taxa | the deposit's count; a guard, so a run on another data set stops instead of passing silently (§7.1) |
| per-phylum odds ratios | step 6 | which phyla get their own odds ratio and enter the heterogeneity pool | at least 20 taxa at each exposure level and 5 carriers; fixed rule |
| continuity correction | steps 6 and 8 | 0.5 added to every cell of a 2 × 2 table | only when a cell is zero; fixed rule |
| GLMM fit | step 6 | how the decomposed GLMM is fitted | MixedModels.jl's fast Laplace approximation (`fast = true`); Wald intervals on that fit (§7.3) |
| `Z_FE` | step 7 | the multiplier of the fixed-effect intervals | 1.96 |
| `NBOOT` | step 8 | bootstrap replicates per call | 20,000 |
| `SEED_PREFIX`, `SPLIT_SEED_PREFIX` | step 8 | the seed of each bootstrap call | the first 8 bytes of SHA-256 over the prefix and the call's key; the split's calls have a prefix of their own (§7.5) |
| `Z_MC` | step 8 | the multiplier of the Monte Carlo interval of each bootstrap bound | 1.96 |
| `DIRECTION` | step 8 | the direction a setting is tested in | + for `Host-plant` and `Terrestrial`, − for `Host-animal` and `Thermal`, either for the rest; fixed before the bootstrap was re-run (§7.5) |
| q threshold | step 8 | the Benjamini–Hochberg bar of decision rule 2 | 0.05, within each GLMM term over the ten settings |
| look | step 9 | sizes, colours, row pitch and axis | named constants at the top of the script; the panel is 100 mm wide and the axis runs from 0 to 28 % (§8) |

---

## 10. External tools and services

### 10.1 Binaries

| tool | version | how it is used | invoked by this repository? |
|---|---|---|---|
| HMMER `hmmalign` | HMMER 3 | aligns sequences to the profile in `afa` format, which makes the model coordinate well defined | yes, with a configurable binary name; a missing binary raises |
| HMMER `hmmsearch` | HMMER 3 | the background carrier search, writing `--tblout` | yes: directly on Linux and macOS, through WSL on Windows (§4.2) |
| HMMER `hmmsearch`, `hmmalign`, the uniform scan | HMMER 3 | step 3: the census-profile search, the alignment the call is read from, and the two family searches | yes: directly on Linux and macOS, through WSL on Windows (§6.1) |
| HMMER `hmmsearch`, the census search | HMMER 3 | produced the hit set the census begins from (§2) | no: run outside this repository; the census starts from its archived output |
| USEARCH | 11 | clusters the census sequences; the pipeline reads the `-uc` output | no: run outside this repository; the command is documented in `src/scriptLn.jl` (`USEARCH_CMD`) and in the run manifest |
| FastTree | — | produces the Newick trees the phylogenetic module parses | no: output consumed |
| structure prediction / structural alignment | — | produces the predicted structures the pocket path reads | no: output consumed |

The profile was built with HMMER 3.0 `hmmbuild` (its header says so) and is read by HMMER 3.x.
No HMMER version is pinned here. Step 3's run record names the version `hmmsearch` reports, and
the `--tblout` tables steps 2 and 3 write carry it in their own trailer; step 3's are working
files and are not archived. The archived scan tables were made, and reproduced byte for byte,
with HMMER 3.4 (Aug 2023); a score can move between versions, and with it a hit at the
threshold or a family band at a cutoff. Record the version you used.

### 10.2 Web services

| service | endpoints | used for |
|---|---|---|
| UniProt REST | `rest.uniprot.org` — UniProtKB search and entries, UniParc entries and cross-references, reference-proteome streams | control-set sequence fetch, accession-to-TaxID resolution, the background pool, the targeted prefilter, and step 3's reference pair when `refs.fasta` is absent |
| InterPro API | `www.ebi.ac.uk/interpro/api/entry/ncbifam/<accession>/?annotation=hmm` | the two NCBIfam models step 3 reads, each checked against a fixed SHA-256 (§6.2) |
| OmniCrobe | `omnicrobe.migale.inrae.fr` — relation search and OBT term lookup | the habitat relations and the ontology climb |
| NCBI E-utilities | `eutils.ncbi.nlm.nih.gov` — `efetch` | the one control row whose sequence is fetched from the NCBI protein record |

Four things are handled in code:

- Requests name the client, and nothing about who runs it. No call sends an address, an
  account or an API key, and none sends NCBI's `tool` or `email` parameters. Two paths
  identify the software in their User-Agent header: OmniCrobe relation requests send
  `LnFinder/1.0 (research; serial)` (the default of `fetch_relations`), and the TaxID
  resolution's UniProt requests send `LnFinder/0.1` (`USER_AGENT` in
  `src/ModuleAccessionMapper.jl`). The other calls set none. NCBI rate-limits unidentified
  clients, so a caller doing many NCBI requests should space them.
- Where a failed request is asked again, the rule is written down: step 1's relation fetches
  (§3.3), the TaxID resolution (§3.1), and step 2's downloads, which make up to five attempts
  in all, waiting 5 s longer after each failure. In all three, a status that is not transient
  is an answer about the request, not about the service's load, and is not asked again. Step
  3 asks once: a failed download of a model or of the reference pair stops the run.
- UniProt may gzip a response even when identity encoding is requested, so every fetch checks
  for the gzip magic bytes and decompresses defensively.
- These services are not versioned like a package. They change, and a re-run later will not
  reproduce an earlier run byte for byte. That is why the control-set fetch, the TaxID
  resolution and the background scan record the release header UniProt reported, why the
  habitat layer is replayed from a stored cache, and why release strings are stamped into the
  cache manifest. A reproduction should replay a cache (§3.3).

---

## 11. Tests

`julia --project=. test/runtests.jl` runs every Julia suite in `test/`, and the runner and the
directory are kept as equal sets; `python -m unittest discover -s test/python` runs the Python
suites, one per Python step. Both are offline by construction: no network, no external binary,
no input the repository does not carry. Where a suite drives the code around HMMER, a model
download or the GLMM fitter, a stand-in takes its place. Every fixture is built by the suite
that uses it, sometimes out of real public identifiers as the taxonomy dumps are; or is a
response recorded verbatim from a public service or a local tool; or is a small data root
under `dat/fixtures/`, whose README or suite header says how it was made. The recorded fixtures are of
three kinds: OntoBiotope ontology paths with one OmniCrobe relation record; UniProt response
shapes, whose structure is real and whose every value is invented; and one
`hmmsearch --tblout` table for three public Swiss-Prot entries scored against the profile HMM
this repository ships. One value in the fixtures comes from a run of the analysis this
software was built for: the threshold step 2 calibrated, which the scan fixtures' threshold
record carries as a plain number beside an invented column and digest, and which one invented
hit scores exactly, so that the boundary is tested. The scan fixtures' model header carries
the trusted and noise cutoffs of TIGR03075, which are public values of that model. Every other
value a fixture carries is either public (an ontology path, a Swiss-Prot accession, a bit
score recomputable from the profile HMM that ships here, an NCBI Taxonomy node) or invented
for the case under test, where the expected result follows arithmetically from the fixture
and the suite says how. Where a suite pins a calibration, it pins one
performed on the structures or the table that suite builds. The model tables under
`dat/fixtures/glmm/` were written by step 6, in its own environment, from the invented data
root beside them, and the GLMM suite requires the package environment to reproduce them.

The shipped data files the suite touches: the control set and the recorded validation
predictions (`dat/control_set/control_validation_predictions.csv`), checked only for presence
and for being spelled exactly as the code and the documents name them; the profile HMM, the
same check plus its header, which the classifier suite reads for the match-state count
(`LENG`) the alignment guard falls back to when a caller names no profile; the figure table,
`dat/figure/share_by_setting.csv`, the same check plus every check step 9 makes before it
draws; and the profile's provenance note, `dat/models/PROVENANCE.md`, read as prose like
`README.md`.

Some shipped pieces have no suite of their own: the census driver (§2), whose
environment-variable gates and never-overwrite-a-census guard are not unit-tested; step 0
(§4.1); `src/ModuleSequenceTools.jl`, which the census driver calls (§2);
`src/ModuleMotifSearch.jl`, which no test calls; and `scripts/verify_data.jl`, checked for
presence and never run. The HMMER runs of steps 2 and 3 and the GLMM fits of step 6 are
never run by a suite: what surrounds them is tested on recorded or invented output.

One suite is structural: it resolves every `include` target in `src/`, `scripts/` and `test/`
against a directory listing instead of a file-existence check, which a case-insensitive
filesystem answers for the wrong spelling. It also refuses two files whose names differ only
by case, and any invocation that depends on a version manager. CI runs the whole suite on a
case-sensitive and a case-insensitive platform for the same reason.
