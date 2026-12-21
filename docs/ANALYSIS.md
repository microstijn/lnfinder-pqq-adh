# How the analysis works

The method behind the code. [`README.md`](../README.md) says what runs;
[`docs/DATA.md`](DATA.md) says what each step reads.

---

## Methods

### What this is

LnFinder was built for one analysis: a census of PQQ-dependent alcohol dehydrogenases of the
methanol/ethanol family, a lanthanide or calcium call and a taxon for every census sequence,
and a comparison of how often sampled prokaryotes carry the lanthanide-type enzyme across
habitat types and habitat chemistries.

Every measured value below is in a file this repository or the archived data set carries, is
written by the step named with it, or is stated by the cited paper. Every parameter is in the
code, in a record the data set carries, or in the header of a model file whose digest the code
pins, except the gate targets step 1 takes on the command line
([Where the inputs come from](REPRODUCING.md#where-the-inputs-come-from)). Each subsection
ends with its procedure in [`docs/TOOLING.md`](TOOLING.md). [`docs/DATA.md`](DATA.md)
describes the data set; its §2 says which part is published and which is not.

### Census

`census/firstTry.fa` in the data set holds 59,175 records: two calibration references, then
the 59,173 hits HMMER `hmmsearch` retained against the profile HMM this repository ships
(`dat/models/methanol_dehydrogenase_pqq_xoxF_mxaF.hmm`). The references are its only two full
UniProt `sp|` records. All 59,175 are aligned to that profile with `hmmalign`
([`docs/DATA.md`](DATA.md) §5 gives the command). The census driver (`src/scriptLn.jl`) reads
the alignment, calls every sequence, and keeps the centroids of a USEARCH `-cluster_fast`
clustering at 90 % identity (`census/clusters.uc`): 33,428 centroids, one census row each.
`EXPECTED_CENTROIDS=33428` stops the driver on any other count.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *The census pipeline*.

### The cofactor call

The call is read at match state 319. Every run calibrates that column from the first two
sequences of its alignment, a known lanthanide binder then a known calcium binder, taking the
first model column where they read `D-x-D` and `D-x-[ATS]`
(`calibrate_active_site`, `src/ModuleHmmer.jl`). The census was calibrated on C5B120 (XoxF1,
*Methylorubrum extorquens* AM1, lanthanide) and P16027 (MxaF, same organism, calcium); the
control-set validation on I0JWN7 (XoxF, *Methylacidiphilum fumariolicum* SolV, lanthanide) and
P16027. Both give column 319, in each the only column satisfying both patterns.

`parse_hmmalign_results` then reads model columns 319, 320 and 321, insertions removed:

| model columns 319–321 | class |
|---|---|
| a gap in any of the three | `Gap` |
| Asp at 319 and Asp at 321 | `Lanthanide` |
| Asp at 319 and Ala, Thr or Ser at 321 | `Calcium` |
| anything else | `Unknown` |

Column 320 is read only for a gap; a sequence whose model coordinates end before 321 is
`Truncated`.

The rule rests on Good et al. 2020,
[doi:10.1074/jbc.RA120.013227](https://doi.org/10.1074/jbc.RA120.013227). In their XoxF1
structures from *M. extorquens* AM1 the lanthanide is coordinated by Glu192, Asn276, Asp318
and Asp320, and they report that nearly all XoxF and ExaF sequences carry that extra
aspartate two positions downstream of a conserved one, where MxaFI-type methanol
dehydrogenases carry Ala and ExaA-type ethanol dehydrogenases Ser or Thr. Asp318 and Asp320
are the `D-x-D` pair.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *The equivalence being applied* and
*Calibrating the active-site column*.

### Validation

The call is validated against `dat/control_set/known_cofactor_mdhs.tsv`: 29 rows by evidence
tier, 13 tier A, 5 tier B, 7 tier C, 1 contested (tier X), 3 reference rows, each with its
citation. The recorded run (`ValidateClassifier.validate`, Tier 3 below) fetched all 29
sequences, 25 from UniProtKB, 3 from UniParc for deleted UniProtKB entries, 1 from the NCBI
protein record, aligned them, and called every row. Its calls ship as
`dat/control_set/control_validation_predictions.csv`.

- Held out: 25 of 25 correct. Lanthanide 10 of 10, calcium 15 of 15; tier A 13 of 13, tier B
  5 of 5, tier C 7 of 7. Exact (Clopper–Pearson) 95 % interval [0.863, 1.000].
- n_eff = 22: the 25 held-out sequences form 22 single-linkage clusters at 90 % or more
  pairwise identity over the match columns (the harness's default threshold). 22 is the size
  that belongs beside that interval.
- Reference stratum, reported apart: 3 of 3. Its rows (role `reference`) are outside every
  held-out stratum. I0JWN7 and P16027 calibrate the run; C5B120 is the census's lanthanide
  reference.
- CBE67239, tier X, labelled calcium, is called lanthanide (`DYD`), listed and never scored.

The tiers, quoted from the file's header:

```
tier, strongest evidence first
  ref  A reference row (see above). Belongs to no held-out stratum.
  A    Direct determination for this protein: the metal resolved in a crystal structure
       of the enzyme itself, or measured in (or required by) the purified enzyme.
  B    Indirect but gene specific: expression, deletion mutant or growth evidence ties
       this gene to a Ca- or Ln-dependent activity, but no metal was measured in,
       reconstituted into or shown to be required by the purified enzyme, or the enzyme
       was not purified at all.
  C    Homology only. The cofactor is inherited from close relatives and was never
       measured for this protein. Kept as a separate stratum.
  X    Contested. Reported together with its call and excluded from every accuracy.
```

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *Control-set validation*.

### Taxonomy

Every centroid is resolved to an NCBI TaxID through UniProt in three passes (`resolve_taxids`,
`src/ModuleAccessionMapper.jl`), issued one at a time and paced; UniParc's `commonTaxonId` is
never used as a fallback. All 33,428 centroids resolved: 9,130 by UniProtKB search, 21,533 by
a single-organism UniParc record that lists the accession, 2,765 by the accession's own
cross-reference on a record shared between organisms (`taxid_source` in the data set's
`census/final_deduplicated_data.csv`). Lineages come from an NCBI taxonomy dump
([`docs/DATA.md`](DATA.md) §5).

**UniProt release 2026_03 is the release the taxonomy was resolved against, not the release
the hits were drawn from, which is not recorded.** Every census row records it
(`uniprot_release`); 24,298 of the 33,428 accessions are inactive in it (`entry_status`).

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *Taxonomy*.

### Habitat

Habitat comes from OmniCrobe, whose relations carry OntoBiotope (OBT) terms; each term is
climbed to its OBT root path, and the path decides the category. Step 1
(`scripts/habitat_reaggregate.jl`) computes one call per taxon per rule configuration from a
stored cache of raw relation responses, so a run holding that cache replays the same bytes.

**The data set carries the stored responses step 1 read, unmodified, together with the call
table it computed from them**, and the ontology path cache beside them, so step 1 replays the
responses for the taxa the cache's manifest names and step 5 reads them again (see
[What is and is not reproducible here](REPRODUCING.md#what-is-and-is-not-reproducible-here)).
The cache's manifest is carried with them: one row per taxon, 13,133 taxa, each with its
relation count, fetch route and fetch time, every row stamped `OmniCrobe 1.7` and
`OBT 2022-04-28`. Both strings are constants typed into `scripts/habitat_reaggregate.jl`
(`OMNICROBE_RELEASE`, `OBT_RELEASE`); no service response confirms them, and no release date
is recorded.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *Habitat* and *The habitat call table*.

### The pool and the usable taxa

The comparison runs over the UniProt reference-proteome pool step 0 drew: 6,000 Bacteria and
Archaea taxa (`habitat/prokaryote_taxa.csv`). A pool taxon is usable when, under step 1's
primary configuration, it has a phylum and a habitat type that is not an isolation source
(`Food/substance`, `Lab-medium`): 5,381 of the 6,000. Every estimate below is over usable
taxa, so every one is conditional on a habitat annotation and says nothing about taxa for
which OmniCrobe holds no usable relation.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *The denominator* and *Settings and usable taxa*.

### Carriers

Step 3 (`scripts/uniform_scan.py`) measures every pool taxon the same way. In the habitat
tables a pool taxon's carrier call came from one of two measurements: the census's centroids
for a taxon the census registered, and step 2's targeted scan for the rest. A taxon registered
through another centroid, whose own enzyme sat in a congener's cluster, was counted as a
non-carrier. Step 3 runs step 2's route over all 6,000 instead.

- Candidates: the UniProtKB entries InterPro places in IPR011047 or IPR017512 under the
  taxon's exact TaxID, from step 2's release-2026_03 downloads (`scan/pool_candidates.fasta`).
- Hits: a full-sequence score against the census profile of at least 28.1 bits, the threshold
  step 2 calibrated (`habitat/background_scan/threshold.txt`).
- Metal call: the residues at model column 319, the column that record names, read by the
  rule above: Asp-x-Asp lanthanide-type, Asp-x-[ATS] calcium-type.
- Family band: the census profile also scores members of neighbouring PQQ-dependent families
  above the threshold, glucose dehydrogenases among them, so every hit is scored against two
  NCBIfam models, TIGR03075 (the methanol/ethanol family, the model behind IPR017512) and
  TIGR03074 (membrane glucose/quinate/shikimate dehydrogenase), and given one band.

| band | rule |
|---|---|
| `family_TC` | TIGR03075 scores at or above its trusted cutoff, 480.05 bits |
| `glucoseDH_like` | otherwise, TIGR03074 scores higher than TIGR03075 |
| `family_NC` | otherwise, TIGR03075 scores at or above its noise cutoff, 249.8 bits |
| `weak` | the rest |

Of the 3,020 Asp-x-Asp hits in the pool, 961 are `family_TC` and 1,749 `glucoseDH_like`.

**A pool taxon is a carrier when it has at least one Asp-x-Asp hit in the `family_TC` band**
(the primary rule, `uniform_family_TC`): 620 of the 6,000 pool taxa, 578 of the 5,381 usable
ones. Three other rules are reported beside it and never instead of it: `uniform_family_NC`,
an Asp-x-Asp hit in the `family_TC` or `family_NC` band (742 pool taxa); `uniform_any`, any
Asp-x-Asp hit (1,467); and `published`, the deposited calls (1,368). The calcium-type
comparator is the primary rule with Asp-x-[ATS] in place of Asp-x-Asp: 408 pool taxa, 381 of
them usable, 203 of those also carrying a lanthanide-type family hit.

Before it writes anything, step 3 checks itself against step 2 over step 2's own frame: the
calibrated column has to be step 2's, and every frame taxon's metal classes have to equal its
`hit_classes` in `habitat/background_pqq_scan.csv`. Where step 2's working files are at hand,
it also requires the same candidates and the same hits. The counts above are the `A1` rows of
`results/results_table.csv`.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *One scan for every pool taxon* and *The family
test*.

### Lineage

Step 4 (`scripts/lineage.py`) takes class, order, family and genus for every pool taxon from
the NCBI taxonomy dump the census was resolved against, and refuses a dump whose four files do
not have the digests `docs/data_manifest.sha256` records. A merged TaxID is followed to the one
it was merged into. A rank the dump does not assign gets a placeholder nested under the
nearest assigned rank above it, so every taxon sits in a complete hierarchy and an unassigned
rank never pools unrelated taxa. The exception is a TaxID the dump does not hold at all: it
gets `Archaea [no <rank>]` at every rank whatever its domain, its chain holding no Bacteria
node, so the unresolved taxa of one deposited phylum share one placeholder path. Nine pool
taxa are unresolved, all of them bacterial by the deposit's domain, and none is usable, so no
estimate reads them. The top rank is the deposited phylum, and every label is the full path
from the phylum down, so two genera with one name in different families never share a
stratum. The data set carries the table (`lineage/pool_lineage.csv`); run again on the
recorded dump, step 4 reproduces it byte for byte.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *Lineage*.

### Settings

A setting is one of five habitat types or one of five chemistry flags, all from step 1's
primary configuration.

- Habitat types: `Host-plant`, `Terrestrial`, `Aquatic`, `Anthropogenic`, `Host-animal`. Each
  is compared with every other usable taxon. A taxon whose habitat call is a tie that names the
  setting is left out of that setting's comparison, being neither clearly in it nor clearly
  out of it.
- Chemistry flags: `Hypersaline`, `Anoxic`, `Thermal`, `Cold`, `Alkaline`. They are not
  exclusive of each other, and leave nobody out.

The figure titles `Host-plant` Plant-associated, `Host-animal` Animal-associated and the
`Hypersaline` flag Saline. A term sets that flag when its ontology path runs through one of
four nodes, "saline water" (OBT:002592), "salt contaminated soil" (OBT:003115), "saline
sediment" (OBT:001751) or "saltern" (OBT:003164), and otherwise when its text holds one of the
flag's keywords or word-boundary patterns (`src/ModuleEnvironmentTools.jl`). "Marine water"
(OBT:003105) sits under "saline water", so seawater carries the flag: of the 1,188 usable taxa
that have it, 705 have a flag-bearing term at or below marine water, and 545 have a term that
only the text fallback flags. `split/hypersaline_flag_terms.csv` lists every term that sets it,
and how.

Step 5 (`scripts/aquatic_split.py`) splits `Aquatic`, descriptively and after the fact, into
Freshwater, Marine and unresolved. Each of a taxon's Aquatic-typed terms is classed by the
ontology subtrees on its paths: marine under marine environment, marine water, marine sediment
or marine mud; freshwater under freshwater, freshwater sediment, freshwater mud or inland water
body, with no saline or brackish water above it and no Hypersaline keyword in its name. The
taxon goes to the side with more distinct terms, and a tie, none against none included, is
unresolved. Of the 1,307 usable Aquatic taxa, 717 are Marine, 455 Freshwater and 135
unresolved. The split can qualify a statement about `Aquatic`; it cannot make a setting hold.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *Settings and usable taxa* and *The Aquatic split*.

### Estimates

Step 8 (`scripts/results_tables.py`) writes the analysis's counts and estimates to
`results/results_table.csv`, one number per row with its interval and the interval's method.
The shares and the odds ratios are those of the lanthanide-type outcome under the primary rule
and of the calcium-type comparator; the other carrier rules enter as carrier counts and as
GLMM rows, and their own ladders stay in step 6's `model/<rule>/ladder.csv`.

- **Shares.** The share of a setting's taxa that carry, with a Wilson interval and a
  family-cluster bootstrap interval.
- **Odds ratios across the taxonomy.** The crude odds ratio of carrying, setting against the
  rest of its comparison (Woolf interval, 0.5 added to every cell only when one is zero), and
  the Mantel–Haenszel odds ratio within phylum, class, order, family and genus
  (Robins–Breslow–Greenland interval), each also with a family-cluster bootstrap interval.
  Step 6 computes the same ladder, and step 8 requires the two to agree. Step 6 also writes
  per-phylum odds ratios, for phyla with at least 20 taxa on each side and 5 carriers, pooled
  by DerSimonian–Laird with a Hartung–Knapp interval, to show heterogeneity between phyla;
  they stay in its own tables and no rule reads them.
- **The decomposed GLMM** (step 6, `scripts/lineage_glmm.jl`). A setting's exposure x is split
  into a within-genus part, w = x − genus mean; a between-genera part, bg = genus mean −
  family mean; and a between-lineages part, family level and above, bf = family mean. The
  model carrier ~ 1 + w + bg + bf + (1|phylum) + (1|class) + (1|order) + (1|family) +
  (1|genus) is fitted as a Bernoulli GLMM with MixedModels.jl's fast Laplace approximation.
  Each term is reported per standard deviation of its component, with a Wald interval and a
  Benjamini–Hochberg q within the term over the ten settings.
- **Fixed-effect checks of bf** (step 7, `scripts/fixed_effects.py`): logistic regressions
  with standard errors clustered on family. One has a dummy per order, over the orders that
  hold both carriers and non-carriers, so that bf compares families within their own order.
  The other enters the three components (w, bg, bf) of two habitat settings together, with
  phylum fixed effects and every habitat tie dropped, and reads each setting's bf, so that one
  setting's term is not the mirror image of another's depletion. Only whether their intervals
  exclude 1 is read.

The family-cluster bootstrap resamples families with replacement within phylum, B = 20,000
times per call, and takes the 2.5th and 97.5th percentiles. Every call has a generator of its
own, seeded from the SHA-256 of a fixed prefix and the call's key, so a call's replicates do
not depend on which other calls ran (`results/bootstrap_seeds.csv`). Each bound carries the
Monte Carlo 95 % interval of its order statistic, and a bootstrap odds ratio's `excl1_status`
reads `excludes 1` only when the Monte Carlo interval of the bound nearer 1 lies wholly beyond
1, `at 1 within MC error` when the Monte Carlo interval of a bound contains 1, and `includes 1`
otherwise.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *The taxonomy models*, *The fixed-effect checks*
and *The results table and the decision*.

### The decision

A setting holds after adjusting for taxonomy when, under the primary rule:

1. every test looks in one direction: enrichment for `Host-plant` and `Terrestrial` and
   depletion for `Host-animal` and `Thermal`, the directions an earlier, superseded version
   of this analysis reported, tested here as hypotheses and not taken as results, and either
   direction for the other six settings;
2. a GLMM term's 95 % interval excludes 1 in that direction, and its Benjamini–Hochberg q
   within the term over the ten settings is below 0.05;
3. every alternative estimator of the contrast excludes 1 as well, on the same side of 1 as
   the term that met rule 2: Mantel–Haenszel within phylum and within order with the family
   bootstrap, beyond Monte Carlo error, and, where step 7 fits them, the order fixed-effects
   and joint habitat models;
4. a post hoc analysis (the calcium-type comparator, the Aquatic split, another carrier rule)
   can qualify or remove a result but never create one.

Rule 2 is met twice, by the bf term of `Host-animal` and of `Terrestrial`, and by no w term.
Rule 3 removes `Terrestrial`: Mantel–Haenszel within order and both fixed-effect checks
include 1. **Only `Host-animal` holds: a depletion between lineages, family level and above.**
The calcium-type comparator qualifies it under rule 4, because calcium-type family carriers are
less frequent there too, so it is a property of methanol/ethanol-family carriers and not of
lanthanide use. The rule was fixed before the bootstrap was re-run at B = 20,000, a re-run
that could remove the `Host-animal` result but not add one, so step 8 stops if any other
setting holds. Each setting's `F1` row in `results/results_table.csv` gives its reason in full.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *The results table and the decision*.

### The figure

Step 9 (`scripts/share_figure.jl`) draws one panel from `dat/figure/share_by_setting.csv`,
which step 8 writes: for each setting and for all usable taxa, the share of taxa carrying a
lanthanide-type and a calcium-type family enzyme, each on its family-bootstrap interval, with
`Aquatic` drawn as its Freshwater and Marine groups. A share is unadjusted. The marks refer to
the lanthanide-type outcome only:

- `*`: the crude (unadjusted) odds ratio against the rest of the setting's comparison has a
  family-bootstrap interval that excludes 1 beyond Monte Carlo error. It does not say that
  the difference survives adjustment for taxonomy;
- `**`: the decision above holds, so the difference holds after adjusting for taxonomy, and
  the row is shaded. A `**` row meets the `*` criterion too.

Plant-associated carries `*` only: for `Host-plant` no GLMM term meets rule 2.
Animal-associated carries `**`; no other row is marked. Freshwater and Marine have no decision
of their own, so they could carry `*` at most.

*Detail:* [`docs/TOOLING.md`](TOOLING.md), *The panel*.

### Reproducibility

The tables of steps 3 to 8 in the data set are the output of the scripts here. Run on the
archived data, steps 5, 7 and 8 and the cheap and merge modes of step 6 rewrite their archived
tables byte for byte, and so do step 3, given HMMER 3.4 and the network, and step 4, given the
recorded taxonomy dump. Those re-runs were made on one Windows machine. Step 7's table holds
its estimates at full float precision from a fit whose matrix arithmetic goes through the BLAS
library numpy runs on, so on another build its last digits can differ; the decision reads only
whether its intervals exclude 1. A GLMM fit records its own run time, so a fit run again cannot
match its archived part byte for byte; refitted, the primary rule's `Cold` part matched its
archived part in every other column. The archive carries every fit, and the merge rebuilds
`glmm.csv` from them.

*Detail:* [`docs/REPRODUCING.md`](REPRODUCING.md).

---
