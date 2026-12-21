# LnFinder

LnFinder finds PQQ-dependent alcohol dehydrogenases in large sequence sets and calls which
metal each one uses, a lanthanide or calcium, from the residues at one calibrated active-site
column. It also carries the analysis of how often sampled prokaryotes carry the
lanthanide-type enzyme across habitats, and the figure that reports it.

This is one enzyme family, not lanthanide-binding proteins in general. No LanM, LanD or LanP
homolog is searched anywhere here.

| residues at the calibrated active-site column | call |
|---|---|
| `D-x-D` — Asp, any residue, Asp | lanthanide |
| `D-x-[ATS]` — Asp, any residue, Ala/Thr/Ser | calcium |
| neither, or a gap | unknown |

The rule itself is published: the extra aspartate was proposed by Keltjens et al. 2014,
[doi:10.1007/s00253-014-5766-8](https://doi.org/10.1007/s00253-014-5766-8), resolved in the
crystal structures of Good et al. 2020,
[doi:10.1074/jbc.RA120.013227](https://doi.org/10.1074/jbc.RA120.013227), and applied at scale
by Voutsinos et al. 2025,
[doi:10.1093/ismejo/wraf057](https://doi.org/10.1093/ismejo/wraf057). What this repository
adds is the machinery around it.

## The data

The tables this code reads are deposited at Zenodo under CC BY 4.0,
[doi:10.5281/zenodo.23667326](https://doi.org/10.5281/zenodo.23667326), and this code reads the
version [doi:10.5281/zenodo.25497010](https://doi.org/10.5281/zenodo.25497010). That archive
holds the habitat calls, the stored OmniCrobe responses they were aggregated from, the
background carrier scan with its calibration and recall records, the sampled reference-proteome
pool and the census table, and the environment analysis built on them: the candidate sequences
and carrier calls of the uniform scan, the lineage of every pool taxon, the Aquatic split, the
taxonomy models, the results table and the figure table, each with a SHA-256 checksum.

The figure table is also tracked here, as `dat/figure/share_by_setting.csv`, so the figure
renders from a clone with the archive absent. Everything upstream of it needs the archive.

## What you need

Julia 1.12 or newer, which `Project.toml` pins; if the `julia` on your path is older, run the
commands below with a 1.12 installation instead. Python 3.12 with the numpy, pandas and scipy
versions `requirements.txt` pins, for the Python steps and their tests. HMMER 3 and network
access only if you re-run the acquisition steps or the uniform scan, and on Windows a WSL
distribution with HMMER installed inside it, since HMMER has no native Windows build;
everything else is offline.

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
python -m pip install -r requirements.txt
julia --project=. test/runtests.jl
python -m unittest discover -s test/python
```

`Manifest.toml` is committed so `instantiate` reproduces the environment instead of resolving
a new one. Run the test file directly; `Pkg.test` is not wired up. Both suites are offline and
need no input the repository does not carry. The versions in `requirements.txt` are the ones
the archived tables were computed with: numpy does not promise the same random draws across
versions, and the bootstrap intervals come from those draws.

The GLMM of the taxonomy models runs in an environment of its own, `scripts/lineage_glmm/`,
with its own `Manifest.toml`, because MixedModels.jl is not a dependency of the package.
Step 6 runs in it, so instantiate it once before that step:

```
julia --project=scripts/lineage_glmm -e 'using Pkg; Pkg.instantiate()'
```

## Draw the figure

This needs nothing but a clone. The table it reads, `dat/figure/share_by_setting.csv`, is
tracked.

```
mkdir -p <figure directory>
LNFINDER_FIGDIR=<figure directory> julia --project=. scripts/share_figure.jl
```

In PowerShell, set the variable first: `$env:LNFINDER_FIGDIR = "<figure directory>"`, then run
`julia --project=. scripts/share_figure.jl`.

It writes the panel as `share_figure.pdf`, `share_figure.svg`, `share_figure.300dpi.png` and
`share_figure.600dpi.png` into `$LNFINDER_FIGDIR`, which has to exist and may not be under
`dat/`, with two files beside it: `share_figure_values.csv`, every drawn number with the
results-table row it was copied from, and `share_figure_note.txt`, the font, the size and the
digests of the input and the outputs. The panel is set in Arial where `C:/Windows/Fonts` holds
it and in TeX Gyre Heros elsewhere, and the note says which. The PDF is not byte-reproducible,
because cairo stamps a creation date into it, so compare the SVG or a PNG if you need to check
a rebuild.

## Rebuild it from the data

Everything below needs the archived data set under `$LNFINDER_DATA`; see
[`docs/DATA.md`](docs/DATA.md), and check it with `julia scripts/verify_data.jl` before
running anything. The chain, in order:

```
step 0  scripts/prokaryote_background.jl   network; draws the reference-proteome pool, fetches habitats
census  src/scriptLn.jl                    HMMER; the census and the Asp-x-Asp call
step 1  scripts/habitat_reaggregate.jl     one habitat call per taxon
step 2  scripts/background_pqq_scan.jl     HMMER, network; the targeted scan, its threshold and recall
step 3  scripts/uniform_scan.py            HMMER, network; one carrier call for every pool taxon
step 4  scripts/lineage.py                 an NCBI taxonomy dump; phylum to genus for every pool taxon
step 5  scripts/aquatic_split.py           Aquatic split into Freshwater and Marine
step 6  scripts/lineage_glmm.jl            the taxonomy models, in scripts/lineage_glmm/
step 7  scripts/fixed_effects.py           fixed-effect checks of the models' between-lineage term
step 8  scripts/results_tables.py          the results table, the decision, and the figure table
step 9  scripts/share_figure.jl            the figure
```

The archive carries the tables steps 0 to 8 wrote, apart from the census driver's own output
and step 2's bulk downloads, so any step can start from the archived output of the ones
before it. Steps 5 to 9 are offline and need no external binary; a GLMM fit in step 6 takes
ten minutes to an hour. [`docs/REPRODUCING.md`](docs/REPRODUCING.md) gives every command and
says what each step needs.

## Reading further

[`docs/ANALYSIS.md`](docs/ANALYSIS.md) is the method. [`docs/DATA.md`](docs/DATA.md) is what
each step reads and where it expects to find it. [`docs/REPRODUCING.md`](docs/REPRODUCING.md)
says which steps run from what, and where the inputs came from.
[`docs/TOOLING.md`](docs/TOOLING.md) covers the procedures, the parameters, and the external
binaries and services.

## Licence and attribution

The software is **MIT licensed** — see [`LICENSE`](LICENSE) — with one exception, set out in
that file under the heading "EXCEPTIONS TO THE LICENCE ABOVE". In summary, and in this
README's own words rather than the licence's: `dat/models/methanol_dehydrogenase_pqq_xoxF_mxaF.hmm`
is a third-party profile HMM that LnFinder did not build. It is redistributed unmodified and
attributed. Its upstream repository states no licence at all, so no permission was granted for
it and none is granted or implied here. Anyone wishing to reuse it should obtain terms from its
upstream authors. **The licence file is the operative text; read it there.**

Its source, upstream commit, checksums, citation and licence status are recorded in
[`dat/models/PROVENANCE.md`](dat/models/PROVENANCE.md), together with the checksum you can
verify against your own checkout.

The uniform scan also reads two NCBIfam profile HMMs, TIGR03075 and TIGR03074. They are not
redistributed here: the scan downloads them from InterPro when it runs and stops unless each
has the SHA-256 of the copy the analysis used ([`docs/TOOLING.md`](docs/TOOLING.md) §6.2).

`dat/control_set/known_cofactor_mdhs.tsv` is a compilation of published facts: every row
carries the citation the claim comes from, and a few rows are adopted from a third party's
supplementary table and cite it as their source. **That source is named in full in the file's
own header** — author list, title, preprint DOI, the DOI of the supplementary tables, and its
CC BY 4.0 licence — together with a statement of exactly which fields were taken from it and
which were not. The MIT licence covers the compilation; it does not replace those citations.
If you reuse the table, carry them with it.

### Data sources

Nothing in this repository redistributes these; the code reads them, and some test fixtures
are responses recorded from them (see [`docs/TOOLING.md`](docs/TOOLING.md) §11; one further
fixture is a table recorded from a local `hmmsearch` run, and HMMER is a tool rather than a
data source, so it appears under
[External tools and services](docs/TOOLING.md#10-external-tools-and-services) instead of in the table below).
Citing LnFinder does not cite them.
If you use the data, cite each in its own right — each maintains a current citation on its
own site, which is why this list gives endpoints rather than a bibliography frozen at the
date this file was written.

| source | endpoint | what is read |
|---|---|---|
| UniProt | <https://rest.uniprot.org/> | sequences, TaxID resolution through UniProtKB and UniParc, reference proteomes, the InterPro-targeted prefilter |
| OntoBiotope / OmniCrobe | <https://omnicrobe.migale.inrae.fr/> | microbe–habitat relations and the habitat ontology the aggregation climbs |
| NCBI Taxonomy | <https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/> | the taxonomy dump the census resolves TaxIDs against and step 4 reads lineages from |
| NCBI E-utilities | <https://eutils.ncbi.nlm.nih.gov/> | one control-set sequence whose UniProtKB entry was deleted |
| InterPro | <https://www.ebi.ac.uk/interpro/> | the two entry accessions that define the step-2 prefilter, named in `docs/TOOLING.md` under *Carriers hiding in the frame*, and the two NCBIfam models the uniform scan reads |

## Citing this work

**The accompanying publication:** citation to be added at acceptance.

[`CITATION.cff`](CITATION.cff) carries the software metadata. **It is deliberately
incomplete**: it names the copyright holder and no one else, and it has no DOI and no release
date, because the accompanying publication is not out and no archived release exists. The
author list, the ORCIDs, the publication's own citation and the release DOI are added there
when the accompanying publication appears — and nothing is guessed in the meantime.

## How this code was written

Stijn Peeters wrote this software together with Claude Code (Anthropic), which drafted,
reviewed and tested a large part of it under his direction. Responsibility for what the code
does, and for every result obtained with it, rests with the named author. The commit history
records the model's contribution in `Co-Authored-By` trailers.
