# Fixtures for test/python/test_uniform_scan.py

Synthetic: the accessions (FX....), TaxIDs, sequences, scores and alignment are made up, and
`model_header.hmm` is a header only, not a model. Nothing here is third-party content. Two
kinds of number are not invented: the threshold in `root/habitat/background_scan/threshold.txt`
is the one step 2 calibrated, kept so that the made-up hit FX0002 scores exactly on it, and the
cutoffs in `model_header.hmm` are TIGR03075's trusted and noise cutoffs. The column and the
digest beside the threshold are made up.

- `root/` a data root: the pool (`habitat/habitat_taxon_calls.csv`), the scan table
  (`habitat/background_pqq_scan.csv`) and the scan's release record.
- `downloads/` the scan's download directory: two superfamily pages, one family page, their
  sequences, and the scan's own `candidates.fasta` and `candidates.tblout` for anchors A1
  and A2.
- `hits_with_refs.a2m` an A2M alignment of the Ln/Ca reference pair and five hits.
- `census.tblout` a hmmsearch table.
