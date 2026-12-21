# Fixtures for test/python/test_lineage.py

A synthetic NCBI taxonomy dump in the dump's own format (`taxdump/`) and a pool table
(`habitat/prokaryote_taxa.csv`). The node identifiers and names are those of a few public
NCBI Taxonomy nodes, plus made-up nodes (5001-7001) for the cases the step must handle: a
rank the dump does not assign, a merged TaxID, a deleted one and one the dump does not hold.
