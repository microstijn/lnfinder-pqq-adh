# Fixtures for test/python/test_aquatic_split.py

A synthetic data root. The OBT identifiers that the split's rules name (marine, freshwater,
saline and type nodes) are real; the terms OBT:009001 and up are made up, and so are all
relations, TaxIDs and calls. The tests write MANIFEST.sha256 themselves, because a checkout
may change the files' line endings and so their digests.

Taxa (all primary configuration):
- 101 Aquatic, 2 marine terms and 1 freshwater term: Marine; Hypersaline through seawater
- 102 Aquatic, 2 freshwater terms and a saltern: Freshwater; Hypersaline through text
- 103 Aquatic, 1 marine and 1 freshwater term: unresolved (tie)
- 104 Aquatic, no marine or freshwater term: unresolved; Hypersaline through saline water
- 105 Host-animal by mentions; 106 Terrestrial, Hypersaline through a food term;
  107 a habitat tie
- 108 to 111 are not usable: no habitat type, outside the pool, an isolation source,
  no phylum
