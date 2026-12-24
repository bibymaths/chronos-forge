# data/idmap: legacy, unverified

**Status: not a verified id map. Do not use it for real data.**

`ensembl_to_uniprot.tsv` and `uniprot_to_ensembl.tsv` were committed with a
hand-typed list of Ensembl gene ids (see `build_idmap.py`). The committed
tables cannot have come from the UniProt id-mapping service unedited: they
paired NFKB2 (ENSG00000077150) with Q04864, which is REL.

On 2026-12-24 every row was checked against rest.uniprot.org (UniProt release
2026_04): the accession must be active, its primary gene name must equal
`gene_symbol`, and its Ensembl cross-references must contain
`ensembl_gene_id`. 19 of 167 rows failed and were removed; the reverse table
was rebuilt from the remaining rows the way `build_mapping_tables` builds it.
Some failures may be release drift rather than typing errors; they are removed
either way, because none of them could be confirmed.

The 148 rows that remain matched UniProt on that date. Nothing else was
checked: the list of genes is still hand-typed, and no Ensembl release is
recorded.

ChronosForge no longer maps identifiers (see `docs/DESIGN.md`). This folder is
kept only so the legacy ETL tests run, and it is removed with the legacy code.

## Removed rows

| ensembl_gene_id | uniprot_id | gene_symbol | why it failed |
|---|---|---|---|
| ENSG00000077150 | Q04864 | NFKB2 | UniProt gene name is REL; UniProt Ensembl genes ['ENSG00000162924'] |
| ENSG00000109320 | O00221 | NFKBIE | UniProt Ensembl genes ['ENSG00000146232'] |
| ENSG00000162711 | Q96P20 | NLRP3 | UniProt Ensembl genes [] |
| ENSG00000128016 | Q07352 | ZFP36 | UniProt gene name is ZFP36L1; UniProt Ensembl genes ['ENSG00000185650'] |
| ENSG00000115604 | Q14116 | IL18 | UniProt Ensembl genes ['ENSG00000150782'] |
| ENSG00000100320 | Q06330 | RBPJ | UniProt Ensembl genes ['ENSG00000168214'] |
| ENSG00000137338 | Q9BQ51 | PDCD1LG2 | UniProt Ensembl genes ['ENSG00000197646'] |
| ENSG00000107104 | Q14974 | KPNB1 | UniProt Ensembl genes ['ENSG00000108424'] |
| ENSG00000089250 | P29474 | NOS3 | UniProt Ensembl genes ['ENSG00000164867'] |
| ENSG00000186803 | P01562 | IFNA1 | UniProt gene name is ; UniProt Ensembl genes [] |
| ENSG00000078549 | P51828 | ADCY7 | UniProt Ensembl genes ['ENSG00000121281'] |
| ENSG00000169860 | Q99572 | P2RX7 | UniProt Ensembl genes ['ENSG00000089041'] |
| ENSG00000105968 | Q71UI9 | H2AFV | UniProt gene name is H2AZ2 |
| ENSG00000115850 | P06239 | LCK | UniProt Ensembl genes ['ENSG00000182866'] |
| ENSG00000124767 | P04179 | SOD2 | UniProt Ensembl genes ['ENSG00000291237'] |
| ENSG00000165480 | Q13309 | SKP2 | UniProt Ensembl genes ['ENSG00000145604'] |
| ENSG00000131094 | Q9UQ88 | CDK11A | UniProt Ensembl genes ['ENSG00000008128'] |
| ENSG00000164961 | P30411 | BDKRB2 | UniProt Ensembl genes ['ENSG00000168398'] |
| ENSG00000164399 | P26951 | IL3RA | UniProt Ensembl genes ['ENSG00000185291', 'ENSG00000292332'] |
