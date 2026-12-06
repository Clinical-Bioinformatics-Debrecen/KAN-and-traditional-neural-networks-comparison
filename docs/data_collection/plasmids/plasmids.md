
# Plasmid Data Collection

## 1. Data source

Plasmid sequence metadata was collected from PLSDB.

Source: https://ccb-microbe.cs.uni-saarland.de/plsdb2025/

The downloaded PLSDB summary contained 72,360 records.

The dataset was filtered using the
`TAXONOMY.TAXONOMY_species` field and the corresponding NCBI TaxIDs.

## 2. Target species

Seven bacterial species were included:

| Species | TaxID | Candidate plasmids |
|---|---:|---:|
| Escherichia coli | 562 | 14,262 |
| Enterococcus faecium | 1352 | 1,938 |
| Staphylococcus aureus | 1280 | 2,124 |
| Klebsiella pneumoniae | 573 | 10,708 |
| Acinetobacter baumannii | 470 | 1,274 |
| Pseudomonas aeruginosa | 287 | 476 |
| Enterobacter cloacae | 550 | 564 |
| **Total** | | **31,346** |

## 3. Representative plasmid selection

Ten plasmids were selected for each bacterial species,
resulting in a total of 70 representative plasmids.

Selection considered:

- Predicted plasmid mobility:
  - 4 non-mobilizable
  - 3 mobilizable
  - 3 conjugative
- Sequence length distribution.
- Plasmid topology, with linear plasmids included
  where their frequency in the candidate dataset allowed it.

Length-based stratification was used within each mobility
category to obtain a range of plasmid sizes.

The resulting dataset is a balanced representative
sample and does not reproduce the original mobility
class frequencies of PLSDB.

This is a metadata-based selection strategy; an
all-vs-all sequence similarity analysis was not performed.

## 4. FASTA sequence retrieval

The selected sequences were downloaded from NCBI
using the accession identifiers stored in PLSDB.

The downloaded sequences were checked for:

- Accession consistency.
- Number of retrieved records.
- Sequence length agreement with PLSDB metadata.

All 70 sequences were successfully retrieved, and
their lengths matched the corresponding PLSDB records.

## 5. Output files

- `data/metadata/plasmids/plasmid_candidates_7species.tsv`
- `data/metadata/plasmids/plasmid_representatives_10_provisional.tsv`
- `data/metadata/plasmids/plasmid_fasta_download_manifest.tsv`
- `data/processed/plasmids/plasmids_70.fasta`

Download script:

- `scripts/download/download_plasmid_fastas.py`

## 6. Summary

The plasmid data collection phase resulted in
70 representative plasmid sequences from seven
bacterial species.

The resulting dataset is intended for use alongside
the bacterial chromosome dataset in the genomic
sequence classification project.
