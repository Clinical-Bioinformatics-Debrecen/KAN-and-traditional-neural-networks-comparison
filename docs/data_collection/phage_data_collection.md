# Bacteriophage data collection

## Dataset summary

- 70 unique representative phages.
- 7 target bacterial species, selected as 10 representatives per species.
- 12 source datasets represented in the selection.
- 75 source assignments across 70 unique phage IDs because five records are represented in both IMG_VR and MetaVR.
- The independent FASTA check completed with 70 valid records, 0 missing files and 0 validation errors.

## Source distribution

| Source dataset | Representatives/assignments |
|---|---:|
| MetaVR | 27 |
| IMG_VR | 18 |
| TYMEFLIES_Viral | 8 |
| GPD | 4 |
| GOV2 | 4 |
| TemPhD | 4 |
| URPC | 3 |
| GSV | 3 |
| MGV | 1 |
| RefSeq | 1 |
| ELGV | 1 |
| DDBJ | 1 |

The counts above are source assignments, not additive unique phage counts: five IMG_VR records also appear under MetaVR.

## Files

- `data/metadata/phages/phage_representatives_votu_mapping.tsv` — mapping and representative-selection metadata.
- `data/metadata/phages/phage_download_manifest.tsv` — deduplicated list of the 70 selected phage IDs, accessions, sources and expected lengths.
- `data/metadata/phages/validation_report.tsv` — per-sequence download/validation report.
- `scripts/download_phages.py` — retrieval script used for the PhageAgent-based downloads. It expects `PHAGEAGENT_MCP_TOKEN` to be set in the environment; do not commit or publish the token.
- `data/processed/phages/phages_70.fasta` — consolidated multi-FASTA, when included.

## Validation

The 70 individual FASTA files were checked against the manifest. Each record was required to have one FASTA header matching its accession, the expected sequence length, and only valid IUPAC DNA nucleotide symbols. The observed length range was 7,238–157,140 bp.

The consolidated multi-FASTA is included at `data/processed/phages/phages_70.fasta`.

## Data provenance

The phage records were retrieved through PhageScope/PhageAgent and retain their original source identifiers in the mapping and manifest files. Please cite PhageScope and the relevant upstream source datasets when using this collection. The PhageScope database paper is:

Wang et al. *PhageScope: a well-annotated bacteriophage database with automatic analyses and visualizations*. Nucleic Acids Research (2024). https://doi.org/10.1093/nar/gkad979

Before publishing the FASTA sequences in a public repository, verify that redistribution is permitted by the terms of the relevant upstream datasets. Availability for download does not by itself establish a blanket redistribution licence.
