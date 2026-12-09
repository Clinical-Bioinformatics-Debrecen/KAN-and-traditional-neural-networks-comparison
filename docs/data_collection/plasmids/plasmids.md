# Plazmidadatok gyűjtése

## 1. Adatforrás

A plazmidszekvenciák metaadatai a PLSDB adatbázisból kerültek begyűjtésre.

Forrás: https://ccb-microbe.cs.uni-saarland.de/plsdb2025/

A letöltött PLSDB összefoglaló 72 360 rekordot tartalmazott.

Az adathalmaz szűrése a `TAXONOMY.TAXONOMY_species` mező és a hozzá tartozó NCBI TaxID-k alapján történt.

## 2. Vizsgált fajok

A vizsgálatba hét baktériumfaj került bevonásra:

| Faj | TaxID | Jelölt plazmidok száma |
|---|---:|---:|
| Escherichia coli | 562 | 14 262 |
| Enterococcus faecium | 1352 | 1 938 |
| Staphylococcus aureus | 1280 | 2 124 |
| Klebsiella pneumoniae | 573 | 10 708 |
| Acinetobacter baumannii | 470 | 1 274 |
| Pseudomonas aeruginosa | 287 | 476 |
| Enterobacter cloacae | 550 | 564 |
| **Összesen** | | **31 346** |

## 3. Reprezentatív plazmidok kiválasztása

Minden baktériumfajból 10 plazmid került kiválasztásra, így összesen 70 reprezentatív plazmidból álló adathalmaz jött létre.

A kiválasztás során az alábbi szempontokat vettük figyelembe:

- A plazmidok előre jelzett mobilitása:
  - 4 nem mobilizálható (non-mobilizable)
  - 3 mobilizálható (mobilizable)
  - 3 konjugatív (conjugative)
- A szekvenciahosszak eloszlása.
- A plazmidok topológiája; a lineáris plazmidok is bekerültek, amennyiben azok előfordulási gyakorisága a jelölt adathalmazban ezt lehetővé tette.

A plazmidok méretének változatossága érdekében a hosszúság szerinti rétegzett kiválasztást alkalmaztuk az egyes mobilitási kategóriákon belül.

Az így létrejött adathalmaz egy kiegyensúlyozott, reprezentatív mintát képez, és nem tükrözi a PLSDB eredeti mobilitási osztályainak gyakorisági arányait.

Ez a kiválasztási stratégia metaadatokon alapult; teljes páronkénti (all-vs-all) szekvenciahasonlósági elemzés nem történt.

## 4. FASTA-szekvenciák letöltése

A kiválasztott szekvenciák letöltése az NCBI adatbázisból történt, a PLSDB-ben tárolt accession azonosítók felhasználásával.

A letöltött szekvenciák ellenőrzése az alábbi szempontok szerint történt:

- Az accession azonosítók egyezősége.
- A letöltött rekordok száma.
- A szekvenciahosszak egyezősége a PLSDB metaadataival.

Mind a 70 szekvencia sikeresen letöltésre került, és hosszuk megegyezett a megfelelő PLSDB-rekordokban szereplő értékekkel.

## 5. Kimeneti fájlok

- `data/metadata/plasmids/plasmid_candidates_7species.tsv`
- `data/metadata/plasmids/plasmid_representatives_10_provisional.tsv`
- `data/metadata/plasmids/plasmid_fasta_download_manifest.tsv`
- `data/processed/plasmids/plasmids_70.fasta`

Letöltő szkript:

- `scripts/download/download_plasmid_fastas.py`

## 6. Összefoglalás

A plazmidadatok gyűjtésének eredményeként hét baktériumfajból összesen 70 reprezentatív plazmidszekvencia került kiválasztásra.

Az így létrejött adathalmaz a baktériumok kromoszómáit tartalmazó adathalmaz kiegészítéseként szolgál a genomi szekvenciaosztályozási projektben.
