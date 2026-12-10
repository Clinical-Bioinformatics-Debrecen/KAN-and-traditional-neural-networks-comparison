# Plazmidadatok gyűjtése

## 1. Adatforrás

A plazmidszekvenciák metaadatai a PLSDB adatbázisból kerültek begyűjtésre.

Forrás: https://ccb-microbe.cs.uni-saarland.de/plsdb2025/

A letöltött PLSDB-összefoglaló 72 360 rekordot tartalmazott.

Az adathalmaz szűrése a `TAXONOMY.TAXONOMY_species` mező és a hozzá tartozó NCBI TaxID-azonosítók alapján történt.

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

Az így létrejött adathalmaz kiegyensúlyozott, reprezentatív mintát képez, és nem tükrözi a PLSDB eredeti mobilitási osztályainak gyakorisági arányait.

**Fontos módszertani megjegyzés:** a reprezentáns plazmidok kezdeti kiválasztása metaadatokon alapult; ennek a kiválasztási lépésnek nem volt része az all-vs-all szekvenciahasonlósági elemzés.

## 4. FASTA-szekvenciák letöltése

A kiválasztott szekvenciák letöltése az NCBI adatbázisból történt, a PLSDB-ben tárolt accession-azonosítók felhasználásával.

A letöltött szekvenciák ellenőrzése az alábbi szempontok szerint történt:

- Az accession-azonosítók egyezősége.
- A letöltött rekordok száma.
- A szekvenciahosszak egyezősége a PLSDB metaadataival.

Mind a 70 szekvencia sikeresen letöltésre került, és hosszuk megegyezett a megfelelő PLSDB-rekordokban szereplő értékekkel.

## 5. A kiválasztott plazmidok páronkénti Mash-elemzése

A reprezentáns plazmidok kiválasztását és letöltését követően a 70 plazmid között teljes páronkénti Mash-összehasonlítás készült.

A vizsgálat összesen 2415 plazmidpárt foglalt magában (70 választható két elemű kombinációja).

A hasonlósági csoportok meghatározása az alábbi küszöbértékek alapján történt:

- Mash-távolság <= 0.05
- P-érték <= 0.01

A plazmidok csoportosítása irányítatlan hasonlósági gráf összefüggő komponenseinek meghatározásával történt. Ez a tranzitív kapcsolatokat is figyelembe veszi: két plazmid akkor is ugyanabba a csoportba kerülhet, ha közöttük nincs közvetlen, küszöbértéknek megfelelő kapcsolat, de egy köztes plazmidon keresztül összefüggő komponenst alkotnak.

A jelenlegi adatkészletben a 70 plazmid 54 összefüggő komponensbe került.

A későbbi csoporttudatos train/test felosztás során ezek a genetikai csoportok egyben maradnak, így a hasonló plazmidok nem kerülhetnek különböző adatfelosztásokba.

## 6. Kimeneti fájlok

Az adatgyűjtés főbb kimeneti fájljai:

- `data/metadata/plasmids/plasmid_candidates_7species.tsv`
- `data/metadata/plasmids/plasmid_representatives_10_provisional.tsv`
- `data/metadata/plasmids/plasmid_fasta_download_manifest.tsv`
- `data/processed/plasmids/plasmids_70.fasta`

A későbbi Mash-elemzés kimeneti fájljai:

- `results/metrics/plasmids/plasmid_mash_pairs.tsv`
- `results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv`
- `results/metrics/plasmids/plasmid_mash_groups_005.tsv`

Letöltő szkript:

- `scripts/download/download_plasmid_fastas.py`

## 7. Összefoglalás

A plazmidadatok gyűjtésének eredményeként hét baktériumfajból összesen 70 reprezentatív plazmidszekvencia került kiválasztásra és letöltésre.

A reprezentánsok kiválasztását metaadat-alapú szűrés és rétegzett mintavételezés alapozta meg. Ezt követően a kiválasztott plazmidokon teljes páronkénti Mash-elemzés történt, amely 54 összefüggő genetikai csoport azonosítását eredményezte.

Az így létrejött adathalmaz a baktériumok kromoszómáit és a bakteriofágokat tartalmazó adathalmazokkal együtt szolgál alapul a genomi szekvenciaosztályozási projekthez.
