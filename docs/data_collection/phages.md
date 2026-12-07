# Bakteriofágok adatgyűjtése

## Az adatállomány összefoglalása

- 70 egyedi reprezentáns bakteriofág került kiválasztásra.
- 7 célbaktériumfaj szerepel a mintában, fajonként 10 reprezentáns fág kiválasztásával.
- A kiválasztott mintában 12 különböző adatforrás szerepel.
- A 70 egyedi fágazonosítóhoz összesen 75 adatforrás-hozzárendelés tartozik, mivel 5 rekord az IMG_VR és a MetaVR adatbázisban egyaránt megtalálható.
- A független FASTA-ellenőrzés mind a 70 rekordot érvényesnek találta. Nem volt hiányzó fájl vagy ellenőrzési hiba.

## Az adatforrások megoszlása

| **Adatforrás** | **Reprezentánsok / hozzárendelések száma** |
|----------------|-------------------------------------------|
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

A fenti értékek az adatforrásokhoz tartozó hozzárendelések számát mutatják, nem az egyedi fágok összeadódó számát. Ennek oka, hogy 5 IMG_VR-rekord a MetaVR adatbázisban is szerepel.

## A felhasznált fájlok

- `data/metadata/phages/phage_representatives_votu_mapping.tsv` – a reprezentánsok kiválasztásához és a vOTU-hozzárendelésekhez kapcsolódó metaadatok.
- `data/metadata/phages/phage_download_manifest.tsv` – a kiválasztott 70 egyedi fágazonosítót, accessiont, adatforrást és az elvárt szekvenciahosszt tartalmazó, duplikációmentes lista.
- `data/metadata/phages/validation_report.tsv` – az egyes szekvenciák letöltési és ellenőrzési eredményeit tartalmazó jelentés.
- `scripts/download_phages.py` – a PhageAgent API-n keresztüli szekvencialekérdezéshez használt letöltőszkript. A futtatáshoz a `PHAGEAGENT_MCP_TOKEN` környezeti változó beállítása szükséges. A hozzáférési tokent nem szabad a repository-ba feltölteni vagy nyilvánosságra hozni.
- `data/processed/phages/phages_70.fasta` – a 70 kiválasztott bakteriofág szekvenciáját tartalmazó egyesített multi-FASTA állomány.

## A szekvenciák ellenőrzése

A 70 egyedi FASTA-állomány ellenőrzése a letöltési manifest alapján történt. Minden rekord esetében az alábbi feltételeket vizsgáltuk:

- Egyetlen FASTA-rekordot tartalmazzon.
- A FASTA-fejléc egyezzen meg a megfelelő accessionnel.
- A tényleges szekvenciahossz egyezzen az előzetesen rögzített elvárt hosszal.
- A szekvencia kizárólag érvényes IUPAC DNS-nukleotidokat tartalmazzon.

Az ellenőrzés során a szekvenciahosszak 7 238 és 157 140 bp között változtak.

Mind a 70 szekvencia megfelelt az ellenőrzési feltételeknek.

Az egyesített multi-FASTA állomány a következő helyen található:

`data/processed/phages/phages_70.fasta`

## Adatok eredete és hivatkozások

A bakteriofág-szekvenciák lekérdezése a PhageScope / PhageAgent platformon keresztül történt. Az eredeti adatforrások azonosítói a mapping- és manifestfájlokban megmaradtak.

Az adatállomány felhasználásakor a PhageScope-adatbázisra és az érintett eredeti adatforrásokra is hivatkozni kell.

A PhageScope adatbázisát bemutató publikáció:

Wang et al. *PhageScope: a well-annotated bacteriophage database with automatic analyses and visualizations*. Nucleic Acids Research (2024).

https://doi.org/10.1093/nar/gkad979

A FASTA-szekvenciák nyilvános repository-ban történő közzététele előtt ellenőrizni kell az egyes adatforrások felhasználási és újraközlési feltételeit. Az, hogy egy szekvencia letölthető, önmagában nem jelenti azt, hogy annak korlátozás nélkül engedélyezett a további terjesztése.
