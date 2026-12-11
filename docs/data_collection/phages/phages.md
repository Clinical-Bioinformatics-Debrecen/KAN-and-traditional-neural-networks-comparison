# Bakteriofág-adatgyűjtés

## 1. Az adathalmaz összefoglalása

- 70 egyedi reprezentáns bakteriofág.
- 7 célbaktérium-faj, fajonként 10 reprezentáns kiválasztásával.
- A kiválasztás során 12 különböző adatforrás szerepel.
- A 70 egyedi fágazonosítóhoz összesen 75 forrás-hozzárendelés tartozik, mivel öt rekord az IMG_VR és a MetaVR adatbázisban egyaránt szerepel.
- A FASTA-fájlok független ellenőrzése sikeresen lezárult: 70 érvényes rekord, 0 hiányzó fájl és 0 validációs hiba.

## 2. A forrásadatbázisok megoszlása

| Forrásadatbázis | Reprezentánsok / hozzárendelések száma |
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

A fenti értékek a forrás-hozzárendelések számát mutatják, nem pedig az egyedi bakteriofágok összeadódó számát. Ennek oka, hogy öt IMG_VR-rekord a MetaVR adatbázisban is szerepel.

## 3. A kapcsolódó fájlok

- `data/metadata/phages/phage_representatives_votu_mapping.tsv` – a reprezentánsok kiválasztásához és a vOTU-hozzárendelésekhez kapcsolódó metaadatok.
- `data/metadata/phages/phage_download_manifest.tsv` – a kiválasztott 70 egyedi fágazonosítót, accession-azonosítókat, adatforrásokat és az elvárt szekvenciahosszakat tartalmazó, duplikációmentes lista.
- `data/metadata/phages/validation_report.tsv` – az egyes szekvenciák letöltési és validációs eredményeit tartalmazó jelentés.
- `scripts/download/download_phages.py` – a PhageAgent API-n keresztüli szekvencialekérdezéshez használt letöltőscript. A futtatáshoz a `PHAGEAGENT_MCP_TOKEN` környezeti változó beállítása szükséges. A hozzáférési tokent nem szabad a repositoryba feltölteni vagy nyilvánosságra hozni.
- `data/processed/phages/phages_70.fasta` – a 70 reprezentáns bakteriofág szekvenciáit tartalmazó egyesített multi-FASTA-fájl, amennyiben az szerepel a feltöltött állományok között.

## 4. Validáció és minőségellenőrzés

A 70 egyedi FASTA-fájlt a manifest alapján ellenőriztük. Minden rekord esetében az alábbi feltételeknek kellett teljesülniük:

- Egyetlen FASTA-fejlécet tartalmazzon, amely megfelel a megadott accession-azonosítónak.
- A szekvencia hossza egyezzen meg a manifestben megadott elvárt hosszúsággal.
- A szekvencia kizárólag érvényes IUPAC DNS-nukleotidkaraktereket tartalmazzon.

A megfigyelt szekvenciahossz 7 238 és 157 140 bp között változott.

Az egyesített multi-FASTA-fájl a következő útvonalon található:

`data/processed/phages/phages_70.fasta`

## 5. Adatproveniencia és hivatkozások

A bakteriofág-szekvenciák letöltése a PhageScope/PhageAgent szolgáltatáson keresztül történt. A rekordok eredeti forrásazonosítóit a hozzárendelési és manifestfájlok megőrzik.

Az adathalmaz felhasználásakor a PhageScope adatbázisra, valamint a releváns eredeti forrásadatbázisokra is hivatkozni szükséges.

A PhageScope adatbázist bemutató tudományos közlemény:

Wang és mtsai. *PhageScope: a well-annotated bacteriophage database with automatic analyses and visualizations*. Nucleic Acids Research (2024).

https://doi.org/10.1093/nar/gkad979

A FASTA-szekvenciák nyilvános repositoryban történő közzététele előtt ellenőrizni kell, hogy a megfelelő forrásadatbázisok felhasználási és terjesztési feltételei engedélyezik-e az újraközlést. Az, hogy egy szekvencia letölthető, önmagában még nem jelent általános újraközlési engedélyt.
