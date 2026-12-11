# Csoporttudatos előfeldolgozási munkafolyamat

## 1. Cél

Ez a munkafolyamat egységes genetikai csoport-hozzárendelési manifestet (jegyzéket), valamint csoporttudatos train/test felosztást hoz létre három genomi szekvenciaosztály számára:

- Bakteriális kromoszómák
- Plazmidok
- Bakteriofágok

A munkafolyamat központi belépési pontja:

    python scripts/run_group_aware_preprocessing.py

A program négy feldolgozási lépést hajt végre, előre meghatározott sorrendben.

## 2. Előfeltételek

Minden parancsot a repository gyökérkönyvtárából kell futtatni.

A munkafolyamathoz Python 3 szükséges, és kizárólag a Python standard könyvtárát használja.

A következő bemeneti fájloknak rendelkezésre kell állniuk:

| Bemenet | Rendeltetés |
|---|---|
| `results/metrics/plasmids/plasmid_mash_pairs.tsv` | Nyers, páronkénti Mash-összehasonlítások |
| `data/metadata/plasmids/plasmid_fasta_download_manifest.tsv` | Plazmid-metaadatok |
| `data/metadata/combined_sequence_manifest.tsv` | Egyesített szekvenciametaadatok |
| `data/metadata/phages/phage_representatives_votu_mapping.tsv` | Fágok vOTU-hozzárendelése |
| `results/metrics/{species}_representative_10_provisional.tsv` | Kromoszóma-reprezentánsok |

A kromoszóma-reprezentánsokat tartalmazó fájlok hét bakteriális faj adatait foglalják magukban.

A nyers Mash-adatkészlet 70 reprezentáns plazmid közötti 2415 páronkénti összehasonlítást tartalmaz (70 választható két elemű kombinációja).

**Fontos:** a munkafolyamat a már rendelkezésre álló, verziókövetett páronkénti Mash-eredményeket használja. Az eredeti Mash-méréseket nem generálja újra, és nem futtatja a Mash parancssori programot.

## 3. A végrehajtás sorrendje

### 1. lépés: A páronkénti Mash-eredmények annotálása

Szkript:

`scripts/evaluation/analyze_plasmid_mash.py`

Bemenetek:
- Nyers, páronkénti Mash-eredmények
- Plazmid-FASTA letöltési manifest

Kimenet:

`results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv`

A szkript hozzárendeli a plazmid-azonosítókhoz (accession) a megfelelő gazdafajokat.

### 2. lépés: Plazmid-hasonlósági csoportok létrehozása

Szkript:

`scripts/evaluation/create_plasmid_groups.py`

Közös implementáció:

`scripts/evaluation/plasmid_grouping.py`

Bemenet:

`results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv`

Csoportosítási kritériumok:
- Mash-távolság <= 0.05
- P-érték <= 0.01

Az algoritmus egy irányítatlan hasonlósági gráf összefüggő komponenseit használja.

Ez lehetővé teszi a tranzitív csoportosítást: A és C ugyanahhoz az összefüggő komponenshez tartozhat B-n keresztül akkor is, ha az A–C közvetlen összehasonlítás nem teljesíti a küszöbértékeket.

A kimenet azt is rögzíti, hogy a komponensen belül minden páronkénti összehasonlítás teljesíti-e mindkét küszöbértéket.

Kimenet:

`results/metrics/plasmids/plasmid_mash_groups_005.tsv`

A jelenlegi adatkészletben 70 plazmid 54 összefüggő komponenshez van hozzárendelve.

### 3. lépés: Az egységes genetikai csoportosítási manifest létrehozása

Szkript:

`scripts/evaluation/build_group_assignment_manifest.py`

Bemenetek:
- `data/metadata/combined_sequence_manifest.tsv`
- Hét kromoszóma-reprezentáns fájl a `results/metrics/` könyvtárban
- `results/metrics/plasmids/plasmid_mash_groups_005.tsv`
- `data/metadata/phages/phage_representatives_votu_mapping.tsv`

A szkript minden szekvenciához genetikai csoportot rendel:

| Szekvenciaosztály | Csoportosítási módszer |
|---|---|
| Kromoszómák | ANI 99.5%-os klaszterek |
| Plazmidok | Mash-alapú összefüggő komponensek |
| Bakteriofágok | vOTU-hozzárendelések |

Az eredményül kapott manifest 210 eredeti rekordot tartalmaz.

A következő mezőkkel egészíti ki az adatokat:

- `group_id`: genetikai csoportazonosító
- `group_method`: a csoport hozzárendeléséhez használt módszer
- `include_in_modeling`: jelzi, hogy a rekord részt vesz-e a modellezésben
- `duplicate_of`: ismert duplikátum esetén a megtartott rekord accession azonosítója

A korábban azonosított duplikált plazmidpár kezelése explicit módon történik:

Az `NZ_CP062773.1` kizárásra kerül a modellezésből, míg az `NZ_CP062741.1` megmarad.

Kimenet:

`data/metadata/sequence_group_assignments.tsv`

### 4. lépés: Csoporttudatos train/test felosztás létrehozása

Szkript:

`scripts/evaluation/create_group_aware_train_test_split.py`

Bemenet:

`data/metadata/sequence_group_assignments.tsv`

A felosztás minden szekvenciaosztályon belül külön történik.

Egy genetikai csoport valamennyi tagja ugyanabba az adathalmazba kerül. Az algoritmus teljes csoportokat választ ki, miközben a 80:20 arányú train/test felosztásra és a teszthalmaz gazdafajok szerinti kiegyensúlyozására törekszik.

Az alkalmazott random seed értékek:

| Szekvenciaosztály | Random seed |
|---|---:|
| Kromoszóma | 42 |
| Plazmid | 43 |
| Fág | 44 |

A kimeneti manifest a következő mezőkkel egészül ki:

- `split`: train, test vagy excluded_duplicate
- `split_seed`: az adott szekvenciaosztályhoz ténylegesen használt seed
- `test_fraction`: a célzott tesztarány (0.20)

A szkript ellenőrzi, hogy egyetlen genetikai csoport sem oszlik meg a train és a test halmaz között.

Kimenet:

`data/metadata/train_test_split_manifest.tsv`

A jelenlegi adatkészlet eredményei:
- 167 train rekord
- 42 test rekord
- 1 kizárt duplikátum
- Összesen 210 eredeti rekord

Minden genetikai csoport egyben marad a train/test felosztás során.

## 4. A munkafolyamat futtatása

A parancsokat a repository gyökérkönyvtárából kell végrehajtani.

A munkafolyamat lépéseinek listázása:

    python scripts/run_group_aware_preprocessing.py --list-steps

A szükséges bemeneti fájlok ellenőrzése:

    python scripts/run_group_aware_preprocessing.py --check

A teljes munkafolyamat végrehajtása:

    python scripts/run_group_aware_preprocessing.py

A központi futtatóprogram a négy lépést meghatározott sorrendben hajtja végre. Bármely lépés hibája, illetve egy elvárt kimeneti fájl létrehozásának elmaradása esetén leállítja a folyamatot.

## 5. Tesztek

Az egységtesztek futtatása:

    python -m unittest discover -s tests -v

A 10 teszt a következő eseteket fedi le:
- Mash-küszöbértékek határon történő kezelése
- A küszöbértékeket meghaladó összehasonlítások elutasítása
- Tranzitív összefüggő komponensek létrehozása
- Hiányos és duplikált páronkénti összehasonlítások felismerése
- A train/test genetikai csoportintegritásának ellenőrzése
- Osztályspecifikus csoportazonosítók kezelése
- A kizárt duplikátumok megfelelő kezelése

A jelenlegi validáció során mind a 10 teszt sikeresen lefutott.

## 6. Reprodukálhatósági megjegyzések

A munkafolyamat a kromoszómák ANI-klaszterezésének, a fágok vOTU-hozzárendelésének és a nyers páronkénti Mash-eredményeknek a már meglévő, korábban előállított bemeneteit használja.

Ezeket a korábbi elemzéseket nem generálja újra.

A munkafolyamat a következő kimeneteket hozza létre:
- Annotált Mash-eredmények
- Plazmid-hasonlósági csoportok
- Egységes genetikai csoport-hozzárendelési manifest
- Csoporttudatos train/test felosztási manifest

Az eredeti FASTA- és metaadatfájlok nem módosulnak.
