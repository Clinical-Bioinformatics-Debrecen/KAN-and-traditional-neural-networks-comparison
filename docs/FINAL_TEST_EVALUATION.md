# Reprodukálható MLP/KAN-tanítás és végső tesztértékelés

## Cél

Ez a dokumentum a genomikai fragmentumok előállításától az MLP- és KAN-modellek független végső tesztértékeléséig tartó, reprodukálható munkafolyamatot mutatja be.

A modellválasztás kizárólag validációs adatok felhasználásával történik. A független teszthalmazt nem használjuk hiperparaméter-választásra, checkpointok kiválasztására vagy modellhangolásra.

Minden parancsot a repository gyökérkönyvtárából kell végrehajtani.

## 1. Kiegyensúlyozott fragmentumok előállítása

Szkript:

    scripts/evaluation/create_balanced_fragments.py

Futtatás:

    python scripts/evaluation/create_balanced_fragments.py

Bemenetek:

- `data/metadata/train_test_split_manifest.tsv`
- A manifestben hivatkozott FASTA-fájlok

A szkript 209, modellezésre kijelölt mintát vár, és a genetikai csoportok hozzárendeléseit, valamint az eredeti train/test címkéket használja.

A fragmentum-előállítás beállításai:

- Fragmentumhossz: 1000 bp
- Mintánként legfeljebb 60 jelölt fragmentum
- Random seed: 42
- Nem átfedő szekvenciaablakok
- Csak az A, C, G és T bázisokat tartalmazó szekvenciák maradnak meg
- A fragmentumok elosztása az eredeti genomok között kiegyensúlyozott
- A genetikai csoportok train/test elkülönítését a szkript ellenőrzi

A véletlenszám-generátor minden mintához külön inicializálódik a globális seed és a mintaazonosító felhasználásával.

Kimeneti könyvtár:

    data/processed/fragments_1000bp/

Főbb kimeneti fájlok:

- `train_fragments.fasta`
- `test_fragments.fasta`
- `fragment_manifest.tsv`
- `fragment_summary.tsv`

## 2. K-mer alapú jellemzők előállítása

Szkript:

    scripts/evaluation/create_kmer_features.py

Futtatás:

    python scripts/evaluation/create_kmer_features.py

Bemenetek:

- `data/processed/fragments_1000bp/train_fragments.fasta`
- `data/processed/fragments_1000bp/test_fragments.fasta`
- `data/processed/fragments_1000bp/fragment_manifest.tsv`

A szkript ellenőrzi a fragmentumazonosítókat, a szekvenciahosszakat, a DNS-bázisok érvényességét, a metaadatok következetességét és a train/test hozzárendeléseket.

Normalizált k-mer frekvenciajellemzőket állít elő k = 3, 4, 5, 6 és 7 értékekhez. Az elvárt adatkészlet 6180 train és 1143 test fragmentumot tartalmaz.

Kimeneti könyvtár:

    data/processed/kmer_features/

Főbb kimeneti fájlok:

- `train_metadata.tsv`
- `test_metadata.tsv`
- `class_labels.tsv`
- `k3_vocabulary.tsv` – `k7_vocabulary.tsv`
- `train_k3.npz` – `train_k7.npz`
- `test_k3.npz` – `test_k7.npz`
- `kmer_feature_summary.tsv`

## 3. Genetikai csoportokat figyelembe vevő fit/validation/test felosztás

Szkript:

    scripts/evaluation/create_group_aware_validation_split.py

Futtatás:

    python scripts/evaluation/create_group_aware_validation_split.py

Bemenetek:

- `data/metadata/train_test_split_manifest.tsv`
- `data/processed/kmer_features/train_metadata.tsv`
- `data/processed/kmer_features/test_metadata.tsv`
- `data/processed/kmer_features/train_k3.npz` – `train_k7.npz`
- `data/processed/kmer_features/test_k3.npz` – `test_k7.npz`

A szkript az eredeti tanítóhalmaz mintáit fit-train és validation részekre osztja úgy, hogy közben megőrzi a genetikai csoportok integritását. A független test rész változatlanul kerül tovább a következő feldolgozási lépésbe.

Az alkalmazott random seedet és validation foldot a szkript határozza meg, és az eredményül kapott, mintaszintű manifestben is rögzíti.

Kimeneti manifest:

    data/metadata/model_train_validation_split.tsv

Kimeneti könyvtár:

    data/processed/kmer_features/model_splits/

A felosztási könyvtár a következő fájlokat tartalmazza:

- `fit_train_metadata.tsv`
- `validation_metadata.tsv`
- `test_metadata.tsv`
- `fit_train_k3.npz` – `fit_train_k7.npz`
- `validation_k3.npz` – `validation_k7.npz`
- `test_k3.npz` – `test_k7.npz`

A kimeneti manifest minden mintához rögzíti a modellezési felosztást, a validation seedet és a kiválasztott validation foldot.

## 4. MLP/KAN hiperparaméter-keresés

Szkript:

    scripts/evaluation/run_hyperparameter_search.py

Futtatás:

    python scripts/evaluation/run_hyperparameter_search.py

A keresés a fit-train és validation adathalmazokat használja.

Az MLP- és KAN-baseline implementációk biztosítják a tanítási függvényeket, valamint ellenőrzik, hogy a fit-train és validation adathalmazok között ne legyenek közös genetikai csoportok.

A bemenetek többek között:

- `data/processed/kmer_features/model_splits/fit_train_metadata.tsv`
- `data/processed/kmer_features/model_splits/validation_metadata.tsv`
- Fit-train és validation k-mer mátrixok
- A `results/metrics/models/` könyvtárban található korábbi baseline validációs metrikák

A keresés mindkét modellcsalád esetében kiértékeli az előre meghatározott tanulási ráta- és weight decay-konfigurációkat, a 3–7 közötti k-mer méretekhez.

Az adott konfiguráción belüli checkpoint kiválasztása a meglévő, validációs makro-veszteségen alapuló korai leállítási logikát követi.

A hiperparaméter-konfigurációk összehasonlítása a validációs Macro-F1 alapján történik.

A teszthalmazt a keresési folyamat nem tölti be és nem használja.

Minden futtatás egy időbélyeggel ellátott könyvtárat hoz létre:

    results/hyperparameter_search/run_YYYYMMDD_HHMMSS/

Fontosabb kimenetek:

- `hyperparameter_search_all_results.tsv`
- `best_configuration_by_model_and_k.tsv`
- `best_configuration_overall_by_model.tsv`
- Konfigurációspecifikus checkpointok
- Validációs eredmények és tanítási előzmények
- `config.json` fájlok

A generált eredmény-manifestekben a checkpointok útvonalai a repository gyökérkönyvtárához viszonyított relatív útvonalakként szerepelnek. A checkpointfájloknak továbbra is rendelkezésre kell állniuk a manifestben rögzített útvonalakon.

## 5. Rögzített modellválasztási manifest a közölt értékeléshez

A repository tartalmaz egy rögzített, verziókövetett modellválasztási manifestet és a hozzá tartozó kiválasztott checkpointfájlokat:

    results/final_test_selection/best_configuration_by_model_and_k.tsv

    results/final_test_selection/checkpoints/

A manifest pontosan tíz kiválasztást tartalmaz: minden 3–7 közötti k-mer mérethez egy MLP- és egy KAN-checkpointot.

A checkpointok útvonalai a repository gyökérkönyvtárához képest relatív útvonalak.

Ez a rögzített manifest megőrzi a közölt végső értékeléshez használt modellkonfigurációkat. Így az adott értékelés megismétléséhez nincs szükség a modellek újbóli tanítására.

## 6. Független végső tesztértékelés

Szkript:

    scripts/evaluation/evaluate_final_test.py

A futtatást a repository gyökérkönyvtárából kell végezni.

A verziókövetett, alapértelmezett modellválasztási manifest használata:

    python scripts/evaluation/evaluate_final_test.py

Egy adott hiperparaméter-keresési futás során generált manifest megadása:

    python scripts/evaluation/evaluate_final_test.py --selection-manifest results/hyperparameter_search/run_YYYYMMDD_HHMMSS/best_configuration_by_model_and_k.tsv

A `--selection-manifest` argumentum abszolút útvonalat vagy a repository gyökérkönyvtárához viszonyított relatív útvonalat is elfogad.

Szükséges bemenetek:

- `data/processed/kmer_features/model_splits/test_metadata.tsv`
- `data/processed/kmer_features/model_splits/test_k3.npz` – `test_k7.npz`
- A modellválasztási manifestben hivatkozott tíz checkpointfájl
- `scripts/evaluation/train_mlp_baseline.py`
- `scripts/evaluation/train_kan_baseline.py`

A szkript ellenőrzi, hogy a manifest pontosan egy kiválasztást tartalmaz-e minden MLP/KAN és k = 3–7 kombinációhoz.

Minden futtatás egy időbélyeggel ellátott könyvtárat hoz létre:

    results/final_evaluation/run_YYYYMMDD_HHMMSS/

A kimenetek többek között:

- `test_metrics_by_model_and_k.tsv`
- `test_class_metrics.tsv`
- `evaluation_manifest.tsv`
- `evaluation_metadata.json`
- `predictions/`
- `confusion_matrices/`

Az értékelési metaadat rögzíti a felhasznált modellválasztási manifestet, és megerősíti, hogy a teszthalmaz nem vett részt a modellválasztásban.

## 7. Reprodukálhatóság és értelmezés

A közölt végső tesztértékelés reprodukálásához a rögzített modellválasztási manifestet és a hozzá tartozó checkpointfájlokat kell használni.

Új modellválasztási futás elvégzéséhez egymás után végre kell hajtani a fragmentumgenerálás, a jellemző-előállítás, a genetikai csoportokat figyelembe vevő validation felosztás és a hiperparaméter-keresés lépéseit. Ezután az újonnan generált modellválasztási manifest útvonalát kell átadni a végső értékelő szkriptnek.

Egy új hiperparaméter-keresés eltérő konfigurációkat választhat ki. Az így kapott eredményt ezért külön modellválasztási futásként kell kezelni.

A végső teszteredményeket nem szabad további modellhangolásra felhasználni.
